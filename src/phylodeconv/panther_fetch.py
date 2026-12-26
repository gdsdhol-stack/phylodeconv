"""On-demand downloader and builder for the tiered NCBI + PANTHER feature map.

Because PANTHER's terms page (pantherdb.org/terms/disclaimer.jsp) could not be
verified automatically and data.pantherdb.org/ftp/ carries no LICENSE file,
`phylodeconv` does NOT bundle raw PANTHER files or derived mapping tables in
its MIT-licensed wheel. Users who want `gene_space="panther"` can run
`phylodeconv fetch-panther-map` to download PANTHER flat files directly from
data.pantherdb.org onto their own machine and compile the derived map into
`~/.cache/phylodeconv/panther_feature_map.tsv.gz`.

Format verified against PANTHER v20.0 flat files (https://data.pantherdb.org/ftp/):
  - Sequence classification rows (TSV, no header):
      col0: SPECIES|ID|UniProtKB=...
      col1: UniProtKB accession
      col2: gene symbol
      col3: PANTHER subfamily (PTHR#####:SF##)
  - Orthologs_HCOP rows (TSV, no header):
      col0: gene long ID
      col1: ortholog long ID
      col2: type (LDO = least diverged ortholog; O = other ortholog)
      col3: common ancestor
      col4: PANTHER family (PTHR#####)
"""

from __future__ import annotations

import gzip
import json
import tarfile
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from importlib import resources
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import pandas as pd

from .featuremap import DEFAULT_PANTHER_MAP_NAME

PANTHER_FTP_BASE = "https://data.pantherdb.org/ftp"
DEFAULT_PANTHER_RELEASE = "20.0"

# (repo species name -> (PTHR sequence-classification filename suffix, Orthologs_HCOP prefix))
PANTHER_SPECIES: Dict[str, Tuple[str, str]] = {
    "human": ("human", "HUMAN"),
    "mouse": ("mouse", "MOUSE"),
    "cattle": ("cow", "BOVIN"),
    "swine": ("pig", "PIG"),
    "horse": ("horse", "HORSE"),
    "dog": ("dog", "CANLF"),
    "chicken": ("chicken", "CHICK"),
}

TARGET_ONLY_SPECIES: List[str] = ["goat", "sheep", "guinea_pig", "hamster"]


def default_panther_map_path() -> Path:
    return Path.home() / ".cache" / "phylodeconv" / DEFAULT_PANTHER_MAP_NAME


def default_ncbi_table_path() -> Path:
    return Path(
        str(
            resources.files("phylodeconv")
            .joinpath("_data")
            .joinpath("orthologs")
            .joinpath("vertebrate_orthologs_ncbi.tsv.gz")
        )
    )


def _strip_ens_version(token: str) -> str:
    t = token.strip().upper()
    if t.startswith("ENS") and "." in t:
        return t.split(".", 1)[0]
    return t


def _parse_long_id(long_id: str) -> Tuple[str, Optional[str], Optional[str]]:
    parts = long_id.strip().split("|")
    sp_prefix = parts[0].upper() if parts else ""
    ens_id: Optional[str] = None
    uniprot: Optional[str] = None
    for part in parts[1:]:
        if part.startswith("Ensembl="):
            ens_id = _strip_ens_version(part.split("=", 1)[1])
        elif part.startswith("UniProtKB="):
            uniprot = part.split("=", 1)[1].strip().upper()
    return sp_prefix, ens_id, uniprot


def _parse_seq_file(
    path: Path,
) -> Tuple[
    Dict[str, Tuple[str, str, str, str]],
    Dict[str, Tuple[str, str, str, str]],
    Dict[str, Tuple[str, str, str, str]],
    List[Tuple[str, str, str, str, str, str]],
]:
    by_longid: Dict[str, Tuple[str, str, str, str]] = {}
    ens_candidates: Dict[str, List[Tuple[str, str, str, str]]] = defaultdict(list)
    sym_candidates: Dict[str, List[Tuple[str, str, str, str]]] = defaultdict(list)
    raw_rows: List[Tuple[str, str, str, str, str, str]] = []

    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            long_id = parts[0].strip()
            uniprot = parts[1].strip().upper()
            sym = parts[2].strip()
            sf_raw = parts[3].strip()
            if not sf_raw.startswith("PTHR"):
                continue
            fam_id = sf_raw.split(":", 1)[0]
            sf_id = sf_raw
            _, ens_id, u_from_long = _parse_long_id(long_id)
            if not uniprot and u_from_long:
                uniprot = u_from_long
            rec = (sym, fam_id, sf_id, long_id)
            by_longid[long_id] = rec
            if ens_id:
                ens_candidates[ens_id].append(rec)
            if sym:
                sym_candidates[sym.upper()].append(rec)
            raw_rows.append((long_id, ens_id or "", uniprot, sym, fam_id, sf_id))

    by_ens: Dict[str, Tuple[str, str, str, str]] = {
        eid: recs[0] for eid, recs in ens_candidates.items() if len({r[2] for r in recs}) == 1
    }
    by_sym: Dict[str, Tuple[str, str, str, str]] = {
        su: recs[0] for su, recs in sym_candidates.items() if len({r[2] for r in recs}) == 1
    }
    return by_longid, by_ens, by_sym, raw_rows


def _parse_ldo_map(
    orth_path: Path,
    human_by_longid: Dict[str, Tuple[str, str, str, str]],
) -> Dict[str, Dict[str, str]]:
    target_prefixes = {pfx for _, pfx in PANTHER_SPECIES.values() if pfx != "HUMAN"}
    raw_map: Dict[str, Dict[str, Set[str]]] = defaultdict(lambda: defaultdict(set))

    with orth_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            id1, id2, otype = parts[0].strip(), parts[1].strip(), parts[2].strip()
            if otype != "LDO":
                continue
            p1, _, _ = _parse_long_id(id1)
            p2, _, _ = _parse_long_id(id2)
            if p1 == "HUMAN" and p2 in target_prefixes:
                h_rec = human_by_longid.get(id1)
                if h_rec and h_rec[0]:
                    raw_map[p2][id2].add(h_rec[0].upper())
            elif p2 == "HUMAN" and p1 in target_prefixes:
                h_rec = human_by_longid.get(id2)
                if h_rec and h_rec[0]:
                    raw_map[p1][id1].add(h_rec[0].upper())

    return {
        pfx: {lid: next(iter(hset)) for lid, hset in d.items() if len(hset) == 1}
        for pfx, d in raw_map.items()
    }


def _find_seq_file(panther_dir: Path, release: str, suffix: str) -> Optional[Path]:
    for cand in (
        panther_dir / "seq" / f"PTHR{release}_{suffix}",
        panther_dir / f"PTHR{release}_{suffix}",
    ):
        if cand.exists():
            return cand
    return None


def _find_orth_file(panther_dir: Path) -> Optional[Path]:
    for cand in (
        panther_dir / "orth" / "Orthologs_HCOP",
        panther_dir / "Orthologs_HCOP",
        panther_dir / "orth" / "RefGenomeOrthologs",
        panther_dir / "RefGenomeOrthologs",
    ):
        if cand.exists():
            return cand
    return None


def download_panther_release(
    dest_dir: Path,
    release: str = DEFAULT_PANTHER_RELEASE,
    force: bool = False,
) -> Path:
    """Download PANTHER sequence classification files and Orthologs_HCOP.tar.gz."""
    seq_dir = dest_dir / "seq"
    orth_dir = dest_dir / "orth"
    seq_dir.mkdir(parents=True, exist_ok=True)
    orth_dir.mkdir(parents=True, exist_ok=True)

    for sp, (suffix, _) in PANTHER_SPECIES.items():
        fname = f"PTHR{release}_{suffix}"
        out_f = seq_dir / fname
        if out_f.exists() and not force:
            continue
        url = f"{PANTHER_FTP_BASE}/sequence_classifications/{release}/PANTHER_Sequence_Classification_files/{fname}"
        print(f"Downloading {sp} sequence classifications from {url}...", flush=True)
        urllib.request.urlretrieve(url, out_f)

    orth_extracted = orth_dir / "Orthologs_HCOP"
    if not orth_extracted.exists() or force:
        tar_path = orth_dir / "Orthologs_HCOP.tar.gz"
        url = f"{PANTHER_FTP_BASE}/ortholog/{release}/Orthologs_HCOP.tar.gz"
        print(f"Downloading ortholog archive from {url}...", flush=True)
        urllib.request.urlretrieve(url, tar_path)
        with tarfile.open(tar_path, "r:gz") as tf:
            member = next(
                (m for m in tf.getmembers() if m.isfile() and Path(m.name).name == "Orthologs_HCOP"),
                None,
            )
            if member is None:
                raise RuntimeError(f"Orthologs_HCOP entry not found inside {tar_path}.")
            extracted = tf.extractfile(member)
            if extracted is None:
                raise RuntimeError(f"Could not extract Orthologs_HCOP from {tar_path}.")
            with orth_extracted.open("wb") as out_fh:
                out_fh.write(extracted.read())
        tar_path.unlink(missing_ok=True)

    dd_file = dest_dir / "download_date_utc.txt"
    dd_file.write_text(datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") + "\n", encoding="utf-8")
    return dest_dir


def build_panther_map(
    panther_dir: Path,
    out_path: Path,
    ncbi_table: Optional[Path] = None,
    release: str = DEFAULT_PANTHER_RELEASE,
    download_date: Optional[str] = None,
    include_ensembl_col: bool = False,
) -> Dict[str, object]:
    """Compile a tiered NCBI + PANTHER feature map TSV(.gz) from downloaded flat files."""
    if ncbi_table is None:
        ncbi_table = default_ncbi_table_path()
    if not panther_dir.exists():
        raise FileNotFoundError(f"PANTHER directory does not exist: {panther_dir}")
    orth_path = _find_orth_file(panther_dir)
    if orth_path is None:
        raise FileNotFoundError(
            f"Could not find Orthologs_HCOP (or RefGenomeOrthologs) under {panther_dir}."
        )
    human_seq = _find_seq_file(panther_dir, release, "human")
    if human_seq is None:
        raise FileNotFoundError(f"Could not find PTHR{release}_human under {panther_dir}.")

    if download_date is None:
        dd_file = panther_dir / "download_date_utc.txt"
        download_date = (
            dd_file.read_text(encoding="utf-8").strip()
            if dd_file.exists()
            else datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        )

    source_release = f"PANTHER_{release}"
    print(f"Parsing human classifications from {human_seq.name}...", flush=True)
    h_by_longid, h_by_ens, h_by_sym, _ = _parse_seq_file(human_seq)
    print(f"Parsing LDO ortholog pairs from {orth_path.name}...", flush=True)
    ldo_by_prefix = _parse_ldo_map(orth_path, h_by_longid)

    ncbi = pd.read_csv(ncbi_table, sep="\t", dtype=str).fillna("")
    out_rows: List[Dict[str, object]] = []
    coverage_report: Dict[str, Dict[str, object]] = {}
    skipped_species: List[str] = []

    for sp in TARGET_ONLY_SPECIES:
        print(f"  [SKIP] {sp}: not present in PANTHER {release} sequence classifications / HCOP.", flush=True)
        skipped_species.append(sp)

    for sp, (suffix, pfx) in PANTHER_SPECIES.items():
        seq_path = _find_seq_file(panther_dir, release, suffix)
        if seq_path is None:
            print(f"  [SKIP] {sp}: missing PTHR{release}_{suffix}.", flush=True)
            skipped_species.append(sp)
            continue

        raw_rows: List[Tuple[str, str, str, str, str, str]]
        if sp == "human":
            by_ens, by_sym, raw_rows = h_by_ens, h_by_sym, []
            ldo_map: Dict[str, str] = {}
        else:
            _, by_ens, by_sym, raw_rows = _parse_seq_file(seq_path)
            ldo_map = ldo_by_prefix.get(pfx, {})

        sub_ncbi = ncbi[ncbi["species"] == sp]
        seen_keys: Set[Tuple[str, str]] = set()
        seen_ens: Set[str] = set()
        seen_sym: Set[str] = set()
        t_counts = {1: 0, 2: 0, 3: 0, 0: 0}
        n_ncbi_panther_fam = 0

        for row in sub_ncbi.itertuples(index=False):
            ngid = str(row.native_gene_id)
            nsym = str(row.native_symbol)
            hsym = str(row.human_symbol)
            otype = str(row.orthology_type)
            ens_raw = str(row.native_ensembl_ids)
            eids = [_strip_ens_version(e) for e in ens_raw.split(";") if e]

            p_rec: Optional[Tuple[str, str, str, str]] = None
            for eid in eids:
                if eid in by_ens:
                    p_rec = by_ens[eid]
                    break
            if p_rec is None and nsym and nsym.upper() in by_sym:
                p_rec = by_sym[nsym.upper()]

            fam_id = p_rec[1] if p_rec else ""
            sf_id = p_rec[2] if p_rec else ""
            p_long = p_rec[3] if p_rec else ""
            if fam_id:
                n_ncbi_panther_fam += 1

            feat_id = ""
            tier = 0
            conf = 0.0
            if otype in ("ortholog_one2one", "self") and hsym:
                feat_id = hsym.upper()
                tier = 1
                conf = 1.0
            elif p_long and p_long in ldo_map:
                feat_id = ldo_map[p_long]
                tier = 2
                conf = 0.8
            elif sf_id:
                feat_id = sf_id
                tier = 3
                conf = 0.5

            t_counts[tier] += 1
            if tier == 0:
                continue

            rec_row: Dict[str, object] = {
                "species": sp,
                "native_gene_id": ngid,
                "native_symbol": nsym,
                "feature_id": feat_id,
                "tier": tier,
                "confidence": conf,
                "panther_family": fam_id,
                "panther_subfamily": sf_id,
                "source_release": source_release,
            }
            if include_ensembl_col:
                rec_row["native_ensembl_ids"] = ";".join(eids)
            out_rows.append(rec_row)
            seen_keys.add((ngid, nsym.upper()))
            for eid in eids:
                seen_ens.add(eid)
            if nsym:
                seen_sym.add(nsym.upper())

        extra_t2 = 0
        extra_t3 = 0
        for long_id, ens_id, uniprot, sym, fam_id, sf_id in raw_rows:
            if (ens_id and ens_id in seen_ens) or (sym and sym.upper() in seen_sym):
                continue
            ngid = ens_id if ens_id else uniprot
            if not ngid or (ngid, sym.upper()) in seen_keys:
                continue
            if long_id in ldo_map:
                feat_id = ldo_map[long_id]
                tier = 2
                conf = 0.8
                extra_t2 += 1
            else:
                feat_id = sf_id
                tier = 3
                conf = 0.5
                extra_t3 += 1
            rec_extra: Dict[str, object] = {
                "species": sp,
                "native_gene_id": ngid,
                "native_symbol": sym,
                "feature_id": feat_id,
                "tier": tier,
                "confidence": conf,
                "panther_family": fam_id,
                "panther_subfamily": sf_id,
                "source_release": source_release,
            }
            if include_ensembl_col:
                rec_extra["native_ensembl_ids"] = ens_id
            out_rows.append(rec_extra)
            seen_keys.add((ngid, sym.upper()))
            if ens_id:
                seen_ens.add(ens_id)
            if sym:
                seen_sym.add(sym.upper())

        coverage_report[sp] = {
            "ncbi_rows": int(len(sub_ncbi)),
            "ncbi_with_panther_family": n_ncbi_panther_fam,
            "ncbi_tier1_one2one": t_counts[1],
            "ncbi_tier2_ldo": t_counts[2],
            "ncbi_tier3_subfamily": t_counts[3],
            "ncbi_unmapped": t_counts[0],
            "panther_only_tier2_ldo": extra_t2,
            "panther_only_tier3_subfamily": extra_t3,
            "panther_ldo_pairs_loaded": len(ldo_map),
            "total_mapped_rows": t_counts[1] + t_counts[2] + t_counts[3] + extra_t2 + extra_t3,
        }
        print(
            f"  {sp:8s}: ncbi={len(sub_ncbi):6d} | T1={t_counts[1]:6d} | T2={t_counts[2]:5d}(+{extra_t2}) "
            f"| T3={t_counts[3]:5d}(+{extra_t3}) | unmapped={t_counts[0]:5d} | panther_fam={n_ncbi_panther_fam:5d}",
            flush=True,
        )

    cols = [
        "species",
        "native_gene_id",
        "native_symbol",
        "feature_id",
        "tier",
        "confidence",
        "panther_family",
        "panther_subfamily",
        "source_release",
    ]
    if include_ensembl_col:
        cols.append("native_ensembl_ids")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df = pd.DataFrame(out_rows, columns=cols)
    if str(out_path).endswith(".gz"):
        with gzip.open(out_path, "wt", encoding="utf-8", compresslevel=6) as f:
            out_df.to_csv(f, sep="\t", index=False)
    else:
        out_df.to_csv(out_path, sep="\t", index=False)

    meta = {
        "source_release": source_release,
        "download_date_utc": download_date,
        "ortholog_file": orth_path.name,
        "ncbi_table": ncbi_table.name,
        "include_ensembl_col": bool(include_ensembl_col),
        "total_rows": int(len(out_df)),
        "skipped_species": skipped_species,
        "license_note": (
            "PANTHER disclaimer page (pantherdb.org/terms/disclaimer.jsp) was Cloudflare-gated; "
            "data.pantherdb.org/ftp/ carries no LICENSE file. Derived map is built on demand "
            "locally rather than redistributed inside the MIT wheel."
        ),
        "coverage": coverage_report,
    }
    meta_path = out_path.with_name(out_path.name + ".meta.json")
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({len(out_df):,} rows) and {meta_path}", flush=True)
    return meta
