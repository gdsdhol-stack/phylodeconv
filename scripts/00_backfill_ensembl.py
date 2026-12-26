"""Backfill missing Ensembl gene IDs in vertebrate_orthologs_ncbi.tsv.gz via MyGene.info + Ensembl REST.

Safety rules:
- Only fills EMPTY `native_ensembl_ids` fields (preserves existing NCBI mappings).
- Validates every Ensembl ID against the species' official Ensembl gene prefix
  (e.g., ENSMUSG, avoiding ENSMSIG/cross-species leaks).
- Never fabricates mappings; queries MyGene.info by Entrez `native_gene_id` first, then
  falls back to Ensembl REST `POST /lookup/symbol/<ensembl_species>` for exact symbol matches.
- Refreshes `ortholog_summary.json` with updated `one2one_with_ensembl` / `one2one_without_ensembl` counts.
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

SPECIES_CONFIG: Dict[str, Tuple[str, str]] = {
    # species: (ensembl_rest_name, required_prefix)
    "human": ("homo_sapiens", "ENSG"),
    "cattle": ("bos_taurus", "ENSBTAG"),
    "swine": ("sus_scrofa", "ENSSSCG"),
    "goat": ("capra_hircus", "ENSCHIG"),
    "sheep": ("ovis_aries", "ENSOARG"),
    "mouse": ("mus_musculus", "ENSMUSG"),
    "hamster": ("mesocricetus_auratus", "ENSMAUG"),
    "guinea_pig": ("cavia_porcellus", "ENSCPOG"),
    "horse": ("equus_caballus", "ENSECAG"),
    "dog": ("canis_lupus_familiaris", "ENSCAFG"),
    "chicken": ("gallus_gallus", "ENSGALG"),
}


def _extract_ensembl_ids(val: object, prefix: str) -> List[str]:
    found: List[str] = []
    if isinstance(val, dict):
        g = val.get("gene")
        if isinstance(g, str) and g.upper().startswith(prefix):
            found.append(g.upper().split(".", 1)[0])
        elif isinstance(g, list):
            for x in g:
                if isinstance(x, str) and x.upper().startswith(prefix):
                    found.append(x.upper().split(".", 1)[0])
    elif isinstance(val, list):
        for item in val:
            found.extend(_extract_ensembl_ids(item, prefix))
    return sorted(set(found))


def query_mygene(entrez_ids: List[str], prefix: str, batch_size: int = 800) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = {}
    for i in range(0, len(entrez_ids), batch_size):
        chunk = entrez_ids[i : i + batch_size]
        data = urllib.parse.urlencode({"ids": ",".join(chunk), "fields": "ensembl.gene"}).encode()
        req = urllib.request.Request("https://mygene.info/v3/gene", data=data, method="POST")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req, timeout=30) as resp:
                    res = json.loads(resp.read())
                break
            except Exception as e:
                if attempt == 2:
                    print(f"  MyGene chunk {i} failed: {e}", file=sys.stderr)
                    res = []
                else:
                    time.sleep(1.5 * (attempt + 1))
        for item in res:
            if not isinstance(item, dict) or item.get("notfound"):
                continue
            q = str(item.get("query", "")).strip()
            eids = _extract_ensembl_ids(item.get("ensembl"), prefix)
            if q and eids:
                out.setdefault(q, []).extend(eids)
        time.sleep(0.15)
    return {k: sorted(set(v)) for k, v in out.items()}


def query_ensembl_symbols(ensembl_sp: str, symbols: List[str], prefix: str, batch_size: int = 800) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = {}
    url = f"https://rest.ensembl.org/lookup/symbol/{ensembl_sp}"
    for i in range(0, len(symbols), batch_size):
        chunk = symbols[i : i + batch_size]
        payload = json.dumps({"symbols": chunk}).encode()
        req = urllib.request.Request(
            url,
            data=payload,
            headers={"Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        res = {}
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req, timeout=35) as resp:
                    res = json.loads(resp.read())
                break
            except urllib.error.HTTPError as e:
                if e.code == 400:
                    # Unknown species or invalid batch
                    res = {}
                    break
                if attempt == 2:
                    print(f"  Ensembl REST {ensembl_sp} chunk {i} HTTP {e.code}", file=sys.stderr)
                time.sleep(2.0 * (attempt + 1))
            except Exception as e:
                if attempt == 2:
                    print(f"  Ensembl REST {ensembl_sp} chunk {i} failed: {e}", file=sys.stderr)
                time.sleep(2.0 * (attempt + 1))
        if isinstance(res, dict):
            for sym, rec in res.items():
                if isinstance(rec, dict) and rec.get("object_type") == "Gene":
                    eid = str(rec.get("id", "")).upper().split(".", 1)[0]
                    if eid.startswith(prefix):
                        out[sym.upper()] = [eid]
        time.sleep(0.25)
    return out


def main() -> int:
    root = Path(__file__).resolve().parents[1] / "src" / "phylodeconv" / "_data" / "orthologs"
    tsv_path = root / "vertebrate_orthologs_ncbi.tsv.gz"
    sum_path = root / "ortholog_summary.json"

    with gzip.open(tsv_path, "rt", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    with open(sum_path, "r", encoding="utf-8") as f:
        summary = json.load(f)

    # Track rows needing backfill: ortholog_one2one for non-human, protein-coding for human
    by_sp: Dict[str, List[int]] = defaultdict(list)
    for idx, row in enumerate(rows):
        sp = row["species"]
        if sp not in SPECIES_CONFIG:
            continue
        if row["native_ensembl_ids"].strip():
            continue
        if sp == "human":
            if row["gene_type"] == "protein-coding":
                by_sp[sp].append(idx)
        elif row["orthology_type"] == "ortholog_one2one":
            by_sp[sp].append(idx)

    total_added = 0
    for sp, (ens_sp, prefix) in SPECIES_CONFIG.items():
        idxs = by_sp.get(sp, [])
        if not idxs:
            continue
        entrez_ids = sorted({rows[i]["native_gene_id"].strip() for i in idxs if rows[i]["native_gene_id"].strip()})
        mg_hits = query_mygene(entrez_ids, prefix) if entrez_ids else {}
        added_mg = 0
        rem_idxs: List[int] = []
        for i in idxs:
            gid = rows[i]["native_gene_id"].strip()
            if gid in mg_hits:
                rows[i]["native_ensembl_ids"] = ";".join(mg_hits[gid])
                added_mg += 1
            else:
                rem_idxs.append(i)

        rem_syms = sorted({rows[i]["native_symbol"].strip() for i in rem_idxs if rows[i]["native_symbol"].strip() and not rows[i]["native_symbol"].upper().startswith("LOC")})
        # Also query Ensembl REST only for symbols not already mapped in this species to avoid collisions
        existing_eids: Set[str] = set()
        for r in rows:
            if r["species"] == sp and r["native_ensembl_ids"].strip():
                for e in r["native_ensembl_ids"].split(";"):
                    existing_eids.add(e.upper())
        ens_hits = query_ensembl_symbols(ens_sp, rem_syms, prefix) if rem_syms else {}
        added_ens = 0
        for i in rem_idxs:
            sym_u = rows[i]["native_symbol"].strip().upper()
            cands = [e for e in ens_hits.get(sym_u, []) if e not in existing_eids]
            if cands:
                rows[i]["native_ensembl_ids"] = ";".join(cands)
                existing_eids.update(cands)
                added_ens += 1

        total_added += added_mg + added_ens
        print(f"{sp:12s}: missing={len(idxs):4d} -> mygene_filled={added_mg:4d}, ensembl_rest_filled={added_ens:4d}, still_missing={len(idxs)-added_mg-added_ens:4d}")

    # Write back gzipped TSV deterministically
    tmp_path = tsv_path.with_suffix(".tsv.gz.tmp")
    with gzip.open(tmp_path, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp_path.replace(tsv_path)

    # Recompute exact summary counts & collision counts
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from phylodeconv.orthologs import _load_and_index
    _load_and_index.__globals__["_INDEX_CACHE"].clear()
    idx_bundle = _load_and_index(tsv_path)
    collisions = idx_bundle["collision_counts"]  # type: ignore[index]

    for sp in sorted(SPECIES_CONFIG.keys()):
        sp_rows = [r for r in rows if r["species"] == sp]
        one2one = [r for r in sp_rows if r["orthology_type"] in ("ortholog_one2one", "self")]
        o_with = sum(1 for r in one2one if r["native_ensembl_ids"].strip())
        nat_only = [r for r in sp_rows if r["orthology_type"] not in ("ortholog_one2one", "self")]
        n_with = sum(1 for r in nat_only if r["native_ensembl_ids"].strip())
        ent = summary.setdefault(sp, {})
        ent["total_rows"] = len(sp_rows)
        ent["one2one_to_human"] = len(one2one)
        ent["one2one_with_ensembl"] = o_with
        ent["one2one_without_ensembl"] = len(one2one) - o_with
        ent["native_only"] = len(nat_only)
        ent["native_only_with_ensembl"] = n_with
        ent["ambiguous_ensembl_ids_excluded_at_load"] = collisions.get(sp, {}).get("ambiguous_ensembl_ids", 0)
        ent["ambiguous_symbols_excluded_at_load"] = collisions.get(sp, {}).get("ambiguous_symbols", 0)
        if sp != "human":
            ent["source"] = "NCBI_gene_orthologs+MyGene.info+Ensembl_REST"

    with open(sum_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")

    print(f"DONE. Total Ensembl IDs backfilled: {total_added}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
