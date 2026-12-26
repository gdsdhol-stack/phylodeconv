#!/usr/bin/env python3
"""Optional build-time helper to score unannotated proteins against PANTHER HMMs.

This script is strictly isolated from the installed `phylodeconv` runtime package.
It requires external bioinformatics tools (`pantherScore2.2.pl` / `hmmsearch` from
HMMER3), a downloaded PANTHER HMM library directory, and the species proteome FASTA.
If any requirement is missing, it exits cleanly with an actionable error message.

Appends tier-3 rows (`confidence=0.5`, `source='hmm_score'`, plus `e_value` and `score`
metadata columns) to a copy of the feature mapping TSV.
"""

from __future__ import annotations

import argparse
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional

import pandas as pd


def _check_prereqs(proteome: Path, hmm_lib: Path, panther_score_bin: str) -> None:
    missing: List[str] = []
    if not proteome.exists():
        missing.append(f"Proteome FASTA not found: {proteome}")
    if not hmm_lib.exists():
        missing.append(f"PANTHER HMM library directory not found: {hmm_lib}")
    if shutil.which("hmmsearch") is None and shutil.which("hmmscan") is None:
        missing.append("HMMER3 (`hmmsearch` or `hmmscan`) not found on PATH.")
    if shutil.which(panther_score_bin) is None and not Path(panther_score_bin).exists():
        missing.append(
            f"PANTHER scoring script `{panther_score_bin}` not found "
            "(download from https://data.pantherdb.org/ftp/hmm_scoring/)."
        )
    if missing:
        raise RuntimeError(
            "Cannot run HMM assignment; missing external prerequisite(s):\n  - "
            + "\n  - ".join(missing)
        )


def parse_panther_score_output(
    score_tsv: Path,
    species: str,
    min_score: float,
    release: str,
    max_evalue: float = 1e-3,
) -> pd.DataFrame:
    """Parse standard 6-column pantherScore2.2 output.

    Verified directly against pantherScore2.2.pl line 275 (`printRes`):
      col 0: seq_id
      col 1: pthr_id (e.g. PTHR19264:SF179 or PTHR19264)
      col 2: name
      col 3: e_value (e.g. 3e-246)
      col 4: hmm_score (bit score, e.g. 828.9)
      col 5: alignment range (e.g. 1-370)
    """
    rows = []
    with score_tsv.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            seq_id = parts[0].strip()
            pthr_id = parts[1].strip()
            try:
                e_val = float(parts[3])
                hmm_score = float(parts[4])
            except ValueError:
                continue
            if hmm_score < min_score or e_val > max_evalue or not pthr_id.startswith("PTHR"):
                continue
            fam_id = pthr_id.split(":", 1)[0]
            rows.append({
                "species": species,
                "native_gene_id": seq_id,
                "native_symbol": "",
                "feature_id": pthr_id,
                "tier": 3,
                "confidence": 0.5,
                "panther_family": fam_id,
                "panther_subfamily": pthr_id if ":SF" in pthr_id else "",
                "source_release": f"PANTHER_{release}",
                "source": "hmm_score",
                "hmm_score": hmm_score,
                "e_value": e_val,
            })
    return pd.DataFrame(rows)


def main(argv: Optional[List[str]] = None) -> int:
    import os

    parser = argparse.ArgumentParser(description="Score unannotated proteome FASTA against PANTHER HMMs (build-time only).")
    parser.add_argument("--species", required=True, help="Canonical species name (e.g., goat, sheep, horse).")
    parser.add_argument("--proteome", required=True, help="Species proteome FASTA file.")
    parser.add_argument("--hmm-lib", required=True, help="Path to extracted PANTHER HMM library directory.")
    parser.add_argument("--feature-map", required=True, help="Existing panther_feature_map.tsv(.gz) to augment.")
    parser.add_argument("--output", required=True, help="Output path for augmented feature map TSV(.gz).")
    parser.add_argument("--panther-score", default="pantherScore2.2.pl", help="Path or command name for pantherScore2.2.pl.")
    parser.add_argument("--min-score", type=float, default=100.0, help="Minimum HMM bit score threshold (default: 100.0).")
    parser.add_argument("--max-evalue", type=float, default=1e-3, help="Maximum HMM E-value threshold (default: 1e-3).")
    parser.add_argument("--use-hmmsearch", action="store_true", help="Pass -s to pantherScore2.2.pl (faster for large proteomes).")
    parser.add_argument("--release", default="20.0", help="PANTHER library release label.")
    parser.add_argument("--cpu", type=int, default=4, help="CPU threads for HMMER.")
    args = parser.parse_args(argv)

    proteome = Path(args.proteome)
    hmm_lib = Path(args.hmm_lib)
    fmap_path = Path(args.feature_map)
    out_path = Path(args.output)

    try:
        _check_prereqs(proteome, hmm_lib, args.panther_score)
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if not fmap_path.exists():
        print(f"ERROR: Feature map not found: {fmap_path}", file=sys.stderr)
        return 2

    ps_resolved = Path(shutil.which(args.panther_score) or args.panther_score).resolve()
    env = dict(os.environ)
    ps_lib = ps_resolved.parent / "lib"
    if ps_lib.is_dir():
        existing_p5 = env.get("PERL5LIB", "")
        env["PERL5LIB"] = f"{ps_lib}:{existing_p5}" if existing_p5 else str(ps_lib)

    with tempfile.TemporaryDirectory() as tmp:
        raw_out = Path(tmp) / "panther_scores.tsv"
        cmd = [
            "perl",
            str(ps_resolved),
            "-l", str(hmm_lib),
            "-D", "B",
            "-V",
            "-i", str(proteome),
            "-o", str(raw_out),
            "-n",
            "-c", str(args.cpu),
        ]
        if args.use_hmmsearch:
            cmd.append("-s")
        subprocess.run(cmd, check=True, env=env)
        hmm_df = parse_panther_score_output(
            raw_out,
            args.species,
            args.min_score,
            args.release,
            max_evalue=args.max_evalue,
        )

    base_df = pd.read_csv(fmap_path, sep="\t", dtype=str).fillna("")
    if "source" not in base_df.columns:
        base_df["source"] = "panther_seq_class"
    for col in ("hmm_score", "e_value"):
        if col not in base_df.columns:
            base_df[col] = ""

    # Avoid overriding existing higher-tier entries for the same (species, native_gene_id)
    existing = set(zip(base_df["species"].astype(str), base_df["native_gene_id"].astype(str)))
    if len(hmm_df) > 0:
        keep_mask = [
            (str(sp), str(gid)) not in existing
            for sp, gid in zip(hmm_df["species"], hmm_df["native_gene_id"])
        ]
        hmm_new = hmm_df.loc[keep_mask]
    else:
        hmm_new = hmm_df

    combined = pd.concat([base_df, hmm_new], ignore_index=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if str(out_path).endswith(".gz"):
        with gzip.open(out_path, "wt", encoding="utf-8", compresslevel=6) as f:
            combined.to_csv(f, sep="\t", index=False)
    else:
        combined.to_csv(out_path, sep="\t", index=False)

    meta_path = out_path.with_name(out_path.name + ".hmm_meta.json")
    meta_path.write_text(
        json.dumps(
            {
                "species": args.species,
                "proteome": str(proteome),
                "panther_release": args.release,
                "min_score": args.min_score,
                "max_evalue": args.max_evalue,
                "use_hmmsearch": bool(args.use_hmmsearch),
                "n_appended_rows": int(len(hmm_new)),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"Appended {len(hmm_new)} tier-3 hmm_score rows (min_score={args.min_score}, max_evalue={args.max_evalue}) -> {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
