#!/usr/bin/env python3
"""Generate and verify README.md benchmark, reference, ortholog, and fit-threshold tables.

Usage:
    python scripts/make_readme_tables.py --check   # exit non-zero if README.md drifts
    python scripts/make_readme_tables.py --write   # rewrite generated blocks in README.md
"""

from __future__ import annotations

import argparse
import difflib
import json
import re
import sys
from pathlib import Path
from typing import Dict, List

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
README_PATH = REPO_ROOT / "README.md"
SIG_DIR = REPO_ROOT / "src" / "phylodeconv" / "_data" / "signatures"
ORTH_DIR = REPO_ROOT / "src" / "phylodeconv" / "_data" / "orthologs"

# Shipped source-of-truth files (versioned constants; never rename shipped v050 CSVs)
LODO_CSV = "benchmarks_lodo_v050.csv"
LOSO_CSV = "benchmarks_loso_v050.csv"
MANIFEST_CSV = "dataset_manifest.csv"
DONOR_CSV = "donor_metadata.csv"
FIT_JSON = "fit_thresholds.json"
ORTH_TSV = "vertebrate_orthologs_ncbi.tsv.gz"

_SPECIES_DISPLAY = {
    "cattle": "Cattle (*Bos taurus*)",
    "swine": "Swine (*Sus scrofa*)",
    "mouse": "Mouse (*Mus musculus*)",
    "human": "Human (*Homo sapiens*)",
    "horse": "Horse (*Equus caballus*)",
    "dog": "Dog (*Canis lupus familiaris*)",
    "chicken": "Chicken (*Gallus gallus*)",
}

_SOLVER_DISPLAY = {
    "DWLS": "`DWLS`",
    "MuSiC": "`MuSiC`",
    "NNLS": "`NNLS`",
    "NuSVR_g000": "`NuSVR (γ=0)`",
    "NuSVR_g075": "`NuSVR (γ=0.75)`",
}

_SPECIES_ORDER = ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken"]
_LOSO_TARGET_ORDER = ["cattle", "swine", "mouse", "human", "horse", "dog"]


def _md_reference_library() -> str:
    mf = pd.read_csv(SIG_DIR / MANIFEST_CSV)
    dm = pd.read_csv(SIG_DIR / DONOR_CSV)
    n_inc = int((dm["status"] == "included").sum())
    n_exc = int((dm["status"] == "excluded").sum())
    n_geo = int(dm[dm["status"] == "included"]["geo_series"].nunique())

    lines = [
        "| Species | GEO Accession(s) | Donors | Immune Cells | DE Method | Native `(G × K)` (κ_raw / κ_wz) | Ortholog `(G × K)` (κ_raw / κ_wz) | Provenance Status |",
        "| :--- | :--- | :---: | :---: | :--- | :--- | :--- | :--- |",
    ]
    mf_by_sp = {str(r["species"]): r for _, r in mf.iterrows()}
    for sp in _SPECIES_ORDER:
        r = mf_by_sp[sp]
        studies = ", ".join(f"`{s}`" for s in str(r["geo_studies"]).split(";"))
        n_ct_nat = len(str(r["native_sig_types"]).split(";"))
        n_ct_ort = len(str(r["ortholog_sig_types"]).split(";"))
        nat = f"`{int(r['native_sig_genes'])} × {n_ct_nat}` ({float(r['native_kappa_raw']):.2f} / {float(r['native_kappa_wz']):.2f})"
        ort = f"`{int(r['ortholog_sig_genes'])} × {n_ct_ort}` ({float(r['ortholog_kappa_raw']):.2f} / {float(r['ortholog_kappa_wz']):.2f})"
        lines.append(
            f"| {_SPECIES_DISPLAY[sp]} | {studies} | {int(r['n_donors_total'])} | {int(r['annotated_immune_cells']):,} "
            f"| `{r['native_de_method']}` | {nat} | {ort} | `{r['provenance_status']}` |"
        )

    pan_sig = pd.read_csv(SIG_DIR / "pan_mammal_pbmc_signature_ortholog.tsv", sep="\t", index_col=0)
    pan_vals = pan_sig.to_numpy(dtype=float)
    import numpy as np

    pan_kraw = float(np.linalg.cond(pan_vals))
    rm = np.mean(np.maximum(pan_vals, 0.0), axis=1)
    cf = float(np.median(rm)) + 1.0
    gw = np.power(rm + cf, 0.75)
    pan_w = pan_vals / gw[:, None]
    pan_z = (pan_w - pan_w.mean()) / pan_w.std(ddof=1)
    pan_kwz = float(np.linalg.cond(pan_z))
    n_mam_donors = int(mf[mf["species"] != "chicken"]["n_donors_total"].sum())
    n_mam_cells = int(mf[mf["species"] != "chicken"]["annotated_immune_cells"].sum())
    lines.append(
        f"| Pan-Mammal (6/6) | 6 mammals above | {n_mam_donors} | {n_mam_cells:,} "
        f"| Cross-species `p ≤ 0.05` + ≥5/6 peak | — | `{pan_sig.shape[0]} × {pan_sig.shape[1]}` ({pan_kraw:.2f} / {pan_kwz:.2f}) | `pan_mammal_shared_5ct` |"
    )
    lines.append("")
    lines.append(
        f"Source: `{MANIFEST_CSV}` and `{DONOR_CSV}` ({n_inc} included / {n_exc} excluded donor entries across {n_geo} GEO series)."
    )
    return "\n".join(lines)


def _md_lodo_best() -> str:
    lodo = pd.read_csv(SIG_DIR / LODO_CSV)
    sub = lodo[lodo["mode"] == "physiological"]
    lines = [
        "| Species (Donors) | Best Solver (by `rmse`) | `pearson_r` | `rmse` | `median_ct_r` | `mean_jsd` | `NNLS` `rmse` / `median_ct_r` | `NuSVR(γ=0)` `rmse` / `median_ct_r` |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for sp in _SPECIES_ORDER:
        g = sub[sub["species"] == sp]
        best = g.sort_values("rmse", ascending=True).iloc[0]
        nnls = g[g["solver"] == "NNLS"].iloc[0]
        ns0 = g[g["solver"] == "NuSVR_g000"].iloc[0]
        n_d = int(best["n_donors_eval"])
        sp_lbl = f"{sp.capitalize()} ({n_d})"
        bs_lbl = _SOLVER_DISPLAY.get(str(best["solver"]), f"`{best['solver']}`")
        lines.append(
            f"| {sp_lbl} | {bs_lbl} | `{float(best['pearson_r']):.3f}` | `{float(best['rmse']):.4f}` "
            f"| `{float(best['median_ct_r']):.3f}` | `{float(best['mean_jsd']):.4f}` "
            f"| `{float(nnls['rmse']):.4f}` / `{float(nnls['median_ct_r']):.3f}` "
            f"| `{float(ns0['rmse']):.4f}` / `{float(ns0['median_ct_r']):.3f}` |"
        )
    return "\n".join(lines)


def _md_loso_mean() -> str:
    loso = pd.read_csv(SIG_DIR / LOSO_CSV)
    sub = loso[(loso["mix_mode"] == "physiological") & (loso["is_mammal_loso"])]
    order = [
        ("phylo_weighted", "union"),
        ("phylo_weighted", "hierarchical"),
        ("phylo_weighted", "shared"),
        ("nearest", "union"),
        ("consensus_signature", "shared"),
    ]
    lines = [
        "| Method (`lineage_mode`) | Mean 6-Mammal `r` | Mean `ccc` | Mean `rmse` | Mean `median_ct_r` | Mean `jsd` | Per-Target `rmse` (Cattle / Swine / Mouse / Human / Horse / Dog) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for pm, lm in order:
        g = sub[(sub["phylo_mode"] == pm) & (sub["lineage_mode"] == lm)]
        if g.empty:
            continue
        by_t = {str(r["target_species"]): float(r["rmse"]) for _, r in g.iterrows()}
        pt = " / ".join(f"{by_t[t]:.3f}" for t in _LOSO_TARGET_ORDER)
        lines.append(
            f"| `{pm}` (`{lm}`) | `{g['pearson_r'].mean():.3f}` | `{g['lins_ccc'].mean():.3f}` "
            f"| `{g['rmse'].mean():.4f}` | `{g['median_ct_r'].mean():.3f}` | `{g['mean_jsd'].mean():.4f}` | `{pt}` |"
        )
    return "\n".join(lines)


def _md_ortholog_coverage() -> str:
    ort = pd.read_csv(ORTH_DIR / ORTH_TSV, sep="\t", dtype=str).fillna("")
    lines = [
        "| Species | Rows Counted | With Ensembl ID | Coverage | Notes |",
        "| :--- | :---: | :---: | :---: | :--- |",
    ]
    order = ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken", "goat", "sheep", "guinea_pig", "hamster"]
    for sp in order:
        if sp == "human":
            s = ort[ort["species"] == "human"]
            we = int((s["native_ensembl_ids"] != "").sum())
            pc_n = int((s["gene_type"] == "protein-coding").sum())
            pc_ens = int(((s["gene_type"] == "protein-coding") & (s["native_ensembl_ids"] != "")).sum())
            note = (
                f"All `orthology_type == \"self\"`; {pc_n:,} `protein-coding` "
                f"({pc_ens:,} with Ensembl ID)"
            )
            lines.append(f"| `human` | {len(s):,} | {we:,} | {we / len(s):.1%} | {note} |")
        else:
            s = ort[(ort["species"] == sp) & (ort["orthology_type"] == "ortholog_one2one")]
            we = int((s["native_ensembl_ids"] != "").sum())
            role = "reference" if sp in _SPECIES_ORDER else "transfer target"
            lines.append(f"| `{sp}` | {len(s):,} | {we:,} | {we / len(s):.1%} | `ortholog_one2one` ({role}) |")
    lines.append("")
    lines.append(f"Total rows in `{ORTH_TSV}`: **{len(ort):,}**.")
    return "\n".join(lines)


def _md_fit_thresholds() -> str:
    data = json.loads((SIG_DIR / FIT_JSON).read_text(encoding="utf-8"))
    th = data["thresholds"]
    gen = data["generic"]
    lines = [
        "| Species (`gene_space`) | `nu-svr` `fit_r_min` (spec/sens) | `nnls` `fit_r_min` (spec/sens) | `dwls` `fit_r_min` (spec/sens) | `music` `fit_r_min` (spec/sens) | `coverage_min` |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for sp in sorted(th.keys()):
        for gs in sorted(th[sp].keys()):
            row = th[sp][gs]
            cells = [
                f"`{row[s]['fit_r_min']:.3f}` ({row[s]['specificity_noise']:.3f}/{row[s]['sensitivity_true']:.3f})"
                for s in ("nu-svr", "nnls", "dwls", "music")
            ]
            cov = row["nu-svr"]["coverage_min"]
            lines.append(f"| `{sp}` (`{gs}`) | " + " | ".join(cells) + f" | `{cov:.2f}` |")
    gcells = [f"`{gen[s]['fit_r_min']:.3f}` (generic)" for s in ("nu-svr", "nnls", "dwls", "music")]
    lines.append("| `generic` fallback | " + " | ".join(gcells) + " | `0.50` |")
    return "\n".join(lines)


def build_sections() -> Dict[str, str]:
    return {
        "reference_library": _md_reference_library(),
        "lodo_best": _md_lodo_best(),
        "loso_mean": _md_loso_mean(),
        "ortholog_coverage": _md_ortholog_coverage(),
        "fit_thresholds": _md_fit_thresholds(),
    }


def replace_generated_blocks(readme_text: str, sections: Dict[str, str]) -> str:
    out = readme_text
    for name, body in sections.items():
        pattern = re.compile(
            rf"(<!-- BEGIN GENERATED: {re.escape(name)} -->\n)(?:(.*?)\n)?(<!-- END GENERATED: {re.escape(name)} -->)",
            re.DOTALL,
        )
        if not pattern.search(out):
            raise ValueError(f"Missing generated marker block '{name}' in {README_PATH}.")
        out = pattern.sub(lambda m, b=body: f"{m.group(1)}{b}\n{m.group(3)}", out, count=1)
    return out


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate or verify README.md tables from shipped source-of-truth files.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Exit non-zero if README.md differs from generated tables.")
    group.add_argument("--write", action="store_true", help="Update generated blocks in README.md in place.")
    args = parser.parse_args(argv)

    current = README_PATH.read_text(encoding="utf-8")
    sections = build_sections()
    updated = replace_generated_blocks(current, sections)

    if args.write:
        README_PATH.write_text(updated, encoding="utf-8")
        print(f"Updated {len(sections)} generated block(s) in {README_PATH}.")
        return 0

    if current != updated:
        diff = "".join(
            difflib.unified_diff(
                current.splitlines(keepends=True),
                updated.splitlines(keepends=True),
                fromfile="README.md",
                tofile="README.md (generated)",
            )
        )
        print("README.md generated tables are out of sync:\n" + diff, file=sys.stderr)
        return 1
    print("README.md generated tables are in sync.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
