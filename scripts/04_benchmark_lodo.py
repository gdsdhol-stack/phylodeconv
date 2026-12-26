"""Leak-free Leave-One-Donor-Out (LODO) and Leave-One-Species-Out (LOSO) benchmarks for v0.4.0."""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path
from typing import Dict, List

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phylodeconv.deconv import DWLSDeconvolver, MuSiCDeconvolver, NNLSDeconvolver, NuSVRDeconvolver
from phylodeconv.io import generate_pseudobulk, load_signature
from phylodeconv.metrics import evaluate_deconvolution
from phylodeconv.orthologs import OrthologMapper
from phylodeconv.phylo import PhyloDeconvolver
from phylodeconv.signature import SignatureBuilder

# Reuse ortholog mapping helper from 03_annotate_and_build
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("b03", str(Path(__file__).resolve().parent / "03_annotate_and_build.py"))
_b03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_b03)

SPECIES_ORDER = ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken"]
MAMMALS = ["cattle", "swine", "mouse", "human", "horse", "dog"]


def run_lodo(out_root: Path, species_list: List[str], n_mix_per_donor: int = 12, cells_per_mix: int = 1000) -> pd.DataFrame:
    rows: List[Dict[str, object]] = []

    for sp_name in species_list:
        sp_builder = SignatureBuilder(
            min_cells_per_type=40,
            min_cells_per_donor=5,
            min_log2fc=0.75,
            max_qval=0.01,
            min_pct_expressed=0.10,
            min_second_ratio=1.25,
            g_min=30,
            g_max=200,
            g_step=10,
            exclude_ribo_mito=True,
            exclude_cell_cycle=True,
            exclude_globin=True,
            exclude_sex_genes=True,
            exclude_ncrna=True,
            exclude_isgs=(sp_name == "chicken"),
            enforce_lineage_specificity=True,
            allow_unthresholded_fallback=False,
            selection_metric="weighted_z",
            variance_weight_gamma=0.75,
        )
        adata = ad.read_h5ad(out_root / "h5ad" / f"{sp_name}_annotated.h5ad")
        X = adata.layers["counts"].tocsr()
        genes = [str(g) for g in adata.var_names]
        cts = adata.obs["cell_type"].to_numpy(dtype=str)
        donors = adata.obs["donor"].to_numpy(dtype=str)
        uniq_donors = sorted(np.unique(donors))
        print(f"\n=== LODO CV: {sp_name} ({len(uniq_donors)} donors) ===", flush=True)

        # Accumulate pooled out-of-donor predictions per (mode, solver)
        pooled: Dict[tuple, Dict[str, List[pd.DataFrame]]] = {}

        for d_idx, test_d in enumerate(uniq_donors):
            test_mask = donors == test_d
            train_mask = ~test_mask
            X_tr, cts_tr, dnr_tr = X[train_mask], cts[train_mask], donors[train_mask]
            X_te, cts_te = X[test_mask], cts[test_mask]

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sig_res = sp_builder.build(X_tr, genes, cts_tr, donors=dnr_tr, species=sp_name, gene_space="native")
                var_tr = MuSiCDeconvolver.compute_cross_subject_variance(
                    X_tr, genes, cts_tr, dnr_tr, sig_res.signature.index, sig_res.signature.columns, single_donor_fallback="proxy"
                )
            sig = sig_res.signature
            sig_cts = list(sig.columns)
            # Evaluate on cell types present in held-out donor (>=5 cells) and in train signature
            te_cts = [ct for ct in sig_cts if int(np.sum(cts_te == ct)) >= 5]
            if len(te_cts) < 3:
                print(f"  [skip donor {test_d}: only {len(te_cts)} cell types >=5 cells]", flush=True)
                continue

            for mode in ("physiological", "dirichlet"):
                bulk, truth_sub = generate_pseudobulk(
                    X_te, genes, cts_te,
                    n_mixtures=n_mix_per_donor,
                    cells_per_mixture=cells_per_mix,
                    mode=mode,
                    allowed_types=te_cts,
                    random_state=100 + d_idx * 17 + (0 if mode == "physiological" else 1),
                )
                # Align truth columns to full signature cell types (0 for absent cell types in donor)
                truth = truth_sub.reindex(columns=sig_cts, fill_value=0.0)
                bulk.columns = [f"{test_d}__{c}" for c in bulk.columns]
                truth.index = bulk.columns

                solvers = {
                    "NuSVR_g075": lambda b, s, v: NuSVRDeconvolver(variance_weight_gamma=0.75, backend="primal", n_permutations=0).deconvolve(b, s),
                    "NuSVR_g000": lambda b, s, v: NuSVRDeconvolver(variance_weight_gamma=0.0, backend="primal", n_permutations=0).deconvolve(b, s),
                    "DWLS": lambda b, s, v: DWLSDeconvolver(n_subsamples=25, random_state=42).deconvolve(b, s),
                    "MuSiC": lambda b, s, v: MuSiCDeconvolver().deconvolve(b, s, cross_subject_var=v),
                    "NNLS": lambda b, s, v: NNLSDeconvolver().deconvolve(b, s),
                }
                for sname, fn in solvers.items():
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        res = fn(bulk, sig, var_tr)
                    key = (mode, sname)
                    if key not in pooled:
                        pooled[key] = {"truth": [], "pred": [], "n_donors": 0}
                    pooled[key]["truth"].append(truth)
                    pooled[key]["pred"].append(res.fractions[sig_cts])
                    pooled[key]["n_donors"] += 1

        for (mode, sname), bundle in sorted(pooled.items()):
            T = pd.concat(bundle["truth"], axis=0)
            P = pd.concat(bundle["pred"], axis=0)
            # Use common cell types across all evaluated folds for simplex metrics (JSD/Aitchison),
            # and all fold-aligned finite values for global RMSE / per-cell-type r.
            common_cols = [c for c in T.columns if T[c].notna().all() and P[c].notna().all()]
            T_np = T.to_numpy(dtype=np.float64)
            P_np = P.to_numpy(dtype=np.float64)
            ok_2d = np.isfinite(T_np) & np.isfinite(P_np)
            t_flat, p_flat = T_np[ok_2d], P_np[ok_2d]
            keep_c = np.nansum(T_np, axis=0) > 0
            from phylodeconv.metrics import lins_ccc as _lins_ccc
            glob_r = float(np.corrcoef(t_flat, p_flat)[0, 1]) if len(t_flat) >= 2 else np.nan
            glob_ccc = float(_lins_ccc(t_flat, p_flat)) if len(t_flat) >= 2 else np.nan
            glob_rmse = float(np.sqrt(np.mean((t_flat - p_flat) ** 2))) if len(t_flat) >= 1 else np.nan
            samp_rmses = [
                float(np.sqrt(np.mean((T_np[i, ok_2d[i]] - P_np[i, ok_2d[i]]) ** 2)))
                for i in range(T_np.shape[0]) if ok_2d[i].any()
            ]
            # Compute per-cell-type r/rho strictly over folds where the cell type was modeled
            ct_rs, ct_rhos = [], []
            for c in T.columns[keep_c]:
                ok = T[c].notna() & P[c].notna()
                if int(ok.sum()) >= 5 and float(T.loc[ok, c].std()) > 1e-12 and float(P.loc[ok, c].std()) > 1e-12:
                    ct_rs.append(float(np.corrcoef(T.loc[ok, c], P.loc[ok, c])[0, 1]))
                    from scipy import stats as _st
                    ct_rhos.append(float(_st.spearmanr(T.loc[ok, c], P.loc[ok, c]).statistic))
            gm_common, _ = evaluate_deconvolution(T[common_cols], P[common_cols]) if common_cols else ({"mean_jsd": np.nan, "mean_aitchison": np.nan}, None)
            row = {
                "species": sp_name,
                "n_donors_eval": bundle["n_donors"],
                "n_mixtures": int(T.shape[0]),
                "n_cell_types": int(keep_c.sum()),
                "n_common_types": len(common_cols),
                "mode": mode,
                "solver": sname,
                "pearson_r": round(glob_r, 4),
                "lins_ccc": round(glob_ccc, 4),
                "rmse": round(glob_rmse, 4),
                "mean_sample_rmse": round(float(np.mean(samp_rmses)), 4),
                "median_ct_r": round(float(np.median(ct_rs)), 4) if ct_rs else np.nan,
                "mean_ct_r": round(float(np.mean(ct_rs)), 4) if ct_rs else np.nan,
                "median_ct_rho": round(float(np.median(ct_rhos)), 4) if ct_rhos else np.nan,
                "mean_jsd": round(float(gm_common["mean_jsd"]), 4),
                "mean_aitchison": round(float(gm_common["mean_aitchison"]), 4),
            }
            rows.append(row)
            if mode == "physiological":
                print(
                    f"  [{mode:>13s}] {sname:>10s}: r={row['pearson_r']:.3f} ccc={row['lins_ccc']:.3f} "
                    f"rmse={row['rmse']:.4f} med_ct_r={row['median_ct_r']:.3f} jsd={row['mean_jsd']:.4f}",
                    flush=True,
                )

    return pd.DataFrame(rows)


def run_loso(out_root: Path, sig_dir: Path, allow_symbol_match: bool, n_mix: int = 25, cells_per_mix: int = 1000) -> pd.DataFrame:
    mapper = OrthologMapper()
    sigs = {sp: load_signature(sp, gene_space="ortholog", signatures_dir=sig_dir) for sp in MAMMALS}
    pdec = PhyloDeconvolver(sigs, tau_mya=45.0, exclude_inverted_markers=True)
    rows: List[Dict[str, object]] = []

    for tgt in SPECIES_ORDER:
        adata = ad.read_h5ad(out_root / "h5ad" / f"{tgt}_annotated.h5ad")
        X_cnt = adata.layers["counts"].tocsr()
        native_genes = [str(g) for g in adata.var_names]
        cts = adata.obs["cell_type"].to_numpy(dtype=str)
        X_ort, ort_genes, _, _ = _b03.map_counts_to_human(X_cnt, native_genes, tgt, mapper, allow_symbol_match=allow_symbol_match)
        print(f"\n=== LOSO CV: target={tgt} (exclude_self=True, refs=mammals) ===", flush=True)

        configs = [
            ("nearest", "union"),
            ("phylo_weighted", "hierarchical"),
            ("phylo_weighted", "shared"),
            ("phylo_weighted", "union"),
            ("consensus_signature", "shared"),
        ]
        for mix_mode in ("physiological", "dirichlet"):
            bulk, truth = generate_pseudobulk(
                X_ort, ort_genes, cts,
                n_mixtures=n_mix,
                cells_per_mixture=cells_per_mix,
                mode=mix_mode,
                random_state=2025 if mix_mode == "physiological" else 2026,
            )
            for pmode, lmode in configs:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    res = pdec.deconvolve(
                        bulk,
                        target_species=tgt,
                        mode=pmode,
                        lineage_mode=lmode,
                        exclude_self=(tgt in MAMMALS),
                        already_human_orthologs=True,
                    )
                shared_cts = sorted(set(truth.columns) & set(res.fractions.columns))
                # Score on common cell types (note: renormalizing not forced; honest raw comparison vs truth)
                gm, _ = evaluate_deconvolution(truth[shared_cts], res.fractions[shared_cts])
                row = {
                    "target_species": tgt,
                    "is_mammal_loso": tgt in MAMMALS,
                    "mix_mode": mix_mode,
                    "phylo_mode": pmode,
                    "lineage_mode": lmode,
                    "n_eval_types": len(shared_cts),
                    "eval_types": ";".join(shared_cts),
                    "pearson_r": round(float(gm["pearson_r"]), 4),
                    "lins_ccc": round(float(gm["lins_ccc"]), 4),
                    "rmse": round(float(gm["rmse"]), 4),
                    "median_ct_r": round(float(gm["median_cell_type_pearson_r"]), 4),
                    "mean_jsd": round(float(gm["mean_jsd"]), 4),
                    "mean_aitchison": round(float(gm["mean_aitchison"]), 4),
                }
                rows.append(row)
                if mix_mode == "physiological":
                    print(
                        f"  {pmode:>19s}/{lmode:<12s} ({len(shared_cts)} ct): r={row['pearson_r']:.3f} "
                        f"rmse={row['rmse']:.4f} med_ct_r={row['median_ct_r']:.3f} jsd={row['mean_jsd']:.4f}",
                        flush=True,
                    )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_root", type=Path)
    ap.add_argument("sig_dir", type=Path)
    ap.add_argument("--allow-symbol-match", action="store_true")
    ap.add_argument("--species", nargs="*", default=SPECIES_ORDER)
    ap.add_argument("--skip-lodo", action="store_true")
    ap.add_argument("--skip-loso", action="store_true")
    ap.add_argument("--tag", type=str, default="")
    args = ap.parse_args()

    bench_dir = args.out_root / "benchmarks"
    bench_dir.mkdir(parents=True, exist_ok=True)
    if not args.skip_lodo:
        df_lodo = run_lodo(args.out_root, args.species)
        if args.tag:
            df_lodo.to_csv(bench_dir / f"lodo_{args.tag}.csv", index=False)
            print(f"\nSaved {bench_dir / f'lodo_{args.tag}.csv'} ({len(df_lodo)} rows)", flush=True)
        else:
            df_lodo.to_csv(bench_dir / "lodo_v040.csv", index=False)
            df_lodo.to_csv(args.sig_dir / "benchmarks_lodo_v040.csv", index=False)
            print(f"\nSaved {args.sig_dir / 'benchmarks_lodo_v040.csv'} ({len(df_lodo)} rows)", flush=True)
    if not args.skip_loso:
        df_loso = run_loso(args.out_root, args.sig_dir, allow_symbol_match=args.allow_symbol_match)
        df_loso.to_csv(bench_dir / "loso_v040.csv", index=False)
        df_loso.to_csv(args.sig_dir / "benchmarks_loso_v040.csv", index=False)
        print(f"Saved {args.sig_dir / 'benchmarks_loso_v040.csv'} ({len(df_loso)} rows)", flush=True)


if __name__ == "__main__":
    main()
