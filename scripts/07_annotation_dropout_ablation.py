#!/usr/bin/env python3
"""Phase 6.6 real-cell validation for tiered NCBI + PANTHER gene-space harmonization.

Runs three pre-registered experiments on real annotated PBMC `.h5ad` intermediates:
  - Experiment A: Controlled annotation dropout (mouse, human; 20%/35%/50% masked, 5 seeds each)
  - Experiment B: Natural poor annotation (horse, dog, chicken; real tier-1 vs tier-1+2 vs tier-1+2+3 ± gate)
  - Experiment C: Cross-species 6-mammal LOSO (ortholog tier-1 vs panther tier-1+2 vs tier-1+2+3 gated)

Outputs:
  - src/phylodeconv/_data/signatures/benchmarks_panther_v060.csv  (summary mean ± sd + per-setting metrics)
  - Optional raw per-seed CSV when --raw-out is supplied.

Pre-registered decision rule (evaluated honestly; never tuned post hoc):
  - `gene_space="panther"` stays opt-in in all cases.
  - Recommended default for a species ONLY if mean LODO `rmse` improves AND `median_ct_r` does not drop > 0.02 vs ortholog space.
  - Tier 3 stays enabled only if Experiment A shows tier-3 does not hurt vs tier-1+2 at >= 35% dropout.
"""

from __future__ import annotations

import argparse
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from phylodeconv import (  # noqa: E402
    DWLSDeconvolver,
    FeatureMapper,
    NuSVRDeconvolver,
    PhyloDeconvolver,
    SignatureBuilder,
    evaluate_deconvolution,
    generate_pseudobulk,
    normalize_cpm,
)

MAMMALS = ["cattle", "swine", "mouse", "human", "horse", "dog"]


def _make_builder(species: str, family_min_coherence: float) -> SignatureBuilder:
    return SignatureBuilder(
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
        exclude_isgs=(species == "chicken"),
        enforce_lineage_specificity=True,
        allow_unthresholded_fallback=False,
        selection_metric="weighted_z",
        variance_weight_gamma=0.75,
        family_min_coherence=family_min_coherence,
    )


def _collapse_raw_counts(
    X_csr: sp.csr_matrix,
    genes: Sequence[str],
    mapper: FeatureMapper,
) -> Tuple[sp.csr_matrix, List[str], pd.Series, Dict[str, List[str]]]:
    """Collapse raw counts (cells x genes) to feature space (cells x features), returning member gene lists."""
    mapping = mapper.map_genes(genes)
    feat_to_cols: Dict[str, List[int]] = {}
    feat_members: Dict[str, List[str]] = {}
    feat_conf: Dict[str, float] = {}
    for col_idx, row in enumerate(mapping.itertuples(index=False)):
        fid = row.feature_id
        if fid is None or not isinstance(fid, str):
            continue
        feat_to_cols.setdefault(fid, []).append(col_idx)
        feat_members.setdefault(fid, []).append(str(row.gene))
        c = float(row.confidence)
        if fid not in feat_conf or c > feat_conf[fid]:
            feat_conf[fid] = c
    feat_ids = sorted(feat_to_cols.keys())
    if not feat_ids:
        return sp.csr_matrix((X_csr.shape[0], 0), dtype=np.float64), [], pd.Series(dtype=np.float64), {}
    row_ind: List[int] = []
    col_ind: List[int] = []
    for f_idx, fid in enumerate(feat_ids):
        for c_idx in feat_to_cols[fid]:
            row_ind.append(c_idx)
            col_ind.append(f_idx)
    agg = sp.csr_matrix(
        (np.ones(len(row_ind), dtype=np.float64), (row_ind, col_ind)),
        shape=(len(genes), len(feat_ids)),
        dtype=np.float64,
    )
    X_feat = (X_csr @ agg).tocsr()
    confs = pd.Series([feat_conf[fid] for fid in feat_ids], index=feat_ids, dtype=np.float64)
    return X_feat, feat_ids, confs, feat_members


def _build_dropout_df(
    base_df: pd.DataFrame,
    species: str,
    genes: Sequence[str],
    masked_set: set[str],
    mode: str,
) -> pd.DataFrame:
    """Build synthetic FeatureMapper table for Experiment A controlled symbol dropout.

    When a gene is masked to simulate an unannotated `LOC*` gene:
      - `tier1`: masked gene is dropped (simulates NCBI 1:1 failing on unannotated symbol).
      - `tier1_2`: masked gene recovered ONLY if it has a real PANTHER Tier-2 LDO to human.
      - `tier1_2_3_*`: masked gene recovered via Tier-2 LDO (if present) or real PANTHER subfamily (`PTHR#####:SF##`).
    """
    sp_df = base_df[base_df["species"].astype(str).str.lower() == species]
    by_tok: Dict[str, tuple] = {}
    for r in sp_df.itertuples(index=False):
        t = int(float(r.tier))
        for k in (str(r.native_gene_id).upper(), str(r.native_symbol).upper()):
            if not k:
                continue
            prev = by_tok.get(k)
            if prev is None or t < prev[0]:
                by_tok[k] = (t, str(r.feature_id), float(r.confidence), str(r.panther_family), str(r.panther_subfamily))

    rows = []
    for g in genes:
        gu = str(g).upper()
        if gu.startswith("ENS") and "." in gu:
            gu = gu.split(".", 1)[0]
        hit = by_tok.get(gu)
        if hit is None:
            continue
        orig_tier, orig_fid, orig_conf, fam, sf = hit
        is_masked = str(g) in masked_set
        if not is_masked:
            # Keep original real-world tier (tier 1 for 1:1 orthologs; optionally 2/3 if mode permits)
            if orig_tier == 1:
                rows.append((species, g, g, orig_fid, 1, 1.0, fam, sf))
            elif orig_tier == 2 and mode != "tier1":
                rows.append((species, g, g, orig_fid, 2, 0.8, fam, sf))
            elif orig_tier == 3 and mode.startswith("tier1_2_3"):
                rows.append((species, g, g, orig_fid, 3, 0.5, fam, sf))
        else:
            # Masked gene loses Tier-1 symbol identity; recover only via PANTHER LDO (T2) or subfamily (T3)
            if orig_tier == 2 and mode != "tier1":
                rows.append((species, g, g, orig_fid, 2, 0.8, fam, sf))
            elif mode.startswith("tier1_2_3") and sf:
                rows.append((species, g, g, sf, 3, 0.5, fam, sf))
    return pd.DataFrame(
        rows,
        columns=[
            "species",
            "native_gene_id",
            "native_symbol",
            "feature_id",
            "tier",
            "confidence",
            "panther_family",
            "panther_subfamily",
        ],
    )


def _eval_lodo_on_matrix(
    species: str,
    X_raw_csr: sp.csr_matrix,
    genes_raw: List[str],
    cts: np.ndarray,
    donors: np.ndarray,
    mapper: FeatureMapper,
    use_panther_gate: bool,
    coherence_min: float,
    n_mix_per_donor: int,
    seed: int,
) -> Dict[str, Dict[str, float]]:
    """Run leak-free LODO across all donors on raw counts collapsed by `mapper`."""
    uniq_donors = sorted(np.unique(donors))
    builder = _make_builder(species, family_min_coherence=coherence_min)
    solvers = {
        "DWLS": DWLSDeconvolver(n_subsamples=15, random_state=42),
        "NuSVR_g075": NuSVRDeconvolver(variance_weight_gamma=0.75, n_permutations=0),
    }

    # Collapse full raw count matrix once (pure deterministic per-gene sum — no label leakage!)
    X_feat, feat_ids, confs, _ = _collapse_raw_counts(X_raw_csr, genes_raw, mapper)
    if len(feat_ids) < 20:
        return {}

    # Also build raw CPM-per-gene snapshot for pre-collapse coherence gating
    gene_map_df = mapper.map_genes(genes_raw)
    fid_to_raw_idx: Dict[str, List[int]] = {}
    for g_i, fid in enumerate(gene_map_df["feature_id"]):
        if isinstance(fid, str) and fid.startswith("PTHR"):
            fid_to_raw_idx.setdefault(fid, []).append(g_i)

    pooled_true: Dict[str, List[pd.DataFrame]] = {sk: [] for sk in solvers}
    pooled_pred: Dict[str, List[pd.DataFrame]] = {sk: [] for sk in solvers}
    k_raws: List[float] = []
    k_wzs: List[float] = []
    n_genes_list: List[int] = []
    n_dropped_fams: List[int] = []

    for d_i, hold_d in enumerate(uniq_donors):
        tr_m = donors != hold_d
        te_m = donors == hold_d
        if int(np.sum(tr_m)) < 80 or int(np.sum(te_m)) < 50:
            continue

        # Pre-collapse member counts for tier-3 lineage coherence gate (train donors only — leak-free!)
        need_gate = use_panther_gate and coherence_min > 0.0
        uncollapsed_tr = (X_raw_csr[tr_m], genes_raw) if need_gate else None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                sres = builder.build(
                    X_feat[tr_m],
                    feat_ids,
                    cts[tr_m],
                    donors=donors[tr_m],
                    species=species,
                    gene_space="panther" if use_panther_gate else "ortholog",
                    uncollapsed_counts=uncollapsed_tr,
                    feature_members=fid_to_raw_idx if need_gate else None,
                    feature_confidences=confs,
                )
            except Exception:
                continue

        sig = sres.signature
        k_raws.append(float(np.linalg.cond(sig.to_numpy(dtype=np.float64))))
        _, _, kwz = builder._score_condition_numbers(sig.to_numpy(dtype=np.float64))
        k_wzs.append(kwz)
        n_genes_list.append(int(sig.shape[0]))
        n_dropped_fams.append(len(sres.dropped_families))

        te_cts = set(np.unique(cts[te_m]))
        common_cts = [c for c in sig.columns if c in te_cts]
        if len(common_cts) < 2:
            continue
        bulk_te, truth_te = generate_pseudobulk(
            X_feat[te_m],
            feat_ids,
            cts[te_m],
            n_mixtures=n_mix_per_donor,
            cells_per_mixture=1000,
            mode="physiological",
            random_state=seed + d_i * 31,
            allowed_types=common_cts,
        )
        # Ensure bulk is CPM normalized AFTER raw-count collapse
        bulk_te = normalize_cpm(bulk_te)
        fw_cand = confs.reindex(sig.index).fillna(1.0)
        fw = fw_cand if (use_panther_gate or not np.allclose(fw_cand.to_numpy(dtype=np.float64), 1.0)) else None

        for sk, solver in solvers.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                res = solver.deconvolve(bulk_te, sig, feature_weights=fw, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
            pred = res.fractions[common_cts].copy()
            rs = pred.sum(axis=1)
            pred = pred.div(np.where(rs > 1e-12, rs, 1.0), axis=0)
            tr = truth_te[common_cts].copy()
            trs = tr.sum(axis=1)
            tr = tr.div(np.where(trs > 1e-12, trs, 1.0), axis=0)
            pooled_true[sk].append(tr)
            pooled_pred[sk].append(pred)

    out: Dict[str, Dict[str, float]] = {}
    for sk in solvers:
        if not pooled_true[sk]:
            continue
        T_all = pd.concat(pooled_true[sk], ignore_index=True).fillna(0.0)
        P_all = pd.concat(pooled_pred[sk], ignore_index=True).fillna(0.0)
        # Re-normalize row sums over union of columns
        T_all = T_all.div(np.maximum(T_all.sum(axis=1), 1e-12), axis=0)
        P_all = P_all.div(np.maximum(P_all.sum(axis=1), 1e-12), axis=0)
        mg, _ = evaluate_deconvolution(T_all, P_all)
        out[sk] = {
            "n_genes_retained": float(np.mean(n_genes_list)),
            "n_features_input": float(len(feat_ids)),
            "n_dropped_families": float(np.mean(n_dropped_fams)),
            "kappa_raw": float(np.mean(k_raws)),
            "kappa_wz": float(np.mean(k_wzs)),
            "pearson_r": float(mg["pearson_r"]),
            "rmse": float(mg["rmse"]),
            "median_ct_r": float(mg["median_cell_type_pearson_r"]),
            "mean_jsd": float(mg["mean_jsd"]),
        }
    return out


_H5AD_CACHE: Dict[str, Tuple[sp.csr_matrix, List[str], np.ndarray, np.ndarray]] = {}
_PMAP_CACHE: Dict[str, pd.DataFrame] = {}


def _load_h5ad_cached(h5ad_dir: str, species: str) -> Tuple[sp.csr_matrix, List[str], np.ndarray, np.ndarray]:
    key = f"{h5ad_dir}:{species}"
    if key not in _H5AD_CACHE:
        import anndata as ad

        adata = ad.read_h5ad(Path(h5ad_dir) / f"{species}_annotated.h5ad")
        X_csr = sp.csr_matrix(adata.layers["counts"], dtype=np.float64)
        genes = [str(g) for g in adata.var_names]
        cts = adata.obs["cell_type"].to_numpy(dtype=str)
        donors = adata.obs["donor"].to_numpy(dtype=str)
        _H5AD_CACHE[key] = (X_csr, genes, cts, donors)
    return _H5AD_CACHE[key]


def _load_pmap_cached(pmap_path: str) -> pd.DataFrame:
    if pmap_path not in _PMAP_CACHE:
        _PMAP_CACHE[pmap_path] = pd.read_csv(pmap_path, sep="\t", dtype=str).fillna("")
    return _PMAP_CACHE[pmap_path]


def _run_exp_a_task(args: Tuple[str, str, str, float, int, str]) -> List[Dict[str, object]]:
    h5ad_dir, pmap_path, species, dropout, seed, mode = args
    X_csr, genes, cts, donors = _load_h5ad_cached(h5ad_dir, species)
    pm_df = _load_pmap_cached(pmap_path)

    rng = np.random.default_rng(seed)
    n_mask = int(round(len(genes) * dropout))
    masked_idx = rng.choice(len(genes), size=n_mask, replace=False)
    masked_set = {genes[i] for i in masked_idx}

    drop_df = _build_dropout_df(pm_df, species, genes, masked_set, mode)
    min_tier = 1 if mode == "tier1" else (2 if mode == "tier1_2" else 3)
    mapper = FeatureMapper.from_dataframe(species, drop_df, min_tier=min_tier)
    use_gate = mode == "tier1_2_3_gate"
    use_panther_feat = mode.startswith("tier1_2_3")
    coherence = 0.7 if use_gate else 0.0

    res = _eval_lodo_on_matrix(
        species,
        X_csr,
        genes,
        cts,
        donors,
        mapper,
        use_panther_gate=use_panther_feat,
        coherence_min=coherence,
        n_mix_per_donor=8,
        seed=seed * 17,
    )
    rows = []
    for sk, metrics in res.items():
        r: Dict[str, object] = {
            "experiment": "A_dropout",
            "species": species,
            "dropout_frac": dropout,
            "seed": seed,
            "mode": mode,
            "solver": sk,
        }
        r.update(metrics)
        rows.append(r)
    return rows


def _run_exp_b_task(args: Tuple[str, str, str, str]) -> List[Dict[str, object]]:
    h5ad_dir, pmap_path, species, mode = args
    X_csr, genes, cts, donors = _load_h5ad_cached(h5ad_dir, species)
    min_tier = 1 if mode == "tier1" else (2 if mode == "tier1_2" else 3)
    mapper = FeatureMapper.load(species, min_tier=min_tier, map_path=pmap_path)
    tier_rep = mapper.tier_report(genes)
    t_counts = {int(r["tier"]): int(r["n_genes"]) for _, r in tier_rep.iterrows()}

    use_panther_feat = mode.startswith("tier1_2_3")
    coherence = 0.7 if mode == "tier1_2_3_gate" else 0.0
    res = _eval_lodo_on_matrix(
        species,
        X_csr,
        genes,
        cts,
        donors,
        mapper,
        use_panther_gate=use_panther_feat,
        coherence_min=coherence,
        n_mix_per_donor=12,
        seed=42,
    )
    rows = []
    for sk, metrics in res.items():
        r: Dict[str, object] = {
            "experiment": "B_natural",
            "species": species,
            "dropout_frac": 0.0,
            "seed": 42,
            "mode": mode,
            "solver": sk,
            "input_t1": t_counts.get(1, 0),
            "input_t2": t_counts.get(2, 0),
            "input_t3": t_counts.get(3, 0),
        }
        r.update(metrics)
        rows.append(r)
    return rows


def _build_exp_c_species(
    args: Tuple[str, str, str, int, bool]
) -> Tuple[str, pd.DataFrame, pd.Series, pd.DataFrame, pd.DataFrame, int]:
    h5ad_dir, pmap_path, sp_name, min_tier, use_gate = args
    X_csr, genes, cts, donors = _load_h5ad_cached(h5ad_dir, sp_name)

    mapper = FeatureMapper.load(sp_name, min_tier=min_tier, map_path=pmap_path)
    X_feat, feat_ids, confs, _ = _collapse_raw_counts(X_csr, genes, mapper)
    gene_map_df = mapper.map_genes(genes)
    fid_to_raw_idx: Dict[str, List[int]] = {}
    for g_i, fid in enumerate(gene_map_df["feature_id"]):
        if isinstance(fid, str) and fid.startswith("PTHR"):
            fid_to_raw_idx.setdefault(fid, []).append(g_i)

    builder = _make_builder(sp_name, family_min_coherence=0.7 if use_gate else 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sres = builder.build(
            X_feat,
            feat_ids,
            cts,
            donors=donors,
            species=sp_name,
            gene_space="panther" if use_gate else "ortholog",
            uncollapsed_counts=(X_csr, genes) if use_gate else None,
            feature_members=fid_to_raw_idx if use_gate else None,
            feature_confidences=confs,
        )
    sig = sres.signature
    conf_sig = confs.reindex(sig.index).fillna(1.0)
    bulk_df, truth_df = generate_pseudobulk(
        X_feat,
        feat_ids,
        cts,
        n_mixtures=20,
        cells_per_mixture=1000,
        mode="physiological",
        random_state=123,
    )
    return sp_name, sig, conf_sig, normalize_cpm(bulk_df), truth_df, len(sres.dropped_families)


def _run_exp_c(h5ad_dir: str, pmap_path: str, workers: int, selected_modes: Optional[set[str]] = None) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    all_modes = (
        ("ortholog_tier1", 1, False),
        ("panther_tier1_2", 2, False),
        ("panther_tier1_2_3_gate", 3, True),
    )
    for mode, min_tier, use_gate in all_modes:
        if selected_modes and mode not in selected_modes:
            continue
        print(f"\n=== Experiment C (LOSO): {mode} ===", flush=True)
        sigs: Dict[str, pd.DataFrame] = {}
        confs_by_sp: Dict[str, pd.Series] = {}
        bulks: Dict[str, pd.DataFrame] = {}
        truths: Dict[str, pd.DataFrame] = {}
        dropped_by_sp: Dict[str, int] = {}

        tasks = [(h5ad_dir, pmap_path, sp_name, min_tier, use_gate) for sp_name in MAMMALS]
        with ProcessPoolExecutor(max_workers=max(1, min(workers, 3))) as ex:
            for sp_name, sig, conf_sig, bulk_cpm, truth_df, n_drop in ex.map(_build_exp_c_species, tasks):
                sigs[sp_name] = sig
                confs_by_sp[sp_name] = conf_sig
                bulks[sp_name] = bulk_cpm
                truths[sp_name] = truth_df
                dropped_by_sp[sp_name] = n_drop
                print(f"  Built {sp_name:7s} sig={sig.shape} dropped_fam={n_drop}", flush=True)

        for lmode in ("hierarchical", "shared"):
            pdec = PhyloDeconvolver(
                ortholog_signatures=sigs,
                deconvolver=NuSVRDeconvolver(variance_weight_gamma=0.75, n_permutations=0),
                tau_mya=45.0,
                exclude_inverted_markers=True,
                feature_weights_by_species=confs_by_sp if mode != "ortholog_tier1" else None,
            )
            for tgt in MAMMALS:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    pres = pdec.deconvolve(
                        bulks[tgt],
                        target_species=tgt,
                        mode="phylo_weighted",
                        lineage_mode=lmode,
                        already_human_orthologs=True,
                        exclude_self=True,
                    )
                common_cts = sorted(set(truths[tgt].columns).intersection(pres.fractions.columns))
                if len(common_cts) < 2:
                    continue
                T = truths[tgt][common_cts]
                P = pres.fractions[common_cts]
                T = T.div(np.maximum(T.sum(axis=1), 1e-12), axis=0)
                P = P.div(np.maximum(P.sum(axis=1), 1e-12), axis=0)
                mg, _ = evaluate_deconvolution(T, P)
                rows.append({
                    "experiment": "C_loso",
                    "species": tgt,
                    "dropout_frac": 0.0,
                    "seed": 123,
                    "mode": f"{mode}:{lmode}",
                    "solver": "PhyloNuSVR_g075",
                    "n_genes_retained": float(sigs[tgt].shape[0]),
                    "n_features_input": float(bulks[tgt].shape[0]),
                    "n_dropped_families": float(dropped_by_sp[tgt]),
                    "kappa_raw": float(np.linalg.cond(sigs[tgt].to_numpy(dtype=np.float64))),
                    "kappa_wz": np.nan,
                    "pearson_r": float(mg["pearson_r"]),
                    "rmse": float(mg["rmse"]),
                    "median_ct_r": float(mg["median_cell_type_pearson_r"]),
                    "mean_jsd": float(mg["mean_jsd"]),
                })
                print(
                    f"  {mode:24s} {lmode:12s} {tgt:7s} -> r={mg['pearson_r']:.3f} rmse={mg['rmse']:.4f} med_ct_r={mg['median_cell_type_pearson_r']:.3f}",
                    flush=True,
                )
    return rows


def _aggregate_summary(raw_df: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "n_genes_retained",
        "n_features_input",
        "n_dropped_families",
        "kappa_raw",
        "kappa_wz",
        "pearson_r",
        "rmse",
        "median_ct_r",
        "mean_jsd",
    ]
    present_metrics = [m for m in metrics if m in raw_df.columns]
    agg_rows: List[Dict[str, object]] = []
    for keys, grp in raw_df.groupby(["experiment", "species", "dropout_frac", "mode", "solver"], sort=True):
        exp_k, sp_k, drop_k, mode_k, sol_k = keys
        rec: Dict[str, object] = {
            "experiment": exp_k,
            "species": sp_k,
            "dropout_frac": float(drop_k),
            "mode": mode_k,
            "solver": sol_k,
            "n_seeds": int(len(grp)),
        }
        for col in ("input_t1", "input_t2", "input_t3"):
            if col in grp.columns and grp[col].notna().any():
                rec[col] = int(grp[col].dropna().iloc[0])
        for m in present_metrics:
            vals = grp[m].dropna().to_numpy(dtype=np.float64)
            rec[f"{m}_mean"] = round(float(np.mean(vals)), 5) if vals.size > 0 else np.nan
            rec[f"{m}_sd"] = round(float(np.std(vals, ddof=1)), 5) if vals.size > 1 else 0.0
        agg_rows.append(rec)
    return pd.DataFrame(agg_rows)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 6.6 real-cell PANTHER gene-space ablation.")
    parser.add_argument("--h5ad-dir", required=True, help="Directory with *_annotated.h5ad files.")
    parser.add_argument("--panther-map", required=True, help="Path to panther_feature_map.tsv.gz.")
    parser.add_argument(
        "--out-csv",
        default=str(REPO_ROOT / "src" / "phylodeconv" / "_data" / "signatures" / "benchmarks_panther_v060.csv"),
    )
    parser.add_argument("--raw-out", default=None, help="Optional CSV path for raw per-seed rows.")
    parser.add_argument("--raw-in", default=None, help="Comma-separated raw CSVs to merge into --out-csv without rerunning.")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--experiments", default="A,B,C", help="Comma-separated subset of A,B,C.")
    parser.add_argument("--species", default=None, help="Optional comma-separated species filter for Exp A/B.")
    parser.add_argument("--dropouts", default="0.20,0.35,0.50", help="Comma-separated dropout fractions for Exp A.")
    parser.add_argument("--seeds", default="0,1,2,3,4", help="Comma-separated seed indices (added to 100) for Exp A.")
    parser.add_argument("--exp-c-modes", default=None, help="Optional comma-separated Experiment C mode filter.")
    args = parser.parse_args(argv)

    if args.raw_in:
        in_paths = [Path(p.strip()) for p in args.raw_in.split(",") if p.strip()]
        raw_df = pd.concat([pd.read_csv(p) for p in in_paths], ignore_index=True)
        out_df = _aggregate_summary(raw_df)
        out_path = Path(args.out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_df.to_csv(out_path, index=False)
        print(f"Merged {len(in_paths)} raw CSV(s) ({len(raw_df)} raw rows) -> {len(out_df)} summary rows at {out_path}", flush=True)
        return 0

    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    exps = {e.strip().upper() for e in args.experiments.split(",") if e.strip()}
    sp_filter = [s.strip().lower() for s in args.species.split(",") if s.strip()] if args.species else None
    drop_list = [float(x) for x in args.dropouts.split(",") if x.strip()]
    seed_list = [int(x) for x in args.seeds.split(",") if x.strip()]
    c_modes = {m.strip() for m in args.exp_c_modes.split(",") if m.strip()} if args.exp_c_modes else None

    t0 = time.time()
    all_rows: List[Dict[str, object]] = []

    if "B" in exps:
        print("=== Experiment B: Natural poor annotation (horse, dog, chicken) ===", flush=True)
        b_species = sp_filter if sp_filter else ["horse", "dog", "chicken"]
        b_tasks = [
            (args.h5ad_dir, args.panther_map, sp, mode)
            for sp in b_species
            for mode in ("tier1", "tier1_2", "tier1_2_3_nogate", "tier1_2_3_gate")
        ]
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for chunk in ex.map(_run_exp_b_task, b_tasks):
                all_rows.extend(chunk)
                for r in chunk:
                    print(
                        f"  B {r['species']:7s} {r['mode']:16s} {r['solver']:10s} "
                        f"G={r['n_genes_retained']:.0f} rmse={r['rmse']:.4f} med_ct_r={r['median_ct_r']:.3f}",
                        flush=True,
                    )

    if "A" in exps:
        a_species = sp_filter if sp_filter else ["mouse", "human"]
        print(
            f"\n=== Experiment A: Controlled annotation dropout (species={a_species}, drops={drop_list}, seeds={seed_list}) ===",
            flush=True,
        )
        a_tasks = [
            (args.h5ad_dir, args.panther_map, sp, drop, 100 + s, mode)
            for sp in a_species
            for drop in drop_list
            for s in seed_list
            for mode in ("tier1", "tier1_2", "tier1_2_3_nogate", "tier1_2_3_gate")
        ]
        for sp_preload in a_species:
            _load_h5ad_cached(args.h5ad_dir, sp_preload)
        _load_pmap_cached(args.panther_map)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for idx, chunk in enumerate(ex.map(_run_exp_a_task, a_tasks), start=1):
                all_rows.extend(chunk)
                if idx % 4 == 0 or idx == len(a_tasks):
                    print(f"  Exp A progress: {idx}/{len(a_tasks)} tasks ({time.time() - t0:.1f}s)", flush=True)

    if "C" in exps:
        all_rows.extend(_run_exp_c(args.h5ad_dir, args.panther_map, args.workers, selected_modes=c_modes))

    raw_df = pd.DataFrame(all_rows)
    if args.raw_out:
        Path(args.raw_out).parent.mkdir(parents=True, exist_ok=True)
        raw_df.to_csv(args.raw_out, index=False)

    out_df = _aggregate_summary(raw_df)
    out_path = Path(args.out_csv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, index=False)
    print(f"\nWrote {len(out_df)} summary rows -> {out_path} (total {time.time() - t0:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
