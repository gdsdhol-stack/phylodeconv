"""Apply verified cluster annotations, build v0.4.0 signatures, variances, pan_mammal, and manifest.

Uses donor-balanced pseudobulk averaging and donor-level Welch t-tests wherever >=3 donors
have >=5 cells per cell type. Saves annotated `.h5ad` files and full ortholog pseudobulks
to scratch so `04_benchmark_lodo.py` can run strict Leave-One-Donor-Out CV without leakage.
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phylodeconv.deconv import MuSiCDeconvolver
from phylodeconv.orthologs import OrthologMapper
from phylodeconv.signature import SignatureBuilder, SignatureResult

SPECIES_ORDER = ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken"]
MAMMALS = ["cattle", "swine", "mouse", "human", "horse", "dog"]

SPECIES_PROVENANCE: Dict[str, Dict[str, str]] = {
    "cattle": {
        "geo_studies": "GSE166245;GSE338587",
        "provenance_status": "healthy_control_pbmc_multi_study",
        "base_notes": "GSE166245 GSM5066754 CO (10x v3) + GSE338587 PFTN0205/PFTN0305/PFTN0350 pair-fed thermoneutral controls (DNBelab C4). Excluded GSE225962 GSM7061075_C (exact duplicate of GSE166245 CO, bc_ov=1.0, pb_r=1.0) and GSE218065 GSM6734048 (1,154 cells, no neutrophils).",
    },
    "swine": {
        "geo_studies": "GSE164263;GSE220297",
        "provenance_status": "healthy_control_pbmc_multi_study",
        "base_notes": "GSE164263 GSM5005383/GSM5005384 (Gottingen minipig PBS controls) + GSE220297 GSM6797942/GSM6797943 (6m healthy).",
    },
    "mouse": {
        "geo_studies": "GSE343642;GSE353538",
        "provenance_status": "healthy_spf_control_pbmc_multi_study",
        "base_notes": "GSE343642 GSM9959047/GSM9959048 (Control Rep1/Rep2) + GSE353538 GSM10178093/GSM10178094/GSM10178095 (SPF).",
    },
    "human": {
        "geo_studies": "GSE135779;GSE220297",
        "provenance_status": "healthy_adult_pbmc_multi_study",
        "base_notes": "GSE135779 adult healthy donors aHD1/aHD3/aHD4/aHD5/aHD6 (GSM4029940/942/947/948/949, verified healthy controls from SLE study) + GSE220297 GSM6797944/GSM6797945.",
    },
    "horse": {
        "geo_studies": "GSE148416",
        "provenance_status": "healthy_pbmc_single_study",
        "base_notes": "GSE148416 all 7 healthy horses s1-s7 (GSM4468651-GSM4468657, ages 6-10, 4M/3F, ESAT). Note: GSE167260 GSM5100473 is a reanalysis of GSE148416 s1, not an independent donor.",
    },
    "dog": {
        "geo_studies": "GSE301630;GSE313451",
        "provenance_status": "healthy_control_pbmc_multi_study",
        "base_notes": "GSE301630 Healthy1-Healthy6 (GSM9086671-GSM9086676) + GSE313451 uninfected control dogs HC/H3 (GSM9368228/GSM9368229). Excluded GSE225599 (CanFam3.1 CD79A/ribosomal annotation artifact).",
    },
    "chicken": {
        "geo_studies": "GSE220071;GSE224329",
        "provenance_status": "unstimulated_healthy_pbmc_multi_study",
        "base_notes": "Strictly unstimulated baseline: GSE220071 GSM6784607 Mock (day 0, SPF male; post-vaccine In4/Live4 dropped) + GSE224329 3 independent healthy Bovans Robust PBMC replicates (S1-S3; S4 excluded as technical duplicate of S3).",
    },
}

EXCLUDED_LABELS = {"Unknown", "Unassigned", "Doublet", "Erythrocyte", "Proliferating", "LowQC", "Platelet_Debris"}


def map_counts_to_human(
    X_csr: sp.csr_matrix,
    native_genes: List[str],
    species: str,
    mapper: OrthologMapper,
    allow_symbol_match: bool,
) -> Tuple[sp.csr_matrix, List[str], Dict[str, object], Dict[str, str]]:
    """Map raw counts (cells x genes) to human symbols by summing mapped duplicates."""
    mapped, stats = mapper.map_genes_to_human(
        native_genes,
        species=species,
        allow_symbol_match=allow_symbol_match,
    )
    # Identify which targets were mapped solely via symbol fallback (not strict 1:1)
    strict_mapped, _ = mapper.map_genes_to_human(
        native_genes,
        species=species,
        allow_symbol_match=False,
    )
    fallback_genes: Dict[str, str] = {}
    for ng, mg, sg in zip(native_genes, mapped, strict_mapped):
        if mg is not None and sg is None:
            fallback_genes[mg] = ng

    keep_cols: List[int] = []
    target_syms: List[str] = []
    for i, mg in enumerate(mapped):
        if mg is not None:
            keep_cols.append(i)
            target_syms.append(mg)

    X_sub = X_csr[:, keep_cols].tocsr().astype(np.float64)
    seen: Dict[str, int] = {}
    col_map = np.empty(len(target_syms), dtype=np.int64)
    uniq: List[str] = []
    for j, g in enumerate(target_syms):
        if g not in seen:
            seen[g] = len(uniq)
            uniq.append(g)
        col_map[j] = seen[g]
    P = sp.csr_matrix(
        (np.ones(len(target_syms), dtype=np.float64), (np.arange(len(target_syms), dtype=np.int64), col_map)),
        shape=(len(target_syms), len(uniq)),
    )
    X_ort = (X_sub @ P).tocsr()
    # Keep only genes with nonzero total expression
    gsum = np.asarray(X_ort.sum(axis=0)).ravel()
    nz = gsum > 0
    X_ort = X_ort[:, nz].tocsr()
    uniq = [g for g, flag in zip(uniq, nz) if flag]

    info = {
        "n_input_genes": stats.n_input_genes,
        "n_mapped_genes": stats.n_mapped_genes,
        "n_unique_targets": len(uniq),
        "mapped_fraction": round(stats.mapped_fraction, 4),
        "n_symbol_fallback_total": stats.n_symbol_fallback,
        "n_collapsed_duplicates": stats.n_collapsed_duplicates,
        "allow_symbol_match": allow_symbol_match,
    }
    return X_ort, uniq, info, fallback_genes


def compute_donor_balanced_pseudobulk(
    X_csr: sp.csr_matrix,
    genes: List[str],
    cell_types: np.ndarray,
    donors: np.ndarray,
    min_cells_per_donor: int = 5,
    target_sum: float = 1e6,
) -> pd.DataFrame:
    lib = np.asarray(X_csr.sum(axis=1)).ravel().astype(np.float64)
    good = lib > 0
    X = sp.diags(target_sum / lib[good]) @ X_csr[good].astype(np.float64)
    cts = cell_types[good]
    dnrs = donors[good]
    uniq_cts = sorted(np.unique(cts))
    mat = np.zeros((len(genes), len(uniq_cts)), dtype=np.float64)
    for j, ct in enumerate(uniq_cts):
        idx = np.where(cts == ct)[0]
        sub = X[idx]
        d_ct = dnrs[idx]
        d_means = []
        for d in sorted(np.unique(d_ct)):
            dm = d_ct == d
            if int(np.sum(dm)) >= min_cells_per_donor:
                d_means.append(np.asarray(sub[dm].mean(axis=0)).ravel())
        if d_means:
            mat[:, j] = np.vstack(d_means).mean(axis=0)
        else:
            mat[:, j] = np.asarray(sub.mean(axis=0)).ravel()
    return pd.DataFrame(mat, index=pd.Index(genes, name="gene"), columns=uniq_cts)


def write_purity_report(adata: ad.AnnData, out_path: Path) -> None:
    lines: List[str] = []
    sp_name = str(adata.obs["species"].iloc[0])
    lines.append(f"=== ANNOTATED PURITY: {sp_name} | cells={adata.n_obs} ===")
    ct_donor = pd.crosstab(adata.obs["cell_type"], adata.obs["donor"])
    lines.append("\nCell counts by cell_type x donor:")
    lines.append(ct_donor.to_string())
    ct_study = pd.crosstab(adata.obs["cell_type"], adata.obs["study"])
    lines.append("\nCell counts by cell_type x study:")
    lines.append(ct_study.to_string())

    # Mean CPM of key lineage sanity markers
    check_genes = [
        "MS4A1", "CD79A", "CD79B", "BCL11A", "PAX5", "JCHAIN", "MZB1",
        "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "TRDC", "WC1", "IL7R", "TCF7",
        "NKG7", "GNLY", "KLRD1", "NCR1", "PRF1", "GZMA",
        "LYZ", "CD14", "CSF1R", "S100A8", "S100A9", "TLR4", "MAFB",
        "FLT3", "FCER1A", "XCR1", "CADM1", "IRF8", "TCF4",
        "CSF3R", "CXCR2", "MMP9", "CATHL1", "CATHL2",
        "ITGA2B", "ITGB3", "ITGAV", "PPBP", "PF4",
    ]
    g_upper = {g.upper(): i for i, g in enumerate(adata.var_names)}
    present = [(g, g_upper[g.upper()]) for g in check_genes if g.upper() in g_upper]
    X_cnt = adata.layers["counts"].tocsr().astype(np.float64)
    lib = np.asarray(X_cnt.sum(axis=1)).ravel()
    X_cpm = sp.diags(1e6 / np.maximum(lib, 1.0)) @ X_cnt
    cts = sorted(adata.obs["cell_type"].unique())
    rows = []
    for ct in cts:
        m = (adata.obs["cell_type"] == ct).to_numpy()
        vals = np.asarray(X_cpm[m][:, [i for _, i in present]].mean(axis=0)).ravel()
        rows.append(pd.Series(vals, index=[g for g, _ in present], name=ct))
    df_m = pd.DataFrame(rows).round(1)
    lines.append("\nMean CPM of canonical lineage markers:")
    lines.append(df_m.T.to_string())
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _summarize_variance(var_df: pd.DataFrame, sig_df: pd.DataFrame) -> Dict[str, object]:
    stats = {}
    for ct in sig_df.columns:
        v = var_df[ct].to_numpy(dtype=np.float64)
        mu = sig_df[ct].to_numpy(dtype=np.float64)
        zero_frac = float((v <= 0).mean())
        pos = mu > 1.0
        cv2 = v[pos] / (mu[pos] ** 2) if np.any(pos) else np.array([0.0])
        stats[ct] = {
            "n_donors": int(var_df.attrs.get("donor_counts", {}).get(ct, -1)),
            "zero_frac": round(zero_frac, 3),
            "median_cv2": round(float(np.median(cv2)), 3),
        }
    return stats


def _pick_curve_row(sig_res: SignatureResult) -> Dict[str, float]:
    row = sig_res.condition_curve[sig_res.condition_curve["g_per_type"] == sig_res.best_g]
    if len(row) == 0:
        return {"raw": np.nan, "norm": np.nan, "wz": np.nan}
    r = row.iloc[0]
    return {
        "raw": float(r["condition_number"]),
        "norm": float(r["norm_condition_number"]),
        "wz": float(r["weighted_z_condition_number"]),
    }


def build_pan_mammal(
    pb_by_species: Dict[str, pd.DataFrame],
    var_by_species: Dict[str, pd.DataFrame],
    builder: SignatureBuilder,
    dest_dir: Path,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build pan_mammal_pbmc_signature_ortholog.tsv directly from full 6-mammal pseudobulks."""
    common_cts = sorted(set.intersection(*(set(pb_by_species[sp].columns) for sp in MAMMALS)))
    common_genes = sorted(set.intersection(*(set(pb_by_species[sp].index) for sp in MAMMALS)))
    print(f"\n>>> Building pan_mammal from {len(MAMMALS)} mammals: {len(common_genes)} shared genes x {len(common_cts)} shared cell types ({common_cts})", flush=True)

    # Filter disallowed genes using SignatureBuilder rules
    allowed_genes = [g for g in common_genes if builder._gene_allowed(g)]
    n_c = len(common_cts)

    # Equal-weight per-species mean CPM across mammals, plus between-species variance
    sp_mats = np.stack([pb_by_species[sp].loc[allowed_genes, common_cts].to_numpy(dtype=np.float64) for sp in MAMMALS], axis=0)
    mean_cpm = sp_mats.mean(axis=0)
    var_across_sp = sp_mats.var(axis=0, ddof=1)

    # Rank markers per cell type by log2FC * log2(second_ratio + 1) AND cross-species consistency
    per_ct_ranked: Dict[str, List[int]] = {}
    for j, ct in enumerate(common_cts):
        others = [k for k in range(n_c) if k != j]
        ct_mean = mean_cpm[:, j]
        rest_mean = mean_cpm[:, others].mean(axis=1)
        second_max = mean_cpm[:, others].max(axis=1)
        l2fc = np.log2((ct_mean + 1.0) / (rest_mean + 1.0))
        sr = (ct_mean + 1.0) / (second_max + 1.0)

        # Require peak in ct for >= 5/6 mammals and positive median log2FC across mammals
        sp_l2fcs = np.log2((sp_mats[:, :, j] + 1.0) / (sp_mats[:, :, others].mean(axis=2) + 1.0))
        n_peak_match = (sp_mats.argmax(axis=2) == j).sum(axis=0)
        min_sp_l2fc = sp_l2fcs.min(axis=0)
        med_sp_l2fc = np.median(sp_l2fcs, axis=0)
        lineage_ok = np.array([not builder._is_forbidden_for_lineage(g, ct) for g in allowed_genes], dtype=bool)
        # Guard against known clade-inverted markers in pan_mammal transfer
        inv_guard = np.array(
            [not (g.upper() in ("CD4", "CD8A", "CD8B") and n_peak_match[i] < len(MAMMALS)) for i, g in enumerate(allowed_genes)],
            dtype=bool,
        )

        # Also run one-sample t-test across the 6 mammals on log2FC > 0
        from scipy import stats
        t_vals, p_vals = stats.ttest_1samp(sp_l2fcs, popmean=0.0, axis=0, alternative="greater")
        t_vals = np.nan_to_num(t_vals, nan=0.0)
        p_vals = np.nan_to_num(p_vals, nan=1.0)

        # Use nominal p<=0.05 alongside strict 5/6-mammal peak agreement & min_sp_l2fc>=0.0
        # (BH-FDR across 8,400+ genes at n=6 species, df=5 loses canonical markers like FLT3/XCR1/CD19/CD79B).
        keep = (
            lineage_ok
            & inv_guard
            & (n_peak_match >= 5)
            & (med_sp_l2fc >= 0.75)
            & (min_sp_l2fc >= 0.0)
            & (sr >= 1.25)
            & (ct_mean >= 10.0)
            & (p_vals <= 0.05)
        )
        cand = np.where(keep)[0]
        score = l2fc[cand] * np.log2(sr[cand] + 1.0) * (n_peak_match[cand] / len(MAMMALS))
        order = np.argsort(-score)
        per_ct_ranked[ct] = [int(cand[k]) for k in order]
        print(f"  pan_mammal {ct}: {len(cand)} conserved markers (top 5: {[allowed_genes[i] for i in per_ct_ranked[ct][:5]]})", flush=True)

    curve_rows = []
    best_metric = np.inf
    best_g = builder.g_min
    best_idx: List[int] = []
    for g_size in range(builder.g_min, builder.g_max + 1, builder.g_step):
        union_idx: List[int] = []
        seen = set()
        for ct in common_cts:
            for idx in per_ct_ranked[ct][:g_size]:
                if idx not in seen:
                    seen.add(idx)
                    union_idx.append(idx)
        if len(union_idx) < n_c:
            continue
        S_mat = mean_cpm[union_idx, :]
        k_raw, k_norm, k_wz = builder._score_condition_numbers(S_mat)
        curve_rows.append({
            "g_per_type": g_size,
            "n_genes": len(union_idx),
            "condition_number": k_raw,
            "norm_condition_number": k_norm,
            "weighted_z_condition_number": k_wz,
            "species": "pan_mammal",
            "gene_space": "ortholog",
        })
        if k_wz < best_metric:
            best_metric = k_wz
            best_g = g_size
            best_idx = union_idx

    pan_sig = pd.DataFrame(mean_cpm[best_idx, :], index=pd.Index([allowed_genes[i] for i in best_idx], name="gene"), columns=common_cts)
    pan_var = pd.DataFrame(var_across_sp[best_idx, :], index=pan_sig.index, columns=common_cts)
    pan_curve = pd.DataFrame(curve_rows)

    pan_sig.to_csv(dest_dir / "pan_mammal_pbmc_signature_ortholog.tsv", sep="\t", float_format="%.4f")
    pan_var.to_csv(dest_dir / "pan_mammal_pbmc_variance_ortholog.tsv", sep="\t", float_format="%.4f")
    print(f"  Saved pan_mammal: shape={pan_sig.shape}, best_g={best_g}, kappa_wz={best_metric:.3f}", flush=True)
    return pan_sig, pan_var, pan_curve


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_root", type=Path)
    ap.add_argument("annotation_map", type=Path)
    ap.add_argument("dest_sig_dir", type=Path)
    ap.add_argument("--allow-symbol-match", action="store_true", help="Enable conserved protein-coding/IG/TCR symbol fallback for ortholog mapping.")
    ap.add_argument("--species", nargs="*", default=SPECIES_ORDER)
    ap.add_argument("--dry-run", action="store_true", help="Build and inspect without overwriting dest_sig_dir.")
    args = ap.parse_args()

    ann_cfg = json.loads(args.annotation_map.read_text())
    qc_summary = json.loads((args.out_root / "qc" / "qc_summary.json").read_text())
    mapper = OrthologMapper()

    builder = SignatureBuilder(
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
        enforce_lineage_specificity=True,
        allow_unthresholded_fallback=False,
        selection_metric="weighted_z",
        variance_weight_gamma=0.75,
    )

    dest = args.dest_sig_dir
    if not args.dry_run:
        dest.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    all_curves = []
    non_1to1_manifest: Dict[str, object] = {}
    pb_by_species: Dict[str, pd.DataFrame] = {}
    var_ort_by_species: Dict[str, pd.DataFrame] = {}

    for sp_name in args.species:
        cfg = ann_cfg[sp_name]
        cl_map: Dict[str, str] = {str(k): str(v) for k, v in cfg["cluster_map"].items()}
        adata = ad.read_h5ad(args.out_root / "h5ad" / f"{sp_name}_qc.h5ad")
        present_cls = set(adata.obs["leiden"].astype(str).unique())

        # Start with top-level cluster map, then apply deterministic subcluster overrides
        cell_type_series = pd.Series(index=adata.obs_names, dtype="object")
        for cl_id, lbl in cl_map.items():
            cell_type_series.loc[adata.obs["leiden"].astype(str) == cl_id] = lbl

        covered = set(cl_map.keys())
        for sc_rule in cfg.get("subclusters", []):
            src_cls = [str(c) for c in sc_rule["clusters"]]
            covered.update(src_cls)
            sub_mask = adata.obs["leiden"].astype(str).isin(src_cls)
            sub_ad = adata[sub_mask].copy()
            import scanpy as sc
            n_pcs = int(sc_rule.get("n_pcs", 20))
            res = float(sc_rule.get("resolution", 0.5))
            sc.tl.pca(sub_ad, n_comps=n_pcs, mask_var="highly_variable", random_state=42)
            sc.pp.neighbors(sub_ad, n_neighbors=15, n_pcs=n_pcs, random_state=42)
            sc.tl.leiden(sub_ad, resolution=res, flavor="igraph", n_iterations=2, directed=False, random_state=42)
            sub_map = {str(k): str(v) for k, v in sc_rule["map"].items()}
            sub_present = set(sub_ad.obs["leiden"].astype(str).unique())
            sub_missing = sorted(sub_present - set(sub_map.keys()), key=lambda x: int(x))
            if sub_missing:
                raise ValueError(f"{sp_name} subcluster {src_cls}: unmapped subcluster(s) {sub_missing}")
            cell_type_series.loc[sub_ad.obs_names] = sub_ad.obs["leiden"].astype(str).map(sub_map).to_numpy()

        missing = sorted(present_cls - covered, key=lambda x: int(x))
        if missing:
            raise ValueError(f"{sp_name}: unmapped Leiden cluster(s): {missing}")
        if cell_type_series.isna().any():
            raise ValueError(f"{sp_name}: {int(cell_type_series.isna().sum())} cells remained unmapped!")

        excluded_donors = set(cfg.get("exclude_donors", []))
        if excluded_donors:
            n_before = adata.n_obs
            adata = adata[~adata.obs["donor"].isin(excluded_donors)].copy()
            print(f"  [{sp_name}] excluded donor(s) {sorted(excluded_donors)}: {n_before} -> {adata.n_obs} cells", flush=True)

        adata.obs["cell_type"] = cell_type_series.loc[adata.obs_names].astype(str)
        keep_mask = ~adata.obs["cell_type"].isin(EXCLUDED_LABELS)
        adata_ann = adata[keep_mask].copy()

        # Per-species SignatureBuilder (honors exclude_isgs when configured, e.g. chicken Mock basal ISGs)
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
            exclude_isgs=bool(cfg.get("exclude_isgs", False)),
            enforce_lineage_specificity=True,
            allow_unthresholded_fallback=False,
            selection_metric="weighted_z",
            variance_weight_gamma=0.75,
        )

        # Drop any cell type below min_cells_per_type cleanly
        vc = adata_ann.obs["cell_type"].value_counts()
        drop_small = vc[vc < 40].index.tolist()
        if drop_small:
            print(f"  [{sp_name}] dropping rare type(s) <40 cells: {drop_small}", flush=True)
            adata_ann = adata_ann[~adata_ann.obs["cell_type"].isin(drop_small)].copy()

        ann_h5 = args.out_root / "h5ad" / f"{sp_name}_annotated.h5ad"
        adata_ann.write_h5ad(ann_h5)
        purity_txt = args.out_root / "qc" / f"{sp_name}_annotated_purity.txt"
        write_purity_report(adata_ann, purity_txt)

        # Automated lineage-purity sanity assertions (prevents silent Leiden label permutation bugs!)
        _gu = {g.upper(): i for i, g in enumerate(adata_ann.var_names)}
        _Xc = adata_ann.layers["counts"].tocsr().astype(np.float64)
        _lib = np.maximum(np.asarray(_Xc.sum(axis=1)).ravel(), 1.0)
        _Xpm = sp.diags(1e6 / _lib) @ _Xc
        def _m(ct, g):
            if g.upper() not in _gu:
                return None
            mk = (adata_ann.obs["cell_type"] == ct).to_numpy()
            return float(_Xpm[mk, _gu[g.upper()]].mean()) if mk.any() else None
        _cts = set(adata_ann.obs["cell_type"].unique())
        if {"CD4_T", "CD8_T"} <= _cts and _m("CD4_T", "CD4") is not None and _m("CD8_T", "CD4") is not None:
            assert _m("CD4_T", "CD4") > _m("CD8_T", "CD4"), f"{sp_name}: CD4_T CD4 <= CD8_T CD4!"
        if {"CD4_T", "CD8_T"} <= _cts and _m("CD8_T", "CD8B") is not None and _m("CD4_T", "CD8B") is not None:
            assert _m("CD8_T", "CD8B") > _m("CD4_T", "CD8B"), f"{sp_name}: CD8_T CD8B <= CD4_T CD8B!"
        if {"CD4_T", "CD8_T"} <= _cts and _m("CD8_T", "NKG7") is not None and _m("CD4_T", "NKG7") is not None:
            assert _m("CD8_T", "NKG7") > _m("CD4_T", "NKG7"), f"{sp_name}: CD8_T NKG7 <= CD4_T NKG7!"
        if {"CD4_T", "CD8_T"} <= _cts and _m("CD8_T", "GZMA") is not None and _m("CD4_T", "GZMA") is not None:
            assert _m("CD8_T", "GZMA") > _m("CD4_T", "GZMA"), f"{sp_name}: CD8_T GZMA <= CD4_T GZMA!"
        if "Plasma" in _cts and _m("Plasma", "JCHAIN") is not None and "B_cell" in _cts:
            assert _m("Plasma", "JCHAIN") > _m("B_cell", "JCHAIN") * 3.0, f"{sp_name}: Plasma JCHAIN too low!"
        if "gd_T" in _cts and _m("gd_T", "TRDC") is not None and "CD4_T" in _cts:
            assert _m("gd_T", "TRDC") > _m("CD4_T", "TRDC") * 2.0, f"{sp_name}: gd_T TRDC too low!"
        if "Thrombocyte" in _cts and _m("Thrombocyte", "ITGB3") is not None and "B_cell" in _cts:
            assert _m("Thrombocyte", "ITGB3") > _m("B_cell", "ITGB3") * 10.0, f"{sp_name}: Thrombocyte ITGB3 too low!"
        print(f"  [{sp_name}] biological purity assertions PASSED", flush=True)

        X_cnt = adata_ann.layers["counts"].tocsr()
        native_genes = [str(g) for g in adata_ann.var_names]
        cell_types = adata_ann.obs["cell_type"].to_numpy(dtype=str)
        donors = adata_ann.obs["donor"].to_numpy(dtype=str)

        print(f"\n>>> Building {sp_name}: {adata_ann.n_obs} immune cells, {adata_ann.obs['donor'].nunique()} donors, types={sorted(np.unique(cell_types))}", flush=True)
        with warnings.catch_warnings(record=True) as ws_nat:
            warnings.simplefilter("always")
            res_nat = sp_builder.build(X_cnt, native_genes, cell_types, donors=donors, species=sp_name, gene_space="native")
        for w in ws_nat:
            print(f"  [nat warn] {w.message}", flush=True)
        with warnings.catch_warnings(record=True) as ws_vn:
            warnings.simplefilter("always")
            var_nat = MuSiCDeconvolver.compute_cross_subject_variance(
                X_cnt, native_genes, cell_types, donors, res_nat.signature.index, res_nat.signature.columns, single_donor_fallback="proxy"
            )
        for w in ws_vn:
            print(f"  [var_nat warn] {w.message}", flush=True)

        X_ort, ort_genes, ort_info, fb_map = map_counts_to_human(
            X_cnt, native_genes, sp_name, mapper, allow_symbol_match=args.allow_symbol_match
        )
        with warnings.catch_warnings(record=True) as ws_ort:
            warnings.simplefilter("always")
            res_ort = sp_builder.build(X_ort, ort_genes, cell_types, donors=donors, species=sp_name, gene_space="ortholog")
        for w in ws_ort:
            print(f"  [ort warn] {w.message}", flush=True)
        with warnings.catch_warnings(record=True) as ws_vo:
            warnings.simplefilter("always")
            var_ort = MuSiCDeconvolver.compute_cross_subject_variance(
                X_ort, ort_genes, cell_types, donors, res_ort.signature.index, res_ort.signature.columns, single_donor_fallback="proxy"
            )
        for w in ws_vo:
            print(f"  [var_ort warn] {w.message}", flush=True)

        # Full donor-balanced ortholog pseudobulk for pan_mammal
        pb_ort = compute_donor_balanced_pseudobulk(X_ort, ort_genes, cell_types, donors)
        pb_ort.to_csv(args.out_root / "h5ad" / f"{sp_name}_pseudobulk_ortholog.tsv", sep="\t", float_format="%.4f")
        pb_by_species[sp_name] = pb_ort
        var_ort_by_species[sp_name] = var_ort

        kn = _pick_curve_row(res_nat)
        ko = _pick_curve_row(res_ort)
        vn_sum = _summarize_variance(var_nat, res_nat.signature)
        vo_sum = _summarize_variance(var_ort, res_ort.signature)

        sig_non_1to1 = sorted([g for g in res_ort.signature.index if g in fb_map])
        non_1to1_manifest[sp_name] = {
            "allow_symbol_match": args.allow_symbol_match,
            "mapping_stats": ort_info,
            "n_non_1to1_in_ortholog_signature": len(sig_non_1to1),
            "non_1to1_genes_in_ortholog_signature": {g: fb_map[g] for g in sig_non_1to1},
        }

        print(
            f"  NATIVE:   shape={res_nat.signature.shape}, best_g={res_nat.best_g}, de={res_nat.de_method}, "
            f"k_raw={kn['raw']:.2f}, k_norm={kn['norm']:.2f}, k_wz={kn['wz']:.2f}",
            flush=True,
        )
        print(
            f"  ORTHOLOG: shape={res_ort.signature.shape}, best_g={res_ort.best_g}, de={res_ort.de_method}, "
            f"k_raw={ko['raw']:.2f}, k_norm={ko['norm']:.2f}, k_wz={ko['wz']:.2f}, non_1to1={len(sig_non_1to1)} {sig_non_1to1[:10]}",
            flush=True,
        )
        print(f"  VAR_NAT:  {vn_sum}", flush=True)
        print(f"  VAR_ORT:  {vo_sum}", flush=True)

        cn = res_nat.condition_curve.copy()
        cn["species"] = sp_name
        cn["gene_space"] = "native"
        co = res_ort.condition_curve.copy()
        co["species"] = sp_name
        co["gene_space"] = "ortholog"
        all_curves.extend([cn, co])

        # Flag potential annotations & caveats honestly
        n_ens_nat = sum(g.upper().startswith("ENS") for g in res_nat.signature.index)
        n_loc_nat = sum(g.upper().startswith("LOC") for g in res_nat.signature.index)
        inv_notes = []
        if "CD8A" in res_ort.signature.index and "NK" in res_ort.signature.columns:
            pk = str(res_ort.signature.loc["CD8A"].idxmax())
            if pk != "CD8_T":
                inv_notes.append(f"CD8A peaks in {pk} ({res_ort.signature.loc['CD8A', pk]:.0f} CPM)")
        if "CD4" in res_ort.signature.index and "Granulocyte" in res_ort.signature.columns:
            pk = str(res_ort.signature.loc["CD4"].idxmax())
            if pk == "Granulocyte":
                inv_notes.append(f"CD4 peaks in Granulocyte ({res_ort.signature.loc['CD4', pk]:.0f} CPM)")
        extra = f" | ENS*={n_ens_nat}, LOC*={n_loc_nat} in native"
        if inv_notes:
            extra += " | " + "; ".join(inv_notes)
        if vn_sum:
            max_z = max(v["zero_frac"] for v in vn_sum.values())
            max_cv = max(v["median_cv2"] for v in vn_sum.values())
            extra += f" | max_var_zero_frac={max_z:.3f}, max_med_cv2={max_cv:.2f}"
        if sig_non_1to1:
            extra += f" | {len(sig_non_1to1)} conserved-symbol non-1:1 genes in ortholog sig"

        qcs = qc_summary[sp_name]
        prov = SPECIES_PROVENANCE[sp_name]
        manifest_rows.append({
            "species": sp_name,
            "geo_studies": prov["geo_studies"],
            "n_donors_total": int(adata_ann.obs["donor"].nunique()),
            "donors": ";".join(sorted(adata_ann.obs["donor"].unique())),
            "raw_cells": int(sum(r["raw_cells"] for r in qcs["qc_records"] if r["donor"] not in excluded_donors)),
            "post_qc_cells": int(sum(r["post_qc_cells"] for r in qcs["qc_records"] if r["donor"] not in excluded_donors)),
            "annotated_immune_cells": int(adata_ann.n_obs),
            "shared_input_genes": int(qcs["n_shared_genes"]),
            "native_de_method": res_nat.de_method,
            "native_sig_genes": int(res_nat.signature.shape[0]),
            "native_sig_types": ";".join(res_nat.signature.columns),
            "native_best_g": int(res_nat.best_g),
            "native_kappa_raw": round(kn["raw"], 3),
            "native_kappa_norm": round(kn["norm"], 3),
            "native_kappa_wz": round(kn["wz"], 3),
            "ortholog_de_method": res_ort.de_method,
            "ortholog_sig_genes": int(res_ort.signature.shape[0]),
            "ortholog_sig_types": ";".join(res_ort.signature.columns),
            "ortholog_best_g": int(res_ort.best_g),
            "ortholog_kappa_raw": round(ko["raw"], 3),
            "ortholog_kappa_norm": round(ko["norm"], 3),
            "ortholog_kappa_wz": round(ko["wz"], 3),
            "ortholog_non_1to1_genes": len(sig_non_1to1),
            "provenance_status": prov["provenance_status"],
            "notes": prov["base_notes"] + extra + (" | " + cfg.get("notes", "") if cfg.get("notes") else ""),
        })

        if not args.dry_run:
            res_nat.signature.to_csv(dest / f"{sp_name}_pbmc_signature_native.tsv", sep="\t", float_format="%.4f")
            res_ort.signature.to_csv(dest / f"{sp_name}_pbmc_signature_ortholog.tsv", sep="\t", float_format="%.4f")
            var_nat.to_csv(dest / f"{sp_name}_pbmc_variance_native.tsv", sep="\t", float_format="%.4f")
            var_ort.to_csv(dest / f"{sp_name}_pbmc_variance_ortholog.tsv", sep="\t", float_format="%.4f")

    if not args.dry_run and all(m in pb_by_species for m in MAMMALS):
        _, _, pan_curve = build_pan_mammal(pb_by_species, var_ort_by_species, builder, dest)
        all_curves.append(pan_curve)
        pd.concat(all_curves, ignore_index=True).to_csv(dest / "condition_curves.csv", index=False)
        pd.DataFrame(manifest_rows).to_csv(dest / "dataset_manifest.csv", index=False)
        (dest / "non_1to1_genes_manifest.json").write_text(json.dumps(non_1to1_manifest, indent=2) + "\n", encoding="utf-8")
        # Remove obsolete v0.3.1 pruning log if present
        old_prune = dest / "pruned_genes_v031.csv"
        if old_prune.exists():
            old_prune.unlink()
        print("\nSaved all v0.4.0 signatures, native+ortholog variances, pan_mammal, condition_curves.csv, dataset_manifest.csv, and non_1to1_genes_manifest.json!", flush=True)


if __name__ == "__main__":
    main()
