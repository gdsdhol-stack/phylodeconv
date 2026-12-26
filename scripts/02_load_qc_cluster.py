"""Load raw NCBI GEO PBMC scRNA-seq matrices, harmonize genes, run QC & clustering.

Saves per-species post-QC clustered AnnData files (`{species}_qc.h5ad`) with raw integer
counts preserved in `adata.layers["counts"]`, plus detailed cluster x study x marker
diagnostic tables (`{species}_clusters.txt`) for manual lineage annotation.
"""

from __future__ import annotations

import gzip
import json
import re
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phylodeconv.orthologs import OrthologMapper

MT_EXACT = frozenset({
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "COX1", "COX2", "COX3", "CYTB", "ATP6", "ATP8",
})


def _is_mt_gene(gene: str) -> bool:
    gu = gene.upper()
    return gu.startswith(("MT-", "MT_")) or gu in MT_EXACT


def _sum_duplicate_genes(X_csr: sp.csr_matrix, genes: List[str]) -> Tuple[sp.csr_matrix, List[str]]:
    """Collapse duplicate gene symbols by summing counts across rows (cells x genes)."""
    seen: Dict[str, int] = {}
    col_map = np.empty(len(genes), dtype=np.int64)
    uniq: List[str] = []
    for i, g in enumerate(genes):
        if g not in seen:
            seen[g] = len(uniq)
            uniq.append(g)
        col_map[i] = seen[g]
    if len(uniq) == len(genes):
        return X_csr, uniq
    n_orig = len(genes)
    n_uniq = len(uniq)
    P = sp.csr_matrix(
        (np.ones(n_orig, dtype=np.float32), (np.arange(n_orig, dtype=np.int64), col_map)),
        shape=(n_orig, n_uniq),
    )
    return (X_csr @ P).tocsr(), uniq


def _load_10x_triplet(
    mtx_path: Path,
    feat_path: Path,
    bc_path: Path,
    species: str,
    donor: str,
    study: str,
    platform: str,
    mapper: OrthologMapper,
) -> ad.AnnData:
    X = scipy.io.mmread(str(mtx_path)).T.tocsr().astype(np.float32)  # cells x genes
    with gzip.open(feat_path, "rt", encoding="utf-8", errors="replace") as f:
        feat_rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    with gzip.open(bc_path, "rt", encoding="utf-8", errors="replace") as f:
        bcs = [line.strip() for line in f if line.strip()]
    assert X.shape == (len(bcs), len(feat_rows)), f"{donor}: shape {X.shape} vs ({len(bcs)}, {len(feat_rows)})"

    ids = [r[0] for r in feat_rows]
    fbs = [r[1] if len(r) > 1 else r[0] for r in feat_rows]
    native_genes = mapper.map_to_native_symbols(ids, species, fallback_symbols=fbs)
    X, uniq_genes = _sum_duplicate_genes(X, native_genes)

    obs = pd.DataFrame(
        {"donor": donor, "study": study, "species": species, "platform": platform},
        index=pd.Index([f"{donor}__{b}" for b in bcs], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
    return ad.AnnData(X=X, obs=obs, var=var)


def _load_h5ad_sample(
    h5_path: Path,
    species: str,
    donor: str,
    study: str,
    platform: str,
    mapper: OrthologMapper,
) -> ad.AnnData:
    a = ad.read_h5ad(h5_path)
    X = a.X.tocsr().astype(np.float32) if sp.issparse(a.X) else sp.csr_matrix(a.X, dtype=np.float32)
    ids = [str(g) for g in a.var_names]
    fbs = [str(g) for g in a.var["gene_symbols"]] if "gene_symbols" in a.var.columns else ids
    native_genes = mapper.map_to_native_symbols(ids, species, fallback_symbols=fbs)
    X, uniq_genes = _sum_duplicate_genes(X, native_genes)
    obs = pd.DataFrame(
        {"donor": donor, "study": study, "species": species, "platform": platform},
        index=pd.Index([f"{donor}__{b}" for b in a.obs_names], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
    return ad.AnnData(X=X, obs=obs, var=var)


def _load_dense_esat_gz(
    txt_path: Path,
    species: str,
    donor: str,
    study: str,
    platform: str,
    mapper: OrthologMapper,
) -> ad.AnnData:
    """Stream a dense ESAT gene x cell count table straight into sparse CSR (low RAM)."""
    rows_i: List[np.ndarray] = []
    cols_j: List[np.ndarray] = []
    vals: List[np.ndarray] = []
    gene_ids: List[str] = []
    with gzip.open(txt_path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        bcs = [h.strip().strip('"') for h in header if h.strip()]
        n_cells = len(bcs)
        for r_idx, line in enumerate(f):
            parts = line.rstrip("\n").split("\t")
            gene_ids.append(parts[0].strip().strip('"'))
            arr = np.fromiter((float(x) for x in parts[1 : 1 + n_cells]), dtype=np.float32, count=n_cells)
            nz = np.flatnonzero(arr)
            if len(nz):
                rows_i.append(nz.astype(np.int32))
                cols_j.append(np.full(len(nz), r_idx, dtype=np.int32))
                vals.append(arr[nz])
    n_genes = len(gene_ids)
    r_all = np.concatenate(rows_i)
    c_all = np.concatenate(cols_j)
    v_all = np.concatenate(vals)
    X = sp.csr_matrix((v_all, (r_all, c_all)), shape=(n_cells, n_genes), dtype=np.float32)

    native_genes = mapper.map_to_native_symbols(gene_ids, species)
    X, uniq_genes = _sum_duplicate_genes(X, native_genes)
    obs = pd.DataFrame(
        {"donor": donor, "study": study, "species": species, "platform": platform},
        index=pd.Index([f"{donor}__{b}" for b in bcs], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
    return ad.AnnData(X=X, obs=obs, var=var)


def _load_dense_2id_gz(
    txt_path: Path,
    species: str,
    donor: str,
    study: str,
    platform: str,
    mapper: OrthologMapper,
) -> ad.AnnData:
    """Stream a dense (GeneID, Name, cell1, cell2, ...) TSV.gz straight into sparse CSR."""
    rows_i: List[np.ndarray] = []
    cols_j: List[np.ndarray] = []
    vals: List[np.ndarray] = []
    gene_ids: List[str] = []
    gene_syms: List[str] = []
    with gzip.open(txt_path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        bcs = [h.strip().strip('"') for h in header[2:] if h.strip()]
        n_cells = len(bcs)
        for r_idx, line in enumerate(f):
            parts = line.rstrip("\n").split("\t")
            gene_ids.append(parts[0].strip().strip('"'))
            gene_syms.append(parts[1].strip().strip('"'))
            arr = np.fromiter((float(x) for x in parts[2 : 2 + n_cells]), dtype=np.float32, count=n_cells)
            nz = np.flatnonzero(arr)
            if len(nz):
                rows_i.append(nz.astype(np.int32))
                cols_j.append(np.full(len(nz), r_idx, dtype=np.int32))
                vals.append(arr[nz])
    X = sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows_i), np.concatenate(cols_j))),
        shape=(n_cells, len(gene_ids)),
        dtype=np.float32,
    )
    native_genes = mapper.map_to_native_symbols(gene_ids, species, fallback_symbols=gene_syms)
    X, uniq_genes = _sum_duplicate_genes(X, native_genes)
    obs = pd.DataFrame(
        {"donor": donor, "study": study, "species": species, "platform": platform},
        index=pd.Index([f"{donor}__{b}" for b in bcs], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
    return ad.AnnData(X=X, obs=obs, var=var)


def _load_10x_h5_sample(
    h5_path: Path,
    species: str,
    donor: str,
    study: str,
    platform: str,
    mapper: OrthologMapper,
) -> ad.AnnData:
    a = sc.read_10x_h5(str(h5_path))
    a.var_names_make_unique()
    X = a.X.tocsr().astype(np.float32) if sp.issparse(a.X) else sp.csr_matrix(a.X, dtype=np.float32)
    ids = [str(g) for g in a.var["gene_ids"]] if "gene_ids" in a.var.columns else [str(g) for g in a.var_names]
    fbs = [str(g) for g in a.var_names]
    native_genes = mapper.map_to_native_symbols(ids, species, fallback_symbols=fbs)
    X, uniq_genes = _sum_duplicate_genes(X, native_genes)
    obs = pd.DataFrame(
        {"donor": donor, "study": study, "species": species, "platform": platform},
        index=pd.Index([f"{donor}__{b}" for b in a.obs_names], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
    return ad.AnnData(X=X, obs=obs, var=var)


def _load_species_samples(species: str, raw_root: Path, mapper: OrthologMapper) -> List[ad.AnnData]:
    d = raw_root / species
    samples: List[ad.AnnData] = []
    if species == "cattle":
        samples.append(_load_10x_triplet(
            d / "GSE166245_GSM5066754_CO_matrix.mtx.gz",
            d / "GSE166245_GSM5066754_CO_features.tsv.gz",
            d / "GSE166245_GSM5066754_CO_barcodes.tsv.gz",
            "cattle", "cattle_GSM5066754_CO", "GSE166245", "10x_v3", mapper,
        ))
        for tag in ["PFTN0205", "PFTN0305", "PFTN0350"]:
            samples.append(_load_h5ad_sample(
                d / f"GSE338587_{tag}_filter_feature.h5ad",
                "cattle", f"cattle_{tag}", "GSE338587", "DNBelab_C4", mapper,
            ))
        # Note: GSE225962 GSM7061075_C is an exact duplicate of GSE166245 GSM5066754_CO
        # (bc_ov=1.0000, pb_r=1.00000), and GSE218065 GSM6734048 (1,154 cells) lacks neutrophils.
    elif species == "swine":
        for gsm, tag in [("GSM5005383", "TBS_ctrl_5"), ("GSM5005384", "TBS_ctrl_24")]:
            samples.append(_load_10x_triplet(
                d / f"GSE164263_{gsm}_{tag}_matrix.mtx.gz",
                d / f"GSE164263_{gsm}_{tag}_features.tsv.gz",
                d / f"GSE164263_{gsm}_{tag}_barcodes.tsv.gz",
                "swine", f"swine_{gsm}", "GSE164263", "10x_v3", mapper,
            ))
        for gsm, tag in [("GSM6797942", "pigpbmc1"), ("GSM6797943", "pigpbmc2")]:
            samples.append(_load_10x_triplet(
                d / f"GSE220297_{gsm}_{tag}_matrix.mtx.gz",
                d / f"GSE220297_{gsm}_{tag}_features.tsv.gz",
                d / f"GSE220297_{gsm}_{tag}_barcodes.tsv.gz",
                "swine", f"swine_{gsm}", "GSE220297", "10x_v3", mapper,
            ))
    elif species == "mouse":
        for gsm, tag in [("GSM9959047", "Control_Rep1"), ("GSM9959048", "Control_Rep2")]:
            samples.append(_load_10x_triplet(
                d / f"GSE343642_{gsm}_{tag}_matrix.mtx.gz",
                d / f"GSE343642_{gsm}_{tag}_features.tsv.gz",
                d / f"GSE343642_{gsm}_{tag}_barcodes.tsv.gz",
                "mouse", f"mouse_{gsm}", "GSE343642", "10x_v3", mapper,
            ))
        for gsm, tag in [("GSM10178093", "SPFC2"), ("GSM10178094", "SPFC3"), ("GSM10178095", "SPFC4")]:
            samples.append(_load_10x_triplet(
                d / f"GSE353538_{gsm}_{tag}_matrix.mtx.gz",
                d / f"GSE353538_{gsm}_{tag}_features.tsv.gz",
                d / f"GSE353538_{gsm}_{tag}_barcodes.tsv.gz",
                "mouse", f"mouse_{gsm}", "GSE353538", "10x_v3", mapper,
            ))
    elif species == "human":
        shared_genes = d / "GSE135779_genes.tsv.gz"
        for gsm, tag in [
            ("GSM4029940", "aHD1"), ("GSM4029942", "aHD3"), ("GSM4029947", "aHD4"),
            ("GSM4029948", "aHD5"), ("GSM4029949", "aHD6"),
        ]:
            samples.append(_load_10x_triplet(
                d / f"GSE135779_{gsm}_{tag}_matrix.mtx.gz",
                shared_genes,
                d / f"GSE135779_{gsm}_{tag}_barcodes.tsv.gz",
                "human", f"human_{gsm}_{tag}", "GSE135779", "10x_v2", mapper,
            ))
        for gsm, tag in [("GSM6797944", "hpbmc1"), ("GSM6797945", "hpbmc2")]:
            samples.append(_load_10x_triplet(
                d / f"GSE220297_{gsm}_{tag}_matrix.mtx.gz",
                d / f"GSE220297_{gsm}_{tag}_features.tsv.gz",
                d / f"GSE220297_{gsm}_{tag}_barcodes.tsv.gz",
                "human", f"human_{gsm}_{tag}", "GSE220297", "10x_v3", mapper,
            ))
    elif species == "horse":
        meta = [
            ("GSM4468651", "s1", "BEN"),
            ("GSM4468652", "s2", "BOUNCE"),
            ("GSM4468653", "s3", "IDO"),
            ("GSM4468654", "s4", "JJ"),
            ("GSM4468655", "s5", "MEMPHIS"),
            ("GSM4468656", "s6", "ROANIE"),
            ("GSM4468657", "s7", "STARDUST"),
        ]
        for gsm, s_id, name in meta:
            samples.append(_load_dense_esat_gz(
                d / f"GSE148416_{gsm}_{s_id}.txt.gz",
                "horse", f"horse_{gsm}_{name}", "GSE148416", "10x_v2_ESAT", mapper,
            ))
    elif species == "dog":
        for i in range(1, 7):
            gsm = f"GSM908667{i}"
            samples.append(_load_10x_triplet(
                d / f"GSE301630_{gsm}_Healthy{i}_matrix.mtx.gz",
                d / f"GSE301630_{gsm}_Healthy{i}_features.tsv.gz",
                d / f"GSE301630_{gsm}_Healthy{i}_barcodes.tsv.gz",
                "dog", f"dog_{gsm}_H{i}", "GSE301630", "10x_v2_or_v3", mapper,
            ))
        # Note: GSE225599 (CanFam3.1) excluded due to severe genome-annotation artifacts
        # (CD79A=6,652 vs 296/123 CPM across 100% of T cells; MYO7A/RTL5/RPL32 100x-5000x inflated).
        # GSE313451 (modern CanFam4/cf6, pb_r=0.9447 vs GSE301630) adds 2 individual healthy controls.
        g313 = d / "GSE313451"
        for gsm, fn, tag in [
            ("GSM9368228", "GSM9368228_cf6_HC.h5", "HC"),
            ("GSM9368229", "GSM9368229_cf6_H3PBMC.h5", "H3"),
        ]:
            if (g313 / fn).exists():
                samples.append(_load_10x_h5_sample(
                    g313 / fn, "dog", f"dog_{gsm}_{tag}", "GSE313451", "10x_cf6", mapper,
                ))
    elif species == "chicken":
        samples.append(_load_10x_triplet(
            d / "GSE220071_GSM6784607_Mock_matrix.mtx.gz",
            d / "GSE220071_GSM6784607_Mock_genes.tsv.gz",
            d / "GSE220071_GSM6784607_Mock_barcodes.tsv.gz",
            "chicken", "chicken_GSM6784607_Mock", "GSE220071", "10x_v3", mapper,
        ))
        # Load combined GSE224329 and split into 4 biological replicates via barcode prefix
        X = scipy.io.mmread(str(d / "GSE224329_final_matrix.mtx.gz")).T.tocsr().astype(np.float32)
        with gzip.open(d / "GSE224329_final_feats.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
            feats = [line.strip().split("\t")[0] for line in f if line.strip()]
        with gzip.open(d / "GSE224329_final_barcodes.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
            bcs = [line.strip() for line in f if line.strip()]
        assert X.shape == (len(bcs), len(feats))
        native_genes = mapper.map_to_native_symbols(feats, "chicken")
        X, uniq_genes = _sum_duplicate_genes(X, native_genes)
        rep_map = {
            "Sample_1": "chicken_GSE224329_S1",
            "Sample_2": "chicken_GSE224329_S2",
            "Sample_3": "chicken_GSE224329_S3",
            "Sample_4": "chicken_GSE224329_S4",
        }
        donors_vec = [
            rep_map[re.match(r"^(Sample_\d+)_", b).group(1) if b.startswith("Sample_") else "Sample_1"]
            for b in bcs
        ]
        for rep_id in sorted(rep_map.values()):
            idx = np.array([i for i, dv in enumerate(donors_vec) if dv == rep_id], dtype=np.int64)
            obs = pd.DataFrame(
                {"donor": rep_id, "study": "GSE224329", "species": "chicken", "platform": "10x_v3"},
                index=pd.Index([f"{rep_id}__{bcs[i]}" for i in idx], name="cell_id"),
            )
            var = pd.DataFrame(index=pd.Index(uniq_genes, name="gene"))
            samples.append(ad.AnnData(X=X[idx].copy(), obs=obs, var=var))
    else:
        raise ValueError(f"Unknown species: {species}")
    return samples


def _qc_sample(
    a: ad.AnnData,
    min_genes: int = 200,
    min_counts: int = 400,
    max_mt_pct: float = 15.0,
) -> Dict[str, object]:
    """Per-sample QC before inner-joining genes (so MT% works even if another study stripped MT)."""
    vals_sample = a.X.data[: min(5000, len(a.X.data))]
    is_int = bool(np.allclose(vals_sample, np.round(vals_sample)))
    n_raw = a.n_obs
    n_genes_total = np.asarray((a.X > 0).sum(axis=1)).ravel()
    total_counts = np.asarray(a.X.sum(axis=1)).ravel()

    mt_mask = np.array([_is_mt_gene(g) for g in a.var_names], dtype=bool)
    n_mt_genes = int(mt_mask.sum())
    if n_mt_genes > 0:
        mt_counts = np.asarray(a.X[:, mt_mask].sum(axis=1)).ravel()
        mt_pct = np.where(total_counts > 0, 100.0 * mt_counts / total_counts, 0.0)
    else:
        mt_pct = np.zeros(n_raw, dtype=np.float32)

    q99 = float(np.quantile(n_genes_total, 0.99)) if n_raw > 0 else 5000.0
    max_genes = int(min(6000, max(3500, np.ceil(q99))))

    keep = (
        (n_genes_total >= min_genes)
        & (n_genes_total <= max_genes)
        & (total_counts >= min_counts)
    )
    if n_mt_genes >= 3:
        keep &= mt_pct <= max_mt_pct

    a_filt = a[keep].copy()
    a_filt.obs["n_genes"] = n_genes_total[keep]
    a_filt.obs["total_counts"] = total_counts[keep]
    a_filt.obs["pct_mt"] = mt_pct[keep]

    return {
        "adata": a_filt,
        "donor": str(a.obs["donor"].iloc[0]),
        "study": str(a.obs["study"].iloc[0]),
        "raw_cells": int(n_raw),
        "post_qc_cells": int(a_filt.n_obs),
        "n_genes_matrix": int(a.n_vars),
        "is_integer_counts": is_int,
        "n_mt_genes": n_mt_genes,
        "mt_filter_applied": bool(n_mt_genes >= 3),
        "median_pct_mt": float(np.median(mt_pct)) if n_raw > 0 else 0.0,
        "p95_pct_mt": float(np.quantile(mt_pct, 0.95)) if n_raw > 0 else 0.0,
        "max_genes_cap": max_genes,
    }


CANONICAL_MARKERS: Dict[str, List[str]] = {
    "B": ["MS4A1", "CD79A", "CD79B", "CD74", "PAX5", "EBF1", "BCL11A", "BLB2", "BF1"],
    "Plasma": ["JCHAIN", "MZB1", "SDC1", "PRDM1", "XBP1", "IGKC", "IGHM"],
    "T": ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "IL7R", "TCF7", "LEF1"],
    "CD4_8": ["CD4", "CD8A", "CD8B", "FOXP3"],
    "gd_T": ["TRDC", "TRGC1", "TRGC2", "WC1", "SCART1", "BLK"],
    "NK": ["NKG7", "GNLY", "KLRD1", "NCR1", "KLRF1", "PRF1", "GZMA", "GZMB", "CCL5", "XCL1", "KLRB1"],
    "Mono": ["LYZ", "CD14", "FCGR3A", "CSF1R", "VCAN", "S100A8", "S100A9", "S100A12", "TLR4", "MAFB", "CD68", "C1QA"],
    "DC": ["FLT3", "FCER1A", "CST3", "CLEC9A", "XCR1", "CADM1", "TCF4", "IRF8", "CLEC4C", "LILRA4", "CD1C"],
    "Gran": ["CSF3R", "CXCR2", "CXCL8", "MMP9", "FCGR3B", "ELANE", "CATHL1", "CATHL2", "CATHL3", "MPO", "SELL"],
    "Thr_Plt": ["PPBP", "PF4", "ITGA2B", "ITGB3", "ITGAV", "GP9", "GATA1"],
    "Ery": ["HBB", "HBA1", "HBA2", "HBBA", "HBM", "ALAS2"],
    "Prolif": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1"],
}


def _write_cluster_report(adata: ad.AnnData, out_txt: Path, qc_records: List[Dict[str, object]]) -> None:
    lines: List[str] = []
    sp_name = str(adata.obs["species"].iloc[0])
    lines.append(f"=== SPECIES: {sp_name} | cells={adata.n_obs} | genes={adata.n_vars} ===")
    lines.append("QC Summary:")
    for r in qc_records:
        lines.append(
            f"  {r['donor']} ({r['study']}): raw={r['raw_cells']}, post_qc={r['post_qc_cells']}, "
            f"genes={r['n_genes_matrix']}, int={r['is_integer_counts']}, mt_genes={r['n_mt_genes']} "
            f"(applied={r['mt_filter_applied']}, med={r['median_pct_mt']:.1f}%, p95={r['p95_pct_mt']:.1f}%), "
            f"max_g={r['max_genes_cap']}"
        )

    clusters = sorted(adata.obs["leiden"].astype(str).unique(), key=lambda x: int(x))
    studies = sorted(adata.obs["study"].astype(str).unique())
    donors = sorted(adata.obs["donor"].astype(str).unique())
    lines.append(f"\nCluster sizes & study composition (studies={studies}):")
    hdr = "cl\tn_cells\tmed_g\tmed_cnt\t" + "\t".join(studies) + "\tn_donors_ge10"
    lines.append(hdr)
    for cl in clusters:
        sub = adata.obs[adata.obs["leiden"] == cl]
        st_cnts = [str(int((sub["study"] == st).sum())) for st in studies]
        d_ge10 = int(sum((sub["donor"] == d).sum() >= 10 for d in donors))
        lines.append(
            f"{cl}\t{len(sub)}\t{sub['n_genes'].median():.0f}\t{sub['total_counts'].median():.0f}\t"
            + "\t".join(st_cnts) + f"\t{d_ge10}/{len(donors)}"
        )

    # Case-insensitive gene lookup for canonical markers
    g_upper = {g.upper(): i for i, g in enumerate(adata.var_names)}
    X_log = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)

    lines.append("\nCanonical marker mean(log1p) [pct%] per cluster:")
    for grp, glist in CANONICAL_MARKERS.items():
        present = [(g, g_upper[g.upper()]) for g in glist if g.upper() in g_upper]
        if not present:
            continue
        lines.append(f"  -- {grp}: {[g for g, _ in present]}")
        for cl in clusters:
            m = (adata.obs["leiden"] == cl).to_numpy()
            sub_x = X_log[m][:, [idx for _, idx in present]].toarray()
            parts = []
            for j, (g, _) in enumerate(present):
                mu = float(sub_x[:, j].mean())
                pct = float((sub_x[:, j] > 0).mean() * 100.0)
                if mu >= 0.15 or pct >= 15.0:
                    parts.append(f"{g}:{mu:.2f}({pct:.0f}%)")
            if parts:
                lines.append(f"    cl{cl:>2}: " + ", ".join(parts))

    # Top 8 t-test DE markers per cluster
    lines.append("\nTop 8 Welch t-test DE genes per cluster:")
    rg = adata.uns["rank_genes_groups"]
    for cl in clusters:
        names = list(rg["names"][cl][:8])
        lfcs = list(rg["logfoldchanges"][cl][:8])
        pairs = [f"{g}({lfc:.1f})" for g, lfc in zip(names, lfcs)]
        lines.append(f"  cl{cl:>2}: " + ", ".join(pairs))

    out_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")


def process_species(species: str, raw_root: Path, out_root: Path, mapper: OrthologMapper) -> Dict[str, object]:
    print(f"\n>>> Loading {species}...", flush=True)
    raw_samples = _load_species_samples(species, raw_root, mapper)
    qc_records = []
    filt_samples = []
    for s in raw_samples:
        res = _qc_sample(s)
        filt_samples.append(res.pop("adata"))
        qc_records.append(res)
        print(
            f"  {res['donor']}: {res['raw_cells']} -> {res['post_qc_cells']} cells "
            f"(genes={res['n_genes_matrix']}, mt={res['n_mt_genes']}, med_mt={res['median_pct_mt']:.1f}%)",
            flush=True,
        )

    # Case-insensitive harmonization for chicken if needed (e.g., uppercase symbol match)
    if species == "chicken":
        upper_sets = [set(g.upper() for g in a.var_names) for a in filt_samples]
        common_upper = sorted(set.intersection(*upper_sets))
        # Map each sample's genes to common uppercase key and sum any rare collisions
        aligned = []
        for a in filt_samples:
            X = a.X.tocsr()
            genes_u = [g.upper() for g in a.var_names]
            X, uniq_u = _sum_duplicate_genes(X, genes_u)
            pos = {g: i for i, g in enumerate(uniq_u)}
            idx = [pos[g] for g in common_upper]
            aligned.append(ad.AnnData(X=X[:, idx].copy(), obs=a.obs.copy(), var=pd.DataFrame(index=pd.Index(common_upper, name="gene"))))
        adata = ad.concat(aligned, join="inner", merge="same")
    else:
        adata = ad.concat(filt_samples, join="inner", merge="same")

    # Drop genes with zero counts across all cells
    g_sum = np.asarray(adata.X.sum(axis=0)).ravel()
    adata = adata[:, g_sum > 0].copy()
    adata.layers["counts"] = adata.X.copy()
    print(f"  Merged {species}: {adata.n_obs} cells x {adata.n_vars} shared expressed genes", flush=True)

    import time
    t0 = time.time()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    n_studies = adata.obs["study"].nunique()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.pp.highly_variable_genes(
            adata,
            n_top_genes=min(2500, adata.n_vars),
            flavor="seurat",
            batch_key="study" if n_studies > 1 else None,
        )
    print(f"    norm+hvg: {time.time()-t0:.1f}s", flush=True)
    t0 = time.time()
    sc.tl.pca(adata, n_comps=30, svd_solver="arpack", mask_var="highly_variable", random_state=42)
    print(f"    pca: {time.time()-t0:.1f}s", flush=True)
    t0 = time.time()
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=42)
    print(f"    neighbors: {time.time()-t0:.1f}s", flush=True)
    t0 = time.time()
    # Deterministic Leiden clustering
    sc.tl.leiden(adata, resolution=0.8, flavor="igraph", n_iterations=2, directed=False, random_state=42)
    print(f"    leiden ({adata.obs['leiden'].nunique()} cl): {time.time()-t0:.1f}s", flush=True)
    t0 = time.time()
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="t-test", n_genes=20, pts=False)
    print(f"    rank_genes_groups: {time.time()-t0:.1f}s", flush=True)
    t0 = time.time()

    h5_out = out_root / "h5ad" / f"{species}_qc.h5ad"
    h5_out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(h5_out)
    print(f"    write_h5ad: {time.time()-t0:.1f}s", flush=True)

    txt_out = out_root / "qc" / f"{species}_clusters.txt"
    txt_out.parent.mkdir(parents=True, exist_ok=True)
    _write_cluster_report(adata, txt_out, qc_records)
    print(f"  Saved {h5_out.name} ({adata.obs['leiden'].nunique()} clusters) & {txt_out.name}", flush=True)

    return {
        "species": species,
        "qc_records": qc_records,
        "total_raw_cells": sum(r["raw_cells"] for r in qc_records),
        "total_post_qc_cells": int(adata.n_obs),
        "n_shared_genes": int(adata.n_vars),
        "n_clusters": int(adata.obs["leiden"].nunique()),
    }


def main() -> None:
    raw_root = Path(sys.argv[1])
    out_root = Path(sys.argv[2])
    species_list = sys.argv[3:] if len(sys.argv) > 3 else [
        "cattle", "swine", "mouse", "human", "horse", "dog", "chicken"
    ]
    mapper = OrthologMapper()
    summary = []
    for sp_name in species_list:
        summary.append(process_species(sp_name, raw_root, out_root, mapper))
    qc_json = out_root / "qc" / "qc_summary.json"
    existing = json.loads(qc_json.read_text()) if qc_json.exists() else {}
    for s in summary:
        existing[s["species"]] = s
    qc_json.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")
    print("\nALL DONE:", {s["species"]: (s["total_raw_cells"], s["total_post_qc_cells"], s["n_shared_genes"], s["n_clusters"]) for s in summary}, flush=True)


if __name__ == "__main__":
    main()
