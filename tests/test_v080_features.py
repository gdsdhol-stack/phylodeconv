"""Comprehensive tests for phylodeconv v0.8.0 Issue 1 & Issue 2 upgrades."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import phylodeconv as pdc
from phylodeconv.cli import main as cli_main


def test_swine_matched_platform_and_q75_gate_partial_markers():
    for gs in ("native", "ortholog"):
        sig = pdc.load_signature("swine", gene_space=gs)
        var = pdc.load_variance("swine", gene_space=gs)
        assert sig.shape == (320, 8), f"Unexpected swine {gs} shape: {sig.shape}"
        assert "Granulocyte" not in sig.columns  # Clean matched-platform scRNA-seq PBMC atlas
        assert var.index.equals(sig.index)
        assert list(var.columns) == list(sig.columns)
    # Verify q75 granulocyte gate stays high (~1.0) even when only 8/15 markers map and 4 of those 8 are low
    markers_8 = list(pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS[:8])
    bg = [f"BG_{i}" for i in range(2500)]
    mat = pd.DataFrame(400.0, index=markers_8 + bg, columns=["sw_wb", "sw_pbmc"])
    # 4 strongly expressed canonical neutrophil markers (~500 CPM), 4 low (~2 CPM)
    for m in markers_8[:4]:
        mat.loc[m, "sw_wb"] = 500.0
    for m in markers_8[4:]:
        mat.loc[m, "sw_wb"] = 2.0
    for m in markers_8:
        mat.loc[m, "sw_pbmc"] = 2.0
    gate, _, n_m = pdc.compute_granulocyte_gate(mat, tissue="auto")
    assert n_m == 8
    assert float(gate["sw_wb"]) > 0.90
    assert float(gate["sw_pbmc"]) == 0.0


def test_granulocyte_auto_gate_and_cell_size_scaling():
    sig_h = pdc.load_signature("human", "ortholog")
    sig_d = pdc.load_signature("dog", "ortholog")
    sig_s = pdc.load_signature("swine", "ortholog")
    sigs = {"human": sig_h, "dog": sig_d, "swine": sig_s}

    # Build a synthetic whole-blood vs PBMC matrix over shared genes + all 15 gate markers
    all_genes = sorted(set(sig_h.index) | set(sig_d.index) | set(sig_s.index) | set(pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS))
    rng = np.random.default_rng(123)
    # Pad to 2500 genes with realistic transcriptome mass (~1e6 total CPM)
    bg_genes = [f"BG_{i}" for i in range(2500 - len(all_genes))]
    full_genes = all_genes + bg_genes

    s_mat = pd.DataFrame(400.0, index=full_genes, columns=["pbmc_1", "pbmc_2", "wb_1", "wb_2"])
    # PBMC samples: mix of human PBMC lineages, near-zero granulocyte markers (~1 CPM out of ~1e6)
    h_ov = sig_h.index
    f_pbmc = np.array([0.12, 0.38, 0.20, 0.02, 0.15, 0.11, 0.02])
    for col in ("pbmc_1", "pbmc_2"):
        s_mat.loc[h_ov, col] = sig_h.to_numpy() @ f_pbmc
        for m in pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS:
            s_mat.loc[m, col] = 1.0
    # Whole-blood samples: strong dog/swine Granulocyte signal + high gate markers (~400 CPM out of ~1e6)
    d_ov = sig_d.index
    f_wb = np.array([0.08, 0.15, 0.10, 0.01, 0.55, 0.09, 0.02])
    for col in ("wb_1", "wb_2"):
        s_mat.loc[d_ov, col] = sig_d.to_numpy() @ f_wb
        for m in pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS:
            s_mat.loc[m, col] = 400.0

    gate, scores, n_m = pdc.compute_granulocyte_gate(s_mat, tissue="auto")
    assert n_m == len(pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS)
    assert float(gate["pbmc_1"]) == 0.0 and float(gate["pbmc_2"]) == 0.0
    assert float(gate["wb_1"]) > 0.85 and float(gate["wb_2"]) > 0.85

    pdec = pdc.PhyloDeconvolver(sigs, deconvolver=pdc.NNLSDeconvolver(), batch_mode="none")
    res_auto = pdec.deconvolve(s_mat, target_species="human", already_human_orthologs=True, tissue="auto")
    res_pbmc = pdec.deconvolve(s_mat, target_species="human", already_human_orthologs=True, tissue="pbmc")
    assert float(res_auto.fractions.loc["pbmc_1", "Granulocyte"]) == 0.0
    assert float(res_auto.fractions.loc["wb_1", "Granulocyte"]) > 0.40
    assert np.allclose(res_pbmc.fractions["Granulocyte"].to_numpy(), 0.0)
    assert res_auto.raw_mrna_fractions is not None
    # Cell-size scaling amplifies Granulocyte relative to raw mRNA
    assert float(res_auto.fractions.loc["wb_1", "Granulocyte"]) > float(res_auto.raw_mrna_fractions.loc["wb_1", "Granulocyte"])


def test_selective_cross_species_spike_cap_policy():
    sig_h = pdc.load_signature("human", "ortholog")
    sig_s = pdc.load_signature("swine", "ortholog")
    sig_d = pdc.load_signature("dog", "ortholog")
    sigs = {"human": sig_h, "swine": sig_s, "dog": sig_d}

    all_genes = sorted(set(sig_h.index) | set(sig_s.index) | set(sig_d.index) | set(pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS))
    full_genes = all_genes + [f"BG_{i}" for i in range(2500 - len(all_genes))]
    wb_df = pd.DataFrame(400.0, index=full_genes, columns=["wb1", "wb2"])
    wb_df.loc[sig_s.index, "wb1"] = sig_s.mean(axis=1)
    wb_df.loc[sig_s.index, "wb2"] = sig_s.mean(axis=1) * 1.1
    for m in pdc.CONSERVED_GRANULOCYTE_GATE_MARKERS:
        wb_df.loc[m, :] = 500.0

    pdec = pdc.PhyloDeconvolver(sigs, deconvolver=pdc.NNLSDeconvolver(), batch_mode="none", signature_spike_cap_q="auto_cross_species")
    res_wb = pdec.deconvolve(wb_df, target_species="swine", already_human_orthologs=True, tissue="auto")
    # Borrowed references capped, native 'swine' uncapped
    assert "swine" not in res_wb.diagnostics["spike_capped_species"]
    assert "dog" in res_wb.diagnostics["spike_capped_species"]
    assert "human" in res_wb.diagnostics["spike_capped_species"]

    res_pbmc = pdec.deconvolve(wb_df, target_species="swine", already_human_orthologs=True, tissue="pbmc")
    assert res_pbmc.diagnostics["spike_capped_species"] == []


def test_calibrated_unknown_and_tme_mode_all_solvers():
    sig = pdc.load_signature("human", "ortholog")
    tme_info = pdc.load_tme_markers()
    assert len(tme_info["immune_exclusive_markers"]) >= 40
    S = sig.to_numpy(dtype=np.float64)
    rng = np.random.default_rng(7)
    f_immune = np.array([0.15, 0.35, 0.20, 0.03, 0.15, 0.10, 0.02])
    y_imm = S @ f_immune
    y_imm = y_imm / np.sum(y_imm) * 1e6

    # Tumor/non-immune profile spiking genes absent from immune peak
    y_tum = rng.lognormal(mean=2.5, sigma=1.8, size=S.shape[0])
    y_tum = y_tum / np.sum(y_tum) * 1e6

    purities = [0.0, 0.30, 0.60, 0.85]
    bulk = pd.DataFrame(
        {f"u{int(p*100)}": (1.0 - p) * y_imm + p * y_tum for p in purities},
        index=sig.index,
    )

    for dec in (
        pdc.NuSVRDeconvolver(n_permutations=0, include_unknown=True, cell_size_factors=None),
        pdc.NNLSDeconvolver(include_unknown=True, cell_size_factors=None),
        pdc.DWLSDeconvolver(include_unknown=True, cell_size_factors=None),
        pdc.MuSiCDeconvolver(include_unknown=True, cell_size_factors=None),
    ):
        res = dec.deconvolve(bulk, sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
        u_est = res.stats["unknown_frac"].to_numpy(dtype=np.float64)
        assert u_est[0] < 0.05, f"{dec.__class__.__name__} pure immune unknown too high: {u_est[0]}"
        assert u_est[-1] > 0.55, f"{dec.__class__.__name__} 85% tumor unknown too low: {u_est[-1]}"
        r_corr = float(np.corrcoef(purities, u_est)[0, 1])
        assert r_corr > 0.95, f"{dec.__class__.__name__} poor unknown correlation: {r_corr}"

    # TME mode prioritizes curated leukocyte-exclusive markers and estimates unknown fraction
    res_tme = pdc.NuSVRDeconvolver(n_permutations=0, tme_mode=True, include_unknown=True, cell_size_factors=None).deconvolve(
        bulk, sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0}
    )
    assert "unknown" in res_tme.fractions.columns
    assert float(res_tme.stats.loc["u0", "unknown_frac"]) < 0.05
    assert float(res_tme.stats.loc["u85", "unknown_frac"]) > 0.55


def test_fine17_hierarchy_and_exact_parent_conservation():
    fine_sig = pdc.load_fine_signature("human", "ortholog")
    hier = pdc.load_fine_hierarchy("human")
    assert fine_sig.shape[1] == 17
    assert len(hier["subsets"]) == 17

    # Synthetic bulk generated from fine17 signature
    rng = np.random.default_rng(42)
    f_fine = rng.dirichlet(np.ones(17) * 1.5, size=5)
    bulk = pd.DataFrame(fine_sig.to_numpy() @ f_fine.T, index=fine_sig.index, columns=[f"s{i}" for i in range(5)])

    sig_major = pdc.load_signature("human", "ortholog")
    # Augment bulk with any major-only genes so overlap is high
    extra_genes = [g for g in sig_major.index if g not in bulk.index]
    if extra_genes:
        extra_df = pd.DataFrame(
            np.tile(sig_major.loc[extra_genes].mean(axis=1).to_numpy()[:, None], (1, 5)),
            index=extra_genes,
            columns=bulk.columns,
        )
        bulk = pd.concat([bulk, extra_df], axis=0)

    # 7-parent native human PBMC signature refines to 15 PBMC fine subsets (omitting absent gd_T/Granulocyte)
    res = pdc.NNLSDeconvolver(resolution="fine").deconvolve(
        bulk, sig_major, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0}
    )
    assert res.fine_fractions is not None and res.major_fractions is not None
    assert res.fractions.shape == (5, 15)
    assert np.allclose(res.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-9)

    for parent, children in hier["parent_to_children"].items():
        if parent in res.major_fractions.columns:
            child_sum = res.fine_fractions[children].sum(axis=1).to_numpy()
            parent_val = res.major_fractions[parent].to_numpy()
            assert np.allclose(child_sum, parent_val, atol=1e-10), f"Parent {parent} conservation failed"

    # 9-parent PhyloDeconvolver refines to all 17 fine subsets with exact parent conservation
    sigs_all = {sp: pdc.load_signature(sp, "ortholog") for sp in ("human", "swine", "dog", "mouse")}
    pdec = pdc.PhyloDeconvolver(sigs_all, deconvolver=pdc.NNLSDeconvolver(), batch_mode="none")
    res_p = pdec.deconvolve(bulk, target_species="human", already_human_orthologs=True, resolution="fine", tissue="whole_blood")
    assert res_p.fractions.shape == (5, 17)
    assert np.allclose(res_p.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-9)
    for parent, children in hier["parent_to_children"].items():
        child_sum = res_p.fine_fractions[children].sum(axis=1).to_numpy()
        parent_val = res_p.major_fractions[parent].to_numpy()
        assert np.allclose(child_sum, parent_val, atol=1e-10), f"Phylo parent {parent} conservation failed"


def test_platform_detection_and_harp_calibrate_reference():
    sig = pdc.load_signature("human", "ortholog")
    rng = np.random.default_rng(99)
    G, K = sig.shape
    pad_genes = [f"PAD_{i}" for i in range(450)]
    full_idx = list(sig.index) + pad_genes
    S_full = np.vstack([sig.to_numpy(dtype=np.float64), rng.uniform(5.0, 200.0, size=(len(pad_genes), K))])

    gene_bias = np.exp(rng.normal(0.0, 0.8, size=len(full_idx)))
    F_all = rng.dirichlet(np.ones(K) * 1.5, size=24)
    M_lin = (S_full * gene_bias[:, None]) @ F_all.T + 8.0
    M_log2 = np.log2(np.maximum(M_lin, 1.0))
    bulk_ma = pd.DataFrame(M_log2, index=full_idx, columns=[f"m{i}" for i in range(24)])
    props_df = pd.DataFrame(F_all, index=bulk_ma.columns, columns=sig.columns)

    det = pdc.detect_platform(bulk_ma, sig)
    assert det["detected"] == "microarray" and det["is_log2"] is True

    train_cols = list(bulk_ma.columns[:16])
    test_cols = list(bulk_ma.columns[16:])
    cal_sig, cal_diag = pdc.calibrate_reference(
        bulk_ma[train_cols],
        props_df.loc[train_cols],
        sig,
        mode="hybrid",
        platform="auto",
        cell_size_factors=None,
    )
    assert cal_diag["effective_platform"] == "microarray"
    dec = pdc.NNLSDeconvolver(platform="auto", cell_size_factors=None)
    r_raw = dec.deconvolve(bulk_ma[test_cols], sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
    r_cal = dec.deconvolve(bulk_ma[test_cols], cal_sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
    rmse_raw = pdc.evaluate_deconvolution(props_df.loc[test_cols], r_raw.fractions)[0]["rmse"]
    rmse_cal = pdc.evaluate_deconvolution(props_df.loc[test_cols], r_cal.fractions)[0]["rmse"]
    assert rmse_cal < rmse_raw * 0.5, f"Expected calibrate_reference to cut RMSE >50%: raw={rmse_raw:.4f}, cal={rmse_cal:.4f}"


def test_purify_expression_dge_and_cli(tmp_path: Path):
    rng = np.random.default_rng(2026)
    n_genes, n_samples = 60, 40
    cts = ["T_cell", "B_cell", "Monocyte", "NK"]
    genes = [f"GENE_{i:02d}" for i in range(n_genes)]
    samples = [f"S_{i:02d}" for i in range(n_samples)]
    groups = pd.Series(["ctrl"] * 20 + ["case"] * 20, index=samples)

    F = rng.dirichlet(np.array([3.0, 2.0, 2.5, 1.5]), size=n_samples)
    props = pd.DataFrame(F, index=samples, columns=cts)

    base_gep = rng.uniform(50.0, 300.0, size=(n_genes, len(cts)))
    prior_sig = pd.DataFrame(base_gep, index=genes, columns=cts)

    # Plant 5 strong Monocyte-specific upregulated genes (GENE_00..GENE_04: +3x in case)
    bulk_mat = np.zeros((n_genes, n_samples), dtype=np.float64)
    for i in range(n_samples):
        gep_i = base_gep * np.exp(rng.normal(0.0, 0.08, size=base_gep.shape))
        if groups.iloc[i] == "case":
            gep_i[:5, 2] *= 3.5  # Monocyte index = 2
        bulk_mat[:, i] = gep_i @ F[i]
    bulk = pd.DataFrame(bulk_mat, index=genes, columns=samples)

    for method in ("group_nnls", "ridge", "eb_shrink"):
        res = pdc.purify_expression(
            bulk,
            props,
            method=method,
            prior_signature=prior_sig if method == "eb_shrink" else None,
            return_sample_gep=True,
            group_labels=groups,
            contrast=("case", "ctrl"),
        )
        assert res.group_gep.shape == (n_genes, len(cts))
        assert np.all(res.collinearity["identifiable"])
        if method == "group_nnls":
            assert res.sample_gep is None and res.de_results is None
            assert float(res.group_gep.loc["GENE_00", "Monocyte"]) > float(prior_sig.loc["GENE_00", "Monocyte"]) * 1.5
        else:
            assert res.de_results is not None and "Monocyte" in res.de_results
            mono_de = res.de_results["Monocyte"]
            top8 = set(mono_de.sort_values("fdr").head(8).index)
            assert len(top8.intersection({f"GENE_{i:02d}" for i in range(5)})) >= 4, f"{method} missed planted DEGs: {top8}"

    # CLI purify subcommand smoke test
    b_path = tmp_path / "bulk.tsv"
    p_path = tmp_path / "props.tsv"
    o_path = tmp_path / "gep.tsv"
    c_path = tmp_path / "collin.tsv"
    bulk.to_csv(b_path, sep="\t")
    props.to_csv(p_path, sep="\t")
    rc = cli_main([
        "purify",
        "--bulk", str(b_path),
        "--proportions", str(p_path),
        "--method", "eb_shrink",
        "--output", str(o_path),
        "--output-collinearity", str(c_path),
    ])
    assert rc == 0 and o_path.exists() and c_path.exists()
