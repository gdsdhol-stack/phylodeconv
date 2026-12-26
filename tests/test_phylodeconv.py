"""Comprehensive unit, regression, and integration tests for phylodeconv v0.5.0."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from phylodeconv import (
    BatchCorrector,
    DWLSDeconvolver,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    NuSVRDeconvolver,
    OrthologMapper,
    PhyloDeconvolver,
    SignatureBuilder,
    __version__,
    combat_adjust,
    evaluate_deconvolution,
    generate_pseudobulk,
    list_signatures,
    load_donor_metadata,
    load_manifest,
    load_signature,
    load_variance,
    normalize_cpm,
    phylogenetic_distance,
    phylogenetic_weights,
)
from phylodeconv.cli import main as cli_main


def _make_synthetic_signature(n_genes: int = 180, n_types: int = 5, seed: int = 42) -> pd.DataFrame:
    """Create a well-conditioned non-negative linear CPM signature matrix for unit tests."""
    rng = np.random.default_rng(seed)
    genes = [f"GENE_{i:04d}" for i in range(n_genes)]
    types = [f"Type_{k}" for k in range(n_types)]
    S = rng.lognormal(mean=2.0, sigma=0.7, size=(n_genes, n_types))
    block = n_genes // n_types
    for k in range(n_types):
        S[k * block : (k + 1) * block, k] *= 12.0
    for k in range(n_types):
        S[k * block, k] *= 40.0
    S = S / S.sum(axis=0, keepdims=True) * 1e6
    return pd.DataFrame(S, index=genes, columns=types)


def test_version_and_builtin_signatures_inventory():
    assert __version__ == "0.9.0"
    df = list_signatures()
    assert len(df) == 15
    assert bool(df["has_variance"].all())
    assert set(df["gene_space"]) == {"native", "ortholog"}
    expected_species = {"cattle", "swine", "mouse", "human", "horse", "dog", "chicken", "pan_mammal"}
    assert set(df["species"]) == expected_species

    for sp in ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken"]:
        sig_nat = load_signature(sp, gene_space="native")
        sig_ort = load_signature(sp, gene_space="ortholog")
        var_nat = load_variance(sp, gene_space="native")
        var_ort = load_variance(sp, gene_space="ortholog")
        assert sig_nat.shape[0] >= 180 and sig_nat.shape[1] >= 6
        assert sig_ort.shape[0] >= 180 and sig_ort.shape[1] >= 6
        assert var_nat.index.equals(sig_nat.index)
        assert list(var_nat.columns) == list(sig_nat.columns)
        assert var_ort.index.equals(sig_ort.index)
        assert list(var_ort.columns) == list(sig_ort.columns)
        assert np.all(np.isfinite(sig_nat.to_numpy())) and np.all(sig_nat.to_numpy() >= 0.0)
        assert np.all(np.isfinite(var_ort.to_numpy())) and np.all(var_ort.to_numpy() >= 0.0)

    pan = load_signature("pan_mammal")
    pan_var = load_variance("pan_mammal")
    assert pan.shape == (150, 5)
    assert list(pan.columns) == ["B_cell", "CD4_T", "CD8_T", "DC", "Monocyte"]
    assert pan_var.index.equals(pan.index) and list(pan_var.columns) == list(pan.columns)

    manifest = load_manifest()
    assert "provenance_status" in manifest.columns
    assert int(manifest["n_donors_total"].sum()) == 39
    assert bool((manifest["ortholog_non_1to1_genes"] == 0).all())
    chk = manifest[manifest["species"] == "chicken"].iloc[0]
    assert "unstimulated" in chk["provenance_status"]
    assert int(chk["n_donors_total"]) == 4
    dog_row = manifest[manifest["species"] == "dog"].iloc[0]
    assert int(dog_row["n_donors_total"]) == 8
    assert "GSE301630" in dog_row["geo_studies"] and "GSE313451" in dog_row["geo_studies"]

    donor_meta = load_donor_metadata()
    assert int((donor_meta["status"] == "included").sum()) == 39
    assert int((donor_meta["status"] == "excluded").sum()) == 13
    assert donor_meta[donor_meta["status"] == "included"]["geo_series"].nunique() == 12


def test_signature_data_cleaning_v050():
    cc_upper = {g.upper() for g in SignatureBuilder.CELL_CYCLE_GENES}
    for sp in ["cattle", "swine", "mouse", "human", "horse", "dog", "chicken"]:
        for gs in ("native", "ortholog"):
            sig = load_signature(sp, gene_space=gs)
            gu_set = {g.upper() for g in sig.index}
            assert not gu_set.intersection(cc_upper), f"Cell-cycle leak in {sp}/{gs}"
            assert not any(SignatureBuilder._HISTONE_RE.match(g) for g in gu_set), f"Histone leak in {sp}/{gs}"
            assert not any(SignatureBuilder._NCRNA_RE.match(g) for g in gu_set), f"ncRNA/LINC leak in {sp}/{gs}"
            assert "FAU" not in gu_set, f"FAU leak in {sp}/{gs}"
            assert "B2M" not in gu_set, f"B2M leak in {sp}/{gs}"
    for gs in ("native", "ortholog"):
        chk = load_signature("chicken", gene_space=gs)
        assert "IFI6" not in chk.index and "IFIT5" not in chk.index and "RSAD2" not in chk.index


def test_ortholog_mapper_strict_fast_and_collision_safe():
    mapper = OrthologMapper()
    # Caching returns the same underlying index dict instantaneously
    mapper2 = OrthologMapper()
    assert mapper._ens_to_human_1to1 is mapper2._ens_to_human_1to1

    # Ambiguous multi-mapped Ensembl IDs must be excluded rather than silently overwritten
    assert mapper.collision_counts["dog"]["ambiguous_ensembl_ids"] > 0
    for sp in ("cattle", "swine", "dog", "horse", "chicken"):
        overlap_amb = mapper.ambiguous_ensembl_ids[sp].intersection(mapper._ens_to_human_1to1[sp].keys())
        assert not overlap_amb, f"Ambiguous Ensembl ID leaked into {sp}: {list(overlap_amb)[:3]}"

    # Default allow_symbol_match=False enforces strict NCBI 1:1
    expr = pd.DataFrame(
        {"s1": [100.0, 200.0, 300.0, 50.0]},
        index=["CD3E", "HBD", "LYZ", "NONEXISTENT_GENE_XYZ"],
    )
    mapped_strict, st_strict = mapper.map_expression_df_to_human(expr, species="Bos taurus")
    assert "CD3E" in mapped_strict.index
    assert "HBD" not in mapped_strict.index
    assert "NONEXISTENT_GENE_XYZ" not in mapped_strict.index
    assert st_strict.n_symbol_fallback == 0

    # Opt-in allow_symbol_match=True allows conserved protein-coding symbol match and counts it
    mapped_fb, st_fb = mapper.map_expression_df_to_human(expr, species="cattle", allow_symbol_match=True)
    assert "HBD" in mapped_fb.index
    assert st_fb.n_symbol_fallback >= 1

    # Human branch does not accept fabricated gene symbols
    m_h, st_h = mapper.map_genes_to_human(["CD3E", "FAKE_NONEXISTENT_XYZ"], species="human")
    assert m_h == ["CD3E", None]
    assert st_h.n_mapped_genes == 1

    # Lowercase Ensembl ID version stripping works cleanly
    one2one = mapper.df[mapper.df["orthology_type"] == "ortholog_one2one"]
    cat_eid = one2one[(one2one["species"] == "cattle") & (one2one["human_symbol"] == "CD3E")]["native_ensembl_ids"].iloc[0].split(";")[0]
    m_lo, _ = mapper.map_genes_to_human([cat_eid.lower() + ".3"], species="cattle")
    assert m_lo == ["CD3E"]

    # Mouse mixed-case gene symbols map cleanly
    mouse_expr = pd.DataFrame({"s1": [100.0, 200.0]}, index=["Cd3e", "Ms4a1"])
    mapped_m, _ = mapper.map_expression_df_to_human(mouse_expr, species="mouse")
    assert "CD3E" in mapped_m.index and "MS4A1" in mapped_m.index


def test_primal_vs_libsvm_parity_synthetic_and_real():
    sig = _make_synthetic_signature(n_genes=150, n_types=5, seed=7)
    rng = np.random.default_rng(11)
    true_f = rng.dirichlet(np.ones(5), size=6)
    bulk = pd.DataFrame(
        sig.to_numpy() @ true_f.T * rng.lognormal(0.0, 0.08, size=(sig.shape[0], 6)),
        index=sig.index,
        columns=[f"s{i}" for i in range(6)],
    )
    truth = pd.DataFrame(true_f, index=bulk.columns, columns=sig.columns)
    rp = NuSVRDeconvolver(variance_weight_gamma=0.75, backend="primal", n_permutations=0).deconvolve(bulk, sig)
    rl = NuSVRDeconvolver(variance_weight_gamma=0.75, backend="libsvm", n_permutations=0).deconvolve(bulk, sig)
    assert float(np.max(np.abs(rp.fractions.to_numpy() - rl.fractions.to_numpy()))) < 2e-3
    assert bool(rp.stats["converged"].all())
    assert np.allclose(rp.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)
    m, _ = evaluate_deconvolution(truth, rp.fractions)
    assert m["pearson_r"] > 0.99 and m["rmse"] < 0.02 and m["median_cell_type_pearson_r"] > 0.99

    # Real cattle & swine signatures parity check
    for sp in ("cattle", "swine"):
        rsig = load_signature(sp, gene_space="native")
        tf = rng.dirichlet(np.ones(rsig.shape[1]), size=2)
        rblk = pd.DataFrame(
            rsig.to_numpy() @ tf.T * rng.lognormal(0.0, 0.2, size=(rsig.shape[0], 2)),
            index=rsig.index,
            columns=["r0", "r1"],
        )
        p_res = NuSVRDeconvolver(backend="primal", n_permutations=0).deconvolve(rblk, rsig)
        l_res = NuSVRDeconvolver(backend="libsvm", n_permutations=0).deconvolve(rblk, rsig)
        assert float(np.max(np.abs(p_res.fractions.to_numpy() - l_res.fractions.to_numpy()))) < 5e-3
        assert float(np.corrcoef(p_res.fractions.to_numpy().ravel(), l_res.fractions.to_numpy().ravel())[0, 1]) > 0.9998

    # Confirm rmse_z is NOT redundant with rmse_corr
    assert not np.allclose(rp.stats["rmse_z"].to_numpy(), rp.stats["rmse_corr"].to_numpy(), atol=1e-4)


def test_input_validation_duplicates_nan_negative_log2_and_sparse():
    sig = load_signature("cattle", gene_space="native")
    rng = np.random.default_rng(7)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=3)
    clean = pd.DataFrame(sig.to_numpy() @ tf.T, index=sig.index, columns=["s0", "s1", "s2"])

    # Duplicate bulk gene row aggregates with warning instead of crashing
    dup = pd.concat([clean, clean.iloc[:1]])
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        rd = NuSVRDeconvolver(n_permutations=0).deconvolve(dup, sig)
    assert any("duplicate" in str(w.message).lower() for w in ws)
    assert np.allclose(rd.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)

    # Single NaN gene excluded per sample (does NOT return all-zero row)
    blk_nan = clean.copy()
    blk_nan.iloc[0, 0] = np.nan
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        rn = NuSVRDeconvolver(n_permutations=0).deconvolve(blk_nan, sig)
    assert any("non-finite" in str(w.message).lower() for w in ws)
    assert np.allclose(rn.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)

    # All-NaN sample returns NaN row (not zeros)
    blk_allnan = clean.copy()
    blk_allnan["s0"] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ran = NuSVRDeconvolver(n_permutations=0).deconvolve(blk_allnan, sig)
    assert ran.fractions.loc["s0"].isna().all()
    assert np.isclose(ran.fractions.loc["s1"].sum(), 1.0)

    # Strongly negative bulk rejected
    blk_neg = clean.copy()
    blk_neg.iloc[0, 0] = -10.0
    with pytest.raises(ValueError, match="negative"):
        NuSVRDeconvolver(n_permutations=0).deconvolve(blk_neg, sig)

    # Likely log2-transformed bulk emits warning
    blk_log = np.log2(clean + 1.0)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        NuSVRDeconvolver(n_permutations=0).deconvolve(blk_log, sig)
    assert any("log-transformed" in str(w.message).lower() for w in ws)

    # Sparse bulk (>50% zeros) avoids collapsing abs_scale to 0.0
    blk_sp = clean.copy()
    arr_sp = blk_sp.to_numpy().copy()
    arr_sp[rng.random(arr_sp.shape) < 0.65] = 0.0
    blk_sp = pd.DataFrame(arr_sp, index=clean.index, columns=clean.columns)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        rsp = NuSVRDeconvolver(n_permutations=0).deconvolve(blk_sp, sig)
    assert bool(rsp.stats["abs_scale_fallback"].all())
    assert np.all(rsp.stats["abs_scale"].to_numpy() > 0.0)


def test_nnls_dwls_music_and_permutation_pvalues():
    sig = _make_synthetic_signature(n_genes=150, n_types=5, seed=19)
    rng = np.random.default_rng(23)
    true_f = rng.dirichlet(np.ones(5), size=6)
    bulk_real = pd.DataFrame(
        sig.to_numpy() @ true_f.T * rng.lognormal(0.0, 0.15, size=(sig.shape[0], 6)),
        index=sig.index,
        columns=[f"real_{i}" for i in range(6)],
    )
    truth = pd.DataFrame(true_f, index=bulk_real.columns, columns=sig.columns)
    perm_vals = bulk_real.to_numpy().copy()
    for j in range(perm_vals.shape[1]):
        rng.shuffle(perm_vals[:, j])
    bulk_null = pd.DataFrame(perm_vals, index=sig.index, columns=[f"null_{i}" for i in range(6)])

    for pmode in ("background_pool", "within_signature"):
        dec = NuSVRDeconvolver(n_permutations=40, perm_mode=pmode, random_state=42)
        rr = dec.deconvolve(bulk_real, sig)
        rn = dec.deconvolve(bulk_null, sig)
        assert np.all(rr.stats["p_value"] < 0.05)
        assert float(rn.stats["p_value"].median()) > 0.10

    # IRLS second-pass weighting
    r_irls = NuSVRDeconvolver(weight_mode="irls", n_permutations=0).deconvolve(bulk_real, sig)
    assert "[IRLS]" in r_irls.method
    assert evaluate_deconvolution(truth, r_irls.fractions)[0]["rmse"] < 0.02

    # DWLS dampening is selected by cross-subsample variance stability (not always grid max)
    dwls = DWLSDeconvolver(n_subsamples=20, random_state=42)
    r_dwls = dwls.deconvolve(bulk_real, sig)
    assert "dampening_j" in r_dwls.stats.columns
    assert evaluate_deconvolution(truth, r_dwls.fractions)[0]["rmse"] < 0.03

    # NNLS clean recovery
    clean_bulk = pd.DataFrame(sig.to_numpy() @ true_f.T, index=sig.index, columns=bulk_real.columns)
    r_nnls = NNLSDeconvolver().deconvolve(clean_bulk, sig)
    assert float(np.max(np.abs(r_nnls.fractions.to_numpy() - true_f))) < 1e-4

    # MuSiC with rebuilt v0.4.0 cattle variance (both native & ortholog) runs cleanly without CV^2 blowup
    cat_sig = load_signature("cattle", gene_space="native")
    cat_var = load_variance("cattle", gene_space="native")
    tf_c = rng.dirichlet(np.ones(cat_sig.shape[1]), size=4)
    blk_c = pd.DataFrame(cat_sig.to_numpy() @ tf_c.T, index=cat_sig.index, columns=[f"c{i}" for i in range(4)])
    r_m = MuSiCDeconvolver().deconvolve(blk_c, cat_sig, cross_subject_var=cat_var)
    assert np.allclose(r_m.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)
    # Synthetic extreme-CV^2 table still triggers health warning honestly
    bad_var = cat_var.copy()
    bad_var["Granulocyte"] = (cat_sig["Granulocyte"] ** 2) * 25.0
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        MuSiCDeconvolver().deconvolve(blk_c, cat_sig, cross_subject_var=bad_var)
    assert any("Granulocyte" in str(w.message) for w in ws)

    # MuSiC compute_cross_subject_variance warns & defaults to proxy on single-donor types
    cnts = rng.poisson(2.0, size=(60, 40)).astype(float)
    dnrs = np.repeat(["D1"], 60)
    cts = np.repeat(["A", "B", "C"], 20)
    genes = [f"G{i}" for i in range(40)]
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        v_df = MuSiCDeconvolver.compute_cross_subject_variance(
            cnts, genes, cts, dnrs, genes[:20], ["A", "B", "C"], single_donor_fallback="proxy"
        )
    assert any("Fewer than 2 donors" in str(w.message) for w in ws)
    assert v_df.attrs["fallback_cell_types"] == ["A", "B", "C"]


def test_signature_builder_pseudobulk_and_donor_de():
    rng = np.random.default_rng(101)
    n_types = 4
    cells_per_type = 90
    n_genes = 160
    genes = [f"G{i:03d}" for i in range(n_genes)]
    labels = np.repeat([f"CT{k}" for k in range(n_types)], cells_per_type)
    donors = np.tile(np.repeat(["D1", "D2", "D3"], cells_per_type // 3), n_types)
    counts = rng.poisson(lam=1.0, size=(n_types * cells_per_type, n_genes)).astype(np.float64)
    for k in range(n_types):
        rows = slice(k * cells_per_type, (k + 1) * cells_per_type)
        cols = slice(k * 30, (k + 1) * 30)
        marker_lams = rng.uniform(6.0, 35.0, size=(1, 30))
        counts[rows, cols] += rng.poisson(lam=marker_lams, size=(cells_per_type, 30))

    builder = SignatureBuilder(
        min_cells_per_type=30,
        min_log2fc=0.75,
        max_qval=0.05,
        g_min=10,
        g_max=30,
        g_step=10,
        selection_metric="weighted_z",
    )
    sig_res = builder.build(counts, genes, labels, donors=donors)
    assert sig_res.de_method == "donor_pseudobulk_welch_t"
    assert sig_res.selection_metric == "weighted_z"
    assert all(v == 3 for v in sig_res.donor_counts.values())
    assert "weighted_z_condition_number" in sig_res.condition_curve.columns

    # Pure-noise matrix must NOT silently return unthresholded markers
    noise_counts = rng.poisson(1.0, size=(150, 100)).astype(float)
    nb = SignatureBuilder(min_cells_per_type=30, g_min=20, g_max=30, g_step=10)
    with pytest.raises(RuntimeError, match="Failed to construct"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nb.build(noise_counts, [f"G{i}" for i in range(100)], np.repeat(["CT0", "CT1", "CT2"], 50))

    # Pseudobulk & recovery
    bulk, truth = generate_pseudobulk(
        counts, genes, labels, n_mixtures=10, cells_per_mixture=300, mode="dirichlet_cpm", random_state=42
    )
    res = NuSVRDeconvolver(n_permutations=0).deconvolve(bulk, sig_res.signature)
    metrics, ct_df = evaluate_deconvolution(truth, res.fractions)
    assert metrics["pearson_r"] > 0.97 and metrics["median_cell_type_pearson_r"] > 0.95
    assert "mean_jsd" in metrics and "mean_aitchison" in metrics and "bias" in ct_df.columns

    # normalize_cpm rejects negative values
    with pytest.raises(ValueError, match="non-negative"):
        normalize_cpm(pd.DataFrame({"a": [-1.0, 2.0]}))


def test_batch_correction_smode_bmode_warnings_and_solvers():
    sig = _make_synthetic_signature(n_genes=150, n_types=5, seed=31)
    rng = np.random.default_rng(37)
    n_samples = 12
    true_f = rng.dirichlet(np.ones(5), size=n_samples)
    clean = sig.to_numpy() @ true_f.T
    gene_scale = np.exp(rng.normal(0.0, 0.5, size=(sig.shape[0], 1)))
    gene_shift = rng.exponential(200.0, size=(sig.shape[0], 1))
    distorted = np.clip(clean * gene_scale + gene_shift, 0.0, None)
    bulk = normalize_cpm(pd.DataFrame(distorted, index=sig.index, columns=[f"m{i}" for i in range(n_samples)]))
    truth = pd.DataFrame(true_f, index=bulk.columns, columns=sig.columns)

    dec = NuSVRDeconvolver(variance_weight_gamma=0.75, n_permutations=0)
    bc = BatchCorrector(dec)
    r_raw = dec.deconvolve(bulk, sig)
    r_smode = bc.deconvolve_s_mode(bulk, sig)
    r_bmode = bc.deconvolve_b_mode(bulk, sig)

    assert evaluate_deconvolution(truth, r_smode.fractions)[0]["rmse"] <= evaluate_deconvolution(truth, r_raw.fractions)[0]["rmse"] + 0.02
    assert np.allclose(r_smode.stats["pearson_r"].to_numpy(), r_smode.stats["raw_pearson_r"].to_numpy(), equal_nan=True)
    assert np.allclose(r_smode.stats["rmse_z"].to_numpy(), r_smode.stats["raw_rmse_z"].to_numpy(), equal_nan=True)
    assert "adjusted_rmse_z" in r_smode.stats.columns
    assert np.allclose(r_bmode.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)
    assert "adjusted_rmse_z" in r_bmode.stats.columns
    assert "+B-mode" in r_bmode.method

    # Small-cohort warning threshold matches README (n < 10)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        bc.deconvolve_s_mode(bulk.iloc[:, :6], sig)
    assert any("<10" in str(w.message) for w in ws)

    # BatchCorrector works cleanly with NNLS / DWLS / MuSiC (no n_permutations TypeError)
    for alt_dec in (NNLSDeconvolver(), DWLSDeconvolver(n_subsamples=10), MuSiCDeconvolver()):
        res_alt = BatchCorrector(alt_dec).deconvolve_s_mode(bulk.iloc[:, :5], sig)
        assert np.allclose(res_alt.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)
        assert "NNLS" in res_alt.method or "DWLS" in res_alt.method or "MuSiC" in res_alt.method

    # Non-circular null test in both S-mode and B-mode
    perm_vals = bulk.to_numpy().copy()
    for j in range(perm_vals.shape[1]):
        rng.shuffle(perm_vals[:, j])
    bulk_null = pd.DataFrame(perm_vals, index=sig.index, columns=[f"null_{i}" for i in range(n_samples)])
    bc_perm = BatchCorrector(NuSVRDeconvolver(n_permutations=25, random_state=42), random_state=42)
    rn_s = bc_perm.deconvolve_s_mode(bulk_null, sig, n_permutations=25)
    rn_b = bc_perm.deconvolve_b_mode(bulk_null, sig, n_permutations=25)
    assert float(rn_s.stats["raw_p_value"].median()) > 0.10
    assert float(rn_b.stats["raw_p_value"].median()) > 0.10

    mat = np.log2(np.hstack([clean, distorted]) + 1.0)
    adj = combat_adjust(mat, np.array([0] * n_samples + [1] * n_samples), ref_batch=0)
    assert adj.shape == mat.shape and np.all(np.isfinite(adj))


def test_phylo_hierarchical_marker_guard_consensus_and_metrics():
    assert phylogenetic_distance("goat", "cattle") == 25.0
    assert phylogenetic_distance("hamster", "mouse") == 28.0
    w = phylogenetic_weights("goat", ["cattle", "swine", "human", "chicken"], tau_mya=45.0)
    assert abs(sum(w.values()) - 1.0) < 1e-9 and w["cattle"] > w["swine"] > w["human"] > w["chicken"]

    sigs = {sp: load_signature(sp, gene_space="ortholog") for sp in ["cattle", "swine", "mouse", "human", "horse", "dog"]}
    cat = sigs["cattle"]
    rng = np.random.default_rng(17)
    tf = rng.dirichlet(np.ones(cat.shape[1]), size=8)
    blk = pd.DataFrame(cat.to_numpy() @ tf.T, index=cat.index, columns=[f"c{i}" for i in range(8)])
    truth = pd.DataFrame(tf, index=blk.columns, columns=cat.columns)

    pdec = PhyloDeconvolver(sigs, tau_mya=45.0, exclude_inverted_markers=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rh = pdec.deconvolve(blk, "cattle", mode="phylo_weighted", lineage_mode="hierarchical", exclude_self=True, already_human_orthologs=True)
        rs = pdec.deconvolve(blk, "cattle", mode="phylo_weighted", lineage_mode="shared", exclude_self=True, already_human_orthologs=True)
        rc = pdec.deconvolve(blk, "cattle", mode="consensus_signature", exclude_self=True, already_human_orthologs=True)

    # Known cross-species marker inversions are automatically excluded during transfer
    assert "CD4" in rh.excluded_inverted_markers.get("dog", [])
    from phylodeconv.phylo import _filter_inverted_cross_species_markers
    syn_swine = pd.DataFrame({"CD8_T": [800.0, 50.0], "NK": [1200.0, 500.0]}, index=["CD8A", "GNLY"])
    _, dropped_sw = _filter_inverted_cross_species_markers(syn_swine, "swine", "cattle")
    assert dropped_sw == ["CD8A"]
    assert np.allclose(rh.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-6)
    assert rh.fractions_sd is not None and rh.summary_stats is not None
    assert set(rs.fractions.columns) == {"B_cell", "CD4_T", "CD8_T", "DC", "Monocyte"}
    assert set(rc.fractions.columns) == {"B_cell", "CD4_T", "CD8_T", "DC", "Monocyte"}

    # Warning emitted if union passed to consensus_signature or phylo_weighted
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        pdec.deconvolve(blk, "cattle", mode="consensus_signature", lineage_mode="union", exclude_self=True, already_human_orthologs=True)
    assert any("overriding" in str(w.message).lower() for w in ws)

    # Hierarchical mode reconciles mismatched taxonomies strictly from resolving species
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ru = pdec.deconvolve(blk, "cattle", mode="phylo_weighted", lineage_mode="union", exclude_self=True, already_human_orthologs=True)
    assert rh.lineage_contributors is not None
    assert "mouse" not in rh.lineage_contributors.get("Plasma", [])
    assert "swine" not in rh.lineage_contributors.get("Granulocyte", [])
    assert "human" not in rh.lineage_contributors.get("Granulocyte", [])
    assert "horse" not in rh.lineage_contributors.get("Granulocyte", [])
    assert "mouse" in rh.lineage_contributors.get("gd_T", [])
    assert evaluate_deconvolution(truth, rh.fractions)[0]["rmse"] < 0.11
    assert evaluate_deconvolution(truth, ru.fractions)[0]["rmse"] < 0.11


def test_metrics_simpsons_paradox_visibility():
    rng = np.random.default_rng(5)
    tf = rng.dirichlet(np.array([4.0, 2.5, 1.5, 0.5, 0.3]), size=25)
    truth = pd.DataFrame(tf, index=[f"s{i}" for i in range(25)], columns=["CD4_T", "B_cell", "Mono", "NK", "DC"])
    pred_const = pd.DataFrame(np.tile(tf.mean(axis=0), (25, 1)), index=truth.index, columns=truth.columns)
    mg, ct_df = evaluate_deconvolution(truth, pred_const)
    # Global r is inflated by baseline means, whereas per-cell-type r exposes zero predictive signal
    assert mg["pearson_r"] > 0.70
    assert np.isnan(mg["median_cell_type_pearson_r"])
    assert ct_df["pearson_r"].isna().all()
    assert 0.0 <= mg["mean_bray_curtis"] <= 1.0
    mg_id, _ = evaluate_deconvolution(truth, truth)
    assert mg_id["mean_bray_curtis"] == pytest.approx(0.0, abs=1e-12)


def test_cli_end_to_end(tmp_path: Path):
    assert cli_main(["list-references"]) == 0
    assert cli_main(["manifest"]) == 0
    assert cli_main(["manifest", "--donors"]) == 0

    sig = load_signature("cattle", gene_space="native")
    rng = np.random.default_rng(5)
    f = rng.dirichlet(np.ones(sig.shape[1]), size=3)
    bulk_path = tmp_path / "cattle_bulk.tsv"
    out_path = tmp_path / "cattle_out.tsv"
    pd.DataFrame(sig.to_numpy() @ f.T, index=sig.index, columns=["s1", "s2", "s3"]).to_csv(bulk_path, sep="\t")

    assert cli_main(["deconvolve", "--bulk", str(bulk_path), "--species", "cattle", "--solver", "dwls", "--output", str(out_path)]) == 0
    out_df = pd.read_csv(out_path, sep="\t", index_col=0)
    assert out_df.shape[0] == 3 and "dampening_j" in out_df.columns

    out_m = tmp_path / "cattle_music.tsv"
    assert cli_main(["deconvolve", "--bulk", str(bulk_path), "--species", "cattle", "--solver", "music", "--use-builtin-variance", "--output", str(out_m)]) == 0

    out_map = tmp_path / "cattle_mapped.tsv"
    assert cli_main(["map-orthologs", "--bulk", str(bulk_path), "--species", "cattle", "--output", str(out_map)]) == 0

    goat_bulk_path = tmp_path / "goat_bulk.tsv"
    goat_out_path = tmp_path / "goat_out.tsv"
    goat_stats = tmp_path / "goat_stats.tsv"
    goat_sd = tmp_path / "goat_sd.tsv"
    cattle_ort = load_signature("cattle", gene_space="ortholog")
    f2 = rng.dirichlet(np.ones(cattle_ort.shape[1]), size=2)
    pd.DataFrame(cattle_ort.to_numpy() @ f2.T, index=cattle_ort.index, columns=["g1", "g2"]).to_csv(goat_bulk_path, sep="\t")
    assert cli_main([
        "phylo-deconvolve",
        "--bulk", str(goat_bulk_path),
        "--target-species", "goat",
        "--mode", "phylo_weighted",
        "--already-human-orthologs",
        "--output", str(goat_out_path),
        "--output-stats", str(goat_stats),
        "--output-sd", str(goat_sd),
    ]) == 0
    goat_out = pd.read_csv(goat_out_path, sep="\t", index_col=0)
    assert goat_out.shape[0] == 2 and np.allclose(goat_out.sum(axis=1).to_numpy(), 1.0, atol=1e-5)
    assert goat_stats.exists() and goat_sd.exists()

    # build-signature CLI end-to-end with donor-balanced DE & variance output
    n_genes, n_types, cells_per_type = 120, 3, 60
    syn_sig = _make_synthetic_signature(n_genes=n_genes, n_types=n_types, seed=7)
    cells_list, labels_list, donors_list, cids = [], [], [], []
    for k, ct in enumerate(syn_sig.columns):
        base = syn_sig[ct].to_numpy() / syn_sig[ct].sum() * 2000.0
        for ci in range(cells_per_type):
            cells_list.append(rng.poisson(base * (1.0 + 0.1 * (ci % 3))))
            labels_list.append(ct)
            donors_list.append(f"D{ci % 3}")
            cids.append(f"C_{k}_{ci}")
    cnt_path = tmp_path / "sc_counts.tsv"
    lbl_path = tmp_path / "sc_labels.tsv"
    bld_sig_path = tmp_path / "built_sig.tsv"
    bld_var_path = tmp_path / "built_var.tsv"
    pd.DataFrame(np.vstack(cells_list).T, index=syn_sig.index, columns=cids).to_csv(cnt_path, sep="\t")
    pd.DataFrame({"cell_type": labels_list, "donor": donors_list}, index=cids).to_csv(lbl_path, sep="\t")
    assert cli_main([
        "build-signature",
        "--counts", str(cnt_path),
        "--labels", str(lbl_path),
        "--donor-col", "donor",
        "--g-min", "20", "--g-max", "40", "--g-step", "10",
        "--output", str(bld_sig_path),
        "--output-variance", str(bld_var_path),
    ]) == 0
    bsig = pd.read_csv(bld_sig_path, sep="\t", index_col=0)
    bvar = pd.read_csv(bld_var_path, sep="\t", index_col=0)
    assert bsig.shape == bvar.shape and bsig.shape[1] == 3


def test_rodent_orthologs_and_primary_ensembl_coverage():
    mapper = OrthologMapper()
    one2one = mapper.df[mapper.df["orthology_type"] == "ortholog_one2one"]
    counts = one2one.groupby("species").size().to_dict()
    assert counts["hamster"] > 16000 and counts["guinea_pig"] > 16000
    for sp, prefix, min_hits in [
        ("cattle", "ENSBTAG000000", 16000),
        ("swine", "ENSSSCG", 16000),
        ("swine", "ENSSSCG000000", 15800),
        ("hamster", "ENSMAUG000000", 14500),
        ("guinea_pig", "ENSCPOG000000", 14500),
        ("dog", "ENSCAFG", 16000),
        ("goat", "ENSCHIG", 15500),
        ("horse", "ENSECAG", 15800),
        ("sheep", "ENSOARG", 16000),
        ("chicken", "ENSGALG", 13000),
    ]:
        sub = one2one[one2one["species"] == sp]
        assert int(sub["native_ensembl_ids"].str.contains(prefix).sum()) >= min_hits, f"Low Ensembl coverage for {sp}"
