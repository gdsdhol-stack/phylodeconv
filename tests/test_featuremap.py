"""Tests for Phase 6 tiered PANTHER FeatureMapper, coherence gate, feature_weights, and CLI."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from phylodeconv import (
    DWLSDeconvolver,
    FeatureMapper,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    NuSVRDeconvolver,
    SignatureBuilder,
    load_signature,
    load_variance,
    normalize_cpm,
)
from phylodeconv.cli import main as cli_main


def _toy_map_df() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"species": "cattle", "native_gene_id": "101", "native_symbol": "CD3E", "feature_id": "CD3E", "tier": "1", "confidence": "1.0", "panther_family": "PTHR1", "panther_subfamily": "PTHR1:SF1", "source_release": "TEST"},
            {"species": "cattle", "native_gene_id": "102", "native_symbol": "PARALOG_A", "feature_id": "CD8A", "tier": "2", "confidence": "0.8", "panther_family": "PTHR2", "panther_subfamily": "PTHR2:SF1", "source_release": "TEST"},
            {"species": "cattle", "native_gene_id": "103", "native_symbol": "LOC9001", "feature_id": "PTHR99999:SF1", "tier": "3", "confidence": "0.5", "panther_family": "PTHR99999", "panther_subfamily": "PTHR99999:SF1", "source_release": "TEST"},
            {"species": "cattle", "native_gene_id": "104", "native_symbol": "LOC9002", "feature_id": "PTHR99999:SF1", "tier": "3", "confidence": "0.5", "panther_family": "PTHR99999", "panther_subfamily": "PTHR99999:SF1", "source_release": "TEST"},
            {"species": "cattle", "native_gene_id": "105", "native_symbol": "UNMAPPED_IGNORED", "feature_id": "UNMAPPED_X", "tier": "3", "confidence": "0.5", "panther_family": "PTHR8", "panther_subfamily": "PTHR8:SF1", "source_release": "TEST"},
        ]
    )


def test_collapse_counts_sum_then_normalize_and_deterministic():
    mapper = FeatureMapper.from_dataframe("cattle", _toy_map_df(), min_tier=3)
    genes = ["CD3E", "LOC9001", "LOC9002", "UNKNOWN_GENE"]
    raw_counts = np.array(
        [
            [10.0, 20.0, 30.0, 99.0],
            [5.0, 15.0, 25.0, 1.0],
        ],
        dtype=np.float64,
    )
    X_feat_1, fids_1, conf_1 = mapper.collapse_counts(raw_counts, genes)
    X_feat_2, fids_2, conf_2 = mapper.collapse_counts(raw_counts, genes)

    assert fids_1 == fids_2 == ["CD3E", "PTHR99999:SF1"]
    assert np.array_equal(np.asarray(X_feat_1), np.asarray(X_feat_2))
    assert conf_1.equals(conf_2)
    assert conf_1["CD3E"] == 1.0 and conf_1["PTHR99999:SF1"] == 0.5

    # Sum raw counts BEFORE normalizing to CPM — verify exact parity with manual computation
    expected_raw = np.array([[10.0, 50.0], [5.0, 40.0]], dtype=np.float64)
    assert np.allclose(np.asarray(X_feat_1), expected_raw)

    cpm_auto = normalize_cpm(pd.DataFrame(np.asarray(X_feat_1).T, index=fids_1, columns=["c0", "c1"]))
    cpm_manual = expected_raw / expected_raw.sum(axis=1, keepdims=True) * 1e6
    assert np.allclose(cpm_auto.to_numpy().T, cpm_manual)

    # Confirm min_tier=2 drops tier-3 features
    mapper_t2 = FeatureMapper.from_dataframe("cattle", _toy_map_df(), min_tier=2)
    X_t2, fids_t2, _ = mapper_t2.collapse_counts(raw_counts, genes)
    assert fids_t2 == ["CD3E"]
    assert np.asarray(X_t2).shape == (2, 1)


def test_lineage_coherence_gate_keeps_coherent_and_drops_split_family():
    rng = np.random.default_rng(77)
    n_types = 3
    cells_per_type = 60
    n_cells = n_types * cells_per_type
    labels = np.repeat(["CT0", "CT1", "CT2"], cells_per_type)
    donors = np.tile(np.repeat(["D1", "D2", "D3"], cells_per_type // 3), n_types)

    # Base unique markers per type + 2 coherent family members (both peak in CT0) + 2 split members (CT1 vs CT2)
    raw_genes = [f"M{k}_{i}" for k in range(3) for i in range(15)] + ["COH_A", "COH_B", "SPL_A", "SPL_B"]
    X_raw = rng.poisson(1.0, size=(n_cells, len(raw_genes))).astype(np.float64)
    for k in range(3):
        rows = slice(k * cells_per_type, (k + 1) * cells_per_type)
        X_raw[rows, k * 15 : (k + 1) * 15] += rng.poisson(20.0, size=(cells_per_type, 15))
    # Coherent family: both members strongly peak in CT0
    X_raw[:cells_per_type, -4] += rng.poisson(30.0, size=cells_per_type)
    X_raw[:cells_per_type, -3] += rng.poisson(25.0, size=cells_per_type)
    # Split family: SPL_A peaks strongly in CT1, SPL_B peaks strongly in CT2 (equal expression weight -> 0.5 coherence < 0.7)
    X_raw[cells_per_type : 2 * cells_per_type, -2] += rng.poisson(30.0, size=cells_per_type)
    X_raw[2 * cells_per_type :, -1] += rng.poisson(30.0, size=cells_per_type)

    feat_genes = [f"M{k}_{i}" for k in range(3) for i in range(15)] + ["PTHR100:SF1", "PTHR200:SF1"]
    X_feat = np.column_stack([X_raw[:, :-4], X_raw[:, -4] + X_raw[:, -3], X_raw[:, -2] + X_raw[:, -1]])
    feat_members = {
        "PTHR100:SF1": [len(raw_genes) - 4, len(raw_genes) - 3],
        "PTHR200:SF1": [len(raw_genes) - 2, len(raw_genes) - 1],
    }

    builder = SignatureBuilder(
        min_cells_per_type=30,
        min_log2fc=0.5,
        max_qval=0.05,
        min_second_ratio=1.1,
        g_min=10,
        g_max=30,
        g_step=5,
        family_min_coherence=0.7,
    )
    res = builder.build(
        X_feat,
        feat_genes,
        labels,
        donors=donors,
        gene_space="panther",
        uncollapsed_counts=(X_raw, raw_genes),
        feature_members=feat_members,
    )
    dropped_ids = {d["feature_id"] for d in res.dropped_families}
    assert "PTHR200:SF1" in dropped_ids
    assert "PTHR100:SF1" not in dropped_ids
    assert "PTHR200:SF1" not in res.signature.index


def test_feature_weights_none_and_ones_match_baseline_exact():
    base = json.loads((Path(__file__).parent / "data" / "regression_baseline_v050.json").read_text(encoding="utf-8"))
    sig = load_signature("cattle", gene_space="native")
    var = load_variance("cattle", gene_space="native")
    rng = np.random.default_rng(0)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=4)
    bulk = pd.DataFrame(sig.to_numpy() @ tf.T * 50.0, index=sig.index, columns=[f"s{i}" for i in range(4)])
    ones = pd.Series(1.0, index=sig.index, dtype=np.float64)

    for name, solver, kw in [
        ("nu-svr", NuSVRDeconvolver(n_permutations=0, cell_size_factors=None), {}),
        ("dwls", DWLSDeconvolver(cell_size_factors=None), {}),
        ("music", MuSiCDeconvolver(cell_size_factors=None), {"cross_subject_var": var}),
        ("nnls", NNLSDeconvolver(cell_size_factors=None), {}),
    ]:
        r_none = solver.deconvolve(bulk, sig, feature_weights=None, **kw)
        r_ones = solver.deconvolve(bulk, sig, feature_weights=ones, **kw)
        exp = np.array(base["fractions"][name])
        assert float(np.max(np.abs(r_none.fractions.to_numpy() - exp))) < 1e-9, f"{name} None mismatch"
        assert float(np.max(np.abs(r_ones.fractions.to_numpy() - exp))) < 1e-9, f"{name} ones mismatch"


def test_confidence_05_moves_solution_less_than_10():
    # Construct a non-degenerate 3-type signature where 6 conflicting markers pull toward Type_C
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(30)]
    S = np.full((30, 3), 10.0, dtype=np.float64) + rng.uniform(0.0, 5.0, size=(30, 3))
    for k in range(3):
        S[k * 10 : (k + 1) * 10, k] = 500.0 + rng.uniform(-50.0, 50.0, size=10)
    sig = pd.DataFrame(S, index=genes, columns=["A", "B", "C"])
    # True bulk is 50/50 A/B, except 6 conflicting Type-C markers (G20..G25) are spiked high
    y = S @ np.array([0.5, 0.5, 0.0])
    y[20:26] = 400.0
    bulk = pd.DataFrame({"s0": y}, index=genes)

    w_full = pd.Series(1.0, index=genes)
    w_down = pd.Series(1.0, index=genes)
    w_down.iloc[20:26] = 0.5

    for solver in (
        NNLSDeconvolver(),
        DWLSDeconvolver(n_subsamples=15),
        MuSiCDeconvolver(),
        NuSVRDeconvolver(nus=(0.5,), n_permutations=0, variance_weight_gamma=0.0, backend="primal"),
        NuSVRDeconvolver(nus=(0.5,), n_permutations=0, variance_weight_gamma=0.0, backend="libsvm"),
    ):
        r_10 = solver.deconvolve(bulk, sig, feature_weights=w_full, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
        r_05 = solver.deconvolve(bulk, sig, feature_weights=w_down, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
        c_10 = float(r_10.fractions.loc["s0", "C"])
        c_05 = float(r_05.fractions.loc["s0", "C"])
        assert c_05 < c_10, f"{type(solver).__name__} ({getattr(solver, 'backend', '')}): expected c_05 ({c_05:.4f}) < c_10 ({c_10:.4f})"


def test_cli_panther_tier_report_and_gene_space_fixture(tmp_path: Path):
    # Create tiny synthetic PANTHER mapping fixture and panther signature fixture
    rows = []
    rng = np.random.default_rng(12)
    feat_names = [f"GENE_{i:02d}" for i in range(25)] + [f"PTHR{i:05d}:SF1" for i in range(15)]
    for i, fn in enumerate(feat_names):
        tier = 1 if i < 25 else 3
        conf = 1.0 if tier == 1 else 0.5
        rows.append({
            "species": "cattle",
            "native_gene_id": str(1000 + i),
            "native_symbol": f"NAT_{i:02d}",
            "feature_id": fn,
            "tier": str(tier),
            "confidence": str(conf),
            "panther_family": f"PTHR{i:05d}" if tier == 3 else "",
            "panther_subfamily": fn if tier == 3 else "",
            "source_release": "FIXTURE",
        })
    fmap_path = tmp_path / "fixture_panther_map.tsv"
    pd.DataFrame(rows).to_csv(fmap_path, sep="\t", index=False)

    # Tiny panther signature (40 x 3)
    S = rng.lognormal(2.0, 0.5, size=(len(feat_names), 3))
    S[:13, 0] *= 15.0
    S[13:26, 1] *= 15.0
    S[26:, 2] *= 15.0
    sig_df = pd.DataFrame(S, index=feat_names, columns=["B_cell", "CD4_T", "Monocyte"])
    sig_path = tmp_path / "panther_sig.tsv"
    sig_df.to_csv(sig_path, sep="\t")

    # Bulk in native gene names
    tf = np.array([0.4, 0.35, 0.25])
    bulk_df = pd.DataFrame({"s0": S @ tf}, index=[f"NAT_{i:02d}" for i in range(len(feat_names))])
    bulk_path = tmp_path / "bulk_native.tsv"
    bulk_df.to_csv(bulk_path, sep="\t")

    # map-orthologs --tier-report
    map_out = tmp_path / "mapped.tsv"
    rep_out = tmp_path / "tier_report.tsv"
    rc_m = cli_main([
        "map-orthologs",
        "--bulk", str(bulk_path),
        "--species", "cattle",
        "--panther-map", str(fmap_path),
        "--tier-report", str(rep_out),
        "--output", str(map_out),
    ])
    assert rc_m == 0 and rep_out.exists()
    rep_df = pd.read_csv(rep_out, sep="\t")
    assert int(rep_df.loc[rep_df["tier"] == 1, "n_genes"].iloc[0]) == 25
    assert int(rep_df.loc[rep_df["tier"] == 3, "n_genes"].iloc[0]) == 15

    # deconvolve --gene-space panther
    dec_out = tmp_path / "panther_out.tsv"
    rc_d = cli_main([
        "deconvolve",
        "--bulk", str(bulk_path),
        "--species", "cattle",
        "--gene-space", "panther",
        "--signature", str(sig_path),
        "--panther-map", str(fmap_path),
        "--solver", "nnls",
        "--output", str(dec_out),
    ])
    assert rc_d == 0
    out_df = pd.read_csv(dec_out, sep="\t", index_col=0)
    assert out_df.shape[0] == 1 and "fit_ok" in out_df.columns
    assert np.isclose(out_df[["B_cell", "CD4_T", "Monocyte"]].sum(axis=1).iloc[0], 1.0, atol=1e-6)
