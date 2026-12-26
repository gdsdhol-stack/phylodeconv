"""Tests for Phase 2 calibrated fit-quality guards, stats columns, and CLI --strict-fit."""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from phylodeconv import (
    DWLSDeconvolver,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    NuSVRDeconvolver,
    load_fit_thresholds,
    load_signature,
    load_variance,
)
from phylodeconv import deconv as deconv_mod
from phylodeconv.cli import main as cli_main

REQUIRED_FIT_COLS = {"coverage_gene_frac", "coverage_expr_frac", "fit_r", "fit_ok", "fit_flag"}


def test_fit_thresholds_json_completeness_and_targets():
    tbl = load_fit_thresholds()
    assert "generic" in tbl and "thresholds" in tbl
    thresholds = tbl["thresholds"]
    for sp in ("cattle", "swine", "mouse", "human", "horse", "dog", "chicken"):
        assert sp in thresholds
        for gs in ("native", "ortholog"):
            assert gs in thresholds[sp]
            for solver in ("nu-svr", "nnls", "dwls", "music"):
                entry = thresholds[sp][gs][solver]
                assert 0.0 < entry["fit_r_min"] < 1.0
                assert 0.0 < entry["coverage_min"] <= 1.0
                assert entry["specificity_noise"] >= 0.95, f"Low specificity for {sp}/{gs}/{solver}: {entry}"
                assert entry["sensitivity_true"] >= 0.95, f"Low sensitivity for {sp}/{gs}/{solver}: {entry}"
    assert "pan_mammal" in thresholds and "ortholog" in thresholds["pan_mammal"]
    for solver in ("nu-svr", "nnls", "dwls", "music"):
        assert solver in tbl["generic"]
        assert solver in thresholds["pan_mammal"]["ortholog"]


def test_regression_baseline_v050_exact():
    base_path = Path(__file__).parent / "data" / "regression_baseline_v050.json"
    base = json.loads(base_path.read_text(encoding="utf-8"))
    sig = load_signature("cattle", gene_space="native")
    var = load_variance("cattle", gene_space="native")
    rng = np.random.default_rng(0)
    true_f = rng.dirichlet(np.ones(sig.shape[1]), size=4)
    bulk = pd.DataFrame(
        sig.to_numpy() @ true_f.T * 50.0,
        index=sig.index,
        columns=[f"s{i}" for i in range(4)],
    )
    results = {
        "nu-svr": NuSVRDeconvolver(n_permutations=0, cell_size_factors=None).deconvolve(bulk, sig),
        "dwls": DWLSDeconvolver(cell_size_factors=None).deconvolve(bulk, sig),
        "music": MuSiCDeconvolver(cell_size_factors=None).deconvolve(bulk, sig, cross_subject_var=var),
        "nnls": NNLSDeconvolver(cell_size_factors=None).deconvolve(bulk, sig),
    }
    for name, res in results.items():
        diff = float(np.max(np.abs(res.fractions.to_numpy() - np.array(base["fractions"][name]))))
        assert diff < 1e-9, f"{name} regressed by {diff:.3e}"
        assert REQUIRED_FIT_COLS.issubset(res.stats.columns)
        assert bool(res.stats["fit_ok"].all())
        assert set(res.stats["fit_flag"]) == {"ok"}
        assert np.allclose(res.stats["coverage_gene_frac"].to_numpy(), 1.0)
        assert np.allclose(res.stats["coverage_expr_frac"].to_numpy(), 1.0)
        assert float(res.stats["fit_r"].min()) > 0.98
        assert float(res.stats["linear_fit_r"].min()) > 0.999


@pytest.mark.parametrize("species", ["human", "cattle"])
def test_noise_bulk_flagged_all_solvers(species: str):
    sig = load_signature(species, gene_space="native")
    var = load_variance(species, gene_space="native")
    rng = np.random.default_rng(123 if species == "human" else 456)
    pos = sig.to_numpy()[sig.to_numpy() > 0]
    mu = float(np.mean(np.log(pos)))
    sd = float(np.std(np.log(pos)))
    noise = pd.DataFrame(
        rng.lognormal(mean=mu, sigma=sd, size=(sig.shape[0], 5)),
        index=sig.index,
        columns=[f"noise_{i}" for i in range(5)],
    )
    solvers = [
        ("nu-svr", NuSVRDeconvolver(n_permutations=0), {}),
        ("nnls", NNLSDeconvolver(), {}),
        ("dwls", DWLSDeconvolver(n_subsamples=15, random_state=42), {}),
        ("music", MuSiCDeconvolver(), {"cross_subject_var": var}),
    ]
    for name, solver, kwargs in solvers:
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            res = solver.deconvolve(noise, sig, **kwargs)
        assert REQUIRED_FIT_COLS.issubset(res.stats.columns)
        # All (or nearly all — guard against extreme random draw) noise samples should fail fit_ok
        assert int((~res.stats["fit_ok"].astype(bool)).sum()) >= 4, f"{species}/{name} failed to flag noise: {res.stats}"
        assert any("fit_ok=False" in str(w.message) for w in ws), f"{species}/{name} did not emit fit warning"


def test_generic_fallback_warns_once_for_custom_signature(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(deconv_mod, "_GENERIC_WARNED", False)
    rng = np.random.default_rng(7)
    S = rng.lognormal(2.0, 0.7, size=(120, 4))
    for k in range(4):
        S[k * 30 : (k + 1) * 30, k] *= 15.0
    sig = pd.DataFrame(S, index=[f"G{i}" for i in range(120)], columns=[f"C{k}" for k in range(4)])
    tf = rng.dirichlet(np.ones(4), size=2)
    blk = pd.DataFrame(S @ tf.T, index=sig.index, columns=["b0", "b1"])

    with warnings.catch_warnings(record=True) as ws1:
        warnings.simplefilter("always")
        r1 = NNLSDeconvolver().deconvolve(blk, sig)
    assert any("generic fallback" in str(w.message).lower() for w in ws1)
    assert bool(r1.stats["fit_ok"].all())

    with warnings.catch_warnings(record=True) as ws2:
        warnings.simplefilter("always")
        NNLSDeconvolver().deconvolve(blk, sig)
    assert not any("generic fallback" in str(w.message).lower() for w in ws2)


def test_cli_strict_fit_and_stderr_summary(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    sig = load_signature("cattle", gene_space="native")
    rng = np.random.default_rng(9)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=3)
    good_bulk = tmp_path / "good.tsv"
    pd.DataFrame(sig.to_numpy() @ tf.T, index=sig.index, columns=["s0", "s1", "s2"]).to_csv(good_bulk, sep="\t")
    good_out = tmp_path / "good_out.tsv"

    rc_ok = cli_main([
        "deconvolve", "--bulk", str(good_bulk), "--species", "cattle",
        "--solver", "nnls", "--strict-fit", "--output", str(good_out),
    ])
    cap_ok = capsys.readouterr()
    assert rc_ok == 0
    assert "0/3 samples flagged" in cap_ok.err
    out_df = pd.read_csv(good_out, sep="\t", index_col=0)
    assert {"fit_ok", "fit_flag", "fit_r", "coverage_gene_frac", "coverage_expr_frac"}.issubset(out_df.columns)

    bad_bulk = tmp_path / "noise.tsv"
    pos = sig.to_numpy()[sig.to_numpy() > 0]
    noise = rng.lognormal(mean=float(np.mean(np.log(pos))), sigma=float(np.std(np.log(pos))), size=(sig.shape[0], 4))
    pd.DataFrame(noise, index=sig.index, columns=["n0", "n1", "n2", "n3"]).to_csv(bad_bulk, sep="\t")
    bad_out = tmp_path / "bad_out.tsv"

    rc_bad = cli_main([
        "deconvolve", "--bulk", str(bad_bulk), "--species", "cattle",
        "--solver", "nnls", "--strict-fit", "--output", str(bad_out),
    ])
    cap_bad = capsys.readouterr()
    assert rc_bad == 3
    assert "flagged" in cap_bad.err
