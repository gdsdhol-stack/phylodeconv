"""Tests for include_unknown, fetch-panther-map CLI, Ensembl lookup, and 06b parser."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from phylodeconv import (
    DWLSDeconvolver,
    FeatureMapper,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    load_signature,
    load_variance,
)
from phylodeconv.cli import main as cli_main


def test_include_unknown_false_matches_baseline():
    base = json.loads((Path(__file__).parent / "data" / "regression_baseline_v050.json").read_text(encoding="utf-8"))
    sig = load_signature("cattle", gene_space="native")
    var = load_variance("cattle", gene_space="native")
    rng = np.random.default_rng(0)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=4)
    bulk = pd.DataFrame(sig.to_numpy() @ tf.T * 50.0, index=sig.index, columns=[f"s{i}" for i in range(4)])

    for name, solver in (
        ("nnls", NNLSDeconvolver(include_unknown=False, cell_size_factors=None)),
        ("dwls", DWLSDeconvolver(include_unknown=False, cell_size_factors=None)),
        ("music", MuSiCDeconvolver(include_unknown=False, cell_size_factors=None)),
    ):
        kwargs = {"cross_subject_var": var} if name == "music" else {}
        res = solver.deconvolve(bulk, sig, **kwargs)
        assert "unknown" not in res.fractions.columns
        assert "unknown_frac" not in res.stats.columns
        exp = np.array(base["fractions"][name])
        assert float(np.max(np.abs(res.fractions.to_numpy() - exp))) < 1e-9, f"{name} mismatch"


def test_include_unknown_recovers_flat_background_and_reduces_error():
    sig = load_signature("cattle", gene_space="native")
    S = sig.to_numpy(dtype=np.float64)
    f_true = np.array([0.25, 0.20, 0.15, 0.10, 0.05, 0.10, 0.05, 0.05, 0.05])
    y_clean = S @ f_true
    bg_flat = np.full(S.shape[0], float(np.mean(y_clean)))
    y_mix_flat = 0.75 * y_clean + 0.25 * bg_flat
    # Realistic non-immune spike-in (e.g. tumor/stromal transcripts expressed on a subset of genes)
    rng = np.random.default_rng(11)
    y_nonimm = np.zeros(S.shape[0], dtype=np.float64)
    spike_idx = rng.choice(S.shape[0], size=45, replace=False)
    y_nonimm[spike_idx] = rng.lognormal(mean=5.5, sigma=1.0, size=45)
    y_nonimm = y_nonimm * (float(np.sum(y_clean)) / float(np.sum(y_nonimm)))
    y_mix_sparse = 0.65 * y_clean + 0.35 * y_nonimm
    bulk = pd.DataFrame({"clean": y_clean, "bg25": y_mix_flat, "nonimm35": y_mix_sparse}, index=sig.index)

    for cls in (NNLSDeconvolver, DWLSDeconvolver, MuSiCDeconvolver):
        r_no = cls(include_unknown=False, cell_size_factors=None).deconvolve(bulk, sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
        r_un = cls(include_unknown=True, cell_size_factors=None).deconvolve(bulk, sig, fit_thresholds={"fit_r_min": 0.0, "coverage_min": 0.0})
        assert "unknown" in r_un.fractions.columns
        assert "unknown_frac" in r_un.stats.columns
        assert np.allclose(r_un.fractions.sum(axis=1).to_numpy(), 1.0, atol=1e-9)
        assert float(r_un.stats.loc["clean", "unknown_frac"]) < 0.05
        assert float(r_un.stats.loc["bg25", "unknown_frac"]) > 0.15
        assert float(r_un.stats.loc["nonimm35", "unknown_frac"]) > 0.20

        f_no = r_no.fractions.loc["nonimm35"].to_numpy()
        f_k = r_un.fractions.loc["nonimm35", list(sig.columns)].to_numpy()
        f_k = f_k / np.sum(f_k)
        rmse_no = float(np.sqrt(np.mean((f_no - f_true) ** 2)))
        rmse_un = float(np.sqrt(np.mean((f_k - f_true) ** 2)))
        assert rmse_un < rmse_no, f"{cls.__name__}: expected rmse_un ({rmse_un:.5f}) < rmse_no ({rmse_no:.5f})"


def test_cli_include_unknown_all_solvers(tmp_path: Path):
    sig = load_signature("cattle", gene_space="native")
    S = sig.to_numpy(dtype=np.float64)
    y_clean = S @ np.array([0.25, 0.20, 0.15, 0.10, 0.05, 0.10, 0.05, 0.05, 0.05])
    y_mix = 0.75 * y_clean + 0.25 * float(np.mean(y_clean))
    b_path = tmp_path / "bulk.tsv"
    o_path = tmp_path / "out.tsv"
    pd.DataFrame({"s0": y_mix}, index=sig.index).to_csv(b_path, sep="\t")

    for solver in ("nnls", "nu-svr"):
        rc = cli_main(["deconvolve", "--bulk", str(b_path), "--species", "cattle", "--solver", solver, "--include-unknown", "--output", str(o_path)])
        assert rc == 0
        df = pd.read_csv(o_path, sep="\t", index_col=0)
        assert "unknown" in df.columns and "unknown_frac" in df.columns
        assert float(df.loc["s0", "unknown_frac"]) > 0.15


def test_fetch_panther_map_offline_and_ensembl_lookup(tmp_path: Path):
    pdir = tmp_path / "panther_raw"
    (pdir / "seq").mkdir(parents=True)
    (pdir / "orth").mkdir(parents=True)
    # Use a real horse Tier-1 Ensembl ID lookup check via a minimal synthetic fixture
    (pdir / "seq" / "PTHR20.0_human").write_text(
        "HUMAN|HGNC=1673|Ensembl=ENSG00000198851|UniProtKB=P07766\tP07766\tCD3E\tPTHR10000:SF1\tT-CELL CD3E\tCD3E\n"
    )
    (pdir / "seq" / "PTHR20.0_horse").write_text(
        "HORSE|Ensembl=ENSECAG00000099999|UniProtKB=F6ZZZ1\tF6ZZZ1\tLOC999\tPTHR10000:SF2\tFAMILY X\tSUBFAMILY 2\n"
    )
    (pdir / "orth" / "Orthologs_HCOP").write_text(
        "HUMAN|HGNC=1673|Ensembl=ENSG00000198851|UniProtKB=P07766\tHORSE|Ensembl=ENSECAG00000099999|UniProtKB=F6ZZZ1\tLDO\tBoreoeutheria\tPTHR10000\n"
    )
    out_map = tmp_path / "panther_feature_map.tsv.gz"
    rc = cli_main([
        "fetch-panther-map",
        "--panther-dir", str(pdir),
        "--release", "20.0",
        "--include-ensembl-col",
        "--output", str(out_map),
    ])
    assert rc == 0
    assert out_map.exists()
    mapper = FeatureMapper.load("horse", min_tier=3, map_path=out_map)
    mapped = mapper.map_genes(["ENSECAG00000099999.1", "LOC999"])
    assert mapped.loc[0, "feature_id"] == "CD3E"
    assert int(mapped.loc[0, "tier"]) == 2
    assert mapped.loc[1, "feature_id"] == "CD3E"


def test_06b_parse_panther_score_output_column_order(tmp_path: Path):
    spec = importlib.util.spec_from_file_location(
        "hmm_assign",
        Path(__file__).resolve().parents[1] / "scripts" / "06b_assign_unannotated_hmm.py",
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    sample_out = tmp_path / "scores.tsv"
    # Verbatim column layout from PANTHER pantherScore2.2 README.txt / printRes (col3=evalue, col4=bit_score)
    sample_out.write_text(
        "test\tPTHR19264:SF179\tG-PROTEIN COUPLED RECEPTOR HOMOLOG\t3e-246\t828.9\t1-370\n"
        "weak_score\tPTHR19264:SF179\tGPCR\t1e-5\t50.0\t1-100\n"
        "weak_eval\tPTHR19264:SF179\tGPCR\t0.05\t150.0\t1-200\n"
    )
    df = mod.parse_panther_score_output(sample_out, species="horse", min_score=100.0, release="20.0", max_evalue=1e-3)
    assert len(df) == 1
    assert df.iloc[0]["native_gene_id"] == "test"
    assert df.iloc[0]["feature_id"] == "PTHR19264:SF179"
    assert np.isclose(float(df.iloc[0]["e_value"]), 3e-246)
    assert np.isclose(float(df.iloc[0]["hmm_score"]), 828.9)
