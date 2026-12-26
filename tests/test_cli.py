"""Comprehensive CLI robustness tests for Phase 3."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from phylodeconv import __version__, load_signature
from phylodeconv.cli import main as cli_main


def test_cli_version_flag():
    proc = subprocess.run(
        [sys.executable, "-m", "phylodeconv.cli", "--version"],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0
    assert proc.stdout.strip() == f"phylodeconv {__version__}"


def test_cli_missing_file_and_empty_table(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    missing = tmp_path / "does_not_exist.tsv"
    rc = cli_main(["deconvolve", "--bulk", str(missing), "--species", "cattle", "--output", str(tmp_path / "out.tsv")])
    err = capsys.readouterr().err
    assert rc == 2 and "not found" in err.lower() and "Traceback" not in err

    empty_file = tmp_path / "empty.tsv"
    empty_file.write_text("", encoding="utf-8")
    rc2 = cli_main(["deconvolve", "--bulk", str(empty_file), "--species", "cattle", "--output", str(tmp_path / "out.tsv")])
    err2 = capsys.readouterr().err
    assert rc2 == 2 and "empty" in err2.lower() and "Traceback" not in err2

    bad_file = tmp_path / "header_only.tsv"
    bad_file.write_text("gene\ts1\ts2\n", encoding="utf-8")
    rc3 = cli_main(["deconvolve", "--bulk", str(bad_file), "--species", "cattle", "--output", str(tmp_path / "out.tsv")])
    err3 = capsys.readouterr().err
    assert rc3 == 2 and "empty" in err3.lower() and "Traceback" not in err3


def test_cli_unsupported_species_lists_supported(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    sig = load_signature("cattle", gene_space="native")
    bulk = tmp_path / "b.tsv"
    sig.iloc[:, :2].to_csv(bulk, sep="\t")
    rc = cli_main(["deconvolve", "--bulk", str(bulk), "--species", "unicorn", "--output", str(tmp_path / "o.tsv")])
    err = capsys.readouterr().err
    assert rc == 2
    assert "unicorn" in err and "cattle" in err and "human" in err and "Traceback" not in err


def test_cli_transpose_detection(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    sig = load_signature("cattle", gene_space="native")
    rng = np.random.default_rng(1)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=3)
    # Deliberately transpose to samples x genes
    blk_t = pd.DataFrame((sig.to_numpy() @ tf.T).T, index=["s0", "s1", "s2"], columns=sig.index)
    bp = tmp_path / "transposed.tsv"
    blk_t.to_csv(bp, sep="\t")
    rc = cli_main(["deconvolve", "--bulk", str(bp), "--species", "cattle", "--solver", "nnls", "--output", str(tmp_path / "o.tsv")])
    err = capsys.readouterr().err
    assert rc == 2 and "transpose" in err.lower() and "Traceback" not in err


def test_cli_build_signature_errors(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    cnt = tmp_path / "cnt.tsv"
    lbl = tmp_path / "lbl.tsv"
    pd.DataFrame({"C1": [1, 2], "C2": [3, 4]}, index=["G1", "G2"]).to_csv(cnt, sep="\t")
    pd.DataFrame({"label": ["T", "B"], "batch": ["d1", "d2"]}, index=["C1", "C2"]).to_csv(lbl, sep="\t")

    # Missing default label-col ('cell_type') names default and lists available columns
    rc = cli_main(["build-signature", "--counts", str(cnt), "--labels", str(lbl), "--output", str(tmp_path / "sig.tsv")])
    err = capsys.readouterr().err
    assert rc == 2
    assert "cell_type" in err and "label" in err and "batch" in err and "Traceback" not in err

    # Missing donor-col lists available columns
    rc2 = cli_main([
        "build-signature", "--counts", str(cnt), "--labels", str(lbl),
        "--label-col", "label", "--donor-col", "missing_donor",
        "--output", str(tmp_path / "sig.tsv"),
    ])
    err2 = capsys.readouterr().err
    assert rc2 == 2 and "missing_donor" in err2 and "batch" in err2

    # No overlapping barcodes
    lbl_bad = tmp_path / "lbl_bad.tsv"
    pd.DataFrame({"cell_type": ["T", "B"]}, index=["X1", "X2"]).to_csv(lbl_bad, sep="\t")
    rc3 = cli_main(["build-signature", "--counts", str(cnt), "--labels", str(lbl_bad), "--output", str(tmp_path / "sig.tsv")])
    err3 = capsys.readouterr().err
    assert rc3 == 2 and "overlapping" in err3.lower() and "Traceback" not in err3


@pytest.mark.parametrize("alias", ["nu-svr", "nusvr", "nu_svr"])
def test_cli_solver_aliases_and_stdout_cleanliness(tmp_path: Path, capsys: pytest.CaptureFixture[str], alias: str):
    sig = load_signature("cattle", gene_space="native")
    rng = np.random.default_rng(2)
    tf = rng.dirichlet(np.ones(sig.shape[1]), size=2)
    bp = tmp_path / "b.tsv"
    op = tmp_path / f"o_{alias}.tsv"
    pd.DataFrame(sig.to_numpy() @ tf.T, index=sig.index, columns=["s0", "s1"]).to_csv(bp, sep="\t")
    rc = cli_main([
        "deconvolve", "--bulk", str(bp), "--species", "cattle",
        "--solver", alias, "--permutations", "0", "--output", str(op),
    ])
    cap = capsys.readouterr()
    assert rc == 0
    assert len(cap.out.strip().splitlines()) == 1
    assert "Wrote 2 samples" in cap.out
    assert "0/2 samples flagged" in cap.err


def test_cli_debug_shows_traceback(tmp_path: Path):
    missing = tmp_path / "nope.tsv"
    proc = subprocess.run(
        [sys.executable, "-m", "phylodeconv.cli", "--debug", "deconvolve", "--bulk", str(missing), "--species", "cattle", "--output", str(tmp_path / "o.tsv")],
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "Traceback (most recent call last):" in proc.stderr
