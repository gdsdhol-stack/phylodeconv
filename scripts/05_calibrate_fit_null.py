#!/usr/bin/env python3
"""Empirically calibrate fit-quality thresholds (fit_thresholds.json) for all 15 built-in signatures.

For each shipped signature:
  1. Null bulks (500 total per signature):
       - 200 lognormal random profiles over the signature genes (scale-matched to signature)
       - 200 gene-label-shuffled real mixtures (Dirichlet + Poisson over signature genes, then permuted)
       - 100 cross-species ortholog mixtures from a distant reference species mapped onto this signature
         (for ortholog/pan_mammal signatures, or native signatures via human ortholog overlap when applicable)
  2. True simulated mixtures (400 total per signature):
       - 200 noiseless mixtures (S @ Dirichlet)
       - 200 Poisson-noised mixtures (Poisson(S @ Dirichlet * depth) / depth)
  3. Runs all 4 solvers (nu-svr, nnls, dwls, music) and records null p95 / p99 fit_r,
     true-mixture coverage_gene_frac p05, sensitivity, and specificity.
  4. Writes src/phylodeconv/_data/signatures/fit_thresholds.json.
"""

from __future__ import annotations

import json
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from phylodeconv import (  # noqa: E402
    DWLSDeconvolver,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    NuSVRDeconvolver,
    list_signatures,
    load_signature,
    load_variance,
)

# Distant species pairing used for null (c) cross-species mapped bulks (ortholog space)
_DISTANT_PAIR: Dict[str, str] = {
    "cattle": "chicken",
    "swine": "chicken",
    "mouse": "chicken",
    "human": "chicken",
    "horse": "chicken",
    "dog": "chicken",
    "chicken": "human",
    "pan_mammal": "chicken",
}


def _make_true_mixtures(
    sig: pd.DataFrame,
    n_noiseless: int,
    n_poisson: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    S = sig.to_numpy(dtype=np.float64)
    k = S.shape[1]
    f_clean = rng.dirichlet(np.ones(k), size=n_noiseless)
    m_clean = S @ f_clean.T

    f_pois = rng.dirichlet(np.ones(k), size=n_poisson)
    base = np.maximum(S @ f_pois.T, 0.0)
    # Match realistic bulk library depth (~1e6 CPM scaled to 20k-100k counts over signature genes)
    col_sums = np.maximum(base.sum(axis=0, keepdims=True), 1.0)
    expected = base / col_sums * 50000.0
    m_pois = rng.poisson(expected).astype(np.float64)
    m_pois = m_pois / np.maximum(m_pois.sum(axis=0, keepdims=True), 1.0) * col_sums

    mat = np.hstack([m_clean, m_pois])
    cols = [f"true_clean_{i}" for i in range(n_noiseless)] + [f"true_pois_{i}" for i in range(n_poisson)]
    return pd.DataFrame(mat, index=sig.index, columns=cols)


def _make_null_mixtures(
    sig: pd.DataFrame,
    other_orth: pd.DataFrame | None,
    n_lognorm: int,
    n_shuf: int,
    n_xsp: int,
    rng: np.random.Generator,
) -> Tuple[pd.DataFrame, List[str]]:
    S = sig.to_numpy(dtype=np.float64)
    g, k = S.shape
    pos = S[S > 0]
    log_pos = np.log(pos) if pos.size > 0 else np.array([2.0])
    mu = float(np.mean(log_pos))
    sd = float(max(np.std(log_pos), 0.5))

    # (a) Lognormal random profiles over signature genes
    m_ln = rng.lognormal(mean=mu, sigma=sd, size=(g, n_lognorm))

    # (b) Gene-label-shuffled real mixtures
    f_sh = rng.dirichlet(np.ones(k), size=n_shuf)
    m_sh = np.maximum(S @ f_sh.T, 0.0)
    for j in range(n_shuf):
        rng.shuffle(m_sh[:, j])

    parts = [m_ln, m_sh]
    kinds = ["lognormal"] * n_lognorm + ["shuffled"] * n_shuf

    # (c) Cross-species mixtures from a distant species' ortholog signature mapped onto this one
    # Note: genes not in the distant species are filled with median noise so shape matches sig.index
    if other_orth is not None and n_xsp > 0:
        S_o = other_orth.to_numpy(dtype=np.float64)
        f_o = rng.dirichlet(np.ones(S_o.shape[1]), size=n_xsp)
        m_o = pd.DataFrame(S_o @ f_o.T, index=other_orth.index.str.upper())
        m_o = m_o.groupby(level=0).sum()
        sig_u = pd.Index(sig.index.astype(str).str.upper())
        overlap = sig_u.intersection(m_o.index)
        if len(overlap) >= 20:
            aligned = np.zeros((g, n_xsp), dtype=np.float64)
            # Fill overlapping rows with distant species mixture; non-overlapping rows stay 0 (unmapped)
            pos_map = {gene: idx for idx, gene in enumerate(sig_u)}
            for gene in overlap:
                aligned[pos_map[gene]] = m_o.loc[gene].to_numpy(dtype=np.float64)
            parts.append(aligned)
            kinds.extend(["cross_species"] * n_xsp)
        else:
            # Top up with shuffled nulls so total nulls == 500
            extra = n_xsp
            f_ex = rng.dirichlet(np.ones(k), size=extra)
            m_ex = np.maximum(S @ f_ex.T, 0.0)
            for j in range(extra):
                rng.shuffle(m_ex[:, j])
            parts.append(m_ex)
            kinds.extend(["shuffled"] * extra)
    elif n_xsp > 0:
        extra = n_xsp
        f_ex = rng.dirichlet(np.ones(k), size=extra)
        m_ex = np.maximum(S @ f_ex.T, 0.0)
        for j in range(extra):
            rng.shuffle(m_ex[:, j])
        parts.append(m_ex)
        kinds.extend(["shuffled"] * extra)

    mat = np.hstack(parts)
    cols = [f"null_{kind}_{i}" for i, kind in enumerate(kinds)]
    return pd.DataFrame(mat, index=sig.index, columns=cols), kinds


def _calibrate_one(task: Tuple[int, str, str, Dict[str, pd.DataFrame]]) -> Tuple[str, str, Dict[str, dict]]:
    idx, sp, gs, orth_sigs = task
    rng = np.random.default_rng(20261224 + idx * 1009)
    sig = load_signature(sp, gene_space=gs)
    var = load_variance(sp, gene_space=gs)
    solvers = {
        "nu-svr": NuSVRDeconvolver(n_permutations=0, variance_weight_gamma=0.75),
        "nnls": NNLSDeconvolver(),
        "dwls": DWLSDeconvolver(n_subsamples=15, random_state=42),
        "music": MuSiCDeconvolver(),
    }

    other_sp = _DISTANT_PAIR.get(sp, "chicken")
    other_orth = orth_sigs.get(other_sp) if gs == "ortholog" else None
    null_bulk, null_kinds = _make_null_mixtures(sig, other_orth, n_lognorm=200, n_shuf=200, n_xsp=100, rng=rng)
    true_bulk = _make_true_mixtures(sig, n_noiseless=200, n_poisson=200, rng=rng)
    kinds_arr = np.asarray(null_kinds)
    noise_mask = np.isin(kinds_arr, ["lognormal", "shuffled"])
    xsp_mask = kinds_arr == "cross_species"
    cal_thresh = {"fit_r_min": 0.0, "coverage_min": 0.0}

    out_sp: Dict[str, dict] = {}
    for s_key, solver in solvers.items():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if s_key == "music":
                r_null = solver.deconvolve(null_bulk, sig, cross_subject_var=var, fit_thresholds=cal_thresh)
                r_true = solver.deconvolve(true_bulk, sig, cross_subject_var=var, fit_thresholds=cal_thresh)
            else:
                r_null = solver.deconvolve(null_bulk, sig, fit_thresholds=cal_thresh)
                r_true = solver.deconvolve(true_bulk, sig, fit_thresholds=cal_thresh)

        null_r = r_null.stats["fit_r"].to_numpy(dtype=np.float64)
        true_r = r_true.stats["fit_r"].to_numpy(dtype=np.float64)
        true_cov = r_true.stats["coverage_gene_frac"].to_numpy(dtype=np.float64)

        noise_r = null_r[noise_mask]
        noise_p95 = float(np.nanpercentile(noise_r, 95))
        noise_p99 = float(np.nanpercentile(noise_r, 99))
        all_null_p95 = float(np.nanpercentile(null_r, 95))
        all_null_p99 = float(np.nanpercentile(null_r, 99))
        true_r_p01 = float(np.nanpercentile(true_r, 1))
        true_r_p05 = float(np.nanpercentile(true_r, 5))
        true_cov_p05 = float(np.nanpercentile(true_cov, 5))

        xsp_stats: Dict[str, object] = {}
        if np.any(xsp_mask):
            xr = null_r[xsp_mask]
            xsp_stats = {
                "cross_species_fit_r_p95": round(float(np.nanpercentile(xr, 95)), 4),
                "cross_species_fit_r_p99": round(float(np.nanpercentile(xr, 99)), 4),
                "cross_species_n": int(np.sum(xsp_mask)),
                "cross_species_pair": other_sp,
            }

        chosen_r = max(noise_p99, 0.15)
        chosen_cov = min(true_cov_p05, 0.50)
        spec_noise = float(np.mean(noise_r < chosen_r))
        sens_true = float(np.mean((true_r >= chosen_r) & (true_cov >= chosen_cov)))
        spec_all_null = float(np.mean(null_r < chosen_r))

        entry: Dict[str, object] = {
            "fit_r_min": round(chosen_r, 4),
            "coverage_min": round(chosen_cov, 4),
            "noise_fit_r_p95": round(noise_p95, 4),
            "noise_fit_r_p99": round(noise_p99, 4),
            "all_null_fit_r_p95": round(all_null_p95, 4),
            "all_null_fit_r_p99": round(all_null_p99, 4),
            "true_fit_r_p01": round(true_r_p01, 4),
            "true_fit_r_p05": round(true_r_p05, 4),
            "true_coverage_p05": round(true_cov_p05, 4),
            "specificity_noise": round(spec_noise, 4),
            "specificity_all_null": round(spec_all_null, 4),
            "sensitivity_true": round(sens_true, 4),
            "n_null_noise": int(np.sum(noise_mask)),
            "n_true": int(len(true_r)),
        }
        entry.update(xsp_stats)
        out_sp[s_key] = entry

    return sp, gs, out_sp


def main() -> int:
    from concurrent.futures import ProcessPoolExecutor

    out_path = REPO_ROOT / "src" / "phylodeconv" / "_data" / "signatures" / "fit_thresholds.json"
    inv = list_signatures().sort_values(["species", "gene_space"]).reset_index(drop=True)
    orth_sigs = {
        str(r["species"]): load_signature(str(r["species"]), gene_space="ortholog")
        for _, r in inv[inv["gene_space"] == "ortholog"].iterrows()
    }
    solver_keys = ("nu-svr", "nnls", "dwls", "music")
    tasks = [(int(i), str(r["species"]), str(r["gene_space"]), orth_sigs) for i, r in inv.iterrows()]

    thresholds: Dict[str, Dict[str, Dict[str, dict]]] = {}
    all_noise_p99: Dict[str, List[float]] = {s: [] for s in solver_keys}

    print(f"Calibrating fit thresholds across {len(inv)} shipped signatures (4 workers)...", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        for sp, gs, out_sp in ex.map(_calibrate_one, tasks):
            thresholds.setdefault(sp, {})[gs] = out_sp
            for sk in solver_keys:
                all_noise_p99[sk].append(float(out_sp[sk]["fit_r_min"]))
            summary = " | ".join(
                f"{sk}: r_min={out_sp[sk]['fit_r_min']:.3f} "
                f"(spec={out_sp[sk]['specificity_noise']:.3f}, sens={out_sp[sk]['sensitivity_true']:.3f})"
                for sk in solver_keys
            )
            print(f"  {sp:10s} [{gs:8s}] -> {summary}", flush=True)

    generic = {
        s_key: {
            "fit_r_min": round(float(np.median(all_noise_p99[s_key])), 4),
            "coverage_min": 0.50,
            "note": "Median noise p99 across all 15 built-in signatures; used for custom signatures without species metadata.",
        }
        for s_key in solver_keys
    }

    payload = {
        "schema_version": "0.6.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "calibration_design": {
            "null_lognormal_per_sig": 200,
            "null_shuffled_per_sig": 200,
            "null_cross_species_or_shuffled_per_sig": 100,
            "true_noiseless_per_sig": 200,
            "true_poisson_per_sig": 200,
            "coverage_min_policy": "min(true_coverage_p05, 0.50) to align with the existing 50% overlap warning threshold while reporting raw true_coverage_p05.",
            "fit_r_min_policy": "max(noise_p99, 0.15) using lognormal + gene-label-shuffled nulls; cross-species distant-clade nulls are recorded separately because immune expression retains partial cross-species structure.",
        },
        "generic": generic,
        "thresholds": thresholds,
    }
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
