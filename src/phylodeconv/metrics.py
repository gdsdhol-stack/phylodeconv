"""Evaluation metrics for deconvolution benchmarking (including compositional and per-cell-type metrics)."""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy import stats


def lins_ccc(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Compute Lin's Concordance Correlation Coefficient (CCC)."""
    yt = np.asarray(y_true, dtype=np.float64).ravel()
    yp = np.asarray(y_pred, dtype=np.float64).ravel()
    fin = np.isfinite(yt) & np.isfinite(yp)
    yt, yp = yt[fin], yp[fin]
    if len(yt) < 2:
        return np.nan
    mt, mp = np.mean(yt), np.mean(yp)
    vt, vp = np.var(yt, ddof=1), np.var(yp, ddof=1)
    cov = np.cov(yt, yp, ddof=1)[0, 1]
    denom = vt + vp + (mt - mp) ** 2
    return float(2.0 * cov / denom) if denom > 1e-15 else 0.0


def _js_divergence(p: np.ndarray, q: np.ndarray, eps: float = 1e-12) -> float:
    """Compute Jensen-Shannon divergence (base 2, bounded in [0, 1]) between two simplex rows."""
    p_s = np.maximum(p, 0.0)
    q_s = np.maximum(q, 0.0)
    ps, qs = float(p_s.sum()), float(q_s.sum())
    if ps <= eps or qs <= eps:
        return np.nan
    p_n = p_s / ps
    q_n = q_s / qs
    m = 0.5 * (p_n + q_n)
    def _kl(a: np.ndarray, b: np.ndarray) -> float:
        nz = a > 0
        return float(np.sum(a[nz] * np.log2(a[nz] / np.maximum(b[nz], eps))))
    val = 0.5 * (_kl(p_n, m) + _kl(q_n, m))
    return float(np.clip(val, 0.0, 1.0))


def _aitchison_distance(p: np.ndarray, q: np.ndarray, pseudocount: float = 1e-4) -> float:
    """Compute Aitchison distance (Euclidean distance in centered log-ratio space)."""
    p_s = np.maximum(p, 0.0) + pseudocount
    q_s = np.maximum(q, 0.0) + pseudocount
    clr_p = np.log(p_s) - np.mean(np.log(p_s))
    clr_q = np.log(q_s) - np.mean(np.log(q_s))
    return float(np.linalg.norm(clr_p - clr_q))


def _bray_curtis(p: np.ndarray, q: np.ndarray, eps: float = 1e-12) -> float:
    """Compute Bray-Curtis dissimilarity bounded in [0, 1]."""
    p_s = np.maximum(p, 0.0)
    q_s = np.maximum(q, 0.0)
    denom = float(np.sum(p_s + q_s))
    if denom <= eps:
        return np.nan
    return float(np.clip(np.sum(np.abs(p_s - q_s)) / denom, 0.0, 1.0))


def evaluate_deconvolution(
    truth: pd.DataFrame,
    predicted: pd.DataFrame,
) -> Tuple[Dict[str, float], pd.DataFrame]:
    """Compute global, compositional, sample-wise, and per-cell-type deconvolution metrics.

    Note: Flattened global `pearson_r` / `lins_ccc` can be inflated by baseline abundance
    differences across cell types (Simpson's paradox). Always inspect
    `median_cell_type_pearson_r`, `per_ct_df`, `mean_jsd`, `mean_bray_curtis`, and
    `mean_aitchison` alongside flattened metrics.
    """
    common_samples = truth.index.intersection(predicted.index)
    common_cts = [c for c in truth.columns if c in predicted.columns]
    if len(common_samples) == 0 or len(common_cts) == 0:
        raise ValueError("No overlapping samples or cell types between truth and predicted.")

    T = truth.loc[common_samples, common_cts].to_numpy(dtype=np.float64)
    P = predicted.loc[common_samples, common_cts].to_numpy(dtype=np.float64)

    fin_flat = np.isfinite(T.ravel()) & np.isfinite(P.ravel())
    t_flat = T.ravel()[fin_flat]
    p_flat = P.ravel()[fin_flat]
    r_glob = float(stats.pearsonr(t_flat, p_flat)[0]) if len(t_flat) >= 2 and np.std(t_flat) > 1e-12 and np.std(p_flat) > 1e-12 else np.nan
    rho_glob = float(stats.spearmanr(t_flat, p_flat)[0]) if len(t_flat) >= 2 and np.std(t_flat) > 1e-12 and np.std(p_flat) > 1e-12 else np.nan
    rmse_glob = float(np.sqrt(np.mean((t_flat - p_flat) ** 2))) if len(t_flat) > 0 else np.nan
    mae_glob = float(np.mean(np.abs(t_flat - p_flat))) if len(t_flat) > 0 else np.nan
    ccc_glob = lins_ccc(t_flat, p_flat)

    sample_rs, sample_rmses, sample_jsds, sample_aits, sample_bcs = [], [], [], [], []
    for i in range(T.shape[0]):
        fin_i = np.isfinite(T[i]) & np.isfinite(P[i])
        ti, pi = T[i, fin_i], P[i, fin_i]
        if len(ti) >= 2:
            sample_rmses.append(float(np.sqrt(np.mean((ti - pi) ** 2))))
            if np.std(ti) > 1e-12 and np.std(pi) > 1e-12:
                sample_rs.append(float(stats.pearsonr(ti, pi)[0]))
            sample_jsds.append(_js_divergence(ti, pi))
            sample_aits.append(_aitchison_distance(ti, pi))
            sample_bcs.append(_bray_curtis(ti, pi))

    ct_rows = []
    for j, ct in enumerate(common_cts):
        fin_j = np.isfinite(T[:, j]) & np.isfinite(P[:, j])
        yt, yp = T[fin_j, j], P[fin_j, j]
        r_ct = float(stats.pearsonr(yt, yp)[0]) if len(yt) >= 2 and np.std(yt) > 1e-12 and np.std(yp) > 1e-12 else np.nan
        rho_ct = float(stats.spearmanr(yt, yp)[0]) if len(yt) >= 2 and np.std(yt) > 1e-12 and np.std(yp) > 1e-12 else np.nan
        if len(yt) >= 2 and np.var(yt, ddof=1) > 1e-12:
            slope = float(np.cov(yt, yp, ddof=1)[0, 1] / np.var(yt, ddof=1))
        else:
            slope = np.nan
        ct_rows.append(
            {
                "cell_type": ct,
                "pearson_r": r_ct,
                "spearman_rho": rho_ct,
                "rmse": float(np.sqrt(np.mean((yt - yp) ** 2))) if len(yt) > 0 else np.nan,
                "mae": float(np.mean(np.abs(yt - yp))) if len(yt) > 0 else np.nan,
                "lins_ccc": lins_ccc(yt, yp),
                "bias": float(np.mean(yp - yt)) if len(yt) > 0 else np.nan,
                "slope": slope,
                "mean_true": float(np.mean(yt)) if len(yt) > 0 else np.nan,
                "mean_pred": float(np.mean(yp)) if len(yt) > 0 else np.nan,
            }
        )
    ct_df = pd.DataFrame(ct_rows)
    valid_ct_r = ct_df["pearson_r"].dropna().to_numpy(dtype=np.float64)
    valid_ct_rho = ct_df["spearman_rho"].dropna().to_numpy(dtype=np.float64)
    valid_jsd = [v for v in sample_jsds if np.isfinite(v)]
    valid_ait = [v for v in sample_aits if np.isfinite(v)]
    valid_bc = [v for v in sample_bcs if np.isfinite(v)]

    global_metrics = {
        "n_samples": int(len(common_samples)),
        "n_cell_types": int(len(common_cts)),
        "pearson_r": r_glob,
        "spearman_rho": rho_glob,
        "rmse": rmse_glob,
        "mae": mae_glob,
        "lins_ccc": ccc_glob,
        "mean_sample_pearson_r": float(np.mean(sample_rs)) if sample_rs else np.nan,
        "mean_sample_rmse": float(np.mean(sample_rmses)) if sample_rmses else np.nan,
        "median_cell_type_pearson_r": float(np.median(valid_ct_r)) if valid_ct_r.size else np.nan,
        "mean_cell_type_pearson_r": float(np.mean(valid_ct_r)) if valid_ct_r.size else np.nan,
        "median_cell_type_spearman_rho": float(np.median(valid_ct_rho)) if valid_ct_rho.size else np.nan,
        "mean_jsd": float(np.mean(valid_jsd)) if valid_jsd else np.nan,
        "mean_bray_curtis": float(np.mean(valid_bc)) if valid_bc else np.nan,
        "mean_aitchison": float(np.mean(valid_ait)) if valid_ait else np.nan,
    }

    return global_metrics, ct_df
