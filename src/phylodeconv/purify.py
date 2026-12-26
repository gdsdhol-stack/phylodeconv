"""Cell-type-specific gene expression purification (Group NNLS, Ridge, Empirical Bayes shrinkage)."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats as sp_stats
from scipy.optimize import nnls


@dataclass
class PurifyResult:
    """Output of cell-type-specific gene expression purification."""

    group_gep: pd.DataFrame
    group_se: pd.DataFrame
    gene_r2: pd.Series
    collinearity: pd.DataFrame
    condition_number: float
    method: str
    sample_gep: Optional[Dict[str, pd.DataFrame]] = None
    shrinkage_weights: Optional[pd.DataFrame] = None
    de_results: Optional[Dict[str, pd.DataFrame]] = None
    diagnostics: Dict[str, Any] = field(default_factory=dict)


def compute_collinearity_diagnostics(
    proportions: pd.DataFrame,
    vif_threshold: float = 10.0,
    min_mean_frac: float = 0.02,
    min_std_frac: float = 0.015,
) -> Tuple[pd.DataFrame, float]:
    """Compute condition number, per-cell-type VIF, and identifiability flags for F (samples x K)."""
    F = proportions.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    cell_types = list(proportions.columns)
    n_samples, k_cts = F.shape

    if n_samples == 0 or k_cts == 0:
        raise ValueError("proportions must have at least 1 sample and 1 cell type.")

    # Condition number of F (scale-invariant column norms for stability)
    col_norms = np.linalg.norm(F, axis=0)
    nz = col_norms > 1e-12
    if int(np.sum(nz)) >= 2:
        cond = float(np.linalg.cond(F[:, nz]))
    else:
        cond = np.inf

    # Exact intercept-free VIF for simplex regression y = F @ beta:
    # VIF_j = ((F^T F)^{-1})_{jj} * (F^T F)_{jj} (equals 1 / (1 - R^2_uncentered)).
    # Using an intercept with rows summing to 1 causes artificial exact collinearity (VIF = inf).
    gram = F.T @ F
    gram_diag = np.diag(gram)
    vif_vec = np.full(k_cts, np.inf, dtype=np.float64)
    if k_cts == 1:
        vif_vec[0] = 1.0 if gram_diag[0] > 1e-12 else np.inf
    elif n_samples > k_cts and int(np.sum(nz)) == k_cts:
        try:
            gram_inv = np.linalg.pinv(gram, rcond=1e-12)
            raw_vif = np.diag(gram_inv) * gram_diag
            vif_vec = np.where(np.isfinite(raw_vif) & (raw_vif >= 1.0 - 1e-6), np.maximum(raw_vif, 1.0), np.inf)
        except np.linalg.LinAlgError:
            vif_vec[:] = np.inf
    else:
        for j in range(k_cts):
            if gram_diag[j] <= 1e-12:
                continue
            other_cols = [c for c in range(k_cts) if c != j and nz[c]]
            if not other_cols:
                vif_vec[j] = 1.0
                continue
            X_other = F[:, other_cols]
            coef, _, _, _ = np.linalg.lstsq(X_other, F[:, j], rcond=None)
            y_hat = X_other @ coef
            ss_res = float(np.sum((F[:, j] - y_hat) ** 2))
            ss_tot = float(gram_diag[j])
            r2_u = float(np.clip(1.0 - ss_res / max(ss_tot, 1e-12), 0.0, 1.0 - 1e-9))
            vif_vec[j] = 1.0 / (1.0 - r2_u)

    rows: List[Dict[str, Any]] = []
    for j, ct in enumerate(cell_types):
        y = F[:, j]
        mean_f = float(np.mean(y))
        std_f = float(np.std(y, ddof=1)) if n_samples > 1 else 0.0
        eff_n = float(np.sum(y))
        vif = float(vif_vec[j])

        identifiable = bool(
            np.isfinite(vif)
            and vif <= vif_threshold
            and mean_f >= min_mean_frac
            and std_f >= min_std_frac
            and n_samples > k_cts
        )
        rows.append(
            {
                "cell_type": ct,
                "mean_fraction": mean_f,
                "std_fraction": std_f,
                "effective_n": eff_n,
                "vif": vif,
                "identifiable": identifiable,
            }
        )

    diag_df = pd.DataFrame(rows).set_index("cell_type")
    return diag_df, cond


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs gracefully."""
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    fin = np.isfinite(p)
    m = int(np.sum(fin))
    if m == 0:
        return out
    pf = p[fin]
    order = np.argsort(pf)
    ranked = pf[order]
    adj = ranked * (m / np.arange(1, m + 1, dtype=np.float64))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m, dtype=np.float64)
    res[order] = adj
    out[fin] = res
    return out


def test_celltype_de(
    sample_gep: Dict[str, pd.DataFrame],
    group_labels: pd.Series | Dict[str, str],
    group_a: str,
    group_b: str,
    pseudocount: float = 1.0,
) -> Dict[str, pd.DataFrame]:
    """Run per-cell-type Welch two-sample t-test on log2(expr + pseudocount) imputed GEPs."""
    labels = pd.Series(group_labels) if isinstance(group_labels, dict) else group_labels.copy()
    de_out: Dict[str, pd.DataFrame] = {}

    for ct, mat in sample_gep.items():
        common_s = [s for s in mat.columns if s in labels.index]
        s_a = [s for s in common_s if str(labels.loc[s]) == str(group_a)]
        s_b = [s for s in common_s if str(labels.loc[s]) == str(group_b)]
        if len(s_a) < 2 or len(s_b) < 2:
            warnings.warn(
                f"Cell type '{ct}' has fewer than 2 samples in '{group_a}' ({len(s_a)}) or '{group_b}' ({len(s_b)}); skipping DE.",
                RuntimeWarning,
            )
            continue
        A = np.log2(np.maximum(mat[s_a].to_numpy(dtype=np.float64), 0.0) + float(pseudocount))
        B = np.log2(np.maximum(mat[s_b].to_numpy(dtype=np.float64), 0.0) + float(pseudocount))
        mean_a = np.mean(A, axis=1)
        mean_b = np.mean(B, axis=1)
        log2fc = mean_a - mean_b
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            t_stat, p_val = sp_stats.ttest_ind(A, B, axis=1, equal_var=False)
        q_val = _bh_fdr(p_val)
        de_df = pd.DataFrame(
            {
                f"mean_log2_{group_a}": mean_a,
                f"mean_log2_{group_b}": mean_b,
                "log2fc": log2fc,
                "t_stat": t_stat,
                "p_value": p_val,
                "fdr": q_val,
            },
            index=mat.index,
        )
        de_out[ct] = de_df
    return de_out


def purify_expression(
    bulk: pd.DataFrame,
    proportions: pd.DataFrame,
    method: str = "eb_shrink",
    prior_signature: Optional[pd.DataFrame] = None,
    alpha: Optional[float] = None,
    min_mean_expr: float = 0.0,
    return_sample_gep: bool = True,
    group_labels: Optional[pd.Series | Dict[str, str]] = None,
    contrast: Optional[Tuple[str, str]] = None,
) -> PurifyResult:
    """Purify cell-type-specific gene expression profiles from bulk mixtures and cell fractions.

    Implements three solvers covering CIBERSORTx Group/High-Resolution use cases without
    gene-imputation dropout:
      - 'group_nnls': Per-gene non-negative least squares (CIBERSORTx Group-mode analog).
      - 'ridge': Non-negative L2-regularized regression shrinking poorly identifiable cell types
        toward `prior_signature` (if provided) or the bulk gene mean.
      - 'eb_shrink' (default): Empirical Bayes shrinkage (bMIND/BLADE-inspired) producing both
        group-level purified GEPs and sample-level high-resolution posterior mean matrices
        `E[X_{g,i,k} | y_{g,i}, F_i]` across all expressed genes.

    Args:
        bulk: Linear-scale expression matrix (genes x samples).
        proportions: Cell-type fraction matrix (samples x cell_types).
        method: One of 'eb_shrink', 'ridge', or 'group_nnls'.
        prior_signature: Optional prior cell-type signature (genes x cell_types) for shrinkage.
        alpha: Optional L2 penalty strength for 'ridge'/'eb_shrink' (auto-scaled from condition
            number and sample count when None).
        min_mean_expr: Drop genes with mean bulk expression strictly below this threshold.
        return_sample_gep: When True (and method=='eb_shrink' or 'ridge'), compute sample-level
            posterior GEPs (Dict[cell_type, DataFrame(genes x samples)]).
        group_labels: Optional sample-to-group labels for cell-type-specific DE testing.
        contrast: Optional (group_a, group_b) tuple when `group_labels` is provided.

    Returns:
        PurifyResult containing group_gep, group_se, gene_r2, collinearity diagnostics,
        optional sample_gep, shrinkage_weights, and optional de_results.
    """
    if method not in ("eb_shrink", "ridge", "group_nnls"):
        raise ValueError(f"Unknown method '{method}'. Choose 'eb_shrink', 'ridge', or 'group_nnls'.")

    common_samples = [s for s in bulk.columns if s in proportions.index]
    if len(common_samples) < 3:
        raise ValueError(
            f"Need at least 3 overlapping samples between bulk ({bulk.shape[1]}) and proportions ({proportions.shape[0]}); "
            f"found {len(common_samples)}."
        )

    blk = bulk[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    if min_mean_expr > 0.0:
        blk = blk.loc[blk.mean(axis=1) >= float(min_mean_expr)]
    if blk.shape[0] == 0:
        raise ValueError("No genes remain in bulk after min_mean_expr filtering.")

    props = proportions.loc[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    row_sums = props.sum(axis=1)
    props = props.div(row_sums.where(row_sums > 1e-12, 1.0), axis=0)

    col_diag, cond_num = compute_collinearity_diagnostics(props)
    n_unid = int((~col_diag["identifiable"]).sum())
    if n_unid > 0:
        bad_cts = list(col_diag.index[~col_diag["identifiable"]])
        warnings.warn(
            f"purify_expression ({method}): {n_unid}/{len(col_diag)} cell type(s) have high collinearity "
            f"or low abundance/variance ({bad_cts}; kappa={cond_num:.1f}); shrinkage is recommended.",
            RuntimeWarning,
        )

    F = props.to_numpy(dtype=np.float64)  # (N, K)
    Y = blk.to_numpy(dtype=np.float64)    # (G, N)
    genes = list(blk.index)
    cell_types = list(props.columns)
    n_genes, n_samples = Y.shape
    k_cts = F.shape[1]

    # Optional prior signature alignment (rescaled per gene to match bulk mean scale)
    bulk_gene_mean = np.mean(Y, axis=1)  # (G,)
    prior_mat = np.tile(bulk_gene_mean[:, None], (1, k_cts))
    has_prior_gene = np.zeros(n_genes, dtype=bool)
    if prior_signature is not None:
        ps = prior_signature.apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
        ps.index = ps.index.astype(str)
        ov = [g for g in genes if g in ps.index]
        ov_cts = [c for c in cell_types if c in ps.columns]
        if ov and ov_cts:
            g_to_idx = {g: i for i, g in enumerate(genes)}
            c_to_idx = {c: j for j, c in enumerate(cell_types)}
            sub_ps = ps.loc[ov, ov_cts].to_numpy(dtype=np.float64)
            f_sub = props[ov_cts].to_numpy(dtype=np.float64)
            for row_i, g in enumerate(ov):
                gi = g_to_idx[g]
                p_vec = sub_ps[row_i]
                pred_m = float(np.mean(f_sub @ p_vec))
                if pred_m > 1e-8 and bulk_gene_mean[gi] > 0.0:
                    scale_g = bulk_gene_mean[gi] / pred_m
                    for col_j, ct in enumerate(ov_cts):
                        prior_mat[gi, c_to_idx[ct]] = p_vec[col_j] * scale_g
                    has_prior_gene[gi] = True

    # Auto-calibrate ridge strength from F's leverage and VIF when alpha is None
    FtF = F.T @ F
    trace_scale = float(np.trace(FtF)) / max(k_cts, 1)
    if alpha is None:
        if method == "group_nnls":
            lam_vec = np.zeros(k_cts, dtype=np.float64)
        else:
            # Mild adaptive penalty scaled by per-cell-type VIF (high VIF -> stronger shrinkage)
            vifs = np.clip(np.where(np.isfinite(col_diag["vif"].to_numpy()), col_diag["vif"].to_numpy(), 50.0), 1.0, 50.0)
            base_lam = 0.05 * trace_scale
            lam_vec = base_lam * np.sqrt(vifs / np.min(vifs))
    else:
        lam_vec = np.full(k_cts, max(float(alpha), 0.0), dtype=np.float64)

    group_gep = np.zeros((n_genes, k_cts), dtype=np.float64)
    group_se = np.full((n_genes, k_cts), np.nan, dtype=np.float64)
    gene_r2 = np.zeros(n_genes, dtype=np.float64)
    resid_var = np.zeros(n_genes, dtype=np.float64)

    dof = max(n_samples - k_cts, 1)
    # Precompute inverse design covariance for SE estimation
    cov_base = np.linalg.pinv(FtF + np.diag(np.maximum(lam_vec, 1e-8)))
    diag_cov = np.maximum(np.diag(cov_base), 0.0)

    if method == "group_nnls":
        for gi in range(n_genes):
            y_g = Y[gi]
            if float(np.max(y_g)) <= 1e-12:
                continue
            coef, _ = nnls(F, y_g)
            y_hat = F @ coef
            res = y_g - y_hat
            ss_res = float(np.dot(res, res))
            ss_tot = float(np.sum((y_g - bulk_gene_mean[gi]) ** 2))
            s2 = ss_res / dof
            group_gep[gi] = coef
            group_se[gi] = np.sqrt(s2 * diag_cov)
            resid_var[gi] = s2
            gene_r2[gi] = float(np.clip(1.0 - ss_res / max(ss_tot, 1e-12), 0.0, 1.0)) if ss_tot > 1e-12 else 0.0
    else:
        # Augmented system for non-negative ridge toward prior_mat[gi]:
        # min_{e >= 0} ||F e - y_g||^2 + ||D^{1/2} (e - mu_g)||^2
        sqrt_lam = np.sqrt(np.maximum(lam_vec, 0.0))
        A_aug = np.vstack([F, np.diag(sqrt_lam)])
        for gi in range(n_genes):
            y_g = Y[gi]
            if float(np.max(y_g)) <= 1e-12:
                continue
            mu_g = prior_mat[gi]
            b_aug = np.concatenate([y_g, sqrt_lam * mu_g])
            coef, _ = nnls(A_aug, b_aug)
            y_hat = F @ coef
            res = y_g - y_hat
            ss_res = float(np.dot(res, res))
            ss_tot = float(np.sum((y_g - bulk_gene_mean[gi]) ** 2))
            s2 = ss_res / dof
            group_gep[gi] = coef
            group_se[gi] = np.sqrt(s2 * diag_cov)
            resid_var[gi] = s2
            gene_r2[gi] = float(np.clip(1.0 - ss_res / max(ss_tot, 1e-12), 0.0, 1.0)) if ss_tot > 1e-12 else 0.0

    # Sample-level high-resolution Empirical Bayes posterior imputation
    # Model: X_{g,i,k} ~ N(mu_{g,k}, tau^2_{g,k}),  y_{g,i} = sum_k F_{i,k} X_{g,i,k} + eps_{g,i}
    # Posterior mean: E[X_{g,i,k} | y_{g,i}, F_i] = mu_{g,k} + (tau^2_{g,k} F_{i,k} / (sigma^2_g + sum_j F_{i,j}^2 tau^2_{g,j})) * (y_{g,i} - F_i . mu_g)
    sample_gep: Optional[Dict[str, pd.DataFrame]] = None
    shrink_df: Optional[pd.DataFrame] = None

    if return_sample_gep and method in ("eb_shrink", "ridge"):
        # Estimate biological variance tau^2_{g,k} from group_gep scale + residual variance
        # Using empirical Bayes variance pooling across genes for stability
        # For each gene g, total residual variance s2_g splits between biological cell-type variation
        # (weighted by mu_{g,k}^2) and technical noise sigma^2_g
        eps_floor = 1e-6
        mu_sq = np.maximum(group_gep, 0.0) ** 2 + eps_floor
        # Per-sample expected weight denominator F^2 @ mu_sq^T -> (N, G)
        # Empirical Bayes: allocate fraction rho_g of residual variance to biological cell variation
        f2_mean = np.mean(F ** 2, axis=0)  # (K,)
        denom_bio = np.maximum(mu_sq @ f2_mean, eps_floor)  # (G,)
        # Prior biological CV^2 shrinkage toward global median CV^2 across expressed genes
        raw_cv2 = resid_var / denom_bio
        pos_g = bulk_gene_mean > 1e-6
        med_cv2 = float(np.median(raw_cv2[pos_g])) if np.any(pos_g) else 0.1
        # Empirical Bayes shrinkage of gene-level CV^2 toward med_cv2 (prior df d0 = 5)
        d0 = 5.0
        eb_cv2 = (dof * raw_cv2 + d0 * med_cv2) / (dof + d0)
        # Split variance: 75% biological (cell-type-attributable) vs 25% measurement noise floor
        tau2 = (0.75 * eb_cv2[:, None]) * mu_sq  # (G, K)
        sigma2 = np.maximum(0.25 * resid_var, eps_floor)  # (G,)

        # Residual matrix R = Y - group_gep @ F.T  -> (G, N)
        R = Y - (group_gep @ F.T)
        # Denominator per (g, i): sigma2[g] + sum_k F_{i,k}^2 * tau2_{g,k}  -> (G, N)
        post_denom = sigma2[:, None] + (tau2 @ (F ** 2).T)
        post_denom = np.maximum(post_denom, eps_floor)

        sample_gep = {}
        shrink_means = np.zeros((n_genes, k_cts), dtype=np.float64)
        for j, ct in enumerate(cell_types):
            # Gain weight for (g, i): tau2_{g,j} * F_{i,j} / post_denom_{g,i}
            gain = (tau2[:, j : j + 1] * F[:, j][None, :]) / post_denom  # (G, N)
            X_post = np.maximum(group_gep[:, j : j + 1] + gain * R, 0.0)
            sample_gep[ct] = pd.DataFrame(X_post, index=genes, columns=common_samples)
            shrink_means[:, j] = np.mean(gain * F[:, j][None, :], axis=1)
        shrink_df = pd.DataFrame(shrink_means, index=genes, columns=cell_types)

    de_results: Optional[Dict[str, pd.DataFrame]] = None
    if group_labels is not None and sample_gep is not None:
        lbl_s = pd.Series(group_labels) if isinstance(group_labels, dict) else group_labels
        if contrast is not None:
            ga, gb = contrast
        else:
            uniq = sorted(pd.unique(lbl_s.loc[lbl_s.index.intersection(common_samples)].astype(str)))
            if len(uniq) >= 2:
                ga, gb = uniq[0], uniq[1]
            else:
                ga, gb = None, None
        if ga is not None and gb is not None:
            de_results = test_celltype_de(sample_gep, lbl_s, ga, gb)

    return PurifyResult(
        group_gep=pd.DataFrame(group_gep, index=genes, columns=cell_types),
        group_se=pd.DataFrame(group_se, index=genes, columns=cell_types),
        gene_r2=pd.Series(gene_r2, index=genes, name="r2"),
        collinearity=col_diag,
        condition_number=cond_num,
        method=method,
        sample_gep=sample_gep,
        shrinkage_weights=shrink_df,
        de_results=de_results,
        diagnostics={
            "n_genes": n_genes,
            "n_samples": n_samples,
            "n_cell_types": k_cts,
            "n_identifiable_cell_types": int(col_diag["identifiable"].sum()),
            "n_prior_aligned_genes": int(np.sum(has_prior_gene)),
            "lambda_by_cell_type": {ct: float(l) for ct, l in zip(cell_types, lam_vec)},
            "median_gene_r2": float(np.median(gene_r2)),
        },
    )
