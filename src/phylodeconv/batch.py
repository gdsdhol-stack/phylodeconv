"""CIBERSORTx-style S-mode and B-mode empirical Bayes ComBat cross-platform batch correction."""

from __future__ import annotations

import inspect
import warnings
from typing import Any, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from .deconv import DeconvResult, NuSVRDeconvolver, _validate_and_align


def _it_sol(
    sdat: np.ndarray,
    g_hat: np.ndarray,
    d_hat: np.ndarray,
    g_bar: float,
    t2: float,
    a: float,
    b: float,
    conv: float = 1e-4,
    max_iter: int = 100,
) -> Tuple[np.ndarray, np.ndarray]:
    """Iterative empirical Bayes solver for Johnson, Li & Rabinovic (2007) ComBat."""
    n = np.sum(~np.isnan(sdat), axis=1).astype(np.float64)
    g_old = g_hat.copy()
    d_old = d_hat.copy()

    for _ in range(max_iter):
        g_new = (t2 * n * g_hat + d_old * g_bar) / np.maximum(t2 * n + d_old, 1e-12)
        resid = sdat - g_new[:, None]
        sum2 = np.nansum(resid ** 2, axis=1)
        d_new = (0.5 * sum2 + b) / np.maximum(n / 2.0 + a - 1.0, 1e-6)
        d_new = np.maximum(d_new, 1e-6)

        chg_g = np.max(np.abs(g_new - g_old) / np.maximum(np.abs(g_old), 1e-8))
        chg_d = np.max(np.abs(d_new - d_old) / np.maximum(np.abs(d_old), 1e-8))
        g_old = g_new
        d_old = d_new
        if max(chg_g, chg_d) < conv:
            break
    return g_old, d_old


def combat_adjust(
    data: np.ndarray,
    batch: np.ndarray,
    ref_batch: int = 0,
    log_transform: bool = True,
    min_scale_floor: float = 0.1,
) -> np.ndarray:
    """Parametric empirical Bayes ComBat adjustment anchored to a reference batch.

    Args:
        data: (n_genes, n_samples) non-negative expression matrix.
        batch: 1D integer array of batch labels (length n_samples).
        ref_batch: Batch label treated as the target/reference space (left unchanged).
        log_transform: If True, apply ComBat on log2(x + 1) and back-transform to linear space.
        min_scale_floor: Lower floor on estimated empirical-Bayes variance scale `d_star`
            to prevent division blow-ups on small/homogeneous cohorts.

    Returns:
        Batch-adjusted matrix of the same shape as `data`.
    """
    X = np.asarray(data, dtype=np.float64)
    b = np.asarray(batch)
    if log_transform:
        Y = np.log2(np.maximum(X, 0.0) + 1.0)
    else:
        Y = X.copy()

    unique_batches = np.unique(b)
    if len(unique_batches) < 2 or ref_batch not in unique_batches:
        return X.copy()

    ref_mask = b == ref_batch
    if int(np.sum(ref_mask)) < 2:
        warnings.warn(
            "Reference batch has <2 samples; ComBat cannot estimate variance and returns unadjusted data.",
            RuntimeWarning,
        )
        return X.copy()

    ref_mean = np.nanmean(Y[:, ref_mask], axis=1)
    ref_var = np.nanvar(Y[:, ref_mask], axis=1, ddof=1)
    all_var = np.nanvar(Y, axis=1, ddof=1)

    active = np.isfinite(ref_mean) & np.isfinite(ref_var) & (ref_var > 1e-8) & (all_var > 1e-8)
    out = Y.copy()
    if int(np.sum(active)) < 5:
        return np.maximum(2.0 ** np.clip(out, 0.0, 25.0) - 1.0, 0.0) if log_transform else out

    Y_act = Y[active]
    grand_mean = ref_mean[active]
    var_pooled = np.maximum(ref_var[active], 1e-6)
    sd_pooled = np.sqrt(var_pooled)

    s_data = (Y_act - grand_mean[:, None]) / sd_pooled[:, None]

    for batch_id in unique_batches:
        if batch_id == ref_batch:
            continue
        b_mask = b == batch_id
        if int(np.sum(b_mask)) < 2:
            continue
        s_b = s_data[:, b_mask]
        g_hat = np.nanmean(s_b, axis=1)
        d_hat = np.maximum(np.nanvar(s_b, axis=1, ddof=1), 1e-6)

        g_bar = float(np.nanmean(g_hat))
        t2 = float(max(np.nanvar(g_hat, ddof=1), 1e-6))
        m_d = float(np.nanmean(d_hat))
        s2_d = float(max(np.nanvar(d_hat, ddof=1), 1e-6))
        a_prior = (2.0 * s2_d + m_d ** 2) / s2_d
        b_prior = (m_d * s2_d + m_d ** 3) / s2_d

        g_star, d_star = _it_sol(s_b, g_hat, d_hat, g_bar, t2, a_prior, b_prior)
        d_star = np.maximum(d_star, float(min_scale_floor))
        s_adj = (s_b - g_star[:, None]) / np.sqrt(d_star[:, None])
        out[np.ix_(active, np.where(b_mask)[0])] = s_adj * sd_pooled[:, None] + grand_mean[:, None]

    if log_transform:
        finite_y = Y[np.isfinite(Y)]
        max_log = max(float(np.max(finite_y)) + 3.0, 25.0) if finite_y.size > 0 else 25.0
        out = np.clip(out, 0.0, max_log)
        return np.maximum(2.0 ** out - 1.0, 0.0)
    return out


def _call_deconvolver(
    deconvolver: Any,
    bulk: pd.DataFrame,
    signature: pd.DataFrame,
    n_permutations: Optional[int] = None,
    **kwargs: Any,
) -> DeconvResult:
    """Invoke any compatible deconvolver (NuSVR, NNLS, DWLS, MuSiC, or custom)."""
    sig = inspect.signature(deconvolver.deconvolve)
    params = sig.parameters
    call_kwargs = dict(kwargs)
    if "n_permutations" in params and n_permutations is not None:
        call_kwargs["n_permutations"] = n_permutations
    elif "n_permutations" not in params and n_permutations and n_permutations > 0:
        warnings.warn(
            f"{type(deconvolver).__name__} does not support permutation p-values; ignoring n_permutations={n_permutations}.",
            RuntimeWarning,
        )
    # Only forward extra kwargs accepted by target deconvolver
    filtered = {k: v for k, v in call_kwargs.items() if k in params}
    return deconvolver.deconvolve(bulk, signature, **filtered)


def _merge_batch_stats(res: DeconvResult, init_res: DeconvResult) -> None:
    """Keep pre-ComBat and post-ComBat stats explicitly labeled and internally consistent."""
    res.stats["adjusted_pearson_r"] = res.stats["pearson_r"].copy()
    res.stats["adjusted_rmse_z"] = res.stats["rmse_z"].copy()
    res.stats["adjusted_best_nu"] = res.stats["best_nu"].copy()
    res.stats["adjusted_abs_scale"] = res.stats["abs_scale"].copy()
    if "fit_r" in res.stats.columns:
        res.stats["adjusted_fit_r"] = res.stats["fit_r"].copy()

    res.stats["raw_pearson_r"] = init_res.stats["pearson_r"].copy()
    res.stats["raw_rmse_z"] = init_res.stats["rmse_z"].copy()
    res.stats["raw_best_nu"] = init_res.stats["best_nu"].copy()
    res.stats["raw_p_value"] = init_res.stats["p_value"].copy()
    res.stats["raw_abs_scale"] = init_res.stats["abs_scale"].copy()

    res.stats["pearson_r"] = init_res.stats["pearson_r"].copy()
    res.stats["rmse_z"] = init_res.stats["rmse_z"].copy()
    res.stats["best_nu"] = init_res.stats["best_nu"].copy()
    res.stats["p_value"] = init_res.stats["p_value"].copy()
    res.stats["abs_scale"] = init_res.stats["abs_scale"].copy()
    for col in ("coverage_gene_frac", "coverage_expr_frac", "fit_r", "linear_fit_r", "fit_ok", "fit_flag"):
        if col in init_res.stats.columns:
            res.stats[col] = init_res.stats[col].copy()


def _scale_recon_to_obs(M_recon: np.ndarray, M_obs: np.ndarray) -> Tuple[np.ndarray, float]:
    """Scale single-cell reconstruction to observed bulk library scale (safe on sparse bulks)."""
    obs_sums = np.nansum(np.maximum(M_obs, 0.0), axis=0)
    rec_sums = np.nansum(np.maximum(M_recon, 0.0), axis=0)
    obs_med_sum = max(float(np.nanmedian(obs_sums)), 1.0)
    rec_med_sum = max(float(np.nanmedian(rec_sums)), 1.0)
    scale_factor = obs_med_sum / rec_med_sum
    return M_recon * scale_factor, scale_factor


class BatchCorrector:
    """CIBERSORTx-style S-mode (single-cell) and B-mode (bulk) cross-platform batch correction."""

    def __init__(
        self,
        deconvolver: Optional[Any] = None,
        n_artificial_mixtures: int = 100,
        random_state: int = 42,
        min_scale_floor: float = 0.1,
    ):
        self.deconvolver = deconvolver or NuSVRDeconvolver()
        self.n_artificial_mixtures = int(n_artificial_mixtures)
        self.random_state = int(random_state)
        self.min_scale_floor = float(min_scale_floor)

    def _warn_small_cohort(self, n_samples: int, mode_label: str) -> None:
        if n_samples < 10:
            warnings.warn(
                f"{mode_label} ComBat called on only {n_samples} samples (<10); empirical Bayes shrinkage "
                "may compress biological inter-sample variance and overfit adjusted_pearson_r.",
                RuntimeWarning,
            )

    def deconvolve_b_mode(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        n_permutations: Optional[int] = None,
        **deconv_kwargs: Any,
    ) -> DeconvResult:
        """B-mode batch correction (bulk -> signature space) with non-circular pre-ComBat p-values."""
        from .deconv import preprocess_for_platform

        if bulk.shape[1] < 2:
            return _call_deconvolver(self.deconvolver, bulk, signature, n_permutations=n_permutations, **deconv_kwargs)
        self._warn_small_cohort(bulk.shape[1], "B-mode")

        plat_req = deconv_kwargs.get("platform", getattr(self.deconvolver, "platform", "auto"))
        blk_proc, eff_plat, _ = preprocess_for_platform(bulk, signature, platform=plat_req)
        inner_kwargs = dict(deconv_kwargs)
        inner_kwargs["platform"] = eff_plat

        init_res = _call_deconvolver(self.deconvolver, blk_proc, signature, n_permutations=n_permutations, **inner_kwargs)
        # Reconstruct strictly in mRNA space using raw_mrna_fractions (before cell-size scaling!)
        f0_df = init_res.raw_mrna_fractions if init_res.raw_mrna_fractions is not None else init_res.fractions
        if f0_df.isna().any().any():
            warnings.warn(
                "Initial deconvolution returned NaN fractions for >=1 sample; skipping B-mode ComBat.",
                RuntimeWarning,
            )
            return init_res

        blk_sub, sig_sub, common, _ = _validate_and_align(
            blk_proc,
            signature,
            min_overlap_genes=getattr(self.deconvolver, "min_overlap_genes", 20),
        )
        S = sig_sub.loc[common].to_numpy(dtype=np.float64)
        known_cols = [c for c in sig_sub.columns if c in f0_df.columns]
        F0 = f0_df[known_cols].to_numpy(dtype=np.float64).T  # cell_types x samples
        M_recon = S[:, : len(known_cols)] @ F0
        M_obs = blk_sub.loc[common].to_numpy(dtype=np.float64)

        if np.any(~np.isfinite(M_obs)):
            warnings.warn(
                "Bulk overlap matrix contains non-finite values; skipping B-mode ComBat.",
                RuntimeWarning,
            )
            return init_res

        obs_med = np.median(M_obs, axis=0, keepdims=True)
        rec_med = np.median(M_recon, axis=0, keepdims=True)
        if np.any(obs_med <= 1e-6) or np.any(rec_med <= 1e-6):
            M_recon_scaled, _ = _scale_recon_to_obs(M_recon, M_obs)
        else:
            M_recon_scaled = M_recon * (obs_med / rec_med)

        combined = np.hstack([M_recon_scaled, M_obs])
        batch = np.array([0] * M_recon.shape[1] + [1] * M_obs.shape[1])
        adjusted = combat_adjust(
            combined,
            batch=batch,
            ref_batch=0,
            log_transform=True,
            min_scale_floor=self.min_scale_floor,
        )
        M_adj = adjusted[:, M_recon.shape[1]:]

        blk_adj = blk_sub.copy()
        blk_adj.loc[common] = M_adj
        # Pass already-linearized adjusted bulk with platform='rnaseq' if it was moved to signature space,
        # preserving eff_plat for gamma selection when signature came from RNA-seq
        res = _call_deconvolver(self.deconvolver, blk_adj, sig_sub, n_permutations=0, **inner_kwargs)
        _merge_batch_stats(res, init_res)
        res.method = f"{init_res.method}+B-mode"
        return res

    def deconvolve_s_mode(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        n_permutations: Optional[int] = None,
        **deconv_kwargs: Any,
    ) -> DeconvResult:
        """S-mode batch correction (single-cell signature -> bulk platform space)."""
        from .deconv import preprocess_for_platform

        if bulk.shape[1] < 2:
            return _call_deconvolver(self.deconvolver, bulk, signature, n_permutations=n_permutations, **deconv_kwargs)
        self._warn_small_cohort(bulk.shape[1], "S-mode")

        plat_req = deconv_kwargs.get("platform", getattr(self.deconvolver, "platform", "auto"))
        blk_proc, eff_plat, _ = preprocess_for_platform(bulk, signature, platform=plat_req)
        inner_kwargs = dict(deconv_kwargs)
        inner_kwargs["platform"] = eff_plat

        init_res = _call_deconvolver(self.deconvolver, blk_proc, signature, n_permutations=n_permutations, **inner_kwargs)
        f0_df = init_res.raw_mrna_fractions if init_res.raw_mrna_fractions is not None else init_res.fractions
        if f0_df.isna().any().any():
            warnings.warn(
                "Initial deconvolution returned NaN fractions for >=1 sample; skipping S-mode ComBat.",
                RuntimeWarning,
            )
            return init_res

        blk_sub, sig_sub, common, _ = _validate_and_align(
            blk_proc,
            signature,
            min_overlap_genes=getattr(self.deconvolver, "min_overlap_genes", 20),
        )
        S = sig_sub.loc[common].to_numpy(dtype=np.float64)
        M_obs = blk_sub.loc[common].to_numpy(dtype=np.float64)
        if np.any(~np.isfinite(M_obs)):
            warnings.warn(
                "Bulk overlap matrix contains non-finite values; skipping S-mode ComBat.",
                RuntimeWarning,
            )
            return init_res

        known_cols = [c for c in sig_sub.columns if c in f0_df.columns]
        F0 = f0_df[known_cols].to_numpy(dtype=np.float64).T
        n_genes, n_cts = S.shape

        M_recon = S[:, : len(known_cols)] @ F0
        M_recon_scaled, scale_factor = _scale_recon_to_obs(M_recon, M_obs)

        Y_obs = np.log2(np.maximum(M_obs, 0.0) + 1.0)
        Y_rec = np.log2(np.maximum(M_recon_scaled, 0.0) + 1.0)

        ref_mean = np.mean(Y_obs, axis=1)
        ref_var = np.var(Y_obs, axis=1, ddof=1)
        rec_var = np.var(Y_rec, axis=1, ddof=1)
        active = (ref_var > 1e-8) & (rec_var > 1e-8)

        rng = np.random.default_rng(self.random_state)
        W_art = rng.dirichlet(np.ones(n_cts), size=self.n_artificial_mixtures)
        M_art_scaled = (S @ W_art.T) * scale_factor
        Y_art = np.log2(np.maximum(M_art_scaled, 0.0) + 1.0)
        Y_art_adj = Y_art.copy()

        if int(np.sum(active)) >= 5:
            grand_mean = ref_mean[active]
            sd_pooled = np.sqrt(np.maximum(ref_var[active], 1e-6))
            s_rec = (Y_rec[active] - grand_mean[:, None]) / sd_pooled[:, None]

            g_hat = np.mean(s_rec, axis=1)
            d_hat = np.maximum(np.var(s_rec, axis=1, ddof=1), 1e-6)
            g_bar = float(np.mean(g_hat))
            t2 = float(max(np.var(g_hat, ddof=1), 1e-6))
            m_d = float(np.mean(d_hat))
            s2_d = float(max(np.var(d_hat, ddof=1), 1e-6))
            a_prior = (2.0 * s2_d + m_d ** 2) / s2_d
            b_prior = (m_d * s2_d + m_d ** 3) / s2_d

            g_star, d_star = _it_sol(s_rec, g_hat, d_hat, g_bar, t2, a_prior, b_prior)
            d_star = np.maximum(d_star, self.min_scale_floor)

            s_art = (Y_art[active] - grand_mean[:, None]) / sd_pooled[:, None]
            s_art_adj = (s_art - g_star[:, None]) / np.sqrt(d_star[:, None])
            Y_art_adj[active] = s_art_adj * sd_pooled[:, None] + grand_mean[:, None]

        max_log = max(float(np.max(Y_obs)) + 3.0, 25.0)
        M_art_adj = np.maximum(2.0 ** np.clip(Y_art_adj, 0.0, max_log) - 1.0, 0.0)

        S_adj = np.empty((n_genes, n_cts), dtype=np.float64)
        for g_i in range(n_genes):
            S_adj[g_i], _ = nnls(W_art, M_art_adj[g_i])

        zero_rows = np.std(S_adj, axis=1) < 1e-10
        S_adj[zero_rows] = S[zero_rows] * scale_factor

        sig_adj = pd.DataFrame(S_adj, index=common, columns=sig_sub.columns)
        sig_adj.attrs = dict(signature.attrs)
        res = _call_deconvolver(self.deconvolver, blk_sub, sig_adj, n_permutations=0, **inner_kwargs)
        _merge_batch_stats(res, init_res)
        res.method = f"{init_res.method}+S-mode"
        return res


def calibrate_reference(
    bulk_train: pd.DataFrame,
    true_props: pd.DataFrame,
    signature: pd.DataFrame,
    alpha: float = 0.5,
    mode: str = "hybrid",
    platform: str = "auto",
    cell_size_factors: Optional[Any] = "leukocyte_default",
    min_overlap_genes: int = 20,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Harp-style supervised cross-platform reference calibration using a small paired training set.

    Adapts a prior signature matrix `S_0` to a target platform (e.g., BeadChip/Affymetrix microarray
    or novel RNA-seq library chemistry) given paired `(bulk_train, true_props)` samples:
      1. Multiplicative per-gene platform factor `d_g` (shrunk toward 1.0 with empirical Bayes weight)
         aligning probe/gene sensitivity between `S_0 @ F_mrna^T` and observed `bulk_train`.
      2. Regularized non-negative ridge update `min_{S >= 0} ||Y - S F^T||_F^2 + alpha * ||S - d * S_0||_F^2`
         (when `mode='hybrid'` or `'ridge'`), shrinking gracefully toward `d * S_0` when `n_train` is small.

    Args:
        bulk_train: Training bulk expression matrix (genes x samples).
        true_props: Ground-truth cell-count proportions (samples x cell_types) for training samples.
        signature: Prior reference signature matrix (genes x cell_types).
        alpha: Regularization weight toward prior (higher = stronger shrinkage toward `signature`).
        mode: 'multiplicative', 'ridge', or 'hybrid' (default: multiplicative probe scaling + ridge).
        platform: 'auto', 'rnaseq', or 'microarray'.
        cell_size_factors: Cell-size factors used to convert cell-count `true_props` into mRNA space
            before fitting linear bulk expression (set to None if `true_props` are already mRNA fractions).
        min_overlap_genes: Minimum gene overlap required.

    Returns:
        (calibrated_signature, diagnostics_dict).
    """
    from .deconv import preprocess_for_platform, resolve_cell_size_factors

    if mode not in ("multiplicative", "ridge", "hybrid"):
        raise ValueError(f"Unknown mode '{mode}'. Choose 'multiplicative', 'ridge', or 'hybrid'.")

    common_s = [s for s in bulk_train.columns if s in true_props.index]
    if len(common_s) < 3:
        raise ValueError(f"calibrate_reference requires at least 3 paired training samples; found {len(common_s)}.")

    blk_proc, eff_plat, plat_info = preprocess_for_platform(bulk_train[common_s], signature, platform=platform)
    blk_sub, sig_sub, common, overlap_frac = _validate_and_align(
        blk_proc, signature, min_overlap_genes=min_overlap_genes
    )

    shared_cts = [c for c in sig_sub.columns if c in true_props.columns]
    if len(shared_cts) < 2:
        raise ValueError(
            f"Need >=2 overlapping cell types between signature ({list(sig_sub.columns)}) "
            f"and true_props ({list(true_props.columns)})."
        )

    # Convert ground-truth cell fractions -> expected mRNA fractions (m_k proportional to f_k * s_k)
    F_cell = true_props.loc[common_s, shared_cts].apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0).to_numpy(dtype=np.float64)
    fmap = resolve_cell_size_factors(cell_size_factors)
    if fmap is not None:
        s_vec = np.array([float(fmap.get(c, 1.0)) for c in shared_cts], dtype=np.float64)
        F_mrna = F_cell * s_vec[None, :]
    else:
        F_mrna = F_cell.copy()
    F_mrna = F_mrna / np.maximum(F_mrna.sum(axis=1, keepdims=True), 1e-12)

    S0 = sig_sub.loc[common, shared_cts].to_numpy(dtype=np.float64)
    Y = blk_sub.loc[common, common_s].to_numpy(dtype=np.float64)
    n_genes, n_train = Y.shape
    k_cts = len(shared_cts)

    # Match global scale of Y to S0 @ F_mrna^T
    Y_pred0 = S0 @ F_mrna.T
    med_obs = max(float(np.nanmedian(np.sum(Y, axis=0))), 1.0)
    med_pred = max(float(np.nanmedian(np.sum(Y_pred0, axis=0))), 1.0)
    Y_scaled = Y * (med_pred / med_obs)

    # Step 1: Empirical-Bayes shrunk per-gene multiplicative probe/platform factor d_g
    # d_g = (sum_i y_{g,i} * yhat_{g,i} + prior_w) / (sum_i yhat_{g,i}^2 + prior_w)
    yhat_sq = np.sum(Y_pred0 ** 2, axis=1)
    y_yhat = np.sum(Y_scaled * Y_pred0, axis=1)
    prior_w = float(np.median(yhat_sq[yhat_sq > 0])) * 0.15 if np.any(yhat_sq > 0) else 1.0
    d_g = (y_yhat + prior_w) / np.maximum(yhat_sq + prior_w, 1e-12)
    d_g = np.clip(d_g, 0.05, 20.0)
    S_mult = S0 * d_g[:, None]

    if mode == "multiplicative":
        S_cal = S_mult
    else:
        S_prior = S_mult if mode == "hybrid" else S0
        # Adaptive ridge penalty scaled to F_mrna^T F_mrna
        FtF_trace = float(np.trace(F_mrna.T @ F_mrna)) / max(k_cts, 1)
        lam = max(float(alpha), 1e-4) * max(FtF_trace, 1e-4)
        sqrt_lam = np.sqrt(lam)
        A_aug = np.vstack([F_mrna, sqrt_lam * np.eye(k_cts, dtype=np.float64)])
        S_cal = np.empty_like(S_prior)
        for gi in range(n_genes):
            b_aug = np.concatenate([Y_scaled[gi], sqrt_lam * S_prior[gi]])
            S_cal[gi], _ = nnls(A_aug, b_aug)

    # Assemble full calibrated DataFrame (preserve any uncalibrated signature columns if present)
    cal_df = sig_sub.loc[common].copy()
    cal_df[shared_cts] = S_cal
    cal_df.attrs = dict(signature.attrs)
    cal_df.attrs["calibrated"] = True
    cal_df.attrs["calibration_mode"] = mode

    # Compute training fit improvement diagnostic
    y_hat_after = S_cal @ F_mrna.T
    r_before = float(np.corrcoef(np.log2(1.0 + Y_scaled.ravel()), np.log2(1.0 + Y_pred0.ravel()))[0, 1])
    r_after = float(np.corrcoef(np.log2(1.0 + Y_scaled.ravel()), np.log2(1.0 + y_hat_after.ravel()))[0, 1])

    diag = {
        "n_train_samples": n_train,
        "n_genes": n_genes,
        "overlap_fraction": overlap_frac,
        "calibrated_cell_types": shared_cts,
        "effective_platform": eff_plat,
        "platform_info": plat_info,
        "mode": mode,
        "alpha": float(alpha),
        "median_gene_factor": float(np.median(d_g)),
        "iqr_gene_factor": float(np.quantile(d_g, 0.75) - np.quantile(d_g, 0.25)),
        "train_log1p_r_before": r_before,
        "train_log1p_r_after": r_after,
    }
    return cal_df, diag

