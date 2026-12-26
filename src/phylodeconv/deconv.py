"""Core CIBERSORTx-style linear nu-SVR, NNLS, DWLS, and MuSiC deconvolution engines."""

from __future__ import annotations

import hashlib
import warnings
from contextlib import nullcontext
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.optimize import minimize, nnls
from sklearn.svm import NuSVR

try:
    from threadpoolctl import threadpool_limits as _threadpool_limits
except ImportError:  # pragma: no cover - optional runtime safeguard
    _threadpool_limits = None


# Mechanistic leukocyte relative mRNA content per cell (resting peripheral blood)
# Granulocytes carry ~0.30x lymphocyte mRNA; monocytes/DCs carry ~1.50x lymphocyte mRNA.
DEFAULT_LEUKOCYTE_CELL_SIZE_FACTORS: Dict[str, float] = {
    "Granulocyte": 0.30,
    "Neutrophil": 0.30,
    "Basophil": 0.30,
    "Monocyte": 1.50,
    "Monocyte_classical": 1.50,
    "Monocyte_nonclassical": 1.50,
    "DC": 1.50,
    "mDC": 1.50,
    "pDC": 1.50,
    "B_cell": 1.00,
    "B_naive": 1.00,
    "B_memory": 1.00,
    "Plasma": 1.00,
    "Plasmablast": 1.00,
    "CD4_T": 1.00,
    "CD4_T_naive": 1.00,
    "CD4_T_Th1_Th17": 1.00,
    "CD4_T_Th2_Tfh": 1.00,
    "CD4_T_Treg": 1.00,
    "CD8_T": 1.00,
    "CD8_T_naive": 1.00,
    "CD8_T_memory": 1.00,
    "MAIT": 1.00,
    "gd_T": 1.00,
    "NK": 1.00,
    "Thrombocyte": 0.20,
}

# Conserved granulocyte-exclusive ortholog markers for missing-granulocyte warning
_CONSERVED_GRAN_WARN_MARKERS: Tuple[str, ...] = (
    "CCR1", "CD24", "CRISPLD2", "CSF1", "CSF3R", "CXCR2", "DHRS9", "DMXL2",
    "IL1RN", "LRG1", "MGAM", "S100A8", "S100A9", "SAG", "SLC7A11",
)
_GRAN_WARN_GATE_LO: float = 3.454
_GRAN_WARN_GATE_HI: float = 6.080


@dataclass
class DeconvResult:
    fractions: pd.DataFrame
    absolute_scores: pd.DataFrame
    stats: pd.DataFrame
    overlap_genes: List[str]
    overlap_fraction: float
    method: str
    raw_mrna_fractions: Optional[pd.DataFrame] = None
    major_fractions: Optional[pd.DataFrame] = None
    fine_fractions: Optional[pd.DataFrame] = None
    diagnostics: Dict[str, Any] = field(default_factory=dict)


def _single_thread_ctx():
    """Avoid OpenBLAS/OMP thread-sync thrashing on small signature matrices."""
    if _threadpool_limits is None:
        return nullcontext()
    return _threadpool_limits(limits=1)


def _zscore_1d(x: np.ndarray) -> np.ndarray:
    arr = np.asarray(x, dtype=np.float64)
    std = np.std(arr, ddof=1) if arr.size >= 2 else 0.0
    if not np.isfinite(std) or std <= 1e-12:
        return np.zeros_like(arr, dtype=np.float64)
    return (arr - np.mean(arr)) / std


def _zscore_matrix(X: np.ndarray) -> np.ndarray:
    """Standardize signature matrix globally (CIBERSORT convention)."""
    arr = np.asarray(X, dtype=np.float64)
    std = np.std(arr, ddof=1) if arr.size >= 2 else 0.0
    if not np.isfinite(std) or std <= 1e-12:
        return np.zeros_like(arr, dtype=np.float64)
    return (arr - np.mean(arr)) / std


def resolve_cell_size_factors(
    cell_size_factors: Optional[Union[str, Dict[str, float]]],
) -> Optional[Dict[str, float]]:
    """Resolve cell_size_factors specification into a dict or None."""
    if cell_size_factors is None:
        return None
    if isinstance(cell_size_factors, str):
        key = cell_size_factors.strip().lower()
        if key in ("none", "off", "mrna", "raw"):
            return None
        if key in ("leukocyte_default", "default", "leukocyte"):
            return dict(DEFAULT_LEUKOCYTE_CELL_SIZE_FACTORS)
        raise ValueError(
            f"Unknown cell_size_factors preset '{cell_size_factors}'. "
            "Use 'leukocyte_default', None, or a dict mapping cell_type -> relative mRNA/cell."
        )
    if isinstance(cell_size_factors, dict):
        out: Dict[str, float] = {}
        for k, v in cell_size_factors.items():
            fv = float(v)
            if not np.isfinite(fv) or fv <= 0.0:
                raise ValueError(f"cell_size_factors['{k}'] must be finite and > 0; got {v}.")
            out[str(k)] = fv
        return out
    raise TypeError("cell_size_factors must be 'leukocyte_default', None, or a Dict[str, float].")


def apply_cell_size_scaling(
    proportions: pd.DataFrame,
    factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
) -> pd.DataFrame:
    """Convert mRNA fractions (m_k) into cell-count fractions f_k = (m_k / s_k) / sum_j (m_j / s_j).

    If an 'unknown' column is present, its estimated fraction u is preserved while known columns
    are rescaled to sum to (1 - u).
    """
    fmap = resolve_cell_size_factors(factors)
    if fmap is None:
        return proportions.copy()

    df = proportions.copy()
    has_unk = "unknown" in df.columns
    known_cols = [c for c in df.columns if c != "unknown"]
    if not known_cols:
        return df

    s_vec = np.array([float(fmap.get(c, 1.0)) for c in known_cols], dtype=np.float64)
    if np.allclose(s_vec, 1.0):
        return df

    M = df[known_cols].to_numpy(dtype=np.float64)
    scaled = M / s_vec[None, :]
    row_sums = np.nansum(scaled, axis=1, keepdims=True)
    if has_unk:
        unk = df["unknown"].to_numpy(dtype=np.float64)[:, None]
        target = np.clip(1.0 - unk, 0.0, 1.0)
        normed = np.where(row_sums > 1e-12, (scaled / np.maximum(row_sums, 1e-12)) * target, M)
        out = df.copy()
        out[known_cols] = normed
        return out

    normed = np.where(row_sums > 1e-12, scaled / np.maximum(row_sums, 1e-12), M)
    return pd.DataFrame(normed, index=df.index, columns=df.columns)


def apply_signature_spike_cap(
    signature: pd.DataFrame,
    q: Optional[float],
    target_col_sum: float = 1e6,
) -> pd.DataFrame:
    """Cap extreme per-column expression spikes at positive quantile `q` and rescale to target_col_sum."""
    if q is None:
        return signature
    qf = float(q)
    if not (0.5 < qf < 1.0):
        raise ValueError(f"signature_spike_cap_q must be in (0.5, 1.0) or None; got {q}.")
    out = signature.copy().astype(np.float64)
    for col in out.columns:
        vals = np.maximum(out[col].to_numpy(dtype=np.float64), 0.0)
        pos = vals[vals > 0.0]
        if pos.size >= 5:
            cap = float(np.quantile(pos, qf))
            vals = np.minimum(vals, cap)
        s = float(np.sum(vals))
        if s > 1e-12:
            vals = vals * (float(target_col_sum) / s)
        out[col] = vals
    out.attrs = dict(signature.attrs)
    return out


def detect_platform(
    bulk: pd.DataFrame,
    signature: Optional[pd.DataFrame] = None,
) -> Dict[str, Any]:
    """Heuristically classify bulk expression platform ('rnaseq', 'microarray_log2', or 'microarray_linear')."""
    vals = bulk.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    fin = vals[np.isfinite(vals)]
    if fin.size == 0:
        return {"detected": "rnaseq", "is_log2": False, "zero_frac": 1.0, "max_val": 0.0}

    min_val = float(np.min(fin))
    max_val = float(np.max(fin))
    zero_frac = float(np.mean(fin <= 1e-9))
    pos = fin[fin > 0.0]
    p10 = float(np.quantile(pos, 0.10)) if pos.size > 0 else 0.0
    p99 = float(np.quantile(pos, 0.99)) if pos.size > 0 else 0.0
    dyn_ratio = p99 / max(p10, 1e-6)
    int_frac = float(np.mean(np.abs(fin - np.round(fin)) < 1e-6))

    sig_max = 1000.0
    if signature is not None:
        svals = signature.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        sfin = svals[np.isfinite(svals)]
        if sfin.size > 0:
            sig_max = float(np.max(sfin))

    # Microarray log2 (e.g., Illumina BeadChip / RMA Affymetrix in [2, 20], almost no exact zeros)
    is_log2_ma = (
        min_val >= -1e-6
        and 3.0 < max_val <= 30.0
        and zero_frac < 0.05
        and sig_max > 200.0
        and bulk.shape[0] >= 500
    )
    if is_log2_ma:
        return {
            "detected": "microarray",
            "subtype": "microarray_log2",
            "is_log2": True,
            "zero_frac": zero_frac,
            "min_val": min_val,
            "max_val": max_val,
            "p99_p10_ratio": dyn_ratio,
        }

    # Linear microarray (positive floor > 1, almost no zeros, compressed dynamic range, non-integer)
    is_lin_ma = (
        min_val > 1.0
        and max_val > 30.0
        and zero_frac < 0.03
        and int_frac < 0.05
        and dyn_ratio < 250.0
        and bulk.shape[0] >= 500
    )
    if is_lin_ma:
        return {
            "detected": "microarray",
            "subtype": "microarray_linear",
            "is_log2": False,
            "zero_frac": zero_frac,
            "min_val": min_val,
            "max_val": max_val,
            "p99_p10_ratio": dyn_ratio,
        }

    return {
        "detected": "rnaseq",
        "subtype": "rnaseq",
        "is_log2": False,
        "zero_frac": zero_frac,
        "min_val": min_val,
        "max_val": max_val,
        "p99_p10_ratio": dyn_ratio,
    }


def preprocess_for_platform(
    bulk: pd.DataFrame,
    signature: pd.DataFrame,
    platform: str = "auto",
) -> Tuple[pd.DataFrame, str, Dict[str, Any]]:
    """Detect and preprocess microarray inputs (auto-linearize log2 + gentle floor subtraction)."""
    if platform not in ("auto", "rnaseq", "microarray"):
        raise ValueError(f"Unknown platform '{platform}'. Choose 'auto', 'rnaseq', or 'microarray'.")

    info = detect_platform(bulk, signature=signature)
    eff_platform = info["detected"] if platform == "auto" else platform
    info["requested"] = platform
    info["effective"] = eff_platform
    info["linearized_log2"] = False
    info["background_subtracted"] = False

    if eff_platform != "microarray":
        return bulk, "rnaseq", info

    blk = bulk.apply(pd.to_numeric, errors="coerce").astype(np.float64)
    vals = blk.to_numpy(dtype=np.float64)
    fin = vals[np.isfinite(vals)]
    if fin.size == 0:
        return blk, "microarray", info

    # Auto-linearize if log2-scaled
    if float(np.max(fin)) <= 30.0 and float(np.min(fin)) >= -1e-6:
        blk = np.maximum(np.power(2.0, blk.clip(lower=0.0, upper=30.0)) - 1.0, 0.0)
        info["linearized_log2"] = True

    # Gentle additive floor subtraction (removes BeadChip/Affy baseline fluorescence)
    arr = blk.to_numpy(dtype=np.float64)
    out = arr.copy()
    for j in range(arr.shape[1]):
        col = arr[:, j]
        fcol = col[np.isfinite(col)]
        if fcol.size >= 20:
            p1 = float(np.quantile(fcol, 0.01))
            if p1 > 1.0:
                out[:, j] = np.maximum(col - 0.85 * p1, 0.0)
                info["background_subtracted"] = True
    blk_out = pd.DataFrame(out, index=blk.index, columns=blk.columns)
    return blk_out, "microarray", info


def _dedupe_df(df: pd.DataFrame, agg: str, label: str) -> pd.DataFrame:
    if not df.index.has_duplicates:
        return df
    n_dup = int(df.index.duplicated().sum())
    warnings.warn(
        f"Detected {n_dup} duplicate gene row(s) in {label}; aggregating via '{agg}'.",
        RuntimeWarning,
    )
    if agg == "sum":
        return df.groupby(level=0, sort=False).sum()
    return df.groupby(level=0, sort=False).mean()


def _validate_and_align(
    bulk: pd.DataFrame,
    signature: pd.DataFrame,
    min_overlap_genes: int = 20,
    allow_negative: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame, List[str], float]:
    """Validate bulk/signature matrices, deduplicate genes, and align common features."""
    if not isinstance(bulk, pd.DataFrame) or not isinstance(signature, pd.DataFrame):
        raise TypeError("bulk and signature must be pandas DataFrames (genes x samples / cell_types).")
    if bulk.shape[1] == 0 or signature.shape[1] == 0:
        raise ValueError("bulk and signature must each have at least one column.")

    sig = signature.apply(pd.to_numeric, errors="coerce").astype(np.float64)
    blk = bulk.apply(pd.to_numeric, errors="coerce").astype(np.float64)
    sig.index = sig.index.astype(str)
    blk.index = blk.index.astype(str)

    # Deduplicate BEFORE intersection so loc[common] never changes row count
    sig = _dedupe_df(sig, agg="mean", label="signature")
    blk = _dedupe_df(blk, agg="sum", label="bulk")

    # Drop signature rows containing non-finite entries
    sig_finite_mask = np.all(np.isfinite(sig.to_numpy(dtype=np.float64)), axis=1)
    if not np.all(sig_finite_mask):
        n_bad = int(np.sum(~sig_finite_mask))
        warnings.warn(
            f"Dropping {n_bad} signature gene(s) containing NaN or Inf values.",
            RuntimeWarning,
        )
        sig = sig.loc[sig_finite_mask]

    common = sig.index.intersection(blk.index)
    if len(common) < min_overlap_genes:
        sig_u = sig.copy()
        blk_u = blk.copy()
        sig_u.index = sig_u.index.str.upper()
        blk_u.index = blk_u.index.str.upper()
        sig_u = _dedupe_df(sig_u, agg="mean", label="signature (uppercased)")
        blk_u = _dedupe_df(blk_u, agg="sum", label="bulk (uppercased)")
        common_u = sig_u.index.intersection(blk_u.index)
        if len(common_u) > len(common):
            sig, blk, common = sig_u, blk_u, common_u

    if len(common) < min_overlap_genes:
        raise ValueError(
            f"Insufficient gene overlap between bulk ({len(blk)}) and signature ({len(sig)}): "
            f"{len(common)} < {min_overlap_genes}."
        )

    overlap_list = list(common)
    overlap_frac = len(overlap_list) / max(len(sig), 1)
    if overlap_frac < 0.50:
        warnings.warn(
            f"Only {len(overlap_list)}/{len(sig)} ({overlap_frac:.1%}) signature genes found in bulk matrix.",
            RuntimeWarning,
        )

    sig_vals = sig.loc[overlap_list].to_numpy(dtype=np.float64)
    blk_vals = blk.loc[overlap_list].to_numpy(dtype=np.float64)

    if not allow_negative:
        sig_min = float(np.min(sig_vals))
        if sig_min < -1e-6:
            raise ValueError(f"Signature contains negative values (min={sig_min:.4g}); linear scale required.")
        if sig_min < 0.0:
            sig = sig.clip(lower=0.0)
            sig_vals = sig.loc[overlap_list].to_numpy(dtype=np.float64)

        finite_blk = blk_vals[np.isfinite(blk_vals)]
        if finite_blk.size > 0:
            blk_min = float(np.min(finite_blk))
            if blk_min < -1e-6:
                raise ValueError(
                    f"Bulk matrix contains negative values (min={blk_min:.4g}); "
                    "deconvolution requires non-negative linear-scale expression."
                )
            if blk_min < 0.0:
                warnings.warn(
                    f"Clipping tiny negative bulk values (min={blk_min:.4g}) to 0.0.",
                    RuntimeWarning,
                )
                blk = blk.clip(lower=0.0)
                blk_vals = blk.loc[overlap_list].to_numpy(dtype=np.float64)

    # Warn if bulk looks log-transformed while signature is on linear CPM scale
    finite_blk = blk_vals[np.isfinite(blk_vals)]
    if finite_blk.size > 0:
        blk_max = float(np.max(finite_blk))
        sig_max = float(np.max(sig_vals))
        if 0.0 < blk_max < 30.0 and sig_max > 500.0:
            warnings.warn(
                f"Bulk expression appears to be log-transformed (max={blk_max:.2f} vs signature max={sig_max:.1f}). "
                "phylodeconv requires linear-scale expression (counts/CPM/TPM) or platform='microarray'.",
                RuntimeWarning,
            )

    return blk, sig, overlap_list, overlap_frac


def _compute_abs_scale(y_raw: np.ndarray, all_sample: np.ndarray) -> Tuple[float, bool]:
    """Compute CIBERSORTx-style absolute scaling factor with sparse-bulk safeguard."""
    finite_all = all_sample[np.isfinite(all_sample)]
    pos_all = finite_all[finite_all > 0.0]
    med_all = float(np.median(pos_all)) if pos_all.size > 0 else 1.0
    if med_all <= 1e-12:
        return 1.0, True

    med_sig = float(np.median(y_raw))
    if med_sig > 0.0:
        return med_sig / med_all, False

    pos_sig = y_raw[y_raw > 0.0]
    if pos_sig.size > 0:
        pos_frac = pos_sig.size / max(y_raw.size, 1)
        warnings.warn(
            f"More than 50% of overlapping signature genes are zero (detected={pos_sig.size}/{y_raw.size}); "
            "using detection-adjusted positive median for abs_scale.",
            RuntimeWarning,
        )
        return (float(np.median(pos_sig)) * pos_frac) / med_all, True

    return 0.0, True


_FIT_THRESH_CACHE: Dict[Tuple[str, int, int], Dict[str, object]] = {}
_GENERIC_WARNED: bool = False
_DEFAULT_GENERIC_FIT_R_MIN = 0.30
_DEFAULT_GENERIC_COVERAGE_MIN = 0.50


def _load_fit_thresholds_cached() -> Dict[str, object]:
    import json
    from importlib import resources
    from pathlib import Path

    try:
        path = Path(
            str(
                resources.files("phylodeconv")
                .joinpath("_data")
                .joinpath("signatures")
                .joinpath("fit_thresholds.json")
            )
        )
    except Exception:
        path = Path(__file__).resolve().parent / "_data" / "signatures" / "fit_thresholds.json"
    if not path.exists():
        return {}
    st = path.stat()
    key = (str(path.resolve()), st.st_mtime_ns, st.st_size)
    if key not in _FIT_THRESH_CACHE:
        with path.open("r", encoding="utf-8") as f:
            _FIT_THRESH_CACHE[key] = json.load(f)
    return _FIT_THRESH_CACHE[key]


def _resolve_fit_thresholds(
    solver_key: str,
    signature_attrs: Dict[object, object],
    fit_thresholds: Optional[Dict[str, float]] = None,
) -> Tuple[float, float, bool]:
    """Return (fit_r_min, coverage_min, used_generic_fallback)."""
    global _GENERIC_WARNED
    if fit_thresholds is not None:
        return (
            float(fit_thresholds.get("fit_r_min", _DEFAULT_GENERIC_FIT_R_MIN)),
            float(fit_thresholds.get("coverage_min", _DEFAULT_GENERIC_COVERAGE_MIN)),
            False,
        )
    table = _load_fit_thresholds_cached()
    sp = signature_attrs.get("species")
    gs = signature_attrs.get("gene_space")
    if isinstance(sp, str) and isinstance(gs, str):
        sp_map = table.get("thresholds", table)
        if isinstance(sp_map, dict):
            sp_entry = sp_map.get(sp)
            if isinstance(sp_entry, dict):
                gs_entry = sp_entry.get(gs)
                if isinstance(gs_entry, dict):
                    sol_entry = gs_entry.get(solver_key)
                    if isinstance(sol_entry, dict):
                        return (
                            float(sol_entry["fit_r_min"]),
                            float(sol_entry["coverage_min"]),
                            False,
                        )
    generic_map = table.get("generic", {}) if isinstance(table, dict) else {}
    gen_entry = generic_map.get(solver_key, {}) if isinstance(generic_map, dict) else {}
    fit_r_min = float(gen_entry.get("fit_r_min", _DEFAULT_GENERIC_FIT_R_MIN)) if isinstance(gen_entry, dict) else _DEFAULT_GENERIC_FIT_R_MIN
    cov_min = float(gen_entry.get("coverage_min", _DEFAULT_GENERIC_COVERAGE_MIN)) if isinstance(gen_entry, dict) else _DEFAULT_GENERIC_COVERAGE_MIN
    if not _GENERIC_WARNED:
        warnings.warn(
            f"No species-calibrated fit thresholds found for signature (species={sp!r}, gene_space={gs!r}, "
            f"solver={solver_key!r}); using generic fallback (fit_r_min={fit_r_min:.3f}, coverage_min={cov_min:.2f}).",
            RuntimeWarning,
        )
        _GENERIC_WARNED = True
    return fit_r_min, cov_min, True


def _compute_coverage_expr_frac(y_raw: np.ndarray, all_sample: np.ndarray) -> float:
    """Share of sample's raw post-dedup positive expression in overlapping finite signature genes."""
    fin_all = all_sample[np.isfinite(all_sample)]
    denom = float(np.sum(np.maximum(fin_all, 0.0)))
    if denom <= 1e-12:
        return np.nan
    fin_y = y_raw[np.isfinite(y_raw)]
    num = float(np.sum(np.maximum(fin_y, 0.0)))
    return float(min(max(num / denom, 0.0), 1.0))


def _evaluate_fit_flag(
    fit_r: float,
    coverage_gene_frac: float,
    fit_r_min: float,
    coverage_min: float,
) -> Tuple[bool, str]:
    if not np.isfinite(fit_r) or not np.isfinite(coverage_gene_frac):
        return False, "nan"
    if coverage_gene_frac < coverage_min:
        return False, "low_coverage"
    if fit_r < fit_r_min:
        return False, "low_fit"
    return True, "ok"


def _warn_fit_flags(stats_df: pd.DataFrame, solver_label: str) -> None:
    if "fit_ok" not in stats_df.columns or len(stats_df) == 0:
        return
    n_tot = len(stats_df)
    bad = stats_df[~stats_df["fit_ok"].astype(bool)]
    if len(bad) == 0:
        return
    counts = bad["fit_flag"].value_counts().to_dict()
    detail = ", ".join(f"{k}={int(v)}" for k, v in sorted(counts.items()))
    warnings.warn(
        f"{solver_label}: {len(bad)}/{n_tot} sample(s) flagged fit_ok=False ({detail}).",
        RuntimeWarning,
    )


def _warn_missing_granulocytes(bulk: pd.DataFrame, sig_columns: Sequence[str]) -> None:
    """Emit a warning when bulk expresses strong granulocyte markers but signature lacks Granulocyte."""
    if any(c in ("Granulocyte", "Neutrophil") for c in sig_columns):
        return
    idx_upper = {str(g).upper(): i for i, g in enumerate(bulk.index)}
    present_idx = [idx_upper[m] for m in _CONSERVED_GRAN_WARN_MARKERS if m in idx_upper]
    if len(present_idx) < 4:
        return
    arr = bulk.apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0).to_numpy(dtype=np.float64)
    col_sums = np.sum(arr, axis=0)
    # Only evaluate on full-transcriptome-like matrices (>500 genes)
    if arr.shape[0] < 500:
        return
    cpm_sub = arr[present_idx, :] * (1e6 / np.maximum(col_sums[None, :], 1e-12))
    med_log2 = np.median(np.log2(1.0 + cpm_sub), axis=0)
    gate = np.clip((med_log2 - _GRAN_WARN_GATE_LO) / (_GRAN_WARN_GATE_HI - _GRAN_WARN_GATE_LO), 0.0, 1.0)
    if float(np.median(gate)) > 0.25:
        warnings.warn(
            f"Bulk exhibits strong granulocyte marker expression (median gate={float(np.median(gate)):.2f} > 0.25), "
            "but 'Granulocyte' is absent from the active signature. Consider PhyloDeconvolver or a whole-blood signature.",
            UserWarning,
        )


def _nan_result_row(
    cell_types: List[str],
    s_name: str,
    n_overlap: int,
    coverage_gene_frac: float = np.nan,
    coverage_expr_frac: float = np.nan,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, object]]:
    nan_vec = np.full(len(cell_types), np.nan, dtype=np.float64)
    stat: Dict[str, object] = {
        "sample": s_name,
        "pearson_r": np.nan,
        "rmse_z": np.nan,
        "rmse_corr": np.nan,
        "best_nu": np.nan,
        "p_value": np.nan,
        "abs_scale": np.nan,
        "abs_scale_fallback": True,
        "converged": False,
        "n_overlap_genes": n_overlap,
        "coverage_gene_frac": coverage_gene_frac,
        "coverage_expr_frac": coverage_expr_frac,
        "fit_r": np.nan,
        "linear_fit_r": np.nan,
        "fit_ok": False,
        "fit_flag": "nan",
    }
    return nan_vec, nan_vec, stat


def _safe_pearson(a: np.ndarray, b: np.ndarray) -> float:
    if a.size < 2 or np.std(a) <= 1e-12 or np.std(b) <= 1e-12:
        return 0.0
    val = float(np.corrcoef(a, b)[0, 1])
    return val if np.isfinite(val) else 0.0


def compute_log1p_fit_r(y: np.ndarray, y_hat: np.ndarray) -> float:
    """Compute log2(1 + x) Pearson correlation used by v0.7.0+/v0.8.0 fit-quality guards."""
    ly = np.log2(1.0 + np.maximum(np.asarray(y, dtype=np.float64), 0.0))
    lh = np.log2(1.0 + np.maximum(np.asarray(y_hat, dtype=np.float64), 0.0))
    return _safe_pearson(ly, lh)


# ============================================================================
# Calibrated Asymmetric-Robust WLS Unknown / Tumor-Purity Estimator (Issue 2A)
# ============================================================================
_UNKNOWN_OFFSET_CACHE: Dict[str, float] = {}


def _asymmetric_robust_wls_core(
    X: np.ndarray,
    y: np.ndarray,
    base_sw: Optional[np.ndarray] = None,
    mad_k: float = 3.0,
    n_irls: int = 5,
) -> Tuple[np.ndarray, np.ndarray]:
    """Iteratively downweight large positive residuals r_g = y_g - (X w)_g > mad_k * MAD."""
    n_g = X.shape[0]
    sw0 = np.ones(n_g, dtype=np.float64) if base_sw is None else np.asarray(base_sw, dtype=np.float64)
    w, _ = nnls(X * sw0[:, None], y * sw0)

    for _ in range(n_irls):
        resid = y - (X @ w)
        med_r = float(np.median(resid))
        mad = 1.4826 * float(np.median(np.abs(resid - med_r)))
        scale_floor = max(mad, 1e-3 * max(float(np.median(np.abs(y))), 1.0), 1e-6)
        thresh = float(mad_k) * scale_floor
        # Asymmetric: only downweight POSITIVE residuals (unmodeled cells add mRNA, never subtract)
        pos_excess = np.maximum(resid - max(med_r, 0.0), 0.0)
        rw = np.where(pos_excess > thresh, 1.0 / (1.0 + (pos_excess / thresh) ** 2), 1.0)
        sw = sw0 * np.sqrt(rw)
        w_new, _ = nnls(X * sw[:, None], y * sw)
        if float(np.sum(np.abs(w_new - w))) <= 1e-6 * max(float(np.sum(w)), 1.0):
            w = w_new
            break
        w = w_new
    return w, rw


def _estimate_pure_signature_unknown_offset(
    X: np.ndarray,
    mad_k: float = 3.0,
    noise_sigma: float = 0.25,
) -> float:
    """Zero-leakage baseline offset calibration strictly from synthetic noisy mixtures of X."""
    h = hashlib.sha1(np.ascontiguousarray(X, dtype=np.float64).tobytes()).hexdigest()
    key = f"{h}_{mad_k:.2f}_{noise_sigma:.2f}"
    if key in _UNKNOWN_OFFSET_CACHE:
        return _UNKNOWN_OFFSET_CACHE[key]

    rng = np.random.default_rng(202508)
    n_g, k_c = X.shape
    raw_unks = []
    # 24 synthetic noisy pure mixtures (pure immune, 0% unknown) with realistic log-normal dispersion
    for _ in range(24):
        f = rng.dirichlet(np.ones(k_c))
        # Mean-preserving lognormal multiplicative noise: E[exp(Z - sigma^2/2)] = 1
        noise = np.exp(rng.normal(-0.5 * noise_sigma ** 2, noise_sigma, size=n_g))
        y_syn = (X @ f) * noise
        w_est, _ = _asymmetric_robust_wls_core(X, y_syn, mad_k=mad_k, n_irls=5)
        raw_unks.append(max(0.0, 1.0 - float(np.sum(w_est))))
    offset = float(np.clip(np.median(raw_unks), 0.0, 0.35))
    _UNKNOWN_OFFSET_CACHE[key] = offset
    return offset


def _solve_unknown_asymmetric_robust(
    X: np.ndarray,
    y_raw: np.ndarray,
    all_sample: np.ndarray,
    common_genes: Sequence[str],
    base_sw: Optional[np.ndarray] = None,
    mad_k: float = 3.0,
    tme_mode: bool = False,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Calibrated asymmetric-robust WLS mass-conservation solver for known + unknown fractions.

    Returns (fractions_with_unknown, raw_weights_with_unknown, unknown_frac).
    """
    n_g, k_c = X.shape
    fin_all = all_sample[np.isfinite(all_sample)]
    is_full_transcriptome = fin_all.size > max(2 * n_g, 500)

    # Optional TME immune-exclusive gene upweighting
    sw_eff = np.ones(n_g, dtype=np.float64) if base_sw is None else np.asarray(base_sw, dtype=np.float64).copy()
    if tme_mode:
        try:
            from .io import load_tme_markers

            tme_set = {g.upper() for g in load_tme_markers().get("immune_exclusive_markers", [])}
        except Exception:
            tme_set = set()
        if tme_set:
            imm_mask = np.array([str(g).upper() in tme_set for g in common_genes], dtype=bool)
            if int(np.sum(imm_mask)) >= max(k_c + 4, 15):
                # Strongly prioritize immune-exclusive genes while keeping remaining markers downweighted
                sw_eff = np.where(imm_mask, sw_eff * 3.0, sw_eff * 0.25)

    if is_full_transcriptome:
        # Whole-transcriptome bulk: rescale y to exact 1e6 CPM scale matching bundled signatures
        tot_bulk = float(np.sum(np.maximum(fin_all, 0.0)))
        if tot_bulk > 1e-12:
            y_scaled = y_raw * (1e6 / tot_bulk)
        else:
            y_scaled = y_raw.copy()
        w_known, _ = _asymmetric_robust_wls_core(X, y_scaled, base_sw=sw_eff, mad_k=mad_k, n_irls=5)
        known_mass = float(np.sum(w_known))
        raw_unk = float(np.clip(1.0 - known_mass, 0.0, 1.0))
        # Check if clean noiseless synthetic mixture (zero residual -> zero offset needed)
        resid_rel = float(np.linalg.norm(y_scaled - X @ w_known) / max(np.linalg.norm(y_scaled), 1e-12))
        if resid_rel < 1e-4:
            offset = 0.0
        else:
            offset = _estimate_pure_signature_unknown_offset(X, mad_k=mad_k)
        unk = float(np.clip(raw_unk - offset, 0.0, 0.98))
    else:
        # Signature-subset bulk (e.g., synthetic mixtures over signature genes only)
        # Estimate reference scale from initial NNLS fit; exact pure mixtures yield sum(w)=1, unk=0.
        w_init, _ = nnls(X * sw_eff[:, None], y_raw * sw_eff)
        s_init = float(np.sum(w_init))
        f_init = w_init / s_init if s_init > 1e-12 else (np.ones(k_c, dtype=np.float64) / k_c)
        ref_sum = float(np.sum(X @ f_init))
        y_sum = float(np.sum(np.maximum(y_raw, 0.0)))
        scale = ref_sum / max(y_sum, 1e-12) if y_sum > 1e-12 else 1.0
        y_scaled = y_raw * scale
        w_known, _ = _asymmetric_robust_wls_core(X, y_scaled, base_sw=sw_eff, mad_k=mad_k, n_irls=6)
        known_mass = float(np.sum(w_known))
        unk = float(np.clip(1.0 - known_mass, 0.0, 0.98))

    if known_mass > 1e-12:
        f_known = (w_known / known_mass) * (1.0 - unk)
    else:
        f_known = np.full(k_c, (1.0 - unk) / k_c, dtype=np.float64)

    f_all = np.concatenate([f_known, [unk]])
    w_all = np.concatenate([w_known, [unk]])
    return f_all, w_all, unk


# ============================================================================
# 3-Level Top-Down Parent-Constrained Fine Resolution Solver (Issue 2B)
# ============================================================================
def refine_to_fine_resolution(
    bulk: pd.DataFrame,
    major_fractions: pd.DataFrame,
    species: str = "human",
    cell_size_factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
    platform: str = "rnaseq",
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Refine locked Level-2 major fractions into Level-3 fine subsets (human_fine17).

    Guarantees that for every sample and every Level-2 parent P present in `major_fractions`,
    the sum of P's fine children equals `major_fractions[P]` to machine precision (<= 1e-14).
    """
    from .io import load_fine_hierarchy, load_fine_signature

    fine_sig = load_fine_signature(species, gene_space="ortholog")
    hier = load_fine_hierarchy(species)
    parent_to_children: Dict[str, List[str]] = hier["parent_to_children"]
    parent_panels: Dict[str, List[str]] = hier["parent_marker_panels"]
    subsets: List[str] = hier["subsets"]

    blk = bulk.apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    blk.index = blk.index.astype(str)
    if blk.index.has_duplicates:
        blk = blk.groupby(level=0, sort=False).sum()
    # Normalize bulk to 1e6 CPM for clean scale alignment with fine_sig
    col_sums = blk.sum(axis=0)
    blk_cpm = blk.div(col_sums.where(col_sums > 1e-12, 1.0), axis=1) * 1e6

    # Case-insensitive index map on bulk
    blk_u_idx = {g.upper(): g for g in blk_cpm.index}

    # Build average parent profiles from fine_sig for background subtraction
    parent_profiles: Dict[str, pd.Series] = {}
    for par, chs in parent_to_children.items():
        present_chs = [c for c in chs if c in fine_sig.columns]
        if present_chs:
            parent_profiles[par] = fine_sig[present_chs].mean(axis=1)

    samples = list(major_fractions.index)
    # Determine output subset order (preserve unknown if present)
    active_subsets = []
    for par, chs in parent_to_children.items():
        if par in major_fractions.columns:
            active_subsets.extend([c for c in chs if c in subsets])
    if "unknown" in major_fractions.columns:
        active_subsets.append("unknown")

    fine_df = pd.DataFrame(0.0, index=samples, columns=active_subsets)
    if "unknown" in major_fractions.columns:
        fine_df["unknown"] = major_fractions["unknown"].to_numpy(dtype=np.float64)

    fmap = resolve_cell_size_factors(cell_size_factors)
    panel_diag: Dict[str, int] = {}

    for par, chs in parent_to_children.items():
        if par not in major_fractions.columns:
            continue
        valid_chs = [c for c in chs if c in fine_sig.columns]
        p_vec = major_fractions[par].to_numpy(dtype=np.float64)
        if len(valid_chs) == 1:
            fine_df[valid_chs[0]] = p_vec
            panel_diag[par] = 0
            continue

        # Gather parent-specific sibling marker panel overlapping bulk
        panel_genes = parent_panels.get(par, list(fine_sig.index))
        matched_sig_g, matched_blk_g = [], []
        for g in panel_genes:
            if g in fine_sig.index:
                if g in blk_cpm.index:
                    matched_sig_g.append(g)
                    matched_blk_g.append(g)
                elif g.upper() in blk_u_idx:
                    matched_sig_g.append(g)
                    matched_blk_g.append(blk_u_idx[g.upper()])

        panel_diag[par] = len(matched_sig_g)
        if len(matched_sig_g) < max(len(valid_chs) + 2, 6):
            # Fallback to uniform split if markers are missing from bulk
            for ch in valid_chs:
                fine_df[ch] = p_vec / len(valid_chs)
            continue

        X_sub = fine_sig.loc[matched_sig_g, valid_chs].to_numpy(dtype=np.float64)
        # Variance stabilization weight for RNA-seq (unweighted for microarray)
        if platform == "microarray":
            gw = np.ones(len(matched_sig_g), dtype=np.float64)
        else:
            row_m = np.mean(np.maximum(X_sub, 0.0), axis=1)
            gw = np.power(row_m + float(np.median(row_m)) + 1.0, 0.5)
        X_w = X_sub / gw[:, None]

        # Non-parent profiles over matched_sig_g for soft-damped background subtraction
        other_pars = [q for q in major_fractions.columns if q != par and q in parent_profiles]
        if other_pars:
            X_other = np.column_stack([parent_profiles[q].loc[matched_sig_g].to_numpy(dtype=np.float64) for q in other_pars])
        else:
            X_other = None

        s_child = np.array([float(fmap.get(c, 1.0)) if fmap is not None else 1.0 for c in valid_chs], dtype=np.float64)
        child_mat = np.zeros((len(samples), len(valid_chs)), dtype=np.float64)

        for i, s_name in enumerate(samples):
            p_i = float(p_vec[i])
            if not np.isfinite(p_i) or p_i <= 1e-12:
                continue
            y_i = blk_cpm.loc[matched_blk_g, s_name].to_numpy(dtype=np.float64)
            # Soft-damped non-parent background subtraction (keeps >= 15% of observed signal)
            if X_other is not None:
                f_other = major_fractions.loc[s_name, other_pars].to_numpy(dtype=np.float64)
                bg = X_other @ np.maximum(f_other, 0.0)
                y_res = np.maximum(y_i - 0.5 * bg, 0.15 * y_i)
            else:
                y_res = y_i

            y_w = y_res / gw
            if float(np.max(y_w)) <= 1e-12:
                q_c = np.full(len(valid_chs), 1.0 / len(valid_chs), dtype=np.float64)
            else:
                w_c, _ = nnls(X_w, y_w)
                if float(np.sum(w_c)) <= 1e-12:
                    q_c = np.full(len(valid_chs), 1.0 / len(valid_chs), dtype=np.float64)
                else:
                    # Apply within-parent cell-size ratio if configured
                    w_adj = w_c / s_child
                    q_c = w_adj / max(float(np.sum(w_adj)), 1e-12)
            child_mat[i] = p_i * q_c

        for j, ch in enumerate(valid_chs):
            fine_df[ch] = child_mat[:, j]

    return fine_df, {
        "hierarchy_name": hier.get("name", "human_fine17"),
        "n_fine_subsets": len(active_subsets),
        "parent_panel_overlap": panel_diag,
    }


def _solve_primal_linear_nusvr(
    X: np.ndarray,
    y: np.ndarray,
    nu: float = 0.5,
    c_reg: float = 1.0,
    deltas: Tuple[float, ...] = (5e-3, 1e-4, 2e-5),
    gtol: float = 1e-7,
    maxiter: int = 500,
    sample_weight: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, float, float, bool]:
    """Primal solver for linear-kernel nu-SVR (Scholkopf et al. 2000; CIBERSORT)."""
    n_s, k_f = X.shape
    sw = np.asarray(sample_weight, dtype=np.float64) if sample_weight is not None else None
    with _single_thread_ctx():
        if sw is not None:
            Xw_init = X * np.sqrt(sw)[:, None]
            yw_init = y * np.sqrt(sw)
            XtX = Xw_init.T @ Xw_init + 1e-4 * np.eye(k_f, dtype=np.float64)
            w0 = np.linalg.solve(XtX, Xw_init.T @ yw_init)
        else:
            XtX = X.T @ X + 1e-4 * np.eye(k_f, dtype=np.float64)
            w0 = np.linalg.solve(XtX, X.T @ y)
        r0 = X @ w0 - y
        b0 = float(-np.median(r0))
        eps0 = float(np.quantile(np.abs(r0 + b0), max(0.0, min(1.0, 1.0 - nu))))
        theta = np.concatenate([w0, [b0, max(eps0, 1e-4)]])
        bounds = [(None, None)] * (k_f + 1) + [(0.0, None)]
        sum_sw = float(np.sum(sw)) if sw is not None else float(n_s)
        n_nu = sum_sw * float(nu)
        last_success = True

        for delta in deltas:
            inv_delta = 1.0 / delta
            half_delta = 0.5 * delta

            def obj_and_grad(th: np.ndarray) -> Tuple[float, np.ndarray]:
                w = th[:k_f]
                b = th[k_f]
                eps = th[k_f + 1]
                r = X @ w + b - y
                abs_r = np.abs(r)
                u = abs_r - eps

                pos_quad = (u > 0.0) & (u < delta)
                pos_lin = u >= delta

                if sw is not None:
                    loss_h = (
                        0.5 * inv_delta * float(np.sum(sw[pos_quad] * (u[pos_quad] ** 2)))
                        + float(np.sum(sw[pos_lin] * (u[pos_lin] - half_delta)))
                    )
                    dh_du = np.zeros(n_s, dtype=np.float64)
                    dh_du[pos_quad] = sw[pos_quad] * u[pos_quad] * inv_delta
                    dh_du[pos_lin] = sw[pos_lin]
                else:
                    loss_h = (
                        0.5 * inv_delta * float(np.dot(u[pos_quad], u[pos_quad]))
                        + float(np.sum(u[pos_lin] - half_delta))
                    )
                    dh_du = np.zeros(n_s, dtype=np.float64)
                    dh_du[pos_quad] = u[pos_quad] * inv_delta
                    dh_du[pos_lin] = 1.0

                loss = 0.5 * float(np.dot(w, w)) + c_reg * (n_nu * eps + loss_h)
                g_r = c_reg * dh_du * np.sign(r)
                g_w = w + X.T @ g_r
                g_b = float(np.sum(g_r))
                g_eps = c_reg * (n_nu - float(np.sum(dh_du)))
                grad = np.empty(k_f + 2, dtype=np.float64)
                grad[:k_f] = g_w
                grad[k_f] = g_b
                grad[k_f + 1] = g_eps
                return loss, grad

            res = minimize(
                obj_and_grad,
                theta,
                jac=True,
                method="L-BFGS-B",
                bounds=bounds,
                options={"ftol": 1e-12, "gtol": gtol, "maxiter": maxiter},
            )
            theta = res.x
            last_success = bool(res.success)

    return theta[:k_f], float(theta[k_f]), float(theta[k_f + 1]), last_success


def _compute_gene_weights(expr_ref: np.ndarray, gamma: float) -> Tuple[np.ndarray, float]:
    row_mean = np.maximum(expr_ref, 0.0)
    c_floor = float(np.median(row_mean)) + 1.0
    if gamma <= 0.0:
        return np.ones_like(row_mean, dtype=np.float64), c_floor
    return np.power(row_mean + c_floor, gamma), c_floor


def _align_feature_weights(
    feature_weights: Optional[pd.Series],
    common: List[str],
) -> Optional[np.ndarray]:
    """Align per-feature confidence weights to `common`; return None if absent or all ones."""
    if feature_weights is None:
        return None
    fw = pd.to_numeric(feature_weights, errors="coerce").astype(np.float64)
    fw.index = fw.index.astype(str)
    if fw.index.has_duplicates:
        fw = fw.groupby(level=0, sort=False).max()
    if len(fw.index.intersection(common)) < len(common):
        fw_u = fw.copy()
        fw_u.index = fw_u.index.str.upper()
        if fw_u.index.has_duplicates:
            fw_u = fw_u.groupby(level=0, sort=False).max()
        aligned = np.array([
            float(fw[g]) if g in fw.index else (float(fw_u[g.upper()]) if g.upper() in fw_u.index else 1.0)
            for g in common
        ], dtype=np.float64)
    else:
        aligned = fw.reindex(common).to_numpy(dtype=np.float64)
    aligned = np.where(np.isfinite(aligned), np.maximum(aligned, 1e-6), 1.0)
    if np.allclose(aligned, 1.0, atol=0.0, rtol=0.0):
        return None
    return aligned


def _finalize_deconv_result(
    raw_fracs_df: pd.DataFrame,
    abs_df: pd.DataFrame,
    stats_df: pd.DataFrame,
    common: List[str],
    overlap_frac: float,
    method: str,
    bulk_proc: pd.DataFrame,
    cell_size_factors: Optional[Union[str, Dict[str, float]]],
    resolution: str,
    sig_attrs: Dict[object, object],
    eff_platform: str,
    platform_info: Dict[str, Any],
) -> DeconvResult:
    """Apply cell-size scaling, optional 3-level fine refinement, and attach rich diagnostics."""
    scaled_df = apply_cell_size_scaling(raw_fracs_df, cell_size_factors)
    major_df = scaled_df.copy()
    fine_df: Optional[pd.DataFrame] = None
    out_fracs = scaled_df
    diag: Dict[str, Any] = {
        "platform": platform_info,
        "cell_size_factors": "none" if resolve_cell_size_factors(cell_size_factors) is None else "applied",
        "resolution": resolution,
    }

    if resolution == "fine":
        sp = str(sig_attrs.get("species", "human"))
        if sp in ("human", "human_fine17", "pan_mammal"):
            fine_df, fine_diag = refine_to_fine_resolution(
                bulk_proc,
                major_df,
                species="human",
                cell_size_factors=cell_size_factors,
                platform=eff_platform,
            )
            out_fracs = fine_df
            diag["fine_refinement"] = fine_diag
            method = f"{method} [fine17]"
        else:
            warnings.warn(
                f"resolution='fine' is currently supported for human signatures (got species={sp!r}); returning major lineages.",
                UserWarning,
            )

    return DeconvResult(
        fractions=out_fracs,
        absolute_scores=abs_df,
        stats=stats_df,
        overlap_genes=common,
        overlap_fraction=overlap_frac,
        method=method,
        raw_mrna_fractions=raw_fracs_df,
        major_fractions=major_df,
        fine_fractions=fine_df,
        diagnostics=diag,
    )


class NuSVRDeconvolver:
    """Linear-kernel nu-Support Vector Regression deconvolution matching CIBERSORT / CIBERSORTx."""

    def __init__(
        self,
        nus: Sequence[float] = (0.25, 0.5, 0.75),
        c_reg: float = 1.0,
        n_permutations: int = 100,
        random_state: int = 42,
        min_overlap_genes: int = 20,
        variance_weight_gamma: float = 0.75,
        backend: str = "primal",
        nu_selection: str = "pearson_r",
        weight_mode: str = "signature_mean",
        perm_mode: str = "background_pool",
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
        signature_spike_cap_q: Optional[float] = None,
        include_unknown: bool = False,
        unknown_mad_k: float = 3.0,
        platform: str = "auto",
        resolution: str = "major",
        tme_mode: bool = False,
    ):
        self.nus = tuple(float(n) for n in nus)
        if not self.nus:
            raise ValueError("nus must be non-empty.")
        self.c_reg = float(c_reg)
        self.n_permutations = int(n_permutations)
        self.random_state = int(random_state)
        self.min_overlap_genes = int(min_overlap_genes)
        self.variance_weight_gamma = float(variance_weight_gamma)
        if backend not in ("primal", "libsvm"):
            raise ValueError(f"Unknown backend '{backend}'; choose 'primal' or 'libsvm'.")
        if nu_selection not in ("pearson_r", "rmse_z"):
            raise ValueError(f"Unknown nu_selection '{nu_selection}'; choose 'pearson_r' or 'rmse_z'.")
        if weight_mode not in ("signature_mean", "irls"):
            raise ValueError(f"Unknown weight_mode '{weight_mode}'; choose 'signature_mean' or 'irls'.")
        if perm_mode not in ("background_pool", "within_signature"):
            raise ValueError(f"Unknown perm_mode '{perm_mode}'; choose 'background_pool' or 'within_signature'.")
        if platform not in ("auto", "rnaseq", "microarray"):
            raise ValueError(f"Unknown platform '{platform}'; choose 'auto', 'rnaseq', or 'microarray'.")
        if resolution not in ("major", "fine"):
            raise ValueError(f"Unknown resolution '{resolution}'; choose 'major' or 'fine'.")
        self.backend = backend
        self.nu_selection = nu_selection
        self.weight_mode = weight_mode
        self.perm_mode = perm_mode
        self.cell_size_factors = cell_size_factors
        self.signature_spike_cap_q = signature_spike_cap_q
        self.include_unknown = bool(include_unknown)
        self.unknown_mad_k = float(unknown_mad_k)
        self.platform = platform
        self.resolution = resolution
        self.tme_mode = bool(tme_mode)

    def _solve_w(
        self,
        X_z: np.ndarray,
        y_z: np.ndarray,
        nu: float,
        fast_perm: bool = False,
        sample_weight: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, bool]:
        if self.backend == "primal":
            deltas = (5e-3, 5e-4) if fast_perm else (5e-3, 1e-4, 2e-5)
            gtol = 1e-5 if fast_perm else 1e-7
            maxiter = 200 if fast_perm else 500
            w, _, _, ok = _solve_primal_linear_nusvr(
                X_z, y_z, nu=nu, c_reg=self.c_reg, deltas=deltas, gtol=gtol, maxiter=maxiter, sample_weight=sample_weight
            )
            return w, ok
        with _single_thread_ctx():
            svr = NuSVR(kernel="linear", C=self.c_reg, nu=nu, max_iter=100000)
            if sample_weight is not None:
                svr.fit(X_z, y_z, sample_weight=sample_weight)
            else:
                svr.fit(X_z, y_z)
            ok = bool(getattr(svr, "fit_status_", 0) == 0)
            return np.asarray(svr.coef_, dtype=np.float64).ravel(), ok

    def _fit_single_vector(
        self,
        X_z: np.ndarray,
        y_z: np.ndarray,
        sample_weight: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, float, float, float, float, bool]:
        best_score = np.inf
        best_w = np.zeros(X_z.shape[1], dtype=np.float64)
        best_nu = self.nus[0]
        best_rmse_z = np.inf
        best_rmse_corr = np.inf
        best_r = 0.0
        best_conv = True

        for nu in self.nus:
            w, conv = self._solve_w(X_z, y_z, nu=nu, fast_perm=False, sample_weight=sample_weight)
            if not np.all(np.isfinite(w)):
                best_conv = False
                continue
            w = np.maximum(w, 0.0)
            w_sum = float(np.sum(w))
            if w_sum > 1e-12:
                f = w / w_sum
            else:
                f = np.ones(X_z.shape[1], dtype=np.float64) / X_z.shape[1]

            recon = X_z @ f
            recon_z = _zscore_1d(recon)
            rmse_z = float(np.sqrt(np.mean((y_z - recon) ** 2)))
            rmse_corr = float(np.sqrt(np.mean((y_z - recon_z) ** 2)))
            r_val = _safe_pearson(y_z, recon)

            score = rmse_corr if self.nu_selection == "pearson_r" else rmse_z
            if np.isfinite(score) and score < best_score:
                best_score = score
                best_w = f
                best_nu = nu
                best_rmse_z = rmse_z
                best_rmse_corr = rmse_corr
                best_r = r_val
                best_conv = conv

        return best_w, best_nu, best_rmse_z, best_rmse_corr, best_r, best_conv

    def deconvolve(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        n_permutations: Optional[int] = None,
        fit_thresholds: Optional[Dict[str, float]] = None,
        feature_weights: Optional[pd.Series] = None,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "__default__",
        signature_spike_cap_q: Optional[float] = -1.0,
        platform: Optional[str] = None,
        resolution: Optional[str] = None,
        include_unknown: Optional[bool] = None,
        tme_mode: Optional[bool] = None,
    ) -> DeconvResult:
        """Deconvolve bulk mixtures (genes x samples) against signature (genes x cell_types)."""
        sig_attrs = dict(signature.attrs)
        n_perm = self.n_permutations if n_permutations is None else int(n_permutations)
        eff_csf = self.cell_size_factors if cell_size_factors == "__default__" else cell_size_factors
        eff_cap_q = self.signature_spike_cap_q if signature_spike_cap_q == -1.0 else signature_spike_cap_q
        eff_plat_req = self.platform if platform is None else platform
        eff_res = self.resolution if resolution is None else resolution
        eff_inc_unk = self.include_unknown if include_unknown is None else bool(include_unknown)
        eff_tme = self.tme_mode if tme_mode is None else bool(tme_mode)
        if eff_tme:
            eff_inc_unk = True

        blk_proc, eff_platform, plat_info = preprocess_for_platform(bulk, signature, platform=eff_plat_req)
        sig_use = apply_signature_spike_cap(signature, eff_cap_q)
        blk, sig, common, overlap_frac = _validate_and_align(blk_proc, sig_use, self.min_overlap_genes)
        if eff_inc_unk:
            _warn_missing_granulocytes(blk, sig.columns)

        fit_r_min, cov_min, _ = _resolve_fit_thresholds("nu-svr", sig_attrs, fit_thresholds)
        n_sig_total = max(len(sig), 1)
        fc_full = _align_feature_weights(feature_weights, common)

        # Microarray intensities have stabilized variance -> unweighted nu-SVR (gamma=0) improves accuracy
        eff_gamma = 0.0 if (eff_platform == "microarray" and abs(self.variance_weight_gamma - 0.75) < 1e-9) else self.variance_weight_gamma

        X_sig_full = sig.loc[common].to_numpy(dtype=np.float64)
        base_gw, base_c_floor = _compute_gene_weights(np.mean(np.maximum(X_sig_full, 0.0), axis=1), eff_gamma)
        X_w_full = X_sig_full / base_gw[:, None]
        X_z_full = _zscore_matrix(X_w_full)

        known_cts = list(sig.columns)
        cell_types = known_cts + (["unknown"] if eff_inc_unk else [])
        sample_names = list(blk.columns)
        rng = np.random.default_rng(self.random_state)
        blk_common_vals = blk.loc[common].to_numpy(dtype=np.float64)
        blk_all_vals = blk.to_numpy(dtype=np.float64)

        frac_rows: List[np.ndarray] = []
        abs_rows: List[np.ndarray] = []
        stat_rows: List[Dict[str, object]] = []
        warned_short_pool = False

        for s_idx, s_name in enumerate(sample_names):
            y_raw_full = blk_common_vals[:, s_idx]
            all_sample = blk_all_vals[:, s_idx]

            fin_mask = np.isfinite(y_raw_full)
            n_fin = int(np.sum(fin_mask))
            cov_gene = float(n_fin / n_sig_total)
            cov_expr = _compute_coverage_expr_frac(y_raw_full[fin_mask], all_sample)
            if n_fin < self.min_overlap_genes:
                warnings.warn(
                    f"Sample '{s_name}' has only {n_fin} finite overlapping genes (< {self.min_overlap_genes}); returning NaN.",
                    RuntimeWarning,
                )
                f_nan, a_nan, st_nan = _nan_result_row(cell_types, s_name, n_fin, cov_gene, cov_expr)
                if eff_inc_unk:
                    st_nan["unknown_frac"] = np.nan
                frac_rows.append(f_nan)
                abs_rows.append(a_nan)
                stat_rows.append(st_nan)
                continue

            if n_fin < len(common):
                warnings.warn(
                    f"Sample '{s_name}' has {len(common) - n_fin} non-finite overlapping gene(s); excluding them for this sample.",
                    RuntimeWarning,
                )
                X_sig = X_sig_full[fin_mask]
                y_raw = y_raw_full[fin_mask]
                common_s = [g for g, ok in zip(common, fin_mask) if ok]
                fc_cur = fc_full[fin_mask] if fc_full is not None else None
                gw, c_floor = _compute_gene_weights(np.mean(np.maximum(X_sig, 0.0), axis=1), eff_gamma)
                X_z = _zscore_matrix(X_sig / gw[:, None])
            else:
                X_sig = X_sig_full
                y_raw = y_raw_full
                common_s = common
                fc_cur = fc_full
                gw, c_floor = base_gw, base_c_floor
                X_z = X_z_full

            y_w = y_raw / gw
            if np.std(y_w) <= 1e-12:
                warnings.warn(
                    f"Sample '{s_name}' is constant/all-zero across overlapping genes; returning NaN.",
                    RuntimeWarning,
                )
                f_nan, a_nan, st_nan = _nan_result_row(cell_types, s_name, n_fin, cov_gene, cov_expr)
                if eff_inc_unk:
                    st_nan["unknown_frac"] = np.nan
                frac_rows.append(f_nan)
                abs_rows.append(a_nan)
                stat_rows.append(st_nan)
                continue

            y_z = _zscore_1d(y_w)
            f, best_nu, rmse_z, rmse_corr, pearson_r, conv = self._fit_single_vector(
                X_z, y_z, sample_weight=fc_cur
            )

            if self.weight_mode == "irls" and eff_gamma > 0.0 and np.all(np.isfinite(f)):
                pred_raw = np.maximum(X_sig @ f, 0.0)
                obs_med = float(np.median(y_raw[y_raw > 0])) if np.any(y_raw > 0) else 1.0
                pred_med = float(np.median(pred_raw[pred_raw > 0])) if np.any(pred_raw > 0) else 1.0
                pred_scaled = pred_raw * (obs_med / max(pred_med, 1e-12))
                gw, c_floor = _compute_gene_weights(pred_scaled, eff_gamma)
                X_z = _zscore_matrix(X_sig / gw[:, None])
                y_w = y_raw / gw
                y_z = _zscore_1d(y_w)
                f, best_nu, rmse_z, rmse_corr, pearson_r, conv = self._fit_single_vector(
                    X_z, y_z, sample_weight=fc_cur
                )

            if not conv:
                warnings.warn(
                    f"NuSVR ({self.backend}) did not report full convergence for sample '{s_name}' (best_nu={best_nu}).",
                    RuntimeWarning,
                )

            abs_scale, abs_fb = _compute_abs_scale(y_raw, all_sample)
            recon_raw = X_sig @ f
            linear_fit_r = _safe_pearson(y_raw, recon_raw)
            fit_r = compute_log1p_fit_r(y_raw, recon_raw)

            if eff_inc_unk:
                # Calibrated asymmetric-robust WLS estimates total unknown mass while preserving nu-SVR relative immune mix
                _, _, unk_val = _solve_unknown_asymmetric_robust(
                    X_sig, y_raw, all_sample, common_s, base_sw=fc_cur, mad_k=self.unknown_mad_k, tme_mode=eff_tme
                )
                f_out = np.concatenate([f * (1.0 - unk_val), [unk_val]])
                abs_score = f_out * abs_scale
            else:
                f_out = f
                abs_score = f * abs_scale
                unk_val = np.nan

            # Empirical permutation p-value with weight-consistent null generation
            n_sig_genes = len(y_raw)
            finite_pool = all_sample[np.isfinite(all_sample)]
            if n_perm > 0:
                if self.perm_mode == "within_signature" or finite_pool.size >= n_sig_genes:
                    exceed = 0
                    for _ in range(n_perm):
                        if self.perm_mode == "within_signature":
                            y_null = _zscore_1d(rng.permutation(y_w))
                        else:
                            perm_idx = rng.choice(finite_pool.size, size=n_sig_genes, replace=False)
                            raw_null = np.maximum(finite_pool[perm_idx], 0.0)
                            if eff_gamma > 0.0:
                                null_w = np.power(raw_null + c_floor, eff_gamma)
                                y_null = _zscore_1d(raw_null / null_w)
                            else:
                                y_null = _zscore_1d(raw_null)
                        if np.std(y_null) <= 1e-12:
                            continue
                        w_n, _ = self._solve_w(X_z, y_null, nu=best_nu, fast_perm=True, sample_weight=fc_cur)
                        w_n = np.maximum(w_n, 0.0)
                        w_s = float(np.sum(w_n))
                        f_n = w_n / w_s if w_s > 1e-12 else np.ones(X_z.shape[1]) / X_z.shape[1]
                        r_n = _safe_pearson(y_null, X_z @ f_n)
                        if r_n >= pearson_r:
                            exceed += 1
                    pval = (1.0 + exceed) / (n_perm + 1.0)
                else:
                    if not warned_short_pool:
                        warnings.warn(
                            f"Bulk has fewer finite genes ({finite_pool.size}) than signature overlap ({n_sig_genes}); "
                            "permutation p_value set to NaN (use perm_mode='within_signature' to test).",
                            RuntimeWarning,
                        )
                        warned_short_pool = True
                    pval = np.nan
            else:
                pval = np.nan

            fit_ok, fit_flag = _evaluate_fit_flag(fit_r, cov_gene, fit_r_min, cov_min)

            frac_rows.append(f_out)
            abs_rows.append(abs_score)
            st_row: Dict[str, object] = {
                "sample": s_name,
                "pearson_r": pearson_r,
                "rmse_z": rmse_z,
                "rmse_corr": rmse_corr,
                "best_nu": best_nu,
                "p_value": pval,
                "abs_scale": abs_scale,
                "abs_scale_fallback": abs_fb,
                "converged": conv,
                "n_overlap_genes": n_fin,
                "coverage_gene_frac": cov_gene,
                "coverage_expr_frac": cov_expr,
                "fit_r": fit_r,
                "linear_fit_r": linear_fit_r,
                "fit_ok": fit_ok,
                "fit_flag": fit_flag,
            }
            if eff_inc_unk:
                st_row["unknown_frac"] = float(unk_val)
            stat_rows.append(st_row)

        method = "nu-SVR (variance-weighted)" if eff_gamma > 0 else "nu-SVR (unweighted)"
        if self.weight_mode == "irls" and eff_gamma > 0:
            method += " [IRLS]"
        if eff_inc_unk:
            method += "+unknown"

        stats_df = pd.DataFrame(stat_rows).set_index("sample")
        _warn_fit_flags(stats_df, method)
        raw_df = pd.DataFrame(frac_rows, index=sample_names, columns=cell_types)
        abs_df = pd.DataFrame(abs_rows, index=sample_names, columns=cell_types)
        return _finalize_deconv_result(
            raw_df, abs_df, stats_df, common, overlap_frac, method,
            blk, eff_csf, eff_res, sig_attrs, eff_platform, plat_info,
        )


def _append_unknown_column(X: np.ndarray) -> np.ndarray:
    """Deprecated flat residual-sink helper retained only for legacy compatibility."""
    warnings.warn(
        "_append_unknown_column is deprecated; phylodeconv v0.8.0 uses calibrated asymmetric-robust WLS.",
        DeprecationWarning,
        stacklevel=2,
    )
    col_means = np.mean(np.maximum(X, 0.0), axis=0)
    col_scale = max(float(np.median(col_means)), 1.0)
    return np.hstack([X, np.full((X.shape[0], 1), col_scale, dtype=np.float64)])


class NNLSDeconvolver:
    """Fast non-negative least squares (NNLS) baseline deconvolver."""

    def __init__(
        self,
        min_overlap_genes: int = 20,
        include_unknown: bool = False,
        unknown_mad_k: float = 3.0,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
        signature_spike_cap_q: Optional[float] = None,
        platform: str = "auto",
        resolution: str = "major",
        tme_mode: bool = False,
    ):
        self.min_overlap_genes = int(min_overlap_genes)
        self.include_unknown = bool(include_unknown)
        self.unknown_mad_k = float(unknown_mad_k)
        self.cell_size_factors = cell_size_factors
        self.signature_spike_cap_q = signature_spike_cap_q
        self.platform = platform
        self.resolution = resolution
        self.tme_mode = bool(tme_mode)

    def deconvolve(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        fit_thresholds: Optional[Dict[str, float]] = None,
        feature_weights: Optional[pd.Series] = None,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "__default__",
        signature_spike_cap_q: Optional[float] = -1.0,
        platform: Optional[str] = None,
        resolution: Optional[str] = None,
        include_unknown: Optional[bool] = None,
        tme_mode: Optional[bool] = None,
    ) -> DeconvResult:
        sig_attrs = dict(signature.attrs)
        eff_csf = self.cell_size_factors if cell_size_factors == "__default__" else cell_size_factors
        eff_cap_q = self.signature_spike_cap_q if signature_spike_cap_q == -1.0 else signature_spike_cap_q
        eff_plat_req = self.platform if platform is None else platform
        eff_res = self.resolution if resolution is None else resolution
        eff_inc_unk = self.include_unknown if include_unknown is None else bool(include_unknown)
        eff_tme = self.tme_mode if tme_mode is None else bool(tme_mode)
        if eff_tme:
            eff_inc_unk = True

        blk_proc, eff_platform, plat_info = preprocess_for_platform(bulk, signature, platform=eff_plat_req)
        sig_use = apply_signature_spike_cap(signature, eff_cap_q)
        blk, sig, common, overlap_frac = _validate_and_align(blk_proc, sig_use, self.min_overlap_genes)
        if eff_inc_unk:
            _warn_missing_granulocytes(blk, sig.columns)

        fit_r_min, cov_min, _ = _resolve_fit_thresholds("nnls", sig_attrs, fit_thresholds)
        n_sig_total = max(len(sig), 1)
        fc_full = _align_feature_weights(feature_weights, common)
        X_full = sig.loc[common].to_numpy(dtype=np.float64)
        blk_common = blk.loc[common].to_numpy(dtype=np.float64)
        blk_all_vals = blk.to_numpy(dtype=np.float64)
        cell_types = list(sig.columns) + (["unknown"] if eff_inc_unk else [])
        sample_names = list(blk.columns)
        fracs, abss, stats_rows = [], [], []

        for s_idx, s in enumerate(sample_names):
            y_full = blk_common[:, s_idx]
            all_sample = blk_all_vals[:, s_idx]
            fin = np.isfinite(y_full)
            n_fin = int(np.sum(fin))
            cov_gene = float(n_fin / n_sig_total)
            cov_expr = _compute_coverage_expr_frac(y_full[fin], all_sample)
            if n_fin < self.min_overlap_genes or np.std(y_full[fin]) <= 1e-12:
                warnings.warn(f"Sample '{s}' has insufficient finite/variable genes for NNLS; returning NaN.", RuntimeWarning)
                f_n, a_n, st_n = _nan_result_row(cell_types, s, n_fin, cov_gene, cov_expr)
                if eff_inc_unk:
                    st_n["unknown_frac"] = np.nan
                fracs.append(f_n)
                abss.append(a_n)
                stats_rows.append(st_n)
                continue

            X = X_full[fin]
            y = y_full[fin]
            common_s = [g for g, ok in zip(common, fin) if ok]
            fc_s = fc_full[fin] if fc_full is not None else None

            if eff_inc_unk:
                f, w, unk_val = _solve_unknown_asymmetric_robust(
                    X, y, all_sample, common_s, base_sw=fc_s, mad_k=self.unknown_mad_k, tme_mode=eff_tme
                )
                s_w = float(np.sum(w))
                rec = X @ f[:-1]
            else:
                if fc_s is not None:
                    w, _ = nnls(X * fc_s[:, None], y * fc_s)
                else:
                    w, _ = nnls(X, y)
                s_w = float(np.sum(w))
                f = w / s_w if s_w > 1e-12 else np.ones(len(cell_types)) / len(cell_types)
                rec = X @ f
                unk_val = np.nan

            lin_r = _safe_pearson(y, rec)
            fit_r = compute_log1p_fit_r(y, rec)
            rmse_z = float(np.sqrt(np.mean((_zscore_1d(y) - _zscore_1d(rec)) ** 2)))
            fit_ok, fit_flag = _evaluate_fit_flag(fit_r, cov_gene, fit_r_min, cov_min)
            fracs.append(f)
            abss.append(w)
            st_row: Dict[str, object] = {
                "sample": s,
                "pearson_r": lin_r,
                "rmse_z": rmse_z,
                "rmse_corr": rmse_z,
                "best_nu": np.nan,
                "p_value": np.nan,
                "abs_scale": s_w,
                "abs_scale_fallback": False,
                "converged": True,
                "n_overlap_genes": n_fin,
                "coverage_gene_frac": cov_gene,
                "coverage_expr_frac": cov_expr,
                "fit_r": fit_r,
                "linear_fit_r": lin_r,
                "fit_ok": fit_ok,
                "fit_flag": fit_flag,
            }
            if eff_inc_unk:
                st_row["unknown_frac"] = float(unk_val)
            stats_rows.append(st_row)

        method = "NNLS+unknown" if eff_inc_unk else "NNLS"
        stats_df = pd.DataFrame(stats_rows).set_index("sample")
        _warn_fit_flags(stats_df, method)
        raw_df = pd.DataFrame(fracs, index=sample_names, columns=cell_types)
        abs_df = pd.DataFrame(abss, index=sample_names, columns=cell_types)
        return _finalize_deconv_result(
            raw_df, abs_df, stats_df, common, overlap_frac, method,
            blk, eff_csf, eff_res, sig_attrs, eff_platform, plat_info,
        )


def _align_bulk_sig(bulk: pd.DataFrame, signature: pd.DataFrame, min_overlap_genes: int = 20):
    """Backward-compatible wrapper around _validate_and_align."""
    blk, sig, common, _ = _validate_and_align(bulk, signature, min_overlap_genes=min_overlap_genes)
    return blk, sig, pd.Index(common)


class DWLSDeconvolver:
    """Dampened Weighted Least Squares (DWLS; Tsoucas et al., Nature Communications 2019).

    Uses fast 6-point dampening grid and n_subsamples=12 (2.07x speedup vs v0.6.0 with equal or
    better PBMC accuracy) while retaining standard squared-prediction weighting (weight_power=2.0).
    """

    def __init__(
        self,
        min_overlap_genes: int = 20,
        max_iter: int = 30,
        tol: float = 1e-4,
        dampening_grid: Sequence[float] = (0.5, 1.0, 2.0, 8.0, 32.0, 128.0),
        max_weight_ratio: float = 1e3,
        n_subsamples: int = 12,
        random_state: int = 42,
        include_unknown: bool = False,
        unknown_mad_k: float = 3.0,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
        signature_spike_cap_q: Optional[float] = None,
        platform: str = "auto",
        resolution: str = "major",
        tme_mode: bool = False,
    ):
        self.min_overlap_genes = int(min_overlap_genes)
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self.dampening_grid = tuple(float(d) for d in dampening_grid)
        self.max_weight_ratio = float(max_weight_ratio)
        self.n_subsamples = int(n_subsamples)
        self.random_state = int(random_state)
        self.include_unknown = bool(include_unknown)
        self.unknown_mad_k = float(unknown_mad_k)
        self.cell_size_factors = cell_size_factors
        self.signature_spike_cap_q = signature_spike_cap_q
        self.platform = platform
        self.resolution = resolution
        self.tme_mode = bool(tme_mode)

    def _compute_capped_sqrt_weights(self, pred: np.ndarray, j_val: float) -> np.ndarray:
        w = 1.0 / ((pred + j_val) ** 2)
        w_med = float(np.median(w))
        if not np.isfinite(w_med) or w_med <= 0.0:
            return np.ones_like(pred, dtype=np.float64)
        w_rel = np.clip(w / w_med, 1.0 / self.max_weight_ratio, self.max_weight_ratio)
        return np.sqrt(w_rel)

    def _select_dampening(
        self,
        X: np.ndarray,
        y: np.ndarray,
        x0: np.ndarray,
        rng: np.random.Generator,
        fc: Optional[np.ndarray] = None,
    ) -> float:
        pred = np.maximum(X @ x0, 0.0)
        pos = pred[pred > 0]
        scale = float(np.median(pos)) if pos.size > 0 else 1.0
        n_genes, k_cts = X.shape
        sub_size = max(k_cts + 2, n_genes // 2)
        subsets = [rng.choice(n_genes, size=sub_size, replace=False) for _ in range(max(self.n_subsamples, 5))]

        best_j = max(self.dampening_grid[0] * scale * 0.05, 1e-4)
        best_var = np.inf
        for mult in self.dampening_grid:
            j_val = max(mult * scale * 0.05, 1e-4)
            sw = self._compute_capped_sqrt_weights(pred, j_val)
            if fc is not None:
                sw = sw * fc
            Xw = X * sw[:, None]
            yw = y * sw
            f_subs = np.empty((len(subsets), k_cts), dtype=np.float64)
            for i, idx in enumerate(subsets):
                xs, _ = nnls(Xw[idx], yw[idx])
                ss = float(np.sum(xs))
                f_subs[i] = xs / ss if ss > 1e-12 else (np.ones(k_cts) / k_cts)
            var_score = float(np.sum(np.var(f_subs, axis=0, ddof=1)))
            if np.isfinite(var_score) and var_score < best_var:
                best_var = var_score
                best_j = j_val
        return best_j

    def deconvolve(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        fit_thresholds: Optional[Dict[str, float]] = None,
        feature_weights: Optional[pd.Series] = None,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "__default__",
        signature_spike_cap_q: Optional[float] = -1.0,
        platform: Optional[str] = None,
        resolution: Optional[str] = None,
        include_unknown: Optional[bool] = None,
        tme_mode: Optional[bool] = None,
    ) -> DeconvResult:
        sig_attrs = dict(signature.attrs)
        eff_csf = self.cell_size_factors if cell_size_factors == "__default__" else cell_size_factors
        eff_cap_q = self.signature_spike_cap_q if signature_spike_cap_q == -1.0 else signature_spike_cap_q
        eff_plat_req = self.platform if platform is None else platform
        eff_res = self.resolution if resolution is None else resolution
        eff_inc_unk = self.include_unknown if include_unknown is None else bool(include_unknown)
        eff_tme = self.tme_mode if tme_mode is None else bool(tme_mode)
        if eff_tme:
            eff_inc_unk = True

        blk_proc, eff_platform, plat_info = preprocess_for_platform(bulk, signature, platform=eff_plat_req)
        sig_use = apply_signature_spike_cap(signature, eff_cap_q)
        blk, sig, common, overlap_frac = _validate_and_align(blk_proc, sig_use, self.min_overlap_genes)
        if eff_inc_unk:
            _warn_missing_granulocytes(blk, sig.columns)

        fit_r_min, cov_min, _ = _resolve_fit_thresholds("dwls", sig_attrs, fit_thresholds)
        n_sig_total = max(len(sig), 1)
        fc_full = _align_feature_weights(feature_weights, common)
        X_full = sig.loc[common].to_numpy(dtype=np.float64)
        blk_common = blk.loc[common].to_numpy(dtype=np.float64)
        blk_all_vals = blk.to_numpy(dtype=np.float64)
        cell_types = list(sig.columns) + (["unknown"] if eff_inc_unk else [])
        sample_names = list(blk.columns)
        rng = np.random.default_rng(self.random_state)
        fracs, abss, stats_rows = [], [], []

        for s_idx, s in enumerate(sample_names):
            y_full = blk_common[:, s_idx]
            all_sample = blk_all_vals[:, s_idx]
            fin = np.isfinite(y_full)
            n_fin = int(np.sum(fin))
            cov_gene = float(n_fin / n_sig_total)
            cov_expr = _compute_coverage_expr_frac(y_full[fin], all_sample)
            if n_fin < self.min_overlap_genes or np.std(y_full[fin]) <= 1e-12:
                warnings.warn(f"Sample '{s}' has insufficient finite/variable genes for DWLS; returning NaN.", RuntimeWarning)
                f_n, a_n, st_n = _nan_result_row(cell_types, s, n_fin, cov_gene, cov_expr)
                if eff_inc_unk:
                    st_n["unknown_frac"] = np.nan
                fracs.append(f_n)
                abss.append(a_n)
                stats_rows.append(st_n)
                continue

            X = X_full[fin]
            y = y_full[fin]
            common_s = [g for g, ok in zip(common, fin) if ok]
            fc_s = fc_full[fin] if fc_full is not None else None
            if fc_s is not None:
                x_cur, _ = nnls(X * fc_s[:, None], y * fc_s)
            else:
                x_cur, _ = nnls(X, y)
            if float(np.sum(x_cur)) <= 1e-12:
                x_cur = np.ones(X.shape[1], dtype=np.float64) / X.shape[1]
            j_damp = self._select_dampening(X, y, x_cur, rng, fc=fc_s)
            f_prev = x_cur / max(float(np.sum(x_cur)), 1e-12)
            converged = False
            n_iter = 0
            sw_last = np.ones(X.shape[0], dtype=np.float64)

            for it in range(1, self.max_iter + 1):
                n_iter = it
                pred = np.maximum(X @ x_cur, 0.0)
                sw = self._compute_capped_sqrt_weights(pred, j_damp)
                if fc_s is not None:
                    sw = sw * fc_s
                sw_last = sw
                x_new, _ = nnls(X * sw[:, None], y * sw)
                s_new = float(np.sum(x_new))
                f_new = x_new / s_new if s_new > 1e-12 else np.ones(X.shape[1]) / X.shape[1]
                x_cur = x_new
                if float(np.sum(np.abs(f_new - f_prev))) < self.tol:
                    f_prev = f_new
                    converged = True
                    break
                f_prev = f_new

            if eff_inc_unk:
                f_out, w_out, unk_val = _solve_unknown_asymmetric_robust(
                    X, y, all_sample, common_s, base_sw=fc_s, mad_k=self.unknown_mad_k, tme_mode=eff_tme
                )
                rec = X @ f_out[:-1]
            else:
                f_out = f_prev
                w_out = x_cur
                rec = X @ f_prev
                unk_val = np.nan

            lin_r = _safe_pearson(y, rec)
            fit_r = compute_log1p_fit_r(y, rec)
            rmse_z = float(np.sqrt(np.mean((_zscore_1d(y) - _zscore_1d(rec)) ** 2)))
            fit_ok, fit_flag = _evaluate_fit_flag(fit_r, cov_gene, fit_r_min, cov_min)
            fracs.append(f_out)
            abss.append(w_out)
            st_row: Dict[str, object] = {
                "sample": s,
                "pearson_r": lin_r,
                "rmse_z": rmse_z,
                "rmse_corr": rmse_z,
                "best_nu": np.nan,
                "dampening_j": j_damp,
                "n_iter": n_iter,
                "p_value": np.nan,
                "abs_scale": float(np.sum(w_out)),
                "abs_scale_fallback": False,
                "converged": converged,
                "n_overlap_genes": n_fin,
                "coverage_gene_frac": cov_gene,
                "coverage_expr_frac": cov_expr,
                "fit_r": fit_r,
                "linear_fit_r": lin_r,
                "fit_ok": fit_ok,
                "fit_flag": fit_flag,
            }
            if eff_inc_unk:
                st_row["unknown_frac"] = float(unk_val)
            stats_rows.append(st_row)

        method = "DWLS+unknown" if eff_inc_unk else "DWLS"
        stats_df = pd.DataFrame(stats_rows).set_index("sample")
        _warn_fit_flags(stats_df, method)
        raw_df = pd.DataFrame(fracs, index=sample_names, columns=cell_types)
        abs_df = pd.DataFrame(abss, index=sample_names, columns=cell_types)
        return _finalize_deconv_result(
            raw_df, abs_df, stats_df, common, overlap_frac, method,
            blk, eff_csf, eff_res, sig_attrs, eff_platform, plat_info,
        )


class MuSiCDeconvolver:
    """Multi-Subject Single-Cell Deconvolution (MuSiC; Wang et al., Nature Communications 2019)."""

    def __init__(
        self,
        min_overlap_genes: int = 20,
        max_iter: int = 50,
        tol: float = 1e-4,
        nu_floor: float = 1e-4,
        max_weight_ratio: float = 1e3,
        include_unknown: bool = False,
        unknown_mad_k: float = 3.0,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "leukocyte_default",
        signature_spike_cap_q: Optional[float] = None,
        platform: str = "auto",
        resolution: str = "major",
        tme_mode: bool = False,
    ):
        self.min_overlap_genes = int(min_overlap_genes)
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self.nu_floor = float(nu_floor)
        self.max_weight_ratio = float(max_weight_ratio)
        self.include_unknown = bool(include_unknown)
        self.unknown_mad_k = float(unknown_mad_k)
        self.cell_size_factors = cell_size_factors
        self.signature_spike_cap_q = signature_spike_cap_q
        self.platform = platform
        self.resolution = resolution
        self.tme_mode = bool(tme_mode)

    @staticmethod
    def compute_cross_subject_variance(
        counts_matrix,
        gene_names: Sequence[str],
        cell_types: Sequence[str],
        donors: Sequence[str],
        signature_genes: Sequence[str],
        signature_cell_types: Sequence[str],
        target_sum: float = 1e6,
        min_cells_per_donor: int = 5,
        single_donor_fallback: str = "proxy",
    ) -> pd.DataFrame:
        import scipy.sparse as sp

        if single_donor_fallback not in ("proxy", "cell"):
            raise ValueError("single_donor_fallback must be 'proxy' or 'cell'.")

        X = counts_matrix.tocsr().astype(np.float64) if sp.issparse(counts_matrix) else sp.csr_matrix(counts_matrix, dtype=np.float64)
        genes = np.asarray(gene_names, dtype=str)
        cts = np.asarray(cell_types, dtype=str)
        dnrs = np.asarray(donors, dtype=str)

        g_map = {g: i for i, g in enumerate(genes)}
        g_map_u = {g.upper(): i for i, g in enumerate(genes)}
        sig_genes = list(signature_genes)
        sig_cts = list(signature_cell_types)
        col_idx = []
        valid_genes = []
        for g in sig_genes:
            if g in g_map:
                col_idx.append(g_map[g])
                valid_genes.append(g)
            elif g.upper() in g_map_u:
                col_idx.append(g_map_u[g.upper()])
                valid_genes.append(g)

        lib = np.asarray(X.sum(axis=1)).ravel()
        good = lib > 0
        X = X[good]
        cts = cts[good]
        dnrs = dnrs[good]
        lib = lib[good]
        X_sub = (sp.diags(target_sum / lib) @ X[:, col_idx]).toarray()

        uniq_donors = sorted(np.unique(dnrs))
        var_mat = np.zeros((len(valid_genes), len(sig_cts)), dtype=np.float64)
        donor_counts: Dict[str, int] = {}
        fallback_cts: List[str] = []

        for j, ct in enumerate(sig_cts):
            donor_means = []
            for d in uniq_donors:
                m = (cts == ct) & (dnrs == d)
                if np.sum(m) >= min_cells_per_donor:
                    donor_means.append(X_sub[m].mean(axis=0))
            donor_counts[ct] = len(donor_means)
            if len(donor_means) >= 2:
                arr = np.vstack(donor_means)
                var_mat[:, j] = np.var(arr, axis=0, ddof=1)
            else:
                fallback_cts.append(ct)
                m = cts == ct
                if np.sum(m) >= 5:
                    if single_donor_fallback == "cell":
                        var_mat[:, j] = np.var(X_sub[m], axis=0, ddof=1)
                    else:
                        mu = np.maximum(X_sub[m].mean(axis=0), 0.0)
                        var_mat[:, j] = 0.25 * mu + 0.05 * (mu ** 2)

        if fallback_cts:
            warnings.warn(
                f"Fewer than 2 donors (>= {min_cells_per_donor} cells) for cell type(s) {fallback_cts}; "
                f"used single_donor_fallback='{single_donor_fallback}'.",
                RuntimeWarning,
            )

        out = pd.DataFrame(var_mat, index=valid_genes, columns=sig_cts)
        out = out.reindex(index=sig_genes, columns=sig_cts).fillna(0.0)
        out.attrs["donor_counts"] = donor_counts
        out.attrs["fallback_cell_types"] = fallback_cts
        return out

    def deconvolve(
        self,
        bulk: pd.DataFrame,
        signature: pd.DataFrame,
        cross_subject_var: Optional[pd.DataFrame] = None,
        fit_thresholds: Optional[Dict[str, float]] = None,
        feature_weights: Optional[pd.Series] = None,
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "__default__",
        signature_spike_cap_q: Optional[float] = -1.0,
        platform: Optional[str] = None,
        resolution: Optional[str] = None,
        include_unknown: Optional[bool] = None,
        tme_mode: Optional[bool] = None,
    ) -> DeconvResult:
        sig_attrs = dict(signature.attrs)
        eff_csf = self.cell_size_factors if cell_size_factors == "__default__" else cell_size_factors
        eff_cap_q = self.signature_spike_cap_q if signature_spike_cap_q == -1.0 else signature_spike_cap_q
        eff_plat_req = self.platform if platform is None else platform
        eff_res = self.resolution if resolution is None else resolution
        eff_inc_unk = self.include_unknown if include_unknown is None else bool(include_unknown)
        eff_tme = self.tme_mode if tme_mode is None else bool(tme_mode)
        if eff_tme:
            eff_inc_unk = True

        blk_proc, eff_platform, plat_info = preprocess_for_platform(bulk, signature, platform=eff_plat_req)
        sig_use = apply_signature_spike_cap(signature, eff_cap_q)
        blk, sig, common, overlap_frac = _validate_and_align(blk_proc, sig_use, self.min_overlap_genes)
        if eff_inc_unk:
            _warn_missing_granulocytes(blk, sig.columns)

        fit_r_min, cov_min, _ = _resolve_fit_thresholds("music", sig_attrs, fit_thresholds)
        n_sig_total = max(len(sig), 1)
        fc_full = _align_feature_weights(feature_weights, common)
        X_full = sig.loc[common].to_numpy(dtype=np.float64)
        sig_scale = max(float(np.mean(X_full)), 1.0)
        X_n_full = X_full / sig_scale

        if cross_subject_var is not None:
            vdf = cross_subject_var.apply(pd.to_numeric, errors="coerce").astype(np.float64)
            vdf.index = vdf.index.astype(str)
            vdf = _dedupe_df(vdf, agg="mean", label="cross_subject_var")
            if len(vdf.index.intersection(common)) < len(common):
                vdf.index = vdf.index.str.upper()
                vdf = _dedupe_df(vdf, agg="mean", label="cross_subject_var (uppercased)")
            Sigma_full = np.maximum(
                vdf.reindex(index=common, columns=sig.columns).fillna(0.0).to_numpy(dtype=np.float64),
                0.0,
            )
            zero_frac = float(np.mean(Sigma_full == 0.0))
            if zero_frac > 0.15:
                warnings.warn(
                    f"cross_subject_var has {zero_frac:.1%} zero entries; low-variance genes may dominate MuSiC weights.",
                    RuntimeWarning,
                )
            for j, ct in enumerate(sig.columns):
                mask = X_full[:, j] > 10.0
                if np.any(mask):
                    med_cv2 = float(np.median(Sigma_full[mask, j] / (X_full[mask, j] ** 2)))
                    if med_cv2 > 5.0:
                        warnings.warn(
                            f"cross_subject_var column '{ct}' has extreme median CV^2={med_cv2:.2f} "
                            "(possible single-donor cell-level fallback or severe batch effect).",
                            RuntimeWarning,
                        )
            Sigma_n_full = Sigma_full / (sig_scale ** 2)
        else:
            Sigma_n_full = np.maximum(X_n_full, 0.0) * 0.25 + 0.05 * (X_n_full ** 2)

        blk_common = blk.loc[common].to_numpy(dtype=np.float64)
        blk_all_vals = blk.to_numpy(dtype=np.float64)
        cell_types = list(sig.columns) + (["unknown"] if eff_inc_unk else [])
        sample_names = list(blk.columns)
        fracs, abss, stats_rows = [], [], []

        for s_idx, s in enumerate(sample_names):
            y_raw_full = blk_common[:, s_idx]
            all_sample = blk_all_vals[:, s_idx]
            fin = np.isfinite(y_raw_full)
            n_fin = int(np.sum(fin))
            cov_gene = float(n_fin / n_sig_total)
            cov_expr = _compute_coverage_expr_frac(y_raw_full[fin], all_sample)
            if n_fin < self.min_overlap_genes or np.std(y_raw_full[fin]) <= 1e-12:
                warnings.warn(f"Sample '{s}' has insufficient finite/variable genes for MuSiC; returning NaN.", RuntimeWarning)
                f_n, a_n, st_n = _nan_result_row(cell_types, s, n_fin, cov_gene, cov_expr)
                if eff_inc_unk:
                    st_n["unknown_frac"] = np.nan
                fracs.append(f_n)
                abss.append(a_n)
                stats_rows.append(st_n)
                continue

            X = X_full[fin]
            X_n = X_n_full[fin]
            Sigma_n = Sigma_n_full[fin]
            common_s = [g for g, ok in zip(common, fin) if ok]
            y_raw = y_raw_full[fin]
            y_scale = max(float(np.mean(y_raw)), 1e-6)
            y_n = y_raw / y_scale
            fc_s = fc_full[fin] if fc_full is not None else None

            if fc_s is not None:
                p_cur, _ = nnls(X_n * fc_s[:, None], y_n * fc_s)
            else:
                p_cur, _ = nnls(X_n, y_n)
            s_p = float(np.sum(p_cur))
            f_prev = p_cur / s_p if s_p > 1e-12 else np.ones(X_n.shape[1]) / X_n.shape[1]
            converged = False
            n_iter = 0
            sw_last = np.ones(X.shape[0], dtype=np.float64)

            for it in range(1, self.max_iter + 1):
                n_iter = it
                resid = y_n - X_n @ p_cur
                var_g = self.nu_floor + (Sigma_n @ (p_cur ** 2)) + (resid ** 2)
                w = 1.0 / np.maximum(var_g, self.nu_floor)
                w = w / max(float(np.median(w)), 1e-12)
                w = np.clip(w, 1.0 / self.max_weight_ratio, self.max_weight_ratio)
                sw = np.sqrt(w)
                if fc_s is not None:
                    sw = sw * fc_s
                sw_last = sw
                p_new, _ = nnls(X_n * sw[:, None], y_n * sw)
                s_new = float(np.sum(p_new))
                f_new = p_new / s_new if s_new > 1e-12 else np.ones(X_n.shape[1]) / X_n.shape[1]
                p_cur = p_new
                if float(np.sum(np.abs(f_new - f_prev))) < self.tol:
                    f_prev = f_new
                    converged = True
                    break
                f_prev = f_new

            if eff_inc_unk:
                f_out, w_out, unk_val = _solve_unknown_asymmetric_robust(
                    X, y_raw, all_sample, common_s, base_sw=fc_s, mad_k=self.unknown_mad_k, tme_mode=eff_tme
                )
                rec = X @ f_out[:-1]
            else:
                f_out = f_prev
                w_out = p_cur * (y_scale / sig_scale)
                rec = X @ f_prev
                unk_val = np.nan

            lin_r = _safe_pearson(y_raw, rec)
            fit_r = compute_log1p_fit_r(y_raw, rec)
            rmse_z = float(np.sqrt(np.mean((_zscore_1d(y_raw) - _zscore_1d(rec)) ** 2)))
            fit_ok, fit_flag = _evaluate_fit_flag(fit_r, cov_gene, fit_r_min, cov_min)
            fracs.append(f_out)
            abss.append(w_out)
            st_row: Dict[str, object] = {
                "sample": s,
                "pearson_r": lin_r,
                "rmse_z": rmse_z,
                "rmse_corr": rmse_z,
                "best_nu": np.nan,
                "n_iter": n_iter,
                "p_value": np.nan,
                "abs_scale": float(np.sum(w_out)),
                "abs_scale_fallback": False,
                "converged": converged,
                "n_overlap_genes": n_fin,
                "coverage_gene_frac": cov_gene,
                "coverage_expr_frac": cov_expr,
                "fit_r": fit_r,
                "linear_fit_r": lin_r,
                "fit_ok": fit_ok,
                "fit_flag": fit_flag,
            }
            if eff_inc_unk:
                st_row["unknown_frac"] = float(unk_val)
            stats_rows.append(st_row)

        method = "MuSiC+unknown" if eff_inc_unk else "MuSiC"
        stats_df = pd.DataFrame(stats_rows).set_index("sample")
        _warn_fit_flags(stats_df, method)
        raw_df = pd.DataFrame(fracs, index=sample_names, columns=cell_types)
        abs_df = pd.DataFrame(abss, index=sample_names, columns=cell_types)
        res = _finalize_deconv_result(
            raw_df, abs_df, stats_df, common, overlap_frac, method,
            blk, eff_csf, eff_res, sig_attrs, eff_platform, plat_info,
        )
        res.diagnostics["tme_mode"] = bool(eff_tme)
        return res
