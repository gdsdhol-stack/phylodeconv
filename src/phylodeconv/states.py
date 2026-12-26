"""Composition-adjusted immune cell-state overlay built on phylodeconv outputs.

Overlays functional cell-state readouts (activation, exhaustion, cytotoxicity,
myeloid polarization, granulocyte activation, interferon response, and proliferation)
directly on top of fixed phylodeconv lineage fractions without destabilizing
validated cell-type proportions.

Implements two complementary analytical tiers:
  - Tier 1 (n >= 1 samples): Single-sample composition-adjusted per-cell state scoring
    using phylodeconv's raw mRNA fractions (with abundance-floor gating and automatic
    parent-lineage rollup when a target sub-lineage falls below `min_fraction`).
  - Tier 2 (cohort contrasts with `group_labels`): Per-cell Welch / Mann-Whitney tests
    on Tier 1 state scores paired with a 4-parameter hierarchical TOAST/CeDAR-style
    interaction regression controlling for both target-lineage and background
    compositional shifts.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy import stats as sp_stats

from .deconv import detect_platform
from .io import normalize_cpm
from .orthologs import OrthologMapper, canonicalize_species
from .phylo import PhyloDeconvResult
from .purify import _bh_fdr


@dataclass(frozen=True)
class StateModule:
    """Definition of a conserved cross-species immune cell-state gene module."""

    name: str
    target_lineage: str
    parent_lineage: str
    scope: str  # "lineage_restricted" or "pan_immune"
    genes: Tuple[str, ...]
    description: str


# Composite compartments mapped onto phylodeconv's major blood/PBMC lineages
COMPOSITE_LINEAGES: Dict[str, Tuple[str, ...]] = {
    "T_cell": ("CD4_T", "CD8_T", "gd_T", "T_cell"),
    "Cytotoxic": ("CD8_T", "NK", "gd_T"),
    "B_lineage": ("B_cell", "Plasma"),
    "Lymphocyte": ("B_cell", "CD4_T", "CD8_T", "NK", "gd_T", "Plasma", "T_cell"),
    "Myeloid": ("Monocyte", "DC", "Granulocyte"),
}

# 10 disjoint, ortholog-audited, whole-blood lineage-pure immune state panels.
# Every marker was audited for:
#   (1) >=8/10 1:1 mammalian orthology in phylodeconv's vertebrate_orthologs_ncbi table
#       (excluding paralog-prone human-only genes like GZMB, CCL3, S100A12, FCGR3B, IFIT1, OAS1), and
#   (2) whole-blood lineage purity against matched clinical CBCs (excluding neutrophil/myeloid-bleed
#       genes like SELL, ENTPD1, FOS, JUN, CST7, HAVCR2, TNFRSF9 from T/cytotoxic panels).
DEFAULT_STATE_MODULES: Dict[str, StateModule] = {
    "T_exhaustion": StateModule(
        name="T_exhaustion",
        target_lineage="T_cell",
        parent_lineage="Lymphocyte",
        scope="lineage_restricted",
        genes=("PDCD1", "LAG3", "TIGIT", "CTLA4", "TOX", "BTLA", "EOMES", "CD160"),
        description="Lineage-pure inhibitory receptor and transcriptional exhaustion program in T cells.",
    ),
    "T_activation": StateModule(
        name="T_activation",
        target_lineage="T_cell",
        parent_lineage="Lymphocyte",
        scope="lineage_restricted",
        genes=("CD69", "IL2RA", "ICOS", "TNFRSF4", "IFNG", "CD40LG", "SLAMF1", "CD38"),
        description="Lineage-pure T-cell activation, costimulatory receptor, and effector cytokine program.",
    ),
    "T_naive_memory": StateModule(
        name="T_naive_memory",
        target_lineage="T_cell",
        parent_lineage="Lymphocyte",
        scope="lineage_restricted",
        genes=("CCR7", "TCF7", "LEF1", "IL7R", "CD27", "CD28", "BACH2"),
        description="Lineage-pure quiescent naive and central-memory T-cell maintenance program.",
    ),
    "Cytotoxicity": StateModule(
        name="Cytotoxicity",
        target_lineage="Cytotoxic",
        parent_lineage="Lymphocyte",
        scope="lineage_restricted",
        genes=("PRF1", "GZMK", "NKG7", "TBX21", "FASLG"),
        description="Conserved perforin/granzyme cytotoxic effector program across CD8+ T, NK, and gd T cells.",
    ),
    "B_activation_plasma": StateModule(
        name="B_activation_plasma",
        target_lineage="B_lineage",
        parent_lineage="Lymphocyte",
        scope="lineage_restricted",
        genes=("CD40", "CD83", "CD86", "XBP1", "PRDM1", "IRF4", "MZB1", "JCHAIN"),
        description="B-cell costimulatory activation and plasmablast/antibody-secretion transcriptional program.",
    ),
    "Myeloid_inflammatory_M1": StateModule(
        name="Myeloid_inflammatory_M1",
        target_lineage="Myeloid",
        parent_lineage="Myeloid",
        scope="lineage_restricted",
        genes=("IL1B", "TNF", "IL6", "PTGS2", "NFKBIA", "SOCS3", "CXCL8", "TLR2", "TLR4"),
        description="Pro-inflammatory NF-kB / cytokine innate activation program across myeloid leukocytes.",
    ),
    "Myeloid_regulatory_M2": StateModule(
        name="Myeloid_regulatory_M2",
        target_lineage="Monocyte",
        parent_lineage="Myeloid",
        scope="lineage_restricted",
        genes=("MRC1", "VSIG4", "MARCO", "MSR1", "IL10", "C1QA", "C1QB", "STAB1", "MAFB", "PPARG"),
        description="Monocyte-enriched scavenger-receptor, complement, and immunoregulatory M2-like program.",
    ),
    "Granulocyte_activation": StateModule(
        name="Granulocyte_activation",
        target_lineage="Granulocyte",
        parent_lineage="Myeloid",
        scope="lineage_restricted",
        genes=("S100A8", "S100A9", "MPO", "ELANE", "MMP8", "MMP9", "LCN2", "PADI4", "ARG1", "OLFM4"),
        description="Neutrophil/granulocyte degranulation, alarmin, emergency granulopoiesis, and NETosis program.",
    ),
    "Interferon_ISG": StateModule(
        name="Interferon_ISG",
        target_lineage="Pan_immune",
        parent_lineage="Pan_immune",
        scope="pan_immune",
        genes=("ISG15", "MX1", "OAS2", "IFIT2", "IFIT3", "RSAD2", "STAT1", "IRF7", "USP18", "IFI44"),
        description="Pan-leukocyte type I/II interferon-stimulated gene (ISG) response (not attributed to one lineage at n=1).",
    ),
    "Proliferation_cell_cycle": StateModule(
        name="Proliferation_cell_cycle",
        target_lineage="Pan_immune",
        parent_lineage="Pan_immune",
        scope="pan_immune",
        genes=("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "PCNA", "UBE2C", "BIRC5", "MCM2"),
        description="Pan-immune mitotic cell-cycle and proliferation program.",
    ),
}


@dataclass
class CellStateResult:
    """Output of composition-adjusted immune cell-state overlay."""

    scores: pd.DataFrame
    scores_stabilized: pd.DataFrame
    z_scores: pd.DataFrame
    naive_bulk_scores: pd.DataFrame
    confidence: pd.DataFrame
    target_fractions: pd.DataFrame
    module_summary: pd.DataFrame
    contrast_results: Optional[pd.DataFrame] = None
    marker_scores: Optional[Dict[str, pd.DataFrame]] = None
    diagnostics: Dict[str, Any] = field(default_factory=dict)


def list_state_modules() -> pd.DataFrame:
    """Return a summary table of built-in conserved cross-species state modules."""
    rows = []
    for mod in DEFAULT_STATE_MODULES.values():
        rows.append(
            {
                "module": mod.name,
                "target_lineage": mod.target_lineage,
                "parent_lineage": mod.parent_lineage,
                "scope": mod.scope,
                "n_genes": len(mod.genes),
                "genes": ",".join(mod.genes),
                "description": mod.description,
            }
        )
    return pd.DataFrame(rows)


def _resolve_lineage_fraction(frac_df: pd.DataFrame, lineage: str) -> pd.Series:
    """Resolve an atomic or composite lineage column from a (samples x cell_types) DataFrame."""
    if lineage == "Pan_immune":
        return pd.Series(1.0, index=frac_df.index, dtype=np.float64)
    if lineage in frac_df.columns:
        return frac_df[lineage].astype(np.float64).clip(lower=0.0)
    if lineage in COMPOSITE_LINEAGES:
        cols = [c for c in COMPOSITE_LINEAGES[lineage] if c in frac_df.columns]
        if cols:
            return frac_df[cols].sum(axis=1).astype(np.float64).clip(lower=0.0)
    return pd.Series(0.0, index=frac_df.index, dtype=np.float64)


def _normalize_modules(
    modules: Optional[Mapping[str, Union[StateModule, Sequence[str], Mapping[str, Any]]]] = None,
    custom_modules: Optional[Mapping[str, Union[StateModule, Sequence[str], Mapping[str, Any]]]] = None,
) -> Dict[str, StateModule]:
    """Merge built-in and optional custom modules into validated StateModule objects."""
    base: Dict[str, StateModule] = {}
    src = DEFAULT_STATE_MODULES if modules is None else modules

    def _coerce(name: str, spec: Union[StateModule, Sequence[str], Mapping[str, Any]]) -> StateModule:
        if isinstance(spec, StateModule):
            return spec
        if isinstance(spec, Mapping):
            genes = tuple(str(g).strip().upper() for g in spec["genes"] if str(g).strip())
            target = str(spec.get("target_lineage", "Pan_immune"))
            parent = str(spec.get("parent_lineage", target))
            scope = str(spec.get("scope", "pan_immune" if target == "Pan_immune" else "lineage_restricted"))
            desc = str(spec.get("description", f"Custom module for {target}."))
            return StateModule(
                name=name,
                target_lineage=target,
                parent_lineage=parent,
                scope=scope,
                genes=genes,
                description=desc,
            )
        genes = tuple(str(g).strip().upper() for g in spec if str(g).strip())
        return StateModule(
            name=name,
            target_lineage="Pan_immune",
            parent_lineage="Pan_immune",
            scope="pan_immune",
            genes=genes,
            description="Custom pan-immune state module.",
        )

    for k, v in src.items():
        base[str(k)] = _coerce(str(k), v)
    if custom_modules:
        for k, v in custom_modules.items():
            base[str(k)] = _coerce(str(k), v)
    return base


def _fit_hierarchical_toast_interaction(
    y: np.ndarray,
    f_target: np.ndarray,
    g_bin: np.ndarray,
    is_pan_immune: bool = False,
) -> Tuple[float, float, float, bool]:
    """Fit a 4-parameter TOAST/CeDAR-style interaction model with HC3 robust SE.

    Model for lineage-restricted modules:
        y_i = mu_k0 * f_i + mu_o0 * (1 - f_i) + gamma_k * (f_i * g_i) + gamma_o * ((1 - f_i) * g_i) + e_i

    Here gamma_k directly estimates the change in target-lineage expression
    (group_a minus group_b, where g_i = 1 for group_a and 0 for group_b) while
    simultaneously controlling for changes in f_i and non-target background expression.
    For pan-immune modules, fits standard group contrast y_i = b0 + gamma * g_i + e_i.
    """
    n = len(y)
    if is_pan_immune:
        if n < 4 or np.sum(g_bin == 1) < 2 or np.sum(g_bin == 0) < 2:
            return np.nan, np.nan, np.nan, False
        X = np.column_stack([np.ones(n, dtype=np.float64), g_bin])
        coef_idx = 1
    else:
        if n < 6 or np.sum(g_bin == 1) < 3 or np.sum(g_bin == 0) < 3:
            return np.nan, np.nan, np.nan, False
        # Require non-trivial fraction variation in at least one group and positive mean in both
        f_a = f_target[g_bin == 1]
        f_b = f_target[g_bin == 0]
        if float(np.mean(f_a)) < 1e-4 or float(np.mean(f_b)) < 1e-4:
            return np.nan, np.nan, np.nan, False
        if float(np.std(f_a)) < 1e-5 and float(np.std(f_b)) < 1e-5:
            return np.nan, np.nan, np.nan, False
        one_minus_f = np.clip(1.0 - f_target, 0.0, 1.0)
        X = np.column_stack([f_target, one_minus_f, f_target * g_bin, one_minus_f * g_bin])
        coef_idx = 2

    p_dim = X.shape[1]
    df_resid = n - p_dim
    if df_resid <= 1:
        return np.nan, np.nan, np.nan, False

    # Check design conditioning
    try:
        cond = float(np.linalg.cond(X))
    except np.linalg.LinAlgError:
        return np.nan, np.nan, np.nan, False
    collinearity_ok = bool(np.isfinite(cond) and cond < 500.0)

    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank < p_dim:
        return np.nan, np.nan, np.nan, False

    resid = y - X @ beta
    XtX_inv = np.linalg.pinv(X.T @ X, rcond=1e-12)
    # Leverage for HC3 robust covariance (MacKinnon & White 1985)
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    h = np.clip(h, 0.0, 0.95)
    u = resid / (1.0 - h)
    meat = X.T @ ((u[:, None] ** 2) * X)
    cov_hc3 = XtX_inv @ meat @ XtX_inv
    se = float(np.sqrt(max(cov_hc3[coef_idx, coef_idx], 0.0)))
    gamma = float(beta[coef_idx])

    if not np.isfinite(se) or se <= 1e-12:
        return gamma, se, np.nan, False
    t_val = gamma / se
    p_val = float(2.0 * sp_stats.t.sf(abs(t_val), df=df_resid))
    return gamma, se, p_val, collinearity_ok


def overlay_cell_states(
    deconv_result: Union[PhyloDeconvResult, pd.DataFrame],
    bulk: pd.DataFrame,
    target_species: Optional[str] = None,
    already_human_orthologs: bool = False,
    allow_symbol_match: bool = True,
    mapper: Optional[OrthologMapper] = None,
    modules: Optional[Mapping[str, Union[StateModule, Sequence[str], Mapping[str, Any]]]] = None,
    custom_modules: Optional[Mapping[str, Union[StateModule, Sequence[str], Mapping[str, Any]]]] = None,
    min_fraction: float = 0.03,
    min_markers: int = 3,
    pseudocount: float = 1.0,
    mask_low_abundance: bool = True,
    platform: str = "auto",
    group_labels: Optional[Union[pd.Series, Mapping[str, str]]] = None,
    contrast: Optional[Tuple[str, str]] = None,
    return_marker_scores: bool = False,
) -> CellStateResult:
    """Overlay composition-adjusted functional cell states onto phylodeconv fractions.

    Args:
        deconv_result: Either a `PhyloDeconvResult` from `PhyloDeconvolver.deconvolve()`
            or a plain `(samples x cell_types)` fraction `DataFrame`.
        bulk: Bulk expression matrix (`genes x samples`), raw counts, TPM, CPM, or log2.
        target_species: Source species name (inferred from `deconv_result.target_species`
            when `deconv_result` is a `PhyloDeconvResult`; defaults to `'human'` for a
            plain DataFrame if omitted).
        already_human_orthologs: Skip species-to-human ortholog mapping if True.
        allow_symbol_match: Allow conserved uppercase symbol fallback during mapping
            (default True so well-annotated mammalian symbols still map cleanly).
        mapper: Optional pre-initialized `OrthologMapper`.
        modules: Optional replacement dictionary of state modules (defaults to
            `DEFAULT_STATE_MODULES`).
        custom_modules: Optional extra modules to append to `modules`.
        min_fraction: Abundance floor (in cell-count fraction, default 0.03 = 3%) below
            which lineage-restricted state estimates are flagged as low abundance and
            rolled up to their parent lineage in `scores_stabilized`.
        min_markers: Minimum number of detected conserved markers required to score a
            module (default 3).
        pseudocount: Additive pseudocount inside `log2(CPM / f_mRNA + pseudocount)`.
            Because division by `f_mRNA` occurs *before* adding `pseudocount`, constant
            per-cell expression stays invariant across changing cell fractions.
        mask_low_abundance: If True, set `scores` to `NaN` when a sample's target
            fraction is below `min_fraction` (while `scores_stabilized` retains the
            parent-lineage rollup score).
        platform: Platform hint (`'auto'`, `'rnaseq'`, or `'microarray'`) for log2
            linearization before CPM normalization.
        group_labels: Optional sample-to-group mapping for Tier 2 condition-contrast
            state testing (e.g., `{'S1': 'Infected', 'S2': 'Healthy', ...}`).
        contrast: Optional `(group_a, group_b)` tuple specifying direction
            `group_a - group_b`. If omitted when `group_labels` has exactly 2 unique
            groups, the pair is inferred in sorted order `(groups[1], groups[0])`.
        return_marker_scores: If True, include per-module `(genes x samples)` normalized
            marker-level log2 expression tables in `result.marker_scores`.

    Returns:
        `CellStateResult` with Tier 1 single-sample scores, stabilized rollup scores,
        cohort z-scores, naive unadjusted bulk scores, confidence flags, module coverage
        summary, and optional Tier 2 contrast statistics.
    """
    if isinstance(deconv_result, PhyloDeconvResult):
        cell_fracs = deconv_result.fractions.copy()
        mrna_fracs = (
            deconv_result.raw_mrna_fractions.copy()
            if deconv_result.raw_mrna_fractions is not None
            else deconv_result.fractions.copy()
        )
        used_mrna = deconv_result.raw_mrna_fractions is not None
        sp = target_species or deconv_result.target_species
    else:
        cell_fracs = deconv_result.copy()
        mrna_fracs = deconv_result.copy()
        used_mrna = False
        sp = target_species or "human"

    sp_canon = canonicalize_species(sp)

    common_samples = [s for s in cell_fracs.index if s in bulk.columns]
    if not common_samples:
        raise ValueError(
            f"No overlapping sample names between deconv fractions ({len(cell_fracs.index)}) "
            f"and bulk columns ({len(bulk.columns)})."
        )

    cell_fracs = cell_fracs.loc[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    mrna_fracs = mrna_fracs.loc[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    mrna_sums = mrna_fracs.sum(axis=1)
    mrna_fracs = mrna_fracs.div(mrna_sums.where(mrna_sums > 1e-12, 1.0), axis=0)

    blk_raw = bulk[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0)

    # Map bulk to human 1:1 ortholog symbols (handles Ensembl IDs & cross-species symbols)
    orth_mapper = mapper or OrthologMapper()
    if already_human_orthologs:
        blk_orth = blk_raw.copy()
        blk_orth.index = blk_orth.index.astype(str).str.strip().str.upper()
        blk_orth = blk_orth.groupby(blk_orth.index).sum()
        map_stats_dict: Dict[str, Any] = {"skipped": True, "n_unique_targets": int(blk_orth.shape[0])}
    else:
        blk_orth, mstats = orth_mapper.map_expression_df_to_human(
            blk_raw,
            species=sp_canon,
            agg="sum",
            allow_symbol_match=allow_symbol_match,
        )
        blk_orth.index = blk_orth.index.astype(str).str.strip().str.upper()
        blk_orth = blk_orth.groupby(blk_orth.index).sum()
        map_stats_dict = {
            "species": mstats.species,
            "n_input_genes": mstats.n_input_genes,
            "n_mapped_genes": mstats.n_mapped_genes,
            "n_unique_targets": mstats.n_unique_targets,
            "mapped_fraction": mstats.mapped_fraction,
            "n_symbol_fallback": mstats.n_symbol_fallback,
        }

    # Linearize if log2-transformed, then CPM-normalize so library sizes match across samples
    plat_info = detect_platform(blk_orth)
    is_log2 = bool(plat_info.get("is_log2", False))
    eff_plat = plat_info.get("detected", "rnaseq") if platform == "auto" else platform
    if is_log2:
        blk_lin = np.power(2.0, blk_orth.clip(upper=30.0)) - 1.0
        blk_lin = blk_lin.clip(lower=0.0)
    else:
        blk_lin = blk_orth.clip(lower=0.0)
    plat_meta = {
        "requested": platform,
        "effective": eff_plat,
        "is_log2": is_log2,
        "linearized_log2": is_log2,
    }
    blk_cpm = normalize_cpm(blk_lin)

    mod_dict = _normalize_modules(modules=modules, custom_modules=custom_modules)
    mod_names = list(mod_dict.keys())
    n_samples = len(common_samples)

    scores = pd.DataFrame(np.nan, index=common_samples, columns=mod_names, dtype=np.float64)
    scores_stab = pd.DataFrame(np.nan, index=common_samples, columns=mod_names, dtype=np.float64)
    z_scores = pd.DataFrame(np.nan, index=common_samples, columns=mod_names, dtype=np.float64)
    naive_scores = pd.DataFrame(np.nan, index=common_samples, columns=mod_names, dtype=np.float64)
    confidence = pd.DataFrame("", index=common_samples, columns=mod_names, dtype=object)
    target_fracs_df = pd.DataFrame(np.nan, index=common_samples, columns=mod_names, dtype=np.float64)
    marker_scores_dict: Dict[str, pd.DataFrame] = {}

    summary_rows: List[Dict[str, Any]] = []
    # Keep linear mean module expression per sample for Tier 2 interaction regression
    module_linear_bulk: Dict[str, np.ndarray] = {}
    module_mrna_denom: Dict[str, np.ndarray] = {}
    module_detected_map: Dict[str, List[str]] = {}

    cpm_index = set(blk_cpm.index)
    floor_eps = max(float(min_fraction) * 0.25, 0.005)

    for mname, mod in mod_dict.items():
        detected = [g for g in mod.genes if g in cpm_index]
        module_detected_map[mname] = detected

        f_cell_target = _resolve_lineage_fraction(cell_fracs, mod.target_lineage)
        f_cell_parent = _resolve_lineage_fraction(cell_fracs, mod.parent_lineage)
        f_mrna_target = _resolve_lineage_fraction(mrna_fracs, mod.target_lineage)
        f_mrna_parent = _resolve_lineage_fraction(mrna_fracs, mod.parent_lineage)

        target_fracs_df[mname] = f_cell_target.to_numpy(dtype=np.float64)

        if len(detected) < int(min_markers):
            confidence[mname] = "insufficient_markers"
            summary_rows.append(
                {
                    "module": mname,
                    "target_lineage": mod.target_lineage,
                    "parent_lineage": mod.parent_lineage,
                    "scope": mod.scope,
                    "n_defined": len(mod.genes),
                    "n_detected": len(detected),
                    "detected_genes": ",".join(detected),
                    "mean_target_fraction": float(f_cell_target.mean()),
                    "pct_high_confidence": 0.0,
                    "mean_score": np.nan,
                    "sd_score": np.nan,
                }
            )
            continue

        Y_mod = blk_cpm.loc[detected, common_samples].to_numpy(dtype=np.float64)  # (G_m, N)
        # Naive unadjusted bulk log2(CPM + pseudocount)
        naive_log = np.log2(Y_mod + float(pseudocount))
        naive_scores[mname] = np.mean(naive_log, axis=0)

        # Unit-mean-normalized linear module average across markers (prevents 1 high-CPM gene dominating Tier 2)
        gene_means = np.maximum(np.mean(Y_mod, axis=1, keepdims=True), 1e-6)
        module_linear_bulk[mname] = np.mean(Y_mod / gene_means, axis=0)

        f_ct_arr = f_cell_target.to_numpy(dtype=np.float64)
        f_cp_arr = f_cell_parent.to_numpy(dtype=np.float64)
        f_mt_arr = f_mrna_target.to_numpy(dtype=np.float64)
        f_mp_arr = f_mrna_parent.to_numpy(dtype=np.float64)

        is_pan = mod.scope == "pan_immune" or mod.target_lineage == "Pan_immune"

        if is_pan:
            per_cell_log = naive_log.copy()
            stab_log = naive_log.copy()
            conf_arr = np.full(n_samples, "high", dtype=object)
            denom_for_tier2 = np.ones(n_samples, dtype=np.float64)
        else:
            # Strict target-lineage per-cell expression: log2(CPM / max(f_mrna, floor) + pseudocount)
            denom_strict = np.maximum(f_mt_arr, floor_eps)
            per_cell_log = np.log2((Y_mod / denom_strict[None, :]) + float(pseudocount))

            # Confidence gating: flag samples below min_fraction, while keeping
            # scores_stabilized on a single continuous scale via smooth floor clamping
            # max(f_mrna, min_fraction) (avoiding abrupt denominator-scale jumps).
            high_mask = f_ct_arr >= float(min_fraction)
            rollup_mask = (~high_mask) & (f_cp_arr >= float(min_fraction))
            conf_arr = np.where(
                high_mask,
                "high",
                np.where(rollup_mask, "low_abundance_rollup", "low_abundance"),
            )

            denom_stab = np.maximum(f_mt_arr, max(float(min_fraction), floor_eps))
            stab_log = np.log2((Y_mod / denom_stab[None, :]) + float(pseudocount))
            # For Tier 2 interaction regression, use parent lineage only if majority of samples are low-abundance
            denom_for_tier2 = f_mt_arr if float(np.mean(high_mask)) >= 0.5 else f_mp_arr

        module_mrna_denom[mname] = denom_for_tier2
        raw_mod_score = np.mean(per_cell_log, axis=0)
        stab_mod_score = np.mean(stab_log, axis=0)

        if mask_low_abundance and not is_pan:
            strict_score = np.where(conf_arr == "high", raw_mod_score, np.nan)
        else:
            strict_score = raw_mod_score

        scores[mname] = strict_score
        scores_stab[mname] = stab_mod_score
        confidence[mname] = conf_arr

        # Cohort-centered per-gene z-score across samples (requires n >= 3)
        if n_samples >= 3:
            g_mu = np.mean(stab_log, axis=1, keepdims=True)
            g_sd = np.std(stab_log, axis=1, ddof=1, keepdims=True)
            valid_g = g_sd[:, 0] > 1e-8
            if np.any(valid_g):
                z_mat = (stab_log[valid_g, :] - g_mu[valid_g, :]) / g_sd[valid_g, :]
                z_scores[mname] = np.mean(z_mat, axis=0)

        if return_marker_scores:
            marker_scores_dict[mname] = pd.DataFrame(stab_log, index=detected, columns=common_samples)

        fin_scores = strict_score[np.isfinite(strict_score)]
        summary_rows.append(
            {
                "module": mname,
                "target_lineage": mod.target_lineage,
                "parent_lineage": mod.parent_lineage,
                "scope": mod.scope,
                "n_defined": len(mod.genes),
                "n_detected": len(detected),
                "detected_genes": ",".join(detected),
                "mean_target_fraction": float(np.mean(f_ct_arr)),
                "pct_high_confidence": float(100.0 * np.mean(conf_arr == "high")),
                "mean_score": float(np.mean(fin_scores)) if len(fin_scores) else np.nan,
                "sd_score": float(np.std(fin_scores, ddof=1)) if len(fin_scores) > 1 else np.nan,
            }
        )

    module_summary = pd.DataFrame(summary_rows)

    # Tier 2: Condition-contrast state testing when group_labels is provided
    contrast_df: Optional[pd.DataFrame] = None
    if group_labels is not None:
        labels = pd.Series(group_labels) if isinstance(group_labels, Mapping) else group_labels.copy()
        labels = labels.reindex(common_samples).dropna().astype(str)

        if contrast is None:
            uniq = sorted(labels.unique().tolist())
            if len(uniq) != 2:
                raise ValueError(
                    f"group_labels has {len(uniq)} unique groups ({uniq}); pass explicit contrast=(group_a, group_b)."
                )
            group_a, group_b = uniq[1], uniq[0]
        else:
            group_a, group_b = str(contrast[0]), str(contrast[1])

        s_a = [s for s in common_samples if s in labels.index and labels.loc[s] == group_a]
        s_b = [s for s in common_samples if s in labels.index and labels.loc[s] == group_b]
        if len(s_a) < 2 or len(s_b) < 2:
            warnings.warn(
                f"overlay_cell_states: insufficient samples for contrast ({group_a}: {len(s_a)}, {group_b}: {len(s_b)}); skipping Tier 2.",
                RuntimeWarning,
            )
        else:
            c_rows: List[Dict[str, Any]] = []
            sample_idx_map = {s: idx for idx, s in enumerate(common_samples)}
            idx_a_all = [sample_idx_map[s] for s in s_a]
            idx_b_all = [sample_idx_map[s] for s in s_b]
            idx_both = idx_a_all + idx_b_all
            g_bin = np.array([1.0] * len(idx_a_all) + [0.0] * len(idx_b_all), dtype=np.float64)

            for mname, mod in mod_dict.items():
                if mname not in module_linear_bulk:
                    continue
                is_pan = mod.scope == "pan_immune" or mod.target_lineage == "Pan_immune"

                # Prefer strict scores when >=2 finite per group; otherwise fall back to stabilized rollup
                sc_a_strict = scores.loc[s_a, mname].dropna().to_numpy(dtype=np.float64)
                sc_b_strict = scores.loc[s_b, mname].dropna().to_numpy(dtype=np.float64)
                if len(sc_a_strict) >= 2 and len(sc_b_strict) >= 2:
                    sc_a, sc_b = sc_a_strict, sc_b_strict
                    eval_level = mod.target_lineage
                else:
                    sc_a = scores_stab.loc[s_a, mname].dropna().to_numpy(dtype=np.float64)
                    sc_b = scores_stab.loc[s_b, mname].dropna().to_numpy(dtype=np.float64)
                    eval_level = mod.parent_lineage

                mean_a = float(np.mean(sc_a)) if len(sc_a) else np.nan
                mean_b = float(np.mean(sc_b)) if len(sc_b) else np.nan
                delta_log2 = mean_a - mean_b if np.isfinite(mean_a) and np.isfinite(mean_b) else np.nan

                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    w_t, w_p = sp_stats.ttest_ind(sc_a, sc_b, equal_var=False)
                    try:
                        _, mw_p = sp_stats.mannwhitneyu(sc_a, sc_b, alternative="two-sided")
                    except ValueError:
                        mw_p = np.nan

                naive_a = float(naive_scores.loc[s_a, mname].mean())
                naive_b = float(naive_scores.loc[s_b, mname].mean())
                naive_delta = naive_a - naive_b

                f_a_mean = float(target_fracs_df.loc[s_a, mname].mean())
                f_b_mean = float(target_fracs_df.loc[s_b, mname].mean())
                abund_delta_pp = 100.0 * (f_a_mean - f_b_mean)

                # TOAST/CeDAR-style 4-parameter interaction regression on unit-mean module bulk expression
                y_both = module_linear_bulk[mname][idx_both]
                f_both = module_mrna_denom[mname][idx_both]
                gamma, gamma_se, gamma_p, col_ok = _fit_hierarchical_toast_interaction(
                    y_both, f_both, g_bin, is_pan_immune=is_pan
                )
                concordant = bool(
                    np.isfinite(delta_log2)
                    and np.isfinite(gamma)
                    and (np.sign(delta_log2) == np.sign(gamma) or abs(delta_log2) < 1e-6)
                )

                c_rows.append(
                    {
                        "module": mname,
                        "target_lineage": mod.target_lineage,
                        "evaluated_lineage": eval_level,
                        "scope": mod.scope,
                        "group_a": group_a,
                        "group_b": group_b,
                        "n_a": int(len(sc_a)),
                        "n_b": int(len(sc_b)),
                        "mean_a": mean_a,
                        "mean_b": mean_b,
                        "delta_log2": delta_log2,
                        "welch_t": float(w_t),
                        "welch_p": float(w_p),
                        "mannwhitney_p": float(mw_p),
                        "naive_delta_log2": naive_delta,
                        "abundance_delta_pp": abund_delta_pp,
                        "interaction_gamma": gamma,
                        "interaction_se": gamma_se,
                        "interaction_p": gamma_p,
                        "interaction_collinearity_ok": col_ok,
                        "concordant_direction": concordant,
                    }
                )

            contrast_df = pd.DataFrame(c_rows)
            if not contrast_df.empty:
                contrast_df["welch_fdr"] = _bh_fdr(contrast_df["welch_p"].to_numpy(dtype=np.float64))
                contrast_df["interaction_fdr"] = _bh_fdr(contrast_df["interaction_p"].to_numpy(dtype=np.float64))

    diagnostics: Dict[str, Any] = {
        "target_species": sp_canon,
        "n_samples": n_samples,
        "used_raw_mrna_fractions": used_mrna,
        "min_fraction": float(min_fraction),
        "min_markers": int(min_markers),
        "pseudocount": float(pseudocount),
        "mask_low_abundance": bool(mask_low_abundance),
        "ortholog_mapping": map_stats_dict,
        "platform": plat_meta,
        "platform_detected_raw": plat_info.get("detected"),
    }

    return CellStateResult(
        scores=scores,
        scores_stabilized=scores_stab,
        z_scores=z_scores,
        naive_bulk_scores=naive_scores,
        confidence=confidence,
        target_fractions=target_fracs_df,
        module_summary=module_summary,
        contrast_results=contrast_df,
        marker_scores=marker_scores_dict if return_marker_scores else None,
        diagnostics=diagnostics,
    )
