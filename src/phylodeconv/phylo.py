"""Phylogeny-aware cross-species immune deconvolution engine."""

from __future__ import annotations

import copy
import math
import warnings
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from .batch import BatchCorrector, _call_deconvolver
from .deconv import (
    DEFAULT_LEUKOCYTE_CELL_SIZE_FACTORS,
    DeconvResult,
    NuSVRDeconvolver,
    apply_cell_size_scaling,
    apply_signature_spike_cap,
    preprocess_for_platform,
    refine_to_fine_resolution,
    resolve_cell_size_factors,
)
from .orthologs import OrthologMapper, canonicalize_species

# TimeTree-calibrated median divergence times (Millions of Years Ago, Mya)
# Sources: Kumar et al. TimeTree 5 (Mol Biol Evol 2022) — standard vertebrate crown divergence times
SPECIES_DIVERGENCE_MYA: Dict[str, Dict[str, float]] = {
    "cattle":     {"cattle": 0.0,   "goat": 25.0,  "sheep": 25.0,  "swine": 62.0,  "horse": 78.0,  "dog": 78.0,  "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "goat":       {"cattle": 25.0,  "goat": 0.0,   "sheep": 10.0,  "swine": 62.0,  "horse": 78.0,  "dog": 78.0,  "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "sheep":      {"cattle": 25.0,  "goat": 10.0,  "sheep": 0.0,   "swine": 62.0,  "horse": 78.0,  "dog": 78.0,  "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "swine":      {"cattle": 62.0,  "goat": 62.0,  "sheep": 62.0,  "swine": 0.0,   "horse": 78.0,  "dog": 78.0,  "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "horse":      {"cattle": 78.0,  "goat": 78.0,  "sheep": 78.0,  "swine": 78.0,  "horse": 0.0,   "dog": 74.0,  "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "dog":        {"cattle": 78.0,  "goat": 78.0,  "sheep": 78.0,  "swine": 78.0,  "horse": 74.0,  "dog": 0.0,   "human": 94.0,  "mouse": 94.0,  "hamster": 94.0,  "guinea_pig": 94.0,  "chicken": 319.0},
    "human":      {"cattle": 94.0,  "goat": 94.0,  "sheep": 94.0,  "swine": 94.0,  "horse": 94.0,  "dog": 94.0,  "human": 0.0,   "mouse": 87.0,  "hamster": 87.0,  "guinea_pig": 87.0,  "chicken": 319.0},
    "mouse":      {"cattle": 94.0,  "goat": 94.0,  "sheep": 94.0,  "swine": 94.0,  "horse": 94.0,  "dog": 94.0,  "human": 87.0,  "mouse": 0.0,   "hamster": 28.0,  "guinea_pig": 66.0,  "chicken": 319.0},
    "hamster":    {"cattle": 94.0,  "goat": 94.0,  "sheep": 94.0,  "swine": 94.0,  "horse": 94.0,  "dog": 94.0,  "human": 87.0,  "mouse": 28.0,  "hamster": 0.0,   "guinea_pig": 66.0,  "chicken": 319.0},
    "guinea_pig": {"cattle": 94.0,  "goat": 94.0,  "sheep": 94.0,  "swine": 94.0,  "horse": 94.0,  "dog": 94.0,  "human": 87.0,  "mouse": 66.0,  "hamster": 66.0,  "guinea_pig": 0.0,   "chicken": 319.0},
    "chicken":    {"cattle": 319.0, "goat": 319.0, "sheep": 319.0, "swine": 319.0, "horse": 319.0, "dog": 319.0, "human": 319.0, "mouse": 319.0, "hamster": 319.0, "guinea_pig": 319.0, "chicken": 0.0},
}

DEFAULT_PARENT_LINEAGE: Dict[str, str] = {
    "B_cell": "B_lineage",
    "Plasma": "B_lineage",
    "CD4_T": "T_cell",
    "CD8_T": "T_cell",
    "gd_T": "T_cell",
    "Monocyte": "Myeloid",
    "Granulocyte": "Myeloid",
    "DC": "DC",
    "NK": "NK",
    "Thrombocyte": "Thrombocyte",
    "unknown": "unknown",
}

# 15 conserved granulocyte-exclusive orthologs derived from bundled reference signatures
# (Granulocyte >= 50 CPM and >= 5x every other lineage in >= 2 mammalian donor species)
CONSERVED_GRANULOCYTE_GATE_MARKERS: Tuple[str, ...] = (
    "CCR1",
    "CD24",
    "CRISPLD2",
    "CSF1",
    "CSF3R",
    "CXCR2",
    "DHRS9",
    "DMXL2",
    "IL1RN",
    "LRG1",
    "MGAM",
    "S100A8",
    "S100A9",
    "SAG",
    "SLC7A11",
)
# Reference-derived upper-quartile (q75) bounds on log2(1 + CPM_1e6[markers]) across
# built-in mammalian whole-blood references (mouse, dog, cattle):
# Non-granulocyte mean q75 = 4.096, 5%-granulocyte mixture mean q75 = 6.901, midpoint = 5.498.
# Using q75 (rather than median) keeps PBMCs at gate ~ 0 while remaining robust when non-human
# annotations map only a subset of the 15 markers (e.g. 8/15 in porcine RNA-seq).
GRANULOCYTE_GATE_LO: float = 5.498
GRANULOCYTE_GATE_HI: float = 6.901
GRANULOCYTE_GATE_FLOOR: float = 0.05


def phylogenetic_distance(species_a: str, species_b: str) -> float:
    """Return calibrated evolutionary divergence time (Mya) between two supported species."""
    a = canonicalize_species(species_a)
    b = canonicalize_species(species_b)
    return float(SPECIES_DIVERGENCE_MYA[a][b])


def phylogenetic_weights(
    target_species: str,
    reference_species: Sequence[str],
    tau_mya: float = 45.0,
    exclude_self: bool = False,
) -> Dict[str, float]:
    """Compute normalized exponential-decay phylogenetic weights w_s proportional to exp(-d_s / tau)."""
    tgt = canonicalize_species(target_species)
    refs = [canonicalize_species(r) for r in reference_species]
    if exclude_self:
        refs = [r for r in refs if r != tgt]
    if not refs:
        raise ValueError("No reference species remain after filtering.")

    if tau_mya is None or not np.isfinite(float(tau_mya)):
        w_unif = 1.0 / len(refs)
        return {r: float(w_unif) for r in refs}

    dists = np.array([phylogenetic_distance(tgt, r) for r in refs], dtype=np.float64)
    raw = np.exp(-(dists - np.min(dists)) / max(float(tau_mya), 1e-6))
    weights = raw / np.sum(raw)
    return {r: float(w) for r, w in zip(refs, weights)}


def compute_granulocyte_gate(
    bulk_orth: pd.DataFrame,
    tissue: str = "auto",
    markers: Sequence[str] = CONSERVED_GRANULOCYTE_GATE_MARKERS,
    gate_lo: float = GRANULOCYTE_GATE_LO,
    gate_hi: float = GRANULOCYTE_GATE_HI,
    gate_floor: float = GRANULOCYTE_GATE_FLOOR,
) -> Tuple[pd.Series, pd.Series, int]:
    """Compute continuous [0, 1] per-sample granulocyte presence gate from conserved ortholog markers.

    Args:
        bulk_orth: Human-ortholog expression matrix (genes x samples, linear scale).
        tissue: 'auto' | 'whole_blood' | 'pbmc' | 'tme'.
        markers: Conserved granulocyte-exclusive ortholog gene symbols.
        gate_lo: Lower ramp bound on median(log2(1 + CPM_1e6[markers])).
        gate_hi: Upper ramp bound on median(log2(1 + CPM_1e6[markers])).
        gate_floor: Floor below which auto-gate snaps to 0.0 to prevent PBMC rebound under cell-size scaling.

    Returns:
        (gate_series, score_series, n_markers_present)
    """
    t = str(tissue).strip().lower()
    if t not in ("auto", "whole_blood", "pbmc", "tme"):
        raise ValueError(f"Unknown tissue '{tissue}'. Choose 'auto', 'whole_blood', 'pbmc', or 'tme'.")

    samples = list(bulk_orth.columns)
    idx_map: Dict[str, str] = {}
    for g in bulk_orth.index.astype(str):
        gu = g.upper()
        if gu not in idx_map:
            idx_map[gu] = g
    present = [idx_map[m.upper()] for m in markers if m.upper() in idx_map]
    n_present = len(present)

    if t == "pbmc":
        return (
            pd.Series(0.0, index=samples, name="granulocyte_gate"),
            pd.Series(np.nan, index=samples, name="granulocyte_gate_score"),
            n_present,
        )
    if t == "whole_blood":
        return (
            pd.Series(1.0, index=samples, name="granulocyte_gate"),
            pd.Series(np.nan, index=samples, name="granulocyte_gate_score"),
            n_present,
        )

    # Fewer than 3 conserved markers (e.g., synthetic toy gene names or tiny targeted panel):
    # leave Granulocyte unconstrained rather than falsely zeroing it.
    if n_present < 3:
        return (
            pd.Series(1.0, index=samples, name="granulocyte_gate"),
            pd.Series(np.nan, index=samples, name="granulocyte_gate_score"),
            n_present,
        )

    num = bulk_orth.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    num = num.clip(lower=0.0)
    col_sums = num.sum(axis=0).to_numpy(dtype=np.float64)
    med_sum = float(np.nanmedian(col_sums)) if col_sums.size else 0.0

    # Normalize to whole-transcriptome 1e6 CPM when matrix is transcriptome-scale;
    # for small signature-only synthetic slices (<2000 genes) already on CPM scale, avoid 10x inflation.
    if bulk_orth.shape[0] >= 2000 or med_sum <= 1e3 or med_sum >= 5e5:
        scale = np.where(col_sums > 1e-12, 1e6 / np.maximum(col_sums, 1e-12), 0.0)
        mat_present = num.loc[present].to_numpy(dtype=np.float64) * scale[None, :]
    else:
        mat_present = num.loc[present].to_numpy(dtype=np.float64)

    log_vals = np.log2(np.maximum(mat_present, 0.0) + 1.0)
    scores = np.nanpercentile(log_vals, 75, axis=0)
    denom = max(float(gate_hi) - float(gate_lo), 1e-6)
    raw_gate = np.clip((scores - float(gate_lo)) / denom, 0.0, 1.0)
    gated = np.where(raw_gate < float(gate_floor), 0.0, raw_gate)
    return (
        pd.Series(gated, index=samples, name="granulocyte_gate"),
        pd.Series(scores, index=samples, name="granulocyte_gate_score"),
        n_present,
    )


def _apply_granulocyte_gate_mrna(
    mrna_fracs: pd.DataFrame,
    gate: pd.Series,
) -> pd.DataFrame:
    """Apply continuous per-sample granulocyte gate in mRNA space, conserving Myeloid mass."""
    if "Granulocyte" not in mrna_fracs.columns:
        return mrna_fracs.copy()

    df = mrna_fracs.copy()
    g = gate.reindex(df.index).fillna(1.0).to_numpy(dtype=np.float64)
    g = np.clip(g, 0.0, 1.0)
    if np.allclose(g, 1.0):
        return df

    gran_old = df["Granulocyte"].to_numpy(dtype=np.float64)
    gran_new = gran_old * g
    excess = gran_old - gran_new
    df["Granulocyte"] = gran_new

    if "Monocyte" in df.columns:
        df["Monocyte"] = df["Monocyte"].to_numpy(dtype=np.float64) + excess
    else:
        other_known = [c for c in df.columns if c not in ("Granulocyte", "unknown")]
        if other_known:
            o_mat = df[other_known].to_numpy(dtype=np.float64)
            o_sum = o_mat.sum(axis=1, keepdims=True)
            add = np.where(
                o_sum > 1e-12,
                (o_mat / np.maximum(o_sum, 1e-12)) * excess[:, None],
                excess[:, None] / len(other_known),
            )
            df[other_known] = o_mat + add

    return df


_INVERTED_CHECK_CD8 = frozenset({"CD8A", "CD8B", "CD8B1", "CD8B2"})
_INVERTED_CHECK_GDT = frozenset({"TRDC", "TRGC", "TRGC1", "TRGC2", "WC1", "SCART1"})
_INVERTED_CHECK_IG = frozenset({"IGHM", "IGHD", "IGHE", "IGKC", "JCHAIN", "MZB1"})


def _is_gene_inverted_for_peak(gu: str, pk: str, cols: set[str]) -> bool:
    if gu in _INVERTED_CHECK_CD8 and "CD8_T" in cols and pk != "CD8_T":
        return True
    if gu == "CD4" and pk == "Granulocyte":
        return True
    if (gu in _INVERTED_CHECK_GDT or gu.startswith(("TRDV", "TRGV"))) and pk != "gd_T":
        return True
    if (
        gu in _INVERTED_CHECK_IG
        or gu.startswith(("IGHG", "IGHA", "IGLC", "IGLL", "IGHV", "IGKV", "IGLV"))
    ) and pk not in ("B_cell", "Plasma"):
        return True
    return False


def _filter_inverted_cross_species_markers(
    sig: pd.DataFrame,
    ref_sp: str,
    target_sp: str,
    family_members: Optional[Dict[str, List[str]]] = None,
) -> Tuple[pd.DataFrame, List[str]]:
    """Drop genes with known cross-species primary-lineage inversion during transfer.

    For example, porcine NK cells strongly express CD8A (1,144 vs 867 CPM in CD8_T), and
    canine neutrophils strongly express CD4 (2,126 vs 155 CPM in CD4_T). Leaving those
    markers in cross-species transfer distorts target species whose NK/neutrophils differ.
    PANTHER family IDs (`PTHR*`) are untouched unless `family_members` names an inverted gene inside them.
    """
    if ref_sp == target_sp:
        return sig, []
    dropped: List[str] = []
    cols = set(sig.columns)
    for g in sig.index.astype(str):
        gu = g.upper()
        pk = str(sig.loc[g].idxmax())
        if gu.startswith("PTHR"):
            members = (family_members or {}).get(g, [])
            if any(_is_gene_inverted_for_peak(str(m).upper(), pk, cols) for m in members):
                dropped.append(g)
        elif _is_gene_inverted_for_peak(gu, pk, cols):
            dropped.append(g)
    if dropped:
        out = sig.drop(index=dropped)
        out.attrs = dict(sig.attrs)
        return out, dropped
    return sig, []


@dataclass
class PhyloDeconvResult:
    fractions: pd.DataFrame
    species_weights: Dict[str, float]
    per_species_results: Dict[str, DeconvResult]
    target_species: str
    mode: str
    lineage_mode: str = "hierarchical"
    lineage_contributors: Optional[Dict[str, List[str]]] = None
    fractions_sd: Optional[pd.DataFrame] = None
    summary_stats: Optional[pd.DataFrame] = None
    excluded_inverted_markers: Dict[str, List[str]] = field(default_factory=dict)
    raw_mrna_fractions: Optional[pd.DataFrame] = None
    major_fractions: Optional[pd.DataFrame] = None
    fine_fractions: Optional[pd.DataFrame] = None
    diagnostics: Dict[str, Any] = field(default_factory=dict)


def _get_mrna_df(res: DeconvResult) -> pd.DataFrame:
    if getattr(res, "raw_mrna_fractions", None) is not None:
        return res.raw_mrna_fractions
    return res.fractions


def _reconcile_hierarchical(
    per_sp_res: Dict[str, DeconvResult],
    sample_weights: Dict[str, np.ndarray],
    samples: List[str],
    parent_map: Dict[str, str],
    use_raw_mrna: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, List[str]]]:
    """Mass-conserving hierarchical reconciliation across mismatched reference cell-type sets.

    For each parent compartment (e.g., Myeloid = Monocyte + Granulocyte, B_lineage = B_cell + Plasma,
    T_cell = CD4_T + CD8_T + gd_T):
      1. Estimate P(parent) using ALL reference species covering at least one subtype of parent.
      2. Estimate conditional within-parent splits P(ct | parent) strictly from species that
         resolve the subtype (avoiding species that collapsed the missing subtype into a sibling).
      3. Multiply P(parent) * P(ct | parent) so fine fractions remain coherent on the simplex.
    """
    n_samples = len(samples)
    per_sp_df = {
        sp: (_get_mrna_df(res) if use_raw_mrna else res.fractions)
        for sp, res in per_sp_res.items()
    }
    all_cts = sorted(set().union(*(set(df.columns) for df in per_sp_df.values())))
    parents: Dict[str, List[str]] = {}
    for ct in all_cts:
        par = parent_map.get(ct, ct)
        parents.setdefault(par, []).append(ct)

    # 1. Estimate parent compartment masses from all species containing >= 1 child
    parent_names = sorted(parents.keys())
    par_mass = np.zeros((n_samples, len(parent_names)), dtype=np.float64)
    par_den = np.zeros((n_samples, len(parent_names)), dtype=np.float64)

    for p_idx, par in enumerate(parent_names):
        children = parents[par]
        for sp, df in per_sp_df.items():
            present = [c for c in children if c in df.columns]
            if not present:
                continue
            w = sample_weights[sp]
            par_mass[:, p_idx] += df[present].to_numpy(dtype=np.float64).sum(axis=1) * w
            par_den[:, p_idx] += w

    par_frac = np.where(par_den > 1e-12, par_mass / np.maximum(par_den, 1e-12), 0.0)
    par_row_sums = par_frac.sum(axis=1, keepdims=True)
    par_frac = np.where(par_row_sums > 1e-12, par_frac / np.maximum(par_row_sums, 1e-12), 0.0)

    # 2. Estimate within-parent subtype splits strictly from resolving species
    final_cols = all_cts
    out = pd.DataFrame(0.0, index=samples, columns=final_cols)
    out_sd = pd.DataFrame(np.nan, index=samples, columns=final_cols)
    contributors: Dict[str, List[str]] = {ct: [] for ct in final_cols}

    for p_idx, par in enumerate(parent_names):
        children = sorted(parents[par])
        p_vec = par_frac[:, p_idx]
        if len(children) == 1:
            ct = children[0]
            vals_list = []
            w_list = []
            for sp, df in per_sp_df.items():
                if ct in df.columns:
                    contributors[ct].append(sp)
                    vals_list.append(df[ct].to_numpy(dtype=np.float64))
                    w_list.append(sample_weights[sp])
            out[ct] = p_vec
            if len(vals_list) >= 2:
                V = np.vstack(vals_list)
                W = np.vstack(w_list)
                W_norm = W / np.maximum(W.sum(axis=0, keepdims=True), 1e-12)
                mean_v = (V * W_norm).sum(axis=0)
                out_sd[ct] = np.sqrt(np.maximum((W_norm * (V - mean_v) ** 2).sum(axis=0), 0.0))
            continue

        # Species resolving the full set of children for this parent
        full_resolvers = [
            sp for sp, df in per_sp_df.items()
            if all(c in df.columns for c in children)
        ]
        if full_resolvers:
            cond_num = np.zeros((n_samples, len(children)), dtype=np.float64)
            cond_den = np.zeros(n_samples, dtype=np.float64)
            cond_samples = []
            cond_weights = []
            for sp in full_resolvers:
                df = per_sp_df[sp]
                mat = df[children].to_numpy(dtype=np.float64)
                tot = mat.sum(axis=1, keepdims=True)
                cond = np.where(tot > 1e-12, mat / np.maximum(tot, 1e-12), 1.0 / len(children))
                w = sample_weights[sp]
                cond_num += cond * w[:, None]
                cond_den += w
                cond_samples.append(cond)
                cond_weights.append(w)
                for c in children:
                    contributors[c].append(sp)
            cond_mean = cond_num / np.maximum(cond_den[:, None], 1e-12)
            for j, c in enumerate(children):
                out[c] = p_vec * cond_mean[:, j]
                if len(cond_samples) >= 2:
                    V = np.vstack([cs[:, j] for cs in cond_samples])
                    W = np.vstack(cond_weights)
                    W_norm = W / np.maximum(W.sum(axis=0, keepdims=True), 1e-12)
                    mv = (V * W_norm).sum(axis=0)
                    out_sd[c] = p_vec * np.sqrt(np.maximum((W_norm * (V - mv) ** 2).sum(axis=0), 0.0))
        else:
            cond_est = np.zeros((n_samples, len(children)), dtype=np.float64)
            for j, c in enumerate(children):
                resolvers = [
                    sp for sp, df in per_sp_df.items()
                    if c in df.columns and sum(x in df.columns for x in children) >= 2
                ]
                if not resolvers:
                    resolvers = [sp for sp, df in per_sp_df.items() if c in df.columns]
                num = np.zeros(n_samples, dtype=np.float64)
                den = np.zeros(n_samples, dtype=np.float64)
                for sp in resolvers:
                    df = per_sp_df[sp]
                    present = [x for x in children if x in df.columns]
                    tot = df[present].to_numpy(dtype=np.float64).sum(axis=1)
                    frac_in_par = np.where(tot > 1e-12, df[c].to_numpy(dtype=np.float64) / np.maximum(tot, 1e-12), 0.0)
                    w = sample_weights[sp]
                    num += frac_in_par * w
                    den += w
                    contributors[c].append(sp)
                cond_est[:, j] = num / np.maximum(den, 1e-12)
            c_sums = cond_est.sum(axis=1, keepdims=True)
            cond_est = np.where(c_sums > 1e-12, cond_est / np.maximum(c_sums, 1e-12), 1.0 / len(children))
            for j, c in enumerate(children):
                out[c] = p_vec * cond_est[:, j]

    contributors = {ct: sorted(set(sps)) for ct, sps in contributors.items()}
    return out, out_sd, contributors


class PhyloDeconvolver:
    """Phylogeny-aware cross-species deconvolution in human ortholog space.

    Supports three modes:
    - 'nearest': uses the single phylogenetically closest reference species.
    - 'phylo_weighted': combines deconvolved cell-type fractions across multiple reference
      species using inverse-phylogenetic-distance weights (modulated by empirical fit r).
      Recommends `lineage_mode='hierarchical'` (default) to reconcile mismatched cell-type
      sets without subset-averaging bias.
    - 'consensus_signature': constructs a column-normalized, phylogeny-weighted linear
      combination of reference ortholog signature matrices over shared cell types and
      well-represented genes, solving a single deconvolution problem.
    """

    def __init__(
        self,
        ortholog_signatures: Dict[str, pd.DataFrame],
        mapper: Optional[OrthologMapper] = None,
        deconvolver: Optional[Any] = None,
        tau_mya: float = 45.0,
        fit_r_power: float = 1.0,
        batch_mode: str = "auto",
        allow_symbol_match: bool = False,
        exclude_inverted_markers: bool = True,
        parent_lineage_map: Optional[Dict[str, str]] = None,
        feature_weights_by_species: Optional[Dict[str, pd.Series]] = None,
        family_members_by_species: Optional[Dict[str, Dict[str, List[str]]]] = None,
        cross_subject_var_by_species: Optional[Dict[str, pd.DataFrame]] = None,
        normalize_cross_subject_var: bool = True,
        signature_spike_cap_q: Optional[Union[float, str]] = "auto_cross_species",
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "inherit",
    ):
        self.ortholog_signatures = {
            canonicalize_species(sp): sig.copy()
            for sp, sig in ortholog_signatures.items()
        }
        self._mapper = mapper
        self.deconvolver = deconvolver or NuSVRDeconvolver()
        self.batch_corrector = BatchCorrector(deconvolver=self.deconvolver)
        self.tau_mya = np.inf if tau_mya is None else float(tau_mya)
        self.fit_r_power = float(fit_r_power)
        if batch_mode not in ("auto", "none", "b_mode", "s_mode"):
            raise ValueError(f"Unknown batch_mode '{batch_mode}'. Choose 'auto', 'none', 'b_mode', or 's_mode'.")
        self.batch_mode = batch_mode
        self.allow_symbol_match = bool(allow_symbol_match)
        self.exclude_inverted_markers = bool(exclude_inverted_markers)
        self.parent_lineage_map = dict(parent_lineage_map) if parent_lineage_map is not None else dict(DEFAULT_PARENT_LINEAGE)
        self.feature_weights_by_species = (
            {canonicalize_species(k): v for k, v in feature_weights_by_species.items()}
            if feature_weights_by_species is not None
            else {}
        )
        self.family_members_by_species = (
            {canonicalize_species(k): v for k, v in family_members_by_species.items()}
            if family_members_by_species is not None
            else {}
        )
        self.cross_subject_var_by_species = (
            {canonicalize_species(k): v.copy() for k, v in cross_subject_var_by_species.items()}
            if cross_subject_var_by_species is not None
            else {}
        )
        self.normalize_cross_subject_var = bool(normalize_cross_subject_var)
        self.signature_spike_cap_q = signature_spike_cap_q
        self.cell_size_factors = cell_size_factors

    @property
    def mapper(self) -> OrthologMapper:
        if self._mapper is None:
            self._mapper = OrthologMapper()
        return self._mapper

    def _prepare_variance(self, sp: str) -> Optional[pd.DataFrame]:
        vdf = self.cross_subject_var_by_species.get(sp)
        if vdf is None:
            return None
        out = vdf.copy()
        if self.normalize_cross_subject_var:
            vals = out.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
            pos = vals[np.isfinite(vals) & (vals > 0.0)]
            if pos.size > 0:
                med = float(np.median(pos))
                if med > 1e-12:
                    out = out / med
        return out

    def _make_worker_deconvolver(
        self,
        eff_csf: Optional[Union[str, Dict[str, float]]],
        eff_include_unknown: bool,
        eff_tme_mode: bool,
    ) -> Any:
        """Create a side-effect-free shallow copy of the inner solver configured for per-species passes."""
        dec = copy.copy(self.deconvolver)
        if hasattr(dec, "cell_size_factors"):
            dec.cell_size_factors = eff_csf
        if hasattr(dec, "signature_spike_cap_q"):
            dec.signature_spike_cap_q = None  # Handled selectively per species in PhyloDeconvolver
        if hasattr(dec, "resolution"):
            dec.resolution = "major"  # Handled once after cross-species reconciliation
        if hasattr(dec, "platform"):
            dec.platform = "rnaseq"  # Already preprocessed once on bulk_orth
        if hasattr(dec, "include_unknown"):
            dec.include_unknown = bool(eff_include_unknown)
        if hasattr(dec, "tme_mode"):
            dec.tme_mode = bool(eff_tme_mode)
        return dec

    def _run_deconv(
        self,
        bulk_orth: pd.DataFrame,
        sig: pd.DataFrame,
        n_permutations: int,
        eff_batch_mode: str,
        worker_dec: Any,
        feature_weights: Optional[pd.Series] = None,
        cross_subject_var: Optional[pd.DataFrame] = None,
    ) -> DeconvResult:
        extra: Dict[str, Any] = {}
        if feature_weights is not None:
            extra["feature_weights"] = feature_weights
        if cross_subject_var is not None:
            extra["cross_subject_var"] = cross_subject_var
        if eff_batch_mode == "b_mode":
            return BatchCorrector(deconvolver=worker_dec).deconvolve_b_mode(
                bulk_orth, sig, n_permutations=n_permutations, **extra
            )
        if eff_batch_mode == "s_mode":
            return BatchCorrector(deconvolver=worker_dec).deconvolve_s_mode(
                bulk_orth, sig, n_permutations=n_permutations, **extra
            )
        return _call_deconvolver(worker_dec, bulk_orth, sig, n_permutations=n_permutations, **extra)

    def _finalize_reconciled(
        self,
        raw_mrna: pd.DataFrame,
        gate_series: pd.Series,
        eff_csf: Optional[Union[str, Dict[str, float]]],
        bulk_proc: pd.DataFrame,
        resolution: str,
        resolved_platform: str,
        tgt: str,
        diagnostics: Dict[str, Any],
    ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Optional[pd.DataFrame]]:
        """Apply granulocyte gate in mRNA space, convert to cell fractions, and optionally refine to fine17."""
        gated_mrna = _apply_granulocyte_gate_mrna(raw_mrna, gate_series)
        major_fracs = apply_cell_size_scaling(gated_mrna, eff_csf)

        fine_fracs: Optional[pd.DataFrame] = None
        final_fracs = major_fracs
        if resolution == "fine":
            if tgt != "human":
                warnings.warn(
                    f"resolution='fine' uses the human 17-subset reference (GSE107011) in human ortholog space "
                    f"for target species '{tgt}'; child splits reflect conserved human immune markers.",
                    UserWarning,
                )
            fine_fracs, fine_diag = refine_to_fine_resolution(
                bulk_proc,
                major_fracs,
                species="human",
                cell_size_factors=eff_csf,
                platform=resolved_platform,
            )
            diagnostics["fine_refinement"] = fine_diag
            final_fracs = fine_fracs

        return final_fracs, gated_mrna, major_fracs, fine_fracs

    def deconvolve(
        self,
        bulk: pd.DataFrame,
        target_species: str,
        mode: str = "phylo_weighted",
        lineage_mode: Optional[str] = None,
        already_human_orthologs: bool = False,
        exclude_self: bool = False,
        exclude_species: Optional[Sequence[str]] = None,
        n_permutations: int = 0,
        min_species_fraction: float = 0.5,
        tissue: str = "auto",
        platform: str = "auto",
        resolution: str = "major",
        cell_size_factors: Optional[Union[str, Dict[str, float]]] = "inherit",
        signature_spike_cap_q: Optional[Union[float, str]] = "inherit",
        include_unknown: Optional[bool] = None,
        tme_mode: Optional[bool] = None,
    ) -> PhyloDeconvResult:
        if lineage_mode is None:
            eff_lineage_mode = "shared" if mode == "consensus_signature" else "hierarchical"
        else:
            eff_lineage_mode = lineage_mode
        if eff_lineage_mode not in ("hierarchical", "union", "shared"):
            raise ValueError(f"Unknown lineage_mode '{eff_lineage_mode}'. Choose 'hierarchical', 'union', or 'shared'.")
        if resolution not in ("major", "fine"):
            raise ValueError(f"Unknown resolution '{resolution}'. Choose 'major' or 'fine'.")
        if platform not in ("auto", "rnaseq", "microarray"):
            raise ValueError(f"Unknown platform '{platform}'. Choose 'auto', 'rnaseq', or 'microarray'.")

        tgt = canonicalize_species(target_species)
        if already_human_orthologs:
            bulk_orth = bulk.copy()
        else:
            bulk_orth, _ = self.mapper.map_expression_df_to_human(
                bulk,
                species=tgt,
                agg="sum",
                allow_symbol_match=self.allow_symbol_match,
            )

        excluded_set = {canonicalize_species(s) for s in (exclude_species or ())}
        if exclude_self:
            excluded_set.add(tgt)
        ref_list = [sp for sp in self.ortholog_signatures if sp not in excluded_set]
        if not ref_list:
            raise ValueError("No reference species available after filtering.")

        # Resolve effective v0.8.0 controls
        eff_tme_mode = bool(tme_mode) if tme_mode is not None else (
            True if str(tissue).strip().lower() == "tme" else bool(getattr(self.deconvolver, "tme_mode", False))
        )
        if include_unknown is not None:
            eff_include_unknown = bool(include_unknown)
        elif str(tissue).strip().lower() == "tme":
            eff_include_unknown = True
        else:
            eff_include_unknown = bool(getattr(self.deconvolver, "include_unknown", False))

        if cell_size_factors != "inherit":
            eff_csf = cell_size_factors
        elif self.cell_size_factors != "inherit":
            eff_csf = self.cell_size_factors
        else:
            eff_csf = getattr(self.deconvolver, "cell_size_factors", "leukocyte_default")
        # Validate cell_size_factors early
        _ = resolve_cell_size_factors(eff_csf)

        if signature_spike_cap_q != "inherit":
            eff_cap_q = signature_spike_cap_q
        else:
            eff_cap_q = self.signature_spike_cap_q

        # Platform detection & linearization once on bulk_orth
        ref_for_plat = self.ortholog_signatures[ref_list[0]]
        bulk_proc, resolved_platform, plat_diag = preprocess_for_platform(
            bulk_orth, ref_for_plat, platform=platform
        )

        # Resolve effective batch mode ('auto' triggers B-mode on microarray cohorts with >=4 samples)
        if self.batch_mode == "auto":
            eff_batch_mode = "b_mode" if (resolved_platform == "microarray" and bulk_proc.shape[1] >= 4) else "none"
        else:
            eff_batch_mode = self.batch_mode

        # Compute conserved granulocyte presence gate on linearized ortholog bulk
        gate_series, gate_scores, n_gate_markers = compute_granulocyte_gate(bulk_proc, tissue=tissue)
        med_gate = float(np.nanmedian(gate_series.to_numpy(dtype=np.float64))) if len(gate_series) else 0.0

        # Prepare per-reference signature matrices (inverted marker filter + selective cross-species spike cap)
        prep_sigs: Dict[str, pd.DataFrame] = {}
        excluded_markers: Dict[str, List[str]] = {}
        capped_species: List[str] = []
        for sp in ref_list:
            sig = self.ortholog_signatures[sp]
            if self.exclude_inverted_markers:
                sig, dropped = _filter_inverted_cross_species_markers(
                    sig, sp, tgt, family_members=self.family_members_by_species.get(sp)
                )
                if dropped:
                    excluded_markers[sp] = dropped
            apply_q: Optional[float] = None
            if eff_cap_q == "auto_cross_species":
                if med_gate > 0.25 and sp != tgt:
                    apply_q = 0.95
            elif eff_cap_q is not None:
                apply_q = float(eff_cap_q)
            if apply_q is not None:
                sig = apply_signature_spike_cap(sig, apply_q)
                capped_species.append(sp)
            prep_sigs[sp] = sig

        worker_dec = self._make_worker_deconvolver(
            eff_csf=eff_csf,
            eff_include_unknown=eff_include_unknown,
            eff_tme_mode=eff_tme_mode,
        )

        diagnostics: Dict[str, Any] = {
            "tissue": str(tissue).strip().lower(),
            "platform": resolved_platform,
            "platform_details": plat_diag,
            "resolved_batch_mode": eff_batch_mode,
            "granulocyte_gate": gate_series.to_dict(),
            "granulocyte_gate_median": med_gate,
            "granulocyte_gate_n_markers": int(n_gate_markers),
            "granulocyte_gate_score": {
                k: (None if not np.isfinite(v) else float(v)) for k, v in gate_scores.items()
            },
            "spike_cap_policy": eff_cap_q,
            "spike_capped_species": capped_species,
            "cell_size_factors": "leukocyte_default" if eff_csf == "leukocyte_default" else (
                None if eff_csf is None else dict(eff_csf) if isinstance(eff_csf, dict) else str(eff_csf)
            ),
            "resolution": resolution,
            "include_unknown": eff_include_unknown,
            "tme_mode": eff_tme_mode,
        }

        if mode == "nearest":
            ordered_refs = sorted(ref_list, key=lambda r: phylogenetic_distance(tgt, r))
            chosen_sp = None
            chosen_res = None
            last_err: Optional[Exception] = None
            for sp in ordered_refs:
                try:
                    chosen_res = self._run_deconv(
                        bulk_proc,
                        prep_sigs[sp],
                        n_permutations=n_permutations,
                        eff_batch_mode=eff_batch_mode,
                        worker_dec=worker_dec,
                        feature_weights=self.feature_weights_by_species.get(sp),
                        cross_subject_var=self._prepare_variance(sp),
                    )
                    chosen_sp = sp
                    break
                except ValueError as e:
                    if "Insufficient gene overlap" in str(e):
                        warnings.warn(f"Nearest reference '{sp}' skipped: {e}", RuntimeWarning)
                        last_err = e
                        continue
                    raise
            if chosen_sp is None or chosen_res is None:
                raise ValueError(f"No reference species succeeded with sufficient gene overlap ({last_err}).")
            raw_mrna = _get_mrna_df(chosen_res)
            final_fracs, gated_mrna, major_fracs, fine_fracs = self._finalize_reconciled(
                raw_mrna, gate_series, eff_csf, bulk_proc, resolution, resolved_platform, tgt, diagnostics
            )
            contrib = {ct: [chosen_sp] for ct in major_fracs.columns}
            return PhyloDeconvResult(
                fractions=final_fracs,
                species_weights={chosen_sp: 1.0},
                per_species_results={chosen_sp: chosen_res},
                target_species=tgt,
                mode="nearest",
                lineage_mode=eff_lineage_mode,
                lineage_contributors=contrib,
                fractions_sd=pd.DataFrame(0.0, index=major_fracs.index, columns=major_fracs.columns),
                summary_stats=chosen_res.stats.copy(),
                excluded_inverted_markers=excluded_markers,
                raw_mrna_fractions=gated_mrna,
                major_fractions=major_fracs,
                fine_fractions=fine_fracs,
                diagnostics=diagnostics,
            )

        p_weights = phylogenetic_weights(tgt, ref_list, tau_mya=self.tau_mya, exclude_self=False)

        if mode == "phylo_weighted":
            per_sp_res: Dict[str, DeconvResult] = {}
            samples = list(bulk_proc.columns)

            for sp in ref_list:
                try:
                    res = self._run_deconv(
                        bulk_proc,
                        prep_sigs[sp],
                        n_permutations=n_permutations,
                        eff_batch_mode=eff_batch_mode,
                        worker_dec=worker_dec,
                        feature_weights=self.feature_weights_by_species.get(sp),
                        cross_subject_var=self._prepare_variance(sp),
                    )
                except ValueError as e:
                    if "Insufficient gene overlap" in str(e):
                        warnings.warn(f"Reference species '{sp}' skipped due to low gene overlap: {e}", RuntimeWarning)
                        continue
                    raise
                per_sp_res[sp] = res

            if not per_sp_res:
                raise ValueError("No reference species succeeded with sufficient gene overlap.")

            active_refs = list(per_sp_res.keys())
            sample_weights: Dict[str, np.ndarray] = {}
            effective_w: Dict[str, float] = {}
            r_mat = []
            p_mat = []
            w_mat = []

            for sp, res in per_sp_res.items():
                r_col = "raw_pearson_r" if "raw_pearson_r" in res.stats.columns else "pearson_r"
                r_vals = res.stats[r_col].to_numpy(dtype=np.float64)
                r_vec = np.where(np.isfinite(r_vals), np.clip(r_vals, 0.05, 1.0), 0.0)
                sw = p_weights[sp] * (r_vec ** self.fit_r_power)
                sample_weights[sp] = sw
                effective_w[sp] = float(np.nanmean(sw))
                r_mat.append(r_vals)
                p_mat.append(res.stats["p_value"].to_numpy(dtype=np.float64) if "p_value" in res.stats.columns else np.full(len(samples), np.nan))
                w_mat.append(sw)

            R_arr = np.vstack(r_mat)
            W_arr = np.vstack(w_mat)
            W_norm = W_arr / np.maximum(np.nansum(W_arr, axis=0, keepdims=True), 1e-12)
            mean_r = np.nansum(np.where(np.isfinite(R_arr), R_arr, 0.0) * W_norm, axis=0)
            P_arr = np.vstack(p_mat)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med_p = np.nanmedian(P_arr, axis=0)
            fit_r_mat = []
            fit_ok_mat = []
            for sp, res in per_sp_res.items():
                if "fit_r" in res.stats.columns:
                    fit_r_mat.append(res.stats["fit_r"].to_numpy(dtype=np.float64))
                else:
                    fit_r_mat.append(res.stats["pearson_r"].to_numpy(dtype=np.float64))
                if "fit_ok" in res.stats.columns:
                    fit_ok_mat.append(res.stats["fit_ok"].to_numpy(dtype=bool))
                else:
                    fit_ok_mat.append(np.ones(len(samples), dtype=bool))
            FR_arr = np.vstack(fit_r_mat)
            FO_arr = np.vstack(fit_ok_mat)
            mean_fit_r = np.nansum(np.where(np.isfinite(FR_arr), FR_arr, 0.0) * W_norm, axis=0)
            any_fit_ok = np.any(FO_arr, axis=0)
            fit_flags = [
                "ok" if bool(ok) else ("nan" if not np.isfinite(mr) else "low_fit")
                for ok, mr in zip(any_fit_ok, mean_fit_r)
            ]
            summary_stats = pd.DataFrame(
                {
                    "weighted_pearson_r": mean_r,
                    "weighted_fit_r": mean_fit_r,
                    "median_p_value": med_p,
                    "n_active_references": np.sum(np.isfinite(R_arr), axis=0),
                    "fit_ok": any_fit_ok,
                    "fit_flag": fit_flags,
                    "granulocyte_gate": gate_series.reindex(samples).to_numpy(dtype=np.float64),
                },
                index=pd.Index(samples, name="sample"),
            )

            if eff_lineage_mode == "hierarchical":
                raw_mrna, fracs_sd, lineage_contributors = _reconcile_hierarchical(
                    per_sp_res, sample_weights, samples, self.parent_lineage_map, use_raw_mrna=True
                )
            elif eff_lineage_mode == "shared":
                per_sp_mrna = {sp: _get_mrna_df(per_sp_res[sp]) for sp in active_refs}
                target_cts = sorted(
                    set.intersection(*(set(per_sp_mrna[sp].columns) for sp in active_refs))
                )
                if not target_cts:
                    raise ValueError("No shared cell types remain across active reference species.")
                accum = np.zeros((len(samples), len(target_cts)), dtype=np.float64)
                denom = np.zeros((len(samples), 1), dtype=np.float64)
                lineage_contributors = {ct: sorted(active_refs) for ct in target_cts}
                stack = []
                w_stack = []
                for sp in active_refs:
                    mat = per_sp_mrna[sp][target_cts].to_numpy(dtype=np.float64)
                    sw = sample_weights[sp][:, None]
                    accum += mat * sw
                    denom += sw
                    stack.append(mat)
                    w_stack.append(sw)
                f_arr = accum / np.maximum(denom, 1e-12)
                row_sums = f_arr.sum(axis=1, keepdims=True)
                f_arr = f_arr / np.maximum(row_sums, 1e-12)
                raw_mrna = pd.DataFrame(f_arr, index=samples, columns=target_cts)
                if len(stack) >= 2:
                    V = np.stack(stack, axis=0)
                    W = np.stack(w_stack, axis=0)
                    Wn = W / np.maximum(W.sum(axis=0, keepdims=True), 1e-12)
                    mv = (V * Wn).sum(axis=0, keepdims=True)
                    sd_arr = np.sqrt(np.maximum((Wn * (V - mv) ** 2).sum(axis=0), 0.0))
                    fracs_sd = pd.DataFrame(sd_arr, index=samples, columns=target_cts)
                else:
                    fracs_sd = pd.DataFrame(0.0, index=samples, columns=target_cts)
            else:
                warnings.warn(
                    "lineage_mode='union' averages incompatible cell-type subsets and renormalizes, "
                    "which can severely bias lineages absent from some references (e.g., Granulocyte, Plasma). "
                    "Prefer lineage_mode='hierarchical' or 'shared'.",
                    UserWarning,
                )
                per_sp_mrna = {sp: _get_mrna_df(per_sp_res[sp]) for sp in active_refs}
                target_cts = sorted(
                    set().union(*(set(per_sp_mrna[sp].columns) for sp in active_refs))
                )
                accum_df = pd.DataFrame(0.0, index=samples, columns=target_cts)
                denom_df = pd.DataFrame(0.0, index=samples, columns=target_cts)
                lineage_contributors = {ct: [] for ct in target_cts}
                for sp, df in per_sp_mrna.items():
                    sw = sample_weights[sp]
                    for ct in target_cts:
                        if ct in df.columns:
                            accum_df[ct] += df[ct].to_numpy(dtype=np.float64) * sw
                            denom_df[ct] += sw
                            lineage_contributors[ct].append(sp)
                lineage_contributors = {ct: sorted(sps) for ct, sps in lineage_contributors.items()}
                raw_mrna = accum_df / np.maximum(denom_df, 1e-12)
                raw_mrna = raw_mrna.div(np.maximum(raw_mrna.sum(axis=1), 1e-12), axis=0)
                fracs_sd = pd.DataFrame(np.nan, index=samples, columns=target_cts)

            final_fracs, gated_mrna, major_fracs, fine_fracs = self._finalize_reconciled(
                raw_mrna, gate_series, eff_csf, bulk_proc, resolution, resolved_platform, tgt, diagnostics
            )

            tot_eff = sum(effective_w.values()) or 1.0
            effective_w = {k: v / tot_eff for k, v in effective_w.items()}
            return PhyloDeconvResult(
                fractions=final_fracs,
                species_weights=effective_w,
                per_species_results=per_sp_res,
                target_species=tgt,
                mode="phylo_weighted",
                lineage_mode=eff_lineage_mode,
                lineage_contributors=lineage_contributors,
                fractions_sd=fracs_sd,
                summary_stats=summary_stats,
                excluded_inverted_markers=excluded_markers,
                raw_mrna_fractions=gated_mrna,
                major_fractions=major_fracs,
                fine_fractions=fine_fracs,
                diagnostics=diagnostics,
            )

        if mode == "consensus_signature":
            if eff_lineage_mode != "shared":
                warnings.warn(
                    f"mode='consensus_signature' requires shared cell types; overriding lineage_mode='{eff_lineage_mode}' to 'shared'.",
                    UserWarning,
                )
            shared_cts = sorted(
                set.intersection(*(set(prep_sigs[sp].columns) for sp in ref_list))
            )
            if not shared_cts:
                raise ValueError("No shared cell types across reference species for consensus_signature.")
            gene_counts: Dict[str, int] = {}
            for sp in ref_list:
                for g in prep_sigs[sp].index:
                    gene_counts[g] = gene_counts.get(g, 0) + 1
            min_count = max(2, int(math.ceil(len(ref_list) * float(min_species_fraction))))
            shared_genes = sorted([g for g, c in gene_counts.items() if c >= min_count])
            if len(shared_genes) < getattr(self.deconvolver, "min_overlap_genes", 20):
                fallback_genes = sorted([g for g, c in gene_counts.items() if c >= 2])
                warnings.warn(
                    f"Only {len(shared_genes)} genes present in >={min_count}/{len(ref_list)} references; "
                    f"falling back to {len(fallback_genes)} genes present in >=2 references.",
                    RuntimeWarning,
                )
                shared_genes = fallback_genes

            target_scale = 1e5
            cons_num = pd.DataFrame(0.0, index=shared_genes, columns=shared_cts)
            cons_den = pd.DataFrame(0.0, index=shared_genes, columns=shared_cts)
            for sp in ref_list:
                sig = prep_sigs[sp][shared_cts]
                sp_mean_col_sum = max(float(sig.sum(axis=0).mean()), 1.0)
                sig_norm = sig * (target_scale / sp_mean_col_sum)
                overlap = sig_norm.index.intersection(shared_genes)
                w = p_weights[sp]
                cons_num.loc[overlap, shared_cts] += sig_norm.loc[overlap, shared_cts] * w
                cons_den.loc[overlap, shared_cts] += w
            cons_sig = cons_num / np.maximum(cons_den, 1e-12)
            res = self._run_deconv(
                bulk_proc,
                cons_sig,
                n_permutations=n_permutations,
                eff_batch_mode=eff_batch_mode,
                worker_dec=worker_dec,
            )
            raw_mrna = _get_mrna_df(res)
            final_fracs, gated_mrna, major_fracs, fine_fracs = self._finalize_reconciled(
                raw_mrna, gate_series, eff_csf, bulk_proc, resolution, resolved_platform, tgt, diagnostics
            )
            contrib = {ct: sorted(ref_list) for ct in shared_cts}
            return PhyloDeconvResult(
                fractions=final_fracs,
                species_weights=p_weights,
                per_species_results={"consensus": res},
                target_species=tgt,
                mode="consensus_signature",
                lineage_mode="shared",
                lineage_contributors=contrib,
                fractions_sd=pd.DataFrame(0.0, index=major_fracs.index, columns=shared_cts),
                summary_stats=res.stats.copy(),
                excluded_inverted_markers=excluded_markers,
                raw_mrna_fractions=gated_mrna,
                major_fractions=major_fracs,
                fine_fractions=fine_fracs,
                diagnostics=diagnostics,
            )

        raise ValueError(f"Unknown mode '{mode}'. Choose 'nearest', 'phylo_weighted', or 'consensus_signature'.")
