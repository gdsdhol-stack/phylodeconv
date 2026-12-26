"""Unit and scientific-control tests for phylodeconv.states cell-state overlay."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from phylodeconv import (
    DEFAULT_STATE_MODULES,
    DWLSDeconvolver,
    PhyloDeconvolver,
    list_state_modules,
    load_signature,
    overlay_cell_states,
)
from phylodeconv.cli import main as cli_main


def _make_synthetic_cohort(
    n_per_group: int = 12,
    cd8_frac_a: Tuple[float, float] = (0.18, 0.28),
    cd8_frac_b: Tuple[float, float] = (0.06, 0.12),
    per_cell_exhaustion_a: float = 200.0,
    per_cell_exhaustion_b: float = 200.0,
    seed: int = 42,
):
    """Build synthetic linear bulk expression + fractions for controlled state tests."""
    rng = np.random.default_rng(seed)
    n_total = 2 * n_per_group
    samples = [f"A_{i:02d}" for i in range(n_per_group)] + [f"B_{i:02d}" for i in range(n_per_group)]
    groups = {s: ("Case" if s.startswith("A_") else "Control") for s in samples}

    cd8_a = rng.uniform(cd8_frac_a[0], cd8_frac_a[1], size=n_per_group)
    cd8_b = rng.uniform(cd8_frac_b[0], cd8_frac_b[1], size=n_per_group)
    cd8 = np.concatenate([cd8_a, cd8_b])
    cd4 = rng.uniform(0.10, 0.20, size=n_total)
    mono = rng.uniform(0.08, 0.15, size=n_total)
    bcell = rng.uniform(0.05, 0.10, size=n_total)
    nk = rng.uniform(0.04, 0.08, size=n_total)
    gran = np.clip(1.0 - (cd8 + cd4 + mono + bcell + nk), 0.10, 0.80)
    # Re-normalize simplex
    mat = np.column_stack([bcell, cd4, cd8, gran, mono, nk])
    mat = mat / mat.sum(axis=1, keepdims=True)
    fracs = pd.DataFrame(mat, index=samples, columns=["B_cell", "CD4_T", "CD8_T", "Granulocyte", "Monocyte", "NK"])

    # Background genes so CPM total stays ~1e6 across all samples
    bg_genes = [f"BG_GENE_{i:03d}" for i in range(500)]
    bg_expr = np.full((500, n_total), 1950.0, dtype=np.float64)

    exh_genes = list(DEFAULT_STATE_MODULES["T_exhaustion"].genes)
    per_cell_vec = np.array([per_cell_exhaustion_a] * n_per_group + [per_cell_exhaustion_b] * n_per_group)
    # Add tiny multiplicative biological noise (5%)
    exh_expr = np.zeros((len(exh_genes), n_total), dtype=np.float64)
    tcell = fracs["CD4_T"].to_numpy() + fracs["CD8_T"].to_numpy()
    for gi in range(len(exh_genes)):
        noise = rng.normal(1.0, 0.04, size=n_total).clip(0.8, 1.2)
        exh_expr[gi, :] = tcell * per_cell_vec * noise

    isg_genes = list(DEFAULT_STATE_MODULES["Interferon_ISG"].genes)
    isg_expr = rng.normal(100.0, 5.0, size=(len(isg_genes), n_total)).clip(10.0, 500.0)

    all_genes = bg_genes + exh_genes + isg_genes
    bulk = pd.DataFrame(np.vstack([bg_expr, exh_expr, isg_expr]), index=all_genes, columns=samples)
    return bulk, fracs, groups


def test_default_modules_disjoint_and_listed():
    df = list_state_modules()
    assert len(df) == 10
    seen = set()
    for mod in DEFAULT_STATE_MODULES.values():
        assert len(mod.genes) >= 5
        overlap = seen.intersection(mod.genes)
        assert not overlap, f"Overlapping markers across default modules: {overlap}"
        seen.update(mod.genes)


def test_compositional_confounding_immunity():
    """Doubling T-cell abundance with constant per-cell exhaustion must NOT trigger false state shift."""
    bulk, fracs, groups = _make_synthetic_cohort(
        n_per_group=14,
        cd8_frac_a=(0.25, 0.35),
        cd8_frac_b=(0.04, 0.08),
        per_cell_exhaustion_a=250.0,
        per_cell_exhaustion_b=250.0,
        seed=101,
    )
    res = overlay_cell_states(
        fracs,
        bulk,
        target_species="human",
        already_human_orthologs=True,
        group_labels=groups,
        contrast=("Case", "Control"),
    )
    row = res.contrast_results.set_index("module").loc["T_exhaustion"]
    # Naive bulk expression falsely jumps solely from T-cell abundance increase
    assert row["naive_delta_log2"] > 0.7
    # Tier 1 composition-adjusted delta_log2 remains near zero
    assert abs(row["delta_log2"]) < 0.08
    # Tier 2 hierarchical TOAST interaction test does not call a false positive
    assert row["interaction_p"] > 0.10


def test_intrinsic_exhaustion_recovery():
    """4-fold per-cell exhaustion increase must be accurately recovered by Tier 1 and Tier 2."""
    bulk, fracs, groups = _make_synthetic_cohort(
        n_per_group=14,
        cd8_frac_a=(0.08, 0.18),
        cd8_frac_b=(0.08, 0.18),
        per_cell_exhaustion_a=800.0,
        per_cell_exhaustion_b=200.0,
        seed=202,
    )
    res = overlay_cell_states(
        fracs,
        bulk,
        target_species="human",
        already_human_orthologs=True,
        group_labels=groups,
        contrast=("Case", "Control"),
    )
    row = res.contrast_results.set_index("module").loc["T_exhaustion"]
    assert 1.80 <= row["delta_log2"] <= 2.15
    assert row["welch_p"] < 1e-8
    assert row["interaction_gamma"] > 0.5
    assert row["interaction_p"] < 1e-3
    assert bool(row["concordant_direction"]) is True


def test_abundance_floor_gating_and_parent_rollup():
    """Samples with T_cell < min_fraction must be masked in strict scores and finite in stabilized scores."""
    bulk, fracs, _ = _make_synthetic_cohort(n_per_group=3, seed=303)
    # Force A_00 to have very low T_cell (0.015) but ample B_cell (0.15) -> Lymphocyte = 0.165
    fracs.loc["A_00", "CD8_T"] = 0.005
    fracs.loc["A_00", "CD4_T"] = 0.010
    fracs.loc["A_00", "B_cell"] = 0.150
    fracs = fracs.div(fracs.sum(axis=1), axis=0)

    res = overlay_cell_states(
        fracs,
        bulk,
        target_species="human",
        already_human_orthologs=True,
        min_fraction=0.03,
        mask_low_abundance=True,
    )
    assert res.confidence.loc["A_00", "T_exhaustion"] == "low_abundance_rollup"
    assert np.isnan(res.scores.loc["A_00", "T_exhaustion"])
    assert np.isfinite(res.scores_stabilized.loc["A_00", "T_exhaustion"])


def test_single_sample_and_custom_module():
    """Tier 1 must work cleanly for n=1 sample and support custom state gene modules."""
    bulk, fracs, _ = _make_synthetic_cohort(n_per_group=2, seed=404)
    bulk1 = bulk.iloc[:, :1]
    fracs1 = fracs.iloc[:1, :]
    res = overlay_cell_states(
        fracs1,
        bulk1,
        target_species="human",
        already_human_orthologs=True,
        custom_modules={
            "Custom_T": {
                "target_lineage": "T_cell",
                "parent_lineage": "Lymphocyte",
                "genes": ["PDCD1", "LAG3", "TOX", "CTLA4"],
            }
        },
        return_marker_scores=True,
    )
    assert res.scores.shape[0] == 1
    assert np.isfinite(res.scores.loc["A_00", "Custom_T"])
    assert np.isnan(res.z_scores.loc["A_00", "Custom_T"])
    assert res.marker_scores is not None and "Custom_T" in res.marker_scores


def test_cli_overlay_states_end_to_end(tmp_path):
    """CLI `phylodeconv overlay-states` writes scores, confidence, summary, and contrast TSVs."""
    bulk, fracs, groups = _make_synthetic_cohort(
        n_per_group=8,
        per_cell_exhaustion_a=600.0,
        per_cell_exhaustion_b=150.0,
        seed=505,
    )
    bulk_p = tmp_path / "bulk.tsv"
    frac_p = tmp_path / "fracs.tsv"
    grp_p = tmp_path / "groups.tsv"
    out_p = tmp_path / "states.tsv"
    conf_p = tmp_path / "conf.tsv"
    con_p = tmp_path / "contrast.tsv"
    sum_p = tmp_path / "summary.tsv"

    bulk.to_csv(bulk_p, sep="\t")
    fracs.to_csv(frac_p, sep="\t")
    pd.DataFrame({"group": list(groups.values())}, index=list(groups.keys())).to_csv(grp_p, sep="\t")

    rc = cli_main(
        [
            "overlay-states",
            "--bulk", str(bulk_p),
            "--proportions", str(frac_p),
            "--species", "human",
            "--already-human-orthologs",
            "--groups", str(grp_p),
            "--group-col", "group",
            "--contrast", "Case,Control",
            "--output", str(out_p),
            "--output-confidence", str(conf_p),
            "--output-contrast", str(con_p),
            "--output-summary", str(sum_p),
        ]
    )
    assert rc == 0
    assert out_p.exists() and conf_p.exists() and con_p.exists() and sum_p.exists()
    df_out = pd.read_csv(out_p, sep="\t", index_col=0)
    df_con = pd.read_csv(con_p, sep="\t")
    assert df_out.shape[0] == 16
    assert "T_exhaustion" in df_out.columns
    exh_row = df_con.set_index("module").loc["T_exhaustion"]
    assert exh_row["delta_log2"] > 1.5
    assert exh_row["welch_p"] < 1e-4
