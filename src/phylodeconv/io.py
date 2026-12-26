"""I/O utilities, built-in signature/variance loading, CPM normalization, and pseudobulk generation."""

from __future__ import annotations

import warnings
from importlib import resources
from pathlib import Path
from typing import Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .orthologs import canonicalize_species


def _default_signatures_dir() -> Path:
    try:
        pkg_dir = Path(str(resources.files("phylodeconv").joinpath("_data").joinpath("signatures")))
        if pkg_dir.exists():
            return pkg_dir
    except Exception:
        pass
    repo_dir = Path(__file__).resolve().parents[2] / "data" / "signatures"
    if repo_dir.exists():
        return repo_dir
    return Path(__file__).resolve().parent / "_data" / "signatures"


SIGNATURES_DIR = _default_signatures_dir()


def list_signatures(signatures_dir: Optional[Path | str] = None) -> pd.DataFrame:
    """List available built-in real scRNA-seq PBMC signature matrices."""
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    rows = []
    if not sdir.exists():
        return pd.DataFrame(columns=["species", "gene_space", "n_genes", "n_cell_types", "cell_types", "has_variance", "path"])
    for p in sorted(sdir.glob("*_pbmc_signature_*.tsv")):
        stem = p.stem
        parts = stem.split("_pbmc_signature_")
        if len(parts) != 2:
            continue
        sp_name, gspace = parts
        df = pd.read_csv(p, sep="\t", index_col=0)
        var_path = sdir / f"{sp_name}_pbmc_variance_{gspace}.tsv"
        rows.append(
            {
                "species": sp_name,
                "gene_space": gspace,
                "n_genes": int(df.shape[0]),
                "n_cell_types": int(df.shape[1]),
                "cell_types": ",".join(df.columns),
                "has_variance": var_path.exists(),
                "path": str(p),
            }
        )
    return pd.DataFrame(rows)


def load_signature(
    species: str,
    gene_space: str = "ortholog",
    signatures_dir: Optional[Path | str] = None,
    resolution: str = "major",
) -> pd.DataFrame:
    """Load a built-in PBMC/blood signature matrix ('native' or 'ortholog'; or 'pan_mammal').

    Args:
        species: Species name (or 'pan_mammal').
        gene_space: 'ortholog' or 'native'.
        signatures_dir: Optional custom signatures directory.
        resolution: 'major' (default Level-2 lineages) or 'fine' (17 human immune subsets).
    """
    if resolution not in ("major", "fine"):
        raise ValueError(f"Unknown resolution '{resolution}'. Choose 'major' or 'fine'.")
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    if resolution == "fine":
        return load_fine_signature(species, gene_space=gene_space, signatures_dir=sdir)
    if species.strip().lower() in ("pan", "pan_species", "panspecies", "pan_mammal", "panmammal"):
        sp_key = "pan_mammal"
        gene_space = "ortholog"
    else:
        sp_key = canonicalize_species(species)
    path = sdir / f"{sp_key}_pbmc_signature_{gene_space}.tsv"
    if not path.exists():
        raise FileNotFoundError(
            f"Signature not found at {path}. Available: {[p.name for p in sorted(sdir.glob('*_signature_*.tsv'))]}"
        )
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.attrs["species"] = sp_key
    df.attrs["gene_space"] = gene_space
    df.attrs["resolution"] = "major"
    return df


def load_fine_signature(
    species: str = "human",
    gene_space: str = "ortholog",
    signatures_dir: Optional[Path | str] = None,
) -> pd.DataFrame:
    """Load a built-in Level-3 fine immune subset signature matrix (currently human_fine17)."""
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    sp_key = canonicalize_species(species)
    if sp_key != "human":
        raise FileNotFoundError(
            f"Fine-resolution signature is currently bundled for 'human' (human_fine17), not '{sp_key}'."
        )
    path = sdir / f"human_fine17_signature_{gene_space}.tsv"
    if not path.exists():
        raise FileNotFoundError(f"Fine signature not found at {path}.")
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.attrs["species"] = "human_fine17"
    df.attrs["gene_space"] = gene_space
    df.attrs["resolution"] = "fine"
    return df


def load_fine_hierarchy(
    species: str = "human",
    signatures_dir: Optional[Path | str] = None,
) -> dict:
    """Load the Level-3-to-Level-2 parent hierarchy and sibling marker panels (human_fine17)."""
    import json

    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    sp_key = canonicalize_species(species)
    if sp_key != "human":
        raise FileNotFoundError(f"Fine hierarchy metadata is currently bundled for 'human', not '{sp_key}'.")
    path = sdir / "human_fine17_hierarchy.json"
    if not path.exists():
        raise FileNotFoundError(f"Fine hierarchy JSON not found at {path}.")
    with path.open("r", encoding="utf-8") as f:
        return dict(json.load(f))


def load_tme_markers(signatures_dir: Optional[Path | str] = None) -> dict:
    """Load curated leukocyte-exclusive immune markers for TME unknown/tumor-purity mode."""
    import json

    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    path = sdir / "human_tme_markers.json"
    if not path.exists():
        raise FileNotFoundError(f"TME markers JSON not found at {path}.")
    with path.open("r", encoding="utf-8") as f:
        return dict(json.load(f))


def load_fit_thresholds(signatures_dir: Optional[Path | str] = None) -> dict:
    """Load empirically calibrated fit-quality thresholds (fit_thresholds.json)."""
    import json

    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    path = sdir / "fit_thresholds.json"
    if not path.exists():
        raise FileNotFoundError(f"Fit thresholds file not found at {path}.")
    with path.open("r", encoding="utf-8") as f:
        return dict(json.load(f))


def load_variance(
    species: str,
    gene_space: str = "native",
    signatures_dir: Optional[Path | str] = None,
) -> pd.DataFrame:
    """Load a built-in MuSiC cross-subject variance table ('native' or 'ortholog'; or 'pan_mammal')."""
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    if species.strip().lower() in ("pan", "pan_species", "panspecies", "pan_mammal", "panmammal"):
        sp_key = "pan_mammal"
        gene_space = "ortholog"
    else:
        sp_key = canonicalize_species(species)
    path = sdir / f"{sp_key}_pbmc_variance_{gene_space}.tsv"
    if not path.exists():
        raise FileNotFoundError(
            f"Variance table not found at {path}. Available: {[p.name for p in sorted(sdir.glob('*_variance_*.tsv'))]}"
        )
    return pd.read_csv(path, sep="\t", index_col=0)


def load_manifest(signatures_dir: Optional[Path | str] = None) -> pd.DataFrame:
    """Load the reference dataset provenance and quality manifest."""
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    path = sdir / "dataset_manifest.csv"
    if not path.exists():
        raise FileNotFoundError(f"Dataset manifest not found at {path}.")
    return pd.read_csv(path)


def load_donor_metadata(signatures_dir: Optional[Path | str] = None) -> pd.DataFrame:
    """Load per-donor GEO sample metadata (including excluded duplicate/stimulated samples)."""
    sdir = Path(signatures_dir) if signatures_dir is not None else _default_signatures_dir()
    path = sdir / "donor_metadata.csv"
    if not path.exists():
        raise FileNotFoundError(f"Donor metadata not found at {path}.")
    return pd.read_csv(path)


def normalize_cpm(expr_df: pd.DataFrame, target_sum: float = 1e6) -> pd.DataFrame:
    """Column-normalize a genes x samples non-negative count/expression matrix to CPM."""
    df = expr_df.apply(pd.to_numeric, errors="coerce").astype(np.float64)
    vals = df.to_numpy(dtype=np.float64)
    finite = vals[np.isfinite(vals)]
    if finite.size > 0 and float(np.min(finite)) < -1e-9:
        raise ValueError(
            f"normalize_cpm requires non-negative values (found min={float(np.min(finite)):.4g})."
        )
    if np.any(~np.isfinite(vals)):
        warnings.warn(
            "Input to normalize_cpm contains NaN/Inf values; replacing non-finite entries with 0.0 before column normalization.",
            RuntimeWarning,
        )
        df = df.replace([np.inf, -np.inf], np.nan).fillna(0.0)
    df = df.clip(lower=0.0)
    col_sums = df.sum(axis=0)
    zero_cols = list(col_sums[col_sums <= 0.0].index)
    if zero_cols:
        warnings.warn(f"All-zero column(s) left as zero in normalize_cpm: {zero_cols[:5]}", RuntimeWarning)
    col_sums = col_sums.where(col_sums > 0.0, 1.0)
    return df.div(col_sums, axis=1) * float(target_sum)


def generate_pseudobulk(
    counts_matrix: np.ndarray | sp.spmatrix,
    gene_names: Sequence[str],
    cell_types: Sequence[str],
    n_mixtures: int = 50,
    cells_per_mixture: int = 1000,
    mode: str = "dirichlet",
    alpha: float = 1.0,
    target_cpm: float = 1e6,
    random_state: int = 42,
    allowed_types: Optional[Sequence[str]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Generate realistic pseudobulk mixtures (genes x mixtures) and true cell fractions.

    Strictly samples real single cells from the provided matrix without synthesizing artificial counts.
    Note: raw UMI modes (`dirichlet`, `physiological`, `rare_stress`) reflect real cell-size/mRNA
    content differences while `true_fracs` reports cell-count proportions; `*_cpm` modes equalize
    per-cell depth first.
    """
    rng = np.random.default_rng(random_state)
    genes = np.asarray(gene_names, dtype=str)
    labels = np.asarray(cell_types, dtype=str)
    X = sp.csr_matrix(counts_matrix)

    if allowed_types is None:
        cts = sorted(np.unique(labels).tolist())
    else:
        cts = [ct for ct in allowed_types if np.sum(labels == ct) > 0]

    ct_indices = {ct: np.where(labels == ct)[0] for ct in cts}
    n_cts = len(cts)
    if n_cts < 2:
        raise ValueError(f"Need >=2 cell types to generate pseudobulk mixtures; got {cts}.")

    if mode.endswith("_cpm"):
        lib = np.asarray(X.sum(axis=1)).ravel()
        lib = np.where(lib > 0, lib, 1.0)
        X_use = sp.diags(1e4 / lib) @ X
    else:
        X_use = X

    base_mode = mode.replace("_cpm", "")
    if base_mode == "dirichlet":
        props = rng.dirichlet(np.full(n_cts, alpha), size=n_mixtures)
    elif base_mode == "physiological":
        prior_map = {
            "CD4_T": 3.5, "CD8_T": 2.5, "gd_T": 2.0, "T_cell": 4.0,
            "B_cell": 2.5, "NK": 1.2, "Monocyte": 2.2, "DC": 0.6,
            "Plasma": 0.4, "Platelet": 0.5, "Thrombocyte": 1.5, "Granulocyte": 1.0,
        }
        a_vec = np.array([prior_map.get(ct, 1.0) for ct in cts], dtype=float)
        props = rng.dirichlet(a_vec, size=n_mixtures)
    elif base_mode == "rare_stress":
        props = np.zeros((n_mixtures, n_cts), dtype=float)
        for i in range(n_mixtures):
            rare_idx = i % n_cts
            rare_frac = rng.uniform(0.01, 0.05)
            other = rng.dirichlet(np.ones(n_cts - 1)) * (1.0 - rare_frac)
            props[i] = np.insert(other, rare_idx, rare_frac)
    else:
        raise ValueError(f"Unknown pseudobulk mode '{mode}'.")

    bulk_mat = np.zeros((len(genes), n_mixtures), dtype=np.float64)
    true_fracs = np.zeros((n_mixtures, n_cts), dtype=np.float64)

    for m in range(n_mixtures):
        counts_per_ct = rng.multinomial(cells_per_mixture, props[m])
        chosen = []
        for j, ct in enumerate(cts):
            k = int(counts_per_ct[j])
            if k > 0:
                pool = ct_indices[ct]
                sel = rng.choice(pool, size=k, replace=(k > len(pool)))
                chosen.append(sel)
        all_sel = np.concatenate(chosen)
        vec = np.asarray(X_use[all_sel].sum(axis=0)).ravel().astype(np.float64)
        s = float(vec.sum())
        if s > 0:
            vec = vec * (target_cpm / s)
        bulk_mat[:, m] = vec
        true_fracs[m, :] = counts_per_ct / float(counts_per_ct.sum())

    mix_names = [f"mix_{i+1:03d}" for i in range(n_mixtures)]
    bulk_df = pd.DataFrame(bulk_mat, index=pd.Index(genes, name="gene"), columns=mix_names)
    truth_df = pd.DataFrame(true_fracs, index=mix_names, columns=cts)
    return bulk_df, truth_df
