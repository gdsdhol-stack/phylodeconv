"""phylodeconv: Multi-species CIBERSORTx-style single-cell RNA-seq immune deconvolution."""

from importlib.metadata import PackageNotFoundError as _PackageNotFoundError
from importlib.metadata import version as _pkg_version

from .batch import BatchCorrector, calibrate_reference, combat_adjust
from .deconv import (
    DEFAULT_LEUKOCYTE_CELL_SIZE_FACTORS,
    DeconvResult,
    DWLSDeconvolver,
    MuSiCDeconvolver,
    NNLSDeconvolver,
    NuSVRDeconvolver,
    apply_cell_size_scaling,
    apply_signature_spike_cap,
    compute_log1p_fit_r,
    detect_platform,
    preprocess_for_platform,
    refine_to_fine_resolution,
)
from .featuremap import FeatureMapper
from .io import (
    generate_pseudobulk,
    list_signatures,
    load_donor_metadata,
    load_fine_hierarchy,
    load_fine_signature,
    load_fit_thresholds,
    load_manifest,
    load_signature,
    load_tme_markers,
    load_variance,
    normalize_cpm,
)
from .metrics import evaluate_deconvolution, lins_ccc
from .orthologs import SUPPORTED_SPECIES, MappingStats, OrthologMapper
from .phylo import (
    CONSERVED_GRANULOCYTE_GATE_MARKERS,
    DEFAULT_PARENT_LINEAGE,
    GRANULOCYTE_GATE_HI,
    GRANULOCYTE_GATE_LO,
    SPECIES_DIVERGENCE_MYA,
    PhyloDeconvolver,
    PhyloDeconvResult,
    compute_granulocyte_gate,
    phylogenetic_distance,
    phylogenetic_weights,
)
from .purify import (
    PurifyResult,
    compute_collinearity_diagnostics,
    purify_expression,
    test_celltype_de,
)
from .signature import SignatureBuilder, SignatureResult

try:
    __version__ = _pkg_version("phylodeconv")
except _PackageNotFoundError:  # pragma: no cover - uninstalled source tree fallback
    __version__ = "0.8.0"

__all__ = [
    "__version__",
    "FeatureMapper",
    "OrthologMapper",
    "MappingStats",
    "SUPPORTED_SPECIES",
    "DEFAULT_PARENT_LINEAGE",
    "DEFAULT_LEUKOCYTE_CELL_SIZE_FACTORS",
    "CONSERVED_GRANULOCYTE_GATE_MARKERS",
    "GRANULOCYTE_GATE_LO",
    "GRANULOCYTE_GATE_HI",
    "SPECIES_DIVERGENCE_MYA",
    "PhyloDeconvolver",
    "PhyloDeconvResult",
    "compute_granulocyte_gate",
    "phylogenetic_distance",
    "phylogenetic_weights",
    "SignatureBuilder",
    "SignatureResult",
    "NuSVRDeconvolver",
    "NNLSDeconvolver",
    "DWLSDeconvolver",
    "MuSiCDeconvolver",
    "DeconvResult",
    "apply_cell_size_scaling",
    "apply_signature_spike_cap",
    "compute_log1p_fit_r",
    "detect_platform",
    "preprocess_for_platform",
    "refine_to_fine_resolution",
    "BatchCorrector",
    "calibrate_reference",
    "combat_adjust",
    "PurifyResult",
    "compute_collinearity_diagnostics",
    "purify_expression",
    "test_celltype_de",
    "list_signatures",
    "load_donor_metadata",
    "load_fine_hierarchy",
    "load_fine_signature",
    "load_fit_thresholds",
    "load_manifest",
    "load_signature",
    "load_tme_markers",
    "load_variance",
    "generate_pseudobulk",
    "normalize_cpm",
    "evaluate_deconvolution",
    "lins_ccc",
]
