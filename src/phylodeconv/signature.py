"""CIBERSORTx-style condition-number-minimized signature matrix builder from real scRNA-seq."""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats


@dataclass
class SignatureResult:
    signature: pd.DataFrame
    condition_curve: pd.DataFrame
    best_g: int
    best_condition_number: float
    marker_table: pd.DataFrame
    cell_counts: Dict[str, int]
    species: str
    gene_space: str
    donor_counts: Dict[str, int] = field(default_factory=dict)
    de_method: str = "cell_welch_t"
    selection_metric: str = "weighted_z"
    dropped_families: List[Dict[str, object]] = field(default_factory=list)
    feature_confidences: Optional[pd.Series] = None


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


class SignatureBuilder:
    """Build CIBERSORTx-style expression signature matrices from single-cell RNA-seq counts.

    Supports donor-balanced pseudobulk averaging and donor-level differential expression
    when `donors` are supplied (avoiding cell-level pseudoreplication), comprehensive
    regex-based housekeeping/histone/sex/ncRNA blacklists, cross-lineage receptor guards,
    condition-number minimization aligned to the weighted z-scored solver space, and
    optional tier-3 PANTHER family lineage-coherence gating (`gene_space="panther"`).
    """

    CELL_CYCLE_GENES = frozenset({
        "MKI67", "TOP2A", "CIT", "CDK1", "CCNB1", "CCNB2", "CCNA2", "CCNE2",
        "CDC20", "CDC25C", "CDC45", "CDC6", "CDCA2", "CDCA3", "CDCA5", "CDCA7", "CDCA8",
        "UBE2C", "BIRC5", "PCNA", "TYMS", "HMGB2", "CENPA", "CENPE", "CENPF", "CENPM", "CENPU",
        "ASPM", "TPX2", "AURKA", "AURKB", "NUSAP1", "PRC1", "KIF2C", "KIF4A", "KIF11", "KIF14",
        "KIF15", "KIF18B", "KIF20B", "KIF22", "KIF23", "KIFC1", "BUB1", "BUB1B", "NDC80", "NUF2",
        "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "RRM1", "RRM2", "STMN1", "PCLAF", "KIAA0101",
        "TK1", "CKS1B", "CKS2", "CKAP2", "CKAP2L", "CKAP5", "DLGAP5", "ECT2", "FAM64A", "PIMREG",
        "GTSE1", "HJURP", "HMMR", "LBR", "MAD2L1", "MELK", "MND1", "NCAPD2", "NCAPG", "NCAPG2",
        "NCAPH", "NEK2", "PBK", "PLK1", "PTTG1", "RAD51", "RAD51AP1", "RFC2", "RPA2", "SHCBP1",
        "SMC4", "TACC3", "TROAP", "TTK", "UBE2T", "UHRF1", "UNG", "USP1", "WDR76", "ZWINT",
        "ESCO2", "FEN1", "GINS2", "GMNN", "HELLS", "H2AFZ", "H2AZ1", "HIST1H4C", "H4C3",
        "CLSPN", "DTL", "E2F8", "EXO1", "GAS2L3", "G2E3", "ANLN", "ATAD2", "BLM", "BRIP1",
        "CASP8AP2", "CHAF1B", "DSCC1", "LMNB1", "MSH2", "NASP", "POLA1", "POLD3", "PRIM1",
        "SLBP", "TIPIN", "VRK1", "WDHD1", "MYBL2", "FOXM1", "KNL1", "SPC24", "SPC25",
        "SKA1", "SKA3", "ESPL1", "CDKN3", "CEP55", "DEPDC1", "DEPDC1B", "DIAPH3", "ERCC6L",
        "FANCI", "IQGAP3", "MIS18BP1", "OIP5", "RACGAP1", "SGO1", "SGO2", "STIL",
        "TUBA1B", "TUBB", "TUBB4B", "HIST1H1B", "HIST1H1D", "HIST1H1E", "HIST1H2AE", "HIST1H3B",
        "H1-5", "H1-3", "H1-4", "H2AC8", "H3C2", "TMPO", "SMC2", "NCAPD3", "KNTC1", "KIF20A",
    })

    _HISTONE_RE = re.compile(r"^(?:HIST[0-9]|H[1-4](?:-[0-9]+|[ABCF][A-Z0-9]*)$)")
    _NON_PREFIX_MITO = frozenset({
        "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
        "COX1", "COX2", "COX3", "CYTB", "ATP6", "ATP8",
    })
    _GLOBIN_GENES = frozenset({
        "HBB", "HBA1", "HBA2", "HBA-A1", "HBA-A2", "HBB-BS", "HBB-BT",
        "HBB-B1", "HBB-B2", "HBBA", "HBAD", "HBD", "HBE1", "HBG1", "HBG2", "HBZ", "HBM", "ALAS2",
    })
    _SEX_GENES = frozenset({
        "XIST", "TSIX", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "SRY", "USP9Y", "PRKY",
    })
    _NCRNA_RE = re.compile(r"^(?:LINC\d+|RF\d+|A[CL]\d+\.\d+|SNHG\d+|RNU\d|RN7S|SNOR[AD]\d|MIR\d+)")
    _UNANNOTATED_RE = re.compile(r"^(?:LOC\d+|ENS[A-Z]*G\d+)")
    _ISG_RE = re.compile(
        r"^(?:IFI\d+|IFIT\d+|IFITM\d+|ISG15|ISG20|MX1|MX2|OAS\d|OASL|RSAD2|CMPK2|USP18|DDX58|DHX58|IRF7|BST2|XAF1|EPSTI1)"
    )

    def __init__(
        self,
        min_cells_per_type: int = 40,
        min_cells_per_donor: int = 5,
        min_log2fc: float = 0.75,
        max_qval: float = 0.01,
        min_pct_expressed: float = 0.10,
        min_second_ratio: float = 1.25,
        g_min: int = 30,
        g_max: int = 250,
        g_step: int = 10,
        exclude_ribo_mito: bool = True,
        exclude_cell_cycle: bool = True,
        exclude_globin: bool = True,
        exclude_sex_genes: bool = True,
        exclude_ncrna: bool = True,
        exclude_unannotated: bool = False,
        exclude_isgs: bool = False,
        enforce_lineage_specificity: bool = True,
        allow_unthresholded_fallback: bool = False,
        selection_metric: str = "weighted_z",
        variance_weight_gamma: float = 0.75,
        target_sum: float = 1e6,
        max_cells_per_type_de: int = 1500,
        min_tier: int = 3,
        family_min_coherence: float = 0.7,
        random_state: int = 42,
    ):
        if selection_metric not in ("weighted_z", "colnorm", "linear"):
            raise ValueError("selection_metric must be 'weighted_z', 'colnorm', or 'linear'.")
        self.min_cells_per_type = min_cells_per_type
        self.min_cells_per_donor = min_cells_per_donor
        self.min_log2fc = min_log2fc
        self.max_qval = max_qval
        self.min_pct_expressed = min_pct_expressed
        self.min_second_ratio = min_second_ratio
        self.g_min = g_min
        self.g_max = g_max
        self.g_step = g_step
        self.exclude_ribo_mito = exclude_ribo_mito
        self.exclude_cell_cycle = exclude_cell_cycle
        self.exclude_globin = exclude_globin
        self.exclude_sex_genes = exclude_sex_genes
        self.exclude_ncrna = exclude_ncrna
        self.exclude_unannotated = exclude_unannotated
        self.exclude_isgs = exclude_isgs
        self.enforce_lineage_specificity = enforce_lineage_specificity
        self.allow_unthresholded_fallback = allow_unthresholded_fallback
        self.selection_metric = selection_metric
        self.variance_weight_gamma = float(variance_weight_gamma)
        self.target_sum = target_sum
        self.max_cells_per_type_de = max_cells_per_type_de
        self.min_tier = int(min_tier)
        self.family_min_coherence = float(family_min_coherence)
        self.random_state = random_state

    @classmethod
    def _is_ribo_mito_hk(cls, gene: str) -> bool:
        g = gene.upper()
        if g.startswith(("MT-", "MT_", "RPL", "RPS", "MRPL", "MRPS")):
            return True
        if g in cls._NON_PREFIX_MITO or g in ("MALAT1", "NEAT1", "FAU", "UBA52", "B2M"):
            return True
        return False

    @classmethod
    def _is_housekeeping(cls, gene: str, exclude_cell_cycle: bool = True) -> bool:
        g = gene.upper()
        if cls._is_ribo_mito_hk(g) or g in cls._GLOBIN_GENES or g in cls._SEX_GENES:
            return True
        if cls._NCRNA_RE.match(g):
            return True
        if exclude_cell_cycle and (g in cls.CELL_CYCLE_GENES or cls._HISTONE_RE.match(g)):
            return True
        return False

    def _gene_allowed(self, gene: str) -> bool:
        g = gene.upper()
        if self.exclude_ribo_mito and self._is_ribo_mito_hk(g):
            return False
        if self.exclude_globin and g in self._GLOBIN_GENES:
            return False
        if self.exclude_sex_genes and g in self._SEX_GENES:
            return False
        if self.exclude_ncrna and self._NCRNA_RE.match(g):
            return False
        if self.exclude_cell_cycle and (g in self.CELL_CYCLE_GENES or self._HISTONE_RE.match(g)):
            return False
        if self.exclude_unannotated and self._UNANNOTATED_RE.match(g):
            return False
        if self.exclude_isgs and self._ISG_RE.match(g):
            return False
        return True

    @staticmethod
    def _is_forbidden_for_lineage(gene: str, cell_type: str) -> bool:
        """Prevent cross-lineage receptor/immunoglobulin contamination in signature markers."""
        g = gene.upper()
        is_gdt_gene = (
            g in ("TRDC", "TRGC", "TRGC1", "TRGC2", "WC1", "SCART1")
            or g.startswith(("TRDV", "TRGV", "TRDJ", "TRGJ", "WC1-"))
        )
        if is_gdt_gene and cell_type != "gd_T":
            return True
        is_t_gene = g in ("TRAC",) or g.startswith(("TRBC", "TRAV", "TRBV", "TRD", "TRG"))
        if is_t_gene and cell_type not in ("CD4_T", "CD8_T", "gd_T", "T_cell"):
            return True
        is_ig_gene = (
            g in ("IGHM", "IGHD", "IGHE", "IGKC", "JCHAIN", "MZB1")
            or g.startswith(("IGHG", "IGHA", "IGLC", "IGLL", "IGHV", "IGKV", "IGLV", "IGKJ", "IGLJ"))
        )
        if is_ig_gene and cell_type not in ("B_cell", "Plasma"):
            return True
        if cell_type == "CD8_T" and g == "CD4":
            return True
        if cell_type == "CD4_T" and g in ("CD8A", "CD8B", "CD8B1", "CD8B2"):
            return True
        return False

    def _score_condition_numbers(self, S_mat: np.ndarray) -> Tuple[float, float, float]:
        kappa_raw = float(np.linalg.cond(S_mat))
        col_norms = np.linalg.norm(S_mat, axis=0, keepdims=True)
        kappa_norm = float(np.linalg.cond(S_mat / np.maximum(col_norms, 1e-12)))
        rm = np.mean(np.maximum(S_mat, 0.0), axis=1)
        cf = float(np.median(rm)) + 1.0
        gw = np.power(rm + cf, self.variance_weight_gamma) if self.variance_weight_gamma > 0 else np.ones_like(rm)
        Sw = S_mat / gw[:, None]
        std_sw = np.std(Sw, ddof=1)
        Sz = (Sw - np.mean(Sw)) / std_sw if std_sw > 1e-12 else Sw
        kappa_wz = float(np.linalg.cond(Sz))
        return kappa_raw, kappa_norm, kappa_wz

    def build(
        self,
        counts_matrix: np.ndarray | sp.spmatrix,
        gene_names: Sequence[str],
        cell_types: Sequence[str],
        donors: Optional[Sequence[str]] = None,
        species: str = "unknown",
        gene_space: str = "native",
        exclude_types: Sequence[str] = ("Unknown", "Unassigned", "Doublet", "Erythrocyte", "Proliferating"),
        uncollapsed_counts: Optional[Tuple[np.ndarray | sp.spmatrix, Sequence[str]]] = None,
        feature_members: Optional[Dict[str, List[int]]] = None,
        feature_confidences: Optional[pd.Series] = None,
    ) -> SignatureResult:
        """Build a signature matrix (genes x cell_types) in linear CPM space."""
        rng = np.random.default_rng(self.random_state)
        genes = np.asarray(gene_names, dtype=str)
        labels = np.asarray(cell_types, dtype=str)
        dnrs = np.asarray(donors, dtype=str) if donors is not None else None

        if sp.issparse(counts_matrix):
            X = sp.csr_matrix(counts_matrix, dtype=np.float64)
        else:
            X = sp.csr_matrix(np.asarray(counts_matrix, dtype=np.float64))

        if X.shape[0] != len(labels) or X.shape[1] != len(genes):
            raise ValueError(
                f"Shape mismatch: matrix {X.shape} vs {len(labels)} cells and {len(genes)} genes."
            )
        if dnrs is not None and len(dnrs) != X.shape[0]:
            raise ValueError(f"donors length ({len(dnrs)}) does not match n_cells ({X.shape[0]}).")

        unique_cts, ct_counts = np.unique(labels, return_counts=True)
        valid_cts = sorted([
            ct for ct, cnt in zip(unique_cts, ct_counts)
            if cnt >= self.min_cells_per_type and ct not in set(exclude_types)
        ])
        if len(valid_cts) < 2:
            raise ValueError(
                f"Need >=2 cell types with >={self.min_cells_per_type} cells; got {dict(zip(unique_cts, ct_counts))}"
            )
        cell_counts = {ct: int(np.sum(labels == ct)) for ct in valid_cts}

        keep_cell_mask = np.isin(labels, valid_cts)
        X = X[keep_cell_mask]
        labels = labels[keep_cell_mask]
        if dnrs is not None:
            dnrs = dnrs[keep_cell_mask]

        lib_sizes = np.asarray(X.sum(axis=1)).ravel()
        good_lib = lib_sizes > 0
        X = X[good_lib]
        labels = labels[good_lib]
        if dnrs is not None:
            dnrs = dnrs[good_lib]
        lib_sizes = lib_sizes[good_lib]

        X_cpm = sp.diags(self.target_sum / lib_sizes) @ X
        gene_ok = np.array([self._gene_allowed(g) for g in genes], dtype=bool)

        n_cells_kept = X.shape[0]
        n_genes = len(genes)
        n_cts = len(valid_cts)

        # Build sparse group-averaging matrices once to avoid repeated CSR row slicing
        ct_rows: List[int] = []
        ct_cols: List[int] = []
        ct_vals: List[float] = []
        dc_rows: List[int] = []
        dc_cols: List[int] = []
        dc_vals: List[float] = []
        ct_dc_slices: List[Tuple[int, int]] = []
        donor_counts: Dict[str, int] = {}

        cur_dc_row = 0
        for j, ct in enumerate(valid_cts):
            idx = np.where(labels == ct)[0]
            ct_rows.extend([j] * len(idx))
            ct_cols.extend(idx.tolist())
            ct_vals.extend([1.0 / len(idx)] * len(idx))
            start_r = cur_dc_row
            if dnrs is not None:
                d_ct = dnrs[idx]
                for d in sorted(np.unique(d_ct)):
                    dm = idx[d_ct == d]
                    if dm.size >= self.min_cells_per_donor:
                        dc_rows.extend([cur_dc_row] * dm.size)
                        dc_cols.extend(dm.tolist())
                        dc_vals.extend([1.0 / dm.size] * dm.size)
                        cur_dc_row += 1
                donor_counts[ct] = cur_dc_row - start_r
            else:
                donor_counts[ct] = 1
            ct_dc_slices.append((start_r, cur_dc_row))

        G_ct = sp.csr_matrix((ct_vals, (ct_rows, ct_cols)), shape=(n_cts, n_cells_kept), dtype=np.float64)
        X_bin = X_cpm.copy()
        X_bin.data = (X_bin.data > 0).astype(np.float64)
        pct_expr = np.asarray((G_ct @ X_bin).toarray(), dtype=np.float64).T
        del X_bin

        mean_cpm = np.zeros((n_genes, n_cts), dtype=np.float64)
        pb_profiles: Dict[str, np.ndarray] = {}
        G_dc: Optional[sp.csr_matrix] = None
        if cur_dc_row > 0:
            G_dc = sp.csr_matrix((dc_vals, (dc_rows, dc_cols)), shape=(cur_dc_row, n_cells_kept), dtype=np.float64)
            P_dc = np.asarray((G_dc @ X_cpm).toarray(), dtype=np.float64)
        else:
            P_dc = np.zeros((0, n_genes), dtype=np.float64)
        need_ct_mean = any(s == e for s, e in ct_dc_slices)
        P_ct = np.asarray((G_ct @ X_cpm).toarray(), dtype=np.float64) if need_ct_mean else np.zeros((0, n_genes), dtype=np.float64)

        for j, ct in enumerate(valid_cts):
            start_r, end_r = ct_dc_slices[j]
            if end_r > start_r:
                arr_d = P_dc[start_r:end_r]
                mean_cpm[:, j] = arr_d.mean(axis=0)
                if dnrs is not None:
                    pb_profiles[ct] = arr_d
            else:
                mean_cpm[:, j] = P_ct[j]

        # Lineage-coherence gate for tier-3 PANTHER family features (gene_space == "panther")
        dropped_families: List[Dict[str, object]] = []
        if (
            gene_space == "panther"
            and uncollapsed_counts is not None
            and feature_members
            and self.family_min_coherence > 0.0
        ):
            raw_X_in, raw_genes_in = uncollapsed_counts
            raw_gene_list = [str(g) for g in raw_genes_in]
            needed_set: set[int] = set()
            for feat_name in genes:
                if str(feat_name).upper().startswith("PTHR"):
                    for mi in feature_members.get(str(feat_name), []):
                        if 0 <= mi < len(raw_gene_list):
                            needed_set.add(mi)
            needed_cols = sorted(needed_set)
            col_to_pos = {mi: pos for pos, mi in enumerate(needed_cols)}

            raw_X_csr = raw_X_in if sp.isspmatrix_csr(raw_X_in) else sp.csr_matrix(raw_X_in, dtype=np.float64)
            if needed_cols:
                raw_lib = np.asarray(raw_X_csr.sum(axis=1)).ravel()[keep_cell_mask][good_lib]
                raw_lib_safe = np.where(raw_lib > 0.0, raw_lib, 1.0)
                X_raw_sub = raw_X_csr[:, needed_cols]
                if not np.all(keep_cell_mask):
                    X_raw_sub = X_raw_sub[keep_cell_mask]
                if not np.all(good_lib):
                    X_raw_sub = X_raw_sub[good_lib]
                if X_raw_sub.dtype != np.float64:
                    X_raw_sub = X_raw_sub.astype(np.float64)
                X_raw_cpm = (sp.diags(self.target_sum / raw_lib_safe) @ X_raw_sub).tocsr()
                raw_mean = np.zeros((len(needed_cols), n_cts), dtype=np.float64)
                P_dc_u = np.asarray((G_dc @ X_raw_cpm).toarray(), dtype=np.float64) if G_dc is not None else np.zeros((0, len(needed_cols)))
                P_ct_u = np.asarray((G_ct @ X_raw_cpm).toarray(), dtype=np.float64) if need_ct_mean else np.zeros((0, len(needed_cols)))
                for j in range(n_cts):
                    start_r, end_r = ct_dc_slices[j]
                    raw_mean[:, j] = P_dc_u[start_r:end_r].mean(axis=0) if end_r > start_r else P_ct_u[j]
            else:
                raw_mean = np.zeros((0, n_cts), dtype=np.float64)

            for f_i, feat_name in enumerate(genes):
                if not str(feat_name).upper().startswith("PTHR"):
                    continue
                m_idxs = feature_members.get(str(feat_name), [])
                if not m_idxs:
                    continue
                # Enforce gene blacklists on member genes as well before coherence evaluation
                allowed_m = [mi for mi in m_idxs if 0 <= mi < len(raw_gene_list) and self._gene_allowed(raw_gene_list[mi])]
                if not allowed_m:
                    gene_ok[f_i] = False
                    dropped_families.append({
                        "feature_id": str(feat_name),
                        "family_peak_ct": valid_cts[int(np.argmax(mean_cpm[f_i]))],
                        "coherence": 0.0,
                        "n_members": len(m_idxs),
                        "reason": "all_members_blacklisted",
                    })
                    continue
                if len(allowed_m) == 1:
                    continue
                fam_peak = int(np.argmax(mean_cpm[f_i]))
                mem_pos = [col_to_pos[mi] for mi in allowed_m]
                mem_mat = raw_mean[mem_pos, :]
                mem_weights = mem_mat.sum(axis=1)
                tot_w = float(np.sum(mem_weights))
                if tot_w <= 1e-12:
                    continue
                mem_peaks = mem_mat.argmax(axis=1)
                coh = float(np.sum(mem_weights[mem_peaks == fam_peak]) / tot_w)
                if coh < self.family_min_coherence:
                    gene_ok[f_i] = False
                    dropped_families.append({
                        "feature_id": str(feat_name),
                        "family_peak_ct": valid_cts[fam_peak],
                        "coherence": round(coh, 4),
                        "n_members": len(allowed_m),
                        "members": [raw_gene_list[mi] for mi in allowed_m],
                        "reason": f"lineage_coherence={coh:.3f}<{self.family_min_coherence:.2f}",
                    })
            if dropped_families:
                warnings.warn(
                    f"PANTHER coherence gate dropped {len(dropped_families)} tier-3 family feature(s) "
                    f"(min_coherence={self.family_min_coherence:.2f}).",
                    RuntimeWarning,
                )

        use_pseudobulk_de = (
            dnrs is not None
            and all(donor_counts.get(ct, 0) >= 3 for ct in valid_cts)
        )
        de_method = "donor_pseudobulk_welch_t" if use_pseudobulk_de else "cell_welch_t"
        if dnrs is None:
            warnings.warn(
                "No `donors` provided to SignatureBuilder.build(); using cell-level Welch t-tests "
                "which can inflate significance via pseudoreplication.",
                RuntimeWarning,
            )
        elif not use_pseudobulk_de:
            warnings.warn(
                f"Fewer than 3 donors per cell type ({donor_counts}); falling back to cell-level Welch t-tests.",
                RuntimeWarning,
            )

        active_gene_mask = gene_ok & (pct_expr.max(axis=1) >= self.min_pct_expressed)
        active_gene_idx = np.where(active_gene_mask)[0]
        if len(active_gene_idx) < n_cts:
            raise RuntimeError("No candidate genes passed expression and blacklist filters.")
        active_gene_names = genes[active_gene_idx]

        if not use_pseudobulk_de:
            sub_idx_list: List[np.ndarray] = []
            sub_lbl_list: List[str] = []
            for ct in valid_cts:
                idx = np.where(labels == ct)[0]
                if len(idx) > self.max_cells_per_type_de:
                    idx = rng.choice(idx, size=self.max_cells_per_type_de, replace=False)
                sub_idx_list.append(idx)
                sub_lbl_list.extend([ct] * len(idx))
            sub_indices = np.concatenate(sub_idx_list)
            sub_labels = np.asarray(sub_lbl_list)
            X_log_sp = X_cpm[sub_indices][:, active_gene_idx].tocsr(copy=True)
            # log2(0 * scale + 1) == 0, so applying log2 directly to nonzero entries preserves exact values sparsely
            X_log_sp.data = np.log2(X_log_sp.data * (1e4 / self.target_sum) + 1.0)
            X_log_dense: Optional[np.ndarray] = None
        else:
            pb_rows: List[np.ndarray] = []
            pb_labels: List[str] = []
            for ct in valid_cts:
                arr = pb_profiles[ct][:, active_gene_idx]
                pb_rows.append(np.log2(arr * (1e4 / self.target_sum) + 1.0))
                pb_labels.extend([ct] * arr.shape[0])
            X_log_dense = np.vstack(pb_rows)
            X_log_sp = None
            sub_labels = np.asarray(pb_labels)

        marker_records: List[Dict[str, object]] = []
        per_ct_ranked: Dict[str, List[int]] = {}
        relaxed_cts: List[str] = []

        if X_log_sp is not None:
            tot_n = X_log_sp.shape[0]
            tot_sum = np.asarray(X_log_sp.sum(axis=0)).ravel()
            tot_sum2 = np.asarray(X_log_sp.multiply(X_log_sp).sum(axis=0)).ravel()

        for j, ct in enumerate(valid_cts):
            in_mask = sub_labels == ct
            if X_log_sp is not None:
                x1_sp = X_log_sp[in_mask]
                n1 = int(x1_sp.shape[0])
                n0 = tot_n - n1
                s1 = np.asarray(x1_sp.sum(axis=0)).ravel()
                s1_2 = np.asarray(x1_sp.multiply(x1_sp).sum(axis=0)).ravel()
                s0 = tot_sum - s1
                s0_2 = tot_sum2 - s1_2
                m1 = s1 / n1
                m0 = s0 / n0
                v1 = np.maximum(0.0, (s1_2 - (s1 * s1) / n1) / max(n1 - 1, 1))
                v0 = np.maximum(0.0, (s0_2 - (s0 * s0) / n0) / max(n0 - 1, 1))
            else:
                assert X_log_dense is not None
                out_mask = ~in_mask
                x1 = X_log_dense[in_mask]
                x0 = X_log_dense[out_mask]
                n1, n0 = x1.shape[0], x0.shape[0]
                m1, m0 = x1.mean(axis=0), x0.mean(axis=0)
                v1, v0 = x1.var(axis=0, ddof=1), x0.var(axis=0, ddof=1)

            se = np.sqrt(v1 / n1 + v0 / n0)
            valid_se = se > 1e-12
            t_stat = np.zeros_like(m1)
            t_stat[valid_se] = (m1[valid_se] - m0[valid_se]) / se[valid_se]

            num = (v1 / n1 + v0 / n0) ** 2
            den = (v1 / n1) ** 2 / max(n1 - 1, 1) + (v0 / n0) ** 2 / max(n0 - 1, 1)
            df_w = np.where(den > 1e-18, num / den, n1 + n0 - 2)
            pvals = np.ones_like(m1)
            pvals[valid_se] = 2.0 * stats.t.sf(np.abs(t_stat[valid_se]), df_w[valid_se])
            qvals = _bh_fdr(pvals)

            ct_means = mean_cpm[active_gene_idx, j]
            other_cols = [k for k in range(n_cts) if k != j]
            rest_mean = mean_cpm[active_gene_idx][:, other_cols].mean(axis=1)
            second_max = mean_cpm[active_gene_idx][:, other_cols].max(axis=1)

            log2fc = np.log2((ct_means + 1.0) / (rest_mean + 1.0))
            second_ratio = (ct_means + 1.0) / (second_max + 1.0)
            pct_in = pct_expr[active_gene_idx, j]

            if self.enforce_lineage_specificity:
                lineage_ok = np.array(
                    [not self._is_forbidden_for_lineage(g, ct) for g in active_gene_names],
                    dtype=bool,
                )
            else:
                lineage_ok = np.ones(len(active_gene_names), dtype=bool)

            keep = (
                lineage_ok
                & (qvals <= self.max_qval)
                & (log2fc >= self.min_log2fc)
                & (pct_in >= self.min_pct_expressed)
                & (second_ratio >= self.min_second_ratio)
                & (t_stat > 0)
            )
            if int(np.sum(keep)) < self.g_min:
                relaxed = lineage_ok & (qvals <= 0.05) & (log2fc >= 0.4) & (pct_in >= 0.05) & (second_ratio >= 1.05) & (t_stat > 0)
                if int(np.sum(relaxed)) > int(np.sum(keep)):
                    keep = relaxed
                    relaxed_cts.append(f"{ct}(q<=0.05,l2fc>=0.4)")
            if int(np.sum(keep)) < max(15, self.g_min // 2) and self.allow_unthresholded_fallback:
                keep = lineage_ok & (log2fc > 0.2) & (t_stat > 0)
                relaxed_cts.append(f"{ct}(unthresholded_l2fc>0.2)")

            cand_local = np.where(keep)[0]
            if len(cand_local) == 0:
                warnings.warn(
                    f"Cell type '{ct}' yielded 0 significant markers under current FDR/FC thresholds.",
                    RuntimeWarning,
                )
                per_ct_ranked[ct] = []
                continue

            score = log2fc[cand_local] * np.log2(second_ratio[cand_local] + 1.0)
            order = np.argsort(-score)
            per_ct_ranked[ct] = [int(active_gene_idx[cand_local[k]]) for k in order]

            for rank_i, loc_i in enumerate(cand_local[order[: self.g_max]], start=1):
                g_idx = int(active_gene_idx[loc_i])
                marker_records.append(
                    {
                        "cell_type": ct,
                        "gene": genes[g_idx],
                        "rank": rank_i,
                        "mean_cpm": float(mean_cpm[g_idx, j]),
                        "rest_mean_cpm": float(rest_mean[loc_i]),
                        "log2fc": float(log2fc[loc_i]),
                        "second_ratio": float(second_ratio[loc_i]),
                        "pct_expressed": float(pct_in[loc_i]),
                        "t_stat": float(t_stat[loc_i]),
                        "qval": float(qvals[loc_i]),
                    }
                )

        if relaxed_cts:
            warnings.warn(
                f"Relaxed marker thresholds for cell type(s): {', '.join(relaxed_cts)}.",
                RuntimeWarning,
            )

        curve_rows = []
        best_metric = np.inf
        best_kappa = np.inf
        best_g = self.g_min
        best_gene_indices: List[int] = []

        for g_size in range(self.g_min, self.g_max + 1, self.g_step):
            union_idx: List[int] = []
            seen = set()
            for ct in valid_cts:
                for g_idx in per_ct_ranked[ct][:g_size]:
                    if g_idx not in seen:
                        seen.add(g_idx)
                        union_idx.append(g_idx)
            if len(union_idx) < n_cts:
                continue
            S_mat = mean_cpm[union_idx, :]
            kappa_raw, kappa_norm, kappa_wz = self._score_condition_numbers(S_mat)
            metric_val = (
                kappa_wz if self.selection_metric == "weighted_z"
                else kappa_norm if self.selection_metric == "colnorm"
                else kappa_raw
            )
            curve_rows.append(
                {
                    "g_per_type": g_size,
                    "n_genes": len(union_idx),
                    "condition_number": kappa_raw,
                    "norm_condition_number": kappa_norm,
                    "weighted_z_condition_number": kappa_wz,
                }
            )
            if np.isfinite(metric_val) and metric_val < best_metric:
                best_metric = metric_val
                best_kappa = kappa_raw
                best_g = g_size
                best_gene_indices = union_idx

        if not best_gene_indices:
            raise RuntimeError(
                "Failed to construct a valid signature matrix with significant markers across G grid. "
                "Check cell-type labels or relax thresholds explicitly."
            )

        sig_df = pd.DataFrame(
            mean_cpm[best_gene_indices, :],
            index=pd.Index(genes[best_gene_indices], name="gene"),
            columns=valid_cts,
        )
        sig_df = sig_df[~sig_df.index.duplicated(keep="first")]
        feat_conf_out = (
            feature_confidences.reindex(sig_df.index).fillna(1.0)
            if feature_confidences is not None
            else None
        )

        return SignatureResult(
            signature=sig_df,
            condition_curve=pd.DataFrame(curve_rows),
            best_g=best_g,
            best_condition_number=best_kappa,
            marker_table=pd.DataFrame(marker_records),
            cell_counts=cell_counts,
            species=species,
            gene_space=gene_space,
            donor_counts=donor_counts,
            de_method=de_method,
            selection_metric=self.selection_metric,
            dropped_families=dropped_families,
            feature_confidences=feat_conf_out,
        )
