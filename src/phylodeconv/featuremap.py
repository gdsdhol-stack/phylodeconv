"""Tiered NCBI + PANTHER gene-space feature mapping and raw-count collapsing.

Feature tiers (first succeeding tier wins per input gene):
  - Tier 1 (confidence 1.0): NCBI strict `ortholog_one2one` (or `self` for human) -> human HGNC symbol.
  - Tier 2 (confidence 0.8): PANTHER least-diverged-ortholog (LDO) to human -> human HGNC symbol.
  - Tier 3 (confidence 0.5): PANTHER family/subfamily (`PTHR#####:SF##` or `PTHR#####`).

Important:
  - Always collapse RAW COUNTS first (summing genes sharing a `feature_id`), and normalize
    (CPM) AFTER collapsing — identically for single-cell references and bulk mixtures.
  - This module is pure, deterministic, and strictly offline (never performs network calls).
"""

from __future__ import annotations

import gzip
import os
from collections import defaultdict
from importlib import resources
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .orthologs import _clean_gene_token, canonicalize_species

DEFAULT_PANTHER_MAP_NAME = "panther_feature_map.tsv.gz"
ENV_PANTHER_MAP = "PHYLODECONV_PANTHER_MAP"

_MAP_DF_CACHE: Dict[Tuple[str, int, int], pd.DataFrame] = {}


def _resolve_panther_map_path(map_path: Optional[Path | str] = None) -> Path:
    if map_path is not None:
        p = Path(map_path)
        if not p.exists():
            raise FileNotFoundError(f"PANTHER feature map not found at explicit path: {p}")
        return p

    env_val = os.environ.get(ENV_PANTHER_MAP)
    if env_val:
        p = Path(env_val)
        if not p.exists():
            raise FileNotFoundError(f"{ENV_PANTHER_MAP} points to missing file: {p}")
        return p

    try:
        pkg_path = Path(
            str(
                resources.files("phylodeconv")
                .joinpath("_data")
                .joinpath("orthologs")
                .joinpath(DEFAULT_PANTHER_MAP_NAME)
            )
        )
        if pkg_path.exists():
            return pkg_path
    except Exception:
        pass

    cache_path = Path.home() / ".cache" / "phylodeconv" / DEFAULT_PANTHER_MAP_NAME
    if cache_path.exists():
        return cache_path

    raise FileNotFoundError(
        f"PANTHER feature map ({DEFAULT_PANTHER_MAP_NAME}) is not installed. "
        "Because PANTHER redistribution terms require manual confirmation, the derived table is "
        "built on demand via `scripts/06_build_panther_map.py <panther_dir> <out_tsv.gz>`. "
        f"Pass `map_path=...`, set `{ENV_PANTHER_MAP}`, or place it at `{cache_path}`."
    )


def _load_map_df_cached(path: Path) -> pd.DataFrame:
    st = path.stat()
    key = (str(path.resolve()), st.st_mtime_ns, st.st_size)
    if key in _MAP_DF_CACHE:
        return _MAP_DF_CACHE[key]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        df = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    required = {
        "species",
        "native_gene_id",
        "native_symbol",
        "feature_id",
        "tier",
        "confidence",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"PANTHER feature map '{path}' is missing required column(s): {sorted(missing)}")
    _MAP_DF_CACHE[key] = df
    return df


class FeatureMapper:
    """Offline tiered feature mapper collapsing raw gene counts into shared cross-species features."""

    def __init__(
        self,
        species: str,
        records_df: pd.DataFrame,
        min_tier: int = 3,
        min_confidence: float = 0.0,
        source_release: str = "",
    ):
        if min_tier not in (1, 2, 3):
            raise ValueError(f"min_tier must be 1, 2, or 3; got {min_tier}.")
        self.species = canonicalize_species(species)
        self.min_tier = int(min_tier)
        self.min_confidence = float(min_confidence)
        self.source_release = source_release

        # Index by uppercase token (native_gene_id and native_symbol), keeping lowest tier (highest confidence)
        self._lookup: Dict[str, Tuple[str, int, float, str, str]] = {}
        self._feature_members: Dict[str, List[str]] = defaultdict(list)

        for row in records_df.itertuples(index=False):
            tier = int(float(row.tier))
            conf = float(row.confidence)
            if tier > self.min_tier or conf < self.min_confidence:
                continue
            feat_id = str(row.feature_id).strip()
            if not feat_id:
                continue
            fam = str(getattr(row, "panther_family", "")).strip()
            sf = str(getattr(row, "panther_subfamily", "")).strip()
            entry = (feat_id, tier, conf, fam, sf)

            ngid = _clean_gene_token(str(row.native_gene_id)).upper() if getattr(row, "native_gene_id", "") else ""
            nsym = _clean_gene_token(str(row.native_symbol)).upper() if getattr(row, "native_symbol", "") else ""
            ens_raw = str(getattr(row, "native_ensembl_ids", "")).strip()
            ens_tokens = [
                _clean_gene_token(e).upper()
                for e in ens_raw.split(";")
                if e.strip()
            ] if ens_raw else []
            for tok in (ngid, nsym, *ens_tokens):
                if not tok:
                    continue
                prev = self._lookup.get(tok)
                if prev is None or (tier < prev[1]) or (tier == prev[1] and conf > prev[2]):
                    self._lookup[tok] = entry
            if nsym:
                self._feature_members[feat_id].append(nsym)
            elif ngid:
                self._feature_members[feat_id].append(ngid)

    @classmethod
    def from_dataframe(
        cls,
        species: str,
        df: pd.DataFrame,
        min_tier: int = 3,
        min_confidence: float = 0.0,
    ) -> "FeatureMapper":
        sp = canonicalize_species(species)
        sub = df[df["species"].astype(str).str.lower() == sp].copy()
        rel = str(sub["source_release"].iloc[0]) if ("source_release" in sub.columns and len(sub) > 0) else ""
        return cls(sp, sub, min_tier=min_tier, min_confidence=min_confidence, source_release=rel)

    @classmethod
    def load(
        cls,
        species: str,
        min_tier: int = 3,
        min_confidence: float = 0.0,
        map_path: Optional[Path | str] = None,
    ) -> "FeatureMapper":
        """Load a FeatureMapper for `species` from an explicit, env-configured, bundled, or cached map."""
        path = _resolve_panther_map_path(map_path)
        df = _load_map_df_cached(path)
        return cls.from_dataframe(species, df, min_tier=min_tier, min_confidence=min_confidence)

    def map_genes(self, genes: Sequence[str]) -> pd.DataFrame:
        """Map an ordered sequence of native gene tokens to (feature_id, tier, confidence, family, subfamily)."""
        rows: List[Dict[str, object]] = []
        for raw in genes:
            tok = _clean_gene_token(str(raw)).upper()
            hit = self._lookup.get(tok)
            if hit is None:
                rows.append(
                    {
                        "gene": str(raw),
                        "feature_id": None,
                        "tier": 0,
                        "confidence": 0.0,
                        "panther_family": "",
                        "panther_subfamily": "",
                    }
                )
            else:
                feat_id, tier, conf, fam, sf = hit
                rows.append(
                    {
                        "gene": str(raw),
                        "feature_id": feat_id,
                        "tier": tier,
                        "confidence": conf,
                        "panther_family": fam,
                        "panther_subfamily": sf,
                    }
                )
        return pd.DataFrame(rows)

    def collapse_counts(
        self,
        X: np.ndarray | sp.spmatrix | pd.DataFrame,
        genes: Sequence[str],
    ) -> Tuple[np.ndarray | sp.csr_matrix, List[str], pd.Series]:
        """Sum RAW COUNTS of all genes sharing a `feature_id`. Normalize (CPM) AFTER collapsing.

        When `X` is a `(n_obs, n_genes)` array or sparse matrix (e.g. scRNA-seq cells x genes),
        returns `(X_features, feature_ids, confidences)` with shape `(n_obs, n_features)`.
        When multiple native genes map to the same feature ID, raw counts are summed and
        feature confidence is set to `max(confidence)` among contributing genes.
        """
        g_list = [str(g) for g in genes]
        n_g = len(g_list)
        if isinstance(X, pd.DataFrame):
            X_mat = sp.csr_matrix(X.to_numpy(dtype=np.float64))
        elif sp.issparse(X):
            X_mat = sp.csr_matrix(X, dtype=np.float64)
        else:
            X_mat = sp.csr_matrix(np.asarray(X, dtype=np.float64))

        if X_mat.shape[1] != n_g:
            raise ValueError(
                f"Shape mismatch in collapse_counts: X has {X_mat.shape[1]} columns, expected {n_g} genes."
            )

        mapping = self.map_genes(g_list)
        feat_to_cols: Dict[str, List[int]] = defaultdict(list)
        feat_conf: Dict[str, float] = {}
        for col_idx, row in enumerate(mapping.itertuples(index=False)):
            fid = row.feature_id
            if fid is None or not isinstance(fid, str):
                continue
            feat_to_cols[fid].append(col_idx)
            c = float(row.confidence)
            if fid not in feat_conf or c > feat_conf[fid]:
                feat_conf[fid] = c

        feature_ids = sorted(feat_to_cols.keys())
        if not feature_ids:
            empty_arr = np.zeros((X_mat.shape[0], 0), dtype=np.float64)
            return empty_arr, [], pd.Series(dtype=np.float64, name="confidence")

        row_ind: List[int] = []
        col_ind: List[int] = []
        for f_idx, fid in enumerate(feature_ids):
            for c_idx in feat_to_cols[fid]:
                row_ind.append(c_idx)
                col_ind.append(f_idx)
        data = np.ones(len(row_ind), dtype=np.float64)
        agg_mat = sp.csr_matrix((data, (row_ind, col_ind)), shape=(n_g, len(feature_ids)), dtype=np.float64)
        X_feat_sp = (X_mat @ agg_mat).tocsr()

        confs = pd.Series([feat_conf[fid] for fid in feature_ids], index=feature_ids, dtype=np.float64, name="confidence")
        if isinstance(X, np.ndarray):
            return X_feat_sp.toarray(), feature_ids, confs
        return X_feat_sp, feature_ids, confs

    def collapse_bulk_df(self, bulk_df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.Series]:
        """Collapse a `genes x samples` raw-count bulk DataFrame by summing genes sharing a feature_id."""
        genes = [str(g) for g in bulk_df.index]
        X_num = bulk_df.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=np.float64).T
        X_feat, feat_ids, confs = self.collapse_counts(X_num, genes)
        if isinstance(X_feat, np.ndarray):
            arr = X_feat.T
        else:
            arr = X_feat.toarray().T
        out_df = pd.DataFrame(arr, index=pd.Index(feat_ids, name="feature_id"), columns=bulk_df.columns)
        return out_df, confs

    def tier_report(self, genes: Sequence[str], expr_totals: Optional[np.ndarray] = None) -> pd.DataFrame:
        """Summarize gene counts and (optionally) cumulative expression share per feature tier."""
        m = self.map_genes(genes)
        totals = np.asarray(expr_totals, dtype=np.float64) if expr_totals is not None else None
        if totals is not None and len(totals) != len(m):
            raise ValueError("expr_totals length must match genes length.")
        grand_expr = float(np.sum(np.maximum(totals, 0.0))) if totals is not None else 0.0

        rows = []
        cum_genes = 0
        cum_expr = 0.0
        n_tot = max(len(m), 1)
        for tier_val, label in ((1, "tier1_ncbi_1to1"), (2, "tier2_panther_ldo"), (3, "tier3_panther_subfamily"), (0, "unmapped")):
            mask = m["tier"].to_numpy(dtype=int) == tier_val
            n_g = int(np.sum(mask))
            if tier_val > 0:
                cum_genes += n_g
            expr_share = np.nan
            cum_expr_share = np.nan
            if totals is not None and grand_expr > 0.0:
                t_expr = float(np.sum(np.maximum(totals[mask], 0.0)))
                expr_share = t_expr / grand_expr
                if tier_val > 0:
                    cum_expr += t_expr
                    cum_expr_share = cum_expr / grand_expr
                else:
                    cum_expr_share = 1.0
            rows.append(
                {
                    "tier": tier_val,
                    "label": label,
                    "n_genes": n_g,
                    "gene_frac": n_g / n_tot,
                    "cum_mapped_genes": cum_genes if tier_val > 0 else cum_genes,
                    "expr_frac": expr_share,
                    "cum_expr_frac": cum_expr_share,
                }
            )
        return pd.DataFrame(rows)
