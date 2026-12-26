"""Cross-species ortholog mapping anchored on official NCBI Gene Orthologs and gene_info."""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from importlib import resources
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd


def _default_ortholog_path() -> Path:
    try:
        pkg_path = Path(
            str(
                resources.files("phylodeconv")
                .joinpath("_data")
                .joinpath("orthologs")
                .joinpath("vertebrate_orthologs_ncbi.tsv.gz")
            )
        )
        if pkg_path.exists():
            return pkg_path
    except Exception:
        pass
    repo_path = Path(__file__).resolve().parents[2] / "data" / "orthologs" / "vertebrate_orthologs_ncbi.tsv.gz"
    if repo_path.exists():
        return repo_path
    return Path(__file__).resolve().parent / "_data" / "orthologs" / "vertebrate_orthologs_ncbi.tsv.gz"


DEFAULT_ORTHOLOG_PATH = _default_ortholog_path()

SUPPORTED_SPECIES: Dict[str, Dict[str, str]] = {
    "human": {"scientific_name": "Homo sapiens", "taxid": "9606", "clade": "Euarchontoglires/Primates"},
    "cattle": {"scientific_name": "Bos taurus", "taxid": "9913", "clade": "Laurasiatheria/Ruminantia"},
    "swine": {"scientific_name": "Sus scrofa", "taxid": "9823", "clade": "Laurasiatheria/Suina"},
    "goat": {"scientific_name": "Capra hircus", "taxid": "9925", "clade": "Laurasiatheria/Ruminantia"},
    "sheep": {"scientific_name": "Ovis aries", "taxid": "9940", "clade": "Laurasiatheria/Ruminantia"},
    "mouse": {"scientific_name": "Mus musculus", "taxid": "10090", "clade": "Euarchontoglires/Rodentia"},
    "hamster": {"scientific_name": "Mesocricetus auratus", "taxid": "10036", "clade": "Euarchontoglires/Rodentia"},
    "guinea_pig": {"scientific_name": "Cavia porcellus", "taxid": "10141", "clade": "Euarchontoglires/Rodentia"},
    "horse": {"scientific_name": "Equus caballus", "taxid": "9796", "clade": "Laurasiatheria/Perissodactyla"},
    "dog": {"scientific_name": "Canis lupus familiaris", "taxid": "9615", "clade": "Laurasiatheria/Carnivora"},
    "chicken": {"scientific_name": "Gallus gallus", "taxid": "9031", "clade": "Aves/Galliformes"},
}

SPECIES_ALIASES: Dict[str, str] = {
    "hsapiens": "human", "homo_sapiens": "human", "homo sapiens": "human", "9606": "human",
    "btaurus": "cattle", "bos_taurus": "cattle", "bos taurus": "cattle", "cow": "cattle", "bovine": "cattle", "9913": "cattle",
    "sscrofa": "swine", "sus_scrofa": "swine", "sus scrofa": "swine", "pig": "swine", "porcine": "swine", "9823": "swine",
    "chircus": "goat", "capra_hircus": "goat", "capra hircus": "goat", "caprine": "goat", "9925": "goat",
    "oaries": "sheep", "ovis_aries": "sheep", "ovis aries": "sheep", "ovine": "sheep", "9940": "sheep",
    "mmusculus": "mouse", "mus_musculus": "mouse", "mus musculus": "mouse", "mice": "mouse", "murine": "mouse", "10090": "mouse",
    "mauratus": "hamster", "mesocricetus_auratus": "hamster", "mesocricetus auratus": "hamster", "syrian_hamster": "hamster", "golden_hamster": "hamster", "10036": "hamster",
    "cporcellus": "guinea_pig", "cavia_porcellus": "guinea_pig", "cavia porcellus": "guinea_pig", "guineapig": "guinea_pig", "guinea pig": "guinea_pig", "10141": "guinea_pig",
    "ecaballus": "horse", "equus_caballus": "horse", "equus caballus": "horse", "equine": "horse", "9796": "horse",
    "clfamiliaris": "dog", "canis_lupus_familiaris": "dog", "canis lupus familiaris": "dog", "canine": "dog", "9615": "dog",
    "ggallus": "chicken", "gallus_gallus": "chicken", "gallus gallus": "chicken", "avian": "chicken", "9031": "chicken",
}

# Module-level cache keyed by (resolved_path, mtime_ns, size) for instant reuse
_INDEX_CACHE: Dict[Tuple[str, int, int], Dict[str, object]] = {}


def canonicalize_species(species: str) -> str:
    key = species.strip().lower()
    if key in SUPPORTED_SPECIES:
        return key
    if key in SPECIES_ALIASES:
        return SPECIES_ALIASES[key]
    raise ValueError(f"Unsupported species '{species}'. Supported: {sorted(SUPPORTED_SPECIES)}")


def _clean_gene_token(token: str) -> str:
    t = str(token).strip().strip('"').strip("'")
    if t.lower().startswith("gene-"):
        t = t[5:]
    tu = t.upper()
    # Case-insensitive Ensembl version stripping (e.g., ensbtag0000001.2 -> ENSBTAG0000001)
    if tu.startswith("ENS") and "." in tu:
        return tu.split(".", 1)[0]
    if tu.startswith("ENS"):
        return tu
    return t


@dataclass
class MappingStats:
    species: str
    n_input_genes: int
    n_mapped_genes: int
    n_unique_targets: int
    mapped_fraction: float
    n_symbol_fallback: int = 0
    n_collapsed_duplicates: int = 0


def _load_and_index(table_path: Path) -> Dict[str, object]:
    resolved = str(table_path.resolve())
    st = table_path.stat()
    cache_key = (resolved, st.st_mtime_ns, st.st_size)
    if cache_key in _INDEX_CACHE:
        return _INDEX_CACHE[cache_key]

    ens_to_native: Dict[str, Dict[str, str]] = defaultdict(dict)
    ens_to_hum_sets: Dict[str, Dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    sym_to_hum_sets: Dict[str, Dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    ens_to_hum_canon: Dict[str, Dict[str, str]] = defaultdict(dict)
    sym_to_hum_canon: Dict[str, Dict[str, str]] = defaultdict(dict)
    hum_to_native: Dict[str, Dict[str, str]] = defaultdict(dict)
    known_human_syms: set[str] = set()
    known_human_strict_syms: set[str] = set()

    opener = gzip.open if table_path.suffix == ".gz" else open
    with opener(table_path, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        col = {name: i for i, name in enumerate(header)}
        i_sp = col["species"]
        i_ns = col["native_symbol"]
        i_eid = col["native_ensembl_ids"]
        i_hs = col["human_symbol"]
        i_ot = col["orthology_type"]
        i_gt = col.get("gene_type", -1)

        for row in reader:
            if len(row) <= max(i_sp, i_ns, i_eid, i_hs, i_ot):
                continue
            sp = row[i_sp]
            nsym = row[i_ns]
            hsym = row[i_hs]
            otype = row[i_ot]
            eids_raw = row[i_eid]
            gtype = row[i_gt] if i_gt >= 0 and i_gt < len(row) else ""

            if sp == "human" and nsym:
                nsu = nsym.upper()
                known_human_syms.add(nsu)
                if gtype in ("protein-coding", "other"):
                    known_human_strict_syms.add(nsu)

            is_1to1 = otype in ("ortholog_one2one", "self")
            if eids_raw:
                for eid in eids_raw.split(";"):
                    if not eid:
                        continue
                    eid_u = eid.upper()
                    if nsym and eid_u not in ens_to_native[sp]:
                        ens_to_native[sp][eid_u] = nsym
                    if hsym and is_1to1:
                        ens_to_hum_sets[sp][eid_u].add(hsym.upper())
                        ens_to_hum_canon[sp][eid_u] = hsym

            if nsym and hsym and is_1to1:
                nsu = nsym.upper()
                hsu = hsym.upper()
                sym_to_hum_sets[sp][nsu].add(hsu)
                sym_to_hum_canon[sp][nsu] = hsym
                if hsu not in hum_to_native[sp]:
                    hum_to_native[sp][hsu] = nsym

    # Drop multi-mapping (ambiguous) Ensembl IDs & native symbols instead of silent last-row overwrite
    ens_to_human_1to1: Dict[str, Dict[str, str]] = {}
    sym_to_human_1to1: Dict[str, Dict[str, str]] = {}
    collision_counts: Dict[str, Dict[str, int]] = {}
    ambiguous_eids: Dict[str, set[str]] = {}
    ambiguous_syms: Dict[str, set[str]] = {}

    all_species = set(ens_to_native.keys()) | set(sym_to_hum_sets.keys())
    for sp in all_species:
        e_amb = {eid for eid, hset in ens_to_hum_sets[sp].items() if len(hset) > 1}
        s_amb = {sym for sym, hset in sym_to_hum_sets[sp].items() if len(hset) > 1}
        ambiguous_eids[sp] = e_amb
        ambiguous_syms[sp] = s_amb
        ens_to_human_1to1[sp] = {
            eid: ens_to_hum_canon[sp][eid]
            for eid in ens_to_hum_sets[sp]
            if eid not in e_amb
        }
        sym_to_human_1to1[sp] = {
            sym: sym_to_hum_canon[sp][sym]
            for sym in sym_to_hum_sets[sp]
            if sym not in s_amb
        }
        collision_counts[sp] = {
            "ambiguous_ensembl_ids": len(e_amb),
            "ambiguous_symbols": len(s_amb),
        }

    bundle: Dict[str, object] = {
        "ens_to_native": dict(ens_to_native),
        "ens_to_human_1to1": ens_to_human_1to1,
        "sym_to_human_1to1": sym_to_human_1to1,
        "hum_to_native": dict(hum_to_native),
        "known_human_syms": known_human_syms,
        "known_human_strict_syms": known_human_strict_syms,
        "collision_counts": collision_counts,
        "ambiguous_eids": ambiguous_eids,
        "ambiguous_syms": ambiguous_syms,
    }
    _INDEX_CACHE[cache_key] = bundle
    return bundle


class OrthologMapper:
    """Maps species-native Ensembl IDs and gene symbols to canonical native or human 1:1 ortholog symbols.

    By default, `allow_symbol_match=False` enforces strict NCBI `ortholog_one2one` mappings and
    excludes ambiguous multi-mapping Ensembl IDs / symbols.
    """

    def __init__(self, table_path: Optional[Path | str] = None):
        self.table_path = Path(table_path) if table_path is not None else _default_ortholog_path()
        if not self.table_path.exists():
            raise FileNotFoundError(f"Ortholog table not found: {self.table_path}")
        bundle = _load_and_index(self.table_path)
        self._ens_to_native: Dict[str, Dict[str, str]] = bundle["ens_to_native"]  # type: ignore[assignment]
        self._ens_to_human_1to1: Dict[str, Dict[str, str]] = bundle["ens_to_human_1to1"]  # type: ignore[assignment]
        self._sym_to_human_1to1: Dict[str, Dict[str, str]] = bundle["sym_to_human_1to1"]  # type: ignore[assignment]
        self._human_to_native_1to1: Dict[str, Dict[str, str]] = bundle["hum_to_native"]  # type: ignore[assignment]
        self._known_human_syms: set[str] = bundle["known_human_syms"]  # type: ignore[assignment]
        self._known_human_strict_syms: set[str] = bundle["known_human_strict_syms"]  # type: ignore[assignment]
        self.collision_counts: Dict[str, Dict[str, int]] = bundle["collision_counts"]  # type: ignore[assignment]
        self.ambiguous_ensembl_ids: Dict[str, set[str]] = bundle["ambiguous_eids"]  # type: ignore[assignment]
        self.ambiguous_symbols: Dict[str, set[str]] = bundle["ambiguous_syms"]  # type: ignore[assignment]
        self._df_cache: Optional[pd.DataFrame] = None

    @property
    def df(self) -> pd.DataFrame:
        """Lazily load the underlying ortholog table as a DataFrame when explicitly requested."""
        if self._df_cache is None:
            self._df_cache = pd.read_csv(self.table_path, sep="\t", dtype=str).fillna("")
        return self._df_cache

    def map_to_native_symbols(
        self,
        gene_ids: Iterable[str],
        species: str,
        fallback_symbols: Optional[Iterable[str]] = None,
    ) -> List[str]:
        """Resolve Ensembl IDs (when present) to official NCBI native symbols."""
        sp = canonicalize_species(species)
        e2n = self._ens_to_native.get(sp, {})
        fb_list = list(fallback_symbols) if fallback_symbols is not None else None
        out: List[str] = []
        for idx, raw in enumerate(gene_ids):
            tok = _clean_gene_token(raw)
            tok_u = tok.upper()
            if tok_u in e2n and e2n[tok_u]:
                out.append(e2n[tok_u])
            elif fb_list is not None:
                fb = _clean_gene_token(fb_list[idx])
                fb_u = fb.upper()
                if fb_u in e2n and e2n[fb_u]:
                    out.append(e2n[fb_u])
                else:
                    out.append(fb if fb else tok)
            else:
                out.append(tok)
        return out

    def map_genes_to_human(
        self,
        gene_ids: Iterable[str],
        species: str,
        fallback_symbols: Optional[Iterable[str]] = None,
        allow_symbol_match: bool = False,
        allow_unknown_human_symbols: bool = False,
    ) -> Tuple[List[Optional[str]], MappingStats]:
        """Map species gene IDs/symbols to human HGNC ortholog symbols.

        Args:
            allow_symbol_match: If False (default), enforces strict NCBI `ortholog_one2one`
                mappings only. If True, falls back to exact uppercase matches against known
                human protein-coding/`other` (IG/TCR) symbols when absent from NCBI 1:1.
            allow_unknown_human_symbols: If False (default), unrecognized non-ENSG human
                tokens return None instead of inflating mapped_fraction.
        """
        sp = canonicalize_species(species)
        e2h = self._ens_to_human_1to1.get(sp, {})
        s2h = self._sym_to_human_1to1.get(sp, {})
        g_list = list(gene_ids)
        fb_list = list(fallback_symbols) if fallback_symbols is not None else None

        mapped: List[Optional[str]] = []
        n_sym_fb = 0

        for i, raw in enumerate(g_list):
            tok = _clean_gene_token(raw)
            fb = _clean_gene_token(fb_list[i]) if fb_list is not None else ""
            tok_u = tok.upper()
            fb_u = fb.upper()
            target: Optional[str] = None

            if sp == "human":
                if tok_u in e2h:
                    target = e2h[tok_u].upper()
                elif fb_u and fb_u in self._known_human_syms:
                    target = fb_u
                elif tok_u in self._known_human_syms:
                    target = tok_u
                elif allow_unknown_human_symbols:
                    if fb_u and not fb_u.startswith("ENSG"):
                        target = fb_u
                    elif tok_u and not tok_u.startswith("ENSG"):
                        target = tok_u
            else:
                # Priority 1: Unambiguous NCBI Ensembl -> 1:1 Human Ortholog
                if tok_u in e2h:
                    target = e2h[tok_u].upper()
                elif fb_u and fb_u in e2h:
                    target = e2h[fb_u].upper()
                # Priority 2: Unambiguous NCBI Native Symbol -> 1:1 Human Ortholog
                elif tok_u in s2h:
                    target = s2h[tok_u].upper()
                elif fb_u and fb_u in s2h:
                    target = s2h[fb_u].upper()
                # Priority 3 (opt-in): Conserved symbol match against protein-coding / IG / TCR symbols
                elif allow_symbol_match:
                    cand = fb_u if (fb_u and not fb_u.startswith(("ENS", "LOC", "RF"))) else tok_u
                    if cand and not cand.startswith(("ENS", "LOC", "RF")) and cand in self._known_human_strict_syms:
                        target = cand
                        n_sym_fb += 1
            mapped.append(target)

        n_mapped = sum(x is not None for x in mapped)
        n_unique = len({x for x in mapped if x is not None})
        stats = MappingStats(
            species=sp,
            n_input_genes=len(g_list),
            n_mapped_genes=n_mapped,
            n_unique_targets=n_unique,
            mapped_fraction=n_mapped / max(len(g_list), 1),
            n_symbol_fallback=n_sym_fb,
            n_collapsed_duplicates=n_mapped - n_unique,
        )
        return mapped, stats

    def map_expression_df_to_human(
        self,
        expr_df: pd.DataFrame,
        species: str,
        agg: str = "sum",
        allow_symbol_match: bool = False,
        allow_unknown_human_symbols: bool = False,
        sort: bool = True,
    ) -> Tuple[pd.DataFrame, MappingStats]:
        """Map a genes x samples expression DataFrame to human ortholog symbols."""
        mapped, stats = self.map_genes_to_human(
            expr_df.index.astype(str),
            species=species,
            allow_symbol_match=allow_symbol_match,
            allow_unknown_human_symbols=allow_unknown_human_symbols,
        )
        keep_mask = np.array([m is not None for m in mapped], dtype=bool)
        sub = expr_df.loc[keep_mask].apply(pd.to_numeric, errors="coerce").astype(np.float64)
        sub.index = pd.Index([m for m in mapped if m is not None], name="human_symbol")
        if agg == "sum":
            out = sub.groupby(level=0, sort=sort).sum()
        elif agg == "mean":
            out = sub.groupby(level=0, sort=sort).mean()
        else:
            raise ValueError(f"Unsupported aggregation '{agg}'; choose 'sum' or 'mean'.")
        return out, stats

    def map_human_to_native(self, human_symbols: Iterable[str], target_species: str) -> Dict[str, str]:
        sp = canonicalize_species(target_species)
        h2n = self._human_to_native_1to1.get(sp, {})
        return {h: h2n[h.upper()] for h in human_symbols if h.upper() in h2n}
