"""Command-line interface for phylodeconv."""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path
from typing import Iterable, List, Optional

import pandas as pd

from . import __version__
from .batch import BatchCorrector
from .deconv import DWLSDeconvolver, MuSiCDeconvolver, NNLSDeconvolver, NuSVRDeconvolver
from .featuremap import FeatureMapper
from .io import list_signatures, load_donor_metadata, load_manifest, load_signature, load_variance, normalize_cpm
from .orthologs import OrthologMapper, canonicalize_species
from .panther_fetch import (
    DEFAULT_PANTHER_RELEASE,
    build_panther_map,
    default_panther_map_path,
    download_panther_release,
)
from .phylo import PhyloDeconvolver
from .purify import purify_expression
from .signature import SignatureBuilder
from .states import overlay_cell_states

_SOLVER_ALIASES = {
    "nu-svr": "nu-svr",
    "nusvr": "nu-svr",
    "nu_svr": "nu-svr",
    "nnls": "nnls",
    "dwls": "dwls",
    "music": "music",
}


class CLIError(Exception):
    """Expected user-facing CLI error reported cleanly with exit code 2."""


def _parse_cell_size_arg(val: str) -> Optional[str]:
    v = str(val).strip().lower()
    if v in ("none", "off", "mrna", "raw"):
        return None
    if v in ("leukocyte_default", "default", "leukocyte"):
        return "leukocyte_default"
    raise CLIError(f"Invalid --cell-size-factors '{val}'. Choose 'leukocyte_default' or 'none'.")


def _parse_spike_cap_arg(val: Optional[str]) -> Optional[float | str]:
    if val is None:
        return None
    v = str(val).strip().lower()
    if v in ("none", "off", ""):
        return None
    if v == "auto_cross_species":
        return "auto_cross_species"
    try:
        qf = float(v)
    except ValueError as exc:
        raise CLIError(f"Invalid --spike-cap-q '{val}': expected 'none', 'auto_cross_species', or float in (0.5, 1.0).") from exc
    if not (0.5 < qf < 1.0):
        raise CLIError(f"--spike-cap-q must be in (0.5, 1.0); got {qf}.")
    return qf


def _read_table(path: str) -> pd.DataFrame:
    """Read CSV/TSV (optionally gzipped) with automatic delimiter sniffing and clean errors."""
    p = Path(path)
    if not p.exists():
        raise CLIError(f"Input file not found: {path}")
    if not p.is_file():
        raise CLIError(f"Input path is not a file: {path}")
    if p.stat().st_size == 0:
        raise CLIError(f"Unreadable or empty table '{path}': file is 0 bytes.")
    opener = gzip.open if path.endswith(".gz") else open
    sep = "\t"
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as f:
            sample = f.read(4096)
        if not sample.strip():
            raise CLIError(f"Unreadable or empty table '{path}': file contains only whitespace.")
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
            sep = dialect.delimiter
        except csv.Error:
            sep = "\t" if path.endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz")) else ","
        df = pd.read_csv(path, sep=sep, index_col=0)
    except CLIError:
        raise
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, OSError, EOFError) as exc:
        raise CLIError(f"Unreadable or empty table '{path}': {exc}") from exc
    if df.shape[0] == 0 or df.shape[1] == 0:
        raise CLIError(f"Unreadable or empty table '{path}': parsed shape is {df.shape}.")
    return df


def _check_transposed(bulk: pd.DataFrame, target_genes: Iterable[str], context: str) -> None:
    """Detect samples x genes orientation by comparing row vs column overlap with target genes."""
    tset = {str(g).upper() for g in target_genes}
    if not tset:
        return
    row_ov = len({str(g).upper() for g in bulk.index}.intersection(tset))
    col_ov = len({str(g).upper() for g in bulk.columns}.intersection(tset))
    min_col_hits = max(10, min(20, len(tset) // 2))
    if row_ov < 5 and col_ov >= min_col_hits:
        raise CLIError(
            f"Bulk matrix appears to be samples x genes for {context} "
            f"(row overlap={row_ov}, column overlap={col_ov}); did you mean to transpose?"
        )


def _emit_fit_summary(stats_df: Optional[pd.DataFrame]) -> int:
    """Print one-line fit-quality summary to stderr and return number of flagged samples."""
    if stats_df is None or "fit_ok" not in stats_df.columns:
        return 0
    bad_rows = stats_df[~stats_df["fit_ok"].astype(bool)]
    n_bad = len(bad_rows)
    n_tot = len(stats_df)
    if n_bad > 0:
        vc = bad_rows["fit_flag"].value_counts().to_dict()
        detail = ", ".join(f"{k}={int(v)}" for k, v in sorted(vc.items()))
        print(f"{n_bad}/{n_tot} samples flagged ({detail})", file=sys.stderr)
    else:
        print(f"0/{n_tot} samples flagged (all fit_ok=True)", file=sys.stderr)
    return n_bad


def _run_command(args: argparse.Namespace) -> int:
    if args.command == "list-references":
        df = list_signatures()
        print(df.to_string(index=False))
        return 0

    if args.command == "manifest":
        df = load_donor_metadata() if args.donors else load_manifest()
        print(df.to_string(index=False))
        return 0

    if args.command == "build-signature":
        counts_df = _read_table(args.counts)
        meta_df = _read_table(args.labels)
        if args.label_col not in meta_df.columns:
            raise CLIError(
                f"Label column '{args.label_col}' (default: 'cell_type') not found in '{args.labels}'. "
                f"Available columns: {list(meta_df.columns)}"
            )
        if args.donor_col and args.donor_col not in meta_df.columns:
            raise CLIError(
                f"Donor column '{args.donor_col}' not found in '{args.labels}'. "
                f"Available columns: {list(meta_df.columns)}"
            )
        common_cells = counts_df.columns.intersection(meta_df.index)
        if len(common_cells) == 0:
            raise CLIError(
                "No overlapping cell barcodes between --counts columns and --labels index."
            )
        counts_sub = counts_df[common_cells].T.to_numpy(dtype=float)
        gene_names = list(counts_df.index)
        labels = meta_df.loc[common_cells, args.label_col].astype(str).tolist()
        donors = meta_df.loc[common_cells, args.donor_col].astype(str).tolist() if args.donor_col else None
        builder = SignatureBuilder(
            g_min=args.g_min,
            g_max=args.g_max,
            g_step=args.g_step,
            selection_metric=args.selection_metric,
            exclude_unannotated=args.exclude_unannotated,
            exclude_isgs=args.exclude_isgs,
        )
        res_sig = builder.build(counts_sub, gene_names, labels, donors=donors)
        res_sig.signature.to_csv(args.output, sep="\t")
        extra = ""
        if args.output_variance:
            if donors is None:
                raise CLIError("--output-variance requires --donor-col.")
            var_df = MuSiCDeconvolver.compute_cross_subject_variance(
                counts_sub,
                gene_names,
                labels,
                donors,
                signature_genes=list(res_sig.signature.index),
                signature_cell_types=list(res_sig.signature.columns),
            )
            var_df.to_csv(args.output_variance, sep="\t")
            extra = f" | variance={var_df.shape} -> {args.output_variance}"
        print(
            f"Built signature {res_sig.signature.shape} (best_g={res_sig.best_g}, "
            f"kappa_{res_sig.selection_metric}={res_sig.best_condition_number:.2f}, "
            f"method={res_sig.de_method}) -> {args.output}{extra}"
        )
        return 0

    if args.command == "map-orthologs":
        bulk = _read_table(args.bulk)
        sp = canonicalize_species(args.species)
        if args.tier_report:
            fmapper = FeatureMapper.load(sp, min_tier=args.min_tier, map_path=args.panther_map)
            num = bulk.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)
            totals = num.sum(axis=1)
            rep = fmapper.tier_report(bulk.index.astype(str).tolist(), expr_totals=totals)
            mapped, _ = fmapper.collapse_bulk_df(bulk)
            mapped.to_csv(args.output, sep="\t")
            if args.tier_report != "-":
                rep.to_csv(args.tier_report, sep="\t", index=False)
            print(rep.to_string(index=False), file=sys.stderr)
            print(
                f"Mapped {int(rep.loc[rep['tier'] > 0, 'n_genes'].sum())}/{len(bulk)} genes "
                f"-> {mapped.shape[0]} tiered features (min_tier={args.min_tier}) -> {args.output}"
            )
            return 0
        mapper = OrthologMapper()
        mapped, stats = mapper.map_expression_df_to_human(
            bulk, species=sp, agg=args.agg, allow_symbol_match=args.allow_symbol_match
        )
        if stats.n_mapped_genes == 0:
            _, col_stats = mapper.map_genes_to_human(bulk.columns.astype(str), species=sp, allow_symbol_match=args.allow_symbol_match)
            if col_stats.n_mapped_genes >= 10:
                raise CLIError(
                    f"Bulk matrix appears to be samples x genes for species '{sp}' "
                    f"(row mapped=0, column mapped={col_stats.n_mapped_genes}); did you mean to transpose?"
                )
        mapped.to_csv(args.output, sep="\t")
        print(
            f"Mapped {stats.n_mapped_genes}/{stats.n_input_genes} ({stats.mapped_fraction:.1%}) "
            f"-> {stats.n_unique_targets} unique human symbols "
            f"(symbol_fallback={stats.n_symbol_fallback}, collapsed={stats.n_collapsed_duplicates}) -> {args.output}"
        )
        return 0

    if args.command == "deconvolve":
        bulk = _read_table(args.bulk)
        sig = _read_table(args.signature) if args.signature else load_signature(args.species, gene_space=args.gene_space)
        feature_weights: Optional[pd.Series] = None
        if args.gene_space == "panther":
            fmapper = FeatureMapper.load(args.species, min_tier=args.min_tier, map_path=args.panther_map)
            bulk_collapsed, feature_weights = fmapper.collapse_bulk_df(bulk)
            if bulk_collapsed.shape[0] > 0:
                bulk = bulk_collapsed
        _check_transposed(bulk, sig.index, f"signature ({args.species}/{args.gene_space})")
        if args.normalize_cpm:
            bulk = normalize_cpm(bulk)

        solver_key = _SOLVER_ALIASES[args.solver]
        include_unk = bool(args.include_unknown or args.tme_mode)
        csf = _parse_cell_size_arg(args.cell_size_factors)
        cap_q_raw = _parse_spike_cap_arg(args.spike_cap_q)
        cap_q: Optional[float] = None if cap_q_raw in (None, "auto_cross_species") else float(cap_q_raw)

        common_kwargs = dict(
            include_unknown=include_unk,
            cell_size_factors=csf,
            signature_spike_cap_q=cap_q,
            platform=args.platform,
            resolution=args.resolution,
            tme_mode=bool(args.tme_mode),
        )
        cross_subject_var: Optional[pd.DataFrame] = None
        dec: NuSVRDeconvolver | NNLSDeconvolver | DWLSDeconvolver | MuSiCDeconvolver
        if solver_key == "nnls":
            dec = NNLSDeconvolver(**common_kwargs)
        elif solver_key == "dwls":
            dec = DWLSDeconvolver(**common_kwargs)
        elif solver_key == "music":
            dec = MuSiCDeconvolver(**common_kwargs)
            if args.variance_file:
                cross_subject_var = _read_table(args.variance_file)
            elif args.use_builtin_variance and not args.signature:
                cross_subject_var = load_variance(args.species, gene_space=args.gene_space)
        else:
            dec = NuSVRDeconvolver(
                n_permutations=args.permutations,
                variance_weight_gamma=args.gamma,
                backend=args.backend,
                weight_mode=args.weight_mode,
                nu_selection=args.nu_selection,
                perm_mode=args.perm_mode,
                **common_kwargs,
            )

        if args.batch_mode == "s_mode":
            res = BatchCorrector(dec).deconvolve_s_mode(
                bulk, sig, cross_subject_var=cross_subject_var, feature_weights=feature_weights
            )
        elif args.batch_mode == "b_mode":
            res = BatchCorrector(dec).deconvolve_b_mode(
                bulk, sig, cross_subject_var=cross_subject_var, feature_weights=feature_weights
            )
        elif isinstance(dec, MuSiCDeconvolver):
            res = dec.deconvolve(bulk, sig, cross_subject_var=cross_subject_var, feature_weights=feature_weights)
        else:
            res = dec.deconvolve(bulk, sig, feature_weights=feature_weights)

        out = pd.concat([res.fractions, res.stats], axis=1)
        out.to_csv(args.output, sep="\t")
        n_bad = _emit_fit_summary(res.stats)
        print(f"Wrote {out.shape[0]} samples x {res.fractions.shape[1]} cell types to {args.output} ({res.method})")
        if args.strict_fit and n_bad > 0:
            return 3
        return 0

    if args.command == "phylo-deconvolve":
        bulk = _read_table(args.bulk)
        tgt = canonicalize_species(args.target_species)
        avail = list_signatures()
        ref_space = "panther" if args.gene_space == "panther" else "ortholog"
        orth_rows = avail[(avail["gene_space"] == ref_space) & (~avail["species"].isin(["pan_species", "pan_mammal"]))]
        if orth_rows.empty:
            raise CLIError(
                f"No built-in reference signatures found for gene_space='{ref_space}'. "
                "Built-in references ship 'native' and 'ortholog'; build 'panther' signatures on demand."
            )
        sigs = {r["species"]: load_signature(r["species"], gene_space=ref_space) for _, r in orth_rows.iterrows()}

        all_orth_genes: set[str] = set()
        for sdf in sigs.values():
            all_orth_genes.update(str(g) for g in sdf.index)
        already_mapped = bool(args.already_human_orthologs)
        if args.gene_space == "panther" and not already_mapped:
            fmapper = FeatureMapper.load(tgt, min_tier=args.min_tier, map_path=args.panther_map)
            bulk, _ = fmapper.collapse_bulk_df(bulk)
            already_mapped = True
            _check_transposed(bulk, all_orth_genes, f"phylo-deconvolve ({tgt}/panther)")
        elif already_mapped:
            _check_transposed(bulk, all_orth_genes, f"phylo-deconvolve ({tgt})")
        else:
            mapper = OrthologMapper()
            _, r_st = mapper.map_genes_to_human(bulk.index.astype(str), species=tgt, allow_symbol_match=args.allow_symbol_match)
            if r_st.n_mapped_genes < 5:
                _, c_st = mapper.map_genes_to_human(bulk.columns.astype(str), species=tgt, allow_symbol_match=args.allow_symbol_match)
                if c_st.n_mapped_genes >= 10:
                    raise CLIError(
                        f"Bulk matrix appears to be samples x genes for target '{tgt}' "
                        f"(row mapped={r_st.n_mapped_genes}, column mapped={c_st.n_mapped_genes}); did you mean to transpose?"
                    )

        if args.normalize_cpm:
            bulk = normalize_cpm(bulk)

        excl = [s.strip() for s in args.exclude_species.split(",") if s.strip()]
        if tgt != "chicken" and not args.include_chicken and "chicken" not in excl:
            excl.append("chicken")

        csf = _parse_cell_size_arg(args.cell_size_factors)
        cap_q = _parse_spike_cap_arg(args.spike_cap_q)
        solver_key = _SOLVER_ALIASES[args.solver]
        if solver_key == "nnls":
            phylo_solver = NNLSDeconvolver(cell_size_factors=csf)
        elif solver_key == "dwls":
            phylo_solver = DWLSDeconvolver(cell_size_factors=csf)
        elif solver_key == "music":
            phylo_solver = MuSiCDeconvolver(cell_size_factors=csf)
        else:
            phylo_solver = NuSVRDeconvolver(variance_weight_gamma=args.gamma, cell_size_factors=csf)

        pdec = PhyloDeconvolver(
            ortholog_signatures=sigs,
            deconvolver=phylo_solver,
            tau_mya=args.tau_mya,
            fit_r_power=args.fit_r_power,
            batch_mode=args.batch_mode,
            allow_symbol_match=args.allow_symbol_match,
            exclude_inverted_markers=not args.keep_inverted_markers,
            signature_spike_cap_q=cap_q,
            cell_size_factors=csf,
        )
        phylo_res = pdec.deconvolve(
            bulk,
            target_species=tgt,
            mode=args.mode,
            lineage_mode=args.lineage_mode,
            already_human_orthologs=already_mapped,
            exclude_self=args.exclude_self,
            exclude_species=excl,
            n_permutations=args.permutations,
            tissue=args.tissue,
            platform=args.platform,
            resolution=args.resolution,
            include_unknown=True if args.include_unknown else None,
        )
        phylo_res.fractions.to_csv(args.output, sep="\t")
        if args.output_stats and phylo_res.summary_stats is not None:
            phylo_res.summary_stats.to_csv(args.output_stats, sep="\t")
        if args.output_sd and phylo_res.fractions_sd is not None:
            phylo_res.fractions_sd.to_csv(args.output_sd, sep="\t")
        if getattr(args, "output_states", None):
            st_res = overlay_cell_states(
                phylo_res,
                bulk,
                target_species=tgt,
                already_human_orthologs=already_mapped,
                allow_symbol_match=True,
                platform=args.platform,
            )
            st_out = st_res.scores_stabilized.copy()
            st_out.index.name = "sample"
            st_out.to_csv(args.output_states, sep="\t")
        n_bad = _emit_fit_summary(phylo_res.summary_stats)
        if phylo_res.excluded_inverted_markers:
            print(f"Excluded cross-species inverted markers: {phylo_res.excluded_inverted_markers}", file=sys.stderr)
        weights_str = {k: round(v, 4) for k, v in phylo_res.species_weights.items()}
        print(
            f"Wrote {phylo_res.fractions.shape[0]} samples x {phylo_res.fractions.shape[1]} cell types "
            f"to {args.output} (target={phylo_res.target_species}, mode={phylo_res.mode}, "
            f"lineage_mode={phylo_res.lineage_mode}, resolution={args.resolution}, weights={weights_str})"
        )
        if args.strict_fit and n_bad > 0:
            return 3
        return 0

    if args.command == "purify":
        bulk = _read_table(args.bulk)
        props = _read_table(args.proportions)
        # Drop trailing stat columns if user passed full `deconvolve` output TSV
        stat_cols = {
            "pearson_r", "raw_pearson_r", "fit_r", "linear_fit_r", "rmse", "p_value",
            "abs_score", "best_nu", "n_overlap", "coverage_expr_frac", "fit_ok", "fit_flag",
            "granulocyte_gate",
        }
        keep_cols = [c for c in props.columns if c not in stat_cols]
        props = props[keep_cols]
        prior_sig = _read_table(args.prior_signature) if args.prior_signature else None
        res_p = purify_expression(
            bulk,
            props,
            method=args.method,
            prior_signature=prior_sig,
            alpha=args.alpha,
            return_sample_gep=bool(args.sample_gep_dir),
        )
        res_p.group_gep.to_csv(args.output, sep="\t")
        if args.output_collinearity:
            res_p.collinearity.to_csv(args.output_collinearity, sep="\t")
        if args.sample_gep_dir and res_p.sample_gep:
            out_dir = Path(args.sample_gep_dir)
            out_dir.mkdir(parents=True, exist_ok=True)
            for ct, df_ct in res_p.sample_gep.items():
                df_ct.to_csv(out_dir / f"{ct}_sample_gep.tsv", sep="\t")
        n_id = int(res_p.collinearity["identifiable"].sum())
        print(
            f"Purified {res_p.group_gep.shape[0]} genes x {res_p.group_gep.shape[1]} cell types "
            f"(method={res_p.method}, cond={res_p.condition_number:.2f}, "
            f"identifiable={n_id}/{len(res_p.collinearity)}) -> {args.output}"
        )
        return 0

    if args.command == "overlay-states":
        bulk = _read_table(args.bulk)
        props = _read_table(args.proportions)
        stat_cols = {
            "pearson_r", "raw_pearson_r", "fit_r", "linear_fit_r", "rmse", "p_value",
            "abs_score", "best_nu", "n_overlap", "coverage_expr_frac", "fit_ok", "fit_flag",
            "granulocyte_gate",
        }
        props = props[[c for c in props.columns if c not in stat_cols]]

        group_labels = None
        contrast_pair = None
        if args.groups:
            gdf = _read_table(args.groups)
            gcol = args.group_col if args.group_col in gdf.columns else gdf.columns[0]
            group_labels = gdf[gcol]
        if args.contrast:
            parts = [p.strip() for p in args.contrast.split(",") if p.strip()]
            if len(parts) != 2:
                raise CLIError("--contrast must be two comma-separated group names: GROUP_A,GROUP_B")
            contrast_pair = (parts[0], parts[1])

        st_res = overlay_cell_states(
            props,
            bulk,
            target_species=args.species,
            already_human_orthologs=args.already_human_orthologs,
            min_fraction=args.min_fraction,
            min_markers=args.min_markers,
            mask_low_abundance=not args.no_mask_low_abundance,
            platform=args.platform,
            group_labels=group_labels,
            contrast=contrast_pair,
        )
        out_df = (st_res.scores_stabilized if args.stabilized else st_res.scores).copy()
        out_df.index.name = "sample"
        out_df.to_csv(args.output, sep="\t")
        if args.output_confidence:
            cdf = st_res.confidence.copy()
            cdf.index.name = "sample"
            cdf.to_csv(args.output_confidence, sep="\t")
        if args.output_summary:
            st_res.module_summary.to_csv(args.output_summary, sep="\t", index=False)
        if args.output_contrast and st_res.contrast_results is not None:
            st_res.contrast_results.to_csv(args.output_contrast, sep="\t", index=False)
        n_scored = int((st_res.module_summary["n_detected"] >= args.min_markers).sum())
        print(
            f"Overlaid {n_scored}/{len(st_res.module_summary)} immune state modules across "
            f"{out_df.shape[0]} samples (species={st_res.diagnostics['target_species']}) -> {args.output}"
        )
        return 0

    if args.command == "fetch-panther-map":
        out_path = Path(args.output) if args.output else default_panther_map_path()
        if args.panther_dir:
            pdir = Path(args.panther_dir)
        else:
            raw_dir = Path(args.raw_dir) if args.raw_dir else (out_path.parent / f"panther_{args.release}_raw")
            print(
                "Note: Fetching PANTHER flat files directly from data.pantherdb.org for local use "
                "(not redistributed in the MIT phylodeconv wheel).",
                file=sys.stderr,
            )
            pdir = download_panther_release(raw_dir, release=args.release, force=args.force)
        meta = build_panther_map(
            panther_dir=pdir,
            out_path=out_path,
            release=args.release,
            include_ensembl_col=args.include_ensembl_col,
        )
        print(f"Wrote {meta['total_rows']} PANTHER map rows ({meta['source_release']}) to {out_path}")
        return 0

    return 1


def main(argv: Optional[List[str]] = None) -> int:
    debug_parent = argparse.ArgumentParser(add_help=False)
    debug_parent.add_argument("--debug", action="store_true", default=argparse.SUPPRESS, help="Show full Python tracebacks on error.")

    parser = argparse.ArgumentParser(
        prog="phylodeconv",
        description="Multi-species CIBERSORTx-style immune cell deconvolution from real scRNA-seq PBMC atlases.",
    )
    parser.add_argument("--version", action="version", version=f"phylodeconv {__version__}")
    parser.add_argument("--debug", action="store_true", default=False, help="Show full Python tracebacks on error.")
    sub = parser.add_subparsers(dest="command", required=True)

    # list-references
    sub.add_parser("list-references", parents=[debug_parent], help="List built-in multi-species PBMC signature matrices.")

    # manifest
    p_man = sub.add_parser("manifest", parents=[debug_parent], help="Print reference provenance, donor counts, and quality notes.")
    p_man.add_argument("--donors", action="store_true", help="Print per-donor GEO sample metadata (including excluded samples).")

    # deconvolve
    p_dec = sub.add_parser("deconvolve", parents=[debug_parent], help="Deconvolve bulk RNA-seq or microarray using a species or custom signature.")
    p_dec.add_argument("--bulk", required=True, help="Bulk expression CSV/TSV (genes x samples).")
    p_dec.add_argument("--species", default="cattle", help="Reference species name (or 'pan_mammal').")
    p_dec.add_argument("--gene-space", choices=["native", "ortholog", "panther"], default="native")
    p_dec.add_argument("--panther-map", default=None, help="Optional path to panther_feature_map.tsv(.gz) for gene_space=panther.")
    p_dec.add_argument("--min-tier", type=int, choices=[1, 2, 3], default=3, help="Maximum feature tier for gene_space=panther.")
    p_dec.add_argument("--signature", default=None, help="Optional path to custom signature TSV/CSV.")
    p_dec.add_argument("--variance-file", default=None, help="Optional cross-subject variance TSV/CSV for MuSiC.")
    p_dec.add_argument("--use-builtin-variance", action="store_true", help="Load built-in native variance table for MuSiC.")
    p_dec.add_argument("--batch-mode", choices=["none", "s_mode", "b_mode"], default="none")
    p_dec.add_argument(
        "--solver",
        choices=["nu-svr", "nusvr", "nu_svr", "nnls", "dwls", "music"],
        default="nu-svr",
        help="Solver (canonical: nu-svr, nnls, dwls, music; aliases nusvr/nu_svr accepted).",
    )
    p_dec.add_argument("--backend", choices=["primal", "libsvm"], default="primal")
    p_dec.add_argument("--gamma", type=float, default=0.75, help="Variance-stabilizing gene weighting exponent (0.0 for unweighted).")
    p_dec.add_argument("--weight-mode", choices=["signature_mean", "irls"], default="signature_mean")
    p_dec.add_argument("--nu-selection", choices=["pearson_r", "rmse_z"], default="pearson_r")
    p_dec.add_argument("--perm-mode", choices=["background_pool", "within_signature"], default="background_pool")
    p_dec.add_argument("--permutations", type=int, default=100)
    p_dec.add_argument("--normalize-cpm", action="store_true", help="Column-normalize bulk to CPM first.")
    p_dec.add_argument("--platform", choices=["auto", "rnaseq", "microarray"], default="auto")
    p_dec.add_argument("--resolution", choices=["major", "fine"], default="major")
    p_dec.add_argument("--cell-size-factors", default="leukocyte_default", help="Cell-size mRNA scaling preset ('leukocyte_default' or 'none').")
    p_dec.add_argument("--spike-cap-q", default="none", help="Optional signature spike quantile cap (e.g., 0.95) or 'none'.")
    p_dec.add_argument(
        "--include-unknown",
        action="store_true",
        help="Estimate calibrated uncharacterized/non-immune 'unknown' fraction via asymmetric-robust WLS.",
    )
    p_dec.add_argument(
        "--tme-mode",
        action="store_true",
        help="Restrict deconvolution to curated leukocyte-exclusive TME markers and enable unknown estimation.",
    )
    p_dec.add_argument("--strict-fit", action="store_true", help="Exit with code 3 if any sample fails fit_ok.")
    p_dec.add_argument("--output", required=True, help="Output TSV path for predicted fractions and stats.")

    # phylo-deconvolve
    p_phy = sub.add_parser("phylo-deconvolve", parents=[debug_parent], help="Phylogeny-aware cross-species deconvolution for any supported species.")
    p_phy.add_argument("--bulk", required=True, help="Bulk expression CSV/TSV (genes x samples, native symbols/Ensembl IDs).")
    p_phy.add_argument("--target-species", required=True, help="Target species (e.g., goat, sheep, cattle, swine, mouse, hamster, guinea_pig).")
    p_phy.add_argument("--gene-space", choices=["native", "ortholog", "panther"], default="ortholog")
    p_phy.add_argument("--panther-map", default=None, help="Optional path to panther_feature_map.tsv(.gz) for gene_space=panther.")
    p_phy.add_argument("--min-tier", type=int, choices=[1, 2, 3], default=3)
    p_phy.add_argument("--mode", choices=["phylo_weighted", "nearest", "consensus_signature"], default="phylo_weighted")
    p_phy.add_argument("--lineage-mode", choices=["hierarchical", "shared", "union"], default=None)
    p_phy.add_argument("--solver", choices=["nu-svr", "nusvr", "nu_svr", "nnls", "dwls", "music"], default="nu-svr")
    p_phy.add_argument("--batch-mode", choices=["auto", "none", "s_mode", "b_mode"], default="auto")
    p_phy.add_argument("--tissue", choices=["auto", "whole_blood", "pbmc", "tme"], default="auto")
    p_phy.add_argument("--platform", choices=["auto", "rnaseq", "microarray"], default="auto")
    p_phy.add_argument("--resolution", choices=["major", "fine"], default="major")
    p_phy.add_argument("--cell-size-factors", default="leukocyte_default", help="Cell-size mRNA scaling ('leukocyte_default' or 'none').")
    p_phy.add_argument("--spike-cap-q", default="auto_cross_species", help="'auto_cross_species', 'none', or float in (0.5, 1.0).")
    p_phy.add_argument("--include-unknown", action="store_true", help="Enable calibrated unknown-fraction estimation.")
    p_phy.add_argument("--gamma", type=float, default=0.75, help="Variance-stabilizing gene weighting exponent.")
    p_phy.add_argument("--tau-mya", type=float, default=45.0)
    p_phy.add_argument("--fit-r-power", type=float, default=1.0)
    p_phy.add_argument("--permutations", type=int, default=0)
    p_phy.add_argument("--exclude-self", action="store_true", help="Exclude target species' own signature (LOSO mode).")
    p_phy.add_argument("--exclude-species", default="", help="Comma-separated reference species to exclude.")
    p_phy.add_argument("--include-chicken", action="store_true", help="Include avian (chicken, 319 Mya) reference for mammalian targets.")
    p_phy.add_argument("--allow-symbol-match", action="store_true", help="Allow opt-in conserved-symbol fallback outside strict NCBI 1:1.")
    p_phy.add_argument("--keep-inverted-markers", action="store_true", help="Disable cross-species marker-inversion guard (e.g., dog CD4, swine CD8A).")
    p_phy.add_argument("--already-human-orthologs", action="store_true", help="Skip species->human ortholog mapping.")
    p_phy.add_argument("--normalize-cpm", action="store_true")
    p_phy.add_argument("--strict-fit", action="store_true", help="Exit with code 3 if any sample fails fit_ok.")
    p_phy.add_argument("--output", required=True, help="Output TSV path for predicted fractions.")
    p_phy.add_argument("--output-stats", default=None, help="Optional TSV path for per-sample summary stats.")
    p_phy.add_argument("--output-sd", default=None, help="Optional TSV path for cross-species fraction SDs.")
    p_phy.add_argument("--output-states", default=None, help="Optional TSV path for composition-adjusted immune cell-state scores.")

    # purify
    p_pur = sub.add_parser("purify", parents=[debug_parent], help="Purify cell-type-specific gene expression profiles (GEPs) from bulk + proportions.")
    p_pur.add_argument("--bulk", required=True, help="Bulk expression CSV/TSV (genes x samples, linear scale).")
    p_pur.add_argument("--proportions", required=True, help="Estimated cell-type proportions TSV/CSV (samples x cell_types).")
    p_pur.add_argument("--method", choices=["eb_shrink", "ridge", "group_nnls"], default="eb_shrink")
    p_pur.add_argument("--prior-signature", default=None, help="Optional prior signature TSV/CSV for Empirical Bayes shrinkage.")
    p_pur.add_argument("--alpha", type=float, default=None, help="Optional ridge/EB penalty alpha (auto-selected if omitted).")
    p_pur.add_argument("--output", required=True, help="Output TSV path for group-level purified GEP (genes x cell_types).")
    p_pur.add_argument("--output-collinearity", default=None, help="Optional TSV path for per-cell-type VIF / identifiability diagnostics.")
    p_pur.add_argument("--sample-gep-dir", default=None, help="Optional directory to write per-cell-type sample-level GEP TSVs.")

    # overlay-states
    p_st = sub.add_parser(
        "overlay-states",
        parents=[debug_parent],
        help="Overlay composition-adjusted functional cell-state scores (activation, exhaustion, etc.) onto phylodeconv fractions.",
    )
    p_st.add_argument("--bulk", required=True, help="Bulk expression CSV/TSV (genes x samples).")
    p_st.add_argument("--proportions", required=True, help="Deconvolved cell-type fractions CSV/TSV (samples x cell_types).")
    p_st.add_argument("--species", default="human", help="Target species for ortholog mapping (default: human).")
    p_st.add_argument("--already-human-orthologs", action="store_true", help="Skip species->human ortholog mapping.")
    p_st.add_argument("--min-fraction", type=float, default=0.03, help="Abundance floor for high-confidence lineage state scoring (default: 0.03).")
    p_st.add_argument("--min-markers", type=int, default=3, help="Minimum detected conserved markers per module (default: 3).")
    p_st.add_argument("--platform", choices=["auto", "rnaseq", "microarray"], default="auto")
    p_st.add_argument("--stabilized", action="store_true", help="Write parent-lineage rollup stabilized scores instead of low-abundance-masked strict scores.")
    p_st.add_argument("--no-mask-low-abundance", action="store_true", help="Do not mask low-abundance samples to NaN in strict scores.")
    p_st.add_argument("--groups", default=None, help="Optional sample metadata CSV/TSV (index=sample) for Tier 2 condition-contrast testing.")
    p_st.add_argument("--group-col", default="group", help="Column name in --groups table containing condition labels (default: group).")
    p_st.add_argument("--contrast", default=None, help="Comma-separated GROUP_A,GROUP_B contrast (group_a minus group_b).")
    p_st.add_argument("--output", required=True, help="Output TSV path for per-sample state scores.")
    p_st.add_argument("--output-confidence", default=None, help="Optional TSV path for per-sample abundance-gate confidence flags.")
    p_st.add_argument("--output-summary", default=None, help="Optional TSV path for module coverage and cohort summary.")
    p_st.add_argument("--output-contrast", default=None, help="Optional TSV path for Tier 2 condition-contrast statistics.")

    # map-orthologs
    p_map = sub.add_parser("map-orthologs", parents=[debug_parent], help="Map a bulk expression matrix to human 1:1 ortholog symbols.")
    p_map.add_argument("--bulk", required=True, help="Input expression CSV/TSV (genes x samples).")
    p_map.add_argument("--species", required=True, help="Source species.")
    p_map.add_argument("--agg", choices=["sum", "mean"], default="sum")
    p_map.add_argument("--allow-symbol-match", action="store_true")
    p_map.add_argument("--panther-map", default=None, help="Optional path to panther_feature_map.tsv(.gz) for --tier-report.")
    p_map.add_argument("--min-tier", type=int, choices=[1, 2, 3], default=3)
    p_map.add_argument("--tier-report", default=None, help="Write per-tier gene/expression coverage TSV ('-' for stderr only).")
    p_map.add_argument("--output", required=True, help="Output TSV path.")

    # build-signature
    p_bld = sub.add_parser("build-signature", parents=[debug_parent], help="Build a CIBERSORTx-style signature matrix from scRNA-seq counts and labels.")
    p_bld.add_argument("--counts", required=True, help="Single-cell count matrix CSV/TSV (genes x cells).")
    p_bld.add_argument("--labels", required=True, help="CSV/TSV with cell barcodes as index and a cell-type column.")
    p_bld.add_argument("--label-col", default="cell_type", help="Column name containing cell-type labels (default: cell_type).")
    p_bld.add_argument("--donor-col", default=None, help="Optional column name containing donor IDs for donor-balanced DE.")
    p_bld.add_argument("--g-min", type=int, default=30)
    p_bld.add_argument("--g-max", type=int, default=200)
    p_bld.add_argument("--g-step", type=int, default=10)
    p_bld.add_argument("--selection-metric", choices=["weighted_z", "colnorm", "linear"], default="weighted_z")
    p_bld.add_argument("--exclude-unannotated", action="store_true")
    p_bld.add_argument("--exclude-isgs", action="store_true")
    p_bld.add_argument("--output", required=True, help="Output TSV path for built signature matrix.")
    p_bld.add_argument("--output-variance", default=None, help="Optional TSV path for MuSiC cross-subject variance table.")

    # fetch-panther-map
    p_fp = sub.add_parser(
        "fetch-panther-map",
        parents=[debug_parent],
        help="Download PANTHER flat files locally and build ~/.cache/phylodeconv/panther_feature_map.tsv.gz.",
    )
    p_fp.add_argument("--release", default=DEFAULT_PANTHER_RELEASE, help=f"PANTHER release version (default: {DEFAULT_PANTHER_RELEASE}).")
    p_fp.add_argument("--panther-dir", default=None, help="Use pre-downloaded local PANTHER directory instead of downloading.")
    p_fp.add_argument("--raw-dir", default=None, help="Directory to store downloaded PANTHER raw files.")
    p_fp.add_argument("--output", default=None, help="Output TSV(.gz) path (default: ~/.cache/phylodeconv/panther_feature_map.tsv.gz).")
    p_fp.add_argument("--include-ensembl-col", action="store_true", help="Include optional native_ensembl_ids column for Ensembl-ID lookup.")
    p_fp.add_argument("--force", action="store_true", help="Re-download existing PANTHER raw files.")

    args = parser.parse_args(argv)
    debug = bool(getattr(args, "debug", False))
    try:
        return _run_command(args)
    except (
        CLIError,
        FileNotFoundError,
        ValueError,
        KeyError,
        OSError,
        RuntimeError,
        pd.errors.EmptyDataError,
        pd.errors.ParserError,
    ) as exc:
        if debug:
            raise
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
