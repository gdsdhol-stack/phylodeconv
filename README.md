# phylodeconv (v0.6.0)

**Multi-species vertebrate immune cell deconvolution built from real single-cell RNA-seq PBMC atlases.**

`phylodeconv` provides CIBERSORTx-style digital cytometry—variance-weighted linear ν-SVR (`NuSVRDeconvolver`), stability-tuned DWLS (`DWLSDeconvolver`), cross-subject variance-weighted MuSiC (`MuSiCDeconvolver`), NNLS (`NNLSDeconvolver`), non-circular S-mode/B-mode ComBat batch correction (`BatchCorrector`), an 11-species NCBI/MyGene/Ensembl ortholog mapper (`OrthologMapper`), and phylogeny-aware cross-species transfer (`PhyloDeconvolver`)—for livestock, companion animals, poultry, and non-murine preclinical models.

> **v0.6.0 Hardening Release:** Adds empirically calibrated fit-quality guards (`fit_r`, `coverage_gene_frac`, `coverage_expr_frac`, `fit_ok`, `fit_flag`, `--strict-fit`), hardened CLI diagnostics (`--version`, `--debug`, exit-code-2 structured errors, transpose detection, `nusvr`/`nu_svr` aliases), automated README table generation with CI drift checks, strict `ruff`/`mypy` linting in CI, and compatibility matrix workflows. See [CHANGELOG.md](CHANGELOG.md).

## Built-In Reference Library

All 15 PBMC signature matrices and all 15 matching variance tables (`src/phylodeconv/_data/signatures/`) are built with donor-balanced pseudobulk averaging, strict NCBI `ortholog_one2one` mapping (`0` symbol-fallback genes), comprehensive regex blacklists (housekeeping, cell-cycle, histones, globins, sex genes, `LINC*`/`RF*`/`SNHG*`/`MIR*`/`AC*`/`AL*` ncRNAs, Ig/TCR cross-lineage receptors), and `weighted_z` condition-number selection (`selection_metric="weighted_z"`, γ = 0.75).

<!-- BEGIN GENERATED: reference_library -->
| Species | GEO Accession(s) | Donors | Immune Cells | DE Method | Native `(G × K)` (κ_raw / κ_wz) | Ortholog `(G × K)` (κ_raw / κ_wz) | Provenance Status |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- | :--- |
| Cattle (*Bos taurus*) | `GSE166245`, `GSE338587` | 4 | 40,808 | `cell_welch_t` | `270 × 9` (107.46 / 7.36) | `270 × 9` (129.65 / 7.92) | `healthy_control_pbmc_multi_study` |
| Swine (*Sus scrofa*) | `GSE164263`, `GSE220297`, `GSE148236` | 4 | 24,494 | `cell_welch_t` | `320 × 9` (63.86 / 6.43) | `320 × 9` (16.92 / 5.80) | `healthy_control_pbmc_multi_study` |
| Mouse (*Mus musculus*) | `GSE343642`, `GSE353538` | 5 | 29,325 | `donor_pseudobulk_welch_t` | `393 × 8` (102.22 / 7.71) | `315 × 8` (119.74 / 7.49) | `healthy_spf_control_pbmc_multi_study` |
| Human (*Homo sapiens*) | `GSE135779`, `GSE220297` | 7 | 64,008 | `donor_pseudobulk_welch_t` | `210 × 7` (37.95 / 4.70) | `210 × 7` (38.65 / 4.73) | `healthy_adult_pbmc_multi_study` |
| Horse (*Equus caballus*) | `GSE148416` | 7 | 22,339 | `donor_pseudobulk_welch_t` | `705 × 7` (23.92 / 3.63) | `394 × 7` (20.54 / 3.16) | `healthy_pbmc_single_study` |
| Dog (*Canis lupus familiaris*) | `GSE301630`, `GSE313451` | 8 | 29,881 | `donor_pseudobulk_welch_t` | `280 × 7` (14.25 / 2.78) | `420 × 7` (8.61 / 3.15) | `healthy_control_pbmc_multi_study` |
| Chicken (*Gallus gallus*) | `GSE220071`, `GSE224329` | 4 | 20,131 | `donor_pseudobulk_welch_t` | `180 × 6` (6.03 / 3.97) | `180 × 6` (5.58 / 3.97) | `unstimulated_healthy_pbmc_multi_study` |
| Pan-Mammal (6/6) | 6 mammals above | 35 | 210,855 | Cross-species `p ≤ 0.05` + ≥5/6 peak | — | `150 × 5` (7.61 / 2.33) | `pan_mammal_shared_5ct` |

Source: `dataset_manifest.csv` and `donor_metadata.csv` (39 included / 13 excluded donor entries across 12 GEO series).
<!-- END GENERATED: reference_library -->

Per-donor metadata (including all 13 documented exclusions) lives in `src/phylodeconv/_data/signatures/donor_metadata.csv` (`load_donor_metadata()` / `phylodeconv manifest --donors`).

## Verified Benchmarks

### 1. Leak-Free Leave-One-Donor-Out (LODO) CV — Physiological Mixtures

For each held-out biological donor `d` (39 folds total), both `SignatureBuilder` and `MuSiC` variance were refit strictly on donors `≠ d`, and 12 `physiological` pseudobulk mixtures (1,000 real single cells/mixture) were drawn strictly from `d` (full table including `dirichlet` mode in `src/phylodeconv/_data/signatures/benchmarks_lodo_v050.csv`):

<!-- BEGIN GENERATED: lodo_best -->
| Species (Donors) | Best Solver (by `rmse`) | `pearson_r` | `rmse` | `median_ct_r` | `mean_jsd` | `NNLS` `rmse` / `median_ct_r` | `NuSVR(γ=0)` `rmse` / `median_ct_r` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Cattle (4) | `DWLS` | `0.817` | `0.0644` | `0.770` | `0.0536` | `0.1131` / `0.558` | `0.0998` / `0.592` |
| Swine (4) | `NuSVR (γ=0.75)` | `0.782` | `0.0729` | `0.855` | `0.0676` | `0.1167` / `0.826` | `0.0846` / `0.890` |
| Mouse (5) | `NuSVR (γ=0.75)` | `0.886` | `0.0514` | `0.959` | `0.0275` | `0.0857` / `0.881` | `0.0657` / `0.887` |
| Human (7) | `DWLS` | `0.890` | `0.0556` | `0.936` | `0.0262` | `0.0727` / `0.854` | `0.0678` / `0.875` |
| Horse (7) | `DWLS` | `0.709` | `0.0927` | `0.941` | `0.0626` | `0.1131` / `0.902` | `0.0968` / `0.930` |
| Dog (8) | `DWLS` | `0.857` | `0.0747` | `0.905` | `0.0466` | `0.1060` / `0.712` | `0.0891` / `0.801` |
| Chicken (4) | `DWLS` | `0.744` | `0.0874` | `0.818` | `0.0471` | `0.1453` / `0.499` | `0.1589` / `0.656` |
<!-- END GENERATED: lodo_best -->

*Note:* Lower global `r` relative to high `median_ct_r` (`0.90–0.96` in `mouse`/`human`/`horse`/`dog`) reflects real per-cell mRNA-content differences across immune lineages in raw UMI mixtures.

### 2. Zero-Shot Leave-One-Species-Out (LOSO) CV — 6 Mammals

Evaluated on 20 real single-cell `physiological` mixtures per target species mapped to strict NCBI 1:1 human orthologs with `exclude_self=True` and `exclude_inverted_markers=True` (full table including `dirichlet` and chicken transfer in `src/phylodeconv/_data/signatures/benchmarks_loso_v050.csv`):

<!-- BEGIN GENERATED: loso_mean -->
| Method (`lineage_mode`) | Mean 6-Mammal `r` | Mean `ccc` | Mean `rmse` | Mean `median_ct_r` | Mean `jsd` | Per-Target `rmse` (Cattle / Swine / Mouse / Human / Horse / Dog) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `phylo_weighted` (`union`) | `0.639` | `0.619` | `0.1033` | `0.859` | `0.1145` | `0.078 / 0.084 / 0.129 / 0.100 / 0.166 / 0.063` |
| `phylo_weighted` (`hierarchical`) | `0.610` | `0.586` | `0.1090` | `0.847` | `0.1255` | `0.073 / 0.085 / 0.136 / 0.111 / 0.185 / 0.065` |
| `phylo_weighted` (`shared`) | `0.636` | `0.578` | `0.1276` | `0.813` | `0.0775` | `0.116 / 0.119 / 0.153 / 0.117 / 0.198 / 0.062` |
| `nearest` (`union`) | `0.566` | `0.519` | `0.1381` | `0.760` | `0.1550` | `0.141 / 0.077 / 0.125 / 0.140 / 0.184 / 0.161` |
| `consensus_signature` (`shared`) | `0.359` | `0.319` | `0.1761` | `0.670` | `0.1618` | `0.155 / 0.207 / 0.121 / 0.172 / 0.247 / 0.155` |
<!-- END GENERATED: loso_mean -->

### 3. Ortholog & Ensembl Coverage

Computed directly from `src/phylodeconv/_data/orthologs/vertebrate_orthologs_ncbi.tsv.gz`:

<!-- BEGIN GENERATED: ortholog_coverage -->
| Species | Rows Counted | With Ensembl ID | Coverage | Notes |
| :--- | :---: | :---: | :---: | :--- |
| `cattle` | 16,646 | 16,331 | 98.1% | `ortholog_one2one` (reference) |
| `swine` | 16,706 | 16,470 | 98.6% | `ortholog_one2one` (reference) |
| `mouse` | 17,094 | 16,931 | 99.0% | `ortholog_one2one` (reference) |
| `human` | 44,556 | 28,284 | 63.5% | All `orthology_type == "self"`; 20,577 `protein-coding` (19,586 with Ensembl ID) |
| `horse` | 16,862 | 15,893 | 94.3% | `ortholog_one2one` (reference) |
| `dog` | 16,599 | 16,179 | 97.5% | `ortholog_one2one` (reference) |
| `chicken` | 13,437 | 13,029 | 97.0% | `ortholog_one2one` (reference) |
| `goat` | 16,362 | 15,617 | 95.4% | `ortholog_one2one` (transfer target) |
| `sheep` | 16,553 | 16,227 | 98.0% | `ortholog_one2one` (transfer target) |
| `guinea_pig` | 16,305 | 15,051 | 92.3% | `ortholog_one2one` (transfer target) |
| `hamster` | 16,328 | 14,825 | 90.8% | `ortholog_one2one` (transfer target) |

Total rows in `vertebrate_orthologs_ncbi.tsv.gz`: **254,928**.
<!-- END GENERATED: ortholog_coverage -->

- `OrthologMapper()` cold init: `~3.28 s` (cached repeat init: `< 0.4 ms`).

### 4. Calibrated Fit-Quality Thresholds

Generated by `scripts/05_calibrate_fit_null.py` into `src/phylodeconv/_data/signatures/fit_thresholds.json` (400 noise nulls: 200 lognormal + 200 gene-label-shuffled; 400 true simulated mixtures: 200 noiseless + 200 Poisson-noised; plus 100 distant-clade cross-species diagnostics recorded in JSON):

<!-- BEGIN GENERATED: fit_thresholds -->
| Species (`gene_space`) | `nu-svr` `fit_r_min` (spec/sens) | `nnls` `fit_r_min` (spec/sens) | `dwls` `fit_r_min` (spec/sens) | `music` `fit_r_min` (spec/sens) | `coverage_min` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `cattle` (`native`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `cattle` (`ortholog`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `chicken` (`native`) | `0.253` (0.998/1.000) | `0.250` (1.000/1.000) | `0.250` (0.998/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `chicken` (`ortholog`) | `0.264` (1.000/1.000) | `0.250` (1.000/1.000) | `0.256` (0.998/1.000) | `0.252` (0.998/1.000) | `0.50` |
| `dog` (`native`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `dog` (`ortholog`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `horse` (`native`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `horse` (`ortholog`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `human` (`native`) | `0.250` (0.998/1.000) | `0.250` (0.998/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `human` (`ortholog`) | `0.267` (1.000/1.000) | `0.250` (0.998/1.000) | `0.250` (0.995/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `mouse` (`native`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `mouse` (`ortholog`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `pan_mammal` (`ortholog`) | `0.278` (0.998/1.000) | `0.285` (1.000/1.000) | `0.297` (1.000/1.000) | `0.286` (1.000/1.000) | `0.50` |
| `swine` (`native`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `swine` (`ortholog`) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.250` (1.000/1.000) | `0.50` |
| `generic` fallback | `0.250` (generic) | `0.250` (generic) | `0.250` (generic) | `0.250` (generic) | `0.50` |
<!-- END GENERATED: fit_thresholds -->

## Interpreting Results & `fit_ok`

Every solver (`NuSVRDeconvolver`, `DWLSDeconvolver`, `MuSiCDeconvolver`, `NNLSDeconvolver`) appends five diagnostic columns to `DeconvResult.stats` (and to the `deconvolve` CLI output TSV; summarized in `phylo-deconvolve` `--output-stats`):

- `coverage_gene_frac`: fraction of signature genes present and finite in the bulk sample.
- `coverage_expr_frac`: fraction of the sample's raw post-dedup positive expression contributed by overlapping finite signature genes. **This is a coverage diagnostic, not a deconvolution quality score.**
- `fit_r`: Pearson `r` between the observed raw bulk vector and the linear reconstruction `S @ fractions` over overlapping finite genes (comparable across all four solvers; `NuSVR` retains `pearson_r` in weighted z-scored space as well).
- `fit_ok` (`bool`) and `fit_flag` (`"ok" | "low_fit" | "low_coverage" | "nan"`): `fit_ok` is `True` only when `fit_r >= fit_r_min` and `coverage_gene_frac >= coverage_min` (finite).

Use `--strict-fit` on `deconvolve` or `phylo-deconvolve` to exit with code `3` when any sample fails `fit_ok`. Custom signatures without species metadata automatically fall back to the `generic` thresholds and emit a one-time `RuntimeWarning`.

## Limitations

- **Small donor counts in three species:** `cattle` (4 donors), `swine` (4 donors), and `chicken` (4 donors) rely on cell-level DE (`cell_welch_t` in cattle/swine) or small biological replication.
- **Cattle `Granulocyte` provenance:** `Granulocyte` (`n=155`) derives from a single 10x donor (`GSM5066754_CO`; `GSE338587` DNBelab C4 lacks neutrophils) and uses proxy overdispersion variance in MuSiC.
- **Modest zero-shot LOSO absolute accuracy:** Across the 6 mammals, mean `phylo_weighted` `pearson_r` is `~0.61–0.64` (`rmse = 0.103–0.109`), and `horse` (`GSE148416` ESAT, single study) shows substantial absolute bias (`rmse = 0.166–0.185`) despite strong relative ranking (`median_ct_r > 0.90`).
- **Known lineage caveats:** Canine neutrophils express `CD4` across 8/8 dogs (guarded automatically on cross-species transfer unless `--keep-inverted-markers` is set); `horse` and `dog` lack a pure `CD3⁻` `NK` cluster; `chicken` lacks an `FLT3⁺` `DC` cluster and should not be used for mammalian transfer (excluded by default in CLI).
- **PANTHER mapping licence note:** `scripts/06_build_panther_map.py` builds optional tiered mappings from PANTHER v20.0 flat files on demand (not bundled until `pantherdb.org` redistribution terms are confirmed).

## Installation

### From Wheel (`.whl`, self-contained with all built-in references)
```bash
pip install phylodeconv-0.6.0-py3-none-any.whl
```

### From Source Archive (`.zip`)
```bash
unzip phylodeconv-0.6.0-package.zip
cd phylodeconv
pip install .            # or: pip install -e ".[dev]"
```

Optional extras: `pip install "phylodeconv[anndata,plot,dev]"`.

## Quickstart (Python API)

```python
import pandas as pd
from phylodeconv import (
    BatchCorrector,
    DWLSDeconvolver,
    MuSiCDeconvolver,
    NuSVRDeconvolver,
    PhyloDeconvolver,
    list_signatures,
    load_donor_metadata,
    load_signature,
    load_variance,
    normalize_cpm,
)

bulk_cpm = normalize_cpm(pd.read_csv("cattle_pbmc_counts.tsv", sep="\t", index_col=0))
sig = load_signature("cattle", gene_space="native")
donor_meta = load_donor_metadata()

# Variance-weighted linear nu-SVR (also try backend="libsvm" when G < 250)
deconv = NuSVRDeconvolver(variance_weight_gamma=0.75, n_permutations=100)
result = deconv.deconvolve(bulk_cpm, sig)
print(result.stats[["fit_r", "coverage_gene_frac", "coverage_expr_frac", "fit_ok", "fit_flag"]])

# Stability-tuned DWLS or cross-subject MuSiC (native or ortholog variance tables)
dwls_res = DWLSDeconvolver().deconvolve(bulk_cpm, sig)
music_res = MuSiCDeconvolver().deconvolve(bulk_cpm, sig, cross_subject_var=load_variance("cattle", "native"))

# S-mode ComBat (recommended for cohorts with n >= 10 samples; warns when n < 10)
smode_result = BatchCorrector(deconv).deconvolve_s_mode(bulk_cpm, sig)

# Zero-shot cross-species transfer (excludes chicken for mammalian targets)
avail = list_signatures()
orth_rows = avail[(avail["gene_space"] == "ortholog") & (~avail["species"].isin(["pan_mammal", "chicken"]))]
orth_sigs = {r["species"]: load_signature(r["species"], gene_space="ortholog") for _, r in orth_rows.iterrows()}
phylo = PhyloDeconvolver(orth_sigs, deconvolver=NuSVRDeconvolver(), tau_mya=45.0, allow_symbol_match=False)
goat_res = phylo.deconvolve(goat_bulk_cpm, target_species="goat", mode="phylo_weighted", lineage_mode="hierarchical")
```

## Command-Line Interface

Valid `--solver` values for `deconvolve` are **`nu-svr`**, **`nnls`**, **`dwls`**, and **`music`** (aliases `nusvr` and `nu_svr` are also accepted for `nu-svr`). Global flags: `--version`, `--debug` (show full Python tracebacks instead of clean one-line exit-code-2 errors).

```bash
phylodeconv --version
phylodeconv list-references
phylodeconv manifest
phylodeconv manifest --donors
phylodeconv deconvolve --bulk cattle_bulk.tsv --species cattle --solver dwls --normalize-cpm --strict-fit --output cattle_out.tsv
phylodeconv build-signature --counts sc_counts.tsv --labels sc_labels.tsv --donor-col donor --output my_sig.tsv --output-variance my_var.tsv
phylodeconv map-orthologs --bulk goat_bulk.tsv --species goat --output goat_human_orth.tsv
phylodeconv phylo-deconvolve --bulk goat_bulk.tsv --target-species goat --mode phylo_weighted --lineage-mode hierarchical --normalize-cpm --output goat_out.tsv --output-stats goat_stats.tsv --output-sd goat_sd.tsv
```

## Reproducing Tables & Benchmarks

All pipeline scripts live under `scripts/`:
1. `scripts/00_backfill_ensembl.py` — backfills missing Ensembl gene IDs in `vertebrate_orthologs_ncbi.tsv.gz`.
2. `scripts/01_download_geo.py <raw_dir>` — downloads healthy/control GEO files.
3. `scripts/02_load_qc_cluster.py <raw_dir> <work_dir>` — harmonizes genes, runs per-sample QC, Leiden clustering, and marker reports.
4. `scripts/03_annotate_and_build.py <work_dir> scripts/annotation_maps.json src/phylodeconv/_data/signatures` — builds all 15 native/ortholog signatures, variance tables, `pan_mammal`, and manifests.
5. `scripts/build_donor_metadata.py <work_dir> src/phylodeconv/_data/signatures/donor_metadata.csv` — builds per-donor metadata including documented exclusions.
6. `scripts/04_benchmark_lodo.py <work_dir> src/phylodeconv/_data/signatures` — runs leak-free LODO and LOSO CV benchmarks.
7. `scripts/05_calibrate_fit_null.py` — empirically calibrates `fit_thresholds.json` across all 15 signatures.
8. `scripts/make_readme_tables.py --write` / `--check` — regenerates or verifies README tables from shipped CSV/JSON files.

## Running the Test Suite

```bash
pytest -v
ruff check src tests scripts
mypy src
```
