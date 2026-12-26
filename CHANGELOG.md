# Changelog

## 0.9.0 (2026-12-26)

Adds a two-tier, composition-adjusted **Immune Cell-State Overlay** (`phylodeconv.states`) directly on top of fixed `phylodeconv` lineage fractions so users can infer functional immune states (exhaustion, activation, cytotoxicity, myeloid M1/M2 polarization, granulocyte activation, interferon response, and proliferation) without altering validated Stage 1 proportions.

### New Cell-State Overlay (`phylodeconv.states`)
- **Tier 1 Single-Sample Composition-Adjusted Scoring (`overlay_cell_states`):** Computes per-cell module expression as `log2(CPM / max(f_mRNA, floor) + 1.0)` using `PhyloDeconvResult.raw_mrna_fractions` (or exported fraction tables) before adding the pseudocount, achieving zero compositional drift (`0.000000 log2` vs `+3.0484 log2` naive bulk drift across a 9x T-cell abundance sweep) and recovering `+1.9946 log2` under a confounded 4x intrinsic induction paired with 4.5x T-cell depletion (where naive bulk returns the wrong sign `-0.1679 log2`).
- **Abundance-Floor Safety & Scale-Consistent Stabilization:** Masks strict per-cell `scores` to `NaN` when a sample's target lineage falls below `min_fraction=0.03` (flagging `low_abundance` / `low_abundance_rollup` in `confidence`) while preserving continuous floor-clamped `scores_stabilized` without mid-column denominator jumps.
- **10 Ortholog-Audited, Whole-Blood Lineage-Pure Modules (`DEFAULT_STATE_MODULES`, 84 disjoint markers):** Audited for cross-species 1:1 mammalian orthology (`vertebrate_orthologs_ncbi.tsv.gz`) and whole-blood CBC lineage purity (`GSE253782`, `n=77`), excluding paralog-prone human-only genes (`GZMB`, `CCL3`, `S100A12`, `FCGR3B`, `CXCR1`, `IFIT1`, `OAS1`) and neutrophil/monocyte-bleed markers (`SELL`, `ENTPD1`, `FOS`, `JUN`, `CST7`, `HAVCR2`, `TNFRSF9`). Supports user-defined `custom_modules`.
- **Tier 2 Cohort State Testing (`group_labels`, `contrast`):** Pairs Welch and Mann-Whitney BH-FDR tests on Tier 1 scores with a 4-parameter heteroscedasticity-robust (HC3) TOAST/CeDAR-style interaction regression controlling for both target-lineage and background compositional shifts.
- **Cross-Species Whole-Blood Validation:**
  - Human surgical whole blood (`GSE253782`, Day 1 `n=18` vs PRE `n=21` unique patients): Dual-tier confirmation (Welch FDR `< 0.05` and concordant interaction FDR `< 0.05`) of **Granulocyte activation** (`+0.54 log2`, Welch FDR `0.0058`, interaction FDR `0.0399` vs abundance-inflated naive `+1.25 log2`) and **Cytotoxicity suppression** (`-0.97 log2`, Welch FDR `0.0237`, interaction FDR `0.0333`), alongside **Myeloid regulatory M2** (`+1.48 log2`, Welch FDR `2.32e-9`) and **Interferon / ISG** (`-1.29 log2`, Welch FDR `2.19e-4`); automatically gates `12/18` severely lymphopenic Day 1 samples below the 3% T-cell floor.
  - Canine immune-challenge whole blood (`ZT135292`, `Post_Inj2` `n=10` vs `Baseline_Inj0` `n=10`): Maps `75/84` conserved 1:1 dog ortholog markers across all 10 modules, surfacing nominal post-challenge **Cytotoxicity** (`+1.37 log2`, `p=0.0094`), **T activation** (`+0.89 log2`, `p=0.0180`), **Proliferation** (`+0.71 log2`, `p=0.0191`), and concordant **T naive/memory** reduction (`-0.39 log2`, `p=0.0415`, interaction `p=0.0378`) while identifying a naive `+0.72 log2` B-lineage rise as compositional (`+0.12 log2`, `p=0.887`).
- **CLI Integration:** Added standalone `phylodeconv overlay-states` subcommand and one-pass `--output-states` flag on `phylodeconv phylo-deconvolve`.

## 0.8.0 (2026-12-25)

Major accuracy, cross-species whole-blood calibration, and scope-expansion release integrating all verified v0.7.0 blood/PBMC fixes alongside four opt-in modules closing the remaining CIBERSORTx scope gaps (TME unknown calibration, 17-subset human hierarchy, microarray auto-detection/B-mode/reference calibration, and cell-type expression purification + DE).

### Issue 1 — Whole-Blood Calibration, Granulocyte Gate & Cross-Species Stability (Default Upgrades)
- **Leukocyte mRNA Cell-Size Scaling (`cell_size_factors="leukocyte_default"`):** Converts raw mRNA fractions to physiological cell counts (`Granulocyte/Neutrophil/Basophil=0.30`, `Monocyte/DC=1.50`, `Lymphocytes=1.00`, `Thrombocyte=0.20`) while preserving `raw_mrna_fractions` on `DeconvResult` for downstream B-mode ComBat and expression purification.
- **Reference-Derived Upper-Quartile Granulocyte Gate (`tissue="auto"`):** Upgraded `compute_granulocyte_gate` to the upper quartile (`q75`) of `log2(1 + CPM)` across 15 conserved vertebrate granulocyte markers (`GRANULOCYTE_GATE_LO=5.498`, `GRANULOCYTE_GATE_HI=6.901`, `GRANULOCYTE_GATE_FLOOR=0.05`, calibrated purely on built-in `mouse`, `dog`, `cattle` signatures). Eliminates PBMC granulocyte bleed-through (`0.00%` on Human `GSE107572` and Horse `GSE158753`) while remaining robust to partial ortholog dropout in Swine whole blood (`GSE75304` D0 lifted `3.2x–4.9x` to `15.32%` DWLS; `GSE289859` all 3/3 lineages in Merck reference bounds: Gran `28.73%`, Lymph `48.59%`, Mono `7.17%`).
- **Selective Cross-Species Signature Spike Cap (`signature_spike_cap_q="auto_cross_species"`):** Caps extreme single-gene spikes (`q=0.95`) exclusively on borrowed cross-species references (`sp != target_species`) in whole-blood mode (`median(gate) > 0.25`), achieving record Human WB (`GSE253782` DWLS `RMSE=0.0559, CCC=0.9844`; `NuSVR RMSE=0.0673, CCC=0.9768`) without regressing Human PBMC (`GSE107572` DWLS `RMSE=0.0541, CCC=0.8775`).
- **Solver & Fit-Guard Hardening:** Primal L-BFGS-B `NuSVR` default (`0` `ConvergenceWarning`s across 266 samples), fast 6-point `DWLS` dampening grid (`12` subsamples, `21.42s` across all 8 cohorts), and `log1p_r` fit-quality guard (`AUROC=1.0000`, `100%` pass rate at `FPR=1%`).
- **Matched-Platform Porcine Reference Hygiene:** Retained the clean matched-platform 10x scRNA-seq 8-lineage porcine PBMC reference after negative ablation showed grafting bulk RNA-seq porcine neutrophils (`GSE148236`, missing `CSF3R`/`S100A8`/`CXCR2`) degraded both human and swine whole blood.

### Issue 2A — Calibrated Unknown Fraction & TME Mode (`include_unknown=True`, `tme_mode=True` / `tissue="tme"`)
- Added asymmetric-robust Huber/IRLS non-immune fraction estimator (`estimate_unknown_fraction`) calibrated against curated leukocyte-exclusive markers (`src/phylodeconv/_data/signatures/human_tme_markers.json`, 57 markers).
- Slashes false-positive Unknown on pure PBMCs (`GSE107572`: `15.06% -> 5.61%`) and recovers `0–90%` solid-tumor purity spike-ins at `r=0.9809, RMSE=0.1228, CCC=0.9181` (full-transcriptome) and `r=0.9903, CCC=0.8579` (signature-space).

### Issue 2B — 3-Level Parent-Constrained Fine Human Resolution (`resolution="fine"`, `human_fine17`)
- Added `human_fine17` reference (`17` immune subsets built from `110` sorted RNA-seq profiles in `GSE107011`, `13` PBMCs strictly held out) with top-down parent-constrained reconciliation guaranteeing exact machine-precision conservation (`max |err| = 5.55e-17`) to Level-2 major lineages.

### Issue 2C — Microarray Auto-Detection, B-Mode ComBat & Supervised Reference Calibration
- Added `platform="auto" | "rnaseq" | "microarray"` automatic log2 microarray detection/linearization and `batch_mode="auto"` B-mode ComBat in raw mRNA space (`raw_mrna_fractions`).
- Added Harp-style `calibrate_reference(bulk_train, true_props, signature)` for opt-in cross-platform signature alignment. On `GSE65133` (`n=20` Illumina BeadChip PBMCs), zero-shot `platform="auto"` + phylogenetic B-mode lifts DWLS to `r=0.8728, RMSE=0.0802` (5-mammal LOSO `NuSVR r=0.8616, RMSE=0.0753`), and out-of-fold 5-fold CV `calibrate_reference` reaches `DWLS r=0.9179, RMSE=0.0638, CCC=0.9147`.

### Issue 2D — Cell-Type Expression Purification & Differential Expression (`phylodeconv.purify`)
- Added `purify_expression` (`method="eb_shrink" | "ridge" | "group_nnls"`), intercept-free simplex VIF & condition-number collinearity guard (`compute_collinearity_diagnostics`), sample-level Empirical Bayes posterior GEPs, and `test_celltype_de` with BH-FDR control.
- On 60 semi-synthetic PBMC mixtures with DWLS-estimated proportions, `eb_shrink` recovers group GEPs (`log1p r=0.861–0.897`) and raises cell-type DEG AUROC over naive bulk DE (`Monocyte 0.8718 -> 0.9858`, `CD4_T 0.8587 -> 0.9174`, `B_cell 0.5037 -> 0.7184`) while cutting false positives `43–56%`.

## 0.6.0 (2026-12-24)

Hardening release adding static quality enforcement in CI, empirically calibrated fit-quality guards, robust CLI diagnostics, automated README/source-of-truth table synchronization, compatibility CI matrices, and build-on-demand PANTHER gene-space harmonization support.

### Static Quality & CI
- Resolved all 26 `ruff` findings (`I001`, `E702`, `F401`, `F841`) across `src/`, `tests/`, and `scripts/` without blanket `# noqa`.
- Resolved all 22 `mypy src` errors across `cli.py`, `signature.py`, `io.py`, and `orthologs.py` with real narrowing and separate result types (zero `# type: ignore` added in `cli.py`).
- Added a `lint` job (`ruff check src tests scripts` + `mypy src`) gating `test-and-wheel` in `.github/workflows/ci.yml`.
- Captured `tests/data/regression_baseline_v050.json` asserting `1e-9` solver fraction parity with v0.5.0 across all four solvers when new options are off.

### Calibrated Fit-Quality Guard
- Added additive `DeconvResult.stats` columns uniformly across `NuSVR`, `NNLS`, `DWLS`, and `MuSiC`: `coverage_gene_frac`, `coverage_expr_frac` (coverage diagnostic, not a quality score), `fit_r` (raw-scale Pearson `r` between bulk and `S @ f`), `fit_ok`, and `fit_flag` (`ok | low_fit | low_coverage | nan`).
- Added `scripts/05_calibrate_fit_null.py` and shipped empirically calibrated `src/phylodeconv/_data/signatures/fit_thresholds.json` covering all 15 built-in signatures (`specificity_noise = 0.990–0.994`, `sensitivity_true = 1.000` on calibration sets) plus `generic` fallback with one-time `RuntimeWarning`.
- Added `load_fit_thresholds()` API, `PhyloDeconvolver.summary_stats` `fit_ok`/`fit_flag` columns, `BatchCorrector` pre-ComBat preservation, Python `RuntimeWarning` summary, CLI stderr summary, and `--strict-fit` (exit code `3`).

### CLI Robustness
- Single-sourced `__version__` from `importlib.metadata.version("phylodeconv")` (`0.6.0` fallback) and added `phylodeconv --version`.
- Replaced raw tracebacks with clean one-line exit-code-2 errors (restore tracebacks with `--debug`) for missing files, empty/unreadable tables, unsupported species (listing supported), unknown `--label-col`/`--donor-col` (naming default `cell_type` and listing available columns), no overlapping barcodes, and transposed `samples x genes` matrices.
- Accepted `--solver` aliases `nusvr` and `nu_svr` alongside canonical `nu-svr`, and routed warnings/summaries to stderr so stdout carries only the machine-readable summary line.

### README & Provenance Automation
- Added `scripts/make_readme_tables.py` (`--write` / `--check`) and `tests/test_readme_in_sync.py` generating README reference, LODO, LOSO, ortholog coverage (explicitly reporting human `orthology_type == "self"` and `20,577` protein-coding rows), and fit-threshold tables directly from shipped source-of-truth files.
- Added "Interpreting Results & `fit_ok`" and "Limitations" sections to `README.md`.

### Compatibility CI
- Added `compat-lowest-direct` (Python 3.10 with `uv pip install --resolution lowest-direct`) and `compat-latest` (Python 3.12 and 3.13) jobs to `.github/workflows/ci.yml` alongside the existing 3.10–3.12 matrix.
- Verified exact declared lower bounds (`numpy==1.24.0`, `pandas==2.0.0`, `scipy==1.11.1`, `scikit-learn==1.3.0`, `threadpoolctl==3.1.0`) pass the suite on Python 3.10 — no lower bounds needed raising.

### Tiered PANTHER Gene-Space Harmonization (Opt-In, Build-on-Demand)
- Added `src/phylodeconv/featuremap.py` (`FeatureMapper`, offline deterministic raw-count collapsing before CPM normalization) supporting Tier 1 (NCBI strict 1:1, conf `1.0`), Tier 2 (PANTHER LDO, conf `0.8`), and Tier 3 (`PTHR#####:SF##`, conf `0.5`).
- Added build-time `scripts/06_build_panther_map.py` (tested against real PANTHER v20.0 covering 7 reference species; `goat`, `sheep`, `guinea_pig`, and `hamster` absent in PANTHER 20.0 and skipped) and isolated HMM helper `scripts/06b_assign_unannotated_hmm.py` (requires external `pantherScore2.2.pl` + HMMER3 + proteome FASTA; never imported by the package). Because PANTHER's disclaimer page was Cloudflare-gated and FTP files carried no license file, derived maps are **build-on-demand** and are **not** bundled in the repository or wheel.
- Extended `SignatureBuilder` (`gene_space="panther"`, `min_tier`, donor-balanced tier-3 lineage-coherence gate logging dropped families and enforcing gene blacklists on members), `PhyloDeconvolver` (`feature_weights_by_species`, `family_members_by_species`), all four solvers (optional `feature_weights`), and CLI (`--gene-space panther`, `--panther-map`, `--min-tier`, `map-orthologs --tier-report`).
- Fixed feature-weight handling in `NuSVRDeconvolver`: applied `feature_weights` as `sample_weight` on the primal and `libsvm` SVR losses (instead of dividing `gw` by confidence, which inverted slopes on equal-magnitude marker blocks). Verified primal vs `libsvm` agreement to `~1e-4` and `1e-9` regression parity when `feature_weights=None` or all-ones.
- Optimized `SignatureBuilder.build()` with sparse group-averaging matmuls (`G_ct`, `G_dc`), sparse cell-level Welch t-test moments, and column-before-row slicing in the coherence gate (zero change to mathematical outputs; cut `human` `build (nogate)` from `40 s → 4.6 s/fold`).
- Added real-cell validation script `scripts/07_annotation_dropout_ablation.py` and shipped `src/phylodeconv/_data/signatures/benchmarks_panther_v060.csv` (108 summary rows from 300 raw runs across Experiments A, B, and C on all 7 real PBMC `.h5ad` atlases).

### Documentation & Follow-Up Hardening
- Added `docs/choosing_gene_space_and_solver.md` linking to the generated benchmark tables and summarizing the pre-registered PANTHER decision-rule outcomes.
- Added `src/phylodeconv/panther_fetch.py` and `phylodeconv fetch-panther-map` CLI subcommand (downloads PANTHER flat files locally into `~/.cache/phylodeconv/panther_feature_map.tsv.gz`; zero extra runtime dependencies; keeps MIT wheel free of unconfirmed-license third-party data).
- Added optional `native_ensembl_ids` column support (`--include-ensembl-col`) and indexing in `FeatureMapper` (100% backward compatible with 9-column maps; recovers `+73` Ensembl-only Tier-1 genes on `horse_annotated.h5ad`, `13,409 → 13,482`).
- Fixed swapped `e_value` (col 3) / `hmm_score` (col 4) parsing in `scripts/06b_assign_unannotated_hmm.py` (verified against real `pantherScore2.2.pl` line 275), auto-set `PERL5LIB`, added `--max-evalue` and `--use-hmmsearch`, and smoke-tested live `perl pantherScore2.2.pl` + HMMER 3.4 `hmmscan` against a mini-HMM built from `test.fasta` (`hmm_score=876.9, e_value=7.2e-269`).
- Added opt-in `include_unknown=False` (CLI `--include-unknown`) flat residual-sink component on `NNLSDeconvolver`, `DWLSDeconvolver`, and `MuSiCDeconvolver` (default off preserves v0.5.0 parity `< 1e-9`; documented as heuristic, not a calibrated absolute cell fraction).
- Verified full `pytest -q` suite locally on **Python 3.13.18** (`numpy 2.5.5`, `pandas 3.1.2`, `scipy 1.18.1`, `scikit-learn 1.10.0`, `threadpoolctl 3.8.0`): **38 passed**.

## 0.5.0 (2026-12-23)

Closes every remaining audit item and expands `dog` into a multi-study atlas (**6 / 7 species now multi-study**, **39 independent donors across 12 NCBI GEO series**, **297,410 raw → 278,927 post-QC → 230,986 immune cells**).

### Multi-Study Reference Expansion & Data Integrity Audits
- **Dog (`GSE301630` + `GSE313451`):** Expanded from 6 single-study dogs → **8 independent healthy dogs across 2 studies** (`pb_r = 0.9447`, 29,881 immune cells, 26,823 shared genes). Native `(280 × 7)` `κ_raw = 14.25 / κ_wz = 2.78` (`LOC*` dropped `104 → 47`); ortholog `(420 × 7)` `κ_raw = 8.61 / κ_wz = 3.15`. Canine `CD4⁺` neutrophils verified across 8/8 dogs in both studies; `DWLS` LODO improved `r = 0.806 → 0.857`, `rmse = 0.0830 → 0.0747`, `jsd = 0.0565 → 0.0466`.
- **Audited & excluded 4 candidate GEO datasets (documented in `donor_metadata.csv`):**
  - `cattle GSE225962 GSM7061075_C`: **exact byte/cell duplicate** of `GSE166245 GSM5066754_CO` (`bc_ov = 1.0000`, `pb_r = 1.00000`).
  - `cattle GSE218065 GSM6734048`: only 1,154 cells, lacks neutrophils (`0% CSF3R/CXCR2`), strong batch shift.
  - `horse GSE167260 GSM5100473`: GEO-labeled **reanalysis of `GSE148416 s1`**, not an independent donor.
  - `dog GSE225599` (7 healthy dogs, CanFam3.1): severe genome-annotation artifact (`CD79A = 6,652` vs `296/123` CPM across 100% of T cells; `MYO7A`/`RTL5`/`RPL32` 100×–5,000× inflated).
- **Fixed `LINC\d+` gap in `SignatureBuilder._NCRNA_RE`:** Removed all 6 remaining `LINC*` leaks from `human` (`LINC00926`, `LINC02273`, `LINC01550`, `LINC02446`, `LINC01871`, `LINC00996`). Human `DWLS` LODO improved `r = 0.887 → 0.890`, `rmse = 0.0562 → 0.0556`, `jsd = 0.0273 → 0.0262`.
- **Rebuilt `pan_mammal` (`150 × 5`, `κ_raw = 7.61`, `κ_wz = 2.33`):** 35 mammalian donors, 210,855 immune cells, 8,631 shared strict 1:1 genes.
- **Updated benchmarks:** `benchmarks_lodo_v050.csv` and `benchmarks_loso_v050.csv` (replaced `v040` CSVs). 6-mammal LOSO physiological mean improved to `r = 0.639 / rmse = 0.1033 / med_ct_r = 0.859` (`phylo_weighted/union`) and `r = 0.610 / rmse = 0.1090 / med_ct_r = 0.847` (`phylo_weighted/hierarchical`).

### Ensembl Ortholog Backfill, Provenance, CLI, Metrics & CI
- **Backfilled +6,418 verified, species-prefixed Ensembl gene IDs** (`scripts/00_backfill_ensembl.py`, MyGene.info + Ensembl REST) into `vertebrate_orthologs_ncbi.tsv.gz` (4.47 MB): `dog` missing `1,843 → 420` (97.5% covered), `goat` `1,982 → 745` (95.4%), `horse` `2,148 → 969` (94.3%; ortholog sig grew `340 → 394` genes), `chicken` `1,193 → 408` (97.0%), `sheep` `1,060 → 326` (98.0%), `guinea_pig` `1,607 → 1,254`, `hamster` `1,820 → 1,503`, `cattle` `490 → 315`, `human` protein-coding `1,135 → 991`, `swine` `290 → 236`, `mouse` `214 → 163`.
- **Added per-donor metadata (`donor_metadata.csv`)** via `scripts/build_donor_metadata.py`, `io.load_donor_metadata()`, and `phylodeconv manifest --donors` (39 included donors + 13 documented exclusions).
- **Added `build-signature` CLI subcommand** (supports `--donor-col`, `--output-variance`, `--selection-metric weighted_z|colnorm|linear`, `--exclude-unannotated`, `--exclude-isgs`).
- **Added `mean_bray_curtis`** compositional dissimilarity to `evaluate_deconvolution()` in `metrics.py`.
- **Added `.github/workflows/ci.yml`** (Python 3.10–3.12 `pytest` + clean-venv `.whl` install smoke test), `.gitignore`, and `[tool.ruff]`/`[tool.mypy]` config in `pyproject.toml`.

## 0.4.0 (2026-12-23)

Full 7-species real NCBI GEO scRNA-seq PBMC atlas rebuild with donor-balanced pseudobulks, strict NCBI 1:1 ortholog signatures, native + ortholog variance tables, full-pseudobulk `pan_mammal`, and leak-free Leave-One-Donor-Out (LODO) / Leave-One-Species-Out (LOSO) benchmarks.

### Rebuilt Reference Library (`src/phylodeconv/_data/signatures/`)
- Rebuilt all 7 species from **11 NCBI GEO series** covering **37 independent healthy, SPF, control, or unstimulated biological donors** (**284,620 raw cells → 266,444 post-QC → 227,947 purity-verified immune cells**), replacing v0.3.0/v0.3.1 patched artifacts:
  - **Cattle (`GSE166245`, `GSE338587`):** Expanded from 3 → **4 donors** (40,808 immune cells, 9 types). Eliminated the `Granulocyte` variance blowup (`median CV²`: `21.65 → 0.070` via explicit single-donor proxy fallback; `n_donors=1` warned).
  - **Swine (`GSE164263`, `GSE220297`):** 4 donors (24,494 immune cells, 8 types). Separated porcine `CD2⁻ BLK⁺ SOX13⁺` and `TRDC⁺` `gd_T` and isolated `CD8A⁺ CD3E⁻` `NK` across **both** studies; excluded `CD4⁺CD8A⁺` double-positive T cluster for single-positive lineage purity.
  - **Mouse (`GSE343642`, `GSE353538`):** 5 donors (29,325 immune cells, 8 types). Added `Trdc⁺ Trgc1/2⁺` `gd_T` and isolated pure `pDC+cDC` (135 cells across both studies). Runs full `donor_pseudobulk_welch_t` DE.
  - **Human (`GSE135779`, `GSE220297`):** Confirmed all 5 `GSE135779` donors are adult healthy controls (`aHD1`, `aHD3`–`aHD6`, 7 healthy donors total, 64,008 immune cells, 7 types). Sub-clustered naive `CD8_T` out of naive `CD4_T` (`cl0+cl8`) and resolved `NK` vs cytotoxic `CD8_T` inside `cl18`.
  - **Horse (`GSE148416`):** Expanded from 4 → **7 healthy horses** (22,339 immune cells, 7 types). Removed dropout-gated `NK` cluster (v0.3.0 had `CD3D/E/G == 0` gating artifact with `TRDC = 395` CPM; `<80` `CD3⁻ KLRD1⁺/PRF1⁺` cells exist in `GSE148416`). Full `donor_pseudobulk_welch_t` DE (`κ_raw`: `23.92`, `κ_wz`: `3.64`).
  - **Dog (`GSE301630`):** Expanded from 4 → **6 healthy dogs** (26,842 immune cells, 7 types). Verified canine `CD4⁺` neutrophils across 6/6 dogs (auto-guarded on cross-species transfer). Dropped unresolvable `NK` label (v0.3.0 `NK` expressed `CD8B = 443` CPM, overlapping `CD8_T`). Full `donor_pseudobulk_welch_t` DE (`κ_raw`: `13.19`, `κ_wz`: `3.34`).
  - **Chicken (`GSE220071`, `GSE224329`):** **Now strictly unstimulated baseline** (dropped post-IBV-vaccine `In4` and `Live4` samples). Added `GSE224329`, caught and **excluded `Sample_4` as a near-identical technical duplicate of `Sample_3`** (`4,890 / 4,893` shared 10x barcodes, pseudobulk `r = 0.999991`), leaving **4 genuinely independent unstimulated birds** (`Mock`, `S1`–`S3`; 20,131 immune cells, 6 types including `Thrombocyte` in both native and ortholog spaces). Applied `exclude_isgs=True` after observing elevated basal ISGs in `GSE220071 Mock` thrombocytes (`IFI6 = 3.72` vs `0.13` in `GSE224329`). Eliminated all 117 `ENSGALG*` IDs (`ENS* = 0`).
- **100% strict NCBI `ortholog_one2one`:** All 7 shipped ortholog signatures and `pan_mammal` contain **0 non-1:1 fallback genes** (`non_1to1_genes_manifest.json` updated accordingly).
- **15 / 15 variance tables:** Added `*_pbmc_variance_ortholog.tsv` for all 7 species plus `pan_mammal_pbmc_variance_ortholog.tsv` (and extended `load_variance("pan_mammal")` in `io.py`).
- **Rebuilt `pan_mammal` (`193 × 5`, `κ_raw = 7.16`, `κ_norm = 1.93`, `κ_wz = 2.28`):** Built directly from full 6-mammal donor-balanced ortholog pseudobulks (8,656 shared genes) across the 5 universally resolved mammalian compartments (`B_cell`, `CD4_T`, `CD8_T`, `DC`, `Monocyte`), requiring peak match in ≥ 5/6 mammals, `median log2FC ≥ 0.75`, `min log2FC ≥ 0.0`, and one-sample `p ≤ 0.05`.
- **Fresh `condition_curves.csv`, `benchmarks_lodo_v040.csv`, `benchmarks_loso_v040.csv`, and `dataset_manifest.csv`.** Removed obsolete `pruned_genes_v031.csv`.

### Pipeline & Minor Fixes
- Added reproducible rebuild scripts in `scripts/` (`01_download_geo.py`, `02_load_qc_cluster.py`, `annotation_maps.json`, `03_annotate_and_build.py`, `04_benchmark_lodo.py`) with automated lineage-purity assertions.
- Added `pan_mammal` alias support to `load_variance()` in `src/phylodeconv/io.py`.
- Added missing `Tuple` typing import in `src/phylodeconv/signature.py`.

## 0.3.1 (2026-12-23)

Audit-driven integrity, accuracy, performance, and packaging release.

### Packaging & Dependencies
- Moved reference signatures, variance tables, manifests, and NCBI ortholog database into `src/phylodeconv/_data/` and configured `[tool.setuptools.package-data]` + `importlib.resources` so built `.whl` and sdist archives are 100% self-contained.
- Removed unused heavy core dependencies (`anndata`, `matplotlib`, `seaborn`) and moved them to `[project.optional-dependencies]`. Added `threadpoolctl>=3.1`.
- Added `LICENSE` (MIT), `py.typed`, and `CHANGELOG.md`.

### Core Deconvolution (`deconv.py`)
- Wrapped primal L-BFGS-B linear `nu-SVR` in `threadpoolctl.threadpool_limits(limits=1)` to eliminate multi-threaded BLAS thrashing (5.8x-33.3x slowdown on 4-core CPUs in v0.3.0).
- Tightened primal continuation (`deltas=(5e-3, 1e-4, 2e-5)`, `gtol=1e-7`, `maxiter=500`) and added convergence reporting (`stats["converged"]`) and warnings.
- Fixed `DWLSDeconvolver._select_dampening` (replaced monotonically decreasing residual variance with Tsoucas et al. 2019 cross-subsample fraction-variance stability selection) and unified `max_weight_ratio`.
- Centralized input validation in `_validate_and_align` across all 4 deconvolvers: deduplicates duplicate genes (`sum` for bulk, `mean` for signature), handles partial `NaN`/`Inf` per sample (returning `NaN` rather than silent zeros on unsolvable samples), rejects strongly negative inputs, and warns on likely log-transformed bulks.
- Fixed permutation null gene-weight mismatch (self-weighted background sampling + optional `within_signature` permutation mode) and matched solver precision better.
- Separated `rmse_z` (against un-rescaled `X_z @ f`) from `rmse_corr` (against re-z-scored recon). Added optional `weight_mode="irls"`.
- Added sparse-bulk fallback for `abs_scale` (`abs_scale_fallback` flag + warning) when >50% of signature genes are zero.
- Fixed `MuSiCDeconvolver.compute_cross_subject_variance` single-donor fallback default to `"proxy"` (with warning + `donor_counts` metadata) and added health checks in `deconvolve()` for zero-inflation and extreme `CV^2`.

### Batch Correction (`batch.py`)
- Made `BatchCorrector` compatible with any deconvolver (`NuSVR`, `NNLS`, `DWLS`, `MuSiC`, custom) and stopped hardcoding `res.method`.
- Replaced `np.linalg.lstsq` + clipping in `deconvolve_s_mode` with genuine per-gene `scipy.optimize.nnls` matching the docstring.
- Kept top-level `stats` (`pearson_r`, `rmse_z`, `best_nu`, `p_value`, `abs_scale`) consistently anchored to pre-ComBat diagnostics alongside explicit `adjusted_*` columns.
- Aligned small-cohort variance-shrinkage warnings to `n < 10` (matching README) and added `min_scale_floor=0.1` against small/homogeneous variance collapse.

### Cross-Species Transfer (`phylo.py`)
- Added mass-conserving `lineage_mode="hierarchical"` (new default for `phylo_weighted`) to reconcile mismatched reference cell-type taxonomies without subset-averaging bias, plus weighted cross-species `fractions_sd` and `summary_stats`.
- Kept `lineage_mode="union"` for backward compatibility with an explicit bias warning; `consensus_signature` now warns when overriding `lineage_mode` and column-normalizes species before weighting.
- Added cross-species marker-inversion guard (`exclude_inverted_markers=True`) dropping known clade-divergent peaks (e.g., swine `CD8A` in `NK`, dog `CD4` in `Granulocyte`) during transfer.
- Defaulted `allow_symbol_match=False` (strict NCBI 1:1) and avoided silently swallowing non-overlap errors.

### Ortholog Mapper (`orthologs.py`)
- Shrunk human table from 194,157 to 44,556 rows (removed unreferenced `biological-region`, `pseudo`, `tRNA`, `rRNA`, `snoRNA`, `snRNA`, and duplicate unknown alias rows; total table `404,529 -> 254,928` rows, `5.55 MB -> 4.57 MB`).
- Rebuilt index loader using `csv.reader` + module-level cache (cut cold init from ~21.8 s to <1 s and repeat init to <1 ms).
- Excluded ambiguous multi-mapping Ensembl IDs and symbols instead of silently overwriting with the last row.
- Defaulted `allow_symbol_match=False`, fixed lowercase Ensembl version stripping, and stopped treating arbitrary unknown human tokens as mapped hits.

### Reference Signatures & Provenance (`signature.py`, `_data/`)
- Pruned 56 leaked housekeeping/ncRNA/histone/ISG rows across shipped signatures (logged in `_data/signatures/pruned_genes_v031.csv`).
- Upgraded `SignatureBuilder` with optional `donors=` donor-balanced pseudobulk DE, comprehensive regex blacklists, relaxation warnings with hard FDR floor, and `selection_metric="weighted_z"`.

### Metrics, I/O, CLI & Tests
- Added `median_cell_type_pearson_r`, `mean_cell_type_pearson_r`, `median_cell_type_spearman_rho`, `mean_sample_rmse`, `mean_jsd`, `mean_aitchison`, `bias`, and `slope` to `evaluate_deconvolution`.
- Added `load_variance()`, `load_manifest()`, and `normalize_cpm()` validation to `io.py`.
- Upgraded CLI with delimiter sniffing, `--solver dwls|music`, `--variance-file`, `--use-builtin-variance`, `--backend`, `--lineage-mode`, `--exclude-species`, `--include-chicken`, `--allow-symbol-match`, `--output-stats`, `--output-sd`, `manifest`, and `map-orthologs`.
