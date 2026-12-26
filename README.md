# phylodeconv (v0.9.0)

**Estimate circulating immune cell fractions directly from bulk RNA-seq across 11 vertebrate species—built for species where flow-cytometry antibodies are scarce or expensive and single-cell RNA-seq is too costly for large cohorts.**

Measuring white blood cell composition (neutrophils/granulocytes, lymphocytes, monocytes, and subsets) is essential across vaccine studies, infectious disease, ageing, and translational immunology. In non-model, veterinary, agricultural, and preclinical species—such as dogs, pigs, horses, cattle, hamsters, guinea pigs, goats, sheep, and chickens—validated species-specific flow-cytometry antibody panels are limited and expensive, while routine single-cell RNA-seq across large longitudinal cohorts is often cost-prohibitive and loses fragile granulocytes during droplet preparation.

`phylodeconv` is an open-source, fully offline Python package that infers cell-count fractions directly from standard whole-blood or PBMC bulk RNA-seq:

- **Counts cells, not just mRNA (`cell_size_factors`):** Standard bulk-RNA deconvolution models output each cell type's share of total *mRNA*, which systematically under-counts RNA-poor neutrophils in whole blood. `phylodeconv` converts mRNA weights to physiological cell-count fractions (default granulocyte factor `0.30`, empirically validated at `0.28`, patient-clustered 95% CI `[0.25, 0.31]` on matched-CBC human whole blood).
- **Automatic whole-blood vs. PBMC gating:** A conserved 15-marker upper-quartile (`q75`) granulocyte gate separates whole blood from gradient-purified PBMCs without per-species tuning, paired with selective cross-species `q95` spike capping.
- **Phylogenetic cross-species transfer across 11 vertebrates:** Built on 39 audited healthy/SPF donors (230,986 immune cells across 7 vertebrate single-cell atlases: human, mouse, dog, swine, cattle, horse, chicken) plus strict 1:1 ortholog transfer to 4 additional zero-shot mammals (Syrian hamster, guinea pig, goat, sheep) and an opt-in 3-tier PANTHER protein-family fallback (`phylodeconv fetch-panther-map`).
- **Four solvers & four opt-in extensions:** Stability-tuned `DWLSDeconvolver`, primal linear `NuSVRDeconvolver`, cross-subject `MuSiCDeconvolver`, and NB-weighted `NNLSDeconvolver`, plus opt-in non-immune TME purity (`tme_mode=True`), parent-constrained 17-subset human PBMCs (`human_fine17`), automatic microarray detection and Harp-style calibration, and empirical-Bayes cell-type expression purification.
- **Functional cell-state overlay (`overlay_cell_states`, new in v0.9.0):** Infers per-cell functional immune states (T-cell exhaustion, T-cell activation, naive/memory T, cytotoxicity, B-cell/plasma activation, myeloid M1/M2 polarization, granulocyte activation, interferon ISG, and proliferation) directly on top of fixed Stage 1 fractions across 10 ortholog-audited, whole-blood lineage-pure panels, with `3%` abundance-floor safety gating and Tier 2 condition-contrast testing (`Welch`/`Mann-Whitney` + 4-parameter HC3 interaction regression).

> **Important operational guidance:**
> - **Mammalian targets:** Pass the 6-mammal reference panel (`human`, `mouse`, `swine`, `dog`, `horse`, `cattle`) and exclude `chicken`, whose nucleated `Thrombocyte` signature can absorb platelet transcripts in mammalian PBMCs.
> - **Inflamed PBMCs:** Acute infection can mobilise low-density granulocytes (LDGs) into the Ficoll layer and trigger `tissue="auto"`; pass `tissue="pbmc"` explicitly when mononuclear-only fractions are required.
> - **Validation scope:** Ground-truth and healthy-baseline validation covers human, dog, swine, and horse; cattle, chicken, mouse, hamster, guinea pig, goat, and sheep as bulk targets are *supported, not independently validated* in this release.

## Installation

### Directly from GitHub
```bash
pip install git+https://github.com/gdsdhol-stack/phylodeconv.git
```

### From Release Wheel (`.whl`, self-contained with all built-in references)
```bash
pip install phylodeconv-0.9.0-py3-none-any.whl
```

### From Source
```bash
git clone https://github.com/gdsdhol-stack/phylodeconv.git
cd phylodeconv
pip install .            # or: pip install -e ".[dev]"
```

Optional extras: `pip install "phylodeconv[anndata,plot,dev]"`.

## Quickstart (Python API)

```python
import pandas as pd
from phylodeconv import (
    DWLSDeconvolver,
    NuSVRDeconvolver,
    PhyloDeconvolver,
    load_signature,
    normalize_cpm,
)

# 1. Load bulk RNA-seq counts or TPM (genes x samples)
bulk_cpm = normalize_cpm(pd.read_csv("dog_whole_blood_counts.tsv", sep="\t", index_col=0))

# 2. Load the 6-mammal ortholog reference panel (recommended for mammalian targets)
mammal_species = ["human", "mouse", "swine", "dog", "horse", "cattle"]
orth_sigs = {sp: load_signature(sp, gene_space="ortholog") for sp in mammal_species}

# 3. Run cell-size-calibrated phylogenetic deconvolution (DWLS or primal NuSVR)
phylo = PhyloDeconvolver(
    orth_sigs,
    deconvolver=DWLSDeconvolver(),  # or NuSVRDeconvolver(backend="primal")
    batch_mode="auto",
    signature_spike_cap_q="auto_cross_species",
)
# Use tissue="auto" for whole blood, or tissue="pbmc" for gradient-purified PBMCs
res = phylo.deconvolve(bulk_cpm, target_species="dog", tissue="auto")
print(res.fractions.head())   # Calibrated cell-count fractions (sum to 1.0)
print(res.stats.head())       # Fit-quality diagnostics (fit_r, coverage, fit_ok)

# 4. Overlay functional immune cell states (activation, exhaustion, M1/M2, cytotoxicity, ISG)
from phylodeconv import overlay_cell_states
states = overlay_cell_states(res, bulk_cpm, target_species="dog")
print(states.scores.head())      # Composition-adjusted per-cell log2(CPM/f_mRNA + 1)
print(states.confidence.head())  # 'high' vs 'low_abundance_rollup' (< 3% floor)
```

## Command-Line Interface

Valid `--solver` values for `deconvolve` are **`dwls`**, **`nu-svr`** (aliases `nusvr`, `nu_svr`), **`music`**, and **`nnls`**.

```bash
phylodeconv --version
phylodeconv list-references
phylodeconv manifest
phylodeconv manifest --donors
phylodeconv deconvolve --bulk dog_blood.tsv --species dog --solver dwls --normalize-cpm --strict-fit --output dog_out.tsv
phylodeconv phylo-deconvolve --bulk hamster_blood.tsv --target-species hamster --mode phylo_weighted --lineage-mode hierarchical --normalize-cpm --output hamster_out.tsv --output-stats hamster_stats.tsv --output-states hamster_states.tsv
phylodeconv overlay-states --fractions hamster_out.tsv --bulk hamster_blood.tsv --target-species hamster --output hamster_states.tsv
phylodeconv fetch-panther-map   # optional: download PANTHER v20.0 protein-family map on demand
```

## Built-In Reference Library

All 15 PBMC signature matrices (`src/phylodeconv/_data/signatures/`) plus `human_fine17` (`713 × 17`, built from 110 FACS-sorted profiles in GSE107011 with 13 bulk PBMCs held out) and matching variance tables are built with donor-balanced pseudobulk averaging, strict NCBI `ortholog_one2one` mapping (`0` symbol-fallback genes), comprehensive regex blacklists, and `weighted_z` condition-number selection (`selection_metric="weighted_z"`, γ = 0.75).

<!-- BEGIN GENERATED: reference_library -->
| Species | GEO Accession(s) | Donors | Immune Cells | DE Method | Native `(G × K)` (κ_raw / κ_wz) | Ortholog `(G × K)` (κ_raw / κ_wz) | Provenance Status |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- | :--- |
| Cattle (*Bos taurus*) | `GSE166245`, `GSE338587` | 4 | 40,808 | `cell_welch_t` | `270 × 9` (107.46 / 7.36) | `270 × 9` (129.65 / 7.92) | `healthy_control_pbmc_multi_study` |
| Swine (*Sus scrofa*) | `GSE164263`, `GSE220297` | 4 | 24,494 | `cell_welch_t` | `320 × 8` (63.86 / 6.43) | `320 × 8` (16.92 / 5.80) | `healthy_control_pbmc_multi_study` |
| Mouse (*Mus musculus*) | `GSE343642`, `GSE353538` | 5 | 29,325 | `donor_pseudobulk_welch_t` | `393 × 8` (102.22 / 7.71) | `315 × 8` (119.74 / 7.49) | `healthy_spf_control_pbmc_multi_study` |
| Human (*Homo sapiens*) | `GSE135779`, `GSE220297` | 7 | 64,008 | `donor_pseudobulk_welch_t` | `210 × 7` (37.95 / 4.70) | `210 × 7` (38.65 / 4.73) | `healthy_adult_pbmc_multi_study` |
| Horse (*Equus caballus*) | `GSE148416` | 7 | 22,339 | `donor_pseudobulk_welch_t` | `705 × 7` (23.92 / 3.63) | `394 × 7` (20.54 / 3.16) | `healthy_pbmc_single_study` |
| Dog (*Canis lupus familiaris*) | `GSE301630`, `GSE313451` | 8 | 29,881 | `donor_pseudobulk_welch_t` | `280 × 7` (14.25 / 2.78) | `420 × 7` (8.61 / 3.15) | `healthy_control_pbmc_multi_study` |
| Chicken (*Gallus gallus*) | `GSE220071`, `GSE224329` | 4 | 20,131 | `donor_pseudobulk_welch_t` | `180 × 6` (6.03 / 3.97) | `180 × 6` (5.58 / 3.97) | `unstimulated_healthy_pbmc_multi_study` |
| Pan-Mammal (6/6) | 6 mammals above | 35 | 210,855 | Cross-species `p ≤ 0.05` + ≥5/6 peak | — | `150 × 5` (7.61 / 2.33) | `pan_mammal_shared_5ct` |

Source: `dataset_manifest.csv` and `donor_metadata.csv` (39 included / 13 excluded donor entries across 12 GEO series).
<!-- END GENERATED: reference_library -->

Per-donor metadata (including all 13 documented exclusions, such as the CanFam3.1 `CD79A` artifact in GSE225599) lives in `src/phylodeconv/_data/signatures/donor_metadata.csv` (`load_donor_metadata()` / `phylodeconv manifest --donors`).

## Key Benchmarks (v0.8.0)

Full benchmark CSVs and reports live in [`benchmarks/`](benchmarks/), and the complete manuscript (PDF, LaTeX source, and 300-DPI figures) lives in [`manuscript_v080/`](manuscript_v080/).

- **Matched-CBC Human Whole Blood (`GSE253782`, n = 73 across 20 cardiac-surgery patients):** `DWLS` pooled 3-part `r = 0.985`, `RMSE = 0.0559`, `Lin's CCC = 0.984`. Disabling cell-size scaling degrades 6-mammal `DWLS` RMSE from `0.0595` to `0.2233` (`CCC 0.982 → 0.598`), confirming causal impact; empirical fitting yields `c_gran* = 0.28` (patient-clustered 95% bootstrap CI `[0.25, 0.31]`).
- **Strictly Healthy-Only External Validation (`n = 255` across 3 cohorts with published CIBERSORTx outputs):**
  - *Healthy-visit adult human WB (`GSE231409`, n = 15):* `v0.8.0 DWLS` and `NuSVR` satisfy **3/3** NCBI clinical bounds (raw CIBERSORTx: 0/3; per-sample 22-col size-corrected CIBERSORTx: 2/3, 3/3 under 3-lineage renormalisation). Matched-scale concordance across all `n = 197` samples reaches pooled `CCC = 0.918` (mRNA scale) and `0.821` (cell scale).
  - *Untreated baseline aged dog WB (`Canine_WB_ZT135292 Pre-tx`, n = 10):* `v0.8.0 NuSVR` satisfies **3/3 Merck & 3/3 Cornell** bounds (`DWLS` 2/3 M, 3/3 C; raw CIBERSORTx 0/3 M, 1/3 C; per-sample size-corrected CIBERSORTx 3/3 M, 3/3 C). Matched cell-scale concordance across all `n = 20` dogs reaches `CCC = 0.954–0.961`.
  - *COVID-19 PBMCs (`GSE157859`, n = 38, 0 healthy controls—excluded from healthy clinical bands):* `DWLS` tracks published CIBERSORTx (`Lymphocyte r = 0.971`, `Monocyte r = 0.936`; matched cell-scale `CCC = 0.808`), avoids DC inflation (`2.74%` vs `13.43%`), and captures Stage R vs Stage T lymphocyte recovery (`+7.22 pp`, `p = 0.0123`).
- **Internal Strictly Healthy Multi-Species Clinical Checks (8 healthy baseline subsets):** `v0.8.0 DWLS` passes **16/24** Merck/NCBI checks (mean distance `2.74 pp`; `7/9` Cornell), and `NuSVR` passes **15/24** Merck/NCBI (`3.14 pp`; **9/9** Cornell).

### 1. Leak-Free Leave-One-Donor-Out (LODO) CV — Physiological Mixtures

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

### 2. Zero-Shot Leave-One-Species-Out (LOSO) CV — 6 Mammals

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

### 4. Calibrated Fit-Quality Thresholds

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

## Running the Test Suite

```bash
pytest -v
ruff check src tests scripts
mypy src
python scripts/make_readme_tables.py --check
```

## Manuscript & Citation

The full manuscript—*"Counting cells, not transcripts: cell-size-calibrated, phylogenetically reconciled immune deconvolution across vertebrates"*—is included in [`manuscript_v080/phylodeconv_v080_manuscript.pdf`](manuscript_v080/phylodeconv_v080_manuscript.pdf).

- **Author:** Gagandeep Singh (Independent Researcher)
- **Correspondence:** gdsdhol@gmail.com
- **ORCID:** [0000-0003-3260-2631](https://orcid.org/0000-0003-3260-2631)
- **License:** MIT
