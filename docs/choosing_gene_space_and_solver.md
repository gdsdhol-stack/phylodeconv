# Choosing a Gene Space and Solver

This short guide summarizes when to use each gene space and solver in `phylodeconv 0.6.0`, grounded directly in the generated benchmark tables in [`README.md`](../README.md) (`benchmarks_lodo_v050.csv`, `benchmarks_loso_v050.csv`) and the Phase 6 PANTHER ablation table ([`benchmarks_panther_v060.csv`](../src/phylodeconv/_data/signatures/benchmarks_panther_v060.csv)).

## 1. Choosing a Gene Space

| Gene space | Default? | Best used when | Key trade-offs |
| --- | --- | --- | --- |
| `native` | Yes (`deconvolve`) | Bulk RNA-seq is from one of the 7 built-in reference species (`cattle`, `swine`, `mouse`, `human`, `horse`, `dog`, `chicken`) using native symbols. | Highest marker coverage and species-specific resolution; cannot transfer across species. |
| `ortholog` | Yes (`phylo-deconvolve`) | Cross-species transfer (e.g., goat, sheep, guinea pig, hamster) or harmonized human-symbol bulks. | 100% strict NCBI `ortholog_one2one` markers (zero paralog ambiguity); drops unannotated `LOC*`/`ENS*` genes (e.g., horse native 705 → ortholog 394). |
| `panther` | **Opt-in** | Working with poorly annotated genomes or symbol-dropout bulks after running `phylodeconv fetch-panther-map` (writes `~/.cache/phylodeconv/panther_feature_map.tsv.gz`; pass `--include-ensembl-col` to also index Ensembl IDs). | Collapses raw counts to Tier 1 (NCBI 1:1, conf `1.0`), Tier 2 (PANTHER LDO, conf `0.8`), and Tier 3 (`PTHR#####:SF##`, conf `0.5`) with a lineage-coherence gate before CPM normalization. Because PANTHER redistribution terms could not be confirmed automatically, the derived map is fetched on demand locally (not bundled in the wheel). |

### Empirical PANTHER Ablation Summary (`benchmarks_panther_v060.csv`)

- **Controlled dropout (mouse & human, 5 seeds each, real PBMC `.h5ad`):** At ≥35% symbol dropout, gated Tier-1+2+3 improved RMSE over Tier-1+2 in 7/8 `(species × dropout × solver)` settings and improved `median_ct_r` in 8/8 settings.
- **Natural poor annotation (LODO, real PBMC `.h5ad`):**
  - `dog`: passed the pre-registered default-candidate rule on both `DWLS` and `NuSVR` (`tier1_2` and `tier1_2_3_gate`), though kept opt-in globally.
  - `horse`: mixed on LODO (improved `DWLS` RMSE `0.0907 → 0.0885 / 0.0896`, slight `NuSVR` regression `0.0835 → 0.0839 / 0.0846`), **strong LOSO gain** (`hierarchical` RMSE `0.1773 → 0.1493`).
  - `chicken`: mixed on LODO (strong `NuSVR` gain `rmse 0.1356 → 0.1186`, `med_ct_r 0.688 → 0.769`; `DWLS` RMSE improved `0.0854 → 0.0777` but `med_ct_r` dropped `0.022`, slightly past the `0.02` guard).
- **6-mammal LOSO (mean across mammals, `hierarchical`):** `ortholog_tier1` RMSE `0.1094` (`med_ct_r 0.813`) → `panther_tier1_2` `0.1027` (`0.845`) → `panther_tier1_2_3_gate` `0.1017` (`0.831`). `shared` lineage mode was essentially flat (`0.1227 → 0.1215 / 0.1217`).

## 2. Choosing a Solver

All four solvers accept `--solver` on the CLI (`nu-svr` plus aliases `nusvr`/`nu_svr`, `dwls`, `music`, `nnls`) and emit calibrated `fit_r`, `coverage_gene_frac`, `coverage_expr_frac`, `fit_ok`, and `fit_flag` diagnostics:

- **`dwls`** — Strong default for within-species bulk deconvolution when signature coverage is high (lowest mean LODO RMSE across most shipped species in `README.md` generated LODO table). No built-in permutation p-value; always inspect `fit_ok` / `fit_r`.
- **`nu-svr` (default, variance-weighted `γ=0.75`)** — Robust L1/Huber loss against outlier genes and cross-platform artifacts; provides empirical permutation p-values (`--permutations`). Preferred for `phylo-deconvolve` cross-species transfer and noisy bulks.
- **`music`** — Incorporates cross-subject variance tables (`--use-builtin-variance` or `--variance-file`) to downweight donor-variable markers. Note that cattle `Granulocyte` rests on 1 donor with proxy variance.
- **`nnls`** — Fast unweighted non-negative least-squares baseline; most sensitive to outlier genes and unmodelled cell types.
- **Optional `--include-unknown` (`nnls`, `dwls`, `music` only):** Appends a flat residual-sink `"unknown"` column (default off) to absorb unmodelled background signal and expose `unknown_frac` in `stats`. Treat `unknown_frac` as a heuristic residual diagnostic, **not** a calibrated absolute proportion of unknown cells.

## 3. Guarding Against Invalid Inputs

Always check `fit_ok` and `fit_flag` (`ok | low_fit | low_coverage | nan`) in the output TSV or pass `--strict-fit` to exit with code `3` when any sample fails empirically calibrated thresholds (`src/phylodeconv/_data/signatures/fit_thresholds.json`). See the **Interpreting Results & `fit_ok`** and **Limitations** sections in [`README.md`](../README.md).
