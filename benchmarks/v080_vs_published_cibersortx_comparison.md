# Empirical Head-to-Head Comparison: `phylodeconv v0.8.0` vs. Author-Published CIBERSORTx Outputs

## 1. Executive Verdict

Across three independent published RNA-seq cohorts totaling **255 samples** spanning human whole blood (`GSE231409`, $n = 197$) [cite: 512], human COVID-19 PBMCs (`GSE157859`, $n = 38$) [cite: 317], and canine whole blood (`Canine_WB_ZT135292`, $n = 20$), **`phylodeconv v0.8.0` (6-mammal reference panel) tracks author-published CIBERSORTx [cite: 25] sample-level variation strongly while decisively outperforming published CIBERSORTx against species clinical CBC reference ranges in whole blood**:

- **Human Healthy Adult Whole Blood (`GSE231409`, $n = 15$, NCBI NBK615342 reference):** `phylodeconv v0.8.0` achieves **3/3 lineages in-reference** for both `DWLS` (`100.0%` Granulocyte, `80.0%` Lymphocyte, `93.3%` Monocyte of individual samples in-reference; $\Delta = 0.00\text{ pp}$) and `NuSVR` (`73.3%`, `53.3%`, `80.0%` in-reference; $\Delta = 0.00\text{ pp}$), whereas author-published CIBERSORTx LM22 B-mode scores **0/3** (`19.33%` Granulocyte vs. `46–81%` reference, $\Delta = -26.67\text{ pp}$). Across all $n = 197$ samples, `v0.8.0 DWLS` correlates tightly with published CIBERSORTx (`B_cell r = 0.9365`, `Lymphocyte r = 0.9117`, `T_total r = 0.8699`, `Granulocyte r = 0.8625`).
- **Canine Whole Blood (`Canine_WB_ZT135292`, $n = 20$, Merck Veterinary Manual & Cornell AHDC references):** Off-the-shelf `phylodeconv v0.8.0 NuSVR` achieves **3/3 in-reference on both Merck and Cornell bounds** (`77.99%` Granulocyte, `16.89%` Lymphocyte, `4.72%` Monocyte; `100%`/`75%`/`95%` samples in Merck bounds) and correlates strongly with the authors' custom canine scRNA-seq (`GSE225599` [cite: 523]) CIBERSORTx S-mode output (`Granulocyte r = 0.8075`, `CD8/NK r = 0.8132`, `Lymphocyte r = 0.7643`, `Monocyte r = 0.7456`, `POOLED_6PART r = 0.8410`). Published custom-dog CIBERSORTx S-mode scores **0/3 Merck** and **1/3 Cornell** (`32.84%` Granulocyte, `19.58%` Monocyte, `11.93%` DC).
- **Human COVID-19 PBMCs (`GSE157859`, $n = 38$, `tissue="pbmc"`):** Both `phylodeconv v0.8.0` (`DWLS` and `NuSVR`) and published CIBERSORTx S-mode achieve **3/3 PBMC lineages in-reference**, with `v0.8.0 DWLS` attaining higher per-sample in-reference coverage (`94.7%` Lymphocyte and `94.7%` Monocyte vs. `84.2%` and `76.3%` for CIBERSORTx), realistic blood DC proportions (`2.74%` DWLS / `0.69%` NuSVR vs. `13.43%` inflated CIBERSORTx DC), and high head-to-head concordance (`Lymphocyte r = 0.9707`, `Monocyte r = 0.9360`, `T_total r = 0.8911`, `CD4_T r = 0.8556`, `NK r = 0.8183`, `POOLED_6PBMC r = 0.7875`, `CCC = 0.7740`).
- **Two Actionable Pre-Release Findings Identified for `v0.8.0`:**
  1. **Avian `Thrombocyte` Guard (Recommended Patch before Release):** Passing `chicken` alongside mammalian references in `PhyloDeconvolver` when deconvolving mammalian samples allows avian `Thrombocyte` (`cell_size_factor = 0.2`) to absorb substantial signal on platelet-contaminated PBMCs (`GSE157859` DWLS Lymphocyte drops from `78.41%` to `58.63%`, failing the `64.3–94.5%` PBMC bound). Restricting mammalian targets to the 6-mammal reference panel eliminates this leakage completely.
  2. **Explicit `tissue="pbmc"` Guidance for Inflamed PBMCs:** Acute COVID-19 PBMCs carry low-density granulocytes (`S100A8/S100A9/S100A12`), causing `tissue="auto"` to assign `15.01%` (`DWLS`) / `11.92%` (`NuSVR`) Granulocyte; passing `tissue="pbmc"` restores exact `0.00%` Granulocyte and `3/3` in-reference accuracy.

---

## 2. Cohorts & Provenance

| Cohort | Species & Tissue | Samples ($n$) | Expression Input | Published CIBERSORTx Output Used | Source Repository / Study |
| :--- | :--- | :---: | :--- | :--- | :--- |
| `GSE231409_Human_WB` | Human peripheral whole blood (PAXgene) | 197 (`15` healthy adults; `132` nasal swabs excluded) | Raw counts (`21,345` HGNC symbols from author `tax_table`) | Author LM22 B-mode (`197/197` $P < 0.05$) | Hurst et al. (2025) [cite: 512]; `mskelly7/COVID_RNASeq_Age` |
| `GSE157859_Human_PBMC` | Human COVID-19 PBMC | 38 | TPM (`12,942` HGNC symbols mapped from ENSG) | Author S-mode PBMC (`38/38` $P = 0$) | Chen et al. (2022) [cite: 317]; `poseidonchan/TAPE` + GEO `GSE157859` |
| `Canine_WB_ZT135292` | Aged dog (*Canis lupus familiaris*) whole blood | 20 (`10` Pre / `10` Post paired dogs) | TPM (`15,085` human orthologs via `OrthologMapper`) | Author S-mode custom canine scRNA (`GSE225599` [cite: 523]; `20/20` $P = 0$) | `ZT135292/Comparative-transcriptomic-profiling-of-MSC-NMN-Rapa` |

**`phylodeconv v0.8.0` Configuration:** `PhyloDeconvolver` with the 6-mammal reference panel (`human, mouse, swine, dog, horse, cattle`), `batch_mode="auto"`, `signature_spike_cap_q="auto_cross_species"`, `cell_size_factors="inherit"` (`Granulocyte = 0.3`, `Monocyte = 1.5`, `DC = 1.5`, `Lymphocytes = 1.0`), evaluated with both `DWLSDeconvolver()` and `NuSVRDeconvolver(backend="primal", n_permutations=0)`.

---

## 3. Comparison Against Species Clinical CBC Reference Intervals

### 3A. Human Healthy Adult Whole Blood (`GSE231409`, $n = 15$, NCBI NBK615342)

| Method | Granulocyte (%, mean ± SD) [Ref: 46–81%] | Gran. Samples In-Ref (%) | Lymphocyte (%, mean ± SD) [Ref: 18–52%] | Lymph. Samples In-Ref (%) | Monocyte (%, mean ± SD) [Ref: 3–10%] | Mono. Samples In-Ref (%) | Lineages In-Ref |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Published CIBERSORTx LM22 B-mode** | `19.33 ± 6.14` ($\Delta = -26.67\text{ pp}$) | 0.0% | `58.72 ± 6.75` ($\Delta = +6.72\text{ pp}$) | 26.7% | `17.75 ± 3.76` ($\Delta = +7.75\text{ pp}$) | 0.0% | **0 / 3** |
| **`phylodeconv v0.8.0` DWLS** | `65.85 ± 9.64` ($\Delta = 0.00\text{ pp}$) | **100.0%** | `26.85 ± 8.93` ($\Delta = 0.00\text{ pp}$) | **80.0%** | `6.55 ± 2.16` ($\Delta = 0.00\text{ pp}$) | **93.3%** | **3 / 3** |
| **`phylodeconv v0.8.0` NuSVR** | `69.53 ± 12.68` ($\Delta = 0.00\text{ pp}$) | 73.3% | `22.17 ± 12.19` ($\Delta = 0.00\text{ pp}$) | 53.3% | `7.81 ± 2.38` ($\Delta = 0.00\text{ pp}$) | 80.0% | **3 / 3** |

### 3B. Canine Whole Blood (`Canine_WB_ZT135292`, $n = 20$ all / $n = 10$ Pre baseline)

| Method | Subset | Granulocyte (%, mean ± SD) [Merck 58–90%; Cornell 44.1–84%] | Lymphocyte (%, mean ± SD) [Merck 8–21%; Cornell 14–45%] | Monocyte (%, mean ± SD) [Merck 2–10%; Cornell 2–9%] | Merck In-Ref (Samples %) | Cornell In-Ref (Samples %) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Published CIBERSORTx S-mode (Custom Dog)** | All ($n=20$) | `32.84 ± 8.01` | `35.65 ± 4.48` | `19.58 ± 4.31` | **0 / 3** (`0/0/0%`) | **1 / 3** (`10/100/0%`) |
| **`phylodeconv v0.8.0` DWLS** | All ($n=20$) | `67.00 ± 10.73` | `24.09 ± 8.82` | `7.27 ± 3.23` | **2 / 3** (`90/30/85%`) | **3 / 3** (`95/90/75%`) |
| **`phylodeconv v0.8.0` NuSVR** | All ($n=20$) | `77.99 ± 6.68` | `16.89 ± 5.25` | `4.72 ± 1.90` | **3 / 3** (`100/75/95%`) | **3 / 3** (`80/75/95%`) |
| **Published CIBERSORTx S-mode (Custom Dog)** | Pre ($n=10$) | `36.62 ± 9.49` | `34.58 ± 5.86` | `18.24 ± 4.64` | **0 / 3** (`0/0/0%`) | **1 / 3** (`20/100/0%`) |
| **`phylodeconv v0.8.0` DWLS** | Pre ($n=10$) | `65.06 ± 13.59` | `25.71 ± 11.65` | `7.25 ± 3.06` | **2 / 3** (`90/30/80%`) | **3 / 3** (`90/80/60%`) |
| **`phylodeconv v0.8.0` NuSVR** | Pre ($n=10$) | `79.24 ± 8.03` | `15.71 ± 6.54` | `4.90 ± 1.79` | **3 / 3** (`100/70/100%`) | **3 / 3** (`70/60/100%`) |

### 3C. Human COVID-19 PBMCs (`GSE157859`, $n = 38$, PBMC / NCBI Human bounds)

| Method & Mode | Granulocyte (%, mean ± SD) [Ref: 0–5%] | Lymphocyte (%, mean ± SD) [Ref: 64.3–94.5%] | Monocyte (%, mean ± SD) [Ref: 5.5–35.7%] | Samples In-Ref (Gran / Lymph / Mono %) | Lineages In-Ref |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Published CIBERSORTx S-mode (TAPE)** | `0.00 ± 0.00` | `72.43 ± 10.04` | `14.14 ± 9.49` | `100.0 / 84.2 / 76.3%` | **3 / 3** (DC `13.43%`) |
| **`v0.8.0` DWLS (`tissue="pbmc"`, Mammals-6)** | `0.00 ± 0.00` | `78.41 ± 7.84` | `18.85 ± 7.59` | **`100.0 / 94.7 / 94.7%`** | **3 / 3** (DC `2.74%`) |
| **`v0.8.0` NuSVR (`tissue="pbmc"`, Mammals-6)** | `0.00 ± 0.00` | `77.61 ± 13.85` | `21.69 ± 13.67` | `100.0 / 76.3 / 76.3%` | **3 / 3** (DC `0.69%`) |
| *Sensitivity:* `v0.8.0` DWLS (`tissue="auto"`, Mammals-6) | `15.01 ± 10.53` | `68.75 ± 12.98` | `14.08 ± 3.56` | `18.4 / 71.1 / 100.0%` | 2 / 3 |
| *Sensitivity:* `v0.8.0` NuSVR (`tissue="auto"`, Mammals-6) | `11.92 ± 9.05` | `69.97 ± 15.86` | `17.44 ± 7.72` | `26.3 / 68.4 / 86.8%` | 2 / 3 |
| *Ablation:* `v0.8.0` DWLS (`tissue="pbmc"`, All-7 w/ chicken) | `0.00 ± 0.00` | `58.63 ± 11.89` | `13.71 ± 5.22` | `100.0 / 36.8 / 97.4%` | 2 / 3 (Thrombocyte leak) |

---

## 4. Sample-Level Concordance: `phylodeconv v0.8.0` vs. Published CIBERSORTx

### 4A. Human Whole Blood (`GSE231409`, $n = 197$)

| Lineage | DWLS Pearson $r$ | DWLS Spearman $\rho$ | DWLS Mean (`v0.8.0` vs. CSX, %) | NuSVR Pearson $r$ | NuSVR Spearman $\rho$ | NuSVR Mean (`v0.8.0` vs. CSX, %) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Granulocyte** | 0.8625 | 0.8770 | `50.50%` vs. `13.55%` | 0.8310 | 0.8428 | `49.00%` vs. `13.55%` |
| **Lymphocyte** | 0.9117 | 0.9246 | `42.26%` vs. `68.87%` | 0.8980 | 0.9187 | `43.59%` vs. `68.87%` |
| **Monocyte** | 0.5531 | 0.4898 | `6.29%` vs. `15.25%` | 0.7298 | 0.6901 | `6.84%` vs. `15.25%` |
| **B cell** | 0.9365 | 0.9300 | `9.09%` vs. `14.80%` | 0.9042 | 0.9186 | `8.30%` vs. `14.80%` |
| **T total** | 0.8699 | 0.8636 | `29.00%` vs. `42.45%` | 0.8564 | 0.8581 | `33.28%` vs. `42.45%` |
| **CD4 T** | 0.6598 | 0.6437 | `11.21%` vs. `17.01%` | 0.5715 | 0.5829 | `10.89%` vs. `17.01%` |
| **CD8 T** | 0.7381 | 0.7472 | `16.93%` vs. `25.44%` | 0.7633 | 0.7566 | `20.68%` vs. `25.44%` |
| **NK** | 0.6623 | 0.6887 | `4.17%` vs. `11.62%` | 0.5690 | 0.6020 | `2.01%` vs. `11.62%` |
| **DC** | -0.0830 | -0.0425 | `0.95%` vs. `0.08%` | 0.1720 | 0.1816 | `0.58%` vs. `0.08%` |

*Note:* The systematic positive offset in Granulocyte (`+36.95 pp` DWLS / `+35.44 pp` NuSVR) and negative offsets in Lymphocyte (`-26.61 pp`) and Monocyte (`-8.96 pp`) reflect `phylodeconv`'s leukocyte mRNA cell-size correction (`Granulocyte = 0.3x`, `Monocyte = 1.5x`), which converts mRNA fractions into physiological cell counts matching clinical CBC reference ranges (Section 3A).

### 4B. Human COVID-19 PBMCs (`GSE157859`, $n = 38$, `tissue="pbmc"`)

| Lineage | DWLS $r$ | DWLS $\rho$ | DWLS RMSE (frac) | DWLS CCC | NuSVR $r$ | NuSVR $\rho$ | NuSVR RMSE (frac) | NuSVR CCC |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Lymphocyte** | 0.9707 | 0.9114 | 0.0670 | 0.7680 | 0.9573 | 0.9350 | 0.0725 | 0.8314 |
| **Monocyte** | 0.9360 | 0.8617 | 0.0589 | 0.7912 | 0.9474 | 0.9063 | 0.0934 | 0.7328 |
| **T total** | 0.8911 | 0.9072 | 0.1040 | 0.6669 | 0.8549 | 0.7855 | 0.1691 | 0.5186 |
| **CD4 T** | 0.8556 | 0.8899 | 0.0868 | 0.6539 | 0.8645 | 0.8462 | 0.0960 | 0.6823 |
| **NK** | 0.8183 | 0.8750 | 0.0372 | 0.7279 | 0.8484 | 0.7779 | 0.0329 | 0.7943 |
| **B cell** | 0.7579 | 0.8072 | 0.0824 | 0.6050 | 0.7228 | 0.8050 | 0.1096 | 0.5118 |
| **CD8 T** | 0.6572 | 0.6282 | 0.0433 | 0.6542 | 0.5992 | 0.5008 | 0.0930 | 0.4169 |
| **DC** | 0.1991 | 0.1257 | 0.1104 | 0.0081 | 0.1897 | 0.1800 | 0.1303 | 0.0034 |
| **POOLED_6PBMC ($N=228$)** | **0.7875** | **0.7087** | **0.0744** | **0.7740** | **0.7774** | **0.6982** | **0.0972** | **0.7142** |

### 4C. Canine Whole Blood (`Canine_WB_ZT135292`, $n = 20$)

| Lineage | NuSVR $r$ | NuSVR $\rho$ | NuSVR Mean (`v0.8.0` vs. CSX, %) | DWLS $r$ | DWLS $\rho$ | DWLS Mean (`v0.8.0` vs. CSX, %) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Granulocyte** | **0.8075** | **0.7865** | `77.99%` vs. `32.84%` | 0.4959 | 0.5444 | `67.00%` vs. `32.84%` |
| **Lymphocyte** | **0.7643** | 0.6406 | `16.89%` vs. `35.65%` | 0.5823 | 0.6917 | `24.09%` vs. `35.65%` |
| **Monocyte** | 0.7456 | 0.7173 | `4.72%` vs. `19.58%` | **0.8562** | **0.7835** | `7.27%` vs. `19.58%` |
| **B cell** | **0.7151** | **0.7609** | `4.43%` vs. `8.35%` | 0.2750 | 0.5353 | `10.03%` vs. `8.35%` |
| **CD4 T** | **0.6849** | **0.7910** | `5.36%` vs. `13.38%` | 0.1769 | 0.3323 | `8.05%` vs. `13.38%` |
| **CD8 / NK** | **0.8132** | **0.8526** | `5.83%` vs. `13.92%` | 0.7162 | 0.5729 | `4.01%` vs. `13.92%` |
| **DC** | **0.4427** | **0.6812** | `0.39%` vs. `11.93%` | -0.0274 | -0.1639 | `1.63%` vs. `11.93%` |
| **POOLED_6PART ($N=120$)** | **0.8410** | **0.6850** | `16.46%` vs. `16.67%` | **0.8150** | **0.5426** | `16.33%` vs. `16.67%` |

---

## 5. Biological Contrast & Runtime Validation

### 5A. Developmental Pediatric-to-Adult Shift (`GSE231409` Uninfected: `0–5y` $n = 10$ vs. `Adult` $n = 16$)

| Method | Granulocyte (0–5y -> Adult, $\Delta$, Mann–Whitney $p$) | Lymphocyte (0–5y -> Adult, $\Delta$, $p$) | B cell (0–5y -> Adult, $\Delta$, $p$) | Monocyte (0–5y -> Adult, $\Delta$, $p$) |
| :--- | :---: | :---: | :---: | :---: |
| **Published CIBERSORTx LM22** | `10.36% -> 19.35%` (`+8.98 pp`, $p = 8.18 \times 10^{-4}$) | `75.91% -> 58.60%` (`-17.31 pp`, $p = 3.51 \times 10^{-5}$) | `22.14% -> 8.81%` (`-13.33 pp`, $p = 2.79 \times 10^{-5}$) | `11.47% -> 18.07%` (`+6.60 pp`, $p = 6.75 \times 10^{-4}$) |
| **`phylodeconv v0.8.0` DWLS** | `39.19% -> 66.26%` (`+27.07 pp`, $p = 6.91 \times 10^{-5}$) | `54.54% -> 26.45%` (`-28.09 pp`, $p = 3.51 \times 10^{-5}$) | `15.40% -> 3.65%` (`-11.74 pp`, $p = 2.79 \times 10^{-5}$) | `5.02% -> 6.56%` (`+1.55 pp`, $p = 0.0481$) |
| **`phylodeconv v0.8.0` NuSVR** | `34.89% -> 69.70%` (`+34.81 pp`, $p = 1.33 \times 10^{-4}$) | `59.83% -> 21.84%` (`-37.99 pp`, $p = 8.62 \times 10^{-5}$) | `17.32% -> 2.44%` (`-14.88 pp`, $p = 2.79 \times 10^{-5}$) | `4.54% -> 7.98%` (`+3.43 pp`, $p = 1.19 \times 10^{-3}$) |

### 5B. Wall-Clock Runtime (`phylodeconv v0.8.0`, 6-Mammal Panel)

| Cohort | Samples ($n$) | DWLS Runtime (s) | NuSVR Runtime (s) | Warnings |
| :--- | :---: | :---: | :---: | :---: |
| `GSE231409_Human_WB` | 197 | 8.46 | 97.59 | 0 |
| `GSE157859_Human_PBMC` (`tissue="pbmc"`) | 38 | 1.85 | 24.83 | 0 |
| `Canine_WB_ZT135292` | 20 | 0.85 | 9.00 | 1 |

---

## 6. Deliverables & Artifacts

- **Comparison Figure:** `phylodeconv/benchmark_results/assets/fig8_v080_vs_published_cibersortx.png` (and vector `.svg`)
- **6-Mammal Primary Tables:**
  - `phylodeconv/benchmark_results/v080_mammals6_vs_cibersortx_concordance.csv`
  - `phylodeconv/benchmark_results/v080_mammals6_vs_cibersortx_cbc_ref.csv`
  - `phylodeconv/benchmark_results/v080_mammals6_vs_cibersortx_biology.csv`
  - `phylodeconv/benchmark_results/v080_mammals6_runtime.csv`
- **All-7-Species Ablation Tables (documenting avian `Thrombocyte` leakage):**
  - `phylodeconv/benchmark_results/v080_vs_cibersortx_published_concordance.csv`
  - `phylodeconv/benchmark_results/v080_vs_cibersortx_published_cbc_ref.csv`
  - `phylodeconv/benchmark_results/v080_vs_cibersortx_published_biology.csv`
  - `phylodeconv/benchmark_results/v080_vs_cibersortx_published_per_sample.csv`

## References
<!-- citation_style: apa -->

Ammons, D. T., Harris, R. A., Hopkins, L. S., Kurihara, J., Weishaar, K., & Dow, S. (2023). [**A single-cell RNA sequencing atlas of circulating leukocytes from healthy and osteosarcoma affected dogs**](https://doi.org/10.3389/fimmu.2023.1162700). 10.3389/fimmu.2023.1162700

Chen, Y., Wang, Y., Chen, Y., Cheng, Y., Wei, Y., Li, Y., Wang, J., Wei, Y., Chan, T., Li, Y., Li, Y., & Li, Y. (2022). [**Deep autoencoder for interpretable tissue-adaptive deconvolution and cell-type-specific gene analysis**](https://doi.org/10.1038/s41467-022-34550-9). *Nature Communications*. 10.1038/s41467-022-34550-9

Hurst, J. H., Mohan, A., Dalapati, T., George, I. A., Aquino, J. N., Lugo, D. J., Pfeiffer, T. S., Rodriguez, J., Rotta, A. T., Turner, N., Burke, T. W., McClain, M. T., Henao, R., DeMarco, C. T., Louzao, R., Denny, T. N., Walsh, K. M., Xu, Z., Mejías, A., ... Kelly, M. S. (2025). [**Age-associated differences in mucosal and systemic host responses to SARS-CoV-2 infection**](https://doi.org/10.1038/s41467-025-57655-3). 10.1038/s41467-025-57655-3

Newman, A. M., Steen, C. B., Liu, C. L., Gentles, A. J., Chaudhuri, A. A., Scherer, F., Khodadoust, M. S., Esfahani, M. S., Luca, B., Steiner, D. F., Diehn, M., & Alizadeh, A. A. (2019). [**Determining cell type abundance and expression from bulk tissues with digital cytometry**](https://doi.org/10.1038/s41587-019-0114-2). 10.1038/s41587-019-0114-2
