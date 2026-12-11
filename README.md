# Subtype-specific co-expression of glycolytic genes (PKM, LDHA, LDHB) in breast cancer

Analysis code for the institutional qRT-PCR cohort and the independent METABRIC
validation. Provided for reproducibility (reviewer request / Data Availability).

## Contents

| File | Purpose |
|------|---------|
| `full_analysis_deltaCt.R` | Institutional cohort: reads the raw qRT-PCR workbook and produces all figures and FDR-corrected tables (expression by subtype, tumour-vs-normal, gene-gene correlations, Ki-67, leave-one-out, power). |
| `METABRIC_validation.R` | Independent validation in METABRIC: subtype-specific correlations, partial correlation controlling for tumour cellularity, and overall-survival analysis. |
| `clinical_data.csv` | De-identified clinical/subtype table for the institutional cohort (used by the institutional script). |

## Data sources

- **Institutional cohort**: raw relative-expression workbook `BREAST_qRT-PCR_Results.xlsx`
  (dCt = Ct(gene) − Ct(RPLP0); technical duplicates). Processed data are provided as
  a supplementary file.
- **METABRIC**: publicly available from cBioPortal, study identifier **`brca_metabric`**
  (https://www.cbioportal.org/). Download `data_mrna_illumina_microarray.txt`,
  `data_clinical_patient.txt`, `data_clinical_sample.txt`.

## How to run

```r
# institutional cohort
Rscript full_analysis_deltaCt.R        # edit the CONFIG block at the top for file paths

# METABRIC validation (place the three cBioPortal files alongside the script)
Rscript METABRIC_validation.R
```

Outputs: an `.xlsx` workbook (one sheet per analysis, all with raw p AND BH-adjusted q),
a `figures/` (or `metabric_figures/`) folder with PNG + PDF figures, and a
`sessionInfo.txt` recording package versions. Random seed is fixed (`set.seed(1)`).

## Required R packages

`readxl`, `dplyr`, `tidyr`, `ggplot2`, `boot`, `stringr`, `openxlsx`, `ggpubr`,
`reshape2`, `RColorBrewer` (institutional); `data.table`, `survival` (METABRIC).

## Notes relevant to the analysis

- **Gene naming** — the qRT-PCR target / microarray probe measures the **PKM** gene;
  results are reported as "PKM", not the PKM2 splice isoform, unless isoform-specific
  (exon-10) primers are documented.
- **Subtyping** — institutional subtypes are an **IHC-based surrogate** from ER/PR/HER2
  (the ER-/PR-/HER2- group is labelled Triple-negative / TNBC, not Basal-like), *not* a 50-gene PAM50 assay. In METABRIC the PAM50 arm (from `CLAUDIN_SUBTYPE`) keeps the molecular label
  "Basal-like", while the parallel IHC-surrogate arm labels the ER-/PR-/HER2- group
  "Triple-negative". The intrinsic PAM50 groups (Normal-like, claudin-low and NC excluded);
  the script prints the category counts and final n per subtype at run time.
- **Statistics** — Kruskal-Wallis is the primary cross-subtype test; correlations are
  Spearman's rho with bootstrap 95% CIs and leave-one-out sensitivity; every family of
  tests is corrected with the Benjamini-Hochberg FDR (q-values reported alongside raw p).
- **Quality control** — wells with failed amplification or physically impossible values
  are excluded; the institutional script prints a full QC log so every per-gene /
  per-subtype n is traceable.
