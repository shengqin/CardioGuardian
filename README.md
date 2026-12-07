# CardioGuardian

Analysis code for the CardioGuardian study: a gene expression score, informed by genetic risk loci, that is measured in plasma cell-free RNA (cfRNA) and in arterial tissue to discriminate prevalent cardiovascular disease (CVD).

The full citation and DOI will be added on publication.

## The score

For one sample, the CardioGuardian score is

    score = sum over the 36 genes of ( TPM x weight ),   weight = beta1 / |beta2|

- `beta1` is the GWAS effect of the CVD risk variant linked to the gene.
- `beta2` is the slope of that variant's eQTL for the gene in GTEx coronary artery.
- The 36 genes and their weights are in Supplementary Table 4 of the paper (column `B1_absB2`).
- The 6-gene score is the same sum over the six LASSO-selected genes (BCAP29, SMUG1, TOMM40, TEF, TP53I13, ADI1).

The weights were fixed before the validation cohort was scored. Nothing is refitted or renormalized there.

## What is in this repository

| Script | What it does | Paper item |
|---|---|---|
| `R/config.R` | Input file locations and output folder | |
| `R/cohorts.R` | Builds the training and validation cohorts and computes the scores | |
| `R/figures.R` | Box plot function shared by Figure 3A, 3B, 3E and 3F | |
| `data_preparation/GSE100927_expression_matrix.R` | Downloads the carotid microarray data from GEO and builds the gene-level matrix used by script 12 | Figure 5 input |
| `analysis/01_figure2A_tissue_specific_genes.R` | Per-tissue test of tissue-specific genes that are higher in cfRNA than in PBMC | Figure 2A |
| `analysis/02_figure2B_cfRNA_vs_GTEx_eQTL.R` | cfRNA eQTL slopes against GTEx coronary-artery eQTL slopes | Figure 2B |
| `analysis/03_training_cohort_score.R` | Score by CVD status, box plots, ROC curves, AUC, per-gene tests (training cohort) | Figure 3A to 3C |
| `analysis/04_table1_cohort_characteristics.R` | Cohort characteristics | Table 1 |
| `analysis/05_table2_adjusted_models.R` | Logistic models adjusted for age, sex, race and statin use | Table 2 |
| `analysis/06_prevent_comparison.R` | PREVENT alone against PREVENT + score: AUC, likelihood-ratio test, NRI, IDI; ROC curves of Figure 3D; box plots in participants with PREVENT risk below 7.5% | Figure 3D to 3F |
| `analysis/07_figure4_polygenic_risk_score.R` | Polygenic risk score and its comparison with the CardioGuardian score | Figure 4 |
| `analysis/08_figure6_validation_cohort.R` | Score by CAD status and AUC in the independent validation cohort | Figure 6 |
| `analysis/09_validation_age_adjustment.R` | Age-adjusted analyses in the validation cohort (Firth regression) | Discussion |
| `analysis/10_score_thresholds.R` | Sensitivity and specificity at two training-cohort thresholds | Results |
| `analysis/11_lasso_six_gene_selection.R` | LASSO-penalized logistic regression that selects the six genes | Figure 3B, Methods |
| `analysis/12_figure5_carotid_artery_cohort.R` | Score in atherosclerotic and control carotid arteries (GEO: GSE100927) | Figure 5 |
| `analysis/13_figure3G_heatmap.R` | Heat map of the six LASSO genes with clinical factors and the 6-gene score | Figure 3G |
| `graphical_abstract/graphical_abstract.R` | Draws the graphical abstract (schematic, reads no data) | Graphical abstract |

## How to run

1. Install R (the results were checked with R 4.6.0) and the packages:

   ```r
   install.packages(c("readxl", "pROC", "logistf", "glmnet", "ggplot2", "ggsignif", "patchwork", "circlize"))
   install.packages("BiocManager")
   BiocManager::install(c("ComplexHeatmap", "GEOquery", "Biobase", "biomaRt"))
   ```

   GEOquery and biomaRt are needed only for `data_preparation/GSE100927_expression_matrix.R`.

2. Point the scripts to the data folder (see "Data" below), then run them from the top folder of the repository:

   ```bash
   export CARDIOGUARDIAN_DATA=/path/to/data
   Rscript analysis/03_training_cohort_score.R
   ```

3. Figures and result tables are written to `results/` (set `CARDIOGUARDIAN_OUTPUT` to use another folder). Statistics are printed to the console.

The analysis scripts do not depend on one another, so they can be run in any order. The data preparation script needs an internet connection; its output is the carotid input file of script 12.

## Expected output

| Script | Key numbers printed |
|---|---|
| 01 | Pooled proportion 8.6%; artery 3 of 8 genes, P=0.004 (exact binomial P=0.026) |
| 02 | 125 SNP-eQTL pairs; 63 eQTL genes tested, 38 in the same direction; 57 plotted, Pearson R=0.29, P=0.029 |
| 03 | n=125 (34 with CVD); 36-gene score P=0.049, AUC 0.615; 6-gene score P=0.014, AUC 0.643 |
| 05 | Odds ratio per SD 1.55 unadjusted; 2.15 (95% CI 1.22-3.78) adjusted for age, sex, race and statin use |
| 06 | n=68; AUC 0.645 for PREVENT, 0.760 with the 36-gene score (DeLong P=0.08) and 0.762 with the 6-gene score; likelihood-ratio P=0.001; NRI 0.65; IDI 0.14; PREVENT risk below 7.5%: n=48 (17 with CVD), 36-gene score P=0.0034, AUC 0.75; 6-gene score P=0.0066 |
| 07 | n=49 (10 with CVD); PRS AUC 0.47 (95% CI 0.28-0.66); paired DeLong P=0.19 |
| 08 | n=29 (15 with CAD); P=0.023; AUC 0.75 (95% CI 0.56-0.93) |
| 09 | Age alone AUC 0.98; Firth odds ratio per SD 2.92 unadjusted (P=0.016), 4.50 adjusted for age (P=0.20) |
| 10 | Thresholds 133.5 and 107.4; training 44% / 81% and 62% / 60%; validation 40% / 93% and 60% / 71% (sensitivity / specificity) |
| 11 | 52 candidate features (36 coronary artery, 16 aorta); 6 genes selected: BCAP29, SMUG1, TOMM40, TEF, TP53I13, ADI1 |
| 12 | n=41 (29 atherosclerotic, 12 control); 29 of the 36 genes and 5 of the 6 genes are on the array; AUC 0.88 and 0.80 |
| 13 | Wilcoxon P of the six genes, from 0.0064 (TP53I13, ENSG00000167543) to 0.33 |
| `data_preparation` | 47,264 probes, 104 samples; 19,714 Ensembl genes (Ensembl release 114). Matches the matrix used in the paper: all 19,711 shared genes have identical values, including the 29 score genes on the array |

## Data

No data are stored in this repository.

`R/config.R` lists every input file, relative to the folder given in `CARDIOGUARDIAN_DATA`:

- **Supplementary Tables of the paper** (`SupplementaryTables.xlsx`): sheet ST3 holds the clinical variables of the training cohort; sheet ST4 holds the 36 genes, their weights and the training-cohort TPM.
- **Participant-level files** (sample metadata, validation-cohort expression, polygenic risk scores, genotype dosages, genome-wide cfRNA TPM): available as described in the Data and code availability statement of the paper.
- **Candidate gene tables** for coronary artery and aorta (GWAS effect and eQTL slope of each variant-gene link), produced by the RTC pipeline.
- **Carotid artery microarray dataset** (GEO: GSE100927): public. `data_preparation/GSE100927_expression_matrix.R` downloads it and processes it to one row per Ensembl gene; the sample annotation (`GSE100927_annotations.xlsx`) lists each sample's artery and condition.
- **GTEx v7 eQTLs**, coronary artery (`Artery_Coronary.v7.signif_variant_gene_pairs.txt`): public, from the GTEx Portal.

To use a different folder layout, edit the paths in `R/config.R`.

## Not included here

- **Selection of the 36 genes.** The regulatory trait concordance (RTC) pipeline that links GWAS variants to eQTL genes is at <https://github.com/msbinkley/RTC>.
- **Read alignment, quantification and genotype calling** from raw sequencing data.
