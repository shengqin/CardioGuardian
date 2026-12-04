# Shared settings for every analysis script: where the input data are and where output goes.
# No data are stored in this repository. Each script calls source("R/config.R") first,
# so run the scripts from the top folder of the repository.

# Step 1. Folder that holds the study data.
# Set it once per session, for example:  export CARDIOGUARDIAN_DATA=/path/to/CardioGuardian
data_dir <- Sys.getenv("CARDIOGUARDIAN_DATA")
if (data_dir == "") {
  stop("Set the environment variable CARDIOGUARDIAN_DATA to the folder that holds the study data.")
}

# Step 2. Folder for figures and result tables (not tracked by git).
# Default is "results" inside the repository; change it with CARDIOGUARDIAN_OUTPUT.
output_dir <- Sys.getenv("CARDIOGUARDIAN_OUTPUT", unset = "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Step 3. Input files, written relative to data_dir.
# The first one is the Supplementary Tables file published with the paper.
# The others hold participant-level data and are available as described in the paper.
input_files <- list(
  # Supplementary Tables: sheet ST3 = clinical variables of the training cohort,
  # sheet ST4 = the 36 CardioGuardian genes, their weights and the training-cohort TPM.
  supplementary_tables = file.path(data_dir, "Manuscript/SupplementaryTables.xlsx"),
  # One row per plasma sample: SampleID, Age, CAD (CVD status), Race, diagnosis.
  sample_metadata = file.path(data_dir, "Data/2025/2025-03-14_cfRNA_metadata.txt"),
  # Validation cohort: the 36 genes with weights and TPM for the validation samples.
  validation_expression = file.path(data_dir, "Data/ValidationCohort_merged_with_B1data.txt"),
  # Validation cohort: curated sex of each patient (used only for Table 1).
  validation_clinical = file.path(data_dir, "Analysis/2026-10-06_ValidationCohort_CGscores.csv"),
  # Polygenic risk score of the genotyped training participants.
  polygenic_risk_score = file.path(data_dir, "Data/2025/2025-05-07_PRS.txt"),
  # Number of tissue-specific genes per tissue that are up in cfRNA, up in PBMC, or neither.
  tissue_specific_gene_counts = file.path(data_dir, "Data/2022/09-2022_SpecificGenePercent.xlsx"),
  # Genotype dosage (0, 1, 2) of the targeted SNPs in the genotyped participants.
  snp_dosage = file.path(data_dir, "Data/2025/2025-04-21_duelindex_summary_SNP_dosage_split_R.tsv"),
  # GTEx v7 significant eQTLs, coronary artery (public, from the GTEx portal).
  gtex_coronary_eqtl = file.path(data_dir, "Data/database/GTEx_Analysis_v7_eQTL/Artery_Coronary.v7.signif_variant_gene_pairs.txt"),
  # cfRNA expression (TPM) of all genes, Ensembl gene IDs in rows, samples in columns.
  cfrna_tpm_all_genes = file.path(data_dir, "Data/2024/2024-09-30_cfRNA_ENSG_TPM.txt"),
  # cfRNA expression (TPM) of all genes in the complete training cohort (used for the LASSO selection).
  training_tpm_all_genes = file.path(data_dir, "Data/2025/2025-12-04_code_deposit_inputs/training_cohort_cfRNA_TPM_all_genes.txt"),
  # Candidate genes with their GWAS and eQTL effects: coronary artery (CAD risk SNPs) and aorta (CVD risk SNPs).
  artery_candidate_genes = file.path(data_dir, "Data/2025/2025-12-04_code_deposit_inputs/2025-04-28_artery_RTC_GWAS_CADgwasSNPs.txt"),
  aorta_candidate_genes = file.path(data_dir, "Data/2025/2025-12-04_code_deposit_inputs/2025-04-28_aorta_RTC_GWAS_CVDgwasSNPs.txt"),
  # Carotid artery microarray dataset (GEO: GSE100927), processed to one row per Ensembl gene,
  # and its sample annotation (public data).
  carotid_expression = file.path(data_dir, "Data/2025/2025-12-04_code_deposit_inputs/GSE100927cohort_expressionmatrix_collapsed_finalensembl.txt"),
  carotid_annotation = file.path(data_dir, "Data/2025/2025-12-04_code_deposit_inputs/GSE100927_annotations.xlsx")
)

# Step 4. The six genes of the LASSO-selected model (named in the paper).
lasso_six_genes <- c("BCAP29", "SMUG1", "TOMM40", "TEF", "TP53I13", "ADI1")
