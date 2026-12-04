# Selection of the 6-gene subset by LASSO-penalized logistic regression (training cohort).
# Candidate features are the eQTL genes linked to risk variants in coronary artery (the 36 genes
# of the CardioGuardian score) together with those linked in aorta. The outcome is CVD status.
# The penalty (lambda) is chosen by 10-fold cross-validation; genes with a non-zero coefficient
# at lambda.min are selected. All six selected genes are coronary-artery genes.
# Run from the repository top folder:  Rscript analysis/11_lasso_six_gene_selection.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(glmnet))

# Seed for the random assignment of participants to the 10 cross-validation folds.
cross_validation_seed <- 0

# Step 1. Training participants and their CVD status.
participants <- read_training_cohort()$participants

# Step 2. Genome-wide cfRNA TPM (genes in rows). Keep the training participants,
# in the column order of the TPM file (the fold assignment depends on this order).
all_gene_tpm <- read.table(input_files$training_tpm_all_genes, sep = "\t", header = TRUE, row.names = 1)
all_gene_tpm <- all_gene_tpm[, colnames(all_gene_tpm) %in% participants$ID]
has_cvd <- participants$has_cvd[match(colnames(all_gene_tpm), participants$ID)]
cat(sprintf("participants: %d; CVD: %d\n", ncol(all_gene_tpm), sum(has_cvd)))

# Step 3. Candidate genes from coronary artery and from aorta. Each row is one
# GWAS variant - eQTL variant - gene link. Only the columns needed here are kept.
artery_candidates <- read.table(input_files$artery_candidate_genes, sep = "\t", header = TRUE)
aorta_candidates <- read.table(input_files$aorta_candidate_genes, sep = "\t", header = TRUE)
needed_columns <- c("EQTLgene", "Eqtlused", "GWAS", "slope")
artery_candidates <- artery_candidates[, needed_columns]
aorta_candidates <- aorta_candidates[, needed_columns]
artery_candidates$tissue <- "CoronaryArtery"
aorta_candidates$tissue <- "Aorta"
# Aorta gene IDs carry a version number ("ENSG00000272750.1"); drop it.
aorta_candidates$EQTLgene <- sub("\\..*$", "", aorta_candidates$EQTLgene)
candidates <- rbind(artery_candidates, aorta_candidates)

# Step 4. When the same eQTL variant - gene - GWAS variant link appears more than once,
# keep the row with the largest absolute eQTL slope.
candidates$link <- paste0(candidates$Eqtlused, "_genereg_", candidates$EQTLgene, "_andgwas_", candidates$GWAS)
kept_rows <- c()
for (link in sort(unique(candidates$link), method = "radix")) {
  link_rows <- which(candidates$link == link)
  largest_slope <- max(abs(candidates$slope[link_rows]))
  kept_rows <- c(kept_rows, link_rows[abs(candidates$slope[link_rows]) == largest_slope])
}
candidates <- candidates[kept_rows, ]

# Step 5. One feature per candidate row: the TPM of its gene. Genes that were not measured
# in cfRNA drop out here. The feature name records gene, tissue and eQTL variant.
candidates$feature <- paste0(candidates$EQTLgene, "_", candidates$tissue, "_", candidates$Eqtlused)
candidates <- candidates[candidates$EQTLgene %in% rownames(all_gene_tpm), ]
candidates <- candidates[order(candidates$EQTLgene), ]
feature_matrix <- t(as.matrix(all_gene_tpm[candidates$EQTLgene, ]))
colnames(feature_matrix) <- candidates$feature
cat(sprintf("candidate features: %d (coronary artery %d, aorta %d)\n", ncol(feature_matrix),
            sum(candidates$tissue == "CoronaryArtery"), sum(candidates$tissue == "Aorta")))

# Step 6. LASSO (alpha = 1) logistic regression with 10-fold cross-validation (glmnet default).
outcome <- as.numeric(has_cvd)
set.seed(cross_validation_seed)
cross_validation <- cv.glmnet(feature_matrix, outcome, alpha = 1, family = "binomial")
lambda_min <- cross_validation$lambda.min
cat(sprintf("lambda.min = %.4f\n", lambda_min))

# Step 7. Refit at lambda.min and keep the features with a non-zero coefficient.
final_fit <- glmnet(feature_matrix, outcome, alpha = 1, lambda = lambda_min, family = "binomial")
coefficients <- as.matrix(coef(final_fit))
selected_features <- rownames(coefficients)[coefficients[, 1] != 0]
selected_features <- setdiff(selected_features, "(Intercept)")

# Step 8. Report the selected genes with their symbols (from the 36-gene table of the paper).
gene_table <- read_training_cohort()$gene_table
selected <- candidates[candidates$feature %in% selected_features, c("feature", "EQTLgene", "tissue")]
selected$symbol <- gene_table$symbol[match(selected$EQTLgene, gene_table$EQTLgene)]
selected$coefficient <- coefficients[selected$feature, 1]
cat("selected genes:", nrow(selected), "\n")
print(selected, row.names = FALSE)
cat("same six genes as in the paper:", setequal(selected$symbol, lasso_six_genes), "\n")

# Step 9. Save the selected genes.
output_path <- file.path(output_dir, "lasso_selected_genes.csv")
write.csv(selected, output_path, row.names = FALSE)
cat("saved", output_path, "\n")
