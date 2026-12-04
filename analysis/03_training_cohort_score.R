# Training cohort (plasma cfRNA): CardioGuardian score in participants with and without CVD.
# Reports the group comparison and the AUC for the 36-gene score and the 6-gene score,
# and a per-gene comparison of expression between the two groups.
# Run from the repository top folder:  Rscript analysis/03_training_cohort_score.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))

# Step 1. Build the training cohort (score = sum of TPM x weight; see R/cohorts.R).
training <- read_training_cohort()
participants <- training$participants
has_cvd <- participants$has_cvd
cat(sprintf("participants: %d; CVD: %d; no CVD: %d\n", nrow(participants), sum(has_cvd), sum(!has_cvd)))

# Step 2. Compare each score between groups and compute its AUC.
# Two-sided Wilcoxon rank-sum test. The ROC direction is fixed in advance
# (higher score = CVD), so an AUC below 0.5 is not flipped. DeLong 95% CI.
score_columns <- c("score36", "score6")
score_labels <- c("36-gene score", "6-gene score")
for (i in 1:length(score_columns)) {
  score <- participants[[score_columns[i]]]
  wilcoxon_p <- wilcox.test(score[has_cvd], score[!has_cvd])$p.value
  score_roc <- roc(has_cvd, score, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
  auc_ci <- ci.auc(score_roc, method = "delong")
  cat(sprintf("%-14s median CVD %.1f vs no CVD %.1f; Wilcoxon P = %.4f; AUC = %.3f (95%% CI %.3f-%.3f)\n",
              score_labels[i], median(score[has_cvd]), median(score[!has_cvd]),
              wilcoxon_p, auc_ci[2], auc_ci[1], auc_ci[3]))
}

# Step 3. Per-gene Wilcoxon test of TPM between groups (normal approximation, because of ties),
# with Benjamini-Hochberg correction over the 36 genes.
expression <- training$expression
gene_names <- rownames(expression)
gene_p <- rep(NA, length(gene_names))
for (i in 1:length(gene_names)) {
  gene_tpm <- expression[i, ]
  gene_p[i] <- wilcox.test(gene_tpm[has_cvd], gene_tpm[!has_cvd], exact = FALSE)$p.value
}
gene_fdr <- p.adjust(gene_p, method = "BH")
per_gene <- data.frame(gene = gene_names, p_value = gene_p, fdr = gene_fdr)
per_gene <- per_gene[order(per_gene$p_value), ]
cat("\n10 genes with the smallest P value:\n")
print(format(per_gene[1:10, ], digits = 2), row.names = FALSE)
cat(sprintf("genes with P < 0.05: %d; FDR < 0.05: %d; FDR < 0.10: %d\n",
            sum(gene_p < 0.05), sum(gene_fdr < 0.05), sum(gene_fdr < 0.10)))

# Step 4. Save the per-gene table (no participant-level data).
output_path <- file.path(output_dir, "training_per_gene_wilcoxon.csv")
write.csv(per_gene, output_path, row.names = FALSE)
cat("saved", output_path, "\n")
