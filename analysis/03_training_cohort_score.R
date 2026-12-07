# Training cohort (plasma cfRNA): CardioGuardian score in participants with and without CVD.
# Reports the group comparison and the AUC for the 36-gene score and the 6-gene score,
# draws the box plots of Figure 3A and 3B and the ROC curves of Figure 3C,
# and compares the expression of each gene between groups.
# Run from the repository top folder:  Rscript analysis/03_training_cohort_score.R

source("R/config.R")
source("R/cohorts.R")
source("R/figures.R")
suppressMessages(library(pROC))

# Seed for the sideways spread of the points in the box plots (appearance only).
jitter_seed <- 1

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

# Step 5. Box plots of the two scores by CVD status (Figure 3A: 36 genes; Figure 3B: 6 genes).
# The plotting function is in R/figures.R; the bracket shows the two-sided Wilcoxon P value.
set.seed(jitter_seed)
figure_files <- c("Figure3A_score36_boxplot.pdf", "Figure3B_score6_boxplot.pdf")
figure_titles <- c("CardioGuardian before Lasso Regression", "CardioGuardian after Lasso Regression")
for (i in 1:length(score_columns)) {
  box_plot <- draw_score_boxplot(participants[[score_columns[i]]], has_cvd, figure_titles[i])
  # cairo_pdf, because the plain pdf device has no Arial font.
  ggsave(file.path(output_dir, figure_files[i]), box_plot, width = 5, height = 4.5, device = cairo_pdf)
}
cat("saved", figure_files[1], "and", figure_files[2], "in", output_dir, "\n")

# Step 6. Figure 3C: ROC curves of the 36-gene score and the 6-gene score.
# Same ROC direction as in Step 2 (higher score = CVD).
roc_36 <- roc(has_cvd, participants$score36, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
roc_6 <- roc(has_cvd, participants$score6, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
curve_colours <- c("#1c61b6", "#d53e4f")   # blue = all 36 genes, red = 6 LASSO genes (as in the paper)
curve_labels <- c(sprintf("All genes (AUC = %.3f)", auc(roc_36)),
                  sprintf("Lasso genes (AUC = %.3f)", auc(roc_6)))
pdf(file.path(output_dir, "Figure3C_ROC_all_vs_lasso_genes.pdf"), width = 5, height = 4.5)
plot(roc_36, main = "ROC Curve for CardioGuardian Score", col = curve_colours[1], lwd = 2,
     xlab = "False Positive Rate (1 - Specificity)", ylab = "True Positive Rate (Sensitivity)")
lines(roc_6, col = curve_colours[2], lwd = 2)
legend("bottomright", legend = curve_labels, col = curve_colours, lwd = 2, bty = "n")
grid()
dev.off()
cat("saved Figure3C_ROC_all_vs_lasso_genes.pdf in", output_dir, "\n")
