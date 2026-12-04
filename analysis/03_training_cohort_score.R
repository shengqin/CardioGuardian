# Training cohort (plasma cfRNA): CardioGuardian score in participants with and without CVD.
# Reports the group comparison and the AUC for the 36-gene score and the 6-gene score,
# draws the box plots of Figure 3A and 3B, and compares the expression of each gene between groups.
# Run from the repository top folder:  Rscript analysis/03_training_cohort_score.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))
suppressMessages(library(ggplot2))
suppressMessages(library(ggsignif))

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
# The bracket shows the P value of the two-sided Wilcoxon rank-sum test.
group_colours <- c(No = "#8a0fd5", Yes = "#eb871c")
participants$CVD_label <- factor(ifelse(has_cvd, "Yes", "No"), levels = c("Yes", "No"))
figure_files <- c("Figure3A_score36_boxplot.pdf", "Figure3B_score6_boxplot.pdf")
for (i in 1:length(score_columns)) {
  plot_data <- data.frame(CVD = participants$CVD_label, score = participants[[score_columns[i]]])
  box_plot <- ggplot(plot_data, aes(x = CVD, y = score, fill = CVD)) +
    geom_boxplot(colour = "black") +
    geom_signif(comparisons = list(c("Yes", "No")), test = "wilcox.test",
                test.args = list(alternative = "two.sided", paired = FALSE)) +
    scale_fill_manual(values = group_colours) +
    labs(title = paste("CardioGuardian", score_labels[i]), x = "CVD", y = "CardioGuardian score") +
    guides(fill = guide_legend(title = "CVD")) +
    theme_classic() +
    theme(text = element_text(size = 12))
  ggsave(file.path(output_dir, figure_files[i]), box_plot, width = 5, height = 4.5)
}
cat("saved", figure_files[1], "and", figure_files[2], "in", output_dir, "\n")
