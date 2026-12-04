# Figure 5: CardioGuardian score in arterial tissue (public microarray dataset, GEO: GSE100927).
# Atherosclerotic carotid arteries (n=29) are compared with control carotid arteries (n=12).
# The gene weights are the ones used for plasma cfRNA; nothing is refitted.
# Genes of the score that are not on the microarray cannot contribute; the script reports them.
# Run from the repository top folder:  Rscript analysis/12_figure5_carotid_artery_cohort.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(readxl))
suppressMessages(library(pROC))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))

# Seed for the horizontal jitter of the points in the box plots (appearance only).
jitter_seed <- 20250618

# Step 1. The 36 genes and their weights (Supplementary Table 4).
gene_table <- read_training_cohort()$gene_table
gene_table$weight <- as.numeric(gene_table$B1_absB2)

# Step 2. Carotid dataset: expression matrix (one row per Ensembl gene, log2 intensity)
# and sample annotation, for example "H1_87: Femoral artery_3" or "...: Carotid artery_Control 2".
expression <- read.delim(input_files$carotid_expression, check.names = FALSE)
annotation <- as.data.frame(read_excel(input_files$carotid_annotation))

# Step 3. Keep the carotid samples; controls have "Control" in their annotation.
is_carotid <- grepl("Carotid artery", annotation$Annotation)
carotid <- annotation[is_carotid, ]
carotid$atherosclerotic <- !grepl("Control", carotid$Annotation)
cat(sprintf("carotid arteries: %d; atherosclerotic: %d; control: %d\n",
            nrow(carotid), sum(carotid$atherosclerotic), sum(!carotid$atherosclerotic)))

# Step 4. Genes of the score that are present on the microarray.
on_array <- gene_table$EQTLgene %in% expression$Ensembl
cat(sprintf("36-gene score: %d genes on the array; missing: %s\n",
            sum(on_array), paste(gene_table$symbol[!on_array], collapse = ", ")))
is_lasso_gene <- gene_table$symbol %in% lasso_six_genes
cat(sprintf("6-gene score: %d genes on the array; missing: %s\n",
            sum(on_array & is_lasso_gene), paste(gene_table$symbol[!on_array & is_lasso_gene], collapse = ", ")))

# Step 5. Score = sum over the available genes of (expression x weight), per sample.
available_genes <- gene_table[on_array, ]
expression_rows <- match(available_genes$EQTLgene, expression$Ensembl)
score_expression <- as.matrix(expression[expression_rows, carotid$Sample])
carotid$score36 <- colSums(abs(score_expression) * available_genes$weight)
lasso_rows <- available_genes$symbol %in% lasso_six_genes
carotid$score6 <- colSums(abs(score_expression[lasso_rows, ]) * available_genes$weight[lasso_rows])

# Step 6. Group comparison (two-sided Wilcoxon rank-sum test) and AUC (direction fixed, DeLong 95% CI).
score_columns <- c("score36", "score6")
score_labels <- c("36-gene score", "6-gene score")
roc_curves <- list()
wilcoxon_p_values <- c()
for (i in 1:2) {
  score <- carotid[[score_columns[i]]]
  wilcoxon_p <- wilcox.test(score[carotid$atherosclerotic], score[!carotid$atherosclerotic])$p.value
  score_roc <- roc(carotid$atherosclerotic, score, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
  auc_ci <- ci.auc(score_roc, method = "delong")
  cat(sprintf("%-14s Wilcoxon P = %.2g; AUC = %.3f (95%% CI %.3f-%.3f)\n",
              score_labels[i], wilcoxon_p, auc_ci[2], auc_ci[1], auc_ci[3]))
  roc_curves[[score_labels[i]]] <- score_roc
  wilcoxon_p_values[score_labels[i]] <- wilcoxon_p
}

# Step 7. Box plots of both scores (panels B and C).
set.seed(jitter_seed)
group_colours <- c(Atherosclerotic = "#EE8A1F", Control = "#8A12D4")
carotid$group <- factor(ifelse(carotid$atherosclerotic, "Atherosclerotic", "Control"),
                        levels = c("Atherosclerotic", "Control"))
box_plots <- list()
for (i in 1:2) {
  plot_data <- data.frame(group = carotid$group, score = carotid[[score_columns[i]]])
  box_plots[[i]] <- ggplot(plot_data, aes(x = group, y = score, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, colour = "black") +
    geom_jitter(width = 0.12, size = 1.6, shape = 21, fill = "white", colour = "black") +
    scale_fill_manual(values = group_colours) +
    labs(title = sprintf("%s (P = %.2g)", score_labels[i], wilcoxon_p_values[score_labels[i]]),
         x = "Carotid artery", y = "CardioGuardian score") +
    theme_classic(base_size = 12) +
    theme(legend.position = "none")
}

# Step 8. ROC curves of both scores (panel D).
roc_points <- data.frame()
for (label in names(roc_curves)) {
  curve <- roc_curves[[label]]
  curve_label <- sprintf("%s (AUC %.2f)", label, as.numeric(auc(curve)))
  curve_points <- data.frame(false_positive_rate = 1 - curve$specificities,
                             true_positive_rate = curve$sensitivities,
                             score = curve_label)
  curve_points <- curve_points[order(curve_points$false_positive_rate, curve_points$true_positive_rate), ]
  roc_points <- rbind(roc_points, curve_points)
}
roc_plot <- ggplot(roc_points, aes(x = false_positive_rate, y = true_positive_rate, colour = score)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = c("#C0392B", "#1F63B5")) +
  coord_equal() +
  labs(x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical")

# Step 9. Save the three panels side by side.
figure_5 <- box_plots[[1]] + box_plots[[2]] + roc_plot
ggsave(file.path(output_dir, "Figure5_B_to_D.pdf"), figure_5, width = 12, height = 4.6)
cat("saved Figure5_B_to_D.pdf in", output_dir, "\n")
