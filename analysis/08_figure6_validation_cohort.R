# Figure 6: CardioGuardian score in the independent circulating validation cohort
# (plasma cfRNA, 29 patients). The gene weights are the ones fixed in the training cohort;
# nothing is refitted or renormalized.
# Run from the repository top folder:  Rscript analysis/08_figure6_validation_cohort.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))
suppressMessages(library(ggplot2))

# Seed for the horizontal jitter of the points in panel A (appearance only).
jitter_seed <- 20261006

# Step 1. Build the validation cohort (score = sum of TPM x weight; see R/cohorts.R).
validation <- read_validation_cohort()
has_cad <- validation$has_cad
cat(sprintf("patients: %d; CAD: %d; no CAD: %d\n", nrow(validation), sum(has_cad), sum(!has_cad)))

# Step 2. Group comparison and AUC for the 36-gene and the 6-gene score.
# Two-sided Wilcoxon rank-sum test; ROC direction fixed in advance; DeLong 95% CI.
score_columns <- c("score36", "score6")
score_labels <- c("36-gene score", "6-gene score")
for (i in 1:length(score_columns)) {
  score <- validation[[score_columns[i]]]
  wilcoxon_p <- wilcox.test(score[has_cad], score[!has_cad])$p.value
  score_roc <- roc(has_cad, score, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
  auc_ci <- ci.auc(score_roc, method = "delong")
  cat(sprintf("%-14s median CAD %.1f vs no CAD %.1f; Wilcoxon P = %.4f; AUC = %.3f (95%% CI %.3f-%.3f)\n",
              score_labels[i], median(score[has_cad]), median(score[!has_cad]),
              wilcoxon_p, auc_ci[2], auc_ci[1], auc_ci[3]))
}

# Step 3. Values shown in the figure (36-gene score).
score36_p <- wilcox.test(validation$score36[has_cad], validation$score36[!has_cad])$p.value
score36_roc <- roc(has_cad, validation$score36, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
score36_ci <- ci.auc(score36_roc, method = "delong")

# Step 4. Panel A: box plot of the score by CAD status.
set.seed(jitter_seed)
group_colours <- c(Yes = "#EE8A1F", No = "#8A12D4")
validation$CAD_label <- factor(ifelse(has_cad, "Yes", "No"), levels = c("Yes", "No"))
panel_a <- ggplot(validation, aes(x = CAD_label, y = score36, fill = CAD_label)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "black") +
  geom_jitter(width = 0.12, size = 1.8, shape = 21, fill = "white", colour = "black") +
  scale_fill_manual(values = group_colours) +
  annotate("segment", x = 1, xend = 2, y = 305, yend = 305) +
  annotate("text", x = 1.5, y = 318, label = sprintf("P = %.3f", score36_p), size = 4.2) +
  labs(title = "A", x = "CAD", y = "CardioGuardian score (36 genes)") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Step 5. Panel B: ROC curve with the AUC and its 95% CI.
roc_points <- data.frame(false_positive_rate = 1 - score36_roc$specificities,
                         true_positive_rate = score36_roc$sensitivities)
auc_label <- sprintf("AUC = %.2f\n(95%% CI %.2f-%.2f)", score36_ci[2], score36_ci[1], score36_ci[3])
panel_b <- ggplot(roc_points, aes(x = false_positive_rate, y = true_positive_rate)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_path(linewidth = 1.1, colour = "#C0392B") +
  annotate("text", x = 0.62, y = 0.12, label = auc_label, size = 4.2, hjust = 0) +
  coord_equal() +
  labs(title = "B", x = "1 - Specificity", y = "Sensitivity") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

# Step 6. Save the two panels side by side, as PDF and PNG.
for (file_type in c("pdf", "png")) {
  if (file_type == "pdf") {
    pdf(file.path(output_dir, "Figure6.pdf"), width = 9.6, height = 4.6)
  } else {
    png(file.path(output_dir, "Figure6.png"), width = 2400, height = 1150, res = 250)
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
  print(panel_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(panel_b, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  dev.off()
}
cat("saved Figure6.pdf and Figure6.png in", output_dir, "\n")
