# Figure 4: polygenic risk score (PRS) in the genotyped subset of the training cohort,
# and its comparison with the CardioGuardian score in the same participants.
# Run from the repository top folder:  Rscript analysis/07_figure4_polygenic_risk_score.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))

# Seed for the horizontal jitter of the points in panel A (appearance only).
jitter_seed <- 20261109

# Step 1. Read the PRS and attach CVD status and the CardioGuardian score.
prs_table <- read.delim(input_files$polygenic_risk_score)
participants <- read_training_cohort()$participants
participant_rows <- match(prs_table$SampleID, participants$ID)
prs_table$has_cvd <- participants$has_cvd[participant_rows]
prs_table$score36 <- participants$score36[participant_rows]
cat(sprintf("genotyped participants: %d; CVD: %d\n", nrow(prs_table), sum(prs_table$has_cvd)))

# Step 2. PRS by CVD status: two-sided Wilcoxon rank-sum test (panel A).
prs_cvd <- prs_table$PRS_Score[prs_table$has_cvd]
prs_no_cvd <- prs_table$PRS_Score[!prs_table$has_cvd]
wilcoxon_p <- wilcox.test(prs_cvd, prs_no_cvd)$p.value
cat(sprintf("PRS Wilcoxon P = %.3f\n", wilcoxon_p))

# Step 3. AUC of the PRS. The direction is fixed in advance (higher PRS = higher risk),
# so the AUC is not flipped to above 0.5 when the PRS does worse than chance. DeLong 95% CI.
prs_roc <- roc(prs_table$has_cvd, prs_table$PRS_Score, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
prs_auc <- as.numeric(auc(prs_roc))
prs_auc_ci <- ci.auc(prs_roc, method = "delong")
cat(sprintf("PRS AUC = %.3f (95%% CI %.3f-%.3f)\n", prs_auc, prs_auc_ci[1], prs_auc_ci[3]))

# Step 4. CardioGuardian score in the same participants, and the paired DeLong comparison.
score_roc <- roc(prs_table$has_cvd, prs_table$score36, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
score_auc_ci <- ci.auc(score_roc, method = "delong")
paired_p <- roc.test(prs_roc, score_roc, paired = TRUE)$p.value
cat(sprintf("CardioGuardian AUC in the same participants = %.3f (95%% CI %.3f-%.3f); paired DeLong P = %.2f\n",
            score_auc_ci[2], score_auc_ci[1], score_auc_ci[3], paired_p))

# Step 5. Panel A: box plot of the PRS by CVD status.
set.seed(jitter_seed)
group_colours <- c(Yes = "#F0A050", No = "#9B6CB8")
prs_table$CVD_label <- factor(ifelse(prs_table$has_cvd, "Yes", "No"), levels = c("Yes", "No"))
bracket_height <- max(prs_table$PRS_Score) + 0.05
panel_a <- ggplot(prs_table, aes(x = CVD_label, y = PRS_Score, fill = CVD_label)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, alpha = 0.85) +
  geom_jitter(aes(colour = CVD_label), width = 0.2, size = 1.8, alpha = 0.8) +
  scale_fill_manual(values = group_colours) +
  scale_colour_manual(values = group_colours) +
  annotate("segment", x = 1, xend = 2, y = bracket_height, yend = bracket_height) +
  annotate("segment", x = 1, xend = 1, y = bracket_height, yend = bracket_height - 0.04) +
  annotate("segment", x = 2, xend = 2, y = bracket_height, yend = bracket_height - 0.04) +
  annotate("text", x = 1.5, y = bracket_height + 0.07, label = sprintf("P = %.2f", wilcoxon_p), size = 4) +
  labs(title = "PRS by CVD status", x = "CVD", y = "Polygenic risk score (PRS)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"))

# Step 6. Panel B: ROC curve of the PRS, labelled with the AUC and its 95% CI.
roc_points <- data.frame(false_positive_rate = 1 - prs_roc$specificities,
                         true_positive_rate = prs_roc$sensitivities)
roc_points <- roc_points[order(roc_points$false_positive_rate, roc_points$true_positive_rate), ]
auc_label <- sprintf("AUC = %.2f\n(95%% CI %.2f–%.2f)", prs_auc, prs_auc_ci[1], prs_auc_ci[3])
panel_b <- ggplot(roc_points, aes(x = false_positive_rate, y = true_positive_rate)) +
  geom_abline(intercept = 0, slope = 1, colour = "grey70") +
  geom_step(colour = "#1F63B5", linewidth = 1.1) +
  annotate("text", x = 0.72, y = 0.22, label = auc_label, size = 4, fontface = "bold") +
  coord_equal() +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "ROC curve for CVD by PRS",
       x = "1 - Specificity (false positive rate)",
       y = "Sensitivity (true positive rate)") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"))

# Step 7. Combine the two panels with capital tags (A, B) and save.
figure_4 <- panel_a + panel_b + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 15))
# cairo_pdf keeps the en dash in the AUC label.
ggsave(file.path(output_dir, "Figure4.pdf"), figure_4, width = 8.82, height = 4.38, device = cairo_pdf)
ggsave(file.path(output_dir, "Figure4.png"), figure_4, width = 8.82, height = 4.38, dpi = 300)
cat("saved Figure4.pdf and Figure4.png in", output_dir, "\n")
