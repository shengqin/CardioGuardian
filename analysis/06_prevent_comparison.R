# CardioGuardian score and the PREVENT clinical risk score (training cohort, Figure 3D).
# In participants with a PREVENT 10-year ASCVD risk, compares a logistic model with PREVENT
# alone against PREVENT + CardioGuardian score: AUC (DeLong), likelihood-ratio test,
# net reclassification improvement (NRI) and integrated discrimination improvement (IDI).
# All estimates are in-sample. The last two steps draw the ROC curves of Figure 3D and
# the box plots of Figure 3E and 3F.
# Run from the repository top folder:  Rscript analysis/06_prevent_comparison.R

source("R/config.R")
source("R/cohorts.R")
source("R/figures.R")
suppressMessages(library(pROC))

# Seed and number of resamples for the bootstrap confidence intervals of NRI and IDI.
bootstrap_seed <- 42
n_bootstrap <- 2000
# Seed for the sideways spread of the points in the box plots (appearance only).
jitter_seed <- 1
# PREVENT 10-year risk below 7.5% = low or borderline risk category.
low_borderline_limit <- 0.075

# Step 1. Training cohort; keep participants who have a PREVENT score.
participants <- read_training_cohort()$participants
prevent_data <- data.frame(
  has_cvd = participants$has_cvd,
  score36 = participants$score36,
  score6 = participants$score6,
  score_sd = as.numeric(scale(participants$score36)),   # standardized over the full cohort (n=125)
  prevent = suppressWarnings(as.numeric(participants[["PREVENT score: 10-year ASCVD risk"]]))
)
has_prevent <- !is.na(prevent_data$prevent)
cat(sprintf("with PREVENT: %d (CVD %d); without: %d (CVD %d)\n",
            sum(has_prevent), sum(prevent_data$has_cvd[has_prevent]),
            sum(!has_prevent), sum(prevent_data$has_cvd[!has_prevent])))
prevent_data <- prevent_data[has_prevent, ]

# Step 2. Two nested logistic models and their in-sample AUC.
prevent_fit <- glm(has_cvd ~ prevent, family = binomial, data = prevent_data)
combined_fit <- glm(has_cvd ~ prevent + score_sd, family = binomial, data = prevent_data)
prevent_roc <- roc(prevent_data$has_cvd, fitted(prevent_fit), quiet = TRUE)
combined_roc <- roc(prevent_data$has_cvd, fitted(combined_fit), quiet = TRUE)
prevent_ci <- ci.auc(prevent_roc)
combined_ci <- ci.auc(combined_roc)
delong_p <- roc.test(prevent_roc, combined_roc)$p.value
cat(sprintf("AUC PREVENT = %.3f (95%% CI %.3f-%.3f)\n", prevent_ci[2], prevent_ci[1], prevent_ci[3]))
cat(sprintf("AUC PREVENT + score = %.3f (95%% CI %.3f-%.3f); DeLong P = %.3f\n",
            combined_ci[2], combined_ci[1], combined_ci[3], delong_p))

# Step 3. Likelihood-ratio test of adding the score to PREVENT.
likelihood_ratio_p <- anova(prevent_fit, combined_fit, test = "LRT")[2, "Pr(>Chi)"]
cat(sprintf("likelihood-ratio test P = %.3g\n", likelihood_ratio_p))

# Step 4. Category-free NRI and IDI (used for the estimate and for every bootstrap resample).
#   NRI = (share of cases whose predicted risk goes up - share that goes down)
#       + (share of non-cases whose risk goes down - share that goes up)
#   IDI = (mean risk change in cases) - (mean risk change in non-cases)
nri_and_idi <- function(risk_old, risk_new, is_case) {
  moved_up <- risk_new > risk_old
  moved_down <- risk_new < risk_old
  nri_cases <- mean(moved_up[is_case]) - mean(moved_down[is_case])
  nri_non_cases <- mean(moved_down[!is_case]) - mean(moved_up[!is_case])
  idi <- (mean(risk_new[is_case]) - mean(risk_old[is_case])) -
    (mean(risk_new[!is_case]) - mean(risk_old[!is_case]))
  c(NRI = nri_cases + nri_non_cases, NRI_cases = nri_cases, NRI_non_cases = nri_non_cases, IDI = idi)
}
estimate <- nri_and_idi(fitted(prevent_fit), fitted(combined_fit), prevent_data$has_cvd)
print(round(estimate, 3))

# Step 5. Bootstrap 95% CI: resample participants, refit both models, recompute NRI and IDI.
set.seed(bootstrap_seed)
bootstrap_values <- matrix(NA, nrow = n_bootstrap, ncol = 4, dimnames = list(NULL, names(estimate)))
for (b in 1:n_bootstrap) {
  resampled_rows <- sample(nrow(prevent_data), replace = TRUE)
  resample <- prevent_data[resampled_rows, ]
  # A resample without both outcomes cannot be modelled; it is left as NA.
  if (length(unique(resample$has_cvd)) < 2) {
    next
  }
  resample_prevent_fit <- glm(has_cvd ~ prevent, family = binomial, data = resample)
  resample_combined_fit <- glm(has_cvd ~ prevent + score_sd, family = binomial, data = resample)
  bootstrap_values[b, ] <- nri_and_idi(fitted(resample_prevent_fit), fitted(resample_combined_fit), resample$has_cvd)
}
cat("bootstrap 95% CI (percentile):\n")
print(round(apply(bootstrap_values, 2, quantile, c(0.025, 0.975), na.rm = TRUE), 3))

# Step 6. Low or borderline PREVENT risk (< 7.5%): does the score still separate the groups?
low_borderline <- prevent_data$prevent < low_borderline_limit
low_cvd_scores <- prevent_data$score36[low_borderline & prevent_data$has_cvd]
low_no_cvd_scores <- prevent_data$score36[low_borderline & !prevent_data$has_cvd]
low_roc <- roc(prevent_data$has_cvd[low_borderline], prevent_data$score36[low_borderline],
               levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
cat(sprintf("\nlow or borderline risk: n = %d (CVD %d); median score %.1f vs %.1f; Wilcoxon P = %.4f; AUC = %.3f\n",
            sum(low_borderline), length(low_cvd_scores), median(low_cvd_scores), median(low_no_cvd_scores),
            wilcox.test(low_cvd_scores, low_no_cvd_scores)$p.value, auc(low_roc)))

# Step 7. Figure 3D: ROC curves of PREVENT alone, PREVENT + 36-gene score and PREVENT + 6-gene score.
# The 6-gene model is fitted the same way as the 36-gene model (in-sample).
six_gene_fit <- glm(has_cvd ~ prevent + score6, family = binomial, data = prevent_data)
six_gene_roc <- roc(prevent_data$has_cvd, fitted(six_gene_fit), quiet = TRUE)
cat(sprintf("AUC PREVENT + 6-gene score = %.3f\n", auc(six_gene_roc)))

curve_colours <- c("#4DAF4A", "#984EA3", "#27247B")   # green, purple, dark blue (as in the paper)
curve_labels <- c(sprintf("PREVENT Only (AUC = %.3f)", auc(prevent_roc)),
                  sprintf("PREVENT + All genes (AUC = %.3f)", auc(combined_roc)),
                  sprintf("PREVENT + Lasso genes (AUC = %.3f)", auc(six_gene_roc)))

# The panel is drawn by one function so that the PDF and the PNG are identical.
draw_figure_3d <- function() {
  # Margins in inches (bottom, left, top, right); bold axis numbers, axis titles and plot title.
  par(mai = c(0.60, 0.62, 0.34, 0.12), mgp = c(1.75, 0.55, 0), font.axis = 2, font.lab = 2, font.main = 2,
      cex.main = 1.05, family = "Arial")
  plot(prevent_roc, col = curve_colours[1], lwd = 2, grid = TRUE, grid.col = "grey85",
       main = "ROC Curve for CardioGuardian + PREVENT",
       xlab = "False Positive Rate (1 \u2212 Specificity)", ylab = "True Positive Rate (Sensitivity)")
  lines(combined_roc, col = curve_colours[2], lwd = 2)
  lines(six_gene_roc, col = curve_colours[3], lwd = 2)
  legend("bottomright", legend = curve_labels, col = curve_colours, lwd = 2, bty = "n", text.font = 2, cex = 0.82)
}

# Panel size in inches, chosen to fit the panel's place in the assembled Figure 3.
panel_width <- 4.485
panel_height <- 4.383
cairo_pdf(file.path(output_dir, "Figure3D.pdf"), width = panel_width, height = panel_height, pointsize = 12.5)
draw_figure_3d()
dev.off()
# PNG at 600 dpi, used to place the panel into the assembled figure.
png(file.path(output_dir, "Figure3D.png"), width = panel_width, height = panel_height, units = "in",
    res = 600, pointsize = 12.5, type = "cairo")
draw_figure_3d()
dev.off()
cat("saved Figure3D.pdf and Figure3D.png in", output_dir, "\n")

# Step 8. Figure 3E and 3F: both scores by CVD status among participants with low or borderline
# PREVENT risk (< 7.5%, the subset of Step 6). The plotting function is in R/figures.R.
set.seed(jitter_seed)
low_data <- prevent_data[low_borderline, ]
low_score_columns <- c("score36", "score6")
low_figure_names <- c("Figure3E", "Figure3F")
low_figure_titles <- c("CardioGuardian in PREVENT < 7.5% before Lasso", "CardioGuardian in PREVENT < 7.5% after Lasso")
# Panel size in inches and font size in points, chosen to fit the panels' place in the assembled Figure 3.
box_panel_width <- 4.30
box_panel_height <- 4.56
box_font_size <- 11.5
for (i in 1:length(low_score_columns)) {
  low_score <- low_data[[low_score_columns[i]]]
  low_p <- wilcox.test(low_score[low_data$has_cvd], low_score[!low_data$has_cvd])$p.value
  cat(sprintf("%s, PREVENT < 7.5%%: Wilcoxon P = %.4f\n", low_score_columns[i], low_p))
  box_plot <- draw_score_boxplot(low_score, low_data$has_cvd, low_figure_titles[i], base_size = box_font_size)
  # PDF for the panel itself; PNG at 600 dpi to place the panel into the assembled figure.
  ggsave(file.path(output_dir, paste0(low_figure_names[i], ".pdf")), box_plot,
         width = box_panel_width, height = box_panel_height, device = cairo_pdf)
  ggsave(file.path(output_dir, paste0(low_figure_names[i], ".png")), box_plot,
         width = box_panel_width, height = box_panel_height, dpi = 600)
}
cat("saved Figure3E and Figure3F (PDF and PNG) in", output_dir, "\n")
