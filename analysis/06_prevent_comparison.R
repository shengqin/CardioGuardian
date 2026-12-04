# CardioGuardian score and the PREVENT clinical risk score (training cohort, Figure 3D).
# In participants with a PREVENT 10-year ASCVD risk, compares a logistic model with PREVENT
# alone against PREVENT + CardioGuardian score: AUC (DeLong), likelihood-ratio test,
# net reclassification improvement (NRI) and integrated discrimination improvement (IDI).
# All estimates are in-sample.
# Run from the repository top folder:  Rscript analysis/06_prevent_comparison.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))

# Seed and number of resamples for the bootstrap confidence intervals of NRI and IDI.
bootstrap_seed <- 42
n_bootstrap <- 2000
# PREVENT 10-year risk below 7.5% = low or borderline risk category.
low_borderline_limit <- 0.075

# Step 1. Training cohort; keep participants who have a PREVENT score.
participants <- read_training_cohort()$participants
prevent_data <- data.frame(
  has_cvd = participants$has_cvd,
  score36 = participants$score36,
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
