# Validation cohort: how much of the CardioGuardian signal could be explained by age?
# Patients with CAD are much older than those without, so ordinary logistic regression with
# age is close to complete separation. We therefore use
#   (a) Firth penalized logistic regression,
#   (b) a paired comparison of age against age + score, and
#   (c) a comparison restricted to the age range where the two groups overlap.
# Run from the repository top folder:  Rscript analysis/09_validation_age_adjustment.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))
suppressMessages(library(logistf))

# Age cut-off for the restricted comparison: the youngest patient with CAD is 57 years old;
# 50 is a round value that keeps every patient with CAD and the oldest patients without.
minimum_age_restricted <- 50
# The default iteration limits of logistf are too low for these nearly separated data.
firth_max_iterations <- 5000

# Step 1. Build the validation cohort (score = sum of TPM x weight; see R/cohorts.R).
validation <- read_validation_cohort()
cat(sprintf("patients: %d; CAD: %d; no CAD: %d\n",
            nrow(validation), sum(validation$has_cad), sum(!validation$has_cad)))

# Step 2. Standardize the 36-gene score to unit SD and express age per 10 years.
validation$score_sd <- as.numeric(scale(validation$score36))
validation$age_per_10y <- validation$age / 10

# Step 3. Discrimination by the score alone and by age alone (DeLong 95% CI).
score_roc <- roc(validation$has_cad, validation$score36, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
age_roc <- roc(validation$has_cad, validation$age, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
score_ci <- ci.auc(score_roc, method = "delong")
age_ci <- ci.auc(age_roc, method = "delong")
cat(sprintf("AUC score alone = %.2f (%.2f-%.2f)\n", score_ci[2], score_ci[1], score_ci[3]))
cat(sprintf("AUC age alone   = %.2f (%.2f-%.2f)\n", age_ci[2], age_ci[1], age_ci[3]))

# Step 4. Firth penalized logistic regression (handles separation); profile-likelihood CIs.
fit_settings <- logistf.control(maxit = firth_max_iterations, maxstep = 1)
ci_settings <- logistpl.control(maxit = firth_max_iterations, maxstep = 1)
firth_unadjusted <- logistf(has_cad ~ score_sd, data = validation,
                            control = fit_settings, plcontrol = ci_settings)
firth_age_adjusted <- logistf(has_cad ~ score_sd + age_per_10y, data = validation,
                              control = fit_settings, plcontrol = ci_settings)

# Step 5. Odds ratio per SD of the score, with 95% CI and P value, from each Firth model.
firth_models <- list("Firth, unadjusted" = firth_unadjusted, "Firth, adjusted for age" = firth_age_adjusted)
for (model_name in names(firth_models)) {
  fit <- firth_models[[model_name]]
  cat(sprintf("%-26s OR per SD = %.2f (95%% CI %.2f-%.2f), P = %.3f\n", model_name,
              exp(fit$coefficients["score_sd"]), exp(fit$ci.lower["score_sd"]),
              exp(fit$ci.upper["score_sd"]), fit$prob["score_sd"]))
}
cat(sprintf("Firth age OR per 10 years = %.2f, P = %.4f\n",
            exp(firth_age_adjusted$coefficients["age_per_10y"]), firth_age_adjusted$prob["age_per_10y"]))

# Step 6. Does the score add to age? In-sample AUC of age against age + score
# (Firth fitted probabilities), compared with the paired DeLong test.
firth_age_only <- logistf(has_cad ~ age_per_10y, data = validation,
                          control = fit_settings, plcontrol = ci_settings)
age_only_roc <- roc(validation$has_cad, firth_age_only$predict, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
age_score_roc <- roc(validation$has_cad, firth_age_adjusted$predict, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
paired_p <- roc.test(age_only_roc, age_score_roc, paired = TRUE)$p.value
cat(sprintf("AUC age model = %.3f; age + score = %.3f; paired DeLong P = %.2f\n",
            auc(age_only_roc), auc(age_score_roc), paired_p))

# Step 7. Age-restricted comparison: patients aged 50 years or older.
older <- validation[validation$age >= minimum_age_restricted, ]
older_cad_scores <- older$score36[older$has_cad]
older_no_cad_scores <- older$score36[!older$has_cad]
older_p <- wilcox.test(older_cad_scores, older_no_cad_scores)$p.value
older_roc <- roc(older$has_cad, older$score36, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
cat(sprintf("age >= %d: CAD n = %d, no CAD n = %d; median score %.1f vs %.1f; Wilcoxon P = %.3f; AUC = %.2f\n",
            minimum_age_restricted, length(older_cad_scores), length(older_no_cad_scores),
            median(older_cad_scores), median(older_no_cad_scores), older_p, auc(older_roc)))

# Step 8. Correlation of the score with age within each group (Spearman).
cad_rows <- validation$has_cad
rho_cad <- cor.test(validation$score36[cad_rows], validation$age[cad_rows], method = "spearman", exact = FALSE)
rho_no_cad <- cor.test(validation$score36[!cad_rows], validation$age[!cad_rows], method = "spearman", exact = FALSE)
cat(sprintf("Spearman score vs age: CAD rho = %.2f (P = %.2f); no CAD rho = %.2f (P = %.2f)\n",
            rho_cad$estimate, rho_cad$p.value, rho_no_cad$estimate, rho_no_cad$p.value))
