# Table 2: logistic regression of CVD on the CardioGuardian score in the training cohort,
# unadjusted and adjusted for age, sex, race and statin therapy.
# The score is standardized, so every odds ratio is per 1 SD of the score.
# Run from the repository top folder:  Rscript analysis/05_table2_adjusted_models.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))

# Step 1. Build the training cohort and the model variables.
participants <- read_training_cohort()$participants
model_data <- data.frame(
  has_cvd = participants$has_cvd,
  score_sd = as.numeric(scale(participants$score36)),   # 36-gene score in SD units
  score36 = participants$score36,
  age = participants$age,
  male = participants$Sex == "Male",
  white = participants$Race == "White",
  statin = suppressWarnings(as.numeric(participants$On_statin)),
  hypertension = suppressWarnings(as.numeric(participants$HTN)),
  diabetes = suppressWarnings(as.numeric(participants$DM))
)
# Diabetes is coded 0/1; any other entry is treated as missing.
model_data$diabetes[!model_data$diabetes %in% c(0, 1)] <- NA

# Step 2. The models, from unadjusted to fully adjusted.
# The last one (hypertension and diabetes) uses complete cases only and is a sensitivity analysis.
model_formulas <- list(
  "unadjusted" = has_cvd ~ score_sd,
  "+ age" = has_cvd ~ score_sd + age,
  "+ age + sex" = has_cvd ~ score_sd + age + male,
  "+ age + sex + race" = has_cvd ~ score_sd + age + male + white,
  "+ age + sex + race + statin" = has_cvd ~ score_sd + age + male + white + statin,
  "+ age + sex + hypertension + diabetes" = has_cvd ~ score_sd + age + male + hypertension + diabetes
)

# Step 3. Fit each model and report the odds ratio of the score with its Wald 95% CI.
for (model_name in names(model_formulas)) {
  fit <- glm(model_formulas[[model_name]], family = binomial, data = model_data)
  coefficients <- summary(fit)$coefficients
  wald_ci <- exp(confint.default(fit))
  cat(sprintf("%-40s n = %d; OR per SD = %.2f (95%% CI %.2f-%.2f); P = %.3f\n",
              model_name, nobs(fit), exp(coefficients["score_sd", "Estimate"]),
              wald_ci["score_sd", 1], wald_ci["score_sd", 2], coefficients["score_sd", "Pr(>|z|)"]))
}

# Step 4. Is the score related to age? (Spearman correlation, and the AUC of age alone.)
age_correlation <- cor.test(model_data$score36, model_data$age, method = "spearman", exact = FALSE)
cat(sprintf("\nscore vs age: Spearman rho = %.2f, P = %.3f\n", age_correlation$estimate, age_correlation$p.value))
age_roc <- roc(model_data$has_cvd, model_data$age, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
cat(sprintf("AUC of age alone = %.3f\n", auc(age_roc)))

# Step 5. Does the score add to age and sex? In-sample AUC of the two nested models (DeLong test).
age_sex_fit <- glm(has_cvd ~ age + male, family = binomial, data = model_data)
age_sex_score_fit <- glm(has_cvd ~ age + male + score_sd, family = binomial, data = model_data)
age_sex_roc <- roc(model_data$has_cvd, fitted(age_sex_fit), quiet = TRUE)
age_sex_score_roc <- roc(model_data$has_cvd, fitted(age_sex_score_fit), quiet = TRUE)
cat(sprintf("AUC age + sex = %.3f; adding the score = %.3f; DeLong P = %.3f\n",
            auc(age_sex_roc), auc(age_sex_score_roc), roc.test(age_sex_roc, age_sex_score_roc)$p.value))

# Step 6. Is the score different in participants on statins? (Wilcoxon, within each group.)
cvd_on_statin <- model_data$score36[model_data$has_cvd & model_data$statin == 1]
cvd_no_statin <- model_data$score36[model_data$has_cvd & model_data$statin == 0]
no_cvd_on_statin <- model_data$score36[!model_data$has_cvd & model_data$statin == 1]
no_cvd_no_statin <- model_data$score36[!model_data$has_cvd & model_data$statin == 0]
cat(sprintf("score by statin use: among CVD P = %.3f (n = %d vs %d); among no CVD P = %.3f\n",
            wilcox.test(cvd_on_statin, cvd_no_statin)$p.value, length(cvd_on_statin), length(cvd_no_statin),
            wilcox.test(no_cvd_on_statin, no_cvd_no_statin)$p.value))
