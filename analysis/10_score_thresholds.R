# Individual-level classification: sensitivity and specificity of the CardioGuardian score
# at two thresholds chosen in the training cohort, then applied unchanged to the validation cohort.
#   Threshold 1 (133.5) maximizes Youden's index (sensitivity + specificity - 1).
#   Threshold 2 (107.4) is the balanced threshold: the highest value of the smaller of
#   sensitivity and specificity. It is the only training threshold where both exceed 60%.
# Rule used everywhere: score above the threshold = predicted to have disease.
# Run from the repository top folder:  Rscript analysis/10_score_thresholds.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(pROC))

# Step 1. Scores and disease status in both cohorts.
training <- read_training_cohort()$participants
validation <- read_validation_cohort()
training_score <- training$score36
training_cvd <- training$has_cvd
validation_score <- validation$score36
validation_cad <- validation$has_cad

# Step 2. The two cohorts were sequenced in separate batches without cross-batch normalization,
# so first check that the score is on a similar scale in both.
cat(sprintf("training score median %.1f [IQR %.1f-%.1f]; validation median %.1f [IQR %.1f-%.1f]\n",
            median(training_score), quantile(training_score, 0.25), quantile(training_score, 0.75),
            median(validation_score), quantile(validation_score, 0.25), quantile(validation_score, 0.75)))

# Step 3. Candidate thresholds = midpoints between neighbouring distinct training scores.
# Any threshold between the same two neighbours classifies everyone identically,
# so the midpoints cover every possible classification.
sorted_scores <- sort(unique(training_score))
n_distinct <- length(sorted_scores)
candidate_thresholds <- (sorted_scores[1:(n_distinct - 1)] + sorted_scores[2:n_distinct]) / 2

# Step 4. Sensitivity and specificity of every candidate threshold in both cohorts.
n_candidates <- length(candidate_thresholds)
scan <- data.frame(threshold = candidate_thresholds,
                   train_true_pos = NA, train_true_neg = NA,
                   train_sensitivity = NA, train_specificity = NA,
                   valid_true_pos = NA, valid_true_neg = NA,
                   valid_sensitivity = NA, valid_specificity = NA)
for (i in 1:n_candidates) {
  threshold <- candidate_thresholds[i]

  train_predicted_positive <- training_score > threshold
  scan$train_true_pos[i] <- sum(train_predicted_positive & training_cvd)
  scan$train_true_neg[i] <- sum(!train_predicted_positive & !training_cvd)
  scan$train_sensitivity[i] <- scan$train_true_pos[i] / sum(training_cvd)
  scan$train_specificity[i] <- scan$train_true_neg[i] / sum(!training_cvd)

  valid_predicted_positive <- validation_score > threshold
  scan$valid_true_pos[i] <- sum(valid_predicted_positive & validation_cad)
  scan$valid_true_neg[i] <- sum(!valid_predicted_positive & !validation_cad)
  scan$valid_sensitivity[i] <- scan$valid_true_pos[i] / sum(validation_cad)
  scan$valid_specificity[i] <- scan$valid_true_neg[i] / sum(!validation_cad)
}
scan$train_youden <- scan$train_sensitivity + scan$train_specificity - 1
scan$train_smaller_of_two <- pmin(scan$train_sensitivity, scan$train_specificity)

# Step 5. Threshold 1: maximum Youden's index in the training cohort (pROC).
training_roc <- roc(training_cvd, training_score, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
youden_best <- coords(training_roc, "best", best.method = "youden",
                      ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
youden_threshold <- youden_best$threshold[1]

# Step 6. Threshold 2: the balanced threshold in the training cohort.
balanced_threshold <- scan$threshold[which.max(scan$train_smaller_of_two)]
cat(sprintf("Youden threshold = %.1f; balanced threshold = %.1f\n", youden_threshold, balanced_threshold))
cat("training thresholds with sensitivity > 60% and specificity > 60%:",
    sum(scan$train_sensitivity > 0.60 & scan$train_specificity > 0.60), "\n")

# Step 7. Report both thresholds in both cohorts.
# The training values are in-sample and therefore optimistic.
report_classification <- function(score, has_disease, threshold, label) {
  predicted_positive <- score > threshold
  true_pos <- sum(predicted_positive & has_disease)
  false_pos <- sum(predicted_positive & !has_disease)
  true_neg <- sum(!predicted_positive & !has_disease)
  false_neg <- sum(!predicted_positive & has_disease)
  cat(sprintf("%-32s sensitivity %d/%d (%.0f%%), specificity %d/%d (%.0f%%), PPV %d/%d (%.0f%%), NPV %d/%d (%.0f%%)\n",
              label,
              true_pos, true_pos + false_neg, 100 * true_pos / (true_pos + false_neg),
              true_neg, true_neg + false_pos, 100 * true_neg / (true_neg + false_pos),
              true_pos, true_pos + false_pos, 100 * true_pos / (true_pos + false_pos),
              true_neg, true_neg + false_neg, 100 * true_neg / (true_neg + false_neg)))
}
report_classification(training_score, training_cvd, youden_threshold, "training, Youden threshold")
report_classification(validation_score, validation_cad, youden_threshold, "validation, Youden threshold")
report_classification(training_score, training_cvd, balanced_threshold, "training, balanced threshold")
report_classification(validation_score, validation_cad, balanced_threshold, "validation, balanced threshold")

# Step 8. Save the full scan (counts and rates per threshold; no participant identifiers).
output_path <- file.path(output_dir, "score_threshold_scan.csv")
write.csv(scan, output_path, row.names = FALSE)
cat("saved", output_path, "\n")
