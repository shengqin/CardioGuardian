# Table 1: characteristics of the training cohort and of the circulating validation cohort,
# by disease status. Continuous variables: median [IQR], Wilcoxon rank-sum test.
# Yes/no variables: n/N (%), Fisher's exact test. Missing values are left out per variable.
# Run from the repository top folder:  Rscript analysis/04_table1_cohort_characteristics.R

source("R/config.R")
source("R/cohorts.R")

# Step 1. Small formatting helpers (each is used for every row of the table).
# Numbers of 10 or more are shown without decimals, smaller ones with one decimal.
format_number <- function(value) {
  if (abs(value) >= 10) {
    return(sprintf("%.0f", value))
  }
  sprintf("%.1f", value)
}
format_p <- function(p_value) {
  if (is.na(p_value)) {
    return("-")
  }
  if (p_value < 0.001) {
    return("<0.001")
  }
  if (p_value < 0.01) {
    return(sprintf("%.3f", p_value))
  }
  sprintf("%.2f", p_value)
}
median_iqr <- function(values) {
  values <- values[!is.na(values)]
  sprintf("%s [%s-%s]", format_number(median(values)),
          format_number(quantile(values, 0.25)), format_number(quantile(values, 0.75)))
}
count_percent <- function(flags) {
  sprintf("%d/%d (%.0f%%)", sum(flags, na.rm = TRUE), sum(!is.na(flags)), 100 * mean(flags, na.rm = TRUE))
}

# Step 2. Row builders. "diseased" is TRUE for CVD (training) or CAD (validation).
continuous_row <- function(label, values, diseased) {
  values <- suppressWarnings(as.numeric(values))
  p_value <- wilcox.test(values[diseased], values[!diseased])$p.value
  c(label, median_iqr(values[diseased]), median_iqr(values[!diseased]),
    format_p(p_value), as.character(sum(!is.na(values))))
}
yes_no_row <- function(label, flags, diseased) {
  known <- !is.na(flags)
  counts <- table(factor(flags[known], levels = c(FALSE, TRUE)), diseased[known])
  p_value <- fisher.test(counts)$p.value
  c(label, count_percent(flags[diseased]), count_percent(flags[!diseased]),
    format_p(p_value), as.character(sum(known)))
}

# Step 3. Training cohort.
participants <- read_training_cohort()$participants
has_cvd <- participants$has_cvd
to_number <- function(values) suppressWarnings(as.numeric(values))

# Diabetes is coded 0/1; any other entry is treated as missing.
diabetes <- to_number(participants$DM)
diabetes[!diabetes %in% c(0, 1)] <- NA
# Antihypertensive therapy is free text; entries starting with "0" mean none.
antihypertensive_text <- participants[[grep("anti-hypertensive", names(participants))]]
on_antihypertensive <- ifelse(is.na(antihypertensive_text), NA, !grepl("^0", antihypertensive_text))
# Ethnicity "Unknown" is treated as missing.
hispanic <- ifelse(participants$Ethnicity == "Unknown", NA, grepl("^Hispanic", participants$Ethnicity))
race <- participants$Race

table_rows <- list(
  c("Training cohort (plasma cfRNA)", sprintf("CVD (n=%d)", sum(has_cvd)),
    sprintf("No CVD (n=%d)", sum(!has_cvd)), "P", "N with data"),
  continuous_row("Age, years", participants$age, has_cvd),
  yes_no_row("Male sex", participants$Sex == "Male", has_cvd),
  yes_no_row("Race: White", race == "White", has_cvd),
  yes_no_row("Race: Asian", race == "Asian", has_cvd),
  yes_no_row("Race: Black", race == "Black", has_cvd),
  yes_no_row("Race: other, multiple, or unknown", !(race %in% c("White", "Asian", "Black")), has_cvd),
  yes_no_row("Hispanic or Latino ethnicity", hispanic, has_cvd),
  yes_no_row("Hypertension", to_number(participants$HTN) == 1, has_cvd),
  yes_no_row("Diabetes mellitus", diabetes == 1, has_cvd),
  yes_no_row("Active smoking", to_number(participants$Active_smoking) == 1, has_cvd),
  yes_no_row("Statin therapy", to_number(participants$On_statin) == 1, has_cvd),
  yes_no_row("Antihypertensive therapy", on_antihypertensive, has_cvd),
  continuous_row("Total cholesterol, mg/dL", participants$Total_cholesterol, has_cvd),
  continuous_row("LDL cholesterol, mg/dL", participants$LDL, has_cvd),
  continuous_row("HDL cholesterol, mg/dL", participants$HDL, has_cvd),
  continuous_row("Triglycerides, mg/dL", participants$Triglycerides, has_cvd),
  continuous_row("Systolic blood pressure, mmHg", participants[["systolic blood pressure (SBP)"]], has_cvd),
  continuous_row("Body-mass index, kg/m2", participants$BMI, has_cvd),
  continuous_row("Estimated GFR, mL/min/1.73 m2", participants[["estimated GFR"]], has_cvd),
  # PREVENT is stored as a fraction; show it in percent.
  continuous_row("PREVENT 10-year ASCVD risk, %",
                 to_number(participants[["PREVENT score: 10-year ASCVD risk"]]) * 100, has_cvd)
)

# Step 4. Circulating validation cohort. Sex comes from the curated clinical table.
validation <- read_validation_cohort()
validation_clinical <- read.csv(input_files$validation_clinical)
validation$sex <- validation_clinical$Sex[match(validation$SampleID, validation_clinical$SampleID)]
has_cad <- validation$has_cad
# Diagnoses other than acute leukemia or myeloid sarcoma are lymphomas.
is_lymphoma <- !(validation$diagnosis %in% c("ALL", "AML", "myeloid sarcoma"))

validation_rows <- list(
  c("Circulating validation cohort (plasma cfRNA)", sprintf("CAD (n=%d)", sum(has_cad)),
    sprintf("No CAD (n=%d)", sum(!has_cad)), "P", "N with data"),
  continuous_row("Age, years", validation$age, has_cad),
  yes_no_row("Male sex", ifelse(is.na(validation$sex), NA, validation$sex == "Male"), has_cad),
  yes_no_row("Race: White", validation$race == "White", has_cad),
  yes_no_row("Lymphoma (vs. leukemia or myeloid neoplasm)", is_lymphoma, has_cad)
)
table_rows <- c(table_rows, validation_rows)

# Step 5. Print and save (summary values only, no participant-level data).
table_1 <- as.data.frame(do.call(rbind, table_rows), stringsAsFactors = FALSE)
names(table_1) <- c("Characteristic", "Diseased", "Not diseased", "P", "N with data")
print(table_1, row.names = FALSE)
output_path <- file.path(output_dir, "table1.csv")
write.csv(table_1, output_path, row.names = FALSE)
cat("saved", output_path, "\n")
