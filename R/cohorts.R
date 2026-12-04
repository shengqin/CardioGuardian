# Two functions that build the analysis tables used by most scripts.
# They are functions because every analysis script needs the same cohort and the same score.
#
# CardioGuardian score of one sample = sum over the genes of (TPM x weight),
# where the weight of a gene is beta1 / |beta2| (column B1_absB2):
#   beta1 = GWAS effect of the risk variant, beta2 = GTEx coronary-artery eQTL slope.
#
# Call source("R/config.R") before source("R/cohorts.R").

suppressMessages(library(readxl))

# Training cohort (plasma cfRNA, 125 participants).
# Returns a list with:
#   participants = one row per participant: ID, has_cvd, score36, score6, age and the ST3 clinical columns
#   expression   = TPM matrix, 36 genes (rows) x participants (columns)
#   gene_table   = the gene annotation columns of ST4
read_training_cohort <- function() {
  # Step 1. Read the gene table (ST4) and the clinical table (ST3) from the Supplementary Tables.
  st4 <- as.data.frame(suppressMessages(read_excel(input_files$supplementary_tables, "ST4")))
  # ST3 has a few date or text entries in otherwise numeric columns; read_excel warns about
  # each one and reads it as missing. Those warnings are silenced here.
  st3 <- as.data.frame(suppressWarnings(suppressMessages(read_excel(input_files$supplementary_tables, "ST3"))))

  # Step 2. In ST4 the first 25 columns describe the gene; the samples start at column 26.
  first_sample_column <- 26
  sample_ids <- names(st4)[first_sample_column:ncol(st4)]
  gene_table <- st4[, 1:(first_sample_column - 1)]

  # Step 3. TPM matrix (genes x samples) and the weight of each gene.
  expression <- as.matrix(sapply(st4[, sample_ids], as.numeric))
  gene_names <- ifelse(is.na(st4$symbol), st4$EQTLgene, st4$symbol)
  rownames(expression) <- gene_names
  gene_weights <- as.numeric(st4$B1_absB2)

  # Step 4. 36-gene score: weight every gene's TPM and add up per sample.
  score36 <- colSums(expression * gene_weights)

  # Step 5. 6-gene score: the same sum over the six LASSO-selected genes only.
  is_lasso_gene <- st4$symbol %in% lasso_six_genes
  score6 <- colSums(expression[is_lasso_gene, ] * gene_weights[is_lasso_gene])

  # Step 6. CVD status from the sample metadata (CAD column: 1 = CVD, 0 = no CVD).
  metadata <- read.delim(input_files$sample_metadata)
  cad_code <- metadata$CAD[match(sample_ids, metadata$SampleID)]
  has_cvd <- as.numeric(cad_code) == 1

  # Step 7. One row per participant, in ST4 sample order, with the ST3 clinical columns attached.
  participants <- st3[match(sample_ids, st3$ID), ]
  participants$ID <- sample_ids
  participants$has_cvd <- has_cvd
  participants$score36 <- score36
  participants$score6 <- score6
  participants$age <- suppressWarnings(as.numeric(participants[["Age at blood draw (OLD)"]]))
  rownames(participants) <- NULL

  list(participants = participants, expression = expression, gene_table = gene_table)
}

# Circulating validation cohort (plasma cfRNA, 29 patients, samples CC69 to CC97).
# Returns one row per patient: SampleID, has_cad, score36, score6, age, race, diagnosis.
read_validation_cohort <- function() {
  # Step 1. Read the validation expression table (36 genes, weights and TPM per sample).
  validation_table <- read.delim(input_files$validation_expression, check.names = FALSE)

  # Step 2. The validation samples are CC69 to CC97.
  sample_ids <- paste0("CC", 69:97)
  expression <- as.matrix(validation_table[, sample_ids])
  rownames(expression) <- validation_table$symbol
  gene_weights <- validation_table$B1_absB2

  # Step 3. 36-gene and 6-gene scores, computed exactly as in the training cohort.
  # No renormalization against the training cohort is applied.
  score36 <- colSums(expression * gene_weights)
  lasso_rows <- match(lasso_six_genes, rownames(expression))
  score6 <- colSums(expression[lasso_rows, ] * gene_weights[lasso_rows])

  # Step 4. CAD status, age, race and diagnosis from the sample metadata (CAD column: "yes" / "no").
  metadata <- read.delim(input_files$sample_metadata)
  metadata_rows <- match(sample_ids, metadata$SampleID)

  data.frame(SampleID = sample_ids,
             has_cad = metadata$CAD[metadata_rows] == "yes",
             score36 = as.numeric(score36),
             score6 = as.numeric(score6),
             age = metadata$Age[metadata_rows],
             race = metadata$Race[metadata_rows],
             diagnosis = metadata$AnotherID[metadata_rows],
             stringsAsFactors = FALSE)
}
