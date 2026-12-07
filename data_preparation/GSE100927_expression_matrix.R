# Carotid artery microarray dataset (GEO: GSE100927; Agilent platform GPL17077):
# downloads the processed expression values from GEO and builds the gene-level matrix
# (one row per Ensembl gene, one column per sample) read by analysis/12_figure5_carotid_artery_cohort.R.
# Needs an internet connection (GEO and the Ensembl BioMart service).
# Run from the repository top folder:  Rscript data_preparation/GSE100927_expression_matrix.R

source("R/config.R")
suppressMessages(library(GEOquery))
suppressMessages(library(Biobase))
suppressMessages(library(biomaRt))
suppressMessages(library(readxl))

# Ensembl release used to map gene symbols to Ensembl gene IDs: release 114 (May 2025 archive),
# fixed so that the mapping does not change with each new release. (The main Ensembl address no
# longer accepts BioMart queries; the release archives do.)
ensembl_archive <- "https://may2025.archive.ensembl.org"

# Step 1. Download the series matrix: probe-level expression values of all 104 samples,
# together with the platform's probe table (gene symbol of each probe).
# NCBI has no curated annotation file for GPL17077, so the submitter's probe table that comes
# with the series matrix is used; its GENE_SYMBOL column is the Agilent gene symbol.
series <- getGEO("GSE100927", GSEMatrix = TRUE)[[1]]
probe_expression <- as.data.frame(exprs(series))
probe_table <- fData(series)
cat(sprintf("probes: %d; samples: %d\n", nrow(probe_expression), ncol(probe_expression)))

# Step 2. Attach the gene symbol to each probe.
probe_expression$ID <- rownames(probe_expression)
probe_expression <- merge(probe_table[, c("ID", "GENE_SYMBOL")], probe_expression, by = "ID")

# Step 3. Map gene symbols to Ensembl gene IDs (HGNC symbols, Ensembl BioMart).
ensembl <- useMart("ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl", host = ensembl_archive)
symbol_to_ensembl <- getBM(attributes = c("hgnc_symbol", "ensembl_gene_id"),
                           filters = "hgnc_symbol",
                           values = unique(probe_expression$GENE_SYMBOL),
                           mart = ensembl)
probe_expression <- merge(probe_expression, symbol_to_ensembl, by.x = "GENE_SYMBOL", by.y = "hgnc_symbol")
cat(sprintf("probe - Ensembl gene pairs: %d\n", nrow(probe_expression)))

# Step 4. One row per Ensembl gene: the mean over all probes mapped to that gene.
# A symbol that maps to several Ensembl IDs contributes to each of them.
sample_columns <- grep("^GSM", colnames(probe_expression), value = TRUE)
gene_expression <- aggregate(probe_expression[, sample_columns],
                             by = list(Ensembl = probe_expression$ensembl_gene_id),
                             FUN = mean, na.rm = TRUE)
cat(sprintf("Ensembl genes: %d\n", nrow(gene_expression)))

# Step 5. Check that the samples are in the same order as in the sample annotation file.
annotation <- as.data.frame(read_excel(input_files$carotid_annotation))
stopifnot(all(sample_columns == annotation$Sample))

# Step 6. Save the gene-level matrix (first column "Ensembl", then one column per sample).
output_path <- file.path(output_dir, "GSE100927cohort_expressionmatrix_collapsed_finalensembl.txt")
write.table(gene_expression, output_path, sep = "\t", quote = FALSE, row.names = FALSE)
cat("saved", output_path, "\n")
