# Figure 2A statistics: are tissue-specific genes of a tissue enriched among genes that are
# higher in plasma cfRNA than in PBMC?
# For each tissue, the share of its tissue-specific genes that are up in cfRNA is compared
# with the pooled share across all tissues, using a one-sample test of proportions.
# Run from the repository top folder:  Rscript analysis/01_figure2A_tissue_specific_genes.R

source("R/config.R")
suppressMessages(library(readxl))

# Significance level used for the asterisks in Figure 2A.
significance_level <- 0.05

# Step 1. Read the gene counts. Rows: Up_cfRNA, Up_PBMC, Non_DEGs. Columns: one per tissue.
gene_counts <- as.data.frame(read_excel(input_files$tissue_specific_gene_counts, sheet = "Specific_Gene_Number"))
rownames(gene_counts) <- gene_counts[[1]]
gene_counts <- gene_counts[, -1, drop = FALSE]
tissue_names <- colnames(gene_counts)
cat("tissues:", length(tissue_names), "\n")

# Step 2. Pooled proportion of tissue-specific genes that are up in cfRNA, over all tissues.
total_up_cfrna <- sum(as.numeric(gene_counts["Up_cfRNA", tissue_names]))
total_genes <- sum(as.matrix(gene_counts[c("Up_cfRNA", "Up_PBMC", "Non_DEGs"), tissue_names]))
pooled_proportion <- total_up_cfrna / total_genes
cat(sprintf("pooled proportion up in cfRNA = %.4f (%d of %d genes)\n", pooled_proportion, total_up_cfrna, total_genes))

# Step 3. Test each tissue against the pooled proportion.
# Two-sided one-sample test of proportions without continuity correction (as in the paper).
# R warns that the chi-squared approximation may be inexact for tissues with few genes,
# so the exact binomial P value is reported next to it.
results <- data.frame(tissue = tissue_names,
                      n_up_cfrna = NA,
                      n_genes = NA,
                      proportion = NA,
                      p_value = NA,
                      exact_binomial_p = NA)
for (i in 1:length(tissue_names)) {
  tissue <- tissue_names[i]
  n_up_cfrna <- as.numeric(gene_counts["Up_cfRNA", tissue])
  n_up_pbmc <- as.numeric(gene_counts["Up_PBMC", tissue])
  n_neither <- as.numeric(gene_counts["Non_DEGs", tissue])
  n_genes <- n_up_cfrna + n_up_pbmc + n_neither

  proportion_test <- suppressWarnings(prop.test(x = n_up_cfrna, n = n_genes, p = pooled_proportion,
                                                alternative = "two.sided", correct = FALSE))
  exact_test <- binom.test(x = n_up_cfrna, n = n_genes, p = pooled_proportion)

  results$n_up_cfrna[i] <- n_up_cfrna
  results$n_genes[i] <- n_genes
  results$proportion[i] <- n_up_cfrna / n_genes
  results$p_value[i] <- proportion_test$p.value
  results$exact_binomial_p[i] <- exact_test$p.value
}

# Step 4. A tissue is "significantly higher" when P < 0.05 and its proportion is above the pooled one.
results$significantly_higher <- results$p_value < significance_level & results$proportion > pooled_proportion

# Step 5. Print, most enriched tissue first, and save.
results <- results[order(-results$proportion), ]
print(format(results, digits = 3), row.names = FALSE)
output_path <- file.path(output_dir, "figure2A_tissue_test.csv")
write.csv(results, output_path, row.names = FALSE)
cat("saved", output_path, "\n")
