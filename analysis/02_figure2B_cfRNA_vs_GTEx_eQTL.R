# Figure 2B: do GTEx coronary-artery eQTLs act in the same direction in plasma cfRNA?
# For every eQTL gene, cfRNA expression (TPM) is regressed on the genotype dosage of its
# eQTL SNP in the genotyped participants. The cfRNA slope is then compared with the GTEx slope.
# Run from the repository top folder:  Rscript analysis/02_figure2B_cfRNA_vs_GTEx_eQTL.R

source("R/config.R")
suppressMessages(library(ggplot2))

# Outlier filter for the scatter plot and the correlation (same as the original analysis):
# keep genes with |cfRNA slope| < 10, cfRNA slope not exactly 0, and |GTEx slope| < 1.
max_abs_cfrna_slope <- 10
max_abs_gtex_slope <- 1

# Step 1. Read the genotype dosage table (one row per SNP, one column per participant).
snp_dosage <- read.table(input_files$snp_dosage, sep = "\t", header = TRUE)
snp_dosage$chr_pos <- paste0(snp_dosage$CHROM, "_", snp_dosage$POS)
# Column names look like "Sample_CC01_Tumor.GT"; keep only the sample ID ("CC01").
colnames(snp_dosage) <- gsub("^Sample_", "", colnames(snp_dosage))
colnames(snp_dosage) <- gsub("_Tumor\\.GT$", "", colnames(snp_dosage))
genotyped_samples <- setdiff(colnames(snp_dosage), c("CHROM", "POS", "ID", "REF", "ALT", "chr_pos"))

# Step 2. Read the GTEx v7 coronary-artery eQTLs and build the same "chr_pos" key (hg19).
# variant_id looks like "1_1274541_G_A_b37" = chromosome_position_ref_alt_build.
gtex_eqtl <- read.table(input_files$gtex_coronary_eqtl, sep = "\t", header = TRUE)
variant_parts <- strsplit(gtex_eqtl$variant_id, "_")
variant_chromosome <- sapply(variant_parts, function(parts) parts[1])
variant_position <- sapply(variant_parts, function(parts) parts[2])
gtex_eqtl$chr_pos <- paste0("chr", variant_chromosome, "_", variant_position)
# Gene IDs look like "ENSG00000237973.1"; drop the version number.
gtex_eqtl$Gene <- sub("\\..*$", "", gtex_eqtl$gene_id)

# Step 3. Keep the genotyped SNPs that are GTEx eQTLs (one row per SNP-gene pair).
snp_eqtl_pairs <- merge(snp_dosage[, c("chr_pos", genotyped_samples)],
                        gtex_eqtl[, c("chr_pos", "Gene", "slope")],
                        by = "chr_pos")
cat("SNP-eQTL pairs:", nrow(snp_eqtl_pairs), "\n")

# Step 4. Read cfRNA expression and keep the eQTL genes that were measured.
cfrna_tpm <- read.table(input_files$cfrna_tpm_all_genes, sep = "\t", header = TRUE)
measured_genes <- intersect(cfrna_tpm$Gene, snp_eqtl_pairs$Gene)
cfrna_tpm <- cfrna_tpm[cfrna_tpm$Gene %in% measured_genes, ]
snp_eqtl_pairs <- snp_eqtl_pairs[snp_eqtl_pairs$Gene %in% measured_genes, ]
common_samples <- intersect(genotyped_samples, setdiff(colnames(cfrna_tpm), "Gene"))
cat("eQTL genes measured in cfRNA:", length(measured_genes), "\n")
cat("participants with genotype and cfRNA:", length(common_samples), "\n")

# Step 5. One regression per gene.
gene_results <- data.frame()
for (gene in cfrna_tpm$Gene) {
  gene_tpm <- as.numeric(cfrna_tpm[cfrna_tpm$Gene == gene, common_samples])
  names(gene_tpm) <- common_samples
  pair_rows <- which(snp_eqtl_pairs$Gene == gene)

  # Step 5a. Give each participant one dosage for this gene. A gene can have more than one
  # eQTL SNP: the first SNP is used, and a later SNP only for participants whose genotype
  # is missing at the earlier ones.
  sample_tpm <- c()
  sample_dosage <- c()
  sample_gtex_slope <- c()
  assigned_samples <- c()
  for (pair_row in pair_rows) {
    for (sample in common_samples) {
      dosage <- snp_eqtl_pairs[pair_row, sample]
      if (is.na(dosage) || is.na(gene_tpm[sample]) || sample %in% assigned_samples) {
        next
      }
      sample_tpm <- c(sample_tpm, gene_tpm[sample])
      sample_dosage <- c(sample_dosage, dosage)
      sample_gtex_slope <- c(sample_gtex_slope, snp_eqtl_pairs$slope[pair_row])
      assigned_samples <- c(assigned_samples, sample)
    }
  }

  # Step 5b. Drop genotype groups with a single participant (too few to estimate a group).
  group_sizes <- table(sample_dosage)
  large_enough_groups <- names(group_sizes)[group_sizes > 1]
  keep <- as.character(sample_dosage) %in% large_enough_groups
  sample_tpm <- sample_tpm[keep]
  sample_dosage <- sample_dosage[keep]
  sample_gtex_slope <- sample_gtex_slope[keep]

  # Step 5c. A slope needs at least two different genotype groups.
  if (length(unique(sample_dosage)) < 2) {
    next
  }

  # Step 5d. Linear regression of TPM on dosage (0, 1 or 2 copies of the alternate allele).
  regression <- summary(lm(sample_tpm ~ sample_dosage))
  gene_results <- rbind(gene_results,
                        data.frame(Gene = gene,
                                   cfRNA_Beta = regression$coefficients["sample_dosage", "Estimate"],
                                   cfRNA_PValue = regression$coefficients["sample_dosage", "Pr(>|t|)"],
                                   GTEx_Beta = sample_gtex_slope[1],
                                   n_samples = length(sample_tpm)))
}

# Step 6. Direction agreement between cfRNA and GTEx (two-sided binomial test against 50%).
gene_results$concordant <- sign(gene_results$cfRNA_Beta) == sign(gene_results$GTEx_Beta)
n_tested <- nrow(gene_results)
n_concordant <- sum(gene_results$concordant)
concordance_p <- binom.test(n_concordant, n_tested)$p.value
cat(sprintf("eQTL genes tested: %d; same direction: %d; opposite: %d; binomial P = %.3f\n",
            n_tested, n_concordant, n_tested - n_concordant, concordance_p))

# Step 7. Apply the outlier filter, then Pearson correlation of the two slopes (Figure 2B).
plotted <- gene_results[abs(gene_results$cfRNA_Beta) < max_abs_cfrna_slope &
                          gene_results$cfRNA_Beta != 0 &
                          abs(gene_results$GTEx_Beta) < max_abs_gtex_slope, ]
correlation <- cor.test(plotted$GTEx_Beta, plotted$cfRNA_Beta, method = "pearson")
cat(sprintf("genes plotted: %d; Pearson R = %.3f; P = %.4f\n",
            nrow(plotted), correlation$estimate, correlation$p.value))

# Step 8. Scatter plot: GTEx slope (x) against cfRNA slope (y), coloured by the cfRNA P value.
correlation_label <- sprintf("R = %.2f, P = %.3f", correlation$estimate, correlation$p.value)
figure_2b <- ggplot(plotted, aes(x = GTEx_Beta, y = cfRNA_Beta)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "blue") +
  geom_point(aes(colour = -log10(cfRNA_PValue)), size = 3, alpha = 0.8) +
  scale_colour_viridis_c(option = "C", name = "cfRNA -log10(P)") +
  annotate("text", x = min(plotted$GTEx_Beta), y = max(plotted$cfRNA_Beta),
           label = correlation_label, hjust = 0, vjust = 1, size = 4) +
  labs(x = "GTEx coronary artery eQTL slope", y = "cfRNA eQTL slope") +
  theme_bw(base_size = 12)

# Step 9. Save the per-gene slopes and the figure.
write.csv(gene_results, file.path(output_dir, "figure2B_eQTL_slopes_per_gene.csv"), row.names = FALSE)
ggsave(file.path(output_dir, "Figure2B.pdf"), figure_2b, width = 6, height = 4.5)
cat("saved figure2B_eQTL_slopes_per_gene.csv and Figure2B.pdf in", output_dir, "\n")
