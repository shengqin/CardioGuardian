# Figure 3G: heat map of the six LASSO-selected genes in the training cohort, with the clinical
# factors and the 6-gene CardioGuardian score of each participant shown above it.
# Each gene's TPM is z-scored across participants ("Adjusted Gene Expression").
# Participants are split into CVD and no CVD and clustered within each group.
# Run from the repository top folder:  Rscript analysis/13_figure3G_heatmap.R

source("R/config.R")
source("R/cohorts.R")
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))

# Step 1. Training cohort: participants (scores, clinical columns of ST3) and the 36-gene TPM matrix.
training <- read_training_cohort()
participants <- training$participants
gene_table <- training$gene_table
cvd_label <- ifelse(participants$has_cvd, "Yes", "No")

# Step 2. TPM of the six LASSO genes, one row per gene, named by Ensembl ID as in the paper.
# Rows are in Ensembl ID order; they are not clustered.
is_lasso_gene <- gene_table$symbol %in% lasso_six_genes
lasso_tpm <- training$expression[is_lasso_gene, ]
rownames(lasso_tpm) <- gene_table$EQTLgene[is_lasso_gene]
lasso_tpm <- lasso_tpm[order(rownames(lasso_tpm)), ]
colnames(lasso_tpm) <- participants$ID

# Step 3. Z-score each gene across all participants (mean 0, SD 1 per row).
lasso_z <- t(scale(t(lasso_tpm)))

# Step 4. Two-sided Wilcoxon rank-sum test of each gene's TPM, CVD against no CVD.
# The P value is written to the left of each row.
gene_p <- rep(NA, nrow(lasso_tpm))
for (i in 1:nrow(lasso_tpm)) {
  gene_p[i] <- wilcox.test(lasso_tpm[i, participants$has_cvd], lasso_tpm[i, !participants$has_cvd])$p.value
}
names(gene_p) <- rownames(lasso_tpm)
print(signif(gene_p, 3))
row_p_values <- rowAnnotation(pval = anno_text(as.character(signif(gene_p, 3)), gp = gpar(fontsize = 10)))

# Step 5. Clinical values shown above the heat map (from ST3; missing values are drawn grey).
prevent <- suppressWarnings(as.numeric(participants[["PREVENT score: 10-year ASCVD risk"]]))
smoking <- suppressWarnings(as.numeric(participants$Smoking_pk_yr))
age <- participants$age

# Step 6. Colour scales of the continuous annotations.
# Score: blue below 5, white near 5, red to dark red up to 150 (break points as in the paper).
score_colours <- colorRamp2(c(-50, 5, 50, 150), c("blue", "white", "red", "darkred"))
# PREVENT and age: from the lowest value through the median to the highest value.
prevent_colours <- colorRamp2(c(min(prevent, na.rm = TRUE), median(prevent, na.rm = TRUE), max(prevent, na.rm = TRUE)),
                              c("pink", "purple1", "purple4"))
age_colours <- colorRamp2(c(min(age, na.rm = TRUE), median(age, na.rm = TRUE), max(age, na.rm = TRUE)),
                          c("white", "palegreen1", "palegreen3"))
# Smoking: break points at 20 and 40 pack-years.
smoking_colours <- colorRamp2(c(min(smoking, na.rm = TRUE), 20, 40, max(smoking, na.rm = TRUE)),
                              c("white", "goldenrod", "red", "firebrick4"))

# Step 7. Annotation rows above the heat map, in the order of the paper.
top_annotation <- HeatmapAnnotation(
  `CVD status` = cvd_label,
  `CVD prediction value` = participants$score6,
  `Age` = age,
  `Gender` = participants$Sex,
  `PREVENT score` = prevent,
  `Smoking years` = smoking,
  col = list(`CVD status` = c("No" = "#8a0fd5", "Yes" = "#eb871c"),
             `Gender` = c("Male" = "cornflowerblue", "Female" = "salmon"),
             `CVD prediction value` = score_colours,
             `PREVENT score` = prevent_colours,
             `Age` = age_colours,
             `Smoking years` = smoking_colours),
  simple_anno_size = unit(1, "cm"),
  annotation_legend_param = list(
    `CVD prediction value` = list(title = "CardioGuardian Score", at = c(-50, 5, 50, 150),
                                  labels = c("-50", "5", "50", "150")),
    `PREVENT score` = list(title = "PREVENT Score"),
    `Gender` = list(title = "Gender"),
    `Smoking years` = list(title = "Smoking Pack Years"))
)

# Step 8. Heat map: CVD on the left, no CVD on the right; participants clustered within each group
# (ComplexHeatmap default: Euclidean distance, complete linkage); dendrograms are not shown.
heat_map <- Heatmap(
  lasso_z,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  na_col = "grey",
  left_annotation = row_p_values,
  top_annotation = top_annotation,
  column_split = factor(cvd_label, levels = c("Yes", "No")),
  cluster_column_slices = FALSE,
  column_gap = unit(2, "mm"),
  column_title = NULL,
  show_column_names = FALSE,
  row_title = "Adjusted Gene Expression",
  row_title_gp = gpar(fontsize = 12),
  row_names_gp = gpar(fontsize = 12),
  heatmap_legend_param = list(title = "Adjusted Gene Expression", legend_direction = "horizontal")
)

# Step 9. Save, with all legends below the heat map.
pdf(file.path(output_dir, "Figure3G_heatmap_lasso_genes.pdf"), width = 14, height = 8)
draw(heat_map, heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 2, 2, 4), "mm"))
dev.off()
cat("saved Figure3G_heatmap_lasso_genes.pdf in", output_dir, "\n")
