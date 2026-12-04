# Graphical abstract for the CardioGuardian paper.
# iScience format: exactly square, 1200 x 1200 pixels at 300 dpi (= 4 x 4 inches); TIFF, PDF or JPG.
# The picture is a schematic drawn with the grid package. It reads top to bottom:
#   row 1: how the gene weights are built (GWAS risk variants -> artery eQTLs -> 36 weighted genes)
#   row 2: plasma cfRNA -> CardioGuardian score
#   row 3: the score is higher in cardiovascular disease in three cohorts (numbers from the paper)
# No study data are read. The small plots are icons, not data.
# Run from the repository top folder:  Rscript graphical_abstract/graphical_abstract.R

library(grid)

# Step 1. Settings.
# Output folder: CARDIOGUARDIAN_OUTPUT if set, otherwise "results".
output_dir <- Sys.getenv("CARDIOGUARDIAN_OUTPUT", unset = "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
image_size_inches <- 4      # 4 inches x 300 dpi = 1200 pixels
image_resolution <- 300
font_family <- "Arial"      # font requested by the journal
# Seed for the scattered points of the GWAS icon (appearance only).
icon_seed <- 2026

# Colours: orange = CVD and purple = no CVD, as in the paper's figures.
colour_cvd <- "#EE8A1F"
colour_no_cvd <- "#8A12D4"
colour_text <- "#1F2933"
colour_card <- "#F3F5F8"
colour_card_border <- "#C5CCD6"
colour_accent <- "#1F63B5"
colour_grey_points <- "#9AA5B1"

# Results quoted from the paper (Summary).
cohort_titles <- c("Training", "Artery tissue", "Validation")
cohort_sizes <- c("Plasma, n=125", "Carotid, n=41", "Plasma, n=29")
cohort_aucs <- c("AUC 0.61–0.64", "AUC 0.80–0.88", "AUC 0.75")

# Step 2. Small drawing helpers (each is used several times).
# All positions are fractions of the picture: x from left (0) to right (1), y from bottom (0) to top (1).
draw_card <- function(x_centre, y_centre, width, height) {
  grid.roundrect(x = x_centre, y = y_centre, width = width, height = height, r = unit(4, "pt"),
                 gp = gpar(fill = colour_card, col = colour_card_border, lwd = 1))
}
draw_text <- function(label, x, y, size = 12, bold = FALSE, colour = colour_text) {
  font_face <- ifelse(bold, "bold", "plain")
  grid.text(label, x = x, y = y,
            gp = gpar(fontsize = size, fontface = font_face, col = colour, fontfamily = font_family))
}
draw_arrow <- function(x_from, y_from, x_to, y_to) {
  grid.segments(x0 = x_from, y0 = y_from, x1 = x_to, y1 = y_to,
                arrow = arrow(length = unit(5, "pt"), type = "closed"),
                gp = gpar(col = colour_text, fill = colour_text, lwd = 2))
}
# One box of a box plot icon: a filled box with a median line and whiskers.
draw_box <- function(x_centre, y_bottom, y_top, half_width, fill_colour) {
  box_height <- y_top - y_bottom
  grid.segments(x0 = x_centre, y0 = y_bottom - 0.25 * box_height, x1 = x_centre, y1 = y_top + 0.25 * box_height,
                gp = gpar(col = colour_text, lwd = 1))
  grid.rect(x = x_centre, y = (y_bottom + y_top) / 2, width = 2 * half_width, height = box_height,
            gp = gpar(fill = fill_colour, col = colour_text, lwd = 1))
  grid.segments(x0 = x_centre - half_width, y0 = (y_bottom + y_top) / 2,
                x1 = x_centre + half_width, y1 = (y_bottom + y_top) / 2,
                gp = gpar(col = colour_text, lwd = 1.5))
}

# Step 3. The whole picture as one function, so the same drawing is written to each file type.
draw_graphical_abstract <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))

  # Column centres shared by row 1 and row 3.
  column_x <- c(0.17, 0.50, 0.83)
  card_width <- 0.29

  # ---- Row 1: how the gene weights are built ----
  row1_icon_y <- 0.895
  row1_icon_height <- 0.17
  for (x_centre in column_x) {
    draw_card(x_centre, row1_icon_y, card_width, row1_icon_height)
  }
  draw_arrow(column_x[1] + card_width / 2 + 0.005, row1_icon_y, column_x[2] - card_width / 2 - 0.005, row1_icon_y)
  draw_arrow(column_x[2] + card_width / 2 + 0.005, row1_icon_y, column_x[3] - card_width / 2 - 0.005, row1_icon_y)

  # Icon 1: GWAS (a small Manhattan plot; orange points are the risk variants above the threshold).
  set.seed(icon_seed)
  n_points <- 70
  point_x <- column_x[1] - 0.115 + 0.23 * runif(n_points)
  point_y <- row1_icon_y - 0.07 + 0.055 * rbeta(n_points, 1, 3)
  grid.points(x = unit(point_x, "npc"), y = unit(point_y, "npc"), pch = 16, size = unit(2.2, "pt"),
              gp = gpar(col = colour_grey_points))
  peak_x <- column_x[1] + c(-0.075, -0.07, -0.01, -0.005, 0.0, 0.07, 0.075)
  peak_y <- row1_icon_y + c(0.015, 0.045, 0.005, 0.035, 0.062, 0.01, 0.04)
  grid.points(x = unit(peak_x, "npc"), y = unit(peak_y, "npc"), pch = 16, size = unit(3.2, "pt"),
              gp = gpar(col = colour_cvd))
  grid.segments(x0 = column_x[1] - 0.118, y0 = row1_icon_y - 0.008, x1 = column_x[1] + 0.118, y1 = row1_icon_y - 0.008,
                gp = gpar(col = colour_text, lty = "dashed", lwd = 0.8))

  # Icon 2: eQTL (expression of a gene rises with the number of risk alleles: 0, 1, 2).
  eqtl_x <- column_x[2] + c(-0.075, 0, 0.075)
  eqtl_bottom <- row1_icon_y + c(-0.055, -0.03, -0.005)
  for (i in 1:3) {
    draw_box(eqtl_x[i], eqtl_bottom[i], eqtl_bottom[i] + 0.04, 0.026, colour_accent)
  }

  # Icon 3: weighted genes (one bar per gene; bar length = weight, to the left when negative).
  bar_lengths <- c(0.085, -0.04, 0.06, 0.03, -0.065, 0.045)
  bar_y <- row1_icon_y + seq(0.058, -0.058, length.out = length(bar_lengths))
  grid.segments(x0 = column_x[3], y0 = row1_icon_y - 0.072, x1 = column_x[3], y1 = row1_icon_y + 0.072,
                gp = gpar(col = colour_text, lwd = 1))
  for (i in 1:length(bar_lengths)) {
    grid.rect(x = column_x[3] + bar_lengths[i] / 2, y = bar_y[i], width = abs(bar_lengths[i]), height = 0.016,
              gp = gpar(fill = colour_accent, col = NA))
  }

  # Labels of row 1.
  draw_text("GWAS risk", column_x[1], 0.782)
  draw_text("variants", column_x[1], 0.742)
  draw_text("Artery", column_x[2], 0.782)
  draw_text("eQTLs", column_x[2], 0.742)
  draw_text("36 weighted", column_x[3], 0.782)
  draw_text("genes", column_x[3], 0.742)

  # ---- Row 2: plasma cfRNA -> CardioGuardian score ----
  row2_y <- 0.60
  # Arrow from the weighted genes down to the score.
  draw_arrow(column_x[3], 0.712, column_x[3] - 0.05, row2_y + 0.078)

  # Blood tube icon: a tube with a cap; the lower part is filled.
  tube_x <- 0.075
  grid.roundrect(x = tube_x, y = row2_y - 0.005, width = 0.05, height = 0.13, r = unit(5, "pt"),
                 gp = gpar(fill = "white", col = colour_text, lwd = 1.2))
  grid.roundrect(x = tube_x, y = row2_y - 0.03, width = 0.05, height = 0.08, r = unit(5, "pt"),
                 gp = gpar(fill = "#C0392B", col = colour_text, lwd = 1.2))
  grid.rect(x = tube_x, y = row2_y + 0.068, width = 0.064, height = 0.022,
            gp = gpar(fill = colour_text, col = colour_text))
  draw_text("Plasma", 0.215, row2_y + 0.022)
  draw_text("cfRNA", 0.215, row2_y - 0.02)
  draw_arrow(0.305, row2_y, 0.385, row2_y)

  # The score.
  grid.roundrect(x = 0.69, y = row2_y, width = 0.58, height = 0.145, r = unit(6, "pt"),
                 gp = gpar(fill = colour_accent, col = NA))
  draw_text("CardioGuardian score", 0.69, row2_y + 0.03, size = 14, bold = TRUE, colour = "white")
  draw_text("Σ expression × weight", 0.69, row2_y - 0.032, size = 12, colour = "white")

  # ---- Row 3: the score is higher in cardiovascular disease ----
  draw_arrow(0.50, row2_y - 0.082, 0.50, 0.468)
  draw_text("Higher in cardiovascular disease", 0.50, 0.432, size = 12, bold = TRUE)
  row3_icon_y <- 0.30
  for (i in 1:3) {
    x_centre <- column_x[i]
    draw_card(x_centre, row3_icon_y, card_width, 0.19)
    draw_text(cohort_titles[i], x_centre, row3_icon_y + 0.062, size = 12, bold = TRUE)
    # Box plot icon: purple = no CVD (lower), orange = CVD (higher).
    draw_box(x_centre - 0.045, row3_icon_y - 0.065, row3_icon_y - 0.03, 0.028, colour_no_cvd)
    draw_box(x_centre + 0.045, row3_icon_y - 0.04, row3_icon_y - 0.002, 0.028, colour_cvd)
    draw_text(cohort_sizes[i], x_centre, 0.163)
    draw_text(cohort_aucs[i], x_centre, 0.121)
  }

  # Colour key for the box plot icons.
  grid.rect(x = 0.32, y = 0.045, width = 0.03, height = 0.026, gp = gpar(fill = colour_no_cvd, col = colour_text, lwd = 1))
  draw_text("No CVD", 0.435, 0.045)
  grid.rect(x = 0.59, y = 0.045, width = 0.03, height = 0.026, gp = gpar(fill = colour_cvd, col = colour_text, lwd = 1))
  draw_text("CVD", 0.665, 0.045)
}

# Step 4. Write the three file types accepted by the journal.
image_pixels <- image_size_inches * image_resolution

cairo_pdf(file.path(output_dir, "GraphicalAbstract.pdf"), width = image_size_inches, height = image_size_inches)
draw_graphical_abstract()
dev.off()

# LZW compression keeps the TIFF small without losing quality.
tiff(file.path(output_dir, "GraphicalAbstract.tif"), width = image_pixels, height = image_pixels,
     res = image_resolution, compression = "lzw", type = "cairo")
draw_graphical_abstract()
dev.off()

jpeg(file.path(output_dir, "GraphicalAbstract.jpg"), width = image_pixels, height = image_pixels,
     res = image_resolution, quality = 95, type = "cairo")
draw_graphical_abstract()
dev.off()

cat("saved GraphicalAbstract.pdf, .tif and .jpg in", output_dir, "\n")
