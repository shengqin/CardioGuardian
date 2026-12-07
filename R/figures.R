# Plotting function shared by the box plots of Figure 3 (panels A, B, E and F).
# It is a function because four panels are drawn the same way, in two scripts.
#
# Call source("R/config.R") before source("R/figures.R").

suppressMessages(library(ggplot2))
suppressMessages(library(ggsignif))

# Colours of the two groups, as in the paper: orange = CVD, purple = no CVD.
# The purple was measured from the published Figure 3 (the original plotting code used "#8a0fd5",
# and the panels were recoloured when the figure was assembled).
cvd_group_colours <- c(Yes = "#eb871c", No = "#78489D")

# Box plot of a CardioGuardian score by CVD status, with every participant shown as a point.
#   score     = numeric vector, one value per participant
#   has_cvd   = logical vector of the same length (TRUE = CVD)
#   title     = panel title
#   base_size = font size in points of the axis titles (the other text is scaled from it)
# The bracket shows the P value of the two-sided Wilcoxon rank-sum test.
# The points are spread sideways at random (geom_jitter), so call set.seed() first
# for the same picture every time; the spread changes only the look, not any number.
# Style as in the paper: bold Arial text, no legend (the x axis names the groups).
draw_score_boxplot <- function(score, has_cvd, title, base_size = 12) {
  # Step 1. One row per participant; "Yes" (CVD) is drawn on the left.
  plot_data <- data.frame(score = score,
                          CVD = factor(ifelse(has_cvd, "Yes", "No"), levels = c("Yes", "No")))

  # Step 2. A half-transparent box (outliers are not drawn by the box, because every
  # participant is drawn as a point), then the points on top.
  ggplot(plot_data, aes(x = CVD, y = score)) +
    geom_boxplot(aes(fill = CVD), colour = "black", outlier.shape = NA, alpha = 0.65, linewidth = 0.6) +
    geom_jitter(aes(colour = CVD), shape = 16, width = 0.2, height = 0, alpha = 0.9, size = 2.2) +
    geom_signif(comparisons = list(c("Yes", "No")), test = "wilcox.test",
                test.args = list(alternative = "two.sided", paired = FALSE),
                textsize = base_size / ggplot2::.pt, family = "Arial", fontface = "bold") +
    scale_fill_manual(values = cvd_group_colours) +
    scale_colour_manual(values = cvd_group_colours) +
    labs(title = title, x = "CVD Disease Status", y = "CardioGuardian Score") +
    theme_classic(base_size = base_size, base_family = "Arial") +
    theme(text = element_text(face = "bold", colour = "black"),
          axis.text = element_text(face = "bold", colour = "black", size = rel(1)),
          plot.title = element_text(face = "bold", hjust = 0.5, size = rel(1)),
          legend.position = "none")
}
