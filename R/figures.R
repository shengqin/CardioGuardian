# Plotting function shared by the box plots of Figure 3 (panels A, B, E and F).
# It is a function because four panels are drawn the same way, in two scripts.
#
# Call source("R/config.R") before source("R/figures.R").

suppressMessages(library(ggplot2))
suppressMessages(library(ggsignif))

# Colours of the two groups, as in the paper: orange = CVD, purple = no CVD.
cvd_group_colours <- c(Yes = "#eb871c", No = "#8a0fd5")

# Box plot of a CardioGuardian score by CVD status, with every participant shown as a point.
#   score   = numeric vector, one value per participant
#   has_cvd = logical vector of the same length (TRUE = CVD)
#   title   = panel title
# The bracket shows the P value of the two-sided Wilcoxon rank-sum test.
# The points are spread sideways at random (geom_jitter), so call set.seed() first
# for the same picture every time; the spread changes only the look, not any number.
draw_score_boxplot <- function(score, has_cvd, title) {
  # Step 1. One row per participant; "Yes" (CVD) is drawn on the left.
  plot_data <- data.frame(score = score,
                          CVD = factor(ifelse(has_cvd, "Yes", "No"), levels = c("Yes", "No")))

  # Step 2. Points first, then a half-transparent box on top (outliers are already shown as points).
  ggplot(plot_data, aes(x = CVD, y = score, fill = CVD)) +
    geom_jitter(shape = 21, colour = "black", width = 0.2, height = 0, alpha = 0.9, size = 2) +
    geom_boxplot(colour = "black", outlier.shape = NA, alpha = 0.65) +
    geom_signif(comparisons = list(c("Yes", "No")), test = "wilcox.test",
                test.args = list(alternative = "two.sided", paired = FALSE)) +
    scale_fill_manual(values = cvd_group_colours) +
    labs(title = title, x = "CVD Disease Status", y = "CardioGuardian Score") +
    guides(fill = guide_legend(title = "CVD")) +
    theme_classic() +
    theme(text = element_text(size = 12))
}
