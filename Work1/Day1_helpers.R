# Supplied plot formatting for Day 1 QC.
# Put each nucleus on the QC scale, with vertical jitter to reveal overlapping points.
plot_qc_pair <- function(values, in_work1, cutoffs, label, log_scale = FALSE) {
  saved <- par(mar = c(3.7, 1.5, 2.1, 1.2), mgp = c(2.25, 0.65, 0))
  on.exit(par(saved))

  if (log_scale) {
    values <- log10(values)
    cutoffs <- log10(cutoffs)
  }
  cohorts <- list("All called nuclei" = values, "Work 1 nuclei" = values[in_work1])
  colours <- c("All called nuclei" = "#4B687A", "Work 1 nuclei" = "#08776E")
  limits <- range(values, cutoffs)

  for (cohort in names(cohorts)) {
    x <- cohorts[[cohort]]
    colour <- colours[cohort]
    plot(limits, c(0.32, 1.58), type = "n", xlim = limits, ylim = c(0.32, 1.58),
         yaxt = "n", xaxt = if (log_scale) "n" else "s", bty = "n",
         xlab = label, ylab = "",
         main = paste0(cohort, " (", format(length(x), big.mark = ","), ")"))
    if (log_scale) axis(1, at = 2:5, labels = c("100", "1k", "10k", "100k"))
    points(x, jitter(rep(0.72, length(x)), amount = 0.23),
           col = adjustcolor(colour, alpha.f = 0.25), pch = 16, cex = 0.5)
    boxplot(x, at = 1.26, horizontal = TRUE, add = TRUE, axes = FALSE, outline = FALSE,
            boxwex = 0.19, col = adjustcolor(colour, alpha.f = 0.16), border = colour,
            whisklty = 1, medlwd = 1.5)
    abline(v = cutoffs, lty = 2, lwd = 1.5, col = "#955417")
  }
}
