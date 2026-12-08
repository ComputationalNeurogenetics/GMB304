# Supplied plot formatting for Day 1 QC.
# Put each nucleus on the QC scale, with vertical jitter to reveal overlapping points.
plot_qc_pair <- function(values, selected, cutoffs, label, log_scale = FALSE,
                         cohort_names = c("All called nuclei", "Work 1 nuclei"),
                         mark_removed = FALSE) {
  saved <- par(mar = c(3.7, 1.5, 2.1, 1.2), mgp = c(2.25, 0.65, 0))
  on.exit(par(saved))

  if (log_scale) {
    values <- log10(values)
    cutoffs <- log10(cutoffs)
  }
  cohorts <- list(rep(TRUE, length(values)), selected)
  colours <- c("#4B687A", "#08776E")
  point_colours <- as.list(adjustcolor(colours, alpha.f = 0.25))
  removed_colour <- "#A74427"
  if (mark_removed) {
    point_colours[[2]] <- adjustcolor(colours[2], alpha.f = 0.45)
    point_colours[[1]] <- ifelse(selected, point_colours[[2]], removed_colour)
  }
  vertical <- jitter(rep(0.72, length(values)), amount = 0.23)
  limits <- range(values, cutoffs)

  for (i in seq_along(cohorts)) {
    show <- cohorts[[i]]
    x <- values[show]
    colour <- colours[i]
    plot(limits, c(0.32, 1.58), type = "n", xlim = limits, ylim = c(0.32, 1.58),
         yaxt = "n", xaxt = if (log_scale) "n" else "s", bty = "n",
         xlab = label, ylab = "",
         main = paste0(cohort_names[i], " (", format(length(x), big.mark = ","), ")"))
    if (log_scale) axis(1, at = 2:5, labels = c("100", "1k", "10k", "100k"))
    points(x, vertical[show], col = point_colours[[i]], pch = 16, cex = 0.5)
    boxplot(x, at = 1.26, horizontal = TRUE, add = TRUE, axes = FALSE, outline = FALSE,
            boxwex = 0.19, col = adjustcolor(colour, alpha.f = 0.16), border = colour,
            whisklty = 1, medlwd = 1.5)
    abline(v = cutoffs, lty = 2, lwd = 1.5, col = "#955417")
    if (mark_removed && i == 1) {
      legend("topright", legend = c("Kept", "Removed"), col = c(colours[2], removed_colour),
             pch = 16, horiz = TRUE, bg = "white", box.col = "white", cex = 0.8)
    }
  }
}
