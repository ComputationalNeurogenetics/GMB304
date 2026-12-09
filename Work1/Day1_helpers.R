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

plot_rna_qc <- function(qc, in_work1, gene_limits, mito_limit) {
  saved <- par(mfrow = c(2, 2))
  on.exit(par(saved))
  plot_qc_pair(qc$detected_genes, in_work1, gene_limits, "Detected genes")
  plot_qc_pair(qc$mt_pct, in_work1, mito_limit, "Mitochondrial RNA (%)")
}

plot_atac_qc <- function(qc, in_work1, fragment_limits, frip_limit) {
  saved <- par(mfrow = c(2, 2))
  on.exit(par(saved))
  plot_qc_pair(qc$fragments_in_peaks, in_work1, fragment_limits,
               "Fragments in peaks (log scale)", log_scale = TRUE)
  plot_qc_pair(qc$frip_pct, in_work1, frip_limit, "Fragments in peaks (%)")
}

plot_trial_filter <- function(genes, keep, min_genes) {
  # Keep the dots in the same position when students change the cutoff.
  set.seed(304)
  saved <- par(mfrow = c(1, 2))
  on.exit(par(saved))
  plot_qc_pair(genes, keep, min_genes, "Detected genes",
               cohort_names = c("Before trial filter", "After trial filter"),
               mark_removed = TRUE)
}

# Display the technical checks and identify the component most associated with depth.
show_depth_checks <- function(qc, library, lsi, rna_pcs, atac_map, rna_map) {
  saved <- par(mfrow = c(1, 2))
  on.exit(par(saved))
  library_colours <- c(E12_R1_3 = "#386789", E12_R1_4 = "#C46D39")
  point_colours <- library_colours[library]

  atac_depth <- log10(qc$fragments)
  rna_depth <- log10(qc$molecules)
  atac_depth_rho <- cor(lsi, atac_depth, method = "spearman")[, 1]
  rna_depth_rho <- cor(rna_pcs, rna_depth, method = "spearman")[, 1]
  atac_axis <- which.max(abs(atac_depth_rho))
  rna_axis <- which.max(abs(rna_depth_rho))
  depth_checks <- c(atac_depth_rho[atac_axis], rna_depth_rho[rna_axis])
  print(round(depth_checks, 2))

  plot(atac_depth, lsi[, atac_axis], col = point_colours, pch = 16, cex = 0.55,
       main = "ATAC depth and component score", xlab = "log10 ATAC fragments",
       ylab = colnames(lsi)[atac_axis])
  plot(rna_depth, rna_pcs[, rna_axis], col = point_colours, pch = 16, cex = 0.55,
       main = "RNA depth and component score", xlab = "log10 RNA molecules",
       ylab = colnames(rna_pcs)[rna_axis])

  # Darker dots represent higher values.
  quartile <- function(x) ceiling(4 * rank(x) / length(x))
  qc_colours <- c("#BFD6E8", "#78B0D3", "#3485B7", "#003B70")
  par(mfrow = c(2, 3))
  draw_dot_map(atac_map, qc_colours[quartile(qc$fragments)], "ATAC fragments")
  draw_dot_map(atac_map, qc_colours[quartile(qc$frip_pct)], "ATAC FRiP")
  draw_dot_map(atac_map, point_colours, "ATAC by library")
  draw_dot_map(rna_map, qc_colours[quartile(qc$molecules)], "RNA molecules")
  draw_dot_map(rna_map, qc_colours[quartile(qc$mito_pct)], "Mitochondrial RNA")
  draw_dot_map(rna_map, point_colours, "RNA by library")
  list(atac = atac_axis, rna = rna_axis)
}
