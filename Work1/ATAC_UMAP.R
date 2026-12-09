# Supplied functions for the Work 1 component, map and clustering exercises.
make_umap <- function(scores, metric, seed, neighbours = 30, min_dist = 0.3) {
  # Reset the seed for every map so running earlier chunks again gives the same layout.
  set.seed(seed)
  coordinates <- uwot::umap(scores, n_neighbors = neighbours, min_dist = min_dist,
                            metric = metric, n_threads = 1, n_sgd_threads = 1)
  rownames(coordinates) <- rownames(scores)
  colnames(coordinates) <- c("UMAP 1", "UMAP 2")
  coordinates
}

adjust_for_depth <- function(scores, molecules_or_fragments) {
  stopifnot(nrow(scores) == length(molecules_or_fragments),
            all(is.finite(molecules_or_fragments) & molecules_or_fragments > 0))
  log_depth <- log10(molecules_or_fragments)
  residuals(lm(scores ~ log_depth))
}

calculate_atac_lsi <- function(counts) {
  # Use the detected peaks as presence/absence measurements for LSI.
  peaks <- counts
  peaks@x[] <- 1
  peaks <- peaks[Matrix::rowSums(peaks) > 0, , drop = FALSE]
  atac <- Seurat::CreateSeuratObject(counts = peaks, assay = "ATAC")
  atac <- Signac::RunTFIDF(atac, method = 3, verbose = FALSE)
  atac <- Signac::FindTopFeatures(atac, min.cutoff = "q0", verbose = FALSE)
  set.seed(2020)
  atac <- Signac::RunSVD(atac, n = 60, reduction.name = "lsi", reduction.key = "LSI_",
                        verbose = FALSE)
  Seurat::Embeddings(atac, "lsi")[, 2:13, drop = FALSE]
}

make_atac_umap <- function(scores, seed = 42L) {
  make_umap(scores, metric = "euclidean", seed = seed, neighbours = 14, min_dist = 0.15)
}

# Use the same depth-adjusted ATAC map on both days.
atac_depth_umap <- function(lsi, fragments, seed = 42L) {
  stopifnot(ncol(lsi) == 12L)
  scores <- adjust_for_depth(lsi, fragments)
  list(scores = scores, coordinates = make_atac_umap(scores, seed = seed))
}

calculate_rna_pca <- function(counts, n_components = 20) {
  rna <- Seurat::CreateSeuratObject(counts = counts)
  rna <- Seurat::NormalizeData(rna, scale.factor = 10000, verbose = FALSE)
  rna <- Seurat::FindVariableFeatures(rna, selection.method = "vst", nfeatures = 2000,
                                      verbose = FALSE)
  features <- Seurat::VariableFeatures(rna)
  rna <- Seurat::ScaleData(rna, features = features, verbose = FALSE)
  rna <- Seurat::RunPCA(rna, features = features, npcs = 50, seed.use = 304, verbose = FALSE)
  Seurat::Embeddings(rna, "pca")[, seq_len(n_components), drop = FALSE]
}

# A higher standard deviation means the PC captures more variation.
plot_rna_elbow <- function(scores) {
  saved <- par(mar = c(4, 4.5, 1.1, 1), mgp = c(2.4, 0.75, 0))
  on.exit(par(saved))
  plot(seq_len(ncol(scores)), apply(scores, 2, sd), type = "b", pch = 16, cex = 0.7,
       col = "#386789", xlab = "RNA principal component", ylab = "Standard deviation", las = 1)
}

# Use one nucleus to show how two component scores become two plot coordinates.
plot_first_rna_components <- function(scores) {
  example <- 1L
  saved <- par(mar = c(4, 4.5, 1.1, 1), mgp = c(2.4, 0.75, 0))
  on.exit(par(saved))
  plot(scores[, 1:2], pch = 16, cex = 0.58, col = "#70848F",
       xlab = "PC1 score", ylab = "PC2 score", las = 1)
  limits <- par("usr")
  x <- scores[example, 1]
  y <- scores[example, 2]
  segments(c(x, limits[1]), c(limits[3], y), x, y, lty = 3, lwd = 1.5, col = "#A84415")
  points(x, y, pch = 21,
         bg = "#C8541B", col = "white", cex = 1.7)
}

# The graph uses measured component coordinates. Unit length gives cosine neighbours for ATAC.
cluster_components <- function(scores, metric) {
  if (metric == "cosine") scores <- scores / sqrt(rowSums(scores^2))
  graph <- Seurat::FindNeighbors(scores, k.param = 20, nn.method = "rann", verbose = FALSE)
  fits <- Seurat::FindClusters(graph$snn, resolution = 0.6, algorithm = 1,
                               random.seed = 42, verbose = FALSE)
  factor(fits[rownames(scores), 1])
}

cluster_palette <- function(labels) {
  setNames(hcl.colors(nlevels(labels), "Dark 3"), levels(labels))
}

# Pad the shorter axis so a square map can keep equal x and y units.
square_umap <- function(coordinates) {
  ranges <- apply(coordinates, 2, range)
  middle <- colMeans(ranges)
  half_span <- 0.55 * max(ranges[2, ] - ranges[1, ])
  ggplot2::coord_equal(xlim = middle[1] + c(-half_span, half_span),
                       ylim = middle[2] + c(-half_span, half_span),
                       expand = FALSE, default = TRUE)
}

draw_dot_map <- function(coordinates, colour, title) {
  saved <- par(pty = "s")
  on.exit(par(saved))
  plot(coordinates, col = colour, pch = 16, cex = 0.55, asp = 1, main = title,
       xlab = "UMAP 1", ylab = "UMAP 2")
}

draw_label_map <- function(coordinates, labels, colours, title) {
  dots <- data.frame(x = coordinates[, 1], y = coordinates[, 2], label = as.character(labels))
  centres <- aggregate(cbind(x, y) ~ label, data = dots, FUN = median)

  ggplot2::ggplot(dots, ggplot2::aes(x, y, colour = label)) +
    ggplot2::geom_point(size = 1, alpha = 0.8) +
    ggrepel::geom_label_repel(data = centres, ggplot2::aes(label = label),
                             seed = 304, size = 3, fontface = "bold", max.overlaps = Inf,
                             min.segment.length = 0, fill = "white") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    square_umap(coordinates) +
    ggplot2::labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
