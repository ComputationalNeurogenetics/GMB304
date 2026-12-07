# Supplied functions for Day 2. Student choices are in Day2.R.
marker_symbols <- function(results, genes) {
  gene_id <- rownames(results)
  symbol <- genes$symbol[match(gene_id, genes$gene_id)]
  data.frame(symbol = symbol, gene_id = gene_id, results, row.names = NULL)
}

gene_rows <- function(genes, symbols) {
  if (anyDuplicated(symbols)) stop("Enter each gene symbol once.")
  rows <- vapply(symbols, function(symbol) {
    row <- which(genes$symbol == symbol)
    if (length(row) != 1L) stop("Check the mouse gene symbol: ", symbol)
    row
  }, integer(1))
  unname(rows)
}

# Format Seurat's DotPlot and show gene symbols on the axes.
plot_marker_dots <- function(object, genes, symbols, selected) {
  features <- genes$gene_id[gene_rows(genes, symbols)]
  Seurat::DotPlot(object, features = features, idents = selected,
                  cols = c("#B9D6DC", "#19475E"), scale = FALSE,
                  scale.by = "size", scale.min = 0, scale.max = 100, dot.scale = 6) +
    ggplot2::scale_x_discrete(limits = rev(features), labels = setNames(symbols, features)) +
    ggplot2::scale_y_discrete(limits = selected) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = "Gene", y = "Researcher group code",
                  size = "Nuclei with RNA (%)", colour = "Log of mean normalised RNA") +
    ggplot2::guides(
      size = ggplot2::guide_legend(order = 1, title.position = "top"),
      colour = ggplot2::guide_colourbar(order = 2, title.position = "top",
                                       barwidth = grid::unit(1, "in"))
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

# Attach the ATAC coordinates so Seurat can show RNA on the ATAC map.
add_atac_embedding <- function(object, xy) {
  colnames(xy) <- c("ATACUMAP_1", "ATACUMAP_2")
  object[["atac_umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = xy, key = "ATACUMAP_", assay = "RNA"
  )
  object
}

# Use gene symbols, square axes and a shared layout for the RNA panels.
format_gene_maps <- function(gene_maps, map_genes, xy) {
  for (i in seq_along(gene_maps)) {
    gene_maps[[i]] <- gene_maps[[i]] + square_umap(xy) +
      ggplot2::labs(title = map_genes[i], x = "ATAC UMAP 1", y = "ATAC UMAP 2",
                    colour = "Log-normalised RNA") +
      ggplot2::theme(legend.position = "bottom")
  }
  patchwork::wrap_plots(gene_maps, ncol = 2)
}

score_cell_cycle <- function(rna, genes, seed = 304) {
  # Match mouse symbols to Seurat's updated reference lists, ignoring case.
  symbols <- toupper(genes$symbol)
  symbol_ids <- setNames(genes$gene_id, symbols)
  unique_symbol <- nzchar(symbols) & !is.na(symbols) &
    !duplicated(symbols) & !duplicated(symbols, fromLast = TRUE)
  symbol_ids <- symbol_ids[unique_symbol]
  markers <- lapply(Seurat::cc.genes.updated.2019, function(markers) {
    intersect(markers, names(symbol_ids))
  })

  object <- Seurat::CreateSeuratObject(counts = rna)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  scored <- Seurat::CellCycleScoring(
    object, s.features = unname(symbol_ids[markers$s.genes]),
    g2m.features = unname(symbol_ids[markers$g2m.genes]), seed = seed
  )
  scored[[]][colnames(rna), c("S.Score", "G2M.Score", "Phase")]
}

label_groups <- function(proposed) {
  filled <- nzchar(proposed)
  if (anyDuplicated(proposed[filled])) stop("Use each proposed identity only once.")
  codes <- names(proposed)
  labels <- codes
  labels[filled] <- paste(proposed[filled], codes[filled])
  setNames(labels, codes)
}

motif_models <- function(motifs, tf_genes) {
  motif_tf <- sub("[.].*$", "", motifs$motif_id)
  selected <- motifs[motif_tf %in% toupper(tf_genes), ]
  selected$gene <- tf_genes[match(sub("[.].*$", "", selected$motif_id), toupper(tf_genes))]
  if (!all(tf_genes %in% selected$gene)) stop("Choose a TF with a model in the supplied motif table.")
  selected[order(match(selected$gene, tf_genes), selected$motif_id),
           c("gene", names(motifs))]
}

plot_rna_and_motif <- function(rna_by_group, motifs, tf_genes, motif_ids, groups, labels) {
  stopifnot(length(tf_genes) == length(motif_ids), all(motif_ids %in% motifs$motif_id),
            identical(sub("[.].*$", "", motif_ids), toupper(tf_genes)))
  rows <- gene_rows(rna_by_group$genes, tf_genes)
  models <- match(motif_ids, motifs$motif_id)
  for (i in seq_along(tf_genes)) {
    values <- rna_by_group$mean[rows[i], groups]
    z <- unlist(motifs[models[i], groups], use.names = FALSE)
    print(data.frame(group = labels[groups], mean_rna = round(values, 2),
                     mean_chromVAR_z = round(z, 2)), row.names = FALSE)
  }
  d <- expand.grid(gene = tf_genes, group = groups, stringsAsFactors = FALSE)
  d$gene <- factor(d$gene, levels = tf_genes)
  d$group <- factor(d$group, levels = groups, labels = labels[groups])
  d$rna <- as.vector(rna_by_group$mean[rows, groups, drop = FALSE])
  d$z <- as.vector(as.matrix(motifs[models, groups]))
  d$model <- factor(rep(motif_ids, times = length(groups)), levels = motif_ids)
  theme <- ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
  rna_plot <- ggplot2::ggplot(d, ggplot2::aes(group, rna)) +
    ggplot2::geom_col(fill = "#4F2B75", width = 0.68) +
    ggplot2::facet_wrap(~ gene, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Mean normalized RNA") + theme
  motif_plot <- ggplot2::ggplot(d, ggplot2::aes(group, z)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey45") +
    ggplot2::geom_col(fill = "#16736E", width = 0.68) +
    ggplot2::facet_wrap(~ model) +
    ggplot2::labs(x = NULL, y = "Mean chromVAR z-score") + theme
  patchwork::wrap_plots(rna_plot, motif_plot, ncol = 1)
}

# Measure shortest paths through neighbouring RNA profiles from a PRO1 nucleus.
calculate_rna_pseudotime <- function(scores, groups, root_group) {
  ids <- rownames(scores)
  root_candidates <- which(groups == root_group)
  stopifnot(length(root_candidates) > 0L, length(groups) == length(ids))
  root_distances <- as.matrix(dist(scores[root_candidates, , drop = FALSE]))
  root <- ids[root_candidates[which.min(rowMeans(root_distances))]]

  neighbours <- RANN::nn2(scores, k = 21)
  edges <- data.frame(from = rep(ids, times = ncol(neighbours$nn.idx)),
                      to = ids[neighbours$nn.idx],
                      weight = as.vector(neighbours$nn.dists))
  edges <- edges[edges$from != edges$to, ]
  graph <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = ids)
  distance <- drop(igraph::distances(graph, v = root))
  stopifnot(all(is.finite(distance)), max(distance) > 0)
  list(root = root, values = distance[ids] / max(distance))
}

plot_rna_pseudotime <- function(coordinates, pseudotime) {
  d <- data.frame(x = coordinates[, 1], y = coordinates[, 2],
                  order = pseudotime$values[rownames(coordinates)])
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = order), size = 1.15) +
    ggplot2::geom_point(data = d[pseudotime$root, , drop = FALSE], shape = 21, size = 3.4,
                        fill = "white", colour = "#343434", stroke = 0.9) +
    ggplot2::scale_colour_viridis_c(name = "RNA pseudotime", limits = c(0, 1),
                                    breaks = c(0, 0.5, 1)) +
    square_umap(coordinates) +
    ggplot2::labs(title = "RNA pseudotime", x = "RNA UMAP 1", y = "RNA UMAP 2") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
