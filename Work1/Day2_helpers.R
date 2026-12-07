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
  labels <- setNames(trimws(proposed), names(proposed))
  blank <- !nzchar(labels)
  labels[blank] <- names(labels)[blank]
  if (anyDuplicated(labels)) stop("Use each proposed group name only once.")
  labels
}

motif_models <- function(motifs, tf_genes) {
  motif_tf <- sub("[.].*$", "", motifs$motif_id)
  rows <- which(motif_tf %in% toupper(tf_genes))
  if (!all(toupper(tf_genes) %in% motif_tf[rows])) {
    stop("Choose TF genes that have models in the supplied motif table.")
  }
  selected <- data.frame(
    gene = tf_genes[match(motif_tf[rows], toupper(tf_genes))],
    motif_id = motifs$motif_id[rows],
    matched_peaks = motifs$matched_peaks[rows]
  )
  selected[order(match(selected$gene, tf_genes), selected$motif_id), ]
}

read_motif_scores <- function(path, motif_ids, tf_genes, cell_ids) {
  if (!file.exists(path)) {
    stop("Place chromvar_scores.rds from the updated Work 1 bundle beside rv2.rds.")
  }
  scores <- readRDS(path)
  if (!all(motif_ids %in% rownames(scores)) ||
      !identical(sub("[.].*$", "", motif_ids), toupper(tf_genes))) {
    stop("Choose one supplied motif ID for each TF, in the same order as tf_genes.")
  }
  stopifnot(!anyDuplicated(colnames(scores)), all(colnames(scores) %in% cell_ids))
  scores[motif_ids, , drop = FALSE]
}

summarise_rna_and_motif <- function(object, genes, tf_genes, scores, named_groups) {
  features <- genes$gene_id[gene_rows(genes, tf_genes)]
  rna <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  rna <- expm1(as.matrix(rna[features, colnames(object), drop = FALSE]))
  scored_groups <- droplevels(named_groups[match(colnames(scores), colnames(object))])
  focus <- levels(scored_groups)
  average <- function(values, groups) {
    unlist(lapply(focus, function(group) rowMeans(values[, groups == group, drop = FALSE])),
           use.names = FALSE)
  }

  data.frame(
    gene = factor(rep(tf_genes, times = length(focus)), levels = tf_genes),
    motif_id = factor(rep(rownames(scores), times = length(focus)), levels = rownames(scores)),
    group = factor(rep(focus, each = length(tf_genes)), levels = focus),
    mean_rna = average(rna, named_groups),
    mean_chromvar_z = average(scores, scored_groups)
  )
}

plot_rna_and_motif <- function(summary) {
  theme <- ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
  rna_plot <- ggplot2::ggplot(summary, ggplot2::aes(group, mean_rna)) +
    ggplot2::geom_col(fill = "#4F2B75", width = 0.68) +
    ggplot2::facet_wrap(~ gene, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Mean normalised RNA") + theme
  motif_plot <- ggplot2::ggplot(summary, ggplot2::aes(group, mean_chromvar_z)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey45") +
    ggplot2::geom_col(fill = "#16736E", width = 0.68) +
    ggplot2::facet_wrap(~ motif_id) +
    ggplot2::labs(x = NULL, y = "Mean chromVAR z-score") + theme
  patchwork::wrap_plots(rna_plot, motif_plot, ncol = 1)
}

plot_motif_features <- function(object, xy, scores, tf_genes, named_groups) {
  scored <- colnames(scores)
  object <- SeuratObject::AddMetaData(object, as.data.frame(t(scores)))
  plots <- Seurat::FeaturePlot(
    object, features = rownames(scores), cells = scored, reduction = "atac_umap",
    pt.size = 0.95, raster = FALSE, combine = FALSE
  )
  positions <- data.frame(x = xy[, 1], y = xy[, 2], group = as.character(named_groups))
  context <- positions[!rownames(positions) %in% scored, , drop = FALSE]
  centres <- aggregate(cbind(x, y) ~ group, positions[scored, ], median)
  for (i in seq_along(plots)) {
    # Give positive and negative deviations equal space around zero.
    limit <- max(abs(scores[i, ]))
    background <- ggplot2::geom_point(
      data = context, ggplot2::aes(x, y), inherit.aes = FALSE,
      colour = "#CCD0D4", size = 0.8
    )
    plots[[i]]$layers <- c(list(background), plots[[i]]$layers)
    plots[[i]] <- suppressMessages(plots[[i]] +
      ggplot2::scale_x_continuous() + ggplot2::scale_y_continuous() +
      ggplot2::scale_colour_gradient2(
        low = "#24578F", mid = "#FBF7EC", high = "#A03727",
        midpoint = 0, limits = c(-limit, limit), name = "chromVAR z-score"
      )) +
      ggrepel::geom_label_repel(
        data = centres, ggplot2::aes(x, y, label = group), inherit.aes = FALSE,
        seed = 304, size = 3, colour = "#303D47", fill = "white", max.overlaps = Inf
      ) +
      square_umap(xy) +
      ggplot2::labs(title = tf_genes[i], subtitle = rownames(scores)[i],
                    x = "ATAC UMAP 1", y = "ATAC UMAP 2") +
      ggplot2::theme(legend.position = "bottom")
  }
  patchwork::wrap_plots(plots, ncol = 2) +
    patchwork::plot_annotation(caption = "Grey dots show other nuclei on the ATAC UMAP.")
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
