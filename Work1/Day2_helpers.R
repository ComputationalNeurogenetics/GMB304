# Supplied functions for Day 2. Student choices are in Day2.Rmd.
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

# Show RNA on the ATAC UMAP with Seurat's FeaturePlot.
plot_marker_rna <- function(object, genes, symbols, xy) {
  features <- genes$gene_id[gene_rows(genes, symbols)]
  gene_maps <- Seurat::FeaturePlot(object, features = features,
                                  reduction = "atac_umap", cols = c("grey85", "#502371"),
                                  order = TRUE, pt.size = 0.9, combine = FALSE)
  format_gene_maps(gene_maps, symbols, xy)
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
  # NeuronalFeatureSpace used the progenitor markers from Sheet2 of
  # metadata/Mouse_S_and_G2m_genes_KA.xlsx. Fam64a is now annotated as Pimreg.
  mouse_markers <- list(
    s.genes = c(
      "Atad2", "Ccne2", "Cdc45", "Cdc6", "Cenpu", "Clspn", "Dtl", "E2f8",
      "Exo1", "Fen1", "Gins2", "Gmnn", "Hells", "Mcm4", "Mcm5", "Mcm6",
      "Pcna", "Pola1", "Rad51", "Rad51ap1", "Rrm1", "Rrm2", "Tyms", "Uhrf1",
      "Wdr76"
    ),
    g2m.genes = c(
      "Anln", "Aurka", "Aurkb", "Birc5", "Bub1", "Ccnb2", "Cdc20", "Cdc25c",
      "Cdca2", "Cdca3", "Cdca8", "Cdk1", "Cenpa", "Cenpe", "Cenpf", "Ckap2",
      "Ckap2l", "Cks2", "Dlgap5", "Ect2", "Gtse1", "Hmgb2", "Hmmr", "Kif11",
      "Kif20b", "Kif23", "Kif2c", "Mki67", "Ndc80", "Nek2", "Nuf2", "Nusap1",
      "Pimreg", "Psrc1", "Smc4", "Tacc3", "Top2a", "Tpx2", "Ube2c"
    )
  )
  # Match mouse symbols to the RNA matrix's Ensembl IDs, ignoring case.
  symbols <- toupper(genes$symbol)
  symbol_ids <- setNames(genes$gene_id, symbols)
  unique_symbol <- nzchar(symbols) & !is.na(symbols) &
    !duplicated(symbols) & !duplicated(symbols, fromLast = TRUE)
  symbol_ids <- symbol_ids[unique_symbol]
  markers <- lapply(mouse_markers, function(phase_genes) {
    intersect(toupper(phase_genes), names(symbol_ids))
  })

  object <- Seurat::CreateSeuratObject(counts = rna)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  scored <- Seurat::CellCycleScoring(
    object, s.features = unname(symbol_ids[markers$s.genes]),
    g2m.features = unname(symbol_ids[markers$g2m.genes]), seed = seed
  )
  scored[[]][colnames(rna), c("S.Score", "G2M.Score", "Phase")]
}

cell_cycle_percentages <- function(cycle, groups) {
  phase_counts <- table(group = groups, phase = cycle$Phase)
  round(100 * prop.table(phase_counts, margin = 1), 1)
}

# Map the same nuclei and scores used in the phase table.
plot_cell_cycle <- function(object, cycle, xy) {
  cycle$Phase <- factor(cycle$Phase, c("G1", "S", "G2M"), c("G1", "S", "G2/M"))
  object <- SeuratObject::AddMetaData(object, metadata = cycle)
  scores <- Seurat::FeaturePlot(
    object, features = c("S.Score", "G2M.Score"), reduction = "atac_umap",
    order = TRUE, pt.size = 0.9, raster = FALSE, combine = FALSE
  )
  titles <- c("S-phase score", "G2/M score")
  score_range <- range(c(cycle$S.Score, cycle$G2M.Score, 0))
  for (i in seq_along(scores)) {
    scores[[i]] <- suppressMessages(scores[[i]] + ggplot2::scale_colour_gradient2(
      low = "#365E83", mid = "#E8E9EB", high = "#A33658",
      limits = score_range, midpoint = 0, name = "RNA score"
    )) + ggplot2::labs(title = titles[i])
  }

  phase <- Seurat::DimPlot(
    object, reduction = "atac_umap", group.by = "Phase", order = c("G2/M", "S"),
    cols = c(G1 = "#C4CCD3", S = "#17817E", "G2/M" = "#A33658"),
    pt.size = 0.9, raster = FALSE
  ) + ggplot2::labs(title = "Estimated phase", colour = NULL)

  patchwork::wrap_plots(c(scores, list(phase)), nrow = 1) &
    square_umap(xy) &
    ggplot2::labs(x = "ATAC UMAP 1", y = "ATAC UMAP 2") &
    ggplot2::theme(legend.position = "bottom")
}

name_cell_groups <- function(groups, proposed_labels) {
  labels <- label_groups(proposed_labels)
  factor(labels[as.character(groups)], levels = unname(labels[levels(groups)]))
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

select_motif_scores <- function(object, motif_ids, tf_genes) {
  scores <- SeuratObject::LayerData(object, assay = "chromvar", layer = "data")
  if (!identical(colnames(scores), colnames(object))) {
    stop("Use the updated rv2.rds with chromVAR scores for all retained nuclei, then rerun Block 1.")
  }
  if (!all(motif_ids %in% rownames(scores)) ||
      !identical(sub("[.].*$", "", motif_ids), toupper(tf_genes))) {
    stop("Choose one supplied motif ID for each TF, in the same order as tf_genes.")
  }
  as.matrix(scores[motif_ids, , drop = FALSE])
}

# Map the first selected TF's motif scores on the ATAC UMAP.
plot_motif_feature <- function(object, xy, scores, tf_genes, named_groups) {
  motif_id <- rownames(scores)[1]
  scored <- colnames(scores)
  SeuratObject::DefaultAssay(object) <- "chromvar"
  plot <- Seurat::FeaturePlot(
    object, features = motif_id, cells = scored, reduction = "atac_umap",
    pt.size = 0.95, raster = FALSE, combine = FALSE
  )[[1]]

  positions <- data.frame(x = xy[, 1], y = xy[, 2], group = as.character(named_groups))
  centres <- aggregate(cbind(x, y) ~ group, positions[scored, ], median)

  # Give positive and negative deviations equal space around zero.
  limit <- max(abs(scores[1, ]))
  plot <- suppressMessages(plot +
    ggplot2::scale_x_continuous() + ggplot2::scale_y_continuous() +
    ggplot2::scale_colour_gradient2(
      low = "#24578F", mid = "#FBF7EC", high = "#A03727",
      midpoint = 0, limits = c(-limit, limit), name = "chromVAR z-score"
    ))
  plot + ggrepel::geom_label_repel(
    data = centres, ggplot2::aes(x, y, label = group), inherit.aes = FALSE,
    seed = 304, size = 3, colour = "#303D47", fill = "white", max.overlaps = Inf
  ) + square_umap(xy) +
    ggplot2::labs(title = tf_genes[1], subtitle = motif_id,
                  x = "ATAC UMAP 1", y = "ATAC UMAP 2") +
    ggplot2::theme(legend.position = "bottom")
}

# Summarise the signed z-scores for each of the groups.
plot_motif_dots <- function(scores, tf_genes, named_groups, nucleus_ids) {
  scored_groups <- droplevels(named_groups[match(colnames(scores), nucleus_ids)])
  groups <- levels(scored_groups)
  points <- do.call(rbind, lapply(groups, function(group) {
    group_scores <- scores[, scored_groups == group, drop = FALSE]
    data.frame(group = group, tf = tf_genes,
               mean_z = rowMeans(group_scores),
               positive_pct = 100 * rowMeans(group_scores > 0),
               row.names = NULL)
  }))
  points$group <- factor(points$group, levels = groups)
  points$tf <- factor(points$tf, levels = rev(tf_genes))
  limit <- max(abs(points$mean_z))

  ggplot2::ggplot(points, ggplot2::aes(group, tf, size = positive_pct, fill = mean_z)) +
    ggplot2::geom_point(shape = 21, colour = "#595959", stroke = 0.35) +
    ggplot2::scale_fill_gradient2(
      low = "#24578F", mid = "#FBF7EC", high = "#A03727",
      midpoint = 0, limits = c(-limit, limit), name = "Mean chromVAR z-score"
    ) +
    ggplot2::scale_size(
      range = c(2.3, 9), limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
      labels = paste0(c(0, 25, 50, 75, 100), "%"), name = "Nuclei with z > 0",
      guide = ggplot2::guide_legend(override.aes = list(fill = "grey65"))
    ) +
    ggplot2::labs(x = "Group", y = "TF motif") +
    ggplot2::theme_minimal(base_size = 12)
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

show_rna_pseudotime <- function(rna, groups, colours, seed) {
  if (!"PRO1" %in% levels(groups)) {
    message("For block 6, enter PRO1 next to your proposed progenitor code in block 5, then rerun.")
    return(invisible(NULL))
  }

  rna_pcs_adjusted <- adjust_for_depth(calculate_rna_pca(rna), colSums(rna))
  rna_map <- make_umap(rna_pcs_adjusted, metric = "euclidean", seed = seed)
  pseudotime <- calculate_rna_pseudotime(rna_pcs_adjusted, groups, "PRO1")

  rna_groups <- draw_label_map(rna_map, groups, colours, "RNA · your proposed identities")
  print(patchwork::wrap_plots(rna_groups, plot_rna_pseudotime(rna_map, pseudotime), ncol = 2))
  medians <- tapply(pseudotime$values, groups, median)
  print(data.frame(group = names(medians), median_pseudotime = round(as.numeric(medians), 2)),
        row.names = FALSE)
  invisible(pseudotime)
}
