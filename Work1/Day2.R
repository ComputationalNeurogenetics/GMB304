# GMB-304 / Work 1 / Day 2
# Open the extracted Work1_multiome folder in your R notebook.
# Run one numbered block at a time, following the coursebook.

# 1. Start with the coded groups ----
library(Matrix)
source("ATAC_UMAP.R")
source("Day2_helpers.R")

# Use the same UMAP seeds on both days to reproduce the course maps.
atac_umap_seed <- 42L
rna_umap_seed <- 304L

rv2 <- readRDS("rv2.rds")
cells <- rv2$cells
groups <- cells$group_code
group_ids <- levels(groups)
group_colours <- setNames(hcl.colors(length(group_ids), "Dark 3"), group_ids)
arc <- read.delim("atac_qc.tsv", row.names = "nucleus_id")
stopifnot(identical(colnames(rv2$rna), rownames(cells)),
          identical(colnames(rv2$atac), rownames(cells)),
          identical(rownames(rv2$rna), rv2$genes$gene_id),
          setequal(rownames(arc), rownames(cells)))
lsi <- calculate_atac_lsi(rv2$atac)
xy <- atac_depth_umap(
  lsi, arc[rownames(cells), "atac_fragments"], seed = atac_umap_seed
)$coordinates
print(table(groups))
print(draw_label_map(xy, groups, group_colours, "Day 1 ATAC map · coded groups"))

# 2. Identify four broad groups ----
rna <- rv2$rna
rna_seurat <- Seurat::CreateSeuratObject(counts = rna)
rna_seurat <- Seurat::NormalizeData(rna_seurat, scale.factor = 10000, verbose = FALSE)
SeuratObject::Idents(rna_seurat) <- groups
rna_seurat <- add_atac_embedding(rna_seurat, xy)

marker_genes <- c("Fabp7", "Dcx")   # Add gene symbols from the Block 2 table.
print(plot_marker_dots(rna_seurat, rv2$genes, marker_genes, group_ids))

# 3. Compare RNA expression with FindMarkers ----
ident.1 <- "g1"    # The group you want to find positive markers for.
ident.2 <- NULL    # NULL compares with all other nuclei. Try another code in quotes.
markers <- Seurat::FindMarkers(rna_seurat, ident.1 = ident.1, ident.2 = ident.2,
                               test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
                               only.pos = TRUE, verbose = FALSE)
print(head(marker_symbols(markers, rv2$genes), 10), row.names = FALSE)

# 4. Compare groups within one family ----
family <- group_ids                # Replace with codes for one family, e.g. c("g1", "g2").
subtype_genes <- c("Fabp7", "Dcx")  # Replace with the candidate genes for your family.
focus <- family[1]                 # Or enter a different code from the family.
comparison <- setdiff(family, focus)
within_family <- Seurat::FindMarkers(rna_seurat, ident.1 = focus, ident.2 = comparison,
                                     test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
                                     only.pos = TRUE, verbose = FALSE)
print(head(marker_symbols(within_family, rv2$genes), 8), row.names = FALSE)
print(plot_marker_dots(rna_seurat, rv2$genes, subtype_genes, family))

# For the early PRO and CO groups, check cell-cycle signatures across many genes.
cycle <- score_cell_cycle(rna, rv2$genes)
phase_counts <- table(group = groups, phase = cycle$Phase)
phase_pct <- round(100 * prop.table(phase_counts, margin = 1), 1)
print(phase_pct[family, , drop = FALSE])

# Edit this list of gene symbols, then run Seurat's FeaturePlot below.
map_genes <- c("Fabp7", "Dcx")
map_features <- rv2$genes$gene_id[gene_rows(rv2$genes, map_genes)]
gene_maps <- Seurat::FeaturePlot(rna_seurat, features = map_features,
                                 reduction = "atac_umap", cols = c("grey85", "#502371"),
                                 order = TRUE, pt.size = 0.9, combine = FALSE)
print(format_gene_maps(gene_maps, map_genes, xy))

# 5. Put your proposed names on the map ----
# Edit the text between the quotes after each code. Leave uncertain entries empty.
proposed_labels <- c(
  g1 = "",
  g2 = "",
  g3 = "",
  g4 = "",
  g5 = "",
  g6 = "",
  g7 = "",
  g8 = "",
  g9 = "",
  g10 = "",
  g11 = "",
  g12 = "",
  g13 = "",
  g14 = ""
)
# Use these names to group nuclei in the following blocks.
group_labels <- label_groups(proposed_labels)
named_groups <- factor(group_labels[as.character(groups)],
                       levels = unname(group_labels[group_ids]))
named_colours <- setNames(group_colours, levels(named_groups))
print(data.frame(code = group_ids, group = levels(named_groups),
                 nuclei = as.integer(table(named_groups))), row.names = FALSE)
print(draw_label_map(xy, named_groups, named_colours, "ATAC · your proposed identities"))

# 6. Follow changes in RNA along the lineage ----
if (!"PRO1" %in% levels(named_groups)) {
  message("For block 6, enter PRO1 next to your proposed progenitor code in block 5, then rerun.")
} else {
  rna_pcs_adjusted <- adjust_for_depth(calculate_rna_pca(rna), colSums(rna))
  rna_map <- make_umap(rna_pcs_adjusted, metric = "euclidean", seed = rna_umap_seed)
  pseudotime <- calculate_rna_pseudotime(rna_pcs_adjusted, named_groups, "PRO1")

  rna_groups <- draw_label_map(rna_map, named_groups, named_colours, "RNA · your proposed identities")
  print(patchwork::wrap_plots(rna_groups, plot_rna_pseudotime(rna_map, pseudotime), ncol = 2))
  medians <- tapply(pseudotime$values, named_groups, median)
  print(data.frame(group = names(medians), median_pseudotime = round(as.numeric(medians), 2)),
        row.names = FALSE)
}

# 7. Read the ATAC evidence near the branch point ----
tf_genes <- c("Tal1", "Vsx2")  # Try another TF after this comparison.
models <- motif_models(rv2$motif_means, tf_genes)
print(models, row.names = FALSE)

motif_ids <- models$motif_id[!duplicated(models$gene)]  # One motif model per TF.
scores <- read_motif_scores(
  "chromvar_scores.rds", motif_ids, tf_genes, colnames(rna_seurat)
)

tf_summary <- summarise_rna_and_motif(rna_seurat, rv2$genes, tf_genes, scores, named_groups)
print(transform(tf_summary, mean_rna = round(mean_rna, 2),
                mean_chromvar_z = round(mean_chromvar_z, 2)), row.names = FALSE)
print(plot_rna_and_motif(tf_summary))
print(plot_motif_features(rna_seurat, xy, scores, tf_genes, named_groups))

# 8. Discuss how the GA and GL groups form ----
# Use the coursebook and ATAC map for this discussion.
