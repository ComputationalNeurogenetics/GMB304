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
names_for_map <- label_groups(proposed_labels)
print(data.frame(code = group_ids, proposal = unname(proposed_labels),
                 nuclei = as.integer(table(groups))), row.names = FALSE)
print(draw_label_map(xy, names_for_map[as.character(groups)],
                     setNames(group_colours, names_for_map), "ATAC · your proposed identities"))

# 6. Follow changes in RNA along the lineage ----
root_group <- names(proposed_labels)[proposed_labels == "PRO1"]
if (length(root_group) == 0L) {
  message("For block 6, enter PRO1 next to your proposed progenitor code in block 5, then rerun.")
} else {
  rna_pcs_adjusted <- adjust_for_depth(calculate_rna_pca(rna), colSums(rna))
  rna_map <- make_umap(rna_pcs_adjusted, metric = "euclidean", seed = rna_umap_seed)
  pseudotime <- calculate_rna_pseudotime(rna_pcs_adjusted, groups, root_group)

  rna_groups <- draw_label_map(rna_map, names_for_map[as.character(groups)],
                               setNames(group_colours, names_for_map), "RNA · your proposed identities")
  print(patchwork::wrap_plots(rna_groups, plot_rna_pseudotime(rna_map, pseudotime), ncol = 2))
  medians <- tapply(pseudotime$values, groups, median)
  print(data.frame(group = unname(names_for_map), median_pseudotime = round(as.numeric(medians), 2)),
        row.names = FALSE)
}

# 7. Read the ATAC evidence near the branch point ----
tf_genes <- c("Tal1", "Vsx2")        # Try another TF after this comparison.
motifs <- rv2$motif_means
motif_groups <- setdiff(names(motifs), c("motif_id", "matched_peaks"))
models <- motif_models(motifs, tf_genes)
print(models, digits = 2, row.names = FALSE)

motif_ids <- models$motif_id[!duplicated(models$gene)]  # Start with one model per TF.
mean_rna <- suppressMessages(Seurat::AverageExpression(
  rna_seurat, assays = "RNA", layer = "data", verbose = FALSE
)$RNA)
rna_by_group <- list(genes = rv2$genes, mean = mean_rna)
print(plot_rna_and_motif(rna_by_group, motifs, tf_genes, motif_ids, motif_groups, names_for_map))

# 8. Discuss how the GA and GL groups form ----
# Use the coursebook and ATAC map for this discussion.
