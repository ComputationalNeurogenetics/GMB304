# GMB-304 / Work 1 / Day 1
# Open the extracted Work1_multiome folder in your R notebook.
# Run one numbered block at a time, following the coursebook.

# 1. Open the experiment ----
library(Matrix)
rv2 <- readRDS("rv2.rds")
rna <- rv2$rna
atac <- rv2$atac
genes <- rv2$genes
cells <- rv2$cells
arc <- read.delim("atac_qc.tsv")
print(dim(rna))
print(dim(atac))

# 2. Read two nuclei in both assays ----
pair <- colnames(rna)[1:2]
gene_rows <- match(c("Vsx2", "Tal1"), genes$symbol)
peak_ids <- c("chr1-3648690-3649390", "chr1-3994127-3995091")
print(genes[gene_rows, ])
print(as.matrix(rna[genes$gene_id[gene_rows], pair]))
print(as.matrix(atac[peak_ids, pair]))

# 3. Match the nucleus to its metadata ----
print(cells[pair, c("library", "barcode")])
print(identical(colnames(rna), colnames(atac)))
print(identical(colnames(rna), rownames(cells)))
stopifnot(identical(genes$gene_id, rownames(rna)),
          identical(colnames(rna), colnames(atac)),
          identical(colnames(rna), rownames(cells)),
          !anyDuplicated(arc$nucleus_id), setequal(arc$nucleus_id, rownames(cells)))
arc <- arc[match(rownames(cells), arc$nucleus_id), ]

# 4. Calculate RNA quality measures ----
source("Day1_helpers.R")

molecules <- colSums(rna)
detected_genes <- colSums(rna > 0)
mitochondrial <- grepl("^mt-", genes$symbol)
mito_molecules <- colSums(rna[mitochondrial, , drop = FALSE])
mito_pct <- 100 * mito_molecules / molecules
qc <- data.frame(molecules, detected_genes, mito_molecules, mito_pct)
print(head(qc, 2))

library_colours <- c(E12_R1_3 = "#386789", E12_R1_4 = "#C46D39")
point_colours <- library_colours[cells$library]
# Select the same QC measurements for the original and Work 1 nuclei by full ID.
qc_archive <- read.delim("qc_before_rv2.tsv")
stopifnot(!anyDuplicated(qc_archive$nucleus_id), all(rownames(cells) %in% qc_archive$nucleus_id))
in_work1 <- qc_archive$nucleus_id %in% rownames(cells)

# The dashed lines show the RNA cutoffs recorded in the March 2023 scripts.
gene_limits <- c(500, 6000)
mito_limit <- 5
par(mfrow = c(2, 2))
plot_qc_pair(qc_archive$detected_genes, in_work1, gene_limits, "Detected genes")
plot_qc_pair(qc_archive$mt_pct, in_work1, mito_limit, "Mitochondrial RNA (%)")
par(mfrow = c(1, 1))

inside_rna_lines <- qc_archive$detected_genes > gene_limits[1] &
  qc_archive$detected_genes < gene_limits[2] & qc_archive$mt_pct < mito_limit

# 5. Calculate ATAC quality measures ----
qc$detected_peaks <- colSums(atac > 0)
qc$fragments <- arc$atac_fragments
qc$fragments_in_peaks <- arc$atac_peak_region_fragments
qc$frip_pct <- 100 * qc$fragments_in_peaks / qc$fragments
print(head(qc[, c("detected_peaks", "fragments", "fragments_in_peaks", "frip_pct")], 2))
# The archived ATAC code used FRiP and the pooled 15th and 95th percentiles.
qc_archive$frip_pct <- 100 * qc_archive$fragments_in_peaks / qc_archive$fragments
fragment_limits <- quantile(qc_archive$fragments_in_peaks, c(0.15, 0.95))
frip_limit <- 45
par(mfrow = c(2, 2))
plot_qc_pair(qc_archive$fragments_in_peaks, in_work1, fragment_limits,
             "Fragments in peaks (log scale)", log_scale = TRUE)
plot_qc_pair(qc_archive$frip_pct, in_work1, frip_limit, "Fragments in peaks (%)")
par(mfrow = c(1, 1))

# Count the nuclei that meet the RNA and ATAC cutoffs shown.
inside_atac_lines <- qc_archive$fragments_in_peaks > fragment_limits[1] &
  qc_archive$fragments_in_peaks < fragment_limits[2] & qc_archive$frip_pct > frip_limit
inside_both <- inside_rna_lines & inside_atac_lines
print(c(Originally_called = nrow(qc_archive), Inside_both = sum(inside_both),
        Work1_inside_both = sum(in_work1 & inside_both), Work1_total = sum(in_work1)))

# 6. Change one threshold and compare ----
min_genes <- 2000  # Change to 2500 for the second run.
keep <- qc$detected_genes >= min_genes &
  qc$mito_pct <= 5 &
  qc$frip_pct >= 55
print(c(starting = nrow(qc), kept = sum(keep)))
print(table(Library = cells$library, Kept = keep))
boxplot(qc$detected_genes, qc$detected_genes[keep], names = c("All nuclei", "Kept"),
        ylab = "Detected genes", col = c("grey85", "#A2C0CB"))

# 7. Turn measurements into component scores ----
source("ATAC_UMAP.R")

# Use the same UMAP seeds on both days to reproduce the course maps.
atac_umap_seed <- 42L
rna_umap_seed <- 304L

lsi <- calculate_atac_lsi(atac)
rna_pcs <- calculate_rna_pca(rna)
stopifnot(identical(rownames(lsi), rownames(cells)), identical(rownames(rna_pcs), rownames(cells)))
print(data.frame(Assay = c("ATAC", "RNA"),
                 Features = c(nrow(atac), nrow(rna)),
                 Component_scores_per_nucleus = c(ncol(lsi), ncol(rna_pcs))),
      row.names = FALSE)

# Figure 3 shows two of the RNA component scores for each nucleus.
plot_first_rna_components(rna_pcs)

# Compare UMAPs made with fewer and more component scores.
few <- 4
atac_few <- make_atac_umap(lsi[, seq_len(few)], seed = atac_umap_seed)
atac_more <- make_atac_umap(lsi, seed = atac_umap_seed)
rna_few <- make_umap(rna_pcs[, seq_len(few)], metric = "euclidean", seed = rna_umap_seed)
rna_more <- make_umap(rna_pcs, metric = "euclidean", seed = rna_umap_seed)
print(rbind(ATAC_UMAP = dim(atac_more), RNA_UMAP = dim(rna_more)))

# Keep the same computed clusters for both views of each assay.
atac_raw_clusters <- cluster_components(lsi, metric = "euclidean")
rna_raw_clusters <- cluster_components(rna_pcs, metric = "euclidean")
atac_raw_colours <- cluster_palette(atac_raw_clusters)
rna_raw_colours <- cluster_palette(rna_raw_clusters)
print(patchwork::wrap_plots(
  draw_label_map(atac_few, atac_raw_clusters, atac_raw_colours, paste("ATAC ·", few, "LSI components")),
  draw_label_map(atac_more, atac_raw_clusters, atac_raw_colours, "ATAC · 12 LSI components"),
  draw_label_map(rna_few, rna_raw_clusters, rna_raw_colours, paste("RNA ·", few, "PCs")),
  draw_label_map(rna_more, rna_raw_clusters, rna_raw_colours, "RNA · 20 PCs"),
  ncol = 2))

# 8. Relate component scores and UMAP to QC ----
atac_depth <- log10(qc$fragments)
rna_depth <- log10(qc$molecules)
atac_depth_rho <- cor(lsi, atac_depth, method = "spearman")[, 1]
rna_depth_rho <- cor(rna_pcs, rna_depth, method = "spearman")[, 1]
atac_axis <- which.max(abs(atac_depth_rho))
rna_axis <- which.max(abs(rna_depth_rho))
depth_checks <- c(atac_depth_rho[atac_axis], rna_depth_rho[rna_axis])
print(round(depth_checks, 2))

par(mfrow = c(1, 2))
plot(atac_depth, lsi[, atac_axis], col = point_colours, pch = 16, cex = 0.55,
     main = "ATAC depth and component score", xlab = "log10 ATAC fragments",
     ylab = colnames(lsi)[atac_axis])
plot(rna_depth, rna_pcs[, rna_axis], col = point_colours, pch = 16, cex = 0.55,
     main = "RNA depth and component score", xlab = "log10 RNA molecules",
     ylab = colnames(rna_pcs)[rna_axis])
par(mfrow = c(1, 1))

# Darker dots represent higher values. Both library maps use the colours from block 4.
quartile <- function(x) ceiling(4 * rank(x) / length(x))
qc_colours <- c("#BFD6E8", "#78B0D3", "#3485B7", "#003B70")
par(mfrow = c(2, 3))
draw_dot_map(atac_more, qc_colours[quartile(qc$fragments)], "ATAC fragments")
draw_dot_map(atac_more, qc_colours[quartile(qc$frip_pct)], "ATAC FRiP")
draw_dot_map(atac_more, point_colours, "ATAC by library")
draw_dot_map(rna_more, qc_colours[quartile(qc$molecules)], "RNA molecules")
draw_dot_map(rna_more, qc_colours[quartile(qc$mito_pct)], "Mitochondrial RNA")
draw_dot_map(rna_more, point_colours, "RNA by library")
par(mfrow = c(1, 1))

# 9. Try leaving out a depth-linked component ----
lsi_dropped <- lsi[, -atac_axis, drop = FALSE]
rna_pcs_dropped <- rna_pcs[, -rna_axis, drop = FALSE]
print(c(ATAC_components_left = ncol(lsi_dropped), RNA_components_left = ncol(rna_pcs_dropped)))
atac_dropped <- make_atac_umap(lsi_dropped, seed = atac_umap_seed)
rna_dropped <- make_umap(rna_pcs_dropped, metric = "euclidean", seed = rna_umap_seed)
print(patchwork::wrap_plots(
  draw_label_map(atac_dropped, atac_raw_clusters, atac_raw_colours,
                 paste("ATAC without", colnames(lsi)[atac_axis])),
  draw_label_map(rna_dropped, rna_raw_clusters, rna_raw_colours,
                 paste("RNA without", colnames(rna_pcs)[rna_axis])),
  ncol = 2))

# 10. Run the supplied depth adjustment ----
atac_adjusted <- atac_depth_umap(lsi, qc$fragments, seed = atac_umap_seed)
atac_umap_adjusted <- atac_adjusted$coordinates
rna_pcs_adjusted <- adjust_for_depth(rna_pcs, qc$molecules)
rna_umap <- make_umap(rna_pcs_adjusted, metric = "euclidean", seed = rna_umap_seed)
# Compute new clusters in the component spaces used for the final maps.
atac_clusters <- cluster_components(atac_adjusted$scores, metric = "euclidean")
rna_clusters <- cluster_components(rna_pcs_adjusted, metric = "euclidean")
atac_cluster_colours <- cluster_palette(atac_clusters)
rna_cluster_colours <- cluster_palette(rna_clusters)
print(patchwork::wrap_plots(
  draw_label_map(atac_umap_adjusted, atac_clusters, atac_cluster_colours, "Final ATAC clusters"),
  draw_label_map(rna_umap, rna_clusters, rna_cluster_colours, "Final RNA clusters"), ncol = 2))

# 11. Compare computed clusters with coded groups ----
coded_groups <- cells$group_code
coded_colours <- cluster_palette(coded_groups)
print(table(ATAC_cluster = atac_clusters, Researcher_group = coded_groups))
print(table(RNA_cluster = rna_clusters, Researcher_group = coded_groups))

print(patchwork::wrap_plots(
  draw_label_map(atac_umap_adjusted, atac_clusters, atac_cluster_colours, "ATAC clusters"),
  draw_label_map(atac_umap_adjusted, coded_groups, coded_colours, "ATAC coded groups"),
  draw_label_map(rna_umap, rna_clusters, rna_cluster_colours, "RNA clusters"),
  draw_label_map(rna_umap, coded_groups, coded_colours, "RNA coded groups"),
  ncol = 2))
