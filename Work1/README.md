# GMB-304 Work 1 multiome practical

Use these notebooks with the GMB-304 coursebook and the data supplied in class.

- [Day 1](Day1.Rmd) covers the paired matrices, quality control, dimensionality reduction and clustering. Run chunks 1–11 in order.
- [Day 2](Day2.Rmd) uses RNA markers, RNA pseudotime and chromVAR scores to interpret the coded groups. Enter your proposed names in Block 5. Blocks 6 and 7 use those names for plots and group summaries. Block 7 displays bar plots and per-nucleus chromVAR FeaturePlots. Use the coursebook for the Block 8 discussion.

Open the notebook in RStudio and use the green Run button for each numbered chunk. Keep `ATAC_UMAP.R`, `Day1_helpers.R` and `Day2_helpers.R` beside the notebooks. Save an editable copy under `my-work` to keep it between Noppe sessions.

Put the Seurat data file at `~/shared/rv2.rds` in Noppe. It holds the RNA, ATAC and chromVAR assays and both sets of QC measurements. For a local RStudio session, extract `Work1_multiome.zip` to a writable folder and open the notebooks there.

The analysis uses Matrix, Seurat, SeuratObject, Signac, uwot, ggplot2, ggrepel, patchwork, RANN and igraph. RStudio uses knitr and rmarkdown for the notebook format.
