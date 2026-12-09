# GMB-304 Work 1 multiome practical

Use these notebooks with the GMB-304 coursebook and the data supplied in class.

- [Day 1](Day1.Rmd) covers the paired matrices, quality control, dimensionality reduction and clustering. Run chunks 1–11 in order.
- [Day 2](Day2.Rmd) uses RNA markers, RNA pseudotime and chromVAR scores to interpret the coded groups. Enter your proposed names in Block 5. Blocks 6 and 7 use those names for plots and group summaries. Block 7 displays bar plots and per-nucleus chromVAR FeaturePlots. Use the coursebook for the Block 8 discussion.

In Noppe, use RStudio’s **Files** pane to select the files in `~/shared/code/` and copy them into `~/my-work/` with **More → Copy To…**. Use the same command to copy `rv2.rds` from `~/shared/data/` into `~/my-work/`. Open `~/my-work/` in the Files pane, choose **More → Set As Working Directory**, and open your copies of the notebooks there. Use the green Run button to run each numbered chunk.

For a local RStudio session, extract `Work1_multiome.zip` to a writable folder, set it as the working directory, and open the notebooks there. Keep `rv2.rds`, `ATAC_UMAP.R`, `Day1_helpers.R` and `Day2_helpers.R` beside the notebooks.

The analysis uses Matrix, Seurat, SeuratObject, Signac, uwot, ggplot2, ggrepel, patchwork, RANN and igraph. RStudio uses knitr and rmarkdown for the notebook format.
