# GMB-304 Work 1 multiome practical

Use these notebooks with the GMB-304 coursebook and the updated `rv2.rds` supplied in class, with chromVAR scores for all 1,180 nuclei passing RNA QC.

- [Day 1](Day1.Rmd) covers the paired matrices, quality control, dimensionality reduction and clustering. In Block 4, use the supplied 1,188 nuclei to investigate exceptions to the 5% mitochondrial RNA cutoff. Apply the cutoff in Block 6 and use the 1,180 passing nuclei in Blocks 7–11.
- [Day 2](Day2.Rmd) uses RNA markers, RNA pseudotime and chromVAR scores to interpret the coded groups. Block 1 repeats the Day 1 filter so the notebook uses the same 1,180 nuclei when run on its own. Enter your proposed names in Block 5. Blocks 6 and 7 use those names for plots and group summaries. Block 7 maps one TF motif across the ATAC UMAP and compares several motifs across all 14 cell groups in a chromVAR dot plot. Use the coursebook for the Block 8 discussion.

In Noppe, use RStudio’s **Files** pane to select the files in `~/shared/code/` and copy them into `~/my-work/` with **More → Copy To…**. Use the same command to copy `rv2.rds` from `~/shared/data/` into `~/my-work/`. Open your copies of the notebooks in `~/my-work/`. Both notebooks read the data and helper scripts from that folder. Use the green Run button to run each numbered chunk.

For a local RStudio session, extract `Work1_multiome.zip` and set `course_dir` in Block 1 to the extracted folder. Keep `rv2.rds`, `ATAC_UMAP.R`, `Day1_helpers.R` and `Day2_helpers.R` beside the notebooks.

The analysis uses Matrix, Seurat, SeuratObject, Signac, uwot, ggplot2, ggrepel, patchwork, RANN and igraph. RStudio uses knitr and rmarkdown for the notebook format.
