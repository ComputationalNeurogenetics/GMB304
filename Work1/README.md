# GMB-304 Work 1 multiome practical

Use these notebooks with the GMB-304 coursebook and the data supplied in class.

- [Day 1](Day1.Rmd) covers the paired matrices, quality control, dimensionality reduction and clustering. Run chunks 1–11 in order.
- [Day 2](Day2.Rmd) uses RNA markers, RNA pseudotime and chromVAR scores to interpret the coded groups. Enter your proposed names in Block 5. Blocks 6 and 7 use those names for plots and group summaries. Block 7 displays bar plots and per-nucleus chromVAR FeaturePlots. Use the coursebook for the Block 8 discussion.

Open the notebook in RStudio and use the green Run button for each numbered chunk. Keep `ATAC_UMAP.R`, `Day1_helpers.R` and `Day2_helpers.R` beside the notebooks. Save an editable copy under `my-work` to keep it between Noppe sessions.

The notebooks can read the extracted data files (`rv2.rds`, `atac_qc.tsv`, `qc_before_rv2.tsv` and `chromvar_scores.rds`) from Noppe’s `shared` folder, from a `Work1_multiome` folder there, or from the notebook folder. Place `chromvar_scores.rds` from the class bundle beside `rv2.rds` before Day 2 Block 7. For a local RStudio session, extract the `Work1_multiome.zip` bundle to a writable folder and open the notebooks there.

[Day1.R](Day1.R) and [Day2.R](Day2.R) contain the corresponding blocks as plain R scripts. Run them with the data and helpers in the working directory.

The analysis uses Matrix, Seurat, SeuratObject, Signac, uwot, ggplot2, ggrepel, patchwork, RANN and igraph. RStudio uses knitr and rmarkdown for the notebook format.
