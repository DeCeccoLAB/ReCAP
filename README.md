# ReCAP

**ReCAP (Region-based Comparison and Analysis of Patterns)** is an R framework for comparing spatial transcriptomics samples and identifying conserved tissue patterns across samples.

The workflow combines cell-type composition and spatial niche information to quantify regional similarity and compare samples, with support for both unsupervised and group-based analyses.

![Overview of ReCAP](figures/ReCAP_overview.png)

Overview of ReCAP and application to HNSCC. (A) ReCAP workflow: bulk RNA-seq profiles are reconstructed into pseudo-spatial samples using Bulk2Space, or native spatial transcriptomics (SRT) data are used. Cells are assigned to a common spatial grid, regions are characterized by cell-type and niche composition, and regional patterns are compared across samples. (B) Bulk2Space spatial deconvolution: reconstruction of bulk RNA-seq samples using single-cell and spatial reference datasets, resulting in pseudo-spatial maps of cell-type distributions. (C) Unsupervised analysis – sample grouping and shared regions: identification of groups of spatially similar samples and detection of regions shared across samples within each group. (D) Unsupervised analysis – shared region composition: cell-type composition of the shared regions identified in each unsupervised group, illustrating their cellular heterogeneity and spatial distribution. (E) Supervised analysis: regional conservation scores in the predefined High_Cl3 and Low_Cl3 groups.

## Installation

```r
# install.packages("remotes")
remotes::install_github("DeCeccoLAB/ReCAP")
```


## Quick start

```r
library(ReCAP)

# Run the unsupervised workflow
results <- run_unsupervised_pipeline(
  input_dir = "path/to/Bulk2Space_outputs"
)
```

For supervised comparisons, use `run_supervised_pipeline()` and provide sample labels. See the function documentation for the available parameters and input requirements.

## Requirements

ReCAP requires **R >= 4.1.2**. The workflow that runs Bulk2Space also requires a working Python environment and the corresponding Bulk2Space dependencies.

## License

MIT. See [LICENSE](LICENSE).
