# ReCAP

**ReCAP (Region-based Comparison and Analysis of Patterns)** is an R framework for comparing spatial transcriptomics samples and identifying conserved tissue patterns across samples.

The workflow combines cell-type composition and spatial niche information to quantify regional similarity and compare samples, with support for both unsupervised and group-based analyses.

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

ReCAP requires **R >= 4.1.0**. The workflow that runs Bulk2Space also requires a working Python environment and the corresponding Bulk2Space dependencies.

## License

MIT. See [LICENSE](LICENSE).
