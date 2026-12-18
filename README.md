# **multiCSN** <img src="man/figures/logo.svg" align="right" width="120"/>

<!-- badges: start -->

[![version](https://img.shields.io/github/r-package/v/mengxu98/multiCSN?label=version&color=blue)](https://github.com/mengxu98/multiCSN/blob/main/DESCRIPTION) [![R-CMD-check](https://github.com/mengxu98/multiCSN/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mengxu98/multiCSN/actions/workflows/R-CMD-check.yaml) [![test-coverage](https://github.com/mengxu98/multiCSN/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/mengxu98/multiCSN/actions/workflows/test-coverage.yaml) [![pkgdown](https://github.com/mengxu98/multiCSN/actions/workflows/pkgdown.yaml/badge.svg)](https://mengxu98.github.io/multiCSN/reference/index.html)

<!-- badges: end -->

## **Overview**

[multiCSN](https://mengxu98.github.io/multiCSN/) infers multilayer **cell-state-specific** gene regulatory networks and within-state regulatory dynamics from single-cell RNA and paired multiome data.

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/multiCSN/multiCSN.svg#gh-light-mode-only" alt="multiCSN workflow diagram" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/multiCSN/multiCSN-dark.svg#gh-dark-mode-only" alt="multiCSN workflow diagram" width="100%"/>

## **Installation**

``` r
if (!require("pak", quietly = TRUE)) install.packages("pak")
pak::pak("mengxu98/multiCSN")
```

## **Quick Start**

### Layered multi-omic networks

``` r
library(multiCSN)
genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

object <- prepare_candidates(object, group.by = "cell_type", genome = genome)
fit <- fit_layered_network(object, cell_group = "Erythroblast", preset = "state")

chains <- fit$triplets
priority <- prioritize_regulons(chains, top_tfs = 10L, top_targets = 5L)
```

### Within-state regulatory dynamics

``` r
design <- build_spline_design(pseudotime, rule = "density")
dyn <- fit_within_state_dynamics(
  predictors = rna_sparse, response = rna_sparse, edges = tf_gene_edges,
  basis = design$basis, grid_basis = design$grid_basis, grid = design$grid, cores = 4L
)
plot_within_state_curves(curve_df)
```

### Visualization & evaluation

``` r
plot_circular_network(edges, nodes = nodes)
plot_regulatory_locus(coverage, peaks, exons, tss = tss, chrom = "chr5", gene = "VCAN")
plot_peak_metaprofile(metaprofile_df, facet_col = "panel")
evaluate_network(prediction, ground_truth)$AUPRC
```

### Single-omic networks

``` r
data("example_matrix", package = "inferCSN")
network <- inferCSN(example_matrix)
```

Full documentation is available in the [function reference](https://mengxu98.github.io/multiCSN/reference/index.html).
