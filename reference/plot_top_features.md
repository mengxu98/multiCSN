# Plot top regulators and targets across networks

Plot top regulators and targets across networks

## Usage

``` r
plot_top_features(
  network_list,
  gene_ranks = NULL,
  regulators = NULL,
  targets = NULL,
  regulators_num = NULL,
  targets_num = NULL,
  network_order = NULL,
  method = "weight"
)
```

## Arguments

- network_list:

  A list of network tables with regulator, target and weight columns.

- gene_ranks:

  Optional per-network tables from
  [`compute_pagerank()`](https://mengxu98.github.io/multiCSN/reference/compute_pagerank.md).

- regulators:

  regulators

- targets:

  targets

- regulators_num:

  number of top regulators to plot

- targets_num:

  number of top targets to plot for each regulator

- network_order:

  which states or transitions to plot

- method:

  How to select regulators. Use `"weight"` for the input network order
  or `"page_rank"` for ranks supplied in `gene_ranks` or computed by
  [`calculate_gene_rank()`](https://mengxu98.github.io/multiCSN/reference/calculate_gene_rank.md).

## Value

A patchwork of the selected networks with a shared legend.
