# Prioritize signed regulons and their target genes

Shortlists regulators and individual targets from an existing network.
Each regulator is split into positive and negative regulons according to
the sign of its fitted weights.

## Usage

``` r
prioritize_regulons(
  network,
  weight_column = "weight",
  min_targets = 10L,
  scores = NULL,
  top_tfs = NULL,
  top_targets = NULL
)
```

## Arguments

- network:

  A data frame, such as the `tf_gene` or `triplets` table returned by
  [`fit_layered_network`](https://mengxu98.github.io/multiCSN/reference/fit_layered_network.md).
  It must contain non-empty `regulator` and `target` identifiers and a
  signed weight column. Optional `region` and `context` columns record
  supporting regions and contexts. Identifiers can be character or
  factor; `context` also accepts finite numeric identifiers. Empty
  strings and missing identifiers in optional columns are excluded from
  counts.

- weight_column:

  Name of the column containing finite, nonzero signed weights. Their
  magnitudes should be comparable across the rows supplied.

- min_targets:

  Minimum number of distinct targets in a signed regulon.

- scores:

  Optional data frame containing one finite numeric `score` per
  `regulator` and numeric `direction` (`1` or `-1`). Use a score
  computed for the intended biological context, such as stage partial
  R-squared or cell-type activity specificity, where larger values
  indicate higher priority. Scores for regulons outside the eligible set
  are ignored.

- top_tfs:

  Maximum number of ranked signed regulons to return across the whole
  table, or `NULL` to return all eligible regulons. A regulator can
  occupy two positions, one for each direction.

- top_targets:

  Maximum number of targets to return per signed regulon, or `NULL` to
  return all targets.

## Value

A named list with two data frames:

- `regulons`:

  One row per retained `regulator` and `direction`. `rank` gives its
  overall priority, `n_targets` is the number of distinct targets before
  truncation, `median_abs_weight` is the median strongest absolute
  weight across those targets, and `score` is the supplied context score
  (`NA` if unavailable).

- `targets`:

  One row per retained `regulator`, `direction`, and `target`. `rank` is
  the target's rank within that regulon; `weight` and `abs_weight` are
  the strongest signed and absolute weights, respectively. `n_regions`
  and `n_contexts` count distinct identifiers across all rows for that
  signed target (`NA` when the corresponding input column is absent).
  `best_regions` is a list column containing every distinct region tied
  at the strongest absolute weight, in identifier order, or an empty
  character vector when no such region is recorded.

## Details

For each signed regulon and target, only the row with the largest
absolute weight contributes to the ranking. Extra paths, contexts, or
repeated rows do not increase that target's weight or the regulon's
target count. An edge observed with both signs appears separately in
each signed regulon. Target ranks descend by strongest absolute weight;
ties follow target identifier order.

With no `scores`, regulons rank by decreasing target count, then by
decreasing median absolute weight, followed by regulator identifier and
positive direction first. This is a hub shortlist of the supplied
network. With `scores`, the score is the first ranking criterion; the
network criteria break ties. Eligible regulons without a score appear at
the end with `NA` ranks when `top_tfs` is `NULL`; a numeric limit
returns only ranked regulons. Both limits are applied after ranks have
been computed.

For `weight` from `fit_layered_network`, the magnitude is ordinal
deletion evidence within the supplied endpoint table. Ranking summarizes
the edges retained by the fitting and screening steps. Compare contexts
only when the inputs share a comparable candidate set and weight scale,
or rank their independently fitted networks separately. Any biological
interpretation of a context score follows the analysis that produced it.

## See also

[`fit_layered_network`](https://mengxu98.github.io/multiCSN/reference/fit_layered_network.md),
[`prioritize_features`](https://mengxu98.github.io/multiCSN/reference/prioritize_features.md)

## Examples

``` r
network <- data.frame(
  regulator = c("TF1", "TF1", "TF1", "TF1", "TF2"),
  target = c("G1", "G1", "G2", "G2", "G2"),
  weight = c(0.8, 0.6, 0.7, -0.5, 0.9),
  region = c("r1", "r2", "r3", "r4", "r3")
)
hub <- prioritize_regulons(network, min_targets = 1L, top_tfs = 2L)
hub$regulons
#>   regulator direction rank n_targets median_abs_weight score
#> 1       TF1         1    1         2              0.75    NA
#> 2       TF2         1    2         1              0.90    NA
hub$targets
#>   regulator direction target rank weight abs_weight n_regions n_contexts
#> 1       TF1         1     G1    1    0.8        0.8         2         NA
#> 2       TF1         1     G2    2    0.7        0.7         1         NA
#> 3       TF2         1     G2    1    0.9        0.9         1         NA
#>   best_regions
#> 1           r1
#> 2           r3
#> 3           r3

stage_scores <- data.frame(
  regulator = c("TF1", "TF2"),
  direction = c(1L, 1L),
  score = c(0.12, 0.28)
)
prioritize_regulons(network, min_targets = 1L, scores = stage_scores,
                    top_tfs = 1L, top_targets = 1L)
#> $regulons
#>   regulator direction rank n_targets median_abs_weight score
#> 1       TF2         1    1         1               0.9  0.28
#> 
#> $targets
#>   regulator direction target rank weight abs_weight n_regions n_contexts
#> 1       TF2         1     G2    1    0.9        0.9         1         NA
#>   best_regions
#> 1           r3
#> 
```
