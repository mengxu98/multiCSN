# Plot peak-centered external signal metaprofiles

Visualizes binned coverage or enrichment profiles centered on ATAC peak
midpoints comparing multiCSN-selected peaks against unselected motif
peaks, with \\\pm\\ confidence bands and optional multi-panel faceting.

## Usage

``` r
plot_peak_metaprofile(
  data,
  distance_col = "bin_mid",
  value_col = "pct",
  se_col = "se",
  group_col = "group",
  facet_col = NULL,
  group_colors = c(`multiCSN selected` = "#2C4D75", `Unselected motif` = "#94A3B8"),
  distance_scale = 1000,
  x_breaks = c(-2, 0, 2),
  x_label = "Distance from ATAC peak center (kb)",
  y_label = "ChIP coverage (%)",
  ci_mult = 1.96,
  nrow = 1L,
  scales = "free_y",
  label_parsed = FALSE,
  base_size = 6.8,
  base_family = "sans"
)
```

## Arguments

- data:

  Data frame or `data.table` containing binned signal values.

- distance_col:

  Column name for signed bin midpoint distance (bp).

- value_col:

  Column name for mean coverage or signal percentage.

- se_col:

  Optional column name for standard errors (draws a ribbon of
  `value +/- ci_mult * se`).

- group_col:

  Column name distinguishing selected versus background peak sets.

- facet_col:

  Optional column name for faceting across regulators or peak sets.

- group_colors:

  Optional named vector of colors for `group_col`.

- distance_scale:

  Scaling divisor applied to `distance_col` (default `1000` for kb).

- x_breaks:

  Numeric x-axis tick positions in scaled units.

- x_label, y_label:

  Axis titles.

- ci_mult:

  Confidence interval multiplier (default `1.96`).

- nrow:

  Number of facet rows.

- scales:

  Facet scales passed to
  [`ggplot2::facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html).

- label_parsed:

  Logical; parse facet titles as plotmath expressions.

- base_size:

  Base text size in points.

- base_family:

  Font family.

## Value

A `ggplot2` object.
