# Plot within-state dynamic coefficient trajectories

Visualizes time-varying regulatory coefficients \\\beta(u)\\ along
pseudotime with optional bootstrap confidence bands and multi-panel
faceting.

## Usage

``` r
plot_within_state_curves(
  curves,
  pseudotime_col = "pseudotime",
  beta_col = "beta",
  lower_col = "q05",
  upper_col = "q95",
  state_col = "cell_type",
  facet_col = NULL,
  state_colors = NULL,
  nrow = NULL,
  ncol = NULL,
  scales = "free",
  label_parsed = FALSE,
  zero_line = TRUE,
  x_label = "Pseudotime",
  y_label = "Coefficient",
  base_size = 7,
  base_family = "sans"
)
```

## Arguments

- curves:

  Data frame with pseudotime, fitted coefficient, optional confidence
  band columns, and optional state/facet columns.

- pseudotime_col:

  Column name for pseudotime.

- beta_col:

  Column name for fitted coefficient values.

- lower_col, upper_col:

  Optional column names for lower and upper confidence bounds (drawn as
  a shaded ribbon when both exist).

- state_col:

  Optional column name mapping curves to discrete states for color
  encoding.

- facet_col:

  Optional column name used to facet curves across panels.

- state_colors:

  Optional named vector of colors for `state_col`.

- nrow, ncol:

  Optional facet grid layout dimensions.

- scales:

  Facet scales specification passed to
  [`ggplot2::facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html).

- label_parsed:

  Logical; if `TRUE`, parse facet labels as plotmath expressions.

- zero_line:

  Logical; draw a dashed horizontal reference line at 0.

- x_label, y_label:

  Axis titles.

- base_size:

  Base text size in points.

- base_family:

  Font family.

## Value

A `ggplot2` object.
