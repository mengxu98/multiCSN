# Plot a circular state-sectored signed regulatory network

Arranges transcription factors and target genes around a circle
partitioned by cell state, connecting regulators to targets with
quadratic Bezier chords colored by interaction sign and weighted by edge
magnitude.

## Usage

``` r
plot_circular_network(
  edges,
  nodes = NULL,
  state_order = NULL,
  tf_nodes = NULL,
  state_colors = NULL,
  sign_colors = c(Positive = "#C85A53", Negative = "#3B75A9"),
  gap_angle = 0.22,
  start_angle = pi * 0.72,
  tension = 0.56,
  label_size = 1.85,
  tf_label_size = NULL,
  point_size = 1.65,
  tf_point_size = 2.4,
  arc_width = 1.8,
  linewidth_range = c(0.16, 0.72),
  alpha_range = c(0.16, 0.58),
  legend_position = "bottom",
  base_size = 6.8,
  base_family = "sans"
)
```

## Arguments

- edges:

  Data frame or `data.table` with columns `regulator`, `target`, and
  `weight` (plus optional `direction`; when omitted, `sign(weight)` is
  used).

- nodes:

  Optional data frame with columns `name` and `state` (plus optional
  `kind`, `is_tf`, and `size`). When omitted, nodes are inferred from
  `edges` and placed in a single sector.

- state_order:

  Optional character vector specifying the clockwise order of state
  sectors.

- tf_nodes:

  Optional character vector of focal transcription factors drawn as
  diamonds (overrides `nodes$is_tf` / `nodes$kind`).

- state_colors:

  Optional named vector of colors for states.

- sign_colors:

  Named length-2 color vector for `"Positive"` and `"Negative"`
  interactions.

- gap_angle:

  Angular gap (radians) between adjacent state sectors.

- start_angle:

  Starting angle (radians) of the first sector.

- tension:

  Quadratic Bezier pull toward the origin (`0` = straight chord, `1` =
  through origin).

- label_size:

  Text size for target gene labels.

- tf_label_size:

  Text size for TF labels (defaults to `label_size * 1.1`).

- point_size:

  Point size for target nodes.

- tf_point_size:

  Point size for TF diamond nodes.

- arc_width:

  Line width of outer state sector arcs.

- linewidth_range:

  Length-2 numeric range for chord line widths.

- alpha_range:

  Length-2 numeric range for chord alpha transparency.

- legend_position:

  Legend position passed to
  [`ggplot2::theme()`](https://ggplot2.tidyverse.org/reference/theme.html).

- base_size:

  Base text size in points.

- base_family:

  Font family.

## Value

A `ggplot2` object.
