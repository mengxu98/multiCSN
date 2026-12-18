# Build a natural cubic spline design for within-state dynamics

Constructs interior knots, a well-supported reporting interval, a
natural cubic spline basis evaluated across cells, and an evaluation
grid matrix suitable for
[`fit_within_state_dynamics()`](https://mengxu98.github.io/multiCSN/reference/fit_within_state_dynamics.md).

## Usage

``` r
build_spline_design(
  pseudotime,
  rule = c("density", "quantile"),
  width = NULL,
  minimum = 300L,
  points = 51L,
  knots = NULL,
  range_limits = NULL
)
```

## Arguments

- pseudotime:

  Numeric vector of cell pseudotime values within a single state.

- rule:

  Interval selection rule for reporting dynamic curves: `"density"`
  selects contiguous histogram bins around the median with at least
  `minimum` cells; `"quantile"` uses the 10th to 90th percentiles.

- width:

  Bin width used when `rule = "density"`. Defaults to `5` for 0–100
  scaled pseudotime and `diff(range_limits) / 20` for other scales
  (e.g., `[0, 1]`).

- minimum:

  Minimum number of cells per bin when `rule = "density"`.

- points:

  Number of equally spaced evaluation points across the reporting
  interval.

- knots:

  Optional numeric vector of interior spline knots. Defaults to the
  25th, 50th, and 75th percentiles of `pseudotime`.

- range_limits:

  Optional length-2 numeric vector defining bin boundaries for
  `rule = "density"`. Defaults to `c(0, 100)` when `pseudotime` lies
  inside `[0, 100]`, or `range(pseudotime)` otherwise.

## Value

A list containing `design` (metadata list), `basis` (numeric matrix of
spline basis values per cell), `grid` (numeric evaluation grid), and
`grid_basis` (intercept-augmented basis matrix evaluated on `grid`).
