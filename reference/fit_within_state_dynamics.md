# Fit within-state conditional spline varying-coefficient dynamics

Evaluates time-varying regulatory coefficients \\\beta\_{r \to t}(u)\\
along pseudotime within a cell state, conditional on all other
regulators selected for the same target and a baseline spline trend.
Uses the compiled C++ block-wise Cholesky/FWL solver.

## Usage

``` r
fit_within_state_dynamics(
  predictors,
  response,
  edges,
  basis,
  grid_basis,
  grid = NULL,
  rows = NULL,
  cores = 1L,
  block_size = 1024L,
  tolerance = 0,
  static_min_fraction = 0.01,
  local_min_fraction = 0.001
)
```

## Arguments

- predictors:

  Sparse `dgCMatrix` (cells by candidate regulators).

- response:

  Sparse `dgCMatrix` (cells by targets).

- edges:

  Data frame or `data.table` with columns `regulator` and `target` (and
  optionally `static_beta`).

- basis:

  Numeric spline basis matrix (cells by spline degrees of freedom),
  typically from
  [`build_spline_design()`](https://mengxu98.github.io/multiCSN/reference/build_spline_design.md).

- grid_basis:

  Intercept-augmented spline basis matrix evaluated on the reporting
  grid (grid points by `ncol(basis) + 1`).

- grid:

  Optional numeric vector of reporting grid coordinates (length
  `nrow(grid_basis)`) used to compute `change_time`.

- rows:

  Optional integer vector of 1-based cell row indices (e.g., for
  bootstrap resampling or sub-window evaluation). When provided, `basis`
  must correspond either to the full cell rows of `predictors` (it will
  be subset to `rows` automatically) or already to `rows` when
  `length(rows) != nrow(predictors)`.

- cores:

  Number of parallel worker processes across target blocks.

- block_size:

  Number of targets per block.

- tolerance:

  Optional minimum variance fraction threshold enforced inside the C++
  kernel (default `0`, returning raw fractions for downstream
  filtering).

- static_min_fraction:

  Minimum conditioning variance fraction required for
  `static_estimable`.

- local_min_fraction:

  Minimum local spline variance fraction required for `estimable`.

## Value

A `data.table` with fitted spline coefficients (`beta0`, `b1`..`bd`),
curve summaries (`beta_start`, `beta_end`, `delta`, `amplitude`,
`beta_min`, `beta_max`, `change_time_index`, `change_time`),
`delta_bic_dynamic`, `status`, `static_beta_spline`, `static_fraction`,
`local_fraction`, `static_estimable`, and `estimable`.
