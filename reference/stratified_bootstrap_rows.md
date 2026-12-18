# Stratified bootstrap row indices along pseudotime

Samples cell indices with replacement within equal-quantile pseudotime
strata so bootstrap resamples preserve coverage across the state
trajectory.

## Usage

``` r
stratified_bootstrap_rows(pseudotime, strata = 10L)
```

## Arguments

- pseudotime:

  Numeric vector of cell pseudotime values.

- strata:

  Positive integer number of quantile strata.

## Value

Integer vector of 1-based row indices of the same length as
`pseudotime`.
