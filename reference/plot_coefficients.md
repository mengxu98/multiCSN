# Plot coefficients for multiple targets

Plot coefficients for multiple targets

## Usage

``` r
plot_coefficients(data, targets = NULL, nrow = NULL, ...)
```

## Arguments

- data:

  Input data.

- targets:

  Targets to plot. Default is `NULL`.

- nrow:

  Number of rows for the plot. Default is `NULL`.

- ...:

  Additional parameters to other functions.

## Value

A patchwork of ggplot objects

## Details

Arguments in `...` are forwarded to
[plot_coefficient](https://mengxu98.github.io/multiCSN/reference/plot_coefficient.md).
