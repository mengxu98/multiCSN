# calculate_degree_distribution

calculate_degree_distribution

## Usage

``` r
calculate_degree_distribution(object, ...)

# S4 method for class 'Network'
calculate_degree_distribution(
  object,
  regulators = NULL,
  targets = NULL,
  directed = TRUE,
  ...
)

# S4 method for class 'data.frame'
calculate_degree_distribution(
  object,
  regulators = NULL,
  targets = NULL,
  directed = TRUE,
  ...
)
```

## Arguments

- object:

  The input object.

- ...:

  Additional parameters to other functions.

- regulators:

  regulators

- targets:

  targets

- directed:

  directed

## Value

A data frame of genes, degrees, degree frequencies and rank values.
