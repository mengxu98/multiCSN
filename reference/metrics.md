# Metrics

Metrics

Get metrics

## Usage

``` r
metrics(object, ...)

metrics(object, ...)

# S4 method for class 'Seurat'
metrics(object, network = DefaultNetwork(object), celltypes = NULL, ...)

# S4 method for class 'Network'
metrics(object, ...)
```

## Arguments

- object:

  The input data, a csn object.

- ...:

  Additional parameters to other functions.

- network:

  network

- celltypes:

  cell types to analyze, NULL for all cell types

## Value

The stored network metrics or a list of metrics by cell type.
