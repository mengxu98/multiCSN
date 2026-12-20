# Get network

Get network

Get network

## Usage

``` r
GetNetwork(object, ...)

GetNetwork(object, ...)

# S4 method for class 'Seurat'
GetNetwork(object, network = DefaultNetwork(object), celltypes = NULL, ...)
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

The requested network or a named list of networks by cell type.
