# Get network parameters

Get network parameters

Get network parameters

## Usage

``` r
NetworkParams(object, ...)

NetworkParams(object, ...)

# S4 method for class 'Network'
NetworkParams(object, ...)

# S4 method for class 'Seurat'
NetworkParams(object, network = DefaultNetwork(object), celltypes = NULL, ...)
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

The parameters used to construct the selected network.
