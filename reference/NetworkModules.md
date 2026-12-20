# Get network modules

Get network modules

Get network modules

## Usage

``` r
NetworkModules(object, ...)

NetworkModules(object, ...)

# S4 method for class 'Seurat'
NetworkModules(object, network = DefaultNetwork(object), celltypes = NULL, ...)

# S4 method for class 'Network'
NetworkModules(object, ...)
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

The modules of the selected network.
