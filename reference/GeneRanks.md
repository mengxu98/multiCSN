# Get gene ranks from Network/CSNObject

Get gene ranks from Network/CSNObject

## Usage

``` r
GeneRanks(object, ...)

# S4 method for class 'Seurat'
GeneRanks(object, network = DefaultNetwork(object), celltypes = NULL, ...)

# S4 method for class 'Network'
GeneRanks(object, ...)
```

## Arguments

- object:

  The input data.

- ...:

  Additional parameters to other functions.

- network:

  Name of the network.

- celltypes:

  Cell types to get ranks for; NULL for all.

## Value

The stored gene rankings, or NULL if unavailable.
