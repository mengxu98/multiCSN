# Get stored edge_uniqueness results from CSNObject

Get stored edge_uniqueness results from CSNObject

## Usage

``` r
EdgeUniqueness(object, ...)

# S4 method for class 'Seurat'
EdgeUniqueness(object, network = DefaultNetwork(object), ...)
```

## Arguments

- object:

  The input data.

- ...:

  Additional parameters to other functions.

- network:

  Name of the network.

## Value

The stored edge uniqueness results, or NULL if unavailable.
