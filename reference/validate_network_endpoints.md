# Validate a layered network result directory

Checks that every endpoint and accounting table is present and
non-empty, that the endpoint keys are complete and unique, and that the
row counts match `endpoint_summary`.

## Usage

``` r
validate_network_endpoints(root, format = NULL, error = TRUE)
```

## Arguments

- root:

  Directory holding the endpoint files of one fitted network.

- format:

  File format: tsv, csv, tsv.gz or csv.gz. Detected from the files in
  `root` when `NULL`.

- error:

  Signal an error on the first problem; otherwise return `FALSE`.

## Value

`TRUE` (invisibly) for a complete result.
