# Scan for motifs in candidate regions

Scan for motifs in candidate regions

## Usage

``` r
find_motifs(object, ...)

# S4 method for class 'Seurat'
find_motifs(
  object,
  pfm = NULL,
  genome,
  motif_tfs = NULL,
  backend = c("signac", "motifmatchr"),
  verbose = TRUE,
  cores = 1L,
  motif_batch_size = 80L,
  motif_cores = NULL,
  ...
)

# S4 method for class 'CSNObject'
find_motifs(object, ...)
```

## Arguments

- object:

  The input data, a csn object.

- ...:

  Additional parameters to other functions.

- pfm:

  A PFMatrixList object with position weight matrices. Defaults to the
  bundled
  [motifs](https://mengxu98.github.io/multiCSN/reference/motifs.md).

- genome:

  A BSgenome object.

- motif_tfs:

  A data frame matching motifs with TFs. First column motif, second TF.
  Defaults to the bundled
  [motif2tf](https://mengxu98.github.io/multiCSN/reference/motif2tf.md).

- backend:

  Motif scanning backend. `"signac"` uses
  [`Signac::AddMotifs()`](https://stuartlab.org/signac/reference/AddMotifs.html);
  `"motifmatchr"` uses
  [`motifmatchr::matchMotifs()`](https://rdrr.io/pkg/motifmatchr/man/matchMotifs.html)
  directly and wraps the result into a Signac `Motif` object.

- verbose:

  Display messages.

- cores:

  Number of parallel worker processes for batched `"motifmatchr"`
  scanning (ignored on Windows or for `"signac"`).

- motif_batch_size:

  Number of motifs per batch when `cores > 1`.

- motif_cores:

  Deprecated alias for `cores`. Supply only one of the two.

## Value

A Seurat object with updated motif info.
