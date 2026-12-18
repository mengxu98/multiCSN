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
  motif_cores = 1L,
  motif_batch_size = 80L,
  ...
)

# S4 method for class 'CSNObject'
find_motifs(object, ...)
```

## Arguments

- object:

  The input data, a csn object.

- ...:

  Arguments for other methods

- pfm:

  A PFMatrixList object with position weight matrices. Defaults to the
  bundled
  [`motifs`](https://mengxu98.github.io/multiCSN/reference/motifs.md).

- genome:

  A BSgenome object.

- motif_tfs:

  A data frame matching motifs with TFs. First column motif, second TF.
  Defaults to the bundled
  [`motif2tf`](https://mengxu98.github.io/multiCSN/reference/motif2tf.md).

- backend:

  Motif scanning backend. \`"signac"\` uses \`Signac::AddMotifs()\`;
  \`"motifmatchr"\` uses \`motifmatchr::matchMotifs()\` directly and
  wraps the result into a Signac \`Motif\` object.

- verbose:

  Display messages.

- motif_cores:

  Number of parallel worker processes for batched \`"motifmatchr"\`
  scanning (ignored on Windows or for \`"signac"\`).

- motif_batch_size:

  Number of motifs per batch when \`motif_cores \> 1\`.

## Value

A Seurat object with updated motif info.

## Examples

``` r
if (FALSE) { # \dontrun{
# Supply a Seurat object containing RNA and chromatin accessibility assays.
data(motifs)

object <- Seurat::NormalizeData(object, assay = "RNA", verbose = FALSE)
object <- Signac::RunTFIDF(object, assay = "peaks", verbose = FALSE)
object <- initiate_object(
  object,
  group.by = "CellType",
  rna_assay = "RNA",
  peak_assay = "peaks",
  verbose = FALSE
)

genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
object <- find_motifs(
  object,
  pfm = motifs,
  genome = genome,
  backend = "motifmatchr",
  verbose = FALSE
)
} # }
```
