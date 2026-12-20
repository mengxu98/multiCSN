# Prepare a multiome object for layered network inference

Builds the candidate catalogue used by
[`fit_layered_network()`](https://mengxu98.github.io/multiCSN/reference/fit_layered_network.md):
it initializes the multiCSN state without marker filtering (every RNA
gene is a candidate target), aligns the gene annotation with the peak
chromosome names and scans the selected peaks for motifs.

## Usage

``` r
prepare_candidates(
  object,
  group.by = "aggregate",
  genome,
  rna_assay = "RNA",
  peak_assay = "ATAC",
  targets = NULL,
  pfm = NULL,
  motif_tfs = NULL,
  backend = c("motifmatchr", "signac"),
  exclude_exons = TRUE,
  align_annotation = TRUE,
  verbose = TRUE,
  cores = 1L,
  motif_batch_size = 80L,
  motif_cores = NULL
)
```

## Arguments

- object:

  A Seurat object with normalized RNA and TF-IDF chromatin assays.

- group.by:

  Metadata column with the cell groups to fit, or `"aggregate"` for one
  group with all cells.

- genome:

  A BSgenome object matching the peak coordinates.

- rna_assay, peak_assay:

  Assay names.

- targets:

  Candidate target genes; defaults to every RNA gene.

- pfm, motif_tfs:

  Motif matrices and motif-to-TF map; default to the bundled
  [motifs](https://mengxu98.github.io/multiCSN/reference/motifs.md) and
  [motif2tf](https://mengxu98.github.io/multiCSN/reference/motif2tf.md).

- backend:

  Motif scanning backend, see
  [`find_motifs()`](https://mengxu98.github.io/multiCSN/reference/find_motifs.md).

- exclude_exons:

  Remove exonic peaks from the candidates.

- align_annotation:

  Add peak chromosomes missing from the gene annotation to its sequence
  levels.

- verbose:

  Print progress messages.

- cores:

  Number of parallel worker processes for batched `"motifmatchr"`
  scanning.

- motif_batch_size:

  Number of motifs per batch when `cores > 1`.

- motif_cores:

  Deprecated alias for `cores`. Supply only one of the two.

## Value

The object with candidate genes, peaks, transcription factors and motif
matches.
