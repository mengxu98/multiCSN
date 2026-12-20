# Plot a multi-track cis-regulatory locus with peak-to-TSS links

Draws a compact publication-style genomic locus view combining stacked
accessibility coverage tracks, peak-to-TSS regulatory arcs with signed
distance labels (\\\Delta\\TSS in kb), optional external binding
(ChIP-seq/UniBind) and TF motif tracks, and a strand-aware gene exon
model. Implemented in pure `ggplot2` without requiring raw fragment
files.

## Usage

``` r
plot_regulatory_locus(
  coverage,
  peaks,
  exons,
  tss,
  chrom = "Chr",
  gene = "Gene",
  strand = "+",
  window = NULL,
  binding = NULL,
  motifs = NULL,
  show_links = TRUE,
  show_delta_tss = TRUE,
  track_order = NULL,
  track_colors = NULL,
  selected_color = "#D70440",
  alt_color = "#7D929F",
  binding_color = "#298A7C",
  motif_color = "#C83C23",
  binding_label = "Binding",
  motif_label = "Motif",
  unit_label = "CPM",
  base_size = 7,
  base_family = "sans"
)
```

## Arguments

- coverage:

  Data frame with columns `start`, `end`, `signal` (or `cpm`), and
  optional `group` identifying coverage tracks (e.g., cell states or
  Control vs Perturbed).

- peaks:

  Data frame with columns `start`, `end`, and optional logical/integer
  `selected` indicating chosen versus alternative peaks.

- exons:

  Data frame with columns `start` and `end` defining exons of the target
  gene.

- tss:

  Numeric genomic coordinate of the target transcription start site.

- chrom:

  Chromosome label used on the x-axis (e.g., `"chr5"` or `"Chr5"`).

- gene:

  Optional target gene symbol displayed on the gene model track.

- strand:

  Gene strand (`"+"` or `"-"`) used for signed \\\Delta\\TSS distances
  and directional gene body arrows.

- window:

  Optional length-2 numeric genomic window `c(start, end)`. Defaults to
  the combined span of `coverage`, `peaks`, and `exons`.

- binding:

  Optional data frame with columns `start` and `end` giving external
  binding intervals (e.g., ChIP-seq or UniBind).

- motifs:

  Optional data frame with columns `start` and `end` giving TF motif
  match positions.

- show_links:

  Logical; draw peak-to-TSS link arcs above coverage tracks.

- show_delta_tss:

  Logical; annotate signed peak-to-TSS distances (kb).

- track_order:

  Optional character vector specifying top-to-bottom order of
  `coverage$group`.

- track_colors:

  Optional named vector of colors for coverage tracks.

- selected_color:

  Color for selected peaks and arcs.

- alt_color:

  Color for non-selected alternative peaks and arcs.

- binding_color:

  Color for external binding track intervals.

- motif_color:

  Color for motif match ticks.

- binding_label:

  Track label for `binding` (e.g., `"ChIP"` or `"UniBind"`).

- motif_label:

  Track label for `motifs`.

- unit_label:

  Coverage scale label (default `"CPM"`).

- base_size:

  Base text size in points.

- base_family:

  Font family.

## Value

A `ggplot2` object.
