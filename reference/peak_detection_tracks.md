# Display peak detection by group at genomic coordinates

Build locus tracks for measured peak detection at the original peak
intervals. The returned tracks can be passed to
[`Gviz::plotTracks()`](https://rdrr.io/pkg/Gviz/man/plotTracks.html) and
combined with other Gviz tracks.

## Usage

``` r
peak_detection_tracks(
  detection, peaks, region = NULL, n = NULL, annotations = NULL, exons = NULL,
  value_scale = c("fraction", "percent"), transform = c("sqrt", "identity"),
  max_percent = NULL, fill = "#39778E"
)
```

## Arguments

- detection:

  A numeric matrix or `Matrix` with unique peak row names and group
  column names. Values give the proportion of units with a detected peak
  in each group. Supply `NA` for missing measurements.

- peaks:

  A `GRanges` with one-based, closed peak intervals. Range names match
  the row names of `detection`. If the ranges are unnamed, the row names
  must encode coordinates accepted by `parse_peak_ranges`.

- region:

  One `GRanges` interval to display. By default the window spans the
  measured peaks on one chromosome. Supply a window for data from
  multiple chromosomes.

- n:

  Optional named vector of nonnegative integer group denominators,
  printed next to the group names. Use `NA` to omit an unknown
  denominator. A group with denominator zero must have only missing
  measurements in the window.

- annotations:

  Optional `GRanges` with a `track` metadata column. Each track displays
  its intervals on a separate row. An optional `label` column gives
  interval labels, defaulting to range names. An optional `colour`
  column gives one colour per track.

- exons:

  Optional `GRanges` of exons, or one interval per gene span. The `gene`
  metadata column gives the gene identifier to display. Optional
  `transcript` identifiers group exons into transcripts. Use the range
  strand for annotated direction and `"*"` for unknown strand.
  Whole-gene spans supplied as single intervals are displayed as single
  blocks. Each gene whose span overlaps the window is shown with its
  supplied exons merged across transcripts.

- value_scale:

  Units of the input values, either proportions in \[0, 1\] or
  percentages in \[0, 100\].

- transform:

  Square-root or linear scaling of bar height. All groups use the same
  transformation, zero baseline and upper limit. The stored data are
  percentages on the original scale.

- max_percent:

  Common upper limit in percent, including when the input is fractional.
  By default the largest observed percentage in the selected window is
  rounded up to an integer, with a minimum of one. Use the same value
  for panels that need to share a scale.

- fill:

  Colour of the detection bars.

## Value

A named list of Gviz tracks: one `DataTrack` per matrix column in input
order, followed by any interval annotation tracks, gene tracks when
present, and a genome axis. The `region`, `max_percent` and `transform`
attributes record the plotting window and height scale. The `peaks`
attribute retains the original intervals for displayed peaks.

## Details

Each positive measurement draws a bar spanning the corresponding genomic
interval. Zero has height zero. Missing measurements draw no bar and
remain `NA` in `Gviz::values()`. Genomic gaps remain empty. Peak
aggregation and pixel collapsing are disabled. Peaks crossing a window
edge are clipped to their visible bases. Genes with unknown or mixed
strands are drawn without direction arrows, on a separate track when
directed genes are also present. The genome axis title identifies the
chromosome, available assembly, percentage range and height
transformation. To use the selected window, pass the start and end of
`region` to
[`Gviz::plotTracks()`](https://rdrr.io/pkg/Gviz/man/plotTracks.html).
For a multipanel display use its `add` argument when drawing into an
existing grid viewport. For non-UCSC sequence names, set
`options(ucscChromosomeNames = FALSE)` around the Gviz plotting call so
Gviz keeps the supplied sequence names.

## See also

[`parse_peak_ranges`](https://mengxu98.github.io/multiCSN/reference/parse_peak_ranges.md)

## Examples

``` r
if (requireNamespace("Gviz", quietly = TRUE)) {
  peaks <- parse_peak_ranges(c("chr3:100-115", "chr3:240-251", "chr3:370-383"))
  detected <- cbind(A = c(0.16, 0, NA), B = c(0.04, NA, 0.20))
  rownames(detected) <- names(peaks)
  region <- GenomicRanges::GRanges("chr3", IRanges::IRanges(75, 400))
  tracks <- peak_detection_tracks(detected, peaks, region, n = c(A = 25, B = 25))
  Gviz::plotTracks(tracks, from = IRanges::start(region), to = IRanges::end(region))
}
```
