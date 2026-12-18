\name{peak_detection_tracks}
\alias{peak_detection_tracks}
\title{Display peak detection by group at genomic coordinates}
\usage{
peak_detection_tracks(
  detection, peaks, region = NULL, n = NULL, annotations = NULL, exons = NULL,
  value_scale = c("fraction", "percent"), transform = c("sqrt", "identity"),
  max_percent = NULL, fill = "#39778E"
)
}
\arguments{
\item{detection}{A numeric matrix or \code{Matrix} with unique peak row names
and group column names. Values give the proportion of units with a detected
peak in each group. Supply \code{NA} for missing measurements.}
\item{peaks}{A \code{GRanges} with one-based, closed peak intervals. Range
names match the row names of \code{detection}. If the ranges are unnamed,
the row names must encode coordinates accepted by \code{parse_peak_ranges}.}
\item{region}{One \code{GRanges} interval to display. By default the window
spans the measured peaks on one chromosome. Supply a window for data from
multiple chromosomes.}
\item{n}{Optional named vector of nonnegative integer group denominators,
printed next to the group names. Use \code{NA} to omit an unknown denominator.
A group with denominator zero must have only missing measurements in the window.}
\item{annotations}{Optional \code{GRanges} with a \code{track} metadata column.
Each track displays its intervals on a separate row. An optional \code{label}
column gives interval labels, defaulting to range names. An optional
\code{colour} column gives one colour per track.}
\item{exons}{Optional \code{GRanges} of exons, or one interval per gene span.
The \code{gene} metadata column gives the gene identifier to display. Optional
\code{transcript} identifiers group exons into transcripts. Use the range
strand for annotated direction and \code{"*"} for unknown strand. Whole-gene
spans supplied as single intervals are displayed as single blocks. Each gene
whose span overlaps the window is shown with its supplied exons merged across
transcripts.}
\item{value_scale}{Units of the input values, either proportions in [0, 1]
or percentages in [0, 100].}
\item{transform}{Square-root or linear scaling of bar height. All groups use
the same transformation, zero baseline and upper limit. The stored data are
percentages on the original scale.}
\item{max_percent}{Common upper limit in percent, including when the input is
fractional. By default the largest observed percentage in the selected window
is rounded up to an integer, with a minimum of one. Use the same value for
panels that need to share a scale.}
\item{fill}{Colour of the detection bars.}
}
\value{
A named list of Gviz tracks: one \code{DataTrack} per matrix column in input
order, followed by any interval annotation tracks, gene tracks when present,
and a genome axis. The \code{region}, \code{max_percent} and \code{transform}
attributes record the plotting window and height scale. The \code{peaks}
attribute retains the original intervals for displayed peaks.
}
\description{
Build locus tracks for measured peak detection at the original peak intervals.
The returned tracks can be passed to \code{Gviz::plotTracks()} and combined
with other Gviz tracks.
}
\details{
Each positive measurement draws a bar spanning the corresponding genomic
interval. Zero has height zero. Missing measurements draw no bar and remain
\code{NA} in \code{Gviz::values()}. Genomic gaps remain empty. Peak
aggregation and pixel collapsing are disabled. Peaks crossing a window edge
are clipped to their visible bases. Genes with unknown or mixed strands are
drawn without direction arrows, on a separate track when directed genes are
also present. The genome axis title identifies the chromosome, available
assembly, percentage range and height transformation. To use the selected
window, pass the start and end of \code{region} to
\code{Gviz::plotTracks()}. For a multipanel display use its \code{add}
argument when drawing into an existing grid viewport. For non-UCSC sequence
names, set \code{options(ucscChromosomeNames = FALSE)} around the Gviz plotting
call so Gviz keeps the supplied sequence names.
}
\examples{
if (requireNamespace("Gviz", quietly = TRUE)) {
  peaks <- parse_peak_ranges(c("chr3:100-115", "chr3:240-251", "chr3:370-383"))
  detected <- cbind(A = c(0.16, 0, NA), B = c(0.04, NA, 0.20))
  rownames(detected) <- names(peaks)
  region <- GenomicRanges::GRanges("chr3", IRanges::IRanges(75, 400))
  tracks <- peak_detection_tracks(detected, peaks, region, n = c(A = 25, B = 25))
  Gviz::plotTracks(tracks, from = IRanges::start(region), to = IRanges::end(region))
}
}
\seealso{\code{\link{parse_peak_ranges}}}
