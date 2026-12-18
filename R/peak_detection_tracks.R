#' Display peak detection by group at genomic coordinates
#'
#' Build locus tracks for measured peak detection at the original peak
#' intervals. The returned tracks can be passed to \code{Gviz::plotTracks()}
#' and combined with other Gviz tracks.
#'
#' @param detection A numeric matrix or \code{Matrix} with unique peak row names
#'   and group column names. Values give the proportion of units with a detected
#'   peak in each group. Supply \code{NA} for missing measurements.
#' @param peaks A \code{GRanges} with one-based, closed peak intervals. Range
#'   names match the row names of \code{detection}.
#' @param region One \code{GRanges} interval to display. By default the window
#'   spans the measured peaks on one chromosome.
#' @param n Optional named vector of nonnegative integer group denominators,
#'   printed next to the group names.
#' @param annotations Optional \code{GRanges} with a \code{track} metadata
#'   column.
#' @param exons Optional \code{GRanges} of exons, or one interval per gene span.
#' @param value_scale Units of the input values, either proportions in
#'   \code{[0, 1]} or percentages in \code{[0, 100]}.
#' @param transform Square-root or linear scaling of bar height.
#' @param max_percent Common upper limit in percent, including when the input is
#'   fractional.
#' @param fill Colour of the detection bars.
#'
#' @return A named list of Gviz tracks with \code{region}, \code{max_percent},
#'   \code{transform}, and \code{peaks} attributes.
#' @seealso \code{\link{parse_peak_ranges}}, \code{\link{plot_regulatory_locus}}
#' @export
peak_detection_tracks <- function(
  detection, peaks, region = NULL, n = NULL, annotations = NULL, exons = NULL,
  value_scale = c("fraction", "percent"), transform = c("sqrt", "identity"),
  max_percent = NULL, fill = "#39778E"
) {
  thisutils::check_r("Gviz", install = FALSE, verbose = FALSE, strict = TRUE)
  value_scale <- match.arg(value_scale)
  transform <- match.arg(transform)
  if (!(is.matrix(detection) || methods::is(detection, "Matrix")) || any(dim(detection) == 0L)) {
    stop("detection must be a nonempty peak-by-group matrix.", call. = FALSE)
  }
  check_names <- function(x, label) {
    if (is.null(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
      stop(label, " must have unique, nonempty names.", call. = FALSE)
    }
  }
  ids <- rownames(detection)
  groups <- colnames(detection)
  check_names(ids, "Peak rows")
  check_names(groups, "Group columns")
  peak_track_ranges(peaks, "peaks")
  keys <- names(peaks)
  if (is.null(keys)) {
    keys <- ranges_to_string(peaks)
    ids <- ranges_to_string(parse_peak_ranges(ids))
  }
  check_names(keys, "Peak intervals")
  check_names(ids, "Peak rows")
  index <- match(ids, keys)
  if (anyNA(index)) stop("Some peak rows have no matching interval in peaks.", call. = FALSE)
  peaks <- peaks[index]
  if (is.null(region)) {
    region <- range(peaks, ignore.strand = TRUE)
  }
  peak_track_ranges(region, "region")
  if (length(region) != 1L) stop("Specify one genomic interval in region.", call. = FALSE)
  chromosome <- as.character(GenomeInfoDb::seqnames(region))
  overlap <- function(x) {
    as.character(GenomeInfoDb::seqnames(x)) == chromosome &
      IRanges::start(x) <= IRanges::end(region) & IRanges::end(x) >= IRanges::start(region)
  }
  keep <- which(overlap(peaks))
  if (!length(keep)) stop("No measured peak overlaps region.", call. = FALSE)
  keep <- keep[order(IRanges::start(peaks)[keep], IRanges::end(peaks)[keep])]
  peaks <- peaks[keep]
  visible_peaks <- GenomicRanges::GRanges(chromosome, IRanges::IRanges(
    pmax(IRanges::start(peaks), IRanges::start(region)), pmin(IRanges::end(peaks), IRanges::end(region))
  ))
  values <- as.matrix(detection[keep, , drop = FALSE])
  names(peaks) <- rownames(values)
  names(visible_peaks) <- rownames(values)
  upper <- if (value_scale == "fraction") 1 else 100
  if (!is.numeric(values) || any(values < 0 | values > upper, na.rm = TRUE)) {
    stop("Detection in the requested region must be numeric and between 0 and ", upper, ".", call. = FALSE)
  }
  values[is.na(values)] <- NA_real_
  values <- values * (100 / upper)
  observed_max <- max(c(0, values), na.rm = TRUE)
  if (is.null(max_percent)) max_percent <- max(1, ceiling(round(observed_max, 12)))
  if (!is.numeric(max_percent) || length(max_percent) != 1L || !is.finite(max_percent) ||
      max_percent <= 0 || max_percent > 100 || observed_max > max_percent + 1e-12) {
    stop("max_percent must be in (0, 100] and cover all displayed observations.", call. = FALSE)
  }
  titles <- groups
  if (!is.null(n)) {
    check_names(names(n), "n")
    if (!is.numeric(n) || !all(groups %in% names(n))) {
      stop("n must supply a named denominator for every group.", call. = FALSE)
    }
    n <- n[groups]
    if (any(!is.na(n) & (!is.finite(n) | n < 0 | n != floor(n))) ||
        any(n == 0 & colSums(!is.na(values)) > 0L, na.rm = TRUE)) {
      stop("Supply nonnegative integer denominators. A zero denominator requires missing detection.", call. = FALSE)
    }
    known <- !is.na(n)
    titles[known] <- paste0(titles[known], " (", format(n[known], trim = TRUE, scientific = FALSE), ")")
  }
  if (!is.null(annotations)) peak_track_ranges(annotations, "annotations")
  if (!is.null(exons)) peak_track_ranges(exons, "exons")
  inputs <- Filter(Negate(is.null), list(peaks, region, annotations, exons))
  assemblies <- unique(unlist(lapply(inputs, function(x) unname(GenomeInfoDb::genome(x)[chromosome]))))
  assemblies <- assemblies[!is.na(assemblies) & nzchar(assemblies)]
  if (length(assemblies) > 1L) stop("Genome builds disagree on the selected chromosome.", call. = FALSE)
  assembly <- if (length(assemblies)) assemblies[[1L]] else NA_character_
  old <- options(ucscChromosomeNames = FALSE)
  on.exit(options(old), add = TRUE)
  height <- if (transform == "sqrt") function(x) sqrt(x) else identity
  tracks <- lapply(seq_along(groups), function(i) {
    track <- Gviz::DataTrack(
      range = visible_peaks,
      chromosome = chromosome, genome = assembly, name = gsub(" ", "\u00a0", titles[i], fixed = TRUE),
      type = "histogram", transformation = height, ylim = c(0, height(max_percent)),
      missingAsZero = FALSE, window = NULL, collapse = FALSE, min.width = 0, min.distance = 0,
      fill.histogram = fill, col.histogram = NA, lwd = 0, baseline = 0, col.baseline = "#BCC9CF",
      showAxis = FALSE, rotation.title = 0, fontcolor.title = "#253643", background.title = "white"
    )
    Gviz::values(track) <- matrix(values[, i], nrow = 1L, dimnames = list(groups[i], rownames(values)))
    track
  })
  names(tracks) <- groups
  if (length(annotations)) {
    annotations <- annotations[overlap(annotations)]
    tracks <- c(tracks, peak_track_annotations(annotations, chromosome, assembly))
  }
  if (length(exons)) {
    exons <- exons[as.character(GenomeInfoDb::seqnames(exons)) == chromosome]
    tracks <- c(tracks, peak_track_genes(exons, region, chromosome, assembly))
  }
  locus_label <- paste(c(chromosome, assemblies), collapse = "\u00a0")
  scale_label <- paste0("0-", format(max_percent, trim = TRUE), "%\u00a0(", if (transform == "sqrt") "sqrt" else "linear", ")")
  tracks <- c(tracks, list(axis = Gviz::GenomeAxisTrack(
    name = paste(locus_label, scale_label, sep = "\n"), showTitle = TRUE, rotation.title = 0,
    cex.title = 0.85, fontcolor.title = "#253643", background.title = "white"
  )))
  names(tracks) <- make.unique(names(tracks))
  attr(tracks, "region") <- region
  attr(tracks, "peaks") <- peaks
  attr(tracks, "max_percent") <- max_percent
  attr(tracks, "transform") <- transform
  tracks
}

peak_track_ranges <- function(x, label) {
  if (!methods::is(x, "GRanges") || any(IRanges::width(x) <= 0L | IRanges::start(x) < 1L)) {
    stop(label, " must be a GRanges of positive-width, one-based intervals.", call. = FALSE)
  }
}

peak_track_annotations <- function(x, chromosome, assembly) {
  if (!length(x)) return(list())
  track <- as.character(x$track)
  if (length(track) != length(x) || anyNA(track) || any(!nzchar(track))) {
    stop("annotations requires a nonempty 'track' label for each interval.", call. = FALSE)
  }
  labels <- if (is.null(x$label)) names(x) else as.character(x$label)
  if (is.null(labels)) labels <- rep("", length(x))
  labels[is.na(labels)] <- ""
  result <- lapply(unique(track), function(name) {
    select <- which(track == name)
    colour <- if (is.null(x$colour)) "#697C86" else unique(as.character(x$colour[select]))
    if (length(colour) != 1L || is.na(colour) || !nzchar(colour)) {
      stop("Supply one colour per annotation track.", call. = FALSE)
    }
    Gviz::AnnotationTrack(
      start = IRanges::start(x)[select], end = IRanges::end(x)[select], chromosome = chromosome,
      genome = assembly, name = name, id = labels[select], group = as.character(seq_along(select)),
      groupAnnotation = "id", showId = any(nzchar(labels[select])), just.group = "right",
      stacking = "squish", shape = "box", fill = colour, col = NA, collapse = FALSE,
      min.width = 0, min.distance = 0, fontcolor.group = colour, rotation.title = 0,
      fontcolor.title = "#253643", background.title = "white"
    )
  })
  stats::setNames(result, unique(track))
}

peak_track_genes <- function(x, region, chromosome, assembly) {
  if (!length(x)) return(list())
  gene <- as.character(x$gene)
  if (length(gene) != length(x) || anyNA(gene) || any(!nzchar(gene))) {
    stop("exons requires a nonempty 'gene' name for each interval.", call. = FALSE)
  }
  by_gene <- split(seq_along(x), gene)
  spans_region <- vapply(by_gene, function(i) {
    min(IRanges::start(x)[i]) <= IRanges::end(region) && max(IRanges::end(x)[i]) >= IRanges::start(region)
  }, logical(1))
  x <- x[gene %in% names(by_gene)[spans_region]]
  if (!length(x)) return(list())
  x$gene <- as.character(x$gene)
  if (is.null(x$transcript)) x$transcript <- x$gene
  if (anyNA(x$transcript) || any(!nzchar(x$transcript))) {
    stop("Supplied transcript identifiers must be nonempty.", call. = FALSE)
  }
  transcripts <- unique(data.frame(gene = x$gene, transcript = x$transcript))
  if (anyDuplicated(transcripts$transcript)) stop("Each transcript must belong to one gene.", call. = FALSE)
  x$symbol <- x$gene
  x$feature <- "exon"
  x$exon <- ranges_to_string(x)
  gene_strands <- split(as.character(GenomicRanges::strand(x)), x$gene)
  directed <- vapply(gene_strands, function(s) length(unique(s)) == 1L && s[1L] != "*", logical(1))
  parts <- Filter(length, list(x[x$gene %in% names(directed)[directed]], x[x$gene %in% names(directed)[!directed]]))
  result <- lapply(parts, function(part) {
    labels <- unique(part$gene)
    arrows <- directed[[labels[1L]]]
    title <- if (length(labels) > 1L) "Genes" else if (arrows) {
      paste0(labels, " (", gene_strands[[labels]][1L], ")")
    } else labels
    Gviz::GeneRegionTrack(
      range = part, genome = assembly, chromosome = chromosome, name = title, collapseTranscripts = "meta",
      shape = if (arrows) c("smallArrow", "box") else "box",
      transcriptAnnotation = "symbol", showId = length(labels) > 1L, just.group = "above", stacking = "squish",
      min.width = 0, min.distance = 0, fill = "#415A70", col = "#415A70", col.line = "#415A70",
      rotation.title = 0, fontcolor.title = "#253643", background.title = "white"
    )
  })
  stats::setNames(result, c("genes", "genes_unstranded")[seq_along(result)])
}
