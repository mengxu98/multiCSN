test_that("native tracks preserve peak identity, clipped coordinates, denominators and missing groups", {
  skip_if_not_installed("Gviz")
  peaks <- GenomicRanges::GRanges(
    c("chr3", "chr8", "chr3", "chr3"),
    IRanges::IRanges(
      c(195, 180, 290, 75),
      c(205, 200, 340, 115)
    )
  )
  names(peaks) <- c("mid", "elsewhere", "right", "left")
  region <- GenomicRanges::GRanges("chr3", IRanges::IRanges(100, 300))
  detection <- cbind(
    B = c(0, 0.4, NA, 0.16),
    A = c(0.09, 0.2, 0, NA),
    Missing = rep(NA_real_, 4)
  )
  rownames(detection) <- c("right", "elsewhere", "mid", "left")
  tracks <- peak_detection_tracks(
    detection,
    peaks,
    region,
    n = c(A = 100, Missing = 0, B = 25),
    max_percent = 25
  )
  expect_named(tracks, c("B", "A", "Missing", "axis"))
  expect_s4_class(tracks$B, "DataTrack")
  expect_equal(as.numeric(Gviz::values(tracks$B)), c(16, NA, 0))
  expect_equal(as.numeric(Gviz::values(tracks$A)), c(NA, 0, 9))
  expect_identical(as.numeric(Gviz::values(tracks$Missing)), rep(NA_real_, 3))
  expect_identical(colnames(Gviz::values(tracks$B)), c("left", "mid", "right"))
  expect_equal(as.numeric(GenomicRanges::score(tracks$B)), c(4, NA, 0))
  expect_equal(Gviz::displayPars(tracks$A)$ylim, c(0, 5))
  expect_equal(Gviz::displayPars(tracks$Missing)$ylim, c(0, 5))
  expect_equal(IRanges::start(IRanges::ranges(tracks$A)), c(100, 195, 290))
  expect_equal(IRanges::end(IRanges::ranges(tracks$A)), c(115, 205, 300))
  expect_equal(IRanges::start(attr(tracks, "peaks")), c(75, 195, 290))
  expect_equal(as.character(Gviz::chromosome(tracks$B)), "chr3")
  expect_identical(as.character(names(tracks$Missing)), "Missing\u00a0(0)")
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  expect_no_error(tryCatch(
    Gviz::plotTracks(tracks, from = 100, to = 300),
    finally = grDevices::dev.off()
  ))
  expect_gt(file.info(path)$size, 0)
  unlink(path)
  expect_error(peak_detection_tracks(detection, peaks), "one genomic interval")
  expect_error(
    peak_detection_tracks(detection, peaks, region, max_percent = 10),
    "cover"
  )
  expect_error(
    peak_detection_tracks(
      detection,
      peaks,
      region,
      n = c(A = 100, B = 0, Missing = 0)
    ),
    "zero denominator"
  )
})

test_that("genomic annotations keep overlapping genes, unknown strands and raw linear scale", {
  skip_if_not_installed("Gviz")
  peaks <- GenomicRanges::GRanges(
    "chr3",
    IRanges::IRanges(c(120, 200), c(130, 210))
  )
  detection <- matrix(
    c(0, 25),
    ncol = 1,
    dimnames = list(c("chr3:120-130", "chr3_200_210"), "Test")
  )
  exons <- GenomicRanges::GRanges(
    "chr3",
    IRanges::IRanges(
      c(40, 350, 130, 210, 145, 200, 450),
      c(45, 360, 140, 220, 150, 206, 500)
    ),
    strand = c("+", "+", "-", "-", "*", "*", "*"),
    gene = c(
      "Intronic",
      "Intronic",
      "Reverse",
      "Reverse",
      "Unknown",
      "Unknown",
      "Outside"
    )
  )
  annotations <- GenomicRanges::GRanges(
    "chr3",
    IRanges::IRanges(c(119, 199, 450), c(130, 210, 480)),
    track = c("TF", "TF", "Other"),
    label = c("P1", "P2", "P3")
  )
  tracks <- peak_detection_tracks(
    detection,
    peaks,
    annotations = annotations,
    exons = exons,
    value_scale = "percent",
    transform = "identity"
  )
  expect_equal(IRanges::start(attr(tracks, "region")), 120L)
  expect_equal(IRanges::end(attr(tracks, "region")), 210L)
  expect_equal(attr(tracks, "max_percent"), 25)
  expect_match(names(tracks$axis), "0-25%.*linear")
  expect_equal(as.numeric(GenomicRanges::score(tracks$Test)), c(0, 25))
  expect_named(tracks, c("Test", "TF", "genes", "genes_unstranded", "axis"))
  expect_equal(IRanges::start(tracks$TF), c(119L, 199L))
  expect_setequal(
    as.character(Gviz::gene(tracks$genes)),
    c("Intronic", "Reverse")
  )
  expect_setequal(as.character(Gviz::strand(tracks$genes)), c("+", "-"))
  expect_setequal(as.character(Gviz::gene(tracks$genes_unstranded)), "Unknown")
  expect_identical(Gviz::displayPars(tracks$genes_unstranded)$shape, "box")
  expect_true("smallArrow" %in% Gviz::displayPars(tracks$genes)$shape)
  region <- attr(tracks, "region")
  GenomeInfoDb::genome(region) <- "hg38"
  GenomeInfoDb::genome(peaks) <- "hg19"
  expect_error(
    peak_detection_tracks(detection, peaks, region, value_scale = "percent"),
    "builds disagree"
  )
  expect_error(peak_detection_tracks(detection, peaks), "between 0 and 1")
})

test_that("non-UCSC chromosomes are preserved without changing the caller's option", {
  skip_if_not_installed("Gviz")
  peaks <- GenomicRanges::GRanges("scaffold7", IRanges::IRanges(110, 140))
  names(peaks) <- "P"
  detection <- matrix(0.07, dimnames = list("P", "A"))
  previous <- getOption("ucscChromosomeNames")
  tracks <- peak_detection_tracks(detection, peaks)
  expect_identical(getOption("ucscChromosomeNames"), previous)
  expect_identical(Gviz::chromosome(tracks$A), "scaffold7")
  expect_equal(attr(tracks, "max_percent"), 7)
  old <- options(ucscChromosomeNames = FALSE)
  on.exit(options(old), add = TRUE)
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  expect_no_error(tryCatch(
    Gviz::plotTracks(tracks, from = 100, to = 150),
    finally = grDevices::dev.off()
  ))
  unlink(path)
})
