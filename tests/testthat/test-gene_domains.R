testthat::test_that("find_peaks_near_genes collapses strand-aware gene bodies without gap leakage", {
  genes <- GenomicRanges::GRanges(
    seqnames = c("chr1", "chr1", "chr1", "chr2", "chr2", "chr2", "chr3"),
    ranges = IRanges::IRanges(
      start = c(200000L, 210000L, 250000L, 500000L, 520000L, 600000L, 300000L),
      end = c(210000L, 250000L, 260000L, 520000L, 600000L, 610000L, 310000L)
    ),
    strand = c("+", "*", "+", "-", "*", "-", "*"),
    gene_name = c(
      "G_PLUS",
      "G_PLUS",
      "G_PLUS",
      "G_MINUS",
      "G_MINUS",
      "G_MINUS",
      "G_UNSTR"
    ),
    type = c("exon", "gap", "exon", "exon", "gap", "exon", "exon")
  )
  peaks <- GenomicRanges::GRanges(
    seqnames = c(
      "chr1",
      "chr1",
      "chr1",
      "chr2",
      "chr2",
      "chr2",
      "chr3",
      "chr3"
    ),
    ranges = IRanges::IRanges(
      start = c(
        120000L,
        230000L,
        310000L,
        450000L,
        550000L,
        670000L,
        250000L,
        350000L
      ),
      end = c(
        121000L,
        231000L,
        311000L,
        451000L,
        551000L,
        671000L,
        251000L,
        351000L
      )
    )
  )

  hit_up <- multiCSN::find_peaks_near_genes(
    peaks,
    genes,
    method = "Signac",
    upstream = 100000,
    downstream = 0
  )
  mat_up <- as.matrix(hit_up)

  testthat::expect_equal(unname(mat_up["chr1-120000-121000", "G_PLUS"]), 1)
  testthat::expect_equal(unname(mat_up["chr1-230000-231000", "G_PLUS"]), 1)
  testthat::expect_equal(unname(mat_up["chr1-310000-311000", "G_PLUS"]), 0)

  testthat::expect_equal(unname(mat_up["chr2-450000-451000", "G_MINUS"]), 0)
  testthat::expect_equal(unname(mat_up["chr2-550000-551000", "G_MINUS"]), 1)
  testthat::expect_equal(unname(mat_up["chr2-670000-671000", "G_MINUS"]), 1)

  testthat::expect_equal(unname(mat_up["chr3-250000-251000", "G_UNSTR"]), 1)
  testthat::expect_equal(unname(mat_up["chr3-350000-351000", "G_UNSTR"]), 0)

  hit_sym <- multiCSN::find_peaks_near_genes(
    peaks,
    genes,
    method = "Signac",
    upstream = 100000,
    downstream = 100000
  )
  mat_sym <- as.matrix(hit_sym)
  testthat::expect_equal(unname(mat_sym["chr1-310000-311000", "G_PLUS"]), 1)
  testthat::expect_equal(unname(mat_sym["chr2-450000-451000", "G_MINUS"]), 1)
  testthat::expect_equal(unname(mat_sym["chr2-670000-671000", "G_MINUS"]), 1)

  hit_tss <- multiCSN::find_peaks_near_genes(
    peaks,
    genes,
    method = "Signac",
    upstream = 100000,
    downstream = 0,
    only_tss = TRUE
  )
  mat_tss <- as.matrix(hit_tss)
  testthat::expect_equal(unname(mat_tss["chr1-120000-121000", "G_PLUS"]), 1)
  testthat::expect_equal(unname(mat_tss["chr1-230000-231000", "G_PLUS"]), 0)
  testthat::expect_equal(unname(mat_tss["chr2-670000-671000", "G_MINUS"]), 1)
  testthat::expect_equal(unname(mat_tss["chr2-550000-551000", "G_MINUS"]), 0)
})
