test_that("publication-grade plotting helpers build and render valid ggplot objects", {
  edges <- data.frame(
    regulator = c("TF1", "TF1", "TF2"),
    target = c("G1", "G2", "G1"),
    weight = c(0.45, -0.30, 0.25),
    stringsAsFactors = FALSE
  )
  nodes <- data.frame(
    name = c("TF1", "TF2", "G1", "G2"),
    state = c("StateA", "StateB", "StateA", "StateB"),
    is_tf = c(1L, 1L, 0L, 0L),
    size = c(5, 4, 2, 2),
    stringsAsFactors = FALSE
  )
  p_circ <- plot_circular_network(edges, nodes = nodes)
  expect_s3_class(p_circ, "ggplot")
  expect_silent(ggplot2::ggplot_build(p_circ))

  p_circ_auto <- plot_circular_network(edges, nodes = NULL, tf_nodes = "TF1")
  expect_silent(ggplot2::ggplot_build(p_circ_auto))

  cov_df <- data.frame(
    group = rep(c("Control", "Perturbed"), each = 10L),
    start = rep(seq(1000000, 1090000, by = 10000), 2L),
    end = rep(seq(1005000, 1095000, by = 10000), 2L),
    cpm = c(seq(1, 10), seq(0.5, 5, length.out = 10L)),
    stringsAsFactors = FALSE
  )
  peaks_df <- data.frame(
    start = c(1015000, 1055000),
    end = c(1017000, 1057000),
    selected = c(TRUE, NA)
  )
  exons_df <- data.frame(start = c(1070000, 1080000), end = c(1072000, 1085000))
  binding_df <- data.frame(start = 1015500, end = 1016500)
  motifs_df <- data.frame(start = 1015900, end = 1015915)
  p_loc <- plot_regulatory_locus(
    coverage = cov_df,
    peaks = peaks_df,
    exons = exons_df,
    tss = 1070000,
    chrom = "chr5",
    gene = "GENE1",
    binding = binding_df,
    motifs = motifs_df
  )
  expect_s3_class(p_loc, "ggplot")
  expect_silent(ggplot2::ggplot_build(p_loc))

  p_loc_empty <- plot_regulatory_locus(
    coverage = cov_df,
    peaks = peaks_df[0, , drop = FALSE],
    exons = exons_df,
    tss = 1070000,
    chrom = "chr5",
    gene = "GENE1"
  )
  expect_silent(ggplot2::ggplot_build(p_loc_empty))

  meta_df <- data.frame(
    bin_mid = rep(c(-2000, -1000, 0, 1000, 2000), 2L),
    pct = c(2, 4, 12, 4, 2, 1.5, 2, 3, 2, 1.5),
    se = rep(0.4, 10L),
    group = rep(c("multiCSN selected", "Unselected motif"), each = 5L),
    panel = rep("SOX5", 10L),
    stringsAsFactors = FALSE
  )
  p_meta <- plot_peak_metaprofile(meta_df, facet_col = "panel")
  expect_s3_class(p_meta, "ggplot")
  expect_silent(ggplot2::ggplot_build(p_meta))

  curve_df <- data.frame(
    pseudotime = seq(10, 50, length.out = 10L),
    beta = seq(-0.1, 0.3, length.out = 10L),
    q05 = seq(-0.15, 0.22, length.out = 10L),
    q95 = seq(-0.05, 0.38, length.out = 10L),
    cell_type = "RG",
    pair = "TF1 -> G1",
    stringsAsFactors = FALSE
  )
  p_cur <- plot_within_state_curves(curve_df, facet_col = "pair")
  expect_s3_class(p_cur, "ggplot")
  expect_silent(ggplot2::ggplot_build(p_cur))
})
