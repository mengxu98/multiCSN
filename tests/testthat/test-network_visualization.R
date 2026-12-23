test_that("heatmap conversion preserves filtered values and numeric gene order", {
  weights <- matrix(
    seq_len(9),
    3,
    dimnames = list(
      c("g10", "g2", "g1"),
      c("g10", "g2", "g1")
    )
  )
  weights["g2", "g1"] <- -4
  converted <- network_to_heatmap_matrix(
    weights,
    regulators = c("g10", "g2"),
    targets = c("g10", "g1"),
    switch_matrix = FALSE
  )
  expect_identical(rownames(converted), c("g2", "g10"))
  expect_identical(colnames(converted), c("g1", "g10"))
  expect_equal(converted, weights[c("g2", "g10"), c("g1", "g10")])
})

test_that("network ranking excludes zero and missing weights before node filtering", {
  edges <- data.frame(
    regulator = c("g10", "g2", "g2", "g10"),
    target = c("g1", "g1", "zero", "missing"),
    weight = c(-2, 3, 0, NA_real_)
  )
  ranked <- compute_betweenness_degree(
    list(state = edges),
    regulators = "g10",
    targets = c("g1", "zero", "missing")
  )$state
  expect_setequal(ranked$gene, c("g10", "g1"))
  expect_identical(ranked$gene[ranked$is_regulator], "g10")
})

test_that("anchored windows retain their own nodes and labels", {
  skip_if_not_installed("ggnetwork")
  edges <- expand.grid(
    target = c("g1", "g2"),
    celltype = c("early", "late"),
    stringsAsFactors = FALSE
  )
  edges$regulator <- "TF"
  edges$weight <- c(1, -2, 2, -1)
  plot <- suppressWarnings(plot_dynamic_networks(
    edges[c("regulator", "target", "weight", "celltype")],
    layout = "anchor",
    align_nodes = TRUE,
    plot_type = "ggplot"
  ))
  for (i in 2:4) {
    data <- plot$layers[[i]]$layer_data(plot$data)
    expect_setequal(as.character(data$celltype), c("early", "late"))
    expect_equal(sum(data$celltype == "early"), sum(data$celltype == "late"))
  }
})

test_that("PageRank selects genes by identifier with or without specified regulators", {
  skip_if_not_installed("ggnetwork")
  skip_if_not_installed("igraph")
  skip_if_not_installed("patchwork")
  edges <- data.frame(
    regulator = c("A", "A", "B", "C"),
    target = c("B", "C", "D", "D"),
    weight = c(0.9, 0.5, 0.4, 0.3)
  )
  withr::local_pdf(NULL)
  ranks <- data.frame(
    gene = c("D", "B", "A", "C"),
    page_rank = c(0.1, 0.2, 0.4, 0.3)
  )
  plot <- plot_top_features(list(S1 = edges), method = "page_rank")
  expect_s3_class(plot[[1]], "ggplot")
  fixed <- plot_top_features(
    list(S1 = edges),
    regulators = "A",
    method = "page_rank"
  )
  expect_setequal(fixed[[1]]$layers[[1]]$data$name, c("A", "B", "C"))
  selected <- plot_top_features(
    list(S1 = edges),
    gene_ranks = list(S1 = ranks),
    method = "page_rank",
    regulators_num = 1L,
    targets_num = 1L
  )
  expect_setequal(selected[[1]]$layers[[1]]$data$name, c("A", "C"))
  top <- select_target_networks(
    list(S1 = edges),
    "D",
    list(S1 = ranks),
    "page_rank",
    1L
  )
  expect_identical(top$S1$regulator, "C")
  expect_error(
    plot_top_features(list(S1 = edges), regulators = "absent"),
    "No edges"
  )
})
