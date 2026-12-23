test_that("regulons rank distinct signed targets and retain tied supporting regions", {
  network <- data.frame(
    regulator = c(rep("TF1", 8), rep("TF2", 3), rep("TF3", 2)),
    target = c(rep("G1", 6), "G2", "G3", "G1", "G2", "G3", "G1", "G2"),
    weight = c(
      0.8,
      0.8,
      0.8,
      0.2,
      0.8,
      -0.7,
      0.8,
      -0.5,
      0.5,
      0.4,
      0.4,
      0.9,
      0.8
    ),
    region = c("r2", "r1", "r2", "r3", NA, "r2", "", "r4", rep("r1", 5)),
    context = c(2L, 1L, 2L, 1L, 3L, 1L, 1L, NA_integer_, rep(1L, 5))
  )
  result <- prioritize_regulons(network, min_targets = 1L)
  expect_identical(result$regulons$regulator, c("TF2", "TF3", "TF1", "TF1"))
  expect_identical(result$regulons$direction, c(1L, 1L, 1L, -1L))
  expect_identical(result$regulons$n_targets, c(3L, 2L, 2L, 2L))
  expect_equal(result$regulons$median_abs_weight, c(0.4, 0.85, 0.8, 0.6))

  targets <- subset(result$targets, regulator == "TF1")
  expect_identical(targets$target, c("G1", "G2", "G1", "G3"))
  expect_identical(targets$rank, c(1L, 2L, 1L, 2L))
  expect_equal(targets$weight, c(0.8, 0.8, -0.7, -0.5))
  expect_identical(targets$n_regions, c(3L, 0L, 1L, 1L))
  expect_identical(targets$n_contexts, c(3L, 1L, 1L, 0L))
  expect_identical(
    targets$best_regions,
    list(c("r1", "r2"), character(), "r2", "r4")
  )
  expect_identical(
    prioritize_regulons(network[13:1, ], min_targets = 1L),
    result
  )
  repeated <- rbind(network, network[rep(1:5, 4L), ])
  expect_identical(prioritize_regulons(repeated, min_targets = 1L), result)
  expect_identical(
    prioritize_regulons(data.table::as.data.table(network), min_targets = 1L),
    result
  )
})

test_that("supplied scores rank eligible signs and leave missing scores unranked", {
  network <- data.frame(
    regulator = c(
      "TF1",
      "TF1",
      "TF1",
      "TF2",
      "TF2",
      "TF3",
      "TF4",
      "TF4",
      "TF0"
    ),
    target = c("a", "b", "c", "a", "b", "a", "a", "b", "a"),
    support = c(0.4, 0.3, -0.2, 0.8, 0.7, 0.9, 0.5, 0.4, 0.7)
  )
  scores <- data.frame(
    regulator = c("TF1", "TF1", "TF2", "TF0", "absent"),
    direction = c(-1L, 1L, 1L, 1L, 1L),
    score = c(0.5, -0.1, -0.1, 0.99, 1)
  )
  result <- prioritize_regulons(
    network,
    "support",
    min_targets = 2,
    scores = scores
  )
  expect_identical(result$regulons$regulator, c("TF2", "TF1", "TF4"))
  expect_identical(result$regulons$rank, c(1L, 2L, NA_integer_))
  expect_identical(result$regulons$score, c(-0.1, -0.1, NA_real_))
  expect_identical(result$targets$n_regions, rep(NA_integer_, 6L))
  expect_identical(result$targets$n_contexts, rep(NA_integer_, 6L))
  expect_identical(result$targets$best_regions, rep(list(character()), 6L))

  all_signed <- prioritize_regulons(
    network,
    "support",
    min_targets = 1,
    scores = scores
  )
  expect_identical(
    utils::head(all_signed$regulons$regulator, 2L),
    c("TF0", "TF1")
  )
  expect_identical(utils::head(all_signed$regulons$direction, 2L), c(1L, -1L))

  limited <- prioritize_regulons(
    network,
    "support",
    2L,
    scores,
    top_tfs = 4L,
    top_targets = 1L
  )
  expect_equal(limited$regulons, result$regulons[1:2, ])
  expect_identical(limited$targets$target, c("a", "a"))
  expect_identical(limited$targets$rank, c(1L, 1L))
  expect_identical(limited$regulons$n_targets, c(2L, 2L))
  expect_identical(limited$targets$weight, c(0.8, 0.4))

  empty_scores <- prioritize_regulons(network, "support", 2L, scores[0, ])
  expect_true(all(is.na(empty_scores$regulons$rank)))
  expect_identical(empty_scores$regulons$regulator, c("TF1", "TF2", "TF4"))
})

test_that("input validation and empty selections preserve predictable output types", {
  network <- data.frame(
    regulator = factor("TF1"),
    target = factor("G1"),
    weight = 0.8
  )
  scores <- data.frame(regulator = "TF1", direction = 1L, score = 0.1)
  empty <- prioritize_regulons(network[0, ])
  expect_identical(prioritize_regulons(network, min_targets = 2L), empty)
  expect_identical(
    prioritize_regulons(network, min_targets = 1L, top_tfs = 0L),
    empty
  )
  expect_identical(
    prioritize_regulons(
      network,
      min_targets = 1L,
      scores = scores[0, ],
      top_tfs = 1L
    ),
    empty
  )
  no_targets <- prioritize_regulons(network, min_targets = 1L, top_targets = 0L)
  expect_identical(no_targets$targets, empty$targets)
  expect_identical(no_targets$regulons$n_targets, 1L)
  expect_type(empty$regulons$rank, "integer")
  expect_type(empty$targets$best_regions, "list")

  expect_error(
    prioritize_regulons(network, weight_column = "missing"),
    "data frame with columns"
  )
  for (bad_weight in list(0, Inf, NA_real_, "0.8")) {
    expect_error(
      prioritize_regulons(transform(network, weight = bad_weight)),
      "finite, nonzero"
    )
  }
  expect_error(
    prioritize_regulons(transform(network, target = "")),
    "non-empty identifiers"
  )
  expect_error(
    prioritize_regulons(network, scores = rbind(scores, scores)),
    "one row"
  )
  expect_error(
    prioritize_regulons(network, scores = transform(scores, direction = 0L)),
    "only -1 or 1"
  )
  expect_error(
    prioritize_regulons(network, scores = transform(scores, score = NaN)),
    "finite numbers"
  )
  expect_error(prioritize_regulons(network, min_targets = 0L), "min_targets")
  expect_error(prioritize_regulons(network, top_tfs = 1.5), "top_tfs")
  expect_error(
    prioritize_regulons(network, top_targets = NA_integer_),
    "top_targets"
  )
})
