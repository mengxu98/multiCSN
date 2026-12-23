test_that("within-state conditional spline dynamics recovers varying coefficient", {
  set.seed(123)
  n <- 320L
  pt <- seq(0, 100, length.out = n)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  true_beta1 <- -0.4 + 0.8 * (pt / 100)
  y <- true_beta1 * x1 + 0.35 * x2 + stats::rnorm(n, sd = 0.25)

  pred <- Matrix::Matrix(cbind(TF1 = x1, TF2 = x2), sparse = TRUE)
  resp <- Matrix::Matrix(cbind(G1 = y), sparse = TRUE)
  des <- build_spline_design(pt, rule = "quantile", points = 21L)
  edges <- data.frame(
    regulator = c("TF1", "TF2"),
    target = c("G1", "G1"),
    static_beta = c(0.1, 0.35),
    stringsAsFactors = FALSE
  )

  fit <- fit_within_state_dynamics(
    predictors = pred,
    response = resp,
    edges = edges,
    basis = des$basis,
    grid_basis = des$grid_basis,
    grid = des$grid,
    cores = 1L
  )

  expect_s3_class(fit, "data.table")
  expect_equal(nrow(fit), 2L)
  expect_true(all(fit$status == "ok"))
  expect_true(all(fit$estimable))
  expect_true("change_time" %in% names(fit))

  r1 <- fit[regulator == "TF1"]
  r2 <- fit[regulator == "TF2"]
  expect_gt(r1$delta, 0.4)
  expect_gt(r1$delta_bic_dynamic, 20)
  expect_lt(abs(r2$delta), 0.25)

  # Parallel block execution matches single-core exactly
  fit_par <- fit_within_state_dynamics(
    predictors = pred,
    response = resp,
    edges = edges,
    basis = des$basis,
    grid_basis = des$grid_basis,
    grid = des$grid,
    cores = 2L,
    block_size = 1L
  )
  expect_equal(fit_par$delta, fit$delta, tolerance = 1e-12)
  expect_equal(
    fit_par$delta_bic_dynamic,
    fit$delta_bic_dynamic,
    tolerance = 1e-12
  )

  # Empty edges return valid typed 0-row table
  empty_fit <- fit_within_state_dynamics(
    predictors = pred,
    response = resp,
    edges = edges[0, , drop = FALSE],
    basis = des$basis,
    grid_basis = des$grid_basis
  )
  expect_equal(nrow(empty_fit), 0L)
  expect_true(all(
    c(
      "regulator",
      "target",
      "delta_bic_dynamic",
      "change_time",
      "estimable"
    ) %in%
      names(empty_fit)
  ))

  # Boundary checks catch dimension and grid mismatches
  expect_error(
    fit_within_state_dynamics(
      pred,
      resp[1:100, , drop = FALSE],
      edges,
      des$basis,
      des$grid_basis
    ),
    "same number of rows"
  )
  expect_error(
    fit_within_state_dynamics(
      pred,
      resp,
      edges,
      des$basis,
      des$grid_basis[1, , drop = FALSE]
    ),
    "at least 2 rows"
  )

  # [0, 1] scaled pseudotime density rule stays within data range
  des_unit <- build_spline_design(pt / 100, rule = "density", minimum = 5L)
  expect_gte(des_unit$design$reported_from, 0)
  expect_lte(des_unit$design$reported_to, 1)

  boot_rows <- stratified_bootstrap_rows(pt, strata = 5L)
  expect_length(boot_rows, n)
  expect_true(all(boot_rows >= 1L & boot_rows <= n))

  boot_fit <- fit_within_state_dynamics(
    predictors = pred,
    response = resp,
    edges = edges,
    basis = des$basis,
    grid_basis = des$grid_basis,
    grid = des$grid,
    rows = boot_rows,
    cores = 1L
  )
  expect_true(all(boot_fit$status == "ok"))
})
