check_layered_outputs <- function(object) {
  expect_setequal(get_attribute(object, attribute = "celltypes"), c("A", "B"))
  expect_true(length(get_attribute(object, attribute = "tfs")) > 0L)

  root <- tempfile("layered-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  output <- file.path(root, "A")
  unrelated <- file.path(root, ".A.partial", "tables")
  dir.create(unrelated, recursive = TRUE)
  writeLines("preserve me", file.path(unrelated, "keep.txt"))
  fit <- fit_layered_network(
    object,
    cell_group = "A",
    preset = "state",
    output_dir = output,
    verbose = FALSE
  )
  expect_true(validate_network_endpoints(output))
  expect_identical(readLines(file.path(unrelated, "keep.txt")), "preserve me")
  expect_setequal(
    list.files(root, all.files = TRUE, no.. = TRUE),
    c(".A.partial", "A")
  )
  expect_true(all(file.exists(fit$paths)))
  expect_identical(fit$settings$tf_region_scope, "domain_peaks")
  expect_true(fit$settings$sort_regulators)
  expect_error(
    fit_layered_network(
      object,
      cell_group = "A",
      output_dir = output,
      verbose = FALSE
    ),
    "will not be overwritten"
  )
  in_memory <- fit_layered_network(
    object,
    cell_group = "A",
    min_detected = 0L,
    tf_region_scope = "domain_peaks",
    sort_regulators = TRUE,
    verbose = FALSE
  )
  expect_identical(in_memory$tf_gene, fit$tf_gene)
  expect_identical(in_memory$triplets, fit$triplets)
  positional <- fit_layered_network(
    object,
    "A",
    in_memory$cells,
    NULL,
    NULL,
    0L,
    3L,
    1e5,
    0L,
    "domain_peaks",
    FALSE,
    FALSE,
    1024L,
    256L,
    NULL,
    1e-10,
    TRUE,
    1L,
    NULL,
    FALSE,
    "multiCSN",
    FALSE
  )
  expect_identical(positional$cells, in_memory$cells)
  expect_identical(positional$tf_gene, in_memory$tf_gene)
  expect_false(positional$settings$verbose)

  timepoint <- fit_layered_network(
    object,
    cell_group = "B",
    preset = "timepoint",
    min_detected = 5L,
    verbose = FALSE
  )
  expect_identical(timepoint$settings$min_detected, 5L)
  expect_identical(timepoint$settings$tf_region_scope, "motif_peaks")
  expect_true(timepoint$settings$renormalize)
  empty <- fit_layered_network(
    object,
    cell_group = "A",
    preset = "state",
    min_peak_cells = 1000L,
    verbose = FALSE
  )
  expect_true(all(empty$summary$selected == 0L))
  expect_identical(nrow(empty$accounting$tf_region), 0L)
  empty_motif <- fit_layered_network(
    object,
    cell_group = "A",
    tf_region_scope = "motif_peaks",
    min_peak_cells = 1000L,
    verbose = FALSE
  )
  expect_true(all(empty_motif$summary$selected == 0L))
  empty_path <- file.path(root, "empty")
  write_network_endpoints(empty, empty_path)
  expect_true(validate_network_endpoints(empty_path))
  constant_tfs <- object
  data <- SeuratObject::LayerData(constant_tfs, assay = "RNA", layer = "data")
  data[get_attribute(constant_tfs, attribute = "tfs"), ] <- 1
  constant_tfs <- SeuratObject::SetAssayData(
    constant_tfs,
    assay = "RNA",
    layer = "data",
    new.data = data
  )
  no_tf_fit <- fit_layered_network(
    constant_tfs,
    cell_group = "A",
    preset = "state",
    verbose = FALSE
  )
  expect_identical(nrow(no_tf_fit$tf_gene), 0L)
  expect_identical(nrow(no_tf_fit$tf_region), 0L)
  expect_identical(nrow(no_tf_fit$triplets), 0L)
  expect_true(nrow(no_tf_fit$region_gene) > 0L)
  expect_true(all(
    no_tf_fit$accounting$tf_gene$status == "no_variable_candidate"
  ))
  expect_true(all(no_tf_fit$accounting$tf_gene$n_selected == 0L))
  no_tf_path <- file.path(root, "no-variable-tf")
  write_network_endpoints(no_tf_fit, no_tf_path)
  expect_true(validate_network_endpoints(no_tf_path))
}

test_that("prepare_candidates and fit_layered_network run end to end", {
  skip_on_cran()
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  genome <- getExportedValue(
    "BSgenome.Hsapiens.UCSC.hg38",
    "BSgenome.Hsapiens.UCSC.hg38"
  )
  object <- prepare_candidates(
    multiome_fixture(),
    group.by = "celltype",
    genome = genome,
    verbose = FALSE
  )
  check_layered_outputs(object)
})

test_that("layered outputs work with a fixed motif catalogue", {
  object <- multiome_fixture()
  object <- initiate_object(
    object,
    group.by = "celltype",
    targets = rownames(object[["RNA"]]),
    filter_mode = "unfiltered",
    filter_by = "aggregate",
    rna_assay = "RNA",
    peak_assay = "ATAC",
    verbose = FALSE
  )
  tfs <- head(rownames(object[["RNA"]]), 10L)
  peaks <- rownames(object[["ATAC"]])
  motifs <- paste0("motif", seq_along(tfs))
  regions <- NetworkRegions(object)
  regions@motifs2tfs <- Matrix::Diagonal(length(tfs), x = 1)
  dimnames(regions@motifs2tfs) <- list(motifs, tfs)
  set.seed(17)
  hits <- matrix(
    stats::rbinom(length(peaks) * length(tfs), 1, 0.35),
    nrow = length(peaks),
    dimnames = list(peaks, motifs)
  )
  regions@motifs <- methods::new(
    "Motif",
    data = Matrix::Matrix(hits, sparse = TRUE)
  )
  object <- csn_set_regions(csn_set(object, "tfs", tfs), regions)
  check_layered_outputs(object)
})

test_that("presets are validated", {
  expect_error(layered_preset("weekly"), "should be one of")
  expect_identical(layered_preset("timepoint")$min_detected, 20L)
})
