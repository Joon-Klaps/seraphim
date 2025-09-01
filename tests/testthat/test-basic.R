context("basic functionality")

# Ensure the package R code is sourced for tests run from the repo
if (file.exists(file.path("R", "seraphim.R"))) sys.source(file.path("R", "seraphim.R"), envir = environment())

# Helper: ensure functions are available in the test environment
ensure_fn <- function(name) {
  if (!exists(name, mode = "function")) {
    if ("seraphim" %in% loadedNamespaces()) {
      assign(name, getExportedValue("seraphim", name), envir = parent.frame())
    } else if (file.exists(file.path("R", "seraphim.R"))) {
      source(file.path("R", "seraphim.R"), local = parent.frame())
    }
  }
}

ensure_fn("validate_input_files")
ensure_fn("calculate_ibd_signal")
ensure_fn("generate_uncertainty_polygons")

test_that("validate_input_files catches missing files and valid files", {
  tmp_trees <- tempfile(fileext = ".trees")
  tmp_meta <- tempfile(fileext = ".csv")

  # Write minimal valid trees and metadata
  writeLines(c("tree STATE_0 = (A:0.1,B:0.2)[&location={1.0,2.0}];"), tmp_trees)
  write.csv(data.frame(sequence_id = c("A","B"), clade = c("X","X")), tmp_meta, row.names = FALSE)

  expect_true(validate_input_files(tmp_trees, tmp_meta))

  # Missing files
  expect_error(validate_input_files("nope.trees", tmp_meta))
  expect_error(validate_input_files(tmp_trees, "nope.csv"))
})

test_that("calculate_ibd_signal returns numeric placeholders", {
  res <- calculate_ibd_signal(data.frame())
  expect_type(res$spearman_correlation, "double")
  expect_type(res$pearson_correlation, "double")
  expect_type(res$log_pearson_correlation, "double")
})

test_that("generate_uncertainty_polygons returns NULL placeholder", {
  res <- generate_uncertainty_polygons(list(), probability = 0.8, time_slices = 5)
  expect_null(res)
})
