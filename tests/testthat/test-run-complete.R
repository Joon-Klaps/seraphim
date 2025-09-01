context("run_complete_analysis flow (mocked)")

test_that("run_complete_analysis runs with mocked Rust functions", {
  # Ensure run_complete_analysis is loaded (sourced or exported)
  if (!exists("run_complete_analysis", mode = "function")) {
    if ("seraphim" %in% loadedNamespaces()) {
      assign("run_complete_analysis", getExportedValue("seraphim", "run_complete_analysis"), envir = environment())
    } else if (file.exists(file.path("R", "seraphim.R"))) {
      sys.source(file.path("R", "seraphim.R"), envir = environment())
    }
  }
  tmp_trees <- tempfile(fileext = ".trees")
  tmp_meta <- tempfile(fileext = ".csv")
  out_dir <- tempfile()

  # Minimal files
  writeLines(c("tree STATE_0 = (A:0.1,B:0.2)[&location={1.0,2.0}];"), tmp_trees)
  write.csv(data.frame(sequence_id = c("A","B"), clade = c("X","Y")), tmp_meta, row.names = FALSE)

  # Create deterministic stubs
  stub_extract <- function(tree_strings, burn_in, coordinate_attribute, most_recent_sampling_datum) {
    data.frame(node1 = c(1L), node2 = c(2L), length = c(0.1), startLon = c(1.0), startLat = c(2.0), endLon = c(1.1), endLat = c(2.1), startYear = c(0.0), endYear = c(0.1), treeID = c(1L))
  }

  stub_stats <- function(tree_extractions, nber_of_statistics) {
    list(mean_velocity = 1.23, median_velocity = 1.0)
  }

  stub_isolate <- function(tree_data, selected_tips) { tree_data }

  # Temporarily assign stubs into package namespace
  # If package namespace loaded, patch there; otherwise assign to global for sourced code
  if ("seraphim" %in% loadedNamespaces()) {
    ns <- asNamespace("seraphim")
    assign("extract_tree_data", stub_extract, envir = ns)
    assign("calculate_dispersal_statistics", stub_stats, envir = ns)
    assign("isolate_clade", stub_isolate, envir = ns)
  } else {
    assign("extract_tree_data", stub_extract, envir = globalenv())
    assign("calculate_dispersal_statistics", stub_stats, envir = globalenv())
    assign("isolate_clade", stub_isolate, envir = globalenv())
  }

  res <- run_complete_analysis(
    trees_file = tmp_trees,
    metadata_file = tmp_meta,
    burn_in = 0,
    most_recent_sampling_datum = 2020.0,
    coordinate_attribute = "location",
    selected_clade = NULL,
    output_dir = out_dir
  )

  expect_true(is.list(res))
  expect_true("statistics" %in% names(res))
  expect_true(file.exists(file.path(out_dir, "tree_extractions.csv")))
  expect_true(file.exists(file.path(out_dir, "dispersal_statistics.csv")))
})
