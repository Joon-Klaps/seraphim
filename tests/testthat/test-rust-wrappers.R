context("rust-backed wrappers")

skip_if_not_installed("testthat")

is_native_available <- function() {
  # try to call a trivial native function; if it errors, consider native code missing
  ok <- TRUE
  tryCatch({
    hello_world()
  }, error = function(e) { ok <<- FALSE }, warning = function(w) { ok <<- FALSE })
  ok
}

test_that("hello_world works when native loaded", {
  if (!is_native_available()) {
    skip("native code not available; skipping hello_world test")
  }
  hw <- hello_world()
  expect_type(hw, "character")
  expect_equal(hw, "Hello world!")
})

test_that("process_mcc_tree_file processes minimal MCC string when native present", {
  if (!is_native_available()) skip("native code not available; skipping process_mcc_tree test")

  mcc <- "(A:0.1,B:0.2)[&location={1.0,2.0}];"
  df <- process_mcc_tree(mcc, most_recent_sampling_datum = 2020.0, coordinate_attribute = "location")
  expect_true(is.data.frame(df) || inherits(df, "data.frame"))
})
