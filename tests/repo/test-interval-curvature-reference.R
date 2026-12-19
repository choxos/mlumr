# The interval weight and curvature references stored in
# tests/testthat/test-survival-shape-regression.R against the 256-bit script
# that made them, tests/parity/build-interval-curvature-reference.R. Runs
# only where Rmpfr is installed; the package's own tests need no Rmpfr.

test_that("the stored interval curvature references match their 256-bit script", {
  skip_if_not_installed("Rmpfr")
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  ref <- new.env()
  sys.source(file.path(root, "tests", "parity",
                       "build-interval-curvature-reference.R"), envir = ref)
  want <- ref$interval_curvature_reference()
  # The constants, read from the test file where they are written.
  test_file <- file.path(root, "tests", "testthat",
                         "test-survival-shape-regression.R")
  exprs <- parse(test_file)
  found <- new.env()
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
          is.name(e[[2L]]) &&
          as.character(e[[2L]]) %in% c("w", "ref_g", "ref_curve") &&
          is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("c"))) {
      assign(as.character(e[[2L]]), eval(e[[3L]], baseenv()), envir = found)
    } else if (is.call(e) || is.expression(e)) {
      for (part in as.list(e)) if (!missing(part)) walk(part)
    }
  }
  walk(exprs)
  expect_identical(found$w, want$w)
  # Hexadecimal constants are read exactly, so they are the script's values.
  expect_identical(found$ref_g, want$g)
  expect_identical(found$ref_curve, want$curve)
})
