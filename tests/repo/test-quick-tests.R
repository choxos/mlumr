# tests/testthat.R names the files that run on CRAN. A name without a file
# matches nothing and fails nothing, so a renamed file would leave CRAN's
# check without a word.

test_that("every file named for CRAN exists, once", {
  root <- testthat::test_path("..", "..")
  code <- parse(file.path(root, "tests", "testthat.R"))
  sets <- Filter(function(e) identical(e[[2L]], quote(quick)), as.list(code))
  expect_length(sets, 1L)
  quick <- eval(sets[[1L]][[3L]])
  expect_gt(length(quick), 20L)
  expect_identical(anyDuplicated(quick), 0L)
  expect_true(all(file.exists(file.path(
    root, "tests", "testthat", paste0("test-", quick, ".R")
  ))))
})
