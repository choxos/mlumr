# What the help says about choosing a likelihood of binary aggregate rows.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.text <- function(...) {
  paste(readLines(file.path(.root, ...), warn = FALSE), collapse = " ")
}
.squash <- function(x) gsub("[[:space:]]+", " ", gsub("#'|//", " ", x))

test_that("the help says how to choose a likelihood of binary rows", {
  rd <- .squash(.text("man", "mlumr.Rd"))
  expect_true(grepl("Likelihoods of binary aggregate rows", rd, fixed = TRUE))
  # The accuracy of the two-moment count model, worst cases included, read
  # as examples and not bounds.
  for (s in c("median of 6.1e-4 on rows of 50 to 1000 patients",
              "1.1e-3 over all rows", "the worst was .144, at 75 patients",
              "the worst was .19 (8 patients)", "reached .14 to .17",
              "These are examples, not bounds")) {
    expect_true(grepl(s, rd, fixed = TRUE), info = s)
  }
  # Exact only for known joint counts of the same cohort, and conditioning
  # on a rebuilt composition is anti-conservative.
  expect_true(grepl("rounded means, separate margins or a table from another",
                    rd, fixed = TRUE))
  expect_true(grepl("is anti-conservative", rd, fixed = TRUE))
  expect_true(grepl("1.8 under the fixed composition against 5.0", rd,
                    fixed = TRUE))
  expect_false(grepl("binomial_moments\" is exact", rd, fixed = TRUE))
})
