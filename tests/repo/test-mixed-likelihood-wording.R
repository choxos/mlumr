# What the help pages and the programs say a fit of two likelihoods estimates.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.text <- function(...) {
  paste(readLines(file.path(.root, ...), warn = FALSE), collapse = " ")
}
.squash <- function(x) gsub("[[:space:]]+", " ", gsub("#'|//", " ", x))

test_that("a binary and count fit reports rate ratios, not hazard ratios", {
  rd <- .squash(.text("man", "mlumr.Rd"))
  expect_false(grepl("rate (hazard) ratios", rd, fixed = TRUE))
  expect_true(grepl(paste("A rate ratio is a hazard ratio only conditionally",
                          "on the covariates, under constant hazards"),
                    rd, fixed = TRUE))
  stan <- .squash(.text("inst", "stan", "mlumr_binary.stan"))
  expect_false(grepl("the hazard ratios of the reported effects", stan,
                     fixed = TRUE))
  expect_true(grepl("the rate ratios of the reported effects, not marginal",
                    stan, fixed = TRUE))
})
