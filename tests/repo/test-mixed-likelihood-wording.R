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

test_that("the package reads its internal columns by exact name", {
  # `$` completes an absent name to a unique longer one, so `rows$.n` could
  # read a user column `.n_visits`. Internal columns are read with `[[`.
  reserved <- c(".study", ".trt", ".outcome", ".exposure", ".follow_up",
                ".n", ".r", ".y", ".se", ".E", ".time", ".start_time",
                ".delay_time", ".status", ".arm", ".source", ".table")
  pattern <- paste0("\\$(", paste(gsub(".", "\\.", reserved, fixed = TRUE),
                                   collapse = "|"), ")(?![A-Za-z0-9_.])")
  hits <- character(0)
  for (f in list.files(file.path(.root, "R"), "\\.R$", full.names = TRUE)) {
    lines <- readLines(f, warn = FALSE)
    at <- grep(pattern, lines, perl = TRUE)
    hits <- c(hits, sprintf("%s:%d", basename(f), at))
  }
  expect_identical(hits, character(0))
})
