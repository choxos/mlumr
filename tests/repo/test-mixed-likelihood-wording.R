# What the help pages and the programs say a fit of two likelihoods estimates.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.text <- function(...) {
  paste(readLines(file.path(.root, ...), warn = FALSE), collapse = " ")
}
.squash <- function(x) gsub("[[:space:]]+", " ", gsub("#'|//", " ", x))

test_that("a binary and count fit reports rate ratios, not hazard ratios", {
  rd <- .squash(.text("man", "mlumr.Rd"))
  expect_false(grepl("rate (hazard) ratios", rd, fixed = TRUE))
  # With constant hazards and no covariate effect, a ratio of standardized
  # rates is the marginal hazard ratio at every time, so neither the help nor
  # the program rules that out.
  expect_false(grepl("hazard ratio only conditionally", rd, fixed = TRUE))
  # It is the marginal hazard ratio at time zero, under the same weights:
  # hazards (2, 4) against (1, 2) give 2 there and 1.764 at time 1.
  expect_false(grepl("only in special cases", rd, fixed = TRUE))
  expect_true(grepl(paste("equals the marginal hazard ratio under the same",
                          "weights at time zero"), rd, fixed = TRUE))
  h <- function(t, rates) sum(rates * exp(-rates * t)) / sum(exp(-rates * t))
  expect_equal(h(0, c(2, 4)) / h(0, c(1, 2)), 2)
  expect_equal(h(1, c(2, 4)) / h(1, c(1, 2)), 1.764, tolerance = 1e-3)
  expect_true(grepl("give 2 at time zero and 1.764 at time 1", rd,
                    fixed = TRUE))
  stan <- .squash(.text("inst", "stan", "mlumr_binary.stan"))
  expect_false(grepl("the hazard ratios of the reported effects", stan,
                     fixed = TRUE))
  expect_false(grepl("not marginal hazard ratios", stan, fixed = TRUE))
  expect_true(grepl("the rate ratios of the reported effects", stan,
                    fixed = TRUE))
})

test_that("the package reads its internal columns by exact name", {
  # `$` completes an absent name to a unique longer one, so `rows$.n` could
  # read a user column `.n_visits`. Internal columns are read with `[[`.
  reserved <- c(".study", ".trt", ".outcome", ".exposure", ".follow_up",
                ".n", ".r", ".y", ".se", ".E", ".time", ".start_time",
                ".delay_time", ".status", ".arm", ".source", ".table")
  escaped <- gsub(".", "\\.", reserved, fixed = TRUE)
  pattern <- paste0("\\$(", paste(escaped, collapse = "|"),
                    ")(?![A-Za-z0-9_.])")
  hits <- character(0)
  for (f in list.files(file.path(.root, "R"), "\\.R$", full.names = TRUE)) {
    lines <- readLines(f, warn = FALSE)
    at <- grep(pattern, lines, perl = TRUE)
    hits <- c(hits, sprintf("%s:%d", basename(f), at))
  }
  expect_identical(hits, character(0))
})

test_that("the help says what informs the dispersion of a Poisson and NB pair", {
  agd <- .squash(.text("man", "set_agd.Rd"))
  expect_false(grepl("the one learned from the individual patient data", agd,
                     fixed = TRUE))
  expect_true(grepl("accepts) the patients carry no information on it", agd,
                    fixed = TRUE))
  expect_false(grepl("adds little", agd, fixed = TRUE))
  fit <- .squash(.text("man", "mlumr.Rd"))
  expect_false(grepl("rests almost entirely", fit, fixed = TRUE))
  expect_false(grepl("on which it rests", paste(agd, fit), fixed = TRUE))
  expect_true(grepl("is informed only by the aggregate rows", fit,
                    fixed = TRUE))
})

test_that("the calculators say their note holds for scores taken out", {
  for (topic in c("calculate_loo", "calculate_waic", "calculate_dic")) {
    rd <- .squash(.text("man", paste0(topic, ".Rd")))
    expect_true(grepl("applies to its scores taken out of the package too",
                      rd, fixed = TRUE), label = topic)
  }
})

test_that("the help does not say no binomial has the moments when n* < r", {
  # Binomial(4, 0.625) has the moments of p = (0.25, 0.75), n = 5, and gives
  # the observed count 5 zero probability.
  rd <- .squash(.text("man", "mlumr.Rd"))
  expect_false(grepl("no binomial has that mean and variance", rd,
                     fixed = TRUE))
  expect_true(grepl(paste("the matched binomial gives the observed count",
                          "zero probability"), rd, fixed = TRUE))
})

test_that("the score help says when the two binomials agree", {
  # DIC objects are not loo objects, so loo_compare() cannot rank them.
  dic <- .squash(.text("man", "calculate_dic.Rd"))
  expect_false(grepl("loo_compare", dic, fixed = TRUE))
  for (page in c("calculate_dic", "calculate_loo", "calculate_waic",
                 "compare_models")) {
    rd <- .squash(.text("man", paste0(page, ".Rd")))
    expect_true(grepl("equal integration points", rd, fixed = TRUE),
                info = page)
    # The two formulas round differently, so saved scores agree only to
    # rounding: at 32 equal logits of -35 and n = 1e9 they differ in the
    # seventh decimal place, by 2e-7.
    expect_true(grepl("agree to rounding", rd, fixed = TRUE), info = page)
    # They agree at the same parameter draws; two fits differ further.
    expect_true(grepl("at the same parameter draws", rd, fixed = TRUE),
                info = page)
    expect_false(grepl("scores agree;", rd, fixed = TRUE), info = page)
    expect_true(grepl("by the likelihood's name", rd, fixed = TRUE) ||
                  grepl("goes by the likelihood's name", rd, fixed = TRUE),
                info = page)
  }
})

test_that("the two-parameter binomial help states its bound in effective non-events", {
  rd <- .squash(.text("man", "mlumr.Rd"))
  expect_true(grepl("effective non-events", rd, fixed = TRUE))
  # Within the rounding allowance the row is read at n* = r; beyond it a
  # count above n* has zero weight.
  expect_true(grepl(paste("gets zero weight, except within the rounding",
                          "allowance of \\verb{n*}, where the row is read at",
                          "\\verb{n* = r}"), rd, fixed = TRUE))
  expect_true(grepl("is a screen and cannot see such a row", rd,
                    fixed = TRUE))
  # The help's example: n = 101, risks .001 and .999. The patients expect
  # 50.5 non-events, the matched binomial 0.101, and 73% of its probability
  # lies above n*.
  p <- c(0.001, 0.999)
  n <- 101
  q <- mean(p * (1 - p)) / mean(p)
  size <- n * mean(p) / (1 - q)
  r <- 0:floor(size)
  mass <- sum(exp(lgamma(size + 1) - lgamma(r + 1) - lgamma(size - r + 1) +
                    r * log1p(-q) + (size - r) * log(q)))
  expect_equal(n * mean(1 - p), 50.5)
  expect_equal(size * q, 0.101, tolerance = 1e-3)
  expect_equal(1 - mass, 0.73, tolerance = 5e-3)
  expect_true(grepl("the matched binomial 0.101, and 73\\% of the", rd,
                    fixed = TRUE))
})

test_that("the identification help says what a verdict before integration is", {
  rd <- .squash(.text("man", "check_identification.Rd"))
  expect_true(grepl(paste("Without integration points the verdict is for",
                          "the declared summaries"), rd, fixed = TRUE))
  expect_true(grepl("in particular for a rare binary covariate", rd,
                    fixed = TRUE))
})
