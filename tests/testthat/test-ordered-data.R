# Ordered categorical outcomes declared in set_ipd() and set_agd(), stacked by
# combine_data(), and read as the ordered Stan program and R/ordered.R read
# them.

.ord_cats <- c("none", "mild", "moderate", "severe")

.ord_ipd <- function(n = 40L, trt = "A", study = "S1", seed = 2026) {
  set.seed(seed)
  data.frame(trt = trt, study = study, x = stats::rnorm(n),
             y = sample(.ord_cats, n, replace = TRUE))
}

# Aggregate rows of four categories: `counts` one row per data row, NA where
# a row does not report a category.
.ord_agd_frame <- function(counts, trt = "B", study = "S2") {
  counts <- matrix(counts, ncol = 4L)
  data.frame(trt = rep_len(trt, nrow(counts)),
             study = rep_len(study, nrow(counts)),
             c1 = counts[, 1L], c2 = counts[, 2L], c3 = counts[, 3L],
             c4 = counts[, 4L], x_mean = 0.2, x_sd = 1)
}

.ord_set_agd <- function(df, ...) {
  set_agd(df, "trt", family = "ordered", outcome_r = c("c1", "c2", "c3", "c4"),
          categories = .ord_cats, cov_means = "x_mean", cov_sds = "x_sd",
          study = "study", ...)
}

test_that("set_ipd() stores ordered outcomes as category codes", {
  df <- .ord_ipd()
  ipd <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                 categories = .ord_cats)
  expect_identical(ipd$categories, .ord_cats)
  expect_identical(ipd$data$.outcome, match(df$y, .ord_cats))
  expect_identical(unname(ipd$category_counts),
                   tabulate(match(df$y, .ord_cats), 4L))
  expect_identical(names(ipd$category_counts), .ord_cats)

  # An ordered factor gives its levels; whole numbers give their labels.
  df$f <- factor(df$y, levels = .ord_cats, ordered = TRUE)
  by_factor <- set_ipd(df, "trt", "f", "x", family = "ordered",
                       study = "study")
  expect_identical(by_factor$data$.outcome, ipd$data$.outcome)
  expect_identical(by_factor$categories, .ord_cats)
  df$k <- match(df$y, .ord_cats) - 1L
  by_number <- set_ipd(df, "trt", "k", "x", family = "ordered",
                       study = "study", categories = 0:3)
  expect_identical(by_number$categories, c("0", "1", "2", "3"))
  expect_identical(by_number$data$.outcome, ipd$data$.outcome)

  # A missing outcome is a missing outcome.
  df$y[3] <- NA
  expect_warning(
    short <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                     categories = .ord_cats),
    "1 rows with missing values"
  )
  expect_identical(short$n, 39L)
})

test_that("set_ipd() refuses ordered outcomes it cannot read, by message", {
  df <- .ord_ipd()
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study"),
               "needs `categories`.*ordered factor")
  df$y[c(4, 9)] <- "extreme"
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = .ord_cats),
               "not among `categories`.*`extreme` in row\\(s\\) 4, 9")
  df <- .ord_ipd()
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = "none"),
               "at least two categories")
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = c("none", NA)),
               "no missing label")
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = c("none", "mild", "none")),
               "lists `none` more than once")
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = c("none", " ")),
               "empty label")
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = c(0, Inf)),
               "must be finite numbers")
  df$E <- 1
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       study = "study", categories = .ord_cats,
                       exposure = "E"),
               "`exposure` is not read for ordered family")
  df$b <- rbinom(nrow(df), 1, 0.5)
  expect_error(set_ipd(df, "trt", "b", "x", study = "study",
                       categories = .ord_cats),
               "read for family = \"ordered\" only")
})

test_that("set_agd() stores category counts with their NA and the row totals", {
  agd <- .ord_set_agd(.ord_agd_frame(rbind(c(10, NA, 12, 8),
                                           c(20, 15, NA, 5),
                                           c(5, 0, 7, NA))))
  expect_identical(agd$categories, .ord_cats)
  stored <- as.matrix(agd$data[paste0(".cat_", 1:4)])
  dimnames(stored) <- NULL
  expect_identical(stored, rbind(c(10L, NA, 12L, 8L), c(20L, 15L, NA, 5L),
                                 c(5L, 0L, 7L, NA)))
  expect_identical(agd$data$.n, c(30L, 40L, 12L))
  expect_identical(agd$n, c(30L, 40L, 12L))
  # A reported zero and a merged category are different data.
  zero <- .ord_set_agd(.ord_agd_frame(c(10, 0, 20, 5)))
  merged <- .ord_set_agd(.ord_agd_frame(c(10, NA, 20, 5)))
  expect_identical(nrow(.ordered_groups(unlist(zero$data[paste0(".cat_", 1:4)]))),
                   4L)
  expect_identical(nrow(.ordered_groups(unlist(merged$data[paste0(".cat_", 1:4)]))),
                   3L)
  expect_identical(zero$data$.n, merged$data$.n)
})

test_that("inclusive and exclusive counts give the same data", {
  exclusive <- rbind(c(10, NA, 12, 8), c(20, 15, NA, 5), c(5, 0, 7, NA))
  # At least each category: the count at a reported category is the
  # patients there or above.
  inclusive <- rbind(c(30, NA, 20, 8), c(40, 20, NA, 5), c(12, 7, 7, NA))
  a <- .ord_set_agd(.ord_agd_frame(exclusive))
  b <- .ord_set_agd(.ord_agd_frame(inclusive), ordered_counts = "inclusive")
  expect_identical(b$data, a$data)
  expect_identical(b$categories, a$categories)
  expect_identical(b$n, a$n)
})

test_that("set_agd() refuses ordered rows it cannot read, by message", {
  ok <- .ord_agd_frame(c(10, NA, 12, 8))
  expect_error(set_agd(ok, "trt", family = "ordered", outcome_r = "c1",
                       cov_means = "x_mean", cov_sds = "x_sd"),
               "`outcome_r` and `categories` are required")
  expect_error(.ord_set_agd(ok, outcome_E = "c1"),
               "`outcome_E` is not read for ordered family")
  expect_error(set_agd(ok, "trt", family = "ordered", outcome_r = c("c1", "c2"),
                       categories = .ord_cats, cov_means = "x_mean",
                       cov_sds = "x_sd"),
               "one count column per category.*2 column\\(s\\) for 4")
  text <- ok
  text$c2 <- "a"
  expect_error(.ord_set_agd(text), "'c2' must be numeric")
  frac <- .ord_agd_frame(c(10, 2.5, 12, 8))
  expect_error(.ord_set_agd(frac), "'c2' must hold whole counts")
  expect_error(.ord_set_agd(.ord_agd_frame(rbind(c(10, 1, 1, 1),
                                                 c(NA, 1, 2, 3)))),
               "report its first category.*row\\(s\\) 2 do not")
  expect_error(.ord_set_agd(.ord_agd_frame(c(10, NA, NA, NA))),
               "at least two groups.*row\\(s\\) 1 report one")
  expect_error(.ord_set_agd(.ord_agd_frame(c(0, 0, NA, 0))),
               "at least one patient.*row\\(s\\) 1 count none")
  sized <- ok
  sized$n <- 31
  expect_error(.ord_set_agd(sized, outcome_n = "n"),
               "`outcome_n` must equal the sum.*row\\(s\\) 1 differ")
  sized$n <- 30
  expect_identical(.ord_set_agd(sized, outcome_n = "n")$data$.n, 30L)
  expect_error(.ord_set_agd(.ord_agd_frame(c(30, NA, 31, 8)),
                            ordered_counts = "inclusive"),
               "cannot increase.*row\\(s\\) 1 do")
  binary <- data.frame(trt = "B", n = 30, r = 10, k = 5, x_mean = 0.1,
                       x_sd = 1)
  expect_error(set_agd(binary, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = "x_mean", cov_sds = "x_sd",
                       categories = .ord_cats),
               "read for family = \"ordered\" only")
  expect_error(set_agd(binary, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = "x_mean", cov_sds = "x_sd",
                       ordered_counts = "inclusive"),
               "`ordered_counts`.*read for family = \"ordered\" only")
  expect_error(set_agd(binary, "trt", outcome_n = "n",
                       outcome_r = c("r", "k"), cov_means = "x_mean",
                       cov_sds = "x_sd"),
               "names one column for this family")
  named <- ok
  names(named)[names(named) == "x_mean"] <- ".cat_2_mean"
  expect_error(set_agd(named, "trt", family = "ordered",
                       outcome_r = c("c1", "c2", "c3", "c4"),
                       categories = .ord_cats, cov_means = ".cat_2_mean"),
               "collide with reserved internal columns: \\.cat_2")
})

test_that("combine_data() checks the sources of ordered outcomes", {
  ipd <- set_ipd(.ord_ipd(), "trt", "y", "x", family = "ordered",
                 study = "study", categories = .ord_cats)
  agd <- .ord_set_agd(.ord_agd_frame(c(10, NA, 12, 8)))
  # One patient-level and one aggregate source: the second shape.
  dat <- combine_data(ipd, agd)
  expect_true(.is_network_data(dat))
  expect_identical(dat$categories, .ord_cats)
  expect_identical(dat$agd$categories, .ord_cats)
  expect_identical(dat$ipd$categories, .ord_cats)

  # Categories in another order, or other categories.
  other <- set_agd(.ord_agd_frame(c(10, NA, 12, 8)), "trt", family = "ordered",
                   outcome_r = c("c1", "c2", "c3", "c4"),
                   categories = rev(.ord_cats), cov_means = "x_mean",
                   cov_sds = "x_sd", study = "study")
  expect_error(combine_data(ipd, other),
               paste0("agd\\[\\[1\\]\\] has categories `severe` < .* but ",
                      "ipd\\[\\[1\\]\\] has categories `none` <.*same order"))
  # An ordered side with another family.
  binary <- set_agd(data.frame(trt = "B", n = 30, r = 10, x_mean = 0.1,
                               x_sd = 1), "trt", outcome_n = "n",
                    outcome_r = "r", cov_means = "x_mean", cov_sds = "x_sd")
  expect_error(combine_data(ipd, binary),
               "Ordered outcomes combine with ordered outcomes only.*two reported groups")

  # A boundary no source reports is refused; one with every patient on one
  # side warns.
  a1 <- .ord_set_agd(.ord_agd_frame(rbind(c(10, NA, 12, 8), c(5, NA, 3, 4)),
                                    trt = c("B", "C"), study = c("S2", "S3")))
  expect_error(combine_data(agd = a1),
               "No source separates `none` and `mild`.*Merge them")
  a2 <- .ord_set_agd(.ord_agd_frame(rbind(c(10, 4, 12, 0), c(5, 2, 3, 0)),
                                    trt = c("B", "C"), study = c("S2", "S3")))
  expect_warning(combine_data(agd = a2),
                 paste0("`moderate` and `severe` \\(36 at or below, 0 above\\)",
                        ".*only the priors hold the fit there"))
})

test_that("three studies stack with their categories and NA", {
  ipd <- set_ipd(.ord_ipd(30L), "trt", "y", "x", family = "ordered",
                 study = "study", categories = .ord_cats)
  b <- .ord_set_agd(.ord_agd_frame(c(10, NA, 12, 8), trt = "B", study = "S2"))
  c3 <- .ord_set_agd(.ord_agd_frame(rbind(c(20, 15, NA, 5), c(5, 0, 7, NA)),
                                    trt = "C", study = "S3"))
  dat <- combine_data(ipd = ipd, agd = list(b, c3))
  expect_identical(dat$studies$study, c("S1", "S2", "S3"))
  expect_identical(dat$arms$n, c(30, 30, 52))
  stored <- as.matrix(dat$agd$data[paste0(".cat_", 1:4)])
  dimnames(stored) <- NULL
  expect_identical(stored, rbind(c(10L, NA, 12L, 8L), c(20L, 15L, NA, 5L),
                                 c(5L, 0L, 7L, NA)))
  expect_identical(dat$agd$data$.n, c(30L, 40L, 12L))
  expect_identical(dat$agd$data$.source, c(1L, 2L, 2L))
  expect_output(print(dat),
                paste0("Categories \\(4, lowest to highest\\): none < mild < ",
                       "moderate < severe"))
  expect_output(print(dat), "agd\\[\\[1\\]\\] row 1 \\(S2, B\\): \\{none, mild\\} \\| moderate \\| severe")
  expect_output(print(dat), "agd\\[\\[2\\]\\] row 2 \\(S3, C\\): none \\| mild \\| \\{moderate, severe\\}")
  expect_output(print(summary(dat)), "Combined data \\(Ordered categorical\\)")
})

test_that("multiply imputed patients keep their categories", {
  df <- .ord_ipd()
  df2 <- df
  df2$x <- df$x + 0.1
  ipd <- set_ipd(imputations(df, df2), "trt", "y", "x", family = "ordered",
                 study = "study", categories = .ord_cats)
  one <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                 categories = .ord_cats)
  for (k in seq_along(ipd$imputations)) {
    expect_identical(ipd$imputations[[k]]$categories, .ord_cats)
    expect_identical(ipd$imputations[[k]]$data$.outcome, one$data$.outcome)
  }
})

test_that("declared data are the fields of the ordered program and R/ordered.R", {
  # The count matrix and mask of mlumr_ordered.stan as the ordered parity
  # cases build them by hand, for five categories and each kind of row:
  # every category; categories 2 and 3 merged; dichotomized above category
  # 2; categories 4 and 5 merged; categories 2 to 4 merged; a reported zero;
  # an empty last category. A count stands at the lowest category of its
  # group and 0 elsewhere; `reported` is 1 where a group starts.
  r_agd <- rbind(c(12L, 9L, 7L, 5L, 3L),
                 c(10L, 14L, 0L, 6L, 2L),
                 c(20L, 0L, 15L, 0L, 0L),
                 c(8L, 6L, 9L, 11L, 0L),
                 c(7L, 16L, 0L, 0L, 4L),
                 c(9L, 0L, 6L, 5L, 2L),
                 c(11L, 8L, 6L, 4L, 0L))
  reported <- rbind(c(1L, 1L, 1L, 1L, 1L),
                    c(1L, 1L, 0L, 1L, 1L),
                    c(1L, 0L, 1L, 0L, 0L),
                    c(1L, 1L, 1L, 1L, 0L),
                    c(1L, 1L, 0L, 0L, 1L),
                    c(1L, 1L, 1L, 1L, 1L),
                    c(1L, 1L, 1L, 1L, 1L))
  cats <- c("c1", "c2", "c3", "c4", "c5")
  given <- r_agd
  given[reported == 0L] <- NA
  agd <- data.frame(trt = rep(c("B", "C"), c(4L, 3L)),
                    study = rep(c("S2", "S3"), c(4L, 3L)),
                    given, x_mean = 0.1, x_sd = 1)
  names(agd)[3:7] <- cats
  a <- set_agd(agd, "trt", family = "ordered", outcome_r = cats,
               categories = cats, cov_means = "x_mean", cov_sds = "x_sd",
               study = "study")
  set.seed(2026)
  y <- sample(cats, 25L, replace = TRUE)
  i <- set_ipd(data.frame(trt = "A", study = "S1", x = stats::rnorm(25L),
                          y = y), "trt", "y", "x", family = "ordered",
               study = "study", categories = cats)
  dat <- combine_data(i, a)
  f <- .ordered_stan_outcomes(dat)
  expect_identical(f$n_cat, 5L)
  expect_identical(as.integer(f$y_ipd), match(y, cats))
  expect_identical(f$r_agd, r_agd)
  expect_identical(f$reported, reported)
  expect_identical(as.integer(f$n_agd), as.integer(rowSums(r_agd)))

  # R/ordered.R reads the stored row with its NA: the same groups as the
  # program's mask, and the same row log likelihood as the parity reference,
  # which forms that row from the program's fields.
  stored <- as.matrix(dat$agd$data[paste0(".cat_", 1:5)])
  eta <- seq(-1, 1.5, length.out = 8L)
  gap <- c(0.7, 1.1, 0.4)
  for (k in seq_len(nrow(r_agd))) {
    g <- .ordered_groups(stored[k, ])
    starts <- which(reported[k, ] == 1L)
    expect_identical(g$lo, starts - 1L)
    expect_identical(g$hi, c(starts[-1L] - 1L, 5L))
    expect_identical(g$count, as.numeric(r_agd[k, starts]))
    from_program <- as.numeric(f$r_agd[k, ])
    from_program[f$reported[k, ] == 0L] <- NA
    for (link in c("logit", "probit", "cloglog")) {
      expect_identical(.ordered_row_loglik(stored[k, ], eta, gap, link),
                       .ordered_row_loglik(from_program, eta, gap, link))
    }
  }
})

test_that("each further ordered refusal names its reason", {
  ok <- .ord_agd_frame(c(10, NA, 12, 8))
  expect_error(set_agd(ok, "trt", family = "ordered", categories = .ord_cats,
                       cov_means = "x_mean", cov_sds = "x_sd"),
               "`outcome_r` and `categories` are required")
  expect_error(.ord_set_agd(ok, outcome_mean = "c1", outcome_se = "c3"),
               "`outcome_mean` and `outcome_se` are not read.*leave them out")
  expect_error(set_agd(ok, "trt", family = "ordered",
                       outcome_r = c("c1", "c1", "c3", "c4"),
                       categories = .ord_cats, cov_means = "x_mean",
                       cov_sds = "x_sd"),
               "distinct and in the order of `categories`")
  expect_error(.ord_set_agd(.ord_agd_frame(c(10, -1, 12, 8))),
               "'c2' must hold whole counts of at least 0")
  expect_error(.ord_set_agd(.ord_agd_frame(c(2e9, 2e9, NA, 1))),
               "total of a row must be a whole number below 2\\^31")
  # A column of NA alone (logical) is a category no row reports.
  logical_na <- ok
  logical_na$c2 <- NA
  expect_identical(.ord_set_agd(logical_na)$data$.cat_2, NA_integer_)
  # A patient-level binary source with ordered aggregate rows.
  binary_ipd <- set_ipd(transform(.ord_ipd(), b = as.integer(y == "severe")),
                        "trt", "b", "x", study = "study")
  expect_error(combine_data(binary_ipd, .ord_set_agd(ok)),
               "IPD uses 'binomial' but AgD uses 'ordered'.*two reported groups")
  # An ordered factor whose levels disagree with `categories`.
  df <- .ord_ipd()
  df$f <- factor(df$y, levels = rev(.ord_cats), ordered = TRUE)
  expect_error(set_ipd(df, "trt", "f", "x", family = "ordered",
                       study = "study", categories = .ord_cats),
               "ordered factor with levels `severe` <.*differ from `categories`")
})

test_that("every function takes ordered data of the second shape", {
  ipd <- set_ipd(.ord_ipd(), "trt", "y", "x", family = "ordered",
                 study = "study", categories = .ord_cats)
  dat <- combine_data(ipd, .ord_set_agd(.ord_agd_frame(c(10, NA, 12, 8))))
  # check_identification() reads them, and needs the layout as mlumr() does.
  expect_error(check_identification(dat),
               "^Data with more than two treatments or more than two sources need `model`")
  expect_output(print(dat), "survival and ordered families \\(see `intercepts`")
  # The points do not depend on the outcome.
  dat <- add_integration(dat, x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
                         n_int = 64L, verbose = FALSE)
  ck <- check_integration(dat, verbose = FALSE)
  expect_identical(ck$rows[c("study", "treatment", "status")],
                   data.frame(study = "S2", treatment = "B", status = "close"))
  expect_identical(unique(unnest_integration(dat)$.study), "S2")
})

test_that("an ordered row's counts and mask are compared row by row in scoring", {
  fit_of <- function(reported) {
    structure(list(family = "ordered", data = NULL, stan_data = list(
      n_ipd = 2L, y_ipd = c(1L, 3L), n_agd_rows = 2L,
      r_agd = rbind(c(10L, 0L, 20L), c(5L, 6L, 7L)), reported = reported,
      n_agd = c(30L, 18L)
    )), class = "mlumr_fit")
  }
  all <- .scoring_units(fit_of(rbind(c(1L, 1L, 1L), c(1L, 1L, 1L))))
  merged <- .scoring_units(fit_of(rbind(c(1L, 0L, 1L), c(1L, 1L, 1L))))
  # A reported zero and a merged category: the same counts, different masks.
  expect_identical(all$table[["r_agd[,2]"]], merged$table[["r_agd[,2]"]])
  expect_identical(all$table[["reported[,2]"]], c(NA, NA, 1, 1))
  expect_identical(merged$table[["reported[,2]"]], c(NA, NA, 0, 1))
  expect_false(identical(all$table, merged$table))
  expect_length(all$whole, 0L)
})

test_that("numeric categories are finite labels in the order given", {
  set.seed(2026)
  scale <- c(0, 0.5, 1, 2, 3)
  df <- data.frame(trt = "A", x = stats::rnorm(6L),
                   y = c(0, 0.5, 1, 2, 3, 1.5))
  # Not a label: refused, naming the row.
  expect_error(set_ipd(df, "trt", "y", "x", family = "ordered",
                       categories = scale),
               "not among `categories`.*`1.5` in row\\(s\\) 6")
  df$y[6] <- 0.5
  ipd <- set_ipd(df, "trt", "y", "x", family = "ordered", categories = scale)
  # Stored as their text, 15 significant digits in fixed notation.
  expect_identical(ipd$categories, c("0", "0.5", "1", "2", "3"))
  expect_identical(ipd$data$.outcome, c(1L, 2L, 3L, 4L, 5L, 2L))
  # A value matches a label when their texts agree: 1.50 is 1.5, and so is
  # a value that differs from it beyond 15 significant digits.
  df2 <- data.frame(trt = "A", x = stats::rnorm(3L),
                    y = c(1.50, 1.5 + 1e-15, 2.5))
  ipd2 <- set_ipd(df2, "trt", "y", "x", family = "ordered",
                  categories = c(1.5, 2.5))
  expect_identical(ipd2$data$.outcome, c(1L, 1L, 2L))
  expect_identical(.ordered_number_text(c(0.1 + 0.2, 0.3, 1e6, 1e-7)),
                   c("0.3", "0.3", "1000000", "0.0000001"))
  # Fixed notation, where as.character() would write 1e+05: labels and
  # values are both written so.
  big <- set_ipd(data.frame(trt = "A", x = stats::rnorm(3L),
                            y = c(1e5, 2.5e5, 1e6)),
                 "trt", "y", "x", family = "ordered",
                 categories = c(1e5, 2.5e5, 1e6))
  expect_identical(big$categories, c("100000", "250000", "1000000"))
  expect_identical(big$data$.outcome, 1:3)
  # Labels out of increasing order are kept in the order given, with a
  # warning naming it.
  expect_warning(
    rev_ipd <- set_ipd(df, "trt", "y", "x", family = "ordered",
                       categories = rev(scale)),
    "kept in the order given.*: 3 < 2 < 1 < 0.5 < 0"
  )
  expect_identical(rev_ipd$categories, c("3", "2", "1", "0.5", "0"))
  expect_identical(rev_ipd$data$.outcome, 6L - ipd$data$.outcome)
  # The same rule in set_agd().
  agd <- data.frame(trt = "B", c1 = 5, c2 = 3, c3 = NA, c4 = 4, c5 = 2,
                    x_mean = 0, x_sd = 1)
  a <- set_agd(agd, "trt", family = "ordered",
               outcome_r = paste0("c", 1:5), categories = scale,
               cov_means = "x_mean", cov_sds = "x_sd")
  expect_identical(a$categories, ipd$categories)
  expect_warning(set_agd(agd, "trt", family = "ordered",
                         outcome_r = paste0("c", 1:5), categories = rev(scale),
                         cov_means = "x_mean", cov_sds = "x_sd"),
                 "kept in the order given")
})

test_that("an interior category no source has a patient in is named", {
  set.seed(2026)
  df <- data.frame(trt = "A", study = "S1", x = stats::rnorm(30L),
                   y = sample(c("none", "moderate", "severe"), 30L,
                              replace = TRUE))
  ipd <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                 categories = .ord_cats)
  empty <- .ord_set_agd(.ord_agd_frame(c(10, 0, 12, 8)))
  expect_message(combine_data(ipd, empty),
                 paste0("No source has a patient in category `mild`. The ",
                        "likelihood pulls the gap between its two cut points ",
                        "toward zero, and the gap prior holds it."))
  # Empty in the patient-level source, held by an aggregate row.
  held <- .ord_set_agd(.ord_agd_frame(c(10, 3, 12, 8)))
  expect_no_message(combine_data(ipd, held))
  # Held by a merged group with patients: perhaps not empty.
  merged <- .ord_set_agd(.ord_agd_frame(c(10, NA, 12, 8)))
  expect_no_message(combine_data(ipd, merged))
  # Empty within one source only.
  two <- .ord_set_agd(.ord_agd_frame(rbind(c(10, 0, 12, 8), c(4, 2, 3, 1)),
                                     trt = c("B", "C"), study = c("S2", "S3")))
  expect_no_message(combine_data(ipd, two))
  # An empty last category is the boundary warning's, not a message.
  last <- .ord_set_agd(.ord_agd_frame(rbind(c(10, 4, 12, 0), c(5, 2, 3, 0)),
                                      trt = c("B", "C"), study = c("S2", "S3")))
  expect_no_message(suppressWarnings(combine_data(agd = last)))
})

test_that("fits of the same codes under other category labels do not pair", {
  fit_of <- function(categories) {
    structure(list(family = "ordered",
                   data = list(family = "ordered", categories = categories),
                   stan_data = list(n_ipd = 2L, y_ipd = c(1L, 3L),
                                    n_agd_rows = 1L,
                                    r_agd = rbind(c(10L, 0L, 20L)),
                                    reported = rbind(c(1L, 1L, 1L)),
                                    n_agd = 30L)),
              class = "mlumr_fit")
  }
  a <- .scoring_units(fit_of(c("low", "mid", "high")))
  same <- .scoring_units(fit_of(c("low", "mid", "high")))
  other <- .scoring_units(fit_of(c("1", "2", "3")))
  expect_identical(a$whole[["the outcome categories"]],
                   c("low", "mid", "high"))
  expect_null(.match_scoring_units(a, same)$why)
  m <- .match_scoring_units(a, other)
  expect_identical(m$why, "differ")
  expect_true("the outcome categories" %in% m$fields)
})
