# The identification table: one row per slope parameter of a layout, saying
# whether the rows that inform it can separate it from the intercepts and
# from the other slopes, and if not, why.

test_that("the table has one row per slope parameter", {
  dat <- .net_data()
  lay <- mlumr:::.build_layout(dat, model = "relaxed", relax = "x1")
  tab <- lay$identification
  expect_named(tab, c("parameter", "group", "label", "covariate", "shared",
                      "n_ipd", "n_agd", "identified", "reason"))
  expect_identical(tab$parameter, 1:4)
  expect_identical(tab$covariate, c("x1", "x2", "x1", "x1"))
  expect_identical(tab$label, c("A", NA, "B", "C"))
  expect_identical(tab$shared, c(FALSE, TRUE, FALSE, FALSE))
  # The shared slope of x2 is informed by every row.
  expect_identical(tab$n_ipd, c(30L, 50L, 20L, 0L))
  expect_identical(tab$n_agd, c(0L, 4L, 1L, 3L))
  expect_true(all(tab$identified))
  expect_true(all(is.na(tab$reason)))
})

test_that("a single row per intercept is named as the reason", {
  dat <- .net_data(c_rows = 1L)
  lay <- mlumr:::.build_layout(dat, model = "spfa")
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       intercepts = "study")
  tab <- mlumr:::.identification_table(dat, skeleton)
  c_rows <- tab$label %in% "C"
  expect_identical(tab$identified[c_rows], c(FALSE, FALSE))
  expect_match(tab$reason[c_rows], "single row")
  expect_true(all(lay$identification$identified))
})

test_that("rows too few for their slopes are not established when they differ", {
  # Two rows of C span one of its two slope directions by their means, but
  # their declared distributions differ, so their integration points may
  # separate the slopes: not established, as after add_integration().
  dat <- .net_data(c_rows = 2L)
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       intercepts = "study")
  tab <- mlumr:::.identification_table(dat, skeleton)
  c_rows <- tab$label %in% "C"
  expect_identical(tab$identified[c_rows], c(NA, NA))
  expect_match(tab$reason[c_rows], "differing integration points may")
  dat <- do.call(.net_integrate, c(list(dat), .net_distr()))
  expect_identical(mlumr:::.identification_table(dat, skeleton)$identified,
                   tab$identified)
})

test_that("a covariate constant within every intercept is named as the reason", {
  dat <- .net_data()
  dat$agd$data$x1_mean[dat$agd$data$.study == "S3"] <- 0.5
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       intercepts = "study")
  tab <- mlumr:::.identification_table(dat, skeleton)
  row <- tab$label %in% "C" & tab$covariate == "x1"
  # Equal means of x1, but the rows' declared distributions differ in x2,
  # so their points may still separate the slope.
  expect_identical(tab$identified[row], NA)
  expect_match(tab$reason[row], "from its intercept. The means")
  # With every row of the study declared alike, the alias holds for every
  # distribution, so it is demonstrated.
  dat$agd$data$x2_mean[dat$agd$data$.study == "S3"] <- 0.5
  tab <- mlumr:::.identification_table(dat, skeleton)
  row <- tab$label %in% "C" & tab$covariate == "x1"
  expect_false(tab$identified[row])
  expect_match(tab$reason[row], "does not vary within")
})

test_that("treatment intercepts let the studies of a treatment inform it", {
  # B has a patient study and one aggregate row; C one aggregate row. Under
  # treatment intercepts C is still a single row, B is not affected.
  dat <- .net_data(c_rows = 1L)
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       intercepts = "treatment")
  tab <- mlumr:::.identification_table(dat, skeleton)
  expect_true(all(tab$identified[tab$label %in% c("A", "B")]))
  expect_false(any(tab$identified[tab$label %in% "C"]))
})

test_that("two-treatment data get the table without an error", {
  # One aggregate row identifies no comparator slope; two-treatment fits warn
  # about that elsewhere, so the builder does not stop.
  lay <- mlumr:::.build_layout(.net_classic(), model = "relaxed")
  tab <- mlumr:::.identification_table(.net_classic(), lay)
  expect_identical(tab$identified, c(TRUE, TRUE, FALSE, FALSE))
  expect_null(lay$identification)
})

test_that("a slope the realized means do not separate is not established", {
  # Three Poisson rows of C declare different proportions of the binary b,
  # but 16 points realize four ones in each: the means of the points vary in
  # x alone, so only the declared means separate b's slope.
  withr::local_seed(2026)
  ipd <- function(trt, st) {
    set_ipd(data.frame(trt = trt, st = st, y = stats::rpois(60, 2), E = 1,
                       b = stats::rbinom(60, 1, 0.4), x = stats::rnorm(60)),
            "trt", "y", c("b", "x"), family = "poisson", exposure = "E",
            study = "st")
  }
  agd <- set_agd(data.frame(trt = "C", st = "S3", n = 100, r = c(30, 50, 40),
                            E = 100, b_mean = c(0.30, 0.305, 0.31),
                            x_mean = c(-0.5, 0.5, 0), x_sd = 1),
                 "trt", family = "poisson", outcome_n = "n", outcome_r = "r",
                 outcome_E = "E", cov_means = c("b_mean", "x_mean"),
                 cov_sds = c(NA, "x_sd"), cov_types = c("binary", "continuous"),
                 study = "st")
  dat <- suppressWarnings(add_integration(
    combine_data(list(ipd("A", "S1"), ipd("B", "S2")), agd), n_int = 16,
    verbose = FALSE, b = distr(qbern, prob = b_mean),
    x = distr(qnorm, mean = x_mean, sd = x_sd)
  ))
  # The midpoint ranks give each row round(16 p) = 5 points at one, so the
  # rows' realized means of b do not differ.
  expect_identical(rowSums(dat$integration_points[, , 1L]), c(5, 5, 5))
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       intercepts = "study")
  tab <- mlumr:::.identification_table(dat, skeleton)
  c_rows <- tab$label %in% "C"
  # The row means separate x's slope at zero slopes while b's slope is not
  # identified on the same rows: no subset certifies x's slope away from
  # zero (two rows of this shape can lose it there), so it is not
  # established either.
  expect_identical(tab$identified[c_rows], c(NA, NA))
  expect_match(tab$reason[c_rows][[1L]],
               "means of the rows' integration points do not", fixed = TRUE)
  expect_match(tab$reason[c_rows][[2L]], "no subset of the rows certifies",
               fixed = TRUE)
})
