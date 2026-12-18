# check_integration() and unnest_integration() on data with more treatments,
# studies or sources: each aggregate row judged as a row of two-treatment
# data, under its own study's specification.

test_that("two-treatment data keep the check of the release before", {
  stored <- readRDS(test_path("fixtures", "check-integration-two-treatment.rds"))
  now <- list(ranked = .cs_two_check(.cs_two()),
              legacy = .cs_two_check(.cs_two("legacy", 64L)))
  # Stored on one platform; quantiles and Cholesky factors can differ in the
  # last bits elsewhere.
  expect_equal(now, stored, tolerance = 1e-10, ignore_attr = "made_on")
  expect_null(now$ranked$rows)
  expect_false("study" %in% names(now$ranked$marginals))
})

# Three treatments in five studies: two patient-level (A, B), three
# aggregate: S3 (C, three rows), S4 (B, one row), S5 (A, one row).
.cs_net <- function(n_int = 64L, ...) {
  dat <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_c_rows(3L)),
               .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)),
               .net_agd(.net_agd_frame("A", "S5", -0.2, 0.3, n = 50, r = 15)))
  )
  d <- .net_distr()
  suppressWarnings(.net_integrate(dat, x1 = d$x1, x2 = d$x2, n_int = n_int,
                                  ...))
}

.cs_cor <- matrix(c(1, 0.4, 0.4, 1), 2, dimnames = rep(list(c("x1", "x2")), 2))
.cs_margins <- list(x2 = distr(qbern, prob = 0.5))

# The two-treatment check of one aggregate row alone: the same patients of
# study S1, that row's summaries, the same distributions, correlation and
# number of points.
.cs_oracle <- function(frame, n_int = 64L) {
  i <- seq_len(30)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 30),
                    x1 = round(sin(1.7 * i) * 1.2, 2),
                    x2 = rep(c(0, 1, 1, 0, 0, 1, 0), length.out = 30))
  agd <- frame
  agd$trt <- "Q"
  agd$study <- NULL
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", c("x1", "x2")),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
  )
  d <- .net_distr()
  dat <- suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE, cor = .cs_cor, cor_adjust = "pearson",
    cor_margins = .cs_margins, x1 = d$x1, x2 = d$x2
  ))
  suppressWarnings(check_integration(dat, verbose = FALSE, x1 = d$x1,
                                     x2 = d$x2))
}

test_that("each row is judged as the two-treatment check judges it alone", {
  net <- .cs_net(cor = .cs_cor, cor_adjust = "pearson",
                 cor_margins = .cs_margins)
  ck <- suppressWarnings(check_integration(net, verbose = FALSE))
  frames <- list(.net_c_rows(3L)[1, ], .net_c_rows(3L)[2, ],
                 .net_c_rows(3L)[3, ],
                 .net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30),
                 .net_agd_frame("A", "S5", -0.2, 0.3, n = 50, r = 15))
  keys <- c("agd_row", "study", "treatment")
  for (r in seq_along(frames)) {
    one <- .cs_oracle(frames[[r]])
    got <- ck$marginals[ck$marginals$agd_row == r,
                        setdiff(names(ck$marginals), keys)]
    want <- one$marginals[, setdiff(names(one$marginals), "agd_row")]
    rownames(got) <- rownames(want) <- NULL
    expect_equal(got, want, tolerance = 1e-12, info = paste("row", r))
    gc <- ck$correlations[ck$correlations$agd_row == r,
                          setdiff(names(ck$correlations), keys)]
    wc <- one$correlations[, setdiff(names(one$correlations), "agd_row")]
    rownames(gc) <- rownames(wc) <- NULL
    expect_equal(gc, wc, tolerance = 1e-12, info = paste("row", r))
    # The row's verdicts are those of the check of the row alone.
    v <- ck$rows[ck$rows$agd_row == r, names(one$verdict)]
    alone <- vapply(one$verdict, function(x) {
      if (x %in% c("stable", "close")) "close" else x
    }, "")
    expect_identical(unlist(v), alone, info = paste("row", r))
  }
  expect_identical(ck$rows$study, c("S3", "S3", "S3", "S4", "S5"))
  expect_identical(ck$rows$treatment, c("C", "C", "C", "B", "A"))
})

test_that("a coarse row among three studies is caught and named", {
  # Study S5's x1 is declared with a heavy tail: 64 points understate its SD.
  heavy <- list(S5 = list(x1 = distr(qlnorm, meanlog = 0, sdlog = 1.5)))
  net <- .cs_net(by_study = heavy)
  printed <- capture.output(ck <- suppressWarnings(check_integration(net)))
  expect_identical(ck$rows$status[ck$rows$study == "S5"], "review")
  # Every other row's margins are within their budgets.
  others <- ck$rows[ck$rows$study != "S5", ]
  expect_true(all(others$target_moments == "close"))
  s5 <- ck$marginals[ck$marginals$study == "S5" &
                       ck$marginals$covariate == "x1", ]
  expect_gt(s5$grid_error, 1)
  expect_identical(ck$verdict$target_moments, "review")
  # The worst row is listed first, by study, treatment and row.
  first <- printed[grep("^Largest errors", printed) + 1L]
  expect_match(first, "S5 +A +row 5 +review", perl = TRUE)
  expect_true(any(grepl("^Rows: [0-9]+ review", printed)))
  # The same data at a fine grid with a margin without a heavy tail pass.
  fine <- .cs_net(n_int = 256L)
  ckf <- suppressWarnings(check_integration(fine, verbose = FALSE))
  expect_identical(ckf$verdict$target_moments, "close")
})

test_that("arguments the stored specification decides are refused by name", {
  net <- .cs_net()
  d <- .net_distr()
  expect_error(check_integration(net, x1 = d$x1, x2 = d$x2),
               "takes none of `...`", fixed = TRUE)
  expect_error(check_integration(net, cor_adjust = "pearson",
                                 cor_mapping = "legacy"),
               "`cor_adjust`, `cor_mapping`", fixed = TRUE)
})

test_that("a correlation given for one study moves that study's target", {
  net <- .cs_net(cor = .cs_cor, cor_adjust = "pearson",
                 cor_margins = .cs_margins)
  base <- suppressWarnings(check_integration(net, verbose = FALSE))
  other <- matrix(c(1, 0, 0, 1), 2, dimnames = dimnames(.cs_cor))
  moved <- suppressWarnings(check_integration(net, verbose = FALSE,
                                              cor = list(S4 = other)))
  at <- function(ck, s) ck$correlations[ck$correlations$study == s, ]
  expect_identical(at(moved, "S4")$cor_implied, 0)
  expect_identical(at(moved, "S3"), at(base, "S3"))
  expect_false(identical(at(moved, "S4")$cor_doubled, at(base, "S4")$cor_doubled))
})

test_that("unnest_integration() keys every row by study and treatment", {
  net <- .cs_net()
  u <- unnest_integration(net)
  expect_identical(nrow(u), 5L * 64L)
  expect_true(all(c(".int_id", ".agd_row", ".study", ".trt") %in% names(u)))
  expect_identical(unique(u$.study), c("S3", "S4", "S5"))
  expect_identical(u$.trt[u$.agd_row == 5L][[1L]], "A")
  expect_identical(as.numeric(u$x1[u$.agd_row == 4L]),
                   unname(net$integration_points[4L, , "x1"]))
  # Two-treatment data keep their columns.
  expect_named(unnest_integration(.cs_two()),
               c("x1", "x2", ".int_id", ".agd_row"))
})

test_that("each row reads the types of its own study's distributions", {
  # S4 declares x2 as a count: its target SD is no prevalence's.
  net <- .cs_net(by_study = list(S4 = list(x2 = distr(qpois, lambda = x2_mean))))
  ck <- suppressWarnings(check_integration(net, verbose = FALSE))
  x2 <- ck$marginals[ck$marginals$covariate == "x2", ]
  expect_true(is.na(x2$sd_target[x2$study == "S4"]))
  expect_equal(x2$sd_target[x2$study == "S5"], sqrt(0.3 * 0.7),
               tolerance = 1e-6)
  # The count is judged on its cumulative probabilities.
  expect_lte(x2$grid_error[x2$study == "S4"], 1)
})
