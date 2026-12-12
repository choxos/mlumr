# One-way subgroup tables of aggregate rows: the declaration in set_agd(),
# its checks, the rows of the fitted table integrated given their
# conditions, the other rows kept out of the likelihood, and the readers of
# aggregate rows. No sampler runs.

# An arm of 200 patients reported overall, by `x1` and by `x2`.
.sg_rows <- function() {
  data.frame(
    trt = "B",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
}

.sg_agd <- function(rows = .sg_rows(), ...) {
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), subgroup = "sub", ...)
}

.sg_ipd <- function(n = 200) {
  withr::local_seed(2026)
  set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                     x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1, 0.5)),
          "trt", "y", c("x1", "x2"))
}

# Absolute agreement within `tol`.
.sg_close <- function(a, b, tol) {
  expect_lt(max(abs(unname(a) - unname(b))), tol)
}

.sg_data <- function(agd = .sg_agd(subgroup_primary = "x1"), n_int = 64L,
                     ...) {
  suppressWarnings(add_integration(
    combine_data(.sg_ipd(), agd), n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean), ...
  ))
}

test_that("the named table is fitted and the other rows move to the slot", {
  agd <- .sg_agd(subgroup_primary = "x1")
  expect_identical(agd$data$.subgroup, c("x1 < 0", "x1 >= 0"))
  expect_identical(agd$data$.n, c(100, 100))
  # The rows carry the arm's summaries, filled from the overall row.
  expect_identical(agd$data$x1_mean, c(0, 0))
  expect_identical(agd$data$x1_sd, c(1, 1))
  expect_identical(agd$data$x2_mean, c(0.4, 0.4))
  s <- agd$subgroups
  expect_identical(s$.subgroup_table, c(NA, "x1", "x1", "x2", "x2"))
  expect_identical(s$.fitted, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(s$.input_row, 1:5)
  expect_identical(s$.r, c(60, 20, 40, 30, 30))
  expect_identical(agd$input_rows, 2:3)
  expect_identical(agd$n, c(100, 100))
  x2 <- .sg_agd(subgroup_primary = "x2")
  expect_identical(x2$data$.subgroup, c("x2 == 0", "x2 == 1"))
})

test_that("an arm with one table fits it without naming it", {
  agd <- .sg_agd(.sg_rows()[1:3, ])
  expect_identical(agd$data$.subgroup, c("x1 < 0", "x1 >= 0"))
  expect_identical(agd$subgroups$.fitted, c(FALSE, TRUE, TRUE))
})

test_that("tables are never chosen for the analyst", {
  expect_error(.sg_agd(), paste0(
    "Arm AgD_Study (B) reports the tables `x1`, `x2`. The likelihood fits ",
    "one table per arm, which the analyst names before seeing the ",
    "outcomes: name it in `subgroup_primary`."
  ), fixed = TRUE)
  expect_error(.sg_agd(subgroup_primary = c("x1", "x2")),
               "a second table in the likelihood is not supported",
               fixed = TRUE)
  expect_error(.sg_agd(subgroup_primary = "age"),
               "`subgroup_primary` names `age`, which no arm declares.",
               fixed = TRUE)
})

test_that("conditions that cannot be read are refused by row and reason", {
  bad <- function(cond, row = 2L) {
    d <- .sg_rows()
    d$sub[[row]] <- cond
    d
  }
  expect_error(.sg_agd(bad("x1 <")), paste0(
    "The condition `x1 <` of row 2 is refused: it cannot be parsed."
  ), fixed = TRUE)
  expect_error(.sg_agd(bad("x1 %in% 1")),
               "of row 2 is refused: it is not a comparison", fixed = TRUE)
  expect_error(.sg_agd(bad("region == \"EU\"")),
               "tables of a nominal variable are not supported",
               fixed = TRUE)
  expect_error(.sg_agd(bad("age < 0")), paste0(
    "names `age`, which is not a covariate of the model (x1, x2)"
  ), fixed = TRUE)
  expect_error(.sg_agd(bad("x1 == 0")),
               "is an equality on the continuous covariate `x1`",
               fixed = TRUE)
  expect_error(.sg_agd(bad("x2 > 0", 5L)),
               "cuts the binary covariate `x2`", fixed = TRUE)
  expect_error(.sg_agd(bad("x2 == 2", 5L)),
               "an equality names a level of a binary covariate, 0 or 1",
               fixed = TRUE)
  expect_error(.sg_agd(bad("x1 > 1 & x1 < 0")), "the band is empty",
               fixed = TRUE)
})

test_that("a table must partition the arm: overlaps and gaps by name", {
  d <- .sg_rows()
  d$sub[[3]] <- "x1 > 0"
  expect_error(.sg_agd(d, subgroup_primary = "x1"), paste0(
    "Table `x1` of arm AgD_Study (B) does not partition the arm's patients: ",
    "rows `x1 < 0` and `x1 > 0` leave a gap."
  ), fixed = TRUE)
  d$sub[[3]] <- "x1 >= -1"
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "rows `x1 < 0` and `x1 >= -1` overlap", fixed = TRUE)
  d$sub[[3]] <- "0 <= x1 & x1 < 5"
  expect_error(.sg_agd(d, subgroup_primary = "x1"), paste0(
    "no row holds values above 5. A table must be complete, every patient ",
    "in exactly one of its rows; incomplete tables are not supported."
  ), fixed = TRUE)
  d <- .sg_rows()
  d$sub[[5]] <- "x2 == 0"
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "rows `x2 == 0` and `x2 == 0` overlap", fixed = TRUE)
  # A band is a row of its own.
  d <- .sg_rows()[1:3, ]
  d <- rbind(d, d[3, ])
  d$sub[2:4] <- c("x1 < -1", "-1 <= x1 & x1 < 1", "x1 >= 1")
  d$n[2:4] <- c(30, 140, 30)
  d$r[2:4] <- c(10, 40, 10)
  expect_identical(.sg_agd(d)$data$.subgroup, d$sub[2:4])
})

test_that("a table splits by one covariate", {
  d <- .sg_rows()
  d$tab <- c(NA, "t", "t", "u", "u")
  d$sub[[3]] <- "x2 == 1"
  expect_error(.sg_agd(d, subgroup_table = "tab", subgroup_primary = "t"),
               "Table `t` of arm AgD_Study (B) splits by `x1` and `x2`",
               fixed = TRUE)
})

test_that("patients and events agree across the tables of one arm", {
  d <- .sg_rows()
  d$n[[2]] <- 99
  expect_error(.sg_agd(d, subgroup_primary = "x1"), paste0(
    "In arm AgD_Study (B), table `x1` counts 199 patients and the overall ",
    "row counts 200."
  ), fixed = TRUE)
  expect_silent(.sg_agd(d, subgroup_primary = "x1", subgroup_tolerance = 1))
  d <- .sg_rows()
  d$r[[4]] <- 31
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "table `x2` counts 61 events and the overall row counts 60",
               fixed = TRUE)
})

test_that("tables of one covariate must nest", {
  d <- .sg_rows()[1:3, ]
  d <- rbind(d, d[2:3, ])
  d$tab <- c(NA, "a", "a", "b", "b")
  d$sub[4:5] <- c("x1 < 1", "x1 >= 1")
  # More patients below 0 than below 1.
  d$n[4:5] <- c(90, 110)
  d$r[4:5] <- c(20, 40)
  expect_error(.sg_agd(d, subgroup_table = "tab", subgroup_primary = "a"),
               "tables `a` and `b` of `x1` do not nest", fixed = TRUE)
  d$n[4:5] <- c(150, 50)
  d$r[4:5] <- c(25, 35)
  expect_silent(.sg_agd(d, subgroup_table = "tab", subgroup_primary = "a"))
  # Events below 0 (20) cannot exceed events below 1.
  d$r[4:5] <- c(15, 45)
  expect_error(.sg_agd(d, subgroup_table = "tab", subgroup_primary = "a"),
               "counts 20 events below 0", fixed = TRUE)
})

test_that("normal tables agree on the sums of the outcomes and their squares", {
  # Rows of SD 1 and means 0.52 and 1.52: the arm's SD is
  # sqrt((98 + 25) / 99), its standard error 0.1115.
  d <- data.frame(
    trt = "B", sub = c(NA, "x < 0", "x >= 0"), n = c(100, 50, 50),
    y = c(1.02, 0.52, 1.52), se = c(0.1115, 0.1414, 0.1414),
    x_mean = c(0, NA, NA), x_sd = c(1, NA, NA)
  )
  norm <- function(d) {
    set_agd(d, "trt", family = "normal", outcome_n = "n", outcome_mean = "y",
            outcome_se = "se", cov_means = "x_mean", cov_sds = "x_sd",
            subgroup = "sub")
  }
  expect_silent(norm(d))
  d$y[[3]] <- 1.72
  expect_error(norm(d), paste0(
    "In arm AgD_Study (B), the sum of the outcomes that table `x` implies"
  ), fixed = TRUE)
  d$y[[3]] <- 1.52
  d$se[[1]] <- 0.09
  expect_error(norm(d), "the sum of the squared outcomes", fixed = TRUE)
})

test_that("count tables need the patients of each row", {
  d <- data.frame(trt = "B", sub = c("x < 0", "x >= 0"), r = c(5, 9),
                  E = c(40, 60), x_mean = 0, x_sd = 1)
  expect_error(set_agd(d, "trt", family = "poisson", outcome_r = "r",
                       outcome_E = "E", cov_means = "x_mean",
                       cov_sds = "x_sd", subgroup = "sub"),
               "need `outcome_n` on every row", fixed = TRUE)
})

test_that("the rows of a table carry the arm's covariate summaries", {
  d <- .sg_rows()
  d$x1_mean[[2]] <- -0.8
  expect_error(.sg_agd(d, subgroup_primary = "x1"), paste0(
    "Row 2 of arm AgD_Study (B) gives `x1_mean` = -0.8, and row 1 gives 0."
  ), fixed = TRUE)
  d$x1_mean[[2]] <- 0
  expect_silent(.sg_agd(d, subgroup_primary = "x1"))
  d <- .sg_rows()[2:3, ]
  expect_error(.sg_agd(d), "Arm AgD_Study (B) gives no value of `x1_mean`",
               fixed = TRUE)
  d <- .sg_rows()
  d$sub[[4]] <- NA
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "an arm with tables has at most one overall row",
               fixed = TRUE)
})

test_that("survival data, strata and the exact likelihood are refused", {
  expect_error(set_agd_surv(data.frame(), "trt", subgroup = "sub"),
               "survival aggregate data are reconstructed patients",
               fixed = TRUE)
  agd <- .sg_agd(subgroup_primary = "x1")
  expect_error(set_strata(agd, data.frame(row = 2, x1 = 0, x2 = 0,
                                          count = 100)),
               "Row(s) 2 belong to an arm with subgroup tables",
               fixed = TRUE)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(suppressWarnings(mlumr(
    .sg_data(), model = "spfa", agd_likelihood = "binomial_exact",
    seed = 2026, verbose = FALSE
  )), "the rows of a subgroup table cannot be", fixed = TRUE)
})

test_that("strata of another arm of the same source keep their positions", {
  d <- rbind(.sg_rows(), data.frame(
    trt = "C", sub = NA, n = 50, r = 10, x1_mean = 0.2, x1_sd = 1,
    x2_mean = 0.4
  ))
  d$study <- c(rep("S1", 5), "S2")
  agd <- set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), study = "study",
                 subgroup = "sub", subgroup_primary = "x1")
  expect_identical(agd$input_rows, c(2L, 3L, 6L))
  agd <- set_strata(agd, data.frame(row = 6, x1 = c(0, 1), x2 = c(0, 1),
                                    count = c(30, 20)), tolerance = 10)
  expect_identical(unique(agd$strata$.row), 3L)
})

# The oracle draws patients from the arm's Gaussian copula by rejection,
# with its own code, and classifies them by the table's conditions.
.sg_oracle <- function(n, rho, mean1, p2, cut) {
  withr::local_seed(2026)
  z1 <- stats::rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n)
  x1 <- mean1 + z1
  x2 <- as.numeric(z2 > stats::qnorm(1 - p2))
  list(x1 = x1, x2 = x2, below = x1 < cut)
}

test_that("rows weighted by their sizes reproduce the arm (oracle)", {
  rho <- 0.5
  cut <- 0.5
  o <- .sg_oracle(4e5, rho, 0.1, 0.4, cut)
  # Sizes in the shares the declared distribution gives.
  N <- 10000
  n1 <- round(N * stats::pnorm(cut - 0.1))
  rows <- data.frame(
    trt = "B", sub = c(sprintf("x1 < %s", cut), sprintf("x1 >= %s", cut)),
    n = c(n1, N - n1), r = c(1000, 1000), x1_mean = 0.1, x1_sd = 1,
    x2_mean = 0.4
  )
  dat <- .sg_data(.sg_agd(rows), n_int = 4096L,
                  cor = matrix(c(1, rho, rho, 1), 2), cor_adjust = "none")
  x <- dat$integration_points
  w <- rep(c(n1, N - n1) / N, each = dim(x)[[2L]])
  pooled <- cbind(as.vector(t(x[, , 1L])), as.vector(t(x[, , 2L])))
  wmean <- colSums(w * pooled) / sum(w)
  wcov <- crossprod(sqrt(w) * sweep(pooled, 2L, wmean)) / sum(w)
  # Monte Carlo error of the oracle at 4e5 draws is about 0.002.
  .sg_close(unname(wmean), c(mean(o$x1), mean(o$x2)), 0.01)
  .sg_close(sqrt(diag(wcov)), c(stats::sd(o$x1), stats::sd(o$x2)), 0.01)
  .sg_close(wcov[1, 2] / sqrt(wcov[1, 1] * wcov[2, 2]),
            stats::cor(o$x1, o$x2), 0.01)
  # Each row is the arm given its condition.
  .sg_close(mean(x[1, , 1L]), mean(o$x1[o$below]), 0.01)
  .sg_close(mean(x[2, , 2L]), mean(o$x2[!o$below]), 0.01)
  # The conditions hold at every point, on both sides of the cut.
  expect_true(all(x[1, , 1L] < cut))
  expect_true(all(x[2, , 1L] >= cut))
  # And the shares match, so no warning.
  expect_silent(.sg_data(.sg_agd(rows), n_int = 256L,
                         cor = matrix(c(1, rho, rho, 1), 2),
                         cor_adjust = "none"))
})

test_that("rows of a binary table hold one level, the others the arm's law", {
  rho <- 0.5
  o <- .sg_oracle(4e5, rho, 0.1, 0.4, 0)
  rows <- .sg_rows()[c(1, 4, 5), ]
  rows$x1_mean[[1]] <- 0.1
  dat <- .sg_data(.sg_agd(rows), n_int = 4096L,
                  cor = matrix(c(1, rho, rho, 1), 2), cor_adjust = "none")
  x <- dat$integration_points
  expect_true(all(x[1, , 2L] == 0))
  expect_true(all(x[2, , 2L] == 1))
  # Each row holds one level of `x2`, far from the arm's prevalence; that is
  # not a contradiction of the declared summaries.
  expect_no_warning(add_integration(
    combine_data(.sg_ipd(), .sg_agd(rows)), n_int = 64L, verbose = FALSE,
    cor = matrix(c(1, rho, rho, 1), 2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  .sg_close(mean(x[1, , 1L]), mean(o$x1[o$x2 == 0]), 0.01)
  .sg_close(mean(x[2, , 1L]), mean(o$x1[o$x2 == 1]), 0.01)
})

test_that("a margin read on its upper tail is cut on the right side", {
  dat <- suppressWarnings(add_integration(
    combine_data(.sg_ipd(), .sg_agd(subgroup_primary = "x1")), n_int = 64L,
    verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd, lower.tail = FALSE),
    x2 = distr(qbern, prob = x2_mean)
  ))
  x <- dat$integration_points
  expect_true(all(x[1, , 1L] < 0))
  expect_true(all(x[2, , 1L] >= 0))
})

test_that("shares the declared distribution does not give are a warning", {
  d <- .sg_rows()
  d$n[2:3] <- c(40, 160)
  d$r[2:3] <- c(20, 40)
  expect_warning(
    add_integration(
      combine_data(.sg_ipd(), .sg_agd(d, subgroup_primary = "x1")),
      n_int = 64L, verbose = FALSE,
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean)
    ),
    "AgD_Study (B) `x1 < 0`: 0.5 of the declared distribution", fixed = TRUE
  )
  # A condition the distribution cannot meet is refused.
  d <- .sg_rows()
  d$x1_sd[[1]] <- 0
  expect_error(.sg_data(.sg_agd(d, subgroup_primary = "x1")),
               "puts no patients in `x1 < 0`", fixed = TRUE)
})

test_that("an ordered covariate of several levels cannot split a table", {
  d <- data.frame(trt = "B", sub = c("k < 2", "k >= 2"), n = c(50, 50),
                  r = c(10, 20), k_mean = 2, k_sd = 1)
  agd <- set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "k_mean", cov_sds = "k_sd", subgroup = "sub")
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(50, 1, 0.4),
                            k = stats::rpois(50, 2)), "trt", "y", "k")
  expect_error(add_integration(combine_data(ipd, agd), n_int = 64L,
                               verbose = FALSE,
                               k = distr(stats::qpois, lambda = k_mean)),
               paste0("Tables of an ordered variable of three or more ",
                      "levels are not supported"), fixed = TRUE)
})

test_that("each law of binary rows reads the row's own points and size", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .sg_data(n_int = 128L)
  for (law in c("binomial2", "binomial_moments")) {
    suppressWarnings(mlumr(dat, model = "spfa", agd_likelihood = law,
                           seed = 2026, verbose = FALSE))
    sd <- env$stan_data
    expect_identical(as.integer(sd$agd_family),
                     .binary_agd_codes[[law]])
    expect_identical(as.numeric(sd$n_agd), c(100, 100))
    expect_identical(as.numeric(sd$r_agd), c(20, 40))
    expect_identical(sd$weighted, 0L)
    expect_equal(sweep(sd$X_int, 3L, sd$cov_center, `+`),
                 unname(dat$integration_points), ignore_attr = TRUE)
  }
})

test_that("naive() and stc() take the variance of the fitted table's rows", {
  # One arm, two tables of `x2` that give one event rate overall: the
  # estimate does not depend on the table, the variance of the comparator
  # proportion is sum(w_k^2 p_k (1 - p_k) / n_k) over the fitted table.
  rows <- data.frame(
    trt = "B", sub = c("x2 == 0", "x2 == 1", "x1 < 0", "x1 >= 0"),
    tab = c("a", "a", "b", "b"), n = 50, r = c(25, 25, 45, 5),
    x1_mean = 0, x1_sd = 1, x2_mean = 0.5
  )
  # Different events by table: tables of different outcomes are refused,
  # so each partition is its own arm here.
  fit_with <- function(i) {
    dat <- .sg_data(.sg_agd(rows[i, ], subgroup_table = "tab"))
    list(naive = suppressMessages(naive(dat)),
         stc = suppressMessages(suppressWarnings(stc(dat))))
  }
  even <- fit_with(1:2)
  uneven <- fit_with(3:4)
  expect_equal(even$naive$p_comparator, uneven$naive$p_comparator)
  expect_equal(even$naive$p_comparator_se^2, 0.0025)
  expect_equal(uneven$naive$p_comparator_se^2, 0.0009)
  expect_equal(even$stc$p_comparator_se^2, 0.0025)
  expect_equal(uneven$stc$p_comparator_se^2, 0.0009)
})

test_that("identification reads the rows' conditional profiles", {
  dat <- .sg_data()
  means <- .agd_declared_means(dat)
  expect_equal(means, apply(dat$integration_points, c(1L, 3L), mean),
               ignore_attr = TRUE)
  expect_gt(abs(means[1, 1] - means[2, 1]), 1)
  undrawn <- combine_data(.sg_ipd(), .sg_agd(subgroup_primary = "x1"))
  expect_error(.agd_declared_means(undrawn), "Run add_integration() first",
               fixed = TRUE)
  # A binary table's rows each hold one level; their keys differ.
  agd <- .sg_agd(subgroup_primary = "x2")
  undrawn <- combine_data(.sg_ipd(), agd)
  spread <- .agd_row_spread(undrawn, x_int = NULL)
  expect_false(any(spread[, "x2"]))
  expect_true(all(spread[, "x1"]))
  expect_false(anyDuplicated(.agd_declared_keys(undrawn)) > 0L)
})

test_that("compare_populations() describes a table arm as the arm", {
  rho <- 0.5
  cor <- matrix(c(1, rho, rho, 1), 2)
  table <- .sg_data(n_int = 1024L, cor = cor, cor_adjust = "none")
  plain <- set_agd(.sg_rows()[1, ], "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", NA),
                   cov_types = c("continuous", "binary"))
  overall <- .sg_data(plain, n_int = 1024L, cor = cor, cor_adjust = "none")
  a <- .agd_population_rows(table, "AgD_Study", table$covariates)
  b <- .agd_population_rows(overall, "AgD_Study", overall$covariates)
  expect_equal(a$mean, b$mean, tolerance = 1e-8)
  .sg_close(a$cov, b$cov, 0.02)
})

test_that("check_integration() compares the resolution of table rows only", {
  dat <- .sg_data()
  out <- NULL
  expect_output(out <- check_integration(
    dat, x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ), "Rows of subgroup tables are drawn given their conditions")
  expect_true(all(is.na(out$marginals$mean_target)))
  expect_true(all(is.finite(out$marginals$rel_diff_mean)))
})

test_that("regenerated points of table rows are the points drawn", {
  dat <- .sg_data()
  again <- .regenerate_integration(dat)
  expect_identical(again$data$integration_points, dat$integration_points)
})

test_that("fits and prints name what the likelihood leaves out", {
  line <- paste0(
    "AgD_Study (B): fits table `x1` (x1 < 0, x1 >= 0); left out: table ",
    "`x2` (x2 == 0, x2 == 1), the overall row"
  )
  dat <- .sg_data()
  expect_identical(.subgroup_left_out(dat), line)
  expect_output(print(dat), line, fixed = TRUE)
  expect_output(print(summary(dat)), line, fixed = TRUE)
  expect_message(nv <- naive(dat), line, fixed = TRUE)
  expect_output(print(nv), line, fixed = TRUE)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_message(fit <- suppressWarnings(mlumr(dat, model = "spfa",
                                               seed = 2026)),
                 line, fixed = TRUE)
  expect_output(print(fit), line, fixed = TRUE)
})

test_that("data of the second shape stack the tables of every source", {
  d <- .sg_rows()
  d$study <- "S2"
  agd <- set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), study = "study",
                 subgroup = "sub", subgroup_primary = "x2")
  plain <- set_agd(data.frame(trt = "C", study = "S3", n = 100, r = 30,
                              x1_mean = 0, x1_sd = 1, x2_mean = 0.5),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", NA),
                   cov_types = c("continuous", "binary"), study = "study")
  dat <- combine_data(list(.sg_ipd()), list(agd, plain))
  expect_identical(nrow(dat$agd$subgroups), 5L)
  expect_identical(dat$agd$data$.subgroup, c("x2 == 0", "x2 == 1", NA))
  dat <- suppressWarnings(add_integration(
    dat, n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  expect_true(all(dat$integration_points[1, , "x2"] == 0))
  expect_true(all(dat$integration_points[2, , "x2"] == 1))
  expect_output(print(dat), "S2 (B): fits table `x2`", fixed = TRUE)
  expect_output(print(suppressMessages(naive(dat))), "S2 (B): fits table",
                fixed = TRUE)
})

test_that("data without tables are built as before", {
  d <- .sg_rows()[1, ]
  agd <- set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"))
  expect_null(agd$subgroups)
  expect_null(agd$input_rows)
  expect_false(".subgroup" %in% names(agd$data))
  expect_error(set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x1_mean", "x2_mean"),
                       cov_sds = c("x1_sd", NA), subgroup_primary = "x1"),
               "give `subgroup` too", fixed = TRUE)
})

test_that("criteria do not compare fits of two tables of one arm", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- function(p) {
    suppressMessages(suppressWarnings(mlumr(
      .sg_data(.sg_agd(subgroup_primary = p)), model = "spfa", seed = 2026
    )))
  }
  f1 <- fit("x1")
  expect_true(.assert_same_scoring_data(list(f1, f1), c("a", "b")))
  expect_error(.assert_same_scoring_data(list(f1, fit("x2")),
                                         c("x1 table", "x2 table")),
               "x1 table and x2 table differ in", fixed = TRUE)
})

test_that("count tables nest by patients and events and are fitted", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  withr::local_seed(2026)
  for (fam in c("poisson", "negbinomial")) {
    d <- data.frame(trt = "B", sub = c("x < 0", "x >= 0", "x < 1", "x >= 1"),
                    tab = c("a", "a", "b", "b"), n = c(40, 60, 70, 30),
                    r = c(10, 20, 15, 15), E = c(40, 60, 70, 30),
                    x_mean = 0, x_sd = 1)
    counts <- function(d) {
      set_agd(d, "trt", family = fam, outcome_n = "n", outcome_r = "r",
              outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
              subgroup = "sub", subgroup_table = "tab",
              subgroup_primary = "a")
    }
    # Events below 0 (10) cannot exceed events below 1 (15).
    agd <- counts(d)
    expect_identical(agd$data[[".subgroup"]], c("x < 0", "x >= 0"))
    d$r[3:4] <- c(5, 25)
    expect_error(counts(d), "counts 10 events below 0", fixed = TRUE)
    ipd <- set_ipd(data.frame(trt = "A", y = stats::rpois(100, 2),
                              x = stats::rnorm(100), t = 1),
                   "trt", "y", "x", family = fam, exposure = "t")
    dat <- suppressWarnings(add_integration(
      combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
    ))
    x <- dat$integration_points
    expect_true(all(x[1, , 1L] < 0) && all(x[2, , 1L] >= 0))
    fit <- suppressMessages(suppressWarnings(
      mlumr(dat, model = "spfa", seed = 2026)
    ))
    expect_identical(fit$stan_data$n_agd_rows, 2L)
    expect_match(paste(capture.output(print(fit)), collapse = "\n"),
                 "left out: table `b` (x < 1, x >= 1)", fixed = TRUE)
  }
})

test_that("the binary rows of a table arm share one follow-up time", {
  d <- data.frame(trt = "B", sub = c("x < 0", "x >= 0"), n = c(40, 60),
                  r = c(10, 20), t = c(1, 2), x_mean = 0, x_sd = 1)
  binary <- function(d) {
    set_agd(d, "trt", outcome_n = "n", outcome_r = "r", follow_up = "t",
            cov_means = "x_mean", cov_sds = "x_sd", subgroup = "sub")
  }
  expect_error(binary(d), "give the follow-up times 1, 2", fixed = TRUE)
  d$t <- 2
  expect_identical(nrow(binary(d)$data), 2L)
})
