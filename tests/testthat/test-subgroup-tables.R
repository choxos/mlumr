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
               "rows `x1 == 0` and `x1 >= 0` overlap", fixed = TRUE)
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
  # The range over every reporting unit: 200, 199 and 201 patients differ
  # by 2, beyond a tolerance of 1, though each table is within 1 of the
  # overall row.
  d <- .sg_rows()
  d$n <- c(200, 100, 99, 121, 80)
  expect_error(.sg_agd(d, subgroup_primary = "x1", subgroup_tolerance = 1),
               paste0("In arm AgD_Study (B), table `x2` counts 201 patients ",
                      "and table `x1` counts 199."), fixed = TRUE)
  expect_silent(.sg_agd(d, subgroup_primary = "x1", subgroup_tolerance = 2))
})

test_that("counts are whole numbers before the tables are checked", {
  d <- .sg_rows()
  d$n[[2]] <- 100 + 1e-9
  agd <- expect_silent(.sg_agd(d, subgroup_primary = "x1"))
  expect_identical(agd$data[[".n"]], c(100, 100))
  expect_identical(agd$subgroups[[".n"]], c(200, 100, 100, 120, 80))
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
  # The rows of a table may come in any order.
  expect_silent(.sg_agd(d[c(1, 3, 2, 5, 4), ], subgroup_table = "tab",
                        subgroup_primary = "a"))
  # On a continuous margin, add_integration() asks nothing more, even of
  # cuts at one value (`x1 < 0` and `x1 <= 0`).
  expect_no_error(.sg_data(.sg_agd(d, subgroup_table = "tab",
                                   subgroup_primary = "a")))
  d$sub[4:5] <- c("x1 <= 0", "x1 > 0")
  d$n[4:5] <- c(110, 90)
  d$r[4:5] <- c(20, 40)
  expect_no_error(.sg_data(.sg_agd(d, subgroup_table = "tab",
                                   subgroup_primary = "a")))
  # Events below 0 (20) cannot exceed events below 1.
  d$r[4:5] <- c(15, 45)
  expect_error(.sg_agd(d, subgroup_table = "tab", subgroup_primary = "a"),
               "counts 20 events below 0", fixed = TRUE)
})

test_that("whether tables nest does not depend on their order", {
  # Four reports of one cut, each a patient more than the one before: the
  # first and the last differ by three.
  read <- function(n) {
    d <- do.call(rbind, lapply(seq_along(n), function(j) {
      data.frame(trt = "B", tab = letters[[j]], sub = c("x1 < 0", "x1 >= 0"),
                 n = c(n[[j]], 100 - n[[j]]), r = c(10, 20), x1_mean = 0,
                 x1_sd = 1, x2_mean = 0.4)
    }))
    .sg_agd(d, subgroup_table = "tab", subgroup_primary = "a",
            subgroup_tolerance = 1)
  }
  for (n in list(30:33, c(30, 33, 31, 32), 33:30)) {
    expect_error(read(n), "of `x1` do not nest", fixed = TRUE)
  }
  expect_no_error(read(c(30, 31, 30, 31)))
})

test_that("a table that lost patients has no more person-time than the arm", {
  read <- function(E, n = c(100, 49, 50)) {
    d <- data.frame(trt = "B", sub = c(NA, "x < 0", "x >= 0"), n = n,
                    r = c(60, 20, 40), E = E, x_mean = 0, x_sd = 1)
    set_agd(d, "trt", family = "poisson", outcome_n = "n", outcome_r = "r",
            outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
            subgroup = "sub", subgroup_tolerance = 1)
  }
  expect_error(read(c(100, 500, 500)),
               "has a total exposure of 1000 for 99 of the 100 patients",
               fixed = TRUE)
  # The lost patient's time is unknown, up to the rounding of the reports.
  expect_no_error(read(c(100, 45, 50)))
  expect_no_error(read(c(100, 50, 51)))
  # An overall row that lost a patient bounds nothing.
  expect_no_error(read(c(100, 60, 60), n = c(99, 50, 50)))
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
    "Arm AgD_Study (B) gives `x1_mean` = 0 and -0.8 on rows 1 and 2. Every ",
    "row of a table arm carries the arm's covariate summaries"
  ), fixed = TRUE)
  d$x1_mean[[2]] <- 0
  expect_silent(.sg_agd(d, subgroup_primary = "x1"))
  # Given once or identically: no allowance for rounding is inferred, with
  # or without the overall row, in either order.
  d <- .sg_rows()
  d$x2_mean <- c(0, 0.41, NA, NA, NA)
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "gives `x2_mean` = 0 and 0.41 on rows 1 and 2", fixed = TRUE)
  expect_error(.sg_agd(d[c(2, 1, 3:5), ], subgroup_primary = "x1"),
               "gives `x2_mean` = 0.41 and 0 on rows 1 and 2", fixed = TRUE)
  d <- d[-1L, ]
  d$x1_mean[[1]] <- 0
  d$x1_sd[[1]] <- 1
  d$x2_mean[[3]] <- 0.4
  expect_error(.sg_agd(d, subgroup_primary = "x1"),
               "gives `x2_mean` = 0.41 and 0.4 on rows 1 and 3", fixed = TRUE)
  d$x2_mean[[1]] <- 0.4
  agd <- .sg_agd(d, subgroup_primary = "x1")
  expect_identical(agd$data$x2_mean, c(0.4, 0.4))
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
    paste0("AgD_Study (B), table `x1`, row 2 `x1 < 0`: 0.5 of the declared ",
           "distribution, 0.2 of the patients"), fixed = TRUE
  )
  # The rows of a table left out are checked the same way.
  d <- .sg_rows()
  d$n[4:5] <- c(180, 20)
  d$r[4:5] <- c(40, 20)
  w <- expect_warning(
    add_integration(
      combine_data(.sg_ipd(), .sg_agd(d, subgroup_primary = "x1")),
      n_int = 64L, verbose = FALSE,
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean)
    ),
    paste0("AgD_Study (B), table `x2`, row 4 `x2 == 0`: 0.6 of the declared ",
           "distribution, 0.9 of the patients"), fixed = TRUE
  )
  expect_false(grepl("table `x1`", conditionMessage(w), fixed = TRUE))
  # A condition the distribution cannot meet is refused.
  d <- .sg_rows()
  d$x1_sd[[1]] <- 0
  expect_error(.sg_data(.sg_agd(d, subgroup_primary = "x1")),
               "puts no patients in `x1 < 0`", fixed = TRUE)
})

# An arm reporting an ordered covariate `k` of three levels, 0, 1 and 2,
# by level and grouped, and a continuous `x1`.
.sg_ordered <- function(sub, n, tab = NULL, primary = NULL,
                        r = round(n / 4)) {
  d <- data.frame(trt = "B", sub = sub, n = n, r = r,
                  x1_mean = 0.1, x1_sd = 1, k_mean = 0.8, k_sd = sqrt(0.48))
  if (!is.null(tab)) d$tab <- tab
  set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "k_mean"), cov_sds = c("x1_sd", "k_sd"),
          subgroup = "sub", subgroup_table = if (!is.null(tab)) "tab",
          subgroup_primary = primary)
}

.sg_ordered_data <- function(agd, n_int = 64L, rho = 0.5) {
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(100, 1, 0.4),
                            x1 = stats::rnorm(100),
                            k = stats::rbinom(100, 2, 0.4)),
                 "trt", "y", c("x1", "k"))
  add_integration(combine_data(ipd, agd), n_int = n_int, verbose = FALSE,
                  cor = matrix(c(1, rho, rho, 1), 2), cor_adjust = "none",
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                  k = distr(stats::qbinom, size = 2, prob = k_mean / 2))
}

test_that("rows of an ordered covariate's levels reproduce the arm (oracle)", {
  rho <- 0.5
  p <- stats::dbinom(0:2, 2, 0.4)
  withr::local_seed(2026)
  z1 <- stats::rnorm(4e5)
  z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(4e5)
  x1 <- 0.1 + z1
  k <- stats::qbinom(stats::pnorm(z2), 2, 0.4)
  N <- 10000
  dat <- .sg_ordered_data(.sg_ordered(c("k == 0", "k == 1", "k == 2"), N * p),
                          n_int = 4096L)
  x <- dat$integration_points
  # Each row holds its level at every point.
  for (l in 0:2) expect_true(all(x[l + 1L, , 2L] == l))
  w <- rep(p, each = dim(x)[[2L]]) / dim(x)[[2L]]
  pooled <- cbind(as.vector(t(x[, , 1L])), as.vector(t(x[, , 2L])))
  wmean <- colSums(w * pooled)
  wcov <- crossprod(sqrt(w) * sweep(pooled, 2L, wmean))
  .sg_close(wmean, c(mean(x1), mean(k)), 0.01)
  .sg_close(sqrt(diag(wcov)), c(stats::sd(x1), stats::sd(k)), 0.01)
  .sg_close(wcov[1, 2] / sqrt(wcov[1, 1] * wcov[2, 2]), stats::cor(x1, k),
            0.01)
  for (l in 0:2) .sg_close(mean(x[l + 1L, , 1L]), mean(x1[k == l]), 0.01)
})

test_that("a table of an ordered covariate covers its levels", {
  p <- stats::dbinom(0:2, 2, 0.4)
  # Adjacent levels grouped; the gap between 0 and 1 holds no level.
  dat <- .sg_ordered_data(.sg_ordered(c("k <= 0", "k >= 1"),
                                      c(36, 64)))
  x <- dat$integration_points
  expect_true(all(x[1, , 2L] == 0) && all(x[2, , 2L] %in% 1:2))
  # A gap that holds a whole number is refused as soon as it is declared.
  expect_error(.sg_ordered(c("k == 0", "k == 2"), c(36, 64)),
               "rows `k == 0` and `k == 2` leave a gap", fixed = TRUE)
  # A level no row holds at an end is refused once the margin is known.
  agd <- .sg_ordered(c("k == 0", "k == 1"), c(36, 64))
  expect_error(.sg_ordered_data(agd), paste0(
    "Table `k` of arm AgD_Study (B) does not partition the arm's patients: ",
    "the distribution of `k` in add_integration() puts probability 0.16 on ",
    "`k` = 2, which no row holds."
  ), fixed = TRUE)
  # So is a level counted twice, as soon as it is declared.
  expect_error(.sg_ordered(c("k == 0", "k == 1", "k == 1", "k == 2"),
                           c(36, 24, 24, 16)),
               "rows `k == 1` and `k == 1` overlap", fixed = TRUE)
  # A table of levels and one of grouped levels of the same arm nest.
  agd <- .sg_ordered(c("k == 0", "k == 1", "k == 2", "k <= 1", "k >= 2"),
                     c(36, 48, 16, 84, 16), tab = rep(c("a", "b"), c(3, 2)),
                     primary = "a")
  expect_identical(agd$data[[".subgroup"]], c("k == 0", "k == 1", "k == 2"))
  expect_silent(.sg_ordered_data(agd))
  # A gap between whole cuts of a continuous covariate is refused there too.
  d <- .sg_rows()[1:3, ]
  d$sub[2:3] <- c("x1 <= 0", "x1 >= 1")
  expect_error(.sg_data(.sg_agd(d)), paste0(
    "puts probability 0.341 on values of `x1` around 0.441771, which no row ",
    "holds"
  ), fixed = TRUE)
  # A level of a covariate whose margin is continuous holds no patients.
  d$sub[2:3] <- c("x1 == 0", "x1 == 1")
  expect_error(.sg_data(.sg_agd(d)), paste0(
    "names the level `x1 == 0` of `x1`, whose distribution in ",
    "add_integration() is continuous"
  ), fixed = TRUE)
})

test_that("a nominal variable stays refused as a table variable", {
  # A region of three levels given as indicators `a` and `b`.
  d <- data.frame(trt = "B", sub = c("a == 1", "b == 1", "a == 0"),
                  tab = "region", n = c(30, 30, 40), r = c(10, 10, 10),
                  a_mean = 0.3, b_mean = 0.3)
  expect_error(
    set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("a_mean", "b_mean"),
            cov_types = c("binary", "binary"), subgroup = "sub",
            subgroup_table = "tab"),
    "of a nominal variable given as indicator columns, are not supported",
    fixed = TRUE
  )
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
  # Sizes at the declared shares: the rows as fitted are the arm.
  .sg_close(a$mean, b$mean, 0.01)
  .sg_close(a$cov, b$cov, 0.02)
  # One population: the moments are those of the masses and points.
  m <- colSums(a$q * a$x)
  expect_equal(a$mean, m, tolerance = 1e-12)
  expect_equal(a$cov, crossprod(sqrt(a$q) * sweep(a$x, 2L, m)),
               tolerance = 1e-12, ignore_attr = TRUE)
  # Rows of 120 and 80 patients by `x2` against a declared prevalence of
  # 0.5: the arm as fitted holds 0.4, and its mean says so.
  rows <- .sg_rows()[c(1, 4, 5), ]
  rows$x2_mean[[1]] <- 0.5
  dat <- .sg_data(.sg_agd(rows))
  a <- .agd_population_rows(dat, "AgD_Study", dat$covariates)
  expect_equal(a$mean[["x2"]], 0.4, tolerance = 1e-12)
  expect_equal(sum(a$q * a$x[, "x2"]), 0.4, tolerance = 1e-12)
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
  # Rows by their index in agd$data and, beside it, their position as given.
  for (tab in list(out$marginals, out$correlations)) {
    at <- match("agd_row", names(tab))
    expect_identical(names(tab)[at + 1L], "input_row")
    expect_identical(tab$input_row, c(2L, 3L)[tab$agd_row])
  }
  # Data without tables return the tables they returned before.
  plain <- .sg_rows()[1, ]
  plain$sub <- NULL
  dat <- .sg_data(set_agd(plain, "trt", outcome_n = "n", outcome_r = "r",
                          cov_means = c("x1_mean", "x2_mean"),
                          cov_sds = c("x1_sd", NA),
                          cov_types = c("continuous", "binary")))
  out <- check_integration(
    dat, x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean), verbose = FALSE
  )
  expect_false("input_row" %in% c(names(out$marginals),
                                  names(out$correlations)))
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
  # Before the points, a table's partition is not yet checked in full.
  expect_error(
    naive(combine_data(.sg_ipd(), .sg_agd(subgroup_primary = "x1"))),
    "Run add_integration() first.", fixed = TRUE
  )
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

test_that("a count table arm is the mixture of its rows by patients", {
  withr::local_seed(2026)
  rho <- 0.5
  cor <- matrix(c(1, rho, rho, 1), 2)
  rows <- data.frame(trt = "B", sub = c("x1 < 0", "x1 >= 0"),
                     n = c(500, 500), r = c(20, 80), E = c(100, 900),
                     x1_mean = 0, x1_sd = 1, x2_mean = 0.4)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rpois(200, 1), t = 1,
                            x1 = stats::rnorm(200),
                            x2 = stats::rbinom(200, 1, 0.5)),
                 "trt", "y", c("x1", "x2"), family = "poisson",
                 exposure = "t")
  agd <- function(sub) {
    set_agd(rows, "trt", family = "poisson", outcome_n = "n",
            outcome_r = "r", outcome_E = "E",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            cov_types = c("continuous", "binary"), subgroup = sub)
  }
  integrate <- function(a) {
    suppressWarnings(add_integration(
      combine_data(ipd, a), n_int = 1024L, verbose = FALSE, cor = cor,
      cor_adjust = "none",
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean)
    ))
  }
  table <- integrate(agd("sub"))
  pooled <- .agd_population_rows(table, "AgD_Study", table$covariates)
  # The rows hold half the arm's patients each, whatever their exposure.
  expect_equal(sum(pooled$q[seq_len(1024L)]), 0.5)
  # The overall arm, one row of the same distribution.
  plain <- rows[1, ]
  plain$sub <- NULL
  overall <- integrate(set_agd(
    plain, "trt", family = "poisson", outcome_n = "n", outcome_r = "r",
    outcome_E = "E", cov_means = c("x1_mean", "x2_mean"),
    cov_sds = c("x1_sd", NA), cov_types = c("continuous", "binary")
  ))
  arm <- .agd_population_rows(overall, "AgD_Study", overall$covariates)
  .sg_close(pooled$cov, arm$cov, 0.02)
})

test_that("messages name aggregate rows by their positions as given", {
  # Rows 1 to 5 report arm B overall and by two tables; row 6 is arm C.
  d <- rbind(.sg_rows(), data.frame(
    trt = "C", sub = NA, n = 50, r = 10, x1_mean = 3, x1_sd = 1,
    x2_mean = 0.4
  ))
  d$study <- c(rep("S1", 5), "S2")
  agd <- set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), study = "study",
                 subgroup = "sub", subgroup_primary = "x1")
  expect_identical(agd$data[[".input_row"]], c(2L, 3L, 6L))
  # Strata whose counts miss the row's size, after their rows are mapped.
  expect_error(
    set_strata(agd, data.frame(row = 6, x1 = c(0, 1), x2 = c(0, 1),
                               count = c(30, 10)), tolerance = 10),
    "The counts of the strata of row(s) 6 sum to 40", fixed = TRUE
  )
  # A declared mean the distribution does not give, on row 6.
  expect_warning(
    add_integration(combine_data(.sg_ipd(), agd), n_int = 64L,
                    verbose = FALSE, x1 = distr(stats::qnorm, mean = 0, sd = 1),
                    x2 = distr(qbern, prob = x2_mean)),
    "x1 (AgD row 6 of agd[[1]]): declared mean 0, SD 1; reported mean 3",
    fixed = TRUE
  )
  # Two studies of aggregate rows make data of the second shape, whose
  # positions count within each source.
  dat <- .sg_data(agd)
  expect_match(.binomial2_row_names(dat, 3L),
               "row 6 of agd[[1]] (treatment C", fixed = TRUE)
  layout <- .build_layout(dat, model = "spfa")
  expect_identical(.identification_design(dat, layout)$input_agd,
                   c(2L, 3L, 6L))
  # A condition the distribution cannot meet, on row 2.
  d$x1_sd[[1]] <- 0
  expect_error(.sg_data(.sg_agd(d[1:5, ], subgroup_primary = "x1")),
               "Aggregate row 2 (AgD_Study (B)): ", fixed = TRUE)
  # Centering that merges points names the row as given.
  pts <- array(c(0, 1), c(1, 2, 1))
  expect_error(.check_grid_nodes_kept(pts, pts * 0, "x1", rows = 6L),
               "on aggregate row 6,", fixed = TRUE)
})

# Three treatments in four studies (helper-network-fixtures.R), with study
# S3's arm C reported overall and by tables of `x1` and `x2`; the likelihood
# fits the `x1` table.
.sg_network <- function(n_x2 = c(72, 48),
                        second = .net_agd_frame("B", "S4", 0.1, 0.5, n = 80,
                                                r = 30)) {
  c_rows <- data.frame(
    trt = "C", study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(120, 60, 60, n_x2), r = c(40, 15, 25, 30, 10),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  tables <- set_agd(c_rows, "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("x1_mean", "x2_mean"),
                    cov_sds = c("x1_sd", NA), study = "study",
                    subgroup = "sub", subgroup_primary = "x1")
  dat <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(tables,
               .net_agd(second))
  )
  d <- .net_distr()
  .net_integrate(dat, x1 = d$x1, x2 = d$x2)
}

test_that("a fit of several treatments and studies reads one table", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .sg_network()
  agd <- dat$agd$data
  expect_identical(agd[[".subgroup"]], c("x1 < 0", "x1 >= 0", NA))
  expect_identical(agd[[".input_row"]], c(2L, 3L, 1L))
  fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
  sd <- env$stan_data
  expect_identical(as.numeric(sd$n_agd), c(60, 60, 80))
  expect_identical(as.numeric(sd$r_agd), c(15, 25, 30))
  # The points reach the backend centered, one shift for every row, so the
  # sent points of row 1 all lie below those of row 2.
  expect_lt(max(sd$X_int[1L, , 1L]), min(sd$X_int[2L, , 1L]))
  x <- dat$integration_points
  expect_true(all(x[1, , "x1"] < 0) && all(x[2, , "x1"] >= 0))
  center <- as.numeric(sd$X_int[1, 1, 1] - x[1, 1, "x1"])
  expect_equal(as.numeric(sd$X_int[1:2, , 1]) - center,
               as.numeric(x[1:2, , "x1"]), tolerance = 1e-12)
  line <- paste0("S3 (C): fits table `x1` (x1 < 0, x1 >= 0); left out: ",
                 "table `x2` (x2 == 0, x2 == 1), the overall row")
  expect_identical(.subgroup_left_out(fit$data), line)
  expect_output(print(fit), line, fixed = TRUE)
  # The tables of data of this shape are checked against each study's
  # distribution too.
  expect_warning(.sg_network(n_x2 = c(108, 12)), paste0(
    "S3 (C), table `x2`, row 4 of agd[[1]] `x2 == 0`: 0.6 of the declared ",
    "distribution, ",
    "0.9 of the patients"
  ), fixed = TRUE)
})

test_that("integration_sensitivity() redraws table rows given conditions", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .sg_network()
  fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
  base <- env$stan_data$X_int
  sent <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent[[length(sent) + 1L]] <<- stan_data
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  out <- suppressWarnings(integration_sensitivity(
    fit, cor_scale = 0, verbose = FALSE, chains = 1, iter = 2, warmup = 1,
    estimand = list(population = "S3")
  ))
  expect_s3_class(out, "data.frame")
  # The original and the scenario of independent covariates.
  expect_length(sent, 2L)
  expect_identical(sent[[1L]]$X_int, base)
  indep <- sent[[2L]]
  expect_identical(as.numeric(indep$n_agd), c(60, 60, 80))
  # The table's covariate is drawn given each row's condition; with the
  # covariates independent, `x2` of the rows is the arm's own margin.
  center <- as.numeric(base[1, 1, 1] - dat$integration_points[1, 1, "x1"])
  expect_true(all(indep$X_int[1, , 1] - center < 0))
  expect_true(all(indep$X_int[2, , 1] - center >= 0))
  expect_false(identical(indep$X_int[1:2, , 2], base[1:2, , 2]))
  expect_identical(indep$X_int[1, , 2], indep$X_int[2, , 2])
  # A prior sensitivity refit reads the same rows and points.
  sent <- list()
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 1,
                                     verbose = FALSE, chains = 1, iter = 2,
                                     warmup = 1,
                                     estimand = list(population = "S3")))
  expect_identical(sent[[1L]]$X_int, base)
  expect_identical(sent[[1L]]$n_agd, env$stan_data$n_agd)
})

test_that("each imputation keeps the tables and draws given the conditions", {
  frame <- function(k) {
    i <- seq_len(40)
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 40),
               x1 = round(sin(1.3 * i) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k) > 0))
  }
  ipd <- set_ipd(imputations(frame(1), frame(2)), "trt", "y", c("x1", "x2"))
  integrate <- function(ipd) {
    suppressWarnings(add_integration(
      combine_data(ipd, .sg_agd(subgroup_primary = "x1")), n_int = 64L,
      verbose = FALSE, x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean)
    ))
  }
  dat <- integrate(ipd)
  expect_s3_class(dat, "mlumr_mi_data")
  one <- .sg_agd(subgroup_primary = "x1")
  for (k in 1:2) {
    imp <- dat$imputations[[k]]
    expect_identical(imp$agd$data[[".subgroup"]], c("x1 < 0", "x1 >= 0"))
    expect_identical(imp$agd$subgroups, one$subgroups)
    x <- imp$integration_points
    expect_true(all(x[1, , "x1"] < 0) && all(x[2, , "x1"] >= 0))
    # The points are those of that imputation's own data.
    own <- integrate(set_ipd(frame(k), "trt", "y", c("x1", "x2")))
    expect_identical(x, own$integration_points)
  }
  # Each imputation's correlation moves its points.
  expect_false(identical(dat$imputations[[1L]]$integration_points,
                         dat$imputations[[2L]]$integration_points))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(mlumr(dat, chains = 1, iter = 2, warmup = 1,
                                seed = 2026, refresh = 0, verbose = FALSE))
  expect_identical(as.numeric(env$stan_data$n_agd), c(100, 100))
  expect_output(print(fit), "left out: table `x2`", fixed = TRUE)
})

test_that("tables of an ordered covariate tie where they hold one level", {
  # `k <= 1` and `k < 2` hold the same patients of a margin on 0, 1, 2:
  # set_agd() sees two cuts, add_integration() one boundary.
  tables <- function(n_b, r_b) {
    .sg_ordered(c("k <= 1", "k >= 2", "k < 2", "k >= 2"), c(84, 16, n_b),
                tab = rep(c("a", "b"), each = 2), primary = "a",
                r = c(21, 4, r_b))
  }
  agd <- tables(c(90, 10), c(22, 3))
  expect_error(.sg_ordered_data(agd), paste0(
    "In arm AgD_Study (B), tables `a` and `b` of `k` do not nest: table `a` ",
    "counts 84 patients up to its row `k <= 1`, and table `b` counts 90 up ",
    "to its row `k < 2`. Under the distribution of `k` given to ",
    "add_integration() the two hold the same patients, so their counts ",
    "agree (`subgroup_tolerance` = 0)."
  ), fixed = TRUE)
  expect_silent(.sg_ordered_data(tables(c(84, 16), c(21, 4))))
  # Equivalent boundaries `k <= 0` and `k < 1`: 36 against 40 patients.
  agd <- .sg_ordered(c("k <= 0", "k > 0", "k < 1", "k >= 1"),
                     c(36, 64, 40, 60), tab = rep(c("a", "b"), each = 2),
                     primary = "a", r = c(9, 16, 10, 15))
  expect_error(.sg_ordered_data(agd), paste0(
    "table `a` counts 36 patients up to its row `k <= 0`, and table `b` ",
    "counts 40 up to its row `k < 1`."
  ), fixed = TRUE)
})

test_that("tables nest whatever the order of their rows", {
  # `k > 0` and `k == 0` share the lower end 0; the closed one comes first.
  for (o in list(1:4, c(2, 1, 3, 4))) {
    agd <- .sg_ordered(c("k == 0", "k > 0", "k <= 1", "k > 1")[o],
                       c(36, 64, 84, 16)[o], tab = c("a", "a", "b", "b"),
                       primary = "a")
    expect_identical(agd$data[[".subgroup"]], c("k == 0", "k > 0")[o[1:2]])
    expect_silent(.sg_ordered_data(agd))
  }
})

test_that("the rows of a table arm share one distribution", {
  rows <- .sg_rows()
  rows$n <- c(200, 90, 110, 120, 80)
  integrate <- function(x2) {
    add_integration(
      combine_data(.sg_ipd(), .sg_agd(rows, subgroup_primary = "x1")),
      n_int = 64L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd), x2 = x2
    )
  }
  expect_error(integrate(distr(qbern, prob = .n / 200)), paste0(
    "In arm AgD_Study (B), the argument `prob` of the distribution of `x2` ",
    "given to add_integration() is 0.45 on row 2 and 0.55 on row 3. The ",
    "rows of a table share the arm's distribution"
  ), fixed = TRUE)
  # The rows left out are read too: their sizes differ from the fitted ones.
  rows$n <- c(200, 100, 100, 120, 80)
  expect_error(integrate(distr(qbern, prob = .n / 250)),
               "is 0.4 on row 2 and 0.8 on row 1.", fixed = TRUE)
  expect_no_error(suppressWarnings(integrate(distr(qbern, prob = x2_mean))))
})

test_that("rows of data of the second shape are named with their source", {
  # Table rows 2 and 3 of agd[[1]]; rows 1 and 2 of agd[[2]], whose row 2
  # shares a position with a table row.
  second <- rbind(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30),
                  .net_agd_frame("C", "S5", 0.2, 0.4, n = 70, r = 20))
  dat <- suppressWarnings(.sg_network(second = second))
  expect_identical(dat$agd$data[[".input_row"]], c(2L, 3L, 1L, 2L))
  expect_identical(dat$agd$subgroups[[".source"]], rep(1L, 5))
  expect_identical(
    .binomial2_row_names(dat, c(1L, 4L)),
    paste0("row 2 of agd[[1]] (treatment C, study S3), ",
           "row 2 of agd[[2]] (treatment C, study S5)")
  )
  layout <- .build_layout(dat, model = "spfa")
  expect_identical(.identification_design(dat, layout)$text_agd,
                   c("2 of agd[[1]]", "3 of agd[[1]]", "1 of agd[[2]]",
                     "2 of agd[[2]]"))
  expect_warning(.sg_network(n_x2 = c(108, 12), second = second),
                 "S3 (C), table `x2`, row 4 of agd[[1]] `x2 == 0`",
                 fixed = TRUE)
  # check_binomial2() gives each row's source beside its position, and the
  # rows it flags are named with it.
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stan_data$agd_family <- 1L
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  fit <- suppressWarnings(mlumr(dat, model = "spfa",
                                agd_likelihood = "binomial_moments",
                                chains = 1, iter = 2, warmup = 1, seed = 2026,
                                refresh = 0, verbose = FALSE))
  rows <- check_binomial2(fit)$rows
  expect_identical(names(rows)[1:2], c("row", "source"))
  expect_identical(as.integer(rows$row), c(2L, 3L, 1L, 2L))
  expect_identical(as.integer(rows$source), c(1L, 1L, 2L, 2L))
  flagged <- list(likelihood = "binomial_moments",
                  rows = transform(rows, floor_share = c(0, 0.5, 0, 0.5)))
  expect_identical(.flagged_rows(flagged), c("3 of agd[[1]]", "2 of agd[[2]]"))
  # Data of the second shape without tables name rows as before.
  plain <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30)),
    agd = list(.net_agd(.net_agd_frame("C", "S3", 0, 0.4)), .net_agd(second))
  )
  expect_identical(.binomial2_row_names(plain, 3L),
                   "row 3 (treatment C, study S5)")
})
