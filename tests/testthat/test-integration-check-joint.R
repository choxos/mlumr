# check_integration() on joint arms (set_agd(subgroup_method = "joint")):
# each cell judged as a row, by its law, its probability and reported share,
# and at twice n_int.

.cj_agd <- function(n2 = c(120, 80), x2_mean = 0.4, x3 = FALSE) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, n2), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(x2_mean, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
  covs <- c("x1", "x2")
  sds <- c("x1_sd", NA)
  types <- c("continuous", "binary")
  if (x3) {
    rows$x3_mean <- c(0.5, NA, NA, NA, NA)
    rows$x3_sd <- c(2, NA, NA, NA, NA)
    covs <- c(covs, "x3")
    sds <- c(sds, "x3_sd")
    types <- c(types, "continuous")
  }
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = paste0(covs, "_mean"), cov_sds = sds,
          cov_types = types, subgroup = "sub", subgroup_method = "joint")
}

.cj_ipd <- function(x3 = FALSE, n = 300) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(n)
  df <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                   x2 = stats::rbinom(n, 1, stats::plogis(1.2 * x1)))
  covs <- c("x1", "x2")
  if (x3) {
    df$x3 <- stats::rnorm(n)
    covs <- c(covs, "x3")
  }
  set_ipd(df, "trt", "y", covs)
}

.cj_data <- function(cor, n_int = 64L, x3 = FALSE, agd = .cj_agd(x3 = x3)) {
  ds <- list(x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
             x2 = distr(qbern, prob = x2_mean))
  if (x3) ds$x3 <- distr(stats::qnorm, mean = x3_mean, sd = x3_sd)
  dat <- suppressWarnings(do.call(add_integration, c(
    list(combine_data(.cj_ipd(x3), agd), n_int = n_int, verbose = FALSE,
         cor = cor, cor_adjust = if (is.null(cor)) "spearman" else "none"),
    ds
  )))
  list(dat = dat, ds = ds)
}

.cj_check <- function(d, verbose = FALSE) {
  suppressWarnings(do.call(check_integration,
                           c(list(d$dat, verbose = verbose), d$ds)))
}

test_that("independent splits give the product of two one-way laws", {
  # Latent correlation 0: in each cell x1 has its one-way law, a normal
  # truncated to its table's row, and x3 its margin; the cell probability is
  # the product of the two rows' probabilities.
  d <- .cj_data(diag(3), x3 = TRUE)
  ck <- .cj_check(d)
  cells <- ck$cells
  expect_identical(nrow(cells), 12L)
  pos <- stats::dnorm(0) / 0.5
  trunc_sd <- sqrt(1 - pos^2)
  for (cell in c("11", "10", "01", "00")) {
    at <- cells[cells$cell == cell, ]
    x1 <- at[at$covariate == "x1", ]
    sign <- if (substr(cell, 1, 1) == "1") 1 else -1
    expect_equal(x1$mean_target, sign * pos, tolerance = 1e-6)
    expect_equal(x1$sd_target, trunc_sd, tolerance = 1e-6)
    x2 <- at[at$covariate == "x2", ]
    expect_identical(x2$mean_target, if (substr(cell, 2, 2) == "1") 1 else 0)
    x3 <- at[at$covariate == "x3", ]
    expect_equal(x3$mean_target, 0.5, tolerance = 1e-6)
    expect_equal(x3$sd_target, 2, tolerance = 1e-6)
    p2 <- if (substr(cell, 2, 2) == "1") 0.4 else 0.6
    expect_equal(unique(at$probability), 0.5 * p2, tolerance = 1e-6)
  }
  expect_identical(ck$verdict$cell_probabilities, "close")
  expect_identical(ck$verdict$cell_moments, "close")
})

test_that("each cell's law agrees with direct quadrature", {
  # x1 standard normal cut at 0, x2 binary 0.4, latent correlation 0.7.
  d <- .cj_data(matrix(c(1, 0.7, 0.7, 1), 2))
  ck <- .cj_check(d)
  cl <- d$dat$joint_cells[[1L]]
  s <- sqrt(1 - 0.49)
  lv <- list("11" = c(1, 1), "10" = c(1, 2), "01" = c(2, 1), "00" = c(2, 2))
  for (cell in names(lv)) {
    i1 <- cl$z[[1]][[lv[[cell]][1]]]
    i2 <- cl$z[[2]][[lv[[cell]][2]]]
    g <- function(z) {
      stats::dnorm(z) * (stats::pnorm((i2[2] - 0.7 * z) / s) -
                           stats::pnorm((i2[1] - 0.7 * z) / s))
    }
    lo <- max(i1[1], -40)
    hi <- min(i1[2], 40)
    p <- stats::integrate(g, lo, hi, rel.tol = 1e-12)$value
    m <- stats::integrate(function(z) z * g(z), lo, hi, rel.tol = 1e-12)$value / p
    m2 <- stats::integrate(function(z) z^2 * g(z), lo, hi, rel.tol = 1e-12)$value / p
    x1 <- ck$cells[ck$cells$cell == cell & ck$cells$covariate == "x1", ]
    expect_equal(x1$mean_target, m, tolerance = 1e-6, info = cell)
    expect_equal(x1$sd_target, sqrt(m2 - m^2), tolerance = 1e-6, info = cell)
    # Stored to six decimals.
    expect_lt(abs(x1$probability - p), 1e-6)
  }
  # The cell points are within their budgets at 64 points.
  expect_true(all(ck$cells$grid_error <= 1))
  expect_identical(ck$verdict$cell_resolution, "stable")
})

test_that("a coarse grid and inconsistent shares are named", {
  coarse <- .cj_check(.cj_data(matrix(c(1, 0.7, 0.7, 1), 2), n_int = 8L))
  expect_identical(coarse$verdict$cell_moments, "review")
  expect_gt(max(coarse$cells$grid_error), 1)
  # The doubled grid's cells differ from the coarse grid's.
  expect_gt(max(coarse$cells$resolution_error), 1)
  expect_identical(coarse$verdict$cell_resolution, "review")
  # The second table reports 150 of 200 patients at x2 == 0, against a
  # declared prevalence of x2 of 0.4: the reported shares depart from the
  # cell probabilities.
  off <- .cj_check(.cj_data(matrix(c(1, 0.3, 0.3, 1), 2),
                            agd = .cj_agd(n2 = c(150, 50))))
  expect_identical(off$verdict$cell_shares, "review")
  printed <- capture.output(.cj_check(.cj_data(matrix(c(1, 0.3, 0.3, 1), 2)),
                                      verbose = TRUE))
  expect_true(any(grepl("^Joint arms: 1, AgD_Study \\(B\\); four cells each",
                        printed)))
})

test_that("an estimated correlation is judged at the nodes the fit uses", {
  d <- .cj_data(NULL)
  ck <- .cj_check(d)
  expect_identical(sort(unique(ck$cells$node)), 1:3)
  nodes <- .joint_pooling_nodes(d$dat)
  rho <- as.vector(tapply(ck$cells$rho, ck$cells$node, unique))
  expect_equal(rho, round(nodes$rho, 6), tolerance = 1e-12)
})

test_that("two binary tables alone are four profiles, checked by equality", {
  withr::local_seed(2026)
  n <- 200
  x1 <- stats::rbinom(n, 1, 0.5)
  x2 <- stats::rbinom(n, 1, stats::plogis(-0.4 + 1.2 * x1))
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                            x2 = x2), "trt", "y", c("x1", "x2"))
  rows <- data.frame(trt = "B",
                     sub = c(NA, "x1 == 0", "x1 == 1", "x2 == 0", "x2 == 1"),
                     n = c(200, 110, 90, 120, 80), r = c(60, 30, 30, 35, 25),
                     x1_mean = c(0.45, NA, NA, NA, NA),
                     x2_mean = c(0.4, NA, NA, NA, NA))
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_types = c("binary", "binary"), subgroup = "sub",
                 subgroup_method = "joint")
  ds <- list(x1 = distr(qbern, prob = x1_mean), x2 = distr(qbern, prob = x2_mean))
  dat <- suppressWarnings(do.call(add_integration, c(list(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    cor = matrix(c(1, 0.3, 0.3, 1), 2), cor_adjust = "none"
  ), ds)))
  ck <- suppressWarnings(do.call(check_integration,
                                 c(list(dat, verbose = FALSE), ds)))
  expect_true(all(ck$cells$grid_error == 0))
  expect_true(all(ck$cells$resolution_error == 0))
  expect_identical(ck$verdict$cell_moments, "close")
})

test_that("cell probabilities that miss the declared margins are named", {
  d <- .cj_data(matrix(c(1, 0.3, 0.3, 1), 2))
  ok <- .cj_check(d)
  expect_lt(max(ok$cells$probability_error), 1)
  # Probabilities moved off the declared margins (as a corrupted object would
  # hold them) are caught.
  d$dat$joint_cells[[1L]]$log_pi[[1L]] <- d$dat$joint_cells[[1L]]$log_pi[[1L]] +
    1e-6
  bad <- .cj_check(d)
  expect_identical(bad$verdict$cell_probabilities, "review")
})

test_that("a joint arm of data with several studies is judged by its study", {
  src <- readLines(test_path("test-subgroup-joint-readers.R"))
  i <- grep("^.jr_network_raw <- function", src)
  j <- grep("^.jr_network <- function", src)
  eval(parse(text = src[i:(j + 3L)]))
  dat <- .jr_network()
  ck <- suppressWarnings(check_integration(dat, verbose = FALSE))
  expect_identical(unique(ck$cells$study), "S3")
  expect_identical(unique(ck$cells$treatment), "C")
  expect_identical(sort(unique(ck$cells$node)), 1:3)
  expect_identical(ck$verdict$cell_moments, "close")
  # The record row is judged as a drawn row of its study.
  expect_true(2L %in% ck$rows$agd_row)
})
