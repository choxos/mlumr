# check_integration() on joint arms (set_agd(subgroup_method = "joint")):
# each cell judged as a row, by its law, its probability and reported share,
# and at twice n_int.

.cj_agd <- function(n2 = c(120, 80), x2_mean = 0.4, x3 = FALSE, x3_mean = 0.5,
                    x3_sd = 2) {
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
    rows$x3_mean <- c(x3_mean, NA, NA, NA, NA)
    rows$x3_sd <- c(x3_sd, NA, NA, NA, NA)
    covs <- c(covs, "x3")
    sds <- c(sds, if (is.na(x3_sd)) NA else "x3_sd")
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

.cj_data <- function(cor, n_int = 64L, x3 = FALSE, agd = .cj_agd(x3 = x3),
                     x3_distr = distr(stats::qnorm, mean = x3_mean,
                                      sd = x3_sd)) {
  ds <- list(x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
             x2 = distr(qbern, prob = x2_mean))
  if (x3) ds$x3 <- x3_distr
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
  # The second table reports 170 of 200 patients at x2 == 0, against a
  # declared prevalence of x2 of 0.4: the reported shares depart from the
  # cell probabilities by more than 3 standard errors of a share of 200.
  off <- .cj_check(.cj_data(matrix(c(1, 0.3, 0.3, 1), 2),
                            agd = .cj_agd(n2 = c(170, 30))))
  expect_identical(off$verdict$cell_shares, "review")
  expect_gt(max(abs(off$cells$share_z)), 3)
  printed <- capture.output(.cj_check(.cj_data(matrix(c(1, 0.3, 0.3, 1), 2)),
                                      verbose = TRUE))
  expect_true(any(startsWith(
    printed, "Joint arms: 1, AgD_Study (B); the cells of two tables each"
  )))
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

test_that("a correlation given to the check reaches the cells", {
  # Points of independent tables, checked at a latent correlation of 0.6:
  # the cells' laws are those of data integrated at 0.6.
  at <- matrix(c(1, 0.6, 0.6, 1), 2L)
  d <- .cj_data(diag(2))
  want <- .cj_check(.cj_data(at))$cells
  law <- c("cell", "covariate", "rho", "mean_target", "sd_target",
           "probability", "reported_share", "mean_doubled", "sd_doubled")
  ck <- suppressWarnings(do.call(check_integration, c(
    list(d$dat, verbose = FALSE, cor = at, cor_adjust = "none"), d$ds
  )))
  expect_equal(ck$cells[law], want[law], tolerance = 1e-5)
  expect_equal(ck$cells$mean_current, .cj_check(d)$cells$mean_current)
  expect_identical(ck$verdict$cell_moments, "review")
  expect_identical(ck$verdict$cell_resolution, "review")
})

test_that("an arm with a given correlation is judged once beside a pooled one", {
  # The correlation of S3 is estimated, so its cells are judged at the three
  # nodes; that of S4 is given, so its stored points are.
  joint <- function(study) {
    set_agd(data.frame(
      trt = "C", study = study,
      sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
      n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
      x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
      x2_mean = c(0.4, NA, NA, NA, NA)
    ), "trt", outcome_n = "n", outcome_r = "r",
    cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
    study = "study", subgroup = "sub", subgroup_method = "joint")
  }
  given <- matrix(c(1, 0.3, 0.3, 1), 2,
                  dimnames = rep(list(c("x1", "x2")), 2))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd = list(.net_ipd("A", "S1", 30),
                            .net_ipd("B", "S2", 20, shift = 0.3)),
                 agd = list(joint("S3"), joint("S4"))),
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean),
    n_int = 64L, cor = list(S4 = given),
    cor_margins = list(x2 = distr(qbern, prob = 0.4)), verbose = FALSE
  ))
  check <- function(d) suppressWarnings(check_integration(d, verbose = FALSE))
  ck <- check(dat)
  node <- split(ck$cells$node, ck$cells$study)
  expect_identical(sort(unique(node$S3)), 1:3)
  expect_true(all(is.na(node$S4)))
  expect_length(node$S4, length(node$S3) / 3)
  expect_identical(ck$verdict$cell_moments, "close")
  # A stored point of S4 that is not a number is not drawn anew.
  at <- which(vapply(dat$joint_cells, `[[`, "", "study") == "S4")
  dat$joint_cells[[at]]$X[1L, 1L, "x1"] <- NaN
  bad <- check(dat)
  expect_identical(bad$verdict$cell_moments, "not finite")
  expect_identical(bad$rows$status[bad$rows$study == "S4"], "not finite")
  expect_false(any(is.nan(bad$cells$grid_error[bad$cells$study == "S3"])))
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
  # The record row is judged as a row of its study and by its own cells.
  arm <- ck$rows[ck$rows$agd_row == 2L, ]
  expect_identical(arm$points, "joint cells")
  expect_identical(arm$cell_moments, "close")
  expect_true(all(is.na(ck$rows$cell_moments[ck$rows$agd_row != 2L])))
  # A correlation given for the arm's study replaces the estimate and its
  # nodes; the cells are then judged at it.
  given <- dat$integration_specs$studies[["S3"]]$cor
  given[] <- -0.4
  diag(given) <- 1
  at <- suppressWarnings(check_integration(dat, verbose = FALSE,
                                           cor = list(S3 = given)))
  expect_true(all(is.na(at$cells$node)))
  expect_length(unique(at$cells$rho), 1L)
  expect_lt(at$cells$rho[[1L]], -0.2)
  expect_identical(at$verdict$cell_moments, "review")
  # A cell point that is not a number fails the arm's row loudly, and a
  # drawn row's point that is not a number fails that row.
  # (The arm's cells are rebuilt at the nodes of its estimated correlation,
  # so the cell table is altered directly.)
  cells <- ck$cells
  cells$grid_error[[1L]] <- NaN
  rows <- .rows_with_cells(ck$rows, cells)
  expect_identical(rows$status[rows$agd_row == 2L], "not finite")
  expect_identical(rows$cell_moments[rows$agd_row == 2L], "not finite")
  expect_true(is.nan(rows$worst[rows$agd_row == 2L]))
  expect_warning(.warn_not_finite(list(verdict = ck$verdict, rows = rows)),
                 "aggregate rows 2\\)")
  bad <- dat
  bad$integration_points[1L, 1L, "x1"] <- NaN
  expect_warning(ck <- check_integration(bad, verbose = FALSE),
                 "aggregate rows 1\\b")
  expect_identical(ck$rows$status[ck$rows$agd_row == 1L], "not finite")
  expect_identical(ck$verdict$resolution, "not finite")
  out <- suppressWarnings(capture.output(check_integration(bad)))
  expect_true(any(grepl("1 not finite", out, fixed = TRUE)))
})

test_that("a further covariate declared constant is judged by equality", {
  lat <- matrix(c(1, 0.3, 0.2, 0.3, 1, 0.1, 0.2, 0.1, 1), 3)
  for (c3 in c(0, 3.7, 1 / 3, 123.456)) {
    d <- .cj_data(lat, x3 = TRUE,
                  agd = .cj_agd(x3 = TRUE, x3_mean = c3, x3_sd = NA),
                  x3_distr = distr(stats::qnorm, mean = x3_mean, sd = 0))
    ck <- .cj_check(d)
    x3 <- ck$cells[ck$cells$covariate == "x3", ]
    info <- paste("constant", c3)
    expect_identical(nrow(x3), 4L, info = info)
    expect_true(all(x3$sd_target == 0), info = info)
    expect_equal(x3$mean_target, rep(c3, 4L), tolerance = 1e-6, info = info)
    expect_true(all(x3$grid_error == 0 & x3$resolution_error == 0),
                info = info)
    expect_identical(ck$verdict$cell_moments, "close", info = info)
    # A point off the constant is beyond every budget.
    d$dat$joint_cells[[1L]]$X[1L, 1L, "x3"] <- c3 + 1e-3
    expect_identical(.cj_check(d)$verdict$cell_moments, "review", info = info)
  }
})

test_that("reported shares are judged on the sampling scale of the cohort", {
  # The second table reports 82 of 200 patients at x2 == 1 against a declared
  # prevalence of 0.4: well within the sampling spread of a share of 200,
  # though beyond the mean budget at a prevalence's SD.
  d <- .cj_data(matrix(c(1, 0.3, 0.3, 1), 2), agd = .cj_agd(n2 = c(118, 82)))
  ck <- .cj_check(d)
  cl <- d$dat$joint_cells[[1L]]
  p <- exp(cl$log_pi)
  z <- (cl$q - p) / sqrt(p * (1 - p) / 200)
  for (cell in names(p)) {
    at <- ck$cells[ck$cells$cell == cell, ]
    expect_equal(unique(at$share_z), round(z[[cell]], 6), tolerance = 1e-12,
                 info = cell)
    expect_equal(unique(at$share_error), round(abs(z[[cell]]) / 3, 6),
                 tolerance = 1e-12, info = cell)
  }
  expect_identical(ck$verdict$cell_shares, "close")
  expect_gt(max(abs(cl$q - p) / (0.01 * sqrt(p * (1 - p)))), 1)
  # A probability of zero or one has no spread: equality.
  expect_identical(.share_z(0.2, 0.2, 100), 0)
  expect_identical(.share_z(0, 0, 100), 0)
  expect_identical(.share_z(0.1, 0, 100), Inf)
  expect_true(is.nan(.share_z(NaN, 0.2, 100)))
})

test_that("an error that is not a number is never left out", {
  expect_true(is.nan(.max_or_nan(c(0.5, NA, NaN))))
  expect_identical(.max_or_nan(c(0.5, NA)), 0.5)
  expect_identical(.max_or_nan(c(NA_real_, NA_real_)), NA_real_)
  expect_identical(.max_or_nan(c(0.5, Inf)), Inf)
  expect_identical(.error_verdict(c(0.2, NaN), "close"), "not finite")
  expect_identical(.error_verdict(c(0.2, NA), "close"), "close")
  expect_identical(.error_verdict(NA_real_, "close"), "unavailable")
  expect_identical(.error_verdict(Inf, "close"), "review")
  d <- .cj_data(matrix(c(1, 0.3, 0.3, 1), 2))
  moments <- d
  moments$dat$joint_cells[[1L]]$X[2L, 3L, "x1"] <- NaN
  expect_warning(
    ck <- do.call(check_integration, c(list(moments$dat, verbose = FALSE),
                                       moments$ds)),
    "`cell_moments`.*not a number"
  )
  expect_identical(ck$verdict$cell_moments, "not finite")
  expect_true(any(is.nan(ck$cells$grid_error)))
  probs <- d
  probs$dat$joint_cells[[1L]]$log_pi[[2L]] <- NaN
  expect_warning(
    ck <- do.call(check_integration, c(list(probs$dat, verbose = FALSE),
                                       probs$ds)),
    "`cell_probabilities`.*not a number"
  )
  expect_identical(ck$verdict$cell_probabilities, "not finite")
  expect_identical(ck$verdict$cell_shares, "not finite")
})

test_that("a declared group in a joint arm is judged on its level code", {
  keys <- c("agd_row", "study", "treatment")
  for (ordered in c(TRUE, FALSE)) {
    info <- if (ordered) "ordered" else "nominal"
    cor <- .cc_cor(ordered)
    two <- .cj_group_data(ordered, cor, FALSE)
    ck_two <- suppressWarnings(do.call(check_integration, c(
      list(two, verbose = FALSE), .cc_distr(ordered)
    )))
    net <- .cj_group_data(ordered, cor, TRUE)
    ck_net <- suppressWarnings(check_integration(net, verbose = FALSE))
    expect_identical(unique(ck_net$cells$covariate), c("x", "b", "g"),
                     info = info)
    # The arm's cells are those of the same arm in two-treatment data.
    got <- ck_net$cells[, setdiff(names(ck_net$cells), keys)]
    want <- ck_two$cells[, setdiff(names(ck_two$cells), keys)]
    rownames(got) <- rownames(want) <- NULL
    expect_equal(got, want, tolerance = 1e-12, info = info)
    expect_identical(ck_net$rows$cell_moments[ck_net$rows$points ==
                                                "joint cells"],
                     ck_two$verdict$cell_moments, info = info)
    # Independent of the tables (a nominal group always; an ordered group
    # at a latent correlation of zero), the group has its margin in every
    # cell: levels 0, 1, 2 at 0.4, 0.3, 0.3.
    if (!ordered) {
      g <- ck_net$cells[ck_net$cells$covariate == "g", ]
      expect_equal(g$mean_target, rep(0.9, 4L), tolerance = 1e-6, info = info)
      expect_equal(g$sd_target, rep(sqrt(0.69), 4L), tolerance = 1e-6,
                   info = info)
    }
  }
  zero <- .cc_cor(TRUE)
  zero["x", "g"] <- zero["g", "x"] <- 0
  ck <- suppressWarnings(check_integration(.cj_group_data(TRUE, zero, TRUE),
                                           verbose = FALSE))
  g <- ck$cells[ck$cells$covariate == "g", ]
  expect_equal(g$mean_target, rep(0.9, 4L), tolerance = 1e-6)
  expect_equal(g$sd_target, rep(sqrt(0.69), 4L), tolerance = 1e-6)
  expect_true(all(g$grid_error <= 1))
})

# A two-treatment joint arm, tables on `x` and `b`, a declared group `g`,
# its covariates in the order `covs`.
.cj_ordered_arm <- function(covs) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x < 0", "x >= 0", "b == 0", "b == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x_mean = c(0, NA, NA, NA, NA), x_sd = c(1, NA, NA, NA, NA),
    b_mean = c(0.4, NA, NA, NA, NA), g2_mean = c(0.3, NA, NA, NA, NA),
    g3_mean = c(0.3, NA, NA, NA, NA)
  )
  types <- c(x = "continuous", b = "binary", g2 = "binary", g3 = "binary")
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = paste0(covs, "_mean"),
                 cov_sds = ifelse(covs == "x", "x_sd", NA),
                 cov_types = unname(types[covs]), subgroup = "sub",
                 subgroup_method = "joint")
  d <- .cc_ipd_frame(200, 2027)
  d$trt <- "A"
  cor <- .cc_cor(TRUE)[c("x", "b", "g"), c("x", "b", "g")]
  suppressWarnings(do.call(add_integration, c(list(
    combine_data(set_ipd(d, "trt", "y", covs), agd), n_int = 64L,
    verbose = FALSE, cor = cor, cor_adjust = "none"
  ), .cc_distr(TRUE))))
}

test_that("the table covariates are found by name in every order", {
  orders <- list(c("x", "b", "g2", "g3"), c("x", "g2", "g3", "b"),
                 c("b", "x", "g2", "g3"), c("b", "g2", "g3", "x"),
                 c("g2", "g3", "x", "b"), c("g2", "g3", "b", "x"),
                 c("g2", "x", "g3", "b"), c("x", "g3", "b", "g2"))
  # The laws of the cells do not depend on the order; the points may, as
  # the construction gives the dimensions their Sobol columns in order, and
  # the cells' labels follow the order of the tables, so the cells are
  # matched by their probabilities, which differ. The table's six digits may
  # round either way.
  key <- function(cells) {
    cells <- cells[order(cells$probability, cells$covariate),
                   c("covariate", "rho", "mean_target", "sd_target",
                     "probability", "probability_error", "reported_share",
                     "share_z")]
    rownames(cells) <- NULL
    cells
  }
  ref <- NULL
  for (covs in orders) {
    info <- paste(covs, collapse = ",")
    ck <- suppressWarnings(do.call(check_integration, c(
      list(.cj_ordered_arm(covs), verbose = FALSE), .cc_distr(TRUE)
    )))
    expect_false(anyNA(ck$cells$mean_target), info = info)
    expect_identical(ck$verdict$cell_moments, "close", info = info)
    expect_identical(ck$verdict$cell_resolution, "stable", info = info)
    if (is.null(ref)) ref <- key(ck$cells) else
      expect_equal(key(ck$cells), ref, tolerance = 1e-5, info = info)
  }
})

test_that("a point that is not a finite number is not finite in every kind", {
  lat3 <- matrix(c(1, 0.3, 0.2, 0.3, 1, 0.1, 0.2, 0.1, 1), 3)
  kinds <- list(
    table_continuous = list(d = .cj_data(lat3, x3 = TRUE), v = "x1"),
    table_binary = list(d = .cj_data(lat3, x3 = TRUE), v = "x2"),
    further_continuous = list(d = .cj_data(lat3, x3 = TRUE), v = "x3"),
    further_constant = list(
      d = .cj_data(lat3, x3 = TRUE,
                   agd = .cj_agd(x3 = TRUE, x3_mean = 0.5, x3_sd = NA),
                   x3_distr = distr(stats::qnorm, mean = x3_mean, sd = 0)),
      v = "x3"
    ),
    group_level = list(
      d = list(dat = .cj_ordered_arm(c("x", "b", "g2", "g3")),
               ds = .cc_distr(TRUE)),
      v = "g2"
    )
  )
  for (nm in names(kinds)) {
    for (val in list(NaN, NA_real_, Inf, -Inf)) {
      info <- paste(nm, val)
      d <- kinds[[nm]]$d
      d$dat$joint_cells[[1L]]$X[1L, 2L, kinds[[nm]]$v] <- val
      expect_warning(
        ck <- do.call(check_integration, c(list(d$dat, verbose = FALSE),
                                           d$ds)),
        "`cell_moments`.*not a number", info = info
      )
      expect_identical(ck$verdict$cell_moments, "not finite", info = info)
    }
  }
})

test_that("a failure of a cell's law is an error, never a verdict", {
  d <- .cj_data(matrix(c(1, 0.3, 0.3, 1), 2))
  local_mocked_bindings(.cell_law = function(...) stop("law failed"))
  expect_error(suppressWarnings(do.call(check_integration, c(
    list(d$dat, verbose = FALSE), d$ds
  ))), "law failed")
  # A cell whose correlation is not a number has no law: not finite.
  d$dat$joint_cells[[1L]]$rho <- NaN
  expect_false(.cell_law_defined(d$dat$joint_cells[[1L]], 1L))
})

test_that("impossible profiles in a joint arm's cell points are refused", {
  # With level codes 0, 1 and 2, (g2, g3) = (2, 0) collapses to the code of
  # (0, 1); the cells' stored indicators are what the likelihood reads.
  for (network in c(FALSE, TRUE)) {
    info <- if (network) "several studies" else "two treatments"
    dat <- .cj_group_data(TRUE, .cc_cor(TRUE), network)
    X <- dat$joint_cells[[1L]]$X
    hit <- which(X[1L, , "g2"] == 0 & X[1L, , "g3"] == 1)[[1L]]
    dat$joint_cells[[1L]]$X[1L, hit, c("g2", "g3")] <- c(2, 0)
    check <- function() {
      suppressWarnings(if (network) {
        check_integration(dat, verbose = FALSE)
      } else {
        do.call(check_integration, c(list(dat, verbose = FALSE),
                                     .cc_distr(TRUE)))
      })
    }
    expect_error(check(), paste0(
      "cell points of joint arm .* hold impossible profiles of the ",
      "categorical group `g` \\(g2, g3\\): .* of the mass of cell 11"
    ), info = info)
  }
  # A cell of probability zero holds no patient: its points weigh nothing.
  cl <- list(X = array(0, c(4L, 8L, 1L)),
             log_pi = c(`11` = log(0.5), `10` = -Inf, `01` = log(0.5),
                        `00` = NaN))
  expect_identical(.cell_weights(cl)[, 1L], c(1, 0, 1, 1) / 8)
})

# A joint arm whose second table splits a count covariate `x2`, binomial of
# size 3, at `x2 >= 1`; `x1_mean` sets the location of `x1`, the first
# table splitting it at that location.
.cj_count_data <- function(cor, n_int, x1_mean = 0) {
  withr::local_seed(2026)
  n <- 300
  x1 <- stats::rnorm(n, x1_mean)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                            x2 = stats::rbinom(n, 3, 0.4)),
                 "trt", "y", c("x1", "x2"))
  rows <- data.frame(
    trt = "B", sub = c(NA, sprintf(c("x1 < %s", "x1 >= %s"), x1_mean),
                       "x2 < 1", "x2 >= 1"),
    n = c(200, 100, 100, 43, 157), r = c(60, 20, 40, 15, 45),
    x1_mean = c(x1_mean, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(1.2, NA, NA, NA, NA), x2_sd = c(sqrt(0.72), NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), subgroup = "sub",
                 subgroup_method = "joint")
  ds <- list(x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
             x2 = distr(stats::qbinom, size = 3, prob = 0.4))
  dat <- suppressWarnings(do.call(add_integration, c(
    list(combine_data(ipd, agd), n_int = n_int, verbose = FALSE, cor = cor,
         cor_adjust = "none"),
    ds
  )))
  list(dat = dat, ds = ds)
}

test_that("a cell point that is no level of its count covariate is not close", {
  d <- .cj_count_data(diag(2), 64L)
  before <- .cj_check(d)$cells
  expect_true(all(is.finite(before$grid_error)))
  # Beyond the last level, and between two levels: no probability of a level
  # below moves.
  for (move in list(c(3, 100), c(3, 2.5), c(1, 0.5))) {
    bad <- d
    x <- bad$dat$joint_cells[[1L]]$X
    x[3L, x[3L, , "x2"] == move[[1L]], "x2"] <- move[[2L]]
    bad$dat$joint_cells[[1L]]$X <- x
    ck <- suppressWarnings(.cj_check(bad))
    hit <- ck$cells$covariate == "x2" & ck$cells$cell == "01"
    expect_identical(ck$cells$grid_error[hit], Inf)
    expect_identical(ck$cells$resolution_error[hit], Inf)
    expect_equal(ck$cells$grid_error[!hit], before$grid_error[!hit])
    expect_false(identical(ck$verdict$cell_moments, "close"))
  }
})

test_that("a count table covariate has exact cumulative probabilities", {
  # Independent tables: in the cells of `x2 >= 1` the law of x2 is its
  # margin given x2 >= 1, whatever the grid, so a fine grid is close.
  d <- .cj_count_data(diag(2), 512L)
  ck <- .cj_check(d)
  pk <- stats::dbinom(1:3, 3, 0.4) / stats::pbinom(0, 3, 0.4,
                                                   lower.tail = FALSE)
  x2 <- ck$cells[ck$cells$covariate == "x2" & ck$cells$cell %in% c("11", "01"), ]
  expect_equal(x2$mean_target, rep(sum(1:3 * pk), 2L), tolerance = 1e-6)
  expect_equal(x2$sd_target, rep(sqrt(sum((1:3 - sum(1:3 * pk))^2 * pk)), 2L),
               tolerance = 1e-6)
  expect_true(all(x2$grid_error < 1))
  expect_identical(ck$verdict$cell_moments, "close")
  cl <- d$dat$joint_cells[[1L]]
  row <- as.list(d$dat$agd$data[cl$row, , drop = FALSE])
  law <- .cell_law(cl, 3L, d$dat$integration_specs$studies[[1L]], row,
                   c("x1", "x2"))
  expect_equal(law$x2$cdf, cumsum(c(0, pk[1:2])), tolerance = 1e-10)
  # Correlated tables: each cumulative probability against a direct
  # integral over the first score of a smooth integrand.
  d <- .cj_count_data(matrix(c(1, 0.5, 0.5, 1), 2L), 64L)
  cl <- d$dat$joint_cells[[1L]]
  row <- as.list(d$dat$agd$data[cl$row, , drop = FALSE])
  rho <- cl$rho
  s <- sqrt(1 - rho^2)
  t_k <- stats::qnorm(stats::pbinom(0:2, 3, 0.4))
  for (cell in 1:4) {
    lv <- list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L))[[cell]]
    i1 <- cl$z[[1L]][[lv[[1L]]]]
    i2 <- cl$z[[2L]][[lv[[2L]]]]
    law <- .cell_law(cl, cell, d$dat$integration_specs$studies[[1L]], row,
                     c("x1", "x2"))
    if (identical(law$x2$type, "constant")) next
    f <- function(z) {
      stats::dnorm(z) * (stats::pnorm((i2[[2L]] - rho * z) / s) -
                           stats::pnorm((i2[[1L]] - rho * z) / s))
    }
    p_cell <- stats::integrate(f, i1[[1L]], i1[[2L]], rel.tol = 1e-12)$value
    # Within the cell, x2 <= k is z2 <= t_k: the second score's band.
    g <- function(z, t) {
      hi <- pmin(i2[[2L]], t)
      stats::dnorm(z) * pmax(stats::pnorm((hi - rho * z) / s) -
                               stats::pnorm((i2[[1L]] - rho * z) / s), 0)
    }
    want <- vapply(t_k, function(t) {
      if (t <= i2[[1L]]) return(0)
      stats::integrate(g, i1[[1L]], i1[[2L]], t = t, rel.tol = 1e-12)$value /
        p_cell
    }, 0)
    expect_equal(law$x2$cdf, want, tolerance = 1e-8, info = cell)
  }
})

test_that("a covariate with a steep quantile function has its moments", {
  # x3 = plogis(20 z): fixed nodes placed the target SD some 4 percent off,
  # so an accurate grid was named. Independent tables: its margin's moments.
  steep <- distr(qlogitnorm, mu = 0, sigma = 20)
  d <- .cj_data(diag(3), x3 = TRUE, x3_distr = steep)
  ck <- .cj_check(d)
  x3 <- ck$cells[ck$cells$covariate == "x3", ]
  square <- function(z) stats::plogis(20 * z)^2 * stats::dnorm(z)
  second <- stats::integrate(square, -0.8, 0.8, rel.tol = 1e-10)$value +
    stats::pnorm(0.8, lower.tail = FALSE)
  expect_equal(x3$mean_target, rep(0.5, 4L), tolerance = 1e-5)
  expect_equal(x3$sd_target, rep(sqrt(second - 0.25), 4L), tolerance = 1e-5)
  expect_identical(ck$verdict$cell_moments, "close")
  # Correlated scores and a step at z = 0.3: the mean is the probability of
  # the step's upper side in the cell, from the bivariate normal
  # probabilities of the cell given the score.
  cor <- matrix(c(1, 0.5, 0.6, 0.5, 1, -0.3, 0.6, -0.3, 1), 3L)
  step <- distr(function(p, at) as.numeric(stats::qnorm(p) > at) + 0 * p,
                at = 0.3)
  expect_moments <- function(cell) {
    z <- list(c(-Inf, 0), c(0, Inf))
    i1 <- z[[2L - (cell > 2L)]]
    i2 <- z[[2L - (cell %% 2L == 0L)]]
    given <- function(t) {
      vapply(t, function(t) {
        s <- sqrt(1 - cor[3, 1:2]^2)
        m <- cor[3, 1:2] * t
        r <- (cor[1, 2] - cor[3, 1] * cor[3, 2]) / prod(s)
        side <- .joint_side((i1 - m[[1L]]) / s[[1L]])
        exp(.levels_log_rect(side[["at"]], (i2 - m[[2L]]) / s[[2L]],
                             side[["sign"]] * r)[["a"]])
      }, 0) * stats::dnorm(t)
    }
    area <- function(lo, hi) {
      stats::integrate(given, lo, hi, rel.tol = 1e-8)$value
    }
    p <- area(0.3, 8) / (area(-8, 0.3) + area(0.3, 8))
    got <- .score_moments(
      function(t) eval_distr(step, stats::pnorm(t), list()),
      .cell_other_density(i1, i2, cor[1, 2], cor[3, 1:2]), c(-8, 8)
    )
    expect_equal(got$mean, p, tolerance = 1e-5, info = cell)
    expect_equal(got$sd, sqrt(p * (1 - p)), tolerance = 1e-5, info = cell)
  }
  for (cell in 1:4) expect_moments(cell)
})

test_that("a score that follows a table's score has its law in the cells", {
  # x3 at a latent correlation of 0.999999 with x1, split at zero, and none
  # with x2: given x1 > 0 its score is a half normal but for 1e-6, a sharp
  # edge that fixed nodes placed a hundredth of a level off.
  r <- 0.999999
  s <- sqrt(1 - r^2)
  for (first in list(TRUE, FALSE)) {
    i <- if (first) list(c(0, Inf), c(-Inf, 0.4)) else list(c(-Inf, 0.4), c(0, Inf))
    cor3 <- if (first) c(r, 0) else c(0, r)
    f <- .cell_other_density(i[[1L]], i[[2L]], 0, cor3)
    edges <- .score_breaks(c(0, Inf), r, s)
    at <- c(-0.5, 0.3, 1.1)
    expect_equal(.score_cdf(f, c(-9, 8), edges, at),
                 pmax(2 * stats::pnorm(at) - 1, 0), tolerance = 1e-9)
    got <- .score_moments(identity, f, c(-9, 8), edges)
    expect_equal(got$mean, r * sqrt(2 / pi), tolerance = 1e-9)
    expect_equal(got$sd, sqrt(1 - r^2 * 2 / pi), tolerance = 1e-9)
  }
})

test_that("variances in a cell keep a covariate's spread at a far location", {
  # A further covariate of mean 1e9 and SD 1, independent of the tables.
  d <- .cj_data(diag(3), x3 = TRUE,
                agd = .cj_agd(x3 = TRUE, x3_mean = 1e9, x3_sd = 1))
  ck <- .cj_check(d)
  x3 <- ck$cells[ck$cells$covariate == "x3", ]
  expect_equal(x3$sd_target, rep(1, 4L), tolerance = 1e-8)
  # A table covariate of mean 1e9 and SD 1 split at its mean: a half normal
  # in each cell.
  d <- .cj_count_data(diag(2), 64L, x1_mean = 1e9)
  ck <- .cj_check(d)
  x1 <- ck$cells[ck$cells$covariate == "x1", ]
  expect_equal(x1$sd_target, rep(sqrt(1 - 2 / pi), 4L), tolerance = 1e-6)
  expect_identical(ck$verdict$cell_moments, "close")
})

test_that("a spread at a far location is not taken for a constant in a cell", {
  # SD 1 at a mean of 1e14: a real spread of some 45 units of rounding,
  # below 1e-12 times the mean. Its target keeps the spread, and points with
  # the spread removed are named.
  d <- .cj_data(diag(3), x3 = TRUE,
                agd = .cj_agd(x3 = TRUE, x3_mean = 1e14, x3_sd = 1))
  ck <- .cj_check(d)
  x3 <- ck$cells[ck$cells$covariate == "x3", ]
  expect_equal(x3$sd_target, rep(1, 4L), tolerance = 0.01)
  expect_true(all(x3$grid_error < 1))
  flat <- d
  for (nm in names(flat$dat$joint_cells)) {
    flat$dat$joint_cells[[nm]]$X[, , "x3"] <- 1e14
  }
  ck <- .cj_check(flat)
  expect_true(all(ck$cells$grid_error[ck$cells$covariate == "x3"] > 1))
  expect_identical(ck$verdict$cell_moments, "review")
  # A table covariate at that location: a half normal in each cell.
  d <- .cj_count_data(diag(2), 64L, x1_mean = 1e14)
  ck <- .cj_check(d)
  x1 <- ck$cells[ck$cells$covariate == "x1", ]
  expect_equal(x1$sd_target, rep(sqrt(1 - 2 / pi), 4L), tolerance = 0.01)
  expect_identical(ck$verdict$cell_moments, "close")
})

# An arm split by `x` (two rows) and by three bands of `z` or the levels of
# the group `g`.
.cj_levels_data <- function(second, n2, r2, ordered = TRUE, n_int = 64L) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x < 0", "x >= 0", second),
    n = c(200, 100, 100, n2), r = c(60, 20, 40, r2), x_mean = 0, x_sd = 1,
    z_mean = 0, z_sd = 1, g2_mean = 0.3, g3_mean = 0.2
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "z_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", "z_sd", NA, NA),
                 cov_types = c("continuous", "continuous", "binary", "binary"),
                 subgroup = "sub", subgroup_method = "joint",
                 subgroup_categorical = "g")
  ipd <- withr::with_seed(2026, {
    g <- sample(0:2, 300, TRUE, c(0.5, 0.3, 0.2))
    data.frame(trt = "A", y = stats::rbinom(300, 1, 0.4),
               x = stats::rnorm(300), z = stats::rnorm(300),
               g2 = as.integer(g == 1), g3 = as.integer(g == 2))
  })
  keep <- if (ordered) c("x", "z", "g") else c("x", "z")
  cor <- matrix(0.4, length(keep), length(keep), dimnames = list(keep, keep))
  diag(cor) <- 1
  if (!ordered) {
    cor <- rbind(cbind(cor, g = 0), g = c(0, 0, 1))
  }
  ds <- list(x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
             z = distr(stats::qnorm, mean = z_mean, sd = z_sd),
             g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered))
  dat <- suppressWarnings(do.call(add_integration, c(list(
    combine_data(set_ipd(ipd, "trt", "y", c("x", "z", "g2", "g3")), agd),
    n_int = n_int, verbose = FALSE, cor = cor, cor_adjust = "none"
  ), ds)))
  list(dat = dat, ds = ds)
}

test_that("the cells of a table of several rows are judged by their laws", {
  levels <- c('g == "reference"', 'g == "g2"', 'g == "g3"')
  cases <- list(
    bands = .cj_levels_data(c("z < -1", "z >= -1 & z < 1", "z >= 1"),
                            c(40, 130, 30), c(10, 36, 14), n_int = 256L),
    ordered = .cj_levels_data(levels, c(100, 60, 40), c(30, 16, 14)),
    nominal = .cj_levels_data(levels, c(100, 60, 40), c(30, 16, 14), FALSE),
    sets = .cj_levels_data(c('g %in% c("reference", "g3")', 'g == "g2"'),
                           c(140, 60), c(44, 16), FALSE)
  )
  s <- sqrt(1 - 0.16)
  for (nm in names(cases)) {
    d <- cases[[nm]]
    ck <- .cj_check(d)
    cells <- ck$cells
    cl <- d$dat$joint_cells[[1L]]
    expect_identical(unique(cells$cell), names(cl$log_pi), info = nm)
    expect_identical(ck$verdict$cell_moments, "close", info = nm)
    expect_identical(ck$verdict$cell_resolution, "stable", info = nm)
    expect_identical(ck$verdict$cell_probabilities, "close", info = nm)
    # The mean of `x` in each cell, by direct quadrature.
    at <- .joint_cell_index(length(cl$log_pi) / 2L)
    for (c in seq_along(at$row)) {
      band <- if (is.null(cl$codes[[2L]])) cl$z[[2L]][[at$col[[c]]]] else
        c(-Inf, Inf)
      g <- function(x) {
        stats::dnorm(x) * (stats::pnorm((band[[2L]] - 0.4 * x) / s) -
                             stats::pnorm((band[[1L]] - 0.4 * x) / s))
      }
      i <- if (at$row[[c]] == 1L) c(0, 40) else c(-40, 0)
      p <- stats::integrate(g, i[[1L]], i[[2L]], rel.tol = 1e-11)$value
      m <- stats::integrate(function(x) x * g(x), i[[1L]], i[[2L]],
                            rel.tol = 1e-11)$value / p
      x <- cells[cells$cell == at$name[[c]] & cells$covariate == "x", ]
      expect_equal(x$mean_target, m, tolerance = 2e-6, info = nm)
    }
  }
  # A level of the group is a constant of its cells; a set of two levels has
  # their masses renormalized: codes 0 and 2 at 0.5 and 0.2 of 0.7.
  g <- .cj_check(cases$nominal)$cells
  g <- g[g$covariate == "g", ]
  expect_true(all(g$sd_target == 0))
  g <- .cj_check(cases$sets)$cells
  g <- g[g$covariate == "g" & g$sd_target > 0, ]
  expect_equal(g$mean_target, rep(0.4 / 0.7, 2L), tolerance = 1e-6)
  # Probabilities that miss a declared margin are named.
  d <- cases$nominal
  d$dat$joint_cells[[1L]]$log_pi[[2L]] <-
    d$dat$joint_cells[[1L]]$log_pi[[2L]] + 1e-4
  expect_identical(.cj_check(d)$verdict$cell_probabilities, "review")
})

test_that("a discrete table covariate has its law in every kind of cell", {
  # The rows of the covariate's own table and of the other: half lines, a
  # band, and the whole line of a table on a nominal group.
  row <- list(m = 2.5)
  d <- distr(qpois, lambda = m)
  cells <- list(
    list(own = c(-0.5, 0.9), other = c(0.3, Inf), rho = 0.85),
    list(own = c(-Inf, 0.2), other = c(-0.7, 0.4), rho = -0.6),
    list(own = c(0.2, Inf), other = c(-0.7, 0.4), rho = 0.85),
    list(own = c(0.2, Inf), other = c(-Inf, Inf), rho = 0)
  )
  for (cl in cells) {
    law <- .cell_table_levels(d, row, cl$own, cl$other, cl$rho)
    s <- sqrt(1 - cl$rho^2)
    f <- function(z) {
      stats::dnorm(z) * (stats::pnorm((cl$other[[2L]] - cl$rho * z) / s) -
                           stats::pnorm((cl$other[[1L]] - cl$rho * z) / s))
    }
    p <- function(to) {
      if (to <= cl$own[[1L]]) return(0)
      stats::integrate(f, max(cl$own[[1L]], -12), min(to, 12),
                       rel.tol = 1e-12, subdivisions = 500L)$value
    }
    to <- pmin(stats::qnorm(stats::ppois(law$levels, 2.5)), cl$own[[2L]])
    expect_equal(law$cdf, vapply(to, p, 0) / p(cl$own[[2L]]),
                 tolerance = 1e-8)
  }
})
