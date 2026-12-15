# The readers of a joint arm (set_agd(subgroup_method = "joint")): its center
# and the design the Stan program will read, compare_populations() through
# the reported cohort's mixture of cells, identification through three
# expected-margin profiles, regeneration and correlation scenarios, and the
# standard error of the latent correlation. No sampler runs.

.jr_agd <- function(method = "joint", n2 = c(120, 80), ...) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, n2), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), subgroup = "sub",
          subgroup_method = method, ...)
}

.jr_ipd <- function(n = 300) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(n)
  set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                     x2 = stats::rbinom(n, 1, stats::plogis(1.2 * x1))),
          "trt", "y", c("x1", "x2"))
}

.jr_data <- function(agd = .jr_agd(), n_int = 64L, ...) {
  suppressWarnings(add_integration(
    combine_data(.jr_ipd(), agd), n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean), ...
  ))
}

.jr_stan <- function(dat, qr = FALSE,
                     layout = .build_layout(dat, model = "relaxed")) {
  .mlumr_build_stan_data(dat, "binomial", check_link("binomial", NULL),
                         prior_intercept = default_prior_intercept(),
                         prior_beta = default_prior_beta(),
                         prior_sigma = default_prior_sigma(), qr = qr,
                         model = "relaxed", layout = layout)
}

test_that("the center and the priors do not move with n_int", {
  lo <- .jr_stan(.jr_data(n_int = 64L))$stan_data
  hi <- .jr_stan(.jr_data(n_int = 512L))$stan_data
  expect_identical(lo$cov_center, hi$cov_center)
  prior <- grep("^prior_", names(lo), value = TRUE)
  expect_identical(lo[prior], hi[prior])
  # The center reads the record's declared arm means at its patients.
  ipd <- .jr_ipd()$data
  expect_equal(unname(lo$cov_center),
               unname(colSums(ipd[, c("x1", "x2")]) + 200 * c(0, 0.4)) / 500,
               tolerance = 1e-14)
})

test_that("the cells are centered and rotated like every other point set", {
  dat <- .jr_data()
  layout <- .build_layout(dat, model = "relaxed")
  for (qr in c(FALSE, TRUE)) {
    sd <- .jr_stan(dat, qr, layout)$stan_data
    parts <- .joint_stan_parts(dat, sd, layout)
    cells <- dat$joint_cells[["1"]]
    expect_identical(parts$G, 1L)
    expect_identical(parts$ordinary, integer(0))
    expect_identical(parts$mu_joint, layout$mu_agd[[1L]])
    expect_identical(unname(parts$H[1, ]), c(200, 100, 80))
    expect_identical(unname(parts$R[1, ]), c(60, 40, 30))
    expect_identical(unname(parts$log_pi[1, ]), unname(cells$log_pi))
    expect_identical(dim(parts$Xq_cell), c(1L, 4L, 64L, as.integer(sd$nB)))
    for (c in 1:4) {
      centered <- sweep(cells$X[c, , ], 2L, sd$cov_center)
      expect_identical(unname(parts$X_cell[1, c, , ]), unname(centered))
      # The design of the comparator's intercept and slopes (the relaxed
      # layout: intercepts 1 and 2, then two slopes per treatment), times
      # R_inv.
      design <- cbind(0, 1, 0, 0, centered)
      expect_equal(parts$Xq_cell[1, c, , ], unname(design %*% sd$R_inv),
                   tolerance = 1e-14)
    }
    # The ordinary rows' design is rotated the same way.
    ordinary <- matrix(sd$Xq_int[1, , ], 64L) %*% solve(sd$R_inv)
    expect_equal(ordinary[, 2], rep(1, 64), tolerance = 1e-12)
  }
})

test_that("compare_populations() reads the reported cohort of a joint arm", {
  # The cohort reports 90 of 200 patients in `x2 == 1`; the declared
  # distribution gives 0.4.
  dat <- .jr_data(.jr_agd(n2 = c(110, 90)))
  cells <- dat$joint_cells[["1"]]
  rows <- .population_rows(dat, c("x1", "x2"))
  agd <- rows[[2L]]
  mix <- .joint_mixture(cells, "reported")
  # Masses and moments come from the one mixture (first-stage finding G).
  expect_identical(agd$x, mix$X)
  expect_equal(agd$q, unname(mix$w), tolerance = 1e-15)
  expect_equal(agd$mean, colSums(mix$w * mix$X), tolerance = 1e-14)
  expect_equal(sum(agd$q * agd$x[, "x2"]), agd$mean[["x2"]],
               tolerance = 1e-14)
  # The reported cohort holds its reported share of `x2 == 1`, not the
  # declared one.
  expect_equal(agd$mean[["x2"]], 90 / 200, tolerance = 1e-14)
  expect_equal(sum(cells$pi[c("11", "01")]), 0.4, tolerance = 1e-12)
  # The propensity reader takes the same points and masses.
  bare <- .population_rows(dat, c("x1", "x2"), moments = FALSE)[[2L]]
  expect_identical(bare$x, agd$x)
  expect_identical(bare$q, agd$q)
  out <- compare_populations(dat)
  expect_s3_class(out, "data.frame")
  expect_identical(nrow(out), 1L)
})

test_that("identification reads three margins, never four cells", {
  dat <- .jr_data()
  out <- check_identification(dat, verbose = FALSE)
  expect_identical(out$n_rows, 3L)
  expect_identical(out$n_distinct, 3L)
  cells <- dat$joint_cells[["1"]]
  prof <- .agd_mean_profiles(dat)
  sub <- function(t) {
    m <- .joint_mixture(cells, "reported", table = t)
    colSums(m$w * m$X)
  }
  expect_equal(unname(prof[2, ]), unname(sub(1L)), tolerance = 1e-14)
  expect_equal(unname(prof[3, ]), unname(sub(2L)), tolerance = 1e-14)
  # The designated level of `x2` is all ones; of `x1`, all nonnegative.
  expect_equal(prof[3, "x2"], c(x2 = 1), tolerance = 1e-14)
  expect_gt(prof[2, "x1"], 0)
  j <- out$joint
  expect_identical(j$cell_rank, 3L)
  expect_identical(j$jacobian_rank, 3L)
  expect_true(is.na(j$aliased))
  # The Jacobian against a central difference of the expected margins.
  N <- 200
  eta0 <- stats::qlogis(60 / 200)
  margins <- function(theta) {
    u <- vapply(1:4, function(c) {
      mean(stats::plogis(theta[[1]] + cells$X[c, , ] %*% theta[-1]))
    }, numeric(1))
    q <- cells$q
    N * c(sum(q * u), q[[1]] * u[[1]] + q[[2]] * u[[2]],
          q[[1]] * u[[1]] + q[[3]] * u[[3]])
  }
  h <- 1e-6
  J <- vapply(1:3, function(p) {
    e <- replace(numeric(3), p, h)
    (margins(c(eta0, 0, 0) + e) - margins(c(eta0, 0, 0) - e)) / (2 * h)
  }, numeric(3))
  sv <- svd(J)$d
  expect_equal(c(j$jacobian_min_sv, j$jacobian_max_sv), c(min(sv), max(sv)),
               tolerance = 1e-6)
  expect_output(check_identification(dat), paste0(
    "AgD_Study (B): cell design rank 3 of 3; local Jacobian of the three"
  ), fixed = TRUE)
})

test_that("a covariate one value over every cell is a structural alias", {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), x3_mean = c(1, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean", "x3_mean"),
                 cov_sds = c("x1_sd", NA, NA),
                 cov_types = c("continuous", "binary", "binary"),
                 subgroup = "sub", subgroup_method = "joint")
  withr::local_seed(2026)
  x1 <- stats::rnorm(300)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(300, 1, 0.4),
                            x1 = x1,
                            x2 = stats::rbinom(300, 1, stats::plogis(x1)),
                            x3 = stats::rbinom(300, 1, 0.6)),
                 "trt", "y", c("x1", "x2", "x3"))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean), x3 = distr(qbern, prob = x3_mean)
  ))
  j <- check_identification(dat, verbose = FALSE)$joint
  expect_identical(j$aliased, "x3")
  expect_identical(j$cell_rank, 3L)
  expect_identical(j$n_par, 4L)
})

# Data of the second shape: a joint arm of C in S3 beside B in S4.
.jr_network <- function() {
  c_rows <- data.frame(
    trt = "C", study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  tables <- set_agd(c_rows, "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("x1_mean", "x2_mean"),
                    cov_sds = c("x1_sd", NA), study = "study",
                    subgroup = "sub", subgroup_method = "joint")
  dat <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)),
               tables)
  )
  d <- .net_distr()
  suppressWarnings(.net_integrate(dat, x1 = d$x1, x2 = d$x2))
}

test_that("data of the second shape read a joint arm as three margins", {
  dat <- .jr_network()
  out <- check_identification(dat, model = "relaxed", verbose = FALSE)
  geom <- out$geometry[out$geometry$label %in% "C", , drop = FALSE]
  expect_identical(geom$n_rows, 3L)
  expect_identical(geom$n_distinct, 3L)
  expect_identical(out$joint$arm, "S3 (C)")
  expect_true(all(out$parameters$identified[
    out$parameters$label %in% "C"
  ]))
  expect_s3_class(compare_populations(dat), "data.frame")
  # Every reader of this shape that fits still refuses the arm.
  expect_error(naive(dat), "naive() does not read it", fixed = TRUE)
  expect_error(stc(dat), "stc() does not read it", fixed = TRUE)
})

test_that("regeneration and correlation scenarios rebuild the cells", {
  dat <- .jr_data()
  again <- .regenerate_integration(dat)$data
  expect_identical(again$joint_cells, dat$joint_cells)
  expect_identical(again$integration_specs, dat$integration_specs)
  scen <- .integration_scenarios(dat$integration_specs, NULL, c(0, 0.5, 1))
  base <- dat$joint_cells[["1"]]
  for (nm in names(scen)) {
    out <- .regenerate_integration(dat, scen[[nm]]$cor, nm)$data
    cells <- out$joint_cells[["1"]]
    st <- out$integration_specs$studies[[1L]]
    # The cells follow the scenario's latent correlation and its
    # probabilities, denominator shares and points.
    expect_identical(cells$rho, st$copula_cor[1, 2])
    fresh <- .joint_cells(out$agd$data, 1L, st, out$covariates, 64L)
    for (f in c("log_pi", "q", "jbar", "X")) {
      expect_identical(cells[[f]], fresh[[f]])
    }
  }
  scaled <- function(s) {
    .regenerate_integration(dat, scen[[s]]$cor, s)$data$joint_cells[["1"]]
  }
  expect_identical(scaled("cor_scale 0")$rho, 0)
  expect_equal(unname(scaled("cor_scale 0")$pi),
               c(0.5 * 0.4, 0.5 * 0.6, 0.5 * 0.4, 0.5 * 0.6),
               tolerance = 1e-12)
  half <- scaled("cor_scale 0.5")
  expect_gt(half$rho, 0)
  expect_lt(half$rho, base$rho)
  expect_false(identical(half$X, base$X))
  expect_identical(scaled("cor_scale 1")$rho, base$rho)
  # A replaced latent matrix, supplied as such.
  other <- .regenerate_integration(dat, matrix(c(1, -0.3, -0.3, 1), 2),
                                   "`cor`")$data$joint_cells[["1"]]
  expect_identical(other$cor_source, "supplied")
  expect_lt(other$rho, 0)
})

test_that("the standard error of the latent correlation is stored and shown", {
  dat <- .jr_data()
  cells <- dat$joint_cells[["1"]]
  st <- dat$integration_specs$studies[[1L]]
  expect_identical(st$latent_se[["x1\rx2"]], cells$rho_se)
  expect_gt(cells$rho_se, 0)
  expect_output(print(dat), sprintf(
    "latent correlation of `x1` and `x2` %s, estimated (standard error %s, not propagated into the fit)",
    format(signif(cells$rho, 4L)), format(signif(cells$rho_se, 2L))
  ), fixed = TRUE)
  # Supplied, it has none.
  given <- .jr_data(cor = matrix(c(1, 0.3, 0.3, 1), 2), cor_adjust = "none")
  expect_null(given$joint_cells[["1"]]$rho_se)
  expect_null(given$integration_specs$studies[[1L]]$latent_se)
})

test_that("the delta method of a binary pair is the influence function", {
  # The analytic influence function of the tetrachoric correlation at the
  # sample margins (the gate study's), against the delta method through the
  # exact map.
  withr::local_seed(2026)
  n <- 400
  z <- matrix(stats::rnorm(2 * n), n) %*% chol(matrix(c(1, 0.4, 0.4, 1), 2))
  x <- as.numeric(z[, 1] > stats::qnorm(0.7))
  y <- as.numeric(z[, 2] > 0)
  se <- .latent_se_one(x, y, c(TRUE, TRUE), c(FALSE, FALSE), "spearman")
  f <- c(sum(x & y), sum(x & !y), sum(!x & y), sum(!x & !y)) / n
  p <- f[1] + f[2]
  q <- f[1] + f[3]
  rho <- .latent_estimate_one(x, y, c(TRUE, TRUE), c(FALSE, FALSE),
                              "spearman")
  h <- stats::qnorm(1 - p)
  k <- stats::qnorm(1 - q)
  s <- sqrt((1 - rho) * (1 + rho))
  dens <- .bvn_density(h, k, rho)
  # P(X = 1, Y = 1) = P(Z1 > h, Z2 > k); its derivatives in h and k.
  jp <- stats::dnorm(h) * stats::pnorm((rho * h - k) / s)
  jq <- stats::dnorm(k) * stats::pnorm((rho * k - h) / s)
  X <- c(1, 1, 0, 0)
  Y <- c(1, 0, 1, 0)
  J <- stats::pnorm(-h) * stats::pnorm(-k) + .bvn_cov_kernel(h, k, rho)[["value"]]
  dh <- 1 / stats::dnorm(h)
  dk <- 1 / stats::dnorm(k)
  IF <- (X * Y - J - jp * dh * (X - p) - jq * dk * (Y - q)) / dens
  analytic <- sqrt((sum(f * IF^2) - sum(f * IF)^2) / n)
  expect_equal(se, analytic, tolerance = 1e-4)
})

test_that("the standard error follows the sampling SD of the estimate", {
  withr::local_seed(2026)
  draw <- function(n, kind) {
    z <- matrix(stats::rnorm(2 * n), n) %*%
      chol(matrix(c(1, 0.4, 0.4, 1), 2))
    x <- if (kind == "continuous") z[, 1] else as.numeric(z[, 1] > 0.5)
    list(x = x, y = as.numeric(z[, 2] > 0))
  }
  for (kind in c("binary", "continuous")) {
    d <- c(kind == "binary", TRUE)
    est <- replicate(150, {
      s <- draw(1000, kind)
      .latent_estimate_one(s$x, s$y, d, c(FALSE, FALSE), "spearman")
    })
    se <- mean(replicate(8, {
      s <- draw(1000, kind)
      .latent_se_one(s$x, s$y, d, c(FALSE, FALSE), "spearman")
    }))
    expect_lt(abs(se / stats::sd(est) - 1), 0.2)
  }
})
