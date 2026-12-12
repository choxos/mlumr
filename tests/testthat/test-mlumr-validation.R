test_that("mlumr sampler controls are validated before backend dispatch", {
  expect_silent(.validate_mlumr_sampling_args(
    chains = 2,
    iter = 100,
    warmup = 50,
    seed = 2026,
    adapt_delta = 0.95,
    max_treedepth = 15,
    refresh = 0
  ))

  expect_error(
    .validate_mlumr_sampling_args(0, 100, 50, NULL, 0.95, 15, 0),
    "`chains` must be a single integer >= 1"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 0, 0, NULL, 0.95, 15, 0),
    "`iter` must be a single integer >= 1"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, -1, NULL, 0.95, 15, 0),
    "`warmup` must be a single integer >= 0"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, 100, NULL, 0.95, 15, 0),
    "`warmup` must be smaller than `iter`"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, 50, -1, 0.95, 15, 0),
    "`seed` must be a single integer >= 0"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, 50, NULL, 1, 15, 0),
    "`adapt_delta` must be a single finite number between 0 and 1"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, 50, NULL, 0.95, 0, 0),
    "`max_treedepth` must be a single integer >= 1"
  )
  expect_error(
    .validate_mlumr_sampling_args(2, 100, 50, NULL, 0.95, 15, -1),
    "`refresh` must be a single integer >= 0"
  )
})


test_that("mlumr engine is scalar and supported", {
  old_engine <- getOption("mlumr.stan_engine")
  on.exit(options(mlumr.stan_engine = old_engine), add = TRUE)
  options(mlumr.stan_engine = "rstan")

  expect_equal(.resolve_mlumr_engine(NULL), "rstan")
  expect_equal(.resolve_mlumr_engine("cmdstanr"), "cmdstanr")
  expect_error(.resolve_mlumr_engine(c("rstan", "cmdstanr")),
               "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(.resolve_mlumr_engine(NA_character_),
               "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(.resolve_mlumr_engine("bad"),
               "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(.resolve_mlumr_engine("c"),
               "`engine` must be 'rstan' or 'cmdstanr'")
})


test_that("check_diagnostics ignores unavailable Rhat and ESS cleanly", {
  # A parameter that is constant across every draw legitimately has no Rhat and
  # no ESS, so their absence is reported as a message and must not raise a
  # warning. The transition counts are KNOWN here: an unknown one is a
  # different situation, tested below.
  fit <- list(
    diagnostics = list(n_divergent = 0, n_max_treedepth = 0),
    summary = data.frame(variable = "x", Rhat = NA_real_, n_eff = NA_real_),
    sampling_args = list(adapt_delta = 0.95, max_treedepth = 15)
  )
  class(fit) <- c("mlumr_fit", "list")

  expect_warning(check_diagnostics(fit), NA)
  expect_message(check_diagnostics(fit), "Rhat is unavailable for 1 of 1")
})


test_that("check_diagnostics does not report an unknown count as no problem", {
  # 0 divergences is the reassuring answer, and an absent count was read as
  # exactly that: a fit whose sampler behavior nobody knows passed the check in
  # silence, indistinguishable from a clean one.
  fit <- list(
    diagnostics = list(n_divergent = NA_real_, n_max_treedepth = NA_real_),
    summary = data.frame(variable = "x", Rhat = 1.0, n_eff = 1000),
    sampling_args = list(adapt_delta = 0.95, max_treedepth = 15)
  )
  class(fit) <- c("mlumr_fit", "list")

  expect_warning(check_diagnostics(fit),
                 "number of divergent transitions is not available")
  expect_warning(check_diagnostics(fit),
                 "hit maximum treedepth is not available")

  # and a count that IS zero still passes without comment
  fit$diagnostics <- list(n_divergent = 0, n_max_treedepth = 0)
  expect_warning(check_diagnostics(fit), NA)
})


test_that("an infinite Rhat is reported rather than filtered away", {
  # The whole point of a worst-case statistic. A column holding 1.001 and Inf
  # reported a maximum of 1.001 and raised nothing at all.
  fit <- list(
    diagnostics = list(n_divergent = 0, n_max_treedepth = 0),
    summary = data.frame(variable = c("a", "b"), Rhat = c(1.001, Inf),
                         n_eff = c(1000, 1000)),
    sampling_args = list(adapt_delta = 0.95, max_treedepth = 15)
  )
  class(fit) <- c("mlumr_fit", "list")

  expect_warning(check_diagnostics(fit), "max = Inf")
})


test_that("check_diagnostics still warns on finite diagnostic problems", {
  fit <- list(
    diagnostics = list(n_divergent = 2, n_max_treedepth = 3),
    summary = data.frame(variable = "x", Rhat = 1.06, n_eff = 100),
    sampling_args = list(adapt_delta = 0.8, max_treedepth = 10)
  )
  class(fit) <- c("mlumr_fit", "list")

  expect_warning(check_diagnostics(fit), "divergent transitions")
  fit$diagnostics$n_divergent <- 0
  expect_warning(check_diagnostics(fit), "max treedepth")
  fit$diagnostics$n_max_treedepth <- 0
  expect_warning(check_diagnostics(fit), "Rhat values > 1.05")
  fit$summary$Rhat <- 1
  expect_warning(check_diagnostics(fit), "ESS values < 400")
})


test_that("mlumr validates center and qr flags", {
  expect_error(mlumr(NULL, center = "yes"), "`center` must be TRUE, FALSE or")
  expect_error(mlumr(NULL, center = NA), "`center` must be TRUE, FALSE or")
  expect_error(mlumr(NULL, center = c(TRUE, FALSE)), "`center` must be TRUE, FALSE or")
  expect_error(mlumr(NULL, qr = 1), "`qr` must be TRUE or FALSE")
  expect_error(mlumr(NULL, qr = NA), "`qr` must be TRUE or FALSE")
})


test_that(".mlumr_qr_design builds the combined design with the right shape", {
  # SPFA: nB = 2 + n_cov; QR off -> R_inv is identity, Xq is the raw design.
  sd0 <- list(n_cov = 2L,
              X_ipd = matrix(rnorm(20), 10, 2),
              X_int = array(rnorm(2 * 5 * 2), dim = c(2, 5, 2)))
  spfa <- .classic_qr_layout(sd0, "spfa")
  out <- mlumr:::.mlumr_qr_design(sd0, spfa, qr = FALSE)
  expect_equal(out$nB, 4L)
  expect_equal(dim(out$Xq_ipd), c(10L, 4L))
  expect_equal(dim(out$Xq_int), c(2L, 5L, 4L))
  expect_equal(out$R_inv, diag(4L))
  expect_equal(out$qr, 0L)
  # Intercept dummy columns: IPD rows are [1, 0, X], integration rows [0, 1, X].
  expect_equal(unname(out$Xq_ipd[, 1:2]), cbind(rep(1, 10), rep(0, 10)))

  # Relaxed: nB = 2 + 2 * n_cov.
  outr <- mlumr:::.mlumr_qr_design(sd0, .classic_qr_layout(sd0, "relaxed"),
                                   qr = FALSE)
  expect_equal(outr$nB, 6L)
  expect_equal(dim(outr$Xq_ipd), c(10L, 6L))

  # QR on: R_inv is no longer the identity, dimensions preserved.
  outq <- mlumr:::.mlumr_qr_design(sd0, spfa, qr = TRUE)
  expect_equal(outq$qr, 1L)
  expect_equal(dim(outq$R_inv), c(4L, 4L))
  expect_false(isTRUE(all.equal(outq$R_inv, diag(4L))))
})


test_that(".mlumr_center_covariates centers about the pooled mean", {
  sd0 <- list(n_cov = 1L,
              X_ipd = matrix(c(1, 2, 3, 4), 4, 1),
              X_int = array(c(5, 6), dim = c(1, 2, 1)))
  out <- mlumr:::.mlumr_center_covariates(sd0, center = TRUE)
  # Pooled mean weighting each IPD patient by 1 and the single AgD row (mean of
  # its integration points = 5.5) by 1: (4 * 2.5 + 5.5) / (4 + 1) = 3.1.
  expect_equal(out$cov_center, 3.1)
  expect_equal(as.numeric(out$X_ipd), c(1, 2, 3, 4) - 3.1)
  # center = FALSE -> zeros, design untouched
  out0 <- mlumr:::.mlumr_center_covariates(sd0, center = FALSE)
  expect_equal(out0$cov_center, 0)
  expect_equal(as.numeric(out0$X_ipd), c(1, 2, 3, 4))
})

test_that(".mlumr_center_covariates center is independent of n_int (H5)", {
  # Same AgD covariate distribution (mean 5.5), 2 vs 4 integration points.
  sd_small <- list(n_cov = 1L, X_ipd = matrix(c(1, 2, 3, 4), 4, 1),
                   X_int = array(c(5, 6), dim = c(1, 2, 1)))
  sd_large <- list(n_cov = 1L, X_ipd = matrix(c(1, 2, 3, 4), 4, 1),
                   X_int = array(c(5, 6, 5, 6), dim = c(1, 4, 1)))
  c_small <- mlumr:::.mlumr_center_covariates(sd_small, center = TRUE)$cov_center
  c_large <- mlumr:::.mlumr_center_covariates(sd_large, center = TRUE)$cov_center
  expect_equal(c_small, c_large)
})

test_that("multiple normal aggregate strata require outcome_n", {
  expect_error(
    set_agd(
      data.frame(trt = c("B", "B"), y = c(0, 1), se = c(0.2, 0.3),
                 x_mean = c(-0.5, 0.5), x_sd = c(1, 1)),
      "trt", family = "normal", outcome_mean = "y", outcome_se = "se",
      cov_means = "x_mean", cov_sds = "x_sd"
    ),
    "outcome_n.*multiple normal aggregate rows"
  )
})

test_that("flexible survival builders accept shared and per-study knots", {
  dat <- sim_survival_data(n_ipd = 50, n_agd = 60, n_int = 8)
  info <- mlumr:::.survival_distribution_info("mspline")
  ipd <- dat$ipd$data
  cmp <- dat$agd$pseudo_ipd
  common_time <- min(max(ipd$.time), max(cmp$.time))

  shared_knots <- make_knots(dat, n_knots = 3, type = "equal")
  shared_knots$internal <- shared_knots$boundary[2] * c(0.2, 0.5, 0.8)
  shared <- mlumr:::.build_stan_data_survival(
    list(), dat, info, pred_times = common_time, n_knots = 7,
    knots = shared_knots, rmst_horizon = common_time,
    prior_aux = default_prior_aux(), prior_smooth = default_prior_smooth(),
    n_strata = 1L
  )
  expect_equal(shared$n_scoef, 7L)

  per_study <- list(
    index = list(internal = max(ipd$.time) * c(0.25, 0.7),
                 boundary = c(0, max(ipd$.time))),
    comparator = list(internal = max(cmp$.time) * c(0.25, 0.7),
                      boundary = c(0, max(cmp$.time)))
  )
  stratified <- mlumr:::.build_stan_data_survival(
    list(), dat, info, pred_times = common_time, n_knots = 7,
    knots = per_study, rmst_horizon = common_time,
    prior_aux = default_prior_aux(), prior_smooth = default_prior_smooth(),
    n_strata = 2L
  )
  expect_equal(stratified$n_scoef, 6L)
  expect_error(
    mlumr:::.build_stan_data_survival(
      list(), dat, info, pred_times = common_time, n_knots = 7,
      knots = shared_knots, rmst_horizon = common_time,
      prior_aux = default_prior_aux(), prior_smooth = default_prior_smooth(),
      n_strata = 2L
    ),
    "named list.*index.*comparator"
  )
})

test_that("custom knots must cover the observed baseline support", {
  expect_error(
    mlumr:::.validate_user_knots(
      list(internal = c(1, 2), boundary = c(0, 3)),
      max_time = 4, label = "shared"
    ),
    "covering all observed times"
  )
  expect_true("knots" %in% names(formals(mlumr)))
})

# Normal aggregate sample sizes. A population's mean outcome is the
# size-weighted mixture of its aggregate rows, so `outcome_n` is needed where
# a population has several rows: a study with several rows, or the one
# comparator population of two-treatment data. A study of one row is a
# population of its own, and its weight cancels.
.normal_ipd <- function(trt = "A", study = "S1") {
  i <- seq_len(30)
  set_ipd(data.frame(trt = trt, st = study, y = sin(i) + 0.1 * i,
                     x = round(cos(1.3 * i), 3)),
          "trt", "y", "x", family = "normal", study = "st")
}

.normal_agd <- function(trt, study, n = NULL, x_mean = 0.2, y = 0.4) {
  df <- data.frame(trt = trt, st = study, y = y, se = 0.2, x_mean = x_mean,
                   x_sd = 1)
  if (!is.null(n)) df$n <- n
  set_agd(df, "trt", family = "normal", outcome_mean = "y",
          outcome_se = "se", outcome_n = if (!is.null(n)) "n",
          cov_means = "x_mean", cov_sds = "x_sd", study = "st")
}

.normal_sent <- function(dat, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd))
  suppressWarnings(.several_fit(dat, ...))
  env$stan_data
}

test_that("set_agd() needs normal sample sizes within a study, not across", {
  # Two studies of one row each, in one frame.
  agd <- .normal_agd(c("B", "C"), c("S2", "S3"), y = c(0.4, 0.6))
  expect_null(agd$data$.n)
  # Two rows of one study are its strata.
  expect_error(.normal_agd(c("B", "B", "C"), c("S2", "S2", "S3")),
               paste0("`outcome_n` is required for multiple normal aggregate ",
                      "rows of one study (S2)"), fixed = TRUE)
  # Without `study` every row belongs to one study.
  expect_error(
    set_agd(data.frame(trt = "B", y = c(0, 1), se = 0.2, x_mean = 0,
                       x_sd = 1),
            "trt", family = "normal", outcome_mean = "y", outcome_se = "se",
            cov_means = "x_mean", cov_sds = "x_sd"),
    "outcome_n.*multiple normal aggregate rows"
  )
})

test_that("separate normal studies without sample sizes are fitted", {
  separate <- combine_data(.normal_ipd(),
                           list(.normal_agd("B", "S2"),
                                .normal_agd("C", "S3", y = 0.6)))
  one_frame <- combine_data(.normal_ipd(),
                            .normal_agd(c("B", "C"), c("S2", "S3"),
                                        y = c(0.4, 0.6)))
  for (center in c(TRUE, FALSE)) {
    for (dat in list(separate, one_frame)) {
      sd <- .normal_sent(dat, model = "spfa", center = center)
      expect_identical(as.numeric(sd$agd_weight), c(1, 1))
      expect_identical(as.integer(sd$pop_agd), 2:3)
    }
  }
  # With centering off, sample sizes change the population weights only: a
  # study of one row has the same estimand whatever its size.
  sized <- combine_data(.normal_ipd(),
                        list(.normal_agd("B", "S2", n = 100),
                             .normal_agd("C", "S3", n = 60, y = 0.6)))
  with_n <- .normal_sent(sized, model = "spfa", center = FALSE)
  without_n <- .normal_sent(separate, model = "spfa", center = FALSE)
  expect_identical(as.numeric(with_n$agd_weight), c(100, 60))
  with_n$agd_weight <- without_n$agd_weight <- NULL
  expect_identical(with_n, without_n)
})

test_that("known strata keep their sizes next to a study of unknown size", {
  dat <- combine_data(
    .normal_ipd(),
    list(.normal_agd(c("B", "B"), c("S2", "S2"), n = c(20, 80),
                     x_mean = c(-0.3, 0.4), y = c(0.2, 0.5)),
         .normal_agd("C", "S3", y = 0.6))
  )
  expect_identical(dat$agd$data$.n, c(20, 80, NA))
  sd <- .normal_sent(dat, model = "spfa")
  expect_identical(as.numeric(sd$agd_weight), c(20, 80, 1))
  expect_identical(as.integer(sd$pop_agd), c(2L, 2L, 3L))
})

test_that("a study of one row may leave its size missing in one frame", {
  one_frame <- combine_data(
    .normal_ipd(),
    .normal_agd(c("B", "B", "C"), c("S2", "S2", "S3"), n = c(20, 80, NA),
                x_mean = c(-0.3, 0.4, 0.2), y = c(0.2, 0.5, 0.6))
  )
  expect_identical(one_frame$agd$data$.n, c(20, 80, NA))
  sd <- .normal_sent(one_frame, model = "spfa")
  expect_identical(as.numeric(sd$agd_weight), c(20, 80, 1))
  expect_identical(as.integer(sd$pop_agd), c(2L, 2L, 3L))
  # A row of a study of several rows still needs its size.
  expect_error(.normal_agd(c("B", "B", "C"), c("S2", "S2", "S3"),
                           n = c(20, NA, 30)),
               "`outcome_n` must not contain NA values", fixed = TRUE)
  # A missing size on the one row of two-treatment data is no size given:
  # the data, naive() and stc() are those of the row without `outcome_n`.
  row <- function(n) {
    df <- data.frame(trt = "B", y = 0.4, se = 0.2, x_mean = 0.2, x_sd = 1)
    if (!missing(n)) df$n <- n
    set_agd(df, "trt", family = "normal", outcome_mean = "y",
            outcome_se = "se", outcome_n = if (!missing(n)) "n",
            cov_means = "x_mean", cov_sds = "x_sd")
  }
  ipd <- set_ipd(data.frame(trt = "A", y = sin(1:30), x = cos(1:30)),
                 "trt", "y", "x", family = "normal")
  with_na <- combine_data(ipd, row(NA_real_))
  without <- combine_data(ipd, row())
  expect_identical(with_na, without)
  points <- function(d) {
    add_integration(d, n_int = 32, verbose = FALSE,
                    x = distr(qnorm, mean = x_mean, sd = x_sd))
  }
  expect_identical(naive(with_na), naive(without))
  expect_identical(stc(points(with_na)), stc(points(without)))
})

test_that("a population of several normal rows still needs their sizes", {
  # A study whose strata lost their sizes after set_agd().
  dat <- combine_data(
    .normal_ipd(),
    list(.normal_agd(c("B", "B"), c("S2", "S2"), n = c(20, 80),
                     x_mean = c(-0.3, 0.4)),
         .normal_agd("C", "S3"))
  )
  dat$agd$data$.n <- NA
  expect_error(.normal_sent(dat, model = "spfa"),
               "`outcome_n` is required for the aggregate rows of study S2",
               fixed = TRUE)
  # Two-treatment data pool every aggregate row into one comparator
  # population, even rows of separate studies.
  classic <- combine_data(.normal_ipd(),
                          .normal_agd(c("B", "B"), c("S2", "S3"),
                                      y = c(0.4, 0.6)))
  expect_null(classic$agd$data$.n)
  expect_error(.normal_sent(classic),
               "one comparator population", fixed = TRUE)
  expect_error(naive(classic), "outcome_n")
  expect_error(stc(add_integration(classic, n_int = 32, verbose = FALSE,
                                   x = distr(qnorm, mean = x_mean,
                                             sd = x_sd))),
               "outcome_n")
})
