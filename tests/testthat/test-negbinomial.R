# The negative binomial family: the data it needs, what mlumr() sends to the
# count program, how its dispersion is stored and reported, and the fit.

nb_frames <- function(n = 120L, phi = 1.5, rows = 1L) {
  set.seed(2026)
  ipd <- data.frame(trt = "A", x1 = rbinom(n, 1, 0.5), pyears = runif(n, 0.5, 2))
  ipd$events <- rnbinom(n, size = phi,
                        mu = ipd$pyears * exp(0.4 + 0.3 * ipd$x1))
  agd <- data.frame(trt = "B", n = c(180L, 120L), n_events = c(260L, 150L),
                    pyears = c(200, 130), x1_mean = c(0.4, 0.6))
  list(ipd = ipd, agd = agd[seq_len(rows), , drop = FALSE])
}

nb_data <- function(family = "negbinomial", ..., n_int = 32L) {
  f <- nb_frames(...)
  # The weighting these tests were written for; populations of one row
  # read the same under either.
  agd_args <- list(f$agd, "trt", family = family, outcome_r = "n_events",
                   outcome_E = "pyears", cov_means = "x1_mean",
                   rate_row_weights = "exposure")
  if (family == "negbinomial") agd_args$outcome_n <- "n"
  dat <- combine_data(
    set_ipd(f$ipd, "trt", "events", "x1", family = family, exposure = "pyears"),
    do.call(set_agd, agd_args)
  )
  add_integration(dat, n_int = n_int, x1 = distr(qbern, prob = x1_mean),
                  verbose = FALSE)
}

# What mlumr() hands the sampler, with the warnings it raised on the way.
nb_capture <- function(dat, ...) {
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("captured_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data, model_name = model_name)))
    },
    .package = "mlumr"
  )
  tryCatch(
    mlumr(dat, ..., chains = 1, iter = 2, warmup = 1, refresh = 0,
          verbose = FALSE, seed = 2026),
    captured_stan_data = function(cond) cond
  )
}

test_that("the data layer takes the Poisson data plus the patients per row", {
  f <- nb_frames(rows = 2L)
  ipd <- set_ipd(f$ipd, "trt", "events", "x1", family = "negbinomial",
                 exposure = "pyears")
  expect_identical(ipd$family, "negbinomial")
  expect_equal(ipd$total_events, sum(f$ipd$events))
  expect_error(
    set_ipd(f$ipd, "trt", "events", "x1", family = "negbinomial"),
    "`exposure` is required for negbinomial family"
  )
  bad <- f$ipd
  bad$events[1] <- 0.5
  expect_error(
    set_ipd(bad, "trt", "events", "x1", family = "negbinomial",
            exposure = "pyears"),
    "non-negative integer counts for negbinomial family"
  )

  agd <- set_agd(f$agd, "trt", family = "negbinomial", outcome_n = "n",
                 outcome_r = "n_events", outcome_E = "pyears",
                 cov_means = "x1_mean")
  expect_identical(agd$family, "negbinomial")
  expect_identical(agd$data$.n, f$agd$n)
  expect_identical(agd$n, f$agd$n)
  # A total says nothing about how many counts it sums.
  expect_error(
    set_agd(f$agd, "trt", family = "negbinomial", outcome_r = "n_events",
            outcome_E = "pyears", cov_means = "x1_mean"),
    "`outcome_n`, `outcome_r` and `outcome_E` are required for negbinomial"
  )
  for (n in list(c(0L, 120L), c(180.5, 120), c(NA, 120L))) {
    bad <- f$agd
    bad$n <- n
    expect_error(
      set_agd(bad, "trt", family = "negbinomial", outcome_n = "n",
              outcome_r = "n_events", outcome_E = "pyears",
              cov_means = "x1_mean"),
      "`outcome_n` must"
    )
  }
  # The two sources name one family, or a pair on one scale; binary
  # aggregate rows are not the pair of negative binomial counts.
  expect_error(
    combine_data(ipd, set_agd(f$agd, "trt", outcome_n = "n", outcome_r = "n",
                              cov_means = "x1_mean")),
    "Family mismatch"
  )
  expect_output(print(combine_data(ipd, agd)), "Count, negative binomial")
  expect_output(print(combine_data(ipd, agd)), "N = 300")
})

test_that("under exposure weights a Poisson outcome_n is read by no fit", {
  f <- nb_frames(rows = 2L)
  pois <- function(with_n) {
    args <- list(f$agd, "trt", family = "poisson", outcome_r = "n_events",
                 outcome_E = "pyears", cov_means = "x1_mean",
                 rate_row_weights = "exposure")
    if (with_n) args$outcome_n <- "n"
    dat <- combine_data(
      set_ipd(f$ipd, "trt", "events", "x1", family = "poisson",
              exposure = "pyears"),
      do.call(set_agd, args)
    )
    add_integration(dat, n_int = 32L, x1 = distr(qbern, prob = x1_mean),
                    verbose = FALSE)
  }
  with_n <- pois(TRUE)
  without <- pois(FALSE)
  expect_identical(with_n$agd$data$.n, f$agd$n)
  expect_identical(with_n$agd$n, f$agd$n)
  expect_null(without$agd[["n"]])
  agd_n <- function(dat) {
    st <- summary(dat)$studies
    st$n[st$type == "agd"]
  }
  expect_identical(agd_n(with_n), 300)
  expect_identical(agd_n(without), NA_real_)

  # N is printed when it is known, and never the event count in its place.
  comparator_lines <- function(dat) {
    out <- capture.output(print(dat))
    out[seq(grep("Comparator treatment", out), length(out))]
  }
  expect_true("  N = 300 " %in% comparator_lines(with_n))
  expect_false(any(grepl("N =", comparator_lines(without), fixed = TRUE)))

  bad <- f$agd
  bad$n <- c(180.5, 120)
  expect_error(set_agd(bad, "trt", family = "poisson", outcome_n = "n",
                       outcome_r = "n_events", outcome_E = "pyears",
                       cov_means = "x1_mean"),
               "`outcome_n` must be integer sample sizes")

  # The pooled covariance of the Euclidean distance weights by the study size.
  distance <- function(dat) {
    suppressWarnings(compare_populations(dat, method = "euclidean"))$distance
  }
  restored <- without
  restored$agd$data$.n <- f$agd$n
  expect_identical(distance(with_n), distance(restored))
  expect_false(isTRUE(all.equal(distance(with_n), distance(without))))

  # The likelihood and the benchmarks use the exposure only.
  expect_identical(nb_capture(with_n)$stan_data,
                   nb_capture(without)$stan_data)
  # The data and the outcome model's formula environment differ by design.
  drop_data <- function(x) unclass(x)[setdiff(names(x), c("data", "glm_fit"))]
  expect_identical(drop_data(naive(with_n)), drop_data(naive(without)))
  expect_identical(drop_data(stc(with_n)), drop_data(stc(without)))
})

test_that("mlumr() sends the count program its negative binomial switch", {
  cap <- nb_capture(nb_data(rows = 2L))
  expect_s3_class(cap, "captured_stan_data")
  expect_identical(cap$model_name, "mlumr_poisson")
  sd <- cap$stan_data
  expect_identical(sd$overdispersed, 1L)
  expect_identical(as.numeric(sd$n_agd_patients), c(180, 120))
  expect_identical(dim(sd$n_agd_patients), 2L)
  # default_prior_dispersion(): half-normal(0, 1) on 1 / sqrt(phi).
  expect_identical(sd$prior_aux_location, 0)
  expect_identical(sd$prior_aux_scale, 1)
  expect_identical(sd$prior_aux_dist, 0L)

  # One aggregate row keeps its dimension, which rstan needs for a vector.
  one <- nb_capture(nb_data())$stan_data
  expect_identical(dim(one$n_agd_patients), 1L)

  # The Poisson family runs the same program with the switch off and no
  # patient count.
  pois <- nb_capture(nb_data("poisson"))
  expect_identical(pois$model_name, "mlumr_poisson")
  expect_identical(pois$stan_data$overdispersed, 0L)
  expect_length(pois$stan_data$n_agd_patients, 0L)
  expect_identical(dim(pois$stan_data$n_agd_patients), 0L)
})

test_that("prior_aux is the dispersion prior of a negative binomial fit", {
  dat <- nb_data()
  sd <- nb_capture(dat, prior_aux = prior_exponential(2))$stan_data
  expect_identical(sd$prior_aux_dist, 2L)
  expect_identical(sd$prior_aux_scale, 0.5)
  sd <- nb_capture(dat, prior_aux = prior_student_t(4, 0, 0.7))$stan_data
  expect_identical(sd$prior_aux_dist, 1L)
  expect_identical(sd$prior_aux_df, 4)

  expect_error(nb_capture(dat, prior_aux = "tight"), "prior_aux")
  expect_warning(
    nb_capture(dat, prior_aux2 = prior_normal(0, 1)),
    "`prior_aux2` / `prior_smooth` are ignored for family = 'negbinomial'"
  )
  # A Poisson fit has no auxiliary parameter.
  expect_warning(
    nb_capture(nb_data("poisson"), prior_aux = prior_normal(0, 1)),
    "ignored for non-survival families"
  )
  expect_true(isTRUE(default_prior_dispersion()$default))
  expect_identical(default_prior_dispersion()$sd, 1)
})

test_that("a prior_aux that a Poisson fit ignores does not stop it", {
  for (aux in list("tight", prior_normal(0, 1))) {
    expect_warning(cap <- nb_capture(nb_data("poisson"), prior_aux = aux),
                   "ignored for non-survival families")
    expect_s3_class(cap, "captured_stan_data")
    # The program reads no dispersion prior when the switch is off.
    expect_identical(cap$stan_data$prior_aux_scale,
                     default_prior_dispersion()$sd)
  }
})

test_that("the relaxed row-count warning is about the means alone", {
  # The warnings of a relaxed fit that count aggregate summaries.
  row_count <- function(family) {
    seen <- character()
    withCallingHandlers(
      nb_capture(nb_data(family), model = "relaxed"),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    seen[grepl("distinct aggregate summaries", seen)]
  }
  # A negative binomial row also matches its variance, which may constrain
  # the comparator coefficients.
  expect_identical(row_count("negbinomial"), paste0(
    "Relaxed model with 1 AgD row(s), 1 of them distinct, and 1 ",
    "covariate(s): the comparator side has 2 parameters but only 1 ",
    "distinct aggregate summaries, so its coefficients cannot all be ",
    "separated by the row means alone. The moment-matched variances of the ",
    "rows may constrain them, so check how the coefficients and the ",
    "transported treatment effect change under other priors. Add jointly ",
    "defined subgroup rows, set an informative `prior_beta_comparator`, or ",
    "use model = \"spfa\"."
  ))
  # The other families keep their message.
  expect_identical(row_count("poisson"), paste0(
    "Relaxed model with 1 AgD row(s), 1 of them distinct, and 1 ",
    "covariate(s): the comparator side has 2 parameters but only 1 ",
    "distinct aggregate summaries, so its coefficients cannot all be ",
    "separated without prior information. Add jointly defined subgroup ",
    "rows, set an informative `prior_beta_comparator`, or use ",
    "model = \"spfa\"."
  ))
})

test_that("the dispersion and the size are stored as scalars, in place", {
  program <- c("lp__", "beta_tilde[1]", "beta_tilde[2]", "beta_tilde[3]",
               "inv_sqrt_phi[1]", "allbeta[1]", "mu[1]", "mu[2]", "beta[1,1]",
               "log_lambda_ipd[1]", "phi[1]", "delta[1]", "delta[2]",
               "rate_pop[1,1]", "rate_pop[2,1]", "rate_pop[1,2]",
               "rate_pop[2,2]", "log_lik_ipd[1]", "log_lik_agd[1]")
  stored <- .two_treatment_names(program, "negbinomial", "spfa")
  expect_true(all(c("inv_sqrt_phi", "phi") %in% stored))
  expect_false(any(grepl("phi\\[", stored)))
  expect_identical(stored[7:8], c("mu_index", "mu_comparator"))
  ordered <- stored[.two_treatment_order(stored, "negbinomial")]
  # The dispersion follows the sampled coefficients, as `sigma` does in a
  # normal fit, and the size follows the patients' predictor.
  expect_identical(ordered[5], "inv_sqrt_phi")
  expect_identical(ordered[which(ordered == "log_lambda_ipd[1]") + 1L], "phi")
  # Whole variables of the program, so a `pars` selection needs no translation.
  expect_identical(.two_treatment_native(c("inv_sqrt_phi", "phi"), "negbinomial"),
                   c("inv_sqrt_phi", "phi"))
})

test_that("the count families share the mean structure and its estimands", {
  expect_true(.is_count_family("poisson"))
  expect_true(.is_count_family("negbinomial"))
  expect_false(any(.is_count_family(c("binomial", "normal", "survival"))))
  nb <- get_family_config("negbinomial")
  pois <- get_family_config("poisson")
  expect_identical(nb, pois)
  expect_identical(check_link("negbinomial")$link, "log")
  expect_error(check_link("negbinomial", "identity"), "log")
  expect_identical(.conditional_effect_choices("negbinomial"), c("all", "rr"))
})

# The same data under both count families, with the counts replaced when
# `events` is given.
count_pair <- function(events = NULL, ...) {
  one <- function(family) {
    f <- nb_frames(...)
    if (!is.null(events)) f$ipd$events <- events(f$ipd)
    agd_args <- list(f$agd, "trt", family = family, outcome_r = "n_events",
                     outcome_E = "pyears", cov_means = "x1_mean",
                     rate_row_weights = "exposure")
    if (family == "negbinomial") agd_args$outcome_n <- "n"
    dat <- combine_data(
      set_ipd(f$ipd, "trt", "events", "x1", family = family,
              exposure = "pyears"),
      do.call(set_agd, agd_args)
    )
    add_integration(dat, n_int = 32L, x1 = distr(qbern, prob = x1_mean),
                    verbose = FALSE)
  }
  list(negbinomial = one("negbinomial"), poisson = one("poisson"))
}
# Counts with less variation than a Poisson model gives them.
underdispersed <- function(ipd) {
  as.integer(round(ipd$pyears * exp(0.4 + 0.3 * ipd$x1)))
}
# What a result holds besides the family, the dispersion and its inputs.
comparable <- function(x) {
  x[setdiff(names(x), c("family", "phi", "data", "glm_fit", "separation"))]
}

test_that("naive() keeps the crude rates and widens their standard errors", {
  skip_if_not_installed("MASS")
  dat <- count_pair(n = 200L, rows = 2L)
  nb <- naive(dat$negbinomial)
  pois <- naive(dat$poisson)
  expect_identical(nb$family, "negbinomial")
  for (field in c("estimate", "rd", "rate_index", "rate_comparator")) {
    expect_identical(nb[[field]], pois[[field]])
  }

  ipd <- dat$negbinomial$ipd$data
  agd <- dat$negbinomial$agd$data
  # The dispersion is the maximum likelihood one, which MASS::glm.nb() also
  # iterates to, within its own stopping rule.
  reference <- MASS::glm.nb(.outcome ~ 1 + offset(log(.exposure)), data = ipd)
  expect_equal(nb$phi, reference$theta, tolerance = 1e-3)
  extra_index <- sum(ipd$.exposure^2) / sum(ipd$.exposure)^2 / nb$phi
  extra_comparator <- sum(agd$.E^2 / agd$.n) / sum(agd$.E)^2 / nb$phi
  expect_equal(nb$se^2, pois$se^2 + extra_index + extra_comparator)
  expect_gt(nb$se, pois$se)
  var_log <- 1 / sum(agd$.r) + extra_comparator
  expect_equal(nb$rate_comparator_se, nb$rate_comparator * sqrt(var_log))
  # No narrower than the exact Poisson interval at either end.
  wald <- nb$rate_comparator *
    exp(c(-1, 1) * stats::qnorm(0.975) * sqrt(var_log))
  expect_equal(
    c(nb$rate_comparator_lower, nb$rate_comparator_upper),
    c(min(wald[1], pois$rate_comparator_lower),
      max(wald[2], pois$rate_comparator_upper))
  )
  expect_lte(nb$rate_index_lower, pois$rate_index_lower)
  expect_gte(nb$rate_index_upper, pois$rate_index_upper)
  expect_output(print(nb), "Dispersion \\(from the index IPD\\): phi = ")
})

test_that("stc() fits the negative binomial outcome model", {
  skip_if_not_installed("MASS")
  dat <- count_pair(n = 200L, rows = 2L)
  nb <- stc(dat$negbinomial)
  pois <- stc(dat$poisson)
  expect_identical(nb$family, "negbinomial")
  expect_identical(stats::family(nb$glm_fit)$family,
                   sprintf("Negative Binomial(%s)", format(round(nb$phi, 4))))
  reference <- MASS::glm.nb(stats::formula(nb$glm_fit),
                            data = dat$negbinomial$ipd$data)
  expect_equal(nb$phi, reference$theta, tolerance = 1e-3)
  expect_equal(stats::coef(nb$glm_fit), stats::coef(reference),
               tolerance = 1e-4)
  expect_equal(stats::vcov(nb$glm_fit, dispersion = 1),
               stats::vcov(reference), tolerance = 1e-3)
  expect_identical(nb$separation$status, "not_applicable")
  expect_match(nb$separation$reason, "negative binomial")
  expect_identical(nb$rate_comparator, pois$rate_comparator)

  # The standardized rate of the index treatment, from the fitted
  # coefficients over each row's integration points.
  agd <- dat$negbinomial$agd$data
  b <- stats::coef(nb$glm_fit)
  X <- dat$negbinomial$integration_points
  rate <- vapply(seq_len(nrow(agd)), function(k) {
    exp(b[[1]] + as.numeric(X[k, , 1]) * b[[2]])
  }, numeric(dim(X)[2]))
  expect_equal(nb$rate_hat_index,
               sum(agd$.E * colMeans(rate)) / sum(agd$.E))

  # The observed total of row k has variance
  # M_k + M_k^2 * mean(rate^2) / (n_k * phi * mean(rate)^2).
  extra <- sum(agd$.E^2 * colMeans(rate^2) / agd$.n) /
    sum(agd$.E * colMeans(rate))^2 / nb$phi
  var_log <- 1 / sum(agd$.r) + extra
  expect_equal(nb$rate_comparator_se, nb$rate_comparator * sqrt(var_log))
  expect_gt(nb$rate_comparator_se, pois$rate_comparator_se)
  expect_output(summary(nb), "Negative Binomial")
  grad <- colSums((rep(agd$.E, each = dim(X)[2]) * as.numeric(rate)) *
                    cbind(1, as.numeric(t(X[, , 1])))) /
    sum(agd$.E * colMeans(rate)) / dim(X)[2]
  var_index <- drop(grad %*% stats::vcov(nb$glm_fit, dispersion = 1) %*%
                      grad)
  expect_equal(nb$se^2, var_index + var_log)
  expect_output(print(nb), "Dispersion \\(from the index IPD\\): phi = ")
})

test_that("counts no more variable than Poisson give the Poisson benchmarks", {
  skip_if_not_installed("MASS")
  dat <- count_pair(events = underdispersed, n = 200L, rows = 2L)
  for (benchmark in list(naive, stc)) {
    nb <- benchmark(dat$negbinomial)
    pois <- benchmark(dat$poisson)
    expect_identical(nb$phi, Inf)
    expect_identical(comparable(nb), comparable(pois))
    expect_output(print(nb), "none beyond the Poisson model")
  }
  expect_identical(stats::family(stc(dat$negbinomial)$glm_fit)$family,
                   "poisson")
})

test_that("Poisson counts never stop the negative binomial benchmarks", {
  skip_if_not_installed("MASS")
  # On Poisson counts the estimate of 1 / phi is zero about half the time
  # and small otherwise, where an iteration in phi itself runs to its limit.
  set.seed(2026)
  dispersion <- vapply(seq_len(60), function(i) {
    d <- data.frame(x = stats::rnorm(200), E = stats::runif(200, 0.5, 2))
    d$y <- stats::rpois(200, d$E * exp(0.3 + 0.4 * d$x))
    expect_no_warning(
      fit <- .fit_count_glm(y ~ x + offset(log(E)), d, "negbinomial")
    )
    expect_true(is.finite(fit$inv_phi) && fit$inv_phi < 0.2)
    fit$dispersion
  }, character(1))
  expect_setequal(dispersion, c("boundary", "estimated"))
})

test_that("the dispersion is the maximum over the whole profile", {
  skip_if_not_installed("MASS")
  # The likelihood falls as 1 / phi leaves zero and rises again further out:
  # its slope at the Poisson fit is negative, and the Poisson fit is not
  # the maximum.
  d <- data.frame(y = rep(c(20, 5, 0, 0, 0, 0), 2),
                  E = rep(c(20, 1, 1, 1, 1, 1), 2), x = rep(0:1, each = 6))
  poisson_fit <- stats::glm(y ~ x + offset(log(E)), family = stats::poisson(),
                            data = d)
  expect_lt(sum((d$y - stats::fitted(poisson_fit))^2 - d$y), 0)
  fit <- .fit_count_glm(y ~ x + offset(log(E)), d, "negbinomial")
  expect_identical(fit$dispersion, "estimated")
  loglik <- function(size, mu) {
    sum(stats::dnbinom(d$y, size = size, mu = mu, log = TRUE))
  }
  best <- loglik(1 / fit$inv_phi, stats::fitted(fit$fit))
  expect_gt(best, sum(stats::dpois(d$y, stats::fitted(poisson_fit),
                                   log = TRUE)) + 1)
  # No dispersion nearby does better at its own coefficients.
  for (factor in c(0.5, 0.9, 1.1, 2)) {
    size <- factor / fit$inv_phi
    other <- stats::glm(y ~ x + offset(log(E)), data = d,
                        family = MASS::negative.binomial(size))
    expect_lt(loglik(size, stats::fitted(other)), best + 1e-8)
  }
})

# Five copies of eleven patients: nine with exposure 1, two with exposure 20.
# The profile improves on the Poisson fit only for 1 / phi between about
# 0.17 and 0.63, and is below it at 0.1 and at 1.
nb_narrow_peak <- function() {
  data.frame(trt = "A", y = rep(c(0, 0, 0, 0, 1, 1, 4, 4, 4, 22, 18), 5),
             E = rep(c(rep(1, 9), 20, 20), 5), x = rep(0:1, length.out = 55))
}

test_that("a maximum narrower than a decade is found", {
  skip_if_not_installed("MASS")
  d <- nb_narrow_peak()
  formula <- y ~ 1 + offset(log(E))
  poisson_fit <- stats::glm(formula, family = stats::poisson(), data = d)
  loglik_poisson <- sum(stats::dpois(d$y, stats::fitted(poisson_fit),
                                     log = TRUE))
  loglik_at <- function(inv_phi) {
    fit <- stats::glm(formula, data = d,
                      family = MASS::negative.binomial(1 / inv_phi))
    sum(stats::dnbinom(d$y, size = 1 / inv_phi, mu = stats::fitted(fit),
                       log = TRUE))
  }
  expect_lt(loglik_at(0.1), loglik_poisson)
  expect_lt(loglik_at(1), loglik_poisson)
  fit <- .fit_count_glm(formula, d, "negbinomial")
  expect_identical(fit$dispersion, "estimated")
  expect_gt(loglik_at(fit$inv_phi), loglik_poisson + 0.3)
  expect_equal(1 / fit$inv_phi, MASS::glm.nb(formula, data = d)$theta,
               tolerance = 1e-5)

  # Both benchmarks use it: the naive variance adds 1 / phi times the sum
  # of the squared exposure shares.
  agd <- data.frame(trt = "B", n = 100, r = 400, E = 400, x_mean = 0.5)
  dat <- add_integration(
    combine_data(
      set_ipd(d, "trt", "y", "x", family = "negbinomial", exposure = "E"),
      set_agd(agd, "trt", family = "negbinomial", outcome_n = "n",
              outcome_r = "r", outcome_E = "E", cov_means = "x_mean")
    ),
    n_int = 64, verbose = FALSE, x = distr(qbern, prob = x_mean)
  )
  nv <- naive(dat)
  expect_equal(1 / nv$phi, fit$inv_phi, tolerance = 1e-8)
  share <- d$E / sum(d$E)
  expect_equal(nv$se^2, 1 / sum(d$y) + 1 / agd$r +
                 fit$inv_phi * (sum(share^2) + 1 / agd$n), tolerance = 1e-10)
  st <- stc(dat)
  expect_true(is.finite(st$phi))
  with_x <- MASS::glm.nb(y ~ x + offset(log(E)), data = d)$theta
  expect_equal(st$phi, with_x, tolerance = 1e-5)
})

test_that("a dispersion below 1e-8 times the counts is found", {
  skip_if_not_installed("MASS")
  # Counts near 1e8 with variance near 4e8, so 1 / phi near 3e-8: a size so
  # large that it would be the Poisson model for small counts.
  d <- data.frame(y = rep(c(99980000, 100020000), 2), x = rep(0:1, each = 2),
                  E = 1)
  formula <- y ~ x + offset(log(E))
  fit <- .fit_count_glm(formula, d, "negbinomial")
  expect_identical(fit$dispersion, "estimated")
  loglik <- function(size, mu) {
    sum(stats::dnbinom(d$y, size = size, mu = mu, log = TRUE))
  }
  best <- loglik(1 / fit$inv_phi, stats::fitted(fit$fit))
  poisson_fit <- stats::glm(formula, family = stats::poisson(), data = d)
  expect_gt(best, sum(stats::dpois(d$y, stats::fitted(poisson_fit),
                                   log = TRUE)) + 1)
  for (factor in c(0.5, 0.9, 1.1, 2)) {
    size <- factor / fit$inv_phi
    # At counts near 1e8 the iteration of glm() can stop short of the
    # maximum at this size, which only lowers what it is compared with.
    other <- suppressWarnings(stats::glm(
      formula, data = d, family = MASS::negative.binomial(size)
    ))
    expect_lt(loglik(size, stats::fitted(other)), best + 1e-8)
  }
})

test_that("the dispersion search goes past the top of its grid", {
  skip_if_not_installed("MASS")
  # One patient has every event. The fitted mean is 1 at every dispersion,
  # and the likelihood peaks near 1 / phi = 1.2e5.
  d <- data.frame(y = c(10000, rep(0, 9999)), E = 1)
  formula <- y ~ 1 + offset(log(E))
  fit <- .fit_count_glm(formula, d, "negbinomial")
  expect_identical(fit$dispersion, "estimated")
  peak <- stats::optimize(
    function(v) sum(stats::dnbinom(d$y, size = exp(-v), mu = 1, log = TRUE)),
    log(c(1e4, 1e7)), maximum = TRUE, tol = 1e-10
  )$maximum
  expect_equal(fit$inv_phi, exp(peak), tolerance = 1e-4)
  # A search that has to stop below the peak says so rather than returning
  # its end as the maximum.
  poisson_fit <- stats::glm(formula, family = stats::poisson(), data = d)
  cut <- .nb_dispersion_profile(formula, d, poisson_fit,
                                limit = c(1e-16, 1e5))
  expect_identical(cut$inv_phi, NA_real_)
  expect_match(cut$reason, "still rises at 1 / phi = 1e\\+05")
  # So does one whose fits fail from 1 / phi = 1e5 on.
  local_mocked_bindings(
    glm = function(formula, family, ...) {
      theta <- environment(family$variance)$.Theta
      if (!is.null(theta) && 1 / theta > 0.99e5) stop("no fit")
      stats::glm(formula, family = family, ...)
    }
  )
  stopped <- .nb_dispersion_profile(formula, d, poisson_fit)
  expect_identical(stopped$inv_phi, NA_real_)
  expect_match(stopped$reason, "where the fits stop")
})

test_that("the largest exposure and the largest rate can sit in different rows", {
  skip_if_not_installed("MASS")
  # The comparator's first row has `scale` times the exposure, and its second
  # row lies `x_far` IPD SDs out, where the rate is about exp(0.3 * x_far)
  # times as high. The rows are weighted by their exposures, whose crude
  # rate the check below forms, or by their patients (the default), whose
  # standardized rate it forms.
  build <- function(scale, x_far, weights) {
    set.seed(2026)
    ipd <- data.frame(trt = "A", x = stats::rnorm(200),
                      pyears = stats::runif(200, 0.5, 2))
    ipd$events <- stats::rnbinom(200, size = 1.5,
                                 mu = ipd$pyears * exp(0.4 + 0.3 * ipd$x))
    agd <- data.frame(trt = "B", n = c(180L, 120L), n_events = c(260L, 150L),
                      pyears = c(200 * scale, 130), x_mean = c(0, x_far),
                      x_sd = 1)
    add_integration(
      combine_data(
        set_ipd(ipd, "trt", "events", "x", family = "negbinomial",
                exposure = "pyears"),
        set_agd(agd, "trt", family = "negbinomial", outcome_n = "n",
                outcome_r = "n_events", outcome_E = "pyears",
                cov_means = "x_mean", cov_sds = "x_sd",
                rate_row_weights = weights)
      ),
      n_int = 32L, x = distr(qnorm, mean = x_mean, sd = x_sd), verbose = FALSE
    )
  }
  log_sum_exp <- function(v) max(v) + log(sum(exp(v - max(v))))
  ratio <- function(x, y) expect_equal(x / y, 1, tolerance = 1e-10)
  # An ordinary data set, and one where the rows' exposures differ by 1e180
  # and their rates by more, the other way.
  for (weights in c("exposure", "patients")) {
    for (setting in list(c(1, 1), c(1e180, 2000))) {
      dat <- build(setting[1], setting[2], weights)
      res <- stc(dat)
      fields <- c("se", "rate_hat_index", "rate_hat_index_se",
                  "rate_comparator", "rate_comparator_se", "rd_se")
      expect_true(all(is.finite(unlist(res[fields]))))
      # The variance of the comparator total, on the log scale throughout,
      # each row's mean taken with its target weight in place of its
      # exposure under patient weights.
      agd <- dat$agd$data
      w <- if (weights == "exposure") agd$.E else agd$.n
      b <- stats::coef(res$glm_fit)
      X <- dat$integration_points
      log_m1 <- log_m2 <- numeric(nrow(agd))
      for (k in seq_len(nrow(agd))) {
        eta <- b[[1]] + as.numeric(X[k, , 1]) * b[[2]]
        log_m1[k] <- log(w[k]) + log_sum_exp(eta) - log(length(eta))
        log_m2[k] <- 2 * log(w[k]) + log_sum_exp(2 * eta) -
          log(length(eta)) - log(agd$.n[k])
      }
      extra <- exp(log_sum_exp(log_m2) - 2 * log_sum_exp(log_m1)) / res$phi
      if (weights == "exposure") {
        var_B <- 1 / sum(agd$.r) + extra
      } else {
        q <- w / sum(w)
        var_B <- sum(q^2 * agd$.r / agd$.E^2) / res$rate_comparator^2 + extra
        ratio(res$rate_comparator, sum(q * agd$.r / agd$.E))
      }
      # Compared as ratios: the comparator's standard error near 1e-181 is
      # within any absolute tolerance of zero.
      ratio(res$rate_comparator_se, res$rate_comparator * sqrt(var_B))
      # The index rate's standard error is the rate times that of its log.
      ratio(res$rate_hat_index_se,
            res$rate_hat_index * sqrt(res$se^2 - var_B))
      se_arms <- c(res$rate_hat_index_se, res$rate_comparator_se)
      ratio(res$rd_se, max(se_arms) * sqrt(sum((se_arms / max(se_arms))^2)))
    }
  }
  # Twice as far out, the index rate itself is beyond the largest double
  # under patient weights: the log-scale results stand, and the rate-scale
  # ones are named as infinite or NA.
  expect_warning(res <- stc(build(1e180, 4000, "patients")),
                 "cannot be held as a number on the rate scale", fixed = TRUE)
  expect_true(all(is.finite(unlist(res[c("estimate", "se", "ci_lower",
                                         "ci_upper", "rate_comparator",
                                         "rate_comparator_se")]))))
  expect_identical(c(res$rate_hat_index, res$rate_hat_index_se), c(Inf, Inf))
  expect_identical(unlist(res[c("rd", "rd_se", "rd_lower", "rd_upper")],
                          use.names = FALSE), rep(NA_real_, 4L))
})

# Counts with no events where x1 is 1: the slope runs to minus infinity, and
# the fit stops at a finite number with a standard error in the thousands.
empty_stratum <- function(ipd) {
  ifelse(ipd$x1 == 1, 0L, rep(c(0L, 0L, 4L, 2L), length.out = nrow(ipd)))
}

test_that("a covariate stratum without events is refused", {
  skip_if_not_installed("detectseparation")
  skip_if_not_installed("MASS")
  dat <- count_pair(events = empty_stratum, n = 200L, rows = 2L)
  for (family in names(dat)) {
    expect_error(stc(dat[[family]]),
                 "no events along a direction of its covariates")
  }
  # A stratum with one event has a finite maximum.
  one_event <- function(ipd) {
    y <- empty_stratum(ipd)
    y[which(ipd$x1 == 1)[1]] <- 1L
    y
  }
  dat <- count_pair(events = one_event, n = 200L, rows = 2L)
  for (family in names(dat)) {
    expect_true(is.finite(stc(dat[[family]])$se))
  }
})

test_that("exposures too large to square leave the variances finite", {
  skip_if_not_installed("MASS")
  dat <- count_pair(n = 200L, rows = 2L)$negbinomial
  huge <- dat
  huge$ipd$data$.exposure <- huge$ipd$data$.exposure * 1e160
  huge$agd$data$.E <- huge$agd$data$.E * 1e160
  for (benchmark in list(naive, stc)) {
    expect_equal(benchmark(huge)$se, benchmark(dat)$se, tolerance = 1e-6)
  }
})

test_that("stc() refuses a negative binomial model with no events", {
  dat <- count_pair(events = function(ipd) rep(0L, nrow(ipd)))
  expect_error(stc(dat$negbinomial),
               "no events, so the negative binomial likelihood")
  expect_error(stc(dat$poisson), "no events, so the Poisson likelihood")
  # The crude comparison still has its continuity correction, and says that
  # nothing estimates the dispersion rather than calling it Poisson.
  expect_warning(crude <- naive(dat$negbinomial),
                 paste("could not be estimated from the index IPD \\(it has",
                       "no events\\), so the standard errors and intervals",
                       "that need it are NA"))
  expect_identical(crude$phi, NA_real_)
  expect_identical(crude$estimate,
                   suppressWarnings(naive(dat$poisson))$estimate)
  expect_true(is.na(crude$se) && is.na(crude$ci_lower) &&
                is.na(crude$ci_upper))
  expect_true(is.na(crude$rate_index_se) && is.na(crude$rate_index_upper))
  expect_output(print(crude), "Dispersion: not estimated; no standard error")
})

test_that("a count model whose finite maximum cannot be checked is refused", {
  skip_if_not_installed("MASS")
  # As on a machine without detectseparation.
  local_mocked_bindings(
    .stc_separation_status = function(fit) {
      list(status = "unknown",
           reason = paste("the optional detectseparation package is not",
                          "installed, so the linear program was not run"))
    }
  )
  dat <- count_pair(events = empty_stratum, n = 200L, rows = 2L)
  for (family in names(dat)) {
    expect_error(stc(dat[[family]]), "detectseparation package is not")
  }
  # Where the rows with events span the design no check is needed.
  dat <- count_pair(n = 200L, rows = 2L)
  for (family in names(dat)) {
    expect_no_warning(res <- stc(dat[[family]]))
    expect_true(is.finite(res$se))
  }
})

test_that("a check that failed with its package installed keeps its reason", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("detectseparation")
  local_mocked_bindings(
    .stc_separation_status = function(fit) {
      list(status = "unknown",
           reason = "the linear program could not be run: solver failed")
    }
  )
  dat <- count_pair(events = empty_stratum, n = 200L, rows = 2L)
  err <- expect_error(stc(dat$negbinomial), "solver failed")
  expect_false(grepl("Install", conditionMessage(err)))
})

test_that("a profile with no negative binomial fit is not the Poisson one", {
  skip_if_not_installed("MASS")
  dat <- count_pair(n = 200L, rows = 2L)$negbinomial
  # Every fit at a fixed dispersion fails; the Poisson fit does not.
  local_mocked_bindings(
    glm = function(formula, family, ...) {
      if (grepl("Negative Binomial", family$family)) stop("no fit")
      stats::glm(formula, family = family, ...)
    }
  )
  expect_warning(res <- naive(dat),
                 "could not be estimated .*no negative binomial fit")
  expect_identical(res$phi, NA_real_)
  expect_error(stc(dat), "no negative binomial fit")
})

test_that("the benchmark standard errors match the spread of the estimates", {
  skip_on_cran()
  skip_if_not_installed("MASS")

  set.seed(2026)
  phi <- 1.5
  n_ipd <- 300L
  n_agd <- c(250L, 120L)
  E_agd <- c(400, 150)
  x_mean <- c(0.5, -0.3)
  x_ipd <- stats::rnorm(n_ipd)
  e_ipd <- stats::runif(n_ipd, 0.5, 2.5)
  # The comparator's patients: a total is the sum of their counts, each over
  # an equal share of the row's exposure.
  x_agd <- lapply(1:2, function(k) stats::rnorm(n_agd[k], x_mean[k]))
  replicate_once <- function(slope, weights) {
    ipd <- data.frame(trt = "A", x = x_ipd, E = e_ipd)
    ipd$y <- stats::rnbinom(n_ipd, size = phi,
                            mu = e_ipd * exp(0.3 + slope * x_ipd))
    agd <- data.frame(trt = "B", n = n_agd, E = E_agd, x_mean = x_mean,
                      x_sd = 1)
    agd$r <- vapply(1:2, function(k) {
      sum(stats::rnbinom(n_agd[k], size = phi,
                         mu = E_agd[k] / n_agd[k] *
                           exp(0.1 + slope * x_agd[[k]])))
    }, numeric(1))
    build <- function(family) {
      # The rows are weighted by their exposures or by their patients, whose
      # shares differ here (patient exposures 1.6 and 1.25), and both
      # formulas are checked.
      agd_args <- list(agd, "trt", family = family, outcome_r = "r",
                       outcome_E = "E", outcome_n = "n", cov_means = "x_mean",
                       cov_sds = "x_sd", rate_row_weights = weights)
      add_integration(
        combine_data(
          set_ipd(ipd, "trt", "y", "x", family = family, exposure = "E"),
          do.call(set_agd, agd_args)
        ),
        n_int = 64L, x = distr(qnorm, mean = x_mean, sd = x_sd),
        verbose = FALSE
      )
    }
    dat <- build("negbinomial")
    c(naive = unlist(naive(dat)[c("estimate", "se")]),
      stc = unlist(stc(dat)[c("estimate", "se")]),
      poisson.se = stc(build("poisson"))$se)
  }
  # naive() has no covariates, so its patients share a rate here.
  # The ratio of the mean standard error to the spread, whose own standard
  # error over 300 replicates is about 0.04.
  for (weights in c("exposure", "patients")) {
    crude <- replicate(300, replicate_once(slope = 0, weights))
    expect_equal(mean(crude["naive.se", ]) /
                   stats::sd(crude["naive.estimate", ]),
                 1, tolerance = 0.12, info = weights)
    adjusted <- replicate(300, replicate_once(slope = 0.4, weights))
    expect_equal(mean(adjusted["stc.se", ]) /
                   stats::sd(adjusted["stc.estimate", ]), 1, tolerance = 0.12,
                 info = weights)
    # The Poisson standard error misses by far more than that.
    expect_gt(stats::sd(adjusted["stc.estimate", ]),
              1.3 * mean(adjusted["poisson.se", ]))
  }
})

test_that("an intercept-only fit that fails leaves the dispersion unset", {
  skip_if_not_installed("MASS")
  dat <- count_pair(n = 200L, rows = 2L)$negbinomial
  local_mocked_bindings(
    .fit_count_glm = function(formula, data, family) {
      fit <- stats::glm(formula, family = stats::poisson(), data = data)
      list(fit = fit, inv_phi = 0, dispersion = "not_estimated")
    }
  )
  expect_warning(res <- naive(dat), "intercept-only fit did not converge")
  expect_identical(res$phi, NA_real_)
})

test_that("a sensitivity refit keeps the fitted dispersion prior", {
  stored <- function(family, aux) {
    structure(
      list(family = family, model = "spfa", link = "log", engine = "rstan",
           data = list(covariates = "x1"),
           sampling_args = list(chains = 2, iter = 600, warmup = 300),
           model_controls = list(center = TRUE, qr = FALSE),
           priors = list(intercept = prior_normal(0, 10),
                         beta = prior_normal(0, 2.5), aux = aux)),
      class = "mlumr_fit"
    )
  }
  aux <- prior_exponential(2)
  args <- .prior_sensitivity_args(stored("negbinomial", aux),
                                  prior_normal(0, 1), FALSE)
  expect_identical(args$prior_aux, aux)
  # A Poisson refit passes none, which mlumr() would warn about.
  args <- .prior_sensitivity_args(stored("poisson", NULL),
                                  prior_normal(0, 1), FALSE)
  expect_false("prior_aux" %in% names(args))
})

test_that("mlumr fits the negative binomial model", {
  skip_on_cran()

  dat <- nb_data(n = 300L, rows = 2L)
  fit <- suppressWarnings(mlumr(dat, model = "spfa", chains = 2, iter = 1000,
                                warmup = 500, refresh = 0, seed = 2026,
                                verbose = FALSE))
  expect_s3_class(fit, "mlumr_fit")
  expect_identical(fit$family, "negbinomial")
  expect_identical(fit$model_name, "mlumr_poisson_spfa")
  expect_true(all(c("inv_sqrt_phi", "phi") %in% names(fit$draws)))
  # cmdstanr reads the draws back from CSV files, which keep a limited number
  # of significant digits, as few as six, so a draw and a value computed
  # from other draws can differ by about 1e-6. A wrong formula misses by
  # more than 1e-3.
  draw_tol <- 1e-5
  expect_equal(fit$draws$phi, fit$draws$inv_sqrt_phi^-2, tolerance = draw_tol)
  # The counts were drawn with phi = 1.5.
  expect_gt(stats::quantile(fit$draws$phi, 0.975), 1.5)
  expect_lt(stats::quantile(fit$draws$phi, 0.025), 1.5)
  expect_true(is.finite(max(fit$summary$Rhat, na.rm = TRUE)))
  expect_true(all(fit$summary$Rhat < 1.05, na.rm = TRUE))

  # The pointwise term of an aggregate row is the negative binomial with the
  # mean and the variance of the total over its patients.
  sd <- fit$stan_data
  d <- fit$draws[1:25, ]
  for (k in seq_len(sd$n_agd_rows)) {
    X <- matrix(sd$X_int[k, , ], nrow = sd$n_int)
    want <- vapply(seq_len(nrow(d)), function(i) {
      rate <- exp(d$mu_comparator[i] + drop(X %*% d[["beta[1]"]][i]))
      size <- sd$n_agd_patients[k] * d$phi[i] * mean(rate)^2 / mean(rate^2)
      stats::dnbinom(sd$r_agd[k], size = size, mu = sd$E_agd[k] * mean(rate),
                     log = TRUE)
    }, numeric(1))
    expect_equal(d[[sprintf("log_lik_agd[%d]", k)]], want,
                 tolerance = draw_tol)
  }
  want_ipd <- stats::dnbinom(sd$y_ipd[1], size = d$phi,
                             mu = exp(d[["log_lambda_ipd[1]"]]), log = TRUE)
  expect_equal(d[["log_lik_ipd[1]"]], want_ipd, tolerance = draw_tol)

  expect_output(print(fit), "Negative binomial")
  expect_output(print(fit), "inv_sqrt_phi")
  expect_output(summary(fit), "Dispersion")
  expect_output(summary(fit), "Rate Ratios")
  expect_output(prior_summary(fit), "Dispersion \\(inv_sqrt_phi")
  expect_equal(nrow(predict(fit, population = "both")), 4)
  expect_true("RR" %in% marginal_effects(fit)$effect)
  expect_s3_class(suppressWarnings(calculate_loo(fit)), "loo")
  expect_s3_class(plot_prior_posterior(fit, pars = "inv_sqrt_phi"), "ggplot")
})

test_that("the negative binomial model reaches its Poisson limit", {
  skip_on_cran()

  # Poisson counts, where the dispersion sits against its boundary at zero
  # and the size is unbounded.
  args <- list(model = "spfa", chains = 2, iter = 1000, warmup = 500,
               refresh = 0, seed = 2026, verbose = FALSE)
  nb <- suppressWarnings(do.call(
    mlumr, c(list(nb_data(n = 300L, phi = Inf)), args)
  ))
  pois <- suppressWarnings(do.call(
    mlumr, c(list(nb_data("poisson", n = 300L, phi = Inf)), args)
  ))
  expect_true(is.finite(max(nb$summary$Rhat, na.rm = TRUE)))
  expect_true(all(nb$summary$Rhat < 1.05, na.rm = TRUE))
  expect_lt(stats::median(nb$draws$inv_sqrt_phi), 0.25)
  expect_true(all(is.finite(nb$draws$phi)))
  expect_equal(mean(nb$draws$delta_index), mean(pois$draws$delta_index),
               tolerance = 0.03)
  expect_equal(stats::sd(nb$draws$delta_index), stats::sd(pois$draws$delta_index),
               tolerance = 0.25)
})

test_that("a negative binomial fit can be scored against a Poisson fit", {
  skip_on_cran()

  args <- list(model = "spfa", chains = 2, iter = 600, warmup = 300,
               refresh = 0, seed = 2026, verbose = FALSE)
  nb <- suppressWarnings(do.call(mlumr, c(list(nb_data(n = 200L)), args)))
  pois <- suppressWarnings(do.call(
    mlumr, c(list(nb_data("poisson", n = 200L)), args)
  ))
  # The same observations, so the two scores pair row by row. The patients
  # behind each aggregate row are read by the negative binomial only.
  nb_id <- .scoring_identity(nb)
  pois_id <- .scoring_identity(pois)
  expect_identical(attr(nb_id, "family_fields"), "n_agd_patients")
  expect_identical(attr(pois_id, "family_fields"), character(0))
  expect_identical(nb_id[names(pois_id)], pois_id[names(pois_id)])
  utils::capture.output(cmp <- suppressWarnings(
    compare_models(negbinomial = nb, poisson = pois, criterion = "loo")
  ))
  expect_s3_class(cmp, "compare.loo")
  # The counts are overdispersed, and the scores say so.
  elpd <- function(fit) {
    suppressWarnings(calculate_loo(fit))$estimates["elpd_loo", "Estimate"]
  }
  expect_gt(elpd(nb), elpd(pois))
})
