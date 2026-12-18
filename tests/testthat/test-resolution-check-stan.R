# check_resolution() on fitted models: every program and layout runs, the
# log ratio is the change of the aggregate terms on each (checked inside
# the call at every draw), a rotation computed again on the finer points
# would break that, and the reweighted estimates agree with refits at the
# finer points over several seeds.

test_that("every program and layout is checked, on both engines", {
  skip_on_cran()
  skip_if_not_installed("loo")
  surv <- sim_survival_data(n_ipd = 100, n_agd = 100, n_int = 16)
  specs <- list(
    binary = list(dat = .rc_binary(16L), args = list()),
    binary_qr = list(dat = .rc_binary(16L),
                     args = list(qr = TRUE, model = "relaxed")),
    normal = list(dat = .rc_normal(16L), args = list(qr = TRUE)),
    poisson = list(dat = .rc_count("poisson", 16L), args = list()),
    negbinomial = list(dat = .rc_count("negbinomial", 16L),
                       args = list(qr = TRUE)),
    weibull = list(dat = surv, args = list(distribution = "weibull",
                                           qr = TRUE)),
    mspline = list(dat = surv, args = list(distribution = "mspline",
                                           n_knots = 3, qr = TRUE)),
    # Tied comparator times, whose rows mlumr() aggregates by default.
    tied = list(dat = sim_survival_data(n_ipd = 100, n_agd = 100, n_int = 16,
                                        round_agd = 1),
                args = list(distribution = "weibull")),
    subgroup_rows = list(dat = .rc_joint_data(.rc_joint_agd(
      "primary", subgroup_primary = "x1"
    )), args = list()),
    joint_arm = list(dat = .rc_joint_data(), args = list(qr = TRUE)),
    pooled = list(dat = .rc_joint_data(cor = NULL), args = list(),
                  parts = 3L),
    network = list(dat = .sim_several("binomial", "study", n_int = 16L)$data,
                   args = list(model = "spfa", intercepts = "study",
                               center = FALSE)),
    network_normal = list(dat = .sim_several("normal", "study",
                                             n_int = 16L)$data,
                          args = list(model = "spfa", intercepts = "study",
                                      center = FALSE)),
    network_poisson = list(dat = .sim_several("poisson", "study",
                                              n_int = 16L)$data,
                           args = list(model = "spfa", intercepts = "study",
                                       center = FALSE)),
    network_negbinomial = list(dat = .sim_several("negbinomial", "study",
                                                  n_int = 16L)$data,
                               args = list(model = "spfa",
                                           intercepts = "study",
                                           center = FALSE)),
    network_survival = list(dat = .sim_survival_several("three", n_int = 16L),
                            args = list(model = "spfa",
                                        distribution = "weibull")),
    # Rows of the second shape, some of them given as strata.
    strata = list(dat = .sim_strata("binomial", strata = TRUE)$data,
                  args = list(model = "spfa", intercepts = "study",
                              center = FALSE)),
    legacy = list(dat = .rc_joint_strong("primary", subgroup_primary = "x1",
                                         construction = "legacy"),
                  args = list()),
    hierarchical = list(dat = .sim_several("binomial", "hierarchical",
                                           n_int = 16L)$data,
                        args = list(model = "spfa", intercepts = "hierarchical",
                                    qr = TRUE,
                                    prior_het = prior_normal(0, 0.5),
                                    center = FALSE)),
    imputed = list(dat = .several_imputed(ks = 1:2),
                   args = list(model = "spfa", intercepts = "treatment"),
                   parts = 2L)
  )
  engines <- if (cmdstan_is_usable()) c("rstan", "cmdstanr") else "rstan"
  for (nm in names(specs)) {
    for (engine in engines) {
      if (engine == "cmdstanr" && !nm %in% c("binary_qr", "weibull")) next
      fit <- do.call(.rc_fit, c(list(specs[[nm]]$dat, iter = 400L,
                                     engine = engine), specs[[nm]]$args))
      res <- check_resolution(fit)
      label <- paste(nm, engine)
      expect_s3_class(res, "mlumr_resolution")
      expect_true(res$verdict %in% c("within tolerance", "beyond tolerance",
                                     "not assessed"), label = label)
      expect_identical(nrow(res$components), specs[[nm]]$parts %||% 1L,
                       label = label)
      expect_identical(res$n_int_fine, 2L * res$n_int, label = label)
      est <- res$estimands
      expect_true(all(is.finite(est$shift)), label = label)
      # The patients' own population has no integral part (to the digits
      # cmdstanr stores the draws with).
      index <- grepl("Index", est$estimand)
      if (any(index)) {
        expect_lt(max(abs(est$integral[index])), 1e-10, label = label)
      }
    }
  }
})

test_that("a rotation computed again on the finer points would read them", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .rc_fit(.rc_binary(16L), iter = 400L, qr = TRUE)
  fine <- .resolution_fine_data(fit, 32L)
  engine <- .resolution_stan_engine(fit)
  held <- engine$evaluate(fine$stan_data)
  expect_silent(.resolution_check_ratio(fit, held$gq,
                                        held$lp - engine$lp_fitted))
  sd <- fine$stan_data
  layout <- .build_layout(fit$data, model = fit$model)
  drop <- c("Xq_ipd", "Xq_int", "R_inv", "qr", "nB")
  fresh <- .mlumr_qr_design(sd[setdiff(names(sd), drop)], layout, qr = TRUE)
  moved <- engine$evaluate(fresh)
  expect_error(.resolution_check_ratio(fit, moved$gq,
                                       moved$lp - engine$lp_fitted),
               "something other than the aggregate rows reads the points")
})

test_that("a fit without lp__ is refused in the words of the check", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .rc_fit(.rc_binary(16L), iter = 200L)
  fit$draws$lp__ <- NULL
  expect_error(check_resolution(fit),
               paste0("check_resolution\\(\\) cannot check this fit: the fit ",
                      "does not store the log density lp__"),
               class = "mlumr_resolution_refusal")
})

# The reweighted estimate on 32 points against the estimate of a refit on
# 32 points: their difference over its Monte Carlo error.
.rcs_agreement <- function(dat, seed, args = list()) {
  fit <- do.call(.rc_fit, c(list(dat, seed = seed, iter = 1000L,
                                 chains = 4L), args))
  res <- check_resolution(fit)
  ref <- .resolution_refit(fit, res$n_int_fine, list())
  est_ref <- .resolution_estimands(ref, .resolution_watch(ref, list(),
                                                          list()))
  expect_identical(est_ref$labels, res$estimands[c("estimand", "source")])
  se_ref <- apply(est_ref$draws, 2L, .rc_mcse, chain_id = ref$chain_ids)
  e <- res$estimands
  list(z = (e$fine_mean - colMeans(est_ref$draws)) /
         sqrt(e$fine_mcse^2 + se_ref^2),
       shift = e$shift, trusted = all(res$components$trusted))
}

test_that("the reweighted estimates agree with refits at the finer points", {
  skip_on_cran()
  skip_if_not_installed("loo")
  cases <- list(
    binary = list(dat = .rc_binary(16L)),
    normal = list(dat = .rc_normal(16L)),
    poisson = list(dat = .rc_count("poisson", 16L)),
    negbinomial = list(dat = .rc_count("negbinomial", 16L)),
    weibull = list(dat = sim_survival_data(n_ipd = 150, n_agd = 150,
                                           n_int = 16),
                   args = list(distribution = "weibull")),
    # At 8 points the subgroup rows move by about 0.6 posterior SD.
    subgroup_rows = list(dat = .rc_joint_strong("primary",
                                                subgroup_primary = "x1")),
    # The legacy construction builds the cells less accurately, so the joint
    # arm moves by about 0.28 posterior SD between 8 and 16 points.
    joint_arm = list(dat = .rc_joint_strong("joint", construction = "legacy"))
  )
  for (nm in names(cases)) {
    for (seed in c(2026L, 2027L)) {
      a <- .rcs_agreement(cases[[nm]]$dat, seed, cases[[nm]]$args %||% list())
      expect_true(a$trusted, label = paste(nm, seed, "weights trusted"))
      expect_lt(max(abs(a$z)), 4, label = paste(nm, seed, "largest |z|"))
    }
  }
})

test_that("plainly too few points are beyond tolerance and the default within", {
  skip_on_cran()
  skip_if_not_installed("loo")
  for (seed in c(2026L, 2027L)) {
    coarse <- check_resolution(.rc_fit(.rc_coarse(8L), seed = seed,
                                       iter = 1000L, chains = 4L))
    expect_identical(coarse$verdict, "beyond tolerance")
    default <- check_resolution(.rc_fit(.rc_coarse(256L), seed = seed,
                                        iter = 1000L, chains = 4L))
    expect_identical(default$verdict, "within tolerance")
  }
  # With a large aggregate arm the posterior moves too far at 16 points to
  # be reweighted: not assessed, which asks for a refit.
  far <- check_resolution(.rc_fit(.rc_coarse(8L, n_agd = 2000), iter = 1000L,
                                  chains = 4L))
  expect_identical(far$verdict, "not assessed")
  expect_false(all(far$components$trusted))
})

test_that("refit = TRUE refits until the check passes, under the cap", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .rc_fit(.rc_coarse(8L), iter = 1000L, chains = 4L)
  res <- check_resolution(fit, refit = TRUE, max_n_int = 256)
  h <- res$history
  expect_identical(h$n_int[1:2], c(8L, 16L))
  expect_identical(h$n_int, as.integer(8 * 2^(seq_len(nrow(h)) - 1L)))
  expect_identical(res$fit$data$n_int, h$n_int[nrow(h)])
  expect_true(identical(res$verdict, "within tolerance") || res$capped)
  expect_lte(res$fit$data$n_int, 256L)
  capped <- check_resolution(fit, refit = TRUE, max_n_int = 8)
  expect_true(capped$capped)
  expect_identical(capped$fit$data$n_int, 8L)
  expect_identical(nrow(capped$history), 1L)
})

test_that("a survival median not reached is not assessed and the rest judged", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # On a prediction grid that ends before the median, every median draw is
  # undefined.
  fit <- .rc_fit(sim_survival_data(n_ipd = 100, n_agd = 100, n_int = 16),
                 iter = 400L, distribution = "weibull",
                 pred_times = c(0.05, 0.1, 0.2, 0.3))
  res <- check_resolution(fit, predictions = list(type = "median"))
  est <- res$estimands
  median <- est$source == "predict"
  expect_true(all(est$verdict[median] == "not assessed"))
  expect_true(all(startsWith(est$reason[median], "undefined at")))
  expect_true(all(est$undefined[median] > 0L))
  expect_true(all(est$verdict[!median] != "not assessed" |
                    est$reason[!median] != ""))
  expect_true(all(is.finite(est$shift[!median])))
  expect_match(res$advice, "not finite at some draws")
})
