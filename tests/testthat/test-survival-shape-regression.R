# Survival shape regression (`aux_regression`): the interface and its
# refusals, the Stan data, the priors, print(), and the R mirrors of the
# readers against the program's generated quantities on the same draws.
# Parameter draws are random and the generated quantities come from
# rstan::gqs() (helper-several-estimands.R); nothing is sampled.

.reg_three <- function() .sim_survival_several("three")
# The numbers of a draws table, without its label columns.
.reg_num <- function(x) {
  x <- as.data.frame(x)
  unname(as.matrix(x[vapply(x, is.numeric, logical(1))]))
}

test_that("aux_regression is refused where it has no meaning", {
  dat <- .reg_three()
  refuse <- function(..., msg) {
    expect_error(.surv_several_fit(dat, ...), msg)
  }
  refuse(aux_regression = ~ .trt, msg = "cannot hold `.trt`")
  refuse(aux_regression = ~ 1, msg = "names no covariate")
  refuse(aux_regression = ~ x1:x2, msg = "main effects only")
  refuse(aux_regression = ~ age, msg = "only covariates of the model")
  refuse(aux_regression = y ~ x1, msg = "one-sided formula")
  refuse(distribution = "exponential", aux_regression = ~ x1,
         msg = "has no shape parameter")
  refuse(distribution = "mspline", aux_regression = ~ x1,
         knots = list(S1 = list(internal = 1, boundary = c(0, 9)),
                      S2 = list(internal = 1, boundary = c(0, 9))),
         msg = "one set of knots")
  refuse(aux_regression = ~ x1, prior_aux_reg = prior_exponential(1),
         msg = "does not support exponential")
  # Constant over the patients, the covariate varies only over the points
  # of the reconstructed arms: not established, so the fit warns and stores
  # the verdict.
  flat <- dat
  flat$ipd$data$x2 <- 1
  fit <- .surv_several_fit(flat, aux_regression = ~ x2)
  expect_true(is.na(fit$shape_identification$identified))
  expect_match(fit$shape_identification$reason,
               "only over the integration points of reconstructed arms")
  expect_error(naive(dat, aux_regression = ~ x1), "fits no covariates")
  expect_error(stc(dat, aux_regression = ~ .study, n_boot = 0),
               "cannot hold `.study`")
})

test_that("a prior of the shape regression given where it is not read warns", {
  dat <- .reg_three()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                        .package = "mlumr")
  quiet <- function(...) suppressMessages(.several_fit(dat, model = "spfa", ...))
  expect_warning(quiet(prior_aux_reg = prior_normal(0, 2)),
                 "`aux_regression` is not given")
  expect_warning(quiet(distribution = "mspline", n_knots = 3,
                       aux_regression = ~ x1,
                       prior_aux_reg = prior_normal(0, 2)),
                 "takes `prior_aux_reg_smooth`")
  expect_warning(quiet(aux_regression = ~ x1,
                       prior_aux_reg_smooth = prior_normal(0, 2)),
                 "takes `prior_aux_reg`")
})

test_that("the Stan data carry the shape regression, empty without one", {
  dat <- .reg_three()
  plain <- .surv_several_fit(dat)$sent
  expect_identical(plain$n_aux_cov, 0L)
  expect_length(plain$aux_cov, 0L)
  sent <- .surv_several_fit(dat, aux_regression = ~ x2 + x1,
                            prior_aux_reg = prior_normal(0.5, 2))$sent
  expect_identical(as.integer(sent$aux_cov), c(2L, 1L))
  expect_equal(as.numeric(sent$aux_cov_sd),
               c(stats::sd(dat$ipd$data$x2), stats::sd(dat$ipd$data$x1)))
  expect_equal(c(sent$prior_aux_reg_location, sent$prior_aux_reg_scale,
                 sent$prior_aux_reg_dist), c(0.5, 2, 0))
  # A flexible baseline: one set of knots for every group, with a message.
  local({
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                          .package = "mlumr")
    expect_message(
      suppressWarnings(mlumr(dat, model = "spfa", distribution = "mspline",
                             n_knots = 3, aux_regression = ~ x1, chains = 1,
                             iter = 2, warmup = 1, seed = 2026, refresh = 0)),
      "one set of knots"
    )
  })
  fx <- .surv_several_fit(dat, distribution = "mspline", n_knots = 3,
                          aux_regression = ~ x1)$sent
  for (g in 2:fx$n_aux_group) {
    expect_identical(fx$pred_basis_group[g, , ], fx$pred_basis_group[1, , ])
  }
  expect_identical(fx$prior_aux_reg_smooth_scale, 1)
})

test_that("prior_summary(), print() and the refit replay show the regression", {
  dat <- .reg_three()
  fit <- .reg_draws(.surv_several_fit(dat, aux_regression = ~ x1))
  out <- paste(capture.output(prior_summary(fit)), collapse = "\n")
  expect_match(out, "Shape regression coefficients")
  expect_match(out, "x1: IPD SD")
  printed <- paste(capture.output(print(fit)), collapse = "\n")
  expect_match(printed, "Shape regression: ~x1")
  args <- mlumr:::.refit_args(fit, verbose = FALSE)
  expect_identical(args$aux_regression, ~ x1)
  expect_identical(args$prior_aux_reg, fit$priors$aux_reg)
  plain <- mlumr:::.refit_args(.surv_several_fit(dat), verbose = FALSE)
  expect_false("aux_regression" %in% names(plain))
})

test_that("the R mirror of a population's curves equals the program's", {
  for (distribution in c("weibull", "gengamma", "lognormal", "mspline")) {
    dat <- .reg_three()
    fit <- .reg_draws(.surv_several_fit(
      dat, distribution = distribution, n_knots = 3,
      aux_regression = if (distribution == "mspline") ~ x1 + x2 else ~ x1
    ))
    rows <- dat$ipd$data[, c("x1", "x2")]
    for (type in c("survival", "hazard")) {
      program <- predict(fit, population = "S1", type = type, summary = FALSE)
      mirror <- predict(fit, newdata = rows, type = type, summary = FALSE)
      expect_equal(.reg_num(mirror), .reg_num(program),
                   tolerance = 1e-8, info = paste(distribution, type))
    }
    rmst_p <- predict(fit, population = "S1", type = "rmst", summary = FALSE)
    rmst_m <- predict(fit, newdata = rows, type = "rmst", summary = FALSE)
    expect_equal(.reg_num(rmst_m), .reg_num(rmst_p),
                 tolerance = 1e-6, info = distribution)
  }
})

test_that("the scalar effect under shape regression is read at a time", {
  dat <- .reg_three()
  fit <- .reg_draws(.surv_several_fit(dat, aux_by = "none",
                                      aux_regression = ~ x1))
  t1 <- fit$stan_data$pred_times[1]
  me <- marginal_effects(fit, population = "S1", effect = "hr", at_time = t1)
  expect_true(all(me$at_time == t1))
  rows <- dat$ipd$data[, c("x1", "x2")]
  mirror <- marginal_effects(fit, newdata = rows, effect = "hr",
                             at_time = t1, summary = FALSE)
  program <- marginal_effects(fit, population = "S1", effect = "hr",
                              at_time = t1, summary = FALSE)
  expect_equal(.reg_num(mirror), .reg_num(program),
               tolerance = 1e-8)
  aft <- .reg_draws(.surv_several_fit(dat, aux_by = "none",
                                      distribution = "weibull-aft",
                                      aux_regression = ~ x1))
  expect_identical(mlumr:::.network_surv_label(aft), "TR")
})

test_that("one shape that depends on covariates keeps the time ratio", {
  dat <- .reg_three()
  rows <- data.frame(x1 = c(-1, 0.2, 1.4), x2 = c(0, 1, 1))
  # The curves of one draw at the times `scale * t`, each profile with its
  # own shape.
  curves <- function(fit, newdata, scale = 1) {
    fit$stan_data$pred_times <- fit$stan_data$pred_times * scale
    fit$pred_times <- fit$pred_times * scale
    p <- as.data.frame(predict(fit, newdata = newdata, type = "survival",
                               summary = FALSE))
    split(p[[length(p)]], p$treatment)
  }
  is_rescaled <- function(fit, newdata, tr) {
    k <- which(names(tr) == names(tr)[[1L]])[[1L]]
    ratio <- as.numeric(tr[[k]])
    list(a = curves(fit, newdata), b = curves(fit, newdata, 1 / ratio))
  }
  for (distribution in c("weibull-aft", "loglogistic", "gengamma")) {
    fit <- .reg_draws(.surv_several_fit(dat, aux_by = "none",
                                        distribution = distribution,
                                        aux_regression = ~ x1), n_draws = 1L)
    tr <- marginal_effects(fit, newdata = rows, effect = "tr",
                           summary = FALSE)
    lab <- marginal_effects(fit, newdata = rows, effect = "tr")
    expect_identical(unique(lab$effect), "TR")
    for (k in seq_len(nrow(lab))) {
      got <- is_rescaled(fit, rows, tr[k])
      expect_equal(got$a[[lab$treatment_a[[k]]]], got$b[[lab$treatment_b[[k]]]],
                   tolerance = 1e-8, info = paste(distribution, k))
    }
    # Different shapes by study leave no time ratio, regression or not.
    by_study <- .surv_several_fit(dat, aux_by = ".study",
                                  distribution = distribution,
                                  aux_regression = ~ x1)
    expect_identical(.network_surv_label(by_study), "EXP_DELTA_ETA")
    # Relaxed slopes: one time ratio at a profile, none in a population.
    relaxed <- .reg_draws(.surv_several_fit(
      dat, model = "relaxed", aux_by = "none", distribution = distribution,
      aux_regression = ~ x1
    ), n_draws = 1L)
    expect_error(marginal_effects(relaxed, newdata = rows, effect = "tr"),
                 "the covariate term does not cancel")
    ce <- conditional_effects(relaxed, newdata = rows[2L, ], effect = "tr")
    expect_identical(unique(ce$effect), "TR")
    for (k in seq_len(nrow(ce))) {
      got <- is_rescaled(relaxed, rows[2L, ], list(x = ce$mean[[k]]))
      expect_equal(got$a[[ce$treatment_a[[k]]]], got$b[[ce$treatment_b[[k]]]],
                   tolerance = 1e-8, info = paste(distribution, k))
    }
  }
})

test_that("the hazard ratio at one profile is constant under one shape", {
  dat <- .reg_three()
  fit <- .reg_draws(.surv_several_fit(dat, aux_by = "none",
                                      aux_regression = ~ x1))
  row <- data.frame(x1 = 0.4, x2 = 1)
  start <- conditional_effects(fit, newdata = row, effect = "hr",
                               summary = FALSE)
  for (t in fit$stan_data$pred_times[1:3]) {
    at <- conditional_effects(fit, newdata = row, effect = "hr", at_time = t,
                              summary = FALSE)
    expect_equal(.reg_num(at), .reg_num(start), tolerance = 1e-8)
  }
  # In a population the profiles' shapes differ: it needs a time.
  expect_error(marginal_effects(fit, newdata = rbind(row, row + 1),
                                effect = "hr"), "at_time")
})

test_that("the curves averaged over studies use each point's shape", {
  dat <- .sim_survival_several("replicated")
  fit <- .reg_draws(.surv_several_fit(
    dat, aux_by = ".trt", aux_regression = ~ x1,
    intercepts = "hierarchical", prior_het = prior_normal(0, 0.5)
  ), n_draws = 3L)
  # With a between-study SD near zero the averaged curves are the typical
  # study's, point by point.
  fit$draws[["tau[1]"]] <- 1e-7
  rows <- dat$ipd$data[, c("x1", "x2")]
  typical <- predict(fit, newdata = rows, type = "survival",
                     study_effect = "typical", summary = FALSE)
  mean <- predict(fit, newdata = rows, type = "survival",
                  study_effect = "mean", summary = FALSE)
  expect_equal(.reg_num(mean), .reg_num(typical),
               tolerance = 1e-6)
  # Treatment A's averaged curve against the Weibull written out, each
  # patient with its own shape.
  d <- fit$draws
  sd <- fit$stan_data
  x <- sweep(as.matrix(rows), 2L, sd$cov_center)
  g <- sd$aux_group_of_mu[which(sd$trt_of_mu == 1L)[1L]]
  times <- sd$pred_times
  eta <- d[["mu_0[1]"]] + cbind(d[["beta[1,1]"]], d[["beta[1,2]"]]) %*% t(x)
  aux <- d[[sprintf("aux_raw[1,%d]", g)]] *
    exp(outer(d[["beta_aux[1]"]], x[, 1L]))
  want <- sapply(times, function(t) rowMeans(exp(-exp(aux * log(t) + eta))))
  got <- mean[mean$treatment == "A", sprintf("t_%.15g", times)]
  expect_equal(unname(as.matrix(got)), unname(want), tolerance = 1e-6)
})

test_that("two-treatment readers take the shape at each profile", {
  two <- .sim_survival_several("two")
  fit <- .reg_draws(.surv_several_fit(two, aux_by = "none",
                                      aux_regression = ~ x1))
  rows <- two$ipd$data[, c("x1", "x2")]
  draws <- fit$draws
  # predict() over the index patients equals the program's index cells.
  mirror <- predict(fit, newdata = rows, type = "survival", summary = FALSE)
  times <- fit$pred_times
  program <- as.matrix(draws[, sprintf("surv_index_index[%d]",
                                       seq_along(times))])
  index <- mirror[mirror$treatment == "A", sprintf("t_%.15g", times)]
  expect_equal(unname(as.matrix(index)), unname(program), tolerance = 1e-8)
  # The marginal hazard ratio is read at the time given.
  me <- marginal_effects(fit, population = "index", effect = "hr",
                         at_time = times[1])
  expect_equal(unique(me$at_time), times[1])
  # A conditional curve at one profile, against the formula.
  x <- data.frame(x1 = 0.7, x2 = 1)
  cp <- conditional_predict(fit, newdata = x, type = "survival",
                            summary = FALSE)
  z <- 0.7 - fit$stan_data$cov_center[1]
  eta <- draws$mu_index + draws[["beta[1]"]] * z +
    draws[["beta[2]"]] * (1 - fit$stan_data$cov_center[2])
  aux <- draws$aux_val * exp(draws[["beta_aux[1]"]] * z)
  want <- exp(-exp(aux * log(times[3]) + eta))
  got <- cp[cp$treatment == unique(cp$treatment)[1], sprintf("t_%.15g",
                                                             times[3])]
  expect_equal(got, want, tolerance = 1e-10)
})

test_that("the likelihood engine's shape regression is flexsurv's anc model", {
  skip_if_not_installed("flexsurv")
  withr::local_seed(2026)
  n <- 300
  # The comparison is at a centered covariate: flexsurvreg() itself stops
  # short of its maximum with an uncentered one for the gamma and the
  # lognormal. The engine centers its covariates whatever they are (the
  # test after this one), as mlumr() does.
  x <- stats::rnorm(n)
  t <- stats::rweibull(n, 1.3 * exp(0.2 * x), exp(1 + 0.1 * x))
  cens <- stats::rexp(n, 0.05)
  d <- data.frame(.time = pmin(t, cens), .status = as.integer(t <= cens),
                  .start_time = 0, .delay_time = 0, x = x)
  for (dist in c("weibull", "llogis", "gamma", "lnorm")) {
    model <- mlumr:::.surv_model_parametric(dist)
    fit <- mlumr:::.surv_ml_fit_anc(d, cbind(x = d$x), model, 1L)
    anc <- flexsurv::flexsurv.dists[[dist]]$pars[model$anc]
    fs <- suppressWarnings(flexsurv::flexsurvreg(
      survival::Surv(.time, .status) ~ x, data = d, dist = dist,
      anc = stats::setNames(list(~ x), anc)
    ))
    expect_equal(fit$loglik, fs$loglik, tolerance = 1e-6, info = dist)
    expect_equal(fit$anc$coef[1, 1],
                 unname(stats::coef(fs)[paste0(anc, "(x)")]),
                 tolerance = 1e-3, info = dist)
  }
  # The generalized gamma: its sigma regression is flexsurv's. At flexsurv's
  # estimates, with no regression on k, the likelihoods agree.
  model <- mlumr:::.surv_model_parametric("gengamma")
  fs <- suppressWarnings(flexsurv::flexsurvreg(
    survival::Surv(.time, .status) ~ x, data = d, dist = "gengamma",
    anc = list(sigma = ~ x)
  ))
  fit <- mlumr:::.surv_ml_fit_anc(d, cbind(x = d$x), model, 1L)
  est <- stats::coef(fs)
  sd_x <- stats::sd(d$x)
  theta <- c(est[["mu"]] + est[["x"]] * mean(d$x),
             est[["sigma"]] + est[["sigma(x)"]] * mean(d$x), est[["Q"]],
             est[["x"]] * sd_x, est[["sigma(x)"]] * sd_x, 0)
  expect_equal(-fit$negloglik(theta), fs$loglik, tolerance = 1e-8)
  # The Gompertz shape and Q are mlumr()'s: a factor on the shape, and log k
  # linear for Q = 1 / sqrt(k), checked against the density written out.
  gomp <- mlumr:::.surv_model_parametric("gompertz")
  fit <- mlumr:::.surv_ml_fit_anc(d, cbind(x = d$x), gomp, 1L)
  # The shapes are those at the covariate center, times the regression.
  z <- d$x - fit$anc$center
  shape <- fit$model$natural_base(fit$base)[["shape"]] *
    exp(fit$anc$coef[1, 1] * z)
  rate <- exp(fit$base[2] + fit$beta * d$x)
  ll <- ifelse(d$.status == 1,
               flexsurv::dgompertz(d$.time, shape, rate, log = TRUE),
               flexsurv::pgompertz(d$.time, shape, rate, lower.tail = FALSE,
                                   log.p = TRUE))
  expect_equal(fit$loglik, sum(ll), tolerance = 1e-8)
  gg <- mlumr:::.surv_ml_fit_anc(d, cbind(x = d$x), model, 1L)
  z <- d$x - gg$anc$center
  q <- gg$model$natural_base(gg$base)[["Q"]] * exp(-gg$anc$coef[1, 2] * z / 2)
  sigma <- gg$model$natural_base(gg$base)[["sigma"]] *
    exp(gg$anc$coef[1, 1] * z)
  ll <- ifelse(d$.status == 1,
               flexsurv::dgengamma(d$.time, gg$base[1] + gg$beta * d$x, sigma, q,
                                   log = TRUE),
               flexsurv::pgengamma(d$.time, gg$base[1] + gg$beta * d$x, sigma, q,
                                   lower.tail = FALSE, log.p = TRUE))
  expect_equal(gg$loglik, sum(ll), tolerance = 1e-8)
})

test_that("stc() fits the shape regression of every model mlumr() runs", {
  skip_if_not_installed("flexsurv")
  two <- .sim_survival_several("two")
  for (distribution in c("weibull", "gompertz", "gengamma", "pexp")) {
    for (aux_by in c(".study", "none")) {
      res <- suppressWarnings(stc(two, distribution = distribution,
                                  aux_by = aux_by, aux_regression = ~ x1,
                                  n_boot = 0, n_knots = 3))
      expect_true(is.finite(res$rmst_diff),
                  info = paste(distribution, aux_by))
      expect_identical(res$aux_regression, "x1")
      expect_true(all(is.finite(res$aux_reg_coef)))
    }
  }
  three <- .reg_three()
  for (aux_by in c(".trt", "none")) {
    res <- suppressWarnings(stc(three, distribution = "weibull",
                                aux_by = aux_by, aux_regression = ~ x1,
                                n_boot = 0, population = "S2",
                                at_time = 0.5))
    # The contrasts the data inform (the others are not estimable).
    observed <- grepl("S1 (A) vs S2 (B)", res$variable, fixed = TRUE)
    expect_true(all(is.finite(res$estimate[observed])), info = aux_by)
    expect_true(all(res$at_time[res$effect == "HR"] > 0), info = aux_by)
  }
})

test_that("the engine centers its covariates, so a shift of them changes nothing", {
  withr::local_seed(2026)
  n <- 200
  x <- stats::rnorm(n)
  t <- stats::rweibull(n, 1.3 * exp(0.2 * x), exp(1 + 0.1 * x))
  cens <- stats::rexp(n, 0.05)
  d <- data.frame(.time = pmin(t, cens), .status = as.integer(t <= cens),
                  .start_time = 0, .delay_time = 0)
  for (dist in c("gamma", "lnorm")) {
    model <- mlumr:::.surv_model_parametric(dist)
    a <- mlumr:::.surv_ml_fit_anc(d, cbind(x = x), model, 1L)
    b <- mlumr:::.surv_ml_fit_anc(d, cbind(x = x + 60), model, 1L)
    expect_equal(b$loglik, a$loglik, tolerance = 1e-8, info = dist)
    expect_equal(b$anc$coef, a$anc$coef, tolerance = 1e-5, info = dist)
    expect_equal(b$beta, a$beta, tolerance = 1e-5, info = dist)
  }
})

# Survival rows with every censoring status and delayed entry, for the
# gradient of the flexible shape regression.
.reg_mixed_rows <- function(n, seed) {
  withr::local_seed(seed)
  x <- cbind(x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1, 0.4))
  t <- stats::rweibull(n, 1.2 * exp(0.3 * x[, 1]), 3)
  status <- sample(0:3, n, replace = TRUE, prob = c(0.3, 0.4, 0.1, 0.2))
  start <- ifelse(status == 3L, 0.5 * t, 0)
  delay <- ifelse(stats::runif(n) < 0.3, 0.4 * ifelse(status == 3L, start, t), 0)
  list(obs = data.frame(.time = t, .status = status, .start_time = start,
                        .delay_time = delay), X = x)
}

test_that("the flexible shape regression's gradient and curvature are its derivatives", {
  a <- .reg_mixed_rows(80, 2026)
  b <- .reg_mixed_rows(40, 2027)
  times <- c(a$obs$.time, b$obs$.time)
  events <- c(a$obs$.time[a$obs$.status == 1], b$obs$.time[b$obs$.status == 1])
  for (degree in c(3L, 0L)) {
    spec <- mlumr:::.build_mspline_basis(
      mlumr:::.knots_from_times(times, events, 3L), degree
    )
    model <- mlumr:::.surv_model_spline(spec, 0.6)
    X_int <- cbind(x1 = stats::qnorm(seq(0.05, 0.95, length.out = 8)),
                   x2 = rep(0:1, 4))
    fits <- list(
      one = mlumr:::.surv_ml_fit_anc(a$obs, a$X, model, 1:2, aux_sd = 0.7,
                                     aux_scale = c(1, 0.5)),
      shared = mlumr:::.surv_ml_fit_anc(a$obs, a$X, model, 1:2,
                                        obs_b = b$obs, X_int = X_int,
                                        aux_sd = 0.7, aux_scale = c(1, 0.5))
    )
    for (nm in names(fits)) {
      fit <- fits[[nm]]
      withr::local_seed(2026)
      theta <- fit$par + stats::rnorm(length(fit$par), sd = 0.3)
      numeric_grad <- vapply(seq_along(theta), function(j) {
        h <- 1e-5
        (fit$negloglik(replace(theta, j, theta[j] + h)) -
           fit$negloglik(replace(theta, j, theta[j] - h))) / (2 * h)
      }, numeric(1))
      expect_equal(fit$gradient(theta), numeric_grad, tolerance = 1e-6,
                   info = paste(degree, nm))
      # And its curvature, against central differences of the gradient.
      numeric_hess <- vapply(seq_along(theta), function(j) {
        h <- 1e-6
        (fit$gradient(replace(theta, j, theta[j] + h)) -
           fit$gradient(replace(theta, j, theta[j] - h))) / (2 * h)
      }, numeric(length(theta)))
      expect_equal(fit$hessian(theta), numeric_hess, tolerance = 1e-6,
                   info = paste(degree, nm))
    }
  }
})

test_that("stc() chooses the shape smoothing like the baseline's, on mlumr()'s scale", {
  two <- .sim_survival_several("two")
  ipd <- two$ipd$data
  pseudo <- two$agd$pseudo_ipd
  spec <- mlumr:::.shared_basis(two, ipd, pseudo, NULL, 3L, 3L)
  model <- mlumr:::.surv_model_spline(spec, 0.5)
  X <- as.matrix(ipd[, c("x1", "x2")])
  X_int <- matrix(two$integration_points[1L, , ], ncol = 2L)
  scale <- stats::sd(ipd$x1)
  fit <- mlumr:::.stc_anc_fit(ipd, X, model, 1L, scale, obs_b = pseudo,
                              X_int = X_int)
  # The random walk is per IPD SD of the covariate, as mlumr()'s prior is,
  # not per SD of the shared fit's rows.
  expect_equal(fit$anc$spread, scale)
  # The SD is where the Laplace approximation to its posterior peaks.
  log_post <- function(sd) {
    f <- mlumr:::.surv_ml_fit_anc(ipd, X, model, 1L, obs_b = pseudo,
                                  X_int = X_int, aux_sd = sd,
                                  aux_scale = scale)
    h <- stats::optimHess(f$par, f$negloglik, f$gradient)
    f$loglik - f$penalty - sum(log(diag(chol((h + t(h)) / 2)))) - sd^2 / 2
  }
  chosen <- fit$anc$aux_sd
  at <- log_post(chosen)
  expect_gte(at + 1e-6, log_post(chosen * 1.5))
  if (chosen > 0.011) expect_gte(at + 1e-6, log_post(chosen / 1.5))
  res <- suppressWarnings(stc(two, distribution = "mspline", aux_by = "none",
                              aux_regression = ~ x1, n_boot = 0,
                              n_knots = 3))
  # stc() reports the SD it chose; the baseline's own smoothing is chosen
  # first, so it need not be the one above.
  expect_true(is.finite(res$aux_reg_sd) && res$aux_reg_sd > 0)
})

# Two-treatment survival data whose one covariate has the name `nm`, which
# need not be syntactic.
.reg_named <- function(nm, seed = 2026) {
  withr::local_seed(seed)
  arm <- function(trt, shift) {
    d <- data.frame(trt = trt, x = stats::rnorm(80, shift))
    d$time <- stats::rweibull(80, 1.2 * exp(0.3 * d$x), 3)
    d$status <- stats::rbinom(80, 1, 0.8)
    names(d)[2] <- nm
    d
  }
  ipd <- arm("A", 0)
  agd <- arm("B", 0.3)
  agd[[paste0(nm, "_mean")]] <- mean(agd[[nm]])
  agd[[paste0(nm, "_sd")]] <- stats::sd(agd[[nm]])
  dat <- combine_data(
    set_ipd(ipd, "trt", covariates = nm, family = "survival", time = "time",
            status = "status"),
    set_agd_surv(agd, "trt", time = "time", status = "status",
                 cov_means = paste0(nm, "_mean"), cov_sds = paste0(nm, "_sd"))
  )
  spec <- eval(bquote(distr(stats::qnorm,
                            mean = .(as.name(paste0(nm, "_mean"))),
                            sd = .(as.name(paste0(nm, "_sd"))))))
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = 8L, verbose = FALSE), stats::setNames(list(spec), nm)
  )))
}

test_that("a covariate whose name needs backticks can carry the shape", {
  for (nm in c("x one", "x:y", "x+y")) {
    dat <- .reg_named(nm)
    form <- stats::as.formula(paste0("~ `", nm, "`"))
    # One main effect, not an interaction or two terms.
    sent <- .surv_several_fit(dat, aux_regression = form)$sent
    expect_identical(as.integer(sent$aux_cov), 1L, info = nm)
    expect_equal(as.numeric(sent$aux_cov_sd), stats::sd(dat$ipd$data[[nm]]),
                 info = nm)
    res <- suppressWarnings(stc(dat, distribution = "weibull",
                                aux_regression = form, n_boot = 0))
    expect_identical(res$aux_regression, nm)
    expect_true(all(is.finite(res$aux_reg_coef)), info = nm)
  }
  dat <- .reg_named("x one")
  expect_error(.surv_several_fit(dat, aux_regression = ~ I(`x one`^2)),
               "`I\\(`x one`\\^2\\)` is not one of")
  expect_error(.surv_several_fit(dat, aux_regression = ~ log(`x one`)),
               "only covariates of the model")
})

# The tail of a standardized Weibull hazard under shape regression, where
# every profile's survival underflows: log t = 709 and two profiles at
# centered x1 = `z`, with log hazards and log cumulative hazards written out,
# and the exact standardized hazard formed in log space, each survival taken
# relative to the one with the smallest cumulative hazard.
.reg_tail <- function(z, beta1, a0, baux) {
  lt <- 709
  eta <- beta1 * z
  aux <- a0 * exp(baux * z)
  log_cumhaz <- aux * lt + eta
  log_haz <- log(aux) + (aux - 1) * lt + eta
  low <- min(log_cumhaz)
  rel <- ifelse(log_cumhaz == low, 0,
                -exp(log_cumhaz + log(-expm1(low - log_cumhaz))))
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  list(t = exp(lt), z = z, beta1 = beta1, a0 = a0, baux = baux,
       exact = lse(log_haz + rel) - lse(rel))
}
# A: the lower predictor has the larger cumulative hazard. B: the profile
# with the smaller cumulative hazard has the larger hazard.
.reg_tail_cases <- list(
  A = .reg_tail(c(-5, 5), 1, 5, -0.3),
  B = .reg_tail(c(-1, 1), 319.2, sqrt(2.2), -0.5 * log(2 / 1.1))
)

test_that("a standardized hazard deep in the tail follows the last survival", {
  two <- .sim_survival_several("two")
  fit <- .reg_draws(.surv_several_fit(two, aux_by = "none",
                                      aux_regression = ~ x1), n_draws = 1L)
  cc <- fit$stan_data$cov_center
  for (nm in names(.reg_tail_cases)) {
    s <- .reg_tail_cases[[nm]]
    f <- fit
    f$draws$mu_index <- 0
    f$draws[["beta[1]"]] <- s$beta1
    f$draws[["beta[2]"]] <- 0
    f$draws$aux_val <- s$a0
    f$draws[["beta_aux[1]"]] <- s$baux
    nd <- data.frame(x1 = unname(cc[1]) + s$z, x2 = unname(cc[2]))
    got <- mlumr:::.standardize_target_survival_log_h(f, nd, s$t)$index[1, 1]
    expect_equal(got, s$exact, tolerance = 1e-10, info = nm)
  }
  # The readers for several treatments.
  three <- .reg_three()
  net <- .reg_draws(.surv_several_fit(three, aux_by = "none",
                                      aux_regression = ~ x1), n_draws = 1L)
  net$stan_data$pred_times <- .reg_tail_cases$A$t
  for (nm in names(.reg_tail_cases)) {
    s <- .reg_tail_cases[[nm]]
    n <- net
    n$draws[["aux_raw[1,1]"]] <- s$a0
    n$draws[["beta_aux[1]"]] <- s$baux
    rows <- list(x = cbind(s$z, 0), w = c(0.5, 0.5))
    got <- mlumr:::.surv_rows_estimands(n, 0, cbind(s$beta1, 0), 1L,
                                        rows)$log_h[1, 1]
    expect_equal(got, s$exact, tolerance = 1e-10, info = paste("network", nm))
  }
})

test_that("the program's standardized hazard deep in the tail follows the last survival", {
  two <- .sim_survival_several("two")
  sd <- .surv_several_fit(two, aux_by = "none", aux_regression = ~ x1)$sent
  # Two patients at the two profiles, one prediction time deep in the tail.
  keep <- 1:2
  for (f in c("ipd_time", "ipd_start_time", "ipd_delay_time", "ipd_status",
              "mu_ipd", "pop_ipd")) {
    sd[[f]] <- as.array(sd[[f]][keep])
  }
  sd$n_ipd <- 2L
  for (nm in names(.reg_tail_cases)) {
    s <- .reg_tail_cases[[nm]]
    d <- sd
    d$X_ipd <- cbind(s$z, 0)
    d$Xq_ipd <- cbind(1, 0, s$z, 0)
    d$pred_times <- as.array(s$t)
    d$n_pred_times <- 1L
    draws <- matrix(c(0, 0, s$beta1, 0, s$a0, s$baux), 1L,
                    dimnames = list(NULL, c(sprintf("beta_tilde[%d]", 1:4),
                                            "aux_raw[1,1]", "beta_aux[1]")))
    utils::capture.output(
      gq <- rstan::gqs(stanmodels[["mlumr_survival"]], data = d, draws = draws)
    )
    got <- unname(log(as.matrix(gq)[1L, "haz_pop[1,1,1]"]))
    expect_equal(got, s$exact, tolerance = 1e-10, info = nm)
  }
})

# The hazard ratio time contract under a shape regression: the shape varies
# with the covariates, so the marginal hazards of two arms are not
# proportional in any population, even with one shared shape (aux_by =
# "none"), and the hazard ratio has no default time.
.reg_hr_why <- "shape regression.*not proportional in any population"
.reg_hr_todo <- "effect = \"chr\""

test_that("a shape regression gives the marginal hazard ratio no default time", {
  two <- .sim_survival_several("two")
  for (distribution in c("weibull", "gompertz")) {
    fit <- .reg_draws(.surv_several_fit(two, aux_by = "none",
                                        distribution = distribution,
                                        aux_regression = ~ x1))
    t1 <- fit$pred_times[1]
    info <- distribution
    expect_true(mlumr:::.surv_hr_needs_time(fit), info = info)
    err <- expect_error(marginal_effects(fit, population = "index",
                                         effect = "hr"), .reg_hr_why)
    expect_match(conditionMessage(err), .reg_hr_todo, fixed = TRUE)
    expect_message(all <- marginal_effects(fit, population = "index"),
                   .reg_hr_why)
    expect_false("HR" %in% all$effect, info = info)
    expect_true("CHR" %in% all$effect, info = info)
    # The limit at the start of follow-up is refused, the Gompertz too,
    # whose limit exists.
    expect_error(marginal_effects(fit, population = "index", effect = "hr",
                                  at_time = 0),
                 "`at_time = 0` is not offered.*shape regression")
    # A positive time reads the standardized hazards at that time.
    rows <- two$ipd$data[, c("x1", "x2")]
    me <- marginal_effects(fit, newdata = rows, effect = "hr",
                           at_time = t1, summary = FALSE)
    lh <- mlumr:::.standardize_target_survival_log_h(fit, rows, t1)
    expect_equal(unname(log(as.numeric(me[, 1]))),
                 unname(lh$index[, 1] - lh$comparator[, 1]),
                 tolerance = 1e-8, info = info)
    out <- utils::capture.output(print(fit))
    expect_true(any(grepl("Under a shape regression the shape", out)),
                info = info)
  }
  # Without the regression the same fit keeps the limit at the start of
  # follow-up.
  plain <- .reg_draws(.surv_several_fit(two, aux_by = "none"))
  expect_false(mlumr:::.surv_hr_needs_time(plain))
  me <- marginal_effects(plain, population = "index", effect = "hr")
  expect_equal(unique(me$at_time), 0)
})

test_that("a shape regression leaves every network hazard ratio without a default time", {
  three <- .reg_three()
  fit <- .reg_draws(.surv_several_fit(three, aux_by = "none",
                                      aux_regression = ~ x1))
  t1 <- fit$stan_data$pred_times[1]
  expect_error(marginal_effects(fit, population = "S1", effect = "hr"),
               .reg_hr_why)
  expect_message(all <- marginal_effects(fit, population = "S1"),
                 .reg_hr_why)
  expect_false("HR" %in% all$effect)
  expect_error(marginal_effects(fit, population = "S1", effect = "hr",
                                at_time = 0),
               "`at_time = 0` is not offered.*shape regression")
  me <- marginal_effects(fit, population = "S1", effect = "hr", at_time = t1)
  expect_true(all(me$at_time == t1))
  # The benchmark follows the same contract.
  skip_if_not_installed("flexsurv")
  expect_message(res <- suppressWarnings(stc(
    three, distribution = "weibull", aux_by = "none", aux_regression = ~ x1,
    n_boot = 0, population = "S2"
  )), .reg_hr_why)
  expect_false("HR" %in% res$effect)
  expect_error(suppressWarnings(stc(
    three, distribution = "weibull", aux_by = "none", aux_regression = ~ x1,
    n_boot = 0, population = "S2", at_time = 0
  )), "`at_time = 0` is not offered.*shape regression")
})

test_that("at the start of follow-up the smallest shape decides the hazard ratio", {
  # Two points of one population with shapes 1.5 exp(-0.2) and 1.5 exp(0.2)
  # and treatment slopes 1 and -1 (relaxed): eta_index = z, eta_comp = -z at
  # z = -1, 1. As t -> 0 the point of the smaller shape (z = -1) dominates
  # both arms, so the log hazard ratio tends to eta_index(-1) - eta_comp(-1)
  # = -2, while the closed form over the whole population,
  # log mean exp(eta_index) - log mean exp(eta_comp), is 0.
  three <- .reg_three()
  fit <- .reg_draws(.surv_several_fit(three, aux_by = "none",
                                      aux_regression = ~ x1), n_draws = 1L)
  t <- 1e-12
  fit$stan_data$pred_times <- t
  fit$draws[["aux_raw[1,1]"]] <- 1.5
  fit$draws[["beta_aux[1]"]] <- 0.2
  rows <- list(x = cbind(c(-1, 1), 0), w = c(0.5, 0.5))
  lh <- function(b) {
    mlumr:::.surv_rows_estimands(fit, 0, cbind(b, 0), 1L, rows)$log_h[1, 1]
  }
  got <- lh(1) - lh(-1)
  shape <- 1.5 * exp(0.2 * c(-1, 1))
  num <- sum(shape * t^(shape - 1) * exp(c(-1, 1)))
  den <- sum(shape * t^(shape - 1) * exp(c(1, -1)))
  expect_equal(got, log(num / den), tolerance = 1e-8)
  expect_equal(got, -2, tolerance = 1e-6)
  closed <- log(mean(exp(c(-1, 1)))) - log(mean(exp(c(1, -1))))
  expect_gt(abs(got - closed), 1.9)
})

# Every scalar a reader returns for a regressed fit, against the curves
# predict() returns for the same fit, target and draws: the RMST difference
# and ratio from the RMST, the hazard ratio at a time from the standardized
# hazards there, and the cumulative hazard ratio from the standardized
# survival at the RMST horizon, put on a fitted prediction time so that
# predict() reads it there.
.reg_on_horizon <- function(fit, k) {
  sd <- fit$stan_data
  last <- length(sd$rmst_grid_times)
  fit$stan_data$rmst_grid_times[last] <- sd$pred_times[k]
  for (b in c("rmst_ibasis", "rmst_ibasis_cmp")) {
    if (!is.null(sd[[b]])) fit$stan_data[[b]][last, ] <- sd[[sub("rmst", "pred", b)]][k, ]
  }
  if (!is.null(sd$rmst_ibasis_group)) {
    fit$stan_data$rmst_ibasis_group[, last, ] <- sd$pred_ibasis_group[, k, ]
  }
  fit
}

.reg_check_scalars <- function(fit, target, info) {
  times <- fit$stan_data$pred_times
  t1 <- times[5]
  tau <- times[30]
  fit <- .reg_on_horizon(fit, 30L)
  args <- c(list(fit), target)
  # An AFT fit's scalar is a location contrast, which no curve gives; its
  # RMST effects and cumulative hazard ratio are checked.
  ph <- isTRUE(fit$surv_info$is_ph)
  me <- suppressMessages(do.call(marginal_effects, c(args, list(
    at_time = if (ph) t1, summary = FALSE,
    effect = "all"
  ))))
  if (!ph) {
    me <- me[, grepl("^(rmst|chr)", colnames(me)), drop = FALSE]
  }
  curve <- function(type, at = NULL) {
    p <- suppressMessages(do.call(predict, c(args, list(type = type,
                                                        times = at,
                                                        summary = FALSE))))
    unit <- if (is.null(p$study)) as.character(p$treatment) else
      sprintf("%s (%s)", p$study, p$treatment)
    value <- if (is.null(at)) p$value else p[[grep("^t_", names(p))[1L]]]
    split(value, unit)
  }
  rmst <- curve("rmst")
  haz <- curve("hazard", t1)
  surv <- curve("survival", tau)
  network <- grepl("\\[", colnames(me)[1L])
  pairs <- if (network) {
    regmatches(colnames(me), regexpr("[^[]+ vs [^,]+", colnames(me)))
  } else {
    rep(paste(names(rmst), collapse = " vs "), ncol(me))
  }
  for (j in seq_len(ncol(me))) {
    ab <- strsplit(pairs[[j]], " vs ", fixed = TRUE)[[1L]]
    eff <- sub("[_[].*$", "", colnames(me)[j])
    want <- switch(eff,
      rmstd = , rmst = rmst[[ab[1]]] - rmst[[ab[2]]],
      rmstr = log(rmst[[ab[1]]] / rmst[[ab[2]]]),
      chr = log(-log(surv[[ab[1]]])) - log(-log(surv[[ab[2]]])),
      hr = log(haz[[ab[1]]] / haz[[ab[2]]])
    )
    got <- as.numeric(me[, j])
    if (eff %in% c("rmstr", "chr", "hr")) got <- log(got)
    if (identical(eff, "rmst") && grepl("ratio", colnames(me)[j])) {
      got <- log(got)
      want <- log(rmst[[ab[1]]] / rmst[[ab[2]]])
    }
    expect_equal(got, want, tolerance = 1e-8,
                 info = paste(info, colnames(me)[j]))
  }
}

test_that("every scalar of a regressed fit agrees with its predicted curves", {
  two <- .sim_survival_several("two")
  three <- .reg_three()
  rows <- two$ipd$data[, c("x1", "x2")]
  for (distribution in c("weibull", "gengamma", "mspline")) {
    fit2 <- .reg_draws(.surv_several_fit(two, aux_by = "none",
                                         distribution = distribution,
                                         aux_regression = ~ x1),
                       n_draws = 3L)
    .reg_check_scalars(fit2, list(newdata = rows),
                       paste("two", distribution, "newdata"))
    fit3 <- .reg_draws(.surv_several_fit(three, aux_by = ".trt",
                                         distribution = distribution,
                                         aux_regression = ~ x1),
                       n_draws = 3L)
    .reg_check_scalars(fit3, list(newdata = rows),
                       paste("network", distribution, "newdata"))
    .reg_check_scalars(fit3, list(population = "S1"),
                       paste("network", distribution, "S1"))
  }
})

test_that("the interval weight and its curvature stay finite and exact for every increment", {
  # The derivatives of log(1 - exp(-w)) in log w: g = w / (exp(w) - 1) and
  # curve = g (1 - g - w), at increments from 1e-12 to 710, where exp(w)
  # overflows. The references were computed once in 256-bit arithmetic by
  # tests/parity/build-interval-curvature-reference.R (Rmpfr, 19 December
  # 2026) and are stored here as hexadecimal doubles, which R reads exactly
  # (its reading of a decimal near 1e-299 can be off by 1e-9 relative);
  # tests/repo/test-interval-curvature-reference.R checks them against that
  # script where Rmpfr is installed. In decimal, g is 0.99999999999949996,
  # 0.99999999500000003, 0.99995050081674997, 0.99994950085008338,
  # 0.95083319447750492, 0.58197670686932645, 4.5401991009687769e-04,
  # 3.7200759760208357e-42, 6.9017735806318399e-302, 8.6269755219200697e-306
  # and 3.1781632202293424e-306.
  w <- c(1e-12, 1e-8, 9.9e-5, 1.01e-4, 0.1, 1, 10, 100, 700, 709, 710)
  ref_g <- c(0x1.fffffffffee68p-1, 0x1.ffffffd50ce24p-1, 0x1.fff9831540e7p-1,
             0x1.fff961879af2ap-1, 0x1.e6d39bc476d4bp-1, 0x1.29f8d9d61337ep-1,
             0x1.dc130aa64b15ap-12, 0x1.4bd78485119p-138,
             0x1.7aa3cdf7f304ep-1001, 0x1.83b763cfdc18bp-1014,
             0x1.1dab0943dc51ep-1015)
  ref_curve <- c(-0x1.19799812de39ep-41, -0x1.5798ee0fd1a1ep-28,
                 -0x1.9f38eec2e6ce2p-15, -0x1.a79c45ecc1f83p-15,
                 -0x1.8bf382e6dc3acp-5, -0x1.5ad35b5980b97p-2,
                 -0x1.0bce2b545b412p-8, -0x1.00a8b07eeb956p-131,
                 -0x1.027750d901239p-991, -0x1.0c11cc02b72d1p-1004,
                 -0x1.8b95585478976p-1006)
  k <- mlumr:::.surv_interval_curvature(w)
  # Relative error element by element: the values span 300 decades.
  rel <- function(x, ref) abs(x - ref) / abs(ref)
  expect_lt(max(rel(k$g, ref_g)), 1e-14)
  expect_lt(max(rel(k$curve, ref_curve)), 1e-11)
  # Far beyond, both are zero, as the true values underflow; at the ends
  # the limits.
  far <- mlumr:::.surv_interval_curvature(c(800, 1e4, Inf, 0))
  expect_identical(far$g, c(0, 0, 0, 1))
  expect_identical(far$curve, c(0, 0, 0, 0))
})

test_that("an interval row with a large increment keeps the flexible fit's curvature", {
  # A patient far out on the shape covariate, interval censored: at the
  # fitted coefficients its increment of the cumulative hazard is far above
  # 710, where exp(w) overflows. Its log likelihood and curvature are
  # finite, and the analytic Hessian equals central differences of the
  # gradient there.
  a <- .reg_mixed_rows(80, 2026)
  i <- which(a$obs$.status == 3L)[1]
  a$obs$.start_time[i] <- 0.5
  a$obs$.time[i] <- max(a$obs$.time)
  a$obs$.delay_time[i] <- 0
  a$X[i, 1] <- 45
  times <- a$obs$.time
  events <- a$obs$.time[a$obs$.status == 1]
  spec <- mlumr:::.build_mspline_basis(
    mlumr:::.knots_from_times(times, events, 3L), 3L
  )
  model <- mlumr:::.surv_model_spline(spec, 0.6)
  fit <- mlumr:::.surv_ml_fit_anc(a$obs, a$X, model, 1:2, aux_sd = 1,
                                  aux_scale = c(1, 0.5))
  theta <- fit$par
  expect_true(is.finite(fit$negloglik(theta)))
  H <- fit$hessian(theta)
  expect_true(all(is.finite(H)))
  numeric_hess <- vapply(seq_along(theta), function(j) {
    h <- 1e-6
    (fit$gradient(replace(theta, j, theta[j] + h)) -
       fit$gradient(replace(theta, j, theta[j] - h))) / (2 * h)
  }, numeric(length(theta)))
  expect_equal(H, numeric_hess, tolerance = 1e-6)
  numeric_grad <- vapply(seq_along(theta), function(j) {
    h <- 1e-5
    (fit$negloglik(replace(theta, j, theta[j] + h)) -
       fit$negloglik(replace(theta, j, theta[j] - h))) / (2 * h)
  }, numeric(1))
  expect_equal(fit$gradient(theta), numeric_grad, tolerance = 1e-6)
  # The information is positive definite, so the smoothing search keeps
  # every standard deviation of its grid.
  expect_false(is.null(tryCatch(chol((H + t(H)) / 2), error = function(e) NULL)))
})

# The model stc()'s engine maximizes under a shape regression is the model
# the Stan programs sample: the log likelihood of one arm's patients (every
# censoring status, delayed entry), at three parameter values, against the
# program's survivor and density functions (the package's R mirror of
# them) at the same values. The correspondence of flexsurv's parameters to
# the programs' linear predictor `eta` and shapes, per row: `eta` is the log
# scale of weibullPH (the "weibull" a shape regression fits) and of the AFT
# Weibull ("weibull-aft"), the log rate of the Gompertz, the meanlog of the
# lognormal, the log scale of the log-logistic, minus the log rate of the
# gamma and the mu of the generalized gamma, whose k is 1 / Q^2. The
# shapes are the group's times exp(z' gamma), z the shape covariate
# centered at the rows' mean and divided by its scale.
.reg_stan_parameters <- function(dist_fs, p) {
  switch(
    dist_fs,
    weibullPH = list(eta = log(p$scale), aux = p$shape, aux2 = 1),
    weibull = list(eta = log(p$scale), aux = p$shape, aux2 = 1),
    gompertz = list(eta = log(p$rate), aux = p$shape, aux2 = 1),
    lnorm = list(eta = p$meanlog, aux = p$sdlog, aux2 = 1),
    llogis = list(eta = log(p$scale), aux = p$shape, aux2 = 1),
    gamma = list(eta = -log(p$rate), aux = p$shape, aux2 = 1),
    gengamma = list(eta = p$mu, aux = p$sigma, aux2 = 1 / p$Q^2)
  )
}

# The program's log likelihood of the rows from their log survival and log
# density functions: an event, a right-censored time, a left-censored time
# (the event between entry and the time) and an interval, each conditional
# on survival to entry.
.reg_program_loglik <- function(obs, log_surv, log_dens) {
  lt <- log_surv(obs$.time)
  lst <- ifelse(obs$.start_time > 0, log_surv(pmax(obs$.start_time, 1e-300)), 0)
  ldl <- ifelse(obs$.delay_time > 0, log_surv(pmax(obs$.delay_time, 1e-300)), 0)
  interval <- ifelse(obs$.status == 2, ldl + log(-expm1(lt - ldl)),
                     lst + log(-expm1(lt - lst)))
  ll <- ifelse(obs$.status == 0, lt,
               ifelse(obs$.status == 1, log_dens(obs$.time), interval))
  sum(ll - ldl)
}

test_that("stc() maximizes the model mlumr() samples under a shape regression", {
  skip_if_not_installed("flexsurv")
  # One arm of 120 patients, every censoring status and delayed entry.
  withr::local_seed(2026)
  n <- 120
  X <- cbind(x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1, 0.4))
  t <- stats::rweibull(n, 1.3, 2)
  status <- sample(0:3, n, replace = TRUE, prob = c(0.3, 0.4, 0.1, 0.2))
  start <- ifelse(status == 3L, 0.5 * t, 0)
  delay <- ifelse(stats::runif(n) < 0.3,
                  0.4 * ifelse(status == 3L, start, t), 0)
  a <- list(obs = data.frame(.time = t, .status = status,
                             .start_time = start, .delay_time = delay))
  center <- colMeans(X)
  spread <- apply(X, 2L, stats::sd)
  z <- (X[, 1L] - center[1L]) / 0.8
  codes <- c(weibull = 2L, gompertz = 3L, "weibull-aft" = 5L, lognormal = 6L,
             loglogistic = 7L, gamma = 8L, gengamma = 9L)
  for (d in names(codes)) {
    dist_fs <- mlumr:::.stc_survival_distribution(d, NULL,
                                                  regressed = TRUE)$dist_fs
    model <- mlumr:::.surv_model_parametric(dist_fs)
    fit <- mlumr:::.surv_ml_fit_anc(a$obs, X, model, 1L, aux_sd = 1,
                                    aux_scale = 0.8)
    def <- flexsurv::flexsurv.dists[[dist_fs]]
    nb <- model$n_base
    withr::local_seed(2026)
    for (k in 1:3) {
      theta <- fit$par +
        if (k > 1L) stats::rnorm(length(fit$par), sd = 0.2) else 0
      # mlumr()'s Gompertz shape is positive; a negative fitted shape is
      # outside its family, which stc() reports, so the values compared
      # keep it positive.
      if (dist_fs == "gompertz") theta[1L] <- abs(theta[1L])
      base <- theta[seq_len(nb)]
      beta <- theta[nb + seq_len(ncol(X))]
      g <- theta[nb + ncol(X) + seq_along(model$anc)]
      lp <- drop(sweep(sweep(X, 2L, center), 2L, spread, "/") %*% beta)
      la <- outer(z, g)
      p <- stats::setNames(lapply(seq_along(def$pars), function(j) {
        v <- def$inv.transforms[[j]](base[j] + if (j == model$lp_base) lp else 0)
        m <- match(j, model$anc)
        if (!is.na(m)) v <- v * exp(model$anc_power[m] * la[, m])
        v
      }), def$pars)
      s <- .reg_stan_parameters(dist_fs, p)
      want <- .reg_program_loglik(
        a$obs,
        function(t) mlumr:::.r_log_surv(codes[[d]], t, s$eta, s$aux, s$aux2),
        function(t) {
          mlumr:::.r_log_density(codes[[d]], t, s$eta, s$aux, s$aux2)
        }
      )
      expect_equal(-fit$negloglik(theta), want, tolerance = 1e-8,
                   info = paste(d, k))
    }
  }
  # The flexible baselines: the programs' h(t) = exp(eta) M(t)' s and
  # H(t) = exp(eta) I(t)' s with s = softmax(lscoef + [0, z' B]), against
  # the engine's log coefficients and shifts (eta = lp + log sum exp(base)).
  for (degree in c(3L, 0L)) {
    events <- a$obs$.time[a$obs$.status == 1]
    spec <- mlumr:::.build_mspline_basis(
      mlumr:::.knots_from_times(a$obs$.time, events, 3L), degree
    )
    model <- mlumr:::.surv_model_spline(spec, 0.6)
    fit <- mlumr:::.surv_ml_fit_anc(a$obs, X, model, 1L, aux_sd = 0.7,
                                    aux_scale = 0.8)
    nb <- model$n_base
    withr::local_seed(2026)
    for (k in 1:3) {
      theta <- fit$par +
        if (k > 1L) stats::rnorm(length(fit$par), sd = 0.2) else 0
      base <- model$offset + drop(model$map %*% theta[seq_len(nb)])
      beta <- theta[nb + seq_len(ncol(X))]
      g <- theta[nb + ncol(X) + seq_len(nb - 1L)]
      B <- mlumr:::.surv_anc_la_steps(model, g, 1L, 0.7)
      lp <- drop(sweep(sweep(X, 2L, center), 2L, spread, "/") %*% beta)
      lse <- function(v) max(v) + log(sum(exp(v - max(v))))
      eta <- lp + lse(base)
      S <- t(apply(cbind(0, outer(z, B[1L, ])), 1L, function(f) {
        e <- exp(base + f - max(base + f))
        e / sum(e)
      }))
      ib <- function(t) mlumr:::.eval_basis(spec, t, integral = TRUE)
      mb <- function(t) mlumr:::.eval_basis(spec, t)
      want <- .reg_program_loglik(
        a$obs,
        function(t) -exp(eta) * rowSums(ib(t) * S),
        function(t) {
          eta + log(rowSums(mb(t) * S)) - exp(eta) * rowSums(ib(t) * S)
        }
      )
      penalty <- sum(theta[2:nb]^2) / 2 + sum(g^2) / 2
      expect_equal(-fit$negloglik(theta) + penalty, want, tolerance = 1e-8,
                   info = paste("spline", degree, k))
    }
  }
})

# Without a shape regression stc() never fits two shape groups in one
# model: under aux_by = ".study" or ".trt" every arm is fitted on its own
# (fit_arm() of the network benchmark, the per-arm fits of the
# two-treatment STC), and under aux_by = "none" one model with one shape
# holds an arm pair, the second arm a shift of the linear predictor
# (fit_pair(), the shared-shape fit). Within one shape, flexsurv's
# accelerated failure time Weibull is the program's proportional hazards
# Weibull with eta_PH = -shape * eta_AFT, linear in the covariates and the
# shift; the log-logistic and the gamma are accelerated failure time
# models in both, eta the log scale and minus the log rate. So each model
# stc() fits is the model mlumr() samples for its rows: checked at three
# parameter values for a single arm and for a pair of arms of different
# data.
test_that("each model stc() fits without a shape regression holds one shape", {
  skip_if_not_installed("flexsurv")
  withr::local_seed(2026)
  arm <- function(n, scale) {
    x <- stats::rnorm(n)
    t <- stats::rweibull(n, 1.3, scale * exp(-0.3 * x))
    status <- sample(0:3, n, replace = TRUE, prob = c(0.3, 0.4, 0.1, 0.2))
    start <- ifelse(status == 3L, 0.5 * t, 0)
    delay <- ifelse(stats::runif(n) < 0.3,
                    0.4 * ifelse(status == 3L, start, t), 0)
    list(obs = data.frame(.time = t, .status = status, .start_time = start,
                          .delay_time = delay), x = x)
  }
  a <- arm(100, 2)
  b <- arm(80, 3.5)
  cols <- c(".time", ".start_time", ".delay_time", ".status")
  cases <- list(
    one_arm = list(obs = a$obs, X = cbind(x = a$x)),
    pair = list(obs = rbind(a$obs[cols], b$obs[cols]),
                X = cbind(second = rep(c(0, 1), c(100, 80)),
                          x = c(a$x, b$x)))
  )
  codes <- c(weibull = 2L, loglogistic = 7L, gamma = 8L)
  for (d in names(codes)) {
    dist_fs <- mlumr:::.stc_survival_distribution(d, NULL)$dist_fs
    model <- mlumr:::.surv_model_parametric(dist_fs)
    def <- flexsurv::flexsurv.dists[[dist_fs]]
    nb <- model$n_base
    for (nm in names(cases)) {
      cs <- cases[[nm]]
      fit <- mlumr:::.surv_ml_fit(cs$obs, cs$X, model)
      expect_equal(drop(fit$to_original %*% fit$par), c(fit$base, fit$beta),
                   tolerance = 1e-12, info = paste(d, nm))
      for (k in 1:3) {
        theta <- fit$par +
          if (k > 1L) stats::rnorm(length(fit$par), sd = 0.2) else 0
        orig <- drop(fit$to_original %*% theta)
        lp <- drop(cs$X %*% orig[nb + seq_len(ncol(cs$X))])
        p <- stats::setNames(lapply(seq_along(def$pars), function(j) {
          def$inv.transforms[[j]](orig[j] + if (j == model$lp_base) lp else 0)
        }), def$pars)
        s <- .reg_stan_parameters(dist_fs, p)
        # flexsurv's Weibull is the accelerated failure time one; the
        # program's "weibull" takes eta = -shape * log(scale).
        if (d == "weibull") s$eta <- -s$aux * s$eta
        want <- .reg_program_loglik(
          cs$obs,
          function(t) mlumr:::.r_log_surv(codes[[d]], t, s$eta, s$aux, s$aux2),
          function(t) {
            mlumr:::.r_log_density(codes[[d]], t, s$eta, s$aux, s$aux2)
          }
        )
        expect_equal(-fit$negloglik(theta), want, tolerance = 1e-8,
                     info = paste(d, nm, k))
      }
    }
  }
})

test_that("a covariate without an SD keeps its shape prior undivided", {
  # Every patient of the reference study has the same value; the
  # reconstructed studies differ in it.
  arm <- function(trt, study, time, ...) {
    data.frame(trt = trt, study = study, time = time, status = 1L, ...)
  }
  ipd <- set_ipd(arm("A", "S1", c(0.5, 1, 1.7, 2.5), x = 0), "trt",
                 covariates = "x", family = "survival", time = "time",
                 status = "status", study = "study")
  agd <- lapply(list(
    arm("B", "S2", c(0.4, 0.9, 1.6, 2.2, 3), x_mean = 0, x_sd = 0),
    arm("B", "S3", c(0.3, 0.7, 1.1, 1.9, 2.6), x_mean = 1, x_sd = 0)
  ), function(d) {
    set_agd_surv(d, "trt", time = "time", status = "status", study = "study",
                 cov_means = "x_mean", cov_sds = "x_sd")
  })
  dat <- suppressWarnings(suppressMessages(add_integration(
    combine_data(ipd, agd), n_int = 4L, verbose = FALSE,
    x = distr(function(p, m) rep(m, length(p)), m = x_mean)
  )))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  for (dist in c("weibull", "pexp")) {
    said <- testthat::capture_warnings(suppressMessages(
      fit <- .several_fit(dat, model = "spfa", distribution = dist,
                          intercepts = "treatment", aux_by = "none",
                          aux_regression = ~ x)
    ))
    expect_match(said, "shape regression has covariate.*: x\\. Their prior",
                 all = FALSE)
    expect_equal(as.numeric(env$stan_data$aux_cov_sd), 1)
    out <- utils::capture.output(prior_summary(fit))
    expect_true(any(grepl("x: no usable IPD SD, so per unit", out)))
    expect_false(any(grepl("NaN|Inf", out)))
  }
})

test_that("default effects without the slope draws leave the CHR out", {
  dat <- .sim_survival_several("two")
  fit <- .reg_draws(.surv_several_fit(dat, distribution = "exponential",
                                      aux_by = ".study"), n_draws = 4L)
  all <- suppressMessages(marginal_effects(fit))
  expect_true("CHR" %in% all$effect)
  fit$draws <- fit$draws[!grepl("^beta", names(fit$draws))]
  expect_message(got <- marginal_effects(fit),
                 "cumulative hazard ratio .* is left out.*beta\\[1\\]")
  expect_equal(as.data.frame(got),
               as.data.frame(all[all$effect != "CHR", ]),
               ignore_attr = TRUE)
  expect_error(marginal_effects(fit, effect = "chr"),
               "cumulative hazard ratio is computed from the draws of the slopes")
})
