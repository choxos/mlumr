# Multiply imputed IPD covariates: the container, one data set, set of
# integration points and fit per imputation, and the mixed posterior. The
# fits run against a replaced backend, except one marked skip_on_cran().
# Every value of the fixtures is a fixed sequence, so no random numbers are
# drawn.

# Completed data set `k`: the covariates move with `k` in their means and in
# their correlation; the outcome and treatment do not. `aux` stands for a
# column the imputation model filled in and set_ipd() never reads.
.mi_frame <- function(k) {
  i <- seq_len(40)
  data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 40),
             x1 = round(sin(1.3 * i) + 0.1 * k, 3),
             x2 = as.numeric(sin(1.3 * i + k) > 0), aux = k)
}

.mi_agd <- function() {
  set_agd(data.frame(trt = "B", n = 80, r = 30, x1_mean = 0.1, x1_sd = 1,
                     x2_mean = 0.5),
          "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
}

.mi_ipd <- function(data) set_ipd(data, "trt", "y", c("x1", "x2"))

# Combined and integrated data, ordinary or imputed; `...` goes to
# add_integration().
.mi_data <- function(data, ...) {
  add_integration(combine_data(.mi_ipd(data), .mi_agd()), n_int = 64,
                  verbose = FALSE,
                  x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean), ...)
}

# Replace the backend for the calling test and record every call. The draws
# depend on the integration points and on the cross product of the centered
# IPD covariates, so each fit's numbers trace back to its own data; each
# variable gets its own value.
.mi_mock <- function(env = parent.frame(), draws = function(call) 3L,
                     fail = 0L) {
  sent <- new.env(parent = emptyenv())
  sent$calls <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      k <- length(sent$calls) + 1L
      sent$calls[[k]] <- c(list(engine = engine, model_name = model_name,
                                stan_data = stan_data), list(...))
      if (k == fail) stop("the sampler could not start")
      result <- .capture_backend_result(
        .program_variable_names(model_name, stan_data)
      )
      base <- sum(stan_data$X_int) +
        sum(stan_data$X_ipd[, 1] * stan_data$X_ipd[, 2])
      n <- draws(k)
      result$draws <- result$draws[rep(1L, n), , drop = FALSE]
      result$draws[] <- base + rep(seq_along(result$draws) / 100, each = n) +
        c(0, 0.1, 0.3, 0.7)[seq_len(n)]
      result$chain_ids <- rep(1L, n)
      result
    },
    .package = "mlumr", .env = env
  )
  sent
}

.mi_args <- list(engine = "rstan", chains = 1, iter = 40, warmup = 20,
                 seed = 77, refresh = 0, verbose = FALSE)

# A fit to imputed data warns that it has fewer than 100 imputations.
.mi_fit <- function(dat, ...) {
  expect_warning(fit <- do.call(mlumr, c(list(dat), .mi_args, list(...))),
                 "Zhou and Reiter (2010)", fixed = TRUE)
  fit
}

# summary() of a fit prints; keep the tables.
.mi_summary <- function(fit) {
  out <- NULL
  utils::capture.output(out <- summary(fit))
  out
}

.mi_three <- function() imputations(.mi_frame(1), .mi_frame(2), .mi_frame(3))

test_that("one imputation is exactly the ordinary data and fit", {
  expect_identical(.mi_ipd(imputations(.mi_frame(1))), .mi_ipd(.mi_frame(1)))
  # A plain list is not taken for imputations.
  expect_error(.mi_ipd(list(.mi_frame(1))), "or imputed data from imputations()",
               fixed = TRUE)
  sent <- .mi_mock()
  plain <- do.call(mlumr, c(list(.mi_data(.mi_frame(1))), .mi_args))
  one <- do.call(mlumr, c(list(.mi_data(imputations(.mi_frame(1)))),
                          .mi_args))
  expect_length(sent$calls, 2L)
  expect_identical(sent$calls[[2L]], sent$calls[[1L]])
  expect_s3_class(one, "mlumr_fit")
  expect_identical(one$draws, plain$draws)
  expect_identical(marginal_effects(one), marginal_effects(plain))
})

test_that("a fit to imputed data reads each prior by its exact name", {
  # Only the comparator prior given: `args$prior_beta` would have read it by
  # partial matching and fitted it as the index prior too.
  sent <- .mi_mock()
  prior <- prior_normal(0, 0.5, autoscale = FALSE)
  plain <- do.call(mlumr, c(list(.mi_data(.mi_frame(1)), model = "relaxed",
                                 prior_beta_comparator = prior), .mi_args))
  pooled <- .mi_fit(.mi_data(.mi_three()), model = "relaxed",
                    prior_beta_comparator = prior)
  priors <- grep("^prior_", names(sent$calls[[1L]]$stan_data), value = TRUE)
  expect_identical(sent$calls[[2L]]$stan_data[priors],
                   sent$calls[[1L]]$stan_data[priors])
  expect_identical(pooled$fits[[1L]]$priors$beta, plain$priors$beta)
})

test_that("each fit gets its own imputation's data and the same seed", {
  dat <- .mi_data(.mi_three())
  expect_s3_class(dat, "mlumr_mi_data")
  expect_false(inherits(dat, "mlumr_data"))
  # Each imputation's correlation is the Spearman correlation of its own
  # completed IPD, computed here by hand.
  cors <- vapply(1:3, function(k) dat$imputations[[k]]$int_cor[1, 2],
                 numeric(1))
  hand <- vapply(1:3, function(k) {
    stats::cor(.mi_frame(k)$x1, .mi_frame(k)$x2, method = "spearman")
  }, numeric(1))
  expect_equal(cors, hand, tolerance = 1e-12)
  expect_gt(max(abs(diff(cors))), 0.5)

  sent <- .mi_mock()
  fit <- .mi_fit(dat)
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_false(inherits(fit, "mlumr_fit"))
  expect_length(sent$calls, 3L)
  expect_identical(vapply(sent$calls, function(cl) as.numeric(cl$seed), numeric(1)), rep(77, 3))
  # Each call is the call an ordinary fit to that completed data set makes.
  for (k in 1:3) {
    do.call(mlumr, c(list(.mi_data(.mi_frame(k))), .mi_args))
    expect_identical(sent$calls[[k]], sent$calls[[3L + k]],
                     info = paste("imputation", k))
  }
  points <- lapply(sent$calls[1:3], function(cl) cl$stan_data$X_int)
  expect_false(identical(points[[1L]], points[[2L]]))
  expect_false(identical(points[[2L]], points[[3L]]))

  # A correlation supplied to add_integration() is the same for all.
  covs <- c("x1", "x2")
  given <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(covs, covs))
  fixed <- .mi_data(.mi_three(), cor = given, cor_adjust = "spearman",
                    cor_margins = list(x2 = distr(qbern, prob = 0.4)))
  for (k in 1:3) {
    expect_identical(fixed$imputations[[k]]$int_cor, given)
    expect_identical(fixed$imputations[[k]]$integration_specs$studies[[1L]]$cor_mapping,
                     "exact")
  }
  # The mapping reaches every imputation.
  legacy <- suppressWarnings(.mi_data(.mi_three(), cor_mapping = "legacy"))
  for (k in 1:3) {
    expect_identical(legacy$imputations[[k]]$integration_specs$studies[[1L]]$cor_mapping,
                     "legacy")
    expect_identical(fixed$imputations[[k]]$integration_points,
                     fixed$imputations[[1L]]$integration_points)
  }
})

test_that("a seed left out is resolved once for every fit", {
  sent <- .mi_mock()
  args <- .mi_args
  args$seed <- NULL
  expect_warning(
    expect_warning(fit <- do.call(mlumr, c(list(.mi_data(.mi_three())), args)),
                   "No `seed` supplied"),
    "Zhou and Reiter"
  )
  expect_identical(vapply(sent$calls, function(cl) as.numeric(cl$seed), numeric(1)),
                   rep(2026, 3))
  expect_identical(fit$seed, 2026L)
})

test_that("mixed draws are the concatenated per-imputation draws", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()))
  vars <- c("lor_index", "lor_comparator", "rd_index", "rd_comparator",
            "rr_index", "rr_comparator")
  hand <- do.call(rbind, lapply(fit$fits, function(f) f$draws[, vars]))
  mixed <- marginal_effects(fit, summary = FALSE)
  expect_equal(unname(as.matrix(mixed)), unname(as.matrix(hand)),
               tolerance = 0)
  expect_identical(attr(mixed, "imputation"), rep(1:3, each = 3))

  me <- marginal_effects(fit)
  expect_s3_class(me, "mlumr_marginal_effects")
  for (j in seq_along(vars)) {
    x <- hand[[vars[j]]]
    means <- vapply(fit$fits, function(f) mean(f$draws[[vars[j]]]),
                    numeric(1))
    expect_equal(me$mean[j], mean(x), tolerance = 1e-12)
    expect_equal(me$sd[j], stats::sd(x), tolerance = 1e-12)
    expect_equal(c(me$q2.5[j], me$q50[j], me$q97.5[j]),
                 unname(stats::quantile(x, c(0.025, 0.5, 0.975))),
                 tolerance = 1e-12)
    expect_equal(me$between_var[j], stats::var(means), tolerance = 1e-12)
    # The law of total variance with every draw counted.
    within <- mean(vapply(fit$fits, function(f) {
      v <- f$draws[[vars[j]]]
      mean((v - mean(v))^2)
    }, numeric(1)))
    between <- mean((means - mean(means))^2)
    expect_equal(me$between_share[j], between / (within + between),
                 tolerance = 1e-12)
  }

  # Transport to a target population: each fit's own g-computation.
  target <- data.frame(x1 = c(-0.5, 0.2, 1), x2 = c(0, 1, 1))
  by_fit <- lapply(fit$fits, marginal_effects, newdata = target,
                   summary = FALSE)
  mixed <- marginal_effects(fit, newdata = target, summary = FALSE)
  expect_equal(unname(as.matrix(mixed)),
               unname(as.matrix(do.call(rbind, by_fit))), tolerance = 0)
  pred <- predict(fit, summary = FALSE)
  expect_equal(unname(as.matrix(pred)),
               unname(as.matrix(do.call(rbind, lapply(fit$fits, predict,
                                                      summary = FALSE)))),
               tolerance = 0)
  ce <- conditional_effects(fit, newdata = target, summary = FALSE)
  expect_equal(unname(as.matrix(ce)),
               unname(as.matrix(do.call(rbind, lapply(
                 fit$fits, conditional_effects, newdata = target,
                 summary = FALSE
               )))), tolerance = 0)
  # Summaries at profiles: one row per profile and effect, from the mixed
  # draws of that profile.
  ce_sum <- conditional_effects(fit, newdata = target)
  rd2 <- ce[ce$profile == 2, "rd"]
  row <- ce_sum[ce_sum$profile == 2 & ce_sum$effect == "RD", ]
  expect_equal(row$mean, mean(rd2), tolerance = 1e-12)
  expect_equal(row$q97.5, unname(stats::quantile(rd2, 0.975)),
               tolerance = 1e-12)
  cp_sum <- conditional_predict(fit, newdata = target)
  cp <- conditional_predict(fit, newdata = target, summary = FALSE)
  row <- cp_sum[cp_sum$profile == 3 & cp_sum$treatment == "B", ]
  expect_equal(row$mean, mean(cp[cp$profile == 3, "comparator"]),
               tolerance = 1e-12)
})

test_that("identical imputations have no spread and the single fit's values", {
  sent <- .mi_mock()
  single <- do.call(mlumr, c(list(.mi_data(.mi_frame(2))), .mi_args))
  fit <- .mi_fit(.mi_data(imputations(.mi_frame(2), .mi_frame(2),
                                      .mi_frame(2))))
  me <- marginal_effects(fit)
  expect_identical(me$between_var, rep(0, nrow(me)))
  expect_identical(me$between_share, rep(0, nrow(me)))
  one <- marginal_effects(single)
  expect_equal(me$mean, one$mean, tolerance = 1e-12)
  expect_identical(me[c("variable", "effect", "population")],
                   one[c("variable", "effect", "population")])
  draws <- marginal_effects(single, summary = FALSE)
  expect_equal(unname(as.matrix(marginal_effects(fit, summary = FALSE))),
               unname(as.matrix(draws[rep(1:3, 3), ])), tolerance = 0)
  s <- .mi_summary(fit)
  expect_true(all(s$parameters$between_var == 0))
})

test_that("reordering the imputations changes nothing that is mixed", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()))
  rev <- .mi_fit(.mi_data(imputations(.mi_frame(3), .mi_frame(1),
                                      .mi_frame(2))))
  a <- marginal_effects(fit)
  b <- marginal_effects(rev)
  expect_equal(as.data.frame(a), as.data.frame(b), tolerance = 1e-12)
  expect_equal(.mi_summary(fit)$parameters, .mi_summary(rev)$parameters,
               tolerance = 1e-12)
})

test_that("intercepts are mixed only when every fit has the same center", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()))
  s <- .mi_summary(fit)
  expect_false(any(grepl("^mu_", s$parameters$variable)))
  expect_true(all(c("beta[1]", "beta[2]", "lor_index") %in%
                    s$parameters$variable))
  expect_identical(s$intercepts$imputation, rep(1:3, each = 2))
  for (k in 1:3) {
    own <- s$intercepts[s$intercepts$imputation == k, ]
    expect_equal(own$mean, unname(colMeans(
      fit$fits[[k]]$draws[, c("mu_index", "mu_comparator")]
    )), tolerance = 1e-12)
  }
  # The centers really differ: the IPD means move between imputations.
  centers <- lapply(fit$fits, function(f) f$stan_data$cov_center)
  expect_false(identical(centers[[1L]], centers[[2L]]))

  raw <- .mi_fit(.mi_data(.mi_three()), center = FALSE)
  r <- .mi_summary(raw)
  expect_null(r$intercepts)
  mu <- r$parameters[r$parameters$variable == "mu_index", ]
  hand <- unlist(lapply(raw$fits, function(f) f$draws$mu_index))
  expect_equal(mu$mean, mean(hand), tolerance = 1e-12)
})

test_that("a numeric center is one center for every imputation", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()), center = c(x2 = 0.5, x1 = 0.1))
  for (f in fit$fits) {
    expect_identical(f$stan_data$cov_center, c(x1 = 0.1, x2 = 0.5))
  }
  s <- .mi_summary(fit)
  expect_null(s$intercepts)
  mu <- s$parameters[s$parameters$variable == "mu_index", ]
  hand <- unlist(lapply(fit$fits, function(f) f$draws$mu_index))
  expect_equal(mu$mean, mean(hand), tolerance = 1e-12)
})

test_that("diagnostics, Rhat and priors are reported per imputation", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()))
  tab <- check_diagnostics(fit)
  expect_identical(tab$imputation, 1:3)
  expect_equal(tab$divergent, rep(0, 3))
  expect_identical(tab$max_rhat, rep(1, 3))
  expect_identical(tab$min_ess_bulk, rep(1000, 3))
  # A warning raised by one fit names it.
  fit$fits[[2L]]$diagnostics$n_divergent <- 5L
  expect_warning(check_diagnostics(fit),
                 "^Imputation 2: 5 divergent transitions")
  expect_output(prior_summary(fit), "share these priors")
  expect_output(print(fit), "Imputations: 3")
  expect_output(summary(fit), "Intercepts per imputation")
})

test_that("an unknown count of chains or divergences reads as unknown", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_data(.mi_three()))
  # As the backend records them when it cannot label the draws by chain or
  # read the sampler's divergences.
  fit$fits[[2L]]$diagnostics$n_chains_returned <- NA_integer_
  fit$fits[[2L]]$diagnostics$n_divergent <- NA_integer_
  tab <- suppressWarnings(check_diagnostics(fit))
  expect_identical(tab$chains[[2L]], NA_integer_)
  expect_identical(tab$divergent[[2L]], NA_integer_)
  expect_false(anyNA(tab$chains[-2L]))
  printed <- utils::capture.output(print(fit))
  expect_true(any(grepl("^Divergent transitions: unknown;", printed)))
  expect_false(any(grepl("NA in total", printed, fixed = TRUE)))
})

test_that("imputations that differ outside the covariates are refused", {
  base <- .mi_frame(1)
  rows <- .mi_frame(2)[-1, ]
  expect_error(.mi_ipd(imputations(base, rows)),
               "Imputation 2 has 39 rows and imputation 1 has 40")
  outcome <- .mi_frame(2)
  outcome$y[3] <- 1 - outcome$y[3]
  expect_error(.mi_ipd(imputations(base, outcome)),
               "Column 'y' differs between imputation 1 and imputation 2")
  treatment <- .mi_frame(2)
  treatment$trt <- "Z"
  expect_error(.mi_ipd(imputations(base, base, treatment)),
               "Column 'trt' differs between imputation 1 and imputation 3")
  left <- .mi_frame(2)
  left$x2[c(4, 9)] <- NA
  expect_error(.mi_ipd(imputations(base, left)),
               "Covariate 'x2' still has 2 missing value\\(s\\) in imputation 2")
  # The study, the exposure and the survival times and status, when set_ipd()
  # reads them.
  two <- function(col, value) {
    one <- base
    one$st <- "S1"
    one$ex <- 1 + seq_len(40) %% 3
    one$time <- seq_len(40) / 10
    one$status <- seq_len(40) %% 2
    other <- one
    other[[col]][5] <- value
    list(one, other)
  }
  d <- two("st", "S2")
  expect_error(set_ipd(imputations(d), "trt", "y", c("x1", "x2"), study = "st"),
               "Column 'st' differs between imputation 1 and imputation 2")
  d <- two("ex", 9)
  expect_error(set_ipd(imputations(d), "trt", "y", c("x1", "x2"),
                       family = "poisson", exposure = "ex"),
               "Column 'ex' differs between imputation 1 and imputation 2")
  for (col in c("time", "status")) {
    d <- two(col, if (col == "time") 9 else 1 - d[[1]]$status[5])
    expect_error(set_ipd(imputations(d), "trt", covariates = c("x1", "x2"),
                         family = "survival", time = "time",
                         status = "status"),
                 sprintf("Column '%s' differs between imputation 1", col),
                 info = col)
  }
  # A column set_ipd() does not read may differ.
  expect_s3_class(.mi_ipd(imputations(base, .mi_frame(2))), "mlumr_mi_ipd")
  expect_error(imputations(base, list(1)), "takes data frames")
  # Sources with different numbers of imputations, and a fit before the
  # integration points.
  expect_error(combine_data(list(.mi_ipd(imputations(base, .mi_frame(2))),
                                 .mi_ipd(.mi_three())), .mi_agd()),
               "same number")
  sent <- .mi_mock()
  bare <- combine_data(.mi_ipd(.mi_three()), .mi_agd())
  expect_error(do.call(mlumr, c(list(bare), .mi_args)), "add_integration")
  expect_length(sent$calls, 0L)
})

test_that("functions written for one fit or one data set refuse imputations", {
  sent <- .mi_mock()
  dat <- .mi_data(.mi_three())
  fit <- .mi_fit(dat)
  refused_fit <- list(
    calculate_dic = function() calculate_dic(fit),
    calculate_loo = function() calculate_loo(fit),
    calculate_waic = function() calculate_waic(fit),
    compare_models = function() compare_models(fit, fit),
    bayes_R2 = function() bayes_R2(fit),
    loo_R2 = function() loo_R2(fit),
    prior_sensitivity = function() prior_sensitivity(fit),
    integration_sensitivity = function() integration_sensitivity(fit),
    plot_prior_posterior = function() plot_prior_posterior(fit),
    check_identification = function() check_identification(fit)
  )
  for (nm in names(refused_fit)) {
    expect_error(refused_fit[[nm]](),
                 paste0(nm, "() does not take a fit to multiply imputed data"),
                 fixed = TRUE, info = nm)
  }
  refused_data <- list(
    check_integration = function() check_integration(dat),
    unnest_integration = function() unnest_integration(dat),
    compare_populations = function() compare_populations(dat),
    geom_km = function() geom_km(dat),
    check_identification = function() check_identification(dat)
  )
  for (nm in names(refused_data)) {
    expect_error(refused_data[[nm]](),
                 paste0(nm, "() does not take multiply imputed data"),
                 fixed = TRUE, info = nm)
  }
})

test_that("a failed fit or unequal draws stop the call", {
  sent <- .mi_mock(fail = 2L)
  expect_warning(
    expect_error(do.call(mlumr, c(list(.mi_data(.mi_three())), .mi_args)),
                 "The fit to imputation 2 of 3 failed"),
    "Zhou and Reiter"
  )
  expect_length(sent$calls, 2L)
  sent <- .mi_mock(draws = function(k) if (k == 1L) 3L else 2L)
  expect_warning(
    expect_error(do.call(mlumr, c(list(.mi_data(.mi_three())), .mi_args)),
                 "different numbers of posterior draws \\(3, 2, 2\\)"),
    "Zhou and Reiter"
  )
})

test_that("a mids object gives what its completed data sets give", {
  skip_if_not_installed("mice")
  incomplete <- .mi_frame(1)
  incomplete$x1[c(3, 11, 25)] <- NA
  incomplete$x2[c(7, 30)] <- NA
  incomplete$aux <- NULL
  pred <- mice::make.predictorMatrix(incomplete)
  pred[, "trt"] <- 0
  imp <- mice::mice(incomplete, m = 2, seed = 2026, printFlag = FALSE,
                    predictorMatrix = pred)
  completed <- mice::complete(imp, action = "all")
  from_mids <- .mi_ipd(imp)
  from_list <- .mi_ipd(imputations(completed[[1L]], completed[[2L]]))
  expect_identical(from_mids, from_list)
  expect_identical(from_mids$m, 2L)
  expect_false(identical(from_mids$imputations[[1L]]$data$x1,
                         from_mids$imputations[[2L]]$data$x1))
  sent <- .mi_mock()
  a <- .mi_fit(.mi_data(imp))
  b <- .mi_fit(.mi_data(imputations(completed)))
  expect_identical(sent$calls[1:2], sent$calls[3:4])
  expect_identical(marginal_effects(a), marginal_effects(b))
})

test_that("imputed data store their labels as one data set does", {
  frame <- function(k) transform(.mi_frame(k), trt = factor("A"), st = 3)
  ipd <- set_ipd(imputations(frame(1), frame(2)), "trt", "y", c("x1", "x2"),
                 study = "st")
  expect_identical(ipd$treatment, "A")
  agd <- .mi_agd()
  agd_numeric <- set_agd(data.frame(trt = 2, n = 80, r = 30, x1_mean = 0.1,
                                    x1_sd = 1, x2_mean = 0.5),
                         "trt", outcome_n = "n", outcome_r = "r",
                         cov_means = c("x1_mean", "x2_mean"),
                         cov_sds = c("x1_sd", NA))
  for (comparator in list(agd, agd_numeric)) {
    dat <- combine_data(ipd, comparator)
    one <- combine_data(set_ipd(frame(1), "trt", "y", c("x1", "x2"),
                                study = "st"), comparator)
    expect_identical(dat$index_treatment, one$index_treatment)
    expect_identical(dat$comparator_treatment, one$comparator_treatment)
    expect_type(dat$comparator_treatment, "character")
    for (d in dat$imputations) {
      expect_identical(d$treatments, one$treatments)
      expect_identical(d$ipd$data$.study, rep("3", 40))
    }
  }
})

test_that("a missing label in imputed data is refused as in one", {
  study <- function(k) transform(.mi_frame(k), st = c(NA, rep("S1", 39)))
  treatment <- function(k) {
    transform(.mi_frame(k), trt = c("A", "", rep("A", 38)), st = "S1")
  }
  for (frame in list(study, treatment)) {
    one <- tryCatch(set_ipd(frame(1), "trt", "y", c("x1", "x2"), study = "st"),
                    error = conditionMessage)
    expect_match(one, "has no label in row(s)", fixed = TRUE)
    for (imps in list(imputations(frame(1)),
                      imputations(frame(1), frame(2), frame(3)))) {
      msg <- tryCatch(set_ipd(imps, "trt", "y", c("x1", "x2"), study = "st"),
                      error = conditionMessage)
      expect_identical(msg, one)
    }
  }
})

test_that("two imputations fit under Stan and mix", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  dat <- .mi_data(imputations(.mi_frame(1), .mi_frame(3)))
  # The sampler's own diagnostics on this small problem are not the subject.
  said <- character()
  fit <- withCallingHandlers(
    mlumr(dat, engine = "rstan", chains = 2, iter = 600, warmup = 300,
          seed = 2026, refresh = 0, verbose = FALSE),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("Zhou and Reiter", said, fixed = TRUE)))
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_identical(vapply(fit$fits, function(f) {
    as.numeric(f$sampling_args$seed)
  }, numeric(1)), c(2026, 2026))
  me <- marginal_effects(fit, effect = "lor")
  hand <- c(fit$fits[[1L]]$draws$lor_comparator,
            fit$fits[[2L]]$draws$lor_comparator)
  row <- me[me$variable == "lor_comparator", ]
  expect_equal(row$mean, mean(hand), tolerance = 1e-12)
  expect_true(all(is.finite(c(me$between_var, me$between_share))))
  expect_true(all(me$between_share >= 0 & me$between_share <= 1))
  expect_identical(nrow(suppressWarnings(check_diagnostics(fit))), 2L)
})

test_that("stc() pools the imputations by Rubin's rules", {
  # Each imputation's STC on ordinary data, and Rubin's rules by hand.
  each <- lapply(1:3, function(k) stc(.mi_data(.mi_frame(k))))
  q <- vapply(each, `[[`, numeric(1), "estimate")
  u <- vapply(each, `[[`, numeric(1), "se")^2
  qbar <- mean(q)
  w <- mean(u)
  b <- sum((q - qbar)^2) / 2
  total <- w + (1 + 1 / 3) * b
  df <- 2 * (1 + w / ((1 + 1 / 3) * b))^2
  half <- stats::qt(0.975, df) * sqrt(total)

  pooled <- stc(.mi_data(.mi_three()))
  expect_s3_class(pooled, "mlumr_stc")
  expect_equal(pooled$estimate, qbar, tolerance = 1e-12)
  expect_equal(pooled$se, sqrt(total), tolerance = 1e-12)
  expect_equal(c(pooled$ci_lower, pooled$ci_upper), qbar + c(-1, 1) * half,
               tolerance = 1e-12)
  row <- pooled$mi$pooled[pooled$mi$pooled$quantity == "estimate", ]
  expect_equal(c(row$within, row$between, row$total, row$df),
               c(w, b, total, df), tolerance = 1e-12)
  expect_equal(row$lambda, (1 + 1 / 3) * b / total, tolerance = 1e-12)
  expect_gt(b, 0)
  # The risk difference, pooled the same way.
  rd <- vapply(each, `[[`, numeric(1), "rd")
  expect_equal(pooled$rd, mean(rd), tolerance = 1e-12)
  expect_equal(pooled$rd_se^2,
               mean(vapply(each, `[[`, numeric(1), "rd_se")^2) +
                 (4 / 3) * stats::var(rd), tolerance = 1e-12)
  expect_identical(pooled$mi$unpooled, "glm_fit")
  expect_null(pooled$glm_fit)
  for (k in 1:3) {
    one <- each[[k]]
    one$glm_fit <- one$data <- NULL
    got <- pooled$imputations[[k]]
    got$glm_fit <- got$data <- NULL
    expect_identical(got, one)
  }
  expect_output(print(pooled), "Pooled over 3 imputations by Rubin's rules")

  skip_if_not_installed("mice")
  ref <- mice::pool.scalar(q, u, n = Inf)
  expect_equal(c(pooled$estimate, pooled$se^2, row$df),
               c(ref$qbar, ref$t, ref$df), tolerance = 1e-12)
})

test_that("naive() reads no covariates, so its imputations agree", {
  single <- naive(.mi_data(.mi_frame(1)))
  pooled <- naive(.mi_data(.mi_three()))
  expect_identical(pooled$mi$pooled$between,
                   rep(0, nrow(pooled$mi$pooled)))
  expect_identical(pooled$mi$pooled$df, rep(Inf, nrow(pooled$mi$pooled)))
  for (nm in c("estimate", "se", "ci_lower", "ci_upper", "rd", "rd_lower",
               "rd_upper", "p_index_lower", "p_index_upper")) {
    expect_equal(pooled[[nm]], single[[nm]], tolerance = 1e-12, info = nm)
  }
  expect_length(pooled$mi$unpooled, 0L)
})

# Survival: 60 patients with fixed times, the covariates moving with `k`.
.mi_surv_frame <- function(k) {
  i <- seq_len(60)
  data.frame(trt = "A", time = 0.2 + (i %% 17) / 5,
             status = as.integer(i %% 4 != 0),
             age = round(sin(1.3 * i) + 0.1 * k, 3),
             male = as.numeric(sin(1.3 * i + k) > 0))
}

.mi_surv_data <- function(data, trt = "B") {
  j <- seq_len(70)
  agd <- set_agd_surv(
    data.frame(trt = trt, time = 0.3 + (j %% 13) / 4,
               status = as.integer(j %% 3 != 0), age_mean = 0.2, age_sd = 1,
               male_prop = 0.45),
    "trt", time = "time", status = "status",
    cov_means = c("age_mean", "male_prop"), cov_sds = c("age_sd", NA),
    cov_types = c("continuous", "binary")
  )
  ipd <- set_ipd(data, "trt", covariates = c("age", "male"),
                 family = "survival", time = "time", status = "status")
  suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    male = distr(qbern, prob = male_mean)
  ))
}

test_that("survival curves are mixed per treatment, population and time", {
  sent <- .mi_mock()
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2),
                                   .mi_surv_frame(3)))
  fit <- .mi_fit(dat)
  # Once per session, a note on transporting a study's baseline shape.
  draws <- suppressMessages(predict(fit, summary = FALSE))
  expect_identical(
    draws,
    structure(do.call(rbind, lapply(fit$fits, predict, summary = FALSE)),
              imputation = rep(1:3, each = nrow(draws) / 3))
  )
  curves <- predict(fit)
  one <- draws[draws$treatment == "B" & draws$population == "Comparator",
               "t_1.02"]
  row <- curves[curves$treatment == "B" & curves$population == "Comparator" &
                  abs(curves$time - 1.02) < 1e-9, ]
  expect_equal(row$mean, mean(one), tolerance = 1e-12)
  expect_equal(row$q2.5, unname(stats::quantile(one, 0.025)),
               tolerance = 1e-12)
  expect_identical(nrow(curves), nrow(predict(fit$fits[[1]])))
  # The data's treatment, study and arm tables are any one imputation's.
  expect_identical(summary(dat), summary(dat$imputations[[2]]))
})

test_that("a horizon past an arm's follow-up is reported once for the call", {
  skip_if_not_installed("flexsurv")
  # The index arm is followed to 3.4 and the comparator arm to 3.3.
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2)))
  expected <- paste0("`rmst_horizon` = 3.35 is beyond the follow-up of the ",
                     "comparator arm (3.3), so the RMST extrapolates the ",
                     "comparator curve past its data.")
  record <- function(expr) {
    seen <- character()
    value <- withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = seen)
  }
  pooled <- record(stc(dat, rmst_horizon = 3.35, n_boot = 0))
  expect_identical(pooled$warnings, expected)
  each <- lapply(1:2, function(k) {
    suppressWarnings(stc(dat$imputations[[k]], rmst_horizon = 3.35,
                         n_boot = 0))
  })
  expect_equal(pooled$value$estimate,
               mean(vapply(each, `[[`, numeric(1), "estimate")),
               tolerance = 1e-12)
  expect_identical(pooled$value$horizon, 3.35)

  sent <- .mi_mock()
  fit <- record(do.call(mlumr, c(list(dat), .mi_args,
                                 list(rmst_horizon = 3.35))))
  expect_identical(grep("rmst_horizon", fit$warnings, value = TRUE), expected)

  # Knots that leave a column of the index basis without data are refused,
  # and the refusal names the imputation.
  knots <- list(index = list(internal = c(1, 2, 3.6), boundary = c(0, 4)),
                comparator = list(internal = c(1, 2, 3), boundary = c(0, 3.3)))
  expect_error(stc(dat, distribution = "pexp", knots = knots, n_boot = 0),
               "^Imputation 1 of 2: The index study's M-spline basis")
})

test_that("a survival stc() bootstraps every imputation with one seed", {
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2)))
  set.seed(2026)
  pooled <- stc(dat, n_boot = 20)
  set.seed(2026)
  seed <- sample.int(.Machine$integer.max, 1L)
  for (k in 1:2) {
    one <- stc(dat$imputations[[k]], n_boot = 20, seed = seed)
    got <- pooled$imputations[[k]]
    expect_equal(got$se, one$se, tolerance = 1e-12,
                 info = paste("imputation", k))
    expect_equal(got$log_chr_se, one$log_chr_se, tolerance = 1e-12,
                 info = paste("imputation", k))
  }
  # The ratio next to its pooled logarithm is the exponential of the pool.
  expect_equal(pooled$chr, exp(pooled$log_chr), tolerance = 1e-12)
})

# Normal and count data: the same patients, a continuous outcome and a count
# with its exposure.
.mi_family_frame <- function(k) {
  i <- seq_len(40)
  cbind(.mi_frame(k), ycont = round(cos(i) * 3 + 10, 2),
        cnt = rep(c(0, 2, 1, 4, 3), 8), ex = 1 + i %% 3)
}

.mi_family_data <- function(data, family) {
  ipd <- if (family == "normal") {
    set_ipd(data, "trt", "ycont", c("x1", "x2"), family = "normal")
  } else {
    set_ipd(data, "trt", "cnt", c("x1", "x2"), family = family,
            exposure = "ex")
  }
  covs <- data.frame(trt = "B", n = 80, x1_mean = 0.1, x1_sd = 1,
                     x2_mean = 0.5)
  agd <- if (family == "normal") {
    set_agd(cbind(covs, ym = 9, yse = 0.3), "trt", family = "normal",
            outcome_mean = "ym", outcome_se = "yse", outcome_n = "n",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
  } else {
    set_agd(cbind(covs, r = 120, E = 160), "trt", family = family,
            outcome_n = "n", outcome_r = "r", outcome_E = "E",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
  }
  add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                  x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean))
}

test_that("normal and count fits follow the binomial rules", {
  for (family in c("normal", "poisson", "negbinomial")) {
    sent <- .mi_mock()
    info <- family
    # One imputation is the ordinary fit.
    plain <- do.call(mlumr, c(list(.mi_family_data(.mi_family_frame(1),
                                                   family)), .mi_args))
    single <- .mi_family_data(imputations(.mi_family_frame(1)), family)
    one <- do.call(mlumr, c(list(single), .mi_args))
    expect_identical(sent$calls[[2L]], sent$calls[[1L]], info = info)
    expect_identical(one$draws, plain$draws, info = info)

    # Each fit gets its own imputation's data and the same seed.
    fit <- .mi_fit(.mi_family_data(imputations(.mi_family_frame(1),
                                               .mi_family_frame(2),
                                               .mi_family_frame(3)), family))
    expect_identical(fit$family, family, info = info)
    expect_identical(vapply(sent$calls[3:5], function(cl) {
      as.numeric(cl$seed)
    }, numeric(1)), rep(77, 3), info = info)
    for (k in 1:3) {
      do.call(mlumr, c(list(.mi_family_data(.mi_family_frame(k), family)),
                       .mi_args))
      expect_identical(sent$calls[[2L + k]], sent$calls[[5L + k]],
                       info = paste(family, "imputation", k))
    }

    # The mixed draws are the per-imputation draws, stacked.
    hand <- do.call(rbind, lapply(fit$fits, marginal_effects,
                                  summary = FALSE))
    mixed <- marginal_effects(fit, summary = FALSE)
    expect_equal(unname(as.matrix(mixed)), unname(as.matrix(hand)),
                 tolerance = 0, info = info)
    me <- marginal_effects(fit)
    expect_equal(me$mean, unname(colMeans(hand)), tolerance = 1e-12,
                 info = info)
    expect_gt(min(me$between_var), 0)

    # Identical imputations have no spread.
    same <- .mi_fit(.mi_family_data(imputations(.mi_family_frame(2),
                                                .mi_family_frame(2)), family))
    expect_identical(marginal_effects(same)$between_var, rep(0, nrow(me)),
                     info = info)
  }
})

test_that("a pooled interval-censored naive() keeps its model and medians", {
  # 60 events known to lie in (4, 8] and 40 censored at 8 in each arm.
  frame <- function(k) {
    i <- seq_len(100)
    data.frame(trt = "A", t1 = ifelse(i <= 60, 4, 8),
               t2 = ifelse(i <= 60, 8, NA), x = sin(i) + 0.1 * k)
  }
  b <- frame(0)
  b$trt <- "B"
  agd <- set_agd_surv(cbind(b, x_mean = 0, x_sd = 1), "trt",
                      Surv = survival::Surv(b$t1, b$t2, type = "interval2"),
                      cov_means = "x_mean", cov_sds = "x_sd")
  surv <- survival::Surv(b$t1, b$t2, type = "interval2")
  ipd_of <- function(d) {
    set_ipd(d, "trt", covariates = "x", family = "survival", Surv = surv)
  }
  single <- naive(combine_data(ipd_of(frame(1)), agd))
  pooled <- naive(combine_data(ipd_of(imputations(frame(1), frame(2))), agd))
  expect_identical(pooled$method, "pexp")
  expect_identical(pooled$median_interval, single$median_interval)
  expect_equal(unname(pooled$median_interval["index", ]), c(4, 8))
  expect_equal(pooled$estimate, single$estimate, tolerance = 1e-12)
  txt <- utils::capture.output(print(pooled))
  expect_match(txt, "Pooled over 2 imputations", all = FALSE)
  expect_match(txt, "Log hazard ratio \\(piecewise-exponential\\)",
               all = FALSE)
  expect_match(txt, "The index median is the midpoint of the Turnbull",
               all = FALSE)
  expect_no_match(txt, "Cox")
})

test_that("a log-link normal stc() with a zero outcome is pooled", {
  frame <- function(k) {
    d <- .mi_family_frame(k)
    d$ycont[1] <- 0
    d
  }
  each <- lapply(1:3, function(k) {
    stc(.mi_family_data(frame(k), "normal"), link = "log")
  })
  q <- vapply(each, `[[`, numeric(1), "estimate")
  u <- vapply(each, `[[`, numeric(1), "se")^2
  pooled <- stc(.mi_family_data(imputations(frame(1), frame(2), frame(3)),
                                "normal"), link = "log")
  expect_equal(pooled$estimate, mean(q), tolerance = 1e-12)
  expect_equal(pooled$se^2, mean(u) + (4 / 3) * stats::var(q),
               tolerance = 1e-12)
  md <- vapply(each, `[[`, numeric(1), "md")
  expect_equal(pooled$md, mean(md), tolerance = 1e-12)
  expect_gt(stats::var(q), 0)
})

test_that("a negative binomial dispersion off the decade grid is pooled", {
  skip_if_not_installed("MASS")
  # The profile improves on the Poisson fit only between two decades of
  # 1 / phi; the covariate moves with `k`.
  frame <- function(k) {
    data.frame(trt = "A", y = rep(c(0, 0, 0, 0, 1, 1, 4, 4, 4, 22, 18), 5),
               E = rep(c(rep(1, 9), 20, 20), 5),
               x = as.numeric(sin(1.3 * seq_len(55) + k) > 0))
  }
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 400, E = 400,
                            x_mean = 0.5),
                 "trt", family = "negbinomial", outcome_n = "n",
                 outcome_r = "r", outcome_E = "E", cov_means = "x_mean")
  data_of <- function(d) {
    add_integration(
      combine_data(set_ipd(d, "trt", "y", "x", family = "negbinomial",
                           exposure = "E"), agd),
      n_int = 64, verbose = FALSE, x = distr(qbern, prob = x_mean)
    )
  }
  dat <- data_of(imputations(frame(1), frame(2)))
  each <- lapply(1:2, function(k) stc(data_of(frame(k))))
  phi <- vapply(each, `[[`, numeric(1), "phi")
  expect_true(all(is.finite(phi)))
  pooled <- stc(dat)
  expect_equal(pooled$phi, mean(phi), tolerance = 1e-12)
  expect_true("phi" %in% pooled$mi$averaged)
  expect_equal(pooled$estimate, mean(vapply(each, `[[`, numeric(1),
                                            "estimate")), tolerance = 1e-12)
  expect_output(print(pooled), "phi = [0-9]")
  # naive() reads no covariates, so its imputations agree on phi.
  single <- naive(data_of(frame(1)))
  expect_true(is.finite(single$phi))
  expect_identical(naive(dat)$phi, single$phi)
})

test_that("standardized mean differences are mixed for either divisor", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_family_data(imputations(.mi_family_frame(1),
                                             .mi_family_frame(2),
                                             .mi_family_frame(3)), "normal"))
  for (by in c("pooled", "residual")) {
    hand <- do.call(rbind, lapply(fit$fits, marginal_effects, effect = "smd",
                                  standardize_by = by, summary = FALSE))
    mixed <- marginal_effects(fit, effect = "smd", standardize_by = by,
                              summary = FALSE)
    expect_equal(unname(as.matrix(mixed)), unname(as.matrix(hand)),
                 tolerance = 0, info = by)
    expect_identical(attr(mixed, "standardize_by"), by)
    me <- marginal_effects(fit, effect = "smd", standardize_by = by)
    expect_identical(me$effect, rep("SMD", 2L), info = by)
    expect_equal(me$mean, unname(colMeans(hand)), tolerance = 1e-12,
                 info = by)
  }
  # The default divisor is the pooled SD.
  expect_identical(marginal_effects(fit, effect = "smd"),
                   marginal_effects(fit, effect = "smd",
                                    standardize_by = "pooled"))
})

test_that("a note is reported for the call, a warning for its imputations", {
  # A note shown once per session comes from the first imputation only, so
  # it carries no imputation; a warning names the imputations that raised it.
  run <- function() {
    .mi_lapply(1:3, function(k) {
      if (k == 1L) message("a note shown once per session")
      if (k > 1L) warning("a warning from two imputations")
      k
    })
  }
  expect_message(expect_warning(run(), "^Imputations 2, 3: a warning"),
                 "^a note shown once per session\n?$")
})

# The mixed draws of the rows of `draws` whose columns `keys` equal `row`'s.
.mi_cell <- function(draws, row, keys, column) {
  hit <- Reduce(`&`, lapply(keys, function(k) draws[[k]] == row[[k]]))
  draws[hit, column]
}

test_that("an RMST horizon labels the mixed rows and is not mixed", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_surv_data(imputations(.mi_surv_frame(1),
                                           .mi_surv_frame(2))))
  target <- data.frame(age = c(-0.5, 0.4, 1.1), male = c(0, 1, 1))
  for (nd in list(NULL, target)) {
    draws <- suppressMessages(predict(fit, type = "rmst", newdata = nd,
                                      summary = FALSE))
    rmst <- suppressMessages(predict(fit, type = "rmst", newdata = nd))
    one <- suppressMessages(predict(fit$fits[[1]], type = "rmst",
                                    newdata = nd))
    labels <- c("treatment", "population", "horizon")
    expect_identical(rmst[labels], one[labels])
    for (i in seq_len(nrow(rmst))) {
      v <- .mi_cell(draws, rmst[i, ], c("treatment", "population"), "value")
      expect_length(v, 2L * nrow(fit$fits[[1]]$draws))
      expect_equal(rmst$mean[i], mean(v), tolerance = 1e-12)
      expect_equal(rmst$q97.5[i], unname(stats::quantile(v, 0.975)),
                   tolerance = 1e-12)
    }
  }
  # RMST to two horizons is two estimands.
  g <- fit$fits[[2]]$stan_data$rmst_grid_times
  fit$fits[[2]]$stan_data$rmst_grid_times <- g / 2
  expect_error(suppressMessages(predict(fit, type = "rmst")),
               "different labels or settings", fixed = TRUE)
})

test_that("numeric treatment labels group mixed survival rows", {
  sent <- .mi_mock()
  frame <- function(k) transform(.mi_surv_frame(k), trt = 1)
  fit <- .mi_fit(.mi_surv_data(imputations(frame(1), frame(2)), trt = 0))
  draws <- suppressMessages(predict(fit, summary = FALSE))
  curves <- suppressMessages(predict(fit))
  one <- suppressMessages(predict(fit$fits[[1]]))
  labels <- c("treatment", "population", "time")
  expect_identical(curves[labels], one[labels])
  row <- curves[curves$treatment == 0 & curves$population == "Comparator" &
                  abs(curves$time - 1.02) < 1e-9, ]
  v <- .mi_cell(draws, row, c("treatment", "population"), "t_1.02")
  expect_equal(row$mean, mean(v), tolerance = 1e-12)

  target <- data.frame(age = c(-0.5, 1.1), male = c(0, 1))
  cp_draws <- conditional_predict(fit, newdata = target, summary = FALSE)
  cp <- conditional_predict(fit, newdata = target)
  labels <- c("profile", "treatment", "time")
  expect_identical(cp[labels], conditional_predict(fit$fits[[1]],
                                                   newdata = target)[labels])
  row <- cp[cp$profile == 2 & cp$treatment == 1 &
              abs(cp$time - 1.02) < 1e-9, ]
  v <- .mi_cell(cp_draws, row, c("profile", "treatment"), "t_1.02")
  expect_equal(row$mean, mean(v), tolerance = 1e-12)
})

test_that("an imputed survival fit passes the conditional type to each fit", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_surv_data(imputations(.mi_surv_frame(1),
                                           .mi_surv_frame(2))))
  target <- data.frame(age = c(-0.5, 1.1), male = c(0, 1))
  # The planted draws give a negative Weibull shape, whose log hazard is NaN;
  # only the routing of `type` is checked here.
  curves <- function(object, type) {
    suppressWarnings(conditional_predict(object, newdata = target, type = type,
                                         summary = FALSE))
  }
  surv <- curves(fit, "survival")
  for (type in c("hazard", "cumhaz")) {
    draws <- curves(fit, type)
    expect_identical(draws, structure(
      do.call(rbind, lapply(fit$fits, curves, type = type)),
      imputation = rep(1:2, each = nrow(draws) / 2)
    ), info = type)
    expect_false(isTRUE(all.equal(draws, surv)), info = type)
  }
  expect_error(conditional_predict(fit, type = "rmst"), "not \"rmst\"",
               fixed = TRUE)
})

test_that("the share of medians not reached comes from the mixed draws", {
  sent <- .mi_mock()
  fit <- .mi_fit(.mi_surv_data(imputations(.mi_surv_frame(1),
                                           .mi_surv_frame(2))))
  rev <- .mi_fit(.mi_surv_data(imputations(.mi_surv_frame(2),
                                           .mi_surv_frame(1))))
  target <- data.frame(age = c(-0.5, 0.4, 1.1), male = c(0, 1, 1))
  median <- function(object, nd, summary = TRUE) {
    seen <- list(warning = character(), message = character())
    keep <- function(type) {
      function(c) {
        seen[[type]] <<- c(seen[[type]], conditionMessage(c))
        invokeRestart(paste0("muffle", tools::toTitleCase(type)))
      }
    }
    out <- withCallingHandlers(
      predict(object, type = "median", newdata = nd, summary = summary),
      warning = keep("warning"), message = keep("message")
    )
    c(list(out = out), seen)
  }
  for (nd in list(NULL, target)) {
    draws <- median(fit, nd, summary = FALSE)$out
    got <- median(fit, nd)
    med <- got$out
    for (i in seq_len(nrow(med))) {
      v <- .mi_cell(draws, med[i, ], c("treatment", "population"), "value")
      expect_equal(med$p_not_reached[i], mean(is.na(v)), tolerance = 1e-12)
    }
    expect_identical(median(rev, nd)$out$p_not_reached, med$p_not_reached)
    # A median not reached has its own note, not a warning of dropped draws.
    expect_false(any(grepl("were dropped", got$warning, fixed = TRUE)))
    expect_identical(any(grepl("median not reached", got$message,
                               fixed = TRUE)),
                     any(med$p_not_reached > 0))
  }
  # Imputation 1 never reaches the median and imputation 2 always does.
  expect_identical(median(fit, NULL)$out$p_not_reached, rep(0.5, 4))
})

test_that("an estimate without standard errors is still pooled", {
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2)))
  pooled <- stc(dat, n_boot = 0)
  q <- vapply(pooled$imputations, `[[`, numeric(1), "estimate")
  log_chr <- vapply(pooled$imputations, `[[`, numeric(1), "log_chr")
  expect_false(anyNA(c(q, log_chr)))
  expect_equal(pooled$estimate, mean(q), tolerance = 1e-12)
  expect_equal(pooled$rmst_diff, mean(q), tolerance = 1e-12)
  expect_equal(pooled$log_chr, mean(log_chr), tolerance = 1e-12)
  expect_equal(pooled$chr, exp(mean(log_chr)), tolerance = 1e-12)
  for (nm in c("se", "ci_lower", "ci_upper", "log_chr_se", "log_chr_lower",
               "log_chr_upper")) {
    expect_identical(pooled[[nm]], NA_real_, info = nm)
  }
  tab <- pooled$mi$pooled
  expect_equal(tab$estimate, c(mean(q), mean(log_chr)), tolerance = 1e-12)
  expect_equal(tab$between, c(stats::var(q), stats::var(log_chr)),
               tolerance = 1e-12)
  expect_true(all(is.na(as.matrix(tab[c("within", "total", "df", "lambda",
                                        "lower", "upper")]))))
  printed <- utils::capture.output(print(pooled))
  expect_true(any(grepl(sprintf("RMST Difference: %.4f", mean(q)), printed,
                        fixed = TRUE)))
  expect_true(any(grepl("Point estimate only for estimate, log_chr: no",
                        printed, fixed = TRUE)))
})

test_that("one imputation without a standard error leaves only the estimate", {
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2)))
  set.seed(2026)
  results <- stc(dat, n_boot = 20)$imputations
  # Imputation 2 as if one of its 20 resamples had succeeded.
  results[[2]][c("se", "ci_lower", "ci_upper")] <- list(NA_real_)
  results[[2]]$n_boot_ok <- 1L
  pooled <- mlumr:::.rubin_pool(results, 0.95)
  pooled$data <- dat
  q <- vapply(results, `[[`, numeric(1), "estimate")
  expect_equal(pooled$estimate, mean(q), tolerance = 1e-12)
  expect_identical(c(pooled$se, pooled$ci_lower, pooled$ci_upper),
                   rep(NA_real_, 3))
  # The cumulative hazard ratio has both standard errors and is pooled.
  expect_false(is.na(pooled$log_chr_se))
  printed <- utils::capture.output(summary(pooled))
  expect_true(any(grepl(sprintf("RMST Difference: %.4f", mean(q)), printed,
                        fixed = TRUE)))
  expect_true(any(grepl("Point estimate only for estimate: no standard error in imputation 2",
                        printed, fixed = TRUE)))

  # A missing estimate in one imputation leaves nothing to pool.
  results[[2]][c("estimate", "rmst_diff")] <- list(NA_real_)
  pooled <- mlumr:::.rubin_pool(results, 0.95)
  expect_identical(pooled$estimate, NA_real_)
  expect_identical(pooled$rmst_diff, NA_real_)
  expect_false(is.na(pooled$log_chr))
})

test_that("the between share weighs imputations by their nonmissing draws", {
  # One median reached once in imputation 1, always in imputation 2.
  a <- matrix(c(1, rep(NA, 99)), ncol = 1, dimnames = list(NULL, "x"))
  b <- matrix(rep(3, 100), ncol = 1, dimnames = list(NULL, "x"))
  mix <- mlumr:::.mi_mix_draws(list(a, b), c(0.025, 0.975), warn = FALSE)
  # Neither imputation spreads its own draws, so all spread is between them.
  expect_equal(mix$between_share, 1, tolerance = 1e-12)

  # Against the law of total variance of the nonmissing draws.
  a <- matrix(c(1 + sin(1:30), rep(NA, 70)), ncol = 1,
              dimnames = list(NULL, "x"))
  b <- matrix(2 + 0.5 * cos(1:100), ncol = 1, dimnames = list(NULL, "x"))
  mix <- mlumr:::.mi_mix_draws(list(a, b), c(0.025, 0.975), warn = FALSE)
  v <- c(a[!is.na(a)], b[, 1])
  w <- c(30, 100) / 130
  mj <- c(mean(a, na.rm = TRUE), mean(b))
  spread <- sum(w * (mj - sum(w * mj))^2)
  expect_equal(mix$between_share, spread / mean((v - mean(v))^2),
               tolerance = 1e-12)
  expect_true(mix$between_share > 0 && mix$between_share < 1)
})

test_that("bootstrap counts that differ between imputations print as a range", {
  dat <- .mi_surv_data(imputations(.mi_surv_frame(1), .mi_surv_frame(2)))
  set.seed(2026)
  results <- stc(dat, n_boot = 20)$imputations
  expect_identical(results[[1]]$n_boot_ok, 20L)
  # Imputation 2 as if one RMST resample and two ratio resamples had failed.
  results[[2]][c("n_boot", "n_boot_ok")] <- list(19L, 19L)
  results[[2]]$n_boot_ok_log_chr <- 18L
  pooled <- mlumr:::.rubin_pool(results, 0.95)
  pooled$data <- dat
  expect_false(is.na(pooled$se))
  printed <- utils::capture.output(summary(pooled))
  expect_true(any(grepl("19 to 20 of 20 reps succeeded, 0 to 1 failed",
                        printed, fixed = TRUE)))
  expect_true(any(grepl("SE based on 18 to 20 of 20 resample(s)", printed,
                        fixed = TRUE)))
})

# Data with more than two treatments or studies: an imputed fit takes what
# one fit of that shape takes and refuses what it refuses.
.several_hier <- list(model = "spfa", intercepts = "hierarchical",
                      prior_het = prior_normal(0, 0.5))
.several_relaxed <- list(model = "relaxed", relax = "x1",
                         slope_class = c(A = "k1", B = "k2", C = "k2"),
                         intercepts = "hierarchical",
                         prior_het = prior_normal(0, 0.5))

test_that("imputed second-shape data fit once per imputation and mix", {
  dat <- .several_imputed()
  expect_s3_class(dat, "mlumr_mi_data")
  # The stored specifications keep the environment they were written in.
  same <- function(d) d[setdiff(names(d), "integration_specs")]
  expect_identical(same(dat$imputations[[1L]]), same(.several_imputed(ks = 1)))
  expect_output(print(dat), "Multiply imputed data: 2 imputations")
  expect_identical(utils::capture.output(summary(dat)),
                   utils::capture.output(summary(dat$imputations[[1L]])))
  in_study <- lapply(1:2, function(k) cbind(.mi_frame(k), study = "S1"))
  expect_output(print(set_ipd(imputations(in_study), "trt", "y",
                              c("x1", "x2"), study = "study")),
                "2 imputations of 40 patients")
  sent <- .mi_mock()
  fit <- do.call(.mi_fit, c(list(dat), .several_hier))
  expect_length(sent$calls, 2L)
  # Each fit is the fit to its imputation alone, with the same seed.
  one <- do.call(mlumr, c(list(dat$imputations[[2L]]), .mi_args,
                          .several_hier))
  expect_identical(sent$calls[[3L]], sent$calls[[2L]])
  expect_identical(fit$fits[[2L]]$draws, one$draws)

  s <- .mi_summary(fit)
  # With shared slopes the treatment differences are mixed with the slopes
  # and the between-study SD; the parameters of the QR rotation, the
  # standardized study effects and the population estimands are not.
  expect_setequal(s$parameters$variable,
                  c("beta[1,1]", "beta[1,2]", "tau[1]", "d_trt[1]",
                    "d_trt[2]"))
  tau <- s$parameters[s$parameters$variable == "tau[1]", ]
  hand <- unlist(lapply(fit$fits, function(f) f$draws[["tau[1]"]]))
  expect_equal(tau$mean, mean(hand), tolerance = 1e-12)
  expect_gt(tau$between_var, 0)
  # Each fit centers the covariates at its own mean.
  expect_setequal(s$intercepts$variable, c("mu_0[1]", sprintf("mu[%d]", 1:9)))
  expect_identical(unique(s$intercepts$imputation), 1:2)
  own <- s$intercepts[s$intercepts$imputation == 2L &
                        s$intercepts$variable == "mu[3]", ]
  expect_equal(own$mean, mean(fit$fits[[2L]]$draws[["mu[3]"]]),
               tolerance = 1e-12)

  printed <- utils::capture.output(print(fit))
  expect_true(any(grepl("Imputations: 2, one fit each with seed 77", printed,
                        fixed = TRUE)))
  expect_true(any(grepl("B vs A", printed)))
  expect_true(any(grepl("between-study SD", printed)))
  expect_true(any(grepl("summary() gives them per imputation", printed,
                        fixed = TRUE)))
  expect_false(any(grepl("Index|Comparator", printed)))
  summ <- utils::capture.output(summary(fit))
  expect_true(any(grepl("Sampler diagnostics per imputation", summ)))
  expect_true(any(grepl("Intercepts per imputation", summ)))
  expect_true(any(grepl("S1 (A)", summ, fixed = TRUE)))
  expect_true(any(grepl("x1: shared", summ, fixed = TRUE)))
  expect_true(any(grepl("Identification:", summ, fixed = TRUE)))
  expect_identical(check_diagnostics(fit)$imputation, 1:2)
  priors <- utils::capture.output(prior_summary(fit))
  expect_true(any(grepl("Between-study SD (tau, half-normal", priors,
                        fixed = TRUE)))
})

test_that("the residual SD and the dispersion of the second shape are mixed", {
  names <- c("sigma", "inv_sqrt_phi[1]", "phi[1]", "beta[1,1]", "tau[1]",
             "mu[1]", "mu_0[1]", "d_trt[1]", "z_mu[1]", "beta_tilde[1]",
             "allbeta[1]", "p_pop[1,1]")
  draws <- as.data.frame(matrix(0, 1, length(names),
                                dimnames = list(NULL, names)),
                         check.names = FALSE)
  fit <- structure(list(fits = list(list(draws = draws)), model = "spfa"),
                   class = "mlumr_mi_fit")
  vars <- mlumr:::.mi_variables(fit)
  expect_setequal(vars$fixed, c("sigma", "inv_sqrt_phi[1]", "phi[1]",
                                "beta[1,1]", "tau[1]", "d_trt[1]"))
  expect_setequal(vars$centered, c("mu[1]", "mu_0[1]"))
  fit$model <- "relaxed"
  expect_setequal(mlumr:::.mi_variables(fit)$centered,
                  c("mu[1]", "mu_0[1]", "d_trt[1]"))
})

test_that("second-shape intercepts and relaxed differences mix at a common center", {
  sent <- .mi_mock()
  fit <- do.call(.mi_fit, c(list(.several_imputed()), .several_relaxed))
  s <- .mi_summary(fit)
  # The slopes differ between groups, so a shift of the center moves d_trt.
  expect_true(all(c("d_trt[1]", "d_trt[2]") %in% s$intercepts$variable))
  expect_setequal(s$parameters$variable,
                  c("beta[1,1]", "beta[2,1]", "beta[1,2]", "beta[2,2]",
                    "tau[1]"))
  summ <- utils::capture.output(summary(fit))
  expect_true(any(grepl("x1: k2", summ, fixed = TRUE)))

  raw <- do.call(.mi_fit, c(list(.several_imputed()), .several_relaxed,
                            center = FALSE))
  r <- .mi_summary(raw)
  expect_null(r$intercepts)
  expect_true(all(c("mu[3]", "mu_0[1]", "d_trt[1]") %in%
                    r$parameters$variable))
  mu <- r$parameters[r$parameters$variable == "mu[3]", ]
  hand <- unlist(lapply(raw$fits, function(f) f$draws[["mu[3]"]]))
  expect_equal(mu$mean, mean(hand), tolerance = 1e-12)
  printed <- utils::capture.output(print(raw))
  expect_false(any(grepl("per imputation", printed)))
  expect_true(any(grepl("S6 (C)", printed, fixed = TRUE)))
})

test_that("imputed second-shape data are refused in the words of one imputation", {
  dat <- .several_imputed()
  one <- dat$imputations[[1L]]
  message_of <- function(expr) {
    tryCatch({
      force(expr)
      "no error"
    }, error = conditionMessage)
  }
  # No exported function refuses binary data of this shape any more; the
  # shape guard keeps the words of one imputation for any function that
  # does not take it.
  refused <- list(a_function_not_taking_it = function(x) {
    .require_classic_shape(x, "a_function_not_taking_it")
  })
  for (nm in names(refused)) {
    msg <- message_of(refused[[nm]](dat))
    expect_match(msg, paste0("^", nm, "\\(\\) does not yet support data ",
                             "with more than two treatments"), info = nm)
    expect_identical(msg, message_of(refused[[nm]](one)), info = nm)
  }
  # geom_km() and make_knots() take survival data of this shape; they refuse
  # imputed data as before, and one imputation of these binary data because
  # they draw and place knots for survival data only.
  for (nm in c("geom_km", "make_knots")) {
    fun <- get(nm)
    expect_match(message_of(fun(dat)), paste0(
      "^", nm, "\\(\\) does not take multiply imputed data"
    ), info = nm)
    expect_match(message_of(fun(one)), "survival", info = nm)
  }
  # check_integration() and unnest_integration() take one imputation of
  # this shape, and refuse imputed data as they do for two-treatment data.
  for (nm in c("check_integration", "unnest_integration")) {
    f <- get(nm)
    expect_identical(message_of(f(dat)), sprintf(paste0(
      "%s() does not take multiply imputed data. Call it on one ",
      "imputation, `data$imputations[[k]]`. See ?imputations."
    ), nm), info = nm)
  }
  expect_identical(nrow(check_integration(one, verbose = FALSE)$rows), 7L)
  expect_true(all(c(".study", ".trt") %in% names(unnest_integration(one))))
  # naive() and stc() take one imputation, and pool imputed data of this
  # shape: their table of contrasts, row by row.
  expect_s3_class(naive(one), "mlumr_naive_network")
  expect_s3_class(stc(one, population = "S1"), "mlumr_stc_network")
  expect_identical(attr(naive(dat), "mi")$m, dat$m)
  expect_identical(attr(stc(dat, population = "S1"), "mi")$m, dat$m)
  # compare_populations() takes one imputation of either shape, and refuses
  # imputed data of either shape.
  expect_no_error(compare_populations(one))
  expect_error(compare_populations(dat),
               "compare_populations() does not take multiply imputed data",
               fixed = TRUE)
  # So does check_identification().
  expect_no_error(check_identification(one, model = "spfa", verbose = FALSE))
  expect_error(check_identification(dat, model = "spfa"),
               "check_identification() does not take multiply imputed data",
               fixed = TRUE)
  # One treatment in several studies: mlumr() refuses before any fit.
  sent <- .mi_mock()
  single <- .several_imputed(ipd_trt = c(S1 = "A"), agd_trt = c(S2 = "A"))
  msg <- message_of(do.call(mlumr, c(list(single), .mi_args)))
  expect_match(msg, "^mlumr\\(\\) does not yet support data")
  expect_identical(msg, message_of(do.call(
    mlumr, c(list(single$imputations[[1L]]), .mi_args)
  )))
  expect_length(sent$calls, 0L)
})

test_that("two imputations of second-shape data fit under Stan and mix", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  said <- character()
  fit <- withCallingHandlers(
    do.call(mlumr, c(list(.several_imputed()), .several_hier,
                     list(engine = "rstan", chains = 2, iter = 600,
                          warmup = 300, seed = 2026, refresh = 0,
                          verbose = FALSE))),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("Zhou and Reiter", said, fixed = TRUE)))
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_identical(vapply(fit$fits, function(f) {
    as.numeric(f$sampling_args$seed)
  }, numeric(1)), c(2026, 2026))
  s <- .mi_summary(fit)
  row <- s$parameters[s$parameters$variable == "beta[1,1]", ]
  hand <- c(fit$fits[[1L]]$draws[["beta[1,1]"]],
            fit$fits[[2L]]$draws[["beta[1,1]"]])
  expect_equal(row$mean, mean(hand), tolerance = 1e-12)
  expect_true(all(is.finite(c(s$parameters$between_var,
                              s$parameters$between_share))))
  expect_true(all(s$parameters$between_share >= 0 &
                    s$parameters$between_share <= 1))
  expect_identical(unique(s$intercepts$imputation), 1:2)
  expect_identical(nrow(suppressWarnings(check_diagnostics(fit))), 2L)
  # The estimands need a target population. A missing one is refused as the
  # other arguments of an estimand of an imputed fit are, in the words of
  # imputation 1.
  expect_error(marginal_effects(fit),
               paste0("^Imputation 1 of 2: This fit has several study ",
                      "populations and none is the target by default"))
  expect_error(predict(fit), "^Imputation 1 of 2: This fit has several")
  # With the target named, each summary is computed from the imputations'
  # draws stacked: a prediction, a contrast, a relative effect, and a
  # contrast of the observed arms pooled by their patients.
  mixed_mean <- function(estimand, column) {
    summ <- estimand(fit)
    hand <- unlist(lapply(fit$fits, function(f) {
      estimand(f, summary = FALSE)[[column]]
    }))
    expect_equal(summ$mean[summ$variable == column], mean(hand),
                 tolerance = 1e-12, label = column)
  }
  mixed_mean(function(f, ...) predict(f, population = "S1", ...), "p[A, S1]")
  mixed_mean(function(f, ...) marginal_effects(f, population = "S1", ...),
             "rd[A vs B, S1]")
  mixed_mean(function(f, ...) marginal_effects(f, population = "S1", ...),
             "rr[A vs C, S1]")
  mixed_mean(function(f, ...) {
    marginal_effects(f, population = "S1", effect = "lor",
                     study_effect = "observed", pool = "treatment",
                     weights = "n", ...)
  }, "lor[B vs C, S1]")
})

# A binary marker missing for one of 100 patients with 8 events, completed as
# 0 or 1. A comparator prevalence of 2% puts the standardized risk near 0, so
# a Wald interval would reach below 0 in the imputations that complete it
# as 1.
.mi_rare_frame <- function(marker) {
  i <- seq_len(100)
  x <- as.numeric(i %% 5 == 0)
  x[100] <- marker
  data.frame(trt = "A", y = as.numeric(i %in% c(3, 5, 7, 10, 11, 15, 20, 100)),
             x = x)
}

.mi_rare_data <- function(data) {
  agd <- set_agd(data.frame(trt = "B", n = 120, r = 20, x_mean = 0.02), "trt",
                 outcome_n = "n", outcome_r = "r", cov_means = "x_mean")
  add_integration(combine_data(set_ipd(data, "trt", "y", "x"), agd),
                  n_int = 64, verbose = FALSE, x = distr(qbern, prob = x_mean))
}

# The limits a pooled result reports for each quantity of its table.
.mi_reported_limits <- function(pooled) {
  q <- pooled$mi$pooled$quantity
  limit <- function(nm) {
    v <- pooled[[nm]]
    if (is.numeric(v) && length(v) == 1L) v else NA_real_
  }
  lower <- ifelse(q == "estimate", "ci_lower", paste0(q, "_lower"))
  upper <- ifelse(q == "estimate", "ci_upper", paste0(q, "_upper"))
  data.frame(lower = vapply(lower, limit, numeric(1), USE.NAMES = FALSE),
             upper = vapply(upper, limit, numeric(1), USE.NAMES = FALSE))
}

# The interval ?stc describes for a standardized risk `p` with standard error
# `se` and reference quantile `k`: on the logit, or from the Wald interval
# bounded to [0, 1] at a risk of exactly 0 or 1.
.mi_risk_limits <- function(p, se, k) {
  if (!is.finite(se)) return(c(NA_real_, NA_real_))
  if (p > 0 && p < 1) {
    return(stats::plogis(stats::qlogis(p) +
                           c(-1, 1) * k * se / (p * (1 - p))))
  }
  if (se == 0) return(c(NA_real_, NA_real_))
  c(max(0, p - k * se), min(1, p + k * se))
}

# The same interval for risks pooled by Rubin's rules.
.mi_rubin_risk <- function(p, se) {
  m <- length(p)
  w <- mean(se^2)
  b <- stats::var(p)
  df <- if (b == 0) Inf else (m - 1) * (1 + w / ((1 + 1 / m) * b))^2
  .mi_risk_limits(mean(p), sqrt(w + (1 + 1 / m) * b), stats::qt(0.975, df))
}

test_that("a standardized risk's interval is formed on its logit", {
  z <- stats::qnorm(0.975)
  limits <- function(r) c(r$p_hat_index_lower, r$p_hat_index_upper)
  one <- stc(.mi_data(.mi_frame(1)))
  expect_equal(limits(one),
               .mi_risk_limits(one$p_hat_index, one$p_hat_index_se, z),
               tolerance = 1e-12)
  rare <- stc(.mi_rare_data(.mi_rare_frame(1)))
  expect_equal(limits(rare),
               .mi_risk_limits(rare$p_hat_index, rare$p_hat_index_se, z),
               tolerance = 1e-12)
  expect_true(all(limits(rare) > 0 & limits(rare) < 1))
  expect_identical(rare$rd, rare$p_hat_index - rare$p_comparator)

  # Imputations that complete the marker as 0 or 1: the risk and its
  # standard error are pooled on the risk scale.
  marker <- c(0, 1, 0, 1, 1)
  each <- lapply(marker, function(v) stc(.mi_rare_data(.mi_rare_frame(v))))
  pooled <- stc(.mi_rare_data(imputations(lapply(marker, .mi_rare_frame))))
  p <- vapply(each, `[[`, numeric(1), "p_hat_index")
  se <- vapply(each, `[[`, numeric(1), "p_hat_index_se")
  expect_equal(pooled$p_hat_index, mean(p), tolerance = 1e-12)
  expect_equal(limits(pooled), .mi_rubin_risk(p, se), tolerance = 1e-12)
  expect_true(all(limits(pooled) > 0 & limits(pooled) < 1))
  expect_equal(pooled$rd, pooled$p_hat_index - pooled$p_comparator,
               tolerance = 1e-12)
  expect_identical(pooled$mi$pooled[c("lower", "upper")],
                   .mi_reported_limits(pooled))

  # Identical imputations give the complete-data interval.
  same <- stc(.mi_rare_data(imputations(rep(list(.mi_rare_frame(1)), 3))))
  expect_equal(limits(same), limits(rare), tolerance = 1e-12)
})

test_that("a pooled risk at 0 or 1 or without spread keeps the same interval", {
  z <- stats::qnorm(0.975)
  risk <- function(p, se) {
    lim <- .mi_risk_limits(p, se, z)
    list(estimate = 0, se = 1, ci_lower = -z, ci_upper = z,
         p_hat_index = p, p_hat_index_se = se,
         p_hat_index_lower = lim[1L], p_hat_index_upper = lim[2L])
  }
  pool <- function(...) mlumr:::.rubin_pool(list(...), 0.95)
  limits <- function(out) c(out$p_hat_index_lower, out$p_hat_index_upper)
  # The same risk with different standard errors: no spread between the
  # imputations, so the normal quantile.
  expect_equal(limits(pool(risk(0.02, 0.015), risk(0.02, 0.02))),
               .mi_risk_limits(0.02, sqrt((0.015^2 + 0.02^2) / 2), z),
               tolerance = 1e-12)
  # A risk of 0 in one imputation stays in the pool on the risk scale.
  expect_equal(limits(pool(risk(0, 0), risk(0.03, 0.02))),
               .mi_rubin_risk(c(0, 0.03), c(0, 0.02)), tolerance = 1e-12)
  # A pooled risk of exactly 0 has no logit: the Wald interval from 0.
  expect_equal(limits(pool(risk(0, 0.01), risk(0, 0.02))),
               c(0, z * sqrt((0.01^2 + 0.02^2) / 2)), tolerance = 1e-12)
  # With no variance at all, an interior risk is its own interval and a
  # risk of 0 has none, which is still a pooled result.
  expect_identical(limits(pool(risk(0.3, 0), risk(0.3, 0))), c(0.3, 0.3))
  out <- pool(risk(0, 0), risk(0, 0))
  expect_identical(limits(out), c(NA_real_, NA_real_))
  expect_false(any(grepl("^p_hat_index", out$mi$unpooled)))
  # A standard error missing in one imputation leaves the point estimate.
  out <- pool(risk(0.03, NA_real_), risk(0.05, 0.02))
  expect_equal(out$p_hat_index, 0.04, tolerance = 1e-12)
  expect_identical(limits(out), c(NA_real_, NA_real_))
})

test_that("the pooling table reports the limits the result reports", {
  pooled <- naive(.mi_data(.mi_three()))
  # The arms' exact intervals are shared by every imputation and kept.
  expect_identical(pooled$mi$pooled[c("lower", "upper")],
                   .mi_reported_limits(pooled))
  # The standardized mean or rate and the comparator's report no interval.
  for (family in c("normal", "poisson")) {
    pooled <- stc(.mi_family_data(imputations(.mi_family_frame(1),
                                              .mi_family_frame(2),
                                              .mi_family_frame(3)), family))
    expect_identical(pooled$mi$pooled[c("lower", "upper")],
                     .mi_reported_limits(pooled), info = family)
  }
})

test_that("imputed data or a fit given inline is evaluated once", {
  sent <- .mi_mock()
  n <- 0
  counted <- function(x) {
    n <<- n + 1
    x
  }
  dat <- .mi_data(.mi_three())
  # Piped from the data through the fit to an estimand: one fit per
  # imputation, and the data evaluated once.
  suppressWarnings(
    counted(dat) |>
      mlumr(engine = "rstan", chains = 1, iter = 40, warmup = 20, seed = 77,
            refresh = 0, verbose = FALSE) |>
      marginal_effects()
  )
  expect_identical(c(n, length(sent$calls)), c(1, 3L))
  fit <- suppressWarnings(do.call(mlumr, c(list(dat), .mi_args)))
  for (f in list(marginal_effects, conditional_effects, predict,
                 conditional_predict)) {
    n <- 0
    f(counted(fit))
    counted(fit) |> f()
    expect_identical(n, 2)
  }
  n <- 0
  naive(counted(dat))
  counted(dat) |> naive()
  stc(counted(dat))
  counted(dat) |> stc()
  expect_identical(n, 4)
  # A stochastic preparation piped on is drawn once, so a seed reproduces
  # the result of the assigned data.
  prepare <- function() {
    .mi_data(imputations(lapply(1:3, function(k) {
      d <- .mi_frame(k)
      d$x1 <- d$x1 + stats::rnorm(nrow(d), sd = 0.1)
      d
    })))
  }
  set.seed(2026)
  assigned <- prepare()
  set.seed(2026)
  expect_identical(prepare() |> stc(), stc(assigned))
})

test_that("an infinite or unavailable Rhat is reported as it is", {
  sent <- .mi_mock()
  fit <- suppressWarnings(do.call(mlumr, c(list(.mi_data(.mi_three())),
                                           .mi_args)))
  # Chains that did not mix in imputation 2, a finite maximum in imputation
  # 3, and no finite bulk ESS in imputation 1.
  fit$fits[[2L]]$summary$Rhat[1L] <- Inf
  fit$fits[[3L]]$summary$Rhat[2L] <- 1.2
  fit$fits[[1L]]$summary$n_eff <- Inf
  tab <- suppressWarnings(check_diagnostics(fit))
  expect_identical(tab$max_rhat, c(1, Inf, 1.2))
  expect_identical(tab$min_ess_bulk, c(Inf, 1000, 1000))
  expect_identical(.mi_summary(fit)$diagnostics$max_rhat, c(1, Inf, 1.2))
  expect_output(print(fit), "max Rhat over imputations: Inf", fixed = TRUE)
  # No Rhat at all is unavailable, not a number.
  for (k in 1:3) fit$fits[[k]]$summary$Rhat <- NA_real_
  expect_output(print(fit), "max Rhat over imputations: unavailable",
                fixed = TRUE)
})

test_that("the shapes of a shape regression are mixed at one profile", {
  # Two imputations whose fits hold one curve, shape(x) = 2 exp(b' x), at
  # other centers: nothing differs between them but the center.
  b <- c(age = log(2), male = -0.3)
  curve <- function(engine, model_name, stan_data, ...) {
    r <- .capture_backend_result(.program_variable_names(model_name,
                                                         stan_data))
    r$draws <- r$draws[rep(1L, 4L), ]
    r$chain_ids <- rep(1L, 4L)
    j <- stan_data$aux_cov
    size <- c(0.9, 1, 1, 1.1)
    for (which in c("aux", "aux2")) {
      slope <- b[j] * if (which == "aux") 1 else 0.5
      at <- exp(sum(stan_data$cov_center[j] * slope))
      shapes <- grep(sprintf("^%s_(val|of_mu)", which), names(r$draws),
                     value = TRUE)
      r$draws[shapes] <- 2 * at * size
      for (k in seq_along(j)) {
        v <- sprintf("beta_%s[%d]", which, k)
        if (v %in% names(r$draws)) r$draws[[v]] <- slope[[k]]
      }
    }
    r
  }
  local_mocked_bindings(.mlumr_fit_backend = curve, .package = "mlumr")
  shifted <- function(k) {
    d <- .mi_surv_frame(1)
    d$age <- d$age + 0.7 * k
    d
  }
  fit <- function(dat, ...) {
    suppressWarnings(suppressMessages(mlumr(
      dat, distribution = "gengamma", ..., chains = 1, iter = 8, warmup = 4,
      seed = 2026, refresh = 0, verbose = FALSE
    )))
  }
  data <- .mi_surv_data(imputations(shifted(0), shifted(1)))
  for (reg in list(~ age, ~ age + male)) {
    mixed <- fit(data, aux_regression = reg)
    centers <- vapply(mixed$fits, function(f) f$stan_data$cov_center,
                      numeric(2))
    j <- mixed$fits[[1L]]$stan_data$aux_cov
    expect_false(isTRUE(all.equal(centers[1L, 1L], centers[1L, 2L])))
    tab <- .mi_tables(mixed, 0.5)$parameters
    row <- function(v) tab[tab$variable == v, ]
    want <- 2 * exp(sum(rowMeans(centers)[j] * b[j]))
    expect_equal(row("aux_val")$mean, want, tolerance = 1e-12)
    expect_lt(row("aux_val")$between_share, 1e-20)
    expect_equal(row("aux2_val")$mean, 2 * sqrt(want / 2), tolerance = 1e-12)
    expect_output(summary(mixed), "Shapes (aux_val) at age = ", fixed = TRUE)
  }
  # At one center the draws are mixed as they are.
  same <- fit(data, aux_regression = ~ age, center = FALSE)
  expect_null(.mi_shape_profile(same))
  tab <- .mi_tables(same, 0.5)$parameters
  expect_equal(tab$mean[tab$variable == "aux_val"],
               mean(same$fits[[1L]]$draws$aux_val), tolerance = 1e-12)
  # Without the coefficients the shapes cannot be moved, so none is mixed.
  mixed$fits <- lapply(mixed$fits, function(f) {
    f$draws <- f$draws[!startsWith(names(f$draws), "beta_aux")]
    f
  })
  expect_false(any(grepl("^aux", .mi_tables(mixed, 0.5)$parameters$variable)))
  expect_null(.mi_shape_profile(fit(data)))
})
