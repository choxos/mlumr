# mlumr() on ordered categorical data: the Stan data it sends the ordered
# program, the family's default priors, the cut point sets, the check of the
# intercepts and cut points, what the fit stores, and the functions that do
# not read ordered fits yet. The backend is mocked; the program binds the
# data it is sent (.program_variable_names()).

.om_layouts <- list(
  study = list(model = "spfa"),
  relaxed = list(model = "relaxed", intercepts = "treatment"),
  treatment = list(model = "spfa", intercepts = "treatment"),
  hierarchical = list(model = "spfa", intercepts = "hierarchical",
                      prior_het = prior_normal(0, 0.5)),
  classes = list(model = "relaxed", intercepts = "treatment",
                 slope_class = c(A = "k1", B = "k2", C = "k2")),
  per_treatment = list(model = "spfa", cutpoints = "treatment"),
  qr = list(model = "spfa", qr = TRUE),
  probit = list(model = "spfa", link = "probit"),
  cloglog = list(model = "relaxed", intercepts = "treatment",
                 link = "cloglog", cutpoints = "treatment")
)

test_that("mlumr() sends the ordered program the declared data and the layout", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  outcomes <- .ordered_stan_outcomes(dat)
  for (nm in names(.om_layouts)) {
    args <- .om_layouts[[nm]]
    got <- do.call(.om_fit, c(list(dat), args))
    sd <- got$stan_data
    expect_identical(got$model_name, "mlumr_ordered", label = nm)
    expect_identical(sd[names(outcomes)], outcomes, label = nm)
    expect_identical(sd$link, match(args$link %||% "logit",
                                    c("logit", "probit", "cloglog")),
                     label = nm)
    expect_identical(sd$cut_per_treatment,
                     as.integer(identical(args$cutpoints, "treatment")),
                     label = nm)
    expect_identical(sd$prior_gap_dirichlet, 1L, label = nm)
    expect_identical(sd$qr, as.integer(isTRUE(args$qr)), label = nm)
    # The layout's own fields, as the general layout sends them.
    fields <- .layout_stan_fields(got$fit$layout)
    expect_identical(sd[names(fields)], fields, label = nm)
    expect_identical(sd$n_effect, 0L, label = nm)
    expect_identical(sd$n_delta, 0L, label = nm)
    # The program's draws, kept under its own names.
    vars <- names(got$fit$draws)
    expect_true(all(c("cut[1,2]", "log_mass_pop[1,1,1]",
                      "log_exceed_pop[1,1,1]", "log_below_pop[1,1,1]",
                      "log_lik_ipd[1]", "log_lik_agd[1]") %in% vars),
                label = nm)
    n_set <- if (identical(args$cutpoints, "treatment")) 3L else 1L
    expect_identical(sum(grepl("^cut\\[", vars)), n_set * 3L, label = nm)
  }
})

test_that("an intercept prior left at its default is the family's own", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  for (link in c("logit", "probit", "cloglog")) {
    d <- .ordered_default_priors(4L, link)
    got <- .om_fit(dat, model = "spfa", link = link)
    expect_identical(got$stan_data$prior_intercept_mean,
                     d$intercept_location, label = link)
    expect_identical(got$stan_data$prior_intercept_sd, d$intercept_sd,
                     label = link)
    expect_identical(got$stan_data$prior_intercept_dist, 0L, label = link)
    expect_identical(got$fit$priors$intercept,
                     .ordered_default_prior_intercept(4L, link), label = link)
    expect_identical(d$intercept_location, .ordered_anchor(4L, link)$eta,
                     label = link)
  }
  # A prior given is used as given, even one equal to the generic default.
  generic <- .om_fit(dat, model = "spfa",
                     prior_intercept = default_prior_intercept())
  expect_identical(generic$stan_data$prior_intercept_mean,
                   default_prior_intercept()$mean)
  expect_identical(generic$stan_data$prior_intercept_sd,
                   default_prior_intercept()$sd)
  own <- .om_fit(dat, model = "spfa", prior_intercept = prior_student_t(3, 1, 2))
  expect_identical(own$stan_data[c("prior_intercept_mean",
                                   "prior_intercept_sd",
                                   "prior_intercept_dist",
                                   "prior_intercept_df")],
                   list(prior_intercept_mean = 1, prior_intercept_sd = 2,
                        prior_intercept_dist = 1L, prior_intercept_df = 3))
})

test_that("two categories take the priors of the binary fit of the same data", {
  skip_if_not_installed("rstan")
  for (link in c("logit", "probit", "cloglog")) {
    expect_identical(
      .ordered_default_priors(2L, link),
      list(intercept_location = default_prior_intercept()$mean,
           intercept_sd = default_prior_intercept()$sd),
      label = link
    )
  }
  counts <- matrix(c(20, 15, 11, 9, 25, 30, 14, 10), 4L)
  dat <- .om_data(2L, agd = counts)
  # The binary twin: `mild` is the event.
  ipd_df <- dat$ipd$data
  ipd_df$y <- as.integer(ipd_df$.outcome == 2L)
  ipd_df$trt <- as.character(ipd_df$.trt)
  ipd_df$study <- as.character(ipd_df$.study)
  agd_df <- data.frame(trt = c("B", "C", "C", "A"),
                       study = c("S2", "S3", "S5", "S6"),
                       n = rowSums(counts), r = counts[, 2L],
                       x_mean = c(0.2, -0.1, 0, 0.1), x_sd = 1)
  binary <- suppressWarnings(add_integration(
    combine_data(
      set_ipd(ipd_df, "trt", "y", "x", study = "study"),
      set_agd(agd_df, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = "x_mean", cov_sds = "x_sd", study = "study")
    ),
    n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  priors <- function(sd) {
    sd[grepl("^prior_(intercept|slope|trt|het)_", names(sd))]
  }
  for (link in c("logit", "probit", "cloglog")) {
    args <- list(model = "spfa", intercepts = "hierarchical", link = link,
                 prior_het = prior_normal(0, 0.5))
    ord <- do.call(.om_fit, c(list(dat), args))
    bin <- do.call(.om_fit, c(list(binary), args))
    expect_identical(ord$stan_data$n_cat, 2L)
    expect_identical(priors(ord$stan_data), priors(bin$stan_data),
                     label = link)
    expect_identical(ord$fit$priors$intercept, bin$fit$priors$intercept,
                     label = link)
    expect_identical(ord$fit$priors$trt, bin$fit$priors$trt, label = link)
  }
})

test_that("hierarchical ordered fits take the package's treatment prior", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  got <- .om_fit(dat, model = "spfa", intercepts = "hierarchical",
                 link = "cloglog", prior_het = prior_normal(0, 0.5))
  expect_identical(got$stan_data$prior_trt_mean, default_prior_trt()$mean)
  expect_identical(got$stan_data$prior_trt_sd, default_prior_trt()$sd)
  expect_identical(got$fit$priors$trt, default_prior_trt())
  given <- .om_fit(dat, model = "spfa", intercepts = "hierarchical",
                   prior_trt = prior_normal(0, 1.25),
                   prior_het = prior_normal(0, 0.5))
  expect_identical(given$stan_data$prior_trt_sd, 1.25)
  # prior_het has no default here either.
  expect_error(.om_fit(dat, model = "spfa", intercepts = "hierarchical"),
               "needs `prior_het`.*It has no default")
})

test_that("prior_aux is the gap prior of an ordered fit", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  half <- .om_fit(dat, model = "spfa", prior_aux = prior_normal(0, 0.7))
  expect_identical(
    half$stan_data[c("prior_gap_dirichlet", "prior_aux_location",
                     "prior_aux_scale", "prior_aux_dist")],
    list(prior_gap_dirichlet = 0L, prior_aux_location = 0,
         prior_aux_scale = 0.7, prior_aux_dist = 0L)
  )
  expect_identical(half$fit$priors$aux, prior_normal(0, 0.7))
  expect_identical(half$fit$priors$gap_resolved,
                   list(type = "independent", prior = prior_normal(0, 0.7)))
  expo <- .om_fit(dat, model = "spfa", prior_aux = prior_exponential(2))
  expect_identical(expo$stan_data$prior_aux_dist, 2L)
  expect_identical(expo$stan_data$prior_aux_scale, 0.5)
  dirichlet <- .om_fit(dat, model = "spfa")
  expect_null(dirichlet$fit$priors$aux)
  expect_identical(dirichlet$fit$priors$gap_resolved,
                   list(type = "dirichlet",
                        anchor_eta = .ordered_anchor(4L, "logit")$eta,
                        anchor_q = 0.75))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_warning(
    suppressMessages(.several_fit(dat, model = "spfa",
                                  prior_smooth = prior_normal(0, 1))),
    "ignored for family = 'ordered'"
  )
  expect_error(.om_fit(dat, model = "spfa", prior_aux = list(1)),
               "prior_aux")
})

test_that("`cutpoints` is checked and refused for other families", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  expect_error(.om_fit(dat, model = "spfa", cutpoints = "arm"),
               "`cutpoints` must be \"shared\".*or \"treatment\"")
  expect_error(.om_fit(dat, model = "spfa", cutpoints = NA_character_),
               "`cutpoints` must be")
  sim <- .sim_several("binomial", "study")
  expect_error(.om_fit(sim$data, model = "spfa", cutpoints = "shared"),
               "`cutpoints` applies to family = \"ordered\" only")
  expect_error(.om_fit(dat, model = "spfa", agd_likelihood = "binomial2"),
               "likelihood of binary aggregate rows.*family = \"ordered\"")
})

test_that("an ordered fit refuses `aux_regression` as the other families do", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  msg <- "`aux_regression` is only used for family = 'survival'"
  expect_error(.om_fit(dat, model = "spfa", aux_regression = ~ x), msg,
               fixed = TRUE)
  # Its priors alone are ignored with the warning the other families give.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_warning(
    suppressMessages(.several_fit(dat, model = "spfa",
                                  prior_aux_reg = prior_normal(0, 1))),
    "`prior_aux_reg` / `prior_aux_reg_smooth` are ignored for non-survival",
    fixed = TRUE
  )
})

test_that("the study intercepts of an ordered fit read as the first exceedance", {
  skip_if_not_installed("rstan")
  fit <- .om_fit(.om_data(), model = "spfa", intercepts = "hierarchical",
                 prior_het = prior_normal(0, 0.5))$fit
  link <- suppressWarnings(plot_study_intercepts(fit))
  resp <- suppressWarnings(plot_study_intercepts(fit, scale = "response"))
  expect_identical(link$labels$y,
                   "Study intercept (logit scale, at the covariate center)")
  # The first cut point is 0, so the inverse link of an intercept is the
  # probability of at least the second category at the center.
  expect_identical(resp$labels$y, paste0("Study intercept (probability of ",
                                         "at least mild, at the covariate ",
                                         "center)"))
  expect_equal(resp$data$median, stats::plogis(link$data$median),
               tolerance = 1e-12)
})

test_that("intercepts and cut points that no boundary ties to 0 are refused", {
  skip_if_not_installed("rstan")
  # The rows of C merge `moderate` into `mild`: with a set per treatment,
  # the cut point between them is free in C's set.
  agd <- matrix(c(20, 15, 11, 9, 25, 30, 14, 10, 15, NA, NA, 8, 10, 12, 7, 5),
                4L)
  dat <- .om_data(agd = agd)
  expect_error(.om_fit(dat, model = "spfa", cutpoints = "treatment"),
               paste0("No patient and no reported boundary of an aggregate ",
                      "row ties the cut point between `mild` and `moderate` ",
                      "of C to the boundary between `none` and `mild`"))
  expect_s3_class(.om_fit(dat, model = "spfa")$fit, "mlumr_fit")
  # C's rows report only `none` or `mild` against the rest: its intercept and
  # its cut point between `mild` and `moderate` move together.
  agd2 <- matrix(c(20, 15, 11, 9, 25, NA, NA, 10, 15, 30, 9, 8, 10, NA, NA, 5),
                 4L)
  dat2 <- .om_data(agd = agd2)
  expect_error(.om_fit(dat2, model = "spfa", intercepts = "treatment",
                       cutpoints = "treatment"),
               paste0("the intercept of C, the cut point between `mild` ",
                      "and `moderate` of C"), fixed = TRUE)
  expect_error(.om_fit(dat2, model = "spfa", intercepts = "treatment",
                       cutpoints = "treatment"),
               "are fixed only relative to one another")
})

test_that("ordered rows weigh in the covariate center by their patients", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  got <- .om_fit(dat, model = "spfa")
  ipd_x <- dat$ipd$data$x
  n <- rowSums(.ordered_stan_outcomes(dat)$r_agd)
  means <- dat$agd$data$x_mean
  expect_equal(unname(got$stan_data$cov_center),
               (sum(ipd_x) + sum(n * means)) / (length(ipd_x) + sum(n)),
               tolerance = 1e-12)
  expect_identical(.agd_center_weights(got$stan_data, "ordered", 4L),
                   as.numeric(got$stan_data$n_agd))
})

test_that("the fit stores what a refit replays, and the replay is the fit", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  got <- .om_fit(dat, model = "spfa", cutpoints = "treatment", link = "probit",
                 prior_aux = prior_normal(0, 2))
  fit <- got$fit
  expect_identical(fit$categories, .om_cats)
  expect_identical(fit$cutpoints, "treatment")
  expect_identical(fit$link, "probit")
  expect_identical(fit$family, "ordered")
  expect_identical(fit$priors$intercept_resolved,
                   .ordered_default_prior_intercept(4L, "probit"))
  args <- .refit_args(fit, verbose = FALSE)
  expect_identical(args$cutpoints, "treatment")
  expect_identical(args$prior_aux, prior_normal(0, 2))
  expect_identical(args$prior_intercept,
                   .ordered_default_prior_intercept(4L, "probit"))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  args$refresh <- 0
  suppressMessages(suppressWarnings(do.call(mlumr, args)))
  expect_identical(env$stan_data, got$stan_data)
})

test_that("an ordered fit prints its categories and cut points", {
  skip_if_not_installed("rstan")
  fit <- .om_fit(.om_data(), model = "spfa", cutpoints = "treatment")$fit
  out <- capture.output(print(fit))
  expect_true(any(grepl("Categories (4, lowest to highest): none < mild < ",
                        out, fixed = TRUE)))
  expect_true(any(grepl("one set per treatment (cutpoints = \"treatment\")",
                        out, fixed = TRUE)))
  expect_true(any(grepl("cut\\[3,3\\] +C: moderate \\| severe", out)))
  expect_true(any(grepl("do not read ordered fits yet", out, fixed = TRUE)))
  full <- capture.output(summary(fit))
  expect_true(any(grepl("reads each aggregate row at the boundaries it",
                        full, fixed = TRUE)))
  expect_true(any(grepl("check_identification()", full, fixed = TRUE)))
  expect_false(any(grepl("as one mean", full, fixed = TRUE)))
})

test_that("the functions that do not read ordered fits yet refuse them by name", {
  skip_if_not_installed("rstan")
  fit <- .om_fit(.om_data(), model = "spfa")$fit
  calls <- list(
    predict = function() predict(fit),
    marginal_effects = function() marginal_effects(fit),
    conditional_effects = function() conditional_effects(fit),
    conditional_predict = function() conditional_predict(fit),
    posterior_ranks = function() posterior_ranks(fit, lower_better = TRUE),
    posterior_rank_probs = function() {
      posterior_rank_probs(fit, lower_better = TRUE)
    },
    fitted_rate = function() fitted_rate(fit),
    bayes_R2 = function() bayes_R2(fit),
    loo_R2 = function() loo_R2(fit),
    loo_predictive_metric = function() loo::loo_predictive_metric(fit),
    calculate_dic = function() calculate_dic(fit),
    integration_sensitivity = function() integration_sensitivity(fit),
    prior_sensitivity = function() prior_sensitivity(fit),
    plot_prior_posterior = function() plot_prior_posterior(fit),
    prior_summary = function() prior_summary(fit),
    check_binomial2 = function() check_binomial2(fit)
  )
  for (nm in names(calls)) {
    expect_error(calls[[nm]](),
                 paste0("^", nm, "\\(\\) does not read fits of ordered ",
                        "categorical outcomes yet\\.$"),
                 label = nm)
  }
  expect_error(calculate_loo(fit, unit = "study"),
               "calculate_loo\\(\\) does not read fits of ordered.*by study")
  expect_error(calculate_waic(fit, unit = "study"),
               "calculate_waic\\(\\) does not read fits of ordered.*by study")
  expect_error(calculate_loo(fit, moment_match = TRUE),
               "calculate_loo\\(\\) does not moment match fits of ordered")
  expect_error(compare_models(fit, fit),
               "calculate_dic\\(\\) does not read fits of ordered")
})

test_that("the observation, arm and aggregate scores sum the program's terms", {
  skip_if_not_installed("rstan")
  skip_if_not_installed("loo")
  fit <- .om_fit(.om_data(), model = "spfa")$fit
  set.seed(2026)
  S <- 40L
  ll <- grep("^log_lik_", names(fit$draws), value = TRUE)
  draws <- as.data.frame(matrix(-stats::rexp(S * length(ll)), S,
                                dimnames = list(NULL, ll)), optional = TRUE)
  fit$draws <- draws
  fit$chain_ids <- rep(1:2, each = S / 2L)
  obs <- .log_lik_by_unit(fit, "observation")
  expect_identical(unname(obs), unname(as.matrix(draws)))
  # Each patient is a unit; an aggregate arm's score is the sum of its
  # rows' terms.
  arm <- .log_lik_by_unit(fit, "arm")
  expect_identical(ncol(arm), fit$stan_data$n_ipd +
                     length(unique(fit$layout$arm_agd)))
  expect_equal(rowSums(arm), rowSums(as.matrix(draws)), tolerance = 1e-12)
  agg <- .log_lik_by_unit(fit, "aggregate")
  expect_equal(rowSums(agg), rowSums(as.matrix(draws)), tolerance = 1e-12)
  expect_s3_class(suppressWarnings(calculate_loo(fit)), "psis_loo")
  expect_s3_class(suppressWarnings(calculate_loo(fit, unit = "aggregate")),
                  "psis_loo")
  expect_s3_class(suppressWarnings(calculate_waic(fit, unit = "arm")),
                  "waic")
})

test_that("the scoring identity of an ordered fit holds its mask and labels", {
  skip_if_not_installed("rstan")
  fit <- .om_fit(.om_data(), model = "spfa")$fit
  units <- .scoring_units(fit)
  expect_true(all(c("r_agd[,2]", "reported[,2]") %in% names(units$table)))
  expect_identical(units$whole[["the outcome categories"]], .om_cats)
  merged <- fit
  merged$stan_data$reported[1L, 2L] <- 0L
  merged$stan_data$r_agd[1L, 1L] <- merged$stan_data$r_agd[1L, 1L] +
    merged$stan_data$r_agd[1L, 2L]
  merged$stan_data$r_agd[1L, 2L] <- 0L
  expect_false(identical(.scoring_units(merged)$table, units$table))
})

test_that("an ordered fit takes a declared categorical group, ordered or nominal", {
  skip_if_not_installed("rstan")
  n_int <- 32L
  for (ordered in c(TRUE, FALSE)) {
    lab <- if (ordered) "ordered group" else "nominal group"
    dat <- .om_group_data(ordered, n_int)
    got <- .om_fit(dat, model = "spfa")
    sd <- got$stan_data
    X <- dat$integration_points
    # The program is sent the points of the declaration, centered as every
    # covariate is, and the patients' indicators as given.
    expect_identical(dimnames(sd$X_int)[[3L]], c("x", "g2", "g3"), label = lab)
    expect_equal(unname(sd$X_int), unname(sweep(X, 3L, sd$cov_center)),
                 tolerance = 1e-12, label = lab)
    covs <- as.matrix(dat$ipd$data[, c("x", "g2", "g3")])
    expect_equal(unname(sd$X_ipd), unname(sweep(covs, 2L, sd$cov_center)),
                 tolerance = 1e-12, label = lab)
    # Every point holds one level: indicators 0 or 1, never two at 1.
    ind <- X[, , c("g2", "g3"), drop = FALSE]
    expect_true(all(ind == 0 | ind == 1), label = lab)
    expect_true(all(ind[, , 1L] + ind[, , 2L] <= 1), label = lab)
    # Each level's share is within 1 / n_int of the row's declaration, and
    # for an ordered group each cumulative share within 1 / (2 n_int).
    p2 <- dat$agd$data$g2_mean
    p3 <- dat$agd$data$g3_mean
    s2 <- rowMeans(X[, , "g2"])
    s3 <- rowMeans(X[, , "g3"])
    expect_true(all(abs(s2 - p2) <= 1 / n_int + 1e-12), label = lab)
    expect_true(all(abs(s3 - p3) <= 1 / n_int + 1e-12), label = lab)
    if (ordered) {
      ref <- 1 - s2 - s3
      expect_true(all(abs(ref - (1 - p2 - p3)) <= 1 / (2 * n_int) + 1e-12),
                  label = lab)
      expect_true(all(abs(ref + s2 - (1 - p3)) <= 1 / (2 * n_int) + 1e-12),
                  label = lab)
    }
    # The outcome is the ordered data's own, untouched by the group.
    expect_identical(sd[names(.ordered_stan_outcomes(dat))],
                     .ordered_stan_outcomes(dat), label = lab)
    expect_identical(got$model_name, "mlumr_ordered", label = lab)
  }
})

test_that("a table by the levels of a group on ordered rows is refused by name", {
  fr <- .om_group_frames()
  rows <- fr$agd[c(1L, 1L, 1L, 1L), ]
  rows$sub <- c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"')
  rows[2:4, c("x_mean", "x_sd", "g2_mean", "g3_mean")] <- NA
  rows[2:4, paste0("c", 1:4)] <- c(10, 6, 4, 2, 5, 4, 3, 3, 3, 1, 2, 1)
  expect_error(
    set_agd(rows, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
            categories = .om_cats,
            cov_means = c("x_mean", "g2_mean", "g3_mean"),
            cov_sds = c("x_sd", NA, NA), study = "study", subgroup = "sub",
            subgroup_categorical = "g"),
    "Subgroup tables (`subgroup`) do not take ordered rows yet.",
    fixed = TRUE
  )
})

test_that("multiply imputed ordered data are fitted imputation by imputation", {
  skip_if_not_installed("rstan")
  frame <- function(k, trt, study, n) {
    i <- seq_len(n)
    data.frame(trt = trt, study = study,
               x = round(sin(1.3 * i + n) + 0.1 * k, 3),
               y = .om_cats[(i %% 4L) + 1L])
  }
  ipd <- lapply(list(c("A", "S1", 40), c("B", "S4", 30)), function(a) {
    set_ipd(imputations(lapply(1:2, frame, trt = a[[1]], study = a[[2]],
                               n = as.integer(a[[3]]))),
            "trt", "y", "x", family = "ordered", study = "study",
            categories = .om_cats)
  })
  agd_df <- data.frame(trt = c("B", "C", "C"), study = c("S2", "S3", "S5"),
                       c1 = c(20, 15, 11), c2 = c(25, NA, 14),
                       c3 = c(15, 30, 9), c4 = c(10, 12, 7),
                       x_mean = c(0.2, -0.1, 0), x_sd = 1)
  agd <- set_agd(agd_df, "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = .om_cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  got <- .om_fit(dat, model = "spfa", cutpoints = "treatment")
  fit <- got$fit
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_identical(fit$family, "ordered")
  expect_identical(got$model_name, "mlumr_ordered")
  expect_identical(got$stan_data$cut_per_treatment, 1L)
  expect_identical(fit$fits[[2L]]$cutpoints, "treatment")
  expect_output(print(fit), "Cut points")
  expect_error(predict(fit), "^predict\\(\\) does not read fits of ordered")
  expect_error(prior_summary(fit),
               "^prior_summary\\(\\) does not read fits of ordered")
})

test_that("the resolution check rebuilds an ordered fit's Stan data", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  outcome <- c("n_cat", "y_ipd", "r_agd", "reported", "n_agd",
               "cut_per_treatment", "prior_gap_dirichlet",
               "prior_aux_location", "prior_aux_scale", "prior_aux_dist",
               "prior_intercept_mean", "prior_intercept_sd", "link")
  for (args in list(
    list(model = "spfa"),
    list(model = "spfa", cutpoints = "treatment", link = "probit",
         prior_aux = prior_normal(0, 2)),
    list(model = "spfa", intercepts = "hierarchical", link = "cloglog",
         prior_het = prior_normal(0, 0.5)),
    list(model = "relaxed", intercepts = "treatment", qr = TRUE)
  )) {
    fit <- do.call(.om_fit, c(list(dat), args))$fit
    # The family the check rebuilds is known by name.
    expect_true(.resolution_known_family(fit))
    rebuilt <- .resolution_stan_data(fit, fit$data)
    expect_length(.resolution_fields_differ(rebuilt, fit$stan_data), 0L)
    fine <- .resolution_fine_data(fit, 2L * fit$data$n_int)
    expect_identical(fine$stan_data[outcome], fit$stan_data[outcome])
    expect_identical(dim(fine$stan_data$X_int)[2L], 2L * fit$data$n_int)
    # The watched estimands are read by the readers, not built yet.
    expect_error(check_resolution(fit),
                 "^check_resolution\\(\\) does not read fits of ordered")
  }
})
