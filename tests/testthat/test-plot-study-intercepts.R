# plot_study_intercepts(): the layers it builds carry the posterior medians
# and quantiles of the study intercepts, the treatments' mean intercepts and
# the predictive interval of a new study; the study-level variable; the
# refusals.

# A backend whose draws vary: standard normal, the between-study SD
# positive.
.psi_backend <- function(S = 100L) {
  function(engine, model_name, stan_data, chains, ...) {
    v <- .program_variable_names(model_name, stan_data)
    n <- S * chains
    withr::local_seed(2026)
    draws <- as.data.frame(matrix(stats::rnorm(n * length(v)), n, length(v),
                                  dimnames = list(NULL, v)), optional = TRUE)
    if (!is.null(draws[["tau[1]"]])) {
      draws[["tau[1]"]] <- abs(draws[["tau[1]"]]) + 0.1
    }
    list(native_fit = NULL, draws = draws,
         chain_ids = rep(seq_len(chains), each = S),
         summary_df = data.frame(variable = v, mean = 0, sd = 1, Rhat = 1,
                                 n_eff = 1000, ess_tail = 1000),
         n_divergent = 0L, n_max_td = 0L, n_chains_requested = chains,
         n_chains_returned = chains)
  }
}

.psi_fit <- function(intercepts = "hierarchical", family = "binomial") {
  local_mocked_bindings(.mlumr_fit_backend = .psi_backend(),
                        .package = "mlumr")
  dat <- .sim_several(family, intercepts, n_int = 16L)$data
  suppressMessages(suppressWarnings(mlumr(
    dat, model = "spfa", intercepts = intercepts,
    prior_het = if (intercepts == "hierarchical") prior_normal(0, 0.5),
    center = FALSE, chains = 2, iter = 101, warmup = 1, seed = 2026,
    refresh = 0, verbose = FALSE
  )))
}

.psi_layer <- function(p, geom) {
  b <- ggplot2::ggplot_build(p)
  hit <- vapply(p$layers, function(l) inherits(l$geom, geom), logical(1))
  b$data[[which(hit)[[1L]]]]
}

test_that("the layers carry each study's intercept and its treatment's laws", {
  fit <- .psi_fit()
  p <- plot_study_intercepts(fit)
  expect_s3_class(p, "ggplot")
  mu <- fit$layout$mu
  v <- sprintf("mu[%d]", mu$mu)
  med <- vapply(v, function(x) stats::median(fit$draws[[x]]), 1)
  lo <- vapply(v, function(x) {
    stats::quantile(fit$draws[[x]], 0.025, names = FALSE)
  }, 1)
  hi <- vapply(v, function(x) {
    stats::quantile(fit$draws[[x]], 0.975, names = FALSE)
  }, 1)
  pts <- .psi_layer(p, "GeomPoint")
  expect_equal(pts$y, unname(med), tolerance = 1e-12)
  bars <- .psi_layer(p, "GeomErrorbar")
  expect_equal(bars$ymin, unname(lo), tolerance = 1e-12)
  expect_equal(bars$ymax, unname(hi), tolerance = 1e-12)
  expect_identical(as.character(p$data$study), mu$study)
  expect_identical(as.character(p$data$treatment), mu$treatment)
  # The treatments' mean intercepts mu_0 + d_k and the predictive interval
  # of a new study, checked against their definition.
  trt <- fit$data$treatments$treatment
  mu0 <- fit$draws[["mu_0[1]"]]
  tau <- fit$draws[["tau[1]"]]
  means <- vapply(seq_along(trt), function(k) {
    d <- if (k == 1L) 0 else fit$draws[[sprintf("d_trt[%d]", k - 1L)]]
    stats::median(mu0 + d)
  }, 1)
  lines <- .psi_layer(p, "GeomHline")
  expect_equal(lines$yintercept, means, tolerance = 1e-12)
  band <- .psi_layer(p, "GeomRect")
  for (k in seq_along(trt)) {
    d <- if (k == 1L) 0 else fit$draws[[sprintf("d_trt[%d]", k - 1L)]]
    cdf <- function(y) mean(stats::pnorm(y, mu0 + d, tau))
    expect_equal(cdf(band$ymin[[k]]), 0.025, tolerance = 1e-8)
    expect_equal(cdf(band$ymax[[k]]), 0.975, tolerance = 1e-8)
  }
  expect_identical(attr(p, "treatments")$mean, means)
  # One label level: the treatment in the legend, the study alone on the
  # axis.
  expect_identical(p$labels$colour, "Treatment")
  expect_identical(levels(p$data$by), unique(mu$study))
  # The caption is broken into lines that fit beside the legend.
  expect_lte(max(nchar(strsplit(p$labels$caption, "\n")[[1L]])), 80L)
})

test_that("the response scale maps every number by the inverse link", {
  fit <- .psi_fit()
  link <- plot_study_intercepts(fit)
  resp <- plot_study_intercepts(fit, scale = "response",
                                probs = c(0.1, 0.9))
  link9 <- plot_study_intercepts(fit, probs = c(0.1, 0.9))
  expect_equal(resp$data$median, stats::plogis(link$data$median),
               tolerance = 1e-12)
  expect_equal(resp$data$lower, stats::plogis(link9$data$lower),
               tolerance = 1e-12)
  expect_equal(attr(resp, "treatments")$pred_upper,
               stats::plogis(attr(link9, "treatments")$pred_upper),
               tolerance = 1e-12)
  expect_match(resp$labels$y, "probability")
  surv <- fit
  surv$family <- "survival"
  expect_error(plot_study_intercepts(surv, scale = "response"),
               "link scale only")
  expect_s3_class(plot_study_intercepts(surv), "ggplot")
})

test_that("the study-level variable is read by study", {
  fit <- .psi_fit()
  studies <- unique(fit$layout$mu$study)
  year <- stats::setNames(2000 + 3 * seq_along(studies), rev(studies))
  p <- plot_study_intercepts(fit, by = year)
  expect_identical(p$data$by, unname(year[fit$layout$mu$study]))
  expect_identical(p$labels$x, "Study-level variable")
  # A value for a study the fit does not have is not read.
  extra <- c(year, S99 = NA)
  expect_identical(plot_study_intercepts(fit, by = extra)$data$by, p$data$by)
  expect_equal(.psi_layer(p, "GeomPoint")$x, unname(year[fit$layout$mu$study]))
  # From a column of the user's data, one value per study, rows repeated.
  tab <- data.frame(trial = rep(names(year), each = 3), year = rep(year,
                                                                   each = 3))
  q <- plot_study_intercepts(fit, by = "year", data = tab, study = "trial")
  expect_identical(q$data$by, p$data$by)
  expect_identical(q$labels$x, "year")
  # Refusals by name.
  tab$year[2] <- 1990
  expect_error(plot_study_intercepts(fit, by = "year", data = tab,
                                     study = "trial"),
               "not a study-level variable: it takes more than one value")
  expect_error(plot_study_intercepts(fit, by = "year"),
               "give the data frame that holds it in `data`")
  expect_error(plot_study_intercepts(fit, by = year[-1L]),
               "gives no value for study")
  expect_error(plot_study_intercepts(fit, by = unname(year)),
               "vector named by study")
  expect_error(plot_study_intercepts(fit, data = tab), "only with `by`")
  expect_error(plot_study_intercepts(fit, by = "yr", data = tab,
                                     study = "trial"), "no column `yr`")
})

test_that("other intercept structures and imputed fits are refused by name", {
  expect_error(plot_study_intercepts(.psi_fit("study")),
               "intercepts = \"hierarchical\"; this fit has intercepts = \"study\"")
  expect_error(plot_study_intercepts(.psi_fit("treatment")),
               "this fit has intercepts = \"treatment\"")
  two <- .psi_fit()
  two$layout <- NULL
  expect_error(plot_study_intercepts(two), "data of two treatments")
  mi <- structure(list(fits = list(two)), class = "mlumr_mi_fit")
  expect_error(plot_study_intercepts(mi),
               "does not take a fit to multiply imputed data")
  expect_error(plot_study_intercepts(.psi_fit(), probs = c(0.9, 0.1)),
               "two increasing probabilities")
  expect_error(plot_study_intercepts(list()), "must be an mlumr_fit")
})

# The x scale the built plot trains, and its breaks.
.psi_x_scale <- function(p) {
  b <- ggplot2::ggplot_build(p)
  b$layout$panel_scales_x[[1L]]
}

test_that("each type of study-level variable gets its own axis", {
  fit <- .psi_fit()
  arms <- fit$layout$mu$study
  studies <- unique(arms)
  n <- length(studies)
  named <- function(x) stats::setNames(x, studies)
  # Numbers, double and integer: a continuous axis with numeric breaks.
  for (x in list(2000 + 2.5 * seq_len(n), 2000L + seq_len(n))) {
    p <- plot_study_intercepts(fit, by = named(x))
    sc <- .psi_x_scale(p)
    expect_true(inherits(sc, "ScaleContinuousPosition"))
    expect_false(inherits(sc, c("ScaleContinuousDate",
                                "ScaleContinuousDatetime")))
    expect_true(is.numeric(sc$get_breaks()))
    expect_equal(.psi_layer(p, "GeomPoint")$x,
                 as.numeric(unname(named(x)[arms])))
  }
  # A date, from a column and from a named vector: a date axis whose labels
  # are dates, and the class kept on the plotted values.
  start <- as.Date("2004-03-01") + 400 * seq_len(n)
  tab <- data.frame(trial = rep(studies, 2L), start = rep(start, 2L))
  for (p in list(plot_study_intercepts(fit, by = "start", data = tab,
                                       study = "trial"),
                 plot_study_intercepts(fit, by = named(start)))) {
    expect_s3_class(p$data$by, "Date")
    expect_identical(p$data$by, unname(named(start)[arms]))
    expect_no_warning(sc <- .psi_x_scale(p))
    expect_true(inherits(sc, "ScaleContinuousDate"))
    labels <- sc$get_labels()
    expect_true(all(grepl("^[0-9]{4}", labels[!is.na(labels)])))
  }
  # A date-time in its own time zone: a date-time axis in that zone.
  t0 <- as.POSIXct("2010-01-01 08:00:00", tz = "Asia/Tokyo")
  when <- t0 + 86400 * 90 * seq_len(n)
  p <- plot_study_intercepts(fit, by = named(when))
  expect_s3_class(p$data$by, "POSIXct")
  expect_identical(attr(p$data$by, "tzone"), "Asia/Tokyo")
  expect_no_warning(sc <- .psi_x_scale(p))
  expect_true(inherits(sc, "ScaleContinuousDatetime"))
  expect_identical(sc$timezone, "Asia/Tokyo")
  # A factor and an ordered factor: a discrete axis in the order of the
  # levels; a character vector: sorted; a logical: FALSE then TRUE.
  lv <- c("late", "middle", "early")
  era <- factor(rep(lv, length.out = n), levels = lv)
  for (x in list(era, factor(era, ordered = TRUE))) {
    sc <- .psi_x_scale(plot_study_intercepts(fit, by = named(x)))
    expect_true(inherits(sc, "ScaleDiscretePosition"))
    expect_identical(sc$get_limits(), lv)
  }
  sc <- .psi_x_scale(plot_study_intercepts(fit,
                                           by = named(as.character(era))))
  expect_true(inherits(sc, "ScaleDiscretePosition"))
  expect_identical(sc$get_limits(), sort(lv))
  flag <- rep(c(TRUE, FALSE), length.out = n)
  sc <- .psi_x_scale(plot_study_intercepts(fit, by = named(flag)))
  expect_identical(sc$get_limits(), c("FALSE", "TRUE"))
  # A difftime, read in its units, and a number with a units attribute.
  gap <- as.difftime(30 * seq_len(n), units = "days")
  p <- plot_study_intercepts(fit, by = named(gap))
  expect_true(inherits(.psi_x_scale(p), "ScaleContinuousPosition"))
  expect_equal(p$data$by, 30 * match(arms, studies))
  expect_identical(p$labels$x, "Study-level variable (days)")
  dose <- structure(10 * seq_len(n), units = "mg")
  p <- plot_study_intercepts(fit, by = named(dose))
  expect_identical(p$labels$x, "Study-level variable (mg)")
  expect_equal(p$data$by, 10 * match(arms, studies))
  # A class the plot does not draw is refused by name.
  expect_error(plot_study_intercepts(fit, by = named(structure(
    seq_len(n), class = "units"
  ))), "of class \"units\", which the plot does not draw")
  expect_error(plot_study_intercepts(fit, by = named(complex(n))),
               "of class \"complex\"")
})

test_that("missing values leave their studies off, naming them", {
  fit <- .psi_fit()
  arms <- fit$layout$mu$study
  studies <- unique(arms)
  year <- stats::setNames(2000 + seq_along(studies), studies)
  year[c(2L, 4L)] <- NA
  expect_warning(
    p <- plot_study_intercepts(fit, by = year),
    sprintf("missing for study %s, %s, which the plot leaves off",
            studies[2L], studies[4L])
  )
  expect_false(any(p$data$study %in% studies[c(2L, 4L)]))
  expect_identical(nrow(.psi_layer(p, "GeomPoint")),
                   sum(!arms %in% studies[c(2L, 4L)]))
  year[] <- NA
  expect_error(plot_study_intercepts(fit, by = year),
               "missing for every study")
  # Within a study the variable must not vary, missing or not.
  tab <- data.frame(trial = rep(studies, each = 2L),
                    year = rep(2000 + seq_along(studies), each = 2L))
  tab$year[c(2L, 6L)] <- c(1999, NA)
  expect_error(plot_study_intercepts(fit, by = "year", data = tab,
                                     study = "trial"),
               sprintf("more than one value within study %s, %s",
                       studies[1L], studies[3L]))
})
