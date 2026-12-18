# When the marginal hazard ratio is read. Between arms of different baseline
# shapes it changes with time and has no default time; between arms of one
# shape its default is the limit at the start of follow-up.

# The survival article's Weibull fit (a baseline shape per arm), its draws
# stored: those of the hazard ratio at the first and the 46th prediction
# time (1.4 and 64.4 months), the RMST and the parameters.
.article_fit <- function() {
  readRDS(test_path("fixtures", "article-weibull-fit.rds"))
}

test_that("the article's fit gives no hazard ratio without a time", {
  fit <- .article_fit()
  withr::local_options(mlumr.marginal_hr_note = TRUE)
  # It used to report the hazard ratio at the first prediction time, 1.4
  # months, the very start of follow-up: 0.414 against 1.417 at 64.4.
  expect_message(me <- marginal_effects(fit),
                 class = "mlumr_hr_omitted")
  expect_identical(unique(me$effect), c("RMSTD", "RMSTR", "CHR"))
  expect_false("at_time" %in% names(me))
  expect_error(marginal_effects(fit, effect = "hr"),
               "Len vs Thal in the comparator population")
  # The old number, asked for by its time, to the stored precision.
  hr <- marginal_effects(fit, effect = "hr", at_time = fit$pred_times[1])
  expect_equal(hr$at_time, c(1.4, 1.4))
  expect_equal(hr$q50[hr$population == "Comparator"], 0.4138155,
               tolerance = 1e-6)
  expect_equal(hr$mean[hr$population == "Comparator"], 0.4378076,
               tolerance = 1e-6)
  raw <- marginal_effects(fit, effect = "hr", at_time = fit$pred_times[1],
                          summary = FALSE)
  expect_identical(raw$hr_comparator, exp(fit$draws$delta_comparator))
  # Two times: one row per time and population, each naming its time.
  two <- marginal_effects(fit, effect = "hr", at_time = c(1.4, 64.4))
  expect_identical(two$variable,
                   c("hr_index at t = 1.4", "hr_comparator at t = 1.4",
                     "hr_index at t = 64.4", "hr_comparator at t = 64.4"))
  expect_equal(two$q50[4L], 1.4172382, tolerance = 1e-6)
})

test_that("the cumulative hazard ratio is read at the RMST horizon itself", {
  fit <- .article_fit()
  sd <- fit$stan_data
  tau <- max(sd$rmst_grid_times)
  # 64.8 is not a prediction time (64.4 and 65.8 are).
  expect_false(any(abs(fit$pred_times - tau) < 1e-8))
  me <- marginal_effects(fit, effect = "chr", summary = FALSE)
  expect_identical(names(me), c("chr_index", "chr_comparator"))
  expect_identical(unname(attr(me, "horizon")), c(tau, tau))
  for (pop in c("index", "comparator")) {
    rows <- mlumr:::.surv_population_rows(fit, pop)
    # The rows and the survival they give are the program's: their RMST on
    # the program's grid is the RMST the program reported.
    s <- mlumr:::.standardize_target_survival_s(fit, rows, sd$rmst_grid_times,
                                                sd$rmst_ibasis,
                                                sd$rmst_ibasis_cmp)
    for (trt in c("index", "comparator")) {
      rmst <- suppressWarnings(mlumr:::.rmst_from_surv_matrix(
        s[[trt]], sd$rmst_grid_times, NULL
      ))
      expect_equal(rmst, fit$draws[[sprintf("rmst_%s_%s", trt, pop)]],
                   tolerance = 1e-6)
    }
    # And the ratio is that of -log S at the last time of that grid.
    last <- ncol(s$index)
    expect_equal(me[[sprintf("chr_%s", pop)]],
                 log(s$index[, last]) / log(s$comparator[, last]),
                 tolerance = 1e-10)
  }
})

test_that("the article's fit prints no hazard ratio and plots one panel per time", {
  fit <- .article_fit()
  withr::local_options(mlumr.marginal_hr_note = TRUE)
  out <- utils::capture.output(print(summary(fit)))
  expect_true(any(grepl("Marginal hazard ratio: not shown", out)))
  expect_false(any(grepl("Log Hazard Ratios", out)))
  expect_lt(grep("RMST Differences", out)[1L],
            grep("Marginal hazard ratio", out)[1L])
  me <- marginal_effects(fit, at_time = c(1.4, 64.4))
  facets <- levels(ggplot2::ggplot_build(plot(me))$plot$data$.facet)
  expect_identical(facets, c("RMSTD", "RMSTR", "CHR", "HR at t = 1.4",
                             "HR at t = 64.4"))
  none <- suppressMessages(marginal_effects(fit))
  facets <- levels(ggplot2::ggplot_build(plot(none))$plot$data$.facet)
  expect_false(any(grepl("^HR", facets)))
})

test_that("a target population follows the same time contract", {
  fit <- .article_fit()
  target <- fit$data$ipd$data[1:20, fit$data$covariates]
  expect_message(me <- marginal_effects(fit, newdata = target),
                 "Len vs Thal in the target", class = "mlumr_hr_omitted")
  expect_identical(me$effect, c("RMSTD", "RMSTR", "CHR"))
  hr <- marginal_effects(fit, newdata = target, effect = "hr",
                         at_time = 1.4)
  expect_identical(hr$at_time, 1.4)
  expect_error(marginal_effects(fit, newdata = target, effect = "hr",
                                at_time = 0), "start of follow-up")
})

test_that("arms of one shape read the start of follow-up and any time given", {
  n <- 5L
  fields <- list(surv_info = mlumr:::.survival_distribution_info("weibull"),
                 stan_data = list(n_strata = 1L), family = "survival",
                 model = "spfa", pred_times = c(10, 40, 70),
                 data = list(index_treatment = "A",
                             comparator_treatment = "B"))
  fit <- structure(fields, class = "mlumr_fit")
  draws <- list(delta_index = rep(-0.2, n), delta_comparator = rep(-0.3, n))
  for (p in 1:3) {
    draws[[sprintf("loghr_index[%d]", p)]] <- rep(p / 10, n)
    draws[[sprintf("loghr_comparator[%d]", p)]] <- rep(p / 5, n)
  }
  fit$draws <- as.data.frame(draws, check.names = FALSE)
  withr::local_options(mlumr.marginal_hr_note = TRUE)
  me <- function(...) {
    mlumr:::.marginal_effects_survival(fit, "both", "hr", TRUE,
                                       c(0.025, 0.975), ...)
  }
  origin <- me()
  expect_equal(origin$at_time, c(0, 0))
  expect_equal(origin$mean, exp(c(-0.2, -0.3)))
  # A positive time was refused between arms of one shape.
  at40 <- me(at_time = 40)
  expect_equal(at40$at_time, c(40, 40))
  expect_equal(at40$mean, exp(c(0.2, 0.4)))
  both <- me(at_time = c(0, 70))
  expect_identical(both$variable,
                   c("hr_index at t = 0", "hr_comparator at t = 0",
                     "hr_index at t = 70", "hr_comparator at t = 70"))
  expect_equal(both$mean, exp(c(-0.2, -0.3, 0.3, 0.6)))
  # Times are distinct, and stay distinct on the grid.
  expect_error(me(at_time = c(40, 40)), "more than once")
  expect_error(suppressMessages(me(at_time = c(39, 41))), "distinct fitted")
  # With a shape per arm the start of follow-up has no closed form.
  fit$stan_data$n_strata <- 2L
  expect_error(me(at_time = 0), "start of follow-up")
})

test_that("the sensitivity functions take an estimand for two treatments", {
  fit <- .article_fit()
  withr::local_options(mlumr.marginal_hr_note = TRUE)
  probs <- c(0.025, 0.5, 0.975)
  # They refused any estimand here, and summarized `delta_*`, the log
  # hazard ratio at the first prediction time.
  expect_error(mlumr:::.sensitivity_estimand(fit, list(effect = "hr"), probs),
               "has no default time")
  expect_null(mlumr:::.sensitivity_estimand(
    fit, list(effect = "hr", at_time = 1.4), probs
  ))
  rows <- mlumr:::.summarize_sensitivity(
    fit, scale = 2.5, probs = probs,
    estimand = list(effect = "hr", at_time = 1.4)
  )
  expect_identical(rows$variable, c("hr_index", "hr_comparator"))
  expect_equal(rows$at_time, c(1.4, 1.4))
  expect_equal(rows$q50[2L], 0.4138155, tolerance = 1e-6)
  expect_identical(rows$scale, c(2.5, 2.5))
  # A refit is summarized quietly; the call on the fit said it once.
  expect_silent(quiet <- mlumr:::.summarize_sensitivity(
    fit, scale = 1, probs = probs, estimand = list(effect = "rmstd")
  ))
  expect_identical(quiet$effect, c("RMSTD", "RMSTD"))
  expect_silent(mlumr:::.summarize_sensitivity(fit, scale = 1, probs = probs))
})

test_that("profiles of several treatments say once what is left out", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  prof <- data.frame(x1 = c(0, 1, 2), x2 = c(1, 0, 1))
  msgs <- testthat::capture_messages(ce <- conditional_effects(fit, prof))
  expect_identical(sum(grepl("hazard ratio is left out", msgs)), 1L)
  expect_false("HR" %in% ce$effect)
  t3 <- fit$stan_data$pred_times[3]
  hr <- conditional_effects(fit, prof, effect = "hr", at_time = t3)
  expect_true(all(hr$at_time == t3))
  expect_identical(nrow(hr), 9L)
  article <- .article_fit()
  expect_error(conditional_effects(article,
                                   article$data$ipd$data[1:2, article$data$covariates],
                                   at_time = 1),
               "no evaluation time")
})

test_that("the two-treatment survival STC takes no time", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 40, n_agd = 40, n_int = 8)
  expect_error(stc(dat, n_boot = 0, at_time = 1), "have no evaluation time")
})

test_that("conditional effects at two times are two panels", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  pt <- fit$stan_data$pred_times
  ce <- conditional_effects(fit, data.frame(x1 = 0, x2 = 1), effect = "hr",
                            at_time = pt[c(2L, 6L)])
  facets <- levels(ggplot2::ggplot_build(plot(ce))$plot$data$.facet)
  expect_length(facets, 2L)
  expect_true(all(grepl("^HR at t = ", facets)))
  # The raw draws carry each column's time.
  raw <- marginal_effects(fit, population = "S2", effect = "hr",
                          at_time = pt[2L], summary = FALSE)
  expect_true(all(attr(raw, "at_time") == pt[2L]))
})

test_that("the benchmark reads each of several times as a call of that time", {
  dat <- .sim_survival_several("three")
  run <- function(at) {
    suppressWarnings(stc(dat, population = "S1", n_boot = 0, at_time = at))
  }
  both <- run(c(0.5, 2))
  for (at in c(0.5, 2)) {
    one <- run(at)
    hr <- one$effect == "HR"
    rows <- both$effect == "HR" & both$at_time == at
    expect_equal(both$estimate[rows], one$estimate[hr], info = at)
    expect_identical(sub(" at t = .*$", "", both$variable[rows]),
                     one$variable[hr], info = at)
  }
})

test_that("the imputed fit's print gives no hazard ratio without a time", {
  fit <- .article_fit()
  mi <- structure(list(fits = list(fit, fit), m = 2L, model = fit$model,
                       family = fit$family, link = fit$link),
                  class = "mlumr_mi_fit")
  out <- utils::capture.output(print(mi))
  expect_true(any(grepl("Marginal hazard ratio: not shown", out)))
  expect_false(any(grepl("delta_(index|comparator)", out)))
})

test_that("the cumulative hazard ratio of several treatments has its closed forms", {
  dat <- .sim_survival_several("three")
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  one <- data.frame(x1 = 0.3, x2 = 1)
  chr_ab <- function(fit) {
    me <- marginal_effects(fit, newdata = one, effect = "chr", summary = FALSE)
    me[["chr[S1 (A) vs S2 (B), Target]"]]
  }
  # Exponential arms: the cumulative hazard is the rate times t, so at one
  # profile the ratio is the hazard ratio exp(mu_A - mu_B), at any horizon.
  for (h in c(2, 4)) {
    fit <- .estimand_draws(.surv_several_fit(dat, distribution = "exponential",
                                             rmst_horizon = h), 6L)
    hr <- marginal_effects(fit, newdata = one, effect = "hr",
                           summary = FALSE)[["hr[S1 (A) vs S2 (B), Target]"]]
    expect_equal(chr_ab(fit),
                 exp(fit$draws[["mu[1]"]] - fit$draws[["mu[2]"]]),
                 tolerance = 1e-10, info = h)
    expect_equal(chr_ab(fit), hr, tolerance = 1e-10, info = h)
  }
  # Weibull arms of different shapes, S = exp(-exp(eta) t^k), one slope
  # group: exp(mu_A - mu_B) tau^(k_A - k_B) at the horizon tau.
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = ".trt"), 6L)
  tau <- max(fit$stan_data$rmst_grid_times)
  d <- fit$draws
  expect_false(isTRUE(all.equal(d[["aux_of_mu[1]"]], d[["aux_of_mu[2]"]])))
  expect_equal(chr_ab(fit),
               exp(d[["mu[1]"]] - d[["mu[2]"]]) *
                 tau^(d[["aux_of_mu[1]"]] - d[["aux_of_mu[2]"]]),
               tolerance = 1e-10)
  # In a study population it is reported with its horizon, in "all".
  me <- suppressMessages(marginal_effects(fit, population = "S2"))
  expect_identical(unique(me$effect), c("RMSTD", "RMSTR", "CHR"))
  expect_true(all(me$horizon[me$effect == "CHR"] == tau))
})

test_that("pooling weights reach the cumulative hazard ratio", {
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = "none"), 6L)
  arms <- marginal_effects(fit, population = "S2", effect = "chr",
                           summary = FALSE)
  pooled <- function(w) {
    marginal_effects(fit, population = "S2", effect = "chr",
                     pool = "treatment", weights = w)
  }
  w1 <- c(S1 = 1, S4 = 3, S2 = 1, S5 = 1, S3 = 1, S6 = 1)
  w2 <- c(S1 = 3, S4 = 1, S2 = 1, S5 = 2, S3 = 1, S6 = 1)
  manual <- function(w) {
    a <- w[c("S1", "S4")] / sum(w[c("S1", "S4")])
    b <- w[c("S2", "S5")] / sum(w[c("S2", "S5")])
    log_r <- function(sa, sb) {
      log(arms[[sprintf("chr[%s (A) vs %s (B), S2]", sa, sb)]])
    }
    exp(a[["S1"]] * b[["S2"]] * log_r("S1", "S2") +
          a[["S1"]] * b[["S5"]] * log_r("S1", "S5") +
          a[["S4"]] * b[["S2"]] * log_r("S4", "S2") +
          a[["S4"]] * b[["S5"]] * log_r("S4", "S5"))
  }
  p1 <- pooled(w1)
  p2 <- pooled(w2)
  expect_identical(unique(p1$averaged_on), "log cumulative hazard")
  row <- p1$contrast == "A vs B"
  expect_equal(p1$mean[row], mean(manual(w1)))
  expect_equal(p2$mean[row], mean(manual(w2)))
  expect_false(isTRUE(all.equal(p1$mean[row], p2$mean[row])))
  # The benchmark pools on the same scale and reports it the same way.
  st <- suppressMessages(suppressWarnings(
    stc(dat, population = "S2", n_boot = 0, aux_by = "none",
        pool = "treatment", weights = w1)
  ))
  expect_identical(unique(st$averaged_on[st$effect == "CHR"]),
                   "log cumulative hazard")
})

test_that("conditional effects of several treatments give no cumulative hazard ratio", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = "none"), 4L)
  prof <- data.frame(x1 = 0, x2 = 1)
  ce <- conditional_effects(fit, prof)
  expect_false("CHR" %in% ce$effect)
  expect_error(conditional_effects(fit, prof, effect = "chr"),
               "conditional effects do not report it")
})

test_that("the network cumulative hazard ratio and its benchmark agree", {
  skip_on_cran()
  # A Weibull network with a shape per arm, fitted, and the network STC of
  # the same data: the A (patient-level) against B (aggregate) contrast in
  # B's population, where both are formed.
  dat <- .sim_survival_several("three", n = 4)
  fit <- suppressWarnings(suppressMessages(
    mlumr(dat, model = "spfa", distribution = "weibull", chains = 2,
          iter = 800, warmup = 400, seed = 2026, refresh = 0,
          verbose = FALSE)
  ))
  me <- suppressMessages(marginal_effects(fit, population = "S2",
                                          effect = "chr"))
  st <- suppressMessages(suppressWarnings(
    stc(dat, population = "S2", n_boot = 60, seed = 2026)
  ))
  v <- "chr[S1 (A) vs S2 (B), S2]"
  b <- st[st$variable == v, ]
  expect_equal(me$horizon[me$variable == v], b$horizon)
  # On the log scale, within three combined standard errors.
  diff <- log(me$mean[me$variable == v]) - log(b$estimate)
  se <- sqrt(b$se^2 + (me$sd[me$variable == v] / me$mean[me$variable == v])^2)
  expect_lt(abs(diff), 3 * se)
})

test_that("close evaluation times are two panels", {
  # Labels formatted to four digits made 1 and 1.0001 one panel, which
  # overlaid two estimands.
  mk <- function(class) {
    rows <- data.frame(variable = c("hr_index at t = 1",
                                    "hr_index at t = 1.0001"),
                       effect = "HR", population = "Index",
                       at_time = c(1, 1.0001), mean = c(0.8, 0.9), sd = 0.1,
                       q2.5 = 0.6, q97.5 = 1.1, profile = 1L,
                       contrast = "A vs B")
    mlumr:::.mlumr_result(rows, class, family = "survival")
  }
  facets <- levels(ggplot2::ggplot_build(
    plot(mk("mlumr_marginal_effects"))
  )$plot$data$.facet)
  expect_identical(facets, c("HR at t = 1", "HR at t = 1.0001"))
  cond <- levels(ggplot2::ggplot_build(
    plot(mk("mlumr_conditional_effects"))
  )$plot$data$.facet)
  expect_identical(cond, c("HR at t = 1", "HR at t = 1.0001"))
})

test_that("a plot of the cumulative hazard ratio names its horizon", {
  fit <- .article_fit()
  p <- plot(marginal_effects(fit, effect = "chr"))
  expect_identical(p$labels$caption, "Cumulative hazard ratio at tau = 64.8")
  both <- plot(marginal_effects(fit, effect = "rmstd"))
  expect_identical(both$labels$caption, "RMST restricted to tau = 64.8")
  all <- plot(suppressMessages(marginal_effects(fit)))
  expect_identical(all$labels$caption, paste0(
    "RMST restricted to tau = 64.8; cumulative hazard ratio at tau = 64.8"
  ))
})

test_that("a plot names its evaluation time with one panel or several", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  pt <- fit$stan_data$pred_times
  prof <- data.frame(x1 = 0, x2 = 1)
  strips <- function(p) {
    b <- ggplot2::ggplot_build(p)
    if (inherits(p$facet, "FacetNull")) character(0) else
      levels(b$plot$data$.facet)
  }
  # One panel each: two plots at two times used to carry the same labels.
  one <- lapply(pt[c(2L, 6L)], function(t) {
    list(cond = plot(conditional_effects(fit, prof, effect = "hr",
                                         at_time = t)),
         marg = plot(marginal_effects(fit, population = "S2", effect = "hr",
                                      at_time = t)))
  })
  for (k in 1:2) {
    lab <- sprintf("HR at t = %s", format(pt[c(2L, 6L)][k], digits = 4L))
    expect_identical(strips(one[[k]]$cond), lab)
    expect_identical(strips(one[[k]]$marg), lab)
  }
  # Several panels.
  two <- plot(conditional_effects(fit, prof, effect = "hr",
                                  at_time = pt[c(2L, 6L)]))
  expect_length(strips(two), 2L)
  expect_true(all(grepl("^HR at t = ", strips(two))))
  # A conditional RMST names its horizon.
  rd <- plot(conditional_effects(fit, prof, effect = "rmstd"))
  expect_identical(rd$labels$caption, sprintf(
    "RMST restricted to tau = %.4g", max(fit$stan_data$rmst_grid_times)
  ))
})

test_that("a survival rank plot names its time and its one population", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  t3 <- fit$stan_data$pred_times[3]
  r <- posterior_ranks(fit, lower_better = FALSE, population = "S1",
                       times = t3)
  p <- plot(r)
  expect_match(p$labels$caption,
               sprintf("Ranked on survival at t = %s.", format(t3, digits = 4L)),
               fixed = TRUE)
  expect_s3_class(p$facet, "FacetWrap")
  rmst <- plot(posterior_rank_probs(fit, lower_better = FALSE,
                                    population = "S1", type = "rmst"))
  expect_match(rmst$labels$caption, "Ranked on RMST to tau = ", fixed = TRUE)
  expect_s3_class(rmst$facet, "FacetGrid")
  # A fit that stores no RMST grid names no horizon, with no warning.
  expect_identical(mlumr:::.rank_reading("rmst", NULL, NULL), "RMST")
})
