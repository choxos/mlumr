# Marginal survival quantities where the survival is near one or the hazard
# leaves the double range: the cumulative hazard and its ratio early in
# follow-up, and hazard ratios whose two hazards underflow or overflow
# together. Every fit has chosen parameters and the program's own generated
# quantities (rstan::gqs()); nothing is sampled.

# `data` fitted with the coefficients `coef` (the intercepts, then the
# slopes) and the shape `aux`, in two equal draws.
.fit_at <- function(data, coef, aux = NULL, ...) {
  fit <- .surv_several_fit(data, center = FALSE, ...)
  sd <- fit$stan_data
  pars <- stats::setNames(as.list(coef),
                          sprintf("beta_tilde[%d]", seq_along(coef)))
  for (g in seq_len(sd$n_aux_group)[!is.null(aux)]) {
    pars[[sprintf("aux_raw[1,%d]", g)]] <- aux
  }
  pars <- as.matrix(as.data.frame(pars, check.names = FALSE))[c(1L, 1L), ]
  utils::capture.output(
    gq <- rstan::gqs(stanmodels$mlumr_survival, data = sd, draws = pars)
  )
  draws <- cbind(as.data.frame(pars, check.names = FALSE),
                 as.data.frame(as.matrix(gq), check.names = FALSE))
  for (a in seq_len(sd$n_mu)) {
    draws[[sprintf("mu[%d]", a)]] <- coef[a]
    draws[[sprintf("aux_of_mu[%d]", a)]] <- aux %||% 1
    draws[[sprintf("aux2_of_mu[%d]", a)]] <- 1
  }
  for (g in seq_len(nrow(sd$slope_map))) {
    for (c in seq_len(ncol(sd$slope_map))) {
      draws[[sprintf("beta[%d,%d]", g, c)]] <-
        coef[sd$n_mu + sd$slope_map[g, c]]
    }
  }
  if (!mlumr:::.is_network_data(fit$data)) {
    names(draws) <- mlumr:::.two_treatment_names(names(draws), "survival",
                                                 fit$model)
    draws <- draws[, !duplicated(names(draws)), drop = FALSE]
  }
  fit$draws <- draws
  fit
}

.rare_two <- .sim_survival_several("two")
.rare_shapes <- list(two = .rare_two, network = .surv_two_network(.rare_two))
.rare_profiles <- data.frame(x1 = c(0, 1), x2 = 0)

.rare_effect <- function(fit, ...) {
  withr::local_options(mlumr.transport_baseline_note = TRUE,
                       mlumr.quiet_relaxed_index = TRUE,
                       mlumr.marginal_hr_note = TRUE)
  suppressWarnings(suppressMessages(
    marginal_effects(fit, ..., summary = FALSE)
  ))[1L, ]
}

test_that("the cumulative hazard ratio is right early in follow-up", {
  for (nm in names(.rare_shapes)) {
    # Shape 10 at time 0.01: cumulative hazards (1, 9) and (3, 3) times
    # 1e-20 at the two profiles, whose means are 5 and 3.
    fit <- .fit_at(.rare_shapes[[nm]], c(0, log(3), log(9), 0, 0, 0), 10,
                   model = "relaxed", rmst_horizon = 0.01,
                   pred_times = c(0.01, 1))
    expect_equal(unname(.rare_effect(fit, newdata = .rare_profiles,
                                     effect = "chr"))[[1L]],
                 5 / 3, tolerance = 1e-12, info = nm)
    # Constant hazards of 1e-20 and 2e-20, in the fit's own population too.
    fit <- .fit_at(.rare_shapes[[nm]], c(log(1e-20), log(2e-20), 0, 0),
                   distribution = "exponential", rmst_horizon = 1,
                   pred_times = c(0.5, 1))
    pop <- if (nm == "network") "S1" else "index"
    expect_equal(unlist(.rare_effect(fit, newdata = .rare_profiles,
                                     effect = "chr"))[[1L]],
                 0.5, tolerance = 1e-12, info = nm)
    expect_equal(unlist(.rare_effect(fit, population = pop,
                                     effect = "chr"))[[1L]],
                 0.5, tolerance = 1e-12, info = nm)
  }
})

test_that("the program's cumulative hazard keeps a survival near one", {
  skip_on_cran()
  want <- c(0, 0.5, 1, 0, 1, 2) * 1e-20
  for (nm in names(.rare_shapes)) {
    fit <- .fit_at(.rare_shapes[[nm]], c(log(1e-20), log(2e-20), 0, 0),
                   distribution = "exponential", pred_times = c(0.5, 1))
    pop <- if (nm == "network") c("S1", "S2") else c("index", "comparator")
    for (p in pop) {
      out <- suppressMessages(predict(fit, population = p, type = "cumhaz"))
      expect_equal(out$mean * 1e20, want * 1e20, tolerance = 1e-12,
                   info = paste(nm, p))
    }
  }
})

test_that("a network hazard ratio survives hazards out of the double range", {
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  net <- .rare_shapes$network
  # Weibull hazards near 1e-394 and Gompertz hazards near exp(800): the
  # program stores 0 and Inf, and the ratio is that of the intercepts.
  early <- .fit_at(net, c(0, log(2), 0, 0), 100, pred_times = c(1e-4, 1))
  expect_true(all(early$draws[["haz_pop[1,1,1]"]] == 0))
  late <- .fit_at(net, c(log(2), 0, 0, 0), 0.8, distribution = "gompertz",
                  pred_times = c(1, 1000))
  expect_true(all(late$draws[["haz_pop[1,1,2]"]] == Inf))
  for (pop in c("S1", "S2")) {
    expect_equal(.rare_effect(early, population = pop, effect = "hr",
                              at_time = 1e-4)[[1L]],
                 0.5, tolerance = 1e-12, info = pop)
    expect_equal(.rare_effect(late, population = pop, effect = "hr",
                              at_time = 1000)[[1L]],
                 2, tolerance = 1e-10, info = pop)
  }
  # The stored hazards of the other time are read as they are.
  haz <- log(as.matrix(early$draws[sprintf("haz_pop[1,1,%d]", 1:2)]))
  rows <- mlumr:::.target_rows(early, 1L)
  got <- mlumr:::.surv_restore_log_h(early, haz, early$draws[["mu[1]"]],
                                     mlumr:::.group_slopes(early, 1L), 1L,
                                     rows)
  expect_identical(got[, 2L], haz[, 2L])
  expect_equal(unname(got[1L, 1L]), log(100) + 99 * log(1e-4),
               tolerance = 1e-12)
})
