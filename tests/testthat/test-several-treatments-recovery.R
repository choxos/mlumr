# Recovery fits on data with more than two treatments or studies: binomial
# logit, normal identity and Poisson log, each under study, treatment and
# hierarchical intercepts, with data simulated (seed 2026) from the model each
# mode fits (helper-several-treatments.R). Four chains of 1000 draws after
# 1000 of warmup, the defaults of mlumr(), except for the hierarchical fits
# (below).
#
# Each fit must have no divergent transitions and every Rhat below 1.01, and
# the intervals of the treatment effects each mode identifies and of the
# slopes must cover the truth. The intervals are family-wise: the file checks
# m intervals, and m intervals at 95% each would together miss at least once
# for most correct fits (1 - 0.95^45 is about 0.90). Each interval is
# therefore at level 1 - 0.05 / m (Bonferroni), so that a correct model
# passes the whole file with probability at least 0.95.
#
# The hierarchical fits have three studies per treatment (`per_trt = 3`): the
# between-study SD needs "ideally at least 3 to 4 studies per treatment"
# (Chandler and Ishak, Appendix B) and is weakly identified with two. Even
# with three its posterior is wide and curves the geometry the sampler sees:
# the step size adapted at adapt_delta = 0.95 left an occasional divergent
# transition, and 1000 draws per chain left the largest Rhat near 1.01, so
# that a reordering of floating point operations in the gradient, with the
# log density unchanged, moved the fits across the limits. The hierarchical
# fits therefore use adapt_delta = 0.99 and 2000 warmup and 2000 kept draws
# per chain; the criteria are unchanged.

.recovery_links <- c(binomial = "logit", normal = "identity", poisson = "log")
.recovery_modes <- c("study", "treatment", "hierarchical")

.recovery_sim <- function(family, intercepts) {
  .sim_several(family, intercepts,
               per_trt = if (intercepts == "hierarchical") 3L else 2L)
}

# The number of intervals the file checks: the effects each mode identifies
# and the slopes, over every fit.
.recovery_n_intervals <- function() {
  n <- 0L
  for (family in names(.recovery_links)) {
    for (intercepts in .recovery_modes) {
      truth <- .recovery_sim(family, intercepts)$truth
      n <- n + length(truth$effects) + length(truth$slopes)
    }
  }
  n
}

.recovery_fit <- function(family, intercepts) {
  sim <- .recovery_sim(family, intercepts)
  hier <- identical(intercepts, "hierarchical")
  warnings <- character(0)
  fit <- withCallingHandlers(
    mlumr(sim$data, model = "spfa", link = .recovery_links[[family]],
          intercepts = intercepts,
          prior_het = if (hier) prior_normal(0, 0.5), center = FALSE,
          chains = 4, iter = if (hier) 4000 else 2000,
          warmup = if (hier) 2000 else 1000,
          adapt_delta = if (hier) 0.99 else 0.95,
          seed = 2026, refresh = 0, verbose = FALSE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, sim = sim, warnings = warnings)
}

# One row per checked quantity: the truth, the posterior mean and SD, the
# central interval at `level`, and whether it covers the truth.
.recovery_table <- function(fit, sim, level) {
  draws <- as.data.frame(fit$draws)
  mu <- fit$layout$mu
  intercepts <- fit$layout$intercepts
  effects <- sim$truth$effects
  if (identical(intercepts, "hierarchical")) {
    k <- match(names(effects), fit$data$treatments$treatment) - 1L
    eff <- lapply(k, function(i) draws[[sprintf("d_trt[%d]", i)]])
    names(eff) <- sprintf("d_trt[%d]", k)
  } else {
    key <- if (identical(intercepts, "study")) mu$study else mu$treatment
    stopifnot(identical(key[[1L]], if (identical(intercepts, "study")) "S1" else "A"))
    a <- match(names(effects), key)
    eff <- lapply(a, function(i) {
      draws[[sprintf("mu[%d]", i)]] - draws[["mu[1]"]]
    })
    names(eff) <- sprintf("mu[%d] - mu[1]", a)
  }
  slopes <- lapply(seq_along(sim$truth$slopes), function(j) {
    draws[[sprintf("beta[1,%d]", j)]]
  })
  names(slopes) <- sprintf("beta[1,%d]", seq_along(sim$truth$slopes))
  quantity <- c(eff, slopes)
  truth <- c(unname(effects), unname(sim$truth$slopes))
  tail <- (1 - level) / 2
  out <- data.frame(
    quantity = names(quantity),
    truth = truth,
    mean = vapply(quantity, mean, numeric(1)),
    sd = vapply(quantity, stats::sd, numeric(1)),
    lower = vapply(quantity, stats::quantile, numeric(1), probs = tail),
    upper = vapply(quantity, stats::quantile, numeric(1), probs = 1 - tail),
    row.names = NULL, stringsAsFactors = FALSE
  )
  out$covered <- out$lower <= out$truth & out$truth <= out$upper
  out$z <- (out$truth - out$mean) / out$sd
  out
}

for (family in names(.recovery_links)) {
  for (intercepts in .recovery_modes) {
    local({
      family <- family
      intercepts <- intercepts
      what <- sprintf("a %s fit with %s intercepts recovers the truth",
                      family, intercepts)
      test_that(what, {
        skip_on_cran()
        skip_if_not_installed("rstan")
        level <- 1 - 0.05 / .recovery_n_intervals()
        res <- .recovery_fit(family, intercepts)
        # Three studies per treatment: no warning about few studies.
        expect_false(any(grepl("fewer than three studies of a treatment",
                               res$warnings)))
        expect_identical(as.integer(res$fit$diagnostics$n_divergent), 0L)
        tab <- .recovery_table(res$fit, res$sim, level)
        for (i in seq_len(nrow(tab))) {
          expect_true(tab$covered[[i]], label = sprintf(
            "%s %s: %s, truth %.3f, %.4f interval [%.3f, %.3f]", family,
            intercepts, tab$quantity[[i]], tab$truth[[i]], level,
            tab$lower[[i]], tab$upper[[i]]
          ))
        }
        rhat <- res$fit$summary$Rhat
        rhat <- rhat[is.finite(rhat)]
        expect_true(length(rhat) > 0L)
        expect_lt(max(rhat), 1.01)
      })
    })
  }
}
