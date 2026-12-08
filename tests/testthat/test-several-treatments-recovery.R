# Recovery fits on data with more than two treatments or studies: binomial
# logit, normal identity and Poisson log, each under study, treatment and
# hierarchical intercepts, with data simulated (seed 2026) from the model each
# mode fits (helper-several-treatments.R). The 95% intervals of the treatment
# effects each mode identifies and of the slopes must cover the truth, and
# every parameter must have Rhat below 1.01. Four chains of 1000 draws after
# 1000 of warmup, the defaults of mlumr().

.recovery_links <- c(binomial = "logit", normal = "identity", poisson = "log")

.recovery_fit <- function(family, intercepts) {
  sim <- .sim_several(family, intercepts)
  hier <- identical(intercepts, "hierarchical")
  warnings <- character(0)
  fit <- withCallingHandlers(
    mlumr(sim$data, model = "spfa", link = .recovery_links[[family]],
          intercepts = intercepts,
          prior_het = if (hier) prior_normal(0, 0.5), center = FALSE,
          chains = 4, iter = 2000, warmup = 1000, seed = 2026, refresh = 0,
          verbose = FALSE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, sim = sim, warnings = warnings)
}

# One row per checked quantity: the truth, the posterior mean, SD and 95%
# interval, and whether it covers the truth.
.recovery_table <- function(fit, sim) {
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
  out <- data.frame(
    quantity = names(quantity),
    truth = truth,
    mean = vapply(quantity, mean, numeric(1)),
    sd = vapply(quantity, stats::sd, numeric(1)),
    lower = vapply(quantity, stats::quantile, numeric(1), probs = 0.025),
    upper = vapply(quantity, stats::quantile, numeric(1), probs = 0.975),
    row.names = NULL, stringsAsFactors = FALSE
  )
  out$covered <- out$lower <= out$truth & out$truth <= out$upper
  out$z <- (out$truth - out$mean) / out$sd
  out
}

for (family in names(.recovery_links)) {
  for (intercepts in c("study", "treatment", "hierarchical")) {
    local({
      family <- family
      intercepts <- intercepts
      what <- sprintf("a %s fit with %s intercepts recovers the truth",
                      family, intercepts)
      test_that(what, {
        skip_on_cran()
        skip_if_not_installed("rstan")
        res <- .recovery_fit(family, intercepts)
        # Hierarchical intercepts warn once about few studies per treatment;
        # the sampler's own warnings are judged through Rhat below.
        few <- grepl("fewer than three studies of a treatment", res$warnings)
        expect_identical(sum(few), as.integer(intercepts == "hierarchical"))
        tab <- .recovery_table(res$fit, res$sim)
        for (i in seq_len(nrow(tab))) {
          expect_true(tab$covered[[i]], label = sprintf(
            "%s %s: %s, truth %.3f, interval [%.3f, %.3f]", family,
            intercepts, tab$quantity[[i]], tab$truth[[i]], tab$lower[[i]],
            tab$upper[[i]]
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
