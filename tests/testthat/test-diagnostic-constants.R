# check_diagnostics() leaves out quantities the program fixes by
# construction, read from the distribution and not from the draws, and
# still reports a quantity the model lets vary whose draws are all equal.

# A survival fit of several treatments, with the backend replaced, whose
# draws are random parameter draws pushed through the program, and whose
# summary is computed from them as the engines compute it.
.dc_fit <- function(distribution, n_draws = 40L) {
  fit <- .surv_several_fit(.sim_survival_several("three"),
                           distribution = distribution)
  withr::local_seed(2026)
  model <- .loo_mm_model(fit)
  cols <- .loo_mm_column_names(model$pars)
  pars <- matrix(stats::rnorm(n_draws * length(cols), 0, 0.3), n_draws,
                 dimnames = list(NULL, cols))
  pos <- grepl("^(aux_raw|aux2_raw)\\[", cols)
  pars[, pos] <- stats::runif(n_draws * sum(pos), 0.6, 1.4)
  upars <- .loo_mm_unconstrain(model, pars)
  # Every parameter, transformed parameter and generated quantity.
  out <- t(vapply(seq_len(n_draws), function(s) {
    model$sfi$constrain_pars(upars[s, ])
  }, numeric(length(model$out))))
  colnames(out) <- .loo_mm_column_names(model$out)
  fit$draws <- as.data.frame(out, optional = TRUE)
  fit$chain_ids <- rep(1:2, each = n_draws / 2L)
  .dc_summarize(fit)
}

.dc_summarize <- function(fit) {
  s <- data.frame(variable = names(fit$draws), mean = colMeans(fit$draws),
                  stringsAsFactors = FALSE)
  fit$summary <- .add_convergence_columns(s, fit$draws, fit$chain_ids)
  fit$diagnostics <- list(n_divergent = 0L, n_max_treedepth = 0L,
                          n_chains_requested = 2L, n_chains_returned = 2L)
  fit
}

.dc_conditions <- function(expr) {
  seen <- list(message = character(), warning = character())
  withCallingHandlers(
    expr,
    message = function(m) {
      seen$message <<- c(seen$message, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      seen$warning <<- c(seen$warning, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen
}

test_that("the program's fixed shapes are exactly the constant draws", {
  # Draws of every parameter pushed through the program: the columns equal
  # in every draw are the ones the rule names, for each kind of shape.
  for (distribution in c("weibull", "exponential", "gengamma")) {
    fit <- .dc_fit(distribution, n_draws = 6L)
    reported <- intersect(fit$summary$variable, names(fit$draws))
    constant <- reported[vapply(reported, function(v) {
      x <- fit$draws[[v]]
      all(is.finite(x)) && all(x == x[[1L]])
    }, logical(1))]
    expect_setequal(constant, .fixed_by_construction(fit))
  }
  weibull <- .fixed_by_construction(.dc_fit("weibull", 6L))
  expect_true(all(grepl("^aux2_of_mu", weibull)))
  expect_length(.fixed_by_construction(.dc_fit("gengamma", 6L)), 0L)
})

test_that("a shape fixed by construction is neither judged nor mentioned", {
  fit <- .dc_fit("weibull")
  second <- startsWith(fit$summary$variable, "aux2_of_mu")
  expect_true(all(is.na(fit$summary$Rhat[second])))
  seen <- .dc_conditions(check_diagnostics(fit))
  expect_false(any(grepl("aux2_of_mu", unlist(seen), fixed = TRUE)))
  expect_false(any(grepl("unavailable for", seen$message, fixed = TRUE)))
  # summary() counts it neither.
  printed <- utils::capture.output(suppressWarnings(suppressMessages(
    summary(fit)
  )))
  expect_false(any(grepl("unavailable)", printed, fixed = TRUE)))
})

test_that("the two-treatment names of the fixed shapes are left out too", {
  fit <- .two_treatment_capture_fit(
    .capture_survival_data("right")$integrated,
    list(distribution = "exponential")
  )$fit
  fixed <- .fixed_by_construction(fit)
  expect_true(length(fixed) > 0L)
  expect_true(all(grepl("^aux2?_val(_cmp)?$", fixed)))
  expect_false(any(.fixed_by_construction(
    .two_treatment_capture_fit(.capture_survival_data("right")$integrated,
                               list(distribution = "weibull"))$fit
  ) %in% c("aux_val", "aux_val_cmp")))
})

test_that("a quantity the model lets vary with equal draws is reported as such", {
  # The same constant draws under a name the program lets vary: the
  # Weibull shape stuck at one value, and the second shape of the
  # generalized gamma held at one value.
  stuck <- .dc_fit("weibull")
  shape <- grep("^aux_(raw|of_mu)\\[", names(stuck$draws), value = TRUE)
  stuck$draws[shape] <- 1.3
  stuck <- .dc_summarize(stuck)
  held <- .dc_fit("gengamma")
  shape2 <- grep("^aux2_(raw|of_mu)\\[", names(held$draws), value = TRUE)
  held$draws[shape2] <- 1
  held <- .dc_summarize(held)
  for (case in list(list(stuck, "aux_of_mu[1]"), list(held, "aux2_of_mu[1]"))) {
    seen <- .dc_conditions(check_diagnostics(case[[1]]))
    hit <- grep("lets vary", seen$warning, value = TRUE, fixed = TRUE)
    expect_length(hit, 1L)
    expect_match(hit, case[[2]], fixed = TRUE)
    expect_match(hit, "a parameter held at a bound", fixed = TRUE)
    # Named once, not again in the counts of unavailable diagnostics.
    expect_false(any(grepl(case[[2]], seen$message, fixed = TRUE)))
  }
})

test_that("non-finite draws are named, and a fit without draws keeps the note", {
  fit <- .dc_fit("weibull")
  fit$draws[["beta_tilde[1]"]][3] <- Inf
  fit <- .dc_summarize(fit)
  seen <- .dc_conditions(check_diagnostics(fit))
  expect_match(seen$warning, "draws that are not finite: beta_tilde[1]",
               fixed = TRUE, all = FALSE)
  # Without draws the cause is not known, and the note says so.
  bare <- fit
  bare$draws <- NULL
  seen <- .dc_conditions(check_diagnostics(bare))
  expect_match(seen$message, "is unavailable for 1 of", fixed = TRUE,
               all = FALSE)
})
