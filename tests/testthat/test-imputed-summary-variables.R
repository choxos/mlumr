# print() and summary() of a fit to multiply imputed data show every
# parameter that print() and summary() show for one fit: mixed when its
# meaning does not depend on the covariate center, per imputation when it
# does. Each table row the two paths print passes through
# `.summary_columns()`, which the test records. The backend is mocked.

# The variables of the rows print() and summary() show for `x`.
.shown_variables <- function(x) {
  seen <- new.env()
  seen$v <- character(0)
  original <- .summary_columns
  local_mocked_bindings(
    .summary_columns = function(df, cols) {
      if ("variable" %in% names(df)) seen$v <- c(seen$v, df$variable)
      original(df, cols)
    },
    .package = "mlumr"
  )
  utils::capture.output(print(x), summary(x))
  unique(seen$v)
}

# An imputed fit of `m` copies of one fit, each centered at its own point,
# so that the intercepts are shown per imputation as for imputed data.
.copies_as_imputed <- function(fit, m = 2L) {
  fits <- lapply(seq_len(m), function(k) {
    f <- fit
    f$stan_data$cov_center <- f$stan_data$cov_center + (k - 1L) / 10
    f
  })
  structure(list(fits = fits, m = m, family = fit$family, model = fit$model,
                 link = fit$link, likelihood = fit$likelihood,
                 engine = fit$engine, seed = 2026),
            class = "mlumr_mi_fit")
}

.mocked_fit <- function(data, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  suppressMessages(suppressWarnings(.several_fit(data, ...)))
}

test_that("an imputed fit shows every parameter one fit shows, for every family", {
  skip_if_not_installed("rstan")
  fits <- list(
    binomial = .mocked_fit(.sim_several("binomial", "hierarchical")$data,
                           model = "spfa", intercepts = "hierarchical",
                           prior_het = prior_normal(0, 0.5)),
    normal = .mocked_fit(.sim_several("normal", "treatment")$data,
                         model = "spfa", intercepts = "treatment"),
    poisson = .mocked_fit(.sim_several("poisson", "study")$data,
                          model = "spfa"),
    negbinomial = .mocked_fit(.sim_several("negbinomial", "treatment")$data,
                              model = "relaxed", intercepts = "treatment"),
    survival = .mocked_fit(.sim_survival_several("three"), model = "spfa",
                           distribution = "weibull"),
    ordered = .mocked_fit(.om_data(), model = "spfa", cutpoints = "treatment"),
    ordered_hierarchical = .mocked_fit(
      .om_data(), model = "spfa", intercepts = "hierarchical",
      prior_het = prior_normal(0, 0.5)
    )
  )
  for (nm in names(fits)) {
    one <- .shown_variables(fits[[nm]])
    imputed <- .shown_variables(.copies_as_imputed(fits[[nm]]))
    expect_true(length(one) > 0L, label = nm)
    expect_identical(setdiff(one, imputed), character(0), label = nm)
  }
  # summary() lists phi beside 1 / sqrt(phi), as for two treatments.
  out <- utils::capture.output(summary(fits$negbinomial))
  expect_true(any(grepl("^ *phi\\[1\\]", out)))
  # The free cut points of an ordered fit are among them, mixed.
  ordered <- .copies_as_imputed(fits$ordered)
  mixed <- .mi_tables(ordered, c(0.025, 0.5, 0.975))$parameters$variable
  expect_true(all(c("cut[1,2]", "cut[3,3]", "cut_gap[1,1]") %in% mixed))
})
