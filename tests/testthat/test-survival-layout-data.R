# The Stan data of mlumr_survival.stan. Until the survival fits switch to it,
# R builds its fields only under the internal option
# `mlumr.survival_layout_data`, for the parity gate and these tests. They are
# additions: every field the two-treatment survival programs receive is sent
# unchanged, `identical()` to the last bit, so the two programs read the same
# doubles wherever they read the same field (the first condition for the same
# draws from the same seed). Pure R: the sampler is replaced by a capture.

.layout_data_fields <- c(
  "n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd", "prior_slope_mean",
  "prior_slope_sd", "prior_slope_dist", "prior_slope_df", "n_pop", "pop_ipd",
  "pop_agd", "n_effect", "effect_mu", "effect_ref", "effect_pop", "n_delta",
  "delta_slope", "delta_ref", "n_slope_par", "slope_map", "hierarchical",
  "n_trt", "trt_of_mu", "prior_trt_mean", "prior_trt_sd", "prior_trt_dist",
  "prior_trt_df", "prior_het_location", "prior_het_scale", "prior_het_dist",
  "prior_het_df", "n_aux_group", "aux_group_of_mu", "agd_row_weight"
)

# The Stan data and program mlumr() hands the sampler, with the option set
# or not.
.sent_survival_data <- function(data, args, layout) {
  sent <- new.env(parent = emptyenv())
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent$program <- model_name
      sent$stan_data <- stan_data
      stop(structure(class = c("sent_survival_data", "condition"),
                     list(message = "sent", call = NULL)))
    },
    .package = "mlumr"
  )
  withr::local_options(mlumr.survival_layout_data = layout)
  tryCatch(
    suppressMessages(suppressWarnings(do.call(mlumr, c(
      list(data), args,
      list(engine = "rstan", chains = 1, iter = 2, warmup = 1, refresh = 0,
           verbose = FALSE, seed = 2026)
    )))),
    sent_survival_data = function(cond) NULL
  )
  as.list(sent)
}

test_that("the layout program's fields are additions to the survival data", {
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  survival <- names(cases)[vapply(cases, function(x) x$group == "survival",
                                  logical(1))]
  expect_gt(length(survival), 30L)
  for (id in survival) {
    case <- cases[[id]]
    dat <- data[[case$data]]$integrated
    old <- .sent_survival_data(dat, case$args, layout = FALSE)
    new <- .sent_survival_data(dat, case$args, layout = TRUE)
    expect_identical(new$program, old$program, label = id)
    expect_null(old$stan_data$aux_group_of_mu, label = id)
    expect_identical(anyDuplicated(names(new$stan_data)), 0L, label = id)
    expect_identical(new$stan_data[names(old$stan_data)], old$stan_data,
                     label = paste0(id, ": fields both programs receive"))
    expect_setequal(setdiff(names(new$stan_data), names(old$stan_data)),
                    .layout_data_fields)
  }
})

test_that("two-treatment survival data get the two-treatment layout", {
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  for (id in c("survival_weibull_spfa", "survival_gengamma_relaxed",
               "survival_weibull_spfa_aux_none")) {
    case <- cases[[id]]
    sd <- .sent_survival_data(data[[case$data]]$integrated, case$args,
                              layout = TRUE)$stan_data
    relaxed <- identical(case$args$model, "relaxed")
    groups <- if (identical(case$args$aux_by, "none")) 1L else 2L
    expect_identical(sd$n_strata, groups, label = id)
    expect_identical(sd$n_aux_group, groups, label = id)
    expect_identical(sd$aux_group_of_mu, as.array(c(1L, groups)), label = id)
    expect_identical(sd$agd_row_weight, as.array(rep(1, sd$n_agd_rows)),
                     label = id)
    expect_identical(sd$n_mu, 2L, label = id)
    expect_identical(as.integer(sd$mu_ipd), rep(1L, sd$n_ipd), label = id)
    expect_identical(as.integer(sd$mu_agd), rep(2L, sd$n_agd_rows), label = id)
    expect_identical(as.integer(sd$pop_ipd), rep(1L, sd$n_ipd), label = id)
    expect_identical(as.integer(sd$pop_agd), rep(2L, sd$n_agd_rows),
                     label = id)
    expect_identical(as.integer(sd$slope_of_mu),
                     if (relaxed) 1:2 else c(1L, 1L), label = id)
    expect_identical(sd$n_delta, if (relaxed) 1L else 0L, label = id)
    expect_identical(sd$hierarchical, 0L, label = id)
    expect_identical(sd$nB, sd$n_mu + sd$n_slope_par, label = id)
    expect_identical(unname(sd$prior_slope_mean[1L, ]),
                     as.numeric(sd$prior_beta_mean), label = id)
    if (relaxed) {
      expect_identical(unname(sd$prior_slope_mean[2L, ]),
                       as.numeric(sd$prior_beta_comparator_mean), label = id)
    }
  }
})
