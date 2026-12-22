# The Stan data of mlumr_survival.stan and mlumr_survival_mspline.stan, which
# fit every survival model. The fields .mlumr_survival_layout() builds are
# additions: every field the two-treatment survival programs received is sent
# unchanged, `identical()` to the last bit, so the layout programs read the
# same doubles wherever they read the same field (the first condition for the
# same draws from the same seed). The data without the additions are made by
# replacing .mlumr_survival_layout() with a function that adds nothing. Pure
# R: the sampler is replaced by a capture.

.layout_data_fields <- c(
  "n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd", "prior_slope_mean",
  "prior_slope_sd", "prior_slope_dist", "prior_slope_df", "n_pop", "pop_ipd",
  "pop_agd", "n_effect", "effect_mu", "effect_ref", "effect_pop", "n_delta",
  "delta_slope", "delta_ref", "n_slope_par", "slope_map", "hierarchical",
  "n_trt", "trt_of_mu", "prior_trt_mean", "prior_trt_sd", "prior_trt_dist",
  "prior_trt_df", "prior_het_location", "prior_het_scale", "prior_het_dist",
  "prior_het_df", "n_aux_group", "aux_group_of_mu", "agd_row_weight"
)
# The flexible baselines' prediction and RMST bases, by shape group.
.group_basis_fields <- c(pred_basis_group = "pred_basis",
                         pred_ibasis_group = "pred_ibasis",
                         rmst_ibasis_group = "rmst_ibasis")

# The Stan data and program mlumr() hands the sampler, with the layout fields
# or without them.
.sent_survival_data <- function(data, args, layout) {
  sent <- new.env(parent = emptyenv())
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent$program <- model_name
      sent$stan_data <- stan_data
      stop(structure(class = c("sent_survival_data", "condition"),
                     list(message = "sent", call = NULL)))
    },
    # Six events at three times in an arm leave some posteriors improper, which
    # these tests of the data sent do not ask about.
    .check_survival_exact_times = function(...) invisible(TRUE),
    .package = "mlumr"
  )
  if (!layout) {
    local_mocked_bindings(
      .mlumr_survival_layout = function(stan_data, ...) stan_data,
      .package = "mlumr"
    )
  }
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
    flexible <- !is.null(old$stan_data$n_scoef)
    expect_setequal(setdiff(names(new$stan_data), names(old$stan_data)),
                    c(.layout_data_fields,
                      if (flexible) names(.group_basis_fields)))
    # A renamed field is not seen by the comparison above: each group's
    # bases are the two-treatment matrices themselves, group 1 the index
    # study's and the last group the comparator's.
    if (flexible) {
      groups <- new$stan_data$n_aux_group
      for (f in names(.group_basis_fields)) {
        stem <- .group_basis_fields[[f]]
        arr <- new$stan_data[[f]]
        expect_identical(dim(arr),
                         c(groups, dim(old$stan_data[[stem]])), label = id)
        for (g in seq_len(groups)) {
          want <- old$stan_data[[if (g == 1L) stem else paste0(stem, "_cmp")]]
          expect_identical(matrix(arr[g, , ], nrow(want)), want,
                           label = paste(id, f, g))
        }
      }
    }
  }
})

test_that("two-treatment survival data get the two-treatment layout", {
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  for (id in c("survival_weibull_spfa", "survival_gengamma_relaxed",
               "survival_weibull_spfa_aux_none", "survival_mspline_relaxed",
               "survival_pexp_spfa_aux_none")) {
    case <- cases[[id]]
    dat <- data[[case$data]]$integrated
    sd <- .sent_survival_data(dat, case$args, layout = TRUE)$stan_data
    relaxed <- identical(case$args$model, "relaxed")
    groups <- if (identical(case$args$aux_by, "none")) 1L else 2L
    expect_identical(sd$n_strata, groups, label = id)
    expect_identical(sd$n_aux_group, groups, label = id)
    expect_identical(sd$aux_group_of_mu, as.array(c(1L, groups)), label = id)
    # The one comparator arm weighs its patients, the rows of its pseudo-IPD,
    # although tied rows reach the sampler aggregated.
    expect_identical(sd$agd_row_weight,
                     as.array(as.numeric(nrow(dat$agd$pseudo_ipd))),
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
