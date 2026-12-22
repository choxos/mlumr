# Two-treatment survival fits are made by the layout programs
# (mlumr_survival.stan, mlumr_survival_mspline.stan) and stored under the
# names and in the order the four two-treatment programs reported. Pure R:
# the names come from the compiled programs without sampling, and from
# hand-written program names.

test_that("survival is a general layout family", {
  cfg <- get_family_config("survival")
  expect_true(isTRUE(cfg$general_layout))
  expect_identical(unname(cfg$program_estimands[1L]), cfg$predict_prefix)
  for (distribution in c("weibull", "gengamma", "mspline", "pexp")) {
    prefix <- .survival_distribution_info(distribution)$stan_prefix
    expect_true(prefix %in% names(stanmodels), label = distribution)
  }
})

test_that("two-treatment survival fits store exactly the frozen variables", {
  frozen <- .read_two_treatment_captures("survival")
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  for (id in names(frozen)) {
    case <- cases[[id]]
    now <- .two_treatment_capture_fit(data[[case$data]]$integrated, case$args)
    flexible <- case$args$distribution %in% c("mspline", "pexp")
    expect_identical(now$program,
                     if (flexible) "mlumr_survival_mspline" else "mlumr_survival",
                     label = id)
    # No additions but the log prior: the second intercept contrast of the
    # layout programs is not stored.
    for (what in c("stored_variables", "summary_variables")) {
      new <- startsWith(now[[what]], "lprior")
      expect_identical(now[[what]][!new], frozen[[id]][[what]],
                       label = paste0(id, ": ", what))
      parts <- length(.lprior_tags(now$program, now$fit$stan_data))
      expect_identical(now[[what]][new], c(
        sprintf("lprior_parts[%d]", seq_len(parts)), "lprior"
      ), label = paste0(id, ": log prior in the ", what))
    }
  }
})

test_that("the layout programs' survival names map to the stored names", {
  program <- c(
    "surv_pop[1,1,1]", "surv_pop[2,1,1]", "surv_pop[1,2,1]", "surv_pop[2,2,1]",
    "haz_pop[2,1,12]", "cumhaz_pop[1,2,3]", "loghr[1,4]", "loghr[2,4]",
    "rmst_pop[2,1]", "rmst_diff[2]", "delta[1]", "delta_conditional[1]",
    "delta_conditional[2]", "aux_of_mu[1]", "aux_of_mu[2]", "aux2_of_mu[1]",
    "aux2_of_mu[2]", "scoef_of_mu[1,3]", "scoef_of_mu[2,3]", "mu[2]",
    "beta[1,2]", "delta_beta[1,1]", "lscoef[2,1]", "log_L_ipd[4]", "lp__"
  )
  expect_identical(
    .two_treatment_names(program, "survival", "spfa"),
    c("surv_index_index[1]", "surv_comparator_index[1]",
      "surv_index_comparator[1]", "surv_comparator_comparator[1]",
      "haz_comparator_index[12]", "cumhaz_index_comparator[3]",
      "loghr_index[4]", "loghr_comparator[4]", "rmst_comparator_index",
      "rmst_diff_comparator", "delta_index", "delta_conditional",
      "delta_conditional[2]", "aux_val", "aux_val_cmp", "aux2_val",
      "aux2_val_cmp", "scoef_idx[3]", "scoef_cmp[3]", "mu_comparator",
      "beta[2]", "delta_beta[1]", "lscoef[2,1]", "log_L_ipd[4]", "lp__")
  )
  # The other families keep their names for these.
  expect_identical(
    .two_treatment_names(c("aux_of_mu[1]", "loghr[1,2]"), "binomial", "spfa"),
    c("aux_of_mu[1]", "loghr[1,2]")
  )
})

test_that("stored survival variables are put in the frozen order", {
  stored <- c("lp__", "beta_tilde[1]", "u_lscoef[1,1]", "sigma_smooth[1]",
              "allbeta[1]", "eta_ipd[1]", "mu_index", "mu_comparator",
              "beta_index[1]", "beta_comparator[1]", "lscoef[1,1]",
              "scoef[1,1]", "scoef_idx[1]", "scoef_idx[2]", "scoef_cmp[1]",
              "scoef_cmp[2]", "log_L_ipd[1]", "delta_conditional",
              "delta_conditional[2]", "delta_index", "delta_comparator",
              "delta_beta[1]", "surv_index_index[1]",
              "surv_comparator_index[1]", "surv_index_index[2]",
              "surv_comparator_index[2]", "haz_index_index[1]",
              "haz_index_index[2]", "cumhaz_index_index[1]",
              "cumhaz_index_index[2]", "loghr_index[1]", "loghr_comparator[1]",
              "loghr_index[2]", "loghr_comparator[2]", "rmst_index_index",
              "rmst_comparator_index", "rmst_diff_index",
              "rmst_diff_comparator", "log_lik_ipd[1]", "log_lik_agd[1]")
  expect_identical(
    stored[.two_treatment_order(stored, "survival")],
    c("lp__", "beta_tilde[1]", "u_lscoef[1,1]", "sigma_smooth[1]",
      "allbeta[1]", "mu_index", "mu_comparator", "beta_index[1]",
      "beta_comparator[1]", "eta_ipd[1]", "lscoef[1,1]", "scoef[1,1]",
      "scoef_idx[1]", "scoef_idx[2]", "scoef_cmp[1]", "scoef_cmp[2]",
      "log_L_ipd[1]", "delta_conditional", "delta_index", "delta_comparator",
      "delta_beta[1]", "surv_index_index[1]", "surv_index_index[2]",
      "surv_comparator_index[1]", "surv_comparator_index[2]",
      "haz_index_index[1]", "haz_index_index[2]", "cumhaz_index_index[1]",
      "cumhaz_index_index[2]", "loghr_index[1]", "loghr_index[2]",
      "loghr_comparator[1]", "loghr_comparator[2]", "rmst_index_index",
      "rmst_comparator_index", "rmst_diff_index", "rmst_diff_comparator",
      "log_lik_ipd[1]", "log_lik_agd[1]")
  )
  parametric <- c("beta_tilde[1]", "aux_raw[1,1]", "aux2_raw[1,1]",
                  "allbeta[1]", "eta_ipd[1]", "mu_index", "mu_comparator",
                  "beta[1]", "aux_val", "aux_val_cmp", "aux2_val",
                  "aux2_val_cmp", "lp__")
  expect_identical(
    parametric[.two_treatment_order(parametric, "survival")],
    c("beta_tilde[1]", "aux_raw[1,1]", "aux2_raw[1,1]", "allbeta[1]",
      "mu_index", "mu_comparator", "beta[1]", "eta_ipd[1]", "aux_val",
      "aux_val_cmp", "aux2_val", "aux2_val_cmp", "lp__")
  )
})

test_that("a pars selection of a survival fit reaches the program's variables", {
  expect_identical(
    .two_treatment_native(c("aux_val", "aux_val_cmp", "aux2_val_cmp",
                            "scoef_idx", "scoef_cmp", "loghr_comparator",
                            "surv_index_comparator", "cumhaz_comparator_index",
                            "rmst_index_index", "rmst_diff_index",
                            "delta_comparator", "delta_conditional",
                            "mu_index", "beta_comparator", "delta_beta",
                            "lscoef", "log_L_ipd"), "survival"),
    c("aux_of_mu", "aux_of_mu", "aux2_of_mu", "scoef_of_mu", "scoef_of_mu",
      "loghr", "surv_pop", "cumhaz_pop", "rmst_pop", "rmst_diff", "delta",
      "delta_conditional", "mu", "beta", "delta_beta", "lscoef", "log_L_ipd")
  )
  keep <- .two_treatment_pars(
    list(pars = c("aux_val_cmp", "loghr_index", "haz_index_comparator")),
    "survival"
  )
  expect_identical(keep$pars, c("aux_of_mu", "loghr", "haz_pop"))
  stored <- c("mu_index", "aux_val", "aux_val_cmp", "delta_conditional",
              "loghr_index[1]", "loghr_comparator[1]", "scoef_idx[1]",
              "scoef_cmp[1]", "lp__")
  kept <- function(pars, include = TRUE) {
    stored[.two_treatment_stored(stored, list(pars = pars, include = include),
                                 "survival")]
  }
  expect_identical(kept(c("loghr_index", "aux_val_cmp")),
                   c("loghr_index[1]", "aux_val_cmp", "lp__"))
  expect_identical(kept(c("scoef_idx", "delta_conditional"), FALSE),
                   c("mu_index", "aux_val", "aux_val_cmp", "loghr_index[1]",
                     "loghr_comparator[1]", "scoef_cmp[1]", "lp__"))
})
