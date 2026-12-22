# The fitted rate of each observed arm of a count fit: the events the model
# expects in the arm's own rows over the arm's own person-time. Unlike the
# population estimands, it reads no target weights (`rate_row_weights` of
# set_agd()), only the fields of the likelihood.

#' Fitted rate of each arm over its observed person-time
#'
#' For each observed arm of a fit of counts, the events the model expects in
#' the arm's own patients and aggregate rows over the person-time they
#' report, divided by that person-time, per posterior draw; with the arm's
#' observed events, its person-time and its crude rate beside it. It answers
#' "what rate does the model fit to this arm as observed", the number to set
#' beside the arm's crude rate.
#'
#' This is not a population estimand. [predict()] and [marginal_effects()]
#' standardize rates to a population, whose aggregate rows weigh their
#' patients or their exposures as declared with `rate_row_weights` in
#' [set_agd()]; the fitted rate weighs each row and each patient by its own
#' person-time, as the likelihood reads them, and does not change with that
#' declaration.
#'
#' @section Definition:
#' An arm is a treatment in a study (the `arms` of [combine_data()]). Its
#' fitted rate at draw `s` is
#'
#' \deqn{R_s = \frac{\sum_i \mathrm{E}_s[y_i] + \sum_k
#'   \mathrm{E}_s[r_k]}{\sum_i T_i + \sum_k T_k},}{R_s = (sum_i E_s[y_i] +
#'   sum_k E_s[r_k]) / (sum_i T_i + sum_k T_k),}
#'
#' over the arm's patients `i` and its aggregate rows `k`, with person-time
#' `T` and expected events under the row's own likelihood:
#'
#' * a patient with counts: \eqn{T_i} is the exposure and the expected
#'   events are \eqn{T_i \exp(\mu_a + x_i'\beta_g)}{T_i exp(mu_a + x_i'
#'   beta_g)};
#' * an aggregate row of counts: \eqn{T_k} is `outcome_E` and the expected
#'   events are \eqn{T_k} times the mean of \eqn{\exp(\mu_a +
#'   x'\beta_g)}{exp(mu_a + x' beta_g)} over the row's integration points
#'   (weighted by their counts on a row given as strata, [set_strata()]);
#' * a binary patient or binary aggregate row with a follow-up time `t`,
#'   fitted beside counts: \eqn{T} is the planned person-time (`t`, or
#'   `n * t` for a row of `n` patients) and the expected events are the
#'   expected number of patients with the event, `n` times the mean over the
#'   points of \eqn{1 - \exp(-t \exp(\mu_a + x'\beta_g))}{1 - exp(-t
#'   exp(mu_a + x' beta_g))}, the complementary log-log reading the fit
#'   uses.
#'
#' \eqn{\mu_a} is the intercept the likelihood gives the row: the arm's own
#' intercept, which under `intercepts = "hierarchical"` is its own study
#' effect \eqn{\mu_0 + d_t + \tau z_a}, not the typical or a new study,
#' since the quantity describes the arm as observed; under `intercepts =
#' "treatment"` the intercept the arm shares with its treatment.
#' \eqn{\beta_g} are the slopes of its slope group. The negative binomial
#' has the mean of the Poisson, so the dispersion does not enter.
#'
#' The crude rate is the observed events over the same person-time, and
#' `ratio` is the posterior mean of the fitted rate over the crude rate, the
#' expected events over the observed events; its interval is that of the
#' fitted rate divided by the crude rate. Where the arm has no event the
#' crude rate is zero and `ratio` is `NA`. For binary rows the crude rate
#' counts patients with the event over planned person-time; it is not the
#' hazard of the rows, which [naive()] estimates from the follow-up
#' schedule.
#'
#' @param object An `mlumr_fit` of counts (`family = "poisson"` or
#'   `"negbinomial"`, including binary data with `follow_up` fitted beside
#'   counts), or an `mlumr_mi_fit` of such fits, whose draws are mixed.
#' @param summary If `TRUE` (default), one row per arm; if `FALSE`, the
#'   draws of the fitted rate, one column per arm.
#' @param probs Probabilities of the posterior quantiles.
#' @param ... Not used; an argument given here is refused.
#' @return With `summary = TRUE`, a data frame of class `mlumr_fitted_rate`,
#'   one row per arm: `variable` (the column of the draws), `study`,
#'   `treatment`, `type` (`"ipd"` or `"agd"`), `events` (observed),
#'   `person_time`, `crude_rate`, the posterior `mean`, `sd` and quantiles of
#'   the fitted rate, and `ratio`. An imputed fit adds `between_var` and
#'   `between_share`, as its other estimands do. With `summary = FALSE`, a
#'   data frame of draws, one column per arm.
#' @seealso [predict()] and [marginal_effects()] for the population
#'   estimands; [naive()] for the arms' rates without a model.
#' @examples
#' \dontrun{
#' ipd <- set_ipd(caries_ipd, treatment = "treatment", outcome = "dmft",
#'                family = "poisson", exposure = "exposure",
#'                covariates = c("age", "log_cfu"))
#' agd <- set_agd(caries_agd, treatment = "treatment", family = "poisson",
#'                outcome_r = "r", outcome_E = "E",
#'                cov_means = c("age_mean", "log_cfu_mean"),
#'                cov_sds = c("age_sd", "log_cfu_sd"))
#' dat <- add_integration(
#'   combine_data(ipd, agd), n_int = 64,
#'   age = distr(qnorm, mean = age_mean, sd = age_sd),
#'   log_cfu = distr(qnorm, mean = log_cfu_mean, sd = log_cfu_sd)
#' )
#' fit <- mlumr(dat, model = "spfa", link = "log", seed = 2026)
#' # The rate the model fits to each arm, beside the arm's crude rate: the
#' # SDF patients' events over their exposure, and the NSF row's events
#' # over its person-time.
#' fitted_rate(fit)
#' # The comparator rate standardized to the comparator population, a
#' # population estimand; with one aggregate row it is the same number.
#' predict(fit, population = "comparator")
#' }
#' @export
fitted_rate <- function(object, summary = TRUE,
                        probs = c(0.025, 0.5, 0.975), ...) {
  .refuse_dots("fitted_rate", ...)
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)
  if (inherits(object, "mlumr_mi_fit")) {
    return(.fitted_rate_imputed(object, summary, probs))
  }
  .validate_mlumr_fit_object(object)
  .check_fitted_rate_family(object)
  arms <- .fitted_rate_arms(object)
  draws <- .fitted_rate_draws(object, arms)
  if (!summary) return(draws)
  .fitted_rate_table(arms$table, list(draws), probs)
}

#' Refuse, by name, the fits whose arms have no rate over person-time
#'
#' Counts, and binary data with follow-up fitted beside counts, are fits of
#' the count family (mlumr() gives such pairs `"poisson"` or
#' `"negbinomial"`); every other family is refused with its reason.
#' @noRd
.check_fitted_rate_family <- function(object) {
  family <- object$family %||% "binomial"
  if (.is_count_family(family)) return(invisible(TRUE))
  why <- switch(
    family,
    normal = paste0("a continuous outcome has a mean, not events over ",
                    "person-time"),
    survival = paste0("a time-to-event fit has a hazard that changes over ",
                      "time; predict() reports its hazards and survival"),
    binomial = paste0("binary outcomes without follow-up times have ",
                      "probabilities, not rates; binary data are fitted as ",
                      "rates only with `follow_up` beside counts"),
    ordered = paste0("ordered categories have probabilities, not events over ",
                     "person-time; predict() reports them"),
    "its outcomes are not counts over person-time"
  )
  stop(sprintf(paste0(
    "fitted_rate() reads fits of counts over person-time (family = ",
    "\"poisson\" or \"negbinomial\", or binary data with `follow_up` ",
    "fitted beside counts). This fit is family = \"%s\": %s."
  ), family, why), call. = FALSE)
}

#' The observed arms of a fit, with their rows, events and person-time
#'
#' Patients and aggregate rows are grouped by their arm, never by their
#' population: a study population can hold the arms of several treatments.
#' Person-time is that of the likelihood: a patient's exposure (`E_ipd`) or
#' follow-up time (`follow_up_ipd`, binary patients beside count rows), and
#' a row's exposure as `.rate_row_exposure()` gives it, `outcome_E` or the
#' planned `n * t` of binary rows paired with counts.
#' @return A list: `table` (one row per arm: `variable`, `study`,
#'   `treatment`, `type`, `events`, `person_time`, `crude_rate`), `ipd` and
#'   `agd` (the arm of each row of the Stan data), `pt_ipd` and `pt_agd`
#'   (person-time of each row), `timed_ipd` and `timed_agd` (binary rows
#'   read with their follow-up).
#' @noRd
.fitted_rate_arms <- function(object) {
  sd <- object$stan_data
  data <- object$data
  rows <- .layout_rows(data)
  n_ipd <- as.integer(sd$n_ipd %||% 0L)
  n_agd <- as.integer(sd$n_agd_rows %||% 0L)
  if (length(rows$arm_ipd) != n_ipd || length(rows$arm_agd) != n_agd) {
    stop("The rows of this fit's data do not match the rows it was fitted ",
         "with, so its arms cannot be read.", call. = FALSE)
  }
  timed_ipd <- length(sd$follow_up_ipd) > 0L
  timed_agd <- n_agd > 0L && !(as.integer(sd$agd_family) %in% 3:4)
  pt_ipd <- if (timed_ipd) as.numeric(sd$follow_up_ipd) else
    as.numeric(sd$E_ipd)
  pt_agd <- if (n_agd) {
    .rate_row_exposure(data$agd$data, timed = timed_agd)
  } else {
    numeric(0)
  }
  y <- as.numeric(sd$y_ipd)
  r <- as.numeric(sd$r_agd)
  arms <- rows$arms
  used <- sort(unique(c(rows$arm_ipd, rows$arm_agd)))
  arms <- arms[match(used, arms$arm), , drop = FALSE]
  events <- vapply(arms$arm, function(a) {
    sum(y[rows$arm_ipd == a]) + sum(r[rows$arm_agd == a])
  }, numeric(1))
  person_time <- vapply(arms$arm, function(a) {
    sum(pt_ipd[rows$arm_ipd == a]) + sum(pt_agd[rows$arm_agd == a])
  }, numeric(1))
  label <- sprintf("%s (%s)", arms$study, arms$treatment)
  table <- data.frame(
    variable = sprintf("fitted_rate[%s]", label),
    study = as.character(arms$study),
    treatment = as.character(arms$treatment),
    type = as.character(arms$type),
    events = events, person_time = person_time,
    crude_rate = events / person_time,
    stringsAsFactors = FALSE
  )
  rownames(table) <- NULL
  list(table = table, arm = arms$arm, ipd = rows$arm_ipd, agd = rows$arm_agd,
       pt_ipd = pt_ipd, pt_agd = pt_agd, timed_ipd = timed_ipd,
       timed_agd = timed_agd)
}

#' Intercept and slope draws of a fit, by intercept and slope group code
#'
#' Fits of the second shape store `mu[a]` (under hierarchical intercepts the
#' arm's own study effect) and `beta[g,c]`; two-treatment fits store
#' `mu_index` and `mu_comparator` (intercepts 1 and 2) and `beta`, or
#' `beta_index` and `beta_comparator` under the relaxed model (slope groups
#' 1 and 2).
#' @return A list of two functions: `mu(a)` (a draw vector) and `slopes(g)`
#'   (draws by covariates).
#' @noRd
.fitted_rate_coefficients <- function(object) {
  if (.is_network_data(object$data)) {
    return(list(
      mu = function(a) {
        col <- sprintf("mu[%d]", a)
        .require_draw_columns(object$draws, col, "intercept")
        object$draws[[col]]
      },
      slopes = function(g) .group_slopes(object, g)
    ))
  }
  p <- .conditional_parameters(object, object$data$covariates)
  list(
    mu = function(a) p[[c("mu_index", "mu_comparator")[[a]]]],
    slopes = function(g) {
      if (p$is_relaxed) p[[c("beta_index", "beta_comparator")[[g]]]] else
        p$beta
    }
  )
}

#' Log events per unit person-time at given linear predictors
#'
#' The linear predictor itself for counts; for binary patients followed for
#' `t`, the log probability of the event by `t` under the complementary
#' log-log link with offset `log(t)`, less `log(t)`.
#' @param eta Draws by profiles.
#' @param log_t `NULL` for counts, else the log follow-up of each profile.
#' @noRd
.fitted_rate_log_events <- function(eta, log_t = NULL) {
  if (is.null(log_t)) return(eta)
  off <- matrix(log_t, nrow(eta), ncol(eta), byrow = TRUE)
  lp <- .binary_log_probs(as.vector(eta + off), "cloglog")$event
  matrix(lp, nrow(eta)) - off
}

#' Draws of the fitted rate of every arm
#'
#' Per arm, the weighted mean over its profiles (each patient, each
#' integration point of each row) of the events per unit person-time, each
#' profile weighted by its share of the arm's person-time: a patient by its
#' person-time, a point by its row's person-time times its weight within the
#' row. Formed on the log scale by `.log_wmean_exp_rows()`.
#' @param arms `.fitted_rate_arms()` output.
#' @return A data frame of draws, one column per arm.
#' @noRd
.fitted_rate_draws <- function(object, arms) {
  sd <- object$stan_data
  coef <- .fitted_rate_coefficients(object)
  n_cov <- sd$n_cov
  slope_of_mu <- as.integer(sd$slope_of_mu)
  mu_ipd <- as.integer(sd$mu_ipd)
  mu_agd <- as.integer(sd$mu_agd)
  # `nrow` is given: without covariates the matrices have no entries.
  x_ipd <- if (length(arms$ipd)) {
    matrix(as.numeric(sd$X_ipd), nrow = NROW(sd$X_ipd), ncol = n_cov)
  }
  n_int <- sd$n_int
  pw <- if (length(arms$agd)) .fit_point_weights(sd)
  eta_of <- function(a, x) coef$mu(a) + coef$slopes(slope_of_mu[a]) %*% t(x)
  out <- lapply(seq_along(arms$arm), function(j) {
    arm <- arms$arm[[j]]
    total <- arms$table$person_time[[j]]
    ell <- list()
    w <- list()
    i <- which(arms$ipd == arm)
    for (a in unique(mu_ipd[i])) {
      ia <- i[mu_ipd[i] == a]
      eta <- eta_of(a, x_ipd[ia, , drop = FALSE])
      ell[[length(ell) + 1L]] <- .fitted_rate_log_events(
        eta, if (arms$timed_ipd) log(arms$pt_ipd[ia])
      )
      w[[length(w) + 1L]] <- arms$pt_ipd[ia] / total
    }
    for (k in which(arms$agd == arm)) {
      x <- matrix(sd$X_int[k, , ], nrow = n_int, ncol = n_cov)
      eta <- eta_of(mu_agd[[k]], x)
      log_t <- if (arms$timed_agd) {
        rep(log(as.numeric(sd$follow_up_agd[[k]])), n_int)
      }
      ell[[length(ell) + 1L]] <- .fitted_rate_log_events(eta, log_t)
      point <- if (is.null(pw)) rep(1 / n_int, n_int) else pw[k, ]
      w[[length(w) + 1L]] <- arms$pt_agd[[k]] / total * point
    }
    exp(.log_wmean_exp_rows(do.call(cbind, ell), unlist(w)))
  })
  stats::setNames(as.data.frame(out), arms$table$variable)
}

#' The summary of the fitted rates: the arms' table and their draws
#' @param draws A list of draw data frames, one per fit (imputation).
#' @noRd
.fitted_rate_table <- function(table, draws, probs) {
  s <- if (length(draws) > 1L) {
    .mi_mix_draws(draws, probs)
  } else {
    .summarize_draw_matrix(draws[[1L]], probs)
  }
  out <- cbind(table, s, row.names = NULL)
  out$ratio <- ifelse(out$events > 0, out$mean / out$crude_rate, NA_real_)
  .mlumr_result(out, "mlumr_fitted_rate")
}

#' fitted_rate() of an imputed fit
#'
#' Each imputation's draws on its own data, mixed. The arms' observed events
#' and person-time must agree between the imputations, which impute
#' covariates and not outcomes.
#' @noRd
.fitted_rate_imputed <- function(object, summary, probs) {
  fits <- object$fits
  for (f in fits) .check_fitted_rate_family(f)
  arms <- lapply(fits, .fitted_rate_arms)
  if (!all(vapply(arms, function(a) identical(a$table, arms[[1L]]$table),
                  logical(1)))) {
    stop("The imputations' fits give the arms different events or ",
         "person-time, so their fitted rates cannot be mixed.", call. = FALSE)
  }
  draws <- Map(.fitted_rate_draws, fits, arms)
  if (!summary) {
    mixed <- do.call(rbind, draws)
    rownames(mixed) <- NULL
    attr(mixed, "imputation") <- rep(seq_along(draws),
                                     vapply(draws, nrow, numeric(1)))
    return(mixed)
  }
  .fitted_rate_table(arms[[1L]]$table, draws, probs)
}

#' @export
print.mlumr_fitted_rate <- function(x, ...) {
  cat("Fitted rate of each arm over its observed person-time\n")
  NextMethod()
  cat(paste0(
    "  events, person_time, crude_rate: observed; mean to the quantiles: ",
    "the model's\n  expected events over the same person-time; ratio: ",
    "mean over crude_rate.\n  Not a population estimand: see predict() for ",
    "rates standardized to a population.\n"
  ))
  invisible(x)
}
