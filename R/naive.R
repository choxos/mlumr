#' Naive unadjusted indirect comparison
#'
#' Compute an unadjusted (naive) indirect treatment comparison by comparing
#' crude outcomes from the IPD and AgD without any covariate adjustment.
#' The index outcome remains marginal over the index-study population and the
#' comparator outcome remains marginal over the comparator population. The
#' contrast therefore has no single standardized target population. It returns
#' the link-scale contrast plus the two observed marginal outcomes and available
#' natural-scale contrasts.
#'
#' The two arms are observed directly, so their intervals are exact: the
#' Clopper-Pearson interval for a binomial proportion and the Garwood interval
#' for a Poisson rate, pooled across aggregate rows. The arm standard errors
#' and the contrasts use the boundary pseudo-count `(r + 0.5) / (n + 1)` when
#' an arm has zero or all events, or 0.5 events for a zero Poisson count; the
#' reported crude proportions and rates are unchanged. The link-scale
#' contrast, the log risk ratio and the risk difference get Wald intervals,
#' whose coverage is approximate.
#'
#' Scale note: `$estimate` is the contrast on the scale of the link, where
#' the null is 0. For a binomial outcome it is the difference of the
#' link-transformed proportions: under the default logit link
#' `exp(result$estimate)` is the odds ratio, under the cloglog link it is the
#' ratio of `-log(1 - p)`, and under the probit link it has no ratio scale.
#' The binomial risk ratio is `exp(result$log_rr)`. For a count outcome
#' `exp(result$estimate)` is the rate ratio, for a normal outcome
#' `$estimate` is the mean difference, and for survival
#' `exp(result$estimate)` is the hazard ratio. In [marginal_effects()] the
#' binomial `lor` is a log odds ratio, comparable with `$estimate` under the
#' logit link, while its risk, rate and hazard ratios are on the natural
#' scale, where the null is 1: compare the risk ratio with
#' `exp(result$log_rr)`.
#'
#' @param data An `mlumr_data` object from [combine_data()], or multiply
#'   imputed data, whose per-imputation results are pooled by Rubin's rules
#'   (see the section on multiple imputation)
#' @param link Link function. For binomial: `"logit"` (default), `"probit"`,
#'   or `"cloglog"`. For normal and count outcomes: ignored (identity/log always used).
#'   For data with more than two treatments or studies it is checked and does
#'   not change the effects, which are those of [marginal_effects()].
#'   For survival: ignored (an unadjusted proportional-hazards log hazard
#'   ratio is returned; see the section on survival outcomes). If `NULL`, uses
#'   the canonical default.
#' @param conf_level Confidence level for the interval (default 0.95)
#' @param pool,weights For data with more than two treatments or studies:
#'   `pool = "none"` (default) gives one contrast per pair of arms, and
#'   `pool = "treatment"` pools the arms of each treatment with `weights`,
#'   as [marginal_effects()] takes them: `"n"`, numbers named by study, or a
#'   data frame with columns `treatment`, `study` and `weight`. Weights are
#'   required when a treatment has several arms. See the section on several
#'   treatments.
#'
#' @section Several treatments or studies:
#' For data of more than two treatments or studies (see [combine_data()]) in
#' the binomial, normal, poisson and negbinomial families, the result is a
#' table with the rows, effects and scales of [marginal_effects()] for a fit
#' of the same data: for each pair of treatments, the earlier in the data
#' (A) against the later (B), one contrast per pair of an A arm and a B arm,
#' as `h(A) - h(B)` on the effect's scale `h`: the log odds ratio, the risk
#' difference and the risk ratio for the binomial family (whatever `link`),
#' the mean difference for the normal family and the rate ratio for counts.
#' Each arm's crude outcome is that of its own data, formed as for the two
#' arms of the two-treatment comparison, with the same standard errors, so
#' every row compares two populations without covariate adjustment and says
#' so. With `pool = "treatment"` the arms of each treatment are pooled on
#' the effect's scale, `sum_j a_j h(A_j) - sum_l b_l h(B_l)` with the
#' weights normalized within each treatment, which is the mean of the pair
#' contrasts with pair weights `a_j b_l`; a pooled ratio is a weighted
#' geometric mean, and `averaged_on` names the scale averaged.
#'
#' The arms are independent, and a contrast is a difference of two arm
#' scores, so contrasts that share an arm covary through it: the `vcov`
#' attribute holds the covariance of all the rows, and a pooled row's
#' standard error comes from it. For a ratio (`RR`) the estimate and the
#' interval are ratios and `se` is that of the log ratio, the scale of
#' `vcov`. For the negative binomial family the dispersion is estimated
#' once from every patient-level arm, with one rate per arm and the exposure
#' offset, which is the two-treatment model when there is one such arm; with
#' none it is not estimated, and the standard errors are the Poisson ones,
#' with a warning.
#'
#' The result has class `mlumr_naive_network`: a data frame with columns
#' `variable`, `effect`, `treatment_a`, `study_a`, `treatment_b`, `study_b`,
#' `contrast`, `population` (`NA`: there is no target), `averaged_on` when
#' pooled, `estimate`, `se`, `lower`, `upper`, `adjustment` and `note`, and
#' attributes `vcov`, `weights` (when pooled), `arms` (each arm's crude
#' outcome), `phi`, `family` and `conf_level`. With `pool = "treatment"`
#' every row is pooled, so an arm of weight zero is read by no row and
#' nothing of it is estimated: not its summary (`NA`, with `in_rows` false
#' in `arms`) nor, for the negative binomial, its share of the dispersion.
#' Multiply imputed data of this shape are refused; call `naive()` on each
#' imputation.
#'
#' @section Normal-family weighting:
#' Across multiple AgD rows the normal-family comparator mean here is
#' population weighted using `outcome_n`, matching the Bayesian ML-UMR
#' comparator-population estimand. `outcome_n` is required when there is more
#' than one row; a single row has weight one. The comparator-mean variance
#' combines independent, mutually exclusive strata as `sum(w^2 * se^2)` using
#' normalized population weights. The same weighting applies to [stc()].
#'
#' @section Survival outcomes:
#' For right-censored data, with or without delayed entry, the result is the
#' log hazard ratio of a Cox model with the treatment as its only covariate,
#' and `$method` is `"cox"`. The partial likelihood needs exact event times,
#' so where a time is left- or interval-censored the same proportional-hazards
#' model is fitted by maximum likelihood with a piecewise-constant baseline
#' hazard in place of the unspecified one, and `$method` is `"pexp"`. Its
#' knots (up to seven, and no more than half the number of events) are at
#' quantiles of where the pooled events are: an exact time, or the middle
#' of the interval a time is known to. The result holds them as `knots`.
#' On exact times this model approaches the Cox model as its knots
#' multiply; it is not the same estimator. The median survival times are
#' then those of the nonparametric (Turnbull) estimate for interval-censored
#' data, and are not estimated for an arm with delayed entry. That estimate
#' gives each of its intervals a mass but does not say where in the interval
#' the mass lies, so where the survival curve reaches one half inside an
#' interval the data are compatible with any median in it:
#' [survival::survfit()] reports its midpoint, `median_interval` holds the
#' interval (`NA` where the median is a single time), and the printed result
#' says so. The comparison needs an
#' event in each arm, and is refused where the censoring leaves the hazard
#' ratio unidentified. Both models have one baseline hazard for the two arms,
#' as [mlumr()] has with `aux_by = "none"`, so `naive()` has no `aux_by`;
#' the median survival times are each arm's own.
#'
#' @section Negative binomial counts:
#' For `family = "negbinomial"` the crude rates and their contrasts are those
#' of the Poisson family; the standard errors allow for the extra variation.
#' A comparator row reports one total count, which says little about the
#' dispersion of the counts it sums, so the dispersion `phi` is estimated
#' from the index patients (the negative binomial model with an intercept
#' and the exposure offset, fitted by maximum likelihood) and taken to hold
#' in the comparator study, with a row's exposure divided equally
#' among its `outcome_n` patients. That model has no covariates, so variation
#' in rate that covariates would explain counts as extra variation, and its
#' `phi` is typically smaller than the one [stc()] estimates. The variance of
#' a log rate is then
#' `1 / events + sum(e^2) / (phi * sum(e)^2)` over the arm's patient
#' exposures `e`. `phi` is used as if known, so the intervals are somewhat
#' narrow in a small index study. Where the patients' counts are no more
#' variable than a Poisson model allows, the estimate of `1 / phi` is zero
#' and the result is the Poisson one. With no events in the index IPD, or
#' where no maximum of the likelihood over the dispersion is found, the
#' dispersion is not estimated: `phi` is `NA`, a warning says so, and the
#' standard errors are the Poisson ones. The result holds `phi`; each limit
#' of an arm interval is the wider of the exact Poisson limit and the Wald
#' limit on the log scale, since the exact Poisson interval does not allow
#' for the extra variation. The comparator rows are taken to share one
#' baseline rate. [stc()] treats the family the same way, with the
#' dispersion of its covariate model.
#'
#' @section Multiple imputation:
#' With multiply imputed data (see [imputations()]) the comparison is
#' computed in each imputation and pooled by Rubin's rules: the estimate is
#' the mean of the `m` estimates, its variance the total
#' `T = W + (1 + 1/m) B` of the mean within-imputation variance `W` and the
#' between-imputation variance `B`, and its interval uses the t distribution
#' with Rubin's (1987) degrees of freedom `(m - 1) (1 + 1/r)^2`,
#' `r = (1 + 1/m) B / W`. The intervals here use normal quantiles, so the
#' complete-data degrees of freedom are infinite and the Barnard and Rubin
#' (1999) degrees of freedom are Rubin's. Every estimate with a standard
#' error is pooled this way, and its interval is replaced where it is a Wald
#' interval; an interval that is not a Wald interval and differs between
#' imputations is `NA`, since averaging interval limits does not give an
#' interval. A number that differs between imputations and has no standard
#' error is averaged (Rubin's point estimate) and named in `$mi$averaged`;
#' anything else that differs is `NULL`. The limits and values not pooled are
#' named in `$mi$unpooled`.
#' `$mi$pooled` holds, per
#' pooled quantity, `estimate`, `within` (`W`), `between` (`B`), `total`
#' (`T`), `df`, `lambda` (`(1 + 1/m) B / T`, the share of the total variance
#' due to the missing data), and `lower` and `upper`, the limits the result
#' reports for the quantity (`NA` where it reports none); `$imputations`
#' holds the `m` results. `naive()` reads no covariates, so its estimates are the same
#' in every imputation and `B` is 0.
#'
#' @return An object of class `mlumr_naive`; for data with more than two
#'   treatments or studies, one of class `mlumr_naive_network` (see the
#'   section on several treatments).
#' @export
#'
#' @examples
#' \dontrun{
#' result <- naive(dat)
#' print(result)
#' }
#'
#' # Three treatments: A and B with patient-level data, C aggregate only.
#' ipd <- lapply(c("A", "B"), function(trt) {
#'   set_ipd(data.frame(trt = trt, study = paste0("S", trt),
#'                      y = rep(c(0, 1, 1, 0, 1), 8),
#'                      x = sin(seq_len(40) + (trt == "B"))),
#'           "trt", "y", "x", study = "study")
#' })
#' agd <- set_agd(data.frame(trt = "C", study = "SC", n = 120, r = 50,
#'                           x_mean = 0.1, x_sd = 0.7),
#'                "trt", outcome_n = "n", outcome_r = "r",
#'                cov_means = "x_mean", cov_sds = "x_sd", study = "study")
#' dat3 <- combine_data(ipd, agd)
#' naive(dat3)
naive <- function(data, link = NULL, conf_level = 0.95,
                  pool = c("none", "treatment"), weights = NULL) {

  .refuse_paired_likelihoods(data, "naive")
  if (inherits(data, "mlumr_mi_data")) {
    return(.mi_benchmark(naive, match.call(), environment()))
  }
  .validate_mlumr_data_object(data)
  .require_classic_shape(data, "naive")
  .refuse_network_arguments(
    data, c("pool", "weights")[c(!missing(pool), !is.null(weights))]
  )
  if (.is_network_data(data)) {
    return(.naive_network(data, link, conf_level, pool, weights))
  }

  family <- data$family %||% "binomial"
  ipd <- data$ipd$data
  agd <- data$agd$data
  z <- .z_from_conf_level(conf_level)

  out <- switch(
    family,
    binomial = .naive_binomial(data, ipd, agd, link, conf_level, z),
    normal = .naive_normal(data, ipd, agd, conf_level, z),
    poisson = ,
    negbinomial = .naive_count(data, ipd, agd, conf_level, z, family),
    survival = .naive_survival(data, conf_level, z),
    stop("Unsupported outcome family.", call. = FALSE)
  )

  class(out) <- c("mlumr_naive", "list")
  out
}


#' Naive comparison for binomial outcomes
#' @noRd
.naive_binomial <- function(data, ipd, agd, link, conf_level, z) {
  link_info <- check_link("binomial", link)
  link_resolved <- link_info$link

  n_index <- nrow(ipd)
  n_comparator <- sum(agd[[".n"]])
  p_index <- mean(ipd[[".outcome"]])
  p_comparator <- sum(agd[[".r"]]) / n_comparator
  p_index_effect <- bound_probability(p_index, n_index)
  p_comparator_effect <- bound_probability(p_comparator, n_comparator)

  estimate <- link_fun(p_index_effect, link_resolved) -
    link_fun(p_comparator_effect, link_resolved)

  # Boundary-corrected, so an all-events or no-events arm keeps its variance.
  p_index_se <- sqrt(p_index_effect * (1 - p_index_effect) / n_index)
  # Several aggregate rows are strata: the variance of their size-weighted
  # proportion is sum(w_k^2 p_k (1 - p_k) / n_k).
  row_p <- agd[[".r"]] / agd[[".n"]]
  row_w <- .normalize_weights(agd[[".n"]])
  # The boundary correction uses the pooled n, so equivalent tabulations of
  # one arm agree; the row-level variance keeps heterogeneous strata apart.
  row_p_effect <- bound_probability(row_p, n_comparator)
  var_p_comparator_effect <- sum(
    row_w^2 * row_p_effect * (1 - row_p_effect) / agd[[".n"]]
  )
  var_link_index <- binomial_link_variance(
    p_index_effect, n_index, link_resolved
  )
  var_link_comparator <- link_derivative_response(
    p_comparator_effect, link_resolved
  )^2 * var_p_comparator_effect
  se <- sqrt(var_link_index + var_link_comparator)
  # Boundary-corrected on the absolute scale too.
  p_comparator_se <- sqrt(var_p_comparator_effect)
  # The arms are observed directly, so their intervals are exact.
  p_index_ci <- .clopper_pearson_interval(sum(ipd[[".outcome"]]), n_index,
                                          conf_level)
  p_comparator_ci <- .clopper_pearson_interval(sum(agd[[".r"]]), n_comparator,
                                               conf_level)
  rd <- p_index - p_comparator
  rd_se <- sqrt(p_index_se^2 + p_comparator_se^2)
  log_rr <- log(p_index_effect) - log(p_comparator_effect)
  log_rr_se <- sqrt(
    (1 - p_index_effect) / (n_index * p_index_effect) +
      var_p_comparator_effect / p_comparator_effect^2
  )

  list(
    estimate = estimate,
    link_effect = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "binomial",
    link = link_resolved,
    p_index = p_index,
    p_index_se = p_index_se,
    p_index_lower = p_index_ci$lower,
    p_index_upper = p_index_ci$upper,
    p_comparator = p_comparator,
    p_comparator_se = p_comparator_se,
    p_comparator_lower = p_comparator_ci$lower,
    p_comparator_upper = p_comparator_ci$upper,
    rd = rd,
    rd_se = rd_se,
    rd_lower = rd - z * rd_se,
    rd_upper = rd + z * rd_se,
    log_rr = log_rr,
    log_rr_se = log_rr_se,
    log_rr_lower = log_rr - z * log_rr_se,
    log_rr_upper = log_rr + z * log_rr_se,
    n_index = n_index,
    n_comparator = n_comparator,
    data = data
  )
}


#' Naive comparison for normal outcomes
#' @noRd
.naive_normal <- function(data, ipd, agd, conf_level, z) {
  mean_index <- mean(ipd[[".outcome"]])
  n_index <- nrow(ipd)
  if (n_index < 2L) {
    stop("The naive normal benchmark needs at least two IPD observations to ",
         "estimate the index-mean variance; ", n_index, " supplied.",
         call. = FALSE)
  }
  var_index <- var(ipd[[".outcome"]]) / n_index

  if (nrow(agd) > 1L && is.null(agd[[".n"]])) {
    stop("`outcome_n` is required for multiple normal AgD rows.", call. = FALSE)
  }
  agd_weights <- agd[[".n"]] %||% 1
  w_norm <- .normalize_weights(agd_weights)
  mean_comparator <- sum(w_norm * agd[[".y"]])
  var_comparator <- sum(w_norm^2 * agd[[".se"]]^2)

  estimate <- mean_index - mean_comparator
  se <- sqrt(var_index + var_comparator)
  mean_index_se <- sqrt(var_index)
  mean_comparator_se <- sqrt(var_comparator)

  list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "normal",
    mean_index = mean_index,
    mean_index_se = mean_index_se,
    mean_index_lower = mean_index - z * mean_index_se,
    mean_index_upper = mean_index + z * mean_index_se,
    mean_comparator = mean_comparator,
    mean_comparator_se = mean_comparator_se,
    mean_comparator_lower = mean_comparator - z * mean_comparator_se,
    mean_comparator_upper = mean_comparator + z * mean_comparator_se,
    n_index = n_index,
    data = data
  )
}


#' Naive comparison for count outcomes
#'
#' The crude rates and their contrasts are the same for both count families.
#' The negative binomial family adds, to the variance of each arm's log rate,
#' the variation of its patients beyond the Poisson: `sum(m^2) / phi` over
#' the patients' means `m`, which are proportional to their exposures when
#' the arm has one rate. `1 / phi` comes from the index patients and is zero
#' for the Poisson family.
#' @noRd
.naive_count <- function(data, ipd, agd, conf_level, z, family) {
  inv_phi <- 0
  if (family == "negbinomial") {
    count_fit <- .fit_count_glm(.outcome ~ 1 + offset(log(.exposure)), ipd,
                                family)
    inv_phi <- count_fit$inv_phi
    if (count_fit$dispersion == "not_estimated") {
      # Nothing to estimate it from: say so, and do not call it Poisson.
      inv_phi <- NA_real_
      warning("The dispersion of the negative binomial model could not be ",
              "estimated from the index IPD (",
              if (all(ipd[[".outcome"]] == 0)) {
                "it has no events"
              } else {
                count_fit$reason %||% "its intercept-only fit did not converge"
              },
              "), so the standard errors and intervals are the Poisson ",
              "ones, which are too narrow for overdispersed counts.",
              call. = FALSE)
    }
  }
  extra_index <- extra_comparator <- 0
  if (isTRUE(inv_phi > 0)) {
    # Shares of the exposure: its square need not be representable.
    share_index <- ipd[[".exposure"]] / sum(ipd[[".exposure"]])
    share_comparator <- agd[[".E"]] / sum(agd[[".E"]])
    extra_index <- inv_phi * sum(share_index^2)
    # A row's exposure divided equally among its patients.
    extra_comparator <- inv_phi * sum(share_comparator^2 / agd[[".n"]])
  }

  n_index <- nrow(ipd)
  events_index <- sum(ipd[[".outcome"]])
  exposure_index <- sum(ipd[[".exposure"]])
  rate_index <- events_index / exposure_index

  events_comparator <- sum(agd[[".r"]])
  exposure_comparator <- sum(agd[[".E"]])
  rate_comparator <- events_comparator / exposure_comparator

  events_index_adjusted <- max(events_index, 0.5)
  events_comparator_adjusted <- max(events_comparator, 0.5)
  log_rate_index <- log(events_index_adjusted / exposure_index)
  log_rate_comparator <- log(events_comparator_adjusted / exposure_comparator)

  estimate <- log_rate_index - log_rate_comparator
  var_log_index <- 1 / events_index_adjusted + extra_index
  var_log_comparator <- 1 / events_comparator_adjusted + extra_comparator
  se <- sqrt(var_log_index + var_log_comparator)
  # Continuity-corrected on the absolute scale too.
  rate_index_se <- sqrt(events_index_adjusted +
                          events_index_adjusted^2 * extra_index) /
    exposure_index
  rate_comparator_se <- sqrt(events_comparator_adjusted +
                               events_comparator_adjusted^2 *
                                 extra_comparator) / exposure_comparator
  # Rate difference per unit exposure; the arms are independent.
  rd <- rate_index - rate_comparator
  rd_se <- sqrt(rate_index_se^2 + rate_comparator_se^2)
  # The arms are observed directly, so their Poisson intervals are exact
  # (Garwood).
  rate_index_ci <- .garwood_interval(events_index, exposure_index, conf_level)
  rate_comparator_ci <- .garwood_interval(events_comparator,
                                          exposure_comparator, conf_level)
  if (isTRUE(inv_phi > 0)) {
    # The exact Poisson interval does not allow for the extra variation, and
    # extra variation does not narrow it: each limit is the wider of the two.
    rate_index_ci <- .widen_interval(rate_index_ci, .log_wald_rate_interval(
      events_index, events_index_adjusted, exposure_index, var_log_index, z
    ))
    rate_comparator_ci <- .widen_interval(
      rate_comparator_ci,
      .log_wald_rate_interval(events_comparator, events_comparator_adjusted,
                              exposure_comparator, var_log_comparator, z)
    )
  }

  out <- list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = family,
    rd = rd,
    rd_se = rd_se,
    rd_lower = rd - z * rd_se,
    rd_upper = rd + z * rd_se,
    rate_index = rate_index,
    rate_index_se = rate_index_se,
    rate_index_lower = rate_index_ci$lower,
    rate_index_upper = rate_index_ci$upper,
    rate_comparator = rate_comparator,
    rate_comparator_se = rate_comparator_se,
    rate_comparator_lower = rate_comparator_ci$lower,
    rate_comparator_upper = rate_comparator_ci$upper,
    n_index = n_index,
    events_index = events_index,
    exposure_index = exposure_index,
    events_comparator = events_comparator,
    exposure_comparator = exposure_comparator,
    data = data
  )
  if (family == "negbinomial") out$phi <- 1 / inv_phi
  out
}

#' The interval that covers two intervals for one quantity
#' @noRd
.widen_interval <- function(a, b) {
  list(lower = min(a$lower, b$lower), upper = max(a$upper, b$upper))
}

#' Wald interval for a rate on the log scale
#'
#' From the continuity-corrected count, with a lower limit of zero when no
#' event was seen.
#' @noRd
.log_wald_rate_interval <- function(events, events_adjusted, exposure,
                                    var_log, z) {
  half <- z * sqrt(var_log)
  rate <- events_adjusted / exposure
  list(lower = if (events > 0) rate * exp(-half) else 0,
       upper = rate * exp(half))
}


#' Naive comparison for survival outcomes
#'
#' Unadjusted Cox proportional-hazards log hazard ratio comparing the index IPD
#' against the reconstructed comparator pseudo-IPD, plus Kaplan-Meier median
#' survival per arm. The partial likelihood needs exact event times, so data
#' with left- or interval-censored records (internal status 2/3) go to
#' [.naive_survival_pexp()].
#' @noRd
.naive_survival <- function(data, conf_level, z) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd

  # The Cox partial likelihood needs exact event times.
  if (any(c(ipd[[".status"]], pseudo[[".status"]]) %in% c(2L, 3L))) {
    return(.naive_survival_pexp(data, conf_level, z))
  }

  pooled <- data.frame(
    time = c(ipd[[".time"]], pseudo[[".time"]]),
    entry = c(ipd[[".delay_time"]], pseudo[[".delay_time"]]),
    event = as.integer(c(ipd[[".status"]], pseudo[[".status"]]) == 1L),
    arm = factor(c(rep("index", nrow(ipd)), rep("comparator", nrow(pseudo))),
                 levels = c("comparator", "index")),
    stringsAsFactors = FALSE
  )
  has_delay <- any(pooled$entry > 0)
  surv_obj <- if (has_delay) {
    survival::Surv(pooled$entry, pooled$time, pooled$event)
  } else {
    survival::Surv(pooled$time, pooled$event)
  }

  # The partial likelihood needs events in both arms.
  events_by_arm <- tapply(pooled$event, pooled$arm, sum)
  events_by_arm[is.na(events_by_arm)] <- 0L
  if (sum(pooled$event) == 0L || any(events_by_arm == 0L)) {
    stop("The naive Cox comparison needs at least one event in each arm: ",
         sprintf("observed %d in the comparator arm and %d in the index arm. ",
                 as.integer(events_by_arm[["comparator"]]),
                 as.integer(events_by_arm[["index"]])),
         "With an event-free arm the treatment coefficient is not identified ",
         "by the partial likelihood.", call. = FALSE)
  }

  # Events in both arms is necessary and not sufficient: the partial
  # likelihood can be monotone in the coefficient, in which case coxph()
  # stops on its convergence criterion with finite numbers and a warning.
  # That warning is what is read; the arrangement of event times is not.
  cox_warnings <- character(0)
  cox <- withCallingHandlers(
    survival::coxph(surv_obj ~ arm, data = pooled),
    warning = function(w) {
      cox_warnings <<- c(cox_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  monotone <- grepl("may be infinite", cox_warnings, fixed = TRUE)
  # A fit that ran out of iterations is not an estimate either.
  unconverged <- !monotone &
    (grepl("did not converge", cox_warnings, fixed = TRUE) |
       grepl("Ran out of iterations", cox_warnings, fixed = TRUE))
  # Anything coxph() reported that is neither is still the caller's to see.
  for (w in cox_warnings[!monotone & !unconverged]) warning(w, call. = FALSE)

  estimate <- unname(stats::coef(cox)[1])
  se <- sqrt(diag(stats::vcov(cox))[1])
  if (any(monotone)) {
    stop("The naive Cox comparison has no interior maximum: the partial ",
         "likelihood is monotone in the treatment coefficient, which happens ",
         "when no risk set ever compares the two arms in both directions. ",
         "coxph() returned a coefficient of ", format(estimate, digits = 4),
         " with a standard error of ", format(se, digits = 4),
         ", which describe where the iteration stopped rather than the data. ",
         "Use mlumr(), whose prior makes the posterior proper.", call. = FALSE)
  }
  if (any(unconverged)) {
    stop("The naive Cox comparison did not converge: coxph() reported ",
         paste(sQuote(cox_warnings[unconverged]), collapse = "; "),
         ". Its coefficient of ", format(estimate, digits = 4),
         " with a standard error of ", format(se, digits = 4),
         " describes the state the iteration stopped in, not an estimate. ",
         "Use mlumr(), whose prior makes the posterior proper.", call. = FALSE)
  }
  if (!is.finite(estimate) || !is.finite(se) || se <= 0) {
    stop("The naive Cox comparison did not produce an estimable treatment ",
         "effect (coefficient ", format(estimate), ", standard error ",
         format(se), "). This usually means the arms are separated in time, ",
         "so the partial likelihood has no interior maximum.", call. = FALSE)
  }

  km <- survival::survfit(surv_obj ~ arm, data = pooled)
  km_tab <- summary(km)$table
  med <- if (is.matrix(km_tab)) km_tab[, "median"] else km_tab["median"]
  med_comparator <- unname(med[grep("comparator", names(med))][1])
  med_index <- unname(med[grep("index", names(med))][1])

  list(
    estimate = estimate,
    log_hr = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "survival",
    method = "cox",
    median_index = med_index,
    median_comparator = med_comparator,
    n_index = nrow(ipd),
    n_comparator = nrow(pseudo),
    events_index = sum(ipd[[".status"]] == 1L),
    events_comparator = sum(pseudo[[".status"]] == 1L),
    data = data
  )
}

#' Naive comparison for left- or interval-censored survival data
#'
#' The proportional-hazards model of the Cox comparison, the treatment its
#' only covariate, with a piecewise-constant baseline hazard so that its full
#' likelihood exists: [.surv_ml_fit()] maximizes it over events, right, left
#' and interval censoring, and delayed entry. On exact times it approaches
#' the Cox model as its knots multiply. The baseline is not smoothed: the
#' knots follow the events, so most pieces have events to estimate their
#' hazard. A piece can still have a hazard estimated as zero, and where events
#' are known only to visit intervals, the hazards of pieces between the same
#' two visits are not told apart. Neither moves the hazard ratio, the one
#' number the comparison reports, so neither is a reason to refuse it.
#' @param n_knots The most internal knots of the baseline, at quantiles of
#'   where the pooled events are.
#' @noRd
.naive_survival_pexp <- function(data, conf_level, z, n_knots = 7L) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  columns <- c(".time", ".start_time", ".delay_time", ".status")
  pooled <- rbind(ipd[, columns], pseudo[, columns])
  index <- rep(c(1, 0), c(nrow(ipd), nrow(pseudo)))

  # A left- or interval-censored time is an event known to an interval.
  events <- c(index = sum(ipd[[".status"]] >= 1L),
              comparator = sum(pseudo[[".status"]] >= 1L))
  if (any(events == 0L)) {
    stop("The naive comparison needs at least one event in each arm: ",
         sprintf("observed %d in the comparator arm and %d in the index arm. ",
                 events[["comparator"]], events[["index"]]),
         "With an event-free arm the treatment coefficient is not ",
         "identified.", call. = FALSE)
  }
  .surv_require_time_survived(list(index = ipd, comparator = pseudo))

  # Knots where the events are: an exact time, or the middle of the interval
  # a time is known to. With few exact times their quantiles alone would
  # leave most of the events in one piece. No more pieces than half the
  # events, so that a piece has events to estimate its hazard from.
  inside <- pooled[[".status"]] >= 2L
  from <- ifelse(pooled[[".status"]] == 3L, pooled[[".start_time"]],
                 pooled[[".delay_time"]])
  location <- ifelse(inside, (from + pooled[[".time"]]) / 2, pooled[[".time"]])
  has_event <- pooled[[".status"]] >= 1L
  knots <- .knots_from_times(
    pooled[[".time"]], location[has_event],
    min(n_knots, max(1L, sum(has_event) %/% 2L))
  )
  fit <- .surv_ml_fit(pooled, cbind(index = index),
                      .surv_model_spline(.build_mspline_basis(knots, 0L)))
  .validate_surv_ml_fit(fit, "pooled")
  estimate <- unname(fit$beta)
  last <- length(fit$par)
  # Only the hazard ratio is reported, so a baseline the censoring does not
  # identify in every direction is no reason to refuse it.
  se <- sqrt(.surv_ml_covariance(fit, "pooled", reported = last)[last, last])
  # The coefficient runs away, or its standard error does, where the data
  # do not compare the arms: separated in time, or every event known only
  # to have happened before one time.
  if (!is.finite(estimate) || !is.finite(se) || se <= 0 ||
        abs(estimate) > 20 || se > 10) {
    stop("The naive comparison did not produce an estimable treatment ",
         "effect (coefficient ", format(estimate), ", standard error ",
         format(se), "). This usually means the arms are separated in time, ",
         "or the censoring leaves the hazard ratio unidentified, so the ",
         "likelihood has no interior maximum.", call. = FALSE)
  }

  medians <- .turnbull_medians(pooled, index)
  list(
    estimate = estimate,
    log_hr = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "survival",
    method = "pexp",
    knots = knots[c("internal", "boundary")],
    median_index = medians$median[["index"]],
    median_comparator = medians$median[["comparator"]],
    # Where a median is a point of a Turnbull interval, that interval.
    median_interval = medians$interval,
    # FALSE where an arm has delayed entry, which the estimate does not take.
    median_estimated = c(
      index = !any(ipd[[".delay_time"]] > 0, na.rm = TRUE),
      comparator = !any(pseudo[[".delay_time"]] > 0, na.rm = TRUE)
    ),
    n_index = nrow(ipd),
    n_comparator = nrow(pseudo),
    events_index = events[["index"]],
    events_comparator = events[["comparator"]],
    data = data
  )
}

#' Median survival by arm for interval-censored times
#'
#' From the nonparametric maximum likelihood (Turnbull) estimate of each
#' arm's survival function. `NA` for an arm with delayed entry, which that
#' estimate does not take. The estimate places each probability mass
#' somewhere inside a Turnbull interval: where an interval opens, up to
#' where the next one closes, with no endpoint between them. [survival::survfit()] draws the
#' step at the interval's midpoint, so a median there is one point of an
#' interval any point of which the data allow as the median. That interval is returned
#' with the median, and `NA` limits where the median is not inside one.
#' @return A list of `median`, named by arm, and `interval`, a matrix with
#'   a row per arm and columns `lower` and `upper`.
#' @noRd
.turnbull_medians <- function(pooled, index) {
  one_arm <- function(arm) {
    none <- c(NA_real_, NA_real_, NA_real_)
    if (any(arm[[".delay_time"]] > 0, na.rm = TRUE)) return(none)
    lower <- ifelse(arm[[".status"]] == 2L, NA,
                    ifelse(arm[[".status"]] == 3L, arm[[".start_time"]],
                           arm[[".time"]]))
    upper <- ifelse(arm[[".status"]] == 0L, NA, arm[[".time"]])
    median <- tryCatch({
      fit <- survival::survfit(
        survival::Surv(lower, upper, type = "interval2") ~ 1
      )
      unname(summary(fit)$table["median"])
    }, error = function(e) NA_real_)
    if (is.na(median)) return(none)
    # Between two neighboring endpoints the estimate can place mass where an
    # interval (a, b] opens at the lower one and another closes at the
    # upper; an exact time is a point, which opens nothing.
    status <- arm[[".status"]]
    opens <- c(lower[status %in% c(0L, 3L)], if (any(status == 2L)) 0)
    closes <- upper[status %in% c(2L, 3L)]
    ends <- c(opens, closes, arm[[".time"]][status == 1L])
    below <- max(ends[ends < median], -Inf)
    above <- min(ends[ends > median], Inf)
    # Where the curve stays at one half survfit() averages two midpoints.
    if (median %in% ends || !below %in% opens || !above %in% closes ||
          !isTRUE(all.equal(median, (below + above) / 2))) {
      return(c(median, NA_real_, NA_real_))
    }
    c(median, below, above)
  }
  arms <- rbind(index = one_arm(pooled[index == 1, , drop = FALSE]),
                comparator = one_arm(pooled[index == 0, , drop = FALSE]))
  interval <- arms[, 2:3, drop = FALSE]
  colnames(interval) <- c("lower", "upper")
  list(median = arms[, 1L], interval = interval)
}
