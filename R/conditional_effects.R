#' Conditional treatment effects
#'
#' Compute conditional (individual-level) treatment effects at specific
#' covariate values from a fitted ML-UMR model. Unlike [marginal_effects()],
#' which averages over a population's covariate distribution, conditional
#' effects evaluate the treatment effect at a particular covariate profile.
#'
#' @param object An `mlumr_fit` object, or an `mlumr_mi_fit`, whose
#'   per-imputation draws are mixed (see [imputations()])
#' @param newdata Data frame of covariate values at which to compute effects.
#'   Each row defines one covariate profile. Column names must match the
#'   covariates used in fitting. If `NULL` (default), uses the covariate means
#'   from the IPD as a single reference profile; for a fit to data with more
#'   than two treatments or studies it is required.
#' @param effect Which effect measure. For binomial: `"all"`, `"link_effect"`,
#'   `"rd"`, or `"rr"`. For normal: `"all"` or `"md"`. For a count: `"all"`
#'   or `"rr"`. The legacy value `"lor"` is accepted as an alias for
#'   `"link_effect"` when the fitted link is logit. For an ordered fit:
#'   `"all"`, `"link_effect"`, `"rd"` and `"rr"` of the exceedance at each
#'   cut, or `"rd_category"`; `"lor"` as for the binomial. The link effect
#'   is one value per contrast and profile, `eta_A(x) - eta_B(x)`, when the
#'   treatments share their cut points and the intercepts are fixed or drawn
#'   (every `study_effect` but `"mean"`), since it is then the same at every
#'   cut; otherwise it is given at each cut, `g(Q_A(k)) - g(Q_B(k))` at the
#'   profile, which with a cut point set per treatment includes the
#'   difference of the two sets' cut points.
#'
#'   For **survival**, `exp(eta_index - eta_comparator)` is a conditional
#'   hazard ratio (`"hr"`, proportional-hazards distributions) or time ratio
#'   (`"tr"`, accelerated failure time distributions) only when the two
#'   studies share a baseline shape (`aux_by = "none"`, or any exponential
#'   fit). The two are different measures: `"tr"` on a proportional-hazards
#'   fit and `"hr"` on an AFT fit are errors, whose message gives the
#'   conversion where one exists (`TR = HR^(-1/shape)` for a Weibull, applied
#'   draw by draw; `TR = 1/HR` for an exponential). Under the default
#'   study-specific shapes an explicit `"hr"` or `"tr"` is an error, since
#'   the baseline ratio does not cancel; `"all"` returns the contrast under
#'   the label `"EXP_ETA_CONTRAST"` with a warning. The RMST effects from
#'   [marginal_effects()] are the recommended alternative, and
#'   `predict(type = "loghr")` gives the population-standardized curve.
#' @param summary Return summary statistics (`TRUE`) or full posterior draws
#'   (`FALSE`)
#' @param probs Quantiles for summary (default `c(0.025, 0.5, 0.975)`)
#' @param ... Not used: an argument it would take is an error. The arguments
#'   after it are matched by their full names only.
#' @param pool,weights For a fit to data with more than two treatments or
#'   studies: `pool = "none"` (default) gives one contrast per pair of arms,
#'   `pool = "treatment"` pools the arms of each treatment with `weights`,
#'   with the meaning, checks and normalization of [marginal_effects()]. See
#'   Details.
#' @param study_effect For a fit with `intercepts = "hierarchical"` only:
#'   `"typical"` (default), `"mean"` or `"observed"`, as in
#'   [predict.mlumr_fit()], evaluated at each profile. A new study is a
#'   prediction, so it is offered by [conditional_predict()] only.
#'   For a survival fit whose studies of a treatment have baseline shapes
#'   of their own, `"observed"` is used when `study_effect` is not given,
#'   with a message, as in [predict.mlumr_fit()].
#'
#' @details
#' For SPFA models, the conditional link-scale treatment effect is constant
#' across all covariate values because the shared beta cancels in the treatment
#' contrast on the fitted link scale (the intercepts of two-treatment data
#' are fixed, not averaged over studies). However, risk difference (RD) and risk
#' ratio (RR) still vary with covariates because they depend on absolute
#' probability levels. For relaxed models, all conditional effects vary with
#' covariate values because the index and comparator treatments have different
#' regression coefficients, for every covariate whose slopes differ.
#'
#' For binomial, normal and count fits the conditional link-scale effect is
#' `eta_index - eta_comparator`; for survival the contrast is exponentiated
#' (null 1) and labeled `"EXP_ETA_CONTRAST"` when the baseline shapes
#' differ. A conditional effect is evaluated at one profile, so unlike
#' [marginal_effects()] and [predict.mlumr_fit()] there is no averaging over
#' a population and no gap between `E[g^{-1}(eta)]` and `g^{-1}(E[eta])`.
#'
#' **Several treatments or studies.** For a fit to data with more than two
#' treatments or studies (see [mlumr()]) the linear predictor of an
#' intercept `a` at a profile `x` is `eta(x) = a + (x - c)' beta_g`, with `c`
#' the covariate center of the fit and `beta_g` the slopes of the
#' intercept's slope group: one group under `model = "spfa"`; under
#' `model = "relaxed"` one per treatment, or per class of `slope_class`, for
#' the covariates in `relax`. The conditional mean is `m(x) =
#' g^{-1}(eta(x))`, and the units compared are those of
#' [predict.mlumr_fit()]: each study arm under `intercepts = "study"`, each
#' treatment under `"treatment"`, and under `"hierarchical"` each treatment
#' as `study_effect` says. `"typical"`: the typical study, `a = mu_0 + d_k`
#' with the residual study effect at zero. `"mean"`: the mean over the
#' between-study distribution at the profile, `E_U[g^{-1}(mu_0 + d_k +
#' tau U + (x - c)' beta_g)]` with `U ~ N(0, 1)`, an integral over `U`
#' within each draw (in closed form under the identity, log and probit links,
#' otherwise by quadrature to a relative `1e-9` of the smaller of the event
#' and nonevent probabilities, for the linear predictors and `tau` given in
#' [predict.mlumr_fit()]);
#' it equals the typical study only under the identity link. `"observed"`: each observed
#' arm with its fitted (shrunken) intercept.
#'
#' For each pair of treatments, the earlier in the data (A) against the
#' later (B), the effect is `h(m_A(x)) - h(m_B(x))` on the effect's scale
#' `h`: the fitted link for `"link_effect"`, the probability for `"rd"`, the
#' log probability or log rate for `"rr"` (reported as the ratio), the mean
#' for `"md"`. On the link scale `eta_A(x) - eta_B(x) = (a_A - a_B) +
#' (x - c)' (beta_g(A) - beta_g(B))`: with fixed intercepts (every
#' `study_effect` but `"mean"`), under SPFA and between treatments of one
#' slope group, the slopes cancel and the link effect does not depend on
#' `x`, while the RD, the RR of a binary outcome and the MD under a log link
#' still do. At one profile the link effect of fixed intercepts is the
#' difference of the linear predictors themselves, not read back from the
#' means. Under `study_effect = "mean"` the link effect is not the effect in
#' any one study: it is a contrast of the study-averaged responses at the
#' profile, `g(M_A(x)) - g(M_B(x))`, each mean taken over the between-study
#' distribution and then to the link scale. With shared slopes it stays
#' constant in `x` under the identity and log links, and under the probit
#' link (where it is `(a_A - a_B) / sqrt(1 + tau^2)`), but not under the
#' logit or complementary log-log link.
#'
#' With `intercepts = "study"` and `pool = "none"` there is one contrast per
#' pair of an A arm and a B arm, both study labels kept (`study_a`,
#' `study_b`). With `pool = "treatment"` the arms of each treatment are
#' pooled with one weight vector per treatment, as in [marginal_effects()]:
#' per draw `sum_j a_j h(m_j(x)) - sum_l b_l h(m_l(x))`, so a pooled ratio
#' is a weighted geometric mean of the pairwise ratios, the `averaged_on`
#' column says which scale was averaged, and the normalized weights are
#' returned in the `weights` attribute. With `intercepts = "treatment"`, and
#' under the typical study and the mean over studies, there is one contrast
#' per pair of treatments. A covariate profile is not a population, so
#' `newdata` is required: these fits have several study populations and
#' none is the default. At one profile the result equals that of
#' [marginal_effects()] with the profile as a one-row `newdata` (whose
#' `"lor"` is `"link_effect"` under the logit link). The SMD, whose pooled
#' divisor is an outcome SD over a population, is not offered here.
#'
#' @param at_time For a survival fit to data with more than two treatments or
#'   studies under proportional hazards: the times at which the hazard ratio
#'   is read, as in [marginal_effects()]. Between arms of different baseline
#'   shapes the hazard ratio has no default time: with `at_time = NULL` it
#'   is left out of `effect = "all"`, with one message, and `effect = "hr"`
#'   is refused.
#'
#' @return A data frame. If `summary = TRUE`, contains columns `profile`,
#'   `effect`, `mean`, `sd` and quantile columns. If `summary = FALSE`,
#'   returns a single combined data frame of full posterior draws with a
#'   `profile` column indicating which covariate profile each draw belongs
#'   to. For a fit to data with more than two treatments or studies the
#'   summary has one row per effect, contrast and profile, with `variable`
#'   (`effect[contrast, profile]`), `effect`, `treatment_a`, `study_a`,
#'   `treatment_b`, `study_b`, `contrast` and `profile`, plus `averaged_on`
#'   when pooled and `study_effect` under hierarchical intercepts; with
#'   `summary = FALSE` the draws have one column per such row, named as its
#'   `variable`, as [marginal_effects()] returns them. The layout of the draws
#'   thus differs by shape: stacked by profile for two treatments, one column
#'   per contrast and profile for more.
#' @seealso [marginal_effects()] for population-averaged treatment effects;
#'   [conditional_predict()] for absolute predictions at specific profiles;
#'   [predict.mlumr_fit()] for population-level predictions.
#' @export
#'
#' @examples
#' \dontrun{
#' # Conditional effects at IPD covariate means (default)
#' conditional_effects(fit)
#'
#' # At specific covariate values
#' conditional_effects(fit, newdata = data.frame(age = 60, sex = 1))
#'
#' # Multiple profiles
#' profiles <- data.frame(age = c(50, 60, 70), sex = c(0, 0, 1))
#' conditional_effects(fit, newdata = profiles)
#' }
conditional_effects <- function(object,
                                newdata = NULL,
                                effect = "all",
                                summary = TRUE,
                                probs = c(0.025, 0.5, 0.975),
                                ...,
                                pool = c("none", "treatment"),
                                weights = NULL,
                                study_effect = c("typical", "mean",
                                                 "observed"),
                                at_time = NULL) {
  .refuse_dots("conditional_effects", ...)
  if (inherits(object, "mlumr_mi_fit")) {
    return(.mi_estimand(conditional_effects, match.call(), environment()))
  }
  .validate_mlumr_fit_object(object)
  .require_covariates(object$data, "conditional_effects",
                      "reads the model at values of the covariates")
  effect <- .validate_effect_choice(effect)
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)

  family <- object$family %||% "binomial"
  cfg_family <- get_family_config(family)
  lnk <- object$link %||% cfg_family$link_default
  if (identical(family, "ordered")) {
    if (!is.null(at_time)) {
      stop("`at_time` applies to the hazard ratio of a survival fit; an ",
           "ordered fit has no time axis.", call. = FALSE)
    }
    return(.conditional_effects_ordered(
      object, newdata, effect, summary, probs, pool, weights,
      if (!missing(study_effect)) study_effect
    ))
  }
  # The effects of marginal_effects() at each profile.
  if (.is_network_data(object$data) && identical(family, "survival")) {
    return(.conditional_network_survival(
      object, newdata, summary, .marginal_effects_network_survival,
      population = NULL, chosen = FALSE, effect = effect, probs = probs,
      pool = pool, weights = weights,
      study_effect = if (!missing(study_effect)) study_effect,
      at_time = at_time
    ))
  }
  if (!is.null(at_time)) {
    stop("`at_time` applies to the marginal hazard ratio of a survival fit ",
         "of data with more than two treatments or studies; a conditional ",
         "effect of two treatments has no evaluation time.", call. = FALSE)
  }

  if (effect == "lor") {
    if (family == "binomial" && lnk == "logit") {
      effect <- "link_effect"
    } else if (family == "binomial") {
      stop(sprintf(
        "'lor' is only valid when link is 'logit'. For link '%s', use 'link_effect' instead.",
        lnk
      ), call. = FALSE)
    }
  }

  valid_effects <- .conditional_effect_choices(family)
  if (!effect %in% valid_effects) {
    stop(sprintf("For %s family, `effect` must be one of: %s",
                 family, paste(valid_effects, collapse = ", ")), call. = FALSE)
  }
  # Each profile is a target of one row, so the contrasts are those of
  # marginal_effects() at that row.
  if (.is_network_data(object$data)) {
    opts <- .contrast_options(object, if (!missing(study_effect)) study_effect,
                              pool, weights, "conditional_predict")
    targets <- .profile_targets(object, newdata)
    set <- .contrast_units(object, opts$study_effect, opts$pooled, weights)
    means <- lapply(
      .network_means(object, set$units, targets, newdata, opts$study_effect,
                     eta = TRUE),
      lapply, function(m) c(m, list(link = .link_scale(object, m)))
    )
    effects <- if (effect == "all") setdiff(valid_effects, "all") else effect
    out <- .contrast_draws(object, set$units, targets, means, effects, set$w,
                           opts$study_effect, c(profile = "row"),
                           function(eff, t, ia, ib, diff) {
                             if (eff == "rr") exp(diff) else diff
                           })
    attr(out$draws, "weights") <- set$table
    if (!summary) return(out$draws)
    return(.mlumr_result(cbind(out$labels,
                               .summarize_draw_matrix(out$draws, probs),
                               row.names = NULL),
                         "mlumr_conditional_effects", family = family,
                         weights = set$table))
  }
  if (!missing(pool) || !missing(weights) || !missing(study_effect)) {
    stop("`pool`, `weights` and `study_effect` apply to fits of data with ",
         "more than two treatments or studies.", call. = FALSE)
  }
  # Only one of `hr` and `tr` exists as a scalar for a given fit.
  if (identical(family, "survival") && effect %in% c("hr", "tr")) {
    is_ph <- isTRUE(object$surv_info$is_ph)
    dist <- object$distribution %||% "survival"
    # The stratified case answers first: its refusal does not presume one shape.
    if (.aux_shapes_differ(object)) {
      stop("`effect = \"", effect, "\"` is not available: each study has its own ",
           "baseline ", if (is_ph) "hazard" else "shape",
           " (`aux_by = \".study\"`), so exp(eta_index - eta_comparator) is not ",
           "a conditional ", if (is_ph) "hazard ratio" else "time ratio",
           ". Use `effect = \"all\"` for the contrast under its own name, ",
           "predict(type = \"loghr\") for the time-varying hazard ratio, or ",
           "refit with `aux_by = \"none\"`.",
           call. = FALSE)
    }
    if (is_ph && identical(effect, "tr")) {
      stop("`effect = \"tr\"` is not what this fit parameterizes. This is a ",
           "proportional-hazards '", dist,
           "' fit, so the coefficient it estimates is a log hazard ratio and ",
           "`effect = \"hr\"` is what returns it. ",
           .dual_family_note(dist, "tr"),
           call. = FALSE)
    }
    if (!is_ph && identical(effect, "hr")) {
      stop("`effect = \"hr\"` is not what this fit parameterizes. This is an ",
           "accelerated failure time '", dist,
           "' fit, so the coefficient it estimates is a log time ratio and ",
           "`effect = \"tr\"` is what returns it. ",
           .dual_family_note(dist, "hr"),
           call. = FALSE)
    }
  }

  profiles <- .conditional_profiles(object, newdata)
  X <- profiles$X
  n_profiles <- nrow(X)
  params <- .conditional_parameters(object, profiles$covariates)
  results <- vector("list", n_profiles)

  # Resolved once: the contrast type does not depend on the profile.
  if (.aux_shapes_differ(object)) {
    why <- if (isTRUE(object$surv_info$is_ph)) {
      paste0("the conditional hazard ratio varies with time and the ",
             "reported exp(eta_index - eta_comparator) is not it: the ",
             "baseline ratio h0_index(t) / h0_comparator(t) does not cancel")
    } else {
      paste0("the conditional time ratio depends on the survival quantile ",
             "and the reported exp(eta_index - eta_comparator) is not it: ",
             "differing shapes add quantile-dependent factors (the Weibull ",
             "[-log S]^(1/a_i - 1/a_c), the log-normal ",
             "exp(z_p (sigma_i - sigma_c)), and so on) that do not cancel")
    }
    warning("Each study has its own baseline ",
            if (isTRUE(object$surv_info$is_ph)) "hazard" else "shape",
            " (`aux_by = \".study\"`, the default), so ", why,
            ". RMST effects from marginal_effects() remain available, and ",
            "`aux_by = \"none\"` makes this contrast exact. predict(type = ",
            "\"loghr\") is a population-standardized MARGINAL curve, not the ",
            "conditional effect at this profile.",
            call. = FALSE)
  }

  for (i in seq_len(n_profiles)) {
    eta <- .conditional_eta(params, X[i, , drop = FALSE])
    eta_idx <- eta$index
    eta_cmp <- eta$comparator

    if (family == "binomial") {
      logp_idx <- .binary_log_probs(eta_idx, lnk)$event
      logp_cmp <- .binary_log_probs(eta_cmp, lnk)$event
      profile_draws <- data.frame(
        link_effect = eta_idx - eta_cmp,
        rd = .exp_difference_logs(logp_idx, logp_cmp),
        rr = exp(logp_idx - logp_cmp)
      )
    } else if (family == "normal") {
      if (lnk == "identity") {
        profile_draws <- data.frame(
          md = eta_idx - eta_cmp
        )
      } else {
        profile_draws <- data.frame(
          md = .exp_difference_logs(eta_idx, eta_cmp)
        )
      }
    } else if (.is_count_family(family)) {
      profile_draws <- data.frame(
        rr = exp(eta_idx - eta_cmp)
      )
    } else {
      # Survival: natural scale, null 1, named hr or tr only when the shapes
      # are shared and exp_eta_contrast otherwise.
      profile_draws <- data.frame(value = exp(eta_idx - eta_cmp))
      names(profile_draws) <- .surv_contrast_name(object)
    }

    results[[i]] <- profile_draws
  }

  # Filter to requested effects
  if (family == "binomial") {
    keep_cols <- if (effect == "all") c("link_effect", "rd", "rr") else effect
  } else if (family == "normal") {
    keep_cols <- "md"
  } else if (.is_count_family(family)) {
    keep_cols <- "rr"
  } else {
    keep_cols <- .surv_contrast_name(object)
  }

  if (!summary) {
    out <- lapply(seq_along(results), function(i) {
      d <- results[[i]][, keep_cols, drop = FALSE]
      d$profile <- i
      d
    })
    return(do.call(rbind, out))
  }

  kept <- lapply(results, function(r) r[, keep_cols, drop = FALSE])
  .warn_dropped_draws(do.call(cbind, kept))
  summary_list <- lapply(seq_along(kept), function(i) {
    summary_df <- .summarize_draw_matrix(kept[[i]], probs, warn = FALSE)
    summary_df$profile <- i
    summary_df$effect <- toupper(rownames(summary_df))
    summary_df
  })

  out <- do.call(rbind, summary_list)
  out <- out[, c("profile", "effect", "mean", "sd", .quantile_names(probs)),
             drop = FALSE]
  rownames(out) <- NULL
  .mlumr_result(out, "mlumr_conditional_effects", family = family)
}

#' Say whether the unrequested measure exists as a scalar for this family
#'
#' The exponential and the Weibull are both proportional hazards and AFT, so
#' with a shared shape the other measure is a deterministic transform; the
#' log-normal, log-logistic, gamma and generalized gamma have a time-varying
#' hazard ratio, where no scalar exists.
#'
#' @param dist The fitted distribution.
#' @param asked The measure the caller asked for, `"hr"` or `"tr"`.
#' @return A single string to append to the error message.
#' @noRd
.dual_family_note <- function(dist, asked) {
  dual <- c("exponential", "weibull", "exponential-aft", "weibull-aft")
  if (dist %in% dual) {
    common <- paste0(
      "This distribution is both proportional-hazards and accelerated ",
      "failure time, so with a baseline shape shared across arms the other ",
      "measure is a deterministic transform of this one: "
    )
    # The exponential has NO shape parameter, so the paired-draw and
    # transformed-prior advice below does not apply to it: its conversion is a
    # reciprocal, and applying it to each draw is all there is to do.
    if (grepl("^exponential", dist)) {
      return(paste0(
        common, "TR = 1/HR for an exponential. ",
        "The exponential carries no shape parameter, so apply that to each ",
        "draw; there is nothing further to pair it with, and a normal prior ",
        "on log(HR) is the same normal prior on log(TR) with its sign ",
        "reversed."
      ))
    }
    return(paste0(
      common, "TR = HR^(-1/shape) for a Weibull. ",
      "Convert DRAW BY DRAW, pairing each effect draw with the shape draw it ",
      "was sampled with: the shape is uncertain, and transforming a posterior ",
      "mean or the endpoints of a reported interval with a single shape ",
      "estimate does not reproduce the posterior of the other measure. ",
      "Refitting in the other parameterization is an equivalent analysis only ",
      "if the priors are transformed to match, since a normal prior on ",
      "log(HR) induces one on log(TR) whose scale depends on the shape."
    ))
  }
  if (identical(asked, "hr")) {
    return(paste0(
      "For this distribution the conditional hazard ratio generally varies ",
      "with time, so there is no scalar to convert to. Use ",
      "predict(type = \"loghr\") for the population-standardized ",
      "time-varying hazard ratio."
    ))
  }
  "For this distribution there is no constant time ratio to convert to."
}

#' Build covariate profiles for conditional summaries
#' @noRd
.conditional_profiles <- function(object, newdata = NULL) {
  .check_newdata_categorical(object, newdata)
  covariates <- object$data$covariates

  if (is.null(newdata)) {
    X_ipd <- as.matrix(object$data$ipd$data[, covariates, drop = FALSE])
    col_means <- colMeans(X_ipd)
    newdata <- as.data.frame(
      matrix(col_means, nrow = 1, dimnames = list(NULL, covariates))
    )
  }

  if (!is.data.frame(newdata)) {
    stop("`newdata` must be a data frame.", call. = FALSE)
  }
  if (nrow(newdata) == 0L) {
    stop("`newdata` must contain at least one row.", call. = FALSE)
  }
  if (!all(covariates %in% names(newdata))) {
    missing <- setdiff(covariates, names(newdata))
    stop(sprintf("Missing covariates in `newdata`: %s",
                 paste(missing, collapse = ", ")), call. = FALSE)
  }
  .refuse_repeated_columns(newdata, covariates, "newdata")

  profile_data <- .as_double_columns(newdata[, covariates, drop = FALSE],
                                     covariates)
  non_numeric <- covariates[
    !vapply(profile_data, is.numeric, logical(1))
  ]
  if (length(non_numeric) > 0L) {
    stop(sprintf("Covariates in `newdata` must be numeric: %s",
                 paste(non_numeric, collapse = ", ")), call. = FALSE)
  }

  X <- as.matrix(profile_data)
  storage.mode(X) <- "double"
  if (any(!is.finite(X))) {
    stop("`newdata` covariates must be finite.", call. = FALSE)
  }

  # Onto the centered scale used at fit time (zeros when center = FALSE).
  cov_center <- object$stan_data$cov_center %||% rep(0, length(covariates))
  X <- sweep(X, 2, cov_center)

  list(
    X = X,
    covariates = covariates
  )
}

#' Covariate profiles of a fit of the second shape, as targets of one row
#'
#' Such a fit has several study populations and no default profile, so
#' `newdata` is required.
#' @return A data frame in the form of `.network_targets()`, one row per
#'   profile, with `row`, the row of `newdata` that is the target.
#' @noRd
.profile_targets <- function(object, newdata) {
  if (is.null(newdata)) {
    stop("A fit to data with more than two treatments or studies has ",
         "several study populations and no default covariate profile. Give ",
         "the profiles in `newdata`.", call. = FALSE)
  }
  n <- nrow(.conditional_profiles(object, newdata)$X)
  data.frame(label = as.character(seq_len(n)), pop = NA_integer_,
             row = seq_len(n), stringsAsFactors = FALSE)
}

#' Extract posterior parameter draws for conditional summaries
#' @noRd
.conditional_parameters <- function(object, covariates) {
  draws <- object$draws
  n_cov <- length(covariates)
  is_relaxed <- object$model == "relaxed"

  .require_draw_columns(draws, c("mu_index", "mu_comparator"),
                        "conditional parameter")
  out <- list(
    mu_index = draws$mu_index,
    mu_comparator = draws$mu_comparator,
    is_relaxed = is_relaxed
  )

  if (is_relaxed) {
    beta_index_cols <- paste0("beta_index[", seq_len(n_cov), "]")
    beta_comparator_cols <- paste0("beta_comparator[", seq_len(n_cov), "]")
    .require_draw_columns(draws, c(beta_index_cols, beta_comparator_cols),
                          "conditional parameter")
    out$beta_index <- as.matrix(
      draws[, beta_index_cols, drop = FALSE]
    )
    out$beta_comparator <- as.matrix(
      draws[, beta_comparator_cols, drop = FALSE]
    )
  } else {
    beta_cols <- sprintf("beta[%d]", seq_len(n_cov))
    .require_draw_columns(draws, beta_cols, "conditional parameter")
    out$beta <- as.matrix(
      draws[, beta_cols, drop = FALSE]
    )
  }

  out
}

#' Compute conditional linear predictors for one profile
#' @noRd
.conditional_eta <- function(params, x) {
  if (params$is_relaxed) {
    eta_idx <- params$mu_index + as.vector(params$beta_index %*% t(x))
    eta_cmp <- params$mu_comparator +
      as.vector(params$beta_comparator %*% t(x))
  } else {
    eta_idx <- params$mu_index + as.vector(params$beta %*% t(x))
    eta_cmp <- params$mu_comparator + as.vector(params$beta %*% t(x))
  }

  list(index = eta_idx, comparator = eta_cmp)
}

#' Conditional effect choices by family
#' @noRd
.conditional_effect_choices <- function(family) {
  if (family == "binomial") {
    c("all", "link_effect", "rd", "rr")
  } else if (family == "normal") {
    c("all", "md")
  } else if (.is_count_family(family)) {
    c("all", "rr")
  } else {
    c("all", "hr", "tr")
  }
}

#' Conditional predictions
#'
#' Generate absolute predictions at specific covariate values for both
#' treatments.
#'
#' @param object An `mlumr_fit` object, or an `mlumr_mi_fit`, whose
#'   per-imputation draws are mixed (see [imputations()])
#' @param newdata Data frame of covariate values. If `NULL`, uses IPD covariate
#'   means; for a fit to data with more than two treatments or studies it is
#'   required.
#' @param type `"response"` for probabilities, means, or rates; `"link"` for
#'   the fitted linear-predictor scale. `NULL`, the default, resolves to
#'   `"response"` for binomial, normal and count fits. For an ordered fit:
#'   `"response"` (each category's probability at the profile),
#'   `"cumulative"` (the probability of at least each category above the
#'   first) or `"link"` (exactly `eta(x) - c_k` at each cut for a fixed or
#'   drawn intercept). For survival fits,
#'   `"survival"` (the default) for the conditional survival probability
#'   S(t | x), `"hazard"` for the hazard h(t | x) or `"cumhaz"` for the
#'   cumulative hazard H(t | x), at each fitted prediction time; other types
#'   are refused. For RMST, the median or the log hazard ratio at one profile,
#'   use [predict.mlumr_fit()] with the profile as a one-row `newdata`.
#' @param summary Return summary (`TRUE`) or full draws (`FALSE`)
#' @param probs Quantiles for summary
#' @param ... Not used: an argument it would take is an error. The arguments
#'   after it are matched by their full names only.
#' @param study_effect For a fit with `intercepts = "hierarchical"` only:
#'   `"typical"` (default), `"mean"`, `"new"`, `"new_shared"` or
#'   `"observed"`, as in [predict.mlumr_fit()], evaluated at each profile.
#'   The residual of a new study is drawn once per draw (and per treatment
#'   under `"new"`) and is the same at every profile: the profiles are
#'   patients of one new study. `"new_shared"` assumes one residual for every
#'   treatment of the new study, which the fitted model, with independent
#'   residuals for the arms of a study, does not. For a survival fit whose
#'   studies of a treatment have baseline shapes of their own, `"observed"` is
#'   used when `study_effect` is not given, with a message, as in
#'   [predict.mlumr_fit()].
#' @param seed For `study_effect = "new"` or `"new_shared"`: the seed of the
#'   residuals of the new study. The session's random number stream is left
#'   as it was.
#'
#' @details
#' For a fit to data with more than two treatments or studies (see
#' [mlumr()]) the prediction at a profile `x` is, for each unit of
#' [predict.mlumr_fit()] (each study arm under `intercepts = "study"`, each
#' treatment under `"treatment"`, each treatment or observed arm under
#' `"hierarchical"` as `study_effect` says), the conditional mean
#' `g^{-1}(a + (x - c)' beta_g)`, with `a` the unit's intercept, `c` the
#' covariate center of the fit and `beta_g` the slopes of its slope group;
#' under `study_effect = "mean"` its average over the between-study
#' distribution; under `"new"` and `"new_shared"` its value at `mu_0 + d_k +
#' tau u` with `u` drawn. `type = "link"` gives the link of that mean, which
#' is the linear predictor except under `"mean"`, and is then reported as the
#' linear predictor itself, not read back from the mean. A covariate profile is not
#' a population, so `newdata` is required: these fits have several study
#' populations and none is the default. The summary has one row per unit and
#' profile, with `variable`, `study`, `treatment` and `profile`, and
#' `study_effect` under hierarchical intercepts; with `summary = FALSE` the
#' draws have one column per such row, named as its `variable`. At one
#' profile the result equals that of [predict.mlumr_fit()] with the profile
#' as a one-row `newdata`, except that with `type = "link"` this function
#' reports the linear predictor itself where predict() reads the link back
#' from the mean, so the two can differ by rounding.
#'
#' @return A data frame with predictions for each treatment at each profile.
#'   For survival fits the summary has one row per profile, treatment, and
#'   time; with `summary = FALSE` the draws are rows and the prediction times
#'   are `t_*` columns. Otherwise, with `summary = FALSE`, a fit of two
#'   treatments gives the draws stacked by profile, with `profile`, `index`
#'   and `comparator` columns, and a fit to data with more than two
#'   treatments or studies one column per unit and profile, as
#'   [predict.mlumr_fit()] returns them.
#' @seealso [conditional_effects()] for covariate-conditional treatment
#'   *effects*; [predict.mlumr_fit()] for population-level predictions.
#' @export
#'
#' @examples
#' \dontrun{
#' conditional_predict(fit)
#' conditional_predict(fit, newdata = data.frame(age = 60, sex = 1))
#' }
conditional_predict <- function(object,
                                newdata = NULL,
                                type = NULL,
                                summary = TRUE,
                                probs = c(0.025, 0.5, 0.975),
                                ...,
                                study_effect = c("typical", "mean", "new",
                                                 "new_shared", "observed"),
                                seed = 2026) {
  .refuse_dots("conditional_predict", ...)
  if (inherits(object, "mlumr_mi_fit")) {
    return(.mi_estimand(conditional_predict, match.call(), environment()))
  }
  .validate_mlumr_fit_object(object)
  .require_covariates(object$data, "conditional_predict",
                      "reads the model at values of the covariates")
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)

  # Each profile is a target of one row, so the predictions are those of
  # predict() at that row.
  if (.is_network_data(object$data) &&
        identical(object$family, "survival")) {
    type <- type %||% "survival"
    if (!(is.character(type) && length(type) == 1L &&
            type %in% c("survival", "hazard", "cumhaz"))) {
      stop("For survival fits, `type` must be \"survival\", \"hazard\" or ",
           "\"cumhaz\", not ", deparse1(type), ". For RMST or the median at ",
           "a profile, use `predict()` with the profile as a one-row ",
           "`newdata`.", call. = FALSE)
    }
    return(.conditional_network_survival(
      object, newdata, summary, .predict_network_survival,
      population = NULL, chosen = FALSE, type = type, probs = probs,
      times = NULL, study_effect = if (!missing(study_effect)) study_effect,
      seed = if (!missing(seed)) seed
    ))
  }
  if (identical(object$family, "ordered")) {
    return(.conditional_predict_ordered(
      object, newdata, type, summary, probs,
      if (!missing(study_effect)) study_effect, if (!missing(seed)) seed
    ))
  }
  if (.is_network_data(object$data)) {
    seed <- if (!missing(seed)) seed
    opts <- .prediction_options(object, type,
                                if (!missing(study_effect)) study_effect, seed)
    out <- .prediction_draws(object, .profile_targets(object, newdata),
                             newdata, opts$type, opts$study_effect, seed,
                             c(profile = "row"), eta = TRUE)
    if (!summary) return(out$draws)
    return(cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
                 row.names = NULL))
  }
  if (!missing(study_effect) || !missing(seed)) {
    stop("`study_effect` and `seed` apply to fits with hierarchical ",
         "intercepts, of data with more than two treatments or studies.",
         call. = FALSE)
  }

  family <- object$family %||% "binomial"
  if (family == "survival") {
    type <- type %||% "survival"
    if (!(is.character(type) && length(type) == 1L &&
            type %in% c("survival", "hazard", "cumhaz"))) {
      stop("For survival fits, `type` must be \"survival\", \"hazard\" or ",
           "\"cumhaz\", not ", deparse1(type), ". For RMST, the median or ",
           "the log hazard ratio at a profile, use `predict()` with the ",
           "profile as a one-row `newdata`.", call. = FALSE)
    }
    return(.conditional_predict_survival(object, newdata, type, summary,
                                         probs))
  }

  type <- .validate_choice(type %||% "response", c("response", "link"),
                           "type")
  profiles <- .conditional_profiles(object, newdata)
  X <- profiles$X
  n_profiles <- nrow(X)
  params <- .conditional_parameters(object, profiles$covariates)
  lnk <- object$link %||% get_family_config(family)$link_default

  # Dropped draws are reported once for the whole set, after the loop.
  drawn <- list()
  results <- vector("list", n_profiles)

  for (i in seq_len(n_profiles)) {
    eta <- .conditional_eta(params, X[i, , drop = FALSE])
    eta_idx <- eta$index
    eta_cmp <- eta$comparator

    if (type == "response" && lnk != "identity") {
      val_idx <- inverse_link(eta_idx, lnk)
      val_cmp <- inverse_link(eta_cmp, lnk)
    } else {
      val_idx <- eta_idx
      val_cmp <- eta_cmp
    }

    if (!summary) {
      results[[i]] <- data.frame(
        profile = i,
        index = val_idx,
        comparator = val_cmp
      )
    } else {
      drawn[[length(drawn) + 1L]] <- cbind(val_idx, val_cmp)
      s_idx <- .summarize_draw_vector(val_idx, probs, warn = FALSE)
      s_cmp <- .summarize_draw_vector(val_cmp, probs, warn = FALSE)
      qcols <- .quantile_names(probs)

      results[[i]] <- data.frame(
        profile = c(i, i),
        treatment = .treatment_labels(object$data),
        mean = c(s_idx["mean"], s_cmp["mean"]),
        sd = c(s_idx["sd"], s_cmp["sd"]),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
      for (j in seq_along(probs)) {
        qname <- qcols[j]
        results[[i]][[qname]] <- c(s_idx[[qname]], s_cmp[[qname]])
      }
    }
  }
  if (summary) .warn_dropped_draws(do.call(cbind, drawn))

  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out
}


#' Conditional survival curves at covariate profiles
#'
#' Internal dispatch for [conditional_predict()] on survival fits: the
#' survival probability, hazard or cumulative hazard named by `type`, for each
#' treatment at each profile and fitted prediction time. Each treatment is
#' evaluated against its own study's baseline.
#' @noRd
.conditional_predict_survival <- function(object, newdata, type, summary,
                                          probs) {
  profiles <- .conditional_profiles(object, newdata)
  X <- profiles$X
  n_profiles <- nrow(X)
  params <- .conditional_parameters(object, profiles$covariates)
  pred_times <- object$pred_times
  idx_trt <- .treatment_labels(object$data)[1]
  cmp_trt <- .treatment_labels(object$data)[2]
  sd <- object$stan_data
  curve <- function(eta, treatment, x) {
    # Each study has its own basis under `aux_by = ".study"`.
    basis <- function(b) {
      if (identical(treatment, "comparator")) {
        sd[[paste0(b, "_cmp")]] %||% sd[[b]]
      } else {
        sd[[b]]
      }
    }
    switch(type,
      survival = .surv_s_at_times(object, eta, pred_times,
                                  basis("pred_ibasis"), treatment, x = x),
      cumhaz = -.surv_s_at_times(object, eta, pred_times,
                                 basis("pred_ibasis"), treatment,
                                 log_scale = TRUE, x = x),
      hazard = exp(.surv_log_h_at_times(object, eta, pred_times,
                                        basis("pred_basis"), treatment,
                                        x = x))
    )
  }

  drawn <- list()
  rows <- list()
  for (i in seq_len(n_profiles)) {
    eta <- .conditional_eta(params, X[i, , drop = FALSE])
    cells <- list(
      list(trt = idx_trt, mat = curve(eta$index, "index", X[i, , drop = FALSE])),
      list(trt = cmp_trt, mat = curve(eta$comparator, "comparator",
                                      X[i, , drop = FALSE]))
    )
    for (cell in cells) {
      if (!summary) {
        df <- as.data.frame(cell$mat)
        colnames(df) <- sprintf("t_%.15g", pred_times)
        df$profile <- i
        df$treatment <- cell$trt
        rows[[length(rows) + 1L]] <- df
      } else {
        drawn[[length(drawn) + 1L]] <- cell$mat
        sm <- .summarize_draw_matrix(cell$mat, probs, warn = FALSE)
        rows[[length(rows) + 1L]] <- data.frame(
          profile = i, treatment = cell$trt, time = pred_times, sm,
          row.names = NULL
        )
      }
    }
  }
  if (summary) .warn_dropped_draws(do.call(cbind, drawn))

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' Name for the conditional survival contrast
#'
#' `exp(eta_index - eta_comparator)` is a hazard ratio or time ratio only
#' when the two studies' shape parameters agree. An exponential has no shape
#' to stratify, so `aux_by = ".study"` leaves its label exact.
#' @param object An `mlumr_fit` (survival).
#' @return `"hr"`, `"tr"`, or `"exp_eta_contrast"` when the two baselines'
#'   shape/scale parameters differ.
#' @noRd
.surv_contrast_name <- function(object) {
  if (.aux_shapes_differ(object)) return("exp_eta_contrast")
  if (isTRUE(object$surv_info$is_ph)) "hr" else "tr"
}

#' Log upper regularized gamma from the log of its argument, in R
#'
#' Mirrors Stan's `log_gamma_surv_from_log_x()`. Below a `log_x` of -700,
#' where `exp(log_x)` would underflow and `pgamma(0, k)` report survival 1,
#' the lower tail is the exact leading series term `w^k / gamma(k + 1)` and
#' the return is its log complement, `log(1 - w^k / gamma(k + 1))`. Every R site needing
#' this quantity calls here, as every Stan site does.
#'
#' @param k Shape, recycled to the length of `log_x`.
#' @param log_x Log of the incomplete-gamma argument.
#' @return Log survival, the same length as `log_x`.
#' @noRd
.r_log_gamma_surv_from_log_x <- function(k, log_x) {
  k <- rep_len(k, length(log_x))
  out <- rep(NA_real_, length(log_x))
  ok <- !is.na(log_x)
  big <- ok & is.infinite(log_x) & log_x > 0
  out[big] <- -Inf
  small <- ok & !big & log_x < -700
  if (any(small)) {
    log_p <- pmin(k[small] * log_x[small] - lgamma(k[small] + 1), 0)
    out[small] <- log(-expm1(log_p))
  }
  rest <- ok & !big & !small
  if (any(rest)) {
    out[rest] <- stats::pgamma(exp(log_x[rest]), shape = k[rest],
                               lower.tail = FALSE, log.p = TRUE)
  }
  out
}

#' Log survival S(t | eta) in R, mirroring the Stan log_surv_scalar()
#'
#' Vectorized over posterior draws (`eta`, `aux`, `aux2` are vectors). `t` is
#' usually a scalar time, but a vector recycled against the draws is also
#' supported, which is how the likelihood tests evaluate several times at once.
#' @noRd
.r_log_surv <- function(dist, t, eta, aux, aux2) {
  if (dist == 1L) return(-exp(log(t) + eta))
  if (dist == 2L) return(-exp(aux * log(t) + eta))
  if (dist == 3L) {
    at <- aux * t
    return(-exp(eta - log(aux) + at + log(-expm1(-at))))
  }
  if (dist == 4L) return(-exp(log(t) - eta))
  if (dist == 5L) return(-exp(aux * (log(t) - eta)))
  if (dist == 6L) {
    return(stats::plnorm(t, meanlog = eta, sdlog = aux,
                         lower.tail = FALSE, log.p = TRUE))
  }
  if (dist == 7L) {
    z <- aux * (log(t) - eta)
    return(-(pmax(z, 0) + log1p(exp(-abs(z)))))
  }
  if (dist == 8L) {
    return(.r_log_gamma_surv_from_log_x(aux, log(t) - eta))
  }
  # Generalized gamma (dist 9): form the argument in log space.
  q <- 1 / sqrt(aux2)
  log_w <- q * (log(t) - eta) / aux + log(aux2)
  .r_log_gamma_surv_from_log_x(aux2, log_w)
}


#' Log of the upper-incomplete-gamma continued-fraction factor
#' @noRd
.r_log_gamma_q_cf_factor <- function(k, x) {
  tiny <- 1e-300
  b <- x + 1 - k
  c <- 1 / tiny
  d <- 1 / b
  h <- d
  for (i in seq_len(300L)) {
    an <- -i * (i - k)
    b <- b + 2
    d <- an * d + b
    if (abs(d) < tiny) d <- tiny
    c <- b + an / c
    if (abs(c) < tiny) c <- tiny
    d <- 1 / d
    delta <- d * c
    h <- h * delta
    if (abs(delta - 1) < 1e-14) break
  }
  log(h)
}


#' Log hazard h(t | eta) in R, mirroring Stan log_haz_full()
#' @noRd
.r_log_haz <- function(dist, t, eta, aux, aux2) {
  log_t <- log(t)
  if (dist == 1L) return(eta)
  if (dist == 2L) return(log(aux) + aux * log_t + eta - log_t)
  if (dist == 3L) return(eta + aux * t)
  if (dist == 4L) return(-eta)
  if (dist == 5L) return(log(aux) + aux * (log_t - eta) - log_t)
  if (dist == 6L) {
    z <- (log_t - eta) / aux
    log_mills <- stats::dnorm(z, log = TRUE) -
      stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
    tail <- z > 20
    if (any(tail)) {
      iz2 <- 1 / z[tail]^2
      ratio <- 1 + iz2 * (1 + iz2 * (-2 + iz2 * (10 - 74 * iz2)))
      log_mills[tail] <- log(z[tail]) + log(ratio)
    }
    return(log_mills - log(aux) - log_t)
  }
  if (dist == 7L) {
    z <- aux * (log_t - eta)
    return(log(aux) - log_t - (pmax(-z, 0) + log1p(exp(-abs(z)))))
  }
  if (dist == 8L) {
    log_z <- log_t - eta
    z <- exp(log_z)
    a <- rep_len(aux, length(eta))
    out <- numeric(length(eta))
    infinite <- is.infinite(z)
    tail <- !infinite & z > a + pmax(1, sqrt(a))
    central <- !infinite & !tail
    if (any(central)) {
      log_s <- .r_log_gamma_surv_from_log_x(a[central], log_z[central])
      out[central] <- (a[central] - 1) * log_z[central] - eta[central] -
        z[central] - lgamma(a[central]) - log_s
    }
    if (any(tail)) {
      out[tail] <- -log_t - mapply(.r_log_gamma_q_cf_factor,
                                   a[tail], z[tail])
    }
    out[infinite] <- -eta[infinite]
    return(out)
  }

  k <- rep_len(aux2, length(eta))
  sigma <- rep_len(aux, length(eta))
  z <- (1 / sqrt(k)) * (log_t - eta) / sigma
  log_w <- log(k) + z
  w <- exp(log_w)
  out <- numeric(length(eta))
  infinite <- is.infinite(w)
  tail <- !infinite & w > k + pmax(1, sqrt(k))
  central <- !infinite & !tail
  if (any(central)) {
    log_f <- -log(sigma[central]) - log_t -
      0.5 * log(k[central]) * (1 - 2 * k[central]) +
      k[central] * z[central] - w[central] - lgamma(k[central])
    log_s <- .r_log_gamma_surv_from_log_x(k[central], log_w[central])
    out[central] <- log_f - log_s
  }
  if (any(tail)) {
    out[tail] <- -log(sigma[tail]) - log_t - 0.5 * log(k[tail]) -
      mapply(.r_log_gamma_q_cf_factor, k[tail], w[tail])
  }
  out[infinite] <- -log(sigma[infinite]) - log_t +
    0.5 * log(k[infinite]) + z[infinite]
  out
}


#' Log cumulative hazard of the distributions whose survival is
#' `exp(-exp(log H))` (`dist` 1 to 5)
#' @noRd
.r_log_cumhaz <- function(dist, t, eta, aux) {
  log_t <- log(t)
  switch(as.character(dist),
         `1` = log_t + eta,
         `2` = aux * log_t + eta,
         `3` = eta - log(aux) + aux * t + log(-expm1(-aux * t)),
         `4` = log_t - eta,
         `5` = aux * (log_t - eta))
}


#' Log density f(t | eta) in R, mirroring Stan log_density_scalar()
#' @noRd
.r_log_density <- function(dist, t, eta, aux, aux2) {
  log_t <- log(t)
  n <- length(eta)
  a <- rep_len(aux, n)
  a2 <- rep_len(aux2, n)

  if (dist <= 5L) {
    log_ch <- .r_log_cumhaz(dist, t, eta, a)
    out <- rep(-Inf, n)
    keep <- is.finite(log_ch) & log_ch <= 700
    if (any(keep)) {
      out[keep] <- .r_log_haz(
        dist, t, eta[keep], a[keep], a2[keep]
      ) - exp(log_ch[keep])
    }
    return(out)
  }
  if (dist == 6L) {
    z <- (log_t - eta) / a
    return(-0.5 * z^2 - log(a) - log_t - 0.5 * log(2 * pi))
  }
  if (dist == 7L) {
    z <- a * (log_t - eta)
    out <- log(a) - log_t
    upper <- z >= 0
    out[upper] <- out[upper] - z[upper] -
      2 * log1p(exp(-z[upper]))
    out[!upper] <- out[!upper] + z[!upper] -
      2 * log1p(exp(z[!upper]))
    return(out)
  }
  if (dist == 8L) {
    log_z <- log_t - eta
    out <- rep(-Inf, n)
    keep <- is.finite(log_z) & log_z <= 700
    out[keep] <- (a[keep] - 1) * log_z[keep] - eta[keep] -
      exp(log_z[keep]) - lgamma(a[keep])
    return(out)
  }

  z <- (log_t - eta) / (a * sqrt(a2))
  log_w <- log(a2) + z
  out <- rep(-Inf, n)
  keep <- is.finite(log_w) & log_w <= 700
  out[keep] <- -log(a[keep]) - log_t -
    0.5 * log(a2[keep]) * (1 - 2 * a2[keep]) +
    a2[keep] * z[keep] - exp(log_w[keep]) - lgamma(a2[keep])
  out
}


#' Refuse the arguments that reach `...` of a function that uses none
#'
#' The arguments after `...` take full names only, so a partial name or a
#' further positional argument lands here.
#' @param caller The function's name, for the message.
#' @noRd
.refuse_dots <- function(caller, ...) {
  if (...length() == 0L) return(invisible(TRUE))
  nm <- names(list(...)) %||% rep("", ...length())
  shown <- ifelse(nzchar(nm), paste0("`", nm, "`"), "an unnamed argument")
  stop(sprintf(paste0("Unused argument%s of %s(): %s. The arguments after ",
                      "`probs` are matched by their full names only."),
               if (...length() > 1L) "s" else "", caller,
               paste(shown, collapse = ", ")), call. = FALSE)
}
