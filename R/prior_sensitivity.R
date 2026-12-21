#' Prior sensitivity analysis for an ML-UMR fit
#'
#' Refit an [mlumr()] model across a grid of `prior_beta` scales (keeping the
#' family, mean, and df fixed) and summarize how the posterior for the
#' marginal treatment effects (`delta_index`, `delta_comparator`) moves. This
#' is the workflow recommended by Vehtari et al.'s prior-choice wiki for
#' judging how much of the posterior is driven by the data versus the prior.
#'
#' The design-matrix controls (`center`, `qr`) are taken from the original fit
#' and replayed, so a refit reproduces the original parameterization instead of
#' reverting to the defaults. A fit made with `center = FALSE`, a numeric
#' `center` or `qr = TRUE` is a different parameterization, and replaying the
#' defaults would vary the model as well as the prior.
#'
#' For a survival fit the `optimization` setting is replayed in the same way and
#' cannot be overridden through `...`. A fit made before mlumr 0.2.1 records no
#' setting; it was computed with no optimization, so its refits use
#' `optimization = "none"`, which repeats that computation and is slower,
#' except for the gamma and generalized gamma baselines and cumulative hazards
#' that overflow, whose computations 0.2.1 corrected (see [mlumr()]). A fit
#' made with 0.2.1 records `TRUE` or `FALSE` and is refitted with `"reuse"`
#' or `"none"`, the computation it used.
#'
#' @param fit A fitted `mlumr_fit` object to re-fit under alternative priors.
#'   A fit to multiply imputed data is refused; call this function on one
#'   imputation's fit, `fit$fits[[k]]`.
#' @param prior_beta_scales Numeric vector of scales for `prior_beta`.
#'   Default `c(0.5, 1, 2.5, 5, 10)`. For a normal identity-link fit whose
#'   `prior_beta` is the package default or autoscaled, each scale is in
#'   units of the IPD outcome SD, as the fit's own prior is (see
#'   [prior_normal()]). The intercept and `sigma` priors are held at the
#'   fit's own. `NULL` sweeps no coefficient prior, which is allowed when
#'   `prior_trt_scales`, `prior_het_scales` or `prior_aux_scales` is given;
#'   those are the only sweeps of a fit without covariates.
#' @param prior_beta_comparator_scales (Relaxed fits only.) Numeric vector of
#'   scales for `prior_beta_comparator`, paired elementwise with
#'   `prior_beta_scales`. `NULL` (default) sweeps the comparator prior in
#'   parallel with `prior_beta_scales`; the scale used is reported in the
#'   `scale_comparator` column. Ignored, with a warning, for SPFA fits, and
#'   refused for a fit to data with more than two treatments or studies,
#'   which has one `prior_beta` for the slopes of every group.
#' @param probs Quantiles for summarizing each posterior
#'   (default `c(0.025, 0.5, 0.975)`).
#' @param verbose Logical; if `FALSE`, suppresses progress messages and final
#'   printed summary table.
#' @param ... Additional arguments forwarded to [mlumr()] on each refit
#'   (e.g. `chains`, `iter`, `refresh`). Sampling defaults otherwise inherit
#'   from the original fit.
#' @param prior_trt_scales,prior_het_scales For a fit with
#'   `intercepts = "hierarchical"` only (see [mlumr()]): numeric vectors of
#'   scales for `prior_trt`, the prior of the treatment differences `d_trt`,
#'   and for `prior_het`, the prior of the between-study SD `tau`. `NULL`
#'   (default) holds the prior at the fit's own. Refused for any other fit.
#' @param estimand For a survival fit, and for a fit to data with more than
#'   two treatments or studies: a named list of arguments of
#'   [marginal_effects()] that define
#'   the effects summarized for each refit, such as `population`, `effect`,
#'   `pool`, `weights`, `study_effect`, `newdata` and `standardize_by`. They
#'   are passed as given, so marginal_effects() applies its own defaults and
#'   requirements: `population` (or `newdata`) is required when the fit has
#'   several study populations. Each is named once and in full (a partial
#'   name is refused, not matched); `object`, `summary` and `probs` are set
#'   by this function. They are checked on the fit itself before any refit,
#'   so that `effect = "hr"` with no `at_time` between arms of different
#'   baseline shapes stops at once. Refused for a two-treatment fit of
#'   another family, which is summarized by its effects in both
#'   populations.
#' @param prior_aux_scales For a fit of ordered categorical outcomes with
#'   three or more categories only: numeric vector of scales for the prior of
#'   the gaps between its cut points (`prior_aux` of [mlumr()]), which acts
#'   most where a category holds few patients. `NULL` (default) holds the
#'   prior at the fit's own. Refused for any other fit.
#'
#' @details
#' Only the scale of `prior_beta` is varied; its family and mean, and every
#' other prior and setting, come from the original fit. Each scale is applied
#' to every coefficient, so the sweep reflects one level of prior
#' informativeness per refit; an exponential `prior_beta` is swapped for
#' `prior_normal(0, scale)`. For a relaxed fit the comparator prior is swept
#' alongside, because the index-population estimand is driven by the
#' comparator coefficients; holding their prior fixed would report a flat curve
#' for exactly the quantity most exposed to the prior.
#'
#' **Several treatments or studies.** For a fit to data with more than two
#' treatments or studies (see [mlumr()]) the layout of the fit (`intercepts`,
#' `relax`, `slope_class`) and every prior are replayed. Each prior swept is
#' swept on its own, with the others at the fit's own: one refit per scale in
#' `prior_beta_scales` (`prior_beta` for the slopes of every group), then one
#' per scale in `prior_trt_scales`, then one per scale in `prior_het_scales`,
#' then one per scale in `prior_aux_scales`.
#' The scale of a normal, Student t or Cauchy `prior_beta` or `prior_trt` is
#' its `sd`, its location and degrees of freedom kept; for a Student t or
#' Cauchy prior that is its scale parameter, not its standard deviation; a default
#' `prior_trt` of a normal identity-link fit is in units of the IPD outcome
#' SD, as the fit's own is, so the scale `10` reproduces the default. The
#' scale of a half normal, half Student t or half Cauchy `prior_het` is its
#' `sd`, and that of an exponential `prior_het` its mean `1 / rate`, so
#' `prior_exponential(rate)` at scale `s` becomes `prior_exponential(1 / s)`;
#' that of a [prior_lognormal()] or [prior_log_student_t()] is its `sdlog`,
#' with `meanlog` kept. A [prior_flat()] has no scale and is not swept;
#' `prior_het` is on the linear predictor scale and is used as given. A prior
#' on a positive parameter such as `tau` is truncated at zero, so with a
#' location other than zero its `sd` is not the SD of the prior used. Each
#' refit is summarized by the rows [marginal_effects()] gives for it with the
#' arguments in `estimand`.
#'
#' **Ordered categorical outcomes.** `prior_aux_scales` sweeps the prior of
#' the gaps between the cut points, on the linear predictor scale. A fit with
#' an independent `prior_aux` keeps its family, as `prior_het` does. The
#' default, the anchored conditional Dirichlet, has no scale to vary, so its
#' sweep replaces it by independent half normal priors on the gaps at each
#' scale, `prior_aux = prior_normal(0, scale)`. No row of that sweep repeats
#' the fit's own prior: compare its blocks with [marginal_effects()] of the
#' fit too. A small scale pulls neighboring cut points together, which makes
#' the categories between them rare; a large one favors wide categories.
#'
#' @return A data frame with one row per (prior scale, summarized parameter)
#'   pair, and columns `scale`, `scale_comparator` (dropped when the model has
#'   no comparator coefficient prior), `parameter`, `effect`, `at_time` (present
#'   only when the summarized effect has an evaluation time, so absent for every
#'   non-survival family and for survival scalars that carry none),
#'   `mean`, `sd`, and one column per requested quantile, named `q` followed by
#'   the percentage (the default `probs` give `q2.5`, `q50`, `q97.5`), matching
#'   [marginal_effects()]. Quantiles are columns, not a row dimension.
#'   A survival fit of two treatments has the columns `scale` and
#'   `scale_comparator` followed by those of the summary [marginal_effects()]
#'   returns with the arguments in `estimand` (by default the RMST effects,
#'   the cumulative hazard ratio and, where it has a default time, the
#'   hazard ratio, on the natural scale), one block per refit.
#'   For a fit to data with more than two treatments or studies the data
#'   frame has one block of rows per refit, in the order described in
#'   Details, and columns `prior` (`"beta"`, `"trt"`, `"het"` or `"aux"`, the prior
#'   swept), `scale`, and then the columns of the summary
#'   [marginal_effects()] returns with the arguments in `estimand`
#'   (`variable`, `effect`, `treatment_a`, `study_a`, `treatment_b`,
#'   `study_b`, `contrast`, `population`, `averaged_on` when pooled,
#'   `study_effect` under hierarchical intercepts, `mean`, `sd` and the
#'   quantiles); each block has the rows marginal_effects() gives. Pooling
#'   weights, which do not change between refits, are returned in the
#'   `weights` attribute.
#'   Side effect: prints a summary table at the end when `verbose = TRUE`,
#'   which is the default; `verbose = FALSE` returns the same data frame and
#'   prints nothing.
#' @seealso [power-scaling with priorsense][mlumr-priorsense], which needs no
#'   refit and covers every prior of the model; [prior_summary()] for a one-shot description of the priors on
#'   a fit; [marginal_effects()] for the posterior summary quantities this
#'   sweep tracks.
#' @export
#' @examples
#' \dontrun{
#' sens <- prior_sensitivity(fit_spfa, prior_beta_scales = c(1, 2.5, 5))
#'
#' # Hierarchical intercepts of data with more than two treatments: sweep the
#' # between-study SD prior alone, in the first patient-level study's
#' # population.
#' sens <- prior_sensitivity(fit_hier, prior_beta_scales = NULL,
#'                           prior_het_scales = c(0.25, 0.5, 1),
#'                           estimand = list(population = "S1"))
#' }
prior_sensitivity <- function(fit,
                              prior_beta_scales = c(0.5, 1, 2.5, 5, 10),
                              prior_beta_comparator_scales = NULL,
                              probs = c(0.025, 0.5, 0.975),
                              verbose = TRUE,
                              ...,
                              prior_trt_scales = NULL,
                              prior_het_scales = NULL,
                              estimand = list(),
                              prior_aux_scales = NULL) {
  .refit_full_names(sys.call(), sys.function(), names(list(...)),
                    "prior_sensitivity", parent.frame())
  .refuse_imputed(fit, "prior_sensitivity")
  if (!inherits(fit, "mlumr_fit")) {
    stop("`fit` must be an mlumr_fit object", call. = FALSE)
  }
  network <- .is_network_data(fit$data)
  # The comparator prior is a prior of two-treatment data.
  is_relaxed <- identical(fit$model, "relaxed") && !network
  hier <- list(trt = .validate_hierarchical_scales(prior_trt_scales,
                                                   "prior_trt_scales", fit),
               het = .validate_hierarchical_scales(prior_het_scales,
                                                   "prior_het_scales", fit),
               aux = .validate_gap_scales(prior_aux_scales, fit))
  # The coefficient prior need not be swept when another one is, and cannot
  # be when there are no coefficients.
  if (!length(unlist(hier, use.names = FALSE))) {
    .require_covariates(fit$data, "prior_sensitivity",
                        "varies the prior of the covariate slopes",
                        paste(" A fit with intercepts = \"hierarchical\" can",
                              "vary `prior_trt_scales` or",
                              "`prior_het_scales`, and an ordered fit",
                              "`prior_aux_scales`."))
  } else if (!length(fit$data$covariates)) {
    prior_beta_scales <- NULL
  }
  sweep_beta <- !is.null(prior_beta_scales) ||
    !length(unlist(hier, use.names = FALSE))
  # `any()` of an empty vector is FALSE, so the length check is needed.
  invalid_prior_scales <- sweep_beta && (
    !is.numeric(prior_beta_scales) ||
      length(prior_beta_scales) < 1L ||
      any(!is.finite(prior_beta_scales)) ||
      any(prior_beta_scales <= 0)
  )
  if (invalid_prior_scales) {
    stop("`prior_beta_scales` must be one or more positive finite numbers",
         call. = FALSE)
  }
  .validate_probs(probs)
  .validate_flag(verbose, "verbose")

  if (!is.null(prior_beta_comparator_scales)) {
    if (network) {
      stop("`prior_beta_comparator_scales` applies to two-treatment data. ",
           "A fit to data with more than two treatments or studies has one ",
           "`prior_beta` for the slopes of every group, which ",
           "`prior_beta_scales` sweeps.", call. = FALSE)
    }
    if (!is_relaxed) {
      warning("`prior_beta_comparator_scales` is ignored for the ",
              fit$model, " model (which has a single shared `beta`); only the ",
              "relaxed model has a comparator-specific coefficient vector.",
              call. = FALSE)
      prior_beta_comparator_scales <- NULL
    } else {
      invalid_cmp <- !is.numeric(prior_beta_comparator_scales) ||
        any(!is.finite(prior_beta_comparator_scales)) ||
        any(prior_beta_comparator_scales <= 0) ||
        length(prior_beta_comparator_scales) != length(prior_beta_scales)
      if (invalid_cmp) {
        stop("`prior_beta_comparator_scales` must be positive finite numbers ",
             "the same length as `prior_beta_scales`, so that each row of the ",
             "sweep pairs one index scale with one comparator scale.",
             call. = FALSE)
      }
    }
  }

  # Extract the base prior so we can reconstruct scaled variants.
  base_beta <- fit$priors$beta
  if (is.null(base_beta)) {
    stop("Original `prior_beta` not found on the fit. ",
         "Was the model fitted with an older version of mlumr?", call. = FALSE)
  }
  # The comparator prior is swept from the fit's own comparator prior.
  base_beta_cmp <- fit$priors$beta_comparator %||% base_beta
  .refuse_flat_sweep(if (sweep_beta) base_beta, "prior_beta")
  .refuse_flat_sweep(if (!is.null(hier$trt)) fit$priors$trt, "prior_trt")

  # `...` reaches each refit, so it may carry sampler controls only.
  replay <- .prior_sensitivity_args(fit, base_beta, verbose,
                                    if (is_relaxed) base_beta_cmp)
  dots <- .refit_dots(list(...), "prior_sensitivity", names(replay))
  # The effects each refit is summarized by, checked on the fit itself so
  # that a missing `population`, or a hazard ratio with no time, stops
  # before any refit.
  weights <- .sensitivity_estimand(fit, estimand, probs)
  cmp_scales <- if (is_relaxed) {
    prior_beta_comparator_scales %||% prior_beta_scales
  } else {
    NULL
  }

  # Backend arguments the original fit forwarded were recorded by name only,
  # so a refit cannot replay them; say so once per call.
  .warn_unreplayed_backend_args(
    (fit$sampling_args %||% list())$extra_backend_args, names(dots)
  )
  .warn_replayed_center(fit)

  # One refit per scale of each prior swept, the others at the fit's own.
  sweep_of <- function(prior, scales) {
    lapply(scales, function(s) list(prior = prior, scale = s))
  }
  sweeps <- c(if (sweep_beta) sweep_of("beta", prior_beta_scales),
              sweep_of("trt", hier$trt), sweep_of("het", hier$het),
              sweep_of("aux", hier$aux))
  results <- vector("list", length(sweeps))
  once <- new.env()

  for (i in seq_along(sweeps)) {
    s <- sweeps[[i]]$scale
    what <- sweeps[[i]]$prior
    prior_beta_i <- if (what == "beta") {
      .rescale_prior_beta(base_beta, s)
    } else {
      base_beta
    }
    prior_beta_cmp_i <- if (is_relaxed) {
      .rescale_prior_beta(base_beta_cmp, cmp_scales[[i]])
    } else {
      NULL
    }
    s_cmp <- if (is_relaxed) cmp_scales[[i]] else NA_real_

    msg <- if (network) {
      sprintf("Prior sensitivity: refit %d/%d with prior_%s scale %g",
              i, length(sweeps), what, s)
    } else if (is_relaxed) {
      sprintf("Prior sensitivity: refit %d/%d with scale %g (comparator %g)",
              i, length(sweeps), s, s_cmp)
    } else {
      sprintf("Prior sensitivity: refit %d/%d with scale %g",
              i, length(sweeps), s)
    }
    mlumr_message(msg, verbose = verbose)

    args <- .prior_sensitivity_args(fit, prior_beta_i, verbose,
                                    prior_beta_cmp_i)
    if (what == "trt") args$prior_trt <- .rescale_prior_beta(fit$priors$trt, s)
    if (what == "het") args$prior_het <- .rescale_prior_het(fit$priors$het, s)
    if (what == "aux") args$prior_aux <- .rescale_gap_prior(fit$priors$aux, s)

    fit_i <- .refit(args, dots, once)

    rows <- .summarize_sensitivity(
      fit_i, scale = s, scale_comparator = s_cmp, probs = probs,
      what = sprintf("at prior_%s scale %g", what, s), estimand = estimand
    )
    results[[i]] <- if (network) {
      data.frame(prior = what, scale = s, rows, stringsAsFactors = FALSE,
                 check.names = FALSE)
    } else {
      rows
    }
  }

  out <- do.call(rbind, results)
  rownames(out) <- NULL
  # Drop an all-NA `at_time` column.
  if (!is.null(out$at_time) && all(is.na(out$at_time))) out$at_time <- NULL
  # SPFA has no comparator prior, so its all-NA `scale_comparator` is dropped.
  if (!is.null(out$scale_comparator) && all(is.na(out$scale_comparator))) {
    out$scale_comparator <- NULL
  }
  attr(out, "weights") <- weights

  if (verbose) {
    cat("\nPrior sensitivity: posterior of marginal treatment effects\n")
    cat("=========================================================\n\n")
    print(out, row.names = FALSE)
    if (network) {
      cat("",
          "Each block varies the prior named in `prior` to the scale shown,",
          "with every other prior at the fit's own. Summaries that move little",
          "within a prior's blocks show that these effects depend little on its",
          "scale; its family and location, and the model structure, are not",
          "varied here.", sep = "\n")
      if (length(hier$aux) && is.null(fit$priors$aux)) {
        cat("",
            "The fit's own prior of the gaps between cut points, the anchored",
            "Dirichlet, has no scale: the `aux` blocks replace it by",
            "independent half normal priors, so compare them with the fit's",
            "own marginal_effects() as well as with one another.", sep = "\n")
      }
    } else {
      cat(.prior_sensitivity_interpretation(), sep = "\n")
    }
    cat("\n")
  }

  invisible(out)
}

#' A caller's `...` merged into the arguments that replay a fit
#' @noRd
.prior_sensitivity_merge_dots <- function(call_args, dots) {
  .refit_merge_dots(call_args, dots)
}

#' Arguments that replay a fit under a rescaled `prior_beta`
#'
#' The comparator prior is passed only when one is given.
#' @noRd
.prior_sensitivity_args <- function(fit, prior_beta_i, verbose,
                                    prior_beta_comparator_i = NULL) {
  .refit_args(fit, verbose, prior_beta = prior_beta_i,
              prior_beta_comparator = prior_beta_comparator_i)
}


# ---- Helpers ---------------------------------------------------------------

#' Rescale a prior_beta's scale, preserving family, mean and df
#' @noRd
.rescale_prior_beta <- function(prior, new_scale) {
  if (is_single_prior(prior)) {
    # Replace the scalar sd field. For exponential (not supported on beta
    # but defensively) fall back to a normal(0, new_scale).
    if (prior$distribution == "exponential") {
      return(prior_normal(mean = 0, sd = new_scale))
    }
    # A default's scale is in outcome SDs for a normal fit; the swept scales
    # stay in the same units, so the row at the original scale reproduces it.
    prior$outcome_scale <- .on_outcome_scale(prior)
    prior$sd <- new_scale
    # Strip default/version tags since this is a user-generated variant.
    prior$default <- NULL
    prior$version <- NULL
    return(prior)
  }
  # Per-coefficient list: rescale each element to new_scale (absolute, not
  # ratio; we want a homogeneous sensitivity sweep).
  lapply(prior, function(p) {
    p$outcome_scale <- .on_outcome_scale(p)
    p$sd <- new_scale
    p$default <- NULL
    p$version <- NULL
    p
  })
}

#' Refuse to sweep the scale of a flat prior, which has none
#' @noRd
.refuse_flat_sweep <- function(prior, arg) {
  if (is.null(prior)) return(invisible(TRUE))
  if (is_single_prior(prior)) prior <- list(prior)
  if (identical(prior[[1L]][["distribution"]], "flat")) {
    stop("The fit's `", arg, "` is prior_flat(), which has no scale to vary. ",
         "Set `", arg, "_scales = NULL` to sweep other priors only, or refit ",
         "with a proper prior and compare.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Rescale a prior of the between-study SD, preserving its family
#'
#' The scale of a half normal, half Student t or half Cauchy prior is its
#' `sd`; that of an exponential prior is its mean, `1 / rate`; that of a
#' log-normal or log Student t prior its `sdlog`. The prior is
#' used as given, never in outcome units.
#' @noRd
.rescale_prior_het <- function(prior, new_scale) {
  if (identical(prior$distribution, "exponential")) {
    prior$rate <- 1 / new_scale
  }
  prior$sd <- new_scale
  prior
}

#' Check the scales of a prior of hierarchical intercepts
#'
#' @return `scales`, or `NULL` when none is given.
#' @noRd
.validate_hierarchical_scales <- function(scales, name, fit) {
  if (is.null(scales)) return(NULL)
  if (!isTRUE((fit$layout %||% list())$hierarchical)) {
    stop(sprintf(paste0("`%s` sweeps a prior of hierarchical intercepts, ",
                        "and this fit has none: it was not fitted with ",
                        "intercepts = \"hierarchical\"."), name),
         call. = FALSE)
  }
  .validate_scales(scales, name)
}

#' Check that the scales of a sweep are positive finite numbers
#' @noRd
.validate_scales <- function(scales, name) {
  if (!is.numeric(scales) || !length(scales) || any(!is.finite(scales)) ||
        any(scales <= 0)) {
    stop(sprintf("`%s` must be one or more positive finite numbers.", name),
         call. = FALSE)
  }
  scales
}

#' Check the arguments of marginal_effects() that summarize each refit
#'
#' For a fit to data with more than two treatments or studies, the effects
#' are computed on the fit itself first, so that what marginal_effects()
#' refuses (a missing `population`, unknown weights) stops the call before
#' any refit.
#' @param estimand A named list of arguments of marginal_effects().
#' @return The pooling weights of the effects, or `NULL`.
#' @noRd
.sensitivity_estimand <- function(fit, estimand, probs) {
  if (!is.list(estimand) || is.data.frame(estimand) ||
        (length(estimand) && (is.null(names(estimand)) ||
                                any(!nzchar(names(estimand)))))) {
    stop("`estimand` must be a named list of arguments of ",
         "marginal_effects().", call. = FALSE)
  }
  given <- names(estimand)
  twice <- unique(given[duplicated(given)])
  if (length(twice)) {
    stop(sprintf("`estimand` names %s more than once.",
                 paste0("`", twice, "`", collapse = ", ")), call. = FALSE)
  }
  own <- intersect(given, c("object", "summary", "probs"))
  if (length(own)) {
    stop(sprintf(paste0("`estimand` cannot set %s: the refits are summarized ",
                        "with `probs`."),
                 paste0("`", own, "`", collapse = ", ")), call. = FALSE)
  }
  # By exact name only: a partial name such as `obj` would otherwise match
  # `object` in the call and summarize the fit given in place of each refit.
  unknown <- setdiff(given, names(formals(marginal_effects)))
  if (length(unknown)) {
    stop(sprintf(paste0("`estimand` takes the arguments of marginal_effects() ",
                        "by their full names; these are not arguments of ",
                        "marginal_effects(): %s."),
                 paste0("`", unknown, "`", collapse = ", ")), call. = FALSE)
  }
  if (!.sensitivity_by_effects(fit)) {
    if (length(estimand)) {
      stop("`estimand` applies to survival fits and to fits of data with ",
           "more than two treatments or studies; a two-treatment fit of ",
           "another family is summarized by its marginal effects in both ",
           "populations.", call. = FALSE)
    }
    return(NULL)
  }
  attr(.sensitivity_effects(fit, estimand, probs), "weights")
}

#' Whether a refit is summarized by the rows of marginal_effects()
#'
#' A fit to data with more than two treatments or studies, and every
#' survival fit, whose scalar effect may need an evaluation time that only
#' marginal_effects() resolves.
#' @noRd
.sensitivity_by_effects <- function(fit) {
  .is_network_data(fit$data) || identical(fit$family, "survival")
}

#' The marginal effects of a refit of the second shape
#' @noRd
.sensitivity_effects <- function(fit, estimand, probs) {
  do.call(marginal_effects, c(list(object = fit, summary = TRUE,
                                   probs = probs), estimand))
}

#' Summarize a sensitivity refit
#'
#' `what` names the refit in the message for missing draws. A fit to data
#' with more than two treatments or studies is summarized by the rows
#' marginal_effects() gives with the arguments in `estimand`.
#' @noRd
.summarize_sensitivity <- function(fit, scale, scale_comparator = NA_real_,
                                   probs, what = sprintf("at scale %g", scale),
                                   estimand = list()) {
  if (.sensitivity_by_effects(fit)) {
    # The call on the fit itself said what is left out; each refit is quiet.
    rows <- as.data.frame(withCallingHandlers(
      .sensitivity_effects(fit, estimand, probs),
      mlumr_hr_omitted = function(m) invokeRestart("muffleMessage")
    ))
    if (.is_network_data(fit$data)) return(rows)
    return(data.frame(scale = scale, scale_comparator = scale_comparator,
                      rows, stringsAsFactors = FALSE, check.names = FALSE))
  }
  draws <- fit$draws
  family <- fit$family %||% "binomial"

  # Family-specific marginal-effect column names in the draws data frame
  effect_cols <- switch(family,
    binomial = c("lor_index",   "lor_comparator"),
    normal   = c("delta_index", "delta_comparator"),
    poisson  = c("delta_index", "delta_comparator"),
    negbinomial = c("delta_index", "delta_comparator")
  )

  # Both effects are part of the result. A refit whose draws lack one (for
  # example after `pars` and `include = FALSE` reached the backend) would
  # otherwise return a table that silently omits that population.
  missing_cols <- setdiff(effect_cols, colnames(draws))
  if (length(missing_cols)) {
    stop(sprintf(paste0("The refit %s has no draws for %s, so its ",
                        "sensitivity summary would be incomplete. Do not ",
                        "exclude these quantities through `...`."),
                 what, paste0("`", missing_cols, "`", collapse = " and ")),
         call. = FALSE)
  }
  effect_names <- effect_cols

  eff_label <- switch(family, binomial = "LOR", normal = "MD",
                      poisson = "RR", negbinomial = "RR")
  eff_at_time <- NA_real_

  # Quantile column names as marginal_effects() names them.
  qnames <- .quantile_names(probs)

  rows <- lapply(effect_names, function(nm) {
    x <- draws[, nm]
    qs <- stats::quantile(x, probs = probs, names = FALSE)
    row <- data.frame(
      scale = scale,
      scale_comparator = scale_comparator,
      parameter = nm,
      effect = eff_label,
      at_time = eff_at_time,
      mean = mean(x),
      sd = stats::sd(x),
      stringsAsFactors = FALSE
    )
    for (j in seq_along(probs)) row[[qnames[[j]]]] <- qs[[j]]
    row
  })
  do.call(rbind, rows)
}


#' The interpretation paragraph `prior_sensitivity()` prints
#'
#' A function so the vignette can be checked against it.
#' @noRd
.prior_sensitivity_interpretation <- function() {
  c("",
    "Interpretation: approximately constant summaries show the posterior",
    "is insensitive to the beta-prior SCALES tested here. That is not the",
    "same as the inference being data-driven: identification also depends",
    "on the prior family and location, the comparator-specific and",
    "auxiliary priors, and the model structure. Vary those too. For a",
    "non-survival fit, check_identification() adds the geometry of the",
    "aggregate rows: exact for a normal identity-link model, descriptive",
    "otherwise.")
}
