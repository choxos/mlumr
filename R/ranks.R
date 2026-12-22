#' Posterior ranks of treatments, rank probabilities and SUCRA
#'
#' Rank the treatments of a fit within each posterior draw on a marginal
#' estimand in a named target population: the standardized mean outcome of
#' [predict.mlumr_fit()] on the response scale, or for a survival fit the
#' marginal survival at one time or the restricted mean survival time.
#' `posterior_ranks()` summarizes the rank and the SUCRA of each treatment;
#' `posterior_rank_probs()` gives the posterior probability of each rank.
#'
#' @param object An `mlumr_fit`, or an `mlumr_mi_fit` whose per-imputation
#'   draws are stacked (see [imputations()]).
#' @param lower_better `TRUE` when a lower value of the estimand is better
#'   (rank 1 is the lowest), `FALSE` when a higher one is. There is no
#'   default: whether an event or a high outcome is good depends on the
#'   outcome, so the direction of benefit is stated by the caller.
#' @param population The target population, as in [marginal_effects()]. For
#'   a fit to data with more than two treatments or studies: one or more
#'   study labels, or the selectors `".ipd"`, `".agd"` and `".all"`, required
#'   when the fit has several study populations. For a two-treatment fit:
#'   `"both"` (default), `"index"` or `"comparator"`. Each population is
#'   ranked on its own.
#' @param newdata Optional data frame of covariate profiles defining a target
#'   population, as in [predict.mlumr_fit()]; `population` is then ignored.
#' @param effect The effect scale `h` the arms of a treatment are averaged
#'   on, as in [marginal_effects()]: for binomial `"lor"`, `"rd"` or `"rr"`;
#'   normal `"md"`; counts `"rr"`. It matters only when a treatment has
#'   several arms to pool, and it is then required for the binomial family.
#'   Fits of data with more than two treatments or studies only.
#' @param weights The pooling weights of the arms of each treatment, in the
#'   forms [marginal_effects()] takes with `pool = "treatment"`: `"n"`, a
#'   numeric vector named by study, or a data frame with columns `treatment`,
#'   `study` and `weight`. Required when a treatment has several arms.
#' @param study_effect For a fit with `intercepts = "hierarchical"` only:
#'   `"typical"` (default), `"mean"`, `"new"`, `"new_shared"` or
#'   `"observed"`, as in [predict.mlumr_fit()]. For a survival fit whose
#'   studies of a treatment have baseline shapes of their own, `"observed"` is
#'   used when `study_effect` is not given, with a message, as in
#'   [predict.mlumr_fit()]. Ranks of observed arms pool each treatment's arms
#'   with `weights`.
#' @param seed For `study_effect = "new"` or `"new_shared"`: the seed of the
#'   residuals of the new study (2026 when not given). With `baseline`: the
#'   seed of the baseline draws. The session's random number stream is left
#'   as it was.
#' @param baseline,baseline_trt,baseline_type Rank on means calibrated to an
#'   external mean outcome on one treatment in the `newdata` target, as in
#'   [predict.mlumr_fit()]. See Calibrated means in Details.
#' @param type For a survival fit: `"survival"` (default), the marginal
#'   survival at the one time in `times`, or `"rmst"`, the restricted mean
#'   survival time to the fitted horizon.
#' @param times For a survival fit with `type = "survival"`: the one time,
#'   matched to the nearest fitted `pred_times` point as [predict.mlumr_fit()]
#'   matches it, with a warning for a time outside the fitted times.
#' @param summary Return summaries (`TRUE`) or the draws (`FALSE`).
#' @param probs Quantiles for the summaries.
#' @param cut For an ordered fit: the cut the treatments are ranked at,
#'   named by the category it starts (`"moderate"` ranks on the probability
#'   of at least moderate) or by its label (`"at least moderate"`). Required
#'   when the order can differ between cuts; see Ordered outcomes in
#'   Details.
#' @param scores For an ordered fit, instead of `cut`: one number per
#'   category; the treatments are ranked on the mean score. No scores are
#'   assumed.
#' @param cumulative Return the probability of each rank or better
#'   (`TRUE`) instead of the probability of each rank (`FALSE`, default).
#'
#' @details
#' **What is ranked.** Within each posterior draw the treatments are ranked
#' jointly on a marginal estimand in one target population, never on an
#' intercept or another location parameter. For a treatment with one arm (one
#' study, a fit with `intercepts = "treatment"`, or the treatment-level
#' predictions of a hierarchical fit) the score is its standardized mean
#' outcome. For a treatment with several arms the score is
#' `sum_j w_j h(mu_j)`, the weighted mean over its arms of the effect-scale
#' transform `h` of each arm's standardized mean, with the same `h` and the
#' same weights that the pooled contrasts of
#' `marginal_effects(pool = "treatment")` use, so treatment A ranks above
#' treatment B in a draw exactly when the pooled contrast of A against B
#' favors A in that draw. It is not `h` of a pooled mean; the two can order
#' the treatments differently on the log odds and log ratio scales. With two
#' treatments the probability of rank 1 is the posterior probability that
#' the effect favors that treatment under the stated direction.
#'
#' **Extreme means.** A treatment with one arm, and either treatment of a
#' two-treatment fit, is scored on a scale that orders the treatments as the
#' standardized mean does and is formed from the logs the program keeps: the
#' log odds for the binomial family (the fitted link for a two-treatment
#' fit), the log of the mean under a log link, the mean itself under the
#' identity link. Two probabilities that both round to one, or two rates that
#' both overflow, are then still ordered, as the contrasts of
#' [marginal_effects()] order them. Pooled arms are scored on the stated
#' `effect`.
#'
#' **Ties.** A treatment's rank in a draw is one plus the number of
#' treatments strictly better in that draw, so tied treatments share the
#' lowest rank they cover (`ties.method = "min"` of [rank()]) and the next
#' rank is skipped. On draws with ties the probabilities of one rank summed
#' over treatments can exceed one, and those of a skipped rank fall short. A
#' draw in which any score is missing has no ranks; the summaries drop it
#' and say so.
#'
#' **Ordered outcomes.** An ordered fit is ranked on one scalar per
#' treatment: the probability of at least the category that starts `cut`,
#' `Q(k)` of [predict.mlumr_fit()] (scored on its log odds, with arms pooled
#' on `effect` among `"lor"`, `"rd"` and `"rr"`), or the mean of `scores`
#' (arms pooled on that mean). Where every treatment has one unit, the
#' slopes are shared (`model = "spfa"`) and so are the cut points, each
#' exceedance orders the treatments as their intercepts do, at every cut
#' and in every draw, so `cut` may be left out and the ranks are those of
#' every cut. The result's `reading` attribute says what was ranked, and
#' the rank plots name it in their caption. Otherwise, or where the arms of a
#' treatment are pooled, the order can differ between cuts and a rank
#' without `cut` or `scores` is refused. With two categories the ranks are
#' those of the binary fit of the same data.
#'
#' **SUCRA.** For each draw, `SUCRA_k = (K - R_k) / (K - 1)` for `K`
#' treatments and rank `R_k`: one for the best, zero for the worst. Its
#' posterior mean equals the usual surface under the cumulative ranking
#' curve, `(K - E[R_k]) / (K - 1)`; its quantiles describe the posterior
#' uncertainty in the treatment's rank.
#'
#' **Hierarchical intercepts.** With `study_effect = "typical"`, `"mean"`,
#' `"new"` or `"new_shared"` each treatment has one value; with
#' `"observed"` the observed arms are pooled with `weights` and `effect`.
#'
#' **Survival.** Survival fits are ranked on the marginal survival at one
#' time, read as minus the marginal cumulative hazard of `predict(type =
#' "cumhaz", times =)` (minus the log of the marginal survival, kept as a
#' log, so survival that rounds to one still orders the treatments), or on
#' `predict(type = "rmst")`; the median, whose draws can be missing, and the
#' hazard are not offered. For a fit to data with more than two treatments
#' or studies, the arms of a treatment are averaged with `weights` on that
#' scale (the log survival, or the RMST as the pooled `"rmstd"` of
#' [marginal_effects()] averages it), and `effect` does not apply.
#'
#' **Calibrated means.** With `baseline` the fit is calibrated as
#' [predict.mlumr_fit()] calibrates it, one baseline draw per posterior
#' draw, and the treatments are ranked within each joint draw on the
#' calibrated means, on the same stable scales. The result carries the
#' `calibration` attribute, and printing states the median shift. A
#' calibration moves every intercept by the same amount, so it cannot
#' change the ranks under the identity or log link, nor with shared slopes
#' and one unit per treatment; otherwise the ranks can reverse. A logit
#' treatment with one intercept 0 and one pooled from two equal arms at -2
#' and 2, with no covariate effect and pooled on the risk difference, ranks
#' below the pooled one at a shift of -2 and above it at a shift of 2.
#' Calibration needs `newdata`, and survival fits are not calibrated.
#'
#' **Imputed data.** The draws of the fits to each imputation are ranked
#' within each draw and stacked, as the other estimands of such a fit mix
#' them, and the summaries carry `between_var` and `between_share`.
#'
#' @return `posterior_ranks()`: with `summary = TRUE` an `mlumr_ranks` data
#'   frame, one row per quantity (`"rank"`, `"sucra"`), treatment and
#'   population, with `variable`, `quantity`, `treatment`, `population`,
#'   `study_effect` under hierarchical intercepts, `mean`, `sd` and one
#'   column per element of `probs`. With `summary = FALSE` a data frame of
#'   draws with columns `rank[treatment, population]` and
#'   `sucra[treatment, population]`.
#'
#'   `posterior_rank_probs()`: an `mlumr_rank_probs` data frame, one row per
#'   treatment and population, with columns `p_rank[1]` to `p_rank[K]`.
#'
#'   Both carry the attributes `lower_better`, `effect` (the scale the arms
#'   were averaged on, or `NULL`) and `weights` (the normalized pooling
#'   weights, or `NULL`), which print with the result.
#' @seealso [marginal_effects()] for the contrasts whose signs the ranks
#'   follow; [predict.mlumr_fit()] for the standardized means;
#'   [plot.mlumr_ranks()] for the rank and SUCRA plot and the rankogram.
#' @examples
#' \dontrun{
#' # Higher response is better: rank in study S1's population.
#' posterior_ranks(fit, lower_better = FALSE, population = "S1")
#' posterior_rank_probs(fit, lower_better = FALSE, population = "S1",
#'                      cumulative = TRUE)
#'
#' # Treatments in several studies: pool their arms on the log odds.
#' posterior_ranks(fit, lower_better = FALSE, population = "S1",
#'                 effect = "lor", weights = "n")
#'
#' # A two-treatment survival fit: restricted mean survival time.
#' posterior_ranks(fit_surv, lower_better = FALSE, type = "rmst")
#' }
#' @export
posterior_ranks <- function(object, lower_better, population = NULL,
                            newdata = NULL, effect = NULL, weights = NULL,
                            study_effect = NULL, seed = NULL, type = NULL,
                            times = NULL, summary = TRUE,
                            probs = c(0.025, 0.5, 0.975),
                            baseline = NULL, baseline_trt = NULL,
                            baseline_type = c("response", "link"),
                            cut = NULL, scores = NULL) {
  lower_better <- .validate_lower_better(
    if (!missing(lower_better)) lower_better
  )
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)
  cal <- .rank_calibration(object, newdata, baseline, baseline_trt,
                           if (!missing(baseline_type)) baseline_type, seed,
                           study_effect, probs, summary)
  if (!is.null(cal)) {
    object <- cal$object
    seed <- NULL
  }
  r <- .ranks_of(object, lower_better, population, newdata, effect, weights,
                 study_effect, seed, type, times, cut, scores)
  k <- length(attr(r, "treatments"))
  m <- as.matrix(r)
  sucra <- (k - m) / (k - 1)
  colnames(sucra) <- sub("^rank", "sucra", colnames(m))
  draws <- cbind(as.data.frame(m, optional = TRUE),
                 as.data.frame(sucra, optional = TRUE))
  keep <- c("lower_better", "effect", "weights", "imputation", "reading")
  for (nm in keep) attr(draws, nm) <- attr(r, nm)
  attr(draws, "calibration") <- cal$calibration
  if (!summary) return(draws)

  labels <- attr(r, "labels")
  labels <- data.frame(
    variable = names(draws),
    quantity = rep(c("rank", "sucra"), each = ncol(m)),
    rbind(labels, labels), stringsAsFactors = FALSE
  )
  imputation <- attr(r, "imputation")
  stats <- if (is.null(imputation)) {
    .summarize_draw_matrix(draws, probs)
  } else {
    .mi_mix_draws(split(draws, imputation), probs)
  }
  out <- .rank_result(cbind(labels, stats, row.names = NULL), "mlumr_ranks",
                      r)
  attr(out, "calibration") <- cal$calibration
  out
}

#' @rdname posterior_ranks
#' @export
posterior_rank_probs <- function(object, lower_better, population = NULL,
                                 newdata = NULL, effect = NULL,
                                 weights = NULL, study_effect = NULL,
                                 seed = NULL, type = NULL, times = NULL,
                                 cumulative = FALSE, baseline = NULL,
                                 baseline_trt = NULL,
                                 baseline_type = c("response", "link"),
                                 cut = NULL, scores = NULL) {
  lower_better <- .validate_lower_better(
    if (!missing(lower_better)) lower_better
  )
  cumulative <- .validate_flag(cumulative, "cumulative")
  cal <- .rank_calibration(object, newdata, baseline, baseline_trt,
                           if (!missing(baseline_type)) baseline_type, seed,
                           study_effect, c(0.025, 0.5, 0.975), TRUE)
  if (!is.null(cal)) {
    object <- cal$object
    seed <- NULL
  }
  r <- .ranks_of(object, lower_better, population, newdata, effect, weights,
                 study_effect, seed, type, times, cut, scores)
  .warn_dropped_draws(r)
  k <- length(attr(r, "treatments"))
  p <- vapply(seq_len(k), function(j) colMeans(r == j, na.rm = TRUE),
              numeric(ncol(r)))
  p <- matrix(p, ncol = k)
  if (cumulative) p <- t(apply(p, 1L, cumsum))
  colnames(p) <- sprintf("p_rank[%d]", seq_len(k))
  out <- cbind(attr(r, "labels"), as.data.frame(p, check.names = FALSE),
               row.names = NULL)
  out <- .rank_result(out, "mlumr_rank_probs", r)
  attr(out, "cumulative") <- cumulative
  attr(out, "calibration") <- cal$calibration
  out
}

#' Print ranks or rank probabilities with their direction and weights
#' @param x A `posterior_ranks()` or `posterior_rank_probs()` result.
#' @param ... Passed to the data frame method.
#' @return `x`, invisibly.
#' @method print mlumr_ranks
#' @export
#' @noRd
print.mlumr_ranks <- function(x, ...) {
  NextMethod()
  cat(sprintf(paste0(
    "\nRank 1 is the %s value in each draw; tied treatments share the ",
    "lowest rank they cover.\n"
  ), if (isTRUE(attr(x, "lower_better"))) "lowest" else "highest"))
  if (isTRUE(attr(x, "cumulative"))) {
    cat("Probabilities are cumulative: rank k or better.\n")
  }
  w <- attr(x, "weights")
  if (!is.null(w)) {
    cat(sprintf(paste0("\nPooling weights on the %s scale, normalized within ",
                       "each treatment:\n"), toupper(attr(x, "effect"))))
    print(w, row.names = FALSE)
  }
  .print_calibration(x)
  invisible(x)
}

#' @method print mlumr_rank_probs
#' @export
#' @noRd
print.mlumr_rank_probs <- print.mlumr_ranks

#' The calibrated fit to rank, or `NULL` without a baseline
#'
#' With `baseline` the seed is the seed of the baseline draws; without it
#' nothing is drawn, so ranks without a baseline are those of the
#' uncalibrated fit.
#' @return `NULL`, or the list of `.calibrate_object()`.
#' @noRd
.rank_calibration <- function(object, newdata, baseline, baseline_trt,
                              baseline_type, seed, study_effect, probs,
                              summary) {
  if (identical(object$family, "ordered") &&
        (!is.null(baseline) || !is.null(baseline_trt) ||
           !is.null(baseline_type))) {
    .refuse_ordered_baseline(sub("^.*::", "", deparse(sys.call(-1L)[[1L]])))
  }
  if (is.null(baseline)) {
    extra <- c(if (!is.null(baseline_trt)) "`baseline_trt`",
               if (!is.null(baseline_type)) "`baseline_type`")
    if (length(extra)) {
      stop(sprintf("%s %s with `baseline` only.",
                   paste(extra, collapse = " and "),
                   if (length(extra) > 1L) "apply" else "applies"),
           call. = FALSE)
    }
    return(NULL)
  }
  .calibrate_object(object, newdata,
                    .calibration_spec(baseline, baseline_trt, baseline_type,
                                      seed, study_effect),
                    probs, summary)
}

#' The direction of benefit, which has no default
#' @noRd
.validate_lower_better <- function(lower_better) {
  if (is.null(lower_better)) {
    stop("`lower_better` has no default: state whether a lower value of the ",
         "estimand is better (TRUE) or a higher one (FALSE). Whether an event ",
         "or a high outcome is good depends on the outcome, so the ranks ",
         "cannot choose.", call. = FALSE)
  }
  .validate_flag(lower_better, "lower_better")
}

#' Attach the class and settings of a ranks result
#' @noRd
.rank_result <- function(df, subclass, r) {
  .mlumr_result(df, subclass, lower_better = attr(r, "lower_better"),
                effect = attr(r, "effect"), weights = attr(r, "weights"),
                reading = attr(r, "reading"))
}

#' Rank of each column within each row: one plus the columns strictly lower
#'
#' Ties share the lowest rank they cover (`ties.method = "min"`); a row with
#' a missing value has no ranks.
#' @param s Numeric matrix, draws by treatments.
#' @return Integer matrix of the same shape.
#' @noRd
.rank_rows <- function(s) {
  r <- vapply(seq_len(ncol(s)), function(k) {
    1L + as.integer(rowSums(s < s[, k]))
  }, integer(nrow(s)))
  matrix(r, nrow = nrow(s))
}

#' Rank draws of a fit, or of the fits to its imputations stacked
#'
#' @return A data frame of integer ranks, one column per treatment and
#'   target named `rank[treatment, population]`, with the attributes
#'   `treatments`, `labels` (a data frame per column: `treatment`,
#'   `population`, and `study_effect` when there is one), `lower_better`,
#'   `effect`, `weights`, and `imputation` for an imputed fit.
#' @noRd
.ranks_of <- function(object, lower_better, population, newdata, effect,
                      weights, study_effect, seed, type, times, cut = NULL,
                      scores = NULL) {
  if (inherits(object, "mlumr_mi_fit")) {
    parts <- .mi_lapply(object$fits, function(f) {
      .ranks_of(f, lower_better, population, newdata, effect, weights,
                study_effect, seed, type, times, cut, scores)
    })
    first <- parts[[1L]]
    shape <- function(d) {
      a <- attributes(d)
      a[setdiff(names(a), "row.names")]
    }
    if (!all(vapply(parts, function(d) identical(shape(d), shape(first)),
                    logical(1)))) {
      stop("The imputations' fits give these ranks different treatments, ",
           "populations or weights, so their draws cannot be stacked.",
           call. = FALSE)
    }
    out <- do.call(rbind, parts)
    rownames(out) <- NULL
    for (nm in setdiff(names(shape(first)), "names")) {
      attr(out, nm) <- attr(first, nm)
    }
    attr(out, "imputation") <- rep(seq_along(parts),
                                   vapply(parts, nrow, numeric(1)))
    return(out)
  }
  if (!inherits(object, "mlumr_fit")) {
    stop("`object` must be an mlumr_fit object.", call. = FALSE)
  }
  ordered <- identical(object$family, "ordered")
  if (!ordered && (!is.null(cut) || !is.null(scores))) {
    stop("`cut` and `scores` apply to fits of ordered categorical outcomes.",
         call. = FALSE)
  }
  if (ordered && (!is.null(type) || !is.null(times))) {
    stop("`type` and `times` apply to survival fits; an ordered fit is ",
         "ranked on the exceedance at one cut (`cut`) or a mean score ",
         "(`scores`).", call. = FALSE)
  }
  scores <- if (ordered) {
    .ordered_rank_scores(object, population, newdata, effect, weights,
                         study_effect, seed, cut, scores)
  } else if (.is_network_data(object$data) &&
               identical(object$family, "survival")) {
    .network_survival_rank_scores(object, population, newdata, effect,
                                  weights, study_effect, seed, type, times)
  } else if (.is_network_data(object$data)) {
    if (!is.null(type) || !is.null(times)) {
      stop("`type` and `times` apply to survival fits; other fits are ranked ",
           "on the standardized mean outcome.", call. = FALSE)
    }
    .network_rank_scores(object, population, newdata, effect, weights,
                         study_effect, seed)
  } else {
    if (!is.null(effect) || !is.null(weights) || !is.null(study_effect) ||
          !is.null(seed)) {
      stop("`effect`, `weights`, `study_effect` and `seed` apply to fits of ",
           "data with more than two treatments or studies.", call. = FALSE)
    }
    .classic_rank_scores(object, population, newdata, type, times)
  }
  trt <- scores$treatments
  targets <- scores$targets
  ranks <- lapply(scores$values, function(s) {
    .rank_rows(if (lower_better) s else -s)
  })
  labels <- data.frame(treatment = rep(trt, length(targets)),
                       population = rep(targets, each = length(trt)),
                       stringsAsFactors = FALSE)
  if (!is.null(scores$study_effect)) {
    labels$study_effect <- scores$study_effect
  }
  out <- as.data.frame(do.call(cbind, ranks))
  names(out) <- sprintf("rank[%s, %s]", labels$treatment, labels$population)
  attr(out, "treatments") <- trt
  attr(out, "labels") <- labels
  attr(out, "lower_better") <- lower_better
  attr(out, "effect") <- scores$effect
  attr(out, "weights") <- scores$weights
  attr(out, "reading") <- scores$reading
  out
}

#' Treatment scores of a fit of the second shape, per draw and target
#'
#' Each treatment's score is `.network_score()` of its units, with the
#' weights of `.pool_weights()`: the treatment-level quantity of the pooled
#' contrasts of `marginal_effects()`.
#' @return A list: `values` (one draws-by-treatments matrix per target),
#'   `treatments`, `targets`, `study_effect`, `effect` and `weights` (the
#'   last two `NULL` when no treatment has several units).
#' @noRd
.network_rank_scores <- function(object, population, newdata, effect,
                                 weights, study_effect, seed) {
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  if (!is.null(seed) && !isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  targets <- .network_targets(object, population, !is.null(population),
                              newdata)
  units <- .network_units(object, study_effect)
  if (!is.null(weights) && anyNA(units$study)) {
    stop("`weights` pool the arms of each treatment's studies, but these ",
         "estimands have one value per treatment already.", call. = FALSE)
  }
  w <- .pool_weights(units, weights)
  pooled <- anyDuplicated(units$trt) > 0L
  scales <- setdiff(get_family_config(object$family)$effect_measures, "smd")
  if (!is.null(effect)) {
    effect <- .validate_choice(effect, scales, "effect")
  } else if (length(scales) == 1L || !pooled) {
    effect <- scales[[1L]]
  } else {
    stop(sprintf(paste0(
      "The arms of a treatment are averaged on an effect scale, and the ",
      "ranks can depend on which: give `effect` (one of %s), the scale of ",
      "the pooled contrasts of marginal_effects(pool = \"treatment\")."
    ), paste(sprintf("\"%s\"", scales), collapse = ", ")), call. = FALSE)
  }
  means <- .network_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026)
  trt <- object$data$treatments
  n <- nrow(object$draws)
  # With one unit per treatment every increasing `h` gives the same order, so
  # the units are scored on the family's first scale (log odds, the mean or
  # its log, the log rate), formed from the kept logs, on which two means that
  # round to the same probability or overflow to the same value still differ.
  score_on <- if (pooled) effect else scales[[1L]]
  values <- lapply(means, function(m) {
    matrix(vapply(trt$trt, function(k) {
      i <- which(units$trt == k)
      .network_score(m[i], w[i], score_on)
    }, numeric(n)), nrow = n)
  })
  list(values = values, treatments = as.character(trt$treatment),
       targets = targets$label, study_effect = study_effect,
       effect = if (pooled) effect,
       weights = if (pooled) {
         data.frame(treatment = units$treatment, study = units$study,
                    weight = w, stringsAsFactors = FALSE)
       })
}

#' Treatment scores of a two-treatment fit, per draw and target
#'
#' The per-draw values of `predict()`, on a scale that orders the treatments
#' as the standardized mean does and is formed from the stable logs the
#' program keeps: the marginal link (`type = "link"`), so two probabilities
#' that round to one, or two rates that overflow, still differ. For a
#' survival fit, minus the marginal cumulative hazard (`-log` of the marginal
#' survival, kept as a log) at one time, or the RMST.
#' @noRd
.classic_rank_scores <- function(object, population, newdata, type, times) {
  survival <- identical(object$family %||% "binomial", "survival")
  if (survival) {
    type <- .validate_choice(type %||% "survival", c("survival", "rmst"),
                             "type")
    if (type == "survival" && length(times) != 1L) {
      stop("Ranking on survival needs one time: give `times` a single value, ",
           "or rank on type = \"rmst\".", call. = FALSE)
    }
    # Matched to the fitted time once here, so the message or warning of the
    # match is given once however many populations are ranked.
    if (type == "survival") {
      times <- object$pred_times[.surv_time_selection(times,
                                                      object$pred_times)]
    }
  } else if (!is.null(type) || !is.null(times)) {
    stop("`type` and `times` apply to survival fits; other fits are ranked ",
         "on the standardized mean outcome.", call. = FALSE)
  }
  if (is.null(newdata)) {
    population <- .validate_choice(population %||% "both",
                                   c("both", "index", "comparator"),
                                   "population")
    .relaxed_index_note(object, population)
    pops <- if (population == "both") c("index", "comparator") else population
  } else {
    pops <- "target"
  }
  trt <- .treatment_labels(object$data)
  layout_error <- function(what) {
    stop(sprintf(paste0(
      "The draws of predict() for this fit are not in the layout ranks ",
      "read: expected %s. Nothing was ranked."
    ), what), call. = FALSE)
  }
  ptype <- if (!survival) "link" else if (type == "survival") "cumhaz" else
    type
  values <- lapply(pops, function(p) {
    d <- predict.mlumr_fit(object,
                           population = if (p == "target") "both" else p,
                           newdata = newdata, type = ptype, times = times,
                           summary = FALSE)
    if (!survival) {
      if (ncol(d) != 2L) {
        layout_error(paste("two columns, the index treatment's then the",
                           "comparator's"))
      }
      return(unname(as.matrix(d)))
    }
    # One draw column, stacked by treatment in index, comparator order.
    value <- setdiff(names(d), c("treatment", "population", "horizon"))
    if (length(value) != 1L) {
      layout_error("one value column besides the labels")
    }
    n <- nrow(d) %/% 2L
    if (!identical(as.character(d$treatment), rep(trt, each = n)) ||
          nrow(d) != 2L * n) {
      layout_error("the index treatment's draws, then the comparator's")
    }
    v <- d[[value]]
    matrix(if (ptype == "cumhaz") -v else v, ncol = 2L)
  })
  label <- c(index = "Index", comparator = "Comparator", target = "Target")
  list(values = values, treatments = trt, targets = unname(label[pops]),
       reading = if (survival) {
         .rank_reading(type, times, object$stan_data$rmst_grid_times)
       })
}

#' What a survival rank is read at, in words
#' @param times The fitted time a survival rank is read at.
#' @noRd
.rank_reading <- function(type, times, rmst_grid) {
  if (type == "survival") {
    return(sprintf("survival at t = %s", format(times, digits = 4L)))
  }
  # A fit that stores no RMST grid names no horizon rather than a false one.
  if (!length(rmst_grid)) return("RMST")
  sprintf("RMST to tau = %s", format(max(rmst_grid), digits = 4L))
}
