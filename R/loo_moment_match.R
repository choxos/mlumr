# Moment matching for calculate_loo()
#
# A held-out unit with a high Pareto k has its posterior draws moved toward
# the posterior without it (`.loo_mm_unit()`, implicitly adaptive importance
# sampling), which needs the draws, their transform to the unconstrained
# space, the log posterior density there, and the unit's log likelihood at
# the stored and at the moved draws. These are written once, on the Stan
# program the package installs (`stanmodels`), bound to the fit's stored
# data without sampling. The draws stored on the fit are the program's
# constrained parameters, so the same route serves fits made with either
# engine and fits read back from disk, whose rstan model instance is gone.
# The log likelihood at moved draws is the program's own generated
# quantities (`log_lik_ipd`, `log_lik_agd`), never a likelihood written in R.
# The matching loop is the package's own; of loo it uses `psis()` and
# `relative_eff()`, whose results do not depend on the loo version.

#' Settings of `moment_match`
#'
#' @param moment_match `FALSE`, `TRUE`, or a list of settings, which means
#'   `TRUE` with them.
#' @return `NULL` when moment matching is not asked for, otherwise a list
#'   with any of `k_threshold`, `max_iters`, `split`, `cov`, `refit`,
#'   `refit_chains`, `refit_iter`, `refit_seed` and `refit_adapt_delta`.
#' @noRd
.moment_match_settings <- function(moment_match) {
  if (isFALSE(moment_match)) return(NULL)
  if (isTRUE(moment_match)) return(list())
  allowed <- c("k_threshold", "max_iters", "split", "cov", "refit",
               "refit_chains", "refit_iter", "refit_seed", "refit_adapt_delta")
  nms <- names(moment_match)
  unnamed <- length(moment_match) &&
    (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms))
  if (!is.list(moment_match) || unnamed) {
    stop("`moment_match` must be TRUE, FALSE, or a named list of settings ",
         "(", paste(allowed, collapse = ", "), ").", call. = FALSE)
  }
  bad <- setdiff(names(moment_match), allowed)
  if (length(bad)) {
    stop("`moment_match` has unknown setting(s) ", paste(bad, collapse = ", "),
         "; the settings are ", paste(allowed, collapse = ", "), ".",
         call. = FALSE)
  }
  s <- moment_match
  number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  whole <- function(x, low) number(x) && x >= low && x == round(x)
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is.null(s$k_threshold) && !number(s$k_threshold)) {
    stop("`moment_match$k_threshold` must be one finite number.", call. = FALSE)
  }
  if (!is.null(s$max_iters) && !whole(s$max_iters, 1)) {
    stop("`moment_match$max_iters` must be one whole number of at least 1.",
         call. = FALSE)
  }
  for (nm in c("split", "cov")) {
    if (!is.null(s[[nm]]) && !flag(s[[nm]])) {
      stop(sprintf("`moment_match$%s` must be TRUE or FALSE.", nm),
           call. = FALSE)
    }
  }
  r <- s[["refit"]]
  if (!is.null(r) && !((is.character(r) && length(r) == 1L &&
                          r %in% c("none", "flagged")) ||
                         (is.numeric(r) && length(r) >= 1L && all(is.finite(r)) &&
                            all(r >= 1) && all(r == round(r)) && !anyDuplicated(r)))) {
    stop("`moment_match$refit` must be \"none\", \"flagged\", or the numbers ",
         "of distinct units.", call. = FALSE)
  }
  if (!is.null(s$refit_chains) && !whole(s$refit_chains, 2)) {
    stop("`moment_match$refit_chains` must be one whole number of at least 2.",
         call. = FALSE)
  }
  if (!is.null(s$refit_iter) && !whole(s$refit_iter, 200)) {
    stop("`moment_match$refit_iter` must be one whole number of at least 200.",
         call. = FALSE)
  }
  ad <- s[["refit_adapt_delta"]]
  if (!is.null(ad) && !(number(ad) && ad > 0 && ad < 1)) {
    stop("`moment_match$refit_adapt_delta` must be one number between 0 and 1.",
         call. = FALSE)
  }
  if (!is.null(s$refit_seed) && !whole(s$refit_seed, 1)) {
    stop("`moment_match$refit_seed` must be one whole number of at least 1.",
         call. = FALSE)
  }
  s
}


#' PSIS-LOO with moment matching of the units above the Pareto k threshold
#'
#' The ordinary PSIS-LOO of `calculate_loo()` first, on the same unit
#' matrix; then, when some unit's Pareto k is above the threshold, those
#' units are matched by `.loo_mm_run()`, with the functions built on the
#' fit's own program by `.loo_mm_stan_engine()`.
#' @param object An `mlumr_fit` object, already past the refusals of
#'   `calculate_loo()`.
#' @param unit The resolved pointwise unit.
#' @param settings From `.moment_match_settings()`.
#' @param ... Passed to [loo::loo()]; an importance sampling method other
#'   than PSIS and `save_psis = TRUE` are refused, since the matched units
#'   are weighted by PSIS and their weights belong to moved draws that are
#'   not returned.
#' @return A `psis_loo` object.
#' @noRd
.loo_moment_match <- function(object, unit, settings, ...,
                              improper = integer(0)) {
  dots <- list(...)
  if (!is.null(dots$is_method) && !identical(dots$is_method, "psis")) {
    .loo_mm_refuse(sprintf(paste0(
      "it weights the matched units by Pareto smoothed importance sampling, ",
      "and is_method = \"%s\" was given. Leave is_method out, or use ",
      "moment_match = FALSE."
    ), paste(dots$is_method, collapse = ", ")))
  }
  if (isTRUE(dots$save_psis)) {
    .loo_mm_refuse(paste0(
      "the weights of a matched unit belong to moved draws that are not ",
      "returned, so save_psis = TRUE would return weights that fit no stored ",
      "draws. Leave save_psis out, or use moment_match = FALSE."
    ))
  }
  log_lik <- .log_lik_by_unit(object, unit)
  chain_id <- .chain_id(object)
  r_eff <- .relative_eff_from_log_lik(log_lik, chain_id)
  loo0 <- loo::loo(log_lik, r_eff = r_eff, ...)
  threshold <- settings$k_threshold %||% min(1 - 1 / log10(nrow(log_lik)), 0.5)
  high <- which(loo0$diagnostics$pareto_k > threshold)
  named <- if (is.numeric(settings[["refit"]])) as.integer(settings[["refit"]]) else integer(0)
  if (any(named > ncol(log_lik))) {
    stop(sprintf(paste0(
      "`moment_match$refit` names unit(s) %s, but under unit = \"%s\" the ",
      "fit has %d unit(s)."
    ), paste(named[named > ncol(log_lik)], collapse = ", "), unit,
    ncol(log_lik)), call. = FALSE)
  }
  units <- .log_lik_units(object, unit)
  # A unit without which the posterior is improper has no score to improve,
  # neither by moved draws nor by a refit.
  high <- setdiff(high, improper)
  named <- setdiff(named, improper)
  # Units whose likelihood can be zero are never importance sampled: they
  # are scored by a refit without them.
  zero <- setdiff(.zero_support_units(object, units$groups), improper)
  if (!length(high) && !length(named) && !length(zero)) {
    message(sprintf(paste0(
      "Moment matching: no %sunit has a Pareto k above %s, so the PSIS-LOO ",
      "result is returned as it is."
    ), if (length(improper)) "other " else "", format(signif(threshold, 3))))
    return(loo0)
  }
  engine <- .loo_mm_stan_engine(object, units$log_lik)
  engine$chain_id <- chain_id
  integrated <- identical(unit, "study") && .integrates_study(object)
  engine$coords <- .loo_mm_coords(object, engine$model, integrated)
  # log_lik is units$log_lik with each unit's columns summed, so r_eff[i] is
  # the relative efficiency of the terms unit i is matched on.
  groups <- units$groups
  if (integrated) {
    # Each study is matched on its integrated term, which the engine's
    # program gives at moved draws by the same quadrature.
    model <- engine$model
    engine$ll <- log_lik
    engine$ll_conditional <- units$log_lik
    engine$log_lik <- function(u) .study_integrated(model, object, u)
    groups <- as.list(seq_len(ncol(log_lik)))
  }
  # Units named for a refit are matched too, so that their chains start
  # from moved draws.
  matched <- setdiff(union(high, named), zero)
  out <- if (length(matched)) {
    .loo_mm_run(loo0, engine, groups, r_eff, settings, threshold,
                also = setdiff(named, zero), skip = union(zero, improper))
  } else {
    loo0
  }
  maps <- attr(out, "mm_maps")
  attr(out, "mm_maps") <- NULL
  if (length(zero)) {
    out$moment_match <- .loo_mm_zero_rows(out$moment_match, zero,
                                          loo0$diagnostics$pareto_k[zero])
  }
  view <- .tieagg_diagnostic_view(object)
  n_ipd <- length(.ordered_log_lik_columns(view$draws, "ipd"))
  labels <- .loo_unit_labels(view, unit, units$groups, n_ipd,
                             ncol(units$log_lik) - n_ipd)
  sole <- .loo_sole_informers(object, units$groups, integrated)
  out$moment_match <- .loo_mm_frame(out$moment_match, labels, sole, threshold)
  out$moment_match$status[out$moment_match$unit %in% zero] <- "zero support"
  refit <- .loo_refit_which(settings[["refit"]], out$moment_match)
  refit <- sort(union(setdiff(refit, improper), zero))
  if (length(refit)) {
    out <- .loo_refit_units(object, out, engine, units$groups, maps, refit,
                            integrated, settings, labels)
  }
  .loo_refuse_unrefitted_zero(out, zero, labels)
  .loo_mm_finish(out, loo0, threshold, labels, sole, settings,
                 hierarchical = isTRUE(as.logical(object$stan_data$hierarchical)) &&
                   !integrated)
}


#' The `moment_match` data frame in its reported order
#'
#' Adds each matched unit's `label`, `sole_informer` (the blocks it alone
#' informs) and `status`, the qualifier every matched unit carries, from the
#' first that applies: `"sole informer"` (it alone informs a parameter),
#' `"high k"` (its k after matching is above the threshold), `"matched"`.
#' A refit (`.loo_refit_units()`) sets `"refitted"`.
#' @noRd
.loo_mm_frame <- function(mm, labels, sole, threshold) {
  mm$label <- labels[mm$unit]
  mm$sole_informer <- vapply(sole[mm$unit], paste, character(1),
                             collapse = "; ")
  mm$status <- ifelse(nzchar(mm$sole_informer), "sole informer",
                      ifelse(mm$k > threshold, "high k", "matched"))
  first <- c("unit", "label", "status", "k_before", "k", "k_moved", "k_split",
             "k_split_best", "split_used", "stop", "steps", "failed_candidates",
             "n_eff", "n_eff_numerator", "mcse_delta", "sole_informer")
  mm[, c(first, setdiff(names(mm), first)), drop = FALSE]
}


#' Class, note and message of a matched result
#' @noRd
.loo_mm_finish <- function(out, loo0, threshold, labels, sole, settings,
                           hierarchical = FALSE) {
  mm <- out$moment_match
  # The split is formed only after a kept step; one that was asked for and
  # not used failed.
  failed <- mm$unit[(settings$split %||% TRUE) & nzchar(mm$steps) & !mm$split_used]
  flagged <- mm$unit[mm$status == "sole informer"]
  sole_note <- .loo_sole_note(labels, sole, flagged, hierarchical = hierarchical)
  note <- .loo_mm_note(mm, sole_note)
  attr(out, "moment_match_note") <- note
  class(out) <- c("mlumr_psis_loo", setdiff(class(out), "mlumr_psis_loo"))
  .loo_mm_report(loo0, out, threshold, labels, failed,
                 paste(c(.loo_refit_sentence(out$refit), note), collapse = " "))
  out
}


#' What the message says about the refitted units
#' @noRd
.loo_refit_sentence <- function(refit) {
  if (is.null(refit) || !nrow(refit)) return(character(0))
  done <- refit$result == "refitted"
  out <- character(0)
  if (any(done)) {
    out <- sprintf(paste0(
      "Refitted without the unit, by sampling the posterior without it: %s; ",
      "their estimates and Monte Carlo SEs replace the matched ones (details ",
      "in $refit)."
    ), paste(sprintf("%s (%s)", refit$label[done],
                     ifelse(refit$method[done] == "mean", "plain mean", "bridge")),
             collapse = "; "))
  }
  if (any(!done)) {
    out <- c(out, sprintf(paste0(
      "Not refitted, so their matched estimates stand: %s."
    ), paste(sprintf("%s (%s)", refit$label[!done],
                     sub("^not refitted: ", "", refit$result[!done])),
             collapse = "; ")))
  }
  paste(out, collapse = " ")
}


#' What the Pareto k after matching does and does not show
#' @noRd
.loo_mm_k_caveat <- function() {
  paste0(
    "A Pareto k at or below the threshold after matching shows that the ",
    "weights of the moved draws have a tail that can be smoothed; it does ",
    "not show that those draws cover the posterior without the unit, so the ",
    "estimate of a unit whose removal moves the posterior far can be off, ",
    "usually too high, with a low k. Where a matched unit could change a ",
    "conclusion, refit without it (moment_match = list(refit = \"flagged\") ",
    "or its number), which samples that posterior directly."
  )
}


#' The note a matched result carries and prints
#'
#' The count of matched units by status, what their k does and does not
#' show, and the note on units that alone inform a parameter.
#' @noRd
.loo_mm_note <- function(mm, sole_note = "") {
  order <- c("matched", "high k", "sole informer", "refitted")
  tab <- table(factor(mm$status, levels = order))
  tab <- tab[tab > 0L]
  counts <- paste(sprintf("%d %s", as.integer(tab), names(tab)), collapse = ", ")
  out <- sprintf(paste0(
    "Moment matching qualifies each matched unit in moment_match$status ",
    "(%s). %s"
  ), counts, .loo_mm_k_caveat())
  if (nzchar(sole_note)) out <- paste(out, sole_note)
  out
}


#' The note on matched units that alone inform a parameter
#'
#' @param sole From `.loo_sole_informers()`.
#' @param flagged The matched units that are sole informers.
#' @param hierarchical Whether the study unit with integrated intercepts is
#'   a remedy (hierarchical intercepts, another unit).
#' @return One string, empty when no unit is flagged.
#' @noRd
.loo_sole_note <- function(labels, sole, flagged, hierarchical = FALSE) {
  if (!length(flagged)) return("")
  named <- vapply(flagged, function(i) {
    sprintf("%s (%s)", labels[i], paste(sole[[i]], collapse = "; "))
  }, character(1))
  if (length(named) > 10L) {
    named <- c(named[1:10], sprintf("and %d more", length(flagged) - 10L))
  }
  study_effect <- any(grepl("^the study effect of",
                            unlist(sole[flagged])))
  sprintf(paste0(
    "Matched unit(s) that alone inform a parameter: %s. Held out, that ",
    "parameter's leave-one-out posterior is its prior given the others, ",
    "which the moved draws, taken from the full posterior, do not reach; ",
    "their Pareto k cannot see this and does not verify their estimates, ",
    "whatever its value (in simulated fits such estimates were too high). ",
    "A refit without each of them estimates its leave-one-out density ",
    "directly%s."
  ), paste(named, collapse = "; "),
  if (hierarchical && study_effect) {
    paste0("; under hierarchical intercepts, unit = \"study\" integrates ",
           "each study's intercepts over the between-study distribution, and ",
           "refuses, naming the study, an integral its quadrature check ",
           "cannot confirm")
  } else {
    ""
  })
}


#' Print a PSIS-LOO object with its note on moment matching
#'
#' The object `calculate_loo()` returns when moment matching ran on some
#' unit: loo's print, then the note (`.loo_mm_note()`): the statuses of the
#' matched units, what their Pareto k does and does not show, and the units
#' that alone inform a parameter.
#' @param x An `mlumr_psis_loo` object.
#' @param ... Passed to loo's print method.
#' @return `x`, invisibly.
#' @export
#' @noRd
print.mlumr_psis_loo <- function(x, ...) {
  NextMethod()
  note <- attr(x, "moment_match_note")
  if (length(note) == 1L && nzchar(note)) {
    cat("\n", paste(strwrap(note), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}


#' Say how many units were above the threshold before and after matching
#'
#' Then the units still above it, the units whose split failed or ended
#' with a higher k than an earlier split, and the note.
#' @noRd
.loo_mm_report <- function(before, after, threshold, labels, failed = integer(0),
                           note = "") {
  k0 <- before$diagnostics$pareto_k
  k1 <- after$diagnostics$pareto_k
  thr <- format(signif(threshold, 3))
  mm <- after$moment_match
  still <- intersect(which(k1 > threshold), mm$unit)
  named <- function(i) {
    shown <- labels[i]
    if (length(shown) > 10L) {
      shown <- c(shown[1:10], sprintf("and %d more", length(i) - 10L))
    }
    paste(shown, collapse = "; ")
  }
  msg <- sprintf(paste0(
    "Moment matching: %d of %d unit(s) had a Pareto k above %s before ",
    "matching and %d after."
  ), sum(k0 > threshold), length(k0), thr, sum(k1 > threshold))
  if (length(still)) {
    msg <- paste0(msg, sprintf(paste0(
      " Still above %s after matching: %s. Their estimates rest on ",
      "importance weights with a Pareto k above the threshold."
    ), thr, named(still)))
  }
  if (length(failed)) {
    msg <- paste0(msg, sprintf(paste0(
      " The split estimate failed for %s, whose estimates use the moved ",
      "draws alone."
    ), named(failed)))
  }
  worse <- mm$unit[mm$split_used & is.finite(mm$k_split_best) &
                     mm$k_split > mm$k_split_best]
  if (length(worse)) {
    msg <- paste0(msg, sprintf(paste0(
      " The split weights of %s ended with a higher Pareto k than an ",
      "earlier split of the same unit (moment_match$k_split_best)."
    ), named(worse)))
  }
  if (nzchar(note)) msg <- paste(msg, note)
  message(msg)
  invisible()
}


#' Match the draws of each unit above the threshold
#'
#' The engine is a list: `draws`, the constrained parameter draws (one row
#' per draw, in the order of the stored log likelihood); `unconstrain`,
#' `log_prob` and `log_lik`, functions of a draw matrix or an unconstrained
#' matrix (`log_prob` with the log Jacobian of the constraining transform, as
#' the density of the unconstrained draws); and `ll`, the stored pointwise
#' log likelihood, one column per observation. A unit's term is the sum of
#' its columns, `groups[[i]]`. Each unit above the threshold is matched by
#' `.loo_mm_unit()`; its row of the pointwise table, its Pareto k and its
#' effective size are replaced, and the totals are recomputed.
#' @param r_eff The relative efficiency of each unit, as given to the PSIS
#'   of `loo0`.
#' @return The updated `psis_loo` object, with a data frame
#'   `moment_match` of the matched units' diagnostics.
#' @noRd
.loo_mm_run <- function(loo0, engine, groups, r_eff, settings, threshold,
                        also = integer(0), skip = integer(0)) {
  moved <- setdiff(sort(union(which(loo0$diagnostics$pareto_k > threshold), also)),
                   skip)
  upars <- engine$unconstrain(engine$draws)
  lp0 <- engine$lp %||% engine$log_prob(upars)
  coords <- engine$coords %||% .loo_mm_plain_coords(upars, engine$draws)
  out <- loo0
  pw <- out$pointwise
  rows <- vector("list", length(moved))
  blocks <- vector("list", length(moved))
  maps <- list()
  for (j in seq_along(moved)) {
    i <- moved[j]
    g <- groups[[i]]
    ll0 <- rowSums(engine$ll[, g, drop = FALSE])
    m <- .loo_mm_unit(upars, lp0, ll0, engine$log_prob,
                      function(u) rowSums(engine$log_lik(u)[, g, drop = FALSE]),
                      r_eff[i], threshold, settings, chain_id = engine$chain_id,
                      readout = coords$readout)
    pw[i, "elpd_loo"] <- m$elpd
    pw[i, "p_loo"] <- .log_sum_exp(ll0) - log(length(ll0)) - m$elpd
    pw[i, "looic"] <- -2 * m$elpd
    # The delta-method SE understated the error of matched estimates, so
    # the table does not report one.
    pw[i, "mcse_elpd_loo"] <- NA_real_
    out$diagnostics$pareto_k[i] <- m$k
    out$diagnostics$n_eff[i] <- m$n_eff
    # loo's pointwise copy of the k, which pareto_k_influence_values() reads.
    if ("influence_pareto_k" %in% colnames(pw)) pw[i, "influence_pareto_k"] <- m$k
    maps[[as.character(i)]] <- m$map
    by_block <- .loo_mm_block_summary(m$indicators, coords)
    blocks[[j]] <- cbind(data.frame(unit = rep(i, nrow(by_block))), by_block)
    rows[[j]] <- cbind(
      data.frame(unit = i, k_before = loo0$diagnostics$pareto_k[i],
                 k = m$k, k_moved = m$k_move, k_split = m$k_split,
                 k_split_best = m$k_split_best, split_used = m$split_used,
                 stop = m$stop, steps = m$steps,
                 failed_candidates = m$failed, n_eff = m$n_eff,
                 n_eff_numerator = m$n_eff_num, mcse_delta = m$mcse),
      .loo_mm_unit_maxima(by_block)
    )
  }
  out$pointwise <- pw
  out <- .loo_mm_totals(out)
  out$moment_match <- do.call(rbind, rows)
  out$moment_match_blocks <- do.call(rbind, blocks)
  attr(out, "mm_maps") <- maps
  out
}


#' Recompute the totals of a `psis_loo` object from its pointwise table
#' @noRd
.loo_mm_totals <- function(out) {
  pw <- out$pointwise
  cols <- setdiff(colnames(pw), c("mcse_elpd_loo", "influence_pareto_k"))
  est <- cbind(Estimate = colSums(pw[, cols, drop = FALSE]),
               SE = sqrt(nrow(pw) * apply(pw[, cols, drop = FALSE], 2L,
                                          stats::var)))
  rownames(est) <- cols
  out$estimates <- est
  out$elpd_loo <- est["elpd_loo", "Estimate"]
  out$p_loo <- est["p_loo", "Estimate"]
  out$looic <- est["looic", "Estimate"]
  out$se_elpd_loo <- est["elpd_loo", "SE"]
  out$se_p_loo <- est["p_loo", "SE"]
  out$se_looic <- est["looic", "SE"]
  out
}


#' Moment matching of one unit
#'
#' Implicitly adaptive importance sampling (Paananen, Piironen, Buerkner and
#' Vehtari 2021) in the unconstrained space. With `f` the full posterior
#' (`log_prob`) and `L` the unit's likelihood, the target is the posterior
#' without the unit, proportional to `f / L`. The draws `u` of `f` are moved
#' by one affine map `T(u) = A u + b`, built from kept steps: each step maps
#' the current draws `x` to `M (x - xbar) + xw`, with `xw` their mean under
#' the current importance weights and `M` the identity (shift), the ratio of
#' weighted to unweighted standard deviations (scale) or the map of the
#' unweighted onto the weighted covariance (covariance), and is composed
#' into the map in the order kept. The importance ratio of a moved draw is
#' `f(T(u)) |det A| / (L(T(u)) f(u))`. A step is kept only if the Pareto k
#' of the ratios falls; after a kept step the shift is tried first again. A
#' candidate step whose map cannot be built (a covariance without a Cholesky
#' factor) or whose ratios cannot all be evaluated (`log_prob` or `log_lik`
#' not a number at some moved draw) is a failed candidate: it is counted and
#' not kept, and is never read as a weight of zero.
#'
#' With `split`, the estimate reads the first half of each chain's draws
#' moved and the others as they are (`.loo_mm_split_rows()`), under the
#' proposal `(1 - a) f + a g`, with `a` the share of moved draws and
#' `g(v) = f(T^{-1}(v)) / |det A|` the density of moved draws. Once the k of
#' the moved draws is at or below the threshold the split weights are
#' formed; while their k is above it, further steps are tried as before
#' (kept when the k of the moved draws falls) and the split is formed again
#' after each kept step. Matching stops when the k of the weights the
#' estimate would use is at or below the threshold ("threshold reached"),
#' when no candidate lowers the k ("no step accepted", or "numerical
#' failure" when every candidate of the round failed), or after `max_iters`
#' kept steps ("iteration cap"). The estimate is the log of the
#' self-normalized mean of `L` under the smoothed weights; its Monte Carlo SE
#' by the delta method, from the weights and the likelihood at the same
#' draws, is returned for the diagnostics only: on the studied fits it
#' described the error only when the k of the weights was at most 0.5. Every
#' `psis()` call and the SE use `r_eff`, the relative efficiency of the
#' unit's stored terms; the moved and split samples have their own, which
#' are not estimated, a known deviation. If the split fails (an error, or a
#' k that is not finite), the estimate is the one of the moved draws alone.
#' Of loo only `psis()` is used here.
#'
#' Before the weights and the moved draws are discarded, the indicators of
#' `.loo_mm_indicators()` are computed on them (no further evaluation).
#' @param upars Unconstrained draws, one row each.
#' @param lp0,ll0 `log_prob` and the unit's log likelihood at `upars`.
#' @param log_prob,log_lik Functions of an unconstrained matrix.
#' @param r_eff The unit's relative efficiency.
#' @param threshold Pareto k threshold.
#' @param settings From `.moment_match_settings()`.
#' @param chain_id The chain of each row of `upars`; `NULL` for one chain.
#' @param readout A matrix taking the unconstrained coordinates to those the
#'   indicators are reported on (`.loo_mm_coords()`); `NULL` for the
#'   identity.
#' @return A list: `elpd`, `mcse`, `k` (of the weights of the estimate),
#'   `k_move` (of the last kept move of all draws), `k_split` (of the last
#'   split formed, `NA` when none was), `k_split_best` (the lowest k of the
#'   split weights formed on the way), `split_used`, `stop`, `failed` (the
#'   failed candidates), `n_eff` and `n_eff_num` (of the weights, and of the
#'   weights times the likelihood), `steps`, `map` and `indicators`.
#' @noRd
.loo_mm_unit <- function(upars, lp0, ll0, log_prob, log_lik, r_eff,
                         threshold, settings, chain_id = NULL, readout = NULL) {
  # The terms are shifted by their largest stored value before they are
  # exponentiated; the shift is added back to the estimate.
  top <- max(ll0)
  ll_shifted <- function(u) log_lik(u) - top
  d <- ncol(upars)
  types <- c("shift", "scale",
             if ((settings$cov %||% TRUE) && nrow(upars) >= 10L * d) "cov")
  map <- list(A = diag(d), b = rep(0, d), logdet = 0)
  cur <- c(.loo_mm_psis(-(ll0 - top), r_eff), list(ll = ll0 - top))
  steps <- character(0)
  split <- settings$split %||% TRUE
  if (length(chain_id) != nrow(upars)) chain_id <- rep(1L, nrow(upars))
  moved <- .loo_mm_split_rows(chain_id)
  failed <- 0L
  split_k <- numeric(0)
  split_at <- function() {
    tryCatch({
      s <- .loo_mm_split_ratios(upars, map, moved, log_prob, ll_shifted)
      c(.loo_mm_psis(s$lr, r_eff), list(ll = s$ll, v = s$v))
    }, error = function(e) NULL)
  }
  sp <- NULL
  formed <- FALSE
  stop_reason <- "threshold reached"
  repeat {
    if (cur$k <= threshold) {
      if (!split || !length(steps)) break
      sp <- split_at()
      formed <- TRUE
      if (!is.null(sp) && is.finite(sp$k)) split_k <- c(split_k, sp$k)
      if (is.null(sp) || !is.finite(sp$k) || sp$k <= threshold) break
    }
    if (length(steps) >= (settings$max_iters %||% 30L)) {
      stop_reason <- "iteration cap"
      break
    }
    x <- .loo_mm_affine(upars, map)
    kept <- FALSE
    evaluated <- 0L
    for (type in types) {
      # Building the step's map is part of the candidate: a covariance
      # without a Cholesky factor fails this candidate only.
      cand <- tryCatch({
        cand_map <- .loo_mm_compose(map, .loo_mm_step(type, x, exp(cur$lw)))
        x_new <- .loo_mm_affine(upars, cand_map)
        ll_new <- ll_shifted(x_new)
        c(.loo_mm_psis(log_prob(x_new) + cand_map$logdet - ll_new - lp0, r_eff),
          list(ll = ll_new, map = cand_map))
      }, error = function(e) NULL)
      if (is.null(cand) || !is.finite(cand$k)) {
        failed <- failed + 1L
        next
      }
      evaluated <- evaluated + 1L
      if (cand$k < cur$k) {
        map <- cand$map
        cur <- cand[c("lw", "k", "ll")]
        steps <- c(steps, type)
        kept <- TRUE
        formed <- FALSE
        break
      }
    }
    if (!kept) {
      stop_reason <- if (evaluated) "no step accepted" else "numerical failure"
      break
    }
  }
  x <- .loo_mm_affine(upars, map)
  fin <- c(cur, list(v = x))
  split_used <- FALSE
  if (split && length(steps)) {
    if (!formed) {
      sp <- split_at()
      if (!is.null(sp) && is.finite(sp$k)) split_k <- c(split_k, sp$k)
    }
    if (!is.null(sp) && is.finite(sp$k)) {
      fin <- sp
      split_used <- TRUE
    }
  }
  elpd <- .log_sum_exp(fin$ll + fin$lw)
  w <- exp(fin$lw)
  wl <- exp(fin$ll + fin$lw - elpd)
  list(elpd = elpd + top, k = fin$k, k_move = cur$k,
       k_split = if (length(split_k)) split_k[length(split_k)] else NA_real_,
       k_split_best = if (length(split_k)) min(split_k) else NA_real_,
       split_used = split_used, stop = stop_reason, failed = failed,
       n_eff = r_eff / sum(w^2), n_eff_num = r_eff / sum(wl^2),
       mcse = sqrt(sum(w^2 * (exp(fin$ll - elpd) - 1)^2) / r_eff),
       steps = paste(steps, collapse = ", "), map = map,
       indicators = .loo_mm_indicators(upars, x, fin$v, w, readout))
}


#' The rows of the stored draws that the split moves
#'
#' The first half of each chain's draws, in their stored order, so that
#' every chain contributes moved and unmoved draws alike whatever the order
#' the draws are stored in (a chain of odd length moves one draw fewer than
#' it keeps).
#' @param chain_id The chain of each stored draw.
#' @return The row numbers, increasing.
#' @noRd
.loo_mm_split_rows <- function(chain_id) {
  rows <- split(seq_along(chain_id), factor(chain_id, levels = unique(chain_id)))
  sort(unlist(lapply(rows, function(r) r[seq_len(length(r) %/% 2L)]),
              use.names = FALSE))
}


#' Indicators of how far a unit's draws were moved, and how far their
#' weighted estimation sample still is from the moved draws
#'
#' On the coordinates `readout %*% u` (the unconstrained coordinates, with
#' the QR rotation undone where the fit has one), with `u` the stored draws,
#' `x = T(u)` all draws moved by the final map, `v` the sample the estimate
#' reads (the split draws, or `x`) and `w` its normalized weights:
#' displacement `shift = (mean(x) - mean(u)) / sd(u)` and `log_scale =
#' log(sd(x) / sd(u))`; residual discrepancy `resid_mean = (sum(w v) -
#' mean(x)) / sd(x)` and `resid_log_sd = log(sd_w(v) / sd(x))`, with
#' `sd_w` the weighted SD. No evaluation of the program.
#' @return A data frame, one row per coordinate.
#' @noRd
.loo_mm_indicators <- function(u, x, v, w, readout = NULL) {
  if (!is.null(readout)) {
    u <- u %*% t(readout)
    x <- x %*% t(readout)
    v <- v %*% t(readout)
  }
  sd_of <- function(z) sqrt(colMeans(sweep(z, 2L, colMeans(z))^2))
  s0 <- sd_of(u)
  sx <- sd_of(x)
  mw <- colSums(w * v)
  sw <- sqrt(colSums(w * sweep(v, 2L, mw)^2))
  data.frame(shift = (colMeans(x) - colMeans(u)) / s0,
             log_scale = log(sx / s0),
             resid_mean = (mw - colMeans(x)) / sx,
             resid_log_sd = log(sw / sx))
}


#' Coordinates of the indicators when the engine gives none
#'
#' The unconstrained coordinates as they are, each its own block, named by
#' the draw columns when the transform keeps one coordinate per column.
#' @noRd
.loo_mm_plain_coords <- function(upars, draws) {
  nm <- colnames(draws)
  if (length(nm) != ncol(upars)) nm <- sprintf("coordinate %d", seq_len(ncol(upars)))
  list(readout = NULL, names = nm,
       blocks = lapply(seq_along(nm), function(j) list(label = nm[j], coords = j)))
}


#' The indicators of a unit by parameter block
#'
#' For each block, the signed value of largest absolute size of each
#' indicator over the block's coordinates, and the coordinate that attains
#' it.
#' @param ind From `.loo_mm_indicators()`.
#' @param coords The engine's coordinates: `names` and `blocks`, each block
#'   a list of `label` and `coords`.
#' @return A data frame, one row per block.
#' @noRd
.loo_mm_block_summary <- function(ind, coords) {
  rows <- lapply(coords$blocks, function(b) {
    one <- lapply(names(ind), function(nm) {
      vals <- ind[[nm]][b$coords]
      j <- if (all(is.na(vals))) 1L else which.max(abs(vals))
      stats::setNames(list(vals[j], coords$names[b$coords[j]]),
                      c(nm, paste0(nm, "_at")))
    })
    cbind(data.frame(block = b$label), as.data.frame(do.call(c, one)))
  })
  do.call(rbind, rows)
}


#' A unit's largest indicators over its blocks
#'
#' For each indicator, the signed value of largest absolute size over every
#' block and where it is (`"<block>: <coordinate>"`).
#' @noRd
.loo_mm_unit_maxima <- function(by_block) {
  out <- lapply(c("shift", "log_scale", "resid_mean", "resid_log_sd"), function(nm) {
    vals <- by_block[[nm]]
    j <- if (all(is.na(vals))) 1L else which.max(abs(vals))
    stats::setNames(list(vals[j], sprintf("%s: %s", by_block$block[j],
                                          by_block[[paste0(nm, "_at")]][j])),
                    c(paste0(nm, "_max"), paste0(nm, "_at")))
  })
  as.data.frame(do.call(c, out))
}


#' Log of the sum of exponentials, scaled by the largest term
#' @noRd
.log_sum_exp <- function(x) {
  top <- max(x)
  if (!is.finite(top)) return(top)
  top + log(sum(exp(x - top)))
}


#' Log importance ratios of the split sample
#'
#' Rows `moved` of `upars` carry `T(u)`, the others `u`; with `a` the share
#' of moved rows, the proposal is `(1 - a) f + a g` with `g(v) =
#' f(T^{-1}(v)) / |det A|`, so the ratio of the posterior without the unit,
#' `f / L`, is `f(v) / (L(v) q(v))` up to a constant, computed on the log
#' scale.
#' @return A list: `lr`, the log ratios, `ll`, the unit's log likelihood at
#'   the split draws, and `v`, the split draws.
#' @noRd
.loo_mm_split_ratios <- function(upars, map, moved, log_prob, log_lik) {
  v <- upars
  v[moved, ] <- .loo_mm_affine(upars[moved, , drop = FALSE], map)
  a <- length(moved) / nrow(upars)
  lf <- log_prob(v)
  lg <- log_prob(.loo_mm_affine_inverse(v, map)) - map$logdet
  p1 <- lf + log1p(-a)
  p2 <- lg + log(a)
  hi <- pmax(p1, p2)
  ll <- log_lik(v)
  list(lr = lf - ll - (hi + log1p(exp(pmin(p1, p2) - hi))), ll = ll, v = v)
}


#' Smoothed normalized log weights and Pareto k of log importance ratios
#'
#' A ratio that is not a number is a failed evaluation of the program at
#' that draw, not a weight of zero: it is an error, which the caller counts
#' as a failed candidate or a failed split.
#' @noRd
.loo_mm_psis <- function(lr, r_eff) {
  bad <- is.na(lr)
  if (any(bad)) {
    stop(sprintf("%d importance ratio(s) could not be evaluated.", sum(bad)),
         call. = FALSE)
  }
  p <- suppressWarnings(loo::psis(lr, r_eff = r_eff, cores = 1))
  list(lw = as.vector(stats::weights(p)), k = p$diagnostics$pareto_k)
}


#' The affine map `A u + b` of each row of `u`, and its inverse
#' @noRd
.loo_mm_affine <- function(u, map) sweep(u %*% t(map$A), 2L, map$b, "+")

#' @noRd
.loo_mm_affine_inverse <- function(v, map) {
  sweep(v, 2L, map$b, "-") %*% t(solve(map$A))
}


#' One step's affine map `x -> M x + b` from draws and normalized weights
#'
#' The step takes the draws `x` to `M (x - xbar) + xw`, where `xbar` is
#' their mean and `xw` their weighted mean.
#' @noRd
.loo_mm_step <- function(type, x, w) {
  d <- ncol(x)
  xbar <- colMeans(x)
  xw <- colSums(w * x)
  M <- switch(type,
    shift = diag(d),
    scale = diag(sqrt(colSums(w * sweep(x, 2L, xw)^2)) /
                   sqrt(colMeans(sweep(x, 2L, xbar)^2)), d),
    cov = t(chol(crossprod(sqrt(w) * sweep(x, 2L, xw)))) %*%
      solve(t(chol(crossprod(sweep(x, 2L, xbar)) / nrow(x))))
  )
  list(M = M, b = as.vector(xw - M %*% xbar))
}


#' A step applied after a map: `M (A u + b) + c`
#' @noRd
.loo_mm_compose <- function(map, step) {
  list(A = step$M %*% map$A, b = as.vector(step$M %*% map$b) + step$b,
       logdet = map$logdet + as.numeric(determinant(step$M)$modulus))
}


#' The five functions of moment matching on a fit's own Stan program
#'
#' Binds the installed program to the fit's stored data through rstan
#' without sampling (`chains = 0`), then reads the parameter draws stored on
#' the fit. Before any matching it evaluates the program's pointwise log
#' likelihood and log density at every stored draw and requires them to
#' reproduce the stored terms and `lp__`, so a fit made by another version
#' of the program, or with draws stored with too few digits, is refused
#' rather than matched; so is a fit that does not store `lp__`, which
#' cannot be checked.
#' @param object An `mlumr_fit` object.
#' @param ll The stored pointwise log likelihood in the order of
#'   `.log_lik_units()`: patients, then one column per aggregate
#'   observation.
#' @return An engine for `.loo_mm_run()`, with `lp`, the log density at the
#'   stored draws.
#' @noRd
.loo_mm_stan_engine <- function(object, ll) {
  model <- .loo_mm_model(object)
  draws <- .loo_mm_draws(object, model)
  env <- new.env(parent = emptyenv())
  unconstrain <- function(pars) {
    if (!is.null(env$upars) && identical(pars, draws)) return(env$upars)
    .loo_mm_unconstrain(model, pars)
  }
  env$upars <- unconstrain(draws)
  log_lik <- function(upars) .loo_mm_log_lik(model, object, upars)
  log_prob <- function(upars) {
    apply(upars, 1L, function(u) {
      rstan::log_prob(model$instance, u, adjust_transform = TRUE,
                      gradient = FALSE)
    })
  }
  .loo_mm_anchor(log_lik(env$upars), ll, model$program)
  # Stan's lp__ is the same log density, up to the same dropped constants,
  # so a change of the priors or of the model block is caught too.
  if (is.null(object$draws$lp__)) {
    .loo_mm_refuse(paste0(
      "the fit does not store the log density lp__, against which the ",
      "installed program's log density is checked. Refit keeping lp__, or ",
      "use moment_match = FALSE."
    ))
  }
  lp <- log_prob(env$upars)
  .loo_mm_anchor(matrix(lp), matrix(as.numeric(object$draws$lp__)),
                 model$program, what = "log density (lp__)")
  list(draws = draws, unconstrain = unconstrain, log_prob = log_prob,
       log_lik = log_lik, ll = ll, lp = lp, model = model)
}


#' Refuse moment matching of a fit by name
#'
#' The study unit under hierarchical intercepts reads the same program
#' through the same functions; while `.with_program_use()` names its caller,
#' the refusals name that caller and the study unit instead.
#' @noRd
.loo_mm_refuse <- function(why) {
  stop(.loo_mm_use()$lead, why, call. = FALSE)
}

.program_use <- new.env(parent = emptyenv())

#' The words of a refusal for the use the program is bound for
#'
#' `lead` opens the message; `task` and `off` complete "Refit with this
#' version for <task><off>."; `moves` names what reads the draws.
#' @noRd
.loo_mm_use <- function() {
  if (!is.null(.program_use$words)) return(.program_use$words)
  caller <- .program_use$caller
  if (is.null(caller)) {
    return(list(lead = "calculate_loo() cannot use moment matching for this fit: ",
                task = "moment matching", off = ", or use moment_match = FALSE",
                moves = "which moment matching moves"))
  }
  list(lead = sprintf(paste0(
    "%s cannot compute `unit = \"study\"` for this fit, whose study ",
    "intercepts are integrated with the fit's own Stan program: "
  ), caller), task = "the study unit", off = ", or use another unit",
  moves = "which the study unit reads")
}

#' Evaluate `code` with the program bound for the study unit of `caller`
#' @noRd
.with_program_use <- function(caller, code) {
  old <- .program_use$caller
  .program_use$caller <- caller
  on.exit(.program_use$caller <- old)
  force(code)
}


#' The installed program the fit was sampled from
#'
#' The program's name as the sampler recorded it: the stanfit's model name
#' under rstan, CmdStan's under cmdstanr (without its `_model` suffix). A fit
#' that holds neither, or whose CmdStan metadata cannot be read, is taken to
#' be from the program `mlumr()` chooses for its family; the anchor of
#' `.loo_mm_stan_engine()` then checks that this program reproduces it.
#' @noRd
.loo_mm_program <- function(object) {
  native <- NA_character_
  sf <- object$stanfit
  if (methods::is(sf, "stanfit")) {
    native <- sf@model_name
  } else if (inherits(sf, "CmdStanFit")) {
    native <- tryCatch(sub("_model$", "", sf$metadata()$model_name),
                       error = function(e) NA_character_)
  }
  if (length(native) == 1L && !is.na(native) && nzchar(native)) {
    if (!native %in% names(stanmodels)) {
      use <- .loo_mm_use()
      .loo_mm_refuse(sprintf(paste0(
        "it was sampled from the Stan program %s, which this version of ",
        "mlumr no longer installs (it installs %s). Refit with this version ",
        "for %s%s."
      ), native, paste(names(stanmodels), collapse = ", "), use$task, use$off))
    }
    return(native)
  }
  prefix <- if (identical(object$family, "survival")) {
    object$surv_info$stan_prefix
  } else {
    lik <- object$likelihood[["ipd"]]
    if (length(lik) != 1L) lik <- object$family
    tryCatch(get_family_config(lik)$stan_prefix, error = function(e) NULL)
  }
  if (length(prefix) != 1L || !prefix %in% names(stanmodels)) {
    .loo_mm_refuse(paste0(
      "the fit does not say which of the installed Stan programs it was ",
      "sampled from."
    ))
  }
  prefix
}


#' The data the program was sampled with
#'
#' What `mlumr()` sent the sampler: the stored list without its attributes
#' (tie aggregation keeps its row map there) and, for a survival fit with one
#' retained comparator row, the per-row fields as arrays, which rstan would
#' otherwise read as scalars. The survival programs also write survival
#' curves on the prediction grid and restricted means on the RMST grid,
#' which enter neither the log density nor `log_lik` but make up most of the
#' cost of evaluating the generated quantities; the grids are cut to the
#' shortest the programs accept. The anchors of `.loo_mm_stan_engine()`
#' check that the log density and `log_lik` are unchanged.
#' @noRd
.loo_mm_sampler_data <- function(object) {
  sd <- object$stan_data
  attributes(sd) <- attributes(sd)["names"]
  if (identical(object$family, "survival") && identical(as.integer(sd$n_agd), 1L)) {
    per_row <- intersect(c("agd_time", "agd_start_time", "agd_delay_time",
                           "agd_status", "agd_arm", "agd_count"), names(sd))
    sd[per_row] <- lapply(sd[per_row], as.array)
  }
  first_rows <- function(x, n) x[, seq_len(n), , drop = FALSE]
  if (length(sd$n_pred_times) == 1L && sd$n_pred_times > 1L) {
    sd$n_pred_times <- 1L
    sd$pred_times <- as.array(sd$pred_times[1L])
    for (nm in intersect(c("pred_basis_group", "pred_ibasis_group"), names(sd))) {
      sd[[nm]] <- first_rows(sd[[nm]], 1L)
    }
  }
  if (length(sd$n_rmst_grid) == 1L && sd$n_rmst_grid > 2L) {
    sd$n_rmst_grid <- 2L
    sd$rmst_grid_times <- as.array(sd$rmst_grid_times[1:2])
    if (!is.null(sd$rmst_ibasis_group)) {
      sd$rmst_ibasis_group <- first_rows(sd$rmst_ibasis_group, 2L)
    }
  }
  sd
}


#' Names declared in the data block of an installed program
#'
#' Read from the program's source as the package installed it, with its
#' includes in place: the last identifier of each declaration.
#' @noRd
.loo_mm_declared_data <- function(program) {
  code <- stanmodels[[program]]@model_code
  code <- gsub("/\\*.*?\\*/", "", code, perl = TRUE)
  code <- gsub("//[^\n]*", "", code)
  start <- regexpr("(^|\n)[[:space:]]*data[[:space:]]*\\{", code)
  if (start < 0L) return(character(0))
  rest <- strsplit(substring(code, start + attr(start, "match.length")), "")[[1L]]
  depth <- cumsum((rest == "{") - (rest == "}"))
  block <- paste(rest[seq_len(which(depth < 0L)[1L] - 1L)], collapse = "")
  stmts <- trimws(gsub("[[:space:]]+", " ", strsplit(block, ";", fixed = TRUE)[[1L]]))
  stmts <- stmts[nzchar(stmts)]
  unique(sub("^.*?([A-Za-z][A-Za-z0-9_]*)[[:space:]]*$", "\\1", stmts,
             perl = TRUE))
}


#' The installed program bound to the fit's data, without sampling
#'
#' The fit's stored data must hold every field the program declares. rstan
#' is not asked to find a missing one: it would look for an object of that
#' name in the calling frames and the global environment.
#' @return A list with `program`, `instance` (an rstan `stanfit` holding the
#'   model instance), `pars` (the flat names of the constrained parameters),
#'   `dims`, `out` (the flat names of everything the program writes) and
#'   `n_upars`.
#' @noRd
.loo_mm_model <- function(object) {
  program <- .loo_mm_program(object)
  sd <- .loo_mm_sampler_data(object)
  missing_fields <- setdiff(.loo_mm_declared_data(program), names(sd))
  use <- .loo_mm_use()
  if (length(missing_fields)) {
    .loo_mm_refuse(sprintf(paste0(
      "its stored Stan data lack %s, which the installed program %s ",
      "declares, so the fit was made by an earlier version of mlumr. Refit ",
      "with this version for %s%s."
    ), paste(missing_fields, collapse = ", "), program, use$task, use$off))
  }
  # rstan prints a failed binding to `try.outFile` and returns a stanfit
  # without a model instance; the print is kept for the refusal.
  printed <- character(0)
  con <- textConnection("printed", "w", local = TRUE)
  op <- options(try.outFile = con)
  restored <- FALSE
  on.exit(if (!restored) {
    options(op)
    close(con)
  })
  instance <- tryCatch(
    suppressMessages(rstan::sampling(stanmodels[[program]], data = sd,
                                     chains = 0L, seed = 1L)),
    error = function(e) e
  )
  options(op)
  close(con)
  restored <- TRUE
  n_upars <- if (inherits(instance, "error")) NA else
    tryCatch(rstan::get_num_upars(instance), error = function(e) NA)
  if (is.na(n_upars)) {
    detail <- if (inherits(instance, "error")) conditionMessage(instance) else
      paste(trimws(printed), collapse = " ")
    .loo_mm_refuse(sprintf(paste0(
      "rstan could not bind the installed program %s to the fit's stored ",
      "data%s. Refit with this version for %s%s."
    ), program, if (nzchar(detail)) paste0(" (", detail, ")") else "",
    use$task, use$off))
  }
  sfi <- instance@.MISC$stan_fit_instance
  list(program = program, instance = instance,
       pars = sfi$constrained_param_names(FALSE, FALSE),
       dims = sfi$param_dims(),
       out = sfi$constrained_param_names(TRUE, TRUE),
       n_upars = n_upars, sfi = sfi)
}


#' Stan's flat names (`beta.1.2`) as draw column names (`beta[1,2]`)
#' @noRd
.loo_mm_column_names <- function(flat) {
  out <- sub(".", "[", flat, fixed = TRUE)
  out <- gsub(".", ",", out, fixed = TRUE)
  ifelse(grepl("[", out, fixed = TRUE), paste0(out, "]"), out)
}


#' The stored parameter draws, in the program's order
#'
#' A two-treatment fit stores some variables under its own names; the
#' parameters are looked up under the names the fit gave them.
#' @noRd
.loo_mm_draws <- function(object, model) {
  cols <- .loo_mm_column_names(model$pars)
  stored <- if (.is_network_data(object$data)) cols else
    .two_treatment_names(cols, object$family, object$model)
  absent <- setdiff(stored, colnames(object$draws))
  if (length(absent)) {
    .loo_mm_refuse(sprintf(paste0(
      "the fit does not store the draws of %s, %s. ",
      "Refit keeping every parameter of the program."
    ), paste(utils::head(absent, 5L), collapse = ", "), .loo_mm_use()$moves))
  }
  draws <- as.matrix(object$draws[, stored, drop = FALSE])
  colnames(draws) <- cols
  draws
}


#' Constrained draws to the unconstrained space, one row each
#' @noRd
.loo_mm_unconstrain <- function(model, pars) {
  names_par <- unique(sub("\\..*$", "", model$pars))
  # Zero-size parameters have no column; they are passed empty.
  all_par <- intersect(names(model$dims), model$sfi$param_names())
  empty <- all_par[vapply(model$dims[all_par], function(d) {
    length(d) > 0L && prod(d) == 0
  }, logical(1))]
  lens <- vapply(model$dims[names_par], function(d) {
    if (length(d)) as.integer(prod(d)) else 1L
  }, integer(1))
  ends <- cumsum(lens)
  one <- function(v) {
    l <- lapply(seq_along(names_par), function(j) {
      d <- model$dims[[names_par[j]]]
      vals <- v[(ends[j] - lens[j]) + seq_len(lens[j])]
      if (length(d)) array(vals, dim = d) else vals
    })
    names(l) <- names_par
    for (z in empty) l[[z]] <- array(numeric(0), dim = model$dims[[z]])
    rstan::unconstrain_pars(model$instance, l)
  }
  out <- t(vapply(seq_len(nrow(pars)), function(s) one(pars[s, ]),
                  numeric(model$n_upars)))
  if (model$n_upars == 1L) out <- matrix(out, ncol = 1L)
  out
}


#' The program's pointwise log likelihood at unconstrained draws
#'
#' Each draw is constrained and the program's generated quantities are run
#' at it, in memory and in double precision. The columns are the patients'
#' `log_lik_ipd`, then the aggregate `log_lik_agd`, expanded to one column per
#' observation when tied survival rows were aggregated, as in
#' `extract_log_lik()`.
#' @noRd
.loo_mm_log_lik <- function(model, object, upars) {
  ipd <- which(startsWith(model$out, "log_lik_ipd."))
  agd <- .agd_row_order(which(startsWith(model$out, "log_lik_agd.")),
                        which(startsWith(model$out, "log_lik_joint.")),
                        object$stan_data)
  idx <- c(ipd, agd)
  vals <- vapply(seq_len(nrow(upars)), function(s) {
    model$sfi$constrain_pars(upars[s, ])[idx]
  }, numeric(length(idx)))
  vals <- matrix(vals, nrow = length(idx))
  out <- t(vals)
  sd <- object$stan_data
  if (!.tieagg_rows_are_original(sd)) {
    map <- .tieagg_metadata(sd)$map
    agd_cols <- length(ipd) + seq_along(agd)
    out <- cbind(out[, seq_along(ipd), drop = FALSE],
                 out[, agd_cols, drop = FALSE][, map, drop = FALSE])
  }
  out
}


#' Require the program to reproduce what the fit stores
#'
#' The pointwise log likelihood, or the log density `lp__`, at the stored
#' draws, to a relative error of 1e-8 (the scale is at least one). The same
#' program on the same parameter values reproduces them to about 1e-13, the
#' round trip through the unconstrained space included.
#' @noRd
.loo_mm_anchor <- function(at_stored, ll, program,
                           what = "pointwise log likelihood") {
  task <- .loo_mm_use()$task
  if (!identical(dim(at_stored), dim(ll))) {
    .loo_mm_refuse(sprintf(paste0(
      "the installed program %s gives %d pointwise log-likelihood column(s) ",
      "where the fit stores %d, so it is not the program the fit was made ",
      "with. Refit with this version for %s."
    ), program, ncol(at_stored), ncol(ll), task))
  }
  err <- abs(at_stored - ll) / pmax(1, abs(ll))
  worst <- suppressWarnings(max(err))
  if (!is.finite(worst) || worst > 1e-8) {
    .loo_mm_refuse(sprintf(paste0(
      "the installed program %s does not reproduce the %s ",
      "stored on the fit at its stored draws (largest relative ",
      "difference %s), so the fit was made by another version of the ",
      "program or its draws were stored with too few digits (cmdstanr fits ",
      "made with `sig_figs` below 18). Refit with this version for %s."
    ), program, what, format(signif(worst, 3)), task))
  }
  invisible(TRUE)
}


#' A label for each pointwise unit, as the fit names its rows
#'
#' In the order of `.log_lik_units()`: a patient by its row of the
#' patient-level data; an aggregate row, arm or study by the study and
#' treatment the data give it; a survival comparator unit by its
#' pseudo-individual or arm.
#' @noRd
.loo_unit_labels <- function(view, unit, groups, n_ipd, n_agd) {
  network <- .is_network_data(view$data)
  survival <- identical(view$family, "survival")
  arm_name <- function(a) {
    if (network) {
      arms <- view$data$arms
      row <- match(a, arms$arm)
      sprintf("study %s, treatment %s", arms$study[row], arms$treatment[row])
    } else {
      cmp <- view$data$comparator_treatment %||% "comparator"
      sprintf("%s arm %s", cmp, a)
    }
  }
  if (identical(unit, "study")) {
    study <- .study_columns(view, n_ipd, n_agd)
    return(paste("study", .study_names(view)[sort(unique(study))]))
  }
  ipd_label <- function(i) {
    if (network) {
      paste0("patient ", i, " (", arm_name(view$layout$arm_ipd[i]), ")")
    } else {
      paste0("patient ", i, " (", view$data$index_treatment %||% "index", ")")
    }
  }
  # The arm of each aggregate column as `data$arms` numbers it. For a
  # survival fit `.agd_arm_map()` gives the program's index among the
  # aggregate arms, which in data of the second shape is not that number,
  # since the arms of patients come first.
  agd_arm <- if (!n_agd) integer(0) else if (network) {
    .agd_lik_arms(view$layout)
  } else {
    .agd_arm_map(view, n_agd)
  }
  vapply(groups, function(g) {
    if (length(g) == 1L && g <= n_ipd) return(ipd_label(g))
    k <- g - n_ipd
    switch(unit,
      observation = if (survival) {
        sprintf("comparator pseudo-individual %d (%s)", k, arm_name(agd_arm[k]))
      } else {
        sprintf("aggregate row %d (%s)", k, if (network) arm_name(agd_arm[k])
                else view$data$comparator_treatment %||% "comparator")
      },
      arm = arm_name(agd_arm[k[1L]]),
      aggregate = "all aggregate rows"
    )
  }, character(1))
}


#' The parameter blocks of a fit and the pointwise columns that read each
#'
#' A block is a set of the program's parameters that enter exactly the same
#' likelihood terms: an intercept (under hierarchical intercepts, the study
#' effect `z_mu` of one arm), a slope parameter, a baseline shape group of a
#' survival fit (its shapes, or its spline innovations and smoothing SD),
#' the residual SD of a normal fit, the dispersion of a negative binomial
#' likelihood, a free cut point of an ordered fit, and under hierarchical intercepts each treatment's mean
#' intercept and the between-study SD. Each block lists the columns of the
#' pointwise log likelihood, in the order of `.log_lik_units()` (patients,
#' then aggregate terms, one per pseudo-individual), whose terms depend on
#' it, read from the layout the program reads. Under the study unit with
#' integrated intercepts (`integrated = TRUE`) a study's term reads its arms'
#' intercepts only through their treatment means and the between-study SD,
#' so the study effects are no blocks of their own.
#' @return A list of blocks, each with `label` (words for the message),
#'   `cols` and `pars` (the program's flat parameter names in the block when
#'   the fit has no QR rotation; with it the intercepts and slopes are mixed
#'   in `beta_tilde`).
#' @noRd
.sole_informer_blocks <- function(object, integrated = FALSE) {
  view <- .tieagg_diagnostic_view(object)
  sd <- view$stan_data
  n_ipd <- as.integer(sd$n_ipd %||% 0L)
  survival <- identical(object$family, "survival")
  mu_agd <- if (survival) {
    as.integer(sd$mu_agd)[as.integer(sd$agd_arm)]
  } else {
    .agd_row_mu(sd)
  }
  mu_col <- c(as.integer(sd$mu_ipd)[seq_len(n_ipd)], mu_agd)
  if (is.null(sd$n_mu) || anyNA(mu_col) || !length(mu_col)) return(list())
  n_mu <- as.integer(sd$n_mu)
  hier <- isTRUE(as.logical(sd$hierarchical))
  network <- .is_network_data(object$data)
  lay <- object$layout
  trt_names <- if (network) lay$mu$treatment else
    c(object$data$index_treatment %||% "index",
      object$data$comparator_treatment %||% "comparator")[seq_len(n_mu)]
  arm_label <- function(a) {
    if (network && !is.na(lay$mu$study[a])) {
      sprintf("study %s, treatment %s", lay$mu$study[a], lay$mu$treatment[a])
    } else {
      sprintf("treatment %s", trt_names[a])
    }
  }
  of_mus <- function(mus) which(mu_col %in% mus)
  acc <- new.env(parent = emptyenv())
  acc$blocks <- list()
  add <- function(label, cols, pars, slope = NULL) {
    acc$blocks[[length(acc$blocks) + 1L]] <- list(label = label, cols = cols,
                                                  pars = pars, slope = slope)
  }
  if (!(hier && integrated)) {
    for (a in seq_len(n_mu)) {
      if (hier) {
        add(paste("the study effect of", arm_label(a)), of_mus(a),
            sprintf("z_mu.%d", a))
      } else {
        add(paste("the intercept of", arm_label(a)), of_mus(a),
            sprintf("beta_tilde.%d", a))
      }
    }
  }
  if (hier) {
    trt_of_mu <- as.integer(sd$trt_of_mu)
    trt_all <- if (network) {
      lay$mu$treatment[match(seq_len(max(trt_of_mu)), trt_of_mu)]
    } else {
      trt_names
    }
    add(sprintf("the mean intercept of treatment %s", trt_all[1L]),
        seq_along(mu_col), "mu_0.1")
    for (t in seq_len(max(trt_of_mu))[-1L]) {
      add(sprintf("the mean intercept of treatment %s", trt_all[t]),
          of_mus(which(trt_of_mu == t)), sprintf("d_trt.%d", t - 1L))
    }
    add("the between-study SD", seq_along(mu_col), "tau.1")
  }
  slope_map <- as.matrix(sd$slope_map)
  slope_of_mu <- as.integer(sd$slope_of_mu)
  covs <- object$data$covariates %||% sprintf("covariate %d", seq_len(ncol(slope_map)))
  offset <- if (hier) 0L else n_mu
  for (p in sort(unique(as.vector(slope_map)))) {
    where <- which(slope_map == p, arr.ind = TRUE)
    groups <- unique(where[, 1L])
    mus <- which(slope_of_mu %in% groups)
    add(sprintf("the slope of `%s` for %s", covs[where[1L, 2L]],
                paste(sprintf("treatment %s", unique(trt_names[mus])),
                      collapse = " and ")),
        of_mus(mus), sprintf("beta_tilde.%d", offset + p), slope = p)
  }
  if (survival) {
    aux_of_mu <- as.integer(sd$aux_group_of_mu)
    spline <- !is.null(sd$n_scoef)
    for (g in sort(unique(aux_of_mu))) {
      mus <- which(aux_of_mu == g)
      pars <- if (spline) {
        c(sprintf("u_lscoef.%d.%d", seq_len(sd$n_scoef - 1L), g),
          sprintf("sigma_smooth.%d", g))
      } else {
        c(if (!as.integer(sd$dist) %in% c(1L, 4L)) sprintf("aux_raw.1.%d", g),
          if (identical(as.integer(sd$dist), 9L)) sprintf("aux2_raw.1.%d", g))
      }
      if (!length(pars)) next
      add(sprintf("the baseline %s of %s", if (spline) "spline" else "shape",
                  paste(unique(vapply(mus, arm_label, character(1))),
                        collapse = " and ")),
          of_mus(mus), pars)
    }
  }
  if (identical(object$family, "normal") && n_ipd > 0L) {
    add("the residual SD", seq_len(n_ipd), "sigma")
  }
  if (identical(object$family, "ordered")) {
    for (b in .ordered_cut_blocks(object, sd)) add(b$label, b$cols, b$pars)
  }
  if (isTRUE(as.logical(sd$overdispersed))) {
    cols <- c(if (isTRUE(as.logical(sd$ipd_overdispersed))) seq_len(n_ipd),
              if (identical(as.integer(sd$agd_family), 4L)) n_ipd + seq_along(mu_agd))
    add("the negative binomial dispersion", cols, "inv_sqrt_phi.1")
  }
  Filter(function(b) length(b$cols) > 0L, acc$blocks)
}


#' The coordinates the indicators of a Stan fit are reported on
#'
#' One coordinate per unconstrained parameter, in the program's order,
#' grouped into the parameter blocks of `.sole_informer_blocks()`; the
#' parameters of no block (under the integrated study unit, the study
#' effects) form the block "other parameters". With the QR rotation the
#' coordinates of `beta_tilde` are read through `R_inv` (the intercept block
#' of `R_inv` is the identity under hierarchical intercepts, so only the
#' slopes are rotated there), which gives the program's `allbeta`, the
#' intercepts and slopes the blocks name; the map is linear, so this needs no
#' evaluation. A program whose unconstrained coordinates are not one per
#' constrained parameter gets plain coordinates in one block.
#' @param model From `.loo_mm_model()`.
#' @param integrated Whether the study unit integrates the intercepts.
#' @return A list: `readout` (a matrix, or `NULL`), `names` and `blocks`.
#' @noRd
.loo_mm_coords <- function(object, model, integrated = FALSE) {
  d <- model$n_upars
  pars <- model$pars
  if (length(pars) != d) {
    return(list(readout = NULL, names = sprintf("coordinate %d", seq_len(d)),
                blocks = list(list(label = "unconstrained parameters",
                                   coords = seq_len(d)))))
  }
  names <- .loo_mm_column_names(pars)
  sd <- object$stan_data
  readout <- NULL
  bt <- which(startsWith(pars, "beta_tilde."))
  if (isTRUE(as.integer(sd$qr) == 1L) && length(bt)) {
    R_inv <- as.matrix(sd$R_inv)
    n_mu <- as.integer(sd$n_mu)
    hier <- isTRUE(as.logical(sd$hierarchical))
    at <- if (hier) n_mu + seq_along(bt) else seq_along(bt)
    readout <- diag(d)
    readout[bt, bt] <- R_inv[at, at, drop = FALSE]
    names[bt] <- sprintf("allbeta[%d]", at)
  }
  blocks <- lapply(.sole_informer_blocks(object, integrated), function(b) {
    list(label = b$label, coords = which(pars %in% b$pars))
  })
  blocks <- Filter(function(b) length(b$coords) > 0L, blocks)
  rest <- setdiff(seq_len(d), unlist(lapply(blocks, `[[`, "coords")))
  if (length(rest)) {
    blocks <- c(blocks, list(list(label = "other parameters", coords = rest)))
  }
  list(readout = readout, names = names, blocks = blocks)
}


#' The parameters each unit alone informs
#'
#' A unit is the sole informer of a parameter block when it holds every
#' pointwise column that depends on the block (`.sole_informer_blocks()`):
#' left out, it removes every likelihood term that reads the block, so the
#' block's leave-one-out posterior is its prior given the other parameters.
#' A slope is also informed by a unit alone when every other term that reads
#' it cannot tell it from the intercepts or the other slopes
#' (`.sole_slope_informers()`).
#' @param groups The units' columns, from `.log_lik_units()`.
#' @return A list with one character vector of block labels per unit.
#' @noRd
.loo_sole_informers <- function(object, groups, integrated = FALSE) {
  blocks <- .sole_informer_blocks(object, integrated)
  slopes <- .sole_slope_informers(object, groups)
  lapply(seq_along(groups), function(i) {
    hit <- vapply(blocks, function(b) {
      all(b$cols %in% groups[[i]]) || any(b$slope %in% slopes[[i]])
    }, logical(1))
    vapply(blocks[hit], `[[`, character(1), "label")
  })
}

#' The slopes that the data without a unit cannot tell from other terms
#'
#' Every term reads the coefficients through the linear predictors of its
#' rows: a patient's covariates, or the integration points of an aggregate
#' row, an arm or a joint cohort. Without a unit the likelihood is flat
#' along every direction `v` with `Z v = 0` over the rows left, `Z` the
#' design of the intercepts and the slopes; a slope with `v_p != 0` in such a
#' direction, which the full data do not have, is informed by the unit alone:
#' one patient whose covariate value alone differs from that of all others,
#' for example. Under hierarchical intercepts the intercept columns are
#' those of the treatments' means, given the study effects.
#'
#' With `Z = U D V'`, the rows `U_g` of the unit remove a direction `a` when
#' `(I - U_g' U_g) a = 0`, and then `v = V D^-1 a`.
#' @return One integer vector of slope parameters per unit.
#' @noRd
.sole_slope_informers <- function(object, groups) {
  none <- lapply(groups, function(g) integer(0))
  sd <- .tieagg_diagnostic_view(object)$stan_data
  n_ipd <- as.integer(sd$n_ipd %||% 0L)
  n_cov <- NCOL(sd$slope_map)
  if (!n_cov || is.null(sd$X_int) || is.null(sd$mu_agd)) return(none)
  term <- if (isTRUE(as.logical(sd$hierarchical))) {
    as.integer(sd$trt_of_mu)
  } else {
    seq_len(sd$n_mu)
  }
  n_term <- max(term)
  slope_map <- as.matrix(sd$slope_map)
  design <- function(x, mu) {
    x <- matrix(x, ncol = n_cov)
    out <- matrix(0, nrow(x), n_term + max(slope_map))
    i <- seq_len(nrow(x))
    out[cbind(i, term[mu])] <- 1
    for (j in seq_len(n_cov)) {
      out[cbind(i, n_term + slope_map[sd$slope_of_mu[mu], j])] <- x[, j]
    }
    out
  }
  # The rows of the design by source: each patient, each aggregate row or
  # reconstructed arm, each joint cohort.
  mu_ipd <- as.integer(sd$mu_ipd)[seq_len(n_ipd)]
  Z <- list(design(sd$X_ipd[seq_len(n_ipd), , drop = FALSE], mu_ipd))
  weights <- .fit_point_weights(sd)
  n_agd <- length(sd$mu_agd)
  for (k in seq_len(n_agd)) {
    x <- matrix(sd$X_int[k, , ], ncol = n_cov)
    if (!is.null(weights)) x <- x[weights[k, ] > 0, , drop = FALSE]
    Z[[1L + k]] <- design(x, rep(sd$mu_agd[[k]], nrow(x)))
  }
  G <- as.integer(sd$G %||% 0L)
  for (g in seq_len(G)) {
    x <- matrix(sd$X_cell[g, sd$cell_in[g, ] == 1L, , ], ncol = n_cov)
    Z[[1L + n_agd + g]] <- design(x, rep(sd$mu_joint[[g]], nrow(x)))
  }
  source_row <- c(seq_len(n_ipd),
                  rep(n_ipd + seq_len(n_agd + G),
                      vapply(Z[-1L], nrow, integer(1))))
  source_col <- c(seq_len(n_ipd), n_ipd + if (identical(object$family,
                                                        "survival")) {
    as.integer(sd$agd_arm)
  } else {
    .agd_row_order(seq_len(n_agd), n_agd + seq_len(G), sd)
  })
  Z <- do.call(rbind, Z)
  size <- sqrt(colSums(Z^2))
  size[size == 0] <- 1
  s <- svd(sweep(Z, 2L, size, "/"))
  keep <- s$d > 1e-10 * s$d[[1L]]
  U <- s$u[, keep, drop = FALSE]
  to_v <- sweep(s$v[, keep, drop = FALSE], 2L, s$d[keep], "/")
  readers <- tabulate(source_col, max(source_row))
  rows_of <- split(seq_along(source_row), factor(source_row,
                                                 seq_along(readers)))
  lapply(groups, function(g) {
    held <- which(readers > 0L &
                    tabulate(source_col[g], length(readers)) == readers)
    B <- U[unlist(rows_of[held]), , drop = FALSE]
    if (!nrow(B)) return(integer(0))
    e <- eigen(crossprod(B), symmetric = TRUE)
    lost <- e$values > 1 - 1e-10
    if (!any(lost)) return(integer(0))
    v <- to_v %*% e$vectors[, lost, drop = FALSE]
    moves <- apply(abs(v), 1L, max) > 1e-6 * max(abs(v))
    which(moves[-seq_len(n_term)])
  })
}

#' The moment matching status of every unit of a LOO object
#' @return One status per row of `pointwise`, `NA` for a unit not matched.
#' @noRd
.loo_mm_unit_status <- function(ic) {
  out <- rep(NA_character_, NROW(ic$pointwise))
  mm <- ic$moment_match
  if (is.data.frame(mm) && nrow(mm) && all(c("unit", "status") %in% names(mm))) {
    out[mm$unit] <- mm$status
  }
  out
}


#' The moment matching statuses of the fits a comparison ranks
#'
#' For each fit, the number of its units of each status; for each pair of
#' fits, in the paired order of their units, the units matched in one fit
#' and not in the other.
#' @param ic_list The LOO objects, their units already in one order.
#' @return `NULL` when no fit matched a unit, otherwise a list of `counts`
#'   and `pairs` data frames.
#' @noRd
.compare_matching_status <- function(ic_list, model_names) {
  status <- lapply(ic_list, .loo_mm_unit_status)
  if (all(vapply(status, function(x) all(is.na(x)), logical(1)))) return(NULL)
  levels <- c("matched", "high k", "sole informer", "refitted")
  counts <- do.call(rbind, lapply(seq_along(status), function(k) {
    tab <- table(factor(status[[k]], levels = levels))
    data.frame(model = model_names[[k]], matched = tab[["matched"]],
               high_k = tab[["high k"]], sole_informer = tab[["sole informer"]],
               refitted = tab[["refitted"]])
  }))
  one_pair <- function(p) {
    a <- status[[p[[1L]]]]
    b <- status[[p[[2L]]]]
    data.frame(model_a = model_names[[p[[1L]]]], model_b = model_names[[p[[2L]]]],
               matched_in_a_only = sum(!is.na(a) & is.na(b)),
               matched_in_b_only = sum(is.na(a) & !is.na(b)))
  }
  pairs <- do.call(rbind, lapply(utils::combn(length(status), 2L, simplify = FALSE),
                                 one_pair))
  list(counts = counts, pairs = pairs)
}


#' Print the moment matching statuses of a comparison
#' @noRd
.print_compare_matching <- function(st) {
  cat("\nMoment matching, units of each fit by status (moment_match of each fit):\n")
  shown <- st$counts
  names(shown) <- c("model", "matched", "high k", "sole informer", "refitted")
  print(shown, row.names = FALSE)
  differ <- st$pairs[st$pairs$matched_in_a_only + st$pairs$matched_in_b_only > 0L, ]
  if (nrow(differ)) {
    cat(sprintf("Units matched in one fit and not the other: %s.\n", paste(sprintf(
      "%s and %s, %d matched in %s only and %d in %s only", differ$model_a,
      differ$model_b, differ$matched_in_a_only, differ$model_a,
      differ$matched_in_b_only, differ$model_b
    ), collapse = "; ")))
  }
  cat(paste(strwrap(paste0(
    "An elpd difference that rests on matched units rests on moved draws: a ",
    "Pareto k at or below the threshold after matching does not show that ",
    "they cover the posterior without the unit; refitted units rest on ",
    "samples without them."
  )), collapse = "\n"), "\n", sep = "")
  invisible(st)
}

#' The units whose likelihood can be zero at some draws
#'
#' For a fit whose aggregate rows are read by a likelihood that is zero on
#' part of the parameter space (`.zero_support_likelihood()`), every unit
#' that holds an aggregate row; a patient's likelihood is never zero.
#' @param groups The units' columns, from `.log_lik_units()`.
#' @return The unit numbers, possibly none.
#' @noRd
.zero_support_units <- function(object, groups) {
  if (is.null(.zero_support_likelihood(object))) return(integer(0))
  n_ipd <- as.integer(object$stan_data$n_ipd %||% 0L)
  which(vapply(groups, function(g) any(g > n_ipd), logical(1)))
}


#' Rows of `moment_match` for units scored by a refit without matching
#'
#' Every column of matching is missing for them; `k_before` is their PSIS k.
#' @noRd
.loo_mm_zero_rows <- function(mm, zero, k_before) {
  cols <- c("unit", "k_before", "k", "k_moved", "k_split", "k_split_best",
            "split_used", "stop", "steps", "failed_candidates", "n_eff",
            "n_eff_numerator", "mcse_delta", "shift_max", "shift_at",
            "log_scale_max", "log_scale_at", "resid_mean_max", "resid_mean_at",
            "resid_log_sd_max", "resid_log_sd_at")
  if (is.data.frame(mm) && nrow(mm)) cols <- names(mm)
  rows <- as.data.frame(stats::setNames(lapply(cols, function(cl) {
    rep(if (cl %in% c("steps", "stop") || endsWith(cl, "_at")) NA_character_
        else if (cl == "split_used") NA else NA_real_, length(zero))
  }), cols))
  rows$unit <- as.integer(zero)
  rows$k_before <- k_before
  rows$steps <- ""
  rows$stop <- "not matched: its likelihood can be zero"
  rows$failed_candidates <- 0L
  if (!is.data.frame(mm) || !nrow(mm)) return(rows)
  out <- rbind(mm, rows)
  out[order(out$unit), , drop = FALSE]
}


#' Stop when a unit whose likelihood can be zero was not refitted
#'
#' Such a unit has no importance sampling estimate to fall back on.
#' @noRd
.loo_refuse_unrefitted_zero <- function(out, zero, labels) {
  if (!length(zero)) return(invisible())
  rf <- out$refit
  done <- rf$unit[rf$result == "refitted"]
  left <- setdiff(zero, done)
  if (!length(left)) return(invisible())
  why <- rf$result[match(left, rf$unit)]
  stop(sprintf(paste0(
    "calculate_loo() cannot score %s: its aggregate rows can have likelihood ",
    "zero, so importance sampling is not used for it, and its refit without ",
    "it did not give an estimate (%s). Raise moment_match$refit_iter or ",
    "refit_adapt_delta, or fit the rows with a likelihood that is never ",
    "zero."
  ), .and_list(labels[left]), paste(sub("^not refitted: ", "", why),
                                    collapse = "; ")), call. = FALSE)
}
