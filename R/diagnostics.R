#' Refuse a pointwise log-likelihood collapsed over tied aggregate rows
#'
#' Tie aggregation (`optimization` in [mlumr()]) keeps one `log_lik_agd` column per distinct row with
#' the multiplicity in `stan_data$agd_count`. LOO, WAIC and DIC need one column
#' per observation, which `.tieagg_diagnostic_view()` restores; a collapsed
#' object that reaches this point without it is refused.
#' @noRd
.assert_agd_loglik_per_observation <- function(object) {
  cnt <- object$stan_data$agd_count
  if (is.null(cnt) || !length(cnt)) return(invisible(TRUE))
  # Validate the multiplicities before summing them.
  if (!is.numeric(cnt) || anyNA(cnt) || !all(is.finite(cnt)) || any(cnt < 1) ||
        any(cnt != trunc(cnt))) {
    stop("`stan_data$agd_count` must hold finite whole-number multiplicities of ",
         "at least one, since each is a count of observations that one retained ",
         "AgD row stands for.", call. = FALSE)
  }
  if (all(cnt == 1)) return(invisible(TRUE))
  draws <- object$draws
  if (is.null(draws) || is.null(colnames(draws))) return(invisible(TRUE))
  n_cols <- length(.ordered_log_lik_columns(draws, "agd"))
  # Expanded means exactly one column per observation.
  if (n_cols == sum(cnt)) return(invisible(TRUE))
  if (n_cols != length(cnt)) {
    stop("`log_lik_agd` has ", n_cols, " column(s), which is neither one per ",
         "retained AgD row (", length(cnt), ") nor one per observation (",
         sum(cnt), "). LOO, WAIC, and DIC cannot align the pointwise ",
         "likelihood with the arm map in that state.", call. = FALSE)
  }
  stop("This fit collapsed tied aggregate rows (`stan_data$agd_count` has ",
       "multiplicities above one), so `log_lik_agd` holds one value per ",
       "UNIQUE row rather than one per observation. LOO, WAIC, and DIC would ",
       "count each tied observation once instead of ", max(cnt), " times, and ",
       "arm grouping would use the collapsed arm map. Expand the pointwise ",
       "log-likelihood and the arm map back to the original observations ",
       "before requesting diagnostics.", call. = FALSE)
}


#' Refuse a pointwise log-likelihood with terms not saved
#'
#' A fit saved with `pars = "log_lik_agd", include = FALSE` (or the IPD
#' counterpart) still used that evidence in the posterior, so scoring the
#' columns that remain would report a subset score as the full-data one. The
#' expected counts come from `stan_data`; a side without one is not checked.
#' @noRd
.assert_log_lik_complete <- function(object, ipd_cols, agd_cols) {
  sd <- object$stan_data
  expected_agd <- if (!is.null(sd$agd_count)) {
    sum(sd$agd_count)
  } else if (identical(object$family, "survival")) {
    sd$n_agd
  } else {
    sd$n_agd_rows + (sd$G %||% 0L)
  }
  sides <- list(list("log_lik_ipd", sd$n_ipd, length(ipd_cols)),
                list("log_lik_agd", expected_agd, length(agd_cols)))
  for (s in sides) {
    if (is.null(s[[2]]) || s[[2]] == s[[3]]) next
    stop("`", s[[1]], "` has ", s[[3]], " column(s) but the fit has ", s[[2]],
         " such observation(s), so the columns saved are not the full ",
         "likelihood. Refit with the generated quantities `log_lik_ipd` and ",
         "`log_lik_agd` saved before requesting LOO, WAIC or DIC.",
         call. = FALSE)
  }
  invisible(TRUE)
}


#' The per-observation likelihood inputs, in the order the scores are stored
#'
#' Two fits can be compared only when these agree. Covariates and priors are
#' left out on purpose: compared models legitimately differ in them. They hold
#' patient outcomes, so they are compared in memory and never stored on a
#' score.
#'
#' An input that only some families' likelihoods read is kept only for a fit
#' whose likelihood reads it, and its name is recorded in the attribute
#' `family_fields`: the patients behind each aggregate row, which the negative
#' binomial reads and the Poisson does not, and the follow-up times of binary
#' data paired with counts. Such a field is compared only between two fits
#' that both read it. A field the fit sends empty is left out, so a fit is
#' compared on the inputs it has. For ordered rows the counts `r_agd` are a
#' matrix, one column per category, and `reported` marks the categories
#' that start a reported group: a reported zero and a merged category give
#' the same counts and different masks, so the mask is an input too.
#' @noRd
.scoring_identity <- function(object) {
  keep <- c("y_ipd", "E_ipd", "r_agd", "reported", "n_agd", "y_agd", "se_agd",
            "E_agd",
            "H", "R", "ipd_time", "ipd_start_time", "ipd_delay_time", "ipd_status",
            "agd_time", "agd_start_time", "agd_delay_time", "agd_status",
            "agd_arm")
  # In the original row order, so a fit with tied rows aggregated pairs with
  # one of the same data without.
  sd <- .tieagg_expand_rows(object$stan_data)
  if (!is.null(sd$agd_count)) sd$n_agd <- sum(sd$agd_count)
  # Fits made before `agd_family` existed read the patients behind each row
  # when they are negative binomial throughout.
  nb_rows <- if (is.null(sd$agd_family)) {
    isTRUE(sd$overdispersed == 1L)
  } else {
    isTRUE(sd$agd_family == 4L)
  }
  # From character(0): intersect() of NULL is NULL in R 4.5 and later.
  reads <- c(character(0), if (nb_rows) "n_agd_patients",
             if (length(sd$follow_up_ipd)) "follow_up_ipd",
             if (length(sd$follow_up_agd)) "follow_up_agd")
  out <- sd[intersect(c(keep, reads), names(sd))]
  out <- out[lengths(out) > 0L]
  attr(out, "family_fields") <- intersect(reads, names(sd))
  out
}


#' Extract the full pointwise log-likelihood matrix from an mlumr_fit
#'
#' Combines the IPD and AgD per-observation log-likelihood draws into a
#' single matrix with one row per posterior draw and one column per
#' observation. The result is suitable for direct use with
#' [loo::loo()] / [loo::waic()].
#'
#' @param object An `mlumr_fit` object.
#' @return A numeric matrix of dimension `n_draws x (n_ipd + n_agd)`. IPD
#'   columns come first, then the AgD columns. The AgD pointwise unit is whatever
#'   the family's Stan model emits as `log_lik_agd`: for binomial / normal /
#'   count this is **one column per aggregate row**; for **survival** it is
#'   **one column per reconstructed pseudo-individual** (not per aggregate row),
#'   so survival LOO/WAIC operate at the pseudo-individual level. See the notes
#'   on [calculate_loo()] / [calculate_waic()].
#' @noRd
extract_log_lik <- function(object) {
  .validate_mlumr_fit_object(object)
  object <- .tieagg_diagnostic_view(object)
  .assert_agd_loglik_per_observation(object)

  draws <- object$draws
  if (is.null(draws) || is.null(colnames(draws))) {
    stop("`object$draws` must contain named posterior draw columns.",
         call. = FALSE)
  }

  ipd_cols <- .ordered_log_lik_columns(draws, "ipd")
  agd_cols <- .agd_log_lik_columns(draws, object$stan_data)
  if (length(ipd_cols) == 0L && length(agd_cols) == 0L) {
    stop(
      "Pointwise log-likelihood columns not found in draws. ",
      "This package requires Stan models that generate `log_lik_ipd` and ",
      "`log_lik_agd` as vectors (per-observation). If you have a fit from ",
      "an older version of mlumr; refit with the current version.",
      call. = FALSE
    )
  }
  .assert_log_lik_complete(object, ipd_cols, agd_cols)
  selected <- draws[, c(ipd_cols, agd_cols), drop = FALSE]
  numeric_cols <- vapply(selected, is.numeric, logical(1))
  if (!all(numeric_cols)) {
    stop("Pointwise log-likelihood columns must be numeric.", call. = FALSE)
  }

  log_lik <- as.matrix(selected)
  .validate_log_lik_matrix(log_lik)
  log_lik
}


#' The aggregate pointwise log-likelihood columns, one per aggregate row
#'
#' `log_lik_agd` in order; with joint arms, the program's `log_lik_agd`
#' (the ordinary rows) and `log_lik_joint` (one per cohort) put back in the
#' order of the aggregate rows of the data (`ordinary_row`, `joint_row`),
#' so that each cohort is one column where its record is.
#' @noRd
.agd_log_lik_columns <- function(draws, sd) {
  agd <- .ordered_log_lik_columns(draws, "agd")
  joint <- .ordered_log_lik_columns(draws, "joint")
  if (!length(joint)) return(agd)
  .agd_row_order(agd, joint, sd)
}

#' Values of the program's AgD rows and joint cohorts in the order of the
#' aggregate rows of the data
#'
#' @param agd,joint Vectors (or the columns of a matrix, given as their
#'   positions or names) of the ordinary rows and of the cohorts.
#' @noRd
.agd_row_order <- function(agd, joint, sd) {
  if (!isTRUE(sd$G > 0L)) return(agd)
  if (length(agd) != length(sd$ordinary_row) ||
        length(joint) != length(sd$joint_row)) {
    stop(sprintf(paste0(
      "The fit has %d aggregate row(s) and %d joint cohort(s) but stores %d ",
      "`log_lik_agd` and %d `log_lik_joint` column(s)."
    ), length(sd$ordinary_row), length(sd$joint_row), length(agd),
    length(joint)), call. = FALSE)
  }
  out <- vector(typeof(agd), length(agd) + length(joint))
  out[sd$ordinary_row] <- agd
  out[sd$joint_row] <- joint
  out
}

#' The intercept of each aggregate row of the data, as the program read it
#' @noRd
.agd_row_mu <- function(sd) {
  if (is.null(sd$mu_agd)) return(NULL)
  .agd_row_order(as.integer(sd$mu_agd), as.integer(sd$mu_joint), sd)
}

#' Ordered pointwise log-likelihood columns for one data source
#' @noRd
.ordered_log_lik_columns <- function(draws, source) {
  pattern <- sprintf("^log_lik_%s\\[[0-9]+\\]$", source)
  cols <- grep(pattern, colnames(draws), value = TRUE)
  if (length(cols) == 0L) {
    return(character())
  }
  cols[order(.log_lik_column_index(cols, source))]
}


#' Extract integer indexes from Stan vector column names
#' @noRd
.log_lik_column_index <- function(cols, source) {
  pattern <- sprintf("^log_lik_%s\\[|\\]$", source)
  as.integer(gsub(pattern, "", cols))
}


#' Validate a pointwise log-likelihood matrix
#' @noRd
.validate_log_lik_matrix <- function(log_lik) {
  if (!is.matrix(log_lik) || !is.numeric(log_lik)) {
    stop("Pointwise log-likelihood must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(log_lik) == 0L || ncol(log_lik) == 0L) {
    stop("Pointwise log-likelihood matrix must be non-empty.", call. = FALSE)
  }
  if (anyNA(log_lik) || any(!is.finite(log_lik))) {
    stop("Pointwise log-likelihood values must be finite.", call. = FALSE)
  }
  invisible(TRUE)
}


#' Calculate DIC for model comparison
#'
#' Computes the Deviance Information Criterion using the variance-based
#' effective-parameters formula from Gelman et al. (2004): `pD = 0.5 * Var(D)`.
#' This is more stable than the plug-in alternative for multimodal posteriors.
#'
#' DIC is retained for backward compatibility and rough comparison. For
#' principled Bayesian model comparison, prefer [calculate_loo()] or
#' [calculate_waic()] (Vehtari, Gelman, Gabry 2017).
#'
#' The object does not record the data it scored, so it cannot be checked
#' against another model's; rank models by passing their fits to
#' [compare_models()], which checks that they score the same data.
#'
#' The message these functions give for a fit with `agd_likelihood =
#' "binomial2"`, that its aggregate rows are scored by the two-parameter
#' binomial approximation and not comparable with binomial rows, applies to
#' its scores taken out of the package too, ranked by hand. Where every
#' aggregate row has equal integration points, the two likelihoods are the
#' same function and, at the same parameter draws, the saved scores agree
#' to rounding, not exactly: the two formulas round differently, and at 32
#' equal logits of -35 and `n = 1e9` a row's log scores differ by 2e-7. Two
#' fits differ further by Monte Carlo error, as any two fits do.
#' [compare_models()] refuses the pair either way, by the likelihood's name.
#'
#' The deviance of a draw is `D = -2 * sum(log_lik)` over every stored
#' pointwise term, the patients' and the aggregate rows', so `D_bar` is its
#' posterior mean and `DIC = D_bar + pD`. For a fit to data with more than two
#' treatments or studies the terms are those of every patient-level study and
#' every aggregate row, each conditional on its own intercept `mu[a]`. Under
#' hierarchical intercepts that is the realized intercept
#' `mu_0 + d_trt + tau * z` of the draw, not the hyperparameters: the focus of
#' the criterion is the study intercepts, and `pD` counts them as far as the
#' between-study distribution leaves them free. `pD = 0.5 * Var(D)` reads the
#' draws of `D` only, so it needs no plug-in estimate and does not depend on
#' how the parameters are written (for an ordered fit, by its cut points or by
#' the gaps between them); this is why fits with study, treatment and
#' hierarchical intercepts, or with different slope groups, are on one
#' footing when they score the same data. Under hierarchical intercepts this
#' is conditional DIC, on the realized intercepts: it describes how well a
#' fit describes the arms it was fitted to, and is not a rule for choosing
#' the model that best predicts a new study; `pD` is a heuristic count of
#' effective parameters. Under `agd_likelihood = "binomial2"` the deviance
#' inherits the approximation's unnormalized score.
#'
#' @param object An `mlumr_fit` object
#'
#' @return A list of class `mlumr_dic` with components `DIC`, `pD`, `D_bar`,
#'   `n_obs` and `model`.
#' @export
#'
#' @examples
#' \dontrun{
#' dic_spfa <- calculate_dic(fit_spfa)
#' dic_relaxed <- calculate_dic(fit_relaxed)
#' }
calculate_dic <- function(object) {
  .refuse_imputed(object, "calculate_dic")
  .refuse_joint_pooled(object, "calculate_dic")
  .note_binomial2_scores(list(object))
  log_lik <- extract_log_lik(object)
  if (nrow(log_lik) < 2L) {
    stop("DIC requires at least two posterior draws.", call. = FALSE)
  }
  log_lik_total <- rowSums(log_lik)
  D <- -2 * log_lik_total
  D_bar <- mean(D)
  # Variance-based pD (Gelman et al. 2004), stable for multimodal posteriors.
  pD <- 0.5 * var(D)
  DIC <- D_bar + pD

  out <- list(
    DIC = DIC,
    pD = pD,
    D_bar = D_bar,
    n_obs = ncol(log_lik),
    model = .mlumr_model_label(object)
  )

  class(out) <- "mlumr_dic"
  out
}


#' @method print mlumr_dic
#' @export
print.mlumr_dic <- function(x, ...) {
  cat("DIC for ML-UMR Model\n")
  cat("====================\n\n")
  cat("Model:", x$model, "\n")
  cat("DIC:", round(x$DIC, 2), "\n")
  cat("pD:", round(x$pD, 2), "\n")
  cat("D_bar:", round(x$D_bar, 2), "\n")
  invisible(x)
}


#' Calculate LOO-CV for an mlumr_fit
#'
#' Computes approximate leave-one-out cross-validation (PSIS-LOO, Vehtari,
#' Gelman, Gabry 2017) using the pointwise log-likelihoods stored by the
#' Stan models. Returns a `loo` object from the `loo` package.
#'
#' Pareto-k diagnostics: values > 0.7 indicate observations for which the
#' PSIS approximation is unreliable; the printed output flags these.
#' Typical remedies are running more iterations, `moment_match = TRUE` (see
#' the note on moment matching) or, for highly influential AgD rows,
#' refitting without the offending observation to check sensitivity.
#'
#' @note
#' **The pointwise unit.** By default every index patient and every aggregate
#' row is one held-out unit, so the criterion mixes leaving out one patient
#' with leaving out one aggregate row. Rows that share an intercept, the rows
#' of one arm, are then held out one at a time while the others still inform
#' it, so a row's score says little about leaving out its arm or study;
#' corroborate with [prior_sensitivity()] or by refitting without suspect
#' rows. `unit = "arm"` or `"aggregate"` holds out a whole
#' comparator arm or all of the aggregate evidence instead, while the index
#' patients stay one unit each.
#'
#' **Aggregate rows whose likelihood can be zero.** PSIS-LOO is refused, on
#' every unit and for both data shapes, for a fit whose binary aggregate rows
#' are read with `agd_likelihood = "binomial2"` or `"binomial_moments"`. The
#' two-parameter binomial is zero where the effective number of patients
#' falls below the events, and the two-moment model at its variance floor
#' for every count but two. A row's likelihood is then zero on part of the
#' posterior without it, a region the full posterior does not contain: for a
#' held-out block `B`, `E_full[1 / p(y_B | theta)] = Pr_-B(p(y_B | theta) >
#' 0) / p(y_B | y_-B)`, so the estimate overstates the predictive density,
#' and the Pareto k, read on the full posterior's draws, does not flag it.
#' Fit the rows with the plain binomial (`agd_likelihood = NULL`), or with
#' `"binomial_exact"` for rows given as strata; or use [calculate_waic()] or
#' [calculate_dic()], which read the full posterior and so do not estimate
#' leave-one-out prediction for these rows; or score them exactly with
#' `moment_match = list(refit = "flagged")` or unit numbers. A refit asked
#' for in this way scores every unit that holds such a row by sampling the
#' posterior without it (see the note on moment matching): importance
#' sampling is never used for those units, whatever their Pareto k, and the
#' patients keep their PSIS terms. The refit is on request, not by default,
#' because it samples the model once per such unit. Over the refit's draws
#' a zero likelihood is a value of the plain mean, not a failure. If such a
#' unit's refit gives no estimate (its chains fail their checks, neither
#' the plain mean nor the bridge passes, or the likelihood is zero at every
#' draw, which shows only that the draws miss the values that explain the
#' unit), the call stops naming it: there is no importance sampling estimate
#' to fall back on.
#'
#' **Data with more than two treatments or studies.** Every patient of every
#' patient-level study, and every aggregate row, has a stored term, which
#' conditions on the row's own intercept (`mu[a]`, under hierarchical
#' intercepts the realized `mu_0 + d_trt + tau * z`). `"arm"` sums the
#' aggregate rows of each arm, a study by treatment cell, whatever the
#' intercepts; `"aggregate"` sums all of them. An arm whose intercept no other
#' arm informs (every aggregate arm under study intercepts) is then left to its
#' prior when held out, as the comparator arm of two-treatment data is, and
#' its Pareto k is usually above 0.7. This holds under `"observation"` too
#' for an aggregate arm of one row. These units, and [calculate_dic()], read
#' the terms conditional on the realized intercepts under every intercept
#' mode; only the study unit under hierarchical intercepts integrates them.
#'
#' `unit = "study"` holds out each study, its patients and its aggregate rows,
#' as one unit. Its target is `log p(y_j | y_-j)`, the predictive density of
#' the study's data from the posterior without it, which integrates the
#' study's intercepts over what the other studies say about them. That is a
#' prediction from the other studies under `intercepts = "treatment"` and
#' `"hierarchical"`, and only when every treatment has arms in two or more
#' studies: the target is a study of treatments that other studies have
#' already seen, a choice that sets the replication requirement.
#' * Under `intercepts = "treatment"` a study's term is the sum
#'   `l_j = sum_i log p(y_i | mu_a(i), beta, ...)` of the stored terms of its
#'   rows. A treatment's intercept is shared by its studies, so the
#'   treatment's other studies inform it.
#' * Under `intercepts = "hierarchical"` each study's intercepts are
#'   integrated over the between-study distribution, and the target is the
#'   prediction for a new study of the same treatments, with intercepts drawn
#'   from `N(mu_0 + d_trt, tau^2)`; a message says so. For a draw `psi` of
#'   every parameter, the study's term is `log L_j(psi)`, with
#'   `L_j(psi) = prod_a integral phi(z) exp(sum_{i in a} log p(y_i |
#'   mu_0 + d_trt[t(a)] + tau z, psi)) dz`, one integral for each arm `a` of
#'   the study: the arms' standardized deviations `z_mu` are independent, and
#'   each row's term reads its own arm's intercept only. PSIS-LOO uses the
#'   ratios `1 / L_j(psi)` on the stored draws, the Pareto k and the
#'   relative efficiency are those of these ratios and terms, and WAIC reads
#'   the same `log L_j`. The stored terms themselves condition on the study's
#'   realized intercepts, and importance sampling of their sum does not
#'   reliably reach that target: the more a study informs its intercepts, the
#'   heavier the tail of the ratios. As an example, for a normal outcome with
#'   known SD `sigma`, `n_j` patients and between-study SD `tau`, with the
#'   slopes and hyperparameters held fixed, the ratio `1 / p(y_j | mu_j)` has
#'   the Pareto tail index `k = I_j / (I_j + 1 / tau^2)`, with
#'   `I_j = n_j / sigma^2` the study's information and `1 / tau^2` that of the
#'   between-study distribution, so its variance is infinite (`k` at or above
#'   0.5) when `n_j tau^2` is at or above `sigma^2`: from 16 patients at
#'   `tau = 0.25` and `sigma = 1`. Other families have other tails.
#'
#'   Each row's term at any intercept is the fit's own Stan program's
#'   `log_lik_ipd` or `log_lik_agd`, as mlumr installs it, bound to the data
#'   stored on the fit as for moment matching (see below), with every arm's
#'   `z_mu` set to its own quadrature node, so one evaluation of the program
#'   at every draw gives every row's term at its arm's node. No likelihood is
#'   written in R, and every observation model of the aggregate rows is read
#'   as the program reads it. The program must reproduce the pointwise log
#'   likelihood stored on the fit at its stored draws, to a relative error of
#'   1e-8; a fit it does not reproduce, a fit whose stored data lack a field
#'   the program declares, a fit sampled from a program the package no
#'   longer installs and a fit that does not store the draws of every
#'   parameter are refused by name. Fits from either engine and fits read
#'   back from disk need nothing more.
#'
#'   Each arm's integral is computed per draw on the log scale by an adaptive
#'   Gauss-Hermite rule of 25 nodes. The integrand is the arm's likelihood
#'   times the between-study density, so its mass sits near the arm's own
#'   posterior intercept, which may lie far in the tail of `phi` when the
#'   study informs its intercept well; the rule is centered and scaled at the
#'   mean and SD of a normal fitted to the integrand by Newton steps with
#'   central differences, starting from the posterior mean and SD of the
#'   arm's intercept, and refined by Newton steps safeguarded by bisection,
#'   which find the mode once it is bracketed; an arm whose mode is not found
#'   within 100 rounds is refused by study, never integrated silently. The
#'   rule is checked at every draw and arm against a rule of 13 nodes at the
#'   same center and scale. Unless every arm's log likelihood is concave in
#'   its intercept (binary patients, normal rows under the identity link,
#'   Poisson and negative binomial patients and rows, exact rows under
#'   logit, survival patients without delayed entry or under proportional
#'   hazards), the integrand is also scanned outside the rule's span: at
#'   nine points from `z = -8` to 8 where the arm's likelihood is unimodal
#'   (one binomial row at averaged probabilities, normal rows under the log
#'   link), and otherwise (survival pseudo-individuals, several averaged
#'   rows in an arm, exact rows under probit or cloglog, a joint subgroup
#'   arm, delayed entry beyond proportional hazards) at a step of twice the
#'   width of the mode found, so that a mode as wide as that holding 1e-10
#'   of the integral cannot fall between two points; such an arm whose scan
#'   would take more than 400 evaluations is refused by study. An arm that
#'   fails a check, with a second mode or a side that falls off more slowly
#'   than the rule's normal, is integrated by a composite Gauss-Legendre
#'   rule halved until it agrees with its doubled rule to a relative 1e-10,
#'   and refused by study if it does not converge. The rule is exact for a
#'   normal outcome (agreeing with the closed form to rounding); over binary
#'   arms of 1 to 5000 patients with `tau` up to 6 the largest error of an
#'   arm's log integral at one draw is 5e-11, and over 564 integrands of the
#'   families above, of one or two modes, 1.4e-10. A study's term is a
#'   monotone mean of the draws' `L_j` that does not change when every
#'   `L_j` is multiplied by one constant, so an error of at most `e` in every
#'   draw's `log L_j` moves it by at most about `e` (for PSIS-LOO, as long
#'   as the Pareto smoothing does not change), far below the Monte Carlo
#'   error of the criterion: 0.02 to 0.3 per study in the fits measured.
#'   The cost is about 44 evaluations of the program at every draw for fits
#'   whose arms are log-concave, about 59 where the arms' likelihoods are
#'   unimodal, and 140 to 420 where the finer scan is needed, plus 300 to
#'   900 evaluations of the draws of an arm sent to the composite rule; the
#'   draws whose mode takes longer to find cost more rounds of three
#'   evaluations of those draws only. The finer scan makes the study unit
#'   about three times as slow on arms of survival pseudo-individuals, and
#'   about seven times on arms of two averaged binary rows, as without the
#'   checks. The width the scan's step follows bounds every mode's width
#'   under proportional hazards and for count terms, where it is proven; for
#'   the other arms that get the finer scan it is the same formula, without
#'   that proof. A further mode beyond a found mode that lies far from
#'   `z = 0`, on its side away from 0, is not looked for.
#' * Under `intercepts = "study"` a study's intercepts are informed by that
#'   study alone, so the target would be a prediction from the intercept
#'   prior. Refused.
#' * A treatment with one study leaves its intercept (under hierarchical
#'   intercepts its `d_trt`, or `mu_0` for the first treatment) to its prior
#'   when that study is held out. Refused.
#' * Aggregate rows read with `agd_likelihood = "binomial2"` or
#'   `"binomial_moments"` have likelihood zero for some parameter values, so
#'   without a refit LOO is refused on every unit (see above). With
#'   `moment_match = list(refit = "flagged")` or unit numbers, each study
#'   that holds such a row is scored by a refit without the study, as an
#'   arm or a row is, and a study of patients only keeps its PSIS or
#'   matched term. [calculate_waic()] refuses the study unit, since WAIC
#'   reads the full posterior only and the posterior without a study can
#'   reach values at which its rows cannot occur.
#' * For two-treatment data a study is a `study` label of [set_ipd()] or
#'   [set_agd()]: its patients and its aggregate rows (or pseudo-individuals)
#'   are held out together, and a label both sources use is one study. Such
#'   a fit gives each source one intercept, which the source's studies
#'   share, so leaving one study out leaves out some of the rows that inform
#'   that intercept and the source's other studies still inform it: the
#'   held-out study is predicted from them, as under treatment intercepts.
#'   Every source with rows must hold two or more studies; a source of one
#'   study would be predicted from its intercept's prior and is refused.
#'   The unit's term is the sum of its rows' terms, with the weights and tie
#'   multiplicities of the other units, and moment matching and the refit
#'   (below) take it as they take any unit.
#'
#' Under treatment intercepts, with the intercept prior `N(m, s^2)`, the
#' normal calculation above gives `k = n_j / (n_t + sigma^2 / s^2)`, with `n_t` the
#' patients of the study's treatment; its limit under a flat prior is
#' `n_j / n_t`, the study's share of its treatment's patients, so a study
#' that holds most of a treatment's data still has a high k. Replication
#' does not bound k: with the slopes estimated jointly, a study with few
#' patients can still have high leverage on a slope. A slope that mainly the
#' held-out study informs, a relaxed slope of its group or a shared slope
#' when it is the only patient-level study, is then informed by the
#' aggregate rows and its prior alone; its Pareto k shows it.
#'
#' Every unit scores the model with its priors as they were resolved on the
#' full data. A default prior of a normal fit is scaled by the outcome SD of
#' all the patient-level data, the held-out study's included, so the score is
#' not that of refitting the whole procedure without the study; to evaluate
#' the procedure, refit each fold with the priors resolved on its own
#' training data.
#'
#' **Survival fits.** The comparator enters as reconstructed pseudo-IPD, so
#' under `unit = "observation"` each comparator unit is one pseudo-individual
#' and the criteria are optimistic relative to leaving out the comparator arm.
#'
#' **Moment matching.** With `moment_match = TRUE` the PSIS-LOO above is
#' computed first; then each unit whose Pareto k is above the threshold,
#' `min(0.5, 1 - 1 / log10(S))` for `S` draws unless `k_threshold` sets it,
#' is matched by implicitly adaptive importance sampling (Paananen, Piironen,
#' Buerkner and Vehtari 2021, Statistics and Computing 31, 16), as mlumr
#' implements it. The draws are moved toward the posterior without that unit
#' by affine steps that give them the importance weighted mean, scales or
#' covariance, in the unconstrained space; a step is kept when it lowers the
#' Pareto k of the moved draws. A step whose map cannot be built or whose
#' weights cannot all be evaluated at the moved draws is a failed candidate,
#' counted and not kept, never read as a weight of zero. With `split`, the
#' estimate reads the first half of each chain's draws moved and the others
#' as they are, weighted by the mixture of the two densities in the shares
#' of moved and unmoved draws. Matching stops when the k of the weights the
#' estimate uses is at or below the threshold, when no step lowers the k, or
#' after `max_iters` kept steps. The weights need the posterior density and the
#' unit's likelihood at the moved draws. Both are
#' evaluated by the fit's own Stan program as mlumr installs it, bound to the
#' data stored on the fit without sampling: its log density, with the log
#' Jacobian of the parameter transforms, and its generated quantities
#' `log_lik_ipd` and `log_lik_agd` at each moved draw. No likelihood is
#' written in R. A unit's term is the sum of its observations' terms, as
#' above, so every unit is matched as it is defined here; under
#' `unit = "study"` with hierarchical intercepts a study is matched on its
#' integrated term, evaluated at the moved draws by the same quadrature, so
#' each move costs the quadrature's evaluations of the program instead of
#' one. The draws and data
#' stored on the fit are all it needs, so it works for fits made with either
#' engine and for fits read back from disk, without CmdStan's output files.
#' Before matching, the program must reproduce the pointwise log likelihood
#' and the log density (`lp__`) stored on the fit at its stored draws, to a
#' relative error of 1e-8; a fit made by another version of the program, a
#' fit whose stored data lack a field the installed program declares, a fit
#' sampled from a program the package no longer installs, a fit that does
#' not store the draws of every parameter, and a fit that does not store
#' `lp__` are refused by name.
#'
#' Moment matching repairs the importance weights of influential units, whose
#' posterior without them is close to the full posterior but away from its
#' bulk. A Pareto k at or below the threshold after matching shows that the
#' weights of the moved draws have a tail that can be smoothed; it does not
#' show that those draws cover the posterior without the unit, so the
#' estimate of a unit whose removal moves the posterior far can be off,
#' usually too high, with a low k. Where a matched unit could change a
#' conclusion, refit without it, which samples that posterior directly. The
#' moved draws are fitted to the same draws they are weighted on, in every
#' direction of the parameter space at once, and the k is read on those
#' draws, so it is optimistic. In simulated survival fits with an M-spline
#' baseline per treatment (26 parameters), matched estimates of arms that
#' move the comparator intercept and the spline far were on average 0.05 to
#' 0.31 too high at 2000 draws, under every optimization and at every k after
#' matching, and the error fell slowly with the number of draws (for the
#' worst arm, from 0.24 at 2000 draws to 0.13 at 16000); in a conjugate
#' normal posterior of 26 parameters whose leave-one-out posterior moves one
#' coordinate by 2.5 SDs and doubles its SD, matching ended at a k of at most
#' 0.5 in 389 of 400 runs of 2000 draws, with a mean error of +0.065, and 144
#' of those 389 maps gave a k above 0.5 on fresh draws.
#'
#' Matching does not change what is estimated either: a unit that alone
#' informs some parameter (the comparator evidence of two-treatment data
#' under `"arm"` or `"aggregate"`, which alone informs the comparator
#' intercept, and under `"observation"` too when that evidence is one
#' aggregate row or one joint cohort) is predicted from that parameter's
#' prior when held out, and matching can at best estimate that prediction,
#' often with a Pareto k that stays high. The k need not stay high: the moved
#' draws stay where the unit's likelihood is, and their weights can look
#' regular while they miss part of the prior's mass. In simulated
#' two-treatment fits whose one comparator record was one aggregate row or
#' one joint cohort, matching ended below the threshold in five of sixteen
#' fits, at a k of 0.32 to 0.44, with estimates 0.05 to 0.28 above the exact
#' leave-one-out density, and above it in the others, with estimates 2 to
#' 3.4 above. Units that alone inform a parameter are flagged. A
#' unit is a sole informer of a parameter when leaving it out removes every
#' likelihood term that depends on that parameter, so that the parameter's
#' leave-one-out posterior is its prior given the others: it holds every
#' patient and aggregate row of an intercept, of a slope parameter (under
#' `model = "relaxed"`, a treatment's slopes), of a baseline shape group of
#' a survival fit (its shapes or its spline coefficients, as `aux_by` groups
#' the arms), of a study effect under hierarchical intercepts, of a
#' treatment's mean intercept or the between-study SD there, or every
#' patient of a normal fit's residual SD or of a negative binomial
#' dispersion, or, in an ordered fit, every patient and aggregate row with
#' patients in a reported group next to a cut point of a set (`cutpoints`).
#' It is the sole informer of a slope also when the rows left cannot tell
#' that slope from the intercepts or the other slopes, as for one patient
#' whose covariate value alone differs from everyone else's.
#' This is read from the layout the program reads, for every
#' `unit`; under `unit = "study"` with hierarchical intercepts a study's
#' intercepts are integrated, so its study effects are not counted. The
#' Pareto k cannot see it: the importance weights are judged on draws that,
#' however they are moved, stay in the full posterior's support for that
#' parameter and never spread over its prior. A flagged matched unit keeps
#' its estimate, which is not changed, and is named in the message with the
#' parameters it alone informs and the remedies (an exact refit without it;
#' under hierarchical intercepts, for a unit inside a study, `unit =
#' "study"`, which integrates the study's intercepts and refuses, naming the
#' study, an integral its quadrature check cannot confirm). Nor
#' does it apply to rows whose likelihood can be zero, which are refused
#' above.
#'
#' Every matched unit carries a qualifier, its `status`, the first that
#' applies: `"sole informer"` (it alone informs a parameter), `"high k"` (its
#' k after matching is above the threshold) or `"matched"`, and
#' `"refitted"` once a refit without it (below) replaced its estimate; none
#' is called reliable. A message gives the number of units above the threshold before
#' and after matching, names those still above it, any unit whose split
#' estimate failed (its estimate is then that of the moved draws alone) and
#' any whose last split weights have a higher k than an earlier split of the
#' same unit, and ends with the counts by status, the two sentences above on
#' what the k shows, and the note on sole informers; the result has class
#' `mlumr_psis_loo` before `psis_loo`, and prints the same note after loo's
#' output. [compare_models()] repeats the statuses of each fit it ranks
#' (see there).
#' A matched unit's Pareto k is that of the weights its
#' estimate uses: the split weights when the split is used. Its
#' `mcse_elpd_loo` is `NA`, and so is the total Monte Carlo SE that `print()`
#' shows: in simulated fits with a known leave-one-out density, the
#' delta-method SE of a matched unit described
#' its error only when the unit's Pareto k after matching was at most 0.5,
#' and understated it above. The result has an element `moment_match`, a data
#' frame with one row per matched unit: `unit` (its index), `label`,
#' `status`, `k_before` (its Pareto k before matching), `k` (the reported
#' k), `k_moved` (the k of the last kept move of all draws), `k_split` (of
#' the last split weights formed, `NA` when none was) and `k_split_best` (the
#' lowest k of the split weights formed on the way), `split_used`, `stop`
#' (why matching stopped: `"threshold reached"`, `"no step accepted"`,
#' `"iteration cap"`, or `"numerical failure"` when every candidate step of
#' the last round failed), `steps` (the steps kept, in order),
#' `failed_candidates`, `n_eff` and `n_eff_numerator` (the effective sizes of
#' the weights and of the weights times the unit's likelihood), `mcse_delta`
#' (the delta-method SE), `sole_informer` (the parameters the unit alone
#' informs, empty for none; see above), and the largest of four indicators
#' over the unit's parameters, each with where it is (`*_at`, the parameter
#' block and the coordinate). The indicators are read on the unconstrained
#' coordinates, with the QR rotation undone (the program's `allbeta`), and
#' cost no evaluation of the program: `shift_max`, the move of the mean by
#' the final map in full-posterior SDs, `(mean(T(u)) - mean(u)) / sd(u)`;
#' `log_scale_max`, the log ratio of the moved to the full SD; and of the
#' sample the estimate reads, weighted, against the moved draws,
#' `resid_mean_max`, the weighted mean minus the moved mean in moved SDs, and
#' `resid_log_sd_max`, the log ratio of the weighted to the moved SD. A large
#' shift says the unit is influential; a small one does not say it was moved
#' far enough. The same four for each parameter block are in the element
#' `moment_match_blocks`.
#'
#' Each matched unit costs up to `max_iters` kept steps. Each tries up to
#' three moves, and each move evaluates the program's log density and its
#' generated quantities at every draw; forming the split weights evaluates
#' the log density twice more and the generated quantities once. The
#' survival curves and restricted means
#' a survival program also writes are evaluated on the shortest grids it
#' accepts, since neither enters the log density nor the pointwise log
#' likelihood. One evaluation of both at 2000 draws took about 0.05 to 0.3
#' seconds for binary, normal, count and network fits of 200 to 300
#' patients, and 0.5 to 2.7 seconds for survival fits of 300 patients and
#' 300 pseudo-individuals; the units below the threshold cost nothing more.
#'
#' **Refitting without a unit.** The setting `refit` chooses units whose
#' leave-one-out density is estimated from the posterior without them,
#' sampled: `"none"` (default), `"flagged"` (every matched unit whose status
#' is not `"matched"`), or unit numbers (rows of the pointwise table; a unit
#' named below the threshold is matched first, so that its chains start from
#' moved draws). The fit's own installed program is sampled on the data
#' stored on the fit with the unit's likelihood terms taken out and nothing
#' else changed: a patient's and an aggregate row's entries are dropped, a
#' joint cohort's margins are set to zero, a tied pseudo-individual is taken
#' off its retained row's multiplicity, and a survival arm keeps its own row,
#' so the spline basis and knots, the centering, the integration points, the
#' QR rotation, the priors as resolved on the full data and the layout are
#' those of the fit; under `unit = "study"` with hierarchical intercepts the
#' study's term stays integrated over the between-study distribution. Before
#' sampling, the full program's log density minus that of the program
#' without the unit must equal the sum of the unit's terms, up to one
#' constant, at 20 stored draws (relative error 1e-8), or the unit is not
#' refitted. `refit_chains` chains of `refit_iter` iterations start at
#' distinct moved draws of the unit and, for the last chain, at a point
#' twice as far from their mean as another moved draw; the sampler uses
#' `refit_adapt_delta` (by default the fit's `adapt_delta`), the fit's
#' `max_treedepth`, and `refit_seed`. The chains must have no divergent
#' transition and none at the largest tree depth, and every parameter a
#' rank-normalized Rhat of at most 1.01 and bulk and tail effective sizes of
#' at least 400. This is stricter than [check_diagnostics()], which reports
#' divergent transitions of a fit with a warning and leaves the fit to be
#' used: a refit runs inside `calculate_loo()`, where no such warning
#' reaches the user, and its one product replaces an estimate that was
#' already in doubt, so a refit with a divergent transition is declined, by
#' name, and the message says to raise `refit_adapt_delta`. The unit's log predictive density
#' `log m`, `m = E_h[L]` with `h` the posterior without it and `L` its
#' likelihood, is then the plain mean `log mean(L)` over the refit's draws
#' when its Monte Carlo SE (from the relative efficiency of `L` over the
#' chains, divided by the mean) is at most 0.02, the Pareto k of the largest
#' values of `L` at most 0.7, and no chain's estimate further from the
#' pooled one than four SEs of one chain; otherwise the bridge of Meng and
#' Wong (1996, Statistica Sinica 6, 831) between the full posterior's stored
#' draws (`f`, proportional to `h L`) and the refit's, the `m` that solves
#' `mean_h[s_f L / (s_f L + s_h m)] = mean_f[s_h m / (s_f L + s_h m)]` with
#' `s_f` and `s_h` the shares of the two samples' effective sizes, when its
#' SE (Fruhwirth-Schnatter 2004, with each sample's effective size from the
#' serial correlation of its own bridge terms at the estimate, by chain) is
#' at most 0.05, the effective sizes of
#' both of its terms are at least 100, the Pareto k of its terms is at most
#' loo's threshold for the fit's draws, `min(1 - 1 / log10(S), 0.7)`, and its
#' fixed-point iteration met its tolerance within 1000 iterations (a bridge
#' that did not converge is never accepted); the plain mean's k is held to
#' the same threshold. A unit that passes gets that estimate and its Monte
#' Carlo SE in the pointwise table and status `"refitted"`. Its estimate no
#' longer rests on importance weights of the stored draws, so the Pareto k
#' and effective size that loo's methods read (`diagnostics$pareto_k`,
#' `diagnostics$n_eff` and the pointwise `influence_pareto_k`) become those
#' of the estimate it reports: for the plain mean, of the largest values of
#' `L` over the refit's draws; for a unit refitted through the bridge, where
#' the plain mean was poorly estimated, the bridge's own diagnostic, the k
#' of its terms, which is no k of importance weights. Held to the threshold,
#' a refitted unit is never counted among high k values by `print()`,
#' [loo::pareto_k_table()] or [loo::loo_compare()], whose methods all read a
#' number there (loo counts a model's high k without dropping a missing
#' value, so a missing k would hide that model's other high k units).
#' Matching's k stays in `moment_match$k` and in the refit record as
#' `matched_k`. One that fails a check keeps its matched estimate and
#' status, and the message names it with the reason. The element `refit`
#' has one row per unit tried: the result, the method, the estimate with its
#' SE, k and effective size, the matched estimate and k, the sampler's
#' diagnostics, the plain mean with its SE, k and the spread of the chains'
#' estimates, the bridge with its SE, k, whether it converged, its
#' iterations and last change, its overlap and the effective sizes of its
#' terms, the deviation of the identity, and the seconds.
#' A unit that alone informs a parameter with a proper prior can be refit:
#' the parameter is sampled from its prior, where the unit's
#' likelihood is mostly small, so the plain mean of `L` has a heavy tail and
#' the bridge little overlap, and the unit is often not refitted. In
#' simulated survival fits of three treatments, refits of ten arms at the
#' defaults agreed with long references within 0.06, where matching had
#' been off by up to 0.40; strongly conflicting aggregate rows, whole studies
#' and units that alone inform a parameter were not refitted. A refit
#' costs about one fit of the model with `refit_chains` chains of
#' `refit_iter` iterations, plus one evaluation of the program's generated
#' quantities at each of its draws.
#'
#' **Units without a score.** The posterior without a unit can be improper
#' where that of the fit is proper: when the unit is an arm whose intercept
#' has a [prior_flat()], or when the other patients of a very small design are
#' fitted exactly and nothing keeps the residual SD, or the scale of a
#' log-normal survival model, away from zero. The unit then has no
#' leave-one-out predictive density, although importance sampling returns a
#' number for it. Each unit is judged as [mlumr()] judges the data of a fit.
#' One that fails has missing scores and an infinite Pareto k, is neither
#' matched nor refitted, and is named in a warning; the totals are then
#' missing too.
#'
#' **Sharing and comparing scores.** The returned object holds the scores
#' only. Objects from mlumr 0.2.2 also carry a `yhash` attribute holding the
#' scored outcomes, or the survival times and event indicators; remove it with
#' `attr(x, "yhash") <- NULL` before sharing such an object. Without it,
#' [loo::loo_compare()] gets no check from mlumr that two objects score the
#' same data; [compare_models()] checks that on the fits.
#'
#' A fit with `agd_likelihood = "binomial2"` is refused here unless a refit
#' is asked for (see above).
#' The message [calculate_waic()] and [calculate_dic()] give for it, that
#' its aggregate rows are scored by the two-parameter binomial approximation
#' and not comparable with binomial rows, applies to its scores taken out of
#' the package too, ranked by hand or by [loo::loo_compare()]. Where every aggregate row has equal integration
#' points, the two likelihoods are the same function and, at the same
#' parameter draws, the saved scores agree to rounding, not exactly: the two
#' formulas round differently, and at 32 equal logits of -35 and `n = 1e9` a
#' row's log scores differ by 2e-7. Two fits differ further by Monte Carlo
#' error, as any two fits do. [compare_models()] refuses the pair either
#' way, by the likelihood's name.
#'
#' @param object An `mlumr_fit` object.
#' @param unit The pointwise unit, for every family: `"observation"` (default;
#'   one index patient or one aggregate row, or for a survival fit one
#'   reconstructed comparator pseudo-individual), `"arm"` (the aggregate terms
#'   summed within each comparator arm, so each arm is one held-out unit), or
#'   `"aggregate"` (all aggregate terms summed into one unit). The patients
#'   stay one unit each. A two-treatment fit has one comparator arm, so `"arm"`
#'   and `"aggregate"` give the same result. A grouped aggregate unit usually
#'   has a Pareto k above 0.7, because leaving out the comparator evidence
#'   moves the posterior far; read the criterion as a rough check. For fits to
#'   data with more than two treatments or studies, also `"study"` (each
#'   study's patients and aggregate rows held out as one unit), under
#'   treatment or hierarchical intercepts with two or more studies of every
#'   treatment; under hierarchical intercepts each study's intercepts are
#'   integrated over the between-study distribution (see the note on such
#'   data). For two-treatment data `"study"` holds out each `study` label
#'   of the sources, when every source holds two or more. A fit without
#'   patients refuses `"aggregate"`, whose one unit would hold all of its
#'   data.
#' @param ... Further arguments passed to [loo::loo()]; `r_eff` is computed
#'   from the fit's chains.
#' @param survival_unit Deprecated; use `unit`.
#' @param moment_match `FALSE` (default), `TRUE`, or a named list of settings
#'   of moment matching, which means `TRUE` with them: `k_threshold` (the
#'   Pareto k above which a unit is matched and at which matching stops;
#'   `min(0.5, 1 - 1 / log10(S))` for `S` draws), `max_iters` (30), `split`
#'   (`TRUE`), `cov` (`TRUE`), `refit` (`"none"`, `"flagged"` or unit
#'   numbers: the units to refit without their data), `refit_chains` (4),
#'   `refit_iter` (2000, half of them warmup), `refit_seed` and
#'   `refit_adapt_delta` (the fit's `adapt_delta`). See the note on moment
#'   matching. Given after `...`, by its full name.
#'
#' @return An object of class `psis_loo` (see [loo::loo()]).
#' @export
#' @examples
#' \dontrun{
#' loo_spfa <- calculate_loo(fit_spfa)
#' print(loo_spfa)
#'
#' # Hold out all of the aggregate evidence as one unit
#' calculate_loo(fit_spfa, unit = "aggregate")
#'
#' # Move the draws of the units with a high Pareto k
#' calculate_loo(fit_spfa, moment_match = TRUE)
#' calculate_loo(fit_spfa, moment_match = list(k_threshold = 0.7))
#' }
calculate_loo <- function(object,
                          unit = c("observation", "arm", "aggregate", "study"),
                          ...,
                          survival_unit = NULL,
                          moment_match = FALSE) {
  .refuse_imputed(object, "calculate_loo")
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("The 'loo' package is required for calculate_loo(). ",
         "Install with install.packages('loo').", call. = FALSE)
  }
  settings <- .moment_match_settings(moment_match)
  unit <- .resolve_loo_unit(unit, survival_unit, missing(unit))
  # A study unit that no estimator can score is refused for that reason
  # first. Units whose likelihood can be zero are then scored by a refit
  # when one is asked for; importance sampling is never used for them.
  if (identical(unit, "study")) .stop_study_unit(object, "calculate_loo()")
  if (!.refit_requested(settings)) {
    .refuse_zero_support_loo(object, "calculate_loo()", unit = unit)
  }
  if (!is.null(object$joint_pool)) {
    if (!is.null(settings)) {
      stop("Moment matching moves the draws of one program fit; a fit pooled ",
           "over the nodes of an estimated correlation has three. Call ",
           "calculate_loo() without `moment_match`, or on a node fit in ",
           "`fit$joint_pool$fits`. A node fit's leave-one-out holds that ",
           "node's correlation fixed, so it describes that node's model, not ",
           "the pooled one.", call. = FALSE)
    }
    return(.joint_pooled_loo(object, unit, ...))
  }
  groups <- .log_lik_units(object, unit)$groups
  improper <- .improper_without(object, groups)
  out <- if (!is.null(settings)) {
    .loo_moment_match(object, unit, settings, ..., improper = improper)
  } else {
    log_lik <- .log_lik_by_unit(object, unit)
    r_eff <- .relative_eff_from_log_lik(log_lik, .chain_id(object))
    loo::loo(log_lik, r_eff = r_eff, ...)
  }
  .loo_mark_improper(out, object, unit, groups, improper)
}


#' LOO of a fit pooled over the nodes of an estimated correlation
#'
#' The pooled posterior is the mixture of the node posteriors at the rule's
#' weights `w_k`, so the leave-one-out predictive density of a unit is the
#' mixture of the nodes' (each node's posterior given the other units,
#' weighted by `w_k` times its marginal likelihood of them, is approximated
#' by the prior weight `w_k`, as the pooling itself does):
#' `elpd_i = log(sum_k w_k exp(elpd_loo_i,k))`, with `elpd_loo_i,k` the
#' PSIS-LOO term of node `k`. The in-sample term is mixed the same way,
#' `lpd_i = log(sum_k w_k exp(lpd_i,k))`, and `p_loo_i = lpd_i - elpd_i`.
#' The Pareto k of each unit is the largest of the three nodes' and its
#' effective size the smallest; each node's k are kept in the attribute
#' `pareto_k_nodes`, and the node objects, with their smoothed weights, in
#' `node_loo`.
#' @noRd
.joint_pooled_loo <- function(object, unit, ...) {
  nodes <- object$joint_pool$nodes
  fits <- lapply(object$joint_pool$fits, function(f) {
    f$joint_pool <- NULL
    f
  })
  per <- lapply(fits, calculate_loo, unit = unit, ...)
  w <- nodes$weight
  mix <- function(col) {
    v <- vapply(per, function(l) l$pointwise[, col], numeric(nrow(per[[1L]]$pointwise)))
    v <- matrix(v, ncol = length(per))
    m <- apply(v, 1L, max)
    m + log(as.vector(exp(v - m) %*% w))
  }
  elpd <- mix("elpd_loo")
  lpd <- {
    v <- vapply(per, function(l) {
      l$pointwise[, "elpd_loo"] + l$pointwise[, "p_loo"]
    }, numeric(length(elpd)))
    v <- matrix(v, ncol = length(per))
    m <- apply(v, 1L, max)
    m + log(as.vector(exp(v - m) %*% w))
  }
  out <- per[[2L]]
  n <- length(elpd)
  k_nodes <- vapply(per, function(l) l$diagnostics$pareto_k, numeric(n))
  k_nodes <- matrix(k_nodes, nrow = n)
  out$pointwise[, "elpd_loo"] <- elpd
  out$pointwise[, "p_loo"] <- lpd - elpd
  out$pointwise[, "looic"] <- -2 * elpd
  if ("mcse_elpd_loo" %in% colnames(out$pointwise)) {
    out$pointwise[, "mcse_elpd_loo"] <- NA_real_
  }
  if ("influence_pareto_k" %in% colnames(out$pointwise)) {
    out$pointwise[, "influence_pareto_k"] <- apply(k_nodes, 1L, max)
  }
  out$diagnostics$pareto_k <- apply(k_nodes, 1L, max)
  for (f in intersect(c("n_eff", "r_eff"), names(out$diagnostics))) {
    out$diagnostics[[f]] <- do.call(pmin, lapply(per, function(l) {
      l$diagnostics[[f]]
    }))
  }
  # Smoothed weights belong to one node's draws; the mixture has none.
  out["psis_object"] <- list(NULL)
  est <- function(x) c(sum(x), sqrt(n * stats::var(x)))
  out$estimates["elpd_loo", 1:2] <- est(elpd)
  out$estimates["p_loo", 1:2] <- est(lpd - elpd)
  out$estimates["looic", 1:2] <- est(-2 * elpd)
  out$elpd_loo <- sum(elpd)
  out$p_loo <- sum(lpd - elpd)
  out$looic <- -2 * sum(elpd)
  out$se_elpd_loo <- out$estimates["elpd_loo", 2L]
  out$se_p_loo <- out$estimates["p_loo", 2L]
  out$se_looic <- out$estimates["looic", 2L]
  attr(out, "pareto_k_nodes") <- k_nodes
  attr(out, "node_loo") <- per
  out
}

#' Refuse WAIC and DIC of a fit pooled over an estimated correlation
#'
#' Both read one posterior's pointwise terms: WAIC a mean and a variance of
#' each unit's log density over the draws, DIC the variance of the
#' deviance. Over the mixture of three node posteriors those mix the
#' spread between the nodes, which the pooling puts in on purpose, with the
#' spread of each, so neither has its meaning; LOO is mixed by node.
#' @noRd
.refuse_joint_pooled <- function(object, what) {
  if (is.null(object$joint_pool)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s() is refused for a fit pooled over the three nodes of an estimated ",
    "latent correlation: WAIC and DIC read the spread of one posterior's ",
    "log likelihood, and the pooled draws hold the spread between the ",
    "nodes as well, which they would count as model complexity. Use ",
    "calculate_loo(), which mixes the nodes' leave-one-out densities, or ",
    "give the correlation in add_integration(cor = ...) for one fit."
  ), what), call. = FALSE)
}

#' Warn that survival LOO/WAIC pointwise units are reconstructed pseudo-IPD
#'
#' Once per session; suppress with `options(mlumr.quiet_survival_loo = TRUE)`.
#' @noRd
.warn_survival_loo_unit <- function(object) {
  if (!identical(object$family, "survival")) return(invisible())
  if (isTRUE(getOption("mlumr.quiet_survival_loo", FALSE))) return(invisible())
  if (isTRUE(getOption("mlumr.survival_loo_warned", FALSE))) return(invisible())
  warning(
    "Survival LOO/WAIC: the comparator AgD enters as reconstructed pseudo-IPD, ",
    "so each AgD pointwise unit is one pseudo-individual and the criteria are ",
    "optimistic relative to leaving out the comparator arm. Treat them as a ",
    "rough check. Suppress with `options(mlumr.quiet_survival_loo = TRUE)`.",
    call. = FALSE
  )
  options(mlumr.survival_loo_warned = TRUE)
  invisible()
}


#' Note that two-parameter binomial rows score the approximation
#'
#' Once per session: the pointwise log likelihood of an aggregate row of
#' `agd_likelihood = "binomial2"` is that of the published approximation,
#' whose count probabilities can sum to less than one.
#' @param models A list of fits.
#' @noRd
.note_binomial2_scores <- function(models) {
  if (!any(vapply(models, .scores_binomial2, logical(1)))) {
    return(invisible())
  }
  if (isTRUE(getOption("mlumr.binomial2_scores_noted", FALSE))) {
    return(invisible())
  }
  message("The aggregate rows of agd_likelihood = \"binomial2\" are scored ",
          "by the two-parameter binomial approximation, whose count ",
          "probabilities can sum to less than one: their pointwise log ",
          "likelihoods are scores of the approximation, not comparable with ",
          "those of a fit whose rows are binomial.")
  options(mlumr.binomial2_scores_noted = TRUE)
  invisible()
}

#' The aggregate likelihood of a fit whose rows can have likelihood zero
#'
#' The two-parameter binomial (code 2) is zero where the effective number of
#' patients falls below the events, and the two-moment count model (code 5)
#' at its variance floor for every count but two. A held-out row's
#' likelihood is then zero on part of the posterior without it, a region the
#' full posterior does not contain.
#' @param object An `mlumr_fit` object.
#' @return `"binomial2"`, `"binomial_moments"` or `NULL`.
#' @noRd
.zero_support_likelihood <- function(object) {
  code <- object$stan_data$agd_family
  if (length(code) == 1L && !is.na(code) && code %in% c(2L, 5L)) {
    return(names(.binary_agd_codes)[match(code, .binary_agd_codes)])
  }
  lik <- object$likelihood[["agd"]]
  if (length(lik) == 1L && lik %in% c("binomial2", "binomial_moments")) {
    return(lik)
  }
  NULL
}

#' Where the likelihood of `.zero_support_likelihood()` is zero
#' @noRd
.zero_support_where <- function(name) {
  if (identical(name, "binomial2")) {
    "where the effective number of patients falls below the events"
  } else {
    "at the variance floor, where only two counts are possible"
  }
}

#' Stop PSIS-LOO of a fit whose aggregate rows can have likelihood zero
#'
#' On every unit and for both data shapes: `E_full[1 / p(y_B | theta)]`
#' equals `Pr_-B(p(y_B | theta) > 0) / p(y_B | y_-B)` for a held-out block
#' `B`, so where the posterior without `B` reaches values at which `B`
#' cannot occur the estimate overstates the predictive density, and the
#' importance ratios, read on the full posterior's draws, do not show it.
#' @param object An `mlumr_fit` object.
#' @param caller The function refusing, as `"name()"`.
#' @param label How to name the fit in the message.
#' @noRd
.refuse_zero_support_loo <- function(object, caller, label = "this fit",
                                     unit = "observation") {
  name <- .zero_support_likelihood(object)
  if (is.null(name)) return(invisible())
  stop(sprintf(paste0(
    "%s cannot compute PSIS-LOO for %s on `unit = \"%s\"`: its aggregate ",
    "rows are read with agd_likelihood = \"%s\", whose likelihood is zero ",
    "%s. A unit's likelihood is then zero on part of the posterior without ",
    "it, which importance sampling from the full posterior, with or without ",
    "moment matching, cannot see and the Pareto diagnostic does not flag. ",
    "Fit the rows with the plain binomial ",
    "(agd_likelihood = NULL), or with agd_likelihood = \"binomial_exact\" ",
    "for rows given as strata; use WAIC or DIC, which read the full ",
    "posterior and so do not estimate leave-one-out prediction for these ",
    "rows; or score each unit that holds such a row by a refit without it, ",
    "moment_match = list(refit = \"flagged\"), which samples the model once ",
    "per such unit."
  ), caller, label, unit, name, .zero_support_where(name)), call. = FALSE)
}


#' Stop WAIC on the study unit of a fit whose rows can have likelihood zero
#'
#' The other units are kept with the warning of `.warn_zero_support_waic()`;
#' the study unit was refused from the start. LOO with a refit scores it.
#' @param object An `mlumr_fit` object.
#' @param caller The function refusing, as `"name()"`.
#' @param label How to name the fit in the message.
#' @noRd
.refuse_zero_support_waic_study <- function(object, caller,
                                            label = "this fit") {
  name <- .zero_support_likelihood(object)
  if (is.null(name)) return(invisible())
  stop(sprintf(paste0(
    "%s cannot compute WAIC for %s on `unit = \"study\"`: its aggregate rows ",
    "are read with agd_likelihood = \"%s\", whose likelihood is zero %s. ",
    "WAIC reads the full posterior only, and the posterior without a study ",
    "can reach values at which the study's rows cannot occur, so WAIC is not ",
    "an estimate of the held-out study's predictive density. Fit the rows ",
    "with the plain binomial (agd_likelihood = NULL) or with agd_likelihood ",
    "= \"binomial_exact\", or score each study by calculate_loo(unit = ",
    "\"study\", moment_match = list(refit = \"flagged\")), which refits the ",
    "model without each study that holds such a row."
  ), caller, label, name, .zero_support_where(name)), call. = FALSE)
}


#' Whether a refit was asked for in the settings of `moment_match`
#' @noRd
.refit_requested <- function(settings) {
  r <- settings[["refit"]]
  !is.null(settings) && !is.null(r) && !identical(r, "none")
}

#' Warn that WAIC of such a fit is not a leave-one-out estimate for its rows
#' @param object An `mlumr_fit` object.
#' @noRd
.warn_zero_support_waic <- function(object) {
  name <- .zero_support_likelihood(object)
  if (is.null(name)) return(invisible())
  warning(sprintf(paste0(
    "WAIC of this fit is not an estimate of leave-one-out prediction for its ",
    "aggregate rows: they are read with agd_likelihood = \"%s\", whose ",
    "likelihood is zero %s, and the posterior without a row can reach ",
    "values at which the row cannot occur, which the full posterior that ",
    "WAIC reads does not contain."
  ), name, .zero_support_where(name)), call. = FALSE)
}

#' Does a fit score its aggregate rows by the two-parameter binomial?
#' @noRd
.scores_binomial2 <- function(object) {
  identical(object$likelihood[["agd"]], "binomial2") ||
    isTRUE(object$stan_data$agd_family == 2L)
}

#' Resolve the pointwise unit from `unit` and its deprecated alias
#'
#' `survival_unit` is the old name of `unit`. Alone it is used, with a
#' deprecation warning on every call; together with `unit` it is refused, since
#' the two could disagree. Partial matching is kept, as `match.arg()` allowed it
#' for the old name.
#' @param unit The `unit` argument as the caller's function received it.
#' @param survival_unit The deprecated alias, or `NULL`.
#' @param unit_missing Whether the caller omitted `unit`.
#' @return One of `"observation"`, `"arm"`, `"aggregate"` or `"study"`.
#' @noRd
.resolve_loo_unit <- function(unit, survival_unit = NULL, unit_missing = TRUE) {
  if (!is.null(survival_unit)) {
    if (!unit_missing) {
      stop("`survival_unit` is the old name of `unit`; supply `unit` only.",
           call. = FALSE)
    }
    warning(warningCondition(
      paste0("`survival_unit` is deprecated and will be removed in a later ",
             "version. Use `unit`, which applies to every family."),
      class = c("mlumr_deprecated", "deprecatedWarning")
    ))
    unit <- survival_unit
  }
  match.arg(unit, c("observation", "arm", "aggregate", "study"))
}


#' Why a fit has no leave-one-study-out unit, or `NULL` when it has one
#'
#' The study unit targets `log p(y_j | y_-j)`, which integrates the study's
#' intercepts over what the other studies say about them. That is a
#' prediction from the other studies only when every treatment the study
#' holds has an arm in another study, and only under treatment intercepts
#' (the study's summed stored terms) or hierarchical intercepts (its terms
#' with the intercepts integrated over `N(mu_0 + d_trt, tau^2)`,
#' `.study_log_lik_integrated()`): study intercepts are informed by their
#' own study alone, so the target is a prediction from their prior.
#'
#' These reasons hold for every estimator, the refit included. A likelihood
#' that can be zero is not among them: it rules out the estimators that
#' read the full posterior (PSIS-LOO, moment matching, WAIC), which their
#' callers refuse, while a refit without the study scores it.
#' @param view The diagnostic view of an `mlumr_fit`.
#' @return A sentence, or `NULL`.
#' @noRd
.study_unit_refusal <- function(view) {
  if (!.is_network_data(view$data)) return(.two_treatment_study_refusal(view))
  intercepts <- view$layout$intercepts
  if (identical(intercepts, "study")) {
    return(paste0(
      "under intercepts = \"study\" each study's intercepts are informed by ",
      "that study alone, so leaving it out leaves them to their prior and ",
      "the criterion would score a prediction from the prior, not from the ",
      "other studies. The study unit is offered under intercepts = ",
      "\"treatment\" and \"hierarchical\"."
    ))
  }
  arms <- view$data$arms
  n_studies <- tapply(arms$study, arms$treatment,
                      function(s) length(unique(s)))
  single <- names(n_studies)[n_studies < 2L]
  if (length(single)) {
    return(sprintf(paste0(
      "%s %s only one study, so leaving it out leaves the treatment's ",
      "intercept to its prior: the criterion would score a prediction from ",
      "the prior. Every treatment needs arms in two or more studies."
    ), paste(single, collapse = ", "),
    if (length(single) == 1L) "has" else "have"))
  }
  NULL
}


#' Why a two-treatment fit has no leave-one-study-out unit, or `NULL`
#'
#' A two-treatment fit gives each source one intercept: the index patients
#' one, the comparator's aggregate rows (or pseudo-individuals) another. The
#' studies a source holds (the `study` column of [set_ipd()] or [set_agd()])
#' share that intercept, so leaving one study out leaves out some of the
#' rows that inform it, and the other studies of the same source still
#' inform it: the held-out study is predicted from the other studies, as
#' under treatment intercepts for data of the second shape. A source of one
#' study is left to its intercept's prior when that study is held out, so
#' every source with rows must hold two or more studies.
#' @noRd
.two_treatment_study_refusal <- function(view) {
  sides <- .two_treatment_side_studies(view)
  single <- vapply(sides, function(s) length(unique(s)) == 1L, logical(1))
  if (!any(single)) return(NULL)
  what <- c(ipd = "the index patients", agd = "the comparator rows")
  sprintf(paste0(
    "%s hold one study (%s), and a two-treatment fit gives a source one ",
    "intercept, so leaving that study out leaves the intercept to its prior: ",
    "the criterion would score a prediction from the prior. The study unit ",
    "needs two or more studies in every source, given by the `study` column ",
    "of set_ipd() and set_agd(); here use `unit = \"arm\"` or `\"aggregate\"`."
  ), .and_list(unname(what[names(sides)[single]])),
  paste(vapply(sides[single], function(s) unique(s), character(1)),
        collapse = ", "))
}


#' The study of each row of a two-treatment fit, by source
#'
#' The `.study` labels of the index patients and of the comparator's
#' aggregate likelihood rows, in the order of `extract_log_lik()` on the
#' expanded view (a survival pseudo-individual reads the study of its arm).
#' @return A named list, `ipd` and `agd`, for the sources with rows.
#' @noRd
.two_treatment_side_studies <- function(view) {
  view <- .tieagg_diagnostic_view(view)
  sd <- view$stan_data
  n_ipd <- as.integer(sd$n_ipd %||% 0L)
  ipd <- as.character(view$data$ipd$data[[".study"]] %||% character(0))
  agd_data <- view$data$agd$data
  agd <- if (identical(view$family, "survival")) {
    as.character(agd_data[[".study"]])[as.integer(sd$agd_arm)]
  } else {
    as.character(agd_data[[".study"]])
  }
  n_agd <- if (identical(view$family, "survival")) length(sd$agd_arm) else
    as.integer(sd$n_agd_rows %||% 0L) + as.integer(sd$G %||% 0L)
  if (length(ipd) != n_ipd || length(agd) != n_agd || anyNA(c(ipd, agd))) {
    stop(sprintf(paste0(
      "Cannot group the pointwise log likelihood by study: the data hold %d ",
      "patient and %d aggregate study labels for %d `log_lik_ipd` and %d ",
      "`log_lik_agd` columns."
    ), length(ipd), length(agd), n_ipd, n_agd), call. = FALSE)
  }
  Filter(length, list(ipd = ipd, agd = agd))
}


#' The names of the studies `.study_columns()` numbers
#' @noRd
.study_names <- function(view) {
  if (.is_network_data(view$data)) return(as.character(view$data$studies$study))
  unique(unlist(.two_treatment_side_studies(view), use.names = FALSE))
}


#' The study of each pointwise column of a fit
#'
#' Patients first, then the aggregate likelihood rows, as `extract_log_lik()`
#' orders them; the study is a position in `.study_names()`. For data of the
#' second shape that is `data$studies`, reached through each row's arm; an
#' aggregate likelihood row is a row of `data$agd$data`, or for reconstructed
#' survival data a pseudo-individual, one column each once tied rows are
#' expanded (`.agd_lik_arms()`). For two-treatment data it is the `study`
#' label of each patient and aggregate row; a label both sources use is one
#' study.
#' @noRd
.study_columns <- function(view, n_ipd, n_agd) {
  if (!.is_network_data(view$data)) {
    labels <- unlist(.two_treatment_side_studies(view), use.names = FALSE)
    return(match(labels, .study_names(view)))
  }
  lay <- view$layout
  arm_agd <- .agd_lik_arms(lay)
  if (length(lay$arm_ipd) != n_ipd || length(arm_agd) != n_agd) {
    stop(sprintf(paste0(
      "Cannot group the pointwise log likelihood by study: the layout has ",
      "%d patient and %d aggregate rows for %d `log_lik_ipd` and %d ",
      "`log_lik_agd` columns."
    ), length(lay$arm_ipd), length(arm_agd), n_ipd, n_agd), call. = FALSE)
  }
  arms <- view$data$arms
  study_of_arm <- match(arms$study[match(seq_len(max(arms$arm)), arms$arm)],
                        view$data$studies$study)
  study_of_arm[c(lay$arm_ipd, arm_agd)]
}


#' The arm of each aggregate likelihood row
#'
#' `layout$arm_agd_lik`: the rows of `data$agd$data`, or the reconstructed
#' pseudo-individuals of survival data before tie aggregation, which is the
#' order of the expanded `log_lik_agd` columns. A layout stored without it
#' has one likelihood row per row of `data$agd$data`.
#' @noRd
.agd_lik_arms <- function(lay) {
  if (is.null(lay$arm_agd_lik)) lay$arm_agd else lay$arm_agd_lik
}


#' Stop when a fit has no leave-one-study-out unit
#' @param object An `mlumr_fit` object or its diagnostic view.
#' @param caller The function asking, as `"name()"`.
#' @noRd
.stop_study_unit <- function(object, caller) {
  why <- .study_unit_refusal(.tieagg_diagnostic_view(object))
  if (is.null(why)) return(invisible())
  stop(sprintf("`unit = \"study\"` is not available in %s: %s", caller, why),
       call. = FALSE)
}


#' Pointwise log-likelihood columns and the units they belong to
#'
#' The one place that maps the columns of the stored log-likelihood matrix to
#' LOO/WAIC units, for every family. `log_lik` is `extract_log_lik()` on the
#' expanded view of a tie-aggregated fit: the patients first, then the
#' aggregate terms, one column per observation. `groups` lists, per unit, the
#' indexes of its columns in `log_lik`: under `"observation"`, `"arm"` and
#' `"aggregate"` every patient is a unit of its own, followed by the
#' aggregate units in increasing order of their arm (or row) label; under
#' `"study"` each study, in the order of `data$studies`, is one unit holding
#' its patients and its aggregate rows. The groups partition the columns, so
#' a function that evaluates the pointwise log-likelihood elsewhere can sum
#' the same columns per unit.
#' @param object An `mlumr_fit` object.
#' @param unit `"observation"`, `"arm"`, `"aggregate"` or `"study"`.
#' @param caller The function asking, as `"name()"`, for its refusal.
#' @return A list with `log_lik` and `groups`.
#' @noRd
.log_lik_units <- function(object, unit = "observation",
                           caller = "calculate_loo()") {
  view <- .tieagg_diagnostic_view(object)
  if (identical(unit, "study")) .stop_study_unit(view, caller)
  log_lik <- extract_log_lik(view)
  n_ipd <- length(.ordered_log_lik_columns(view$draws, "ipd"))
  n_agd <- ncol(log_lik) - n_ipd
  if (identical(unit, "aggregate") && n_ipd == 0L) {
    stop("`unit = \"aggregate\"` sums every aggregate term into one unit, ",
         "and this fit has no patients, so that unit is all of its data: ",
         "leaving it out leaves the prior. Use `unit = \"observation\"`, ",
         "`\"arm\"` or `\"study\"`.", call. = FALSE)
  }
  if (identical(unit, "study")) {
    study <- .study_columns(view, n_ipd, n_agd)
    groups <- lapply(sort(unique(study)), function(s) which(study == s))
    return(list(log_lik = log_lik, groups = groups))
  }
  if (identical(unit, "observation")) {
    .warn_survival_loo_unit(view)
  } else if (n_agd == 0L) {
    stop("Grouping by `unit = \"", unit, "\"` needs the aggregate pointwise ",
         "log-likelihood columns (`log_lik_agd`).", call. = FALSE)
  }
  agd_unit <- switch(unit,
    observation = seq_len(n_agd),
    arm = .agd_arm_map(view, n_agd),
    aggregate = rep(1L, n_agd),
    stop("Unknown pointwise unit \"", unit, "\".", call. = FALSE)
  )
  agd_groups <- lapply(sort(unique(agd_unit)), function(g) {
    n_ipd + which(agd_unit == g)
  })
  list(log_lik = log_lik, groups = c(as.list(seq_len(n_ipd)), agd_groups))
}


#' The comparator arm of each aggregate log-likelihood column
#'
#' Survival fits record the arm of each pseudo-individual (`agd_arm`); the
#' other families record the intercept of each aggregate row (`mu_agd`), and an
#' intercept belongs to one treatment in one study, which is an arm. A
#' non-survival fit made before `mu_agd` was stored had one comparator
#' intercept, so all its rows are one arm. A fit to data with more than two
#' treatments or studies reads the arm of each row from its layout
#' (`arm_agd`, a study by treatment cell), since under treatment intercepts
#' one intercept serves the arms of a treatment in every study.
#' @param view The expanded diagnostic view of the fit.
#' @param n_agd Number of aggregate log-likelihood columns.
#' @return An integer label per aggregate column.
#' @noRd
.agd_arm_map <- function(view, n_agd) {
  sd <- view$stan_data
  if (identical(view$family, "survival")) {
    arm <- sd$agd_arm
    if (is.null(arm) || length(arm) != n_agd) {
      stop("Cannot group survival AgD by arm: the per-pseudo-individual arm ",
           "map (`stan_data$agd_arm`) is missing or the wrong length.",
           call. = FALSE)
    }
    return(as.integer(arm))
  }
  network <- .is_network_data(view$data)
  arm <- if (network) view$layout$arm_agd else .agd_row_mu(sd)
  if (is.null(arm) && !network) return(rep(1L, n_agd))
  if (length(arm) != n_agd) {
    stop(sprintf(paste0("Cannot group the aggregate rows by arm: the arm map ",
                        "(%s) has %d entries for %d `log_lik_agd` columns."),
                 if (network) "`layout$arm_agd`" else "`stan_data$mu_agd`",
                 length(arm), n_agd),
         call. = FALSE)
  }
  as.integer(arm)
}


#' Pointwise log-likelihood with one column per LOO/WAIC unit
#'
#' `"observation"` is `extract_log_lik()`. Otherwise each unit's columns from
#' `.log_lik_units()` are summed, so a unit's column is the log predictive
#' density of everything it holds out. Under `"study"` with hierarchical
#' intercepts each study's column is instead its log likelihood with its
#' intercepts integrated over the between-study distribution
#' (`.study_log_lik_integrated()`), and a note says so.
#' @param caller The function asking, as `"name()"`, for its refusals.
#' @noRd
.log_lik_by_unit <- function(object, unit = "observation",
                             caller = "calculate_loo()") {
  u <- .log_lik_units(object, unit, caller)
  if (identical(unit, "observation")) return(u$log_lik)
  if (identical(unit, "study") && .integrates_study(object)) {
    .note_integrated_study()
    out <- .study_log_lik_integrated(object, u, caller)
    attributes(out) <- list(dim = dim(out))
    .validate_log_lik_matrix(out)
    return(out)
  }
  ll <- u$log_lik
  out <- vapply(u$groups, function(g) {
    if (length(g) == 1L) ll[, g] else rowSums(ll[, g, drop = FALSE])
  }, numeric(nrow(ll)))
  out <- matrix(out, nrow = nrow(ll))
  .validate_log_lik_matrix(out)
  out
}


#' Calculate WAIC for an mlumr_fit
#'
#' Watanabe-Akaike Information Criterion (Watanabe 2010) based on the
#' pointwise log-likelihoods. WAIC is asymptotically equivalent to
#' LOO-CV; prefer [calculate_loo()] when Pareto-k is well-behaved.
#'
#' @note
#' As with [calculate_loo()], under the default unit each aggregate row is
#' treated as an independent observation, so WAIC will be optimistic for
#' aggregate rows that share a study (see the note on `calculate_loo()`). For
#' **survival** fits each aggregate unit is then a reconstructed
#' pseudo-individual, so WAIC is at the pseudo-individual level (see the
#' survival note on [calculate_loo()]).
#'
#' For a fit whose binary aggregate rows are read with `agd_likelihood =
#' "binomial2"` or `"binomial_moments"`, every call warns that WAIC is not an
#' estimate of leave-one-out prediction for those rows: their likelihood is
#' zero for some parameter values, and the posterior without a row can reach
#' values at which the row cannot occur, which the full posterior that WAIC
#' reads does not contain. The study unit is refused for such a fit for the
#' same reason; [calculate_loo()] with `moment_match = list(refit =
#' "flagged")` scores each of its studies, refitting those that hold such
#' rows. PSIS-LOO is refused for it on every unit (see [calculate_loo()]).
#'
#' The returned object holds the scores only; remove the `yhash` attribute
#' from objects made with mlumr 0.2.2 before sharing them, and compare fits
#' with [compare_models()] (see the note on [calculate_loo()]).
#'
#' The message these functions give for a fit with `agd_likelihood =
#' "binomial2"`, that its aggregate rows are scored by the two-parameter
#' binomial approximation and not comparable with binomial rows, applies to
#' its scores taken out of the package too, ranked by hand or by
#' [loo::loo_compare()]. Where every aggregate row has equal integration
#' points, the two likelihoods are the same function and, at the same
#' parameter draws, the saved scores agree to rounding, not exactly: the two
#' formulas round differently, and at 32 equal logits of -35 and `n = 1e9` a
#' row's log scores differ by 2e-7. Two fits differ further by Monte Carlo
#' error, as any two fits do. [compare_models()] refuses the pair either
#' way, by the likelihood's name.
#'
#' WAIC approximates leave-one-out prediction. Where the posterior without a
#' unit is not shown to be proper that prediction does not exist, and
#' `calculate_waic()` warns and names the unit (see "Units without a score" in
#' [calculate_loo()]).
#'
#' @param object An `mlumr_fit` object.
#' @param unit The pointwise unit, for every family: `"observation"`
#'   (default), `"arm"`, or `"aggregate"`, and for fits to data with more
#'   than two treatments or studies `"study"`, whose terms under
#'   hierarchical intercepts integrate each study's intercepts over the
#'   between-study distribution (see [calculate_loo()] for details).
#' @param ... Further arguments passed to [loo::waic()].
#' @param survival_unit Deprecated; use `unit`.
#'
#' @return An object of class `waic` (see [loo::waic()]).
#' @export
#' @examples
#' \dontrun{
#' waic_spfa <- calculate_waic(fit_spfa)
#' }
calculate_waic <- function(object,
                           unit = c("observation", "arm", "aggregate", "study"),
                           ...,
                           survival_unit = NULL) {
  .refuse_imputed(object, "calculate_waic")
  .refuse_joint_pooled(object, "calculate_waic")
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("The 'loo' package is required for calculate_waic(). ",
         "Install with install.packages('loo').", call. = FALSE)
  }
  unit <- .resolve_loo_unit(unit, survival_unit, missing(unit))
  .note_binomial2_scores(list(object))
  if (identical(unit, "study")) {
    .stop_study_unit(object, "calculate_waic()")
    .refuse_zero_support_waic_study(object, "calculate_waic()")
  }
  log_lik <- .log_lik_by_unit(object, unit, "calculate_waic()")
  .warn_zero_support_waic(object)
  groups <- .log_lik_units(object, unit, "calculate_waic()")$groups
  improper <- .improper_without(object, groups)
  if (length(improper)) {
    warning("WAIC of this fit is not an estimate of leave-one-out ",
            "prediction. ", .improper_without_text(object, unit, groups,
                                                   improper), ".",
            call. = FALSE)
  }
  loo::waic(log_lik, ...)
}


#' Bayesian and leave-one-out R squared of the index patients
#'
#' How much of the variation in the index patients' outcomes the fitted model
#' explains, from the posterior draws (`bayes_R2()`) or from leave-one-out
#' predictions (`loo_R2()`).
#'
#' `bayes_R2()` is, per posterior draw, `var(mu) / (var(mu) + var_res)`, where
#' `mu` holds the fitted means of the index patients on the outcome scale and
#' `var_res` is the residual variance the model implies, averaged over the
#' patients: `sigma^2` for a normal outcome, `mu * (1 - mu)` for a binary one,
#' `mu` for a Poisson count and `mu + mu^2 / phi` for a negative binomial
#' count. A count's mean includes the patient's exposure. The value lies in
#' \[0, 1\] (Gelman, Goodrich, Gabry and Vehtari 2019).
#'
#' `loo_R2()` replaces the fitted means by their Pareto smoothed importance
#' sampling leave-one-out expectations, computed from the stored pointwise log
#' likelihood of the index patients as [calculate_loo()] computes it, and the
#' posterior draws by a Bayesian bootstrap: for each draw, Dirichlet weights
#' `w` (summing to one) over the `n` patients give
#' `var_y = sum(w * (y - sum(w * y))^2) * n / (n - 1)` and the weighted mean
#' squared leave-one-out error `mse = sum(w * e^2) * n / (n - 1)`, with
#' `e = mu_loo - y`, and the value `1 - mse / var_y`, truncated to \[-1, 1\].
#' `loo_R2()` warns when the Pareto k of a patient's leave-one-out mean
#' exceeds `min(1 - 1 / log10(S), 0.7)` for `S` draws, the threshold of the
#' `loo` package. That k reflects the tails of the fitted means as well as
#' those of the importance ratios, which [loo::psis()] checks on its own.
#' `loo_R2()` refuses a fit whose index patients all have the same outcome,
#' since the outcomes then have no variance to explain; `bayes_R2()` does not
#' use the observed outcomes and is still defined there.
#' The numerator is a mean squared error rather than a variance of the
#' errors, so predictions that are biased as a whole lower the value.
#' `loo_R2()` also stops where the posterior without a patient is not shown to
#' be proper, since that patient's leave-one-out mean then does not exist (see
#' "Units without a score" in [calculate_loo()]).
#' Implementations that subtract the sum of the squared weighted errors in
#' the numerator, as `loo_R2()` in rstanarm does, give a value that differs
#' from this one by a term of order `1 / n`.
#' For a fit pooled over an estimated latent correlation the leave-one-out
#' means are computed within each of its three fits and averaged at their
#' fixed weights, as [calculate_loo()] averages their densities.
#'
#' Only the index patients enter: the aggregate rows have no patient-level
#' outcomes, so both functions say so in a message (and refuse a fit
#' without patients by name), and only the index
#' intercept, the index slopes and the patients' pointwise log likelihood
#' (`log_lik_ipd`) are read.
#'
#' For a fit to data with more than two treatments or studies, the patients
#' of every patient-level study enter together, as one statistic: patient
#' `i` has the fitted mean of its own intercept and slope group,
#' `mu[a] + x_i' beta[g, ]` on the link scale, with the realized intercept
#' of each draw under hierarchical intercepts. `var(mu)` is then taken over
#' all these patients, so differences between the intercepts of the
#' patient-level arms count as explained variation: the value includes
#' between-arm variation and can be lower or higher than an R squared
#' within one study. With fitted means -1 and 1 in one study, 0 and 0 in
#' another and residual variance 1, the pooled value is 0.40 and that of the
#' first study 2/3. No breakdown by study is given. The residual variance of each family and the leave-one-out steps
#' are as above, over the same patients.
#'
#' Survival fits are refused:
#' compare the predicted survival curves with the observed Kaplan-Meier curves
#' instead, `plot(predict(fit, type = "survival")) + geom_km(data)`.
#'
#' @param object An `mlumr_fit` object of the binomial, normal, Poisson or
#'   negative binomial family.
#' @param ... Not used.
#' @param summary Return a one-row summary (`TRUE`, default) or the vector of
#'   draws (`FALSE`).
#' @param probs Quantiles for the summary.
#' @param seed For `loo_R2()`: integer seed of the Dirichlet weights (default
#'   2026). The weights are drawn with this seed and the global random number
#'   stream is restored afterward, so a call does not change it.
#' @return With `summary = TRUE`, a data frame with a `statistic` column
#'   (`"bayes_R2"` or `"loo_R2"`), the posterior mean and SD and the requested
#'   quantiles. With `summary = FALSE`, a numeric vector with one value per
#'   posterior draw.
#' @references
#' Gelman A, Goodrich B, Gabry J, Vehtari A (2019). R-squared for Bayesian
#' regression models. *The American Statistician*, 73(3), 307-312.
#'
#' Vehtari A, Gelman A, Gabry J (2017). Practical Bayesian model evaluation
#' using leave-one-out cross-validation and WAIC. *Statistics and Computing*,
#' 27(5), 1413-1432.
#' @seealso [calculate_loo()]
#' @name r_squared
#' @examples
#' \dontrun{
#' bayes_R2(fit)
#' loo_R2(fit)
#' loo_R2(fit, summary = FALSE, seed = 1)
#' }
NULL

#' @rdname r_squared
#' @importFrom rstantools bayes_R2
#' @export
bayes_R2.mlumr_fit <- function(object, ..., summary = TRUE,
                               probs = c(0.025, 0.5, 0.975)) {
  .refuse_ordered_fit(object, "bayes_R2")
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)
  fitted <- .ipd_fitted_means(object)
  mu <- fitted$mu
  q <- fitted$nonevent
  # The variance of each patient's own likelihood: a binary outcome paired
  # with counts is a Bernoulli outcome of the fit's rate.
  var_res <- switch(fitted$likelihood,
    normal = fitted$aux^2,
    binomial = rowMeans(mu * q),
    poisson = rowMeans(mu),
    negbinomial = rowMeans(mu + sweep(mu^2, 1, fitted$aux, "/"))
  )
  # A binary outcome's fitted means spread as its non-event probabilities
  # do. Each draw is read on its smaller tail, which keeps the digits: the
  # non-event probabilities where the event ones near one. Both variances
  # are then taken relative to the largest of that tail, so that neither
  # underflows where the ratio does not, and a draw whose tail is zero or
  # does not spread has an R squared of 0.
  scale <- 1
  if (!is.null(q)) {
    near_one <- rowMeans(mu) > 0.5
    mu[near_one, ] <- q[near_one, ]
    scale <- apply(mu, 1L, max)
    scale[scale == 0] <- 1
    mu <- mu / scale
    var_res <- var_res / scale / scale
  }
  centered <- mu - rowMeans(mu)
  var_mu <- rowSums(centered^2) / (ncol(mu) - 1L)
  r2 <- ifelse(var_mu == 0, 0, var_mu / (var_mu + var_res))
  .r_squared_result(r2, "bayes_R2", summary, probs)
}

#' @rdname r_squared
#' @importFrom rstantools loo_R2
#' @export
loo_R2.mlumr_fit <- function(object, ..., summary = TRUE,
                             probs = c(0.025, 0.5, 0.975), seed = 2026) {
  .refuse_ordered_fit(object, "loo_R2")
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("The 'loo' package is required for loo_R2(). ",
         "Install with install.packages('loo').", call. = FALSE)
  }
  summary <- .validate_flag(summary, "summary")
  .validate_probs(probs)
  .validate_mlumr_integer(seed, "seed", lower = 0L)
  fitted <- .ipd_fitted_means(object, aux = FALSE)
  n <- ncol(fitted$mu)
  if (all(fitted$y == fitted$y[1L])) {
    stop("`loo_R2()` is not defined when every index patient has the same ",
         "outcome (", format(fitted$y[1L]), "): the outcomes have no ",
         "variance to explain. `bayes_R2()` does not use the observed ",
         "outcomes and is still defined.", call. = FALSE)
  }
  e_loo <- .loo_ipd_means(object, fitted$mu, "loo_R2()")
  # psis() warns on the k of the ratios alone; the k of each mean also
  # reflects the tails of the fitted means. The threshold is loo's own.
  k_max <- e_loo$k_max
  high <- sum(e_loo$pareto_k > k_max, na.rm = TRUE)
  if (high > 0L) {
    msg <- paste0("The Pareto k of the leave-one-out mean is above %.2f for ",
                  "%d of %d index patients, so their PSIS estimates, and ",
                  "`loo_R2()`, are unreliable.")
    warning(sprintf(msg, k_max, high, n), call. = FALSE)
  }
  mu_loo <- e_loo$value

  w <- .with_local_seed(seed, matrix(stats::rexp(nrow(fitted$mu) * n),
                                     nrow(fitted$mu), n))
  w <- w / rowSums(w)
  .r_squared_result(.loo_r2_from_weights(fitted$y, mu_loo, w), "loo_R2",
                    summary, probs)
}

#' The patients' leave-one-out means
#'
#' `loo::E_loo()` of the fitted means `mu`. A fit pooled over the nodes of
#' an estimated correlation holds one posterior per node, so the weights are
#' smoothed within each node and the nodes' means are mixed at the rule's
#' weights, as `.joint_pooled_loo()` mixes their densities: weights over the
#' stacked draws would shift the nodes' shares by their fit to each patient.
#' @param ... Passed to `loo::psis()`.
#' @return A list: `value`, `pareto_k` (the largest over the nodes) and
#'   `k_max`, loo's threshold (the smallest over the nodes).
#' @noRd
.loo_ipd_means <- function(object, mu, caller, ...) {
  pool <- object$joint_pool
  if (!is.null(pool)) {
    per <- lapply(pool$fits, function(f) {
      f$joint_pool <- NULL
      mu_k <- suppressMessages(.ipd_fitted_means(f, aux = FALSE))$mu
      .loo_ipd_means(f, mu_k, caller, ...)
    })
    get <- function(nm) do.call(cbind, lapply(per, `[[`, nm))
    return(list(value = as.vector(get("value") %*% pool$nodes$weight),
                pareto_k = apply(get("pareto_k"), 1L, max),
                k_max = min(get("k_max"))))
  }
  inp <- .loo_ipd_log_lik(object, ncol(mu), caller)
  psis <- loo::psis(-inp$log_lik, r_eff = inp$r_eff, ...)
  e <- loo::E_loo(mu, psis, log_ratios = -inp$log_lik)
  list(value = e$value, pareto_k = e$pareto_k,
       k_max = min(1 - 1 / log10(nrow(mu)), 0.7))
}

#' The patients' pointwise log likelihood and its relative efficiency
#'
#' Only the patients' own columns (`log_lik_ipd`): the aggregate terms are
#' not part of the patient-level predictive checks.
#' @param n The number of index patients.
#' @param caller The function asking, as `"name()"`.
#' @noRd
.loo_ipd_log_lik <- function(object, n, caller) {
  ll_cols <- .ordered_log_lik_columns(object$draws, "ipd")
  if (length(ll_cols) != n) {
    stop("`", caller, "` needs the pointwise log likelihood of every index ",
         "patient (`log_lik_ipd`). Refit with it saved.", call. = FALSE)
  }
  patients <- as.list(seq_len(n))
  improper <- .improper_without(object, patients)
  if (length(improper)) {
    stop("`", caller, "` needs a leave-one-out mean of every index patient. ",
         .improper_without_text(object, "observation", patients, improper),
         ".", call. = FALSE)
  }
  log_lik <- as.matrix(object$draws[, ll_cols, drop = FALSE])
  .validate_log_lik_matrix(log_lik)
  list(log_lik = log_lik,
       r_eff = .relative_eff_from_log_lik(log_lik, .chain_id(object)))
}

#' Leave-one-out predictive metrics of the index patients
#'
#' A method of [loo::loo_predictive_metric()] for `mlumr_fit` objects: the
#' mean absolute error, root mean squared error or mean squared error of the
#' patients' outcomes against their PSIS leave-one-out predicted means, or
#' for binary outcomes the accuracy or balanced accuracy of predicting a
#' patient's outcome by whether its leave-one-out probability is above 0.5.
#' It passes loo's function the fitted means `mu` of [loo_R2()] (draws by
#' patients, on the outcome scale), the observed outcomes and the patients'
#' pointwise log likelihood with its relative efficiency, and returns what
#' loo returns. The inputs and refusals are those of [loo_R2()]: only the
#' index patients enter (the aggregate rows have no patient-level outcomes),
#' survival fits are refused, and for data with more than two treatments or
#' studies the patients of every patient-level study enter together.
#' Accuracy and balanced accuracy are for binary outcomes only. Like
#' [loo_R2()] it stops where the posterior without a patient is not shown to
#' be proper, and refuses a fit to multiply imputed data. A fit pooled over an
#' estimated latent correlation is read as [loo_R2()] reads it: the
#' leave-one-out means of its three fits are averaged at their fixed weights.
#' @param x An `mlumr_fit` object of the binomial, normal, Poisson or
#'   negative binomial family.
#' @param ... Passed to [loo::loo_predictive_metric()] (for example
#'   `cores`).
#' @param metric `"mae"` (default), `"rmse"`, `"mse"`, `"acc"` or
#'   `"balanced_acc"`.
#' @return A list with the `estimate` and its standard error `se`, as from
#'   [loo::loo_predictive_metric()].
#' @seealso [loo_R2()], [calculate_loo()]
#' @exportS3Method loo::loo_predictive_metric
loo_predictive_metric.mlumr_fit <- function(x, ...,
                                            metric = c("mae", "rmse", "mse", "acc",
                                                       "balanced_acc")) {
  .refuse_ordered_fit(x, "loo_predictive_metric")
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("The 'loo' package is required for loo_predictive_metric(). ",
         "Install with install.packages('loo').", call. = FALSE)
  }
  metric <- match.arg(metric)
  fitted <- .ipd_fitted_means(x, aux = FALSE,
                              what = "The leave-one-out predictive metric")
  if (metric %in% c("acc", "balanced_acc") &&
        !identical(x$likelihood[["ipd"]] %||% x$family, "binomial")) {
    stop(sprintf(paste0(
      "loo_predictive_metric(metric = \"%s\") is for binary outcomes; this ",
      "fit's patients are read as %s. Use \"mae\", \"rmse\" or \"mse\"."
    ), metric, x$likelihood[["ipd"]] %||% x$family), call. = FALSE)
  }
  if (!is.null(x$joint_pool)) {
    # loo's function averages draws under one posterior's weights. Given the
    # mixed means as draws that do not vary, any weights return them.
    means <- .loo_ipd_means(x, fitted$mu, "loo_predictive_metric()", ...)
    x <- x$joint_pool$fits[[2L]]
    fitted$mu <- matrix(means$value, nrow(x$draws), length(means$value),
                        byrow = TRUE)
    inp <- .loo_ipd_log_lik(x, ncol(fitted$mu), "loo_predictive_metric()")
    return(suppressWarnings(loo::loo_predictive_metric(
      fitted$mu, fitted$y, inp$log_lik, ..., metric = metric,
      r_eff = inp$r_eff
    )))
  }
  inp <- .loo_ipd_log_lik(x, ncol(fitted$mu), "loo_predictive_metric()")
  loo::loo_predictive_metric(fitted$mu, fitted$y, inp$log_lik, ...,
                             metric = metric, r_eff = inp$r_eff)
}

#' @rdname loo_predictive_metric.mlumr_fit
#' @exportS3Method loo::loo_predictive_metric
loo_predictive_metric.mlumr_mi_fit <- function(x, ...) {
  .refuse_imputed(x, "loo_predictive_metric")
}

#' @importFrom rstantools bayes_R2
#' @export
rstantools::bayes_R2

#' @importFrom rstantools loo_R2
#' @export
rstantools::loo_R2


#' Fitted means of the patients on the outcome scale
#'
#' `mu[d, i]` is the inverse link of `mu_index + x_i' beta` in draw `d` (the
#' index slopes of a relaxed fit), times the exposure for a count; for a fit
#' of the second shape, of each patient's own intercept and slope group
#' (`.ipd_eta_by_intercept()`). A binary
#' outcome paired with counts is read by its own likelihood: the probability
#' `1 - exp(-t_i * exp(eta))` of an event by the patient's follow-up time
#' `t_i` at the rate `exp(eta)`. Refuses a survival fit and any family without
#' a patient-level mean, and says once per call that the aggregate rows are
#' left out.
#' @param aux `TRUE` to read and return the draws of `sigma` or `phi`;
#'   only bayes_R2() needs them.
#' @param what What the caller computes, as its refusals and messages name
#'   it.
#' @return A list with `mu` (draws by patients), `y` (the outcomes),
#'   `likelihood`, the patients' likelihood, `nonevent` (binary only) and
#'   `aux`, the draws of `sigma` or `phi` where the likelihood has one and
#'   they are asked for.
#' @noRd
.ipd_fitted_means <- function(object, aux = TRUE, what = "R squared") {
  want_aux <- aux
  .validate_mlumr_fit_object(object)
  family <- object$family %||% "binomial"
  if (identical(family, "survival")) {
    stop(what, " is not defined for survival fits. Compare the predicted ",
         "survival curves with the observed Kaplan-Meier curves instead: ",
         "`plot(predict(fit, type = \"survival\")) + geom_km(data)`.",
         call. = FALSE)
  }
  if (!family %in% c("binomial", "normal", "poisson", "negbinomial")) {
    stop(what, " is defined for the binomial, normal, poisson and ",
         "negbinomial families, not \"", family, "\".", call. = FALSE)
  }
  if (.fit_without_patients(object)) {
    stop("R squared is defined on the outcomes of patients, and this fit ",
         "has no patient-level data: an aggregate row reports a summary of ",
         "its patients, not their outcomes, so the variance the fit explains ",
         "among patients cannot be formed.", call. = FALSE)
  }
  sd <- object$stan_data
  y <- sd$y_ipd
  x <- as.matrix(sd$X_ipd)
  if (is.null(y) || length(y) < 2L || nrow(x) != length(y)) {
    stop(what, " needs the outcomes and covariates of at least two index ",
         "patients (`stan_data$y_ipd` and `stan_data$X_ipd`).", call. = FALSE)
  }
  # The patients' own likelihood, which differs from the family's when the
  # data pair two.
  likelihood <- object$likelihood[["ipd"]] %||% family
  draws <- object$draws
  if (.is_network_data(object$data)) {
    aux <- if (want_aux) {
      switch(likelihood, normal = "sigma", negbinomial = "phi[1]", NULL)
    }
    eta <- .ipd_eta_by_intercept(object, x, aux)
    message(what, " uses the patients of every patient-level study; the ",
            "aggregate rows have no patient-level outcomes and are not part ",
            "of it.")
  } else {
    # The index arm's intercept and slopes only; the comparator's are not
    # used.
    prefix <- if (identical(object$model, "relaxed")) "beta_index[" else "beta["
    slopes <- sprintf("%s%d]", prefix, seq_len(ncol(x)))
    aux <- if (want_aux) {
      switch(likelihood, normal = "sigma", negbinomial = "phi", NULL)
    }
    .require_draw_columns(draws, c("mu_index", slopes, aux), what)
    message(what, " uses the index patients only; the aggregate rows have ",
            "no patient-level outcomes and are not part of it.")
    eta <- draws$mu_index + as.matrix(draws[, slopes, drop = FALSE]) %*% t(x)
  }
  link <- object$link %||% get_family_config(family)$link_default
  count <- likelihood %in% c("poisson", "negbinomial")
  nonevent <- NULL
  if (likelihood == "binomial") {
    if (family != "binomial") {
      # The log rate, offset by the log follow-up time on the cloglog scale.
      # The offset is added before exponentiating, so a tiny rate over a long
      # follow-up does not underflow first.
      eta <- sweep(eta, 2L, log(as.numeric(sd$follow_up_ipd)), "+")
      link <- "cloglog"
    }
    # Both probabilities from their logs: an event probability that rounds
    # to one keeps its non-event probability, and with it its variance.
    lp <- .binary_log_probs(as.vector(eta), link)
    mu <- matrix(exp(lp$event), nrow = nrow(eta))
    nonevent <- matrix(exp(lp$nonevent), nrow = nrow(eta))
  } else if (count && identical(link, "log")) {
    E <- as.numeric(sd$E_ipd %||% rep(1, length(y)))
    mu <- exp(sweep(eta, 2L, log(E), "+"))
  } else {
    mu <- matrix(inverse_link(as.vector(eta), link), nrow = nrow(eta))
    if (count) {
      mu <- sweep(mu, 2L, as.numeric(sd$E_ipd %||% rep(1, length(y))), "*")
    }
  }
  list(mu = unname(mu), y = y, likelihood = likelihood,
       nonevent = nonevent, aux = if (!is.null(aux)) draws[[aux]])
}


#' Linear predictors of the patients of a fit of the second shape
#'
#' `eta[d, i] = mu[a] + x_i' beta[g, ]` in draw `d`, with `a` the patient's
#' intercept (`layout$mu_ipd`) and `g` its slope group (`slope_of_mu[a]`),
#' read from the program's own variables `mu[a]` and `beta[g,c]`. Under
#' hierarchical intercepts `mu[a]` is the realized intercept of the draw.
#' @param object An `mlumr_fit` of the second shape.
#' @param x The patients' centered covariates (`stan_data$X_ipd`).
#' @param aux A further draw column the caller reads, or `NULL`.
#' @return A draws by patients matrix.
#' @noRd
.ipd_eta_by_intercept <- function(object, x, aux = NULL) {
  lay <- object$layout
  draws <- object$draws
  if (length(lay$mu_ipd) != nrow(x)) {
    stop("R squared needs the intercept of every patient (`layout$mu_ipd`).",
         call. = FALSE)
  }
  group <- lay$slope_of_mu[lay$mu_ipd]
  mu_cols <- sprintf("mu[%d]", sort(unique(lay$mu_ipd)))
  beta_cols <- lapply(sort(unique(group)), function(g) {
    sprintf("beta[%d,%d]", g, seq_len(ncol(x)))
  })
  .require_draw_columns(draws, c(mu_cols, unlist(beta_cols), aux),
                        "R squared")
  eta <- as.matrix(draws[, sprintf("mu[%d]", lay$mu_ipd), drop = FALSE])
  for (k in seq_along(beta_cols)) {
    rows <- which(group == sort(unique(group))[[k]])
    slopes <- as.matrix(draws[, beta_cols[[k]], drop = FALSE])
    eta[, rows] <- eta[, rows] + slopes %*% t(x[rows, , drop = FALSE])
  }
  unname(eta)
}


#' Leave-one-out R squared for given Bayesian bootstrap weights
#'
#' One value per row of `w`: `1 - mse / var_y`, both with the `n / (n - 1)`
#' factor, truncated to \[-1, 1\]. The weighted variance is a weighted sum of
#' squared deviations from the row's weighted mean, so it is never negative
#' and an offset in `y` costs no digits. A row whose variance is not positive
#' and finite, or whose ratio is not finite, gives `NA`; constant `y` gives
#' `NA` in every row.
#' @param y Observed outcomes.
#' @param mu_loo Leave-one-out expected means.
#' @param w Weights, one row per value, each row summing to one.
#' @noRd
.loo_r2_from_weights <- function(y, mu_loo, w) {
  n <- length(y)
  if (all(y == y[1L])) return(rep(NA_real_, nrow(w)))
  e <- mu_loo - y
  yc <- y - mean(y)
  dev <- matrix(yc, nrow(w), n, byrow = TRUE) - as.vector(w %*% yc)
  var_y <- rowSums(w * dev^2) * n / (n - 1)
  mse <- as.vector(w %*% e^2) * n / (n - 1)
  r2 <- 1 - mse / var_y
  r2[!(is.finite(var_y) & var_y > 0 & is.finite(r2))] <- NA_real_
  pmin(pmax(r2, -1), 1)
}


#' Evaluate an expression under a seed, restoring the global stream
#' @noRd
.with_local_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    saved <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", saved, envir = globalenv())) # nolint: object_name_linter.
  } else {
    on.exit(suppressWarnings(rm(".Random.seed", envir = globalenv())))
  }
  set.seed(seed)
  expr
}


#' Summary or draws of an R squared vector
#' @noRd
.r_squared_result <- function(r2, label, summary, probs) {
  if (!summary) return(r2)
  s <- .summarize_draw_matrix(matrix(r2, ncol = 1L), probs)
  cbind(data.frame(statistic = label, stringsAsFactors = FALSE), s,
        row.names = NULL)
}


#' Compare fitted ML-UMR models
#'
#' Compare two or more `mlumr_fit` objects by DIC (default), LOO, or WAIC.
#' For LOO/WAIC, [loo::loo_compare()] is used under the hood; the output
#' is the standard `loo_compare` table. For DIC the return is a data frame
#' ordered by DIC.
#'
#' A criterion ranks models only on one data set, so for every criterion the
#' fits must score the same units: term by term, each pointwise term of one
#' fit must hold the same observations as the term of the other. A patient's
#' term is the same unit when its outcome (with its exposure, follow-up, or
#' times and event indicator), its study and treatment, and its covariates
#' agree; an aggregate row's when its reported summaries (events and sample
#' size, mean and standard error, or exposure; its covariate summaries; for
#' a subgroup or joint row its condition and margins; for rows given as
#' strata their complete profiles with their counts) and its study and treatment agree; a reconstructed
#' survival patient's when its time, event indicator and arm agree. Values
#' are compared exactly. Covariates and covariate summaries are compared
#' where both fits hold them, so models that use different covariates still
#' compare, as they do across priors, links, intercept modes and slope
#' rules. For LOO and WAIC each unit of one fit must also hold exactly the
#' terms of one unit of the other. A difference stops the comparison and
#' names the fields that differ, never their values.
#'
#' The pointwise terms are log densities, so fits compare only when their
#' likelihoods describe the same observations: on the patients' side a
#' binary outcome, a continuous outcome, a count over an exposure or an
#' event time; on the aggregate side events out of a sample size, a mean
#' with its standard error, events over an exposure or reconstructed event
#' times. Different likelihoods of one observation compare (the Poisson and
#' the negative binomial of a count; the plain, two-moment and exact
#' likelihoods of a binary row; parametric and spline survival models).
#' Fits that read the same data as different observations, such as 0 and 1
#' outcomes as binary by one fit and as continuous by another, are refused:
#' a probability mass and a density have no common scale. Every outcome
#' input a likelihood reads must be held, and agree, in both fits, except
#' the patients behind each negative binomial row and the follow-up times
#' of binary data paired with counts, which only some likelihoods of the
#' same observation read.
#'
#' When the rows of one fit are those of the first fit in another order,
#' they are matched with a message, and the LOO or WAIC units are paired by
#' what they hold, not by position; DIC sums over the terms and needs no
#' pairing. Rows that agree in every field both fits hold are matched in
#' either order only when one of the fits cannot tell them apart, since its
#' terms for them are then the same; otherwise the pairing cannot be
#' established and the comparison stops. The patient rows carry no
#' identifier: two patients of the same study and treatment with the same
#' outcome, swapped between the fits, are seen only through a covariate both
#' fits hold. In the same row order such a swap in a covariate only one fit
#' holds is not seen, and the rows are paired as given. A fit that does not
#' store its data rows is compared on its outcomes, in row order. An input
#' only some likelihoods read, such as the patients behind each negative
#' binomial aggregate row, is compared only when both fits read it, so a
#' negative binomial fit still ranks against a Poisson fit of the same counts.
#' The outcome scale is part of the data: the same outcome in grams and in
#' milligrams shifts the mean deviance of every fit, so such fits are refused
#' rather than ranked. The check reads the fits, so an `mlumr_dic` object,
#' which does not record its data, is refused; saved fits suffice and nothing
#' is sampled again.
#'
#' The aggregate rows of a fit with `agd_likelihood = "binomial2"` are scored
#' by the two-parameter binomial approximation, whose count probabilities can
#' sum to less than one. Its scores are not on the footing of a fit whose
#' rows are `binomial`, so a comparison of the two is refused; fits that all
#' use the approximation are compared, with a note. The refusal goes by the
#' likelihood's name: where every aggregate row has equal integration points
#' the two likelihoods are the same function and, at the same parameter
#' draws, the saved scores agree to rounding, and the pair is still refused.
#'
#' Fits whose binary aggregate rows are read by the plain binomial
#' (`agd_likelihood = NULL`), the two-moment count model
#' (`"binomial_moments"`) or the exact likelihood of rows given as strata
#' (`"binomial_exact"`) are ranked against each other, with a note: they are
#' different observation models of one count, each a normalized
#' distribution. A row read exactly given its strata and a row read without
#' a known composition answer different predictive questions, so the ranking
#' says which reading predicts the counts better, not which composition is
#' true. With `criterion = "loo"`, a fit whose rows are read by the
#' two-parameter binomial or the two-moment model is refused, since a row's
#' likelihood can be zero on part of the posterior without it (see
#' [calculate_loo()]); with `"waic"` each such fit gets a warning that WAIC
#' is not a leave-one-out estimate for those rows. A fit with draws at the
#' moment model's floor is named (see [check_binomial2()]), and a refit
#' without the row is the check.
#'
#' Fits to data with more than two treatments or studies are ranked against
#' each other on the same checks: SPFA against relaxed, different `relax` or
#' `slope_class`, and study, treatment or hierarchical intercepts, as long as
#' they score the same data with the same rows in the same arms, each row
#' of the same study and treatment in both fits. Every
#' criterion reads terms conditional on each row's intercept, so DIC compares
#' the intercept modes on one likelihood (see [calculate_dic()]). LOO and WAIC
#' do too, but what a held-out unit predicts from depends on the mode: under
#' study intercepts an aggregate arm of one row is held out with its
#' intercept left to its prior, even under `unit = "observation"`, while
#' under treatment intercepts the treatment's other studies inform it. A LOO
#' ranking of study against treatment intercepts therefore mixes such
#' predictions; read the Pareto k of those units with it. LOO and WAIC
#' comparisons of fits with different intercept modes say so in a note. A
#' fit to
#' two-treatment data and a fit to data of this shape are refused by name:
#' they are different data sets.
#'
#' DIC is the default for backward compatibility and because it has no
#' additional package dependencies. For principled Bayesian model
#' comparison, LOO (Vehtari, Gelman, Gabry 2017) is preferred and
#' requires the optional `loo` package.
#'
#' @param ... Two or more `mlumr_fit` objects.
#' @param criterion One of `"dic"` (default), `"loo"`, or `"waic"`.
#'   LOO and WAIC require the optional `loo` package.
#' @param unit For `"loo"`/`"waic"`, the pointwise unit forwarded to
#'   [calculate_loo()] / [calculate_waic()], for every family: `"observation"`
#'   (default; one index patient or one aggregate row, or one reconstructed
#'   comparator pseudo-individual for a survival fit), `"arm"`, or
#'   `"aggregate"`. Choose `"arm"` or `"aggregate"` to select on how well the
#'   models predict a whole comparator arm or all of the aggregate evidence.
#'   For fits to data with more than two treatments or studies, and for
#'   two-treatment fits whose sources hold two or more studies each, also
#'   `"study"`, where every fit compared has it (see [calculate_loo()]); a
#'   fit without it is refused by name. Fits with treatment and
#'   hierarchical intercepts of the same data hold the same studies out and
#'   are ranked together: both predict a new study of the same treatments,
#'   from the treatment's other studies or from the between-study
#'   distribution.
#'   Ignored for `criterion = "dic"`.
#' @param survival_unit Deprecated; use `unit`.
#' @param moment_match For `criterion = "loo"`, passed to [calculate_loo()]
#'   for every fit: `FALSE` (default), `TRUE`, or a list of settings. The
#'   checks that the fits score the same data read the fits, so they apply
#'   as they do without it. When some fit matched a unit, the comparison
#'   prints, for each fit, its units by status (matched, high k, sole
#'   informer, refitted), the units matched in one fit and not in another
#'   (counted on the paired units, after the units of a fit in another row
#'   order are put in the first fit's order, its matching records, and for a
#'   pooled fit its per-node k and node LOO objects, with them),
#'   and one line on what an elpd difference that rests on matched units
#'   rests on. Refused for the other criteria.
#'
#' @return For `"loo"` / `"waic"`: a `compare.loo` table from
#'   [loo::loo_compare()]; when some fit matched a unit, with the attributes
#'   `moment_match` (for each model, its units by status) and
#'   `moment_match_pairs` (for each pair of models, the units matched in
#'   one only). For `"dic"`: a data frame (invisibly) with columns `Model`,
#'   `DIC`, `pD`, `Delta_DIC`.
#' @export
compare_models <- function(..., criterion = c("dic", "loo", "waic"),
                           unit = c("observation", "arm", "aggregate", "study"),
                           survival_unit = NULL, moment_match = FALSE) {

  criterion <- .validate_choice(criterion, c("dic", "loo", "waic"),
                                "criterion")
  unit <- .resolve_loo_unit(unit, survival_unit, missing(unit))
  if (!is.null(.moment_match_settings(moment_match)) && criterion != "loo") {
    stop("`moment_match` applies to criterion = \"loo\" only.", call. = FALSE)
  }
  models <- list(...)
  for (one in models) .refuse_imputed(one, "compare_models")
  if (length(models) < 2L) {
    stop("compare_models() requires at least two models.", call. = FALSE)
  }
  if (any(vapply(models, inherits, logical(1), what = "mlumr_dic"))) {
    stop("compare_models() needs the fits, not `mlumr_dic` objects: a DIC ",
         "object does not record the data it scored, so the models cannot ",
         "be checked to score the same data. Pass the `mlumr_fit` objects; ",
         "saved fits suffice, and nothing is sampled again.", call. = FALSE)
  }
  if (!all(vapply(models, inherits, logical(1), what = "mlumr_fit"))) {
    stop("compare_models() takes `mlumr_fit` objects.", call. = FALSE)
  }
  model_names <- .comparison_names(
    models,
    vapply(models, .mlumr_model_label, character(1))
  )
  .assert_same_shape(models, model_names)
  .assert_same_arm_readings(models, model_names)
  if (criterion != "dic" && unit == "study") {
    for (k in seq_along(models)) {
      why <- .study_unit_refusal(models[[k]])
      if (is.null(why)) next
      stop(sprintf("compare_models() cannot use `unit = \"study\"` for %s: %s",
                   model_names[[k]], why), call. = FALSE)
    }
  }
  if (criterion == "loo" && !.refit_requested(.moment_match_settings(moment_match))) {
    for (k in seq_along(models)) {
      .refuse_zero_support_loo(models[[k]], "compare_models()",
                               model_names[[k]], unit)
    }
  }
  if (criterion == "waic" && unit == "study") {
    for (k in seq_along(models)) {
      .refuse_zero_support_waic_study(models[[k]], "compare_models()",
                                      model_names[[k]])
    }
  }
  order <- attr(.assert_same_scoring_data(models, model_names,
                                          if (criterion != "dic") unit),
                "order")
  # Refused rather than warned: the approximation's scores are not log
  # probabilities of a normalized distribution, so its difference from a
  # binomial fit's mixes the fit with the missing probability, and the
  # ranking it prints has no reading.
  approx <- vapply(models, .scores_binomial2, logical(1))
  .note_count_row_models(models)
  .note_flagged_rows(models, model_names)
  if (criterion != "dic") .note_intercept_modes(models, unit)
  if (any(approx) && !all(approx)) {
    stop(sprintf(paste0(
      "compare_models() cannot compare %s, whose aggregate rows are scored ",
      "by the two-parameter binomial approximation (agd_likelihood = ",
      "\"binomial2\"), with %s, whose rows are not: the approximation's ",
      "count probabilities can sum to less than one, so the scores are not ",
      "on one footing."
    ), paste(model_names[approx], collapse = ", "),
    paste(model_names[!approx], collapse = ", ")), call. = FALSE)
  }

  if (criterion == "dic") {
    dics <- lapply(models, calculate_dic)
    dic_vals <- vapply(dics, function(d) d$DIC, numeric(1))
    pD_vals <- vapply(dics, function(d) d$pD, numeric(1))

    out <- data.frame(
      Model = model_names,
      DIC = round(dic_vals, 2),
      pD = round(pD_vals, 2),
      Delta_DIC = round(dic_vals - min(dic_vals), 2)
    )

    out <- out[order(out$DIC), ]
    rownames(out) <- NULL

    cat("\nModel Comparison (DIC)\n")
    cat("======================\n\n")
    print(out, row.names = FALSE)
    cat("\nLower DIC = better fit. Delta_DIC > 5 is a rough heuristic for\n")
    cat("meaningful difference, not a formally calibrated threshold.\n")
    cat("DIC should not be the sole basis for model selection.\n")

    return(invisible(out))
  }

  # LOO / WAIC path
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("The 'loo' package is required for LOO/WAIC comparison. ",
         "Install with install.packages('loo').", call. = FALSE)
  }

  # A refusal raised while one model is scored names compare_models() and
  # the model, so that it is about the call made.
  ic_list <- Map(function(m, name) {
    tryCatch(
      if (criterion == "loo") {
        calculate_loo(m, unit = unit, moment_match = moment_match)
      } else {
        calculate_waic(m, unit = unit)
      },
      error = function(e) {
        stop(sprintf("compare_models() stopped scoring %s: %s", name,
                     conditionMessage(e)), call. = FALSE)
      }
    )
  }, models, model_names)
  names(ic_list) <- NULL
  # The units of a fit that lists them in another order, in the first
  # fit's order, since loo_compare() pairs them by position.
  for (k in which(!vapply(order, is.null, logical(1)))) {
    ic_list[[k]] <- .reorder_scoring_units(ic_list[[k]], order[[k]])
  }
  names(ic_list) <- model_names

  cat(sprintf("\nModel Comparison (%s)\n", toupper(criterion)))
  cat(strrep("=", 22), "\n\n", sep = "")
  cmp <- loo::loo_compare(ic_list)
  print(cmp)
  # The statuses of moment matching, with the units already paired.
  matching <- .compare_matching_status(ic_list, model_names)
  if (!is.null(matching)) {
    .print_compare_matching(matching)
    attr(cmp, "moment_match") <- matching$counts
    attr(cmp, "moment_match_pairs") <- matching$pairs
  }
  cat(.model_comparison_interpretation(), sep = "\n")
  cat("\n")
  invisible(cmp)
}


#' Note that LOO and WAIC across intercept modes compare different predictions
#'
#' Fits of the second shape with different intercept modes leave different
#' information about a held-out aggregate arm's intercept, and what remains
#' depends on the unit held out.
#' @param models A list of fits.
#' @param unit The held-out unit of the comparison.
#' @noRd
.note_intercept_modes <- function(models, unit) {
  modes <- vapply(models, function(m) {
    if (.is_network_data(m$data)) m$layout$intercepts %||% NA_character_
    else NA_character_
  }, character(1))
  modes <- unique(modes[!is.na(modes)])
  if (length(modes) < 2L) return(invisible(FALSE))
  remains <- switch(
    unit,
    observation = paste0(
      "Under unit = \"observation\" a held-out patient or aggregate row ",
      "leaves the rest of its arm, which still informs the arm's intercept; ",
      "an aggregate arm of one row leaves nothing of its own, and its ",
      "intercept is then informed by its prior alone under study ",
      "intercepts, by the treatment's other studies under treatment ",
      "intercepts and by the other studies through the between-study ",
      "distribution under hierarchical ones"
    ),
    arm = paste0(
      "Under unit = \"arm\" a held-out aggregate arm's intercept is ",
      "informed by its prior alone under study intercepts, by the ",
      "treatment's other studies under treatment intercepts and by the other ",
      "studies through the between-study distribution under hierarchical ",
      "ones"
    ),
    study = paste0(
      "Under unit = \"study\" a held-out study's intercepts are informed by ",
      "the treatment's other studies under treatment intercepts and drawn ",
      "from the between-study distribution, integrated out, under ",
      "hierarchical ones"
    ),
    paste0(
      "Under unit = \"aggregate\" every aggregate row is held out at once, ",
      "so an aggregate arm's intercept is informed by its prior alone under ",
      "study intercepts, by the patient-level studies of its treatment under ",
      "treatment intercepts and by the patient-level studies through the ",
      "between-study distribution under hierarchical ones"
    )
  )
  message("These fits have different intercept modes (",
          paste(sort(modes), collapse = ", "), "). ", remains, ", so the ",
          "ranking across these modes compares different predictions.")
  invisible(TRUE)
}


#' Stop when fits to two-treatment data meet fits to data of the second shape
#'
#' The two shapes are different data sets: the second names a study and an
#' arm for every row and fits intercepts by study or treatment, while
#' two-treatment data hold one index and one comparator source. Their scores
#' have no common data, whatever the outcomes.
#' @noRd
.assert_same_shape <- function(models, model_names) {
  network <- vapply(models, function(m) .is_network_data(m$data), logical(1))
  if (all(network) || !any(network)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "compare_models() cannot compare %s, fitted to two-treatment data, with ",
    "%s, fitted to data with more than two treatments or studies: the two ",
    "shapes identify their rows differently (by source, or by study and ",
    "arm), and matching the rows of one with those of the other is not ",
    "implemented. Refit the models to one data set; data given with each ",
    "study as its own source have the second shape."
  ), paste(model_names[!network], collapse = ", "),
  paste(model_names[network], collapse = ", ")), call. = FALSE)
}


#' Stop when one fit reads an arm by the joint law and another by its rows
#'
#' A joint fit scores a joint arm's cohort as one observation, its three
#' event margins given its patient margins; a fit of the same arm through
#' one table (`subgroup_method = "primary"`) or its overall row scores that
#' table's rows. They predict different reported outcomes, so their LOO,
#' WAIC and DIC are not on the same observations, whatever their totals.
#' Two joint fits of the same arm compare (for example at different
#' correlations), as do two fits that read it by its rows.
#' @noRd
.assert_same_arm_readings <- function(models, model_names) {
  reading <- lapply(models, function(m) {
    agd <- m$data$agd$data
    if (is.null(agd)) return(NULL)
    key <- paste(agd[[".study"]], agd[[".trt"]], sep = "\r")
    joint <- seq_len(nrow(agd)) %in% .joint_rows(agd)
    list(joint = unique(key[joint]), rows = unique(key[!joint]),
         label = stats::setNames(.subgroup_arm_label(agd[[".study"]],
                                                     agd[[".trt"]]), key))
  })
  for (pair in utils::combn(length(models), 2L, simplify = FALSE)) {
    for (ab in list(pair, rev(pair))) {
      a <- reading[[ab[[1L]]]]
      b <- reading[[ab[[2L]]]]
      both <- intersect(a$joint, b$rows)
      if (!length(both)) next
      stop(sprintf(paste0(
        "compare_models() cannot compare %s, which reads arm %s through the ",
        "joint law of its two tables, with %s, which reads it through ",
        "single tables or its overall row: the two predict different ",
        "reported outcomes (the cohort's three event margins given its ",
        "patient margins, against the rows of one table), so their LOO, ",
        "WAIC and DIC do not score the same observations. Compare fits that ",
        "read the arm the same way."
      ), model_names[[ab[[1L]]]], .and_list(unname(a$label[both])),
      model_names[[ab[[2L]]]]), call. = FALSE)
    }
  }
  invisible(TRUE)
}


#' Stop unless the fits score the same units, and match their order
#'
#' Two fits score the same units when, term by term, each holds the same
#' observations (`.scoring_units()`): the same outcome inputs, compared
#' exactly whatever their storage type, so a change of outcome units fails
#' too; the same study and treatment; and the same row identity, a patient's
#' covariates or an aggregate row's reported summaries, compared where both
#' fits hold them. The fits' likelihoods must describe the same
#' observations on each side (`.observation_kinds()`), and every outcome
#' input either likelihood reads must be held by both, but for a field only
#' some likelihoods of one observation read (`family_fields`). A covariate
#' only one model uses is not compared. With `unit`, each LOO or WAIC unit
#' of one fit must hold exactly the terms of one unit of the other.
#'
#' Fits whose terms are those of the first fit in another order, as far as
#' their stored data rows establish it (`.match_scoring_units()`), are
#' matched to the first fit's order with a message; a fit that does not
#' store its data rows is compared in row order only. Every pair is
#' checked, each on the fields both fits hold, after the alignment. The
#' error names the fields and the models, never the values.
#' @param models A list of `mlumr_fit` objects.
#' @param model_names Their labels.
#' @param unit The LOO and WAIC unit, or `NULL` for DIC.
#' @return `TRUE`, invisibly, with the attribute `order`: for each fit,
#'   `NULL` when its units are in the first fit's order, else the unit of
#'   that fit placed at each of the first fit's units.
#' @noRd
.assert_same_scoring_data <- function(models, model_names, unit = NULL) {
  units <- lapply(models, .scoring_units)
  refuse <- function(i, j, m) {
    a <- model_names[[i]]
    b <- model_names[[j]]
    if (identical(m$why, "ties")) {
      stop(sprintf(paste0(
        "compare_models() cannot pair the terms of %s and %s: the rows of ",
        "one are those of the other in another order, but %d rows that ",
        "agree in every field both fits hold differ in a field only one of ",
        "them holds (a covariate the other model does not use), so which ",
        "row of one is which row of the other cannot be established. Fit ",
        "the models to the data in the same row order."
      ), a, b, m$n_tied), call. = FALSE)
    }
    fields <- paste(m$fields, collapse = ", ")
    if (units[[i]]$rows && units[[j]]$rows) {
      stop(sprintf(paste0(
        "compare_models() needs fits that score the same units, but %s and ",
        "%s differ in %s. Their rows are not the same observations in ",
        "another order either: each term must hold the same outcome, study ",
        "and treatment, and covariates or aggregate summaries where both ",
        "fits hold them. Refit the models to one data set."
      ), a, b, fields), call. = FALSE)
    }
    stop(sprintf(paste0(
      "compare_models() needs fits of the same data in the same row order, ",
      "on the same outcome scale, but %s and %s differ in %s. A fit that ",
      "does not store its data rows is compared in row order only. Refit ",
      "the models to one data set."
    ), a, b, fields), call. = FALSE)
  }
  # Terms are comparable only as densities of the same observations: a
  # mass of a binary outcome against a density of a continuous one, or one
  # aggregate summary against another, has no common scale.
  for (pair in utils::combn(length(models), 2L, simplify = FALSE)) {
    ka <- units[[pair[[1L]]]]$kinds
    kb <- units[[pair[[2L]]]]$kinds
    if (is.null(ka) || is.null(kb)) next
    side <- intersect(names(ka), names(kb))
    side <- side[ka[side] != kb[side]]
    if (!length(side)) next
    s <- side[[1L]]
    stop(sprintf(paste0(
      "compare_models() cannot compare %s, whose %s are read as %s, with ",
      "%s, whose %s are read as %s: their pointwise terms are densities of ",
      "different observations, so their sums are on no common scale. ",
      "Compare fits whose likelihoods describe the same observations."
    ), model_names[[pair[[1L]]]],
    if (s == "ipd") "patients" else "aggregate rows", ka[[s]],
    model_names[[pair[[2L]]]],
    if (s == "ipd") "patients" else "aggregate rows", kb[[s]]),
    call. = FALSE)
  }
  # The order of each fit's terms against the first fit's.
  perm <- vector("list", length(models))
  for (j in seq_along(models)[-1L]) {
    m <- .match_scoring_units(units[[1L]], units[[j]], !is.null(unit))
    if (!is.null(m$why)) refuse(1L, j, m)
    perm[j] <- list(m$perm)
  }
  aligned <- lapply(seq_along(units), function(j) {
    .permute_scoring_unit(units[[j]], perm[[j]])
  })
  # Every other pair, in the first fit's order, on the fields both hold: a
  # field one fit skips against the first can still differ between two
  # later fits that both read it.
  for (pair in utils::combn(length(models), 2L, simplify = FALSE)) {
    if (pair[[1L]] == 1L) next
    m <- .match_scoring_units(aligned[[pair[[1L]]]], aligned[[pair[[2L]]]],
                              !is.null(unit))
    if (is.null(m$why) && !is.null(m$perm) && !is.null(unit)) {
      m <- list(why = "ties", n_tied = sum(m$perm != seq_along(m$perm)))
    }
    if (!is.null(m$why)) refuse(pair[[1L]], pair[[2L]], m)
  }
  out <- perm
  if (!is.null(unit)) {
    unit_label <- sprintf("the units of `unit = \"%s\"`", unit)
    groups <- lapply(models, function(m) .log_lik_units(m, unit)$groups)
    for (j in seq_along(models)[-1L]) {
      n_terms <- length(unlist(groups[[1L]]))
      p <- perm[[j]] %||% seq_len(n_terms)
      u <- if (length(p) == n_terms) {
        .match_scoring_groups(groups[[1L]], groups[[j]], p)
      }
      if (is.null(u)) {
        refuse(1L, j, list(why = "differ", fields = unit_label))
      }
      out[j] <- list(if (identical(u, seq_along(u))) NULL else u)
    }
  }
  moved <- which(!vapply(perm, is.null, logical(1)))
  regrouped <- setdiff(which(!vapply(out, is.null, logical(1))), moved)
  for (j in moved) {
    message(sprintf(paste0(
      "compare_models(): %s holds the terms of %s in another order (%d of ",
      "%d terms move), each with the same outcome, study and treatment, and ",
      "the covariates or aggregate summaries both fits hold. %s"
    ), model_names[[j]], model_names[[1L]],
    sum(perm[[j]] != seq_along(perm[[j]])), length(perm[[j]]),
    if (is.null(unit)) {
      "DIC sums over the terms, so their order does not enter it."
    } else {
      sprintf(paste0("Its units are put in the order of %s's before they ",
                     "are paired."), model_names[[1L]])
    }))
  }
  for (j in regrouped) {
    message(sprintf(paste0(
      "compare_models(): %s lists the units of `unit = \"%s\"` in another ",
      "order than %s, each holding the same terms; they are put in the ",
      "order of %s's before they are paired."
    ), model_names[[j]], unit, model_names[[1L]], model_names[[1L]]))
  }
  invisible(structure(TRUE, order = out))
}


# Chain ids per draw: the backend's labels when stored, else reconstructed
# from the chain-major layout, else a single chain (which inflates r_eff).
.chain_id <- function(object) {
  n_draws <- nrow(object$draws)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || n_draws < 1L) {
    return(integer())
  }
  # Authoritative path: real chain labels captured at fit time.
  stored <- object$chain_ids
  if (!is.null(stored) && is.numeric(stored) && length(stored) == n_draws &&
        all(is.finite(stored))) {
    return(as.integer(stored))
  }
  chains <- object$sampling_args[["chains"]] %||% 1L
  valid_chains <- is.numeric(chains) &&
    length(chains) == 1L &&
    is.finite(chains) &&
    chains >= 1 &&
    chains == as.integer(chains)
  if (!valid_chains) {
    return(rep(1L, n_draws))
  }
  chains <- as.integer(chains)
  iter_per_chain <- n_draws %/% chains
  if (iter_per_chain * chains != n_draws) return(rep(1L, n_draws))
  rep(seq_len(chains), each = iter_per_chain)
}


#' Compute stable relative effective sample sizes from log-likelihoods
#' @noRd
.relative_eff_from_log_lik <- function(log_lik, chain_id) {
  .validate_log_lik_matrix(log_lik)
  col_max <- apply(log_lik, 2L, max)
  stabilized <- sweep(log_lik, 2L, col_max, "-")
  loo::relative_eff(exp(stabilized), chain_id = chain_id)
}



#' Human-readable model label for an mlumr fit or DIC object
#' @noRd
.mlumr_model_label <- function(object) {
  if (inherits(object, "mlumr_dic") && !is.null(object$model)) {
    return(as.character(object$model)[[1L]])
  }

  model <- object$model %||% NA_character_
  if (!is.character(model) || length(model) != 1L || is.na(model)) {
    return("ML-UMR")
  }

  switch(model,
    spfa = "SPFA",
    relaxed = "Relaxed SPFA",
    model
  )
}


#' Use user-supplied comparison names when available
#' @noRd
.comparison_names <- function(models, fallback) {
  user_names <- names(models)
  out <- fallback
  if (!is.null(user_names)) {
    use_user_name <- nzchar(user_names)
    out[use_user_name] <- user_names[use_user_name]
  }
  # Two unnamed fits of one model type would otherwise share a label.
  make.unique(out, sep = " #")
}


#' Check the sampler diagnostics of a fit
#'
#' Warns about divergent transitions, iterations that hit the maximum tree
#' depth, chains that did not come back, a rank-normalized split Rhat above
#' 1.01 or 1.05, and bulk or tail effective sample sizes below 400. Both
#' engines compute Rhat and the effective sample sizes from the draws with the
#' same definitions. A diagnostic the backend did not supply is reported as
#' unavailable rather than read as clean.
#'
#' A quantity the model fixes by construction is not judged and not
#' mentioned: in a parametric survival fit, the shapes of a distribution
#' that has none, `aux_of_mu` (`aux_val`, `aux_val_cmp`) under the
#' exponential and exponential AFT distributions and `aux2_of_mu`
#' (`aux2_val`, `aux2_val_cmp`) under every distribution but the
#' generalized gamma, which the program sets to 1 in every draw. Which
#' quantities these are is read from the distribution, not from the draws.
#' A quantity the model lets vary whose draws are all the same value, a
#' chain that did not move or a parameter held at a bound, gets a warning
#' that names it, as does one with draws that are not finite; other
#' quantities without a diagnostic are counted in a message.
#' [mlumr()] runs this check after sampling; call it again on a stored fit to
#' see the same verdict. It also says whether the resolution of the fit's
#' integration points has been checked, as described under the status line
#' in [check_resolution()]. With ordered aggregate rows it warns about those
#' whose category counts the fit does not reproduce, as [check_row_fit()]
#' describes. It names the arms of two subgroup tables held independent whose
#' association could move a marginal effect by more than half a posterior SD
#' ([nominal_independence()]).
#'
#' @param fit An `mlumr_fit` object, or an `mlumr_mi_fit` (see
#'   [imputations()]), whose fits are each checked, with every warning naming
#'   its imputation.
#' @return `NULL`, invisibly; called for its warnings and messages. For an
#'   `mlumr_mi_fit`, a data frame with one row per imputation: `imputation`,
#'   `chains` (returned), `chains_requested`, `divergent`, `max_treedepth`,
#'   `max_rhat`, `min_ess_bulk` and `min_ess_tail`. A count the backend did
#'   not supply is `NA`.
#' @seealso [mlumr()], [prior_sensitivity()], [check_row_fit()].
#' @export
check_diagnostics <- function(fit) {

  if (inherits(fit, "mlumr_mi_fit")) {
    out <- .mi_check_diagnostics(.resolution_quiet_parts(fit))
    .resolution_message(fit)
    .warn_joint_association(fit)
    return(out)
  }
  .validate_mlumr_fit_object(fit)
  if (!is.null(fit$joint_pool)) {
    # A fit pooled over the nodes of an estimated correlation: the node
    # with the worst diagnostics speaks for the three.
    k <- .joint_worst_node(fit)
    nodes <- fit$joint_pool$nodes
    message(sprintf(paste0(
      "This fit pools three fits at the nodes of an estimated latent ",
      "correlation (%s). The diagnostics below are those of node %d (%s), ",
      "the worst of the three; each node fit is in `fit$joint_pool$fits`."
    ), paste(vapply(signif(nodes$rho, 4L), format, ""), collapse = ", "), k,
    format(signif(nodes$rho[[k]], 4L))))
    node <- fit$joint_pool$fits[[k]]
    node$joint_pool <- NULL
    node$resolution_part <- TRUE
    out <- check_diagnostics(node)
    .resolution_message(fit)
    .warn_joint_association(fit)
    return(out)
  }
  diag <- fit$diagnostics %||% list()
  sampling_args <- fit$sampling_args %||% list()

  # A chain that terminated abnormally is dropped by both backends, so the
  # fit may rest on fewer chains than requested. Report that first.
  n_req <- .diagnostic_count(diag$n_chains_requested)
  n_got <- .diagnostic_count(diag$n_chains_returned)
  # `NA` from the backend means the draws could not be labeled by chain.
  if (n_req > 0 && !isTRUE(n_got > 0) &&
        (is.null(diag$n_chains_returned) ||
           any(is.na(diag$n_chains_returned)))) {
    warning(paste0(
      "The draws could not be labeled by chain, so it is not known whether ",
      "all ", n_req, " requested chain(s) returned. Rhat and the effective ",
      "sample sizes below are computed from the draws as stored. Refit, or ",
      "inspect the backend fit object, before reporting these results."
    ), call. = FALSE)
  }
  if (n_req > 0 && n_got > 0 && n_got < n_req) {
    warning(sprintf(
      paste0("Only %d of %d requested chain(s) returned; the remaining chain(s) ",
             "terminated abnormally. The posterior, Rhat, and every effect ",
             "estimate below are based on the surviving chain(s) only, and Rhat ",
             "is not meaningful from a single chain. Do not report these results ",
             "without refitting successfully."),
      n_got, n_req
    ), call. = FALSE)
  }

  # A count the backend did not supply is unknown, not zero.
  n_divergent <- .transition_count(diag$n_divergent)
  if (is.na(n_divergent)) {
    warning("The number of divergent transitions is not available for this ",
            "fit, so it was not checked. A fit with divergences is not ",
            "distinguishable from a clean one here; inspect the backend fit ",
            "object before reporting these results.", call. = FALSE)
  } else if (n_divergent > 0) {
    warning(sprintf(
      "%d divergent transitions detected. Consider increasing adapt_delta (currently %s).",
      n_divergent, .diagnostic_value(sampling_args[["adapt_delta"]])
    ), call. = FALSE)
  }

  n_max_treedepth <- .transition_count(diag$n_max_treedepth)
  if (is.na(n_max_treedepth)) {
    warning("The number of iterations that hit maximum treedepth is not ",
            "available for this fit, so it was not checked.", call. = FALSE)
  } else if (n_max_treedepth > 0) {
    warning(sprintf(
      "%d iterations hit max treedepth. Consider increasing max_treedepth (currently %s).",
      n_max_treedepth, .diagnostic_value(sampling_args[["max_treedepth"]])
    ), call. = FALSE)
  }

  # A quantity the program fixes is not judged (.fixed_by_construction()).
  # One whose draws explain a missing diagnostic, all equal or not finite,
  # is named once, and the notes below count the rest.
  judged <- .judged_summary(fit)
  causes <- .missing_diagnostic_causes(fit, judged)
  .warn_missing_diagnostic_causes(causes)
  explained <- unlist(causes, use.names = FALSE)
  if (length(explained)) {
    judged <- judged[!as.character(judged$variable) %in% explained, ,
                     drop = FALSE]
  }

  # Keep an infinite Rhat (chains that did not mix); count a missing one
  # rather than dropping it from the maximum.
  n_par <- nrow(judged)
  rhat <- .usable_diagnostic_values(judged$Rhat, n_par)
  .report_missing_diagnostics(rhat, "Rhat", "convergence",
                              judged$variable)
  if (length(rhat$values) > 0L) {
    max_rhat <- max(rhat$values)
    if (max_rhat > 1.05) {
      warning(sprintf(
        "Some Rhat values > 1.05 (max = %s). Chains have likely not converged.",
        .format_diagnostic(max_rhat)
      ), call. = FALSE)
    } else if (max_rhat > 1.01) {
      warning(sprintf(
        "Some Rhat values > 1.01 (max = %s). Chains may not have fully converged.",
        .format_diagnostic(max_rhat)
      ), call. = FALSE)
    }
  }

  ess <- .usable_diagnostic_values(judged$n_eff, n_par)
  .report_missing_diagnostics(ess, "Bulk ESS", "effective sample size",
                              judged$variable)
  if (length(ess$values) > 0L) {
    min_ess <- min(ess$values)
    if (min_ess < 400) {
      warning(sprintf(
        "Some ESS values < 400 (min = %s). Consider running more iterations.",
        .format_diagnostic(min_ess)
      ), call. = FALSE)
    }
  }

  # Tail ESS (Vehtari et al. 2021) guards the reported tail quantiles. An
  # absent or partly missing column is reported, not passed.
  tail_all <- if ("ess_tail" %in% names(judged)) {
    judged$ess_tail
  } else {
    numeric(0)
  }
  tail_vals <- .finite_numeric_values(tail_all)
  n_missing <- length(tail_all) - length(tail_vals)
  if (length(tail_vals) == 0L) {
    hint <- if (!requireNamespace("posterior", quietly = TRUE)) {
      " Install the 'posterior' package to enable this check."
    } else {
      ""
    }
    message("Tail ESS is unavailable for this fit, so tail quantiles were not ",
            "checked.", hint)
  } else {
    if (n_missing > 0L) {
      message(sprintf(
        paste0("Tail ESS is unavailable for %d of %d parameter(s), which were ",
               "not checked; the remaining %d were."),
        n_missing, length(tail_all), length(tail_vals)
      ))
    }
    if (min(tail_vals) < 400) {
      msg <- paste0(
        "Some tail-ESS values < 400 (min = %.1f). Tail quantiles ",
        "(e.g. 2.5%%/97.5%%) may be unreliable; run more iterations."
      )
      warning(sprintf(msg, min(tail_vals)), call. = FALSE)
    }
  }

  # Binary aggregate rows read in part of the posterior by a repair or an
  # incomplete law (check_binomial2()).
  .warn_flagged_rows(fit)
  # Ordered aggregate rows whose category pattern the fit does not give.
  .warn_row_fit(fit)
  .resolution_message(fit)
  .warn_joint_association(fit)
  invisible(NULL)
}


#' Read a non-negative scalar diagnostic count
#' @noRd
.diagnostic_count <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
    return(0)
  }
  as.integer(x)
}


#' Format a diagnostic setting for warning messages
#' @noRd
.diagnostic_value <- function(x) {
  if (is.null(x) || length(x) != 1L || is.na(x)) {
    return("unknown")
  }
  as.character(x)
}


#' Return finite numeric values from a summary column
#' @noRd
.finite_numeric_values <- function(x) {
  if (!is.numeric(x)) {
    return(numeric())
  }
  x[is.finite(x)]
}


#' Split a diagnostic column into usable values and missing ones
#'
#' Keeps an infinite value, which is a diagnostic that came out as bad as it
#' can, and counts a missing one rather than dropping it. An absent or
#' non-numeric column counts as `n_expected` missing diagnostics.
#'
#' @param x A summary column, possibly `NULL`.
#' @param n_expected How many parameters should have had a diagnostic.
#' @return A list with `values`, `n_missing`, `n_total` and `missing_idx`.
#' @noRd
.usable_diagnostic_values <- function(x, n_expected = length(x)) {
  if (!is.numeric(x)) {
    n <- as.integer(max(n_expected, length(x)))
    return(list(values = numeric(), n_missing = n, n_total = n,
                missing_idx = seq_len(n)))
  }
  keep <- !is.na(x)
  list(values = x[keep],
       n_missing = sum(!keep),
       n_total = length(x),
       missing_idx = which(!keep))
}


#' Say how many parameters had no diagnostic, rather than dropping them
#'
#' Names the outcome, not a cause: a missing diagnostic is as consistent with
#' a constant quantity as with stuck chains or non-finite draws.
#'
#' @param d A [.usable_diagnostic_values()] result.
#' @param label Diagnostic name for the message.
#' @param what What the diagnostic measures, for the message.
#' @param variables Parameter names in the same order as the column, or `NULL`.
#' @return `NULL`, invisibly.
#' @noRd
.report_missing_diagnostics <- function(d, label, what, variables = NULL) {
  if (d$n_missing > 0L && d$n_total > 0L) {
    named <- ""
    if (!is.null(variables) && length(variables) == d$n_total) {
      missing_names <- utils::head(as.character(variables)[d$missing_idx], 6L)
      if (length(missing_names)) {
        named <- paste0(" Unavailable for: ",
                        paste(missing_names, collapse = ", "),
                        if (d$n_missing > length(missing_names)) {
                          sprintf(" and %d more.", d$n_missing -
                                    length(missing_names))
                        } else {
                          "."
                        })
      }
    }
    message(sprintf(
      paste0("%s is unavailable for %d of %d parameter(s), which were not ",
             "checked for %s; the remaining %d were.%s A diagnostic that ",
             "could not be computed is legitimately absent for a quantity ",
             "that is constant across every draw, and equally absent when ",
             "the chains are stuck or the draws are not finite."),
      label, d$n_missing, d$n_total, what, d$n_total - d$n_missing, named
    ))
  }
  invisible(NULL)
}


#' Format a diagnostic for a message without turning Inf into a number
#'
#' Four significant digits, with a non-finite value printed by name.
#'
#' @param x A single numeric value.
#' @return A single string.
#' @noRd
.format_diagnostic <- function(x) {
  if (!is.finite(x)) {
    return(as.character(x))
  }
  format(x, digits = 4L)
}


#' Print an unknown count as unknown
#'
#' @param n A count, possibly `NA`.
#' @return A single string.
#' @noRd
.diagnostic_display <- function(n) {
  if (length(n) != 1L || is.na(n)) {
    return("unknown")
  }
  as.character(n)
}


#' Note, inline, that a printed statistic was computed without some parameters
#'
#' @param d A [.usable_diagnostic_values()] result.
#' @return A single string, empty when nothing was missing.
#' @noRd
.missing_suffix <- function(d) {
  if (d$n_missing > 0L && d$n_total > 0L) {
    return(sprintf("(over %d of %d parameters; %d unavailable)",
                   d$n_total - d$n_missing, d$n_total, d$n_missing))
  }
  ""
}


#' Read a transition count that the backend may not have supplied
#'
#' Zero is the count that says the sampler behaved, so an unreported,
#' fractional or out-of-range value is `NA` rather than 0.
#'
#' @param x The recorded count.
#' @return A non-negative integer, or `NA_integer_` when unknown.
#' @noRd
.transition_count <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
        x != trunc(x) || x > .Machine$integer.max) {
    return(NA_integer_)
  }
  as.integer(x)
}


#' The interpretation paragraph the LOO/WAIC comparison prints
#'
#' Callable so a test can assert what users see. The standard error of a
#' difference measures uncertainty about it, not support for it.
#'
#' @return A character vector, one element per printed line.
#' @noRd
.model_comparison_interpretation <- function() {
  c("",
    "elpd_diff is the difference in expected log pointwise predictive",
    "density vs the best model, and se_diff is its standard error: the",
    "uncertainty about that difference, not evidence for it. Read the two",
    "together. A difference small relative to se_diff is not distinguished",
    "from zero by this comparison, whatever se_diff itself is.",
    "Treat any ratio as a heuristic, not a decision rule, and check the",
    "PSIS diagnostics and whether the difference matters for the",
    "prediction you care about.")
}
