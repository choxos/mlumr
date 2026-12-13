# Moment matching for calculate_loo()
#
# `loo::loo_moment_match.default()` moves the posterior draws of a held-out
# unit with a high Pareto k toward the posterior without it, and needs five
# functions to do so: the draws, their transform to the unconstrained space,
# the log posterior density there, and the unit's log likelihood at the
# stored and at the moved draws. Here they are written once, on the Stan
# program the package installs (`stanmodels`), bound to the fit's stored
# data without sampling. The draws stored on the fit are the program's
# constrained parameters, so the same route serves fits made with either
# engine and fits read back from disk, whose rstan model instance is gone.
# The log likelihood at moved draws is the program's own generated
# quantities (`log_lik_ipd`, `log_lik_agd`), never a likelihood written in R.

#' Settings of `moment_match`
#'
#' @param moment_match `FALSE`, `TRUE`, or a list of settings, which means
#'   `TRUE` with them.
#' @return `NULL` when moment matching is not asked for, otherwise a list
#'   with any of `k_threshold`, `max_iters`, `split` and `cov`.
#' @noRd
.moment_match_settings <- function(moment_match) {
  if (isFALSE(moment_match)) return(NULL)
  if (isTRUE(moment_match)) return(list())
  allowed <- c("k_threshold", "max_iters", "split", "cov")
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
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is.null(s$k_threshold) && !number(s$k_threshold)) {
    stop("`moment_match$k_threshold` must be one finite number.", call. = FALSE)
  }
  if (!is.null(s$max_iters) && !(number(s$max_iters) && s$max_iters >= 1 &&
                                   s$max_iters == round(s$max_iters))) {
    stop("`moment_match$max_iters` must be one whole number of at least 1.",
         call. = FALSE)
  }
  for (nm in c("split", "cov")) {
    if (!is.null(s[[nm]]) && !flag(s[[nm]])) {
      stop(sprintf("`moment_match$%s` must be TRUE or FALSE.", nm),
           call. = FALSE)
    }
  }
  s
}


#' PSIS-LOO with moment matching of the units above the Pareto k threshold
#'
#' The ordinary PSIS-LOO of `calculate_loo()` first, on the same unit
#' matrix; then, when some unit's Pareto k is above the threshold,
#' `loo::loo_moment_match.default()` on those units, with the five functions
#' built on the fit's own program by `.loo_mm_stan_engine()`.
#' @param object An `mlumr_fit` object, already past the refusals of
#'   `calculate_loo()`.
#' @param unit The resolved pointwise unit.
#' @param settings From `.moment_match_settings()`.
#' @param ... Passed to [loo::loo()].
#' @return A `psis_loo` object.
#' @noRd
.loo_moment_match <- function(object, unit, settings, ...) {
  log_lik <- .log_lik_by_unit(object, unit)
  chain_id <- .chain_id(object)
  r_eff <- .relative_eff_from_log_lik(log_lik, chain_id)
  loo0 <- loo::loo(log_lik, r_eff = r_eff, ...)
  threshold <- settings$k_threshold %||% min(1 - 1 / log10(nrow(log_lik)), 0.7)
  high <- which(loo0$diagnostics$pareto_k > threshold)
  if (!length(high)) {
    message(sprintf(paste0(
      "Moment matching: no unit has a Pareto k above %s, so the PSIS-LOO ",
      "result is returned as it is."
    ), format(signif(threshold, 3))))
    return(loo0)
  }
  units <- .log_lik_units(object, unit)
  engine <- .loo_mm_stan_engine(object, units$log_lik)
  out <- .loo_mm_run(loo0, engine, units$groups, chain_id, settings, threshold)
  view <- .tieagg_diagnostic_view(object)
  n_ipd <- length(.ordered_log_lik_columns(view$draws, "ipd"))
  labels <- .loo_unit_labels(view, unit, units$groups, n_ipd,
                             ncol(units$log_lik) - n_ipd)
  .loo_mm_report(loo0, out, threshold, labels)
  out
}


#' Say how many units were above the threshold before and after matching
#' @noRd
.loo_mm_report <- function(before, after, threshold, labels) {
  k0 <- before$diagnostics$pareto_k
  k1 <- after$diagnostics$pareto_k
  thr <- format(signif(threshold, 3))
  still <- which(k1 > threshold)
  msg <- sprintf(paste0(
    "Moment matching: %d of %d unit(s) had a Pareto k above %s before ",
    "matching and %d after."
  ), sum(k0 > threshold), length(k0), thr, length(still))
  if (length(still)) {
    shown <- labels[still]
    if (length(shown) > 10L) {
      shown <- c(shown[1:10], sprintf("and %d more", length(still) - 10L))
    }
    msg <- paste0(msg, sprintf(paste0(
      " Still above %s: %s. Their leave-one-out estimates remain unreliable; ",
      "refit without each of them for its exact leave-one-out density."
    ), thr, paste(shown, collapse = "; ")))
  }
  message(msg)
  invisible()
}


#' Run `loo::loo_moment_match.default()` on an engine of five functions
#'
#' The engine is a list: `draws`, the constrained parameter draws (one row
#' per draw, in the order of the stored log likelihood); `unconstrain`,
#' `log_prob` and `log_lik`, functions of a draw matrix or an unconstrained
#' matrix (`log_prob` with the log Jacobian of the constraining transform, as
#' the density of the unconstrained draws); and `ll`, the stored pointwise
#' log likelihood, one column per observation. A unit's term is the sum of
#' its columns, `groups[[i]]`. Each unit's terms are shifted by their largest
#' stored value before loo sees them, since loo exponentiates them without
#' scaling when it computes the relative efficiency, and the shift is added
#' back to `elpd_loo` and `looic` afterwards; `p_loo` does not change.
#' @return The updated `psis_loo` object.
#' @noRd
.loo_mm_run <- function(loo0, engine, groups, chain_id, settings, threshold) {
  shift <- vapply(groups, function(g) {
    max(rowSums(engine$ll[, g, drop = FALSE]))
  }, numeric(1))
  # loo reads a matrix as one column per chain, in the order of the draws,
  # so the matrix is formed only when each chain's draws are contiguous and
  # of one length; otherwise all chains go as one.
  runs <- rle(as.integer(chain_id))
  by_chain <- function(v) {
    if (length(runs$lengths) > 1L && !anyDuplicated(runs$values) &&
          length(unique(runs$lengths)) == 1L && length(v) == length(chain_id)) {
      matrix(v, ncol = length(runs$lengths))
    } else {
      v
    }
  }
  post_draws <- function(x, ...) x$draws
  log_lik_i <- function(x, i, ...) {
    by_chain(rowSums(x$ll[, groups[[i]], drop = FALSE]) - shift[i])
  }
  unconstrain_pars <- function(x, pars, ...) x$unconstrain(pars)
  log_prob_upars <- function(x, upars, ...) x$log_prob(upars)
  log_lik_i_upars <- function(x, upars, i, ...) {
    rowSums(x$log_lik(upars)[, groups[[i]], drop = FALSE]) - shift[i]
  }
  out <- loo::loo_moment_match.default(
    engine, loo0,
    post_draws = post_draws, log_lik_i = log_lik_i,
    unconstrain_pars = unconstrain_pars, log_prob_upars = log_prob_upars,
    log_lik_i_upars = log_lik_i_upars,
    max_iters = settings$max_iters %||% 30L, k_threshold = threshold,
    split = settings$split %||% TRUE, cov = settings$cov %||% TRUE,
    cores = 1
  )
  # The units loo matched are those above the threshold before.
  moved <- which(loo0$diagnostics$pareto_k > threshold)
  pw <- out$pointwise
  pw[moved, "elpd_loo"] <- pw[moved, "elpd_loo"] + shift[moved]
  pw[moved, "looic"] <- -2 * pw[moved, "elpd_loo"]
  # loo 2.10 exponentiates a matched unit's estimate twice when it computes
  # its Monte Carlo SE, so that SE is not reported.
  pw[moved, "mcse_elpd_loo"] <- NA_real_
  out$pointwise <- pw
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


#' The five functions of moment matching on a fit's own Stan program
#'
#' Binds the installed program to the fit's stored data through rstan
#' without sampling (`chains = 0`), then reads the parameter draws stored on
#' the fit. Before any matching it evaluates the program's pointwise log
#' likelihood at every stored draw and requires it to reproduce the stored
#' terms, so a fit made by another version of the program, or with draws
#' stored with too few digits, is refused rather than matched.
#' @param object An `mlumr_fit` object.
#' @param ll The stored pointwise log likelihood in the order of
#'   `.log_lik_units()`: patients, then one column per aggregate
#'   observation.
#' @return An engine for `.loo_mm_run()`.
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
  if (!is.null(object$draws$lp__)) {
    .loo_mm_anchor(matrix(log_prob(env$upars)),
                   matrix(as.numeric(object$draws$lp__)), model$program,
                   what = "log density (lp__)")
  }
  list(draws = draws, unconstrain = unconstrain, log_prob = log_prob,
       log_lik = log_lik, ll = ll)
}


#' Refuse moment matching of a fit by name
#' @noRd
.loo_mm_refuse <- function(why) {
  stop("calculate_loo() cannot use moment matching for this fit: ", why,
       call. = FALSE)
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
      .loo_mm_refuse(sprintf(paste0(
        "it was sampled from the Stan program %s, which this version of ",
        "mlumr no longer installs (it installs %s). Refit with this version ",
        "for moment matching, or use moment_match = FALSE."
      ), native, paste(names(stanmodels), collapse = ", ")))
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
  if (length(missing_fields)) {
    .loo_mm_refuse(sprintf(paste0(
      "its stored Stan data lack %s, which the installed program %s ",
      "declares, so the fit was made by an earlier version of mlumr. Refit ",
      "with this version for moment matching, or use moment_match = FALSE."
    ), paste(missing_fields, collapse = ", "), program))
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
      "data%s. Refit with this version for moment matching, or use ",
      "moment_match = FALSE."
    ), program, if (nzchar(detail)) paste0(" (", detail, ")") else ""))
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
      "the fit does not store the draws of %s, which moment matching moves. ",
      "Refit keeping every parameter of the program."
    ), paste(utils::head(absent, 5L), collapse = ", ")))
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
  agd <- which(startsWith(model$out, "log_lik_agd."))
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
  if (!identical(dim(at_stored), dim(ll))) {
    .loo_mm_refuse(sprintf(paste0(
      "the installed program %s gives %d pointwise log-likelihood column(s) ",
      "where the fit stores %d, so it is not the program the fit was made ",
      "with. Refit with this version for moment matching."
    ), program, ncol(at_stored), ncol(ll)))
  }
  err <- abs(at_stored - ll) / pmax(1, abs(ll))
  worst <- suppressWarnings(max(err))
  if (!is.finite(worst) || worst > 1e-8) {
    .loo_mm_refuse(sprintf(paste0(
      "the installed program %s does not reproduce the %s ",
      "stored on the fit at its stored draws (largest relative ",
      "difference %s), so the fit was made by another version of the ",
      "program or its draws were stored with too few digits (cmdstanr fits ",
      "made with `sig_figs` below 18). Refit with this version for moment ",
      "matching."
    ), program, what, format(signif(worst, 3))))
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
    return(paste("study", view$data$studies$study[sort(unique(study))]))
  }
  ipd_label <- function(i) {
    if (network) {
      paste0("patient ", i, " (", arm_name(view$layout$arm_ipd[i]), ")")
    } else {
      paste0("patient ", i, " (", view$data$index_treatment %||% "index", ")")
    }
  }
  agd_arm <- if (n_agd) .agd_arm_map(view, n_agd) else integer(0)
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
