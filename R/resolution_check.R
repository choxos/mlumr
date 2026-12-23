# The fit-level check of the integration resolution ---------------------------
#
# A fit integrates each aggregate row over `n_int` points. The check rebuilds
# the fit's data at `factor * n_int` points under the stored construction,
# evaluates the program's log density under both at every stored draw,
# reweights the draws by the ratio of the two (Pareto smoothed), and reads
# each watched estimand on the finer points with the package's own readers.


# The Stan data of a fit at other points ----------------------------------------

#' The Stan data `mlumr()` builds for a fit's design from other data
#'
#' The arguments are those a refit replays (`.refit_args()`), resolved as
#' `mlumr()` resolves them, and the data go through `.mlumr_build_stan_data()`
#' and, for survival data, the tie aggregation, as in `mlumr()`. The design is
#' built unrotated; `.resolution_hold_rotation()` then applies the fit's own
#' rotation.
#' @param fit An `mlumr_fit`.
#' @param data The fit's data with other integration points.
#' @return The Stan data, with the attributes the fit's own carry.
#' @noRd
.resolution_stan_data <- function(fit, data) {
  .resolution_known_family(fit)
  args <- .refit_args(fit, verbose = FALSE)
  mc <- fit$model_controls %||% list()
  network <- .is_network_data(data)
  model <- fit$model
  center_used <- .resolve_center(args$center, data$covariates)
  # The fit's layout without judging its identification again: mlumr() did
  # so when it fitted, and the Stan data do not depend on the verdicts.
  layout <- .layout_skeleton(data, model = model, intercepts = mc$intercepts,
                             slope_class = mc$slope_class, relax = mc$relax,
                             agd_likelihood = args$agd_likelihood,
                             cutpoints = args$cutpoints)
  likelihoods <- .resolve_likelihoods(data, args$link, args$agd_likelihood,
                                      verbose = FALSE)
  family <- likelihoods$family
  relaxed <- identical(layout$model, "relaxed") && !network
  resolved <- .resolve_prior_names(args$prior_beta,
                                   if (relaxed) args$prior_beta_comparator,
                                   data$covariates)
  prior_beta <- .state_autoscale_mode(resolved$prior_beta)
  prior_beta_comparator <- .state_autoscale_mode(resolved$prior_beta_comparator)
  prior_trt <- prior_het <- NULL
  if (isTRUE(layout$hierarchical)) {
    prior_het <- args$prior_het
    prior_trt <- .validate_hierarchical_priors(args$prior_trt, prior_het)
  }
  prior_aux <- prior_aux2 <- prior_smooth <- NULL
  aux_reg <- aux_reg_priors <- NULL
  if (identical(family, "survival")) {
    prior_aux <- args$prior_aux %||% default_prior_aux()
    prior_aux2 <- args$prior_aux2 %||% prior_aux
    prior_smooth <- args$prior_smooth %||% default_prior_smooth()
    aux_reg <- .resolve_aux_regression(args$aux_regression, data,
                                       fit$surv_info, args$knots,
                                       check_ipd = FALSE)
    aux_reg_priors <- .resolve_aux_reg_priors(aux_reg, fit$surv_info,
                                              args$prior_aux_reg,
                                              args$prior_aux_reg_smooth)
  } else if (identical(family, "negbinomial")) {
    prior_aux <- args$prior_aux %||% default_prior_dispersion()
  } else if (identical(family, "ordered")) {
    # The gap prior as fitted: NULL is the anchored conditional Dirichlet.
    prior_aux <- args$prior_aux
  }
  optimization <- .resolve_optimization(args$optimization)
  prepared <- .mlumr_build_stan_data(
    data = data, family = family, link_info = likelihoods$link_info,
    prior_intercept = args$prior_intercept, prior_beta = prior_beta,
    prior_beta_comparator = prior_beta_comparator,
    prior_sigma = args$prior_sigma, surv_info = fit$surv_info,
    prior_aux = prior_aux, prior_aux2 = prior_aux2,
    prior_smooth = prior_smooth, n_knots = args$n_knots %||% 7L,
    knots = args$knots, pred_times = args$pred_times,
    rmst_horizon = args$rmst_horizon, n_rmst_grid = args$n_rmst_grid %||% 100L,
    aux_by = args$aux_by, model = layout$model, center = center_used,
    qr = FALSE, optimization = optimization %in% c("all", "reuse"),
    layout = layout, prior_trt = prior_trt, prior_het = prior_het,
    likelihoods = likelihoods, cutpoints = args$cutpoints %||% "shared",
    aux_reg = aux_reg, aux_reg_priors = aux_reg_priors
  )
  stan_data <- prepared$stan_data
  if (identical(family, "survival")) {
    stan_data <- .tieagg_prepare_survival(
      stan_data, collapse = optimization %in% c("all", "tieagg")
    )
  }
  .resolution_hold_rotation(stan_data, fit$stan_data)
}


#' The families whose Stan data `.resolution_stan_data()` rebuilds
#' @noRd
.resolution_families <- c("binomial", "normal", "poisson", "negbinomial",
                          "survival", "ordered")


#' Refuse a fit of a family the builder does not know
#'
#' The fit's family and the likelihood of each of its sides must be ones
#' whose Stan data the builder makes as `mlumr()` makes them; another
#' would fail inside the builder, or build data that are not the fit's.
#' @noRd
.resolution_known_family <- function(fit) {
  known <- c(.resolution_families, .agd_likelihood_names)
  given <- unique(c(fit$family %||% NA_character_,
                    unname(fit$likelihood %||% character(0))))
  unknown <- given[is.na(given) | !given %in% known]
  if (length(unknown)) {
    .resolution_refuse(sprintf(paste0(
      "its family or likelihood %s is not one whose Stan data this check ",
      "rebuilds (families %s; aggregate likelihoods %s)."
    ), paste0("\"", unknown, "\"", collapse = ", "),
    paste(.resolution_families, collapse = ", "),
    paste(.agd_likelihood_names, collapse = ", ")))
  }
  invisible(TRUE)
}


#' Hold the fitted rotation of the design
#'
#' Under `qr = TRUE` the fit's rotation `R_inv` is computed from the design
#' of the patients, the integration points and the cells together, so it
#' reads the points: a rotation computed again on other points would give
#' each stored draw of the rotated coefficients other coefficients, other
#' priors and another likelihood of the patients. The fit's own rotation is
#' kept instead: the rotated design of the points is their unrotated design
#' times the fitted `R_inv`, and the patients keep the fitted rotated rows,
#' so the coefficients, the priors and the patients' terms of every draw are
#' the fit's. Without the rotation `R_inv` is the identity and nothing moves.
#' @param stan_data Stan data built with `qr = FALSE`.
#' @param fitted The fit's own Stan data.
#' @noRd
.resolution_hold_rotation <- function(stan_data, fitted) {
  if (!isTRUE(as.logical(fitted$qr))) return(stan_data)
  r_inv <- fitted$R_inv
  rotate <- function(a) {
    if (is.null(a) || !length(a)) return(a)
    d <- dim(a)
    nb <- d[length(d)]
    flat <- matrix(a, ncol = nb)
    array(flat %*% r_inv, d)
  }
  stan_data$Xq_int <- rotate(stan_data$Xq_int)
  if (!is.null(stan_data$Xq_cell)) stan_data$Xq_cell <- rotate(stan_data$Xq_cell)
  stan_data$Xq_ipd <- fitted$Xq_ipd
  stan_data$R_inv <- r_inv
  stan_data$qr <- fitted$qr
  stan_data
}


#' Compare two lists of Stan data field by field
#'
#' Numbers agree within a relative `1e-10` (a rotated design is a product of
#' matrices, computed in another order), everything else exactly.
#' @return The names of the fields that differ.
#' @noRd
.resolution_fields_differ <- function(a, b) {
  nm <- union(names(a), names(b))
  same <- vapply(nm, function(n) {
    x <- a[[n]]
    y <- b[[n]]
    if (is.numeric(x) && is.numeric(y)) {
      if (!identical(dim(x), dim(y)) || length(x) != length(y)) return(FALSE)
      if (!length(x)) return(TRUE)
      dif <- abs(as.numeric(x) - as.numeric(y))
      return(isTRUE(all(dif <= 1e-10 * pmax(1, abs(as.numeric(y))))))
    }
    identical(x, y)
  }, logical(1))
  nm[!same]
}


# Refusals --------------------------------------------------------------------

#' Refuse to check a fit, naming why
#' @noRd
.resolution_refuse <- function(why) {
  stop(errorCondition(paste0("check_resolution() cannot check this fit: ", why),
                      class = "mlumr_resolution_refusal", call = NULL))
}


#' The refusals of the program's binding, in the words of this check
#'
#' The binding and its anchors are those of moment matching in
#' `calculate_loo()`; their refusals name that use, which is replaced.
#' @noRd
.resolution_reword <- function(code) {
  tryCatch(code, error = function(e) {
    msg <- conditionMessage(e)
    lead <- "calculate_loo() cannot use moment matching for this fit: "
    if (!startsWith(msg, lead)) stop(e)
    msg <- substring(msg, nchar(lead) + 1L)
    msg <- gsub("moment matching moves", "this check reads", msg, fixed = TRUE)
    msg <- gsub(", or use moment_match = FALSE", "", msg, fixed = TRUE)
    msg <- gsub("for moment matching", "to check its resolution", msg,
                fixed = TRUE)
    .resolution_refuse(msg)
  })
}


#' Refuse a fit whose integration points cannot be rebuilt
#' @noRd
.resolution_require_points <- function(fit) {
  data <- fit$data
  if (!isTRUE(data$has_integration) || is.null(data$integration_points)) {
    .resolution_refuse(paste0(
      "its data have no integration points, so there is no resolution to ",
      "check."
    ))
  }
  if (.all_rows_stratified(data)) {
    .resolution_refuse(paste0(
      "every aggregate row is given as strata, whose points are the strata ",
      "themselves with their counts, so the integral is exact at any number ",
      "of points and there is no resolution to check."
    ))
  }
  if (is.null(data$integration_specs)) {
    .resolution_refuse(paste0(
      "its data store no integration specification (they were integrated ",
      "by an earlier version of mlumr), so their points cannot be rebuilt at ",
      "another resolution. Rerun add_integration() and mlumr()."
    ))
  }
  invisible(TRUE)
}


# The Stan side ---------------------------------------------------------------

#' The data the full program is bound to
#'
#' As `mlumr()` sends it to the sampler: without attributes, and for a
#' survival fit with one retained row, the per-row fields as arrays. Unlike
#' the binding of moment matching the prediction and RMST grids are kept,
#' since the survival estimands are read on them.
#' @noRd
.resolution_sampler_data <- function(stan_data, family) {
  sd <- stan_data
  attributes(sd) <- attributes(sd)["names"]
  if (identical(family, "survival") && identical(as.integer(sd$n_agd), 1L)) {
    per_row <- intersect(c("agd_time", "agd_start_time", "agd_delay_time",
                           "agd_status", "agd_arm", "agd_count"), names(sd))
    sd[per_row] <- lapply(sd[per_row], as.array)
  }
  sd
}


#' An installed program bound to Stan data, without sampling
#' @noRd
.resolution_instance <- function(program, stan_data, family) {
  sd <- .resolution_sampler_data(stan_data, family)
  printed <- character(0)
  con <- textConnection("printed", "w", local = TRUE)
  op <- options(try.outFile = con)
  on.exit({
    options(op)
    close(con)
  })
  instance <- tryCatch(
    suppressMessages(rstan::sampling(stanmodels[[program]], data = sd,
                                     chains = 0L, seed = 1L)),
    error = function(e) e
  )
  sfi <- if (inherits(instance, "error")) NULL else
    tryCatch(instance@.MISC$stan_fit_instance, error = function(e) NULL)
  if (is.null(sfi) || is.na(tryCatch(rstan::get_num_upars(instance),
                                     error = function(e) NA))) {
    detail <- if (inherits(instance, "error")) conditionMessage(instance) else
      paste(trimws(printed), collapse = " ")
    .resolution_refuse(sprintf(paste0(
      "rstan could not bind the installed program %s to the fit's data at ",
      "the finer points%s."
    ), program, if (nzchar(detail)) paste0(" (", detail, ")") else ""))
  }
  list(instance = instance, sfi = sfi,
       out = sfi$constrained_param_names(TRUE, TRUE))
}


#' The Stan side of the check for one fit
#'
#' The installed program bound to the fit's stored data reproduces its
#' pointwise log likelihood and `lp__` at the stored draws (the anchors of
#' moment matching), and gives the unconstrained draws. `evaluate()` binds
#' the program to other Stan data and returns, at the stored draws, the log
#' density with its Jacobian (`lp`) and everything the program writes,
#' named as the fit stores its draws (`gq`), for the draws in `rows`.
#' @param fit An `mlumr_fit`.
#' @return A list: `lp_fitted`, the log density at the stored draws on the
#'   stored data; `evaluate(stan_data, rows = NULL, lp = TRUE)`.
#' @noRd
.resolution_stan_engine <- function(fit) {
  ll <- .log_lik_units(fit, "observation")$log_lik
  eng <- .resolution_reword(.loo_mm_stan_engine(fit, ll))
  upars <- eng$unconstrain(eng$draws)
  program <- eng$model$program
  network <- .is_network_data(fit$data)
  evaluate <- function(stan_data, rows = NULL, lp = TRUE) {
    b <- .resolution_instance(program, stan_data, fit$family)
    rows <- rows %||% seq_len(nrow(upars))
    lp_val <- if (lp) {
      vapply(rows, function(s) {
        rstan::log_prob(b$instance, upars[s, ], adjust_transform = TRUE,
                        gradient = FALSE)
      }, numeric(1))
    }
    vals <- vapply(rows, function(s) b$sfi$constrain_pars(upars[s, ]),
                   numeric(length(b$out)))
    gq <- t(matrix(vals, nrow = length(b$out)))
    cols <- .loo_mm_column_names(b$out)
    if (!network) cols <- .two_treatment_names(cols, fit$family, fit$model)
    colnames(gq) <- cols
    list(lp = lp_val, gq = gq)
  }
  list(lp_fitted = eng$lp, evaluate = evaluate)
}


# One fit at finer points -----------------------------------------------------

#' The fit's data and Stan data at another number of points
#'
#' The same routine at the fit's own `n_int` must give the points and the
#' Stan data the fit stores, or the finer data would not be the fit's design
#' at finer points.
#' @return A list: `data`, `stan_data`.
#' @noRd
.resolution_fine_data <- function(fit, n_fine) {
  .resolution_require_points(fit)
  rebuild <- function(n) {
    tryCatch(.integration_at_n_int(fit$data, n), error = function(e) {
      .resolution_refuse(paste0("its points cannot be rebuilt (",
                                conditionMessage(e), ")"))
    })
  }
  same <- rebuild(fit$data$n_int)
  if (!identical(same$integration_points, fit$data$integration_points) ||
        !identical(same$joint_cells, fit$data$joint_cells)) {
    .resolution_refuse(paste0(
      "its stored integration specification does not rebuild the points it ",
      "was fitted with, so points rebuilt at another resolution would not be ",
      "its design. Rerun add_integration() and mlumr()."
    ))
  }
  differ <- .resolution_fields_differ(.resolution_stan_data(fit, same),
                                      fit$stan_data)
  if (length(differ)) {
    .resolution_refuse(sprintf(paste0(
      "the Stan data this version of mlumr builds from its data differ from ",
      "those it was fitted with (%s), so it was made by another version. ",
      "Refit with this version to check its resolution."
    ), paste(utils::head(differ, 5L), collapse = ", ")))
  }
  fine <- rebuild(n_fine)
  list(data = fine, stan_data = .resolution_stan_data(fit, fine))
}


#' One fit's draws read at the fitted and at the finer points
#'
#' The log ratio of the program's log density under the finer data to that
#' under the fitted data, at each stored draw. Priors and the patients' terms
#' do not read the points (the rotation is held), so the ratio is that of the
#' aggregate likelihoods; this is checked at every draw against the
#' program's own pointwise terms. The estimands are read by the package's
#' readers on the fit and on a copy of it that holds the finer data and the
#' program's output on them at the same draws.
#' @return A list: `lr`, `chain_id`, `coarse` and `fine` (draws by
#'   estimand), `labels`, `n_int`, `n_fine`.
#' @noRd
.resolution_component <- function(fit, n_fine, watch) {
  fine <- .resolution_fine_data(fit, n_fine)
  engine <- .resolution_stan_engine(fit)
  at_fine <- engine$evaluate(fine$stan_data)
  lr <- at_fine$lp - engine$lp_fitted
  .resolution_check_ratio(fit, at_fine$gq, lr)
  cols <- intersect(colnames(at_fine$gq), names(fit$draws))
  # The program's output on the stored data reproduces the stored draws, so
  # the output on the finer data is named and placed as the fit's.
  probe <- seq_len(min(10L, nrow(fit$draws)))
  again <- engine$evaluate(fit$stan_data, rows = probe, lp = FALSE)$gq
  stored <- as.matrix(fit$draws[probe, cols, drop = FALSE])
  worst <- .resolution_relative_gap(again[, cols, drop = FALSE], stored)
  if (worst > 1e-8) {
    .resolution_refuse(sprintf(paste0(
      "the installed program does not reproduce the generated quantities ",
      "stored on the fit at its stored draws (largest relative difference ",
      "%s). Refit with this version to check its resolution."
    ), format(signif(worst, 3))))
  }
  fine_fit <- fit
  fine_fit$data <- fine$data
  fine_fit$stan_data <- fine$stan_data
  fine_fit$stanfit <- NULL
  fine_fit$draws[cols] <- as.data.frame(at_fine$gq[, cols, drop = FALSE])
  coarse <- .resolution_estimands(fit, watch)
  fine_est <- .resolution_estimands(fine_fit, watch)
  if (!identical(coarse$labels, fine_est$labels)) {
    stop("Internal error: the estimands at the finer points are not those ",
         "at the fitted points.", call. = FALSE)
  }
  list(lr = lr, chain_id = fit$chain_ids, coarse = coarse$draws,
       fine = fine_est$draws, labels = coarse$labels,
       n_int = as.integer(fit$data$n_int), n_fine = as.integer(n_fine),
       rhat = .resolution_max_rhat(fit),
       support_grows = .resolution_support_grows(fit, fine_fit))
}


#' Can the support of an aggregate row be larger at the finer points?
#'
#' The likelihoods of `.zero_support_likelihood()` end inside the parameter
#' space, and where they end depends on the points. Parameters possible at
#' the finer points only have no draw, so the weights cannot reach them and
#' no diagnostic of the weights shows it. The region matters when the
#' posterior reaches the end of the fitted support: some draw is within one
#' SD of it (`.row_support_slack()`, in SDs over the draws) and is further
#' inside at the finer points, by more than a hundredth of an SD.
#' @param fine The fit holding the finer Stan data at the same draws.
#' @noRd
.resolution_support_grows <- function(fit, fine) {
  a <- .row_support_slack(fit)
  if (is.null(a)) return(FALSE)
  b <- .row_support_slack(fine)
  any(vapply(seq_len(ncol(a)), function(k) {
    s <- stats::sd(a[is.finite(a[, k]), k])
    isTRUE(s > 0) &&
      any(a[, k] < s & b[, k] - a[, k] > 0.01 * s, na.rm = TRUE)
  }, logical(1)))
}


#' The largest relative gap between two arrays of numbers
#'
#' `|a - b| / max(1, |b|)` elementwise; entries that are both the same
#' infinity, or both not a number, agree; an entry that is finite on one
#' side only, or `NA` on one side only, gives `Inf`.
#' @return One number, `0` for empty arrays.
#' @noRd
.resolution_relative_gap <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  if (!length(a)) return(0)
  both <- (is.na(a) & is.na(b)) |
    (is.infinite(a) & is.infinite(b) & sign(a) == sign(b))
  gap <- abs(a - b) / pmax(1, abs(b))
  gap[both] <- 0
  gap[is.na(gap)] <- Inf
  max(gap)
}


#' The largest Rhat of a fit's summary
#'
#' `NA` when the summary has none. The check reads the stored draws as a
#' sample of the posterior, so draws that have not converged (above 1.05,
#' the level at which `check_diagnostics()` warns) leave it nothing to judge.
#' @noRd
.resolution_max_rhat <- function(fit) {
  r <- suppressWarnings(as.numeric(fit$summary$Rhat))
  r <- r[!is.na(r)]
  if (!length(r)) NA_real_ else max(r)
}


#' Check that the log ratio is the change of the aggregate terms
#'
#' The program's pointwise terms at the finer data (`log_lik_agd`, each
#' survival row times the tied pseudo-individuals it holds, and
#' `log_lik_joint`) less those stored, summed, must equal the log ratio of
#' the densities at every draw, and the patients' terms must not move.
#' @noRd
.resolution_check_ratio <- function(fit, gq, lr) {
  # A survival row that holds tied pseudo-individuals stands for
  # `agd_count` of them; its term is one pseudo-individual's.
  count <- fit$stan_data$agd_count
  pick <- function(x, pattern) {
    cols <- grep(pattern, colnames(x), value = TRUE)
    if (!length(cols)) return(rep(0, nrow(x)))
    m <- as.matrix(x[, cols, drop = FALSE])
    if (!is.null(count) && startsWith(pattern, "^log_lik_agd")) {
      k <- as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", cols))
      m <- sweep(m, 2L, as.numeric(count[k]), "*")
    }
    rowSums(m)
  }
  stored <- as.matrix(fit$draws[, grep("^log_lik_", names(fit$draws)),
                                drop = FALSE])
  d_agd <- pick(gq, "^log_lik_agd\\[") - pick(stored, "^log_lik_agd\\[") +
    pick(gq, "^log_lik_joint\\[") - pick(stored, "^log_lik_joint\\[")
  d_ipd <- pick(gq, "^log_lik_ipd\\[") - pick(stored, "^log_lik_ipd\\[")
  worst <- max(.resolution_relative_gap(lr, d_agd),
               .resolution_relative_gap(d_ipd, 0 * d_ipd))
  if (worst > 1e-8) {
    .resolution_refuse(sprintf(paste0(
      "the change of its log density at the finer points is not the change ",
      "of its aggregate likelihood terms (largest relative difference %s), ",
      "so something other than the aggregate rows reads the points and the ",
      "draws cannot be reweighted."
    ), format(signif(worst, 3))))
  }
  invisible(TRUE)
}


# Estimands -------------------------------------------------------------------

#' The estimands a check watches by default
#'
#' The fit's headline marginal effects and predictions, as `marginal_effects()`
#' and `predict()` give them by default. For a survival fit the predictions
#' are the restricted mean survival times (one number per treatment and
#' population, where the default curves give one per prediction time); for
#' data with more than two treatments or studies, which have no default
#' population, every study population (`population = ".all"`).
#' @noRd
.resolution_watch <- function(fit, effects, predictions) {
  first <- if (inherits(fit, "mlumr_mi_fit")) fit$fits[[1L]] else fit
  network <- .is_network_data(first$data)
  fill <- function(args, survival_type = NULL) {
    if (is.null(args)) return(NULL)
    if (!is.list(args) || (length(args) && (is.null(names(args)) ||
                                              any(!nzchar(names(args)))))) {
      return(NA)
    }
    if (network && is.null(args$population) && is.null(args$newdata)) {
      args$population <- ".all"
    }
    if (!is.null(survival_type) && identical(first$family, "survival") &&
          is.null(args$type)) {
      args$type <- survival_type
    }
    args
  }
  out <- list(marginal_effects = fill(effects),
              predict = fill(predictions, "rmst"))
  for (nm in names(out)) {
    if (identical(out[[nm]], NA)) {
      stop(sprintf(paste0("`%s` must be NULL or a list of named arguments ",
                          "of %s()."),
                   c(marginal_effects = "effects",
                     predict = "predictions")[[nm]], nm), call. = FALSE)
    }
  }
  for (nm in names(out)) {
    bad <- intersect(names(out[[nm]]), c("object", "summary", "probs"))
    if (length(bad)) {
      stop(sprintf("check_resolution() sets %s of %s() itself.",
                   paste0("`", bad, "`", collapse = ", "), nm), call. = FALSE)
    }
  }
  out <- Filter(Negate(is.null), out)
  if (!length(out)) {
    stop("`effects` and `predictions` are both NULL, so there is nothing to ",
         "watch.", call. = FALSE)
  }
  out
}


#' The watched estimands of a fit, draw by draw
#'
#' Each reader is called with `summary = FALSE` for the draws and with
#' `summary = TRUE` for the labels. The draws of a reader come wide (one
#' column per estimand) or stacked by group (rows of one group per draw,
#' groups named by the columns the summary also has, or by non-numeric
#' columns), as `.mi_estimand()` reads them.
#' @return A list: `draws`, draws by estimand; `labels`, a data frame with
#'   `estimand` and `source`.
#' @noRd
.resolution_estimands <- function(fit, watch) {
  draws <- list()
  labels <- list()
  for (nm in names(watch)) {
    fun <- switch(nm, marginal_effects = marginal_effects,
                  predict = predict.mlumr_fit)
    call_it <- function(summary) {
      suppressMessages(suppressWarnings(do.call(
        fun, c(list(fit), watch[[nm]], list(summary = summary))
      )))
    }
    d <- call_it(FALSE)
    s <- call_it(TRUE)
    read <- .resolution_read_draws(d, s)
    draws[[nm]] <- read$draws
    labels[[nm]] <- data.frame(estimand = read$labels, source = nm,
                               stringsAsFactors = FALSE)
  }
  list(draws = do.call(cbind, unname(draws)),
       labels = do.call(rbind, unname(labels)))
}


#' The label of one estimand, from its row of an effect or prediction table
#'
#' The one place a label of an estimand row is composed. The text columns of
#' the row in their order (the effect, the treatments, the studies, the
#' contrast, the population, the study effect), then the times: `at_time`
#' as "at t = x", `horizon` as "to t = x", `time` as "t = x". A field that is
#' missing or empty is left out, never written as `NA`; the columns in `drop`
#' are left out. Alone, a row that names a `contrast` drops its parts
#' (`treatment_a`, `study_a`, `treatment_b`, `study_b`), which the contrast
#' says; a table's labels are composed by `.estimand_labels()`, which keeps
#' a part wherever it is needed to tell rows apart.
#' @param row A one-row data frame or a named list.
#' @param drop The columns left out; `NULL` for the default above.
#' @param show Numeric columns written as "name value" (an identifier such
#'   as a covariate profile's number), after the text columns.
#' @return One string, empty when the row has no field to show.
#' @noRd
.estimand_label <- function(row, drop = NULL, show = character(0)) {
  row <- as.list(row)
  if (is.null(drop)) {
    drop <- "variable"
    if (!is.null(row$contrast) && !is.na(row$contrast)) {
      drop <- c(drop, .estimand_contrast_parts)
    }
  }
  times <- c(at_time = "at t = %s", horizon = "to t = %s", time = "t = %s")
  shown <- character(0)
  for (nm in setdiff(names(row), drop)) {
    v <- row[[nm]]
    if (length(v) != 1L || is.na(v)) next
    if (nm %in% names(times) && is.numeric(v)) {
      shown <- c(shown, sprintf(times[[nm]], format(v)))
    } else if (nm %in% show) {
      shown <- c(shown, sprintf("%s %s", nm, format(v)))
    } else if (!is.numeric(v)) {
      v <- as.character(v)
      if (nzchar(v)) shown <- c(shown, v)
    }
  }
  paste(shown, collapse = ", ")
}


#' The columns of a contrast row that its `contrast` text says
#' @noRd
.estimand_contrast_parts <- c("treatment_a", "study_a", "treatment_b",
                              "study_b")


#' The labels of the rows of an effect or prediction table
#'
#' Each row's label by `.estimand_label()`. The parts of a contrast are left
#' out while the labels stay distinct; where two rows would share a label, a
#' part that varies between them is put back, part by part, and then a
#' numeric identifier that varies between them (a covariate profile's
#' number; never a summary such as `mean` or a quantile), until the labels
#' tell the rows apart. Rows that still share a label keep the program's
#' `variable` name as a last resort.
#' @param tab A data frame, one row per estimand.
#' @return A character vector, one label per row.
#' @noRd
.estimand_labels <- function(tab) {
  tab <- as.data.frame(tab, stringsAsFactors = FALSE)
  if (!nrow(tab)) return(character(0))
  drop <- "variable"
  if ("contrast" %in% names(tab)) {
    drop <- c(drop, intersect(.estimand_contrast_parts, names(tab)))
  }
  show <- character(0)
  make <- function(drop) {
    vapply(seq_len(nrow(tab)), function(i) {
      .estimand_label(tab[i, , drop = FALSE], drop = drop, show = show)
    }, "")
  }
  lab <- make(drop)
  repeat {
    dup <- lab %in% lab[duplicated(lab)]
    if (!any(dup)) return(lab)
    varies <- Filter(function(p) {
      any(tapply(as.character(tab[[p]][dup]), lab[dup], function(v) {
        length(unique(v)) > 1L
      }))
    }, intersect(drop, .estimand_contrast_parts))
    if (length(varies)) {
      drop <- setdiff(drop, varies[[1L]])
    } else {
      summary_col <- paste0("^(mean|sd|median|se|mcse|rhat|ess.*|n_eff|",
                            "q[0-9.]+|[0-9.]+%|lower|upper|p_.*)$")
      ids <- names(tab)[vapply(tab, is.numeric, logical(1)) &
                          !grepl(summary_col, names(tab), ignore.case = TRUE)]
      ids <- setdiff(ids, c(show, "at_time", "horizon", "time"))
      ids <- Filter(function(nm) {
        any(tapply(tab[[nm]][dup], lab[dup], function(v) {
          length(unique(v)) > 1L
        }))
      }, ids)
      if (!length(ids)) break
      show <- c(show, ids[[1L]])
    }
    lab <- make(drop)
  }
  dup <- lab %in% lab[duplicated(lab)]
  if ("variable" %in% names(tab)) {
    lab[dup] <- paste(lab[dup], as.character(tab$variable[dup]), sep = ", ")
  }
  lab
}


#' Draws of a reader as a matrix of draws by estimand, with labels
#' @noRd
.resolution_read_draws <- function(d, s) {
  d <- as.data.frame(d)
  s <- as.data.frame(s)
  numeric_col <- vapply(d, is.numeric, logical(1))
  keys <- union(intersect(names(d), names(s)), names(d)[!numeric_col])
  vals <- setdiff(names(d)[numeric_col], keys)
  if (!length(keys)) {
    m <- as.matrix(d[vals])
    lab <- vals
    if (nrow(s) == length(vals)) {
      lab <- .estimand_labels(s)
      lab[!nzchar(lab)] <- vals[!nzchar(lab)]
    }
    return(list(draws = unname(m), labels = unname(lab)))
  }
  groups <- unique(d[keys])
  rownames(groups) <- NULL
  per <- lapply(seq_len(nrow(groups)), function(g) {
    at <- Reduce(`&`, lapply(keys, function(k) d[[k]] %in% groups[[k]][g]))
    as.matrix(d[at, vals, drop = FALSE])
  })
  n <- vapply(per, nrow, integer(1))
  if (length(unique(n)) != 1L) {
    stop("Internal error: the groups of an estimand hold different numbers ",
         "of draws.", call. = FALSE)
  }
  m <- do.call(cbind, per)
  keys_lab <- .estimand_labels(groups)
  lab <- unlist(lapply(seq_len(nrow(groups)), function(g) {
    if (length(vals) == 1L) keys_lab[[g]] else
      paste(keys_lab[[g]], vals, sep = ", ")
  }))
  list(draws = unname(m), labels = lab)
}


# The assessment ---------------------------------------------------------------

#' Pareto-smoothed importance weights of one fit's draws
#'
#' `lr` is the log density at the finer points less that at the fitted
#' points. Weights are `exp(lr)`, Pareto smoothed by `loo::psis()` with the
#' relative efficiency of the ratios over the chains, normalized to sum to
#' one. Ratios equal at every draw (to `1e-10`) give equal weights, with no
#' Pareto k. A draw whose density at the finer points is zero (`lr =
#' -Inf`) has weight zero, as `loo::psis()` gives it; a ratio that is not a
#' number or is infinitely large has no weight, and the check refuses.
#' @return A list: `w`, `k` (`NA` for equal ratios), `ess`, `r_eff`.
#' @noRd
.resolution_weights <- function(lr, chain_id = NULL) {
  S <- length(lr)
  chain_id <- if (length(chain_id) == S && !anyNA(chain_id)) chain_id else
    rep(1L, S)
  if (anyNA(lr) || any(lr == Inf) || all(lr == -Inf)) {
    .resolution_refuse(sprintf(paste0(
      "the log density ratio of the finer to the fitted points is not a ",
      "number, infinite, or minus infinity at every draw (%d of %d draws), ",
      "so the draws cannot be reweighted."
    ), sum(is.na(lr) | lr == Inf | lr == -Inf), S))
  }
  if (diff(range(lr)) <= 1e-10) {
    return(list(w = rep(1 / S, S), k = NA_real_, ess = S, r_eff = 1))
  }
  ratio <- exp(lr - max(lr))
  r_eff <- suppressWarnings(loo::relative_eff(ratio, chain_id = chain_id))
  if (!is.finite(r_eff) || r_eff <= 0) r_eff <- 1
  ps <- suppressWarnings(loo::psis(lr, r_eff = r_eff))
  w <- as.numeric(stats::weights(ps, log = FALSE, normalize = TRUE))
  list(w = w, k = as.numeric(ps$diagnostics$pareto_k),
       ess = as.numeric(ps$diagnostics$n_eff), r_eff = r_eff)
}


#' The Pareto k above which importance weights are not trusted
#'
#' `min(1 - 1 / log10(S), 0.7)` for `S` draws, the threshold of `loo`.
#' @noRd
.resolution_k_threshold <- function(S) min(1 - 1 / log10(S), 0.7)


#' Are the weights of a part trusted?
#'
#' A Pareto k at most `threshold` (or none, for equal weights) and at least
#' `min_ess` effective draws; a k or an effective sample size that is not a
#' number is not trusted.
#' @noRd
.resolution_trusted <- function(k, ess, threshold, min_ess) {
  (is.na(k) && !is.nan(k) || isTRUE(k <= threshold)) && isTRUE(ess >= min_ess)
}


#' Shift of each estimand of one fit, with its parts and Monte Carlo error
#'
#' With normalized weights `w` and draws `c` (fitted points) and `f` (finer
#' points) of an estimand: the fitted mean `m_c = mean(c)`, the finer mean
#' with the draws as they are `m_i = mean(f)` and reweighted
#' `m_f = sum(w f)`. The shift is `m_f - m_c`, its integral part
#' `m_i - m_c` and its posterior part `m_f - m_i`. The Monte Carlo variance
#' of the finer mean is that of the mean of `S w (f - m_f)` over the draws
#' (`.resolution_mc_error()`); that of the shift is
#' `.resolution_shift_error()`'s.
#' An estimand that is not finite at some draw, in the fitted or the finer
#' reading (a median not reached, a ratio over zero, a link at its
#' boundary), has none of these: its row is `NA` but for `undefined`, the
#' number of such draws.
#' @return A data frame, one row per estimand: `mean`, `var`, `fine_mean`,
#'   `integral_mean`, `fine_mcse`, `undefined`.
#' @noRd
.resolution_shift <- function(coarse, fine, w, chain_id = NULL) {
  S <- nrow(coarse)
  chain_id <- if (length(chain_id) == S && !anyNA(chain_id)) chain_id else
    rep(1L, S)
  out <- lapply(seq_len(ncol(coarse)), function(j) {
    c_j <- coarse[, j]
    f_j <- fine[, j]
    undefined <- sum(!is.finite(c_j) | !is.finite(f_j))
    if (undefined > 0L) {
      return(c(mean = NA_real_, var = NA_real_, fine_mean = NA_real_,
               integral_mean = NA_real_, fine_mcse = NA_real_,
               undefined = undefined))
    }
    m_c <- mean(c_j)
    m_f <- sum(w * f_j)
    c(mean = m_c, var = stats::var(c_j), fine_mean = m_f,
      integral_mean = mean(f_j),
      fine_mcse = .resolution_mc_error(S * w * (f_j - m_f), chain_id),
      undefined = 0)
  })
  as.data.frame(do.call(rbind, out))
}


#' The Monte Carlo error of the standardized shift from one part's draws
#'
#' The shift is `D = (M_f - M) / s`, with `M` and `s` the mean and the SD of
#' the fitted mixture. A draw moves `D` through the difference of the means
#' and through `s`, whose variance is estimated from the same draws: the
#' linearized term of a draw of this part is
#' `(S w (f - m_f) - (c - m_c)) / s - D / (2 s^2) (q - mean(q))` with
#' `q = (c - M)^2`. The derivative of the variance in `M` is zero.
#' @param part The part's `.resolution_shift()`.
#' @param mean,sd,shift `M`, `s` and `D`, one per estimand; `NA` for an
#'   estimand without a posterior SD.
#' @return One number per estimand, in fitted posterior SDs.
#' @noRd
.resolution_shift_error <- function(coarse, fine, w, chain_id, part, mean, sd,
                                    shift) {
  S <- nrow(coarse)
  chain_id <- if (length(chain_id) == S && !anyNA(chain_id)) chain_id else
    rep(1L, S)
  vapply(seq_len(ncol(coarse)), function(j) {
    if (is.na(shift[[j]])) return(NA_real_)
    z <- (coarse[, j] - mean[[j]]) / sd[[j]]
    x <- (S * w * (fine[, j] - part$fine_mean[[j]]) -
            (coarse[, j] - part$mean[[j]])) / sd[[j]]
    .resolution_mc_error(x - shift[[j]] / 2 * (z^2 - base::mean(z^2)),
                         chain_id)
  }, numeric(1))
}


#' The Monte Carlo error of the mean of a series of draws
#'
#' `sqrt(sum(x^2) / S^2)` for a centered series `x`, divided by the relative
#' efficiency of the series over the chains (at most one).
#' @noRd
.resolution_mc_error <- function(x, chain_id) {
  S <- length(x)
  v <- sum(x^2) / S^2
  if (!is.finite(v)) return(NA_real_)
  if (v > 0) {
    r <- suppressWarnings(loo::relative_eff(x - min(x) + 1,
                                            chain_id = chain_id))
    if (is.finite(r) && r > 0) v <- v / min(1, r)
  }
  sqrt(v)
}


#' Assess the shifts of the watched estimands over the fit's components
#'
#' A fit is one component; a fit to imputed data has one per imputation,
#' mixed in equal proportions; a fit pooled over an estimated latent
#' correlation one per node, at the rule's weights. Each component is
#' reweighted on its own and the components are then combined at their fixed
#' proportions, as the fit combines them: the fitted mean is
#' `sum(p_k m_c,k)`, the fitted SD that of the mixture, the finer mean
#' `sum(p_k m_f,k)`, and the Monte Carlo SE at most `sum(p_k mcse_k)`: the
#' parts are sampled at one seed, so their errors are not independent, and
#' equal parts have equal draws.
#' Every quantity is then in units of the fitted posterior SD.
#'
#' Verdicts: an estimand is not assessed when the draws of a component have
#' not converged (largest Rhat above 1.05), when the support of a component's
#' likelihood can be larger at the finer points
#' (`.resolution_support_grows()`), when the weights of a component
#' are not trusted (Pareto k above `k_threshold`, or an effective sample
#' size below `min_ess`), or when the shift's Monte Carlo error does not
#' place it on one side of the tolerance (`|shift| - 2 mcse <= tolerance <
#' |shift| + 2 mcse`); it is beyond tolerance when `|shift| - 2 mcse >
#' tolerance` and within it when `|shift| + 2 mcse <= tolerance`.
#' @param components A list of components, each a list with `lr`,
#'   `chain_id`, `coarse`, `fine`, `labels`, `n_int`, `n_fine` and `label`.
#' @param proportions The proportions of the components, summing to one.
#' @return A list: `estimands` (data frame), `components` (data frame).
#' @noRd
.resolution_assess <- function(components, proportions, tolerance,
                               k_threshold = NULL, min_ess = 100) {
  comp_rows <- list()
  parts <- list()
  weights <- list()
  for (i in seq_along(components)) {
    cmp <- components[[i]]
    S <- length(cmp$lr)
    wt <- .resolution_weights(cmp$lr, cmp$chain_id)
    thr <- k_threshold %||% .resolution_k_threshold(S)
    trusted <- .resolution_trusted(wt$k, wt$ess, thr, min_ess)
    rhat <- cmp$rhat %||% NA_real_
    converged <- is.na(rhat) || rhat <= 1.05
    sh <- .resolution_shift(cmp$coarse, cmp$fine, wt$w, cmp$chain_id)
    parts[[i]] <- sh
    weights[[i]] <- wt$w
    comp_rows[[i]] <- data.frame(
      component = cmp$label %||% "fit", proportion = proportions[[i]],
      n_int = cmp$n_int, n_int_fine = cmp$n_fine, draws = S,
      pareto_k = wt$k, k_threshold = thr, ess = wt$ess, trusted = trusted,
      max_rhat = rhat, converged = converged,
      support_grows = isTRUE(cmp$support_grows),
      stringsAsFactors = FALSE
    )
  }
  comp <- do.call(rbind, comp_rows)
  p <- proportions
  get <- function(nm) sapply(parts, function(x) x[[nm]])
  as_mat <- function(x) matrix(x, ncol = length(parts))
  m_c <- as_mat(get("mean"))
  v_c <- as_mat(get("var"))
  m_f <- as_mat(get("fine_mean"))
  m_i <- as_mat(get("integral_mean"))
  se_f <- as_mat(get("fine_mcse"))
  undefined <- rowSums(as_mat(get("undefined")))
  mean_c <- drop(m_c %*% p)
  sd_c <- sqrt(drop((v_c + (m_c - mean_c)^2) %*% p))
  mean_f <- drop(m_f %*% p)
  mean_i <- drop(m_i %*% p)
  defined <- undefined == 0
  # An estimand that does not vary over the draws, but for the rounding of
  # its mean, has no posterior SD and no Monte Carlo error; it is within
  # tolerance when it does not move, and beyond it when it does.
  still <- defined & !is.na(sd_c) & sd_c <= 1e-12 * abs(mean_c)
  scale <- ifelse(defined & !still & !is.na(sd_c), sd_c, NA_real_)
  in_sd <- function(move) {
    move[still] <- ifelse(abs(move) <= 1e-12 * abs(mean_c), 0,
                          sign(move) * Inf)[still]
    move[!still] <- (move / scale)[!still]
    move
  }
  shift <- in_sd(mean_f - mean_c)
  integral <- in_sd(mean_i - mean_c)
  posterior <- in_sd(mean_f - mean_i)
  # The parts are sampled at the fit's one seed, so their errors can move
  # together: the sum bounds the error whatever their correlation.
  fine_mcse <- drop(se_f %*% p)
  se <- as_mat(vapply(seq_along(components), function(i) {
    cmp <- components[[i]]
    .resolution_shift_error(cmp$coarse, cmp$fine, weights[[i]], cmp$chain_id,
                            parts[[i]], mean_c, scale,
                            ifelse(still, NA_real_, shift))
  }, numeric(length(shift))))
  mcse_sd <- drop(se %*% p)
  mcse_sd[still] <- 0
  judged <- !is.na(shift) & !is.na(mcse_sd)
  band_lo <- ifelse(judged, abs(shift) - 2 * mcse_sd, NA_real_)
  band_hi <- ifelse(judged, abs(shift) + 2 * mcse_sd, NA_real_)
  verdict <- rep("not assessed", length(shift))
  reason <- rep("Monte Carlo error", length(shift))
  verdict[judged & band_lo > tolerance] <- "beyond tolerance"
  verdict[judged & band_hi <= tolerance] <- "within tolerance"
  reason[verdict != "not assessed"] <- ""
  total <- sum(comp$draws)
  reason[defined & !judged] <- "no posterior SD"
  reason[!defined] <- sprintf("undefined at %d of %d draws",
                              undefined[!defined], total)
  if (!all(comp$trusted)) reason[defined] <- "weights not trusted"
  if (any(comp$support_grows)) reason[defined] <- "support may be larger"
  if (!all(comp$converged)) reason[] <- "draws not converged"
  verdict[reason != ""] <- "not assessed"
  est <- data.frame(components[[1L]]$labels, mean = mean_c, sd = sd_c,
                    fine_mean = mean_f, fine_mcse = fine_mcse,
                    shift = shift, mcse = mcse_sd,
                    integral = integral, posterior = posterior,
                    verdict = verdict, reason = reason,
                    undefined = as.integer(undefined),
                    stringsAsFactors = FALSE)
  rownames(est) <- NULL
  list(estimands = est, components = comp)
}


#' The overall verdict and what to do
#'
#' Beyond tolerance when any estimand is; otherwise not assessed when any
#' is; otherwise within tolerance.
#' @noRd
.resolution_verdict <- function(estimands, components, n_int, n_fine) {
  v <- estimands$verdict
  verdict <- if (any(v == "beyond tolerance")) "beyond tolerance" else
    if (any(v == "not assessed")) "not assessed" else "within tolerance"
  advice <- switch(
    verdict,
    "within tolerance" = sprintf(paste0(
      "The fitted %d points resolve these estimands: on %d points they move ",
      "less than the tolerance."
    ), n_int, n_fine),
    "beyond tolerance" = sprintf(paste0(
      "The fitted %d points do not resolve these estimands. Refit at ",
      "n_int = %d (add_integration(n_int = %d), or check_resolution(fit, ",
      "refit = TRUE)) and check again."
    ), n_int, n_fine, n_fine),
    "not assessed" = if (!all(components$converged %||% TRUE)) {
      sprintf(paste0(
        "The draws of the fit have not converged (largest Rhat %s, above ",
        "1.05), and the check reads them as a sample of the posterior, so ",
        "it cannot judge the shift. Resolve the sampling first ",
        "(check_diagnostics()) and check again."
      ), format(signif(max(components$max_rhat, na.rm = TRUE), 3)))
    } else if (any(components$support_grows)) {
      sprintf(paste0(
        "The likelihood of an aggregate row is zero on part of the parameter ",
        "space, the posterior reaches the end of that part, and the part can ",
        "be smaller at %d points: the fit has no draws there for the check ",
        "to reweight. Refit at n_int = %d (check_resolution(fit, refit = ",
        "TRUE)) and compare."
      ), n_fine, n_fine)
    } else if (!all(components$trusted)) {
      sprintf(paste0(
        "The posterior moves too far at %d points for its draws to be ",
        "reweighted (Pareto k above its threshold or too few effective ",
        "draws). Refit at n_int = %d (check_resolution(fit, refit = TRUE)) ",
        "and compare."
      ), n_fine, n_fine)
    } else if (any(estimands$reason %in% "Monte Carlo error")) {
      paste0(
        "The Monte Carlo error of the check does not place every shift on ",
        "one side of the tolerance. Draw more (a longer fit), or refit at ",
        sprintf("n_int = %d and compare.", n_fine)
      )
    } else {
      "Some estimands could not be judged; see their `reason`."
    }
  )
  undefined <- startsWith(estimands$reason %||% character(0), "undefined")
  if (any(undefined)) {
    advice <- paste(advice, sprintf(paste0(
      "%d estimand(s) are not finite at some draws (a median not reached, a ",
      "ratio over zero, a link at its boundary): %s. They are not assessed; ",
      "the others are judged."
    ), sum(undefined), paste(estimands$estimand[undefined], collapse = "; ")))
  }
  list(verdict = verdict, advice = advice)
}


# Components of a fit ----------------------------------------------------------

#' The ordinary fits a fit is made of, with their proportions
#'
#' A fit to imputed data is the equal mixture of its imputations' fits; a fit
#' pooled over an estimated latent correlation is the mixture of its node
#' fits at the rule's weights (1/6, 2/3, 1/6); a fit to imputed data whose
#' imputations are pooled is both, in turn.
#' @return A list of lists with `fit`, `proportion` and `label`.
#' @noRd
.resolution_parts <- function(fit, proportion = 1, label = NULL) {
  if (inherits(fit, "mlumr_mi_fit")) {
    m <- length(fit$fits)
    return(unlist(lapply(seq_len(m), function(k) {
      .resolution_parts(fit$fits[[k]], proportion / m,
                        paste(c(label, sprintf("imputation %d", k)),
                              collapse = ", "))
    }), recursive = FALSE))
  }
  if (!inherits(fit, "mlumr_fit")) {
    stop("`fit` must be an mlumr_fit or an mlumr_mi_fit object.",
         call. = FALSE)
  }
  pool <- fit$joint_pool
  if (!is.null(pool)) {
    w <- pool$nodes$weight
    return(unlist(lapply(seq_along(pool$fits), function(k) {
      .resolution_parts(pool$fits[[k]], proportion * w[[k]],
                        paste(c(label, sprintf("node %d (rho %s)", k,
                                               format(signif(pool$nodes$rho[[k]],
                                                             3)))),
                              collapse = ", "))
    }), recursive = FALSE))
  }
  list(list(fit = fit, proportion = proportion, label = label %||% "fit"))
}


#' The fitted number of points of a fit
#' @noRd
.resolution_n_int <- function(fit) {
  parts <- .resolution_parts(fit)
  n <- unique(vapply(parts, function(p) as.integer(p$fit$data$n_int),
                     integer(1)))
  if (length(n) != 1L) {
    .resolution_refuse(sprintf(paste0(
      "its fits use different numbers of integration points (%s)."
    ), paste(n, collapse = ", ")))
  }
  n
}


#' The family of a fit, for the default cap
#' @noRd
.resolution_family <- function(fit) {
  .resolution_parts(fit)[[1L]]$fit$family
}


# Check and refit ---------------------------------------------------------------

#' One check of a fit at `factor` times its points
#' @noRd
.resolution_once <- function(fit, factor, watch, tolerance, k_threshold,
                             min_ess) {
  n_int <- .resolution_n_int(fit)
  n_fine <- as.integer(ceiling(factor * n_int))
  parts <- .resolution_parts(fit)
  comps <- lapply(parts, function(p) {
    cmp <- .resolution_component(p$fit, n_fine, watch)
    cmp$label <- p$label
    cmp
  })
  labels <- lapply(comps, `[[`, "labels")
  if (!all(vapply(labels, identical, logical(1), labels[[1L]]))) {
    .resolution_refuse(paste0(
      "its fits give the watched estimands different labels, so their ",
      "shifts cannot be combined."
    ))
  }
  assessed <- .resolution_assess(
    comps, vapply(parts, `[[`, numeric(1), "proportion"), tolerance,
    k_threshold = k_threshold, min_ess = min_ess
  )
  v <- .resolution_verdict(assessed$estimands, assessed$components, n_int,
                           n_fine)
  c(assessed, v, list(n_int = n_int, n_int_fine = n_fine))
}


#' Refit a fit at another number of points
#'
#' Each ordinary fit is refitted with its own arguments (`.refit_args()`)
#' and its data rebuilt at `n_int` under the stored construction; a pooled
#' fit is refitted from its data, so `mlumr()` pools the new fits; a fit to
#' imputed data is refitted imputation by imputation and mixed again.
#' @noRd
.resolution_refit <- function(fit, n_int, dots) {
  if (inherits(fit, "mlumr_mi_fit")) {
    fits <- .mi_lapply(fit$fits, function(f) .resolution_refit(f, n_int, dots),
                       messages = FALSE)
    first <- fits[[1L]]
    return(structure(list(fits = fits, m = length(fits),
                          family = first$family, model = first$model,
                          link = first$link, likelihood = first$likelihood,
                          engine = first$engine,
                          seed = first$sampling_args[["seed"]]),
                     class = "mlumr_mi_fit"))
  }
  args <- .refit_args(fit, verbose = FALSE)
  args$data <- .integration_at_n_int(fit$data, n_int)
  .refit(args, .refit_dots(dots, "check_resolution", names(args)))
}


#' Check whether a fit's integration points resolve its estimands
#'
#' A fit integrates each aggregate row over `n_int` points. The check asks
#' whether more points would move what the fit reports. It rebuilds the
#' fit's data at `factor * n_int` points under the construction it was
#' integrated with, reads the fit's posterior draws again on them, and
#' reports for each watched estimand how far it moves, in units of its
#' posterior standard deviation.
#'
#' @details
#' **What is computed.** At every stored draw the fit's own Stan program
#' gives its log density under the fitted data and under the data at the
#' finer points. Priors and the patients' terms do not read the points (under
#' `qr = TRUE` the fitted rotation is held, since a rotation computed again
#' on other points would read them), so the difference is the change of the
#' aggregate likelihood; the check verifies this at every draw against the
#' program's pointwise terms and refuses a fit for which it does not hold.
#' The draws are reweighted by the ratio, `w_s` proportional to
#' `exp(lp_fine(s) - lp_fitted(s))`, Pareto smoothed (`loo::psis()`), so the
#' reweighted draws approximate the posterior the fit would have at the finer
#' points. Each watched estimand is read by `marginal_effects()` or
#' `predict()` on the fit and on a copy that holds the finer data and the
#' program's output on them at the same draws. With `m` the fitted posterior
#' mean, `m_i` the mean on the finer points with the draws as they are and
#' `m_f` the reweighted mean on the finer points, the shift is
#' `(m_f - m) / sd`: its integral part `(m_i - m) / sd` is the move of the
#' estimand's own integral, and its posterior part `(m_f - m_i) / sd` the
#' move of the posterior. An estimand of the patients' own population has no
#' integral part. The Monte Carlo error of the shift holds that of the
#' means and that of `sd`, which is estimated from the same draws. An
#' estimand that does not vary over the draws has no `sd`: its shift is 0
#' when it does not move and infinite when it does.
#'
#' **Verdicts.** A shift counts as within or beyond tolerance only when it
#' is clear of `tolerance` by twice its Monte Carlo error, and is otherwise
#' not assessed: each estimand is within tolerance when `|shift| + 2 mcse`
#' is at most `tolerance`, beyond tolerance when `|shift| - 2 mcse` exceeds
#' it, and not assessed when its Monte Carlo error does not place it on one
#' side, when it is not finite at some draw in the fitted or the finer
#' reading (a median not reached on the prediction grid, a ratio over zero,
#' a link at its boundary; the others are still judged), when the fit's
#' draws have not converged (a largest Rhat above
#' 1.05, as `check_diagnostics()` warns; more points do not mend that, so a
#' refit stops there), when the likelihood of an aggregate row
#' (`agd_likelihood = "binomial2"` or `"binomial_moments"`) is zero on part
#' of the parameter space, the draws reach the end of that part and the part
#' can be smaller at the finer points (the fit has no draws there, and the
#' weights cannot show it), or when the weights are not trusted: a Pareto k above
#' `k_threshold` (by default `min(1 - 1 / log10(S), 0.7)` for `S` draws) or
#' an effective sample size below `min_ess`. Weights that are not trusted
#' mean the posterior moves too far to be reweighted, which is itself a
#' reason to refit. The overall verdict is beyond tolerance if any estimand
#' is, else not assessed if any is, else within tolerance; the result says
#' what to do.
#'
#' **Fits of several parts.** A fit to imputed data is checked imputation by
#' imputation and a fit pooled over an estimated latent correlation node by
#' node; each part is reweighted on its own, and the parts are combined at
#' the proportions the fit mixes them in (equal for imputations; 1/6, 2/3,
#' 1/6 for the nodes), so the reweighting does not change the mixture. The
#' parts are sampled at the same seed, so their Monte Carlo errors are added
#' at those proportions rather than combined as independent ones.
#'
#' **Refitting.** With `refit = TRUE` a fit whose verdict is not within
#' tolerance is refitted at the finer number of points, with its own
#' arguments and seed, and checked again, until the verdict is within
#' tolerance or the next refit would exceed `max_n_int`. The last fit is
#' returned in `$fit`, and each round in `$history`.
#'
#' **The status line.** After fitting, `mlumr()` says in one message line
#' whether the resolution of the fit's integration points has been checked,
#' and `check_diagnostics()` says it beside its own lines. No check is run
#' to say it. A fit that has not been checked says "The resolution of the
#' integration points (n_int = N) has not been checked; check_resolution(fit)
#' checks it.": call `check_resolution(fit)`, or `check_resolution(fit,
#' refit = TRUE)` to refit until it passes. A fit returned by
#' `check_resolution()` carries the result in `$resolution`, which `print()`
#' and `summary()` show: checked within tolerance at its own `n_int`, it says
#' nothing; beyond tolerance or not assessed, it says "was checked: beyond
#' tolerance" (or "not assessed") and the check's `advice` says what to do. A
#' fit without aggregate rows, without covariates, or whose rows are all
#' strata, says nothing.
#' The line follows `verbose` as the fit's other messages do:
#' `mlumr(verbose = FALSE)` does not say it, on every path (a fit to imputed
#' data and a pooled fit say it once for the whole), and refits read only
#' for their estimates never do; `check_diagnostics()`, whose lines do not
#' read `verbose`, always says it.
#'
#' The check binds the fit's Stan program to its data, as moment matching in
#' [calculate_loo()] does, so a fit made by another version of mlumr, or
#' without the draws of every parameter or `lp__`, is refused. A fit whose
#' aggregate rows are all given as strata has no resolution to check.
#'
#' @param fit An `mlumr_fit`, or an `mlumr_mi_fit` for imputed data.
#' @param factor How many times the fitted number of points the check reads
#'   (default 2): the finer data have `ceiling(factor * n_int)` points.
#' @param effects The marginal effects to watch: a list of named arguments
#'   of [marginal_effects()] (default `list()`, its defaults, with every
#'   study population, `population = ".all"`, for data with more than two
#'   treatments or studies), or `NULL` to watch none.
#' @param predictions The predictions to watch: a list of named arguments of
#'   [predict.mlumr_fit()] (default `list()`, its defaults, with
#'   `type = "rmst"` for a survival fit and `population = ".all"` for data
#'   with more than two treatments or studies), or `NULL`.
#' @param tolerance The largest shift accepted, in posterior SDs (default
#'   0.05).
#' @param refit Refit at the finer number of points when the verdict is not
#'   within tolerance, and check again (default `FALSE`).
#' @param max_n_int The largest number of points a refit may use (default
#'   16 times the default `n_int` of the fit's family: 4096, or 1024 for
#'   survival data).
#' @param k_threshold The Pareto k above which the weights are not trusted;
#'   `NULL` (default) for `min(1 - 1 / log10(S), 0.7)`.
#' @param min_ess The smallest effective sample size of the weights that is
#'   trusted (default 100).
#' @param ... Sampler and backend controls for the refits, as in
#'   [prior_sensitivity()].
#' @return An object of class `mlumr_resolution`, a list with:
#'   \describe{
#'     \item{`estimands`}{A data frame, one row per watched estimand:
#'       `estimand` and `source` (the reader), `mean` and `sd` (the fitted
#'       posterior), `fine_mean` (reweighted, on the finer points) and
#'       `fine_mcse` (its Monte Carlo error, in the estimand's units),
#'       `shift`,
#'       `mcse`, `integral` and `posterior` (the shift, its Monte Carlo
#'       error and its two parts, in fitted posterior SDs), `verdict`,
#'       `reason` (why an estimand is not assessed: draws not converged,
#'       support may be larger, weights not trusted, undefined at some draws,
#'       Monte Carlo error)
#'       and `undefined` (the draws at which the estimand is not finite).}
#'     \item{`components`}{A data frame, one row per part of the fit:
#'       `component`, `proportion`, `n_int`, `n_int_fine`, `draws`,
#'       `pareto_k`, `k_threshold`, `ess`, `trusted`, `max_rhat`,
#'       `converged` and `support_grows` (the likelihood can be positive at
#'       the finer points where the fit has no draws).}
#'     \item{`verdict`, `advice`}{The overall verdict and what to do.}
#'     \item{`n_int`, `n_int_fine`, `factor`, `tolerance`}{The settings of
#'       the last check.}
#'     \item{`history`}{A data frame, one row per check: `round`, `n_int`,
#'       `n_int_fine`, `verdict`, `max_shift` and `pareto_k`.}
#'     \item{`capped`}{`TRUE` when a refit would have exceeded `max_n_int`.}
#'     \item{`fit`}{The last fit checked (the fit given, unless refitted),
#'       with the result in `$resolution`, which `print()` and `summary()`
#'       of the fit show. A fit without it says, in one message line, that
#'       its resolution has not been checked and how to check it: `mlumr()`
#'       says it after fitting unless `verbose = FALSE`, as it says its other
#'       fit messages, and `check_diagnostics()` beside its other lines,
#'       which do not read `verbose`. A fit checked within tolerance at its
#'       own `n_int` says nothing, and so does a fit without aggregate
#'       rows, without covariates, or whose rows are all strata. No check is run by either.}
#'   }
#' @seealso [check_integration()] for the points against the declared
#'   distributions, before fitting.
#' @examples
#' \dontrun{
#' res <- check_resolution(fit)
#' res
#' res$estimands
#' # Refit until 0.05 posterior SD is met:
#' res <- check_resolution(fit, refit = TRUE)
#' fit <- res$fit
#' }
#' @export
check_resolution <- function(fit, factor = 2, effects = list(),
                             predictions = list(), tolerance = 0.05,
                             refit = FALSE, max_n_int = NULL,
                             k_threshold = NULL, min_ess = 100, ...) {
  if (!inherits(fit, c("mlumr_fit", "mlumr_mi_fit"))) {
    stop("`fit` must be an mlumr_fit or an mlumr_mi_fit object.",
         call. = FALSE)
  }
  .require_covariates(fit$data, "check_resolution",
                      "judges the integration over the covariates")
  .resolution_check_number(factor, "factor", lower = 1, open = TRUE)
  .resolution_check_number(tolerance, "tolerance", lower = 0, open = TRUE)
  .validate_flag(refit, "refit")
  if (!is.null(k_threshold)) {
    .resolution_check_number(k_threshold, "k_threshold", lower = -Inf)
  }
  .resolution_check_number(min_ess, "min_ess", lower = 0)
  max_n_int <- max_n_int %||%
    (16L * .default_n_int(.resolution_family(fit)))
  .resolution_check_number(max_n_int, "max_n_int", lower = 1)
  dots <- list(...)
  if (length(dots) && !refit) {
    stop("`...` holds controls of the refits, which run only with ",
         "`refit = TRUE`.", call. = FALSE)
  }
  if (!requireNamespace("loo", quietly = TRUE)) {
    .resolution_refuse(paste0(
      "the importance weights are smoothed by the loo package, which is not ",
      "installed. Install it with install.packages(\"loo\")."
    ))
  }
  watch <- .resolution_watch(fit, effects, predictions)
  history <- list()
  capped <- FALSE
  repeat {
    res <- .resolution_once(fit, factor, watch, tolerance, k_threshold,
                            min_ess)
    history[[length(history) + 1L]] <- data.frame(
      round = length(history) + 1L, n_int = res$n_int,
      n_int_fine = res$n_int_fine, verdict = res$verdict,
      max_shift = .resolution_max_shift(res$estimands$shift),
      pareto_k = suppressWarnings(max(res$components$pareto_k, na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
    if (!refit || identical(res$verdict, "within tolerance")) break
    # More points do not mend draws that have not converged.
    if (!all(res$components$converged %||% TRUE)) break
    if (res$n_int_fine > max_n_int) {
      capped <- TRUE
      break
    }
    fit <- .resolution_refit(fit, res$n_int_fine, dots)
  }
  history <- do.call(rbind, history)
  history$pareto_k[!is.finite(history$pareto_k)] <- NA_real_
  if (capped) {
    res$advice <- paste0(res$advice, sprintf(paste0(
      " The refit at %d points was not run: it would exceed max_n_int = %d."
    ), res$n_int_fine, as.integer(max_n_int)))
  }
  out <- structure(
    list(estimands = res$estimands, components = res$components,
         verdict = res$verdict, advice = res$advice, n_int = res$n_int,
         n_int_fine = res$n_int_fine, factor = factor, tolerance = tolerance,
         history = history, capped = capped),
    class = "mlumr_resolution"
  )
  fit$resolution <- .resolution_record(out)
  out$fit <- fit
  out
}


#' The largest absolute shift that is a number, `NA` when none is
#' @noRd
.resolution_max_shift <- function(shift) {
  shift <- shift[!is.na(shift)]
  if (!length(shift)) NA_real_ else max(abs(shift))
}


#' Check a positive number argument
#' @noRd
.resolution_check_number <- function(x, name, lower = 0, open = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && !is.na(x) && x < Inf &&
    (if (open) x > lower else x >= lower)
  if (!ok) {
    stop(sprintf("`%s` must be one finite number %s %s.", name,
                 if (open) "above" else "of at least", format(lower)),
         call. = FALSE)
  }
  invisible(TRUE)
}


#' What a fit keeps of its check
#' @noRd
.resolution_record <- function(res) {
  list(verdict = res$verdict, n_int = res$n_int, n_int_fine = res$n_int_fine,
       tolerance = res$tolerance,
       max_shift = .resolution_max_shift(res$estimands$shift))
}


#' The one line a fit gives about the check of its resolution
#'
#' For `mlumr()` and `check_diagnostics()`: `NULL` for a fit without
#' integration points or covariates or whose rows are all strata, for a fit
#' checked within tolerance at its own `n_int`, and for a part of a fit
#' marked by `.resolution_quiet_parts()`; else one line, saying that
#' the resolution was not checked (or was not within tolerance) and how to
#' check it.
#' @param fit An `mlumr_fit` or an `mlumr_mi_fit`.
#' @return `NULL` or one string.
#' @noRd
.resolution_status_line <- function(fit) {
  if (isTRUE(fit$resolution_part)) return(NULL)
  first <- if (inherits(fit, "mlumr_mi_fit")) fit$fits[[1L]] else fit
  data <- first$data
  if (!isTRUE(data$has_integration) || !length(data$covariates) ||
        .all_rows_stratified(data)) {
    return(NULL)
  }
  n_int <- as.integer(data$n_int)
  rec <- fit$resolution
  if (!is.null(rec) && identical(as.integer(rec$n_int), n_int)) {
    if (identical(rec$verdict, "within tolerance")) return(NULL)
    return(sprintf(paste0(
      "The resolution of the integration points (n_int = %d) was checked: ",
      "%s; see check_resolution(fit)."
    ), n_int, rec$verdict))
  }
  sprintf(paste0(
    "The resolution of the integration points (n_int = %d) has not been ",
    "checked; check_resolution(fit) checks it."
  ), n_int)
}


#' Say the status line of a fit's resolution, as a message
#'
#' The entry point for `mlumr()` and `check_diagnostics()`: the line of
#' `.resolution_status_line()`, if any, as a message of class
#' `mlumr_resolution_status`, so that a caller fitting several parts (the
#' imputations, the nodes of a pooled fit) can muffle the parts' lines and
#' say the line once for the whole.
#' @param verbose `FALSE` says nothing, as `mlumr(verbose = FALSE)` says
#'   none of its fit messages.
#' @return The line, invisibly, or `NULL`.
#' @noRd
.resolution_message <- function(fit, verbose = TRUE) {
  line <- .resolution_status_line(fit)
  if (!is.null(line) && isTRUE(verbose)) {
    message(structure(
      class = c("mlumr_resolution_status", "message", "condition"),
      list(message = paste0(line, "\n"), call = NULL)
    ))
  }
  invisible(line)
}


#' Evaluate `code` with the status lines of the fits it makes muffled
#'
#' For the imputations and nodes `mlumr()` fits on the way to the fit it
#' returns, for which it says the line once, and for refits. The arms
#' `.warn_joint_association()` names are muffled with it.
#' @noRd
.resolution_quietly <- function(code) {
  withCallingHandlers(code, mlumr_resolution_status = function(m) {
    invokeRestart("muffleMessage")
  }, mlumr_joint_association = function(w) {
    invokeRestart("muffleWarning")
  })
}


#' A fit's stored check of its resolution, for print() and summary()
#'
#' One line when the fit carries the record `check_resolution()` leaves on
#' the fit it returns; nothing otherwise.
#' @noRd
.print_resolution_record <- function(fit) {
  rec <- fit$resolution
  if (is.null(rec)) return(invisible(NULL))
  cat(sprintf(paste0(
    "Resolution of the integration points: %s at n_int = %d against %d ",
    "points (largest shift %s posterior SD, tolerance %s)\n\n"
  ), rec$verdict, as.integer(rec$n_int), as.integer(rec$n_int_fine),
  if (is.na(rec$max_shift %||% NA)) "not a number" else
    format(signif(rec$max_shift, 3)), format(rec$tolerance)))
  invisible(rec)
}


#' The parts of a fit, marked to say no status line of their own
#'
#' For `check_diagnostics()` of a fit to imputed data, which checks each
#' imputation's fit and then says the line once for the whole.
#' @noRd
.resolution_quiet_parts <- function(fit) {
  if (inherits(fit, "mlumr_mi_fit")) {
    fit$fits <- lapply(fit$fits, function(f) {
      f$resolution_part <- TRUE
      f
    })
  }
  fit
}


#' @export
print.mlumr_resolution <- function(x, digits = 3, ...) {
  est <- x$estimands
  cmp <- x$components
  fmt <- function(v) format(signif(v, digits))
  cat(sprintf("Resolution of the integration points: %d points against %d\n",
              x$n_int, x$n_int_fine))
  k <- suppressWarnings(max(cmp$pareto_k, na.rm = TRUE))
  cat(sprintf(paste0(
    "Weights over %d part(s): Pareto k %s (threshold %s), effective draws ",
    "at least %s\n"
  ), nrow(cmp), if (is.finite(k)) fmt(k) else "none (equal weights)",
  fmt(min(cmp$k_threshold)), format(round(min(cmp$ess)))))
  counts <- table(factor(est$verdict, c("within tolerance", "beyond tolerance",
                                        "not assessed")))
  cat(sprintf("%d estimand(s), tolerance %s posterior SD: %d within, %d beyond, %d not assessed\n",
              nrow(est), format(x$tolerance), counts[[1L]], counts[[2L]],
              counts[[3L]]))
  top <- utils::head(est[order(-abs(est$shift)), , drop = FALSE], 3L)
  for (i in seq_len(nrow(top))) {
    cat(sprintf("  %s (%s): shift %s SD (MCSE %s; integral %s, posterior %s)\n",
                top$estimand[i], top$source[i], fmt(top$shift[i]),
                fmt(top$mcse[i]), fmt(top$integral[i]),
                fmt(top$posterior[i])))
  }
  if (nrow(x$history) > 1L) {
    cat(sprintf("Checked at n_int %s\n",
                paste(x$history$n_int, collapse = ", ")))
  }
  cat(sprintf("Verdict: %s. %s\n", x$verdict, x$advice))
  invisible(x)
}
