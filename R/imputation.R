# Multiple imputation of missing patient-level covariates: the container, the
# data and integration points of each imputation, one fit per imputation, and
# the posterior that mixes their draws.

#' Multiply imputed patient-level data
#'
#' Collect the completed data sets of a multiple imputation of missing
#' covariates in the individual patient data (IPD), for [set_ipd()].
#'
#' Complete-case analysis loses the patients with a missing covariate, and the
#' covariate distribution and correlation of the IPD, which [add_integration()]
#' carries to the integration points of the aggregate rows, become those of
#' the complete cases. With imputed data every step runs once per imputation:
#' [set_ipd()] checks and sets up each completed data set, [combine_data()]
#' pairs each with the aggregate data, [add_integration()] builds each
#' imputation's integration points from its own IPD correlation (a `cor`
#' supplied to it is the same for all), and [mlumr()] fits each with the same
#' arguments, the seed included. The posterior is the mixture of the
#' imputations' posterior draws (Zhou and Reiter 2010).
#'
#' **What the imputations must share.** The imputations are completions of
#' one data set, row for row. They must have the same number of rows, and the
#' columns [set_ipd()] reads other than the covariates (treatment, outcome,
#' exposure, study, and the survival time, status and entry columns) must be
#' identical in all of them; columns it does not read may differ, such as an
#' auxiliary variable the imputation model filled in. No covariate used may
#' have a missing value left. One imputation is ordinary data: [set_ipd()]
#' returns exactly what it returns for that data frame.
#'
#' **The number of imputations.** Zhou and Reiter (2010) compared posterior
#' quantiles from mixed draws with those of the posterior given the observed
#' data, with 5, 20 and 100 imputations. With 5, and to a lesser extent with
#' 20, the posterior intervals from mixed draws tended to be narrower than
#' warranted; with 100 the problem disappeared. They conclude that five to ten
#' imputations, the usual advice for multiple imputation, are generally not
#' enough for Bayesian inference, and that the number should be large. They
#' studied no number between 20 and 100, so [mlumr()] warns when it fits
#' fewer than 100 imputations. Five to ten is, as the paper notes, the
#' standard recommendation for multiple imputation; [naive()] and [stc()],
#' which pool by Rubin's rules, do not warn.
#'
#' **The fit.** [mlumr()] returns an `mlumr_mi_fit`: `fits`, the `m` ordinary
#' fits, one per imputation, with `m`, `family`, `model`, `link`, `engine` and
#' `seed`. It is not an `mlumr_fit`, because each imputation has its own
#' patient rows and integration points, and an estimand averages over them;
#' functions written for one fit refuse it by name. Every fit is kept, and a
#' fit that fails stops the call, since leaving an imputation out would
#' change the mixture. The fits must return the same number of draws, so that
#' every imputation has the same weight in the mixture.
#'
#' **What is mixed.** [marginal_effects()], [conditional_effects()],
#' [predict()] and [conditional_predict()] compute the estimand from each
#' fit, on that fit's own rows and integration points, and summarize the
#' concatenated draws (with `summary = FALSE` they return the concatenated
#' draws, with an `imputation` attribute saying which fit each row came
#' from). Next to each mixed estimate, `between_var` is the variance of the
#' `m` per-imputation posterior means (denominator `m - 1`) and
#' `between_share` the part of the variance of the mixed draws due to it,
#' `((m - 1) / m) * between_var` over the variance of the mixed draws (both
#' with denominators that count every draw), the law of total variance
#' giving the rest to the average within-imputation variance. A share near 0
#' says the missing covariates hardly move the estimate; a large share says
#' they matter.
#'
#' **Intercepts.** With `center = TRUE` (the default of [mlumr()]) the
#' covariates are centered at a mean that includes the IPD, which differs
#' between imputations, so the treatment intercepts `mu_index` and
#' `mu_comparator` (and `delta_conditional` of a relaxed fit) are on a
#' different scale in each fit. They are then reported per imputation only,
#' and mixed only when every fit has the same center (as with
#' `center = FALSE` or a numeric `center`). The coefficients, the residual SD, the dispersion, the
#' survival shapes and the marginal effects mean the same in every fit and
#' are mixed. Under a shape regression (`aux_regression`) a fit's shapes
#' `aux_val` and `aux2_val` are those of a patient at its center; when the
#' centers differ, each imputation's draws are first moved to one profile,
#' the mean of the centers, by `exp((x - center)' beta_aux)`, and `summary()`
#' names it. For data with more than two treatments or studies, the
#' intercepts `mu`, their mean `mu_0` under hierarchical intercepts and the
#' treatment differences `d_trt` of a relaxed fit move with the center too,
#' so they are reported per imputation unless every fit has the same
#' center; the slopes, the between-study SD `tau` and the `d_trt` of an SPFA
#' fit are mixed. Sampler diagnostics, Rhat and effective sample sizes are
#' reported per imputation ([check_diagnostics()]): they describe each
#' chain, not the mixture.
#'
#' **naive() and stc().** Each is computed in every imputation and pooled by
#' Rubin's rules: the mean of the estimates, the total variance
#' `W + (1 + 1/m) B`, and a t interval on Rubin's (1987) degrees of freedom.
#' See the sections on multiple imputation in [naive()] and [stc()].
#'
#' **Refused.** [calculate_dic()], [calculate_loo()], [calculate_waic()] and
#' [compare_models()] (the information criteria are not defined for mixed
#' draws), [bayes_R2()], [loo_R2()], [prior_sensitivity()],
#' [integration_sensitivity()], [plot_prior_posterior()] and, for
#' two-treatment data, [check_identification()] refuse a multiply imputed
#' fit; call them on `fit$fits[[k]]` to see one imputation.
#' [check_integration()], [unnest_integration()], [compare_populations()],
#' [geom_km()] and [check_identification()] refuse multiply imputed data;
#' call them on `data$imputations[[k]]`.
#'
#' **More than two treatments or studies.** A fit to imputed data of this
#' shape is taken or refused as one of two-treatment data is: the estimands
#' are mixed as above, `print()`, `summary()`, [prior_summary()] and
#' [check_diagnostics()] take it, and the functions listed under **Refused**
#' refuse it in the same words and take `fit$fits[[k]]`. The one difference
#' is [check_identification()], which takes it and mixes the draws of every
#' imputation for the interactions of a relaxed fit. R squared of imputed
#' data would need a pooling rule of its own. A function that refuses data
#' of this shape refuses imputed data of it in the same words, before
#' anything is computed. [naive()] and [stc()] pool their table of
#' contrasts over the imputations, row by row with its total covariance.
#'
#' @param ... Data frames, one per completed data set; or one list of them;
#'   or one `mids` object from the mice package, whose completed data sets are
#'   taken with `mice::complete(x, "all")`.
#' @param x,object An `mlumr_mi_fit` from [mlumr()]; for `summary()`, also
#'   multiply imputed data from [combine_data()], whose treatment, study and
#'   arm tables are those of any one imputation.
#' @param probs Quantiles for the summaries (default `c(0.025, 0.5, 0.975)`).
#' @param digits Number of significant digits, as in [prior_summary()].
#' @inheritParams predict.mlumr_fit
#'
#' @return `imputations()`: an object of class `mlumr_imputations`, a list of
#'   data frames. `summary()` of a fit prints and returns invisibly a list
#'   with `parameters` (the mixed table), `intercepts` (per imputation, or
#'   `NULL` when they are mixed) and `diagnostics` (one row per imputation).
#'   `predict()` returns what [predict.mlumr_fit()] returns, from the mixed
#'   draws, with the two columns described above.
#' @references Zhou X, Reiter JP (2010). A note on Bayesian inference after
#'   multiple imputation. *The American Statistician* 64(2), 159 to 163.
#'   \doi{10.1198/tast.2010.09109}
#' @seealso [set_ipd()], [mlumr()], [naive()], [stc()]
#' @export
#' @examples
#' \dontrun{
#' imp <- mice::mice(trial_a, m = 100, seed = 2026)
#' ipd <- set_ipd(imp, treatment = "trt", outcome = "response",
#'                covariates = c("age", "sex"))
#' dat <- add_integration(combine_data(ipd, agd),
#'                        age = distr(qnorm, mean = age_mean, sd = age_sd),
#'                        sex = distr(qbern, prob = sex_mean))
#' fit <- mlumr(dat, seed = 2026)
#' fit
#' marginal_effects(fit)
#' check_diagnostics(fit)
#'
#' # Data frames completed elsewhere
#' ipd <- set_ipd(imputations(completed_1, completed_2, completed_3),
#'                treatment = "trt", outcome = "response",
#'                covariates = c("age", "sex"))
#' }
imputations <- function(...) {
  x <- list(...)
  if (length(x) == 1L) {
    one <- x[[1L]]
    if (inherits(one, "mlumr_imputations")) return(one)
    if (inherits(one, "mids")) {
      if (!requireNamespace("mice", quietly = TRUE)) {
        stop("The 'mice' package is needed to read a `mids` object. ",
             "Install it with install.packages('mice').", call. = FALSE)
      }
      x <- mice::complete(one, action = "all")
    } else if (is.list(one) && !is.data.frame(one)) {
      x <- one
    }
  }
  if (!length(x) || !all(vapply(x, is.data.frame, logical(1)))) {
    stop("imputations() takes data frames, one per imputation, a list of ",
         "them, or a `mids` object from mice.", call. = FALSE)
  }
  structure(lapply(unname(x), as.data.frame), class = "mlumr_imputations")
}


#' @export
print.mlumr_imputations <- function(x, ...) {
  cat(sprintf("%d imputation(s) of %d row(s)\n", length(x), nrow(x[[1L]])))
  invisible(x)
}


#' set_ipd() for imputed data: one set-up per imputation
#'
#' One imputation is ordinary data. Otherwise the raw frames are compared
#' first, because set_ipd() drops rows with a missing value with a warning
#' only.
#' @noRd
.set_ipd_imputations <- function(imps, treatment, outcome, covariates,
                                 family, exposure, study, Surv, time, status,
                                 entry_time, follow_up = NULL,
                                 categories = NULL) {
  one <- function(d) {
    set_ipd(d, treatment = treatment, outcome = outcome,
            covariates = covariates, family = family, exposure = exposure,
            study = study, Surv = Surv, time = time, status = status,
            entry_time = entry_time, follow_up = follow_up,
            categories = categories)
  }
  m <- length(imps)
  if (m == 1L) return(one(imps[[1L]]))
  # Read as set_ipd() reads them, so the checks below see the numbers.
  imps <- lapply(imps, .as_double_columns,
                 c(outcome, covariates, exposure, follow_up, time, status,
                   entry_time))
  .validate_required_covariates(covariates, "covariates")
  first <- imps[[1L]]
  shared <- c(treatment, outcome, exposure, study, time, status, entry_time,
              follow_up)
  for (k in seq_len(m)) {
    d <- imps[[k]]
    if (nrow(d) != nrow(first)) {
      stop(sprintf(paste0("Imputation %d has %d rows and imputation 1 has %d. ",
                          "The imputations must complete one data set, row ",
                          "for row."), k, nrow(d), nrow(first)), call. = FALSE)
    }
    .check_required_columns(d, c(shared, covariates))
    for (col in shared) {
      if (!identical(d[[col]], first[[col]])) {
        stop(sprintf(paste0(
          "Column '%s' differs between imputation 1 and imputation %d. Only ",
          "the covariates may differ between imputations: the treatment, ",
          "outcome, exposure, study, time and follow-up columns must be the ",
          "same in ",
          "every imputation."
        ), col, k), call. = FALSE)
      }
    }
    for (cov in covariates) {
      if (anyNA(d[[cov]])) {
        stop(sprintf(paste0(
          "Covariate '%s' still has %d missing value(s) in imputation %d. ",
          "Every covariate used must be complete in every imputation."
        ), cov, sum(is.na(d[[cov]])), k), call. = FALSE)
      }
    }
  }
  # The treatment and study columns are the same in every imputation, so
  # their refusals are raised once, as set_ipd() raises them for one data set.
  .require_identity(first[[treatment]], "treatment", treatment)
  if (!is.null(study)) .require_identity(first[[study]], "study", study)
  ipds <- .mi_lapply(imps, one)
  structure(list(imputations = ipds, m = m, n = ipds[[1L]]$n,
                 treatment = ipds[[1L]]$treatment, covariates = covariates,
                 family = family, type = "ipd"),
            class = "mlumr_mi_ipd")
}


#' @export
print.mlumr_mi_ipd <- function(x, ...) {
  cat(sprintf("Multiply imputed IPD: %d imputations of %d patients\n",
              x$m, x$n))
  cat("Covariates:", paste(x$covariates, collapse = ", "), "\n")
  invisible(x)
}


#' Does the `ipd` argument of combine_data() hold imputations?
#' @noRd
.has_imputations <- function(ipd) {
  inherits(ipd, "mlumr_mi_ipd") ||
    (is.list(ipd) && !is.object(ipd) &&
       any(vapply(ipd, inherits, logical(1), what = "mlumr_mi_ipd")))
}


#' combine_data() for imputed IPD: one combination per imputation
#'
#' A patient-level source without imputations enters every imputation as it
#' is.
#' @noRd
.combine_imputations <- function(ipd, agd) {
  srcs <- if (inherits(ipd, "mlumr_mi_ipd")) list(ipd) else unname(ipd)
  imputed <- vapply(srcs, inherits, logical(1), what = "mlumr_mi_ipd")
  ms <- unique(vapply(srcs[imputed], function(s) s$m, numeric(1)))
  if (length(ms) > 1L) {
    stop("Every patient-level source with imputations must have the same ",
         "number of them; these have ", paste(ms, collapse = ", "), ".",
         call. = FALSE)
  }
  dats <- .mi_lapply(seq_len(ms), function(k) {
    combine_data(ipd = lapply(srcs, function(s) {
      if (inherits(s, "mlumr_mi_ipd")) s$imputations[[k]] else s
    }), agd = agd)
  })
  first <- dats[[1L]]
  structure(list(imputations = dats, m = as.integer(ms),
                 family = first$family, covariates = first$covariates,
                 index_treatment = first$index_treatment,
                 comparator_treatment = first$comparator_treatment,
                 has_integration = FALSE),
            class = "mlumr_mi_data")
}


#' add_integration() for imputed data: each imputation's own points
#'
#' Each imputation is integrated as ordinary data, so a correlation taken from
#' the IPD is each imputation's own, and each stores its own specification.
#' @noRd
.add_integration_imputations <- function(data, n_int, cor, cor_adjust,
                                         verbose, ds, by_study, copula_args) {
  data$imputations <- .mi_lapply(data$imputations, function(d) {
    do.call(add_integration,
            c(list(d, n_int = n_int, cor = cor, cor_adjust = cor_adjust,
                   verbose = verbose),
              ds, list(by_study = by_study,
                       cor_mapping = copula_args$mapping,
                       cor_margins = copula_args$margins,
                       cor_repair = copula_args$repair)))
  })
  data$has_integration <- TRUE
  data
}


#' @rdname imputations
#' @export
summary.mlumr_mi_data <- function(object, ...) {
  # The treatments, studies and arms are the same in every imputation.
  summary(object$imputations[[1L]], ...)
}


#' @export
print.mlumr_mi_data <- function(x, ...) {
  cat(sprintf("Multiply imputed data: %d imputations of the patient-level ",
              x$m), "covariates\n", sep = "")
  cat("The outcomes, treatments and aggregate data are the same in every",
      "imputation;\nimputation 1 is shown.\n\n")
  print(x$imputations[[1L]])
  invisible(x)
}


#' Apply a function to each imputation, reporting its conditions once
#'
#' Each distinct warning (and, with `messages = TRUE`, message) is reported
#' once. A warning raised by only some imputations names them; a message is
#' reported without imputations, as a note on the call. An error names the
#' imputation.
#' @param fail Format of the error prefix, given the imputation and `m`.
#' @noRd
.mi_lapply <- function(x, fun, messages = TRUE,
                       fail = "Imputation %d of %d: ") {
  m <- length(x)
  seen <- new.env(parent = emptyenv())
  seen$warning <- seen$message <- list()
  record <- function(type, k, text) {
    seen[[type]][[length(seen[[type]]) + 1L]] <- list(k = k, text = text)
  }
  out <- vector("list", m)
  for (k in seq_len(m)) {
    handlers <- list(
      warning = function(w) {
        # Said once for the whole fit, not by each imputation.
        if (inherits(w, "mlumr_joint_association")) {
          invokeRestart("muffleWarning")
        }
        record("warning", k, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      error = function(e) {
        stop(sprintf(fail, k, m), conditionMessage(e), call. = FALSE)
      }
    )
    if (messages) {
      handlers$message <- function(c) {
        record("message", k, sub("\n$", "", conditionMessage(c)))
        invokeRestart("muffleMessage")
      }
    }
    out[[k]] <- withCallingHandlers(fun(x[[k]]), warning = handlers$warning,
                                    message = handlers$message %||%
                                      function(c) NULL,
                                    error = handlers$error)
  }
  for (type in c("message", "warning")) {
    texts <- vapply(seen[[type]], `[[`, character(1), "text")
    for (text in unique(texts)) {
      ks <- unique(vapply(seen[[type]][texts == text], `[[`, numeric(1), "k"))
      # A message is a note on the call: mlumr shows some notes once per
      # session, so the imputations that raised one need not be the ones it
      # concerns. A warning names its imputations.
      if (type == "warning" && length(ks) < m) {
        text <- sprintf("Imputation%s %s: %s", if (length(ks) > 1L) "s" else "",
                        paste(ks, collapse = ", "), text)
      }
      if (type == "warning") warning(text, call. = FALSE) else message(text)
    }
  }
  out
}


#' Warn that mixed draws need many imputations
#' @noRd
.warn_few_imputations <- function(m) {
  if (m >= 100L) return(invisible(FALSE))
  warning(sprintf(paste0(
    "%d imputations. Zhou and Reiter (2010) found that posterior intervals ",
    "from mixed draws were narrower than warranted with 5 imputations and, ",
    "to a lesser extent, with 20, and that the problem disappeared with 100; ",
    "they conclude that five to ten imputations are generally not enough for ",
    "Bayesian inference after multiple imputation. See ?imputations."
  ), m), call. = FALSE)
  invisible(TRUE)
}


#' The arguments a call supplied, each evaluated once
#'
#' The values are read from the called function's own frame, so the data or
#' fit already evaluated to choose the imputed path is not evaluated again,
#' and an argument left out stays out. Call it before the function assigns
#' anything, so the frame holds only its arguments.
#' @param call The matched call.
#' @param frame The called function's frame, `environment()`.
#' @noRd
.call_args <- function(call, frame) {
  args <- as.list(call)[-1L]
  given <- names(args) %in% ls(frame, all.names = TRUE)
  args[given] <- mget(names(args)[given], envir = frame)
  if (!all(given)) args[!given] <- eval(quote(list(...)), frame)
  args
}


#' mlumr() for imputed data: one fit per imputation
#'
#' The call is replayed with only `data` changed, so arguments that mlumr()
#' tests with missing() stay missing. Every argument is evaluated once, and a
#' seed left out is resolved once, so every fit gets the same one.
#' @param call The matched call of mlumr().
#' @param frame The frame of mlumr().
#' @noRd
.mlumr_imputations <- function(call, frame) {
  args <- .call_args(call, frame)
  data <- args[["data"]]
  # Data that one fit refuses are refused before any fit, in the same words.
  .require_classic_shape(data$imputations[[1L]], "mlumr")
  verbose <- args[["verbose"]] %||% TRUE
  .validate_flag(verbose, "verbose")
  if (is.null(args[["seed"]])) args$seed <- .resolve_mlumr_seed(NULL)$value
  # Rows all given as strata need no add_integration(), as in one fit.
  if (!isTRUE(data$has_integration) &&
        .all_rows_stratified(data$imputations[[1L]])) {
    data <- add_integration(data, verbose = FALSE)
    args$data <- data
  }
  if (!isTRUE(data$has_integration)) {
    stop("Integration points not found. Use add_integration() first.",
         call. = FALSE)
  }
  .warn_few_imputations(data$m)
  # Named coefficient priors are put in model order once, so the warning
  # about a reordered list belongs to the call, not to imputation 1. The
  # comparator prior is read only by the relaxed model.
  relaxed <- identical(match.arg(args[["model"]], c("spfa", "relaxed")), "relaxed")
  resolved <- .resolve_prior_names(
    args[["prior_beta"]], if (relaxed) args[["prior_beta_comparator"]],
    data$imputations[[1L]]$covariates
  )
  if (!is.null(args[["prior_beta"]])) args$prior_beta <- resolved$prior_beta
  if (relaxed && !is.null(args[["prior_beta_comparator"]])) {
    args$prior_beta_comparator <- resolved$prior_beta_comparator
  }
  # A bare `autoscale = TRUE` is warned about once for the call, and each fit
  # gets the mode stated. The default prior_beta has a zero mean.
  if (!is.null(args[["prior_beta"]]) || !is.null(args[["prior_beta_comparator"]])) {
    first <- data$imputations[[1L]]
    family <- first$family %||% "binomial"
    .warn_bare_autoscale(
      args[["prior_beta"]], if (relaxed) args[["prior_beta_comparator"]], first,
      family, check_link(family, args[["link"]])$link,
      note = paste("These are the values in imputation 1;",
                   "a standardized prior follows each imputation's",
                   "covariate SD.")
    )
    args$prior_beta <- .state_autoscale_mode(args[["prior_beta"]])
    args$prior_beta_comparator <- .state_autoscale_mode(
      args[["prior_beta_comparator"]]
    )
  }
  fits <- .resolution_quietly(.mi_lapply(seq_len(data$m), function(k) {
    mlumr_message(sprintf("Imputation %d of %d", k, data$m), verbose = verbose)
    args$data <- data$imputations[[k]]
    do.call(mlumr, args)
  }, messages = FALSE, fail = paste0(
    "The fit to imputation %d of %d failed, so no result is returned: ",
    "leaving an imputation out would change the mixture. "
  )))
  n_draws <- vapply(fits, function(f) nrow(f$draws), numeric(1))
  if (length(unique(n_draws)) > 1L) {
    stop("The fits returned different numbers of posterior draws (",
         paste(n_draws, collapse = ", "), "), so mixing them would weight the ",
         "imputations unequally. Refit; check_diagnostics() on each fit in ",
         "`$fits` shows which chains did not return.", call. = FALSE)
  }
  first <- fits[[1L]]
  out <- structure(list(fits = fits, m = length(fits), family = first$family,
                        model = first$model, link = first$link,
                        likelihood = first$likelihood, engine = first$engine,
                        seed = first$sampling_args[["seed"]]),
                   class = "mlumr_mi_fit")
  .resolution_message(out, verbose = verbose)
  .warn_joint_association(out)
  out
}


#' Refuse imputed data or a fit to them, naming the function
#'
#' Every function that reads a fit takes one fit of either shape, so a fit to
#' imputed data is refused in the same words in both, pointing to
#' `fit$fits[[k]]`.
#' @noRd
.refuse_imputed <- function(x, what) {
  if (inherits(x, "mlumr_mi_fit")) {
    stop(sprintf(paste0(
      "%s() does not take a fit to multiply imputed data: each imputation's ",
      "fit has its own patient rows and integration points, and this ",
      "function reads one fit. Call it on one imputation's fit, ",
      "`fit$fits[[k]]`. See ?imputations."
    ), what), call. = FALSE)
  }
  if (inherits(x, c("mlumr_mi_data", "mlumr_mi_ipd"))) {
    stop(sprintf(paste0(
      "%s() does not take multiply imputed data. Call it on one imputation, ",
      "`data$imputations[[k]]`. See ?imputations."
    ), what), call. = FALSE)
  }
  invisible(TRUE)
}


#' Name of the function that called the caller, for a refusal
#' @noRd
.caller_name <- function() {
  fn <- sys.call(-2L)[[1L]]
  if (is.symbol(fn) || is.call(fn)) sub("^.*:::?", "", deparse(fn)[[1L]])
  else "This function"
}


#' Variables of a fit that are mixed, and those that move with the center
#'
#' An allowlist: a variable whose meaning depends on the data is not mixed.
#' For data of the second shape the slopes `beta[g,j]` and the between-study
#' SD `tau` are mixed; the intercepts `mu[i]` and `mu_0` move with the center;
#' a treatment difference `d_trt` is a difference of intercepts, as
#' `delta_conditional` is. The free cut points `cut[t,k]` of an ordered fit
#' and their gaps `cut_gap[t,g]` are differences of thresholds on the
#' linear predictor, which no center moves, so they are mixed. The parameters on the scale of the QR rotation,
#' the standardized study effects and the population estimands are not
#' mixed.
#' @noRd
.mi_variables <- function(object) {
  vars <- names(object$fits[[1L]]$draws)
  fixed <- c("^beta\\[", "^beta_(index|comparator)\\[", "^sigma$",
             "^(inv_sqrt_)?phi(\\[1\\])?$", "^aux2?_val(_cmp)?$",
             "^sigma_smooth(\\[[0-9]+\\])?$",
             "^(lor|rd|rr)_(index|comparator)$",
             "^delta_(index|comparator)$", "^rmst_diff_(index|comparator)$",
             "^tau\\[", "^cut(_gap)?\\[")
  centered <- c("^mu_(index|comparator)$", "^mu(_0)?\\[")
  differences <- c("^delta_conditional$", "^d_trt\\[")
  # With shared slopes the shift of the center cancels in the difference.
  if (identical(object$model, "relaxed")) {
    centered <- c(centered, differences)
  } else {
    fixed <- c(fixed, differences)
  }
  pick <- function(p) vars[Reduce(`|`, lapply(p, grepl, x = vars))]
  list(fixed = pick(fixed), centered = pick(centered))
}


#' Do all fits center the covariates at the same point?
#' @noRd
.mi_centers_common <- function(object) {
  centers <- lapply(object$fits, function(f) f$stan_data$cov_center)
  all(vapply(centers, identical, logical(1), centers[[1L]]))
}


#' The one profile the shapes of a shape regression are mixed at
#'
#' The mean of the fits' centers over the covariates of the shape regression.
#' A fit's shape at `x` is `aux_val exp((x - center)' beta_aux)`, so the draws
#' of every fit are moved there exactly (`.mi_param_table()`).
#' @return A named vector, or `NULL` when the shapes need no move: no shape
#'   regression, or one center.
#' @noRd
.mi_shape_profile <- function(object) {
  first <- object$fits[[1L]]
  if (!.has_aux_regression(first) || .mi_centers_common(object)) return(NULL)
  centers <- lapply(object$fits, function(f) f$stan_data$cov_center)
  at <- Reduce(`+`, centers) / length(centers)
  stats::setNames(at, first$data$covariates)[first$stan_data$aux_cov]
}


#' Summaries of the mixed draws with the between-imputation spread
#'
#' @param draws A list of `m` draw frames or matrices with the same columns.
#' @param warn Whether to report draws that are missing.
#' @return `.summarize_draw_matrix()` of the concatenated draws, one row per
#'   column, with `between_var` and `between_share`.
#' @noRd
.mi_mix_draws <- function(draws, probs, warn = TRUE) {
  m <- length(draws)
  mats <- lapply(draws, as.matrix)
  mixed <- do.call(rbind, mats)
  out <- .summarize_draw_matrix(mixed, probs, warn = warn)
  means <- vapply(mats, colMeans, numeric(ncol(mixed)), na.rm = TRUE)
  means <- matrix(means, nrow = ncol(mixed))
  between <- apply(means, 1L, stats::var)
  n <- colSums(!is.na(mixed))
  total <- apply(mixed, 2L, stats::var, na.rm = TRUE) * (n - 1) / n
  # The law of total variance for the mixed draws: each imputation weighs by
  # its share of the nonmissing draws, which differ when medians go missing.
  w <- vapply(mats, function(a) colSums(!is.na(a)), numeric(ncol(mixed)))
  w <- matrix(w, nrow = ncol(mixed))
  w <- w / n
  grand <- rowSums(w * means, na.rm = TRUE)
  spread <- rowSums(w * (means - grand)^2, na.rm = TRUE)
  share <- spread / total
  # Equal means spread nothing, whatever the rounding of `grand`.
  share[which((between == 0 | spread == 0) & !is.na(total))] <- 0
  out$between_var <- between
  out$between_share <- share
  out
}


#' An estimand of an imputed fit: each fit's draws, mixed
#'
#' @param fun The function for one fit; its first argument is `object` and it
#'   takes `summary` and `probs`.
#' @param call,frame The matched call and the frame of the function called.
#' @noRd
.mi_estimand <- function(fun, call, frame) {
  args <- .call_args(call, frame)
  object <- args[["object"]]
  summary <- .validate_flag(args[["summary"]] %||% TRUE, "summary")
  probs <- args[["probs"]] %||% eval(formals(fun)$probs)
  .validate_probs(probs)
  run <- function(fit, summarize) {
    a <- args
    a$object <- fit
    a$summary <- summarize
    if (summarize) a$probs <- probs
    do.call(fun, a)
  }
  draws <- .mi_lapply(object$fits, function(f) run(f, FALSE))
  first <- draws[[1L]]
  shape <- function(d) {
    a <- attributes(d)
    a[setdiff(names(a), "row.names")]
  }
  if (!all(vapply(draws, function(d) identical(shape(d), shape(first)),
                  logical(1)))) {
    stop("The imputations' fits give this estimand different columns or ",
         "settings, so their draws cannot be mixed.", call. = FALSE)
  }
  mixed <- do.call(rbind, draws)
  rownames(mixed) <- NULL
  for (nm in setdiff(names(attributes(first)),
                     c("names", "row.names", "class"))) {
    attr(mixed, nm) <- attr(first, nm)
  }
  attr(mixed, "imputation") <- rep(seq_along(draws),
                                   vapply(draws, nrow, numeric(1)))
  if (!summary) return(mixed)

  # The labels come from imputation 1's own summary; every number is
  # recomputed from the mixed draws.
  out <- suppressMessages(suppressWarnings(run(object$fits[[1L]], TRUE)))
  cols <- c("mean", "sd", .quantile_names(probs))
  # A median not reached is an expected outcome with its own diagnostic, the
  # share of the mixed draws that have none, not a dropped draw.
  not_reached <- "p_not_reached" %in% names(out)
  mix_draws <- function(d) {
    s <- .mi_mix_draws(d, probs, warn = !not_reached)
    s$missing <- colMeans(is.na(do.call(rbind, lapply(d, as.matrix))))
    s
  }
  # Draws stacked by group (a covariate profile; a treatment and population
  # of survival curves) are summarized one row per group and column. A
  # column the summary carries unchanged is a label or a setting, such as a
  # numeric treatment or an RMST horizon, whatever its type; only the others
  # are draws.
  keys <- names(first)[vapply(first, function(v) !is.numeric(v), logical(1))]
  keys <- union(intersect(names(first), names(out)), keys)
  if (length(keys)) {
    labels <- function(d) {
      u <- unique(d[keys])
      rownames(u) <- NULL
      u
    }
    groups <- labels(first)
    if (!all(vapply(draws, function(d) identical(labels(d), groups),
                    logical(1)))) {
      stop("The imputations' fits give this estimand different labels or ",
           "settings, so their draws cannot be mixed.", call. = FALSE)
    }
    vars <- setdiff(names(first), keys)
    in_group <- function(d, g) {
      Reduce(`&`, lapply(keys, function(k) d[[k]] %in% groups[[k]][g]))
    }
    mix <- do.call(rbind, lapply(seq_len(nrow(groups)), function(g) {
      mix_draws(lapply(draws, function(d) {
        d[in_group(d, g), vars, drop = FALSE]
      }))
    }))
    keyed <- all(keys %in% names(out)) && all(vapply(keys, function(k) {
      identical(as.character(out[[k]]),
                as.character(rep(groups[[k]], each = length(vars))))
    }, logical(1)))
  } else {
    mix <- mix_draws(draws)
    keyed <- !"variable" %in% names(out) ||
      identical(out$variable, names(first))
  }
  if (nrow(out) != nrow(mix) || !all(cols %in% names(out)) || !keyed) {
    stop("The summary of this estimand does not have one row per column ",
         "of its draws, so it cannot be mixed. Use `summary = FALSE`.",
         call. = FALSE)
  }
  out[cols] <- mix[cols]
  out$between_var <- mix$between_var
  out$between_share <- mix$between_share
  if (not_reached) {
    out$p_not_reached <- mix$missing
    if (any(out$p_not_reached > 0)) {
      .median_not_reached_note(max(out$p_not_reached))
    }
  }
  out
}


#' Summary columns of a mixed table that print
#' @noRd
.mi_print_cols <- c("variable", "mean", "sd", "q2.5", "q97.5",
                    "between_var", "between_share")


#' One row of sampler diagnostics per imputation
#' @noRd
.mi_diagnostics_table <- function(object) {
  # An infinite value is kept, as check_diagnostics() keeps it: chains that
  # did not mix give an infinite Rhat.
  extreme <- function(x, f) {
    x <- suppressWarnings(as.numeric(x))
    x <- x[!is.na(x)]
    if (length(x)) f(x) else NA_real_
  }
  rows <- lapply(seq_along(object$fits), function(k) {
    f <- object$fits[[k]]
    d <- f$diagnostics %||% list()
    s <- f$summary
    data.frame(
      imputation = k,
      # NA where the count is unknown, as for the transitions.
      chains = .transition_count(d$n_chains_returned),
      chains_requested = .transition_count(d$n_chains_requested),
      divergent = .transition_count(d$n_divergent),
      max_treedepth = .transition_count(d$n_max_treedepth),
      max_rhat = extreme(s$Rhat, max),
      min_ess_bulk = extreme(s$n_eff, min),
      min_ess_tail = extreme(s$ess_tail, min)
    )
  })
  do.call(rbind, rows)
}


#' check_diagnostics() for an imputed fit
#'
#' Each fit's check runs, with its warnings naming the imputation, and the
#' table is returned.
#' @noRd
.mi_check_diagnostics <- function(fit) {
  .mi_lapply(fit$fits, check_diagnostics)
  .mi_diagnostics_table(fit)
}


#' @rdname imputations
#' @export
print.mlumr_mi_fit <- function(x, ...) {
  if (.is_network_data(x$fits[[1L]]$data)) {
    .print_network_fit(x$fits[[1L]], full = FALSE,
                       mi = c(list(fit = x),
                              .mi_tables(x, c(0.025, 0.5, 0.975))))
    return(invisible(x))
  }
  cat("ML-UMR Fit to Multiply Imputed Data\n")
  cat("===================================\n\n")
  .print_subgroup_left_out(x$fits[[1L]]$data)
  .print_joint_correlation(x)
  .print_resolution_record(x)
  .print_rate_row_table(.fit_rate_row_table(x$fits[[1L]]))
  cat("Model:", x$model, "\n")
  cat("Family:", x$family, "\n")
  cat("Link:", x$link, "\n")
  .cat_likelihood(x)
  if (!is.null(x$engine)) cat("Engine:", x$engine, "\n")
  .cat_mi_imputations(x)
  vars <- .mi_variables(x)
  effects <- grep("^(lor|rd|rr|delta|rmst_diff)_(index|comparator)$",
                  vars$fixed, value = TRUE)
  # Between arms of different shapes `delta_*` is the hazard ratio at the
  # first prediction time, which is no default: it is not shown.
  needs_time <- .surv_hr_needs_time(x$fits[[1L]])
  if (needs_time) effects <- grep("^delta_", effects, value = TRUE,
                                  invert = TRUE)
  if (length(effects)) {
    tab <- .mi_param_table(x, effects, c(0.025, 0.5, 0.975))
    cat("\nMarginal treatment effects (mixed draws):\n")
    print(.summary_columns(tab, .mi_print_cols), row.names = FALSE)
  }
  if (needs_time) {
    cat(.surv_hr_needs_time_note(.has_aux_regression(x$fits[[1L]])),
        sep = "\n")
  }
  cat("\n")
  .cat_mi_divergences(.mi_diagnostics_table(x))
  cat("\nUse summary() for full results and check_diagnostics() for each",
      "imputation.\n")
  invisible(x)
}


#' Print the number of imputations, the seed and the draws of an imputed fit
#' @noRd
.cat_mi_imputations <- function(x) {
  n <- nrow(x$fits[[1L]]$draws)
  cat(sprintf("Imputations: %d, one fit each with seed %s; %d draws each, %d mixed\n",
              x$m, format(x$seed), n, n * x$m))
  if (x$m < 100L) {
    cat("  (fewer than the 100 imputations Zhou and Reiter (2010) found",
        "reliable for mixed draws)\n")
  }
}


#' Print the divergences and the largest Rhat over the imputations
#' @param diag `.mi_diagnostics_table()` of the fit.
#' @noRd
.cat_mi_divergences <- function(diag) {
  rhat <- diag$max_rhat[!is.na(diag$max_rhat)]
  cat(sprintf(paste0("Divergent transitions: %s; max Rhat over ",
                     "imputations: %s\n"),
              if (anyNA(diag$divergent)) {
                "unknown"
              } else {
                paste(sum(diag$divergent), "in total")
              },
              if (length(rhat)) .format_diagnostic(max(rhat)) else "unavailable"))
}


#' Mixed summaries of named variables
#'
#' The dispersion `phi = 1 / inv_sqrt_phi^2` of a negative binomial fit has
#' no posterior mean or variance while its prior does not rule out the
#' Poisson model, `inv_sqrt_phi = 0`: as for one fit, it is summarized by
#' its quantiles only, with no mean, SD or between-imputation share. The
#' shapes of a shape regression are mixed at `.mi_shape_profile()`, and left
#' out when the coefficients that move them there were not saved.
#' @noRd
.mi_param_table <- function(object, vars, probs) {
  at <- .mi_shape_profile(object)
  shapes <- if (!is.null(at)) grep("^aux2?_val(_cmp)?$", vars, value = TRUE)
  if (length(shapes) &&
        !any(startsWith(names(object$fits[[1L]]$draws), "beta_aux"))) {
    vars <- setdiff(vars, shapes)
    shapes <- NULL
  }
  draws <- lapply(object$fits, function(f) {
    d <- f$draws[, vars, drop = FALSE]
    if (!length(shapes)) return(d)
    x <- f$stan_data$cov_center
    x[f$stan_data$aux_cov] <- at
    for (v in shapes) {
      which <- sub("_val.*$", "", v)
      d[[v]] <- d[[v]] * exp(.aux_reg_log_factor(
        f, t(x - f$stan_data$cov_center), which
      )[, 1L])
    }
    d
  })
  out <- cbind(variable = vars, .mi_mix_draws(draws, probs), row.names = NULL)
  moments <- intersect(c("mean", "sd", "between_var", "between_share"),
                       names(out))
  out[grepl("^phi(\\[1\\])?$", out$variable), moments] <- NA_real_
  out
}


#' @rdname imputations
#' @export
summary.mlumr_mi_fit <- function(object, probs = c(0.025, 0.5, 0.975), ...) {
  .validate_probs(probs)
  out <- .mi_tables(object, probs)
  if (.is_network_data(object$fits[[1L]]$data)) {
    .print_network_fit(object$fits[[1L]], full = TRUE,
                       mi = c(list(fit = object), out))
    return(invisible(out))
  }
  params <- out$parameters
  intercepts <- out$intercepts
  diagnostics <- out$diagnostics

  cat("ML-UMR Model Summary, Multiply Imputed Data\n")
  cat("===========================================\n\n")
  .print_subgroup_left_out(object$fits[[1L]]$data)
  .print_joint_correlation(object)
  .print_resolution_record(object)
  .print_rate_row_table(.fit_rate_row_table(object$fits[[1L]]))
  cat(sprintf("%s model, %s family, %s link; %d imputations\n",
              object$model, object$family, object$link, object$m))
  .cat_likelihood(object)
  cat("\n")
  cat("Sampler diagnostics per imputation:\n")
  print(diagnostics, row.names = FALSE)
  cat("\nMixed posterior (between_var: variance of the per-imputation",
      "means;\nbetween_share: its part of the variance of the mixed draws):\n")
  print(params, row.names = FALSE)
  at <- .mi_shape_profile(object)
  if (!is.null(at) && any(grepl("^aux2?_val", params$variable))) {
    cat(sprintf("Shapes (aux_val) at %s, the mean of the fits' centers.\n",
                paste(names(at), signif(at, 4), sep = " = ",
                      collapse = ", ")))
  }
  if (!is.null(intercepts)) {
    cat("\nIntercepts per imputation (each fit centers the covariates at its",
        "own mean,\nso these are not mixed):\n")
    print(intercepts, row.names = FALSE)
  }
  cat("\n")
  invisible(out)
}


#' The tables of summary() for an imputed fit
#'
#' @return A list with `parameters` (the mixed table), `intercepts` (per
#'   imputation, or `NULL` when they are mixed) and `diagnostics` (one row
#'   per imputation).
#' @noRd
.mi_tables <- function(object, probs) {
  vars <- .mi_variables(object)
  common <- .mi_centers_common(object)
  mixed <- if (common) c(vars$centered, vars$fixed) else vars$fixed
  intercepts <- if (!common && length(vars$centered)) {
    do.call(rbind, lapply(seq_along(object$fits), function(k) {
      d <- object$fits[[k]]$draws[, vars$centered, drop = FALSE]
      cbind(imputation = k, variable = vars$centered,
            .summarize_draw_matrix(d, probs), row.names = NULL)
    }))
  }
  list(parameters = .mi_param_table(object, mixed, probs),
       intercepts = intercepts,
       diagnostics = .mi_diagnostics_table(object))
}


#' @rdname imputations
#' @export
predict.mlumr_mi_fit <- function(object,
                                 population = c("both", "index", "comparator"),
                                 type = NULL,
                                 summary = TRUE,
                                 probs = c(0.025, 0.5, 0.975),
                                 times = NULL,
                                 newdata = NULL,
                                 ...) {
  if (any(.calibration_args %in% names(match.call()))) {
    if (identical(object$family, "ordered")) {
      .refuse_ordered_baseline("predict")
    }
    return(.calibrated_estimand(predict.mlumr_fit, match.call(),
                                environment()))
  }
  .mi_estimand(predict.mlumr_fit, match.call(), environment())
}


#' @rdname imputations
#' @export
prior_summary.mlumr_mi_fit <- function(object, digits = 3, ...) {
  # Compared as printed: the stored metadata also holds each imputation's
  # covariate spread, which an autoscaled prior follows.
  shown <- lapply(object$fits, function(f) {
    utils::capture.output(prior_summary(f, digits = digits))
  })
  if (all(vapply(shown, identical, logical(1), shown[[1L]]))) {
    cat(sprintf("The fits to the %d imputations share these priors.\n\n",
                object$m))
    return(invisible(prior_summary(object$fits[[1L]], digits = digits)))
  }
  cat("The priors differ between imputations (an autoscaled prior follows",
      "each\nimputation's covariates), so each is shown.\n\n")
  out <- lapply(seq_along(object$fits), function(k) {
    cat(sprintf("Imputation %d\n", k))
    prior_summary(object$fits[[k]], digits = digits)
  })
  invisible(out)
}


#' @export
bayes_R2.mlumr_mi_fit <- function(object, ...) {
  .refuse_imputed(object, "bayes_R2")
}


#' @export
loo_R2.mlumr_mi_fit <- function(object, ...) {
  .refuse_imputed(object, "loo_R2")
}


#' naive() or stc() for imputed data: one result per imputation, pooled
#'
#' The call is replayed with only `data` changed, as for mlumr().
#' @noRd
.mi_benchmark <- function(fun, call, frame) {
  args <- .call_args(call, frame)
  data <- args[["data"]]
  what <- if (identical(fun, stc)) "stc" else "naive"
  .require_classic_shape(data$imputations[[1L]], what)
  conf_level <- args[["conf_level"]] %||% 0.95
  .z_from_conf_level(conf_level)
  if (identical(fun, stc) && data$family == "survival" && is.null(args[["seed"]])) {
    # One bootstrap seed for every imputation, drawn from the session's
    # stream so that set.seed() still makes the result reproducible.
    args$seed <- sample.int(.Machine$integer.max, 1L)
  }
  results <- .mi_lapply(seq_len(data$m), function(k) {
    args$data <- data$imputations[[k]]
    do.call(fun, args)
  })
  if (.is_network_data(data$imputations[[1L]])) {
    out <- .rubin_pool_table(results, conf_level)
    attr(out, "data") <- data
    return(out)
  }
  out <- .rubin_pool(results, conf_level)
  out$data <- data
  out
}

#' Pool m tables of naive() or stc() for data of the second shape
#'
#' Rubin's rules for the vector of rows with its covariance. Each row is
#' pooled on the scale of the table's `vcov`, the scale [.rubin_pool()] pools
#' the same measure on with two treatments: the log of a ratio (`RR`, `HR`,
#' `RMSTR`, `TR`), the effect itself otherwise. With `Q_k` the rows of
#' imputation k and `U_k` its `vcov`, the pooled rows are `Qbar = mean(Q_k)`,
#' and their covariance is the total `T = W + (1 + 1 / m) B`, with
#' `W = mean(U_k)` and `B` the covariance of the `Q_k` across imputations.
#' `W` is positive semidefinite and so is `B` (of rank at most `m - 1`), so
#' `T` is. Each row's interval is that of [.rubin_rules()] for the row alone:
#' the t distribution with its own Rubin degrees of freedom, the two-treatment
#' reference; the joint covariance carries no degrees of freedom. A ratio is
#' shown as the exponential of the pooled log, and a risk difference is
#' bounded to `[-1, 1]`, as one table shows them.
#'
#' A row that is `NA` in some imputations is `NA` in the pooled table, with
#' the note of the first imputation that lacks it: pooling the imputations
#' that have it would average over the ones whose data could give it.
#'
#' Every row of the table is pooled after it is derived in each imputation,
#' so a nonlinear row (a ratio, a risk difference of standardized risks) is
#' pooled on its own scale; a row pooled over arms (`pool = "treatment"`) is
#' linear in its pair rows on that scale, so pooling it equals deriving it
#' from the pooled pairs. Attributes that are the same in every imputation
#' are kept. Where they differ: an estimate (the dispersion `phi`) is
#' averaged and named in `mi$averaged`; a count (`n_boot`, the bootstrap
#' resamples kept) is kept as one integer per imputation and named in
#' `mi$per_imputation`; an RMST horizon is refused, its rows being of
#' different estimands; anything else that differs (the arm summaries and outcome models of each
#' imputation) is `NULL` and named in `mi$unpooled`, and every imputation's
#' table is kept in the `imputations` attribute.
#' @param results The m tables.
#' @return The pooled table, with `vcov` the total covariance and `mi` a list
#'   of `m`, `pooled` (per row: the estimate on the pooled scale, `within`,
#'   `between`, `total`, `df`, `lambda` (`(1 + 1 / m) B / T`), `fmi` (the
#'   fraction of missing information, `(r + 2 / (df + 3)) / (r + 1)` with
#'   `r = (1 + 1 / m) B / W`), `lower` and `upper`), `averaged` and
#'   `unpooled`.
#' @noRd
.rubin_pool_table <- function(results, conf_level, weights = NULL) {
  m <- length(results)
  first <- results[[if (is.null(weights)) 1L else which.max(weights)]]
  vars <- first$variable
  if (!all(vapply(results, function(r) identical(r$variable, vars),
                  logical(1)))) {
    stop("The imputations give tables with different rows, which cannot be ",
         "pooled row by row.", call. = FALSE)
  }
  n <- length(vars)
  eff <- tolower(first$effect)
  ratio <- eff %in% .bench_ratio_effects
  bounded <- eff %in% c("rd", "rd_category")
  on_scale <- function(r) {
    if (!is.null(attr(r, "estimate_vcov_scale"))) {
      return(attr(r, "estimate_vcov_scale"))
    }
    e <- r$estimate
    e[ratio] <- log(e[ratio])
    e
  }
  q <- matrix(unlist(lapply(results, on_scale)), m, n, byrow = TRUE)
  vcovs <- lapply(results, attr, "vcov")
  rows <- do.call(rbind, lapply(seq_len(n), function(j) {
    .rubin_rules(q[, j], vapply(vcovs, function(v) v[j, j], numeric(1)),
                 conf_level, weights)
  }))
  # Three states of a row in an imputation: an estimate with its variance,
  # an estimate without a variance (survival stc() with `n_boot = 0`, an
  # unknown dispersion), or no estimate. A row is pooled when every
  # imputation gives an estimate; its variance, interval, degrees of freedom
  # and fraction of missing information need every imputation's variance.
  no_est <- is.na(rows$estimate)
  no_var <- is.na(rows$total)
  if (is.null(weights)) {
    # The mean over the imputations, as the first plus the mean of the
    # differences from it, so it is the first exactly where they agree.
    w <- vcovs[[1L]] + Reduce(`+`, lapply(vcovs, function(v) {
      v - vcovs[[1L]]
    })) / m
    b <- if (m > 1L) stats::cov(q) else matrix(0, n, n)
    inflate <- 1 + 1 / m
  } else {
    # A mixture: the weighted mean covariance and the weighted spread of the
    # members' rows about their weighted mean.
    w <- Reduce(`+`, Map(`*`, weights, vcovs))
    dev <- sweep(q, 2L, colSums(weights * q))
    b <- crossprod(dev * sqrt(weights))
    inflate <- 1
  }
  # A row whose estimate is the same infinite number in every imputation
  # has no spread.
  b[!is.finite(b) & !no_var[row(b)] & !no_var[col(b)]] <- 0
  total <- w + inflate * b
  total[no_var, ] <- NA_real_
  total[, no_var] <- NA_real_
  dimnames(total) <- list(vars, vars)
  r <- inflate * rows$between / rows$within
  fmi <- ifelse(no_var, NA_real_,
                ifelse(rows$between == 0, 0,
                       ifelse(rows$within == 0, 1,
                              (r + 2 / (rows$df + 3)) / (r + 1))))
  out <- first
  shown <- function(x) ifelse(ratio, exp(x), x)
  out$estimate <- ifelse(no_est, NA_real_, shown(rows$estimate))
  out$se <- sqrt(rows$total)
  out$lower <- ifelse(bounded, pmax(rows$lower, -1), shown(rows$lower))
  out$upper <- ifelse(bounded, pmin(rows$upper, 1), shown(rows$upper))
  # Rows some imputation cannot give (and others can): the estimate is
  # missing in some imputation, not only its variance.
  lacking <- which(no_est & !vapply(seq_len(n), function(j) {
    all(is.na(q[, j]))
  }, logical(1)))
  for (j in lacking) {
    k <- which(is.na(q[, j]))[[1L]]
    out$adjustment[[j]] <- "not available"
    out$note[[j]] <- sprintf("not available %s %d: %s",
                             if (is.null(weights)) "in imputation" else
                               "at node", k, results[[k]]$note[[j]])
  }
  # Columns other than the pooled ones that differ between imputations.
  unpooled <- averaged <- character()
  # The standard errors at the Poisson limit, where a dispersion is not
  # estimated: a lower bound pools as one, from each imputation's standard
  # error or, without it, its limit (`.pool_poisson_limit()`).
  if (any(vapply(results, function(r) !is.null(r$se_poisson_limit),
                 logical(1)))) {
    lim <- vapply(results, function(r) {
      ifelse(is.na(r$se), r$se_poisson_limit %||% NA_real_, r$se)
    }, numeric(n))
    out$se_poisson_limit <- ifelse(
      no_var & !no_est,
      .pool_poisson_limit(matrix(lim, n), rows$between, inflate, weights),
      NA_real_
    )
  }
  for (col in setdiff(names(first), c("estimate", "se", "lower", "upper",
                                      "adjustment", "note",
                                      "se_poisson_limit"))) {
    vals <- lapply(results, `[[`, col)
    if (!all(vapply(vals, identical, logical(1), vals[[1L]]))) {
      out[[col]] <- NA
      unpooled <- c(unpooled, col)
    }
  }
  skip <- c("names", "row.names", "class", "vcov", "estimate_vcov_scale")
  # Two lists of fitted models are the same where they differ only in the
  # environments of their functions, or where every model has the same
  # coefficients and covariance (a formula's environment always differs).
  same_fit <- function(x, y) {
    identical(stats::coef(x), stats::coef(y)) &&
      identical(stats::vcov(x), stats::vcov(y))
  }
  same_fits <- function(a, b) {
    if (identical(a, b, ignore.environment = TRUE)) return(TRUE)
    if (!is.list(a) || !is.list(b) || length(a) != length(b) ||
          !identical(names(a), names(b))) {
      return(FALSE)
    }
    all_same <- tryCatch(all(mapply(same_fit, a, b)),
                         error = function(e) FALSE)
    isTRUE(all_same)
  }
  per_imputation <- character()
  for (nm in setdiff(names(attributes(first)), skip)) {
    vals <- lapply(results, attr, nm)
    if (all(vapply(vals, identical, logical(1), vals[[1L]]))) next
    if (all(vapply(vals, same_fits, logical(1), vals[[1L]]))) next
    if (nm %in% .bench_mi_counts) {
      # A count (bootstrap resamples kept, which can differ where a resample
      # fails to fit in one imputation or at one node) is not averaged: one
      # per imputation or node.
      attr(out, nm) <- vapply(vals, function(v) {
        if (length(v) == 1L) as.integer(v) else NA_integer_
      }, integer(1))
      per_imputation <- c(per_imputation, nm)
    } else if (identical(nm, "rmst_horizon")) {
      # The horizon labels the estimand of the RMST rows: rows to different
      # horizons are not one quantity, so there is nothing to pool.
      stop(sprintf(paste0(
        "The RMST horizon differs between %s (%s), so their RMST rows are ",
        "not of one estimand; give `rmst_horizon`."
      ), if (is.null(weights)) "imputations" else "the fits at the nodes",
      paste(vapply(vals, function(v) format(v, digits = 4L), ""),
            collapse = ", ")), call. = FALSE)
    } else if (nm %in% .bench_mi_estimates && all(vapply(vals, function(v) {
      is.numeric(v) && length(v) == 1L
    }, logical(1)))) {
      v <- vapply(vals, as.numeric, numeric(1))
      attr(out, nm) <- if (is.null(weights)) mean(v) else sum(weights * v)
      averaged <- c(averaged, nm)
    } else if (!is.null(weights)) {
      # In a mixture, the central member's.
      unpooled <- c(unpooled, nm)
    } else {
      attr(out, nm) <- NULL
      unpooled <- c(unpooled, nm)
    }
  }
  attr(out, "vcov") <- total
  attr(out, "estimate_vcov_scale") <- ifelse(no_est, NA_real_, rows$estimate)
  pooled <- data.frame(variable = vars, estimate = rows$estimate,
                       within = rows$within, between = rows$between,
                       total = rows$total, df = rows$df,
                       lambda = rows$lambda, fmi = fmi, lower = rows$lower,
                       upper = rows$upper, stringsAsFactors = FALSE)
  if (!is.null(weights)) {
    pooled$fmi <- NULL
    attr(out, "joint_pool") <- list(weights = weights, pooled = pooled,
                                    averaged = averaged,
                                    per_node = per_imputation,
                                    central = unpooled, results = results)
    return(out)
  }
  attr(out, "mi") <- list(m = m, pooled = pooled, averaged = averaged,
                          per_imputation = per_imputation,
                          unpooled = unpooled)
  attr(out, "imputations") <- results
  out
}

# Attributes of a benchmark table that are counts, kept one per imputation
# when they differ, and those that are estimates, averaged when they differ.
.bench_mi_counts <- c("n_boot", "n_boot_requested")
.bench_mi_estimates <- "phi"


#' A lower bound of a pooled standard error from lower bounds per imputation
#'
#' Where an imputation has no standard error for want of a dispersion, its
#' standard error at the Poisson limit `l_k` bounds it from below, and so
#' `sqrt(mean(l_k^2) + inflate * B)` (with mixture weights,
#' `sqrt(sum(w l_k^2) + B)`) bounds the pooled standard error from below;
#' `NA` where an imputation has neither.
#' @param l Rows by imputations: each imputation's standard error, or its
#'   limit where it has none.
#' @param between The between-imputation (or between-node) variance of each
#'   row.
#' @noRd
.pool_poisson_limit <- function(l, between, inflate, weights = NULL) {
  within <- if (is.null(weights)) rowMeans(l^2) else drop(l^2 %*% weights)
  sqrt(within + inflate * between)
}


#' Rubin's rules for one scalar estimate
#'
#' The package's intervals are Wald intervals with normal quantiles, so the
#' complete-data degrees of freedom are infinite, and the Barnard and Rubin
#' (1999) degrees of freedom reduce to Rubin's (1987),
#' `(m - 1) * (1 + 1 / r)^2`, the ratio `r` being `(1 + 1 / m) * B / W`; infinite when
#' `B = 0`, which gives the normal interval.
#' A missing estimate leaves nothing to pool. A missing standard error, as
#' with the bootstrap off, leaves the estimate and its spread between
#' imputations, and only the variance, interval and degrees of freedom are
#' `NA`.
#' @param q,u The `m` estimates and their squared standard errors.
#' @param weights `NULL` for Rubin's rules; otherwise the weights of a
#'   mixture (summing to one): the estimate is `sum(w q)` and its variance
#'   that of the mixture, `sum(w u) + sum(w (q - qbar)^2)`, with a normal
#'   interval. A joint arm's estimated latent correlation pools results this
#'   way (`.joint_node_pool()`).
#' @noRd
.rubin_rules <- function(q, u, conf_level, weights = NULL) {
  m <- length(q)
  # An infinite estimate is a crude rate of an arm with every event: passed
  # through when every imputation has it, NA where they disagree.
  if (any(is.infinite(q)) && !isTRUE(all(q == q[[1L]]))) q[] <- NA_real_
  if (!is.null(weights)) {
    finite <- !any(is.infinite(q))
    qbar <- if (finite) sum(weights * q) else q[[1L]]
    b <- if (finite) sum(weights * (q - qbar)^2) else 0
    if (anyNA(q) || anyNA(u)) {
      if (anyNA(q)) qbar <- b <- NA_real_
      return(data.frame(estimate = qbar, within = NA_real_, between = b,
                        total = NA_real_, df = NA_real_, lambda = NA_real_,
                        lower = NA_real_, upper = NA_real_))
    }
    w <- sum(weights * u)
    total <- w + b
    half <- stats::qnorm(1 - (1 - conf_level) / 2) * sqrt(total)
    return(data.frame(estimate = qbar, within = w, between = b, total = total,
                      df = Inf, lambda = if (total > 0) b / total else 0,
                      lower = qbar - half, upper = qbar + half))
  }
  qbar <- mean(q)
  b <- if (any(is.infinite(q))) 0 else stats::var(q)
  if (anyNA(q) || anyNA(u)) {
    if (anyNA(q)) qbar <- b <- NA_real_
    return(data.frame(estimate = qbar, within = NA_real_, between = b,
                      total = NA_real_, df = NA_real_, lambda = NA_real_,
                      lower = NA_real_, upper = NA_real_))
  }
  w <- mean(u)
  total <- w + (1 + 1 / m) * b
  df <- if (b == 0) Inf else (m - 1) * (1 + w / ((1 + 1 / m) * b))^2
  half <- stats::qt(1 - (1 - conf_level) / 2, df) * sqrt(total)
  data.frame(estimate = qbar, within = w, between = b, total = total,
             df = df, lambda = if (total > 0) (1 + 1 / m) * b / total else 0,
             lower = qbar - half, upper = qbar + half)
}


#' Pool m naive() or stc() results by Rubin's rules
#'
#' Every scalar with a standard error (`estimate` with `se`, and each `x`
#' with `x_se`) is pooled; its interval is replaced by the pooled one where
#' it is the Wald interval `x -/+ z se` in every imputation. The standardized
#' risk `p_hat_index` of a binomial stc() gets the interval of one fit, from
#' `.risk_interval()`, on the pooled risk and standard error and the t
#' quantile, so identical imputations give the complete-data interval. The
#' table's `lower` and `upper` are the limits the result reports. A field that is
#' the same in every imputation is kept; a number equal to a pooled estimate
#' in every imputation takes the pooled value; `x` next to a pooled `log_x`
#' is its exponential; an interval limit that
#' differs is `NA`; another number that differs is averaged and named in
#' `mi$averaged`; anything else that differs is set to `NULL`. Limits and
#' other values not pooled are named in `mi$unpooled`.
#' @noRd
.rubin_pool <- function(results, conf_level, weights = NULL) {
  m <- length(results)
  # A mixture (`weights`) starts from its heaviest member, the central node
  # of an estimated latent correlation: what is not pooled is taken from it.
  first <- results[[if (is.null(weights)) 1L else which.max(weights)]]
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  scalar <- function(v) is.numeric(v) && length(v) == 1L
  field <- function(nm) lapply(results, `[[`, nm)
  pairs <- list(c("estimate", "se", "ci_lower", "ci_upper"))
  for (nm in setdiff(names(first), "estimate")) {
    se <- paste0(nm, "_se")
    if (scalar(first[[nm]]) && scalar(first[[se]])) {
      pairs <- c(pairs, list(c(nm, se, paste0(nm, "_lower"),
                               paste0(nm, "_upper"))))
    }
  }
  out <- first
  done <- character()
  pooled <- list()
  for (p in pairs) {
    q <- vapply(field(p[1L]), as.numeric, numeric(1))
    se <- vapply(field(p[2L]), as.numeric, numeric(1))
    rr <- .rubin_rules(q, se^2, conf_level, weights)
    pooled[[p[1L]]] <- cbind(quantity = p[1L], rr)
    out[[p[1L]]] <- rr$estimate
    out[[p[2L]]] <- sqrt(rr$total)
    done <- c(done, p[1:2])
    if (p[1L] == "p_hat_index") {
      # The standardized risk of a binomial stc(): its interval from the
      # pooled risk and standard error, as for one fit, on the t quantile.
      lim <- .risk_interval(rr$estimate, sqrt(rr$total),
                            stats::qt(1 - (1 - conf_level) / 2, rr$df))
      out[[p[3L]]] <- lim$lower
      out[[p[4L]]] <- lim$upper
      done <- c(done, p[3:4])
      next
    }
    # A binomial risk difference has its Wald interval bounded to [-1, 1].
    bound <- if (p[1L] == "rd" && identical(first$family, "binomial")) {
      c(-1, 1)
    } else {
      c(-Inf, Inf)
    }
    wald <- all(vapply(results, function(r) {
      lim <- c(r[[p[3L]]], r[[p[4L]]])
      at <- pmin(pmax(r[[p[1L]]] + c(-1, 1) * z * r[[p[2L]]], bound[1L]),
                 bound[2L])
      length(lim) == 2L &&
        (all(is.na(lim) & is.na(at)) ||
           isTRUE(all.equal(lim, at, tolerance = 1e-10)))
    }, logical(1)))
    if (wald) {
      out[[p[3L]]] <- max(rr$lower, bound[1L])
      out[[p[4L]]] <- min(rr$upper, bound[2L])
      done <- c(done, p[3:4])
    }
  }
  # The standard errors at the Poisson limit (lower bounds, where a
  # dispersion is not estimated) pool as lower bounds of the total.
  for (lp in list(c("estimate", "se", "se_poisson_limit"),
                  c("rd", "rd_se", "rd_se_poisson_limit"))) {
    has <- vapply(results, function(r) !is.null(r[[lp[3L]]]), logical(1))
    if (!any(has) || is.null(pooled[[lp[1L]]])) next
    l <- vapply(results, function(r) {
      se <- as.numeric(r[[lp[2L]]])
      if (is.na(se)) as.numeric(r[[lp[3L]]] %||% NA_real_) else se
    }, numeric(1))
    out[[lp[3L]]] <- if (is.na(out[[lp[2L]]]) &&
                           !is.na(pooled[[lp[1L]]]$estimate)) {
      .pool_poisson_limit(matrix(l, 1L), pooled[[lp[1L]]]$between,
                          if (is.null(weights)) 1 + 1 / m else 1, weights)
    } else {
      NULL
    }
    done <- c(done, lp[3L])
  }
  unpooled <- averaged <- character()
  # The caller sets `data`.
  for (nm in setdiff(names(first), c(done, "data"))) {
    vals <- field(nm)
    if (all(vapply(vals, identical, logical(1), vals[[1L]]))) next
    alias <- Filter(function(p) {
      scalar(first[[nm]]) && all(vapply(results, function(r) {
        identical(r[[nm]], r[[p]])
      }, logical(1)))
    }, names(pooled))
    if (length(alias)) {
      out[[nm]] <- out[[alias[[1L]]]]
    } else if (paste0("log_", nm) %in% names(pooled)) {
      # A ratio reported next to its pooled logarithm.
      out[[nm]] <- exp(out[[paste0("log_", nm)]])
    } else if (grepl("_(lower|upper)$", nm)) {
      # An interval limit that is not a Wald limit: averaging limits is not
      # an interval for the pooled estimate.
      out[nm] <- list(NA_real_)
      unpooled <- c(unpooled, nm)
    } else if (all(vapply(vals, scalar, logical(1)))) {
      # A point estimate without a standard error, such as a dispersion:
      # Rubin's point estimate, the mean (of the mixture, its weighted mean).
      v <- vapply(vals, as.numeric, numeric(1))
      out[[nm]] <- if (is.null(weights)) mean(v) else sum(weights * v)
      averaged <- c(averaged, nm)
    } else if (!is.null(weights)) {
      # In a mixture, the central member's (its outcome model is every
      # member's; only the target population moves).
      unpooled <- c(unpooled, nm)
    } else {
      out[nm] <- list(NULL)
      unpooled <- c(unpooled, nm)
    }
  }
  table <- do.call(rbind, pooled)
  rownames(table) <- NULL
  # The limits reported: pooled, shared by every imputation, or none, so an
  # exact or bounded interval is not shown as an unbounded Wald one.
  limit <- function(nm) if (scalar(out[[nm]])) out[[nm]] else NA_real_
  for (p in pairs) {
    table[table$quantity == p[1L], c("lower", "upper")] <-
      list(limit(p[3L]), limit(p[4L]))
  }
  if (!is.null(weights)) {
    out$joint_pool <- list(weights = weights, pooled = table,
                           averaged = averaged, central = unpooled,
                           results = results)
    return(out)
  }
  out$mi <- list(m = m, pooled = table, averaged = averaged,
                 unpooled = unpooled)
  out$imputations <- results
  out
}
