# Refitting a fit with one thing changed: the arguments that replay it, the
# controls a caller may add through `...`, and the call. Used by
# prior_sensitivity() and integration_sensitivity().

#' Arguments of mlumr() that define what a refit fits
#'
#' A sensitivity refit varies one thing; `...` may carry sampler and backend
#' controls only. Every other argument of mlumr() is listed here and replayed
#' by `.refit_args()` where it applies to the fit.
#' @noRd
.refit_protected <- c("data", "model", "link", "distribution", "prior_beta",
                      "prior_beta_comparator", "prior_intercept", "prior_sigma",
                      "prior_aux", "prior_aux2", "prior_smooth", "center", "qr",
                      "optimization", "n_knots", "knots", "mspline_degree",
                      "pred_times",
                      "rmst_horizon", "n_rmst_grid", "aux_by",
                      "intercepts", "relax", "slope_class", "prior_trt",
                      "prior_het", "agd_likelihood", "aux_regression",
                      "prior_aux_reg", "prior_aux_reg_smooth", "cutpoints",
                      "allow_unidentified")


#' Check the `...` a caller passes to every refit
#'
#' The names are resolved against the arguments of mlumr() as the refit
#' calls it. A name that is an argument, or a unique partial match among the
#' arguments before `...`, replaces the replayed argument it names, so an
#' abbreviated sampler control reaches its argument. The replayed arguments
#' with these merged in are then matched as R matches the call: a name still
#' unresolved matches an argument the replay leaves free, such as `i` for
#' `intercepts` once `iter` is replayed. An argument that lands on a
#' protected one is refused like the full name, and so is a name that only
#' begins a protected argument, as `prior_b` begins `prior_beta`, wherever R
#' would match it: the caller meant a protected argument. An exact name of
#' another argument, or an abbreviation of one that begins no protected
#' argument (`chai`), passes.
#' @param dots `list(...)` of the caller.
#' @param caller Name of the calling function, for the message.
#' @param replay Names of the arguments the refit replays.
#' @return `dots`, named by the arguments of mlumr() they match.
#' @noRd
.refit_dots <- function(dots, caller, replay = character(0)) {
  if (!length(dots)) return(dots)
  if (is.null(names(dots)) || any(!nzchar(names(dots)))) {
    stop(sprintf("All `...` arguments to %s() must be named.", caller),
         call. = FALSE)
  }
  given <- names(dots)
  formal <- names(formals(mlumr))
  before_dots <- formal[seq_len(match("...", formal, nomatch = 0L) - 1L)]
  partial <- !given %in% formal
  hit <- pmatch(given[partial], before_dots, duplicates.ok = TRUE)
  names(dots)[partial][!is.na(hit)] <- before_dots[hit[!is.na(hit)]]
  # Where each argument lands in the call: the replay, with the arguments
  # resolved so far replacing it, matched against the formals by R.
  slots <- stats::setNames(as.list(rep(0, length(replay))), replay)
  tags <- sprintf(".refit_dot_%d", seq_along(dots))
  slots[names(dots)] <- lapply(tags, as.name)
  # The partial matches are the point here, so R's warning about them is
  # muffled.
  matched <- tryCatch(
    withCallingHandlers(
      as.list(match.call(mlumr, as.call(c(quote(mlumr), slots))))[-1L],
      warning = function(w) {
        if (grepl("partial argument match", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) {
      stop(sprintf("The `...` of %s() do not match the arguments of mlumr(): %s",
                   caller, conditionMessage(e)), call. = FALSE)
    }
  )
  landed <- vapply(tags, function(tag) {
    at <- vapply(matched, identical, logical(1), as.name(tag))
    names(matched)[at][1L]
  }, character(1))
  names(dots) <- ifelse(landed %in% formal, landed, names(dots))
  begins <- vapply(given, function(g) {
    hit <- .refit_protected[startsWith(.refit_protected, g)]
    if (g %in% formal || !length(hit)) "" else paste(hit, collapse = ", ")
  }, character(1), USE.NAMES = FALSE)
  clash <- names(dots) %in% .refit_protected | nzchar(begins)
  if (any(clash)) {
    shown <- ifelse(names(dots) %in% .refit_protected,
                    ifelse(given == names(dots), given,
                           sprintf("%s (matching %s)", given, names(dots))),
                    sprintf("%s (beginning %s)", given, begins))
    stop(sprintf(paste0("`...` cannot override the scenario-defining ",
                        "argument(s): %s. Pass sampler or backend controls ",
                        "only."), paste(shown[clash], collapse = ", ")),
         call. = FALSE)
  }
  dots
}


#' Refuse an argument of a refit given by an abbreviation of its own
#'
#' R matches a name the call abbreviates to an argument of the refit
#' function before it reaches `...`: `prior_b` binds to
#' `prior_beta_comparator_scales` of prior_sensitivity() and never reaches
#' the check of `.refit_dots()`. A name of the call that is not an argument
#' in full and not in `...` was matched so, and is refused.
#' @param call The refit's `sys.call()`.
#' @param fun The refit function.
#' @param dots_names Names of its `...`.
#' @param envir The frame the call was made from. A wrapper that forwards
#'   `...` makes the call show only `...`; matching it against a definition
#'   of `function(...)` there expands the dots with the names as typed.
#' @noRd
.refit_full_names <- function(call, fun, dots_names, caller, envir) {
  call <- match.call(function(...) NULL, call, expand.dots = TRUE,
                     envir = envir)
  given <- names(as.list(call))[-1L]
  given <- given[!is.na(given) & nzchar(given)]
  formal <- setdiff(names(formals(fun)), "...")
  short <- setdiff(given, c(formal, dots_names))
  if (!length(short)) return(invisible(TRUE))
  # As R matches: an abbreviation among the arguments not given in full.
  free <- setdiff(formal, given)
  full <- free[pmatch(short, free, duplicates.ok = TRUE)]
  stop(sprintf("Spell the argument names of %s() in full: %s.", caller,
               paste(sprintf("`%s` was matched to `%s`", short, full),
                     collapse = ", ")), call. = FALSE)
}


#' The comparator prior a relaxed fit was given, or `NULL`
#'
#' A relaxed fit records `prior_beta` as its comparator prior when none was
#' given, and passing it would mark it as given.
#' @noRd
.refit_comparator_prior <- function(fit) {
  given <- identical(fit$model, "relaxed") &&
    isTRUE(fit$priors$beta_comparator_resolved$user_specified)
  if (given) fit$priors$beta_comparator else NULL
}


#' Arguments that replay a fit
#'
#' Everything a refit does not vary comes from the original fit, or the
#' refit varies more than one factor. The caller replaces what it varies
#' (`data`, or the coefficient priors through the two prior arguments). Split
#' out from the refits so the replay can be checked without sampling.
#' @noRd
.refit_args <- function(fit, verbose, prior_beta = fit$priors$beta,
                        prior_beta_comparator = .refit_comparator_prior(fit)) {
  # Read by exact name: `$` would complete a name the record does not hold
  # to one it does, as `control` to `control_extra`.
  sa <- fit$sampling_args %||% list()
  # Design-matrix controls; fits from earlier versions used the old defaults.
  mc <- fit$model_controls %||% list()
  # Survival controls; a control that does not apply is recorded as NA, which
  # mlumr() rejects where it accepts NULL.
  sc <- fit$surv_controls %||% list()
  .na_to_null <- function(x) if (length(x) == 1L && is.na(x)) NULL else x

  args <- list(
    data = fit$data,
    model = fit$model,
    link = fit$link,
    prior_intercept = fit$priors$intercept,
    prior_beta = prior_beta,
    prior_sigma = fit$priors$sigma %||% default_prior_sigma(),
    center       = .replayed_center(fit),
    qr           = mc$qr           %||% FALSE,
    # Fits from before 0.2.1 record no setting and were computed with no
    # optimization; 0.2.1 fits record a logical. The computations can give
    # different draws under one seed, so the replay repeats the one used.
    optimization = .resolve_optimization(mc$optimization %||% "none"),
    chains       = sa[["chains"]]       %||% 4,
    iter         = sa[["iter"]]         %||% 2000,
    warmup       = sa[["warmup"]]       %||% 1000,
    seed         = sa[["seed"]],
    adapt_delta  = sa[["adapt_delta"]]  %||% 0.95,
    max_treedepth = sa[["max_treedepth"]] %||% 15,
    refresh = 0,
    engine = fit$engine,
    verbose = verbose
  )

  # Recorded by the rstan backend only.
  if (!is.null(sa[["control"]])) {
    args$control <- sa[["control"]]
  }

  if (!is.null(prior_beta_comparator)) {
    args$prior_beta_comparator <- prior_beta_comparator
  }

  # A fit saved before names identified covariates read its lists by
  # position, so the replay does too.
  if (.positional_prior_fit(fit)) {
    for (nm in intersect(c("prior_beta", "prior_beta_comparator"),
                         names(args))) {
      if (!is_single_prior(args[[nm]])) args[[nm]] <- unname(args[[nm]])
    }
  }
  # A bare `autoscale = TRUE`, as a fit saved by 0.2.2 stores it, is replayed
  # as the "standardized" prior it was fitted with.
  args$prior_beta <- .state_autoscale_mode(args[["prior_beta"]])
  if (!is.null(args[["prior_beta_comparator"]])) {
    args$prior_beta_comparator <- .state_autoscale_mode(
      args[["prior_beta_comparator"]]
    )
  }

  # The dispersion prior of a negative binomial fit is held at its fitted
  # value, like the intercept prior.
  if (identical(fit$family, "negbinomial")) args$prior_aux <- fit$priors[["aux"]]
  # The gap prior (NULL, the anchored conditional Dirichlet, is left out)
  # and the cut point sets of an ordered fit. Its intercept prior, and its
  # treatment difference prior, are stored as used, family defaults included.
  if (identical(fit$family, "ordered")) {
    args$prior_aux <- fit$priors[["aux"]]
    args$cutpoints <- fit$cutpoints %||% "shared"
  }
  # The findings of check_identification() the fit was allowed to proceed
  # with.
  if (length(fit$allow_unidentified)) {
    args$allow_unidentified <- fit$allow_unidentified
  }
  # A binary likelihood of aggregate rows other than the default.
  agd_lik <- fit$likelihood[["agd"]]
  if (length(agd_lik) == 1L && agd_lik %in% .agd_likelihood_names) {
    args$agd_likelihood <- agd_lik
  }

  # The layout of data with more than two treatments or studies, and the
  # priors of hierarchical intercepts. Only such fits record them, so the
  # replay of a two-treatment fit is unchanged.
  for (nm in c("intercepts", "relax", "slope_class")) {
    if (!is.null(mc[[nm]])) args[[nm]] <- mc[[nm]]
  }
  if (!is.null(fit$priors$trt)) args$prior_trt <- fit$priors$trt
  if (!is.null(fit$priors$het)) args$prior_het <- fit$priors$het

  # mlumr() tests these with missing(), so the whole group is omitted rather
  # than passed as NULL for the other families.
  if (identical(fit$family, "survival")) {
    args <- c(args, list(
      distribution = fit$distribution,
      prior_aux    = fit$priors[["aux"]],
      prior_aux2   = fit$priors[["aux2"]],
      prior_smooth = fit$priors$smooth,
      n_knots      = sc$n_knots      %||% 7L,
      knots        = sc$knots,
      mspline_degree = .na_to_null(sc$mspline_degree),
      aux_by       = sc$aux_by       %||% ".study",
      pred_times   = sc$pred_times,
      # The horizon is part of the estimand, so the number is replayed, a
      # default included, whichever version stored it.
      rmst_horizon = sc$rmst_horizon,
      n_rmst_grid  = sc$n_rmst_grid  %||% 100L
    ))
    # The shape regression, only where the fit has one, so the replay of
    # any other fit is unchanged.
    if (!is.null(sc$aux_regression)) {
      args$aux_regression <- sc$aux_regression
      args$prior_aux_reg <- fit$priors[["aux_reg"]]
      args$prior_aux_reg_smooth <- fit$priors$aux_reg_smooth
    }
  }
  args
}


#' Was this fit saved before its coefficient prior lists were resolved?
#'
#' Such a fit stored the lists as written and read them by position.
#' @noRd
.positional_prior_fit <- function(fit) {
  !identical(fit$priors$beta_order, "model")
}


#' The `center` a refit replays
#'
#' The fit's own control, except for a count fit saved before patients were
#' weighted by their exposure in the automatic center (no `count_center`
#' mark): its `center = TRUE` was computed with one weight per patient, so
#' its stored center is replayed as a numeric profile and a refit varies only
#' what it is meant to. Without a stored center the replay falls back to
#' `TRUE`; `.warn_replayed_center()` says so once per call.
#' @noRd
.replayed_center <- function(fit) {
  center <- (fit$model_controls %||% list())$center %||% FALSE
  if (!.center_before_exposure(fit)) return(center)
  fit$stan_data$cov_center %||% TRUE
}


#' Is this a count fit centered automatically before exposure weighting?
#' @noRd
.center_before_exposure <- function(fit) {
  mc <- fit$model_controls %||% list()
  isTRUE(mc$center) && .is_count_family(fit$family %||% "") &&
    !identical(mc$count_center, "exposure")
}


#' Warn that an older count fit's refits center by the current rule
#'
#' Only when the fit stores no center to replay. Called once per sensitivity
#' call.
#' @noRd
.warn_replayed_center <- function(fit) {
  if (!.center_before_exposure(fit) || !is.null(fit$stan_data$cov_center)) {
    return(invisible(FALSE))
  }
  warning("This count fit was saved by an mlumr version that centered the ",
          "covariates with one weight per patient, and it stores no center ",
          "to replay. These refits center by the current rule, which weights ",
          "each patient by its exposure, so `prior_intercept` applies at a ",
          "different covariate profile than in the saved fit.", call. = FALSE)
  invisible(TRUE)
}


#' Refit: the replayed arguments with the caller's `...` merged in
#'
#' @param once An environment shared by the refits of one call: every refit
#'   replays one horizon, so its extrapolation warning is reported once.
#' @noRd
.refit <- function(args, dots, once = new.env()) {
  # A refit is read for its estimates and not returned, so the line about
  # checking its resolution, which names a fit the caller does not hold,
  # is not said; its other messages follow `verbose`.
  .resolution_quietly(withCallingHandlers(
    do.call(mlumr, .refit_merge_dots(args, dots)),
    mlumr_rmst_extrapolation = function(w) {
      if (isTRUE(once$horizon_warned)) invokeRestart("muffleWarning")
      once$horizon_warned <- TRUE
    }
  ))
}


#' Name the backend settings a refit is not reproducing
#'
#' @param recorded Names the original fit passed through `...`.
#' @param supplied Names the caller has re-supplied for these refits.
#' @noRd
.warn_unreplayed_backend_args <- function(recorded, supplied) {
  if (!length(recorded)) {
    return(invisible(NULL))
  }
  absent <- setdiff(recorded[nzchar(recorded)], supplied)
  if (!length(absent)) {
    return(invisible(NULL))
  }
  warning("The original fit passed ", paste(sQuote(absent), collapse = ", "),
          " through to the backend, and only their names were recorded, so ",
          "these refits use the defaults for them. Pass them again through ",
          "`...` to hold them fixed.", call. = FALSE)
  invisible(NULL)
}


#' A caller's `...` merged into the arguments that replay a fit
#'
#' A caller's settings refine the recorded `control` rather than replace it,
#' and the engine is resolved the way `mlumr()` resolves it.
#' @noRd
.refit_merge_dots <- function(call_args, dots) {
  if (!length(dots)) return(call_args)
  # A caller's scalar beats the recorded entry; their `control` beats their
  # scalar.
  ctl <- call_args[["control"]]
  if (!is.null(ctl)) {
    for (nm in intersect(names(dots), c("adapt_delta", "max_treedepth"))) {
      ctl[[nm]] <- dots[[nm]]
    }
  }
  if (!is.null(dots[["control"]])) {
    ctl <- if (is.null(ctl)) dots[["control"]] else
      utils::modifyList(ctl, dots[["control"]])
  }
  fit_engine <- call_args[["engine"]]
  call_args[names(dots)] <- dots
  # `control` is rstan's argument, so it is kept only when the engine that
  # will run is rstan; `engine = NULL` means the configured default.
  engine_used <- .validate_engine_name(
    (if ("engine" %in% names(dots)) dots[["engine"]] else fit_engine) %||%
      get_engine()
  )
  if (identical(engine_used, "rstan")) {
    if (!is.null(ctl)) {
      call_args$control <- ctl
    }
  } else {
    # An inherited control is dropped; a control the caller passed is refused
    # rather than silently dropped. `control = NULL` means nothing was asked.
    if (!is.null(dots[["control"]])) {
      stop(
        sprintf(paste(
          "`control` is an rstan setting and these refits run on %s, which",
          "has no such argument. Pass `adapt_delta` and `max_treedepth`",
          "directly, or drop `engine`."
        ), engine_used),
        call. = FALSE
      )
    }
    call_args$control <- NULL
  }
  call_args
}
