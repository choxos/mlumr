#' Summary of priors used by a fitted ML-UMR model
#'
#' Print a human-readable summary of every prior that was used to fit an
#' [mlumr()] model, including the effective per-coefficient scales after
#' autoscaling. Mirrors the spirit of `rstanarm::prior_summary()`.
#'
#' A fit of ordered categorical outcomes with three or more categories adds
#' the prior of the gaps between its cut points (`prior_aux` of [mlumr()]):
#' the default anchored conditional Dirichlet, with the linear predictor it is
#' anchored at, or the independent priors given. It also says where the
#' default intercept prior is centered.
#'
#' @param object An `mlumr_fit` object.
#' @param digits Number of significant digits for numeric values (default 3).
#' @param ... Unused.
#'
#' @return Invisibly returns a list describing the priors; the side effect is
#'   printing a formatted summary.
#' @seealso [prior_sensitivity()] to quantify how much the posterior moves
#'   under alternative `prior_beta` scales; [prior_normal()],
#'   [prior_student_t()], [prior_cauchy()], [prior_exponential()],
#'   [prior_lognormal()], [prior_log_student_t()] and [prior_flat()] for the
#'   prior constructors themselves.
#' @export
#' @examples
#' \dontrun{
#' fit <- mlumr(dat)
#' prior_summary(fit)
#' }
prior_summary <- function(object, ...) {
  UseMethod("prior_summary")
}

#' @rdname prior_summary
#' @export
prior_summary.default <- function(object, ...) {
  stop("prior_summary() has no method for class ",
       paste(class(object), collapse = "/"),
       call. = FALSE)
}

#' @rdname prior_summary
#' @method prior_summary mlumr_fit
#' @export
prior_summary.mlumr_fit <- function(object, digits = 3, ...) {
  .validate_mlumr_fit_object(object)
  digits <- .validate_prior_summary_digits(digits)

  priors <- object$priors
  if (is.null(priors)) {
    stop("No prior information stored on this fit (was it fitted with an ",
         "older version of mlumr?).", call. = FALSE)
  }
  no_slopes <- inherits(object$data, "mlumr_data") &&
    !length(object$data$covariates)
  if (!is.null(priors$beta_resolved) && !no_slopes) {
    priors$beta_resolved <- .validate_resolved_beta_prior(priors$beta_resolved)
  }
  if (!is.null(priors$beta_comparator_resolved)) {
    priors$beta_comparator_resolved <-
      .validate_resolved_beta_prior(priors$beta_comparator_resolved)
  }

  cat("Priors for ML-UMR Fit\n")
  cat("=====================\n\n")
  # A fit whose sides take other likelihoods than the family's says so.
  if (!is.null(.cat_likelihood(object))) cat("\n")

  # Intercepts; a fit of the second shape names them by its intercept mode.
  network <- .is_network_data(object$data)
  intercepts <- if (network) object$layout$intercepts
  # The outcome SD that scales the normal defaults: the patients', or without
  # patients that of the aggregate rows' patients.
  outcome_sd_source <- if (network && is.null(object$data$ipd)) {
    "outcome SD of the aggregate rows"
  } else {
    "IPD outcome SD"
  }
  cat(switch(intercepts %||% "classic",
    classic = "Intercepts (mu_index, mu_comparator):\n",
    study = "Intercepts (mu, one per study arm):\n",
    treatment = "Intercepts (mu, one per treatment):\n",
    hierarchical = "Mean intercept of the first treatment (mu_0):\n"
  ))
  cat("  ", .format_prior(priors$intercept, digits = digits), "\n", sep = "")
  .print_default_tag(priors$intercept)
  .print_outcome_scaled(priors$intercept, priors$intercept_resolved,
                        priors$outcome_sd, digits, outcome_sd_source)
  .print_ordered_anchor(object)
  cat("\n")

  # The priors of hierarchical intercepts.
  if (!is.null(priors$trt)) {
    cat("Treatment differences (d_trt):\n")
    cat("  ", .format_prior(priors$trt, digits = digits), "\n", sep = "")
    .print_default_tag(priors$trt)
    .print_outcome_scaled(priors$trt, priors$trt_resolved, priors$outcome_sd,
                          digits, outcome_sd_source)
    cat("\n")
  }
  if (!is.null(priors$het)) {
    cat("Between-study SD (tau, ", .constrained_prior_label(priors$het),
        "):\n", sep = "")
    cat("  ", .format_prior(priors$het, digits = digits), "\n\n", sep = "")
  }

  # Beta (regression coefficients); a fit without covariates has none.
  if (!no_slopes) .print_beta_prior_block(
    if (network) {
      "Regression coefficients (beta, every slope group):"
    } else {
      "Regression coefficients (beta):"
    },
    priors$beta_resolved, priors$beta, digits, outcome_sd_source
  )

  # The relaxed model's comparator coefficients can carry their own prior.
  if (!is.null(priors$beta_comparator_resolved)) {
    .print_beta_prior_block(
      "Comparator regression coefficients (beta_comparator):",
      priors$beta_comparator_resolved, priors$beta_comparator, digits,
      outcome_sd_source
    )
    if (!isTRUE(priors$beta_comparator_resolved$user_specified)) {
      cat("  (not set; reuses the `beta` prior above)\n\n")
    }
  }

  # Sigma (normal family only)
  if (!is.null(priors$sigma)) {
    cat("Residual SD (sigma, ", .constrained_prior_label(priors$sigma),
        "):\n", sep = "")
    cat("  ", .format_prior(priors$sigma, digits = digits), "\n", sep = "")
    .print_default_tag(priors$sigma)
    .print_outcome_scaled(priors$sigma, priors$sigma_resolved,
                          priors$outcome_sd, digits, outcome_sd_source)
    cat("\n")
  }

  .print_ordered_gap_prior(object, digits)
  # Read by exact name: `$aux` completes to `aux_reg_smooth` where a flexible
  # baseline has that prior and no other auxiliary one.
  # `aux` is the dispersion of a negative binomial fit. For a survival
  # baseline it is the parametric shape or scale, and `smooth` the
  # random-walk SD of a flexible baseline.
  if (!is.null(priors[["aux"]]) && !identical(object$family, "ordered")) {
    aux_label <- .constrained_prior_label(priors[["aux"]])
    label <- if (identical(object$family, "negbinomial")) {
      paste0("Dispersion (inv_sqrt_phi = 1 / sqrt(phi), ", aux_label, "):")
    } else if (is.null(priors[["aux2"]])) {
      paste0("Survival auxiliary (shape / scale, ", aux_label, "):")
    } else {
      paste0("Survival auxiliary 1 (gengamma sigma, ", aux_label, "):")
    }
    cat(label, "\n", sep = "")
    cat("  ", .format_prior(priors[["aux"]], digits = digits), "\n", sep = "")
    .print_default_tag(priors[["aux"]])
    cat("\n")
  }
  # Generalized gamma only.
  if (!is.null(priors[["aux2"]])) {
    cat("Survival auxiliary 2 (gengamma k = 1 / Q^2, where Q is the Lawless\n")
    cat("  shape; ", .constrained_prior_label(priors[["aux2"]]), "):\n",
        sep = "")
    cat("  ", .format_prior(priors[["aux2"]], digits = digits), "\n", sep = "")
    .print_default_tag(priors[["aux2"]])
    cat("\n")
  }
  if (!is.null(priors$smooth)) {
    cat("Survival baseline smoothing (random-walk SD, ",
        .constrained_prior_label(priors$smooth), "):\n", sep = "")
    cat("  ", .format_prior(priors$smooth, digits = digits), "\n", sep = "")
    .print_default_tag(priors$smooth)
    cat("\n")
  }
  # Shape regression: the prior per IPD SD of each covariate, and the scale
  # each coefficient per covariate unit takes from it.
  reg <- priors[["aux_reg"]] %||% priors$aux_reg_smooth
  if (!is.null(reg) && .has_aux_regression(object)) {
    sd <- object$stan_data
    covs <- object$data$covariates[sd$aux_cov]
    smooth <- !is.null(priors$aux_reg_smooth)
    # Without patients the SD is that of the arms' declared covariates.
    unit <- if (is.null(object$data$ipd)) "covariate SD" else "IPD SD"
    cat(if (smooth) {
      paste0("Shape regression smoothing (random-walk SD of beta_aux per ",
             "covariate, ", .constrained_prior_label(reg), "),\n",
             "  for one ", unit, " of the covariate:\n")
    } else {
      paste0("Shape regression coefficients (beta_aux",
             if (identical(object$surv_info$dist_code, 9L)) " and beta_aux2",
             ", log shape) for one ", unit, " of the covariate:\n")
    }, sep = "")
    cat("  ", .format_prior(reg, digits = digits), "\n", sep = "")
    .print_default_tag(reg)
    # A covariate without an SD has the prior on its own unit.
    X <- if (is.null(object$data$ipd)) sd$X_int else sd$X_ipd
    X <- matrix(X, ncol = length(object$data$covariates))
    none <- apply(X[, sd$aux_cov, drop = FALSE], 2L,
                  function(x) all(x == x[1L]))
    per_unit <- vapply(sd$aux_cov_sd, function(s) {
      .format_prior(.divided_prior(reg, s), digits = digits)
    }, character(1))
    cat(sprintf("  %s: %s, so per unit %s\n", covs,
                ifelse(none, paste("no usable", unit),
                       paste(unit, format(sd$aux_cov_sd, digits = digits))),
                per_unit), sep = "")
    cat("\n")
  }

  invisible(priors)
}


#' The prior of a parameter divided by `s`
#'
#' The log families move by `log(s)` and keep their width; an exponential's
#' rate is multiplied.
#' @noRd
.divided_prior <- function(prior, s) {
  switch(prior$distribution,
    exponential = prior$rate <- prior$rate * s,
    lognormal = ,
    log_student_t = prior$mean <- prior$mean - log(s),
    prior[c("mean", "sd")] <- list(prior$mean / s, prior$sd / s)
  )
  prior
}


#' @noRd
.format_prior <- function(prior, digits = 3) {
  if (is.null(prior$distribution)) {
    return("<missing prior>")
  }
  # A bare TRUE is shown as written; it means "standardized".
  tag <- if (isTRUE(prior[["autoscale"]])) {
    " [autoscale]"
  } else if (is.character(prior[["autoscale"]])) {
    sprintf(" [autoscale: %s]", prior[["autoscale"]])
  } else {
    ""
  }
  switch(prior$distribution,
    normal = sprintf("normal(%s, %s)%s",
                     format(prior$mean, digits = digits),
                     format(prior$sd,   digits = digits), tag),
    student_t = sprintf("student_t(df = %g, %s, %s)%s",
                        prior$df,
                        format(prior$mean, digits = digits),
                        format(prior$sd,   digits = digits), tag),
    exponential = sprintf("exponential(rate = %s)",
                          format(prior$rate, digits = digits)),
    lognormal = sprintf("lognormal(meanlog = %s, sdlog = %s)",
                        format(prior$mean, digits = digits),
                        format(prior$sd, digits = digits)),
    log_student_t = sprintf(
      "log_student_t(df = %g, meanlog = %s, sdlog = %s)", prior$df,
      format(prior$mean, digits = digits), format(prior$sd, digits = digits)
    ),
    flat = "flat (improper)",
    sprintf("%s(...)", prior$distribution)
  )
}

#' @noRd
.format_prior_collection <- function(prior, digits = 3) {
  if (is_single_prior(prior) || is.null(prior)) {
    return(.format_prior(prior, digits = digits))
  }
  if (is.list(prior) && all(vapply(prior, is_single_prior, logical(1)))) {
    return(vapply(seq_along(prior), function(i) {
      sprintf("beta[%d]: %s", i, .format_prior(prior[[i]], digits = digits))
    }, character(1)))
  }
  "<missing prior>"
}

#' Show a default prior as the model used it, in outcome units
#'
#' Prints nothing when the model used the prior as written.
#' @param user,resolved The prior as passed and as used.
#' @param sd_y The IPD outcome SD the default was multiplied by.
#' @param source What `sd_y` is, as the sentence names it.
#' @noRd
.print_outcome_scaled <- function(user, resolved, sd_y, digits,
                                  source = "IPD outcome SD") {
  if (is.null(resolved) || is.null(sd_y) ||
        isTRUE(all.equal(resolved$sd, user$sd))) {
    return(invisible())
  }
  cat("  used as ", .format_prior(resolved, digits = digits),
      ", the default times the ", source, " (",
      format(sd_y, digits = digits), ")\n", sep = "")
  invisible()
}

#' @noRd
.print_default_tag <- function(prior) {
  if (isTRUE(prior[["default"]]) && !is.null(prior[["version"]])) {
    cat("  (package default, mlumr ", prior[["version"]], ")\n", sep = "")
  }
}



#' Print one resolved regression-coefficient prior block
#'
#' `beta` and `beta_comparator` are reported the same way, so the broadcast /
#' per-coefficient decision, the autoscaling footnote and the default tag are
#' written once. `resolved` is the per-coefficient struct stored on the fit;
#' `user_prior` is what the caller passed, used for the fallback on older fits
#' that carry no resolved struct and for the package-default tag.
#' @noRd
.print_beta_prior_block <- function(heading, resolved, user_prior, digits,
                                    source = "IPD outcome SD") {
  cat(heading, "\n", sep = "")
  if (is.null(resolved)) {
    # Fallback for older fits: just print the user-specified prior.
    cat(paste0("  ", .format_prior_collection(user_prior, digits = digits)),
        sep = "\n")
    cat("\n")
  } else {
    # Detect whether the resolved per-coefficient priors are homogeneous.
    means_eq <- length(unique(signif(resolved$mean, 12))) == 1L
    sds_eq   <- length(unique(signif(resolved$sd,   12))) == 1L
    autos_any <- any(resolved$autoscale)
    # A fit saved by 0.2.2 records no mode; its autoscaled rows rescaled the
    # location with the width, which is "standardized".
    modes <- resolved$autoscale_mode %||%
      ifelse(resolved$autoscale, "standardized", "none")
    # The outcome-SD factor of a normal identity-link fit; absent on older fits.
    y_scaled <- !is.null(resolved$sd_y) & resolved$sd_y != 1
    sd_y <- if (any(y_scaled)) resolved$sd_y[y_scaled][[1L]] else NULL

    family_label <- .resolved_prior_family_label(resolved$dist)
    broadcast_label <- .resolved_prior_broadcast_label(resolved, digits)

    if (means_eq && sds_eq && !autos_any) {
      # Broadcast summary
      cat(sprintf("  %s applied to all %d covariate(s)\n",
                  broadcast_label, length(resolved$mean)))
    } else {
      # Per-coefficient table
      tbl <- data.frame(
        coefficient = resolved$covariate_names,
        mean = signif(resolved$mean, digits),
        scale = signif(resolved$sd, digits),
        autoscale = ifelse(modes == "none", "no", modes),
        sd_x = signif(resolved$sd_x, digits),
        stringsAsFactors = FALSE
      )
      cat(sprintf("  Family: %s%s\n", family_label,
                  if (resolved$dist == 1L) sprintf(" (df = %g)", resolved$df) else ""))
      print(tbl, row.names = FALSE)
      k <- if (is.null(sd_y)) " / sd_x" else " * sd_y / sd_x"
      if (any(modes == "standardized")) {
        cat("  (standardized rows: mean = user_mean", k, " and scale = ",
            "user_scale", k, ";\n   the user's prior is per SD of the ",
            "covariate)\n", sep = "")
      }
      if (any(modes == "scale")) {
        cat("  (scale rows: scale = user_scale", k, "; the mean is as ",
            "given,\n   per original covariate unit)\n", sep = "")
      }
    }
    if (!is.null(sd_y)) {
      cat(sprintf(paste0("  (sd_y = %s is the %s; the identity ",
                         "link puts\n   the coefficients in outcome units)\n"),
                  format(sd_y, digits = digits), source))
    }
  }
  .print_default_tag(user_prior)
  cat("\n")
}


#' Validate prior_summary digits
#' @noRd
.validate_prior_summary_digits <- function(digits) {
  valid <- is.numeric(digits) &&
    length(digits) == 1L &&
    is.finite(digits) &&
    digits >= 1 &&
    digits <= 22 &&
    digits == as.integer(digits)
  if (!valid) {
    stop("`digits` must be a single integer between 1 and 22.",
         call. = FALSE)
  }
  as.integer(digits)
}


#' Validate resolved beta-prior metadata stored on a fit
#' @noRd
.validate_resolved_beta_prior <- function(br) {
  required <- c("mean", "sd", "dist", "df", "autoscale", "sd_x",
                "covariate_names")
  missing <- setdiff(required, names(br))
  if (length(missing) > 0L) {
    stop(sprintf("Resolved beta prior metadata is missing: %s.",
                 paste(missing, collapse = ", ")), call. = FALSE)
  }

  n_beta <- length(br$mean)
  valid <- is.numeric(br$mean) &&
    is.numeric(br$sd) &&
    is.logical(br$autoscale) &&
    is.numeric(br$sd_x) &&
    is.character(br$covariate_names) &&
    n_beta > 0L &&
    length(br$sd) == n_beta &&
    length(br$autoscale) == n_beta &&
    length(br$sd_x) == n_beta &&
    length(br$covariate_names) == n_beta &&
    all(is.finite(br$mean)) &&
    all(is.finite(br$sd)) &&
    all(br$sd > 0) &&
    all(is.finite(br$sd_x)) &&
    all(!is.na(br$autoscale)) &&
    all(!is.na(br$covariate_names)) &&
    all(nzchar(br$covariate_names))

  # Recorded since the autoscale modes; absent on older fits.
  if (!is.null(br$autoscale_mode)) {
    valid <- valid && is.character(br$autoscale_mode) &&
      length(br$autoscale_mode) == n_beta &&
      all(br$autoscale_mode %in% c("none", "scale", "standardized")) &&
      identical(br$autoscale_mode != "none", br$autoscale)
  }
  if (!valid) {
    stop("Resolved beta prior metadata is malformed.", call. = FALSE)
  }
  if (!is.numeric(br$dist) || length(br$dist) != 1L ||
        !is.finite(br$dist)) {
    stop("Resolved beta prior distribution code is malformed.", call. = FALSE)
  }
  if (!is.numeric(br$df) || length(br$df) != 1L || !is.finite(br$df)) {
    stop("Resolved beta prior degrees of freedom is malformed.",
         call. = FALSE)
  }

  br$dist <- as.integer(br$dist)
  br
}


#' Label a resolved Stan prior family code
#' @noRd
.resolved_prior_family_label <- function(dist) {
  switch(as.character(dist),
    "0" = "normal",
    "1" = "student_t",
    "5" = "flat (improper)",
    sprintf("dist=%s", dist)
  )
}


#' Format a homogeneous resolved beta prior
#' @noRd
.resolved_prior_broadcast_label <- function(br, digits) {
  switch(as.character(br$dist),
    "0" = sprintf("normal(%s, %s)",
                  format(br$mean[[1L]], digits = digits),
                  format(br$sd[[1L]], digits = digits)),
    "1" = sprintf("student_t(df = %g, %s, %s)",
                  br$df,
                  format(br$mean[[1L]], digits = digits),
                  format(br$sd[[1L]], digits = digits)),
    "5" = "flat (improper)",
    sprintf("dist=%s(...)", br$dist)
  )
}


#' Describe how a positive-constrained prior is constrained
#'
#' An exponential is already positive, and only a zero-location normal or t
#' truncated at zero is a half-normal or half-t.
#' @param prior A prior specification list.
#' @return A one-line character label for the constrained form.
#' @noRd
.constrained_prior_label <- function(prior) {
  dist <- prior$distribution %||% ""
  loc <- suppressWarnings(as.numeric(prior[["mean"]] %||% NA_real_))
  centered <- isTRUE(is.finite(loc) && loc == 0)
  if (dist %in% c("exponential", "lognormal", "log_student_t")) {
    "already positive; <lower=0> truncates nothing"
  } else if (identical(dist, "normal")) {
    if (centered) "half-normal via <lower=0>" else "normal truncated at 0"
  } else if (identical(dist, "student_t")) {
    if (centered) "half-t via <lower=0>" else "t truncated at 0"
  } else {
    "truncated to positive values via <lower=0>"
  }
}
