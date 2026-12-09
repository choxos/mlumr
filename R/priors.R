#' Specify a normal prior
#'
#' Construct a normal prior for passing to [mlumr()] via `prior_intercept`,
#' `prior_beta`, or `prior_sigma`. The resulting list is consumed by the
#' Stan models.
#'
#' @section Choosing a scale:
#' The default intercept prior `normal(0, 10)` is very weak on the link scale,
#' and the data usually constrain the intercept strongly. The coefficient
#' default `normal(0, 2.5)` is a generic starting value on the link scale per
#' unit of covariate, not a calibrated choice; use `autoscale = TRUE` for
#' predictors on different scales and calibrate with prior predictive checks
#' (Gelman et al., 2008; the Stan prior-choice wiki). `prior_sigma` is a
#' normal truncated at zero through the Stan `<lower=0>` constraint, a
#' half-normal at the default mean of 0.
#'
#' For `family = "normal"` the identity link is not unit-free: the intercepts
#' and coefficients are in the outcome's units, and so is the residual SD
#' under either link. There the package defaults are read in units of the IPD
#' outcome SD, `sd(y)`: `normal(0, 10 * sd(y))` for the intercepts,
#' `normal(0, 2.5 * sd(y))` for the coefficients (identity link) and a
#' half-normal with scale `2.5 * sd(y)` for the residual SD (either link), and
#' `autoscale = TRUE` gives a coefficient scale of `sd * sd(y) / sd(x)`; its
#' location stays the effect per original covariate unit. A prior written
#' out by the user is used as given. [prior_summary()] prints
#' the scales the model used. Run
#' [prior_sensitivity()] for the relaxed model, whose `beta_comparator` is
#' identified only by the aggregate likelihood.
#'
#' @param mean Prior mean (default 0).
#' @param sd Prior standard deviation (default 10). The default matches
#'   the historical "very weak" scale; explicit tighter values are
#'   recommended for regression coefficients (see Details).
#' @param autoscale If `TRUE` and this prior is passed as `prior_beta`,
#'   the scale is divided by each covariate's empirical SD so the prior
#'   is weakly-informative regardless of predictor scaling, and for
#'   `family = "normal"` with the identity link also multiplied by the IPD
#'   outcome SD, since the coefficients are then in outcome units. Only the
#'   width is rescaled: `mean` is the effect per original covariate unit on
#'   the link scale (in outcome units for the normal identity link) and is
#'   used as written, so an elicited log odds ratio per year of age keeps
#'   its meaning. Default `FALSE` to preserve backward-compatible behavior;
#'   set to `TRUE` explicitly when passing unstandardized predictors.
#'   Ignored for `prior_intercept` and `prior_sigma`.
#'
#' @return A list with components `distribution`, `mean`, `sd`, `df`,
#'   `autoscale`.
#' @export
#'
#' @references
#' Gelman, A., Jakulin, A., Pittau, M. G., & Su, Y.-S. (2008). A weakly
#' informative default prior distribution for logistic and other
#' regression models. *Annals of Applied Statistics*, 2(4), 1360-1383.
#'
#' Vehtari, A. et al. Prior Choice Recommendations (Stan wiki):
#' <https://github.com/stan-dev/stan/wiki/Prior-Choice-Recommendations>.
#'
#' @examples
#' # Default weakly-very-weak intercept prior
#' prior_normal(mean = 0, sd = 10)
#'
#' # Package starting value for regression coefficients
#' prior_normal(mean = 0, sd = 2.5)
#'
#' # Autoscaled coefficient prior (dividing 2.5 by each covariate's SD)
#' prior_normal(mean = 0, sd = 2.5, autoscale = TRUE)
prior_normal <- function(mean = 0, sd = 10, autoscale = FALSE) {
  .validate_prior_number(mean, "mean")
  .validate_prior_number(sd, "sd", positive = TRUE)
  autoscale <- .validate_prior_autoscale(autoscale)
  list(
    distribution = "normal",
    mean = mean,
    sd = sd,
    df = NA_real_,
    autoscale = isTRUE(autoscale)
  )
}

#' Specify a Student-t prior
#'
#' Heavier-tailed alternative to [prior_normal()]. A Student-t with moderate
#' degrees of freedom can be a robust weakly informative starting family, but
#' its scale still requires calibration to the link, outcome, and predictor
#' scaling.
#'
#' @param df Degrees of freedom (must be positive).
#' @param mean Prior location (default 0).
#' @param sd Prior scale (default 2.5).
#' @param autoscale See [prior_normal()]. Default `FALSE`.
#'
#' @return A list with components `distribution = "student_t"`, `df`,
#'   `mean`, `sd`, `autoscale`.
#' @export
#'
#' @examples
#' # A moderately heavy-tailed coefficient prior
#' prior_student_t(df = 5, mean = 0, sd = 2.5)
prior_student_t <- function(df = 5, mean = 0, sd = 2.5, autoscale = FALSE) {
  .validate_prior_number(df, "df", positive = TRUE)
  .validate_prior_number(mean, "mean")
  .validate_prior_number(sd, "sd", positive = TRUE)
  autoscale <- .validate_prior_autoscale(autoscale)
  list(
    distribution = "student_t",
    mean = mean,
    sd = sd,
    df = df,
    autoscale = isTRUE(autoscale)
  )
}

#' Specify a Cauchy prior
#'
#' Cauchy is Student-t with `df = 1`, a wrapper around [prior_student_t()].
#' Its very heavy tails can slow sampling; a Student-t with 3 to 7 degrees of
#' freedom is usually preferred for regression coefficients.
#'
#' @param mean Prior location (default 0).
#' @param sd Prior scale (default 2.5).
#' @param autoscale See [prior_normal()]. Default `FALSE`.
#'
#' @return A list with components `distribution = "student_t"`, `df = 1`,
#'   `mean`, `sd`, `autoscale`.
#' @export
#'
#' @examples
#' prior_cauchy(mean = 0, sd = 2.5)
prior_cauchy <- function(mean = 0, sd = 2.5, autoscale = FALSE) {
  prior_student_t(df = 1, mean = mean, sd = sd, autoscale = autoscale)
}

#' Specify an exponential prior
#'
#' Exponential prior on a positive scalar. Currently supported for
#' [`prior_sigma`][mlumr] (normal-family residual SD) only; rejected for
#' unconstrained intercepts and regression coefficients.
#' `prior_exponential(rate = 1)` has mean 1 and is a reasonable
#' weakly-informative choice when the outcome is standardized.
#'
#' @param rate Rate parameter (default 1). Larger `rate` = tighter prior
#'   concentrated near zero.
#' @return A list with components `distribution = "exponential"`, `rate`,
#'   and placeholders (`mean = 0`, `sd = 1 / rate`) so the same
#'   Stan-field translation works.
#' @export
#' @examples
#' prior_exponential(rate = 1)
prior_exponential <- function(rate = 1) {
  .validate_prior_number(rate, "rate", positive = TRUE)
  list(
    distribution = "exponential",
    rate = rate,
    mean = 0,
    sd = 1 / rate,
    df = NA_real_,
    autoscale = FALSE
  )
}


# ---- Default priors (carry $default = TRUE and $version) -------------------

#' Default priors used by [mlumr()]
#'
#' These accessors return the current default priors used by [mlumr()],
#' tagged with `$default = TRUE` and the package version. For
#' `family = "normal"` their scales are multiples of the IPD outcome SD
#' wherever the parameter is in outcome units; see [prior_normal()]. [prior_summary()]
#' prints the version so cross-release reproducibility is diagnosable: if a
#' later release changes a default, fits produced with an older version
#' will still carry the correct `$version` tag.
#'
#' @return A prior list (see [prior_normal()]).
#' @name default_priors
#' @examples
#' default_prior_intercept()
#' default_prior_beta()
#' default_prior_sigma()
#' default_prior_trt()
NULL

#' @rdname default_priors
#' @export
default_prior_intercept <- function() {
  .tag_default(prior_normal(mean = 0, sd = 10))
}

#' @rdname default_priors
#' @export
default_prior_beta <- function() {
  .tag_default(prior_normal(mean = 0, sd = 2.5))
}

#' @rdname default_priors
#' @export
#' @details
#' `default_prior_trt()` applies to `intercepts = "hierarchical"` only: the
#' prior of each `d_trt`, the difference between a treatment's mean intercept
#' and treatment 1's on the linear predictor scale, normal(0, 10) like the
#' intercepts (times `sd(y)` for `family = "normal"` with the identity link).
#' The between-study SD of those intercepts has no default prior: `mlumr()`
#' requires `prior_het`.
default_prior_trt <- function() {
  .tag_default(prior_normal(mean = 0, sd = 10))
}

#' @rdname default_priors
#' @export
default_prior_sigma <- function() {
  .tag_default(prior_normal(mean = 0, sd = 2.5))
}

#' @rdname default_priors
#' @export
#' @details
#' `default_prior_aux()` and `default_prior_smooth()` apply to the survival
#' family only. `prior_aux` is a half-normal(0, 2) on the shape/scale
#' parameter(s) of parametric survival distributions (Weibull/Gompertz/gamma
#' shape, log-normal sdlog, generalized-gamma shapes). `prior_smooth` is a
#' half-normal(0, 1) on the random-walk smoothing SD of the M-spline /
#' piecewise-exponential baseline hazard.
default_prior_aux <- function() {
  .tag_default(prior_normal(mean = 0, sd = 2))
}

#' @rdname default_priors
#' @export
#' @details
#' `default_prior_dispersion()` applies to the negative binomial family only:
#' a half-normal(0, 1) on `1 / sqrt(phi)`, the standard deviation of the gamma
#' multiplier on a patient's rate, passed to [mlumr()] as `prior_aux`. At 0
#' the model is the Poisson; at 1 a patient's rate varies around its mean
#' with a coefficient of variation of 1.
default_prior_dispersion <- function() {
  .tag_default(prior_normal(mean = 0, sd = 1))
}

#' @rdname default_priors
#' @export
default_prior_smooth <- function() {
  .tag_default(prior_normal(mean = 0, sd = 1))
}

#' @noRd
.tag_default <- function(prior) {
  prior$default <- TRUE
  prior$version <- as.character(utils::packageVersion("mlumr"))
  prior
}


# ---- Validation ------------------------------------------------------------

#' Validate prior specification
#' @param prior Prior specification list
#' @param param_name Parameter name for error messages
#' @noRd
validate_prior <- function(prior, param_name = "parameter") {
  if (!is.list(prior)) {
    stop(sprintf("Prior for %s must be a list", param_name), call. = FALSE)
  }
  valid_distribution <- is.character(prior$distribution) &&
    length(prior$distribution) == 1L &&
    prior$distribution %in% c("normal", "student_t", "exponential")
  if (!valid_distribution) {
    msg <- paste0(
      "Unsupported prior distribution '%s' for %s. ",
      "Use prior_normal(), prior_student_t(), prior_cauchy(), ",
      "or prior_exponential()."
    )
    stop(sprintf(
      msg,
      .prior_distribution_label(prior$distribution),
      param_name
    ), call. = FALSE)
  }
  if (prior$distribution == "exponential") {
    .validate_prior_number(prior$rate, "rate", positive = TRUE,
                           param_name = param_name)
    return(invisible(TRUE))
  }
  .validate_prior_number(prior$mean, "mean", param_name = param_name)
  .validate_prior_number(prior$sd, "sd", positive = TRUE,
                         param_name = param_name)
  if (prior$distribution == "student_t") {
    .validate_prior_number(prior$df, "df", positive = TRUE,
                           param_name = param_name)
  }
  invisible(TRUE)
}

.validate_prior_number <- function(x, field, positive = FALSE,
                                   param_name = NULL) {
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    (!positive || x > 0)
  if (!valid) {
    qualifier <- if (positive) "positive finite" else "finite"
    if (is.null(param_name)) {
      stop(sprintf("`%s` must be a single %s number", field, qualifier),
           call. = FALSE)
    }
    stop(sprintf("Prior %s must be a single %s number for %s",
                 field, qualifier, param_name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.validate_prior_autoscale <- function(autoscale) {
  if (!is.logical(autoscale) || length(autoscale) != 1L || is.na(autoscale)) {
    stop("`autoscale` must be TRUE or FALSE", call. = FALSE)
  }
  autoscale
}

.prior_distribution_label <- function(distribution) {
  if (is.null(distribution)) {
    return("<missing>")
  }
  paste(distribution, collapse = ", ")
}

#' Is this object a single prior (vs a list of priors)?
#' @noRd
is_single_prior <- function(x) {
  # Exact: a list named by covariates must not partially match `$distribution`.
  is.list(x) && !is.null(x[["distribution"]])
}

#' Put named coefficient prior lists in the model's covariate order
#'
#' Names in a list of per-coefficient priors identify covariates. An unnamed
#' list is read by position. Once any element is named, every covariate must
#' appear exactly once by its model name. mlumr 0.2.2 read every list by
#' position, so a list named in another order is reassigned, with a warning
#' that shows the change. The warning is shown once per session.
#' @param prior_beta,prior_beta_comparator The coefficient priors as passed;
#'   `NULL` or a single prior are returned unchanged.
#' @param covariates The covariate names in model order.
#' @return A list with `prior_beta` and `prior_beta_comparator`, a named list
#'   in model order where the input was named.
#' @noRd
.resolve_prior_names <- function(prior_beta, prior_beta_comparator,
                                 covariates) {
  moved <- character()
  one <- function(prior, arg) {
    nms <- names(prior)
    named <- !is.na(nms) & nzchar(nms)
    if (is.null(prior) || is_single_prior(prior) || !is.list(prior) ||
          !any(named)) {
      return(prior)
    }
    blank <- which(!named)
    unknown <- setdiff(nms[named], covariates)
    missing_cov <- setdiff(covariates, nms[named])
    duplicated_cov <- unique(nms[named][duplicated(nms[named])])
    listed <- function(label, x) {
      if (length(x)) sprintf("%s: %s.", label, paste(x, collapse = ", "))
    }
    problems <- c(listed("Unnamed element(s)", blank),
                  listed("Unknown", unknown),
                  listed("Missing", missing_cov),
                  listed("Duplicated", duplicated_cov))
    if (length(problems)) {
      stop(sprintf(paste0(
        "Names in `%s` identify covariates, so once one element is named ",
        "every covariate (%s) must be named exactly once. %s Name every ",
        "element, or pass an unnamed list in model order."
      ), arg, paste(covariates, collapse = ", "),
      paste(problems, collapse = " ")), call. = FALSE)
    }
    for (nm in nms) {
      validate_prior(prior[[nm]], sprintf("%s[%s]", arg, nm))
    }
    resolved <- prior[covariates]
    if (!identical(nms, covariates)) {
      pairs <- function(p) {
        paste(sprintf("%s %s", covariates, vapply(p, .format_prior,
                                                  character(1))),
              collapse = ", ")
      }
      moved[[arg]] <<- sprintf(paste0(
        "`%s` is named in an order other than the model's. This fit gives ",
        "%s. mlumr 0.2.2 read the list by position and gave %s."
      ), arg, pairs(resolved), pairs(unname(prior)))
    }
    resolved
  }
  out <- list(
    prior_beta = one(prior_beta, "prior_beta"),
    prior_beta_comparator = one(prior_beta_comparator,
                                "prior_beta_comparator")
  )
  if (length(moved) && !isTRUE(getOption("mlumr.prior_names_note"))) {
    warning(paste(moved, collapse = " "),
            " Names in a coefficient prior list now identify covariates. ",
            "To read a list by position, as 0.2.2 did, pass it through ",
            "unname(). This warning is shown once per session; suppress it ",
            "with options(mlumr.prior_names_note = TRUE).", call. = FALSE)
    options(mlumr.prior_names_note = TRUE)
  }
  out
}


# ---- Stan-data translation -------------------------------------------------

#' IPD outcome SD, the unit of the normal family's default priors
#'
#' Falls back to 1, no rescaling, when the IPD outcome has no SD, as with a
#' single row or a constant outcome; `mlumr()` warns about the first and
#' refuses the second.
#' @param y The IPD outcome.
#' @return A positive finite number.
#' @noRd
.outcome_sd <- function(y) {
  s <- stats::sd(as.numeric(y))
  if (is.finite(s) && s > 0) s else 1
}

#' Is this prior's scale a multiple of the outcome SD?
#'
#' A package default is, and so is a prior derived from one by
#' [prior_sensitivity()], which marks it `outcome_scale`.
#' @noRd
.on_outcome_scale <- function(prior) {
  isTRUE(prior$default) || isTRUE(prior$outcome_scale)
}

#' Put a default prior in units of the outcome SD
#'
#' The normal family's intercepts and coefficients (identity link) and its
#' residual SD (either link) are in the outcome's units, so a default there
#' is `sd_y` times its nominal scale. A prior the user wrote is returned
#' unchanged, and so is every prior when `sd_y` is 1.
#' @param prior A single prior list.
#' @param sd_y The outcome SD, or 1 where the parameter is unit-free.
#' @return The prior as the model uses it.
#' @noRd
.outcome_scaled_prior <- function(prior, sd_y = 1) {
  if (sd_y == 1 || !.on_outcome_scale(prior)) return(prior)
  prior$mean <- prior$mean * sd_y
  prior$sd <- prior$sd * sd_y
  if (identical(prior$distribution, "exponential")) {
    prior$rate <- prior$rate / sd_y
  }
  prior
}

#' Translate a scalar prior spec to the Stan data fields
#'
#' Stan scalar-prior fields: `prior_*_mean`, `prior_*_sd`,
#' `prior_*_dist` (0 = normal, 1 = student_t, 2 = exponential for sigma
#' only), `prior_*_df` (used only when dist == 1; positive placeholder
#' otherwise).
#'
#' @param prior A prior list.
#' @return A list with `mean`, `sd`, `dist`, `df`.
#' @noRd
stan_prior_fields <- function(prior) {
  validate_prior(prior)
  dist_code <- switch(prior$distribution,
    normal      = 0L,
    student_t   = 1L,
    exponential = 2L,
    stop("Unsupported distribution: ", prior$distribution)
  )
  df_value <- if (prior$distribution == "student_t") prior$df else 3
  # For exponential, Stan interprets `scale` as 1 / rate (see priors_functions.stan).
  location <- if (prior$distribution == "exponential") 0 else prior$mean
  scale    <- if (prior$distribution == "exponential") 1 / prior$rate else prior$sd
  list(mean = location, sd = scale, dist = dist_code, df = df_value)
}


#' Translate a `prior_beta` spec to vector-valued Stan data fields
#'
#' The Stan models declare `prior_beta_mean` and `prior_beta_sd` as
#' `vector[n_cov]` so the same data contract supports:
#'
#' \itemize{
#'   \item (i) a single prior broadcast to all covariates (scalar user input),
#'   \item (ii) per-coefficient priors (a list of prior lists, length `n_cov`),
#'   \item (iii) autoscaling: each covariate's scale is divided by `sd(x_j)`
#'     so the prior is weakly-informative on the standardized scale.
#' }
#'
#' For a list of per-coefficient priors, all elements must use the same
#' `distribution` family and `df` (Stan branches on a single dist code).
#'
#' @param prior A prior list from [prior_normal()] / [prior_student_t()] /
#'   [prior_cauchy()], OR a list of such priors of length `n_cov`.
#' @param n_cov Number of covariates.
#' @param sd_x Optional numeric vector of covariate SDs (length `n_cov`).
#'   Required when any prior has `autoscale = TRUE`; ignored otherwise.
#' @param covariate_names Optional character vector of covariate names
#'   (length `n_cov`). Used only to produce informative warnings when
#'   `autoscale = TRUE` meets a zero-SD covariate.
#' @param sd_y The IPD outcome SD for a normal identity-link fit, whose
#'   coefficients are in outcome units, else 1. Multiplies the scale of each
#'   default or autoscaled element.
#' @return A list with numeric vectors `mean` and `sd` (length `n_cov`)
#'   and scalars `dist`, `df`, a logical vector `autoscale` recording
#'   which elements were autoscaled, and `sd_y`, the outcome-SD factor each
#'   element carries (for `prior_summary()`).
#' @noRd
stan_prior_fields_beta <- function(prior, n_cov, sd_x = NULL,
                                   covariate_names = NULL, sd_y = 1) {

  # Expand to a list of n_cov single-priors
  if (is_single_prior(prior)) {
    validate_prior(prior, "beta")
    prior_list <- rep(list(prior), n_cov)
  } else if (is.list(prior)) {
    if (length(prior) != n_cov) {
      stop(sprintf(
        "Per-coefficient prior list has length %d but n_cov = %d.",
        length(prior), n_cov
      ), call. = FALSE)
    }
    # Validate each
    for (i in seq_along(prior)) {
      validate_prior(prior[[i]], sprintf("beta[%d]", i))
    }
    prior_list <- prior
  } else {
    stop("`prior_beta` must be a single prior or a list of priors", call. = FALSE)
  }

  # Check all elements share a distribution family and df
  dists <- vapply(prior_list, function(p) p$distribution, character(1))
  if (length(unique(dists)) > 1L) {
    stop("All per-coefficient priors must use the same distribution family ",
         "(mixed normal / student_t is not supported by the Stan dispatch).",
         call. = FALSE)
  }
  if (dists[[1L]] == "exponential") {
    stop("Exponential priors are not supported for regression coefficients.",
         call. = FALSE)
  }
  dfs <- vapply(prior_list, function(p) if (p$distribution == "student_t") p$df else NA_real_,
                numeric(1))
  if (dists[[1L]] == "student_t" && length(unique(dfs)) > 1L) {
    stop("All per-coefficient Student-t priors must share the same df.",
         call. = FALSE)
  }

  means <- vapply(prior_list, function(p) as.numeric(p$mean)[[1L]], numeric(1))
  sds   <- vapply(prior_list, function(p) as.numeric(p$sd)[[1L]],   numeric(1))
  autos <- vapply(prior_list, function(p) isTRUE(p$autoscale),      logical(1))

  # Under the normal identity link a coefficient is in outcome units per
  # covariate unit, so the scale of a default or autoscaled prior carries the
  # outcome SD. The location is never rescaled: it is the effect per original
  # covariate unit as the user wrote it.
  on_y <- vapply(prior_list, .on_outcome_scale, logical(1)) | autos
  y_scale <- ifelse(on_y, sd_y, 1)
  sds <- sds * y_scale

  if (any(autos)) {
    if (is.null(sd_x)) {
      stop("`autoscale = TRUE` requires covariate SDs; did you call ",
           "stan_prior_fields_beta() without sd_x?", call. = FALSE)
    }
    if (length(sd_x) != n_cov) {
      stop("`sd_x` must have length n_cov", call. = FALSE)
    }
    # A covariate with no usable SD keeps the unscaled prior, with a warning.
    no_scale <- !is.finite(sd_x) | sd_x <= 0
    zero_var <- autos & no_scale
    if (any(zero_var)) {
      if (is.null(covariate_names) || length(covariate_names) != n_cov) {
        bad <- sprintf("column %d", which(zero_var))
      } else {
        bad <- covariate_names[zero_var]
      }
      warning(sprintf(
        paste0("`autoscale = TRUE` is requested for covariate(s) with no ",
               "usable empirical SD in the IPD (zero or undefined): %s. ",
               "Their prior scale is used as supplied."),
        paste(bad, collapse = ", ")
      ), call. = FALSE)
    }
    sd_x_safe <- ifelse(no_scale, 1, sd_x)
    sds <- ifelse(autos, sds / sd_x_safe, sds)
  }

  dist_code <- switch(dists[[1L]], normal = 0L, student_t = 1L)
  df_value <- if (dists[[1L]] == "student_t") dfs[[1L]] else 3

  list(
    mean = means,
    sd = sds,
    dist = dist_code,
    df = df_value,
    autoscale = autos,
    sd_y = y_scale
  )
}

#' Check the priors of hierarchical intercepts
#'
#' `prior_het` has no default: with each study on one treatment, what
#' separates the treatment differences from the variation between studies is
#' the assumed distribution of the study intercepts, so its scale is the
#' analyst's to state.
#' @param prior_trt The prior of the treatment differences, or `NULL` for
#'   [default_prior_trt()].
#' @param prior_het The prior of the between-study SD.
#' @return `prior_trt`, resolved.
#' @noRd
.validate_hierarchical_priors <- function(prior_trt, prior_het) {
  if (is.null(prior_het)) {
    stop("intercepts = \"hierarchical\" needs `prior_het`, the prior of ",
         "`tau`, the SD of the intercepts of a treatment's studies around ",
         "their mean. It has no default: with each study on one treatment, ",
         "the separation of the treatment differences from the variation ",
         "between studies rests on it. Give a half-normal, half Student t, ",
         "half Cauchy or exponential prior on the linear predictor scale, ",
         "for example prior_het = prior_normal(0, 0.5), and refit with ",
         "others to see how far the results move.", call. = FALSE)
  }
  prior_trt <- prior_trt %||% default_prior_trt()
  validate_prior(prior_trt, "trt")
  if (prior_trt$distribution == "exponential") {
    stop("prior_trt does not support exponential priors (the treatment ",
         "differences are unconstrained on the link scale). Use ",
         "prior_normal(), prior_student_t(), or prior_cauchy().",
         call. = FALSE)
  }
  validate_prior(prior_het, "het")
  if (isTRUE(prior_trt$autoscale) || isTRUE(prior_het$autoscale)) {
    warning("`autoscale = TRUE` on prior_trt or prior_het is ignored; ",
            "autoscaling is only applied to prior_beta.", call. = FALSE)
  }
  prior_trt
}

#' Stan data fields of the hierarchical intercept priors
#'
#' The programs always read these fields and use them only with
#' hierarchical intercepts: `prior_trt` for the difference of each
#' treatment's mean intercept from treatment 1's, `prior_het` for the
#' between-study SD (half normal, half Student t or exponential). Without
#' hierarchical intercepts they are placeholders that are not read.
#' @param layout An `mlumr_layout`.
#' @param prior_trt,prior_het Prior lists; both are required with
#'   hierarchical intercepts.
#' @return A list: `prior_trt_mean`, `prior_trt_sd`, `prior_trt_dist`,
#'   `prior_trt_df`, `prior_het_location`, `prior_het_scale`,
#'   `prior_het_dist`, `prior_het_df`.
#' @noRd
.hierarchical_prior_fields <- function(layout, prior_trt = NULL,
                                       prior_het = NULL) {
  if (!isTRUE(layout$hierarchical)) {
    prior_trt <- prior_normal(0, 1)
    prior_het <- prior_normal(0, 1)
  } else if (is.null(prior_trt) || is.null(prior_het)) {
    stop("Hierarchical intercepts need `prior_trt` (the treatment ",
         "differences) and `prior_het` (the between-study SD).", call. = FALSE)
  }
  trt <- stan_prior_fields(prior_trt)
  het <- stan_prior_fields(prior_het)
  if (trt$dist > 1L) {
    stop("`prior_trt` must be a normal or Student t prior.", call. = FALSE)
  }
  list(prior_trt_mean = trt$mean, prior_trt_sd = trt$sd,
       prior_trt_dist = trt$dist, prior_trt_df = trt$df,
       prior_het_location = het$mean, prior_het_scale = het$sd,
       prior_het_dist = het$dist, prior_het_df = het$df)
}
