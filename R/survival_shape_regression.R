# Survival shape regression (`aux_regression` of mlumr()): the baseline shape
# of a patient or an integration point depends on its covariates. For the
# parametric distributions each positive shape is multiplied by
# exp(z' beta_aux), z the covariates centered as the linear predictor's are,
# so the shape of a group of `aux_by` is the shape at the covariate center;
# the generalized gamma regresses `sigma` and `k` with coefficients of their
# own. For the flexible baselines z' beta_aux is added to the log-ratio
# spline coefficients, each row of beta_aux a random walk over the basis
# index. The coefficients are shared by every intercept.

#' Check `aux_regression` and resolve its covariates
#'
#' Refused: a formula that is not one-sided; a distribution without a shape
#' (the exponential); `.trt` or `.study` terms, which `aux_by` sets; no
#' covariate; an interaction; a name that is not a covariate of the model
#' (the shape needs the covariate at the integration points); a covariate
#' constant within every arm of the patient-level data, whose coefficient
#' would be aliased with the group shapes; for a flexible baseline, knots
#' given by group, since every arm must share one set of knots for a
#' coefficient to mean the same basis function in each.
#' @param aux_regression The argument of mlumr().
#' @param data The `mlumr_data`.
#' @param surv_info From `.survival_distribution_info()`.
#' @param knots The `knots` argument of mlumr().
#' @return `NULL` without shape regression, else a list: `covariates` (the
#'   names, in the order given) and `index` (their columns among the
#'   model's covariates).
#' @noRd
.resolve_aux_regression <- function(aux_regression, data, surv_info,
                                    knots = NULL, check_ipd = TRUE) {
  if (is.null(aux_regression)) return(NULL)
  if (!inherits(aux_regression, "formula") || length(aux_regression) != 2L) {
    stop("`aux_regression` must be a one-sided formula naming covariates of ",
         "the model, such as ~ age + sex.", call. = FALSE)
  }
  if (identical(surv_info$kind, "parametric") &&
        (surv_info$n_aux %||% 0L) == 0L) {
    stop("`distribution = \"", surv_info$distribution, "\"` has no shape ",
         "parameter for `aux_regression` to act on: its covariates already ",
         "enter the rate through the linear predictor.", call. = FALSE)
  }
  tt <- stats::terms(aux_regression)
  labels <- attr(tt, "term.labels")
  if (!length(labels)) {
    stop("`aux_regression` names no covariate. The shape of each group of ",
         "`aux_by` is the intercept of the shape regression; give the ",
         "covariates that change the shape, such as ~ age.", call. = FALSE)
  }
  if (any(attr(tt, "order") > 1L)) {
    stop("`aux_regression` takes main effects only, not an interaction ",
         "such as ", labels[attr(tt, "order") > 1L][[1L]], ".", call. = FALSE)
  }
  # Each main effect's variable: a covariate is a bare name, read without
  # the backticks a name that is not syntactic carries in the term labels
  # (`x one`, `x:y`); anything else, such as I(age^2), keeps its text and is
  # refused below as no covariate.
  variables <- as.list(attr(tt, "variables"))[-1L]
  text <- vapply(variables, deparse1, character(1), backtick = TRUE)
  labels <- vapply(variables[match(labels, text)], function(v) {
    if (is.name(v)) as.character(v) else deparse1(v)
  }, character(1))
  special <- intersect(labels, c(".trt", ".study"))
  if (length(special)) {
    terms <- paste0("`", special, "`", collapse = " or ")
    stop("`aux_regression` cannot hold ", terms,
         ": the baseline shape of each treatment or study is set by `aux_by` ",
         "(\".trt\" or \".study\"), and such a term on top of those shapes ",
         "would be aliased with them.", call. = FALSE)
  }
  outside <- setdiff(labels, data$covariates)
  if (length(outside)) {
    stop("`aux_regression` may name only covariates of the model, which ",
         "have integration points: ", paste0("`", outside, "`",
                                             collapse = ", "),
         " is not one of ", paste0("`", data$covariates, "`", collapse = ", "),
         ".", call. = FALSE)
  }
  if (check_ipd && is.null(data$ipd)) {
    stop("`aux_regression` in stc() is fitted to patient-level arms, and ",
         "these data have none: every arm is a reconstructed curve. mlumr() ",
         "fits a shape regression to such data where the arms identify it.",
         call. = FALSE)
  }
  ipd <- .patient_rows(data)
  arm <- ipd[[".arm"]] %||% ipd[[".study"]] %||% rep(1L, nrow(ipd))
  varies <- vapply(labels, function(v) {
    any(tapply(ipd[[v]], arm, function(x) length(unique(x)) > 1L),
        na.rm = TRUE)
  }, logical(1))
  # stc() fits the shape regression to the patients alone; mlumr() reads
  # the identification of the coefficients over every arm instead
  # (`.survival_shape_regression_identification()`).
  if (check_ipd && !all(varies)) {
    stop("`aux_regression` needs each covariate to vary within some arm of ",
         "the patient-level data, where the shape's dependence on it is ",
         "seen: ", paste0("`", labels[!varies], "`", collapse = ", "),
         " is constant within every arm, so its coefficient would be aliased ",
         "with the shapes of `aux_by`.", call. = FALSE)
  }
  if (identical(surv_info$kind, "flexible") && !is.null(knots) &&
        is.null(knots[["internal"]])) {
    stop("Shape regression on a flexible baseline needs one set of knots ",
         "for every arm, so that a coefficient means the same basis function ",
         "in each: give `knots` as one make_knots() result, not a list by ",
         "study or group.", call. = FALSE)
  }
  list(covariates = labels, index = match(labels, data$covariates))
}

#' Check the shape regression priors and drop those that do not apply
#'
#' `prior_aux_reg` is the prior of the parametric coefficients (normal or
#' Student t), `prior_aux_reg_smooth` that of the flexible baselines'
#' smoothing SDs (half-normal, half Student t or exponential through the
#' `<lower=0>` constraint). A prior given where it is not read warns and is
#' dropped, as `prior_aux2` is.
#' @return A list: `aux_reg` and `aux_reg_smooth`, resolved or `NULL`.
#' @noRd
.resolve_aux_reg_priors <- function(aux_reg, surv_info, prior_aux_reg,
                                    prior_aux_reg_smooth) {
  flexible <- identical(surv_info$kind, "flexible")
  drop <- function(prior, arg, why) {
    if (!is.null(prior)) {
      warning("`", arg, "` ", why, ", so it is ignored.", call. = FALSE)
    }
    NULL
  }
  if (is.null(aux_reg)) {
    drop(prior_aux_reg, "prior_aux_reg",
         "is a prior of the shape regression and `aux_regression` is not given")
    drop(prior_aux_reg_smooth, "prior_aux_reg_smooth",
         "is a prior of the shape regression and `aux_regression` is not given")
    return(list(aux_reg = NULL, aux_reg_smooth = NULL))
  }
  if (flexible) {
    drop(prior_aux_reg, "prior_aux_reg", paste0(
      "is the prior of the parametric shape regression coefficients; a ",
      "flexible baseline takes `prior_aux_reg_smooth`"
    ))
    prior <- prior_aux_reg_smooth %||% default_prior_aux_reg_smooth()
    .validate_positive_prior(prior, "prior_aux_reg_smooth")
    return(list(aux_reg = NULL, aux_reg_smooth = prior))
  }
  drop(prior_aux_reg_smooth, "prior_aux_reg_smooth", paste0(
    "is the prior of the smoothing SDs of a flexible baseline's shape ",
    "regression; a parametric distribution takes `prior_aux_reg`"
  ))
  prior <- prior_aux_reg %||% default_prior_aux_reg()
  if (!is_single_prior(prior)) {
    stop("`prior_aux_reg` must be one prior, which every shape regression ",
         "coefficient takes.", call. = FALSE)
  }
  validate_prior(prior, "prior_aux_reg")
  .refuse_positive_prior(
    prior, "`prior_aux_reg`",
    "the coefficients are unconstrained on the log scale of the shape"
  )
  .refuse_flat_prior(prior, "prior_aux_reg")
  if (.autoscale_mode(prior) != "none") {
    warning("`autoscale` on prior_aux_reg is ignored: the prior is already ",
            "on the effect of one IPD SD of each covariate.", call. = FALSE)
  }
  list(aux_reg = prior, aux_reg_smooth = NULL)
}

#' Stan data fields of the shape regression
#'
#' Sent for every survival fit, empty without shape regression: the columns
#' of the shape covariates among the model's covariates, their IPD SDs (the
#' unit of the priors), and the prior fields the program reads. A covariate
#' without a usable SD keeps the prior on its own unit, with a warning, as
#' in `stan_prior_fields_beta()`: an SD of zero would divide it by zero.
#' @param aux_reg `.resolve_aux_regression()` output, or `NULL`.
#' @param sd_x The IPD SD of every covariate.
#' @param surv_info From `.survival_distribution_info()`.
#' @param priors `.resolve_aux_reg_priors()` output.
#' @noRd
.aux_reg_stan_fields <- function(aux_reg, sd_x, surv_info, priors) {
  idx <- aux_reg$index %||% integer(0)
  sds <- as.numeric(sd_x[idx])
  none <- !is.finite(sds) | sds <= 0
  if (any(none)) {
    warning("The shape regression has covariate(s) with no usable empirical ",
            "SD in ", attr(sd_x, "source") %||% "the IPD", " (zero or ",
            "undefined): ", paste(aux_reg$covariates[none], collapse = ", "),
            ". Their prior is not divided by a covariate SD.", call. = FALSE)
    sds[none] <- 1
  }
  out <- list(n_aux_cov = length(idx),
              aux_cov = as.array(as.integer(idx)),
              aux_cov_sd = as.array(sds))
  if (identical(surv_info$kind, "flexible")) {
    f <- stan_prior_fields(priors$aux_reg_smooth %||%
                             default_prior_aux_reg_smooth())
    out$prior_aux_reg_smooth_location <- f$mean
    out$prior_aux_reg_smooth_scale <- f$sd
    out$prior_aux_reg_smooth_dist <- f$dist
    out$prior_aux_reg_smooth_df <- f$df
  } else {
    f <- stan_prior_fields(priors[["aux_reg"]] %||% default_prior_aux_reg())
    out$prior_aux_reg_location <- f$mean
    out$prior_aux_reg_scale <- f$sd
    out$prior_aux_reg_dist <- f$dist
    out$prior_aux_reg_df <- f$df
  }
  out
}

#' Is a survival fit's shape regressed on covariates?
#' @noRd
.has_aux_regression <- function(object) {
  isTRUE((object$stan_data$n_aux_cov %||% 0L) > 0L)
}

#' Shape regression coefficient draws
#'
#' Parametric: `beta_aux[c]` (and `beta_aux2[c]`, the generalized gamma's
#' second shape) as draws by covariates. Flexible: `beta_aux[c,k]` as an
#' array `[draws, covariates, coefficients]`.
#' @param which `"aux"` or `"aux2"` (parametric only).
#' @noRd
.aux_reg_draws <- function(object, which = "aux") {
  d <- object$draws
  n_c <- object$stan_data$n_aux_cov
  if (identical(object$surv_info$kind, "flexible")) {
    k <- object$stan_data$n_scoef - 1L
    cols <- sprintf("beta_aux[%d,%d]", rep(seq_len(n_c), k),
                    rep(seq_len(k), each = n_c))
    .require_draw_columns(d, cols, "shape regression coefficient")
    return(array(as.matrix(d[cols]), c(nrow(d), n_c, k)))
  }
  cols <- sprintf("%s[%d]", if (which == "aux") "beta_aux" else "beta_aux2",
                  seq_len(n_c))
  .require_draw_columns(d, cols, "shape regression coefficient")
  as.matrix(d[cols])
}

#' Log shape factors of covariate rows, per draw
#'
#' `z' beta_aux` for each row of `x` (centered covariates, all of the
#' model's), draws by rows; 0 without shape regression.
#' @param x Centered covariate rows, one per profile or point.
#' @noRd
.aux_reg_log_factor <- function(object, x, which = "aux") {
  x <- as.matrix(x)
  if (!.has_aux_regression(object)) {
    return(matrix(0, nrow(object$draws), nrow(x)))
  }
  if (identical(which, "aux2") && !identical(object$surv_info$dist_code, 9L)) {
    return(matrix(0, nrow(object$draws), nrow(x)))
  }
  z <- x[, object$stan_data$aux_cov, drop = FALSE]
  .aux_reg_draws(object, which) %*% t(z)
}

#' Spline coefficients of covariate rows under shape regression, per draw
#'
#' The softmax of the group's log-ratio coefficients `lscoef[, g]` plus
#' `z' beta_aux` for row `i` of `x`, as the program's `point_scoef()`.
#' @param g The shape group.
#' @param x Centered covariate rows (all of the model's covariates).
#' @param i The row.
#' @return Draws by spline coefficients.
#' @noRd
.aux_reg_scoef <- function(object, g, x, i) {
  sd <- object$stan_data
  k <- sd$n_scoef - 1L
  cols <- sprintf("lscoef[%d,%d]", seq_len(k), g)
  .require_draw_columns(object$draws, cols, "spline coefficient")
  l <- as.matrix(object$draws[cols])
  b <- .aux_reg_draws(object)
  z <- as.numeric(as.matrix(x)[i, sd$aux_cov])
  for (c in seq_along(z)) l <- l + z[[c]] * b[, c, ]
  l <- cbind(0, l)
  top <- .row_max(l)
  e <- exp(l - top)
  e / rowSums(e)
}

#' Why a hazard ratio has no default time under a shape regression
#'
#' The text of the message that leaves the hazard ratio out (`"omit"`), of
#' the error when `effect = "hr"` comes without `at_time` (`"error"`), and of
#' the refusal of `at_time = 0` (`"zero"`): the shape varies with the
#' covariates, so the hazards of two arms are not proportional in any
#' population, and the hazard ratio is read only at positive times.
#' @param what One of `"omit"`, `"error"`, `"zero"`.
#' @param contrasts Labels of the contrasts concerned, or `NULL`.
#' @noRd
.hr_regressed_text <- function(what = c("omit", "error", "zero"),
                               contrasts = NULL) {
  what <- match.arg(what)
  why <- paste0(
    "under a shape regression (`aux_regression`) the shape varies with the ",
    "covariates, so the hazards of two arms are not proportional in any ",
    "population"
  )
  todo <- paste0(
    "Pass `at_time` with positive fitted prediction times for the hazard ",
    "ratio at those times, or ask for effect = \"chr\", the cumulative ",
    "hazard ratio at the RMST horizon"
  )
  which <- if (length(contrasts)) {
    paste0(" (", paste(unique(contrasts), collapse = "; "), ")")
  } else {
    ""
  }
  switch(what,
    omit = paste0("The hazard ratio is left out", which, ": ", why,
                  ", and it has no default time. ", todo,
                  "; the RMST effects do not depend on a time."),
    error = paste0("The marginal hazard ratio needs `at_time`", which, ": ",
                   why, ", and it has no default time. ", todo, "."),
    zero = paste0("`at_time = 0` is not offered", which, ": ", why,
                  ", and the limit at the start of follow-up is not the ",
                  "closed form read between arms of one shape. ", todo, ".")
  )
}

#' The log cumulative hazard that orders survivals deep in the tail
#'
#' Where every profile's survival underflows, the survival-weighted mean
#' hazard is the hazard of the profile whose survival vanishes last, the one
#' with the smallest cumulative hazard. With a shape per profile (shape
#' regression) the linear predictors no longer order them, so the
#' cumulative hazards are compared on the log scale: exactly for the
#' exponential, Weibull, Gompertz and log-logistic, and for the lognormal,
#' gamma and generalized gamma by the leading terms of `-log S` in the upper
#' tail (`z^2 / 2 + log(z) + log(2 pi) / 2` with `z` the standardized log
#' time, and `x - (k - 1) log x + lgamma(k)` with `x` the gamma variable),
#' which order profiles whose survivals have all underflowed. The program's
#' `log_cumhaz_tail()` computes the same. Away from the upper tail those
#' leading terms can be undefined; the value is `NaN` there, without a
#' warning, as it is read only where every survival has underflowed.
#' @param dist The distribution code (1 to 9).
#' @param t A time; `eta`, `aux`, `aux2` recycled to one length.
#' @noRd
.r_log_cumhaz_tail <- function(dist, t, eta, aux, aux2) {
  lt <- log(t)
  if (dist <= 5L) return(.r_log_cumhaz(dist, t, eta, aux))
  suppressWarnings(.r_log_cumhaz_upper(dist, lt, eta, aux, aux2))
}

#' The leading terms of `log(-log S)` for the distributions 6 to 9
#' @noRd
.r_log_cumhaz_upper <- function(dist, lt, eta, aux, aux2) {
  if (dist == 6L) {
    z <- (lt - eta) / aux
    return(log(z^2 / 2 + log(z) + log(2 * pi) / 2))
  }
  if (dist == 7L) {
    u <- aux * (lt - eta)
    return(log(pmax(u, 0) + log1p(exp(-abs(u)))))
  }
  if (dist == 8L) {
    lx <- lt - eta
    k <- aux
  } else {
    lx <- log(aux2) + (lt - eta) / (aux * sqrt(aux2))
    k <- aux2
  }
  lx + log1p((lgamma(k) - (k - 1) * lx) * exp(-lx))
}

#' The tail ordering key of one treatment at a profile, draws by times
#'
#' The log cumulative hazard of each draw at `times` under the profile's own
#' shapes ([.r_log_cumhaz_tail()]), or for a flexible baseline
#' `log(H0(t)) + eta` with the profile's spline coefficients.
#' @noRd
.surv_tail_key <- function(object, eta, times, ibasis, treatment, x) {
  if (identical(object$surv_info$kind, "parametric")) {
    dist <- object$surv_info$dist_code
    aux <- .surv_profile_aux(object, "aux_val", treatment, length(eta), x)
    aux2 <- .surv_profile_aux(object, "aux2_val", treatment, length(eta), x)
    return(matrix(vapply(times, function(t) {
      .r_log_cumhaz_tail(dist, t, eta, aux, aux2)
    }, numeric(length(eta))), nrow = length(eta)))
  }
  log(.surv_profile_scoef(object, treatment, x) %*% t(ibasis)) + eta
}
