# predict() and marginal_effects() calibrated to an external mean outcome
# on one treatment in a target population given by `newdata`.

#' Arguments of a calibrated estimand
#' @noRd
.calibration_args <- c("baseline", "baseline_trt", "baseline_type")

#' The most cells of each draws by rows matrix the root of a calibration
#' forms at once (8 MB of doubles; the binary root holds about eight)
#' @noRd
.calibration_chunk_cells <- 2^20


#' predict() or marginal_effects() calibrated to a baseline
#'
#' Reads the call's arguments as `.mi_estimand()` does, each evaluated once
#' (an inline `baseline = distr(...)` included), calibrates the
#' fit (each imputation's fit, for an imputed fit) and runs the unchanged
#' `newdata` route on the calibrated copy, then attaches the `calibration`
#' attribute.
#' @param fun `predict.mlumr_fit` or `marginal_effects`.
#' @param call,frame The matched call and the frame of the function called,
#'   before it assigns anything.
#' @noRd
.calibrated_estimand <- function(fun, call, frame) {
  args <- .call_args(call, frame)
  given <- intersect(c(.calibration_args, "seed"), names(args))
  if (is.null(args[["baseline"]])) {
    extra <- setdiff(given, c("baseline",
                              if (identical(fun, predict.mlumr_fit)) "seed"))
    if (length(extra)) {
      stop(sprintf("%s %s with `baseline` only.",
                   paste0("`", extra, "`", collapse = " and "),
                   if (length(extra) > 1L) "apply" else "applies"),
           call. = FALSE)
    }
    args[["baseline"]] <- NULL
    if (inherits(args[["object"]], "mlumr_mi_fit")) {
      return(.mi_estimand(fun, as.call(c(list(fun), args)),
                          list2env(args)))
    }
    return(do.call(fun, args))
  }
  spec <- .calibration_spec(args[["baseline"]], args[["baseline_trt"]],
                            args[["baseline_type"]], args[["seed"]],
                            args[["study_effect"]])
  args[c(.calibration_args, "seed")] <- NULL
  summary <- .validate_flag(args[["summary"]] %||% TRUE, "summary")
  probs <- args[["probs"]] %||% c(0.025, 0.5, 0.975)
  .validate_probs(probs)
  cal <- .calibrate_object(args[["object"]], args[["newdata"]], spec, probs,
                           summary)
  if (identical(fun, marginal_effects)) .invariant_effects_note(cal$first)
  args[["object"]] <- cal$object
  out <- if (inherits(cal$object, "mlumr_mi_fit")) {
    .mi_estimand(fun, as.call(c(list(fun), args)), list2env(args))
  } else {
    do.call(fun, args)
  }
  attr(out, "calibration") <- cal$calibration
  out
}


#' The settings of a calibration
#' @param type,seed `NULL` when not given.
#' @noRd
.calibration_spec <- function(baseline, trt, type, seed, study_effect) {
  list(baseline = baseline, trt = trt,
       type = .validate_choice(type %||% "response", c("response", "link"),
                               "baseline_type"),
       seed = seed %||% 2026, study_effect = study_effect)
}


#' Calibrate a fit, or each imputation's fit, and describe the calibration
#'
#' One uniform per draw is drawn under the seed, over the stacked draws of
#' an imputed fit, and each fit is calibrated with its own block.
#' @return A list: `object` (the calibrated fit, or the imputed fit of
#'   calibrated fits), `first` (the first fit before calibration) and
#'   `calibration` (the attribute of the result).
#' @noRd
.calibrate_object <- function(object, newdata, spec, probs, summary) {
  fits <- if (inherits(object, "mlumr_mi_fit")) object$fits else list(object)
  .validate_calibration(fits[[1L]], spec, newdata)
  n <- vapply(fits, function(f) nrow(f$draws), numeric(1))
  u <- .with_local_seed(spec$seed, stats::runif(sum(n)))
  block <- rep(seq_along(fits), n)
  cal <- lapply(seq_along(fits), function(k) {
    .calibrate_fit(fits[[k]], newdata, spec, u[block == k])
  })
  info <- do.call(rbind, lapply(cal, `[[`, "draws"))
  if (length(fits) > 1L) info$imputation <- block
  if (inherits(object, "mlumr_mi_fit")) {
    object$fits <- lapply(cal, `[[`, "fit")
  } else {
    object <- cal[[1L]]$fit
  }
  first <- fits[[1L]]
  calibration <- list(
    treatment = cal[[1L]]$label, unit = cal[[1L]]$unit, target = "newdata",
    scale = .calibration_scale(first$link %||% get_family_config(
      first$family %||% "binomial"
    )$link_default),
    baseline = .baseline_text(spec$baseline, spec$type),
    probs = probs,
    summary = cbind(data.frame(quantity = c("shift", "baseline",
                                            "uncalibrated"),
                               stringsAsFactors = FALSE),
                    .summarize_draw_matrix(
                      as.matrix(info[c("shift", "baseline",
                                       "uncalibrated")]),
                      sort(union(0.5, probs))
                    ), row.names = NULL),
    draws = if (!summary) info
  )
  list(object = object, first = first, calibration = calibration)
}


#' Refusals of a calibration that do not depend on the draws
#' @noRd
.validate_calibration <- function(object, spec, newdata) {
  family <- object$family %||% "binomial"
  if (family == "survival") {
    stop("`baseline` is not available for survival fits.", call. = FALSE)
  }
  if (is.null(newdata)) {
    stop("`baseline` calibrates the predictions in a target population ",
         "given by `newdata`. For a study population of the fit, pass that ",
         "study's patient-level covariates as `newdata`.", call. = FALSE)
  }
  if (is.null(spec$trt)) {
    stop("`baseline` needs `baseline_trt`, the treatment whose mean outcome ",
         "it gives.", call. = FALSE)
  }
  if (!is.character(spec$trt) || length(spec$trt) != 1L || is.na(spec$trt)) {
    stop("`baseline_trt` must be one treatment label.", call. = FALSE)
  }
  b <- spec$baseline
  if (!inherits(b, "mlumr_distr") &&
        !(is.numeric(b) && length(b) == 1L && is.finite(b))) {
    stop("`baseline` must be a distr() or one finite number.", call. = FALSE)
  }
  if (inherits(b, "mlumr_distr") && spec$type == "response") {
    link <- object$link %||% get_family_config(family)$link_default
    range <- if (family == "binomial") c(0, 1) else if (link == "log") {
      c(0, Inf)
    }
    ends <- suppressWarnings(eval_distr(b, c(0, 1)))
    if (!is.null(range) &&
          (anyNA(ends) || ends[1L] < range[1L] || ends[2L] > range[2L])) {
      what <- if (family == "binomial") "a probability, [0, 1]" else
        "a mean or rate, [0, Inf)"
      stop(sprintf(paste0(
        "The baseline distribution has support outside the range of %s: its ",
        "quantiles at 0 and 1 are %s and %s. Use a distribution on that ",
        "range (such as qbeta for a probability or qgamma for a rate), or ",
        "give the baseline on the link scale with baseline_type = \"link\"."
      ), what, format(ends[1L]), format(ends[2L])), call. = FALSE)
    }
  }
}


#' The calibrated copy of one fit
#'
#' @param u Uniforms, one per draw of the fit.
#' @param cells The most cells of a draws by rows matrix the root forms at
#'   once; the draws are solved in chunks of that size.
#' @return A list: `fit` (the copy), `draws` (per draw: `shift`, `baseline`
#'   and `uncalibrated`, the anchor's mean before calibration), `label`
#'   (the anchor) and `unit` (`"treatment"` or `"arm"`).
#' @noRd
.calibrate_fit <- function(object, newdata, spec, u,
                           cells = .calibration_chunk_cells) {
  family <- object$family %||% "binomial"
  link <- object$link %||% get_family_config(family)$link_default
  anchor <- .calibration_anchor(object, newdata, spec)
  b <- if (inherits(spec$baseline, "mlumr_distr")) {
    eval_distr(spec$baseline, u)
  } else {
    rep(spec$baseline, length(u))
  }
  target <- .baseline_target(b, spec$type, family, link)
  reason <- target$reason
  L <- z_max <- rep(NA_real_, length(b))
  # The anchor's covariate part, draws by rows, a chunk of draws at a time.
  size <- max(1L, floor(cells / nrow(anchor$x)))
  for (idx in split(seq_along(b), (seq_along(b) - 1L) %/% size)) {
    # Formed elementwise, not by a matrix product, whose blocking under an
    # optimized BLAS can change a draw's last bits with the chunk's shape.
    z <- matrix(0, length(idx), nrow(anchor$x))
    for (k in seq_len(ncol(anchor$x))) {
      z <- z + anchor$beta[idx, k] * rep(anchor$x[, k], each = length(idx))
    }
    z_max[idx] <- apply(abs(z), 1L, max)
    bad_fit <- !is.finite(anchor$a[idx]) | rowSums(!is.finite(z)) > 0
    reason[idx][is.na(reason[idx]) & bad_fit] <- "fit"
    ok <- which(is.na(reason[idx]))
    if (length(ok)) {
      root <- .calibration_root(z[ok, , drop = FALSE],
                                lapply(target[-1L], `[`, idx[ok]), link)
      L[idx[ok]] <- root$L
      reason[idx[ok]] <- root$reason
    }
  }
  fit <- anchor$shift(L)
  # The anchor's mean is read back on the path that reports it.
  after <- anchor$mean(fit)
  ok <- which(is.na(reason))
  if (length(ok)) {
    off <- if (identical(link, "identity")) {
      abs(after$mean[ok] - target$value[ok]) >
        1e-9 * (abs(target$value[ok]) + abs(L[ok]) + z_max[ok] + 1)
    } else if (identical(link, "log")) {
      abs(after$log[ok] - target$log[ok]) > 1e-6
    } else {
      abs(after$log[ok] - target$lp[ok]) > 1e-6 |
        abs(after$log_q[ok] - target$lq[ok]) > 1e-6
    }
    reason[ok[off]] <- "unresolved"
  }
  .refuse_failed_draws(reason, family, link, spec$type)
  list(fit = fit,
       draws = data.frame(shift = L - anchor$a, baseline = b,
                          uncalibrated = anchor$mean(object)$mean),
       label = anchor$label, unit = anchor$unit)
}


#' Stop with the count of failed draws by reason
#' @noRd
.refuse_failed_draws <- function(reason, family, link, type) {
  if (all(is.na(reason))) return(invisible())
  range <- if (type == "link") "the link scale" else if (family == "binomial") {
    "a probability"
  } else if (identical(link, "log")) {
    "a mean or rate"
  } else {
    "the outcome"
  }
  words <- c(
    outside = sprintf("a baseline outside the range of %s", range),
    endpoint = sprintf("a baseline at or rounded to an endpoint of %s",
                       range),
    fit = "fit draws that are not finite",
    unresolved = "a shift not resolved to tolerance"
  )
  counts <- table(factor(reason[!is.na(reason)], levels = names(words)))
  counts <- counts[counts > 0]
  stop(sprintf("The calibration failed for %d of %d draws: %s.",
               sum(counts), length(reason),
               paste(sprintf("%d with %s", counts, words[names(counts)]),
                     collapse = "; ")), call. = FALSE)
}


#' The anchor of a calibration: its intercept, covariate part and copies
#'
#' @return A list: `a` (the anchor's intercept draws), `x` (the centered
#'   target rows) and `beta` (the anchor's slope draws), whose product
#'   `beta x'` is its covariate part, draws by rows; `shift(L)` (the fit with the anchor's
#'   intercept at `L` and every other intercept at `L` plus its difference
#'   from the anchor's), `mean(fit)` (the anchor's standardized mean in the
#'   target on the route that reports it: `mean`, `log`, `log_q`), `label`
#'   and `unit`.
#' @noRd
.calibration_anchor <- function(object, newdata, spec) {
  if (.is_network_data(object$data)) {
    return(.network_anchor(object, newdata, spec))
  }
  trts <- c(object$data$index_treatment, object$data$comparator_treatment)
  side <- c("index", "comparator")[match(spec$trt, trts)]
  if (is.na(side)) {
    stop(sprintf("`baseline_trt` must name a treatment of this fit: %s.",
                 paste(trts, collapse = ", ")), call. = FALSE)
  }
  profiles <- .conditional_profiles(object, newdata)
  params <- .conditional_parameters(object, profiles$covariates)
  beta <- if (params$is_relaxed) params[[paste0("beta_", side)]] else
    params$beta
  col <- paste0("mu_", side)
  a <- object$draws[[col]]
  shift <- function(L) {
    out <- object
    for (other in setdiff(c("mu_index", "mu_comparator"), col)) {
      out$draws[[other]] <- L + (object$draws[[other]] - a)
    }
    out$draws[[col]] <- L
    out
  }
  mean_of <- function(fit) {
    std <- .standardize_target_response(fit, newdata)
    list(mean = std[[side]], log = std[[paste0("log_", side)]],
         log_q = std[[paste0("log_nonevent_", side)]])
  }
  list(a = a, x = profiles$X, beta = beta, shift = shift, mean = mean_of,
       label = spec$trt, unit = "treatment")
}


#' The anchor of a calibration of a fit of the second shape
#' @noRd
.network_anchor <- function(object, newdata, spec) {
  study_effect <- .resolve_study_effect(
    object, spec$study_effect,
    c("typical", "mean", "new", "new_shared", "observed")
  )
  if (identical(study_effect, "new_shared")) {
    stop("study_effect = \"new_shared\" gives the same calibrated means and ",
         "contrasts as \"typical\": a shared new study moves every treatment ",
         "by one study effect, which the calibration absorbs. Use ",
         "study_effect = \"typical\".", call. = FALSE)
  }
  if (identical(study_effect, "new")) {
    stop("study_effect = \"new\" predicts each treatment in a different new ",
         "study, while a baseline is observed in one target setting. Use ",
         "study_effect = \"typical\", or \"observed\" with one arm named.",
         call. = FALSE)
  }
  if (identical(study_effect, "mean")) {
    stop("A baseline for the mean over studies is not available: it would ",
         "average the calibration over the between-study distribution. Use ",
         "study_effect = \"typical\", or \"observed\" with one arm named.",
         call. = FALSE)
  }
  units <- .network_units(object, study_effect)
  j <- match(spec$trt, units$label)
  if (is.na(j)) {
    arms <- which(units$treatment == spec$trt)
    if (length(arms) == 1L) {
      j <- arms
    } else if (length(arms) > 1L) {
      stop(sprintf(paste0(
        "Treatment %s has several arms (%s), and a baseline anchors one. ",
        "Name an arm as `baseline_trt`: the calibration is then a stated ",
        "scenario, transport from that arm's setting.%s"
      ), spec$trt, paste(units$label[arms], collapse = ", "),
      if (isTRUE(object$layout$hierarchical)) "" else paste0(
        " A fit with intercepts = \"hierarchical\" and study_effect = ",
        "\"typical\" anchors the treatment itself."
      )), call. = FALSE)
    } else {
      stop(sprintf(paste0("`baseline_trt` must name a treatment or an arm ",
                          "of this fit: %s."),
                   paste(units$label, collapse = ", ")), call. = FALSE)
    }
  }
  unit <- units[j, ]
  rows <- .target_rows(object, NA_integer_, newdata)
  beta <- .group_slopes(object, unit$group)
  a <- .unit_intercept(object, unit)
  shift <- function(L) {
    out <- object
    d <- object$draws
    cols <- grep("^mu(_0)?\\[", names(d), value = TRUE)
    for (col in cols) out$draws[[col]] <- L + (d[[col]] - a)
    if (!is.na(unit$mu)) {
      out$draws[[sprintf("mu[%d]", unit$mu)]] <- L
    } else {
      out$draws[["mu_0[1]"]] <- if (unit$trt > 1L) {
        L - d[[sprintf("d_trt[%d]", unit$trt - 1L)]]
      } else {
        L
      }
    }
    out
  }
  # Ceiling: .standardize_rows() forms one draws by rows matrix, as every
  # `newdata` estimand of this shape does; chunk it there if targets of
  # many rows need it.
  mean_of <- function(fit) {
    .standardize_rows(fit, .unit_intercept(fit, unit), beta, rows)
  }
  list(a = a, x = rows$x, beta = beta, shift = shift, mean = mean_of,
       label = unit$label,
       unit = if (is.na(unit$study)) "treatment" else "arm")
}


#' Say once that every effect of the call is unchanged by the calibration
#' @noRd
.invariant_effects_note <- function(object) {
  family <- object$family %||% "binomial"
  if (.is_count_family(family)) {
    message("A calibration multiplies every rate by the same factor, so the ",
            "rate ratios are unchanged; the baseline moves the absolute ",
            "rates only.")
  } else if (family == "normal" && identical(object$link, "identity")) {
    message("A calibration adds the same shift to every mean, so the mean ",
            "differences and standardized mean differences are unchanged; ",
            "the baseline moves the absolute means only.")
  }
  invisible()
}


#' Name of the scale of an intercept shift
#' @noRd
.calibration_scale <- function(link) {
  switch(link %||% "identity", logit = "log-odds", probit = "probit",
         cloglog = "complementary log-log", log = "log", identity = "outcome")
}


#' A baseline as text
#' @noRd
.baseline_text <- function(b, type) {
  text <- if (inherits(b, "mlumr_distr")) {
    values <- vapply(b$args, function(a) paste(deparse(a), collapse = ""),
                     character(1))
    sprintf("%s(%s)", b$qfun_name,
            paste(sprintf("%s = %s", names(b$args), values), collapse = ", "))
  } else {
    format(b)
  }
  if (type == "link") paste(text, "(link scale)") else text
}


#' The sentence print() adds for a calibrated result
#' @noRd
.print_calibration <- function(x) {
  cal <- attr(x, "calibration")
  if (is.null(cal)) return(invisible())
  s <- cal$summary[cal$summary$quantity == "shift", ]
  probs <- cal$probs
  lo <- min(probs)
  hi <- max(probs)
  q <- function(p) s[[.quantile_names(p)]]
  interval <- if (lo < hi) {
    label <- if (isTRUE(all.equal(lo, 1 - hi))) {
      sprintf("%s%% interval", format(100 * (hi - lo)))
    } else {
      sprintf("%s%% to %s%% quantiles", format(100 * lo), format(100 * hi))
    }
    sprintf(" (%s %s to %s)", label, format(signif(q(lo), 3)),
            format(signif(q(hi), 3)))
  } else {
    ""
  }
  who <- if (cal$unit == "arm") sprintf("arm %s", cal$treatment) else
    sprintf("treatment %s", cal$treatment)
  rest <- if (cal$unit == "arm") "Every other intercept takes" else
    "The other treatments take"
  cat(sprintf(paste0("\nFor %s in this target population, matching the ",
                     "external mean required a median intercept shift of %s ",
                     "on the %s scale%s. %s the same shift.\n"),
              who, format(signif(q(0.5), 3)), cal$scale, interval, rest))
  invisible()
}


#' Print a prediction, with the calibration it carries
#' @noRd
#' @export
print.mlumr_prediction <- function(x, ...) {
  NextMethod()
  .print_rate_row_table(attr(x, "rate_row_weights"), lead = TRUE)
  .print_calibration(x)
  invisible(x)
}
