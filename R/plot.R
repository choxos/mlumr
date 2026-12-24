# Plotting methods for mlumr result objects:
#   plot(marginal_effects(fit))        -> forest of population-standardized effects
#   plot(predict(fit, type = "..."))   -> survival/hazard/cumhaz/loghr curves, etc.
#   plot(conditional_effects(fit, ...)) -> effects by covariate profile
#   plot_prior_posterior(fit)          -> prior-vs-posterior overlay
# Each returns a ggplot object so it composes with further ggplot2 layers.

# Lower/upper credible-interval column names for a summary data frame
# (`.summarize_draw_matrix()` writes qNN columns, e.g. q2.5 / q97.5).
#' @noRd
.ci_cols <- function(df) {
  q <- .quantile_cols(df)
  if (length(q) < 2) {
    return(NULL)
  }
  list(lo = names(q)[which.min(q)], hi = names(q)[which.max(q)])
}

#' The quantile columns of a summary: their percentages, named by column
#'
#' A small probability is written in scientific notation (`q1e-05`), so the
#' text after the `q` is read as a number and not matched to a pattern.
#' @noRd
.quantile_cols <- function(df) {
  qn <- grep("^q[0-9.]", names(df), value = TRUE)
  num <- suppressWarnings(as.numeric(sub("^q", "", qn)))
  stats::setNames(num, qn)[!is.na(num)]
}

# Measures reported as natural ratios (null 1): the two exponentiated
# survival contrasts are included so their reference line is not drawn at 0.
#' @noRd
.ratio_measures <- c("RR", "HR", "TR", "RMSTR", "CHR",
                     "EXP_DELTA_ETA", "EXP_ETA_CONTRAST")

# The additive counterparts (null 0). A label outside both lists is unknown,
# not a difference.
#' @noRd
.difference_measures <- c("RMSTD", "RD", "MD", "SMD", "LINK_EFFECT", "LOR",
                          "LOG_HR", "LOG_TR", "DELTA_ETA", "ETA_CONTRAST")

#' Is this a label whose null the package can state?
#' @noRd
.known_measure <- function(effect) {
  toupper(effect) %in% c(.ratio_measures, .difference_measures)
}

# Null reference line implied by an effect label: 1 for ratio measures, 0 for
# differences and log-scale contrasts. Shared by both forest plots so a measure
# added to `.ratio_measures` is right in every figure at once.
#' @noRd
.null_ref_for <- function(effect) {
  ifelse(toupper(effect) %in% .ratio_measures, 1, 0)
}

# Coverage of the interval actually drawn, read off the quantile columns.
#' @noRd
.ci_label <- function(ci) {
  lo <- as.numeric(sub("^q", "", ci$lo))
  hi <- as.numeric(sub("^q", "", ci$hi))
  sprintf("%g%% credible interval", hi - lo)
}

# Ratio measures belong on a log axis, where reciprocal effects sit at equal
# distances from the null; ggplot2 applies one transform to the whole plot,
# so it is used only when every panel shows a ratio measure.
#' @noRd
.all_ratio_measures <- function(effects, values = NULL) {
  e <- toupper(unique(effects))
  if (!length(e) || !all(e %in% .ratio_measures)) return(FALSE)
  # A log axis needs strictly positive values. A ratio bound that has
  # underflowed to 0 cannot be drawn on one, and ggplot2 would warn and drop it
  # rather than show the interval, so keep the identity axis in that case.
  if (is.null(values)) return(TRUE)
  v <- values[is.finite(values)]
  length(v) > 0L && all(v > 0)
}

# A marginal hazard ratio is an estimand only with its evaluation time, so
# each time has its own panel, named in its label, and no panel mixes times.
#' @noRd
.effect_facet_labels <- function(df) {
  # An ordered effect at a cut or a category: one panel each, its strip one
  # label (the effect and the cut or category).
  index <- .ordered_panel_labels(df)
  if (!is.null(index)) {
    return(ifelse(is.na(index), df$effect, paste0(df$effect, ", ", index)))
  }
  if (is.null(df$at_time)) return(df$effect)
  # Each distinct time keeps its own label, with the fewest digits that
  # tell all the times present apart, so two close times are two panels.
  times <- sort(unique(df$at_time[!is.na(df$at_time)]))
  labels <- if (length(times)) .surv_time_labels(times) else character(0)
  at <- labels[match(df$at_time, times)]
  ifelse(is.na(df$at_time), df$effect, sprintf("%s at t = %s", df$effect, at))
}

#' The cut or category of each row of an ordered result, or `NULL`
#' @noRd
.ordered_panel_labels <- function(df) {
  if (!any(c("cut", "category") %in% names(df))) return(NULL)
  cut <- df$cut %||% rep(NA_character_, nrow(df))
  category <- df$category %||% rep(NA_character_, nrow(df))
  ifelse(is.na(cut), category, cut)
}

#' Forest plot of population-standardized marginal effects
#'
#' Plots the point estimate and credible interval for each effect measure,
#' grouped by target population (index / comparator). The interval's coverage is
#' read from the quantile columns present, so it matches the `probs` the result
#' was summarized with. Panels showing only ratio measures are drawn on a log
#' axis, where reciprocal effects sit at equal distances from the null. The mlumr analogue of
#' `plot(multinma::relative_effects(fit))`.
#'
#' @param x A `marginal_effects()` result.
#' @param ref_line Numeric null-effect reference line. By default 0 for
#'   difference/log measures and 1 for natural ratio measures (RR), drawn per
#'   facet. Pass a single value to override for all panels.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @seealso [marginal_effects()]
#' @importFrom ggplot2 .data
#' @export
#' @examples
#' \dontrun{
#' plot(marginal_effects(fit, effect = "all"))
#' }
plot.mlumr_marginal_effects <- function(x, ref_line = NULL, ...) {
  df <- as.data.frame(x)
  ci <- .ci_cols(df)
  if (!all(c("mean", "effect", "population") %in% names(df))) {
    stop("Unexpected marginal_effects structure; cannot plot.", call. = FALSE)
  }
  # `probs` may name a single quantile, which is a valid summary with no
  # interval to draw. The other plot methods already fall back to points, so
  # rejecting it here made the same request plottable or not depending only on
  # which function produced it.
  if (!is.null(ci)) {
    df$.lo <- df[[ci$lo]]
    df$.hi <- df[[ci$hi]]
  }
  df$population <- factor(df$population, levels = unique(df$population))
  df$.facet <- .effect_facet_labels(df)
  df$.facet <- factor(df$.facet, levels = unique(df$.facet))
  # A fit of several treatments has one row per contrast and population: the
  # contrasts go on the axis and several populations are told apart by color.
  by_contrast <- "contrast" %in% names(df)
  if (by_contrast) {
    df$contrast <- factor(df$contrast, levels = unique(df$contrast))
  }
  colored <- by_contrast && nlevels(df$population) > 1L
  fixed <- if (colored) list() else list(color = "#3B6B9A")
  pos <- if (colored) ggplot2::position_dodge(width = 0.5) else "identity"

  # Per-facet null line: user override, else 1 for ratio measures, 0 otherwise.
  ref_df <- unique(df[, c("effect", ".facet"), drop = FALSE])
  ref_df$ref <- if (!is.null(ref_line)) {
    ref_line[1]
  } else {
    .null_ref_for(ref_df$effect)
  }

  base_aes <- if (colored) {
    ggplot2::aes(x = .data$mean, y = .data$contrast, color = .data$population)
  } else {
    ggplot2::aes(x = .data$mean,
                 y = .data[[if (by_contrast) "contrast" else "population"]])
  }
  p <- ggplot2::ggplot(df, base_aes) +
    ggplot2::geom_vline(
      data = ref_df,
      ggplot2::aes(xintercept = .data$ref),
      linetype = "dashed", color = "gray55"
    )
  if (!is.null(ci)) {
    p <- p + do.call(ggplot2::geom_errorbar, c(list(
      ggplot2::aes(xmin = .data$.lo, xmax = .data$.hi),
      orientation = "y", width = 0.16, position = pos
    ), fixed))
  }
  p <- p +
    do.call(ggplot2::geom_point, c(list(size = 2.6, position = pos), fixed)) +
    ggplot2::facet_wrap(~ .data$.facet, scales = "free_x") +
    ggplot2::labs(x = sprintf("Estimate (%s)",
                              if (is.null(ci)) "point estimate" else .ci_label(ci)),
                  y = NULL,
                  caption = .rmst_caption(x, df$effect)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  if (.all_ratio_measures(df$effect, c(df$mean, df$.lo, df$.hi))) {
    p <- p + ggplot2::scale_x_log10()
  }
  p
}


#' Caption naming the horizon, when the plot shows an effect that has one
#'
#' An RMST value, and a cumulative hazard ratio, is defined only together
#' with its horizon, so a plot that shows one has to name it: two forests
#' drawn to different horizons look comparable and are not.
#'
#' @param x The `mlumr_marginal_effects` object (carries an `rmst_horizon`
#'   attribute for survival fits).
#' @param effects The effect labels on the panel.
#' @return A caption string, or `NULL` when no effect with a horizon is shown.
#' @noRd
.rmst_caption <- function(x, effects) {
  tau <- attr(x, "rmst_horizon")
  if (is.null(tau) || !is.finite(tau)) return(NULL)
  # Every effect that depends on the horizon names it.
  parts <- c(
    if (any(effects %in% c("RMSTD", "RMSTR"))) {
      sprintf("RMST restricted to tau = %.4g", tau)
    },
    if (any(effects == "CHR")) {
      sprintf("cumulative hazard ratio at tau = %.4g", tau)
    }
  )
  if (!length(parts)) return(NULL)
  substr(parts[1L], 1L, 1L) <- toupper(substr(parts[1L], 1L, 1L))
  paste(parts, collapse = "; ")
}

#' Restriction time behind an RMST prediction, if it carries one
#'
#' Predictions integrated to different horizons are different estimands and
#' are refused rather than drawn on one axis.
#'
#' @param x The `mlumr_prediction` object.
#' @param df Its data-frame form.
#' @return A single finite restriction time, or `NULL` when none is recorded.
#' @noRd
.prediction_rmst_horizon <- function(x, df) {
  tau <- if ("horizon" %in% names(df)) df$horizon else attr(x, "rmst_horizon")
  tau <- unique(tau[is.finite(tau)])
  if (length(tau) == 0L) return(NULL)
  if (length(tau) > 1L) {
    stop(sprintf(
      paste0("Cannot plot RMST predictions integrated to different horizons ",
             "(%s). RMST(tau) = integral of S(t) over [0, tau], so values at ",
             "different tau are different estimands and must not share an ",
             "axis. Refit or subset to one horizon."),
      paste(format(sort(tau), digits = 4L), collapse = ", ")
    ), call. = FALSE)
  }
  tau
}

#' Observed Kaplan-Meier layer for survival overlays
#'
#' Returns ggplot2 layers drawing the observed Kaplan-Meier step curves (the
#' index IPD and the reconstructed comparator pseudo-IPD) of a survival
#' `mlumr_data`, colored by treatment so they line up with a survival
#' prediction plot. The mlumr analogue of multinma's `geom_km()`, so a
#' predicted-versus-observed figure is just
#' `plot(predict(fit, type = "survival")) + geom_km(data)`.
#'
#' Under delayed entry a curve starts, at 1, where the arm's first patient
#' enters: what is observed is survival conditional on reaching that time,
#' and a message says so.
#'
#' @param data An `mlumr_data` survival object from [combine_data()].
#' @param treatments Optional character vector of treatment labels to draw. By
#'   default every observed arm is drawn. For two-treatment data this cannot
#'   separate the arms when both carry the same label; use `population`
#'   there. A label that names no observed arm is refused rather than drawn
#'   as nothing.
#' @param population Optional cohort to draw. For two-treatment data
#'   `"Index"` and/or `"Comparator"`, which selects the arm itself rather than
#'   its display name, so `population = "Comparator"` overlays only the
#'   comparator KM on a comparator-population prediction whatever the
#'   treatments are called. For data with more than two treatments or
#'   studies, study labels: the arms observed in those studies. Only the
#'   selected cohorts are examined: a left- or interval-censored observation
#'   in a cohort that is not drawn does not stop the plot, and one in a
#'   cohort that is drawn refuses it.
#' @param marks Logical; draw censoring marks (default `TRUE`).
#' @param linewidth Step line width (default `0.4`).
#' @param ... Passed to [ggplot2::geom_step()].
#' @return A list of ggplot2 layers (a step layer, plus a censoring-mark layer
#'   when `marks = TRUE`) to add to a plot with `+`. The layers carry the
#'   population each observed arm was measured in, so on a plot faceted by
#'   population each curve appears only in its own panel. A plot standardized to
#'   a `newdata` target therefore shows no observed curve, which is correct:
#'   no arm was observed in that population.
#'
#'   For data with more than two treatments or studies there is one curve per
#'   study arm: a patient-level arm from its patients, an aggregate arm from
#'   its reconstructed patients, with delayed entry as for two treatments. Each
#'   curve's population is its study, as [predict.mlumr_fit()] names a study
#'   population. Curves are colored by treatment and, when a treatment has
#'   arms in several studies, given a line type per study by the convention
#'   of [plot.mlumr_prediction()] (the studies in sorted order) with a legend,
#'   so each observed curve lies under its predicted curve in the same color
#'   and line type.
#' @seealso [plot.mlumr_prediction()]
#' @export
#' @examples
#' \dontrun{
#' plot(predict(fit, type = "survival")) + geom_km(dat)
#' plot(predict(fit, type = "survival")) + geom_km(dat, population = "Comparator")
#' }
geom_km <- function(data, treatments = NULL, population = NULL, marks = TRUE,
                    linewidth = 0.4, ...) {
  .refuse_imputed(data, "geom_km")
  .validate_km_data(data)
  if (.is_network_data(data)) {
    return(.geom_km_network(data, treatments, population, marks, linewidth,
                            ...))
  }
  # The cohorts are chosen before anything is examined. `population` selects
  # the cohort itself, which `treatments` cannot when both arms share a label.
  selected <- if (is.null(population)) {
    c("Index", "Comparator")
  } else if (is.character(population) && length(population) &&
               all(population %in% c("Index", "Comparator"))) {
    unique(population)
  } else {
    stop("`population` must be \"Index\", \"Comparator\", or both.",
         call. = FALSE)
  }
  if (!is.null(treatments)) {
    labels <- stats::setNames(.treatment_labels(data),
                              c("Index", "Comparator"))
    if (identical(labels[["Index"]], labels[["Comparator"]]) &&
          is.null(population)) {
      warning("Both arms are labelled '", labels[["Index"]],
              "', so `treatments` cannot tell them apart and selects both. ",
              "Use `population = \"Index\"` or `population = \"Comparator\"`.",
              call. = FALSE)
    }
    unknown <- setdiff(treatments, labels)
    if (length(unknown)) {
      stop("`treatments` names an arm that was not observed: ",
           paste0("'", unknown, "'", collapse = ", "), ". The observed arms ",
           "are labelled ", paste0("'", unique(labels), "'", collapse = " and "),
           ".", call. = FALSE)
    }
    selected <- selected[labels[selected] %in% treatments]
    if (!length(selected)) {
      stop("`population` and `treatments` select no arm in common: the ",
           paste(population, collapse = " and "), " cohort",
           if (length(population) > 1L) "s are" else " is", " labelled ",
           paste0("'", unique(labels[population]), "'", collapse = " and "),
           ".", call. = FALSE)
    }
  }
  km <- .km_observed(data, selected)
  # Group on the population: two arms with one label would otherwise be one
  # ggplot2 group and geom_step() would join their points into one curve.
  layers <- list(
    ggplot2::geom_step(
      data = km$steps,
      ggplot2::aes(x = .data$time, y = .data$surv, color = .data$treatment,
                   group = .data$population),
      inherit.aes = FALSE, linewidth = linewidth, ...
    )
  )
  if (isTRUE(marks) && nrow(km$censor) > 0L) {
    layers <- c(layers, list(
      ggplot2::geom_point(
        data = km$censor,
        ggplot2::aes(x = .data$time, y = .data$surv, color = .data$treatment,
                     group = .data$population),
        inherit.aes = FALSE, shape = 3, size = 1.6, show.legend = FALSE
      )
    ))
  }
  layers
}

#' Kaplan-Meier steps and censoring marks of one cohort
#'
#' Counting-process `Surv()` under delayed entry. The label columns of the
#' cohort (`treatment`, `population`, and for data of the second shape
#' `study`) are kept on every row.
#' @param o A data frame with `entry`, `time`, `status` and label columns.
#' @noRd
.km_fit_cohort <- function(o) {
  sf <- if (any(o$entry > 0)) {
    survival::survfit(survival::Surv(entry, time, status) ~ 1, data = o)
  } else {
    survival::survfit(survival::Surv(time, status) ~ 1, data = o)
  }
  labels <- setdiff(names(o), c("entry", "time", "status"))
  steps <- data.frame(time = sf$time, surv = sf$surv)
  for (l in labels) steps[[l]] <- o[[l]][[1L]]
  # Censoring marks are read off the fitted rows, before the start is added.
  cens <- if (!is.null(sf$n.censor)) {
    steps[sf$n.censor > 0, , drop = FALSE]
  } else {
    steps[0, , drop = FALSE]
  }
  # The curve starts at 1 where patients are first at risk: at time zero, or
  # under delayed entry at the first entry, to which it is conditional.
  start <- steps[1L, , drop = FALSE]
  start$time <- max(min(o$entry), 0)
  start$surv <- 1
  if (start$time > 0) {
    message("The observed curve of ", o$treatment[[1L]], " (",
            o$population[[1L]], ") has patients first at risk at ",
            format(start$time, digits = 4), " and starts there: it is ",
            "conditional on survival to that time.")
  }
  list(steps = rbind(start, steps), censor = cens)
}

#' geom_km() for data of the second shape
#'
#' One Kaplan-Meier curve per study arm, in the population of its study,
#' colored by treatment, with a line type per study when a treatment has
#' arms in several studies, as `plot.mlumr_prediction()` draws the arms.
#' @noRd
.geom_km_network <- function(data, treatments, population, marks, linewidth,
                             ...) {
  cohort <- function(df) {
    data.frame(entry = df[[".delay_time"]] %||% rep(0, nrow(df)),
               time = df[[".time"]], status = df[[".status"]],
               treatment = as.character(df[[".trt"]][[1L]]),
               study = as.character(df[[".study"]][[1L]]),
               population = as.character(df[[".study"]][[1L]]),
               stringsAsFactors = FALSE)
  }
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  frames <- c(
    if (!is.null(ipd) && nrow(ipd)) {
      lapply(split(ipd, ipd[[".arm"]], drop = TRUE), cohort)
    },
    if (!is.null(pseudo) && nrow(pseudo)) {
      lapply(split(pseudo, pseudo[[".arm"]], drop = TRUE), cohort)
    }
  )
  arm_study <- vapply(frames, function(f) f$study[[1L]], character(1))
  arm_trt <- vapply(frames, function(f) f$treatment[[1L]], character(1))
  # Line types follow every arm of the data, whatever is selected, so a
  # study keeps its line type in every plot of the data.
  by_study <- any(tapply(arm_study, arm_trt,
                         function(s) length(unique(s))) > 1L)
  studies <- sort(unique(arm_study))
  keep <- rep(TRUE, length(frames))
  if (!is.null(population)) {
    unknown <- setdiff(population, data$studies$study)
    if (!is.character(population) || !length(population) || length(unknown)) {
      stop("For data with more than two treatments or studies, `population` ",
           "names the studies whose arms are drawn: ",
           paste0("'", data$studies$study, "'", collapse = ", "), ".",
           call. = FALSE)
    }
    keep <- keep & arm_study %in% population
  }
  if (!is.null(treatments)) {
    unknown <- setdiff(treatments, arm_trt[keep])
    if (length(unknown)) {
      stop("`treatments` names an arm that was not observed",
           if (!is.null(population)) " in the selected studies", ": ",
           paste0("'", unknown, "'", collapse = ", "), ". The observed arms ",
           "are of ", paste0("'", unique(arm_trt[keep]), "'",
                             collapse = ", "), ".", call. = FALSE)
    }
    keep <- keep & arm_trt %in% treatments
  }
  frames <- frames[keep]
  # A right-censored Kaplan-Meier curve cannot represent status 2 or 3.
  unsupported <- vapply(frames, function(o) any(o$status %in% c(2L, 3L)),
                        logical(1))
  if (any(unsupported)) {
    arms <- sprintf("%s (%s)", arm_study[keep][unsupported],
                    arm_trt[keep][unsupported])
    stop("`geom_km()` draws a right-censored Kaplan-Meier curve and cannot ",
         "represent left- or interval-censored observations (internal status ",
         "2 or 3), which the arm", if (length(arms) > 1L) "s ", " ",
         paste(arms, collapse = " and "), if (length(arms) > 1L) " have" else
           " has",
         ". Select arms without them with `population` or `treatments`, or ",
         "use an interval-censored estimator.", call. = FALSE)
  }
  fits <- lapply(frames, .km_fit_cohort)
  steps <- do.call(rbind, lapply(fits, `[[`, "steps"))
  cens <- do.call(rbind, lapply(fits, `[[`, "censor"))
  steps <- steps[order(steps$study, steps$treatment, steps$time), ,
                 drop = FALSE]
  rownames(steps) <- NULL
  rownames(cens) <- NULL
  key <- function(d) paste(d$treatment, d$study, d$population, sep = "\r")
  steps[[".series"]] <- key(steps)
  cens[[".series"]] <- key(cens)
  steps[[".line"]] <- steps$study
  cens[[".line"]] <- cens$study
  step_aes <- if (by_study) {
    ggplot2::aes(x = .data$time, y = .data$surv, color = .data$treatment,
                 group = .data$.series, linetype = .data$.line)
  } else {
    ggplot2::aes(x = .data$time, y = .data$surv, color = .data$treatment,
                 group = .data$.series)
  }
  layers <- list(
    ggplot2::geom_step(data = steps, step_aes, inherit.aes = FALSE,
                       linewidth = linewidth, ...)
  )
  if (isTRUE(marks) && nrow(cens) > 0L) {
    layers <- c(layers, list(
      ggplot2::geom_point(
        data = cens,
        ggplot2::aes(x = .data$time, y = .data$surv, color = .data$treatment,
                     group = .data$.series),
        inherit.aes = FALSE, shape = 3, size = 1.6, show.legend = FALSE
      )
    ))
  }
  if (by_study) {
    layers <- c(layers, list(ggplot2::labs(linetype = "Study")))
    # ggplot2's palette has 13 line types; past it every study gets one.
    if (length(studies) > 13L) {
      layers <- c(layers, list(ggplot2::scale_linetype_manual(
        values = stats::setNames(.study_linetypes(length(studies)), studies),
        breaks = studies
      )))
    }
  }
  layers
}

#' Refuse anything but a survival `mlumr_data` for `geom_km()`
#' @noRd
.validate_km_data <- function(data) {
  if (!inherits(data, "mlumr_data") || (data$family %||% "") != "survival") {
    stop("`geom_km()` requires a survival `mlumr_data` object from combine_data().",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Observed Kaplan-Meier step + censoring data for a survival mlumr_data
#'
#' Each selected cohort is fitted on its own, so a single cohort is a single
#' curve and nothing depends on the `strata` a multi-curve fit carries, and
#' the two cohorts stay apart when their treatment labels coincide.
#' @param data A survival `mlumr_data`.
#' @param population The cohorts to fit, `"Index"` and/or `"Comparator"`.
#' @noRd
.km_observed <- function(data, population = c("Index", "Comparator")) {
  .validate_km_data(data)
  cohort <- function(df, treatment, label) {
    entry <- df[[".delay_time"]] %||% rep(0, nrow(df))
    data.frame(entry = entry, time = df[[".time"]], status = df[[".status"]],
               treatment = as.character(treatment), population = label)
  }
  frames <- list(
    Index = cohort(data$ipd$data, .treatment_labels(data)[1], "Index"),
    Comparator = cohort(data$agd$pseudo_ipd, .treatment_labels(data)[2],
                        "Comparator")
  )[population]
  # A right-censored Kaplan-Meier curve cannot represent status 2 or 3.
  unsupported <- names(frames)[vapply(frames, function(o) {
    any(o$status %in% c(2L, 3L))
  }, logical(1L))]
  if (length(unsupported)) {
    stop("`geom_km()` draws a right-censored Kaplan-Meier curve and cannot ",
         "represent left- or interval-censored observations (internal status ",
         "2 or 3), which the ", paste(unsupported, collapse = " and "),
         " cohort", if (length(unsupported) > 1L) "s have" else " has",
         ". Select a cohort without them with `population`, or use an ",
         "interval-censored estimator.", call. = FALSE)
  }
  # Counting-process Surv() under delayed entry. One fit per population, not
  # per treatment label, and the population column is kept on every row so a
  # faceted plot draws each curve in its own panel.
  fits <- lapply(frames, .km_fit_cohort)
  steps <- do.call(rbind, lapply(fits, `[[`, "steps"))
  cens <- do.call(rbind, lapply(fits, `[[`, "censor"))
  rownames(cens) <- NULL
  steps <- steps[order(steps$treatment, steps$time), , drop = FALSE]
  rownames(steps) <- NULL
  list(steps = steps, censor = cens)
}

#' Line types for `n` studies, in order
#'
#' The 13 line types of ggplot2's palette, then two-segment and four-segment
#' dash patterns of hexadecimal lengths, so that any number of studies has
#' a line type of its own.
#' @noRd
.study_linetypes <- function(n) {
  base <- c("solid", "22", "42", "44", "13", "1343", "73", "2262",
            "12223242", "F282", "F4448444", "224282F2", "F1")
  if (n <= length(base)) return(base[seq_len(n)])
  digits <- c(as.character(1:9), LETTERS[1:6])
  two <- as.vector(outer(digits, digits, paste0))
  four <- as.vector(outer(two, two, paste0))
  unique(c(base, two, four))[seq_len(n)]
}

#' Refuse a prediction frame whose two arms cannot be told apart
#'
#' Colour and fill are keyed on `treatment`, so two arms with one label fall
#' into one ggplot2 group and the line joins two different predictions.
#' @noRd
.reject_ambiguous_series <- function(x) {
  df <- as.data.frame(x)
  key <- c("treatment", "study", "population", "time", "cut", "category")
  key <- intersect(key, names(df))
  if (!all(c("treatment", "population") %in% key)) return(invisible())
  # Repeated requests draw the same point twice and are not an ambiguity;
  # a key that still repeats after collapsing is two values under one label.
  drawn <- unique(df[, setdiff(names(df), "requested_time"), drop = FALSE])
  # `anyDuplicated()` gives the row where the key first repeats.
  clash <- anyDuplicated(drawn[, key, drop = FALSE])
  if (clash) {
    stop("This prediction has two series per population that share the ",
         "treatment label '", drawn$treatment[clash], "', so they cannot be drawn ",
         "as separate curves. Give the two arms distinct treatment names in ",
         "set_ipd() / set_agd_surv() and refit.", call. = FALSE)
  }
  invisible()
}

#' Plot absolute predictions from a fitted ML-UMR model
#'
#' Dispatches on the prediction `type`: time-indexed types
#' (`"survival"`, `"hazard"`, `"cumhaz"`, `"loghr"`) are drawn as curves with
#' credible bands at the coverage the result was summarized with; scalar types
#' (`"rmst"`, `"median"`, `"response"`) as
#' point-intervals. The mlumr analogue of `plot(predict(multinma_fit))`.
#'
#' Curves are colored by treatment, with one curve per study arm: when a
#' treatment has several arms in one population (data with more than two
#' treatments or studies, a treatment given in several studies, read by
#' study), its arms are drawn as separate curves with a line type per study.
#'
#' @param x A `predict()` result (an `mlumr_prediction`).
#' @param ref_line Optional numeric null-reference line(s). Drawn as horizontal
#'   line(s) for curve types and vertical line(s) for scalar types, mirroring the
#'   `plot(predict(fit), ref_line = c(0, 1))` idiom (e.g. probability bounds for
#'   `type = "response"`). The log-hazard-ratio curve defaults to `ref_line = 0`.
#' @param ... Unused.
#' @return A `ggplot` object (compose further layers, e.g. a KM overlay, with `+`).
#' @seealso [predict.mlumr_fit()], [geom_km()]
#' @export
#' @examples
#' \dontrun{
#' # A fit of two-treatment survival data `dat`
#' plot(predict(fit, type = "survival")) + geom_km(dat)
#' plot(predict(fit, type = "loghr"))
#'
#' # A fit of binary data
#' plot(predict(fit_binary, type = "response"), ref_line = c(0, 1))
#' }
plot.mlumr_prediction <- function(x, ref_line = NULL, ...) {
  .reject_ambiguous_series(x)
  df <- as.data.frame(x)
  ptype <- attr(x, "ptype") %||% "response"
  ci <- .ci_cols(df)
  has_time <- "time" %in% names(df)
  has_trt <- "treatment" %in% names(df)
  has_pop <- "population" %in% names(df)
  # One discrete group per label: a numeric label would map to a continuous
  # scale and join the arms into one line.
  if (has_trt) df$treatment <- as.character(df$treatment)
  if (!is.null(ci)) {
    df$.lo <- df[[ci$lo]]
    df$.hi <- df[[ci$hi]]
  }

  if (has_time && ptype %in% c("survival", "hazard", "cumhaz", "loghr")) {
    ylab <- switch(ptype,
      survival = "Survival probability",
      hazard = "Marginal hazard",
      cumhaz = "Cumulative hazard",
      loghr = "Marginal log hazard ratio"
    )
    # One curve per series: the arms of a treatment given in several studies
    # are separate curves, so group on every label column, not on color.
    lab_cols <- intersect(c("treatment", "study", "study_effect", "population"),
                          names(df))
    df[[".series"]] <- do.call(paste, c(lapply(df[lab_cols], as.character),
                                        sep = "\r"))
    aes_base <- if (has_trt) {
      ggplot2::aes(
        x = .data$time, y = .data$mean, group = .data$.series,
        color = .data$treatment, fill = .data$treatment
      )
    } else {
      ggplot2::aes(x = .data$time, y = .data$mean, group = .data$.series)
    }
    # A line type per study only where a treatment has several arms in one
    # panel; otherwise the plot looks as before.
    by_study <- has_trt && "study" %in% names(df) && any(
      tapply(as.character(df$study),
             paste(df$population, df$treatment, sep = "\r"),
             function(s) length(unique(s))) > 1L
    )
    if (by_study) df[[".line"]] <- ifelse(is.na(df$study), "none", df$study)
    p <- ggplot2::ggplot(df, aes_base)
    if (!is.null(ci)) {
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$.lo, ymax = .data$.hi),
        alpha = 0.18, color = NA
      )
    }
    p <- p + if (by_study) {
      ggplot2::geom_line(ggplot2::aes(linetype = .data$.line), linewidth = 0.7)
    } else {
      ggplot2::geom_line(linewidth = 0.7)
    }
    if (by_study) {
      # A line type for every study, in the order of the rows: the default
      # palette runs out, and a study without one has its curve dropped.
      # Sorted, as geom_km() and ggplot2's own palette order them, so an
      # observed curve takes its predicted curve's line type.
      studies <- sort(unique(df[[".line"]]))
      p <- p + ggplot2::scale_linetype_manual(
        values = stats::setNames(.study_linetypes(length(studies)), studies),
        breaks = studies
      )
      if (length(studies) > 12L) {
        # Every curve is still drawn, but a legend of so many dash patterns
        # cannot be read.
        # The caption carries what the legend carried: which study each
        # line type belongs to, by their order.
        text <- sprintf(paste0(
          "The arms of a treatment are drawn with a line type per study; ",
          "with %d studies the legend is left out. The line types follow ",
          "the studies in this order: %s. Predict fewer studies or one ",
          "population at a time to read them."
        ), length(studies), paste(studies, collapse = ", "))
        p <- p + ggplot2::guides(linetype = "none") +
          ggplot2::labs(caption = paste(strwrap(text, 100L),
                                        collapse = "\n"))
      }
    }
    if (ptype == "survival") {
      p <- p + ggplot2::coord_cartesian(ylim = c(0, 1))
    }
    # Default 0 for the log hazard ratio, else whatever the caller passed.
    rl <- if (is.null(ref_line) && ptype == "loghr") 0 else ref_line
    if (!is.null(rl)) {
      p <- p + ggplot2::geom_hline(
        yintercept = rl, linetype = "dashed",
        color = "gray55"
      )
    }
    if (has_pop) p <- p + ggplot2::facet_wrap(~ .data$population)
    if (by_study) p <- p + ggplot2::labs(linetype = "Study")
    p <- p + ggplot2::labs(x = "Time", y = ylab, color = NULL, fill = NULL) +
      ggplot2::theme_minimal(base_size = 11) +
      # The studies above the treatments: side by side the two legends are
      # wider than the figure, which cuts the treatments off.
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                     legend.spacing.y = ggplot2::unit(0, "pt"))
    return(p)
  }

  # Scalar predictions: point-interval by treatment, populations dodged. A
  # fit of several treatments has one row per arm, labeled with its study.
  yvar <- if (has_trt) "treatment" else names(df)[1]
  if ("study" %in% names(df)) {
    df[[".arm"]] <- ifelse(is.na(df$study), df$treatment,
                      sprintf("%s (%s)", df$study, df$treatment))
    df[[".arm"]] <- factor(df[[".arm"]], levels = unique(df[[".arm"]]))
    yvar <- ".arm"
  }
  panel <- .ordered_panel_labels(df)
  if (!is.null(panel)) df$.panel <- factor(panel, levels = unique(panel))
  xlab <- switch(ptype,
    response = "Predicted response",
    rmst = "Restricted mean survival time",
    median = "Median survival",
    ptype
  )
  # The labels of an ordered prediction, decided by its own family.
  if (identical(attr(x, "family"), "ordered")) {
    xlab <- switch(ptype,
      response = "Category probability",
      cumulative = "Probability of at least the category",
      link = "Link of the probability of at least the category",
      score = "Mean score",
      xlab
    )
  }
  # Name tau on the plot itself.
  cap <- NULL
  if (identical(ptype, "rmst")) {
    tau <- .prediction_rmst_horizon(x, df)
    if (!is.null(tau)) {
      cap <- sprintf("RMST restricted to tau = %.4g", tau)
      xlab <- sprintf("Restricted mean survival time (tau = %.4g)", tau)
    }
  }
  # A median summary is conditional on the median being reached; say so.
  if (identical(ptype, "median") && !is.null(df$p_not_reached) &&
        any(df$p_not_reached > 0, na.rm = TRUE)) {
    worst <- max(df$p_not_reached, na.rm = TRUE)
    cap <- sprintf(paste0("Conditional on the median being reached on the ",
                          "prediction grid; up to %.0f%% of draws never reach ",
                          "it and are excluded."), 100 * worst)
    xlab <- paste0(xlab, " (conditional)")
  }
  dodge <- ggplot2::position_dodge(width = 0.5)
  base_aes <- if (has_pop) {
    ggplot2::aes(x = .data$mean, y = .data[[yvar]], color = .data$population)
  } else {
    ggplot2::aes(x = .data$mean, y = .data[[yvar]])
  }
  p <- ggplot2::ggplot(df, base_aes)
  if (!is.null(ref_line)) {
    p <- p + ggplot2::geom_vline(
      xintercept = ref_line, linetype = "dashed",
      color = "gray55"
    )
  }
  ci_aes <- ggplot2::aes(xmin = .data$.lo, xmax = .data$.hi)
  if (has_pop) {
    if (!is.null(ci)) {
      p <- p + ggplot2::geom_errorbar(ci_aes, orientation = "y", width = 0.16,
                                      position = dodge)
    }
    p <- p + ggplot2::geom_point(size = 2.6, position = dodge)
  } else {
    if (!is.null(ci)) {
      p <- p + ggplot2::geom_errorbar(ci_aes, orientation = "y", width = 0.16,
                                      color = "#3B6B9A")
    }
    p <- p + ggplot2::geom_point(size = 2.6, color = "#3B6B9A")
  }
  p <- p + ggplot2::labs(x = xlab, y = NULL, color = NULL, caption = cap) +
    ggplot2::theme_minimal(base_size = 11)
  if (has_pop) p <- p + ggplot2::theme(legend.position = "bottom")
  if (!is.null(panel)) p <- p + ggplot2::facet_wrap(~ .data$.panel)
  p
}

#' Plot covariate-conditional treatment effects
#'
#' Point-interval of the conditional effect at each covariate profile. For a
#' fit to data with more than two treatments or studies the contrasts are on
#' the axis, one panel per effect, and several profiles are told apart by
#' color.
#'
#' @param x A `conditional_effects()` result.
#' @param ref_line Numeric null-effect reference line. By default it is chosen
#'   per facet from the effect label: 1 for the natural-ratio measures (RR, HR,
#'   TR, and the exponentiated contrast reported when the study baselines
#'   differ) and 0 for the additive ones (RD, MD, LINK_EFFECT). Pass a single
#'   value to override for all panels.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @seealso [conditional_effects()]
#' @export
plot.mlumr_conditional_effects <- function(x, ref_line = NULL, ...) {
  df <- as.data.frame(x)
  ci <- .ci_cols(df)
  yvar <- if ("profile" %in% names(df)) "profile" else names(df)[1]
  # A fit of several treatments has one row per contrast and profile: the
  # contrasts go on the axis and several profiles are told apart by color.
  by_contrast <- "contrast" %in% names(df)
  colored <- by_contrast && length(unique(df[[yvar]])) > 1L
  df[[yvar]] <- factor(df[[yvar]], levels = unique(df[[yvar]]))
  if (by_contrast) {
    df$contrast <- factor(df$contrast, levels = unique(df$contrast))
    yvar <- "contrast"
  }
  fixed <- if (colored) list() else list(color = "#3B6B9A")
  pos <- if (colored) ggplot2::position_dodge(width = 0.5) else "identity"
  # Per-facet null line. A hazard ratio at each evaluation time has a panel
  # of its own, as in the marginal forest.
  has_effect <- "effect" %in% names(df)
  if (has_effect) {
    df[[".facet"]] <- .effect_facet_labels(df)
    df[[".facet"]] <- factor(df[[".facet"]], levels = unique(df[[".facet"]]))
  }
  ref_df <- if (has_effect) {
    unique(data.frame(effect = df$effect, .facet = df[[".facet"]],
                      stringsAsFactors = FALSE))
  } else {
    data.frame(effect = NA_character_, stringsAsFactors = FALSE)
  }
  ref_df$ref <- if (!is.null(ref_line)) {
    ref_line[1]
  } else if (has_effect) {
    .null_ref_for(ref_df$effect)
  } else {
    0
  }
  base_aes <- if (colored) {
    ggplot2::aes(x = .data$mean, y = .data[[yvar]], color = .data$profile)
  } else {
    ggplot2::aes(x = .data$mean, y = .data[[yvar]])
  }
  p <- ggplot2::ggplot(df, base_aes)
  p <- p + if (has_effect) {
    ggplot2::geom_vline(data = ref_df, ggplot2::aes(xintercept = .data$ref),
                        linetype = "dashed", color = "gray55")
  } else {
    ggplot2::geom_vline(xintercept = ref_df$ref[1], linetype = "dashed",
                        color = "gray55")
  }
  if (!is.null(ci)) {
    # Mapped to the quantile columns directly: ggplot() has captured `df`.
    p <- p + do.call(ggplot2::geom_errorbar, c(list(
      ggplot2::aes(xmin = .data[[ci$lo]], xmax = .data[[ci$hi]]),
      orientation = "y", width = 0.16, position = pos
    ), fixed))
  }
  # The strip is kept for one panel too: it is where the effect and its
  # evaluation time are named, as in the marginal forest.
  if (has_effect) {
    p <- p + ggplot2::facet_wrap(~ .data$.facet, scales = "free_x")
  }
  p <- p + do.call(ggplot2::geom_point, c(list(size = 2.6, position = pos),
                                          fixed)) +
    ggplot2::labs(x = sprintf("Conditional effect (%s)",
                              if (is.null(ci)) "point estimate" else .ci_label(ci)),
                  y = if (by_contrast) NULL else "Covariate profile",
                  caption = if (has_effect) .rmst_caption(x, df$effect)) +
    ggplot2::theme_minimal(base_size = 11)
  if (colored) {
    p <- p + ggplot2::labs(color = "Covariate profile") +
      ggplot2::theme(legend.position = "bottom")
  }
  # Same log-axis rule as the marginal forest.
  ci_vals <- if (is.null(ci)) NULL else c(df[[ci$lo]], df[[ci$hi]])
  if (has_effect && .all_ratio_measures(df$effect, c(df$mean, ci_vals))) {
    p <- p + ggplot2::scale_x_log10()
  }
  p
}

#' Prior a fitted parameter was actually given
#'
#' Each parameter is mapped to the prior the fit records for it, with the
#' Stan `<lower=0>` constraint carried along for the truncated density. For
#' a fit to data with more than two treatments or studies these are the
#' priors prior_summary() prints: `mu[a]` takes the intercept prior under
#' study and treatment intercepts; under hierarchical intercepts `mu_0` takes
#' it, `d_trt` the treatment difference prior and `tau` the between-study SD
#' prior, `z_mu[a]` the standard normal, and `mu[a]`, being `mu_0 + d_trt +
#' tau * z_mu[a]`, has none of its own. `beta[g, c]` takes the coefficient prior of covariate `c`.
#'
#' @param object An `mlumr_fit`.
#' @param par One draw column name.
#' @return A list with `prior` (a prior specification) and `lower` (the support
#'   bound), or `NULL` when the fit records no prior for that parameter.
#' @noRd
.parameter_prior <- function(object, par) {
  priors <- object$priors %||% list()
  base <- sub("\\[[0-9,]+\\]$", "", par)
  # The last index: the covariate of `beta[g,c]`.
  idx <- suppressWarnings(as.integer(sub("^.*[,[]([0-9]+)\\]$", "\\1", par)))
  hierarchical <- isTRUE((object$layout %||% list())$hierarchical)
  # The priors the model used, which for a normal fit can be a default
  # rescaled to the outcome.
  intercept <- c("mu_index", "mu_comparator",
                 if (.is_network_data(object$data)) {
                   if (hierarchical) "mu_0" else "mu"
                 })
  if (base %in% intercept) {
    return(list(prior = priors$intercept_resolved %||% priors$intercept,
                lower = -Inf))
  }
  if (hierarchical && base == "d_trt") {
    return(list(prior = priors$trt_resolved %||% priors$trt, lower = -Inf))
  }
  if (hierarchical && base == "tau") {
    return(list(prior = priors$het, lower = 0))
  }
  # The standardized residual of each study intercept: the program's own
  # std_normal().
  if (hierarchical && base == "z_mu") {
    return(list(prior = list(distribution = "normal", mean = 0, sd = 1),
                lower = -Inf))
  }
  # Stan declares these <lower=0>, which truncates rather than folds.
  if (base == "sigma") {
    return(list(prior = priors$sigma_resolved %||% priors$sigma, lower = 0))
  }
  if (base %in% c("aux_val", "aux_val_cmp", "inv_sqrt_phi")) {
    return(list(prior = priors[["aux"]], lower = 0))
  }
  # The gaps between the cut points of an ordered fit, when independent; the
  # anchored conditional Dirichlet is a joint prior of a set's gaps.
  if (base == "cut_gap") {
    return(list(prior = priors$gap_resolved$prior, lower = 0))
  }
  # The second generalized-gamma shape has its own prior.
  if (base %in% c("aux2_val", "aux2_val_cmp")) {
    return(list(prior = priors[["aux2"]], lower = 0))
  }
  if (base == "sigma_smooth") return(list(prior = priors$smooth, lower = 0))
  res <- if (base %in% c("beta", "beta_index")) {
    priors$beta_resolved
  } else if (base == "beta_comparator") {
    # The relaxed models give the comparator coefficients `beta`'s prior
    # unless a comparator-specific one was resolved.
    priors$beta_comparator_resolved %||% priors$beta_resolved
  } else {
    NULL
  }
  if (!is.null(res) && !is.na(idx) && idx >= 1L && idx <= length(res$mean)) {
    # Post-autoscaling: the prior the sampler saw.
    return(list(
      prior = list(distribution = names(.prior_dist_codes)[res$dist + 1L],
                   mean = res$mean[idx], sd = res$sd[idx], df = res$df),
      lower = -Inf
    ))
  }
  NULL
}

#' Density function of a prior specification, truncated at `lower`
#' @noRd
.prior_density_fun <- function(pr, lower = -Inf) {
  if (is.null(pr)) return(NULL)
  dist <- pr$distribution %||% "normal"
  m <- pr$mean %||% 0
  sd <- pr$sd %||% 10
  df <- pr$df
  base <- switch(
    dist,
    normal = function(z) stats::dnorm(z, mean = m, sd = sd),
    student_t = function(z) stats::dt((z - m) / sd, df = df) / sd,
    cauchy = function(z) stats::dcauchy(z, location = m, scale = sd),
    exponential = function(z) stats::dexp(z, rate = pr$rate %||% (1 / sd)),
    lognormal = function(z) stats::dlnorm(z, m, sd),
    log_student_t = function(z) {
      ifelse(z > 0, stats::dt((log(pmax(z, 0)) - m) / sd, df = df) / (sd * z), 0)
    },
    NULL
  )
  if (is.null(base)) return(NULL)
  if (!is.finite(lower) ||
        dist %in% c("exponential", "lognormal", "log_student_t")) {
    return(base)
  }
  # A <lower=0> declaration truncates and renormalizes the prior.
  mass <- switch(
    dist,
    normal = stats::pnorm(lower, mean = m, sd = sd, lower.tail = FALSE),
    student_t = stats::pt((lower - m) / sd, df = df, lower.tail = FALSE),
    cauchy = stats::pcauchy(lower, location = m, scale = sd, lower.tail = FALSE),
    1
  )
  if (!is.finite(mass) || mass <= 0) return(NULL)
  function(z) ifelse(z < lower, 0, base(z) / mass)
}

#' Central mass of a prior, for choosing a plotting window
#'
#' Returns the interval holding the prior's central 99%, truncated at `lower`
#' when the parameter is constrained. `NA`-free and finite: a Cauchy has no
#' variance but its quantiles exist, and an unrecognized prior returns an empty
#' range so the caller keeps the posterior window.
#' @noRd
.prior_quantile_range <- function(pr, lower = -Inf) {
  if (is.null(pr)) return(c(Inf, -Inf))
  dist <- pr$distribution %||% "normal"
  m <- pr$mean %||% 0
  sd <- pr$sd %||% 10
  df <- pr$df
  rate <- pr$rate %||% (1 / sd)
  qfun <- switch(
    dist,
    normal = function(pp) stats::qnorm(pp, mean = m, sd = sd),
    student_t = function(pp) m + sd * stats::qt(pp, df = df),
    cauchy = function(pp) stats::qcauchy(pp, location = m, scale = sd),
    exponential = function(pp) stats::qexp(pp, rate = rate),
    lognormal = function(pp) stats::qlnorm(pp, m, sd),
    log_student_t = function(pp) exp(m + sd * stats::qt(pp, df = df)),
    NULL
  )
  pfun <- switch(
    dist,
    normal = function(x) stats::pnorm(x, mean = m, sd = sd),
    student_t = function(x) stats::pt((x - m) / sd, df = df),
    cauchy = function(x) stats::pcauchy(x, location = m, scale = sd),
    exponential = function(x) stats::pexp(x, rate = rate),
    lognormal = function(x) stats::plnorm(x, m, sd),
    log_student_t = function(x) stats::pt((log(x) - m) / sd, df = df),
    NULL
  )
  if (is.null(qfun) || is.null(pfun)) return(c(Inf, -Inf))
  p <- c(0.005, 0.995)
  if (is.finite(lower)) {
    # Quantiles of the truncated prior, which is the density drawn.
    f_lo <- pfun(lower)
    if (!is.finite(f_lo) || f_lo >= 1) return(c(lower, lower))
    p <- f_lo + p * (1 - f_lo)
  }
  q <- qfun(p)
  if (any(!is.finite(q))) return(c(Inf, -Inf))
  if (is.finite(lower)) q[1] <- max(q[1], lower)
  sort(q)
}

#' The parameters plot_prior_posterior() draws by default
#'
#' The intercepts: `mu_index` and `mu_comparator` for two-treatment data; for
#' data with more than two treatments or studies every `mu[a]`, or under
#' hierarchical intercepts `mu_0`, every `d_trt` and `tau`.
#' @noRd
.default_prior_pars <- function(object) {
  if (!.is_network_data(object$data)) return(c("mu_index", "mu_comparator"))
  layout <- object$layout
  if (!isTRUE(layout$hierarchical)) {
    return(sprintf("mu[%d]", seq_len(layout$n_mu)))
  }
  c("mu_0[1]", sprintf("d_trt[%d]", seq_len(nrow(object$data$treatments) - 1L)),
    "tau[1]")
}

#' Prior-versus-posterior overlay
#'
#' Plots the posterior density of the named parameters with their prior density
#' overlaid, reading the prior from the fit. The mlumr analogue of
#' `multinma::plot_prior_posterior()`. Intended for parameters with a known,
#' un-autoscaled prior (the treatment intercepts `mu_index` / `mu_comparator`
#' under the default `prior_intercept`).
#'
#' For a fit to data with more than two treatments or studies (see [mlumr()])
#' each parameter is drawn against the prior [prior_summary()] prints for it,
#' as the model used it: with `intercepts = "study"` or `"treatment"`, each
#' intercept `mu[a]` against `prior_intercept`; with
#' `intercepts = "hierarchical"`, `mu_0` against `prior_intercept`, each
#' `d_trt` against `prior_trt` and `tau` against `prior_het` (truncated at
#' zero) and each standardized residual `z_mu[a]` against the standard
#' normal, while the study intercepts `mu[a] = mu_0 + d_trt + tau * z_mu[a]`
#' have no prior of their own and are refused: their prior is the one
#' induced by those of `mu_0`, `d_trt`, `tau` and `z_mu`; each slope `beta[g, c]`, of
#' slope group `g` and covariate `c`, against the `prior_beta` of covariate
#' `c`; `sigma` and the negative binomial `inv_sqrt_phi` against theirs; and
#' the gaps `cut_gap[t, g]` between the cut points of an ordered fit against
#' an independent `prior_aux`. The default gap prior of an ordered fit is a
#' joint prior with no density for one gap to draw, and is refused.
#'
#' @param object An `mlumr_fit`. A fit to multiply imputed data is refused;
#'   call this function on one imputation's fit, `fit$fits[[k]]`.
#' @param pars Character vector of parameter (draw column) names. Default the
#'   treatment intercepts `c("mu_index", "mu_comparator")`; for a fit to data
#'   with more than two treatments or studies, every `mu[a]`, or under
#'   hierarchical intercepts `mu_0[1]`, every `d_trt` and `tau[1]`.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @seealso [prior_summary()], [mlumr()]
#' @export
#' @examples
#' \dontrun{
#' plot_prior_posterior(fit)
#' plot_prior_posterior(fit, pars = c("mu_index", "mu_comparator"))
#' }
plot_prior_posterior <- function(object, pars = c("mu_index", "mu_comparator"),
                                 ...) {
  .validate_mlumr_fit_object(object)
  if (missing(pars)) pars <- .default_prior_pars(object)
  draws <- object$draws
  # Every name has to be in the draws.
  missing_pars <- setdiff(pars, colnames(draws))
  if (length(missing_pars)) {
    stop("Not in the fit's posterior draws: ",
         paste(missing_pars, collapse = ", "),
         ". plot_prior_posterior() draws every parameter it is asked for or ",
         "none of them.", call. = FALSE)
  }
  if (!length(pars)) {
    stop("None of `pars` are in the fit's posterior draws.", call. = FALSE)
  }
  # Each parameter gets the prior the fit records for it.
  resolved <- lapply(pars, function(p) .parameter_prior(object, p))
  names(resolved) <- pars
  unknown <- pars[vapply(resolved, function(r) is.null(r) || is.null(r$prior),
                         logical(1))]
  if (length(unknown)) {
    hier_mu <- isTRUE(object$layout$hierarchical) &&
      any(grepl("^mu\\[", unknown))
    stop("No prior is recorded on the fit for parameter(s) ",
         paste(unknown, collapse = ", "),
         ". plot_prior_posterior() draws each parameter against its own prior ",
         "and will not substitute another one; use prior_summary() to see ",
         "which priors this fit carries.",
         if (hier_mu) {
           paste0(" Under hierarchical intercepts each study intercept is ",
                  "mu[a] = mu_0 + d_trt + tau * z_mu[a], whose prior is ",
                  "induced by those of mu_0, d_trt, tau and z_mu; plot ",
                  "those.")
         },
         if (any(startsWith(unknown, "cut"))) {
           paste0(" The gaps between cut points (`cut_gap`) have a prior of ",
                  "their own only under an independent `prior_aux`; the ",
                  "default is joint over a set's gaps, and the cut points ",
                  "`cut` are sums of gaps.")
         }, call. = FALSE)
  }

  long <- do.call(rbind, lapply(pars, function(p) {
    data.frame(
      parameter = p, value = as.numeric(draws[[p]]),
      stringsAsFactors = FALSE
    )
  }))
  # The prior curves are evaluated per parameter over its own range.
  prior_df <- do.call(rbind, lapply(pars, function(p) {
    v <- as.numeric(draws[[p]])
    r <- resolved[[p]]
    fun <- .prior_density_fun(r$prior, r$lower)
    if (identical(r$prior$distribution, "flat")) {
      stop("The prior of `", p, "` is flat (improper), so it has no density ",
           "to draw.", call. = FALSE)
    }
    if (is.null(fun)) {
      stop("The prior recorded for `", p, "` has no density this function can ",
           "draw.", call. = FALSE)
    }
    lo <- min(v)
    hi <- max(v)
    pad <- 0.15 * (hi - lo)
    # Widen the grid to cover the prior's central mass as well.
    pq <- .prior_quantile_range(r$prior, r$lower)
    lo <- min(lo - pad, pq[1])
    hi <- max(hi + pad, pq[2])
    grid <- seq(max(lo, r$lower), hi, length.out = 512)
    data.frame(parameter = p, value = grid, density = fun(grid),
               stringsAsFactors = FALSE)
  }))

  ggplot2::ggplot(long, ggplot2::aes(.data$value)) +
    ggplot2::geom_density(ggplot2::aes(color = "posterior"),
      fill = "#3B6B9A", alpha = 0.15, linewidth = 0.7
    ) +
    ggplot2::geom_line(
      data = prior_df,
      ggplot2::aes(x = .data$value, y = .data$density, color = "prior"),
      inherit.aes = FALSE, linetype = "dashed"
    ) +
    ggplot2::facet_wrap(~ .data$parameter, scales = "free") +
    ggplot2::scale_color_manual(values = c(posterior = "#3B6B9A", prior = "gray45")) +
    ggplot2::labs(x = NULL, y = "Density", color = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Forest plot of a small set of estimates
#'
#' A one-call forest plot for comparing a handful of estimates supplied as a data
#' frame, e.g. several methods (naive / STC / ML-UMR) or several covariate
#' profiles. Rows are drawn top-to-bottom in the order given. Returns a `ggplot`
#' object, so further ggplot2 layers compose with `+`. This keeps the
#' method-comparison forests in the vignettes to a single line instead of a
#' hand-built `ggplot()` stack.
#'
#' All rows share one axis, so they must be on one effect scale: a frame with an
#' `effect` column naming more than one measure is rejected rather than drawn
#' against a single reference that cannot be right for both.
#'
#' @param data A data frame with one row per estimate. Columns are matched
#'   flexibly (first match wins): the row label from `label` / `method` /
#'   `Method` / `Comparison` (else the first character/factor column); the point
#'   estimate from `est` / `estimate` / `mean`; the interval bounds from
#'   `lo`/`hi`, `q2.5`/`q97.5`, `ci_lower`/`ci_upper`, `conf.low`/`conf.high`, or
#'   `lower`/`upper`.
#' @param ref_line Null-effect reference line. By default it is read from the
#'   `effect` column when the label is one the package produces (`1` for a
#'   ratio measure, `0` for a difference); otherwise `1` when `log_x = TRUE`
#'   and `0` otherwise. Pass it explicitly for a measure this does not name.
#'   Kept inside the clipping window.
#' @param log_x Draw the x axis on a log10 scale (for ratio measures).
#' @param x,title,subtitle Axis label and titles (passed to [ggplot2::labs()]).
#' @param color Point and interval color.
#' @param clip Logical; if `TRUE` (default), when one or two intervals are far
#'   wider than the rest the x axis is clipped to the bulk of the estimates and
#'   the over-wide interval's clipped end(s) are drawn with an arrow, so a single
#'   very uncertain estimate does not compress all the others into a sliver.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @seealso [marginal_effects()], [naive()], [stc()]
#' @importFrom ggplot2 .data
#' @export
#' @examples
#' \dontrun{
#' forest_df <- data.frame(
#'   label = c("Naive", "STC", "ML-UMR SPFA"),
#'   est = c(res_naive$estimate, res_stc$estimate, me$mean),
#'   lo = c(res_naive$ci_lower, res_stc$ci_lower, me$q2.5),
#'   hi = c(res_naive$ci_upper, res_stc$ci_upper, me$q97.5)
#' )
#' mlumr_forest(forest_df, ref_line = 0, x = "Log odds ratio")
#' }
mlumr_forest <- function(data, ref_line = NULL, log_x = FALSE,
                         x = NULL, title = NULL, subtitle = NULL,
                         color = "#3B6B9A", clip = TRUE, ...) {
  df <- as.data.frame(data)
  # One axis carries one scale; labels are compared case-insensitively, as
  # `.null_ref_for()` reads them.
  effect_key <- if ("effect" %in% names(df)) {
    toupper(as.character(df$effect))
  } else {
    character(0)
  }
  if (length(effect_key) && length(unique(effect_key)) > 1L) {
    stop("mlumr_forest() draws one axis, so every row must be on the same ",
         "effect scale; this frame mixes ",
         paste(unique(df$effect), collapse = ", "),
         ". Split it, or drop the `effect` column if the rows really are ",
         "comparable.", call. = FALSE)
  }
  # The null belongs to the measure; the axis is only a hint without a label.
  if (is.null(ref_line)) {
    known <- "effect" %in% names(df) && length(df$effect) &&
      .known_measure(df$effect[[1]])
    ref_line <- if (known) {
      .null_ref_for(df$effect[[1]])
    } else if (isTRUE(log_x)) {
      1
    } else {
      0
    }
  }
  if (isTRUE(log_x) && any(ref_line <= 0)) {
    stop("`ref_line` must be positive when `log_x = TRUE`: a log axis has no ",
         "position for zero or a negative value.", call. = FALSE)
  }
  pick <- function(cands, what) {
    hit <- intersect(cands, names(df))
    if (!length(hit)) {
      stop(sprintf(
        "mlumr_forest(): no %s column (looked for %s).",
        what, paste(cands, collapse = ", ")
      ), call. = FALSE)
    }
    df[[hit[1]]]
  }
  lab_hit <- intersect(c("label", "method", "Method", "Comparison"), names(df))
  labels <- if (length(lab_hit)) {
    df[[lab_hit[1]]]
  } else {
    chr <- names(df)[vapply(
      df, function(z) is.character(z) || is.factor(z),
      logical(1)
    )]
    if (length(chr)) df[[chr[1]]] else as.character(seq_len(nrow(df)))
  }
  pdat <- data.frame(
    # The row, first at the top: two rows may share a label.
    .row = factor(seq_len(nrow(df)), levels = rev(seq_len(nrow(df)))),
    .est = pick(c("est", "estimate", "mean"), "point-estimate"),
    .lo = pick(c("lo", "q2.5", "ci_lower", "conf.low", "lower"), "lower-bound"),
    .hi = pick(c("hi", "q97.5", "ci_upper", "conf.high", "upper"), "upper-bound")
  )

  # Clip an over-wide interval to the bulk of the estimates, with an arrow at
  # the clipped end, on the plotted scale.
  fwd <- if (isTRUE(log_x)) function(z) log10(z) else function(z) z
  inv <- if (isTRUE(log_x)) function(z) 10^z else function(z) z
  lim <- .forest_clip_range(fwd(pdat$.est), fwd(pdat$.lo), fwd(pdat$.hi), clip)
  # Keep the null line inside the clipped window.
  if (!is.null(lim)) {
    ref_f <- fwd(ref_line[is.finite(ref_line)])
    ref_f <- ref_f[is.finite(ref_f)]
    if (length(ref_f)) {
      lim <- c(min(lim[1], min(ref_f)), max(lim[2], max(ref_f)))
    }
  }

  pdat$.dlo <- pdat$.lo
  pdat$.dhi <- pdat$.hi
  pdat$.alo <- pdat$.lo
  pdat$.ahi <- pdat$.hi
  pdat$.clo <- FALSE
  pdat$.chi <- FALSE
  xlim_n <- NULL
  if (!is.null(lim)) {
    flo <- fwd(pdat$.lo)
    fhi <- fwd(pdat$.hi)
    # An infinite bound is clipped with an arrow; a missing one leaves the row
    # drawn as its point estimate alone, never as half an interval.
    have_both <- !is.na(pdat$.lo) & !is.na(pdat$.hi)
    pdat$.clo <- have_both & (!is.finite(flo) | flo < lim[1])
    pdat$.chi <- have_both & (!is.finite(fhi) | fhi > lim[2])
    dlo_w <- ifelse(have_both,
                    ifelse(is.finite(flo), pmax(flo, lim[1]), lim[1]),
                    NA_real_)
    dhi_w <- ifelse(have_both,
                    ifelse(is.finite(fhi), pmin(fhi, lim[2]), lim[2]),
                    NA_real_)
    alen <- 0.10 * (lim[2] - lim[1])
    pdat$.dlo <- inv(dlo_w)
    pdat$.dhi <- inv(dhi_w)
    pdat$.alo <- inv(dlo_w + alen)
    pdat$.ahi <- inv(dhi_w - alen)
    xlim_n <- inv(lim)
  }

  ar <- ggplot2::arrow(length = ggplot2::unit(6, "pt"), type = "closed")
  p <- ggplot2::ggplot(pdat, ggplot2::aes(y = .data$.row)) +
    ggplot2::scale_y_discrete(
      labels = stats::setNames(as.character(labels), seq_len(nrow(df)))
    ) +
    ggplot2::geom_vline(
      xintercept = ref_line, linetype = "dashed", color = "gray55"
    ) +
    ggplot2::geom_segment(
      # A row with no interval contributes no segment.
      data = pdat[!is.na(pdat$.dlo) & !is.na(pdat$.dhi), , drop = FALSE],
      ggplot2::aes(x = .data$.dlo, xend = .data$.dhi,
                   y = .data$.row, yend = .data$.row),
      color = color, linewidth = 0.6
    )
  if (any(pdat$.clo)) {
    p <- p + ggplot2::geom_segment(
      data = pdat[pdat$.clo, , drop = FALSE],
      ggplot2::aes(x = .data$.alo, xend = .data$.dlo,
                   y = .data$.row, yend = .data$.row),
      color = color, linewidth = 0.6, arrow = ar
    )
  }
  if (any(pdat$.chi)) {
    p <- p + ggplot2::geom_segment(
      data = pdat[pdat$.chi, , drop = FALSE],
      ggplot2::aes(x = .data$.ahi, xend = .data$.dhi,
                   y = .data$.row, yend = .data$.row),
      color = color, linewidth = 0.6, arrow = ar
    )
  }
  p <- p +
    ggplot2::geom_point(ggplot2::aes(x = .data$.est), size = 2.6, color = color) +
    ggplot2::labs(x = x, y = NULL, title = title, subtitle = subtitle) +
    ggplot2::theme_minimal(base_size = 11)
  if (isTRUE(log_x)) p <- p + ggplot2::scale_x_log10()
  if (!is.null(xlim_n)) {
    p <- p + ggplot2::coord_cartesian(xlim = xlim_n)
  }
  p
}

# Robust x-range for a forest plot. Inputs are on the plotted scale (log10 for a
# ratio axis). Returns c(lo, hi) to clip to when one or two intervals are far
# wider than the rest, else NULL (no clipping). The range covers every point
# estimate plus the bounds of the "typical" (non-outlier) intervals.
#' @noRd
.forest_clip_range <- function(est, lo, hi, clip = TRUE) {
  if (!isTRUE(clip)) {
    return(NULL)
  }
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi)
  if (sum(ok) < 3) {
    return(NULL)
  }
  w <- (hi - lo)[ok]
  medw <- stats::median(w)
  if (!is.finite(medw) || medw <= 0) {
    return(NULL)
  }
  outlier <- w > 5 * medw
  if (!any(outlier)) {
    return(NULL)
  }
  keep <- ok
  keep[which(ok)[outlier]] <- FALSE
  # Every finite point estimate, so a row without an interval stays in view.
  rng <- range(c(est[is.finite(est)], lo[keep], hi[keep]), na.rm = TRUE)
  if (!all(is.finite(rng)) || isTRUE(rng[1] == rng[2])) {
    return(NULL)
  }
  pad <- 0.05 * (rng[2] - rng[1])
  c(rng[1] - pad, rng[2] + pad)
}
