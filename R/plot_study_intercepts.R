#' Plot the study intercepts of a hierarchical fit
#'
#' For a fit with `intercepts = "hierarchical"`, each study arm's adjusted
#' intercept (its outcome at the covariate profile the fit is centered at,
#' on the link scale), beside its treatment's mean intercept and the
#' predictive interval of the intercept of a new study of that treatment,
#' whose spread is the between-study SD `tau`. Against a study-level
#' variable, such as the year of the study, the plot shows whether the
#' intercepts drift; a large, well-estimated `tau` speaks against constancy
#' of the adjusted absolute outcomes between studies.
#'
#' @details
#' Each study arm `a` of treatment `k` has the intercept `mu[a] = mu_0 +
#' d_k + tau * z_a` (`d_k = 0` for the first treatment). The plot shows, by
#' treatment color:
#'
#' * each arm's intercept: its posterior median and the interval between the
#'   quantiles at `probs`, the same numbers `summary()` reports for `mu[a]`;
#' * the treatment's mean intercept `mu_0 + d_k` (posterior median, a line);
#' * the predictive interval of a new study's intercept, `mu_0 + d_k + tau *
#'   z` with `z` standard normal, at `probs`: the quantiles of the posterior
#'   predictive distribution, a mixture over the draws of normal laws with
#'   mean `mu_0 + d_k` and SD `tau`, solved exactly (a band).
#'
#' With `scale = "response"` every number is mapped by the inverse link: the
#' probability, mean or rate at the covariate profile the fit is centered
#' at; for an ordered fit, whose first cut point is 0, the probability of at
#' least the second category. The map is increasing, so medians and quantiles map onto medians and
#' quantiles. Survival fits have no response scale without a time and are
#' refused there.
#'
#' **The study-level variable.** `by` is either a vector named by study
#' (`c(S1 = 2004, S2 = 2011, ...)`), or the name of a column of `data`, a
#' data frame with one or more rows per study (the patient or aggregate
#' rows as the user holds them, for example), whose study column is named
#' by `study`; the column must take one value within each study, or the
#' plot is refused naming the studies where it varies. The combined data of
#' a fit keep only the columns the model reads, so the variable is read from
#' the user's data rather than from the fit. Without `by` the studies are
#' placed in the order of the data.
#'
#' The variable keeps its type. A number (double or integer) gives a
#' continuous axis, and so does a `difftime`, read in its own units, which
#' join the axis label, and a number carrying a `units` attribute without a
#' class, whose units join the label. A `Date` gives a date axis and a
#' `POSIXct` a date-time axis in its own time zone. A factor, ordered or
#' not, gives a discrete axis in the order of its levels; a character vector
#' a discrete axis in sorted order; a logical one with `FALSE` before
#' `TRUE`. Any other class, such as a number of class `"units"`, is refused
#' by name. A study whose value is missing is left off the plot, with a
#' warning naming it; a variable missing for every study is refused.
#'
#' @param fit An `mlumr_fit` with `intercepts = "hierarchical"`.
#' @param by `NULL`, a vector named by study, or the name of a column of
#'   `data`: the study-level variable on the horizontal axis.
#' @param data A data frame holding `by` and the study column, when `by` is
#'   a name.
#' @param study The name of the study column of `data` (default `"study"`).
#' @param scale `"link"` (default) or `"response"`.
#' @param probs Two probabilities: the interval of each intercept and of the
#'   predictive band (default `c(0.025, 0.975)`).
#' @return A ggplot object. Its data (`$data`) hold one row per study arm:
#'   `study`, `treatment`, `by`, `median`, `lower`, `upper`; the attribute
#'   `"treatments"` holds one row per treatment: `treatment`, `mean`
#'   (posterior median of `mu_0 + d_k`), `pred_lower`, `pred_upper`, and
#'   `xmin`, `xmax`, the extent of the band in the class of the axis.
#' @seealso `summary()` of the fit, which reports `tau`, `mu_0` and the
#'   treatment differences; [predict.mlumr_fit()] with `study_effect`.
#' @examples
#' \dontrun{
#' fit <- mlumr(dat, model = "spfa", intercepts = "hierarchical",
#'              prior_het = prior_normal(0, 0.5))
#' plot_study_intercepts(fit)
#' plot_study_intercepts(fit, by = c(S1 = 2004, S2 = 2008, S3 = 2011,
#'                                   S4 = 2015, S5 = 2019, S6 = 2022))
#' plot_study_intercepts(fit, by = "year", data = trial_table)
#' }
#' @export
plot_study_intercepts <- function(fit, by = NULL, data = NULL, study = "study",
                                  scale = c("link", "response"),
                                  probs = c(0.025, 0.975)) {
  .refuse_imputed(fit, "plot_study_intercepts")
  if (!inherits(fit, "mlumr_fit")) {
    stop("`fit` must be an mlumr_fit object.", call. = FALSE)
  }
  layout <- fit$layout
  if (!isTRUE(layout$hierarchical)) {
    what <- if (is.null(layout)) {
      "data of two treatments, whose two intercepts are not study intercepts"
    } else {
      sprintf("intercepts = \"%s\"", layout$intercepts %||% "study")
    }
    stop(sprintf(paste0(
      "plot_study_intercepts() reads the study intercepts and the ",
      "between-study SD of a fit with intercepts = \"hierarchical\"; this ",
      "fit has %s, which has no between-study SD to draw them against."
    ), what), call. = FALSE)
  }
  scale <- .validate_choice(scale, c("link", "response"), "scale")
  if (!is.numeric(probs) || length(probs) != 2L || anyNA(probs) ||
        any(probs <= 0 | probs >= 1) || probs[[1L]] >= probs[[2L]]) {
    stop("`probs` must be two increasing probabilities strictly between 0 ",
         "and 1.", call. = FALSE)
  }
  if (identical(scale, "response") && identical(fit$family, "survival")) {
    stop(paste0(
      "plot_study_intercepts() draws a survival fit's intercepts on the ",
      "link scale only: the intercept is a log hazard or log time at the ",
      "covariate center, which has no response scale without a time. Use ",
      "scale = \"link\"."
    ), call. = FALSE)
  }
  map <- function(x) {
    if (identical(scale, "link")) x else inverse_link(x, fit$link)
  }
  arms <- .study_intercept_arms(fit)
  by_values <- .study_level_variable(by, data, study, unique(arms$study))
  if (length(by_values$missing)) {
    warning(sprintf(paste0(
      "`by` is missing for study %s, which the plot leaves off."
    ), paste(by_values$missing, collapse = ", ")), call. = FALSE)
    arms <- arms[!arms$study %in% by_values$missing, , drop = FALSE]
  }
  draws <- fit$draws
  q <- function(x, p) unname(stats::quantile(x, p, names = FALSE))
  arms$median <- vapply(arms$variable, function(v) map(q(draws[[v]], 0.5)), 1)
  arms$lower <- vapply(arms$variable, function(v) {
    map(q(draws[[v]], probs[[1L]]))
  }, 1)
  arms$upper <- vapply(arms$variable, function(v) {
    map(q(draws[[v]], probs[[2L]]))
  }, 1)
  arms$by <- if (is.null(by_values)) {
    factor(arms$study, levels = unique(arms$study))
  } else {
    unname(by_values$values[arms$study])
  }
  trt <- .study_intercept_treatments(fit, probs, map)
  # The band spans the whole axis, in the class of the axis, so that a date
  # or date-time axis is not handed plain numbers.
  edge <- c(-Inf, Inf)
  if (inherits(arms$by, "Date")) edge <- structure(edge, class = "Date")
  if (inherits(arms$by, "POSIXct")) {
    edge <- as.POSIXct(edge, tz = attr(arms$by, "tzone") %||% "")
  }
  trt$xmin <- edge[1L]
  trt$xmax <- edge[2L]
  arms$treatment <- factor(arms$treatment, levels = trt$treatment)
  trt$treatment <- factor(trt$treatment, levels = trt$treatment)
  center <- if (any(fit$stan_data$cov_center != 0)) {
    "at the covariate center"
  } else {
    "at covariates 0"
  }
  y_label <- if (identical(scale, "link")) {
    sprintf("Study intercept (%s scale, %s)", fit$link, center)
  } else {
    sprintf("Study intercept (%s, %s)",
            switch(fit$family, binomial = "probability", normal = "mean",
                   ordered = paste("probability of at least",
                                   fit$categories[[2L]]),
                   "rate"), center)
  }
  p <- ggplot2::ggplot(arms, ggplot2::aes(x = .data$by, y = .data$median,
                                          color = .data$treatment)) +
    ggplot2::geom_rect(
      data = trt, inherit.aes = FALSE,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = .data$pred_lower,
                   ymax = .data$pred_upper, fill = .data$treatment),
      alpha = 0.12
    ) +
    ggplot2::geom_hline(
      data = trt, ggplot2::aes(yintercept = .data$mean,
                               color = .data$treatment),
      linetype = "dashed"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0
    ) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::labs(
      x = if (is.null(by_values)) "Study" else by_values$label,
      y = y_label, color = "Treatment", fill = "Treatment",
      caption = paste(strwrap(sprintf(paste0(
        "Points and bars: posterior median and %s%% interval of each ",
        "study's intercept. Dashed: the treatment's mean intercept. Band: ",
        "%s%% predictive interval of a new study's intercept (tau)."
      ), format(100 * diff(probs)), format(100 * diff(probs))), 80L),
      collapse = "\n")
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  if (is.null(by_values)) {
    # Study names are long, and side by side they run into each other.
    p <- p + ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(angle = 45))
  }
  attr(p, "treatments") <- trt
  p
}


#' The study arms of a hierarchical fit, with their intercept variables
#' @noRd
.study_intercept_arms <- function(fit) {
  mu <- fit$layout$mu
  out <- data.frame(study = mu$study, treatment = mu$treatment,
                    variable = sprintf("mu[%d]", mu$mu),
                    stringsAsFactors = FALSE)
  .require_draw_columns(fit$draws, out$variable, "study intercept")
  out
}


#' Each treatment's mean intercept and the predictive interval of a new study
#'
#' Per draw `s`, the mean of treatment `k` is `m_s = mu_0 + d_k` and a new
#' study's intercept is normal with mean `m_s` and SD `tau_s`; the predictive
#' quantile at `p` solves `mean(pnorm((y - m_s) / tau_s)) = p` (by
#' `uniroot()` to 1e-10 of the range of the draws).
#' @noRd
.study_intercept_treatments <- function(fit, probs, map) {
  trt <- fit$data$treatments$treatment
  draws <- fit$draws
  .require_draw_columns(draws, c("mu_0[1]", "tau[1]"), "hierarchical intercept")
  mu0 <- draws[["mu_0[1]"]]
  tau <- draws[["tau[1]"]]
  rows <- lapply(seq_along(trt), function(k) {
    d <- 0
    if (k > 1L) {
      .require_draw_columns(draws, sprintf("d_trt[%d]", k - 1L),
                            "treatment difference")
      d <- draws[[sprintf("d_trt[%d]", k - 1L)]]
    }
    m <- mu0 + d
    pred <- vapply(probs, function(p) .mixture_normal_quantile(p, m, tau), 1)
    data.frame(treatment = trt[[k]],
               mean = map(stats::quantile(m, 0.5, names = FALSE)),
               pred_lower = map(pred[[1L]]), pred_upper = map(pred[[2L]]),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}


#' The quantile at `p` of an equal mixture of normal laws
#' @noRd
.mixture_normal_quantile <- function(p, mean, sd) {
  cdf <- function(y) mean(stats::pnorm(y, mean, sd)) - p
  span <- 10 * max(sd) + 1
  lo <- min(mean) - span
  hi <- max(mean) + span
  stats::uniroot(cdf, c(lo, hi), tol = 1e-10 * (hi - lo))$root
}


#' The study-level variable, one value per study
#'
#' One value is selected per study by indexing, so the variable keeps its
#' class (a date stays a date, a factor its levels). What the plot does with
#' each type: a number (double or integer) and a `difftime` (read in its own
#' units, which join the label) give a continuous axis; a `Date` a date axis
#' and a `POSIXct` a date-time axis in its own time zone; a factor (ordered
#' or not) a discrete axis in the order of its levels, a character vector
#' one in sorted order, and a logical one with `FALSE` before `TRUE`; any
#' other class (a number with class `"units"`, a list, a complex number) is
#' refused by name. A number carrying a `units` attribute without a class
#' gives a continuous axis whose label names the units. A study whose value
#' is missing is left off the plot, with a warning naming it; a variable
#' missing for every study is refused.
#' @return `NULL`, or a list: `values` (named by study, studies with a value
#'   only), `label`, `missing` (the studies left off).
#' @noRd
.study_level_variable <- function(by, data, study, studies) {
  if (is.null(by)) {
    if (!is.null(data)) {
      stop("`data` is read only with `by` naming one of its columns.",
           call. = FALSE)
    }
    return(NULL)
  }
  if (is.character(by) && length(by) == 1L && is.null(names(by))) {
    if (!is.data.frame(data)) {
      stop(sprintf(paste0(
        "`by = \"%s\"` names a column; give the data frame that holds it in ",
        "`data`. The combined data of a fit keep only the columns the model ",
        "reads."
      ), by), call. = FALSE)
    }
    for (col in c(by, study)) {
      if (!col %in% names(data)) {
        stop(sprintf("`data` has no column `%s`.", col), call. = FALSE)
      }
    }
    column <- data[[by]]
    keys <- as.character(data[[study]])
    rows <- split(seq_along(keys), keys)
    varies <- names(rows)[vapply(rows, function(i) {
      length(unique(column[i])) != 1L
    }, logical(1))]
    if (length(varies)) {
      stop(sprintf(paste0(
        "`%s` is not a study-level variable: it takes more than one value ",
        "within study %s."
      ), by, paste(varies, collapse = ", ")), call. = FALSE)
    }
    at <- match(studies, keys)
    label <- by
  } else {
    if (is.null(names(by)) || anyNA(names(by)) || any(!nzchar(names(by))) ||
          anyDuplicated(names(by))) {
      stop("`by` must be a column name, or a vector named by study, each ",
           "study once.", call. = FALSE)
    }
    column <- by
    at <- match(studies, names(by))
    label <- "Study-level variable"
  }
  absent <- studies[is.na(at)]
  if (length(absent)) {
    stop(sprintf("`by` gives no value for study %s.",
                 paste(absent, collapse = ", ")), call. = FALSE)
  }
  typed <- .study_variable_type(column, label)
  values <- typed$values[at]
  names(values) <- studies
  missing_studies <- studies[is.na(values)]
  if (length(missing_studies) == length(studies)) {
    stop(sprintf("`by` is missing for every study (%s).",
                 paste(studies, collapse = ", ")), call. = FALSE)
  }
  list(values = values[!is.na(values)], label = typed$label,
       missing = missing_studies)
}


#' A study-level variable in the type the plot draws it as
#' @return A list: `values` (the whole vector, converted where needed) and
#'   `label`.
#' @noRd
.study_variable_type <- function(x, label) {
  if (inherits(x, "difftime")) {
    u <- units(x)
    return(list(values = stats::setNames(as.numeric(x, units = u), names(x)),
                label = sprintf("%s (%s)", label, u)))
  }
  if (inherits(x, c("Date", "POSIXct"))) {
    return(list(values = x, label = label))
  }
  if (is.factor(x)) return(list(values = x, label = label))
  if (is.character(x) && is.null(attr(x, "class"))) {
    return(list(values = stats::setNames(
      factor(x, levels = sort(unique(x[!is.na(x)]))), names(x)
    ), label = label))
  }
  if (is.logical(x) && is.null(attr(x, "class"))) {
    lv <- intersect(c("FALSE", "TRUE"), as.character(x))
    return(list(values = stats::setNames(factor(as.character(x), levels = lv),
                                         names(x)), label = label))
  }
  if (is.numeric(x) && is.null(attr(x, "class"))) {
    u <- attr(x, "units")
    if (!is.null(u) && is.character(u) && length(u) == 1L) {
      label <- sprintf("%s (%s)", label, u)
    }
    return(list(values = stats::setNames(as.numeric(x), names(x)),
                label = label))
  }
  stop(sprintf(paste0(
    "`by` is of class %s, which the plot does not draw. Give a number, a ",
    "date, a date-time, a factor, a character or a logical vector (for a ",
    "quantity with units, its numeric value in one unit)."
  ), paste0("\"", class(x), "\"", collapse = ", ")), call. = FALSE)
}
