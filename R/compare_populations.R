#' Compare the covariate distributions of the studies
#'
#' Measures, for every pair of studies in combined data, how similar their
#' covariate distributions are, before any model is fitted: by the overlap
#' effective sample size of a propensity score, or by the standardized
#' Euclidean distance between the covariate means. Little overlap means that
#' the comparison of the two populations rests on extrapolation by the
#' outcome model.
#'
#' @param data An `mlumr_data` object from [combine_data()]. When an
#'   aggregate study is present it needs integration points from
#'   [add_integration()].
#' @param method `"propensity"` (the default) for the overlap effective
#'   sample size, or `"euclidean"` for the standardized Euclidean distance
#'   between the covariate means.
#' @param covariates Character vector of covariates to compare on, a subset
#'   of the covariates of `data`. `NULL` (the default) uses all of them.
#'
#' @details
#' **Rows and case weights.** A patient-level study contributes its rows,
#' each with case weight 1. An aggregate study contributes the integration
#' points of its rows from [add_integration()]. The points of aggregate row
#' `r` each get the case weight `w_r / sum(w)`, where `w` is the weight the
#' model gives the row in the comparator population: the sample size
#' (`outcome_n`) for binomial and normal data, and the exposure
#' (`outcome_E`) for counts; a reconstructed survival arm is a single row.
#' The case weights of an aggregate study
#' therefore sum to `n_int`, the number of integration points of one row,
#' however many rows the study has: a study of one row has unit weights, and
#' splitting a row into two identical rows of half the size, or multiplying
#' every size by the same factor, changes nothing. The columns `rows1` and
#' `rows2` of the result are the totals of these case weights.
#'
#' **Overlap effective sample size** (`method = "propensity"`). The rows of
#' the two studies are stacked and a logistic regression of the indicator of
#' the first study on the covariates is fitted with the case weights `c`.
#' The linear predictor is shifted by `-log(n1) + log(n2)`, where `n1` and
#' `n2` are the two case-weight totals, so that the score is the one for two
#' samples of equal size; `ps` is its inverse logit. The overlap weight
#' (Li, Morgan and Zaslavsky 2018) is `1 - ps` for a row of the first study
#' and `ps` for a row of the second, and the effective sample size (Kish
#' 1965) is `ESS = sum(c * w)^2 / sum(c * w^2)`. The result is the
#' percentage `ess_percent = 100 * ESS / (n1 + n2)`: 100 for identical
#' populations, near 0 for populations that hardly overlap. The swap of the
#' two studies gives the same percentage.
#'
#' The row count of an aggregate study is its number of integration points,
#' a number the analyst chose, so the ESS is not a number of patients and
#' only the percentage is reported. The measure compares the joint
#' distributions of the covariates; for an aggregate study that joint
#' distribution is the one built by [add_integration()], so the result
#' depends on the correlation assumed there.
#'
#' **Separation.** When the fitted logistic regression puts every row on the
#' side of its own study (a linear predictor above 0 for every row of the
#' first study and below 0 for every row of the second), the samples are
#' completely separated: no combination of covariate values occurs in both,
#' every overlap weight tends to 0 and the ratio above is numerically
#' meaningless. The percentage is then reported as 0 with a warning that
#' names the pair. Samples that are not separated can never meet this rule,
#' however little they overlap. Quasi-complete separation, where only some
#' rows have no counterpart in the other study (for example a binary
#' covariate that is 0 throughout one study), is not set to 0: those rows
#' get overlap weight 0 and the percentage measures the overlap of the rest.
#' Warnings of the logistic regression itself are not passed on.
#'
#' **Standardized Euclidean distance** (`method = "euclidean"`). Each study's
#' covariate means and SDs are the means and SDs of its rows with the case
#' weights above (the variance divides by the case-weight total minus 1, so
#' patient-level studies get the usual sample SD). For each covariate the
#' standardizing SD is pooled over all studies in `data`, not only the pair:
#' `sqrt(weighted.mean(sd_j^2, n_j - 1))`, where `n_j` is the study's sample
#' size from the studies table of [summary.mlumr_data()], or its case-weight
#' total where the sample size is not known. The distance is
#' `sqrt(sum(((mean_1 - mean_2) / sd)^2))` over the covariates. The SD of a
#' binary covariate is the SD of the proportion, used as it is. A covariate
#' whose pooled SD is zero is an error. The distance compares locations only,
#' not spread or joint structure.
#'
#' **Data of the second shape.** [add_integration()] does not yet take data
#' other than one patient-level source with one treatment and one aggregate
#' source with another (see [combine_data()]), so an aggregate study of such
#' data is refused. To compare the patient-level studies, combine them alone
#' with `combine_data(ipd = list(...))`.
#'
#' @return A data frame of class `mlumr_population_comparison` with one row
#'   per pair of studies, in the order of the studies table: `study1`,
#'   `type1` (`"ipd"` or `"agd"`), `study2`, `type2`, the measure
#'   (`ess_percent` or `distance`), and `rows1` and `rows2`, the case-weight
#'   totals. Attributes `method` and `covariates`, and for the Euclidean
#'   distance `pooled_sd`, the standardizing SD of each covariate. Its
#'   `plot()` method draws the pairs as a heat map.
#'
#' @references
#' Kish L (1965). *Survey Sampling*. Wiley, New York.
#'
#' Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via propensity
#' score weighting. *Journal of the American Statistical Association*,
#' 113(521), 390-400. \doi{10.1080/01621459.2016.1260466}
#'
#' @seealso [add_integration()], [check_integration()],
#'   [summary.mlumr_data()]
#' @export
#'
#' @examples
#' \dontrun{
#' dat <- combine_data(ipd, agd)
#' dat <- add_integration(
#'   dat,
#'   x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
#'   x2 = distr(qbern, prob = x2_mean)
#' )
#' compare_populations(dat)
#' compare_populations(dat, method = "euclidean", covariates = "x1")
#' plot(compare_populations(dat))
#' }
compare_populations <- function(data, method = c("propensity", "euclidean"),
                                covariates = NULL) {
  .validate_mlumr_data_object(data)
  method <- match.arg(method)
  covariates <- .resolve_comparison_covariates(covariates, data$covariates)
  studies <- .population_rows(data, covariates)

  pairs <- utils::combn(length(studies), 2L)
  out <- data.frame(
    study1 = vapply(studies[pairs[1L, ]], `[[`, "", "study"),
    type1 = vapply(studies[pairs[1L, ]], `[[`, "", "type"),
    study2 = vapply(studies[pairs[2L, ]], `[[`, "", "study"),
    type2 = vapply(studies[pairs[2L, ]], `[[`, "", "type"),
    stringsAsFactors = FALSE
  )
  pooled_sd <- NULL
  if (method == "propensity") {
    out$ess_percent <- apply(pairs, 2L, function(p) {
      .overlap_ess_percent(studies[[p[1L]]], studies[[p[2L]]])
    })
  } else {
    moments <- lapply(studies, .weighted_moments)
    pooled_sd <- .pooled_sd(moments, studies, covariates)
    out$distance <- apply(pairs, 2L, function(p) {
      d <- (moments[[p[1L]]]$mean - moments[[p[2L]]]$mean) / pooled_sd
      sqrt(sum(d^2))
    })
  }
  out$rows1 <- vapply(studies[pairs[1L, ]], function(s) sum(s$w), numeric(1))
  out$rows2 <- vapply(studies[pairs[2L, ]], function(s) sum(s$w), numeric(1))
  .mlumr_result(out, "mlumr_population_comparison", method = method,
                covariates = covariates, pooled_sd = pooled_sd)
}

#' Check the `covariates` argument of compare_populations()
#' @noRd
.resolve_comparison_covariates <- function(covariates, available) {
  if (is.null(covariates)) return(available)
  if (!is.character(covariates) || !length(covariates) ||
        anyNA(covariates) || anyDuplicated(covariates)) {
    stop("`covariates` must be a character vector of distinct covariate ",
         "names, or NULL for all of them.", call. = FALSE)
  }
  unknown <- setdiff(covariates, available)
  if (length(unknown)) {
    stop(sprintf("Unknown covariate(s): %s. The data have: %s.",
                 paste(unknown, collapse = ", "),
                 paste(available, collapse = ", ")), call. = FALSE)
  }
  covariates
}

#' Covariate rows and case weights of every study
#'
#' One element per row of the studies table: `study`, `type`, `n` (sample
#' size, `NA` when unknown), `x` (a matrix with one column per covariate)
#' and `w` (case weights). Patient-level rows weigh 1; the integration
#' points of an aggregate study weigh their row's comparator-population
#' weight divided by the study's total, so they sum to `n_int`.
#' @noRd
.population_rows <- function(data, covariates) {
  studies <- summary(data)$studies
  if (nrow(studies) < 2L) {
    stop("compare_populations() needs at least two studies; the data have ",
         nrow(studies), ".", call. = FALSE)
  }
  lapply(seq_len(nrow(studies)), function(i) {
    study <- studies$study[[i]]
    rows <- if (studies$type[[i]] == "ipd") {
      .ipd_population_rows(data, study, covariates)
    } else {
      .agd_population_rows(data, study, covariates)
    }
    c(list(study = study, type = studies$type[[i]], n = studies$n[[i]]),
      rows)
  })
}

#' @noRd
.ipd_population_rows <- function(data, study, covariates) {
  d <- data$ipd$data
  x <- as.matrix(d[d$.study == study, covariates, drop = FALSE])
  list(x = x, w = rep(1, nrow(x)))
}

#' @noRd
.agd_population_rows <- function(data, study, covariates) {
  if (.is_network_data(data)) {
    msg <- paste0(
      "Aggregate study '%s' has no integration points: add_integration() ",
      "does not yet take data other than one patient-level source with one ",
      "treatment and one aggregate source with another. To compare the ",
      "patient-level studies, combine them alone with ",
      "combine_data(ipd = list(...))."
    )
    stop(sprintf(msg, study), call. = FALSE)
  }
  if (!isTRUE(data$has_integration)) {
    msg <- paste0(
      "Aggregate study '%s' has no integration points. Run add_integration() ",
      "first: an aggregate study enters through them."
    )
    stop(sprintf(msg, study), call. = FALSE)
  }
  agd <- data$agd$data
  idx <- which(agd$.study == study)
  X <- data$integration_points
  n_int <- dim(X)[2L]
  share <- .agd_row_shares(agd[idx, , drop = FALSE], data$family)
  x <- do.call(rbind, lapply(idx, function(r) {
    matrix(X[r, , covariates], nrow = n_int,
           dimnames = list(NULL, covariates))
  }))
  list(x = x, w = rep(share, each = n_int))
}

#' Shares of the comparator population of the rows of one aggregate study
#'
#' The weight a fitted model gives each row in the comparator population:
#' the sample size, or the exposure for counts. One row needs none; set_agd()
#' already requires the weight of several rows.
#' @noRd
.agd_row_shares <- function(rows, family) {
  if (nrow(rows) == 1L) return(1)
  field <- get_family_config(family)$comp_weight_field
  w <- as.numeric(rows[[if (identical(field, "E_agd")) ".E" else ".n"]])
  w / sum(w)
}

#' Overlap ESS percentage of one pair of studies
#' @noRd
.overlap_ess_percent <- function(a, b) {
  y <- rep(c(1, 0), c(nrow(a$x), nrow(b$x)))
  cw <- c(a$w, b$w)
  # quasibinomial gives the binomial estimates without the warning about
  # non-integer case weights; the fit's other warnings are not passed on.
  fit <- suppressWarnings(stats::glm.fit(
    cbind(1, rbind(a$x, b$x)), y, weights = cw,
    family = stats::quasibinomial(),
    control = stats::glm.control(epsilon = 1e-12, maxit = 100)
  ))
  eta <- fit$linear.predictors
  # Every row on its own study's side: the fitted line separates the samples.
  if (all((eta > 0) == (y == 1))) {
    msg <- paste0(
      "Studies '%s' and '%s' are completely separated by their covariates: ",
      "no combination of covariate values occurs in both. Their overlap ESS ",
      "percentage is reported as 0."
    )
    warning(sprintf(msg, a$study, b$study), call. = FALSE)
    return(0)
  }
  ps <- stats::plogis(eta - log(sum(a$w)) + log(sum(b$w)))
  w <- ifelse(y == 1, 1 - ps, ps)
  100 * sum(cw * w)^2 / sum(cw * w^2) / sum(cw)
}

#' Case-weighted means and variances of one study's rows
#' @noRd
.weighted_moments <- function(s) {
  total <- sum(s$w)
  m <- colSums(s$x * s$w) / total
  v <- colSums(s$w * sweep(s$x, 2L, m)^2) / max(total - 1, 1)
  list(mean = m, var = v)
}

#' Standardizing SD per covariate, pooled over all studies
#' @noRd
.pooled_sd <- function(moments, studies, covariates) {
  n <- vapply(studies, function(s) if (is.finite(s$n)) s$n else sum(s$w),
              numeric(1))
  v <- do.call(rbind, lapply(moments, `[[`, "var"))
  pooled <- sqrt(colSums(v * (n - 1)) / sum(n - 1))
  scale <- apply(abs(do.call(rbind, lapply(moments, `[[`, "mean"))), 2L, max)
  zero <- !is.finite(pooled) |
    pooled <= sqrt(.Machine$double.eps) * pmax(1, scale)
  if (any(zero)) {
    msg <- paste0(
      "The pooled SD of covariate(s) %s is zero: the covariate does not vary ",
      "within any study, so it cannot standardize a distance. Leave it out ",
      "with `covariates`."
    )
    named <- paste(sQuote(covariates[zero], FALSE), collapse = ", ")
    stop(sprintf(msg, named), call. = FALSE)
  }
  stats::setNames(pooled, covariates)
}

#' @rdname compare_populations
#' @param x An `mlumr_population_comparison` object.
#' @param digits Number of decimal places to print.
#' @param ... Unused.
#' @export
print.mlumr_population_comparison <- function(x, digits = 2, ...) {
  method <- attr(x, "method")
  cat(if (method == "propensity") {
    "Overlap effective sample size (percent of the rows of the pair)\n"
  } else {
    "Standardized Euclidean distance between covariate means\n"
  })
  cat("Covariates:", paste(attr(x, "covariates"), collapse = ", "), "\n\n")
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], round, digits = digits)
  print(df, row.names = FALSE)
  if (method == "propensity" && any(c(x$type1, x$type2) == "agd")) {
    cat("\nAn aggregate study's rows are its integration points, so the",
        "percentage is relative\nto a count chosen in add_integration(),",
        "not to a number of patients.\n")
  } else if (method == "euclidean") {
    cat("\nStandardizing SD:",
        paste(sprintf("%s %s", names(attr(x, "pooled_sd")),
                      format(attr(x, "pooled_sd"), digits = 3)),
              collapse = ", "), "\n")
  }
  invisible(x)
}

#' @rdname compare_populations
#' @export
plot.mlumr_population_comparison <- function(x, ...) {
  method <- attr(x, "method")
  value <- if (method == "propensity") x$ess_percent else x$distance
  labels <- unique(c(x$study1, x$study2))
  df <- data.frame(
    study1 = factor(c(x$study1, x$study2, labels), levels = labels),
    study2 = factor(c(x$study2, x$study1, labels), levels = rev(labels)),
    value = c(value, value, rep(if (method == "propensity") 100 else 0,
                                length(labels)))
  )
  ggplot2::ggplot(df, ggplot2::aes(x = .data$study1, y = .data$study2,
                                   fill = .data$value)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = format(round(.data$value, 1),
                                                   nsmall = 1)), size = 3) +
    ggplot2::scale_fill_gradient(
      name = if (method == "propensity") "ESS %" else "Distance",
      low = if (method == "propensity") "#F2F2F2" else "#3B6B9A",
      high = if (method == "propensity") "#3B6B9A" else "#F2F2F2",
      limits = if (method == "propensity") c(0, 100) else NULL
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}
