# check_identification() for survival data and fits: the shape groups, what
# a reconstructed arm tells about the slopes of its group, and the hook for
# the shape regression check.

#' The `aux_by` a survival check reads
#'
#' Data take the planned `aux_by` (default `".study"`, as in [mlumr()]); a fit
#' uses its own and refuses one given. Other families refuse it.
#' @param x The data or fit given to [check_identification()].
#' @param aux_by The argument as given.
#' @return The `aux_by` to use, or `NULL` for families other than survival.
#' @noRd
.identification_aux_by <- function(x, aux_by) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  is_fit <- inherits(inner, "mlumr_fit")
  data <- if (is_fit) inner$data else inner
  if (!identical(data$family, "survival")) {
    if (!is.null(aux_by)) {
      stop("`aux_by` applies to survival data, whose baseline shapes it ",
           "groups.", call. = FALSE)
    }
    return(NULL)
  }
  if (is_fit) {
    if (!is.null(aux_by)) {
      stop("`aux_by` is determined by the fitted object and cannot be ",
           "overridden.", call. = FALSE)
    }
    return(inner$surv_controls$aux_by %||% inner$aux_by %||% ".study")
  }
  invisible(.resolve_aux_strata(aux_by))
  aux_by %||% ".study"
}

#' The baseline a survival check reads
#'
#' A fit knows its distribution: `"none"` when it has no shape parameter
#' (the exponential distributions), `"flexible"` for the M-spline and
#' piecewise exponential baselines, else `"parametric"`. Data have no
#' distribution yet, so `NULL`, read as a parametric shape.
#' @param x The data or fit given to [check_identification()].
#' @noRd
.identification_baseline <- function(x) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  if (!inherits(inner, "mlumr_fit") ||
        !identical(inner$data$family, "survival")) {
    return(NULL)
  }
  .survival_baseline_kind(.survival_distribution_info(inner$distribution))
}

#' The baseline kind of a survival distribution
#' @param surv_info `.survival_distribution_info()`.
#' @return `"none"`, `"parametric"` or `"flexible"`.
#' @noRd
.survival_baseline_kind <- function(surv_info) {
  if (identical(surv_info$kind, "flexible")) return("flexible")
  if ((surv_info$n_aux %||% 0L) == 0L) "none" else "parametric"
}

#' What a group's shape, estimated from reconstructed arms alone, takes from
#' the spread their curves carry
#' @param baseline From `.identification_baseline()`.
#' @param whose The noun phrase of the arms, as "these arms".
#' @return A sentence followed by a space, or `""` without a shape.
#' @noRd
.survival_shape_sentence <- function(baseline, aux_by, whose) {
  if (identical(baseline, "none")) return("")
  if (identical(baseline, "flexible")) {
    return(sprintf(paste0("The flexible baseline of %s (aux_by = \"%s\") is ",
                          "estimated from reconstructed arms alone, so it can ",
                          "absorb most or all of that spread. "), whose,
                   aux_by))
  }
  sprintf(paste0("The baseline shape of %s (aux_by = \"%s\") is estimated ",
                 "from reconstructed arms alone, so it absorbs part of that ",
                 "spread. "), whose, aux_by)
}

#' Refuse the arguments of the other families for survival data
#'
#' A survival fit has a distribution, not a link, and its aggregate arms are
#' reconstructed curves, not rows with an `agd_likelihood`.
#' @noRd
.refuse_survival_link_args <- function(link, agd_likelihood) {
  given <- c("link", "agd_likelihood")[!c(is.null(link),
                                          is.null(agd_likelihood))]
  if (!length(given)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s %s not apply to survival data: its aggregate arms are reconstructed ",
    "curves, read through the `distribution` of mlumr(), and the check ",
    "does not depend on it."
  ), .name_list(given), if (length(given) == 1L) "does" else "do"),
  call. = FALSE)
}

#' The baseline shape groups of survival data or a fit
#'
#' One row per shape group of `.survival_shape_groups()`: its arms, how many
#' hold patients and how many are reconstructed curves, and whether the
#' shape rests on one arm (`one_arm`) or on aggregate arms alone
#' (`aggregate_only`). A shape that rests on aggregate arms alone is
#' estimated from their curves, and absorbs part of what the spread of the
#' linear predictor over each arm says about the slopes (see
#' [check_identification()]).
#' @param data An `mlumr_data` object of survival data.
#' @param layout Its `mlumr_layout`.
#' @param aux_by The `aux_by` of the fit or of the planned fit.
#' @param baseline From `.identification_baseline()`; under `"none"` the
#'   table has no rows.
#' @return A data frame: `group`, `label`, `kind`, `arms` (study and
#'   treatment of each, joined by ", "), `n_arms`, `n_ipd_arms`,
#'   `n_agd_arms`, `one_arm`, `aggregate_only`.
#' @noRd
.survival_shapes <- function(data, layout, aux_by, baseline = NULL) {
  groups <- .survival_shape_groups(data, layout, aux_by)
  arms <- .layout_rows(data)$arms
  of_arm <- if (identical(groups$kind, "classic")) {
    # The index source's arms take group 1, the comparator's the last.
    ifelse(arms$type == "ipd", 1L, groups$n)
  } else {
    groups$of_arm
  }
  # One shape for both arms of two-treatment data is shared.
  label <- if (groups$n == 1L) "shared" else groups$label
  rows <- lapply(seq_len(groups$n), function(g) {
    a <- arms[of_arm == g, , drop = FALSE]
    data.frame(
      group = g, label = label[[g]], kind = groups$kind,
      arms = paste(sprintf("%s (%s)", a$study, a$treatment), collapse = ", "),
      n_arms = nrow(a), n_ipd_arms = sum(a$type == "ipd"),
      n_agd_arms = sum(a$type != "ipd"), one_arm = nrow(a) == 1L,
      aggregate_only = nrow(a) > 0L && all(a$type != "ipd"),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  # A distribution without a shape parameter has no shape groups.
  if (identical(baseline, "none")) out <- out[0L, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Why the arms of a survival slope group do not identify a slope
#'
#' Names the group, its aggregate arms, the count of location profiles
#' they give beyond their intercepts against the group's own slopes, what a
#' curve carries beyond its location, the shapes estimated from those arms
#' alone, and the ways out.
#' @param design The design of `.identification_design()`.
#' @param p The slope parameter.
#' @param groups Its slope groups.
#' @param base The reason the shared table gives.
#' @param aux_by The `aux_by` of the fit or of the planned fit.
#' @param established `TRUE` for a demonstrated alias (`identified` is
#'   `FALSE`), whose reason is a clause; `FALSE` when not established.
#' @param baseline From `.identification_baseline()`.
#' @return Sentences.
#' @noRd
.survival_slope_reason <- function(data, layout, design, p, groups, base,
                                   aux_by, established = FALSE,
                                   baseline = NULL) {
  map <- layout$slope_map
  agd <- which(!design$is_ipd & design$group %in% groups)
  block <- sort(unique(as.vector(map[groups, , drop = FALSE])))
  if (length(groups) < nrow(map)) {
    shared <- which(apply(map, 2L, function(col) length(unique(col)) == 1L))
    block <- setdiff(block, map[1L, shared])
  }
  # The directions the arms' locations span beyond their intercepts.
  n_free <- .design_rank(design$z[agd, block, drop = FALSE], design$tol)
  arm_rows <- data$arms[match(unique(design$arm[agd]), data$arms$arm), ,
                        drop = FALSE]
  where <- if (length(groups) == 1L) {
    sprintf("group %s", rownames(map)[groups])
  } else {
    sprintf("groups %s", .and_list(rownames(map)[groups]))
  }
  arms <- if (nrow(arm_rows)) {
    sprintf("The aggregate arms of %s (%s) give %d location %s beyond their ",
            where, paste(sprintf("%s, %s", arm_rows$study,
                                 arm_rows$treatment), collapse = "; "),
            max(n_free, 0L), if (n_free == 1L) "profile" else "profiles")
  } else {
    sprintf("%s has no aggregate arms and gives 0 location profiles beyond ",
            .upper_first(where))
  }
  count <- sprintf("%sintercepts for its %d own %s. ", arms, length(block),
                   if (length(block) == 1L) "slope" else "slopes")
  shapes <- .survival_shapes(data, layout, aux_by)
  arm_group <- .survival_arm_shape_group(data, layout, aux_by)
  alone <- shapes$aggregate_only[unique(arm_group[unique(design$arm[agd])])]
  if (established) {
    # A demonstrated alias: the shape does not enter.
    alone <- logical(0)
    base <- paste0(.upper_first(base), ".")
  }
  shape <- if (length(alone) && all(alone)) {
    .survival_shape_sentence(baseline, aux_by, "these arms")
  } else {
    ""
  }
  # Under arm intercepts an added arm brings its own intercept; arms add
  # profiles once a treatment's arms share one.
  pool <- if (layout$intercepts != "treatment") {
    " under treatment intercepts (intercepts = \"treatment\")"
  } else {
    ""
  }
  ways <- paste0(
    "Share the slopes (`slope_class`, `relax` or model = \"spfa\"), add ",
    "aggregate arms of the group whose covariate distributions differ ",
    "(curves of subgroups or of other studies)", pool, ", or drop the ",
    "covariate."
  )
  paste0(count, base, " ", shape, ways)
}

#' The shape group of each arm of the layout's arms table
#' @noRd
.survival_arm_shape_group <- function(data, layout, aux_by) {
  groups <- .survival_shape_groups(data, layout, aux_by)
  if (!identical(groups$kind, "classic")) return(groups$of_arm)
  arms <- .layout_rows(data)$arms
  ifelse(arms$type == "ipd", 1L, groups$n)
}

#' One key per reconstructed arm: its point set, or its declared summaries
#' before there are points
#' @noRd
.survival_arm_keys <- function(data) {
  x_int <- data$integration_points
  if (length(dim(x_int)) == 3L) {
    return(.agd_grid_keys(x_int, .grid_counts(data, x_int)))
  }
  .agd_declared_keys(data)
}

#' Upper-case the first letter
#' @noRd
.upper_first <- function(x) {
  paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
}

#' What a reconstructed curve tells about a slope beyond its arm's location
#'
#' The reason a survival slope is not established, for
#' `.not_established_reason()`.
#' @param slope The slope, as a phrase.
#' @param from What the arms' locations cannot separate it from.
#' @noRd
.survival_beyond_location <- function(slope, from) {
  sprintf(paste(
    "Their locations cannot separate %s from %s. Beyond its location a",
    "curve informs the slopes only through the spread of the linear",
    "predictor over its arm's covariate distribution, which is nothing at",
    "zero slopes, misses the sign of a slope on a symmetric covariate, and",
    "holds only as far as the parametric baseline does (a free shape or a",
    "flexible baseline can absorb it); check how the slope and the",
    "transported treatment effect change under other priors."
  ), slope, from)
}

#' The shape regression a survival check reads
#'
#' From [mlumr()] (the resolved covariates, `surv_info`, `knots` and
#' `n_knots` as given) or from a fit (`.fit_shape_regression()`): the
#' covariates, whether the generalized gamma's second shape is regressed
#' too, and for a flexible baseline the start of the basis function of each
#' spline coefficient on the one set of knots every arm shares.
#' @return A list with `covariates`, `kind`, `second` and, for a flexible
#'   baseline, `starts` (one per coefficient, the reference function
#'   excluded); `NULL` without covariates.
#' @noRd
.shape_regression_spec <- function(data, covariates, surv_info, knots = NULL,
                                   n_knots = 7L) {
  if (!length(covariates)) return(NULL)
  out <- list(covariates = covariates, kind = surv_info$kind,
              second = identical(surv_info$dist_code, 9L))
  if (identical(surv_info$kind, "flexible")) {
    k <- .shared_knot_set(data$ipd$data, data$agd$pseudo_ipd, knots, n_knots)
    degree <- surv_info$mspline_degree
    aug <- c(rep(k$boundary[[1L]], degree + 1L), k$internal,
             rep(k$boundary[[2L]], degree + 1L))
    n_scoef <- length(k$internal) + degree + 1L
    out$starts <- aug[seq_len(n_scoef)][-1L]
  }
  out
}

#' The shape regression of a fit, for its check
#' @noRd
.fit_shape_regression <- function(x) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  if (!inherits(inner, "mlumr_fit") || !.has_aux_regression(inner)) {
    return(NULL)
  }
  sc <- inner$surv_controls
  .shape_regression_spec(inner$data,
                         inner$data$covariates[inner$stan_data$aux_cov],
                         inner$surv_info, sc$knots, sc$n_knots %||% 7L)
}

#' Identification of the shape regression coefficients
#'
#' With `aux_regression` a group's shape is its own times
#' `exp(z' beta_aux)`, one coefficient vector for every group. At zero
#' coefficients the score of a coefficient is the covariate times the
#' score of the shape: for a patient, the patient's value; for a
#' reconstructed arm, whose points share the linear predictor there, the
#' mean of its points. The group's shape absorbs a constant, so a
#' coefficient is identified when the design of the patients and of the
#' arms' means, centered within the shape groups, separates its covariate
#' (the slope rule with shape groups in place of intercepts): within an
#' arm of patients, between the arms of a group, or between the means of
#' reconstructed arms of a group. When only the points of reconstructed
#' arms vary within a group, the coefficient has no information at zero
#' coefficients and some at others, so it is not established (`NA`); when
#' nothing varies, or the covariates are collinear within the groups, it
#' is not identified (`FALSE`). On a flexible baseline a coefficient of a
#' basis function sees only the rows followed past the function's start,
#' so the rule applies to each coefficient over those rows. The design is
#' scaled by the covariates' SDs, so the verdict does not depend on their
#' units, the order of the rows or the reference treatment.
#' @param data An `mlumr_data` object of survival data with integration
#'   points.
#' @param layout Its `mlumr_layout`.
#' @param spec `.shape_regression_spec()`, or `NULL`.
#' @param aux_by The `aux_by` of the fit.
#' @return `NULL` without a shape regression; else one row per covariate:
#'   `covariate`, `parameters` (the Stan names), `n_coef`, `n_identified`,
#'   `identified` (`TRUE`, `FALSE` or `NA`), `basis` (`"patient-level"`,
#'   `"aggregate arm means"` or `"none"`) and `reason`.
#' @noRd
.survival_shape_regression_identification <- function(data, layout,
                                                      spec = NULL,
                                                      aux_by = ".study") {
  if (is.null(spec)) return(NULL)
  covs <- spec$covariates
  j <- match(covs, data$covariates)
  rows <- .layout_rows(data)
  arm_group <- .survival_arm_shape_group(data, layout, aux_by)
  ipd <- data$ipd$data
  x_ipd <- matrix(as.numeric(as.matrix(ipd[, covs, drop = FALSE])),
                  ncol = length(covs))
  g_ipd <- arm_group[rows$arm_ipd]
  t_ipd <- as.numeric(ipd[[".time"]])
  x_int <- data$integration_points
  n_agd <- dim(x_int)[[1L]]
  n_int <- dim(x_int)[[2L]]
  pw <- .point_weights(data$integration_counts) %||%
    matrix(1 / n_int, n_agd, n_int)
  pts <- lapply(seq_len(n_agd), function(a) {
    m <- matrix(x_int[a, , j], n_int, length(j))
    m[pw[a, ] > 0, , drop = FALSE]
  })
  means <- matrix(vapply(seq_len(n_agd), function(a) {
    colSums(matrix(x_int[a, , j], n_int, length(j)) * pw[a, ])
  }, numeric(length(j))), ncol = length(j), byrow = TRUE)
  g_agd <- arm_group[rows$arm_agd]
  pseudo <- data$agd$pseudo_ipd
  t_agd <- vapply(data$agd$data[[".arm"]], function(a) {
    max(pseudo[[".time"]][pseudo[[".arm"]] == a])
  }, numeric(1))
  scale_sd <- apply(rbind(x_ipd, means), 2L, stats::sd)
  scale_sd[!is.finite(scale_sd) | scale_sd <= 0] <- 1

  # The rows followed past `start`: patients and arm means (`first`), or
  # patients and the points of the arms, centered within the shape groups.
  design <- function(start, use = c("first", "points", "ipd")) {
    use <- match.arg(use)
    ki <- t_ipd > start
    ka <- if (use == "ipd") rep(FALSE, n_agd) else t_agd > start
    x <- rbind(x_ipd[ki, , drop = FALSE],
               if (use == "first") means[ka, , drop = FALSE] else
                 do.call(rbind, c(list(matrix(0, 0L, length(j))), pts[ka])))
    g_rows <- if (use == "first") {
      g_agd[ka]
    } else {
      rep(g_agd[ka], vapply(pts[ka], nrow, integer(1)))
    }
    g <- c(g_ipd[ki], g_rows)
    x <- sweep(x, 2L, scale_sd, "/")
    # Centering leaves rounding of the size of the values, so the rank
    # tolerance is relative to the uncentered design.
    tol <- sqrt(.Machine$double.eps) *
      max(c(.design_singular_values(x), 0)) * max(1, nrow(x))
    if (nrow(x)) x <- x - apply(x, 2L, function(v) stats::ave(v, g))
    list(x = x, tol = tol)
  }
  separates <- function(d, p) {
    if (!nrow(d$x)) return(FALSE)
    .design_rank(d$x, d$tol) -
      .design_rank(d$x[, -p, drop = FALSE], d$tol) == 1L
  }
  starts <- spec$starts %||% 0
  prior <- if (identical(spec$kind, "flexible")) "prior_aux_reg_smooth" else
    "prior_aux_reg"
  arm_names <- sprintf("%s, %s", rows$arms$study, rows$arms$treatment)
  out <- lapply(seq_along(covs), function(p) {
    verdict <- vapply(starts, function(s) {
      if (separates(design(s, "first"), p)) return(TRUE)
      if (separates(design(s, "points"), p)) return(NA)
      FALSE
    }, logical(1))
    by_ipd <- all(vapply(starts[verdict %in% TRUE], function(s) {
      separates(design(s, "ipd"), p)
    }, logical(1)))
    identified <- if (any(verdict %in% FALSE)) FALSE else
      if (anyNA(verdict)) NA else TRUE
    reason <- NA_character_
    # The coefficients the verdict comes from, when not all of them.
    worst <- if (isFALSE(identified)) verdict %in% FALSE else is.na(verdict)
    later <- if (any(worst) && !all(worst)) {
      sprintf(paste(" on the %d of its %d spline coefficients whose basis",
                    "functions start at time %s or later, past the",
                    "follow-up of the rows that vary in it"),
              sum(worst), length(starts),
              format(signif(min(starts[worst]), 4L)))
    } else {
      ""
    }
    if (isFALSE(identified)) {
      flat <- all(abs(design(0, "points")$x[, p]) <=
                    design(0, "points")$tol)
      reason <- if (flat) {
        sprintf(paste0("`%s` takes one value within every baseline shape ",
                       "group (aux_by = \"%s\"), over the patients and the ",
                       "integration points of reconstructed arms alike%s, ",
                       "so its shape coefficient is aliased with the group ",
                       "shapes"), covs[[p]], aux_by, later)
      } else {
        sprintf(paste0("`%s` is collinear with the other covariates of ",
                       "`aux_regression` within the baseline shape groups ",
                       "(aux_by = \"%s\")%s, so their shape coefficients ",
                       "are aliased with one another"), covs[[p]], aux_by,
                later)
      }
    } else if (is.na(identified)) {
      spread <- vapply(seq_len(n_agd), function(a) {
        nrow(pts[[a]]) > 1L &&
          diff(range(pts[[a]][, p])) > sqrt(.Machine$double.eps) *
            scale_sd[[p]]
      }, logical(1))
      arms <- unique(arm_names[rows$arm_agd[spread]])
      reason <- sprintf(paste(
        "`%s` varies within its baseline shape group (aux_by = \"%s\")",
        "only over the integration points of reconstructed arms (%s)%s. At",
        "zero shape coefficients such an arm's shape moves with its",
        "covariate distribution only through the arm's mean, which the",
        "group's shape absorbs, so beyond that the coefficient is informed",
        "only by the spread of the shape over the arm's points, which is",
        "nothing at zero coefficients and holds only as far as the baseline",
        "distribution does. mlumr() fits it with a warning; check how the",
        "coefficient and the transported treatment effect change under",
        "other priors (`%s`)."
      ), covs[[p]], aux_by, paste(arms, collapse = "; "), later, prior)
    }
    data.frame(
      covariate = covs[[p]],
      parameters = if (identical(spec$kind, "flexible")) {
        sprintf("beta_aux[%d,1:%d]", p, length(starts))
      } else if (isTRUE(spec$second)) {
        sprintf("beta_aux[%d] and beta_aux2[%d]", p, p)
      } else {
        sprintf("beta_aux[%d]", p)
      },
      n_coef = length(starts) * (1L + isTRUE(spec$second)),
      n_identified = sum(verdict %in% TRUE) * (1L + isTRUE(spec$second)),
      identified = identified,
      basis = if (!any(verdict %in% TRUE)) "none" else
        if (by_ipd) "patient-level" else "aggregate arm means",
      reason = reason, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' Stop when a shape regression coefficient is not identified
#' @noRd
.stop_unidentified_shape_regression <- function(table) {
  bad <- table[table$identified %in% FALSE, , drop = FALSE]
  if (!nrow(bad)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "The data do not identify the shape regression coefficients of %s: %s. ",
    "Drop the covariate from `aux_regression`, or choose an `aux_by` whose ",
    "shape groups hold patients or arms that differ in it."
  ), .name_list(bad$covariate), paste(bad$reason, collapse = "; ")),
  call. = FALSE)
}

#' The survival parts of the two-treatment check
#'
#' Adds to the result of [check_identification()] `family = "survival"`,
#' `location_rank` (the location profiles of the comparator arms: their
#' distinct point sets, and at most the rank of their centered means plus
#' one), the shape groups (`shapes`), the comparator arms (`arms`, study and
#' treatment of each), `aux_by`, `baseline` (`.identification_baseline()`),
#' and the shape regression check of a fit that has one (`shape_regression`,
#' from `.fit_shape_regression()`). Two-treatment survival
#' data hold one comparator arm, so `location_rank` is 1 and `flagged`
#' `TRUE` whenever there is a covariate.
#' @param layout The layout of a fit, or `NULL` for data.
#' @param out The two-treatment result so far.
#' @noRd
.survival_classic_identification <- function(data, layout, aux_by, out,
                                             baseline = NULL,
                                             shape_regression = NULL) {
  if (is.null(layout)) {
    .validate_survival_studies(data, aux_by)
    layout <- .layout_skeleton(data, model = "relaxed")
  }
  arms <- .layout_rows(data)$arms
  agd <- arms[arms$type != "ipd", , drop = FALSE]
  out$family <- "survival"
  # Profiles beyond the intercept, plus it: distinct arms, and directions.
  out$location_rank <- min(out$n_distinct, .profile_numeric_rank(
    out$means, rep(1, ncol(out$means))
  ))
  out$flagged <- if (out$location_rank < out$n_rows_needed) TRUE else NA
  out$arms <- paste(sprintf("%s, %s", agd$study, agd$treatment),
                    collapse = "; ")
  out$aux_by <- aux_by
  out$baseline <- baseline
  out$shapes <- .survival_shapes(data, layout, aux_by, baseline)
  out$shape_regression <- .survival_shape_regression_identification(
    data, layout, shape_regression, aux_by
  )
  out
}

#' The verdict of the two-treatment check for survival data
#'
#' The comparator's reconstructed arm gives one location profile (an arm
#' counts once, whatever its events); the intercept and the `K` slopes need
#' `K + 1`. Two-treatment data hold one such arm (more arms make data of the
#' second shape), so the locations never separate the slopes here.
#' @param x The result of [check_identification()].
#' @return A paragraph.
#' @noRd
.survival_classic_verdict <- function(x) {
  comparator <- x$shapes[x$shapes$label %in% c("comparator", "shared"), ,
                         drop = FALSE]
  shape <- if (nrow(comparator) && all(comparator$aggregate_only)) {
    .survival_shape_sentence(x$baseline, x$aux_by, "the comparator arm")
  } else {
    ""
  }
  paste0(sprintf(paste(
    "NOT IDENTIFIED BY THE ARMS' LOCATIONS: the %d distinct comparator",
    "arm(s) (%s) give %d location profile(s) for the %d comparator",
    "parameters, the intercept and %d slope(s)."
  ), x$n_distinct, x$arms, x$location_rank, x$n_rows_needed, x$n_cov), " ",
  .survival_beyond_location("some comparator slopes",
                            "the intercept and the other slopes"), " ",
  shape, paste(
    "Share the slopes (model = \"spfa\"), add comparator arms whose",
    "covariate distributions differ (curves of subgroups or of other",
    "studies), or drop a covariate. mlumr() fits a relaxed model on these",
    "data with a warning."
  ))
}

#' Print the shape groups of a survival check
#' @param shapes `.survival_shapes()`.
#' @param baseline From `.identification_baseline()`.
#' @noRd
.print_survival_shapes <- function(shapes, aux_by, baseline = NULL) {
  if (identical(baseline, "none")) {
    cat("Baseline shapes:     none (the distribution has no shape)\n")
    return(invisible())
  }
  cat(sprintf("Baseline %s %d (aux_by = \"%s\")\n",
              if (identical(baseline, "flexible")) "(flexible):" else
                "shapes:    ", nrow(shapes), aux_by))
  for (i in seq_len(nrow(shapes))) {
    s <- shapes[i, ]
    note <- if (s$one_arm && s$aggregate_only) {
      " [estimated from one reconstructed arm]"
    } else if (s$one_arm) {
      " [estimated from one patient-level arm]"
    } else if (s$aggregate_only) {
      " [estimated from reconstructed arms alone]"
    } else {
      ""
    }
    cat(strwrap(sprintf("%s: %s%s", s$label, s$arms, note), width = 76,
                indent = 2, exdent = 4), sep = "\n")
  }
  invisible()
}

#' Print the identification of the shape regression coefficients
#' @param table `.survival_shape_regression_identification()`, or `NULL`.
#' @noRd
.print_shape_regression_identification <- function(table) {
  if (is.null(table)) return(invisible())
  cat("Shape regression:\n")
  for (i in seq_len(nrow(table))) {
    r <- table[i, ]
    head <- sprintf("%s (%s): %d of %d coefficient(s) identified, %s",
                    r$covariate, r$parameters, r$n_identified, r$n_coef,
                    if (identical(r$basis, "none")) "by no row" else
                      sprintf("by the %s rows", r$basis))
    cat(strwrap(head, width = 76, indent = 2, exdent = 4), sep = "\n")
    if (isFALSE(r$identified)) {
      cat(strwrap(sprintf(paste("NOT IDENTIFIED: %s; mlumr() refuses this",
                                "shape regression."), r$reason),
                  width = 76, indent = 4, exdent = 6), sep = "\n")
    } else if (is.na(r$identified)) {
      cat(strwrap(sprintf("NOT ESTABLISHED: %s", r$reason), width = 76,
                  indent = 4, exdent = 6), sep = "\n")
    }
  }
  invisible()
}
