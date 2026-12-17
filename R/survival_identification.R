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
  info <- .survival_distribution_info(inner$distribution)
  if (identical(info$kind, "flexible")) return("flexible")
  if (info$n_aux == 0L) "none" else "parametric"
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

#' Identification of the shape regression coefficients (not checked yet)
#'
#' The hook for the shape regression of survival fits. A shape coefficient
#' needs its covariate to vary within an arm of patient-level data whose
#' shape group uses it: a reconstructed curve has one covariate
#' distribution, so at zero coefficients its shape moves with that
#' distribution only through the arm's mean, which the group's shape
#' absorbs, as an arm's intercept absorbs its location. Today there is no
#' shape regression, so nothing is checked and the result is `NULL`; once
#' there is, this returns one row per shape coefficient with its verdict,
#' and [check_identification()] reports it as `shape_regression`.
#' @param data An `mlumr_data` object of survival data.
#' @param layout Its `mlumr_layout`.
#' @param aux_regression The shape regression of the fit, or `NULL`.
#' @return `NULL`.
#' @noRd
.survival_shape_regression_identification <- function(data, layout,
                                                      aux_regression = NULL) {
  NULL
}

#' The survival parts of the two-treatment check
#'
#' Adds to the result of [check_identification()] `family = "survival"`,
#' `location_rank` (the location profiles of the comparator arms: their
#' distinct point sets, and at most the rank of their centered means plus
#' one), the shape groups (`shapes`), the comparator arms (`arms`, study and
#' treatment of each), `aux_by`, `baseline` (`.identification_baseline()`),
#' and the shape regression check when there is one. Two-treatment survival
#' data hold one comparator arm, so `location_rank` is 1 and `flagged`
#' `TRUE` whenever there is a covariate.
#' @param layout The layout of a fit, or `NULL` for data.
#' @param out The two-treatment result so far.
#' @noRd
.survival_classic_identification <- function(data, layout, aux_by, out,
                                             baseline = NULL) {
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
  out$shape_regression <- .survival_shape_regression_identification(data,
                                                                    layout)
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
    "studies), or drop a covariate."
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
