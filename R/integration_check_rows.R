# check_integration() for data with more treatments, studies or sources ------
#
# Each aggregate row is judged as the two-treatment check judges its rows,
# under its own study's stored specification: its points against the declared
# distributions, the declarations against the summaries the row reports, the
# resolution against twice `n_int` under the same construction and latent
# matrices, and its correlations, by the budgets of `.grid_budget`.


#' check_integration() on data of the second shape
#'
#' The doubled grid is drawn from the stored specification of every study
#' (`.regenerate_integration()` at `2 n_int`), so each study keeps its own
#' distributions (`by_study` included), latent matrix, mapping and
#' construction. `cor` may give one covariate-scale matrix for every study or
#' a list named by study, read under each study's own `cor_adjust`, as
#' [integration_sensitivity()] reads a scenario: the doubled grid is then
#' drawn at that correlation and it becomes the target. The distributions in
#' `...` and `cor_adjust`, `cor_mapping`, `cor_margins` and `cor_repair` name
#' choices that the stored specification of each study already makes, and
#' are refused by name.
#' @return The list of the two-treatment check, its tables keyed by `study`
#'   and `treatment` beside `agd_row`, with `rows`, one verdict per aggregate
#'   row.
#' @noRd
.check_integration_studies <- function(data, dots, cor, cor_adjust,
                                       check_joint, verbose, cor_mapping,
                                       cor_margins, cor_repair) {
  given <- c(`...` = length(dots) > 0L, cor_adjust = !is.null(cor_adjust),
             cor_mapping = !is.null(cor_mapping),
             cor_margins = !is.null(cor_margins),
             cor_repair = !is.null(cor_repair))
  if (any(given)) {
    stop(sprintf(paste0(
      "For data with more than two treatments or studies, check_integration() ",
      "reads each aggregate study's distributions, correlation scale, ",
      "mapping, source margins and repair from the specification ",
      "add_integration() stored for it, so it takes none of %s. Give only ",
      "`cor` to check the points at another correlation, one matrix for ",
      "every study or a list named by study, read on each study's own scale."
    ), paste0("`", names(given)[given], "`", collapse = ", ")), call. = FALSE)
  }
  specs <- data$integration_specs
  # Data whose rows are all given as strata take their strata as points
  # (.strata_grid()) and store no specification: there is nothing to draw,
  # at `n_int` or at twice it.
  strata_only <- is.null(specs) && .all_rows_stratified(data)
  if (is.null(specs) && !strata_only) {
    stop("These data store no integration specification to rebuild the ",
         "points from. Rerun add_integration().", call. = FALSE)
  }
  agd <- data$agd$data
  # A declared categorical group is judged on its level code, as for
  # two-treatment data: the points must hold one level each (an impossible
  # profile is an error, at the points that carry mass), and are collapsed
  # to the group's dimension.
  groups <- .data_groups(data)
  X_orig <- .collapse_checked(data$integration_points, groups,
                              "The integration points",
                              .point_weights(data$integration_counts))
  covs <- dimnames(X_orig)[[3L]]
  n_agd <- dim(X_orig)[[1L]]
  n_int_orig <- data$n_int
  n_int_double <- n_int_orig * 2L
  skip <- .strata_rows_of(data)
  sub_rows <- .subgroup_rows(agd)
  .warn_upper_tail_replay(.stored_upper_tail(data), paste0(
    "check_integration() draws the doubled grid on the lower tail, so the ",
    "correlations of the two grids differ in sign for those covariates."
  ))

  stats_orig <- .int_stats(X_orig, covs, n_agd, data$integration_counts)
  # The doubled grid, and with `cor` the stored specifications at it. Strata
  # do not depend on `n_int`.
  doubled <- if (strata_only) data else suppressMessages(suppressWarnings(
    .regenerate_integration(data, cor, "`cor`", n_int = n_int_double)
  ))$data
  specs_used <- doubled$integration_specs %||%
    list(studies = list(list(rows = seq_len(n_agd), ds = NULL)))
  X_double <- .collapse_checked(doubled$integration_points, groups,
                                "The points of the doubled grid",
                                .point_weights(doubled$integration_counts))
  stats_double <- .int_stats(X_double, covs, n_agd,
                             doubled$integration_counts)
  rel_diff_mean <- abs(stats_orig$mean - stats_double$mean) /
    (abs(stats_double$mean) + abs(stats_double$sd) + 1e-8)
  rel_diff_sd <- abs(stats_orig$sd - stats_double$sd) /
    (abs(stats_double$sd) + 1e-8)

  # Each row's types from its own study's distributions.
  study_of <- integer(n_agd)
  dtypes_of <- vector("list", length(specs_used$studies))
  for (s in seq_along(specs_used$studies)) {
    st <- specs_used$studies[[s]]
    study_of[st$rows] <- s
    if (is.null(st$ds)) next
    dtypes_of[[s]] <- do.call(get_distribution_type, c(
      st$ds,
      list(data = .drawn_type_rows(agd[st$rows, , drop = FALSE],
                                   which(st$rows %in% skip)))
    ))
  }
  type_at <- function(r, cv) {
    d <- dtypes_of[[study_of[[r]]]]
    if (is.null(d)) NA_character_ else unname(d[cv])
  }
  binary <- mapply(function(r, cv) isTRUE(type_at(r, cv) == "binary"),
                   stats_orig$agd_row, stats_orig$covariate)

  target_mean <- target_sd <- numeric(nrow(stats_orig))
  for (i in seq_len(nrow(stats_orig))) {
    cv <- stats_orig$covariate[i]
    r <- stats_orig$agd_row[i]
    # A categorical group reports no mean of its level code.
    target_mean[i] <- .agd_summary(agd, cv, "_mean", r)
    sd_col <- paste0(cv, "_sd")
    target_sd[i] <- if (binary[[i]]) {
      if (isTRUE(target_mean[i] >= 0 && target_mean[i] <= 1)) {
        sqrt(target_mean[i] * (1 - target_mean[i]))
      } else {
        NA_real_
      }
    } else if (sd_col %in% names(agd)) {
      as.numeric(agd[[sd_col]][r])
    } else {
      NA_real_
    }
  }
  conditional <- stats_orig$agd_row %in% sub_rows
  target_mean[conditional] <- NA_real_
  target_sd[conditional] <- NA_real_
  target_scale <- abs(target_mean) +
    ifelse(is.finite(target_sd), abs(target_sd), 0) + 1e-8
  target_diff_mean <- abs(stats_orig$mean - target_mean) / target_scale
  n_row <- .grid_row_patients(data$integration_counts, n_agd)
  N <- n_row[stats_orig$agd_row]
  sample_sd <- !binary & is.finite(N) & N > 1
  sd_for_target <- stats_orig$sd
  sd_for_target[sample_sd] <- sd_for_target[sample_sd] *
    sqrt(N[sample_sd] / (N[sample_sd] - 1))
  target_diff_sd <- abs(sd_for_target - target_sd) / (abs(target_sd) + 1e-8)

  judged <- .margin_judgments(X_orig, agd, specs, skip)
  if (length(skip) && !is.null(specs)) {
    # A row given as strata in a study with declarations: its declarations
    # are judged against its summaries; its points, the strata, are not
    # judged against them. Judged alone, so that no drawn row shares a
    # representative with it.
    strata_judged <- .margin_judgments(X_orig, agd, specs,
                                       setdiff(seq_len(n_agd), skip))
    if (!is.null(strata_judged)) {
      strata_judged$grid_error <- NA_real_
      judged <- rbind(judged, strata_judged)
    }
  }
  strata_row <- stats_orig$agd_row %in% skip
  key <- paste(stats_orig$agd_row, stats_orig$covariate)
  at <- if (is.null(judged)) integer(0) else
    match(key, paste(judged$agd_row, judged$covariate))
  pick <- function(col) {
    if (is.null(judged)) rep(NA_real_, length(key)) else judged[[col]][at]
  }
  sd_declared <- pick("declared_sd")
  scale_res <- ifelse(is.finite(sd_declared) & sd_declared > 0, sd_declared,
                      stats_double$sd)
  d_mean <- abs(stats_orig$mean - stats_double$mean)
  d_sd <- abs(stats_orig$sd - stats_double$sd)
  # A margin with no spread on either grid (a constant) is judged by
  # equality: 0 when the grids agree, beyond every budget when not. An
  # error that is not a number stays `NaN`.
  tol <- .spread_floor(stats_double$mean)
  constant_res <- !binary & is.finite(scale_res) & scale_res <= tol
  res_ratio <- ifelse(
    binary,
    d_mean / (0.75 / n_int_orig),
    pmax(d_mean / (.grid_budget$mean * scale_res),
         d_sd / (.grid_budget$sd * scale_res))
  )
  res_ratio[constant_res] <- ifelse(d_mean[constant_res] <= tol[constant_res] &
                                      d_sd[constant_res] <= tol[constant_res],
                                    0, Inf)
  # A declared group's level code: its cumulative probabilities, as the
  # two-treatment check compares them.
  res_ratio <- .group_resolution(res_ratio, stats_orig, groups, X_orig,
                                 X_double, data$integration_counts,
                                 doubled$integration_counts, n_int_orig)
  res_ratio[is.na(res_ratio)] <- NaN
  res_ratio[strata_row] <- NA_real_

  result <- data.frame(
    covariate = stats_orig$covariate,
    agd_row = stats_orig$agd_row,
    study = as.character(agd[[".study"]])[stats_orig$agd_row],
    treatment = as.character(agd[[".trt"]])[stats_orig$agd_row],
    mean_current = round(stats_orig$mean, 6),
    mean_doubled = round(stats_double$mean, 6),
    rel_diff_mean = round(rel_diff_mean, 6),
    mean_target = round(target_mean, 6),
    rel_diff_mean_target = round(target_diff_mean, 6),
    sd_current = round(stats_orig$sd, 6),
    sd_doubled = round(stats_double$sd, 6),
    rel_diff_sd = round(rel_diff_sd, 6),
    sd_target = round(target_sd, 6),
    rel_diff_sd_target = round(target_diff_sd, 6),
    mean_declared = round(pick("declared_mean"), 6),
    sd_declared = round(sd_declared, 6),
    resolution_error = round(res_ratio, 4),
    grid_error = round(pick("grid_error"), 4),
    declaration_error = round(pick("declaration_error"), 4),
    stringsAsFactors = FALSE
  )

  # The errors the verdicts are formed from, before rounding. Under the
  # ranked construction the two grids of a binary or categorical margin
  # differ by rounding alone (see check_integration()), which measures no
  # resolution.
  lattice <- identical(.spec_construction(specs), "ranked") &
    (binary | stats_orig$covariate %in% names(groups))
  errors <- data.frame(
    agd_row = stats_orig$agd_row,
    resolution_error = ifelse(lattice, NA_real_, res_ratio),
    grid_error = pick("grid_error"),
    declaration_error = pick("declaration_error")
  )
  all_strata <- all(seq_len(n_agd) %in% skip)
  out <- list(marginals = result,
              verdict = .budget_verdicts(errors, all_strata))

  cor_rows <- NULL
  if (isTRUE(check_joint) && length(covs) >= 2L) {
    cor_rows <- .study_correlations(data, doubled, specs_used, X_orig,
                                    X_double, stats_orig, target_sd, covs,
                                    skip, sub_rows)
    out$verdict <- c(out$verdict, cor_rows$verdict)
    out$correlations <- cor_rows$diff
    out$correlation_pairs <- cor_rows$pairs
  }
  out$rows <- .row_verdicts(errors, cor_rows$exact,
                            out$correlation_pairs$applicable, agd, skip,
                            sub_rows)
  if (!is.null(agd[[".input_row"]])) {
    out$marginals <- .with_input_row(out$marginals, agd)
    out$correlations <- .with_input_row(out$correlations, agd)
    out$rows <- .with_input_row(out$rows, agd)
    for (k in c("omitted", "not_applicable", "unresolved",
                "given_as_strata")) {
      if (!is.null(out$correlation_pairs[[k]])) {
        out$correlation_pairs[[k]] <- .with_input_row(
          out$correlation_pairs[[k]], agd
        )
      }
    }
  }
  # The cells of joint arms, judged as rows.
  out <- .with_joint_cell_checks(out, data, if (!is.null(cor)) doubled)
  if (verbose) {
    .print_study_check(out, n_int_orig, n_int_double, agd,
                       lattice = any(lattice & !strata_row))
  }
  out <- .with_nominal_check(out, data, groups, verbose)
  if (verbose) .print_joint_cells(out)
  .warn_not_finite(out)
  invisible(out)
}


#' The largest error, an error that is not a number never dropped
#'
#' `NA` marks a judgment that does not apply or could not be formed and is
#' left out; `NaN` is arithmetic that should have given a number and did
#' not, and makes the result `NaN`. `Inf` is an error beyond every budget,
#' such as a constant judged unequal.
#' @noRd
.max_or_nan <- function(x) {
  if (any(is.nan(x))) return(NaN)
  x <- x[!is.na(x)]
  if (!length(x)) NA_real_ else max(x)
}


#' A verdict from errors in units of their budget: `"not finite"` when any is
#' `NaN`, otherwise as `.moment_verdict()` at a budget of one
#' @noRd
.error_verdict <- function(x, pass) {
  v <- .max_or_nan(x)
  if (is.nan(v)) "not finite" else .moment_verdict(v, 1 + 1e-9, pass)
}


#' The verdicts of the marginal errors over their rows, as the two-treatment
#' check forms them
#'
#' With every row given as strata, no point is drawn: the resolution and the
#' points against the declarations are `"given as strata"`.
#' @noRd
.budget_verdicts <- function(errors, all_strata = FALSE) {
  drawn <- function(v) if (all_strata) "given as strata" else v
  list(
    resolution = drawn(.error_verdict(errors$resolution_error, "stable")),
    target_moments = drawn(.error_verdict(errors$grid_error, "close")),
    declaration = .error_verdict(errors$declaration_error, "close")
  )
}


#' The correlations of the check, study by study
#'
#' Each study's rows on its own latent matrix (that of the doubled grid's
#' specification, the stored one unless `cor` gave another), its own
#' `cor_adjust` and its own target: the value its latent matrix implies at
#' each row's margins under the exact maps, its covariate-scale `cor` under
#' the legacy maps, none for a latent matrix given with `cor_adjust =
#' "none"`. The arithmetic is that of the two-treatment check
#' (`.exact_row_targets()`, `.int_cor_stats()`, `.int_cor_pair_status()`).
#' @return A list: `diff` (the pair table with `study` and `treatment`),
#'   `exact` (its differences before rounding, by which they are judged),
#'   `pairs`, and `verdict` (`target_correlation`, `resolution_correlation`).
#' @noRd
.study_correlations <- function(data, doubled, specs_used, X_orig, X_double,
                                stats_orig, target_sd, covs, skip, sub_rows) {
  agd <- data$agd$data
  diffs <- list()
  exacts <- list()
  unresolved <- list()
  compared_target <- FALSE
  for (st in specs_used$studies) {
    rows <- st$rows
    # A study wholly given as strata declares nothing: its rows' realized
    # correlations, weighted by their counts, are reported, with no target.
    method <- st$cor_adjust %||% "pearson"
    latent_target <- identical(method, "none")
    cor_target <- if (latent_target) NULL else st$cor
    latent <- implied <- NULL
    if (!is.null(st$ds) && identical(.spec_mapping(st), "exact") &&
          !latent_target) {
      latent <- st$copula_cor
      dimnames(latent) <- list(covs, covs)
      dtypes <- do.call(get_distribution_type, c(
        st$ds,
        list(data = .drawn_type_rows(agd[rows, , drop = FALSE],
                                     which(rows %in% skip)))
      ))
      targets <- .exact_row_targets(latent, st$ds, dtypes,
                                    agd[rows, , drop = FALSE], method,
                                    which(rows %in% skip),
                                    which(rows %in% sub_rows))
      implied <- targets$implied
      if (nrow(targets$unresolved)) {
        targets$unresolved$agd_row <- rows[targets$unresolved$agd_row]
        unresolved[[length(unresolved) + 1L]] <- targets$unresolved
      }
    }
    if (latent_target) method <- "pearson"
    compared_target <- compared_target || !is.null(cor_target) ||
      !is.null(implied)
    counts <- data$integration_counts
    counts_d <- doubled$integration_counts
    stats <- .int_cor_stats(
      X_orig[rows, , , drop = FALSE], X_double[rows, , , drop = FALSE], covs,
      length(rows), cor_target = cor_target, cor_method = method,
      counts = if (is.null(counts)) NULL else counts[rows, , drop = FALSE],
      counts_double = if (is.null(counts_d)) NULL else
        counts_d[rows, , drop = FALSE],
      latent = latent, implied = implied
    )
    d <- stats$diff
    d$agd_row <- rows[d$agd_row]
    if (latent_target) d$cor_target <- NA_real_
    e <- cbind(agd_row = d$agd_row, stats$exact)
    # Strata are the same at any `n_int` and are not drawn to a target.
    for (v in c("abs_diff", "abs_diff_target")) {
      none <- d$agd_row %in% c(skip, if (v == "abs_diff_target") sub_rows)
      d[[v]][none] <- NA_real_
      e[[v]][none] <- NA_real_
    }
    diffs[[length(diffs) + 1L]] <- d
    exacts[[length(exacts) + 1L]] <- e
  }
  diff <- do.call(rbind, diffs)
  exact <- do.call(rbind, exacts)[order(diff$agd_row), , drop = FALSE]
  diff <- diff[order(diff$agd_row), , drop = FALSE]
  rownames(diff) <- NULL
  diff <- cbind(diff[1L], study = as.character(agd[[".study"]])[diff$agd_row],
                treatment = as.character(agd[[".trt"]])[diff$agd_row],
                diff[-1L], stringsAsFactors = FALSE)
  drawn_pair <- !diff$agd_row %in% skip
  pairs <- .int_cor_pair_status(diff[drawn_pair, , drop = FALSE], stats_orig,
                                target_sd)
  applicable <- logical(nrow(diff))
  applicable[drawn_pair] <- pairs$applicable
  pairs$applicable <- applicable
  pairs$given_as_strata <- diff[!drawn_pair, c("agd_row", "pair"),
                                drop = FALSE]
  rownames(pairs$given_as_strata) <- NULL
  unresolved <- if (length(unresolved)) do.call(rbind, unresolved) else
    data.frame(agd_row = integer(0), pair = character(0),
               reason = character(0), stringsAsFactors = FALSE)
  pairs$unresolved <- unresolved
  applicable <- exact[pairs$applicable, , drop = FALSE]
  max_cor_diff <- .max_or_nan(applicable$abs_diff)
  max_target <- if (!compared_target) NA_real_ else
    .max_or_nan(applicable$abs_diff_target)
  qualify <- function(verdict, pass, measured) {
    if (identical(verdict, pass) && measured < pairs$expected) "partial" else
      verdict
  }
  verdict <- list(
    target_correlation = if (!any(drawn_pair)) {
      "given as strata"
    } else if (!compared_target) {
      "unavailable"
    } else {
      qualify(.error_verdict(max_target / .grid_budget$cor, "close"), "close",
              pairs$measured - nrow(unresolved))
    },
    resolution_correlation = if (!any(drawn_pair)) {
      "given as strata"
    } else {
      qualify(.error_verdict(max_cor_diff / .grid_budget$cor, "stable"),
              "stable", pairs$measured_resolution)
    }
  )
  list(diff = diff, exact = exact, pairs = pairs, verdict = verdict)
}


#' One verdict per aggregate row
#'
#' The verdicts of the check formed over one row's entries: `resolution`,
#' `target_moments` and `declaration` from its marginal rows, and, with
#' correlations, `target_correlation` and `resolution_correlation` from its
#' pairs with a correlation to realize. `points` says how the row reached
#' its points: `"drawn"`, `"given as strata"` (set_strata()) or `"drawn
#' given a subgroup"` (a row of a subgroup table). A row given as strata
#' takes its strata as points, the same at any `n_int` and not drawn from
#' its declarations, so its resolution, its points against its declarations
#' and its correlations against a target are `"given as strata"`; its
#' declarations against its summaries are judged when its study declares
#' distributions. `worst` is the largest of the row's errors in units of
#' their budgets (the correlation differences over 0.02), by which the
#' printed table orders the rows; `status` is `"review"` when any verdict of
#' the row is, `"close"` when none is and one passed, `"given as strata"`
#' for a row given as strata with nothing to judge, and `"unavailable"`
#' when no verdict could be formed.
#' @param errors The marginal errors before rounding, by `agd_row`.
#' @param correlations The correlation differences before rounding, by
#'   `agd_row`, or `NULL`.
#' @noRd
.row_verdicts <- function(errors, correlations, applicable, agd,
                          skip = integer(0), sub_rows = integer(0)) {
  rows <- sort(unique(errors$agd_row))
  drawn_only <- c("resolution", "target_moments", "target_correlation",
                  "resolution_correlation")
  out <- lapply(rows, function(r) {
    m <- errors[errors$agd_row == r, , drop = FALSE]
    e <- c(resolution = .max_or_nan(m$resolution_error),
           target_moments = .max_or_nan(m$grid_error),
           declaration = .max_or_nan(m$declaration_error))
    if (!is.null(correlations)) {
      keep <- correlations$agd_row == r
      if (!is.null(applicable)) keep <- keep & applicable
      cr <- correlations[keep, , drop = FALSE]
      e <- c(e, target_correlation = .max_or_nan(cr$abs_diff_target) /
               .grid_budget$cor,
             resolution_correlation = .max_or_nan(cr$abs_diff) /
               .grid_budget$cor)
    }
    v <- vapply(e, function(x) {
      if (is.nan(x)) "not finite" else if (is.na(x)) "unavailable" else
        if (x <= 1 + 1e-9) "close" else "review"
    }, "")
    strata <- r %in% skip
    if (strata) v[names(v) %in% drawn_only] <- "given as strata"
    status <- .row_status(v, strata)
    points <- if (strata) "given as strata" else if (r %in% sub_rows)
      "drawn given a subgroup" else "drawn"
    data.frame(agd_row = r, study = as.character(agd[[".study"]])[[r]],
               treatment = as.character(agd[[".trt"]])[[r]], points = points,
               t(v), worst = round(.max_or_nan(e), 4), status = status,
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}


#' A row's status from its verdicts
#'
#' `"not finite"` when any verdict is: an error that is not a number fails
#' the row loudly. Then `"review"` when any is, `"close"` when one passed,
#' `"given as strata"` for a row given as strata with nothing to judge, and
#' `"unavailable"` otherwise.
#' @noRd
.row_status <- function(v, strata = FALSE) {
  v <- v[!is.na(v)]
  if (any(v == "not finite")) {
    "not finite"
  } else if (any(v == "review")) {
    "review"
  } else if (any(v %in% c("close", "stable"))) {
    "close"
  } else if (strata) {
    "given as strata"
  } else {
    "unavailable"
  }
}


#' Warn when any judgment of a check is not a number
#' @noRd
.warn_not_finite <- function(out) {
  bad <- names(Filter(function(v) identical(v, "not finite"), out$verdict))
  rows <- out$rows$agd_row[out$rows$status %in% "not finite"]
  if (!length(bad) && !length(rows)) return(invisible(out))
  warning(sprintf(paste0(
    "check_integration() could not compute %s%s: an error came out as not ",
    "a number, so these points are not judged. Check the declared ",
    "distributions of %s."
  ), if (length(bad)) paste0("`", bad, "`", collapse = ", ") else
    "every judgment",
  if (length(rows)) paste0(" (aggregate rows ", paste(rows, collapse = ", "),
                           ")") else "",
  if (length(rows)) "those rows" else "the rows judged"), call. = FALSE)
  invisible(out)
}


#' Print the check of data of the second shape
#'
#' The overall verdicts, the rows counted by status, and the rows with the
#' largest errors first (at most ten), each named by study, treatment and
#' row.
#' @param lattice Whether a drawn row has a margin left out of the
#'   resolution.
#' @noRd
.print_study_check <- function(out, n_int_orig, n_int_double, agd,
                               lattice = FALSE) {
  if (all(out$rows$points == "given as strata")) {
    cat(sprintf(paste("Integration check: every one of %d aggregate rows is",
                      "given as strata\n"), nrow(out$rows)))
  } else {
    cat(sprintf("Integration check: n_int = %d vs %d, %d aggregate rows\n",
                n_int_orig, n_int_double, nrow(out$rows)))
  }
  cat("Errors in units of the accuracy budget (within budget at 1 or below):",
      "a binary prevalence\nor cumulative probability of a count within",
      "1 / (2 n_int), a mean within 0.01 SD,\nan SD within 0.02 SD, a",
      "correlation within 0.02.\n")
  v <- unlist(out$verdict)
  cat(paste(sprintf("  %s: %s", names(v), v), collapse = "\n"), "\n")
  if (lattice) {
    cat(paste0(
      "Binary and categorical margins are left out of the resolution: ",
      "their two grids differ\nonly by rounding, within 3 / (4 n_int) by ",
      "construction.\n"
    ))
  }
  counts <- table(factor(out$rows$status,
                         c("not finite", "review", "close", "given as strata",
                           "unavailable")))
  counts <- counts[counts > 0 |
                     !names(counts) %in% c("given as strata", "not finite")]
  cat(sprintf("Rows: %s.\n", paste(sprintf("%d %s", counts, names(counts)),
                                   collapse = ", ")))
  ord <- order(-ifelse(is.na(out$rows$worst), -Inf, out$rows$worst))
  top <- utils::head(out$rows[ord, , drop = FALSE], 10L)
  top <- top[!is.na(top$worst), , drop = FALSE]
  if (nrow(top)) {
    cat("Largest errors, by row:\n")
    cat(paste(sprintf("  %-12s %-10s row %-8s %s, largest error %.3f",
                      top$study, top$treatment,
                      .agd_row_text(agd, top$agd_row), top$status, top$worst),
              collapse = "\n"), "\n")
    if (nrow(out$rows) > nrow(top)) {
      cat(sprintf("  ... and %d more rows; see `rows`.\n",
                  nrow(out$rows) - nrow(top)))
    }
  }
  if (any(out$rows$points == "given as strata")) {
    cat("A row given as strata takes its strata as points, at any n_int:",
        "its resolution and its\npoints against its declarations do not",
        "apply; its declarations against its summaries\nand its realized",
        "correlations, weighted by the counts, do.\n")
  }
  if (any(out$rows$status == "review")) {
    cat("A row under review: increase n_int (a margin with a heavy tail may",
        "need many more points),\nor check its declaration against the",
        "summaries it reports. The realized correlation of a\ndiscrete and",
        "a continuous margin converges slowly as n_int grows.\n")
  }
  invisible()
}
