# Accuracy of the integration points ---------------------------------------------
#
# The judgments add_integration() warns on and check_integration() reports:
# the points of a drawn row against the distributions declared for it (grid
# error), and those distributions against the summaries the row reports
# (declaration error), kept apart.


#' The accuracy budgets of the integration points
#'
#' A mean within `mean` declared SD, an SD within `sd` declared SD (the
#' population SD of the points), a correlation within `cor` of the value the
#' latent matrix implies at the row's margins. A binary prevalence and each
#' cumulative probability of an integer-valued margin are judged against
#' `1 / (2 n_int)`, the rounding of the midpoint ranks.
#' @noRd
.grid_budget <- list(mean = 0.01, sd = 0.02, cor = 0.02)


#' The rows of each study whose points are drawn from their declarations
#'
#' Rows given as strata and rows of subgroup tables (drawn given their
#' conditions) are left out. Rows whose declared distributions read the same
#' values share one representative: within a study they have the same points
#' and the same declared distributions, so whatever is computed from those
#' alone is shared; a row's reported summaries are its own and are read for
#' each row.
#' @return A list over studies of lists: `st` (the study's specification),
#'   `rows` (its drawn rows) and `rep` (each row's representative).
#' @noRd
.judged_rows <- function(specs, agd, skip) {
  out <- list()
  for (st in specs$studies) {
    if (is.null(st$ds)) next
    rows <- setdiff(st$rows, c(skip, .subgroup_rows(agd)))
    if (!length(rows)) next
    keys <- vapply(rows, function(r) {
      row <- as.list(agd[r, , drop = FALSE])
      paste(vapply(st$ds, function(d) {
        vals <- lapply(d$args, function(a) {
          tryCatch(eval_distr_arg(a, row, d$envir), error = function(e) NA)
        })
        paste(format(unlist(vals), digits = 17L), collapse = ",")
      }, ""), collapse = "\r")
    }, "")
    out[[length(out) + 1L]] <- list(st = st, rows = rows,
                                    rep = rows[match(keys, keys)])
  }
  out
}


#' Grid and declaration errors of the margins of the drawn rows
#'
#' For each drawn row (`.judged_rows()`) and covariate: the grid's mean and
#' population SD; the declared distribution's mean and SD
#' (`.distr_moments()`); the row's reported summaries (`<cov>_mean`,
#' `<cov>_sd`); `grid_error`, the largest departure of the grid from the
#' declared distribution in units of its budget (`.grid_budget`): for a
#' binary or count margin the largest error of a cumulative probability
#' over `1 / (2 n_int)`, otherwise the mean error over `0.01` SD and the SD
#' error over `0.02` SD; and `declaration_error`, the departure of the
#' declared distribution from the reported summaries in the same units (the
#' mean over `0.01` SD, the SD over `0.02` SD, against the reported SD when
#' there is one). A value at or below one is within budget; `NA` where a
#' moment cannot be established or nothing is reported.
#' @param X The points, `[n_agd_rows, n_int, n_cov]`.
#' @noRd
.margin_judgments <- function(X, agd, specs, skip = integer(0)) {
  n_int <- dim(X)[[2L]]
  covs_all <- dimnames(X)[[3L]]
  order_of <- covs_all
  out <- list()
  for (g in .judged_rows(specs, agd, skip)) {
    st <- g$st
    reps <- unique(g$rep)
    # A declared categorical group is judged on its level code: each
    # cumulative probability against 1 / (2 n_int).
    Xs <- .judged_points(X, st)
    covs <- dimnames(Xs)[[3L]]
    order_of <- union(order_of, covs)
    one <- lapply(reps, function(r) {
      row <- as.list(agd[r, , drop = FALSE])
      do.call(rbind, lapply(covs, function(k) {
        d <- st$ds[[k]]
        x <- Xs[r, , k]
        type <- unname(get_distribution_type(d, data = row))
        dm <- tryCatch(.distr_moments(d, row, k, st$study),
                       error = function(e) c(NA_real_, NA_real_))
        gm <- mean(x)
        gs <- sqrt(mean((x - gm)^2))
        # A margin whose SD is zero to rounding (a constant declared through
        # a continuous quantile function) is judged by equality, to the
        # spacing of doubles at its mean, never to a multiple of the mean
        # that a real spread at a far location falls below.
        tol <- if (is.finite(dm[[1L]])) .spread_floor(dm[[1L]]) else 0
        constant <- is.finite(dm[[2L]]) && dm[[2L]] <= tol
        grid_error <- if (type == "continuous") {
          if (constant) {
            if (all(abs(x - dm[[1L]]) <= tol)) 0 else Inf
          } else if (is.finite(dm[[2L]])) {
            max(abs(gm - dm[[1L]]) / (.grid_budget$mean * dm[[2L]]),
                abs(gs - dm[[2L]]) / (.grid_budget$sd * dm[[2L]]))
          } else {
            NA_real_
          }
        } else {
          lv <- tryCatch(.distr_level_tail(d, row), error = function(e) NULL)
          if (is.null(lv)) {
            NA_real_
          } else if (!length(lv$k)) {
            if (all(x == lv$lo)) 0 else Inf
          } else {
            emp <- vapply(lv$k, function(v) mean(x <= v), 0)
            max(abs(emp - (1 - lv$upper))) * 2 * n_int
          }
        }
        data.frame(covariate = k, type = type, grid_mean = gm, grid_sd = gs,
                   declared_mean = dm[[1L]], declared_sd = dm[[2L]],
                   grid_error = grid_error, constant = constant, tol = tol,
                   stringsAsFactors = FALSE)
      }))
    })
    names(one) <- reps
    # The points and the declared distribution are shared by the rows of a
    # representative; the summaries each row reports are its own.
    for (r in g$rows) {
      tab <- one[[as.character(g$rep[match(r, g$rows)])]]
      sm <- vapply(tab$covariate, function(k) .agd_summary(agd, k, "_mean", r),
                   numeric(1))
      ss <- vapply(tab$covariate, function(k) .agd_summary(agd, k, "_sd", r),
                   numeric(1))
      tab$declaration_error <- vapply(seq_len(nrow(tab)), function(i) {
        .declaration_error(tab$type[[i]], c(tab$declared_mean[[i]],
                                            tab$declared_sd[[i]]),
                           tab$constant[[i]], tab$tol[[i]], sm[[i]], ss[[i]])
      }, numeric(1))
      tab$summary_mean <- unname(sm)
      tab$summary_sd <- unname(ss)
      # A categorical group reports no summary of its level code: each
      # level's declared probability is judged against its indicator's
      # reported mean, a binary prevalence's budget.
      tab$declaration_detail <- NA_character_
      for (i in which(tab$covariate %in% names(.spec_groups(st)))) {
        k <- tab$covariate[[i]]
        lv <- .categorical_level_judgment(.spec_groups(st)[[k]], st$ds[[k]],
                                          as.list(agd[r, , drop = FALSE]),
                                          agd, r, tab$tol[[i]])
        tab$declaration_error[[i]] <- lv$error
        tab$declaration_detail[[i]] <- lv$detail
      }
      tab <- tab[, c("covariate", "type", "grid_mean", "grid_sd",
                     "declared_mean", "declared_sd", "summary_mean",
                     "summary_sd", "grid_error", "declaration_error",
                     "declaration_detail")]
      out[[length(out) + 1L]] <- cbind(agd_row = r, tab)
    }
  }
  if (!length(out)) return(NULL)
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res[order(res$agd_row, match(res$covariate, order_of)), , drop = FALSE]
}


#' The points of a study in the dimensions of its specification
#'
#' Points over the model's covariates with each declared categorical group
#' of the study collapsed to its level code (`.collapse_checked()`), unless
#' they are in those dimensions already.
#' @noRd
.judged_points <- function(X, st) {
  groups <- .spec_groups(st)
  if (!length(groups) || all(names(groups) %in% dimnames(X)[[3L]])) return(X)
  .collapse_checked(X, groups, "The integration points")
}


#' Collapse points to the generator's dimensions, refusing impossible
#' profiles first
#'
#' `.collapse_points()` maps each group's indicators to a level code by a
#' weighted sum, which loses information: `(g2, g3) = (2, 0)` and `(0, 1)`
#' give the same code. So the points are checked to hold one level of each
#' group at every point that carries mass (`.check_categorical_points()`)
#' before they are collapsed; every reader that collapses points calls this.
#' A point whose indicators are not all finite numbers is left to the
#' readers' own handling of points that are not finite: its code is not a
#' number either, and its error reads "not finite".
#' @param weights Point weights `[rows, n_int]`, or `NULL` for equal weights.
#' @param ... `unit` and `labels` of `.check_categorical_points()`.
#' @noRd
.collapse_checked <- function(X, groups, what, weights = NULL, ...) {
  if (!length(groups)) return(X)
  if (is.null(weights)) {
    weights <- matrix(1 / dim(X)[[2L]], dim(X)[[1L]], dim(X)[[2L]])
  }
  ind <- unlist(lapply(groups, `[[`, "indicators"))
  finite <- apply(is.finite(X[, , ind, drop = FALSE]), c(1L, 2L), all)
  weights[!finite] <- 0
  .check_categorical_points(X, groups, what, weights, ...)
  .collapse_points(X, groups)
}


#' One reported summary of a covariate on an aggregate row, `NA` when the
#' column is absent or not a number
#' @noRd
.agd_summary <- function(agd, k, suffix, r) {
  v <- suppressWarnings(as.numeric(agd[[paste0(k, suffix)]][r]))
  if (!length(v)) NA_real_ else v
}


#' The spread doubles cannot tell from none at a location
#'
#' Eight units of rounding (`.Machine$double.eps`) at `location`: a constant
#' and a mean of it computed by quadrature differ by less, while a declared
#' SD at a location far from zero (1 at a mean of 1e14, some 45 units)
#' exceeds it. A tolerance proportional to the location, such as `1e-8`
#' times it, would take such a spread for none.
#' @param location The mean, or the value of a constant.
#' @return A nonnegative number, zero at a location of zero.
#' @noRd
.spread_floor <- function(location) {
  8 * .Machine$double.eps * abs(location)
}


#' A declared distribution against one row's reported summaries
#'
#' In units of the budget: the mean over `0.01` SD, and for a continuous
#' covariate the SD over `0.02` SD, against the reported SD when there is
#' one. A reported SD is unreported when missing, zero when at most `tol`
#' (`.spread_floor()` at the declared mean: a constant population), and a
#' scale otherwise; a binary margin's SD is its
#' prevalence's and is not compared. Zero spread on either side is judged by
#' equality, a constant against a variable population being an error at any
#' mean. A declared distribution without a finite mean and SD cannot have
#' the reported summaries (`Inf`); nothing reported gives `NA`.
#' @param dm The declared mean and SD; `constant` whether that SD is zero to
#'   `tol`.
#' @param sm,ss The row's reported mean and SD.
#' @noRd
.declaration_error <- function(type, dm, constant, tol, sm, ss) {
  continuous <- type == "continuous"
  sd_known <- continuous && is.finite(ss)
  sd_zero <- sd_known && ss <= tol
  if (!is.finite(sm)) return(NA_real_)
  if (!all(is.finite(dm))) return(Inf)
  if (constant || sd_zero) {
    same_spread <- constant && (!sd_known || sd_zero)
    return(if (same_spread && abs(dm[[1L]] - sm) <= tol) 0 else Inf)
  }
  scale <- if (sd_known) ss else dm[[2L]]
  e <- abs(dm[[1L]] - sm) / (.grid_budget$mean * scale)
  if (sd_known) e <- max(e, abs(dm[[2L]] - ss) / (.grid_budget$sd * ss))
  e
}


#' Requested, latent, implied and realized correlations of the drawn rows
#'
#' For each study integrated under the exact maps with a covariate-scale
#' correlation, each drawn row and each pair of covariates: the correlation
#' requested (`cor_target`, the study's covariate-scale matrix), the latent
#' value (`cor_latent`), the value the latent matrix implies at the row's
#' margins (`cor_implied`, `.exact_row_targets()`) and the value the points
#' realize (`cor_realized`), on the scale of the study's `cor_adjust`, by the
#' arithmetic of check_integration() (`.int_cor_stats()`). A study under the
#' legacy maps reports its requested and realized values only; a latent
#' matrix given with `cor_adjust = "none"` reports the latent and realized
#' (Pearson) values.
#' @param counts `data$integration_counts`, or `NULL`.
#' @return A data frame, `NULL` with fewer than two covariates or no drawn
#'   row.
#' @noRd
.row_correlations <- function(X, agd, specs, skip = integer(0),
                              counts = NULL) {
  X_all <- X
  if (dim(X)[[3L]] < 2L) return(NULL)
  out <- list()
  for (g in .judged_rows(specs, agd, skip)) {
    st <- g$st
    reps <- unique(g$rep)
    # A declared categorical group is one dimension, its level code.
    X <- .judged_points(X_all, st)
    covs <- dimnames(X)[[3L]]
    if (length(covs) < 2L) next
    scale <- st$cor_adjust %||% "pearson"
    latent <- st$copula_cor
    dimnames(latent) <- list(covs, covs)
    implied <- NULL
    method <- if (scale == "none") "pearson" else scale
    if (identical(.spec_mapping(st), "exact") && scale != "none") {
      dtypes <- do.call(get_distribution_type,
                        c(st$ds, list(data = agd[reps[[1L]], , drop = FALSE])))
      implied <- .exact_row_targets(latent, st$ds, dtypes,
                                    agd[reps, , drop = FALSE], scale,
                                    integer(0), integer(0))$implied
    }
    target <- if (scale == "none") NULL else st$cor
    Xr <- X[reps, , , drop = FALSE]
    cr <- if (is.null(counts)) NULL else counts[reps, , drop = FALSE]
    tab <- .int_cor_stats(Xr, Xr, covs, length(reps), cor_target = target,
                          cor_method = method, counts = cr, counts_double = cr,
                          latent = latent, implied = implied)$diff
    tab$cor_realized <- tab$cor_current
    tab <- tab[, c("agd_row", "covariate_1", "covariate_2", "pair",
                   "cor_method", "cor_target", "cor_latent", "cor_implied",
                   "cor_realized")]
    for (r in g$rows) {
      one <- tab[tab$agd_row == match(g$rep[match(r, g$rows)], reps), ,
                 drop = FALSE]
      one$agd_row <- r
      out[[length(out) + 1L]] <- one
    }
  }
  if (!length(out)) return(NULL)
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res[order(res$agd_row), , drop = FALSE]
}


#' Warn on grid and declaration errors of new integration points
#'
#' The points of the ranked construction are judged against the budgets of
#' `.grid_budget`: a margin's grid error (`.margin_judgments()`), in one
#' warning of class `mlumr_integration_grid`; a declared
#' distribution whose moments depart from the row's reported summaries, in
#' another, of class `mlumr_integration_declaration`. The legacy
#' construction keeps the warning of release 0.2.2
#' (`.warn_integration_vs_agd_moments()`). Both are silenced by
#' `options(mlumr.quiet_integration_moments = TRUE)`. Correlations are not
#' judged here: the realized correlation of a discrete and a continuous
#' margin converges slowly in `n_int` (about `n_int^(-3/4)`), more slowly
#' than the estimates it feeds, and check_integration() reports it.
#' @noRd
.warn_integration_accuracy <- function(data, construction) {
  if (isTRUE(getOption("mlumr.quiet_integration_moments", FALSE))) {
    return(invisible())
  }
  agd <- data$agd$data
  X <- data$integration_points
  if (identical(construction, "legacy")) {
    return(.warn_integration_vs_agd_moments(X, agd, dimnames(X)[[3L]],
                                            skip = data$agd$strata$.row))
  }
  skip <- .strata_rows_of(data)
  m <- .margin_judgments(X, agd, data$integration_specs, skip)
  if (is.null(m)) return(invisible())
  n_int <- dim(X)[[2L]]
  fmt <- function(v) {
    vapply(v, function(x) format(signif(round(x, 12L), 4L)), "")
  }
  row_text <- function(r) .agd_row_text(agd, r)
  grid <- m[!is.na(m$grid_error) & m$grid_error > 1 + 1e-9, , drop = FALSE]
  lines <- if (nrow(grid)) {
    sprintf("%s (AgD row %s): grid mean %s, SD %s; declared mean %s, SD %s",
            grid$covariate, row_text(grid$agd_row), fmt(grid$grid_mean),
            fmt(grid$grid_sd), fmt(grid$declared_mean), fmt(grid$declared_sd))
  } else {
    character()
  }
  if (length(lines)) {
    msg <- sprintf(paste0(
      "With n_int = %d the integration points depart from the declared ",
      "distributions by more than the accuracy budget (a binary prevalence ",
      "or a cumulative probability of a count within 1 / (2 n_int), a mean ",
      "within 0.01 SD, an SD within 0.02 SD) for:\n  %s\nThe points weigh ",
      "equally, so the outer 1 / n_int of each margin sits at its median and ",
      "a margin with a heavy tail is understated at any n_int. Remedies: a ",
      "larger n_int, or declaring the covariate on a scale where its tail is ",
      "not heavy (its logarithm, for example). check_integration() reports ",
      "the errors. Silence with ",
      "options(mlumr.quiet_integration_moments = TRUE)."
    ), n_int, paste(unique(lines), collapse = "\n  "))
    .warn_classed(msg, "mlumr_integration_grid")
  }
  dec <- m[!is.na(m$declaration_error) & m$declaration_error > 1 + 1e-9, ,
           drop = FALSE]
  if (nrow(dec)) {
    lines <- sprintf(
      "%s (AgD row %s): declared mean %s, SD %s; reported mean %s, SD %s",
      dec$covariate, row_text(dec$agd_row),
      ifelse(is.finite(dec$declared_mean), fmt(dec$declared_mean),
             "not finite"),
      ifelse(is.finite(dec$declared_sd), fmt(dec$declared_sd), "not finite"),
      fmt(dec$summary_mean),
      ifelse(is.finite(dec$summary_sd), fmt(dec$summary_sd), "not reported")
    )
    # A categorical group: its levels' declared probabilities beside the
    # means its indicators report.
    level <- !is.na(dec$declaration_detail)
    lines[level] <- sprintf("%s (AgD row %s): %s", dec$covariate[level],
                            row_text(dec$agd_row[level]),
                            dec$declaration_detail[level])
    msg <- sprintf(paste0(
      "The distributions given in add_integration() disagree with the ",
      "summaries the aggregate rows report (a mean by more than 0.01 SD, an ",
      "SD by more than 0.02 SD) for:\n  %s\nThis is not an error of the ",
      "integration points: check that each distr() reads the row's summary ",
      "columns. Silence with options(mlumr.quiet_integration_moments = TRUE)."
    ), paste(unique(lines), collapse = "\n  "))
    .warn_classed(msg, "mlumr_integration_declaration")
  }
  invisible()
}


#' Raise a warning of a class of its own beside `warning`
#' @noRd
.warn_classed <- function(msg, class) {
  warning(structure(class = c(class, "warning", "condition"),
                    list(message = msg, call = NULL)))
}
