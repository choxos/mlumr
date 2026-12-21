# Diagnostics of fits of ordered categorical outcomes: the cut points a unit
# of LOO alone informs, the prior of the gaps in prior_summary() and
# prior_sensitivity(), the fit of each aggregate row, and the functions that
# have no ordered counterpart.

#' The free cut points of an ordered fit and the pointwise columns that read
#' each, for `.sole_informer_blocks()`
#'
#' A patient of category `j` reads the cut points on its two sides; an
#' aggregate row reads a cut point where a reported group ends there and the
#' group on one side of it holds patients (a group without patients enters no
#' likelihood term). The first cut point is 0 and is no parameter. Each block
#' names the gap below its cut point as its program parameter, so the blocks
#' share out the gaps one each; leaving a unit out moves the gap above it as
#' well.
#' @param object An `mlumr_fit`.
#' @param sd Its Stan data.
#' @return A list of blocks, each with `label`, `cols` and `pars`.
#' @noRd
.ordered_cut_blocks <- function(object, sd) {
  n_cat <- as.integer(sd$n_cat)
  if (n_cat < 3L) return(list())
  per_trt <- as.integer(sd$cut_per_treatment) == 1L
  set_of_mu <- if (per_trt) as.integer(sd$trt_of_mu) else rep(1L, sd$n_mu)
  set <- set_of_mu[c(as.integer(sd$mu_ipd), as.integer(sd$mu_agd))]
  y <- as.integer(sd$y_ipd)
  cats <- object$categories
  out <- list()
  for (t in sort(unique(set))) {
    for (k in 2:(n_cat - 1L)) {
      reads <- c(y == k | y == k + 1L, .ordered_rows_read_cut(sd, k))
      out[[length(out) + 1L]] <- list(
        label = sprintf("the cut point between `%s` and `%s`%s", cats[[k]],
                        cats[[k + 1L]],
                        if (per_trt) {
                          sprintf(" of %s", object$data$treatments$treatment[[t]])
                        } else {
                          ""
                        }),
        cols = which(reads & set == t),
        pars = sprintf("cut_gap.%d.%d", t, k - 1L)
      )
    }
  }
  out
}

#' Whether the likelihood of each aggregate row reads cut point `k`
#' @noRd
.ordered_rows_read_cut <- function(sd, k) {
  vapply(seq_len(sd$n_agd_rows), function(i) {
    if (sd$reported[i, k + 1L] != 1L) return(FALSE)
    below <- max(which(sd$reported[i, seq_len(k)] == 1L))
    sd$r_agd[i, below] > 0L || sd$r_agd[i, k + 1L] > 0L
  }, logical(1))
}

#' The line of prior_summary() on the default intercept prior's center
#' @noRd
.print_ordered_anchor <- function(object) {
  n_cat <- length(object$categories)
  if (n_cat < 3L || !isTRUE(object$priors$intercept[["default"]])) {
    return(invisible())
  }
  cat(sprintf(paste0(
    "  (centered where `%s` has probability 1/%d at the reference covariate\n",
    "   profile, whatever the cut points)\n"
  ), object$categories[[1L]], n_cat))
}

#' The gap prior block of prior_summary() for an ordered fit
#'
#' Nothing for other families, and nothing with two categories, which have
#' no gap.
#' @noRd
.print_ordered_gap_prior <- function(object, digits) {
  gap <- object$priors$gap_resolved
  if (is.null(gap) || length(object$categories) < 3L) return(invisible())
  sets <- if (identical(object$cutpoints, "treatment")) {
    "one set per treatment"
  } else {
    "one set for every treatment"
  }
  cat("Gaps between cut points (cut_gap, ", sets, "):\n", sep = "")
  if (identical(gap$type, "dirichlet")) {
    cat(sprintf(paste0(
      "  anchored Dirichlet(1, ..., 1): at linear predictor %s, where the\n",
      "  categories above `%s` have probability %s in all, their shares of it\n",
      "  are uniform over all splits\n  (package default)\n\n"
    ), format(gap$anchor_eta, digits = digits), object$categories[[1L]],
    format(gap$anchor_q, digits = digits)))
  } else {
    cat("  ", .format_prior(gap$prior, digits = digits), ", ",
        .constrained_prior_label(gap$prior), ", for each gap\n\n", sep = "")
  }
}

#' Check the scales of the gap prior sweep of prior_sensitivity()
#' @return `scales`, or `NULL` when none is given.
#' @noRd
.validate_gap_scales <- function(scales, fit) {
  if (is.null(scales)) return(NULL)
  if (!identical(fit$family, "ordered") || length(fit$categories) < 3L) {
    stop("`prior_aux_scales` sweeps the prior of the gaps between the cut ",
         "points of an ordered fit with three or more categories, and this ",
         "fit has none.", call. = FALSE)
  }
  .validate_scales(scales, "prior_aux_scales")
}

#' The gap prior of one refit of the sweep
#'
#' The anchored conditional Dirichlet has no scale, so a fit with it is
#' swept over independent half normal gaps.
#' @noRd
.rescale_gap_prior <- function(prior, new_scale) {
  if (is.null(prior)) return(prior_normal(0, new_scale))
  .rescale_prior_het(prior, new_scale)
}

#' Check how the shared model fits each ordered aggregate row
#'
#' An aggregate row of an ordered outcome reports a count per group of
#' categories. Its own intercept moves all of its cumulative probabilities
#' together; the spacing between them comes from the cut points, which other
#' rows and patients inform too when they are shared. `check_row_fit()`
#' compares the counts of every aggregate row with those the fit gives it,
#' and flags a row whose category pattern the fit does not reproduce.
#' [check_diagnostics()], which [mlumr()] runs after sampling, warns about
#' flagged rows.
#'
#' **The flag.** Let `e` be the row's observed counts above each reported
#' boundary less their posterior means. If the model holds, `e` varies as the
#' counts do given the row's probabilities, less what the row itself taught
#' the posterior: its covariance is close to `S - C`, with `S` the
#' covariance of the counts at the posterior mean probabilities and `C` the
#' posterior covariance of their expectations. `discrepancy` is
#' `e' (S - C)^-1 e` over the directions in which the row supplied less than
#' 90% of the information; in the others, such as the level of a row with an
#' intercept of its own, the row agrees with itself and nothing can be
#' checked. An intercept and each cut point that only this row informs take
#' one direction away whatever the draws say. `df` counts the directions
#' kept, and `p_value` refers
#' `discrepancy` to a chi-square distribution with `df` degrees of freedom.
#' A row is flagged when `p_value` is below 0.01. The reference is a large
#' sample approximation, and an informative prior that disagrees with the
#' data raises the statistic as well. `p_predictive` is the share of draws
#' in which a replicated row lies further from the draw's probabilities, by
#' the multinomial deviance, than the observed row does. It uses the row
#' twice, once to fit and once to check, so it is conservative: values near
#' 0 are strong evidence of misfit, and moderate values are weak evidence of
#' fit.
#'
#' **What it cannot show.** The check is not a test that treatments shift
#' every cut point alike. A row of two groups with an intercept of its own
#' has no direction left and is not assessed (`flag` is `NA`). A small
#' change of the spacing is found with low probability: with 300 patients
#' and one aggregate row of 300, four categories and a middle cut point
#' moved by 0.25 on the logit scale, about 15% of rows are flagged, and about
#' 80% when it is moved by 0.5. A flagged row can also reflect slopes or a
#' covariate distribution that do not hold in the row. Where the data allow
#' it, refit with `cutpoints = "treatment"` and compare the estimands.
#'
#' **Boundaries a row does not report.** Where a row merges categories, the
#' fit still gives each category a probability, through cut points that other
#' data inform. These are extrapolations for the row, and `boundaries` marks
#' them with `reported = FALSE` and no residual.
#'
#' **Rows given as strata.** The fit reads the counts of a row given to
#' [set_strata()] as one multinomial, although given the strata they vary
#' less. `variance_ratio` is the variance of the count above a boundary given
#' the strata divided by the multinomial's. Values well below 1 say that the
#' fit gives the row less weight than its strata would allow. The covariance
#' `S` and the replicated rows of such a row are those given its strata.
#'
#' @param fit An `mlumr_fit`, or an `mlumr_mi_fit`, whose imputations are
#'   each checked. Its counts, probabilities and statistics are averaged with
#'   equal weights, its intervals are the widest over the imputations, and a
#'   row is flagged when it is flagged in more than half of them.
#' @param probs Two probabilities, the ends of the posterior predictive
#'   interval of each count.
#' @return An object of class `mlumr_row_fit`: a list with `status`
#'   (`"checked"`, `"not applicable"` for other families and fits without
#'   aggregate rows, or `"unavailable"`), `reason`, `draws` (the number of
#'   draws read, at most 1000 per fit) and three data frames.
#'   * `rows`, one row per aggregate row: `row`, `study`, `treatment`, `n`,
#'     `groups` (reported), `discrepancy`, `df`, `p_value`, `p_predictive`
#'     and `flag`.
#'   * `groups`, one row per reported group: `row`, `categories`,
#'     `observed`, `fitted` (the posterior mean count), `lower` and `upper`
#'     (the predictive interval).
#'   * `boundaries`, one row per boundary between adjacent categories: `row`,
#'     `cut`, `reported`, `observed` and `fitted` (the share of the row's
#'     patients above the boundary), `residual` (their difference over its
#'     standard error, from the diagonal of `S - C`; `NA` where the row
#'     supplied the information itself) and, with rows given as strata,
#'     `variance_ratio`.
#'
#'   `row` is the row's position in the data given to [set_agd()]; in data
#'   with subgroup tables, where it counts within its source, a `source`
#'   column names the source.
#' @seealso [check_diagnostics()], [set_strata()], [mlumr()]
#' @export
#' @examples
#' \dontrun{
#' fit <- mlumr(dat, model = "spfa")
#' check <- check_row_fit(fit)
#' check
#' check$boundaries
#' }
check_row_fit <- function(fit, probs = c(0.025, 0.975)) {
  if (!is.numeric(probs) || length(probs) != 2L || anyNA(probs) ||
        any(probs < 0 | probs > 1) || probs[[1L]] >= probs[[2L]]) {
    stop("`probs` must be two increasing probabilities.", call. = FALSE)
  }
  if (inherits(fit, "mlumr_mi_fit")) return(.mi_check_row_fit(fit, probs))
  .validate_mlumr_fit_object(fit)
  out <- structure(list(status = "not applicable", reason = NULL, draws = 0L,
                        rows = NULL, groups = NULL, boundaries = NULL),
                   class = "mlumr_row_fit")
  sd <- fit$stan_data
  if (!identical(fit$family, "ordered") || !isTRUE(sd$n_agd_rows > 0L)) {
    return(out)
  }
  coef <- .row_coefficient_draws(fit)
  gaps <- if (sd$n_cat > 2L) {
    sprintf("cut_gap[%d,%d]", 1L, seq_len(sd$n_cat - 2L))
  }
  if (!is.character(coef) && !all(gaps %in% names(fit$draws))) {
    coef <- "the fit did not save its cut points, which the check needs."
  }
  if (is.character(coef)) {
    out$status <- "unavailable"
    out$reason <- coef
    return(out)
  }
  n_draws <- nrow(coef$mu)
  use <- unique(round(seq(1, n_draws, length.out = min(n_draws, 1000L))))
  # A fixed seed of its own: the check reports the same numbers every time
  # and leaves the session's random numbers alone.
  sole <- .row_sole_parameters(fit, sd)
  parts <- withr::with_seed(2026L, lapply(seq_len(sd$n_agd_rows), function(k) {
    .row_fit_one(fit, coef, use, k, probs, sole[[k]])
  }))
  bind <- function(what) {
    d <- do.call(rbind, lapply(parts, `[[`, what))
    rownames(d) <- NULL
    d
  }
  out$status <- "checked"
  out$draws <- length(use)
  for (what in c("rows", "groups", "boundaries")) out[[what]] <- bind(what)
  if (!isTRUE(sd$weighted == 1L)) out$boundaries$variance_ratio <- NULL
  out
}

#' The intercepts and cut points each aggregate row alone informs, counted
#' @noRd
.row_sole_parameters <- function(fit, sd) {
  mu <- c(as.integer(sd$mu_ipd), as.integer(sd$mu_agd))
  cuts <- lapply(.ordered_cut_blocks(fit, sd), `[[`, "cols")
  vapply(seq_len(sd$n_agd_rows), function(k) {
    col <- length(sd$mu_ipd) + k
    sum(mu == mu[col]) == 1L
  }, logical(1)) +
    vapply(seq_len(sd$n_agd_rows), function(k) {
      sum(vapply(cuts, identical, logical(1), length(sd$mu_ipd) + k))
    }, integer(1))
}

#' The fit of one aggregate row
#' @param coef `.row_coefficient_draws()`.
#' @param use The draws read.
#' @param k The aggregate row.
#' @param sole The parameters it alone informs (`.row_sole_parameters()`).
#' @noRd
.row_fit_one <- function(fit, coef, use, k, probs, sole) {
  sd <- fit$stan_data
  cats <- fit$categories
  n_cat <- length(cats)
  a <- sd$mu_agd[k]
  trt <- fit$layout$mu$treatment[a]
  x <- matrix(sd$X_int[k, , ], ncol = sd$n_cov)
  eta <- (coef$mu[, a] +
            coef$beta[[sd$slope_of_mu[a]]] %*% t(x))[use, , drop = FALSE]
  cuts <- lapply(.ordered_cut_draws(fit, .ordered_unit_set(
    fit, as.integer(sd$trt_of_mu)[a]
  )), function(m) m[use, , drop = FALSE])
  pw <- .fit_point_weights(sd)
  w <- if (is.null(pw)) rep(1 / sd$n_int, sd$n_int) else pw[k, ]
  held <- w > 0
  w <- w[held]
  # Category probabilities at the points: draws by points, one per category.
  p_cat <- lapply(.ordered_log_masses(eta[, held, drop = FALSE], cuts,
                                      fit$link), exp)
  starts <- which(sd$reported[k, ] == 1L)
  of <- findInterval(seq_len(n_cat), starts)
  p_grp <- lapply(seq_along(starts), function(g) Reduce(`+`, p_cat[of == g]))
  n <- sd$n_agd[k]
  strata <- isTRUE(sd$weighted == 1L) && sd$stratified[k] == 1L
  stat <- .row_fit_statistics(p_grp, w, n, sd$r_agd[k, starts],
                              strata = if (strata) round(n * w),
                              sole = sole, probs = probs)
  # Every boundary, reported or not.
  above <- vapply(seq_len(n_cat - 1L), function(j) {
    mean(Reduce(`+`, p_cat[(j + 1L):n_cat]) %*% w)
  }, numeric(1))
  at <- match(seq_len(n_cat - 1L), starts[-1L] - 1L)
  observed <- rev(cumsum(rev(sd$r_agd[k, ]))) / n
  agd <- fit$data$agd$data
  id <- data.frame(row = .agd_input_rows(agd, k))
  if (!is.null(agd[[".input_row"]]) && !is.null(agd[[".source"]])) {
    id$source <- agd[[".source"]][k]
  }
  cat_text <- vapply(seq_along(starts), function(g) {
    paste(cats[of == g], collapse = ", ")
  }, character(1))
  many <- function(m) id[rep(1L, m), , drop = FALSE]
  list(
    rows = data.frame(
      id, study = as.character(agd[[".study"]][k]), treatment = trt, n = n,
      groups = length(starts), stat$row, stringsAsFactors = FALSE
    ),
    groups = data.frame(many(length(starts)), categories = cat_text,
                        observed = as.numeric(sd$r_agd[k, starts]),
                        stat$groups, stringsAsFactors = FALSE),
    boundaries = data.frame(
      many(n_cat - 1L), cut = paste("at least", cats[-1L]),
      reported = !is.na(at),
      observed = ifelse(is.na(at), NA_real_, observed[-1L]), fitted = above,
      residual = stat$residual[at], variance_ratio = stat$ratio[at],
      stringsAsFactors = FALSE
    )
  )
}

#' The discrepancy of one row from its group probabilities draw by draw
#'
#' @param p A list over groups of matrices, draws by points.
#' @param w The points' weights, summing to one.
#' @param n The row's size.
#' @param r Its counts, one per group.
#' @param strata The patients of each point of a row given as strata, or
#'   `NULL`.
#' @param sole The number of intercepts and cut points the row alone informs.
#' @return A list: `row` (one row data frame), `groups` (`fitted`, `lower`,
#'   `upper`), and `residual` and `ratio` at each reported boundary.
#' @noRd
.row_fit_statistics <- function(p, w, n, r, strata = NULL, sole = 0L,
                                probs = c(0.025, 0.975)) {
  G <- length(p)
  # Draws by groups: the row's probabilities.
  row_p <- matrix(vapply(p, function(m) drop(m %*% w), numeric(nrow(p[[1L]]))),
                  ncol = G)
  above <- function(m) {
    m <- matrix(m, ncol = G)
    matrix(vapply(2:G, function(g) rowSums(m[, g:G, drop = FALSE]),
                  numeric(nrow(m))), ncol = G - 1L)
  }
  mult_cov <- function(q) {
    outer(seq_along(q), seq_along(q), function(i, j) q[pmax(i, j)]) -
      outer(q, q)
  }
  Q <- above(row_p)
  q <- colMeans(Q)
  S <- n * mult_cov(q)
  ratio <- rep(NA_real_, G - 1L)
  if (!is.null(strata)) {
    # The counts given the strata: independent multinomials.
    q_j <- above(vapply(p, colMeans, numeric(length(w))))
    S_j <- Reduce(`+`, lapply(seq_along(w), function(j) {
      strata[[j]] * mult_cov(q_j[j, ])
    }))
    ratio <- diag(S_j) / diag(S)
    S <- S_j
  }
  e <- drop(above(r)) - n * q
  C <- n^2 * stats::cov(Q)
  adj <- .row_adjusted_discrepancy(e, S, C, sole)
  sims <- if (is.null(strata)) {
    t(vapply(seq_len(nrow(row_p)), function(s) {
      stats::rmultinom(1L, n, row_p[s, ])[, 1L]
    }, numeric(G)))
  } else {
    t(vapply(seq_len(nrow(row_p)), function(s) {
      rowSums(vapply(seq_along(strata), function(j) {
        stats::rmultinom(1L, strata[[j]],
                         vapply(p, function(m) m[s, j], numeric(1)))[, 1L]
      }, numeric(G)))
    }, numeric(G)))
  }
  deviance <- function(count) {
    2 * rowSums(ifelse(count > 0, count * log(count / (n * row_p)), 0))
  }
  own <- deviance(matrix(r, nrow(row_p), G, byrow = TRUE))
  ends <- apply(sims, 2L, stats::quantile, probs = probs, names = FALSE,
                type = 1L)
  free <- 1 - diag(C) / diag(S)
  list(
    row = data.frame(discrepancy = adj$statistic, df = adj$df,
                     p_value = adj$p_value,
                     p_predictive = mean(deviance(sims) >= own),
                     flag = adj$p_value < 0.01),
    groups = data.frame(fitted = n * colMeans(row_p), lower = ends[1L, ],
                        upper = ends[2L, ]),
    residual = ifelse(free > 0.1, e / sqrt(diag(S) * pmax(free, 0.1)),
                      NA_real_),
    ratio = ratio
  )
}

#' A residual vector against its covariance under the model
#'
#' `e` has covariance `S - C`, `S` its sampling covariance and `C` the
#' posterior covariance of the fitted values. With `S = U'U`, the
#' eigenvalues of `U'^-1 C U^-1` are the shares of the information in each
#' direction that the row itself supplied; those of 0.9 or more are left
#' out, and at least the `sole` largest. Boundaries with (numerically) no sampling variance are left out too.
#' @return A list: `statistic`, `df`, `p_value` (`NA` without a direction).
#' @noRd
.row_adjusted_discrepancy <- function(e, S, C, sole = 0L) {
  none <- list(statistic = NA_real_, df = 0L, p_value = NA_real_)
  scale <- sqrt(diag(S))
  ok <- which(scale > 1e-6)
  if (!length(ok)) return(none)
  sc <- outer(scale[ok], scale[ok])
  ev_s <- eigen(S[ok, ok, drop = FALSE] / sc, symmetric = TRUE)
  keep <- ev_s$values > 1e-10
  W <- ev_s$vectors[, keep, drop = FALSE] %*%
    diag(1 / sqrt(ev_s$values[keep]), sum(keep))
  ev <- eigen(t(W) %*% (C[ok, ok, drop = FALSE] / sc) %*% W, symmetric = TRUE)
  z <- drop((e[ok] / scale[ok]) %*% W %*% ev$vectors)
  # eigen() gives the largest shares first.
  free <- ev$values < 0.9 & seq_along(ev$values) > sole
  if (!any(free)) return(none)
  stat <- sum(z[free]^2 / (1 - ev$values[free]))
  list(statistic = stat, df = sum(free),
       p_value = stats::pchisq(stat, sum(free), lower.tail = FALSE))
}

#' The check of an imputed fit: each imputation on its own draws
#' @noRd
.mi_check_row_fit <- function(fit, probs) {
  each <- lapply(fit$fits, check_row_fit, probs = probs)
  out <- each[[1L]]
  done <- vapply(each, function(e) e$status == "checked", logical(1))
  if (!all(done)) return(each[[which(!done)[[1L]]]])
  pool <- function(what, col, by = rowMeans) {
    by(matrix(vapply(each, function(e) as.numeric(e[[what]][[col]]),
                     numeric(nrow(out[[what]]))), ncol = length(each)))
  }
  for (col in c("discrepancy", "df", "p_value", "p_predictive")) {
    out$rows[[col]] <- pool("rows", col)
  }
  out$rows$flag <- pool("rows", "flag") > 0.5
  out$groups$fitted <- pool("groups", "fitted")
  out$groups$lower <- pool("groups", "lower", function(m) apply(m, 1L, min))
  out$groups$upper <- pool("groups", "upper", function(m) apply(m, 1L, max))
  for (col in intersect(c("fitted", "residual", "variance_ratio"),
                        names(out$boundaries))) {
    out$boundaries[[col]] <- pool("boundaries", col)
  }
  out$draws <- sum(vapply(each, `[[`, numeric(1), "draws"))
  out
}

#' @export
print.mlumr_row_fit <- function(x, digits = 3L, ...) {
  cat("Fit of the ordered aggregate rows\n")
  if (x$status != "checked") {
    cat("Status:", x$status, if (!is.null(x$reason)) paste0("; ", x$reason),
        "\n")
    return(invisible(x))
  }
  cat("Draws read:", x$draws, "\n\n")
  print(x$rows, digits = digits, row.names = FALSE)
  cat("\nObserved and fitted counts (posterior predictive interval):\n")
  print(x$groups, digits = digits, row.names = FALSE)
  if (anyNA(x$rows$flag)) {
    cat("\nA row with `flag` NA is not assessed: it supplied the information",
        "on its\nown pattern, so its agreement with the fit shows nothing.\n")
  }
  if (!all(x$boundaries$reported)) {
    cat("\nSome rows merge categories; `$boundaries` marks the probabilities",
        "the fit\nextrapolates for them.\n")
  }
  if (!is.null(x$boundaries$variance_ratio)) {
    cat("\n`$boundaries$variance_ratio` compares the variance of the counts",
        "given the\nstrata with the multinomial the fit reads.\n")
  }
  invisible(x)
}

#' Warn about the rows check_row_fit() flags (from [check_diagnostics()])
#' @noRd
.warn_row_fit <- function(fit) {
  # A check that fails for an unforeseen reason must not discard the fit.
  check <- tryCatch(check_row_fit(fit), error = function(e) NULL)
  hit <- which(check$rows$flag %in% TRUE)
  if (!length(hit)) return(invisible(check))
  d <- check$rows[hit, , drop = FALSE]
  one <- length(hit) == 1L
  warning(sprintf(paste0(
    "The category counts of aggregate row%s %s are not reproduced by the ",
    "fit (p < 0.01 in check_row_fit()). %s; see ?check_row_fit."
  ), if (one) "" else "s",
  paste(sprintf("%s (study %s, %s)",
                if (is.null(d$source)) d$row else
                  sprintf("%s of agd[[%s]]", d$row, d$source),
                d$study, d$treatment), collapse = ", "),
  if (identical(fit$cutpoints, "treatment")) {
    "Its cut points, slopes or covariate distribution may not hold there"
  } else {
    paste("The shared cut points may not hold there, and effects against",
          "the treatment can then be biased")
  }), call. = FALSE)
  invisible(check)
}

#' Refuse a fit of ordered outcomes in a function that has no meaning for it
#' @param object An `mlumr_fit` or `mlumr_mi_fit`, or anything else, which
#'   passes.
#' @param what The function's name, for the message.
#' @noRd
.refuse_ordered_fit <- function(object, what) {
  if (is.list(object) && identical(object[["family"]], "ordered") &&
        inherits(object, c("mlumr_fit", "mlumr_mi_fit"))) {
    stop(sprintf(paste0(
      "%s() is not defined for fits of ordered categorical outcomes: it ",
      "compares each patient's outcome with a fitted mean, and categories ",
      "have an order but no numeric values to take a mean or a variance of. ",
      "Use calculate_loo() to score the patients, and check_row_fit() to ",
      "compare each aggregate row's counts with the fitted ones."
    ), what), call. = FALSE)
  }
  invisible(TRUE)
}
