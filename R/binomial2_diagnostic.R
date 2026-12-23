#' Check binary aggregate rows draw by draw
#'
#' Two of the likelihoods of binary aggregate rows (`agd_likelihood` of
#' [mlumr()]) can misread a row in part of the posterior, and the sampler
#' does not say so. `check_binomial2()` rebuilds each row's event
#' probabilities at its integration points for every saved draw, from the
#' stored design, the points' weights and the coefficient draws, and reports
#' per row:
#'
#' * `"binomial2"`: the share of draws whose count probabilities fall short
#'   of one by more than 1% (`missing_share`), and the share in which the
#'   observed count gets zero probability (`zero_share`). A row can pass the
#'   first and fail the second.
#' * `"binomial_moments"`: the share of draws whose variance is at or below
#'   the least an integer count of that mean can have, where the row is read
#'   as that least-variance law (`floor_share`), and the largest shortfall
#'   (`max_deficit`). A share of 0 among the saved draws cannot show that the
#'   region was negligible: a proposal there is accepted or rejected before
#'   any draw is saved.
#'
#' Other likelihoods have nothing to check, and the result says so.
#'
#' @param fit An `mlumr_fit`, or an `mlumr_mi_fit`, whose imputations are
#'   each checked against their own design and whose shares are averaged with
#'   equal weights.
#' @param reference Optional `mlumr_fit` of the same data under another
#'   likelihood (for example the plain binomial). The same check is made on
#'   its draws, after its rows, counts, offsets and populations are checked
#'   to be the fit's.
#' @return An object of class `mlumr_binomial2_check`: a list with
#'   `likelihood`, `status` (`"checked"`, `"not applicable"` or
#'   `"unavailable"`), `reason` (why it is unavailable), `draws` (the number
#'   of draws read) and `rows`, a data frame with one row per aggregate row
#'   (`row`, `n`, `r` and the shares above, with `reference_` columns when a
#'   reference is given). `row` is the row's position in the data given to
#'   set_agd(); in data of the second shape with subgroup tables, where it
#'   counts within its source, a `source` column names the source
#'   (`agd[[source]]`).
#' @seealso [check_diagnostics()], which calls it.
#' @export
check_binomial2 <- function(fit, reference = NULL) {
  if (inherits(fit, "mlumr_mi_fit")) return(.mi_check_binomial2(fit, reference))
  .validate_mlumr_fit_object(fit)
  lik <- fit$likelihood[["agd"]] %||% ""
  out <- structure(list(likelihood = lik, status = "not applicable",
                        reason = NULL, draws = 0L, rows = NULL),
                   class = "mlumr_binomial2_check")
  if (!lik %in% c("binomial2", "binomial_moments")) return(out)
  own <- .row_draw_checks(fit, fit, lik)
  if (is.character(own)) {
    out$status <- "unavailable"
    out$reason <- own
    return(out)
  }
  out$status <- "checked"
  out$draws <- attr(own, "draws")
  if (!is.null(reference)) {
    .validate_mlumr_fit_object(reference)
    .check_same_rows(fit, reference)
    ref <- .row_draw_checks(reference, fit, lik)
    if (is.character(ref)) {
      out$reason <- paste("The reference is unavailable:", ref)
    } else {
      shares <- setdiff(names(ref), c("row", "n", "r"))
      own[paste0("reference_", shares)] <- ref[shares]
    }
  }
  out$rows <- own
  out
}

#' The check of an imputed fit: each imputation on its own design
#' @noRd
.mi_check_binomial2 <- function(fit, reference) {
  each <- lapply(fit$fits, check_binomial2, reference = reference)
  out <- each[[1L]]
  done <- vapply(each, function(e) e$status == "checked", logical(1))
  if (out$status != "checked" || !all(done)) {
    if (out$status == "checked") {
      out$status <- "unavailable"
      out$reason <- "Some imputations could not be checked."
    }
    out$rows <- NULL
    return(out)
  }
  cols <- setdiff(names(out$rows), c("row", "n", "r"))
  for (cl in cols) {
    vals <- vapply(each, function(e) e$rows[[cl]], numeric(nrow(out$rows)))
    vals <- matrix(vals, nrow = nrow(out$rows))
    out$rows[[cl]] <- if (grepl("deficit", cl)) {
      apply(vals, 1L, max)
    } else {
      rowMeans(vals)
    }
  }
  out$draws <- sum(vapply(each, `[[`, numeric(1), "draws"))
  out
}

#' Refuse a reference fit of other rows
#'
#' Sizes, events, follow-up times, populations and intercepts are compared
#' exactly, and each row's patients as uncentered profiles with their
#' shares, so a reference that orders a row's points or strata otherwise, or
#' centers its covariates elsewhere, is the same fit of the same rows.
#' @noRd
.check_same_rows <- function(fit, reference) {
  a <- fit$stan_data
  b <- reference$stan_data
  fields <- c("n_agd", "r_agd", "follow_up_agd", "pop_agd", "mu_agd", "n_int")
  same <- vapply(fields, function(f) {
    identical(as.numeric(a[[f]]), as.numeric(b[[f]]))
  }, logical(1))
  if (all(same)) {
    same <- c(same, profiles = identical(.row_patient_keys(a),
                                         .row_patient_keys(b)))
  }
  if (!all(same)) {
    stop("`reference` is not a fit of the same aggregate rows: its ",
         paste0("`", names(same)[!same], "`", collapse = ", "),
         " differ from the fit's.", call. = FALSE)
  }
  invisible(TRUE)
}

#' One key per aggregate row of a fit: its uncentered profiles and shares
#'
#' Values are read to 10 significant digits, so that centering and adding
#' back the center, which can move the last bits, does not part two fits.
#' @noRd
.row_patient_keys <- function(sd) {
  x <- sd$X_int
  if (is.null(x)) return(NULL)
  x <- sweep(x, 3L, sd$cov_center %||% rep(0, dim(x)[[3L]]), `+`)
  pw <- .fit_point_weights(sd)
  vapply(seq_len(dim(x)[[1L]]), function(k) {
    w <- if (is.null(pw)) rep(1, dim(x)[[2L]]) else pw[k, ]
    .profile_share_key(signif(matrix(x[k, , ], ncol = dim(x)[[3L]]), 10L), w)
  }, character(1))
}

#' Per-row shares from one fit's draws, under the kernel of `lik`
#'
#' The probabilities come from `source`'s draws and design; the rows (sizes,
#' events, offsets and weights) from `rows_of`.
#' @return A data frame, or a character string saying why the draws cannot
#'   be read.
#' @noRd
.row_draw_checks <- function(source, rows_of, lik) {
  sd <- source$stan_data
  need <- c("X_int", "mu_agd", "slope_of_mu", "n_cov")
  if (!all(need %in% names(sd))) {
    return("the fit does not store the layout of its aggregate rows.")
  }
  coef <- .row_coefficient_draws(source)
  if (is.character(coef)) return(coef)
  rd <- rows_of$stan_data
  n <- as.numeric(rd$n_agd)
  r <- as.numeric(rd$r_agd)
  # The source's own weights: its points are in its own order.
  pw <- .fit_point_weights(sd)
  n_int <- sd$n_int
  rows <- lapply(seq_along(n), function(k) {
    w <- if (is.null(pw)) rep(1 / n_int, n_int) else pw[k, ]
    lp <- .row_point_log_probs(coef, sd, k, source$link, rd$follow_up_agd[k])
    if (lik == "binomial2") {
      .binomial2_draw_shares(lp, w, n[k], r[k])
    } else {
      .moments_draw_shares(lp, w, n[k])
    }
  })
  # Rows are named by their positions in the data as given to set_agd().
  agd <- rows_of$data$agd$data
  out <- data.frame(row = .agd_input_rows(agd, seq_along(n)),
                    n = n, r = r,
                    do.call(rbind, lapply(rows, as.data.frame)))
  if (!is.null(agd[[".input_row"]]) && !is.null(agd[[".source"]])) {
    out <- cbind(out[1L], source = agd[[".source"]], out[-1L])
  }
  attr(out, "draws") <- nrow(coef$mu)
  out
}

#' Log probabilities of the event and the non-event at a row's points
#'
#' @param coef From `.row_coefficient_draws()`.
#' @param sd The Stan data whose points are read.
#' @param time The row's follow-up time, `NA` or empty without one.
#' @return A list of `event` and `nonevent`, draws by points.
#' @noRd
.row_point_log_probs <- function(coef, sd, k, link, time) {
  a <- sd$mu_agd[k]
  x <- matrix(sd$X_int[k, , ], nrow = dim(sd$X_int)[[2L]], ncol = sd$n_cov)
  eta <- coef$mu[, a] + coef$beta[[sd$slope_of_mu[a]]] %*% t(x)
  if (length(time) && !is.na(time)) {
    link <- "cloglog"
    eta <- eta + log(time)
  }
  lapply(.binary_log_probs(eta, link), matrix, nrow = nrow(eta))
}

#' How far each draw is inside the support of each aggregate row
#'
#' For the likelihoods of `.zero_support_likelihood()`: `log(n* / r)` under
#' the two-parameter binomial, which cannot give `r` events with an effective
#' number of patients `n*` below it, and the variance above the floor of
#' `.moments_slack()` under the two-moment count model. The likelihood of the
#' row ends where the value reaches 0.
#' @return A matrix, draws by rows (`Inf` where a row's support does not
#'   end), or `NULL` for another likelihood or without the coefficients.
#' @noRd
.row_support_slack <- function(fit) {
  name <- .zero_support_likelihood(fit)
  sd <- fit$stan_data
  coef <- if (!is.null(name) && length(sd$n_agd)) .row_coefficient_draws(fit)
  if (!is.list(coef)) return(NULL)
  pw <- .fit_point_weights(sd)
  n <- as.numeric(sd$n_agd)
  r <- as.numeric(sd$r_agd)
  out <- vapply(seq_along(n), function(k) {
    w <- if (is.null(pw)) rep(1 / sd$n_int, sd$n_int) else pw[k, ]
    lp <- .row_point_log_probs(coef, sd, k, fit$link, sd$follow_up_agd[k])
    if (name == "binomial_moments") return(.moments_slack(lp, w, n[k]))
    p <- exp(lp$event)
    log(n[k] / r[k]) + 2 * log(drop(p %*% w)) - log(drop(p^2 %*% w))
  }, numeric(nrow(coef$mu)))
  matrix(out, ncol = length(n))
}

#' Intercept and slope draws in the program's indexing
#'
#' A two-treatment fit stores them under the index and comparator names;
#' they are found by the same renaming.
#' @noRd
.row_coefficient_draws <- function(fit) {
  sd <- fit$stan_data
  d <- fit$draws
  n_mu <- sd$n_mu
  n_slope <- sd$n_slope
  mu_cols <- sprintf("mu[%d]", seq_len(n_mu))
  beta_cols <- lapply(seq_len(n_slope), function(s) {
    sprintf("beta[%d,%d]", s, seq_len(sd$n_cov))
  })
  stored <- function(x) {
    if (is.null(fit$layout)) {
      .two_treatment_names(x, fit$family, fit$model)
    } else {
      x
    }
  }
  wanted <- stored(c(mu_cols, unlist(beta_cols)))
  missing <- setdiff(wanted, names(d))
  if (length(missing)) {
    return(paste0("the fit did not save ",
                  paste0("`", utils::head(missing, 3L), "`", collapse = ", "),
                  if (length(missing) > 3L) " and others",
                  ", which the check needs."))
  }
  list(mu = as.matrix(d[stored(mu_cols)]),
       beta = lapply(beta_cols, function(b) as.matrix(d[stored(b)])))
}

#' Shares of the two-parameter binomial for one row
#'
#' Mirrors the cases of `integrated_binomial2_lpmf()`: equal risks (the
#' plain binomial, nothing missing), every point at an endpoint, and the
#' size `n* = n mean(p)^2 / mean(p^2)` below `r` beyond its rounding
#' allowance. The missing probability of the binomial of real size `n*` and
#' probability `q` is `pbeta(q, floor(n*) + 1, n* - floor(n*))`, taken
#' through the complementary tail.
#' @noRd
.binomial2_draw_shares <- function(lp, w, n, r) {
  keep <- w > 0
  ev <- lp$event[, keep, drop = FALSE]
  ne <- lp$nonevent[, keep, drop = FALSE]
  w <- w[keep] / sum(w[keep])
  p <- exp(ev)
  N <- ncol(p)
  equal <- apply(ev, 1L, function(v) all(v == v[1L])) &
    apply(ne, 1L, function(v) all(v == v[1L]))
  ends <- apply(ev == -Inf | ne == -Inf, 1L, all)
  mp <- as.vector(p %*% w)
  mp2 <- as.vector(p^2 %*% w)
  n_star <- n * mp^2 / mp2
  q <- mp2 / mp
  one_minus_q <- as.vector(exp(ev + ne) %*% w) / mp
  zero <- n_star < r * (1 - 4 * N * .Machine$double.eps)
  whole <- floor(n_star)
  frac <- n_star - whole
  missing <- ifelse(frac > 0,
                    stats::pbeta(one_minus_q, frac, whole + 1,
                                 lower.tail = FALSE), 0)
  sure <- as.vector((ne == -Inf) %*% w)
  zero[ends] <- abs(r - n * sure[ends]) > 1e-9 * n
  zero[equal & !ends] <- FALSE
  missing[equal | ends] <- 0
  list(missing_share = mean(missing > 0.01), zero_share = mean(zero))
}

#' Shares of the two-moment count model for one row
#'
#' The row's mean `mu`, variance `V` and the floor `h (1 - h)`, `h` the
#' fraction of `mu` (of `n - mu` above `n / 2`), per draw; at or below the
#' floor the program reads the least-variance law.
#' @noRd
.moments_draw_shares <- function(lp, w, n) {
  g <- .moments_slack(lp, w, n)
  list(floor_share = mean(g <= 0), max_deficit = max(0, -g))
}

#' The slack `V - h (1 - h)` of a row per draw; `Inf` where the program
#' does not reach the floor (equal risks, one patient, no spread).
#'
#' Formed as the program forms it (`integrated_binomial_moments_lpmf()`):
#' each point on its smaller tail, so that a slack of patients with small
#' risks is not the difference of two nearly equal variances.
#' @noRd
.moments_slack <- function(lp, w, n) {
  keep <- w > 0
  ev <- lp$event[, keep, drop = FALSE]
  ne <- lp$nonevent[, keep, drop = FALSE]
  w <- w[keep] / sum(w[keep])
  # Patients per point: whole on a stratified row.
  m <- n * w
  whole <- abs(m - round(m)) < 1e-9 * n
  m[whole] <- round(m[whole])
  same <- function(v) all(v == v[1L])
  equal <- apply(ev, 1L, same) & apply(ne, 1L, same)
  # V0 - V on the tail of the smaller mean, as the program forms it: risks
  # that round to one keep their spread on the non-events.
  p <- exp(ev)
  q <- exp(ne)
  x <- p
  upper <- as.vector(p %*% w) > as.vector(q %*% w)
  x[upper, ] <- q[upper, ]
  d0 <- n * as.vector((x - as.vector(x %*% w))^2 %*% w)
  g <- vapply(seq_len(nrow(ev)), function(i) {
    .row_moments_slack(ev[i, ], ne[i, ], m)
  }, numeric(1))
  g[equal | d0 <= 0 | apply(ev == -Inf, 1L, all) | n == 1] <- Inf
  g
}

#' The slack of one row at one draw: see `moments_slack()` in
#' tests/parity/count-row-reference.R, which this follows line by line.
#' @noRd
.row_moments_slack <- function(log_p, log_q, m) {
  low <- log_p <= log_q
  xs <- ifelse(low, exp(log_p), 0)
  yb <- ifelse(low, 0, exp(log_q))
  A <- sum(m * xs)
  B <- sum(m * yb)
  M <- sum(m[!low])
  # M + (A - B) can round up to a whole number: k is moved so that the
  # fraction of the mean lies in [0, 1), as in the program.
  k <- floor(M + (A - B))
  if (M - k + (A - B) < 0) {
    k <- k - 1
  } else if ((1 - (M - k)) - (A - B) <= 0) {
    k <- k + 1
  }
  e <- M - k
  if (A <= 1 && B <= 1 && e %in% c(0, 1)) {
    return(.pair_sum(m, xs, A) + .pair_sum(m, yb, B) +
             (if (e == 0) 2 * B * (1 - A) else 2 * A * (1 - B)))
  }
  sum(m * exp(log_p + log_q)) - (e + (A - B)) * ((1 - e) - (A - B))
}

#' `sum(m x (A - x))`, `A = sum(m x)`, without subtracting nearly equal
#' numbers at the one point holding more than half of `A`
#' @noRd
.pair_sum <- function(m, x, A) {
  gap <- A - x
  for (i in which(m >= 1 & 2 * x > A)) {
    gap[i] <- (m[i] - 1) * x[i] + sum(m[-i] * x[-i])
  }
  sum(m * x * gap)
}

#' @export
print.mlumr_binomial2_check <- function(x, ...) {
  cat("Check of binary aggregate rows (agd_likelihood = \"",
      x$likelihood, "\")\n", sep = "")
  if (x$status != "checked") {
    cat("Status:", x$status, if (!is.null(x$reason)) paste0("; ", x$reason),
        "\n")
    return(invisible(x))
  }
  cat("Draws read:", x$draws, "\n")
  print(x$rows, row.names = FALSE)
  if (x$likelihood == "binomial_moments") {
    cat("A share of 0 among the saved draws cannot show that the floor",
        "region was negligible.\n")
  }
  if (!is.null(x$reason)) cat(x$reason, "\n")
  invisible(x)
}

#' Rows a check flags
#' @noRd
.flagged_rows <- function(check) {
  rows <- check$rows
  if (is.null(rows)) return(integer(0))
  hit <- if (check$likelihood == "binomial2") {
    rows$missing_share > 0 | rows$zero_share > 0
  } else {
    rows$floor_share > 0
  }
  if (is.null(rows$source)) {
    rows$row[hit]
  } else {
    sprintf("%s of agd[[%s]]", rows$row[hit], rows$source[hit])
  }
}

#' Warn about the rows a fit's check flags (from [check_diagnostics()])
#' @noRd
.warn_flagged_rows <- function(fit) {
  # A check that fails for an unforeseen reason must not discard the fit.
  check <- tryCatch(check_binomial2(fit), error = function(e) NULL)
  if (is.null(check)) return(invisible(NULL))
  rows <- .flagged_rows(check)
  if (!length(rows)) return(invisible(check))
  what <- if (check$likelihood == "binomial2") {
    paste("draws whose count probabilities fall short of one or give the",
          "observed count zero probability")
  } else {
    paste("draws at or below the floor of the variance, read as the",
          "least-variance law")
  }
  warning(sprintf(paste0(
    "Aggregate row%s %s of agd_likelihood = \"%s\" %s %s; see ",
    "check_binomial2(). Consider a refit without %s, or another likelihood."
  ), if (length(rows) == 1L) "" else "s", paste(rows, collapse = ", "),
  check$likelihood, if (length(rows) == 1L) "has" else "have", what,
  if (length(rows) == 1L) "the row" else "the rows"), call. = FALSE)
  invisible(check)
}

#' Stop when a stratified moment row falls materially below its floor
#'
#' With whole strata the moments of a row are always feasible, so its slack
#' `V - h (1 - h)` is negative only by rounding. Recomputed from the counts
#' for the retained draws, a slack below `-1e-9 n` is a gross error (counts
#' that are not the row's patients). A backstop after sampling: a proposal
#' read at the floor is never retained when its mass at the count is zero.
#' When the check cannot run (the draws it needs were not saved, or the
#' calculation fails) a warning says so and why; the fit is kept.
#' @noRd
.stop_on_strata_deficit <- function(fit) {
  if (!identical(fit$likelihood[["agd"]], "binomial_moments")) {
    return(invisible(TRUE))
  }
  sd <- fit$stan_data
  pw <- .fit_point_weights(sd)
  if (is.null(pw)) return(invisible(TRUE))
  rows <- which(sd$stratified == 1L)
  unchecked <- function(why) {
    warning(sprintf(paste0(
      "The check that the strata of aggregate row%s %s are the row's ",
      "patients could not run after sampling: %s The fit is kept; run ",
      "check_binomial2() on a fit that saves the intercepts and slopes."
    ), if (length(rows) == 1L) "" else "s",
    paste(.agd_row_text(fit$data$agd$data, rows), collapse = ", "),
    why), call. = FALSE)
    invisible(FALSE)
  }
  coef <- .row_coefficient_draws(fit)
  if (is.character(coef)) return(unchecked(.sentence(coef)))
  deficit <- function(k) {
    lp <- .row_point_log_probs(coef, sd, k, fit$link, sd$follow_up_agd[k])
    any(.moments_slack(lp, pw[k, ], sd$n_agd[k]) < -1e-9 * sd$n_agd[k])
  }
  # Only the deliberate stop below may discard a finished fit.
  bad <- tryCatch(Filter(deficit, rows), error = function(e) e)
  if (inherits(bad, "error")) {
    return(unchecked(.sentence(paste("the calculation failed:",
                                     conditionMessage(bad)))))
  }
  if (length(bad)) {
    stop(sprintf(paste0(
      "Aggregate row%s %s, given as strata, fell below the variance floor in ",
      "retained draws, which whole strata cannot do: the strata's counts ",
      "are not the row's patients. Check set_strata()."
    ), if (length(bad) == 1L) "" else "s",
    paste(.agd_row_text(fit$data$agd$data, bad), collapse = ", ")),
    call. = FALSE)
  }
  invisible(TRUE)
}

#' A reason as a sentence: a capital first letter and a final period
#' @noRd
.sentence <- function(x) {
  x <- sub("[.[:space:]]*$", ".", x)
  paste0(toupper(substr(x, 1L, 1L)), substr(x, 2L, nchar(x)))
}

#' The summary() line of rows the check flags; nothing when none is
#' @noRd
.cat_binomial2_line <- function(fit) {
  rows <- tryCatch(.flagged_rows(check_binomial2(fit)),
                   error = function(e) integer(0))
  if (length(rows)) {
    cat(sprintf("  Rows flagged by check_binomial2(): %s\n",
                paste(rows, collapse = ", ")))
  }
  invisible()
}

#' Note the fits of a comparison whose rows the check flags
#'
#' PSIS-LOO and WAIC read the saved draws, which cannot show what a floor or
#' a missing probability left out, so the ranking is read with that caveat.
#' @noRd
.note_flagged_rows <- function(models, model_names) {
  hit <- vapply(models, function(m) {
    rows <- tryCatch(.flagged_rows(check_binomial2(m)),
                     error = function(e) integer(0))
    length(rows) > 0L
  }, logical(1))
  if (!any(hit)) return(invisible(FALSE))
  message(sprintf(paste0(
    "%s %s binary aggregate rows flagged by check_binomial2(). The scores ",
    "read the saved draws, which cannot show what the flagged region left ",
    "out; a refit without those rows is the check."
  ), paste(model_names[hit], collapse = ", "),
  if (sum(hit) == 1L) "has" else "have"))
  invisible(TRUE)
}
