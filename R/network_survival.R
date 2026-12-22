# Survival estimands of fits to data with more than two treatments or
# studies. The program reports the standardized survival, hazard and
# cumulative hazard of every intercept in every study population at the
# prediction times, and its RMST to the horizon (`surv_pop`, `haz_pop`,
# `cumhaz_pop`, `rmst_pop`); the rest is formed here from the draws: the
# same quantities in a `newdata` target or for a typical or new study of
# hierarchical intercepts, by the R mirrors of the program's functions, and
# the contrasts between treatments.

#' The shape group of a unit of `.network_units()`
#'
#' An intercept's own group; for a treatment of hierarchical intercepts, the
#' group every intercept of the treatment shares, which a typical or new
#' study of the treatment then has. Under `aux_by = ".study"` the studies of
#' a treatment have shapes of their own and such a study has none.
#' @noRd
.surv_unit_group <- function(object, unit) {
  group_of_mu <- object$stan_data$aux_group_of_mu
  if (!is.na(unit$mu)) return(group_of_mu[[unit$mu]])
  g <- unique(group_of_mu[object$stan_data$trt_of_mu == unit$trt])
  # The exponential has no shape, so every group gives the same baseline.
  if (!.surv_has_shape(object)) return(g[[1L]])
  if (length(g) != 1L) {
    stop(sprintf(paste0(
      "Each study of %s has a baseline shape of its own (aux_by = ",
      "\".study\"), so a typical or new study of it has none. Use ",
      "study_effect = \"observed\", or refit with aux_by = \".trt\" or ",
      "\"none\"."
    ), unit$treatment), call. = FALSE)
  }
  g
}

#' Does the fit's baseline have a shape that `aux_by` can stratify?
#'
#' The flexible baselines and the parametric distributions with shape
#' parameters; the exponential has none, so its shape groups all give one
#' baseline.
#' @noRd
.surv_has_shape <- function(object) {
  info <- object$surv_info
  identical(info$kind, "flexible") || (info$n_aux %||% 0L) > 0L
}

#' The study effect a survival reader uses when none is given
#'
#' Under hierarchical intercepts the default study effect is the typical
#' study, which has a baseline shape only when the studies of its treatment
#' share one. When `study_effect` is not given and some treatment's studies
#' have shapes of their own, the readers use the studies as fitted
#' (`"observed"`) and say so, so that a default call reads a default fit. A
#' study effect given explicitly is kept, and refused later where it has no
#' shape.
#' @return `study_effect`, or `"observed"`.
#' @noRd
.surv_default_study_effect <- function(object, study_effect) {
  if (!is.null(study_effect) || !isTRUE(object$layout$hierarchical) ||
        !.surv_has_shape(object)) {
    return(study_effect)
  }
  sd <- object$stan_data
  split <- tapply(sd$aux_group_of_mu, sd$trt_of_mu,
                  function(g) length(unique(g)) > 1L)
  if (!any(split)) return(study_effect)
  units <- .network_units(object, "observed")
  trts <- unique(units$treatment[units$trt %in% as.integer(names(split))[split]])
  message(sprintf(paste0(
    "The studies of %s have baseline shapes of their own (aux_by = ",
    "\".study\"), so a typical or new study has none: using study_effect = ",
    "\"observed\", each study arm as fitted. Refit with aux_by = \".trt\" ",
    "or \"none\" for typical and new studies."
  ), paste(trts, collapse = ", ")))
  "observed"
}

#' Shape draws of a shape group
#' @return A list: `aux` and `aux2` (parametric; one per draw) or `scoef`
#'   (flexible; draws by coefficients).
#' @noRd
.surv_group_shapes <- function(object, g) {
  d <- object$draws
  info <- object$surv_info
  if (identical(info$kind, "flexible")) {
    cols <- sprintf("scoef[%d,%d]", seq_len(object$stan_data$n_scoef), g)
    .require_draw_columns(d, cols, "spline coefficient")
    return(list(scoef = as.matrix(d[cols])))
  }
  shape <- function(raw, fixed) {
    if (fixed) return(rep(1, nrow(d)))
    col <- sprintf("%s[1,%d]", raw, g)
    .require_draw_columns(d, col, "shape")
    d[[col]]
  }
  dist <- info$dist_code
  list(aux = shape("aux_raw", dist %in% c(1L, 4L)),
       aux2 = shape("aux2_raw", dist != 9L))
}

#' Shape draws of a shape group at covariate rows
#'
#' Without shape regression the group's shapes ([.surv_group_shapes()]),
#' the same for every row. Under shape regression a list with `regressed =
#' TRUE` and `by_row(i)`, the shapes of row `i` of `x` in the form of
#' `.surv_group_shapes()`: the group's parametric shapes times
#' `exp(z' beta_aux)` (and `beta_aux2`), or the softmax of the group's
#' log-ratio coefficients plus `z' beta_aux`, as the program forms them.
#' @param x Centered covariate rows.
#' @param keep Draws to keep, or `NULL` for all.
#' @noRd
.surv_row_shapes <- function(object, g, x, keep = NULL) {
  base <- .surv_group_shapes(object, g)
  pick <- function(v) {
    if (is.null(keep)) v else if (is.matrix(v)) v[keep, , drop = FALSE] else v[keep]
  }
  if (!.has_aux_regression(object)) return(lapply(base, pick))
  x <- as.matrix(x)
  if (!is.null(base$scoef)) {
    by_row <- function(i) list(scoef = pick(.aux_reg_scoef(object, g, x, i)))
  } else {
    f <- .aux_reg_log_factor(object, x, "aux")
    f2 <- .aux_reg_log_factor(object, x, "aux2")
    by_row <- function(i) {
      list(aux = pick(base$aux * exp(f[, i])),
           aux2 = pick(base$aux2 * exp(f2[, i])))
    }
  }
  list(regressed = TRUE, by_row = by_row)
}

#' Log survival and log hazard of every draw and row at times `times`
#'
#' @param eta Linear predictors, draws by rows.
#' @param shapes `.surv_group_shapes()`.
#' @param basis For the flexible baselines: the group's M-spline and
#'   I-spline bases at `times` (`m` and `i`, times by coefficients).
#' @param hazard Whether the log hazard is needed besides the log survival.
#' @return A list of arrays `[draws, rows, times]`: `log_s`; with `hazard`,
#'   `log_h`, and for the parametric distributions `log_f`, the log density,
#'   formed only where the hazard or the survival is infinite (elsewhere
#'   `NA`), where the two alone give no finite product.
#' @param tau Between-study SD draws: the logs are then those of each row's
#'   curve averaged over the between-study distribution
#'   (`.surv_mean_logs()`).
#' @noRd
.surv_conditional_logs <- function(object, eta, shapes, times, basis = NULL,
                                   hazard = TRUE, tau = NULL) {
  if (isTRUE(shapes$regressed)) {
    # Shape regression: every row with its own shapes, one at a time.
    parts <- lapply(seq_len(ncol(eta)), function(i) {
      .surv_conditional_logs(object, eta[, i, drop = FALSE], shapes$by_row(i),
                             times, basis, hazard, tau)
    })
    bind <- function(nm) {
      if (all(vapply(parts, function(p) is.null(p[[nm]]), logical(1)))) {
        return(NULL)
      }
      out <- array(NA_real_, c(nrow(eta), ncol(eta), length(times)))
      for (i in seq_along(parts)) {
        if (!is.null(parts[[i]][[nm]])) out[, i, ] <- parts[[i]][[nm]]
      }
      out
    }
    # The log cumulative hazard of each draw, row and time, which orders the
    # rows where every survival has underflowed (.r_log_cumhaz_tail()).
    log_H <- array(NA_real_, c(nrow(eta), ncol(eta), length(times)))
    for (i in seq_len(ncol(eta))) {
      sh <- shapes$by_row(i)
      for (r in seq_along(times)) {
        log_H[, i, r] <- if (!is.null(sh$scoef)) {
          log(drop(sh$scoef %*% basis$i[r, ])) + eta[, i]
        } else {
          .r_log_cumhaz_tail(object$surv_info$dist_code, times[r], eta[, i],
                             sh$aux, sh$aux2)
        }
      }
    }
    return(list(log_s = bind("log_s"), log_h = bind("log_h"),
                log_f = bind("log_f"), log_H = log_H, regressed = TRUE))
  }
  if (!is.null(tau)) {
    return(.surv_mean_logs(object, eta, shapes, times, basis, hazard, tau))
  }
  n_d <- nrow(eta)
  n_r <- ncol(eta)
  n_t <- length(times)
  dims <- c(n_d, n_r, n_t)
  log_s <- array(NA_real_, dims)
  log_h <- log_f <- NULL
  if (hazard) log_h <- array(NA_real_, dims)
  if (!is.null(shapes$scoef)) {
    H0 <- shapes$scoef %*% t(basis$i)
    h0 <- if (hazard) shapes$scoef %*% t(basis$m)
    for (r in seq_len(n_t)) {
      # H0 exp(eta), zero where H0 is, without forming 0 * Inf.
      ch <- exp(log(H0[, r]) + eta)
      ch[H0[, r] == 0, ] <- 0
      log_s[, , r] <- -ch
      if (hazard) log_h[, , r] <- log(h0[, r]) + eta
    }
    return(list(log_s = log_s, log_h = log_h))
  }
  dist <- object$surv_info$dist_code
  e <- as.vector(eta)
  aux <- rep(shapes$aux, n_r)
  aux2 <- rep(shapes$aux2, n_r)
  if (hazard) log_f <- array(NA_real_, dims)
  for (r in seq_len(n_t)) {
    ls <- .r_log_surv(dist, times[r], e, aux, aux2)
    log_s[, , r] <- ls
    if (!hazard) next
    lh <- .r_log_haz(dist, times[r], e, aux, aux2)
    log_h[, , r] <- lh
    need <- is.infinite(lh) | is.infinite(ls)
    if (any(need)) {
      lf <- rep(NA_real_, length(e))
      lf[need] <- .r_log_density(dist, times[r], e[need], aux[need],
                                 aux2[need])
      log_f[, , r] <- lf
    }
  }
  list(log_s = log_s, log_h = log_h, log_f = log_f)
}

#' Log survival and log hazard of each row's curve averaged over the
#' between-study distribution
#'
#' For a row of linear predictor `eta`, the curve of `eta + u`, `u ~ N(0,
#' tau^2)`, averaged over `u` within each draw: `S_bar(t) = E[S(t | eta +
#' u)]`, its density `f_bar(t) = E[f(t | eta + u)]` and its hazard `f_bar /
#' S_bar`. By distribution:
#' * Under proportional hazards (exponential, Weibull, Gompertz, the
#'   flexible baselines) and for the exponential and Weibull AFT, `S =
#'   exp(-exp(c + v))`, `c` the log cumulative hazard at `eta` and `v = s u'`,
#'   `u' ~ N(0, 1)`, with `s = tau`, or `shape * tau` for the Weibull AFT:
#'   `S_bar` is the cloglog nonevent probability averaged as
#'   `.averaged_link_log_prob()` averages it. The density is `h(t | eta)
#'   exp(v) S`, and `E[exp(v) F(v)] = exp(s^2 / 2) E[F(v + s^2)]` for a
#'   normal `v`, so `f_bar = h(t | eta) exp(s^2 / 2) Q(c + s^2)` with `Q` the
#'   same averaged nonevent probability.
#' * Lognormal: the normal convolution, a lognormal with SD `sqrt(sigma^2 +
#'   tau^2)`, in closed form.
#' * Log-logistic: `S` is the logit event probability at `shape (eta - log
#'   t) + v`, `s = shape * tau`, averaged likewise; the density
#'   `shape / t * E[p (1 - p)]` by `.log_mean_log_concave()`.
#' * Gamma and generalized gamma: with `w = c + v` the log of the gamma
#'   variable (`c = log t - eta`, `s = tau` for the gamma; `c = (log t - eta)
#'   / (sigma sqrt(k)) + log k`, `s = tau / (sigma sqrt(k))` for the
#'   generalized gamma), the density is `exp(k w - exp(w))` times a factor
#'   free of `u`; its mean and `S_bar`, the mean of `Q(k, exp(w))`, are
#'   both taken by `.log_mean_log_concave()`.
#' @return As `.surv_conditional_logs()`, with `log_f` everywhere when
#'   `hazard`.
#' @noRd
.surv_mean_logs <- function(object, eta, shapes, times, basis, hazard, tau) {
  n_d <- nrow(eta)
  n_r <- ncol(eta)
  n_t <- length(times)
  flexible <- !is.null(shapes$scoef)
  dist <- if (flexible) 0L else object$surv_info$dist_code
  if (dist == 6L) {
    shapes$aux <- sqrt(shapes$aux^2 + tau^2)
    return(.surv_conditional_logs(object, eta, shapes, times, basis, hazard))
  }
  # Every row at every time is one column of draws, row `i` at time `r` in
  # column (r - 1) n_r + i, so each rule runs once over all of them; the
  # vectors below run over the draws fastest, then the rows, then the times.
  cols <- function(v) matrix(v, n_d, n_r * n_t)
  per_draw <- function(v) rep(v, n_r * n_t)
  tm <- rep(times, each = n_d * n_r)
  e <- rep(as.vector(eta), n_t)
  aux <- per_draw(shapes$aux)
  k <- per_draw(if (dist == 8L) shapes$aux else shapes$aux2)
  lf <- NULL
  if (dist == 7L) {
    s <- shapes$aux * tau
    lp <- aux * (e - log(tm))
    ls <- .averaged_link_log_prob(cols(lp), s, "logit")
    if (hazard) {
      lf <- log(aux) - log(tm) +
        .log_mean_log_concave(lp, per_draw(s), .log_logistic_density_part,
                              0.9 * pi, log(1 / cos(0.45 * pi)^2))
    }
  } else if (dist >= 8L) {
    if (dist == 8L) {
      s <- tau
      c0 <- log(tm) - e
      const <- -log(tm)
    } else {
      s <- tau / (shapes$aux * sqrt(shapes$aux2))
      c0 <- (log(tm) - e) / (aux * sqrt(k)) + log(k)
      const <- -log(aux) - log(tm) - log(k) / 2
    }
    sv <- per_draw(s)
    ls <- .log_mean_gamma_tail(c0, sv, k)
    # Near a survival of one the mean of the lower tail keeps the cumulative
    # hazard, which the quadrature of the upper tail rounds away.
    near <- which(ls > -1e-3)
    ls[near] <- log1p(-exp(.log_mean_gamma_tail(c0[near], sv[near], k[near],
                                                lower = TRUE)))
    if (hazard) {
      # The density's log is k w - exp(w) up to `const - lgamma(k)`; it is
      # averaged as it is, not as the cloglog probability at c + k s^2 that
      # it equals, whose terms k^2 s^2 / 2 and its log would cancel when s
      # is large.
      lf <- const - lgamma(k) +
        .log_mean_log_concave(c0, sv, function(w, j) {
          e <- exp(w)
          list(l = k[j] * w - e, d1 = k[j] - e, d2 = -e)
        }, 1.25, 0)
    }
  } else {
    if (flexible) {
      at <- rep(seq_len(n_t), each = n_r)
      e <- eta[, rep(seq_len(n_r), n_t), drop = FALSE]
      lc <- log((shapes$scoef %*% t(basis$i))[, at, drop = FALSE]) + e
      lh <- if (hazard) log((shapes$scoef %*% t(basis$m))[, at, drop = FALSE]) + e
    } else {
      lc <- .r_log_cumhaz(dist, tm, e, aux)
      lh <- if (hazard) .r_log_haz(dist, tm, e, aux, k)
    }
    s <- if (dist == 5L) shapes$aux * tau else tau
    ls <- .averaged_link_log_prob(cols(lc), s, "cloglog")
    if (hazard) {
      lf <- lh + per_draw(s)^2 / 2 +
        .averaged_link_log_prob(cols(lc + per_draw(s)^2), s, "cloglog")
    }
  }
  dims <- c(n_d, n_r, n_t)
  out <- list(log_s = array(ls, dims), log_h = NULL, log_f = NULL)
  if (hazard) {
    out$log_f <- array(lf, dims)
    out$log_h <- out$log_f - out$log_s
  }
  out
}

#' The log of the cloglog nonevent or the logit event probability averaged
#' over `N(0, s^2)`
#'
#' `log E[exp(-exp(x + s u))]` (cloglog) or `log E[plogis(x + s u)]`
#' (logit) by `.between_study_log_probs()` within the domain its bound
#' covers (`|x| <= 800`, `s <= 100`), and outside it by
#' `.log_mean_log_concave()`, whose log-concave integrand needs no domain:
#' a shifted density (`x + s^2`) or a log-logistic or AFT scale of a small
#' shape parameter reaches past it. A probability at `x = -Inf` or `Inf` is
#' kept exactly.
#' @param x Linear predictors, draws by columns.
#' @param s The SD of each draw.
#' @noRd
.averaged_link_log_prob <- function(x, s, link) {
  x <- as.matrix(x)
  sm <- matrix(s, nrow(x), ncol(x))
  cloglog <- identical(link, "cloglog")
  out <- if (cloglog) ifelse(x > 0, -Inf, 0) else ifelse(x > 0, 0, -Inf)
  fin <- is.finite(x)
  inside <- fin & abs(x) <= 800 & sm <= 100
  if (any(inside)) {
    rows <- which(rowSums(inside) > 0)
    y <- x[rows, , drop = FALSE]
    y[!inside[rows, , drop = FALSE]] <- 0
    lp <- .between_study_log_probs(y, s[rows], link)
    v <- if (cloglog) lp$log_q else lp$log_p
    out[rows, ][inside[rows, , drop = FALSE]] <-
      v[inside[rows, , drop = FALSE]]
  }
  past <- fin & !inside
  if (any(past)) {
    lfun <- if (cloglog) {
      function(w, ...) {
        e <- -exp(w)
        list(l = e, d1 = e, d2 = e)
      }
    } else {
      function(w, ...) {
        q <- stats::plogis(-w)
        list(l = stats::plogis(w, log.p = TRUE), d1 = q,
             d2 = -stats::plogis(w) * q)
      }
    }
    out[past] <- .log_mean_log_concave(
      x[past], sm[past], lfun, if (cloglog) 1.25 else 0.9 * pi,
      if (cloglog) 0 else -log(cos(0.45 * pi))
    )
  }
  out
}

#' Log of `p (1 - p)`, `p = plogis(w)`, and its derivatives
#' @noRd
.log_logistic_density_part <- function(w, ...) {
  p <- stats::plogis(w)
  q <- stats::plogis(-w)
  list(l = -abs(w) - 2 * log1p(exp(-abs(w))), d1 = q - p, d2 = -2 * p * q)
}

#' Log of a tail of a gamma variable averaged over a normal shift of its log
#'
#' `log E[Q(k, exp(c + s u))]`, `u ~ N(0, 1)`, or with `lower` that of `P = 1
#' - Q`, by `.log_mean_log_concave()`. In `u` the tail turns over a width of
#' about `1 / (s sqrt(k))`, which the step set from the normal factor does
#' not resolve when `s sqrt(k)` is large. There the two variables change
#' places: with `G` a gamma variable of shape `k`, the mean is `E[Phi((log G -
#' c) / s)]`, taken over `v = sqrt(k) (log G - log(k))`, whose density has
#' unit scale and in which the normal tail turns over a width `s sqrt(k) >
#' 1`.
#' @noRd
.log_mean_gamma_tail <- function(c, s, k, lower = FALSE) {
  out <- ifelse((c > 0) == lower, 0, -Inf)
  swap <- is.finite(c) & k >= 10 & s^2 * k > 1
  same <- is.finite(c) & !swap
  if (any(same)) {
    kk <- k[same]
    # Q(k, exp(w)) is entire in w; the strip of 1.25 keeps its growth near
    # that of the normal factor (measured: 2e-13 at 1.25, 7e-13 at 1.5).
    out[same] <- .log_mean_log_concave(c[same], s[same], function(w, j) {
      .log_gamma_variable_surv(w, kk[j], lower)
    }, 1.25, 0)
  }
  if (any(swap)) {
    kk <- k[swap]
    rk <- sqrt(kk)
    r <- s[swap] * rk
    at <- (log(kk) - c[swap]) / s[swap]
    side <- if (lower) -1 else 1
    # The log density of v at zero over that of a standard normal.
    top <- stats::dgamma(kk, kk, log = TRUE) + log(kk) / 2 + log(2 * pi) / 2
    out[swap] <- .log_mean_log_concave(
      numeric(length(kk)), rep(1, length(kk)), function(v, j) {
        u <- v / rk[j]
        z <- side * (at[j] + v / r[j])
        lz <- stats::pnorm(z, log.p = TRUE)
        # The normal hazard, by its expansion where the two logs cancel.
        hz <- ifelse(z < -100, -z - 1 / z,
                     exp(stats::dnorm(z, log = TRUE) - lz))
        list(l = v^2 / 2 + top[j] - kk[j] * (expm1(u) - u) + lz,
             d1 = v - rk[j] * expm1(u) + side * hz / r[j],
             d2 = 1 - exp(u) - pmax(hz * (z + hz), 0) / r[j]^2)
      }, 1.25 * rk, 0
    )
  }
  out
}

#' Log survival of the log of a gamma variable of shape `k` at `w`, and its
#' derivatives
#'
#' `l = log Q(k, exp(w))`; `-l'` is the hazard of the log variable, `r =
#' exp(k w - exp(w) - lgamma(k) - l)`, and `l'' = -r (k - exp(w) + r)`, which
#' is at most zero (the log variable's density is log-concave); rounding
#' that would make it positive is clamped. For `exp(w)` above `1e6 max(1,
#' k^2)` the logs in `r` cancel to their rounding, which grows with
#' `exp(w)`, and `r` is taken from the asymptotic series of `Q` instead: `r
#' = exp(w) - (k - 1)`, to a relative `k^2 exp(-2 w)`, so that `l'' = -r`;
#' where `exp(w)` overflows both are infinite and `l` is `-Inf`.
#'
#' With `lower`, `l = log P(k, exp(w))` instead: `l' = r = exp(k w - exp(w) -
#' lgamma(k) - l)` and `l'' = r (k - exp(w) - r)`, at most zero too.
#' @noRd
.log_gamma_variable_surv <- function(w, k, lower = FALSE) {
  k <- rep_len(k, length(w))
  if (lower) {
    x <- exp(w)
    l <- ifelse(w < -700, k * w - lgamma(k + 1),
                stats::pgamma(x, shape = k, log.p = TRUE))
    r <- exp(k * w - x - lgamma(k) - l)
    d2 <- r * (k - x - r)
    d2[r == 0] <- 0
    return(list(l = l, d1 = r, d2 = pmin(d2, 0)))
  }
  l <- .r_log_gamma_surv_from_log_x(k, w)
  x <- exp(w)
  r <- exp(k * w - x - lgamma(k) - l)
  d2 <- -r * (k - x + r)
  far <- x > 1e6 * pmax(1, k^2)
  r[far] <- x[far] - (k[far] - 1)
  d2[far] <- -r[far]
  list(l = l, d1 = -r, d2 = pmin(d2, 0))
}

#' A finite bracket of the zero of a decreasing function, per pair
#'
#' From zero, the side `g'(0)` points to is searched at `1, 2, 4, ...` until
#' `g'` changes sign there; the bracket is that point and the one before
#' it. `g'` may be infinite away from its zero (a slope that overflows),
#' which only moves the search on, so the bracket is finite wherever the
#' zero is.
#' @param gp `function(u, j)`: `g'` at `u` for the pairs `j`.
#' @return A list of vectors `lo` and `hi`.
#' @noRd
.concave_mode_bracket <- function(gp, n) {
  j <- seq_len(n)
  g0 <- gp(numeric(n), j)
  side <- ifelse(g0 > 0, 1, -1)
  lo <- hi <- numeric(n)
  near <- numeric(n)
  step <- rep(1, n)
  open <- j[g0 != 0]
  for (i in seq_len(1100L)) {
    if (!length(open)) break
    u <- side[open] * step[open]
    v <- gp(u, open)
    found <- !is.na(v) & side[open] * v <= 0
    hit <- open[found]
    lo[hit] <- pmin(near[hit], u[found])
    hi[hit] <- pmax(near[hit], u[found])
    near[open] <- u
    step[open] <- 2 * step[open]
    open <- open[!found]
  }
  if (length(open)) {
    stop("The mean over the between-study distribution found no mode for ",
         "its integrand.", call. = FALSE)
  }
  list(lo = lo, hi = hi)
}

#' The log of `E[exp(l(c + s u))]`, `u ~ N(0, 1)`, for a log-concave `l`
#'
#' The integrand `exp(g(u))`, `g(u) = l(c + s u) - u^2 / 2`, is
#' log-concave with `g'' <= -1`. Its mode `u*` is found by
#' `.small_tail_mode()` from the finite bracket of
#' `.concave_mode_bracket()`. The integral is then taken as in
#' `.small_tail_log_mean()`: in `x = (u - u*) / sigma`, `sigma = (-g''(u*))^(-1
#' / 2)`, by the trapezoid rule on the log scale relative to the mode's term,
#' each end moving out until the mass beyond it, at most `exp(G) / |G'|` by
#' concavity, is below 1e-15 of the sum. The step is set from the strip `|Im
#' l's argument| <= strip`, `d = min(sqrt(72), strip / (s sigma))` in `x`,
#' as `h = 2 pi d / (38 + d^2 + log_r)`, with `log_r` a bound on the growth
#' of `l` in the strip and `d^2` that of the normal factor and of `l` near
#' its mode. The bound is not proved for every `l`; the error of each use
#' is measured against `stats::integrate()` in the tests.
#' @param lfun `function(w, j)`: `l` and its first two derivatives at `w`
#'   for the pairs `j`, as a list `l`, `d1`, `d2`.
#' @return Log means, one per pair.
#' @noRd
.log_mean_log_concave <- function(c, s, lfun, strip, log_r) {
  out <- numeric(length(c))
  flat <- s == 0
  if (any(flat)) out[flat] <- lfun(c[flat], which(flat))$l
  keep <- which(!flat)
  if (!length(keep)) return(out)
  c <- c[keep]
  s <- s[keep]
  f <- function(w, j) lfun(w, keep[j])
  b <- .concave_mode_bracket(function(u, j) {
    -u + s[j] * f(c[j] + s[j] * u, j)$d1
  }, length(c))
  z <- .small_tail_mode(c, s, TRUE, NULL, f, lo = b$lo, hi = b$hi)
  ws <- c + s * z
  fs <- f(ws, seq_along(c))
  sigma <- 1 / sqrt(1 - s^2 * fs$d2)
  g0 <- -z^2 / 2 - log(2 * pi) / 2 + fs$l
  gone <- fs$l == -Inf
  d <- pmin(sqrt(72), strip / (s * sigma))
  h <- 2 * pi * d / (38 + d^2 + log_r)
  # exp(G(x)), G(x) = g(u* + sigma x) - g(u*), and G'(x).
  big_g <- function(x, j) {
    v <- sigma[j] * x
    fw <- f(ws[j] + s[j] * v, j)
    list(e = exp(-v * (2 * z[j] + v) / 2 + fw$l - fs$l[j]),
         d = sigma[j] * (-(z[j] + v) + s[j] * fw$d1))
  }
  sum0 <- rep(1, length(z))
  for (side in c(-1, 1)) {
    k <- 0L
    open <- which(!gone)
    while (length(open)) {
      if (k >= 1e6) {
        stop("The mean over the between-study distribution could not ",
             "bound the mass beyond its range.", call. = FALSE)
      }
      k <- k + 1L
      gk <- big_g(side * k * h[open], open)
      sum0[open] <- sum0[open] + gk$e
      inward <- side * gk$d < 0 | gk$e == 0
      bound <- gk$e / abs(gk$d)
      bound[gk$e == 0] <- 0
      open <- open[!(inward & bound <= 1e-15 * h[open] * sum0[open])]
    }
  }
  res <- g0 + log(sigma) + log(h * sum0)
  res[gone] <- -Inf
  out[keep] <- res
  out
}

#' Row maxima of a matrix, without apply()
#' @noRd
.row_max <- function(m) {
  do.call(pmax, lapply(seq_len(ncol(m)), function(k) m[, k]))
}

#' Standardized log survival and log hazard over weighted rows
#'
#' `log S = log sum_i w_i S_i` and `log h = log sum_i w_i h_i S_i - log S`,
#' with each survival taken relative to the largest before the hazard is
#' added, and the density where a hazard is infinite on a zero survival;
#' where every survival is zero, a zero standardized survival and the
#' hazard of the profile that survives longest (the lowest linear predictor
#' under proportional hazards, the highest otherwise), the limit of the
#' standardized hazard, or under shape regression (`logs$regressed`), where
#' the rows no longer order by their linear predictors, the hazard of the row
#' with the smallest log cumulative hazard (`logs$log_H`). The program's
#' `mean_surv()` and `log_mean_haz()` compute the same.
#' @param logs `.surv_conditional_logs()`.
#' @param w Row weights that sum to one.
#' @return A list of draws by times matrices: `log_s`, and `log_h` when
#'   `logs` has the hazard.
#' @noRd
.surv_standardize_logs <- function(logs, eta, w, ph) {
  dims <- dim(logs$log_s)
  lw <- matrix(log(w), dims[1L], dims[2L], byrow = TRUE)
  hazard <- !is.null(logs$log_h)
  out_s <- matrix(NA_real_, dims[1L], dims[3L])
  out_h <- if (hazard) out_s
  lse <- function(m) {
    mx <- .row_max(m)
    mx[!is.finite(mx)] <- 0
    mx + log(rowSums(exp(m - mx)))
  }
  if (hazard) {
    best <- if (ph) max.col(-eta, "first") else max.col(eta, "first")
    idx <- cbind(seq_len(dims[1L]), best)
  }
  for (r in seq_len(dims[3L])) {
    ls <- matrix(logs$log_s[, , r], dims[1L])
    top <- .row_max(ls)
    tail <- top == -Inf
    rel <- ls - top
    ws <- lse(rel + lw)
    # Every survival zero: the standardized survival is zero too, as the
    # program's log_sum_exp() gives it.
    out_s[, r] <- .log_mean_near_one(ifelse(tail, -Inf, top + ws),
                                     as.vector(expm1(ls) %*% w))
    if (!hazard) next
    lh <- matrix(logs$log_h[, , r], dims[1L])
    num <- lh + rel
    bad <- is.nan(num)
    if (any(bad) && !is.null(logs$log_f)) {
      lf <- matrix(logs$log_f[, , r], dims[1L])
      num[bad] <- (lf - top)[bad]
    }
    h <- lse(num + lw) - ws
    h[tail] <- if (isTRUE(logs$regressed)) {
      last <- max.col(-matrix(logs$log_H[, , r], dims[1L]), "first")
      lh[cbind(seq_len(dims[1L]), last)][tail]
    } else {
      lh[idx][tail]
    }
    out_h[, r] <- h
  }
  list(log_s = out_s, log_h = out_h)
}

#' Survival estimands of one intercept or treatment over weighted rows
#'
#' The R mirror of the program's population estimands: the standardized
#' survival and hazard at the prediction times, and the RMST, the trapezoid
#' integral of the standardized survival on the RMST grid.
#' @param a Intercept draws.
#' @param beta Slope draws of the unit's slope group, draws by covariates.
#' @param g The unit's shape group.
#' @param rows `.target_rows()` output.
#' @param tau Between-study SD draws, for the curves averaged over the
#'   between-study distribution (`study_effect = "mean"`), or `NULL`.
#' @return A list: `log_s`, `log_h` (draws by prediction times), `rmst`,
#'   `eta` (draws by rows), `w`, and `share` (the resolution share of the
#'   RMST grid per draw, from the decay of the rows; see
#'   [.decay_share()]).
#' @noRd
.surv_rows_estimands <- function(object, a, beta, g, rows, tau = NULL) {
  sd <- object$stan_data
  eta <- a + beta %*% t(rows$x)
  shapes <- .surv_row_shapes(object, g, rows$x)
  flexible <- identical(object$surv_info$kind, "flexible")
  ph <- flexible || isTRUE(object$surv_info$is_ph)
  std <- .surv_rows_at_pred(object, eta, shapes, g, rows$w, tau = tau)
  grid <- sd$rmst_grid_times
  basis <- if (flexible) {
    list(m = NULL, i = matrix(sd$rmst_ibasis_group[g, , ], ncol = sd$n_scoef))
  }
  on_grid <- .surv_conditional_logs(object, eta, shapes, grid, basis,
                                    hazard = FALSE, tau = tau)
  s_grid <- exp(.surv_standardize_logs(on_grid, eta, rows$w, ph)$log_s)
  dt <- diff(grid)
  rmst <- as.vector(((s_grid[, -ncol(s_grid), drop = FALSE] +
                        s_grid[, -1L, drop = FALSE]) / 2) %*% dt)
  list(log_s = std$log_s, log_h = std$log_h, rmst = rmst, eta = eta,
       w = rows$w, share = .surv_grid_share(on_grid$log_s, rows$w))
}

#' Log standardized survival and hazard of a unit at prediction times
#'
#' @param eta,shapes Linear predictors of the rows and their shapes, for the
#'   same draws.
#' @param r The prediction times wanted, as indices.
#' @return `.surv_standardize_logs()` output.
#' @noRd
.surv_rows_at_pred <- function(object, eta, shapes, g, w,
                               r = seq_along(object$stan_data$pred_times),
                               tau = NULL) {
  sd <- object$stan_data
  flexible <- identical(object$surv_info$kind, "flexible")
  basis <- if (flexible) {
    at <- function(b) matrix(b[g, r, ], ncol = sd$n_scoef)
    list(m = at(sd$pred_basis_group), i = at(sd$pred_ibasis_group))
  }
  logs <- .surv_conditional_logs(object, eta, shapes, sd$pred_times[r], basis,
                                 tau = tau)
  .surv_standardize_logs(logs, eta, w,
                         flexible || isTRUE(object$surv_info$is_ph))
}

#' The log hazards of a program estimand, where the hazard has none
#'
#' The program reports the hazard on its natural scale. Where that is zero,
#' subnormal or infinite its log is lost although the log hazard is an
#' ordinary number, and with it any hazard ratio; there, and only there, the
#' log hazard is formed again from the parameter draws.
#' @param log_h Log of the reported hazard, draws by prediction times.
#' @noRd
.surv_restore_log_h <- function(object, log_h, a, beta, g, rows) {
  lost <- !is.na(log_h) & (log_h < log(.Machine$double.xmin) | log_h == Inf)
  d <- which(rowSums(lost) > 0)
  r <- which(colSums(lost) > 0)
  if (!length(d)) return(log_h)
  eta <- a[d] + beta[d, , drop = FALSE] %*% t(rows$x)
  shapes <- .surv_row_shapes(object, g, rows$x, keep = d)
  new <- .surv_rows_at_pred(object, eta, shapes, g, rows$w, r)$log_h
  at <- which(lost, arr.ind = TRUE)
  log_h[at] <- new[cbind(match(at[, 1L], d), match(at[, 2L], r))]
  log_h
}

#' Log standardized survival of a unit at the RMST horizon, per draw
#'
#' The rows' conditional survival at the last time of the RMST grid, the
#' horizon itself, standardized as the RMST of `.surv_rows_estimands()` is
#' (and, under `study_effect = "mean"`, averaged over the between-study
#' distribution), so that `-log` of it is the marginal cumulative hazard
#' there. Formed in R also for intercepts whose RMST the program reports.
#' @noRd
.surv_rows_log_s_horizon <- function(object, a, beta, g, rows, tau = NULL) {
  sd <- object$stan_data
  last <- length(sd$rmst_grid_times)
  eta <- a + beta %*% t(rows$x)
  shapes <- .surv_row_shapes(object, g, rows$x)
  flexible <- identical(object$surv_info$kind, "flexible")
  ph <- flexible || isTRUE(object$surv_info$is_ph)
  basis <- if (flexible) {
    list(m = NULL, i = matrix(sd$rmst_ibasis_group[g, last, ],
                              ncol = sd$n_scoef))
  }
  logs <- .surv_conditional_logs(object, eta, shapes,
                                 sd$rmst_grid_times[last], basis,
                                 hazard = FALSE, tau = tau)
  .surv_standardize_logs(logs, eta, rows$w, ph)$log_s[, 1L]
}

#' The resolution share of the RMST grid per draw
#'
#' The decay of each row's survival on the RMST grid, weighted by the rows'
#' weights, as `.decay_share()` reads it for `.warn_interval_share()`.
#' @param log_s Log survival on the RMST grid, `[draws, rows, times]`.
#' @noRd
.surv_grid_share <- function(log_s, w) {
  n_t <- dim(log_s)[3L]
  drop_max <- 0
  drop_total <- 0
  for (i in seq_along(w)) {
    parts <- .decay_parts(matrix(exp(log_s[, i, ]), ncol = n_t))
    drop_max <- drop_max + w[[i]] * parts$max
    drop_total <- drop_total + w[[i]] * parts$total
  }
  .decay_share(drop_max, drop_total)
}

#' The resolution share of the RMST grid for a program estimand
#'
#' The program reports the RMST alone, so the decay of the rows is formed
#' here, on an evenly spaced subset of at most 200 draws and 60 rows, which
#' keeps the check cheap.
#' @noRd
.surv_program_share <- function(object, a, beta, g, rows) {
  thin <- function(n, keep) {
    if (n <= keep) seq_len(n) else unique(round(seq(1, n, length.out = keep)))
  }
  d <- thin(length(a), 200L)
  r <- thin(nrow(rows$x), 60L)
  w <- rows$w[r] / sum(rows$w[r])
  eta <- a[d] + beta[d, , drop = FALSE] %*% t(rows$x[r, , drop = FALSE])
  shapes <- .surv_row_shapes(object, g, rows$x[r, , drop = FALSE], keep = d)
  basis <- if (identical(object$surv_info$kind, "flexible")) {
    list(i = matrix(object$stan_data$rmst_ibasis_group[g, , ],
                    ncol = object$stan_data$n_scoef))
  }
  logs <- .surv_conditional_logs(object, eta, shapes,
                                 object$stan_data$rmst_grid_times, basis,
                                 hazard = FALSE)
  .surv_grid_share(logs$log_s, w)
}

#' The program's survival estimands of an intercept in a study population
#' @noRd
.surv_program_estimands <- function(object, mu, pop) {
  d <- object$draws
  r <- seq_along(object$stan_data$pred_times)
  read <- function(stem) {
    cols <- sprintf("%s[%d,%d,%d]", stem, mu, pop, r)
    .require_draw_columns(d, cols, "prediction")
    as.matrix(d[cols])
  }
  rmst_col <- sprintf("rmst_pop[%d,%d]", mu, pop)
  .require_draw_columns(d, rmst_col, "prediction")
  list(log_s = -read("cumhaz_pop"), log_h = log(read("haz_pop")),
       s = read("surv_pop"), rmst = d[[rmst_col]])
}

#' Survival estimands of every unit in every target
#'
#' As `.network_means()`: the program's estimands of an intercept in a study
#' population; otherwise the R mirror over the target's rows, for a
#' treatment of hierarchical intercepts at the intercept `study_effect`
#' asks for, or under `"mean"` averaged over the between-study distribution
#' row by row (`.surv_mean_logs()`). Each element also holds the linear predictors and weights of
#' its rows, which the scalar effects read, and `mean`, the RMST.
#' @param scalar Whether the linear predictors of program estimands are
#'   needed (for the scalar effect).
#' @param share Whether program estimands need the resolution share of the
#'   RMST grid (for estimands that read the RMST).
#' @return A list over targets of lists over units.
#' @noRd
.surv_network_means <- function(object, units, targets, newdata,
                                study_effect = NULL, seed = NULL,
                                scalar = FALSE, share = FALSE,
                                horizon = FALSE) {
  u <- tau <- NULL
  if (identical(study_effect, "mean")) {
    .require_draw_columns(object$draws, "tau[1]", "between-study SD")
    tau <- object$draws[["tau[1]"]]
  }
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    .require_draw_columns(object$draws, "tau[1]", "between-study SD")
    n <- nrow(object$draws)
    k <- if (study_effect == "new") nrow(units) else 1L
    u <- .with_local_seed(seed, matrix(stats::rnorm(n * k), n, k))
    u <- u[, if (k == 1L) rep(1L, nrow(units)) else seq_len(k), drop = FALSE]
    u <- u * object$draws[["tau[1]"]]
  }
  lapply(seq_len(nrow(targets)), function(t) {
    pop <- targets$pop[[t]]
    rows <- .target_rows(object, pop, newdata)
    lapply(seq_len(nrow(units)), function(j) {
      unit <- units[j, ]
      a <- .unit_intercept(object, unit)
      beta <- .group_slopes(object, unit$group)
      g <- .surv_unit_group(object, unit)
      if (!is.na(unit$mu) && !is.na(pop)) {
        m <- .surv_program_estimands(object, unit$mu, pop)
        m$log_h <- .surv_restore_log_h(object, m$log_h, a, beta, g, rows)
        if (scalar) m$eta <- a + beta %*% t(rows$x)
        if (share) {
          m$share <- .surv_program_share(object, a, beta, g, rows)
        }
        if (horizon) {
          m$log_s_tau <- .surv_rows_log_s_horizon(object, a, beta, g, rows)
        }
        m$w <- rows$w
        m$mean <- m$rmst
        return(m)
      }
      if (!is.null(u)) a <- a + u[, j]
      m <- .surv_rows_estimands(object, a, beta, g, rows, tau)
      if (horizon) {
        m$log_s_tau <- .surv_rows_log_s_horizon(object, a, beta, g, rows, tau)
      }
      m$mean <- m$rmst
      m
    })
  })
}

#' predict() for a survival fit of the second shape
#' @noRd
.predict_network_survival <- function(object, population, chosen, type,
                                      summary, probs, times, newdata,
                                      study_effect, seed) {
  valid <- c("survival", "hazard", "cumhaz", "rmst", "median")
  type <- type %||% "survival"
  if (identical(type, "loghr")) {
    stop("`type = \"loghr\"` is the log hazard ratio of two treatments, a ",
         "contrast: with more than two treatments use marginal_effects(), ",
         "whose `at_time` reads the marginal hazard ratio at a time.",
         call. = FALSE)
  }
  type <- .validate_choice(type, valid, "type")
  targets <- .network_targets(object, population, chosen, newdata)
  study_effect <- .surv_default_study_effect(object, study_effect)
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  if (!is.null(seed) && !isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  scalar <- type %in% c("rmst", "median")
  if (scalar && !is.null(times)) {
    stop("`times` selects curve times; the RMST integrates to the fitted ",
         "horizon and the median is searched over `pred_times`; change ",
         "either by refitting.", call. = FALSE)
  }
  units <- .network_units(object, study_effect)
  means <- .surv_network_means(object, units, targets, newdata, study_effect,
                               seed %||% 2026, share = type == "rmst")
  .transported_baseline_note(object)
  pred_times <- object$stan_data$pred_times
  idx <- .surv_time_selection(times, pred_times)
  j <- rep(seq_len(nrow(units)), nrow(targets))
  t <- rep(seq_len(nrow(targets)), each = nrow(units))
  values <- Map(function(j, t) {
    m <- means[[t]][[j]]
    switch(type,
           survival = exp(m$log_s)[, idx, drop = FALSE],
           hazard = exp(m$log_h)[, idx, drop = FALSE],
           cumhaz = (-m$log_s)[, idx, drop = FALSE],
           rmst = matrix(m$rmst, ncol = 1L),
           median = matrix(.surv_median_from_draws(exp(m$log_s), pred_times),
                           ncol = 1L))
  }, j, t)
  if (type == "rmst") {
    .warn_interval_share(lapply(seq_along(j), function(i) {
      means[[t[i]]][[j[i]]]$share
    }))
  }
  cells <- data.frame(study = units$study[j], treatment = units$treatment[j],
                      population = targets$label[t],
                      stringsAsFactors = FALSE)
  out <- .surv_result_frame(
    values, cells, type, summary, probs,
    times_out = if (!scalar) pred_times[idx],
    origin = if (!scalar) .surv_origin(type, times, pred_times) else NA_real_,
    horizon = if (type == "rmst") max(object$stan_data$rmst_grid_times),
    requested_times = attr(idx, "requested")
  )
  if (!summary) return(out)
  if (!is.null(study_effect)) out$study_effect <- study_effect
  .mlumr_result(out, "mlumr_prediction", ptype = type, family = "survival")
}

#' Label of the scalar survival effect of a fit of the second shape
#'
#' As `.surv_scalar_label()`: the marginal hazard ratio under proportional
#' hazards; a time ratio for an SPFA AFT fit whose intercepts share one
#' shape; otherwise the exponentiated location contrast. A shape that depends
#' on covariates is still one shape: both arms have it at every profile.
#' @param profile `TRUE` for the contrast at one covariate profile, where the
#'   slopes of a relaxed fit give one location shift.
#' @noRd
.network_surv_label <- function(object, profile = FALSE) {
  info <- object$surv_info
  if (isTRUE(info$is_ph)) return("HR")
  shapes <- (info$n_aux %||% 0L) > 0L &&
    length(unique(object$stan_data$aux_group_of_mu)) > 1L
  relaxed <- identical(object$model, "relaxed") && !profile
  if (shapes || relaxed) "EXP_DELTA_ETA" else "TR"
}

#' marginal_effects() for a survival fit of the second shape
#'
#' For each target and pair of treatments, as for the other families: the
#' RMST difference, the RMST ratio and the scalar effect of each pair of
#' units, or pooled over the arms of each treatment with weights `a_j` and
#' `b_l` the pair-weighted average `sum_jl a_j b_l d_jl` of the unit
#' contrasts `d_jl` on the scale the effect is averaged on (the RMST, the
#' log RMST, the log hazard or time ratio). Under proportional hazards the
#' scalar is the marginal hazard ratio at one time, the same for every pair
#' it averages: at each `at_time`, the difference of the log standardized
#' hazards at that fitted time for every pair, or at `at_time = 0` (only
#' when no pair has arms of different shape groups) the limit at the start
#' of follow-up, `log sum_i w_i exp(eta_ji) - log sum_i w_i exp(eta_li)`.
#' With no `at_time` a contrast whose pairs all share a shape group is read
#' at the start of follow-up, and one with a pair of positive weight across
#' groups has no default time: it is left out of `effect = "all"`, with a
#' message, and refused under `effect = "hr"`. For an AFT distribution the
#' scalar is the location contrast `sum_i w_i (eta_ji - eta_li)`. Under
#' `study_effect = "mean"` the units' curves are averaged over the
#' between-study distribution and the scalar is read from the same linear
#' predictors: the `t -> 0` hazard ratio of one shape group gains the factor
#' `exp(tau^2 / 2)` in both treatments, and with one shape and SPFA slopes
#' the averaged curves are rescaled copies in time by the typical time
#' ratio, so both equal the typical study's; at a fitted time the averaged
#' hazards are read; the exponentiated location contrast describes no
#' averaged curves and is refused.
#' @param chr `FALSE` for conditional effects, where each target is one
#'   profile: the arms then have the shape of the profile, so a shape
#'   regression leaves their hazards proportional, and no cumulative hazard
#'   ratio is given.
#' @noRd
.marginal_effects_network_survival <- function(object, population, chosen,
                                               effect, summary, probs,
                                               newdata, pool, weights,
                                               study_effect, at_time,
                                               chr = TRUE) {
  label <- .network_surv_label(object, profile = !chr)
  scalar_effect <- .surv_scalar_effect_name(label)
  if (!chr && identical(effect, "chr")) {
    stop("`effect = \"chr\"`, the cumulative hazard ratio at the RMST ",
         "horizon, is a contrast of two populations' marginal curves; ",
         "conditional effects do not report it.", call. = FALSE)
  }
  valid <- c("all", scalar_effect, "rmstd", "rmstr", if (chr) "chr")
  if (!effect %in% valid) {
    stop(.surv_effect_scale_error(effect, label, scalar_effect,
                                  .aux_shapes_differ(object),
                                  valid), call. = FALSE)
  }
  ph <- label == "HR"
  pred_times <- object$stan_data$pred_times
  targets <- .network_targets(object, population, chosen, newdata)
  study_effect <- .surv_default_study_effect(object, study_effect)
  opts <- .contrast_options(object, study_effect, pool, weights, "predict")
  study_effect <- opts$study_effect
  if (identical(study_effect, "mean") && label == "EXP_DELTA_ETA" &&
        effect %in% c("all", scalar_effect)) {
    stop(sprintf(paste0(
      "`effect = \"%s\"` has no exponentiated location contrast under ",
      "study_effect = \"mean\": averaged over the between-study ",
      "distribution, the curves of treatments whose baseline shapes or ",
      "slopes differ are not rescaled copies of one another in time, so no ",
      "location contrast describes them. Request effect = \"rmstd\" or ",
      "\"rmstr\", which these curves define."
    ), effect), call. = FALSE)
  }
  if (!is.null(at_time) && !ph) {
    stop("`at_time` applies only to the marginal hazard ratio of a ",
         "proportional-hazards distribution. This fit is AFT, whose scalar ",
         "effect is a location contrast with no evaluation time.",
         call. = FALSE)
  }
  set <- .contrast_units(object, study_effect, opts$pooled, weights)
  units <- set$units
  shape <- .surv_has_shape(object)
  group <- vapply(seq_len(nrow(units)), function(j) {
    .surv_unit_group(object, units[j, ])
  }, integer(1))
  # Whether some pair compared has arms of different shape groups, or any
  # pair in a population under a shape regression (the shape varies with the
  # covariates, so the hazards of two arms are not proportional there), so
  # that the start of follow-up has no closed form for it.
  regressed <- chr && .has_aux_regression(object)
  w_all <- set$w %||% rep(1, nrow(units))
  live <- w_all > 0
  across <- ph && any(outer(units$trt, units$trt, "!=") &
                        ((shape & outer(group, group, "!=")) | regressed) &
                        outer(live, live, "&"))
  effs <- if (effect == "all") {
    c("rmstd", "rmstr", if (chr) "chr", scalar_effect)
  } else {
    effect
  }
  rmst_effs <- intersect(c("rmstd", "rmstr", "chr"), effs)
  hr <- if (ph && scalar_effect %in% effs && !is.null(at_time)) {
    .surv_hr_times(at_time, pred_times, !across, regressed)
  }
  means <- .surv_network_means(object, units, targets, newdata, study_effect,
                               scalar = scalar_effect %in% effs,
                               share = any(c("rmstd", "rmstr") %in% effs),
                               horizon = "chr" %in% effs)
  if (any(c("rmstd", "rmstr") %in% effs)) {
    .warn_interval_share(unlist(lapply(means, function(m) {
      lapply(m, `[[`, "share")
    }), recursive = FALSE))
  }
  # The scalar contrast of units j and l in target t: at fitted time
  # `t_index`, or with `t_index = 0` at the start of follow-up, which a pair
  # across shape groups does not have.
  scalar_of <- function(t, j, l, t_index) {
    mj <- means[[t]][[j]]
    ml <- means[[t]][[l]]
    if (!ph) {
      return(list(d = as.vector((mj$eta - ml$eta) %*% mj$w), at = NA_real_,
                  needs = FALSE))
    }
    if (t_index > 0L) {
      return(list(d = mj$log_h[, t_index] - ml$log_h[, t_index],
                  at = pred_times[[t_index]], needs = FALSE))
    }
    if ((shape && group[[j]] != group[[l]]) || regressed) {
      return(list(d = rep(NA_real_, nrow(object$draws)), at = NA_real_,
                  needs = TRUE))
    }
    list(d = .log_wmean_exp_rows(mj$eta, mj$w) -
           .log_wmean_exp_rows(ml$eta, ml$w), at = 0, needs = FALSE)
  }
  # One pass of .contrast_draws() over `eff_list`, with the time of each
  # row and whether it needed a time, in the order of its rows.
  run <- function(eff_list, t_index = 0L) {
    record <- new.env(parent = emptyenv())
    record$at <- list()
    record$needs <- list()
    finish <- function(eff, t, ia, ib, diff) {
      wa <- if (is.null(set$w)) rep(1, length(ia)) else set$w[ia]
      wb <- if (is.null(set$w)) rep(1, length(ib)) else set$w[ib]
      pairs <- expand.grid(l = seq_along(ib), j = seq_along(ia))
      # An arm of zero weight takes no part: 0 * -Inf would make NaN.
      pairs <- pairs[wa[pairs$j] * wb[pairs$l] > 0, , drop = FALSE]
      parts <- lapply(seq_len(nrow(pairs)), function(k) {
        j <- ia[[pairs$j[k]]]
        l <- ib[[pairs$l[k]]]
        wt <- wa[[pairs$j[k]]] * wb[[pairs$l[k]]]
        if (eff == "rmstd") {
          return(list(d = wt * (means[[t]][[j]]$rmst - means[[t]][[l]]$rmst),
                      at = NA_real_, needs = FALSE))
        }
        if (eff == "rmstr") {
          return(list(d = wt * (log(means[[t]][[j]]$rmst) -
                                  log(means[[t]][[l]]$rmst)),
                      at = NA_real_, needs = FALSE))
        }
        if (eff == "chr") {
          # The log of the ratio of the cumulative hazards -log S(tau).
          return(list(d = wt * (log(-means[[t]][[j]]$log_s_tau) -
                                  log(-means[[t]][[l]]$log_s_tau)),
                      at = NA_real_, needs = FALSE))
        }
        s <- scalar_of(t, j, l, t_index)
        list(d = wt * s$d, at = s$at, needs = s$needs)
      })
      d <- Reduce(`+`, lapply(parts, `[[`, "d"))
      at <- unique(vapply(parts, `[[`, numeric(1), "at"))
      record$at[[length(record$at) + 1L]] <- at[[1L]]
      record$needs[[length(record$needs) + 1L]] <-
        any(vapply(parts, `[[`, logical(1), "needs"))
      if (eff == "rmstd") d else exp(d)
    }
    out <- .contrast_draws(object, units, targets, means, eff_list, set$w,
                           study_effect, c(population = "label"), finish)
    out$labels$at_time <- unlist(record$at)
    list(draws = out$draws, labels = out$labels,
         needs = unlist(record$needs))
  }
  pieces <- list()
  if (length(rmst_effs)) pieces[[1L]] <- run(rmst_effs)
  if (scalar_effect %in% effs) {
    times <- if (is.null(hr)) 0L else hr$index
    for (k in seq_along(times)) {
      p <- run(scalar_effect, times[[k]])
      if (!is.null(hr) && length(hr$time) > 1L) {
        named <- sprintf("%s at t = %s", p$labels$variable,
                         .surv_time_labels(hr$time)[[k]])
        p$labels$variable <- named
        colnames(p$draws) <- named
      }
      pieces[[length(pieces) + 1L]] <- p
    }
  }
  draws <- do.call(cbind, lapply(pieces, `[[`, "draws"))
  labels <- do.call(rbind, lapply(pieces, `[[`, "labels"))
  needs <- unlist(lapply(pieces, `[[`, "needs"))
  rownames(labels) <- NULL
  if (any(needs)) {
    # No default time between shape groups: refuse a hazard ratio asked for
    # by name, else leave it out and say so.
    named <- sprintf("%s in %s", labels$contrast[needs],
                     labels$population[needs])
    if (effect != "all") .hr_needs_time_error(named, regressed)
    .hr_omitted_message(named, regressed)
    draws <- draws[, !needs, drop = FALSE]
    labels <- labels[!needs, , drop = FALSE]
    rownames(labels) <- NULL
  }
  horizon <- max(object$stan_data$rmst_grid_times)
  if (!is.null(labels$averaged_on)) {
    labels$averaged_on[labels$effect == "CHR"] <- "log cumulative hazard"
  }
  scalar_row <- tolower(labels$effect) == scalar_effect
  if (!any(scalar_row)) labels$at_time <- NULL
  if (any(!scalar_row)) labels$horizon <- ifelse(scalar_row, NA_real_, horizon)
  attr(draws, "weights") <- set$table
  if (!summary) {
    # As for two treatments: the times and horizons on attributes.
    if (!is.null(labels$at_time)) {
      attr(draws, "at_time") <- stats::setNames(labels$at_time,
                                                labels$variable)
    }
    attr(draws, "horizon") <- stats::setNames(
      ifelse(scalar_row, NA_real_, horizon), labels$variable
    )
    return(draws)
  }
  .mlumr_result(cbind(labels, .summarize_draw_matrix(draws, probs),
                      row.names = NULL),
                "mlumr_marginal_effects", family = "survival",
                weights = set$table, rmst_horizon = horizon)
}

#' conditional_predict() and conditional_effects() for a survival fit of the
#' second shape
#'
#' Each profile is a target of one row, so the curves and contrasts are those
#' of predict() and marginal_effects() with that row as `newdata`.
#' @param fun `.predict_network_survival` or
#'   `.marginal_effects_network_survival`.
#' @param ... Its other arguments, except `newdata`.
#' @noRd
.conditional_network_survival <- function(object, newdata, summary, fun, ...) {
  rows <- .profile_targets(object, newdata)$row
  # The draws of a contrast are one column per contrast, and those of a
  # prediction one row per cell.
  contrast <- identical(fun, .marginal_effects_network_survival)
  # Resolved once, so the profiles share the study effect and its message.
  args <- list(...)
  args["study_effect"] <- list(.surv_default_study_effect(object,
                                                          args$study_effect))
  # A profile is not a population: no cumulative hazard ratio, as for two
  # treatments.
  if (contrast) args$chr <- FALSE
  first <- NULL
  # A hazard ratio left out is left out for every profile: said once.
  omitted <- FALSE
  parts <- lapply(rows, function(i) {
    out <- withCallingHandlers(
      do.call(fun, c(list(object, newdata = newdata[i, , drop = FALSE],
                          summary = summary), args)),
      mlumr_hr_omitted = function(m) {
        if (omitted) invokeRestart("muffleMessage")
        omitted <<- TRUE
      }
    )
    if (is.null(first)) first <<- out
    if (!summary && contrast) {
      names(out) <- sub(", Target]", sprintf(", %d]", i), names(out),
                        fixed = TRUE)
      return(out)
    }
    out$population <- NULL
    if (!is.null(out$variable)) {
      out$variable <- sub(", Target]", sprintf(", %d]", i), out$variable,
                          fixed = TRUE)
    }
    cbind(profile = i, as.data.frame(out), stringsAsFactors = FALSE)
  })
  if (!summary && contrast) {
    out <- do.call(cbind, parts)
    attr(out, "weights") <- attr(parts[[1L]], "weights")
    return(out)
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  if (!contrast) return(out)
  # The class and attributes of conditional_effects() for the other
  # families, so that plot() and print() dispatch.
  .mlumr_result(out, "mlumr_conditional_effects", family = "survival",
                weights = attr(first, "weights"),
                rmst_horizon = attr(first, "rmst_horizon"))
}

#' Treatment scores of a survival fit of the second shape, per draw and target
#'
#' As `.network_rank_scores()`: the log of the marginal survival at one time
#' (kept as a log, so survival that rounds to one still orders the
#' treatments), or the RMST; the arms of a treatment averaged with the
#' weights of `.pool_weights()`, on the RMST scale the pooled `rmstd` of
#' marginal_effects() uses, or on the log survival.
#' @noRd
.network_survival_rank_scores <- function(object, population, newdata, effect,
                                          weights, study_effect, seed, type,
                                          times) {
  if (!is.null(effect)) {
    stop("`effect` sets the scale of pooled means; a survival fit is ranked ",
         "on `type`, and its arms are averaged on that scale.", call. = FALSE)
  }
  type <- .validate_choice(type %||% "survival", c("survival", "rmst"),
                           "type")
  if (type == "survival" && length(times) != 1L) {
    stop("Ranking on survival needs one time: give `times` a single value, ",
         "or rank on type = \"rmst\".", call. = FALSE)
  }
  if (type == "rmst" && !is.null(times)) {
    stop("`times` applies to type = \"survival\"; the RMST integrates to the ",
         "fitted horizon.", call. = FALSE)
  }
  targets <- .network_targets(object, population, !is.null(population),
                              newdata)
  study_effect <- .surv_default_study_effect(object, study_effect)
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  if (!is.null(seed) && !isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  units <- .network_units(object, study_effect)
  if (!is.null(weights) && anyNA(units$study)) {
    stop("`weights` pool the arms of each treatment's studies, but these ",
         "estimands have one value per treatment already.", call. = FALSE)
  }
  w <- .pool_weights(units, weights)
  pooled <- anyDuplicated(units$trt) > 0L
  means <- .surv_network_means(object, units, targets, newdata, study_effect,
                               seed %||% 2026, share = type == "rmst")
  if (type == "rmst") {
    .warn_interval_share(unlist(lapply(means, function(m) {
      lapply(m, `[[`, "share")
    }), recursive = FALSE))
  }
  idx <- if (type == "survival") {
    .surv_time_selection(times, object$stan_data$pred_times)
  }
  trt <- object$data$treatments
  n <- nrow(object$draws)
  values <- lapply(means, function(m) {
    matrix(vapply(trt$trt, function(k) {
      # An arm of zero weight takes no part: 0 * -Inf would make NaN.
      i <- which(units$trt == k & w > 0)
      v <- vapply(m[i], function(u) {
        if (type == "rmst") u$rmst else u$log_s[, idx]
      }, numeric(n))
      as.vector(matrix(v, nrow = n) %*% w[i])
    }, numeric(n)), nrow = n)
  })
  list(values = values, treatments = as.character(trt$treatment),
       targets = targets$label, study_effect = study_effect,
       effect = if (pooled) {
         c(survival = "log survival", rmst = "RMST")[[type]]
       },
       weights = if (pooled) {
         data.frame(treatment = units$treatment, study = units$study,
                    weight = w, stringsAsFactors = FALSE)
       },
       reading = .rank_reading(type, object$stan_data$pred_times[idx],
                               object$stan_data$rmst_grid_times))
}
