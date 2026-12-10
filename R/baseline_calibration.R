# Calibration of a fit's intercepts to an external mean outcome on one
# treatment in a target population. Per posterior draw, the anchor's
# location `L` solves `sum_m w_m g^{-1}(L + z_m) = b`, with `z_m` the
# anchor's covariate part on each target row and `b` the paired baseline
# draw; every other intercept is then `L` plus its fitted difference from
# the anchor's intercept.

#' The baseline of each draw on the scales the root reads
#'
#' @param b Baseline draws: a probability, mean or rate with
#'   `type = "response"`; the link of the marginal mean with `"link"`.
#' @param family,link The fit's family and link.
#' @return A list: `reason` (`NA` for a usable draw, else `"outside"` or
#'   `"endpoint"`) and the target on the link's scales: `value` (identity),
#'   `log` (log link), or `g`, `lp`, `lq`, `p` and `q` (binary links: the
#'   link, the two log tails and the two tails as doubles).
#' @noRd
.baseline_target <- function(b, type, family, link) {
  b <- as.numeric(b)
  reason <- rep(NA_character_, length(b))
  bad <- is.na(b)
  if (identical(link, "identity")) {
    reason[bad | is.infinite(b)] <- "outside"
    return(list(reason = reason, value = b))
  }
  if (identical(link, "log")) {
    if (type == "link") {
      reason[bad] <- "outside"
      reason[!bad & is.infinite(b)] <- "endpoint"
      return(list(reason = reason, log = b))
    }
    reason[bad | b < 0] <- "outside"
    reason[!bad & (b == 0 | is.infinite(b))] <- "endpoint"
    return(list(reason = reason, log = suppressWarnings(log(b))))
  }
  if (type == "link") {
    reason[bad] <- "outside"
    reason[!bad & is.infinite(b)] <- "endpoint"
    g <- ifelse(is.na(reason), b, 0)
    lpq <- .binary_log_probs(g, link)
    p <- exp(lpq$event)
    q <- exp(lpq$nonevent)
    reason[is.na(reason) & (p == 0 | q == 0)] <- "endpoint"
    return(list(reason = reason, g = b, lp = lpq$event, lq = lpq$nonevent,
                p = p, q = q))
  }
  reason[bad | b < 0 | b > 1] <- "outside"
  reason[!bad & (b == 0 | b == 1)] <- "endpoint"
  ok <- is.na(reason)
  lp <- lq <- rep(NA_real_, length(b))
  lp[ok] <- log(b[ok])
  lq[ok] <- log1p(-b[ok])
  g <- rep(NA_real_, length(b))
  g[ok] <- .binary_link_from_logs(lp[ok], lq[ok], link)
  # `q` is read only when `b > 1/2`, where `1 - b` is exact.
  list(reason = reason, g = g, lp = lp, lq = lq, p = b, q = 1 - b)
}


#' `n - M p` for an integer count `n`, an integer `M` and a double `p`
#'
#' The product is split by Dekker's method, so the difference carries one
#' rounding relative to itself, however near `M p` is to `n`.
#' @noRd
.count_less_product <- function(n, m, p) {
  split <- function(a) {
    c <- 134217729 * a
    hi <- c - (c - a)
    list(hi = hi, lo = a - hi)
  }
  x <- m * p
  sm <- split(m)
  sp <- split(p)
  err <- sm$lo * sp$lo - (((x - sm$hi * sp$hi) - sm$lo * sp$hi) -
                            sm$hi * sp$lo)
  (n - x) - err
}


#' The anchor's location that matches its mean to the baseline, per draw
#'
#' Rows of `z` are draws and columns the target's rows, equally weighted.
#' Identity link: `L = b - mean(z)`. Log link: `L = log b - log mean
#' exp(z)`. Binary links: a safeguarded Newton iteration inside the bracket
#' `[g(b) - max z, g(b) - min z]`, on the residual
#' `(W_pos - b) + (sum_neg w p - sum_pos w q)` with the rows split by which
#' tail is the smaller, so neither part cancels, and with a bound `E` on its
#' rounding error. The bracket moves only on a residual whose sign exceeds
#' `E`. A draw is solved when the bracket is narrower than
#' `tol_abs + tol_rel |L|`, or when the residual's sign is unknown and the
#' set of locations it could hold, of width `2 E / slope`, is narrower than
#' that; otherwise the draw is not resolved.
#' @param z Matrix, draws by target rows: the anchor's covariate part.
#' @param target `.baseline_target()` output, usable draws only.
#' @return A list: `L` (the location; `NA` where not resolved) and `reason`
#'   (`NA`, or `"unresolved"`).
#' @noRd
.calibration_root <- function(z, target, link, tol_abs = 1e-10,
                              tol_rel = 1e-12, max_iter = 200L) {
  n <- nrow(z)
  if (identical(link, "identity")) {
    return(list(L = target$value - rowMeans(z),
                reason = rep(NA_character_, n)))
  }
  if (identical(link, "log")) {
    # Row by row, not by a matrix product, so a draw's value does not depend
    # on the other draws in `z`.
    top <- apply(z, 1L, max)
    return(list(L = target$log - (top + log(rowMeans(exp(z - top)))),
                reason = rep(NA_character_, n)))
  }
  eps <- .Machine$double.eps
  zmax <- apply(z, 1L, max)
  zmin <- apply(z, 1L, min)
  lo <- target$g - zmax
  hi <- target$g - zmin
  L <- pmin(pmax(target$g - rowMeans(z), lo), hi)
  # One profile, or a predictor constant over the target: no iteration.
  done <- hi - lo == 0
  L[done] <- lo[done]
  reason <- rep(NA_character_, n)
  step_old <- hi - lo
  tol <- function(x) tol_abs + tol_rel * abs(x)
  for (iter in seq_len(max_iter)) {
    act <- which(!done)
    if (!length(act)) break
    ev <- .calibration_residual(L[act], z[act, , drop = FALSE],
                                lapply(target, `[`, act), link)
    known <- abs(ev$r) > ev$e
    # A residual whose sign is not known puts the root within E / slope of
    # this location; it is accepted only when that set is narrow enough.
    flat <- act[!known]
    if (length(flat)) {
      width <- 2 * ev$e[!known] / ev$slope[!known]
      ok <- is.finite(width) & width < tol(L[flat])
      reason[flat[!ok]] <- "unresolved"
      L[flat[!ok]] <- NA_real_
      done[flat] <- TRUE
    }
    k <- act[known]
    if (!length(k)) next
    r <- ev$r[known]
    slope <- ev$slope[known]
    above <- r > 0
    hi[k[above]] <- L[k[above]]
    lo[k[!above]] <- L[k[!above]]
    closed <- hi[k] - lo[k] < tol(L[k])
    L[k[closed]] <- lo[k[closed]] + (hi[k[closed]] - lo[k[closed]]) / 2
    done[k[closed]] <- TRUE
    open <- !closed
    k <- k[open]
    if (!length(k)) next
    r <- r[open]
    slope <- slope[open]
    step <- r / slope
    # Past a converged Newton point by a quarter tolerance, so the next
    # residual lands on the other side and closes the bracket.
    small <- is.finite(step) & abs(step) < tol(L[k]) / 4
    step[small] <- sign(r[small]) * (abs(step[small]) + tol(L[k[small]]) / 4)
    proposal <- L[k] - step
    bisect <- !is.finite(proposal) | proposal <= lo[k] | proposal >= hi[k] |
      abs(step) > step_old[k] / 2
    proposal[bisect] <- lo[k[bisect]] + (hi[k[bisect]] - lo[k[bisect]]) / 2
    step_old[k] <- ifelse(bisect, (hi[k] - lo[k]) / 2, abs(step))
    L[k] <- proposal
  }
  left <- !done
  reason[left] <- "unresolved"
  L[left] <- NA_real_
  list(L = L, reason = reason)
}


#' The split residual of the binary root, its rounding bound and its slope
#'
#' In units of the row weight sum: `r = sum_m w_m p_m - b` formed as the
#' exact weight term `W_pos - b` (or `q_b - W_neg` when `b > 1/2`) plus the
#' small tails, each row contributing the tail that carries its digits;
#' `e` bounds the rounding of `r` (summation, the tails, and the rounding of
#' `L + z` through the density); `slope` is `sum_m w_m f(eta_m)`.
#' @noRd
.calibration_residual <- function(L, z, target, link) {
  m <- ncol(z)
  eta <- L + z
  lpq <- .binary_log_probs(eta, link)
  shape <- function(v) matrix(v, nrow = nrow(z))
  lp <- shape(lpq$event)
  lq <- shape(lpq$nonevent)
  pos <- lq < lp
  tail <- exp(ifelse(pos, lq, lp))
  log_f <- switch(link, logit = lp + lq,
                  probit = stats::dnorm(eta, log = TRUE),
                  cloglog = eta + lq)
  f <- exp(shape(log_f))
  n_pos <- rowSums(pos)
  low <- target$p <= 0.5
  weight_term <- ifelse(low, .count_less_product(n_pos, m, target$p),
                        -.count_less_product(m - n_pos, m, target$q)) / m
  tails <- rowSums(ifelse(pos, -tail, tail)) / m
  abs_tails <- rowSums(tail) / m
  eps <- .Machine$double.eps
  e <- eps * (2 * abs(weight_term) + (m + 4) * abs_tails +
                2 * rowSums(abs(eta) * f) / m) + 2^-1074
  list(r = weight_term + tails, e = e, slope = rowSums(f) / m)
}
