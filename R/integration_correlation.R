# Exact copula correlation of add_integration() ------------------------------
#
# Under `cor_mapping = "exact"` a covariate-scale correlation is mapped to
# the Gaussian copula at the margins of the population in which it was
# observed (the source margins): the patient-level data for a correlation
# estimated from them, `cor_margins` for a supplied matrix. The latent matrix
# is transported unchanged to every row of an aggregate study; the
# covariate-scale correlation it implies in a row depends on the row's
# margins. The maps and their inverse are in R/copula_correlation.R.


#' One of the choices of an argument, the first by default
#' @noRd
.copula_choice <- function(x, choices, name) {
  if (identical(x, choices)) return(choices[[1L]])
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices) {
    stop(sprintf("`%s` must be one of: %s.", name,
                 paste(sprintf("\"%s\"", choices), collapse = ", ")),
         call. = FALSE)
  }
  x
}


#' Check the arguments of the exact copula correlation against the mapping
#' @noRd
.check_copula_args <- function(cor_mapping, cor_margins, cor_repair) {
  mapping <- .copula_choice(cor_mapping, c("exact", "legacy"), "cor_mapping")
  repair <- .copula_choice(cor_repair, c("none", "regularize"), "cor_repair")
  if (mapping == "legacy" && !is.null(cor_margins)) {
    stop("`cor_margins` applies to `cor_mapping = \"exact\"`; the legacy ",
         "maps take no source margins.", call. = FALSE)
  }
  if (mapping == "legacy" && repair != "none") {
    stop("`cor_repair` applies to `cor_mapping = \"exact\"`; the legacy maps ",
         "always repair a copula matrix that is not positive definite.",
         call. = FALSE)
  }
  list(mapping = mapping, repair = repair)
}


#' The mapping a stored specification was built under
#'
#' A specification stored by an earlier version has no `cor_mapping` and was
#' built by the legacy maps.
#' @noRd
.spec_mapping <- function(st) st$cor_mapping %||% "legacy"


# Margins ---------------------------------------------------------------------

#' Support and masses of a discrete margin, read from its quantile function
#'
#' The levels are read on the normal score `z`, as `.subgroup_latent_ends()`
#' reads the levels of an ordered margin: the margin at `pnorm(z)` is
#' nondecreasing in `z`, and each change of level is located by bisection
#' between two scores that give different levels, down to adjacent doubles.
#' The score of a change is the normal quantile of the distribution function
#' at the lower level, so a mass is a difference of `pnorm()` at two scores,
#' each taken on its own tail. Scores run over `[-37, z_top]`. Upper tail
#' probabilities are read through `lower.tail = FALSE` where the quantile
#' function has that formal (`.tail_reader()`), so `z_top` can reach 37;
#' without it `z_top` is 8.2, the largest score whose probability is a double
#' below one.
#'
#' Everything below the first level read and above the last is put on those
#' levels. Lumping the tail above level `x_K` into it (`X_K = min(X, x_K)`)
#' moves the correlation of the margin with any other by at most
#' `2 ||g - g_K||_2 / sd(g_K)`, `g` the raw score (the value on the Pearson
#' scale, the midrank on the Spearman scale): the standardized scores differ
#' by at most that in mean square, and the other margin's standardized score
#' has unit variance (Cauchy Schwarz). With `T = P(X > x_K)` and
#' `P = P(X >= x_K)`:
#' * Spearman: the midranks of the levels above `x_K` lie in
#'   `[F(x_K-), 1]` and the lumped midrank is `F(x_K-) + P / 2`, so
#'   `||g - g_K||_2^2 <= T P (T + P) / 4`, which needs only masses.
#' * Pearson: `||g - g_K||_2^2 <= E[(X - x_K)_+^2]`, the second moment of the
#'   tail. Above the last level read it is bounded by
#'   `P(X > x_top) (sup X - x_K)^2` for a bounded support, and for
#'   [stats::qpois()], [stats::qnbinom()] and [stats::qgeom()] by the ratio of
#'   successive masses: for `x >= m` it is at most `r < 1`, so the tail sum is
#'   at most `p(m) sum_j (m + j - x_K)^2 r^j`. An unbounded tail of any other
#'   quantile function has no bound on this scale and is refused.
#' The lower tail below `z = -37` (probability 5.7e-300) is bounded in the
#' same way from `inf X`. `x_K` is the lowest level whose total bound,
#' upper and lower, is at most `tol`; when no level read passes, the upper
#' tail is read further, up to `z = 37`.
#'
#' @param d A `distr()` object.
#' @param row The data its arguments are evaluated in.
#' @param scale `"pearson"` or `"spearman"`, the scale the margin is used on.
#' @param tol The largest error of a correlation the truncation may cause.
#' @param label The margin named for messages.
#' @return A list: `support`, `prob` and `bound` (the bound on the error of a
#'   correlation that the truncation causes). One level for a degenerate
#'   margin.
#' @noRd
.distr_levels <- function(d, row = list(), scale = "spearman", tol = 1e-10,
                          label = "the margin") {
  lower <- .tail_reader(d, row, TRUE) %||% function(u) eval_distr(d, u, row)
  upper <- .tail_reader(d, row, FALSE)
  unread <- function(why) {
    stop(sprintf("The levels of %s cannot be read from its quantile function: %s.",
                 label, why), call. = FALSE)
  }
  x_at <- function(z) {
    out <- numeric(length(z))
    neg <- z <= 0
    if (any(neg)) out[neg] <- lower(stats::pnorm(z[neg]))
    if (any(!neg)) {
      out[!neg] <- if (is.null(upper)) {
        lower(stats::pnorm(z[!neg]))
      } else {
        upper(stats::pnorm(-z[!neg]))
      }
    }
    if (any(!is.finite(out))) unread("it returns a value that is not finite")
    out
  }
  # Changes of level on (from, to]: their scores and the levels above them.
  changes <- function(from, to) {
    z <- seq(from, to, length.out = 257L)
    x <- x_at(z)
    if (any(diff(x) < 0)) unread("it is not nondecreasing")
    jump <- which(diff(x) != 0)
    lo <- z[jump]
    hi <- z[jump + 1L]
    xl <- x[jump]
    xh <- x[jump + 1L]
    at <- numeric(0)
    level <- numeric(0)
    while (length(lo)) {
      mid <- (lo + hi) / 2
      done <- mid <= lo | mid >= hi
      at <- c(at, hi[done])
      level <- c(level, xh[done])
      keep <- !done
      lo <- lo[keep]
      hi <- hi[keep]
      xl <- xl[keep]
      xh <- xh[keep]
      mid <- mid[keep]
      if (!length(lo)) break
      xm <- x_at(mid)
      if (any(xm < xl | xm > xh)) unread("it is not nondecreasing")
      left <- xm == xl
      right <- xm == xh
      split <- !left & !right
      if (length(at) + length(lo) + sum(split) > 5000L) {
        stop(sprintf(paste0("%s has more than 5000 levels; its correlation ",
                            "cannot be mapped exactly."), .capitalize(label)),
             call. = FALSE)
      }
      one <- !split
      new_lo <- c(ifelse(left, mid, lo)[one], lo[split], mid[split])
      new_hi <- c(ifelse(right, mid, hi)[one], mid[split], hi[split])
      new_xl <- c(xl[one], xl[split], xm[split])
      new_xh <- c(xh[one], xm[split], xh[split])
      lo <- new_lo
      hi <- new_hi
      xl <- new_xl
      xh <- new_xh
    }
    o <- order(at)
    list(at = at[o], level = level[o])
  }

  bottom <- -37
  tops <- if (is.null(upper)) 8.2 else c(8.2, 12, 20, 37)
  inf_x <- suppressWarnings(tryCatch(lower(0), error = function(e) -Inf))
  sup_x <- suppressWarnings(tryCatch(lower(1), error = function(e) Inf))
  if (!is.numeric(inf_x) || length(inf_x) != 1L || is.na(inf_x)) inf_x <- -Inf
  if (!is.numeric(sup_x) || length(sup_x) != 1L || is.na(sup_x)) sup_x <- Inf
  first <- x_at(bottom)
  at <- numeric(0)
  level <- first
  from <- bottom
  for (top in tops) {
    more <- changes(from, top)
    at <- c(at, more$at)
    level <- c(level, more$level)
    from <- top
    n_level <- length(level)
    if (n_level == 1L) {
      if (top == tops[[length(tops)]] || sup_x <= level[[1L]]) {
        return(list(support = level, prob = 1, bound = 0))
      }
      next
    }
    # Masses: differences of pnorm() at the scores of the changes, each on
    # its own tail.
    cum_lo <- stats::pnorm(pmin(at, 0))
    cum_hi <- stats::pnorm(-pmax(at, 0))
    prob <- numeric(n_level)
    prob[1L] <- stats::pnorm(at[[1L]])
    prob[n_level] <- stats::pnorm(-at[[n_level - 1L]])
    for (k in seq_len(n_level - 2L) + 1L) {
      a <- at[[k - 1L]]
      b <- at[[k]]
      prob[k] <- if (b <= 0) {
        cum_lo[[k]] - cum_lo[[k - 1L]]
      } else if (a >= 0) {
        cum_hi[[k - 1L]] - cum_hi[[k]]
      } else {
        stats::pnorm(b) - stats::pnorm(a)
      }
    }
    held <- prob > 0
    support <- level[held]
    prob <- prob[held] / sum(prob[held])
    n_level <- length(support)
    if (n_level == 1L) return(list(support = support, prob = 1, bound = 0))
    bound <- .level_truncation_bounds(support, prob, scale, d, row,
                                      # Nothing lies above the largest value.
                                      t_top = if (sup_x <= support[[n_level]]) {
                                        0
                                      } else {
                                        stats::pnorm(-top)
                                      },
                                      t_bottom = stats::pnorm(bottom),
                                      inf_x = inf_x, sup_x = sup_x)
    pass <- which(bound <= tol & seq_len(n_level) >= 2L)
    if (length(pass)) {
      k <- pass[[1L]]
      keep <- seq_len(k)
      p <- prob[keep]
      p[[k]] <- sum(prob[k:n_level])
      return(list(support = support[keep], prob = p, bound = bound[[k]]))
    }
  }
  stop(sprintf(paste0("The tail of %s cannot be bounded on the %s scale: ",
                      "cutting it would move a correlation by more than %g. ",
                      "Give a margin with a bounded support, use the Spearman ",
                      "scale, or give a latent matrix with ",
                      "`cor_adjust = \"none\"`."), label, scale, tol),
       call. = FALSE)
}


#' Bounds on the error of a correlation from cutting a margin at each level
#'
#' See `.distr_levels()`. `bound[k]` is the bound when the levels above
#' level `k` are put on it.
#' @noRd
.level_truncation_bounds <- function(support, prob, scale, d, row, t_top,
                                     t_bottom, inf_x, sup_x) {
  n <- length(support)
  # Mass strictly above each level among those read; above the last level
  # read it is at most t_top.
  above <- c(rev(cumsum(rev(prob)))[-1L], 0)
  above_top <- t_top
  t <- above + c(rep(0, n - 1L), above_top)
  at_or_above <- prob + t
  vapply(seq_len(n), function(k) {
    p <- c(prob[seq_len(k - 1L)], sum(prob[k:n]))
    m <- .copula_margin_moments(support[seq_len(k)], p)
    if (!is.finite(m$sd_midrank) || m$sd_value <= 0) return(Inf)
    if (scale == "spearman") {
      upper <- sqrt(t[[k]] * at_or_above[[k]] * (t[[k]] + at_or_above[[k]])) /
        m$sd_midrank
      lower <- sqrt(t_bottom * prob[[1L]] * (t_bottom + prob[[1L]])) /
        m$sd_midrank
      return(upper + lower)
    }
    xk <- support[[k]]
    read <- if (k < n) sum((support[(k + 1L):n] - xk)^2 * prob[(k + 1L):n]) else 0
    tail <- .count_tail_moment(d, row, support[[n]], xk, t_top, sup_x)
    low <- if (is.finite(inf_x)) t_bottom * (support[[1L]] - inf_x)^2 else Inf
    2 * (sqrt(read + tail) + sqrt(low)) / m$sd_value
  }, numeric(1))
}


#' SD of the value and of the midrank of a discrete margin
#' @noRd
.copula_margin_moments <- function(support, prob) {
  if (length(support) < 2L) return(list(sd_value = 0, sd_midrank = NaN))
  mu <- sum(prob * support)
  lower <- cumsum(prob)[-length(prob)]
  upper <- rev(cumsum(rev(prob)))[-1L]
  not_p <- c(0, lower) + c(upper, 0)
  list(sd_value = sqrt(sum(prob * (support - mu)^2)),
       sd_midrank = sqrt(sum(prob * not_p * (1 + prob)) / 12))
}


#' Bound on the second moment of a margin's tail above the levels read
#'
#' `E[(X - x_K)^2 1{X > x_top}]`: `t_top (sup X - x_K)^2` for a bounded
#' support; for the Poisson, negative binomial and geometric quantile
#' functions of the stats package the ratio bound of `.distr_levels()`;
#' `Inf` otherwise.
#' @noRd
.count_tail_moment <- function(d, row, x_top, xk, t_top, sup_x) {
  if (is.finite(sup_x)) return(if (sup_x <= x_top) 0 else t_top * (sup_x - xk)^2)
  arg <- function(name) {
    if (is.null(d$args[[name]])) return(NULL)
    v <- tryCatch(eval_distr_arg(d$args[[name]], row, d$envir),
                  error = function(e) NULL)
    if (is.numeric(v) && length(v) == 1L && is.finite(v)) v else NULL
  }
  m <- x_top + 1
  pm <- NA_real_
  r <- NA_real_
  if (identical(d$qfun, stats::qpois)) {
    lambda <- arg("lambda")
    if (is.null(lambda)) return(Inf)
    pm <- stats::dpois(m, lambda)
    r <- lambda / (m + 1)
  } else if (identical(d$qfun, stats::qgeom)) {
    prob <- arg("prob")
    if (is.null(prob)) return(Inf)
    pm <- stats::dgeom(m, prob)
    r <- 1 - prob
  } else if (identical(d$qfun, stats::qnbinom)) {
    size <- arg("size")
    prob <- arg("prob")
    mu <- arg("mu")
    if (is.null(size)) return(Inf)
    if (is.null(prob)) {
      if (is.null(mu)) return(Inf)
      prob <- size / (size + mu)
    }
    pm <- stats::dnbinom(m, size, prob)
    r <- max((m + size) / (m + 1), 1) * (1 - prob)
  } else {
    return(Inf)
  }
  if (!is.finite(pm) || !is.finite(r) || r >= 1) return(Inf)
  c0 <- m - xk
  pm * (c0^2 / (1 - r) + 2 * c0 * r / (1 - r)^2 + r * (1 + r) / (1 - r)^3)
}


#' Copula margin of one covariate, from a `distr()`
#'
#' @param d The `distr()`.
#' @param row The data its arguments are evaluated in.
#' @param discrete Whether the covariate's declared margin is binary or
#'   discrete.
#' @param scale The scale of the correlation.
#' @param label The margin named for messages.
#' @return A margin of `.copula_margin()`, or `NULL` for a discrete margin
#'   with one level.
#' @noRd
.distr_copula_margin <- function(d, row, discrete, scale, label) {
  if (!discrete) {
    return(.copula_margin(continuous = TRUE,
                          gaussian = identical(d$qfun_name, "qnorm")))
  }
  lv <- .distr_levels(d, row, scale, label = label)
  if (length(lv$support) < 2L) return(NULL)
  .copula_margin(lv$support, lv$prob)
}


#' Text of a margin, for messages
#' @noRd
.margin_text <- function(m) {
  if (is.null(m)) return("constant")
  if (m$type == "continuous") {
    return(if (isTRUE(m$gaussian)) "Gaussian" else "continuous")
  }
  if (length(m$support) <= 6L) {
    sprintf("levels %s with masses %s",
            paste(format(m$support, digits = 6L), collapse = ", "),
            paste(format(m$prob, digits = 4L), collapse = ", "))
  } else {
    sprintf("%d levels from %s to %s", length(m$support),
            format(m$support[[1L]], digits = 6L),
            format(m$support[[length(m$support)]], digits = 6L))
  }
}


#' Source margins of a supplied matrix from `cor_margins`
#'
#' @param cor_margins A named list of `distr()` calls of constants, or
#'   `NULL`.
#' @param cor The supplied covariate-scale matrix, in covariate order.
#' @param discrete,gaussian Logical by covariate: declared binary or
#'   discrete; declared normal.
#' @param where The study named for messages (`""` for two-treatment data).
#' @return A list named by covariate, `NULL` for a covariate without one.
#' @noRd
.cor_source_margins <- function(cor_margins, cor, covs, discrete, gaussian,
                                scale, where) {
  off <- cor
  diag(off) <- 0
  needed <- discrete & apply(off != 0, 1L, any)
  given <- names(cor_margins %||% list())
  missing <- covs[needed & !covs %in% given]
  if (length(missing)) {
    one <- length(missing) == 1L
    stop(sprintf(paste0(
      "The supplied correlation%s involves %s, whose declared %s binary or ",
      "discrete, so it is mapped to the Gaussian copula at the margins of ",
      "the population in which it was observed. Give %s in `cor_margins` (a ",
      "named list of distr() calls of constants, such as ",
      "`list(%s = distr(qbern, prob = 0.3))`); or give a latent matrix with ",
      "`cor_adjust = \"none\"`; or use `cor_mapping = \"legacy\"` for the ",
      "maps of earlier versions."
    ), where, .name_list(missing),
    if (one) "margin is" else "margins are", if (one) "it" else "them",
    missing[[1L]]), call. = FALSE)
  }
  out <- stats::setNames(vector("list", length(covs)), covs)
  for (cov in intersect(given, covs)) {
    d <- cor_margins[[cov]]
    label <- sprintf("`cor_margins$%s`", cov)
    j <- match(cov, covs)
    type <- tryCatch(
      get_distribution_type(d, data = list()),
      error = function(e) {
        stop(sprintf(paste0("%s must be a distr() call of constants, the ",
                            "margin of the population in which `cor` was ",
                            "observed: %s"), label, conditionMessage(e)),
             call. = FALSE)
      }
    )
    if (discrete[[j]]) {
      if (type == "continuous") {
        stop(sprintf(paste0("%s is continuous, but the declared margin of ",
                            "`%s` is binary or discrete; give its margin in ",
                            "the source population as a discrete distr()."),
                     label, cov), call. = FALSE)
      }
      m <- tryCatch(.distr_copula_margin(d, list(), TRUE, scale, label),
                    error = function(e) {
                      stop(sprintf("%s must be a distr() call of constants: %s",
                                   label, conditionMessage(e)), call. = FALSE)
                    })
      if (is.null(m) && needed[[j]]) {
        stop(sprintf(paste0("%s has one level, so `%s` has no correlation in ",
                            "the source population, but the supplied ",
                            "correlation gives it one."), label, cov),
             call. = FALSE)
      }
      out[cov] <- list(m)
    } else if (scale == "pearson") {
      if (!identical(d$qfun_name, "qnorm")) {
        stop(sprintf(paste0("%s must be Gaussian (qnorm): a Pearson ",
                            "correlation of the continuous covariate `%s` is ",
                            "mapped exactly only for a Gaussian margin."),
                     label, cov), call. = FALSE)
      }
      out[cov] <- list(.copula_margin(continuous = TRUE, gaussian = TRUE))
    }
  }
  out
}


#' Check `cor_margins` and split it by study
#'
#' @param cor_margins `NULL`, a named list of `distr()` calls, or (data with
#'   more treatments, studies or sources, `cor` a list named by study) a list
#'   of such lists named by aggregate study.
#' @param cor_studies The studies `cor` gives a matrix for.
#' @return A list named by study (`studies`), each a list of `distr()` or
#'   `NULL`.
#' @noRd
.check_cor_margins <- function(cor_margins, covs, studies, cor_studies,
                               by_study_allowed) {
  out <- stats::setNames(vector("list", length(studies)), studies)
  if (is.null(cor_margins)) return(out)
  flat_ok <- function(x) {
    is.list(x) && length(x) && !is.null(names(x)) && all(nzchar(names(x))) &&
      !anyDuplicated(names(x)) &&
      all(vapply(x, inherits, logical(1), "mlumr_distr"))
  }
  if (!length(cor_studies)) {
    stop("`cor_margins` describes a supplied `cor`; with `cor = NULL` the ",
         "source margins are those of the patient-level data.", call. = FALSE)
  }
  check_names <- function(x, what) {
    unknown <- setdiff(names(x), covs)
    if (length(unknown)) {
      stop(sprintf("%s names unknown covariates: %s.", what,
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
  }
  if (flat_ok(cor_margins)) {
    check_names(cor_margins, "`cor_margins`")
    for (s in cor_studies) out[[s]] <- cor_margins
    return(out)
  }
  by_study <- is.list(cor_margins) && length(cor_margins) &&
    !is.null(names(cor_margins)) && all(nzchar(names(cor_margins))) &&
    !anyDuplicated(names(cor_margins)) &&
    all(vapply(cor_margins, flat_ok, logical(1)))
  if (!by_study || !by_study_allowed) {
    stop(paste0(
      "`cor_margins` must be a named list of distr() calls of constants, one ",
      "per covariate", if (by_study_allowed) {
        ", or, where `cor` is a list named by aggregate study, a list of such lists named by study"
      }, "."
    ), call. = FALSE)
  }
  unknown <- setdiff(names(cor_margins), cor_studies)
  if (length(unknown)) {
    stop(sprintf(paste0("`cor_margins` names studies that `cor` gives no ",
                        "matrix for: %s."), paste(unknown, collapse = ", ")),
         call. = FALSE)
  }
  for (s in names(cor_margins)) {
    check_names(cor_margins[[s]], sprintf("`cor_margins$%s`", s))
    out[[s]] <- cor_margins[[s]]
  }
  out
}


# Inversion -------------------------------------------------------------------

#' Invert one covariate-scale correlation at two margins
#'
#' Both continuous: the closed forms of the present maps,
#' `2 sin(pi r / 6)` (Spearman) and `r` (Pearson). Otherwise
#' `.copula_cor_inverse()`, read by status: `interior` is used;
#' `ill_conditioned` is used at the midpoint of its bracket when the half
#' width is at most 1e-6, and otherwise taken as the bound it approaches;
#' `lower`, `upper` and `infeasible` are returned as such.
#' @return A list: `rho` (`NA` unless `ok`), `status` (`"ok"`, `"lower"`,
#'   `"upper"` or `"infeasible"`) and `interval`.
#' @noRd
.invert_pair <- function(target, m1, m2, scale) {
  if (m1$type == "continuous" && m2$type == "continuous") {
    rho <- if (scale == "spearman") 2 * sin(pi * target / 6) else target
    return(list(rho = rho, status = "ok", interval = c(-1, 1)))
  }
  inv <- .copula_cor_inverse(target, m1, m2, scale)
  status <- inv$status
  if (status == "interior") {
    return(list(rho = inv$rho, status = "ok", interval = inv$interval))
  }
  if (status == "ill_conditioned") {
    half <- diff(inv$bracket) / 2
    if (is.finite(half) && half <= 1e-6) {
      return(list(rho = mean(inv$bracket), status = "ok",
                  interval = inv$interval))
    }
    status <- if (target > 0) "upper" else "lower"
  }
  list(rho = NA_real_, status = status, interval = inv$interval)
}


#' Correlation of a joint table on a scale
#'
#' The Pearson correlation of the support values, or of the midranks
#' `F(x-) + P(X = x) / 2`, under the cell probabilities `p`.
#' @noRd
.table_cor <- function(p, sx, sy, scale) {
  px <- rowSums(p)
  py <- colSums(p)
  score <- function(s, q) {
    if (scale == "pearson") s else cumsum(q) - q / 2
  }
  u <- score(sx, px)
  v <- score(sy, py)
  u <- u - sum(px * u)
  v <- v - sum(py * v)
  sum(p * outer(u, v)) / sqrt(sum(px * u^2) * sum(py * v^2))
}


#' A table as text, for messages
#' @noRd
.table_text <- function(tab, a, b) {
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    paste(format(tab[i, ], trim = TRUE), collapse = ", ")
  }, character(1))
  sprintf("counts by `%s` (rows %s) and `%s` (columns %s): [%s]", a,
          paste(rownames(tab), collapse = ", "), b,
          paste(colnames(tab), collapse = ", "), paste(rows, collapse = "; "))
}


# Correlation estimated from the patient-level data ---------------------------

#' The populations a correlation is estimated in from the patient-level data
#'
#' The pooled patient-level rows of two-treatment data, or each patient-level
#' study of data with more treatments, studies or sources; in each, the rows
#' complete in every covariate, the rows `stats::cor(use = "complete.obs")`
#' reads.
#' @return A list of sources: `label` (for messages), `study` (`NA` for the
#'   pooled rows), `n` (complete rows) and `x` (those rows).
#' @noRd
.ipd_cor_sources <- function(ipd, covs, within_study) {
  groups <- if (within_study) {
    split(ipd[, covs, drop = FALSE], ipd[[".study"]])
  } else {
    list(ipd[, covs, drop = FALSE])
  }
  lapply(seq_along(groups), function(k) {
    x <- groups[[k]]
    x <- x[stats::complete.cases(x), , drop = FALSE]
    study <- if (within_study) names(groups)[[k]] else NA_character_
    list(label = if (within_study) {
      sprintf("patient-level study %s", study)
    } else {
      "the patient-level data"
    }, study = study, n = nrow(x), x = x)
  })
}


#' Latent correlation estimated from the patient-level data
#'
#' In each source, the sample correlation of each pair on `scale`
#' (`stats::cor()`), inverted at the source margins: the observed values and
#' their relative frequencies for a covariate declared binary or discrete,
#' and a continuous margin otherwise (Gaussian when declared normal). A
#' source in which a covariate of a pair is constant is left out for that
#' pair, with a message. The latent correlations of a pair are averaged over
#' the sources that estimate it, weighted by their complete rows. An estimate
#' at a bound is an error; under `cor_repair = "regularize"` a pair of two
#' discrete covariates is estimated again from its table with one half added
#' to every cell.
#' @return A list: `latent` (pooled, before the positive-definite step),
#'   `unrepaired` (the same with each pair estimated at a bound at that
#'   bound), `cor` (the covariate-scale correlations averaged in the same
#'   way), `repairs` and `source` (the record of `.exact_source_record()`).
#' @noRd
.ipd_latent <- function(sources, covs, discrete, gaussian, scale, cor_repair,
                        verbose) {
  k <- length(covs)
  per <- lapply(sources, function(src) {
    x <- src$x
    r <- suppressWarnings(tryCatch(
      stats::cor(x, method = scale),
      error = function(e) matrix(NA_real_, k, k, dimnames = list(covs, covs))
    ))
    margins <- lapply(seq_len(k), function(j) {
      v <- x[[covs[[j]]]]
      lv <- sort(unique(v))
      if (length(lv) < 2L) return(NULL)
      if (!discrete[[j]]) {
        return(.copula_margin(continuous = TRUE, gaussian = gaussian[[j]]))
      }
      counts <- tabulate(match(v, lv), length(lv))
      .copula_margin(lv, counts / sum(counts))
    })
    names(margins) <- covs
    list(label = src$label, study = src$study, n = src$n, cor = r,
         margins = margins, latent = matrix(NA_real_, k, k, dimnames = list(covs, covs)),
         override = list(), x = x)
  })
  single <- length(sources) == 1L && is.na(sources[[1L]]$study)
  latent <- unrepaired <- cov_scale <- diag(k)
  dimnames(latent) <- dimnames(unrepaired) <- dimnames(cov_scale) <-
    list(covs, covs)
  repairs <- list()
  for (i in seq_len(k - 1L)) {
    for (j in (i + 1L):k) {
      a <- covs[[i]]
      b <- covs[[j]]
      # Two continuous margins: the closed form does not depend on the
      # margins, so the correlations are averaged on the covariate scale and
      # mapped once, as in earlier versions.
      both_continuous <- !discrete[[i]] && !discrete[[j]]
      val <- raw <- obs <- w <- numeric(0)
      for (s in seq_along(per)) {
        src <- per[[s]]
        mi <- src$margins[[a]]
        mj <- src$margins[[b]]
        if (is.null(mi) || is.null(mj)) {
          constant <- c(a, b)[c(is.null(mi), is.null(mj))]
          if (length(per) > 1L) {
            mlumr_message(sprintf(paste0(
              "%s is left out of the correlation of `%s` and `%s`: %s %s ",
              "constant in its complete rows. It still informs its other pairs."
            ), .capitalize(src$label), a, b,
            .name_list(constant),
            if (length(constant) > 1L) "are" else "is"), verbose = verbose)
          }
          next
        }
        target <- src$cor[a, b]
        if (both_continuous) {
          obs <- c(obs, target)
          w <- c(w, src$n)
          next
        }
        inv <- .invert_pair(target, mi, mj, scale)
        estimate <- inv$rho
        endpoint <- inv$rho
        if (inv$status != "ok") {
          endpoint <- if (inv$status == "lower" ||
                            (inv$status == "infeasible" && target < 0)) -1 else 1
          both_discrete <- mi$type == "discrete" && mj$type == "discrete"
          tab <- table(factor(src$x[[a]], levels = mi$support),
                       factor(src$x[[b]], levels = mj$support))
          if (cor_repair == "regularize" && both_discrete) {
            fix <- .half_count_estimate(tab, mi$support, mj$support, scale)
            if (fix$status != "ok") {
              stop(sprintf(paste0(
                "The correlation of `%s` and `%s` in %s stays at a bound of ",
                "its attainable interval even with one half added to every ",
                "cell (%s). Give the correlation in `cor` with `cor_margins`, ",
                "or a latent matrix with `cor_adjust = \"none\"`."
              ), a, b, src$label, .table_text(tab, a, b)), call. = FALSE)
            }
            estimate <- fix$rho
            per[[s]]$override[[paste(a, b, sep = "\r")]] <- fix[c("margins", "target")]
            record <- list(type = "half_counts", source = src$label, pair = c(a, b),
                           table = tab, endpoint = endpoint, estimate = estimate)
            repairs[[length(repairs) + 1L]] <- record
            warning(structure(
              class = c("mlumr_copula_repair", "warning", "condition"),
              list(message = sprintf(paste0(
                "The correlation of `%s` and `%s` in %s places their copula ",
                "correlation at %d, where it is not identified (%s). Under ",
                "`cor_repair = \"regularize\"` it is estimated again from the ",
                "table with one half added to every cell: %.4g. That estimate ",
                "rests on the prior that the half counts express, not on ",
                "these data."
              ), a, b, src$label, as.integer(endpoint), .table_text(tab, a, b),
              estimate), call = NULL)
            ))
          } else {
            .refuse_ipd_bound(a, b, src$label, inv, tab, both_discrete, target,
                              .exclusive_indicators(sources, a, b))
          }
        }
        per[[s]]$latent[a, b] <- per[[s]]$latent[b, a] <- estimate
        val <- c(val, estimate)
        raw <- c(raw, endpoint)
        obs <- c(obs, target)
        w <- c(w, src$n)
      }
      if (!length(w)) {
        stop(sprintf(paste0(
          "The correlation of `%s` and `%s` cannot be estimated from the ",
          "patient-level data: in every source one of them is constant. Give ",
          "it in `cor`, with `cor_margins`, or give a latent matrix with ",
          "`cor_adjust = \"none\"`."
        ), a, b), call. = FALSE)
      }
      cov_scale[a, b] <- cov_scale[b, a] <- .pool_pair(obs, w, single)
      if (both_continuous) {
        cont <- .copula_margin(continuous = TRUE, gaussian = TRUE)
        mapped <- .invert_pair(cov_scale[a, b], cont, cont, scale)$rho
        latent[a, b] <- latent[b, a] <- mapped
        unrepaired[a, b] <- unrepaired[b, a] <- mapped
        for (s in seq_along(per)) {
          if (!is.null(per[[s]]$margins[[a]]) && !is.null(per[[s]]$margins[[b]])) {
            per[[s]]$latent[a, b] <- per[[s]]$latent[b, a] <-
              .invert_pair(per[[s]]$cor[a, b], cont, cont, scale)$rho
          }
        }
      } else {
        latent[a, b] <- latent[b, a] <- .pool_pair(val, w, single)
        unrepaired[a, b] <- unrepaired[b, a] <- .pool_pair(raw, w, single)
      }
    }
  }
  studies <- lapply(per, function(src) {
    src$x <- NULL
    src
  })
  list(latent = latent, unrepaired = unrepaired, cor = cov_scale,
       repairs = repairs,
       source = list(type = "ipd", scale = scale, pooled = single,
                     studies = studies))
}


#' Weighted average of a pair's correlations over its sources
#'
#' `Reduce()` in source order, the arithmetic of the average of
#' within-study correlations of earlier versions; the one source of the
#' pooled patient-level rows of two-treatment data is used as it is.
#' @noRd
.pool_pair <- function(v, w, single) {
  if (single) v else Reduce(`+`, v * w) / sum(w)
}


#' First letter in capitals
#' @noRd
.capitalize <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))


#' Whether two covariates look like indicators of one categorical variable
#'
#' Both 0 or 1 in every source, never 1 together, and both 0 in some row: two
#' indicators that leave no row at 0 are one binary covariate.
#' @noRd
.exclusive_indicators <- function(sources, a, b) {
  x <- unlist(lapply(sources, function(src) src$x[[a]]))
  y <- unlist(lapply(sources, function(src) src$x[[b]]))
  all(c(x, y) %in% 0:1) && !any(x == 1 & y == 1) && any(x == 0 & y == 0)
}


#' Refuse an estimate from the patient-level data at a bound
#' @param exclusive `.exclusive_indicators()`: name categorical() first.
#' @noRd
.refuse_ipd_bound <- function(a, b, label, inv, tab, both_discrete, target,
                              exclusive) {
  at <- if (inv$status == "lower" ||
              (inv$status == "infeasible" && target < 0)) -1 else 1
  stop(sprintf(paste0(
    "The correlation of `%s` and `%s` in %s (%.4g) places their copula ",
    "correlation at %d or indistinguishably near it (attainable interval ",
    "[%.4g, %.4g]), where it is not identified%s. Remedies: %s%sgive the ",
    "correlation in `cor` with `cor_margins`, or a latent matrix with ",
    "`cor_adjust = \"none\"`; or use `cor_mapping = \"legacy\"` for the maps ",
    "of earlier versions."
  ), a, b, label, target, as.integer(at), inv$interval[[1L]],
  inv$interval[[2L]],
  if (both_discrete) paste0(": ", .table_text(tab, a, b)) else "",
  if (exclusive) {
    sprintf(paste0("the two are never 1 together; if they are indicators of ",
                   "one categorical variable, declare them as one with ",
                   "categorical(), listing `%s`, `%s` and any other ",
                   "indicators of it; otherwise, "), a, b)
  } else {
    ""
  },
  if (both_discrete) {
    paste0("`cor_repair = \"regularize\"` estimates it from the table with ",
           "one half added to every cell; ")
  } else {
    ""
  }), call. = FALSE)
}


#' Estimate of a table of two discrete covariates with half counts
#'
#' One half added to every cell (the posterior mean of the cell
#' probabilities under the Jeffreys prior); the margins and the correlation
#' are those of that table.
#' @return A list: `rho`, `status`, `margins` and `target`.
#' @noRd
.half_count_estimate <- function(tab, sx, sy, scale) {
  p <- (unclass(tab) + 0.5) / (sum(tab) + 0.5 * length(tab))
  mx <- .copula_margin(sx, rowSums(p) / sum(p))
  my <- .copula_margin(sy, colSums(p) / sum(p))
  target <- .table_cor(p, sx, sy, scale)
  inv <- .invert_pair(target, mx, my, scale)
  list(rho = inv$rho, status = inv$status, margins = list(mx, my),
       target = target)
}


# Supplied correlation --------------------------------------------------------

#' Latent correlation of a supplied covariate-scale matrix
#'
#' Each pair inverted at the source margins (`.cor_source_margins()`); a
#' zero stays zero. A target at a bound or outside the attainable interval
#' is an error.
#' @noRd
.user_latent <- function(cor, margins, covs, discrete, gaussian, scale, where) {
  k <- length(covs)
  latent <- diag(k)
  dimnames(latent) <- list(covs, covs)
  for (i in seq_len(k - 1L)) {
    for (j in (i + 1L):k) {
      target <- cor[i, j]
      if (target == 0) next
      m <- lapply(c(i, j), function(h) {
        margins[[covs[[h]]]] %||%
          .copula_margin(continuous = TRUE, gaussian = gaussian[[h]])
      })
      inv <- .invert_pair(target, m[[1L]], m[[2L]], scale)
      if (inv$status != "ok") {
        .refuse_supplied_target(covs[[i]], covs[[j]], target, inv, m, where)
      }
      latent[i, j] <- latent[j, i] <- inv$rho
    }
  }
  latent
}


#' Refuse a supplied target at a bound or outside the attainable interval
#' @noRd
.refuse_supplied_target <- function(a, b, target, inv, m, where) {
  interval <- sprintf("[%.4g, %.4g]", inv$interval[[1L]], inv$interval[[2L]])
  if (inv$status == "infeasible") {
    stop(sprintf(paste0(
      "The correlation of `%s` and `%s`%s, %.4g, lies outside the interval %s ",
      "that their source margins allow (`%s`: %s; `%s`: %s): no Gaussian ",
      "copula gives it. Check the matrix and `cor_margins`."
    ), a, b, where, target, interval, a, .margin_text(m[[1L]]), b,
    .margin_text(m[[2L]])), call. = FALSE)
  }
  stop(sprintf(paste0(
    "The correlation of `%s` and `%s`%s, %.4g, is at or indistinguishably ",
    "near a bound of the interval %s that their source margins allow, where ",
    "the copula correlation is %d and not identified. Give a correlation ",
    "inside the interval, or a latent matrix with `cor_adjust = \"none\"`."
  ), a, b, where, target, interval,
  if (inv$status == "lower") -1L else 1L), call. = FALSE)
}


# The latent matrix -----------------------------------------------------------

#' Make the latent matrix positive definite, or refuse it
#'
#' The tolerance is that of `.ensure_positive_definite_cor()`. Under
#' `cor_repair = "none"` a matrix that is not positive definite is an error;
#' under `"regularize"` it is replaced by the nearest correlation matrix
#' (`Matrix::nearPD()`), with a warning and a record.
#' @return A list: `copula_cor` and `repairs`.
#' @noRd
.copula_positive_definite <- function(latent, cor_repair, where) {
  eigen_tol <- .Machine$double.eps * max(dim(latent)) * 100
  least <- min(eigen(latent, symmetric = TRUE, only.values = TRUE)$values)
  if (least > eigen_tol) return(list(copula_cor = latent, repairs = list()))
  if (cor_repair != "regularize") {
    stop(sprintf(paste0(
      "The Gaussian-copula correlation matrix%s is not positive definite ",
      "(least eigenvalue %.3g): the pairwise correlations are not those of ",
      "one Gaussian copula. Give correlations that one copula can hold, a ",
      "latent matrix with `cor_adjust = \"none\"`, or ",
      "`cor_repair = \"regularize\"` for the nearest correlation matrix."
    ), where, least), call. = FALSE)
  }
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Package 'Matrix' is required to repair a correlation matrix that ",
         "is not positive definite.", call. = FALSE)
  }
  repaired <- as.matrix(Matrix::nearPD(latent, corr = TRUE)$mat)
  dimnames(repaired) <- dimnames(latent)
  record <- .nearest_pd_record(latent, repaired)
  if (record$least_eigenvalue_after <= eigen_tol) {
    stop(sprintf(paste0("Could not produce a positive-definite copula ",
                        "correlation matrix%s from the nearest correlation ",
                        "matrix."), where), call. = FALSE)
  }
  warning(structure(
    class = c("mlumr_copula_repair", "warning", "condition"),
    list(message = sprintf(paste0(
      "The Gaussian-copula correlation matrix%s is not positive definite ",
      "(least eigenvalue %.3g). Under `cor_repair = \"regularize\"` it is ",
      "replaced by the nearest correlation matrix (least eigenvalue %.3g; ",
      "largest change of an entry %.3g)."
    ), where, record$least_eigenvalue_before, record$least_eigenvalue_after,
    record$largest_change), call = NULL)
  ))
  list(copula_cor = repaired, repairs = list(record))
}


#' Refuse a Pearson correlation of a continuous covariate that is not normal
#' @noRd
.refuse_pearson_non_gaussian <- function(cor, ds, dtypes, cov_names) {
  non_gaussian <- dtypes == "continuous" &
    vapply(ds, function(d) !identical(d$qfun_name, "qnorm"), logical(1))
  off_diagonal <- cor
  diag(off_diagonal) <- 0
  affected <- non_gaussian &
    apply(abs(off_diagonal) > sqrt(.Machine$double.eps), 1, any)
  if (any(affected)) {
    stop("`cor_adjust = \"pearson\"` cannot be used with non-Gaussian ",
         "continuous margins: a covariate-scale Pearson correlation is ",
         "not the Gaussian-copula correlation for ",
         paste(cov_names[affected], collapse = ", "), ". Supply a ",
         "Spearman correlation matrix with `cor_adjust = \"spearman\"`, ",
         "use Gaussian margins for an observed Pearson matrix, or supply ",
         "a latent Gaussian-copula matrix with `cor_adjust = \"none\"`.",
         call. = FALSE)
  }
  invisible(TRUE)
}


#' The exact copula correlation of one aggregate study
#'
#' @param cor The supplied covariate-scale matrix (validated, in covariate
#'   order), or `NULL` for the patient-level estimate.
#' @param cor_adjust As given, or `NULL`.
#' @param cor_margins The study's `cor_margins`, or `NULL`.
#' @param ds The study's `distr()` calls, in covariate order.
#' @param type_rows The rows its distribution types are read from.
#' @param sources From `.ipd_cor_sources()`, for `cor = NULL`.
#' @param cache An environment holding patient-level estimates by the
#'   declared types they depend on, or `NULL`.
#' @param where The study named for messages (`""` for two-treatment data).
#' @return A list: `cor`, `copula_cor`, `cor_adjust`, `unrepaired`,
#'   `repairs` and `source`.
#' @noRd
.exact_copula <- function(cor, cor_adjust, cor_margins, cor_repair, ds, covs,
                          type_rows, sources = NULL, cache = NULL, where = "",
                          verbose = TRUE) {
  dtypes <- do.call(get_distribution_type, c(ds, list(data = type_rows)))
  discrete <- unname(dtypes != "continuous")
  gaussian <- unname(vapply(ds, function(d) identical(d$qfun_name, "qnorm"),
                            logical(1)))
  if (is.null(cor)) {
    if (identical(cor_adjust, "none")) {
      stop("`cor_adjust = \"none\"` declares a latent Gaussian-copula matrix ",
           "given in `cor`; with `cor = NULL` the correlation is estimated ",
           "from the patient-level data, which give no latent matrix. Omit ",
           "`cor_adjust`, or give a latent matrix in `cor`.", call. = FALSE)
    }
    scale <- cor_adjust %||% "spearman"
    if (scale == "pearson") {
      # Refused before anything is inverted, on the largest correlation of
      # each pair over the sources.
      largest <- Reduce(pmax, lapply(sources, function(src) {
        r <- suppressWarnings(tryCatch(stats::cor(src$x), error = function(e) NA))
        r <- abs(matrix(r, length(covs), length(covs)))
        r[is.na(r)] <- 0
        r
      }))
      .refuse_pearson_non_gaussian(largest, ds, dtypes, covs)
    }
    key <- paste(scale, paste(discrete, gaussian, collapse = ","))
    est <- if (!is.null(cache)) cache[[key]]
    if (is.null(est)) {
      est <- .ipd_latent(sources, covs, discrete, gaussian, scale, cor_repair,
                         verbose)
      if (!is.null(cache)) cache[[key]] <- est
    }
    cov_scale <- est$cor
    latent <- est$latent
    unrepaired <- est$unrepaired
    repairs <- est$repairs
    source <- est$source
  } else {
    scale <- cor_adjust %||% "pearson"
    cov_scale <- cor
    if (scale == "none") {
      latent <- unrepaired <- cor
      repairs <- list()
      source <- list(type = "latent", scale = "none")
    } else {
      if (scale == "pearson") .refuse_pearson_non_gaussian(cor, ds, dtypes, covs)
      margins <- .cor_source_margins(cor_margins, cor, covs, discrete,
                                     gaussian, scale, where)
      latent <- .user_latent(cor, margins, covs, discrete, gaussian, scale,
                             where)
      unrepaired <- latent
      repairs <- list()
      source <- list(type = "user", scale = scale,
                     studies = list(list(label = "cor_margins", n = 1,
                                         margins = margins, cor = cor,
                                         latent = latent, override = list())))
    }
  }
  pd <- .copula_positive_definite(latent, cor_repair, where)
  list(cor = cov_scale, copula_cor = pd$copula_cor, cor_adjust = scale,
       unrepaired = unrepaired, repairs = c(repairs, pd$repairs),
       source = source)
}


#' The exact copula correlation of a scenario matrix
#'
#' A covariate-scale matrix mapped at the study's stored source margins
#' under its stored scale: with several patient-level studies each pair is
#' inverted at each study's margins and the latent values averaged with the
#' stored weights over the studies that estimated it. A matrix carrying a
#' `cor_scale` attribute `s` (a scaled scenario of
#' integration_sensitivity()) stands for each source's own correlations
#' times `s`, so `s = 1` returns the stored latent matrix. A target at a
#' bound or outside the attainable interval is an error; a matrix that is
#' not positive definite is repaired only when the study was integrated with
#' `cor_repair = "regularize"`.
#' @return A list: `copula_cor`, `unrepaired`, `repairs`.
#' @noRd
.exact_scenario_copula <- function(cor, cor_scale, st, covs, type_rows) {
  src <- st$source
  repair <- st$cor_repair %||% "none"
  if (is.null(src) || identical(src$scale, "none") ||
        src$type %in% c("latent", "identity")) {
    pd <- .copula_positive_definite(cor, repair, "")
    return(list(copula_cor = pd$copula_cor, unrepaired = cor,
                repairs = pd$repairs))
  }
  scale <- src$scale
  dtypes <- do.call(get_distribution_type, c(st$ds, list(data = type_rows)))
  gaussian <- unname(vapply(st$ds, function(d) identical(d$qfun_name, "qnorm"),
                            logical(1)))
  if (scale == "pearson") .refuse_pearson_non_gaussian(cor, st$ds, dtypes, covs)
  k <- length(covs)
  latent <- diag(k)
  dimnames(latent) <- list(covs, covs)
  for (i in seq_len(k - 1L)) {
    for (j in (i + 1L):k) {
      a <- covs[[i]]
      b <- covs[[j]]
      both_continuous <- dtypes[[i]] == "continuous" && dtypes[[j]] == "continuous"
      val <- obs <- w <- numeric(0)
      for (s in src$studies) {
        key <- paste(a, b, sep = "\r")
        over <- s$override[[key]]
        m <- if (!is.null(over)) {
          over$margins
        } else {
          lapply(c(i, j), function(h) {
            mh <- s$margins[[covs[[h]]]]
            if (is.null(mh) && src$type == "user" && dtypes[[h]] == "continuous") {
              mh <- .copula_margin(continuous = TRUE, gaussian = gaussian[[h]])
            }
            mh
          })
        }
        target <- if (is.null(cor_scale)) {
          cor[a, b]
        } else {
          cor_scale * (if (!is.null(over)) over$target else s$cor[a, b])
        }
        if (src$type == "ipd" && (is.null(m[[1L]]) || is.null(m[[2L]]))) next
        if (both_continuous) {
          obs <- c(obs, target)
          w <- c(w, s$n)
          next
        }
        if (target == 0) {
          val <- c(val, 0)
          w <- c(w, s$n)
          next
        }
        if (is.null(m[[1L]]) || is.null(m[[2L]])) {
          none <- c(a, b)[c(is.null(m[[1L]]), is.null(m[[2L]]))]
          stop(sprintf(paste0(
            "The correlation of `%s` and `%s` needs the source margin of %s, ",
            "which add_integration() was not given in `cor_margins`."
          ), a, b, paste(sprintf("`%s`", none), collapse = " and ")),
          call. = FALSE)
        }
        inv <- .invert_pair(target, m[[1L]], m[[2L]], scale)
        if (inv$status != "ok") {
          .refuse_supplied_target(a, b, target, inv, m,
                                  if (src$type == "ipd") {
                                    sprintf(" at the margins of %s", s$label)
                                  } else {
                                    ""
                                  })
        }
        val <- c(val, inv$rho)
        w <- c(w, s$n)
      }
      if (!length(w)) next
      single <- !isFALSE(src$pooled) && length(src$studies) == 1L
      latent[a, b] <- latent[b, a] <- if (both_continuous) {
        cont <- .copula_margin(continuous = TRUE, gaussian = TRUE)
        .invert_pair(.pool_pair(obs, w, single), cont, cont, scale)$rho
      } else {
        .pool_pair(val, w, single)
      }
    }
  }
  pd <- .copula_positive_definite(latent, repair, "")
  list(copula_cor = pd$copula_cor, unrepaired = latent, repairs = pd$repairs)
}


# Implied correlation of a row ------------------------------------------------

#' Covariate-scale correlation a latent value implies at two margins
#'
#' `NA` when a margin is missing (degenerate or unreadable) or the pair has
#' no exact map on `scale` (Pearson with a continuous margin that is not
#' Gaussian); zero for a latent zero.
#' @noRd
.implied_pair <- function(rho, m1, m2, scale) {
  if (is.na(rho) || is.null(m1) || is.null(m2)) return(NA_real_)
  if (rho == 0) return(0)
  if (m1$type == "continuous" && m2$type == "continuous") {
    if (scale == "spearman") return(6 / pi * asin(rho / 2))
    if (isTRUE(m1$gaussian) && isTRUE(m2$gaussian)) return(rho)
    return(NA_real_)
  }
  tryCatch(.copula_cor_forward(rho, m1, m2, scale)$value,
           error = function(e) NA_real_)
}


#' Covariate-scale target of each drawn row under the exact maps
#'
#' For each aggregate row whose points are drawn from the copula, the
#' correlation of each pair that the latent matrix implies at the row's
#' margins: `.copula_cor_forward()`, or the closed forms for two continuous
#' margins. The margins are read from the row's `distr()` calls as
#' `add_integration()` reads them (`.distr_levels()` for a discrete margin).
#' A latent zero implies zero. A row given as strata holds patients, not
#' copula draws, and a row of a subgroup table is drawn given its condition;
#' neither has an implied target (`drawn` is `FALSE` for them). A pair whose
#' margin cannot be read, or that has no exact map on `scale`, has no target
#' and is listed with the reason; a pair with a degenerate margin has none
#' either, and is left to the check's own count of such pairs.
#' @return A list: `implied`, an array of row by covariate by covariate with
#'   attribute `drawn`, and `unresolved`, a data frame of `agd_row`, `pair`
#'   and `reason`.
#' @noRd
.exact_row_targets <- function(latent, ds, dtypes, agd, scale, strata_rows,
                               conditional_rows) {
  covs <- colnames(latent) %||% names(ds)
  ds <- ds[covs]
  n_row <- nrow(agd)
  k <- length(covs)
  implied <- array(NA_real_, c(n_row, k, k))
  drawn <- !seq_len(n_row) %in% c(strata_rows, conditional_rows)
  unresolved <- list()
  for (r in which(drawn)) {
    row <- agd[r, , drop = FALSE]
    margins <- vector("list", k)
    reasons <- character(k)
    for (j in seq_len(k)) {
      m <- tryCatch(
        .distr_copula_margin(ds[[j]], row, unname(dtypes[covs[[j]]]) != "continuous",
                             scale, sprintf("the margin of `%s`", covs[[j]])),
        error = function(e) e
      )
      if (inherits(m, "error")) {
        reasons[[j]] <- conditionMessage(m)
        m <- NULL
      }
      margins[j] <- list(m)
    }
    for (i in seq_len(k - 1L)) {
      for (j in (i + 1L):k) {
        rho <- latent[i, j]
        v <- if (rho == 0) {
          0
        } else {
          .implied_pair(rho, margins[[i]], margins[[j]], scale)
        }
        implied[r, i, j] <- implied[r, j, i] <- v
        if (!is.na(v)) next
        bad <- nzchar(reasons[c(i, j)])
        reason <- if (any(bad)) {
          reasons[c(i, j)][bad][[1L]]
        } else if (!is.null(margins[[i]]) && !is.null(margins[[j]])) {
          sprintf(paste0("the %s correlation of a continuous margin that is ",
                         "not Gaussian has no exact map"), scale)
        } else {
          next
        }
        unresolved[[length(unresolved) + 1L]] <- data.frame(
          agd_row = r, pair = sprintf("%s~%s", covs[[i]], covs[[j]]),
          reason = reason, stringsAsFactors = FALSE
        )
      }
    }
  }
  attr(implied, "drawn") <- drawn
  unresolved <- if (length(unresolved)) {
    do.call(rbind, unresolved)
  } else {
    data.frame(agd_row = integer(0), pair = character(0),
               reason = character(0), stringsAsFactors = FALSE)
  }
  list(implied = implied, unresolved = unresolved)
}
