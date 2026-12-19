# naive() for ordered categorical outcomes, which are always data of the
# second shape. The rows, pooling and notes are those of the other families'
# benchmarks (benchmarks_network.R), read at each cut of the categories: the
# binary benchmark of each dichotomy "at least category k + 1", the
# difference of each category's probability, and the shift of one cumulative
# link model with an intercept per arm and shared cut points.
#
# Components. The components are the exceedance proportions
# `Q_rk = P(Y > k)` of every row r (the patients of a patient-level arm, or
# one aggregate row) at every boundary k the row reports. A row's patients
# are a multinomial sample, so
#
#   Cov(Q_rk, Q_rl) = (Q_r,max(k,l) - Q_rk Q_rl) / n_r,
#
# and rows are independent. An arm's exceedance is the patient-weighted mean
# of its rows', `Q_ak = sum_r w_r Q_rk` with `w_r = n_r / n_a`, as the binary
# benchmark pools strata. Every score is a function of the components, and
# the covariance of all the rows of the table is `L Sigma L'` with `L` the
# loadings (the derivatives of the scores in the components).
#
# Boundaries. As in the binary benchmark, a proportion of 0 or 1 is read at
# the pseudo-count `(r + 0.5) / (n + 1)` of the arm's pooled n for its score
# and variance; the reported proportions and risk differences keep the raw
# value. The corrected exceedances of a row stay non-increasing in k (a
# corrected 0 is `0.5 / (n_a + 1)`, below the smallest positive proportion
# `1 / n_r`, and a corrected 1 above the largest proportion below 1), so they
# are the exceedances of a distribution, and the covariance formed from them
# is that of its indicators: positive semidefinite. At each cut the variance
# is the binary benchmark's.

#' The labels of the cuts of ordered categories
#'
#' Cut k separates categories k and k + 1, and its exceedance is "at least"
#' category k + 1.
#' @noRd
.ordered_cut_labels <- function(categories) {
  paste("at least", categories[-1L])
}

#' The rows of each contrast of an ordered benchmark
#'
#' The log odds ratio, risk difference and risk ratio of the exceedance at
#' each cut, the difference of each category's probability, and one shift.
#' @return A data frame for the `index` of `.bench_setup()`.
#' @noRd
.ordered_bench_index <- function(categories) {
  n_cat <- length(categories)
  k <- seq_len(n_cat - 1L)
  per_cut <- c("lor", "rd", "rr")
  cuts <- .ordered_cut_labels(categories)
  effect <- c(rep(per_cut, each = length(k)), rep("rd_category", n_cat),
              "link_effect")
  index <- c(rep(k, length(per_cut)), seq_len(n_cat), NA_integer_)
  is_cut <- effect %in% per_cut
  is_category <- effect == "rd_category"
  out <- data.frame(
    key = ifelse(is.na(index), effect, paste0(effect, ":", index)),
    effect = effect, at = index,
    cut = ifelse(is_cut, cuts[index], NA_character_),
    category = ifelse(is_category, categories[index], NA_character_),
    stringsAsFactors = FALSE
  )
  out$suffix <- ifelse(is_cut, out$cut, out$category)
  out
}

#' The count rows of one arm of ordered data
#'
#' A patient-level arm is one row of its patients' category counts, every
#' category reported; an aggregate arm has its rows, `NA` where a row merges
#' a category into the reported one below it.
#' @return A numeric matrix with one column per category.
#' @noRd
.ordered_arm_counts <- function(data, layout, arm) {
  n_cat <- length(data$categories)
  ipd <- .bench_arm_rows(data, layout, arm, "ipd")
  if (!is.null(ipd) && nrow(ipd)) {
    return(matrix(as.numeric(tabulate(ipd[[".outcome"]], n_cat)), 1L))
  }
  agd <- .bench_arm_rows(data, layout, arm, "agd")
  out <- as.matrix(agd[.ordered_cat_columns(n_cat)])
  storage.mode(out) <- "double"
  unname(out)
}

#' The crude exceedances of one arm of ordered data
#'
#' @param counts The arm's count rows, from `.ordered_arm_counts()`.
#' @return A list: `n` (the arm's patients), `n_row`, `w` (each row's share),
#'   `reported` (rows by cuts: does the row report the boundary),
#'   `common` (cuts every row reports), `above` (the arm's patients above
#'   each cut, `NA` where not common), `q` (the raw exceedance, `NA` where
#'   not common), `q_eff` (corrected), and `q_row_eff` (each row's corrected
#'   exceedances, rows by cuts).
#' @noRd
.ordered_crude_arm <- function(counts) {
  n_cut <- ncol(counts) - 1L
  n_row <- rowSums(counts, na.rm = TRUE)
  n <- sum(n_row)
  reported <- !is.na(counts[, -1L, drop = FALSE])
  filled <- counts
  filled[is.na(filled)] <- 0
  above <- .ordered_row_cumsum(filled, reverse = TRUE)[, -1L, drop = FALSE]
  q_row <- above / n_row
  common <- colSums(!reported) == 0L
  w <- n_row / n
  q <- ifelse(common, colSums(above) / n, NA_real_)
  q_eff <- q
  q_eff[common] <- bound_probability(q[common], n)
  # Each row's proportions are corrected with the arm's pooled n, as the
  # binary benchmark corrects strata, so equal tabulations agree.
  q_row_eff <- matrix(bound_probability(as.vector(q_row), n), nrow(q_row),
                      n_cut)
  q_row_eff[!reported] <- NA_real_
  list(n = n, n_row = n_row, w = w, reported = reported, common = common,
       above = ifelse(common, colSums(above), NA_real_), q = q,
       q_eff = q_eff, q_row_eff = q_row_eff)
}

#' The covariance of one row's exceedances at the boundaries it reports
#'
#' `(Q_max(k,l) - Q_k Q_l) / n` at the corrected exceedances.
#' @noRd
.ordered_row_sigma <- function(q, n) {
  m <- outer(seq_along(q), seq_along(q), pmax)
  (matrix(q[m], length(q)) - outer(q, q)) / n
}

#' The shift of the unadjusted cumulative link model
#'
#' One model of every arm in `arms`, an intercept per arm and shared cut
#' points, fitted by `.fit_ordered_ml()` to the arms' count rows (merged
#' categories kept as reported). The arm intercepts are then read with
#' their loadings on the components: at the estimate, `theta - theta* = I^-1
#' sum_r S_r`, and a row's score `S_r = sum_g N_rg u_g`, with `u_g` the
#' gradient of the log probability of its group g, is linear in its
#' exceedances through `N_rg = n_r (Q_r,lo(g) - Q_r,hi(g))`. So the loading of
#' the estimates on `Q_rk` is `I^-1 n_r (u_g(starts at k) - u_g(ends at k))`,
#' and `L Sigma L'` is the sandwich variance, centered within each row.
#' @param rows A list of count matrices, one per arm in `arms`.
#' @return A list: `fit`, `mu` (one per arm) and `load` (a list per arm of
#'   one loading matrix per row: cuts by arms in `arms`, the derivative of
#'   each arm's intercept in the row's exceedance at each cut, 0 where the row
#'   does not report the cut); or a list with `reason` when the fit has no
#'   finite maximum.
#' @noRd
.ordered_shift <- function(rows, link) {
  counts <- do.call(rbind, rows)
  arm_of <- rep(seq_along(rows), vapply(rows, nrow, integer(1)))
  fit <- tryCatch(
    .fit_ordered_ml(counts, intercept = factor(arm_of,
                                               levels = seq_along(rows)),
                    link = link),
    error = function(e) conditionMessage(e)
  )
  if (is.character(fit)) return(list(reason = fit))
  n_cat <- ncol(counts)
  n_arm <- length(rows)
  theta <- fit$coefficients
  info_inv <- fit$vcov
  # The gradient of one group's log probability, from the fitter's own
  # objective at a single patient in that group.
  group_score <- function(a, lo, hi) {
    z <- matrix(0, 1L, n_arm)
    z[1L, a] <- 1
    setup <- list(n_cat = n_cat, n_set = 1L, Z = z, link = fit$link,
                  constant = 0,
                  long = data.frame(lo = lo, hi = hi, count = 1, row = 1L,
                                    set = 1L))
    .ordered_ml_objective(theta, setup, 1L)$gradient
  }
  load <- lapply(seq_len(n_arm), function(a) {
    lapply(seq_len(nrow(rows[[a]])), function(r) {
      g <- .ordered_groups(rows[[a]][r, ])
      n_r <- sum(g$count)
      out <- matrix(0, n_cat - 1L, n_arm)
      for (k in g$lo[g$lo > 0L]) {
        u <- group_score(a, k, g$hi[g$lo == k]) -
          group_score(a, g$lo[g$hi == k], k)
        out[k, ] <- (info_inv %*% (n_r * u))[seq_len(n_arm)]
      }
      out
    })
  })
  list(fit = fit, mu = theta[seq_len(n_arm)], load = load)
}

#' naive() for ordered categorical outcomes
#' @noRd
.naive_ordered <- function(data, link, conf_level, pool, weights) {
  link <- .ordered_link(link %||% "logit")
  .z_from_conf_level(conf_level)
  categories <- data$categories
  n_cat <- length(categories)
  n_cut <- n_cat - 1L
  index <- .ordered_bench_index(categories)
  setup <- .bench_setup(data, pool, weights, "ordered", index)
  layout <- setup$layout
  units <- setup$units
  keep <- which(setup$in_rows)
  rows <- lapply(seq_len(nrow(units)), function(a) {
    if (setup$in_rows[[a]]) .ordered_arm_counts(data, layout, a)
  })
  crude <- lapply(rows, function(m) if (!is.null(m)) .ordered_crude_arm(m))

  # The components: each row's exceedances at the cuts it reports.
  comp <- do.call(rbind, lapply(keep, function(a) {
    rep_k <- crude[[a]]$reported
    rk <- which(rep_k, arr.ind = TRUE)
    rk <- rk[order(rk[, 1L], rk[, 2L]), , drop = FALSE]
    data.frame(arm = rep(a, nrow(rk)), row = rk[, 1L], cut = rk[, 2L])
  }))
  n_comp <- nrow(comp)
  sigma <- matrix(0, n_comp, n_comp)
  for (a in keep) {
    for (r in seq_len(nrow(rows[[a]]))) {
      idx <- which(comp$arm == a & comp$row == r)
      q <- crude[[a]]$q_row_eff[r, comp$cut[idx]]
      sigma[idx, idx] <- .ordered_row_sigma(q, crude[[a]]$n_row[[r]])
    }
  }
  # Loadings of an arm summary that is linear in the arm's pooled
  # exceedances: `d[k]` per cut, applied to each row with its share.
  arm_load <- function(a, d) {
    out <- numeric(n_comp)
    idx <- which(comp$arm == a)
    out[idx] <- crude[[a]]$w[comp$row[idx]] * d[comp$cut[idx]]
    out
  }

  shift <- if (n_cat > 2L) .ordered_shift(rows[keep], link)
  if (!is.null(shift$reason)) {
    warning("The unadjusted shift of naive() is not reported: ", shift$reason,
            " The crude contrasts at each cut are reported.", call. = FALSE)
  }
  shift_name <- if (link == "logit") {
    "proportional odds shift"
  } else {
    sprintf("cumulative %s location shift", link)
  }

  # An arm's score and loading for one row key, or the note of why the arm
  # cannot give it.
  term <- function(a, key) {
    i <- match(key, index$key)
    eff <- index$effect[[i]]
    k <- index$at[[i]]
    cr <- crude[[a]]
    if (eff == "link_effect" && n_cat == 2L) {
      # The binary benchmark's link contrast of the corrected proportions.
      p <- cr$q_eff[[1L]]
      return(list(score = link_fun(p, link),
                  load = arm_load(a, link_derivative_response(p, link))))
    }
    if (eff == "link_effect") {
      if (!is.null(shift$reason)) {
        return(paste0("not available: the ", shift_name, " has no finite ",
                      "maximum likelihood estimate. ", shift$reason))
      }
      j <- match(a, keep)
      out <- numeric(n_comp)
      for (b in keep) {
        for (r in seq_len(nrow(rows[[b]]))) {
          idx <- which(comp$arm == b & comp$row == r)
          out[idx] <- shift$load[[match(b, keep)]][[r]][comp$cut[idx], j]
        }
      }
      return(list(score = shift$mu[[j]], load = out))
    }
    if (eff == "rd_category") {
      below <- k - 1L
      need <- c(if (below >= 1L) below, if (k <= n_cut) k)
      if (!all(cr$common[need])) {
        return(sprintf(paste0(
          "not available: the rows of %s do not report category `%s` ",
          "apart from its neighbors"
        ), units$label[[a]], categories[[k]]))
      }
      q_lo <- if (below >= 1L) cr$q[[below]] else 1
      q_hi <- if (k <= n_cut) cr$q[[k]] else 0
      d <- numeric(n_cut)
      if (below >= 1L) d[below] <- 1
      if (k <= n_cut) d[k] <- -1
      return(list(score = q_lo - q_hi, load = arm_load(a, d)))
    }
    if (!cr$common[[k]]) {
      return(sprintf(paste0(
        "not available: the rows of %s do not report the boundary between ",
        "categories `%s` and `%s`"
      ), units$label[[a]], categories[[k]], categories[[k + 1L]]))
    }
    p <- cr$q_eff[[k]]
    d <- numeric(n_cut)
    d[k] <- switch(eff, lor = 1 / (p * (1 - p)), rd = 1, rr = 1 / p)
    score <- switch(eff, lor = stats::qlogis(p), rd = cr$q[[k]], rr = log(p))
    list(score = score, load = arm_load(a, d))
  }
  cell <- function(ia, ib, key, t) {
    terms <- lapply(c(ia, ib), term, key = key)
    notes <- unlist(Filter(is.character, terms))
    if (length(notes)) {
      return(list(estimate = NA_real_, load = rep(NA_real_, n_comp),
                  adjustment = "not available",
                  note = paste(unique(notes), collapse = "; ")))
    }
    names(terms) <- c(ia, ib)
    row <- .bench_combine(ia, ib, setup$w, function(a, b) {
      .bench_pair(terms[[as.character(a)]], terms[[as.character(b)]])
    })
    compares <- .bench_compares(units$study[ia], units$study[ib])
    note <- if (index$effect[[match(key, index$key)]] == "link_effect") {
      if (n_cat == 2L) {
        sprintf("unadjusted: the %s contrast of the crude proportions; it %s",
                link, sub("^the", "compares the", compares))
      } else {
        sprintf(paste0(
          "unadjusted %s: one model of every arm compared, with an ",
          "intercept per arm and shared cut points, so arms outside this ",
          "pair inform it through the cut points; it compares %s"
        ), shift_name, compares)
      }
    } else {
      paste("unadjusted: compares", compares)
    }
    c(row, list(adjustment = "unadjusted", note = note))
  }
  tab <- .bench_table(setup, data.frame(label = NA_character_, pop = NA),
                      cell, sigma, conf_level)

  summaries <- lapply(seq_len(nrow(units)), function(a) {
    if (is.null(crude[[a]])) return(NULL)
    cr <- crude[[a]]
    # Counts on the arm's common partition, at each group's lowest category.
    starts <- c(TRUE, cr$common)
    filled <- rows[[a]]
    filled[is.na(filled)] <- 0
    total <- colSums(filled)
    group <- cumsum(starts)
    by_group <- tapply(total, group, sum)
    counts <- rep(NA_real_, n_cat)
    counts[starts] <- by_group
    out <- data.frame(n = cr$n, rows = nrow(rows[[a]]))
    out[paste0("n[", categories, "]")] <- as.list(counts)
    out
  })
  exceedance <- do.call(rbind, lapply(keep, function(a) {
    cr <- crude[[a]]
    ok <- cr$common
    ci <- .clopper_pearson_interval(ifelse(ok, cr$above, 0), cr$n, conf_level)
    data.frame(
      label = units$label[[a]], study = units$study[[a]],
      treatment = units$treatment[[a]], cut = .ordered_cut_labels(categories),
      n = cr$n, above = cr$above, proportion = cr$q,
      se = ifelse(ok, sqrt(vapply(seq_len(n_cut), function(k) {
        if (!ok[[k]]) return(NA_real_)
        load <- arm_load(a, replace(numeric(n_cut), k, 1))
        drop(load %*% sigma %*% load)
      }, numeric(1))), NA_real_),
      lower = ifelse(ok, ci$lower, NA_real_),
      upper = ifelse(ok, ci$upper, NA_real_),
      stringsAsFactors = FALSE
    )
  }))
  shift_out <- if (n_cat > 2L) {
    if (is.null(shift$reason)) {
      list(link = link, name = shift_name,
           arms = units$label[keep], mu = stats::setNames(shift$mu,
                                                          units$label[keep]),
           cut = shift$fit$cut[1L, ], vcov_model = shift$fit$vcov,
           loglik = shift$fit$loglik)
    } else {
      list(link = link, name = shift_name, reason = shift$reason)
    }
  }
  .mlumr_result(tab$table, "mlumr_naive_network", family = "ordered",
                link = link, categories = categories,
                left_out = .subgroup_left_out(data),
                conf_level = conf_level, vcov = tab$vcov,
                weights = tab$weights,
                arms = .bench_arm_table(units, setup$in_rows, summaries),
                exceedance = exceedance, shift = shift_out)
}
