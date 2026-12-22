# Estimands of fits to data with more than two treatments or studies: the
# standardized mean of each intercept (or of each treatment, under
# hierarchical intercepts) in a target population, and the contrasts of those
# means between treatments, one per pair of arms or pooled over the arms of a
# treatment with stated weights (Chandler and Ishak, arXiv 2606.20341,
# Section 3.2 and Appendix B). The program reports the means of every
# intercept in every study population; the rest is formed here from the
# draws and the layout.

#' Selectors of `population` for a fit of the second shape
#' @noRd
.population_selectors <- c(".ipd", ".agd", ".all")

#' Target populations of an estimand of the second shape
#'
#' @param object An `mlumr_fit` of the second shape.
#' @param population Character: study labels and the selectors `".ipd"`
#'   (every patient-level study), `".agd"` (every aggregate study) and
#'   `".all"`.
#' @param chosen `FALSE` when the caller gave no `population`.
#' @param newdata A data frame of covariate profiles, or `NULL`.
#' @param newdata_ok `FALSE` for a caller that reads data rather than a fit
#'   and takes no `newdata` ([stc()]), so that the messages do not offer it.
#' @return A data frame, one row per target: `label` and `pop` (the
#'   population code of the layout; `NA` for `newdata`).
#' @noRd
.network_targets <- function(object, population, chosen, newdata,
                             newdata_ok = TRUE) {
  if (!is.null(newdata)) {
    return(data.frame(label = "Target", pop = NA_integer_,
                      stringsAsFactors = FALSE))
  }
  pops <- object$layout$populations
  patients <- any(pops$type == "ipd")
  choices <- sprintf(paste0(
    "Name the target with `population`: a study population (%s), %s",
    "\".agd\" (every aggregate study) or \".all\"%s."
  ), paste(pops$label, collapse = ", "),
  if (patients) "\".ipd\" (every patient-level study), " else "",
  if (newdata_ok) "; or give `newdata`" else "")
  if (!chosen) {
    if (nrow(pops) == 1L) {
      return(data.frame(label = pops$label, pop = pops$pop,
                        stringsAsFactors = FALSE))
    }
    stop(if (newdata_ok) "This fit has" else "These data have",
         " several study populations and none is the target by default. ",
         choices, call. = FALSE)
  }
  if (!is.character(population) || !length(population) || anyNA(population)) {
    stop("`population` must be a character vector. ", choices, call. = FALSE)
  }
  clash <- intersect(population, intersect(pops$label, .population_selectors))
  if (length(clash)) {
    stop(sprintf(paste0("A study is labeled %s, which is also a selector of ",
                        "`population`; relabel the study."),
                 paste(dQuote(clash, FALSE), collapse = ", ")), call. = FALSE)
  }
  if (!patients && ".ipd" %in% population) {
    stop("`population = \".ipd\"` selects every patient-level study, and ",
         "this fit has none: every study is aggregate. ", choices,
         call. = FALSE)
  }
  pick <- lapply(population, function(p) {
    switch(p,
           .ipd = pops$pop[pops$type == "ipd"],
           .agd = pops$pop[pops$type == "agd"],
           .all = pops$pop,
           pops$pop[match(p, pops$label)])
  })
  unknown <- population[vapply(pick, anyNA, logical(1))]
  if (length(unknown)) {
    stop(sprintf("`population` names no population of this fit: %s. %s",
                 paste(dQuote(unknown, FALSE), collapse = ", "), choices),
         call. = FALSE)
  }
  pop <- unique(unlist(pick))
  if (!length(pop)) {
    stop("`population` selects no study population of this fit. ", choices,
         call. = FALSE)
  }
  data.frame(label = pops$label[pop], pop = pop, stringsAsFactors = FALSE)
}

#' Centered covariate rows of a target population and their weights
#'
#' A patient-level population is its patients, equally weighted; an
#' aggregate one is the integration points of its rows, each row weighted as
#' the fit's program weights it (`.fit_row_target_weights()`) and its
#' points equally, or by their counts on a row given as strata;
#' `newdata` is its rows, equally weighted, centered as the fit centered the
#' covariates.
#' @param pop The population code, or `NA` for `newdata`.
#' @return A list: `x` (matrix, one row per profile) and `w` (weights that
#'   sum to one).
#' @noRd
.target_rows <- function(object, pop, newdata = NULL) {
  if (is.na(pop)) {
    x <- .conditional_profiles(object, newdata)$X
    return(list(x = x, w = rep(1 / nrow(x), nrow(x))))
  }
  sd <- object$stan_data
  layout <- object$layout
  n_cov <- sd$n_cov
  ipd <- which(layout$pop_ipd == pop)
  if (length(ipd)) {
    # `nrow` is given: without covariates the matrices have no entries.
    x <- matrix(as.numeric(sd$X_ipd), nrow = NROW(sd$X_ipd),
                ncol = n_cov)[ipd, , drop = FALSE]
    return(list(x = x, w = rep(1 / length(ipd), length(ipd))))
  }
  rows <- which(layout$pop_agd == pop)
  n_int <- sd$n_int
  if (isTRUE(sd$G > 0L) && any(rows %in% sd$joint_row)) {
    out <- .joint_target_rows(object, rows)
    pool <- object$joint_pool
    if (!is.null(pool)) {
      # Each node's draws read that node's cells.
      out$by_node <- lapply(pool$fits, .joint_target_rows, rows = rows)
      out$draw_node <- pool$draw_node
    }
    return(out)
  }
  rows <- .fit_agd_position(sd, rows)
  x <- do.call(rbind, lapply(rows, function(k) {
    matrix(sd$X_int[k, , ], nrow = n_int, ncol = n_cov)
  }))
  row_w <- as.numeric(.fit_row_target_weights(object))[rows]
  # A row given as strata weighs its points by their counts (set_strata()).
  pw <- .fit_point_weights(sd)
  if (is.null(pw)) {
    return(list(x = x, w = rep(row_w / sum(row_w), each = n_int) / n_int))
  }
  list(x = x, w = as.vector(t(pw[rows, , drop = FALSE] * row_w / sum(row_w))))
}

#' The weight of each aggregate row in its population, as the fit's program
#' read it
#'
#' The first field of the Stan data that holds a weight for every row, in
#' this order, each tested by its length (a field the program does not use
#' is sent empty):
#'
#' 1. `agd_target_weight`, the weights of count rows and of binary rows
#'    paired with counts, in either program: Poisson or negative binomial
#'    rows under the count program, binary rows (by `n` or `n * t`) under
#'    the count program, and Poisson rows under the binary program. Binary
#'    rows alone send it empty.
#' 2. The family's `comp_weight_field`: `n_agd` for binary rows, empty when
#'    the binary program fits Poisson rows; `agd_weight` for normal rows;
#'    none for survival.
#' 3. `E_agd`: a fit made before `agd_target_weight` existed weighted its
#'    count rows, and binary rows paired with counts, by their exposures
#'    (person-time `n * t` for binary rows), and is read with them: never
#'    with the equal weights of the last step.
#' 4. `agd_row_weight`: the pseudo-individuals of each reconstructed
#'    survival arm, by which the survival programs weigh the arms of a
#'    population.
#' 5. Equal weights: a fit that sends none of these.
#'
#' The family of the fit is not asked whether the rows are counts.
#' @return One weight per aggregate row.
#' @noRd
.fit_row_target_weights <- function(object) {
  sd <- object$stan_data
  field <- get_family_config(object$family)$comp_weight_field
  for (w in list(sd$agd_target_weight, if (!is.null(field)) sd[[field]],
                 sd$E_agd, sd$agd_row_weight)) {
    if (length(w)) return(w)
  }
  rep(1, sd$n_agd_rows)
}

#' The position in the program's AgD rows of aggregate rows of the data
#'
#' A fit with joint arms sends the program its other rows only
#' (`ordinary_row`); every other fit sends every row.
#' @noRd
.fit_agd_position <- function(sd, rows) {
  if (is.null(sd$ordinary_row)) rows else match(rows, sd$ordinary_row)
}

#' A target population that holds joint cohorts, as the program reads it
#'
#' The program's mirror for a population of AgD rows and joint cohorts: a
#' row's points weigh its `n_agd` over `n_int` (or by their counts on a row
#' given as strata), and a cohort's cell points weigh its patients times its
#' reported share of the cell over `n_int` (`q_joint`, the reported cohort's
#' mixture), all over the population's patients.
#' @param rows The aggregate rows of the data in the population.
#' @noRd
.joint_target_rows <- function(object, rows) {
  sd <- object$stan_data
  n_cov <- sd$n_cov
  n_int <- sd$n_int
  pw <- .fit_point_weights(sd)
  parts <- lapply(rows, function(k) {
    g <- match(k, sd$joint_row)
    if (is.na(g)) {
      j <- match(k, sd$ordinary_row)
      w <- if (is.null(pw)) rep(1 / n_int, n_int) else pw[j, ]
      return(list(x = matrix(sd$X_int[j, , ], ncol = n_cov),
                  w = sd$n_agd[[j]] * w))
    }
    use <- which(sd$q_joint[g, ] > 0)
    list(x = do.call(rbind, lapply(use, function(c) {
      matrix(sd$X_cell[g, c, , ], ncol = n_cov)
    })), w = sd$H[g, 1L] * rep(sd$q_joint[g, use] / n_int, each = n_int))
  })
  w <- unlist(lapply(parts, `[[`, "w"))
  list(x = do.call(rbind, lapply(parts, `[[`, "x")), w = w / sum(w))
}

#' `.standardize_rows()` for a fit pooled over the nodes of an estimated
#' correlation: the draws of each node read that node's rows
#' (`rows$by_node`, `rows$draw_node`).
#' @param tau `NULL` for `.standardize_rows()`; the between-study SD draws
#'   for `.between_study_quadrature()`.
#' @noRd
.standardize_by_node <- function(object, a, beta, rows, tau = NULL) {
  node <- rows$draw_node
  if (length(a) != length(node)) {
    stop("Internal error: the draws of a pooled fit are not those stored.",
         call. = FALSE)
  }
  beta <- matrix(beta, nrow = length(a))
  parts <- lapply(seq_along(rows$by_node), function(k) {
    i <- which(node == k)
    b <- beta[i, , drop = FALSE]
    node_rows <- rows$by_node[[k]]
    list(i = i, m = if (is.null(tau)) {
      .standardize_rows(object, a[i], b, node_rows)
    } else {
      .between_study_quadrature(object, a[i], b, node_rows, tau[i])
    })
  })
  out <- list()
  for (f in names(parts[[1L]]$m)) {
    v <- numeric(length(a))
    for (p in parts) v[p$i] <- p$m[[f]]
    out[[f]] <- v
  }
  out
}

#' Weighted log mean of exponentiated values, one per row (draw)
#'
#' A column of weight zero contributes nothing and is dropped before the
#' shift, so neither a large nor an infinite value in it changes the result;
#' weights with no mean are refused, as `.weighted_log_mean_exp()` refuses
#' them.
#' @param l Matrix, draws by profiles.
#' @param w Profile weights that sum to one.
#' @noRd
.log_wmean_exp_rows <- function(l, w) {
  if (any(!is.finite(w)) || any(w < 0) || !any(w > 0)) {
    stop("`weights` must be finite, non-negative and not all zero.",
         call. = FALSE)
  }
  if (!all(w > 0)) {
    l <- l[, w > 0, drop = FALSE]
    w <- w[w > 0]
  }
  m <- apply(l, 1L, max)
  m[!is.finite(m)] <- 0
  m + log(as.vector(exp(l - m) %*% w))
}

#' Standardized mean of one intercept over the rows of a target, per draw
#'
#' The R mirror of the program's population estimands: the average of
#' `g^{-1}(a + x' beta)` over the rows, on the response scale.
#' @param a Intercept draws.
#' @param beta Slope draws of the intercept's group, draws by covariates.
#' @param rows `.target_rows()` output.
#' @return A list of draw vectors: `mean`, and `log` (its logarithm) except
#'   under the identity link, and `log_q` (the log of one minus it) for the
#'   binomial family.
#' @noRd
.standardize_rows <- function(object, a, beta, rows) {
  if (!is.null(rows$by_node)) return(.standardize_by_node(object, a, beta, rows))
  eta <- a + beta %*% t(rows$x)
  family <- object$family
  link <- object$link
  if (family == "binomial") {
    lp <- .binary_log_probs(eta, link)
    shape <- function(v) matrix(v, nrow = nrow(eta))
    log_p <- .log_wmean_exp_rows(shape(lp$event), rows$w)
    return(list(mean = exp(log_p), log = log_p,
                log_q = .log_wmean_exp_rows(shape(lp$nonevent), rows$w)))
  }
  if (identical(link, "identity")) {
    return(list(mean = as.vector(eta %*% rows$w)))
  }
  log_m <- .log_wmean_exp_rows(eta, rows$w)
  list(mean = exp(log_m), log = log_m)
}

#' Units whose means an estimand reports
#'
#' One per intercept of the fit (a study arm, or a treatment under
#' `intercepts = "treatment"`); under hierarchical intercepts one per
#' treatment, except for the observed arms.
#' @param study_effect `NULL` (no hierarchy), or the option of
#'   `predict()` and `marginal_effects()`.
#' @return A data frame: `treatment`, `trt`, `study` (`NA` for a
#'   treatment), `mu` (the intercept; `NA` for a treatment), `group` (the
#'   slope group), `n` (patients; `NA` when unknown) and `label`.
#' @noRd
.network_units <- function(object, study_effect = NULL) {
  mu <- object$layout$mu
  if (is.null(study_effect) || study_effect == "observed") {
    units <- mu[c("treatment", "trt", "study", "mu", "group", "n")]
  } else {
    trt <- object$data$treatments
    units <- data.frame(treatment = trt$treatment, trt = trt$trt,
                        study = NA_character_, mu = NA_integer_,
                        group = mu$group[match(trt$trt, mu$trt)],
                        n = NA_real_, stringsAsFactors = FALSE)
  }
  units$label <- ifelse(is.na(units$study), units$treatment,
                        sprintf("%s (%s)", units$study, units$treatment))
  units
}

#' Intercept draws of a unit: its own, or `mu_0 + d_k` for a treatment
#' @noRd
.unit_intercept <- function(object, unit) {
  d <- object$draws
  if (!is.na(unit$mu)) {
    col <- sprintf("mu[%d]", unit$mu)
    .require_draw_columns(d, col, "intercept")
    return(d[[col]])
  }
  cols <- c("mu_0[1]", if (unit$trt > 1L) sprintf("d_trt[%d]", unit$trt - 1L))
  .require_draw_columns(d, cols, "intercept")
  a <- d[[cols[[1L]]]]
  if (length(cols) > 1L) a <- a + d[[cols[[2L]]]]
  a
}

#' Slope draws of a slope group, draws by covariates
#' @noRd
.group_slopes <- function(object, group) {
  cols <- sprintf("beta[%d,%d]", group, seq_len(object$stan_data$n_cov))
  .require_draw_columns(object$draws, cols, "slope")
  as.matrix(object$draws[cols])
}

#' The program's standardized means of an intercept in a study population
#' @return The list `.standardize_rows()` returns.
#' @noRd
.program_means <- function(object, mu, pop) {
  stems <- names(get_family_config(object$family)$program_estimands)
  cols <- sprintf("%s[%d,%d]", stems, mu, pop)
  .require_draw_columns(object$draws, cols, "prediction")
  v <- lapply(cols, function(col) object$draws[[col]])
  out <- list(mean = v[[1L]])
  if (!identical(object$link, "identity")) out$log <- v[[2L]]
  if (length(v) > 2L) out$log_q <- v[[3L]]
  out
}

#' Standardized mean averaged over the between-study distribution
#'
#' Within each draw, the mean of `.standardize_rows()` at `a + tau * u` over
#' `u ~ N(0, 1)`, row by row before the rows are averaged. In closed form
#' where one exists: under the identity link the mean is that of the typical
#' study; under the log link `E[exp(eta + tau u)] = exp(eta + tau^2 / 2)`;
#' under the probit link `E[pnorm(eta + tau u)] = pnorm(eta / sqrt(1 +
#' tau^2))`. Under the logit and cloglog links by
#' `.between_study_quadrature()`.
#' @noRd
.between_study_mean <- function(object, a, beta, rows) {
  .require_draw_columns(object$draws, "tau[1]", "between-study SD")
  tau <- object$draws[["tau[1]"]]
  link <- object$link
  # The branches of .standardize_rows(): a mean that is not a probability
  # is the linear predictor or its exponential.
  if (!identical(object$family, "binomial")) {
    if (identical(link, "identity")) {
      return(.standardize_rows(object, a, beta, rows))
    }
    return(.standardize_rows(object, a + tau^2 / 2, beta, rows))
  }
  if (identical(link, "probit")) {
    s <- sqrt(1 + tau^2)
    return(.standardize_rows(object, a / s, beta / s, rows))
  }
  .between_study_quadrature(object, a, beta, rows, tau)
}

#' The mean over the between-study distribution under the logit and cloglog
#' links
#'
#' Per draw and row, `A = E[p(eta + tau u)]` and `B = E[q(eta + tau u)]` for
#' `u ~ N(0, 1)`, with `p` the event and `q` the nonevent probability, so
#' that `A + B = 1`; the rows are then averaged on the log scale. The
#' linear predictor matrix is formed once.
#'
#' The draws are grouped by `tau` into buckets whose upper ends `T` grow by a
#' factor 1.25, and each bucket gets its own trapezoid rule in `u`, nodes `k
#' h` for `|k h| <= 8.6`. Both probabilities are analytic and bounded in the
#' strip `|Im(eta + tau u)| <= c`, `c = 0.9 pi` for the logit (bound `1 /
#' cos(c / 2)`, below 6.4, short of the poles at `pi`) and `pi / 2` for the
#' cloglog (bound 2), so in `|Im(u)| <= d = min(sqrt(72), c / T)` for every
#' draw of the bucket. With `h = 2 pi d / (38 + d^2 / 2)` the discretization
#' error of either probability is at most about `2 * 6.4 * exp(d^2 / 2 - 2 pi
#' d / h) = 12.8 exp(-38)`, 4e-16 (Trefethen and Weideman 2014, Theorem
#' 5.1), and the mass outside `|u| <= 8.6` is at most `2 pnorm(-8.6)`, 1e-17,
#' since both probabilities are at most one. Rounding adds at most `(n +
#' 8.6 T + 8) 2^-53` for `n` nodes. These are absolute bounds, so a row
#' whose smaller probability falls below 1e-4, or below 2e9 times the bound
#' where that is larger (from `T = 6.6` for the cloglog and 11.8 for the
#' logit on; 0.12 and 0.17 at `T` near 1e4), is computed again by
#' `.small_tail_log_mean()`, whose step and range are bounded relative to
#' that probability, and the larger one is then one minus it. Every row is
#' thus within a relative error of 1e-9 of the smaller of `A` and `B`, for
#' linear predictors within 800 of zero and `tau` up to 100 (checked
#' against a dense sum centered at the mode, and on both sides of the
#' switch), and its logarithm is kept where the probability itself
#' underflows. Outside that domain the value is finite and a probability,
#' with no error, but the rounding of terms of that size is not bounded,
#' and beyond `tau` of about 240 (cloglog) or 440 (logit) the small-tail
#' step is held at 1e-3 in `u`, which bounds the work but not the error.
#' Where `tau * 8.6`
#' exceeds 700 the probabilities are evaluated directly, not as the product
#' of `exp(eta)` and `exp(tau u)`, which could overflow. The number of nodes
#' grows with `T`: 25 up to `T = 0.33` (logit) or 0.19 (cloglog), about 37
#' `T` (logit) and 66 `T` (cloglog) above.
#'
#' Trefethen LN, Weideman JAC (2014). The exponentially convergent
#' trapezoidal rule. *SIAM Review*, 56(3), 385-458.
#' @param tau Between-study SD draws.
#' @return The list `.standardize_rows()` returns.
#' @noRd
.between_study_quadrature <- function(object, a, beta, rows, tau) {
  if (!is.null(rows$by_node)) {
    return(.standardize_by_node(object, a, beta, rows, tau))
  }
  eta <- a + beta %*% t(rows$x)
  lp <- .between_study_log_probs(eta, tau, object$link)
  l <- .log_wmean_exp_rows(lp$log_p, rows$w)
  list(mean = exp(l), log = l, log_q = .log_wmean_exp_rows(lp$log_q, rows$w))
}

#' The log event and nonevent probabilities of each draw and row averaged
#' over the between-study distribution
#'
#' The rule of `.between_study_quadrature()`, before the rows are averaged.
#' @param eta Linear predictors, draws by rows.
#' @param tau The SD of each draw (row of `eta`).
#' @param link `"logit"` or `"cloglog"`.
#' @return A list of matrices like `eta`: `log_p` and `log_q`.
#' @noRd
.between_study_log_probs <- function(eta, tau, link) {
  c0 <- if (identical(link, "logit")) 0.9 * pi else pi / 2
  t0 <- c0 / sqrt(72)
  bucket <- .tau_bucket(tau, t0)
  log_p <- log_q <- matrix(NA_real_, nrow(eta), ncol(eta))
  small <- matrix(TRUE, nrow(eta), ncol(eta))
  for (b in unique(bucket)) {
    i <- which(bucket == b)
    m <- .between_study_trapezoid(eta[i, , drop = FALSE], tau[i],
                                  t0 * 1.25^b, c0, link)
    log_p[i, ] <- log(pmax(m$p, 0))
    log_q[i, ] <- log(pmax(m$q, 0))
    # The direct rule is kept where its error bound is below 5e-10 of the
    # smaller probability.
    small[i, ] <- !(pmin(m$p, m$q) >= max(1e-4, 2e9 * m$bound))
  }
  if (any(small)) {
    tau_m <- matrix(tau, nrow(eta), ncol(eta))
    # The smaller probability carries the digits.
    event <- log_p[small] < log_q[small]
    unknown <- is.na(event)
    event[unknown] <- eta[small][unknown] < 0
    log_s <- .small_tail_log_mean(eta[small], tau_m[small], event, link)
    log_l <- log1p(-exp(log_s))
    log_p[small] <- ifelse(event, log_s, log_l)
    log_q[small] <- ifelse(event, log_l, log_s)
  }
  list(log_p = log_p, log_q = log_q)
}

#' The bucket of each `tau`: the least `b >= 0` with `t0 1.25^b >= tau`
#'
#' The logarithm can round the ceiling one below it, so that is checked.
#' @noRd
.tau_bucket <- function(tau, t0) {
  b <- ifelse(tau <= t0, 0, ceiling(log(tau / t0) / log(1.25)))
  low <- t0 * 1.25^b < tau
  b[low] <- b[low] + 1
  b
}

#' The trapezoid rule of one bucket of draws
#' @param eta Linear predictors, draws by rows.
#' @param tau The draws' between-study SDs, all at most `upper`.
#' @param c0 The half-width of the strip on the link scale.
#' @return A list of matrices `p` and `q` and `bound`, the bound on the
#'   absolute error of each: 4e-16 for the rule, 8e-18 for the range, and
#'   the rounding of `n` positive terms, each with a relative error of at
#'   most `(8 + T |z|)` units in the last place, `2^-53`.
#' @noRd
.between_study_trapezoid <- function(eta, tau, upper, c0, link) {
  d <- min(sqrt(72), c0 / upper)
  h <- 2 * pi * d / (38 + d^2 / 2)
  z <- h * seq(-ceiling(8.6 / h), ceiling(8.6 / h))
  om <- h * stats::dnorm(z)
  acc <- matrix(0, nrow(eta), ncol(eta))
  # The product of exp(eta) and exp(tau z) cannot overflow to Inf times 0
  # while every exp(tau z) lies within exp(-700) and exp(700).
  product <- upper * max(z) <= 700
  bound <- 4.1e-16 + (length(z) + 8.6 * upper + 8) * 2^-53
  if (identical(link, "logit")) {
    if (product) {
      e <- exp(-eta)
      for (k in seq_along(z)) acc <- acc + om[k] / (1 + e * exp(-tau * z[k]))
    } else {
      for (k in seq_along(z)) {
        acc <- acc + om[k] * stats::plogis(eta + tau * z[k])
      }
    }
    return(list(p = acc, q = sum(om) - acc, bound = bound))
  }
  if (product) {
    e <- -exp(eta)
    for (k in seq_along(z)) acc <- acc + om[k] * exp(e * exp(tau * z[k]))
  } else {
    for (k in seq_along(z)) acc <- acc + om[k] * exp(-exp(eta + tau * z[k]))
  }
  list(p = sum(om) - acc, q = acc, bound = bound)
}

#' The mode of `log phi(u) + log t(eta + tau u)`
#'
#' Newton steps kept inside the bracket, with every fourth step a bisection,
#' so the bracket shrinks however slowly Newton moves. The cloglog nonevent
#' is in closed form: the mode solves `-u = tau exp(eta + tau u)`, so `-tau
#' u = W(tau^2 exp(eta))`, Lambert's W, found from `s + log(s) = log(tau^2)
#' + eta` (or `s exp(s) = tau^2 exp(eta)` where that is at most `e`). From
#' the bracket's midpoint, Newton alone would move by about `1 / tau` per
#' step there.
#' @param event `TRUE` for the event probability, `FALSE` for the nonevent.
#' @param tail The log tail and its derivatives, as a function of `w` and
#'   of the indices of the pairs `w` belongs to.
#' @param lo,hi A bracket of the modes, by default that of the event (`0` to
#'   `tau`) or of the nonevent (`-tau` to `0`) probability.
#' @return The modes.
#' @noRd
.small_tail_mode <- function(eta, tau, event, link, tail, lo = NULL,
                             hi = NULL) {
  if (!event && !identical(link, "logit")) {
    lw <- 2 * log(tau) + eta
    x <- exp(pmin(lw, 1))
    big <- lw > 1
    s <- log1p(x)
    s[big] <- lw[big] - log(lw[big])
    for (i in seq_len(60L)) {
      s[big] <- s[big] - (s[big] + log(s[big]) - lw[big]) /
        (1 + 1 / s[big])
      s[!big] <- s[!big] - (s[!big] * exp(s[!big]) - x[!big]) /
        (exp(s[!big]) * (1 + s[!big]))
    }
    return(-s / tau)
  }
  lo <- lo %||% (if (event) 0 * tau else -tau)
  hi <- hi %||% (if (event) tau else 0 * tau)
  u <- (lo + hi) / 2
  # Each pair stops at its own convergence, so its mode does not depend on
  # the other pairs of the call.
  a <- seq_along(u)
  for (i in seq_len(200L)) {
    f <- tail(eta[a] + tau[a] * u[a], a)
    g1 <- -u[a] + tau[a] * f$d1
    g2 <- -1 + tau[a]^2 * f$d2
    lo[a][g1 > 0] <- u[a][g1 > 0]
    hi[a][g1 < 0] <- u[a][g1 < 0]
    step <- u[a] - g1 / g2
    newton <- !is.na(step) & step > lo[a] & step < hi[a] & i %% 4L != 0L
    step[!newton] <- ((lo[a] + hi[a]) / 2)[!newton]
    done <- abs(step - u[a]) <= 1e-14 * (1 + abs(u[a])) | g1 == 0
    step[g1 == 0] <- u[a][g1 == 0]
    u[a] <- step
    a <- a[!done]
    if (!length(a)) break
  }
  u
}

#' The log of a small mean probability, relative to itself
#'
#' `log E[t(eta + tau u)]`, `u ~ N(0, 1)`, with `t` the event (`event`) or
#' nonevent probability, for vectors of pairs. The log integrand
#' `g(u) = log phi(u) + log t(eta + tau u)` is strictly concave, since both
#' inverse links and their complements are log-concave, with `g'' <= -1`.
#' Its mode `u*` is found by `.small_tail_mode()`, and the
#' integral is taken in `s = (u - u*) / sigma`, `sigma = (-g''(u*))^(-1/2)`,
#' by the trapezoid rule on the log scale, relative to the mode's term. The
#' step is fixed in advance from a strip in which the integral of the
#' integrand's modulus is at most a known multiple of the integral (see the
#' code), so that the discretization error is at most 6e-17 of the
#' integral; each end of the range moves out until the mass beyond it, at
#' most `exp(G(s)) / |G'(s)|` by concavity, is below 1e-15 of the sum.
#' @return Log means, one per pair.
#' @noRd
.small_tail_log_mean <- function(eta, tau, event, link) {
  out <- numeric(length(eta))
  # One tail at a time, so that every step below is of one function.
  if (length(unique(event)) > 1L) {
    out[event] <- .small_tail_log_mean(eta[event], tau[event], TRUE, link)
    out[!event] <- .small_tail_log_mean(eta[!event], tau[!event], FALSE,
                                        link)
    return(out)
  }
  event <- event[[1L]]
  pick <- function(lp) if (event) lp$event else lp$nonevent
  # tau = 0: the probability at eta.
  flat <- tau == 0
  if (any(flat)) out[flat] <- pick(.binary_log_probs(eta[flat], link))
  if (all(flat)) return(out)
  keep <- !flat
  eta <- eta[keep]
  tau <- tau[keep]
  logit <- identical(link, "logit")
  # log t and its first two derivatives at w.
  tail <- function(w, ...) {
    lp <- .binary_log_probs(w, link)
    if (logit) {
      p <- exp(lp$event)
      q <- exp(lp$nonevent)
      return(list(l = pick(lp), d1 = if (event) q else -p, d2 = -p * q))
    }
    u <- exp(w)
    if (!event) return(list(l = lp$nonevent, d1 = -u, d2 = -u))
    # u / expm1(u), the slope of log p, without 0 / 0 or Inf / Inf.
    r <- u / expm1(pmin(u, 700))
    r[u < 1e-10] <- 1 - u[u < 1e-10] / 2
    r[u > 700] <- 0
    d2 <- r * (1 - u - r)
    d2[u > 700] <- 0
    list(l = lp$event, d1 = r, d2 = d2)
  }
  # log t(w) - log t(ws) for w = ws + dw, without the cancellation of two
  # large logs: their parts linear in w are differenced as `dw`.
  ldiff <- function(w, ws, dw) {
    if (logit) {
      soft <- log1p(exp(-abs(w))) - log1p(exp(-abs(ws)))
      if (event) {
        lin <- pmin(w, 0) - pmin(ws, 0)
        both <- w < 0 & ws < 0
      } else {
        lin <- pmax(ws, 0) - pmax(w, 0)
        both <- w > 0 & ws > 0
      }
      lin[both] <- if (event) dw[both] else -dw[both]
      return(lin - soft)
    }
    out <- .binary_log_probs(w, link)$event - .binary_log_probs(ws, link)$event
    both <- w < -18 & ws < -18
    if (any(both)) {
      x <- exp(w[both])
      xs <- exp(ws[both])
      out[both] <- dw[both] + log1p(-x / 2 + x^2 / 6) -
        log1p(-xs / 2 + xs^2 / 6)
    }
    out
  }
  z <- .small_tail_mode(eta, tau, event, link, tail)
  ws <- eta + tau * z
  f <- tail(ws)
  sigma <- 1 / sqrt(1 - tau^2 * f$d2)
  g0 <- -z^2 / 2 - log(2 * pi) / 2 + f$l
  # A probability that is zero in double precision at the mode is zero.
  gone <- f$l == -Inf
  # exp(G(s)), G(s) = g(z + sigma s) - g(z), for the pairs `j`, and with
  # `slope` also G'(s).
  # The cloglog nonevent's mode solves z = -tau exp(ws), so its terms
  # linear in v cancel exactly: G = -v^2 / 2 - exp(ws) (expm1(x) - x),
  # x = tau v, with the series of expm1(x) - x where it would cancel, and
  # G' / sigma = -v - tau exp(ws) expm1(x).
  closed <- !event && !logit
  big_g <- function(s, j, slope = FALSE) {
    v <- sigma[j] * s
    w <- eta[j] + tau[j] * (z[j] + v)
    if (closed) {
      x <- tau[j] * v
      rest <- expm1(x) - x
      near <- abs(x) < 1e-3
      rest[near] <- (x^2 / 2 + x^3 / 6 + x^4 / 24)[near]
      e <- exp(-v^2 / 2 - exp(ws[j]) * rest)
      if (!slope) return(list(e = e))
      return(list(e = e, d = sigma[j] * (-v - tau[j] * exp(ws[j]) *
                                           expm1(x))))
    }
    e <- exp(-v * (2 * z[j] + v) / 2 + ldiff(w, ws[j], tau[j] * v))
    if (!slope) return(list(e = e))
    list(e = e, d = sigma[j] * (-(z[j] + v) + tau[j] * tail(w)$d1))
  }
  # The step, fixed in advance. At s = x + i y, |exp(G)| is exp(G(x)) times
  # exp(sigma^2 y^2 / 2) times |t(w + i b)| / t(w), b = tau sigma y, so the
  # integral of |exp(G)| along Im(s) = y is at most R(y) times the integral
  # itself, with log R(y) = sigma^2 y^2 / 2 + log K(b):
  # * logit, either tail: |t(w + i b)| / t(w) <= sec(b / 2), for |b| < pi;
  # * cloglog event: |1 - exp(-exp(w + i b))| <= min(exp(w), 2) for
  #   |b| <= pi / 2, so the ratio is at most 2 / (1 - exp(-2));
  # * cloglog nonevent: the integral at y is that of q^cos(b), i.e. the mean
  #   at eta + log(cos(b)). The mean is log-concave in eta (Prekopa), so its
  #   log falls by at most -log(cos(b)) times its slope, the posterior mean
  #   of exp(w), which is -E(u) / tau; the posterior is unimodal with
  #   variance at most 1 (g'' <= -1), so its mean is within sqrt(3) of the
  #   mode: K = -log(cos(b)) (exp(ws) + sqrt(3) / tau).
  # The trapezoid error relative to the integral is then at most
  # 2 R(Y) / (exp(2 pi Y / h) - 1) (Trefethen and Weideman 2014, Theorem
  # 5.1), and with h = 2 pi Y / (38 + log R(Y)) at most 2 exp(-38), 6e-17.
  # Y is the best of a few strips the link allows.
  ts <- tau * sigma
  b_max <- if (logit) 0.9 * pi else if (event) pi / 2 else 1.5
  log_k <- function(yy) {
    b <- ts * yy
    if (logit) return(-log(cos(b / 2)))
    if (event) return(rep(log(-2 / expm1(-2)), length(b)))
    # -log(cos(b)) / b^2, and b^2 sqrt(3) / tau as tau (sigma yy)^2
    # sqrt(3), which stays finite where tau underflows.
    lc <- -log(cos(b)) / b^2
    near <- which(b < 1e-4)
    lc[near] <- 0.5 + b[near]^2 / 12
    lc * (b^2 * exp(ws) + tau * (sigma * yy)^2 * sqrt(3))
  }
  h <- numeric(length(z))
  for (y in c(0.25, 0.5, 1, 2, 3, 4, 5, 6, 7, sqrt(72))) {
    for (f in c(1, 0.75, 0.5)) {
      yy <- pmin(y, f * b_max / ts)
      try_h <- 2 * pi * yy / (38 + sigma^2 * yy^2 / 2 + log_k(yy))
      h <- pmax(h, try_h, na.rm = TRUE)
    }
  }
  # Beyond tau of about 240 (cloglog) or 440 (logit) the step in u is held
  # at 1e-3, which bounds the work of a pair but not its error; no such tau
  # is in the certified domain.
  h <- pmax(h, 1e-3 / sigma)
  # Move each end out, node by node, until the mass beyond it, at most
  # exp(G) / |G'| by concavity, is below 1e-15 of the sum; that bounds the
  # nodes left out too, since beyond the end the terms decrease.
  sum0 <- rep(1, length(z))
  for (side in c(-1, 1)) {
    k <- 0L
    open <- which(!gone)
    while (length(open)) {
      if (k >= 1e7) {
        stop("The mean over the between-study distribution could not ",
             "bound the mass beyond its range.", call. = FALSE)
      }
      k <- k + 1L
      gk <- big_g(side * k * h[open], open, slope = TRUE)
      sum0[open] <- sum0[open] + gk$e
      inward <- side * gk$d < 0 | gk$e == 0
      bound <- gk$e / abs(gk$d)
      bound[gk$e == 0] <- 0
      open <- open[!(inward & bound <= 1e-15 * h[open] * sum0[open])]
    }
  }
  est <- log(h * sum0)
  res <- g0 + log(sigma) + est
  res[gone] <- -Inf
  out[keep] <- res
  out
}

#' Standardized means of every unit in every target
#'
#' An intercept of the fit in a study population is read from the program's
#' generated quantities; anything else (a `newdata` target, a treatment of a
#' hierarchical fit) is computed by `.standardize_rows()`. A target with a
#' `row` is that one row of `newdata`, a covariate profile, so its mean is
#' the prediction at the profile. The residuals of a new study are drawn
#' once for every target: the targets are patients of the same new study.
#' @param study_effect `NULL`, `"observed"`, `"typical"`, `"mean"`, `"new"`
#'   (one new study per treatment) or `"new_shared"` (one new study in which
#'   every treatment is given).
#' @param seed The seed of the residuals of a new study.
#' @param eta `TRUE` to add the linear predictor `eta` of a target of one
#'   row, a profile, under a fixed or drawn intercept, so that the link scale
#'   is read exactly (`.link_scale()`). The conditional functions set it.
#' @return A list over targets of lists over units of `.standardize_rows()`
#'   lists.
#' @noRd
.network_means <- function(object, units, targets, newdata,
                           study_effect = NULL, seed = NULL, eta = FALSE) {
  u <- NULL
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    .require_draw_columns(object$draws, "tau[1]", "between-study SD")
    n <- nrow(object$draws)
    k <- if (study_effect == "new") nrow(units) else 1L
    u <- .with_local_seed(seed, matrix(stats::rnorm(n * k), n, k))
    u <- u[, if (k == 1L) rep(1L, nrow(units)) else seq_len(k), drop = FALSE]
    u <- u * object$draws[["tau[1]"]]
  }
  # Profiles are prepared once, not once per profile.
  profiles <- if (!is.null(targets[["row"]])) {
    .conditional_profiles(object, newdata)$X
  }
  lapply(seq_len(nrow(targets)), function(t) {
    pop <- targets$pop[[t]]
    rows <- if (!is.null(profiles)) {
      list(x = profiles[targets$row[[t]], , drop = FALSE], w = 1)
    } else if (is.na(pop) || anyNA(units$mu)) {
      .target_rows(object, pop, newdata)
    }
    lapply(seq_len(nrow(units)), function(j) {
      unit <- units[j, ]
      if (!is.na(unit$mu) && !is.na(pop)) {
        return(.program_means(object, unit$mu, pop))
      }
      a <- .unit_intercept(object, unit)
      beta <- .group_slopes(object, unit$group)
      if (identical(study_effect, "mean")) {
        return(.between_study_mean(object, a, beta, rows))
      }
      if (!is.null(u)) a <- a + u[, j]
      m <- .standardize_rows(object, a, beta, rows)
      if (eta && nrow(rows$x) == 1L) {
        m$eta <- as.vector(a + beta %*% t(rows$x))
      }
      m
    })
  })
}

#' The hierarchical option of an estimand, or `NULL` without a hierarchy
#' @param study_effect The caller's choice, or `NULL` when not given.
#' @noRd
.resolve_study_effect <- function(object, study_effect, choices) {
  if (!isTRUE(object$layout$hierarchical)) {
    if (!is.null(study_effect)) {
      stop(sprintf(paste0("`study_effect` applies to hierarchical intercepts; ",
                          "this fit has intercepts = \"%s\"."),
                   object$layout$intercepts), call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(study_effect)) return("typical")
  .validate_choice(study_effect, choices, "study_effect")
}

#' A standardized mean on the fitted link scale
#'
#' The link of the mean, `g(m)`: the log odds, probit or complementary
#' log-log of a probability from its two logs, the log of a mean or rate
#' under the log link, the mean itself under the identity link. At one
#' covariate profile and a fixed or drawn intercept this is the linear
#' predictor, which `m$eta` then carries exactly.
#' @param m A `.standardize_rows()` list.
#' @noRd
.link_scale <- function(object, m) {
  if (!is.null(m$eta)) return(m$eta)
  if (object$family == "binomial") {
    return(.binary_link_from_logs(m$log, m$log_q, object$link))
  }
  m$log %||% m$mean
}

#' The type and hierarchical option of a prediction of the second shape
#' @param study_effect,seed The caller's values, or `NULL` when not given.
#' @return A list: `type` and `study_effect` (`NULL` without a hierarchy).
#' @noRd
.prediction_options <- function(object, type, study_effect, seed) {
  type <- .validate_choice(type %||% "response", c("response", "link"),
                           "type")
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  new_study <- isTRUE(study_effect %in% c("new", "new_shared"))
  if (!is.null(seed) && !new_study) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  list(type = type, study_effect = study_effect)
}

#' Means of every unit in every target, as draws and their labels
#'
#' Shared by [predict()] (targets are populations) and
#' [conditional_predict()] (targets are covariate profiles).
#' @param type,study_effect From `.prediction_options()`.
#' @param seed The caller's seed, or `NULL`.
#' @param by The column of the labels that names each target, and the
#'   column of `targets` it is read from: `c(population = "label")` or
#'   `c(profile = "row")`.
#' @param eta As in `.network_means()`.
#' @return A list: `draws` (one column per unit and target) and `labels`.
#' @noRd
.prediction_draws <- function(object, targets, newdata, type, study_effect,
                              seed, by, eta = FALSE) {
  units <- .network_units(object, study_effect)
  means <- .network_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026, eta)
  value <- function(m) if (type == "response") m$mean else .link_scale(object, m)
  j <- rep(seq_len(nrow(units)), nrow(targets))
  t <- rep(seq_len(nrow(targets)), each = nrow(units))
  variable <- sprintf("%s[%s, %s]",
                      get_family_config(object$family)$predict_prefix,
                      units$label[j], targets$label[t])
  draws <- as.data.frame(
    stats::setNames(Map(function(j, t) value(means[[t]][[j]]), j, t),
                    variable),
    check.names = FALSE
  )
  labels <- data.frame(variable = variable, study = units$study[j],
                       treatment = units$treatment[j],
                       stats::setNames(list(targets[[by]][t]), names(by)),
                       stringsAsFactors = FALSE)
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  list(draws = draws, labels = labels)
}

#' predict() for a fit of the second shape
#' @param chosen `FALSE` when the caller gave no `population`.
#' @param study_effect,seed The caller's values, or `NULL` when not given.
#' @noRd
.predict_network <- function(object, population, chosen, type, summary, probs,
                             newdata, study_effect, seed) {
  opts <- .prediction_options(object, type, study_effect, seed)
  targets <- .network_targets(object, population, chosen, newdata)
  out <- .prediction_draws(object, targets, newdata, opts$type,
                           opts$study_effect, seed, c(population = "label"))
  if (!summary) return(out$draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
                      row.names = NULL),
                "mlumr_prediction", ptype = opts$type, family = object$family)
}

#' Pooling weights of the arms of each treatment, normalized within it
#'
#' A treatment with one arm gets weight one whatever is given; one with
#' several needs a weight for each, finite, nonnegative and not all zero.
#' Weights given where every treatment has one arm change nothing, and a
#' message says so.
#' @param units `.network_units()` of arms.
#' @param weights `NULL`, `"n"` (the analyzed patients of each arm), a
#'   numeric vector named by study, or a data frame with columns
#'   `treatment`, `study` and `weight`.
#' @return Numeric, one weight per unit, summing to one within each treatment.
#' @noRd
.pool_weights <- function(units, weights) {
  several <- units$trt %in% units$trt[duplicated(units$trt)]
  arms <- function(i) paste(units$label[i], collapse = ", ")
  forms <- paste0("\"n\" (the patients of each arm), numbers named by study, ",
                  "or a data frame with columns `treatment`, `study` and ",
                  "`weight`")
  if (is.null(weights)) {
    if (any(several)) {
      stop(sprintf(paste0("Pooling the arms of a treatment needs `weights`: ",
                          "%s. No weights are chosen for you. Arms to pool: ",
                          "%s."), forms, arms(several)), call. = FALSE)
    }
    return(rep(1, nrow(units)))
  }
  if (!any(several)) {
    mlumr_message("Here each treatment has one arm, so `weights` are not ",
                  "used.")
  }
  # Weights of class integer64 are read as doubles, exactly or not at all.
  if (is.data.frame(weights)) {
    weights <- .as_double_columns(weights, "weight")
  } else if (inherits(weights, "integer64")) {
    weights <- stats::setNames(
      .as_double_columns(list(weight = weights), "weight")$weight,
      names(weights)
    )
  }
  if (identical(weights, "n")) {
    w <- units$n
    if (anyNA(w[several])) {
      stop(sprintf(paste0("The number of patients of %s is not known, so ",
                          "`weights = \"n\"` cannot pool it; give the weights ",
                          "as numbers."), arms(several & is.na(w))),
           call. = FALSE)
    }
  } else if (is.data.frame(weights)) {
    if (!all(c("treatment", "study", "weight") %in% names(weights))) {
      stop("A data frame of `weights` needs the columns `treatment`, ",
           "`study` and `weight`.", call. = FALSE)
    }
    .refuse_repeated_columns(weights, c("treatment", "study", "weight"),
                             "weights")
    if (!is.numeric(weights$weight)) {
      stop(sprintf(paste0("The `weight` column of `weights` must be numeric, ",
                          "not %s: a factor would be read as its level ",
                          "codes."), class(weights$weight)[[1L]]),
           call. = FALSE)
    }
    key <- paste(weights$treatment, weights$study, sep = "\r")
    unit_key <- paste(units$treatment, units$study, sep = "\r")
    if (anyDuplicated(key)) {
      stop("`weights` names an arm twice.", call. = FALSE)
    }
    if (!all(key %in% unit_key)) {
      bad <- !key %in% unit_key
      stop(sprintf("`weights` names arms this fit does not have: %s.",
                   paste(sprintf("%s (%s)", weights$study[bad],
                                 weights$treatment[bad]), collapse = ", ")),
           call. = FALSE)
    }
    w <- as.numeric(weights$weight)[match(unit_key, key)]
  } else if (is.numeric(weights) && !is.null(names(weights))) {
    if (anyDuplicated(names(weights)) || any(!nzchar(names(weights)))) {
      stop("`weights` must name each study once.", call. = FALSE)
    }
    unknown <- setdiff(names(weights), units$study)
    if (length(unknown)) {
      stop(sprintf("`weights` names studies this fit does not have: %s.",
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    w <- unname(as.numeric(weights)[match(units$study, names(weights))])
  } else {
    stop(sprintf("`weights` must be %s.", forms), call. = FALSE)
  }
  w[!several] <- 1
  if (anyNA(w)) {
    stop(sprintf("`weights` gives no weight for %s.", arms(is.na(w))),
         call. = FALSE)
  }
  if (any(!is.finite(w) | w < 0)) {
    stop("`weights` must be finite and nonnegative.", call. = FALSE)
  }
  top <- stats::ave(w, units$trt, FUN = max)
  if (any(top <= 0)) {
    stop(sprintf("The weights of %s are all zero.",
                 paste(unique(units$treatment[top <= 0]), collapse = ", ")),
         call. = FALSE)
  }
  # Scaled by the largest first: a sum of very large weights overflows.
  w <- w / top
  w / stats::ave(w, units$trt, FUN = sum)
}

#' A standardized mean on the scale an effect is averaged on
#'
#' `link_effect` reads the mean on the fitted link, which
#' [conditional_effects()] adds to each mean as `link` (`.link_scale()`).
#' @noRd
.effect_scale <- function(m, effect) {
  switch(effect, lor = m$log - m$log_q, rr = m$log, link_effect = m$link,
         m$mean)
}

#' Is a weighted score on an effect's scale kept as a log?
#'
#' A difference of means whose logs are kept (`rd`; `md` and the `smd` it
#' divides under the log link) is formed from logs, so the score of such a
#' set is the log of its weighted mean.
#' @param m A list of `.standardize_rows()` lists.
#' @noRd
.score_on_log <- function(m, effect) {
  effect %in% c("rd", "md", "smd") && !is.null(m[[1L]]$log)
}

#' Weighted score of a set of units on an effect's scale, per draw
#'
#' `sum_j w_j h(m_j)`, the weights summing to one; under `.score_on_log()`
#' the log of `sum_j w_j m_j`, kept as a log by `.log_wmean_exp_rows()` so a
#' mean too large to represent still has a finite score. An arm of weight
#' zero is left out, whatever its mean. The contrasts of
#' `marginal_effects()` and the ranks of `posterior_ranks()` are formed from
#' this score.
#' @param m A list of `.standardize_rows()` lists, one per unit.
#' @param w Their weights.
#' @noRd
.network_score <- function(m, w, effect) {
  m <- m[w > 0]
  w <- w[w > 0]
  if (.score_on_log(m, effect)) {
    if (length(m) == 1L) return(m[[1L]]$log)
    n <- length(m[[1L]]$log)
    l <- matrix(vapply(m, `[[`, numeric(n), "log"), nrow = n)
    return(.log_wmean_exp_rows(l, w))
  }
  Reduce(`+`, Map(function(mj, wj) wj * .effect_scale(mj, effect), m, w))
}

#' Contrast of two weighted sets of units on an effect's scale, per draw
#'
#' `sum_j a_j h(m_j) - sum_l b_l h(m_l)`, each set's weights summing to one
#' (one unit with weight one for a contrast of two arms). A difference of
#' means whose logs are kept is formed from the logs of the two weighted
#' means by `.exp_difference_logs()`, as for a two-treatment fit, so two
#' means too large to represent still have a finite difference.
#' @param ma,mb Lists of `.standardize_rows()` lists, one per unit.
#' @param wa,wb Their weights.
#' @noRd
.network_contrast <- function(ma, mb, wa, wb, effect) {
  a <- .network_score(ma, wa, effect)
  b <- .network_score(mb, wb, effect)
  if (.score_on_log(ma, effect)) return(.exp_difference_logs(a, b))
  a - b
}

#' Standardized mean difference of a pair of units in one target
#'
#' The mean difference over the residual SD, or over the outcome SD the
#' model implies in the target pooled over the two units, as
#' `.smd_from_md()` forms it for a two-treatment fit.
#' @param logs Under the log link, the two units' log means (see
#'   `.smd_scaled_md()`).
#' @noRd
.network_smd <- function(object, md, unit_a, unit_b, rows, standardize_by,
                         logs = NULL) {
  .require_draw_columns(object$draws, "sigma", "standardized mean difference")
  sigma <- object$draws$sigma
  if (identical(standardize_by, "residual")) return(md / sigma)
  params <- list(is_relaxed = TRUE,
                 mu_index = .unit_intercept(object, unit_a),
                 mu_comparator = .unit_intercept(object, unit_b),
                 beta_index = .group_slopes(object, unit_a$group),
                 beta_comparator = .group_slopes(object, unit_b$group))
  sds <- .smd_outcome_sd(params, rows$x, rows$w, object$link,
                         list(index = sigma, comparator = sigma))
  md <- .smd_scaled_md(md, sds$log_scale, logs)
  md / .smd_hypot(sds$index, sds$comparator)
}

#' The hierarchical option and the pooling of a contrast of the second shape
#'
#' @param study_effect The caller's value, or `NULL` when not given.
#' @param predictor The function that offers a new study, for the message.
#' @return A list: `study_effect` (`NULL` without a hierarchy) and `pooled`.
#' @noRd
.contrast_options <- function(object, study_effect, pool, weights, predictor) {
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("A new study is a prediction: use ", predictor, "(study_effect = \"",
         study_effect, "\").", call. = FALSE)
  }
  study_effect <- .resolve_study_effect(object, study_effect,
                                        c("typical", "mean", "observed"))
  pool <- .validate_choice(pool, c("none", "treatment"), "pool")
  if (pool == "none" && !is.null(weights)) {
    stop("`weights` apply with pool = \"treatment\".", call. = FALSE)
  }
  list(study_effect = study_effect, pooled = pool == "treatment")
}

#' Units of a contrast of the second shape and their pooling weights
#'
#' @return A list: `units` (`.network_units()`), `w` (`.pool_weights()`, or
#'   `NULL` unpooled) and `table` (the weights by treatment and study, or
#'   `NULL`).
#' @noRd
.contrast_units <- function(object, study_effect, pooled, weights) {
  units <- .network_units(object, study_effect)
  if (!pooled) return(list(units = units, w = NULL, table = NULL))
  if (anyNA(units$study)) {
    stop("`pool` pools the arms of each treatment's studies, but these ",
         "estimands have one value per treatment already.", call. = FALSE)
  }
  w <- .pool_weights(units, weights)
  list(units = units, w = w,
       table = data.frame(treatment = units$treatment, study = units$study,
                          weight = w, stringsAsFactors = FALSE))
}

#' Contrasts of every pair of treatments in every target, per draw
#'
#' For each effect, target and pair of treatments (the earlier in the data
#' against the later, `h(A) - h(B)` on the effect's scale `h`), one contrast
#' per pair of their units, or with weights the contrast of the weighted
#' scores `sum_j a_j h(mu_j) - sum_l b_l h(mu_l)`, which equals the
#' pair-weighted average of the unit contrasts with weights `a_j b_l`.
#' Shared by [marginal_effects()] (targets are populations) and
#' [conditional_effects()] (targets are covariate profiles).
#' @param means `.network_means()` of `units` in `targets`.
#' @param w Pooling weights, or `NULL` for one contrast per pair of units.
#' @param by As in `.prediction_draws()`.
#' @param finish `function(eff, t, ia, ib, diff)`: the reported value of a
#'   difference `diff` on the effect's scale in target `t`, between the units
#'   `ia` and `ib` (one each unpooled; every unit of each treatment pooled).
#' @return A list: `draws` (one column per contrast) and `labels`.
#' @noRd
.contrast_draws <- function(object, units, targets, means, effects, w,
                            study_effect, by, finish) {
  pooled <- !is.null(w)
  pairs <- utils::combn(seq_len(nrow(object$data$treatments)), 2L)
  averaged_on <- c(lor = "log odds", rd = "probability",
                   rr = if (object$family == "binomial") "log probability" else
                     "log rate",
                   md = "mean", smd = "mean",
                   hr = "log hazard ratio", tr = "log time ratio",
                   exp_delta_eta = "linear predictor",
                   rmstd = "RMST", rmstr = "log RMST",
                   link_effect = if (identical(object$link, "logit")) {
                     "log odds"
                   } else {
                     paste(object$link, "of the probability")
                   })

  cells <- list()
  for (eff in effects) {
    for (t in seq_len(nrow(targets))) {
      diff_of <- function(ia, ib, wa, wb) {
        .network_contrast(means[[t]][ia], means[[t]][ib], wa, wb, eff)
      }
      for (p in seq_len(ncol(pairs))) {
        ia <- which(units$trt == pairs[1L, p])
        ib <- which(units$trt == pairs[2L, p])
        if (pooled) {
          pair <- list(list(a = ia, b = ib,
                            diff = diff_of(ia, ib, w[ia], w[ib])))
        } else {
          grid <- expand.grid(b = ib, a = ia)
          pair <- Map(function(a, b) {
            list(a = a, b = b, diff = diff_of(a, b, 1, 1))
          }, grid$a, grid$b)
        }
        for (cell in pair) {
          value <- finish(eff, t, cell$a, cell$b, cell$diff)
          ua <- cell$a[[1L]]
          ub <- cell$b[[1L]]
          a <- if (pooled) units$treatment[[ua]] else units$label[[ua]]
          b <- if (pooled) units$treatment[[ub]] else units$label[[ub]]
          contrast <- sprintf("%s vs %s", a, b)
          cells[[length(cells) + 1L]] <- list(
            value = value,
            label = data.frame(
              variable = sprintf("%s[%s, %s]", eff, contrast,
                                 targets$label[[t]]),
              effect = toupper(eff),
              treatment_a = units$treatment[[ua]],
              study_a = if (pooled) NA_character_ else units$study[[ua]],
              treatment_b = units$treatment[[ub]],
              study_b = if (pooled) NA_character_ else units$study[[ub]],
              contrast = contrast,
              stats::setNames(list(targets[[by]][[t]]), names(by)),
              stringsAsFactors = FALSE
            )
          )
        }
      }
    }
  }
  labels <- do.call(rbind, lapply(cells, `[[`, "label"))
  if (pooled) labels$averaged_on <- unname(averaged_on[tolower(labels$effect)])
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  draws <- as.data.frame(stats::setNames(lapply(cells, `[[`, "value"),
                                         labels$variable),
                         check.names = FALSE)
  list(draws = draws, labels = labels)
}

#' marginal_effects() for a fit of the second shape
#'
#' The contrasts of `.contrast_draws()` in each target population; a ratio
#' is `exp` of its difference of logs, and an SMD divides its mean
#' difference by `.network_smd()`.
#' @noRd
.marginal_effects_network <- function(object, population, chosen, effect,
                                      summary, probs, newdata, standardize_by,
                                      pool, weights, study_effect) {
  family <- object$family
  cfg <- get_family_config(family)
  valid <- c("all", cfg$effect_measures)
  if (!effect %in% valid) {
    stop(sprintf("For %s family, `effect` must be one of: %s", family,
                 paste(valid, collapse = ", ")), call. = FALSE)
  }
  opts <- .contrast_options(object, study_effect, pool, weights, "predict")
  study_effect <- opts$study_effect
  smd_sd <- effect == "smd" && standardize_by == "pooled"
  if (smd_sd && identical(study_effect, "mean")) {
    stop("The outcome SD over the between-study distribution is not formed, ",
         "so an SMD of the mean over studies takes ",
         "standardize_by = \"residual\".", call. = FALSE)
  }
  targets <- .network_targets(object, population, chosen, newdata)
  set <- .contrast_units(object, study_effect, opts$pooled, weights)
  units <- set$units
  means <- .network_means(object, units, targets, newdata, study_effect)
  effects <- if (effect == "all") setdiff(cfg$effect_measures, "smd") else effect
  rows <- if (effect == "smd") {
    lapply(targets$pop, function(p) .target_rows(object, p, newdata))
  }
  finish <- function(eff, t, ia, ib, diff) {
    if (eff == "rr") return(exp(diff))
    if (eff != "smd") return(diff)
    several <- smd_sd && opts$pooled && identical(object$link, "log") &&
      (length(ia) > 1L || length(ib) > 1L)
    if (several && nrow(unique(rows[[t]]$x)) == 1L) {
      # Without spread between the target's profiles the outcome SD of every
      # arm is the residual SD.
      standardize_by <- "residual"
    } else if (several) {
      stop("A pooled SMD needs one divisor for every pair of arms it ",
           "pools, but under the log link the outcome SD of an arm ",
           "depends on its intercept. Use standardize_by = ",
           "\"residual\", effect = \"md\", or pool = \"none\".",
           call. = FALSE)
    }
    a <- ia[[1L]]
    b <- ib[[1L]]
    .network_smd(object, diff, units[a, ], units[b, ], rows[[t]],
                 standardize_by, logs = list(means[[t]][[a]]$log,
                                             means[[t]][[b]]$log))
  }
  out <- .contrast_draws(object, units, targets, means, effects, set$w,
                         study_effect, c(population = "label"), finish)
  draws <- out$draws
  smd_by <- if (effect == "smd") standardize_by
  attr(draws, "standardize_by") <- smd_by
  attr(draws, "weights") <- set$table
  if (!summary) return(draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(draws, probs),
                      row.names = NULL),
                "mlumr_marginal_effects", family = family,
                standardize_by = smd_by, weights = set$table)
}

#' Print marginal effects, with the pooling weights when there are any
#'
#' The table prints as a data frame; contrasts pooled over the arms of each
#' treatment are followed by the normalized weights they used.
#' @param x A `marginal_effects()` result.
#' @param ... Passed to the data frame method.
#' @return `x`, invisibly.
#' @method print mlumr_marginal_effects
#' @export
#' @noRd
print.mlumr_marginal_effects <- function(x, ...) {
  NextMethod()
  w <- attr(x, "weights")
  if (!is.null(w)) {
    cat("\nPooling weights, normalized within each treatment:\n")
    print(w, row.names = FALSE)
  }
  .print_rate_row_table(attr(x, "rate_row_weights"), lead = TRUE)
  .print_calibration(x)
  invisible(x)
}
