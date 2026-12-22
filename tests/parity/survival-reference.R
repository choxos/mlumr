# Shared by survival-consolidation-gate.R, build-consolidation-cases.R and
# survival-rstan-check.R: the survival models written in R from their
# definitions. Not a test file.
#
# Source layout-reference.R first: the intercepts, slopes and their priors
# come from there (coefficients_of(), log_prior_intercepts(),
# log_prior_slopes(), eta_under(), log_prior_positive()), so survival forms
# its linear predictors exactly as the other families do and never reads the
# design `Xq_*`.
#
# The model is written in the layout's terms: intercepts `mu`, slope groups,
# shape groups (`aux_group_of_mu`), populations of patients or of aggregate
# arms with arm weights, and effects (`effect_mu`, `effect_ref`,
# `effect_pop`). The programs of mlumr 0.2.2 take two-treatment data without
# those fields, so `survival_layout()` derives them from the two-treatment
# list; a data list that already carries them is used as it is.
#
# Parametric kernels are the package's own R mirrors of the Stan dispatch
# (`.r_log_surv()`, `.r_log_haz()`, `.r_log_density()` in
# R/conditional_effects.R), read from the source file so that this file never
# loads mlumr. From them the reference composes the four censoring statuses
# and the delayed entry conditioning. The flexible kernel is the cumulative
# hazard `ib %*% scoef` and the hazard `b %*% scoef` on the bases R sends.
#
# Shape regression (`n_aux_cov > 0`): a row's shapes are its group's times
# exp(z' beta_aux), z its centered covariates `aux_cov` (the patient's, or
# each integration point's), and the generalized gamma's second shape with
# beta_aux2; the flexible baseline's coefficients are the softmax of the
# group's log-ratio coefficients plus z' beta_aux, each row of beta_aux the
# random walk cumsum(u_beta_aux[c, ] * w) * sigma_beta_aux[c] / aux_cov_sd[c]
# on the weights of the first group (every group has the same knots).

if (!exists("coefficients_of", mode = "function")) {
  stop("Source layout-reference.R before survival-reference.R.")
}
local({
  mirrors <- new.env()
  sys.source(file.path(parity_dir, "..", "..", "R", "conditional_effects.R"),
             envir = mirrors)
  for (f in c(".r_log_surv", ".r_log_haz", ".r_log_density")) {
    assign(f, get(f, mirrors), envir = globalenv())
  }
})

# The log cumulative hazard of the distributions whose survival is
# exp(-exp(log H)) (dist 1 to 5).
.r_log_cumhaz_ref <- function(dist, t, eta, aux) {
  lt <- log(t)
  switch(as.character(dist),
         `1` = lt + eta, `2` = aux * lt + eta,
         `3` = eta - log(aux) + aux * t + log(-expm1(-aux * t)),
         `4` = lt - eta, `5` = aux * (lt - eta))
}

log_sum_exp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}
log1m_exp <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
log_diff_exp <- function(a, b) a + log1m_exp(b - a)

# Log CDF. For the five closed-form families it is the complement of the
# survival, which they compute without loss; for the others it is the lower
# tail itself, finite where the survival rounds to one.
log_cdf <- function(dist, t, eta, aux, aux2) {
  if (dist <= 5L) return(log1m_exp(.r_log_surv(dist, t, eta, aux, aux2)))
  if (dist == 6L) return(stats::pnorm((log(t) - eta) / aux, log.p = TRUE))
  if (dist == 7L) {
    z <- -aux * (log(t) - eta)
    return(-(pmax(z, 0) + log1p(exp(-abs(z)))))
  }
  if (dist == 8L) {
    log_x <- log(t) - eta
    k <- aux
  } else {
    log_x <- log(aux2) + (log(t) - eta) / (aux * sqrt(aux2))
    k <- aux2
  }
  # Where x underflows, the leading term of the series.
  ifelse(log_x < -700, k * log_x - lgamma(k + 1),
         stats::pgamma(exp(log_x), shape = k, log.p = TRUE))
}
# Log P(l < T <= u), on whichever tail is away from one.
log_interval <- function(dist, u, l, eta, aux, aux2) {
  if (l == 0) return(log_cdf(dist, u, eta, aux, aux2))
  lower_tail <- log_cdf(dist, u, eta, aux, aux2) < -log(2)
  ifelse(lower_tail,
         log_diff_exp(log_cdf(dist, u, eta, aux, aux2),
                      log_cdf(dist, l, eta, aux, aux2)),
         log_diff_exp(.r_log_surv(dist, l, eta, aux, aux2),
                      .r_log_surv(dist, u, eta, aux, aux2)))
}

# Log likelihood of one parametric observation at the linear predictors
# `eta` (a vector over integration points). Status 0 right-censored, 1 event,
# 2 left-censored, 3 interval-censored (lower bound `start`); an entry time
# `delay` above zero conditions on survival to it.
parametric_ll <- function(dist, time, start, delay, status, eta, aux, aux2) {
  log_s <- function(t) .r_log_surv(dist, t, eta, aux, aux2)
  entry <- if (delay > 0) log_s(delay) else 0
  switch(status + 1L,
         log_s(time) - entry,
         if (delay > 0) {
           .r_log_haz(dist, time, eta, aux, aux2) + log_s(time) - entry
         } else {
           .r_log_density(dist, time, eta, aux, aux2)
         },
         log_interval(dist, time, delay, eta, aux, aux2) - entry,
         log_interval(dist, time, start, eta, aux, aux2) - entry)
}

# The same for the flexible baseline: the row's bases `b` (hazard) and `ib`,
# `ib_start`, `ib_delay` (cumulative hazard at the time, the interval's
# lower bound and the entry), and the shape group's coefficients.
mspline_ll <- function(b, ib, ib_start, ib_delay, status, eta, scoef) {
  increment <- function(upper, lower) max(sum((upper - lower) * scoef), 0)
  H <- function(dh) mspline_cumhaz(dh, eta)
  h_et <- H(increment(ib, ib_delay))
  switch(status + 1L,
         -h_et,
         log(sum(b * scoef)) + eta - h_et,
         log1m_exp(-h_et),
         -H(increment(ib_start, ib_delay)) + log1m_exp(-H(increment(ib, ib_start))))
}

# ---- layout ------------------------------------------------------------------

is_mspline <- function(d) !is.null(d$n_scoef)
nonexp <- function(d) !is_mspline(d) && !(d$dist %in% c(1L, 4L))
is_gengamma <- function(d) !is_mspline(d) && d$dist == 9L

# The layout of a two-treatment data list: intercept 1 the index treatment
# (every patient), intercept 2 the comparator (every aggregate arm); one slope
# group under SPFA, one per treatment relaxed; shape group 1 the index study
# and group `n_strata` the comparator; population 1 the patients and
# population 2 the aggregate arms, each weighted by its patients (its rows,
# a row standing for `agd_count` tied rows counted that many times); effect
# e the index treatment against the comparator in population e.
survival_layout <- function(d) {
  if (!is.null(d$aux_group_of_mu)) return(d)
  # Both models receive the comparator slope prior; the relaxed one has a
  # second slope vector in its design.
  n_cov <- d$n_cov
  relaxed <- d$nB == 2L + 2L * n_cov
  slope_rows <- if (relaxed) 2L else 1L
  prior_rows <- function(index, comparator) {
    matrix(c(index, if (relaxed) comparator), slope_rows, n_cov, byrow = TRUE)
  }
  fields <- list(
    hierarchical = 0L, n_mu = 2L, n_slope = slope_rows,
    n_slope_par = slope_rows * n_cov,
    slope_of_mu = if (relaxed) 1:2 else c(1L, 1L),
    slope_map = matrix(seq_len(slope_rows * n_cov), slope_rows, n_cov,
                       byrow = TRUE),
    mu_ipd = rep(1L, d$n_ipd), mu_agd = rep(2L, d$n_agd_rows),
    n_aux_group = d$n_strata, aux_group_of_mu = c(1L, d$n_strata),
    n_trt = 2L, trt_of_mu = 1:2,
    n_pop = 2L, pop_ipd = rep(1L, d$n_ipd), pop_agd = rep(2L, d$n_agd_rows),
    agd_row_weight = as.numeric(tabulate(
      rep(d$agd_arm, if (is.null(d$agd_count)) 1L else d$agd_count),
      d$n_agd_rows
    )),
    n_effect = 2L, effect_mu = c(1L, 1L), effect_ref = c(2L, 2L),
    effect_pop = 1:2,
    n_delta = if (relaxed) 1L else 0L, delta_slope = if (relaxed) 1L,
    delta_ref = if (relaxed) 2L,
    prior_slope_mean = prior_rows(d$prior_beta_mean,
                                  d$prior_beta_comparator_mean),
    prior_slope_sd = prior_rows(d$prior_beta_sd, d$prior_beta_comparator_sd),
    prior_slope_dist = c(d$prior_beta_dist,
                         if (relaxed) d$prior_beta_comparator_dist),
    prior_slope_df = c(d$prior_beta_df,
                       if (relaxed) d$prior_beta_comparator_df)
  )
  utils::modifyList(d, fields)
}

# Each shape group's bases on the prediction and RMST grids, as a list of
# matrices by group. The layout program's data carry them as arrays whose
# first index is the group (`pred_basis_group` and its companions); in
# two-treatment data without them group 1 has the index study's and the last
# group the comparator's.
group_bases <- function(d) {
  if (!is.null(d$pred_basis_group)) {
    by_group <- function(a) lapply(seq_len(dim(a)[1L]), function(g) slice(a, g))
    return(list(pred = by_group(d$pred_basis_group),
                pred_i = by_group(d$pred_ibasis_group),
                rmst_i = by_group(d$rmst_ibasis_group)))
  }
  pick <- function(index, comparator) {
    list(index, comparator)[c(1L, rep(2L, d$n_aux_group - 1L))]
  }
  list(pred = pick(d$pred_basis, d$pred_basis_cmp),
       pred_i = pick(d$pred_ibasis, d$pred_ibasis_cmp),
       rmst_i = pick(d$rmst_ibasis, d$rmst_ibasis_cmp))
}

# ---- parameters --------------------------------------------------------------

# Unconstrained parameters in the programs' order: `beta_tilde` (the slope
# parameters alone with hierarchical intercepts), then the shapes of each
# group (parametric: the shape, then the generalized gamma's second shape,
# each on the log scale; flexible: the random walk innovations by group, then
# the log smoothing SD of each group), then with hierarchical intercepts
# mu_0, d_trt, log(tau) and z_mu.
shape_sizes <- function(d) {
  g <- d$n_aux_group
  if (is_mspline(d)) {
    c(u_lscoef = (d$n_scoef - 1L) * g, log_sigma_smooth = g)
  } else {
    c(log_aux = nonexp(d) * g, log_aux2 = is_gengamma(d) * g)
  }
}
n_beta_tilde <- function(d) if (hierarchical(d)) d$n_slope_par else d$nB
# The shape regression's parameters, after every other one.
n_aux_cov <- function(d) d$n_aux_cov %||% 0L
aux_reg_sizes <- function(d) {
  n <- n_aux_cov(d)
  if (!n) return(integer(0))
  if (is_mspline(d)) {
    c(u_beta_aux = n * (d$n_scoef - 1L), log_sigma_beta_aux = n)
  } else {
    c(beta_aux = n, beta_aux2 = is_gengamma(d) * n)
  }
}
hierarchical_sizes <- function(d) {
  if (!hierarchical(d)) return(integer(0))
  c(mu_0 = 1L, d_trt = d$n_trt - 1L, log_tau = 1L, z_mu = d$n_mu)
}
n_survival_unconstrained <- function(d) {
  d <- survival_layout(d)
  n_beta_tilde(d) + sum(shape_sizes(d)) + sum(hierarchical_sizes(d)) +
    sum(aux_reg_sizes(d))
}
split_survival <- function(d, u) {
  sizes <- c(beta_tilde = n_beta_tilde(d), shape_sizes(d),
             hierarchical_sizes(d), aux_reg_sizes(d))
  parts <- split(u, factor(rep(names(sizes), sizes), levels = names(sizes)))
  if (hierarchical(d)) parts$tau <- exp(parts$log_tau)
  g <- d$n_aux_group
  if (is_mspline(d)) {
    parts$u_lscoef <- matrix(parts$u_lscoef, d$n_scoef - 1L, g)
    parts$sigma_smooth <- exp(parts$log_sigma_smooth)
    lscoef <- vapply(seq_len(g), function(s) {
      cumsum(parts$u_lscoef[, s] * d$lscoef_weights[, s]) *
        parts$sigma_smooth[s] + d$lscoef_prior_mean[, s]
    }, numeric(d$n_scoef - 1L))
    parts$lscoef <- matrix(lscoef, d$n_scoef - 1L, g)
    parts$scoef <- apply(rbind(0, parts$lscoef), 2L, function(x) {
      exp(x - log_sum_exp(x))
    })
    parts$scoef <- matrix(parts$scoef, d$n_scoef, g)
  } else {
    parts$aux <- if (nonexp(d)) exp(parts$log_aux) else rep(1, g)
    parts$aux2 <- if (is_gengamma(d)) exp(parts$log_aux2) else rep(1, g)
  }
  n <- n_aux_cov(d)
  if (n && is_mspline(d)) {
    k <- d$n_scoef - 1L
    parts$u_beta_aux <- matrix(parts$u_beta_aux, n, k)
    parts$sigma_beta_aux <- exp(parts$log_sigma_beta_aux)
    parts$beta_aux <- matrix(t(vapply(seq_len(n), function(c) {
      cumsum(parts$u_beta_aux[c, ] * d$lscoef_weights[, 1L]) *
        parts$sigma_beta_aux[c] / d$aux_cov_sd[c]
    }, numeric(k))), n, k)
  } else if (n && is.null(parts$beta_aux2)) {
    parts$beta_aux2 <- numeric(0)
  }
  parts
}

# The shapes of covariate rows X (centered, all of the model's covariates)
# under shape group g: parametric `aux` and `aux2`, one per row (or the
# group's alone without shape regression); flexible `scoef`, one column per
# row.
point_shapes <- function(d, parts, g, X) {
  n <- n_aux_cov(d)
  Z <- X[, d$aux_cov, drop = FALSE]
  if (is_mspline(d)) {
    if (!n) return(list(scoef = matrix(parts$scoef[, g], d$n_scoef, nrow(X))))
    shift <- Z %*% parts$beta_aux
    S <- vapply(seq_len(nrow(X)), function(i) {
      x <- c(0, parts$lscoef[, g] + shift[i, ])
      exp(x - log_sum_exp(x))
    }, numeric(d$n_scoef))
    return(list(scoef = matrix(S, d$n_scoef), regressed = TRUE))
  }
  if (!n) return(list(aux = parts$aux[g], aux2 = parts$aux2[g]))
  aux2 <- if (is_gengamma(d)) {
    parts$aux2[g] * exp(drop(Z %*% parts$beta_aux2))
  } else {
    rep(parts$aux2[g], nrow(X))
  }
  list(aux = parts$aux[g] * exp(drop(Z %*% parts$beta_aux)), aux2 = aux2,
       regressed = TRUE)
}

# ---- log density -------------------------------------------------------------

# The components of the log prior, the program's own last: the shapes, the
# second shapes and the shape regression, or for a flexible baseline the
# smoothing SDs and those of the shape regression.
survival_prior_parts <- function(d, parts, co) {
  n <- n_aux_cov(d)
  if (is_mspline(d)) {
    own <- c(
      smooth = sum(log_prior_positive(parts$sigma_smooth, d, "sigma_smooth")),
      aux_reg = if (n) {
        sum(log_prior_positive(parts$sigma_beta_aux, d, "aux_reg_smooth"))
      }
    )
  } else {
    own <- c(
      aux = if (nonexp(d)) sum(log_prior_positive(parts$aux, d, "aux")),
      aux2 = if (is_gengamma(d)) sum(log_prior_positive(parts$aux2, d, "aux2")),
      aux_reg = if (n) {
        log_prior(c(parts$beta_aux, if (is_gengamma(d)) parts$beta_aux2),
                  d$prior_aux_reg_location / d$aux_cov_sd,
                  d$prior_aux_reg_scale / d$aux_cov_sd, d$prior_aux_reg_dist,
                  d$prior_aux_reg_df)
      }
    )
  }
  prior_parts(d, parts, co, own)
}

# Terms of the log density at unconstrained point u: the priors, then one
# entry per patient and per aggregate row (pseudo-individual or tied group of
# them, before its multiplicity).
survival_terms <- function(d, u) {
  d <- survival_layout(d)
  parts <- split_survival(d, u)
  co <- coefficients_of(d, parts)
  prior <- log_prior_intercepts(d, parts, co) + log_prior_slopes(d, co)
  if (is_mspline(d)) {
    prior <- prior + sum(stats::dnorm(parts$u_lscoef, log = TRUE)) +
      sum(log_prior_positive(parts$sigma_smooth, d, "sigma_smooth"))
  } else {
    if (nonexp(d)) prior <- prior + sum(log_prior_positive(parts$aux, d, "aux"))
    if (is_gengamma(d)) {
      prior <- prior + sum(log_prior_positive(parts$aux2, d, "aux2"))
    }
  }
  n <- n_aux_cov(d)
  if (n && is_mspline(d)) {
    prior <- prior + sum(stats::dnorm(parts$u_beta_aux, log = TRUE)) +
      sum(log_prior_positive(parts$sigma_beta_aux, d, "aux_reg_smooth"))
  } else if (n) {
    reg_prior <- function(b) {
      log_prior(b, d$prior_aux_reg_location / d$aux_cov_sd,
                d$prior_aux_reg_scale / d$aux_cov_sd, d$prior_aux_reg_dist,
                d$prior_aux_reg_df)
    }
    prior <- prior + reg_prior(parts$beta_aux)
    if (is_gengamma(d)) prior <- prior + reg_prior(parts$beta_aux2)
  }
  # Row i of source `src` ("ipd" or "agd") at linear predictors `eta`.
  row_ll <- function(row) {
    i <- row$i
    src <- row$src
    status <- d[[paste0(src, "_status")]][i]
    sh <- point_shapes(d, parts, row$g, row$X)
    if (is_mspline(d)) {
      basis <- function(stem, suffix = "") {
        d[[paste0(stem, "_", src, suffix)]][i, ]
      }
      if (!isTRUE(sh$regressed)) {
        return(mspline_ll(basis("b"), basis("ib"), basis("ib", "_start"),
                          basis("ib", "_delay"), status, row$eta,
                          parts$scoef[, row$g]))
      }
      vapply(seq_along(row$eta), function(m) {
        mspline_ll(basis("b"), basis("ib"), basis("ib", "_start"),
                   basis("ib", "_delay"), status, row$eta[m], sh$scoef[, m])
      }, numeric(1))
    } else {
      time <- function(field) d[[paste0(src, "_", field)]][i]
      parametric_ll(d$dist, time("time"), time("start_time"),
                    time("delay_time"), status, row$eta, sh$aux, sh$aux2)
    }
  }
  rows <- survival_rows(d, co)
  ipd <- vapply(rows$ipd, row_ll, numeric(1))
  agd <- vapply(rows$agd, function(row) {
    log_sum_exp(row_ll(row)) - log(d$n_int)
  }, numeric(1))
  list(prior = prior, ipd = ipd, agd = agd)
}

# Each likelihood row's linear predictors (one per integration point for an
# aggregate row) and shape group, given the coefficients `co`.
survival_rows <- function(d, co) {
  row <- function(src, i, a, X) {
    list(src = src, i = i, eta = eta_under(d, co, a, X),
         g = d$aux_group_of_mu[a], X = X)
  }
  list(ipd = lapply(seq_len(d$n_ipd), function(i) {
    row("ipd", i, d$mu_ipd[i], d$X_ipd[i, , drop = FALSE])
  }), agd = lapply(seq_len(d$n_agd), function(j) {
    k <- d$agd_arm[j]
    row("agd", j, d$mu_agd[k], slice(d$X_int, k))
  }))
}

# `to_vector(u_lscoef) ~ std_normal()` is the one sampling statement of the
# programs: it leaves out the normalizing constant of each innovation.
survival_dropped <- function(d) {
  d <- survival_layout(d)
  if (!is_mspline(d)) return(0)
  -(d$n_scoef - 1L) * d$n_aux_group * log(2 * pi) / 2
}

# The log density a program reports, with or without the Jacobian of its
# positive parameters (all sampled on the log scale).
survival_lp <- function(d, u, jacobian = FALSE) {
  d <- survival_layout(d)
  terms <- survival_terms(d, u)
  lp <- terms$prior + sum(terms$ipd) +
    sum(as.numeric(d$agd_count) * terms$agd) - survival_dropped(d)
  if (jacobian) {
    shapes <- split_survival(d, u)
    lp <- lp + sum(shapes$log_aux, shapes$log_aux2, shapes$log_sigma_smooth,
                   shapes$log_tau, shapes$log_sigma_beta_aux)
  }
  lp
}

# ---- generated quantities ----------------------------------------------------

# The covariate rows of population p and the log weight of each: patients
# equally weighted, aggregate arms by `agd_row_weight` spread evenly over
# their integration points.
population_points <- function(d, p) {
  patients <- which(d$pop_ipd == p)
  if (length(patients)) {
    X <- d$X_ipd[patients, , drop = FALSE]
    return(list(X = X, lw = rep(-log(nrow(X)), nrow(X))))
  }
  arms <- which(d$pop_agd == p)
  X <- do.call(rbind, lapply(arms, function(k) slice(d$X_int, k)))
  w <- rep(d$agd_row_weight[arms] / d$n_int, each = d$n_int)
  list(X = X, lw = log(w / sum(w)))
}

# Standardized log survival and log hazard of a set of linear predictors
# with log weights `lw`, at time t, under the shape of one group.
# Flexible baseline cumulative hazard H0 exp(eta), zero where H0 is, without
# forming 0 * Inf.
mspline_cumhaz <- function(H0, eta) {
  if (length(H0) > 1L) return(ifelse(H0 == 0, 0, exp(log(H0) + eta)))
  if (H0 == 0) 0 * eta else exp(log(H0) + eta)
}
std_log_surv <- function(d, t, eta, lw, shape) {
  if (is_mspline(d)) {
    log_sum_exp(lw - mspline_cumhaz(shape$H0, eta))
  } else {
    log_sum_exp(lw + .r_log_surv(d$dist, t, eta, shape$aux, shape$aux2))
  }
}
# The standardized hazard is a ratio of two averages over the population,
# E[h S] / E[S]. Deep in the tail every S is far below one, so each log
# survival is taken relative to the largest (parametric) or to the profile
# that survives longest (flexible, where that is the smallest linear
# predictor) before the hazard is added to it; otherwise the hazard is lost
# in the rounding of a log survival of order 1e20.
std_log_haz <- function(d, t, eta, lw, shape) {
  if (is_mspline(d) && isTRUE(shape$regressed)) {
    # Each point's own baseline: survivals relative to the point with the
    # smallest cumulative hazard, H_i - H_min formed from the logs.
    lc <- ifelse(shape$H0 == 0, -Inf, log(shape$H0) + eta)
    low <- min(lc)
    rel <- ifelse(lc == low, 0, -exp(lc + log1m_exp(low - lc)))
    return(log_sum_exp(lw + log(shape$h0) + eta + rel) - log_sum_exp(lw + rel))
  }
  if (is_mspline(d)) {
    if (shape$h0 == 0) return(-Inf)
    gap <- eta - min(eta)
    rel <- ifelse(gap == 0, 0,
                  -mspline_cumhaz(shape$H0, eta + log1m_exp(-gap)))
    return(log(shape$h0) + log_sum_exp(lw + eta + rel) - log_sum_exp(lw + rel))
  }
  dist <- d$dist
  log_s <- .r_log_surv(dist, t, eta, shape$aux, shape$aux2)
  top <- max(log_s)
  # Every survival below the double range: the hazard of the profile that
  # survives longest, the limit of the standardized hazard.
  if (top == -Inf && isTRUE(shape$regressed)) {
    # With a shape per point, the hazard of the point whose survival
    # vanishes last: the smallest log cumulative hazard, from the leading
    # terms of -log S where it has no closed form.
    lt <- log(t)
    a <- rep_len(shape$aux, length(eta))
    a2 <- rep_len(shape$aux2, length(eta))
    key <- if (dist <= 5L) {
      .r_log_cumhaz_ref(dist, t, eta, a)
    } else if (dist == 6L) {
      z <- (lt - eta) / a
      log(z^2 / 2 + log(z) + log(2 * pi) / 2)
    } else if (dist == 7L) {
      u <- a * (lt - eta)
      log(pmax(u, 0) + log1p(exp(-abs(u))))
    } else {
      lx <- if (dist == 8L) lt - eta else log(a2) + (lt - eta) / (a * sqrt(a2))
      k <- if (dist == 8L) a else a2
      lx + log1p((lgamma(k) - (k - 1) * lx) * exp(-lx))
    }
    i <- which.min(key)
    return(.r_log_haz(dist, t, eta[i], a[i], a2[i]))
  }
  if (top == -Inf) {
    best <- if (dist <= 3L) which.min(eta) else which.max(eta)
    return(.r_log_haz(dist, t, eta[best], shape$aux, shape$aux2))
  }
  rel <- log_s - top
  num <- .r_log_haz(dist, t, eta, shape$aux, shape$aux2) + rel
  # An infinite hazard times a zero survival: the density.
  bad <- is.nan(num)
  at <- function(v) if (length(v) > 1L) v[bad] else v
  num[bad] <- .r_log_density(dist, t, eta[bad], at(shape$aux), at(shape$aux2)) - top
  log_sum_exp(lw + num) - log_sum_exp(lw + rel)
}

# Every generated quantity of the layout: predictions indexed by intercept,
# population and time, effects by effect and time.
survival_estimands <- function(d, u) {
  d <- survival_layout(d)
  parts <- split_survival(d, u)
  co <- coefficients_of(d, parts)
  times <- d$pred_times
  grid <- d$rmst_grid_times
  bases <- if (is_mspline(d)) group_bases(d)
  # The shape of intercept a at row r of a grid (`pred` or `rmst`), at the
  # points X of a population.
  shape_at <- function(a, r, grid_name, X) {
    g <- d$aux_group_of_mu[a]
    if (n_aux_cov(d)) {
      sh <- point_shapes(d, parts, g, X)
      if (!is_mspline(d)) return(sh)
      S <- sh$scoef
      if (grid_name == "pred") {
        return(list(H0 = drop(bases$pred_i[[g]][r, ] %*% S),
                    h0 = drop(bases$pred[[g]][r, ] %*% S), regressed = TRUE))
      }
      return(list(H0 = drop(bases$rmst_i[[g]][r, ] %*% S), regressed = TRUE))
    }
    if (!is_mspline(d)) return(list(aux = parts$aux[g], aux2 = parts$aux2[g]))
    s <- parts$scoef[, g]
    if (grid_name == "pred") {
      list(H0 = sum(bases$pred_i[[g]][r, ] * s), h0 = sum(bases$pred[[g]][r, ] * s))
    } else {
      list(H0 = sum(bases$rmst_i[[g]][r, ] * s))
    }
  }
  n_t <- length(times)
  dims <- c(d$n_mu, d$n_pop, n_t)
  surv <- haz <- cumhaz <- array(NA_real_, dims)
  log_haz <- array(NA_real_, dims)
  rmst <- matrix(NA_real_, d$n_mu, d$n_pop)
  eta_of <- list()
  for (a in seq_len(d$n_mu)) {
    for (p in seq_len(d$n_pop)) {
      pts <- population_points(d, p)
      eta <- eta_under(d, co, a, pts$X)
      eta_of[[paste(a, p)]] <- eta
      for (r in seq_len(n_t)) {
        sh <- shape_at(a, r, "pred", pts$X)
        ls <- std_log_surv(d, times[r], eta, pts$lw, sh)
        surv[a, p, r] <- exp(ls)
        cumhaz[a, p, r] <- -ls
        log_haz[a, p, r] <- std_log_haz(d, times[r], eta, pts$lw, sh)
      }
      haz[a, p, ] <- exp(log_haz[a, p, ])
      sbar <- vapply(seq_along(grid), function(r) {
        exp(std_log_surv(d, grid[r], eta, pts$lw, shape_at(a, r, "rmst", pts$X)))
      }, numeric(1))
      rmst[a, p] <- sum(0.5 * diff(grid) * (sbar[-1L] + sbar[-length(sbar)]))
    }
  }
  e_mu <- d$effect_mu
  e_ref <- d$effect_ref
  e_pop <- d$effect_pop
  loghr <- t(vapply(seq_len(d$n_effect), function(e) {
    log_haz[e_mu[e], e_pop[e], ] - log_haz[e_ref[e], e_pop[e], ]
  }, numeric(n_t)))
  # A proportional hazards scale when the distribution is one, a location
  # contrast otherwise; read from the first prediction time when the two
  # intercepts have different shapes, or the shapes depend on covariates.
  ph <- is_mspline(d) || d$dist <= 3L
  has_shape <- is_mspline(d) || nonexp(d)
  delta <- vapply(seq_len(d$n_effect), function(e) {
    a <- e_mu[e]
    r <- e_ref[e]
    p <- e_pop[e]
    lw <- population_points(d, p)$lw
    if (ph && has_shape &&
          (d$aux_group_of_mu[a] != d$aux_group_of_mu[r] || n_aux_cov(d) > 0)) {
      return(loghr[e, 1L])
    }
    ea <- eta_of[[paste(a, p)]]
    er <- eta_of[[paste(r, p)]]
    if (ph) log_sum_exp(lw + ea) - log_sum_exp(lw + er) else sum(exp(lw) * (ea - er))
  }, numeric(1))
  terms <- survival_terms(d, u)
  list(co = co, parts = parts, surv_pop = surv, haz_pop = haz,
       cumhaz_pop = cumhaz, rmst_pop = rmst, loghr = loghr, delta = delta,
       delta_conditional = co$mu[e_mu] - co$mu[e_ref],
       rmst_diff = rmst[cbind(e_mu, e_pop)] - rmst[cbind(e_ref, e_pop)],
       delta_beta = lapply(seq_len(d$n_delta %||% 0L), function(e) {
         co$beta[[d$delta_slope[e]]] - co$beta[[d$delta_ref[e]]]
       }),
       log_lik_ipd = terms$ipd, log_lik_agd = terms$agd)
}

# The same quantities under the names the two-treatment programs give them,
# with their transformed parameters: what each program variable must hold.
two_treatment_outputs <- function(d, u) {
  d <- survival_layout(d)
  est <- survival_estimands(d, u)
  co <- est$co
  parts <- est$parts
  allbeta <- if (d$qr == 1L) drop(d$R_inv %*% parts$beta_tilde) else parts$beta_tilde
  trt <- c(index = 1L, comparator = 2L)
  out <- list(allbeta = allbeta, mu_index = co$mu[1L], mu_comparator = co$mu[2L],
              eta_ipd = vapply(seq_len(d$n_ipd), function(i) {
                eta_under(d, co, d$mu_ipd[i], d$X_ipd[i, , drop = FALSE])
              }, numeric(1)),
              delta_conditional = est$delta_conditional[1L],
              log_lik_ipd = est$log_lik_ipd, log_lik_agd = est$log_lik_agd)
  if (d$n_slope == 1L) {
    out$beta <- co$beta[[1L]]
  } else {
    out$beta_index <- co$beta[[1L]]
    out$beta_comparator <- co$beta[[2L]]
    out$delta_beta <- co$beta[[1L]] - co$beta[[2L]]
  }
  g <- d$aux_group_of_mu
  if (is_mspline(d)) {
    out$u_lscoef <- parts$u_lscoef
    out$sigma_smooth <- parts$sigma_smooth
    out$lscoef <- parts$lscoef
    out$scoef <- parts$scoef
    out$scoef_idx <- parts$scoef[, g[1L]]
    out$scoef_cmp <- parts$scoef[, g[2L]]
    out$log_L_ipd <- est$log_lik_ipd
  } else {
    if (nonexp(d)) out$aux_raw <- parts$aux
    if (is_gengamma(d)) out$aux2_raw <- parts$aux2
    out$aux_val <- parts$aux[g[1L]]
    out$aux_val_cmp <- parts$aux[g[2L]]
    out$aux2_val <- parts$aux2[g[1L]]
    out$aux2_val_cmp <- parts$aux2[g[2L]]
  }
  for (pop in names(trt)) {
    p <- trt[[pop]]
    out[[paste0("delta_", pop)]] <- est$delta[p]
    out[[paste0("loghr_", pop)]] <- est$loghr[p, ]
    out[[paste0("rmst_diff_", pop)]] <- est$rmst_diff[p]
    for (tr in names(trt)) {
      a <- trt[[tr]]
      cell <- paste0("_", tr, "_", pop)
      out[[paste0("surv", cell)]] <- est$surv_pop[a, p, ]
      out[[paste0("haz", cell)]] <- est$haz_pop[a, p, ]
      out[[paste0("cumhaz", cell)]] <- est$cumhaz_pop[a, p, ]
      out[[paste0("rmst", cell)]] <- est$rmst_pop[a, p]
    }
  }
  out
}

# The same quantities under the layout programs' own names
# (mlumr_survival.stan, mlumr_survival_mspline.stan): what each of their
# variables must hold, for any number of treatments.
layout_outputs <- function(d, u) {
  d <- survival_layout(d)
  est <- survival_estimands(d, u)
  co <- est$co
  parts <- est$parts
  coef <- if (hierarchical(d)) c(co$mu, parts$beta_tilde) else parts$beta_tilde
  g <- d$aux_group_of_mu
  n_cov <- d$n_cov
  rows <- function(x) if (length(x)) do.call(rbind, x) else matrix(0, 0, n_cov)
  out <- list(
    beta_tilde = parts$beta_tilde,
    allbeta = if (d$qr == 1L) drop(d$R_inv %*% coef) else coef,
    eta_ipd = vapply(seq_len(d$n_ipd), function(i) {
      eta_under(d, co, d$mu_ipd[i], d$X_ipd[i, , drop = FALSE])
    }, numeric(1)),
    mu = co$mu, beta = rows(co$beta),
    delta_conditional = est$delta_conditional, delta = est$delta,
    delta_beta = rows(est$delta_beta),
    surv_pop = est$surv_pop, haz_pop = est$haz_pop,
    cumhaz_pop = est$cumhaz_pop, loghr = est$loghr, rmst_pop = est$rmst_pop,
    rmst_diff = est$rmst_diff,
    log_lik_ipd = est$log_lik_ipd, log_lik_agd = est$log_lik_agd
  )
  out$lprior_parts <- unname(survival_prior_parts(d, parts, co))
  out$lprior <- sum(out$lprior_parts)
  if (is_mspline(d)) {
    out$u_lscoef <- parts$u_lscoef
    out$sigma_smooth <- parts$sigma_smooth
    out$lscoef <- parts$lscoef
    out$scoef <- parts$scoef
    # [intercept, coefficient], as the program's array of vectors flattens.
    out$scoef_of_mu <- t(parts$scoef[, g, drop = FALSE])
    out$log_L_ipd <- est$log_lik_ipd
  } else {
    out$aux_raw <- if (nonexp(d)) parts$aux else numeric(0)
    out$aux2_raw <- if (is_gengamma(d)) parts$aux2 else numeric(0)
    out$aux_of_mu <- parts$aux[g]
    out$aux2_of_mu <- parts$aux2[g]
  }
  if (n_aux_cov(d) && is_mspline(d)) {
    out$u_beta_aux <- parts$u_beta_aux
    out$sigma_beta_aux <- parts$sigma_beta_aux
    out$beta_aux <- parts$beta_aux
  } else if (n_aux_cov(d)) {
    out$beta_aux <- parts$beta_aux
    out$beta_aux2 <- parts$beta_aux2
  } else {
    # Without shape regression its parameters have size zero.
    out[c("beta_aux", if (is_mspline(d)) c("u_beta_aux", "sigma_beta_aux")
          else "beta_aux2")] <- list(numeric(0))
  }
  hier <- hierarchical(d)
  out$mu_0 <- if (hier) parts$mu_0 else numeric(0)
  out$d_trt <- if (hier) parts$d_trt else numeric(0)
  out$tau <- if (hier) parts$tau else numeric(0)
  out$z_mu <- if (hier) parts$z_mu else numeric(0)
  out
}

# The largest shape of any patient or integration point at u: the first
# shape (`aux`) or the generalized gamma's second (`aux2`).
largest_row_shape <- function(d, u, which = "aux") {
  d <- survival_layout(d)
  parts <- split_survival(d, u)
  rows <- unlist(survival_rows(d, coefficients_of(d, parts)), recursive = FALSE)
  max(vapply(rows, function(row) {
    max(point_shapes(d, parts, row$g, row$X)[[which]])
  }, numeric(1)))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
