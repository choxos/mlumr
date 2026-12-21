# Shared by ordered-parity-gate.R and ordered-rstan-check.R: the ordered
# categorical program written in R from its definition. Not a test file.
#
# Source it after layout-reference.R, whose layout helpers (the intercepts and
# slopes of each group from the coefficients, their priors, the linear
# predictor under an intercept) it reads, with `parity_dir` set to the folder
# of these scripts. The cumulative link pieces come from R/ordered.R, read
# into an environment of their own, so the package is never loaded: the
# interval probabilities, the patient and row log likelihoods, the log
# category masses and the gap priors there were checked against a multiple
# precision reference when they were written (ordered-reference.R).
#
# Like layout-reference.R, this never reads the design `Xq_*`. Every linear
# predictor is formed from the intercept and slope-group indexes and the
# centered covariates, and an aggregate row's reported groups from its counts
# with `NA` where `reported` is 0, so agreement with the program also shows
# that the design, the indexes and the mask describe the same model.

ord <- new.env()
sys.source(file.path(parity_dir, "..", "..", "R", "ordered.R"), envir = ord)

ord_link_name <- function(d) c("logit", "probit", "cloglog")[d$link]
ord_n_set <- function(d) if (d$cut_per_treatment == 1L) d$n_trt else 1L
ord_set_of_mu <- function(d) {
  if (d$cut_per_treatment == 1L) d$trt_of_mu else rep(1L, d$n_mu)
}
ord_n_gap <- function(d) ord_n_set(d) * (d$n_cat - 2L)

# Length of the unconstrained parameter vector: `beta_tilde` (the slopes
# alone with hierarchical intercepts), the logarithms of the gaps of each set
# in turn, then with hierarchical intercepts mu_0, d_trt, log(tau) and z_mu.
ord_n_unconstrained <- function(d) {
  if (!hierarchical(d)) return(d$nB + ord_n_gap(d))
  d$n_slope_par + ord_n_gap(d) + 1L + (d$n_trt - 1L) + 1L + d$n_mu
}
ord_split <- function(d, u) {
  hier <- hierarchical(d)
  sizes <- c(beta_tilde = if (hier) d$n_slope_par else d$nB,
             gap = ord_n_gap(d))
  if (hier) {
    sizes <- c(sizes, mu_0 = 1L, d_trt = d$n_trt - 1L, tau = 1L, z_mu = d$n_mu)
  }
  if (length(u) != sum(sizes)) stop("The point has the wrong length.")
  parts <- split(u, factor(rep(names(sizes), sizes), levels = names(sizes)))
  # One row per set, one column per gap.
  parts$gap <- matrix(exp(parts$gap), ord_n_set(d), d$n_cat - 2L,
                      byrow = TRUE)
  if (hier) parts$tau <- exp(parts$tau)
  parts
}

# The count vector of aggregate row k with `NA` where the row reports no
# category of its own: the form R/ordered.R reads.
ord_counts <- function(d, k) {
  r <- as.numeric(d$r_agd[k, ])
  r[d$reported[k, ] == 0L] <- NA
  r
}
ord_weights <- function(d, k) {
  if (stratified_row(d, k)) d$c_int[k, ] else NULL
}

# Log prior of the gaps of every set: the anchored conditional Dirichlet, or
# the family of `prior_aux_dist` on each gap as log_prior_sigma() gives it
# (not renormalized for the truncation at 0).
ord_gap_prior <- function(d, gap) {
  if (d$n_cat == 2L) return(0)
  if (d$prior_gap_dirichlet == 1L) {
    return(sum(ord$.ordered_dirichlet_gap_logdens(gap, ord_link_name(d))))
  }
  sum(log_prior_positive(as.numeric(gap), d, "aux"))
}

# The components of the log prior, the cut points' last.
ord_prior_parts <- function(d, u) {
  parts <- ord_split(d, u)
  prior_parts(d, parts, coefficients_of(d, parts),
              own = c(cut = if (d$n_cat > 2L) ord_gap_prior(d, parts$gap)))
}

# Terms of the log density at unconstrained point u: the priors, then one
# entry per patient and per aggregate row. With `jacobian`, the log Jacobian
# of the positive parameters (every gap, and tau) is added to the prior.
ord_terms <- function(d, u, jacobian = FALSE) {
  parts <- ord_split(d, u)
  co <- coefficients_of(d, parts)
  link <- ord_link_name(d)
  set <- ord_set_of_mu(d)
  gap_of <- function(a) parts$gap[set[a], ]
  prior <- log_prior_intercepts(d, parts, co) + log_prior_slopes(d, co) +
    ord_gap_prior(d, parts$gap)
  if (jacobian) {
    prior <- prior + sum(log(parts$gap)) +
      if (hierarchical(d)) log(parts$tau) else 0
  }
  ipd <- vapply(seq_len(d$n_ipd), function(i) {
    a <- d$mu_ipd[i]
    eta <- eta_under(d, co, a, d$X_ipd[i, , drop = FALSE])
    ord$.ordered_patient_loglik(d$y_ipd[i], eta, gap_of(a), link)
  }, numeric(1))
  agd <- vapply(seq_len(d$n_agd_rows), function(k) {
    a <- d$mu_agd[k]
    ord$.ordered_row_loglik(ord_counts(d, k),
                            eta_under(d, co, a, slice(d$X_int, k)),
                            gap_of(a), link, ord_weights(d, k))
  }, numeric(1))
  list(prior = prior, ipd = ipd, agd = agd)
}
ord_lp <- function(d, u, jacobian = FALSE) {
  sum(unlist(ord_terms(d, u, jacobian)))
}
# Richardson extrapolation of central differences, error O(h^4), from
# h = 1e-3 down by factors of 4 until two successive estimates agree to
# 1e-8 + 1e-8 of their size (at most four steps). One step does not serve
# every point: under the complementary log-log link at large predictors the
# density holds terms of size exp(eta), whose fifth derivatives in a slope
# grow with the fifth power of the covariate, and at h = 1e-3 the estimate is
# off by a few parts in a thousand while it settles at smaller steps.
# The result carries, as attribute "rounding", a bound on each component's
# rounding error: the differences of a density of size |f| at step s lose
# about eps |f| / s, and 16 eps |f| / s bounds the extrapolated estimate.
# It matters only at points where |f| is large and the component small.
ord_grad <- function(d, u, jacobian = FALSE, h = 1e-3) {
  size <- abs(ord_lp(d, u, jacobian))
  out <- vapply(seq_along(u), function(j) {
    step <- function(s) {
      e <- replace(numeric(length(u)), j, s)
      (ord_lp(d, u + e, jacobian) - ord_lp(d, u - e, jacobian)) / (2 * s)
    }
    richardson <- function(s) (4 * step(s / 2) - step(s)) / 3
    est <- richardson(h)
    s <- h
    for (level in 1:4) {
      s <- h / 4^level
      finer <- richardson(s)
      settled <- abs(finer - est) <= 1e-8 + 1e-8 * abs(finer)
      est <- finer
      if (settled) break
    }
    c(est, 16 * .Machine$double.eps * size / (s / 2))
  }, numeric(2))
  structure(out[1L, ], rounding = out[2L, ])
}

# The gradient of the R density in the unconstrained coordinates, written
# analytically: per group the derivatives in the predictor and the two
# bounding cut points from `.ordered_group_derivatives()` of R/ordered.R
# (the fitter's exact first derivatives), a row's groups through the
# point weights of its log mean, then the chain rule through the linear
# predictor, the layout's coefficients (R_inv, hierarchical intercepts), the
# cut points (c_k is the sum of the first k - 1 gaps, a gap the exponential
# of its coordinate) and the priors. Finite differences check it
# (`ord_grad()`); the program's gradient is held to it without an allowance.
ord_prior_slope <- function(x, location, scale, dist, df) {
  if (dist == 0L) return(-(x - location) / scale^2)
  if (dist == 1L) return(-(df + 1) * (x - location) /
                           (df * scale^2 + (x - location)^2))
  # Priors on the log: the slope in log(x), less that of the density's 1 / x.
  if (dist %in% 3:4) {
    return((ord_prior_slope(log(x), location, scale, dist - 3L, df) - 1) / x)
  }
  if (dist == 5L) return(numeric(length(x)))
  rep(-1 / scale, length(x))
}
ord_grad_analytic <- function(d, u, jacobian = FALSE) {
  parts <- ord_split(d, u)
  co <- coefficients_of(d, parts)
  link <- ord_link_name(d)
  n_cat <- d$n_cat
  set <- ord_set_of_mu(d)
  n_set <- ord_n_set(d)
  gap <- parts$gap
  cut <- ord$.ordered_cut_matrix(gap)
  gap_sum <- array(0, c(n_set, n_cat, n_cat))
  for (t in seq_len(n_set)) {
    for (l in seq_len(n_cat - 1L)) {
      for (h in seq_len(n_cat - 1L)) {
        if (h > l) gap_sum[t, l, h] <- sum(gap[t, l:(h - 1L)])
      }
    }
  }
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  n_theta <- d$n_mu + d$n_slope_par
  # d eta / d (mu, slopes) for covariate rows X under intercept a.
  dtheta <- function(a, X) {
    out <- matrix(0, nrow(X), n_theta)
    out[, a] <- 1
    s <- d$slope_of_mu[a]
    for (j in seq_len(d$n_cov)) {
      p <- d$n_mu + map[s, j]
      out[, p] <- out[, p] + X[, j]
    }
    out
  }
  g_theta <- numeric(n_theta)
  g_cut <- matrix(0, n_set, n_cat - 1L)
  # g_cut plus v at cut points (t, k); an open end (k = 0 or C) has none.
  add_cut <- function(m, t, k, v) {
    t <- rep_len(t, length(v))
    k <- rep_len(k, length(v))
    for (i in which(k >= 1L & k <= n_cat - 1L)) {
      m[t[i], k[i]] <- m[t[i], k[i]] + v[i]
    }
    m
  }
  # Patients, each one group.
  if (d$n_ipd > 0L) {
    a_i <- d$mu_ipd
    long <- data.frame(lo = d$y_ipd - 1L, hi = d$y_ipd, set = set[a_i])
    eta <- vapply(seq_len(d$n_ipd), function(i) {
      eta_under(d, co, a_i[i], d$X_ipd[i, , drop = FALSE])
    }, numeric(1))
    z <- ord$.ordered_group_derivatives(eta, long, cut, gap_sum, link)$z
    for (i in seq_len(d$n_ipd)) {
      g_theta <- g_theta + z[i, "ge"] *
        drop(dtheta(a_i[i], d$X_ipd[i, , drop = FALSE]))
    }
    g_cut <- add_cut(g_cut, long$set, long$lo, z[, "gl"])
    g_cut <- add_cut(g_cut, long$set, long$hi, z[, "gh"])
  }
  # Aggregate rows: count r times the log weighted mean of the group's
  # probability over the points, whose derivative weights each point by its
  # share of that mean.
  for (k in seq_len(d$n_agd_rows)) {
    a <- d$mu_agd[k]
    X <- slice(d$X_int, k)
    eta <- eta_under(d, co, a, X)
    w <- ord_weights(d, k)
    w <- if (is.null(w)) rep(1, length(eta)) else w
    keep <- which(w > 0)
    D <- dtheta(a, X)
    groups <- ord$.ordered_groups(ord_counts(d, k))
    for (g in which(groups$count > 0)) {
      long <- data.frame(lo = rep(groups$lo[g], length(keep)),
                         hi = rep(groups$hi[g], length(keep)),
                         set = rep(set[a], length(keep)))
      der <- ord$.ordered_group_derivatives(eta[keep], long, cut, gap_sum,
                                            link)
      lw <- log(w[keep]) + der$logp
      share <- exp(lw - ord$.ordered_log_sum_exp(lw))
      r <- groups$count[g]
      g_theta <- g_theta + r * colSums(share * der$z[, "ge"] *
                                         D[keep, , drop = FALSE])
      g_cut <- add_cut(g_cut, set[a], groups$lo[g],
                       r * sum(share * der$z[, "gl"]))
      g_cut <- add_cut(g_cut, set[a], groups$hi[g],
                       r * sum(share * der$z[, "gh"]))
    }
  }
  # Priors of the slopes, one per slope parameter, from the first group
  # that uses it (log_prior_slopes() checks they agree).
  mean_of <- matrix(d$prior_slope_mean, d$n_slope, d$n_cov)
  sd_of <- matrix(d$prior_slope_sd, d$n_slope, d$n_cov)
  for (p in seq_len(d$n_slope_par)) {
    at <- which(map == p, arr.ind = TRUE)[1L, ]
    s <- at[[1L]]
    g_theta[d$n_mu + p] <- g_theta[d$n_mu + p] +
      ord_prior_slope(co$slopes[p], mean_of[s, at[[2L]]], sd_of[s, at[[2L]]],
                      d$prior_slope_dist[s], d$prior_slope_df[s])
  }
  # The gap prior: the anchored Dirichlet through the cut points it reads,
  # or a half family on each gap.
  g_lam <- matrix(0, n_set, n_cat - 2L)
  if (n_cat > 2L) {
    if (d$prior_gap_dirichlet == 1L) {
      eta_star <- ord$.ordered_anchor(n_cat, link)$eta
      for (t in seq_len(n_set)) {
        kk <- 2:(n_cat - 1L)
        g_cut[t, kk] <- g_cut[t, kk] -
          ord$.ordered_score(eta_star - cut[t, kk], link)
      }
    } else {
      g_lam <- g_lam + gap * ord_prior_slope(gap, d$prior_aux_location,
                                             d$prior_aux_scale,
                                             d$prior_aux_dist,
                                             d$prior_aux_df)
    }
    # c_k = sum_(j < k) gap_j, gap_j = exp(lam_j).
    for (t in seq_len(n_set)) {
      for (j in seq_len(n_cat - 2L)) {
        g_lam[t, j] <- g_lam[t, j] +
          gap[t, j] * sum(g_cut[t, (j + 1L):(n_cat - 1L)])
      }
    }
    if (jacobian) g_lam <- g_lam + 1
  }
  g_gap <- as.numeric(t(g_lam))
  mu_idx <- seq_len(d$n_mu)
  slope_idx <- d$n_mu + seq_len(d$n_slope_par)
  if (!hierarchical(d)) {
    g_theta[mu_idx] <- g_theta[mu_idx] +
      ord_prior_slope(co$mu, d$prior_intercept_mean, d$prior_intercept_sd,
                      d$prior_intercept_dist, d$prior_intercept_df)
    A <- if (d$qr == 1L) d$R_inv else diag(d$nB)
    return(c(drop(crossprod(A, g_theta)), g_gap))
  }
  g_mu <- g_theta[mu_idx]
  B <- if (d$qr == 1L) {
    d$R_inv[slope_idx, slope_idx, drop = FALSE]
  } else {
    diag(d$n_slope_par)
  }
  g_bt <- drop(crossprod(B, g_theta[slope_idx]))
  g_mu0 <- sum(g_mu) + ord_prior_slope(parts$mu_0, d$prior_intercept_mean,
                                       d$prior_intercept_sd,
                                       d$prior_intercept_dist,
                                       d$prior_intercept_df)
  g_dtrt <- vapply(seq_len(d$n_trt - 1L), function(t) {
    sum(g_mu[d$trt_of_mu == t + 1L])
  }, numeric(1)) + ord_prior_slope(parts$d_trt, d$prior_trt_mean,
                                   d$prior_trt_sd, d$prior_trt_dist,
                                   d$prior_trt_df)
  tau <- parts$tau
  g_logtau <- tau * (sum(g_mu * parts$z_mu) +
                       ord_prior_slope(tau, d$prior_het_location,
                                       d$prior_het_scale, d$prior_het_dist,
                                       d$prior_het_df)) +
    if (jacobian) 1 else 0
  g_z <- tau * g_mu - parts$z_mu
  c(g_bt, g_gap, g_mu0, g_dtrt, g_logtau, g_z)
}

# Coarsening, by another route: the log likelihood of aggregate row k with
# each group's probability at a point the sum of its categories' masses there
# (log sums of one-category intervals), averaged over the points, and the
# multinomial over the groups. Equal to `ord_terms()`'s row term, which forms
# each group as one interval.
ord_row_by_categories <- function(d, u, k) {
  parts <- ord_split(d, u)
  co <- coefficients_of(d, parts)
  a <- d$mu_agd[k]
  gap <- parts$gap[ord_set_of_mu(d)[a], ]
  eta <- eta_under(d, co, a, slice(d$X_int, k))
  link <- ord_link_name(d)
  n_cat <- d$n_cat
  w <- ord_weights(d, k)
  w <- if (is.null(w)) rep(1, length(eta)) else w
  keep <- w > 0
  per_cat <- vapply(seq_len(n_cat), function(j) {
    ord$.ordered_group_log_prob(eta[keep], j - 1L, j, gap, link)
  }, numeric(sum(keep)))
  per_cat <- matrix(per_cat, sum(keep), n_cat)
  r <- d$r_agd[k, ]
  start <- which(d$reported[k, ] == 1L)
  end <- c(start[-1L] - 1L, n_cat)
  out <- lgamma(sum(r) + 1)
  for (g in seq_along(start)) {
    count <- r[start[g]]
    out <- out - lgamma(count + 1)
    if (count == 0) next
    cats <- start[g]:end[g]
    at_point <- apply(per_cat[, cats, drop = FALSE], 1L,
                      ord$.ordered_log_sum_exp)
    out <- out + count * log_mean_exp(at_point, w[keep])
  }
  out
}

# The generated quantities, as R arrays shaped as cmdstanr returns them:
# `log_mass_pop[a, p, j]`, `log_exceed_pop[a, p, k]`, `log_below_pop[a, p, k]`,
# and the cut points `cut[t, k]`. Patients of a population are equally
# weighted; its aggregate rows are averaged over their points (weighted by
# their strata) and across rows by `n_agd`.
ord_estimands <- function(d, u) {
  parts <- ord_split(d, u)
  co <- coefficients_of(d, parts)
  link <- ord_link_name(d)
  n_cat <- d$n_cat
  set <- ord_set_of_mu(d)
  mass <- array(NA_real_, c(d$n_mu, d$n_pop, n_cat))
  exceed <- below <- array(NA_real_, c(d$n_mu, d$n_pop, n_cat - 1L))
  for (a in seq_len(d$n_mu)) {
    gap <- parts$gap[set[a], ]
    for (p in seq_len(d$n_pop)) {
      patients <- which(d$pop_ipd == p)
      rows <- which(d$pop_agd == p)
      lm <- if (length(patients)) {
        eta <- eta_under(d, co, a, d$X_ipd[patients, , drop = FALSE])
        ord$.ordered_log_category_mass(eta, gap, link)$log_mass
      } else {
        by_row <- vapply(rows, function(k) {
          ord$.ordered_log_category_mass(
            eta_under(d, co, a, slice(d$X_int, k)), gap, link,
            ord_weights(d, k)
          )$log_mass
        }, numeric(n_cat))
        by_row <- matrix(by_row, n_cat, length(rows))
        apply(by_row, 1L, log_mean_exp, w = d$n_agd[rows])
      }
      tails <- ord$.ordered_tails_from_mass(lm)
      mass[a, p, ] <- lm
      exceed[a, p, ] <- tails$log_exceed
      below[a, p, ] <- tails$log_below
    }
  }
  cut <- ord$.ordered_cut_matrix(parts$gap)
  list(log_mass_pop = mass, log_exceed_pop = exceed, log_below_pop = below,
       cut = cut, mu = co$mu)
}

# The points a case is evaluated at, 20 of them: the origin and six seeded
# draws (SD 0.6), the ones the case adds in `case$points` to reach a branch
# the shared ones do not, and seeded draws of SD 1.5 for the rest, which
# reach far predictors, narrow and wide gaps and large between-study SDs at
# random combinations.
ord_n_points <- 20L
ord_points <- function(case) {
  n <- ord_n_unconstrained(case$data)
  pts <- c(points_for(n), case$points)
  set.seed(2027)
  wide <- replicate(ord_n_points - length(pts), stats::rnorm(n, 0, 1.5),
                    simplify = FALSE)
  c(pts, wide)
}

# The binary program's data for ordered data of two categories: category 2 is
# the event, and an aggregate row reports its count in category 2 of n_agd.
# With `cut`, the data of the same rows dichotomized at cut point `cut` of
# data of more categories: the event is a category above `cut`, and every row
# must report that boundary.
ord_binary_twin <- function(d, cut = 1L) {
  above <- (cut + 1L):d$n_cat
  r_agd <- vapply(seq_len(d$n_agd_rows), function(k) {
    if (d$reported[k, cut + 1L] != 1L) {
      stop("Row ", k, " does not report boundary ", cut, ".")
    }
    as.integer(sum(d$r_agd[k, above]))
  }, integer(1))
  drop <- c("n_cat", "reported", "cut_per_treatment", "prior_gap_dirichlet",
            "prior_aux_location", "prior_aux_scale", "prior_aux_dist",
            "prior_aux_df")
  out <- d[setdiff(names(d), drop)]
  out$y_ipd <- as.array(as.integer(d$y_ipd > cut))
  out$r_agd <- as.array(r_agd)
  out$agd_family <- 1L
  out$E_agd <- as.array(numeric(0))
  out$agd_target_weight <- as.array(numeric(0))
  out$follow_up_ipd <- as.array(numeric(0))
  # No joint arms: the binary program's joint fields, empty, as
  # .joint_stan_fields() writes them for data without joint arms.
  out$G <- 0L
  out$n_cell <- 4L
  out$n_lev <- array(integer(0))
  out$mu_joint <- array(integer(0))
  out$H <- matrix(integer(0), 0L, 3L)
  out$R <- matrix(integer(0), 0L, 3L)
  out$cell_in <- matrix(integer(0), 0L, 4L)
  out$log_pi <- matrix(numeric(0), 0L, 4L)
  out$Xq_cell <- array(numeric(0), c(0L, 4L, d$n_int, d$nB))
  out$X_cell <- array(numeric(0), c(0L, 4L, d$n_int, d$n_cov))
  out$q_joint <- matrix(numeric(0), 0L, 4L)
  out
}
