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

# The points a case is evaluated at: the origin and six seeded draws, then any
# the case adds in `case$points` to reach a branch the shared ones do not.
ord_points <- function(case) {
  c(points_for(ord_n_unconstrained(case$data)), case$points)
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
  out
}
