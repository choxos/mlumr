# Shared by binary-parity-gate.R and binary-rstan-check.R: the binary model
# written in R from its definition, and the unconstrained points both scripts
# evaluate. Not a test file.
#
# The reference never reads the design `Xq_*`. It forms every linear predictor
# from the intercept and slope-group indexes and the centered covariates, so
# agreement with the program also shows that the design and the indexes
# describe the same model.

log_event <- function(eta, link) {
  switch(link, stats::plogis(eta, log.p = TRUE),
         stats::pnorm(eta, log.p = TRUE), log(-expm1(-exp(eta))))
}
log_nonevent <- function(eta, link) {
  switch(link, stats::plogis(-eta, log.p = TRUE),
         stats::pnorm(-eta, log.p = TRUE), -exp(eta))
}
log_mean_exp <- function(x, w = rep(1, length(x))) {
  m <- max(x)
  m + log(sum(w * exp(x - m)) / sum(w))
}
log_prior <- function(x, location, scale, dist, df) {
  if (dist == 0L) {
    sum(stats::dnorm(x, location, scale, log = TRUE))
  } else {
    sum(stats::dt((x - location) / scale, df, log = TRUE) - log(scale))
  }
}
slice <- function(a, i) {
  d <- dim(a)
  matrix(a[i, , ], d[2L], d[3L])
}
coefficients_of <- function(d, beta_tilde) {
  allbeta <- if (d$qr == 1L) drop(d$R_inv %*% beta_tilde) else beta_tilde
  list(mu = allbeta[seq_len(d$n_mu)],
       beta = lapply(seq_len(d$n_slope), function(s) {
         allbeta[d$n_mu + (s - 1L) * d$n_cov + seq_len(d$n_cov)]
       }))
}
# Linear predictor of covariate rows X under intercept a.
eta_under <- function(d, co, a, X) {
  co$mu[a] + drop(X %*% co$beta[[d$slope_of_mu[a]]])
}

# Terms of the log density: the priors, then one entry per patient and per
# aggregate row.
ref_terms <- function(d, beta_tilde) {
  co <- coefficients_of(d, beta_tilde)
  prior <- log_prior(co$mu, d$prior_intercept_mean, d$prior_intercept_sd,
                     d$prior_intercept_dist, d$prior_intercept_df)
  for (s in seq_len(d$n_slope)) {
    prior <- prior + log_prior(co$beta[[s]], d$prior_slope_mean[s, ],
                               d$prior_slope_sd[s, ], d$prior_slope_dist[s],
                               d$prior_slope_df[s])
  }
  ipd <- vapply(seq_len(d$n_ipd), function(i) {
    eta <- eta_under(d, co, d$mu_ipd[i], d$X_ipd[i, , drop = FALSE])
    if (d$y_ipd[i] == 1L) log_event(eta, d$link) else log_nonevent(eta, d$link)
  }, numeric(1))
  agd <- vapply(seq_len(d$n_agd_rows), function(k) {
    eta <- eta_under(d, co, d$mu_agd[k], slice(d$X_int, k))
    lchoose(d$n_agd[k], d$r_agd[k]) +
      d$r_agd[k] * log_mean_exp(log_event(eta, d$link)) +
      (d$n_agd[k] - d$r_agd[k]) * log_mean_exp(log_nonevent(eta, d$link))
  }, numeric(1))
  list(prior = prior, ipd = ipd, agd = agd)
}
ref_lp <- function(d, beta_tilde) sum(unlist(ref_terms(d, beta_tilde)))
# Richardson extrapolation of central differences: error O(h^4).
ref_grad <- function(d, u, h = 1e-3) {
  vapply(seq_along(u), function(j) {
    step <- function(s) {
      e <- replace(numeric(length(u)), j, s)
      (ref_lp(d, u + e) - ref_lp(d, u - e)) / (2 * s)
    }
    (4 * step(h / 2) - step(h)) / 3
  }, numeric(1))
}

# The generated quantities: the log event and non-event probability under
# every intercept standardized to every population (patients equally
# weighted, aggregate rows by their sample sizes), and the reported effects.
ref_estimands <- function(d, beta_tilde) {
  co <- coefficients_of(d, beta_tilde)
  log_p <- log_q <- matrix(NA_real_, d$n_mu, d$n_pop)
  for (a in seq_len(d$n_mu)) {
    for (p in seq_len(d$n_pop)) {
      patients <- which(d$pop_ipd == p)
      rows <- which(d$pop_agd == p)
      if (length(patients)) {
        eta <- eta_under(d, co, a, d$X_ipd[patients, , drop = FALSE])
        log_p[a, p] <- log_mean_exp(log_event(eta, d$link))
        log_q[a, p] <- log_mean_exp(log_nonevent(eta, d$link))
      } else {
        by_row <- vapply(rows, function(k) {
          eta <- eta_under(d, co, a, slice(d$X_int, k))
          c(log_mean_exp(log_event(eta, d$link)),
            log_mean_exp(log_nonevent(eta, d$link)))
        }, numeric(2))
        log_p[a, p] <- log_mean_exp(by_row[1L, ], d$n_agd[rows])
        log_q[a, p] <- log_mean_exp(by_row[2L, ], d$n_agd[rows])
      }
    }
  }
  at <- function(m, a) m[cbind(a, d$effect_pop)]
  p_a <- at(log_p, d$effect_mu)
  p_r <- at(log_p, d$effect_ref)
  list(p_pop = exp(log_p), log_p_pop = log_p, log_q_pop = log_q,
       lor = (p_a - at(log_q, d$effect_mu)) - (p_r - at(log_q, d$effect_ref)),
       rd = exp(p_a) - exp(p_r), rr = exp(p_a - p_r),
       delta_beta = lapply(seq_len(d$n_delta), function(e) {
         co$beta[[d$delta_slope[e]]] - co$beta[[d$delta_ref[e]]]
       }))
}

points_for <- function(n) {
  set.seed(2026)
  c(list(numeric(n)), replicate(6L, stats::rnorm(n, 0, 0.6), simplify = FALSE))
}
