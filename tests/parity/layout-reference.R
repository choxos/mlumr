# Shared by layout-parity-gate.R and layout-rstan-check.R: the binary, normal
# and Poisson models written in R from their definitions, with the aggregate
# likelihoods and the pairs of likelihoods the binary and count programs also
# fit, and the unconstrained points both scripts evaluate. Not a test file.
#
# The reference never reads the design `Xq_*`. It forms every linear predictor
# from the intercept and slope-group indexes and the centered covariates, so
# agreement with a program also shows that the design and the indexes
# describe the same model.

log_event <- function(eta, link) {
  # The complementary log-log tails as the programs take them: below -37,
  # log(1 - exp(-exp(eta))) is eta to double precision, and the formula
  # would round to log(0) once exp(eta) underflows; above, it is
  # log1m_exp(-exp(eta)), the complement taken as log1p(-exp(-x)) once
  # x = exp(eta) passes log(2), where 1 - exp(-x) would round to 1.
  if (link != 3L) {
    return(switch(link, stats::plogis(eta, log.p = TRUE),
                  stats::pnorm(eta, log.p = TRUE)))
  }
  x <- exp(eta)
  ifelse(eta < -37, eta,
         ifelse(x > log(2), log1p(-exp(-x)), log(-expm1(-x))))
}
log_nonevent <- function(eta, link) {
  switch(link, stats::plogis(-eta, log.p = TRUE),
         stats::pnorm(-eta, log.p = TRUE), -exp(eta))
}
log_mean_exp <- function(x, w = rep(1, length(x))) {
  m <- max(x)
  if (m == -Inf) return(-Inf)
  m + log(sum(w * exp(x - m)) / sum(w))
}
weighted_mean <- function(x, w = rep(1, length(x))) sum(w * x) / sum(w)
log_prior <- function(x, location, scale, dist, df) {
  if (dist == 5L) {
    0
  } else if (dist == 0L) {
    sum(stats::dnorm(x, location, scale, log = TRUE))
  } else {
    sum(stats::dt((x - location) / scale, df, log = TRUE) - log(scale))
  }
}
# Log prior of a parameter bounded below at zero, as log_prior_sigma() of the
# programs gives it: not renormalized for the truncation. `field` names the
# data fields that hold it (prior_<field>_location, ...).
log_prior_positive <- function(x, d, field) {
  get <- function(part) d[[paste0("prior_", field, "_", part)]]
  switch(get("dist") + 1L,
         stats::dnorm(x, get("location"), get("scale"), log = TRUE),
         stats::dt((x - get("location")) / get("scale"), get("df"),
                   log = TRUE) - log(get("scale")),
         stats::dexp(x, 1 / get("scale"), log = TRUE),
         stats::dlnorm(x, get("location"), get("scale"), log = TRUE),
         stats::dt((log(x) - get("location")) / get("scale"), get("df"),
                   log = TRUE) - log(get("scale")) - log(x))
}
slice <- function(a, i) {
  d <- dim(a)
  matrix(a[i, , ], d[2L], d[3L])
}
hierarchical <- function(d) isTRUE(d$hierarchical == 1L)
# Length of the unconstrained parameter vector: `beta_tilde` (the slopes
# alone with hierarchical intercepts), the family's other parameters, then
# with hierarchical intercepts mu_0, d_trt, log(tau) and z_mu.
n_unconstrained <- function(fam, d) {
  if (!hierarchical(d)) return(d$nB + fam$n_aux)
  d$n_slope_par + fam$n_aux + 1L + (d$n_trt - 1L) + 1L + d$n_mu
}
# The unconstrained point u split into its parameters.
split_point <- function(fam, d, u) {
  hier <- hierarchical(d)
  sizes <- c(beta_tilde = if (hier) d$n_slope_par else d$nB, aux = fam$n_aux)
  if (hier) {
    sizes <- c(sizes, mu_0 = 1L, d_trt = d$n_trt - 1L, tau = 1L, z_mu = d$n_mu)
  }
  parts <- split(u, factor(rep(names(sizes), sizes), levels = names(sizes)))
  if (hier) parts$tau <- exp(parts$tau)
  parts
}
# The intercepts, the slope parameters, and the slopes of each group: group s
# uses slope parameter `slope_map[s, c]` for covariate c. Hierarchical
# intercepts are mu_0 + d_trt (none for treatment 1) + tau * z, and are not
# rotated: under QR only the slopes are, by the slope block of R_inv.
coefficients_of <- function(d, parts) {
  bt <- parts$beta_tilde
  if (hierarchical(d)) {
    mu <- parts$mu_0 + c(0, parts$d_trt)[d$trt_of_mu] + parts$tau * parts$z_mu
    slope <- d$n_mu + seq_len(d$n_slope_par)
    slopes <- if (d$qr == 1L) {
      drop(d$R_inv[slope, slope, drop = FALSE] %*% bt)
    } else {
      bt
    }
  } else {
    allbeta <- if (d$qr == 1L) drop(d$R_inv %*% bt) else bt
    mu <- allbeta[seq_len(d$n_mu)]
    slopes <- allbeta[d$n_mu + seq_len(d$n_slope_par)]
  }
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  list(mu = mu, slopes = slopes,
       beta = lapply(seq_len(d$n_slope), function(s) slopes[map[s, ]]))
}
# Log prior of the intercepts: one prior each, or with hierarchical
# intercepts the priors of mu_0, d_trt, tau and the standard normal z_mu.
log_prior_intercepts <- function(d, parts, co) {
  if (!hierarchical(d)) {
    return(log_prior(co$mu, d$prior_intercept_mean, d$prior_intercept_sd,
                     d$prior_intercept_dist, d$prior_intercept_df))
  }
  log_prior(parts$mu_0, d$prior_intercept_mean, d$prior_intercept_sd,
            d$prior_intercept_dist, d$prior_intercept_df) +
    log_prior(parts$d_trt, d$prior_trt_mean, d$prior_trt_sd,
              d$prior_trt_dist, d$prior_trt_df) +
    log_prior_positive(parts$tau, d, "het") +
    sum(stats::dnorm(parts$z_mu, log = TRUE))
}
# Log prior of the slope parameters: one prior each. Every group that uses a
# parameter is given the same prior for it, which is checked here, so the
# prior does not depend on which group it is read from.
log_prior_slopes <- function(d, co) {
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  mean_of <- matrix(d$prior_slope_mean, d$n_slope, d$n_cov)
  sd_of <- matrix(d$prior_slope_sd, d$n_slope, d$n_cov)
  total <- 0
  for (p in seq_len(d$n_slope_par)) {
    at <- which(map == p, arr.ind = TRUE)
    g <- at[, 1L]
    prior <- unique(cbind(mean_of[at], sd_of[at], d$prior_slope_dist[g],
                          ifelse(d$prior_slope_dist[g] == 1L,
                                 d$prior_slope_df[g], 0)))
    if (nrow(prior) != 1L) {
      stop("The groups that share slope parameter ", p, " differ in its prior.")
    }
    total <- total + log_prior(co$slopes[p], prior[1L], prior[2L], prior[3L],
                               prior[4L])
  }
  total
}
# The log prior density by component, as the programs report it
# (`lprior_parts`): the components every program has, then `own`, the
# program's. The standard normal innovations are in none of them.
prior_parts <- function(d, parts, co, own = numeric(0)) {
  center <- function(x) {
    log_prior(x, d$prior_intercept_mean, d$prior_intercept_sd,
              d$prior_intercept_dist, d$prior_intercept_df)
  }
  shared <- if (hierarchical(d)) {
    c(intercept = center(parts$mu_0),
      trt = if (d$n_trt > 1L) {
        log_prior(parts$d_trt, d$prior_trt_mean, d$prior_trt_sd,
                  d$prior_trt_dist, d$prior_trt_df)
      },
      het = log_prior_positive(parts$tau, d, "het"))
  } else {
    c(intercept = center(co$mu))
  }
  c(shared, slope = if (d$n_cov > 0L) log_prior_slopes(d, co), own)
}
# Linear predictor of covariate rows X under intercept a.
eta_under <- function(d, co, a, X) {
  co$mu[a] + drop(X %*% co$beta[[d$slope_of_mu[a]]])
}

# Aggregate rows given as strata (set_strata()): with `weighted = 1`, a row
# with `stratified[k] = 1` has the whole counts `c_int[k, ]` of its patients
# at its integration points, which weight every average over them. Other
# rows weight their points equally.
stratified_row <- function(d, k) {
  isTRUE(d$weighted == 1L) && d$stratified[k] == 1L
}
point_weights <- function(d, k) {
  if (stratified_row(d, k)) d$c_int[k, ] else rep(1, dim(d$X_int)[2L])
}
# `value(eta)` under every intercept, averaged over every population:
# patients equally weighted; aggregate rows averaged over their integration
# points (see `point_weights()`) and then across rows with `weight`. `average` is `weighted_mean`, or
# `log_mean_exp` for the logarithm of an average of `exp(value)`.
standardized <- function(d, co, value, average, weight) {
  out <- matrix(NA_real_, d$n_mu, d$n_pop)
  for (a in seq_len(d$n_mu)) {
    for (p in seq_len(d$n_pop)) {
      patients <- which(d$pop_ipd == p)
      rows <- which(d$pop_agd == p)
      out[a, p] <- if (length(patients)) {
        average(value(eta_under(d, co, a, d$X_ipd[patients, , drop = FALSE])))
      } else {
        by_row <- vapply(rows, function(k) {
          average(value(eta_under(d, co, a, slice(d$X_int, k))),
                  point_weights(d, k))
        }, numeric(1))
        average(by_row, weight[rows])
      }
    }
  }
  out
}
# Entry [effect_mu or effect_ref, effect_pop] of an estimand matrix.
at <- function(d, m, a) m[cbind(a, d$effect_pop)]

# What differs between the families.
#   program     the Stan program in inst/stan
#   stems       where the program reports what a 0.2.2 program stored as
#               <stem>_<treatment>_<population>
#   n_aux       unconstrained parameters after `beta_tilde`
#   aux_name    the program's name for that parameter on its constrained scale
#   aux_prior   log prior of those, on the constrained scale
#   ipd, agd    log likelihood of patient i at linear predictor `eta`, and of
#               aggregate row k at the predictors of its integration points,
#               given those parameters `aux`
#   dropped     the terms of the log likelihood that involve no parameter. A
#               sampling statement leaves them out of the log density; the
#               pointwise terms keep them.
#   estimands   the generated quantities
families <- list(
  binomial = list(
    program = "mlumr_binary",
    stems = c(p = "p_pop", log_p = "log_p_pop", log_q = "log_q_pop"),
    n_aux = 0L,
    aux_prior = function(d, aux) 0,
    ipd = function(d, eta, i, aux) {
      if (d$y_ipd[i] == 1L) log_event(eta, d$link) else log_nonevent(eta, d$link)
    },
    agd = function(d, eta, k, aux) {
      lchoose(d$n_agd[k], d$r_agd[k]) +
        d$r_agd[k] * log_mean_exp(log_event(eta, d$link)) +
        (d$n_agd[k] - d$r_agd[k]) * log_mean_exp(log_nonevent(eta, d$link))
    },
    dropped = function(d) 0,
    # Aggregate rows of a population are weighted by their sample sizes.
    estimands = function(d, co) {
      log_p <- standardized(d, co, function(eta) log_event(eta, d$link),
                            log_mean_exp, d$n_agd)
      log_q <- standardized(d, co, function(eta) log_nonevent(eta, d$link),
                            log_mean_exp, d$n_agd)
      p_a <- at(d, log_p, d$effect_mu)
      p_r <- at(d, log_p, d$effect_ref)
      list(p_pop = exp(log_p), log_p_pop = log_p, log_q_pop = log_q,
           lor = (p_a - at(d, log_q, d$effect_mu)) -
             (p_r - at(d, log_q, d$effect_ref)),
           rd = exp(p_a) - exp(p_r), rr = exp(p_a - p_r))
    }
  ),
  normal = list(
    program = "mlumr_normal",
    stems = c(y = "y_pop", link_y = "link_y_pop"),
    # The residual SD, sampled as its logarithm.
    n_aux = 1L,
    aux_name = "sigma",
    aux_prior = function(d, aux) log_prior_positive(exp(aux), d, "sigma"),
    ipd = function(d, eta, i, aux) {
      stats::dnorm(d$y_ipd[i], if (d$link == 1L) eta else exp(eta), exp(aux),
                   log = TRUE)
    },
    # The mean of the outcome over the row's covariates, not of the predictor.
    agd = function(d, eta, k, aux) {
      stats::dnorm(d$y_agd[k],
                   if (d$link == 1L) mean(eta) else exp(log_mean_exp(eta)),
                   d$se_agd[k], log = TRUE)
    },
    dropped = function(d) {
      -(d$n_ipd + d$n_agd_rows) * log(2 * pi) / 2 - sum(log(d$se_agd))
    },
    # Aggregate rows of a population are weighted by `agd_weight`.
    estimands = function(d, co) {
      log_link <- d$link == 2L
      link_y <- standardized(d, co, identity,
                             if (log_link) log_mean_exp else weighted_mean,
                             d$agd_weight)
      y <- if (log_link) exp(link_y) else link_y
      list(y_pop = y, link_y_pop = link_y,
           delta = at(d, y, d$effect_mu) - at(d, y, d$effect_ref))
    }
  ),
  poisson = list(
    program = "mlumr_poisson",
    stems = c(rate = "rate_pop", log_rate = "log_rate_pop"),
    n_aux = 0L,
    aux_prior = function(d, aux) 0,
    ipd = function(d, eta, i, aux) {
      stats::dpois(d$y_ipd[i], d$E_ipd[i] * exp(eta), log = TRUE)
    },
    # The mean of the rate over the row's covariates, times its exposure.
    agd = function(d, eta, k, aux) {
      stats::dpois(d$r_agd[k], d$E_agd[k] * exp(log_mean_exp(eta)), log = TRUE)
    },
    dropped = function(d) -sum(lgamma(d$y_ipd + 1)) - sum(lgamma(d$r_agd + 1)),
    # Rates per unit exposure: patients equally weighted, aggregate rows of a
    # population by their target weights.
    estimands = function(d, co) {
      log_rate <- standardized(d, co, identity, log_mean_exp,
                               d$agd_target_weight)
      list(rate_pop = exp(log_rate), log_rate_pop = log_rate,
           delta = exp(at(d, log_rate, d$effect_mu) -
                         at(d, log_rate, d$effect_ref)))
    }
  )
)
# The count program with `overdispersed = 1`: the negative binomial (NB2),
# a count of mean m having variance m + m^2 / phi. The estimands are the
# Poisson family's.
families$negbinomial <- utils::modifyList(families$poisson, list(
  # 1 / sqrt(phi), sampled as its logarithm.
  n_aux = 1L,
  aux_name = "inv_sqrt_phi",
  aux_prior = function(d, aux) log_prior_positive(exp(aux), d, "aux"),
  ipd = function(d, eta, i, aux) {
    stats::dnbinom(d$y_ipd[i], size = exp(-2 * aux),
                   mu = d$E_ipd[i] * exp(eta), log = TRUE)
  },
  # The total of the row's patients: the negative binomial with the mean and
  # the variance that a sum of `n_agd_patients` counts has given their
  # rates, when those rates are spread as the integration points and the
  # exposures are equal. Its size is n * phi * mean(rate)^2 / mean(rate^2),
  # which is n * phi when the rates are equal, where the distribution of the
  # sum is exact.
  agd = function(d, eta, k, aux) {
    rate <- exp(eta)
    size <- d$n_agd_patients[k] * exp(-2 * aux) * mean(rate)^2 / mean(rate^2)
    stats::dnbinom(d$r_agd[k], size = size, mu = d$E_agd[k] * mean(rate),
                   log = TRUE)
  },
  # Every term of the negative binomial involves phi or sits in one function
  # call with terms that do, so the sampling statements drop nothing.
  dropped = function(d) 0
))

# Binary aggregate rows of the count program, and the two-parameter binomial.
# A row of n patients with r events whose event probabilities p are spread as
# its integration points: the binomial at the averaged probability, or the
# binomial with the mean and variance of the events, of real size
# n* = n * mean(p)^2 / mean(p^2) and probability p* = mean(p^2) / mean(p),
# which has no density where n* < r.
binomial_row <- function(r, n, log_p, log_q) {
  lchoose(n, r) + (if (r > 0) r * log_mean_exp(log_p) else 0) +
    (if (r < n) (n - r) * log_mean_exp(log_q) else 0)
}
binomial2_row <- function(r, n, log_p, log_q) {
  # In logs, from the supplied log event and non-event probabilities, with
  # the cases `integrated_binomial2_lpmf()` takes before the ratios, step by
  # step in the order of the program.
  N <- length(log_p)
  ends <- log_p == -Inf | log_q == -Inf
  # In doubles, as the program compares them: r N and n j can overflow an
  # integer.
  if (all(ends)) {
    return(if (as.numeric(r) * N == as.numeric(n) * sum(log_q == -Inf)) 0
           else -Inf)
  }
  if (all(log_p == log_p[1L]) && all(log_q == log_q[1L])) {
    return(lchoose(n, r) + (if (r > 0) r * mean(log_p) else 0) +
             (if (r < n) (n - r) * mean(log_q) else 0))
  }
  m <- max(log_p)
  a <- log_mean_exp(log_p - m)
  b <- log_mean_exp(2 * (log_p - m))
  n_star <- n * exp(2 * a - b)
  # The program's allowance for the rounding of n*, which also takes r = n
  # with a spread at rounding level as equal points.
  if (n_star < r * (1 - 4 * N * .Machine$double.eps)) return(-Inf)
  if (r == n) return(n * mean(log_p))
  log_p_star <- b - a + m
  # Inside the allowance the row is read at n* = r.
  if (n_star < r) return(r * log_p_star)
  log1m_p_star <- if (log_p_star < -log(2)) {
    log1p(-exp(log_p_star))
  } else {
    log_mean_exp(log_p + log_q - m) - a
  }
  lgamma(n_star + 1) - lgamma(r + 1) - lgamma(n_star - r + 1) +
    (if (r > 0) r * log_p_star else 0) + (n_star - r) * log1m_p_star
}

# The binary program with the two-parameter binomial for its aggregate rows
# (`agd_family = 2`).
families$binomial2 <- utils::modifyList(families$binomial, list(
  agd = function(d, eta, k, aux) {
    binomial2_row(d$r_agd[k], d$n_agd[k], log_event(eta, d$link),
                  log_nonevent(eta, d$link))
  }
))
# Pairs of likelihoods on one scale. A binary outcome by follow-up time t
# under the complementary log-log link with the offset log(t) has the event
# probability 1 - exp(-t * rate) of a constant rate, the rate of the counts.
# The binary program with Poisson aggregate rows (`agd_family = 3`): its
# estimands are the count program's rates and rate ratios.
families$binomial_poisson <- utils::modifyList(families$poisson, list(
  program = "mlumr_binary",
  ipd = function(d, eta, i, aux) {
    families$binomial$ipd(d, eta + log(d$follow_up_ipd[i]), i, aux)
  },
  # Only the aggregate rows are sampling statements.
  dropped = function(d) -sum(lgamma(d$r_agd + 1))
))
# The count program with binary aggregate rows (`agd_family` 1 and 2), each
# with its follow-up time. Their target weights weight them in a population.
binary_rows <- function(row) {
  function(d, eta, k, aux) {
    eta <- eta + log(d$follow_up_agd[k])
    row(d$r_agd[k], d$n_agd[k], log_event(eta, 3L), log_nonevent(eta, 3L))
  }
}
families$poisson_binomial <- utils::modifyList(families$poisson, list(
  agd = binary_rows(binomial_row),
  dropped = function(d) -sum(lgamma(d$y_ipd + 1))
))
families$poisson_binomial2 <- utils::modifyList(families$poisson_binomial, list(
  agd = binary_rows(binomial2_row)
))
# The count program with the negative binomial on one side only.
families$negbinomial_poisson <- utils::modifyList(families$negbinomial, list(
  agd = families$poisson$agd,
  dropped = function(d) -sum(lgamma(d$r_agd + 1))
))
families$poisson_negbinomial <- utils::modifyList(families$negbinomial, list(
  ipd = families$poisson$ipd,
  dropped = function(d) -sum(lgamma(d$y_ipd + 1))
))

# The families again with some aggregate rows given as strata. `row` is the
# log likelihood of a stratified row given the log weights of its points;
# the weighted kernels are those of count-row-reference.R, which the gate
# scripts source beside this file. Unstratified rows keep the family's own.
with_strata <- function(fam, row) {
  plain <- fam$agd
  utils::modifyList(fam, list(agd = function(d, eta, k, aux) {
    if (!stratified_row(d, k)) return(plain(d, eta, k, aux))
    c <- d$c_int[k, ]
    row(d, eta, k, aux, log(c) - log(sum(c)))
  }))
}
binary_strata <- function(two, link = function(d) d$link,
                          offset = function(d, k) 0) {
  function(d, eta, k, aux, log_w) {
    eta <- eta + offset(d, k)
    log_p <- log_event(eta, link(d))
    log_q <- log_nonevent(eta, link(d))
    if (two) {
      binomial2_row_weighted(d$r_agd[k], d$n_agd[k], log_p, log_q,
                             d$c_int[k, ])
    } else {
      binomial_row_weighted(d$r_agd[k], d$n_agd[k], log_p, log_q, log_w)
    }
  }
}
poisson_strata <- function(d, eta, k, aux, log_w) {
  stats::dpois(d$r_agd[k], d$E_agd[k] * exp(log_wmean_exp(eta, log_w)),
               log = TRUE)
}
follow_up <- function(d, k) log(d$follow_up_agd[k])
negbinomial_strata <- function(d, eta, k, aux, log_w) {
  log_mean <- log_wmean_exp(eta, log_w)
  size <- d$n_agd_patients[k] * exp(-2 * aux) *
    exp(2 * log_mean - log_wmean_exp(2 * eta, log_w))
  stats::dnbinom(d$r_agd[k], size = size, mu = d$E_agd[k] * exp(log_mean),
                 log = TRUE)
}
families$binomial_strata <- with_strata(families$binomial,
                                        binary_strata(FALSE))
families$binomial2_strata <- with_strata(families$binomial2,
                                         binary_strata(TRUE))
families$binomial_poisson_strata <- with_strata(families$binomial_poisson,
                                                poisson_strata)
families$poisson_strata <- with_strata(families$poisson, poisson_strata)
families$negbinomial_strata <- with_strata(families$negbinomial,
                                           negbinomial_strata)
families$poisson_binomial2_strata <- with_strata(
  families$poisson_binomial2,
  binary_strata(TRUE, link = function(d) 3L, offset = follow_up)
)
# A normal row given as strata: the mean of its patients' means, the points
# weighted by c / n, at the reported standard error.
normal_strata <- function(d, eta, k, aux, log_w) {
  stats::dnorm(d$y_agd[k],
               if (d$link == 1L) sum(exp(log_w) * eta) else
                 exp(log_wmean_exp(eta, log_w)),
               d$se_agd[k], log = TRUE)
}
families$normal_strata <- with_strata(families$normal, normal_strata)

# The two-moment count model (`agd_family = 5`) and the exact Poisson binomial
# of the strata (`agd_family = 6`), by the kernels of count-row-reference.R.
# The moment model reads every row at its points' weights, equal without
# strata. The exact likelihood reads a stratified row's whole counts, and a
# row without strata at the averaged probability.
count_row <- function(exact, link = function(d) d$link,
                      offset = function(d, k) 0) {
  function(d, eta, k, aux) {
    eta <- eta + offset(d, k)
    log_p <- log_event(eta, link(d))
    log_q <- log_nonevent(eta, link(d))
    r <- d$r_agd[k]
    n <- d$n_agd[k]
    if (!exact) {
      w <- point_weights(d, k)
      return(moments_row(r, n, log_p, log_q, log(w) - log(sum(w)),
                         n * w / sum(w)))
    }
    if (!stratified_row(d, k)) return(binomial_row(r, n, log_p, log_q))
    as.numeric(exact_row(r, log_p, log_q, d$c_int[k, ]))
  }
}
families$binomial_moments <- utils::modifyList(families$binomial, list(
  agd = count_row(FALSE)
))
families$binomial_exact <- utils::modifyList(families$binomial, list(
  agd = count_row(TRUE)
))
families$binomial_moments_strata <- families$binomial_moments
families$binomial_exact_strata <- families$binomial_exact
families$poisson_binomial_moments <- utils::modifyList(
  families$poisson_binomial,
  list(agd = count_row(FALSE, function(d) 3L, follow_up))
)
families$poisson_binomial_exact_strata <- utils::modifyList(
  families$poisson_binomial,
  list(agd = count_row(TRUE, function(d) 3L, follow_up))
)

# Terms of the log density at unconstrained point u (see `split_point()`):
# the priors, then one entry per patient and per
# aggregate row.
ref_terms <- function(fam, d, u) {
  parts <- split_point(fam, d, u)
  co <- coefficients_of(d, parts)
  aux <- parts$aux
  prior <- log_prior_intercepts(d, parts, co) + fam$aux_prior(d, aux)
  prior <- prior + log_prior_slopes(d, co)
  ipd <- vapply(seq_len(d$n_ipd), function(i) {
    eta <- eta_under(d, co, d$mu_ipd[i], d$X_ipd[i, , drop = FALSE])
    fam$ipd(d, eta, i, aux)
  }, numeric(1))
  agd <- vapply(seq_len(d$n_agd_rows), function(k) {
    fam$agd(d, eta_under(d, co, d$mu_agd[k], slice(d$X_int, k)), k, aux)
  }, numeric(1))
  list(prior = prior, ipd = ipd, agd = agd)
}
# The log density a program reports: without the Jacobian of its constrained
# parameters and without the terms its sampling statements drop.
ref_lp <- function(fam, d, u) {
  sum(unlist(ref_terms(fam, d, u))) - fam$dropped(d)
}
# Richardson extrapolation of central differences: error O(h^4).
ref_grad <- function(fam, d, u, h = 1e-3) {
  vapply(seq_along(u), function(j) {
    step <- function(s) {
      e <- replace(numeric(length(u)), j, s)
      (ref_lp(fam, d, u + e) - ref_lp(fam, d, u - e)) / (2 * s)
    }
    (4 * step(h / 2) - step(h)) / 3
  }, numeric(1))
}

# The generated quantities: every standardized prediction and reported
# effect, and the reported differences between slope groups.
ref_estimands <- function(fam, d, u) {
  co <- coefficients_of(d, split_point(fam, d, u))
  c(fam$estimands(d, co),
    list(delta_beta = lapply(seq_len(d$n_delta), function(e) {
      co$beta[[d$delta_slope[e]]] - co$beta[[d$delta_ref[e]]]
    })))
}

points_for <- function(n) {
  set.seed(2026)
  c(list(numeric(n)), replicate(6L, stats::rnorm(n, 0, 0.6), simplify = FALSE))
}
# The points a case is evaluated at: the shared ones, then any the case
# adds in `case$points` to reach a branch the shared ones do not.
case_points <- function(fam, case) {
  c(points_for(n_unconstrained(fam, case$data)), case$points)
}

# Stan's derivative of std_normal_lcdf(), which the probit helpers call, is
# itself inexact: the gradient of a probit case differs from central
# differences of the same program's own log density by up to 6.2e-6 of the
# largest gradient component, while the logit and cloglog cases agree to
# 1e-10. The log density is unaffected. The probit gradient is therefore
# compared within this fraction of the largest component, by the gate and by
# layout-rstan-check.R alike.
probit_slack <- 5e-5
# The step of the reference gradient. The log mass of the two-moment count
# model (`agd_family = 5`) has a continuous gradient, but its curvature jumps
# where the expected count of a row's smaller tail is a whole number, and a
# difference window of 1e-3 straddles such a point in about one gradient
# point in five. Those cases are differenced with a step of 1e-5; every
# other case keeps 1e-3. The gate and layout-rstan-check.R read it alike.
grad_step <- function(case) {
  if (isTRUE(case$data$agd_family == 5L)) 1e-5 else 1e-3
}
is_probit <- function(case) {
  sub("_strata$", "", case$family) %in%
    c("binomial", "binomial2", "binomial_moments", "binomial_exact") &&
    case$data$link == 2L
}
