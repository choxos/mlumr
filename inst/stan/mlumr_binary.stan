// ML-UMR: binary outcomes.
// Bernoulli likelihood for individual patient data and binomial likelihood
// for aggregate arms, each arm's event probability averaged over its
// covariate distribution.
//
// The linear predictor of a patient or an integration point is
// mu[a] + x' beta[s]: an intercept a, one per treatment or one per study of a
// treatment, and a slope group s, one group under the shared prognostic
// factor assumption (SPFA) and one per treatment under the relaxed model.
// With two treatments, mu[1] is the index and mu[2] the comparator intercept.
//
// The (intercepts + covariates) design is supplied as `Xq_*`, which is either
// the raw centered design (qr = 0) or its scaled thin-QR factor Q (qr = 1).
// Its leading `n_mu` columns select a row's intercept and the remaining
// columns hold the covariates in the row's slope group. Sampling is on
// `beta_tilde`; original-scale coefficients are recovered as
// `allbeta = R_inv * beta_tilde` (R_inv = identity when qr = 0). See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.

functions {
#include include/priors_functions.stan
#include include/numerical_functions.stan
#include include/binary_functions.stan
}

data {
  // IPD contributes individual Bernoulli observations.
  int<lower=0> n_ipd;
  array[n_ipd] int<lower=0,upper=1> y_ipd;
  int<lower=1> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // AgD contributes binomial summaries, one row per arm or reported subgroup.
  int<lower=0> n_agd_rows;
  array[n_agd_rows] int<lower=1> n_agd;
  array[n_agd_rows] int<lower=0> r_agd;

  // Row-specific integration points approximate each AgD covariate distribution.
  int<lower=1> n_int;
  array[n_agd_rows] matrix[n_int, n_cov] X_int;   // centered covariates

  // Coefficient layout: `n_mu` intercepts, then `n_slope` blocks of `n_cov`
  // slopes. `slope_of_mu[a]` is the slope group that goes with intercept a.
  int<lower=1> n_mu;
  int<lower=1> n_slope;
  array[n_mu] int<lower=1,upper=n_slope> slope_of_mu;
  array[n_ipd] int<lower=1,upper=n_mu> mu_ipd;        // intercept of each patient
  array[n_agd_rows] int<lower=1,upper=n_mu> mu_agd;   // intercept of each AgD row

  // Combined (intercepts + covariates) design and optional QR reparameterization.
  int<lower=0,upper=1> qr;               // 1 = sample on the QR scale
  int<lower=1> nB;                       // design columns = n_mu + n_slope * n_cov
  matrix[n_ipd, nB] Xq_ipd;             // design for IPD rows (Q if qr = 1)
  array[n_agd_rows] matrix[n_int, nB] Xq_int;     // design for AgD integration rows
  matrix[nB, nB] R_inv;                  // R^{-1} (identity when qr = 0)

  // Priors: one for every intercept and one per slope group.
  // `_dist`: 0 = normal, 1 = student_t; `_df` is read only when dist == 1.
  real prior_intercept_mean;
  real<lower=0> prior_intercept_sd;
  int<lower=0,upper=1> prior_intercept_dist;
  real<lower=0> prior_intercept_df;
  array[n_slope] vector[n_cov] prior_slope_mean;
  array[n_slope] vector<lower=0>[n_cov] prior_slope_sd;
  array[n_slope] int<lower=0,upper=1> prior_slope_dist;
  array[n_slope] real<lower=0> prior_slope_df;

  int<lower=1,upper=3> link;

  // Target populations of the generated quantities. A population is the
  // patients with `pop_ipd == p`, equally weighted, or the AgD rows with
  // `pop_agd == p`, weighted by their sample sizes; not both. 0 = in none.
  int<lower=1> n_pop;
  array[n_ipd] int<lower=0,upper=n_pop> pop_ipd;
  array[n_agd_rows] int<lower=0,upper=n_pop> pop_agd;

  // Marginal effects to report: intercept `effect_mu` against intercept
  // `effect_ref` in population `effect_pop`.
  int<lower=0> n_effect;
  array[n_effect] int<lower=1,upper=n_mu> effect_mu;
  array[n_effect] int<lower=1,upper=n_mu> effect_ref;
  array[n_effect] int<lower=1,upper=n_pop> effect_pop;

  // Effect modification to report: the slopes of group `delta_slope` minus
  // those of group `delta_ref`.
  int<lower=0> n_delta;
  array[n_delta] int<lower=1,upper=n_slope> delta_slope;
  array[n_delta] int<lower=1,upper=n_slope> delta_ref;
}

transformed data {
  // The fused GLM takes one slope vector, so it serves the IPD likelihood
  // whenever every patient is in the same slope group (0 otherwise). When
  // every patient also has the same intercept, `ipd_mu` is that intercept
  // and the GLM takes it as a scalar (0 otherwise).
  int ipd_slope = n_ipd > 0 ? slope_of_mu[mu_ipd[1]] : 0;
  int ipd_mu = n_ipd > 0 ? mu_ipd[1] : 0;
  // Patients and AgD rows listed by population, for the generated quantities.
  array[n_pop] int n_ipd_pop = rep_array(0, n_pop);
  array[n_pop] int n_agd_pop = rep_array(0, n_pop);
  array[n_pop, n_ipd] int ipd_of_pop = rep_array(0, n_pop, n_ipd);
  array[n_pop, n_agd_rows] int agd_of_pop = rep_array(0, n_pop, n_agd_rows);

  if (nB != n_mu + n_slope * n_cov)
    reject("nB must equal n_mu + n_slope * n_cov.");
  for (i in 1:n_ipd) {
    if (slope_of_mu[mu_ipd[i]] != ipd_slope) ipd_slope = 0;
    if (mu_ipd[i] != ipd_mu) ipd_mu = 0;
    if (pop_ipd[i] > 0) {
      n_ipd_pop[pop_ipd[i]] += 1;
      ipd_of_pop[pop_ipd[i], n_ipd_pop[pop_ipd[i]]] = i;
    }
  }
  for (k in 1:n_agd_rows) {
    if (pop_agd[k] > 0) {
      n_agd_pop[pop_agd[k]] += 1;
      agd_of_pop[pop_agd[k], n_agd_pop[pop_agd[k]]] = k;
    }
  }
  for (p in 1:n_pop) {
    if ((n_ipd_pop[p] > 0) == (n_agd_pop[p] > 0))
      reject("Population ", p, " must hold patients or AgD rows, and not both.");
  }
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope groups.
  vector[nB] beta_tilde;
}

transformed parameters {
  // Recover original-scale coefficients. allbeta = R_inv * beta_tilde is affine
  // in data, so no Jacobian is needed for priors placed on the originals.
  vector[nB] allbeta = qr ? R_inv * beta_tilde : beta_tilde;
  vector[n_mu] mu = head(allbeta, n_mu);
  array[n_slope] vector[n_cov] beta;
  // IPD linear predictor via the (possibly QR-rotated) design.
  vector[n_ipd] eta_ipd = Xq_ipd * beta_tilde;
  for (s in 1:n_slope)
    beta[s] = segment(allbeta, n_mu + (s - 1) * n_cov + 1, n_cov);
}

model {
  // Priors are placed on the original-scale parameters (intercepts + slopes).
  for (a in 1:n_mu)
    target += log_prior_scalar(mu[a], prior_intercept_mean, prior_intercept_sd,
                               prior_intercept_dist, prior_intercept_df);
  for (s in 1:n_slope)
    target += log_prior_vector(beta[s], prior_slope_mean[s], prior_slope_sd[s],
                               prior_slope_dist[s], prior_slope_df[s]);

  // IPD likelihood. Keep the fused GLM for the (default) non-QR logit path;
  // otherwise use the precomputed linear predictor.
  if (link == 1) {
    if (qr || ipd_slope == 0)
      y_ipd ~ bernoulli_logit(eta_ipd);
    else if (ipd_mu > 0)
      y_ipd ~ bernoulli_logit_glm(X_ipd, mu[ipd_mu], beta[ipd_slope]);
    else
      y_ipd ~ bernoulli_logit_glm(X_ipd, mu[mu_ipd], beta[ipd_slope]);
  } else {
    for (i in 1:n_ipd)
      target += bernoulli_link_lpmf(y_ipd[i] | eta_ipd[i], link);
  }

  // The binomial AgD likelihood uses average probability, not average linear predictor.
  for (k in 1:n_agd_rows) {
    // Integrate the event probability over the row's covariate distribution.
    vector[n_int] eta_int = Xq_int[k] * beta_tilde;
    target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);
  }
}

generated quantities {
  // Estimands are marginal, response-scale population averages:
  // `p_pop[a, p]` is the event probability under intercept a standardized to
  // population p, with its log and the log of its complement.
  matrix[n_mu, n_pop] p_pop;
  matrix[n_mu, n_pop] log_p_pop;
  matrix[n_mu, n_pop] log_q_pop;
  vector[n_effect] lor;
  vector[n_effect] rd;
  vector[n_effect] rr;
  // Effect modification parameters (difference in regression coefficients)
  array[n_delta] vector[n_cov] delta_beta;
  vector[n_ipd] log_lik_ipd;
  vector[n_agd_rows] log_lik_agd;

  for (a in 1:n_mu) {
    vector[n_cov] b = beta[slope_of_mu[a]];
    // Patients: the intercept applied to every patient's covariates.
    vector[n_ipd] eta_a = mu[a] + X_ipd * b;
    vector[n_ipd] log_p_i = log_event_prob_binary_vec(eta_a, link);
    vector[n_ipd] log_q_i = log_nonevent_prob_binary_vec(eta_a, link);
    // AgD rows: the average over each row's integration points.
    vector[n_agd_rows] log_p_k;
    vector[n_agd_rows] log_q_k;
    for (k in 1:n_agd_rows) {
      vector[n_int] eta_k = mu[a] + X_int[k] * b;
      log_p_k[k] = log_mean_event_binary(eta_k, link);
      log_q_k[k] = log_mean_nonevent_binary(eta_k, link);
    }
    for (p in 1:n_pop) {
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        log_p_pop[a, p] = log_sum_exp(log_p_i[rows]) - log(n_ipd_pop[p]);
        log_q_pop[a, p] = log_sum_exp(log_q_i[rows]) - log(n_ipd_pop[p]);
      } else {
        // AgD rows are weighted by their binomial sample sizes.
        array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
        vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);
        log_p_pop[a, p] = log_weighted_mean_exp_vec(log_p_k[rows], weights);
        log_q_pop[a, p] = log_weighted_mean_exp_vec(log_q_k[rows], weights);
      }
      p_pop[a, p] = exp(log_p_pop[a, p]);
    }
  }

  // LOR is a marginal odds ratio computed from response-scale population
  // probabilities, not generally a conditional linear-predictor contrast.
  for (e in 1:n_effect) {
    int a = effect_mu[e];
    int r = effect_ref[e];
    int p = effect_pop[e];
    lor[e] = (log_p_pop[a, p] - log_q_pop[a, p]) -
             (log_p_pop[r, p] - log_q_pop[r, p]);
    rd[e] = exp_difference(log_p_pop[a, p], log_p_pop[r, p]);
    rr[e] = exp(log_p_pop[a, p] - log_p_pop[r, p]);
  }

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  // Pointwise log-likelihoods keep IPD observations and AgD rows separate.
  // This is the contract used by loo(), waic(), and DIC helpers.
  for (i in 1:n_ipd)
    log_lik_ipd[i] = bernoulli_link_lpmf(y_ipd[i] | eta_ipd[i], link);

  // AgD log-likelihood mirrors the model block for row-level diagnostics.
  for (k in 1:n_agd_rows) {
    vector[n_int] eta_int = mu[mu_agd[k]] + X_int[k] * beta[slope_of_mu[mu_agd[k]]];
    log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);
  }
}
