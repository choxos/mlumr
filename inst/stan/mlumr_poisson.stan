// ML-UMR: count outcomes.
// Poisson or negative binomial likelihood for individual patient data and
// for the event count of each aggregate arm, the arm's rate averaged over its
// covariate distribution.
//
// The negative binomial is NB2: a patient's count has variance
// mean + mean^2 / phi, the Poisson with its mean multiplied by a gamma
// variable of mean 1 and standard deviation 1 / sqrt(phi), drawn for each
// patient. The sampled parameter is that standard deviation, so that the
// Poisson model is the value 0.
//
// The log rate of a patient or an integration point is mu[a] + x' beta[s]:
// an intercept a, one per treatment or one per study of a treatment, and a
// slope group s, one group under the shared prognostic factor assumption
// (SPFA) and one per treatment under the relaxed model. With two treatments,
// mu[1] is the index and mu[2] the comparator intercept.
// Hierarchical intercepts (layout_data.stan) are mu_0 + d_trt + tau * z for
// the arms of a treatment, and are not rotated by the QR step.
//
// The (intercepts + covariates) design is supplied as `Xq_*` (raw centered
// design when qr = 0, scaled thin-QR factor Q when qr = 1); coefficients are
// recovered as `allbeta = R_inv * beta_tilde`. See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.

functions {
#include include/priors_functions.stan
#include include/numerical_functions.stan
#include include/layout_functions.stan

  // Log probability of an aggregate arm's total count under the negative
  // binomial. `log_rate` holds the log rate at the arm's integration points
  // and `n` the number of its patients.
  //
  // The total of n independent NB2 counts with one phi is itself NB2, of
  // size n * phi, only when the patients share a mean. Their means differ
  // with the covariates, so the total is given the NB2 distribution with the
  // mean and the variance it has given the patients' covariates: size
  // n * phi * (mean rate)^2 / mean(rate^2), the averages over the patients
  // replaced by averages over the arm's covariate distribution. As phi
  // grows this is the Poisson total of the other likelihood. The patients
  // of an arm are taken to have equal exposures, as only their total is
  // reported.
  real nb2_arm_total_lpmf(int r, real log_exposure, vector log_rate, real n,
                          real phi) {
    int n_int = rows(log_rate);
    real log_mean_rate = log_sum_exp(log_rate) - log(n_int);
    real log_mean_square = log_sum_exp(2 * log_rate) - log(n_int);
    real size = n * phi * exp(2 * log_mean_rate - log_mean_square);
    return neg_binomial_2_log_lupmf(r | log_exposure + log_mean_rate, size);
  }

  // One body for the aggregate rows whatever the coefficients are; the
  // model block passes `beta_tilde` itself, or with hierarchical intercepts
  // `mu` followed by `beta_tilde` (transformed data checks that R_inv is the
  // identity on them, so they are `mu`). Each row is added to target in
  // turn, in the order of the rows.
  void nb2_agd_lp(vector coef, data array[] matrix Xq_int,
                  data array[] int r_agd, data array[] real E_agd,
                  data vector n_agd_patients, real phi) {
    for (k in 1:size(r_agd))
      r_agd[k] ~ nb2_arm_total(log(E_agd[k]), Xq_int[k] * coef,
                               n_agd_patients[k], phi);
  }

  // The same for the Poisson rows, which use the average rate, not the
  // average log rate.
  void poisson_agd_lp(vector coef, data array[] matrix Xq_int,
                      data array[] int r_agd, data array[] real E_agd,
                      data int n_int) {
    for (k in 1:size(r_agd)) {
      vector[n_int] log_lambda_agd_int = Xq_int[k] * coef;
      real log_lambda_agd_bar = log(E_agd[k]) + log_sum_exp(log_lambda_agd_int) - log(n_int);
      r_agd[k] ~ poisson_log(log_lambda_agd_bar);
    }
  }
}

data {
  // IPD contributes individual counts.
  int<lower=0> n_ipd;
  array[n_ipd] int<lower=0> y_ipd;
  // Exposure is a log offset in the IPD likelihood. set_ipd() rejects a
  // non-positive exposure, so the logarithm below is finite.
  vector<lower=1e-12>[n_ipd] E_ipd;
  int<lower=1> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // AgD contributes an event count and its total exposure per arm or
  // reported subgroup.
  int<lower=0> n_agd_rows;
  array[n_agd_rows] int<lower=0> r_agd;
  array[n_agd_rows] real<lower=1e-12> E_agd;

  // 0: Poisson. 1: negative binomial (NB2).
  int<lower=0,upper=1> overdispersed;
  // The patients behind each AgD row, which the negative binomial needs for
  // the dispersion of the row's total.
  vector<lower=1>[overdispersed ? n_agd_rows : 0] n_agd_patients;
  // Prior on 1 / sqrt(phi), truncated at zero by the parameter's bound.
  real prior_aux_location;
  real<lower=0> prior_aux_scale;
  int<lower=0,upper=2> prior_aux_dist;
  real<lower=0> prior_aux_df;

  // Row-specific integration points approximate each AgD covariate distribution.
  int<lower=1> n_int;
  array[n_agd_rows] matrix[n_int, n_cov] X_int;   // centered covariates

#include include/layout_data.stan

  int<lower=1,upper=1> link;

  // AgD rows of a population are weighted by their exposures.
#include include/estimand_data.stan
}

transformed data {
#include include/layout_transformed_data.stan
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
  // Standard deviation of the patient-level gamma multiplier, 1 / sqrt(phi).
  vector<lower=0>[overdispersed] inv_sqrt_phi;
  // Hierarchical intercepts (sizes zero otherwise): the mean intercept of
  // treatment 1, the differences of the other treatments from it, the
  // between-study SD and the standardized deviation of each intercept.
  vector[hierarchical] mu_0;
  vector[hierarchical ? n_trt - 1 : 0] d_trt;
  vector<lower=0>[hierarchical] tau;
  vector[hierarchical ? n_mu : 0] z_mu;
}

transformed parameters {
  // Recover original-scale coefficients. allbeta = R_inv * coef is affine
  // in data, so no Jacobian is needed for priors placed on the originals.
  vector[nB] allbeta;
  vector[n_mu] mu;
  array[n_slope] vector[n_cov] beta;
  // IPD log expected count via the (possibly QR-rotated) design.
  vector[n_ipd] log_lambda_ipd;
  // NB2 size: the variance of a count is mean + mean^2 / phi.
  vector<lower=0>[overdispersed] phi = inv_square(inv_sqrt_phi);
  if (hierarchical) {
    vector[nB] coef = design_coefficients(beta_tilde, hierarchical, mu_0,
                                          d_trt, tau, z_mu, trt_of_mu);
    allbeta = qr ? R_inv * coef : coef;
    log_lambda_ipd = Xq_ipd * coef + log(E_ipd);
  } else {
    // The coefficients are `beta_tilde` itself, read without a copy.
    if (qr)
      allbeta = R_inv * beta_tilde;
    else
      allbeta = beta_tilde;
    log_lambda_ipd = Xq_ipd * beta_tilde + log(E_ipd);
  }
  mu = head(allbeta, n_mu);
  beta = slope_groups(allbeta, coef_of_slope, slope_start, n_cov);
}

model {
  // Priors on the original-scale parameters.
  if (hierarchical) {
    target += log_prior_scalar(mu_0[1], prior_intercept_mean,
                               prior_intercept_sd, prior_intercept_dist,
                               prior_intercept_df);
    target += log_prior_vector(d_trt, rep_vector(prior_trt_mean, n_trt - 1),
                               rep_vector(prior_trt_sd, n_trt - 1),
                               prior_trt_dist, prior_trt_df);
    target += log_prior_sigma(tau[1], prior_het_location, prior_het_scale,
                              prior_het_dist, prior_het_df);
    target += std_normal_lpdf(z_mu);
  } else {
    for (a in 1:n_mu)
      target += log_prior_scalar(mu[a], prior_intercept_mean, prior_intercept_sd,
                                 prior_intercept_dist, prior_intercept_df);
  }
  // One prior per slope parameter, from the first group that uses it. A
  // group that is first to use all its slopes takes them whole, the cheaper
  // form, which is every group of a block map.
  for (s in 1:n_slope) {
    if (n_own[s] == n_cov) {
      target += log_prior_vector(beta[s], prior_slope_mean[s],
                                 prior_slope_sd[s], prior_slope_dist[s],
                                 prior_slope_df[s]);
    } else {
      array[n_own[s]] int own = own_cov[s, 1:n_own[s]];
      target += log_prior_vector(beta[s][own], prior_slope_mean[s][own],
                                 prior_slope_sd[s][own], prior_slope_dist[s],
                                 prior_slope_df[s]);
    }
  }

  if (overdispersed) {
    target += log_prior_sigma(inv_sqrt_phi[1], prior_aux_location,
                              prior_aux_scale, prior_aux_dist,
                              prior_aux_df);

    // IPD likelihood. Not the fused GLM form of the Poisson branch:
    // neg_binomial_2_log_glm loses all accuracy as phi grows, and the
    // Poisson model is the limit this parameter must be able to approach.
    y_ipd ~ neg_binomial_2_log(log_lambda_ipd, phi[1]);

    if (hierarchical)
      nb2_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, E_agd,
                 n_agd_patients, phi[1]);
    else
      nb2_agd_lp(beta_tilde, Xq_int, r_agd, E_agd, n_agd_patients, phi[1]);
  } else {
    // IPD likelihood. Keep the fused GLM for the (default) non-QR path.
    if (qr || ipd_slope == 0)
      y_ipd ~ poisson_log(log_lambda_ipd);
    else if (ipd_mu > 0)
      y_ipd ~ poisson_log_glm(X_ipd, mu[ipd_mu] + log(E_ipd), beta[ipd_slope]);
    else
      y_ipd ~ poisson_log_glm(X_ipd, mu[mu_ipd] + log(E_ipd), beta[ipd_slope]);

    // The AgD likelihood uses the average rate, not the average log rate.
    if (hierarchical)
      poisson_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, E_agd, n_int);
    else
      poisson_agd_lp(beta_tilde, Xq_int, r_agd, E_agd, n_int);
  }
}

generated quantities {
  // Marginal effects: the rate under intercept `effect_mu` over the rate
  // under `effect_ref`, both standardized to population `effect_pop`.
  vector[n_effect] delta;

  // Absolute predictions: `rate_pop[a, p]` is the rate per unit exposure
  // under intercept a standardized to population p, with its logarithm.
  matrix[n_mu, n_pop] rate_pop;
  matrix[n_mu, n_pop] log_rate_pop;

  // Effect modification parameters (difference in regression coefficients)
  array[n_delta] vector[n_cov] delta_beta;

  // Pointwise log-likelihoods keep IPD observations and AgD rows separate.
  // This is the contract used by loo(), waic(), and DIC helpers.
  vector[n_ipd] log_lik_ipd;
  vector[n_agd_rows] log_lik_agd;

  for (a in 1:n_mu) {
    vector[n_cov] b = beta[slope_of_mu[a]];
    // Patients: the intercept applied to every patient's covariates.
    vector[n_ipd] log_rate_i = mu[a] + X_ipd * b;
    // AgD rows: the average over each row's integration points.
    vector[n_agd_rows] log_rate_k;
    for (k in 1:n_agd_rows)
      log_rate_k[k] = log_mean_exp_vec(mu[a] + X_int[k] * b);
    for (p in 1:n_pop) {
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        log_rate_pop[a, p] = log_mean_exp_vec(log_rate_i[rows]);
      } else {
        // AgD rows are weighted by their exposures.
        array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
        log_rate_pop[a, p] = log_weighted_mean_exp_vec(log_rate_k[rows],
                                                       to_vector(E_agd[rows]));
      }
      rate_pop[a, p] = exp(log_rate_pop[a, p]);
    }
  }

  for (e in 1:n_effect)
    delta[e] = exp(log_rate_pop[effect_mu[e], effect_pop[e]] -
                   log_rate_pop[effect_ref[e], effect_pop[e]]);

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  for (i in 1:n_ipd) {
    if (overdispersed)
      log_lik_ipd[i] = neg_binomial_2_log_lpmf(y_ipd[i] | log_lambda_ipd[i], phi[1]);
    else
      log_lik_ipd[i] = poisson_log_lpmf(y_ipd[i] | log_lambda_ipd[i]);
  }

  for (k in 1:n_agd_rows) {
    vector[n_int] log_lambda_agd_int = mu[mu_agd[k]] +
                                       X_int[k] * beta[slope_of_mu[mu_agd[k]]];
    if (overdispersed) {
      log_lik_agd[k] = nb2_arm_total_lpmf(r_agd[k] | log(E_agd[k]),
                                          log_lambda_agd_int,
                                          n_agd_patients[k], phi[1]);
    } else {
      real log_lambda_agd_bar = log(E_agd[k]) + log_sum_exp(log_lambda_agd_int) - log(n_int);
      log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log_lambda_agd_bar);
    }
  }
}
