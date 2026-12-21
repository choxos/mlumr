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
// The two sides may take different likelihoods (`ipd_overdispersed`,
// `agd_family`): the negative binomial for one and the Poisson for the
// other, or binary aggregate rows, events by a follow-up time t of each row,
// with the complementary log-log link and the offset log(t). Under a
// constant hazard, cloglog(P(event by t)) = log(t) + log(hazard), so the
// binary rows share the log rate of the counts. The estimands are rates
// either way.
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
#include include/binary_functions.stan
#include include/binomial2_functions.stan
#include include/binomial_moments_functions.stan
#include include/binomial_exact_functions.stan
#include include/row_weight_functions.stan
#include include/strata_functions.stan
#include include/count_functions.stan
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

  // The same over weighted points, for a row with strata; a row without
  // strata is nb2_arm_total_lpmf() itself.
  real nb2_arm_total_weighted_lpmf(int r, real log_exposure, vector log_rate,
                                   real n, real phi, int row_weighted,
                                   vector log_w) {
    if (!row_weighted)
      return nb2_arm_total_lupmf(r | log_exposure, log_rate, n, phi);
    real log_mean_rate = log_wmean_exp(log_rate, log_w);
    real ratio = exp(2 * log_mean_rate - log_wmean_exp(2 * log_rate, log_w));
    return neg_binomial_2_log_lupmf(r | log_exposure + log_mean_rate,
                                    n * phi * ratio);
  }
  void nb2_rows_weighted_lp(vector coef, data array[] matrix Xq_int,
                            data array[] int r_agd, data array[] real E_agd,
                            data vector n_agd_patients, real phi,
                            data array[] int row_weighted,
                            data array[] vector log_w) {
    for (k in 1:size(r_agd))
      r_agd[k] ~ nb2_arm_total_weighted(log(E_agd[k]), Xq_int[k] * coef,
                                        n_agd_patients[k], phi,
                                        row_weighted[k], log_w[k]);
  }

  // The Poisson rows are poisson_agd_lp() of count_functions.stan.

  // The same for binary rows: r_agd[k] events among n_agd[k] patients by the
  // follow-up time whose logarithm is log_follow_up_agd[k], at the event
  // probability averaged over the row's covariates (complementary log-log
  // link), or under the two-parameter binomial.
  void binomial_agd_lp(vector coef, data array[] matrix Xq_int,
                       data array[] int r_agd, data array[] int n_agd,
                       data vector log_follow_up_agd, data int n_int,
                       data int two_parameter) {
    for (k in 1:size(r_agd)) {
      vector[n_int] eta_int = Xq_int[k] * coef + log_follow_up_agd[k];
      if (two_parameter)
        target += integrated_binomial2_lpmf(r_agd[k] | n_agd[k], eta_int, 3);
      else
        target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, 3);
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
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // AgD contributes an event count and its total exposure per arm or
  // reported subgroup.
  int<lower=0> n_agd_rows;
  array[n_agd_rows] int<lower=0> r_agd;
  // For binary rows the exposure is n_agd * follow-up, which the program
  // does not read.
  array[n_agd_rows] real<lower=1e-12> E_agd;
  // The weight of each row in its population's estimands, and nowhere else.
  array[n_agd_rows] real<lower=1e-12> agd_target_weight;

  // 1: some likelihood is the negative binomial (NB2), so the dispersion is
  // a parameter. 0: none is.
  int<lower=0,upper=1> overdispersed;
  // Likelihood of the patients. 0: Poisson. 1: negative binomial.
  int<lower=0,upper=1> ipd_overdispersed;
  // Likelihood of the AgD rows. 1: binomial at the averaged probability.
  // 2: two-parameter binomial. Both read `n_agd` and `follow_up_agd`.
  // 3: Poisson. 4: negative binomial.
  int<lower=1,upper=6> agd_family;
  array[agd_family != 3 && agd_family != 4 ? n_agd_rows : 0] int<lower=1> n_agd;
  vector<lower=1e-12>[agd_family != 3 && agd_family != 4 ? n_agd_rows : 0]
    follow_up_agd;
  // The patients behind each AgD row, which the negative binomial needs for
  // the dispersion of the row's total.
  vector<lower=1>[agd_family == 4 ? n_agd_rows : 0] n_agd_patients;
  // Prior on 1 / sqrt(phi), truncated at zero by the parameter's bound.
  real prior_aux_location;
  real<lower=0> prior_aux_scale;
  int<lower=0,upper=4> prior_aux_dist;
  real<lower=0> prior_aux_df;

  // Row-specific integration points approximate each AgD covariate distribution.
  int<lower=1> n_int;
  array[n_agd_rows] matrix[n_int, n_cov] X_int;   // centered covariates
  // Strata (set_strata()): whole counts of a stratified row's patients at
  // its points, 0 on padding. With `weighted = 0` no row has strata and
  // every aggregate site keeps its unweighted expression.
  int<lower=0,upper=1> weighted;
  array[weighted ? n_agd_rows : 0] int<lower=0,upper=1> stratified;
  array[weighted ? n_agd_rows : 0, n_int] int<lower=0> c_int;

#include include/layout_data.stan

  int<lower=1,upper=1> link;

  // AgD rows of a population are weighted by their exposures.
#include include/estimand_data.stan
}

transformed data {
#include include/layout_transformed_data.stan
  vector[agd_family != 3 && agd_family != 4 ? n_agd_rows : 0] log_follow_up_agd
    = log(follow_up_agd);
  array[n_agd_rows] int row_weighted = strata_rows(n_agd_rows, weighted,
                                                   stratified);
  array[n_agd_rows] vector[n_int] log_w_int
    = point_log_weights(n_agd_rows, row_weighted, c_int, n_int);
  // Codes 5 and 6 read every row through the weighted body, with or without
  // strata; the exact likelihood reads the log binomial coefficients of the
  // stratified rows' counts from one flat table.
  array[n_agd_rows] int exact_rows = strata_rows(n_agd_rows,
                                                 weighted && agd_family == 6,
                                                 stratified);
  array[n_agd_rows, n_int] int c_all = point_counts(n_agd_rows, weighted,
                                                    c_int, n_int);
  int n_lch = lchoose_size(n_agd_rows, exact_rows, c_all);
  vector[n_lch] lch_int = lchoose_table(n_lch, n_agd_rows, exact_rows, c_all);
  array[n_agd_rows, n_int] int lch_start = lchoose_start(n_agd_rows, n_int,
                                                         exact_rows, c_all);
  if (overdispersed != (ipd_overdispersed || agd_family == 4))
    reject("`overdispersed` must say whether either likelihood is the ",
           "negative binomial.");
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

  // The dispersion prior, then the patients, then the AgD rows, each under
  // its own likelihood.
  if (overdispersed) {
    target += log_prior_sigma(inv_sqrt_phi[1], prior_aux_location,
                              prior_aux_scale, prior_aux_dist,
                              prior_aux_df);
  }
  if (ipd_overdispersed) {
    // IPD likelihood. Not the fused GLM form of the Poisson branch:
    // neg_binomial_2_log_glm loses all accuracy as phi grows, and the
    // Poisson model is the limit this parameter must be able to approach.
    y_ipd ~ neg_binomial_2_log(log_lambda_ipd, phi[1]);
  } else {
    // IPD likelihood. Keep the fused GLM for the (default) non-QR path.
    if (qr || ipd_slope == 0)
      y_ipd ~ poisson_log(log_lambda_ipd);
    else if (ipd_mu > 0)
      y_ipd ~ poisson_log_glm(X_ipd, mu[ipd_mu] + log(E_ipd), beta[ipd_slope]);
    else
      y_ipd ~ poisson_log_glm(X_ipd, mu[mu_ipd] + log(E_ipd), beta[ipd_slope]);
  }
  if (weighted || agd_family >= 5) {
    // Rows with strata read their weights; the others are unchanged.
    vector[hierarchical ? nB : 0] coef_h;
    if (hierarchical) coef_h = append_row(mu, beta_tilde);
    if (agd_family == 4)
      nb2_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int, r_agd,
                           E_agd, n_agd_patients, phi[1], row_weighted,
                           log_w_int);
    else if (agd_family == 3)
      poisson_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int,
                               r_agd, E_agd, row_weighted, log_w_int);
    else
      binary_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int,
                              r_agd, n_agd, log_follow_up_agd, 3, agd_family,
                              row_weighted, log_w_int, c_all, lch_int,
                              lch_start);
  } else if (agd_family == 4) {
    if (hierarchical)
      nb2_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, E_agd,
                 n_agd_patients, phi[1]);
    else
      nb2_agd_lp(beta_tilde, Xq_int, r_agd, E_agd, n_agd_patients, phi[1]);
  } else if (agd_family == 3) {
    // The AgD likelihood uses the average rate, not the average log rate.
    if (hierarchical)
      poisson_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, E_agd, n_int);
    else
      poisson_agd_lp(beta_tilde, Xq_int, r_agd, E_agd, n_int);
  } else {
    if (hierarchical)
      binomial_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, n_agd,
                      log_follow_up_agd, n_int, agd_family == 2);
    else
      binomial_agd_lp(beta_tilde, Xq_int, r_agd, n_agd, log_follow_up_agd,
                      n_int, agd_family == 2);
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
    for (k in 1:n_agd_rows) {
      if (row_weighted[k])
        log_rate_k[k] = log_wmean_exp(mu[a] + X_int[k] * b, log_w_int[k]);
      else
        log_rate_k[k] = log_mean_exp_vec(mu[a] + X_int[k] * b);
    }
    for (p in 1:n_pop) {
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        log_rate_pop[a, p] = log_mean_exp_vec(log_rate_i[rows]);
      } else {
        // AgD rows are weighted by their target weights.
        array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
        log_rate_pop[a, p] = log_weighted_mean_exp_vec(log_rate_k[rows],
                                                       to_vector(agd_target_weight[rows]));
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
    if (ipd_overdispersed)
      log_lik_ipd[i] = neg_binomial_2_log_lpmf(y_ipd[i] | log_lambda_ipd[i], phi[1]);
    else
      log_lik_ipd[i] = poisson_log_lpmf(y_ipd[i] | log_lambda_ipd[i]);
  }

  for (k in 1:n_agd_rows) {
    vector[n_int] log_lambda_agd_int = mu[mu_agd[k]] +
                                       X_int[k] * beta[slope_of_mu[mu_agd[k]]];
    if (row_weighted[k] || agd_family >= 5) {
      // A row given as strata, or a binary row of code 5 or 6.
      if (agd_family == 4)
        log_lik_agd[k] = nb2_arm_total_weighted_lpmf(r_agd[k] | log(E_agd[k]),
                                                     log_lambda_agd_int,
                                                     n_agd_patients[k], phi[1],
                                                     1, log_w_int[k]);
      else if (agd_family == 3)
        log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log(E_agd[k]) +
                                                     log_wmean_exp(log_lambda_agd_int,
                                                                   log_w_int[k]));
      else
        log_lik_agd[k] = binary_row_lpmf(r_agd[k] | n_agd[k],
                                         log_lambda_agd_int + log_follow_up_agd[k],
                                         3, agd_family, row_weighted[k],
                                         log_w_int[k], c_all[k], lch_int,
                                         lch_start[k]);
    } else if (agd_family == 4) {
      log_lik_agd[k] = nb2_arm_total_lpmf(r_agd[k] | log(E_agd[k]),
                                          log_lambda_agd_int,
                                          n_agd_patients[k], phi[1]);
    } else if (agd_family == 3) {
      // The model block's expression, poisson_agd_lp() and
      // row_log_mean_rate() alike: log(E) + (log mean rate).
      real log_lambda_agd_bar = log(E_agd[k])
                                + (log_sum_exp(log_lambda_agd_int) - log(n_int));
      log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log_lambda_agd_bar);
    } else {
      vector[n_int] eta_int = log_lambda_agd_int + log_follow_up_agd[k];
      if (agd_family == 2)
        log_lik_agd[k] = integrated_binomial2_lpmf(r_agd[k] | n_agd[k], eta_int, 3);
      else
        log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, 3);
    }
  }

  vector[n_layout_prior + overdispersed] lprior_parts;
#include include/layout_prior_parts.stan
  if (overdispersed)
    lprior_parts[n_layout_prior + 1]
      = log_prior_sigma(inv_sqrt_phi[1], prior_aux_location, prior_aux_scale,
                        prior_aux_dist, prior_aux_df);
  real lprior = sum(lprior_parts);
}
