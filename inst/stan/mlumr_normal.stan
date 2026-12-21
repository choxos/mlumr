// ML-UMR: continuous outcomes.
// Normal likelihood for individual patient data and for the reported mean and
// standard error of each aggregate arm, the arm's mean averaged over its
// covariate distribution.
//
// The linear predictor of a patient or an integration point is
// mu[a] + x' beta[s]: an intercept a, one per treatment or one per study of a
// treatment, and a slope group s, one group under the shared prognostic
// factor assumption (SPFA) and one per treatment under the relaxed model.
// With two treatments, mu[1] is the index and mu[2] the comparator intercept.
// Hierarchical intercepts (layout_data.stan) are mu_0 + d_trt + tau * z for
// the arms of a treatment, and are not rotated by the QR step.
//
// The (intercepts + covariates) design is supplied as `Xq_*` (raw centered
// design when qr = 0, scaled thin-QR factor Q when qr = 1); coefficients are
// recovered as `allbeta = R_inv * beta_tilde`. See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.
//
// A row given as strata (set_strata()) has whole counts c of its n patients
// at its points. Its mean is the average over its points weighted by c / n,
// sum c g^-1(eta) / n, which is the mean of the row's patients written out
// one point each. The variance of its reported mean is se_agd^2, as reported,
// as for every row: the program reads no spread of the predictor over a
// row's points into it, with or without strata.

functions {
#include include/priors_functions.stan
#include include/numerical_functions.stan
// The strata functions read the binary functions, which this program does
// not otherwise call.
#include include/binary_functions.stan
#include include/binomial2_functions.stan
#include include/binomial_moments_functions.stan
#include include/binomial_exact_functions.stan
#include include/strata_functions.stan
#include include/layout_functions.stan

  // One body for the aggregate rows whatever the coefficients are; the
  // model block passes `beta_tilde` itself, or with hierarchical intercepts
  // `mu` followed by `beta_tilde` (transformed data checks that R_inv is the
  // identity on them, so they are `mu`). Each row is added to target in
  // turn, in the order of the rows.
  void normal_agd_lp(vector coef, data array[] matrix Xq_int,
                     data array[] real y_agd, data array[] real se_agd,
                     data int link, data int n_int) {
    for (k in 1:size(y_agd)) {
      vector[n_int] theta_agd_int = Xq_int[k] * coef;
      if (link == 1) {
        real theta_agd_bar = mean(theta_agd_int);
        y_agd[k] ~ normal(theta_agd_bar, se_agd[k]);
      } else {
        real mu_agd_bar = exp(log_mean_exp_vec(theta_agd_int));
        y_agd[k] ~ normal(mu_agd_bar, se_agd[k]);
      }
    }
  }

  // The mean of a row's points on the link scale: the mean of the predictor
  // under the identity link, the log of the mean of exp(predictor) under the
  // log link; weighted by c / n on a row given as strata, unweighted
  // otherwise, as in normal_agd_lp().
  real normal_row_link_mean(vector theta, int link, int row_weighted,
                            vector log_w) {
    if (link == 1) {
      if (row_weighted) return dot_product(exp(log_w), theta);
      return mean(theta);
    }
    if (row_weighted) return log_wmean_exp(theta, log_w);
    return log_mean_exp_vec(theta);
  }

  // The aggregate rows of a fit with strata, one body whatever the
  // coefficients are (see normal_agd_lp()).
  void normal_rows_weighted_lp(vector coef, data array[] matrix Xq_int,
                               data array[] real y_agd,
                               data array[] real se_agd, data int link,
                               data array[] int row_weighted,
                               data array[] vector log_w) {
    for (k in 1:size(y_agd)) {
      real m = normal_row_link_mean(Xq_int[k] * coef, link, row_weighted[k],
                                    log_w[k]);
      y_agd[k] ~ normal(link == 1 ? m : exp(m), se_agd[k]);
    }
  }
}

data {
  // IPD contributes individual observations.
  int<lower=0> n_ipd;
  vector[n_ipd] y_ipd;
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // AgD contributes a mean and its standard error per arm or reported
  // subgroup. y_agd and se_agd must be on the original outcome scale.
  int<lower=0> n_agd_rows;
  array[n_agd_rows] real y_agd;
  // set_agd() rejects a non-positive standard error, so the normal density
  // below never sees a zero scale.
  array[n_agd_rows] real<lower=1e-12> se_agd;
  // Weights of the rows of a population in the estimands: each row's
  // outcome_n, which R requires in a population of two or more rows, or 1
  // for a row without it that is a population of its own. Not the
  // likelihood's precision weights: they set the population an effect targets.
  vector<lower=0>[n_agd_rows] agd_weight;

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

#include include/priors_sigma_hyperparameters.stan

  int<lower=1,upper=2> link;

  // AgD rows of a population are weighted by `agd_weight`.
#include include/estimand_data.stan
}

transformed data {
#include include/layout_transformed_data.stan
  array[n_agd_rows] int row_weighted = strata_rows(n_agd_rows, weighted,
                                                   stratified);
  array[n_agd_rows] vector[n_int] log_w_int
    = point_log_weights(n_agd_rows, row_weighted, c_int, n_int);
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
  real<lower=0> sigma;                   // residual SD, common to all patients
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
  // IPD linear predictor via the (possibly QR-rotated) design.
  vector[n_ipd] theta_ipd;
  if (hierarchical) {
    vector[nB] coef = design_coefficients(beta_tilde, hierarchical, mu_0,
                                          d_trt, tau, z_mu, trt_of_mu);
    allbeta = qr ? R_inv * coef : coef;
    theta_ipd = Xq_ipd * coef;
  } else {
    // The coefficients are `beta_tilde` itself, read without a copy.
    if (qr)
      allbeta = R_inv * beta_tilde;
    else
      allbeta = beta_tilde;
    theta_ipd = Xq_ipd * beta_tilde;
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
  // sigma has <lower=0> so normal / student_t become half-*
  target += log_prior_sigma(sigma, prior_sigma_location, prior_sigma_scale,
                            prior_sigma_dist, prior_sigma_df);

  // IPD likelihood. For log link, theta is transformed to the outcome scale.
  // Keep the fused GLM for the (default) non-QR identity-link path.
  if (link == 1) {
    if (qr || ipd_slope == 0)
      y_ipd ~ normal(theta_ipd, sigma);
    else if (ipd_mu > 0)
      y_ipd ~ normal_id_glm(X_ipd, mu[ipd_mu], beta[ipd_slope], sigma);
    else
      y_ipd ~ normal_id_glm(X_ipd, mu[mu_ipd], beta[ipd_slope], sigma);
  } else {
    y_ipd ~ normal(exp(theta_ipd), sigma);
  }

  // AgD likelihood matches the reported mean and standard error on the
  // original outcome scale after marginalizing over the row's covariates.
  if (weighted) {
    // Rows with strata read their weights; the others are unchanged.
    vector[hierarchical ? nB : 0] coef_h;
    if (hierarchical) coef_h = append_row(mu, beta_tilde);
    normal_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int, y_agd,
                            se_agd, link, row_weighted, log_w_int);
  } else if (hierarchical) {
    normal_agd_lp(append_row(mu, beta_tilde), Xq_int, y_agd, se_agd, link,
                  n_int);
  } else {
    normal_agd_lp(beta_tilde, Xq_int, y_agd, se_agd, link, n_int);
  }
}

generated quantities {
  // Marginal effects: the mean under intercept `effect_mu` minus the mean
  // under `effect_ref`, both standardized to population `effect_pop`.
  vector[n_effect] delta;

  // Absolute predictions: `y_pop[a, p]` is the mean outcome under intercept a
  // standardized to population p, and `link_y_pop[a, p]` the same mean on the
  // link scale.
  matrix[n_mu, n_pop] y_pop;
  matrix[n_mu, n_pop] link_y_pop;

  // Effect modification parameters (difference in regression coefficients)
  array[n_delta] vector[n_cov] delta_beta;

  // Pointwise log-likelihoods keep IPD observations and AgD rows separate.
  // This is the contract used by loo(), waic(), and DIC helpers.
  vector[n_ipd] log_lik_ipd;
  vector[n_agd_rows] log_lik_agd;

  for (a in 1:n_mu) {
    vector[n_cov] b = beta[slope_of_mu[a]];
    // Patients: the intercept applied to every patient's covariates.
    vector[n_ipd] theta_a = mu[a] + X_ipd * b;
    // AgD rows: the average over each row's integration points, on the
    // outcome scale under the identity link and its logarithm under the log
    // link, weighted on a row given as strata.
    vector[n_agd_rows] row_a;
    for (k in 1:n_agd_rows) {
      vector[n_int] theta_k = mu[a] + X_int[k] * b;
      row_a[k] = normal_row_link_mean(theta_k, link, row_weighted[k],
                                      log_w_int[k]);
    }
    for (p in 1:n_pop) {
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        link_y_pop[a, p] = link == 1 ? mean(theta_a[rows])
                                     : log_mean_exp_vec(theta_a[rows]);
      } else {
        // The target population is the `agd_weight`-weighted mixture of its
        // AgD rows, so splitting one population into two rows does not change
        // the estimand. This weighting is deliberately separate from the
        // likelihood's precision (1/se^2) weighting.
        array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
        vector[n_agd_pop[p]] weights = agd_weight[rows];
        link_y_pop[a, p] = link == 1
          ? dot_product(weights, row_a[rows]) / sum(weights)
          : log_weighted_mean_exp_vec(row_a[rows], weights);
      }
      y_pop[a, p] = link == 1 ? link_y_pop[a, p] : exp(link_y_pop[a, p]);
    }
  }

  for (e in 1:n_effect) {
    int a = effect_mu[e];
    int r = effect_ref[e];
    int p = effect_pop[e];
    delta[e] = link == 1 ? y_pop[a, p] - y_pop[r, p]
                         : exp_difference(link_y_pop[a, p], link_y_pop[r, p]);
  }

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  // Per-observation log-likelihoods
  for (i in 1:n_ipd)
    log_lik_ipd[i] = normal_lpdf(y_ipd[i] | link == 1 ? theta_ipd[i]
                                                       : exp(theta_ipd[i]),
                                 sigma);

  for (k in 1:n_agd_rows) {
    vector[n_int] theta_agd_int = mu[mu_agd[k]] +
                                  X_int[k] * beta[slope_of_mu[mu_agd[k]]];
    if (row_weighted[k]) {
      real m = normal_row_link_mean(theta_agd_int, link, 1, log_w_int[k]);
      log_lik_agd[k] = normal_lpdf(y_agd[k] | link == 1 ? m : exp(m),
                                   se_agd[k]);
    } else if (link == 1) {
      real theta_agd_bar = mean(theta_agd_int);
      log_lik_agd[k] = normal_lpdf(y_agd[k] | theta_agd_bar, se_agd[k]);
    } else {
      real mu_agd_bar = exp(log_mean_exp_vec(theta_agd_int));
      log_lik_agd[k] = normal_lpdf(y_agd[k] | mu_agd_bar, se_agd[k]);
    }
  }

  vector[n_layout_prior + 1] lprior_parts;
#include include/layout_prior_parts.stan
  lprior_parts[n_layout_prior + 1]
    = log_prior_sigma(sigma, prior_sigma_location, prior_sigma_scale,
                      prior_sigma_dist, prior_sigma_df);
  real lprior = sum(lprior_parts);
}
