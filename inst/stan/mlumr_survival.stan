// ML-UMR: parametric survival (time-to-event), any number of treatments.
// Individual patient data and reconstructed pseudo-individuals of aggregate
// arms, each pseudo-individual's likelihood averaged over the integration
// points of its arm's covariate distribution.
//
// Nine parametric distributions through the integer `dist`
// (include/survival_functions.stan). The linear predictor of a patient or an
// integration point is mu[a] + x' beta[s]: an intercept a, one per treatment
// or one per arm (layout_data.stan), and a slope group s, one under the
// shared prognostic factor assumption (SPFA) and one per treatment, or class
// of treatments, under the relaxed model. It is eta for the log hazard scale
// (dist 1 to 3) or the location (dist 4 to 9). The shapes belong to a shape
// group, and intercept a takes those of group `aux_group_of_mu[a]`
// (survival_shape_data.stan). With shape regression (n_aux_cov > 0) the
// shapes of a patient or an integration point are its group's times
// exp(z' beta_aux), z its centered covariates `aux_cov`, and the generalized
// gamma's second shape likewise with beta_aux2.
//
// For two treatments, mu[1] is the index and mu[2] the comparator intercept,
// population 1 the patients and population 2 the aggregate arms, and the
// program computes what the two parametric two-treatment programs of mlumr
// 0.2.2 computed, in the same order, so that the same seed gives the same
// draws.
//
// The (intercepts + covariates) design is supplied as `Xq_*` (raw centered
// design when qr = 0, scaled thin-QR factor Q when qr = 1); coefficients are
// recovered as `allbeta = R_inv * beta_tilde`. See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.

functions {
#include include/priors_functions.stan
#include include/numerical_functions.stan
#include include/survival_functions.stan
#include include/survival_shape_functions.stan
#include include/layout_functions.stan

  // Log likelihood of each aggregate likelihood row (a pseudo-individual or
  // a tied group of them, before its multiplicity): row j of arm a averages
  // the row's likelihood over the arm's integration points, at the linear
  // predictors `Xq_int[a] * coef` and the shapes of the arm's intercept. With
  // `reuse_arm_eta` each arm's predictors are computed once, otherwise once
  // per row. The model block passes `beta_tilde` itself, or with hierarchical
  // intercepts `mu` followed by `beta_tilde`. The number of integration
  // points is passed rather than read from `Xq_int[1]`, so that a layout
  // without aggregate rows gives an empty vector.
  vector survival_agd_ll(int dist, vector coef, data array[] matrix Xq_int,
                         int n_int, data vector agd_time,
                         data vector agd_start_time, data vector agd_delay_time,
                         data array[] int agd_status, data array[] int agd_arm,
                         data array[] int mu_agd, vector aux_of_mu,
                         vector aux2_of_mu, int reuse_arm_eta) {
    int n_agd = num_elements(agd_time);
    int n_agd_rows = size(Xq_int);
    array[n_agd_rows] vector[n_int] eta_agd_arm;
    vector[n_agd] agd_ll;
    if (reuse_arm_eta)
      for (a in 1:n_agd_rows)
        eta_agd_arm[a] = Xq_int[a] * coef;
    for (j in 1:n_agd) {
      int a = agd_arm[j];
      if (!reuse_arm_eta)
        eta_agd_arm[a] = Xq_int[a] * coef;
      vector[n_int] ll;
      for (m in 1:n_int)
        ll[m] = surv_ll_status(dist, agd_time[j], agd_start_time[j],
                               agd_delay_time[j], agd_status[j],
                               eta_agd_arm[a][m], aux_of_mu[mu_agd[a]],
                               aux2_of_mu[mu_agd[a]]);
      agd_ll[j] = log_sum_exp(ll) - log(n_int);
    }
    return agd_ll;
  }

  // The same under shape regression: the shapes of arm a's integration
  // points are its intercept's times exp(X_aux_int[a] * beta_aux), computed
  // once per evaluation, and the second shape's likewise with beta_aux2 when
  // that is not empty (the generalized gamma).
  vector survival_agd_ll_reg(int dist, vector coef,
                             data array[] matrix Xq_int, int n_int,
                             data vector agd_time, data vector agd_start_time,
                             data vector agd_delay_time,
                             data array[] int agd_status,
                             data array[] int agd_arm,
                             data array[] int mu_agd, vector aux_of_mu,
                             vector aux2_of_mu, data array[] matrix X_aux_int,
                             vector beta_aux, vector beta_aux2,
                             int reuse_arm_eta) {
    int n_agd = num_elements(agd_time);
    int n_agd_rows = size(Xq_int);
    array[n_agd_rows] vector[n_int] eta_agd_arm;
    array[n_agd_rows] vector[n_int] aux_arm;
    array[n_agd_rows] vector[n_int] aux2_arm;
    vector[n_agd] out;
    for (a in 1:n_agd_rows) {
      aux_arm[a] = regressed_shape(aux_of_mu[mu_agd[a]], X_aux_int[a], beta_aux);
      if (num_elements(beta_aux2) > 0)
        aux2_arm[a] = regressed_shape(aux2_of_mu[mu_agd[a]], X_aux_int[a],
                                      beta_aux2);
      else
        aux2_arm[a] = rep_vector(aux2_of_mu[mu_agd[a]], n_int);
      if (reuse_arm_eta)
        eta_agd_arm[a] = Xq_int[a] * coef;
    }
    for (j in 1:n_agd) {
      int a = agd_arm[j];
      if (!reuse_arm_eta)
        eta_agd_arm[a] = Xq_int[a] * coef;
      vector[n_int] ll;
      for (m in 1:n_int)
        ll[m] = surv_ll_status(dist, agd_time[j], agd_start_time[j],
                               agd_delay_time[j], agd_status[j],
                               eta_agd_arm[a][m], aux_arm[a][m],
                               aux2_arm[a][m]);
      out[j] = log_sum_exp(ll) - log(n_int);
    }
    return out;
  }
}

data {
  // Individual patient data.
  int<lower=0> n_ipd;
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates (generated quantities)
  vector<lower=0>[n_ipd] ipd_time;
  vector<lower=0>[n_ipd] ipd_start_time;   // interval-censoring lower bound (else 0)
  vector<lower=0>[n_ipd] ipd_delay_time;   // delayed-entry time (0 = none)
  array[n_ipd] int<lower=0,upper=3> ipd_status;

  // Reconstructed pseudo-individuals of the aggregate arms (one AgD row per
  // arm).
  int<lower=0> n_agd;
  int<lower=0> n_agd_rows;
  vector<lower=0>[n_agd] agd_time;
  vector<lower=0>[n_agd] agd_start_time;
  vector<lower=0>[n_agd] agd_delay_time;
  array[n_agd] int<lower=0,upper=3> agd_status;
  array[n_agd] int<lower=1,upper=n_agd_rows> agd_arm;
  // Number of pseudo-individuals each row stands for (tie aggregation); 1
  // for every row otherwise.
  array[n_agd] int<lower=1> agd_count;
  // 1 = each arm's linear predictor is computed once per evaluation and
  // reused by its rows; 0 = once per row.
  int<lower=0,upper=1> reuse_arm_eta;

  // Integration points of each arm's covariate distribution.
  int<lower=1> n_int;
  array[n_agd_rows] matrix[n_int, n_cov] X_int;   // centered covariates

#include include/layout_data.stan

  // Distribution + link
  int<lower=1,upper=9> dist;
  int<lower=1,upper=1> link;                // 1 = log (only option for survival)

#include include/survival_shape_data.stan

  // HTA prediction grid
  int<lower=1> n_pred_times;
  vector<lower=0>[n_pred_times] pred_times;
  int<lower=2> n_rmst_grid;
  vector<lower=0>[n_rmst_grid] rmst_grid_times;

#include include/survival_aux_hyperparameters.stan
  // Prior of each shape regression coefficient, for one IPD SD of its
  // covariate: normal (0) or Student t (1), the same for the generalized
  // gamma's second shape.
  real prior_aux_reg_location;
  real<lower=0> prior_aux_reg_scale;
  int<lower=0,upper=1> prior_aux_reg_dist;
  real<lower=0> prior_aux_reg_df;

  // An aggregate population averages over its arms' integration points,
  // each arm weighted by `agd_row_weight`.
#include include/estimand_data.stan
  vector<lower=0>[n_agd_rows] agd_row_weight;
}

transformed data {
#include include/layout_transformed_data.stan
  // With every multiplicity equal to 1 the plain sum is kept, so the log
  // density is computed exactly as it was before the multiplicities existed.
  int tied_agd = 0;
  int nonexp = (dist != 1 && dist != 4) ? 1 : 0;   // has a shape parameter?
  int is_gengamma = (dist == 9) ? 1 : 0;           // has a second shape?
  if (n_agd > 0) tied_agd = (max(agd_count) > 1) ? 1 : 0;
#include include/survival_population_data.stan
  // Shape regression: the covariates of the shapes for the patients, the
  // integration points of each arm and the points of each population, and
  // the coefficient priors per unit of each covariate.
  matrix[n_ipd, n_aux_cov] X_aux_ipd = X_ipd[, aux_cov];
  array[n_agd_rows] matrix[n_int, n_aux_cov] X_aux_int;
  matrix[n_pt_all, n_aux_cov] X_aux_pt = X_pt[, aux_cov];
  vector[n_aux_cov] prior_aux_reg_mean = prior_aux_reg_location ./ aux_cov_sd;
  vector[n_aux_cov] prior_aux_reg_sd = prior_aux_reg_scale ./ aux_cov_sd;
  for (k in 1:n_agd_rows) X_aux_int[k] = X_int[k][, aux_cov];
  if (n_aux_cov > 0 && !nonexp)
    reject("The exponential distribution has no shape to regress.");
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
  // Shapes of each shape group.
  matrix<lower=0>[nonexp, n_aux_group] aux_raw;
  matrix<lower=0>[is_gengamma, n_aux_group] aux2_raw;
  // Hierarchical intercepts (sizes zero otherwise): the mean intercept of
  // treatment 1, the differences of the other treatments from it, the
  // between-study SD and the standardized deviation of each intercept.
  vector[hierarchical] mu_0;
  vector[hierarchical ? n_trt - 1 : 0] d_trt;
  vector<lower=0>[hierarchical] tau;
  vector[hierarchical ? n_mu : 0] z_mu;
  // Shape regression (sizes zero otherwise): the change in the log shape per
  // unit of each covariate, and in the log of the generalized gamma's second
  // shape.
  vector[n_aux_cov] beta_aux;
  vector[is_gengamma ? n_aux_cov : 0] beta_aux2;
}

transformed parameters {
  // Recover original-scale coefficients. allbeta = R_inv * coef is affine
  // in data, so no Jacobian is needed for priors placed on the originals.
  vector[nB] allbeta;
  vector[n_ipd] eta_ipd;
  vector[n_mu] mu;
  array[n_slope] vector[n_cov] beta;
  // The shapes of each intercept, those of its shape group; 1 where the
  // distribution has no such shape.
  vector[n_mu] aux_of_mu;
  vector[n_mu] aux2_of_mu;
  if (hierarchical) {
    vector[nB] coef = design_coefficients(beta_tilde, hierarchical, mu_0,
                                          d_trt, tau, z_mu, trt_of_mu);
    allbeta = qr ? R_inv * coef : coef;
    eta_ipd = Xq_ipd * coef;
  } else {
    // The coefficients are `beta_tilde` itself, read without a copy.
    if (qr)
      allbeta = R_inv * beta_tilde;
    else
      allbeta = beta_tilde;
    eta_ipd = Xq_ipd * beta_tilde;
  }
  mu = head(allbeta, n_mu);
  beta = slope_groups(allbeta, coef_of_slope, slope_start, n_cov);
  for (a in 1:n_mu) {
    aux_of_mu[a] = nonexp ? aux_raw[1, aux_group_of_mu[a]] : 1.0;
    aux2_of_mu[a] = is_gengamma ? aux2_raw[1, aux_group_of_mu[a]] : 1.0;
  }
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
  for (g in 1:n_aux_group) {
    if (nonexp)
      target += log_prior_sigma(aux_raw[1, g], prior_aux_location, prior_aux_scale,
                                prior_aux_dist, prior_aux_df);
    if (is_gengamma)
      target += log_prior_sigma(aux2_raw[1, g], prior_aux2_location, prior_aux2_scale,
                                prior_aux2_dist, prior_aux2_df);
  }
  if (n_aux_cov > 0) {
    target += log_prior_vector(beta_aux, prior_aux_reg_mean, prior_aux_reg_sd,
                               prior_aux_reg_dist, prior_aux_reg_df);
    if (is_gengamma)
      target += log_prior_vector(beta_aux2, prior_aux_reg_mean,
                                 prior_aux_reg_sd, prior_aux_reg_dist,
                                 prior_aux_reg_df);
  }

  // IPD likelihood, status-aware.
  if (n_aux_cov == 0) {
    for (i in 1:n_ipd)
      target += surv_ll_status(dist, ipd_time[i], ipd_start_time[i],
                               ipd_delay_time[i], ipd_status[i],
                               eta_ipd[i], aux_of_mu[mu_ipd[i]],
                               aux2_of_mu[mu_ipd[i]]);
  } else {
    vector[n_ipd] aux_ipd = aux_of_mu[mu_ipd] .* exp(X_aux_ipd * beta_aux);
    vector[n_ipd] aux2_ipd = aux2_of_mu[mu_ipd];
    if (is_gengamma) aux2_ipd = aux2_ipd .* exp(X_aux_ipd * beta_aux2);
    for (i in 1:n_ipd)
      target += surv_ll_status(dist, ipd_time[i], ipd_start_time[i],
                               ipd_delay_time[i], ipd_status[i],
                               eta_ipd[i], aux_ipd[i], aux2_ipd[i]);
  }

  // Aggregate likelihood rows, each with its multiplicity.
  {
    vector[n_agd] agd_ll;
    if (n_aux_cov > 0 && hierarchical)
      agd_ll = survival_agd_ll_reg(dist, append_row(mu, beta_tilde), Xq_int,
                                   n_int, agd_time, agd_start_time,
                                   agd_delay_time, agd_status, agd_arm, mu_agd,
                                   aux_of_mu, aux2_of_mu, X_aux_int, beta_aux,
                                   beta_aux2, reuse_arm_eta);
    else if (n_aux_cov > 0)
      agd_ll = survival_agd_ll_reg(dist, beta_tilde, Xq_int, n_int, agd_time,
                                   agd_start_time, agd_delay_time, agd_status,
                                   agd_arm, mu_agd, aux_of_mu, aux2_of_mu,
                                   X_aux_int, beta_aux, beta_aux2,
                                   reuse_arm_eta);
    else if (hierarchical)
      agd_ll = survival_agd_ll(dist, append_row(mu, beta_tilde), Xq_int,
                               n_int, agd_time, agd_start_time, agd_delay_time,
                               agd_status, agd_arm, mu_agd, aux_of_mu,
                               aux2_of_mu, reuse_arm_eta);
    else
      agd_ll = survival_agd_ll(dist, beta_tilde, Xq_int, n_int, agd_time,
                               agd_start_time, agd_delay_time, agd_status,
                               agd_arm, mu_agd, aux_of_mu, aux2_of_mu,
                               reuse_arm_eta);
    if (tied_agd)
      target += dot_product(to_vector(agd_count), agd_ll);
    else
      target += sum(agd_ll);
  }
}

generated quantities {
  // Marginal effects: intercept `effect_mu` against `effect_ref` in
  // population `effect_pop`. `delta` is the log hazard ratio at the start of
  // follow-up (PH, dist 1 to 3) or the mean location contrast, the log time
  // ratio at the average covariates (AFT, dist 4 to 9); between intercepts
  // of different shape groups, or under shape regression, the PH value is
  // read from `loghr` at the first prediction time. `delta_conditional` is
  // the intercept contrast, a conditional effect only between intercepts of
  // one shape group.
  vector[n_effect] delta_conditional;
  vector[n_effect] delta;
  // Effect modification: the slopes of group `delta_slope` minus those of
  // group `delta_ref`.
  array[n_delta] vector[n_cov] delta_beta;

  // Absolute predictions under intercept a standardized to population p, at
  // the prediction times.
  array[n_mu, n_pop] vector[n_pred_times] surv_pop;
  array[n_mu, n_pop] vector[n_pred_times] haz_pop;
  array[n_mu, n_pop] vector[n_pred_times] cumhaz_pop;
  // Marginal log hazard ratio of each effect, formed in log space so it stays
  // finite where the natural-scale hazard underflows (predict type "loghr").
  array[n_effect] vector[n_pred_times] loghr;

  // Restricted mean survival time and its differences.
  matrix[n_mu, n_pop] rmst_pop;
  vector[n_effect] rmst_diff;

  // Pointwise log-likelihood (loo / waic / DIC contract).
  vector[n_ipd] log_lik_ipd;
  vector[n_agd] log_lik_agd;

  {
    array[n_mu, n_pop] vector[n_pred_times] log_haz_pop;
    for (p in 1:n_pop) {
      matrix[n_pt[p], n_cov] X = X_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
      vector[n_pt[p]] lw = log_w_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
      matrix[n_pt[p], n_aux_cov] Z
        = X_aux_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
      for (a in 1:n_mu) {
        vector[n_pt[p]] eta = mu[a] + X * beta[slope_of_mu[a]];
        real ax = aux_of_mu[a];
        real ax2 = aux2_of_mu[a];
        if (n_aux_cov > 0) {
          // Shape regression: each point's own shapes, always through the
          // weighted functions.
          vector[n_pt[p]] axv = regressed_shape(ax, Z, beta_aux);
          vector[n_pt[p]] ax2v = rep_vector(ax2, n_pt[p]);
          vector[n_pred_times] lhv;
          if (is_gengamma) ax2v = regressed_shape(ax2, Z, beta_aux2);
          for (r in 1:n_pred_times) {
            real ls = log_mean_surv(dist, pred_times[r], eta, lw, axv, ax2v);
            surv_pop[a, p][r] = exp(ls);
            cumhaz_pop[a, p][r] = -ls;
            lhv[r] = log_mean_haz(dist, pred_times[r], eta, lw, axv, ax2v);
            haz_pop[a, p][r] = exp(lhv[r]);
          }
          log_haz_pop[a, p] = lhv;
          rmst_pop[a, p] = rmst_param(dist, rmst_grid_times, eta, lw, axv, ax2v);
          continue;
        }
        // The log hazards are built in a local vector and each is
        // exponentiated as a scalar, as the two-treatment programs did: exp()
        // of an indexed array element yields an expression that the
        // assignment into haz_pop cannot evaluate with Eigen 5, and the
        // vectorized exp() can differ from the scalar one in the last bit.
        vector[n_pred_times] lh;
        for (r in 1:n_pred_times) {
          real t = pred_times[r];
          if (equal_w_pop[p]) {
            surv_pop[a, p][r] = mean_surv(dist, t, eta, ax, ax2);
            lh[r] = log_mean_haz(dist, t, eta, ax, ax2);
            cumhaz_pop[a, p][r] = -log_mean_surv(dist, t, eta, ax, ax2);
          } else {
            surv_pop[a, p][r] = mean_surv(dist, t, eta, lw, ax, ax2);
            lh[r] = log_mean_haz(dist, t, eta, lw, ax, ax2);
            cumhaz_pop[a, p][r] = -log_mean_surv(dist, t, eta, lw, ax, ax2);
          }
          haz_pop[a, p][r] = exp(lh[r]);
        }
        log_haz_pop[a, p] = lh;
        if (equal_w_pop[p])
          rmst_pop[a, p] = rmst_param(dist, rmst_grid_times, eta, ax, ax2);
        else
          rmst_pop[a, p] = rmst_param(dist, rmst_grid_times, eta, lw, ax, ax2);
      }
    }

    for (e in 1:n_effect) {
      int a = effect_mu[e];
      int r = effect_ref[e];
      int p = effect_pop[e];
      loghr[e] = log_haz_pop[a, p] - log_haz_pop[r, p];
      rmst_diff[e] = rmst_pop[a, p] - rmst_pop[r, p];
      delta_conditional[e] = mu[a] - mu[r];
      // With one baseline the hazard ratio at t -> 0 has a closed form; with
      // two it picks up log(h0_a(t) / h0_r(t)), and with shapes that vary
      // with the covariates the ratio at t -> 0 is no longer that closed
      // form, so it is read from the
      // marginal hazards at the first prediction time. Only for PH
      // distributions with a shape: an AFT delta is a location contrast, and
      // the exponential has no shape to differ.
      if (dist <= 3 && nonexp
          && (aux_group_of_mu[a] != aux_group_of_mu[r] || n_aux_cov > 0)) {
        delta[e] = loghr[e][1];
      } else {
        matrix[n_pt[p], n_cov] X = X_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
        vector[n_pt[p]] lw = log_w_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
        vector[n_pt[p]] eta_a = mu[a] + X * beta[slope_of_mu[a]];
        vector[n_pt[p]] eta_r = mu[r] + X * beta[slope_of_mu[r]];
        if (dist <= 3) {
          if (equal_w_pop[p])
            delta[e] = log_sum_exp(eta_a) - log_sum_exp(eta_r);
          else
            delta[e] = log_sum_exp(lw + eta_a) - log_sum_exp(lw + eta_r);
        } else {
          if (equal_w_pop[p])
            delta[e] = mean(eta_a) - mean(eta_r);
          else
            delta[e] = dot_product(exp(lw), eta_a) - dot_product(exp(lw), eta_r);
        }
      }
    }
  }

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  if (n_aux_cov == 0) {
    for (i in 1:n_ipd)
      log_lik_ipd[i] = surv_ll_status(dist, ipd_time[i], ipd_start_time[i],
                                      ipd_delay_time[i], ipd_status[i],
                                      eta_ipd[i], aux_of_mu[mu_ipd[i]],
                                      aux2_of_mu[mu_ipd[i]]);
  } else {
    vector[n_ipd] aux_ipd = aux_of_mu[mu_ipd] .* exp(X_aux_ipd * beta_aux);
    vector[n_ipd] aux2_ipd = aux2_of_mu[mu_ipd];
    if (is_gengamma) aux2_ipd = aux2_ipd .* exp(X_aux_ipd * beta_aux2);
    for (i in 1:n_ipd)
      log_lik_ipd[i] = surv_ll_status(dist, ipd_time[i], ipd_start_time[i],
                                      ipd_delay_time[i], ipd_status[i],
                                      eta_ipd[i], aux_ipd[i], aux2_ipd[i]);
  }
  if (n_aux_cov > 0 && hierarchical)
    log_lik_agd = survival_agd_ll_reg(dist, append_row(mu, beta_tilde), Xq_int,
                                      n_int, agd_time, agd_start_time,
                                      agd_delay_time, agd_status, agd_arm,
                                      mu_agd, aux_of_mu, aux2_of_mu, X_aux_int,
                                      beta_aux, beta_aux2, reuse_arm_eta);
  else if (n_aux_cov > 0)
    log_lik_agd = survival_agd_ll_reg(dist, beta_tilde, Xq_int, n_int,
                                      agd_time, agd_start_time, agd_delay_time,
                                      agd_status, agd_arm, mu_agd, aux_of_mu,
                                      aux2_of_mu, X_aux_int, beta_aux,
                                      beta_aux2, reuse_arm_eta);
  else if (hierarchical)
    log_lik_agd = survival_agd_ll(dist, append_row(mu, beta_tilde), Xq_int,
                                  n_int, agd_time, agd_start_time, agd_delay_time,
                                  agd_status, agd_arm, mu_agd, aux_of_mu,
                                  aux2_of_mu, reuse_arm_eta);
  else
    log_lik_agd = survival_agd_ll(dist, beta_tilde, Xq_int, n_int, agd_time,
                                  agd_start_time, agd_delay_time, agd_status,
                                  agd_arm, mu_agd, aux_of_mu, aux2_of_mu,
                                  reuse_arm_eta);

  vector[n_layout_prior + nonexp + is_gengamma + (n_aux_cov > 0)] lprior_parts;
#include include/layout_prior_parts.stan
  // The shapes, the second shapes, then the shape regression.
  if (nonexp) {
    int k = n_layout_prior + 1;
    lprior_parts[k] = 0;
    for (g in 1:n_aux_group)
      lprior_parts[k] += log_prior_sigma(aux_raw[1, g], prior_aux_location,
                                         prior_aux_scale, prior_aux_dist,
                                         prior_aux_df);
    if (is_gengamma) {
      k += 1;
      lprior_parts[k] = 0;
      for (g in 1:n_aux_group)
        lprior_parts[k] += log_prior_sigma(aux2_raw[1, g], prior_aux2_location,
                                           prior_aux2_scale, prior_aux2_dist,
                                           prior_aux2_df);
    }
    if (n_aux_cov > 0) {
      k += 1;
      lprior_parts[k] = log_prior_vector(beta_aux, prior_aux_reg_mean,
                                         prior_aux_reg_sd, prior_aux_reg_dist,
                                         prior_aux_reg_df);
      if (is_gengamma)
        lprior_parts[k] += log_prior_vector(beta_aux2, prior_aux_reg_mean,
                                            prior_aux_reg_sd,
                                            prior_aux_reg_dist,
                                            prior_aux_reg_df);
    }
  }
  real lprior = sum(lprior_parts);
}
