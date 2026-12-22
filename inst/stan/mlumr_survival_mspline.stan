// ML-UMR: flexible-baseline survival (time-to-event), any number of
// treatments. Individual patient data and reconstructed pseudo-individuals of
// aggregate arms, each pseudo-individual's likelihood averaged over the
// integration points of its arm's covariate distribution.
//
// The baseline hazard is an M-spline (piecewise exponential is its degree-0
// case), with proportional hazards on exp(eta):
//
//   h(t|x) = h0(t) exp(eta),  h0(t) = sum_j scoef_j M_j(t)
//   S(t|x) = exp(-H0(t) exp(eta)),  H0(t) = sum_j scoef_j I_j(t)
//
// scoef = softmax(append_row(0, lscoef)) is a simplex and lscoef has a
// random-walk smoothing prior. The bases are evaluated in R (splines2) and
// sent as data, each row's on the knots of its shape group, so the
// likelihood needs no knot information.
//
// The linear predictor of a patient or an integration point is
// mu[a] + x' beta[s]: an intercept a, one per treatment or one per arm
// (layout_data.stan), and a slope group s, one under the shared prognostic
// factor assumption (SPFA) and one per treatment, or class of treatments,
// under the relaxed model. The spline coefficients belong to a shape group,
// and intercept a takes those of group `aux_group_of_mu[a]`
// (survival_shape_data.stan). With shape regression (n_aux_cov > 0) every
// group has the same knots, and the log-ratio coefficients of a patient or
// an integration point are its group's plus z' beta_aux, z its centered
// covariates `aux_cov` and each row of beta_aux a random walk over the basis
// index, so a covariate moves the hazard's shape smoothly in time.
//
// For two treatments, mu[1] is the index and mu[2] the comparator intercept,
// population 1 the patients and population 2 the aggregate arms, and the
// program computes what the two flexible two-treatment programs of mlumr
// 0.2.2 computed, in the same order, so that the same seed gives the same
// draws.
//
// The (intercepts + covariates) design is supplied as `Xq_*` (raw centered
// design when qr = 0, scaled thin-QR factor Q when qr = 1); coefficients are
// recovered as `allbeta = R_inv * beta_tilde`. See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.

functions {
#include include/priors_functions.stan
#include include/survival_functions.stan
#include include/survival_mspline_functions.stan
#include include/layout_functions.stan

  // Weighted forms of the population averages of
  // survival_mspline_functions.stan: each point i of a population carries a
  // log weight log_w[i], the weights summing to one. With equal weights they
  // are the unweighted functions up to rounding, which is why the program
  // calls those whenever a population's weights are equal.

  // Standardized survival sum_i w_i exp(-H0(t) exp(eta_i)).
  real mspline_mean_surv(real h0cum, vector eta, vector log_w) {
    int n = num_elements(eta);
    vector[n] log_s;
    for (i in 1:n) log_s[i] = -mspline_cumhaz(h0cum, eta[i]);
    return exp(log_sum_exp(log_w + log_s));
  }

  // Its logarithm, finite where the survival underflows.
  real mspline_log_mean_surv(real h0cum, vector eta, vector log_w) {
    int n = num_elements(eta);
    vector[n] log_s;
    for (i in 1:n) log_s[i] = -mspline_cumhaz(h0cum, eta[i]);
    return log_wmean_prob(log_s, log_w);
  }

  // Standardized log hazard, the weighted E[h S] / E[S], with every log
  // survival taken relative to the longest-surviving profile, as in the
  // unweighted form.
  real mspline_log_mean_haz(real h0cum, real h0haz, vector eta, vector log_w) {
    int n = num_elements(eta);
    vector[n] log_s_relative;
    real eta_min = min(eta);
    if (h0haz == 0) return negative_infinity();
    for (i in 1:n) {
      real eta_diff = eta[i] - eta_min;
      if (h0cum == 0 || eta_diff == 0) {
        log_s_relative[i] = 0;
      } else {
        real log_ch_diff = log(h0cum) + eta[i] + log1m_exp(-eta_diff);
        log_s_relative[i] = -exp(log_ch_diff);
      }
    }
    return log(h0haz)
           + log_sum_exp(log_w + eta + log_s_relative)
           - log_sum_exp(log_w + log_s_relative);
  }

  // Restricted mean survival time of the weighted standardized survival.
  real mspline_rmst(matrix ib_grid, vector grid_times, vector scoef,
                    vector eta, vector log_w) {
    int g = num_elements(grid_times);
    vector[g] sbar;
    real area = 0;
    for (p in 1:g)
      sbar[p] = mspline_mean_surv(dot_product(ib_grid[p], scoef), eta, log_w);
    for (p in 2:g)
      area += 0.5 * (grid_times[p] - grid_times[p - 1]) * (sbar[p] + sbar[p - 1]);
    return area;
  }

  // Log likelihood of each aggregate likelihood row (a pseudo-individual or
  // a tied group of them, before its multiplicity): row j of arm a averages
  // the row's likelihood over the arm's integration points, at the linear
  // predictors `Xq_int[a] * coef` and the spline coefficients of the arm's
  // intercept. With `reuse_arm_eta` each arm's predictors are computed once,
  // otherwise once per row. The model block passes `beta_tilde` itself, or
  // with hierarchical intercepts `mu` followed by `beta_tilde`. The number of
  // integration points is passed rather than read from `Xq_int[1]`, so that
  // a layout without aggregate rows gives an empty vector.
  vector mspline_agd_ll(vector coef, data array[] matrix Xq_int, int n_int,
                        data matrix b_agd, data matrix ib_agd,
                        data matrix ib_agd_start, data matrix ib_agd_delay,
                        data array[] int agd_status, data array[] int agd_arm,
                        data array[] int mu_agd, array[] vector scoef_of_mu,
                        int reuse_arm_eta) {
    int n_agd = rows(b_agd);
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
      real dH_et = fmax(dot_product(ib_agd[j] - ib_agd_delay[j], scoef_of_mu[mu_agd[a]]), 0);
      real dH_es = fmax(dot_product(ib_agd_start[j] - ib_agd_delay[j], scoef_of_mu[mu_agd[a]]), 0);
      real dH_st = fmax(dot_product(ib_agd[j] - ib_agd_start[j], scoef_of_mu[mu_agd[a]]), 0);
      real h0 = dot_product(b_agd[j], scoef_of_mu[mu_agd[a]]);
      vector[n_int] ll;
      for (m in 1:n_int)
        ll[m] = mspline_ll_status(dH_et, dH_es, dH_st, h0, eta_agd_arm[a][m],
                                  agd_status[j]);
      agd_ll[j] = log_sum_exp(ll) - log(n_int);
    }
    return agd_ll;
  }

  // Shape regression. The spline coefficients of each row of Z, one column
  // per row: the softmax of the group's log-ratio coefficients `lscoef_g`
  // plus the row's z' beta_aux.
  matrix point_scoef(vector lscoef_g, matrix Z, matrix beta_aux) {
    int n = rows(Z);
    int k = num_elements(lscoef_g);
    matrix[n, k] shift = Z * beta_aux;
    matrix[k + 1, n] S;
    for (i in 1:n) S[, i] = softmax(append_row(0, lscoef_g + shift[i]'));
    return S;
  }

  // The weighted population averages with a baseline cumulative hazard
  // `h0cum[i]` (and hazard `h0haz[i]`) per point.
  real mspline_log_mean_surv(vector h0cum, vector eta, vector log_w) {
    int n = num_elements(eta);
    vector[n] log_s;
    for (i in 1:n) log_s[i] = -mspline_cumhaz(h0cum[i], eta[i]);
    return log_wmean_prob(log_s, log_w);
  }

  real mspline_mean_surv(vector h0cum, vector eta, vector log_w) {
    return exp(mspline_log_mean_surv(h0cum, eta, log_w));
  }

  // The weighted E[h S] / E[S], every survival taken relative to that of
  // the point with the smallest cumulative hazard, H_i - H_min formed as
  // exp(lc_i + log1m_exp(lc_min - lc_i)) from the log cumulative hazards
  // lc, so the hazards are not lost in the rounding of large cumulative
  // hazards deep in the tail.
  real mspline_log_mean_haz(vector h0cum, vector h0haz, vector eta,
                            vector log_w) {
    int n = num_elements(eta);
    vector[n] lc;
    vector[n] rel;
    real lc_min;
    for (i in 1:n)
      lc[i] = h0cum[i] == 0 ? negative_infinity() : log(h0cum[i]) + eta[i];
    lc_min = min(lc);
    for (i in 1:n)
      rel[i] = lc[i] == lc_min ? 0 : -exp(lc[i] + log1m_exp(lc_min - lc[i]));
    return log_sum_exp(log_w + log(h0haz) + eta + rel)
           - log_sum_exp(rel + log_w);
  }

  // Restricted mean survival time, with the coefficients S of each point.
  real mspline_rmst(matrix ib_grid, vector grid_times, matrix S, vector eta,
                    vector log_w) {
    int g = num_elements(grid_times);
    vector[g] sbar;
    real area = 0;
    for (p in 1:g)
      sbar[p] = mspline_mean_surv((ib_grid[p] * S)', eta, log_w);
    for (p in 2:g)
      area += 0.5 * (grid_times[p] - grid_times[p - 1]) * (sbar[p] + sbar[p - 1]);
    return area;
  }

  // Log likelihood of each aggregate likelihood row under shape regression:
  // the coefficients of arm a's integration points are formed once per
  // evaluation (`point_scoef()`), and each row's increments and hazard are
  // products of its bases with them, one value per point.
  vector mspline_agd_ll_reg(vector coef, data array[] matrix Xq_int,
                            int n_int, data matrix b_agd, data matrix ib_agd,
                            data matrix ib_agd_start, data matrix ib_agd_delay,
                            data array[] int agd_status,
                            data array[] int agd_arm, data array[] int mu_agd,
                            data array[] int aux_group_of_mu, matrix lscoef,
                            data array[] matrix X_aux_int, matrix beta_aux,
                            int reuse_arm_eta) {
    int n_agd = rows(b_agd);
    int n_agd_rows = size(Xq_int);
    int n_scoef = cols(b_agd);
    array[n_agd_rows] vector[n_int] eta_agd_arm;
    array[n_agd_rows] matrix[n_scoef, n_int] S;
    vector[n_agd] out;
    for (a in 1:n_agd_rows) {
      S[a] = point_scoef(col(lscoef, aux_group_of_mu[mu_agd[a]]),
                         X_aux_int[a], beta_aux);
      if (reuse_arm_eta)
        eta_agd_arm[a] = Xq_int[a] * coef;
    }
    for (j in 1:n_agd) {
      int a = agd_arm[j];
      if (!reuse_arm_eta)
        eta_agd_arm[a] = Xq_int[a] * coef;
      row_vector[n_int] d_et = (ib_agd[j] - ib_agd_delay[j]) * S[a];
      row_vector[n_int] d_es = (ib_agd_start[j] - ib_agd_delay[j]) * S[a];
      row_vector[n_int] d_st = (ib_agd[j] - ib_agd_start[j]) * S[a];
      row_vector[n_int] h0 = b_agd[j] * S[a];
      vector[n_int] ll;
      for (m in 1:n_int)
        ll[m] = mspline_ll_status(fmax(d_et[m], 0), fmax(d_es[m], 0),
                                  fmax(d_st[m], 0), h0[m], eta_agd_arm[a][m],
                                  agd_status[j]);
      out[j] = log_sum_exp(ll) - log(n_int);
    }
    return out;
  }
}

data {
  // Individual patient data: the M-spline basis at each time and the
  // integrated basis at the time, at the interval's lower bound (0 else) and
  // at the delayed-entry time (0 = none), on the knots of the patient's shape
  // group.
  int<lower=0> n_ipd;
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates (generated quantities)
  int<lower=2> n_scoef;                  // number of spline coefficients
  matrix[n_ipd, n_scoef] b_ipd;
  matrix[n_ipd, n_scoef] ib_ipd;
  matrix[n_ipd, n_scoef] ib_ipd_start;
  matrix[n_ipd, n_scoef] ib_ipd_delay;
  array[n_ipd] int<lower=0,upper=3> ipd_status;

  // Reconstructed pseudo-individuals of the aggregate arms (one AgD row per
  // arm), with their bases on the knots of the arm's shape group.
  int<lower=0> n_agd;
  int<lower=0> n_agd_rows;
  matrix[n_agd, n_scoef] b_agd;
  matrix[n_agd, n_scoef] ib_agd;
  matrix[n_agd, n_scoef] ib_agd_start;
  matrix[n_agd, n_scoef] ib_agd_delay;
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

  int<lower=1,upper=1> link;                // 1 = log (only option for survival)

#include include/survival_shape_data.stan

  // HTA prediction grid, with each shape group's bases on it: the M-spline
  // basis (hazard) and the integrated basis (survival) at the prediction
  // times, and the integrated basis on the RMST grid.
  int<lower=1> n_pred_times;
  vector<lower=0>[n_pred_times] pred_times;
  int<lower=2> n_rmst_grid;
  vector<lower=0>[n_rmst_grid] rmst_grid_times;
  array[n_aux_group] matrix[n_pred_times, n_scoef] pred_basis_group;
  array[n_aux_group] matrix[n_pred_times, n_scoef] pred_ibasis_group;
  array[n_aux_group] matrix[n_rmst_grid, n_scoef] rmst_ibasis_group;

  // Random-walk anchor and weights of each shape group's log-ratio spline
  // coefficients, properties of the group's basis.
  matrix[n_scoef - 1, n_aux_group] lscoef_prior_mean;
  matrix<lower=0>[n_scoef - 1, n_aux_group] lscoef_weights;

  // Smoothing SD prior on the random-walk innovations, one SD per group.
  real prior_sigma_smooth_location;
  real<lower=0> prior_sigma_smooth_scale;
  int<lower=0,upper=4> prior_sigma_smooth_dist;
  real<lower=0> prior_sigma_smooth_df;
  // Shape regression: the prior of each covariate's smoothing SD, for one
  // IPD SD of the covariate.
  real prior_aux_reg_smooth_location;
  real<lower=0> prior_aux_reg_smooth_scale;
  int<lower=0,upper=4> prior_aux_reg_smooth_dist;
  real<lower=0> prior_aux_reg_smooth_df;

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
  if (n_agd > 0) tied_agd = (max(agd_count) > 1) ? 1 : 0;
  // The patients of each shape group, in their order.
  array[n_aux_group] int n_ipd_group = rep_array(0, n_aux_group);
  array[n_aux_group, n_ipd] int ipd_of_group = rep_array(0, n_aux_group, n_ipd);
  for (i in 1:n_ipd) {
    int g = aux_group_of_mu[mu_ipd[i]];
    n_ipd_group[g] += 1;
    ipd_of_group[g, n_ipd_group[g]] = i;
  }
#include include/survival_population_data.stan
  // Shape regression: the covariates of the coefficients for the patients,
  // the integration points of each arm and the points of each population.
  matrix[n_ipd, n_aux_cov] X_aux_ipd = X_ipd[, aux_cov];
  array[n_agd_rows] matrix[n_int, n_aux_cov] X_aux_int;
  matrix[n_pt_all, n_aux_cov] X_aux_pt = X_pt[, aux_cov];
  for (k in 1:n_agd_rows) X_aux_int[k] = X_int[k][, aux_cov];
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
  // Standard-normal random-walk innovations and smoothing SD of each shape
  // group.
  matrix[n_scoef - 1, n_aux_group] u_lscoef;
  vector<lower=0>[n_aux_group] sigma_smooth;
  // Hierarchical intercepts (sizes zero otherwise): the mean intercept of
  // treatment 1, the differences of the other treatments from it, the
  // between-study SD and the standardized deviation of each intercept.
  vector[hierarchical] mu_0;
  vector[hierarchical ? n_trt - 1 : 0] d_trt;
  vector<lower=0>[hierarchical] tau;
  vector[hierarchical ? n_mu : 0] z_mu;
  // Shape regression (sizes zero otherwise): standard-normal innovations of
  // each covariate's random walk and its smoothing SD.
  matrix[n_aux_cov, n_scoef - 1] u_beta_aux;
  vector<lower=0>[n_aux_cov] sigma_beta_aux;
}

transformed parameters {
  // Recover original-scale coefficients. allbeta = R_inv * coef is affine
  // in data, so no Jacobian is needed for priors placed on the originals.
  vector[nB] allbeta;
  vector[n_ipd] eta_ipd;
  vector[n_mu] mu;
  array[n_slope] vector[n_cov] beta;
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

  // Random-walk smoothed spline coefficients, one simplex per shape group,
  // and those of each intercept, its group's.
  matrix[n_scoef - 1, n_aux_group] lscoef;
  matrix[n_scoef, n_aux_group] scoef;
  for (g in 1:n_aux_group) {
    lscoef[, g] = cumulative_sum(col(u_lscoef, g) .* col(lscoef_weights, g))
                    * sigma_smooth[g] + col(lscoef_prior_mean, g);
    scoef[, g] = softmax(append_row(0, col(lscoef, g)));
  }
  array[n_mu] vector[n_scoef] scoef_of_mu;
  for (a in 1:n_mu)
    scoef_of_mu[a] = col(scoef, aux_group_of_mu[a]);
  // Shape regression: each covariate's change in the log-ratio coefficients
  // per unit of the covariate, a random walk over the basis index on the
  // weights of the common knots.
  matrix[n_aux_cov, n_scoef - 1] beta_aux;
  for (c in 1:n_aux_cov)
    beta_aux[c] = (cumulative_sum(u_beta_aux[c]' .* col(lscoef_weights, 1))
                   * sigma_beta_aux[c] / aux_cov_sd[c])';

  // Patient log likelihood contributions (status-aware, delayed entry as a
  // no-op when the entry basis row is zero). The baseline hazards are one
  // product per shape group; a group holding every patient multiplies the
  // whole basis, in the patients' order.
  vector[n_ipd] log_L_ipd;
  if (n_aux_cov > 0) {
    // Shape regression: each patient's own coefficients.
    matrix[n_ipd, n_scoef - 1] shift = X_aux_ipd * beta_aux;
    for (i in 1:n_ipd) {
      vector[n_scoef] s
        = softmax(append_row(0, col(lscoef, aux_group_of_mu[mu_ipd[i]])
                                + shift[i]'));
      log_L_ipd[i] = mspline_ll_status(
        fmax(dot_product(ib_ipd[i] - ib_ipd_delay[i], s), 0),
        fmax(dot_product(ib_ipd_start[i] - ib_ipd_delay[i], s), 0),
        fmax(dot_product(ib_ipd[i] - ib_ipd_start[i], s), 0),
        dot_product(b_ipd[i], s), eta_ipd[i], ipd_status[i]);
    }
  } else {
    vector[n_ipd] h0;
    for (g in 1:n_aux_group) {
      int n = n_ipd_group[g];
      if (n == n_ipd)
        h0 = b_ipd * col(scoef, g);
      else if (n > 0)
        h0[ipd_of_group[g, 1:n]] = b_ipd[ipd_of_group[g, 1:n]] * col(scoef, g);
    }
    for (i in 1:n_ipd) {
      real dH_et = fmax(dot_product(ib_ipd[i] - ib_ipd_delay[i], scoef_of_mu[mu_ipd[i]]), 0);
      real dH_es = fmax(dot_product(ib_ipd_start[i] - ib_ipd_delay[i], scoef_of_mu[mu_ipd[i]]), 0);
      real dH_st = fmax(dot_product(ib_ipd[i] - ib_ipd_start[i], scoef_of_mu[mu_ipd[i]]), 0);
      log_L_ipd[i] = mspline_ll_status(dH_et, dH_es, dH_st, h0[i], eta_ipd[i],
                                       ipd_status[i]);
    }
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
  to_vector(u_lscoef) ~ std_normal();
  for (g in 1:n_aux_group)
    target += log_prior_sigma(sigma_smooth[g], prior_sigma_smooth_location,
                              prior_sigma_smooth_scale,
                              prior_sigma_smooth_dist, prior_sigma_smooth_df);
  if (n_aux_cov > 0) {
    target += std_normal_lpdf(to_vector(u_beta_aux));
    for (c in 1:n_aux_cov)
      target += log_prior_sigma(sigma_beta_aux[c], prior_aux_reg_smooth_location,
                                prior_aux_reg_smooth_scale,
                                prior_aux_reg_smooth_dist,
                                prior_aux_reg_smooth_df);
  }

  // Patient likelihood.
  target += sum(log_L_ipd);

  // Aggregate likelihood rows, each with its multiplicity.
  {
    vector[n_agd] agd_ll;
    if (n_aux_cov > 0 && hierarchical)
      agd_ll = mspline_agd_ll_reg(append_row(mu, beta_tilde), Xq_int, n_int,
                                  b_agd, ib_agd, ib_agd_start, ib_agd_delay,
                                  agd_status, agd_arm, mu_agd, aux_group_of_mu,
                                  lscoef, X_aux_int, beta_aux, reuse_arm_eta);
    else if (n_aux_cov > 0)
      agd_ll = mspline_agd_ll_reg(beta_tilde, Xq_int, n_int, b_agd, ib_agd,
                                  ib_agd_start, ib_agd_delay, agd_status,
                                  agd_arm, mu_agd, aux_group_of_mu, lscoef,
                                  X_aux_int, beta_aux, reuse_arm_eta);
    else if (hierarchical)
      agd_ll = mspline_agd_ll(append_row(mu, beta_tilde), Xq_int, n_int, b_agd,
                              ib_agd, ib_agd_start, ib_agd_delay, agd_status,
                              agd_arm, mu_agd, scoef_of_mu, reuse_arm_eta);
    else
      agd_ll = mspline_agd_ll(beta_tilde, Xq_int, n_int, b_agd, ib_agd,
                              ib_agd_start, ib_agd_delay, agd_status, agd_arm,
                              mu_agd, scoef_of_mu, reuse_arm_eta);
    if (tied_agd)
      target += dot_product(to_vector(agd_count), agd_ll);
    else
      target += sum(agd_ll);
  }
}

generated quantities {
  // Marginal effects: intercept `effect_mu` against `effect_ref` in
  // population `effect_pop`. `delta` is the marginal log hazard ratio at the
  // start of follow-up; between intercepts of one shape group it has a
  // closed form, between intercepts of different groups the baselines do not
  // cancel, nor under shape regression, and it is read from `loghr` at the
  // first prediction time.
  // `delta_conditional` is the intercept contrast, a conditional log hazard
  // ratio only between intercepts of one shape group.
  vector[n_effect] delta_conditional;
  vector[n_effect] delta;
  // Effect modification: the slopes of group `delta_slope` minus those of
  // group `delta_ref`.
  array[n_delta] vector[n_cov] delta_beta;

  // Absolute predictions under intercept a standardized to population p, at
  // the prediction times. The baseline travels with the intercept: its shape
  // group's coefficients on that group's bases, whatever the population.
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
        int g = aux_group_of_mu[a];
        vector[n_pt[p]] eta = mu[a] + X * beta[slope_of_mu[a]];
        if (n_aux_cov > 0) {
          // Shape regression: each point's own coefficients, always through
          // the weighted functions.
          matrix[n_scoef, n_pt[p]] S = point_scoef(col(lscoef, g), Z, beta_aux);
          vector[n_pred_times] lhv;
          for (r in 1:n_pred_times) {
            vector[n_pt[p]] H0v = (pred_ibasis_group[g][r] * S)';
            real ls = mspline_log_mean_surv(H0v, eta, lw);
            surv_pop[a, p][r] = exp(ls);
            cumhaz_pop[a, p][r] = -ls;
            lhv[r] = mspline_log_mean_haz(H0v, (pred_basis_group[g][r] * S)',
                                          eta, lw);
            haz_pop[a, p][r] = exp(lhv[r]);
          }
          log_haz_pop[a, p] = lhv;
          {
            matrix[n_rmst_grid, n_scoef] ib_rmst = rmst_ibasis_group[g];
            rmst_pop[a, p] = mspline_rmst(ib_rmst, rmst_grid_times, S, eta, lw);
          }
          continue;
        }
        // The log hazards are built in a local vector and each is
        // exponentiated as a scalar, as the two-treatment programs did: exp()
        // of an indexed array element yields an expression that the
        // assignment into haz_pop cannot evaluate with Eigen 5, and the
        // vectorized exp() can differ from the scalar one in the last bit.
        vector[n_pred_times] lh;
        for (r in 1:n_pred_times) {
          real H0 = dot_product(pred_ibasis_group[g][r], scoef_of_mu[a]);
          real h0 = dot_product(pred_basis_group[g][r], scoef_of_mu[a]);
          if (equal_w_pop[p]) {
            surv_pop[a, p][r] = mspline_mean_surv(H0, eta);
            lh[r] = mspline_log_mean_haz(H0, h0, eta);
            cumhaz_pop[a, p][r] = -mspline_log_mean_surv(H0, eta);
          } else {
            surv_pop[a, p][r] = mspline_mean_surv(H0, eta, lw);
            lh[r] = mspline_log_mean_haz(H0, h0, eta, lw);
            cumhaz_pop[a, p][r] = -mspline_log_mean_surv(H0, eta, lw);
          }
          haz_pop[a, p][r] = exp(lh[r]);
        }
        log_haz_pop[a, p] = lh;
        if (equal_w_pop[p])
          rmst_pop[a, p] = mspline_rmst(rmst_ibasis_group[g], rmst_grid_times,
                                        scoef_of_mu[a], eta);
        else
          rmst_pop[a, p] = mspline_rmst(rmst_ibasis_group[g], rmst_grid_times,
                                        scoef_of_mu[a], eta, lw);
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
      // two it picks up log(h0_a(t) / h0_r(t)), so it is read from the
      // marginal hazards at the first prediction time.
      if (aux_group_of_mu[a] != aux_group_of_mu[r] || n_aux_cov > 0) {
        delta[e] = loghr[e][1];
      } else {
        matrix[n_pt[p], n_cov] X = X_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
        vector[n_pt[p]] lw = log_w_pt[pt_start[p]:(pt_start[p] + n_pt[p] - 1)];
        vector[n_pt[p]] eta_a = mu[a] + X * beta[slope_of_mu[a]];
        vector[n_pt[p]] eta_r = mu[r] + X * beta[slope_of_mu[r]];
        if (equal_w_pop[p])
          delta[e] = log_sum_exp(eta_a) - log_sum_exp(eta_r);
        else
          delta[e] = log_sum_exp(lw + eta_a) - log_sum_exp(lw + eta_r);
      }
    }
  }

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  log_lik_ipd = log_L_ipd;
  if (n_aux_cov > 0 && hierarchical)
    log_lik_agd = mspline_agd_ll_reg(append_row(mu, beta_tilde), Xq_int, n_int,
                                     b_agd, ib_agd, ib_agd_start, ib_agd_delay,
                                     agd_status, agd_arm, mu_agd,
                                     aux_group_of_mu, lscoef, X_aux_int,
                                     beta_aux, reuse_arm_eta);
  else if (n_aux_cov > 0)
    log_lik_agd = mspline_agd_ll_reg(beta_tilde, Xq_int, n_int, b_agd, ib_agd,
                                     ib_agd_start, ib_agd_delay, agd_status,
                                     agd_arm, mu_agd, aux_group_of_mu, lscoef,
                                     X_aux_int, beta_aux, reuse_arm_eta);
  else if (hierarchical)
    log_lik_agd = mspline_agd_ll(append_row(mu, beta_tilde), Xq_int, n_int,
                                 b_agd, ib_agd, ib_agd_start, ib_agd_delay,
                                 agd_status, agd_arm, mu_agd, scoef_of_mu,
                                 reuse_arm_eta);
  else
    log_lik_agd = mspline_agd_ll(beta_tilde, Xq_int, n_int, b_agd, ib_agd,
                                 ib_agd_start, ib_agd_delay, agd_status,
                                 agd_arm, mu_agd, scoef_of_mu, reuse_arm_eta);

  vector[n_layout_prior + 1 + (n_aux_cov > 0)] lprior_parts;
#include include/layout_prior_parts.stan
  // The smoothing SDs, then those of the shape regression.
  {
    int k = n_layout_prior + 1;
    lprior_parts[k] = 0;
    for (g in 1:n_aux_group)
      lprior_parts[k] += log_prior_sigma(sigma_smooth[g],
                                         prior_sigma_smooth_location,
                                         prior_sigma_smooth_scale,
                                         prior_sigma_smooth_dist,
                                         prior_sigma_smooth_df);
    if (n_aux_cov > 0) {
      k += 1;
      lprior_parts[k] = 0;
      for (c in 1:n_aux_cov)
        lprior_parts[k] += log_prior_sigma(sigma_beta_aux[c],
                                           prior_aux_reg_smooth_location,
                                           prior_aux_reg_smooth_scale,
                                           prior_aux_reg_smooth_dist,
                                           prior_aux_reg_smooth_df);
    }
  }
  real lprior = sum(lprior_parts);
}
