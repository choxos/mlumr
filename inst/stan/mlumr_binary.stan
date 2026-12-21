// ML-UMR: binary outcomes.
// Bernoulli likelihood for individual patient data and binomial likelihood
// for aggregate arms, each arm's event probability averaged over its
// covariate distribution, or the two-parameter binomial with the mean and
// variance of the arm's events (`agd_family = 2`).
//
// With `agd_family = 3` the aggregate arms are event counts over person-time
// instead (Poisson). The link is then the complementary log-log, and each
// patient's follow-up t enters as the offset log(t): under a constant hazard,
// cloglog(P(event by t)) = log(t) + log(hazard), so the linear predictor is
// the log hazard, the log rate of the counts. The estimands are then those of
// the count program: rates per unit time and their ratios.
//
// The linear predictor of a patient or an integration point is
// mu[a] + x' beta[s]: an intercept a, one per treatment or one per study of a
// treatment, and a slope group s, one group under the shared prognostic
// factor assumption (SPFA) and one per treatment under the relaxed model.
// With two treatments, mu[1] is the index and mu[2] the comparator intercept.
// Hierarchical intercepts (layout_data.stan) are mu_0 + d_trt + tau * z for
// the arms of a treatment, and are not rotated by the QR step.
//
// The (intercepts + covariates) design is supplied as `Xq_*`, which is either
// the raw centered design (qr = 0) or its scaled thin-QR factor Q (qr = 1).
// (The joint arms below are read the same way, through `Xq_cell`.)
// Its leading `n_mu` columns select a row's intercept and the remaining
// columns hold the covariates in the row's slope group. Sampling is on
// `beta_tilde`; original-scale coefficients are recovered as
// `allbeta = R_inv * beta_tilde` (R_inv = identity when qr = 0). See R/mlumr.R
// (.mlumr_qr_design()) for the centering and QR design construction.
//
// Joint arms (`G`, set_agd(subgroup_method = "joint")): an arm that reports
// its events overall and by two splits of one cohort, one of two levels and
// one of two or more, is read through the joint law of its event margins
// given its patient margins (include/joint_law_functions.stan), never as rows. Its cohort is not an
// AgD row: it has no place in `n_agd`, `r_agd` or `X_int`. With G = 0 every
// expression is the one the program had before joint arms.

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
#include include/joint_law_functions.stan

  // One body for the aggregate rows whatever the coefficients are; the
  // model block passes `beta_tilde` itself, or with hierarchical intercepts
  // `mu` followed by `beta_tilde` (transformed data checks that R_inv is the
  // identity on them, so they are `mu`). Each row is added to target in
  // turn, in the order of the rows.
  // `two_parameter` selects the two-parameter binomial.
  void binary_agd_lp(vector coef, data array[] matrix Xq_int,
                     data array[] int r_agd, data array[] int n_agd,
                     data int link, data int n_int, data int two_parameter) {
    for (k in 1:size(r_agd)) {
      // Integrate the event probability over the row's covariate
      // distribution.
      vector[n_int] eta_int = Xq_int[k] * coef;
      if (two_parameter)
        target += integrated_binomial2_lpmf(r_agd[k] | n_agd[k], eta_int, link);
      else
        target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);
    }
  }
}

data {
  // IPD contributes individual Bernoulli observations.
  int<lower=0> n_ipd;
  array[n_ipd] int<lower=0,upper=1> y_ipd;
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // AgD contributes binomial summaries, one row per arm or reported subgroup.
  int<lower=0> n_agd_rows;
  // Likelihood of the AgD rows. 1: binomial at the averaged probability.
  // 2: two-parameter binomial. 3: Poisson count `r_agd` over the exposure
  // `E_agd`, with each patient's follow-up time in `follow_up_ipd`.
  int<lower=1,upper=6> agd_family;
  array[agd_family == 3 ? 0 : n_agd_rows] int<lower=1> n_agd;
  array[n_agd_rows] int<lower=0> r_agd;
  array[agd_family == 3 ? n_agd_rows : 0] real<lower=1e-12> E_agd;
  // With Poisson AgD rows, the weight of each row in its population's rate
  // estimands, and nowhere else.
  array[agd_family == 3 ? n_agd_rows : 0] real<lower=1e-12> agd_target_weight;
  vector<lower=1e-12>[agd_family == 3 ? n_ipd : 0] follow_up_ipd;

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

  int<lower=1,upper=3> link;

  // Joint arms. `mu_joint` is the arm's intercept; `n_lev` the levels of its
  // second split and `n_cell` twice the most of them; `H` its patient margins
  // (N, a, b) and `R` its event margins (R, r_a, r_b), a and r_a in the
  // designated level of the first split, b and r_b in the levels of the
  // second but the last. The 2 n_lev cells are listed by row, the designated
  // level of the first split over the levels of the second and then its rest;
  // at two levels they are 11, 10, 01, 00. The places an arm of fewer levels
  // does not use are zeros and are not read. `cell_in` is 0 for a cell of
  // probability zero under the declared distribution, whose `log_pi` and
  // points are not read. `Xq_cell` is the cells' design as `Xq_int`
  // (equal-weight points), and `X_cell` their centered covariates as `X_int`;
  // `q_joint` is the reported cohort's shares of the cells, the mixture its
  // population estimands read.
  int<lower=0> G;
  int<lower=4> n_cell;
  array[G] int<lower=2,upper=n_cell %/% 2> n_lev;
  array[G] int<lower=1,upper=n_mu> mu_joint;
  array[G, n_cell %/% 2 + 1] int<lower=0> H;
  array[G, n_cell %/% 2 + 1] int<lower=0> R;
  array[G, n_cell] int<lower=0,upper=1> cell_in;
  array[G] vector[n_cell] log_pi;
  array[G, n_cell] matrix[n_int, nB] Xq_cell;
  array[G, n_cell] matrix[n_int, n_cov] X_cell;
  array[G] vector<lower=0,upper=1>[n_cell] q_joint;

  // The estimand fields of include/estimand_data.stan, with `pop_agd` holding
  // the population of each AgD row followed by that of each joint cohort.
  // A population holds patients, equally weighted, or AgD rows and joint
  // cohorts, weighted by their patients; not both. 0 = in none.
  int<lower=1> n_pop;
  array[n_ipd] int<lower=0,upper=n_pop> pop_ipd;
  array[n_agd_rows + G] int<lower=0,upper=n_pop> pop_agd;
  int<lower=0> n_effect;
  array[n_effect] int<lower=1,upper=n_mu> effect_mu;
  array[n_effect] int<lower=1,upper=n_mu> effect_ref;
  array[n_effect] int<lower=1,upper=n_pop> effect_pop;
  int<lower=0> n_delta;
  array[n_delta] int<lower=1,upper=n_slope> delta_slope;
  array[n_delta] int<lower=1,upper=n_slope> delta_ref;
}

transformed data {
#include include/layout_transformed_data.stan
  // With Poisson AgD rows the estimands are rates, and the binary ones are
  // empty; otherwise the reverse.
  int rate = agd_family == 3;
  int n_mu_binary = rate ? 0 : n_mu;
  int n_effect_binary = rate ? 0 : n_effect;
  vector[rate ? n_ipd : 0] log_follow_up_ipd = log(follow_up_ipd);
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
  if (rate && link != 3)
    reject("Poisson AgD rows pair with the complementary log-log link only.");
  if (agd_family == 4)
    reject("Negative binomial AgD rows (agd_family = 4) are read by the ",
           "count program only.");
  if (G > 0 && agd_family != 1)
    reject("Joint arms are read with binomial AgD rows (agd_family = 1) only.");
  // The summands of the three sums of each joint cohort of two splits of two
  // levels: its event and non-event summands are rows pos[g, 1] and pos[g, 2]
  // on of `C_joint` and `base_joint`, len[g, 1] and len[g, 2] of them. A
  // cohort of more levels lists none; `lfact_joint` holds log 0!, log 1!, ...
  // for its sums. den_joint[g] is the log of the patient sum, which no
  // parameter changes.
  array[G, 2] int pos_joint = rep_array(1, G, 2);
  array[G, 2] int len_joint = rep_array(0, G, 2);
  int K_joint = 0;
  int N_joint = 0;
  for (g in 1:G) {
    if (n_lev[g] > 2) {
      N_joint = max(N_joint, H[g, 1]);
      continue;
    }
    len_joint[g, 1] = joint_n_terms(R[g, 1], R[g, 2], R[g, 3], cell_in[g]);
    len_joint[g, 2] = joint_n_terms(H[g, 1] - R[g, 1], H[g, 2] - R[g, 2],
                                    H[g, 3] - R[g, 3], cell_in[g]);
    if (len_joint[g, 1] == 0 || len_joint[g, 2] == 0)
      reject("Joint arm ", g, ": no table of its cells has its event margins.");
    pos_joint[g, 1] = K_joint + 1;
    pos_joint[g, 2] = K_joint + len_joint[g, 1] + 1;
    K_joint += len_joint[g, 1] + len_joint[g, 2];
  }
  matrix[K_joint, 4] C_joint;
  vector[K_joint] base_joint;
  vector[G] den_joint;
  vector[N_joint + 1] lfact_joint
    = lgamma(linspaced_vector(N_joint + 1, 1, N_joint + 1));
  for (g in 1:G) {
    int L = n_lev[g];
    if (L > 2) {
      vector[2 * L] l = joint_cell_log(log_pi[g][1:(2 * L)], cell_in[g, 1:(2 * L)]);
      array[L + 1] int rest;
      for (i in 1:(L + 1)) rest[i] = H[g, i] - R[g, i];
      den_joint[g] = joint_levels_log_z(l, H[g, 1:(L + 1)], lfact_joint);
      if (den_joint[g] == negative_infinity())
        reject("Joint arm ", g, ": no table of its cells has its patient margins.");
      if (joint_levels_log_z(l, R[g, 1:(L + 1)], lfact_joint) == negative_infinity()
          || joint_levels_log_z(l, rest, lfact_joint) == negative_infinity())
        reject("Joint arm ", g, ": no table of its cells has its event margins.");
      continue;
    }
    matrix[len_joint[g, 1], 4] ce = joint_counts(R[g, 1], R[g, 2], R[g, 3],
                                                  cell_in[g]);
    matrix[len_joint[g, 2], 4] cf = joint_counts(H[g, 1] - R[g, 1],
                                                  H[g, 2] - R[g, 2],
                                                  H[g, 3] - R[g, 3], cell_in[g]);
    if (joint_n_terms(H[g, 1], H[g, 2], H[g, 3], cell_in[g]) == 0)
      reject("Joint arm ", g, ": no table of its cells has its patient margins.");
    C_joint[pos_joint[g, 1]:(pos_joint[g, 1] + len_joint[g, 1] - 1)] = ce;
    C_joint[pos_joint[g, 2]:(pos_joint[g, 2] + len_joint[g, 2] - 1)] = cf;
    base_joint[pos_joint[g, 1]:(pos_joint[g, 1] + len_joint[g, 1] - 1)]
      = joint_base(ce, log_pi[g], cell_in[g]);
    base_joint[pos_joint[g, 2]:(pos_joint[g, 2] + len_joint[g, 2] - 1)]
      = joint_base(cf, log_pi[g], cell_in[g]);
    den_joint[g] = log_sum_exp(joint_base(joint_counts(H[g, 1], H[g, 2],
                                                       H[g, 3], cell_in[g]),
                                          log_pi[g], cell_in[g]));
  }
  // Whether each population holds a joint cohort: its AgD members listed
  // past `n_agd_rows` in `agd_of_pop`.
  array[n_pop] int pop_has_joint = rep_array(0, n_pop);
  for (g in 1:G) {
    if (pop_agd[n_agd_rows + g] > 0) pop_has_joint[pop_agd[n_agd_rows + g]] = 1;
  }
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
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
  vector[n_ipd] eta_ipd;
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
  // The follow-up offset of a patient whose outcome is paired with counts.
  if (rate) eta_ipd += log_follow_up_ipd;
  mu = head(allbeta, n_mu);
  beta = slope_groups(allbeta, coef_of_slope, slope_start, n_cov);
}

model {
  // Priors are placed on the original-scale parameters (intercepts + slopes).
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

  if (weighted || agd_family >= 5) {
    // Rows with strata read their weights; the others are unchanged.
    vector[hierarchical ? nB : 0] coef_h;
    if (hierarchical) coef_h = append_row(mu, beta_tilde);
    if (rate)
      poisson_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int,
                               r_agd, E_agd, row_weighted, log_w_int);
    else
      binary_rows_weighted_lp(hierarchical ? coef_h : beta_tilde, Xq_int,
                              r_agd, n_agd, rep_vector(0, n_agd_rows), link,
                              agd_family, row_weighted, log_w_int, c_all,
                              lch_int, lch_start);
  } else if (rate) {
    // Poisson AgD rows: the average rate over a row's covariates.
    if (hierarchical)
      poisson_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, E_agd, n_int);
    else
      poisson_agd_lp(beta_tilde, Xq_int, r_agd, E_agd, n_int);
  } else {
    // The binomial AgD likelihood uses average probability, not average linear predictor.
    if (hierarchical)
      binary_agd_lp(append_row(mu, beta_tilde), Xq_int, r_agd, n_agd, link,
                    n_int, agd_family == 2);
    else
      binary_agd_lp(beta_tilde, Xq_int, r_agd, n_agd, link, n_int,
                    agd_family == 2);
  }

  // Joint arms: one law per cohort, after the AgD rows.
  for (g in 1:G) {
    int K = 2 * n_lev[g];
    array[K] vector[n_int] eta_cell;
    for (c in 1:K) {
      if (hierarchical)
        eta_cell[c] = Xq_cell[g, c] * append_row(mu, beta_tilde);
      else
        eta_cell[c] = Xq_cell[g, c] * beta_tilde;
    }
    target += joint_law(eta_cell, cell_in[g, 1:K], link, C_joint, base_joint,
                        pos_joint[g], len_joint[g], den_joint[g],
                        log_pi[g][1:K], H[g, 1:(n_lev[g] + 1)],
                        R[g, 1:(n_lev[g] + 1)], lfact_joint);
  }
}

generated quantities {
  // Estimands are marginal, response-scale population averages:
  // `p_pop[a, p]` is the event probability under intercept a standardized to
  // population p, with its log and the log of its complement.
  matrix[n_mu_binary, n_pop] p_pop;
  matrix[n_mu_binary, n_pop] log_p_pop;
  matrix[n_mu_binary, n_pop] log_q_pop;
  vector[n_effect_binary] lor;
  vector[n_effect_binary] rd;
  vector[n_effect_binary] rr;
  // With Poisson AgD rows: `rate_pop[a, p]` is the rate under intercept a
  // standardized to population p, with its log, as the count program gives
  // it (patients equally weighted, AgD rows by `agd_target_weight`), and
  // `delta` the rate ratios of the reported effects, marginal hazard ratios
  // at zero.
  matrix[rate ? n_mu : 0, n_pop] rate_pop;
  matrix[rate ? n_mu : 0, n_pop] log_rate_pop;
  vector[rate ? n_effect : 0] delta;
  // Effect modification parameters (difference in regression coefficients)
  array[n_delta] vector[n_cov] delta_beta;
  vector[n_ipd] log_lik_ipd;
  vector[n_agd_rows] log_lik_agd;
  // One term per joint cohort, log P(r | h).
  vector[G] log_lik_joint;

  for (a in 1:n_mu) {
    vector[n_cov] b = beta[slope_of_mu[a]];
    if (rate) {
      vector[n_ipd] log_rate_i = mu[a] + X_ipd * b;
      for (p in 1:n_pop) {
        if (n_ipd_pop[p] > 0) {
          array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
          log_rate_pop[a, p] = log_mean_exp_vec(log_rate_i[rows]);
        } else {
          array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
          vector[n_agd_pop[p]] log_rate_k;
          for (j in 1:n_agd_pop[p]) {
            if (row_weighted[rows[j]])
              log_rate_k[j] = log_wmean_exp(mu[a] + X_int[rows[j]] * b,
                                            log_w_int[rows[j]]);
            else
              log_rate_k[j] = log_mean_exp_vec(mu[a] + X_int[rows[j]] * b);
          }
          log_rate_pop[a, p] = log_weighted_mean_exp_vec(log_rate_k,
                                                         to_vector(agd_target_weight[rows]));
        }
        rate_pop[a, p] = exp(log_rate_pop[a, p]);
      }
      continue;
    }
    // Patients: the intercept applied to every patient's covariates.
    vector[n_ipd] eta_a = mu[a] + X_ipd * b;
    vector[n_ipd] log_p_i = log_event_prob_binary_vec(eta_a, link);
    vector[n_ipd] log_q_i = log_nonevent_prob_binary_vec(eta_a, link);
    // AgD rows: the average over each row's integration points.
    vector[n_agd_rows] log_p_k;
    vector[n_agd_rows] log_q_k;
    for (k in 1:n_agd_rows) {
      vector[n_int] eta_k = mu[a] + X_int[k] * b;
      if (row_weighted[k]) {
        log_p_k[k] = log_wmean_exp(log_event_prob_binary_vec(eta_k, link),
                                   log_w_int[k]);
        log_q_k[k] = log_wmean_exp(log_nonevent_prob_binary_vec(eta_k, link),
                                   log_w_int[k]);
      } else {
        log_p_k[k] = log_mean_event_binary(eta_k, link);
        log_q_k[k] = log_mean_nonevent_binary(eta_k, link);
      }
    }
    // Joint cohorts: the mean over their reported mixture of cells.
    vector[G] log_p_g;
    vector[G] log_q_g;
    for (g in 1:G) {
      int K = 2 * n_lev[g];
      array[K] vector[n_int] eta_cell;
      for (c in 1:K) eta_cell[c] = mu[a] + X_cell[g, c] * b;
      log_p_g[g] = joint_log_mean(eta_cell, q_joint[g][1:K], link, 1);
      log_q_g[g] = joint_log_mean(eta_cell, q_joint[g][1:K], link, 0);
    }
    for (p in 1:n_pop) {
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        log_p_pop[a, p] = log_sum_exp(log_p_i[rows]) - log(n_ipd_pop[p]);
        log_q_pop[a, p] = log_sum_exp(log_q_i[rows]) - log(n_ipd_pop[p]);
      } else if (pop_has_joint[p]) {
        // AgD rows by their sample sizes and joint cohorts by their patients.
        array[n_agd_pop[p]] int members = agd_of_pop[p, 1:n_agd_pop[p]];
        vector[n_agd_pop[p]] lp;
        vector[n_agd_pop[p]] lq;
        vector[n_agd_pop[p]] weights;
        for (j in 1:n_agd_pop[p]) {
          int k = members[j];
          if (k <= n_agd_rows) {
            lp[j] = log_p_k[k];
            lq[j] = log_q_k[k];
            weights[j] = n_agd[k];
          } else {
            lp[j] = log_p_g[k - n_agd_rows];
            lq[j] = log_q_g[k - n_agd_rows];
            weights[j] = H[k - n_agd_rows, 1];
          }
        }
        log_p_pop[a, p] = log_weighted_mean_exp_vec(lp, weights);
        log_q_pop[a, p] = log_weighted_mean_exp_vec(lq, weights);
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
  for (e in 1:n_effect_binary) {
    int a = effect_mu[e];
    int r = effect_ref[e];
    int p = effect_pop[e];
    lor[e] = (log_p_pop[a, p] - log_q_pop[a, p]) -
             (log_p_pop[r, p] - log_q_pop[r, p]);
    rd[e] = exp_difference(log_p_pop[a, p], log_p_pop[r, p]);
    rr[e] = exp(log_p_pop[a, p] - log_p_pop[r, p]);
  }

  for (e in 1:(rate ? n_effect : 0))
    delta[e] = exp(log_rate_pop[effect_mu[e], effect_pop[e]] -
                   log_rate_pop[effect_ref[e], effect_pop[e]]);

  for (d in 1:n_delta)
    delta_beta[d] = beta[delta_slope[d]] - beta[delta_ref[d]];

  // Pointwise log-likelihoods keep IPD observations and AgD rows separate.
  // This is the contract used by loo(), waic(), and DIC helpers.
  for (i in 1:n_ipd)
    log_lik_ipd[i] = bernoulli_link_lpmf(y_ipd[i] | eta_ipd[i], link);

  // AgD log-likelihood mirrors the model block for row-level diagnostics.
  for (k in 1:n_agd_rows) {
    vector[n_int] eta_int = mu[mu_agd[k]] + X_int[k] * beta[slope_of_mu[mu_agd[k]]];
    if (rate)
      log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log(E_agd[k]) +
                                                   row_log_mean_rate(eta_int,
                                                                     row_weighted[k],
                                                                     log_w_int[k]));
    else if (row_weighted[k] || agd_family >= 5)
      log_lik_agd[k] = binary_row_lpmf(r_agd[k] | n_agd[k], eta_int, link,
                                       agd_family, row_weighted[k],
                                       log_w_int[k], c_all[k], lch_int,
                                       lch_start[k]);
    else if (agd_family == 2)
      log_lik_agd[k] = integrated_binomial2_lpmf(r_agd[k] | n_agd[k], eta_int, link);
    else
      log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);
  }

  for (g in 1:G) {
    int K = 2 * n_lev[g];
    array[K] vector[n_int] eta_cell;
    for (c in 1:K)
      eta_cell[c] = mu[mu_joint[g]] + X_cell[g, c] * beta[slope_of_mu[mu_joint[g]]];
    log_lik_joint[g] = joint_law(eta_cell, cell_in[g, 1:K], link, C_joint, base_joint,
                                 pos_joint[g], len_joint[g], den_joint[g],
                                 log_pi[g][1:K], H[g, 1:(n_lev[g] + 1)],
                                 R[g, 1:(n_lev[g] + 1)], lfact_joint);
  }

  vector[n_layout_prior] lprior_parts;
#include include/layout_prior_parts.stan
  real lprior = sum(lprior_parts);
}
