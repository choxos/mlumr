// ML-UMR: ordered categorical outcomes.
// Cumulative link model for individual patient data and the multinomial law
// of each aggregate row's reported category counts, each group's probability
// averaged over the row's covariate distribution.
//
// For a patient or an integration point with linear predictor
// eta = mu[a] + x' beta[s], as in the binary program (an intercept a, one per
// treatment or one per study of a treatment, and a slope group s, one under
// SPFA and one per treatment or class of treatments under the relaxed model),
//
//   P(Y > k | x) = F(eta - c_k),  k = 1, ..., C - 1,  c_1 = 0,
//
// with F the inverse logit, the normal CDF or 1 - exp(-exp(z)). The cut
// points are c_(k+1) = c_k + gap_k with positive gaps, which are the
// parameters. One set of cut points serves every intercept, or with
// `cut_per_treatment = 1` each treatment has its own set (c_1 = 0 in every
// set), shared by the intercepts of that treatment's studies.
//
// An aggregate row reports a partition of the categories into contiguous
// groups: `reported[k, j] = 1` where category j starts a group (always
// j = 1) and `r_agd[k, j]` is that group's count (0 where `reported` is 0).
// The row's log likelihood is the multinomial over its groups, coefficient
// included, at the group probabilities averaged over its integration points;
// each group probability is formed per point as a stable interval probability
// and averaged on the log scale (ordered_functions.stan), never as a
// difference of averaged tails.
//
// Intercepts, slope groups, the slope map, QR and hierarchical intercepts are
// the binary program's (layout_data.stan, layout_transformed_data.stan): the
// likelihood reads the design `Xq_*`, the raw centered design or its scaled
// thin-QR factor, with `allbeta = R_inv * beta_tilde`; the generated
// quantities read the centered covariates. Data of this family are always of
// the second shape, so the program reports no effects: n_effect and n_delta
// are 0, and effects are formed in R from the stored log category masses.

functions {
#include include/priors_functions.stan
#include include/numerical_functions.stan
#include include/binary_functions.stan
#include include/binomial2_functions.stan
#include include/binomial_moments_functions.stan
#include include/binomial_exact_functions.stan
#include include/strata_functions.stan
#include include/count_functions.stan
#include include/layout_functions.stan
#include include/ordered_functions.stan
}

data {
  // Number of ordered categories, C.
  int<lower=2> n_cat;

  // Patients: the category of each, 1 to C.
  int<lower=0> n_ipd;
  array[n_ipd] int<lower=1,upper=n_cat> y_ipd;
  int<lower=0> n_cov;
  matrix[n_ipd, n_cov] X_ipd;            // centered covariates

  // Aggregate rows: the count of each reported group at its lowest category
  // and 0 elsewhere, the mask of reported categories, and the row totals,
  // which weight the rows of a population.
  int<lower=0> n_agd_rows;
  array[n_agd_rows, n_cat] int<lower=0> r_agd;
  array[n_agd_rows, n_cat] int<lower=0,upper=1> reported;
  array[n_agd_rows] int<lower=1> n_agd;

  // Row-specific integration points approximate each row's covariate
  // distribution.
  int<lower=1> n_int;
  array[n_agd_rows] matrix[n_int, n_cov] X_int;   // centered covariates
  // Strata (set_strata()): whole counts of a stratified row's patients at
  // its points, 0 on padding, as in the binary program.
  int<lower=0,upper=1> weighted;
  array[weighted ? n_agd_rows : 0] int<lower=0,upper=1> stratified;
  array[weighted ? n_agd_rows : 0, n_int] int<lower=0> c_int;

#include include/layout_data.stan

  // 1 = logit, 2 = probit, 3 = complementary log-log.
  int<lower=1,upper=3> link;

  // Cut points: one set for every intercept (0), or one set per treatment
  // (1), each intercept taking its treatment's set.
  int<lower=0,upper=1> cut_per_treatment;
  // Prior of the gaps of each set: the anchored conditional Dirichlet (1),
  // or independent priors on the gaps (0) of the family `prior_aux_dist`
  // (0 = half-normal, 1 = half Student t, 2 = exponential with rate
  // 1 / scale, 3 = lognormal, 4 = Student t on the log), which are read only
  // then.
  int<lower=0,upper=1> prior_gap_dirichlet;
  real prior_aux_location;
  real<lower=0> prior_aux_scale;
  int<lower=0,upper=4> prior_aux_dist;
  real<lower=0> prior_aux_df;

#include include/estimand_data.stan
}

transformed data {
#include include/layout_transformed_data.stan
  // The cut point set of each intercept.
  int n_set = cut_per_treatment ? n_trt : 1;
  array[n_mu] int set_of_mu;
  for (a in 1:n_mu) set_of_mu[a] = cut_per_treatment ? trt_of_mu[a] : 1;
  array[n_agd_rows] int row_weighted = strata_rows(n_agd_rows, weighted,
                                                   stratified);
  array[n_agd_rows] vector[n_int] log_w_int
    = point_log_weights(n_agd_rows, row_weighted, c_int, n_int);

  if (n_effect != 0 || n_delta != 0)
    reject("Ordered outcomes report no effects in the program: n_effect and ",
           "n_delta must be 0.");
  if (cut_per_treatment) {
    array[n_trt] int used = rep_array(0, n_trt);
    for (a in 1:n_mu) used[trt_of_mu[a]] = 1;
    if (sum(used) != n_trt)
      reject("With a cut point set per treatment every treatment needs an ",
             "intercept.");
  }
  for (k in 1:n_agd_rows) {
    if (reported[k, 1] != 1)
      reject("Aggregate row ", k, " must report its first category.");
    if (sum(reported[k]) < 2)
      reject("Aggregate row ", k, " must report at least two groups.");
    for (j in 1:n_cat) {
      if (reported[k, j] == 0 && r_agd[k, j] != 0)
        reject("Aggregate row ", k, " has a count in category ", j,
               ", which it does not report.");
    }
    if (sum(r_agd[k]) != n_agd[k])
      reject("The counts of aggregate row ", k, " must sum to n_agd.");
    if (row_weighted[k] && sum(c_int[k]) == 0)
      reject("Aggregate row ", k, " is given as strata without patients.");
  }
}

parameters {
  // Combined coefficients on the (QR) sampling scale: the intercepts, then
  // the slope parameters; the slope parameters alone with hierarchical
  // intercepts.
  vector[hierarchical ? nB - n_mu : nB] beta_tilde;
  // The C - 2 positive gaps between successive cut points of each set.
  array[n_set] vector<lower=0>[n_cat - 2] cut_gap;
  // Hierarchical intercepts (sizes zero otherwise), as in the binary program.
  vector[hierarchical] mu_0;
  vector[hierarchical ? n_trt - 1 : 0] d_trt;
  vector<lower=0>[hierarchical] tau;
  vector[hierarchical ? n_mu : 0] z_mu;
}

transformed parameters {
  // Original-scale coefficients, as in the binary program.
  vector[nB] allbeta;
  vector[n_mu] mu;
  array[n_slope] vector[n_cov] beta;
  vector[n_ipd] eta_ipd;
  // The cut points of each set, c_1 = 0.
  array[n_set] vector[n_cat - 1] cut;
  if (hierarchical) {
    vector[nB] coef = design_coefficients(beta_tilde, hierarchical, mu_0,
                                          d_trt, tau, z_mu, trt_of_mu);
    allbeta = qr ? R_inv * coef : coef;
    eta_ipd = Xq_ipd * coef;
  } else {
    if (qr)
      allbeta = R_inv * beta_tilde;
    else
      allbeta = beta_tilde;
    eta_ipd = Xq_ipd * beta_tilde;
  }
  mu = head(allbeta, n_mu);
  beta = slope_groups(allbeta, coef_of_slope, slope_start, n_cov);
  for (t in 1:n_set) cut[t] = append_row(0, cumulative_sum(cut_gap[t]));
}

model {
  // Priors on the original-scale intercepts and slopes, as in the binary
  // program.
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
  // The gaps of each set, independently of the other sets. The anchored
  // conditional Dirichlet carries the log Jacobian of the map from the gaps
  // to the category probabilities at the anchor.
  for (t in 1:n_set) {
    if (prior_gap_dirichlet) {
      target += ordered_dirichlet_gap_lpdf(cut_gap[t] | link);
    } else {
      for (g in 1:(n_cat - 2))
        target += log_prior_sigma(cut_gap[t][g], prior_aux_location,
                                  prior_aux_scale, prior_aux_dist,
                                  prior_aux_df);
    }
  }

  // Patients, each at its own intercept's cut points.
  for (i in 1:n_ipd) {
    int t = set_of_mu[mu_ipd[i]];
    target += ordered_patient_lpmf(y_ipd[i] | eta_ipd[i], cut[t], cut_gap[t],
                                   link);
  }

  // Aggregate rows: the design rows of each row's integration points times
  // the coefficients, `beta_tilde` itself, or with hierarchical intercepts
  // `mu` followed by `beta_tilde` (the intercept block of R_inv is the
  // identity, checked in transformed data).
  {
    vector[hierarchical ? nB : 0] coef_h;
    if (hierarchical) coef_h = append_row(mu, beta_tilde);
    for (k in 1:n_agd_rows) {
      int t = set_of_mu[mu_agd[k]];
      vector[n_int] eta_int = Xq_int[k] * (hierarchical ? coef_h : beta_tilde);
      target += ordered_row_lpmf(r_agd[k] | reported[k], eta_int,
                                 log_w_int[k], cut[t], cut_gap[t], link);
    }
  }
}

generated quantities {
  // `log_mass_pop[a, p][j]`: the log probability of category j under
  // intercept a, standardized to population p (patients equally weighted;
  // aggregate rows averaged over their points and weighted by `n_agd`).
  // The tails are log sums of the masses: `log_exceed_pop[a, p][k]` is
  // log P(Y > k) and `log_below_pop[a, p][k]` is log P(Y <= k).
  array[n_mu, n_pop] vector[n_cat] log_mass_pop;
  array[n_mu, n_pop] vector[n_cat - 1] log_exceed_pop;
  array[n_mu, n_pop] vector[n_cat - 1] log_below_pop;
  // Pointwise log likelihood: one patient, and one aggregate row with its
  // whole count vector, coefficient included.
  vector[n_ipd] log_lik_ipd;
  vector[n_agd_rows] log_lik_agd;

  for (a in 1:n_mu) {
    int t = set_of_mu[a];
    vector[n_cov] b = beta[slope_of_mu[a]];
    for (p in 1:n_pop) {
      vector[n_cat] log_mass;
      if (n_ipd_pop[p] > 0) {
        array[n_ipd_pop[p]] int rows = ipd_of_pop[p, 1:n_ipd_pop[p]];
        log_mass = ordered_log_category_mass(mu[a] + X_ipd[rows] * b,
                                             rep_vector(0, n_ipd_pop[p]),
                                             cut[t], cut_gap[t], link);
      } else {
        array[n_agd_pop[p]] int rows = agd_of_pop[p, 1:n_agd_pop[p]];
        vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);
        matrix[n_agd_pop[p], n_cat] row_mass;
        for (j in 1:n_agd_pop[p]) {
          row_mass[j] = ordered_log_category_mass(mu[a] + X_int[rows[j]] * b,
                                                  log_w_int[rows[j]], cut[t],
                                                  cut_gap[t], link)';
        }
        for (c in 1:n_cat)
          log_mass[c] = log_weighted_mean_exp_vec(col(row_mass, c), weights);
      }
      log_mass_pop[a, p] = log_mass;
      log_exceed_pop[a, p] = ordered_log_exceed_from_mass(log_mass);
      log_below_pop[a, p] = ordered_log_below_from_mass(log_mass);
    }
  }

  for (i in 1:n_ipd) {
    int t = set_of_mu[mu_ipd[i]];
    log_lik_ipd[i] = ordered_patient_lpmf(y_ipd[i] | eta_ipd[i], cut[t],
                                          cut_gap[t], link);
  }
  for (k in 1:n_agd_rows) {
    int a = mu_agd[k];
    int t = set_of_mu[a];
    vector[n_int] eta_int = mu[a] + X_int[k] * beta[slope_of_mu[a]];
    log_lik_agd[k] = ordered_row_lpmf(r_agd[k] | reported[k], eta_int,
                                      log_w_int[k], cut[t], cut_gap[t], link);
  }

  vector[n_layout_prior + (n_cat > 2)] lprior_parts;
#include include/layout_prior_parts.stan
  if (n_cat > 2) {
    int k = n_layout_prior + 1;
    lprior_parts[k] = 0;
    for (t in 1:n_set) {
      if (prior_gap_dirichlet) {
        lprior_parts[k] += ordered_dirichlet_gap_lpdf(cut_gap[t] | link);
      } else {
        for (g in 1:(n_cat - 2))
          lprior_parts[k] += log_prior_sigma(cut_gap[t][g], prior_aux_location,
                                             prior_aux_scale, prior_aux_dist,
                                             prior_aux_df);
      }
    }
  }
  real lprior = sum(lprior_parts);
}
