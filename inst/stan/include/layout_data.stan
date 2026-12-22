  // Coefficient layout: `n_mu` intercepts, then `n_slope_par` slope
  // parameters. An intercept belongs to a treatment, or to one study of a
  // treatment; a slope group is shared by every treatment under SPFA and
  // belongs to one treatment, or one class of treatments, under the relaxed
  // model. `slope_of_mu[a]` is the slope group that goes with intercept a.
  int<lower=1> n_mu;
  int<lower=1> n_slope;
  array[n_mu] int<lower=1,upper=n_slope> slope_of_mu;
  array[n_ipd] int<lower=1,upper=n_mu> mu_ipd;        // intercept of each patient
  array[n_agd_rows] int<lower=1,upper=n_mu> mu_agd;   // intercept of each AgD row

  // Combined (intercepts + covariates) design and optional QR
  // reparameterization. The leading `n_mu` columns select a row's intercept;
  // column `n_mu + slope_map[s, c]` holds covariate c of a row in slope
  // group s.
  int<lower=0,upper=1> qr;               // 1 = sample on the QR scale
  int<lower=1> nB;                       // design columns = n_mu + n_slope_par
  matrix[n_ipd, nB] Xq_ipd;             // design for IPD rows (Q if qr = 1)
  array[n_agd_rows] matrix[n_int, nB] Xq_int;     // design for AgD integration rows
  matrix[nB, nB] R_inv;                  // R^{-1} (identity when qr = 0)

  // Priors: one for every intercept and one per slope group. A slope
  // parameter shared by several groups takes its prior from the first of
  // them; the groups that share it are given the same prior for it.
  // `_dist`: 0 = normal, 1 = student_t, 5 = flat (the codes between them are
  // for positive parameters); `_df` is read only when dist == 1.
  real prior_intercept_mean;
  real<lower=0> prior_intercept_sd;
  int<lower=0,upper=5> prior_intercept_dist;
  real<lower=0> prior_intercept_df;
  array[n_slope] vector[n_cov] prior_slope_mean;
  array[n_slope] vector<lower=0>[n_cov] prior_slope_sd;
  array[n_slope] int<lower=0,upper=5> prior_slope_dist;
  array[n_slope] real<lower=0> prior_slope_df;

  // Slope map: slope group s uses slope parameter `slope_map[s, c]` for
  // covariate c. A covariate whose slope is shared by every group has the
  // same parameter in every row; with every covariate relaxed the map is
  // the blocks `(s - 1) * n_cov + c`. A model with no covariates has
  // n_cov = n_slope_par = 0: every slope group is empty.
  int<lower=0> n_slope_par;
  array[n_slope, n_cov] int<lower=1,upper=n_slope_par> slope_map;

  // Hierarchical intercepts: with `hierarchical = 1` the intercept of an
  // arm of treatment t is mu_0 + d_trt[t - 1] + tau * z (no d_trt for
  // treatment 1, the reference), z standard normal: a normal prior around
  // the treatment mean with one between-study SD tau. The intercepts are
  // then not rotated by the QR step. `trt_of_mu` is the treatment of each
  // intercept. mu_0 takes the intercept prior, every d_trt the `prior_trt`
  // prior and tau the `prior_het` prior; the `prior_trt` and `prior_het`
  // fields are not read otherwise.
  int<lower=0,upper=1> hierarchical;
  int<lower=1> n_trt;
  array[n_mu] int<lower=1,upper=n_trt> trt_of_mu;
  real prior_trt_mean;
  real<lower=0> prior_trt_sd;
  int<lower=0,upper=5> prior_trt_dist;
  real<lower=0> prior_trt_df;
  real prior_het_location;
  real<lower=0> prior_het_scale;
  int<lower=0,upper=4> prior_het_dist;
  real<lower=0> prior_het_df;
