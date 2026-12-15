  // Baseline shape groups. The distribution's shapes (parametric aux and
  // aux2) belong to a group, and intercept a takes those of group
  // `aux_group_of_mu[a]`: one group for every intercept (aux_by = "none"),
  // one per study or one per treatment. For two treatments, groups
  // {1, 1} or {1, 2}. Included after layout_data.stan, which declares n_mu.
  int<lower=1> n_aux_group;
  array[n_mu] int<lower=1,upper=n_aux_group> aux_group_of_mu;
  // Shape regression (`aux_regression`): the shapes of a patient or an
  // integration point are those of its intercept's group times
  // exp(z' beta_aux), with z the centered covariates `aux_cov` of X_ipd and
  // X_int, so the group's shape is the shape at the covariate center. The
  // flexible baselines add z' beta_aux to the log-ratio spline coefficients
  // instead. `aux_cov_sd` is the IPD SD of each of those covariates, the unit
  // of the coefficient priors. Off when n_aux_cov = 0.
  int<lower=0> n_aux_cov;
  array[n_aux_cov] int<lower=1,upper=n_cov> aux_cov;
  vector<lower=0>[n_aux_cov] aux_cov_sd;
