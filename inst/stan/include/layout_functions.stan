// The slopes of each group, read from a coefficient vector of `n_mu`
// intercepts followed by the slope parameters: group s takes its slope for
// covariate c from position `coef_of_slope[s, c]`. A group whose slopes are
// consecutive, `slope_start[s] > 0`, is read as one segment, which costs less
// per evaluation than the general gather. The sizes are passed in, since
// dims() would build a new array on every evaluation.
array[] vector slope_groups(vector allbeta, array[,] int coef_of_slope,
                            array[] int slope_start, int n_cov) {
  int n_slope = size(slope_start);
  array[n_slope] vector[n_cov] beta;
  for (s in 1:n_slope) {
    if (slope_start[s] > 0)
      beta[s] = segment(allbeta, slope_start[s], n_cov);
    else
      beta[s] = allbeta[coef_of_slope[s]];
  }
  return beta;
}

// The coefficients the design multiplies: `beta_tilde` itself, or with
// hierarchical intercepts the intercepts mu_0 + d_trt + tau * z_mu (no
// d_trt for treatment 1) followed by `beta_tilde`, the slopes.
vector design_coefficients(vector beta_tilde, int hierarchical, vector mu_0,
                           vector d_trt, vector tau, vector z_mu,
                           array[] int trt_of_mu) {
  if (!hierarchical) return beta_tilde;
  vector[num_elements(d_trt) + 1] mean_trt = mu_0[1] + append_row(0, d_trt);
  return append_row(mean_trt[trt_of_mu] + tau[1] * z_mu, beta_tilde);
}
