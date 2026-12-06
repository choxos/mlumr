// The slope groups of a coefficient vector laid out as `n_mu` intercepts
// followed by `n_slope` blocks of `n_cov` slopes.
array[] vector slope_groups(vector allbeta, int n_mu, int n_slope, int n_cov) {
  array[n_slope] vector[n_cov] beta;
  for (s in 1:n_slope)
    beta[s] = segment(allbeta, n_mu + (s - 1) * n_cov + 1, n_cov);
  return beta;
}
