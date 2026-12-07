// The slopes of each group, read from a coefficient vector of `n_mu`
// intercepts followed by the slope parameters: group s takes its slope for
// covariate c from position `coef_of_slope[s, c]`.
array[] vector slope_groups(vector allbeta, array[,] int coef_of_slope) {
  int n_slope = dims(coef_of_slope)[1];
  int n_cov = dims(coef_of_slope)[2];
  array[n_slope] vector[n_cov] beta;
  for (s in 1:n_slope)
    beta[s] = allbeta[coef_of_slope[s]];
  return beta;
}
