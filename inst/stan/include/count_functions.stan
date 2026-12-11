// Aggregate rows of event counts: row k's count over its exposure E_agd[k]
// at the rate averaged over the row's integration points, the average rate,
// not the average log rate. One body for the aggregate rows whatever the
// coefficients are; the model block passes `beta_tilde` itself, or with
// hierarchical intercepts `mu` followed by `beta_tilde` (transformed data
// checks that R_inv is the identity on them, so they are `mu`). Each row is
// added to target in turn, in the order of the rows.
void poisson_agd_lp(vector coef, data array[] matrix Xq_int,
                    data array[] int r_agd, data array[] real E_agd,
                    data int n_int) {
  for (k in 1:size(r_agd)) {
    vector[n_int] log_lambda_agd_int = Xq_int[k] * coef;
    real log_lambda_agd_bar = log(E_agd[k])
                              + (log_sum_exp(log_lambda_agd_int) - log(n_int));
    r_agd[k] ~ poisson_log(log_lambda_agd_bar);
  }
}
