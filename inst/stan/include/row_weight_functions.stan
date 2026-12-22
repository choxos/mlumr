// The weights of the integration points of aggregate rows, which every program
// but the survival ones reads: c / n on a row given as strata
// (set_strata()), 1 / n_int on every other row.

// Whether each row reads weights: a stratified row of a fit with strata.
array[] int strata_rows(int n_rows, int weighted, array[] int stratified) {
  array[n_rows] int out;
  for (k in 1:n_rows) out[k] = weighted ? stratified[k] : 0;
  return out;
}

// Log weights of the points of every row: log(c / n) on a stratified row,
// negative infinity on its padding points of count 0, and -log(n_int) on
// a row without strata. `c_int` may be empty when no row has strata.
array[] vector point_log_weights(int n_rows, array[] int row_weighted,
                                 array[,] int c_int, int n_int) {
  array[n_rows] vector[n_int] log_w;
  for (k in 1:n_rows) {
    if (row_weighted[k]) {
      real log_n = log(sum(c_int[k]));
      for (i in 1:n_int) log_w[k][i] = log(c_int[k, i]) - log_n;
    } else {
      log_w[k] = rep_vector(-log(n_int), n_int);
    }
  }
  return log_w;
}

// log(sum(w * exp(x))): the weighted mean on the log scale, the weights in
// logs summing to one.
real log_wmean_exp(vector x, vector log_w) {
  return log_sum_exp(x + log_w);
}
