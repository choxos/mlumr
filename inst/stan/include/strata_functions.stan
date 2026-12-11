// Aggregate rows given as strata (set_strata()): a row's patients are whole
// counts on its integration points, so each point carries the weight
// c / n instead of 1 / n_int. Rows without strata keep their unweighted
// expressions everywhere, and a fit with no strata never reaches this
// file's weighted paths. Reads binary_functions.stan and
// binomial2_functions.stan, which a program includes first.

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

// The plain binomial at the weighted mean probability.
real integrated_binomial_weighted_lpmf(int r, int n, vector eta,
                                       int link_code, vector log_w) {
  real lp = lgamma(n + 1.0) - lgamma(r + 1.0) - lgamma(n - r + 1.0);
  if (r > 0)
    lp += r * log_wmean_exp(log_event_prob_binary_vec(eta, link_code), log_w);
  if (r < n)
    lp += (n - r) * log_wmean_exp(log_nonevent_prob_binary_vec(eta, link_code),
                                  log_w);
  return lp;
}

// The two-parameter binomial with every average weighted, case by case as
// integrated_binomial2_lpmf(), read over the points of positive count only:
// a padding point changes no maximum, no equality and no allowance. Every
// point at an endpoint: the count is the count of patients at points whose
// probability is 1, compared in whole counts.
real integrated_binomial2_weighted_lpmf(int r, int n, vector eta,
                                        int link_code, vector log_w_all,
                                        data array[] int c) {
  int N = 0;
  for (i in 1:num_elements(eta)) if (c[i] > 0) N += 1;
  vector[N] log_p;
  vector[N] log_q;
  vector[N] log_w;
  int all_ends = 1;
  int sure = 0;
  int j = 0;
  real m;
  real log_p_bar;
  real log_p2_bar;
  real log_p_star;
  real log1m_p_star;
  real n_star;
  real lp;
  for (i in 1:num_elements(eta)) {
    if (c[i] > 0) {
      j += 1;
      log_p[j] = log_event_prob_binary(eta[i], link_code);
      log_q[j] = log_nonevent_prob_binary(eta[i], link_code);
      log_w[j] = log_w_all[i];
      if (log_q[j] == negative_infinity()) sure += c[i];
      else if (log_p[j] > negative_infinity()) all_ends = 0;
    }
  }
  if (all_ends) return r == sure ? 0.0 : negative_infinity();
  if (max(log_p) == min(log_p) && max(log_q) == min(log_q)) {
    lp = lgamma(n + 1.0) - lgamma(r + 1.0) - lgamma(n - r + 1.0);
    if (r > 0) lp += r * dot_product(exp(log_w), log_p);
    if (r < n) lp += (n - r) * dot_product(exp(log_w), log_q);
    return lp;
  }
  m = max(log_p);
  log_p_bar = log_wmean_exp(log_p - m, log_w);
  log_p2_bar = log_wmean_exp(2 * (log_p - m), log_w);
  n_star = n * exp(2 * log_p_bar - log_p2_bar);
  if (n_star < r * (1 - 4.0 * N * machine_precision())) {
    return negative_infinity();
  }
  if (r == n) return n * dot_product(exp(log_w), log_p);
  log_p_star = log_p2_bar - log_p_bar + m;
  if (n_star < r) return r * log_p_star;
  if (log_p_star < -log2()) {
    log1m_p_star = log1m_exp(log_p_star);
  } else {
    log1m_p_star = log_wmean_exp(log_p + log_q - m, log_w) - log_p_bar;
  }
  lp = lgamma(n_star + 1) - lgamma(r + 1.0) - lgamma(n_star - r + 1);
  if (r > 0) lp += r * log_p_star;
  lp += (n_star - r) * log1m_p_star;
  return lp;
}

// Counts of every row's points: `c_int` on a fit with strata, 0 otherwise,
// so that every row can be indexed whatever the fit.
array[,] int point_counts(int n_rows, int weighted, array[,] int c_int,
                          int n_int) {
  if (weighted) return c_int;
  return rep_array(0, n_rows, n_int);
}

// A binary aggregate row by its likelihood code (1: plain binomial, 2:
// two-parameter binomial, 5: two-moment count model, 6: exact Poisson
// binomial of the strata), weighted when the row has strata. The moment
// model reads every row's weights (1 / n_int without strata); a row read
// exactly has strata, or is homogeneous and reads the plain binomial.
real binary_row_lpmf(int r, int n, vector eta, int link_code, int code,
                     int row_weighted, vector log_w, data array[] int c,
                     data vector lch, data array[] int lch_start) {
  if (code == 5)
    return integrated_binomial_moments_lpmf(
      r | n, eta, link_code, log_w,
      row_weighted ? to_vector(c)
                   : rep_vector(n * 1.0 / num_elements(eta), num_elements(eta)));
  if (code == 6 && row_weighted)
    return integrated_binomial_exact_lpmf(r | eta, link_code, c, lch,
                                          lch_start);
  if (!row_weighted) {
    if (code == 2) return integrated_binomial2_lpmf(r | n, eta, link_code);
    return integrated_binomial_lpmf(r | n, eta, link_code);
  }
  if (code == 2)
    return integrated_binomial2_weighted_lpmf(r | n, eta, link_code, log_w, c);
  return integrated_binomial_weighted_lpmf(r | n, eta, link_code, log_w);
}

// The binary aggregate rows of a fit with strata or read by codes 5 and 6,
// one body whatever the coefficients are (see binary_agd_lp()). `log_offset` is added to every
// point's predictor: the log follow-up time of rows paired with counts,
// zero otherwise.
void binary_rows_weighted_lp(vector coef, data array[] matrix Xq_int,
                             data array[] int r_agd, data array[] int n_agd,
                             data vector log_offset, data int link_code,
                             data int code, data array[] int row_weighted,
                             data array[] vector log_w,
                             data array[,] int c_all, data vector lch,
                             data array[,] int lch_start) {
  for (k in 1:size(r_agd)) {
    vector[rows(Xq_int[k])] eta_int = Xq_int[k] * coef + log_offset[k];
    target += binary_row_lpmf(r_agd[k] | n_agd[k], eta_int, link_code, code,
                              row_weighted[k], log_w[k],
                              c_all[k], lch, lch_start[k]);
  }
}

// The log rate of a count row averaged over its points: weighted on a row
// with strata, the unweighted expression of poisson_agd_lp() otherwise.
real row_log_mean_rate(vector log_rate, int row_weighted, vector log_w) {
  if (row_weighted) return log_wmean_exp(log_rate, log_w);
  return log_sum_exp(log_rate) - log(num_elements(log_rate));
}

// Poisson count rows of a fit with strata.
void poisson_rows_weighted_lp(vector coef, data array[] matrix Xq_int,
                              data array[] int r_agd, data array[] real E_agd,
                              data array[] int row_weighted,
                              data array[] vector log_w) {
  for (k in 1:size(r_agd)) {
    r_agd[k] ~ poisson_log(log(E_agd[k]) +
                           row_log_mean_rate(Xq_int[k] * coef,
                                             row_weighted[k], log_w[k]));
  }
}
