// The two-parameter binomial likelihood of a binary aggregate row. Reads
// log_event_prob_binary_vec() and log_nonevent_prob_binary_vec() from
// binary_functions.stan, which a program includes first.

// Two-parameter binomial for an aggregate row (multinma's `binomial2`). The
// events of n patients whose event probabilities p differ with their
// covariates have mean n * mean(p) and variance n * mean(p * (1 - p)). The
// binomial with that mean and variance has
//   n* = n * mean(p)^2 / mean(p^2),   p* = mean(p^2) / mean(p),
// with 1 - p* = mean(p * (1 - p)) / mean(p), the averages taken over the
// row's integration points and kept in logs. n* is real, so the density is
// written out with lgamma(). With no spread in p, n* = n and p* = mean(p):
// the binomial at the averaged probability. n* is never below n * mean(p),
// but it can fall below r, where no binomial with that mean and variance
// gives r events; the density is then zero and the draw is rejected. A row
// with r = n is refused before sampling, since n* < n whenever the
// probabilities differ.
real integrated_binomial2_lpmf(int r, int n, vector eta, int link_code) {
  int N = num_elements(eta);
  vector[N] log_p = log_event_prob_binary_vec(eta, link_code);
  vector[N] log_q = log_nonevent_prob_binary_vec(eta, link_code);
  real log_p_bar = log_sum_exp(log_p) - log(N);
  real log_p2_bar = log_sum_exp(2 * log_p) - log(N);
  real n_star = n * exp(2 * log_p_bar - log_p2_bar);
  real lp;
  if (n_star < r) return negative_infinity();
  lp = lgamma(n_star + 1) - lgamma(r + 1) - lgamma(n_star - r + 1);
  if (r > 0) lp += r * (log_p2_bar - log_p_bar);
  lp += (n_star - r) * (log_sum_exp(log_p + log_q) - log(N) - log_p_bar);
  return lp;
}
