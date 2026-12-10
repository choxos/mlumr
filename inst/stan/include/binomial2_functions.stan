// The two-parameter binomial likelihood of a binary aggregate row. Reads
// log_event_prob_binary_vec() and log_nonevent_prob_binary_vec() from
// binary_functions.stan, which a program includes first.

// Two-parameter binomial for an aggregate row, multinma's `binomial2`
// term by term. The events of n patients whose event probabilities p differ
// with their covariates have mean n * mean(p) and variance
// n * mean(p * (1 - p)). The binomial with that mean and variance has
//   n* = n * mean(p)^2 / mean(p^2),   p* = mean(p^2) / mean(p),
// with 1 - p* = mean(p * (1 - p)) / mean(p), the averages taken over the
// row's integration points and kept in logs from the link's log
// probabilities. n* is real, so the term is written out with lgamma(). It is
// the published approximation, not a normalized distribution: its terms over
// the counts 0 to floor(n*) sum to 1 - pbeta(p*, floor(n*) + 1, n* -
// floor(n*)), and a count above n* gets none. n* is never above n, but it can
// fall below r; the term is then negative infinity and the draw is rejected.
//
// Cases taken before the ratios are formed:
// * every probability exactly 0 or 1, j of them 1 among N points: the count
//   is n j / N for certain, so the term is 0 when r N = n j and negative
//   infinity otherwise;
// * one probability over the row (equal points, or one point): the binomial
//   of size n, through integrated_binomial_lpmf(), so that every point's
//   predictor keeps its derivative;
// * r = n with probabilities that differ: n* < n, negative infinity, decided
//   on the spread rather than on n* rounding to n.
// n* = r is allowed and keeps the whole expression, whose value is then
// r log(p*), so that the derivative in n* is kept; only n* < r is rejected.
real integrated_binomial2_lpmf(int r, int n, vector eta, int link_code) {
  int N = num_elements(eta);
  vector[N] log_p = log_event_prob_binary_vec(eta, link_code);
  vector[N] log_q = log_nonevent_prob_binary_vec(eta, link_code);
  real log_p_bar;
  real log_p2_bar;
  real log_pq_bar;
  real n_star;
  real lp;
  int n_ends = 0;
  int n_ones = 0;
  for (i in 1:N) {
    if (log_p[i] == negative_infinity()) {
      n_ends += 1;
    } else if (log_q[i] == negative_infinity()) {
      n_ends += 1;
      n_ones += 1;
    }
  }
  if (n_ends == N) {
    return r * N == n * n_ones ? 0.0 : negative_infinity();
  }
  if (max(log_p) == min(log_p) && max(log_q) == min(log_q)) {
    return integrated_binomial_lpmf(r | n, eta, link_code);
  }
  if (r == n) return negative_infinity();
  log_p_bar = log_sum_exp(log_p) - log(N);
  log_p2_bar = log_sum_exp(2 * log_p) - log(N);
  log_pq_bar = log_sum_exp(log_p + log_q) - log(N);
  n_star = n * exp(2 * log_p_bar - log_p2_bar);
  if (n_star < r) return negative_infinity();
  lp = lgamma(n_star + 1) - lgamma(r + 1) - lgamma(n_star - r + 1);
  if (r > 0) lp += r * (log_p2_bar - log_p_bar);
  lp += (n_star - r) * (log_pq_bar - log_p_bar);
  return lp;
}
