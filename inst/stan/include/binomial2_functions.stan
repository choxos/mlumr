// The two-parameter binomial likelihood of a binary aggregate row. Reads
// log_event_prob_binary_vec() and log_nonevent_prob_binary_vec() from
// binary_functions.stan, which a program includes first.

// log(mean(exp(x))), taken about the largest x so that the largest term is
// 1: the log of a mean near one keeps its digits, which
// log_sum_exp(x) - log(N) loses to the subtraction of log(N).
real binomial2_log_mean_exp(vector x) {
  real m = max(x);
  if (m == negative_infinity()) return negative_infinity();
  return m + log(mean(exp(x - m)));
}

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
// floor(n*)), and a count above n* gets none, except within the rounding
// allowance below, where the row is read at n* = r. n* is never above n, but it can fall below r; the term is then
// negative infinity and the draw is rejected.
//
// Cases taken before the ratios are formed:
// * every probability exactly 0 or 1, j of them 1 among N points: the count
//   is n j / N for certain, so the term is 0 when r N = n j and negative
//   infinity otherwise, compared in reals since r N and n j can exceed the
//   range of an int;
// * one probability over the row (equal points, or one point): the binomial
//   of size n, with each log probability entering by its mean over the
//   points, which is the common value to the last digit and gives every
//   point's predictor its share 1 / N of the derivative, as the log of the
//   mean probability does there;
// The means are taken relative to the largest log probability, m, which
// cancels from the ratio n* / n exactly, so n* and p* keep their digits when
// every risk is rare. n* = r is allowed and keeps the whole expression, whose
// value is then r log(p*), so that the derivative in n* is kept; n* < r is
// rejected beyond the rounding allowance of the computed n*, and inside it
// the row is read at n* = r. r = n is no exception: probabilities that
// differ give n* < n, refused, unless the spread is so small that n* falls
// short of n only by rounding, when the row takes the value of equal points.
real integrated_binomial2_lpmf(int r, int n, vector eta, int link_code) {
  int N = num_elements(eta);
  vector[N] log_p = log_event_prob_binary_vec(eta, link_code);
  vector[N] log_q = log_nonevent_prob_binary_vec(eta, link_code);
  real m;
  real log_p_bar;
  real log_p2_bar;
  real log_p_star;
  real log1m_p_star;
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
    // Exact while r N and n j stay below 2^53, past which the product is
    // rounded as a real: with n below 2^31, for rows of up to 2^22 points.
    return 1.0 * r * N == 1.0 * n * n_ones ? 0.0 : negative_infinity();
  }
  // The sizes in reals before they are incremented: n + 1 overflows an int
  // at n = 2147483647.
  if (max(log_p) == min(log_p) && max(log_q) == min(log_q)) {
    lp = lgamma(n + 1.0) - lgamma(r + 1.0) - lgamma(n - r + 1.0);
    if (r > 0) lp += r * mean(log_p);
    if (r < n) lp += (n - r) * mean(log_q);
    return lp;
  }
  // log mean(p) - m and log mean(p^2) - 2 m.
  m = max(log_p);
  log_p_bar = binomial2_log_mean_exp(log_p - m);
  log_p2_bar = binomial2_log_mean_exp(2 * (log_p - m));
  n_star = n * exp(2 * log_p_bar - log_p2_bar);
  // An exact n* = r can be computed a few units in the last place below r
  // (3.999999999999997 for 4), so n* is rejected only when it is below r by
  // more than the rounding of its computation: a relative 4 N machine
  // epsilons bounds the rounding of the two means of N terms in (0, 1],
  // taken about the largest, and of the ratio formed of them; the product
  // is formed in reals, as 4 N overflows an int at N = 2^29. A shortfall
  // of n* beyond it, as 0.03125 events at r = 968750001 over 32 points, is
  // refused. The allowance bounds rounding; it does not prove that a
  // shortfall inside it is rounding, and it reaches one event where r N is
  // near 1e15.
  if (n_star < r * (1 - 4.0 * N * machine_precision())) {
    return negative_infinity();
  }
  // r = n with n* short of n by rounding alone: the equal points' value,
  // since the means about m round the spread away.
  if (r == n) return n * mean(log_p);
  log_p_star = log_p2_bar - log_p_bar + m;
  // Inside the allowance the row is read at n* = r: r log(p*), a weight of
  // at most one, continuous with n* >= r. The general expression would go on
  // with n* - r negative, past the pole of lgamma(n* - r + 1) at a
  // shortfall of one event, and above a weight of one.
  if (n_star < r) return r * log_p_star;
  // log(1 - p*) as log1m of p* when p* is below one half, where the
  // difference of the log means would lose the complement to rounding (at
  // rare risks it rounds to 0), and as that difference above, where 1 - p*
  // is small and log1m of p* would lose it.
  if (log_p_star < -log2()) {
    log1m_p_star = log1m_exp(log_p_star);
  } else {
    log1m_p_star = binomial2_log_mean_exp(log_p + log_q - m) - log_p_bar;
  }
  lp = lgamma(n_star + 1) - lgamma(r + 1.0) - lgamma(n_star - r + 1);
  if (r > 0) lp += r * log_p_star;
  lp += (n_star - r) * log1m_p_star;
  return lp;
}
