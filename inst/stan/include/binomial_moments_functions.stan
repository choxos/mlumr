// The two-moment count model of a binary aggregate row
// (`agd_likelihood = "binomial_moments"`, code 5). The row's count is read
// from the law T(n, mu, V): Binomial(k, p1) + Bernoulli(ph) +
// Binomial(n - k - 1, p0), with k = floor(mu), h = mu - k, u = mu / n,
// p_x = (1 - s) u + s x and s = sqrt((V0 - V) / (V0 - Vmin)), where
// V0 = n u (1 - u) and Vmin = h (1 - h). It has the mean mu and the variance
// V of the row's patients, whose risks are the points' probabilities under
// the points' weights. At or below the floor (V <= Vmin) the law is
// k + Bernoulli(h). The R reference is three_piece_masses(), moments_slack()
// and moments_row() in tests/parity/count-row-reference.R. Weights are in logs
// and sum to one, so a weighted mean is log_sum_exp(x + log_w).

// log Binomial(i; m, p) at a whole i and a whole-valued real size m.
real binomial_log_mass(real i, real m, real log_p, real log_q) {
  real out = lgamma(m + 1) - lgamma(i + 1) - lgamma(m - i + 1);
  if (i > 0) out += i * log_p;
  if (i < m) out += (m - i) * log_q;
  return out;
}

// log P(T = t) under T(n, mu, V), built on the row's smaller tail: `lu` is
// the log mean of that tail and `l1u` of the other; `d0` is V0 - V, `g` is
// V - Vmin, and `k`, `h` and `hb` = 1 - h are those of the tail, each given
// without cancellation (integrated_binomial_moments_lpmf()).
real three_piece_lpmf(int t, int n, real lu, real l1u, real d0, real g,
                      real k, real h, real hb) {
  real den;
  real ls;
  real l1s;
  real lp1;
  real lq1;
  real lph;
  real lqh;
  real lp0;
  real lq0;
  real m0;
  if (lu == negative_infinity()) return t == 0 ? 0.0 : negative_infinity();
  if (n == 1) return t == 1 ? lu : l1u;
  if (d0 <= 0) return binomial_log_mass(t, n, lu, l1u);
  if (g <= 0) {
    // The floor: k + Bernoulli(h).
    if (h > 0) {
      if (t == k) return log(hb);
      if (t == k + 1) return log(h);
      return negative_infinity();
    }
    return t == k ? 0.0 : negative_infinity();
  }
  // V0 - Vmin split as (V0 - V) + (V - Vmin), so s and 1 - s come from one
  // split: 1 - s = (V - Vmin) / ((V0 - Vmin) (1 + s)).
  den = d0 + g;
  ls = 0.5 * (log(d0) - log(den));
  l1s = log(g) - log(den) - log1p(exp(ls));
  lp1 = log_sum_exp(l1s + lu, ls);
  lq1 = l1s + l1u;
  // (1 - s) u + s h, linear in h at h = 0 (an expected count that is
  // whole), where the logarithm of h has no derivative.
  if (h > 0) lph = log_sum_exp(l1s + lu, ls + log(h));
  else lph = l1s + lu + h * exp(ls - l1s - lu);
  lqh = log_sum_exp(l1s + l1u, ls + log(hb));
  lp0 = l1s + lu;
  lq0 = log_sum_exp(l1s + l1u, ls);
  m0 = n - k - 1;
  {
    // P(T = t) = sum_i Bin(i; k, p1) [(1 - ph) Bin(t - i; m0, p0)
    //            + ph Bin(t - i - 1; m0, p0)], i from 0 to min(k, t).
    vector[2 * (t + 1)] terms = rep_vector(negative_infinity(), 2 * (t + 1));
    for (i in 0:t) {
      if (i > k) break;
      real b1 = binomial_log_mass(i, k, lp1, lq1);
      if (t - i <= m0) terms[2 * i + 1] = b1 + lqh
                                          + binomial_log_mass(t - i, m0, lp0, lq0);
      if (t - i - 1 >= 0 && t - i - 1 <= m0)
        terms[2 * i + 2] = b1 + lph + binomial_log_mass(t - i - 1, m0, lp0, lq0);
    }
    return log_sum_exp(terms);
  }
}

// sum m x (A - x) over points of patients `m` and probabilities `x`, with
// A = sum m x: on whole counts, the sum of x_a x_b over ordered pairs of
// distinct patients. A - x of the one point holding more than half of A
// with m >= 1 is formed from the other points, so that two nearly equal
// numbers are never subtracted.
real pair_sum(vector m, vector x, real A) {
  real out = 0;
  for (i in 1:num_elements(x)) {
    real gap = A - x[i];
    if (m[i] >= 1 && 2 * x[i] > A) {
      gap = (m[i] - 1) * x[i];
      for (j in 1:num_elements(x)) if (j != i) gap += m[j] * x[j];
    }
    out += m[i] * x[i] * gap;
  }
  return out;
}

// The moment likelihood of a row: T at the moments of the row's points,
// read over the points of positive weight; `m` are the patients per point,
// n times its weight (the counts of a stratified row). Equal risks give the
// plain binomial at that risk, the same law. The mean's whole part k, its
// fraction h and the slack g = V - h (1 - h) are formed with each point on
// its smaller tail: A sums m p over points with p <= 1 / 2, B sums m (1 - p)
// over the others and M their patients, so the mean is M + (A - B). When A
// and B are at most one and M - k is 0 or 1, g is a sum of nonnegative
// terms: the pair sums of both sides and 2 B (1 - A), or 2 A (1 - B) when
// M - k is 1. Otherwise V > 1 / 2 or the row has no whole counts, and
// g = V - h (1 - h). The law is then built on the tail of the smaller mean.
real integrated_binomial_moments_lpmf(int r, int n, vector eta, int link_code,
                                      vector log_w, vector m_all) {
  int N = 0;
  for (i in 1:num_elements(eta)) if (log_w[i] > negative_infinity()) N += 1;
  vector[N] log_p;
  vector[N] log_q;
  vector[N] lw;
  vector[N] m;
  vector[N] xs = rep_vector(0, N);
  vector[N] yb = rep_vector(0, N);
  real lmp;
  real lmq;
  real A = 0;
  real B = 0;
  real M = 0;
  real k;
  real e;
  real h;
  real hb;
  real g;
  real d0;
  int j = 0;
  for (i in 1:num_elements(eta)) {
    if (log_w[i] > negative_infinity()) {
      j += 1;
      log_p[j] = log_event_prob_binary(eta[i], link_code);
      log_q[j] = log_nonevent_prob_binary(eta[i], link_code);
      lw[j] = log_w[i];
      m[j] = m_all[i];
    }
  }
  if (max(log_p) == min(log_p) && max(log_q) == min(log_q)) {
    real lp = lgamma(n + 1.0) - lgamma(r + 1.0) - lgamma(n - r + 1.0);
    if (r > 0) lp += r * log_sum_exp(log_p + lw);
    if (r < n) lp += (n - r) * log_sum_exp(log_q + lw);
    return lp;
  }
  lmp = log_sum_exp(log_p + lw);
  lmq = log_sum_exp(log_q + lw);
  for (i in 1:N) {
    if (log_p[i] <= log_q[i]) {
      xs[i] = exp(log_p[i]);
      A += m[i] * xs[i];
    } else {
      yb[i] = exp(log_q[i]);
      B += m[i] * yb[i];
      M += m[i];
    }
  }
  // M + (A - B) rounds up to a whole number when B is below its rounding,
  // and floor() then takes one too many: k is moved so that the fraction
  // h = M - k + (A - B) of the mean lies in [0, 1).
  k = floor(M + (A - B));
  if (M - k + (A - B) < 0) k -= 1;
  else if ((1 - (M - k)) - (A - B) <= 0) k += 1;
  e = M - k;
  h = e + (A - B);
  hb = (1 - e) - (A - B);
  if (A <= 1 && B <= 1 && (e == 0 || e == 1)) {
    g = pair_sum(m, xs, A) + pair_sum(m, yb, B)
        + (e == 0 ? 2 * B * (1 - A) : 2 * A * (1 - B));
  } else {
    g = dot_product(m, exp(log_p + log_q)) - h * hb;
  }
  if (lmp > lmq) {
    // On the non-events, read at n - r.
    d0 = n * dot_product(exp(lw), square(exp(log_q) - exp(lmq)));
    if (h > 0) return three_piece_lpmf(n - r | n, lmq, lmp, d0, g, n - k - 1, hb, h);
    // A whole mean: h = 0 of the events is 0 of the non-events, which
    // falls as the events' mean rises.
    return three_piece_lpmf(n - r | n, lmq, lmp, d0, g, n - k, -h, 1 + h);
  }
  d0 = n * dot_product(exp(lw), square(exp(log_p) - exp(lmp)));
  return three_piece_lpmf(r | n, lmp, lmq, d0, g, k, h, hb);
}
