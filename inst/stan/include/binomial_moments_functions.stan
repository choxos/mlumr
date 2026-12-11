// The two-moment count model of a binary aggregate row
// (`agd_likelihood = "binomial_moments"`, code 5). The row's count is read
// from the law T(n, mu, V): Binomial(k, p1) + Bernoulli(ph) +
// Binomial(n - k - 1, p0), with k = floor(mu), h = mu - k, u = mu / n,
// p_x = (1 - s) u + s x and s = sqrt((V0 - V) / (V0 - Vmin)), where
// V0 = n u (1 - u) and Vmin = h (1 - h). It has the mean mu and the variance
// V of the row's patients, whose risks are the points' probabilities under
// the points' weights. At or below the floor (V <= Vmin) the law is
// k + Bernoulli(h). The R reference is three_piece_masses() and
// moments_row() in tests/parity/count-row-reference.R. Weights are in logs
// and sum to one, so a weighted mean is log_sum_exp(x + log_w).

// log Binomial(i; m, p) at a whole i and a whole-valued real size m.
real binomial_log_mass(real i, real m, real log_p, real log_q) {
  real out = lgamma(m + 1) - lgamma(i + 1) - lgamma(m - i + 1);
  if (i > 0) out += i * log_p;
  if (i < m) out += (m - i) * log_q;
  return out;
}

// log P(R = r) under T(n, mu, V). `d0` is V0 - V and `abar` is n - mu, given
// without cancellation. Above n / 2 the law is built on the non-events and
// read at n - r.
real three_piece_lpmf(int r, int n, real mu_in, real V, real d0,
                      real abar_in) {
  int mirror = mu_in > n / 2.0;
  int t = mirror ? n - r : r;
  real mu = mirror ? abar_in : mu_in;
  real abar = mirror ? mu_in : abar_in;
  real lu;
  real l1u;
  real k;
  real h;
  real hb;
  real g;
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
  if (mu <= 0) return t == 0 ? 0.0 : negative_infinity();
  lu = log(mu) - log(n);
  l1u = log(abar) - log(n);
  k = floor(mu);
  h = mu - k;
  hb = (k + 1) - mu;
  if (n == 1) return t == 1 ? lu : l1u;
  if (d0 <= 0) return binomial_log_mass(t, n, lu, l1u);
  g = V - h * hb;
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
  lph = log_sum_exp(l1s + lu, ls + log(h));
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

// The moment likelihood of a row: T at the moments of the row's points,
// read over the points of positive weight. Equal risks give the plain
// binomial at that risk, the same law.
real integrated_binomial_moments_lpmf(int r, int n, vector eta, int link_code,
                                      vector log_w) {
  int N = 0;
  for (i in 1:num_elements(eta)) if (log_w[i] > negative_infinity()) N += 1;
  vector[N] log_p;
  vector[N] log_q;
  vector[N] lw;
  real log_u;
  real u;
  real V;
  real d0;
  int j = 0;
  for (i in 1:num_elements(eta)) {
    if (log_w[i] > negative_infinity()) {
      j += 1;
      log_p[j] = log_event_prob_binary(eta[i], link_code);
      log_q[j] = log_nonevent_prob_binary(eta[i], link_code);
      lw[j] = log_w[i];
    }
  }
  if (max(log_p) == min(log_p) && max(log_q) == min(log_q)) {
    real lp = lgamma(n + 1.0) - lgamma(r + 1.0) - lgamma(n - r + 1.0);
    if (r > 0) lp += r * log_sum_exp(log_p + lw);
    if (r < n) lp += (n - r) * log_sum_exp(log_q + lw);
    return lp;
  }
  log_u = log_sum_exp(log_p + lw);
  u = exp(log_u);
  V = n * dot_product(exp(lw), exp(log_p + log_q));
  d0 = n * dot_product(exp(lw), square(exp(log_p) - u));
  return three_piece_lpmf(r | n, n * u, V, d0, n * exp(log_sum_exp(log_q + lw)));
}
