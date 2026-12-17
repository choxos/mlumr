// Ordered categorical outcomes: interval probabilities of the cumulative link
// model, the patient and aggregate row terms, log category masses and the
// anchored conditional Dirichlet prior of the cut point gaps.
//
// Model: P(Y > k | eta) = F(eta - c_k), k = 1, ..., C - 1, with c_1 = 0 and
// c_(k+1) = c_k + gap_k. A group of adjacent categories lies between the
// boundaries lo < hi (0 is an open lower end, C an open upper end); with
// x = eta - c_lo and d = c_hi - c_lo, summed from the gaps,
// P(group) = F(x) - F(x - d).
//
// Every probability is formed per point on the log scale by an expression
// whose value and derivatives keep their relative accuracy, and points are
// averaged on the log scale afterwards. Averaged tails are never subtracted.
// The functions avoid Stan's std_normal_lcdf(), whose reverse mode
// derivative is approximated separately from its value: the difference of two
// such log CDFs over a narrow interval can return a derivative of the wrong
// sign. Nothing that can overflow is put on the autodiff tape.
//
// link: 1 = logit, 2 = probit, 3 = complementary log-log.

// log(1 - exp(-exp(z))), the cloglog log exceedance. Below -37 it is z to
// double precision; above 6.7 exp(-exp(z)) is below the smallest double and
// the value is 0, returned before exp(z) can overflow.
real ordered_cloglog_log_exceed(real z) {
  if (z < -37) return z;
  if (z > 6.7) return 0;
  return log1m_exp(-exp(z));
}

// log((1 - Phi(t)) / phi(t)) for t >= 5: Laplace's continued fraction to
// depth 40, relative error below 3e-16 there.
real ordered_log_mills(real t) {
  real v = t;
  for (k in 1:40) v = t + (41 - k) / v;
  return -log(v);
}

// log Phi(z) through erfc(), whose derivative is exact, and the Mills ratio
// below -5.
real ordered_log_Phi(real z) {
  if (z > 0) return log1m(0.5 * erfc(z / sqrt2()));
  if (z > -5) return log(0.5 * erfc(-z / sqrt2()));
  return -0.5 * square(z) - 0.5 * log(2 * pi()) + ordered_log_mills(-z);
}

// log F(z): the probability above a boundary at distance z = eta - c.
real ordered_log_exceed(real z, int link) {
  if (link == 1) return -log1p_exp(-z);
  if (link == 2) return ordered_log_Phi(z);
  return ordered_cloglog_log_exceed(z);
}

// log(1 - F(z)): the probability at or below the boundary. The cloglog value
// -exp(z) is negative infinity, without an overflowing exponential on the
// tape, above 709.78, where exp() leaves the doubles (log of the largest
// double is 709.7827).
real ordered_log_below(real z, int link) {
  if (link == 1) return -log1p_exp(z);
  if (link == 2) return ordered_log_Phi(-z);
  if (z > 709.78) return negative_infinity();
  return -exp(z);
}

// log(F(x) - F(x - d)), d > 0, logit:
// log F(x) + log(1 - F(x - d)) + log(1 - exp(-d)).
real ordered_interval_lprob_logit(real x, real d) {
  return -log1p_exp(-x) - log1p_exp(x - d) + log1m_exp(-d);
}

// Probit. The interval is reflected so that its midpoint m is at most 0.
// Where d (1 + |m|) < 0.2 it is d phi(m) (1 + sum_n He_n(m) h^n / (n + 1)!),
// h = d / 2, n = 2, 4, ..., 10 (first omitted term below 2e-18). In the lower
// tail (upper end below -5) the ratio of the two CDFs is written through the
// Mills ratio, delta = -d m + log R(-x) - log R(-y). Elsewhere it is the
// difference of the two log CDFs.
real ordered_interval_lprob_probit(real x, real d) {
  real xr;
  real yr;
  if (x - 0.5 * d > 0) {
    xr = d - x;
    yr = -x;
  } else {
    xr = x;
    yr = x - d;
  }
  real m = 0.5 * (xr + yr);
  if (d * (1 + abs(m)) < 0.2) {
    real h = 0.5 * d;
    real he_prev = 1;
    real he = m;
    real s = 1;
    real fact = 1;
    real hn = 1;
    for (n in 1:9) {
      real he_next = m * he - n * he_prev;
      he_prev = he;
      he = he_next;
      hn *= h;
      fact *= n + 1;
      if (n % 2 == 1) s += he * hn * h / (fact * (n + 2));
    }
    return log(d) + std_normal_lpdf(m) + log(s);
  }
  real delta;
  if (xr < -5) {
    delta = -d * m + ordered_log_mills(-xr) - ordered_log_mills(-yr);
    return -0.5 * square(xr) - 0.5 * log(2 * pi()) + ordered_log_mills(-xr)
           + log1m_exp(-delta);
  }
  real lx = ordered_log_Phi(xr);
  delta = lx - ordered_log_Phi(yr);
  return lx + log1m_exp(-delta);
}

// Cloglog: -exp(x - d) + H(x + log(1 - exp(-d))), H the log exceedance.
real ordered_interval_lprob_cloglog(real x, real d) {
  real y = x - d;
  if (y > 709.78) return negative_infinity();
  return -exp(y) + ordered_cloglog_log_exceed(x + log1m_exp(-d));
}

real ordered_interval_lprob(real x, real d, int link) {
  if (link == 1) return ordered_interval_lprob_logit(x, d);
  if (link == 2) return ordered_interval_lprob_probit(x, d);
  return ordered_interval_lprob_cloglog(x, d);
}

// Log probability of the group between boundaries lo < hi at eta. `cut` has
// C - 1 elements (cut[1] = 0) and `gap` C - 2; the width of an interior
// group is the sum of its gaps, never a difference of cut points.
real ordered_group_lprob(real eta, int lo, int hi, vector cut, vector gap,
                         int link) {
  int n_cat = num_elements(cut) + 1;
  if (lo == 0 && hi == n_cat) return 0;
  if (lo == 0) return ordered_log_below(eta - cut[hi], link);
  if (hi == n_cat) return ordered_log_exceed(eta - cut[lo], link);
  return ordered_interval_lprob(eta - cut[lo], sum(gap[lo:(hi - 1)]), link);
}

// One patient in category y.
real ordered_patient_lpmf(int y, real eta, vector cut, vector gap, int link) {
  return ordered_group_lprob(eta, y - 1, y, cut, gap, link);
}

// log sum_i w_i P(group | eta_i) over the points of positive weight, with
// log_w the log weights normalized to sum to one (negative infinity for a
// point of weight 0, which is not evaluated).
real ordered_group_log_mean(vector eta, vector log_w, int lo, int hi,
                            vector cut, vector gap, int link) {
  int n_points = num_elements(eta);
  vector[n_points] terms;
  int k = 0;
  for (i in 1:n_points) {
    if (log_w[i] > negative_infinity()) {
      k += 1;
      terms[k] = log_w[i] + ordered_group_lprob(eta[i], lo, hi, cut, gap,
                                                link);
    }
  }
  if (k == 0) return negative_infinity();
  return log_sum_exp(head(terms, k));
}

// One aggregate row: the multinomial law, coefficient included, of its
// reported groups at the group probabilities averaged over its points.
// reported[j] = 1 where category j starts a group (reported[1] = 1); r[j] is
// that group's count and 0 where reported[j] = 0. A group with count 0 is
// not evaluated. log_w as in ordered_group_log_mean(), unnormalized.
real ordered_row_lpmf(array[] int r, array[] int reported, vector eta,
                      vector log_w, vector cut, vector gap, int link) {
  int n_cat = num_elements(cut) + 1;
  vector[num_elements(log_w)] lw = log_w - log_sum_exp(log_w);
  real lp = lgamma(sum(r) + 1.0);
  for (j in 1:n_cat) {
    if (reported[j] == 1 && r[j] > 0) {
      int e = j;
      while (e < n_cat && reported[e + 1] == 0) e += 1;
      lp += r[j] * ordered_group_log_mean(eta, lw, j - 1, e, cut, gap, link)
            - lgamma(r[j] + 1.0);
    }
  }
  return lp;
}

// Log category masses averaged over points: log sum_i w_i P(Y = j | eta_i).
vector ordered_log_category_mass(vector eta, vector log_w, vector cut,
                                 vector gap, int link) {
  int n_cat = num_elements(cut) + 1;
  vector[num_elements(log_w)] lw = log_w - log_sum_exp(log_w);
  vector[n_cat] out;
  for (j in 1:n_cat) {
    out[j] = ordered_group_log_mean(eta, lw, j - 1, j, cut, gap, link);
  }
  return out;
}

// log P(Y > k), k = 1, ..., C - 1, by reverse log sums of the masses.
vector ordered_log_exceed_from_mass(vector log_mass) {
  int n_cat = num_elements(log_mass);
  vector[n_cat - 1] out;
  out[n_cat - 1] = log_mass[n_cat];
  for (i in 1:(n_cat - 2)) {
    int k = n_cat - 1 - i;
    out[k] = log_sum_exp(log_mass[k + 1], out[k + 1]);
  }
  return out;
}

// log P(Y <= k), k = 1, ..., C - 1, by forward log sums of the masses.
vector ordered_log_below_from_mass(vector log_mass) {
  int n_cat = num_elements(log_mass);
  vector[n_cat - 1] out;
  out[1] = log_mass[1];
  for (k in 2:(n_cat - 1)) out[k] = log_sum_exp(out[k - 1], log_mass[k]);
  return out;
}

// The anchored conditional Dirichlet prior on the C - 2 gaps. At the anchor
// eta* = g(q*), q* = (C - 1) / C, categories 2 to C divided by q* are
// Dirichlet(1, ..., 1); their upper cumulative sums F(eta* - c_k) / q*,
// k = 2, ..., C - 1, are uniform order statistics, so the density on the gaps
// is (C - 2)! prod_k f(eta* - c_k) / q*. The positive constraint on the gaps
// adds its own Jacobian.
real ordered_dirichlet_gap_lpdf(vector gap, int link) {
  int n_gap = num_elements(gap);
  int n_cat = n_gap + 2;
  real q = (n_cat - 1.0) / n_cat;
  real eta_star;
  if (link == 1) eta_star = logit(q);
  else if (link == 2) eta_star = inv_Phi(q);
  else eta_star = log(-log1m(q));
  real lp = lgamma(n_cat - 1.0) - n_gap * log(q);
  real c = 0;
  for (k in 1:n_gap) {
    c += gap[k];
    real z = eta_star - c;
    if (link == 1) lp += -log1p_exp(-z) - log1p_exp(z);
    else if (link == 2) lp += std_normal_lpdf(z);
    else lp += z - exp(z);
  }
  return lp;
}
