// The joint law of two subgroup tables of one cohort
// (set_agd(subgroup_method = "joint")); R mirrors `.joint_log_law()` and, for
// a second table of more than two levels, `.levels_log_law()`.
//
// A cohort of N patients reports a patients in the designated level of a
// split of two levels and b_1, ..., b_L in the levels of a second split, and
// its events overall and in those levels. Its 2 L cells, listed by row (the
// designated level of the first split, then its rest, each over the L levels
// of the second), have the probabilities pi under the declared covariate
// distribution and the risks u, the mean of the inverse link over each
// cell's equal-weight points. The law of the event margins given the patient
// margins is
//
//   P(r | h) = Z(pi u, r) Z(pi (1 - u), h - r) / Z(pi, h),
//
// Z(w, h) = sum_x prod_c w_c^x_c / x_c! over the tables of cell counts x with
// those margins. At L = 2 (cells 11, 10, 01, 00) the tables are
// x = (j, a - j, b - j, t - a - b + j), one sum over j, whose counts are
// listed once in transformed data (`joint_part()`). With more levels they
// are too many to list and Z is the probability of a sum of independent
// binomial counts (`joint_levels_part()`). The multinomial coefficients the
// margins fix are left out, as in the R mirror. A cell of probability zero
// (`cell_in` 0) holds no patients: the summands that give it a positive
// count are left out, and its risk is never read.

// The counts of one summand of Z, whether it is kept.
int joint_term_kept(int j, int t, int a, int b, array[] int cell_in) {
  array[4] int x = {j, a - j, b - j, t - a - b + j};
  for (c in 1:4) {
    if (x[c] > 0 && cell_in[c] == 0) return 0;
  }
  return 1;
}

// The number of kept summands of Z for the margins (t, a, b).
int joint_n_terms(int t, int a, int b, array[] int cell_in) {
  int n = 0;
  for (j in max(0, a + b - t):min(a, b)) n += joint_term_kept(j, t, a, b, cell_in);
  return n;
}

// The kept summands' counts, one row each, in increasing order of j.
matrix joint_counts(int t, int a, int b, array[] int cell_in) {
  matrix[joint_n_terms(t, a, b, cell_in), 4] C;
  int i = 0;
  for (j in max(0, a + b - t):min(a, b)) {
    if (joint_term_kept(j, t, a, b, cell_in)) {
      i += 1;
      C[i] = [j, a - j, b - j, t - a - b + j];
    }
  }
  return C;
}

// The parameter-free part of each summand's log: sum_c x_c log w_c - log x_c!
// with w the cell probabilities (a cell left out has count zero, and its
// `log_pi` is not read).
vector joint_base(matrix C, vector log_pi, array[] int cell_in) {
  vector[rows(C)] b = rep_vector(0, rows(C));
  for (i in 1:rows(C)) {
    for (c in 1:4) {
      if (cell_in[c]) b[i] += C[i, c] * log_pi[c];
      b[i] -= lgamma(C[i, c] + 1);
    }
  }
  return b;
}

// log_sum_exp() that returns minus infinity, with no derivative, when every
// term is minus infinity.
real joint_alive_lse(vector x) {
  if (max(x) == negative_infinity()) return negative_infinity();
  return log_sum_exp(x);
}

// log Z for the summands `C` with parameter-free parts `base` and the log
// weights `l` of the cells: a count of zero contributes nothing whatever its
// weight, so a weight of zero (l = -inf) is read only where it is counted.
real joint_part(data matrix C, data vector base, vector l) {
  if (min(l) > negative_infinity()) return joint_alive_lse(base + C * l);
  {
    vector[rows(C)] v = base;
    for (i in 1:rows(C)) {
      for (c in 1:4) {
        if (C[i, c] > 0) v[i] += C[i, c] * l[c];
      }
    }
    return joint_alive_lse(v);
  }
}

// log Z of a 2 by L table of row 1 total `a` and column totals `b`, from the
// log weights `l1` and `l2` of its two rows (minus infinity for a weight of
// zero). For any tau,
//
//   Z = exp(-a tau) prod_j [(e^tau w_1j + w_2j)^b_j / b_j!] P(sum_j Y_j = a),
//   Y_j ~ Binomial(b_j, e^tau w_1j / (e^tau w_1j + w_2j)) independently.
//
// tau is set so that the mean of the sum is within one half of `a`. The
// probability of the sum is then of the order of one over its standard
// deviation, so the distributions are convolved on the probability scale
// without underflow of any state that matters, one inner product per state,
// over the states reachable from both ends. A column with a weight of zero
// puts its whole count in the other row. `lfact[n + 1]` is log n!.
real joint_levels_part(vector l1, vector l2, data array[] int b, data int a,
                       data vector lfact) {
  int L = size(b);
  array[L] int at = rep_array(0, L);
  int n = 0;
  int t = 0;
  int m = a;
  real out = 0;
  for (j in 1:L) {
    if (b[j] == 0) continue;
    if (l1[j] == negative_infinity() && l2[j] == negative_infinity())
      return negative_infinity();
    if (l2[j] == negative_infinity()) {
      m -= b[j];
      out += b[j] * l1[j] - lfact[b[j] + 1];
    } else if (l1[j] == negative_infinity()) {
      out += b[j] * l2[j] - lfact[b[j] + 1];
    } else {
      n += 1;
      at[n] = j;
      t += b[j];
    }
  }
  if (m < 0 || m > t) return negative_infinity();
  if (m == 0 || m == t) {
    for (i in 1:n)
      out += b[at[i]] * (m == 0 ? l2[at[i]] : l1[at[i]]) - lfact[b[at[i]] + 1];
    return out;
  }
  {
    int s = min(m, t - m);
    // Row 1 is the row with the smaller total.
    vector[n] x = m == s ? l1[at[1:n]] : l2[at[1:n]];
    vector[n] y = m == s ? l2[at[1:n]] : l1[at[1:n]];
    array[n] int c = b[at[1:n]];
    real tau;
    vector[n] lp;
    vector[n] lq;
    int before = 0;
    int lo = 0;
    int hi = 0;
    {
      vector[n] theta = x - y;
      real below = logit(s * 1.0 / t) - max(theta);
      real above = logit(s * 1.0 / t) - min(theta);
      tau = 0.5 * (below + above);
      // An ordinary bracket takes a few steps. One as wide as exp(eta) of
      // the complementary log-log link takes one step per factor of two, at
      // most the 1100 or so between the largest double and adjacent ones.
      for (it in 1:1100) {
        real gap = dot_product(to_vector(c), inv_logit(theta + tau)) - s;
        if (abs(gap) < 0.5) break;
        if (gap > 0) above = tau; else below = tau;
        tau = 0.5 * (below + above);
        // The ends are adjacent numbers.
        if (tau <= below || tau >= above) break;
      }
    }
    // c_i log(e^(x_i + tau) + e^(y_i)) from the larger term of each column,
    // with the multiples of tau counted apart: risks far apart give a large
    // tau, whose multiples cancel and would leave their rounding.
    {
      int over = 0;
      for (i in 1:n) {
        real d = x[i] - y[i] + tau;
        lp[i] = -log1p_exp(-d);
        lq[i] = -log1p_exp(d);
        if (d > 0) over += c[i];
        out += c[i] * (d > 0 ? x[i] - lp[i] : y[i] - lq[i]) - lfact[c[i] + 1];
      }
      if (over != s) out += (over - s) * tau;
    }
    // `state` holds P(Y_1 + ... + Y_i = lo), ..., P(... = hi).
    {
      vector[s + 1] state;
      state[1] = 1;
      for (i in 1:n) {
        int k_hi = min(c[i], s);
        vector[k_hi + 1] down;
        int new_lo = max(0, s - (t - before - c[i]));
        int new_hi = min(s, before + c[i]);
        vector[new_hi - new_lo + 1] fresh;
        {
          // The binomial probabilities of k = k_hi, ..., 0.
          vector[k_hi + 1] k = reverse(linspaced_vector(k_hi + 1, 0, k_hi));
          vector[k_hi + 1] choose;
          for (q in 1:(k_hi + 1))
            choose[q] = lfact[c[i] + 1] - lfact[k_hi - q + 2]
                        - lfact[c[i] - k_hi + q];
          down = exp(choose + k * lp[i] + (c[i] - k) * lq[i]);
        }
        for (v in new_lo:new_hi) {
          int k0 = max(0, v - hi);
          int k1 = min(k_hi, v - lo);
          int len = k1 - k0 + 1;
          fresh[v - new_lo + 1] = len > 0
            ? dot_product(segment(state, v - k1 - lo + 1, len),
                          segment(down, k_hi - k1 + 1, len))
            : 0;
        }
        lo = new_lo;
        hi = new_hi;
        before += c[i];
        state[1:(hi - lo + 1)] = fresh;
      }
      out += log(state[1]);
    }
  }
  return out;
}

// log Z of a cohort of more than two levels from the log weights `l` of its
// cells and its margins `h` = (total, row 1, levels 1 to L - 1).
real joint_levels_log_z(vector l, data array[] int h, data vector lfact) {
  int L = size(h) - 1;
  array[L] int b;
  b[1:(L - 1)] = h[3:(L + 1)];
  b[L] = h[1] - sum(h[3:(L + 1)]);
  if (h[2] < 0 || h[2] > h[1] || min(b) < 0) return negative_infinity();
  return joint_levels_part(l[1:L], l[(L + 1):(2 * L)], b, h[2], lfact);
}

// The log weight of each cell with none of its risk: its log probability,
// minus infinity for a cell of probability zero.
vector joint_cell_log(vector log_pi, array[] int cell_in) {
  vector[size(cell_in)] l;
  for (c in 1:size(cell_in)) l[c] = cell_in[c] ? log_pi[c] : negative_infinity();
  return l;
}

// log P(r | h) of one cohort, from the linear predictors of each cell's
// points. At L = 2, `C` and `base` hold the event summands at rows `pos[1]` to
// `pos[1] + len[1] - 1` and the non-event summands at `pos[2]` on; with more
// levels the sums are formed from the margins `h` and `r` and `log_pi`. `den`
// is log Z(pi, h).
real joint_law(array[] vector eta_cell, data array[] int cell_in, data int link,
               data matrix C, data vector base, data array[] int pos,
               data array[] int len, data real den, data vector log_pi,
               data array[] int h, data array[] int r, data vector lfact) {
  int K = size(eta_cell);
  vector[K] le = rep_vector(0, K);
  vector[K] lf = rep_vector(0, K);
  for (c in 1:K) {
    if (cell_in[c]) {
      int m = num_elements(eta_cell[c]);
      le[c] = joint_alive_lse(log_event_prob_binary_vec(eta_cell[c], link))
              - log(m);
      lf[c] = joint_alive_lse(log_nonevent_prob_binary_vec(eta_cell[c], link))
              - log(m);
    }
  }
  if (K > 4) {
    vector[K] l = joint_cell_log(log_pi, cell_in);
    array[size(h)] int rest;
    for (i in 1:size(h)) rest[i] = h[i] - r[i];
    return joint_levels_log_z(l + le, r, lfact)
           + joint_levels_log_z(l + lf, rest, lfact) - den;
  }
  return joint_part(block(C, pos[1], 1, len[1], 4), segment(base, pos[1], len[1]),
                    le)
         + joint_part(block(C, pos[2], 1, len[2], 4),
                      segment(base, pos[2], len[2]), lf)
         - den;
}

// The log mean event (or non-event) probability of a joint cohort's
// reported mixture of cells: the cells at the cohort's shares `q` (a cell of
// share zero left out), each the mean over its points.
real joint_log_mean(array[] vector eta_cell, data vector q, data int link,
                    data int event) {
  int K = size(eta_cell);
  vector[K] lp = rep_vector(negative_infinity(), K);
  for (c in 1:K) {
    if (q[c] > 0) {
      lp[c] = log(q[c]) + (event ? log_mean_event_binary(eta_cell[c], link)
                                 : log_mean_nonevent_binary(eta_cell[c], link));
    }
  }
  return log_sum_exp(lp);
}
