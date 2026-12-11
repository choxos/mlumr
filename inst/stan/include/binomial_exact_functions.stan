// The exact likelihood of a binary aggregate row given as strata
// (`agd_likelihood = "binomial_exact"`, code 6): the Poisson binomial of the
// row's whole counts per point. It is a grouped log-scale convolution over
// the strata, truncated at t = min(r, n - r) by swapping the event and
// non-event log probabilities (1 - p is never formed). Only the states
// reachable from both ends are kept, strata at an endpoint are taken out
// first, and strata of count 0 (padding) are skipped. The R reference is
// exact_row() in tests/parity/count-row-reference.R.

// Size of the flat table of log binomial coefficients of the stratified
// rows: c + 1 values for each point of count c.
int lchoose_size(int n_rows, array[] int row_weighted, array[,] int c_all) {
  int out = 0;
  for (k in 1:n_rows) {
    if (row_weighted[k]) out += sum(c_all[k]) + size(c_all[k]);
  }
  return out;
}

// Start of each point's coefficients in the flat table (0 where unused).
array[,] int lchoose_start(int n_rows, int n_int, array[] int row_weighted,
                           array[,] int c_all) {
  array[n_rows, n_int] int out = rep_array(0, n_rows, n_int);
  int pos = 0;
  for (k in 1:n_rows) {
    if (row_weighted[k]) {
      for (i in 1:n_int) {
        out[k, i] = pos;
        pos += c_all[k, i] + 1;
      }
    }
  }
  return out;
}

// The flat table: lchoose(c, i) at start + i + 1 for i in 0..c.
vector lchoose_table(int size_out, int n_rows, array[] int row_weighted,
                     array[,] int c_all) {
  vector[size_out] out;
  int pos = 0;
  for (k in 1:n_rows) {
    if (row_weighted[k]) {
      for (i in 1:size(c_all[k])) {
        int c = c_all[k, i];
        for (s in 0:c) out[pos + s + 1] = lchoose(c, s);
        pos += c + 1;
      }
    }
  }
  return out;
}

// log P(R = r) of a row whose patients are c[i] at each point i.
real integrated_binomial_exact_lpmf(int r, vector eta, int link_code,
                                    data array[] int c, data vector lch,
                                    data array[] int start) {
  int J = num_elements(eta);
  int n = sum(c);
  int swap = 2 * r > n;
  int t = swap ? n - r : r;
  array[J] int live;
  int n_live = 0;
  int total = 0;
  real lp_dead = 0;
  if (r < 0 || r > n) return negative_infinity();
  for (i in 1:J) {
    live[i] = 0;
    if (c[i] > 0) {
      real a = log_event_prob_binary(eta[i], link_code);
      real b = log_nonevent_prob_binary(eta[i], link_code);
      real lp = swap ? b : a;
      real lq = swap ? a : b;
      if (lq == negative_infinity()) {
        t -= c[i];
      } else if (lp > negative_infinity()) {
        live[i] = 1;
        n_live += 1;
        total += c[i];
      }
    }
  }
  if (t < 0 || t > total) return negative_infinity();
  {
    array[n_live] int idx;
    vector[n_live] lp;
    vector[n_live] lq;
    array[n_live] int cc;
    array[n_live] int after;
    int j = 0;
    for (i in 1:J) {
      if (live[i]) {
        real a = log_event_prob_binary(eta[i], link_code);
        real b = log_nonevent_prob_binary(eta[i], link_code);
        j += 1;
        idx[j] = i;
        lp[j] = swap ? b : a;
        lq[j] = swap ? a : b;
        cc[j] = c[i];
      }
    }
    if (n_live == 0) return t == 0 ? 0.0 : negative_infinity();
    if (t == 0) return dot_product(to_vector(cc), lq);
    after[n_live] = 0;
    for (m in 1:(n_live - 1)) after[n_live - m] = after[n_live - m + 1]
                                                + cc[n_live - m + 1];
    {
      vector[t + 1] acc = rep_vector(negative_infinity(), t + 1);
      int cum = cc[1];
      for (s in max(0, t - after[1]):min(t, cc[1]))
        acc[s + 1] = lch[start[idx[1]] + s + 1] + s * lp[1]
                     + (cc[1] - s) * lq[1];
      for (m in 2:n_live) {
        vector[t + 1] fresh = rep_vector(negative_infinity(), t + 1);
        int lo = m == n_live ? t : max(0, t - after[m]);
        int hi = m == n_live ? t : min(t, cum + cc[m]);
        for (s in lo:hi) {
          int i_lo = max(0, s - cum);
          int i_hi = min(cc[m], s);
          vector[i_hi - i_lo + 1] terms;
          for (i in i_lo:i_hi)
            terms[i - i_lo + 1] = acc[s - i + 1] + lch[start[idx[m]] + i + 1]
                                  + i * lp[m] + (cc[m] - i) * lq[m];
          fresh[s + 1] = log_sum_exp(terms);
        }
        acc = fresh;
        cum += cc[m];
      }
      return acc[t + 1];
    }
  }
}
