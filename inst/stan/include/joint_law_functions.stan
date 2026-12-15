// The joint law of two subgroup tables of one cohort
// (set_agd(subgroup_method = "joint")); R mirror `.joint_log_law()`.
//
// A cohort of N patients reports a and b patients in the designated level of
// each of two binary splits, and R, r_a and r_b events overall and in those
// levels. Its four cells (11, 10, 01, 00: first split, second split) have the
// probabilities pi under the declared covariate distribution and the risks
// u, the mean of the inverse link over each cell's equal-weight points. The
// law of the event margins given the patient margins is
//
//   P(r | h) = Z(pi u, r) Z(pi (1 - u), h - r) / Z(pi, h),
//
// Z(w, (t, a, b)) = sum_j prod_c w_c^x_c / x_c! over the cell counts
// x = (j, a - j, b - j, t - a - b + j) with those margins. The multinomial
// coefficients the margins fix are left out, as in the R mirror. A cell of
// probability zero (`cell_in` 0) holds no patients: the summands that give it
// a positive count are left out, and its risk is never read.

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

// log P(r | h) of one cohort, from the linear predictors of each cell's
// points. `C` and `base` hold the event summands at rows `pos[1]` to
// `pos[1] + len[1] - 1` and the non-event summands at `pos[2]` on; `den` is
// log Z(pi, h). Under the complementary log-log link a predictor beyond the
// log of the largest double has event probability one, written so, so that
// no derivative is formed at an infinite rate.
real joint_law(array[] vector eta_cell, data array[] int cell_in, data int link,
               data matrix C, data vector base, data array[] int pos,
               data array[] int len, data real den) {
  vector[4] le = rep_vector(0, 4);
  vector[4] lf = rep_vector(0, 4);
  for (c in 1:4) {
    if (cell_in[c]) {
      int m = num_elements(eta_cell[c]);
      vector[m] e;
      vector[m] f;
      for (i in 1:m) {
        if (link == 3 && eta_cell[c][i] > 709.782712893384) {
          e[i] = 0;
          f[i] = negative_infinity();
        } else {
          e[i] = log_event_prob_binary(eta_cell[c][i], link);
          f[i] = log_nonevent_prob_binary(eta_cell[c][i], link);
        }
      }
      le[c] = joint_alive_lse(e) - log(m);
      lf[c] = joint_alive_lse(f) - log(m);
    }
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
  vector[4] lp = rep_vector(negative_infinity(), 4);
  for (c in 1:4) {
    if (q[c] > 0) {
      lp[c] = log(q[c]) + (event ? log_mean_event_binary(eta_cell[c], link)
                                 : log_mean_nonevent_binary(eta_cell[c], link));
    }
  }
  return log_sum_exp(lp);
}
