// Weighted forms of the population averages in survival_functions.stan:
// each point i of a population carries a log weight log_w[i], the weights
// summing to one. With equal weights they are the unweighted functions up to
// rounding, which is why the programs call those whenever a population's
// weights are equal. Overloads only: nothing in survival_functions.stan
// changes.

// Standardized survival sum_i w_i S(t | eta_i).
real mean_surv(int dist, real t, vector eta, vector log_w, real aux, real aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  for (i in 1:n) log_s[i] = log_surv_scalar(dist, t, eta[i], aux, aux2);
  return exp(log_sum_exp(log_w + log_s));
}

// Its logarithm, finite where the survival underflows.
real log_mean_surv(int dist, real t, vector eta, vector log_w, real aux,
                   real aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  for (i in 1:n) log_s[i] = log_surv_scalar(dist, t, eta[i], aux, aux2);
  return log_wmean_prob(log_s, log_w);
}

// Standardized log hazard, log sum_i w_i f(t | eta_i) - log sum_i w_i S(t |
// eta_i), with every log survival taken relative to the largest, as in the
// unweighted form.
real log_mean_haz(int dist, real t, vector eta, vector log_w, real aux,
                  real aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  vector[n] log_num;
  real max_log_s;
  for (i in 1:n) {
    log_s[i] = log_surv_scalar(dist, t, eta[i], aux, aux2);
  }
  max_log_s = max(log_s);
  if (is_inf(max_log_s)) {
    int best = 1;
    for (i in 2:n) {
      if ((dist <= 3 && eta[i] < eta[best])
          || (dist >= 4 && eta[i] > eta[best])) best = i;
    }
    return log_haz_full(dist, t, eta[best], aux, aux2);
  }
  for (i in 1:n) {
    log_s[i] -= max_log_s;
    log_num[i] = log_haz_full(dist, t, eta[i], aux, aux2) + log_s[i];
    if (is_nan(log_num[i]))
      log_num[i] = log_density_scalar(dist, t, eta[i], aux, aux2)
                   - max_log_s;
  }
  return log_sum_exp(log_w + log_num) - log_sum_exp(log_w + log_s);
}

// Restricted mean survival time of the weighted standardized survival.
real rmst_param(int dist, vector grid, vector eta, vector log_w, real aux,
                real aux2) {
  int g = num_elements(grid);
  vector[g] sbar;
  real area = 0;
  for (p in 1:g) sbar[p] = mean_surv(dist, grid[p], eta, log_w, aux, aux2);
  for (p in 2:g) area += 0.5 * (grid[p] - grid[p - 1]) * (sbar[p] + sbar[p - 1]);
  return area;
}

// Shape regression: the same weighted averages with a shape (and second
// shape) per point, aux[i] and aux2[i] those of point i.

// The log cumulative hazard that orders survivals deep in the tail: exactly
// for dist 1 to 5 and the log-logistic, and for the lognormal, gamma and
// generalized gamma by the leading terms of -log S in the upper tail, which
// order points whose survivals have all underflowed.
real log_cumhaz_tail(int dist, real t, real eta, real aux, real aux2) {
  real lt = log(t);
  real lx;
  real k;
  if (dist == 1) return lt + eta;
  if (dist == 2) return aux * lt + eta;
  if (dist == 3) return eta - log(aux) + aux * t + log1m_exp(-aux * t);
  if (dist == 4) return lt - eta;
  if (dist == 5) return aux * (lt - eta);
  if (dist == 6) {
    real z = (lt - eta) / aux;
    return log(square(z) / 2 + log(z) + log(2 * pi()) / 2);
  }
  if (dist == 7) return log(log1p_exp(aux * (lt - eta)));
  if (dist == 8) {
    lx = lt - eta;
    k = aux;
  } else {
    lx = log(aux2) + (lt - eta) / (aux * sqrt(aux2));
    k = aux2;
  }
  return lx + log1p((lgamma(k) - (k - 1) * lx) * exp(-lx));
}

// Log of the standardized survival sum_i w_i S(t | eta_i, aux_i, aux2_i),
// finite where the survival underflows.
real log_mean_surv(int dist, real t, vector eta, vector log_w, vector aux,
                   vector aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  for (i in 1:n) log_s[i] = log_surv_scalar(dist, t, eta[i], aux[i], aux2[i]);
  return log_wmean_prob(log_s, log_w);
}

// The standardized survival itself.
real mean_surv(int dist, real t, vector eta, vector log_w, vector aux,
               vector aux2) {
  return exp(log_mean_surv(dist, t, eta, log_w, aux, aux2));
}

// Standardized log hazard, the weighted E[h S] / E[S], with every log
// survival taken relative to the largest. Where every survival underflows,
// the points no longer order by their linear predictors alone: the hazard
// of the point whose survival vanishes last, the smallest cumulative
// hazard (log_cumhaz_tail()), is returned.
real log_mean_haz(int dist, real t, vector eta, vector log_w, vector aux,
                  vector aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  vector[n] log_num;
  real max_log_s;
  for (i in 1:n) log_s[i] = log_surv_scalar(dist, t, eta[i], aux[i], aux2[i]);
  max_log_s = max(log_s);
  if (is_inf(max_log_s)) {
    int best = 1;
    real key_best = log_cumhaz_tail(dist, t, eta[1], aux[1], aux2[1]);
    for (i in 2:n) {
      real key = log_cumhaz_tail(dist, t, eta[i], aux[i], aux2[i]);
      if (key < key_best) {
        best = i;
        key_best = key;
      }
    }
    return log_haz_full(dist, t, eta[best], aux[best], aux2[best]);
  }
  for (i in 1:n) {
    log_s[i] -= max_log_s;
    log_num[i] = log_haz_full(dist, t, eta[i], aux[i], aux2[i]) + log_s[i];
    if (is_nan(log_num[i]))
      log_num[i] = log_density_scalar(dist, t, eta[i], aux[i], aux2[i])
                   - max_log_s;
  }
  return log_sum_exp(log_w + log_num) - log_sum_exp(log_s + log_w);
}

// Restricted mean survival time of the weighted standardized survival.
real rmst_param(int dist, vector grid, vector eta, vector log_w, vector aux,
                vector aux2) {
  int g = num_elements(grid);
  vector[g] sbar;
  real area = 0;
  for (p in 1:g) sbar[p] = mean_surv(dist, grid[p], eta, log_w, aux, aux2);
  for (p in 2:g) area += 0.5 * (grid[p] - grid[p - 1]) * (sbar[p] + sbar[p - 1]);
  return area;
}

// The shapes of every row of Z: shape * exp(Z * b).
vector regressed_shape(real shape, matrix Z, vector b) {
  return shape * exp(Z * b);
}
