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
  return log_sum_exp(log_w + log_s);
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
