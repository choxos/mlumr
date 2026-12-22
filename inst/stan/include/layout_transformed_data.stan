  // A fused GLM takes one slope vector, so it serves the IPD likelihood
  // whenever every patient is in the same slope group (0 otherwise). When
  // every patient also has the same intercept, `ipd_mu` is that intercept
  // and the GLM takes it as a scalar (0 otherwise).
  int ipd_slope = n_ipd > 0 ? slope_of_mu[mu_ipd[1]] : 0;
  int ipd_mu = n_ipd > 0 ? mu_ipd[1] : 0;
  // The prior components every program has (layout_prior_parts.stan).
  int n_layout_prior = 1 + (hierarchical ? 1 + (n_trt > 1) : 0) + (n_cov > 0);
  // Position of each group's slope for each covariate in the coefficient
  // vector, and the covariates whose parameter each group is the first to
  // use (it carries that parameter's prior).
  array[n_slope, n_cov] int coef_of_slope;
  array[n_slope] int n_own = rep_array(0, n_slope);
  array[n_slope, n_cov] int own_cov = rep_array(0, n_slope, n_cov);
  // Where each group's slopes start when they are consecutive in the
  // coefficient vector, as they are for every block map (0 otherwise).
  array[n_slope] int slope_start = rep_array(0, n_slope);
  // Patients and AgD rows listed by population, for the generated quantities.
  array[n_pop] int n_ipd_pop = rep_array(0, n_pop);
  array[n_pop] int n_agd_pop = rep_array(0, n_pop);
  array[n_pop, n_ipd] int ipd_of_pop = rep_array(0, n_pop, n_ipd);
  // A program may list further AgD members after its rows in `pop_agd` (the
  // binary program's joint cohorts), so the AgD members are `size(pop_agd)`.
  array[n_pop, size(pop_agd)] int agd_of_pop = rep_array(0, n_pop,
                                                         size(pop_agd));

  if (nB != n_mu + n_slope_par)
    reject("nB must equal n_mu + n_slope_par.");
  {
    array[n_slope_par] int used = rep_array(0, n_slope_par);
    for (s in 1:n_slope) {
      for (c in 1:n_cov) {
        coef_of_slope[s, c] = n_mu + slope_map[s, c];
        if (used[slope_map[s, c]] == 0) {
          used[slope_map[s, c]] = 1;
          n_own[s] += 1;
          own_cov[s, n_own[s]] = c;
        }
      }
    }
    if (sum(used) != n_slope_par)
      reject("Every slope parameter must be used by a slope group.");
    for (s in 1:n_slope) {
      slope_start[s] = n_cov > 0 ? coef_of_slope[s, 1] : 0;
      for (c in 2:n_cov) {
        if (coef_of_slope[s, c] != coef_of_slope[s, 1] + c - 1)
          slope_start[s] = 0;
      }
    }
  }
  // Hierarchical intercepts are left out of the rotation, so that their
  // prior applies to them as they are.
  if (hierarchical && qr) {
    for (i in 1:nB) {
      for (j in 1:n_mu) {
        if (R_inv[i, j] != (i == j) || R_inv[j, i] != (i == j))
          reject("With hierarchical intercepts the intercept block of R_inv ",
                 "must be the identity: the intercepts are not rotated.");
      }
    }
  }
  for (i in 1:n_ipd) {
    if (slope_of_mu[mu_ipd[i]] != ipd_slope) ipd_slope = 0;
    if (mu_ipd[i] != ipd_mu) ipd_mu = 0;
    if (pop_ipd[i] > 0) {
      n_ipd_pop[pop_ipd[i]] += 1;
      ipd_of_pop[pop_ipd[i], n_ipd_pop[pop_ipd[i]]] = i;
    }
  }
  for (k in 1:size(pop_agd)) {
    if (pop_agd[k] > 0) {
      n_agd_pop[pop_agd[k]] += 1;
      agd_of_pop[pop_agd[k], n_agd_pop[pop_agd[k]]] = k;
    }
  }
  for (p in 1:n_pop) {
    if ((n_ipd_pop[p] > 0) == (n_agd_pop[p] > 0))
      reject("Population ", p, " must hold patients or AgD rows, and not both.");
  }
