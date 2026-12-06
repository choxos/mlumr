  // A fused GLM takes one slope vector, so it serves the IPD likelihood
  // whenever every patient is in the same slope group (0 otherwise). When
  // every patient also has the same intercept, `ipd_mu` is that intercept
  // and the GLM takes it as a scalar (0 otherwise).
  int ipd_slope = n_ipd > 0 ? slope_of_mu[mu_ipd[1]] : 0;
  int ipd_mu = n_ipd > 0 ? mu_ipd[1] : 0;
  // Patients and AgD rows listed by population, for the generated quantities.
  array[n_pop] int n_ipd_pop = rep_array(0, n_pop);
  array[n_pop] int n_agd_pop = rep_array(0, n_pop);
  array[n_pop, n_ipd] int ipd_of_pop = rep_array(0, n_pop, n_ipd);
  array[n_pop, n_agd_rows] int agd_of_pop = rep_array(0, n_pop, n_agd_rows);

  if (nB != n_mu + n_slope * n_cov)
    reject("nB must equal n_mu + n_slope * n_cov.");
  for (i in 1:n_ipd) {
    if (slope_of_mu[mu_ipd[i]] != ipd_slope) ipd_slope = 0;
    if (mu_ipd[i] != ipd_mu) ipd_mu = 0;
    if (pop_ipd[i] > 0) {
      n_ipd_pop[pop_ipd[i]] += 1;
      ipd_of_pop[pop_ipd[i], n_ipd_pop[pop_ipd[i]]] = i;
    }
  }
  for (k in 1:n_agd_rows) {
    if (pop_agd[k] > 0) {
      n_agd_pop[pop_agd[k]] += 1;
      agd_of_pop[pop_agd[k], n_agd_pop[pop_agd[k]]] = k;
    }
  }
  for (p in 1:n_pop) {
    if ((n_ipd_pop[p] > 0) == (n_agd_pop[p] > 0))
      reject("Population ", p, " must hold patients or AgD rows, and not both.");
  }
