  // The covariate points of each population, stacked: population p holds
  // rows `pt_start[p]` to `pt_start[p] + n_pt[p] - 1` of `X_pt`, each with a
  // log weight in `log_w_pt`, the weights of a population summing to one.
  // Patients are weighted equally. An aggregate arm k is weighted by
  // `agd_row_weight[k]`, spread evenly over its integration points, which
  // are stacked arm by arm in the order of the arms. `equal_w_pop[p]` is 1
  // when every point of p has the same weight; the generated quantities then
  // average with the unweighted functions, as a two-treatment fit always has.
  // Included in transformed data after layout_transformed_data.stan.
  int n_pt_all = sum(n_ipd_pop) + n_int * sum(n_agd_pop);
  matrix[n_pt_all, n_cov] X_pt;
  vector[n_pt_all] log_w_pt;
  array[n_pop] int pt_start;
  array[n_pop] int n_pt;
  array[n_pop] int equal_w_pop = rep_array(1, n_pop);
  {
    int pos = 1;
    for (p in 1:n_pop) {
      pt_start[p] = pos;
      if (n_ipd_pop[p] > 0) {
        n_pt[p] = n_ipd_pop[p];
        for (r in 1:n_ipd_pop[p]) {
          X_pt[pos] = X_ipd[ipd_of_pop[p, r]];
          log_w_pt[pos] = -log(n_ipd_pop[p]);
          pos += 1;
        }
      } else {
        real total = 0;
        n_pt[p] = n_agd_pop[p] * n_int;
        for (r in 1:n_agd_pop[p]) {
          int k = agd_of_pop[p, r];
          if (!(agd_row_weight[k] > 0))
            reject("Every AgD row of a population needs a positive weight.");
          if (agd_row_weight[k] != agd_row_weight[agd_of_pop[p, 1]])
            equal_w_pop[p] = 0;
          total += agd_row_weight[k];
        }
        for (r in 1:n_agd_pop[p]) {
          int k = agd_of_pop[p, r];
          X_pt[pos:(pos + n_int - 1)] = X_int[k];
          log_w_pt[pos:(pos + n_int - 1)]
            = rep_vector(log(agd_row_weight[k]) - log(n_int) - log(total), n_int);
          pos += n_int;
        }
      }
    }
  }
