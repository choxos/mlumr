  // Baseline shape groups. The distribution's shapes (parametric aux and
  // aux2) belong to a group, and intercept a takes those of group
  // `aux_group_of_mu[a]`: one group for every intercept (aux_by = "none"),
  // one per study or one per treatment. For two treatments, groups
  // {1, 1} or {1, 2}. Included after layout_data.stan, which declares n_mu.
  int<lower=1> n_aux_group;
  array[n_mu] int<lower=1,upper=n_aux_group> aux_group_of_mu;
