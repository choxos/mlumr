  // Target populations of the generated quantities. A population is the
  // patients with `pop_ipd == p`, equally weighted, or the AgD rows with
  // `pop_agd == p`, weighted as the family weights its rows; not both.
  // 0 = in none.
  int<lower=1> n_pop;
  array[n_ipd] int<lower=0,upper=n_pop> pop_ipd;
  array[n_agd_rows] int<lower=0,upper=n_pop> pop_agd;

  // Marginal effects to report: intercept `effect_mu` against intercept
  // `effect_ref` in population `effect_pop`.
  int<lower=0> n_effect;
  array[n_effect] int<lower=1,upper=n_mu> effect_mu;
  array[n_effect] int<lower=1,upper=n_mu> effect_ref;
  array[n_effect] int<lower=1,upper=n_pop> effect_pop;

  // Effect modification to report: the slopes of group `delta_slope` minus
  // those of group `delta_ref`.
  int<lower=0> n_delta;
  array[n_delta] int<lower=1,upper=n_slope> delta_slope;
  array[n_delta] int<lower=1,upper=n_slope> delta_ref;
