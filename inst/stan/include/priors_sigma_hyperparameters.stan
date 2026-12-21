// Prior hyperparameters for the residual SD (normal family only).
//
//   prior_sigma_dist:  0 = normal (half-normal via <lower=0>)
//                      1 = student_t (half-t)
//                      2 = exponential (rate = 1 / scale)
//                      3 = lognormal, 4 = student_t on the log (location and
//                          scale of the log)
//   prior_sigma_df:    used only when dist is 1 or 4; otherwise any positive
//                      placeholder.

real prior_sigma_location;
real<lower=0> prior_sigma_scale;
int<lower=0,upper=4> prior_sigma_dist;
real<lower=0> prior_sigma_df;
