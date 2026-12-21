// Shared prior log-density dispatchers for ML-UMR Stan models.
//
// These helpers branch on an integer distribution code so that Stan data
// dictates the prior family at runtime. Call with `target += ...`.
//
//   dist == 0 : normal
//   dist == 1 : student_t (with df)
//   dist == 2 : exponential (only supported by log_prior_sigma;
//               `scale` is interpreted as 1 / rate so that the user-facing
//               `prior_exponential(rate)` rescales correctly; see priors.R)
//   dist == 3 : lognormal (only supported by log_prior_sigma; `location`
//               and `scale` are those of the log)
//   dist == 4 : student_t on the log (only supported by log_prior_sigma)
//   dist == 5 : flat, an improper uniform (only supported by
//               log_prior_scalar and log_prior_vector)
//
// `df` is ignored unless dist is 1 or 4; pass any positive placeholder (the
// Stan data block constrains it to be > 0 regardless).

real log_prior_scalar(real x, real location, real scale, int dist, real df) {
  if (dist == 0) return normal_lpdf(x | location, scale);
  else if (dist == 1) return student_t_lpdf(x | df, location, scale);
  else if (dist == 5) return 0;
  else reject("Prior code ", dist, " is not one for an unbounded parameter.");
}

real log_prior_vector(vector x, vector location, vector scale, int dist, real df) {
  if (dist == 0) return normal_lpdf(x | location, scale);
  else if (dist == 1) return student_t_lpdf(x | df, location, scale);
  else if (dist == 5) return 0;
  else reject("Prior code ", dist, " is not one for an unbounded parameter.");
}

real log_prior_sigma(real sigma, real location, real scale, int dist, real df) {
  if (dist == 0) return normal_lpdf(sigma | location, scale);
  else if (dist == 1) return student_t_lpdf(sigma | df, location, scale);
  else if (dist == 2) return exponential_lpdf(sigma | inv(scale));
  else if (dist == 3) return lognormal_lpdf(sigma | location, scale);
  // The density of sigma itself, so with the derivative of the log.
  else return student_t_lpdf(log(sigma) | df, location, scale) - log(sigma);
}
