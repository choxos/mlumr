  // The log prior density by component, at the end of the generated
  // quantities: the first `n_layout_prior` elements of `lprior_parts` are the
  // intercepts (or mu_0), then with hierarchical intercepts the treatment
  // differences and the between-study SD, then the slopes. Each is the sum of
  // the model block's terms with the same arguments. The standard normal
  // innovations of a noncentered layer are not included: the prior of that
  // layer is the prior of its scale. R names the elements (.lprior_tags()).
  {
    int k = 1;
    lprior_parts[1] = 0;
    if (hierarchical) {
      lprior_parts[1] = log_prior_scalar(mu_0[1], prior_intercept_mean,
                                         prior_intercept_sd,
                                         prior_intercept_dist,
                                         prior_intercept_df);
      if (n_trt > 1) {
        k += 1;
        lprior_parts[k] = log_prior_vector(d_trt,
                                           rep_vector(prior_trt_mean, n_trt - 1),
                                           rep_vector(prior_trt_sd, n_trt - 1),
                                           prior_trt_dist, prior_trt_df);
      }
      k += 1;
      lprior_parts[k] = log_prior_sigma(tau[1], prior_het_location,
                                        prior_het_scale, prior_het_dist,
                                        prior_het_df);
    } else {
      for (a in 1:n_mu)
        lprior_parts[1] += log_prior_scalar(mu[a], prior_intercept_mean,
                                            prior_intercept_sd,
                                            prior_intercept_dist,
                                            prior_intercept_df);
    }
    if (n_cov > 0) {
      k += 1;
      lprior_parts[k] = 0;
      for (s in 1:n_slope) {
        array[n_own[s]] int own = own_cov[s, 1:n_own[s]];
        lprior_parts[k] += log_prior_vector(beta[s][own],
                                            prior_slope_mean[s][own],
                                            prior_slope_sd[s][own],
                                            prior_slope_dist[s],
                                            prior_slope_df[s]);
      }
    }
  }
