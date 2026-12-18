# Data for check_integration() and unnest_integration() on both shapes.

# Two-treatment data whose check is stored from the release before the
# second shape was taken (fixtures/check-integration-two-treatment.rds).
.cs_two <- function(construction = "ranked", n_int = 32L) {
  i <- seq_len(60)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1, 0), 10),
                    x1 = round(sin(1.3 * i), 3),
                    x2 = rep(c(0, 1, 1, 0, 0, 1, 0, 1, 1, 0), 6))
  agd <- data.frame(trt = "B", n = c(80, 60), r = c(30, 20),
                    x1_mean = c(0.2, -0.1), x1_sd = c(1, 0.8),
                    x2_mean = c(0.35, 0.5))
  dat <- combine_data(set_ipd(ipd, "trt", "y", c("x1", "x2")),
                      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                              cov_means = c("x1_mean", "x2_mean"),
                              cov_sds = c("x1_sd", NA)))
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE, construction = construction,
    x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

.cs_two_check <- function(dat) {
  suppressWarnings(check_integration(
    dat, verbose = FALSE, x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}
