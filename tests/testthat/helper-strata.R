# Aggregate rows given as strata: the fixtures of their tests.

.strata_sources <- function(age_sd = 0.1231) {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2))
  ipd$y <- stats::rbinom(80, 1, 0.4)
  agd <- data.frame(trt = "B", n = c(100, 50), r = c(30, 20),
                    male_prop = c(0.4, 0.5), age_mean = c(0.1, 0.2),
                    age_sd = c(age_sd, 0.3))
  list(
    ipd = set_ipd(ipd, "trt", "y", c("male", "age")),
    agd = set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                  cov_means = c("male_prop", "age_mean"),
                  cov_sds = c(NA, "age_sd"))
  )
}

# Row 1: 60 patients at (0, 0) and 40 at (1, 0.25), given in three strata.
.strata_table <- function() {
  data.frame(row = 1, male = c(0, 1, 0), age = c(0, 0.25, 0),
             count = c(30, 40, 30))
}

.strata_integrate <- function(dat, n_int = 100L) {
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    male = distr(qbern, prob = male_mean),
    age = distr(stats::qnorm, mean = age_mean, sd = age_sd)
  ))
}
