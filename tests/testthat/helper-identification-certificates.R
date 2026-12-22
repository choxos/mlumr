# Data of three treatments for the tests of the slope verdict certificates:
# patients of A (S1) and B (S2) with covariates x and z, and aggregate rows
# of C given by their declared means and SDs (`rows`, one study column).
.ic_data <- function(family = "binomial", rows, integrate = TRUE,
                     n_int = 32L, seed = 2026, ipd_x = NULL) {
  set.seed(seed)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = ipd_x %||% stats::rnorm(2L * n),
                    z = stats::rnorm(2L * n), E = 1)
  ipd$y <- switch(family, binomial = stats::rbinom(2L * n, 1L, 0.5),
                  poisson = stats::rpois(2L * n, 2),
                  normal = stats::rnorm(2L * n))
  agd <- data.frame(trt = "C", study = rows$study, x_mean = rows$x_mean,
                    x_sd = rows$x_sd, z_mean = rows$z_mean, z_sd = rows$z_sd,
                    n = 100L, r = 40L, E = 100, m = 0.4, se = 0.1)
  covs <- c("x", "z")
  ipd_set <- if (family == "poisson") {
    set_ipd(ipd, "trt", "y", covs, family = "poisson", study = "study",
            exposure = "E")
  } else {
    set_ipd(ipd, "trt", "y", covs, family = family, study = "study")
  }
  means <- c("x_mean", "z_mean")
  sds <- c("x_sd", "z_sd")
  agd_set <- if (family == "binomial") {
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r", cov_means = means,
            cov_sds = sds, study = "study")
  } else if (family == "poisson") {
    set_agd(agd, "trt", family = "poisson", outcome_n = "n",
            outcome_r = "r", outcome_E = "E", cov_means = means,
            cov_sds = sds, study = "study")
  } else {
    set_agd(agd, "trt", family = "normal", outcome_n = "n",
            outcome_mean = "m", outcome_se = "se", cov_means = means,
            cov_sds = sds, study = "study")
  }
  dat <- combine_data(ipd_set, agd_set)
  if (!integrate) return(dat)
  suppressWarnings(suppressMessages(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
  )))
}

# C's verdicts by covariate, with their reasons.
.ic_c <- function(dat, intercepts = "treatment", link = NULL,
                  model = "relaxed") {
  lay <- .layout_skeleton(dat, model = model, intercepts = intercepts)
  tab <- .identification_table(dat, lay, link)
  rows <- tab$label %in% "C"
  list(identified = stats::setNames(tab$identified[rows],
                                    tab$covariate[rows]),
       reason = stats::setNames(tab$reason[rows], tab$covariate[rows]),
       table = tab, layout = lay)
}
