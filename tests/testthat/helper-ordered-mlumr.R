# Ordered data of three treatments and mocked fits of them, for the tests of
# mlumr() on ordered outcomes.

.om_cats <- c("none", "mild", "moderate", "severe")

# Three treatments: patients of A (S1) and B (S4); aggregate rows of B (S2),
# C (S3, S5) and A (S6). S3 merges `mild` into `none`. `agd` replaces the
# aggregate counts, one row per study, NA for a merged category.
.om_data <- function(n_cat = 4L, agd = NULL, seed = 2026) {
  cats <- .om_cats[seq_len(n_cat)]
  set.seed(seed)
  ipd_df <- rbind(
    data.frame(trt = "A", study = "S1", x = stats::rnorm(60),
               y = sample(cats, 60, TRUE)),
    data.frame(trt = "B", study = "S4", x = stats::rnorm(50),
               y = sample(cats, 50, TRUE))
  )
  ipd <- set_ipd(ipd_df, "trt", "y", "x", family = "ordered",
                 study = "study", categories = cats)
  counts <- agd %||% matrix(c(20, 15, 11, 9, 25, NA, 14, 10, 15, 30, 9, 8,
                              10, 12, 7, 5), 4L)[, seq_len(n_cat),
                                                 drop = FALSE]
  cols <- paste0("c", seq_len(n_cat))
  agd_df <- data.frame(trt = c("B", "C", "C", "A")[seq_len(nrow(counts))],
                       study = c("S2", "S3", "S5", "S6")[seq_len(nrow(counts))],
                       x_mean = c(0.2, -0.1, 0, 0.1)[seq_len(nrow(counts))],
                       x_sd = 1)
  agd_df[cols] <- counts
  agd_set <- set_agd(agd_df, "trt", family = "ordered", outcome_r = cols,
                     categories = cats, cov_means = "x_mean",
                     cov_sds = "x_sd", study = "study")
  suppressWarnings(add_integration(
    combine_data(ipd, agd_set), n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
}

# A mocked fit and the Stan data it sent.
.om_fit <- function(dat, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressMessages(suppressWarnings(.several_fit(dat, ...)))
  list(fit = fit, stan_data = env$stan_data, model_name = env$model_name)
}

# Ordered data of three treatments with a categorical covariate of three
# levels (`reference`, `g2`, `g3`), entered as the indicators `g2` and `g3`
# and declared as one group `g` in add_integration(), ordered or nominal.
.om_group_frames <- function(seed = 2026) {
  set.seed(seed)
  patients <- function(trt, study, n, p) {
    lev <- sample(c("reference", "g2", "g3"), n, TRUE, p)
    data.frame(trt = trt, study = study, x = stats::rnorm(n),
               g2 = as.integer(lev == "g2"), g3 = as.integer(lev == "g3"),
               y = sample(.om_cats, n, TRUE))
  }
  list(
    ipd = rbind(patients("A", "S1", 60, c(0.4, 0.3, 0.3)),
                patients("B", "S4", 50, c(0.5, 0.3, 0.2))),
    agd = data.frame(trt = c("B", "C", "A"), study = c("S2", "S3", "S6"),
                     x_mean = c(0.2, -0.1, 0.1), x_sd = 1,
                     g2_mean = c(0.3, 0.25, 0.4), g3_mean = c(0.2, 0.35, 0.1),
                     c1 = c(20, 25, 15), c2 = c(15, NA, 30),
                     c3 = c(11, 14, 9), c4 = c(9, 10, 8))
  )
}

.om_group_data <- function(ordered, n_int = 32L) {
  fr <- .om_group_frames()
  covs <- c("x", "g2", "g3")
  ipd <- set_ipd(fr$ipd, "trt", "y", covs, family = "ordered",
                 study = "study", categories = .om_cats)
  agd <- set_agd(fr$agd, "trt", family = "ordered",
                 outcome_r = paste0("c", 1:4), categories = .om_cats,
                 cov_means = paste0(covs, "_mean"),
                 cov_sds = c("x_sd", NA, NA), study = "study")
  suppressMessages(suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = n_int, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered)
  )))
}
