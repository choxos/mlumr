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

# The program bound to a fit's Stan data, without sampling.
.om_instance <- function(model_name, stan_data) {
  withCallingHandlers(
    rstan::sampling(stanmodels[[model_name]], data = stan_data, chains = 0),
    message = function(m) {
      if (grepl("sampling not done", conditionMessage(m), fixed = TRUE)) {
        invokeRestart("muffleMessage")
      }
    }
  )
}

# A mocked fit whose draws are the program's own at `S` points of its
# unconstrained space: every parameter and generated quantity as a sampled
# fit stores them, so a reader can be checked against the program on the
# same draws. `points` gives the points instead.
.om_gq_fit <- function(dat, ..., S = 40L, sd = 0.4, seed = 2026,
                       points = NULL) {
  got <- .om_fit(dat, ...)
  fit <- got$fit
  inst <- .om_instance(got$model_name, got$stan_data)
  if (is.null(points)) {
    n_par <- rstan::get_num_upars(inst)
    points <- withr::with_seed(seed, matrix(stats::rnorm(S * n_par, 0, sd),
                                            S))
  }
  vars <- setdiff(.program_variable_names(got$model_name, got$stan_data),
                  "lp__")
  values <- t(apply(points, 1L, function(u) {
    unlist(rstan::constrain_pars(inst, u), use.names = FALSE)
  }))
  colnames(values) <- vars
  fit$draws <- as.data.frame(values, optional = TRUE)
  fit$chain_ids <- rep(1:2, length.out = nrow(points))
  fit$points <- points
  fit
}

# Ordered data of two categories and their binary twin, `mild` the event.
.om_two_category_pair <- function() {
  counts <- matrix(c(20, 15, 11, 9, 25, 30, 14, 10), 4L)
  dat <- .om_data(2L, agd = counts)
  ipd_df <- dat$ipd$data
  ipd_df$y <- as.integer(ipd_df$.outcome == 2L)
  ipd_df$trt <- as.character(ipd_df$.trt)
  ipd_df$study <- as.character(ipd_df$.study)
  agd_df <- data.frame(trt = c("B", "C", "C", "A"),
                       study = c("S2", "S3", "S5", "S6"),
                       n = rowSums(counts), r = counts[, 2L],
                       x_mean = c(0.2, -0.1, 0, 0.1), x_sd = 1)
  binary <- suppressWarnings(add_integration(
    combine_data(
      set_ipd(ipd_df, "trt", "y", "x", study = "study"),
      set_agd(agd_df, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = "x_mean", cov_sds = "x_sd", study = "study")
    ),
    n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  list(ordered = dat, binary = binary)
}

# R/ordered.R's category probabilities of one intercept over target rows,
# draw by draw: the reference the readers are checked against. `a` and
# `beta` are draws; `set` the cut point set; `x` the centered rows and `w`
# their weights; `shift` a residual added to the intercept.
.om_mirror <- function(fit, a, beta, set, x, w) {
  n_cat <- length(fit$categories)
  d <- fit$draws
  t(vapply(seq_len(nrow(d)), function(s) {
    gap <- vapply(seq_len(n_cat - 2L), function(g) {
      d[[sprintf("cut_gap[%d,%d]", set, g)]][[s]]
    }, numeric(1))
    eta <- a[[s]] + drop(x %*% beta[s, ])
    .ordered_log_category_mass(eta, gap, fit$link, w)$log_mass
  }, numeric(n_cat)))
}

# The rows of a study population of a fit as the program reads them.
.om_population_rows <- function(fit, pop) {
  sd <- fit$stan_data
  ipd <- which(fit$layout$pop_ipd == pop)
  if (length(ipd)) {
    return(list(x = matrix(sd$X_ipd[ipd, ], ncol = sd$n_cov),
                w = rep(1, length(ipd))))
  }
  rows <- which(fit$layout$pop_agd == pop)
  x <- do.call(rbind, lapply(rows, function(k) {
    matrix(sd$X_int[k, , ], ncol = sd$n_cov)
  }))
  list(x = x, w = rep(sd$n_agd[rows], each = sd$n_int))
}
