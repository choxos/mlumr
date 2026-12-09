# Data of the second shape simulated from the model that an intercept mode
# fits, for the tests of mlumr() on such data and for the recovery fits.
#
#   A  S1 patient-level 150, S2 aggregate 200
#   B  S3 patient-level 150, S4 aggregate 200
#   C  S5 aggregate 200,     S6 aggregate 200
#
# `per_trt = 3` adds an aggregate study of 200 to each treatment (S7 for A, S8
# for B, S9 for C), for hierarchical intercepts, whose between-study SD needs
# replication. S1 to S6 keep their sizes and their study intercept draws;
# their patients and rows are drawn afresh.
#
# Two continuous covariates; their means move between studies. The intercepts
# are set at x = 0, so the fits use `center = FALSE`:
#   "study"         one intercept per study;
#   "treatment"     one intercept per treatment, shared by its studies;
#   "hierarchical"  study intercepts mu_0 + d_trt + tau * z, z standard normal.
# The slopes are shared (SPFA). `truth` holds the slopes and the treatment
# effects each mode identifies: the differences of the study intercepts from
# study S1's, of the treatment intercepts from A's, or `d_trt`.
.several_beta <- c(x1 = 0.5, x2 = -0.3)

.sim_several <- function(family = c("binomial", "normal", "poisson",
                                    "negbinomial"),
                         intercepts = c("study", "treatment", "hierarchical"),
                         seed = 2026, n_int = 64L, per_trt = 2L) {
  family <- match.arg(family)
  intercepts <- match.arg(intercepts)
  stopifnot(per_trt %in% 2:3, per_trt == 2L || intercepts != "study")
  withr::local_seed(seed)
  studies <- data.frame(
    study = paste0("S", 1:6), trt = rep(c("A", "B", "C"), each = 2L),
    ipd = c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE),
    n = c(150L, 200L, 150L, 200L, 200L, 200L),
    shift = c(0, 0.4, -0.3, 0.2, 0.5, -0.4), stringsAsFactors = FALSE
  )
  if (per_trt == 3L) {
    studies <- rbind(studies, data.frame(
      study = paste0("S", 7:9), trt = c("A", "B", "C"), ipd = FALSE,
      n = 200L, shift = c(0.1, -0.2, 0.3), stringsAsFactors = FALSE
    ))
  }
  trt_mu <- c(A = -0.3, B = 0.4, C = 0.1)
  d_trt <- c(B = 0.7, C = 0.4)
  mu_study <- switch(
    intercepts,
    study = c(S1 = -0.4, S2 = 0.1, S3 = 0.3, S4 = 0.6, S5 = -0.2, S6 = 0.2),
    treatment = stats::setNames(trt_mu[studies$trt], studies$study),
    hierarchical = stats::setNames(
      -0.3 + c(A = 0, d_trt)[studies$trt] +
        0.25 * stats::rnorm(nrow(studies)),
      studies$study
    )
  )
  effects <- switch(
    intercepts,
    study = mu_study[-1L] - mu_study[[1L]],
    treatment = trt_mu[-1L] - trt_mu[["A"]],
    hierarchical = d_trt
  )

  outcome_family <- if (family == "negbinomial") "poisson" else family
  ipd <- list()
  agd <- list()
  for (s in seq_len(nrow(studies))) {
    st <- studies[s, ]
    n <- st$n
    x1 <- stats::rnorm(n, st$shift, 1)
    x2 <- stats::rnorm(n, -st$shift, 0.8)
    eta <- mu_study[[st$study]] + .several_beta[["x1"]] * x1 +
      .several_beta[["x2"]] * x2
    E <- stats::runif(n, 0.5, 2)
    y <- switch(outcome_family,
                binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
                normal = stats::rnorm(n, eta, 1),
                poisson = stats::rpois(n, E * exp(eta)))
    if (st$ipd) {
      df <- data.frame(trt = st$trt, study = st$study, y = y, x1 = x1,
                       x2 = x2, E = E, stringsAsFactors = FALSE)
      ipd[[length(ipd) + 1L]] <- set_ipd(
        df, "trt", "y", c("x1", "x2"), family = family, study = "study",
        exposure = if (outcome_family == "poisson") "E"
      )
    } else {
      df <- data.frame(trt = st$trt, study = st$study, n = n, r = sum(y),
                       E = sum(E), y_mean = mean(y),
                       y_se = stats::sd(y) / sqrt(n), x1_mean = mean(x1),
                       x1_sd = stats::sd(x1), x2_mean = mean(x2),
                       x2_sd = stats::sd(x2), stringsAsFactors = FALSE)
      args <- list(df, "trt", family = family,
                   cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", "x2_sd"), study = "study")
      args <- c(args, switch(
        family,
        binomial = list(outcome_n = "n", outcome_r = "r"),
        normal = list(outcome_n = "n", outcome_mean = "y_mean",
                      outcome_se = "y_se"),
        poisson = list(outcome_r = "r", outcome_E = "E"),
        negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E")
      ))
      agd[[length(agd) + 1L]] <- do.call(set_agd, args)
    }
  }
  dat <- combine_data(ipd = ipd, agd = agd)
  dat <- add_integration(dat, n_int = n_int, verbose = FALSE,
                         x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                         x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd))
  list(data = dat, truth = list(effects = effects, slopes = .several_beta))
}

# A mocked backend that keeps the Stan data it was sent and returns the
# variable names the compiled program reports for them.
.several_backend <- function(env) {
  function(engine, model_name, stan_data, ...) {
    env$stan_data <- stan_data
    env$model_name <- model_name
    env$calls <- (env$calls %||% 0L) + 1L
    .capture_backend_result(.program_variable_names(model_name, stan_data))
  }
}

# mlumr() with the short sampler settings of the mocked tests.
.several_fit <- function(data, ...) {
  mlumr(data, ..., chains = 1, iter = 2, warmup = 1, seed = 2026,
        refresh = 0, verbose = FALSE)
}

# Multiply imputed data of the second shape, without random numbers. The
# patient-level studies (named in `ipd_trt`, 40 patients each) have
# completed data sets `ks`, whose covariates move with the imputation; the
# aggregate studies are named in `agd_trt`, three studies per treatment in
# all by default. One imputation is ordinary data.
.several_imputed <- function(ks = 1:2, ipd_trt = c(S1 = "A", S3 = "B"),
                             agd_trt = c(S2 = "A", S4 = "B", S5 = "C",
                                         S6 = "C", S7 = "A", S8 = "B",
                                         S9 = "C")) {
  frame <- function(k, study) {
    i <- seq_len(40)
    off <- match(study, names(ipd_trt)) / 2
    data.frame(trt = ipd_trt[[study]], study = study,
               y = rep(c(0, 1, 1, 0, 1), length.out = 40),
               x1 = round(sin(1.3 * i + off) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k + off) > 0))
  }
  ipd <- lapply(names(ipd_trt), function(s) {
    set_ipd(imputations(lapply(ks, frame, study = s)), "trt", "y",
            c("x1", "x2"), study = "study")
  })
  j <- seq_along(agd_trt)
  agd <- set_agd(data.frame(trt = unname(agd_trt), study = names(agd_trt),
                            n = 80, r = 30 + 2 * j, x1_mean = 0.1 * j - 0.2,
                            x1_sd = 1, x2_mean = 0.4 + 0.05 * j),
                 "trt", outcome_n = "n", outcome_r = "r", study = "study",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", NA))
  add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                  x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean))
}
