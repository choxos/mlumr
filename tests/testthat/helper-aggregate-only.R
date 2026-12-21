# Data of the second shape that hold aggregate sources only, simulated from
# the model that `mlumr(intercepts = "treatment")` fits (seed 2026).
#
#   Treatments A, B and C, `per_trt` studies each (S1, S2, ... in treatment
#   order), one aggregate row per study, `n` patients a study (recycled
#   over the studies). Two covariates whose means move between studies; x1
#   normal, x2 normal.
#
# `strata = TRUE` reports study S1 as three strata of its population, split
# at fixed x1 cut points, each with its own means and SDs.
.agd_only_beta <- c(x1 = 0.5, x2 = -0.3)
.agd_only_mu <- c(A = -0.3, B = 0.4, C = 0.1)

.agd_only_sim <- function(family = c("binomial", "normal", "poisson",
                                     "negbinomial"),
                          per_trt = 2L, n = 400L, n_int = 16L, seed = 2026,
                          strata = FALSE) {
  family <- match.arg(family)
  withr::local_seed(seed)
  trt <- rep(names(.agd_only_mu), each = per_trt)
  study <- paste0("S", seq_along(trt))
  shift <- seq(-0.6, 0.6, length.out = length(trt))[
    c(seq(1, length(trt), by = 2), seq(2, length(trt), by = 2))
  ]
  outcome <- if (family == "negbinomial") "poisson" else family
  sizes <- rep_len(as.integer(n), length(trt))
  frames <- lapply(seq_along(trt), function(s) {
    n <- sizes[[s]]
    x1 <- stats::rnorm(n, shift[[s]], 1)
    x2 <- stats::rnorm(n, -shift[[s]], 0.8)
    eta <- .agd_only_mu[[trt[[s]]]] + .agd_only_beta[["x1"]] * x1 +
      .agd_only_beta[["x2"]] * x2
    E <- stats::runif(n, 0.5, 2)
    y <- switch(outcome,
                binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
                normal = stats::rnorm(n, eta, 1),
                poisson = stats::rpois(n, E * exp(eta)))
    group <- if (strata && s == 1L) {
      cut(x1, c(-Inf, shift[[s]] - 0.5, shift[[s]] + 0.5, Inf))
    } else {
      factor(rep(1L, n))
    }
    rows <- lapply(split(seq_len(n), group, drop = TRUE), function(i) {
      data.frame(trt = trt[[s]], study = study[[s]], n = length(i),
                 r = sum(y[i]), E = sum(E[i]), y_mean = mean(y[i]),
                 y_se = stats::sd(y[i]) / sqrt(length(i)),
                 x1_mean = mean(x1[i]), x1_sd = stats::sd(x1[i]),
                 x2_mean = mean(x2[i]), x2_sd = stats::sd(x2[i]),
                 stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  })
  agd <- lapply(frames, function(df) {
    args <- list(df, "trt", family = family,
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"), study = "study")
    do.call(set_agd, c(args, switch(
      family,
      binomial = list(outcome_n = "n", outcome_r = "r"),
      normal = list(outcome_n = "n", outcome_mean = "y_mean",
                    outcome_se = "y_se"),
      poisson = list(outcome_n = "n", outcome_r = "r", outcome_E = "E"),
      negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E")
    )))
  })
  dat <- suppressMessages(combine_data(agd = agd))
  dat <- suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
  list(data = dat, frames = frames,
       truth = c(.agd_only_mu, .agd_only_beta))
}

# mlumr() on aggregate data alone with the mocked backend's short settings,
# keeping the messages and warnings it gives.
.agd_only_fit <- function(data, ..., verbose = FALSE) {
  messages <- character(0)
  warnings <- character(0)
  fit <- withCallingHandlers(
    mlumr(data, ..., chains = 1, iter = 2, warmup = 1, seed = 2026,
          refresh = 0, verbose = verbose),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, messages = messages, warnings = warnings)
}

# A mocked backend with `S` draws, so that the functions reading a fit have
# several draws to work on: values near zero, positive where the program
# constrains them. It keeps the Stan data it was sent.
.agd_only_backend <- function(env, S = 40L) {
  function(engine, model_name, stan_data, ...) {
    env$stan_data <- stan_data
    env$calls <- (env$calls %||% 0L) + 1L
    vars <- .program_variable_names(model_name, stan_data)
    withr::local_seed(2026)
    m <- matrix(stats::rnorm(S * length(vars), 0, 0.1), S, length(vars),
                dimnames = list(NULL, vars))
    pos <- grepl("^(sigma|tau|phi)", vars)
    m[, pos] <- abs(m[, pos]) + 0.5
    list(native_fit = NULL, draws = as.data.frame(m, optional = TRUE),
         chain_ids = rep(1:2, each = S / 2L),
         summary_df = data.frame(variable = vars, mean = 0, Rhat = 1,
                                 n_eff = 1000, ess_tail = 1000),
         n_divergent = 0L, n_max_td = 0L, n_chains_requested = 2L,
         n_chains_returned = 2L)
  }
}

# Fits with patients whose Stan data must not change, for each family. The
# reference `fixtures/patient-stan-data.rds` was built by the code before
# fits of aggregate data alone existed, with the backend replaced. Each case
# is the data (a function, so nothing is simulated until it is read) and the
# arguments of mlumr().
.patient_stan_data_cases <- function() {
  several <- function(family, intercepts = "treatment") {
    function() .sim_several(family, intercepts, n_int = 8L)$data
  }
  auto <- prior_normal(0.2, 1, autoscale = "standardized")
  list(
    binomial = list(data = several("binomial"),
                    args = list(model = "spfa", intercepts = "treatment",
                                prior_beta = auto)),
    binomial_study_qr = list(data = several("binomial", "study"),
                             args = list(model = "spfa", qr = TRUE)),
    normal = list(data = several("normal"),
                  args = list(model = "spfa", intercepts = "treatment")),
    normal_scale = list(data = several("normal"),
                        args = list(model = "spfa", qr = TRUE,
                                    intercepts = "treatment",
                                    prior_beta = prior_normal(
                                      0.2, 1, autoscale = "scale"
                                    ))),
    poisson = list(data = several("poisson"),
                   args = list(model = "spfa", intercepts = "treatment",
                               prior_beta = auto)),
    negbinomial = list(data = several("negbinomial"),
                       args = list(model = "spfa", intercepts = "treatment")),
    survival = list(data = function() .sim_survival_several("replicated"),
                    args = list(model = "spfa", intercepts = "treatment",
                                distribution = "weibull", aux_by = ".trt"))
  )
}

# Survival data of the second shape whose every arm is reconstructed, from
# the Weibull proportional hazards model of shape 1.2 with the intercepts
# and slopes of `.agd_only_mu` and `.agd_only_beta` (seed 2026): `per_trt`
# studies of each of A, B and C with `n` patients (recycled over the
# studies), two normal covariates whose study means are not collinear, independent censoring at rate 0.1.
.agd_only_survival <- function(n_int = 8L, n = c(40L, 60L, 80L), per_trt = 2L,
                               seed = 2026, sd = 1) {
  withr::local_seed(seed)
  trt <- rep(c("A", "B", "C"), per_trt)
  shift1 <- rep_len(c(-0.6, 0.2, 0.7, 0.5, -0.7, -0.1), length(trt))
  shift2 <- rep_len(c(0.4, 0.6, -0.5, 0.1, -0.2, -0.6, -0.7), length(trt))
  sizes <- rep_len(n, length(trt))
  agd <- lapply(seq_along(trt), function(a) {
    n <- sizes[[a]]
    x1 <- shift1[[a]] + sd * stats::rnorm(n)
    x2 <- shift2[[a]] + 0.8 * sd * stats::rnorm(n)
    eta <- .agd_only_mu[[trt[[a]]]] + .agd_only_beta[["x1"]] * x1 +
      .agd_only_beta[["x2"]] * x2
    t_event <- (-log(stats::runif(n)) / exp(eta))^(1 / 1.2)
    cens <- stats::rexp(n, 0.1)
    d <- data.frame(trt = trt[[a]], study = paste0("S", a),
                    time = pmin(t_event, cens),
                    status = as.integer(t_event <= cens),
                    x1_mean = mean(x1), x1_sd = stats::sd(x1),
                    x2_mean = mean(x2), x2_sd = stats::sd(x2))
    d$arm <- paste0(d$study, d$trt)
    set_agd_surv(d, "trt", arm = "arm", time = "time", status = "status",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"), study = "study")
  })
  dat <- suppressMessages(combine_data(agd = agd))
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}
