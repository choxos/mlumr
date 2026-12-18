# Survival data of the second shape, simulated from a Weibull model with
# proportional hazards and two covariates whose means move between studies.
#
#   layout "three"       A: S1 patient-level; B: S2 aggregate; C: S3 aggregate
#   layout "two"         A: S1 patient-level; B: S2 aggregate; data of the
#                        two-treatment shape
#   layout "replicated"  A: S1 patient-level, S4 aggregate; B: S2, S5
#                        aggregate; C: S3, S6 aggregate
#   layout "two_arm"     A: S1 patient-level; B: S2 patient-level; B and C in
#                        one aggregate study S3, with arms of 40 and 20
#
# `n` scales every study's size; `shape` gives each treatment its own Weibull
# shape (A, B, C), so a baseline per treatment is the true model.
.surv_several_beta <- c(x1 = 0.4, x2 = -0.3)

.sim_survival_several <- function(layout = c("three", "two", "replicated",
                                             "two_arm"),
                                  seed = 2026, n = 1, n_int = 16L,
                                  shape = c(A = 1.2, B = 1.2, C = 1.2),
                                  mu = c(A = -0.6, B = -0.2, C = -0.9)) {
  layout <- match.arg(layout)
  withr::local_seed(seed)
  arms <- switch(
    layout,
    three = data.frame(study = c("S1", "S2", "S3"), trt = c("A", "B", "C"),
                       ipd = c(TRUE, FALSE, FALSE), n = c(60, 50, 40)),
    two = data.frame(study = c("S1", "S2"), trt = c("A", "B"),
                     ipd = c(TRUE, FALSE), n = c(60, 50)),
    replicated = data.frame(study = paste0("S", 1:6),
                            trt = c("A", "B", "C", "A", "B", "C"),
                            ipd = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
                            n = c(60, 50, 40, 45, 35, 30)),
    two_arm = data.frame(study = c("S1", "S2", "S3", "S3"),
                         trt = c("A", "B", "B", "C"),
                         ipd = c(TRUE, TRUE, FALSE, FALSE),
                         n = c(50, 40, 40, 20))
  )
  arms$n <- as.integer(round(arms$n * n))
  arms$shift <- 0.3 * (seq_len(nrow(arms)) - 1L) - 0.3
  draw <- function(a) {
    m <- arms$n[a]
    x1 <- stats::rnorm(m, arms$shift[a], 1)
    x2 <- stats::rbinom(m, 1, 0.4 + 0.1 * (a %% 3))
    eta <- mu[[arms$trt[a]]] + .surv_several_beta[["x1"]] * x1 +
      .surv_several_beta[["x2"]] * x2
    k <- shape[[arms$trt[a]]]
    t_event <- (-log(stats::runif(m)) / exp(eta))^(1 / k)
    cens <- stats::rexp(m, 0.1)
    data.frame(trt = arms$trt[a], study = arms$study[a],
               time = pmin(t_event, cens),
               status = as.integer(t_event <= cens), x1 = x1, x2 = x2)
  }
  rows <- lapply(seq_len(nrow(arms)), draw)
  ipd <- lapply(which(arms$ipd), function(a) {
    set_ipd(rows[[a]], "trt", covariates = c("x1", "x2"), family = "survival",
            time = "time", status = "status", study = "study")
  })
  agd_rows <- do.call(rbind, lapply(which(!arms$ipd), function(a) {
    d <- rows[[a]]
    d$x1_mean <- mean(d$x1)
    d$x1_sd <- stats::sd(d$x1)
    d$x2_mean <- mean(d$x2)
    d$arm <- paste0(d$study, d$trt)
    d
  }))
  # One aggregate source per study, as published curves arrive.
  agd <- lapply(split(agd_rows, factor(agd_rows$study,
                                       levels = unique(agd_rows$study))),
                function(d) {
                  set_agd_surv(d, "trt", arm = "arm", time = "time",
                               status = "status",
                               cov_means = c("x1_mean", "x2_mean"),
                               cov_sds = c("x1_sd", NA),
                               cov_types = c("continuous", "binary"),
                               study = "study")
                })
  dat <- suppressMessages(combine_data(ipd, unname(agd)))
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# mlumr() on survival data of the second shape with the backend replaced; the
# fit carries the Stan data the sampler was sent in `sent`.
.surv_several_fit <- function(data, ..., model = "spfa",
                              distribution = "weibull") {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(suppressMessages(.several_fit(
    data, model = model, distribution = distribution, ...
  )))
  fit$sent <- env$stan_data
  fit
}

# The data of layout "two" as data of the second shape: the same sources and
# integration points.
.surv_two_network <- function(two) {
  net <- .combine_network(list(two$ipd), list(two$agd))
  .attach_integration_points(net, two$integration_points, two$n_int, NULL,
                             NULL, NULL)
}

# The smallest, over the study arms, of each arm's largest observed time.
.arm_followup_min <- function(dat) {
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  arm <- c(paste(ipd$.study, ipd$.trt), paste(pseudo$.study, pseudo$.arm))
  min(tapply(c(ipd$.time, pseudo$.time), arm, max))
}

# Treatment A in two patient-level studies over disjoint times (S2 enters
# at time 6), treatment B reconstructed over A's earlier times.
.knots_layout_data <- function() {
  withr::local_seed(2026)
  a1 <- data.frame(trt = "A", study = "S1", time = stats::runif(30, 0.1, 2),
                   status = 1L, entry = 0, x1 = stats::rnorm(30))
  a2 <- data.frame(trt = "A", study = "S2", time = stats::runif(60, 6.5, 10),
                   status = 1L, entry = 6, x1 = stats::rnorm(60))
  ipd <- lapply(list(a1, a2), function(d) {
    set_ipd(d, "trt", covariates = "x1", family = "survival", time = "time",
            status = "status", entry_time = "entry", study = "study")
  })
  b <- data.frame(trt = "B", study = "S3", time = stats::runif(30, 0.1, 2.5),
                  status = 1L, x1_mean = 0.2, x1_sd = 1)
  agd <- set_agd_surv(b, "trt", time = "time", status = "status",
                      cov_means = "x1_mean", cov_sds = "x1_sd",
                      cov_types = "continuous", study = "study")
  dat <- suppressMessages(combine_data(ipd, agd))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd)
  ))
}
