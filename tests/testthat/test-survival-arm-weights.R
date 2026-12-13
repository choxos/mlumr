# A survival population of several aggregate arms is the mixture of their
# patients: each arm is weighted by its reconstructed pseudo-individuals, the
# rows of its pseudo-IPD, counted before tied rows are aggregated. mlumr()
# fits one comparator arm, so the data of two arms are assembled here from
# what mlumr() hands .mlumr_survival_layout() for one arm, with the rows of
# a two-arm set_agd_surv() object and the layout given a second AgD row.

# Two arms of 30 and 300 pseudo-patients of one treatment in two studies;
# `outcome` gives right censoring, delayed entry, or interval and left
# censoring. The times are whole numbers, so rows tie.
.aw_agd <- function(outcome = c("right", "entry", "interval")) {
  outcome <- match.arg(outcome)
  withr::local_seed(2026)
  n <- c(30L, 300L)
  agd <- data.frame(trt = "B", study = rep(c("S2", "S3"), n),
                    time = round(stats::runif(sum(n), 1, 6)),
                    status = stats::rbinom(sum(n), 1, 0.6),
                    age_mean = rep(c(-0.5, 0.8), n), age_sd = 1,
                    male_prop = rep(c(0.3, 0.6), n))
  args <- list(agd, "trt", cov_means = c("age_mean", "male_prop"),
               cov_sds = c("age_sd", NA), cov_types = c("continuous", "binary"),
               study = "study")
  if (outcome == "right") {
    args <- c(args, list(time = "time", status = "status"))
  } else if (outcome == "entry") {
    agd$entry <- ifelse(seq_len(sum(n)) %% 3 == 0, 0.5, 0)
    args[[1L]] <- agd
    args <- c(args, list(time = "time", status = "status",
                         entry_time = "entry"))
  } else {
    lo <- ifelse(agd$status == 1, agd$time - 0.5, agd$time)
    hi <- ifelse(agd$status == 1, agd$time, NA)
    lo[seq(1, sum(n), by = 7)] <- NA
    hi[seq(1, sum(n), by = 7)] <- 2
    args <- c(args, list(Surv = survival::Surv(lo, hi, type = "interval2")))
  }
  do.call(set_agd_surv, args)
}

# The Stan data and layout mlumr() hands .mlumr_survival_layout() for
# one comparator arm, before tie aggregation.
.aw_one_arm <- function(...) {
  sent <- new.env(parent = emptyenv())
  local_mocked_bindings(
    .mlumr_survival_layout = function(stan_data, layout, ...) {
      sent$stan_data <- stan_data
      sent$layout <- layout
      stop(structure(class = c("aw_sent", "condition"),
                     list(message = "sent", call = NULL)))
    },
    .package = "mlumr"
  )
  dat <- sim_survival_data(n_ipd = 40, n_agd = 330, n_int = 8)
  tryCatch(suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                                  refresh = 0, verbose = FALSE, seed = 2026)),
           aw_sent = function(cond) NULL)
  as.list(sent)
}

# The same data with the comparator rows of `agd` (two arms) and the second
# arm's integration points moved, so that the arms differ; the layout gets a
# second AgD row of the comparator's intercept and population.
.aw_two_arms <- function(agd, ...) {
  one <- .aw_one_arm(...)
  sd <- one$stan_data
  layout <- one$layout
  pseudo <- agd$pseudo_ipd
  sd$n_agd <- nrow(pseudo)
  sd$agd_time <- as.numeric(pseudo$.time)
  sd$agd_start_time <- as.numeric(pseudo$.start_time)
  sd$agd_delay_time <- as.numeric(pseudo$.delay_time)
  sd$agd_status <- as.integer(pseudo$.status)
  sd$agd_arm <- as.integer(match(pseudo$.arm, agd$data$.arm))
  sd$n_agd_rows <- 2L
  x <- sd$X_int
  x2 <- array(0, c(2L, dim(x)[2:3]))
  x2[1L, , ] <- x[1L, , ]
  x2[2L, , ] <- x[1L, , ]
  x2[2L, , 1L] <- 1.5 * x[1L, , 1L] + 1
  sd$X_int <- x2
  layout$mu_agd <- rep(layout$mu_agd, 2L)
  layout$pop_agd <- rep(layout$pop_agd, 2L)
  sd$Xq_int <- .layout_design(layout, sd$X_ipd, x2)$int
  list(stan_data = sd, layout = layout)
}

test_that("an aggregate survival arm weighs its patients, however its rows are given", {
  agd <- .aw_agd("right")
  two <- .aw_two_arms(agd, distribution = "weibull")
  sd <- .mlumr_survival_layout(two$stan_data, two$layout)
  expect_identical(sd$agd_row_weight, as.array(c(30, 300)))
  # The arms table of the same arms counts them alike.
  ipd <- set_ipd(data.frame(trt = "A", time = 1:4, status = 1, age = -1:2,
                            male = 0:1), "trt", covariates = c("age", "male"),
                 family = "survival", time = "time", status = "status")
  arms <- suppressMessages(combine_data(ipd, agd))$arms
  expect_identical(arms$n[arms$type == "agd"], c(30, 300))
  # Aggregated tied rows stand for the patients they hold: fewer rows, the
  # same weights, and the covariate center counts the same patients.
  compact <- .tieagg_collapse_survival(sd)
  expect_lt(compact$n_agd, sd$n_agd)
  expect_identical(.survival_arm_sizes(compact, 2L), c(30L, 300L))
  expect_identical(.agd_center_weights(compact, "survival", 2L), c(30, 300))
  expect_identical(.agd_center_weights(two$stan_data, "survival", 2L),
                   c(30, 300))
  # Delayed entry and interval or left censoring change no row count.
  for (outcome in c("entry", "interval")) {
    other <- .aw_agd(outcome)
    if (outcome == "entry") {
      expect_gt(sum(other$pseudo_ipd$.delay_time > 0), 0L)
    } else {
      expect_true(all(c(2L, 3L) %in% other$pseudo_ipd$.status))
    }
    two <- .aw_two_arms(other, distribution = "weibull")
    w <- .mlumr_survival_layout(two$stan_data, two$layout)$agd_row_weight
    expect_identical(w, as.array(c(30, 300)), label = outcome)
  }
})

test_that("an aggregate survival arm without patients is refused by name", {
  two <- .aw_two_arms(.aw_agd("right"), distribution = "weibull")
  two$stan_data$agd_arm[] <- 2L
  expect_error(.mlumr_survival_layout(two$stan_data, two$layout),
               "AgD arm(s) 1 have no reconstructed pseudo-individuals",
               fixed = TRUE)
})

test_that("a population of two arms is the patient-weighted mixture of its arms", {
  # The programs' own generated quantities (rstan::gqs()) at parameter draws,
  # on the data .mlumr_survival_layout() makes for arms of 30 and 300; each
  # arm's curve is computed in R from the same draws, on its own points.
  withr::local_seed(2026)
  two <- .aw_two_arms(.aw_agd("right"), distribution = "weibull",
                      aux_by = "none", optimization = "reuse")
  sd <- .mlumr_survival_layout(two$stan_data, two$layout)
  sd <- .tieagg_prepare_survival(sd, collapse = FALSE)
  expect_identical(sd$qr, 0L)
  n_draws <- 6L
  coef <- cbind(stats::rnorm(n_draws, -1, 0.3), stats::rnorm(n_draws, -0.6, 0.3),
                stats::rnorm(n_draws, 0.8, 0.2), stats::rnorm(n_draws, -0.4, 0.2))
  aux <- stats::runif(n_draws, 0.7, 1.6)
  draws <- cbind(coef, aux)
  colnames(draws) <- c(sprintf("beta_tilde[%d]", 1:4), "aux_raw[1,1]")
  utils::capture.output(
    gq <- rstan::gqs(stanmodels$mlumr_survival, data = sd, draws = draws)
  )
  gq <- as.matrix(gq)
  times <- sd$pred_times
  grid <- sd$rmst_grid_times
  n_t <- length(times)
  w <- c(30, 300) / 330
  # Treatment `a`'s survival, hazard times survival, and restricted mean on
  # arm k's points, each point weighted equally within its arm.
  arm_curves <- function(d, a, k) {
    eta <- coef[d, a] + drop(sd$X_int[k, , ] %*% coef[d, 3:4])
    log_s <- function(tt) {
      vapply(tt, function(t) .r_log_surv(2L, t, eta, aux[d], 1),
             numeric(length(eta)))
    }
    log_h <- vapply(times, function(t) .r_log_haz(2L, t, eta, aux[d], 1),
                    numeric(length(eta)))
    s_grid <- colMeans(exp(log_s(grid)))
    list(s = colMeans(exp(log_s(times))),
         hs = colMeans(exp(log_h + log_s(times))),
         rmst = sum(0.5 * diff(grid) * (s_grid[-1L] + s_grid[-length(grid)])))
  }
  for (d in seq_len(n_draws)) {
    for (a in 1:2) {
      a1 <- arm_curves(d, a, 1L)
      a2 <- arm_curves(d, a, 2L)
      s_w <- w[1L] * a1$s + w[2L] * a2$s
      h_w <- (w[1L] * a1$hs + w[2L] * a2$hs) / s_w
      s_eq <- (a1$s + a2$s) / 2
      reported <- function(stem) {
        unname(gq[d, sprintf("%s[%d,2,%d]", stem, a, seq_len(n_t))])
      }
      expect_equal(reported("surv_pop"), s_w, tolerance = 1e-12)
      expect_equal(reported("haz_pop"), h_w, tolerance = 1e-10)
      expect_equal(reported("cumhaz_pop"), -log(s_w), tolerance = 1e-12)
      expect_equal(unname(gq[d, sprintf("rmst_pop[%d,2]", a)]),
                   w[1L] * a1$rmst + w[2L] * a2$rmst, tolerance = 1e-12)
      # The arms weighted equally give another curve, far outside rounding.
      expect_gt(max(abs(reported("surv_pop") - s_eq)), 1e-3)
    }
  }
})
