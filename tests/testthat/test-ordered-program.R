# The ordered categorical program as the package compiles it: identities with
# the binary program, agreement of rstan with CmdStan, and recovery of known
# coefficients from simulated data under each link. The data lists are built
# here by hand: no constructor sends ordered data to the sampler yet.

.ord_links <- c("logit", "probit", "cloglog")

# Data of the ordered program: patients on treatment 1 and aggregate rows on
# treatment 2 (one population of the patients, one of the rows), SPFA, one
# set of cut points, no QR. `masks` gives each row's reported categories.
.ord_program_data <- function(n_cat, link, X_ipd, y_ipd, X_int, counts,
                              masks) {
  n_ipd <- nrow(X_ipd)
  n_cov <- ncol(X_ipd)
  n_rows <- dim(X_int)[1L]
  n_int <- dim(X_int)[2L]
  nB <- 2L + n_cov
  Xq_int <- array(0, c(n_rows, n_int, nB))
  for (k in seq_len(n_rows)) {
    Xq_int[k, , ] <- cbind(0, 1, matrix(X_int[k, , ], n_int, n_cov))
  }
  r <- counts * masks
  list(
    n_cat = as.integer(n_cat), n_ipd = n_ipd, y_ipd = as.array(as.integer(y_ipd)),
    n_cov = n_cov, X_ipd = X_ipd, n_agd_rows = n_rows,
    r_agd = matrix(as.integer(r), n_rows), reported = matrix(as.integer(masks), n_rows),
    n_agd = as.array(as.integer(rowSums(r))), n_int = n_int, X_int = X_int,
    weighted = 0L, stratified = as.array(integer(0)),
    c_int = matrix(integer(0), 0L, n_int),
    n_mu = 2L, n_slope = 1L, slope_of_mu = as.array(c(1L, 1L)),
    mu_ipd = as.array(rep(1L, n_ipd)), mu_agd = as.array(rep(2L, n_rows)),
    qr = 0L, nB = nB, Xq_ipd = cbind(1, 0, X_ipd), Xq_int = Xq_int,
    R_inv = diag(nB),
    prior_intercept_mean = .ordered_anchor(n_cat, link)$eta,
    prior_intercept_sd = c(logit = 2.5, probit = 1.25, cloglog = 1.5)[[link]],
    prior_intercept_dist = 0L, prior_intercept_df = 4,
    prior_slope_mean = matrix(0, 1L, n_cov),
    prior_slope_sd = matrix(2.5, 1L, n_cov),
    prior_slope_dist = as.array(0L), prior_slope_df = as.array(4),
    n_slope_par = n_cov, slope_map = matrix(seq_len(n_cov), 1L),
    hierarchical = 0L, n_trt = 2L, trt_of_mu = as.array(1:2),
    prior_trt_mean = 0, prior_trt_sd = 1, prior_trt_dist = 0L,
    prior_trt_df = 4, prior_het_location = 0, prior_het_scale = 1,
    prior_het_dist = 0L, prior_het_df = 3,
    link = match(link, .ord_links), cut_per_treatment = 0L,
    prior_gap_dirichlet = 1L, prior_aux_location = 0, prior_aux_scale = 1,
    prior_aux_dist = 0L, prior_aux_df = 4,
    n_pop = 2L, pop_ipd = as.array(rep(1L, n_ipd)),
    pop_agd = as.array(rep(2L, n_rows)),
    n_effect = 0L, effect_mu = integer(0), effect_ref = integer(0),
    effect_pop = integer(0), n_delta = 0L, delta_slope = as.array(integer(0)),
    delta_ref = as.array(integer(0))
  )
}

# Small data with random outcomes, for the identities.
.ord_small_data <- function(n_cat, link, masks) {
  set.seed(2026)
  X_ipd <- matrix(stats::rnorm(80), 40L, 2L)
  y <- sample.int(n_cat, 40L, replace = TRUE)
  n_rows <- nrow(masks)
  X_int <- array(stats::rnorm(n_rows * 16L * 2L, 0.3), c(n_rows, 16L, 2L))
  counts <- matrix(sample(5:40, n_rows * n_cat, replace = TRUE), n_rows)
  .ord_program_data(n_cat, link, X_ipd, y, X_int, counts, masks)
}

# The binary program's data for the same patients and rows dichotomized at
# cut point `cut`: an event is a category above it.
.ord_binary_data <- function(d, cut) {
  above <- (cut + 1L):d$n_cat
  out <- d[setdiff(names(d), c("n_cat", "reported", "cut_per_treatment",
                               "prior_gap_dirichlet", "prior_aux_location",
                               "prior_aux_scale", "prior_aux_dist",
                               "prior_aux_df"))]
  out$y_ipd <- as.array(as.integer(d$y_ipd > cut))
  out$r_agd <- as.array(as.integer(rowSums(d$r_agd[, above, drop = FALSE])))
  out$agd_family <- 1L
  out$E_agd <- as.array(numeric(0))
  out$agd_target_weight <- as.array(numeric(0))
  out$follow_up_ipd <- as.array(numeric(0))
  # No joint arms.
  .joint_stan_fields(out, NULL, NULL)
}

.ord_loaded <- function(program, d) {
  utils::capture.output(
    fit <- suppressWarnings(rstan::sampling(program, data = d, chains = 0))
  )
  fit
}

.ord_close <- function(a, b, atol = 1e-8, rtol = 1e-10) {
  all(abs(as.numeric(a) - as.numeric(b)) <=
        atol + rtol * pmax(abs(as.numeric(a)), abs(as.numeric(b))))
}

test_that("two categories give the binary program's log density", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  programs <- mlumr:::stanmodels
  expect_false(is.null(programs$mlumr_ordered))
  masks <- matrix(1L, 2L, 2L)
  for (link in .ord_links) {
    d <- .ord_small_data(2L, link, masks)
    ordered <- .ord_loaded(programs$mlumr_ordered, d)
    binary <- .ord_loaded(programs$mlumr_binary, .ord_binary_data(d, 1L))
    set.seed(2026)
    for (i in 1:5) {
      u <- stats::rnorm(4L, 0, 0.8)
      for (adjust in c(FALSE, TRUE)) {
        a <- rstan::log_prob(ordered, u, adjust_transform = adjust,
                             gradient = TRUE)
        b <- rstan::log_prob(binary, u, adjust_transform = adjust,
                             gradient = TRUE)
        expect_true(.ord_close(a, b), label = paste(link, "log density"))
        # The binary program's probit gradient carries the error of the
        # std_normal_lcdf() derivative; the ordered one does not.
        if (link != "probit") {
          expect_true(.ord_close(attr(a, "gradient"), attr(b, "gradient")),
                      label = paste(link, "gradient"))
        }
      }
      oa <- rstan::constrain_pars(ordered, u)
      ob <- rstan::constrain_pars(binary, u)
      expect_true(.ord_close(c(oa$log_lik_ipd, oa$log_lik_agd),
                             c(ob$log_lik_ipd, ob$log_lik_agd)),
                  label = paste(link, "pointwise log likelihood"))
      expect_true(.ord_close(oa$log_exceed_pop, ob$log_p_pop),
                  label = paste(link, "event probabilities"))
      expect_true(.ord_close(oa$log_below_pop, ob$log_q_pop),
                  label = paste(link, "non-event probabilities"))
    }
  }
})

test_that("a row with one reported boundary is the binomial row at mu - c_k", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  programs <- mlumr:::stanmodels
  # Four categories; the rows report categories 1 to 2 and 3 to 4.
  masks <- matrix(c(1L, 0L, 1L, 0L), 3L, 4L, byrow = TRUE)
  for (link in .ord_links) {
    d <- .ord_small_data(4L, link, masks)
    ordered <- .ord_loaded(programs$mlumr_ordered, d)
    binary <- .ord_loaded(programs$mlumr_binary, .ord_binary_data(d, 2L))
    set.seed(2026)
    for (i in 1:5) {
      u <- stats::rnorm(6L, 0, 0.8)
      v <- rstan::constrain_pars(ordered, u)
      c2 <- v$cut[1L, 2L]
      shifted <- c(u[1:2] - c2, u[3:4])
      w <- rstan::constrain_pars(binary, shifted)
      expect_true(.ord_close(v$log_lik_agd, w$log_lik_agd),
                  label = paste(link, "dichotomized rows"))
    }
  }
})

test_that("rstan and CmdStan agree on the log density and its gradient", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if(!cmdstan_is_usable(), "CmdStan is not usable here")
  programs <- mlumr:::stanmodels
  dir <- file.path(tempdir(), "mlumr-ordered-program")
  dir.create(dir, showWarnings = FALSE)
  mod <- cmdstanr::cmdstan_model(stan_source_path("mlumr_ordered.stan"),
                                 include_paths = stan_source_path(),
                                 dir = dir, quiet = TRUE)
  masks <- matrix(c(1L, 1L, 1L, 1L, 1L,
                    1L, 0L, 1L, 1L, 0L,
                    1L, 0L, 0L, 1L, 1L), 3L, 5L, byrow = TRUE)
  for (link in .ord_links) {
    d <- .ord_small_data(5L, link, masks)
    fit <- .ord_loaded(programs$mlumr_ordered, d)
    data_file <- file.path(dir, paste0("data-", link, ".json"))
    cmdstanr::write_stan_json(d, data_file)
    set.seed(2026)
    points <- lapply(1:4, function(i) stats::rnorm(7L, 0, 0.8))
    u_file <- file.path(dir, paste0("u-", link, ".json"))
    writeLines(paste0("{\"params_r\": [",
                      paste(vapply(points, function(u) {
                        paste0("[", paste(sprintf("%.17g", u), collapse = ", "),
                               "]")
                      }, character(1)), collapse = ", "), "]}"), u_file)
    for (jacobian in c(0L, 1L)) {
      out_file <- file.path(dir, paste0("lp-", link, jacobian, ".csv"))
      status <- system2(mod$exe_file(),
                        c("log_prob", paste0("unconstrained_params=", u_file),
                          paste0("jacobian=", jacobian),
                          "data", paste0("file=", data_file),
                          "output", paste0("file=", out_file), "sig_figs=18"),
                        stdout = FALSE, stderr = FALSE)
      expect_identical(status, 0L)
      lines <- grep("^#", readLines(out_file), value = TRUE, invert = TRUE)
      got <- utils::read.csv(text = paste(lines, collapse = "\n"))
      for (i in seq_along(points)) {
        a <- rstan::log_prob(fit, points[[i]],
                             adjust_transform = jacobian == 1L,
                             gradient = TRUE)
        cmd <- as.numeric(got[i, ])
        expect_true(.ord_close(a, cmd[1L]),
                    label = paste(link, jacobian, "log density"))
        expect_true(.ord_close(attr(a, "gradient"), cmd[-1L]),
                    label = paste(link, jacobian, "gradient"))
      }
    }
  }
})

test_that("a sampled fit recovers known coefficients under each link", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  programs <- mlumr:::stanmodels
  n_cat <- 4L
  # A full row and a row that merges categories 1 and 2.
  masks <- rbind(c(1L, 1L, 1L, 1L), c(1L, 0L, 1L, 1L))
  scale <- c(logit = 1, probit = 0.6, cloglog = 0.7)
  set.seed(2026)
  for (link in .ord_links) {
    s <- scale[[link]]
    mu <- c(0.4, 1.0) * s
    beta <- c(0.8, -0.5) * s
    gap <- c(1.2, 1.6) * s
    cut <- c(0, cumsum(gap))
    cdf <- switch(link, logit = stats::plogis, probit = stats::pnorm,
                  cloglog = function(z) -expm1(-exp(z)))
    draw_y <- function(eta) {
      exceed <- vapply(cut, function(c) cdf(eta - c), numeric(length(eta)))
      p <- cbind(1, exceed) - cbind(exceed, 0)
      apply(p, 1L, function(q) sample.int(n_cat, 1L, prob = q))
    }
    X_ipd <- matrix(stats::rnorm(1000L), 500L, 2L)
    y <- draw_y(mu[1] + drop(X_ipd %*% beta))
    means <- rbind(c(0.5, -0.3), c(-0.4, 0.6))
    grid <- stats::qnorm(randtoolbox::sobol(64L, 2L))
    X_int <- array(0, c(2L, 64L, 2L))
    counts <- matrix(0, 2L, n_cat)
    for (k in 1:2) {
      X_int[k, , ] <- sweep(grid, 2L, means[k, ], "+")
      X_row <- sweep(matrix(stats::rnorm(1200L), 600L, 2L), 2L, means[k, ], "+")
      counts[k, ] <- tabulate(draw_y(mu[2] + drop(X_row %*% beta)), n_cat)
    }
    # The second row merges category 2 into category 1: the group's count
    # is in its lowest category.
    counts[2L, 1L] <- counts[2L, 1L] + counts[2L, 2L]
    d <- .ord_program_data(n_cat, link, X_ipd, y, X_int, counts, masks)
    fit <- suppressWarnings(rstan::sampling(
      programs$mlumr_ordered, data = d, chains = 2, iter = 1000,
      warmup = 500, seed = 2026, refresh = 0, cores = 1,
      pars = c("mu", "beta", "cut")
    ))
    draws <- rstan::extract(fit)
    est <- cbind(draws$mu, draws$beta[, 1L, ], draws$cut[, 1L, 2:3])
    truth <- c(mu, beta, cut[2:3])
    z <- (colMeans(est) - truth) / apply(est, 2L, stats::sd)
    expect_true(all(abs(z) < 3),
                label = paste(link, "z scores", paste(round(z, 2), collapse = " ")))
    rhat <- rstan::summary(fit)$summary[, "Rhat"]
    # The first cut point is fixed and has no R-hat; the rest must have one.
    sampled <- grepl("^(mu|beta)|^cut\\[.*[23]\\]$", names(rhat))
    expect_gte(sum(sampled), ncol(est))
    expect_true(all(is.finite(rhat[sampled])))
    expect_true(all(rhat[is.finite(rhat)] < 1.05), label = paste(link, "Rhat"))
  }
})

test_that("the program reads declared ordered data as R/ordered.R reads them", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  programs <- mlumr:::stanmodels
  cats <- c("none", "mild", "moderate", "severe")
  set.seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", study = "S1", x = stats::rnorm(30L),
                            y = sample(cats, 30L, replace = TRUE)),
                 "trt", "y", "x", family = "ordered", study = "study",
                 categories = cats)
  # Rows of one treatment: every category, a merged middle, a reported zero
  # and a dichotomy.
  agd <- set_agd(data.frame(trt = "B", study = "S2",
                            c1 = c(10, 20, 5, 30), c2 = c(6, NA, 0, NA),
                            c3 = c(12, 9, 7, 25), c4 = c(8, 5, 4, NA),
                            x_mean = c(0.1, -0.2, 0.3, 0), x_sd = 1),
                 "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 16L,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd), verbose = FALSE
  ))
  f <- .ordered_stan_outcomes(dat)
  X_ipd <- as.matrix(dat$ipd$data["x"])
  X_int <- dat$integration_points
  stored <- as.matrix(dat$agd$data[paste0(".cat_", 1:4)])
  for (link in .ord_links) {
    d <- .ord_program_data(4L, link, X_ipd, f$y_ipd, X_int, f$r_agd,
                           f$reported)
    expect_identical(d$r_agd, f$r_agd)
    expect_identical(d$reported, f$reported)
    expect_identical(as.integer(d$n_agd), as.integer(dat$agd$data$.n))
    fit <- .ord_loaded(programs$mlumr_ordered, d)
    u <- c(-0.3, 0.4, 0.7, log(0.9), log(1.3))
    v <- rstan::constrain_pars(fit, u)
    gap <- diff(as.numeric(v$cut[1L, ]))
    want_agd <- vapply(seq_len(nrow(stored)), function(k) {
      eta <- v$mu[2L] + drop(matrix(X_int[k, , ], ncol = 1L) %*% v$beta[1L, ])
      .ordered_row_loglik(stored[k, ], eta, gap, link)
    }, numeric(1))
    want_ipd <- .ordered_patient_loglik(dat$ipd$data$.outcome,
                                        v$mu[1L] + drop(X_ipd %*% v$beta[1L, ]),
                                        gap, link)
    expect_true(.ord_close(v$log_lik_agd, want_agd),
                label = paste(link, "aggregate rows"))
    expect_true(.ord_close(v$log_lik_ipd, want_ipd),
                label = paste(link, "patients"))
  }
})
