# The Stan include of the ordered likelihood, compiled in a small program of
# its own (no package program uses it yet). Gradients are read by CmdStan's
# `diagnose test=gradient`, which runs in the compiled executable: cmdstanr's
# model methods would load a second TBB into this session. Values are
# compared with R/ordered.R through rstan::expose_stan_functions().

ordered_probe_code <- paste(
  "functions {",
  "#include include/ordered_functions.stan",
  "}",
  "data { int mode; int link; real d; real scale; }",
  "parameters { real x; }",
  "model {",
  "  real v;",
  "  if (mode == 1) v = ordered_interval_lprob(x, d, link);",
  "  else if (mode == 2) v = ordered_log_exceed(x, link);",
  "  else {",
  "    // Points x and 50, cut points 0 and 1, one patient in category 2.",
  "    vector[2] eta = [x, 50]';",
  "    v = ordered_row_lpmf({0, 1, 0} | {1, 1, 1}, eta, rep_vector(0, 2),",
  "                         [0, 1]', [1]', link);",
  "  }",
  "  target += scale * v;",
  "}",
  sep = "\n"
)

ordered_probe_model <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    file <- file.path(tempdir(), "mlumr-ordered-probe.stan")
    writeLines(ordered_probe_code, file)
    mod <- tryCatch(
      cmdstanr::cmdstan_model(file, include_paths = stan_source_path(),
                              quiet = TRUE),
      error = function(e) e
    )
    if (inherits(mod, "error")) {
      skip(paste("CmdStan could not build the probe:", conditionMessage(mod)))
    }
    cached <<- mod
    mod
  }
})

# The model gradient and log density at x, or a failure naming the run.
# CmdStan prints both to six significant figures, so comparisons use a
# relative tolerance of 5e-6.
ordered_diagnose <- function(mod, data, x) {
  out <- utils::capture.output(
    run <- tryCatch(
      suppressWarnings(mod$diagnose(data = data, init = list(list(x = x)),
                                    seed = 2026, error = 1e-2)),
      error = function(e) e
    )
  )
  if (inherits(run, "error")) {
    fail(paste0("diagnose failed at x = ", x, ": ", conditionMessage(run),
                "\n", paste(utils::tail(out, 8L), collapse = "\n")))
    return(NULL)
  }
  list(grad = run$gradients()$model[1L], lp = run$lp())
}

test_that("the probit interval has the right derivative where log CDF differences do not", {
  skip_on_cran()
  skip_if(!cmdstan_is_usable(), "CmdStan is not usable here")
  mod <- ordered_probe_model()
  # At d = 1e-6 the interval is phi(m) d to first order, so the derivative in
  # x is -m: 3.9 sqrt(2) and 2.1 sqrt(2). The difference of two
  # std_normal_lcdf() calls returns -37.1 and -43.4 at these points.
  for (k in c(3.9, 2.1)) {
    x <- -k * sqrt(2) + 5e-7
    res <- ordered_diagnose(mod, list(mode = 1L, link = 2L, d = 1e-6,
                                      scale = 1), x)
    if (is.null(res)) next
    # CmdStan prints six significant figures here.
    expect_equal(res$grad, k * sqrt(2), tolerance = 5e-6,
                 label = paste("probit gradient at", k))
  }
})

test_that("cloglog terms keep finite gradients beyond the overflow of exp()", {
  skip_on_cran()
  skip_if(!cmdstan_is_usable(), "CmdStan is not usable here")
  mod <- ordered_probe_model()
  # The exceedance at a predictor of 710: log1m_exp(-exp(x)) is 0 with a NaN
  # gradient there.
  res <- ordered_diagnose(mod, list(mode = 2L, link = 3L, d = 1, scale = 1),
                          710)
  if (!is.null(res)) {
    expect_identical(res$grad, 0)
  }
  # A middle category at x = -750, d = 1: log P = -750 + log(1 - e^-1), and
  # the derivative in x is 1 to double precision.
  res <- ordered_diagnose(mod, list(mode = 1L, link = 3L, d = 1, scale = 1),
                          -750)
  if (!is.null(res)) {
    expect_equal(res$lp, -750 + log(-expm1(-1)), tolerance = 5e-6)
    expect_equal(res$grad, 1, tolerance = 5e-6)
  }
})

test_that("a row averages category probabilities, not tails", {
  skip_on_cran()
  skip_if(!cmdstan_is_usable(), "CmdStan is not usable here")
  mod <- ordered_probe_model()
  # Points -50 and 50 with cut points 0 and 1: the middle category's mean
  # probability is 2.266669e-22 (log -49.84), which a difference of the two
  # averaged tails returns as 0.
  p <- function(x) {
    if (x < 0) stats::plogis(x) - stats::plogis(x - 1)
    else stats::plogis(1 - x) - stats::plogis(-x)
  }
  dp <- stats::dlogis(-50) - stats::dlogis(-51)
  res <- ordered_diagnose(mod, list(mode = 3L, link = 1L, d = 1, scale = 1),
                          -50)
  if (!is.null(res)) {
    expect_equal(res$lp, log((p(-50) + p(50)) / 2), tolerance = 5e-6)
    expect_equal(res$lp, -49.84, tolerance = 1e-4)
    expect_equal(res$grad, dp / (p(-50) + p(50)), tolerance = 5e-6)
  }
})

test_that("the Stan functions give the values of the R likelihood", {
  skip_on_cran()
  stan_dir <- stan_source_path()
  code <- paste("functions {", "#include include/ordered_functions.stan", "}",
                sep = "\n")
  env <- new.env()
  built <- tryCatch(
    suppressWarnings(rstan::expose_stan_functions(
      rstan::stanc(model_code = code, isystem = stan_dir,
                   allow_undefined = TRUE),
      env = env
    )),
    error = function(e) e
  )
  if (inherits(built, "error")) {
    skip(paste("rstan could not expose the functions:",
               conditionMessage(built)))
  }
  set.seed(2026)
  for (li in 1:3) {
    link <- c("logit", "probit", "cloglog")[li]
    x <- c(stats::runif(40, -30, 30), -5, 0.3)
    d <- c(10^stats::runif(40, -12, 1), 1, 1e-9)
    stan_v <- mapply(env$ordered_interval_lprob, x, d, li)
    r_v <- .ordered_log_interval(x, d, link)
    expect_lt(max(abs(stan_v - r_v) / pmax(abs(r_v), 1)), 1e-13,
              label = paste(link, "interval"))
    z <- stats::runif(40, -30, 30)
    expect_lt(max(abs(vapply(z, env$ordered_log_exceed, 0, li) -
                        .ordered_log_exceed(z, link)) /
                    pmax(abs(.ordered_log_exceed(z, link)), 1)), 1e-13,
              label = paste(link, "exceedance"))
    expect_lt(max(abs(vapply(z, env$ordered_log_below, 0, li) -
                        .ordered_log_below(z, link)) /
                    pmax(abs(.ordered_log_below(z, link)), 1)), 1e-13,
              label = paste(link, "below"))
    eta <- stats::rnorm(10, 0, 3)
    w <- stats::runif(10)
    w[2] <- 0
    gap <- c(0.4, 1e-7, 1.2)
    cut <- c(0, cumsum(gap))
    counts <- c(4, NA, 0, 7, NA)
    expect_equal(
      env$ordered_row_lpmf(c(4L, 0L, 0L, 7L, 0L), c(1L, 0L, 1L, 1L, 0L), eta,
                           log(w), cut, gap, li),
      .ordered_row_loglik(counts, eta, gap, link, w), tolerance = 1e-13,
      label = paste(link, "row")
    )
    lm <- .ordered_log_category_mass(eta, gap, link, w)
    stan_lm <- env$ordered_log_category_mass(eta, log(w), cut, gap, li)
    expect_equal(stan_lm, lm$log_mass, tolerance = 1e-13)
    expect_equal(env$ordered_log_exceed_from_mass(stan_lm), lm$log_exceed,
                 tolerance = 1e-13)
    expect_equal(env$ordered_log_below_from_mass(stan_lm), lm$log_below,
                 tolerance = 1e-13)
    for (y in 1:5) {
      expect_equal(env$ordered_patient_lpmf(y, 0.7, cut, gap, li),
                   .ordered_patient_loglik(y, 0.7, gap, link),
                   tolerance = 1e-13)
    }
    # Two categories: the binary model, with no gaps.
    e2 <- c(-1.2, 0.4, 2)
    expect_equal(env$ordered_patient_lpmf(2L, 0.4, 0, numeric(0), li),
                 .ordered_patient_loglik(2L, 0.4, numeric(0), link),
                 tolerance = 1e-13)
    expect_equal(env$ordered_row_lpmf(c(6L, 9L), c(1L, 1L), e2, rep(0, 3), 0,
                                      numeric(0), li),
                 .ordered_row_loglik(c(6, 9), e2, numeric(0), link),
                 tolerance = 1e-13)
    lm2 <- env$ordered_log_category_mass(e2, rep(0, 3), 0, numeric(0), li)
    expect_equal(lm2, .ordered_log_category_mass(e2, numeric(0), link)$log_mass,
                 tolerance = 1e-13)
    expect_equal(env$ordered_log_exceed_from_mass(lm2), lm2[2],
                 tolerance = 1e-15)
    expect_equal(env$ordered_log_below_from_mass(lm2), lm2[1],
                 tolerance = 1e-15)
    for (n_cat in 2:7) {
      g <- 10^stats::runif(n_cat - 2L, -2, 0.5)
      expect_equal(env$ordered_dirichlet_gap_lpdf(g, li),
                   .ordered_dirichlet_gap_logdens(g, link), tolerance = 1e-12,
                   label = paste(link, n_cat, "gap prior"))
    }
  }
})
