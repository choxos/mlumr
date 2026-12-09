test_that("default engine is rstan", {
  withr::local_options(list(mlumr.stan_engine = NULL))
  expect_equal(mlumr_engine(), "rstan")
})

test_that("setting engine to rstan works", {
  withr::local_options(list(mlumr.stan_engine = NULL))
  mlumr_engine("rstan")
  expect_equal(mlumr_engine(), "rstan")
})

test_that("setting engine to invalid value errors", {
  expect_error(mlumr_engine("jags"), "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(mlumr_engine("c"), "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(mlumr_engine(c("rstan", "cmdstanr")),
               "`engine` must be 'rstan' or 'cmdstanr'")
})

test_that("cmdstanr is not selected when it cannot be installed here", {
  withr::local_options(list(mlumr.stan_engine = "rstan"))
  local_mocked_bindings(.cmdstan_available = function() FALSE)
  expect_message(out <- mlumr_engine("cmdstanr"), "Engine unchanged \\(rstan\\)")
  expect_identical(out, "rstan")
  expect_identical(getOption("mlumr.stan_engine"), "rstan")
})

test_that("cmdstanr is selected once cmdstanr and CmdStan are available", {
  withr::local_options(list(mlumr.stan_engine = "rstan"))
  local_mocked_bindings(.cmdstan_available = function() TRUE)
  skip_if_not_installed("cmdstanr")
  expect_message(mlumr_engine("cmdstanr"), "set to: cmdstanr")
  expect_identical(mlumr_engine(), "cmdstanr")
})

test_that("get_engine returns option value", {
  withr::local_options(list(mlumr.stan_engine = "cmdstanr"))
  expect_equal(mlumr:::get_engine(), "cmdstanr")
})

test_that("get_engine rejects invalid option values", {
  withr::local_options(list(mlumr.stan_engine = "bad"))
  expect_error(mlumr:::get_engine(), "`engine` must be 'rstan' or 'cmdstanr'")
})


test_that("CmdStan output names do not repeat from one generator state", {
  set.seed(2026)
  state <- .Random.seed
  first <- mlumr:::.cmdstan_output_basename("mlumr_binary")
  set.seed(2026)
  second <- mlumr:::.cmdstan_output_basename("mlumr_binary")
  expect_false(identical(first, second))
  expect_true(all(startsWith(c(first, second), "mlumr_binary-")))
  # Naming a run must not move the caller's random number stream.
  expect_identical(.Random.seed, state)
})


# The arguments fit_cmdstanr() hands to `$sample()`, without CmdStan: the
# model object is a stand-in whose `$sample()` records its call and stops.
# `sample_formals` adds named formals to the stand-in, as a newer cmdstanr has.
cmdstan_sample_call <- function(sample_formals = list(), ...) {
  seen <- new.env()
  sample <- function(...) {
    seen$args <- as.list(sys.call())[-1L]
    stop("sample reached", call. = FALSE)
  }
  formals(sample) <- c(formals(sample), sample_formals)
  local_mocked_bindings(cmdstan_model = function(...) list(sample = sample),
                        .package = "cmdstanr")
  local_mocked_bindings(.cmdstanr_compile_dir = function(...) tempdir())
  expect_error(
    fit_cmdstanr("mlumr_binary", list(), chains = 1, iter = 20, warmup = 10,
                 seed = 2026, adapt_delta = 0.8, max_treedepth = 10,
                 refresh = 0, verbose = FALSE, ...),
    "sample reached"
  )
  seen$args
}

test_that("cmdstanr sampling keeps full precision by default", {
  skip_if_not_installed("cmdstanr")
  args <- cmdstan_sample_call(alist(sig_figs = NULL))
  expect_identical(args$sig_figs, 18)
})

test_that("a sig_figs passed to the cmdstanr sampler is used as given", {
  skip_if_not_installed("cmdstanr")
  args <- cmdstan_sample_call(alist(sig_figs = NULL), sig_figs = 6)
  expect_identical(sum(names(args) == "sig_figs"), 1L)
  expect_identical(args$sig_figs, 6)
})

test_that("a cmdstanr whose sampler has no sig_figs is not given one", {
  skip_if_not_installed("cmdstanr")
  args <- cmdstan_sample_call()
  expect_false("sig_figs" %in% names(args))
})


# ---- One definition of Rhat and the effective sample sizes ----------------

# Four chains of 100 draws, chain-major. The fourth chain of `a` is four times
# as wide: the classic split Rhat does not see that, the rank-normalized one
# does.
convergence_draws <- function() {
  withr::local_seed(2026)
  n <- 400L
  data.frame(a = stats::rnorm(n, 0, rep(c(1, 1, 1, 4), each = 100L)),
             `b[1]` = stats::rnorm(n), lp__ = stats::rnorm(n),
             check.names = FALSE)
}

# The stanfit rstan::sampling() would return for these draws.
stanfit_from_draws <- function(draws, chains = 4L) {
  n <- nrow(draws) %/% chains
  pars <- c("a", "b", "lp__")
  dims <- list(a = integer(0), b = 1L, lp__ = integer(0))
  samples <- lapply(seq_len(chains), function(k) {
    s <- as.list(draws[(k - 1L) * n + seq_len(n), , drop = FALSE])
    attr(s, "sampler_params") <- list(
      accept_stat__ = rep(0.9, n), treedepth__ = rep(3, n),
      n_leapfrog__ = rep(7, n), divergent__ = rep(0, n), energy__ = rep(1, n)
    )
    s
  })
  sim <- list(samples = samples, iter = n, thin = 1L, warmup = 0L,
              chains = chains, n_save = rep(n, chains),
              warmup2 = rep(0L, chains),
              permutation = rep(list(seq_len(n)), chains), pars_oi = pars,
              dims_oi = dims, fnames_oi = names(draws),
              n_flatnames = ncol(draws))
  methods::new(methods::getClass("stanfit", where = asNamespace("rstan")),
               model_name = "draws", model_pars = pars, par_dims = dims,
               mode = 0L, sim = sim, inits = list(),
               stan_args = lapply(seq_len(chains), function(k) {
                 list(chain_id = k)
               }),
               date = "", .MISC = new.env())
}

# The CmdStan fit cmdstanr's `$sample()` would return for these draws.
cmdstan_fit_from_draws <- function(draws, chains = 4L, file) {
  n <- nrow(draws) %/% chains
  df <- posterior::as_draws_df(cbind(
    draws, .chain = rep(seq_len(chains), each = n),
    .iteration = rep(seq_len(n), chains), .draw = seq_len(nrow(draws))
  ))
  list(
    output_files = function(...) file,
    return_codes = function() rep(0L, chains),
    draws = function(...) df,
    summary = function(variables = NULL, ...) {
      posterior::summarise_draws(df, ...)
    },
    diagnostic_summary = function(...) {
      list(num_divergent = rep(0L, chains),
           num_max_treedepth = rep(0L, chains))
    }
  )
}

test_that("both engines report rank-normalized Rhat and bulk and tail ESS", {
  skip_if_not_installed("posterior")
  skip_if_not_installed("cmdstanr")
  draws <- convergence_draws()
  file <- withr::local_tempfile(lines = "")
  local_mocked_bindings(sampling = function(...) stanfit_from_draws(draws),
                        .package = "rstan")
  local_mocked_bindings(
    cmdstan_model = function(...) {
      list(sample = function(...) cmdstan_fit_from_draws(draws, file = file))
    },
    .package = "cmdstanr"
  )
  local_mocked_bindings(.cmdstanr_compile_dir = function(...) tempdir())
  args <- list("mlumr_binary", list(), chains = 4, iter = 200, warmup = 100,
               seed = 2026, adapt_delta = 0.8, max_treedepth = 10,
               refresh = 0)
  rs <- do.call(fit_rstan, args)$summary_df
  cs <- do.call(fit_cmdstanr, c(args, verbose = FALSE))$summary_df
  cols <- c("Rhat", "n_eff", "ess_tail")
  expect_identical(rs$variable, names(draws))
  expect_identical(as.list(rs[cols]),
                   as.list(cs[match(rs$variable, cs$variable), cols]))
  a <- matrix(draws$a, ncol = 4L)
  expect_identical(rs$Rhat[1], posterior::rhat(a))
  expect_identical(rs$n_eff[1], posterior::ess_bulk(a))
  expect_identical(rs$ess_tail[1], posterior::ess_tail(a))
  # The wide chain fails a 1.01 rule, which rstan's classic split Rhat passed.
  expect_gt(rs$Rhat[1], 1.05)
})

test_that("without posterior, rstan's own functions give the same diagnostics", {
  skip_if_not_installed("posterior")
  draws <- convergence_draws()
  chains <- rep(1:4, each = 100L)
  sdf <- data.frame(variable = c(names(draws), "not_drawn"))
  with_posterior <- .add_convergence_columns(sdf, draws, chains)
  local_mocked_bindings(.posterior_available = function() FALSE)
  without <- .add_convergence_columns(sdf, draws, chains)
  # Two implementations of one definition: they agree to about four digits.
  expect_equal(without, with_posterior, tolerance = 1e-3)
  expect_true(all(is.na(with_posterior[4L, c("n_eff", "ess_tail", "Rhat")])))
})

test_that("draws without an equal-chain layout have no diagnostics", {
  skip_if_not_installed("posterior")
  draws <- convergence_draws()
  sdf <- data.frame(variable = names(draws))
  for (ids in list(NULL, rep(1L, 19L), c(rep(1L, 150), rep(2L, 250)))) {
    out <- .add_convergence_columns(sdf, draws, ids)
    expect_true(all(is.na(out[c("n_eff", "ess_tail", "Rhat")])))
  }
  # Interleaved labels are put back in chain order before the layout.
  ids <- rep(1:4, each = 100L)
  shuffle <- c(matrix(seq_len(400L), 4L, byrow = TRUE))
  expect_identical(.add_convergence_columns(sdf, draws[shuffle, ], ids[shuffle]),
                   .add_convergence_columns(sdf, draws, ids))
})


test_that("two fits of one program after the same set.seed() keep their own output", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if_not(cmdstan_is_usable(), "CmdStan not available")

  set.seed(2026)
  n <- 50
  x1 <- rbinom(n, 1, 0.5)
  y <- rbinom(n, 1, plogis(-0.5 + 0.8 * x1))
  ipd <- set_ipd(data.frame(trt = "A", outcome = y, x1 = x1),
                 "trt", "outcome", "x1")
  agd <- set_agd(data.frame(trt = "B", n_total = 100, n_events = 35,
                            x1_mean = 0.4),
                 "trt", outcome_n = "n_total", outcome_r = "n_events",
                 cov_means = "x1_mean")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))
  short_fit <- function(model) {
    # The SPFA and the relaxed model are one Stan program, and the generator
    # state at the start of each fit is the same.
    set.seed(2026)
    suppressWarnings(mlumr(dat, model = model, engine = "cmdstanr", chains = 1,
                           iter = 40, warmup = 20, refresh = 0, seed = 2026,
                           verbose = FALSE))
  }
  spfa <- short_fit("spfa")
  relaxed <- short_fit("relaxed")
  spfa_files <- spfa$stanfit$output_files()
  relaxed_files <- relaxed$stanfit$output_files()
  expect_length(intersect(spfa_files, relaxed_files), 0L)

  # cmdstanr deletes a run's files when the fit object is collected; the other
  # fit must still be readable.
  rm(spfa)
  gc()
  expect_true(all(file.exists(relaxed_files)))
  expect_gt(nrow(relaxed$stanfit$draws(variables = "mu", format = "df")), 0L)
})


test_that("cmdstanr backend fits a model end-to-end", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if_not(cmdstan_is_usable(), "CmdStan not available")

  set.seed(2026)
  n <- 50
  x1 <- rbinom(n, 1, 0.5)
  y <- rbinom(n, 1, plogis(-0.5 + 0.8 * x1))
  ipd_df <- data.frame(trt = "A", outcome = y, x1 = x1)
  agd_df <- data.frame(trt = "B", n_total = 100, n_events = 35, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)
  dat <- add_integration(dat, n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))

  fit <- mlumr(dat, model = "spfa", engine = "cmdstanr",
               chains = 2, iter = 500, warmup = 250, refresh = 0, seed = 2026)

  expect_s3_class(fit, "mlumr_fit")
  expect_equal(fit$family, "binomial")
  expect_equal(fit$engine, "cmdstanr")
  expect_true("mu_index" %in% names(fit$draws))
  expect_true("variable" %in% names(fit$summary))
  expect_true("mean" %in% names(fit$summary))
  expect_true("Rhat" %in% names(fit$summary))
  expect_true(is.numeric(fit$diagnostics$n_divergent))
  expect_true(is.numeric(fit$diagnostics$n_max_treedepth))
  expect_false(file.exists(file.path("inst", "stan", "mlumr_binary")))

  # se_mean is the Monte Carlo SE of the mean of the draws, chain by chain;
  # a risk ratio is skewed, where a rank-normalized ESS would misstate it.
  # The native fit keeps the Stan program's names for these two.
  vars <- c("mu_index", "rr_index")
  native <- c("mu[1]", "rr[1]")
  arr <- fit$stanfit$draws(variables = native)
  expected <- vapply(native, function(v) {
    posterior::mcse_mean(posterior::extract_variable_matrix(arr, v))
  }, numeric(1))
  got <- fit$summary$se_mean[match(vars, fit$summary$variable)]
  expect_equal(got, unname(expected))
})


test_that("cmdstanr draws carry more digits than CmdStan writes by default", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if_not(cmdstan_is_usable(), "CmdStan not available")
  withr::local_options(list(mlumr.stan_engine = "cmdstanr"))

  set.seed(2026)
  n <- 50
  x1 <- rbinom(n, 1, 0.5)
  y <- rbinom(n, 1, plogis(-0.5 + 0.8 * x1))
  ipd <- set_ipd(data.frame(trt = "A", outcome = y, x1 = x1),
                 "trt", "outcome", "x1")
  agd <- set_agd(data.frame(trt = "B", n_total = 100, n_events = 35,
                            x1_mean = 0.4),
                 "trt", outcome_n = "n_total", outcome_r = "n_events",
                 cov_means = "x1_mean")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))
  fit <- suppressWarnings(mlumr(dat, model = "spfa", chains = 1, iter = 40,
                                warmup = 20, refresh = 0, seed = 2026,
                                verbose = FALSE))
  expect_identical(fit$engine, "cmdstanr")
  # CmdStan's own default writes 6 significant digits before 2.37 and 8 since,
  # which would make every draw equal to its rounding to 10.
  x <- fit$draws$mu_index
  expect_gt(length(x), 0L)
  expect_true(any(abs(x - signif(x, 10)) > 1e-13 * abs(x)))
})
