# check_binomial2(): the rows of the two-parameter binomial and of the
# two-moment count model, rebuilt draw by draw from a fit's design and draws.

# A fit of one aggregate row of `n` patients and `r` events, one covariate at
# the points `x`, and draws of the intercept and the slope.
.row_fit <- function(lik, n, r, x, mu, beta, counts = NULL) {
  n_int <- length(x)
  sd <- list(n_agd = n, r_agd = r, X_int = array(x, c(1L, n_int, 1L)),
             n_int = n_int, n_cov = 1L, n_mu = 1L, n_slope = 1L, mu_agd = 1L,
             slope_of_mu = 1L, pop_agd = 1L,
             weighted = as.integer(!is.null(counts)),
             stratified = as.array(as.integer(!is.null(counts))),
             c_int = if (is.null(counts)) {
               matrix(integer(0), 0L, n_int)
             } else {
               matrix(as.integer(counts), 1L)
             })
  draws <- data.frame(mu, beta)
  names(draws) <- c("mu[1]", "beta[1,1]")
  structure(list(stan_data = sd, draws = draws, family = "binomial",
                 link = "logit", model = "spfa", layout = list(),
                 likelihood = c(ipd = "binomial", agd = lik)),
            class = c("mlumr_fit", "list"))
}

test_that("other likelihoods have nothing to check", {
  fit <- .row_fit("binomial", 10, 3, c(-1, 1), 0, 1)
  expect_identical(check_binomial2(fit)$status, "not applicable")
  surv <- structure(list(likelihood = c(ipd = "survival", agd = "survival")),
                    class = c("mlumr_fit", "list"))
  expect_identical(check_binomial2(surv)$status, "not applicable")
  expect_silent(.warn_flagged_rows(surv))
})

test_that("two-parameter binomial rows report missing and zero probability", {
  # Equal risks (slope 0), a strong spread at n = 5, and r = n with a spread.
  fit <- .row_fit("binomial2", 5, 2, c(-3, 3), c(0, 0), c(0, 2))
  rows <- check_binomial2(fit)$rows
  # The second draw: risks .0025 and .9975, n* = 5 * .25 / .4975.
  p <- stats::plogis(c(-6, 6))
  n_star <- 5 * mean(p)^2 / mean(p^2)
  q <- mean(p^2) / mean(p)
  m <- stats::pbeta(q, floor(n_star) + 1, n_star - floor(n_star))
  expect_gt(m, 0.01)
  expect_identical(rows$missing_share, 0.5)
  expect_identical(rows$zero_share, 0)
  full <- .row_fit("binomial2", 5, 5, c(-3, 3), c(0, 0), c(0, 2))
  expect_identical(check_binomial2(full)$rows$zero_share, 0.5)
  expect_identical(.flagged_rows(check_binomial2(full)), 1L)
})

test_that("moment rows report the draws at the floor", {
  # Two patients; one point far above fifteen others. Slopes of either sign
  # put the variance below the floor; a slope of 0 gives equal risks.
  x <- c(200, rep(-200, 15))
  fit <- .row_fit("binomial_moments", 2, 0, x, c(0, 0, 0), c(1, -1, 0))
  rows <- check_binomial2(fit)$rows
  expect_equal(rows$floor_share, 2 / 3)
  # mu = 2 / 16, so the floor is h (1 - h) = 7 / 64 and V is near 0.
  expect_equal(rows$max_deficit, 7 / 64, tolerance = 1e-12)
  out <- capture.output(print(check_binomial2(fit)))
  expect_match(paste(out, collapse = "\n"), "cannot show")
  expect_warning(.warn_flagged_rows(fit), "row 1.*binomial_moments")
})

test_that("the floor check reads the slack of small risks without cancellation", {
  # Two patients: the slack V - h (1 - h) is 2 p1 p2 below one expected
  # event, far below the rounding of V when both risks are small or one
  # is near one.
  for (eta in list(c(-21, -31), c(10, -30), -c(40, 80))) {
    lp <- list(event = matrix(stats::plogis(eta, log.p = TRUE), 1L),
               nonevent = matrix(stats::plogis(-eta, log.p = TRUE), 1L))
    expect_equal(.moments_slack(lp, c(0.5, 0.5), 2),
                 2 * prod(stats::plogis(eta)), tolerance = 1e-12)
  }
  # Above one expected event the slack is 2 q1 q2. At logits 40 and 80 the
  # mean 2 - q1 - q2 rounds to 2, whose floor is not the mean's whole part.
  eta <- c(40, 80)
  lp <- list(event = matrix(stats::plogis(eta, log.p = TRUE), 1L),
             nonevent = matrix(stats::plogis(-eta, log.p = TRUE), 1L))
  expect_equal(.moments_slack(lp, c(0.5, 0.5), 2),
               2 * prod(stats::plogis(-eta)), tolerance = 1e-12)
})

test_that("a check without the draws it needs is unavailable", {
  fit <- .row_fit("binomial_moments", 2, 0, c(-1, 1), 0, 1)
  fit$draws[["beta[1,1]"]] <- NULL
  chk <- check_binomial2(fit)
  expect_identical(chk$status, "unavailable")
  expect_match(chk$reason, "beta\\[1,1\\]")
  expect_silent(.warn_flagged_rows(fit))
})

test_that("a reference fit is read on its own draws after its rows match", {
  x <- c(200, rep(-200, 15))
  fit <- .row_fit("binomial_moments", 2, 0, x, c(0, 0), c(0, 0))
  ref <- .row_fit("binomial", 2, 0, x, c(0, 0), c(1, 1))
  chk <- check_binomial2(fit, reference = ref)
  expect_identical(chk$rows$floor_share, 0)
  expect_identical(chk$rows$reference_floor_share, 1)
  other <- .row_fit("binomial", 2, 1, x, 0, 1)
  expect_error(check_binomial2(fit, reference = other), "`r_agd`")
  # A reference that lists the same strata in the other order reads its own
  # weights: the same patients give the same shares.
  fit <- .row_fit("binomial2", 10, 5, c(-3, 3), 0, 2, counts = c(9, 1))
  ref <- .row_fit("binomial", 10, 5, c(3, -3), 0, 2, counts = c(1, 9))
  chk <- check_binomial2(fit, reference = ref)
  expect_identical(chk$rows$reference_zero_share, chk$rows$zero_share)
  expect_identical(chk$rows$reference_missing_share, chk$rows$missing_share)
  # Other counts on the same points, or a size one patient larger, are other
  # rows.
  moved <- .row_fit("binomial", 10, 5, c(-3, 3), 0, 2, counts = c(5, 5))
  expect_error(check_binomial2(fit, reference = moved), "`profiles`")
  big <- .row_fit("binomial2", 1e9, 5, c(-3, 3), 0, 2)
  bigger <- .row_fit("binomial", 1e9 + 1, 5, c(-3, 3), 0, 2)
  expect_error(check_binomial2(big, reference = bigger), "`n_agd`")
})

test_that("an imputed fit averages its imputations", {
  x <- c(200, rep(-200, 15))
  mi <- structure(list(fits = list(
    .row_fit("binomial_moments", 2, 0, x, c(0, 0), c(1, 1)),
    .row_fit("binomial_moments", 2, 0, x, c(0, 0), c(0, 0))
  )), class = "mlumr_mi_fit")
  expect_identical(check_binomial2(mi)$rows$floor_share, 0.5)
})

test_that("a stratified moment row below its floor stops the fit", {
  # Whole strata cannot fall below the floor; counts that do not sum to the
  # row's patients can, and are a gross error.
  fit <- .row_fit("binomial_moments", 3, 1, c(200, -200), 0, 1,
                  counts = c(1, 1))
  expect_error(.stop_on_strata_deficit(fit), "row 1")
  ok <- .row_fit("binomial_moments", 2, 1, c(200, -200), 0, 1,
                 counts = c(1, 1))
  expect_silent(.stop_on_strata_deficit(ok))
  # A check that cannot run says so by row and keeps the fit.
  unsaved <- fit
  unsaved$draws[["beta[1,1]"]] <- NULL
  expect_warning(out <- .stop_on_strata_deficit(unsaved),
                 "row 1 .*could not run.*`beta\\[1,1\\]`")
  expect_false(out)
  broken <- fit
  broken$stan_data$X_int <- array(1, c(1L, 3L, 1L))
  expect_warning(out <- .stop_on_strata_deficit(broken),
                 "could not run after sampling: The calculation failed")
  expect_false(out)
})

test_that("summary() names the flagged rows in one line", {
  x <- c(200, rep(-200, 15))
  fit <- .row_fit("binomial_moments", 2, 0, x, 0, 1)
  expect_identical(capture.output(.cat_binomial2_line(fit)),
                   "  Rows flagged by check_binomial2(): 1")
  clean <- .row_fit("binomial_moments", 2, 0, x, 0, 0)
  expect_identical(capture.output(.cat_binomial2_line(clean)), character(0))
})

test_that("a comparison names the fits with flagged rows", {
  x <- c(200, rep(-200, 15))
  flagged <- .row_fit("binomial_moments", 2, 0, x, 0, 1)
  clean <- .row_fit("binomial_moments", 2, 0, x, 0, 0)
  expect_message(.note_flagged_rows(list(flagged, clean), c("a", "b")),
                 "^a has binary aggregate rows flagged")
  expect_no_message(.note_flagged_rows(list(clean, clean), c("a", "b")))
})

test_that("fits built by mlumr() are checked, not left unavailable", {
  # The program's variables do not depend on the code of the rows, and the
  # compiled program may predate codes 5 and 6, so it is asked under code 1.
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stan_data$agd_family <- 1L
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  fit <- function(dat, ...) {
    suppressWarnings(mlumr(dat, agd_likelihood = "binomial_moments", ...,
                           chains = 1, iter = 2, warmup = 1, seed = 2026,
                           refresh = 0, verbose = FALSE))
  }
  src <- .strata_sources()
  src$agd$data$male_mean[2L] <- 1
  binary <- .strata_integrate(combine_data(
    src$ipd, suppressWarnings(set_strata(src$agd, .strata_table()))
  ))
  network <- .sim_several("binomial", "hierarchical")$data
  fits <- list(
    binary = fit(binary),
    count = fit(.mixed_data("poisson", "binomial")),
    network = fit(network, model = "relaxed", relax = "x1",
                  slope_class = c(A = "k1", B = "k2", C = "k2"),
                  intercepts = "hierarchical",
                  prior_het = prior_normal(0, 0.5))
  )
  expect_false(is.null(fits$network$layout))
  for (nm in names(fits)) {
    chk <- check_binomial2(fits[[nm]])
    expect_identical(chk$status, "checked", label = nm)
    expect_identical(nrow(chk$rows), length(fits[[nm]]$stan_data$r_agd),
                     label = nm)
  }
  # A reference on other points is refused by name, not by an index error.
  other <- fits$binary
  other$stan_data$n_int <- other$stan_data$n_int + 1L
  expect_error(check_binomial2(fits$binary, reference = other), "`n_int`")
})
