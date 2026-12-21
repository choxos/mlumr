# Slopes not identified as a set: the count of what a slope group's rows
# report against the unknowns only they reach, the refusal of mlumr() and
# its override, and the report of check_identification().

.is_rows <- data.frame(study = "S3", x_mean = c(0.13, 0.71), x_sd = 1,
                       z_mean = c(-0.37, 0.29), z_sd = 1)

test_that("two rows of one intercept cannot determine two slopes together", {
  dat <- .ic_data("binomial", .is_rows)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "treatment")
  sets <- .deficient_sets(dat, lay)
  expect_identical(nrow(sets), 1L)
  expect_identical(sets$label, "C")
  expect_identical(sets$covariates, "x, z")
  expect_identical(c(sets$observables, sets$nuisance_rank, sets$slopes,
                     sets$deficiency), c(2L, 1L, 2L, 1L))
  expect_identical(sets$proof, "count")
  # The per-slope verdicts are those of the table without the finding.
  tab <- .identification_table(dat, lay, NULL)
  expect_true(all(is.na(tab$identified[tab$label %in% "C"])))
  # The information of the rows has at most two directions for the
  # intercept and the two slopes at every value, at zero included.
  set.seed(2026)
  for (zero in c(TRUE, FALSE)) {
    beta <- if (zero) rep(0, lay$n_slope_par) else
      stats::runif(lay$n_slope_par, 0.4, 1.2)
    a <- .oi_mean_jacobian(dat, lay, "binomial",
                           stats::rnorm(lay$n_mu), beta)
    c_rows <- nrow(a) - 1:0
    expect_lte(qr(a[c_rows, , drop = FALSE])$rank, 2L)
  }
})

test_that("a member identified on its own is named, the count unchanged", {
  dat <- .ic_data("binomial", .is_rows)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "treatment")
  tab <- .identification_table(dat, lay, NULL)
  expect_identical(.deficient_sets(dat, lay, tab)$identified_alone, "")
  x_c <- tab$label %in% "C" & tab$covariate == "x"
  tab$identified[x_c] <- TRUE
  sets <- .deficient_sets(dat, lay, tab)
  expect_identical(sets$identified_alone, "x")
  expect_identical(sets$deficiency, 1L)
  expect_match(.deficient_set_text(sets[1L, ]),
               "(the slope of `x` is identified on its own, so the shortfall falls on the others)",
               fixed = TRUE)
})

test_that("the wording speaks of the information and the set, not of values", {
  dat <- .ic_data("binomial", .is_rows)
  out <- paste(capture.output(check_identification(
    dat, model = "relaxed", intercepts = "treatment"
  )), collapse = " ")
  expect_match(out, "NOT IDENTIFIED AS A SET: group C")
  expect_match(out, "short\\s+by\\s+at\\s+least\\s+1\\s+direction\\s+at\\s+every")
  expect_match(out, "cannot\\s+be\\s+determined\\s+together")
  expect_false(grepl("not identified at any value", out, fixed = TRUE))
  # A singular point: a row symmetric about the origin reports
  # (cosh(b) + cosh(c)) / 2, one number for two slopes, which equals 1 only
  # at b = c = 0, so both are unique there although the set is short and
  # the gradient of what the row reports vanishes.
  ratio <- function(b, c) (cosh(b) + cosh(c)) / 2
  g <- expand.grid(b = seq(-1, 1, by = 0.05), c = seq(-1, 1, by = 0.05))
  hits <- g[abs(ratio(g$b, g$c) - 1) < 1e-12, ]
  expect_identical(nrow(hits), 1L)
  expect_identical(c(sinh(0), sinh(0)) / 2, c(0, 0))
  target <- ratio(0.6, 0.3)
  bs <- seq(0, 0.6, by = 0.1)
  cs <- acosh(2 * target - cosh(bs))
  expect_lt(max(abs(ratio(bs, cs) - target)), 1e-12)
})

test_that("mlumr() refuses a deficient set unless it is allowed", {
  skip_if_not_installed("rstan")
  dat <- .ic_data("binomial", .is_rows)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(suppressMessages(.several_fit(dat, model = "relaxed",
                                             intercepts = "treatment")),
               "not identified as a set: group C")
  expect_error(suppressMessages(.several_fit(dat, model = "relaxed",
                                             intercepts = "treatment")),
               "allow_unidentified = \"set\"", fixed = TRUE)
  expect_warning(fit <- suppressMessages(.several_fit(
    dat, model = "relaxed", intercepts = "treatment",
    allow_unidentified = "set"
  )), "not identified as a set, because allow_unidentified includes")
  expect_identical(fit$allow_unidentified, "set")
  expect_identical(nrow(fit$layout$deficient_sets), 1L)
  expect_true(any(grepl("NOT IDENTIFIED AS A SET",
                        capture.output(summary(fit)), fixed = TRUE)))
  # Refits replay the override, and callers cannot change it through `...`.
  expect_identical(.refit_args(fit, verbose = FALSE)$allow_unidentified,
                   "set")
  expect_true("allow_unidentified" %in% .refit_protected)
  # check_resolution() rebuilds the fit's data without judging it again.
  expect_no_warning(rebuilt <- .resolution_stan_data(fit, fit$data))
  expect_identical(.resolution_fields_differ(rebuilt, fit$stan_data),
                   character(0))
  # A fit's report uses its own decision.
  res <- check_identification(fit, verbose = FALSE)
  expect_identical(res$allow_unidentified, "set")
  expect_error(check_identification(fit, allow_unidentified = "set"),
               "determined by the fitted object")
  # Bad values, and two-treatment data, are refused.
  expect_error(suppressMessages(.several_fit(dat, model = "relaxed",
                                             allow_unidentified = "all")),
               "`allow_unidentified` takes")
})

test_that("a private dispersion is counted, a shared one is held fixed", {
  # Poisson patients and negative binomial rows: one row of C reports its
  # mean and its size for its intercept and two slopes. When C's row is the
  # only negative binomial row, the dispersion is C's alone and takes one
  # of the two numbers; with a row of D beside it, it is shared and held
  # fixed.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), z = stats::rnorm(2L * n),
                    y = stats::rpois(2L * n, 2), E = 1)
  build <- function(trt) {
    agd <- data.frame(trt = trt, study = paste0("S", 2L + seq_along(trt)),
                      x_mean = 0.2, x_sd = 1, z_mean = -0.1, z_sd = 1,
                      n = 100L, r = 150L, E = 100)
    suppressWarnings(suppressMessages(add_integration(
      combine_data(
        set_ipd(ipd, "trt", "y", c("x", "z"), family = "poisson",
                study = "study", exposure = "E"),
        set_agd(agd, "trt", family = "negbinomial", outcome_n = "n",
                outcome_r = "r", outcome_E = "E",
                cov_means = c("x_mean", "z_mean"),
                cov_sds = c("x_sd", "z_sd"), study = "study")
      ),
      n_int = 16L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
      z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
    )))
  }
  private <- build("C")
  lay <- .layout_skeleton(private, model = "relaxed")
  sets <- .deficient_sets(private, lay)
  expect_identical(c(sets$observables, sets$nuisance_rank,
                     sets$deficiency), c(2L, 2L, 2L))
  shared <- build(c("C", "D"))
  sets <- .deficient_sets(shared, .layout_skeleton(shared, model = "relaxed"))
  c_set <- sets[sets$label == "C", ]
  expect_identical(c(c_set$observables, c_set$nuisance_rank,
                     c_set$deficiency), c(2L, 1L, 1L))
  # The information of means and sizes, the dispersion a nuisance: C's
  # slopes inform at most n - d directions at generic values.
  informed <- function(dat, d) {
    lay <- .layout_skeleton(dat, model = "relaxed")
    set <- .deficient_sets(dat, lay)
    cols <- set$parameters[[which(set$label == "C")]]
    a <- .oi_nb_jacobian(dat, lay, stats::rnorm(lay$n_mu, 0, 0.5),
                         stats::runif(lay$n_slope_par, 0.4, 1.2),
                         patients_nb = FALSE)
    rk <- function(m) {
      s <- svd(m, 0L, 0L)$d
      sum(s > 1e-9 * max(s))
    }
    slope_cols <- ncol(a) - lay$n_slope_par + cols
    expect_lte(rk(a) - rk(a[, -slope_cols, drop = FALSE]), 2L - d)
  }
  informed(private, 2L)
  informed(shared, 1L)
})

test_that("without patients the dispersion belongs to the rows", {
  # Two negative binomial rows alone, one slope group: two means and two
  # sizes for two intercepts, two slopes and the dispersion.
  agd <- data.frame(trt = c("A", "B"), study = c("S1", "S2"),
                    x_mean = c(0.2, -0.4), x_sd = 1, z_mean = c(-0.1, 0.5),
                    z_sd = 1, n = 100L, r = c(150L, 180L), E = 100)
  build <- function(agd) {
    suppressWarnings(suppressMessages(add_integration(
      combine_data(agd = set_agd(
        agd, "trt", family = "negbinomial", outcome_n = "n",
        outcome_r = "r", outcome_E = "E", cov_means = c("x_mean", "z_mean"),
        cov_sds = c("x_sd", "z_sd"), study = "study"
      )),
      n_int = 16L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
      z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
    )))
  }
  dat <- build(agd)
  lay <- .layout_skeleton(dat, model = "spfa")
  sets <- .deficient_sets(dat, lay)
  expect_identical(c(sets$observables, sets$nuisance_rank, sets$slopes,
                     sets$deficiency), c(4L, 3L, 2L, 1L))
  # The information of the means and sizes agrees at generic values.
  set.seed(2026)
  a <- .oi_nb_jacobian(dat, lay, stats::rnorm(lay$n_mu, 0, 0.5),
                       stats::runif(lay$n_slope_par, 0.4, 1.2),
                       patients_nb = FALSE)
  expect_lt(qr(a)$rank, ncol(a))
  # A third row adds two numbers for one intercept, which is enough.
  more <- build(rbind(agd, transform(agd[1L, ], trt = "C", study = "S3",
                                     x_mean = 0.7, z_mean = 0.3)))
  expect_identical(nrow(.deficient_sets(more, .layout_skeleton(
    more, model = "spfa"
  ))), 0L)
})

test_that("rows whose count is not bounded are not counted", {
  # Reconstructed survival arms and rows of the exact strata likelihood.
  expect_null(.set_count(list(family = "survival",
                              agd = list(data = data.frame(a = 1))),
                         list(agd_likelihood = NULL)))
  dat <- .ic_data("binomial", .is_rows)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "treatment",
                          agd_likelihood = "binomial_exact")
  expect_null(.set_count(dat, lay))
})

test_that("ordered rows count a number per kept boundary", {
  # One trichotomized row of C, both slopes relaxed, z binary of mean 0.3:
  # two numbers for C's intercept and two slopes.
  dat <- .oid_data2("C", "S3", 0.3, 0.3, 1, c(12, 15, NA, 14),
                    z_binary = TRUE)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          cutpoints = "shared")
  sets <- .deficient_sets(dat, lay)
  expect_identical(c(sets$observables, sets$nuisance_rank, sets$slopes,
                     sets$deficiency), c(2L, 1L, 2L, 1L))
  # A complete row and one slope: three numbers for two unknowns.
  full <- .oid_data("C", "S3", 0.3, c(12, 15, 9, 14), cov = "binary")
  expect_identical(nrow(.deficient_sets(full, .layout_skeleton(
    full, model = "relaxed", intercepts = "study", cutpoints = "shared"
  ))), 0L)
})

test_that("a categorical group is counted by the indicators that vary", {
  # A row holding one level of the group: its indicators are constant over
  # the points, so only x varies and one complete row (three numbers) is
  # not short for x and C's intercept. A row holding every level: x and
  # both indicators vary, three numbers for C's intercept and three slopes.
  for (ordered in c(TRUE, FALSE)) {
    one <- .cg_data(1, 0, ordered)
    v <- .cg_c(one)
    expect_identical(nrow(.deficient_sets(one, v$layout, v$table)), 0L)
    dat <- .cg_data(0.3, 0.2, ordered)
    v <- .cg_c(dat)
    sets <- .deficient_sets(dat, v$layout, v$table)
    expect_identical(sets$covariates, "x, g2, g3")
    expect_identical(c(sets$observables, sets$nuisance_rank, sets$slopes,
                       sets$deficiency), c(3L, 1L, 3L, 1L))
  }
})

test_that("a joint arm reports one number per cell", {
  # C's cohort as a joint arm of two splits, x < 0 or not and z < 0 or not:
  # four cells for C's intercept and two slopes, so no set; counted as one
  # number the arm would be short by two.
  dat <- .aff_data("binomial", "joint")
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  r <- .joint_rows(dat$agd$data)
  expect_identical(sum(dat$joint_cells[[as.character(r[[1L]])]]$q > 0), 4L)
  expect_identical(nrow(.deficient_sets(dat, lay)), 0L)
})

test_that("before integration rows at different follow-up times are two units", {
  # Count patients, and two binary rows of C's intercept with one declared
  # proportion of a binary covariate at follow-up times 1 and 3: two
  # numbers for C's intercept and slope, before integration as after.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    z = stats::rbinom(2L * n, 1L, 0.4),
                    y = stats::rpois(2L * n, 2), E = 1)
  agd <- data.frame(trt = "C", study = "S3", z_mean = 0.4, n = 100L,
                    r = c(30L, 55L), fu = c(1, 3))
  dat <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", "y", "z", family = "poisson", study = "study",
            exposure = "E"),
    set_agd(agd, "trt", family = "binomial", outcome_n = "n",
            outcome_r = "r", cov_means = "z_mean", cov_types = "binary",
            study = "study", follow_up = "fu")
  ))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  expect_identical(nrow(.deficient_sets(dat, lay)), 0L)
  after <- suppressWarnings(suppressMessages(add_integration(
    dat, n_int = 16L, verbose = FALSE, z = distr(qbern, prob = z_mean)
  )))
  expect_identical(nrow(.deficient_sets(after, lay)), 0L)
  # At one follow-up time the two rows are one unit, one number short.
  one <- dat
  one$agd$data$.follow_up <- 1
  sets <- .deficient_sets(one, lay)
  expect_identical(c(sets$observables, sets$nuisance_rank,
                     sets$deficiency), c(1L, 1L, 1L))
})

test_that("before integration distinct strata are two units", {
  # Two Poisson rows of C's intercept, strata of one mean and SD but
  # different profiles: two numbers for C's intercept and slope.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), y = stats::rpois(2L * n, 2),
                    E = 1)
  agd <- data.frame(trt = "C", study = "S3", x_mean = 0, x_sd = sqrt(10 / 9),
                    n = 10L, r = c(12L, 20L), E = 10)
  a <- set_agd(agd, "trt", family = "poisson", outcome_n = "n",
               outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
               cov_sds = "x_sd", study = "study")
  a <- set_strata(a, data.frame(row = c(1, 1, 2, 2), x = c(-1, 1, -2, 0.5),
                                count = c(5, 5, 2, 8)))
  dat <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", "y", "x", family = "poisson", study = "study",
            exposure = "E"), a
  ))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  expect_identical(nrow(.deficient_sets(dat, lay)), 0L)
})
