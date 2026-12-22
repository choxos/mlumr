# Slopes with an exact mirror image, in every family: the certificate and
# each of its conditions, the refusal of mlumr() and its override, and the
# equality of what the rows report at the two images.

# Patients of A and B and rows of C with covariates x and z. `rows` gives
# C's study, means and SDs; `z` its margin: "normal", or "gamma" (skewed).
.sym_data <- function(family = "binomial", rows, z = "normal", cor = NULL,
                      construction = "ranked", n_int = 32L, ...) {
  dat <- .ic_data(family, rows, integrate = FALSE, ...)
  suppressWarnings(suppressMessages(add_integration(
    dat, n_int = n_int, verbose = FALSE, cor = cor,
    construction = construction,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = if (z == "normal") {
      distr(stats::qnorm, mean = z_mean, sd = z_sd)
    } else {
      distr(stats::qgamma, shape = (z_mean / z_sd)^2,
            rate = z_mean / z_sd^2)
    }
  )))
}

.sym_of <- function(dat, intercepts = "treatment", link = NULL,
                    model = "relaxed", relax = NULL, ...) {
  lay <- .layout_skeleton(dat, model = model, intercepts = intercepts,
                          relax = relax)
  .mirror_symmetries(dat, lay, link, ...)
}

# The same with x alone.
.sym_one <- function() {
  set.seed(2026)
  ipd <- data.frame(trt = rep(c("A", "B"), each = 40L),
                    study = rep(c("S1", "S2"), each = 40L),
                    x = stats::rnorm(80L), y = stats::rbinom(80L, 1L, 0.5))
  agd <- data.frame(trt = "C", study = "S3", x_mean = 0.3,
                    x_sd = c(0.6, 1.4), n = 100L, r = c(40L, 45L))
  suppressWarnings(suppressMessages(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", "x", study = "study"),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = "x_mean", cov_sds = "x_sd", study = "study")
    ),
    n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  )))
}

# Two rows of one intercept, one center, other spreads.
.sym_rows <- data.frame(study = "S3", x_mean = 0.3, x_sd = c(0.6, 1.4),
                        z_mean = 0.5, z_sd = c(1, 0.7))

test_that("two binary rows about one center have a mirror image, refused", {
  # A row fixed at x = 0 and one at x = -1 or 1, logit, intercept 0.6 and
  # slope 0.8: both signs give the rows' probabilities, and the target at
  # x = 1 differs by 0.35.
  p <- function(b, x) mean(stats::plogis(0.6 + b * x))
  expect_equal(c(p(0.8, 0), p(0.8, c(-1, 1))), c(p(-0.8, 0), p(-0.8, c(-1, 1))),
               tolerance = 1e-15)
  expect_equal(p(0.8, 1) - p(-0.8, 1), 0.352018, tolerance = 1e-5)
  dat <- .sym_data("binomial", transform(.sym_rows, x_mean = 0,
                                         x_sd = c(0, 1)))
  sym <- .sym_of(dat)
  expect_identical(nrow(sym), 1L)
  expect_identical(sym$label, "C")
  expect_identical(sym$covariates, "x, z")
  expect_identical(sym$transformation, "reflection")
  expect_identical(sym$transport, "can change")
  expect_identical(sym$witness, "S1")
  expect_identical(unname(sym$centers[[1L]]), cbind(0, 0.5))
  expect_identical(sym$rows[[1L]], 1:2)
  # The slopes keep their rank verdict.
  expect_true(all(is.na(.ic_c(dat)$identified)))
})

test_that("the images report the same and transport differently", {
  # What an aggregate row of each family reports, as a functional of the
  # linear predictor over its points: the mean outcome, the second moment a
  # variance or a size reads, and a curve.
  reports <- list(
    logit = stats::plogis, cloglog = function(e) -expm1(-exp(e)),
    log = exp, log_squared = function(e) exp(2 * e),
    timed = function(e) -expm1(-3 * exp(e)),
    curve = function(e) exp(-exp(e) * 0.7^1.3)
  )
  for (cor in c(0, 0.6)) {
    dat <- .sym_data("binomial", rbind(
      .sym_rows, transform(.sym_rows, study = "S4", x_mean = -0.4,
                           z_mean = 0.1)
    ), cor = matrix(c(1, cor, cor, 1), 2L))
    lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
    sym <- .mirror_symmetries(dat, lay)
    expect_identical(sym$scope, "declared law")
    beta <- c(0.7, -0.5)
    m <- sym$centers[[1L]]
    for (r in 1:4) {
      a <- lay$mu_agd[[r]]
      center <- m[as.character(a), ]
      mu <- 0.2
      x <- dat$integration_points[r, , ]
      # Points of the declared law with their reflection, so the sample is
      # symmetric as the law is.
      x <- rbind(x, sweep(-x, 2L, 2 * center, "+"))
      eta <- mu + drop(x %*% beta)
      image <- mu + 2 * sum(center * beta) - drop(x %*% beta)
      target <- c(1.1, -0.8)
      for (f in names(reports)) {
        expect_equal(mean(reports[[f]](image)), mean(reports[[f]](eta)),
                     tolerance = 1e-12, label = paste(cor, r, f))
      }
      expect_gt(abs(stats::plogis(mu + sum(target * beta)) -
                      stats::plogis(mu + 2 * sum(center * beta) -
                                      sum(target * beta))), 0.05)
    }
  }
})

test_that("every family is certified, but the normal identity link", {
  for (family in c("binomial", "poisson")) {
    expect_identical(.sym_of(.sym_data(family, .sym_rows))$covariates,
                     "x, z", label = family)
  }
  normal <- .sym_data("normal", .sym_rows)
  expect_identical(nrow(.sym_of(normal, link = "identity")), 0L)
  expect_identical(nrow(.sym_of(normal, link = "log")), 1L)
  # Under the identity link the same slopes are aliased.
  expect_true(all(.ic_c(normal)$identified %in% FALSE))
})

test_that("the certificate needs one exact center per intercept", {
  # Other centers in one intercept: none; in two intercepts: one each, but a
  # binary row alone in its intercept informs nothing and is set aside.
  apart <- transform(.sym_rows, x_mean = c(0.3, 0.5))
  expect_identical(nrow(.sym_of(.sym_data("binomial", apart))), 0L)
  # Centers a rounding error apart are not one center.
  near <- transform(.sym_rows, x_mean = c(0.3, 0.3 + 1e-16 * 2))
  expect_true(near$x_mean[[1L]] != near$x_mean[[2L]])
  expect_identical(nrow(.sym_of(.sym_data("binomial", near))), 0L)
  # A covariate constant in one row must sit at the center of the other.
  fixed <- transform(.sym_rows, x_sd = c(0, 1))
  expect_identical(nrow(.sym_of(.sym_data("binomial", fixed))), 1L)
  off <- transform(fixed, x_mean = c(0.1, 0.3))
  expect_identical(nrow(.sym_of(.sym_data("binomial", off))), 0L)
  # One constant within every row is not reflected, whatever its values.
  levels <- transform(.sym_rows, z_mean = c(0, 1), z_sd = 0)
  sym <- .sym_of(.sym_data("binomial", levels))
  expect_identical(sym$covariates, "x")
  # Rows integration merged keep their own declared centers.
  merged <- .sym_data("binomial", transform(.sym_rows, x_mean = c(0.3, 0.35),
                                            x_sd = 1, z_sd = 1))
  merged$integration_points[2L, , ] <- merged$integration_points[1L, , ]
  lay <- .layout_skeleton(merged, model = "relaxed",
                          intercepts = "treatment",
                          agd_likelihood = "binomial2")
  expect_identical(nrow(.mirror_symmetries(merged, lay)), 0L)
})

test_that("varying covariates are reflected together or not at all", {
  # Correlated normal x and z, both relaxed: certified. With z shared, only
  # x could be reflected, which is not a symmetry of the pair.
  cor <- matrix(c(1, 0.6, 0.6, 1), 2L)
  dat <- .sym_data("binomial", .sym_rows, cor = cor)
  expect_identical(.sym_of(dat)$covariates, "x, z")
  expect_identical(nrow(.sym_of(dat, relax = "x")), 0L)
  spread <- function(b) drop(t(b) %*% cor %*% b)
  expect_equal(spread(c(-0.7, 0.5)), spread(c(0.7, -0.5)))
  expect_gt(abs(spread(c(-0.7, -0.5)) - spread(c(0.7, -0.5))), 0.5)
  # A skewed margin beside a symmetric one.
  expect_identical(nrow(.sym_of(.sym_data("binomial", .sym_rows,
                                          z = "gamma"))), 0L)
})

test_that("the scope says whether the stored grid is symmetric too", {
  one <- transform(.sym_rows, z_sd = 0)
  expect_identical(.sym_of(.sym_data("binomial", one))$scope,
                   "declared law and grid")
  expect_identical(.sym_of(.sym_data("binomial", one,
                                     construction = "legacy"))$scope,
                   "declared law")
  # Far from zero a tolerance on the magnitude alone would accept any grid.
  far <- .sym_data("binomial", transform(one, x_mean = 1e9),
                   construction = "legacy")
  expect_identical(.sym_of(far)$scope, "declared law")
})

test_that("a row alone in its intercept is set aside where that is sound", {
  # C's study S4 holds one row of a skewed z: its intercept solves its one
  # number. Under a log link the mean of an unbounded skewed law can be
  # finite at one image and not at the other.
  rows <- rbind(.sym_rows, transform(.sym_rows[1L, ], study = "S4"))
  dat <- .sym_data("binomial", rows)
  sym <- .sym_of(dat, "study")
  expect_true(sym$peeled)
  expect_identical(sym$rows[[1L]], 1:2)
  skew <- distr(stats::qgamma, shape = 4, rate = 8)
  for (family in c("binomial", "poisson")) {
    dat <- suppressWarnings(suppressMessages(add_integration(
      .ic_data(family, rows, integrate = FALSE), n_int = 32L,
      verbose = FALSE, by_study = list(S4 = list(z = skew)),
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
      z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
    )))
    expect_identical(nrow(.sym_of(dat, "study")),
                     if (family == "binomial") 1L else 0L, label = family)
  }
})

test_that("strata are certified by their own table", {
  build <- function(count) {
    set.seed(2026)
    ipd <- data.frame(trt = "A", study = "S1", x = stats::rnorm(40),
                      y = stats::rpois(40, 2), E = 1)
    a <- set_agd(data.frame(trt = "C", study = "S3", x_mean = 0.5,
                            x_sd = 0.5, n = 10L, r = c(12L, 20L), E = 10),
                 "trt", family = "poisson", outcome_n = "n",
                 outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
                 cov_sds = "x_sd", study = "study")
    a <- set_strata(a, data.frame(row = c(1, 1, 2, 2, 2),
                                  x = c(0, 1, -1, 0.5, 2), count = count))
    suppressWarnings(suppressMessages(add_integration(
      combine_data(set_ipd(ipd, "trt", "y", "x", family = "poisson",
                           study = "study", exposure = "E"), a),
      n_int = 8L, verbose = FALSE
    )))
  }
  dat <- build(c(5, 5, 2, 6, 2))
  sym <- .sym_of(dat)
  expect_identical(sym$centers[[1L]][[1L]], 0.5)
  expect_identical(sym$scope, "declared law and grid")
  expect_identical(nrow(.sym_of(build(c(5, 5, 3, 6, 1)))), 0L)
  # Exact on the stored values: 0.1 + 0.7 and 0.3 + 0.5 differ in the last
  # place as doubles, and 0.25 + 0.75 is 0 + 1.
  expect_true(is.na(.strata_centers(cbind(c(0.1, 0.3, 0.5, 0.7)),
                                    c(1, 1, 1, 1))))
  expect_identical(.strata_centers(cbind(c(1, 0.25, 0, 0.75)),
                                   c(1, 3, 1, 3)), 0.5)
  # Two covariates together: central symmetry of the profiles.
  pairs <- cbind(c(0, 1, 0, 1), c(0, 1, 1, 0))
  expect_identical(.strata_centers(pairs, c(3, 3, 2, 2)), c(0.5, 0.5))
  expect_true(anyNA(.strata_centers(pairs, c(3, 2, 2, 3))))
})

test_that("an image that moves no population is reported and not refused", {
  # Exactly representable means, so that every population has the centers.
  dat <- .sym_data("binomial", transform(.sym_rows, x_mean = 0.25))
  dat$ipd$data$x <- 0.25 + rep(c(-1, 1), 40L)
  dat$ipd$data$z <- 0.5 + rep(c(-1, -1, 1, 1), 20L)
  sym <- .sym_of(dat)
  expect_identical(sym$transport, "not shown")
  expect_true(is.na(sym$witness))
  expect_identical(nrow(.refused_symmetries(sym)), 0L)
  expect_no_error(.stop_findings(NULL, sym, character(0)))
  out <- paste(capture.output(.print_symmetries(sym, character(0))),
               collapse = " ")
  expect_match(out, "MIRROR IMAGE")
  expect_match(out, "mlumr\\(\\)\\s+fits\\s+this\\s+layout")
})

test_that("data without patients are certified too", {
  agd <- data.frame(trt = c("A", "A", "B"), study = c("S1", "S1", "S2"),
                    x_mean = c(0.2, 0.2, -0.4), x_sd = c(0.5, 1.5, 1),
                    n = 100L, r = c(40L, 45L, 50L))
  dat <- suppressWarnings(suppressMessages(add_integration(
    combine_data(agd = set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                               cov_means = "x_mean", cov_sds = "x_sd",
                               study = "study")),
    n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  )))
  sym <- .sym_of(dat, "study", model = "spfa")
  expect_identical(sym$witness, "S2")
  expect_true(sym$peeled)
})

test_that("two categories of ordered data are judged as a binary outcome", {
  set.seed(2026)
  ord <- .oi_make_data(2L, 3L, c(1L, 2L, 2L), 1L)
  bin <- .oi_rebuild(ord, binary = TRUE)
  for (ic in c("study", "treatment")) {
    expect_identical(.sym_of(ord, ic), .sym_of(bin, ic), label = ic)
  }
  counts <- rbind(c(20, NA, 15, NA), c(18, NA, 12, NA))
  spread <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), counts,
                      x_sd = c(0.6, 1.4))
  expect_identical(nrow(.sym_of(spread)), 1L)
})

# Survival arms of B and C with normal x1 and x2, two studies of C with one
# center and other SDs.
.sym_survival <- function() {
  arms <- data.frame(trt = c("B", "C", "C"), study = c("S2", "S3", "S4"),
                     x1_mean = c(0, 0.5, 0.5), x1_sd = c(1, 0.6, 1.4),
                     x2_mean = c(0, 0.25, 0.25), x2_sd = 1)
  .ssi_data(data.frame(trt = "A", study = "S1", x1_mean = 0, x1_sd = 1,
                       x2_mean = 0, x2_sd = 1), arms)
}

test_that("reconstructed curves are certified, but not a shape regression", {
  dat <- .sym_survival()
  sym <- .sym_of(dat)
  # Every arm is held: a curve is more than one number, so B's one arm too.
  expect_identical(sym$label, c("B", "C"))
  expect_identical(unname(sym$centers[[2L]]), cbind(0.5, 0.25))
  # The curve depends on a shape covariate outside the linear predictor.
  expect_identical(nrow(.sym_of(dat, aux_covariates = "x1")), 0L)
  skip_if_not_installed("rstan")
  expect_error(.surv_several_fit(dat, model = "relaxed",
                                 intercepts = "treatment", aux_by = ".trt"),
               "exact mirror image: group B")
  fit <- .surv_several_fit(dat, model = "relaxed", intercepts = "treatment",
                           aux_by = ".trt", allow_unidentified = "mirror")
  expect_identical(fit$layout$symmetries, sym)
  expect_identical(check_identification(fit, verbose = FALSE)$symmetries, sym)
})

test_that("patients, subgroup rows and joint arms are not certified", {
  # Patients of a group inform its slopes: neither A nor B is listed.
  expect_identical(.sym_of(.sym_data("binomial", .sym_rows))$label, "C")
  # The law of a subgroup row is the arm's given a condition, which is not
  # symmetric, whatever the declared margins.
  dat <- .sym_data("binomial", .sym_rows)
  expect_identical(nrow(.sym_of(dat)), 1L)
  units <- list(unit = 1:2, first = 1:2, mu = c(1L, 1L),
                varies = matrix(TRUE, 2L, 2L))
  expect_false(anyNA(.unit_centers(dat, units)))
  local_mocked_bindings(.subgroup_rows = function(agd) 2L,
                        .package = "mlumr")
  expect_identical(is.na(.unit_centers(dat, units)[, 1L]), c(FALSE, TRUE))
  local_mocked_bindings(.subgroup_rows = function(agd) integer(0),
                        .joint_rows = function(agd) 1L, .package = "mlumr")
  expect_identical(is.na(.unit_centers(dat, units)[, 1L]), c(TRUE, FALSE))
})

test_that("mlumr() refuses a mirror image unless it is allowed", {
  skip_if_not_installed("rstan")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit_it <- function(dat, ...) {
    suppressMessages(.several_fit(dat, model = "relaxed",
                                  intercepts = "treatment", ...))
  }
  # x alone: two numbers for an intercept and a slope, so no set.
  one <- .sym_one()
  expect_error(fit_it(one), "have an exact mirror image: group C (`x`)",
               fixed = TRUE)
  expect_error(fit_it(one), "allow_unidentified = \"mirror\"", fixed = TRUE)
  expect_error(fit_it(one, allow_unidentified = "set"), "mirror image")
  warned <- character(0)
  fit <- withCallingHandlers(
    fit_it(one, allow_unidentified = "mirror"),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("because allow_unidentified includes \"mirror\"",
                        warned, fixed = TRUE)))
  expect_identical(nrow(fit$layout$symmetries), 1L)
  tab <- fit$layout$identification
  expect_true(is.na(tab$identified[tab$label %in% "C"]))
  expect_true(any(grepl("MIRROR IMAGE", capture.output(summary(fit)),
                        fixed = TRUE)))
  expect_identical(.refit_args(fit, verbose = FALSE)$allow_unidentified,
                   "mirror")
  refit <- suppressWarnings(do.call(mlumr, .refit_args(fit, verbose = FALSE)))
  expect_identical(refit$layout$symmetries, fit$layout$symmetries)
  res <- check_identification(fit, verbose = FALSE)
  expect_identical(res$symmetries, fit$layout$symmetries)
  # Two slopes: short as a set and mirrored; one refusal names both, and
  # either value alone is not enough.
  both <- .sym_data("binomial", .sym_rows)
  expect_error(fit_it(both), "not identified as a set.*exact mirror image")
  expect_error(fit_it(both), "c(\"set\", \"mirror\")", fixed = TRUE)
  expect_error(fit_it(both, allow_unidentified = "set"), "mirror image")
  expect_error(fit_it(both, allow_unidentified = "mirror"),
               "not identified as a set")
  fit <- suppressWarnings(fit_it(both,
                                 allow_unidentified = c("set", "mirror")))
  expect_setequal(fit$allow_unidentified, c("set", "mirror"))
  # The report says what mlumr() decides.
  out <- paste(capture.output(check_identification(
    one, model = "relaxed", intercepts = "treatment"
  )), collapse = " ")
  out <- gsub("\\s+", " ", out)
  expect_match(out, "It has an exact mirror image (below), which mlumr() refuses",
               fixed = TRUE)
  expect_match(out, "MIRROR IMAGE: group C (`x`)", fixed = TRUE)
})
