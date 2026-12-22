# The declaration of a categorical covariate in add_integration(): one level
# per point, expanded to the indicator columns, for an ordered group (one
# latent score cut at the cumulative probabilities) and a nominal one
# (independent of the other covariates). No sampler runs.

# Patients with a continuous `x` and a three-level variable coded by the
# indicators `g2` and `g3` (reference 0.6, 0.2, 0.2), `x` rising with the
# level; one aggregate row with level probabilities 0.4 and 0.4.
.cat_ipd_frame <- function(n = 500) {
  withr::local_seed(2026)
  code <- sample(0:2, n, TRUE, prob = c(0.6, 0.2, 0.2))
  data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
             x = stats::rnorm(n) + 0.5 * code,
             g2 = as.integer(code == 1), g3 = as.integer(code == 2))
}

.cat_agd_frame <- function(g2 = 0.4, g3 = 0.4) {
  data.frame(trt = "B", n = 200, r = 80, x_mean = 0, x_sd = 1,
             g2_mean = g2, g3_mean = g3)
}

.cat_data <- function(ipd = .cat_ipd_frame(), agd = .cat_agd_frame()) {
  combine_data(set_ipd(ipd, "trt", "y", c("x", "g2", "g3")),
               set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x_mean", "g2_mean", "g3_mean"),
                       cov_sds = c("x_sd", NA, NA)))
}

.cat_x <- function() distr(qnorm, mean = x_mean, sd = x_sd)

.cat_integrate <- function(dat = .cat_data(), ..., n_int = 64L) {
  suppressWarnings(add_integration(dat, n_int = n_int, verbose = FALSE,
                                   x = .cat_x(), ...))
}

# The level code of each point of row `r`: 0 reference, 1 g2, 2 g3.
.cat_code <- function(X, r = 1L) X[r, , "g2"] + 2 * X[r, , "g3"]

# An identity matrix over the covariates, naming the indicators.
.cat_indicator_cor <- function() {
  nm <- c("x", "g2", "g3")
  matrix(diag(3), 3, dimnames = list(nm, nm))
}

.cat_latent <- function(rho, names = c("x", "g")) {
  matrix(c(1, rho, rho, 1), 2, dimnames = list(names, names))
}

test_that("categorical() checks its levels and arguments", {
  expect_error(categorical(0.3, 0.2), "named by its indicator covariate")
  expect_error(categorical(a = 0.3, a = 0.2), "names a level twice: a")
  expect_error(categorical(a = 0.3), "one binary covariate")
  expect_error(categorical(a = 0.3, b = 0.2, ordered = NA),
               "`ordered` must be TRUE or FALSE")
  expect_error(categorical(a = 0.3, b = 0.2, reference = "middle"),
               "`reference` must be")
  x <- categorical(a = p_a, b = 0.2, ordered = FALSE, reference = "last")
  expect_s3_class(x, "mlumr_categorical")
  expect_identical(x$levels, c("a", "b"))
  expect_identical(x$reference, "last")
  expect_false(x$ordered)
  expect_output(print(x), "nominal")
})

test_that("every point holds one level and the ordered masses are midpoints", {
  for (n in c(64L, 100L, 256L)) {
    for (ord in c(TRUE, FALSE)) {
      dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                            ordered = ord), n_int = n)
      X <- dat$integration_points
      expect_identical(dimnames(X)[[3]], c("x", "g2", "g3"))
      # No point has two indicators at 1; each indicator is 0 or 1.
      expect_true(all(X[, , c("g2", "g3")] %in% c(0, 1)))
      expect_true(all(X[1, , "g2"] + X[1, , "g3"] <= 1))
      code <- .cat_code(X)
      # Cumulative probabilities 0.2 and 0.6 within 1 / (2 n) (order:
      # reference, g2, g3); each level's mass within 1 / n.
      expect_lte(abs(mean(code <= 0) - 0.2), 1 / (2 * n) + 1e-12)
      expect_lte(abs(mean(code <= 1) - 0.6), 1 / (2 * n) + 1e-12)
      expect_lte(abs(mean(code == 1) - 0.4), 1 / n + 1e-12)
      expect_lte(abs(mean(code == 2) - 0.4), 1 / n + 1e-12)
    }
  }
})

test_that("an ordered group is cut in the declared order of its levels", {
  # With a latent correlation of 0.9 the mean of `x` rises along the order of
  # the levels: reference, g2, g3; or g2, g3, reference.
  first <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                          cor = .cat_latent(0.9), cor_adjust = "none",
                          n_int = 256L)
  last <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                         reference = "last"),
                         cor = .cat_latent(0.9), cor_adjust = "none",
                         n_int = 256L)
  by_level <- function(dat) {
    X <- dat$integration_points
    code <- .cat_code(X)
    vapply(0:2, function(k) mean(X[1, code == k, "x"]), numeric(1))
  }
  m <- by_level(first)
  expect_true(m[[1]] < m[[2]] && m[[2]] < m[[3]])
  m <- by_level(last)
  expect_true(m[[2]] < m[[3]] && m[[3]] < m[[1]])
  # The cut points follow that order: with the reference last the
  # cumulative probabilities are those of g2, then g2 and g3.
  last <- .cat_integrate(g = categorical(g2 = 0.3, g3 = 0.5,
                                         reference = "last"), n_int = 256L)
  X <- last$integration_points
  expect_lte(abs(mean(X[1, , "g2"]) - 0.3), 1 / 512 + 1e-12)
  expect_lte(abs(mean(X[1, , "g2"] + X[1, , "g3"]) - 0.8), 1 / 512 + 1e-12)
  # The stored record keeps the order.
  expect_identical(last$integration_specs$studies[[1]]$categorical$g$reference,
                   "last")
})

test_that("the reference takes the remainder, refused below zero", {
  expect_error(.cat_integrate(g = categorical(g2 = 0.6, g3 = 0.6)),
               paste0("aggregate row 1 sum to 1.2 \\(g2 0.6, g3 0.6\\), so the ",
                      "reference level would take -0.2"))
  expect_error(.cat_integrate(g = categorical(g2 = 40, g3 = 30)),
               "not probabilities: g2 40, g3 30")
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g3 = NA_real_)),
               "not probabilities")
  # A sum above 1 by the rounding of published percentages: the reference
  # takes zero and the listed probabilities are divided by their sum.
  expect_message(
    dat <- suppressWarnings(add_integration(
      .cat_data(), n_int = 64L, x = .cat_x(),
      g = categorical(g2 = 0.503, g3 = 0.503)
    )),
    "exceed 1 by no more than the rounding of published percentages"
  )
  code <- .cat_code(dat$integration_points)
  expect_identical(mean(code == 0), 0)
  expect_identical(mean(code == 1), 0.5)
  # The scaling is seen where the listed probabilities differ.
  scaled <- suppressMessages(.cat_integrate(g = categorical(g2 = 0.7, g3 = 0.31),
                                            n_int = 1024L))
  expect_lte(abs(mean(scaled$integration_points[1, , "g2"]) - 0.7 / 1.01),
             1 / 1024)
  expect_equal(mlumr:::.categorical_masses(c(0.6, 0.405)),
               c(0, 0.6, 0.405) / 1.005, tolerance = 1e-15)
  # A remainder of zero within the bound needs no message.
  expect_no_error(.cat_integrate(g = categorical(g2 = 0.5, g3 = 0.5)))
})

test_that("a nominal group is drawn independently of the other covariates", {
  # Estimated: its association in the patient-level data is set aside.
  expect_message(
    dat <- suppressWarnings(add_integration(
      .cat_data(), n_int = 64L, x = .cat_x(),
      g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE)
    )),
    "integrated as independent of the other covariates"
  )
  expect_identical(unname(dat$int_copula_cor), diag(2))
  expect_identical(dimnames(dat$int_copula_cor), list(c("x", "g"), c("x", "g")))
  # Supplied: a nonzero correlation is refused; zeros or leaving it out pass.
  expect_error(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE),
                   cor = .cat_latent(0.3), cor_adjust = "none"),
    "nominal categorical group `g`.*nonzero correlation with `x`"
  )
  zero <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                         ordered = FALSE),
                         cor = .cat_latent(0), cor_adjust = "none")
  alone <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                          ordered = FALSE),
                          cor = matrix(1, dimnames = list("x", "x")),
                          cor_adjust = "none")
  expect_identical(zero$integration_points, alone$integration_points)
  expect_identical(zero$integration_points, dat$integration_points)
})

test_that("a supplied correlation names the group, not its indicators", {
  expect_error(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                   cor = .cat_indicator_cor()),
    "names `g2`, `g3`, indicators of the categorical group `g`"
  )
  expect_error(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                   cor = diag(2)),
    "must be named by its rows and columns"
  )
  expect_error(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                   cor = matrix(1, dimnames = list("x", "x"))),
    "does not name `g`"
  )
  latent <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                           cor = .cat_latent(0.3), cor_adjust = "none")
  expect_identical(latent$int_copula_cor, .cat_latent(0.3))
  # On the Spearman scale the group's source margin is a categorical() call.
  sp <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                       cor = .cat_latent(0.3), cor_adjust = "spearman",
                       cor_margins = list(g = categorical(g2 = 0.2, g3 = 0.2)))
  m <- list(mlumr:::.copula_margin(continuous = TRUE, gaussian = TRUE),
            mlumr:::.copula_margin(0:2, c(0.6, 0.2, 0.2)))
  expect_equal(sp$int_copula_cor[["x", "g"]],
               mlumr:::.invert_pair(0.3, m[[1]], m[[2]], "spearman")$rho,
               tolerance = 1e-10)
  expect_error(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                   cor = .cat_latent(0.3), cor_adjust = "spearman",
                   cor_margins = list(g2 = distr(qbern, prob = 0.2))),
    "names `g2`, an indicator of a categorical group"
  )
})

test_that("the estimated correlation is that of the patients' level code", {
  ipd <- .cat_ipd_frame()
  dat <- .cat_integrate(.cat_data(ipd), g = categorical(g2 = g2_mean,
                                                        g3 = g3_mean))
  code <- ipd$g2 + 2 * ipd$g3
  src <- list(list(label = "the patient-level data", study = NA_character_,
                   n = nrow(ipd), x = data.frame(x = ipd$x, g = code)))
  est <- mlumr:::.ipd_latent(src, c("x", "g"), c(FALSE, TRUE), c(TRUE, FALSE),
                             "spearman", "none", FALSE)
  expect_equal(dat$int_copula_cor[["x", "g"]], est$latent[["x", "g"]],
               tolerance = 1e-12)
  expect_gt(dat$int_copula_cor[["x", "g"]], 0.2)
})

test_that("the indicators must be exclusive in every patient row", {
  ipd <- .cat_ipd_frame()
  ipd$g2[1:3] <- 1
  ipd$g3[1:3] <- 1
  expect_error(
    .cat_integrate(.cat_data(ipd), g = categorical(g2 = g2_mean, g3 = g3_mean)),
    "are 1 together in 3 rows of patient-level study"
  )
  ipd <- .cat_ipd_frame()
  ipd$g2[1] <- 2
  expect_error(
    .cat_integrate(.cat_data(ipd), g = categorical(g2 = g2_mean, g3 = g3_mean)),
    "column `g2`, an indicator of the categorical group `g`, holds values"
  )
})

test_that("exclusive binary covariates sharing a stem bring one suggestion", {
  suggest <- "never 1 together in the patient-level data and share a stem: g2, g3"
  expect_message(
    suppressWarnings(add_integration(
      .cat_data(), n_int = 64L, cor_repair = "regularize", x = .cat_x(),
      g2 = distr(qbern, prob = g2_mean), g3 = distr(qbern, prob = g3_mean)
    )),
    suggest
  )
  # Declared, or together in some patient, nothing is suggested.
  msgs <- character()
  withCallingHandlers(
    suppressWarnings(add_integration(
      .cat_data(), n_int = 64L, x = .cat_x(),
      g = categorical(g2 = g2_mean, g3 = g3_mean)
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("share a stem", msgs)))
  ipd <- .cat_ipd_frame()
  ipd$g2[1] <- ipd$g3[1] <- 1
  msgs <- character()
  withCallingHandlers(
    suppressWarnings(add_integration(
      .cat_data(ipd), n_int = 64L, cor_repair = "regularize", x = .cat_x(),
      g2 = distr(qbern, prob = g2_mean), g3 = distr(qbern, prob = g3_mean)
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("share a stem", msgs)))
  expect_identical(mlumr:::.name_stem(c("stage2", "race_black", "sex", "a.b")),
                   c("stage", "race", NA, "a"))
})

test_that("the declaration is checked against the model's covariates", {
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g4 = 0.1)),
               "names g4, which is not a covariate of the model")
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                              g2 = distr(qbern, prob = 0.2)),
               "`g2` has a distr\\(\\) of its own")
  expect_error(suppressWarnings(add_integration(
    .cat_data(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g2 = categorical(g2 = 0.1, g3 = 0.2)
  )), "must not be a covariate of the model")
  expect_error(suppressWarnings(add_integration(
    .cat_data(), n_int = 64L, verbose = FALSE,
    g = categorical(g2 = 0.1, g3 = 0.2)
  )), "Missing distribution specifications for: x")
})

test_that("the constructions of release 0.2.2 refuse a declared group", {
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                              construction = "legacy"),
               "`construction = \"legacy\"` reproduces release 0.2.2")
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                              cor_mapping = "legacy"),
               "`cor_mapping = \"legacy\"` reproduces release 0.2.2")
})

test_that("the stored specification holds the declaration by value", {
  make <- function() {
    p2 <- 0.35
    .cat_integrate(g = categorical(g2 = p2, g3 = g3_mean))
  }
  dat <- make()
  specs <- dat$integration_specs
  st <- specs$studies[[1]]
  expect_identical(st$categorical,
                   list(g = list(name = "g", indicators = c("g2", "g3"),
                                 ordered = TRUE, reference = "first",
                                 reference_label = "reference")))
  expect_identical(names(st$ds), c("x", "g"))
  expect_identical(specs$construction$order, c("g", "x"))
  expect_identical(dimnames(st$copula_cor), list(c("x", "g"), c("x", "g")))
  # The level probabilities by value beside the row's column; no environment.
  expect_s3_class(st$ds$g$envir, "mlumr_distr_values")
  expect_identical(unclass(st$ds$g$envir)$p2, 0.35)
  expect_false(any(vapply(st$ds, function(d) is.environment(d$envir),
                          logical(1))))
  # Rebuilt from the stored specification, the points are the same.
  again <- mlumr:::.regenerate_integration(dat)$data
  expect_identical(again$integration_points, dat$integration_points)
  at128 <- mlumr:::.integration_at_n_int(dat, 128L)
  code <- .cat_code(at128$integration_points)
  expect_lte(abs(mean(code <= 0) - 0.25), 1 / 256 + 1e-12)
})

test_that("check_integration() judges level masses and refuses impossible points", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  ci <- check_integration(dat, x = .cat_x(),
                          g = categorical(g2 = g2_mean, g3 = g3_mean),
                          verbose = FALSE)
  g_row <- ci$marginals[ci$marginals$covariate == "g", ]
  expect_identical(nrow(g_row), 1L)
  expect_lte(g_row$grid_error, 1)
  expect_identical(ci$verdict$target_moments, "close")
  # Indicators drawn separately hold impossible profiles: an error.
  separate <- .cat_integrate(cor_repair = "regularize",
                             g2 = distr(qbern, prob = g2_mean),
                             g3 = distr(qbern, prob = g3_mean))
  expect_error(
    check_integration(separate, x = .cat_x(),
                      g = categorical(g2 = g2_mean, g3 = g3_mean),
                      verbose = FALSE),
    "hold impossible profiles of the categorical group `g` \\(g2, g3\\)"
  )
  expect_error(
    check_integration(dat, x = .cat_x(), g2 = distr(qbern, prob = g2_mean),
                      g3 = distr(qbern, prob = g3_mean), verbose = FALSE),
    "integrated with `g = categorical\\(g2, g3, ordered = TRUE\\)`"
  )
})

test_that("check_integration() says a nominal group is drawn independently", {
  report <- function(dat, ...) {
    paste(utils::capture.output(suppressWarnings(
      check_integration(dat, x = .cat_x(), ..., verbose = TRUE)
    )), collapse = " ")
  }
  nominal <- function() {
    categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE)
  }
  out <- report(.cat_integrate(g = nominal()), g = nominal())
  expect_match(out, "`g` is nominal .* drawn independently of the other")
  expect_match(out, "nominal_independence()", fixed = TRUE)
  expect_no_match(out, "cor_adjust")
  # A latent matrix the user declares keeps its own sentence.
  ordered <- function() categorical(g2 = g2_mean, g3 = g3_mean)
  out <- report(.cat_integrate(g = ordered(), cor = .cat_latent(0.3),
                               cor_adjust = "none"), g = ordered())
  expect_match(out, "`cor_adjust = \"none\"` declares a latent")
  expect_no_match(out, "nominal")
})

test_that("a bound of two exclusive indicators names categorical() first", {
  separate <- function(ipd) {
    .cat_integrate(.cat_data(ipd), g2 = distr(qbern, prob = g2_mean),
                   g3 = distr(qbern, prob = g3_mean))
  }
  ipd <- .cat_ipd_frame()
  expect_error(separate(ipd), paste0(
    "Remedies: the two are never 1 together; .*categorical\\(\\), listing ",
    "`g2`, `g3`.*otherwise, `cor_repair = \"regularize\"`"
  ))
  # Nested indicators (an empty cell elsewhere) are not levels of one
  # variable, nor are two that leave no row at 0.
  nested <- transform(ipd, g2 = pmax(g2, g3))
  expect_error(separate(nested), "Remedies: `cor_repair")
  complement <- transform(ipd, g2 = 1 - g3)
  expect_error(separate(complement), "Remedies: `cor_repair")
})

test_that("a group's declared levels are judged against the reported means", {
  expect_warning(
    loud <- add_integration(
      .cat_data(), n_int = 64L, verbose = FALSE, x = .cat_x(),
      g = categorical(g2 = 0.3, g3 = g3_mean)
    ),
    paste0("g \\(AgD row 1\\): declared level probabilities g2 0.3, g3 0.4; ",
           "reported means g2 0.4, g3 0.4"),
    class = "mlumr_integration_declaration"
  )
  expect_true(all(loud$integration_points[1, , "g2"] +
                    loud$integration_points[1, , "g3"] <= 1))
  expect_no_warning(
    add_integration(.cat_data(), n_int = 64L, verbose = FALSE, x = .cat_x(),
                    g = categorical(g2 = g2_mean, g3 = g3_mean)),
    class = "mlumr_integration_declaration"
  )
})

test_that("compare_populations() takes each level's margin from the declaration", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = 0.3))
  pops <- mlumr:::.agd_population_rows(dat, "AgD_Study", c("x", "g2", "g3"))
  expect_equal(unname(pops$mean[c("g2", "g3")]), c(0.4, 0.3),
               tolerance = 1e-10)
  expect_equal(unname(sqrt(diag(pops$cov))[c("g2", "g3")]),
               sqrt(c(0.4 * 0.6, 0.3 * 0.7)), tolerance = 1e-10)
  expect_s3_class(compare_populations(dat), "mlumr_population_comparison")
})

test_that("a correlation scenario rebuilds the group as declared", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                        cor = .cat_latent(0.6), cor_adjust = "none")
  sc <- mlumr:::.regenerate_integration(dat, .cat_latent(0), "Scenario s")$data
  X <- sc$integration_points
  expect_true(all(X[1, , "g2"] + X[1, , "g3"] <= 1))
  expect_identical(unname(sc$integration_specs$studies[[1]]$copula_cor),
                   diag(2))
  expect_error(mlumr:::.regenerate_integration(
    dat, .cat_indicator_cor(), "Scenario s"
  ), "Scenario s, study AgD_Study: `cor` names `g2`, `g3`")
  nominal <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                            ordered = FALSE))
  expect_error(
    mlumr:::.regenerate_integration(nominal, .cat_latent(0.3), "Scenario s"),
    "Scenario s, study AgD_Study: `cor` gives the nominal categorical group"
  )
  # The scaled scenarios of integration_sensitivity() under the exact maps.
  est <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  sc <- mlumr:::.integration_scenarios(est$integration_specs, NULL, 0.5)
  half <- mlumr:::.regenerate_integration(est, sc[["cor_scale 0.5"]]$cor,
                                          "Scenario half")$data
  lat <- half$integration_specs$studies[[1]]$copula_cor[["x", "g"]]
  expect_lt(abs(lat), abs(est$int_copula_cor[["x", "g"]]))
  expect_gt(lat, 0)
  # The correlations each scenario realizes are reported on the group.
  tab <- mlumr:::.row_correlations(half$integration_points, half$agd$data,
                                   half$integration_specs)
  expect_identical(tab$pair, "x~g")
  expect_equal(tab$cor_latent, round(lat, 4))
})

# Data of the second shape: patient-level studies S1 (A) and S2 (B),
# aggregate studies S3 (C) and S4 (B).
.cat_network <- function(ipd_fix = NULL) {
  ipd <- function(trt, study, shift) {
    d <- .cat_ipd_frame(300)
    d$trt <- trt
    d$study <- study
    d$x <- d$x + shift
    if (!is.null(ipd_fix) && study == "S2") d <- ipd_fix(d)
    set_ipd(d, "trt", "y", c("x", "g2", "g3"), study = "study")
  }
  agd <- function(trt, study, g2, g3) {
    set_agd(data.frame(trt = trt, study = study, n = 100, r = 40, x_mean = 0,
                       x_sd = 1, g2_mean = g2, g3_mean = g3),
            "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x_mean", "g2_mean", "g3_mean"),
            cov_sds = c("x_sd", NA, NA), study = "study")
  }
  combine_data(ipd = list(ipd("A", "S1", 0), ipd("B", "S2", 0.2)),
               agd = list(agd("C", "S3", 0.3, 0.3), agd("B", "S4", 0.2, 0.5)))
}

test_that("data of the second shape draw one level per point in each study", {
  dat <- suppressWarnings(add_integration(
    .cat_network(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean),
    by_study = list(S4 = list(g = categorical(g2 = 0.1, g3 = 0.6)))
  ))
  X <- dat$integration_points
  expect_identical(dimnames(X)[[3]], c("x", "g2", "g3"))
  expect_true(all(X[, , "g2"] + X[, , "g3"] <= 1))
  s4 <- which(dat$agd$data$.study == "S4")
  expect_lte(abs(mean(X[s4, , "g3"]) - 0.6), 1 / 64)
  st <- dat$integration_specs$studies$S3
  expect_identical(names(st$ds), c("x", "g"))
  expect_identical(st$cor_source, "ipd_within_study")
  expect_gt(st$copula_cor[["x", "g"]], 0.2)
  expect_identical(st$categorical$g$indicators, c("g2", "g3"))
  again <- mlumr:::.regenerate_integration(dat)$data
  expect_identical(again$integration_points, X)
  expect_error(suppressWarnings(add_integration(
    .cat_network(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean),
    by_study = list(S4 = list(g2 = distr(qbern, prob = 0.1)))
  )), "`by_study\\$S4` gives `g2` its own distribution")
  expect_error(suppressWarnings(add_integration(
    .cat_network(function(d) {
      d$g2[1:2] <- 1
      d$g3[1:2] <- 1
      d
    }), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  )), "1 together in 2 rows of patient-level study S2")
  nominal <- suppressWarnings(add_integration(
    .cat_network(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE)
  ))
  expect_identical(unname(nominal$integration_specs$studies$S3$copula_cor),
                   diag(2))
})

test_that("each imputation draws one level per point", {
  frame <- function(k) {
    d <- .cat_ipd_frame(200)
    # The imputations differ in the association of `x` with the level.
    d$x <- d$x + 0.4 * k * d$g3
    d
  }
  agd <- set_agd(.cat_agd_frame(), "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", NA, NA))
  mi <- combine_data(set_ipd(imputations(frame(1), frame(2)), "trt", "y",
                             c("x", "g2", "g3")), agd)
  dat <- suppressWarnings(add_integration(
    mi, n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  for (d in dat$imputations) {
    X <- d$integration_points
    expect_true(all(X[1, , "g2"] + X[1, , "g3"] <= 1))
    expect_identical(d$integration_specs$studies[[1]]$categorical$g$name, "g")
  }
  expect_false(identical(dat$imputations[[1]]$int_copula_cor,
                         dat$imputations[[2]]$int_copula_cor))
})

# An arm reported overall and by tables on `x` and on the indicator `g3`.
.cat_table_agd <- function(sub, method = "primary", primary = NULL) {
  rows <- data.frame(
    trt = "B", sub = sub, n = c(200, 100, 100, 140, 60),
    r = c(60, 20, 40, 40, 20),
    x_mean = c(0, NA, NA, NA, NA), x_sd = c(1, NA, NA, NA, NA),
    g2_mean = c(0.4, NA, NA, NA, NA), g3_mean = c(0.3, NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x_mean", "g2_mean", "g3_mean"),
          cov_sds = c("x_sd", NA, NA),
          cov_types = c("continuous", "binary", "binary"), subgroup = "sub",
          subgroup_primary = primary, subgroup_method = method)
}

.cat_table_data <- function(agd, ...) {
  dat <- combine_data(set_ipd(.cat_ipd_frame(), "trt", "y",
                              c("x", "g2", "g3")), agd)
  suppressWarnings(add_integration(dat, n_int = 64L, verbose = FALSE,
                                   x = .cat_x(), ...))
}

test_that("a table on an indicator conditions on its level", {
  agd <- .cat_table_agd(c(NA, "x < 0", "x >= 0", "g3 == 0", "g3 == 1"),
                        primary = "g3")
  dat <- .cat_table_data(agd, g = categorical(g2 = g2_mean, g3 = g3_mean))
  X <- dat$integration_points
  rows <- dat$agd$data$.subgroup
  one <- which(rows == "g3 == 1")
  zero <- which(rows == "g3 == 0")
  expect_true(all(X[one, , "g3"] == 1 & X[one, , "g2"] == 0))
  expect_true(all(X[zero, , "g3"] == 0))
  # Given g3 == 0 the levels are the reference and g2, 0.3 and 0.4 of 0.7.
  expect_lte(abs(mean(X[zero, , "g2"]) - 0.4 / 0.7), 1 / 64)
  # g2 sits between the reference and g3: g2 == 0 holds two levels that are
  # not next to each other, refused by name.
  agd2 <- .cat_table_agd(c(NA, "x < 0", "x >= 0", "g2 == 0", "g2 == 1"),
                         primary = "g2")
  expect_error(.cat_table_data(agd2, g = categorical(g2 = g2_mean,
                                                     g3 = g3_mean)),
               "holds `g2` at 0, which is two levels of the ordered categorical")
  # A nominal group is independent of the others: `g3 == 0` holds the
  # reference and g2 at their probabilities renormalized over the two.
  nom <- .cat_table_data(agd, g = categorical(g2 = g2_mean, g3 = g3_mean,
                                              ordered = FALSE))
  Xn <- nom$integration_points
  expect_true(all(Xn[zero, , "g3"] == 0))
  expect_lte(abs(mean(Xn[zero, , "g2"]) - 0.4 / 0.7), 1 / 64)
})

test_that("a joint arm takes a group as a table and as a further covariate", {
  agd <- .cat_table_agd(c(NA, "x < 0", "x >= 0", "g3 == 0", "g3 == 1"),
                        method = "joint")
  dat <- .cat_table_data(agd, g = categorical(g2 = g2_mean, g3 = g3_mean))
  expect_identical(unname(dat$joint_cells[[1]]$covs), c("x", "g"))
  # Tables on `x` and on a binary `b`; the group is a further covariate.
  ipd <- .cat_ipd_frame(300)
  ipd$b <- as.integer(sin(1.3 * seq_len(300)) > 0)
  rows <- data.frame(
    trt = "B", sub = c(NA, "x < 0", "x >= 0", "b == 0", "b == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x_mean = c(0, NA, NA, NA, NA), x_sd = c(1, NA, NA, NA, NA),
    b_mean = c(0.4, NA, NA, NA, NA), g2_mean = c(0.3, NA, NA, NA, NA),
    g3_mean = c(0.3, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "b_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", NA, NA, NA),
                 cov_types = c("continuous", "binary", "binary", "binary"),
                 subgroup = "sub", subgroup_method = "joint")
  dat <- suppressWarnings(add_integration(
    combine_data(set_ipd(ipd, "trt", "y", c("x", "b", "g2", "g3")), agd),
    n_int = 64L, verbose = FALSE, x = .cat_x(),
    b = distr(qbern, prob = b_mean),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  cells <- dat$joint_cells[[1]]
  expect_identical(dimnames(cells$X)[[3]], c("x", "b", "g2", "g3"))
  expect_true(all(cells$X[, , "g2"] + cells$X[, , "g3"] <= 1))
  expect_identical(cells$j, c(1L, 2L))
  # The group's levels in the mixture of the cells at the cohort's shares.
  mix <- mlumr:::.joint_mixture(cells, "reported")
  expect_lte(abs(sum(mix$w * mix$X[, "g3"]) - 0.3), 2 / 64)
})

test_that("predict() refuses newdata rows that break a declared group", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  # A fit against a replaced backend, whose draws are placeholders.
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      result <- .capture_backend_result(
        .program_variable_names(model_name, stan_data)
      )
      result$draws <- result$draws[rep(1L, 4L), , drop = FALSE]
      result$draws[] <- rep(seq_len(ncol(result$draws)) / 100, each = 4L)
      result$chain_ids <- rep(1L, 4L)
      result
    },
    .package = "mlumr"
  )
  real <- suppressWarnings(suppressMessages(mlumr(
    dat, engine = "rstan", chains = 1, iter = 40, warmup = 20, seed = 2026,
    refresh = 0, verbose = FALSE
  )))
  bad <- data.frame(x = c(0, 1), g2 = c(1, 1), g3 = c(0, 1))
  expect_error(predict(real, newdata = bad),
               "`newdata` row 2 breaks the categorical group `g`")
  expect_error(marginal_effects(real, newdata = bad),
               "`newdata` row 2 breaks the categorical group `g`")
  expect_no_error(suppressWarnings(predict(real, newdata = bad[1, ])))
  # integration_sensitivity() refits the scenarios over the dimensions.
  sens <- suppressWarnings(suppressMessages(
    integration_sensitivity(real, cor_scale = 0, verbose = FALSE)
  ))
  expect_identical(unique(sens$scenario), c("original", "cor_scale 0"))
  cors <- attr(sens, "correlations")
  expect_identical(unique(cors$pair), "x~g")
  expect_identical(cors$cor_latent[cors$scenario == "cor_scale 0"], 0)
  nominal <- suppressWarnings(suppressMessages(mlumr(
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                   ordered = FALSE)),
    engine = "rstan", chains = 1, iter = 40, warmup = 20, seed = 2026,
    refresh = 0, verbose = FALSE
  )))
  expect_error(integration_sensitivity(nominal, cor_scale = 0, verbose = FALSE),
               "no pair of dimensions whose correlation can vary")
  fit <- structure(list(data = dat), class = "mlumr_fit")
  expect_error(mlumr:::.check_newdata_categorical(fit, bad),
               "`newdata` row 2 breaks the categorical group `g` \\(g2, g3\\)")
  expect_no_error(mlumr:::.check_newdata_categorical(fit, bad[1, ]))
  expect_error(mlumr:::.check_newdata_categorical(
    fit, data.frame(x = 0, g2 = 0.5, g3 = 0)
  ), "breaks the categorical group")
  if (requireNamespace("bit64", quietly = TRUE)) {
    long <- data.frame(x = 0, g2 = bit64::as.integer64(1), g3 = 0)
    expect_no_error(mlumr:::.check_newdata_categorical(fit, long))
  }
})

test_that("the expansion and the collapse of the points are inverse", {
  g <- list(g = list(name = "g", indicators = c("g2", "g3"), ordered = TRUE,
                     reference = "last"))
  Xd <- array(c(0.1, 0.2, 0.3, 2, 0, 1), c(1, 3, 2),
              dimnames = list(NULL, NULL, c("x", "g")))
  X <- mlumr:::.expand_points(Xd, g, c("x", "g2", "g3"))
  # Reference last: code 0 is g2, 1 is g3, 2 the reference.
  expect_identical(unname(X[1, , "g2"]), c(0, 1, 0))
  expect_identical(unname(X[1, , "g3"]), c(0, 0, 1))
  expect_identical(mlumr:::.collapse_points(X, g), Xd)
  expect_identical(mlumr:::.qcategorical(c(0.05, 0.5, 0.95), c(0.3, 0.3),
                                         "last"), c(0, 1, 2))
  expect_identical(mlumr:::.qcategorical(c(1e-20, 0.5), c(0.3, 0.3), "first",
                                         lower.tail = FALSE), c(2, 1))
})

test_that("the Stan data and stc() read the expanded points", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("cat_captured", "error", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  sd <- tryCatch(
    suppressWarnings(suppressMessages(mlumr(
      dat, engine = "rstan", chains = 1, iter = 20, warmup = 10, seed = 2026,
      refresh = 0, verbose = FALSE
    ))),
    cat_captured = function(e) e$stan_data
  )
  X <- sd$X_int
  expect_identical(dim(X), c(1L, 64L, 3L))
  # Centered columns: an indicator at 1 is the column's larger value.
  hi2 <- X[1, , 2] == max(X[1, , 2])
  hi3 <- X[1, , 3] == max(X[1, , 3])
  expect_false(any(hi2 & hi3))
  expect_identical(mean(hi2), mean(dat$integration_points[1, , "g2"]))
  st <- suppressWarnings(stc(dat))
  expect_true(is.finite(st$estimate))
})

test_that("a table on a group's score is refused by name in set_agd()", {
  rows <- data.frame(trt = "B", sub = c(NA, "stage == 0", "stage == 1",
                                        "stage == 2"),
                     n = c(200, 80, 60, 60), r = c(60, 20, 20, 20),
                     x_mean = c(0, NA, NA, NA), x_sd = c(1, NA, NA, NA),
                     g2_mean = c(0.3, NA, NA, NA),
                     g3_mean = c(0.3, NA, NA, NA))
  expect_error(
    set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x_mean", "g2_mean", "g3_mean"),
            cov_sds = c("x_sd", NA, NA), subgroup = "sub"),
    "names the group declared with categorical\\(\\) in add_integration\\(\\)"
  )
})

# An arm reported overall and by the levels of the group `g`.
.cat_level_rows <- function(sub, n = c(200, 80, 60, 60), r = c(70, 20, 25, 25)) {
  k <- length(sub)
  data.frame(trt = "B", sub = sub, n = n[seq_len(k)], r = r[seq_len(k)],
             x_mean = c(0, rep(NA, k - 1L)), x_sd = c(1, rep(NA, k - 1L)),
             g2_mean = c(0.3, rep(NA, k - 1L)),
             g3_mean = c(0.3, rep(NA, k - 1L)), stringsAsFactors = FALSE)
}

.cat_level_agd <- function(rows, ...) {
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x_mean", "g2_mean", "g3_mean"),
          cov_sds = c("x_sd", NA, NA), subgroup = "sub",
          subgroup_categorical = "g", ...)
}

.cat_level_data <- function(sub, ..., n = c(200, 80, 60, 60),
                            r = c(70, 20, 25, 25), n_int = 64L) {
  dat <- combine_data(set_ipd(.cat_ipd_frame(), "trt", "y", c("x", "g2", "g3")),
                      .cat_level_agd(.cat_level_rows(sub, n, r)))
  suppressWarnings(add_integration(dat, n_int = n_int, verbose = FALSE,
                                   x = .cat_x(), ...))
}

.cat_per_level <- c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"')

test_that("a table by the levels of an ordered group draws each row on its band", {
  dat <- .cat_level_data(.cat_per_level,
                         g = categorical(g2 = g2_mean, g3 = g3_mean))
  X <- dat$integration_points
  expect_identical(dat$agd$data$.subgroup, .cat_per_level[-1])
  code <- t(vapply(1:3, function(k) .cat_code(X, k), numeric(64)))
  expect_true(all(code[1, ] == 0) && all(code[2, ] == 1) && all(code[3, ] == 2))
  # The other covariate given the band: its mean rises with the level, and
  # the mixture of the rows at the level probabilities has the arm's mean.
  m <- rowMeans(X[, , "x"])
  expect_true(m[[1]] < m[[2]] && m[[2]] < m[[3]])
  expect_lt(abs(sum(c(0.4, 0.3, 0.3) * m)), 0.02)
  # Cumulative splits are contiguous ranges, refused when they are not.
  cum <- .cat_level_data(c(NA, 'g == "reference"', 'g %in% c("g2", "g3")'),
                         g = categorical(g2 = g2_mean, g3 = g3_mean),
                         n = c(200, 80, 120), r = c(70, 20, 50))
  expect_true(all(.cat_code(cum$integration_points, 2) %in% 1:2))
  expect_lte(abs(mean(.cat_code(cum$integration_points, 2) == 1) - 0.5),
             1 / 64)
  expect_error(
    .cat_level_data(c(NA, 'g %in% c("reference", "g3")', 'g == "g2"'),
                    g = categorical(g2 = g2_mean, g3 = g3_mean),
                    n = c(200, 140, 60), r = c(70, 45, 25)),
    "not next to each other in its order \\(reference, g2, g3\\)"
  )
})

test_that("a table by the levels of a nominal group renormalizes over the set", {
  dat <- .cat_level_data(c(NA, 'g %in% c("reference", "g3")', 'g == "g2"'),
                         g = categorical(g2 = g2_mean, g3 = g3_mean,
                                         ordered = FALSE),
                         n = c(200, 140, 60), r = c(70, 45, 25))
  X <- dat$integration_points
  code <- .cat_code(X, 1)
  expect_true(all(code %in% c(0, 2)))
  # Reference 0.4 and g3 0.3 renormalized: 4/7 and 3/7, within 1 / n_int.
  expect_lte(abs(mean(code == 0) - 4 / 7), 1 / 64)
  expect_true(all(.cat_code(X, 2) == 1))
  # The other covariate is that of the arm: the same points in both rows.
  expect_identical(X[1, , "x"], X[2, , "x"])
  expect_lt(abs(mean(X[1, , "x"])), 1e-12)
})

test_that("a table by a group's levels needs the group and its levels", {
  expect_error(
    .cat_level_data(.cat_per_level, g2 = distr(qbern, prob = g2_mean),
                    g3 = distr(qbern, prob = g3_mean)),
    "given no `g = categorical\\(...\\)`"
  )
  expect_error(
    .cat_level_data(c(NA, 'g == "reference"', 'g == "g2"', 'g == "g4"'),
                    g = categorical(g2 = g2_mean, g3 = g3_mean)),
    "names `g4`, which is not a level of the categorical group `g`"
  )
  expect_error(
    .cat_level_data(c(NA, 'g == "reference"', 'g == "g2"'), n = c(200, 120, 80),
                    r = c(70, 40, 30),
                    g = categorical(g2 = g2_mean, g3 = g3_mean)),
    "does not hold the level `g3` of `g`"
  )
  # set_agd(): the group must be listed, its rows name levels, and a level
  # sits in one row; a joint arm takes a table on a group.
  rows <- .cat_level_rows(.cat_per_level)
  expect_error(
    set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x_mean", "g2_mean", "g3_mean"),
            cov_sds = c("x_sd", NA, NA), subgroup = "sub"),
    "names levels of `g` by text"
  )
  expect_error(.cat_level_agd(.cat_level_rows(c(NA, "g <= 1", "g > 1"),
                                              n = c(200, 100, 100),
                                              r = c(70, 35, 35))),
               "cuts `g`, a categorical group")
  expect_error(.cat_level_agd(.cat_level_rows(
    c(NA, 'g %in% c("reference", "g2")', 'g %in% c("g2", "g3")'),
    n = c(200, 100, 100), r = c(70, 35, 35)
  )), "the level `g2` is in more than one row")
  expect_error(.cat_level_agd(rows, subgroup_method = "joint"),
               "takes exactly two complete tables per arm", fixed = TRUE)
  expect_error(set_agd(rows[1, -2], "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x_mean", "g2_mean", "g3_mean"),
                       cov_sds = c("x_sd", NA, NA), subgroup_categorical = "g"),
               "give `subgroup` too")
  expect_error(set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x_mean", "g2_mean", "g3_mean"),
                       cov_sds = c("x_sd", NA, NA), subgroup = "sub",
                       subgroup_categorical = "g2"),
               "names `g2`, a covariate of the model")
})

test_that("a per-level table identifies the level slopes the overall row cannot", {
  # Covariates g2 and g3 only: the relaxed model's comparator has three
  # parameters, the intercept and the two level slopes.
  ipd <- .cat_ipd_frame()
  rows <- .cat_level_rows(.cat_per_level)
  agd_of <- function(r, sub) {
    set_agd(r[, setdiff(names(r), c("x_mean", "x_sd"))], "trt",
            outcome_n = "n", outcome_r = "r",
            cov_means = c("g2_mean", "g3_mean"), subgroup = sub,
            subgroup_categorical = if (!is.null(sub)) "g")
  }
  integrate <- function(agd) {
    suppressWarnings(add_integration(
      combine_data(set_ipd(ipd, "trt", "y", c("g2", "g3")), agd),
      n_int = 64L, verbose = FALSE,
      g = categorical(g2 = g2_mean, g3 = g3_mean)
    ))
  }
  overall <- check_identification(integrate(agd_of(rows[1, ], NULL)),
                                  verbose = FALSE)
  table <- check_identification(integrate(agd_of(rows, "sub")),
                                verbose = FALSE)
  expect_identical(overall$n_distinct, 1L)
  expect_identical(overall$n_rows_needed, 3L)
  expect_identical(length(overall$singular_values[overall$singular_values >
                                                    1e-8]), 0L)
  expect_identical(table$n_distinct, 3L)
  expect_identical(table$n_rows_needed, 3L)
  # The rows' level profiles span both slope directions.
  expect_identical(sum(table$singular_values > 1e-8), 2L)
})

test_that("every newdata reader refuses a row that breaks a declared group", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  mock <- function(engine, model_name, stan_data, ...) {
    result <- .capture_backend_result(
      .program_variable_names(model_name, stan_data)
    )
    result$draws <- result$draws[rep(1L, 4L), , drop = FALSE]
    result$draws[] <- rep(seq_len(ncol(result$draws)) / 100, each = 4L)
    result$chain_ids <- rep(1L, 4L)
    result
  }
  local_mocked_bindings(.mlumr_fit_backend = mock, .package = "mlumr")
  fit <- suppressWarnings(suppressMessages(mlumr(
    dat, engine = "rstan", chains = 1, iter = 40, warmup = 20, seed = 2026,
    refresh = 0, verbose = FALSE
  )))
  bad <- data.frame(x = c(0, 1), g2 = c(1, 1), g3 = c(0, 1))
  msg <- "`newdata` row 2 breaks the categorical group `g`"
  expect_error(conditional_effects(fit, newdata = bad), msg)
  expect_error(conditional_predict(fit, newdata = bad), msg)
  expect_error(posterior_ranks(fit, FALSE, newdata = bad), msg)
  expect_error(predict(fit, newdata = bad, baseline = 0.3), msg)
  # Data of the second shape: its estimands read the profiles too.
  net <- suppressWarnings(add_integration(
    .cat_network(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  nfit <- suppressWarnings(suppressMessages(mlumr(
    net, model = "spfa", engine = "rstan", chains = 1, iter = 40, warmup = 20, seed = 2026,
    refresh = 0, verbose = FALSE
  )))
  expect_error(mlumr:::.target_rows(nfit, NA_integer_, bad), msg)
})


test_that("the reference level takes a label of its own", {
  expect_error(categorical(a = 0.2, b = 0.3, reference_label = "a"),
               "`reference_label` is \"a\", which is also a listed level")
  expect_error(categorical(a = 0.2, b = 0.3, reference_label = NA_character_),
               "`reference_label` must be one non-empty text value")
  expect_error(.cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean,
                                              reference_label = "x")),
               "labels its reference level \"x\", which is a covariate")
  sub <- c(NA, 'g == "stage1"', 'g == "g2"', 'g == "g3"')
  dat <- .cat_level_data(sub, g = categorical(g2 = g2_mean, g3 = g3_mean,
                                              reference_label = "stage1"))
  expect_true(all(.cat_code(dat$integration_points, 1) == 0))
  st <- dat$integration_specs$studies[[1]]
  expect_identical(st$categorical$g$reference_label, "stage1")
  shares <- attr(compare_populations(dat), "category_levels")
  agd_share <- shares[shares$study == "AgD_Study", ]
  expect_identical(agd_share$level, c("stage1", "g2", "g3"))
  expect_equal(agd_share$share, c(0.4, 0.3, 0.3), tolerance = 1e-12)
  # The default label is not a level of this group.
  expect_error(.cat_level_data(.cat_per_level,
                               g = categorical(g2 = g2_mean, g3 = g3_mean,
                                               reference_label = "stage1")),
               "names `reference`, which is not a level.*`stage1`")
})

test_that("rows on a group's levels fix the indicators they hold to one value", {
  # Covariates g2 and g3 only, before add_integration(): the declared
  # distributions decide which covariates can vary on a row.
  rows <- .cat_level_rows(.cat_per_level)
  agd <- set_agd(rows[, setdiff(names(rows), c("x_mean", "x_sd"))], "trt",
                 outcome_n = "n", outcome_r = "r",
                 cov_means = c("g2_mean", "g3_mean"), subgroup = "sub",
                 subgroup_categorical = "g")
  dat <- combine_data(set_ipd(.cat_ipd_frame(), "trt", "y", c("g2", "g3")),
                      agd)
  spread <- mlumr:::.agd_row_spread(dat, x_int = NULL)
  expect_false(any(spread))
  # A consumer: the rows whose event probabilities can differ. A row of one
  # level has none; the overall arm before the table held them all.
  expect_identical(mlumr:::.binomial2_rows_that_vary(dat, function(n, r) TRUE),
                   integer(0))
  cum <- .cat_level_rows(c(NA, 'g == "reference"', 'g %in% c("g2", "g3")'),
                         n = c(200, 80, 120), r = c(70, 20, 50))
  agd <- set_agd(cum[, setdiff(names(cum), c("x_mean", "x_sd"))], "trt",
                 outcome_n = "n", outcome_r = "r",
                 cov_means = c("g2_mean", "g3_mean"), subgroup = "sub",
                 subgroup_categorical = "g")
  dat <- combine_data(set_ipd(.cat_ipd_frame(), "trt", "y", c("g2", "g3")),
                      agd)
  spread <- mlumr:::.agd_row_spread(dat, x_int = NULL)
  expect_identical(unname(spread[1, ]), c(FALSE, FALSE))
  expect_identical(unname(spread[2, ]), c(TRUE, TRUE))
  expect_identical(mlumr:::.binomial2_rows_that_vary(dat, function(n, r) TRUE),
                   2L)
  # After add_integration() the declaration names the indicators.
  int <- suppressWarnings(add_integration(
    dat, n_int = 64L, verbose = FALSE,
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  expect_identical(mlumr:::.agd_row_spread(int, x_int = NULL), spread)
})

# One arm reported by level (`lvl`) and by a cumulative split (`cum`).
.cat_two_tables <- function(cum_n = c(80, 120), cum_r = c(20, 50),
                            primary = "lvl") {
  rows <- data.frame(
    trt = "B",
    sub = c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"',
            'g == "reference"', 'g %in% c("g2", "g3")'),
    tab = c(NA, "lvl", "lvl", "lvl", "cum", "cum"),
    n = c(200, 80, 60, 60, cum_n), r = c(70, 20, 25, 25, cum_r),
    x_mean = c(0, rep(NA, 5)), x_sd = c(1, rep(NA, 5)),
    g2_mean = c(0.3, rep(NA, 5)), g3_mean = c(0.3, rep(NA, 5)),
    stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x_mean", "g2_mean", "g3_mean"),
          cov_sds = c("x_sd", NA, NA), subgroup = "sub",
          subgroup_table = "tab", subgroup_primary = primary,
          subgroup_categorical = "g")
}

test_that("two tables of one group are checked against each other", {
  expect_message(agd <- .cat_two_tables(),
                 "table `lvl` of the categorical group `g` refines table `cum`")
  expect_identical(agd$data$.subgroup,
                   c('g == "reference"', 'g == "g2"', 'g == "g3"'))
  # The totals agree overall (200 and 70) but not on {g2, g3}.
  expect_error(
    suppressMessages(.cat_two_tables(cum_n = c(80, 120), cum_r = c(25, 45))),
    paste0("tables `lvl` and `cum` of the categorical group `g` disagree on ",
           "the levels \\{reference\\}: `lvl` counts 20 events and `cum` ",
           "counts 25")
  )
  expect_message(.cat_two_tables(primary = "cum"),
                 "Naming `lvl` in `subgroup_primary` would fit the finer one")
})

test_that("the likelihood of two tables of one group counts each patient once", {
  agd <- suppressMessages(.cat_two_tables())
  dat <- suppressWarnings(add_integration(
    combine_data(set_ipd(.cat_ipd_frame(), "trt", "y", c("x", "g2", "g3")),
                 agd),
    n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("cat_captured", "error", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  sd <- tryCatch(
    suppressWarnings(suppressMessages(mlumr(
      dat, engine = "rstan", chains = 1, iter = 20, warmup = 10, seed = 2026,
      refresh = 0, verbose = FALSE
    ))),
    cat_captured = function(e) e$stan_data
  )
  # The aggregate log likelihood at a common event probability is that of
  # the fitted table alone: 200 patients, not 400.
  p <- 0.35
  ll <- sum(stats::dbinom(sd$r_agd, sd$n_agd, p, log = TRUE))
  expect_identical(sum(sd$n_agd), 200L)
  expect_equal(ll, sum(stats::dbinom(c(20, 25, 25), c(80, 60, 60), p,
                                     log = TRUE)), tolerance = 1e-12)
  both <- sum(stats::dbinom(c(20, 25, 25, 20, 50), c(80, 60, 60, 80, 120), p,
                            log = TRUE))
  expect_gt(abs(ll - both), 1)
})

# A drawn row and a row given as strata, one stratum per level of `g`.
.cat_strata_data <- function(strata = data.frame(
  row = 1, x = c(-0.5, 0, 0.5), g2 = c(0, 1, 0), g3 = c(0, 0, 1),
  count = c(40, 30, 30)
)) {
  agd <- set_agd(data.frame(trt = "B", n = c(100, 120), r = c(40, 50),
                            x_mean = c(0, 0.2), x_sd = 1,
                            g2_mean = c(0.3, 0.3), g3_mean = c(0.3, 0.2)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", NA, NA))
  agd <- suppressWarnings(set_strata(agd, strata))
  combine_data(set_ipd(.cat_ipd_frame(), "trt", "y", c("x", "g2", "g3")), agd)
}

test_that("a row given as strata is judged at its patients' weights", {
  for (n in c(64L, 256L)) {
    dat <- .cat_integrate(.cat_strata_data(),
                          g = categorical(g2 = g2_mean, g3 = g3_mean),
                          n_int = n)
    ci <- suppressWarnings(check_integration(
      dat, x = .cat_x(), g = categorical(g2 = g2_mean, g3 = g3_mean),
      verbose = FALSE
    ))
    m <- ci$marginals
    # The padding copies weigh nothing: the CDFs of the two grids are both
    # 0.4 and 0.7, so the resolution error is 0 at any n_int.
    expect_identical(m$resolution_error[m$covariate == "g" & m$agd_row == 1],
                     0)
  }
  # A padding copy given an impossible profile carries no mass and raises
  # nothing; a stratum point with mass does.
  pad <- which(dat$integration_counts[1, ] == 0)[[1L]]
  odd <- dat
  odd$integration_points[1, pad, c("g2", "g3")] <- 1
  expect_no_error(suppressWarnings(check_integration(
    odd, x = .cat_x(), g = categorical(g2 = g2_mean, g3 = g3_mean),
    verbose = FALSE
  )))
  real <- which(dat$integration_counts[1, ] > 0)[[1L]]
  odd$integration_points[1, real, c("g2", "g3")] <- 1
  expect_error(suppressWarnings(check_integration(
    odd, x = .cat_x(), g = categorical(g2 = g2_mean, g3 = g3_mean),
    verbose = FALSE
  )), "0.4 of the mass of aggregate row 1")
})

test_that("strata that break a declared group are refused", {
  bad <- data.frame(row = 1, x = c(-0.5, 0, 0.5), g2 = c(0, 1, 1),
                    g3 = c(0, 0, 1), count = c(40, 30, 30))
  expect_error(
    .cat_integrate(.cat_strata_data(bad),
                   g = categorical(g2 = g2_mean, g3 = g3_mean)),
    "strata of aggregate row 1 \\(set_strata\\(\\)\\) hold profiles that break"
  )
})

test_that("strata rows give their patients' level shares and keep out of scenarios", {
  dat <- .cat_integrate(.cat_strata_data(),
                        g = categorical(g2 = g2_mean, g3 = g3_mean))
  pops <- mlumr:::.agd_population_rows(dat, "AgD_Study", c("x", "g2", "g3"),
                                       moments = FALSE)
  rows <- mlumr:::.population_rows(dat, c("x", "g2", "g3"), FALSE)
  shares <- mlumr:::.categorical_level_shares(rows, mlumr:::.data_groups(dat),
                                              c("x", "g2", "g3"))
  agd_share <- shares[shares$study == "AgD_Study", ]
  # Row 1 (100 patients: 0.4, 0.3, 0.3) and row 2 (120, drawn: 0.5, 0.3,
  # 0.2), mixed at their patients' shares.
  expect_equal(agd_share$share,
               (100 * c(0.4, 0.3, 0.3) + 120 * c(0.5, 0.3, 0.2)) / 220,
               tolerance = 1 / 64)
  expect_equal(sum(pops$q), 1, tolerance = 1e-12)
  # A scenario rebuilds the drawn row; the row of strata keeps its strata
  # and has no realized correlation to report.
  sc <- mlumr:::.regenerate_integration(dat, .cat_latent(0), "Scenario s")$data
  expect_identical(sc$integration_points[1, , ], dat$integration_points[1, , ])
  tab <- mlumr:::.row_correlations(sc$integration_points, sc$agd$data,
                                   sc$integration_specs,
                                   mlumr:::.strata_rows_of(sc),
                                   sc$integration_counts)
  expect_identical(unique(tab$agd_row), 2L)
})

test_that("a source margin in cor_margins is checked as a declaration is", {
  supplied <- function(margin) {
    .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean),
                   cor = .cat_latent(0.3), cor_adjust = "spearman",
                   cor_margins = list(g = margin))
  }
  expect_error(supplied(categorical(g2 = 0.6, g3 = 0.6)),
               paste0("source margin of the categorical group `g` in ",
                      "`cor_margins` sum to 1.2 \\(g2 0.6, g3 0.6\\)"))
  expect_error(supplied(categorical(g2 = -0.2, g3 = 0.5)),
               paste0("source margin of the categorical group `g` in ",
                      "`cor_margins` are not probabilities: g2 -0.2, g3 0.5"))
  expect_message(supplied(categorical(g2 = 0.503, g3 = 0.503)),
                 "source margin of the categorical group `g` in `cor_margins`")
  expect_no_error(supplied(categorical(g2 = 0.2, g3 = 0.2)))
})

test_that("level masses refuse what is not a set of probabilities", {
  expect_error(mlumr:::.categorical_masses(c(0.6, 0.6)),
               "not those of a categorical group")
  expect_error(mlumr:::.categorical_masses(c(-0.2, 0.5)),
               "not those of a categorical group")
  expect_error(mlumr:::.qcategorical(0.5, c(0.6, 0.6)),
               "not those of a categorical group")
  expect_identical(mlumr:::.categorical_masses(c(0.2, 0.3)), c(0.5, 0.2, 0.3))
})

test_that("a stored specification is checked again when its points are rebuilt", {
  dat <- .cat_integrate(g = categorical(g2 = g2_mean, g3 = g3_mean))
  dat$integration_specs$studies[[1]]$ds$g$args$prob <- c(g2 = 0.6, g3 = 0.6)
  expect_error(mlumr:::.regenerate_integration(dat),
               "categorical group `g` on aggregate row 1 sum to 1.2")
})

test_that("a row of a nominal table that holds no declared mass is refused", {
  expect_error(
    .cat_level_data(c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"'),
                    g = categorical(g2 = g2_mean, g3 = 0, ordered = FALSE)),
    "holds only levels to which the declared probabilities give no patients"
  )
})

# Ordered outcomes with a categorical covariate group.
.cat_ordered_data <- function(agd_rows = NULL) {
  cats <- c("none", "mild", "severe")
  ipd <- .cat_ipd_frame(240)
  ipd$y <- rep(cats, 80)
  ipd$study <- "S1"
  agd <- data.frame(trt = "B", study = "S2", c1 = 40, c2 = 30, c3 = 30,
                    x_mean = 0, x_sd = 1, g2_mean = 0.3, g3_mean = 0.3)
  combine_data(
    set_ipd(ipd, "trt", "y", c("x", "g2", "g3"), family = "ordered",
            study = "study", categories = cats),
    set_agd(agd, "trt", family = "ordered", outcome_r = c("c1", "c2", "c3"),
            categories = cats, cov_means = c("x_mean", "g2_mean", "g3_mean"),
            cov_sds = c("x_sd", NA, NA), study = "study")
  )
}

test_that("ordered outcome rows take a categorical covariate group", {
  dat <- suppressWarnings(add_integration(
    .cat_ordered_data(), n_int = 64L, verbose = FALSE, x = .cat_x(),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  X <- dat$integration_points
  expect_identical(dimnames(X)[[3]], c("x", "g2", "g3"))
  expect_true(all(X[1, , "g2"] + X[1, , "g3"] <= 1))
  expect_lte(abs(mean(X[1, , "g3"]) - 0.3), 1 / 64)
})

# Every path by which data reach a stored specification with a declared
# group. Each builder returns integrated data (or imputed data); the same
# invariants are asserted on all of them, so that a path added later meets
# them too.
.cat_paths <- function(ordered = TRUE) {
  g <- function(ordered_group = ordered) {
    categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered_group)
  }
  strata3 <- function(rows) {
    data.frame(row = rep(rows, each = 3), x = rep(c(-0.5, 0, 0.5), length(rows)),
               g2 = rep(c(0, 1, 0), length(rows)),
               g3 = rep(c(0, 0, 1), length(rows)), count = 40)
  }
  network_strata <- function() {
    agd <- set_agd(data.frame(trt = c("C", "B"), study = c("S3", "S4"),
                              n = 120, r = 40, x_mean = 0, x_sd = 1,
                              g2_mean = 1 / 3, g3_mean = 1 / 3),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x_mean", "g2_mean", "g3_mean"),
                   cov_sds = c("x_sd", NA, NA), study = "study")
    agd <- suppressWarnings(set_strata(agd, strata3(1:2)))
    ipd <- function(trt, study) {
      d <- .cat_ipd_frame(150)
      d$trt <- trt
      d$study <- study
      set_ipd(d, "trt", "y", c("x", "g2", "g3"), study = "study")
    }
    combine_data(ipd = list(ipd("A", "S1"), ipd("B", "S2")), agd = list(agd))
  }
  joint <- function() {
    ipd <- .cat_ipd_frame(300)
    ipd$b <- as.integer(sin(1.3 * seq_len(300)) > 0)
    rows <- data.frame(
      trt = "B", sub = c(NA, "x < 0", "x >= 0", "b == 0", "b == 1"),
      n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
      x_mean = c(0, NA, NA, NA, NA), x_sd = c(1, NA, NA, NA, NA),
      b_mean = c(0.4, NA, NA, NA, NA), g2_mean = c(0.3, NA, NA, NA, NA),
      g3_mean = c(0.3, NA, NA, NA, NA)
    )
    agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x_mean", "b_mean", "g2_mean", "g3_mean"),
                   cov_sds = c("x_sd", NA, NA, NA),
                   cov_types = c("continuous", "binary", "binary", "binary"),
                   subgroup = "sub", subgroup_method = "joint")
    suppressWarnings(add_integration(
      combine_data(set_ipd(ipd, "trt", "y", c("x", "b", "g2", "g3")), agd),
      n_int = 64L, verbose = FALSE, x = .cat_x(),
      b = distr(qbern, prob = b_mean), g = g()
    ))
  }
  alone <- function() {
    ipd <- .cat_ipd_frame()
    cols <- c("trt", "n", "r", "g2_mean", "g3_mean")
    agd <- set_agd(.cat_agd_frame()[, cols],
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("g2_mean", "g3_mean"))
    suppressWarnings(add_integration(
      combine_data(set_ipd(ipd, "trt", "y", c("g2", "g3")), agd),
      n_int = 64L, verbose = FALSE, g = g()
    ))
  }
  imputed <- function() {
    frame <- function(k) {
      d <- .cat_ipd_frame(200)
      d$x <- d$x + 0.4 * k * d$g3
      d
    }
    agd <- set_agd(.cat_agd_frame(), "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x_mean", "g2_mean", "g3_mean"),
                   cov_sds = c("x_sd", NA, NA))
    suppressWarnings(add_integration(
      combine_data(set_ipd(imputations(frame(1), frame(2)), "trt", "y",
                           c("x", "g2", "g3")), agd),
      n_int = 64L, verbose = FALSE, x = .cat_x(), g = g()
    ))
  }
  net <- function(...) {
    suppressWarnings(add_integration(.cat_network(), n_int = 64L,
                                     verbose = FALSE, x = .cat_x(), ...))
  }
  list(
    "two treatments, drawn rows" = function() .cat_integrate(g = g()),
    "two treatments, nominal group" = function() {
      .cat_integrate(g = g(FALSE))
    },
    "two treatments, the group alone" = alone,
    "two treatments, supplied correlation" = function() {
      .cat_integrate(g = g(), cor = .cat_latent(if (ordered) 0.3 else 0),
                     cor_adjust = "none")
    },
    "two treatments, one row given as strata" = function() {
      .cat_integrate(.cat_strata_data(), g = g())
    },
    "two treatments, every row given as strata" = function() {
      both <- strata3(1:2)
      both$count <- c(40, 30, 30, 40, 40, 40)
      .cat_integrate(.cat_strata_data(both), g = g())
    },
    "two treatments, table by level" = function() {
      .cat_level_data(.cat_per_level, g = g())
    },
    "two treatments, joint arm" = joint,
    "several studies, estimated correlation" = function() net(g = g()),
    "several studies, by_study" = function() {
      net(g = g(), by_study = list(S4 = list(g = categorical(
        g2 = 0.1, g3 = 0.6, ordered = ordered
      ))))
    },
    "several studies, supplied correlation" = function() {
      net(g = g(), cor = .cat_latent(if (ordered) 0.3 else 0),
          cor_adjust = "none")
    },
    "several studies, no patient-level data" = function() {
      agd <- set_agd(data.frame(trt = c("C", "B"), study = c("S3", "S4"),
                                n = 100, r = 40, x_mean = 0, x_sd = 1,
                                g2_mean = 0.3, g3_mean = 0.3),
                     "trt", outcome_n = "n", outcome_r = "r",
                     cov_means = c("x_mean", "g2_mean", "g3_mean"),
                     cov_sds = c("x_sd", NA, NA), study = "study")
      suppressWarnings(suppressMessages(add_integration(
        combine_data(agd = list(agd)), n_int = 64L, verbose = FALSE,
        x = .cat_x(), g = g()
      )))
    },
    "several studies, every aggregate row given as strata" = function() {
      suppressWarnings(add_integration(network_strata(), n_int = 64L,
                                       verbose = FALSE, x = .cat_x(),
                                       g = g()))
    },
    "imputations" = imputed
  )
}

test_that("every path to a stored specification keeps the declaration", {
  check <- function(d, label) {
    info <- function(what) sprintf("%s: %s", label, what)
    groups <- mlumr:::.data_groups(d)
    expect_identical(names(groups), "g", label = info("stored declaration"))
    # Every study holds the declaration, its strata-only studies included.
    held <- vapply(d$integration_specs$studies, function(st) {
      identical(names(mlumr:::.spec_groups(st)), "g")
    }, logical(1))
    expect_true(all(held), label = info("declaration in every study"))
    bad <- as.data.frame(as.list(stats::setNames(rep(0, length(d$covariates)),
                                                 d$covariates)))
    bad$g2 <- 1
    bad$g3 <- 1
    expect_error(mlumr:::.check_newdata_categorical(list(data = d), bad),
                 "breaks the categorical group `g`",
                 label = info("impossible newdata profile"))
    shares <- attr(compare_populations(d), "category_levels")
    agd_studies <- unique(as.character(d$agd$data$.study))
    expect_true(all(agd_studies %in% shares$study),
                label = info("level shares of every aggregate study"))
    expect_no_error(mlumr:::.check_categorical_points(
      d$integration_points, groups, "points",
      mlumr:::.point_weights(d$integration_counts)
    ))
    again <- mlumr:::.regenerate_integration(d)$data
    expect_identical(again$integration_points, d$integration_points,
                     label = info("rebuild"))
    finer <- mlumr:::.integration_at_n_int(d, 128L)
    expect_identical(names(mlumr:::.data_groups(finer)), "g",
                     label = info("declaration at another resolution"))
    expect_no_error(mlumr:::.check_categorical_points(
      finer$integration_points, groups, "points",
      mlumr:::.point_weights(finer$integration_counts)
    ))
    # Saved and read back, as a fit's data are.
    path <- tempfile(fileext = ".rds")
    on.exit(unlink(path))
    saveRDS(d, path)
    back <- readRDS(path)
    expect_identical(mlumr:::.data_groups(back), groups,
                     label = info("declaration read back"))
    expect_identical(mlumr:::.regenerate_integration(back)$data$integration_points,
                     d$integration_points, label = info("rebuild read back"))
  }
  for (label in names(.cat_paths())) {
    d <- .cat_paths()[[label]]()
    if (inherits(d, "mlumr_mi_data")) {
      for (k in seq_along(d$imputations)) {
        check(d$imputations[[k]], sprintf("%s %d", label, k))
      }
    } else {
      check(d, label)
    }
  }
})


test_that("the three readers of the association table agree on every path", {
  paths <- .cat_paths(ordered = FALSE)
  for (label in names(paths)) {
    d <- suppressWarnings(suppressMessages(paths[[label]]()))
    each <- if (inherits(d, "mlumr_mi_data")) d$imputations else list(d)
    for (one in each) {
      stored <- one$integration_specs$independence
      read <- nominal_independence(one)
      expect_identical(stored, read,
                       label = sprintf("%s: stored and read", label))
      # No patients, or no covariate beside the group: no pair to test.
      if (is.null(one$ipd$data) || !nrow(one$ipd$data) ||
            identical(one$covariates, c("g2", "g3"))) {
        expect_null(stored, label = sprintf("%s: no table", label))
        next
      }
      expect_s3_class(stored, "mlumr_nominal_independence")
      # check_integration() takes two-treatment data without a joint arm.
      two <- !mlumr:::.is_network_data(one) &&
        !label %in% c("two treatments, joint arm",
                      "two treatments, the group alone")
      if (two) {
        dots <- list(x = .cat_x(), g = categorical(g2 = g2_mean, g3 = g3_mean,
                                                   ordered = FALSE))
        ci <- suppressWarnings(do.call(check_integration,
                                       c(list(one, verbose = FALSE), dots)))
        expect_identical(ci$nominal_independence, stored,
                         label = sprintf("%s: check_integration()", label))
      }
    }
  }
})
