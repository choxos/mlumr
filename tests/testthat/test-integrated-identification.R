# The identification of a layout is judged on the rows the likelihood reads:
# the means of each aggregate row's integration points under the identity
# link of the normal family, and the whole point set under every other link.
# Aggregate rows whose declared means differ can still be merged by
# integration; the fixtures merge them by construction, giving the second row
# the first row's integration points.

# Three treatments: A and B with patients, C with two aggregate rows that
# declare different marker prevalences. `merge` gives the second C row the
# first row's points. The declared prevalences are close enough that the
# merged row's points still match its declared mean to a quarter of an SD.
.merged_data <- function(family = c("normal", "binomial"), merge = TRUE,
                         marker = c(0.3, 0.35)) {
  family <- match.arg(family)
  patients <- function(trt, x) {
    i <- seq_along(x)
    y <- if (family == "normal") {
      46 + 4 * x + (i %% 7L) - 3
    } else {
      as.integer(((i * 37L) %% 101L) < 45L)
    }
    set_ipd(data.frame(study = paste("Trial", trt), trt = trt, marker = x,
                       age = 48 + i %% 25, y = y),
            "trt", "y", c("age", "marker"), family = family, study = "study")
  }
  a <- patients("A", rep(c(rep(1L, 7), rep(0L, 3)), 10))
  b <- patients("B", rep(0:1, 50))
  k <- seq_along(marker) - 1
  agd <- data.frame(study = "Trial C", trt = "C", n = 100, r = 35 + 4 * k,
                    y = 49 + 2 * k, se = 1, age_mean = 60, age_sd = 10,
                    marker_mean = marker)
  args <- list(agd, "trt", family = family, outcome_n = "n",
               cov_means = c("age_mean", "marker_mean"),
               cov_sds = c("age_sd", NA), cov_types = c("continuous", "binary"),
               study = "study")
  args <- c(args, if (family == "normal") {
    list(outcome_mean = "y", outcome_se = "se")
  } else {
    list(outcome_r = "r")
  })
  dat <- add_integration(combine_data(list(a, b), do.call(set_agd, args)),
                         n_int = 64L, verbose = FALSE,
                         age = distr(qnorm, mean = age_mean, sd = age_sd),
                         marker = distr(qbern, prob = marker_mean))
  if (merge) dat$integration_points[2L, , ] <- dat$integration_points[1L, , ]
  dat
}

.c_marker <- function(tab) tab[tab$label %in% "C" & tab$covariate == "marker", ]

test_that("normal identity rows merged by integration are not identified", {
  dat <- .merged_data("normal")
  # The declared means alone would identify the slope.
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       relax = "marker")
  declared <- dat
  declared$integration_points <- NULL
  expect_true(.c_marker(mlumr:::.identification_table(declared,
                                                      skeleton))$identified)
  tab <- mlumr:::.identification_table(dat, skeleton)
  row <- .c_marker(tab)
  expect_false(row$identified)
  expect_match(row$reason, "integration merged aggregate rows 1 and 2",
               fixed = TRUE)
  expect_match(row$reason, "declared `marker` means 0.3 and 0.35",
               fixed = TRUE)
  expect_match(row$reason, "use more integration points", fixed = TRUE)
  # The shared age slope is identified through the patient-level studies.
  expect_true(tab$identified[tab$covariate == "age"])

  # Under the identity link only the means of the points matter: rows with
  # equal marker means and different age points still lose the marker slope.
  ages <- .merged_data("normal", merge = FALSE, marker = c(0.3, 0.35))
  ages$integration_points[2L, , "marker"] <-
    ages$integration_points[1L, , "marker"]
  ages$integration_points[2L, , "age"] <-
    ages$integration_points[2L, , "age"] + 1
  expect_false(.c_marker(mlumr:::.identification_table(ages,
                                                       skeleton))$identified)

  # mlumr() refuses the layout before it reaches the sampler.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.several_fit(dat, model = "relaxed", relax = "marker"),
               "group 'C', covariate marker (integration merged", fixed = TRUE)
  expect_null(env$calls)

  # With a third row the slope is identified, and the merged rows count
  # once in the geometry, as the likelihood reads them.
  three <- .merged_data("normal", marker = c(0.3, 0.35, 0.6))
  out <- check_identification(three, model = "relaxed", relax = "marker",
                              verbose = FALSE)
  expect_true(.c_marker(out$parameters)$identified)
  expect_identical(out$geometry$n_distinct, 2L)

  # check_identification() says the same.
  out <- check_identification(dat, model = "relaxed", relax = "marker",
                              verbose = FALSE)
  expect_false(.c_marker(out$parameters)$identified)
  expect_identical(.c_marker(out$parameters)$basis, "none")
  printed <- utils::capture.output(
    check_identification(dat, model = "relaxed", relax = "marker")
  )
  expect_true(any(grepl("NOT IDENTIFIED: integration merged", printed,
                        fixed = TRUE)))
})

test_that("rows the integration keeps apart keep their verdict", {
  for (family in c("normal", "binomial")) {
    dat <- .merged_data(family, merge = FALSE, marker = c(0.2, 0.6))
    expect_false(identical(dat$integration_points[1L, , ],
                           dat$integration_points[2L, , ]))
    lay <- mlumr:::.build_layout(dat, model = "relaxed", relax = "marker")
    expect_true(all(lay$identification$identified), label = family)
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    fit <- .several_fit(dat, model = "relaxed", relax = "marker")
    expect_identical(env$calls, 1L)
    expect_true(all(fit$layout$identification$identified))
  }
})

test_that("binary rows on the same integration points are not identified", {
  dat <- .merged_data("binomial")
  expect_error(mlumr:::.build_layout(dat, model = "relaxed", relax = "marker"),
               "group 'C', covariate marker (integration merged", fixed = TRUE)
  expect_error(mlumr:::.build_layout(dat, model = "relaxed", relax = "marker"),
               "on the same 64 integration points", fixed = TRUE)
  skeleton <- mlumr:::.layout_skeleton(dat, model = "relaxed",
                                       relax = "marker")
  tab <- mlumr:::.identification_table(dat, skeleton)
  expect_false(.c_marker(tab)$identified)
  expect_true(tab$identified[tab$covariate == "age"])
  # A zero stored as -0 on one row is the same point to the likelihood.
  signed <- dat
  g <- signed$integration_points[2L, , ]
  g[g == 0] <- -0
  signed$integration_points[2L, , ] <- g
  expect_false(.c_marker(mlumr:::.identification_table(signed,
                                                       skeleton))$identified)
  # With a third row the slope is identified, and the merged rows count
  # once where the report counts rows.
  three <- .merged_data("binomial", marker = c(0.3, 0.35, 0.6))
  out <- check_identification(three, model = "relaxed", relax = "marker",
                              verbose = FALSE)
  expect_true(.c_marker(out$parameters)$identified)
  expect_identical(out$geometry$n_rows, 3L)
  expect_identical(out$geometry$n_distinct, 2L)
})

test_that("a shared slope stays identified through other studies", {
  for (family in c("normal", "binomial")) {
    dat <- .merged_data(family)
    lay <- mlumr:::.build_layout(dat, model = "spfa")
    expect_true(all(lay$identification$identified), label = family)
    out <- check_identification(dat, model = "spfa", verbose = FALSE)
    s <- out$sources
    expect_identical(unique(s$role[s$study == "Trial C"]), "borrows")
    expect_identical(out$parameters$basis, rep("patient-level", 2L))
  }
})

test_that("merged rows leave the slope out of the aggregate likelihood", {
  # Normal identity: each row's mean is alpha + beta * (mean of its points).
  dat <- .merged_data("normal")
  m <- dat$integration_points[, , "marker"]
  p <- rowMeans(m)
  expect_identical(p[[1L]], p[[2L]])
  loglik <- function(beta) {
    alpha <- 50 - beta * p[[1L]]
    c(ll = sum(stats::dnorm(c(49, 51), alpha + beta * p, 1, log = TRUE)),
      target = alpha + beta * 0.7)
  }
  five <- loglik(5)
  fifteen <- loglik(15)
  expect_equal(five[["ll"]], fifteen[["ll"]], tolerance = 1e-12)
  expect_gt(abs(five[["target"]] - fifteen[["target"]]), 3)

  # Binary: with the same points the two rows have one probability, so two
  # marker odds ratios with compensating intercepts fit them equally.
  dat <- .merged_data("binomial")
  g <- dat$integration_points
  risk <- function(alpha, or, x) {
    mean(stats::plogis(alpha + 0.03 * (x[, "age"] - 60) +
                         log(or) * x[, "marker"]))
  }
  target <- cbind(age = 48 + seq_len(100) %% 25,
                  marker = rep(c(rep(1, 7), rep(0, 3)), 10))
  fit_or <- function(or) {
    alpha <- stats::uniroot(function(a) risk(a, or, g[1L, , ]) - 0.37,
                            c(-10, 10), tol = 1e-13)$root
    probs <- c(risk(alpha, or, g[1L, , ]), risk(alpha, or, g[2L, , ]))
    c(ll = sum(stats::dbinom(c(35, 39), 100, probs, log = TRUE)),
      target = risk(alpha, or, target))
  }
  low <- fit_or(1.25)
  high <- fit_or(3)
  expect_equal(low[["ll"]], high[["ll"]], tolerance = 1e-10)
  expect_gt(abs(low[["target"]] - high[["target"]]), 0.05)
})

test_that("the geometry counts rows by the group's own covariates", {
  # Rows 1 and 2 share their marker points and differ in age, a shared
  # slope: for the marker slope of C they are one row.
  dat <- .merged_data("normal", merge = FALSE, marker = c(0.3, 0.35, 0.6))
  pts <- dat$integration_points
  pts[2L, , "marker"] <- pts[1L, , "marker"]
  pts[2L, , "age"] <- pts[2L, , "age"] + 1
  dat$integration_points <- pts
  out <- check_identification(dat, model = "relaxed", relax = "marker",
                              verbose = FALSE)
  expect_true(.c_marker(out$parameters)$identified)
  expect_identical(out$geometry$n_distinct, 2L)
})

# Two treatments: A with patients, C with two aggregate rows. `merge` gives
# the second row the first row's points; "signed" also stores its zeros as
# -0, as add_integration() can.
.two_treatment_merged <- function(family = c("normal", "binomial"),
                                  merge = c("copy", "signed", "none"),
                                  marker = c(0.3, 0.35)) {
  family <- match.arg(family)
  merge <- match.arg(merge)
  i <- seq_len(100)
  x <- rep(c(rep(1L, 7), rep(0L, 3)), 10)
  y <- if (family == "normal") {
    46 + 4 * x + (i %% 7L) - 3
  } else {
    as.integer(((i * 37L) %% 101L) < 45L)
  }
  ipd <- set_ipd(data.frame(trt = "A", marker = x, y = y), "trt", "y",
                 "marker", family = family)
  agd <- data.frame(trt = "C", n = 100, r = c(35, 39), y = c(49, 51), se = 1,
                    marker_mean = marker)
  args <- list(agd, "trt", family = family, outcome_n = "n",
               cov_means = "marker_mean", cov_types = "binary")
  args <- c(args, if (family == "normal") {
    list(outcome_mean = "y", outcome_se = "se")
  } else {
    list(outcome_r = "r")
  })
  dat <- add_integration(combine_data(ipd, do.call(set_agd, args)),
                         n_int = 64L, verbose = FALSE,
                         marker = distr(qbern, prob = marker_mean))
  if (merge != "none") {
    g <- dat$integration_points[1L, , ]
    if (merge == "signed") g[g == 0] <- -0
    dat$integration_points[2L, , ] <- g
  }
  dat
}

# The identification warnings mlumr() gives before it reaches the sampler.
.relaxed_warnings <- function(dat) {
  seen <- character()
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) {
      stop(structure(class = c("reached_backend", "condition"),
                     list(message = "reached", call = NULL)))
    },
    .package = "mlumr"
  )
  withCallingHandlers(
    tryCatch(
      mlumr(dat, model = "relaxed", chains = 1, iter = 2, warmup = 1,
            refresh = 0, verbose = FALSE, seed = 2026),
      reached_backend = function(cond) NULL
    ),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen[startsWith(seen, "Relaxed model")]
}

test_that("two-treatment rows on the same points warn, signed zeros or not", {
  dat <- .two_treatment_merged("binomial", "signed")
  expect_false(identical(sprintf("%.17g", dat$integration_points[1L, , ]),
                         sprintf("%.17g", dat$integration_points[2L, , ])))
  expect_identical(mlumr:::.agd_distinct_profiles(dat), 1L)
  expect_identical(check_identification(dat, verbose = FALSE)$n_distinct, 1L)
  seen <- .relaxed_warnings(dat)
  expect_length(seen, 1L)
  expect_match(seen, "Relaxed model with 2 AgD row(s), 1 of them distinct",
               fixed = TRUE)
})

test_that("two-treatment normal identity rows merged by integration warn", {
  dat <- .two_treatment_merged("normal")
  seen <- .relaxed_warnings(dat)
  expect_length(seen, 1L)
  expect_false(grepl("span the 2 directions needed", seen, fixed = TRUE))
  expect_match(seen, paste0(
    "integration merged aggregate rows 1 and 2, declared `marker` means 0.3 ",
    "and 0.35, realized 0.296875 and 0.296875 on 64 integration points"
  ), fixed = TRUE)
  expect_match(seen, "use more integration points", fixed = TRUE)

  out <- check_identification(dat, verbose = FALSE)
  expect_true(out$flagged)
  expect_true(any(grepl("integration merged aggregate rows 1 and 2",
                        out$merged, fixed = TRUE)))
  printed <- utils::capture.output(check_identification(dat))
  expect_true(any(grepl("NOT IDENTIFIED: integration merged", printed,
                        fixed = TRUE)))

  # Points that do not reproduce the declared means need their
  # distributions fixed, not more points.
  ignored <- dat
  ignored$integration_points[, , "marker"] <- 1
  out <- suppressWarnings(check_identification(ignored, verbose = FALSE))
  expect_true(any(grepl("check that each `distr()` reads its row's",
                        out$merged, fixed = TRUE)))
})

test_that("two-treatment rows the integration keeps apart do not warn", {
  for (family in c("normal", "binomial")) {
    dat <- .two_treatment_merged(family, "none", marker = c(0.2, 0.6))
    expect_length(.relaxed_warnings(dat), 0L)
    out <- check_identification(dat, verbose = FALSE)
    expect_null(out$merged)
    expect_identical(out$n_distinct, 2L)
  }
})

test_that("a design with one slope column reports merged rows", {
  # One covariate shared by every treatment: the marker is constant within
  # each patient-level study, so only the two aggregate rows of C could
  # inform its slope, and integration merges them.
  patients <- function(trt, x) {
    i <- seq_along(x)
    set_ipd(data.frame(study = paste("Trial", trt), trt = trt, marker = x,
                       y = 46 + (i %% 7L) - 3),
            "trt", "y", "marker", family = "normal", study = "study")
  }
  agd <- set_agd(data.frame(study = "Trial C", trt = "C", n = 100,
                            y = c(49, 51), se = 1, marker_mean = c(0.3, 0.35)),
                 "trt", family = "normal", outcome_mean = "y",
                 outcome_se = "se", outcome_n = "n", cov_means = "marker_mean",
                 cov_types = "binary", study = "study")
  ipd <- suppressWarnings(list(patients("A", rep(1L, 50)),
                               patients("B", rep(0L, 50))))
  dat <- add_integration(combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
                         marker = distr(qbern, prob = marker_mean))
  dat$integration_points[2L, , ] <- dat$integration_points[1L, , ]
  reason <- paste0(
    "integration merged aggregate rows 1 and 2 (study Trial C), declared ",
    "`marker` means 0.3 and 0.35, realized 0.296875 and 0.296875 on 64 ",
    "integration points, so the likelihood cannot tell them apart; use more ",
    "integration points (`n_int` in add_integration()), or share this slope"
  )

  out <- tryCatch(check_identification(dat, model = "spfa", verbose = FALSE),
                  error = function(e) list(parameters = NULL))
  expect_identical(out$parameters$identified, FALSE)
  expect_identical(out$parameters$reason, reason)

  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(suppressWarnings(.several_fit(dat, model = "spfa")), reason,
               fixed = TRUE)
})

test_that("an exact alias in the patients is not certified by the patients alone", {
  # Every patient and every point has birth = 2020 - age, so the two slopes
  # are one direction. Centering the patient columns leaves a residual of
  # rounding size, which a rank test on the patients alone, at their own
  # tolerance, would count as a second direction.
  pat <- function(trt) {
    age <- c(40, 41, 42, 43, 45)
    set_ipd(data.frame(study = paste("Trial", trt), trt = trt, age = age,
                       birth = 2020 - age, y = c(0, 1, 0, 1, 1)),
            "trt", "y", c("age", "birth"), study = "study")
  }
  for (ages in list(c(20, 70), c(40, 44))) {
    agd <- set_agd(data.frame(study = "Trial C", trt = "C", n = 40, r = 15,
                              age_mean = ages, age_sd = 0,
                              birth_mean = 2020 - ages, birth_sd = 0),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("age_mean", "birth_mean"),
                   cov_sds = c("age_sd", "birth_sd"), study = "study")
    # The patients' correlation of -1 gives a singular copula matrix, which
    # only `cor_repair = "regularize"` replaces.
    dat <- suppressWarnings(add_integration(
      combine_data(list(pat("A"), pat("B")), agd), n_int = 64L,
      verbose = FALSE, cor_repair = "regularize",
      age = distr(qnorm, mean = age_mean, sd = age_sd),
      birth = distr(qnorm, mean = birth_mean, sd = birth_sd)
    ))
    skeleton <- suppressWarnings(mlumr:::.layout_skeleton(dat, model = "spfa"))
    tab <- suppressWarnings(mlumr:::.identification_table(dat, skeleton))
    expect_identical(tab$identified, c(FALSE, FALSE), label = toString(ages))
    expect_error(suppressWarnings(mlumr:::.build_layout(dat, model = "spfa")),
                 "do not identify", label = toString(ages))
  }
})
