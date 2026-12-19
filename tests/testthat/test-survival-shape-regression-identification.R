# The identification of the shape regression coefficients
# (.survival_shape_regression_identification()) against the rank of the
# expected information of the likelihood (helper-survival-shape-information.R),
# at zero shape coefficients and slopes and at generic draws.

arm <- function(trt, study, x1_mean = 0, x1_sd = 1, x2_mean = 0,
                x2_sd = 1) {
  data.frame(trt = trt, study = study, x1_mean = x1_mean, x1_sd = x1_sd,
             x2_mean = x2_mean, x2_sd = x2_sd)
}

designs <- function() {
  agd_two <- rbind(arm("B", "S2", 0.3, 1), arm("C", "S3", -0.2, 0.8))
  list(
    patients_vary = list(
      ipd = arm("A", "S1"), agd = agd_two, aux_by = ".study",
      verdict = TRUE, basis = "patient-level"
    ),
    arm_spread_only = list(
      ipd = arm("A", "S1", 0.5, 0), agd = agd_two, aux_by = ".study",
      verdict = NA, basis = "none"
    ),
    between_patient_arms = list(
      ipd = rbind(arm("A", "S1", 0.2, 0), arm("B", "S1", -0.6, 0)),
      agd = arm("C", "S2", 0.3, 1), aux_by = ".study",
      verdict = TRUE, basis = "patient-level"
    ),
    arm_means = list(
      ipd = arm("A", "S1", 0, 0),
      agd = rbind(arm("B", "S2", 0.5, 1), arm("C", "S3", -0.4, 1)),
      aux_by = "none", verdict = TRUE, basis = "aggregate arm means"
    ),
    nothing_varies = list(
      ipd = arm("A", "S1", 0.3, 0),
      agd = rbind(arm("B", "S2", 0.3, 0), arm("C", "S3", 0.3, 0)),
      aux_by = ".study", verdict = FALSE, basis = "none"
    )
  )
}

verdict_of <- function(dat, aux_by, distribution, covariates = "x1",
                       n_knots = 3L) {
  info <- mlumr:::.survival_distribution_info(distribution)
  spec <- mlumr:::.shape_regression_spec(dat, covariates, info,
                                         n_knots = n_knots)
  layout <- mlumr:::.layout_skeleton(dat, model = "spfa")
  list(table = mlumr:::.survival_shape_regression_identification(
    dat, layout, spec, aux_by
  ), spec = spec)
}

# TRUE: full rank at zero. NA: the rank at zero is the count identified,
# below the count of coefficients, and a generic draw adds to it. FALSE:
# deficient at zero and at every draw.
expect_rank_agrees <- function(row, ranks, n_coef) {
  if (isTRUE(row$identified)) {
    expect_equal(ranks[[1L]], n_coef)
  } else if (is.na(row$identified)) {
    expect_equal(ranks[[1L]], row$n_identified)
    expect_lt(ranks[[1L]], n_coef)
    expect_gt(max(ranks[-1L]), ranks[[1L]])
  } else {
    expect_lt(max(ranks), n_coef)
    expect_true(all(ranks == ranks[[1L]]))
  }
}

test_that("each verdict matches the information rank for parametric shapes", {
  skip_on_cran()
  for (nm in names(designs())) {
    d <- designs()[[nm]]
    dat <- .ssi_data(d$ipd, d$agd)
    for (dist in c("weibull", "lognormal")) {
      v <- verdict_of(dat, d$aux_by, dist)$table
      expect_identical(v$identified, d$verdict, info = paste(nm, dist))
      expect_identical(v$basis, d$basis, info = paste(nm, dist))
      expect_rank_agrees(v, .ssi_ranks(dat, d$aux_by, dist), 1L)
    }
  }
})

test_that("the generalized gamma's second shape follows the first", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  for (nm in c("patients_vary", "arm_spread_only", "arm_means")) {
    d <- designs()[[nm]]
    dat <- .ssi_data(d$ipd, d$agd)
    v <- verdict_of(dat, d$aux_by, "gengamma")$table
    expect_identical(v$identified, d$verdict, info = nm)
    expect_identical(v$parameters, "beta_aux[1] and beta_aux2[1]")
    expect_identical(v$n_coef, 2L)
    expect_rank_agrees(v, .ssi_ranks(dat, d$aux_by, "gengamma"), 2L)
  }
})

test_that("a spline coefficient sees only the rows followed past its start", {
  skip_on_cran()
  d <- designs()$patients_vary
  for (tau in c(5, 1)) {
    dat <- .ssi_data(d$ipd, d$agd, ipd_tau = tau)
    v <- verdict_of(dat, d$aux_by, "mspline")
    knots <- mlumr:::.shared_knot_set(dat$ipd$data, dat$agd$pseudo_ipd,
                                      NULL, 3L)
    ranks <- .ssi_ranks(dat, d$aux_by, "mspline", knots = knots)
    n_coef <- length(v$spec$starts)
    expect_identical(v$table$n_coef, n_coef)
    expect_rank_agrees(v$table, ranks, n_coef)
    if (tau == 5) {
      expect_true(v$table$identified)
    } else {
      # Patients followed to time 1 reach only the basis functions that
      # start before it; the arms' points carry the rest.
      expect_true(is.na(v$table$identified))
      expect_identical(v$table$n_identified,
                       sum(v$spec$starts < max(dat$ipd$data$.time)))
      expect_match(v$table$reason, "spline coefficients whose basis")
    }
  }
  d <- designs()$arm_spread_only
  dat <- .ssi_data(d$ipd, d$agd)
  v <- verdict_of(dat, d$aux_by, "mspline")
  knots <- mlumr:::.shared_knot_set(dat$ipd$data, dat$agd$pseudo_ipd, NULL,
                                    3L)
  expect_true(is.na(v$table$identified))
  expect_identical(v$table$n_identified, 0L)
  expect_rank_agrees(v$table, .ssi_ranks(dat, d$aux_by, "mspline",
                                         knots = knots),
                     length(v$spec$starts))
})

test_that("covariates collinear within the shape groups are not identified", {
  skip_on_cran()
  dat <- .ssi_data(arm("A", "S1"),
                   rbind(arm("B", "S2", 0.3, 0, 0.6, 0),
                         arm("C", "S3", -0.2, 0, -0.4, 0)),
                   collinear = TRUE)
  v <- verdict_of(dat, ".study", "weibull", c("x1", "x2"))$table
  expect_identical(v$identified, c(FALSE, FALSE))
  expect_match(v$reason, "collinear with the other covariates")
  ranks <- .ssi_ranks(dat, ".study", "weibull", zcol = 1:2)
  expect_true(all(ranks == 1L))
})

test_that("the verdicts do not depend on units, row order or reference", {
  for (nm in names(designs())) {
    d <- designs()[[nm]]
    dat <- .ssi_data(d$ipd, d$agd)
    base <- verdict_of(dat, d$aux_by, "weibull")$table
    scaled <- dat
    scaled$ipd$data$x1 <- 1000 * scaled$ipd$data$x1
    pts <- scaled$integration_points
    pts[, , 1L] <- 1000 * pts[, , 1L]
    scaled$integration_points <- pts
    expect_identical(verdict_of(scaled, d$aux_by, "weibull")$table$identified,
                     base$identified, info = nm)
    shuffled <- dat
    withr::with_seed(2026, {
      shuffled$ipd$data <- shuffled$ipd$data[sample(nrow(dat$ipd$data)), ]
    })
    keep <- c("identified", "basis")
    expect_identical(
      verdict_of(shuffled, d$aux_by, "weibull")$table[, keep],
      base[, keep], info = nm
    )
    relabeled <- d
    relabeled$ipd$trt <- c(A = "Z", B = "Y", C = "X")[relabeled$ipd$trt]
    relabeled$agd$trt <- c(A = "Z", B = "Y", C = "X")[relabeled$agd$trt]
    other <- .ssi_data(relabeled$ipd, relabeled$agd)
    expect_identical(verdict_of(other, d$aux_by, "weibull")$table$identified,
                     base$identified, info = nm)
  }
})

test_that("two-treatment data take the rule with their two shape groups", {
  dat <- .sim_survival_several("two")
  layout <- mlumr:::.layout_skeleton(dat, model = "relaxed")
  info <- mlumr:::.survival_distribution_info("weibull")
  for (ab in c(".trt", "none")) {
    v <- mlumr:::.survival_shape_regression_identification(
      dat, layout, mlumr:::.shape_regression_spec(dat, "x1", info), ab
    )
    expect_true(v$identified)
    expect_identical(v$basis, "patient-level")
  }
  expect_null(
    mlumr:::.survival_shape_regression_identification(dat, layout, NULL)
  )
})
