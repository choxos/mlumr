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

test_that("the verdicts match the information rank without patients", {
  skip_on_cran()
  agd <- rbind(arm("A", "S1", 0, 1), arm("B", "S2", 0.5, 1),
               arm("C", "S3", -0.4, 1))
  # The arms of one shape group differ in their means; each arm alone in its
  # group leaves its points' spread; one value everywhere leaves nothing.
  cases <- list(
    list(agd = agd, aux_by = "none", verdict = TRUE,
         basis = "aggregate arm means"),
    list(agd = agd, aux_by = ".study", verdict = NA, basis = "none"),
    list(agd = transform(agd, x1_mean = 0.3, x1_sd = 0), aux_by = "none",
         verdict = FALSE, basis = "none")
  )
  for (d in cases) {
    dat <- .ssi_data(NULL, d$agd)
    for (dist in c("weibull", "lognormal")) {
      v <- verdict_of(dat, d$aux_by, dist)$table
      what <- paste(d$aux_by, d$verdict, dist)
      expect_identical(v$identified, d$verdict, info = what)
      expect_identical(v$basis, d$basis, info = what)
      expect_rank_agrees(v, .ssi_ranks(dat, d$aux_by, dist), 1L)
    }
  }
  dat <- .ssi_data(NULL, agd)
  v <- verdict_of(dat, "none", "mspline")
  knots <- mlumr:::.shared_knot_set(NULL, dat$agd$pseudo_ipd, NULL, 3L)
  expect_true(v$table$identified)
  expect_rank_agrees(v$table, .ssi_ranks(dat, "none", "mspline",
                                         knots = knots),
                     length(v$spec$starts))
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

test_that("offsets and units leave every verdict and decision unchanged", {
  moves <- list(c(1, 1e6), c(1, 1e9), c(1e-6, 0), c(1e6, 0), c(1e-6, 1e6),
                c(1e6, 1e9))
  cases <- c(lapply(designs(), function(d) c(d, collinear = FALSE)), list(
    collinear = list(ipd = arm("A", "S1"),
                     agd = rbind(arm("B", "S2", 0.3, 0, 0.6, 0),
                                 arm("C", "S3", -0.2, 0, -0.4, 0)),
                     aux_by = ".study", collinear = TRUE)
  ))
  for (nm in names(cases)) {
    d <- cases[[nm]]
    dat <- .ssi_data(d$ipd, d$agd, collinear = d$collinear)
    covs <- if (d$collinear) c("x1", "x2") else "x1"
    base <- verdict_of(dat, d$aux_by, "weibull", covs)$table
    layout <- mlumr:::.layout_skeleton(dat, model = "relaxed")
    slopes <- mlumr:::.identification_table(dat, layout, NULL,
                                            aux_by = d$aux_by,
                                            baseline = "parametric")
    for (m in moves) {
      info <- paste(nm, m[[1L]], m[[2L]])
      moved <- .ssi_transform(dat, m[[1L]], m[[2L]], d$collinear)
      v <- verdict_of(moved, d$aux_by, "weibull", covs)$table
      expect_identical(v$identified, base$identified, info = info)
      expect_identical(v$basis, base$basis, info = info)
      expect_identical(.ssi_decision(v$identified),
                       .ssi_decision(base$identified), info = info)
      ms <- mlumr:::.identification_table(moved, layout, NULL,
                                          aux_by = d$aux_by,
                                          baseline = "parametric")
      expect_identical(ms$identified, slopes$identified, info = info)
      expect_identical(.ssi_decision(ms$identified),
                       .ssi_decision(slopes$identified), info = info)
    }
  }
})

test_that("a large offset against small variation is identified", {
  # 1e6 - 1 and 1e6 + 1 alternating: the centered design is ten times the
  # unit, whatever the offset.
  dat <- .ssi_data(arm("A", "S1"), rbind(arm("B", "S2", 0.3, 1),
                                         arm("C", "S3", -0.2, 0.8)), n = 100L)
  dat$ipd$data$x1 <- 1e6 + rep(c(-1, 1), 50)
  v <- verdict_of(dat, ".study", "weibull")$table
  expect_true(v$identified)
  expect_identical(v$basis, "patient-level")
})

test_that("a stop needs the stored values to confirm the alias exactly", {
  # x2 is twice x1 except in one patient's last bit: numerically aliased,
  # not exactly, so not established with the close-to-alias sentence.
  dat <- .ssi_data(arm("A", "S1"),
                   rbind(arm("B", "S2", 0.3, 0, 0.6, 0),
                         arm("C", "S3", -0.2, 0, -0.4, 0)),
                   collinear = TRUE)
  exact <- verdict_of(dat, ".study", "weibull", c("x1", "x2"))$table
  expect_identical(exact$identified, c(FALSE, FALSE))
  near <- dat
  near$ipd$data$x2[[1L]] <- near$ipd$data$x2[[1L]] *
    (1 + 4 * .Machine$double.eps)
  v <- verdict_of(near, ".study", "weibull", c("x1", "x2"))$table
  expect_true(all(is.na(v$identified)))
  expect_match(v$reason, "close to an alias, which the stored values do not")
})

test_that("the spline rule reads the one basis a shape regression shares", {
  d <- designs()$between_patient_arms
  dat <- .ssi_data(d$ipd, d$agd, ipd_tau = 1)
  # make_knots() takes what mlumr() takes: patient arms constant within
  # and differing between, which identify the coefficient.
  kn <- make_knots(dat, n_knots = 3, aux_by = ".study",
                   aux_regression = ~ x1)
  expect_named(kn, c("internal", "boundary", "n_knots"))
  spec <- verdict_of(dat, ".study", "mspline")$spec
  aug <- c(rep(kn$boundary[[1L]], 4L), kn$internal,
           rep(kn$boundary[[2L]], 4L))
  expect_identical(spec$starts, aug[seq_len(length(kn$internal) + 4L)][-1L])
})

test_that("variation before a basis function informs it through the softmax", {
  skip_on_cran()
  dat <- .ssi_early_only()
  knots <- list(internal = 2, boundary = c(0, 5))
  for (dist in c("pexp", "mspline")) {
    info <- mlumr:::.survival_distribution_info(dist)
    spec <- mlumr:::.shape_regression_spec(dat, "x1", info, knots = knots)
    layout <- mlumr:::.layout_skeleton(dat, model = "spfa")
    v <- mlumr:::.survival_shape_regression_identification(dat, layout, spec,
                                                           "none")
    # Not refused: the later coefficients change the earlier hazard
    # through the normalization of the spline coefficients.
    expect_true(is.na(v$identified), info = dist)
    expect_match(v$reason, "normalization of the spline coefficients",
                 info = dist)
    # The profile of such a coefficient is nearly symmetric in its sign.
    expect_match(v$reason, paste("Its sign is then weakly informed, and its",
                                 "posterior may have two modes of opposite",
                                 "sign"), info = dist)
    expect_match(v$reason, "dropping the covariate from `aux_regression`",
                 fixed = TRUE, info = dist)
    degree <- if (dist == "pexp") 0L else 3L
    ranks <- .ssi_ranks(dat, "none", "mspline",
                        knots = c(knots, list(degree = degree)))
    expect_rank_agrees(v, ranks, length(spec$starts))
  }
})

test_that("a delayed entry reaches a basis function only over its support", {
  skip_on_cran()
  knots <- list(internal = c(1, 2), boundary = c(0, 5))
  # pexp pieces (0, 1] (the reference), (1, 2] and (2, 5]; the M-spline's
  # reference function covers (0, 1]. The varying patients enter before,
  # inside and after the second piece. Entering at 1 or later they miss the
  # reference function, so a shift common to the coefficients they reach
  # is absorbed by the slope through the softmax: no coefficient alone is
  # identified at first order, only differences between them.
  cases <- list(pexp = c(0.5, 1.5, 2.5), mspline = c(0.5, 1, 2.5))
  for (dist in names(cases)) {
    info <- mlumr:::.survival_distribution_info(dist)
    kn <- c(knots, list(degree = info$mspline_degree))
    for (entry in cases[[dist]]) {
      dat <- .ssi_entry_data(entry)
      label <- paste(dist, entry)
      spec <- mlumr:::.shape_regression_spec(dat, "x1", info, knots = knots)
      layout <- mlumr:::.layout_skeleton(dat, model = "spfa")
      v <- mlumr:::.survival_shape_regression_identification(dat, layout,
                                                             spec, "none")
      expect_identical(v$n_identified,
                       .ssi_known_at_zero(dat, "none", "mspline",
                                          knots = kn), info = label)
      ranks <- .ssi_ranks(dat, "none", "mspline", knots = kn)
      if (entry < 1) {
        expect_true(v$identified, info = label)
        expect_identical(ranks[[1L]], v$n_coef, info = label)
      } else {
        expect_true(is.na(v$identified), info = label)
        expect_identical(v$n_identified, 0L, info = label)
        expect_match(v$reason, "reference basis function", fixed = TRUE,
                     info = label)
        # Information beyond first order at generic values.
        expect_lt(ranks[[1L]], v$n_coef)
        expect_identical(max(ranks[-1L]), v$n_coef, info = label)
      }
    }
  }
})

test_that("a reconstructed arm entering late reaches only later pieces", {
  dat <- .ssi_entry_data(0, arm_sd = 1, arm_entry = 2.5)
  info <- mlumr:::.survival_distribution_info("pexp")
  spec <- mlumr:::.shape_regression_spec(
    dat, "x1", info, knots = list(internal = c(1, 2), boundary = c(0, 5))
  )
  v <- mlumr:::.survival_shape_regression_identification(
    dat, mlumr:::.layout_skeleton(dat, model = "spfa"), spec, "none"
  )
  # The arm's points reach (2, 5] but not the reference piece, so even
  # their spread leaves a shift common to what they reach to the slope:
  # both coefficients are informed only through the normalization.
  expect_true(is.na(v$identified))
  expect_identical(v$n_identified, 0L)
  expect_identical(v$n_identified,
                   .ssi_known_at_zero(dat, "none", "mspline",
                                      knots = list(internal = c(1, 2),
                                                   boundary = c(0, 5),
                                                   degree = 0L)))
  expect_match(v$reason, "normalization of the spline coefficients")
})

test_that("a late entry does not reach the pieces before it", {
  skip_on_cran()
  # Early patients reach the reference piece alone, which fixes the slope;
  # late ones enter at 2.5 and reach (2, 5] alone, which identifies its
  # coefficient. No varying patient is at risk over (1, 2]; read from the
  # exit time alone, the late ones would seem to be.
  dat <- .ssi_two_window_data()
  knots <- list(internal = c(1, 2), boundary = c(0, 5))
  spec <- mlumr:::.shape_regression_spec(
    dat, "x1", mlumr:::.survival_distribution_info("pexp"), knots = knots
  )
  v <- mlumr:::.survival_shape_regression_identification(
    dat, mlumr:::.layout_skeleton(dat, model = "spfa"), spec, "none"
  )
  kn <- c(knots, list(degree = 0L))
  expect_true(is.na(v$identified))
  expect_identical(v$n_identified, 1L)
  expect_identical(v$n_identified,
                   .ssi_known_at_zero(dat, "none", "mspline", knots = kn))
})

test_that("every fitted slope can absorb a shape coefficient", {
  skip_on_cran()
  # aux_regression = ~ x1 alone: the slope of x2, not in the regression,
  # takes the shift the coefficient of the second piece would make.
  dat <- .ssi_absorbed_data()
  knots <- list(internal = 2, boundary = c(0, 5))
  spec <- mlumr:::.shape_regression_spec(
    dat, "x1", mlumr:::.survival_distribution_info("pexp"), knots = knots
  )
  v <- mlumr:::.survival_shape_regression_identification(
    dat, mlumr:::.layout_skeleton(dat, model = "spfa"), spec, "none"
  )
  kn <- c(knots, list(degree = 0L))
  expect_identical(v$n_identified, 0L)
  expect_identical(v$n_identified,
                   .ssi_known_at_zero(dat, "none", "mspline", knots = kn))
  expect_true(is.na(v$identified))
})
