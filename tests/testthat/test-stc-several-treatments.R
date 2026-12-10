# stc() on data of several treatments: an outcome regression on every arm
# with patient-level data, standardized to a named target population, with
# the rows, populations and effect scales of marginal_effects().

# The standardized score of a fitted glm over target rows, and the variance
# of its delta-method approximation, by central differences.
.stc_oracle <- function(fit, newdata, w, score_of, V = stats::vcov(fit)) {
  X <- stats::model.matrix(~ x1 + x2, newdata)
  b <- stats::coef(fit)
  score <- function(b) {
    score_of(sum(w * stats::family(fit)$linkinv(drop(X %*% b))))
  }
  g <- vapply(seq_along(b), function(i) {
    h <- 1e-6 * max(1, abs(b[[i]]))
    e <- replace(numeric(length(b)), i, h)
    (score(b + e) - score(b - e)) / (2 * h)
  }, numeric(1))
  list(score = score(b), grad = g, var = drop(t(g) %*% V %*% g))
}

# The integration points of an aggregate study, equally weighted (one row).
.stc_points <- function(dat, study) {
  k <- which(dat$agd$data$.study == study)
  stopifnot(length(k) == 1L)
  pts <- as.data.frame(dat$integration_points[k, , ])
  list(newdata = pts, w = rep(1 / nrow(pts), nrow(pts)))
}

.stc_arm_glm <- function(dat, study, family = stats::binomial()) {
  stats::glm(.outcome ~ x1 + x2, family = family,
             data = .bench_ipd_arm(dat, study))
}

test_that("stc() needs the target population named when there are several", {
  dat <- .sim_several("binomial")$data
  expect_error(stc(dat), "several study populations and none is the target")
  msg <- tryCatch(stc(dat), error = conditionMessage)
  expect_match(msg, "S1, S3, S2, S4, S5, S6", fixed = TRUE)
  expect_false(grepl("newdata", msg))
  expect_error(stc(dat, population = "S9"), "names no population")
})

test_that("stc() rows match those of marginal_effects() on a fit of the same data", {
  for (family in c("binomial", "poisson")) {
    dat <- .sim_several(family)$data
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
    ids <- c("variable", "effect", "treatment_a", "study_a", "treatment_b",
             "study_b", "contrast", "population")
    me <- marginal_effects(fit, population = ".all")
    res <- stc(dat, population = ".all")
    expect_identical(as.data.frame(res)[ids], as.data.frame(me)[ids],
                     label = family)
    me <- marginal_effects(fit, population = c("S4", ".ipd"))
    res <- stc(dat, population = c("S4", ".ipd"))
    expect_identical(as.data.frame(res)[ids], as.data.frame(me)[ids])
    w <- c(S1 = 1, S2 = 2, S3 = 1, S4 = 1, S5 = 1, S6 = 3)
    me <- marginal_effects(fit, population = ".agd", pool = "treatment",
                           weights = w)
    res <- stc(dat, population = ".agd", pool = "treatment", weights = w)
    expect_identical(as.data.frame(res)[c(ids, "averaged_on")],
                     as.data.frame(me)[c(ids, "averaged_on")])
    expect_identical(attr(res, "weights"), attr(me, "weights"))
    # naive() has the same pairs, in the same order, with no target.
    one <- marginal_effects(fit, population = "S1")
    crude <- naive(dat)
    expect_identical(as.data.frame(crude)[ids[3:7]], as.data.frame(one)[ids[3:7]])
  }
})

test_that("an adjusted pair is the standardized prediction of each arm's glm", {
  z <- stats::qnorm(0.975)
  dat <- .sim_several("binomial")$data
  res <- stc(dat, population = ".all")
  fit1 <- .stc_arm_glm(dat, "S1")
  fit3 <- .stc_arm_glm(dat, "S3")
  s2 <- .stc_points(dat, "S2")
  a <- .stc_oracle(fit1, s2$newdata, s2$w, stats::qlogis)
  b <- .stc_oracle(fit3, s2$newdata, s2$w, stats::qlogis)
  row <- .bench_row(res, "lor", "S1 (A) vs S3 (B)", "S2")
  expect_identical(row$adjustment, "adjusted")
  expect_equal(row$estimate, a$score - b$score, tolerance = 1e-10)
  expect_equal(row$se, sqrt(a$var + b$var), tolerance = 1e-6)
  expect_equal(row$upper, row$estimate + z * row$se)

  # An aggregate arm in its own population, against the arm's glm there.
  s4 <- .stc_points(dat, "S4")
  agg <- .bench_agd_arm(dat, "S4")
  p4 <- agg$.r / agg$.n
  a <- .stc_oracle(fit1, s4$newdata, s4$w, log)
  row <- .bench_row(res, "rr", "S1 (A) vs S4 (B)", "S4")
  expect_identical(row$adjustment, "adjusted")
  expect_equal(log(row$estimate), a$score - log(p4), tolerance = 1e-10)
  expect_equal(row$se, sqrt(a$var + (1 - p4) / (agg$.n * p4)),
               tolerance = 1e-6)

  # A patient-level target population: its patients, equally weighted.
  s3 <- .bench_ipd_arm(dat, "S3")
  w <- rep(1 / nrow(s3), nrow(s3))
  a <- .stc_oracle(fit1, s3, w, identity)
  b <- .stc_oracle(fit3, s3, w, identity)
  row <- .bench_row(res, "rd", "S1 (A) vs S3 (B)", "S3")
  expect_equal(row$estimate, a$score - b$score, tolerance = 1e-10)
  expect_equal(row$se, sqrt(a$var + b$var), tolerance = 1e-6)
})

test_that("every binomial link and the count families agree with glm()", {
  dat <- .sim_several("binomial")$data
  s2 <- .stc_points(dat, "S2")
  for (link in c("probit", "cloglog")) {
    res <- stc(dat, link = link, population = "S2")
    a <- .stc_oracle(.stc_arm_glm(dat, "S1", stats::binomial(link)),
                     s2$newdata, s2$w, identity)
    b <- .stc_oracle(.stc_arm_glm(dat, "S3", stats::binomial(link)),
                     s2$newdata, s2$w, identity)
    row <- .bench_row(res, "rd", "S1 (A) vs S3 (B)", "S2")
    expect_equal(row$estimate, a$score - b$score, tolerance = 1e-10,
                 label = link)
    expect_equal(row$se, sqrt(a$var + b$var), tolerance = 1e-6, label = link)
    expect_identical(attr(res, "link"), link)
  }

  dat <- .sim_several("poisson")$data
  res <- stc(dat, population = "S1")
  s1 <- .bench_ipd_arm(dat, "S1")
  target <- data.frame(x1 = s1$x1, x2 = s1$x2)
  w <- rep(1 / nrow(s1), nrow(s1))
  pois <- function(study) {
    stats::glm(.outcome ~ x1 + x2 + offset(log(.exposure)),
               family = stats::poisson(), data = .bench_ipd_arm(dat, study))
  }
  a <- .stc_oracle(pois("S1"), target, w, log)
  b <- .stc_oracle(pois("S3"), target, w, log)
  row <- .bench_row(res, "rr", "S1 (A) vs S3 (B)", "S1")
  expect_equal(log(row$estimate), a$score - b$score, tolerance = 1e-8)
  expect_equal(row$se, sqrt(a$var + b$var), tolerance = 1e-6)

  # The simulated counts of several arms are Poisson, so the negative
  # binomial oracle takes the overdispersed counts of one arm.
  skip_if_not_installed("MASS")
  dat <- .bench_two("negbinomial")$network
  res <- stc(dat, population = "S2")
  f1 <- suppressWarnings(MASS::glm.nb(
    .outcome ~ x1 + x2 + offset(log(.exposure)),
    data = .bench_ipd_arm(dat, "S1")
  ))
  expect_true(is.finite(attr(res, "phi")[["S1 (A)"]]))
  expect_equal(attr(res, "phi")[["S1 (A)"]], f1$theta, tolerance = 1e-4)
  s2 <- .stc_points(dat, "S2")
  a <- .stc_oracle(f1, s2$newdata, s2$w, log)
  row <- .bench_row(res, "rr", "S1 (A) vs S2 (B)", "S2")
  expect_equal(log(row$estimate), a$score - log(70 / 230), tolerance = 1e-4)
})

test_that("a pair of aggregate arms is unadjusted, with the reason", {
  dat <- .sim_several("binomial")$data
  res <- stc(dat, population = ".all")
  crude <- naive(dat)
  for (p in c("S1", "S5")) {
    row <- .bench_row(res, "lor", "S2 (A) vs S5 (C)", p)
    expect_identical(row$adjustment, "unadjusted")
    expect_match(row$note, "neither arm has patient-level data")
    same <- .bench_row(crude, "lor", "S2 (A) vs S5 (C)")
    expect_identical(row$estimate, same$estimate)
    expect_identical(row$se, same$se)
  }
  # Two aggregate arms of one study are compared in that study's population;
  # in any other they are unadjusted.
  dat <- .sim_strata("binomial")$data
  res <- stc(dat, population = c("S5", "S1"))
  row <- .bench_row(res, "lor", "S5 (B) vs S5 (C)", "S5")
  expect_identical(row$adjustment, "adjusted")
  expect_identical(row$estimate,
                   .bench_row(naive(dat), "lor", "S5 (B) vs S5 (C)")$estimate)
  row <- .bench_row(res, "lor", "S5 (B) vs S5 (C)", "S1")
  expect_identical(row$adjustment, "unadjusted")
})

test_that("an aggregate arm outside its own population is not available", {
  dat <- .sim_several("binomial")$data
  res <- stc(dat, population = c("S2", "S3"))
  for (p in c("S2", "S3")) {
    row <- .bench_row(res, "lor", "S1 (A) vs S4 (B)", p)
    expect_identical(row$adjustment, "not available")
    expect_true(is.na(row$estimate) && is.na(row$se))
    expect_match(row$note, "S4 \\(B\\) is an aggregate arm")
    expect_match(row$note, p)
  }
  v <- attr(res, "vcov")
  na_rows <- res$adjustment == "not available"
  expect_true(all(is.na(v[na_rows, ])))
  expect_true(all(is.finite(v[!na_rows, !na_rows])))
})

test_that("contrasts that share an arm are correlated through its glm", {
  dat <- .sim_several("binomial")$data
  res <- stc(dat, population = c("S2", "S4"))
  v <- attr(res, "vcov")
  lor <- res$effect == "LOR"
  i <- which(lor & res$contrast == "S1 (A) vs S3 (B)" & res$population == "S2")
  j <- which(lor & res$contrast == "S1 (A) vs S4 (B)" & res$population == "S4")
  k <- which(lor & res$contrast == "S2 (A) vs S3 (B)" & res$population == "S2")
  fit1 <- .stc_arm_glm(dat, "S1")
  fit3 <- .stc_arm_glm(dat, "S3")
  in2 <- .stc_points(dat, "S2")
  in4 <- .stc_points(dat, "S4")
  a2 <- .stc_oracle(fit1, in2$newdata, in2$w, stats::qlogis)
  a4 <- .stc_oracle(fit1, in4$newdata, in4$w, stats::qlogis)
  b2 <- .stc_oracle(fit3, in2$newdata, in2$w, stats::qlogis)
  # S1's glm predicts into both populations: the two predictions covary.
  expect_equal(v[i, j], drop(t(a2$grad) %*% stats::vcov(fit1) %*% a4$grad),
               tolerance = 1e-6)
  # S3 is on the comparator side of both contrasts in S2.
  expect_equal(v[i, k], b2$var, tolerance = 1e-6)
  expect_equal(unname(diag(v)), res$se^2)
})

test_that("pooled rows need every weighted arm in the target population", {
  dat <- .sim_several("binomial")$data
  w <- c(S1 = 1, S2 = 1, S3 = 1, S4 = 0, S5 = 1, S6 = 0)
  arms <- stc(dat, population = "S2")
  res <- stc(dat, population = c("S2", "S5"), pool = "treatment", weights = w)
  pooled <- .bench_row(res, "lor", "A vs B", "S2")
  expect_identical(pooled$adjustment, "adjusted")
  rows <- match(c("S1 (A) vs S3 (B)", "S2 (A) vs S3 (B)"),
                arms$contrast[arms$effect == "LOR"])
  pair_w <- c(0.5, 0.5)
  expect_equal(pooled$estimate,
               sum(pair_w * arms$estimate[arms$effect == "LOR"][rows]))
  v <- attr(arms, "vcov")[arms$effect == "LOR", arms$effect == "LOR"]
  v <- v[rows, rows]
  expect_equal(pooled$se^2, drop(t(pair_w) %*% v %*% pair_w))
  # The two pairs share S3, so independence would understate the variance.
  expect_gt(pooled$se^2, sum(pair_w^2 * diag(v)) + 1e-8)

  # C's weighted arm is aggregate in S5, so in S2 the pooled contrast would
  # mix populations; S2 of A is not in S5.
  row <- .bench_row(res, "lor", "A vs C", "S2")
  expect_identical(row$adjustment, "not available")
  expect_match(row$note, "S5 \\(C\\)")
  row <- .bench_row(res, "lor", "A vs C", "S5")
  expect_identical(row$adjustment, "not available")
  expect_match(row$note, "S2 \\(A\\)")

  # With every arm weighted by its size, the aggregate arms of A and B sit in
  # different studies, so no target population has them all.
  res <- stc(dat, population = ".all", pool = "treatment", weights = "n")
  ab <- res[res$contrast == "A vs B", ]
  expect_true(all(ab$adjustment == "not available"))
  expect_error(stc(dat, population = "S1", pool = "treatment"),
               "Pooling the arms of a treatment needs `weights`")
})

test_that("two treatments as two sources of the second shape give the two-treatment numbers", {
  cases <- list(list("binomial", "logit"), list("binomial", "probit"),
                list("normal", "identity"), list("normal", "log"),
                list("poisson", "log"), list("negbinomial", "log"))
  cases <- c(lapply(cases, c, 1L), lapply(cases, c, 2L))
  for (case in cases) {
    family <- case[[1L]]
    link <- case[[2L]]
    two <- .bench_two(family, rows = case[[3L]])
    classic <- stc(two$classic, link = link)
    res <- stc(two$network, link = link, population = "S2")
    label <- "S1 (A) vs S2 (B)"
    info <- paste(family, link, case[[3L]], "rows")
    if (family == "binomial") {
      if (link == "logit") {
        lor <- .bench_row(res, "lor", label, "S2")
        expect_equal(lor$estimate, classic$estimate, tolerance = 1e-12,
                     info = info)
        expect_equal(lor$se, classic$se, tolerance = 1e-10, info = info)
      }
      rd <- .bench_row(res, "rd", label, "S2")
      expect_equal(rd$estimate, classic$rd, tolerance = 1e-12, info = info)
      expect_equal(rd$se, classic$rd_se, tolerance = 1e-10, info = info)
      rr <- .bench_row(res, "rr", label, "S2")
      expect_equal(log(rr$estimate), classic$log_rr, tolerance = 1e-12,
                   info = info)
      expect_equal(rr$se, classic$log_rr_se, tolerance = 1e-10, info = info)
    } else if (family == "normal") {
      md <- .bench_row(res, "md", label, "S2")
      expect_equal(md$estimate, classic$md, tolerance = 1e-12, info = info)
      expect_equal(md$se, classic$md_se, tolerance = 1e-10, info = info)
    } else {
      rr <- .bench_row(res, "rr", label, "S2")
      expect_equal(log(rr$estimate), classic$estimate, tolerance = 1e-12,
                   info = info)
      expect_equal(rr$se, classic$se, tolerance = 1e-10, info = info)
    }
    if (family == "negbinomial") {
      expect_equal(unname(attr(res, "phi")), classic$phi, tolerance = 1e-10,
                   info = info)
    }
    # The arm's own population is the only one an aggregate arm has.
    expect_identical(.bench_row(stc(two$network, link = link,
                                    population = "S1"),
                                if (family == "normal") "md" else "rr",
                                label, "S1")$adjustment, "not available")
  }
})

test_that("without integration points only the identity normal model reaches an aggregate target", {
  two <- .bench_two("normal", rows = 2L)
  classic <- stc(two$bare_classic)
  res <- stc(two$bare, population = "S2")
  md <- .bench_row(res, "md", "S1 (A) vs S2 (B)", "S2")
  expect_equal(md$estimate, classic$md, tolerance = 1e-12)
  expect_equal(md$se, classic$md_se, tolerance = 1e-10)
  for (family in c("binomial", "negbinomial")) {
    two <- .bench_two(family)
    expect_error(stc(two$bare, population = "S2"),
                 "requires comparator-population integration points",
                 info = family)
    # A patient-level target needs no integration points.
    res <- stc(two$bare, population = ".ipd")
    expect_identical(unique(res$adjustment), "not available", info = family)
  }
  # An aggregate arm of the earlier treatment (S2) beside a modeled one (S3)
  # in the first pair: the model's need for integration points is the error
  # shown.
  nb <- .sim_several("negbinomial")$data
  nb$has_integration <- FALSE
  nb$integration_points <- NULL
  expect_error(stc(nb, population = "S2", pool = "treatment",
                   weights = c(S1 = 0, S2 = 1, S3 = 1, S4 = 0, S5 = 1,
                               S6 = 0)),
               "requires comparator-population integration points")
  dat <- .sim_several("binomial")$data
  dat$has_integration <- FALSE
  dat$integration_points <- NULL
  res <- stc(dat, population = ".ipd")
  expect_true(all(res$adjustment[res$contrast == "S1 (A) vs S3 (B)"] ==
                    "adjusted"))
})

test_that("with no patient-level arm every row is unadjusted", {
  dat <- .bench_aggregate_only()
  expect_warning(res <- stc(dat, population = "S1"),
                 "could not be estimated from the patient-level arms")
  expect_identical(unique(res$adjustment), "unadjusted")
  ref <- suppressWarnings(naive(dat))
  expect_equal(res$estimate, ref$estimate)
  expect_equal(res$se, ref$se)
  expect_length(attr(res, "models"), 0L)
  # Pooled: no arm pooled has patient-level data, so the row is unadjusted.
  pooled <- suppressWarnings(stc(dat, population = "S3", pool = "treatment",
                                 weights = c(S1 = 1, S2 = 1, S3 = 1, S4 = 1)))
  row <- .bench_row(pooled, "rr", "A vs B", "S3")
  expect_identical(row$adjustment, "unadjusted")
  expect_match(row$note, "no arm pooled has patient-level data")
  pair <- res[res$contrast %in% c("S1 (A) vs S3 (B)", "S2 (A) vs S3 (B)"), ]
  expect_equal(log(row$estimate), mean(log(pair$estimate)))
  expect_output(print(res), "unadjusted")
  # A subset of the rows prints as a data frame.
  expect_output(print(res[c("contrast", "adjustment")]),
                "S1 \\(A\\) vs S3 \\(B\\)")
})

test_that("two-treatment stc() takes no target or pooling arguments", {
  dat <- .bench_two("binomial")$classic
  for (args in list(list(population = "S2"), list(pool = "treatment"),
                    list(weights = "n"))) {
    expect_error(do.call(stc, c(list(dat), args)),
                 "apply to data with more than two treatments or studies")
  }
})

test_that("print() and summary() label the target and the unadjusted rows", {
  dat <- .sim_several("binomial")$data
  res <- stc(dat, population = c("S1", "S4"))
  out <- capture.output(print(res))
  expect_true(any(grepl("target population", out)))
  expect_true(any(grepl("not available", out)))
  expect_true(any(grepl("unadjusted", out)))
  out <- capture.output(summary(res))
  expect_true(any(grepl("Outcome model of S1 (A)", out, fixed = TRUE)))
})

test_that("stc() refuses imputed data of several treatments", {
  dat <- .several_imputed()
  expect_error(stc(dat, population = "S1"),
               "^stc\\(\\) does not take multiply imputed data of several")
})
