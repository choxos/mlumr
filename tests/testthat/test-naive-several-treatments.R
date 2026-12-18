# naive() on data of several treatments: one unadjusted contrast per pair of
# arms, on the effect scales of marginal_effects(), and pooled contrasts with
# stated weights.

test_that("naive() takes several treatments in every non-survival family", {
  effects <- list(binomial = c("LOR", "RD", "RR"), normal = "MD",
                  poisson = "RR", negbinomial = "RR")
  for (family in names(effects)) {
    dat <- .sim_several(family)$data
    res <- naive(dat)
    expect_s3_class(res, "mlumr_naive_network")
    # Three treatments of two arms each: four pairs of arms per pair of
    # treatments, three pairs of treatments.
    expect_identical(nrow(res), 12L * length(effects[[family]]),
                     label = family)
    expect_identical(unique(res$effect), effects[[family]])
    expect_true(all(res$adjustment == "unadjusted"))
    expect_true(all(is.na(res$population)))
    expect_true(all(grepl("^unadjusted", res$note)))
    expect_true(all(is.finite(res$estimate) & res$se > 0))
    expect_identical(attr(res, "family"), family)
  }
})

test_that("naive() contrasts the crude arm summaries by hand", {
  z <- stats::qnorm(0.975)
  dat <- .sim_several("binomial")$data
  res <- naive(dat)
  s1 <- .bench_ipd_arm(dat, "S1")
  s4 <- .bench_agd_arm(dat, "S4")
  p1 <- mean(s1$.outcome)
  n1 <- nrow(s1)
  p4 <- s4$.r / s4$.n
  n4 <- s4$.n
  v1 <- p1 * (1 - p1) / n1
  v4 <- p4 * (1 - p4) / n4
  row <- .bench_row(res, "lor", "S1 (A) vs S4 (B)")
  expect_equal(row$estimate, stats::qlogis(p1) - stats::qlogis(p4))
  expect_equal(row$se, sqrt(v1 / (p1 * (1 - p1))^2 + v4 / (p4 * (1 - p4))^2))
  expect_equal(row$lower, row$estimate - z * row$se)
  row <- .bench_row(res, "rd", "S1 (A) vs S4 (B)")
  expect_equal(row$estimate, p1 - p4)
  expect_equal(row$se, sqrt(v1 + v4))
  row <- .bench_row(res, "rr", "S1 (A) vs S4 (B)")
  # A ratio, as marginal_effects() reports it; its SE is that of the log.
  expect_equal(row$estimate, p1 / p4)
  expect_equal(row$se, sqrt(v1 / p1^2 + v4 / p4^2))
  expect_equal(row$upper, exp(log(p1 / p4) + z * row$se))

  dat <- .sim_several("normal")$data
  row <- .bench_row(naive(dat), "md", "S3 (B) vs S6 (C)")
  s3 <- .bench_ipd_arm(dat, "S3")
  s6 <- .bench_agd_arm(dat, "S6")
  expect_equal(row$estimate, mean(s3$.outcome) - s6$.y)
  expect_equal(row$se, sqrt(stats::var(s3$.outcome) / nrow(s3) + s6$.se^2))

  dat <- .sim_several("poisson")$data
  row <- .bench_row(naive(dat), "rr", "S2 (A) vs S3 (B)")
  s2 <- .bench_agd_arm(dat, "S2")
  s3 <- .bench_ipd_arm(dat, "S3")
  expect_equal(row$estimate, (s2$.r / s2$.E) /
                 (sum(s3$.outcome) / sum(s3$.exposure)))
  expect_equal(row$se, sqrt(1 / s2$.r + 1 / sum(s3$.outcome)))
})

test_that("naive() takes the negative binomial dispersion from every patient-level arm", {
  skip_if_not_installed("MASS")
  dat <- .sim_several("negbinomial")$data
  res <- naive(dat)
  ipd <- dat$ipd$data
  ipd$arm <- factor(ipd$.study)
  # The oracle: MASS's iteration in phi on the model with one rate per arm.
  nb <- suppressWarnings(MASS::glm.nb(.outcome ~ 0 + arm + offset(log(.exposure)),
                                      data = ipd))
  expect_equal(attr(res, "phi"), nb$theta, tolerance = 1e-4)
  inv_phi <- 1 / attr(res, "phi")
  s1 <- .bench_ipd_arm(dat, "S1")
  s4 <- .bench_agd_arm(dat, "S4")
  share1 <- s1$.exposure / sum(s1$.exposure)
  row <- .bench_row(res, "rr", "S1 (A) vs S4 (B)")
  expect_equal(row$estimate, (sum(s1$.outcome) / sum(s1$.exposure)) /
                 (s4$.r / s4$.E))
  expect_equal(row$se, sqrt(1 / sum(s1$.outcome) + inv_phi * sum(share1^2) +
                              1 / s4$.r + inv_phi / s4$.n))
})

test_that("two treatments as two sources of the second shape give the two-treatment numbers", {
  cases <- expand.grid(family = c("binomial", "normal", "poisson",
                                  "negbinomial"),
                       rows = 1:2, stringsAsFactors = FALSE)
  for (k in seq_len(nrow(cases))) {
    family <- cases$family[[k]]
    two <- .bench_two(family, rows = cases$rows[[k]])
    classic <- naive(two$classic)
    res <- naive(two$network)
    label <- "S1 (A) vs S2 (B)"
    if (family == "binomial") {
      lor <- .bench_row(res, "lor", label)
      expect_equal(lor$estimate, classic$estimate, tolerance = 1e-12)
      expect_equal(lor$se, classic$se, tolerance = 1e-12)
      rd <- .bench_row(res, "rd", label)
      expect_equal(rd$estimate, classic$rd, tolerance = 1e-12)
      expect_equal(rd$se, classic$rd_se, tolerance = 1e-12)
      rr <- .bench_row(res, "rr", label)
      expect_equal(log(rr$estimate), classic$log_rr, tolerance = 1e-12)
      expect_equal(rr$se, classic$log_rr_se, tolerance = 1e-12)
    } else {
      eff <- if (family == "normal") "md" else "rr"
      row <- .bench_row(res, eff, label)
      est <- if (eff == "rr") log(row$estimate) else row$estimate
      expect_equal(est, classic$estimate, tolerance = 1e-12, label = family)
      expect_equal(row$se, classic$se, tolerance = 1e-10, label = family)
    }
    if (family == "negbinomial") {
      expect_equal(attr(res, "phi"), classic$phi, tolerance = 1e-8)
    }
  }
})

test_that("with no patient-level arm the negative binomial SEs are NA", {
  dat <- .bench_aggregate_only("negbinomial")
  expect_warning(res <- naive(dat),
                 paste("could not be estimated from the patient-level arms",
                       "\\(there are no patient-level arms in the",
                       "comparison\\), so the standard errors and intervals",
                       "that need it are NA"))
  expect_true(is.na(attr(res, "phi")))
  pois <- naive(.bench_aggregate_only("poisson"))
  expect_equal(res$estimate, pois$estimate)
  expect_true(all(is.na(res$se) & is.na(res$lower) & is.na(res$upper)))
  expect_output(print(res), "not estimated; no standard error where")
})

test_that("very large pooling weights are normalized", {
  dat <- .sim_several("binomial")$data
  res <- naive(dat, pool = "treatment",
               weights = c(S1 = 1e308, S2 = 1e308, S3 = 1, S4 = 1, S5 = 1,
                           S6 = 1))
  w <- attr(res, "weights")
  expect_identical(w$weight[w$treatment == "A"], c(0.5, 0.5))
  expect_true(all(is.finite(res$estimate)))
})

test_that("an arm of weight zero is read by no row and estimated not at all", {
  # A normal arm of one patient has no variance to estimate; at weight zero
  # the pooled rows are those of the data without it.
  one <- .bench_four("normal", n1 = 1L)
  without <- .bench_four("normal", n1 = 1L, drop = TRUE)
  expect_error(naive(one), "at least two IPD observations")
  res <- naive(one, pool = "treatment",
               weights = c(S1 = 0, S2 = 1, S3 = 1, S4 = 1))
  ref <- naive(without, pool = "treatment",
               weights = c(S2 = 1, S3 = 1, S4 = 1))
  expect_equal(.bench_pooled(res), .bench_pooled(ref), tolerance = 1e-12)
  # A negative binomial arm at weight zero does not feed the dispersion.
  skip_if_not_installed("MASS")
  nb <- .bench_four("negbinomial")
  without <- .bench_four("negbinomial", drop = TRUE)
  res <- naive(nb, pool = "treatment",
               weights = c(S1 = 0, S2 = 1, S3 = 1, S4 = 1))
  ref <- naive(without, pool = "treatment",
               weights = c(S2 = 1, S3 = 1, S4 = 1))
  expect_equal(attr(res, "phi"), attr(ref, "phi"), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(attr(naive(nb), "phi"), attr(ref, "phi"))))
  expect_equal(.bench_pooled(res), .bench_pooled(ref), tolerance = 1e-12)
  arms <- attr(res, "arms")
  expect_identical(arms$in_rows, c(FALSE, TRUE, TRUE, TRUE))
  expect_true(all(is.na(arms$events[!arms$in_rows])))
})

test_that("arms that share an arm are correlated through it", {
  dat <- .sim_several("binomial")$data
  res <- naive(dat)
  v <- attr(res, "vcov")
  lor <- res$effect == "LOR"
  a <- which(lor & res$contrast == "S1 (A) vs S3 (B)")
  b <- which(lor & res$contrast == "S1 (A) vs S4 (B)")
  c <- which(lor & res$contrast == "S2 (A) vs S4 (B)")
  s1 <- .bench_ipd_arm(dat, "S1")
  p1 <- mean(s1$.outcome)
  # The covariance of two contrasts with S1 on the same side is the variance
  # of S1's log odds; contrasts with no arm in common are independent.
  expect_equal(v[a, b], 1 / (nrow(s1) * p1 * (1 - p1)))
  expect_equal(v[a, c], 0)
  expect_equal(unname(diag(v)), res$se^2)
  # A shared arm on opposite sides gives a negative covariance.
  d <- which(lor & res$contrast == "S3 (B) vs S5 (C)")
  s3 <- .bench_ipd_arm(dat, "S3")
  p3 <- mean(s3$.outcome)
  expect_equal(v[a, d], -1 / (nrow(s3) * p3 * (1 - p3)))
})

test_that("the covariance through a shared arm is the one repeated samples show", {
  # Three normal arms, one patient-level arm in two contrasts.
  withr::local_seed(2026)
  agd <- set_agd(data.frame(trt = c("B", "C"), study = c("S2", "S3"),
                            n = 100, y = c(0.4, -0.1), se = 0.1,
                            x_mean = 0),
                 "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y", outcome_se = "se", cov_means = "x_mean",
                 study = "study")
  one <- function() {
    ipd <- set_ipd(data.frame(trt = "A", study = "S1",
                              y = stats::rnorm(40, 0, 2), x = stats::rnorm(40)),
                   "trt", "y", "x", family = "normal", study = "study")
    naive(combine_data(list(ipd), list(agd)))
  }
  first <- one()
  reps <- t(vapply(seq_len(600), function(i) one()$estimate[1:2], numeric(2)))
  expect_equal(first$contrast[1:2], c("S1 (A) vs S2 (B)", "S1 (A) vs S3 (C)"))
  # The aggregate arms are fixed here, so all the spread is the shared arm's.
  expect_equal(stats::cov(reps)[1, 2], 4 / 40, tolerance = 0.2)
  expect_equal(attr(first, "vcov")[1, 2], stats::var(reps[, 1]),
               tolerance = 0.2)
})

test_that("pooled contrasts are weighted means of the arm contrasts", {
  dat <- .sim_several("binomial")$data
  arms <- naive(dat)
  w <- c(S1 = 1, S2 = 3, S3 = 2, S4 = 2, S5 = 1, S6 = 1)
  res <- naive(dat, pool = "treatment", weights = w)
  expect_identical(nrow(res), 9L)
  expect_identical(res$contrast[1:3], c("A vs B", "A vs C", "B vs C"))
  expect_true(all(is.na(res$study_a)) && all(is.na(res$study_b)))
  expect_identical(res$averaged_on[res$effect == "LOR"], rep("log odds", 3))
  # In the order of the arms: the patient-level sources come first.
  expect_identical(attr(res, "weights")$study,
                   c("S1", "S3", "S2", "S4", "S5", "S6"))
  expect_identical(attr(res, "weights")$weight,
                   c(0.25, 0.5, 0.75, 0.5, 0.5, 0.5))
  # The pooled contrast of A and B: pair weights a_j b_l over the four pairs.
  rows <- which(arms$effect == "LOR" & arms$treatment_a == "A" &
                  arms$treatment_b == "B")
  pair_w <- c(0.25 * 0.5, 0.25 * 0.5, 0.75 * 0.5, 0.75 * 0.5)
  expect_identical(arms$contrast[rows],
                   c("S1 (A) vs S3 (B)", "S1 (A) vs S4 (B)",
                     "S2 (A) vs S3 (B)", "S2 (A) vs S4 (B)"))
  pooled <- .bench_row(res, "lor", "A vs B")
  expect_equal(pooled$estimate, sum(pair_w * arms$estimate[rows]))
  # Its variance comes from the joint covariance of the pairs, which share
  # arms; treating them as independent would give another number.
  v <- attr(arms, "vcov")[rows, rows]
  expect_equal(pooled$se^2, drop(t(pair_w) %*% v %*% pair_w))
  expect_false(isTRUE(all.equal(pooled$se^2, sum(pair_w^2 * diag(v)))))
  expect_true(all(grepl("^unadjusted", res$note)))
})

test_that("pooling needs weights when a treatment has several arms", {
  dat <- .sim_several("binomial")$data
  expect_error(naive(dat, pool = "treatment"),
               "Pooling the arms of a treatment needs `weights`")
  expect_error(naive(dat, weights = "n"),
               "`weights` apply with pool = \"treatment\"", fixed = TRUE)
  # A Poisson aggregate arm without `outcome_n` has no known size.
  dat <- .sim_several("poisson")$data
  expect_error(naive(dat, pool = "treatment", weights = "n"),
               "The number of patients of S2 \\(A\\).* is not known")
  res <- naive(.sim_several("normal")$data, pool = "treatment", weights = "n")
  expect_equal(attr(res, "weights")$weight,
               rep(c(150, 200, 200), each = 2) / rep(c(350, 400), c(4, 2)))
})

test_that("two-treatment naive() takes no pooling arguments", {
  dat <- .bench_two("binomial")$classic
  expect_error(naive(dat, pool = "treatment"),
               "apply to data with more than two treatments or studies")
  expect_error(naive(dat, weights = "n"),
               "apply to data with more than two treatments or studies")
})

test_that("print() and summary() say the comparisons are unadjusted", {
  res <- naive(.sim_several("negbinomial")$data)
  out <- capture.output(print(res))
  expect_true(any(grepl("without covariate adjustment", out)))
  expect_true(any(grepl("S1 (A) vs S3 (B)", out, fixed = TRUE)))
  expect_true(any(grepl("Dispersion", out)))
  out <- capture.output(summary(res))
  expect_true(any(grepl("Arms:", out)))
})

test_that("naive() pools imputed data of several treatments", {
  dat <- .several_imputed()
  res <- naive(dat)
  expect_s3_class(res, "mlumr_naive_network")
  expect_identical(attr(res, "mi")$m, 2L)
  expect_identical(res$variable, naive(dat$imputations[[1L]])$variable)
})

test_that("data of one treatment are still refused", {
  dat <- .sim_survival_several("three")
  dat$treatments <- dat$treatments[1L, ]
  expect_error(naive(dat), paste0("^naive\\(\\) does not yet support data ",
                                  "with more than two treatments"))
  expect_error(stc(dat), paste0("^stc\\(\\) does not yet support data ",
                                "with more than two treatments"))
})
