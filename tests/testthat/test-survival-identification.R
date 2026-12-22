# check_identification() on survival data and fits: one location profile
# per reconstructed arm, judged by the design rank the other families use,
# and a slope the locations leave free reported as not established.

.si_designs <- list(
  one = data.frame(x1_mean = 0, x1_sd = 1, x2_mean = 0.4),
  two = data.frame(x1_mean = c(0, 0.5), x1_sd = 1, x2_mean = 0.4),
  # Three distinct arms whose means lie on a line: one profile.
  collinear = data.frame(x1_mean = c(0, 0.5, 1), x1_sd = 1, x2_mean = 0.5),
  three = data.frame(x1_mean = c(0, 0.5, 0), x1_sd = 1,
                     x2_mean = c(0.25, 0.5, 0.75))
)

# The location profiles the package credits to treatment B's arms beyond
# their intercept, from its public result.
.si_package_count <- function(dat) {
  if (is.null(dat$arms) || nrow(dat$arms) == 2L) {
    out <- check_identification(dat, verbose = FALSE)
    return(out$location_rank - 1L)
  }
  out <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  b <- out$parameters[out$parameters$label == "B", , drop = FALSE]
  if (all(b$identified %in% TRUE)) return(nrow(b))
  reason <- b$reason[!b$identified %in% TRUE][[1L]]
  as.integer(sub(".* give (\\d+) location profiles? .*", "\\1", reason))
}

test_that("at zero slopes the information about the slopes has the rule's rank", {
  # Expected information of the arms' curves at a fixed baseline, profiled
  # over the intercept and the shapes, against what check_identification()
  # credits to the same arms on the same integration points.
  cases <- list(c("exponential", "known"), c("weibull", "known"),
                c("weibull", "shared"), c("weibull", "arm"),
                c("lognormal", "known"), c("lognormal", "shared"),
                c("lognormal", "arm"))
  for (d in names(.si_designs)) {
    dat <- .si_data(.si_designs[[d]])
    count <- .si_package_count(dat)
    expect_equal(count, c(one = 0L, two = 1L, collinear = 1L,
                          three = 2L)[[d]], info = d)
    arms <- .si_arms(dat)
    for (cs in cases) {
      res <- .si_info(arms, c(0, 0), dist = cs[[1L]], shape = cs[[2L]])
      expect_equal(.si_rank(res), count,
                   info = paste(d, cs[[1L]], cs[[2L]]))
    }
  }
})

test_that("an intercept per arm absorbs every arm's location", {
  # Under study intercepts the rule counts no profile, and neither does the
  # information with one intercept per arm.
  dat <- .si_data(.si_designs$three)
  out <- check_identification(dat, model = "relaxed", intercepts = "study",
                              verbose = FALSE)
  b <- out$parameters[out$parameters$label == "B", ]
  expect_true(all(is.na(b$identified)))
  expect_match(b$reason[[1L]], "give 0 location profiles", fixed = TRUE)
  for (dist in c("weibull", "lognormal")) {
    res <- .si_info(.si_arms(dat), c(0, 0), dist = dist, intercept = "arm")
    expect_equal(.si_rank(res), 0L, info = dist)
  }
})

test_that("the rule reads declared means where a coarse grid moves the points", {
  # Declared on a line, but 16 points realize the binary proportions 0.1,
  # 0.4 and 0.7 as 2, 6 and 11 points at one (the midpoint ranks round 16 p),
  # 0.125, 0.375 and 0.6875, so the points' means are not on a line: the
  # check, on the declared means, counts one profile and reports x1 and x2 of
  # B as not established, while the information at zero slopes has a second,
  # weak direction. (The proportions of the earlier version, 0.25, 0.5 and
  # 0.75, are held exactly by 16 midpoint ranks and no longer move.)
  b <- data.frame(x1_mean = c(0, 0.5, 1), x1_sd = 1,
                  x2_mean = c(0.1, 0.4, 0.7))
  dat <- .si_data(b)
  rows <- dat$agd$data[[".trt"]] == "B"
  realized <- apply(dat$integration_points[rows, , 2L], 1L, mean)
  expect_false(isTRUE(all.equal(realized, b$x2_mean)))
  expect_identical(.si_package_count(dat), 1L)
  eig <- .si_slope_eigen(.si_info(.si_arms(dat), c(0, 0)))
  expect_equal(sum(eig > 1e-8), 2L)
  expect_lt(min(eig), 0.01)
})

test_that("away from zero slopes the curves carry more than their locations", {
  # Why a slope the locations leave free is not established rather than not
  # identified: the information is full rank once the slopes are not zero,
  # for proportional hazards and for accelerated failure time.
  dat <- .si_data(.si_designs$two)
  arms <- .si_arms(dat)
  for (dist in c("weibull", "lognormal")) {
    res <- .si_info(arms, c(0.5, -0.5), dist = dist, shape = "shared")
    expect_equal(.si_rank(res), 2L, info = dist)
  }
  out <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  # The two arms' means differ in x1 alone: x1 is identified by their
  # locations, x2 is not established.
  b <- out$parameters[out$parameters$label == "B", ]
  expect_identical(b$identified, c(TRUE, NA))
  expect_true(all(grepl("curve shapes", b$basis, fixed = TRUE)))
  expect_match(b$reason[[2L]], "a free shape or a flexible baseline can absorb",
               fixed = TRUE)

  # What the reason says of the shape: a normal mixture of normal locations
  # is again normal, so a free lognormal SD absorbs what one arm's curve says
  # about the slope of a normal covariate; a Weibull shape does not.
  q <- (seq_len(256L) - 0.5) / 256L
  arm <- list(cbind(stats::qnorm(q, 0.3, 1)))
  ev <- function(dist, shape) {
    .si_slope_eigen(.si_info(arm, 0.5, dist = dist, shape = shape))
  }
  expect_lt(ev("lognormal", "shared"), 1e-4)
  expect_gt(ev("lognormal", "known"), 1e-2)
  expect_gt(ev("weibull", "shared"), 1e-2)
})

test_that("two-treatment survival data report the comparator arm and its shape", {
  dat <- sim_survival_data(n_int = 16)
  out <- check_identification(dat, verbose = FALSE)
  expect_identical(out$family, "survival")
  expect_identical(out$location_rank, 1L)
  expect_identical(out$n_rows_needed, 3L)
  expect_true(out$flagged)
  expect_identical(out$aux_by, ".study")
  expect_identical(out$shapes$label, c("index", "comparator"))
  expect_identical(out$shapes$one_arm, c(TRUE, TRUE))
  expect_identical(out$shapes$aggregate_only, c(FALSE, TRUE))
  expect_null(out$shape_regression)
  printed <- paste(capture.output(check_identification(dat)), collapse = " ")
  printed <- gsub("\\s+", " ", printed)
  expect_match(printed, "NOT IDENTIFIED BY THE ARMS' LOCATIONS", fixed = TRUE)
  expect_match(printed, "(AgD_Arm, B) give 1 location profile(s) for the 3",
               fixed = TRUE)
  expect_match(printed, "Share the slopes (model = \"spfa\"), add comparator",
               fixed = TRUE)
  expect_match(printed, "or drop a covariate", fixed = TRUE)
  expect_match(printed, "estimated from reconstructed arms alone", fixed = TRUE)

  shared <- check_identification(dat, aux_by = "none", verbose = FALSE)
  expect_identical(shared$shapes$label, "shared")
  expect_false(shared$shapes$aggregate_only)
  printed <- paste(capture.output(check_identification(dat, aux_by = "none")),
                   collapse = " ")
  expect_false(grepl("estimated from reconstructed arms alone", printed, fixed = TRUE))
})

test_that("several-treatment survival data name the group, its arms and the count", {
  dat <- .sim_survival_several("replicated")
  # SPFA: the patients inform every shared slope.
  spfa <- check_identification(dat, model = "spfa", verbose = FALSE)
  expect_true(all(spfa$parameters$identified))
  expect_identical(spfa$family, "survival")
  expect_identical(nrow(spfa$shapes), 6L)

  # Treatment intercepts: two arms of B share one intercept, one profile.
  trt <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  par <- trt$parameters
  expect_true(all(par$identified[par$label == "A"]))
  expect_true(all(is.na(par$identified[par$label %in% c("B", "C")])))
  b <- par$reason[par$label == "B" & par$covariate == "x1"]
  expect_match(b, "The aggregate arms of group B (S2, B; S5, B) give 1",
               fixed = TRUE)
  expect_match(b, "location profile beyond their intercepts for its 2 own",
               fixed = TRUE)
  expect_match(b, "Share the slopes (`slope_class`, `relax` or model",
               fixed = TRUE)
  expect_match(b, "or drop the covariate", fixed = TRUE)
  expect_match(b, "estimated from reconstructed arms alone", fixed = TRUE)
  expect_false(grepl("intercepts = \"treatment\"", b, fixed = TRUE))
  expect_identical(trt$geometry$verdict, rep("WEAK: too few arms", 2L))
  expect_identical(trt$shapes$aggregate_only, c(FALSE, TRUE, TRUE))

  # Study intercepts: each arm's intercept absorbs its location.
  for (ic in c("study", "hierarchical")) {
    st <- check_identification(dat, model = "relaxed", intercepts = ic,
                               verbose = FALSE)
    par <- st$parameters
    expect_true(all(is.na(par$identified[par$label %in% c("B", "C")])),
                info = ic)
    c1 <- par$reason[par$label == "C" & par$covariate == "x2"]
    expect_match(c1, "group C (S3, C; S6, C) give 0 location profiles",
                 fixed = TRUE)
    expect_match(c1, "intercepts = \"treatment\"", fixed = TRUE)
    src <- st$sources[st$sources$label == "C", ]
    expect_true(all(src$role == "curve shapes"), info = ic)
  }
  printed <- gsub("\\s+", " ", paste(capture.output(check_identification(
    dat, model = "relaxed", intercepts = "study"
  )), collapse = " "))
  expect_match(printed, "possibly informed by the curve shapes of S3",
               fixed = TRUE)
  expect_match(printed, "S2: S2 (B) [estimated from one reconstructed arm]",
               fixed = TRUE)
  expect_false(grepl("mlumr() refuses", printed, fixed = TRUE))
})

test_that("a group with enough arms is identified, and a shared slope helps", {
  dat <- .si_data(.si_designs$three)
  out <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  expect_true(all(out$parameters$identified))
  two <- .si_data(.si_designs$two)
  # Relaxing x1 alone leaves one own slope for B, which two arms identify.
  out <- check_identification(two, model = "relaxed", relax = "x1",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  expect_true(all(out$parameters$identified))
})

test_that("a covariate with one value over an intercept's points is not identified", {
  # The alias at the integration points: no curve can tell the slope apart.
  b <- data.frame(x1_mean = c(0, 0.5, 1), x1_sd = 1, x2_mean = 0)
  dat <- .si_data(b)
  out <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  par <- out$parameters
  x2 <- par[par$label == "B" & par$covariate == "x2", ]
  expect_false(x2$identified)
  expect_match(x2$reason, "The aggregate arms of group B (S2, B; S3, B; S4, B)",
               fixed = TRUE)
  expect_false(grepl("absorbs part", x2$reason, fixed = TRUE))
  expect_true(par$identified[par$label == "B" & par$covariate == "x1"])
})

test_that("the same design as a binary outcome gets the same slope verdicts", {
  # A curve and a row of the two-parameter binomial both read their
  # points, and a binary row reads its mean.
  for (d in c("two", "collinear", "three")) {
    dat <- .si_data(.si_designs[[d]])
    bin <- .si_as_binary(dat)
    expect_identical(unname(bin$integration_points),
                     unname(dat$integration_points))
    for (ic in c("treatment", "study")) {
      args <- list(model = "relaxed", intercepts = ic, verbose = FALSE)
      surv <- do.call(check_identification,
                      c(list(dat), args, list(aux_by = ".trt")))$parameters
      b2 <- do.call(check_identification,
                    c(list(bin), args,
                      list(agd_likelihood = "binomial2")))$parameters
      b1 <- do.call(check_identification, c(list(bin), args))$parameters
      # The binary verdicts need a certificate away from zero slopes, which
      # the survival rule does not ask yet: a slope the binary rows
      # identify, the curves identify too.
      expect_true(all(surv$identified[b2$identified %in% TRUE] %in% TRUE),
                  info = paste(d, ic))
      expect_true(all(surv$identified[b1$identified %in% TRUE] %in% TRUE),
                  info = paste(d, ic))
    }
  }
})

test_that("survival fits are read through their own layout and shapes", {
  dat <- .sim_survival_several("replicated")
  fit <- .surv_several_fit(dat, model = "relaxed", intercepts = "treatment",
                           aux_by = ".trt")
  out <- check_identification(fit, verbose = FALSE)
  ref <- check_identification(dat, model = "relaxed",
                              intercepts = "treatment", aux_by = ".trt",
                              verbose = FALSE)
  expect_identical(out$parameters, ref$parameters)
  expect_identical(out$shapes, ref$shapes)
  expect_identical(out$aux_by, ".trt")
  expect_false(is.null(out$interactions))
  expect_error(check_identification(fit, aux_by = "none"),
               "`aux_by` is determined by the fitted object", fixed = TRUE)
  expect_output(print(check_identification(fit)),
                "Prognostic slopes and interactions")

  spfa <- .surv_several_fit(dat, model = "spfa", aux_by = "none")
  out <- check_identification(spfa, verbose = FALSE)
  expect_true(all(out$parameters$identified))
  expect_identical(out$shapes$label, "shared")
})

test_that("a fit's distribution decides what its shape absorbs", {
  dat <- .sim_survival_several("replicated")
  args <- list(model = "relaxed", intercepts = "treatment", aux_by = ".trt")
  reason_of <- function(out) {
    out$parameters$reason[out$parameters$label == "B"][[1L]]
  }
  weib <- check_identification(do.call(.surv_several_fit, c(list(dat), args)),
                               verbose = FALSE)
  expect_identical(weib$baseline, "parametric")
  expect_match(reason_of(weib), "absorbs part of that spread", fixed = TRUE)
  # No shape parameter: no shape groups and no shape sentence.
  expo <- do.call(.surv_several_fit, c(list(dat), args,
                                       list(distribution = "exponential")))
  out <- check_identification(expo, verbose = FALSE)
  expect_identical(out$baseline, "none")
  expect_identical(nrow(out$shapes), 0L)
  expect_false(grepl("baseline shape of these arms", reason_of(out),
                     fixed = TRUE))
  expect_output(print(check_identification(expo)),
                "Baseline shapes:     none (the distribution has no shape)",
                fixed = TRUE)
  # A flexible baseline can absorb the whole spread.
  flex <- do.call(.surv_several_fit, c(list(dat), args,
                                       list(distribution = "mspline")))
  out <- check_identification(flex, verbose = FALSE)
  expect_identical(out$baseline, "flexible")
  expect_match(reason_of(out), "flexible baseline of these arms", fixed = TRUE)
  expect_match(reason_of(out), "most or all of that spread", fixed = TRUE)
  # Data have no distribution yet and are read as a parametric shape.
  expect_null(do.call(check_identification,
                      c(list(dat), args, list(verbose = FALSE)))$baseline)
})

test_that("a two-treatment survival fit is read as its data are", {
  dat <- sim_survival_data(n_int = 16)
  fit <- .surv_several_fit(dat, model = "relaxed")
  out <- check_identification(fit, verbose = FALSE)
  ref <- check_identification(dat, verbose = FALSE)
  for (field in c("family", "location_rank", "aux_by", "shapes", "arms",
                  "flagged", "n_rows")) {
    expect_identical(out[[field]], ref[[field]], info = field)
  }
  expect_identical(out$baseline, "parametric")
  expect_error(check_identification(fit, aux_by = "none"),
               "`aux_by` is determined by the fitted object", fixed = TRUE)
  shared <- .surv_several_fit(dat, model = "relaxed", aux_by = "none")
  expect_identical(check_identification(shared, verbose = FALSE)$shapes$label,
                   "shared")
})

test_that("the arguments of other families are refused for survival data", {
  dat <- .sim_survival_several("replicated")
  expect_error(check_identification(dat, model = "spfa", link = "log"),
               "`link` does not apply to survival data", fixed = TRUE)
  expect_error(check_identification(dat, model = "spfa",
                                    agd_likelihood = "binomial2"),
               "`agd_likelihood` does not apply to survival data",
               fixed = TRUE)
  expect_error(check_identification(sim_survival_data(n_int = 16),
                                    link = "log"),
               "`link` does not apply to survival data", fixed = TRUE)
  expect_error(check_identification(dat, model = "spfa", aux_by = "trt"),
               "`aux_by` must be NULL", fixed = TRUE)
  # As mlumr() refuses it: treatment intercepts pool a treatment's studies.
  expect_error(check_identification(dat, model = "relaxed",
                                    intercepts = "treatment"),
               "cannot differ by study", fixed = TRUE)
  bin <- .si_as_binary(.si_data(.si_designs$two))
  expect_error(check_identification(bin, model = "spfa", aux_by = "none"),
               "`aux_by` applies to survival data", fixed = TRUE)
})

test_that("the shape regression check is a hook that returns nothing yet", {
  dat <- .sim_survival_several("replicated")
  layout <- mlumr:::.layout_skeleton(dat, model = "spfa")
  expect_null(mlumr:::.survival_shape_regression_identification(dat, layout))
  expect_null(check_identification(dat, model = "spfa",
                                   verbose = FALSE)$shape_regression)
})
