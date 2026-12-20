# naive() and stc() pool multiply imputed data of several treatments or
# studies by Rubin's rules, row by row with the joint covariance. Expected
# values are formed here from the imputations' own tables.

# Imputed data as combine_data() builds them, from one data set whose first
# covariate moves by `shifts` in the patient-level rows.
.bim_mi <- function(dat, shifts) {
  cov <- dat$covariates[[1L]]
  dats <- lapply(shifts, function(s) {
    d <- dat
    d$ipd$data[[cov]] <- d$ipd$data[[cov]] + s
    d
  })
  structure(list(imputations = dats, m = length(dats), family = dat$family,
                 covariates = dat$covariates,
                 index_treatment = dat$index_treatment,
                 comparator_treatment = dat$comparator_treatment,
                 has_integration = FALSE),
            class = "mlumr_mi_data")
}

# Ordered data of three treatments with integration points.
.bim_ordered <- function() {
  cats <- c("none", "mild", "moderate", "severe")
  frame <- function(trt, study, n, shift, seed) {
    set.seed(seed)
    x <- stats::rnorm(n)
    latent <- shift + 0.8 * x + stats::rlogis(n)
    df <- data.frame(trt = trt, study = study, x = x,
                     y = as.character(cut(latent, c(-Inf, 0, 1, 2, Inf),
                                          labels = cats)))
    set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
            categories = cats)
  }
  agd <- set_agd(data.frame(trt = "C", study = "S3", c1 = c(30, 25),
                            c2 = c(NA, 20), c3 = c(25, 15), c4 = c(20, 10),
                            x_mean = c(0.2, 0.4), x_sd = 1),
                 "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  add_integration(combine_data(list(frame("A", "S1", 150, 0.5, 2026),
                                    frame("B", "S2", 120, 1, 2027)), agd),
                  n_int = 64L, verbose = FALSE,
                  x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
}

# One call per family and benchmark, on data of the second shape.
.bim_cases <- function() {
  surv <- .sim_survival_several("three")
  list(
    binomial_naive = list(.sim_several("binomial")$data, naive, list()),
    binomial_stc = list(.sim_several("binomial")$data, stc,
                        list(population = "S2")),
    normal_stc = list(.sim_several("normal")$data, stc,
                      list(population = "S2")),
    poisson_stc = list(.sim_several("poisson")$data, stc,
                       list(population = "S2")),
    negbinomial_naive = list(.sim_several("negbinomial")$data, naive, list()),
    negbinomial_stc = list(.sim_several("negbinomial")$data, stc,
                           list(population = "S2")),
    survival_naive = list(surv, naive, list()),
    survival_stc = list(surv, stc, list(population = "S2", n_boot = 20L,
                                        seed = 2026L, at_time = c(1, 2))),
    ordered_naive = list(.bim_ordered(), naive, list()),
    ordered_stc = list(.bim_ordered(), stc, list(population = "S3"))
  )
}

.bim_run <- function(case, data) {
  suppressWarnings(do.call(case[[2L]], c(list(data), case[[3L]])))
}

test_that("identical imputations give the result of one data set exactly", {
  for (nm in names(.bim_cases())) {
    case <- .bim_cases()[[nm]]
    one <- .bim_run(case, case[[1L]])
    pooled <- .bim_run(case, .bim_mi(case[[1L]], c(0, 0, 0)))
    for (col in names(one)) {
      expect_identical(pooled[[col]], one[[col]], info = paste(nm, col))
    }
    expect_identical(attr(pooled, "vcov"), attr(one, "vcov"), info = nm)
    keep <- setdiff(names(attributes(one)), c("vcov", "names", "row.names"))
    for (a in keep) {
      expect_identical(attr(pooled, a), attr(one, a), info = paste(nm, a))
    }
    mi <- attr(pooled, "mi")
    expect_identical(mi$m, 3L)
    expect_true(all(mi$pooled$between[!is.na(mi$pooled$between)] == 0))
  }
})

test_that("each row is .rubin_pool() of that row, with the total covariance", {
  for (nm in names(.bim_cases())) {
    case <- .bim_cases()[[nm]]
    shifts <- c(0, 0.15, -0.1)
    pooled <- .bim_run(case, .bim_mi(case[[1L]], shifts))
    each <- lapply(shifts, function(s) {
      .bim_run(case, .bim_mi(case[[1L]], s)$imputations[[1L]])
    })
    ratio <- tolower(pooled$effect) %in% c("rr", "hr", "rmstr", "chr", "tr",
                                           "exp_delta_eta")
    q <- t(vapply(each, function(r) {
      e <- r$estimate
      e[ratio] <- log(e[ratio])
      e
    }, numeric(nrow(pooled))))
    mi <- attr(pooled, "mi")
    for (j in which(!is.na(pooled$se))) {
      # The row alone, as a two-treatment result of that estimate.
      scalar <- lapply(seq_along(each), function(k) {
        se <- sqrt(attr(each[[k]], "vcov")[j, j])
        z <- stats::qnorm(0.975)
        list(estimate = q[k, j], se = se, ci_lower = q[k, j] - z * se,
             ci_upper = q[k, j] + z * se)
      })
      ref <- .rubin_pool(scalar, 0.95)
      ref_row <- ref$mi$pooled
      expect_equal(attr(pooled, "estimate_vcov_scale")[[j]], ref$estimate,
                   tolerance = 1e-10, info = paste(nm, j))
      expect_equal(pooled$se[[j]], ref$se, tolerance = 1e-10)
      expect_equal(mi$pooled$df[[j]], ref_row$df, tolerance = 1e-10)
      expect_equal(mi$pooled$lambda[[j]], ref_row$lambda, tolerance = 1e-10)
      lower <- if (ratio[[j]]) exp(ref$ci_lower) else ref$ci_lower
      if (pooled$effect[[j]] %in% c("RD", "RD_CATEGORY")) {
        lower <- max(lower, -1)
      }
      expect_equal(pooled$lower[[j]], lower, tolerance = 1e-10)
    }
    # The joint covariance: mean within plus (1 + 1/m) times between.
    ok <- !is.na(pooled$se)
    w <- Reduce(`+`, lapply(each, attr, "vcov")) / 3
    b <- stats::cov(q)
    expected <- (w + (1 + 1 / 3) * b)[ok, ok]
    expect_equal(unname(attr(pooled, "vcov")[ok, ok]), unname(expected),
                 tolerance = 1e-10, info = nm)
    ev <- eigen(attr(pooled, "vcov")[ok, ok], symmetric = TRUE,
                only.values = TRUE)$values
    expect_gt(min(ev), -1e-10 * max(ev), label = nm)
  }
})

# A table as naive() and stc() return it, from its rows on the scale of
# their covariance.
.bim_table <- function(q, v, effect) {
  ratio <- effect == "RR"
  se <- sqrt(diag(v))
  z <- stats::qnorm(0.975)
  out <- data.frame(variable = paste0("row", seq_along(q)), effect = effect,
                    estimate = ifelse(ratio, exp(q), q), se = se,
                    lower = ifelse(ratio, exp(q - z * se), q - z * se),
                    upper = ifelse(ratio, exp(q + z * se), q + z * se),
                    adjustment = "unadjusted", note = "a note",
                    stringsAsFactors = FALSE)
  dimnames(v) <- list(out$variable, out$variable)
  .mlumr_result(out, "mlumr_naive_network", vcov = v, family = "binomial",
                estimate_vcov_scale = q)
}

test_that("the total covariance recovers a known between-imputation spread", {
  withr::local_seed(2026)
  effect <- c("LOR", "RD", "RR", "LOR")
  w <- matrix(c(0.10, 0.02, 0.01, 0.00,
                0.02, 0.08, 0.00, 0.01,
                0.01, 0.00, 0.09, 0.02,
                0.00, 0.01, 0.02, 0.07), 4)
  b <- matrix(c(0.040, 0.010, 0.000, 0.005,
                0.010, 0.030, 0.008, 0.000,
                0.000, 0.008, 0.050, 0.010,
                0.005, 0.000, 0.010, 0.020), 4)
  mu <- c(0.2, 0.1, -0.3, 0.5)
  m <- 5L
  reps <- 4000L
  chol_b <- chol(b)
  acc <- matrix(0, 4, 4)
  smallest <- Inf
  for (r in seq_len(reps)) {
    qs <- matrix(stats::rnorm(m * 4), m) %*% chol_b +
      matrix(mu, m, 4, byrow = TRUE)
    tabs <- lapply(seq_len(m), function(k) .bim_table(qs[k, ], w, effect))
    pooled <- .rubin_pool_table(tabs, 0.95)
    acc <- acc + attr(pooled, "vcov")
    smallest <- min(smallest, min(eigen(attr(pooled, "vcov"), symmetric = TRUE,
                                        only.values = TRUE)$values))
  }
  expect_equal(unname(acc / reps), w + (1 + 1 / m) * b, tolerance = 0.02)
  expect_gt(smallest, 0)
  # Two imputations: B has rank one, and W keeps the total positive
  # definite.
  qs <- rbind(mu, mu + c(0.3, -0.2, 0.1, 0.4))
  pooled <- .rubin_pool_table(lapply(1:2, function(k) {
    .bim_table(qs[k, ], w, effect)
  }), 0.95)
  b2 <- stats::cov(qs)
  expect_identical(qr(b2)$rank, 1L)
  expect_equal(unname(attr(pooled, "vcov")), w + 1.5 * b2, tolerance = 1e-12)
  expect_gt(min(eigen(attr(pooled, "vcov"), symmetric = TRUE,
                      only.values = TRUE)$values), 0)
})

test_that("a row missing in some imputations is missing in the pool", {
  w <- diag(c(0.1, 0.2, 0.3))
  tabs <- lapply(1:3, function(k) {
    .bim_table(c(0.1, 0.2, 0.3) * k, w, c("LOR", "RD", "RD"))
  })
  tabs[[2L]]$estimate[[2L]] <- NA
  tabs[[2L]]$note[[2L]] <- "not available: a reason"
  attr(tabs[[2L]], "estimate_vcov_scale")[[2L]] <- NA
  v <- attr(tabs[[2L]], "vcov")
  v[2L, ] <- NA
  v[, 2L] <- NA
  attr(tabs[[2L]], "vcov") <- v
  pooled <- .rubin_pool_table(tabs, 0.95)
  expect_true(is.na(pooled$estimate[[2L]]))
  expect_true(is.na(pooled$se[[2L]]))
  expect_identical(pooled$adjustment[[2L]], "not available")
  expect_identical(pooled$note[[2L]],
                   "not available in imputation 2: not available: a reason")
  expect_true(all(is.na(attr(pooled, "vcov")[2L, ])))
  # The other rows are pooled over every imputation.
  expect_equal(pooled$estimate[c(1L, 3L)], c(0.2, 0.6), tolerance = 1e-12)
  expect_equal(attr(pooled, "vcov")[1L, 3L],
               (1 + 1 / 3) * stats::cov(c(0.1, 0.2, 0.3), c(0.3, 0.6, 0.9)),
               tolerance = 1e-12)
  # A pooled risk difference keeps its interval in [-1, 1].
  near <- lapply(1:3, function(k) {
    .bim_table(c(0.9, 0.95, 0.92)[k], matrix(0.04), "RD")
  })
  bounded <- .rubin_pool_table(near, 0.95)
  expect_identical(bounded$upper, 1)
  expect_gt(bounded$estimate + 1.96 * bounded$se, 1)
  # A column that differs between imputations is not pooled.
  for (k in 1:3) tabs[[k]]$horizon <- k
  expect_true(all(is.na(.rubin_pool_table(tabs, 0.95)$horizon)))
  for (k in 1:3) tabs[[k]]$horizon <- NULL
  # A number that differs between imputations, such as a dispersion, is
  # averaged and named; a table that differs is dropped and named.
  for (k in 1:3) {
    attr(tabs[[k]], "phi") <- k
    attr(tabs[[k]], "arms") <- data.frame(n = k)
  }
  pooled <- .rubin_pool_table(tabs, 0.95)
  expect_identical(attr(pooled, "phi"), 2)
  expect_identical(attr(pooled, "mi")$averaged, "phi")
  expect_null(attr(pooled, "arms"))
  expect_identical(attr(pooled, "mi")$unpooled, "arms")
  expect_length(attr(pooled, "imputations"), 3L)
})

test_that("bootstrap counts are kept per imputation, not averaged", {
  one <- suppressWarnings(stc(.sim_survival_several("three"),
                              population = "S2", n_boot = 3L, seed = 2026L))
  fewer <- one
  attr(fewer, "n_boot") <- 2L
  # Imputations whose resamples failed to fit in different numbers: the
  # counts stay integers, one per imputation, and print as their range.
  pooled <- .rubin_pool_table(list(fewer, one), 0.95)
  expect_identical(attr(pooled, "n_boot"), c(2L, 3L))
  expect_identical(attr(pooled, "mi")$per_imputation, "n_boot")
  expect_false("n_boot" %in% attr(pooled, "mi")$averaged)
  shown <- utils::capture.output(print(pooled))
  expect_true(any(grepl(paste0("Standard errors from 2 to 3 bootstrap ",
                               "resamples \\(the fewest and the most of 2 ",
                               "imputations\\)"), shown)))
  expect_no_error(utils::capture.output(summary(pooled)))
  # Equal counts print as before.
  same <- .rubin_pool_table(list(one, one), 0.95)
  expect_identical(attr(same, "n_boot"), attr(one, "n_boot"))
  expect_identical(
    grep("bootstrap", utils::capture.output(print(same)), value = TRUE),
    grep("bootstrap", utils::capture.output(print(one)), value = TRUE)
  )
  expect_no_error(utils::capture.output(summary(same)))
  # RMST rows to different horizons are not one estimand.
  later <- one
  attr(later, "rmst_horizon") <- attr(one, "rmst_horizon") + 1
  expect_error(.rubin_pool_table(list(one, later), 0.95),
               "The RMST horizon differs between imputations", fixed = TRUE)
})

test_that("derived rows are pooled where they are linear, ratios on the log", {
  dat <- .sim_several("binomial")$data
  mi <- .bim_mi(dat, c(0, 0.2, -0.1))
  pairs <- stc(mi, population = "S2")
  pooled <- stc(mi, population = "S2", pool = "treatment",
                weights = c(S1 = 1, S2 = 2, S3 = 1, S4 = 3, S5 = 1, S6 = 1))
  V <- attr(pairs, "vcov")
  wa <- c(1, 2) / 3
  wb <- c(1, 3) / 4
  for (eff in c("lor", "rd")) {
    parts <- sprintf("%s[%s vs %s, S2]", eff,
                     rep(c("S1 (A)", "S2 (A)"), each = 2L),
                     rep(c("S3 (B)", "S4 (B)"), 2L))
    pw <- rep(wa, each = 2L) * rep(wb, 2L)
    v <- sprintf("%s[A vs B, S2]", eff)
    expect_equal(pooled$estimate[pooled$variable == v],
                 sum(pw * pairs$estimate[match(parts, pairs$variable)]),
                 tolerance = 1e-10)
    expect_equal(attr(pooled, "vcov")[v, v],
                 drop(pw %*% V[parts, parts] %*% pw), tolerance = 1e-10)
  }
  # A ratio is the exponential of the mean log, not the mean ratio.
  each <- attr(pairs, "imputations")
  v <- "rr[S1 (A) vs S3 (B), S2]"
  ratios <- vapply(each, function(r) r$estimate[r$variable == v], numeric(1))
  expect_equal(pairs$estimate[pairs$variable == v], exp(mean(log(ratios))),
               tolerance = 1e-12)
  expect_false(isTRUE(all.equal(pairs$estimate[pairs$variable == v],
                                mean(ratios), tolerance = 1e-10)))
  # The models differ between imputations and are not pooled; a list of
  # models with the same coefficients and covariance is kept (see the test
  # of identical imputations).
  expect_null(attr(pairs, "models"))
  expect_true("models" %in% attr(pairs, "mi")$unpooled)
  out <- utils::capture.output(print(pairs))
  expect_true(any(grepl("Pooled over 3 imputations by Rubin's rules", out)))
  expect_true(any(grepl("not pooled: models", out)))
  expect_no_error(utils::capture.output(summary(pairs)))
})

test_that("two-treatment imputed data are pooled as before", {
  frames <- lapply(1:3, function(k) {
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), 8),
               x = sin(seq_len(40)) + 0.1 * k)
  })
  dat <- combine_data(
    set_ipd(imputations(frames), "trt", "y", "x"),
    set_agd(data.frame(trt = "B", n = 100, r = 40, x_mean = 0.1, x_sd = 1),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_sds = "x_sd")
  )
  dat_pts <- add_integration(dat, n_int = 32L, verbose = FALSE,
                             x = distr(stats::qnorm, mean = x_mean,
                                       sd = x_sd))
  for (f in list(naive, stc)) {
    d <- if (identical(f, stc)) dat_pts else dat
    res <- f(d)
    ref <- .rubin_pool(lapply(d$imputations, f), 0.95)
    ref$data <- d
    expect_identical(res, ref)
    expect_s3_class(res, if (identical(f, stc)) "mlumr_stc" else "mlumr_naive")
  }
})
