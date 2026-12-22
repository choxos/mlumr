# Aggregate rows given as strata: set_strata(), the grid, the R mirrors ------

test_that("set_strata() merges equal profiles and checks the row's patients", {
  src <- .strata_sources()
  out <- set_strata(src$agd, .strata_table())
  expect_identical(out$strata$.row, c(1L, 1L))
  expect_identical(out$strata$male, c(0, 1))
  expect_identical(out$strata$.count, c(60, 40))
  bad <- .strata_table()
  bad$count[[1L]] <- 31
  expect_error(set_strata(src$agd, bad), "sum to 101, not to the row's")
  bad$count[[1L]] <- 29.5
  expect_error(set_strata(src$agd, bad), "positive whole counts")
  bad <- .strata_table()
  bad$row[[1L]] <- 3
  expect_error(set_strata(src$agd, bad), "rows 1 to 2 of the aggregate data")
  bad <- .strata_table()
  bad$male[[1L]] <- NA
  expect_error(set_strata(src$agd, bad), "is not\\s+a joint table|not a joint")
  bad <- .strata_table()
  bad$male[[1L]] <- 0.5
  expect_error(set_strata(src$agd, bad), "must be 0 or 1")
  expect_error(set_strata(src$agd, .strata_table()[, c("row", "male",
                                                       "count")]),
               "age")
})

test_that("set_strata() refuses survival aggregate data", {
  surv <- structure(list(family = "survival"),
                    class = c("mlumr_agd_surv", "mlumr_agd", "list"))
  expect_error(set_strata(surv, .strata_table()), "reconstructed patients")
})

test_that("set_strata() takes normal rows, with or without their size", {
  normal <- function(n) {
    d <- data.frame(trt = "B", y = 1, se = 0.2, male_prop = 0.4)
    if (!missing(n)) d$n <- n
    set_agd(d, "trt", family = "normal", outcome_mean = "y",
            outcome_se = "se", outcome_n = if (!missing(n)) "n",
            cov_means = "male_prop", cov_types = "binary")
  }
  strata <- data.frame(row = 1, male = c(0, 1), count = c(60, 40))
  got <- set_strata(normal(100), strata)
  expect_identical(got$strata$.count, c(60, 40))
  expect_error(set_strata(normal(90), strata), "sum to 100, not to the row's")
  # A study of one row may leave its size missing, beside the sizes of other
  # studies; its counts are its patients, and the size is left as given.
  two <- set_agd(data.frame(study = c("S1", "S2"), trt = "B", y = 1,
                            se = 0.2, n = c(NA, 50), male_prop = 0.4),
                 "trt", family = "normal", outcome_mean = "y",
                 outcome_se = "se", outcome_n = "n", study = "study",
                 cov_means = "male_prop", cov_types = "binary")
  na_n <- set_strata(two, rbind(strata, data.frame(row = 2, male = c(0, 1),
                                                   count = c(30, 20))))
  expect_identical(na_n$strata$.count, c(60, 40, 30, 20))
  expect_identical(na_n$data$.n, c(NA, 50))
  expect_error(set_strata(two, data.frame(row = 2, male = 0, count = 49)),
               "sum to 49, not to the row's")
  no_n <- set_strata(normal(), strata)
  expect_identical(no_n$strata$.count, c(60, 40))
  expect_null(no_n$data$.n)
})

test_that("declared summaries are compared with the strata", {
  # The strata's age SD is 0.12309149...; 0.1231 is that to its precision.
  src <- .strata_sources()
  expect_no_warning(set_strata(src$agd, .strata_table()))
  off <- .strata_sources(age_sd = 0.124)
  expect_warning(set_strata(off$agd, .strata_table()),
                 "row 1, age_sd: declared 0.124, strata 0.12309")
  expect_error(set_strata(off$agd, .strata_table(), tolerance = 1e-4),
               "beyond `tolerance`: row 1, age_sd")
  expect_no_condition(set_strata(off$agd, .strata_table(), tolerance = 1e-3))
  expect_error(set_strata(off$agd, .strata_table(),
                          tolerance = c(age_sd = 1)),
               "one for each summary named by its column")
})

test_that("stacked sources offset the row keys of their strata", {
  src <- .strata_sources()
  a1 <- set_strata(src$agd, .strata_table())
  second <- set_agd(data.frame(study = "S2", trt = "C", n = 10, r = 2,
                               male_prop = 0.3, age_mean = 0, age_sd = 0),
                    "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("male_prop", "age_mean"),
                    cov_sds = c(NA, "age_sd"), study = "study")
  a2 <- set_strata(second, data.frame(row = 1, male = c(0, 1), age = 0,
                                      count = c(7, 3)))
  stacked <- .stack_strata(list(a1, a2))
  expect_identical(stacked$.row, c(1L, 1L, 3L, 3L))
  expect_identical(stacked$.count, c(60, 40, 7, 3))
})

test_that("stratified rows take their strata as points, padded at count 0", {
  src <- .strata_sources()
  dat <- .strata_integrate(combine_data(src$ipd,
                                        set_strata(src$agd, .strata_table())),
                           n_int = 8L)
  expect_identical(dat$integration_counts[1L, ],
                   c(60L, 40L, rep(0L, 6L)))
  expect_true(all(is.na(dat$integration_counts[2L, ])))
  expect_identical(unname(dat$integration_points[1L, , "male"]),
                   c(0, rep(1, 7L)))
  expect_identical(unname(dat$integration_points[1L, , "age"]),
                   c(0, rep(0.25, 7L)))
  # A row with more strata than points raises n_int.
  many <- data.frame(row = 1, male = rep(0:1, each = 3),
                     age = rep(c(-0.1, 0.1, 0.3), 2), count = c(rep(10, 5), 50))
  wide <- suppressWarnings(set_strata(src$agd, many))
  expect_message(
    .strata_n_int(combine_data(src$ipd, wide), 4L, verbose = TRUE),
    "n_int raised from 4 to 6"
  )
  # What is no number of points is refused, not raised.
  for (bad in list(0, -1, 1.5)) {
    expect_error(.strata_integrate(combine_data(src$ipd, wide), n_int = bad),
                 "`n_int` should be a positive integer")
  }
})

test_that("data whose rows are all strata need no distributions", {
  src <- .strata_sources()
  both <- rbind(.strata_table(),
                data.frame(row = 2, male = c(0, 1), age = c(0.2, 0.2),
                           count = c(25, 25)))
  # Row 2's age SD of 0.3 is not that of its strata (0).
  agd <- suppressWarnings(set_strata(src$agd, both))
  dat <- add_integration(combine_data(src$ipd, agd), verbose = FALSE)
  expect_identical(dat$n_int, 2L)
  expect_identical(dat$integration_counts, rbind(c(60L, 40L), c(25L, 25L)))
  sd <- .mixed_capture(combine_data(src$ipd, agd))$stan_data
  expect_identical(sd$weighted, 1L)
  expect_identical(as.integer(sd$stratified), c(1L, 1L))
  expect_identical(sd$c_int, rbind(c(60L, 40L), c(25L, 25L)))
})

# The same row as 60 points at one profile and 40 at the other, unweighted.
.strata_expanded <- function(src) {
  dat <- .strata_integrate(combine_data(src$ipd, src$agd))
  dat$integration_points[1L, , "male"] <- rep(c(0, 1), c(60L, 40L))
  dat$integration_points[1L, , "age"] <- rep(c(0, 0.25), c(60L, 40L))
  dat
}

test_that("weighted points match the patients they stand for", {
  src <- .strata_sources()
  weighted <- .strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  )
  expanded <- .strata_expanded(src)
  # The realized means of the identification checks.
  expect_equal(.agd_realized_profiles(weighted, c("male", "age")),
               .agd_realized_profiles(expanded, c("male", "age")),
               tolerance = 1e-14)
  # The population of compare_populations(): the mass at each profile.
  mass <- function(d) {
    p <- .agd_population_rows(d, d$agd$data$.study[[1L]], c("male", "age"),
                              moments = FALSE)
    key <- paste(p$x[, "male"], p$x[, "age"])
    tapply(p$q, key, sum)
  }
  m_w <- mass(weighted)
  m_e <- mass(expanded)
  expect_equal(m_w[names(m_e)], m_e, tolerance = 1e-14)
  # stc() standardizes over the same patients.
  s_w <- stc(weighted)
  s_e <- stc(expanded)
  expect_equal(s_w$estimate, s_e$estimate, tolerance = 1e-12)
  expect_equal(s_w$se, s_e$se, tolerance = 1e-12)
})

test_that("a row given as strata has the moments of its patients", {
  src <- .strata_sources()
  dat <- .strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  )
  study <- dat$agd$data$.study[[1L]]
  w <- c(0.6, 0.4)
  x <- cbind(male = c(0, 1), age = c(0, 0.25))
  m <- colSums(w * x)
  one <- dat
  one$agd$data <- dat$agd$data[1L, , drop = FALSE]
  one$integration_points <- dat$integration_points[1L, , , drop = FALSE]
  one$integration_counts <- dat$integration_counts[1L, , drop = FALSE]
  got <- .agd_population_rows(one, study, c("male", "age"))
  expect_equal(got$mean, m, tolerance = 1e-14)
  # As the 100 patients would give as a patient-level study.
  patients <- x[rep(1:2, c(60L, 40L)), ]
  expect_equal(unname(got$cov), unname(stats::cov(patients)),
               tolerance = 1e-14)
})

test_that("strata of stacked sources land on their rows of the grid", {
  ipd <- set_ipd(data.frame(study = "S1", trt = "A", male = rep(0:1, 30),
                            y = rep(c(0, 1, 1), 20)),
                 "trt", "y", "male", study = "study")
  agd <- function(study, trt, n, p) {
    set_agd(data.frame(study = study, trt = trt, n = n, r = round(n / 3),
                       male_prop = p), "trt", outcome_n = "n",
            outcome_r = "r", cov_means = "male_prop", cov_types = "binary",
            study = "study")
  }
  b <- set_strata(agd(c("S2", "S3"), "B", c(10, 20), c(0.3, 0.5)),
                  data.frame(row = c(1, 1, 2, 2), male = c(0, 1, 0, 1),
                             count = c(7, 3, 10, 10)))
  c <- set_strata(agd("S4", "C", 40, 0.25),
                  data.frame(row = 1, male = c(0, 1), count = c(30, 10)))
  dat <- combine_data(ipd, list(b, c))
  all_strata <- add_integration(dat, verbose = FALSE)
  expect_identical(all_strata$agd$data$.n, c(10, 20, 40))
  expect_identical(all_strata$integration_counts,
                   rbind(c(7L, 3L), c(10L, 10L), c(30L, 10L)))
  # Drawn points replaced by strata are not checked against the summaries.
  # (The warning that 4 points may be too few is not the one checked.)
  drawn <- suppressWarnings(expect_no_warning(
    add_integration(dat, n_int = 4L, verbose = FALSE,
                    male = distr(qbern, prob = male_mean)),
    message = "contradicts the declared"
  ))
  expect_identical(drawn$integration_counts,
                   rbind(c(7L, 3L, 0L, 0L), c(10L, 10L, 0L, 0L),
                         c(30L, 10L, 0L, 0L)))
})

test_that("the target rows of a fit weigh a stratified row by its counts", {
  object <- list(
    family = "binomial",
    layout = list(pop_ipd = integer(0), pop_agd = c(1L, 1L)),
    stan_data = list(
      n_cov = 1L, n_int = 3L, n_agd_rows = 2L, n_agd = c(10, 30),
      X_int = array(c(1, 4, 2, 5, 2, 6), c(2L, 3L, 1L)),
      weighted = 1L, stratified = array(c(1L, 0L)),
      c_int = rbind(c(2L, 8L, 0L), c(0L, 0L, 0L))
    )
  )
  got <- .target_rows(object, 1L)
  expect_identical(as.vector(got$x), c(1, 2, 2, 4, 5, 6))
  expect_equal(got$w, c(0.25 * c(0.2, 0.8, 0), rep(0.75 / 3, 3L)),
               tolerance = 1e-15)
  object$stan_data$weighted <- 0L
  expect_equal(.target_rows(object, 1L)$w,
               c(rep(0.25 / 3, 3L), rep(0.75 / 3, 3L)), tolerance = 1e-15)
})

# Count sources: patients followed for one unit of time each.
.strata_count_sources <- function(family) {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2), t = 1)
  ipd$y <- stats::rpois(80, exp(-0.5 + 0.3 * ipd$male))
  agd <- data.frame(trt = "B", n = c(100, 50), r = c(45, 30), E = c(100, 50),
                    male_prop = c(0.4, 0.5), age_mean = c(0.1, 0.2),
                    age_sd = c(0.1231, 0.3))
  list(
    ipd = set_ipd(ipd, "trt", "y", c("male", "age"), family = family,
                  exposure = "t"),
    agd = set_agd(agd, "trt", family = family, outcome_n = "n",
                  outcome_r = "r", outcome_E = "E",
                  cov_means = c("male_prop", "age_mean"),
                  cov_sds = c(NA, "age_sd"))
  )
}

test_that("count and negative binomial stc() weigh strata as patients", {
  for (family in c("poisson", "negbinomial")) {
    src <- .strata_count_sources(family)
    weighted <- .strata_integrate(
      combine_data(src$ipd, set_strata(src$agd, .strata_table()))
    )
    s_w <- suppressWarnings(stc(weighted))
    s_e <- suppressWarnings(stc(.strata_expanded(src)))
    expect_equal(s_w$estimate, s_e$estimate, tolerance = 1e-12,
                 info = family)
    expect_equal(s_w$se, s_e$se, tolerance = 1e-12, info = family)
  }
})

# Normal sources: a positive outcome, so that both links apply.
.strata_normal_sources <- function() {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2))
  ipd$y <- exp(1 + 0.3 * ipd$male - 0.4 * ipd$age + stats::rnorm(80, 0, 0.1))
  agd <- data.frame(trt = "B", n = c(100, 50), y = c(2.6, 2.9),
                    se = c(0.05, 0.08), male_prop = c(0.4, 0.5),
                    age_mean = c(0.1, 0.2), age_sd = c(0.1231, 0.3))
  list(
    ipd = set_ipd(ipd, "trt", "y", c("male", "age"), family = "normal"),
    agd = set_agd(agd, "trt", family = "normal", outcome_n = "n",
                  outcome_mean = "y", outcome_se = "se",
                  cov_means = c("male_prop", "age_mean"),
                  cov_sds = c(NA, "age_sd"))
  )
}

test_that("a normal fit sends the strata of its rows", {
  src <- .strata_normal_sources()
  weighted <- combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  sd <- .mixed_capture(.strata_integrate(weighted, n_int = 8L))$stan_data
  expect_identical(sd$weighted, 1L)
  expect_identical(as.integer(sd$stratified), c(1L, 0L))
  expect_identical(sd$c_int[1L, ], c(60L, 40L, rep(0L, 6L)))
  expect_equal(.fit_point_weights(sd)[1L, ], c(0.6, 0.4, rep(0, 6L)),
               tolerance = 1e-15)
  # The covariates are centered on the declared means, so the padding of a
  # row given as strata does not move the center.
  sd16 <- .mixed_capture(.strata_integrate(weighted, n_int = 16L))$stan_data
  expect_identical(sd16$cov_center, sd$cov_center)
  plain <- .mixed_capture(.strata_integrate(
    combine_data(src$ipd, src$agd), n_int = 8L
  ))$stan_data
  expect_identical(plain$weighted, 0L)
  expect_length(plain$stratified, 0L)
  expect_identical(plain$cov_center, sd$cov_center)
})

test_that("normal stc() weighs strata as patients under both links", {
  src <- .strata_normal_sources()
  weighted <- .strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  )
  expanded <- .strata_expanded(src)
  for (link in c("identity", "log")) {
    s_w <- suppressWarnings(stc(weighted, link = link))
    s_e <- suppressWarnings(stc(expanded, link = link))
    expect_equal(s_w$estimate, s_e$estimate, tolerance = 1e-12, info = link)
    expect_equal(s_w$se, s_e$se, tolerance = 1e-12, info = link)
  }
})

test_that("the comparator SMD weighs a stratified row's points by counts", {
  src <- .strata_normal_sources()
  population <- function(dat) {
    sd <- .mixed_capture(dat)$stan_data
    seen <- new.env()
    testthat::local_mocked_bindings(
      .smd_from_md = function(object, md, x, w, standardize_by, ...) {
        seen$x <- x
        seen$w <- w / sum(w)
        md
      }
    )
    object <- list(draws = data.frame(delta_comparator = 0),
                   stan_data = sd, data = list(covariates = c("male", "age")))
    .marginal_effects_smd(object, "comparator", FALSE, NULL, "outcome")
    keep <- seen$w > 0
    key <- paste(seen$x[keep, 1L], seen$x[keep, 2L])
    tapply(seen$w[keep], key, sum)
  }
  m_w <- population(.strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  ))
  m_e <- population(.strata_expanded(src))
  expect_identical(sort(names(m_w)), sort(names(m_e)))
  expect_equal(m_w[names(m_e)], m_e, tolerance = 1e-14)
})

test_that("the network benchmarks weigh strata as patients", {
  src <- .strata_count_sources("negbinomial")
  ipd <- set_ipd(cbind(src$ipd$data[, c("male", "age")], study = "S1",
                       trt = "A", y = src$ipd$data$.outcome, t = 1),
                 "trt", "y", c("male", "age"), family = "negbinomial",
                 exposure = "t", study = "study")
  agd <- src$agd
  agd$data$.study <- c("S2", "S3")
  network <- function(agd) combine_data(list(ipd), list(agd))
  weighted <- .strata_integrate(network(set_strata(agd, .strata_table())))
  expanded <- .strata_integrate(network(agd))
  expanded$integration_points[1L, , "male"] <- rep(c(0, 1), c(60L, 40L))
  expanded$integration_points[1L, , "age"] <- rep(c(0, 0.25), c(60L, 40L))
  layout <- .build_layout(weighted, model = "spfa")
  # The target rows: the mass at each profile of the aggregate population.
  pop <- layout$pop_agd[[1L]]
  mass <- function(d) {
    t <- .bench_target_rows(d, layout, pop, "negbinomial", "log")
    tapply(t$w, paste(t$newdata$male, t$newdata$age), sum)
  }
  m_w <- mass(weighted)
  m_e <- mass(expanded)
  expect_equal(m_w[names(m_e)], m_e, tolerance = 1e-14)
  # The extra-Poisson variance of the arm's log rate.
  arm <- layout$arm_agd[[1L]]
  expect_equal(.bench_nb_extra(weighted, layout, arm, c(0.3, -0.2), 0.5),
               .bench_nb_extra(expanded, layout, arm, c(0.3, -0.2), 0.5),
               tolerance = 1e-12)
})

test_that("imputed data carry the strata to every imputation", {
  # Each imputation is combined with the same aggregate source, strata
  # included, and integrated as ordinary data; mlumr() builds the grid of
  # rows all given as strata, as for one fit.
  withr::local_seed(2026)
  y <- stats::rbinom(80, 1, 0.4)
  one <- function() {
    data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
               age = stats::rnorm(80, 0, 0.2), y = y)
  }
  src <- .strata_sources()
  ipd <- set_ipd(imputations(one(), one()), "trt", "y", c("male", "age"))
  agd <- set_strata(src$agd, .strata_table())
  dat <- .strata_integrate(combine_data(ipd, agd))
  for (k in 1:2) {
    imp <- dat$imputations[[k]]
    expect_identical(imp$integration_counts[1L, 1:2], c(60L, 40L))
    expanded <- imp
    expanded$integration_counts <- NULL
    expanded$integration_points[1L, , "male"] <- rep(c(0, 1), c(60L, 40L))
    expanded$integration_points[1L, , "age"] <- rep(c(0, 0.25), c(60L, 40L))
    expect_equal(stc(imp)$estimate, stc(expanded)$estimate,
                 tolerance = 1e-12)
  }
  both <- rbind(.strata_table(),
                data.frame(row = 2, male = c(0, 1), age = 0.2,
                           count = c(25, 25)))
  all_strata <- combine_data(ipd, suppressWarnings(set_strata(src$agd, both)))
  sd <- suppressWarnings(.mixed_capture(all_strata))$stan_data
  expect_identical(sd$c_int, rbind(c(60L, 40L), c(25L, 25L)))
})

test_that("correlation scenarios keep the strata of stratified rows", {
  src <- .strata_sources()
  weighted <- .strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table()))
  )
  scenario <- suppressWarnings(.regenerate_integration(
    weighted, cor = matrix(c(1, 0.5, 0.5, 1), 2L)
  ))$data
  expect_identical(scenario$integration_counts, weighted$integration_counts)
  expect_identical(scenario$integration_points[1L, , ],
                   weighted$integration_points[1L, , ])
  expanded <- scenario
  expanded$integration_counts <- NULL
  expanded$integration_points[1L, , "male"] <- rep(c(0, 1), c(60L, 40L))
  expanded$integration_points[1L, , "age"] <- rep(c(0, 0.25), c(60L, 40L))
  expect_equal(stc(scenario)$estimate, stc(expanded)$estimate,
               tolerance = 1e-12)
  # Rows all given as strata have no correlation to vary.
  both <- rbind(.strata_table(),
                data.frame(row = 2, male = c(0, 1), age = 0.2,
                           count = c(25, 25)))
  agd <- suppressWarnings(set_strata(src$agd, both))
  dat <- add_integration(combine_data(src$ipd, agd), verbose = FALSE)
  fit <- structure(list(data = dat), class = "mlumr_fit")
  expect_error(integration_sensitivity(fit), "is given as strata")
})

test_that("normal strata reach every imputation and correlation scenario", {
  src <- .strata_normal_sources()
  # The same row as 60 and 40 points at its two profiles.
  expand <- function(d) {
    d$integration_counts <- NULL
    d$integration_points[1L, , "male"] <- rep(c(0, 1), c(60L, 40L))
    d$integration_points[1L, , "age"] <- rep(c(0, 0.25), c(60L, 40L))
    d
  }
  agd <- set_strata(src$agd, .strata_table())
  withr::local_seed(2026)
  y <- src$ipd$data$.outcome
  one <- function() {
    data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
               age = stats::rnorm(80, 0, 0.2), y = y)
  }
  ipd <- set_ipd(imputations(one(), one()), "trt", "y", c("male", "age"),
                 family = "normal")
  dat <- .strata_integrate(combine_data(ipd, agd))
  for (k in 1:2) {
    imp <- dat$imputations[[k]]
    expect_identical(imp$integration_counts[1L, 1:2], c(60L, 40L))
    expect_equal(stc(imp, link = "log")$estimate,
                 stc(expand(imp), link = "log")$estimate, tolerance = 1e-12)
  }
  weighted <- .strata_integrate(combine_data(src$ipd, agd))
  scenario <- suppressWarnings(.regenerate_integration(
    weighted, cor = matrix(c(1, 0.5, 0.5, 1), 2L)
  ))$data
  expect_identical(scenario$integration_counts, weighted$integration_counts)
  expect_equal(stc(scenario, link = "log")$estimate,
               stc(expand(scenario), link = "log")$estimate,
               tolerance = 1e-12)
})

test_that("exported points and the grid check read the strata's counts", {
  src <- .strata_sources()
  weighted <- .strata_integrate(
    combine_data(src$ipd, set_strata(src$agd, .strata_table())), n_int = 8L
  )
  long <- unnest_integration(weighted)
  expect_identical(long$.count[long$.agd_row == 1L], c(60L, 40L, rep(0L, 6)))
  expect_true(all(is.na(long$.count[long$.agd_row == 2L])))
  chk <- suppressWarnings(check_integration(
    weighted, male = distr(qbern, prob = male_mean),
    age = distr(stats::qnorm, mean = age_mean, sd = age_sd)
  ))
  tab <- chk$marginals
  row1 <- tab[tab$agd_row == 1L & tab$covariate == "male", ]
  expect_equal(row1$mean_current, 0.4)
  expect_equal(row1$mean_doubled, 0.4)
})

test_that("rows on one set of profiles with other counts stay distinct", {
  src <- .strata_sources()
  agd <- set_agd(data.frame(trt = "B", n = c(100, 50), r = c(30, 20),
                            male_prop = 0.4, age_mean = 0.1,
                            age_sd = 0.1231),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
  # The same two profiles at 60:40 and at 25:25.
  same <- rbind(.strata_table()[1:2, ],
                data.frame(row = 2, male = c(0, 1), age = c(0, 0.25),
                           count = c(25, 25)))
  same$count[1L] <- 60
  agd_same <- suppressWarnings(set_strata(agd, same))
  dat <- .strata_integrate(combine_data(src$ipd, agd_same))
  expect_identical(.agd_distinct_profiles(dat), 2L)
  # The same declared summaries over other joint tables: 60 at (0, 0) and 40
  # at (1, 0.25), against 10 at (0, 0), 20 at (0, 0.25) and 20 at (1, 0).
  other <- rbind(.strata_table()[1:2, ],
                 data.frame(row = 2, male = c(0, 0, 1), age = c(0, 0.25, 0),
                            count = c(10, 20, 20)))
  other$count[1L] <- 60
  joint <- combine_data(src$ipd, suppressWarnings(set_strata(agd, other)))
  expect_length(unique(.agd_declared_keys(joint)), 2L)
  # Rows without strata keep their keys.
  plain <- combine_data(src$ipd, agd)
  expect_length(unique(.agd_declared_keys(plain)), 1L)
})

test_that("a distribution has one key as strata or as a grid", {
  pts <- rbind(c(0, 0), c(1, 0.25), c(1, 0.25), c(1, 0.25))
  x_int <- aperm(array(c(pts, pts, pts), c(4L, 2L, 3L)), c(3L, 1L, 2L))
  # Row 1 as strata 25:75 (padding repeats its last profile), row 2 a grid
  # with a quarter of its points at the first profile, row 3 strata 75:25.
  counts <- rbind(c(25L, 75L, 0L, 0L), NA, c(75L, 25L, 0L, 0L))
  key <- .agd_grid_keys(x_int, counts)
  expect_identical(key[1L], key[2L])
  expect_false(key[3L] == key[1L])
  # Before the points are drawn, a row given as strata reads its table: an
  # age that is one value in every stratum does not vary, whatever its SD.
  src <- .strata_sources()
  flat <- data.frame(row = 1, male = c(0, 1), age = 0.1, count = c(60, 40))
  dat <- combine_data(src$ipd, suppressWarnings(set_strata(src$agd, flat)))
  spread <- .agd_row_spread(dat, x_int = NULL)
  expect_identical(unname(spread[1L, ]), c(TRUE, FALSE))
  expect_identical(unname(spread[2L, ]), c(TRUE, TRUE))
})

test_that("the grid check reads the patients of a row given as strata", {
  src <- .strata_sources()
  agd <- set_agd(data.frame(trt = "B", n = c(10, 4), r = c(3, 2),
                            male_prop = c(0.1, 0.5), age_mean = c(0.1, 0.5),
                            age_sd = c(sqrt(0.1), sqrt(1 / 3))),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
  # Row 1: (0, 0), (1, 0) and (0, 1) at 8, 1 and 1, whose patients have a
  # correlation of -1/9. Row 2: ages 0, 0, 1 and 1, a sample SD of
  # sqrt(1/3) as declared.
  tab <- data.frame(row = c(1, 1, 1, 2, 2), male = c(0, 1, 0, 0, 1),
                    age = c(0, 0, 1, 0, 1), count = c(8, 1, 1, 2, 2))
  dat <- .strata_integrate(combine_data(src$ipd, set_strata(agd, tab)),
                           n_int = 8L)
  chk <- suppressWarnings(check_integration(
    dat, male = distr(qbern, prob = male_mean),
    age = distr(stats::qnorm, mean = age_mean, sd = age_sd)
  ))
  cors <- chk$correlations
  expect_equal(cors$cor_current[cors$agd_row == 1L], -0.1111)
  expect_equal(cors$cor_doubled[cors$agd_row == 1L], -0.1111)
  age <- chk$marginals[chk$marginals$covariate == "age", ]
  expect_equal(age$rel_diff_sd_target, c(0, 0), tolerance = 1e-6)
  expect_equal(age$sd_current[2L], 0.5)
})

test_that("a study given wholly as strata has the covariance of its patients", {
  # Four patients aged 0, 1, 0 and 1: one row of four, or two rows of two.
  ipd <- set_ipd(data.frame(trt = "A", age = c(0, 1, 0.5), y = c(0, 1, 1)),
                 "trt", "y", "age")
  agd <- function(n, mean, sd) {
    set_agd(data.frame(trt = "B", n = n, r = 1, age_mean = mean,
                       age_sd = sd), "trt", outcome_n = "n",
            outcome_r = "r", cov_means = "age_mean", cov_sds = "age_sd")
  }
  one <- set_strata(agd(4, 0.5, sqrt(1 / 3)),
                    data.frame(row = 1, age = c(0, 1), count = c(2, 2)))
  two <- set_strata(agd(c(2, 2), 0.5, sqrt(1 / 2)),
                    data.frame(row = c(1, 1, 2, 2), age = c(0, 1, 0, 1),
                               count = 1))
  cov_of <- function(a) {
    spec <- distr(stats::qnorm, mean = age_mean, sd = age_sd)
    d <- suppressWarnings(add_integration(combine_data(ipd, a), n_int = 4L,
                                          verbose = FALSE, age = spec))
    .agd_population_rows(d, d$agd$data$.study[[1L]], "age")$cov[1L, 1L]
  }
  expect_equal(cov_of(one), 1 / 3, tolerance = 1e-14)
  expect_equal(cov_of(two), 1 / 3, tolerance = 1e-14)
})

test_that("set_strata() keeps other rows, refuses shared names and bounds counts", {
  src <- .strata_sources()
  row2 <- data.frame(row = 2, male = c(0, 1), age = c(0, 0.4),
                     count = c(25, 25))
  agd <- suppressWarnings(set_strata(set_strata(src$agd, .strata_table()),
                                     row2))
  expect_identical(sort(unique(agd$strata$.row)), c(1L, 2L))
  expect_identical(agd$strata$.count[agd$strata$.row == 1L], c(60, 40))
  # A repeated call for a row replaces its strata.
  again <- suppressWarnings(set_strata(agd, transform(row2, row = 1,
                                                      count = c(50, 50)),
                                       tolerance = Inf))
  expect_identical(again$strata$.count, c(50, 50, 25, 25))
  # One column cannot give two roles.
  tab <- .strata_table()
  tab$n <- tab$count
  expect_error(set_strata(src$agd, tab, count = "age"),
               "cannot give two of")
  expect_error(set_strata(src$agd, tab, row = "count"), "cannot give two of")
  # Counts that merge beyond the integer range are refused, not lost.
  pois <- set_agd(data.frame(trt = "B", r = 3, E = 10, male_prop = 0.5),
                  "trt", family = "poisson", outcome_r = "r",
                  outcome_E = "E", cov_means = "male_prop",
                  cov_types = "binary")
  for (male in list(c(0, 0), c(0, 1))) {
    big <- data.frame(row = 1, male = male, count = c(2^30, 2^30))
    expect_error(set_strata(pois, big, tolerance = Inf),
                 "more patients than an integer can hold")
  }
})

test_that("rows given as strata are left out before any point is drawn", {
  ipd <- set_ipd(data.frame(study = "S1", trt = "A", male = rep(0:1, 30),
                            age = rep(c(-0.2, 0, 0.3), 20),
                            y = rep(c(0, 1, 1), 20)),
                 "trt", "y", c("male", "age"), study = "study")
  agd <- function(study, trt, n, p, sd) {
    set_agd(data.frame(study = study, trt = trt, n = n, r = round(n / 3),
                       male_prop = p, age_mean = 0, age_sd = sd),
            "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("male_prop", "age_mean"),
            cov_sds = c(NA, "age_sd"), study = "study")
  }
  # Study S2 is known patient by profile; S3 is drawn.
  s2 <- set_strata(agd("S2", "B", 10, 0.3, 0),
                   data.frame(row = 1, male = c(0, 1), age = 0,
                              count = c(7, 3)))
  dat <- combine_data(ipd, list(s2, agd("S3", "C", 40, 0.25, 0.1)))
  spec <- list(male = distr(qbern, prob = male_mean),
               age = distr(stats::qnorm, mean = age_mean, sd = age_sd))
  d <- suppressWarnings(add_integration(dat, n_int = 16L, verbose = FALSE,
                                        by_study = list(S3 = spec)))
  expect_identical(d$integration_counts[1L, 1:2], c(7L, 3L))
  expect_identical(d$integration_specs$studies$S2$cor_source, "strata")
  # The points are rebuilt from the stored specification, and a scenario
  # cannot give a correlation to the study of strata.
  again <- .regenerate_integration(d)$data
  expect_identical(again$integration_points, d$integration_points)
  expect_error(.regenerate_integration(d, list(S2 = diag(2))),
               "fixes it")
  # One matrix for every study, and a scaled correlation, pass the study of
  # strata by.
  scen <- .integration_scenarios(d$integration_specs, list(diag(2)), 0.5)
  for (nm in names(scen)) {
    got <- .regenerate_integration(d, scen[[nm]]$cor)$data
    expect_identical(got$integration_points[1L, , ],
                     d$integration_points[1L, , ], info = nm)
  }
  # Within one study, a stratified row's own parameters are never read: an
  # SD of 0 in a quantile that refuses it does not stop the draw.
  strict <- function(p, mean, sd) {
    stopifnot(all(sd > 0))
    stats::qnorm(p, mean, sd)
  }
  two <- set_strata(agd("S2", "B", c(10, 40), c(0.3, 0.25), c(0, 0.1)),
                    data.frame(row = 1, male = c(0, 1), age = 0,
                               count = c(7, 3)))
  one <- combine_data(ipd, two)
  got <- suppressWarnings(add_integration(
    one, n_int = 16L, verbose = FALSE, male = distr(qbern, prob = male_mean),
    age = distr(strict, mean = age_mean, sd = age_sd)
  ))
  expect_identical(got$integration_counts[1L, 1:2], c(7L, 3L))
  # The grid check reads its distribution types from the drawn rows too.
  chk <- suppressWarnings(check_integration(
    got, male = distr(qbern, prob = male_mean),
    age = distr(strict, mean = age_mean, sd = age_sd), verbose = FALSE
  ))
  expect_identical(nrow(chk$marginals), 4L)
})

test_that("the names of strata are reserved in every family of set_agd()", {
  d <- data.frame(trt = "B", n = 10, r = 3, E = 5, y = 1, se = 0.2,
                  .count_mean = 0.5, .count_sd = 0.1)
  expect_error(set_agd(d, "trt", family = "normal", outcome_mean = "y",
                       outcome_se = "se", outcome_n = "n",
                       cov_means = ".count_mean", cov_sds = ".count_sd"),
               "\\.count")
  expect_error(set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = ".count_mean", cov_sds = ".count_sd"),
               "\\.count")
  expect_error(set_agd(d, "trt", family = "poisson", outcome_r = "r",
                       outcome_E = "E", cov_means = ".count_mean",
                       cov_sds = ".count_sd"),
               "\\.count")
})

test_that("a study of strata weighed by exposure keeps its mixture", {
  # Count rows declared "exposure" weigh by exposure: the study's mean is the
  # exposure-weighted mean of its rows; under "patients", the default, it is
  # the patients' mean.
  ipd <- set_ipd(data.frame(trt = "A", male = c(0, 1, 1), y = c(0, 1, 2),
                            t = 1), "trt", "y", "male", family = "poisson",
                 exposure = "t")
  mean_of <- function(...) {
    agd <- set_agd(data.frame(trt = "B", n = c(10, 10), r = c(3, 5),
                              E = c(5, 20), male_prop = c(0.2, 0.6)),
                   "trt", family = "poisson", outcome_n = "n",
                   outcome_r = "r", outcome_E = "E", cov_means = "male_prop",
                   cov_types = "binary", ...)
    agd <- set_strata(agd, data.frame(row = c(1, 1, 2, 2),
                                      male = c(0, 1, 0, 1),
                                      count = c(8, 2, 4, 6)))
    d <- add_integration(combine_data(ipd, agd), verbose = FALSE)
    unname(.agd_population_rows(d, d$agd$data$.study[[1L]], "male")$mean)
  }
  expect_equal(mean_of(rate_row_weights = "exposure"), 0.2 * 0.2 + 0.8 * 0.6,
               tolerance = 1e-14)
  expect_equal(mean_of(), 0.5 * 0.2 + 0.5 * 0.6, tolerance = 1e-14)
})

test_that("the strata of a row without a size give its arm's size", {
  agd <- function(study, ...) {
    set_agd(data.frame(study = study, trt = "B", y = 3, se = 0.2, x_mean = 0.6,
                       n = 90), "trt", family = "normal", outcome_mean = "y",
            outcome_se = "se", cov_means = "x_mean", cov_types = "binary",
            study = "study", ...)
  }
  table <- data.frame(row = 1, x = c(0, 1), count = c(40, 60))
  ipd <- set_ipd(data.frame(trt = "A", y = c(1, 2, 4, 3), x = c(0, 1, 0, 1)),
                 "trt", "y", "x", family = "normal")
  dat <- combine_data(ipd, list(set_strata(agd("S1"), table),
                                agd("S2", outcome_n = "n"), agd("S3")))
  expect_identical(dat$arms$n, c(4, 100, 90, NA))
  # Pooling by sample size reads the arm's size.
  units <- data.frame(treatment = "B", trt = 2L, study = c("S1", "S2"),
                      n = dat$arms$n[2:3], label = c("S1 (B)", "S2 (B)"))
  expect_equal(.pool_weights(units, "n"), c(100, 90) / 190)
})
