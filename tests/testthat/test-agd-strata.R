# Aggregate rows given as strata: set_strata(), the grid, the R mirrors ------

.strata_sources <- function(age_sd = 0.1231) {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2))
  ipd$y <- stats::rbinom(80, 1, 0.4)
  agd <- data.frame(trt = "B", n = c(100, 50), r = c(30, 20),
                    male_prop = c(0.4, 0.5), age_mean = c(0.1, 0.2),
                    age_sd = c(age_sd, 0.3))
  list(
    ipd = set_ipd(ipd, "trt", "y", c("male", "age")),
    agd = set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                  cov_means = c("male_prop", "age_mean"),
                  cov_sds = c(NA, "age_sd"))
  )
}

# Row 1: 60 patients at (0, 0) and 40 at (1, 0.25), given in three strata.
.strata_table <- function() {
  data.frame(row = 1, male = c(0, 1, 0), age = c(0, 0.25, 0),
             count = c(30, 40, 30))
}

.strata_integrate <- function(dat, n_int = 100L) {
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    male = distr(qbern, prob = male_mean),
    age = distr(stats::qnorm, mean = age_mean, sd = age_sd)
  ))
}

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

test_that("set_strata() refuses survival and normal aggregate data", {
  surv <- structure(list(family = "survival"),
                    class = c("mlumr_agd_surv", "mlumr_agd", "list"))
  expect_error(set_strata(surv, .strata_table()), "reconstructed patients")
  normal <- set_agd(data.frame(trt = "B", y = 1, se = 0.2, n = 100,
                               male_prop = 0.4), "trt", family = "normal",
                    outcome_mean = "y", outcome_se = "se", outcome_n = "n",
                    cov_means = "male_prop", cov_types = "binary")
  expect_error(set_strata(normal, data.frame(row = 1, male = c(0, 1),
                                             count = c(60, 40))),
               "binomial, Poisson and negative binomial")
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
