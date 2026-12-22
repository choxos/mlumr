# compare_models() pairs the pointwise terms of fits that score the same
# units: each term holds the same outcome, study and treatment, and the same
# patient covariates or aggregate summaries where both fits hold them. Fits
# of the same data in another row order are matched; anything else stops.
# The fits come from mlumr() with the backend replaced, so nothing is
# sampled; their pointwise terms are set by each test.

# A binary two-treatment data set: twelve patients, one aggregate row.
.su_ipd <- function() {
  data.frame(trt = "Zeta", study = "S1",
             y = c(1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1),
             x1 = round(seq(-1.4, 1.4, length.out = 12), 2),
             x2 = rep(0:1, 6), x3 = rep(c(0, 0, 1), 4))
}

.su_agd <- function() {
  data.frame(trt = "Alpha", x1_mean = 0.3, x1_sd = 0.9, x2_mean = 0.5,
             x3_mean = 0.4, n = 40L, r = 15L)
}

# The data with the covariates `covs`, integrated at four points.
.su_data <- function(ipd = .su_ipd(), agd = .su_agd(), covs = c("x1", "x2")) {
  continuous <- covs == "x1"
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", covs, study = "study"),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = paste0(covs, "_mean"),
            cov_sds = ifelse(continuous, "x1_sd", NA),
            cov_types = ifelse(continuous, "continuous", "binary"))
  )
  marg <- list(x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
               x2 = distr(qbern, prob = x2_mean),
               x3 = distr(qbern, prob = x3_mean))
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = 4L, verbose = FALSE), marg[covs]
  )))
}

# The pointwise terms `terms` (draws by terms, in the order of
# extract_log_lik()) stored under the program's names.
.su_terms <- function(fit, terms) {
  n_ipd <- fit$stan_data$n_ipd
  n <- ncol(terms)
  colnames(terms) <- c(sprintf("log_lik_ipd[%d]", seq_len(n_ipd)),
                       sprintf("log_lik_agd[%d]", seq_len(n - n_ipd)))
  fit$draws <- as.data.frame(terms, optional = TRUE)
  fit$chain_ids <- rep(1:2, each = nrow(terms) / 2L)
  fit
}

.su_random_terms <- function(n_terms, n_draws = 200L, seed = 2026) {
  withr::with_seed(seed, matrix(stats::rnorm(n_draws * n_terms, -1, 0.3),
                                n_draws))
}

# A two-treatment fit of `data` with random terms.
.su_fit <- function(data, seed = 2026, ...) {
  fit <- .two_treatment_capture_fit(data, list(...))$fit
  .su_terms(fit, .su_random_terms(fit$stan_data$n_ipd + 1L, seed = seed))
}

.su_compare <- function(...) {
  utils::capture.output(out <- suppressWarnings(compare_models(...)))
  out
}

test_that("compare_models() refuses fits whose rows hold other observations", {
  skip_if_not_installed("loo")
  a <- .su_fit(.su_data())
  # The outcome vector is unchanged in each case.
  covariate <- .su_ipd()
  covariate$x1[2] <- 0.77
  study <- .su_ipd()
  study$study <- "S9"
  summary <- .su_agd()
  summary$x1_mean <- -0.3
  cases <- list(
    list(.su_data(covariate), "the patients' covariate `x1`"),
    list(.su_data(study), "the study and treatment of each row"),
    list(.su_data(agd = summary), "the aggregate rows' summary `x1_mean`")
  )
  for (case in cases) {
    b <- .su_fit(case[[1]], seed = 1)
    for (criterion in c("dic", "loo", "waic")) {
      expect_error(
        .su_compare(a = a, b = b, criterion = criterion),
        paste0("a and b differ in ", case[[2]], ". Their rows are not the ",
               "same observations in another order either"),
        fixed = TRUE, info = paste(case[[2]], criterion)
      )
    }
  }
})

test_that("a fit of the same rows in another order is paired by what each row holds", {
  skip_if_not_installed("loo")
  # Patients 1 and 3 have the same outcome and other covariates: the
  # outcome vector of the reordered data is the same as the first's.
  for (order in list(c(3L, 2L, 1L, 4:12), c(2:12, 1L))) {
    moved <- .su_ipd()[order, ]
    a_fit <- .two_treatment_capture_fit(.su_data(), list())$fit
    b_fit <- .two_treatment_capture_fit(.su_data(moved), list(model = "relaxed"))$fit
    # The second fit's terms are the first's, each at its patient's row.
    terms <- .su_random_terms(13L)
    a <- .su_terms(a_fit, terms)
    b <- .su_terms(b_fit, terms[, c(order, 13L)])
    for (criterion in c("loo", "waic")) {
      expect_message(
        cmp <- .su_compare(a = a, b = b, criterion = criterion),
        "b holds the terms of a in another order", fixed = TRUE
      )
      # Paired by row, the two scores are the same, term by term.
      expect_identical(unname(cmp[, "elpd_diff"]), c(0, 0), info = criterion)
      expect_identical(unname(cmp[, "se_diff"]), c(0, 0), info = criterion)
    }
    expect_message(.su_compare(a = a, b = b, criterion = "dic"),
                   "DIC sums over the terms", fixed = TRUE)
  }
})

test_that("rows tied on what both fits hold are paired only when one fit cannot tell them apart", {
  skip_if_not_installed("loo")
  rev_ipd <- .su_ipd()[12:1, ]
  a <- .su_fit(.su_data())
  # Without x1, patients of equal outcome and x2 have the same inputs, so
  # their terms are the same function and any pairing gives one score.
  b <- .su_fit(.su_data(rev_ipd, covs = "x2"), seed = 1)
  expect_message(.su_compare(a = a, b = b, criterion = "loo"),
                 "b holds the terms of a in another order", fixed = TRUE)
  # With x3 the second fit tells them apart by a covariate the first does
  # not hold, and the first by x1: which row is which is not established.
  c3 <- .su_fit(.su_data(rev_ipd, covs = c("x2", "x3")), seed = 1)
  for (criterion in c("loo", "waic")) {
    expect_error(.su_compare(a = a, c = c3, criterion = criterion),
                 "which row of one is which row of the other cannot be established",
                 fixed = TRUE, info = criterion)
  }
  # DIC sums the terms and pairs none.
  expect_message(.su_compare(a = a, c = c3, criterion = "dic"),
                 "DIC sums over the terms", fixed = TRUE)
  # In the same order the fits are compared, as rows of one data set.
  same <- .su_fit(.su_data(covs = c("x2", "x3")), seed = 1)
  expect_no_message(.su_compare(a = a, same = same, criterion = "loo"),
                    message = "another order")
})

test_that("models that use other covariates still compare, each field where both hold it", {
  skip_if_not_installed("loo")
  a <- .su_fit(.su_data(covs = "x2"))
  b <- .su_fit(.su_data(), seed = 1)
  x1 <- .su_ipd()
  x1$x1[5] <- 0.11
  c1 <- .su_fit(.su_data(x1), seed = 2)
  for (criterion in c("dic", "loo")) {
    expect_no_error(.su_compare(a = a, b = b, criterion = criterion))
    # The first fit holds no x1, but the other two do and differ in it.
    expect_error(.su_compare(a = a, b = b, c = c1, criterion = criterion),
                 "b and c differ in the patients' covariate `x1`",
                 fixed = TRUE, info = criterion)
  }
})

test_that("the scoring table has one row per pointwise term in every family", {
  two <- function(data, ...) .two_treatment_capture_fit(data, list(...))$fit
  fits <- list(
    binomial = two(.capture_glm_data("binomial", 2L)$integrated),
    poisson = two(.capture_glm_data("poisson", 2L)$integrated),
    survival = two(.capture_survival_data("right")$integrated,
                   distribution = "weibull")
  )
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fits$several <- suppressWarnings(.several_fit(
    .sim_several("normal")$data, model = "spfa", center = FALSE
  ))
  for (nm in names(fits)) {
    u <- .scoring_units(fits[[nm]])
    expect_true(u$rows, info = nm)
    expect_identical(nrow(u$table), ncol(extract_log_lik(fits[[nm]])),
                     info = nm)
    expect_true(all(c(".study", ".trt") %in% names(u$table)), info = nm)
  }
  # The reconstructed survival rows carry their arm's study and summaries,
  # and the arm number they were stored under is left out.
  surv <- .scoring_units(fits$survival)$table
  expect_false("agd_arm" %in% names(surv))
  expect_false(anyNA(surv$`agd:x1_mean`[surv$.side == "agd"]))
})

test_that("tied survival rows aggregated or not pair with the patients in another order", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  d <- .capture_survival_data("right")
  tied <- .two_treatment_capture_fit(d$integrated,
                                     list(distribution = "weibull"))$fit
  moved <- d$integrated
  perm <- c(14:1)
  moved$ipd$data <- moved$ipd$data[perm, ]
  full <- .two_treatment_capture_fit(
    moved, list(distribution = "weibull", optimization = "none")
  )$fit
  n_agd <- sum(tied$stan_data$agd_count)
  terms <- .su_random_terms(14L + n_agd)
  map <- attr(tied$stan_data, "tieagg_map")
  # The tie-aggregated fit stores one term per retained row.
  first <- match(seq_len(max(map)), map)
  tied_terms <- cbind(terms[, 1:14], terms[, 14L + first])
  colnames(tied_terms) <- c(sprintf("log_lik_ipd[%d]", 1:14),
                            sprintf("log_lik_agd[%d]", seq_along(first)))
  tied$draws <- as.data.frame(tied_terms, optional = TRUE)
  tied$chain_ids <- rep(1:2, each = 100L)
  # Tied pseudo-individuals have one term; the plain fit holds it for each.
  full <- .su_terms(full, cbind(terms[, perm], terms[, 14L + first[map]]))
  expect_message(
    cmp <- .su_compare(tied = tied, full = full, criterion = "loo"),
    "full holds the terms of tied in another order", fixed = TRUE
  )
  expect_identical(unname(cmp[, "elpd_diff"]), c(0, 0))
})

test_that("fits of data of the second shape in another row order are paired", {
  skip_if_not_installed("loo")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .sim_several("normal", "treatment", per_trt = 3L)$data
  moved <- dat
  n_ipd <- nrow(dat$ipd$data)
  perm <- withr::with_seed(2026, sample.int(n_ipd))
  moved$ipd$data <- moved$ipd$data[perm, ]
  fit <- function(data, ...) {
    suppressWarnings(.several_fit(data, model = "spfa", center = FALSE, ...))
  }
  a <- fit(dat, intercepts = "treatment")
  b <- fit(moved, intercepts = "treatment")
  n_agd <- a$stan_data$n_agd_rows
  terms <- .su_random_terms(n_ipd + n_agd)
  a <- .su_terms(a, terms)
  b <- .su_terms(b, cbind(terms[, perm], terms[, n_ipd + seq_len(n_agd)]))
  for (unit in c("observation", "arm", "study")) {
    expect_message(
      cmp <- .su_compare(a = a, b = b, criterion = "waic", unit = unit),
      "b holds the terms of a in another order", fixed = TRUE
    )
    # A unit's terms are summed in the other fit's order, so to rounding.
    expect_equal(unname(cmp[, "se_diff"]), c(0, 0), tolerance = 1e-10,
                 info = unit)
  }
  # A patient recorded in another study is another observation.
  other <- a
  studies <- unique(other$data$ipd$data$.study)
  other$data$ipd$data$.study[1] <- setdiff(studies,
                                           other$data$ipd$data$.study[1])[[1]]
  expect_error(.su_compare(a = a, other = other),
               "differ in the study and treatment of each row", fixed = TRUE)
})

test_that("fits of two imputations of the same data are other data", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  mi <- suppressWarnings(.several_fit(.several_imputed(), model = "spfa",
                                      intercepts = "treatment"))
  n <- ncol(extract_log_lik(mi$fits[[1]]))
  one <- .su_terms(mi$fits[[1]], .su_random_terms(n))
  two <- .su_terms(mi$fits[[2]], .su_random_terms(n, seed = 1))
  expect_error(compare_models(mi, mi), "multiply imputed")
  expect_error(.su_compare(one = one, two = two),
               "differ in the patients' covariate `x1`", fixed = TRUE)
  expect_no_error(.su_compare(one = one, again = one))
})

test_that("fits that read the same data as other observations are refused", {
  skip_if_not_installed("loo")
  # The same 0 and 1 patients and aggregate row, read by a normal and by a
  # binomial likelihood: a density against a probability mass.
  ipd <- data.frame(trt = "Zeta", y = .su_ipd()$y, x1 = .su_ipd()$x1)
  agd <- data.frame(trt = "Alpha", x1_mean = 0.3, x1_sd = 0.9, n = 40L,
                    r = 15L, y = 0.375, se = sqrt(0.375 * 0.625 / 40))
  read_as <- function(family) {
    out <- if (family == "binomial") {
      list(outcome_n = "n", outcome_r = "r")
    } else {
      list(outcome_n = "n", outcome_mean = "y", outcome_se = "se")
    }
    agd_obj <- do.call(set_agd, c(list(agd, "trt", family = family,
                                       cov_means = "x1_mean",
                                       cov_sds = "x1_sd"), out))
    dat <- suppressWarnings(add_integration(
      combine_data(set_ipd(ipd, "trt", "y", "x1", family = family), agd_obj),
      n_int = 4L, verbose = FALSE,
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd)
    ))
    .su_fit(dat)
  }
  normal <- read_as("normal")
  binomial <- read_as("binomial")
  for (criterion in c("dic", "loo", "waic")) {
    expect_error(
      .su_compare(normal = normal, binomial = binomial,
                  criterion = criterion),
      paste0("normal, whose patients are read as a continuous outcome, with ",
             "binomial, whose patients are read as a binary outcome"),
      fixed = TRUE, info = criterion
    )
  }
})

test_that("each pair of observation kinds is refused, and likelihoods of one kind compare", {
  skip_if_not_installed("loo")
  two <- function(data, ...) {
    fit <- .two_treatment_capture_fit(data, list(...))$fit
    n <- ncol(extract_log_lik(fit))
    if (identical(fit$family, "survival")) {
      return(fit)
    }
    .su_terms(fit, .su_random_terms(n))
  }
  fits <- list(
    binomial = two(.capture_glm_data("binomial", 2L)$integrated),
    normal = two(.capture_glm_data("normal", 2L)$integrated),
    poisson = two(.capture_glm_data("poisson", 2L)$integrated),
    survival = two(.capture_survival_data("right")$integrated,
                   distribution = "weibull"),
    counts = two(.mixed_data("binomial", "poisson"))
  )
  pairs <- utils::combn(names(fits), 2L, simplify = FALSE)
  for (p in pairs) {
    expect_error(
      .assert_same_scoring_data(fits[p], p),
      "pointwise terms are densities of different observations",
      fixed = TRUE, info = paste(p, collapse = " against ")
    )
  }
  # The Poisson and the negative binomial of the same counts; a normal fit
  # under two links; the parametric and the spline survival models.
  nb <- two(.capture_glm_data("negbinomial", 2L)$integrated)
  expect_true(.assert_same_scoring_data(list(fits$poisson, nb), c("p", "nb")))
  log_link <- two(.capture_glm_data("normal", 2L)$integrated, link = "log")
  expect_true(.assert_same_scoring_data(list(fits$normal, log_link),
                                        c("identity", "log")))
  spline <- .two_treatment_capture_fit(
    .capture_survival_data("right")$integrated,
    list(distribution = "mspline")
  )$fit
  expect_true(.assert_same_scoring_data(list(fits$survival, spline),
                                        c("weibull", "mspline")))
})

test_that("an outcome input only one fit holds is a difference", {
  # Two fits that store no data rows, one read as means with standard
  # errors and one as counts of a sample size.
  mock <- function(fields) {
    out <- list(family = NULL, data = NULL,
                stan_data = c(list(n_ipd = 2L, n_agd_rows = 1L,
                                   y_ipd = c(0, 1)), fields))
    class(out) <- c("mlumr_fit", "list")
    out
  }
  means <- mock(list(y_agd = 0.4, se_agd = 0.08))
  counts <- mock(list(r_agd = 16L, n_agd = 40L))
  expect_error(
    .assert_same_scoring_data(list(means, counts), c("means", "counts")),
    "differ in `stan_data$y_agd`, `stan_data$se_agd`, `stan_data$r_agd`",
    fixed = TRUE
  )
})

test_that("a covariate whose name begins with a dot identifies its patients", {
  skip_if_not_installed("loo")
  # Patients equal in outcome and x2 differ only in `.age`, a legal name.
  ipd <- data.frame(trt = "Zeta", y = rep(c(1, 1, 0, 0), 3),
                    x2 = rep(c(0, 1, 0), each = 4), .age = seq(30, 74, by = 4),
                    check.names = FALSE)
  agd <- data.frame(trt = "Alpha", .age_mean = 50, .age_sd = 10,
                    x2_mean = 0.4, n = 40L, r = 15L, check.names = FALSE)
  fit_rows <- function(rows) {
    dat <- combine_data(
      set_ipd(ipd[rows, ], "trt", "y", c(".age", "x2")),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c(".age_mean", "x2_mean"), cov_sds = c(".age_sd", NA))
    )
    dat <- suppressWarnings(add_integration(
      dat, n_int = 4L, verbose = FALSE,
      .age = distr(stats::qnorm, mean = .age_mean, sd = .age_sd),
      x2 = distr(qbern, prob = x2_mean)
    ))
    .two_treatment_capture_fit(dat, list())$fit
  }
  perm <- 12:1
  terms <- .su_random_terms(13L)
  a <- .su_terms(fit_rows(1:12), terms)
  b <- .su_terms(fit_rows(perm), terms[, c(perm, 13L)])
  expect_true(".age" %in% names(a$data$ipd$data))
  expect_true("ipd:.age" %in% names(.scoring_units(a)$table))
  expect_message(cmp <- .su_compare(a = a, b = b, criterion = "loo"),
                 "b holds the terms of a in another order", fixed = TRUE)
  expect_identical(unname(cmp[, "se_diff"]), c(0, 0))
})

# Two aggregate rows of one arm with the same outcome and marginal
# summaries, given as strata over (male, age) with other joint profiles.
.su_strata_fit <- function(rows = 1:2) {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2),
                    y = stats::rbinom(80, 1, 0.4))
  agd <- data.frame(trt = "B", n = c(40, 40), r = c(12, 12), male_prop = 0.5,
                    age_mean = 0.125, age_sd = 0.1266)[rows, ]
  strata <- data.frame(row = match(c(1, 1, 2, 2), rows), male = c(0, 1, 0, 1),
                       age = c(0, 0.25, 0.25, 0), count = 20)
  src <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
  dat <- combine_data(set_ipd(ipd, "trt", "y", c("male", "age")),
                      suppressWarnings(set_strata(src, strata)))
  dat <- .strata_integrate(dat, n_int = 4L)
  .two_treatment_capture_fit(dat, list(agd_likelihood = "binomial_exact"))$fit
}

test_that("strata are identified by their whole profiles, not covariate by covariate", {
  # (0, 0), (1, 0.25) against (0, 0.25), (1, 0): the same margins.
  s <- data.frame(male = c(0, 1, 0, 1), age = c(0, 0.25, 0.25, 0),
                  .count = 20)
  one <- .strata_text(s[1:2, ], c("age", "male"))
  other <- .strata_text(s[3:4, ], c("age", "male"))
  expect_false(identical(one, other))
  # Projected onto one covariate, profiles that agree there are merged.
  expect_identical(.strata_text(s, "male"), "0:40;1:40")
  expect_identical(.strata_text(s[c(2, 1), ], c("age", "male")), one)
  fit <- .su_strata_fit()
  u <- .scoring_units(fit)$table
  agd <- u[u$.side == "agd", ]
  expect_false(identical(agd[1, "strata:age,male"], agd[2, "strata:age,male"]))
})

test_that("rows with other joint strata in another order are paired by their profiles", {
  skip_if_not_installed("loo")
  a_fit <- .su_strata_fit()
  n <- a_fit$stan_data$n_ipd
  terms <- .su_random_terms(n + 2L)
  a <- .su_terms(a_fit, terms)
  b <- .su_terms(.su_strata_fit(2:1), terms[, c(seq_len(n), n + 2L, n + 1L)])
  expect_message(cmp <- .su_compare(a = a, b = b, criterion = "loo"),
                 "b holds the terms of a in another order", fixed = TRUE)
  expect_identical(unname(cmp[, "se_diff"]), c(0, 0))
})

# Two rows of one arm with the same outcome, given as strata over the
# covariates `covs` (a subset of male and age), from the joint profiles
# `profiles` (columns row, male, age, count), in the row order `rows`.
.su_strata_subset_fit <- function(covs, profiles, summaries, rows = 1:2) {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    age = stats::rnorm(80, 0, 0.2),
                    y = stats::rbinom(80, 1, 0.4))
  s <- profiles[c("row", covs, "count")]
  s$row <- match(s$row, rows)
  s <- stats::aggregate(s["count"], s[c("row", covs)], sum)
  summaries <- summaries[rep_len(seq_len(nrow(summaries)), 2L), , drop = FALSE]
  agd <- cbind(data.frame(trt = "B", n = c(40, 40), r = c(12, 12)),
               summaries)[rows, ]
  src <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = unname(c(male = "male_prop",
                                      age = "age_mean")[covs]),
                 cov_sds = unname(c(male = NA, age = "age_sd")[covs]))
  dat <- combine_data(set_ipd(ipd, "trt", "y", covs),
                      suppressWarnings(set_strata(src, s)))
  dat <- suppressWarnings(add_integration(dat, n_int = 4L, verbose = FALSE))
  .two_treatment_capture_fit(dat, list(agd_likelihood = "binomial_exact"))$fit
}

# Terms for a fit of 80 patients and two rows, the rows in `rows` order.
.su_strata_terms <- function(fit, terms, rows = 1:2) {
  .su_terms(fit, terms[, c(seq_len(80L), 80L + rows)])
}

test_that("fits stratified on other covariates are paired by their shared profiles", {
  skip_if_not_installed("loo")
  # The same male and age summaries in both rows; their age profiles differ,
  # so only the strata projected onto age tell the rows apart.
  d <- sqrt(0.02)
  profiles <- data.frame(
    row = rep(1:2, each = 4), male = rep(c(0, 1), 4),
    age = c(0, 0.2, 0.2, 0.4, 0.2 - d, 0.2 - d, 0.2 + d, 0.2 + d),
    count = 10
  )
  summaries <- data.frame(male_prop = 0.5, age_mean = 0.2,
                          age_sd = sqrt(0.02 * 40 / 39))
  terms <- .su_random_terms(82L)
  age <- .su_strata_terms(.su_strata_subset_fit("age", profiles, summaries),
                          terms)
  both <- .su_strata_terms(
    .su_strata_subset_fit(c("male", "age"), profiles, summaries, 2:1),
    terms, 2:1
  )
  expect_message(cmp <- .su_compare(age = age, both = both, criterion = "loo"),
                 "both holds the terms of age in another order", fixed = TRUE)
  expect_identical(unname(cmp[, "se_diff"]), c(0, 0))
})

test_that("three stratified fits keep each fit's strata with its reordered rows", {
  skip_if_not_installed("loo")
  # Other male strata in the two rows; the second fit lists them reversed.
  profiles <- data.frame(row = c(1, 1, 2, 2), male = c(0, 1, 0, 1),
                         age = c(0, 0.25, 0.25, 0), count = c(10, 30, 30, 10))
  summaries <- data.frame(male_prop = c(0.75, 0.25), age_mean = 0.1875,
                          age_sd = 0.1096)
  terms <- .su_random_terms(82L)
  male <- .su_strata_terms(.su_strata_subset_fit("male", profiles, summaries),
                           terms)
  both <- .su_strata_terms(
    .su_strata_subset_fit(c("male", "age"), profiles, summaries, 2:1),
    terms, 2:1
  )
  again <- .su_strata_terms(.su_strata_subset_fit("male", profiles,
                                                  summaries), terms)
  # Each pair compares, and so do the three together.
  expect_no_error(.su_compare(m = male, b = both, criterion = "loo"))
  expect_no_error(.su_compare(b = both, a = again, criterion = "loo"))
  expect_message(cmp <- .su_compare(m = male, b = both, a = again,
                                    criterion = "loo"),
                 "b holds the terms of m in another order", fixed = TRUE)
  expect_identical(unname(cmp[, "se_diff"]), c(0, 0, 0))
  # The reordering keeps every per-term part with its row.
  u <- .scoring_units(both)
  moved <- .permute_scoring_unit(u, c(seq_len(80L), 82L, 81L))
  expect_identical(moved$strata$per_term, rev(u$strata$per_term))
  bad <- u
  bad$table <- bad$table[c(seq_len(80L), 82L, 81L), ]
  expect_error(.permute_scoring_unit(bad, NULL), "not in the order of their")
})

test_that("a stratifying covariate with a name another family reserves is kept", {
  # `.time` is reserved by the survival constructors only; binary data may
  # use it as a covariate and stratify on it.
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", male = stats::rbinom(80, 1, 0.5),
                    .time = stats::rnorm(80, 0, 0.2),
                    y = stats::rbinom(80, 1, 0.4), check.names = FALSE)
  agd <- data.frame(trt = "B", n = c(40, 40), r = c(12, 12), male_prop = 0.5,
                    .time_mean = 0.125, .time_sd = 0.1266, check.names = FALSE)
  profiles <- data.frame(row = c(1, 1, 2, 2), male = c(0, 1, 0, 1),
                         .time = c(0, 0.25, 0.25, 0), count = 20,
                         check.names = FALSE)
  build <- function(covs) {
    s <- stats::aggregate(profiles["count"], profiles[c("row", covs)], sum)
    src <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = unname(c(male = "male_prop",
                                        .time = ".time_mean")[covs]),
                   cov_sds = unname(c(male = NA, .time = ".time_sd")[covs]))
    dat <- combine_data(set_ipd(ipd, "trt", "y", covs),
                        suppressWarnings(set_strata(src, s)))
    dat <- suppressWarnings(add_integration(dat, n_int = 4L,
                                            verbose = FALSE))
    .two_treatment_capture_fit(dat,
                               list(agd_likelihood = "binomial_exact"))$fit
  }
  both <- .scoring_units(build(c("male", ".time")))
  expect_identical(both$strata$covs, c(".time", "male"))
  agd_rows <- both$table[both$table$.side == "agd", ]
  expect_false(identical(agd_rows[1, "strata:.time,male"],
                         agd_rows[2, "strata:.time,male"]))
  # The only stratifying covariate: the identity is still built.
  alone <- .scoring_units(build(".time"))
  expect_identical(alone$strata$covs, ".time")
  expect_true(all(c("ipd:.time", "agd:.time_mean", "strata:.time") %in%
                    names(alone$table)))
})

test_that("in every family a covariate named like another family's internal column is kept", {
  withr::local_seed(2026)
  n <- 12L
  # A non-survival family takes `.time`, which survival data reserve; survival
  # data take `.outcome`, which the other families reserve.
  build <- function(family) {
    nm <- if (family == "survival") ".outcome" else ".time"
    ipd <- data.frame(trt = "Zeta", v = round(stats::runif(n, -1, 1), 2),
                      time = round(stats::runif(n, 0.5, 4), 1),
                      status = rep(0:1, 6), E = 1.5,
                      y = switch(family, binomial = rep(0:1, 6),
                                 normal = round(stats::runif(n, 1, 3), 2),
                                 rep(0:3, 3)))
    names(ipd)[2] <- nm
    agd <- data.frame(trt = "Alpha", m = 0.1, s = 0.5, n = 40L, r = 15L,
                      y = 2.4, se = 0.2, E = 60)
    names(agd)[2:3] <- paste0(nm, c("_mean", "_sd"))
    cov <- list(cov_means = paste0(nm, "_mean"), cov_sds = paste0(nm, "_sd"))
    if (family == "survival") {
      pseudo <- data.frame(trt = "Alpha", time = round(stats::runif(16, 0.5, 4)),
                           status = rep(0:1, 8), m = 0.1, s = 0.5)
      names(pseudo)[4:5] <- names(agd)[2:3]
      ipd_obj <- set_ipd(ipd, "trt", covariates = nm, family = "survival",
                         time = "time", status = "status")
      agd_obj <- do.call(set_agd_surv, c(list(pseudo, "trt", time = "time",
                                              status = "status"), cov))
    } else {
      count <- family %in% c("poisson", "negbinomial")
      ipd_obj <- set_ipd(ipd, "trt", "y", nm, family = family,
                         exposure = if (count) "E")
      out <- switch(family,
                    binomial = list(outcome_n = "n", outcome_r = "r"),
                    normal = list(outcome_n = "n", outcome_mean = "y",
                                  outcome_se = "se"),
                    list(outcome_n = "n", outcome_r = "r", outcome_E = "E"))
      agd_obj <- do.call(set_agd, c(list(agd, "trt", family = family), cov,
                                    out))
    }
    dist <- eval(bquote(distr(stats::qnorm,
                              mean = .(as.name(paste0(nm, "_mean"))),
                              sd = .(as.name(paste0(nm, "_sd"))))))
    dat <- suppressWarnings(do.call(add_integration, c(
      list(combine_data(ipd_obj, agd_obj), n_int = 4L, verbose = FALSE),
      stats::setNames(list(dist), nm)
    )))
    fit <- .two_treatment_capture_fit(
      dat, if (family == "survival") list(distribution = "weibull") else list()
    )$fit
    list(fit = fit, name = nm)
  }
  for (family in c("binomial", "normal", "poisson", "negbinomial",
                   "survival")) {
    b <- build(family)
    cols <- names(.scoring_units(b$fit)$table)
    expect_true(all(c(paste0("ipd:", b$name), paste0("agd:", b$name, "_mean"),
                      paste0("agd:", b$name, "_sd")) %in% cols),
                info = family)
  }
})

test_that("subgroup rows are not matched with ordinary rows of equal counts", {
  skip_if_not_installed("loo")
  build <- function(subgroup, seed, covs = "x") {
    rows <- data.frame(trt = "B", n = c(50, 50), r = c(10, 30), x_mean = 0.5,
                       z_mean = 0.4, s = c("x == 0", "x == 1"))
    ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 20),
                              x = rep(c(0, 0, 1, 1), 10), z = rep(0:1, 20)),
                   "trt", "y", covs)
    agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = paste0(covs, "_mean"),
                   cov_types = rep("binary", length(covs)),
                   subgroup = if (subgroup) "s")
    dists <- list(x = distr(qbern, prob = x_mean),
                  z = distr(qbern, prob = z_mean))[covs]
    dat <- suppressWarnings(do.call(add_integration, c(
      list(combine_data(ipd, agd), n_int = 8, verbose = FALSE), dists
    )))
    fit <- .two_treatment_capture_fit(dat, list())$fit
    .su_terms(fit, .su_random_terms(42L, seed = seed))
  }
  sub <- build(TRUE, 1)
  plain <- build(FALSE, 2)
  for (criterion in c("loo", "dic")) {
    expect_error(.su_compare(a = sub, b = plain, criterion = criterion),
                 "the aggregate rows' subgroup condition on `x`", fixed = TRUE)
    expect_no_error(.su_compare(a = sub, b = build(TRUE, 2),
                                criterion = criterion))
  }
  # Only the covariates both fits hold are compared.
  expect_no_error(.su_compare(a = sub, b = build(TRUE, 2, c("x", "z")),
                              criterion = "loo"))
  expect_no_error(.su_compare(a = plain, b = build(FALSE, 2, "z"),
                              criterion = "loo"))
})

test_that("a joint cohort is the same in either order of the covariates", {
  skip_if_not_installed("loo")
  build <- function(covs, r = c(60, 20, 40, 30, 30)) {
    withr::local_seed(2026)
    n <- 100
    ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                      x1 = stats::rbinom(n, 1, 0.5),
                      x2 = stats::rbinom(n, 1, 0.4))
    rows <- data.frame(trt = "B", sub = c(NA, "x1 == 0", "x1 == 1",
                                          "x2 == 0", "x2 == 1"),
                       n = c(200, 100, 100, 120, 80), r = r,
                       x1_mean = c(0.5, NA, NA, NA, NA),
                       x2_mean = c(0.4, NA, NA, NA, NA))
    dat <- combine_data(
      set_ipd(ipd, "trt", "y", covs),
      set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = paste0(covs, "_mean"),
              cov_types = c("binary", "binary"), subgroup = "sub",
              subgroup_method = "joint")
    )
    cor <- matrix(c(1, 0.3, 0.3, 1), 2L)
    dat <- suppressWarnings(add_integration(
      dat, n_int = 16, verbose = FALSE, cor = cor, cor_adjust = "none",
      x1 = distr(qbern, prob = x1_mean), x2 = distr(qbern, prob = x2_mean)
    ))
    .scoring_units(.two_treatment_capture_fit(dat, list())$fit)
  }
  a <- build(c("x1", "x2"))
  b <- build(c("x2", "x1"))
  expect_false(identical(a$table[["ipd:x1"]], a$table[["ipd:x2"]]))
  expect_identical(.match_scoring_units(a, b), list(perm = NULL))
  # Other events in one table are another observation in either order.
  other <- build(c("x2", "x1"), r = c(60, 20, 40, 25, 35))
  expect_identical(.match_scoring_units(a, other)$why, "differ")
})

test_that("treatments are compared by label, not by the code of a factor", {
  skip_if_not_installed("loo")
  relevel <- function(fit, levels) {
    fit$data$ipd$data$.trt <- factor(fit$data$ipd$data$.trt, levels)
    fit$data$agd$data$.trt <- factor(fit$data$agd$data$.trt, levels)
    .scoring_units(fit)
  }
  fit <- .su_fit(.su_data())
  labels <- unique(c(fit$data$ipd$data$.trt, fit$data$agd$data$.trt))
  a <- .scoring_units(fit)
  b <- relevel(fit, labels)
  expect_null(.match_scoring_units(a, b)$why)
  expect_null(.match_scoring_units(b, relevel(fit, rev(labels)))$why)
  # The same codes of other labels are other treatments.
  named <- fit
  named$data$ipd$data$.trt <- paste0(named$data$ipd$data$.trt, "2")
  named$data$agd$data$.trt <- paste0(named$data$agd$data$.trt, "2")
  expect_identical(.match_scoring_units(
    b, relevel(named, paste0(labels, "2"))
  )$why, "differ")
})
