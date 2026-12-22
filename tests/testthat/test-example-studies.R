# The example datasets of several studies are read by the setup functions.

test_that("the psoriasis studies set up as binary and ordered data", {
  covs <- c("age", "bsa", "weight", "durnpso", "prevsys", "psa")
  means <- c("age_mean", "bsa_mean", "weight_mean", "durnpso_mean",
             "prevsys_prop", "psa_prop")
  sds <- c("age_sd", "bsa_sd", "weight_sd", "durnpso_sd", NA, NA)
  types <- rep(c("continuous", "binary"), c(4L, 2L))
  patients <- psoriasis_studies_ipd[!is.na(psoriasis_studies_ipd$weight), ]
  aggregate <- psoriasis_studies_agd
  # Shares are proportions, as the setup functions read them.
  expect_true(all(aggregate$prevsys_prop < 1 & aggregate$psa_prop < 1))
  expect_false("PBO" %in% c(patients$treatment, aggregate$treatment))

  dat <- suppressMessages(suppressWarnings(combine_data(
    set_ipd(patients, treatment = "treatment", outcome = "pasi75",
            covariates = covs, study = "study"),
    set_agd(aggregate, treatment = "treatment", outcome_n = "pasi75_n",
            outcome_r = "pasi75_r", cov_means = means, cov_sds = sds,
            cov_types = types, study = "study")
  )))
  dat <- suppressMessages(suppressWarnings(add_integration(
    dat, n_int = 16,
    age = distr(qgamma, mean = age_mean, sd = age_sd),
    bsa = distr(qgamma, mean = bsa_mean, sd = bsa_sd),
    weight = distr(qgamma, mean = weight_mean, sd = weight_sd),
    durnpso = distr(qgamma, mean = durnpso_mean, sd = durnpso_sd),
    prevsys = distr(qbern, prob = prevsys_mean),
    psa = distr(qbern, prob = psa_mean)
  )))
  expect_s3_class(dat, "mlumr_data")
  expect_setequal(dat$treatments$treatment,
                  c("ETN", "IXE_Q2W", "IXE_Q4W", "UST", "SEC_150", "SEC_300"))

  # The three responses are nested, so they give one ordered outcome.
  expect_true(all(patients$pasi75 >= patients$pasi90))
  expect_true(all(patients$pasi90 >= patients$pasi100))
  levels <- c("below 75", "75", "90", "100")
  patients$pasi <- levels[1 + patients$pasi75 + patients$pasi90 +
                            patients$pasi100]
  ordered <- suppressMessages(suppressWarnings(combine_data(
    set_ipd(patients, treatment = "treatment", outcome = "pasi",
            covariates = covs, study = "study", family = "ordered",
            categories = levels),
    set_agd(aggregate, treatment = "treatment", family = "ordered",
            outcome_r = c("pasi75_n", "pasi75_r", "pasi90_r", "pasi100_r"),
            categories = levels, ordered_counts = "inclusive",
            cov_means = means, cov_sds = sds, cov_types = types,
            study = "study")
  )))
  expect_s3_class(ordered, "mlumr_data")
})

test_that("the myeloma studies set up as survival data", {
  covs <- c("age", "iss_stage3", "response_cr_vgpr", "male")
  pseudo <- merge(ndmm_studies_agd, ndmm_studies_agd_covs,
                  by = c("study", "treatment"))
  expect_equal(nrow(pseudo), nrow(ndmm_studies_agd))
  dat <- suppressMessages(suppressWarnings(combine_data(
    set_ipd(ndmm_studies_ipd, treatment = "treatment", covariates = covs,
            family = "survival", time = "eventtime", status = "status",
            study = "study"),
    set_agd_surv(pseudo, treatment = "treatment", time = "eventtime",
                 status = "status", study = "study",
                 cov_means = c("age_mean", "iss_stage3_prop",
                               "response_cr_vgpr_prop", "male_prop"),
                 cov_sds = c("age_sd", NA, NA, NA),
                 cov_types = c("continuous", "binary", "binary", "binary"))
  )))
  dat <- suppressMessages(suppressWarnings(add_integration(
    dat, n_int = 16,
    age = distr(qgamma, mean = age_mean, sd = age_sd),
    iss_stage3 = distr(qbern, prob = iss_stage3_mean),
    response_cr_vgpr = distr(qbern, prob = response_cr_vgpr_mean),
    male = distr(qbern, prob = male_mean)
  )))
  expect_setequal(dat$treatments$treatment, c("Len", "Thal"))
})

test_that("the caries studies reproduce their reports and set up as counts", {
  arm <- interaction(caries_studies_ipd$study, caries_studies_ipd$treatment,
                     drop = TRUE)
  reported <- data.frame(
    n = c(950, 963, 379, 387, 362), mean = c(1.44, 1.22, 2.14, 2.16, 1.94),
    sd = c(2, 1.86, 2.55, 2.52, 2.47),
    age = c(9.36, 9.4, 9.02, 9, 9.02),
    baseline = c(3.85, 3.55, 3.36, 3.39, 3.47),
    baseline_sd = c(3.92, 3.74, 3.64, 3.99, 3.69),
    row.names = c("Fogels 1988.F1000", "Fogels 1988.F1450", "Reed 1973.F250",
                  "Reed 1973.F500", "Reed 1973.F1000")
  )[levels(arm), ]
  dmft <- split(caries_studies_ipd$dmft, arm)
  expect_equal(unname(lengths(dmft)), reported$n)
  expect_lt(max(abs(vapply(dmft, mean, 0) - reported$mean)), 0.0051)
  expect_lt(max(abs(vapply(dmft, sd, 0) - reported$sd)), 0.0051)

  age <- split(caries_studies_ipd$age, arm)
  baseline <- split(caries_studies_ipd$baseline, arm)
  expect_lt(max(abs(vapply(age, mean, 0) - reported$age)), 0.0051)
  expect_lt(max(abs(vapply(baseline, mean, 0) - reported$baseline)), 0.0051)
  expect_lt(max(abs(vapply(baseline, sd, 0) - reported$baseline_sd)), 0.0051)

  # Both covariates of the example are known for every arm.
  covariates <- c("age_mean", "age_sd", "baseline_mean", "baseline_sd")
  expect_false(anyNA(caries_studies_agd[covariates]))

  a <- caries_studies_agd
  expect_equal(a$r, round(a$dmft_mean * a$n))
  expect_false(any(c(a$study, caries_studies_ipd$study) == "Di Maggio 1980"))

  for (family in c("poisson", "negbinomial")) {
    dat <- suppressMessages(suppressWarnings(combine_data(
      set_ipd(caries_studies_ipd, treatment = "treatment", outcome = "dmft",
              covariates = c("age", "baseline"), family = family,
              exposure = "years", study = "study"),
      set_agd(a, treatment = "treatment", family = family, outcome_n = "n",
              outcome_r = "r", outcome_E = "E",
              cov_means = c("age_mean", "baseline_mean"),
              cov_sds = c("age_sd", "baseline_sd"), study = "study")
    )))
    dat <- suppressMessages(suppressWarnings(add_integration(
      dat, n_int = 16,
      age = distr(qnorm, mean = age_mean, sd = age_sd),
      baseline = distr(qgamma, mean = baseline_mean, sd = baseline_sd)
    )))
    expect_setequal(dat$treatments$treatment,
                    paste0("F", c(250, 500, 1000, 1450, 1700, 2400)))
  }
})

test_that("the back pain trials reproduce their reports and set up as means", {
  arm <- interaction(pain_studies_ipd$study, pain_studies_ipd$treatment,
                     drop = TRUE)
  reported <- data.frame(
    n = c(64, 127, 43, 51), women = c(42, 72, 21, 27),
    mean = c(56, 53, 38, 17), sd = c(22, 21, 19, 17),
    base = c(70, 71, 53, 49), base_sd = c(14, 15, 19, 20),
    row.names = c("Saper 2017.Education", "Saper 2017.Exercise",
                  "Vibe Fersum 2013.Manual", "Vibe Fersum 2013.Psychological")
  )[levels(arm), ]
  pain <- split(pain_studies_ipd$pain, arm)
  baseline <- split(pain_studies_ipd$baseline, arm)
  expect_equal(unname(lengths(pain)), reported$n)
  expect_equal(as.vector(tapply(pain_studies_ipd$female, arm, sum)),
               reported$women)
  expect_lt(max(abs(vapply(pain, mean, 0) - reported$mean)), 0.05)
  expect_lt(max(abs(vapply(pain, sd, 0) - reported$sd)), 0.05)
  expect_lt(max(abs(vapply(baseline, mean, 0) - reported$base)), 0.05)
  expect_lt(max(abs(vapply(baseline, sd, 0) - reported$base_sd)), 0.05)
  expect_true(all(pain_studies_ipd$pain >= 0 & pain_studies_ipd$pain <= 100))

  a <- pain_studies_agd
  expect_lt(max(abs(a$pain_se - a$pain_sd / sqrt(a$n))), 0.005)
  schulz <- a[a$study == "Schulz 2019" & a$treatment == "Manual", ]
  expect_equal(schulz$pain_mean + c(-1, 1) * qt(0.975, 79) * schulz$pain_se,
               c(24.3, 32.8), tolerance = 0.002)

  dat <- suppressMessages(suppressWarnings(combine_data(
    set_ipd(pain_studies_ipd, treatment = "treatment", outcome = "pain",
            covariates = c("baseline", "female"), family = "normal",
            study = "study"),
    set_agd(a, treatment = "treatment", family = "normal", outcome_n = "n",
            outcome_mean = "pain_mean", outcome_se = "pain_se",
            cov_means = c("baseline_mean", "female_mean"),
            cov_sds = c("baseline_sd", NA),
            cov_types = c("continuous", "binary"), study = "study")
  )))
  dat <- suppressMessages(suppressWarnings(add_integration(
    dat, n_int = 16,
    baseline = distr(qnorm, mean = baseline_mean, sd = baseline_sd),
    female = distr(qbern, prob = female_mean)
  )))
  expect_setequal(dat$treatments$treatment,
                  c("Exercise", "Education", "Manual", "Psychological",
                    "Multidisciplinary"))
})
