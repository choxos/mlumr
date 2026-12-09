# Patient-level and aggregate data of different families on one scale:
# binary outcomes by a follow-up time with event counts over person-time
# (log hazard), and negative binomial with Poisson counts (log rate).

test_that("set_ipd() and set_agd() take a follow-up time for binary data only", {
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  ipd <- set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu")
  expect_identical(ipd$data$.follow_up, f$ipd$fu)
  agd <- set_agd(f$agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x1_mean", cov_sds = "x1_sd", follow_up = "fu")
  expect_identical(agd$data$.follow_up, f$agd$fu)

  expect_error(set_ipd(f$ipd, "trt", "event", "x1", family = "poisson",
                       exposure = "pyears", follow_up = "fu"),
               "read for family = \"binomial\" only")
  expect_error(set_agd(f$agd, "trt", family = "poisson", outcome_r = "r",
                       outcome_E = "pyears", cov_means = "x1_mean",
                       follow_up = "fu"),
               "read for family = \"binomial\" only")
  expect_error(set_ipd(f$ipd, "trt", "event", "x1", follow_up = c("fu", "x1")),
               "one column name")
  for (bad in list(0, -1, Inf, "2")) {
    g <- f
    g$ipd$fu[3L] <- bad
    g$agd$fu <- bad
    expect_error(set_ipd(g$ipd, "trt", "event", "x1", follow_up = "fu"),
                 "`follow_up` must be positive finite")
    expect_error(set_agd(g$agd, "trt", outcome_n = "n", outcome_r = "r",
                         cov_means = "x1_mean", cov_sds = "x1_sd",
                         follow_up = "fu"),
                 "`follow_up` must be positive finite")
  }
  # A missing follow-up drops the patient, like any other missing input.
  g <- f
  g$ipd$fu[2L] <- NA
  expect_warning(ipd <- set_ipd(g$ipd, "trt", "event", "x1", follow_up = "fu"),
                 "1 rows with missing values")
  expect_identical(ipd$n, 19L)
  expect_error(set_ipd(f$ipd, "trt", "event", "x1", follow_up = "nope"),
               "Missing columns in data: nope")
  g <- f
  names(g$ipd)[names(g$ipd) == "fu"] <- ".follow_up"
  expect_error(set_ipd(g$ipd, "trt", "event", "x1", follow_up = ".follow_up"),
               "reserved internal columns: .follow_up")
})

test_that("combine_data() accepts the four pairs and refuses the others", {
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  pairs <- list(c("binomial", "poisson"), c("poisson", "binomial"),
                c("negbinomial", "poisson"), c("poisson", "negbinomial"))
  for (p in pairs) {
    src <- .mixed_sources(f, p[1L], p[2L])
    dat <- combine_data(src$ipd, src$agd)
    expect_identical(dat$family, p[1L])
    expect_identical(dat$agd$family, p[2L])
    expect_output(print(dat), sprintf("%s IPD, %s AgD", .family_label(p[1L]),
                                      .family_label(p[2L])), fixed = TRUE)
  }
  ipd <- set_ipd(f$ipd, "trt", "event", "x1")
  normal <- set_agd(data.frame(trt = "B", y = 1, se = 0.2, x1_mean = 0,
                               x1_sd = 1),
                    "trt", family = "normal", outcome_mean = "y",
                    outcome_se = "se", cov_means = "x1_mean", cov_sds = "x1_sd")
  expect_error(combine_data(ipd, normal),
               paste0("Family mismatch: IPD uses 'binomial' but AgD uses ",
                      "'normal'.*binomial / poisson, poisson / binomial, ",
                      "negbinomial / poisson, poisson / negbinomial"))
  nb <- set_agd(f$agd, "trt", family = "negbinomial", outcome_n = "n",
                outcome_r = "r", outcome_E = "pyears", cov_means = "x1_mean",
                cov_sds = "x1_sd")
  expect_error(combine_data(set_ipd(f$ipd, "trt", "event", "x1",
                                    follow_up = "fu"), nb),
               "Family mismatch: IPD uses 'binomial' but AgD uses 'negbinomial'")
})

test_that("a binary side needs a follow-up time exactly when counts are its pair", {
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  untimed_ipd <- set_ipd(f$ipd, "trt", "event", "x1")
  timed_ipd <- set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu")
  poisson_agd <- set_agd(f$agd, "trt", family = "poisson", outcome_r = "r",
                         outcome_E = "pyears", cov_means = "x1_mean",
                         cov_sds = "x1_sd")
  binomial_agd <- function(...) {
    set_agd(f$agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = "x1_mean", cov_sds = "x1_sd", ...)
  }
  poisson_ipd <- set_ipd(f$ipd, "trt", "event", "x1", family = "poisson",
                         exposure = "pyears")
  expect_error(combine_data(untimed_ipd, poisson_agd),
               "need `follow_up`.*IPD has none")
  expect_error(combine_data(poisson_ipd, binomial_agd()),
               "need `follow_up`.*AgD has none")
  expect_error(combine_data(timed_ipd, binomial_agd()),
               "`follow_up` \\(in IPD\\) is read only when binary data")
  expect_error(combine_data(untimed_ipd, binomial_agd(follow_up = "fu")),
               "`follow_up` \\(in AgD\\) is read only when binary data")

  # The same rules over several sources.
  g <- f
  g$ipd$trt <- "C"
  g$ipd$study <- "S2"
  other_ipd <- set_ipd(g$ipd, "trt", "event", "x1", study = "study",
                       family = "poisson", exposure = "pyears")
  expect_error(combine_data(list(timed_ipd, other_ipd), poisson_agd),
               "Sources differ in outcome family: ipd\\[\\[1\\]\\] 'binomial', ipd\\[\\[2\\]\\] 'poisson'")
  timed_c <- set_ipd(g$ipd, "trt", "event", "x1", study = "study",
                     follow_up = "fu")
  untimed_c <- set_ipd(g$ipd, "trt", "event", "x1", study = "study")
  net <- combine_data(list(timed_ipd, timed_c), poisson_agd)
  expect_identical(c(net$family, net$agd$family), c("binomial", "poisson"))
  expect_identical(nrow(net$treatments), 3L)
  expect_error(combine_data(list(timed_ipd, untimed_c), poisson_agd),
               "need `follow_up`.*ipd\\[\\[2\\]\\] has none")
  expect_error(combine_data(list(timed_ipd, timed_c)),
               "`follow_up` \\(in ipd\\[\\[1\\]\\], ipd\\[\\[2\\]\\]\\) is read only")
})

test_that("imputed patient-level data carry the follow-up time", {
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  imps <- lapply(1:2, function(k) {
    d <- f$ipd
    d$x1 <- d$x1 + k / 10
    d
  })
  ipd <- set_ipd(imputations(imps), "trt", "event", "x1", follow_up = "fu")
  expect_identical(ipd$imputations[[2L]]$data$.follow_up, f$ipd$fu)
  agd <- set_agd(f$agd, "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "pyears", cov_means = "x1_mean", cov_sds = "x1_sd")
  dat <- combine_data(ipd, agd)
  expect_s3_class(dat, "mlumr_mi_data")
  expect_identical(dat$imputations[[1L]]$agd$family, "poisson")
  imps[[2L]]$fu[1L] <- 3
  expect_error(set_ipd(imputations(imps), "trt", "event", "x1",
                       follow_up = "fu"),
               "Column 'fu' differs between imputation 1 and imputation 2")
})
