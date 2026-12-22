# Data with several treatments, studies and sources: the treatments, studies
# and arms tables that combine_data() builds, the checks it makes at the door,
# and the refusal of every function that does not take such data yet.

.tables_ipd_frame <- function(trt, study = NULL, n = 6) {
  out <- data.frame(
    trt = trt,
    y = rep(c(0, 1, 1, 0, 1, 0), length.out = n),
    x = rep(c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), length.out = n),
    stringsAsFactors = FALSE
  )
  if (!is.null(study)) out$study <- study
  out
}

.tables_agd_frame <- function(trt, study = NULL, n = 100, r = 40) {
  out <- data.frame(trt = trt, n = n, r = r, x_mean = 0.2, x_sd = 1,
                    stringsAsFactors = FALSE)
  if (!is.null(study)) out$study <- study
  out
}

.tables_ipd <- function(trt, study = NULL, n = 6) {
  set_ipd(.tables_ipd_frame(trt, study, n), "trt", "y", "x",
          study = if (is.null(study)) NULL else "study")
}

.tables_agd <- function(trt, study = NULL, n = 100, r = 40) {
  set_agd(.tables_agd_frame(trt, study, n, r), "trt", outcome_n = "n",
          outcome_r = "r", cov_means = "x_mean", cov_sds = "x_sd",
          study = if (is.null(study)) NULL else "study")
}

# Three treatments: two patient-level studies and two aggregate studies. The
# labels are in reverse alphabetical order so that any sorting shows.
.tables_three_treatments <- function() {
  combine_data(
    ipd = list(.tables_ipd("Zeta", "S4", n = 6),
               .tables_ipd("Alpha", "S3", n = 4)),
    agd = list(.tables_agd("Mid", "S2", n = 100),
               .tables_agd("Alpha", "S1", n = 80))
  )
}

.tables_survival_network <- function() {
  ipd_df <- data.frame(trt = "Zeta", time = c(2, 3, 5, 7, 8, 11),
                       status = c(1, 0, 1, 1, 0, 1),
                       x = c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), study = "S9")
  agd_df <- data.frame(trt = c("Mid", "Mid", "Alpha", "Alpha"),
                       time = c(3, 6, 4, 9), status = c(1, 0, 1, 1),
                       x_mean = c(0.2, 0.2, 0.1, 0.1), x_sd = 1,
                       study = c("S2", "S2", "S1", "S1"))
  combine_data(
    set_ipd(ipd_df, "trt", covariates = "x", family = "survival",
            time = "time", status = "status", study = "study"),
    set_agd_surv(agd_df, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  )
}

test_that("one source each with distinct treatments keeps the classic object", {
  dat <- combine_data(.tables_ipd("A"), .tables_agd("B"))
  expect_named(dat, c("ipd", "agd", "family", "covariates", "n_covariates",
                      "treatments", "index_treatment", "comparator_treatment",
                      "has_integration"))
  expect_identical(dat$treatments, c("A", "B"))
})

test_that("three treatments in four studies give the three tables", {
  dat <- .tables_three_treatments()
  expect_s3_class(dat, "mlumr_data")

  expect_identical(dat$treatments, data.frame(
    trt = 1:3,
    treatment = c("Zeta", "Alpha", "Mid"),
    n_studies = c(1L, 2L, 1L),
    n_arms = c(1L, 2L, 1L),
    n = c(6, 84, 100),
    stringsAsFactors = FALSE
  ))
  expect_identical(dat$studies, data.frame(
    study = c("S4", "S3", "S2", "S1"),
    type = c("ipd", "ipd", "agd", "agd"),
    source = c(1L, 2L, 1L, 2L),
    n_arms = c(1L, 1L, 1L, 1L),
    n = c(6, 4, 100, 80),
    stringsAsFactors = FALSE
  ))
  expect_identical(dat$arms, data.frame(
    arm = 1:4,
    study = c("S4", "S3", "S2", "S1"),
    treatment = c("Zeta", "Alpha", "Mid", "Alpha"),
    trt = c(1L, 2L, 3L, 2L),
    type = c("ipd", "ipd", "agd", "agd"),
    source = c(1L, 2L, 1L, 2L),
    n = c(6, 4, 100, 80),
    n_rows = c(6L, 4L, 1L, 1L),
    stringsAsFactors = FALSE
  ))
})

test_that("the stacked data carry the arm, the source and the table", {
  dat <- .tables_three_treatments()
  expect_identical(dat$ipd$data$.arm, rep(1:2, c(6, 4)))
  expect_identical(dat$ipd$data$.source, rep(1:2, c(6, 4)))
  expect_identical(dat$ipd$data$.trt, rep(c("Zeta", "Alpha"), c(6, 4)))
  expect_identical(dat$ipd$n, 10L)
  expect_identical(dat$ipd$treatment, c("Zeta", "Alpha"))
  expect_identical(dat$agd$data$.arm, 3:4)
  expect_identical(dat$agd$data$.source, 1:2)
  expect_identical(dat$agd$data$.table, c(1L, 1L))
  expect_identical(dat$agd$data$.study, c("S2", "S1"))
  expect_identical(dat$agd$treatment, c("Mid", "Alpha"))
  expect_identical(dat$family, "binomial")
  expect_identical(dat$covariates, "x")
  expect_false(dat$has_integration)
})

test_that("aggregate sources of every other family stack", {
  normal <- function(trt, study, n = NULL) {
    df <- data.frame(trt = trt, study = study, m = 1.5, se = 0.2,
                     x_mean = 0.2, x_sd = 1)
    if (!is.null(n)) df$n <- n
    set_agd(df, "trt", family = "normal", outcome_mean = "m",
            outcome_se = "se", outcome_n = if (is.null(n)) NULL else "n",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  }
  dat <- combine_data(agd = list(normal("B", "S1", n = 50), normal("C", "S2")))
  expect_identical(dat$arms$n, c(50, NA))
  expect_identical(dat$agd$data$.n, c(50, NA))
  expect_identical(dat$agd$data$.y, c(1.5, 1.5))

  count <- function(family, trt, study) {
    df <- data.frame(trt = trt, study = study, n = 40, r = 12, E = 30,
                     x_mean = 0.2, x_sd = 1)
    set_agd(df, "trt", family = family, outcome_r = "r", outcome_E = "E",
            outcome_n = if (family == "negbinomial") "n" else NULL,
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  }
  dat <- combine_data(agd = list(count("poisson", "B", "S1"),
                                 count("poisson", "C", "S2")))
  expect_identical(dat$arms$n, c(NA_real_, NA_real_))
  expect_identical(dat$agd$data$.E, c(30, 30))
  dat <- combine_data(agd = list(count("negbinomial", "B", "S1"),
                                 count("negbinomial", "C", "S2")))
  expect_identical(dat$arms$n, c(40, 40))
  expect_identical(dat$family, "negbinomial")

  ipd_normal <- function(trt, study, y) {
    set_ipd(data.frame(trt = trt, study = study, y = y, x = c(0.1, 0.4, -0.3)),
            "trt", "y", "x", family = "normal", study = "study")
  }
  dat <- combine_data(list(ipd_normal("B", "S1", c(1, 2, 3)),
                           ipd_normal("C", "S2", c(4, 5, 6))))
  expect_identical(dat$ipd$mean_outcome, 3.5)
  expect_identical(dat$ipd$data$.outcome, as.numeric(1:6))
})

test_that("one data frame with several treatments needs a study column", {
  df <- .tables_ipd_frame(c("B", "B", "B", "A", "A", "A"),
                          c("T2", "T2", "T2", "T1", "T1", "T1"))
  ipd <- set_ipd(df, "trt", "y", "x", study = "study")
  expect_identical(ipd$treatment, c("B", "A"))
  dat <- combine_data(ipd, .tables_agd("C", "T3"))
  expect_identical(dat$treatments$treatment, c("B", "A", "C"))
  expect_identical(dat$arms$study, c("T2", "T1", "T3"))
  expect_identical(dat$arms$n_rows, c(3L, 3L, 1L))

  df$study <- NULL
  expect_error(set_ipd(df, "trt", "y", "x"), "`study`")
  expect_error(
    set_agd(.tables_agd_frame(c("A", "B")), "trt", outcome_n = "n",
            outcome_r = "r", cov_means = "x_mean", cov_sds = "x_sd"),
    "`study`"
  )
})

test_that("one treatment with studies of both kinds is the second shape", {
  dat <- combine_data(.tables_ipd("A", "S1"), .tables_agd("A", "S2"))
  expect_identical(dat$treatments$treatment, "A")
  expect_identical(dat$treatments$n_studies, 2L)
  expect_identical(dat$arms$type, c("ipd", "agd"))
})

test_that("aggregate data alone are allowed", {
  dat <- combine_data(agd = list(.tables_agd("B", "S2"),
                                 .tables_agd("A", "S1")))
  expect_null(dat$ipd)
  expect_identical(dat$treatments$treatment, c("B", "A"))
  expect_identical(dat$arms$type, c("agd", "agd"))
  expect_identical(dat$covariates, "x")
})

test_that("a factor level that no row has is not a treatment", {
  # Labels are stored as character, so only the rows name treatments.
  df <- .tables_agd_frame("B", "S2")
  df$trt <- factor(df$trt, levels = c("B", "Unused"))
  agd <- set_agd(df, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- combine_data(list(.tables_ipd("A", "S1"), .tables_ipd("C", "S3")),
                      agd)
  expect_identical(dat$treatments$treatment, c("A", "C", "B"))
})

test_that("a study label used by two sources is refused", {
  expect_error(
    combine_data(list(.tables_ipd("A", "S1"), .tables_ipd("B", "S1")),
                 .tables_agd("C", "S2")),
    "S1.*more than one source"
  )
  # Without `study` every source gets the same default label.
  expect_error(
    combine_data(list(.tables_ipd("A"), .tables_ipd("B")), .tables_agd("C")),
    "IPD_Study.*`study`"
  )
})

test_that("covariates that differ between sources are refused", {
  other <- set_agd(data.frame(trt = "C", study = "S3", n = 50, r = 10,
                              z_mean = 0.4, z_sd = 1),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = "z_mean", cov_sds = "z_sd", study = "study")
  expect_error(
    combine_data(.tables_ipd("A", "S1"), list(.tables_agd("B", "S2"), other)),
    "agd\\[\\[2\\]\\].*covariates"
  )
  binary <- set_agd(data.frame(trt = "C", study = "S3", n = 50, r = 10,
                               x_mean = 0.4),
                    "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = "x_mean", study = "study")
  expect_error(
    combine_data(.tables_ipd("A", "S1"), list(.tables_agd("B", "S2"), binary)),
    "x.*binary.*continuous|x.*continuous.*binary"
  )
})

test_that("families that differ between sources are refused", {
  normal <- set_agd(data.frame(trt = "C", study = "S3", m = 1, se = 0.2,
                               x_mean = 0.4, x_sd = 1),
                    "trt", family = "normal", outcome_mean = "m",
                    outcome_se = "se", cov_means = "x_mean",
                    cov_sds = "x_sd", study = "study")
  expect_error(
    combine_data(.tables_ipd("A", "S1"), list(.tables_agd("B", "S2"), normal)),
    "agd\\[\\[2\\]\\].*normal"
  )
})

test_that("a study with two arms enters as single-arm evidence, said once", {
  df <- .tables_ipd_frame(c("A", "A", "A", "B", "B", "B"), "R1")
  df2 <- .tables_ipd_frame(c("C", "C", "C", "D", "D", "D"), "R2")
  seen <- new.env()
  seen$msgs <- character(0)
  dat <- withCallingHandlers(
    combine_data(list(set_ipd(df, "trt", "y", "x", study = "study"),
                      set_ipd(df2, "trt", "y", "x", study = "study")),
                 .tables_agd("E", "S3")),
    message = function(m) {
      seen$msgs <- c(seen$msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_length(seen$msgs, 1L)
  expect_match(seen$msgs, "R1, R2")
  expect_match(seen$msgs, "multilevel network meta-regression")
  expect_match(seen$msgs, "ML-NMR-B")
  expect_identical(dat$studies$n_arms, c(2L, 2L, 1L))
})

test_that("reconstructed survival data take several arms", {
  agd_df <- data.frame(trt = c("B", "B", "C", "C"), time = c(3, 6, 4, 9),
                       status = c(1, 0, 1, 1), x_mean = c(0.2, 0.2, 0.1, 0.1),
                       x_sd = 1, study = c("S2", "S2", "S1", "S1"))
  agd <- set_agd_surv(agd_df, "trt", time = "time", status = "status",
                      cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  expect_identical(agd$n_arms, 2L)
  expect_identical(agd$treatment, c("B", "C"))

  agd_df$arm <- "same"
  expect_error(
    set_agd_surv(agd_df, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study",
                 arm = "arm"),
    "spans more than one"
  )
  agd_df$arm <- c("a1", "a1", "a2", "a2")
  agd_df$trt <- "B"
  agd_df$study <- "S1"
  expect_error(
    set_agd_surv(agd_df, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study",
                 arm = "arm"),
    "a1.*a2.*same treatment in the same study"
  )

  dat <- .tables_survival_network()
  expect_identical(dat$treatments$treatment, c("Zeta", "Mid", "Alpha"))
  expect_identical(dat$arms$n, c(6, 2, 2))
  expect_identical(dat$agd$pseudo_ipd$.arm, c(2L, 2L, 3L, 3L))
  expect_identical(dat$agd$data$.arm, 2:3)
})

test_that("print() and summary() show the second shape", {
  dat <- .tables_three_treatments()
  out <- capture.output(print(dat))
  expect_true(any(grepl("3 treatments, 4 studies, 4 arms", out)))
  expect_true(any(grepl("Zeta", out)) && any(grepl("Mid", out)))
  expect_true(any(grepl("S1", out)))

  s <- summary(dat)
  expect_s3_class(s, "summary.mlumr_data")
  expect_identical(s$arms, dat$arms)
  out <- capture.output(print(s))
  expect_true(any(grepl("Studies", out)) && any(grepl("Arms", out)))

  classic <- summary(combine_data(.tables_ipd("A"), .tables_agd("B")))
  expect_identical(classic$treatments$treatment, c("A", "B"))
  expect_identical(classic$arms$n, c(6, 100))
})

# Every function that cannot take the second shape yet refuses it by name.
.expect_shape_refusal <- function(expr, what) {
  expect_error(
    expr,
    paste0("^", what, "\\(\\) does not yet support data with more than two ",
           "treatments or more than two sources")
  )
}

test_that("mlumr() takes the second shape with two or more treatments", {
  # Past the shape check, the data still need integration points.
  expect_error(mlumr(.tables_three_treatments(), model = "spfa"),
               "^Integration points not found")
})

test_that("data with patient-level data alone are refused, saying why", {
  i <- seq_len(30)
  ipd <- function(trt, st) {
    set_ipd(data.frame(trt = trt, st = st, y = sin(i), x = cos(i)), "trt",
            "y", "x", family = "normal", study = "st")
  }
  dat <- combine_data(list(ipd("A", "S1"), ipd("B", "S2")))
  msg <- tryCatch(mlumr(dat, model = "spfa", seed = 2026, verbose = FALSE),
                  error = conditionMessage)
  expect_match(msg, paste0("^mlumr\\(\\) does not fit data in which every ",
                           "study has patient-level data"))
  expect_match(msg, "no aggregate rows", fixed = TRUE)
  expect_match(msg, "fitted to the stacked patients", fixed = TRUE)
  # It no longer sends the user to add_integration(), which refuses them.
  expect_false(grepl("add_integration", msg, fixed = TRUE))
  expect_error(add_integration(dat, n_int = 32, verbose = FALSE),
               "every study here has patient-level data", fixed = TRUE)
  out <- capture.output(print(dat))
  expect_false(any(grepl("use add_integration()", out, fixed = TRUE)))
  expect_true(any(grepl("both patient-level and aggregate data", out,
                        fixed = TRUE)))
  # The checks that need no aggregate rows take them.
  expect_no_error(capture.output(check_identification(dat, model = "spfa")))
})

test_that("naive() and stc() take survival data of the second shape", {
  # Their numbers are in test-survival-several-benchmarks.R.
  expect_s3_class(naive(.tables_survival_network()), "mlumr_naive_network")
  expect_error(stc(.tables_survival_network()),
               "Survival STC requires comparator-population integration points",
               fixed = TRUE)
})

test_that("add_integration() takes the second shape", {
  # The one consumer open to such data: one set of points per aggregate study
  # (test-integration-network.R).
  dat <- suppressWarnings(
    add_integration(.tables_three_treatments(), x = distr(qnorm, 0.2, 1),
                    verbose = FALSE)
  )
  expect_true(dat$has_integration)
  expect_named(dat$integration_specs$studies, c("S2", "S1"))
})

test_that("check_integration() and unnest_integration() take the second shape", {
  # Past the shape check, the data still need their integration points.
  expect_error(check_integration(.tables_three_treatments()),
               "^No integration points found")
  expect_error(unnest_integration(.tables_three_treatments()),
               "^No integration points found")
})

test_that("check_identification() takes the second shape, survival included", {
  # Past the shape check, the data still need the slope rule.
  expect_error(check_identification(.tables_three_treatments()),
               "^Data with more than two treatments or more than two sources need `model`")
  # Survival data of the second shape pass the shape check too.
  expect_error(check_identification(.tables_survival_network()),
               "^Data with more than two treatments or more than two sources need `model`")
  # The refusal names the functions that take such data, and their families
  # (the guard itself, as no exported function refuses these data now).
  expect_error(.require_classic_shape(.tables_three_treatments(),
                                      "a_function_not_taking_it"),
               paste("mlumr() takes those with two or more treatments and",
                     "both patient-level and aggregate data, in the",
                     "binomial, normal, poisson, negbinomial, survival and",
                     "ordered families; check_identification() those with two",
                     "or more treatments and patient-level data, and naive()",
                     "and",
                     "stc() those with two or more treatments, in the",
                     "binomial, normal, poisson, negbinomial, survival and",
                     "ordered families."),
               fixed = TRUE)
})

test_that("geom_km() takes the second shape", {
  # It refused such data; now one curve per study arm.
  layers <- geom_km(.tables_survival_network())
  expect_true(all(vapply(layers[1:2], inherits, logical(1), "LayerInstance")))
  expect_setequal(unique(layers[[1]]$data$study), c("S9", "S2", "S1"))
})

test_that("make_knots() takes the second shape", {
  # It refused such data; now one set of knots per study.
  knots <- make_knots(.tables_survival_network(), n_knots = 0)
  expect_named(knots, c("S9", "S2", "S1"), ignore.order = TRUE)
})

test_that("the refusal describes data with two treatments in two sources", {
  # Two patient-level sources, two treatments: the message must still be true.
  dat <- combine_data(list(.tables_ipd("A", "S1"), .tables_ipd("B", "S2")))
  # The guard itself, under a name no function's scope can change.
  expect_error(
    .require_classic_shape(dat, "a_function_not_taking_it"),
    paste0("^a_function_not_taking_it\\(\\) does not yet support.*any ",
           "layout other than one patient-level source.*treatments: 2; ",
           "sources: 2; studies: 2; arms: 2")
  )
})

test_that("labels that would give two contrasts one name are refused", {
  # Treatments A, "B vs C", "A vs B" and C: the contrasts of A with "B vs C"
  # and of "A vs B" with C would both be named "A vs B vs C".
  expect_error(
    combine_data(list(.tables_ipd("A", "S1"), .tables_ipd("A vs B", "S2")),
                 list(.tables_agd("B vs C", "S3"), .tables_agd("C", "S4"))),
    "`A vs B`, `B vs C`", fixed = TRUE
  )
  # Treatments "A vs", B, A and "vs B": the contrasts of "A vs" with "vs B"
  # and of A with "vs B" would both be named "A vs vs B".
  expect_error(
    combine_data(list(.tables_ipd("A vs", "S1"), .tables_ipd("B", "S2")),
                 list(.tables_agd("A", "S3"), .tables_agd("vs B", "S4"))),
    "`A vs`, `vs B`", fixed = TRUE
  )
  # A study label gives the arm labels of unpooled contrasts.
  expect_error(
    combine_data(list(.tables_ipd("A", "Smith vs Jones"),
                      .tables_ipd("C", "S3")), .tables_agd("B", "S2")),
    "`Smith vs Jones (A)`", fixed = TRUE
  )
  expect_error(
    combine_data(list(.tables_ipd("A", "S1 vs"), .tables_ipd("C", "S3")),
                 .tables_agd("B", "S2")),
    "`S1 vs (A)`", fixed = TRUE
  )
  # Two arms whose labels read alike: study "S1 (A)" of treatment B, and
  # study S1 of treatment "A) (B".
  expect_error(
    combine_data(list(.tables_ipd("B", "S1 (A)"), .tables_ipd("C", "S3")),
                 .tables_agd("A) (B", "S1")),
    "`S1 (A) (B)`", fixed = TRUE
  )
  # Labels with "vs" inside a word, or without the spaces, are kept.
  expect_no_error(combine_data(
    list(.tables_ipd("A", "Vsevolod"), .tables_ipd("C", "S3")),
    .tables_agd("Bvs", "S2 vs3")
  ))
  # Two-treatment data name their one contrast from the two labels and are
  # left alone.
  expect_no_error(combine_data(.tables_ipd("A vs B"), .tables_agd("C")))
})
