# A shared M-spline baseline carries one weight simplex and one intercept per
# study. Pooled column support does not tie the two studies together, and if it
# does not, the weights and the intercepts trade off exactly.

.degree0_spec <- function() {
  .build_mspline_basis(list(internal = 1, boundary = c(0, 3)), 0L)
}

# Index seen on [0, 1]; comparator seen on [2, 3] entering at 2. Disjoint
# columns of the degree-0 basis, and every column live in the pooled risk set.
.disjoint_studies <- function() {
  list(
    index = list(observed_max = 1, entry = c(0, 0, 0),
                 exit = c(0.4, 0.7, 1), event = c(0.4, 0.7)),
    comparator = list(observed_max = 3, entry = c(2, 2, 2),
                      exit = c(2.4, 2.8, 3), event = c(2.4, 2.8))
  )
}

test_that("pooled support alone accepts that ridge, which is why it is not enough", {
  spec <- .degree0_spec()
  studies <- .disjoint_studies()
  # Every column is live for SOMEBODY, so the support check has no complaint.
  expect_silent(
    .assert_basis_support(
      spec, observed_max = 3,
      label = "shared",
      entry = c(studies$index$entry, studies$comparator$entry),
      exit = c(studies$index$exit, studies$comparator$exit),
      event = c(studies$index$event, studies$comparator$event)
    )
  )
  # Per study, though, they touch disjoint columns.
  expect_equal(
    .live_basis_columns(spec, 1, studies$index$entry, studies$index$exit,
                        studies$index$event),
    c(TRUE, FALSE)
  )
  expect_equal(
    .live_basis_columns(spec, 3, studies$comparator$entry,
                        studies$comparator$exit, studies$comparator$event),
    c(FALSE, TRUE)
  )
})

test_that("a shared baseline over disjoint columns is refused", {
  spec <- .degree0_spec()
  expect_error(
    .assert_shared_basis_identified(spec, .disjoint_studies()),
    "unidentified"
  )
  expect_error(
    .assert_shared_basis_identified(spec, .disjoint_studies()),
    "disjoint sets of spline columns"
  )
})

test_that("studies that share a column are not refused", {
  spec <- .degree0_spec()
  studies <- .disjoint_studies()
  # Same comparator, entering early enough to be observed on both columns.
  studies$comparator <- list(observed_max = 3, entry = c(0.5, 0.5, 0.5),
                             exit = c(1.5, 2.5, 3), event = c(1.5, 2.5))
  expect_true(.assert_shared_basis_identified(spec, studies))
})

test_that("connectivity is judged transitively, not pairwise", {
  spec <- .build_mspline_basis(list(internal = c(1, 2), boundary = c(0, 3)), 0L)
  expect_equal(spec$n_scoef, 3L)
  # A on column 1, B on columns 1 and 3, C on column 3: A and C share nothing,
  # but B ties all three together, so this is one component.
  studies <- list(
    a = list(observed_max = 1, entry = 0, exit = 0.9, event = 0.9),
    b = list(observed_max = 3, entry = 0, exit = 3, event = c(0.5, 2.5)),
    c = list(observed_max = 3, entry = 2, exit = 2.9, event = 2.9)
  )
  expect_true(.assert_shared_basis_identified(spec, studies))
})

test_that("mlumr() refuses the shared baseline before it fits anything", {
  # The guard is wired into the shared-baseline branch, so this has to go
  # through the public entry point: a unit test of the helper would still pass
  # if nothing called it. Nothing is compiled or sampled here, because the
  # refusal happens while the basis is being built.
  set.seed(2026)
  n <- 30
  ipd <- data.frame(trt = "A", time = runif(n, 0.2, 1), status = 1L,
                    age = rnorm(n))
  ipd_obj <- set_ipd(ipd, "trt", covariates = "age", family = "survival",
                     time = "time", status = "status")
  # Comparator observed only on [2, 3], entering at 2.
  agd <- data.frame(trt = "B", time = runif(n, 2.2, 3), status = 1L,
                    entry = 2, age_mean = 0.1, age_sd = 1)
  agd_obj <- set_agd_surv(agd, "trt", time = "time", status = "status",
                          entry_time = "entry",
                          cov_means = "age_mean", cov_sds = "age_sd",
                          cov_types = "continuous")
  combined <- combine_data(ipd_obj, agd_obj)
  dat <- suppressWarnings(
    add_integration(combined, n_int = 8, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd))
  )

  expect_error(
    mlumr(dat, distribution = "pexp", aux_by = "none",
          knots = list(internal = 1, boundary = c(0, 3)),
          chains = 1, iter = 200, warmup = 100, seed = 2026, refresh = 0),
    "shared baseline is unidentified"
  )
})

test_that("each group with coefficients of its own must determine them", {
  spec <- .degree0_spec()
  rows <- function(from, to) {
    data.frame(.time = seq(from + 0.1, to, length.out = 4L), .status = 1,
               .delay_time = from)
  }
  # Knots at 1 of [0, 3]: a group seen before 1 alone, and a group whose two
  # intercepts are seen before and after it.
  expect_warning(
    .warn_group_baselines(list(spec, spec),
                          list(list(a = rows(0, 3)), list(b = rows(0, 0.9))),
                          c("study S1", "study S2")),
    "nobody of study S2 is at risk where spline column 2 of 2 is positive"
  )
  expect_warning(
    .warn_group_baselines(list(spec),
                          list(list(a = rows(0, 0.9), b = rows(1, 3))),
                          "treatment A"),
    "within treatment A, a and b are observed over disjoint spline columns"
  )
  expect_silent(
    .warn_group_baselines(list(spec), list(list(a = rows(0, 3),
                                                b = rows(1, 3))), "treatment A")
  )
})

test_that("mlumr() warns on a baseline its own arms do not determine", {
  arm <- function(trt, study, from, to) {
    data.frame(trt = trt, study = study, status = 1L, entry = from, x_mean = 0,
               time = seq(from + 0.05, to, length.out = 20L))
  }
  ipd <- function(d) {
    d$x <- rep(0:1, 10L)
    set_ipd(d, "trt", covariates = "x", family = "survival", time = "time",
            status = "status", entry_time = "entry", study = "study")
  }
  agd <- function(d) {
    set_agd_surv(d, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_types = "binary", study = "study")
  }
  fit_warnings <- function(ipd, agd, ...) {
    dat <- suppressWarnings(suppressMessages(add_integration(
      combine_data(ipd, agd), n_int = 8, verbose = FALSE,
      x = distr(qbern, prob = x_mean)
    )))
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    said <- character(0)
    withCallingHandlers(
      suppressMessages(mlumr(dat, model = "spfa", distribution = "pexp",
                             center = FALSE, verbose = FALSE, ...)),
      warning = function(w) {
        said <<- c(said, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    grep("do not determine a flexible baseline", said, value = TRUE)
  }
  knots <- list(internal = 1, boundary = c(0, 2))
  # Shape regression gives both studies the knots of all the times.
  short <- agd(arm("B", "S2", 0, 0.75))
  expect_match(
    fit_warnings(ipd(arm("A", "S1", 0, 2)), short, aux_by = ".study",
                 aux_regression = ~ x, knots = knots),
    "nobody of the comparator study is at risk where spline column 2 of 2"
  )
  long <- agd(arm("B", "S2", 0, 2))
  expect_length(
    fit_warnings(ipd(arm("A", "S1", 0, 2)), long, aux_by = ".study",
                 aux_regression = ~ x, knots = knots), 0L
  )
  # One baseline of treatment A, whose studies are followed in turn.
  apart <- list(ipd(arm("A", "S1", 0, 0.95)), ipd(arm("A", "S3", 1, 2)))
  expect_match(
    fit_warnings(apart, long, aux_by = ".trt", intercepts = "study",
                 knots = list(A = knots, B = knots)),
    "within treatment A, S1 (A) and S3 (A) are observed over disjoint",
    fixed = TRUE
  )
  # With one intercept for the treatment nothing moves against the weights.
  expect_length(
    fit_warnings(apart, long, aux_by = ".trt", intercepts = "treatment",
                 knots = list(A = knots, B = knots)), 0L
  )
})

test_that("stc() warns like mlumr() under shape regression", {
  skip_if_not_installed("survival")
  arm <- function(trt, study, from, to) {
    data.frame(trt = trt, study = study, status = 1L, entry = from,
               x = rep(0:1, 10L), x_mean = 0.5,
               time = seq(from + 0.05, to, length.out = 20L))
  }
  ipd <- function(d) {
    set_ipd(d, "trt", covariates = "x", family = "survival", time = "time",
            status = "status", entry_time = "entry", study = "study")
  }
  agd <- function(d) {
    set_agd_surv(d, "trt", time = "time", status = "status",
                 entry_time = "entry", cov_means = "x_mean",
                 cov_types = "binary", study = "study")
  }
  said <- function(ipd, agd, ...) {
    dat <- suppressWarnings(suppressMessages(add_integration(
      combine_data(ipd, agd), n_int = 8, verbose = FALSE,
      x = distr(qbern, prob = x_mean)
    )))
    out <- character(0)
    withCallingHandlers(
      suppressMessages(stc(dat, distribution = "pexp", aux_regression = ~ x,
                           knots = list(internal = 1, boundary = c(0, 2)),
                           rmst_horizon = 0.9, ...)),
      warning = function(w) {
        out <<- c(out, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    grep("the smoothing decides the baseline", out, value = TRUE)
  }
  # The arms are followed over different pieces of the common knots.
  a <- arm("A", "S1", 0, 0.95)
  expect_match(said(ipd(a), agd(arm("B", "S2", 1, 2))),
               "nobody of the index arm is at risk where spline column 2 of 2")
  expect_match(said(list(ipd(a), ipd(arm("C", "S3", 0, 2))),
                    agd(arm("B", "S2", 1, 2)), population = "S3"),
               "nobody of S1 (A) is at risk where spline column 2 of 2",
               fixed = TRUE)
})
