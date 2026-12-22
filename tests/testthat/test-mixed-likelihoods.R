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
  # The follow-up column is read into `.follow_up`, so it may have that name.
  g <- f
  names(g$ipd)[names(g$ipd) == "fu"] <- ".follow_up"
  expect_identical(
    set_ipd(g$ipd, "trt", "event", "x1", follow_up = ".follow_up")$data,
    set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu")$data
  )
})

test_that("every constructor refuses a covariate named as a column it writes", {
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  msg <- "Covariate name\\(s\\) collide with reserved internal columns: %s\\."
  ipd_with <- function(nm) {
    ipd <- f$ipd
    ipd[[nm]] <- ipd$x1
    function() set_ipd(ipd, "trt", "event", nm)
  }
  agd_with <- function(nm) {
    agd <- f$agd
    agd[[paste0(nm, "_mean")]] <- 0.5
    function() {
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = paste0(nm, "_mean"))
    }
  }
  # A covariate keeps its name beside the columns the package writes into
  # the data that reach it, so those names are refused: the follow-up of
  # both constructors, the arm factor the network negative binomial stc()
  # writes beside the patients' covariates, and the columns
  # unnest_integration() writes beside the aggregate rows' points.
  for (nm in c(".follow_up", ".arm_f")) {
    expect_error(ipd_with(nm)(), sprintf(msg, nm))
  }
  # The count stc() writes `.exposure` beside the aggregate rows' covariates
  # in its prediction data.
  for (nm in c(".follow_up", ".int_id", ".agd_row", ".exposure")) {
    expect_error(agd_with(nm)(), sprintf(msg, nm))
  }
  # Names written only into other kinds of data are free.
  for (nm in c(".int_id", ".agd_row", ".time", ".stc_event")) {
    expect_identical(ipd_with(nm)()$covariates, nm)
  }
  expect_identical(agd_with(".arm_f")()$covariates, ".arm_f")

  # Survival data: the survival columns, the event indicator of the survival
  # stc(), and for aggregate rows the columns of unnest_integration().
  s <- data.frame(trt = "A", time = c(1, 2, 3), status = c(1L, 0L, 1L),
                  z = c(0.1, 0.2, 0.3))
  surv_ipd <- function(nm) {
    names(s)[4L] <- nm
    set_ipd(s, "trt", covariates = nm, family = "survival", time = "time",
            status = "status")
  }
  a <- data.frame(trt = "B", time = c(1, 2, 3), status = c(1L, 0L, 1L),
                  z_mean = 0.2)
  surv_agd <- function(nm) {
    names(a)[4L] <- paste0(nm, "_mean")
    set_agd_surv(a, "trt", time = "time", status = "status",
                 cov_means = paste0(nm, "_mean"), cov_types = "continuous")
  }
  for (nm in c(".time", ".stc_event")) {
    expect_error(surv_ipd(nm), sprintf(msg, nm))
    expect_error(surv_agd(nm), sprintf(msg, nm))
  }
  expect_error(surv_agd(".int_id"), sprintf(msg, ".int_id"))
  # The survival paths never write these beside the covariates.
  for (nm in c(".n", ".int_id", ".follow_up", ".outcome")) {
    expect_identical(surv_ipd(nm)$covariates, nm)
  }
  for (nm in c(".n", ".follow_up")) {
    expect_identical(surv_agd(nm)$covariates, nm)
  }
})

test_that("names that only begin with an internal column are free", {
  # Internal columns are read by exact name, so a covariate whose name only
  # begins with one is free; so are the outcome and treatment columns, which
  # the constructor reads into its own columns.
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  ipd <- f$ipd
  ipd$.follow_up_rate <- ipd$x1
  ipd$.response <- ipd$event
  ipd$.trt <- ipd$trt
  out <- set_ipd(ipd, ".trt", ".response", c(".follow_up_rate", "x1"))
  expect_identical(out$data[[".outcome"]], as.integer(f$ipd$event))
  expect_identical(out$data[[".follow_up_rate"]], f$ipd$x1)
  expect_null(out$data[[".follow_up"]])
  # An aggregate summary loses one suffix, once: `.int_id_prop_mean` is the
  # mean of a covariate named `.int_id_prop`, not of `.int_id`.
  agd <- f$agd
  agd$.int_id_prop_mean <- 0.4
  out <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = ".int_id_prop_mean", cov_types = "binary")
  expect_identical(out$covariates, ".int_id_prop")
})

test_that("refits and the survival selection read caller lists exactly", {
  withr::local_options(warnPartialMatchDollar = TRUE)
  # A caller's `control_extra` is not their `control`.
  merged <- expect_silent(.refit_merge_dots(
    list(engine = "rstan"), list(control_extra = list(adapt_delta = 0.6))
  ))
  expect_null(merged[["control"]])
  expect_identical(merged[["control_extra"]], list(adapt_delta = 0.6))
  # A caller's `pars_extra` is not a selection of variables, so the sampler
  # is asked for no `pars`.
  sent <- NULL
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent <<- list(...)
      stop("captured")
    },
    .package = "mlumr"
  )
  dat <- .capture_survival_data("right")$integrated
  expect_error(mlumr(dat, distribution = "weibull", engine = "rstan",
                     pars_extra = "mu_index", chains = 1, iter = 2,
                     warmup = 1, refresh = 0, verbose = FALSE, seed = 2026),
               "captured")
  expect_null(sent[["pars"]])
  expect_identical(sent[["pars_extra"]], "mu_index")
})

test_that("aggregate counts are compared as the whole numbers they become", {
  agd <- function(n, r, family = "binomial") {
    frame <- data.frame(trt = "B", n = n, r = r, E = 10, x1_mean = 0,
                        x1_sd = 1)
    args <- list(frame, "trt", family = family, outcome_n = "n",
                 outcome_r = "r", cov_means = "x1_mean", cov_sds = "x1_sd")
    if (family != "binomial") args$outcome_E <- "E"
    do.call(set_agd, args)$data
  }
  # n converts to 0, below the one patient the fit requires.
  expect_error(agd(1e-9, 0), "`outcome_n` must be positive", fixed = TRUE)
  expect_error(agd(1e-9, 0, "negbinomial"), "`outcome_n` must be positive",
               fixed = TRUE)
  # A count a rounding below zero converts to 0, for every family.
  expect_identical(.as_count_integer(agd(5, -1e-12)[[".r"]]), 0L)
  for (family in c("poisson", "negbinomial")) {
    expect_identical(.as_count_integer(agd(5, -1e-12, family)[[".r"]]), 0L)
  }
  # Both convert to 5.
  rows <- agd(5 - 1e-9, 5)
  expect_identical(.as_count_integer(rows[[".n"]]), 5L)
  # The object stores the whole numbers the fit receives, so every consumer
  # reads the same counts: the exposure from n and follow-up, the negative
  # binomial sizes, the normal weights, naive() and stc().
  expect_identical(rows[[".n"]], 5)
  expect_identical(agd(5, -1e-12)[[".r"]], 0)
  expect_identical(agd(1 - 1e-9, 0, "negbinomial")[[".n"]], 1)
  normal <- set_agd(data.frame(trt = "B", y = 1, se = 0.5, n = 3 - 1e-9,
                               x1_mean = 0, x1_sd = 1), "trt",
                    family = "normal", outcome_mean = "y", outcome_se = "se",
                    outcome_n = "n", cov_means = "x1_mean",
                    cov_sds = "x1_sd")$data
  expect_identical(normal[[".n"]], 3)
  set.seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = rbinom(30, 1, 0.4),
                            x1 = rnorm(30)), "trt", "y", "x1")
  whole <- set_agd(data.frame(trt = "B", n = 5 - 1e-9, r = 5, x1_mean = 0,
                              x1_sd = 1), "trt", outcome_n = "n",
                   outcome_r = "r", cov_means = "x1_mean", cov_sds = "x1_sd")
  expect_no_error(naive(combine_data(ipd, whole)))
  # A binary row beside Poisson patients: n of 1 - 1e-9 at a follow-up of
  # 1e-12 gave an exposure below the program's lower bound of 1e-12.
  timed <- set_agd(data.frame(trt = "B", n = 1 - 1e-9, r = 0, fu = 1e-12,
                              x1_mean = 0, x1_sd = 1), "trt",
                   outcome_n = "n", outcome_r = "r", cov_means = "x1_mean",
                   cov_sds = "x1_sd", follow_up = "fu")$data
  expect_identical(timed[[".n"]] * timed[[".follow_up"]], 1e-12)
  # The summaries of the object read the stored numbers too: no fractional
  # or negative count of events is reported.
  tiny <- set_agd(data.frame(trt = "B", n = 5 + 1e-9, r = -1e-9, x1_mean = 0,
                             x1_sd = 1), "trt", outcome_n = "n",
                  outcome_r = "r", cov_means = "x1_mean", cov_sds = "x1_sd")
  expect_identical(c(tiny$n, tiny$n_events), c(5, 0))
})

test_that("counts of class integer64 are read as doubles", {
  skip_if_not_installed("bit64")
  # Binary rows with counts beside them weigh by n * t: the sizes (1, 3) at
  # follow-up times (0.25, 0.5) give the exposures (0.25, 1.5), not the
  # integer64 products (0, 2).
  f <- .sim_exponential(n_ipd = 40L, n_agd = 40L)
  agd <- f$agd[c(1L, 1L), ]
  agd$n <- bit64::as.integer64(c(1, 3))
  agd$r <- bit64::as.integer64(c(0, 1))
  agd$fu <- c(0.25, 0.5)
  rows <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                  cov_means = "x1_mean", cov_sds = "x1_sd", follow_up = "fu")
  expect_type(rows$data[[".n"]], "double")
  expect_false(inherits(rows$data[[".n"]], "integer64"))
  ipd <- set_ipd(f$ipd, "trt", "count", "x1", family = "poisson",
                 exposure = "pyears")
  dat <- add_integration(combine_data(ipd, rows), n_int = 8L, verbose = FALSE,
                         x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
  got <- suppressWarnings(.mixed_capture(dat))
  expect_equal(as.numeric(got$stan_data$E_agd), c(0.25, 1.5))
  # Patient counts too, and a count past 2^53 is refused.
  ipd_frame <- f$ipd
  ipd_frame$count <- bit64::as.integer64(ipd_frame$count)
  expect_identical(
    set_ipd(ipd_frame, "trt", "count", "x1", family = "poisson",
            exposure = "pyears")$data,
    ipd$data
  )
  agd$n <- bit64::as.integer64("9007199254740993")
  expect_error(set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = "x1_mean", cov_sds = "x1_sd",
                       follow_up = "fu"),
               "Column `n` holds whole numbers a double cannot hold exactly",
               fixed = TRUE)
})

test_that("an integer64 column survives the conversion exactly or is refused", {
  skip_if_not_installed("bit64")
  # Refused is a value the conversion changes, not a size: 2^53 and
  # 2^53 + 2 are doubles, 2^53 + 1 is not.
  y <- data.frame(trt = "A", x = c(0, 1, 2))
  read <- function(v) {
    y$y <- bit64::as.integer64(c("0", "1", v))
    set_ipd(y, "trt", "y", "x", family = "normal")$data$.outcome
  }
  expect_identical(read("9007199254740992"), c(0, 1, 2^53))
  expect_identical(read("9007199254740994"), c(0, 1, 2^53 + 2))
  expect_error(read("9007199254740993"),
               "Column `y` holds whole numbers a double cannot hold exactly",
               fixed = TRUE)
})

test_that("an integer64 column that is also a label is converted with it", {
  skip_if_not_installed("bit64")
  i64 <- bit64::as.integer64
  # Treatment codes that are also a covariate, in patient and aggregate
  # data: each code is one treatment, the same in both.
  d <- data.frame(study = rep(c("S1", "S2"), each = 4),
                  y = rep(c(0, 1, 1, 0), 2), x = 1:8)
  d$trt <- i64(rep(c(100000, 200000), each = 4))
  ipd <- suppressWarnings(set_ipd(d, "trt", "y", c("x", "trt"),
                                  study = "study"))
  a <- data.frame(study = c("S3", "S4"), n = 50, r = 20, x_mean = 2,
                  x_sd = 1)
  a$trt_mean <- i64(c(100000, 200000))
  agd <- set_agd(a, "trt_mean", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "trt_mean"), cov_sds = c("x_sd", NA),
                 cov_types = c("continuous", "continuous"), study = "study")
  dat <- suppressMessages(combine_data(ipd, agd))
  expect_identical(nrow(dat$treatments), 2L)
  # Negative study codes that are also a covariate keep every row.
  e <- data.frame(trt = "A", y = c(0, 1, 1, 0), x = c(1, 2, 3, 4))
  e$id <- i64(c(-1, 1, -1, 1))
  kept <- suppressWarnings(set_ipd(e, "trt", "y", c("x", "id"), study = "id"))
  expect_identical(nrow(kept$data), 4L)
  # A study column that is also the follow-up time is checked as a time.
  f <- data.frame(trt = "A", y = c(0, 1, 1, 0), x = c(1, 2, 3, 4))
  f$visit <- i64(c(0, 1, 0, 1))
  expect_error(set_ipd(f, "trt", "y", "x", study = "visit",
                       follow_up = "visit"),
               "`follow_up` must be positive finite numbers", fixed = TRUE)
})

# What `lines` print in a fresh R session that has read `objects` as `o` and
# has not loaded bit64. The paths go as arguments, so no path is written
# into R code, where the backslashes of a Windows path would be escapes.
.without_bit64 <- function(objects, lines) {
  rds <- withr::local_tempfile(fileext = ".rds")
  script <- withr::local_tempfile(fileext = ".R")
  saveRDS(objects, rds)
  writeLines(c("o <- readRDS(commandArgs(TRUE)[[1L]])",
               "stopifnot(!'bit64' %in% loadedNamespaces())", lines), script)
  system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, rds)),
          stdout = TRUE, stderr = FALSE)
}

test_that("integer64 labels are read as their digits, never as raw bits", {
  skip_if_not_installed("bit64")
  i64 <- bit64::as.integer64
  # A fresh R session without bit64 loaded, as after readRDS(): the shared
  # conversion loads bit64 for a column it does not convert, so a label-only
  # column prints as its digits.
  frame <- data.frame(y = c(0, 1), sid = i64(c(7, 8)))
  out <- .without_bit64(
    list(frame = frame, convert = .as_double_columns),
    "d <- o$convert(o$frame, 'y'); cat(as.character(d$sid))"
  )
  expect_identical(out, "7 8")
  # The survival arm labels and the imputation check read the frame through
  # the same conversion; with bit64 loaded here, as it is now, they pass
  # either way, so the subprocess above is the check.
})

test_that("a study label of class integer64 does not remove its patients", {
  skip_if_not_installed("bit64")
  # The raw bits of -1 are a missing double.
  d <- data.frame(trt = "A", y = c(1, 0, 1, 0))
  d$id <- bit64::as.integer64(c(-1, 1, -1, 1))
  expect_no_warning(ipd <- set_ipd(d, "trt", "y", study = "id"))
  expect_identical(ipd$data$.study, c("-1", "1", "-1", "1"))
  # A label is text, so it is not limited to the integers a double holds.
  d$id <- bit64::as.integer64(rep(c("9007199254740992", "9007199254740993"), 2))
  expect_identical(unique(set_ipd(d, "trt", "y", study = "id")$data$.study),
                   c("9007199254740992", "9007199254740993"))
  d$id[2] <- NA
  expect_error(set_ipd(d, "trt", "y", study = "id"),
               "has no label in row(s) 2", fixed = TRUE)
})

test_that("integer64 pooling weights are read as their values, never as raw bits", {
  skip_if_not_installed("bit64")
  i64 <- bit64::as.integer64
  units <- data.frame(treatment = c("A", "B", "B"), trt = c(1L, 2L, 2L),
                      study = c("S1", "S2", "S3"), n = NA_real_,
                      label = c("S1 (A)", "S2 (B)", "S3 (B)"))
  # 2^52 and 3 * 2^52: read as raw bits they are 2^-1022 and 2^-1020, one to
  # four and not one to three.
  big <- i64(c("4503599627370496", "13510798882111488"))
  table <- data.frame(treatment = "B", study = c("S2", "S3"), weight = big)
  named <- stats::setNames(big, c("S2", "S3"))
  expect_identical(.pool_weights(units, table), c(1, 0.25, 0.75))
  expect_identical(.pool_weights(units, named), c(1, 0.25, 0.75))
  # A fresh R session without bit64 loaded, as after readRDS().
  fns <- list(pool = .pool_weights, convert = .as_double_columns,
              once = .refuse_repeated_columns)
  fns <- lapply(fns, function(f) {
    environment(f) <- globalenv()
    f
  })
  out <- .without_bit64(
    c(fns, list(units = units, table = table, named = named)),
    c(".pool_weights <- o$pool; .as_double_columns <- o$convert",
      ".refuse_repeated_columns <- o$once",
      "cat(.pool_weights(o$units, o$table), .pool_weights(o$units, o$named))")
  )
  expect_identical(out, "1 0.25 0.75 1 0.25 0.75")
  # A weight a double cannot hold exactly is refused.
  table$weight <- i64(c("9007199254740993", "1"))
  expect_error(.pool_weights(units, table),
               "holds whole numbers a double cannot hold exactly")
})

test_that("distinct values that print as one label are refused", {
  skip_if_not_installed("bit64")
  d <- data.frame(trt = "A", y = c(0, 1, 1, 0, 1, 0), x = 1:6)
  d$id <- bit64::as.integer64(rep(c("1000000000000000", "1000000000000001"),
                                  each = 3))
  # The column is also a covariate, so it is read as doubles, which print as
  # "1e+15" both.
  expect_error(suppressWarnings(set_ipd(d, "trt", "y", c("x", "id"),
                                        study = "id")),
               "column 'id' holds distinct values that print as one label",
               fixed = TRUE)
  d$id <- rep(c(1e15, 1e15 + 1), each = 3)
  expect_error(set_ipd(d, "trt", "y", "x", study = "id"),
               "print as one label")
  d$id <- c("1000000000000000", "1000000000000001")[rep(1:2, each = 3)]
  expect_identical(unique(set_ipd(d, "trt", "y", "x", study = "id")$data$.study),
                   c("1000000000000000", "1000000000000001"))
})

test_that("the prior summary reads a prior's fields by exact name", {
  # A prior list whose names begin with an element the summary reads.
  withr::local_options(warnPartialMatchDollar = TRUE)
  expect_silent(.print_default_tag(list(default_age = prior_normal(0, 1))))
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

test_that("each pair is fitted by the patient-level program on the shared rate", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L, follow_up = 2)
  want <- list(
    binomial_poisson = list(program = "mlumr_binary", agd_family = 3L,
                            link = 3L),
    poisson_binomial = list(program = "mlumr_poisson", agd_family = 1L,
                            link = 1L, od = c(0L, 0L)),
    negbinomial_poisson = list(program = "mlumr_poisson", agd_family = 3L,
                               link = 1L, od = c(1L, 1L)),
    poisson_negbinomial = list(program = "mlumr_poisson", agd_family = 4L,
                               link = 1L, od = c(1L, 0L))
  )
  for (pair in names(want)) {
    p <- strsplit(pair, "_", fixed = TRUE)[[1L]]
    w <- want[[pair]]
    cap <- .mixed_capture(.mixed_data(p[1L], p[2L], f))
    expect_s3_class(cap, "captured_stan_data")
    sd <- cap$stan_data
    expect_identical(cap$model_name, w$program)
    expect_identical(sd$agd_family, w$agd_family)
    expect_identical(sd$link, w$link)
    if (!is.null(w$od)) {
      expect_identical(c(sd$overdispersed, sd$ipd_overdispersed), w$od)
    }
  }
  # Binary patients: their follow-up times, and the rows' person-time.
  sd <- .mixed_capture(.mixed_data("binomial", "poisson", f))$stan_data
  expect_equal(as.numeric(sd$follow_up_ipd), f$ipd$fu)
  expect_equal(as.numeric(sd$E_agd), f$agd$pyears)
  expect_length(sd$n_agd, 0L)
  # Binary rows: their sizes and follow-up times, and n * t as the exposure
  # that weights them in the estimands.
  sd <- .mixed_capture(.mixed_data("poisson", "binomial", f))$stan_data
  expect_equal(as.numeric(sd$n_agd), f$agd$n)
  expect_equal(as.numeric(sd$follow_up_agd), f$agd$fu)
  expect_equal(as.numeric(sd$E_agd), f$agd$n * f$agd$fu)
  expect_length(sd$n_agd_patients, 0L)
  sd <- .mixed_capture(.mixed_data("poisson", "negbinomial", f))$stan_data
  expect_equal(as.numeric(sd$n_agd_patients), f$agd$n)
})

test_that("a fit of one family sends the switches of its own likelihood", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  sd <- .mixed_capture(.mixed_data("binomial", "binomial", f))$stan_data
  expect_identical(sd$agd_family, 1L)
  expect_length(sd$E_agd, 0L)
  expect_length(sd$follow_up_ipd, 0L)
  sd <- .mixed_capture(.mixed_data("poisson", "poisson", f))$stan_data
  expect_identical(c(sd$agd_family, sd$overdispersed, sd$ipd_overdispersed),
                   c(3L, 0L, 0L))
  expect_length(sd$n_agd, 0L)
  expect_length(sd$follow_up_agd, 0L)
  sd <- .mixed_capture(.mixed_data("negbinomial", "negbinomial", f))$stan_data
  expect_identical(c(sd$agd_family, sd$overdispersed, sd$ipd_overdispersed),
                   c(4L, 1L, 1L))
})

test_that("the link of a binary and count pair is the log rate or the cloglog", {
  dat <- .mixed_data("binomial", "poisson",
                     .sim_exponential(n_ipd = 40L, n_agd = 60L))
  for (l in list(NULL, "log", "cloglog", "CLOGLOG")) {
    expect_identical(.mixed_capture(dat, link = l)$stan_data$link, 3L)
  }
  for (l in c("logit", "probit", "identity")) {
    expect_error(.mixed_capture(dat, link = l),
                 "Use link = NULL, \"log\" or \"cloglog\"")
  }
  nb <- .mixed_data("negbinomial", "poisson",
                    .sim_exponential(n_ipd = 40L, n_agd = 60L))
  expect_error(.mixed_capture(nb, link = "cloglog"),
               "Link 'cloglog' is not valid for family 'negbinomial'")
})

test_that("only aggregate negative binomial rows say what informs the dispersion", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  testthat::local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("captured"),
    .package = "mlumr"
  )
  fit_messages <- function(ipd, agd, frames = f) {
    out <- character()
    keep <- function(m) {
      out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
    dat <- .mixed_data(ipd, agd, frames)
    withCallingHandlers(
      try(mlumr(dat, chains = 1, iter = 2, warmup = 1, seed = 2026,
                refresh = 0), silent = TRUE),
      message = keep
    )
    out
  }
  one <- fit_messages("poisson", "negbinomial")
  expect_true(any(grepl(paste("is informed only by the 1 negative binomial",
                              "aggregate row, through"), one)))
  # One row can be informative; the message says what informs it, not how
  # much.
  expect_false(any(grepl("mostly|few rows", one)))
  expect_false(any(grepl("is informed only by",
                         fit_messages("negbinomial", "poisson"))))
  g <- f
  g$agd <- rbind(g$agd, g$agd, g$agd)
  g$agd$r <- c(10L, 30L, 50L)
  expect_true(any(grepl("only by the 3 negative binomial aggregate rows,",
                        fit_messages("poisson", "negbinomial", g))))
})

test_that("the two-parameter binomial is chosen for binary aggregate rows only", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  for (p in list(c("binomial", "binomial"), c("poisson", "binomial"))) {
    cap <- .mixed_capture(.mixed_data(p[1L], p[2L], f),
                          agd_likelihood = "binomial2")
    expect_identical(cap$stan_data$agd_family, 2L)
  }
  expect_error(.mixed_capture(.mixed_data("binomial", "poisson", f),
                              agd_likelihood = "binomial2"),
               "these aggregate data are family = \"poisson\"")
  expect_error(.mixed_capture(.mixed_data("binomial", "binomial", f),
                              agd_likelihood = "binomial"),
               "`agd_likelihood` must be NULL")
  # A row whose every patient had the event is refused by name.
  g <- f
  g$agd <- rbind(g$agd, g$agd)
  g$agd$trt <- "B"
  g$agd$r[2L] <- g$agd$n[2L]
  dat <- .mixed_data("binomial", "binomial", g)
  expect_error(.mixed_capture(dat, agd_likelihood = "binomial2"),
               paste("every patient had the event and whose event",
                     "probabilities can differ: row 2 \\(treatment B, study",
                     "AgD_Study\\)"))
  expect_s3_class(.mixed_capture(dat), "captured_stan_data")
  # A row of one probability has size n: equal points, or a single point,
  # are the plain binomial, which takes r = n.
  dat$integration_points[2L, , ] <- 0.3
  cap <- .mixed_capture(dat, agd_likelihood = "binomial2")
  expect_identical(cap$stan_data$agd_family, 2L)
  one <- .mixed_data("binomial", "binomial", g, n_int = 1L)
  cap <- .mixed_capture(one, agd_likelihood = "binomial2")
  expect_identical(cap$stan_data$agd_family, 2L)
})

test_that("data of more treatments or studies take the pairs too", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  g <- f
  g$ipd$trt <- "C"
  g$ipd$study <- "S2"
  a <- set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu")
  c_src <- set_ipd(g$ipd, "trt", "event", "x1", study = "study",
                   follow_up = "fu")
  b <- set_agd(f$agd, "trt", family = "poisson", outcome_r = "r",
               outcome_E = "pyears", cov_means = "x1_mean", cov_sds = "x1_sd")
  dat <- add_integration(combine_data(list(a, c_src), b), n_int = 32L,
                         x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                         verbose = FALSE)
  cap <- .mixed_capture(dat, model = "spfa")
  expect_identical(cap$model_name, "mlumr_binary")
  sd <- cap$stan_data
  expect_identical(c(sd$agd_family, sd$link), c(3L, 3L))
  expect_equal(as.numeric(sd$follow_up_ipd), c(f$ipd$fu, g$ipd$fu))
  expect_identical(sd$n_mu, 3L)
})

test_that("stacked sources keep their follow-up and combine again", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  g <- f
  g$ipd$trt <- "C"
  g$ipd$study <- "S2"
  g$agd$trt <- "C"
  g$agd$study <- "S3"
  # Binary patients of two studies with Poisson rows, and Poisson patients
  # with binary rows of two studies.
  binary <- list(set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu"),
                 set_ipd(g$ipd, "trt", "event", "x1", study = "study",
                         follow_up = "fu"))
  counts <- set_agd(f$agd, "trt", family = "poisson", outcome_r = "r_count",
                    outcome_E = "pyears", cov_means = "x1_mean",
                    cov_sds = "x1_sd")
  rows <- lapply(list(f$agd, g$agd), function(a) {
    set_agd(a, "trt", outcome_n = "n", outcome_r = "r", cov_means = "x1_mean",
            cov_sds = "x1_sd", study = if (!is.null(a$study)) "study",
            follow_up = "fu")
  })
  patients <- set_ipd(f$ipd, "trt", "count", "x1", family = "poisson",
                      exposure = "pyears")
  for (net in list(combine_data(binary, counts),
                   combine_data(patients, rows))) {
    again <- tryCatch(combine_data(net$ipd, net$agd), error = conditionMessage)
    expect_s3_class(again, "mlumr_data")
    if (is.character(again)) next
    expect_identical(c(again$family, again$agd$family),
                     c(net$family, net$agd$family))
    expect_identical(again$ipd$data[[".follow_up"]],
                     net$ipd$data[[".follow_up"]])
    expect_identical(again$agd$data[[".follow_up"]],
                     net$agd$data[[".follow_up"]])
  }
})

test_that("the generic refusal sends mixed data to naive() and stc()", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  g <- f
  g$ipd$trt <- "C"
  g$ipd$study <- "S2"
  net <- combine_data(
    list(set_ipd(f$ipd, "trt", "event", "x1", follow_up = "fu"),
         set_ipd(g$ipd, "trt", "event", "x1", study = "study",
                 follow_up = "fu")),
    set_agd(f$agd, "trt", family = "poisson", outcome_r = "r_count",
            outcome_E = "pyears", cov_means = "x1_mean", cov_sds = "x1_sd")
  )
  net <- add_integration(net, n_int = 32L, verbose = FALSE,
                         x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
  # unnest_integration() takes these data; the generic refusal is read from
  # the guard itself, under a name no function's scope can change.
  expect_true(".study" %in% names(unnest_integration(net)))
  msg <- tryCatch(.require_classic_shape(net, "a_function_not_taking_it"),
                  error = conditionMessage)
  expect_match(msg, "a_function_not_taking_it() does not yet support",
               fixed = TRUE)
  expect_match(msg, "naive() and stc() those with two or more treatments",
               fixed = TRUE)
  expect_no_match(msg, "different families", fixed = TRUE)
})

test_that("a refit replays the two-parameter binomial", {
  fit <- list(data = NULL, model = "spfa", link = "logit", family = "binomial",
              priors = list(intercept = default_prior_intercept(),
                            beta = default_prior_beta()),
              likelihood = c(ipd = "binomial", agd = "binomial2"))
  expect_identical(.refit_args(fit, verbose = FALSE)$agd_likelihood,
                   "binomial2")
  fit$likelihood <- c(ipd = "binomial", agd = "binomial")
  expect_null(.refit_args(fit, verbose = FALSE)$agd_likelihood)
  fit$likelihood <- NULL
  expect_null(.refit_args(fit, verbose = FALSE)$agd_likelihood)
})

test_that("print() and prior_summary() say which likelihoods a fit used", {
  label <- function(family, ipd, agd) {
    .likelihood_label(list(family = family,
                           likelihood = c(ipd = ipd, agd = agd)))
  }
  expect_null(label("binomial", "binomial", "binomial"))
  expect_null(label("negbinomial", "negbinomial", "negbinomial"))
  expect_null(.likelihood_label(list(family = "poisson")))
  expect_identical(label("binomial", "binomial", "binomial2"),
                   "Bernoulli (IPD); two-parameter binomial (AgD)")
  offset <- "complementary log-log link with the follow-up time offset"
  expect_identical(label("poisson", "binomial", "poisson"),
                   paste0("Bernoulli, ", offset, " (IPD); Poisson (AgD)"))
  expect_identical(label("poisson", "poisson", "binomial2"),
                   paste0("Poisson (IPD); two-parameter binomial, ", offset,
                          " (AgD)"))
  expect_identical(label("negbinomial", "poisson", "negbinomial"),
                   "Poisson (IPD); negative binomial (AgD)")
})

# The center of a pair: planned person-time on both sides. A binary patient
# weighs its follow-up, a count patient its exposure, a binary row n times
# its follow-up and a count row its exposure. `scale` multiplies every time
# (12 turns years into months); the patients' follow-up times differ.
.pair_frames <- function(scale = 1) {
  f <- .sim_exponential(n_ipd = 24L, n_agd = 60L, follow_up = 2)
  f$ipd$fu <- rep(c(0.5, 1, 2.5), length.out = nrow(f$ipd)) * scale
  f$ipd$pyears <- f$ipd$pyears * scale
  f$agd$fu <- f$agd$fu * scale
  f$agd$pyears <- f$agd$pyears * scale
  f
}
.pair_center_by_hand <- function(f, ipd, agd) {
  w_ipd <- if (ipd == "binomial") f$ipd$fu else f$ipd$pyears
  w_agd <- if (agd == "binomial") f$agd$n * f$agd$fu else f$agd$pyears
  (sum(w_ipd * f$ipd$x1) + w_agd * f$agd$x1_mean) / (sum(w_ipd) + w_agd)
}
.pairs_with_rates <- list(c("binomial", "poisson"), c("poisson", "binomial"),
                          c("poisson", "binomial2"),
                          c("negbinomial", "poisson"),
                          c("poisson", "negbinomial"))

test_that("the center of a pair weighs planned person-time on both sides", {
  years <- .pair_frames()
  months <- .pair_frames(12)
  for (pair in .pairs_with_rates) {
    agd <- if (pair[2L] == "binomial2") "binomial" else pair[2L]
    lik <- if (pair[2L] == "binomial2") "binomial2"
    center <- function(f) {
      unname(.mixed_capture(.mixed_data(pair[1L], agd, f),
                            agd_likelihood = lik)$stan_data$cov_center)
    }
    label <- paste(pair, collapse = " / ")
    expect_equal(center(years), .pair_center_by_hand(years, pair[1L], agd),
                 tolerance = 1e-12, label = label)
    expect_equal(center(months), center(years), tolerance = 1e-12,
                 label = label)
  }
})

test_that("equal follow-up gives the headcount center only at one time unit", {
  # With every binary patient followed for t, the patients weigh n_ipd * t
  # against the rows' person-time: the center of one weight per patient
  # when t is one unit of time, and not otherwise (unless the two sides
  # have equal covariate means).
  f <- .pair_frames()
  headcount <- (sum(f$ipd$x1) + f$agd$pyears * f$agd$x1_mean) /
    (nrow(f$ipd) + f$agd$pyears)
  center <- function(t) {
    f$ipd$fu <- rep(t, nrow(f$ipd))
    unname(.mixed_capture(.mixed_data("binomial", "poisson",
                                      f))$stan_data$cov_center)
  }
  expect_equal(center(1), headcount, tolerance = 1e-12)
  expect_gt(abs(center(2) - headcount), 1e-6)
})

test_that("a pair's center is set where every center is set and replayed", {
  sd <- list(follow_up_ipd = c(0.5, 2), E_agd = 30, E_ipd = NULL)
  expect_identical(.center_weights(sd, "poisson", 1L)$ipd, c(0.5, 2))
  sd <- list(follow_up_ipd = array(numeric(0)), n_agd = 30)
  expect_null(.center_weights(sd, "binomial", 1L)$ipd)

  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  f <- .pair_frames()
  for (pair in list(c("binomial", "poisson"), c("poisson", "binomial"))) {
    dat <- .mixed_data(pair[1L], pair[2L], f)
    fit <- suppressWarnings(.several_fit(dat))
    expect_identical(fit$model_controls$count_center, "exposure")
    sent <- env$stan_data
    env$stan_data <- NULL
    suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 2,
                                       verbose = FALSE))
    expect_identical(env$stan_data$cov_center, sent$cov_center)
    # A numeric center is recorded and replayed, and the estimands keep
    # their exposures.
    fit <- suppressWarnings(.several_fit(dat, center = 0.25))
    expect_identical(fit$model_controls$center, 0.25)
    expect_identical(unname(fit$stan_data$cov_center), 0.25)
    expect_identical(fit$stan_data$E_agd, sent$E_agd)
    expect_identical(.refit_args(fit, verbose = FALSE)$center, 0.25)
  }
})

test_that("follow-up is read from the argument, never from a column name", {
  f <- .sim_exponential(n_ipd = 8L, n_agd = 40L)
  f$ipd$v <- 1:8
  # A covariate named `.follow_up`, as set_ipd() accepted before the name
  # was reserved, is not a follow-up time.
  ipd <- set_ipd(f$ipd, "trt", "event", "v")
  names(ipd$data)[names(ipd$data) == "v"] <- ".follow_up"
  ipd$covariates <- ".follow_up"
  agd <- set_agd(transform(f$agd, v_mean = 4.5, v_sd = 2.4), "trt",
                 family = "poisson", cov_sds = "v_sd",
                 outcome_r = "r", outcome_E = "pyears", cov_means = "v_mean")
  names(agd$data)[names(agd$data) == "v_mean"] <- ".follow_up_mean"
  agd$covariates <- ".follow_up"
  agd$cov_info <- list(.follow_up = list(mean_col = ".follow_up_mean",
                                         sd_col = "v_sd",
                                         type = "continuous"))
  expect_error(combine_data(ipd, agd),
               "Binary data paired with count data need `follow_up`")
  # Nor is such a column of survival data.
  s <- data.frame(trt = "A", time = c(1, 2, 3), status = c(1L, 0L, 1L),
                  v = c(0.1, 0.2, 0.3))
  ipd_s <- set_ipd(s, "trt", covariates = "v", family = "survival",
                   time = "time", status = "status")
  names(ipd_s$data)[names(ipd_s$data) == "v"] <- ".follow_up"
  a <- data.frame(trt = "B", time = c(1, 2, 4), status = c(1L, 1L, 0L),
                  v_mean = 0.2)
  agd_s <- set_agd_surv(a, "trt", time = "time", status = "status",
                        cov_means = "v_mean", cov_types = "continuous")
  expect_no_error(combine_data(ipd_s, agd_s))
  # The sources record the argument.
  timed <- .mixed_sources(f, "binomial", "poisson")
  expect_identical(timed$ipd$follow_up, "fu")
  expect_null(.mixed_sources(f, "binomial", "binomial")$ipd$follow_up)
})

test_that("only binary rows paired with counts weigh by person-time", {
  # An untimed binary row whose covariate begins with `.follow_up` (built
  # before such names were refused) is weighed by its patients.
  rows <- data.frame(.n = c(10, 10), .r = c(2L, 5L),
                     .follow_up_rate_mean = c(0.1, 0.9))
  expect_equal(.agd_row_shares(rows, "binomial"), c(0.5, 0.5))
  f <- .sim_exponential(n_ipd = 20L, n_agd = 20L)
  expect_true(.agd_rows_timed(.mixed_data("poisson", "binomial", f,
                                          n_int = 8L)))
  for (p in list(c("binomial", "binomial"), c("binomial", "poisson"),
                 c("negbinomial", "poisson"))) {
    expect_false(.agd_rows_timed(.mixed_data(p[1L], p[2L], f, n_int = 8L)),
                 label = paste(p, collapse = "/"))
  }
})

test_that("compare_populations() weighs binary rows of a pair by person-time", {
  rows <- data.frame(.n = c(10, 30), .r = c(2L, 9L), .follow_up = c(2, 1))
  expect_equal(.agd_row_shares(rows, "binomial", timed = TRUE),
               c(20, 30) / 50)
  expect_equal(.agd_row_shares(rows, "binomial"), c(10, 30) / 40)
  rows$.follow_up <- NULL
  expect_equal(.agd_row_shares(rows, "binomial"), c(10, 30) / 40)
  expect_equal(.agd_row_shares(data.frame(.E = c(5, 15)), "poisson"),
               c(0.25, 0.75))
  # Person-time whose sum, or whose product, overflows.
  huge <- data.frame(.n = c(10, 10), .follow_up = c(1e307, 1e307))
  expect_equal(.agd_row_shares(huge, "binomial", timed = TRUE), c(0.5, 0.5))
  huge$.follow_up <- c(1e308, 5e307)
  expect_equal(.agd_row_shares(huge, "binomial", timed = TRUE),
               c(2, 1) / 3)
  expect_equal(.agd_row_shares(data.frame(.E = c(1e308, 1e308)), "poisson"),
               c(0.5, 0.5))
})

test_that("an imputed fit summarizes phi by quantiles and names both likelihoods", {
  one <- function(phi) {
    list(draws = data.frame(phi = phi, inv_sqrt_phi = 1 / sqrt(phi),
                            `beta[1]` = c(0.1, 0.2), check.names = FALSE),
         model = "spfa", stan_data = list(cov_center = 0), data = list(),
         summary = data.frame(variable = "phi", Rhat = 1, n_eff = 100,
                              ess_tail = 100),
         diagnostics = list())
  }
  mi <- structure(list(fits = list(one(c(1, 4)), one(c(4, 100))),
                       model = "spfa", family = "negbinomial", link = "log",
                       likelihood = c(ipd = "poisson", agd = "negbinomial"),
                       m = 2L),
                  class = c("mlumr_mi_fit", "list"))
  printed <- utils::capture.output(out <- summary(mi))
  tab <- out$parameters
  phi <- tab[tab$variable == "phi", ]
  for (col in c("mean", "sd", "between_var", "between_share")) {
    expect_true(is.na(phi[[col]]), label = col)
  }
  expect_equal(phi[["q50"]], stats::median(c(1, 4, 4, 100)))
  # Its square-root inverse has moments, and keeps them.
  expect_false(is.na(tab$mean[tab$variable == "inv_sqrt_phi"]))
  expect_true(any(grepl("Likelihood: Poisson (IPD); negative binomial (AgD)",
                        printed, fixed = TRUE)))
})

test_that("R squared adds the log follow-up and exposure before exponentiating", {
  draws <- data.frame(mu_index = c(-750, -750))
  draws[["beta[1]"]] <- c(0, 0)
  t <- c(1e300, 1e308)
  fit <- list(family = "poisson", link = "log", model = "spfa",
              likelihood = c(ipd = "binomial", agd = "poisson"),
              stan_data = list(y_ipd = c(0L, 1L), X_ipd = matrix(c(0, 1)),
                               follow_up_ipd = t),
              draws = draws)
  class(fit) <- c("mlumr_fit", "list")
  # exp(-750) underflows; exp(-750 + log(t)) does not, and 1 - exp(-x) is x
  # at these sizes.
  expected <- exp(-750 + log(t))
  mu <- suppressMessages(.ipd_fitted_means(fit))$mu
  expect_equal(log(mu[1L, ]), log(expected), tolerance = 1e-12)
  r2 <- suppressMessages(bayes_R2(fit, summary = FALSE))
  expect_true(all(is.finite(r2)))
  expect_equal(r2[[1L]] / expected[2L], 1, tolerance = 1e-6)

  # Poisson patients: the exposure enters the same way.
  fit$likelihood <- c(ipd = "poisson", agd = "binomial")
  fit$stan_data <- list(y_ipd = c(0L, 1L), X_ipd = matrix(c(0, 1)), E_ipd = t)
  mu <- suppressMessages(.ipd_fitted_means(fit))$mu
  expect_equal(log(mu[1L, ]), log(expected), tolerance = 1e-12)
})

test_that("R squared reads binary patients by their non-event probabilities", {
  # Log rate 0 over 40 and 41 time units: both event probabilities round to
  # one, while the non-event probabilities exp(-40) and exp(-41) do not.
  r2 <- function(t) {
    draws <- data.frame(mu_index = 0)
    draws[["beta[1]"]] <- 0
    fit <- list(family = "poisson", link = "log", model = "spfa",
                likelihood = c(ipd = "binomial", agd = "poisson"),
                stan_data = list(y_ipd = c(1L, 1L), X_ipd = matrix(c(0, 1)),
                                 follow_up_ipd = t),
                draws = draws)
    class(fit) <- c("mlumr_fit", "list")
    suppressMessages(bayes_R2(fit, summary = FALSE))
  }
  q <- exp(-c(40, 41))
  var_mu <- stats::var(q)
  # Compared as a ratio: a tolerance is absolute below its own size.
  expect_equal(r2(c(40, 41)) / (var_mu / (var_mu + mean(q * (1 - q)))), 1,
               tolerance = 1e-12)
  expect_identical(r2(c(40, 40)), 0)
  # A logit fit whose event probabilities round to one.
  q <- stats::plogis(-c(40, 41))
  var_mu <- stats::var(q)
  draws <- data.frame(mu_index = 40)
  draws[["beta[1]"]] <- 1
  fit <- list(family = "binomial", link = "logit", model = "spfa",
              stan_data = list(y_ipd = c(1L, 1L), X_ipd = matrix(c(0, 1))),
              draws = draws)
  class(fit) <- c("mlumr_fit", "list")
  r2_logit <- suppressMessages(bayes_R2(fit, summary = FALSE))
  expect_equal(r2_logit / (var_mu / (var_mu + mean(q * (1 - q)))), 1,
               tolerance = 1e-12)
})

test_that("R squared stays a number where the smaller tail is tiny", {
  r2 <- function(link, eta) {
    draws <- data.frame(mu_index = eta[[1L]])
    draws[["beta[1]"]] <- eta[[2L]] - eta[[1L]]
    fit <- list(family = "binomial", link = link, model = "spfa",
                stan_data = list(y_ipd = c(1L, 1L), X_ipd = matrix(c(0, 1))),
                draws = draws)
    class(fit) <- c("mlumr_fit", "list")
    suppressMessages(bayes_R2(fit, summary = FALSE))
  }
  # Logits 800 and 801: both non-event probabilities underflow, so the
  # spread is 0, not NaN.
  expect_identical(r2("logit", c(800, 801)), 0)
  # Equal fitted risks: 0.
  expect_identical(r2("cloglog", rep(log(800), 2L)), 0)
  # Logits 400 and 401: the tails are representable and so is the ratio,
  # which no longer underflows in the squared spread.
  q <- stats::plogis(-c(400, 401))
  want <- stats::var(q / q[[1L]]) /
    (stats::var(q / q[[1L]]) + mean(q * (1 - q)) / q[[1L]] / q[[1L]])
  expect_gt(want, 0)
  expect_equal(r2("logit", c(400, 401)) / want, 1, tolerance = 1e-10)
})

test_that("R squared reads each patient by the patients' own likelihood", {
  x <- c(-1, 0, 1, 2)
  t <- c(1, 2, 3, 0.5)
  draws <- data.frame(mu_index = c(-1, -0.5), check.names = FALSE)
  draws[["beta[1]"]] <- c(0.2, 0.3)
  fit <- list(family = "poisson", link = "log", model = "spfa",
              likelihood = c(ipd = "binomial", agd = "poisson"),
              stan_data = list(y_ipd = c(0L, 1L, 1L, 0L), X_ipd = matrix(x),
                               follow_up_ipd = t),
              draws = draws)
  class(fit) <- c("mlumr_fit", "list")
  rate <- exp(outer(draws$mu_index, rep(1, 4)) + outer(draws[["beta[1]"]], x))
  p <- 1 - exp(-sweep(rate, 2L, t, "*"))
  fitted <- suppressMessages(.ipd_fitted_means(fit))
  expect_equal(fitted$mu, p, tolerance = 1e-14)
  expect_identical(fitted$likelihood, "binomial")
  var_mu <- apply(p, 1L, stats::var)
  expect_equal(suppressMessages(bayes_R2(fit, summary = FALSE)),
               var_mu / (var_mu + rowMeans(p * (1 - p))), tolerance = 1e-12)

  # Poisson patients beside negative binomial rows: no dispersion is read.
  fit$family <- "negbinomial"
  fit$likelihood <- c(ipd = "poisson", agd = "negbinomial")
  fit$stan_data <- list(y_ipd = c(0L, 2L, 1L, 3L), X_ipd = matrix(x),
                        E_ipd = t)
  mu <- sweep(rate, 2L, t, "*")
  expect_equal(suppressMessages(.ipd_fitted_means(fit))$mu, mu,
               tolerance = 1e-14)
  var_mu <- apply(mu, 1L, stats::var)
  expect_equal(suppressMessages(bayes_R2(fit, summary = FALSE)),
               var_mu / (var_mu + rowMeans(mu)), tolerance = 1e-12)
})

test_that("fits are compared on the inputs their likelihoods read", {
  ids <- function(sd) {
    id <- .scoring_identity(list(stan_data = sd))
    list(names = names(id), family = attr(id, "family_fields"))
  }
  # Empty inputs are left out, so an earlier fit without them compares.
  id <- ids(list(y_ipd = c(0L, 1L), r_agd = 3L, E_agd = numeric(0),
                 n_agd = 10L, follow_up_ipd = numeric(0), agd_family = 1L))
  expect_identical(id$names, c("y_ipd", "r_agd", "n_agd"))
  id <- ids(list(y_ipd = c(0L, 1L), r_agd = 3L, E_agd = 12, n_agd = integer(0),
                 follow_up_ipd = c(1, 2), agd_family = 3L))
  expect_identical(id$names, c("y_ipd", "r_agd", "E_agd", "follow_up_ipd"))
  expect_identical(id$family, "follow_up_ipd")
  id <- ids(list(y_ipd = 1L, E_ipd = 1, r_agd = 3L, E_agd = 20, n_agd = 10L,
                 follow_up_agd = 2, agd_family = 1L, overdispersed = 0L))
  expect_identical(id$family, "follow_up_agd")
  # The patients behind each row only where the rows are negative binomial,
  # also in a fit made before the switch existed.
  nb <- list(y_ipd = 1L, E_ipd = 1, r_agd = 3L, E_agd = 20,
             n_agd_patients = 10, overdispersed = 1L)
  expect_identical(ids(nb)$family, "n_agd_patients")
  expect_identical(ids(c(nb, agd_family = 4L))$family, "n_agd_patients")
  expect_length(ids(c(nb[-5L], n_agd_patients = list(numeric(0)),
                      agd_family = 3L))$family, 0L)
})

test_that("a sensitivity refit cannot change the aggregate likelihood", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .two_treatment_capture_data()$binomial_rows2$integrated
  fit <- suppressWarnings(.several_fit(dat))
  msg <- paste0("cannot override the scenario-defining argument\\(s\\): ",
                "agd_likelihood")
  expect_error(prior_sensitivity(fit, prior_beta_scales = 2,
                                 agd_likelihood = "binomial2",
                                 verbose = FALSE), msg)
  expect_error(integration_sensitivity(fit, cor_scale = 0,
                                       agd_likelihood = "binomial2",
                                       verbose = FALSE), msg)
})

test_that("an abbreviated protected argument is refused by both refits", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .two_treatment_capture_data()$binomial_rows2$integrated
  fit <- suppressWarnings(.several_fit(dat))
  msg <- paste0("cannot override the scenario-defining argument\\(s\\): ",
                "agd_l \\(matching agd_likelihood\\)")
  expect_error(prior_sensitivity(fit, prior_beta_scales = 2,
                                 agd_l = "binomial2", verbose = FALSE), msg)
  expect_error(integration_sensitivity(fit, cor_scale = 0,
                                       agd_l = "binomial2", verbose = FALSE),
               msg)
  # Every protected argument at its shortest unique prefix; one that is a
  # prefix of another (prior_beta, prior_aux) is matched only in full.
  formal <- names(formals(mlumr))
  before <- formal[seq_len(match("...", formal) - 1L)]
  for (p in intersect(.refit_protected, before)) {
    unique_at <- vapply(seq_len(nchar(p)), function(i) {
      sum(startsWith(before, substr(p, 1L, i))) == 1L
    }, logical(1))
    abbreviation <- if (any(unique_at)) {
      substr(p, 1L, which(unique_at)[1L])
    } else {
      p
    }
    expect_error(.refit_dots(stats::setNames(list(1), abbreviation), "x"),
                 paste0("override the scenario-defining argument.*", p),
                 label = p)
  }
  # A sampler control may be abbreviated; it is passed on by its full name.
  expect_identical(.refit_dots(list(chai = 2), "x"), list(chains = 2))
})

test_that("a refit matches its `...` against the arguments the replay leaves", {
  # R matches an abbreviation against the arguments the call leaves free:
  # with `iter` replayed, `i` is `intercepts`; with `prior_beta` replayed
  # and no comparator prior given, `prior_b` is `prior_beta_comparator`.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .two_treatment_capture_data()$binomial_rows2$integrated
  fit <- suppressWarnings(.several_fit(dat, model = "relaxed"))
  expect_null(.refit_comparator_prior(fit))
  refused <- "cannot override the scenario-defining argument(s): %s"
  # The message of the error a call stops with, or "no error".
  run <- function(expr) {
    tryCatch({
      force(expr)
      "no error"
    }, error = conditionMessage)
  }
  expect_match(run(prior_sensitivity(fit, prior_beta_scales = 1, i = "study",
                                     verbose = FALSE)),
               sprintf(refused, "i (matching intercepts)"), fixed = TRUE)
  expect_match(run(integration_sensitivity(fit, cor_scale = 0,
                                           prior_b = prior_normal(7, 1),
                                           verbose = FALSE)),
               sprintf(refused, "prior_b (matching prior_beta_comparator)"),
               fixed = TRUE)
  # A name that begins a protected argument is refused even where R would
  # not match it, as `prior_b` when both priors it begins are given in full.
  expect_match(run(prior_sensitivity(fit, prior_beta_scales = 1,
                                     prior_beta_comparator_scales = 1,
                                     prior_b = prior_normal(7, 1),
                                     verbose = FALSE)),
               sprintf(refused, paste("prior_b (beginning prior_beta,",
                                      "prior_beta_comparator)")),
               fixed = TRUE)
  expect_match(run(.refit_dots(list(prior_b = 1), "x",
                               c("prior_beta", "prior_beta_comparator"))),
               "prior_b (beginning", fixed = TRUE)
  # A name of the refit's own call matched to one of its arguments by
  # abbreviation, before any check of `...`: `prior_b` would bind to
  # `prior_beta_comparator_scales`.
  expect_match(run(prior_sensitivity(fit, prior_beta_scales = 1,
                                     prior_b = 2, verbose = FALSE)),
               paste("Spell the argument names of prior_sensitivity() in",
                     "full: `prior_b` was matched to",
                     "`prior_beta_comparator_scales`."), fixed = TRUE)
  expect_match(run(integration_sensitivity(fit, cor_s = 0, verbose = FALSE)),
               "`cor_s` was matched to `cor_scale`", fixed = TRUE)
  # An exact name of an unprotected argument, and an abbreviation that
  # begins no protected one, pass.
  expect_identical(.refit_dots(list(iter = 10, ite = 20, chai = 2), "x"),
                   list(iter = 10, iter = 20, chains = 2))
  # A sampler control still reaches its argument, replacing the replay's.
  replay <- names(.refit_args(fit, verbose = FALSE))
  expect_identical(.refit_dots(list(chai = 2), "x", replay),
                   list(chains = 2))
  env$calls <- 0L
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 1, chai = 2,
                                     verbose = FALSE))
  expect_identical(env$calls, 1L)
})

test_that("a refit reads the names of a call forwarded through `...`", {
  # Inside a wrapper that forwards `...`, `sys.call()` shows only `...`, so
  # `prior_b` reached `prior_beta_comparator_scales` unchecked.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .two_treatment_capture_data()$binomial_rows2$integrated
  fit <- suppressWarnings(.several_fit(dat, model = "relaxed"))
  run <- function(expr) {
    tryCatch({
      force(expr)
      "no error"
    }, error = conditionMessage)
  }
  full <- paste("Spell the argument names of %s() in full: `%s` was",
                "matched to `%s`.")
  w <- function(...) prior_sensitivity(...)
  expect_identical(run(w(fit, prior_beta_scales = 1, prior_b = 7,
                         verbose = FALSE)),
                   sprintf(full, "prior_sensitivity", "prior_b",
                           "prior_beta_comparator_scales"))
  v <- function(...) integration_sensitivity(...)
  expect_identical(run(v(fit, cor_s = 0, verbose = FALSE)),
                   sprintf(full, "integration_sensitivity", "cor_s",
                           "cor_scale"))
  # Through an S3 method and through do.call() of the wrapper.
  sens <- function(x, ...) UseMethod("sens")
  sens.mlumr_fit <- function(x, ...) prior_sensitivity(x, ...) # nolint: object_name_linter.
  expect_identical(run(sens(fit, prior_beta_scales = 1, prior_b = 7,
                            verbose = FALSE)),
                   sprintf(full, "prior_sensitivity", "prior_b",
                           "prior_beta_comparator_scales"))
  expect_identical(run(do.call(w, list(fit, prior_beta_scales = 1,
                                       prior_b = 7, verbose = FALSE))),
                   sprintf(full, "prior_sensitivity", "prior_b",
                           "prior_beta_comparator_scales"))
  # Names in full still pass through the wrapper.
  env$calls <- 0L
  suppressWarnings(w(fit, prior_beta_scales = 1, chains = 2, verbose = FALSE))
  expect_identical(env$calls, 1L)
})

test_that("every mlumr() argument is replayed by a refit or set by its caller", {
  # A refit's `...` may set these sampler and backend controls; every other
  # argument defines the fit, so a refit replays it and `...` cannot set it.
  overridable <- c("chains", "iter", "warmup", "seed", "adapt_delta",
                   "max_treedepth", "refresh", "engine", "verbose")
  given <- setdiff(names(formals(mlumr)), "...")
  expect_setequal(given, union(.refit_protected, overridable))
  expect_length(intersect(.refit_protected, overridable), 0L)
})

.mixed_count_patients <- function(trt) {
  i <- seq_len(40)
  set_ipd(data.frame(study = paste("S", trt), trt = trt, x = i %% 3,
                     y = i %% 4, E = 1),
          "trt", "y", "x", family = "poisson", exposure = "E",
          study = "study")
}

.mixed_count_rows <- function(trt) {
  set_agd(data.frame(study = paste("T", trt), trt = trt, n = 50, r = 30L,
                     E = 100, x_mean = 1, x_sd = 0.8),
          "trt", family = "negbinomial", outcome_n = "n", outcome_r = "r",
          outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
          study = "study")
}

test_that("a one-treatment mixed dataset is not compared", {
  # One treatment is not a comparison, whatever the families.
  one <- combine_data(.mixed_count_patients("A"), .mixed_count_rows("A"))
  expect_error(naive(one), "treatments: 1;", fixed = TRUE)
  expect_error(stc(one), "treatments: 1;", fixed = TRUE)
})

test_that("print and summary of mixed data name both likelihoods", {
  patients <- .mixed_count_patients
  rows <- .mixed_count_rows
  # Three treatments: naive() and stc() compare mixed data too, and the
  # summary names both likelihoods.
  three <- suppressMessages(combine_data(list(patients("A"), patients("B")),
                                         rows("C")))
  printed <- paste(utils::capture.output(print(three)), collapse = "\n")
  expect_match(printed, "compare its arms", fixed = TRUE)
  expect_no_match(printed, "do not take", fixed = TRUE)
  summ <- utils::capture.output(print(summary(three)))[[1L]]
  expect_match(summ, "Count IPD, Count, negative binomial AgD", fixed = TRUE)
  # Data of one family read as before.
  same <- suppressMessages(combine_data(
    list(patients("A"), patients("B")),
    set_agd(data.frame(study = "T C", trt = "C", r = 30L, E = 100,
                       x_mean = 1, x_sd = 0.8),
            "trt", family = "poisson", outcome_r = "r", outcome_E = "E",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  ))
  expect_match(paste(utils::capture.output(print(same)), collapse = "\n"),
               "compare its arms", fixed = TRUE)
  expect_match(utils::capture.output(print(summary(same)))[[1L]],
               "Combined data (Count):", fixed = TRUE)
})

test_that("the fixture's aggregate row agrees with its covariate summary", {
  # With many patients, the row's event rate must be the model's rate
  # integrated over the covariate distribution the row declares, and its
  # binary share the model's probability, or a fit to it is biased however
  # large the sample.
  mu <- -0.7
  beta <- 0.4
  f <- .sim_exponential(n_ipd = 10L, n_agd = 200000L, mu = c(-1.2, mu),
                        beta = beta)
  x <- stats::qnorm((seq_len(2000) - 0.5) / 2000)
  for (fam in c("poisson", "binomial")) {
    agd <- .mixed_sources(f, "poisson", fam)$agd$data
    pts <- agd[["x1_mean"]] + agd[["x1_sd"]] * x
    rate <- exp(mu + beta * pts)
    if (fam == "poisson") {
      expect_equal(log(agd[[".r"]] / agd[[".E"]]), log(mean(rate)),
                   tolerance = 0.01, label = fam)
    } else {
      expect_equal(agd[[".r"]] / agd[[".n"]], mean(1 - exp(-2 * rate)),
                   tolerance = 0.01, label = fam)
    }
  }
})

.binomial2_pair_fits <- function(frames) {
  src <- .mixed_sources(frames, "binomial", "binomial")
  dat <- add_integration(combine_data(src$ipd, src$agd), n_int = 32L,
                         x1 = distr(stats::qnorm, mean = x1_mean,
                                    sd = x1_sd),
                         verbose = FALSE)
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                        .package = "mlumr")
  fit <- function(...) {
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           seed = 2026, refresh = 0, verbose = FALSE))
  }
  list(data = dat, binomial = fit(),
       binomial2 = fit(agd_likelihood = "binomial2"))
}

test_that("PSIS-LOO of two-treatment binomial2 rows is refused on every unit", {
  skip_if_not_installed("loo")
  fits <- .binomial2_pair_fits(.sim_exponential(n_ipd = 40L, n_agd = 40L))
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  for (unit in c("observation", "arm", "aggregate")) {
    expect_error(calculate_loo(fits$binomial2, unit = unit),
                 "calculate_loo() cannot compute PSIS-LOO for this fit",
                 fixed = TRUE)
  }
  # Each source holds one study, a reason that holds for every estimator
  # and so comes first.
  expect_error(calculate_loo(fits$binomial2, unit = "study"),
               "`unit = \"study\"` is not available in calculate_loo(): ",
               fixed = TRUE)
  expect_error(compare_models(fits$binomial2, fits$binomial2,
                              criterion = "loo"),
               "agd_likelihood = \"binomial2\", whose likelihood is zero",
               fixed = TRUE)
  # WAIC is kept, with a warning on every call.
  fit <- fits$binomial2
  fit$draws <- fit$draws[rep(1L, 4L), , drop = FALSE]
  fit$chain_ids <- rep(1L, 4L)
  for (time in 1:2) {
    expect_warning(calculate_waic(fit),
                   "not an estimate of leave-one-out prediction", fixed = TRUE)
  }
})

test_that("binomial2 rows with few non-events warn before sampling", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 40L)
  for (r in c(36L, 35L)) {
    f$agd$r <- r
    src <- .mixed_sources(f, "binomial", "binomial")
    dat <- add_integration(combine_data(src$ipd, src$agd), n_int = 32L,
                           x1 = distr(stats::qnorm, mean = x1_mean,
                                      sd = x1_sd),
                           verbose = FALSE)
    seen <- character()
    withCallingHandlers(
      .mixed_capture(dat, agd_likelihood = "binomial2"),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    hit <- grepl("fewer than 5 patients without the event in row 1",
                 seen, fixed = TRUE)
    if (r == 36L) {
      expect_true(any(hit))
      expect_match(seen[hit], "the plain binomial (agd_likelihood = NULL)",
                   fixed = TRUE)
    } else {
      expect_false(any(hit))
    }
    # The plain binomial has no such gap and gives no such warning.
    plain <- character()
    withCallingHandlers(
      .mixed_capture(dat),
      warning = function(w) {
        plain <<- c(plain, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(any(grepl("fewer than 5 patients", plain, fixed = TRUE)))
  }
})

test_that("the binomial2 checks read converted counts and rows that can vary", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 40L)
  # A count a rounding below n becomes n when converted, and is refused.
  f$agd$r <- f$agd$n - 1e-9
  dat <- .mixed_data("binomial", "binomial", f)
  expect_error(.mixed_capture(dat, agd_likelihood = "binomial2"),
               "every patient had the event", fixed = TRUE)
  # Equal points are one probability: the plain binomial, which takes r = n
  # and sums to one, so neither the refusal nor the warning names the row.
  dat$integration_points[1L, , ] <- 0.3
  expect_invisible(.check_binomial2_rows(dat))
  expect_no_warning(.warn_binomial2_few_nonevents(dat))
  # Before integration the declared distributions decide: a covariate with
  # an SD of 0 cannot vary within the row, one with an SD can.
  src <- .mixed_sources(f, "binomial", "binomial")
  net <- combine_data(src$ipd, src$agd)
  expect_error(.check_binomial2_rows(net), "every patient had the event",
               fixed = TRUE)
  expect_warning(.warn_binomial2_few_nonevents(net), "fewer than 5",
                 fixed = TRUE)
  net$agd$data$x1_sd <- 0
  expect_invisible(.check_binomial2_rows(net))
  expect_no_warning(.warn_binomial2_few_nonevents(net))
})

test_that("the binomial2 warning says the probabilities can fall short", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 40L)
  f$agd$r <- 36L
  dat <- .mixed_data("binomial", "binomial", f)
  warnings_of <- function(dat) {
    seen <- character()
    withCallingHandlers(
      .mixed_capture(dat, agd_likelihood = "binomial2"),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    seen[grepl("fewer than 5", seen, fixed = TRUE)]
  }
  msg <- warnings_of(dat)
  expect_length(msg, 1L)
  expect_match(msg, "can fall well short of one", fixed = TRUE)
  expect_false(grepl("sum to well under one, so", msg, fixed = TRUE))
  # Equal points are the plain binomial, whose probabilities sum to one.
  dat$integration_points[1L, , ] <- 0.3
  expect_length(warnings_of(dat), 0L)
})

test_that("binomial2 scores are noted once and not ranked against binomial", {
  fits <- .binomial2_pair_fits(.sim_exponential(n_ipd = 40L, n_agd = 40L))
  expect_error(compare_models(fits$binomial, fits$binomial2),
               "scored by the two-parameter binomial approximation",
               fixed = TRUE)
  expect_error(compare_models(fits$binomial2, fits$binomial,
                              criterion = "waic"),
               "not on one footing", fixed = TRUE)
  withr::local_options(mlumr.binomial2_scores_noted = NULL)
  expect_message(try(calculate_dic(fits$binomial2), silent = TRUE),
                 "scores of the approximation", fixed = TRUE)
  expect_no_message(try(calculate_dic(fits$binomial2), silent = TRUE),
                    message = "scores of the approximation")
  withr::local_options(mlumr.binomial2_scores_noted = NULL)
  expect_no_message(try(calculate_dic(fits$binomial), silent = TRUE),
                    message = "scores of the approximation")
})

test_that("each kind of data refuses exactly the names reserved for it", {
  every <- unique(unlist(.reserved_columns))
  # The constructor of each kind, given one covariate of the name; TRUE when
  # it refuses the name as reserved.
  refuses <- function(make) {
    function(nm) {
      msg <- tryCatch({
        make(nm)
        ""
      }, error = conditionMessage)
      grepl("collide with reserved internal columns", msg, fixed = TRUE)
    }
  }
  ipd <- function(family, ...) {
    function(nm) {
      d <- data.frame(trt = "A", y = c(0, 1, 1), time = c(1, 2, 3),
                      status = c(1L, 0L, 1L), z = c(0.1, 0.2, 0.3))
      names(d)[5L] <- nm
      if (family == "survival") {
        set_ipd(d, "trt", covariates = nm, family = "survival",
                time = "time", status = "status")
      } else {
        set_ipd(d, "trt", "y", nm)
      }
    }
  }
  agd <- function(family) {
    function(nm) {
      d <- data.frame(trt = "B", n = 10, r = 3, y = 1, se = 0.2, z = 0.5)
      names(d)[6L] <- paste0(nm, "_mean")
      if (family == "normal") {
        set_agd(d, "trt", family = "normal", outcome_mean = "y",
                outcome_se = "se", outcome_n = "n",
                cov_means = paste0(nm, "_mean"))
      } else {
        set_agd(d, "trt", outcome_n = "n", outcome_r = "r",
                cov_means = paste0(nm, "_mean"))
      }
    }
  }
  agd_surv <- function(nm) {
    d <- data.frame(trt = "B", time = c(1, 2, 3), status = c(1L, 0L, 1L),
                    z = 0.2)
    names(d)[4L] <- paste0(nm, "_mean")
    set_agd_surv(d, "trt", time = "time", status = "status",
                 cov_means = paste0(nm, "_mean"), cov_types = "continuous")
  }
  # Where each name is written: the stacked rows of combine_data() for every
  # kind; the outcome and the arm factor of stc() beside patients; the
  # outcome columns, unnest_integration(), the count stc() and the subgroup
  # tables of set_agd() beside aggregate rows; set_strata() beside strata;
  # the survival times and the event indicator of the survival stc() beside
  # survival data.
  stacked <- c(".arm", ".source", ".table")
  rows <- c(".study", ".trt", ".n", ".r", ".y", ".se", ".E", ".follow_up",
            ".int_id", ".agd_row", ".exposure", ".subgroup",
            ".subgroup_table", ".fitted", ".input_row",
            ".subgroup_tolerance", ".rate_row_weights", ".subgroup_method",
            ".role", ".joint_table1", ".joint_table2", ".joint_level1",
            ".joint_rest1", ".joint_level2", ".joint_rest2", ".joint_a",
            ".joint_b", ".joint_ra", ".joint_rb", stacked)
  surv <- c(".study", ".trt", ".time", ".start_time", ".delay_time",
            ".status", ".stc_event", stacked)
  kinds <- list(
    patients = list(make = ipd("binomial"),
                    names = c(".study", ".trt", ".outcome", ".exposure",
                              ".follow_up", ".arm_f", stacked)),
    # Every family of set_agd() takes strata.
    `normal rows` = list(make = agd("normal"),
                         names = c(rows, ".row", ".count")),
    `binomial rows` = list(make = agd("binomial"),
                           names = c(rows, ".row", ".count")),
    `survival patients` = list(make = ipd("survival"), names = surv),
    `survival rows` = list(make = agd_surv,
                           names = c(surv, ".int_id", ".agd_row"))
  )
  expect_setequal(every, unlist(lapply(kinds, `[[`, "names")))
  for (k in names(kinds)) {
    got <- every[vapply(every, refuses(kinds[[k]]$make), logical(1))]
    expect_identical(sort(got), sort(kinds[[k]]$names), label = k)
  }
})
