# Aggregate rows of the two-parameter binomial (`agd_likelihood =
# "binomial2"`) match the variance of the row's events as well as their mean,
# as negative binomial rows do, so the identification checks judge them by
# their variance too. For data of two families the rows are judged by the
# aggregate side's own likelihood, not the patients'.

test_that("a two-parameter binomial row's size moves with the slope", {
  # The row of `integrated_binomial2_lpmf()`: n* = n mean(p)^2 / mean(p^2),
  # p* = mean(p^2) / mean(p), over an equal-weight grid x = (-1, 1). The
  # intercept is set at each slope so the mean probability is 0.4.
  x <- c(-1, 1)
  row <- function(beta) {
    alpha <- stats::uniroot(function(a) mean(stats::plogis(a + beta * x)) - 0.4,
                            c(-10, 10), tol = 1e-14)$root
    p <- stats::plogis(alpha + beta * x)
    n_star <- 100 * mean(p)^2 / mean(p^2)
    p_star <- mean(p^2) / mean(p)
    c(mean = n_star * p_star, var = n_star * p_star * (1 - p_star),
      target_var = 100 * mean(p * (1 - p)), size = n_star,
      ll = lgamma(n_star + 1) - lgamma(41) - lgamma(n_star - 39) +
        40 * log(p_star) + (n_star - 40) * log1p(-p_star))
  }
  flat <- row(0)
  up <- row(log(4))
  down <- row(-log(4))
  # The mean is held; the variance is that of the row's events.
  expect_equal(c(flat[["mean"]], up[["mean"]]), c(40, 40), tolerance = 1e-9)
  expect_equal(up[["var"]], up[["target_var"]], tolerance = 1e-9)
  # With no spread in p the row is the binomial at the averaged probability.
  expect_equal(flat[["size"]], 100, tolerance = 1e-9)
  expect_equal(flat[["ll"]], stats::dbinom(40, 100, 0.4, log = TRUE),
               tolerance = 1e-9)
  # The slope moves the size, and the likelihood, at a fixed mean.
  expect_lt(up[["size"]], 95)
  expect_gt(abs(up[["ll"]] - flat[["ll"]]), 0.1)
  # A symmetric grid gives the slope's magnitude, not its sign.
  expect_equal(up[["ll"]], down[["ll"]], tolerance = 1e-9)
})

# Three treatments with one covariate x: A and B with patients of
# `ipd_family`, C with two aggregate rows of one study of `agd_family`, whose
# integration points are made equal unless `merged = FALSE`. A binary side
# paired with counts reads a follow-up time of 1.
.rows_data <- function(ipd_family, agd_family = ipd_family, merged = TRUE) {
  timed <- ipd_family != agd_family
  patients <- function(trt, shift) {
    i <- seq_len(60)
    y <- if (ipd_family == "binomial") {
      as.integer((i * 7L) %% 10L < 4L)
    } else {
      (i * 7L) %% 5L
    }
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = shift + ((i %% 11L) - 5) / 5, y = y, E = 1, fu = 1)
    args <- list(df, "trt", "y", "x", family = ipd_family, study = "study")
    if (ipd_family != "binomial") args$exposure <- "E"
    if (ipd_family == "binomial" && timed) args$follow_up <- "fu"
    do.call(set_ipd, args)
  }
  agd <- data.frame(study = "Trial C", trt = "C", n = 100, r = c(45, 50),
                    E = 100, fu = 1, x_mean = c(0.2, 0.25), x_sd = 1)
  args <- list(agd, "trt", family = agd_family, outcome_r = "r",
               cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  if (agd_family != "poisson") args$outcome_n <- "n"
  # Without sizes the rows are weighted by their exposures.
  if (agd_family == "poisson") args$rate_row_weights <- "exposure"
  if (agd_family != "binomial") args$outcome_E <- "E"
  if (agd_family == "binomial" && timed) args$follow_up <- "fu"
  dat <- add_integration(
    combine_data(list(patients("A", 0), patients("B", 0.5)),
                 do.call(set_agd, args)),
    n_int = 64L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  )
  if (merged) dat$integration_points[2L, , ] <- dat$integration_points[1L, , ]
  dat
}

# The check of the data, and what mlumr() does with the layout through the
# mocked backend: the error, or the warnings and the fit.
.rows_verdict <- function(dat, ...) {
  tab <- check_identification(dat, model = "relaxed", verbose = FALSE,
                              ...)$parameters
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  seen <- character()
  fit <- tryCatch(
    withCallingHandlers(
      .several_fit(dat, model = "relaxed", ...),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = conditionMessage
  )
  list(row = tab[tab$label %in% "C", ], error = if (is.character(fit)) fit,
       warnings = seen, fit = if (!is.character(fit)) fit)
}

.c_slope_row <- function(fit) {
  tab <- fit$layout$identification
  tab[tab$label %in% "C", ]
}

.variance_reason <- paste(
  "The aggregate means cannot separate the `x` slope for group C from its",
  "intercept. The moment-matched variances of its rows may constrain the",
  "slope, so check how the slope and the transported treatment effect",
  "change under other priors or a shared slope. Integration merged",
  "aggregate rows 1 and 2"
)

test_that("merged binomial rows stop, and two-parameter binomial rows warn", {
  dat <- .rows_data("binomial")
  # The plain binomial reads each row's mean alone, as before.
  v <- .rows_verdict(dat)
  expect_false(v$row$identified)
  expect_match(v$error, "group 'C', covariate x (integration merged",
               fixed = TRUE)
  expect_null(v$fit)

  v <- .rows_verdict(dat, agd_likelihood = "binomial2")
  expect_true(is.na(v$row$identified))
  expect_true(startsWith(v$row$reason, .variance_reason))
  expect_null(v$error)
  expect_true(v$row$reason %in% v$warnings)

  # The fit carries the likelihood: its own check, summary() and a refit
  # read the rows as it did.
  fit <- v$fit
  expect_identical(fit$layout$agd_likelihood, "binomial2")
  expect_identical(fit$likelihood[["agd"]], "binomial2")
  again <- check_identification(fit, verbose = FALSE)$parameters
  expect_true(is.na(again[again$label %in% "C", "identified"]))
  expect_true(any(grepl("identified NA: the row means do not establish",
                        utils::capture.output(summary(fit)), fixed = TRUE)))
  expect_error(check_identification(fit, agd_likelihood = "binomial2"),
               "`agd_likelihood` is determined by the fitted object")
  args <- .refit_args(fit, verbose = FALSE)
  expect_identical(args$agd_likelihood, "binomial2")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  refit <- suppressWarnings(do.call(mlumr, args))
  expect_true(is.na(.c_slope_row(refit)$identified))
})

test_that("rows of two families are judged by the aggregate likelihood", {
  # Binary rows paired with counts: the two-parameter binomial matches the
  # variance, the plain binomial does not.
  v <- .rows_verdict(.rows_data("poisson", "binomial"),
                     agd_likelihood = "binomial2")
  expect_true(is.na(v$row$identified))
  expect_null(v$error)
  v <- .rows_verdict(.rows_data("poisson", "binomial"))
  expect_false(v$row$identified)
  expect_match(v$error, "integration merged", fixed = TRUE)

  # Negative binomial rows match the variance next to Poisson patients;
  # Poisson rows do not next to negative binomial patients. The merged
  # rows report one mean and one size for C's intercept, the dispersion
  # only they inform and the slope, so mlumr() refuses them as a set
  # unless allowed.
  v <- .rows_verdict(.rows_data("poisson", "negbinomial"))
  expect_match(v$error, "not identified as a set: group C", fixed = TRUE)
  v <- .rows_verdict(.rows_data("poisson", "negbinomial"),
                     allow_unidentified = "set")
  expect_true(is.na(v$row$identified))
  expect_true(startsWith(v$row$reason, .variance_reason))
  expect_null(v$error)
  v <- .rows_verdict(.rows_data("negbinomial", "poisson"))
  expect_false(v$row$identified)
  expect_match(v$error, "integration merged", fixed = TRUE)
})

test_that("the two-treatment row count names the rows' own likelihood", {
  row_count <- function(dat, ...) {
    seen <- character()
    withCallingHandlers(
      .mixed_capture(dat, model = "relaxed", ...),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    seen[grepl("distinct aggregate summaries", seen)]
  }
  lead <- paste0(
    "Relaxed model with 1 AgD row(s), 1 of them distinct, and 1 ",
    "covariate(s): the comparator side has 2 parameters but only 1 ",
    "distinct aggregate summaries, so its coefficients cannot all be ",
    "separated"
  )
  remedy <- paste0(
    ". Add jointly defined subgroup rows, set an informative ",
    "`prior_beta_comparator`, or use model = \"spfa\"."
  )
  means_alone <- paste0(
    lead, " by the row means alone. The moment-matched variances of the ",
    "rows may constrain them, so check how the coefficients and the ",
    "transported treatment effect change under other priors", remedy
  )
  plain <- paste0(lead, " without prior information", remedy)
  binary <- .mixed_data("binomial", "binomial")
  expect_identical(row_count(binary, agd_likelihood = "binomial2"),
                   means_alone)
  expect_identical(row_count(binary), plain)
  expect_identical(row_count(.mixed_data("negbinomial", "poisson")), plain)
  expect_identical(row_count(.mixed_data("poisson", "negbinomial")),
                   means_alone)

  # check_identification() of the data says the same of the planned rows.
  weak <- function(...) {
    paste(utils::capture.output(check_identification(binary, ...)),
          collapse = " ")
  }
  expect_match(weak(agd_likelihood = "binomial2"), "by the row means alone",
               fixed = TRUE)
  expect_false(grepl("by the row means alone", weak(), fixed = TRUE))
  # So does that of a fit, which reads its own likelihood.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(binary, model = "relaxed",
                                       agd_likelihood = "binomial2"))
  expect_match(paste(utils::capture.output(check_identification(fit)),
                     collapse = " "), "by the row means alone", fixed = TRUE)
  expect_error(check_identification(fit, agd_likelihood = "binomial2"),
               "`agd_likelihood` is determined by the fitted object")
  expect_error(check_identification(.mixed_data("poisson", "poisson"),
                                    agd_likelihood = "binomial2"),
               "a likelihood of binary aggregate rows")
})

test_that("binary rows paired with counts weigh patients in the overlap", {
  frames <- .sim_exponential()
  frames$agd <- frames$agd[c(1L, 1L), ]
  frames$agd$n <- c(100, 300)
  frames$agd$r <- c(40, 90)
  frames$agd$fu <- c(2, 1)
  dat <- .mixed_data("poisson", "binomial", frames,
                     rate_row_weights = "exposure")
  study <- unique(dat$agd$data$.study)
  n_int <- dim(dat$integration_points)[2L]
  # Declared "exposure", the model weighs the rows by person-time; the
  # overlap by patients.
  rows <- .agd_population_rows(dat, study, "x1")
  expect_equal(unique(rows$q * n_int), c(200, 300) / 500)
  rows <- .agd_population_rows(dat, study, "x1", moments = FALSE)
  expect_equal(unique(rows$q * n_int), c(100, 300) / 400)
  # Under "patients", the default, both weigh the rows by their patients.
  dat <- .mixed_data("poisson", "binomial", frames)
  for (moments in c(TRUE, FALSE)) {
    rows <- .agd_population_rows(dat, study, "x1", moments = moments)
    expect_equal(unique(rows$q * n_int), c(100, 300) / 400)
  }
})

test_that("check_identification() and mlumr() accept the same links for a pair", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  verdict <- function(expr) {
    tryCatch({
      suppressWarnings(suppressMessages(force(expr)))
      "accepted"
    }, captured_stan_data = function(e) "accepted",
    error = function(e) "refused")
  }
  for (p in list(c("binomial", "poisson"), c("poisson", "binomial"))) {
    two <- .mixed_data(p[1L], p[2L], f, n_int = 16L)
    three <- .rows_data(p[1L], p[2L], merged = FALSE)
    for (lk in c("log", "cloglog", "logit", "probit", "identity")) {
      fit <- verdict(.mixed_capture(two, link = lk))
      label <- paste(c(p, lk), collapse = " ")
      expect_identical(verdict(check_identification(two, verbose = FALSE,
                                                    link = lk)),
                       fit, label = paste("two treatments", label))
      expect_identical(verdict(check_identification(three, verbose = FALSE,
                                                    link = lk,
                                                    model = "relaxed")),
                       fit, label = paste("three treatments", label))
    }
  }
})

test_that("variance-matched rows get one verdict before and after integration", {
  patients <- function(trt, fam) {
    i <- seq_len(60)
    y <- if (fam == "binomial") as.integer((i * 7L) %% 10L < 4L) else
      (i * 7L) %% 5L
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L), y = y, E = 1)
    args <- list(df, "trt", "y", "x", family = fam, study = "study")
    if (fam != "binomial") args$exposure <- "E"
    do.call(set_ipd, args)
  }
  # C is one aggregate row of declared prevalence 0.25: its mean cannot
  # separate C's slope from its intercept, its variance may.
  for (case in list(c("binomial", "binomial2"), c("negbinomial", ""),
                    c("binomial", ""))) {
    fam <- case[1L]
    lik <- if (nzchar(case[2L])) case[2L]
    agd <- data.frame(study = "Trial C", trt = "C", n = 100, r = 40, E = 100,
                      x_mean = 0.25)
    args <- list(agd, "trt", family = fam, outcome_r = "r", outcome_n = "n",
                 cov_means = "x_mean", cov_types = c(x = "binary"),
                 study = "study")
    if (fam != "binomial") args$outcome_E <- "E"
    pre <- suppressMessages(combine_data(
      list(patients("A", fam), patients("B", fam)), do.call(set_agd, args)
    ))
    post <- add_integration(pre, n_int = 64L, verbose = FALSE,
                            x = distr(stats::qbinom, size = 1,
                                      prob = x_mean))
    verdict <- lapply(list(pre = pre, post = post), function(d) {
      out <- suppressWarnings(check_identification(
        d, model = "relaxed", verbose = FALSE, agd_likelihood = lik
      ))
      p <- out$parameters[out$parameters$label %in% "C", ]
      s <- out$sources
      list(p = p, role = s$role[s$parameter == p$parameter &
                                  s$study == "Trial C"])
    })
    label <- paste(case, collapse = " ")
    expect_identical(verdict$pre$p$identified, verdict$post$p$identified,
                     label = label)
    expect_identical(verdict$pre$p$reason, verdict$post$p$reason,
                     label = label)
    if (.agd_rows_match_variance(lik %||% fam)) {
      expect_true(is.na(verdict$pre$p$identified), label = label)
      for (v in verdict) {
        expect_identical(v$role, "row variances", label = label)
        expect_identical(v$p$basis, "aggregate row variances", label = label)
        expect_identical(v$p$n_studies, 1L, label = label)
        expect_true(v$p$caution, label = label)
      }
    } else {
      # The plain binomial row reads its mean alone: C borrows the slope.
      expect_false(verdict$pre$p$identified, label = label)
      expect_identical(verdict$post$role, "borrows", label = label)
    }
  }
})

test_that("a slope no variance-matched row reads is aliased before integration", {
  # A's patients all have x = 0 and A has no aggregate rows, so A's slope is
  # aliased whatever C's negative binomial rows carry. C's rows, of SD 1,
  # may constrain C's slope through their variance; rows of SD 0 cannot.
  patients <- function(trt, x) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt, x = x,
                     y = (i * 7L) %% 5L, E = 1)
    set_ipd(df, "trt", "y", "x", family = "poisson", exposure = "E",
            study = "study")
  }
  verdicts <- function(sd) {
    agd <- set_agd(data.frame(study = "Trial C", trt = "C", n = 100,
                              r = c(45, 50), E = 100, x_mean = c(0.2, 0.25),
                              x_sd = sd),
                   "trt", family = "negbinomial", outcome_n = "n",
                   outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
                   cov_sds = "x_sd", study = "study")
    pre <- suppressWarnings(combine_data(
      list(patients("A", 0), patients("B", ((1:60) %% 11L - 5) / 5)), agd
    ))
    post <- add_integration(pre, n_int = 64L, verbose = FALSE,
                            x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
    lapply(list(pre = pre, post = post), function(d) {
      out <- suppressWarnings(check_identification(d, model = "relaxed",
                                                   verbose = FALSE))
      p <- out$parameters
      s <- out$sources
      list(a = p$identified[p$label %in% "A"],
           c = p$identified[p$label %in% "C"],
           role = s$role[s$label %in% "C" & s$study == "Trial C"])
    })
  }
  for (v in verdicts(1)) {
    expect_false(v$a)
    expect_true(v$c)
  }
  # The rows' means differ, so C's slope is identified either way; with SD 0
  # its rows have no spread to read, before integration as after.
  flat <- verdicts(0)
  expect_identical(flat$pre, flat$post)
  expect_false(flat$pre$a)
})

test_that("follow-up times count only where the covariate varies", {
  patients <- function(trt) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L), y = (i * 7L) %% 5L,
                     E = 1)
    set_ipd(df, "trt", "y", "x", family = "poisson", exposure = "E",
            study = "study")
  }
  rows <- function(x_mean) {
    set_agd(data.frame(study = "Trial C", trt = "C", n = 100,
                       r = c(20L, 35L), fu = c(1, 2), x_mean = x_mean),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_types = c(x = "binary"), study = "study", follow_up = "fu")
  }
  integrate <- function(d) {
    suppressWarnings(add_integration(
      d, n_int = 64L, verbose = FALSE,
      x = distr(stats::qbinom, size = 1, prob = x_mean)
    ))
  }
  sources <- function(d) {
    out <- check_identification(d, model = "relaxed", verbose = FALSE)
    p <- out$parameters
    list(p = p[p$label %in% "C", c("identified", "reason", "basis")],
         role = out$sources$role[out$sources$label %in% "C"])
  }
  # Every realized point of C is 0: the intercept absorbs the slope at both
  # follow-up times, whatever the declared means.
  zero <- integrate(combine_data(list(patients("A"), patients("B")),
                                 rows(c(0.001, 0.002))))
  expect_true(all(zero$integration_points == 0))
  expect_identical(.agd_distinct_profiles(zero), 1L)
  v <- sources(zero)
  expect_false(v$p$identified)
  expect_match(v$p$reason, "integration merged aggregate rows 1 and 2",
               fixed = TRUE)
  expect_identical(v$role, "borrows")
  two <- integrate(suppressMessages(combine_data(patients("A"),
                                                 rows(c(0.001, 0.002)))))
  expect_identical(check_identification(two, verbose = FALSE)$flagged, TRUE)
  # Equal declared means of a covariate that varies: the follow-up times
  # may separate the slope, before integration as after.
  pre <- combine_data(list(patients("A"), patients("B")), rows(c(0.25, 0.25)))
  before <- sources(pre)
  after <- sources(integrate(pre))
  expect_identical(before, after)
  expect_true(is.na(after$p$identified))
  expect_identical(after$role, "follow-up times")
  expect_identical(after$p$basis, "aggregate follow-up times")
})

test_that("a slope is not identified where its points realize one value", {
  patients <- function(trt) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L), z = i %% 3L,
                     y = (i * 7L) %% 5L, E = 1)
    set_ipd(df, "trt", "y", c("x", "z"), family = "poisson", exposure = "E",
            study = "study")
  }
  # Three rows of C with rare binary x and a second covariate fixed within
  # each row at different values: the grids differ through z, while every
  # realized x is 0, so the intercept absorbs C's x slope.
  m <- c(0.001, 0.002, 0.003)
  agd <- set_agd(data.frame(study = "Trial C", trt = "C", n = 10, r = 2,
                            fu = 1:3, x_mean = m, x_sd = sqrt(m * (1 - m)),
                            z_mean = c(0, 1, 3), z_sd = 0),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "z_mean"),
                 cov_sds = c("x_sd", "z_sd"),
                 cov_types = c(x = "binary", z = "continuous"),
                 study = "study", follow_up = "fu")
  d <- suppressWarnings(add_integration(
    combine_data(list(patients("A"), patients("B")), agd), n_int = 64L,
    verbose = FALSE, x = distr(stats::qbinom, size = 1, prob = x_mean),
    z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
  ))
  expect_true(all(d$integration_points[, , 1L] == 0))
  out <- check_identification(d, model = "relaxed", verbose = FALSE)
  p <- out$parameters[out$parameters$label %in% "C", ]
  expect_false(p$identified[p$covariate == "x"])
  expect_match(p$reason[p$covariate == "x"],
               "realize one value of `x` within each intercept", fixed = TRUE)
  expect_identical(p$basis[p$covariate == "x"], "none")
  expect_true(p$identified[p$covariate == "z"])
  s <- out$sources
  expect_identical(s$role[s$label %in% "C" & s$covariate == "x"], "borrows")
})

test_that("every basis beyond the means is reported, for every study", {
  patients <- function(trt) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L), y = (i * 7L) %% 5L,
                     E = 1)
    set_ipd(df, "trt", "y", "x", family = "poisson", exposure = "E",
            study = "study")
  }
  normal_rows <- function(sd, fu, study = "Trial C") {
    set_agd(data.frame(study = study, trt = "C", n = 100, r = c(20L, 35L),
                       fu = fu, x_mean = 0, x_sd = sd),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_sds = "x_sd", study = "study", follow_up = "fu")
  }
  integrate <- function(d) {
    add_integration(d, n_int = 64L, verbose = FALSE,
                    x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
  }
  report <- function(d, ...) {
    out <- check_identification(d, model = "relaxed", verbose = FALSE, ...)
    printed <- paste(utils::capture.output(
      check_identification(d, model = "relaxed", ...)
    ), collapse = " ")
    p <- out$parameters[out$parameters$label %in% "C", ]
    list(p = p[, c("identified", "basis", "n_studies", "studies")],
         role = out$sources$role[out$sources$label %in% "C"],
         printed = gsub("\\s+", " ", printed))
  }
  ipd <- list(patients("A"), patients("B"))
  # A row with no spread fixes the intercept; the other row's spread may
  # then read the slope: not established before integration as after.
  pre <- combine_data(ipd, normal_rows(c(0, 1), c(1, 1)))
  before <- report(pre)
  expect_identical(before$p, report(integrate(pre))$p)
  expect_true(is.na(before$p$identified))
  expect_identical(before$p$basis, "aggregate row distributions")
  expect_identical(before$role, "row distributions")

  # Different spreads and different follow-up times: both bases.
  pre <- combine_data(ipd, normal_rows(c(0.5, 2), c(1, 2)))
  for (v in list(report(pre), report(integrate(pre)))) {
    expect_true(is.na(v$p$identified))
    expect_identical(v$p$basis, paste("aggregate row distributions and",
                                      "aggregate follow-up times"))
    expect_identical(v$role, "row distributions and follow-up times")
    expect_match(v$printed, paste(
      "possibly informed by the differing covariate distributions of",
      "Trial C (agd, 2 rows); possibly informed by the follow-up times of",
      "Trial C (agd, 2 rows)"
    ), fixed = TRUE)
  }

  # One varying grid at times 1 and 2, split between two studies of C that
  # share the treatment's intercept: the time contrast belongs to both.
  split_rows <- set_agd(
    data.frame(study = c("Trial C1", "Trial C2"), trt = "C", n = 100,
               r = c(20L, 35L), fu = c(1, 2), x_mean = 0.25),
    "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
    cov_types = c(x = "binary"), study = "study", follow_up = "fu"
  )
  pre <- combine_data(ipd, split_rows)
  post <- add_integration(pre, n_int = 64L, verbose = FALSE,
                          x = distr(stats::qbinom, size = 1, prob = x_mean))
  for (d in list(pre, post)) {
    v <- report(d, intercepts = "treatment")
    expect_true(is.na(v$p$identified))
    expect_identical(v$p$basis, "aggregate follow-up times")
    expect_identical(v$p$n_studies, 2L)
    expect_identical(v$role, rep("follow-up times", 2L))
    expect_match(v$printed, paste(
      "possibly informed by the follow-up times of Trial C1 (agd, 1 row),",
      "Trial C2 (agd, 1 row)"
    ), fixed = TRUE)
    expect_no_match(v$printed, "borrowed by Trial C", fixed = TRUE)
  }
})

test_that("binary rows paired with counts differ by their follow-up time", {
  patients <- function(trt) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L), y = (i * 7L) %% 5L,
                     E = 1)
    set_ipd(df, "trt", "y", "x", family = "poisson", exposure = "E",
            study = "study")
  }
  # Three rows of C on one covariate grid, followed for 1, 2 and 3 years:
  # 1 - mean(exp(-t * rate)) gives three constraints on C's intercept and
  # slope, so the rows are three distinct summaries.
  rows <- function(fu) {
    set_agd(data.frame(study = "Trial C", trt = "C", n = 100,
                       r = c(25L, 40L, 50L), fu = fu, x_mean = 0.25),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_types = c(x = "binary"), study = "study", follow_up = "fu")
  }
  integrate <- function(d) {
    add_integration(d, n_int = 64L, verbose = FALSE,
                    x = distr(stats::qbinom, size = 1, prob = x_mean))
  }
  timed <- integrate(combine_data(list(patients("A"), patients("B")),
                                  rows(c(1, 2, 3))))
  expect_identical(.agd_distinct_profiles(timed), 3L)
  v <- .rows_verdict(timed)
  expect_true(is.na(v$row$identified))
  expect_match(v$row$reason, "differing integration points or follow-up times",
               fixed = TRUE)
  expect_null(v$error)
  expect_false(is.null(v$fit))
  # One follow-up time: one summary, as before.
  same <- integrate(combine_data(list(patients("A"), patients("B")),
                                 rows(c(2, 2, 2))))
  expect_identical(.agd_distinct_profiles(same), 1L)
  expect_false(.rows_verdict(same)$row$identified)

  # The two-treatment check counts the rows the same way.
  two <- integrate(suppressMessages(combine_data(patients("A"),
                                                 rows(c(1, 2, 3)))))
  expect_identical(check_identification(two, verbose = FALSE)$n_distinct, 3L)
  one <- integrate(suppressMessages(combine_data(patients("A"),
                                                 rows(c(2, 2, 2)))))
  expect_identical(check_identification(one, verbose = FALSE)$n_distinct, 1L)

  # Count rows that differ only in exposure constrain the rate alike.
  bin <- function(trt) {
    i <- seq_len(60)
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = as.integer(i %% 4L == 0L),
                     y = as.integer((i * 7L) %% 10L < 4L), fu = 1)
    set_ipd(df, "trt", "y", "x", study = "study", follow_up = "fu")
  }
  counts <- set_agd(data.frame(study = "Trial C", trt = "C",
                               r = c(25L, 40L, 50L), E = c(100, 200, 300),
                               x_mean = 0.25),
                    "trt", family = "poisson", outcome_r = "r",
                    outcome_E = "E", cov_means = "x_mean",
                    cov_types = c(x = "binary"), study = "study",
                    rate_row_weights = "exposure")
  d <- integrate(combine_data(list(bin("A"), bin("B")), counts))
  expect_identical(.agd_distinct_profiles(d), 1L)
})

test_that("a network without aggregate rows gets its table", {
  dat <- combine_data(ipd = list(.net_ipd("A", "S1", 30),
                                 .net_ipd("B", "S2", 20, shift = 0.3)))
  plain <- check_identification(dat, verbose = FALSE, model = "relaxed")
  expect_true(all(plain$parameters$identified))
  expect_identical(unique(plain$parameters$basis), "patient-level")
  expect_identical(
    check_identification(dat, verbose = FALSE, model = "relaxed",
                         agd_likelihood = "binomial2")$parameters,
    plain$parameters
  )
})

test_that("paired two-parameter rows at two times have both bases", {
  # The basis is a set: rows that match their variance and are read at
  # follow-up times 1 and 3 over one varying grid inform the slope both ways.
  set.seed(2026)
  pat <- function(trt) {
    x <- rep(c(-1, 0, 1), 8)
    set_ipd(data.frame(study = paste("Trial", trt), trt = trt, x = x,
                       n = rpois(24, 2), t = 1),
            "trt", "n", "x", family = "poisson", exposure = "t",
            study = "study")
  }
  agd <- set_agd(data.frame(study = "Trial C", trt = "C", n = 50,
                            r = c(10, 20), fu = c(1, 3), x_mean = 0,
                            x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study",
                 follow_up = "fu")
  d <- suppressWarnings(add_integration(
    combine_data(list(pat("A"), pat("B")), agd), n_int = 32L,
    verbose = FALSE, x = distr(qnorm, mean = x_mean, sd = x_sd)
  ))
  basis <- function(lik) {
    p <- check_identification(d, verbose = FALSE, model = "relaxed",
                              relax = "x", agd_likelihood = lik)$parameters
    p$basis[p$label == "C"]
  }
  expect_identical(basis(NULL), "aggregate follow-up times")
  expect_identical(basis("binomial2"),
                   "aggregate row variances and aggregate follow-up times")
})
