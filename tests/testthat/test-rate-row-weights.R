# The weights of the aggregate rows of a count population in its estimands:
# the declaration of set_agd() (`rate_row_weights`), the Stan field
# `agd_target_weight`, which only the generated quantities read, and the R
# readers that weigh the rows as the program did.

test_that("every count fit sends the weights its estimands read", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  pairs <- list(c("poisson", "poisson"), c("negbinomial", "negbinomial"),
                c("binomial", "poisson"), c("poisson", "binomial"),
                c("poisson", "negbinomial"), c("negbinomial", "poisson"))
  for (p in pairs) {
    info <- paste(p, collapse = " / ")
    sd <- suppressMessages(.mixed_capture(
      .mixed_data(p[[1L]], p[[2L]], f, rate_row_weights = "exposure")
    )$stan_data)
    expect_identical(sd$agd_target_weight, sd$E_agd, info = info)
    # One row keeps its dimension, which rstan needs for an array.
    expect_identical(dim(sd$agd_target_weight), 1L, info = info)
    # Under "patients" one row weighs its patients, or one when their number
    # is unknown (Poisson rows here give none); one row's weight cancels.
    pat <- suppressMessages(
      .mixed_capture(.mixed_data(p[[1L]], p[[2L]], f))$stan_data
    )
    expect_identical(as.numeric(pat$agd_target_weight),
                     if (p[[2L]] == "poisson") 1 else 60, info = info)
    expect_identical(dim(pat$agd_target_weight), 1L, info = info)
    # Nothing else moves, the covariate center included.
    keep <- setdiff(names(sd), "agd_target_weight")
    expect_identical(pat[keep], sd[keep], info = info)
  }
  # Binary data alone send none.
  sd <- .mixed_capture(.mixed_data("binomial", "binomial", f))$stan_data
  expect_length(sd$agd_target_weight, 0L)
})

test_that("rows of a count population are weighted by the field sent", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(.sim_strata("poisson")$data,
                                       model = "spfa"))
  sd <- fit$stan_data
  expect_identical(sd$agd_target_weight, sd$E_agd)
  pops <- fit$layout$populations
  pop <- pops$pop[pops$label == "S2"]
  rows <- which(fit$layout$pop_agd == pop)
  expect_length(rows, 2L)
  n_int <- sd$n_int
  share <- function(w) c(sum(w[seq_len(n_int)]), sum(w[n_int + seq_len(n_int)]))
  E <- as.numeric(sd$E_agd[rows])
  expect_equal(share(mlumr:::.target_rows(fit, pop)$w), E / sum(E),
               tolerance = 1e-14)
  # The weights are read from the field, not from the exposures.
  fit$stan_data$agd_target_weight[rows] <- c(1, 3)
  expect_equal(share(mlumr:::.target_rows(fit, pop)$w), c(0.25, 0.75),
               tolerance = 1e-14)
})

test_that("a count fit made without target weights is read with its exposures", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(.sim_strata("poisson")$data,
                                       model = "spfa"))
  pops <- fit$layout$populations
  pop <- pops$pop[pops$label == "S2"]
  rows <- which(fit$layout$pop_agd == pop)
  now <- mlumr:::.target_rows(fit, pop)
  fit$stan_data$agd_target_weight <- NULL
  legacy <- mlumr:::.target_rows(fit, pop)
  expect_identical(legacy, now)
  # Not the equal weights a fit without any weight field falls back to.
  n_int <- fit$stan_data$n_int
  E <- as.numeric(fit$stan_data$E_agd[rows])
  expect_equal(sum(legacy$w[seq_len(n_int)]), E[[1L]] / sum(E),
               tolerance = 1e-14)
  expect_false(isTRUE(all.equal(E[[1L]] / sum(E), 0.5)))
})

# ---- the declaration ---------------------------------------------------------

# Two count rows of one study: patients 10 and 10, exposures 5 and 20.
.two_count_rows <- data.frame(trt = "B", study = "S2", n = c(10, 10),
                              r = c(3, 5), E = c(5, 20), x_mean = c(0.2, 0.6),
                              x_sd = 1)
.count_agd <- function(df = .two_count_rows, ..., n = "n") {
  set_agd(df, "trt", family = "poisson", outcome_r = "r", outcome_E = "E",
          outcome_n = n, cov_means = "x_mean", cov_sds = "x_sd",
          study = "study", ...)
}
.count_ipd <- function(trt = "A", study = "S1") {
  set_ipd(data.frame(trt = trt, study = study, y = c(0, 2, 1, 0, 3, 1),
                     x = c(-0.5, 0.1, 0.4, 0.9, -0.2, 0.3), E = 1),
          "trt", "y", "x", family = "poisson", exposure = "E",
          study = "study")
}

test_that("set_agd() stores the declared weighting with every row", {
  expect_identical(.count_agd()$data$.rate_row_weights,
                   c("patients", "patients"))
  expect_identical(.count_agd(rate_row_weights = "exposure")$data$.rate_row_weights,
                   c("exposure", "exposure"))
  expect_identical(.count_agd(rate_row_weights = "exp")$data$.rate_row_weights,
                   c("exposure", "exposure"))
  nb <- set_agd(.two_count_rows, "trt", family = "negbinomial",
                outcome_n = "n", outcome_r = "r", outcome_E = "E",
                cov_means = "x_mean", cov_sds = "x_sd")
  expect_identical(nb$data$.rate_row_weights, c("patients", "patients"))
  # Binary rows with a follow-up time are fitted with counts.
  timed <- set_agd(.two_count_rows, "trt", outcome_n = "n", outcome_r = "r",
                   follow_up = "E", cov_means = "x_mean",
                   rate_row_weights = "exposure")
  expect_identical(timed$data$.rate_row_weights, c("exposure", "exposure"))
  expect_error(.count_agd(rate_row_weights = "rows"), "should be one of")
  expect_error(.count_agd(rate_row_weights = NA_character_),
               "must be \"patients\" or \"exposure\"", fixed = TRUE)
})

test_that("rate_row_weights is refused where it means nothing", {
  msg <- "`rate_row_weights` weighs the aggregate rows of a population of counts"
  expect_error(set_agd(.two_count_rows, "trt", outcome_n = "n",
                       outcome_r = "r", cov_means = "x_mean",
                       rate_row_weights = "patients"),
               paste0(msg, ", or of binary rows declared with `follow_up`; ",
                      "these data are family = \"binomial\" without ",
                      "`follow_up`. Leave it out."), fixed = TRUE)
  expect_error(set_agd(transform(.two_count_rows, se = 0.1), "trt",
                       family = "normal", outcome_n = "n",
                       outcome_mean = "r", outcome_se = "se",
                       cov_means = "x_mean", rate_row_weights = "exposure"),
               "these data are family = \"normal\". Leave it out.",
               fixed = TRUE)
  # Left out, it is not stored for data it means nothing for.
  bin <- set_agd(.two_count_rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean")
  expect_null(bin$data$.rate_row_weights)
})

test_that("a Poisson row of its own study may leave its size missing", {
  df <- transform(.two_count_rows, study = c("S2", "S3"), n = c(NA, 10))
  agd <- .count_agd(df)
  expect_identical(agd$data$.n, c(NA, 10))
  # Sizes missing in every row are sizes not given.
  none <- .count_agd(transform(df, n = NA_real_))
  expect_null(none$data$.n)
  # Rows of one study still need theirs.
  expect_error(.count_agd(transform(.two_count_rows, n = c(NA, 10))),
               "`outcome_n`")
  # The negative binomial reads every size.
  expect_error(set_agd(df, "trt", family = "negbinomial", outcome_n = "n",
                       outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
                       study = "study"), "`outcome_n`")
})

test_that("a population of several rows without their sizes is refused", {
  no_n <- .count_agd(n = NULL)
  # Two-treatment data: every aggregate row is the comparator population,
  # whatever its study label.
  expect_error(
    combine_data(.count_ipd(), no_n),
    paste0("The rates of the comparator population (B) are standardized to ",
           "its patients (rate_row_weights = \"patients\", the default), ",
           "which needs `outcome_n` for each of its 2 aggregate rows; 2 have ",
           "none. Give `outcome_n` for every row; or declare ",
           "rate_row_weights = \"exposure\" in set_agd() to weigh the rows ",
           "by their exposures; or, if the rows are separate studies and not ",
           "strata of one, supply them as separate sources in combine_data()."),
    fixed = TRUE
  )
  split <- .count_agd(transform(.two_count_rows, study = c("S2", "S3"),
                                n = c(NA, 10)))
  expect_error(combine_data(.count_ipd(), split),
               "for each of its 2 aggregate rows; 1 has none.", fixed = TRUE)
  # Data with more studies: a population is a study, and one row of unknown
  # size is a population of its own.
  net <- suppressMessages(combine_data(
    list(.count_ipd(), .count_ipd("C", "S4")), split
  ))
  expect_identical(net$agd$data$.rate_row_weights, c("patients", "patients"))
  expect_error(
    suppressMessages(combine_data(list(.count_ipd(), .count_ipd("C", "S4")),
                                  no_n)),
    "The rates of study S2 are standardized to its patients", fixed = TRUE
  )
  # The ways out: sizes, or the exposures by name.
  expect_no_error(combine_data(.count_ipd(), .count_agd()))
  expect_no_error(combine_data(.count_ipd(),
                               .count_agd(n = NULL,
                                          rate_row_weights = "exposure")))
})

test_that("the rows of one population carry one declaration", {
  one <- .count_agd(.two_count_rows[1L, ])
  other <- .count_agd(.two_count_rows[2L, ], rate_row_weights = "exposure")
  rows <- rbind(one$data, other$data)
  expect_error(
    mlumr:::.rate_target_weights(rows, c(1L, 1L), c("study S2", "study S2")),
    paste0("The aggregate rows of study S2 declare both rate_row_weights = ",
           "\"patients\" and rate_row_weights = \"exposure\". The rows of one ",
           "population are weighted one way: declare one choice for all of ",
           "them in set_agd()."),
    fixed = TRUE
  )
  # Different populations may differ.
  expect_identical(
    mlumr:::.rate_target_weights(rows, 1:2, c("study S2", "study S3")),
    c(10, 20)
  )
})

test_that("the resolver turns the declaration into the rows' weights", {
  rows <- .count_agd()$data
  pop <- c(1L, 1L)
  what <- rep("study S2", 2L)
  expect_identical(mlumr:::.rate_target_weights(rows, pop, what), c(10, 10))
  rows$.rate_row_weights <- "exposure"
  expect_identical(mlumr:::.rate_target_weights(rows, pop, what), c(5, 20))
  # Rows without a stored declaration read as "exposure", whatever their
  # sizes: nothing is guessed from outcome_n.
  rows$.rate_row_weights <- NULL
  expect_identical(mlumr:::.rate_target_weights(rows, pop, what), c(5, 20))
  rows$.rate_row_weights <- c(NA, NA)
  expect_identical(mlumr:::.rate_target_weights(rows, pop, what), c(5, 20))
  # A population of one row of unknown size weighs one.
  one <- .count_agd(transform(.two_count_rows[1L, ], n = NA), n = NULL)$data
  expect_identical(mlumr:::.rate_target_weights(one, 1L, "study S2"), 1)
  # Binary rows fitted with counts: n under "patients", n t under
  # "exposure".
  timed <- transform(.two_count_rows, fu = c(1, 3))
  bin <- function(w) {
    set_agd(timed, "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
            cov_means = "x_mean", rate_row_weights = w)$data
  }
  expect_identical(mlumr:::.rate_target_weights(bin("patients"), pop, what,
                                                timed = TRUE), c(10, 10))
  expect_identical(mlumr:::.rate_target_weights(bin("exposure"), pop, what,
                                                timed = TRUE), c(10, 30))
})

test_that("the declaration survives the paths that rebuild the rows", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  sim <- .sim_strata("poisson", outcome_n = TRUE, weights = "exposure")
  # Network stacking keeps it.
  expect_identical(unique(sim$data$agd$data$.rate_row_weights), "exposure")
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa"))
  sd <- fit$stan_data
  expect_identical(sd$agd_target_weight, sd$E_agd)
  # The refits of prior_sensitivity() and integration_sensitivity() read the
  # same rows.
  env$stan_data <- NULL
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 2,
                                     verbose = FALSE,
                                     estimand = list(population = "S2")))
  expect_identical(env$stan_data$agd_target_weight, sd$agd_target_weight)
  env$stan_data <- NULL
  suppressWarnings(integration_sensitivity(fit, cor_scale = 1,
                                           verbose = FALSE,
                                           estimand = list(population = "S2")))
  expect_identical(env$stan_data$agd_target_weight, sd$agd_target_weight)
  # Strata of a row keep it beside them.
  strata <- .sim_strata("poisson", outcome_n = TRUE, strata = TRUE,
                        weights = "exposure")
  expect_identical(unique(strata$data$agd$data$.rate_row_weights), "exposure")
  # So does the default, which is stored too.
  pat <- .sim_strata("poisson", outcome_n = TRUE)
  expect_identical(unique(pat$data$agd$data$.rate_row_weights), "patients")
})

test_that("a fit stores and shows the weighting of its count populations", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(
    .sim_strata("poisson", outcome_n = TRUE)$data, model = "spfa"
  ))
  tab <- fit$rate_row_weights
  # S2 (60 and 180 patients, exposures 50 and 260) and S6 (90 and 140,
  # exposures 60 and 170); S5 holds the rows of two arms.
  expect_identical(tab$population, c("S2", "S5", "S6"))
  expect_identical(tab$rows, c(2L, 2L, 2L))
  expect_identical(unique(tab$weighting), "patients")
  gap <- function(n, E) sum(abs(n / sum(n) - E / sum(E))) / 2
  expect_equal(tab$discrepancy,
               c(gap(c(60, 180), c(50, 260)), gap(c(120, 200), c(100, 210)),
                 gap(c(90, 140), c(60, 170))), tolerance = 1e-15)
  out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out, "Rates of aggregate count populations of several rows",
               fixed = TRUE)
  expect_match(out, "patients", fixed = TRUE)
  # A fit made before the declaration existed reads its rows as "exposure".
  old <- fit
  old$rate_row_weights <- NULL
  old$data$agd$data$.rate_row_weights <- NULL
  legacy <- mlumr:::.fit_rate_row_table(old)
  expect_identical(unique(legacy$weighting), "exposure")
  expect_equal(legacy$discrepancy, tab$discrepancy, tolerance = 1e-15)
  # Populations of one row are not listed, and a fit without any prints as
  # before.
  one <- suppressWarnings(.several_fit(.sim_several("poisson")$data,
                                       model = "spfa"))
  expect_null(one$rate_row_weights)
})

test_that("estimands of a fit's own populations carry the weighting", {
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", outcome_n = TRUE))
  tab <- fit$rate_row_weights
  s2 <- tab[tab$population == "S2", , drop = FALSE]
  pred <- predict(fit, population = "S2")
  expect_identical(attr(pred, "rate_row_weights"), s2)
  expect_output(print(pred), "Rates of aggregate count populations",
                fixed = TRUE)
  eff <- marginal_effects(fit, population = "S2")
  expect_identical(attr(eff, "rate_row_weights"), s2)
  expect_output(print(eff), "discrepancy", fixed = TRUE)
  # Draws are not labeled; a newdata target has no aggregate rows.
  expect_null(attr(predict(fit, population = "S2", summary = FALSE),
                   "rate_row_weights"))
})

test_that("compare_populations() shows the weighting of count studies", {
  integrate <- function(agd) {
    add_integration(combine_data(.count_ipd(), agd), n_int = 16L,
                    verbose = FALSE,
                    x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
  }
  res <- compare_populations(integrate(.count_agd()), method = "euclidean")
  tab <- attr(res, "rate_row_weights")
  expect_identical(tab$population, "S2")
  expect_identical(tab$weighting, "patients")
  # Patient shares 1/2 and 1/2, exposure shares 1/5 and 4/5.
  expect_equal(tab$discrepancy, 0.3, tolerance = 1e-15)
  expect_output(print(res), "patients +0.300")
  exposure <- compare_populations(
    integrate(.count_agd(rate_row_weights = "exposure")), method = "euclidean"
  )
  expect_identical(attr(exposure, "rate_row_weights")$weighting, "exposure")
  # A study of one row is not listed.
  one <- compare_populations(integrate(.count_agd(.two_count_rows[1L, ])),
                             method = "euclidean")
  expect_null(attr(one, "rate_row_weights"))
})

test_that("the weighting moves the target weights and nothing else", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit_of <- function(weights) {
    sim <- .sim_strata("poisson", outcome_n = TRUE, weights = weights)
    suppressWarnings(.several_fit(sim$data, model = "relaxed"))$stan_data
  }
  pat <- fit_of("patients")
  exp <- fit_of("exposure")
  # Unequal patient and exposure shares in S2 and S6.
  expect_false(isTRUE(all.equal(pat$agd_target_weight,
                                exp$agd_target_weight)))
  # The covariate center, the design and every other input are the same.
  keep <- setdiff(names(pat), "agd_target_weight")
  expect_identical(pat[keep], exp[keep])
  expect_identical(pat$cov_center, exp$cov_center)
})

test_that("strata of a row do not stand for its size", {
  # The size is read from outcome_n alone, as for normal rows: complete
  # strata counts of every row still leave a population of several Poisson
  # rows without the sizes "patients" needs.
  agd <- .count_agd(n = NULL)
  agd <- suppressWarnings(set_strata(agd, data.frame(
    row = c(1, 1, 2, 2), x = c(-0.5, 0.5, 0, 1), count = c(4, 6, 3, 7)
  )))
  expect_error(combine_data(.count_ipd(), agd),
               "needs `outcome_n` for each of its 2 aggregate rows",
               fixed = TRUE)
})

test_that("a study of one Poisson row of unknown size weighs one", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  df <- transform(.two_count_rows, study = c("S2", "S3"), trt = c("B", "C"),
                  n = c(NA, 10))
  dat <- add_integration(
    suppressMessages(combine_data(list(.count_ipd()), .count_agd(df))),
    n_int = 16L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  )
  expect_no_error(summary(dat))
  fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
  expect_identical(as.numeric(fit$stan_data$agd_target_weight), c(1, 10))
  expect_null(fit$rate_row_weights)
})

test_that("a result names only the weighting of the populations it holds", {
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", outcome_n = TRUE))
  # S1 is a patient-level study.
  expect_null(attr(predict(fit, population = "S1"), "rate_row_weights"))
  s2 <- attr(predict(fit, population = "S2"), "rate_row_weights")
  expect_identical(s2$population, "S2")
})
