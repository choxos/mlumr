# check_identification() on data and fits with more than two treatments or
# studies: which studies inform each slope parameter and which only borrow
# it, the aggregate row geometry where aggregate rows alone inform a slope
# group, and a relaxed fit's slopes as a prognostic slope plus interactions.

.sources_quiet <- function(...) check_identification(..., verbose = FALSE)

.role_of <- function(out, parameter, study) {
  s <- out$sources
  s$role[s$parameter == parameter & s$study == study]
}

# A relaxed fit of the second shape with the backend replaced; its draws are
# then set by hand. Group k1 holds A, group k2 holds B and C; x1 is relaxed.
.sources_fit <- function(data, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  suppressWarnings(.several_fit(data, ...))
}

.sources_draws <- function(fit, n = 5L, offset = 0) {
  d <- fit$draws[rep(1L, n), , drop = FALSE]
  d[] <- lapply(seq_along(d), function(i) i / 10 + offset + (seq_len(n))^2)
  d
}

test_that("the role of a study follows the intercepts", {
  sim <- .sim_several("binomial", "study")
  out <- .sources_quiet(sim$data, model = "spfa")
  expect_named(out, c("shape", "model", "intercepts", "parameters", "sources",
                      "geometry", "deficient_sets", "symmetries",
                      "allow_unidentified"))
  expect_identical(out$shape, "network")
  for (p in 1:2) {
    expect_identical(.role_of(out, p, "S1"), "within-study")
    expect_identical(.role_of(out, p, "S3"), "within-study")
    for (s in c("S2", "S4", "S5", "S6")) {
      expect_identical(.role_of(out, p, s), "borrows")
    }
  }
  expect_identical(out$parameters$basis, rep("patient-level", 2L))
  expect_identical(out$parameters$studies, rep("S1, S3", 2L))
  # Shared slopes resting on the patient-level studies are the design of the
  # method, not a caution.
  expect_false(any(out$parameters$caution))

  # Under treatment intercepts a single-row study shares its treatment's
  # intercept, so it informs the slopes through its difference from the
  # treatment's other studies.
  tr <- .sources_quiet(sim$data, model = "relaxed", intercepts = "treatment")
  c_par <- tr$parameters$parameter[tr$parameters$label == "C"]
  for (p in c_par) {
    expect_identical(.role_of(tr, p, "S5"), "between-study")
    expect_identical(.role_of(tr, p, "S6"), "between-study")
  }
  expect_true(all(tr$parameters$between_study_only[c_par]))
  expect_true(all(tr$parameters$caution[c_par]))
  expect_identical(tr$parameters$basis[c_par], rep("aggregate rows", 2L))
  a_par <- tr$parameters$parameter[tr$parameters$label == "A"]
  expect_identical(.role_of(tr, a_par[[1L]], "S2"), "between-study")
  expect_identical(.role_of(tr, a_par[[1L]], "S1"), "within-study")

  # Hierarchical intercepts are judged as one fixed intercept per study.
  hier <- .sim_several("binomial", "hierarchical", per_trt = 3L)
  hi <- .sources_quiet(hier$data, model = "spfa", intercepts = "hierarchical")
  expect_identical(.role_of(hi, 1L, "S7"), "borrows")
})

test_that("a relaxed group on one aggregate study is named and cautioned", {
  out <- .sources_quiet(.net_data(), model = "relaxed")
  par <- out$parameters
  c_par <- par[par$label %in% "C", ]
  expect_identical(c_par$basis, rep("aggregate rows", 2L))
  expect_identical(c_par$n_studies, c(1L, 1L))
  expect_identical(c_par$studies, c("S3", "S3"))
  expect_true(all(c_par$caution))
  expect_identical(.role_of(out, c_par$parameter[[1L]], "S3"),
                   "within-study")
  expect_identical(out$geometry$label, "C")
  expect_identical(out$geometry$n_needed, 2L)
  expect_identical(c_par$geometry, rep("DESCRIPTIVE ONLY", 2L))
  printed <- utils::capture.output(check_identification(.net_data(),
                                                        model = "relaxed"))
  expect_true(any(grepl("CAUTION: this slope rests on a single study and on",
                        printed, fixed = TRUE)))
  expect_true(any(grepl("Aggregate rows of group C", printed, fixed = TRUE)))

  # The layout mlumr() refuses is reported, with the reason, not stopped.
  one <- .sources_quiet(.net_data(c_rows = 1L), model = "relaxed")
  bad <- one$parameters[one$parameters$label %in% "C", ]
  expect_false(any(bad$identified))
  expect_identical(bad$basis, rep("none", 2L))
  expect_match(bad$reason, "single row")
  expect_error(mlumr:::.build_layout(.net_data(c_rows = 1L),
                                     model = "relaxed"),
               "do not identify")
})

test_that("with one aggregate intercept the geometry is the two-treatment one", {
  d <- .net_distr()
  classic <- .net_integrate(
    combine_data(.net_ipd("A", "S1", 30), .net_agd(.net_c_rows(3L))),
    x1 = d$x1, x2 = d$x2
  )
  network <- .net_integrate(
    combine_data(ipd = list(.net_ipd("A", "S1", 30)),
                 agd = list(.net_agd(.net_c_rows(3L)),
                            .net_agd(.net_agd_frame("A", "S5", 0.2, 0.4)))),
    x1 = d$x1, x2 = d$x2
  )
  ref <- check_identification(classic, verbose = FALSE)
  geo <- .sources_quiet(network, model = "relaxed")$geometry
  expect_identical(nrow(geo), 1L)
  expect_equal(geo$cond_inv, ref$cond_inv, tolerance = 1e-12)
  expect_equal(geo$eff_dim, ref$eff_dim, tolerance = 1e-12)
  expect_equal(geo$spread, ref$spread, tolerance = 1e-12)
  expect_identical(geo$n_rows, ref$n_rows)
  expect_identical(geo$n_distinct, ref$n_distinct)
  # Rows beyond the intercept against the parameters is the K + 1 rule.
  expect_identical(geo$n_needed + geo$n_intercepts, ref$n_rows_needed)
  expect_identical(geo$diagnostic_scope, ref$diagnostic_scope)
})

test_that("the geometry flags apply to the normal identity link only", {
  dat <- .net_data()
  dat$family <- "normal"
  ident <- .sources_quiet(dat, model = "relaxed", link = "identity")
  expect_identical(ident$geometry$diagnostic_scope, "identity")
  expect_false(is.na(ident$geometry$flagged))
  logl <- .sources_quiet(dat, model = "relaxed", link = "log")
  expect_identical(logl$geometry$diagnostic_scope, "descriptive")
  expect_true(is.na(logl$geometry$flagged))
  # Two rows in one intercept leave one constraint for two slopes.
  two <- .net_data(c_rows = 2L)
  two$family <- "normal"
  weak <- .sources_quiet(two, model = "relaxed", link = "identity")
  expect_identical(weak$geometry$verdict, "WEAK: too few rows")
  expect_true(weak$geometry$flagged)
})

test_that("the relaxed slopes are a prognostic slope plus interactions", {
  sim <- .sim_several("binomial", "study")
  fit <- .sources_fit(sim$data, model = "relaxed", relax = "x1",
                      slope_class = c(A = "k1", B = "k2", C = "k2"))
  fit$draws <- .sources_draws(fit)
  out <- .sources_quiet(fit)
  tab <- out$interactions
  expect_identical(out$reference, "A")
  expect_identical(attr(tab, "reference_group"), "k1")
  # x1 is relaxed: a prognostic row and k2 minus k1. x2 is shared: a
  # prognostic row only.
  expect_identical(tab$covariate, c("x1", "x1", "x2"))
  expect_identical(tab$term, c("prognostic", "interaction", "prognostic"))
  expect_identical(tab$contrast, c("k1", "k2 minus k1", "k1"))
  expect_identical(tab$treatments, c("A", "B, C", "A"))
  hand <- fit$draws[["beta[2,1]"]] - fit$draws[["beta[1,1]"]]
  expect_equal(tab$mean[[2L]], mean(hand), tolerance = 1e-12)
  expect_equal(tab$sd[[2L]], stats::sd(hand), tolerance = 1e-12)
  expect_equal(tab$q2.5[[2L]], unname(stats::quantile(hand, 0.025)),
               tolerance = 1e-12)
  expect_equal(tab$mean[[1L]], mean(fit$draws[["beta[1,1]"]]),
               tolerance = 1e-12)
  expect_true(all(tab$identified))
  expect_identical(tab$basis, rep("patient-level", 3L))
  expect_identical(tab$single_study, c(TRUE, TRUE, FALSE))

  # Another reference turns the sign of the interaction.
  flip <- .sources_quiet(fit, reference = "C")$interactions
  expect_identical(flip$contrast, c("k2", "k1 minus k2", "k2"))
  expect_equal(flip$mean[[2L]], -tab$mean[[2L]], tolerance = 1e-12)

  printed <- utils::capture.output(check_identification(fit))
  expect_true(any(grepl(
    "Prognostic slopes and interactions (reference treatment A, slope group k1)",
    printed, fixed = TRUE
  )))
  expect_true(any(grepl("an interaction is a group's slope minus the",
                        printed, fixed = TRUE)))
  expect_true(any(grepl("k2 minus k1", printed, fixed = TRUE)))
  expect_false(any(grepl("the slopes of A", printed, fixed = TRUE)))
  # A treatment in the reference's class has no rows, and the print says so.
  printed <- utils::capture.output(check_identification(fit, reference = "C"))
  expect_true(any(grepl("(reference treatment C, slope group k2)", printed,
                        fixed = TRUE)))
  expect_true(any(grepl(paste("B shares the slopes of C (slope group k2), so",
                              "it has no interaction rows."),
                        paste(printed, collapse = " "), fixed = TRUE)))
})

test_that("an aggregate side makes the interaction aggregate", {
  dat <- .net_integrate(.net_data(), x1 = .net_distr()$x1,
                        x2 = .net_distr()$x2)
  fit <- .sources_fit(dat, model = "relaxed")
  fit$draws <- .sources_draws(fit)
  tab <- .sources_quiet(fit)$interactions
  printed <- utils::capture.output(check_identification(fit))
  # Without classes the reference group is the reference treatment.
  expect_true(any(grepl("(reference treatment A);", printed, fixed = TRUE)))
  expect_false(any(grepl("shares the slopes", printed, fixed = TRUE)))
  c_rows <- tab$contrast == "C minus A"
  expect_identical(sum(c_rows), 2L)
  expect_identical(tab$basis[c_rows], rep("aggregate rows", 2L))
  expect_identical(tab$geometry[c_rows], rep("DESCRIPTIVE ONLY", 2L))
  expect_identical(tab$studies[c_rows], rep("C: S3; A: S1", 2L))
})

test_that("a shared-slope fit reports its sources and no interactions", {
  sim <- .sim_several("binomial", "study")
  fit <- .sources_fit(sim$data, model = "spfa")
  out <- .sources_quiet(fit)
  expect_null(out$interactions)
  expect_identical(out$parameters$basis, rep("patient-level", 2L))
  expect_error(check_identification(fit, reference = "A"),
               "this fit shares its slopes")
})

test_that("a fit to imputed data mixes the interactions over imputations", {
  fit <- .sources_fit(.several_imputed(), model = "relaxed", relax = "x1",
                      slope_class = c(A = "k1", B = "k2", C = "k2"))
  expect_s3_class(fit, "mlumr_mi_fit")
  for (k in seq_along(fit$fits)) {
    fit$fits[[k]]$draws <- .sources_draws(fit$fits[[k]], offset = 10 * k)
  }
  out <- .sources_quiet(fit)
  expect_identical(out$imputations_differing, integer(0))
  tab <- out$interactions
  hand <- unlist(lapply(fit$fits, function(f) {
    f$draws[["beta[2,1]"]] - f$draws[["beta[1,1]"]]
  }))
  row <- tab$contrast == "k2 minus k1"
  expect_equal(tab$mean[row], mean(hand), tolerance = 1e-12)
  expect_true(all(c("between_var", "between_share") %in% names(tab)))
  one <- .sources_quiet(fit$fits[[1L]])
  expect_identical(out$parameters, one$parameters)
  expect_identical(out$sources, one$sources)
})

test_that("the arguments of the second shape are checked", {
  sim <- .sim_several("binomial", "study")
  expect_error(check_identification(sim$data),
               paste("Data with more than two treatments or more than two",
                     "sources need `model`"),
               fixed = TRUE)
  expect_error(check_identification(sim$data, model = "spfa",
                                    reference = "A"),
               "data have no posterior")
  expect_error(check_identification(sim$data, model = "spfa",
                                    slope_class = c(A = "a", B = "a",
                                                    C = "c")),
               "`slope_class` groups the slopes of model = \"relaxed\"",
               fixed = TRUE)
  fit <- .sources_fit(sim$data, model = "spfa")
  expect_error(check_identification(fit, model = "relaxed", link = "logit"),
               "`link` and `model` are determined by the fitted object",
               fixed = TRUE)
  relaxed <- .sources_fit(sim$data, model = "relaxed", relax = "x1",
                          slope_class = c(A = "k1", B = "k2", C = "k2"))
  expect_error(check_identification(relaxed, reference = "D"),
               "`reference` must be one treatment label: A, B, C.",
               fixed = TRUE)
  # Two-treatment data and fits take none of them.
  expect_error(check_identification(.net_classic(), model = "relaxed",
                                    relax = "x1"),
               "`model` and `relax` apply to data with more than two",
               fixed = TRUE)
  # Aggregate data alone are read like any other: here study C's three rows
  # inform its slopes and study B's one row is absorbed by its intercept.
  agd_only <- combine_data(agd = list(
    .net_agd(.net_c_rows(3L)),
    .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5))
  ))
  out <- check_identification(agd_only, model = "relaxed", verbose = FALSE)
  expect_identical(unique(out$sources$type), "agd")
  expect_false(any(out$parameters$identified[out$parameters$label == "B"],
                   na.rm = TRUE))
})

test_that("under the identity link no study is credited through row spread", {
  # The likelihood reads the row means there, so two C studies of one
  # intercept with means zero and SDs 0 and 1 give C's slope nothing: no
  # basis and no informing study. A C study of varying patients informs it
  # at patient level only.
  set.seed(2026)
  pat <- function(trt, study) {
    x <- rep(c(-1, 0, 1), 8)
    set_ipd(data.frame(study = study, trt = trt, x = x,
                       y = 1 + x + rnorm(length(x))),
            "trt", "y", "x", family = "normal", study = "study")
  }
  agd <- set_agd(data.frame(study = c("C1", "C2"), trt = "C", y = c(1, 1.2),
                            se = 0.3, x_mean = 0, x_sd = c(0, 1)),
                 "trt", family = "normal", outcome_mean = "y",
                 outcome_se = "se", cov_means = "x_mean", cov_sds = "x_sd",
                 study = "study")
  run <- function(ipd, link = "identity") {
    d <- suppressWarnings(add_integration(
      combine_data(ipd, agd), n_int = 16L, verbose = FALSE,
      x = distr(qnorm, mean = x_mean, sd = x_sd)
    ))
    # Realized means exactly zero, as the declared ones.
    d$integration_points[2L, , "x"] <- d$integration_points[2L, , "x"] -
      mean(d$integration_points[2L, , "x"])
    p <- .sources_quiet(d, model = "relaxed", relax = "x",
                        intercepts = "treatment", link = link)$parameters
    p[p$label == "C", ]
  }
  c_only <- run(list(pat("A", "Trial A"), pat("B", "Trial B")))
  expect_false(c_only$identified)
  expect_identical(c_only$basis, "none")
  expect_identical(c_only$n_studies, 0L)
  # A link picked from a named vector is the same link.
  named <- run(list(pat("A", "Trial A"), pat("B", "Trial B")),
               link = c(normal = "identity")["normal"])
  expect_false(named$identified)
  expect_identical(named$basis, "none")
  expect_identical(named$n_studies, 0L)
  with_ipd <- run(list(pat("A", "Trial A"), pat("B", "Trial B"),
                       pat("C", "Trial C patients")))
  expect_true(with_ipd$identified)
  expect_identical(with_ipd$basis, "patient-level")
})

test_that("a basis names every source beside the means of the rows", {
  withr::local_seed(2026)
  ipd <- function(trt, st, family, x = stats::rnorm(60)) {
    d <- data.frame(trt = trt, st = st, y = stats::rpois(60, 2), E = 1,
                    x = x)
    if (family == "binomial") d$y <- stats::rbinom(60, 1, 0.4)
    set_ipd(d, "trt", "y", "x", family = family,
            exposure = if (family != "binomial") "E", study = "st")
  }
  rows <- data.frame(trt = "C", st = "S3", n = 100, r = c(30, 50, 40),
                     E = 100, x_mean = c(-0.5, 0.5, 0), x_sd = 1)
  c_of <- function(out) {
    list(basis = out$parameters$basis[out$parameters$label %in% "C"],
         role = out$sources$role[out$sources$study == "S3"])
  }
  # Negative binomial rows whose means differ also match their variances.
  nb <- set_agd(rows, "trt", family = "negbinomial", outcome_n = "n",
                outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
                cov_sds = "x_sd", study = "st")
  out <- check_identification(
    combine_data(list(ipd("A", "S1", "negbinomial"),
                      ipd("B", "S2", "negbinomial")), nb),
    model = "relaxed", verbose = FALSE
  )
  expect_identical(c_of(out), list(
    basis = "aggregate rows and aggregate row variances",
    role = "within-study and row variances"
  ))
  # So do rows of the two-parameter binomial.
  bin <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "st")
  out <- check_identification(
    combine_data(list(ipd("A", "S1", "binomial"), ipd("B", "S2", "binomial")),
                 bin),
    model = "relaxed", agd_likelihood = "binomial2", verbose = FALSE
  )
  expect_identical(c_of(out)$basis,
                   "aggregate rows and aggregate row variances")
  # Patients at one value fix the intercept B shares with one aggregate row,
  # whose spread then reads the slope: the patients' study enters that
  # contrast, though the basis stays the aggregate row's.
  one <- set_agd(data.frame(trt = "B", st = "S3", n = 100, r = 40,
                            x_mean = 0.3, x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "st")
  out <- suppressWarnings(check_identification(
    combine_data(list(ipd("A", "S1", "binomial"),
                      ipd("B", "S2", "binomial", x = rep(0.3, 60))), one),
    model = "relaxed", intercepts = "treatment", verbose = FALSE
  ))
  b <- out$sources[out$sources$treatment == "B", ]
  expect_identical(b$role, rep("row distributions", 2L))
  expect_identical(out$parameters$basis[out$parameters$label %in% "B"],
                   "aggregate row distributions")
})

test_that("the printout counts the arms of a study together", {
  d <- data.frame(study = c("S1", "S1", "S2", "S2", "S3"),
                  trt = c("A", "B", "A", "B", "A"), n = 100,
                  r = c(30, 45, 40, 50, 35), x_mean = c(0, 0.1, 0.5, 0.6, 1),
                  x_sd = 1)
  agd <- set_agd(d, treatment = "trt", study = "study", outcome_n = "n",
                 outcome_r = "r", cov_means = "x_mean", cov_sds = "x_sd",
                 cov_types = "continuous")
  dat <- suppressMessages(add_integration(
    combine_data(agd = agd), x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    n_int = 32L, verbose = FALSE
  ))
  out <- utils::capture.output(
    id <- check_identification(dat, model = "spfa", intercepts = "treatment")
  )
  out <- gsub("\\s+", " ", paste(out, collapse = " "))
  expect_match(out, "informed between studies by S1 (agd, 2 rows), S2 (agd,",
               fixed = TRUE)
  # The table keeps a line for each arm.
  expect_identical(nrow(id$sources), 5L)
})
