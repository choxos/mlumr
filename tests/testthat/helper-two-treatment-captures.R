# Frozen captures of two-treatment fits: what combine_data(), add_integration()
# and mlumr() produce for one patient-level source and one aggregate source, in
# every family and model mlumr() fits. The references are in
# tests/testthat/two-treatment-captures/ and test-two-treatment-captures.R
# compares the current code with them. No sampler runs: the backend is
# replaced, and the names a program reports come from the compiled program
# with the data it was sent.
#
# Regenerating the references is legitimate only when a change to the
# behavior of two-treatment fits is intended and stated in NEWS.md. Run, from
# the package root:
#
#   pkgload::load_all(".")
#   regenerate_two_treatment_captures()
#
# A change that only adds something (a list element, a data frame column, a
# Stan data field, a stored variable) needs no regeneration: the comparison
# accepts additions and fails on an element that is removed, renamed, moved,
# retyped or changed.
#
# Inputs are made from runif() and sample() rounded to two decimals, so the
# same doubles are produced on every platform. Integers, logicals, character
# values, factors, names, classes, dimensions and order are compared with
# identical(); doubles with a relative tolerance of 1e-12, because quantiles,
# Sobol points, Cholesky and QR factors, spline bases, logarithms and sums can
# differ in the last bits between platforms and math libraries.
#
# With `qr = TRUE` the QR pieces sent to Stan (`Xq_ipd`, `Xq_int`, `R_inv`)
# are compared up to the sign of each column. A thin QR is unique only up to
# those signs: column j of Q and row j of R can both be negated. R's qr()
# takes the sign of column j from the pivot it meets at step j, and in the
# relaxed design the comparator slope columns are zero in the patient-level
# rows, so that pivot is zero up to rounding (about 1e-18 of the column norm)
# and its sign differs between platforms. The model does not depend on it: the
# linear predictor is `Xq * beta_tilde` and the priors are on
# `R_inv * beta_tilde`, so a negated column is absorbed by `beta_tilde`. Both
# the current and the frozen data are brought to one convention before they
# are compared (column j of each piece multiplied by the sign of
# `R_inv[j, j]`, which is nonzero for a full-rank design), so the stored
# references need no regeneration.

.qr_sign_convention <- function(stan_data) {
  if (!identical(as.integer(stan_data$qr), 1L) || is.null(stan_data$R_inv)) {
    return(stan_data)
  }
  s <- sign(diag(stan_data$R_inv))
  stan_data$R_inv <- sweep(stan_data$R_inv, 2L, s, `*`)
  stan_data$Xq_ipd <- sweep(stan_data$Xq_ipd, 2L, s, `*`)
  stan_data$Xq_int <- sweep(stan_data$Xq_int, 3L, s, `*`)
  stan_data
}

.two_treatment_capture_dir <- function() {
  testthat::test_path("two-treatment-captures")
}

# Stan data fields that planned work changes on purpose for two-treatment
# fits, so they are not frozen. The slope map becomes a matrix over intercepts
# and covariates when slopes can be relaxed for some covariates only.
.two_treatment_not_frozen <- "slope_of_mu"

# Labels that sort in the opposite order to the input, so that a change from
# input order to sorted order is seen.
.capture_index <- "Zeta"
.capture_comparator <- "Alpha"

.capture_covariates <- function(n) {
  list(x1 = round(stats::runif(n, -1.5, 1.5), 2),
       x2 = sample(0:1, n, replace = TRUE))
}

# Four points keep the references small; the two warnings a grid that coarse
# raises are expected here and nothing else is silenced. The references were
# made by the legacy copula maps and the legacy construction of the points
# (the construction of release 0.2.2), which they keep: they test that
# reproduction.
.capture_integrate <- function(dat) {
  withCallingHandlers(
    add_integration(dat, n_int = 4L, cor_mapping = "legacy",
                    construction = "legacy",
                    x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                    x2 = distr(qbern, prob = x2_mean),
                    verbose = FALSE),
    warning = function(w) {
      coarse <- c("may be insufficient for",
                  "integration grid contradicts the declared AgD moments")
      if (any(vapply(coarse, grepl, logical(1), conditionMessage(w),
                     fixed = TRUE))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# One patient-level source and one aggregate source of one family, with one
# aggregate row or two subgroup rows.
.capture_glm_data <- function(family, rows) {
  set.seed(2026)
  n <- 12L
  ipd <- data.frame(trt = .capture_index, .capture_covariates(n))
  ipd$y <- switch(family,
    binomial = sample(0:1, n, replace = TRUE),
    normal = round(stats::runif(n, 1, 4), 2),
    sample(0:6, n, replace = TRUE)
  )
  ipd$time_at_risk <- round(stats::runif(n, 0.5, 2), 2)
  keep <- seq_len(rows)
  agd <- data.frame(trt = .capture_comparator,
                    x1_mean = c(0.3, -0.2)[keep], x1_sd = c(0.9, 0.7)[keep],
                    x2_mean = c(0.5, 0.75)[keep], n = c(40L, 25L)[keep],
                    r = c(15L, 9L)[keep], y = c(2.6, 2.2)[keep],
                    se = c(0.2, 0.25)[keep], E = c(45, 30)[keep])
  if (family %in% c("poisson", "negbinomial")) agd$r <- c(30L, 21L)[keep]
  ipd_obj <- set_ipd(ipd, "trt", "y", c("x1", "x2"), family = family,
                     exposure = if (family %in% c("poisson", "negbinomial")) {
                       "time_at_risk"
                     })
  agd_args <- list(agd, "trt", family = family, outcome_n = "n",
                   cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", NA),
                   cov_types = c("continuous", "binary"))
  agd_args <- c(agd_args, switch(family,
    binomial = list(outcome_r = "r"),
    normal = list(outcome_mean = "y", outcome_se = "se"),
    list(outcome_r = "r", outcome_E = "E")
  ))
  combined <- combine_data(ipd_obj, do.call(set_agd, agd_args))
  list(combined = combined, integrated = .capture_integrate(combined))
}

# Survival data; the aggregate times are whole numbers, so tied rows are
# aggregated by default. "right": right censoring; "delayed": entry
# times on both sources; "interval": exact, right-, left- and
# interval-censored patients.
.capture_survival_data <- function(variant) {
  set.seed(2026)
  n_ipd <- 14L
  n_agd <- 16L
  ipd <- data.frame(trt = .capture_index, .capture_covariates(n_ipd),
                    time = round(stats::runif(n_ipd, 0.3, 5), 1),
                    status = sample(0:1, n_ipd, replace = TRUE))
  agd <- data.frame(trt = .capture_comparator,
                    time = round(stats::runif(n_agd, 0.6, 4.4)),
                    status = sample(0:1, n_agd, replace = TRUE),
                    x1_mean = 0.3, x1_sd = 0.9, x2_mean = 0.5)
  ipd$entry <- round(ipd$time * 0.3, 1)
  agd$entry <- round(agd$time * 0.3, 1)
  entry <- if (variant == "delayed") "entry"
  ipd_obj <- if (variant == "interval") {
    kind <- rep(c("exact", "right", "left", "interval"), length.out = n_ipd)
    lower <- ifelse(kind == "left", NA, ipd$time)
    lower[kind == "interval"] <- round(ipd$time[kind == "interval"] / 2, 1)
    upper <- ifelse(kind == "right", NA, ipd$time)
    set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
            Surv = survival::Surv(lower, upper, type = "interval2"))
  } else {
    set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
            time = "time", status = "status", entry_time = entry)
  }
  agd_obj <- set_agd_surv(agd, "trt", time = "time", status = "status",
                          entry_time = entry,
                          cov_means = c("x1_mean", "x2_mean"),
                          cov_sds = c("x1_sd", NA),
                          cov_types = c("continuous", "binary"))
  combined <- combine_data(ipd_obj, agd_obj)
  list(combined = combined, integrated = .capture_integrate(combined))
}

.two_treatment_capture_data <- function() {
  out <- list()
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    for (rows in 1:2) {
      out[[sprintf("%s_rows%d", family, rows)]] <- .capture_glm_data(family,
                                                                     rows)
    }
  }
  for (variant in c("right", "delayed", "interval")) {
    out[[paste0("survival_", variant)]] <- .capture_survival_data(variant)
  }
  out
}

# Every fit captured: the data set it uses and the mlumr() arguments.
.two_treatment_capture_cases <- function() {
  store <- new.env(parent = emptyenv())
  store$cases <- list()
  add <- function(group, id, data, ...) {
    store$cases[[id]] <- list(group = group, data = data, args = list(...))
  }
  for (model in c("spfa", "relaxed")) {
    for (rows in 1:2) {
      for (link in c("logit", "probit", "cloglog")) {
        add("binomial", sprintf("binomial_%s_%s_rows%d", link, model, rows),
            sprintf("binomial_rows%d", rows), model = model, link = link)
      }
      for (link in c("identity", "log")) {
        add("normal", sprintf("normal_%s_%s_rows%d", link, model, rows),
            sprintf("normal_rows%d", rows), model = model, link = link)
      }
      for (family in c("poisson", "negbinomial")) {
        add("count", sprintf("%s_%s_rows%d", family, model, rows),
            sprintf("%s_rows%d", family, rows), model = model)
      }
    }
  }
  add("binomial", "binomial_logit_relaxed_rows2_qr_priors", "binomial_rows2",
      model = "relaxed", qr = TRUE,
      prior_intercept = prior_student_t(df = 4, mean = 0.5, sd = 3),
      prior_beta = prior_student_t(df = 6, mean = 0.1, sd = 1.5),
      prior_beta_comparator = prior_normal(mean = 0.2, sd = 0.7))
  add("binomial", "binomial_logit_spfa_rows2_uncentered", "binomial_rows2",
      model = "spfa", center = FALSE)
  add("normal", "normal_identity_spfa_rows2_qr_exponential_sigma",
      "normal_rows2", model = "spfa", qr = TRUE,
      prior_sigma = prior_exponential(rate = 0.5))
  add("count", "negbinomial_relaxed_rows2_qr_dispersion_prior",
      "negbinomial_rows2", model = "relaxed", qr = TRUE,
      prior_aux = prior_exponential(rate = 2))
  distributions <- c("exponential", "weibull", "gompertz", "exponential-aft",
                     "weibull-aft", "lognormal", "loglogistic", "gamma",
                     "gengamma", "mspline", "pexp")
  for (model in c("spfa", "relaxed")) {
    for (distribution in distributions) {
      add("survival", sprintf("survival_%s_%s", distribution, model),
          "survival_right", model = model, distribution = distribution)
    }
  }
  for (distribution in c("weibull", "mspline", "pexp")) {
    add("survival", sprintf("survival_%s_spfa_aux_none", distribution),
        "survival_right", model = "spfa", distribution = distribution,
        aux_by = "none")
  }
  add("survival", "survival_weibull_spfa_ties_kept", "survival_right",
      model = "spfa", distribution = "weibull", optimization = "none")
  add("survival", "survival_mspline_relaxed_ties_kept_reuse",
      "survival_right", model = "relaxed", distribution = "mspline",
      optimization = "reuse")
  add("survival", "survival_weibull_relaxed_qr_uncentered", "survival_right",
      model = "relaxed", distribution = "weibull", qr = TRUE, center = FALSE)
  add("survival", "survival_lognormal_spfa_controls", "survival_right",
      model = "spfa", distribution = "lognormal", pred_times = c(1, 2.5, 4),
      rmst_horizon = 3, n_rmst_grid = 20L)
  add("survival", "survival_weibull_spfa_delayed", "survival_delayed",
      model = "spfa", distribution = "weibull")
  add("survival", "survival_mspline_relaxed_delayed", "survival_delayed",
      model = "relaxed", distribution = "mspline")
  add("survival", "survival_weibull_spfa_censoring", "survival_interval",
      model = "spfa", distribution = "weibull")
  add("survival", "survival_pexp_relaxed_censoring", "survival_interval",
      model = "relaxed", distribution = "pexp")
  store$cases
}

# The variables the compiled program reports for this data, in its own names
# and ending with `lp__`. With no chains rstan validates the data, builds the
# model and returns its dimensions without sampling; it says so in a message,
# which is the only output silenced here. Flat names list the first index
# fastest, as a fit does.
.program_variable_names <- function(program, stan_data) {
  skeleton <- withCallingHandlers(
    rstan::sampling(stanmodels[[program]], data = stan_data, chains = 0),
    message = function(m) {
      if (grepl("sampling not done", conditionMessage(m), fixed = TRUE)) {
        invokeRestart("muffleMessage")
      }
    }
  )
  dims <- skeleton@par_dims
  unlist(lapply(names(dims), function(name) {
    if (length(dims[[name]]) == 0L) return(name)
    index <- expand.grid(lapply(dims[[name]], seq_len))
    if (nrow(index) == 0L) return(character())
    paste0(name, "[", do.call(paste, c(index, sep = ",")), "]")
  }), use.names = FALSE)
}

# What a backend returns, with one draw of zeros under the program's names.
.capture_backend_result <- function(variables) {
  draws <- as.data.frame(matrix(0, 1L, length(variables),
                                dimnames = list(NULL, variables)),
                         optional = TRUE)
  list(
    native_fit = NULL, draws = draws, chain_ids = 1L,
    summary_df = data.frame(variable = variables, mean = 0, Rhat = 1,
                            n_eff = 1000, ess_tail = 1000),
    n_divergent = 0L, n_max_td = 0L, n_chains_requested = 1L,
    n_chains_returned = 1L
  )
}

# Run mlumr() with the backend replaced and keep what later code reads. The
# warnings mlumr() gives about these deliberately small data sets are not
# part of the capture.
.two_treatment_capture_fit <- function(data, args) {
  sent <- new.env(parent = emptyenv())
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent$variables <- .program_variable_names(model_name, stan_data)
      sent$program <- model_name
      sent$stan_data <- stan_data
      .capture_backend_result(sent$variables)
    },
    # Six events at three times in an arm leave some posteriors improper. The
    # captures hold what is sent and stored, and nothing is sampled.
    .check_survival_exact_times = function(...) invisible(TRUE),
    .package = "mlumr"
  )
  fit <- suppressMessages(suppressWarnings(do.call(mlumr, c(
    list(data), args,
    list(engine = "rstan", chains = 1, iter = 2, warmup = 1, refresh = 0,
         verbose = FALSE, seed = 2026)
  ))))
  sampler_data <- sent$stan_data
  sampler_data[.two_treatment_not_frozen] <- NULL
  fit_attributes <- attributes(fit$stan_data)
  fit_attributes$names <- NULL
  list(
    program = sent$program,
    program_variables = sent$variables,
    sampler_data = sampler_data,
    fit_stan_data_attributes = fit_attributes,
    metadata = fit[c("family", "link", "link_code", "model", "model_name",
                     "distribution", "surv_info", "pred_times",
                     "surv_controls", "model_controls", "priors")],
    stored_variables = names(fit$draws),
    summary_variables = fit$summary$variable,
    fit = fit
  )
}

.two_treatment_capture_groups <- c("binomial", "normal", "count", "survival")

# Rewrite every reference. See the top of this file for when that is
# legitimate.
regenerate_two_treatment_captures <- function() {
  dir <- .two_treatment_capture_dir()
  dir.create(dir, showWarnings = FALSE)
  data <- .two_treatment_capture_data()
  saveRDS(data, file.path(dir, "data.rds"), version = 3, compress = "xz")
  cases <- .two_treatment_capture_cases()
  for (group in .two_treatment_capture_groups) {
    ids <- names(cases)[vapply(cases, function(x) x$group == group,
                               logical(1))]
    captures <- lapply(cases[ids], function(case) {
      capture <- .two_treatment_capture_fit(data[[case$data]]$integrated,
                                            case$args)
      capture$fit <- NULL
      capture
    })
    saveRDS(captures, file.path(dir, paste0(group, ".rds")), version = 3,
            compress = "xz")
  }
  invisible(dir)
}

# Rewrite the two fields of one group's references that a change of program
# changes by construction, the program a fit is sent to and the names that
# program reports, and nothing else: every other field is read back from the
# frozen file as it is. Legitimate only for a change that moves fits to
# another program without changing what they store, stated in NEWS.md, and
# only after the comparison has shown every other field passing against the
# frozen file. Run, from the package root:
#
#   pkgload::load_all(".")
#   regenerate_two_treatment_program_fields("survival")
regenerate_two_treatment_program_fields <- function(group) {
  dir <- .two_treatment_capture_dir()
  frozen <- .read_two_treatment_captures(group)
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  fields <- c("program", "program_variables")
  for (id in names(frozen)) {
    case <- cases[[id]]
    now <- .two_treatment_capture_fit(data[[case$data]]$integrated, case$args)
    frozen[[id]][fields] <- now[fields]
  }
  saveRDS(frozen, file.path(dir, paste0(group, ".rds")), version = 3,
          compress = "xz")
  invisible(dir)
}

.read_two_treatment_captures <- function(name) {
  readRDS(file.path(.two_treatment_capture_dir(), paste0(name, ".rds")))
}

# Differences between frozen names and current names: a frozen name that is
# gone, or frozen names in a different order. Added names are accepted.
.frozen_name_differences <- function(current, frozen, path) {
  out <- character()
  gone <- setdiff(frozen, current)
  if (length(gone) > 0L) {
    out <- sprintf("%s: no longer has %s", path,
                   paste(utils::head(gone, 5L), collapse = ", "))
  }
  now <- current[current %in% frozen]
  was <- frozen[frozen %in% current]
  moved <- which(now != was)
  if (length(moved) > 0L) {
    out <- c(out, sprintf("%s: order changed, %s is now where %s was", path,
                          now[moved[1L]], was[moved[1L]]))
  }
  out
}

# Every difference between `current` and `frozen`, each starting with the
# path of the element that differs.
.frozen_differences <- function(current, frozen, path) {
  if (!identical(class(current), class(frozen))) {
    return(sprintf("%s: class is %s, frozen %s", path,
                   paste(class(current), collapse = "/"),
                   paste(class(frozen), collapse = "/")))
  }
  if (!identical(typeof(current), typeof(frozen))) {
    return(sprintf("%s: type is %s, frozen %s", path, typeof(current),
                   typeof(frozen)))
  }
  if (is.list(frozen)) {
    return(.frozen_list_differences(current, frozen, path))
  }
  frozen_attributes <- attributes(frozen)
  if (!identical(attributes(current), frozen_attributes)) {
    return(sprintf("%s: attributes changed (%s)", path,
                   paste(union(names(attributes(current)),
                               names(frozen_attributes)), collapse = ", ")))
  }
  if (is.double(frozen)) {
    same <- all.equal(as.vector(current), as.vector(frozen),
                      tolerance = 1e-12, check.attributes = FALSE)
    if (!isTRUE(same)) {
      return(sprintf("%s: values changed (%s)", path,
                     paste(same, collapse = "; ")))
    }
  } else if (!identical(current, frozen)) {
    at <- which(as.vector(current) != as.vector(frozen))[1L]
    return(sprintf("%s: values changed%s", path,
                   if (!is.na(at)) sprintf(" from element %d", at) else ""))
  }
  character()
}

.frozen_list_differences <- function(current, frozen, path) {
  out <- character()
  extra <- setdiff(names(attributes(frozen)), c("names", "row.names", "class"))
  for (a in extra) {
    out <- c(out, .frozen_differences(attr(current, a, exact = TRUE),
                                      attr(frozen, a, exact = TRUE),
                                      sprintf("attr(%s, \"%s\")", path, a)))
  }
  if (is.data.frame(frozen) &&
        !identical(attr(current, "row.names"), attr(frozen, "row.names"))) {
    out <- c(out, sprintf("%s: row names changed", path))
  }
  keys <- names(frozen)
  if (is.null(keys)) {
    if (length(current) != length(frozen) || !is.null(names(current))) {
      return(c(out, sprintf("%s: length or names changed", path)))
    }
    for (i in seq_along(frozen)) {
      out <- c(out, .frozen_differences(current[[i]], frozen[[i]],
                                        sprintf("%s[[%d]]", path, i)))
    }
    return(out)
  }
  out <- c(out, .frozen_name_differences(names(current), keys, path))
  for (key in intersect(keys, names(current))) {
    out <- c(out, .frozen_differences(current[[key]], frozen[[key]],
                                      paste0(path, "$", key)))
  }
  out
}

expect_frozen <- function(current, frozen, label) {
  differences <- .frozen_differences(current, frozen, label)
  testthat::expect(
    length(differences) == 0L,
    paste(c(sprintf("%s differs from its frozen capture:", label),
            utils::head(differences, 10L)), collapse = "\n")
  )
  invisible(differences)
}

expect_frozen_names <- function(current, frozen, label) {
  differences <- .frozen_name_differences(current, frozen, label)
  testthat::expect(
    length(differences) == 0L,
    paste(c(sprintf("%s differs from its frozen capture:", label),
            differences), collapse = "\n")
  )
  invisible(differences)
}
