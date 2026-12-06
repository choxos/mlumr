#!/usr/bin/env Rscript
# Binary parity gate.
#
# Usage:
#   Rscript tests/parity/binary-parity-gate.R CASES.rds OUTPUT_DIR
#          [--mutations] [--exe-dir DIR] [--only PATTERN]
#
# CASES.rds comes from build-binary-cases.R. This script must not load mlumr:
# cmdstanr's model methods link their own copy of TBB, which cannot share a
# process with the package's.
#
# Two comparisons, both on cmdstanr's model methods at the same unconstrained
# points (the origin and six seeded draws):
#
# * "public" cases: the data of a two-treatment call. The program in
#   inst/stan is compared with the 0.2.2 program for the same model, frozen in
#   two-treatment-baseline-0.2.2/, on the same data list. Both have the same
#   parameter vector, and must give the same log density and gradient and the
#   same value for every transformed parameter and generated quantity the
#   0.2.2 program reports, each matched by name to the current program's
#   output (`mu_index` to `mu[1]`, `p_index_comparator` to `p_pop[1, 2]`, ...).
# * "layout" cases: three or more treatments, patients on several treatments,
#   study intercepts, populations of several aggregate rows. No 0.2.2 program
#   accepts them, so the program is compared with the model written in R from
#   its definition (binary-reference.R): the log density, the pointwise terms
#   and every estimand. The gradient is compared with Richardson central
#   differences of that R density.
#
# Acceptance is componentwise, |x - y| <= atol + rtol * max(|x|, |y|), with
# atol = 1e-8 and rtol = 1e-10, except the gradient against finite
# differences, where atol = 1e-7 and rtol = 1e-6, with a further allowance
# under the probit link (see `probit_slack`). The worst coordinate of every
# comparison is written to OUTPUT_DIR/parity.csv. A missing input, a
# nonfinite value or a mismatch fails the run; nothing is skipped.
#
# The frozen directory is checked against its MANIFEST.txt first, so an edit
# to the reference fails the run instead of moving the target.
#
# --mutations additionally compiles deliberately wrong copies of the program
# and requires the gate to reject each one.

args <- commandArgs(trailingOnly = TRUE)
take_flag <- function(name) {
  hit <- name %in% args
  args <<- setdiff(args, name)
  hit
}
take_option <- function(name) {
  hit <- match(name, args)
  if (is.na(hit)) return(NULL)
  value <- args[hit + 1L]
  args <<- args[-c(hit, hit + 1L)]
  value
}
do_mutations <- take_flag("--mutations")
exe_dir <- take_option("--exe-dir")
only <- take_option("--only")
if (length(args) != 2L) {
  stop("Usage: Rscript binary-parity-gate.R CASES.rds OUTPUT_DIR ",
       "[--mutations] [--exe-dir DIR] [--only PATTERN]")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- file.path(root, "inst", "stan")

if (!requireNamespace("cmdstanr", quietly = TRUE)) stop("cmdstanr is required.")
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "binary-gate",
                       paste0("cmdstan-", cmdstanr::cmdstan_version()))
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(parity_dir, "reuse-cmdstan.R"))
source(file.path(parity_dir, "binary-reference.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

if (!file.exists(cases_file)) stop("Missing cases file: ", cases_file)
cases <- readRDS(cases_file)
if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
if (!length(cases)) stop("No cases selected.")

# ---- comparison rule ---------------------------------------------------------

near <- function(a, b, atol = 1e-8, rtol = 1e-10) {
  bad <- function(reason) {
    list(pass = FALSE, reason = reason, n = length(a), max_abs = NA_real_)
  }
  if (length(a) != length(b)) return(bad("length"))
  if (!is.numeric(a) || !is.numeric(b) || !all(is.finite(a)) ||
        !all(is.finite(b))) {
    return(bad("nonfinite or non-numeric"))
  }
  if (!length(a)) return(list(pass = TRUE, reason = "", n = 0L, max_abs = 0))
  gap <- abs(a - b)
  list(pass = all(gap <= atol + rtol * pmax(abs(a), abs(b))), reason = "",
       n = length(a), max_abs = max(gap))
}
records <- list()
record <- function(case, quantity, point, res) {
  records[[length(records) + 1L]] <<- data.frame(
    case = case, quantity = quantity, point = point, n = res$n,
    max_abs_err = res$max_abs, pass = res$pass, reason = res$reason,
    stringsAsFactors = FALSE)
  invisible(res$pass)
}

# ---- models ------------------------------------------------------------------

frozen_dir <- file.path(parity_dir, "two-treatment-baseline-0.2.2")
manifest <- readLines(file.path(frozen_dir, "MANIFEST.txt"))[-1L]
for (entry in strsplit(manifest, " ", fixed = TRUE)) {
  file <- file.path(frozen_dir, entry[[2L]])
  if (!file.exists(file)) stop("Frozen file missing: ", entry[[2L]])
  hash <- system2("git", c("hash-object", shQuote(file)), stdout = TRUE)
  if (!identical(hash, entry[[1L]])) {
    stop("Frozen file differs from its manifest: ", entry[[2L]])
  }
}

models <- new.env()
model <- function(stem, source_dir = stan_dir, dir = exe_dir,
                  file = file.path(source_dir, paste0(stem, ".stan"))) {
  key <- paste(stem, dir)
  if (is.null(models[[key]])) {
    models[[key]] <- compile_model(file, source_dir, dir)
  }
  models[[key]]
}
current <- function() model("mlumr_binary")
frozen <- function(stem) {
  model(stem, frozen_dir, file.path(exe_dir, "frozen-0.2.2"))
}

# ---- comparisons -------------------------------------------------------------

outputs <- function(fit, u) {
  fit$constrain_variables(u, transformed_parameters = TRUE,
                          generated_quantities = TRUE)
}

# Where the current program reports each output of a 0.2.2 program.
arm <- c(index = 1L, comparator = 2L)
current_value <- function(v, name, relaxed) {
  part <- strsplit(name, "_", fixed = TRUE)[[1L]]
  last <- arm[part[length(part)]]
  if (name %in% c("allbeta", "eta_ipd", "log_lik_ipd", "log_lik_agd")) {
    return(as.numeric(v[[name]]))
  }
  if (name %in% c("mu_index", "mu_comparator")) return(v$mu[last])
  if (name == "beta") return(as.numeric(v$beta[1L, ]))
  if (name %in% c("beta_index", "beta_comparator")) {
    return(as.numeric(v$beta[last, ]))
  }
  if (name == "delta_beta") return(as.numeric(v$delta_beta[1L, ]))
  if (part[1L] %in% c("lor", "rd", "rr")) return(v[[part[1L]]][last])
  # <stem>_<treatment>_<population>
  stem <- paste(part[seq_len(length(part) - 2L)], collapse = "_")
  matrix_name <- c(p = "p_pop", log_p = "log_p_pop", log_q = "log_q_pop")[[stem]]
  v[[matrix_name]][arm[part[length(part) - 1L]], last]
}

# Returns a named logical vector: did each quantity pass at every point?
compare_public <- function(case, candidate = current()) {
  relaxed <- grepl("_relaxed$", case$frozen)
  old <- skeleton(frozen(case$frozen), case$data)
  new <- skeleton(candidate, case$data)
  ok <- c(log_prob = TRUE, gradient = TRUE, coefficients = TRUE,
          estimands = TRUE, pointwise_log_lik = TRUE)
  group <- function(name) {
    if (grepl("^log_lik", name)) return("pointwise_log_lik")
    if (grepl("^(allbeta|mu_|beta|delta_beta|eta_ipd)", name)) {
      return("coefficients")
    }
    "estimands"
  }
  pts <- points_for(case$data$nB)
  for (k in seq_along(pts)) {
    u <- pts[[k]]
    ok["log_prob"] <- ok["log_prob"] & record(case$id, "log_prob", k, near(
      as.numeric(old$log_prob(u, jacobian = FALSE)),
      as.numeric(new$log_prob(u, jacobian = FALSE))))
    ok["gradient"] <- ok["gradient"] & record(case$id, "gradient", k, near(
      as.numeric(old$grad_log_prob(u, jacobian = FALSE)),
      as.numeric(new$grad_log_prob(u, jacobian = FALSE))))
    v_old <- outputs(old, u)
    v_new <- outputs(new, u)
    for (name in setdiff(names(v_old), "beta_tilde")) {
      ok[group(name)] <- ok[group(name)] & record(case$id, name, k, near(
        as.numeric(v_old[[name]]), current_value(v_new, name, relaxed)))
    }
  }
  ok
}

# Stan's derivative of std_normal_lcdf(), which the probit helpers call, is
# itself inexact: the gradient of a probit case differs from central
# differences of the same program's own log density by up to 6.2e-6 of the
# largest gradient component, while the logit and cloglog cases agree to
# 1e-10. The log density is unaffected. The probit gradient is therefore
# compared within this fraction of the largest component; the layouts with
# three or more treatments, study intercepts, both models and QR also run
# under the other two links, where the comparison is exact.
probit_slack <- 5e-5

compare_layout <- function(case, candidate = current()) {
  d <- case$data
  cand <- skeleton(candidate, d)
  ok <- c(log_prob = TRUE, gradient = TRUE, estimands = TRUE,
          pointwise_log_lik = TRUE)
  pts <- points_for(d$nB)
  for (k in seq_along(pts)) {
    u <- pts[[k]]
    terms <- ref_terms(d, u)
    ok["log_prob"] <- ok["log_prob"] & record(case$id, "log_prob", k, near(
      sum(unlist(terms)), as.numeric(cand$log_prob(u, jacobian = FALSE))))
    grad <- as.numeric(cand$grad_log_prob(u, jacobian = FALSE))
    ok["gradient"] <- ok["gradient"] & record(case$id, "gradient", k, near(
      ref_grad(d, u), grad,
      atol = 1e-7 + if (d$link == 2L) probit_slack * max(abs(grad)) else 0,
      rtol = 1e-6))
    v <- outputs(cand, u)
    ok["pointwise_log_lik"] <- ok["pointwise_log_lik"] & record(
      case$id, "pointwise_log_lik", k,
      near(c(terms$ipd, terms$agd),
           c(as.numeric(v$log_lik_ipd), as.numeric(v$log_lik_agd))))
    want <- ref_estimands(d, u)
    for (name in setdiff(names(want), "delta_beta")) {
      ok["estimands"] <- ok["estimands"] & record(case$id, name, k, near(
        as.numeric(want[[name]]), as.numeric(v[[name]])))
    }
    # One row per reported pair; none under one slope group.
    ok["estimands"] <- ok["estimands"] & record(case$id, "delta_beta", k, near(
      as.numeric(unlist(want$delta_beta)),
      as.numeric(t(matrix(as.numeric(v$delta_beta), nrow = d$n_delta)))))
  }
  ok
}

compare <- function(case, ...) {
  if (case$type == "public") compare_public(case, ...) else compare_layout(case, ...)
}

for (case in cases) {
  cat(sprintf("%-50s", case$id))
  ok <- compare(case)
  cat(if (all(ok)) "pass" else paste("FAIL:", paste(names(ok)[!ok], collapse = ", ")),
      "\n")
}

# ---- mutation controls -------------------------------------------------------

mutations <- list()
if (do_mutations) {
  source_text <- readLines(file.path(stan_dir, "mlumr_binary.stan"))
  mutant <- function(name, pattern, replacement) {
    hit <- grep(pattern, source_text, fixed = TRUE)
    if (length(hit) != 1L) stop("Mutation ", name, " must match one line.")
    text <- source_text
    text[hit] <- sub(pattern, replacement, text[hit], fixed = TRUE)
    dir <- file.path(exe_dir, "mutants", name)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    file <- file.path(dir, "mlumr_binary.stan")
    writeLines(text, file)
    model(paste0("mutant_", name), stan_dir, dir, file)
  }
  expect_reject <- function(name, mod, case_id, quantity) {
    if (is.null(cases[[case_id]])) stop("Mutation case missing: ", case_id)
    keep <- length(records)
    ok <- compare(cases[[case_id]], mod)
    records <<- records[seq_len(keep)]
    mutations[[length(mutations) + 1L]] <<- data.frame(
      mutation = name, case = case_id, must_fail = quantity,
      rejected = !ok[[quantity]], stringsAsFactors = FALSE)
  }
  # Every slope group given the first group's prior.
  first_slope_prior <- mutant(
    "first_slope_prior",
    "target += log_prior_vector(beta[s], prior_slope_mean[s], prior_slope_sd[s],",
    "target += log_prior_vector(beta[s], prior_slope_mean[1], prior_slope_sd[1],")
  expect_reject("first_slope_prior", first_slope_prior,
                "four_treatments_relaxed_probit", "log_prob")
  expect_reject("first_slope_prior", first_slope_prior,
                "logit_relaxed_comparator_prior", "log_prob")
  # The fused GLM with the first intercept for every patient.
  expect_reject("glm_one_intercept",
                mutant("glm_one_intercept",
                       "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[mu_ipd], beta[ipd_slope]);",
                       "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[1], beta[ipd_slope]);"),
                "three_treatments_spfa_logit", "log_prob")
  # The fused GLM with the comparator's intercept for the patients.
  expect_reject("glm_other_intercept",
                mutant("glm_other_intercept",
                       "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[ipd_mu], beta[ipd_slope]);",
                       "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[2], beta[ipd_slope]);"),
                "logit_spfa", "log_prob")
  # The binomial probability at the average predictor.
  expect_reject("average_predictor",
                mutant("average_predictor",
                       "target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);",
                       "target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], rep_vector(mean(eta_int), n_int), link);"),
                "logit_spfa", "log_prob")
  # A pointwise term that leaves the density alone.
  expect_reject("pointwise_only",
                mutant("pointwise_only",
                       "log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);",
                       "log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link) + 1e-6;"),
                "three_treatments_spfa_logit", "pointwise_log_lik")
  # Aggregate rows of a population weighted equally.
  equal_weights <- mutant(
    "equal_weights",
    "vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);",
    "vector[n_agd_pop[p]] weights = rep_vector(1, n_agd_pop[p]);")
  expect_reject("equal_weights", equal_weights,
                "pooled_aggregate_population_spfa_logit", "estimands")
  expect_reject("equal_weights", equal_weights,
                "logit_relaxed_two_agd_rows", "estimands")
  # Every intercept standardized with the first slope group.
  first_slope_estimand <- mutant(
    "first_slope_estimand",
    "vector[n_cov] b = beta[slope_of_mu[a]];",
    "vector[n_cov] b = beta[1];")
  expect_reject("first_slope_estimand", first_slope_estimand,
                "three_treatments_relaxed_logit", "estimands")
  expect_reject("first_slope_estimand", first_slope_estimand,
                "logit_relaxed", "estimands")
  # An effect against its own intercept's complement in the wrong population.
  expect_reject("effect_wrong_population",
                mutant("effect_wrong_population",
                       "int p = effect_pop[e];",
                       "int p = 1;"),
                "three_treatments_spfa_logit", "estimands")
}

# ---- outputs -----------------------------------------------------------------

parity <- do.call(rbind, records)
write.csv(parity, file.path(out, "parity.csv"), row.names = FALSE)
failed <- parity[!parity$pass, , drop = FALSE]
mutation_table <- if (length(mutations)) do.call(rbind, mutations)
if (!is.null(mutation_table)) {
  write.csv(mutation_table, file.path(out, "mutations.csv"), row.names = FALSE)
}
writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))

# The gradient of a "layout" case is compared with finite differences, so its
# difference is reported apart from the other comparisons.
against_fd <- parity$quantity == "gradient" &
  parity$case %in% names(cases)[vapply(cases, function(c) c$type == "layout",
                                       logical(1))]
largest <- function(rows) {
  if (any(rows)) max(parity$max_abs_err[rows], na.rm = TRUE) else 0
}
cat(sprintf("\n%d cases, %d comparisons, %d failures\n", length(cases),
            nrow(parity), nrow(failed)))
cat(sprintf("largest absolute difference: %.3g (gradient against finite differences: %.3g)\n",
            largest(!against_fd), largest(against_fd)))
if (!is.null(mutation_table)) {
  cat(sprintf("%d of %d mutations rejected\n", sum(mutation_table$rejected),
              nrow(mutation_table)))
}
if (nrow(failed) || (!is.null(mutation_table) && !all(mutation_table$rejected))) {
  print(utils::head(failed, 20L))
  if (!is.null(mutation_table)) print(mutation_table)
  stop("Binary parity gate failed.")
}
writeLines(sprintf("%d cases, %d comparisons, 0 failures", length(cases),
                   nrow(parity)), file.path(out, "SUCCESS.txt"))
