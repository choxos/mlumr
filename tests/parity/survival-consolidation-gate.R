#!/usr/bin/env Rscript
# Survival consolidation gate: the frozen survival programs of
# survival-consolidation-baseline-f3a3942/ against the survival model written
# in R (survival-reference.R) and against the programs in inst/stan.
#
# Usage:
#   Rscript tests/parity/survival-consolidation-gate.R CASES.rds OUTPUT_DIR
#          [--mutations] [--exe-dir DIR] [--only PATTERN]
#
# CASES.rds comes from build-consolidation-cases.R. This script must not load
# mlumr: cmdstanr's model methods link their own copy of TBB, which cannot
# share a process with the package's.
#
# For every case, at each of the unconstrained points the case carries:
#
# * reference: the frozen program against the model written in R, the log
#   density with and without the Jacobian, and every parameter, transformed
#   parameter and generated quantity the program reports, each against what
#   the reference says it must hold. A program variable the reference has no
#   value for fails the case. The reference forms its linear predictors from
#   the covariates and the slope map and never reads the design.
# * candidate: the frozen program against the program in inst/stan that fits
#   the same model on the same data: the log density and its gradient, with
#   and without the Jacobian, and every output, matched by name. The gate
#   counts how many of the log density and gradient comparisons are exactly
#   equal.
#
# The gradient is compared only between programs: the shipped lognormal,
# gamma and generalized gamma gradients carry known errors, so a comparison
# with finite differences would test those and not the programs' agreement.
#
# Acceptance is componentwise, |x - y| <= 1e-8 + 1e-10 * max(|x|, |y|). A
# missing input, a nonfinite value or a mismatch fails the run; nothing is
# skipped. The one exception is between programs: a nonfinite value the two
# programs return identically passes there, and the summary counts such
# comparisons (the shipped generalized gamma gradient is NaN in its second
# shape above 500, which the frozen and inst/stan programs share). The
# largest absolute and relative difference of every comparison (the latter
# relative to max(1, |x|, |y|)) is written to OUTPUT_DIR/parity.csv. The frozen directory is checked against its
# MANIFEST.txt first, so an edit to the baseline fails the run instead of
# moving the target.
#
# --mutations also compiles deliberately wrong copies of the frozen programs,
# puts each in the frozen program's seat and requires the comparison it
# targets to fail against the reference and against the inst/stan program.
# A mutant that throws on a case counts as rejected there.
#
# Before each compilation the script waits while the one-minute load average
# is above 6.

args <- commandArgs(trailingOnly = TRUE)
do_mutations <- "--mutations" %in% args
at <- match(c("--exe-dir", "--only"), args)
option <- function(i) if (is.na(i)) NULL else args[i + 1L]
exe_dir <- option(at[1L])
only <- option(at[2L])
used <- c(which(args == "--mutations"), at[!is.na(at)], at[!is.na(at)] + 1L)
args <- args[!seq_along(args) %in% used]
if (length(args) != 2L) {
  stop("Usage: Rscript survival-consolidation-gate.R CASES.rds OUTPUT_DIR ",
       "[--mutations] [--exe-dir DIR] [--only PATTERN]")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- file.path(root, "inst", "stan")
frozen_dir <- file.path(parity_dir, "survival-consolidation-baseline-f3a3942")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, c("SUCCESS.txt", "parity.csv", "mutations.csv",
                        "sessionInfo.txt")))
if (!requireNamespace("cmdstanr", quietly = TRUE)) stop("cmdstanr is required.")
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "survival-gate",
                       paste0("cmdstan-", cmdstanr::cmdstan_version()))
}
source(file.path(parity_dir, "reuse-cmdstan.R"))
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "survival-reference.R"))
if ("mlumr" %in% loadedNamespaces()) stop("Sourcing the reference loaded mlumr.")

if (!file.exists(cases_file)) stop("Missing cases file: ", cases_file)
cases <- readRDS(cases_file)$cases
if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
if (!length(cases)) stop("No cases selected.")

# ---- frozen baseline ---------------------------------------------------------

manifest <- readLines(file.path(frozen_dir, "MANIFEST.txt"))
pin <- sub("^pin ", "", manifest[1L])
for (entry in strsplit(manifest[-1L], " ", fixed = TRUE)) {
  file <- file.path(frozen_dir, entry[[2L]])
  if (!file.exists(file)) stop("Frozen file missing: ", entry[[2L]])
  hash <- system2("git", c("hash-object", shQuote(file)), stdout = TRUE)
  if (!identical(hash, entry[[1L]])) {
    stop("Frozen file differs from its manifest: ", entry[[2L]])
  }
}

# ---- compilation -------------------------------------------------------------

load_average <- function() {
  if (file.exists("/proc/loadavg")) {
    return(as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1L]][1L]))
  }
  v <- tryCatch(system2("sysctl", c("-n", "vm.loadavg"), stdout = TRUE),
                error = function(e) "")
  as.numeric(strsplit(gsub("[{}]", "", trimws(v)), " +")[[1L]][1L])
}
wait_for_load <- function(limit = 6) {
  repeat {
    load <- load_average()
    if (is.na(load) || load <= limit) return(invisible(load))
    message(sprintf("  load %.2f above %g; waiting", load, limit))
    Sys.sleep(30)
  }
}
models <- new.env()
model <- function(file, include_dir, dir) {
  key <- paste(file, dir)
  if (is.null(models[[key]])) {
    wait_for_load()
    models[[key]] <- compile_model(file, include_dir, dir)
  }
  models[[key]]
}
frozen <- function(stem) {
  model(file.path(frozen_dir, paste0(stem, ".stan")), frozen_dir,
        file.path(exe_dir, "frozen"))
}
candidate <- function(stem) {
  model(file.path(stan_dir, paste0(stem, ".stan")), stan_dir,
        file.path(exe_dir, "candidate"))
}

# ---- comparison rule ---------------------------------------------------------

near <- function(a, b, atol = 1e-8, rtol = 1e-10, same_nonfinite = FALSE) {
  bad <- function(reason) {
    list(pass = FALSE, reason = reason, n = length(a), max_abs = NA_real_,
         max_rel = NA_real_, exact = FALSE)
  }
  if (is.null(a) || is.null(b)) return(bad("missing"))
  a <- as.numeric(a)
  b <- as.numeric(b)
  if (length(a) != length(b)) return(bad("length"))
  if (!all(is.finite(a)) || !all(is.finite(b))) {
    if (same_nonfinite && identical(a, b)) {
      return(list(pass = TRUE, reason = "identical nonfinite", n = length(a),
                  max_abs = 0, max_rel = 0, exact = TRUE))
    }
    return(bad("nonfinite"))
  }
  if (!length(a)) {
    return(list(pass = TRUE, reason = "", n = 0L, max_abs = 0, max_rel = 0,
                exact = TRUE))
  }
  gap <- abs(a - b)
  size <- pmax(abs(a), abs(b))
  list(pass = all(gap <= atol + rtol * size), reason = "", n = length(a),
       max_abs = max(gap), max_rel = max(gap / pmax(1, size)),
       exact = identical(a, b))
}
state <- new.env()
state$records <- list()
state$mutations <- list()
record <- function(case, side, quantity, variable, point, jacobian, res) {
  row <- data.frame(case = case, side = side, quantity = quantity,
                    variable = variable, point = point, jacobian = jacobian,
                    n = res$n, max_abs_err = res$max_abs,
                    max_rel_err = res$max_rel, exact = res$exact,
                    pass = res$pass, reason = res$reason,
                    stringsAsFactors = FALSE)
  state$records[[length(state$records) + 1L]] <- row
  stats::setNames(res$pass, quantity)
}

# The comparison a program variable belongs to.
pointwise <- c("log_lik_ipd", "log_lik_agd", "log_L_ipd")
coefficient <- c("beta_tilde", "allbeta", "mu_index", "mu_comparator", "beta",
                 "beta_index", "beta_comparator", "eta_ipd", "aux_raw",
                 "aux2_raw", "aux_val", "aux_val_cmp", "aux2_val",
                 "aux2_val_cmp", "u_lscoef", "sigma_smooth", "lscoef",
                 "scoef", "scoef_idx", "scoef_cmp")
group_of <- function(name) {
  if (name %in% pointwise) return("pointwise_log_lik")
  if (name %in% coefficient) return("coefficients")
  "estimands"
}

# Returns a named logical vector: did each comparison pass at every point?
compare <- function(case, seat = NULL) {
  d <- case$data
  old <- skeleton(seat %||% frozen(case$stem), d)
  new <- skeleton(candidate(case$stem), d)
  passed <- logical(0)
  for (k in names(case$points)) {
    u <- case$points[[k]]
    for (jac in c(FALSE, TRUE)) {
      lp_old <- old$log_prob(u, jacobian = jac)
      lp_new <- new$log_prob(u, jacobian = jac)
      grad_old <- old$grad_log_prob(u, jacobian = jac)
      grad_new <- new$grad_log_prob(u, jacobian = jac)
      passed <- c(passed,
                  record(case$id, "reference", "log_prob", "", k, jac,
                         near(survival_lp(d, u, jac), lp_old)),
                  record(case$id, "candidate", "log_prob", "", k, jac,
                         near(lp_old, lp_new, same_nonfinite = TRUE)),
                  record(case$id, "candidate", "gradient", "", k, jac,
                         near(grad_old, grad_new, same_nonfinite = TRUE)))
    }
    v_old <- old$constrain_variables(u, transformed_parameters = TRUE,
                                     generated_quantities = TRUE)
    v_new <- new$constrain_variables(u, transformed_parameters = TRUE,
                                     generated_quantities = TRUE)
    want <- two_treatment_outputs(d, u)
    if (!identical(names(v_old), names(v_new))) {
      passed <- c(passed, record(case$id, "candidate", "names", "", k, NA,
                                 near(NULL, NULL)))
    }
    for (name in names(v_old)) {
      g <- group_of(name)
      expected <- want[[name]]
      # A size-zero parameter (the exponential's shape) has nothing to hold.
      if (is.null(expected) && !length(v_old[[name]])) expected <- numeric(0)
      passed <- c(passed,
                  record(case$id, "candidate", g, name, k, NA,
                         near(v_old[[name]], v_new[[name]],
                              same_nonfinite = TRUE)))
      if (name != "beta_tilde") {
        passed <- c(passed, record(case$id, "reference", g, name, k, NA,
                                   near(expected, v_old[[name]])))
      }
    }
  }
  vapply(split(passed, names(passed)), all, logical(1))
}

cat(sprintf("Frozen baseline pin %s; %d cases\n", pin, length(cases)))
started <- Sys.time()
for (case in cases) {
  t0 <- Sys.time()
  ok <- compare(case)
  verdict <- "pass"
  if (!all(ok)) verdict <- paste("FAIL:", paste(names(ok)[!ok], collapse = ", "))
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("%-46s %s (%.0f s)\n", case$id, verdict, seconds))
}

# ---- mutation controls -------------------------------------------------------

# A copy of a frozen program with one line changed. The line must be the only
# one holding `pattern`, unless `occurrence` picks one of several (the model
# block comes before the generated quantities). It compiles against the
# frozen includes.
mutant <- function(stem, name, pattern, replacement, occurrence = NULL) {
  source_text <- readLines(file.path(frozen_dir, paste0(stem, ".stan")))
  hit <- grep(pattern, source_text, fixed = TRUE)
  if (is.null(occurrence) && length(hit) != 1L) {
    stop("Mutation ", name, " of ", stem, " must match one line.")
  }
  hit <- hit[occurrence %||% 1L]
  if (is.na(hit)) stop("Mutation ", name, " of ", stem, " matched nothing.")
  source_text[hit] <- sub(pattern, replacement, source_text[hit], fixed = TRUE)
  dir <- file.path(exe_dir, "mutants", stem, name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(dir, paste0(stem, ".stan"))
  # Rewritten only when it changes, so that a compiled mutant is reused.
  if (!file.exists(file) || !identical(readLines(file), source_text)) {
    writeLines(source_text, file)
  }
  model(file, frozen_dir, dir)
}
# `reject` names, for each case the mutant must fail, the comparison that
# must fail there, against the reference and against the inst/stan program.
mutate <- function(stem, name, pattern, replacement, reject, occurrence = NULL) {
  absent <- !names(reject) %in% names(cases)
  if (any(absent) && is.null(only)) {
    stop("Mutation case missing: ", paste(names(reject)[absent], collapse = ", "))
  }
  reject <- reject[!absent]
  if (!length(reject)) return(invisible())
  mod <- mutant(stem, name, pattern, replacement, occurrence)
  for (id in names(reject)) {
    keep <- length(state$records)
    threw <- tryCatch({
      compare(cases[[id]], mod)
      FALSE
    }, error = function(e) {
      message("  ", name, " threw on ", id, ": ", conditionMessage(e))
      TRUE
    })
    mine <- NULL
    if (length(state$records) > keep) {
      mine <- do.call(rbind, state$records[(keep + 1L):length(state$records)])
    }
    # A mutant's comparisons are its own evidence, not the gate's.
    state$records <- state$records[seq_len(keep)]
    target <- reject[[id]]
    failed_on <- function(side) {
      hit <- mine$side == side & mine$quantity %in% c(target, "names")
      threw || any(!mine$pass[hit])
    }
    row <- data.frame(mutation = name, program = stem, case = id,
                      must_fail = target,
                      rejected_by_reference = failed_on("reference"),
                      rejected_by_candidate = failed_on("candidate"),
                      threw = threw, stringsAsFactors = FALSE)
    state$mutations[[length(state$mutations) + 1L]] <- row
  }
}

if (do_mutations) {
  par_spfa <- "mlumr_survival_spfa"
  par_relaxed <- "mlumr_survival_relaxed"
  spl <- "mlumr_survival_mspline_spfa"
  # The comparator arm's likelihood under the index study's shape.
  mutate(par_spfa, "comparator_index_shape",
         "eta_agd_arm[a][m], aux_val_cmp, aux2_val_cmp);",
         "eta_agd_arm[a][m], aux_val, aux2_val);", occurrence = 1L,
         reject = c(weibull_spfa_study = "log_prob"))
  mutate(spl, "comparator_index_shape",
         "real h0  = dot_product(b_agd[j], scoef_cmp);",
         "real h0  = dot_product(b_agd[j], scoef_idx);", occurrence = 1L,
         reject = c(mspline_spfa_study = "log_prob"))
  # The integration average divided by one point too few.
  for (s in c(par_spfa, spl)) {
    mutate(s, "integration_points_minus_one",
           "agd_ll[j] = log_sum_exp(ll) - log(n_int);",
           "agd_ll[j] = log_sum_exp(ll) - log(n_int - 1);",
           reject = stats::setNames("log_prob", if (s == spl) {
             "mspline_spfa_none"
           } else {
             "weibull_spfa_none"
           }))
  }
  # Tied pseudo-individuals counted once.
  for (s in c(par_spfa, spl)) {
    mutate(s, "multiplicities_dropped",
           "target += dot_product(to_vector(agd_count), agd_ll);",
           "target += sum(agd_ll);",
           reject = stats::setNames("log_prob", if (s == spl) {
             "mspline_spfa_tied"
           } else {
             "weibull_spfa_tied"
           }))
  }
  # The comparator's delayed entry ignored.
  mutate(par_spfa, "comparator_entry_ignored",
         "agd_delay_time[j], agd_status[j],", "0, agd_status[j],",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"))
  mutate(spl, "comparator_entry_ignored",
         "real dH_et = fmax(dot_product(ib_agd[j] - ib_agd_delay[j], scoef_cmp), 0);",
         "real dH_et = fmax(dot_product(ib_agd[j], scoef_cmp), 0);",
         occurrence = 1L, reject = c(mspline_spfa_mixed_entry = "log_prob"))
  # The lower bound of a comparator interval read from its upper bound.
  mutate(par_spfa, "interval_lower_from_time",
         "ll[m] = surv_ll_status(dist, agd_time[j], agd_start_time[j],",
         "ll[m] = surv_ll_status(dist, agd_time[j], agd_time[j],",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"))
  mutate(spl, "interval_lower_from_time",
         "real dH_es = fmax(dot_product(ib_agd_start[j] - ib_agd_delay[j], scoef_cmp), 0);",
         "real dH_es = fmax(dot_product(ib_agd[j] - ib_agd_delay[j], scoef_cmp), 0);",
         occurrence = 1L, reject = c(mspline_spfa_mixed_entry = "log_prob"))
  # The comparator's predictions under the index study's shape.
  mutate(par_spfa, "comparator_cells_index_shape",
         "surv_comparator_comparator[p] = mean_surv(dist, t, eta_cmp_cp, aux_val_cmp, aux2_val_cmp);",
         "surv_comparator_comparator[p] = mean_surv(dist, t, eta_cmp_cp, aux_val, aux2_val);",
         reject = c(weibull_spfa_study = "estimands"))
  mutate(spl, "comparator_cells_index_shape",
         "real H0c = dot_product(pred_ibasis_cmp[p], scoef_cmp);",
         "real H0c = dot_product(pred_ibasis_cmp[p], scoef_idx);",
         reject = c(mspline_spfa_study = "estimands"))
  # The index treatment's predictions on the comparator study's knots.
  mutate(spl, "index_cells_comparator_bases",
         "real H0i = dot_product(pred_ibasis[p], scoef_idx);",
         "real H0i = dot_product(pred_ibasis_cmp[p], scoef_idx);",
         reject = c(mspline_spfa_study = "estimands"))
  # The closed-form effect kept when the two studies' shapes differ.
  mutate(par_spfa, "closed_form_effect_kept",
         "if (n_strata > 1 && nonexp && dist <= 3) {", "if (0) {",
         reject = c(weibull_spfa_study = "estimands"))
  mutate(spl, "closed_form_effect_kept", "if (n_strata > 1) {", "if (0) {",
         reject = c(mspline_spfa_study = "estimands"))
  # An effect with its treatments swapped.
  mutate(par_spfa, "effect_treatments_swapped",
         "loghr_index[p]                = lmh_ii - lmh_ci;",
         "loghr_index[p]                = lmh_ci - lmh_ii;",
         reject = c(weibull_spfa_none = "estimands"))
  mutate(spl, "effect_treatments_swapped",
         "rmst_diff_comparator = rmst_index_comparator - rmst_comparator_comparator;",
         "rmst_diff_comparator = rmst_comparator_comparator - rmst_index_comparator;",
         reject = c(mspline_spfa_none = "estimands"))
  # The comparator population holding the first arm's points in place of
  # every arm's.
  for (s in c(par_spfa, spl)) {
    mutate(s, "population_first_arm_only",
           "X_int_all[((a - 1) * n_int + 1):(a * n_int)] = X_int[a];",
           "X_int_all[((a - 1) * n_int + 1):(a * n_int)] = X_int[1];",
           reject = stats::setNames("estimands", if (s == spl) {
             "mspline_spfa_three_arms"
           } else {
             "weibull_spfa_three_arms"
           }))
  }
  # The first shape given the second shape's prior.
  mutate(par_spfa, "aux2_prior_for_aux",
         "target += log_prior_sigma(aux_raw[1, s], prior_aux_location, prior_aux_scale,",
         "target += log_prior_sigma(aux_raw[1, s], prior_aux2_location, prior_aux2_scale,",
         reject = c(gengamma_spfa_study = "log_prob"))
  # Relaxed: the comparator's slopes read from the index group, and given the
  # index group's prior.
  mutate(par_relaxed, "comparator_slopes_from_index",
         "vector[n_cov] beta_comparator = segment(allbeta, 3 + n_cov, n_cov);",
         "vector[n_cov] beta_comparator = segment(allbeta, 3, n_cov);",
         reject = c(lognormal_relaxed_study = "coefficients"))
  mutate(par_relaxed, "comparator_slope_prior_from_index",
         "target += log_prior_vector(beta_comparator, prior_beta_comparator_mean,",
         "target += log_prior_vector(beta_comparator, prior_beta_mean,",
         reject = c(weibull_relaxed_study = "log_prob"))
}

# ---- outputs -----------------------------------------------------------------

parity <- do.call(rbind, state$records)
write.csv(parity, file.path(out, "parity.csv"), row.names = FALSE)
failed <- parity[!parity$pass, , drop = FALSE]
mutation_table <- NULL
if (length(state$mutations)) mutation_table <- do.call(rbind, state$mutations)
if (!is.null(mutation_table)) {
  write.csv(mutation_table, file.path(out, "mutations.csv"), row.names = FALSE)
}
writeLines(c(paste("Frozen baseline pin:", pin),
             paste("CmdStan:", cmdstanr::cmdstan_version()),
             capture.output(utils::sessionInfo())),
           file.path(out, "sessionInfo.txt"))

largest <- function(rows, column) {
  if (any(rows)) max(parity[[column]][rows], na.rm = TRUE) else 0
}
n_points <- sum(vapply(cases, function(x) length(x$points), 1L))
exact_rows <- parity$side == "candidate" &
  parity$quantity %in% c("log_prob", "gradient")
summary_lines <- c(
  sprintf("%d cases, %d points, %d comparisons, %d failures",
          length(cases), n_points, nrow(parity), nrow(failed)),
  sprintf(paste("frozen and inst/stan programs: %d of %d log density and",
                "gradient comparisons exactly equal, %d of them identically",
                "nonfinite"),
          sum(parity$exact[exact_rows]), sum(exact_rows),
          sum(parity$reason[exact_rows] == "identical nonfinite")),
  "largest differences (relative to max(1, |x|, |y|)):"
)
for (side in c("reference", "candidate")) {
  for (q in c("log_prob", "gradient", "coefficients", "estimands",
              "pointwise_log_lik")) {
    rows <- parity$side == side & parity$quantity == q
    if (any(rows)) {
      line <- sprintf("  %-9s %-17s %6d comparisons, %.3g absolute, %.3g relative",
                      side, q, sum(rows), largest(rows, "max_abs_err"),
                      largest(rows, "max_rel_err"))
      summary_lines <- c(summary_lines, line)
    }
  }
}
rejected <- TRUE
if (!is.null(mutation_table)) {
  rejected <- mutation_table$rejected_by_reference &
    mutation_table$rejected_by_candidate
  line <- sprintf("%d of %d mutation controls rejected by both comparisons (%d threw)",
                  sum(rejected), length(rejected), sum(mutation_table$threw))
  summary_lines <- c(summary_lines, line)
} else if (do_mutations) {
  summary_lines <- c(summary_lines,
                     "no mutation control applies to the selected cases")
}
seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
summary_lines <- c(summary_lines, sprintf("%.0f s", seconds))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (nrow(failed) || !all(rejected)) {
  print(utils::head(failed, 20L))
  if (!is.null(mutation_table)) print(mutation_table)
  stop("Survival consolidation gate failed.")
}
writeLines(summary_lines, file.path(out, "SUCCESS.txt"))
