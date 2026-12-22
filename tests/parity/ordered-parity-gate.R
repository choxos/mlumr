#!/usr/bin/env Rscript
# Ordered parity gate: the ordered categorical program against the model
# written in R from its definition (ordered-program-reference.R).
#
# Usage:
#   Rscript tests/parity/ordered-parity-gate.R CASES.rds OUTPUT_DIR
#          [--mutations] [--exe-dir DIR] [--only PATTERN] [--list]
#
# CASES.rds comes from build-ordered-cases.R. This script must not load mlumr:
# cmdstanr's model methods link their own copy of TBB, which cannot share a
# process with the package's. It reads R/ordered.R as plain functions.
#
# At the shared unconstrained points (the origin and six seeded draws) and the
# points each case adds, on cmdstanr's model methods:
#
# * the log density without and with the Jacobian of the positive
#   parameters, against the R density;
# * its gradient, both ways, against the analytic gradient of the R density
#   (`ord_grad_analytic()`), and that analytic gradient against Richardson
#   central differences of the R density, a check of the reference;
# * the pointwise log likelihood of every patient and aggregate row;
# * coarsening: every row's log likelihood against the same row formed from
#   per point sums of one-category masses;
# * the generated quantities and parameters: the log category masses, both
#   tails, the cut points and the intercepts;
# * for a QR case, the same program on the unrotated design at the
#   corresponding coefficients: log density both ways and every output.
#
# Then two identities against the binary program: at two categories the log
# density, the pointwise terms and the population probabilities are the
# binary program's on the same data (category 2 the event); and a row
# dichotomized at cut k is the binomial row at intercept mu - c_k.
#
# Acceptance is componentwise, |x - y| <= atol + rtol * max(|x|, |y|), with
# atol = 1e-8 and rtol = 1e-10; the program's gradient against the analytic
# one with atol = 1e-8 and rtol = 1e-8, under every link (the ordered
# functions have exact derivatives, so there is no probit allowance); the
# analytic gradient against finite differences with atol = 1e-7 plus the
# rounding bound of the differences (`ord_grad()`) and rtol = 1e-6. The binary program's
# probit gradient carries the error of Stan's std_normal_lcdf() derivative, so
# the two-category identity compares probit gradients within the allowance
# of layout-reference.R and says so. A missing input, a nonfinite value or a
# mismatch fails the run.
#
# --mutations also compiles deliberately wrong copies of the program, and
# runs data controls, each of which the gate must reject.
# OUTPUT_DIR receives parity.csv, mutations.csv, cmdstan_values.rds (the log
# density and gradient at every point, read by ordered-rstan-check.R) and
# SUCCESS.txt.

# Run state: the arguments left to read, and what the comparisons record.
state <- new.env()
state$args <- commandArgs(trailingOnly = TRUE)
state$records <- list()
state$values <- list()
state$mutations <- list()
take_flag <- function(name) {
  hit <- name %in% state$args
  state$args <- setdiff(state$args, name)
  hit
}
take_option <- function(name) {
  hit <- match(name, state$args)
  if (is.na(hit)) return(NULL)
  value <- state$args[hit + 1L]
  state$args <- state$args[-c(hit, hit + 1L)]
  value
}
do_mutations <- take_flag("--mutations")
exe_dir <- take_option("--exe-dir")
only <- take_option("--only")
list_only <- take_flag("--list")
args <- state$args
if (length(args) != 2L) {
  stop("Usage: Rscript ordered-parity-gate.R CASES.rds OUTPUT_DIR ",
       "[--mutations] [--exe-dir DIR] [--only PATTERN] [--list]")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- file.path(root, "inst", "stan")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, c("SUCCESS.txt", "parity.csv", "mutations.csv",
                        "cmdstan_values.rds", "sessionInfo.txt")))
if (!requireNamespace("cmdstanr", quietly = TRUE)) stop("cmdstanr is required.")
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "ordered-gate",
                       paste0("cmdstan-", cmdstanr::cmdstan_version()))
}
source(file.path(parity_dir, "reuse-cmdstan.R"))
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "ordered-program-reference.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

if (!file.exists(cases_file)) stop("Missing cases file: ", cases_file)
all_cases <- readRDS(cases_file)
cases <- all_cases
if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
if (!length(cases)) stop("No cases selected.")

# ---- comparison rule ---------------------------------------------------------

near <- function(a, b, atol = 1e-8, rtol = 1e-10) {
  bad <- function(reason) {
    list(pass = FALSE, reason = reason, n = length(a), max_abs = NA_real_)
  }
  a <- as.numeric(a)
  b <- as.numeric(b)
  if (length(a) != length(b)) return(bad("length"))
  if (!all(is.finite(a)) || !all(is.finite(b))) {
    return(bad("nonfinite"))
  }
  if (!length(a)) return(list(pass = TRUE, reason = "", n = 0L, max_abs = 0))
  gap <- abs(a - b)
  list(pass = all(gap <= atol + rtol * pmax(abs(a), abs(b))), reason = "",
       n = length(a), max_abs = max(gap))
}
record <- function(case_id, quantity, point, res) {
  state$records[[length(state$records) + 1L]] <- data.frame(
    case = case_id, quantity = quantity, point = point, n = res$n,
    max_abs_err = res$max_abs, pass = res$pass, reason = res$reason,
    stringsAsFactors = FALSE
  )
  invisible(res$pass)
}

# ---- models ------------------------------------------------------------------

models <- new.env()
model <- function(stem, source_dir = stan_dir, dir = exe_dir,
                  file = file.path(source_dir, paste0(stem, ".stan"))) {
  key <- paste(stem, dir)
  if (is.null(models[[key]])) {
    models[[key]] <- compile_model(file, source_dir, dir)
  }
  models[[key]]
}
outputs <- function(fit, u) {
  fit$constrain_variables(u, transformed_parameters = TRUE,
                          generated_quantities = TRUE)
}

# ---- comparisons -------------------------------------------------------------

estimand_names <- c("log_mass_pop", "log_exceed_pop", "log_below_pop", "cut",
                    "mu")
compare_case <- function(case, candidate = NULL, keep_values = FALSE) {
  d <- case$data
  cand <- skeleton(candidate %||% model("mlumr_ordered"), d)
  ok <- c(log_prob = TRUE, log_prob_jacobian = TRUE, gradient = TRUE,
          gradient_jacobian = TRUE, pointwise_log_lik = TRUE,
          coarsening = TRUE, estimands = TRUE, lprior = TRUE)
  pts <- ord_points(case)
  for (k in seq_along(pts)) {
    u <- pts[[k]]
    terms <- ord_terms(d, u)
    lp <- as.numeric(cand$log_prob(u, jacobian = FALSE))
    lpj <- as.numeric(cand$log_prob(u, jacobian = TRUE))
    grad <- as.numeric(cand$grad_log_prob(u, jacobian = FALSE))
    gradj <- as.numeric(cand$grad_log_prob(u, jacobian = TRUE))
    if (keep_values) {
      state$values[[case$id]][[k]] <- list(u = u, lp = lp, lpj = lpj,
                                           grad = grad, gradj = gradj)
    }
    ok["log_prob"] <- ok["log_prob"] &
      record(case$id, "log_prob", k, near(sum(unlist(terms)), lp))
    ok["log_prob_jacobian"] <- ok["log_prob_jacobian"] &
      record(case$id, "log_prob_jacobian", k, near(ord_lp(d, u, TRUE), lpj))
    # The program's gradients against the reference's analytic ones, with
    # no allowance; the analytic gradient against finite differences of the
    # reference's density, which checks the reference and not the program.
    an <- ord_grad_analytic(d, u)
    ok["gradient"] <- ok["gradient"] & record(
      case$id, "gradient", k, near(an, grad, atol = 1e-8, rtol = 1e-8)
    )
    ok["gradient_jacobian"] <- ok["gradient_jacobian"] & record(
      case$id, "gradient_jacobian", k,
      near(ord_grad_analytic(d, u, TRUE), gradj, atol = 1e-8, rtol = 1e-8)
    )
    if (keep_values) {
      fd <- ord_grad(d, u)
      record(case$id, "reference_gradient_fd", k,
             near(fd, an, atol = 1e-7 + attr(fd, "rounding"), rtol = 1e-6))
    }
    v <- outputs(cand, u)
    ok["pointwise_log_lik"] <- ok["pointwise_log_lik"] & record(
      case$id, "pointwise_log_lik", k,
      near(c(terms$ipd, terms$agd), c(v$log_lik_ipd, v$log_lik_agd))
    )
    by_cat <- vapply(seq_len(d$n_agd_rows), function(r) {
      ord_row_by_categories(d, u, r)
    }, numeric(1))
    ok["coarsening"] <- ok["coarsening"] & record(
      case$id, "coarsening", k, near(by_cat, v$log_lik_agd)
    )
    lprior <- ord_prior_parts(d, u)
    ok["lprior"] <- ok["lprior"] & record(
      case$id, "lprior", k,
      near(c(lprior, sum(lprior)), c(v$lprior_parts, v$lprior))
    )
    want <- ord_estimands(d, u)
    for (name in estimand_names) {
      ok["estimands"] <- ok["estimands"] & record(
        case$id, name, k, near(want[[name]], v[[name]])
      )
    }
  }
  ok
}

# The unrotated point that corresponds to u on the QR scale.
unrotated_point <- function(d, u) {
  parts <- ord_split(d, u)
  n_bt <- length(parts$beta_tilde)
  if (hierarchical(d)) {
    slope <- d$n_mu + seq_len(d$n_slope_par)
    bt <- drop(d$R_inv[slope, slope, drop = FALSE] %*% parts$beta_tilde)
  } else {
    bt <- drop(d$R_inv %*% parts$beta_tilde)
  }
  c(bt, u[-seq_len(n_bt)])
}
compare_unrotated <- function(case) {
  d <- case$data
  rot <- skeleton(model("mlumr_ordered"), d)
  plain <- skeleton(model("mlumr_ordered"), case$unrotated)
  pass <- TRUE
  for (k in seq_along(pts <- ord_points(case))) {
    u <- pts[[k]]
    u0 <- unrotated_point(d, u)
    for (jac in c(FALSE, TRUE)) {
      pass <- pass & record(case$id, paste0("qr_invariance_log_prob",
                                            if (jac) "_jacobian"), k,
                            near(rot$log_prob(u, jacobian = jac),
                                 plain$log_prob(u0, jacobian = jac)))
    }
    a <- outputs(rot, u)
    b <- outputs(plain, u0)
    for (name in c(estimand_names, "log_lik_ipd", "log_lik_agd", "allbeta")) {
      pass <- pass & record(case$id, paste0("qr_invariance_", name), k,
                            near(a[[name]], b[[name]]))
    }
  }
  pass
}

# Two categories: the binary program on the same data, category 2 the event.
compare_binary_c2 <- function(case) {
  d <- case$data
  ordered <- skeleton(model("mlumr_ordered"), d)
  binary <- skeleton(model("mlumr_binary"), ord_binary_twin(d, 1L))
  probit <- d$link == 2L
  pass <- TRUE
  for (k in seq_along(pts <- ord_points(case))) {
    u <- pts[[k]]
    for (jac in c(FALSE, TRUE)) {
      pass <- pass & record(case$id, paste0("binary_c2_log_prob",
                                            if (jac) "_jacobian"), k,
                            near(ordered$log_prob(u, jacobian = jac),
                                 binary$log_prob(u, jacobian = jac)))
    }
    g_ord <- as.numeric(ordered$grad_log_prob(u, jacobian = FALSE))
    g_bin <- as.numeric(binary$grad_log_prob(u, jacobian = FALSE))
    slack <- if (probit) probit_slack * max(abs(g_ord)) else 0
    pass <- pass & record(case$id, if (probit) "binary_c2_gradient_probit_slack"
                          else "binary_c2_gradient", k,
                          near(g_ord, g_bin, atol = 1e-8 + slack))
    a <- outputs(ordered, u)
    b <- outputs(binary, u)
    pass <- pass & record(case$id, "binary_c2_log_lik", k,
                          near(c(a$log_lik_ipd, a$log_lik_agd),
                               c(b$log_lik_ipd, b$log_lik_agd)))
    pass <- pass & record(case$id, "binary_c2_log_p_pop", k,
                          near(a$log_exceed_pop, b$log_p_pop))
    pass <- pass & record(case$id, "binary_c2_log_q_pop", k,
                          near(a$log_below_pop, b$log_q_pop))
  }
  pass
}

# Every row dichotomized at cut 2: each row's log likelihood is the binomial
# row of the binary program at intercept mu - c_2.
compare_dichotomized <- function(case, cut = 2L) {
  d <- case$data
  if (hierarchical(d) || d$qr == 1L) stop("The identity case has no QR.")
  ordered <- skeleton(model("mlumr_ordered"), d)
  binary <- skeleton(model("mlumr_binary"), ord_binary_twin(d, cut))
  pass <- TRUE
  for (k in seq_along(pts <- ord_points(case))) {
    u <- pts[[k]]
    parts <- ord_split(d, u)
    c_k <- ord_estimands(d, u)$cut[ord_set_of_mu(d), cut]
    bt <- parts$beta_tilde
    bt[seq_len(d$n_mu)] <- bt[seq_len(d$n_mu)] - c_k
    pass <- pass & record(case$id, "binomial_row_identity", k,
                          near(outputs(ordered, u)$log_lik_agd,
                               outputs(binary, bt)$log_lik_agd))
  }
  pass
}

if (list_only) {
  for (case in cases) cat("case", case$id, length(ord_points(case)), "points\n")
  quit(save = "no")
}

for (case in cases) {
  cat(sprintf("%-44s", case$id))
  ok <- compare_case(case, keep_values = TRUE)
  if (!is.null(case$unrotated)) ok["qr_invariance"] <- compare_unrotated(case)
  if (case$data$n_cat == 2L) ok["binary_c2"] <- compare_binary_c2(case)
  if (grepl("dichotomized", case$id)) {
    ok["binomial_row"] <- compare_dichotomized(case)
  }
  cat(if (all(ok)) "pass" else paste("FAIL:", paste(names(ok)[!ok],
                                                    collapse = ", ")), "\n")
}
saveRDS(state$values, file.path(out, "cmdstan_values.rds"))

# ---- mutation controls -------------------------------------------------------

# A copy of the program with one line changed, in the program or, with
# `include`, in that include (the copy then compiles with its own include
# directory). The line must be the only one holding `pattern`, unless
# `occurrence` picks one.
mutant <- function(name, pattern, replacement, occurrence = NULL,
                   include = NULL) {
  edited <- if (is.null(include)) {
    file.path(stan_dir, "mlumr_ordered.stan")
  } else {
    file.path(stan_dir, "include", include)
  }
  text <- readLines(edited)
  hit <- grep(pattern, text, fixed = TRUE)
  if (is.null(occurrence) && length(hit) != 1L) {
    stop("Mutation ", name, " must match one line of ", basename(edited), ".")
  }
  hit <- hit[occurrence %||% 1L]
  if (is.na(hit)) stop("Mutation ", name, " matched nothing.")
  text[hit] <- sub(pattern, replacement, text[hit], fixed = TRUE)
  dir <- file.path(exe_dir, "mutants", name)
  dir.create(file.path(dir, "include"), recursive = TRUE, showWarnings = FALSE)
  put <- function(lines, file) {
    if (!file.exists(file) || !identical(readLines(file), lines)) {
      writeLines(lines, file)
    }
  }
  file <- file.path(dir, "mlumr_ordered.stan")
  put(if (is.null(include)) text else
        readLines(file.path(stan_dir, "mlumr_ordered.stan")), file)
  for (f in list.files(file.path(stan_dir, "include"), pattern = "[.]stan$")) {
    put(if (identical(f, include)) text
        else readLines(file.path(stan_dir, "include", f)),
        file.path(dir, "include", f))
  }
  model(paste("mutant", name), dir, dir, file)
}
# `reject` names, for each case the control must fail, the comparison that
# must fail there.
run_control <- function(name, reject, run) {
  absent <- !names(reject) %in% names(all_cases)
  if (any(absent)) stop("Mutation case missing: ", names(reject)[absent])
  for (id in names(reject)) {
    keep <- length(state$records)
    ok <- tryCatch(run(all_cases[[id]]), error = function(e) {
      message("  ", name, " threw on ", id, ": ", conditionMessage(e))
      structure(c(log_prob = FALSE, log_prob_jacobian = FALSE,
                  gradient = FALSE, gradient_jacobian = FALSE,
                  pointwise_log_lik = FALSE, coarsening = FALSE,
                  estimands = FALSE, lprior = FALSE), threw = TRUE)
    })
    state$records <- state$records[seq_len(keep)]
    state$mutations[[length(state$mutations) + 1L]] <- data.frame(
      mutation = name, case = id, must_fail = reject[[id]],
      rejected = !ok[[reject[[id]]]], threw = isTRUE(attr(ok, "threw")),
      stringsAsFactors = FALSE
    )
    cat(sprintf("  %-38s %-40s %s\n", name, id,
                if (!ok[[reject[[id]]]]) "rejected" else "NOT REJECTED"))
  }
}
mutate <- function(name, pattern, replacement, reject, occurrence = NULL,
                   include = NULL) {
  run_control(name, reject, function(case) {
    compare_case(case, mutant(name, pattern, replacement, occurrence,
                              include))
  })
}
mutate_data <- function(name, change, reject) {
  run_control(name, reject, function(case) {
    case$data <- change(case$data)
    compare_case(case)
  })
}

if (do_mutations) {
  cat("\nmutation controls\n")
  # Group probabilities of a row as the difference of its averaged tails:
  # equal in exact arithmetic, lost where the row's points lie far apart.
  averaged_tails <- paste(
    "  if (k == 0) return negative_infinity();",
    "  if (lo > 0 && hi < num_elements(cut) + 1) {",
    "    vector[n_points] up;",
    "    vector[n_points] dn;",
    "    int m = 0;",
    "    for (i in 1:n_points) {",
    "      if (log_w[i] > negative_infinity()) {",
    "        m += 1;",
    "        up[m] = log_w[i] + ordered_log_exceed(eta[i] - cut[lo], link);",
    "        dn[m] = log_w[i] + ordered_log_exceed(eta[i] - cut[hi], link);",
    "      }",
    "    }",
    "    return log_diff_exp(log_sum_exp(head(up, m)), log_sum_exp(head(dn, m)));",
    "  }",
    sep = "\n"
  )
  mutate("averaged_tail_difference", "  if (k == 0) return negative_infinity();",
         averaged_tails, include = "ordered_functions.stan",
         reject = c(c4_far_apart_logit = "log_prob",
                    c4_far_apart_probit = "estimands"))
  # Every category of a row read as reported.
  mutate("mask_ignored", "target += ordered_row_lpmf(r_agd[k] | reported[k], eta_int,",
         "target += ordered_row_lpmf(r_agd[k] | rep_array(1, n_cat), eta_int,",
         reject = c(c4_relaxed_treatment_cuts_logit = "log_prob",
                    c5_study_intercepts_cloglog = "log_prob",
                    net_partial_relax_logit = "log_prob"))
  # Each row given the cut points of the other treatment's set.
  mutate("cut_sets_swapped", "int t = set_of_mu[mu_agd[k]];",
         "int t = n_set + 1 - set_of_mu[mu_agd[k]];",
         reject = c(c4_relaxed_treatment_cuts_probit = "log_prob",
                    net_hier_class_treatment_cuts_probit = "log_prob"))
  # The gap prior without the log density of its anchor map, by link.
  mutate("gap_prior_jacobian_dropped_logit",
         "if (link == 1) lp += -log1p_exp(-z) - log1p_exp(z);",
         "if (link == 1) lp += 0;", include = "ordered_functions.stan",
         reject = c(c4_relaxed_treatment_cuts_logit = "log_prob",
                    c6_qr_logit = "log_prob"))
  mutate("gap_prior_jacobian_dropped_probit",
         "else if (link == 2) lp += std_normal_lpdf(z);",
         "else if (link == 2) lp += 0;", include = "ordered_functions.stan",
         reject = c(c5_study_intercepts_probit = "log_prob"))
  mutate("gap_prior_jacobian_dropped_cloglog", "else lp += z - exp(z);",
         "else lp += 0;", include = "ordered_functions.stan",
         reject = c(c6_qr_cloglog = "log_prob"))
  # The Student t on the log without the derivative of the log.
  mutate("log_prior_without_derivative",
         "student_t_lpdf(log(sigma) | df, location, scale) - log(sigma);",
         "student_t_lpdf(log(sigma) | df, location, scale);",
         include = "priors_functions.stan",
         reject = c(prior_families_c5_gap_prior_1_probit = "log_prob"))
  # The cut points' component of the stored log prior dropped, by prior.
  mutate("lprior_no_dirichlet",
         "lprior_parts[k] += ordered_dirichlet_gap_lpdf(cut_gap[t] | link);",
         "lprior_parts[k] += 0;",
         reject = c(c4_relaxed_treatment_cuts_logit = "lprior"))
  mutate("lprior_no_gap", "lprior_parts[k] += log_prior_sigma(cut_gap[t][g],",
         "lprior_parts[k] += 0 * log_prior_sigma(cut_gap[t][g],",
         reject = c(c5_gap_prior_1_probit = "lprior"))
  # Every set given the prior of the first.
  mutate("one_gap_prior_for_every_set",
         "target += ordered_dirichlet_gap_lpdf(cut_gap[t] | link);",
         "target += ordered_dirichlet_gap_lpdf(cut_gap[1] | link);",
         reject = c(c4_relaxed_treatment_cuts_cloglog = "log_prob"))
  # The pointwise log likelihood of every row read at the first row's
  # intercept and slopes.
  mutate("row_wrong_intercept", "int a = mu_agd[k];", "int a = mu_agd[1];",
         reject = c(c3_three_treatments_logit = "pointwise_log_lik",
                    net_hier_spfa_cloglog = "pointwise_log_lik"))
  # The design rows of two rows with different intercepts swapped: the
  # program reads the design, the reference the intercept indexes.
  mutate_data("row_design_swapped", function(d) {
    d$Xq_int[c(1L, 2L), , ] <- d$Xq_int[c(2L, 1L), , ]
    d
  }, reject = c(c3_three_treatments_cloglog = "log_prob"))
  # QR: the rows read the rotated design with the original-scale
  # coefficients, and (a data control) the rotation applied to the patients'
  # rows but not to the aggregate rows.
  mutate("qr_rows_original_coefficients",
         "vector[n_int] eta_int = Xq_int[k] * (hierarchical ? coef_h : beta_tilde);",
         "vector[n_int] eta_int = Xq_int[k] * (hierarchical ? coef_h : allbeta);",
         reject = c(c6_qr_probit = "log_prob",
                    net_slope_class_qr_probit = "log_prob"))
  run_control("qr_rotation_patients_only",
              c(c6_qr_logit = "log_prob",
                net_hier_partial_relax_qr_logit = "log_prob"),
              function(case) {
                case$data$Xq_int <- case$unrotated$Xq_int
                compare_case(case)
              })
  # The link code shifted by one.
  mutate("link_shifted", "log_w_int[k], cut[t], cut_gap[t], link);",
         "log_w_int[k], cut[t], cut_gap[t], link % 3 + 1);", occurrence = 1L,
         reject = c(c2_spfa_logit = "log_prob", c4_strata_probit = "log_prob",
                    c5_study_intercepts_cloglog = "log_prob"))
  # The pin moved to the last cut point.
  mutate("pin_moved_to_last",
         "for (t in 1:n_set) cut[t] = append_row(0, cumulative_sum(cut_gap[t]));",
         paste("for (t in 1:n_set) cut[t] = append_row(0, cumulative_sum(cut_gap[t]))",
               "- sum(cut_gap[t]);"),
         reject = c(c3_three_treatments_probit = "log_prob"))
  # A population's rows weighted equally instead of by their totals.
  mutate("population_rows_equal_weights",
         "vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);",
         "vector[n_agd_pop[p]] weights = rep_vector(1, n_agd_pop[p]);",
         reject = c(c4_strata_logit = "estimands",
                    c5_study_intercepts_logit = "estimands"))
  # The probability at the averaged linear predictor.
  mutate("averaged_linear_predictor",
         "vector[n_int] eta_int = Xq_int[k] * (hierarchical ? coef_h : beta_tilde);",
         paste("vector[n_int] eta_int = rep_vector(mean(Xq_int[k] *",
               "(hierarchical ? coef_h : beta_tilde)), n_int);"),
         reject = c(c4_relaxed_treatment_cuts_cloglog = "log_prob"))
  # Rows given as strata read with equal point weights.
  mutate("strata_weights_ignored", "log_w_int[k], cut[t], cut_gap[t], link);",
         "rep_vector(0, n_int), cut[t], cut_gap[t], link);", occurrence = 1L,
         reject = c(c4_strata_cloglog = "log_prob"))
}

# ---- outputs -----------------------------------------------------------------

parity <- do.call(rbind, state$records)
write.csv(parity, file.path(out, "parity.csv"), row.names = FALSE)
failed <- parity[!parity$pass, , drop = FALSE]
mutation_table <- if (length(state$mutations)) do.call(rbind, state$mutations)
if (!is.null(mutation_table)) {
  write.csv(mutation_table, file.path(out, "mutations.csv"), row.names = FALSE)
}
writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))

largest <- function(rows) {
  if (any(rows)) max(parity$max_abs_err[rows], na.rm = TRUE) else 0
}
fd <- grepl("gradient", parity$quantity)
by_quantity <- function(q) {
  rows <- grepl(paste0("^", q), parity$quantity)
  sprintf("  %-18s %5d comparisons, largest difference %.3g", q, sum(rows),
          largest(rows))
}
summary_lines <- c(
  sprintf(paste("%d cases, %d comparisons, %d failures; largest absolute",
                "difference %.3g (gradients: %.3g)"),
          length(cases), nrow(parity), nrow(failed), largest(!fd), largest(fd)),
  vapply(c("log_prob", "gradient", "reference_gradient_fd",
           "pointwise_log_lik", "coarsening",
           "log_mass_pop", "qr_invariance", "binary_c2", "binomial_row"),
         by_quantity, character(1))
)
if (!is.null(mutation_table)) {
  summary_lines <- c(summary_lines, sprintf(
    "%d of %d mutation controls rejected", sum(mutation_table$rejected),
    nrow(mutation_table)
  ))
}
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (nrow(failed) || (!is.null(mutation_table) && !all(mutation_table$rejected))) {
  print(utils::head(failed, 30L))
  if (!is.null(mutation_table)) print(mutation_table)
  stop("Ordered parity gate failed.")
}
writeLines(summary_lines, file.path(out, "SUCCESS.txt"))
