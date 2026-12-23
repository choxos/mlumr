#!/usr/bin/env Rscript
# Layout parity gate: the binary, normal and count programs, the last under
# its Poisson and its negative binomial likelihood, and the aggregate
# likelihoods and pairs of likelihoods the binary and count programs also fit.
#
# Usage:
#   Rscript tests/parity/layout-parity-gate.R CASES.rds OUTPUT_DIR
#          [--mutations] [--exe-dir DIR] [--only PATTERN | --family NAME]
#          [--list]
#
# --family NAME runs the cases of one family of `families` and, with
# --mutations, exactly that family's mutation controls; the four runs together
# do what a run of everything does. Unlike --only it relaxes no check: the
# cases file must still hold every family, and every case the family's
# controls name. --list prints the cases and the controls a run would compare,
# then stops without compiling.
#
# CASES.rds comes from build-layout-cases.R. This script must not load mlumr:
# cmdstanr's model methods link their own copy of TBB, which cannot share a
# process with the package's.
#
# Two comparisons, both on cmdstanr's model methods at the same unconstrained
# points (the origin and six seeded draws):
#
# * "public" cases of a family 0.2.2 fitted: the data of a two-treatment
#   call. The program in
#   inst/stan is compared with the 0.2.2 program for the same model, frozen in
#   two-treatment-baseline-0.2.2/, on the same data list. Both have the same
#   parameter vector, and must give the same log density and gradient and the
#   same value for every transformed parameter and generated quantity the
#   0.2.2 program reports, each matched by name to the current program's
#   output (`mu_index` to `mu[1]`, `p_index_comparator` to `p_pop[1, 2]`,
#   `delta_comparator` to `delta[2]`, ...).
# * "layout" cases, and the "public" cases of the negative binomial family:
#   three or more treatments, patients on several treatments, study
#   intercepts, populations of several aggregate rows, or a likelihood 0.2.2
#   did not have. No 0.2.2 program
#   accepts them, so the program is compared with the model written in R from
#   its definition (layout-reference.R): the log density, the pointwise terms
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
# --mutations additionally compiles deliberately wrong copies of each program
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
only_family <- take_option("--family")
list_only <- take_flag("--list")
if (length(args) != 2L) {
  stop("Usage: Rscript layout-parity-gate.R CASES.rds OUTPUT_DIR ",
       "[--mutations] [--exe-dir DIR] [--only PATTERN | --family NAME] [--list]")
}
if (!is.null(only) && !is.null(only_family)) {
  stop("--only and --family cannot be combined.")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- file.path(root, "inst", "stan")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Nothing an earlier run wrote may stand next to this run's results or outlive
# a run that stops before it has any: not the marker, and not a table this run
# may have no reason to write (mutations.csv, when no control applies).
unlink(file.path(out, c("SUCCESS.txt", "parity.csv", "mutations.csv",
                        "sessionInfo.txt")))
if (!requireNamespace("cmdstanr", quietly = TRUE)) stop("cmdstanr is required.")
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "layout-gate",
                       paste0("cmdstan-", cmdstanr::cmdstan_version()))
}
source(file.path(parity_dir, "reuse-cmdstan.R"))
source(file.path(parity_dir, "count-row-reference.R"))
source(file.path(parity_dir, "layout-reference.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

if (!file.exists(cases_file)) stop("Missing cases file: ", cases_file)
cases <- readRDS(cases_file)
case_family <- vapply(cases, function(c) c$family, character(1))
# Every case of a moment family, and only those, takes the small step of
# the reference gradient (`grad_step()`, layout-reference.R).
small_step <- vapply(cases, function(c) grad_step(c) == 1e-5, logical(1))
if (!identical(unname(small_step), grepl("moments", unname(case_family)))) {
  stop("The step of the reference gradient does not match the moment ",
       "families: ", paste(names(cases)[small_step !=
                                          grepl("moments", case_family)],
                           collapse = ", "), ".")
}
if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
if (!is.null(only_family)) {
  if (!only_family %in% names(families)) {
    stop("Unknown family: ", only_family, "; one of ",
         paste(names(families), collapse = ", "), ".")
  }
  cases <- cases[case_family == only_family]
}
if (!length(cases)) stop("No cases selected.")
# A run of everything, and a run of one family, must find every family in the
# file: a cases file without one would otherwise pass with that family's
# program never compared, in a run of everything or in every run of one family.
if (is.null(only)) {
  absent <- setdiff(names(families), case_family)
  if (length(absent)) {
    stop("The cases file has no case for: ", paste(absent, collapse = ", "))
  }
}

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
    family = cases[[case]]$family, case = case, quantity = quantity,
    point = point, n = res$n,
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
current <- function(fam) model(fam$program)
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
unchanged <- c("allbeta", "sigma", "eta_ipd", "theta_ipd", "log_lambda_ipd",
               "log_lik_ipd", "log_lik_agd")
current_value <- function(fam, v, name) {
  part <- strsplit(name, "_", fixed = TRUE)[[1L]]
  last <- arm[part[length(part)]]
  if (name %in% unchanged) return(as.numeric(v[[name]]))
  if (name %in% c("mu_index", "mu_comparator")) return(v$mu[last])
  if (name == "beta") return(as.numeric(v$beta[1L, ]))
  if (name %in% c("beta_index", "beta_comparator")) {
    return(as.numeric(v$beta[last, ]))
  }
  if (name == "delta_beta") return(as.numeric(v$delta_beta[1L, ]))
  # <effect>_<population>
  if (length(part) == 2L) return(v[[part[1L]]][last])
  # <stem>_<treatment>_<population>
  stem <- paste(part[seq_len(length(part) - 2L)], collapse = "_")
  v[[fam$stems[[stem]]]][arm[part[length(part) - 1L]], last]
}

# Returns a named logical vector: did each quantity pass at every point?
compare_public <- function(case, candidate = NULL) {
  fam <- families[[case$family]]
  old <- skeleton(frozen(case$frozen), case$data)
  new <- skeleton(candidate %||% current(fam), case$data)
  ok <- c(log_prob = TRUE, gradient = TRUE, coefficients = TRUE,
          estimands = TRUE, pointwise_log_lik = TRUE)
  group <- function(name) {
    if (grepl("^log_lik", name)) return("pointwise_log_lik")
    if (name %in% unchanged || grepl("^(mu_|beta|delta_beta)", name)) {
      return("coefficients")
    }
    "estimands"
  }
  pts <- points_for(n_unconstrained(fam, case$data))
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
        as.numeric(v_old[[name]]), current_value(fam, v_new, name)))
    }
  }
  ok
}

# A probit gradient is compared within `probit_slack` of its largest
# component (layout-reference.R); the layouts with three or more treatments,
# study intercepts, both models and QR also run under the other two links,
# where the comparison is exact.

compare_layout <- function(case, candidate = NULL) {
  fam <- families[[case$family]]
  d <- case$data
  cand <- skeleton(candidate %||% current(fam), d)
  ok <- c(log_prob = TRUE, gradient = TRUE, estimands = TRUE,
          pointwise_log_lik = TRUE, lprior = TRUE)
  pts <- case_points(fam, case)
  for (k in seq_along(pts)) {
    u <- pts[[k]]
    terms <- ref_terms(fam, d, u)
    ok["log_prob"] <- ok["log_prob"] & record(case$id, "log_prob", k, near(
      sum(unlist(terms)) - fam$dropped(d),
      as.numeric(cand$log_prob(u, jacobian = FALSE))))
    grad <- as.numeric(cand$grad_log_prob(u, jacobian = FALSE))
    fd <- ref_grad(fam, d, u, grad_step(case))
    slack <- if (is_probit(case)) probit_slack * max(abs(grad)) else 0
    ok["gradient"] <- ok["gradient"] & record(
      case$id, "gradient", k, near(fd, grad, atol = 1e-7 + slack, rtol = 1e-6)
    )
    v <- outputs(cand, u)
    ok["pointwise_log_lik"] <- ok["pointwise_log_lik"] & record(
      case$id, "pointwise_log_lik", k,
      near(c(terms$ipd, terms$agd),
           c(as.numeric(v$log_lik_ipd), as.numeric(v$log_lik_agd))))
    parts <- split_point(fam, d, u)
    lprior <- prior_parts(d, parts, coefficients_of(d, parts),
                          own = if (fam$n_aux) fam$aux_prior(d, parts$aux))
    ok["lprior"] <- ok["lprior"] & record(
      case$id, "lprior", k,
      near(c(lprior, sum(lprior)), c(as.numeric(v$lprior_parts), v$lprior))
    )
    want <- ref_estimands(fam, d, u)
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

# Against the 0.2.2 program where the case names one, and against the model
# written in R otherwise.
against_reference <- function(case) is.null(case$frozen)
compare <- function(case, ...) {
  if (against_reference(case)) compare_layout(case, ...) else compare_public(case, ...)
}

for (case in cases) {
  if (list_only) {
    cat("case", case$family, case$id,
        if (against_reference(case)) "reference" else case$frozen, "\n")
    next
  }
  cat(sprintf("%-50s", case$id))
  ok <- compare(case)
  cat(if (all(ok)) "pass" else paste("FAIL:", paste(names(ok)[!ok], collapse = ", ")),
      "\n")
}

# ---- mutation controls -------------------------------------------------------

mutations <- list()
# A copy of a family's program with one line changed, in the program or, with
# `include`, in that file of inst/stan/include (the copy then compiles with
# its own include directory). The line must be the only one holding
# `pattern`, unless `occurrence` picks one of several (the model block comes
# before the generated quantities). Two families of one program may name the
# same change, and then share the copy; one name for two different changes is
# refused, because the compiled copy is kept by name.
mutant_sources <- list()
mutant <- function(fam, name, pattern, replacement, occurrence = NULL,
                   include = NULL) {
  edited <- if (is.null(include)) {
    file.path(stan_dir, paste0(fam$program, ".stan"))
  } else {
    file.path(stan_dir, "include", include)
  }
  source_text <- readLines(edited)
  hit <- grep(pattern, source_text, fixed = TRUE)
  if (is.null(occurrence) && length(hit) != 1L) {
    stop("Mutation ", name, " of ", basename(edited), " must match one line.")
  }
  hit <- hit[occurrence %||% 1L]
  if (is.na(hit)) stop("Mutation ", name, " of ", basename(edited), " matched nothing.")
  source_text[hit] <- sub(pattern, replacement, source_text[hit], fixed = TRUE)
  dir <- file.path(exe_dir, "mutants", fam$program, name)
  earlier <- mutant_sources[[dir]]
  if (!is.null(earlier) && !identical(earlier, source_text)) {
    stop("Two different mutations of ", fam$program, " are named ", name, ".")
  }
  mutant_sources[[dir]] <<- source_text
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  # Rewritten only when it changes, so that a compiled mutant is reused.
  put <- function(text, file) {
    if (!file.exists(file) || !identical(readLines(file), text)) {
      writeLines(text, file)
    }
  }
  file <- file.path(dir, paste0(fam$program, ".stan"))
  include_dir <- stan_dir
  if (is.null(include)) {
    put(source_text, file)
  } else {
    put(readLines(file.path(stan_dir, paste0(fam$program, ".stan"))), file)
    include_dir <- dir
    dir.create(file.path(dir, "include"), showWarnings = FALSE)
    for (f in list.files(file.path(stan_dir, "include"), pattern = "[.]stan$")) {
      put(if (f == include) source_text
          else readLines(file.path(stan_dir, "include", f)),
          file.path(dir, "include", f))
    }
  }
  model(paste("mutant", fam$program, name), include_dir, dir, file)
}
# `reject` names, for each case the mutant must fail, the comparison that
# must fail there. Under --only a control runs on the cases the pattern kept,
# and not at all when it kept none of them. Under --family only that family's
# controls run, each on every case it names.
record_control <- function(family, name, reject, run) {
  if (!is.null(only_family) && family != only_family) return(invisible())
  absent <- !paste0(family, "_", names(reject)) %in% names(cases)
  if (any(absent) && is.null(only)) {
    stop("Mutation case missing: ",
         paste0(family, "_", names(reject)[absent], collapse = ", "))
  }
  reject <- reject[!absent]
  if (!length(reject)) return(invisible())
  if (list_only) {
    cat(sprintf("control %s %s %s_%s %s\n", family, name, family,
                names(reject), reject), sep = "")
    return(invisible())
  }
  for (id in names(reject)) {
    case_id <- paste0(family, "_", id)
    keep <- length(records)
    ok <- run(cases[[case_id]])
    records <<- records[seq_len(keep)]
    mutations[[length(mutations) + 1L]] <<- data.frame(
      family = family, mutation = name, case = case_id,
      must_fail = reject[[id]], rejected = !ok[[reject[[id]]]],
      threw = isTRUE(attr(ok, "threw")), stringsAsFactors = FALSE)
  }
}
mutate <- function(family, name, pattern, replacement, reject,
                   occurrence = NULL, include = NULL) {
  mod <- NULL
  record_control(family, name, reject, function(case) {
    if (is.null(mod)) {
      mod <<- mutant(families[[family]], name, pattern, replacement,
                     occurrence, include)
    }
    # A mutant that throws on a case is rejected there: the program it stands
    # for would refuse the fit. A mutant that fails to compile still stops
    # the gate.
    tryCatch(compare(case, mod), error = function(e) {
      message("  ", name, " threw on ", case$id, ": ", conditionMessage(e))
      structure(c(log_prob = FALSE, gradient = FALSE, coefficients = FALSE,
                  estimands = FALSE, pointwise_log_lik = FALSE,
                  lprior = FALSE), threw = TRUE)
    })
  })
}
# A data control: the case with one change to its data, which the current
# program must then disagree with the reference on.
mutate_data <- function(family, name, change, reject) {
  record_control(family, name, reject, function(case) {
    case$data <- change(case$data)
    compare(case)
  })
}
# Two columns of the design swapped, in the patients' rows and at every
# integration point: the design no longer matches the slope map.
swap_design_columns <- function(i, j) {
  function(d) {
    d$Xq_ipd[, c(i, j)] <- d$Xq_ipd[, c(j, i)]
    d$Xq_int[, , c(i, j)] <- d$Xq_int[, , c(j, i)]
    d
  }
}
if (do_mutations) {
  # In every program, and under both likelihoods of the count program.
  first_link <- c(binomial = "logit", normal = "identity", poisson = "log",
                  negbinomial = "log")
  # The three hierarchical cases of each family: SPFA with Student t priors,
  # relaxed for x1 under QR, and slope classes.
  hier_stems <- c("net_hier_spfa_", "net_hier_partial_relax_qr_",
                  "net_hier_class_")
  hier_cases <- list(binomial = paste0(hier_stems, "logit"),
                     normal = paste0(hier_stems, c("identity", "identity", "log")),
                     poisson = paste0(hier_stems, "log"),
                     negbinomial = paste0(hier_stems, "log"))
  # `reject` for cases that must all fail the same comparison.
  all_fail <- function(what, ids) stats::setNames(rep(what, length(ids)), ids)
  # The patients' estimand line of each program.
  patient_line <- c(binomial = "vector[n_ipd] eta_a = mu[a] + X_ipd * b;",
                    normal = "vector[n_ipd] theta_a = mu[a] + X_ipd * b;",
                    poisson = "vector[n_ipd] log_rate_i = mu[a] + X_ipd * b;")
  patient_line[["negbinomial"]] <- patient_line[["poisson"]]
  # The controls of the layout code, in each family with public cases; the
  # other families' cases reach the same code through the same lines, and
  # have their own controls below.
  for (f in names(first_link)) {
    l <- first_link[[f]]
    relaxed_public <- paste0(l, "_relaxed")
    # Every slope group given the first group's prior means, where a group
    # takes all its slopes whole and where it takes only those it is first to
    # use.
    mutate(f, "first_slope_prior",
           "target += log_prior_vector(beta[s], prior_slope_mean[s],",
           "target += log_prior_vector(beta[s], prior_slope_mean[1],",
           reject = all_fail("log_prob",
                             c(paste0("three_treatments_relaxed_", l),
                               paste0(relaxed_public, "_comparator_prior"))))
    mutate(f, "first_slope_prior_owned",
           "target += log_prior_vector(beta[s][own], prior_slope_mean[s][own],",
           "target += log_prior_vector(beta[s][own], prior_slope_mean[1][own],",
           reject = all_fail("log_prob", paste0(c("net_partial_relax_",
                                                  "net_class_partial_"), l)))
    # Every group given the prior of all its slopes, shared ones included.
    mutate(f, "slope_prior_always_whole", "if (n_own[s] == n_cov) {",
           "if (1) {", reject = all_fail("log_prob",
                                         paste0(c("net_partial_relax_",
                                                  "net_class_partial_"), l)))
    # Consecutive slopes read from the first group's start, and slopes that
    # are not consecutive read from the first group's positions.
    mutate(f, "slope_segment_first_group",
           "beta[s] = segment(allbeta, slope_start[s], n_cov);",
           "beta[s] = segment(allbeta, slope_start[1], n_cov);",
           include = "layout_functions.stan",
           reject = all_fail("estimands",
                             c(paste0("three_treatments_relaxed_", l),
                               relaxed_public)))
    mutate(f, "slope_gather_first_group",
           "beta[s] = allbeta[coef_of_slope[s]];",
           "beta[s] = allbeta[coef_of_slope[1]];",
           include = "layout_functions.stan",
           reject = all_fail("estimands", paste0("net_partial_relax_", l)))
    # Slopes that are not consecutive read as if they were; here that reads
    # past the coefficient vector, and the mutant throws.
    mutate(f, "slope_start_always",
           "          slope_start[s] = 0;", "          slope_start[s] += 0;",
           include = "layout_transformed_data.stan",
           reject = all_fail("estimands", paste0("net_partial_relax_", l)))
    # Every group reads the first group's slope parameters.
    mutate(f, "slope_map_first_group",
           "coef_of_slope[s, c] = n_mu + slope_map[s, c];",
           "coef_of_slope[s, c] = n_mu + slope_map[1, c];",
           include = "layout_transformed_data.stan",
           reject = all_fail("estimands", paste0(c("net_partial_relax_",
                                                   "net_class_partial_"), l)))
    # A shared slope given its prior once for every group that uses it.
    mutate(f, "slope_prior_every_group",
           "if (used[slope_map[s, c]] == 0) {", "if (1) {",
           include = "layout_transformed_data.stan",
           reject = all_fail("log_prob", paste0(c("net_partial_relax_",
                                                  "net_class_partial_"), l)))
    # The design of the second group's x1 slope and of the shared x2 slope
    # swapped: the design R builds no longer matches the slope map.
    mutate_data(f, "design_columns_swapped", function(d) {
      swap_design_columns(d$n_mu + 2L, d$n_mu + 3L)(d)
    }, reject = stats::setNames("log_prob", paste0("net_partial_relax_", l)))

    # ---- hierarchical intercepts ----
    h <- hier_cases[[f]]
    three <- function(what) all_fail(what, h)
    # Every intercept around the mean of treatment 1.
    mutate(f, "hier_no_trt_effect",
           "return append_row(mean_trt[trt_of_mu] + tau[1] * z_mu, beta_tilde);",
           "return append_row(mu_0[1] + tau[1] * z_mu, beta_tilde);",
           include = "layout_functions.stan", reject = three("log_prob"))
    # The deviations not scaled by the between-study SD.
    mutate(f, "hier_no_scale",
           "return append_row(mean_trt[trt_of_mu] + tau[1] * z_mu, beta_tilde);",
           "return append_row(mean_trt[trt_of_mu] + z_mu, beta_tilde);",
           include = "layout_functions.stan", reject = three("log_prob"))
    # The treatment of an intercept read as its slope group. Invisible where
    # every treatment is its own slope group, which is why the class case
    # exists.
    mutate(f, "hier_trt_by_slope_group", "z_mu, trt_of_mu);",
           "z_mu, slope_of_mu);",
           reject = all_fail("log_prob", h[c(1L, 3L)]))
    # The aggregate likelihood given the first intercept in place of every
    # intercept the transformed parameters give it.
    agd_lp <- c(binomial = "binary", normal = "normal", poisson = "poisson",
                negbinomial = "nb2")[[f]]
    # The two count families share a program, so each needs its own name.
    mutate(f, paste0("hier_", agd_lp, "_first_intercept"),
           paste0(agd_lp, "_agd_lp(append_row(mu, beta_tilde),"),
           paste0(agd_lp, "_agd_lp(append_row(rep_vector(mu[1], n_mu), beta_tilde),"),
           reject = three("log_prob"))
    mutate(f, "hier_no_z_prior", "target += std_normal_lpdf(z_mu);",
           "target += 0;", reject = three("log_prob"))
    # The between-study SD prior centered at zero. An exponential prior has
    # no location, so the third case cannot tell.
    mutate(f, "het_prior_location",
           "target += log_prior_sigma(tau[1], prior_het_location, prior_het_scale,",
           "target += log_prior_sigma(tau[1], 0, prior_het_scale,",
           reject = all_fail("log_prob", h[1:2]))
    mutate(f, "trt_prior_as_intercept",
           "target += log_prior_vector(d_trt, rep_vector(prior_trt_mean, n_trt - 1),",
           "target += log_prior_vector(d_trt, rep_vector(prior_intercept_mean, n_trt - 1),",
           reject = three("log_prob"))
    # The fixed intercept prior on every intercept in place of the
    # hierarchical priors.
    mutate(f, "intercept_prior_per_arm", "if (hierarchical) {", "if (0) {",
           occurrence = 2L, reject = three("log_prob"))
    # The slopes not mapped back from the QR scale.
    mutate(f, "hier_qr_unrotated", "allbeta = qr ? R_inv * coef : coef;",
           "allbeta = coef;",
           reject = stats::setNames("log_prob", h[2L]))
    # The same without hierarchical intercepts.
    mutate(f, "qr_unrotated", "allbeta = R_inv * beta_tilde;",
           "allbeta = beta_tilde;",
           reject = stats::setNames("log_prob", paste0(l, "_relaxed_qr")))
    # The estimands of an intercept standardized with the mean of
    # treatment 1 in place of the intercept itself.
    mutate(f, "estimand_treatment_mean", patient_line[[f]],
           sub("mu[a]", "mu_0[1]", patient_line[[f]], fixed = TRUE),
           reject = all_fail("estimands",
                             if (f == "normal") h[2:3] else h[2L]))
    # Every intercept standardized with the first slope group.
    mutate(f, "first_slope_estimand",
           "vector[n_cov] b = beta[slope_of_mu[a]];",
           "vector[n_cov] b = beta[1];",
           reject = stats::setNames(
             c("estimands", "estimands"),
             c(paste0("three_treatments_relaxed_", l), relaxed_public)))
  }

  # The intercept prior counted twice, on a model whose only parameters it
  # and the residual SD have: no covariate, so every slope group is empty.
  for (f in c("binomial", "normal", "poisson")) {
    mutate(f, "intercept_prior_twice",
           "target += log_prior_scalar(mu[a], prior_intercept_mean, prior_intercept_sd,",
           "target += 2 * log_prior_scalar(mu[a], prior_intercept_mean, prior_intercept_sd,",
           reject = all_fail("log_prob",
                             paste0("no_covariates_", c("one_intercept_", "qr_"),
                                    first_link[[f]])))
  }

  # The Student t on the log without the derivative of the log.
  for (f in c("binomial", "normal", "poisson", "negbinomial")) {
    mutate(f, "log_prior_without_derivative",
           "student_t_lpdf(log(sigma) | df, location, scale) - log(sigma);",
           "student_t_lpdf(log(sigma) | df, location, scale);",
           include = "priors_functions.stan",
           reject = all_fail("log_prob",
                             paste0("prior_families_net_hier_partial_relax_qr_",
                                    first_link[[f]])))
  }

  # Each component of the stored log prior dropped, and the innovations of the
  # hierarchical intercepts counted in it. The components every program has
  # are one include, so one program serves them.
  no_part <- function(f, component, line, ids) {
    mutate(f, paste0("lprior_no_", component), line,
           sub("= log_prior", "= 0 * log_prior", line, fixed = TRUE),
           include = if (!component %in% c("sigma", "dispersion")) {
             "layout_prior_parts.stan"
           },
           reject = all_fail("lprior", ids))
  }
  hier_logit <- hier_cases[["binomial"]]
  no_part("binomial", "mu_0", "lprior_parts[1] = log_prior_scalar(mu_0[1],",
          hier_logit[1:2])
  no_part("binomial", "intercept", "lprior_parts[1] += log_prior_scalar(mu[a],",
          "three_treatments_spfa_logit")
  no_part("binomial", "trt", "lprior_parts[k] = log_prior_vector(d_trt,",
          hier_logit[1:2])
  no_part("binomial", "het", "lprior_parts[k] = log_prior_sigma(tau[1],",
          hier_logit[1:2])
  no_part("binomial", "slope", "lprior_parts[k] += log_prior_vector(beta[s][own],",
          c("net_partial_relax_logit", hier_logit[2L]))
  mutate("binomial", "lprior_innovations",
         "lprior_parts[k] = log_prior_sigma(tau[1],",
         "lprior_parts[k] = std_normal_lpdf(z_mu) + log_prior_sigma(tau[1],",
         include = "layout_prior_parts.stan",
         reject = all_fail("lprior", hier_logit[1:2]))
  no_part("normal", "sigma", "  = log_prior_sigma(sigma, prior_sigma_location,",
          "three_treatments_spfa_identity")
  no_part("negbinomial", "dispersion",
          "= log_prior_sigma(inv_sqrt_phi[1], prior_aux_location, prior_aux_scale,",
          "three_treatments_spfa_log")

  # ---- binary ----
  # The fused GLM with the first intercept for every patient.
  mutate("binomial", "glm_one_intercept",
         "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[mu_ipd], beta[ipd_slope]);",
         "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[1], beta[ipd_slope]);",
         reject = c(three_treatments_spfa_logit = "log_prob"))
  # The fused GLM with the comparator's intercept for the patients.
  mutate("binomial", "glm_other_intercept",
         "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[ipd_mu], beta[ipd_slope]);",
         "y_ipd ~ bernoulli_logit_glm(X_ipd, mu[2], beta[ipd_slope]);",
         reject = c(logit_spfa = "log_prob"))
  # The binomial probability at the average predictor.
  mutate("binomial", "average_predictor",
         "target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);",
         "target += integrated_binomial_lpmf(r_agd[k] | n_agd[k], rep_vector(mean(eta_int), n_int), link);",
         reject = c(logit_spfa = "log_prob"))
  # A pointwise term that leaves the density alone.
  mutate("binomial", "pointwise_only",
         "log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link);",
         "log_lik_agd[k] = integrated_binomial_lpmf(r_agd[k] | n_agd[k], eta_int, link) + 1e-6;",
         reject = c(three_treatments_spfa_logit = "pointwise_log_lik"))
  # Aggregate rows of a population weighted equally.
  mutate("binomial", "equal_weights",
         "vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);",
         "vector[n_agd_pop[p]] weights = rep_vector(1, n_agd_pop[p]);",
         reject = c(pooled_aggregate_population_spfa_logit = "estimands",
                    logit_relaxed_two_agd_rows = "estimands"))
  # Every effect read in the first population.
  mutate("binomial", "effect_wrong_population",
         "int p = effect_pop[e];", "int p = 1;",
         reject = c(three_treatments_spfa_logit = "estimands",
                    net_hier_partial_relax_qr_logit = "estimands"))

  # ---- normal ----
  mutate("normal", "glm_one_intercept",
         "y_ipd ~ normal_id_glm(X_ipd, mu[mu_ipd], beta[ipd_slope], sigma);",
         "y_ipd ~ normal_id_glm(X_ipd, mu[1], beta[ipd_slope], sigma);",
         reject = c(three_treatments_spfa_identity = "log_prob"))
  mutate("normal", "glm_other_intercept",
         "y_ipd ~ normal_id_glm(X_ipd, mu[ipd_mu], beta[ipd_slope], sigma);",
         "y_ipd ~ normal_id_glm(X_ipd, mu[2], beta[ipd_slope], sigma);",
         reject = c(identity_spfa = "log_prob"))
  # The mean at the average predictor. Under the identity link that is the
  # average mean, so only a log-link case can tell.
  mutate("normal", "average_predictor",
         "real mu_agd_bar = exp(log_mean_exp_vec(theta_agd_int));",
         "real mu_agd_bar = exp(mean(theta_agd_int));", occurrence = 1L,
         reject = c(log_spfa = "log_prob",
                    four_treatments_relaxed_log = "log_prob"))
  # The aggregate mean given the residual SD in place of its standard error.
  # The residual SD is not in scope of normal_agd_lp(), so the mutant spells
  # out the rows in place of the call without hierarchical intercepts.
  mutate("normal", "agd_residual_sd",
         "normal_agd_lp(beta_tilde, Xq_int, y_agd, se_agd, link, n_int);",
         paste0("for (k in 1:n_agd_rows) { ",
                "vector[n_int] t = Xq_int[k] * beta_tilde; ",
                "if (link == 1) y_agd[k] ~ normal(mean(t), sigma); ",
                "else y_agd[k] ~ normal(exp(log_mean_exp_vec(t)), se_agd[k]); }"),
         reject = c(identity_spfa = "log_prob",
                    three_treatments_spfa_identity = "log_prob"))
  # The residual SD prior centered at zero.
  mutate("normal", "sigma_prior_location",
         "target += log_prior_sigma(sigma, prior_sigma_location, prior_sigma_scale,",
         "target += log_prior_sigma(sigma, 0, prior_sigma_scale,",
         reject = c(three_treatments_spfa_identity = "log_prob",
                    three_treatments_spfa_log_student_t = "log_prob"))
  mutate("normal", "pointwise_only",
         "log_lik_agd[k] = normal_lpdf(y_agd[k] | theta_agd_bar, se_agd[k]);",
         "log_lik_agd[k] = normal_lpdf(y_agd[k] | theta_agd_bar, se_agd[k]) + 1e-6;",
         reject = c(three_treatments_spfa_identity = "pointwise_log_lik"))
  # Both forms of the weighted average: identity link, then log link.
  mutate("normal", "equal_weights",
         "vector[n_agd_pop[p]] weights = agd_weight[rows];",
         "vector[n_agd_pop[p]] weights = rep_vector(1, n_agd_pop[p]);",
         reject = c(pooled_aggregate_population_spfa_identity = "estimands",
                    identity_relaxed_two_agd_rows = "estimands",
                    aggregate_only_spfa_log = "estimands",
                    log_relaxed_two_agd_rows_qr = "estimands"))
  # With shared slopes and the identity link a mean difference is the same in
  # every population, so the cases are a relaxed one and a log-link one.
  mutate("normal", "effect_wrong_population",
         "int p = effect_pop[e];", "int p = 1;",
         reject = c(three_treatments_relaxed_identity = "estimands",
                    three_treatments_spfa_log_student_t = "estimands",
                    net_hier_partial_relax_qr_identity = "estimands",
                    net_hier_class_log = "estimands"))

  # ---- Poisson ----
  mutate("poisson", "glm_one_intercept",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[mu_ipd] + log(E_ipd), beta[ipd_slope]);",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[1] + log(E_ipd), beta[ipd_slope]);",
         reject = c(three_treatments_spfa_log = "log_prob"))
  mutate("poisson", "glm_other_intercept",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[ipd_mu] + log(E_ipd), beta[ipd_slope]);",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[2] + log(E_ipd), beta[ipd_slope]);",
         reject = c(log_spfa = "log_prob"))
  # The patients' exposures left out of the fused GLM, and out of the
  # predictor the other branch and the pointwise terms read.
  mutate("poisson", "glm_no_offset",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[ipd_mu] + log(E_ipd), beta[ipd_slope]);",
         "y_ipd ~ poisson_log_glm(X_ipd, mu[ipd_mu], beta[ipd_slope]);",
         reject = c(log_spfa = "log_prob"))
  mutate("poisson", "predictor_no_offset",
         "log_lambda_ipd = Xq_ipd * beta_tilde + log(E_ipd);",
         "log_lambda_ipd = Xq_ipd * beta_tilde;",
         reject = c(log_spfa_qr = "log_prob",
                    three_treatments_relaxed_log = "log_prob",
                    three_treatments_spfa_log = "pointwise_log_lik"))
  # The same in the predictor with hierarchical intercepts. The Poisson
  # SPFA case without QR fits its patients with the fused GLM instead.
  mutate("poisson", "hier_predictor_no_offset",
         "log_lambda_ipd = Xq_ipd * coef + log(E_ipd);",
         "log_lambda_ipd = Xq_ipd * coef;",
         reject = all_fail("log_prob", hier_cases[["poisson"]][2:3]))
  mutate("negbinomial", "hier_predictor_no_offset",
         "log_lambda_ipd = Xq_ipd * coef + log(E_ipd);",
         "log_lambda_ipd = Xq_ipd * coef;",
         reject = all_fail("log_prob", hier_cases[["negbinomial"]]))
  # The rate at the average predictor, in the rows' likelihood the binary
  # program shares.
  mutate("poisson", "average_predictor",
         "+ (log_sum_exp(log_lambda_agd_int) - log(n_int));",
         "+ mean(log_lambda_agd_int);",
         include = "count_functions.stan",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob"))
  mutate("poisson", "pointwise_only",
         "log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log_lambda_agd_bar);",
         "log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log_lambda_agd_bar) + 1e-6;",
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))
  # Aggregate rows of a population weighted equally, by their exposures, or
  # by the target weights of another population, in place of their own
  # target weights `agd_target_weight`. The exposures are told apart on the
  # cases whose target weights are the rows' sizes.
  mutate("poisson", "equal_weights",
         "to_vector(agd_target_weight[rows]));",
         "rep_vector(1, n_agd_pop[p]));",
         reject = c(pooled_aggregate_population_spfa_log = "estimands",
                    log_relaxed_two_agd_rows = "estimands",
                    two_pooled_populations_patients_relaxed_log = "estimands"))
  mutate("poisson", "exposure_weights",
         "to_vector(agd_target_weight[rows]));", "to_vector(E_agd[rows]));",
         reject = c(two_pooled_populations_patients_relaxed_log = "estimands",
                    log_relaxed_two_agd_rows_patients = "estimands"))
  mutate("poisson", "other_population_weights",
         "to_vector(agd_target_weight[rows]));",
         "to_vector(agd_target_weight[agd_of_pop[n_pop + 2 - p, 1:n_agd_pop[p]]]));",
         reject = c(two_pooled_populations_patients_relaxed_log = "estimands"))
  # Patients of a population weighted by their exposures.
  mutate("poisson", "exposure_weighted_patients",
         "log_rate_pop[a, p] = log_mean_exp_vec(log_rate_i[rows]);",
         "log_rate_pop[a, p] = log_weighted_mean_exp_vec(log_rate_i[rows], E_ipd[rows]);",
         reject = c(log_spfa = "estimands", three_treatments_spfa_log = "estimands"))
  mutate("poisson", "effect_wrong_population",
         "delta[e] = exp(log_rate_pop[effect_mu[e], effect_pop[e]] -",
         "delta[e] = exp(log_rate_pop[effect_mu[e], 1] -",
         reject = c(three_treatments_spfa_log = "estimands",
                    net_hier_partial_relax_qr_log = "estimands"))

  # ---- negative binomial ----
  # The Poisson statements for the patients, and for the aggregate rows.
  mutate("negbinomial", "patients_poisson",
         "if (ipd_overdispersed) {", "if (0) {",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob"))
  mutate("negbinomial", "aggregate_poisson",
         "if (agd_family == 4) {", "if (0) {", occurrence = 1L,
         reject = c(log_spfa = "log_prob", aggregate_only_spfa_log = "log_prob"))
  # No dispersion prior.
  mutate("negbinomial", "no_dispersion_prior",
         "if (overdispersed) {", "if (0) {",
         reject = c(three_treatments_spfa_log = "log_prob"))
  # The size as the reciprocal of the dispersion, not of its square.
  mutate("negbinomial", "size_not_squared",
         "vector<lower=0>[overdispersed] phi = inv_square(inv_sqrt_phi);",
         "vector<lower=0>[overdispersed] phi = inv(inv_sqrt_phi);",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob"))
  # The patients' exposures left out of the predictor.
  mutate("negbinomial", "predictor_no_offset",
         "log_lambda_ipd = Xq_ipd * beta_tilde + log(E_ipd);",
         "log_lambda_ipd = Xq_ipd * beta_tilde;",
         reject = c(log_spfa = "log_prob",
                    three_treatments_relaxed_log = "log_prob"))
  # A row's total given the size of one patient's count.
  mutate("negbinomial", "total_patient_size",
         "real size = n * phi * exp(2 * log_mean_rate - log_mean_square);",
         "real size = phi * exp(2 * log_mean_rate - log_mean_square);",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob",
                    aggregate_only_spfa_log = "pointwise_log_lik"))
  # A row's total given the size it has when its patients share a rate.
  mutate("negbinomial", "total_equal_rates",
         "real size = n * phi * exp(2 * log_mean_rate - log_mean_square);",
         "real size = n * phi;",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob"))
  # A row's total without its exposure.
  mutate("negbinomial", "total_no_exposure",
         "return neg_binomial_2_log_lupmf(r | log_exposure + log_mean_rate, size);",
         "return neg_binomial_2_log_lupmf(r | log_mean_rate, size);",
         reject = c(log_spfa = "log_prob", aggregate_only_spfa_log = "log_prob"))
  # The rate at the average predictor.
  mutate("negbinomial", "total_average_predictor",
         "real log_mean_rate = log_sum_exp(log_rate) - log(n_int);",
         "real log_mean_rate = mean(log_rate);",
         reject = c(log_spfa = "log_prob", three_treatments_spfa_log = "log_prob"))
  # The dispersion prior centered at zero.
  mutate("negbinomial", "dispersion_prior_location",
         "target += log_prior_sigma(inv_sqrt_phi[1], prior_aux_location,",
         "target += log_prior_sigma(inv_sqrt_phi[1], 0,",
         reject = c(three_treatments_spfa_log = "log_prob",
                    three_treatments_spfa_log_student_t = "log_prob"))
  mutate("negbinomial", "patient_pointwise_only",
         "log_lik_ipd[i] = neg_binomial_2_log_lpmf(y_ipd[i] | log_lambda_ipd[i], phi[1]);",
         "log_lik_ipd[i] = neg_binomial_2_log_lpmf(y_ipd[i] | log_lambda_ipd[i], phi[1]) + 1e-6;",
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))

  # ---- two-parameter binomial ----
  # The binomial at the averaged probability in its place, in the model
  # block and in the pointwise terms.
  mutate("binomial2", "binomial2_as_binomial", "if (two_parameter)", "if (0)",
         reject = c(three_treatments_spfa_logit = "log_prob",
                    net_hier_spfa_logit = "log_prob"))
  mutate("binomial2", "binomial2_pointwise_as_binomial",
         "else if (agd_family == 2)", "else if (0)",
         reject = c(three_treatments_spfa_logit = "pointwise_log_lik"))
  # The size n in place of n * mean(p)^2 / mean(p^2), and the probability
  # mean(p) in place of mean(p^2) / mean(p).
  mutate("binomial2", "binomial2_size_n",
         "n_star = n * exp(2 * log_p_bar - log_p2_bar);",
         "n_star = n;", include = "binomial2_functions.stan",
         reject = c(three_treatments_spfa_logit = "log_prob",
                    four_treatments_relaxed_probit = "log_prob"))
  mutate("binomial2", "binomial2_mean_probability",
         "if (r > 0) lp += r * log_p_star;",
         "if (r > 0) lp += r * (log_p_bar + m);",
         include = "binomial2_functions.stan",
         reject = c(three_treatments_spfa_logit = "log_prob",
                    three_treatments_spfa_cloglog_student_t = "log_prob"))
  # The binomial program's estimands weight rows by n_agd here too.
  mutate("binomial2", "equal_weights",
         "vector[n_agd_pop[p]] weights = to_vector(n_agd[rows]);",
         "vector[n_agd_pop[p]] weights = rep_vector(1, n_agd_pop[p]);",
         reject = c(pooled_aggregate_population_spfa_logit = "estimands"))

  # ---- binary data with Poisson aggregate rows ----
  # The patients without their follow-up offsets.
  mutate("binomial_poisson", "no_follow_up_offset",
         "if (rate) eta_ipd += log_follow_up_ipd;", "if (0) eta_ipd += log_follow_up_ipd;",
         reject = c(three_treatments_spfa_cloglog = "log_prob",
                    net_hier_spfa_cloglog = "log_prob"))
  # The aggregate rows sent to the binomial branch, which has no sample sizes
  # for them: the mutant throws.
  mutate("binomial_poisson", "rows_not_poisson",
         "} else if (rate) {", "} else if (0) {",
         reject = c(three_treatments_spfa_cloglog = "log_prob"))
  mutate("binomial_poisson", "hier_poisson_first_intercept",
         "poisson_agd_lp(append_row(mu, beta_tilde),",
         "poisson_agd_lp(append_row(rep_vector(mu[1], n_mu), beta_tilde),",
         reject = all_fail("log_prob", paste0(hier_stems, "cloglog")))
  # The pointwise term of a row without its exposure.
  mutate("binomial_poisson", "pointwise_no_exposure",
         "log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | log(E_agd[k]) +",
         "log_lik_agd[k] = poisson_log_lpmf(r_agd[k] | 0 +",
         reject = c(three_treatments_spfa_cloglog = "pointwise_log_lik"))
  # The hazard of a patient with the follow-up offset, and rows weighted
  # equally.
  mutate("binomial_poisson", "rate_with_offset",
         "vector[n_ipd] log_rate_i = mu[a] + X_ipd * b;",
         "vector[n_ipd] log_rate_i = mu[a] + X_ipd * b + log_follow_up_ipd;",
         reject = c(three_treatments_spfa_cloglog = "estimands"))
  mutate("binomial_poisson", "rate_equal_weights",
         "to_vector(agd_target_weight[rows]));", "rep_vector(1, n_agd_pop[p]));",
         reject = c(pooled_aggregate_population_spfa_cloglog = "estimands",
                    two_pooled_populations_patients_relaxed_cloglog = "estimands"))
  mutate("binomial_poisson", "rate_exposure_weights",
         "to_vector(agd_target_weight[rows]));", "to_vector(E_agd[rows]));",
         reject = c(two_pooled_populations_patients_relaxed_cloglog = "estimands"))
  mutate("binomial_poisson", "rate_other_population_weights",
         "to_vector(agd_target_weight[rows]));",
         "to_vector(agd_target_weight[agd_of_pop[n_pop + 2 - p, 1:n_agd_pop[p]]]));",
         reject = c(two_pooled_populations_patients_relaxed_cloglog = "estimands"))
  mutate("binomial_poisson", "rate_effect_wrong_population",
         "delta[e] = exp(log_rate_pop[effect_mu[e], effect_pop[e]] -",
         "delta[e] = exp(log_rate_pop[effect_mu[e], 1] -",
         reject = c(three_treatments_spfa_cloglog = "estimands",
                    net_hier_partial_relax_qr_cloglog = "estimands"))

  # ---- count data with binary aggregate rows ----
  # The rows without their follow-up offsets, in the model block and in the
  # pointwise terms.
  mutate("poisson_binomial", "rows_no_follow_up",
         "vector[n_int] eta_int = Xq_int[k] * coef + log_follow_up_agd[k];",
         "vector[n_int] eta_int = Xq_int[k] * coef;",
         reject = c(three_treatments_spfa_log = "log_prob",
                    net_hier_class_log = "log_prob"))
  mutate("poisson_binomial", "pointwise_no_follow_up",
         "vector[n_int] eta_int = log_lambda_agd_int + log_follow_up_agd[k];",
         "vector[n_int] eta_int = log_lambda_agd_int;",
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))
  mutate("poisson_binomial", "hier_binomial_first_intercept",
         "binomial_agd_lp(append_row(mu, beta_tilde),",
         "binomial_agd_lp(append_row(rep_vector(mu[1], n_mu), beta_tilde),",
         reject = all_fail("log_prob", hier_cases[["poisson"]]))
  # Rows of a population weighted equally, not by n_agd * follow-up.
  mutate("poisson_binomial", "equal_weights",
         "to_vector(agd_target_weight[rows]));", "rep_vector(1, n_agd_pop[p]));",
         reject = c(pooled_aggregate_population_spfa_log = "estimands"))
  mutate("poisson_binomial2", "binomial2_as_binomial", "if (two_parameter)",
         "if (0)", reject = c(three_treatments_spfa_log = "log_prob",
                              net_hier_spfa_log = "log_prob"))
  mutate("poisson_binomial2", "binomial2_pointwise_as_binomial",
         "if (agd_family == 2)", "if (0)",
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))

  # ---- the negative binomial on one side ----
  mutate("negbinomial_poisson", "patients_poisson",
         "if (ipd_overdispersed) {", "if (0) {",
         reject = c(three_treatments_spfa_log = "log_prob"))
  mutate("negbinomial_poisson", "no_dispersion_prior",
         "if (overdispersed) {", "if (0) {",
         reject = c(three_treatments_spfa_log = "log_prob"))
  # The patients' pointwise terms under the other side's likelihood.
  mutate("negbinomial_poisson", "pointwise_patients_poisson",
         "if (ipd_overdispersed)", "if (0)", occurrence = 2L,
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))
  mutate("poisson_negbinomial", "patients_negbinomial",
         "if (ipd_overdispersed) {", "if (1) {",
         reject = c(three_treatments_spfa_log = "log_prob"))
  mutate("poisson_negbinomial", "aggregate_poisson",
         "if (agd_family == 4) {", "if (0) {", occurrence = 1L,
         reject = c(three_treatments_spfa_log = "log_prob",
                    aggregate_only_spfa_log = "log_prob"))
  mutate("poisson_negbinomial", "pointwise_patients_negbinomial",
         "if (ipd_overdispersed)", "if (1)", occurrence = 2L,
         reject = c(three_treatments_spfa_log = "pointwise_log_lik"))

  # ---- aggregate rows given as strata ----
  # In every family with strata of the binary and count programs: the rows'
  # counts ignored, the points of a stratified row weighted equally, the
  # model block's unweighted functions, and the pointwise terms of a
  # stratified row unweighted. The first row of each case is stratified. The
  # normal program's controls follow below.
  strata_case <- c(binomial_strata = "three_treatments_spfa_logit",
                   binomial2_strata = "three_treatments_spfa_logit",
                   binomial_poisson_strata = "three_treatments_spfa_cloglog",
                   poisson_strata = "three_treatments_spfa_log",
                   negbinomial_strata = "three_treatments_spfa_log",
                   poisson_binomial2_strata = "three_treatments_spfa_log",
                   binomial_moments_strata = "three_treatments_spfa_logit",
                   binomial_exact_strata = "three_treatments_spfa_logit",
                   poisson_binomial_exact_strata = "three_treatments_spfa_log")
  for (f in names(strata_case)) {
    one <- function(what) stats::setNames(what, strata_case[[f]])
    mutate(f, "strata_ignored",
           "for (k in 1:n_rows) out[k] = weighted ? stratified[k] : 0;",
           "for (k in 1:n_rows) out[k] = 0;",
           include = "row_weight_functions.stan", reject = one("log_prob"))
    mutate(f, "strata_equal_weights",
           "for (i in 1:n_int) log_w[k][i] = log(c_int[k, i]) - log_n;",
           "for (i in 1:n_int) log_w[k][i] = -log(n_int);",
           include = "row_weight_functions.stan",
           # The exact likelihood reads counts; its weights are in the
           # populations alone.
           reject = one(if (grepl("exact", f)) "estimands" else "log_prob"))
    mutate(f, "strata_model_unweighted",
           "  if (weighted || agd_family >= 5) {", "  if (0) {",
           reject = one("log_prob"))
  }
  # The pointwise terms of a stratified row, and its populations, read
  # unweighted.
  for (f in c("binomial_strata", "binomial2_strata", "binomial_moments_strata",
              "binomial_exact_strata")) {
    mutate(f, "strata_pointwise_unweighted",
           "else if (row_weighted[k] || agd_family >= 5)", "else if (0)",
           reject = c(three_treatments_spfa_logit = "pointwise_log_lik"))
    mutate(f, "strata_population_unweighted", "if (row_weighted[k]) {",
           "if (0) {", reject = c(three_treatments_spfa_logit = "estimands"))
  }
  for (f in c("poisson_strata", "negbinomial_strata",
              "poisson_binomial2_strata", "poisson_binomial_exact_strata")) {
    mutate(f, "strata_pointwise_unweighted",
           "if (row_weighted[k] || agd_family >= 5) {",
           "if (0) {", reject = c(three_treatments_spfa_log = "pointwise_log_lik"))
    mutate(f, "strata_population_unweighted",
           "log_rate_k[k] = log_wmean_exp(mu[a] + X_int[k] * b, log_w_int[k]);",
           "log_rate_k[k] = log_mean_exp_vec(mu[a] + X_int[k] * b);",
           reject = c(three_treatments_spfa_log = "estimands"))
  }
  # The normal program: the identity and the log link each, and a case with
  # hierarchical intercepts, whose model block forms its coefficients first.
  normal_one <- function(what) {
    c(three_treatments_spfa_identity = what, four_treatments_relaxed_log = what)
  }
  mutate("normal_strata", "strata_ignored",
         "for (k in 1:n_rows) out[k] = weighted ? stratified[k] : 0;",
         "for (k in 1:n_rows) out[k] = 0;",
         include = "row_weight_functions.stan", reject = normal_one("log_prob"))
  mutate("normal_strata", "strata_equal_weights",
         "for (i in 1:n_int) log_w[k][i] = log(c_int[k, i]) - log_n;",
         "for (i in 1:n_int) log_w[k][i] = -log(n_int);",
         include = "row_weight_functions.stan", reject = normal_one("log_prob"))
  mutate("normal_strata", "strata_model_unweighted", "  if (weighted) {",
         "  if (0) {",
         reject = c(normal_one("log_prob"),
                    net_hier_spfa_identity = "log_prob"))
  mutate("normal_strata", "strata_pointwise_unweighted",
         "if (row_weighted[k]) {", "if (0) {",
         reject = normal_one("pointwise_log_lik"))
  mutate("normal_strata", "strata_population_unweighted",
         "row_a[k] = normal_row_link_mean(theta_k, link, row_weighted[k],",
         "row_a[k] = normal_row_link_mean(theta_k, link, 0,",
         reject = normal_one("estimands"))
  # Each link's weighted mean replaced by the unweighted one: the identity
  # link's in every site, then the log link's.
  mutate("normal_strata", "strata_identity_mean_unweighted",
         "if (row_weighted) return dot_product(exp(log_w), theta);",
         "if (row_weighted) return mean(theta);",
         reject = c(three_treatments_spfa_identity = "log_prob",
                    three_treatments_relaxed_identity = "pointwise_log_lik",
                    study_intercepts_relaxed_identity = "estimands"))
  mutate("normal_strata", "strata_log_mean_unweighted",
         "if (row_weighted) return log_wmean_exp(theta, log_w);",
         "if (row_weighted) return log_mean_exp_vec(theta);",
         reject = c(four_treatments_relaxed_log = "log_prob",
                    net_slope_class_qr_log = "pointwise_log_lik",
                    net_hier_class_log = "estimands"))
  # A stratified row read at twice its standard error.
  mutate("normal_strata", "strata_row_se",
         "y_agd[k] ~ normal(link == 1 ? m : exp(m), se_agd[k]);",
         "y_agd[k] ~ normal(link == 1 ? m : exp(m), 2 * se_agd[k]);",
         reject = normal_one("log_prob"))
  # The hierarchical intercepts of the weighted rows shifted by one: a finite
  # wrong coefficient, so the rejection is a disagreement and not a refusal.
  mutate("normal_strata", "strata_hierarchical_coefficients",
         "if (hierarchical) coef_h = append_row(mu, beta_tilde);",
         "if (hierarchical) coef_h = append_row(mu + 1, beta_tilde);",
         reject = c(net_hier_spfa_identity = "log_prob",
                    net_hier_class_log = "log_prob"))

  mutate("binomial_poisson_strata", "strata_rate_unweighted",
         "if (row_weighted) return log_wmean_exp(log_rate, log_w);",
         "if (0) return log_wmean_exp(log_rate, log_w);",
         include = "strata_functions.stan",
         reject = c(three_treatments_spfa_cloglog = "log_prob",
                    net_hier_spfa_cloglog = "pointwise_log_lik"))
  mutate("binomial_poisson_strata", "strata_rate_population_unweighted",
         "if (row_weighted[rows[j]])", "if (0)",
         reject = c(pooled_aggregate_population_spfa_cloglog = "estimands"))
  # The two-parameter binomial of a stratified row: the size n, and the
  # binomial at the averaged probability in its place.
  mutate("binomial2_strata", "strata_binomial2_size_n",
         "n_star = n * exp(2 * log_p_bar - log_p2_bar);", "n_star = n;",
         include = "strata_functions.stan",
         reject = c(three_treatments_spfa_logit = "log_prob",
                    four_treatments_relaxed_probit = "log_prob"))
  for (f in c("binomial2_strata", "poisson_binomial2_strata")) {
    mutate(f, "strata_binomial2_as_binomial",
           "return integrated_binomial2_weighted_lpmf(r | n, eta, link_code, log_w, c);",
           "return integrated_binomial_weighted_lpmf(r | n, eta, link_code, log_w);",
           include = "strata_functions.stan",
           reject = stats::setNames("log_prob", strata_case[[f]]))
  }
  # The negative binomial's size without the spread of the weighted rates.
  mutate("negbinomial_strata", "strata_total_size_n_phi", "n * phi * ratio);",
         "n * phi);", reject = c(three_treatments_spfa_log = "log_prob"))
  # The binary rows of the count program without their follow-up times.
  mutate("poisson_binomial2_strata", "strata_rows_no_follow_up",
         "r_agd, n_agd, log_follow_up_agd, 3, agd_family,",
         "r_agd, n_agd, rep_vector(0, n_agd_rows), 3, agd_family,",
         reject = c(three_treatments_spfa_log = "log_prob"))

  # ---- the two-moment count model and the exact likelihood ----
  # The moment model: s = 0 (the binomial at the averaged probability), the
  # Bernoulli piece dropped, the floor not applied, and the plain binomial in
  # its place in the generated quantities.
  moments_cases <- c(three_treatments_spfa_logit = "log_prob",
                     four_treatments_relaxed_probit = "log_prob")
  mutate("binomial_moments", "moments_s_zero", "if (d0 <= 0) return",
         "if (1) return", include = "binomial_moments_functions.stan",
         reject = moments_cases)
  mutate("binomial_moments", "moments_no_bernoulli",
         "if (t - i - 1 >= 0 && t - i - 1 <= m0)", "if (0)",
         include = "binomial_moments_functions.stan", reject = moments_cases)
  mutate("binomial_moments", "moments_floor_not_applied", "if (g <= 0) {",
         "if (0) {", include = "binomial_moments_functions.stan",
         reject = c(floor_row_spfa_logit = "log_prob"))
  # The Bernoulli piece's log probability through log(h), whose derivative
  # is not finite at a whole expected count; and the slack as V - h (1 - h),
  # which loses the pair sums of two patients of small risk.
  mutate("binomial_moments", "moments_log_h_at_whole_mean",
         "else lph = l1s + lu + h * exp(ls + ch - l1s - lu);",
         "else lph = log_sum_exp(l1s + lu, ls + log(h));",
         include = "binomial_moments_functions.stan",
         reject = c(two_patients_spfa_logit = "gradient"))
  mutate("binomial_moments", "moments_slack_subtracted",
         "if (A <= 1 && B <= 1 && (e == 0 || e == 1)) {", "if (0) {",
         include = "binomial_moments_functions.stan",
         reject = c(two_patients_spfa_logit = "log_prob"))
  # The mean's whole part read from its rounded sum.
  mutate("binomial_moments", "moments_floor_of_rounded_mean",
         "if (M - k + (A - B) < 0) k -= 1;", "if (0) k -= 1;",
         include = "binomial_moments_functions.stan",
         reject = c(two_patients_saturated_spfa_logit = "log_prob"))
  mutate("poisson_binomial_moments", "moments_rows_as_binomial",
         "  if (code == 5)", "  if (0)", include = "strata_functions.stan",
         reject = c(three_treatments_spfa_log = "log_prob"))
  # The exact likelihood: the count alone changed, one stratum dropped, the
  # counts of another stratified row (the first and third rows of the case's
  # three swap; the second has no strata), and the plain binomial in its
  # place.
  for (f in c("binomial_exact_strata", "poisson_binomial_exact_strata")) {
    one <- stats::setNames("log_prob", strata_case[[f]])
    mutate(f, "exact_count_minus_one", "int t = swap ? n - r : r;",
           "int t = swap ? n - r - 1 : r - 1;",
           include = "binomial_exact_functions.stan", reject = one)
    mutate(f, "exact_drop_stratum", "if (c[i] > 0) {",
           "if (c[i] > 0 && i > 1) {",
           include = "binomial_exact_functions.stan", reject = one)
    mutate(f, "exact_wrong_row_counts", "c_all[k], lch, lch_start[k]);",
           paste0("c_all[size(r_agd) + 1 - k], lch, ",
                  "lch_start[size(r_agd) + 1 - k]);"),
           include = "strata_functions.stan", reject = one)
    mutate(f, "exact_as_binomial", "  if (code == 6 && row_weighted)",
           "  if (0)", include = "strata_functions.stan", reject = one)
  }
}

# ---- outputs -----------------------------------------------------------------

# A listing compares nothing, so it leaves no result and no success marker.
if (list_only) quit(save = "no")
parity <- do.call(rbind, records)
write.csv(parity, file.path(out, "parity.csv"), row.names = FALSE)
failed <- parity[!parity$pass, , drop = FALSE]
mutation_table <- if (length(mutations)) do.call(rbind, mutations)
if (!is.null(mutation_table)) {
  write.csv(mutation_table, file.path(out, "mutations.csv"), row.names = FALSE)
}
writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))

# The gradient of a case compared with the R model is compared with finite
# differences, so its difference is reported apart from the other
# comparisons.
against_fd <- parity$quantity == "gradient" &
  vapply(cases[parity$case], against_reference, logical(1))
largest <- function(rows) {
  if (any(rows)) max(parity$max_abs_err[rows], na.rm = TRUE) else 0
}
summary_lines <- character()
for (f in unique(parity$family)) {
  rows <- parity$family == f
  line <- sprintf(
    paste("%-11s %d cases, %d comparisons, %d failures;",
          "largest absolute difference %.3g",
          "(gradient against finite differences: %.3g)"),
    f, length(unique(parity$case[rows])), sum(rows), sum(rows & !parity$pass),
    largest(rows & !against_fd), largest(rows & against_fd))
  if (!is.null(mutation_table)) {
    mine <- mutation_table$family == f
    line <- sprintf("%s; %d of %d mutations rejected", line,
                    sum(mutation_table$rejected[mine]), sum(mine))
  }
  summary_lines <- c(summary_lines, line)
}
summary_lines <- c(summary_lines, sprintf(
  "%d cases, %d comparisons, %d failures", length(cases), nrow(parity),
  nrow(failed)))
if (do_mutations && is.null(mutation_table)) {
  summary_lines <- c(summary_lines,
                     "no mutation control applies to the selected cases")
}
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (nrow(failed) || (!is.null(mutation_table) && !all(mutation_table$rejected))) {
  print(utils::head(failed, 20L))
  if (!is.null(mutation_table)) print(mutation_table)
  stop("Layout parity gate failed.")
}
writeLines(summary_lines, file.path(out, "SUCCESS.txt"))
