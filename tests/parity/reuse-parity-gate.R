#!/usr/bin/env Rscript
# Native parity gate for the four two-treatment survival models: the models as
# they were in production at f3a3942, frozen in
# survival-consolidation-baseline-f3a3942/, which compute the comparator
# linear predictor once per arm unless the data flag `reuse_arm_eta` is 0,
# against the frozen pre-reuse models in survival-baseline-6a366a0/. The two
# layout programs that replaced the four in inst/stan are compared with the
# f3a3942 copies by survival-consolidation-gate.R; this gate keeps the first
# link of that chain reproducible. Every case runs twice, with the flag set to 1
# (tagged `:reuse`) and to 0 (tagged `:no_reuse`). A case whose comparator
# rows hold ties runs twice more (tagged `:tied`): the f3a3942 model then
# receives the collapsed rows that tie aggregation sends, with their
# multiplicities, while the pre-reuse model still receives every row. The four
# runs are the four values of mlumr(optimization =): "reuse", "none", "all"
# and "tieagg", each held to the pre-reuse models.
#
# Usage:
#   Rscript tests/parity/reuse-parity-gate.R CASES.rds OUTPUT_DIR
#          [--mutations] [--exe-dir DIR] [--only PATTERN]
#
# CASES.rds comes from build-reuse-cases.R. This script does not load mlumr:
# cmdstanr's model methods are built against a second copy of TBB, and loading
# them next to the package's RcppParallel copy fails on macOS and crashes on
# Linux, so the fixtures are built in one process and compared in this one.
#
# What is compared, at the same unconstrained points, for every case:
#   * the log density and its native reverse-mode gradient, with and without
#     the Jacobian adjustment;
#   * the constrained parameter mapping, exactly;
#   * every generated quantity, including each log_lik_ipd[i] and
#     log_lik_agd[j] in declaration order. For collapsed rows the f3a3942
#     model's log_lik_agd is first repeated over the original rows by the
#     case's row map, which is the expansion the package's diagnostics apply.
# With every multiplicity 1 and reuse_arm_eta = 0 the f3a3942 model must
# reproduce the pre-reuse model's log density and gradient exactly, not within
# the tolerance.
# Ordinary fixtures must be finite on both sides. The acceptance rule is
# componentwise, |x - y| <= atol + rtol * max(|x|, |y|), with atol = 1e-8 and
# rtol = 1e-10; every comparison's worst coordinate is written to
# OUTPUT_DIR/parity.csv.
#
# What fails the run instead of being skipped: a missing input, a frozen
# baseline or include file whose hash differs from its MANIFEST.txt, a
# candidate whose hash differs from the f3a3942 manifest, production includes
# that differ from the frozen ones, a candidate identical to its baseline, a
# parameter-count or output-schema change, a nonfinite value, a mismatch.
#
# --mutations additionally compiles six deliberately wrong candidates and
# checks that the gate rejects each for the right reason, and exercises the
# missing-file, identical-pair, nonfinite, and wrong-row-map rules directly.
#
# Both sides are compiled against the frozen includes in
# survival-baseline-6a366a0/include. Every one of them that production still
# has must hash to the production file, so the gate runs on the survival
# helpers the package ships; `retired_includes` names the one that left
# inst/stan with the four models, which no installed program reads, the prior
# densities and codes, which have since gained families that the four models do
# not take (the layout, ordered and consolidation gates hold those), and the
# binary
# functions, which none of the four models reads. Compiled
# executables and their generated C++ are kept in --exe-dir (default: the mlumr
# user cache, one directory per CmdStan version) and reused while the model
# and the includes hold what the executable was built from. A release gate
# should pass a fresh --exe-dir.

args <- commandArgs(trailingOnly = TRUE)
take_flag <- function(name) {
  hit <- match(name, args)
  if (is.na(hit)) return(FALSE)
  args <<- args[-hit]
  TRUE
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
  stop("Usage: Rscript reuse-parity-gate.R CASES.rds OUTPUT_DIR ",
       "[--mutations] [--exe-dir DIR] [--only PATTERN]")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
baseline_dir <- file.path(parity_dir, "survival-baseline-6a366a0")
production_dir <- file.path(root, "inst", "stan")
# The candidates are the four models as they were in production at f3a3942,
# compiled with the same includes as the baseline.
candidate_dir <- file.path(parity_dir, "survival-consolidation-baseline-f3a3942")
candidate_file <- function(stem) paste0(stem, ".stan")
retired_includes <- c("include/priors_hyperparameters.stan",
                      "include/priors_functions.stan",
                      "include/priors_sigma_hyperparameters.stan",
                      "include/survival_aux_hyperparameters.stan",
                      "include/binary_functions.stan")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Nothing an earlier run wrote may stand next to this run's results or outlive
# a run that stops before it has any: not the marker, and not a table this run
# may have no reason to write (mutations.csv, when no control applies).
unlink(file.path(out, c("SUCCESS.txt", "parity.csv", "mutations.csv",
                        "sessionInfo.txt")))
if (!requireNamespace("cmdstanr", quietly = TRUE)) stop("cmdstanr is required.")
if (!nzchar(Sys.which("git"))) stop("git is required for source hashes.")
cmdstan_version <- cmdstanr::cmdstan_version()
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "reuse-gate",
                       paste0("cmdstan-", cmdstan_version))
}
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")

stems <- c("mlumr_survival_spfa", "mlumr_survival_relaxed",
           "mlumr_survival_mspline_spfa", "mlumr_survival_mspline_relaxed")
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- inputs and hashes -------------------------------------------------------

require_file <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  invisible(path)
}
git_blob <- function(path) {
  require_file(path)
  v <- system2("git", c("hash-object", shQuote(path)), stdout = TRUE)
  if (length(v) != 1L || !is.null(attr(v, "status"))) stop("Hash failed: ", path)
  v
}
require_distinct <- function(baseline, candidate) {
  if (identical(git_blob(baseline), git_blob(candidate))) {
    stop("Baseline and candidate are the same source: ", basename(candidate))
  }
  invisible(TRUE)
}

manifest <- read.table(require_file(file.path(baseline_dir, "MANIFEST.txt")),
                       col.names = c("sha", "path"), stringsAsFactors = FALSE)
pin <- manifest$path[manifest$sha == "pin"]
manifest <- manifest[manifest$sha != "pin", ]
for (i in seq_len(nrow(manifest))) {
  frozen <- file.path(baseline_dir, manifest$path[i])
  if (git_blob(frozen) != manifest$sha[i]) {
    stop("Frozen baseline file changed since the pin: ", manifest$path[i])
  }
  if (startsWith(manifest$path[i], "include/") &&
        !manifest$path[i] %in% retired_includes) {
    current <- file.path(production_dir, manifest$path[i])
    if (git_blob(current) != manifest$sha[i]) {
      stop("Production include differs from the frozen one: ", manifest$path[i],
           ". A parity result would then mix an include change with the ",
           "predictor reuse; refresh the frozen baseline deliberately first.")
    }
  }
}
candidate_manifest <- require_file(file.path(candidate_dir, "MANIFEST.txt"))
frozen_candidates <- read.table(candidate_manifest, col.names = c("sha", "path"),
                                stringsAsFactors = FALSE)
candidate_hashes <- vapply(stems, function(s) {
  base <- file.path(baseline_dir, paste0(s, ".stan"))
  cand <- require_file(file.path(candidate_dir, candidate_file(s)))
  require_distinct(base, cand)
  pinned <- frozen_candidates$sha[frozen_candidates$path == candidate_file(s)]
  if (!identical(git_blob(cand), pinned)) {
    stop("Candidate differs from its manifest: ", candidate_file(s))
  }
  git_blob(cand)
}, character(1))

# ---- comparison rule ---------------------------------------------------------

near <- function(a, b, atol = 1e-8, rtol = 1e-10) {
  if (length(a) != length(b)) {
    return(list(pass = FALSE, reason = "length", n = length(a),
                max_abs = NA_real_, max_scaled = NA_real_, worst = NA_character_))
  }
  if (!is.numeric(a) || !is.numeric(b) || !all(is.finite(a)) || !all(is.finite(b))) {
    return(list(pass = FALSE, reason = "nonfinite or non-numeric", n = length(a),
                max_abs = NA_real_, max_scaled = NA_real_, worst = NA_character_))
  }
  if (!length(a)) {
    return(list(pass = TRUE, reason = "", n = 0L, max_abs = 0, max_scaled = 0,
                worst = NA_character_))
  }
  gap <- abs(a - b)
  tol <- atol + rtol * pmax(abs(a), abs(b))
  scaled <- ifelse(tol > 0, gap / tol, ifelse(gap == 0, 0, Inf))
  w <- which.max(scaled)
  list(pass = all(gap <= tol), reason = "", n = length(a), max_abs = max(gap),
       max_scaled = max(scaled), worst = names(a)[w] %||% as.character(w))
}

records <- list()
record <- function(case, quantity, point, jacobian, res) {
  records[[length(records) + 1L]] <<- data.frame(
    case = case, quantity = quantity, point = point,
    jacobian = if (is.na(jacobian)) "" else as.character(jacobian),
    n = res$n, max_abs_err = res$max_abs, max_scaled_err = res$max_scaled,
    worst = res$worst %||% NA_character_, pass = res$pass, reason = res$reason,
    stringsAsFactors = FALSE)
  invisible(res$pass)
}
fail <- function(case, quantity, reason) {
  record(case, quantity, NA_integer_, NA, list(pass = FALSE, reason = reason,
         n = NA_integer_, max_abs = NA_real_, max_scaled = NA_real_,
         worst = NA_character_))
}
write_records <- function() {
  if (length(records)) {
    write.csv(do.call(rbind, records), file.path(out, "parity.csv"),
              row.names = FALSE)
  }
}

# Flatten a named list of arrays to one named vector in the model's variable
# declaration order, column-major within each variable, so the two sides are
# compared coordinate by coordinate under the same names.
flatten <- function(x, order) {
  pieces <- lapply(order, function(nm) {
    v <- x[[nm]]
    if (is.null(v) || !length(v)) return(setNames(numeric(), character()))
    d <- dim(v) %||% length(v)
    idx <- apply(arrayInd(seq_along(v), d), 1L, paste, collapse = ",")
    setNames(as.numeric(v), paste0(nm, "[", idx, "]"))
  })
  unlist(pieces)
}

# ---- compilation -------------------------------------------------------------

source(file.path(dirname(script), "reuse-cmdstan.R"))

parameter_names <- function(stem) {
  if (grepl("mspline", stem, fixed = TRUE)) {
    c("beta_tilde", "u_lscoef", "sigma_smooth")
  } else {
    c("beta_tilde", "aux_raw", "aux2_raw")
  }
}

# ---- one case ----------------------------------------------------------------

flag_name <- function(flag) if (identical(flag, 1L)) "reuse" else "no_reuse"
case_tag <- function(case, flag, tied) {
  paste0(case$id, if (tied) ":tied", ":", flag_name(flag))
}
has_ties <- function(case) case$collapsed$n_agd < case$data$n_agd

# Repeat the retained rows' log_lik_agd over the original rows.
expand_pointwise <- function(q, map) {
  at <- which(startsWith(names(q), "log_lik_agd["))
  if (length(at) != max(map) || any(diff(at) != 1L)) {
    stop("log_lik_agd does not hold one value per retained row.")
  }
  agd <- q[at][map]
  names(agd) <- paste0("log_lik_agd[", seq_along(map), "]")
  c(q[seq_len(at[1L] - 1L)], agd, q[-seq_len(at[length(at)])])
}

run_case <- function(pair, case, flag, tied = FALSE,
                     tag = case_tag(case, flag, tied), map = case$map) {
  sd <- case$data
  if (!is.list(sd)) stop("Case has no Stan data list: ", tag)
  if (is.null(sd$agd_count) || !all(sd$agd_count == 1L) ||
        is.null(case$collapsed) || is.null(case$map)) {
    stop("Case ", case$id, " carries no multiplicities; rebuild the cases ",
         "with build-reuse-cases.R from this tree.")
  }
  # Cases built before the flag existed would fail at the first skeleton with a
  # missing-variable error from CmdStan; say why instead.
  if (!identical(sd$reuse_arm_eta, 1L)) {
    stop("Case ", case$id, " was not built with reuse_arm_eta = 1; rebuild the ",
         "cases with build-reuse-cases.R from this tree.")
  }
  sd$reuse_arm_eta <- flag
  sd_new <- if (tied) case$collapsed else sd
  sd_new$reuse_arm_eta <- flag
  old <- skeleton(pair$old, sd)
  new <- skeleton(pair$new, sd_new)

  vars_old <- old$metadata()$stan_variables
  vars_new <- new$metadata()$stan_variables
  sizes_new <- new$metadata()$stan_variable_sizes
  if (tied) {
    # The one size that may differ, and only in this way.
    if (!identical(sizes_new$log_lik_agd, as.numeric(sd_new$n_agd))) {
      fail(tag, "schema", "log_lik_agd is not one value per retained row")
      return(invisible(FALSE))
    }
    sizes_new$log_lik_agd <- as.numeric(sd$n_agd)
  }
  if (!identical(vars_old, vars_new) ||
        !identical(old$metadata()$stan_variable_sizes, sizes_new)) {
    fail(tag, "schema", "generated-output schema differs")
    return(invisible(FALSE))
  }
  pars <- parameter_names(case$stem)
  sizes <- old$metadata()$stan_variable_sizes
  np <- sum(vapply(pars, function(n) {
    s <- sizes[[n]]
    if (is.null(s)) 0 else prod(s)
  }, numeric(1)))
  if (np < 1) stop("No unconstrained parameters found for ", tag)

  # Drawn under a restored RNG state on purpose: cmdstanr names its temporary
  # CSV files from R's RNG, so a global set.seed() here would give two fits
  # in one minute the same file name, and the finalizer of the older fit
  # would delete the newer fit's file.
  U <- case$upars
  if (is.null(U)) {
    U <- withr::with_seed(2026, rbind(
      rep(0, np), matrix(stats::rnorm(6L * np, sd = 0.3), 6L, np)))
  }
  if (!is.matrix(U) || ncol(U) != np || !nrow(U)) {
    stop("Invalid unconstrained test vectors for ", tag)
  }
  pointwise <- c(paste0("log_lik_ipd[", seq_len(sd$n_ipd), "]"),
                 paste0("log_lik_agd[", seq_len(sd$n_agd), "]"))
  # Without the reuse and without ties nothing in the computation changed.
  exact <- !tied && identical(flag, 0L) && is.null(pair$mutant)

  for (k in seq_len(nrow(U))) {
    u <- U[k, ]
    for (jac in c(TRUE, FALSE)) {
      a <- as.numeric(old$log_prob(u, jacobian = jac))
      b <- as.numeric(new$log_prob(u, jacobian = jac))
      names(a) <- names(b) <- "lp"
      record(tag, "log_prob", k, jac, near(a, b))
      if (exact) record(tag, "log_prob_exact", k, jac, near(a, b, 0, 0))
      ga <- as.numeric(old$grad_log_prob(u, jacobian = jac))
      gb <- as.numeric(new$grad_log_prob(u, jacobian = jac))
      if (length(ga) != np || length(gb) != np) {
        fail(tag, "gradient", "gradient length differs from the parameter count")
        next
      }
      names(ga) <- names(gb) <- paste0("u[", seq_len(np), "]")
      record(tag, "gradient", k, jac, near(ga, gb))
      if (exact) record(tag, "gradient_exact", k, jac, near(ga, gb, 0, 0))
    }
    po <- flatten(old$constrain_variables(u, transformed_parameters = FALSE,
                                          generated_quantities = FALSE), pars)
    pn <- flatten(new$constrain_variables(u, transformed_parameters = FALSE,
                                          generated_quantities = FALSE), pars)
    if (!identical(names(po), names(pn)) || length(po) != np) {
      fail(tag, "constrained_parameters", "parameter names or count differ")
      next
    }
    record(tag, "constrained_parameters", k, NA, near(po, pn, atol = 0, rtol = 0))
    qo <- flatten(old$constrain_variables(u, transformed_parameters = TRUE,
                                          generated_quantities = TRUE), vars_old)
    qn <- flatten(new$constrain_variables(u, transformed_parameters = TRUE,
                                          generated_quantities = TRUE), vars_new)
    if (tied) qn <- expand_pointwise(qn, map)
    if (!identical(names(qo), names(qn))) {
      fail(tag, "generated_quantities", "output names or order differ")
      next
    }
    record(tag, "generated_quantities", k, NA, near(qo, qn))
    if (!all(pointwise %in% names(qo))) {
      fail(tag, "pointwise_log_lik", "pointwise likelihood columns missing")
      next
    }
    record(tag, "pointwise_log_lik", k, NA, near(qo[pointwise], qn[pointwise]))
  }
  invisible(TRUE)
}

# ---- run ---------------------------------------------------------------------

bundle <- readRDS(require_file(cases_file))
cases <- bundle$cases
if (!is.list(cases) || !length(cases)) stop("No test cases in ", cases_file)
ids <- vapply(cases, `[[`, character(1), "id")
if (anyDuplicated(ids)) stop("Duplicate case identifiers.")
if (!is.null(only)) {
  cases <- cases[grepl(only, ids)]
  if (!length(cases)) stop("No case matches --only ", only)
}
used_stems <- unique(vapply(cases, `[[`, character(1), "stem"))
if (!all(used_stems %in% stems)) stop("Unknown model stem in the cases.")

started <- Sys.time()
writeLines(c(paste("Frozen baseline pin:", pin),
             paste("CmdStan:", cmdstan_version),
             paste("cmdstanr:", as.character(utils::packageVersion("cmdstanr"))),
             paste("Cases built:", bundle$meta$created, "with mlumr",
                   bundle$meta$mlumr_version, "at", bundle$meta$git_head),
             capture.output(sessionInfo())),
           file.path(out, "sessionInfo.txt"))

compiled <- list()
for (s in used_stems) {
  t0 <- Sys.time()
  compiled[[s]] <- list(
    old = compile_model(file.path(baseline_dir, paste0(s, ".stan")),
                        baseline_dir, file.path(exe_dir, "baseline")),
    new = compile_model(file.path(candidate_dir, candidate_file(s)),
                        baseline_dir, file.path(exe_dir, "candidate")))
  cat(sprintf("compiled %s pair in %.0f s\n", s,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

for (case in cases) {
  for (tied in c(FALSE, if (has_ties(case)) TRUE)) {
    for (flag in c(1L, 0L)) {
      t0 <- Sys.time()
      tag <- case_tag(case, flag, tied)
      run_case(compiled[[case$stem]], case, flag, tied)
      write_records()
      cat(sprintf("%-62s %s (%.0f s)\n", tag,
                  if (all(vapply(records, function(r) r$case != tag || r$pass,
                                 logical(1)))) "pass" else "FAIL",
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
}
if (!any(vapply(cases, has_ties, logical(1))) && is.null(only)) {
  stop("No case has tied comparator rows, so tie aggregation went untested.")
}
write_records()
parity <- do.call(rbind, records)
parity_failed <- any(!parity$pass)

# ---- mutation controls -------------------------------------------------------

mutations <- list()
note_mutation <- function(name, case, expectation, observed, pass) {
  mutations[[length(mutations) + 1L]] <<- data.frame(
    mutation = name, case = case, expectation = expectation,
    observed = observed, pass = pass, stringsAsFactors = FALSE)
}

if (do_mutations) {
  mutate_source <- function(lines, kind) {
    gq <- grep("^generated quantities", lines)
    if (length(gq) != 1L) stop("Cannot locate the generated quantities block.")
    x <- lines
    tail_idx <- gq:length(x)
    if (kind == "M1_arm_one_everywhere") {
      x <- gsub("eta_agd_arm[a][m]", "eta_agd_arm[1][m]", x, fixed = TRUE)
    } else if (kind == "M2_gq_wrong_grid_point") {
      x[tail_idx] <- gsub("eta_agd_arm[a][m]", "eta_agd_arm[a][1]", x[tail_idx],
                          fixed = TRUE)
    } else if (kind == "M3_gq_reversed_rows") {
      x[tail_idx] <- gsub("log_lik_agd[j] =", "log_lik_agd[n_agd + 1 - j] =",
                          x[tail_idx], fixed = TRUE)
    } else if (kind == "M8_no_reuse_skips_predictor") {
      # The off path forgets to compute the predictor, so it reads a cache
      # nothing filled. Only reuse_arm_eta = 0 can see this.
      hit <- grep("if (!reuse_arm_eta)", x, fixed = TRUE)
      if (length(hit) != 2L) stop("Cannot locate the per-row predictor.")
      x <- x[-c(hit, hit + 1L)]
    } else if (kind == "M9_multiplicity_ignored") {
      x <- sub("target += dot_product(to_vector(agd_count), agd_ll);",
               "target += sum(agd_ll);", x, fixed = TRUE)
    } else if (kind == "M10_pointwise_weighted") {
      x[tail_idx] <- sub("log_lik_agd[j] = log_sum_exp(ll) - log(n_int);",
                         "log_lik_agd[j] = agd_count[j] * (log_sum_exp(ll) - log(n_int));",
                         x[tail_idx], fixed = TRUE)
    } else {
      stop("Unknown mutation ", kind)
    }
    if (identical(x, lines)) stop("Mutation ", kind, " changed nothing.")
    x
  }
  # Outcome of a run against a mutant, by quantity.
  outcome <- function(case_id) {
    r <- do.call(rbind, records)
    r <- r[r$case == case_id, ]
    tapply(r$pass, r$quantity, all)
  }
  pick <- function(pattern) {
    hit <- cases[grepl(pattern, ids[match(vapply(cases, `[[`, character(1), "id"), ids)])]
    if (!length(hit)) stop("No case matches ", pattern)
    hit[[1L]]
  }
  stem <- "mlumr_survival_spfa"
  single <- pick("^weibull_spfa_base$")
  multi <- pick("^weibull_spfa_base_multiarm_defensive$")
  with_ties <- pick("^weibull_spfa_tied$")
  src <- readLines(file.path(candidate_dir, candidate_file(stem)),
                   warn = FALSE)
  base_mod <- compiled[[stem]]$old

  # A mutant may also throw rather than return a wrong value; that is a failure
  # of the case, not of the gate.
  run_mutant <- function(pair, case, flag, tag, tied = FALSE, map = case$map) {
    tryCatch(run_case(pair, case, flag, tied = tied, tag = tag, map = map),
             error = function(e) fail(tag, "log_prob", conditionMessage(e)))
  }
  for (kind in c("M1_arm_one_everywhere", "M2_gq_wrong_grid_point",
                 "M3_gq_reversed_rows", "M8_no_reuse_skips_predictor",
                 "M9_multiplicity_ignored", "M10_pointwise_weighted")) {
    mdir <- file.path(exe_dir, "mutants", kind)
    dir.create(mdir, recursive = TRUE, showWarnings = FALSE)
    mfile <- file.path(mdir, candidate_file(stem))
    writeLines(mutate_source(src, kind), mfile)
    mutant <- compile_model(mfile, baseline_dir, mdir)
    pair <- list(old = base_mod, new = mutant, mutant = kind)
    if (kind %in% c("M9_multiplicity_ignored", "M10_pointwise_weighted")) {
      # Both are invisible while every multiplicity is 1.
      run_mutant(pair, with_ties, 1L, tag = paste0(kind, ":unit"))
      o <- outcome(paste0(kind, ":unit"))
      note_mutation(kind, with_ties$id, "passes with every multiplicity 1",
                    paste(names(o)[!o], collapse = ","), all(o))
      run_mutant(pair, with_ties, 1L, tag = paste0(kind, ":tied"), tied = TRUE)
      o <- outcome(paste0(kind, ":tied"))
      if (kind == "M9_multiplicity_ignored") {
        note_mutation(kind, with_ties$id,
                      "fails log_prob and gradient on collapsed rows; pointwise passes",
                      paste(names(o)[!o], collapse = ","),
                      !o[["log_prob"]] && !o[["gradient"]] &&
                        o[["pointwise_log_lik"]])
      } else {
        note_mutation(kind, with_ties$id,
                      "log_prob and gradient pass on collapsed rows; pointwise fails",
                      paste(names(o)[!o], collapse = ","),
                      o[["log_prob"]] && o[["gradient"]] &&
                        !o[["pointwise_log_lik"]])
      }
    } else if (kind == "M1_arm_one_everywhere") {
      run_mutant(pair, single, 1L, tag = paste0(kind, ":single_arm"))
      o <- outcome(paste0(kind, ":single_arm"))
      note_mutation(kind, single$id, "passes on one arm (the lookup is then correct)",
                    paste(names(o)[!o], collapse = ","), all(o))
      run_mutant(pair, multi, 1L, tag = paste0(kind, ":multi_arm"))
      o <- outcome(paste0(kind, ":multi_arm"))
      note_mutation(kind, multi$id, "fails log_prob and gradient on three arms",
                    paste(names(o)[!o], collapse = ","),
                    !o[["log_prob"]] && !o[["gradient"]])
    } else if (kind == "M8_no_reuse_skips_predictor") {
      run_mutant(pair, single, 1L, tag = paste0(kind, ":reuse"))
      o <- outcome(paste0(kind, ":reuse"))
      note_mutation(kind, single$id, "passes with reuse_arm_eta = 1",
                    paste(names(o)[!o], collapse = ","), all(o))
      run_mutant(pair, single, 0L, tag = paste0(kind, ":no_reuse"))
      o <- outcome(paste0(kind, ":no_reuse"))
      note_mutation(kind, single$id, "fails log_prob with reuse_arm_eta = 0",
                    paste(names(o)[!o], collapse = ","), !o[["log_prob"]])
    } else {
      run_mutant(pair, single, 1L, tag = kind)
      o <- outcome(kind)
      note_mutation(kind, single$id,
                    "log_prob, gradient, and parameters pass; generated quantities and pointwise fail",
                    paste(names(o)[!o], collapse = ","),
                    o[["log_prob"]] && o[["gradient"]] &&
                      o[["constrained_parameters"]] &&
                      !o[["generated_quantities"]] && !o[["pointwise_log_lik"]])
    }
  }
  # Rules exercised directly.
  r4 <- tryCatch(require_file(file.path(parity_dir, "no-such-model.stan")),
                 error = function(e) "error")
  note_mutation("M4_missing_required_file", "", "stops", format(r4),
                identical(r4, "error"))
  same <- file.path(candidate_dir, candidate_file(stem))
  r5 <- tryCatch(require_distinct(same, same), error = function(e) "error")
  note_mutation("M5_identical_pair", "", "stops", format(r5), identical(r5, "error"))
  r6 <- near(c(a = 1, b = Inf), c(a = 1, b = Inf))
  note_mutation("M6_nonfinite_both_sides", "", "fails", r6$reason, !r6$pass)
  r7 <- near(c(a = 1, b = NaN), c(a = 1, b = NaN))
  note_mutation("M7_nan_both_sides", "", "fails", r7$reason, !r7$pass)
  # A row map with the right histogram that sends two rows to each other's
  # retained row: the model is right and the expansion is wrong.
  swapped <- with_ties$map
  rows <- c(1L, which(swapped != swapped[1L])[1L])
  swapped[rows] <- swapped[rev(rows)]
  run_mutant(compiled[[stem]], with_ties, 1L, tag = "M11_wrong_row_map",
             tied = TRUE, map = swapped)
  o <- outcome("M11_wrong_row_map")
  note_mutation("M11_wrong_row_map", with_ties$id,
                "log_prob and gradient pass; pointwise fails",
                paste(names(o)[!o], collapse = ","),
                o[["log_prob"]] && o[["gradient"]] && !o[["pointwise_log_lik"]])

  mut <- do.call(rbind, mutations)
  write.csv(mut, file.path(out, "mutations.csv"), row.names = FALSE)
  print(mut[, c("mutation", "expectation", "observed", "pass")], row.names = FALSE)
  # Mutant rows are not parity evidence; keep them in parity.csv for the
  # record but judge the parity verdict on the real cases only.
  parity_failed <- any(!parity$pass[!grepl("^M[0-9]+_", parity$case)])
  write_records()
}

# ---- verdict -----------------------------------------------------------------

real <- parity[!grepl("^M[0-9]+_", parity$case), ]
cat(sprintf("\n%d cases, %d comparisons, %d failed; max abs error %.3g, max scaled error %.3g\n",
            length(cases), nrow(real), sum(!real$pass),
            max(real$max_abs_err, na.rm = TRUE),
            max(real$max_scaled_err, na.rm = TRUE)))
# Per setting, because the two answer different questions: with the reuse the
# summation order differs from the frozen model, without it nothing should.
is_tied <- grepl(":tied:", real$case, fixed = TRUE)
by_flag <- vapply(c("reuse", "no_reuse"), function(f) {
  r <- real[endsWith(real$case, paste0(":", f)) & !is_tied, ]
  max(r$max_abs_err, na.rm = TRUE)
}, numeric(1))
cat(sprintf("Every row sent: max abs error with reuse %.3g, without reuse %.3g\n",
            by_flag[["reuse"]], by_flag[["no_reuse"]]))
tied_rows <- real[is_tied, ]
n_tied <- length(unique(tied_rows$case))
tied_err <- if (nrow(tied_rows)) max(tied_rows$max_abs_err, na.rm = TRUE) else NA
cat(sprintf("Collapsed rows: %d runs, max abs error %.3g\n", n_tied, tied_err))
mutations_failed <- length(mutations) && !all(vapply(mutations, `[[`, logical(1), "pass"))
if (parity_failed || mutations_failed) {
  stop("Parity gate failed; see ", file.path(out, "parity.csv"))
}
writeLines(c(
  sprintf("Native parity gate passed on %d cases (%d comparisons) in %.0f s.",
          length(cases), nrow(real),
          as.numeric(difftime(Sys.time(), started, units = "secs"))),
  paste("Frozen baseline pin:", pin),
  paste("CmdStan", cmdstan_version, "cmdstanr",
        as.character(utils::packageVersion("cmdstanr"))),
  paste("Acceptance: |x - y| <= 1e-8 + 1e-10 * max(|x|, |y|) componentwise;",
        "constrained parameters exact"),
  sprintf("Max absolute error %.3g, max scaled error %.3g",
          max(real$max_abs_err, na.rm = TRUE), max(real$max_scaled_err, na.rm = TRUE)),
  sprintf("Every row sent, max absolute error with reuse_arm_eta = 1: %.3g; with 0: %.3g",
          by_flag[["reuse"]], by_flag[["no_reuse"]]),
  sprintf("Collapsed comparator rows: %d runs, max absolute error %.3g",
          n_tied, tied_err),
  paste("With every multiplicity 1 and reuse_arm_eta = 0 the log density and",
        "gradient equal the frozen model's exactly"),
  if (length(mutations)) sprintf("Mutation controls: %d of %d behaved as expected",
                                 sum(vapply(mutations, `[[`, logical(1), "pass")),
                                 length(mutations)),
  "Candidate sources:",
  paste0("  ", candidate_hashes, " ", basename(candidate_dir), "/",
         candidate_file(names(candidate_hashes))),
  "Cases:",
  paste0("  ", vapply(cases, `[[`, character(1), "id"))),
  file.path(out, "SUCCESS.txt"))
cat("SUCCESS\n")
