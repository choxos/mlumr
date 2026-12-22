#!/usr/bin/env Rscript
# Draw for draw identity of the layout survival programs with the frozen
# two-treatment survival programs: mlumr_survival.stan with the parametric
# ones and mlumr_survival_mspline.stan with the M-spline ones.
#
# Usage:
#   Rscript tests/parity/survival-draw-identity.R CASES.rds OUTPUT_DIR
#          [--exe-dir DIR] [--only PATTERN] [--iter N] [--production]
#
# For every core case of CASES.rds (build-consolidation-cases.R), one chain
# of N warmup and N sampling iterations (default 100 each) of the frozen
# program and of the layout program that fits its model, on the same data
# with the same seed. Both programs declare the same unconstrained parameters in the same
# order and add the same terms to the target in the same order, so the draws
# must be identical(): every variable the frozen program reports, against the
# layout program's variable under the frozen program's name, and the sampler
# diagnostics (log density, step size, leapfrog steps, divergences, tree
# depth, energy). The layout program's second `delta_conditional`, the first
# again, and its log prior (`lprior`, `lprior_parts`) are the variables with
# no frozen counterpart. Writes
# OUTPUT_DIR/draw-identity.csv; any difference fails the run.
#
# The layout program is compiled with the frozen survival_functions.stan in
# place of the production one, so that the comparison is of the programs
# alone. The production include evaluates the incomplete gamma above a shape
# of 500 with functions of its own, whose gradient differs from the frozen
# one (NaN there, or no convergence), and an early warmup trajectory can
# reach such shapes: with the production include, gengamma_spfa_none differs
# from warmup iteration 19 although its saved shapes stay near 0.56 (the
# route runs at initialization and in warmup iterations 2 to 18, at infinite
# and at finite second shapes). --production instead compares the layout
# programs in inst/stan with the frozen programs built on the production
# include, both with the production survival_functions.stan: the pairing
# that shipped until the four programs left inst/stan, whose programs and
# other includes the frozen copies are.
#
# Like the gate, this script must not load mlumr. It waits while the
# one-minute load average is above 6 before compiling a program and before
# each chain.

`%||%` <- function(a, b) if (is.null(a)) b else a
args <- commandArgs(trailingOnly = TRUE)
production <- "--production" %in% args
args <- setdiff(args, "--production")
at <- match(c("--exe-dir", "--only", "--iter"), args)
option <- function(i) if (is.na(i)) NULL else args[i + 1L]
exe_dir <- option(at[1L])
only <- option(at[2L])
iter <- as.integer(option(at[3L]) %||% "100")
args <- args[!seq_along(args) %in% c(at[!is.na(at)], at[!is.na(at)] + 1L)]
if (length(args) != 2L) {
  stop("Usage: Rscript survival-draw-identity.R CASES.rds OUTPUT_DIR ",
       "[--exe-dir DIR] [--only PATTERN] [--iter N] [--production]")
}
cases_file <- args[[1L]]
out <- args[[2L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- file.path(tempdir(), "draw-identity-stan")
unlink(stan_dir, recursive = TRUE)
dir.create(stan_dir)
file.copy(file.path(root, "inst", "stan", "."), stan_dir, recursive = TRUE)
frozen_dir <- file.path(parity_dir, "survival-consolidation-baseline-f3a3942")
if (production) {
  stan_dir <- file.path(root, "inst", "stan")
  copy <- file.path(tempdir(), "draw-identity-frozen")
  unlink(copy, recursive = TRUE)
  dir.create(copy)
  file.copy(file.path(frozen_dir, "."), copy, recursive = TRUE)
  stopifnot(file.copy(file.path(stan_dir, "include", "survival_functions.stan"),
                      file.path(copy, "include"), overwrite = TRUE))
  frozen_dir <- copy
} else {
  stopifnot(file.copy(file.path(frozen_dir, "include", "survival_functions.stan"),
                      file.path(stan_dir, "include"), overwrite = TRUE))
}
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
if (is.null(exe_dir)) {
  exe_dir <- file.path(tools::R_user_dir("mlumr", "cache"), "survival-gate",
                       paste0("cmdstan-", cmdstanr::cmdstan_version()))
}
source(file.path(parity_dir, "reuse-cmdstan.R"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

cases <- readRDS(cases_file)$cases
# The layout program of each frozen program.
layout_of <- c(mlumr_survival_spfa = "mlumr_survival",
               mlumr_survival_relaxed = "mlumr_survival",
               mlumr_survival_mspline_spfa = "mlumr_survival_mspline",
               mlumr_survival_mspline_relaxed = "mlumr_survival_mspline")
keep <- vapply(cases, function(x) {
  x$group == "core" && x$stem %in% names(layout_of)
}, logical(1))
cases <- cases[keep]
if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
if (!length(cases)) stop("No cases selected.")

models <- new.env()
model <- function(file, include_dir, dir) {
  key <- paste(file, dir)
  if (is.null(models[[key]])) {
    if (!compiled_already(file, include_dir, dir)) wait_for_load()
    models[[key]] <- compile_model(file, include_dir, dir)
  }
  models[[key]]
}

# The frozen program's name of each flat variable of a layout program for
# two-treatment data; NA for the duplicate `delta_conditional[2]` and for the
# stored log prior, `lprior` and `lprior_parts`, which the frozen programs do
# not report.
arm <- c("index", "comparator")
frozen_name <- function(x, relaxed) {
  idx <- function(m) as.integer(m[-1L])
  if (grepl("^lprior", x)) return(NA_character_)
  rules <- list(
    list("^mu\\[([12])\\]$", function(m) paste0("mu_", arm[idx(m)])),
    list("^beta\\[([12]),([0-9]+)\\]$", function(m) {
      i <- idx(m)
      if (relaxed) sprintf("beta_%s[%d]", arm[i[1L]], i[2L])
      else sprintf("beta[%d]", i[2L])
    }),
    list("^delta_beta\\[1,([0-9]+)\\]$", function(m) {
      sprintf("delta_beta[%d]", idx(m))
    }),
    list("^aux_of_mu\\[([12])\\]$", function(m) {
      c("aux_val", "aux_val_cmp")[idx(m)]
    }),
    list("^aux2_of_mu\\[([12])\\]$", function(m) {
      c("aux2_val", "aux2_val_cmp")[idx(m)]
    }),
    list("^scoef_of_mu\\[([12]),([0-9]+)\\]$", function(m) {
      i <- idx(m)
      sprintf("%s[%d]", c("scoef_idx", "scoef_cmp")[i[1L]], i[2L])
    }),
    list("^delta_conditional\\[([12])\\]$", function(m) {
      if (idx(m) == 1L) "delta_conditional" else NA_character_
    }),
    list("^(delta|rmst_diff)\\[([12])\\]$", function(m) {
      paste0(m[2L], "_", arm[as.integer(m[3L])])
    }),
    list("^loghr\\[([12]),([0-9]+)\\]$", function(m) {
      i <- idx(m)
      sprintf("loghr_%s[%d]", arm[i[1L]], i[2L])
    }),
    list("^(surv|haz|cumhaz)_pop\\[([12]),([12]),([0-9]+)\\]$", function(m) {
      i <- as.integer(m[3:5])
      sprintf("%s_%s_%s[%d]", m[2L], arm[i[1L]], arm[i[2L]], i[3L])
    }),
    list("^rmst_pop\\[([12]),([12])\\]$", function(m) {
      i <- idx(m)
      sprintf("rmst_%s_%s", arm[i[1L]], arm[i[2L]])
    })
  )
  for (r in rules) {
    m <- regmatches(x, regexec(r[[1L]], x))[[1L]]
    if (length(m)) return(r[[2L]](m))
  }
  x
}

sample_once <- function(mod, sd) {
  wait_for_load()
  dir <- tempfile("draws-")
  dir.create(dir)
  fit <- mod$sample(data = sd, chains = 1, iter_warmup = iter,
                    iter_sampling = iter, seed = 2026, refresh = 0,
                    output_dir = dir, show_messages = FALSE,
                    show_exceptions = FALSE)
  draws <- as.data.frame(posterior::as_draws_df(fit$draws()))
  diag <- as.data.frame(posterior::as_draws_df(fit$sampler_diagnostics()))
  list(draws = draws[, setdiff(names(draws), c(".chain", ".iteration", ".draw")),
                     drop = FALSE],
       diag = diag[, setdiff(names(diag), c(".chain", ".iteration", ".draw")),
                   drop = FALSE])
}

rows <- list()
for (case in cases) {
  t0 <- Sys.time()
  old_mod <- model(file.path(frozen_dir, paste0(case$stem, ".stan")),
                   frozen_dir, file.path(exe_dir, if (production) {
                     "frozen-production-include"
                   } else {
                     "frozen"
                   }))
  new_mod <- model(file.path(stan_dir, paste0(layout_of[[case$stem]], ".stan")),
                   stan_dir,
                   file.path(exe_dir, if (production) {
                     "candidate"
                   } else {
                     "draw-identity"
                   }))
  old <- sample_once(old_mod, case$data)
  new <- sample_once(new_mod, case$data)
  relaxed <- grepl("_relaxed$", case$stem)
  renamed <- vapply(names(new$draws), frozen_name, character(1),
                    relaxed = relaxed)
  dropped <- names(new$draws)[is.na(renamed)]
  new_draws <- new$draws[, !is.na(renamed), drop = FALSE]
  names(new_draws) <- renamed[!is.na(renamed)]
  same_names <- setequal(names(old$draws), names(new_draws)) &&
    identical(grep("^lprior", dropped, value = TRUE, invert = TRUE),
              "delta_conditional[2]") &&
    "lprior" %in% dropped
  differ <- if (same_names) {
    names(old$draws)[!vapply(names(old$draws), function(v) {
      identical(old$draws[[v]], new_draws[[v]])
    }, logical(1))]
  } else {
    NA_character_
  }
  same_diag <- identical(old$diag, new$diag)
  pass <- same_names && !length(differ) && same_diag
  rows[[case$id]] <- data.frame(
    case = case$id, program = case$stem, variables = ncol(old$draws),
    draws = nrow(old$draws), names_match = same_names,
    variables_differing = length(differ), diagnostics_identical = same_diag,
    first_differing = if (length(differ)) differ[[1L]] else "",
    pass = pass, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    stringsAsFactors = FALSE
  )
  cat(sprintf("%-32s %s (%d variables, %d draws, %.0f s)\n", case$id,
              if (pass) "identical" else "DIFFERENT", ncol(old$draws),
              nrow(old$draws), rows[[case$id]]$seconds))
}
table <- do.call(rbind, rows)
write.csv(table, file.path(out, "draw-identity.csv"), row.names = FALSE)
cat(sprintf("\n%d of %d cases identical draw for draw\n", sum(table$pass),
            nrow(table)))
if (!all(table$pass)) {
  print(table[!table$pass, ], row.names = FALSE)
  stop("Draw identity failed.")
}
