#!/usr/bin/env Rscript
# The survival programs as the package compiles them, through rstan:
# mlumr_survival.stan and mlumr_survival_mspline.stan on every fixture.
#
# Usage:
#   Rscript tests/parity/survival-rstan-check.R CASES.rds
#
# survival-consolidation-gate.R runs on CmdStan and never loads mlumr. This
# script loads the source tree and evaluates the package's own compiled
# survival programs, the ones every fit uses, on every fixture of
# CASES.rds (from build-consolidation-cases.R), each with the program that
# fits its model: the log density, with and
# without the Jacobian, at the gate's unconstrained points against the log
# density written in R (survival-reference.R), within the gate's tolerance.
# rstan reads data differently from CmdStan (a length-one vector is a scalar
# unless it carries a dimension, and empty arrays need their extents), so this
# is also where every fixture is shown to load. It then samples parametric
# and flexible fixtures briefly and compares every stored variable, under
# the program's own names, with the reference at the same draws; two of them
# have a comparator population of three arms of 40, 27 and 13 patients, whose
# estimands the programs weigh by those sizes.
#
# Gradients are not compared here, for the reason the gate gives.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript survival-rstan-check.R CASES.rds")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
pkgload::load_all(normalizePath(file.path(parity_dir, "..", "..")), quiet = TRUE)
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "survival-reference.R"))
cases <- readRDS(args[[1L]])$cases
# A case's stem names the two-treatment program that fitted its model
# before (two-treatment cases) or the layout program itself (networks).
compiled <- function(stem) {
  stem <- if (grepl("mspline", stem, fixed = TRUE)) {
    "mlumr_survival_mspline"
  } else {
    "mlumr_survival"
  }
  program <- asNamespace("mlumr")$stanmodels[[stem]]
  if (is.null(program)) stop("The package has no compiled ", stem, ".")
  program
}
within <- function(x, y) {
  is.finite(x) && is.finite(y) && abs(x - y) <= 1e-8 + 1e-10 * max(abs(x), abs(y))
}

failures <- character()
worst <- 0
for (case in cases) {
  d <- case$data
  # chains = 0 loads the data and returns a fit to evaluate; rstan says so.
  program <- compiled(case$stem)
  utils::capture.output({
    fit <- suppressWarnings(rstan::sampling(program, data = d, chains = 0))
  })
  for (u in case$points) {
    for (jac in c(FALSE, TRUE)) {
      lp <- as.numeric(rstan::log_prob(fit, u, adjust_transform = jac,
                                       gradient = FALSE))
      ref <- survival_lp(d, u, jac)
      if (!within(lp, ref)) failures <- union(failures, case$id)
      worst <- max(worst, abs(lp - ref) / max(1, abs(ref)))
    }
  }
}
n_points <- sum(vapply(cases, function(x) length(x$points), 1L))
cat(sprintf(paste("%d fixtures, %d points, with and without the Jacobian;",
                  "largest log density difference %.3g relative\n"),
            length(cases), n_points, worst))
if (length(failures)) {
  stop("rstan disagrees with the reference on: ",
       paste(failures, collapse = ", "))
}

# The parameters of a draw, as unconstrain_pars() takes them.
draw_pars <- function(fit, got, i) {
  dims <- fit@par_dims
  names <- names(rstan::get_inits(fit)[[1L]])
  stats::setNames(lapply(names, function(name) {
    dim <- dims[[name]]
    if (prod(dim) == 0) return(array(numeric(0), dim))
    x <- got[[name]]
    n <- dim(x)[1L]
    values <- x[i + (seq_len(prod(dim)) - 1L) * n]
    if (!length(dim)) return(values)
    # A one-element vector needs its dimension, or rstan reads a scalar.
    array(values, dim)
  }), names)
}

sampled <- c("gengamma_relaxed_study", "mspline_spfa_mixed_entry",
             "weibull_spfa_three_arms", "mspline_spfa_three_arms")
for (id in sampled) {
  case <- cases[[id]]
  if (is.null(case)) stop("The sampling fixture is missing: ", id)
  d <- case$data
  if (grepl("three_arms", id, fixed = TRUE) &&
        length(unique(d$agd_row_weight)) < 2L) {
    stop(id, ": its arms must differ in size.")
  }
  # 150 draws only show that the sampler runs and stores what the programs
  # compute; rstan's low-ESS warnings say no more than that.
  program <- compiled(case$stem)
  fit <- suppressWarnings({
    rstan::sampling(program, data = d, chains = 1, iter = 300, warmup = 150,
                    seed = 2026, refresh = 0)
  })
  got <- rstan::extract(fit)
  gap <- 0
  n_draws <- length(got$lp__)
  for (i in seq_len(n_draws)) {
    u <- rstan::unconstrain_pars(fit, draw_pars(fit, got, i))
    want <- layout_outputs(d, u)
    missing <- setdiff(names(want)[lengths(want) > 0L], names(got))
    if (length(missing)) {
      stop(id, ": the fit stores no ", paste(missing, collapse = ", "))
    }
    for (name in names(want)[lengths(want) > 0L]) {
      x <- got[[name]]
      n <- if (is.null(dim(x))) length(x) else dim(x)[1L]
      mine <- x[i + (seq_along(want[[name]]) - 1L) * n]
      gap <- max(gap, abs(want[[name]] - mine) / pmax(1, abs(want[[name]])))
    }
  }
  stopifnot(all(is.finite(got$log_lik_ipd)), all(is.finite(got$log_lik_agd)),
            is.finite(gap), gap <= 1e-8)
  cat(sprintf("rstan sampled %s: %d draws, stored variables within %.3g of the reference\n",
              id, n_draws, gap))
}
