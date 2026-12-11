#!/usr/bin/env Rscript
# The binary, normal and count programs as the package compiles them, through
# rstan.
#
# Usage:
#   Rscript tests/parity/layout-rstan-check.R CASES.rds
#
# layout-parity-gate.R runs on CmdStan and never loads mlumr. This script
# loads the source tree and evaluates the package's own compiled programs, the
# ones a default fit uses, on every fixture of CASES.rds (from
# build-layout-cases.R): the log density and its gradient at the gate's
# unconstrained points against the log density written in R, with the gate's
# tolerances. rstan reads data differently from CmdStan (a length-one vector
# is a scalar unless it carries a dimension, and empty arrays need their
# extents), so this is also where a fixture with no patients, one aggregate
# row, one slope group or no reported effect modification is shown to load.
# It then samples a three-treatment fixture and a hierarchical fixture under
# QR of each family for a few iterations and compares their estimand draws
# with the R reference at the same draws.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript layout-rstan-check.R CASES.rds")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
pkgload::load_all(normalizePath(file.path(parity_dir, "..", "..")), quiet = TRUE)
source(file.path(parity_dir, "count-row-reference.R"))
source(file.path(parity_dir, "layout-reference.R"))
cases <- readRDS(args[[1L]])
compiled <- function(fam) {
  program <- asNamespace("mlumr")$stanmodels[[fam$program]]
  if (is.null(program)) stop("The package has no compiled ", fam$program, ".")
  program
}

# Same allowance as the gate: Stan's derivative of std_normal_lcdf() is
# inexact, so a probit gradient is compared within a fraction of its largest
# component.
probit_slack <- 5e-5
failures <- character()
for (f in names(families)) {
  fam <- families[[f]]
  mine <- Filter(function(c) c$family == f, cases)
  worst <- c(log_prob = 0, gradient = 0)
  for (case in mine) {
    d <- case$data
    probit <- sub("_strata$", "", f) %in% c("binomial", "binomial2") &&
      d$link == 2L
    # chains = 0 loads the data and returns a fit to evaluate; rstan says so.
    utils::capture.output(
      fit <- suppressWarnings(rstan::sampling(compiled(fam), data = d,
                                              chains = 0)))
    for (u in points_for(n_unconstrained(fam, d))) {
      lp <- rstan::log_prob(fit, u, adjust_transform = FALSE, gradient = TRUE)
      grad <- attr(lp, "gradient")
      ref <- ref_lp(fam, d, u)
      gap_lp <- abs(as.numeric(lp) - ref)
      fd <- ref_grad(fam, d, u)
      slack <- if (probit) probit_slack * max(abs(grad)) else 0
      gap_grad <- abs(grad - fd)
      ok <- is.finite(gap_lp) && gap_lp <= 1e-8 + 1e-10 * abs(ref) &&
        all(is.finite(gap_grad)) &&
        all(gap_grad <= 1e-7 + slack + 1e-6 * pmax(abs(grad), abs(fd)))
      if (!ok) failures <- union(failures, case$id)
      worst["log_prob"] <- max(worst["log_prob"], gap_lp)
      if (!probit) worst["gradient"] <- max(worst["gradient"], gap_grad)
    }
  }
  cat(sprintf(paste("%-11s %d fixtures; largest log density difference %.3g;",
                    "largest gradient difference outside probit %.3g\n"),
              f, length(mine), worst["log_prob"], worst["gradient"]))
}
if (length(failures)) {
  stop("rstan disagrees with the reference on: ",
       paste(failures, collapse = ", "))
}

# A three-treatment fixture and a hierarchical one with QR, in every family.
link_of <- c(binomial = "logit", normal = "identity", poisson = "log",
             negbinomial = "log")
sampled <- unlist(lapply(names(link_of), function(f) {
  stats::setNames(paste0(f, c("_three_treatments_relaxed_",
                              "_net_hier_partial_relax_qr_"), link_of[[f]]),
                  c(f, f))
}))
for (k in seq_along(sampled)) {
  f <- names(sampled)[k]
  fam <- families[[f]]
  case <- cases[[sampled[[k]]]]
  if (is.null(case)) stop("The sampling fixture is missing: ", sampled[[k]])
  d <- case$data
  # 150 draws only show that the sampler runs; rstan's low-ESS warnings say no
  # more than that.
  draws <- suppressWarnings(
    rstan::sampling(compiled(fam), data = d, chains = 1, iter = 300,
                    warmup = 150, seed = 2026, refresh = 0))
  got <- rstan::extract(draws)
  # Unconstrained parameters of a draw: `beta_tilde`, then the logarithm of
  # the family's other parameter (the residual SD, or the negative binomial
  # dispersion) where it has one, then with hierarchical intercepts mu_0,
  # d_trt, log(tau) and z_mu.
  point <- function(i) {
    row <- function(name) {
      x <- got[[name]]
      if (is.null(x)) return(numeric(0))
      if (is.matrix(x)) x[i, ] else x[i]
    }
    c(row("beta_tilde"), if (fam$n_aux) log(got[[fam$aux_name]][i]),
      if (d$hierarchical == 1L) {
        c(row("mu_0"), row("d_trt"), log(row("tau")), row("z_mu"))
      })
  }
  # Relative to the size of the estimand where that is above 1: a rate of a
  # treatment only an aggregate row informs can be large in a short chain.
  gap <- function(want, mine) max(abs(want - mine) / pmax(1, abs(want)))
  worst_estimand <- 0
  n_draws <- nrow(got$beta_tilde)
  for (i in seq_len(n_draws)) {
    want <- ref_estimands(fam, d, point(i))
    for (name in setdiff(names(want), "delta_beta")) {
      mine <- array(got[[name]], dim(got[[name]]))
      mine <- if (length(dim(mine)) == 3L) mine[i, , ] else mine[i, ]
      worst_estimand <- max(worst_estimand, gap(want[[name]], mine))
    }
    # One vector per slope contrast.
    for (e in seq_along(want$delta_beta)) {
      mine <- array(got$delta_beta, dim(got$delta_beta))[i, e, ]
      worst_estimand <- max(worst_estimand, gap(want$delta_beta[[e]], mine))
    }
  }
  stopifnot(all(is.finite(got$log_lik_ipd)), all(is.finite(got$log_lik_agd)),
            is.finite(worst_estimand), worst_estimand <= 1e-8)
  cat(sprintf("%-11s rstan sampled %s: %d draws, estimands within %.3g of the reference\n",
              f, case$id, n_draws, worst_estimand))
}
