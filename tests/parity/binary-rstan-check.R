#!/usr/bin/env Rscript
# The binary program as the package compiles it, through rstan.
#
# Usage:
#   Rscript tests/parity/binary-rstan-check.R CASES.rds
#
# binary-parity-gate.R runs on CmdStan and never loads mlumr. This script
# loads the source tree and evaluates the package's own compiled program, the
# one a default fit uses, on every fixture of CASES.rds (from
# build-binary-cases.R): the log density and its gradient at the gate's
# unconstrained points against the log density written in R, with the gate's
# tolerances. rstan reads data differently from CmdStan (a length-one vector
# is a scalar unless it carries a dimension, and empty arrays need their
# extents), so this is also where a fixture with no patients, one aggregate
# row, one slope group or no reported effect modification is shown to load.
# It then samples one three-treatment fixture for a few iterations and
# compares its estimand draws with the R reference at the same draws.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript binary-rstan-check.R CASES.rds")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
pkgload::load_all(normalizePath(file.path(parity_dir, "..", "..")), quiet = TRUE)
source(file.path(parity_dir, "binary-reference.R"))
cases <- readRDS(args[[1L]])
program <- asNamespace("mlumr")$stanmodels[["mlumr_binary"]]
if (is.null(program)) stop("The package has no compiled mlumr_binary.")

# Same allowance as the gate: Stan's derivative of std_normal_lcdf() is
# inexact, so a probit gradient is compared within a fraction of its largest
# component.
probit_slack <- 5e-5
failures <- character()
worst <- c(log_prob = 0, gradient = 0)
for (case in cases) {
  d <- case$data
  # chains = 0 loads the data and returns a fit to evaluate; rstan says so.
  utils::capture.output(
    fit <- suppressWarnings(rstan::sampling(program, data = d, chains = 0)))
  for (u in points_for(d$nB)) {
    lp <- rstan::log_prob(fit, u, adjust_transform = FALSE, gradient = TRUE)
    grad <- attr(lp, "gradient")
    ref <- ref_lp(d, u)
    gap_lp <- abs(as.numeric(lp) - ref)
    fd <- ref_grad(d, u)
    slack <- if (d$link == 2L) probit_slack * max(abs(grad)) else 0
    gap_grad <- abs(grad - fd)
    ok <- is.finite(gap_lp) && gap_lp <= 1e-8 + 1e-10 * abs(ref) &&
      all(is.finite(gap_grad)) &&
      all(gap_grad <= 1e-7 + slack + 1e-6 * pmax(abs(grad), abs(fd)))
    if (!ok) failures <- union(failures, case$id)
    worst["log_prob"] <- max(worst["log_prob"], gap_lp)
    if (d$link != 2L) worst["gradient"] <- max(worst["gradient"], gap_grad)
  }
}
cat(sprintf("%d fixtures; largest log density difference %.3g; largest gradient difference outside probit %.3g\n",
            length(cases), worst["log_prob"], worst["gradient"]))
if (length(failures)) {
  stop("rstan disagrees with the reference on: ",
       paste(failures, collapse = ", "))
}

sampled <- cases[["three_treatments_relaxed_logit"]]
if (is.null(sampled)) stop("The sampling fixture is missing.")
d <- sampled$data
# 150 draws only show that the sampler runs; rstan's low-ESS warnings say no
# more than that.
draws <- suppressWarnings(
  rstan::sampling(program, data = d, chains = 1, iter = 300, warmup = 150,
                  seed = 2026, refresh = 0))
got <- rstan::extract(draws, c("beta_tilde", "p_pop", "lor", "rd", "rr",
                               "log_lik_ipd", "log_lik_agd"))
worst_estimand <- 0
for (i in seq_len(nrow(got$beta_tilde))) {
  want <- ref_estimands(d, got$beta_tilde[i, ])
  gaps <- c(abs(want$p_pop - got$p_pop[i, , ]), abs(want$lor - got$lor[i, ]),
            abs(want$rd - got$rd[i, ]), abs(want$rr - got$rr[i, ]))
  worst_estimand <- max(worst_estimand, gaps)
}
stopifnot(all(is.finite(got$log_lik_ipd)), all(is.finite(got$log_lik_agd)),
          is.finite(worst_estimand), worst_estimand <= 1e-8)
cat(sprintf("rstan sampled the three-treatment fixture: %d draws, estimands within %.3g of the reference\n",
            nrow(got$beta_tilde), worst_estimand))
