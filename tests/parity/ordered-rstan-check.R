#!/usr/bin/env Rscript
# The ordered program as the package compiles it, through rstan.
#
# Usage:
#   Rscript tests/parity/ordered-rstan-check.R CASES.rds CMDSTAN_VALUES.rds
#
# ordered-parity-gate.R runs on CmdStan and never loads mlumr. This script
# loads the source tree (without compiling: the objects in src/ must already
# hold the program) and evaluates the package's own compiled program on every
# fixture of CASES.rds (from build-ordered-cases.R), at the gate's points:
#
# * the log density without and with the Jacobian, and both gradients,
#   against CmdStan's values at the same points (CMDSTAN_VALUES.rds, written
#   by the gate), with atol = 1e-8 and rtol = 1e-10;
# * the log density against the model written in R, and the gradient
#   against its central differences, with the gate's tolerances (and its
#   rounding bound);
# * at two categories, the package's binary program on the same data.
#
# rstan reads data differently from CmdStan (a length-one vector is a scalar
# unless it carries a dimension, and empty arrays need their extents), so this
# is also where the fixture without patients and the fixtures with empty gap
# vectors are shown to load. It then samples one fixture per link for a few
# iterations and compares the stored quantities of every draw with the R
# reference at that draw.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript ordered-rstan-check.R CASES.rds CMDSTAN_VALUES.rds")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
pkgload::load_all(normalizePath(file.path(parity_dir, "..", "..")),
                  compile = FALSE, quiet = TRUE)
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "ordered-program-reference.R"))
cases <- readRDS(args[[1L]])
cmdstan <- readRDS(args[[2L]])
programs <- asNamespace("mlumr")$stanmodels
if (is.null(programs$mlumr_ordered)) {
  stop("The package has no compiled mlumr_ordered.")
}
close_to <- function(a, b, atol = 1e-8, rtol = 1e-10) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  length(a) == length(b) && all(is.finite(a)) && all(is.finite(b)) &&
    all(abs(a - b) <= atol + rtol * pmax(abs(a), abs(b)))
}
loaded <- function(program, d) {
  # chains = 0 loads the data and returns a fit to evaluate.
  utils::capture.output(
    fit <- suppressWarnings(rstan::sampling(program, data = d, chains = 0))
  )
  fit
}

failures <- character()
worst <- c(cmdstan = 0, reference_lp = 0, reference_grad = 0, binary = 0)
for (case in cases) {
  d <- case$data
  want <- cmdstan[[case$id]]
  if (is.null(want)) stop("No CmdStan values for ", case$id)
  fit <- loaded(programs$mlumr_ordered, d)
  pts <- ord_points(case)
  if (length(want) != length(pts)) stop("Points differ for ", case$id)
  binary <- if (d$n_cat == 2L) {
    loaded(programs$mlumr_binary, ord_binary_twin(d, 1L))
  }
  for (k in seq_along(pts)) {
    u <- pts[[k]]
    if (!identical(u, want[[k]]$u)) stop("Point ", k, " differs for ", case$id)
    lp <- rstan::log_prob(fit, u, adjust_transform = FALSE, gradient = TRUE)
    lpj <- rstan::log_prob(fit, u, adjust_transform = TRUE, gradient = TRUE)
    mine <- list(lp = as.numeric(lp), lpj = as.numeric(lpj),
                 grad = attr(lp, "gradient"), gradj = attr(lpj, "gradient"))
    for (q in names(mine)) {
      if (!close_to(mine[[q]], want[[k]][[q]])) {
        failures <- union(failures, paste(case$id, q, "against CmdStan"))
      }
      worst["cmdstan"] <- max(worst["cmdstan"],
                              abs(mine[[q]] - want[[k]][[q]]))
    }
    ref <- ord_lp(d, u)
    fd <- ord_grad(d, u)
    if (!close_to(mine$lp, ref)) {
      failures <- union(failures, paste(case$id, "log density"))
    }
    if (!close_to(mine$grad, fd, atol = 1e-7 + attr(fd, "rounding"),
                  rtol = 1e-6)) {
      failures <- union(failures, paste(case$id, "gradient"))
    }
    worst["reference_lp"] <- max(worst["reference_lp"], abs(mine$lp - ref))
    worst["reference_grad"] <- max(worst["reference_grad"],
                                   abs(mine$grad - fd))
    if (!is.null(binary)) {
      for (adjust in c(FALSE, TRUE)) {
        b <- as.numeric(rstan::log_prob(binary, u, adjust_transform = adjust))
        o <- if (adjust) mine$lpj else mine$lp
        if (!close_to(o, b)) {
          failures <- union(failures, paste(case$id, "binary program"))
        }
        worst["binary"] <- max(worst["binary"], abs(o - b))
      }
    }
  }
}
cat(sprintf(paste("%d fixtures; largest difference from CmdStan %.3g;",
                  "from the R density %.3g; gradient from its differences",
                  "%.3g; two categories from the binary program %.3g\n"),
            length(cases), worst["cmdstan"], worst["reference_lp"],
            worst["reference_grad"], worst["binary"]))
if (length(failures)) {
  stop("rstan disagrees on: ", paste(failures, collapse = "; "))
}

# One fixture per link, sampled briefly: every draw's stored quantities against
# the R reference at the draw's unconstrained point.
sampled <- c("c4_relaxed_treatment_cuts_logit", "net_slope_class_qr_probit",
             "net_hier_spfa_cloglog")
for (id in sampled) {
  case <- cases[[id]]
  if (is.null(case)) stop("The sampling fixture is missing: ", id)
  d <- case$data
  draws <- suppressWarnings(
    rstan::sampling(programs$mlumr_ordered, data = d, chains = 1, iter = 200,
                    warmup = 100, seed = 2026, refresh = 0)
  )
  got <- rstan::extract(draws)
  pars <- c("beta_tilde", "cut_gap", "mu_0", "d_trt", "tau", "z_mu")
  gap <- function(a, b) {
    a <- as.numeric(a)
    max(abs(a - as.numeric(b)) / pmax(1, abs(a)))
  }
  worst_draw <- 0
  n_draws <- dim(got$beta_tilde)[1L]
  # Draw i of an extracted array (draws first), keeping its other extents.
  pick <- function(x, i) {
    dims <- dim(x) %||% length(x)
    if (length(dims) == 1L) return(x[i])
    index <- c(list(x, i), rep(list(quote(expr = )), length(dims) - 1L),
               list(drop = FALSE))
    array(do.call(`[`, index), dims[-1L])
  }
  for (i in seq_len(n_draws)) {
    # A parameter of size zero (the hierarchical ones without hierarchical
    # intercepts) is not among the draws.
    p <- lapply(stats::setNames(pars, pars), function(n) {
      if (is.null(got[[n]])) numeric(0) else pick(got[[n]], i)
    })
    u <- rstan::unconstrain_pars(draws, p)
    want <- ord_estimands(d, u)
    for (name in c("log_mass_pop", "log_exceed_pop", "log_below_pop")) {
      worst_draw <- max(worst_draw, gap(want[[name]], pick(got[[name]], i)))
    }
    terms <- ord_terms(d, u)
    worst_draw <- max(worst_draw,
                      gap(c(terms$ipd, terms$agd),
                          c(pick(got$log_lik_ipd, i), pick(got$log_lik_agd, i))))
  }
  if (!is.finite(worst_draw) || worst_draw > 1e-8) {
    stop("Sampled draws of ", id, " differ from the reference by ", worst_draw)
  }
  cat(sprintf("rstan sampled %s: %d draws, stored quantities within %.3g of the reference\n",
              id, n_draws, worst_draw))
}
