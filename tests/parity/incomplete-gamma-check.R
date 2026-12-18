#!/usr/bin/env Rscript
# The incomplete gamma log tails and the gamma and generalized gamma
# likelihoods of survival_functions.stan against the 256-bit reference of
# build-incomplete-gamma-reference.R, in full double precision: values,
# derivatives in log k with x fixed (log tails) or with z fixed (likelihoods),
# and derivatives in log x or eta.
#
# Usage:
#   Rscript tests/parity/incomplete-gamma-check.R OUTPUT_DIR
#          [--stan-dir DIR] [--reference FILE]
#
# --stan-dir names the directory holding include/survival_functions.stan
# (default inst/stan; the frozen baseline directory reproduces the shapes
# above 500 before they had their own functions). The script compiles one
# probe program whose log density is a sum of one term per reference row,
# each with its own two parameters, so every component of its gradient is one
# row's derivative; the values come from its generated quantities. It must
# not load mlumr (cmdstanr's model methods link their own TBB).
#
# A row passes when its value and both derivatives are within a relative
# tolerance of the reference (relative to max(1, |reference|)). At shapes
# up to 500, where the series and fractions are those of mlumr 0.2.1, it is
# 1e-9. Above 500 it is 1e-13 for the generalized gamma rows, whose
# functions receive z itself. The log tails and the gamma rows receive
# log x and k, and the function forms u = log x - log k, which carries a
# rounding of about eps (|log x| + |log k|) that z = sqrt(k) u multiplies by
# sqrt(k): that is the conditioning of the inputs, not of the method, and
# their tolerance is 1e-13 plus 8 (1 + min(|z|, 8)) times that error in z;
# a derivative's absolute tolerance is sqrt(k) times that (see below). The
# log Q rows at a shape of 1e-12, whose shape derivative is inaccurate on the
# unchanged routes, as in the frozen programs, are reported as known (see
# below).
#
# The probe's log density is switched off by a data flag while CmdStan
# initializes it, because CmdStan rejects a point whose gradient is not
# finite, which the frozen include gives above 500; the model methods are
# then bound to the same data with the flag on. The results are written to
# OUTPUT_DIR/incomplete-gamma.csv, and the run fails on any row that does
# not pass.

args <- commandArgs(trailingOnly = TRUE)
at <- match(c("--stan-dir", "--reference"), args)
option <- function(i) if (is.na(i)) NULL else args[i + 1L]
# Base R has this operator only from 4.4.
`%||%` <- function(a, b) if (is.null(a)) b else a
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
root <- normalizePath(file.path(parity_dir, "..", ".."), mustWork = TRUE)
stan_dir <- normalizePath(option(at[1L]) %||% file.path(root, "inst", "stan"),
                          mustWork = TRUE)
ref_file <- option(at[2L]) %||%
  file.path(root, "tests", "testthat", "incomplete-gamma-reference.rds")
args <- args[!seq_along(args) %in% c(at[!is.na(at)], at[!is.na(at)] + 1L)]
if (length(args) != 1L) {
  stop("Usage: Rscript incomplete-gamma-check.R OUTPUT_DIR [--stan-dir DIR] ",
       "[--reference FILE]")
}
out <- args[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
source(file.path(parity_dir, "reuse-cmdstan.R"))
ref <- readRDS(ref_file)

probe <- "
functions {
#include include/priors_functions.stan
#include include/survival_functions.stan
  // One likelihood row: the gamma takes k as its shape (aux), the generalized
  // gamma sigma as aux and k as its second shape.
  real probe_row(int dist, int hazard, int status, real k, real t,
                 real t_lower, real t_entry, real eta, real sigma) {
    real aux = dist == 8 ? k : sigma;
    if (hazard) return log_haz_full(dist, t, eta, aux, k);
    return surv_ll_status(dist, t, t_lower, t_entry, status, eta, aux, k);
  }
}
data {
  int<lower=0> n_tail;
  vector<lower=0>[n_tail] tail_k;
  vector[n_tail] tail_log_x;
  int<lower=0> n_row;
  array[n_row] int<lower=8, upper=9> dist;
  array[n_row] int<lower=0, upper=1> hazard;
  array[n_row] int<lower=0, upper=3> status;
  vector<lower=0>[n_row] row_k;
  vector<lower=0>[n_row] t;
  vector<lower=0>[n_row] t_lower;
  vector<lower=0>[n_row] t_entry;
  vector[n_row] eta;
  vector<lower=0>[n_row] sigma;
  int<lower=0, upper=1> active;
}
parameters {
  vector[n_tail] a_p;
  vector[n_tail] b_p;
  vector[n_tail] a_q;
  vector[n_tail] b_q;
  vector[n_row] a_r;
  vector[n_row] b_r;
}
model {
  if (active) {
    for (i in 1:n_tail) {
      target += log_gamma_cdf_from_log_x(tail_k[i] * exp(a_p[i]),
                                         tail_log_x[i] + b_p[i]);
      target += log_gamma_surv_from_log_x(tail_k[i] * exp(a_q[i]),
                                          tail_log_x[i] + b_q[i]);
    }
    for (j in 1:n_row)
      target += probe_row(dist[j], hazard[j], status[j], row_k[j] * exp(a_r[j]),
                          t[j], t_lower[j], t_entry[j], eta[j] + b_r[j],
                          sigma[j]);
  }
}
generated quantities {
  vector[n_tail] log_p = rep_vector(not_a_number(), n_tail);
  vector[n_tail] log_q = rep_vector(not_a_number(), n_tail);
  vector[n_row] value = rep_vector(not_a_number(), n_row);
  if (active) {
    for (i in 1:n_tail) {
      log_p[i] = log_gamma_cdf_from_log_x(tail_k[i] * exp(a_p[i]),
                                          tail_log_x[i] + b_p[i]);
      log_q[i] = log_gamma_surv_from_log_x(tail_k[i] * exp(a_q[i]),
                                           tail_log_x[i] + b_q[i]);
    }
    for (j in 1:n_row)
      value[j] = probe_row(dist[j], hazard[j], status[j], row_k[j] * exp(a_r[j]),
                           t[j], t_lower[j], t_entry[j], eta[j] + b_r[j],
                           sigma[j]);
  }
}
"
build <- file.path(out, "probe")
dir.create(build, showWarnings = FALSE)
stan_file <- file.path(build, "incomplete_gamma_probe.stan")
if (!file.exists(stan_file) || !identical(readLines(stan_file), strsplit(probe, "\n")[[1L]])) {
  writeLines(strsplit(probe, "\n")[[1L]], stan_file)
}
mod <- compile_model(stan_file, stan_dir, file.path(build, basename(stan_dir)))

tl <- ref$tails
lk <- ref$likelihoods
sd <- list(n_tail = nrow(tl), tail_k = tl$k, tail_log_x = tl$log_x,
           n_row = nrow(lk), dist = lk$dist, hazard = as.integer(lk$kind == "hazard"),
           status = lk$status, row_k = lk$k, t = lk$t, t_lower = lk$t_lower,
           t_entry = lk$t_entry, eta = lk$eta, sigma = lk$sigma, active = 0L)
fit <- skeleton(mod, sd)
data_file <- file.path(build, "active.json")
cmdstanr::write_stan_json(utils::modifyList(sd, list(active = 1L)), data_file)
# Rebind the fit's model methods to the other data, through cmdstanr 1.0.0's
# `data` argument; the methods themselves are not compiled again.
fit$init_model_methods(data = data_file, seed = 2026, quiet = TRUE)
n_t <- nrow(tl)
n_r <- nrow(lk)
u <- numeric(4L * n_t + 2L * n_r)
g <- fit$grad_log_prob(u, jacobian = FALSE)
v <- fit$constrain_variables(u, generated_quantities = TRUE)
block <- function(i, n, offset) g[offset + (i - 1L) * n + seq_len(n)]

err <- function(x, y) abs(x - y) / pmax(1, abs(y))
res <- rbind(
  data.frame(what = "log P", k = tl$k, at = tl$log_x,
             value = err(v$log_p, tl$log_p),
             d_shape = err(block(1L, n_t, 0L), tl$dlog_p_dlog_k),
             d_other = err(block(2L, n_t, 0L), tl$dlog_p_dlog_x),
             size_shape = abs(tl$dlog_p_dlog_k), size_other = abs(tl$dlog_p_dlog_x)),
  data.frame(what = "log Q", k = tl$k, at = tl$log_x,
             value = err(v$log_q, tl$log_q),
             d_shape = err(block(3L, n_t, 0L), tl$dlog_q_dlog_k),
             d_other = err(block(4L, n_t, 0L), tl$dlog_q_dlog_x),
             size_shape = abs(tl$dlog_q_dlog_k), size_other = abs(tl$dlog_q_dlog_x)),
  data.frame(what = ifelse(lk$kind == "hazard", paste0("hazard ", lk$dist),
                           paste0("status ", lk$status,
                                  ifelse(lk$t_entry > 0, " entry", ""),
                                  " ", lk$dist)),
             k = lk$k, at = lk$w,
             value = err(v$value, lk$value),
             d_shape = err(block(1L, n_r, 4L * n_t), lk$dvalue_dlog_k),
             d_other = err(block(2L, n_r, 4L * n_t), lk$dvalue_deta),
             size_shape = abs(lk$dvalue_dlog_k), size_other = abs(lk$dvalue_deta))
)
# Error in z from forming u = log x - log k, for the rows given log x. Both
# derivatives move by sqrt(k) per unit of z (z = sqrt(k) u, and at fixed x,
# dz / d log k = z / 2 - sqrt(k)), so their absolute tolerance is sqrt(k)
# times the value's; relative to the reference that is no tighter than the
# value's. Where a derivative is O(1) by cancellation, as the gamma density's
# at x = k is, that is what rounding the inputs leaves of it.
eps <- .Machine$double.eps
log_x_fed <- c(rep(TRUE, 2L * n_t), lk$dist == 8)
log_x <- c(tl$log_x, tl$log_x, log(lk$k * abs(lk$w)))
z <- sqrt(res$k) * (log_x - log(res$k))
dz <- sqrt(res$k) * eps * (abs(log_x) + abs(log(res$k)) + 1)
res$tolerance <- ifelse(res$k <= 500, 1e-9,
                        ifelse(log_x_fed, 1e-13 + 8 * dz * (1 + pmin(abs(z), 8)),
                               1e-13))
derivative_tolerance <- function(size) {
  ifelse(res$k > 500 & log_x_fed,
         res$tolerance * pmax(1, sqrt(res$k) / pmax(1, size)), res$tolerance)
}
res$tolerance_shape <- derivative_tolerance(res$size_shape)
res$tolerance_other <- derivative_tolerance(res$size_other)
res$worst <- pmax(res$value / res$tolerance, res$d_shape / res$tolerance_shape,
                  res$d_other / res$tolerance_other)
res$pass <- !is.na(res$worst) & res$worst <= 1
# Known, and the same in the frozen programs: at a shape of 1e-12 the shape
# derivative of log Q on the routes below 500 is off by up to 1e-2 relative,
# and at log x = -800 the value by 3e-9. These rows are reported, not failed;
# the x derivative must still pass, and the list must still be needed.
res$known <- res$what == "log Q" & res$k < 1e-6
known_ok <- res$known & !res$pass & res$d_other <= res$tolerance_other
if (!any(known_ok)) stop("No known row fails any more: remove the known rows.")
res$pass[known_ok] <- TRUE
write.csv(res, file.path(out, "incomplete-gamma.csv"), row.names = FALSE)

above <- res$k > 500
summary_line <- function(rows, label) {
  r <- res[rows, ]
  cat(sprintf("%-28s %4d rows, %3d not finite, largest error: value %.2g, shape %.2g, other %.2g\n",
              label, nrow(r), sum(is.na(r$worst)), max(r$value, na.rm = TRUE),
              max(r$d_shape, na.rm = TRUE), max(r$d_other, na.rm = TRUE)))
}
cat(sprintf("Stan include: %s\n", stan_dir))
summary_line(!above & res$what %in% c("log P", "log Q"), "log tails, shape <= 500")
summary_line(above & res$what %in% c("log P", "log Q"), "log tails, shape > 500")
summary_line(!above & !res$what %in% c("log P", "log Q"), "likelihoods, shape <= 500")
summary_line(above & !res$what %in% c("log P", "log Q"), "likelihoods, shape > 500")
bad <- res[!res$pass, ]
cat(sprintf("%d of %d rows pass (%d known errors at k = 1e-12, largest shape derivative %.2g)\n",
            sum(res$pass), nrow(res), sum(known_ok),
            max(c(0, res$d_shape[known_ok]))))
if (nrow(bad)) {
  print(utils::head(bad[order(-bad$k), ], 20L), digits = 3)
  quit(status = 1L)
}
