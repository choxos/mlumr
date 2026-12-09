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
#   equal. At a point that puts a gamma shape or a generalized gamma second
#   shape above 500, where the include has evaluated the incomplete gamma
#   with functions of its own since the frozen copy, the gradients are not
#   compared between the programs: the candidate's is judged against finite
#   differences of its own log density instead (see above_cap()), and such a
#   point must be within their bound.
# * finite difference: the frozen program's gradient, without the Jacobian,
#   against central differences of the reference log density. Coordinate j
#   takes the step 1e-4 * max(1, |u_j|), halved five times, and Richardson
#   extrapolation from the first four steps and from all six. A coordinate
#   passes when |g - d6| <= 1e-7 + 1e-6 * max(|g|, |d6|) + 2 * |d6 - d4|
#   + 64 * eps * max(1, |f|) / h_j, f the log density; the last two terms
#   keep the truncation and rounding error of the differences from being
#   read as an error of the program. A coordinate where d6 and d4 differ by
#   more than the first two terms is retried from base steps 1e-5 and 1e-6,
#   and the first at which they agree is used instead, so that it is judged
#   without the widening; the summary counts the coordinates that needed a
#   retry and those that settled. Points whose
#   log density exceeds `fd_bound` in size are left out and counted.
#   Distributions in `gradient_slack` are allowed a further share of their
#   largest component.
# * flexsurv: for the parametric distributions, the reference's kernels (log
#   density, log survival, log CDF, and log hazard plus log survival against
#   the log density) at every row's time and integration point, and its row
#   log likelihood under each censoring status and entry, against the same
#   quantities built from flexsurv's d and p functions on the log scale.
#   Values flexsurv cannot represent (nonfinite, or a gamma or generalized
#   gamma whose incomplete gamma argument is below the smallest normal
#   double) are skipped and counted.
#
# Acceptance is componentwise, |x - y| <= 1e-8 + 1e-10 * max(|x|, |y|),
# except for the finite differences. A missing input, a nonfinite value or a
# mismatch fails the run; nothing is skipped but the flexsurv values above.
# A nonfinite value passes only where `nonfinite_allowed` names its case,
# point and quantity, and between programs it must be identical there; an
# entry that passes no nonfinite value fails the run. The largest absolute and
# relative difference of every comparison (the latter relative to
# max(1, |x|, |y|)) is written to OUTPUT_DIR/parity.csv. The frozen directory
# is checked against its MANIFEST.txt first, so an edit to the baseline fails
# the run instead of moving the target.
#
# --mutations also compiles deliberately wrong copies of the frozen programs
# or of their survival includes, puts each in the frozen program's seat and
# requires the comparison it targets to fail against the reference and
# against the inst/stan program. A mutant that throws on a case counts as
# rejected there; one whose targeted comparison fails on finite values counts
# as rejected by value. Each mutation names the rows of the coverage table it
# serves, and every row of `coverage_rows` must hold a mutation rejected by
# value; the table is written to OUTPUT_DIR/coverage.csv.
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
                        "coverage.csv", "sessionInfo.txt")))
for (pkg in c("cmdstanr", "flexsurv")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop(pkg, " is required.")
}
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

# The nonfinite values the gate accepts, each for one case, point and
# quantity, with the reason. Between programs the value must also be
# identical. None at present: the generalized gamma gradients that were NaN
# above a second shape of 500 in the frozen programs are no longer compared
# with them (see above_cap()).
nonfinite_allowed <- data.frame(case = character(0), point = character(0),
                                quantity = character(0), reason = character(0),
                                stringsAsFactors = FALSE)
state <- new.env()
nonfinite_ok <- function(case, point, quantity) {
  any(nonfinite_allowed$case == case & nonfinite_allowed$point == point &
        nonfinite_allowed$quantity == quantity)
}

near <- function(a, b, atol = 1e-8, rtol = 1e-10, allow_nonfinite = FALSE) {
  bad <- function(reason) {
    list(pass = FALSE, reason = reason, n = length(a), max_abs = NA_real_,
         max_rel = NA_real_, exact = FALSE)
  }
  if (is.null(a) || is.null(b)) return(bad("missing"))
  a <- as.numeric(a)
  b <- as.numeric(b)
  if (length(a) != length(b)) return(bad("length"))
  if (!all(is.finite(a)) || !all(is.finite(b))) {
    if (allow_nonfinite && identical(a, b)) {
      return(list(pass = TRUE, reason = "allowed nonfinite", n = length(a),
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
state$records <- list()
state$mutations <- list()
state$unsettled <- 0L
state$settled <- c()
state$above_cap <- 0L
state$fd_share <- c()
state$flexsurv_skipped <- 0L
state$flexsurv_compared <- 0L
record <- function(case, side, quantity, variable, point, jacobian, res) {
  row <- data.frame(case = case, side = side, quantity = quantity,
                    variable = variable, point = point, jacobian = jacobian,
                    n = res$n, max_abs_err = res$max_abs,
                    max_rel_err = res$max_rel, exact = res$exact,
                    pass = res$pass, reason = res$reason,
                    stringsAsFactors = FALSE)
  state$records[[length(state$records) + 1L]] <- row
  stats::setNames(res$pass, paste(side, quantity))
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

# ---- finite differences ------------------------------------------------------

# Further gradient error allowed per distribution, as a share of the largest
# gradient component, with the reason. Stan's std_normal_lcdf() carries a
# relative derivative error of 3e-6 to 3.5e-5, which the lognormal survival
# inherits (noted with mlumr 0.2.1); the layout gate allows the probit link,
# which uses the same function, the same 5e-5.
gradient_slack <- c(lognormal = 5e-5)

# Central differences resolve a gradient only where the log density is not
# much larger than its changes: points beyond this size (the extremes group's)
# are left out and counted.
fd_bound <- 1e6

# The smaller base steps an unsettled coordinate is retried from, in order.
retry_steps <- c(1e-5, 1e-6)

# Richardson extrapolation of central differences of `f` in coordinate j,
# from the first four of six halving steps and from all six, starting from
# the step `base * max(1, |u_j|)`.
richardson <- function(f, u, j, base = 1e-4) {
  h <- base * max(1, abs(u[[j]]))
  diffs <- vapply(0:5, function(m) {
    up <- replace(u, j, u[[j]] + h / 2^m)
    down <- replace(u, j, u[[j]] - h / 2^m)
    (f(up) - f(down)) / (up[[j]] - down[[j]])
  }, numeric(1))
  extrapolate <- function(a) {
    for (m in seq_len(length(a) - 1L)) {
      a <- (4^m * a[-1L] - a[-length(a)]) / (4^m - 1)
    }
    a
  }
  c(extrapolate(diffs[1:4]), extrapolate(diffs))
}

against_differences <- function(case, u, g, allow,
                                f = function(x) survival_lp(case$data, x)) {
  fd <- vapply(seq_along(u), function(j) richardson(f, u, j), numeric(2))
  # Rounding in the log density, divided by the smallest step and carried
  # through the extrapolation.
  h <- 1e-4 * pmax(1, abs(u))
  f_u <- f(u)
  d4 <- fd[1L, ]
  d6 <- fd[2L, ]
  if (!all(is.finite(fd))) return(near(g, NA_real_))
  if (!all(is.finite(g))) {
    res <- near(g, d6)
    if (allow) res[c("pass", "reason")] <- list(TRUE, "allowed nonfinite")
    return(res)
  }
  size <- pmax(abs(g), abs(d6))
  tol <- 1e-7 + 1e-6 * size
  # A coordinate whose two extrapolations disagree is retried from smaller
  # base steps, and the first step at which they agree replaces the
  # differences there, so the coordinate is judged sharply rather than with
  # a tolerance widened by the disagreement. One that settles at no step
  # keeps the widened tolerance and is counted.
  unsettled <- which(abs(d6 - d4) > tol)
  state$unsettled <- state$unsettled + length(unsettled)
  for (j in unsettled) {
    for (base in retry_steps) {
      r <- richardson(f, u, j, base)
      agree <- 1e-7 + 1e-6 * max(abs(g[[j]]), abs(r[[2L]]))
      if (all(is.finite(r)) && abs(r[[2L]] - r[[1L]]) <= agree) {
        d4[[j]] <- r[[1L]]
        d6[[j]] <- r[[2L]]
        h[[j]] <- base * max(1, abs(u[[j]]))
        state$settled[case$distribution] <-
          sum(state$settled[case$distribution], 1, na.rm = TRUE)
        break
      }
    }
  }
  rounding <- 64 * .Machine$double.eps * max(1, abs(f_u)) / h
  size <- pmax(abs(g), abs(d6))
  tol <- 1e-7 + 1e-6 * size
  slack <- gradient_slack[case$distribution]
  if (!is.na(slack)) tol <- tol + slack * max(size)
  tol <- tol + rounding
  gap <- abs(g - d6)
  # The largest error as a share of the largest component, by distribution.
  share <- max(gap) / max(1, size)
  state$fd_share[case$distribution] <- max(state$fd_share[case$distribution],
                                           share, na.rm = TRUE)
  list(pass = all(gap <= tol + 2 * abs(d6 - d4)), reason = "", n = length(g),
       max_abs = max(gap), max_rel = max(gap / pmax(1, size)), exact = FALSE)
}

# ---- flexsurv ----------------------------------------------------------------

# Each parametric distribution as flexsurv names it, with its arguments.
flexsurv_of <- list()
flexsurv_of[[1L]] <- function(e, a, b) list("exp", list(rate = exp(e)))
flexsurv_of[[2L]] <- function(e, a, b) {
  list("weibullPH", list(shape = a, scale = exp(e)))
}
flexsurv_of[[3L]] <- function(e, a, b) {
  list("gompertz", list(shape = a, rate = exp(e)))
}
flexsurv_of[[4L]] <- function(e, a, b) list("exp", list(rate = exp(-e)))
flexsurv_of[[5L]] <- function(e, a, b) {
  list("weibull", list(shape = a, scale = exp(e)))
}
flexsurv_of[[6L]] <- function(e, a, b) {
  list("lnorm", list(meanlog = e, sdlog = a))
}
flexsurv_of[[7L]] <- function(e, a, b) {
  list("llogis", list(shape = a, scale = exp(e)))
}
flexsurv_of[[8L]] <- function(e, a, b) {
  list("gamma", list(shape = a, rate = exp(-e)))
}
flexsurv_of[[9L]] <- function(e, a, b) {
  list("gengamma", list(mu = e, sigma = a, Q = 1 / sqrt(b)))
}
flexsurv_kernels <- function(dist, t, eta, aux, aux2) {
  spec <- flexsurv_of[[dist]](eta, aux, aux2)
  call <- function(prefix, ...) {
    base <- spec[[1L]] %in% c("exp", "lnorm", "weibull", "gamma")
    f <- getExportedValue(if (base) "stats" else "flexsurv",
                          paste0(prefix, spec[[1L]]))
    suppressWarnings(do.call(f, c(list(t), spec[[2L]], list(...))))
  }
  out <- list(log_density = call("d", log = TRUE),
              log_surv = ifelse(t == 0, 0, call("p", lower.tail = FALSE,
                                                log.p = TRUE)),
              log_cdf = ifelse(t == 0, -Inf, call("p", log.p = TRUE)))
  # flexsurv forms the incomplete gamma argument on the natural scale, where
  # it underflows: below the smallest normal double its survival is exactly
  # one and its CDF loses digits.
  if (dist >= 8L) {
    log_x <- if (dist == 8L) {
      log(t) - eta
    } else {
      log(aux2) + (log(t) - eta) / (aux * sqrt(aux2))
    }
    out <- lapply(out, function(v) {
      replace(v, t > 0 & log_x < log(.Machine$double.xmin), NA_real_)
    })
  }
  out
}

# The reference's kernels and row log likelihoods at every row of a
# parametric case, at each point, against flexsurv.
against_flexsurv <- function(case) {
  d <- survival_layout(case$data)
  if (is_mspline(d)) return(logical(0))
  passed <- logical(0)
  for (k in names(case$points)) {
    parts <- split_survival(d, case$points[[k]])
    rows <- unlist(survival_rows(d, coefficients_of(d, parts)),
                   recursive = FALSE)
    field <- function(row, name) d[[paste0(row$src, "_", name)]][row$i]
    n <- vapply(rows, function(row) length(row$eta), 1L)
    long <- function(name) rep(vapply(rows, field, 1, name = name), n)
    time <- long("time")
    start <- long("start_time")
    delay <- long("delay_time")
    status <- long("status")
    g <- rep(vapply(rows, function(row) row$g, 1L), n)
    eta <- unlist(lapply(rows, function(row) row$eta))
    aux <- if (nonexp(d)) parts$aux[g] else rep(1, length(g))
    aux2 <- if (is_gengamma(d)) parts$aux2[g] else rep(1, length(g))
    at <- function(t) flexsurv_kernels(d$dist, t, eta, aux, aux2)
    o_time <- at(time)
    o_start <- at(start)
    o_delay <- at(delay)
    interval <- function(lower, o_lower) {
      ifelse(lower == 0, o_time$log_cdf,
             ifelse(o_time$log_cdf < -log(2),
                    log_diff_exp(o_time$log_cdf, o_lower$log_cdf),
                    log_diff_exp(o_lower$log_surv, o_time$log_surv)))
    }
    oracle_row <- o_time$log_surv
    oracle_row[status == 1] <- o_time$log_density[status == 1]
    left <- interval(delay, o_delay)
    oracle_row[status == 2] <- left[status == 2]
    inside <- interval(start, o_start)
    oracle_row[status == 3] <- inside[status == 3]
    oracle_row <- oracle_row - o_delay$log_surv
    # A bound flexsurv cannot represent leaves the row out, used or not.
    oracle_row[is.na(o_start$log_surv) | is.na(o_delay$log_surv)] <- NA_real_
    # The reference's kernels take one time and a vector of predictors.
    by_row <- function(f) {
      unlist(lapply(rows, function(row) {
        f(d$dist, field(row, "time"), row$eta, parts$aux[row$g],
          parts$aux2[row$g])
      }))
    }
    # The log hazard is checked as log h + log S against log f: flexsurv's
    # own hazards divide on the natural scale and lose digits in the tails,
    # and log f - log S cancels where both are large.
    row_ll <- function(row) {
      parametric_ll(d$dist, field(row, "time"), field(row, "start_time"),
                    field(row, "delay_time"), field(row, "status"), row$eta,
                    parts$aux[row$g], parts$aux2[row$g])
    }
    mine <- list(log_density = by_row(.r_log_density),
                 log_surv = by_row(.r_log_surv),
                 log_cdf = by_row(log_cdf),
                 log_haz = by_row(.r_log_haz) + o_time$log_surv,
                 row_log_lik = unlist(lapply(rows, row_ll)))
    theirs <- c(o_time, list(log_haz = o_time$log_density,
                             row_log_lik = oracle_row))
    for (q in names(mine)) {
      keep <- is.finite(theirs[[q]])
      state$flexsurv_skipped <- state$flexsurv_skipped + sum(!keep)
      state$flexsurv_compared <- state$flexsurv_compared + sum(keep)
      passed <- c(passed, record(case$id, "flexsurv", q, "", k, NA,
                                 near(mine[[q]][keep], theirs[[q]][keep])))
    }
  }
  passed
}

# Whether point u puts a gamma shape or a generalized gamma second shape
# above 500. Since the frozen copy, the include evaluates the incomplete gamma
# there with functions of its own, whose values agree with the frozen
# programs' to rounding but whose gradient is no longer theirs: the frozen
# gradient is NaN in the central region, or does not converge. At such a
# point the candidate's gradient is judged against finite differences of the
# candidate's own log density, not of the reference: the reference reaches
# R's pgamma() through x, whose rounding the shape derivative multiplies by
# k, so its differences drift from 1e-6 at a shape of 1e3 to 4e-4 at 1e5.
# The candidate's log density is compared with the reference's within the
# usual tolerance at the same point, and its kernels with 256-bit references
# by incomplete-gamma-check.R. The frozen gradient is not judged there.
above_cap <- function(case, u) {
  if (!case$distribution %in% c("gamma", "gengamma")) return(FALSE)
  parts <- split_survival(survival_layout(case$data), u)
  shape <- if (case$distribution == "gamma") parts$aux else parts$aux2
  any(shape > 500)
}

# Returns a named logical vector: did each comparison pass at every point?
compare <- function(case, seat = NULL) {
  d <- case$data
  old <- skeleton(seat %||% frozen(case$stem), d)
  new <- skeleton(candidate(case$stem), d)
  passed <- logical(0)
  for (k in names(case$points)) {
    u <- case$points[[k]]
    allow <- nonfinite_ok(case$id, k, "gradient")
    above <- above_cap(case, u)
    if (above && is.null(seat)) state$above_cap <- state$above_cap + 1L
    for (jac in c(FALSE, TRUE)) {
      lp_old <- old$log_prob(u, jacobian = jac)
      lp_new <- new$log_prob(u, jacobian = jac)
      # Above the cap the frozen gradient is NaN or throws (Stan's incomplete
      # gamma gradient does not converge), and it is not judged.
      grad_old <- if (above) NULL else old$grad_log_prob(u, jacobian = jac)
      grad_new <- new$grad_log_prob(u, jacobian = jac)
      passed <- c(passed,
                  record(case$id, "reference", "log_prob", "", k, jac,
                         near(survival_lp(d, u, jac), lp_old)),
                  record(case$id, "candidate", "log_prob", "", k, jac,
                         near(lp_old, lp_new)))
      if (!above) {
        passed <- c(passed,
                    record(case$id, "candidate", "gradient", "", k, jac,
                           near(grad_old, grad_new, allow_nonfinite = allow)))
      }
      if (!jac && is.null(seat)) {
        if (above && abs(lp_new) > fd_bound) {
          # A candidate gradient above the cap must be judged somewhere.
          passed <- c(passed, record(case$id, "finite_difference", "gradient",
                                     "inst/stan", k, FALSE,
                                     near(NULL, NULL)))
        } else if (abs(lp_old) <= fd_bound) {
          judged <- if (above) grad_new else grad_old
          own <- if (above) function(x) new$log_prob(x, jacobian = FALSE)
          passed <- c(passed, record(case$id, "finite_difference", "gradient",
                                     if (above) "inst/stan" else "", k, FALSE,
                                     if (above) {
                                       against_differences(case, u, judged,
                                                           allow, own)
                                     } else {
                                       against_differences(case, u, judged,
                                                           allow)
                                     }))
        }
      }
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
                         near(v_old[[name]], v_new[[name]])))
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
  ok <- c(compare(case), against_flexsurv(case))
  ok <- vapply(split(ok, names(ok)), all, logical(1))
  verdict <- "pass"
  if (!all(ok)) verdict <- paste("FAIL:", paste(names(ok)[!ok], collapse = ", "))
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("%-46s %s (%.0f s)\n", case$id, verdict, seconds))
}

# ---- mutation controls -------------------------------------------------------

# A copy of a frozen program with one line changed, of the program itself or,
# with `file`, of one of its includes (the frozen include directory is copied
# next to the mutant and only that file edited). The line must be the only
# one holding `pattern`, unless `occurrence` picks one of several (the model
# block comes before the generated quantities).
mutant <- function(stem, name, pattern, replacement, occurrence = NULL,
                   file = NULL) {
  dir <- file.path(exe_dir, "mutants", stem, name)
  dir.create(file.path(dir, "include"), recursive = TRUE, showWarnings = FALSE)
  program <- file.path(dir, paste0(stem, ".stan"))
  texts <- list()
  for (f in list.files(file.path(frozen_dir, "include"))) {
    texts[[file.path("include", f)]] <- readLines(file.path(frozen_dir, "include", f))
  }
  texts[[basename(program)]] <- readLines(file.path(frozen_dir, basename(program)))
  edited <- file %||% basename(program)
  source_text <- texts[[edited]]
  hit <- grep(pattern, source_text, fixed = TRUE)
  if (is.null(occurrence) && length(hit) != 1L) {
    stop("Mutation ", name, " of ", edited, " must match one line.")
  }
  hit <- hit[occurrence %||% 1L]
  if (is.na(hit)) stop("Mutation ", name, " of ", edited, " matched nothing.")
  source_text[hit] <- sub(pattern, replacement, source_text[hit], fixed = TRUE)
  texts[[edited]] <- source_text
  # Rewritten only when they change, so that a compiled mutant is reused.
  for (f in names(texts)) {
    path <- file.path(dir, f)
    if (!file.exists(path) || !identical(readLines(path), texts[[f]])) {
      writeLines(texts[[f]], path)
    }
  }
  model(program, dir, dir)
}

# The rows of the coverage table. Every one must hold a mutation rejected by
# value; each program's row is filled by the mutations of that program.
coverage_rows <- c(
  "kernel: exponential PH", "kernel: Weibull PH", "kernel: Gompertz",
  "kernel: exponential AFT", "kernel: Weibull AFT", "kernel: lognormal",
  "kernel: log-logistic", "kernel: gamma", "kernel: generalized gamma",
  "kernel: M-spline",
  "status: right censored", "status: event", "status: left censored",
  "status: interval censored",
  "status (M-spline): right censored", "status (M-spline): event",
  "status (M-spline): left censored", "status (M-spline): interval censored",
  "delayed entry: individual data", "delayed entry: aggregate data",
  "delayed entry (M-spline): individual data",
  "delayed entry (M-spline): aggregate data",
  "shape: shared by the studies", "shape: one per study",
  "shape: second shape (generalized gamma)",
  "shape: spline random walk", "shape: spline one per study",
  "program: mlumr_survival_spfa", "program: mlumr_survival_relaxed",
  "program: mlumr_survival_mspline_spfa",
  "program: mlumr_survival_mspline_relaxed"
)

# `reject` names, for each case the mutant must fail, the comparison that
# must fail there, against the reference and against the inst/stan program.
# `covers` names the coverage rows the mutation serves.
mutate <- function(stem, name, pattern, replacement, reject, occurrence = NULL,
                   file = NULL, covers = character(0)) {
  stopifnot(all(covers %in% coverage_rows))
  absent <- !names(reject) %in% names(cases)
  if (any(absent) && is.null(only)) {
    stop("Mutation case missing: ", paste(names(reject)[absent], collapse = ", "))
  }
  reject <- reject[!absent]
  if (!length(reject)) return(invisible())
  mod <- mutant(stem, name, pattern, replacement, occurrence, file)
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
    failed <- function(side, finite = FALSE) {
      if (is.null(mine)) return(FALSE)
      hit <- mine$side == side & mine$quantity %in% c(target, "names") &
        !mine$pass
      if (finite) hit <- hit & mine$reason == ""
      any(hit)
    }
    row <- data.frame(
      mutation = name, program = stem, file = file %||% "", case = id,
      must_fail = target,
      rejected_by_reference = threw || failed("reference"),
      rejected_by_candidate = threw || failed("candidate"),
      rejected_by_value = failed("reference", TRUE) && failed("candidate", TRUE),
      threw = threw, covers = paste(c(covers, paste("program:", stem)),
                                    collapse = "; "),
      stringsAsFactors = FALSE
    )
    state$mutations[[length(state$mutations) + 1L]] <- row
  }
}

if (do_mutations) {
  par_spfa <- "mlumr_survival_spfa"
  par_relaxed <- "mlumr_survival_relaxed"
  spl <- "mlumr_survival_mspline_spfa"
  spl_relaxed <- "mlumr_survival_mspline_relaxed"
  surv_inc <- "include/survival_functions.stan"
  spline_inc <- "include/survival_mspline_functions.stan"

  # Kernels: each distribution's log survival with one term wrong, on a case
  # whose right-censored rows read it.
  kernel <- function(stem, label, pattern, replacement, case) {
    mutate(stem, paste0("kernel_", gsub("[^a-z]+", "_", tolower(label))),
           pattern, replacement, file = surv_inc,
           reject = stats::setNames("log_prob", case),
           covers = paste("kernel:", label))
  }
  kernel(par_spfa, "exponential PH", "return neg_exp_cumhaz(log(t) + eta);",
         "return neg_exp_cumhaz(log(t) + eta + 0.05);", "exponential_spfa_none")
  kernel(par_relaxed, "Weibull PH", "return neg_exp_cumhaz(aux * log(t) + eta);",
         "return neg_exp_cumhaz(log(t) + eta);", "weibull_relaxed_none")
  kernel(par_spfa, "Gompertz",
         "return neg_exp_cumhaz(eta - log(aux) + aux * t + log1m_exp(-aux * t));",
         "return neg_exp_cumhaz(eta + aux * t + log1m_exp(-aux * t));",
         "gompertz_spfa_none")
  kernel(par_relaxed, "exponential AFT", "return neg_exp_cumhaz(log(t) - eta);",
         "return neg_exp_cumhaz(log(t) + eta);", "exponential-aft_relaxed_study")
  kernel(par_spfa, "Weibull AFT", "return neg_exp_cumhaz(aux * (log(t) - eta));",
         "return neg_exp_cumhaz(aux * log(t) - eta);", "weibull-aft_spfa_none")
  kernel(par_relaxed, "lognormal", "return log_std_normal_surv((log(t) - eta) / aux);",
         "return log_std_normal_surv((log(t) - eta) * aux);", "lognormal_relaxed_none")
  kernel(par_spfa, "log-logistic", "return -log1p_exp(aux * (log(t) - eta));",
         "return -log1p_exp(aux * log(t) - eta);", "loglogistic_spfa_none")
  kernel(par_relaxed, "gamma",
         "return log_gamma_surv_from_log_x(aux, log(t) - eta); // Gamma",
         "return log_gamma_surv_from_log_x(aux, log(t) + eta); // Gamma",
         "gamma_relaxed_none")
  kernel(par_spfa, "generalized gamma",
         "real log_w = Q * (log(t) - eta) / aux + log(aux2);",
         "real log_w = Q * (log(t) - eta) * aux + log(aux2);", "gengamma_spfa_none")
  for (s in c(spl, spl_relaxed)) {
    mutate(s, "kernel_mspline", ": log(dH_entry_time) + eta;",
           ": log(dH_entry_time) + eta + 0.05;", file = spline_inc,
           reject = stats::setNames("log_prob", if (s == spl) {
             "mspline_spfa_none"
           } else {
             "pexp_relaxed_none"
           }), covers = "kernel: M-spline")
  }

  # Censoring statuses and delayed entry in the shared row likelihoods, on
  # the cases that hold all four statuses with and without entry.
  status <- function(name, pattern, replacement, covers) {
    mutate(par_spfa, name, pattern, replacement, file = surv_inc,
           reject = c(weibull_spfa_mixed_entry = "log_prob"), covers = covers)
  }
  status("right_censored_scaled", "l = log_surv_scalar(dist, time, eta, aux, aux2);",
         "l = 0.9 * log_surv_scalar(dist, time, eta, aux, aux2);",
         "status: right censored")
  status("event_survival_dropped", "l = log_density_scalar(dist, time, eta, aux, aux2);",
         "l = log_haz_full(dist, time, eta, aux, aux2);", "status: event")
  status("left_censored_early", "l = log_cdf_scalar(dist, time, eta, aux, aux2);",
         "l = log_cdf_scalar(dist, 0.9 * time, eta, aux, aux2);",
         "status: left censored")
  status("interval_lower_midpoint",
         "l = log_interval_prob_scalar(dist, time, start_time, eta, aux, aux2);",
         "l = log_interval_prob_scalar(dist, time, 0.5 * (start_time + time), eta, aux, aux2);",
         "status: interval censored")
  status("entry_right_censored_ignored",
         "l = log_surv_increment(dist, time, delay_time, eta, aux, aux2);",
         "l = log_surv_scalar(dist, time, eta, aux, aux2);",
         c("status: right censored", "delayed entry: individual data",
           "delayed entry: aggregate data"))
  status("entry_left_censored_late",
         "l = log_cond_interval_prob(dist, time, delay_time, delay_time, eta, aux,",
         "l = log_cond_interval_prob(dist, time, 0.5 * (delay_time + time), delay_time, eta, aux,",
         c("status: left censored", "delayed entry: individual data",
           "delayed entry: aggregate data"))
  spline_status <- function(name, pattern, replacement, covers) {
    for (s in c(spl, spl_relaxed)) {
      mutate(s, name, pattern, replacement, file = spline_inc,
             reject = stats::setNames("log_prob", if (s == spl) {
               "mspline_spfa_mixed_entry"
             } else {
               "pexp_relaxed_mixed_entry"
             }), covers = covers)
    }
  }
  spline_status("right_censored_scaled",
                "if (status == 0) return neg_exp_cumhaz(log_ch_entry_time);",
                "if (status == 0) return 0.9 * neg_exp_cumhaz(log_ch_entry_time);",
                "status (M-spline): right censored")
  spline_status("event_predictor_dropped",
                "return log(h0haz) + eta + neg_exp_cumhaz(log_ch_entry_time);",
                "return log(h0haz) + neg_exp_cumhaz(log_ch_entry_time);",
                "status (M-spline): event")
  spline_status("left_censored_shifted",
                "if (status == 2) return log1m_exp_neg_exp(log_ch_entry_time);",
                "if (status == 2) return log1m_exp_neg_exp(log_ch_entry_time + 0.05);",
                "status (M-spline): left censored")
  spline_status("interval_reach_scaled", "return neg_exp_cumhaz(log_ch_entry_start)",
                "return 0.9 * neg_exp_cumhaz(log_ch_entry_start)",
                "status (M-spline): interval censored")

  # The comparator arm's likelihood under the index study's shape.
  mutate(par_spfa, "comparator_index_shape",
         "eta_agd_arm[a][m], aux_val_cmp, aux2_val_cmp);",
         "eta_agd_arm[a][m], aux_val, aux2_val);", occurrence = 1L,
         reject = c(weibull_spfa_study = "log_prob"),
         covers = "shape: one per study")
  mutate(par_relaxed, "comparator_index_second_shape",
         "eta_agd_arm[a][m], aux_val_cmp, aux2_val_cmp);",
         "eta_agd_arm[a][m], aux_val_cmp, aux2_val);", occurrence = 1L,
         reject = c(gengamma_relaxed_study = "log_prob"),
         covers = "shape: second shape (generalized gamma)")
  for (s in c(spl, spl_relaxed)) {
    mutate(s, "comparator_index_shape",
           "real h0  = dot_product(b_agd[j], scoef_cmp);",
           "real h0  = dot_product(b_agd[j], scoef_idx);", occurrence = 1L,
           reject = stats::setNames("log_prob", if (s == spl) {
             "mspline_spfa_study"
           } else {
             "pexp_relaxed_study"
           }), covers = "shape: spline one per study")
  }
  # The index study's shape fixed at one where the studies share a shape.
  mutate(par_spfa, "index_shape_ignored",
         "real aux_val      = nonexp ? aux_raw[1, 1] : 1.0;",
         "real aux_val      = 1.0;",
         reject = c(weibull_spfa_none = "log_prob"),
         covers = "shape: shared by the studies")
  # The spline coefficients as independent innovations, not a random walk.
  for (s in c(spl, spl_relaxed)) {
    mutate(s, "random_walk_dropped",
           "lscoef[, s] = cumulative_sum(col(u_lscoef, s) .* col(lscoef_weights, s))",
           "lscoef[, s] = (col(u_lscoef, s) .* col(lscoef_weights, s))",
           reject = stats::setNames("log_prob", if (s == spl) {
             "mspline_spfa_none"
           } else {
             "pexp_relaxed_none"
           }), covers = "shape: spline random walk")
  }
  # The integration average divided by one point too few.
  for (s in c(par_spfa, spl, spl_relaxed)) {
    mutate(s, "integration_points_minus_one",
           "agd_ll[j] = log_sum_exp(ll) - log(n_int);",
           "agd_ll[j] = log_sum_exp(ll) - log(n_int - 1);",
           reject = stats::setNames("log_prob", switch(
             s,
             mlumr_survival_spfa = "weibull_spfa_none",
             mlumr_survival_mspline_spfa = "mspline_spfa_none",
             "pexp_relaxed_none"
           )))
  }
  # Tied pseudo-individuals counted once.
  for (s in c(par_spfa, spl, spl_relaxed)) {
    mutate(s, "multiplicities_dropped",
           "target += dot_product(to_vector(agd_count), agd_ll);",
           "target += sum(agd_ll);",
           reject = stats::setNames("log_prob", switch(
             s,
             mlumr_survival_spfa = "weibull_spfa_tied",
             mlumr_survival_mspline_spfa = "mspline_spfa_tied",
             "pexp_relaxed_tied"
           )))
  }
  # Delayed entry ignored, for the comparator and for the index patients.
  mutate(par_spfa, "comparator_entry_ignored",
         "agd_delay_time[j], agd_status[j],", "0, agd_status[j],",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"),
         covers = "delayed entry: aggregate data")
  mutate(par_spfa, "index_entry_ignored",
         "ipd_delay_time[i], ipd_status[i],", "0, ipd_status[i],",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"),
         covers = "delayed entry: individual data")
  mutate(spl, "comparator_entry_ignored",
         "real dH_et = fmax(dot_product(ib_agd[j] - ib_agd_delay[j], scoef_cmp), 0);",
         "real dH_et = fmax(dot_product(ib_agd[j], scoef_cmp), 0);",
         occurrence = 1L, reject = c(mspline_spfa_mixed_entry = "log_prob"),
         covers = "delayed entry (M-spline): aggregate data")
  mutate(spl_relaxed, "index_entry_ignored",
         "real dH_et = fmax(dot_product(ib_ipd[i] - ib_ipd_delay[i], scoef_idx), 0);",
         "real dH_et = fmax(dot_product(ib_ipd[i], scoef_idx), 0);",
         occurrence = 1L, reject = c(pexp_relaxed_mixed_entry = "log_prob"),
         covers = "delayed entry (M-spline): individual data")
  # The lower bound of a comparator interval read from its upper bound (an
  # empty interval, rejected by throwing) and moved to the interval's middle.
  mutate(par_spfa, "interval_lower_from_time",
         "ll[m] = surv_ll_status(dist, agd_time[j], agd_start_time[j],",
         "ll[m] = surv_ll_status(dist, agd_time[j], agd_time[j],",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"))
  mutate(par_spfa, "interval_lower_from_middle",
         "ll[m] = surv_ll_status(dist, agd_time[j], agd_start_time[j],",
         "ll[m] = surv_ll_status(dist, agd_time[j], 0.5 * (agd_start_time[j] + agd_time[j]),",
         occurrence = 1L, reject = c(weibull_spfa_mixed_entry = "log_prob"),
         covers = "status: interval censored")
  mutate(spl, "interval_lower_from_time",
         "real dH_es = fmax(dot_product(ib_agd_start[j] - ib_agd_delay[j], scoef_cmp), 0);",
         "real dH_es = fmax(dot_product(ib_agd[j] - ib_agd_delay[j], scoef_cmp), 0);",
         occurrence = 1L, reject = c(mspline_spfa_mixed_entry = "log_prob"),
         covers = "status (M-spline): interval censored")
  # The comparator's predictions under the index study's shape.
  mutate(par_spfa, "comparator_cells_index_shape",
         "surv_comparator_comparator[p] = mean_surv(dist, t, eta_cmp_cp, aux_val_cmp, aux2_val_cmp);",
         "surv_comparator_comparator[p] = mean_surv(dist, t, eta_cmp_cp, aux_val, aux2_val);",
         reject = c(weibull_spfa_study = "estimands"),
         covers = "shape: one per study")
  mutate(spl, "comparator_cells_index_shape",
         "real H0c = dot_product(pred_ibasis_cmp[p], scoef_cmp);",
         "real H0c = dot_product(pred_ibasis_cmp[p], scoef_idx);",
         reject = c(mspline_spfa_study = "estimands"),
         covers = "shape: spline one per study")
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
         reject = c(gengamma_spfa_study = "log_prob"),
         covers = "shape: second shape (generalized gamma)")
  # Relaxed: the comparator's slopes read from the index group, and given the
  # index group's prior.
  for (s in c(par_relaxed, spl_relaxed)) {
    mutate(s, "comparator_slopes_from_index",
           "vector[n_cov] beta_comparator = segment(allbeta, 3 + n_cov, n_cov);",
           "vector[n_cov] beta_comparator = segment(allbeta, 3, n_cov);",
           reject = stats::setNames("coefficients", if (s == spl_relaxed) {
             "pexp_relaxed_study"
           } else {
             "lognormal_relaxed_study"
           }))
    mutate(s, "comparator_slope_prior_from_index",
           "target += log_prior_vector(beta_comparator, prior_beta_comparator_mean,",
           "target += log_prior_vector(beta_comparator, prior_beta_mean,",
           reject = stats::setNames("log_prob", if (s == spl_relaxed) {
             "pexp_relaxed_study"
           } else {
             "weibull_relaxed_study"
           }))
  }
}

# ---- outputs -----------------------------------------------------------------

parity <- do.call(rbind, state$records)
# An allowance that passed no nonfinite value is a stale entry, not a pass.
# With --only it may name a case that did not run.
used <- vapply(seq_len(nrow(nonfinite_allowed)), function(i) {
  any(parity$case == nonfinite_allowed$case[i] &
        parity$point == nonfinite_allowed$point[i] &
        parity$quantity == nonfinite_allowed$quantity[i] &
        parity$reason == "allowed nonfinite")
}, logical(1))
unused <- !used & nonfinite_allowed$case %in% names(cases)
for (i in which(unused)) {
  parity <- rbind(parity, data.frame(
    case = nonfinite_allowed$case[i], side = "allowance",
    quantity = nonfinite_allowed$quantity[i], variable = "",
    point = nonfinite_allowed$point[i], jacobian = NA, n = 0L,
    max_abs_err = NA, max_rel_err = NA, exact = FALSE, pass = FALSE,
    reason = "unused allowance", stringsAsFactors = FALSE
  ))
}
write.csv(parity, file.path(out, "parity.csv"), row.names = FALSE)
failed <- parity[!parity$pass, , drop = FALSE]
mutation_table <- NULL
if (length(state$mutations)) mutation_table <- do.call(rbind, state$mutations)
coverage <- NULL
if (!is.null(mutation_table)) {
  write.csv(mutation_table, file.path(out, "mutations.csv"), row.names = FALSE)
  serves <- strsplit(mutation_table$covers, "; ", fixed = TRUE)
  coverage <- do.call(rbind, lapply(coverage_rows, function(r) {
    mine <- vapply(serves, function(x) r %in% x, logical(1))
    by_value <- mine & mutation_table$rejected_by_value
    example <- ""
    if (any(by_value)) {
      example <- paste(mutation_table$mutation[by_value][1L], "on",
                       mutation_table$case[by_value][1L])
    }
    data.frame(row = r, mutations = sum(mine), rejected_by_value = sum(by_value),
               example = example, stringsAsFactors = FALSE)
  }))
  write.csv(coverage, file.path(out, "coverage.csv"), row.names = FALSE)
}
writeLines(c(paste("Frozen baseline pin:", pin),
             paste("CmdStan:", cmdstanr::cmdstan_version()),
             paste("flexsurv:", utils::packageVersion("flexsurv")),
             capture.output(utils::sessionInfo())),
           file.path(out, "sessionInfo.txt"))

largest <- function(rows, column) {
  if (any(rows)) max(parity[[column]][rows], na.rm = TRUE) else 0
}
n_points <- sum(vapply(cases, function(x) length(x$points), 1L))
exact_rows <- parity$side == "candidate" &
  parity$quantity %in% c("log_prob", "gradient")
fd_rows <- parity$side == "finite_difference"
summary_lines <- c(
  sprintf("%d cases, %d points, %d comparisons, %d failures",
          length(cases), n_points, nrow(parity), nrow(failed)),
  sprintf(paste("frozen and inst/stan programs: %d of %d log density and",
                "gradient comparisons exactly equal"),
          sum(parity$exact[exact_rows]), sum(exact_rows)),
  sprintf("nonfinite values passed by name: %d comparisons",
          sum(parity$reason == "allowed nonfinite")),
  sprintf(paste("points above a gamma or second shape of 500: %d, their",
                "inst/stan gradients judged against finite differences"),
          state$above_cap),
  sprintf(paste("finite differences: %d points (%d with a log density above",
                "%g left out), %d coordinates where the four and six step",
                "extrapolations differ by more than the tolerance, %d of",
                "them settled at a smaller step (%s)"),
          sum(fd_rows), n_points - sum(fd_rows), fd_bound, state$unsettled,
          sum(state$settled),
          paste(sprintf("%s %d", names(state$settled), state$settled),
                collapse = ", ")),
  paste("finite differences, largest error as a share of the largest",
        "component:", paste(sprintf("%s %.2g", names(state$fd_share),
                                    state$fd_share), collapse = ", ")),
  sprintf("flexsurv: %d values compared, %d skipped as not representable",
          state$flexsurv_compared, state$flexsurv_skipped),
  "largest differences (relative to max(1, |x|, |y|)):"
)
for (side in c("reference", "candidate", "finite_difference", "flexsurv")) {
  for (q in unique(parity$quantity[parity$side == side])) {
    rows <- parity$side == side & parity$quantity == q
    line <- sprintf("  %-17s %-17s %6d comparisons, %.3g absolute, %.3g relative",
                    side, q, sum(rows), largest(rows, "max_abs_err"),
                    largest(rows, "max_rel_err"))
    summary_lines <- c(summary_lines, line)
  }
}
rejected <- TRUE
covered <- TRUE
if (!is.null(mutation_table)) {
  rejected <- mutation_table$rejected_by_reference &
    mutation_table$rejected_by_candidate
  line <- sprintf(paste("%d of %d mutation controls rejected by both",
                        "comparisons (%d threw, %d by value)"),
                  sum(rejected), length(rejected), sum(mutation_table$threw),
                  sum(mutation_table$rejected_by_value))
  # With --only a row may lack its cases; the full run must fill every row.
  covered <- coverage$rejected_by_value > 0 |
    (!is.null(only) & coverage$mutations == 0)
  summary_lines <- c(summary_lines, line,
                     sprintf("%d of %d coverage rows hold a mutation rejected by value",
                             sum(coverage$rejected_by_value > 0), nrow(coverage)))
} else if (do_mutations) {
  summary_lines <- c(summary_lines,
                     "no mutation control applies to the selected cases")
}
seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
summary_lines <- c(summary_lines, sprintf("%.0f s", seconds))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (!is.null(coverage)) print(coverage, row.names = FALSE)
if (nrow(failed) || !all(rejected) || !all(covered)) {
  print(utils::head(failed, 20L))
  if (!is.null(mutation_table)) print(mutation_table)
  stop("Survival consolidation gate failed.")
}
writeLines(summary_lines, file.path(out, "SUCCESS.txt"))
