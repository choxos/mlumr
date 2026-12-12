#!/usr/bin/env Rscript
# Judgment of the survival timing study (design section 6.4) from the results
# files timing.R writes.
#
# Usage:
#   Rscript judge.R OUT_DIR          reads OUT_DIR/results/, writes OUT_DIR/RESULTS.md
#   Rscript judge.R --selftest DIR   simulated studies with known ratios
#
# Fits (pilot.csv, study.csv, smoke.csv). Each run's measure is CmdStan's
# warmup plus sampling seconds over the total n_leapfrog__ of warmup and
# sampling: seconds per gradient evaluation inside the sampler. A block is
# eight runs on one fixture with one seed; with m the mean measure of an
# arm's two runs,
#   r = m(new) / m(old),   c = m(base2) / m(base1),   q = r / c.
# Only blocks with all eight runs finished enter. The pooled log q, log r and
# log c come from a linear mixed model with a random intercept per fixture
# (lme4::lmer, REML), with the Wald interval estimate +- 1.96 SE. A fixture's
# own estimate is the mean of its blocks' log q, with the interval
# +- 1.96 sigma / sqrt(n_f), sigma the model's residual (within-fixture) SD.
# With fewer than two fixtures, or no more blocks than fixtures, no mixed model
# is fitted: the pooled value is the plain mean with a t interval over
# blocks, and RESULTS.md says so.
#
# Bar: exp(pooled log q) <= 1.03 with the upper 95 percent limit included.
# The control is read on its own: a pooled c outside 0.97 to 1.03 means the
# machine was not quiet, and the study is repeated, not judged. The analysis
# is repeated without the runs whose end load exceeded 6: a block then keeps
# the runs left, if every arm keeps one.
#
# The pilot's s is the residual (within-fixture) SD of the block log q, and
# B = ceiling((1.96 s / 0.01)^2 / 26), the smallest B with
# 1.96 s / sqrt(26 B) <= 0.01. The between-fixture SD is printed beside it,
# since no number of blocks narrows that part of the pooled interval.

bar <- 1.03
control_band <- c(0.97, 1.03)
load_limit <- 6
n_study_fixtures <- 26L
arms <- c("old", "new", "base1", "base2")

read_if <- function(file) {
  if (file.exists(file)) utils::read.csv(file, stringsAsFactors = FALSE) else NULL
}

# The block of eight: two ABBA quartets, the order of the quartets
# alternating from block to block.
block_schedule <- function(block) {
  a <- c("old", "new", "new", "old")
  b <- c("base1", "base2", "base2", "base1")
  if (block %% 2L == 1L) c(a, b) else c(b, a)
}

run_measure <- function(runs) {
  (runs$warmup_s + runs$sampling_s) /
    (runs$leapfrog_warmup + runs$leapfrog_sampling)
}

# One row per block: log r, log c, log q, and whether the trajectories of
# old and new (and of base1 and base2) took the same steps.
block_table <- function(runs, drop_load = FALSE) {
  runs <- runs[runs$status == "ok", , drop = FALSE]
  if (drop_load) runs <- runs[runs$load_end <= load_limit, , drop = FALSE]
  if (!nrow(runs)) return(NULL)
  runs$m <- run_measure(runs)
  runs$steps <- runs$leapfrog_warmup + runs$leapfrog_sampling
  keys <- unique(runs[, c("fixture", "block")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    b <- runs[runs$fixture == keys$fixture[i] & runs$block == keys$block[i], ]
    m <- vapply(arms, function(a) mean(b$m[b$arm == a]), numeric(1))
    if (any(!is.finite(m))) return(NULL)
    if (!drop_load && length(unique(b$position)) < 8L) return(NULL)
    same <- function(x, y) {
      isTRUE(length(unique(b$steps[b$arm %in% c(x, y)])) == 1L)
    }
    data.frame(fixture = keys$fixture[i], block = keys$block[i],
               runs = nrow(b), log_r = log(m[["new"]] / m[["old"]]),
               log_c = log(m[["base2"]] / m[["base1"]]),
               log_q = log(m[["new"]] / m[["old"]]) -
                 log(m[["base2"]] / m[["base1"]]),
               same_steps_old_new = same("old", "new"),
               same_steps_base = same("base1", "base2"),
               ms_per_gradient_old = 1000 * m[["old"]],
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

pooled <- function(y, fixture) {
  n_fix <- length(unique(fixture))
  if (n_fix >= 2L && length(y) > n_fix) {
    fit <- suppressMessages(lme4::lmer(y ~ 1 + (1 | fixture), REML = TRUE))
    est <- unname(lme4::fixef(fit))
    se <- sqrt(as.matrix(stats::vcov(fit))[1L, 1L])
    vc <- as.data.frame(lme4::VarCorr(fit))
    return(list(method = "mixed model", est = est, lo = est - 1.96 * se,
                hi = est + 1.96 * se, sigma = stats::sigma(fit),
                tau = vc$sdcor[vc$grp == "fixture"],
                singular = lme4::isSingular(fit)))
  }
  n <- length(y)
  half <- if (n >= 2L) stats::qt(0.975, n - 1L) * stats::sd(y) / sqrt(n) else NA
  list(method = if (n >= 2L) "plain mean over blocks (no mixed model)" else
         "single block (no interval)",
       est = mean(y), lo = mean(y) - half, hi = mean(y) + half,
       sigma = if (n >= 2L) stats::sd(y) else NA_real_, tau = NA_real_,
       singular = NA)
}

per_fixture <- function(blocks, sigma) {
  out <- do.call(rbind, lapply(split(blocks, blocks$fixture), function(b) {
    half <- 1.96 * sigma / sqrt(nrow(b))
    data.frame(fixture = b$fixture[1L], blocks = nrow(b),
               q = exp(mean(b$log_q)), lo = exp(mean(b$log_q) - half),
               hi = exp(mean(b$log_q) + half), r = exp(mean(b$log_r)),
               c = exp(mean(b$log_c)),
               ms_per_gradient_old = mean(b$ms_per_gradient_old),
               stringsAsFactors = FALSE)
  }))
  out[order(out$fixture), ]
}

verdict <- function(q, c) {
  if (is.na(q$hi)) return("not judged: no interval")
  if (exp(c$est) < control_band[1L] || exp(c$est) > control_band[2L]) {
    return(sprintf(paste("not judged: the pooled control c = %.4f is outside",
                         "%.2f to %.2f, so the machine was not quiet; the",
                         "study is repeated"),
                   exp(c$est), control_band[1L], control_band[2L]))
  }
  if (exp(q$hi) <= bar) {
    return(sprintf("meets the bar: q = %.4f, upper limit %.4f <= %.2f",
                   exp(q$est), exp(q$hi), bar))
  }
  if (exp(q$est) <= bar) {
    return(sprintf(paste("point estimate meets the bar (q = %.4f) but the",
                         "upper limit %.4f does not: run the same number of",
                         "blocks once more"), exp(q$est), exp(q$hi)))
  }
  sprintf("does not meet the bar: q = %.4f > %.2f (section 6.6 applies)",
          exp(q$est), bar)
}

# Everything the judgment says about one results file of fits.
analyze_fits <- function(runs, plan = NULL) {
  blocks <- block_table(runs)
  expected <- if (is.null(plan)) NA_integer_ else
    8L * plan$blocks[1L] * length(strsplit(plan$fixtures[1L], " ")[[1L]])
  failed <- runs[runs$status != "ok", , drop = FALSE]
  # Complete means every planned block has all eight runs finished; a failed
  # run not yet retried leaves its block out and the results partial.
  res <- list(runs = sum(runs$status == "ok"), failed = failed,
              expected = expected, blocks = blocks,
              partial = is.na(expected) || is.null(blocks) ||
                8L * nrow(blocks) < expected)
  if (is.null(blocks)) return(res)
  res$q <- pooled(blocks$log_q, blocks$fixture)
  res$r <- pooled(blocks$log_r, blocks$fixture)
  res$c <- pooled(blocks$log_c, blocks$fixture)
  res$fixtures <- per_fixture(blocks, res$q$sigma)
  res$above <- res$fixtures$fixture[!is.na(res$fixtures$lo) &
                                      res$fixtures$lo > bar]
  res$verdict <- verdict(res$q, res$c)
  loaded <- block_table(runs, drop_load = TRUE)
  res$high_load_runs <- sum(runs$status == "ok" & runs$load_end > load_limit)
  if (!is.null(loaded) && res$high_load_runs > 0L) {
    res$loaded <- list(blocks = nrow(loaded),
                       q = pooled(loaded$log_q, loaded$fixture),
                       c = pooled(loaded$log_c, loaded$fixture))
    res$loaded$verdict <- verdict(res$loaded$q, res$loaded$c)
  }
  res
}

pilot_size <- function(blocks) {
  q <- pooled(blocks$log_q, blocks$fixture)
  s <- q$sigma
  list(s = s, tau = q$tau, s_all = stats::sd(blocks$log_q),
       B = if (is.na(s)) NA_integer_ else
         as.integer(ceiling((1.96 * s / 0.01)^2 / n_study_fixtures)))
}

fmt <- function(x, d = 4) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
md_table <- function(df) {
  c(paste("|", paste(names(df), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|"),
    apply(df, 1L, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
interval <- function(p) {
  sprintf("%s (%s to %s)", fmt(exp(p$est)), fmt(exp(p$lo)), fmt(exp(p$hi)))
}

fits_section <- function(name, runs, plan) {
  a <- analyze_fits(runs, plan)
  out <- c(sprintf("## Fits: %s", name), "")
  if (!is.null(plan)) {
    out <- c(out, sprintf(paste("Plan: %s block(s) per fixture, eight runs each, on %d fixtures,",
                                "%s warmup and %s sampling iterations."),
                          plan$blocks[1L],
                          length(strsplit(plan$fixtures[1L], " ")[[1L]]),
                          plan$warmup[1L], plan$sampling[1L]), "")
  }
  out <- c(out, sprintf("Runs finished: %d%s; failed attempts: %d; complete fixture blocks: %d.",
                        a$runs, if (is.na(a$expected)) "" else
                          sprintf(" of %d", a$expected),
                        nrow(a$failed), if (is.null(a$blocks)) 0L else
                          nrow(a$blocks)), "")
  if (a$partial) {
    out <- c(out, paste("**Partial results.** Not every planned run has",
                        "finished; every number below is provisional."), "")
  }
  if (is.null(a$blocks)) return(c(out, "No complete block yet.", ""))
  singular <- if (isTRUE(a$q$singular)) {
    " (singular fit: the fixture variance is estimated as zero)"
  } else {
    ""
  }
  ratios <- data.frame(
    ratio = c("q = r / c", "r = new / old", "c = base2 / base1"),
    estimate_and_95_percent_interval = c(interval(a$q), interval(a$r),
                                         interval(a$c))
  )
  out <- c(out,
           sprintf("Pooled by %s%s.", a$q$method, singular), "",
           md_table(ratios), "",
           if (a$q$method == "mixed model") {
             sprintf("Residual (within-fixture) SD of log q: %s; between-fixture SD: %s.",
                     fmt(a$q$sigma), fmt(a$q$tau))
           } else {
             sprintf(paste("SD of log q over all blocks: %s (no fixture has two",
                           "blocks, so within and between fixture are not",
                           "separated; the fixture intervals below use it)."),
                     fmt(a$q$sigma))
           }, "",
           sprintf("Blocks in which old and new took the same leapfrog steps: %d of %d; base1 and base2: %d of %d.",
                   sum(a$blocks$same_steps_old_new), nrow(a$blocks),
                   sum(a$blocks$same_steps_base), nrow(a$blocks)), "",
           sprintf("**Verdict%s:** %s.", if (a$partial) " (provisional)" else "",
                   a$verdict), "")
  if (length(a$above)) {
    out <- c(out, sprintf("Fixtures whose own interval lies wholly above %.2f: %s.",
                          bar, paste(a$above, collapse = ", ")), "")
  }
  out <- c(out, sprintf("Runs whose end load exceeded %g: %d.", load_limit,
                        a$high_load_runs))
  if (!is.null(a$loaded)) {
    out <- c(out, sprintf(paste("Without them (%d blocks): q = %s, c = %s;",
                                "verdict: %s."), a$loaded$blocks,
                          interval(a$loaded$q), interval(a$loaded$c),
                          a$loaded$verdict))
  }
  f <- a$fixtures
  out <- c(out, "", "Per fixture (q with its own 95 percent interval):", "",
           md_table(data.frame(fixture = f$fixture, blocks = f$blocks,
                               q = fmt(f$q), lower = fmt(f$lo),
                               upper = fmt(f$hi), r = fmt(f$r), c = fmt(f$c),
                               old_ms_per_gradient = fmt(f$ms_per_gradient_old, 3))),
           "")
  if (nrow(a$failed)) {
    out <- c(out, "Failed runs:", "",
             md_table(a$failed[, c("fixture", "block", "position", "arm",
                                   "status")]), "")
  }
  if (name == "pilot") {
    p <- pilot_size(a$blocks)
    out <- c(out, sprintf(paste("Pilot: s = %s (residual SD of the block log q;",
                                "SD of all block log q %s, between-fixture SD",
                                "%s), which implies B = %s."),
                          fmt(p$s), fmt(p$s_all), fmt(p$tau), p$B),
             if (!is.na(p$B) && p$B > 10L) {
               paste("**B is above 10:** the fits cannot resolve 3 percent on",
                     "this machine in reasonable time. By section 6.3 the",
                     "judgment moves to the fixed point series, the fits run",
                     "with B = 3 as a check on gross differences, and the user",
                     "is told before the study runs.")
             }, "")
  }
  out
}

fixed_section <- function(fx) {
  if (is.null(fx)) return(character(0))
  fx$per_call <- fx$seconds / fx$calls
  w <- stats::reshape(fx[, c("fixture", "rep", "side", "per_call")],
                      idvar = c("fixture", "rep"), timevar = "side",
                      direction = "wide")
  w <- w[stats::complete.cases(w), ]
  if (!nrow(w)) return(c("## Fixed point series", "", "No complete replicate yet.", ""))
  w$log_ratio <- log(w$per_call.new / w$per_call.old)
  s <- do.call(rbind, lapply(split(w, w$fixture), function(x) {
    n <- nrow(x)
    half <- if (n >= 2L) stats::qt(0.975, n - 1L) * stats::sd(x$log_ratio) / sqrt(n) else NA
    data.frame(fixture = x$fixture[1L], replicates = n,
               old_ms = fmt(1000 * stats::median(x$per_call.old), 3),
               new_ms = fmt(1000 * stats::median(x$per_call.new), 3),
               ratio = fmt(exp(mean(x$log_ratio))),
               lower = fmt(exp(mean(x$log_ratio) - half)),
               upper = fmt(exp(mean(x$log_ratio) + half)),
               stringsAsFactors = FALSE)
  }))
  c("## Fixed point series", "",
    paste("Seconds per `grad_log_prob()` call at the origin of the",
          "unconstrained space, old program on old data against new program",
          "on new data, replicates alternating in order. Ratio new over old:",
          "geometric mean of the per-replicate ratios with a t interval;",
          "times are medians in milliseconds."), "",
    md_table(s), "",
    sprintf("All fixtures, geometric mean of the fixture ratios: %s.",
            fmt(exp(mean(log(as.numeric(s$ratio)))))), "")
}

rprep_section <- function(rp) {
  if (is.null(rp)) return(character(0))
  w <- stats::reshape(rp[, c("fixture", "rep", "side", "seconds")],
                      idvar = c("fixture", "rep"), timevar = "side",
                      direction = "wide")
  w <- w[stats::complete.cases(w), ]
  if (!nrow(w)) return(c("## R preparation", "", "No complete replicate yet.", ""))
  s <- do.call(rbind, lapply(split(w, w$fixture), function(x) {
    old <- 1000 * stats::median(x$seconds.old)
    new <- 1000 * stats::median(x$seconds.new)
    data.frame(fixture = x$fixture[1L], replicates = nrow(x),
               base_ms = fmt(old, 1), candidate_ms = fmt(new, 1),
               ratio = fmt(new / old, 3),
               flag = if (new > 50 || new / old > 1.25) "flag" else "",
               stringsAsFactors = FALSE)
  }))
  c("## R preparation", "",
    paste("`mlumr()` up to the sampler (the capture), base tree against",
          "candidate tree in alternating R processes, both loaded with",
          "`pkgload::load_all(compile = FALSE)`; medians in milliseconds.",
          "Report only (decision Q6): flagged above 50 ms or a ratio of 1.25."),
    "", md_table(s), "")
}

build_section <- function(b) {
  if (is.null(b)) return(character(0))
  c("## Programs", "",
    paste("Compiled before the study with the same CmdStan and no",
          "`cpp_options` or `stanc_options` on any side (the CmdStan",
          "`make/local` is in `session.txt`). Reported, not judged."), "",
    md_table(data.frame(side = b$side, program = b$program,
                        compile_seconds = fmt(b$compile_seconds, 1),
                        exe_MB = fmt(b$exe_bytes / 2^20, 2),
                        reused = b$reused, key = b$key)), "")
}

equivalence_section <- function(e) {
  if (is.null(e)) return(character(0))
  c("## Fixture data", "",
    paste("Old data from the base tree's R, new data from the candidate's.",
          "`old_fields_identical`: every field the old program reads is in",
          "the new data and `identical()`. Then the old program on the old",
          "data against the new program on the new data at the origin and",
          "two N(0, 1) points: log density with and without the Jacobian",
          "and gradient (exactly equal counted), and every output under the",
          "gate's two-treatment view, within the gate's tolerance."), "",
    md_table(e), "")
}

judge <- function(out_dir) {
  res <- file.path(out_dir, "results")
  plans <- read_if(file.path(res, "plan.csv"))
  lines <- c("# Survival consolidation: timing results", "",
             sprintf("Written by `judge.R` on %s from `%s`.",
                     format(Sys.time(), "%Y-%m-%d %H:%M"), "results/"), "")
  for (name in c("study", "pilot", "smoke")) {
    runs <- read_if(file.path(res, paste0(name, ".csv")))
    if (is.null(runs)) next
    plan <- if (is.null(plans)) NULL else plans[plans$mode == name, , drop = FALSE]
    if (!is.null(plan) && !nrow(plan)) plan <- NULL
    lines <- c(lines, fits_section(name, runs, plan))
  }
  lines <- c(lines, fixed_section(read_if(file.path(res, "fixed.csv"))),
             rprep_section(read_if(file.path(res, "rprep.csv"))),
             equivalence_section(read_if(file.path(res, "equivalence.csv"))),
             build_section(read_if(file.path(res, "build.csv"))))
  writeLines(lines, file.path(out_dir, "RESULTS.md"))
  invisible(lines)
}

# Simulated studies: 26 fixtures, B blocks, each run's seconds per gradient
# lognormal around a fixture cost with SD `noise`, new = old * ratio, a
# fixture effect on the log ratio with SD `tau`, control 1.
selftest <- function(dir, ratio, B = 4L, noise = 0.05, tau = 0.005,
                     drop_last = 0L, seed = 2026) {
  set.seed(seed)
  fixtures <- sprintf("fixture_%02d", seq_len(n_study_fixtures))
  cost <- stats::setNames(exp(stats::rnorm(n_study_fixtures, log(3e-3), 0.5)),
                          fixtures)
  shift <- stats::setNames(stats::rnorm(n_study_fixtures, 0, tau), fixtures)
  rows <- list()
  for (b in seq_len(B)) for (f in fixtures) {
    steps <- round(stats::runif(1L, 4000, 8000))
    for (p in 1:8) {
      arm <- block_schedule(b)[p]
      m <- cost[[f]] * exp(stats::rnorm(1L, 0, noise)) *
        if (arm == "new") ratio * exp(shift[[f]]) else 1
      row <- data.frame(fixture = f, block = b, position = p, arm = arm,
                        status = "ok", warmup_s = 0.5 * m * steps,
                        sampling_s = 0.5 * m * steps,
                        leapfrog_warmup = steps / 2,
                        leapfrog_sampling = steps / 2, load_end = 3,
                        stringsAsFactors = FALSE)
      rows[[length(rows) + 1L]] <- row
    }
  }
  runs <- do.call(rbind, rows)
  if (drop_last > 0L) runs <- runs[seq_len(nrow(runs) - drop_last), ]
  res <- file.path(dir, "results")
  dir.create(res, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(runs, file.path(res, "study.csv"), row.names = FALSE)
  utils::write.csv(data.frame(mode = "study", blocks = B,
                              fixtures = paste(fixtures, collapse = " "),
                              warmup = 200, sampling = 200),
                   file.path(res, "plan.csv"), row.names = FALSE)
  judge(dir)
  analyze_fits(runs, utils::read.csv(file.path(res, "plan.csv")))
}

run_selftest <- function(dir) {
  ok <- function(a, ratio, pattern) {
    cat(sprintf("true %.2f: q = %s; partial %s; %s\n", ratio, interval(a$q),
                a$partial, a$verdict))
    stopifnot(exp(a$q$lo) < ratio, exp(a$q$hi) > ratio,
              exp(a$c$lo) < 1, exp(a$c$hi) > 1, grepl(pattern, a$verdict))
  }
  ok(selftest(file.path(dir, "ratio_1.00"), 1.00), 1.00, "^meets the bar")
  ok(selftest(file.path(dir, "ratio_1.05"), 1.05), 1.05, "^does not meet")
  a <- selftest(file.path(dir, "ratio_1.00_partial"), 1.00, drop_last = 13L)
  ok(a, 1.00, "^meets the bar")
  md <- readLines(file.path(dir, "ratio_1.00_partial", "RESULTS.md"))
  stopifnot(a$partial, any(grepl("Partial results", md)))
  cat("selftest passed\n")
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) == 2L && a[[1L]] == "--selftest") {
    run_selftest(a[[2L]])
  } else if (length(a) == 1L) {
    judge(a[[1L]])
    cat("Wrote", file.path(a[[1L]], "RESULTS.md"), "\n")
  } else {
    stop("Usage: Rscript judge.R OUT_DIR | --selftest DIR")
  }
}
