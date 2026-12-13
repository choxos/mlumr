#!/usr/bin/env Rscript
# Survival consolidation timing study (design section 6): the four frozen
# two-treatment survival programs (old) against the two layout programs
# (new), with the frozen programs compiled a second time as a control.
#
# Usage, from anywhere, one at a time, on a machine with nothing else running:
#   Rscript timing.R prepare      fixtures, compilation, equivalence check
#   Rscript timing.R pilot        6 blocks on 4 fixtures; prints s and B
#   Rscript timing.R study B      B blocks on each of the 26 fixtures
#   Rscript timing.R fixed        fixed point series, 26 fixtures
#   Rscript timing.R rprep        R preparation time, 26 fixtures
#   Rscript timing.R smoke        the whole pipeline, short, apart
#   Rscript judge.R DIR           RESULTS.md from DIR/results
# Options: --work DIR (fixtures, executables, scratch; default the mlumr user
# cache's survival-timing), --out DIR (results go to DIR/results; default
# this directory, for smoke WORK/smoke), --iter N (warmup and sampling
# iterations), --frozen-include (new programs built with the frozen
# survival_functions.stan; separate executables, and a results directory of
# its own is required).
#
# prepare extracts the base tree (`git archive` of the pin in the frozen
# baseline's MANIFEST.txt) into WORK/base-<pin> with this checkout's
# src/mlumr.so in its src/ so that its namespace loads (no program of it is
# run: fixtures.R replaces the sampler), writes the fixtures of both sides
# with fixtures.R (the candidate's again whenever this checkout's R sources
# or the fixture scripts differ from those recorded in
# WORK/fixtures/new.sources), compares the old data with the new field by
# field, copies the frozen baseline to WORK/control-src for the control build, compiles the
# ten executables (four old, two new, four control) into WORK/exe/<side>/
# with the same CmdStan and no cpp_options or stanc_options, and evaluates
# the old program on the old data against the new program on the new data.
# An executable is reused when reuse-cmdstan.R's key (the md5 of the program
# and every include, and the CmdStan version) matches and it is not older
# than its program; otherwise it is built afresh and its build time recorded.
#
# A run is one chain run by the CmdStan executable itself: 200 warmup and 200
# sampling iterations, adapt delta 0.95, seed 2026 + block, warmup saved so
# that n_leapfrog__ covers both phases. Before every run (and every compile,
# replicate and R process) the script waits until the one-minute load is 6
# or less, polling every 10 s; after an hour of waiting it stops with status
# 99, and a rerun resumes. Each run appends one row to OUT/results/<mode>.csv
# as soon as it ends and its CSV is deleted; a rerun skips every run already
# recorded, and stops instead when a recorded run used an executable that has
# since been rebuilt (its key differs), or when an executable is not current.
# A block is eight runs on one fixture (judge.R's
# block_schedule()): old, new, new, old and base1, base2, base2, base1, the
# two quartets in alternating order from block to block; base1 is the old
# executable and base2 the control build, both on the old data.
#
# This script never loads mlumr (cmdstanr's model methods link their own TBB);
# fixtures.R, run as a child process, is the one that does.

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
here <- normalizePath(dirname(script), mustWork = TRUE)
parity_dir <- dirname(here)
root <- dirname(dirname(parity_dir))
if ("mlumr" %in% loadedNamespaces()) stop("mlumr must not be loaded here.")
source(file.path(parity_dir, "reuse-cmdstan.R"))
source(file.path(here, "judge.R"))

option <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) default else args[[i + 1L]]
}
frozen_include <- "--frozen-include" %in% args
mode <- if (length(args)) args[[1L]] else ""
modes <- c("prepare", "pilot", "study", "fixed", "rprep", "smoke")
if (!mode %in% modes) {
  stop("Usage: Rscript timing.R ", paste(modes, collapse = "|"),
       " [B] [--work DIR] [--out DIR] [--iter N] [--frozen-include]")
}
work <- option("--work", file.path(tools::R_user_dir("mlumr", "cache"),
                                   "survival-timing"))
out <- option("--out", if (mode == "smoke") file.path(work, "smoke") else here)
results <- file.path(out, "results")
tmp <- file.path(work, "tmp")
dir.create(results, recursive = TRUE, showWarnings = FALSE)
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(MAKEFLAGS = "-j2")

cfg <- list(iter = 200L, adapt_delta = 0.95, poll = 10, max_wait = 3600,
            pilot = c("weibull_spfa", "lognormal_relaxed", "gengamma_relaxed",
                      "mspline_spfa"),
            pilot_blocks = 6L, fixed_reps = 30L, fixed_calls = 200L,
            rprep_reps = 20L, fixtures = NULL, rprep_pattern = NULL)
if (mode == "smoke") {
  cfg <- utils::modifyList(cfg, list(iter = 20L, fixed_reps = 2L,
                                     fixed_calls = 20L, rprep_reps = 2L,
                                     fixtures = c("weibull_spfa",
                                                  "mspline_spfa"),
                                     rprep_pattern = "^(weibull|mspline)_spfa$"))
}
cfg$iter <- as.integer(option("--iter", cfg$iter))

# ---- sources and programs ---------------------------------------------------

frozen_dir <- file.path(parity_dir, "survival-consolidation-baseline-f3a3942")
manifest <- readLines(file.path(frozen_dir, "MANIFEST.txt"))
pin <- sub("^pin ", "", manifest[1L])
base_tree <- file.path(work, paste0("base-", pin))
old_stems <- c("mlumr_survival_spfa", "mlumr_survival_relaxed",
               "mlumr_survival_mspline_spfa", "mlumr_survival_mspline_relaxed")
new_stems <- c("mlumr_survival", "mlumr_survival_mspline")
new_side <- if (frozen_include) "new-frozen-include" else "new"
src <- c(old = frozen_dir, control = file.path(work, "control-src"),
         new = if (frozen_include) file.path(work, "new-frozen-include-src") else
           file.path(root, "inst", "stan"))
exe_dir <- function(side) file.path(work, "exe", if (side == "new") new_side else side)
exe_of <- function(side, stem) file.path(exe_dir(side), stem)
key_of <- function(side, stem) {
  unname(tools::md5sum(file.path(exe_dir(side), paste0(stem, ".md5"))))
}

# ---- load gate ----------------------------------------------------------------

# Wait until the one-minute load is at most 6 (polling every cfg$poll s);
# return the load at the start. After cfg$max_wait s, stop with status 99.
gate <- function() {
  waited <- 0
  repeat {
    load <- load_average()
    if (is.na(load) || load <= 6) return(load)
    if (waited >= cfg$max_wait) {
      message(sprintf("load %.2f above 6 for an hour; stopping (rerun to resume)",
                      load))
      quit(save = "no", status = 99)
    }
    if (waited %% 60 == 0) message(sprintf("  load %.2f above 6; waiting", load))
    Sys.sleep(cfg$poll)
    waited <- waited + cfg$poll
  }
}

append_row <- function(row, file) {
  utils::write.table(row, file, sep = ",", append = file.exists(file),
                     col.names = !file.exists(file), row.names = FALSE,
                     qmethod = "double")
}
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
# Paths as written to results: relative to the checkout or to WORK.
rel <- function(x) {
  x <- sub(work, "WORK", sub(root, ".", x, fixed = TRUE), fixed = TRUE)
  sub(path.expand("~"), "~", x, fixed = TRUE)
}

fixture_file <- function(side) file.path(work, "fixtures", paste0(side, ".rds"))
# The JSON data files are read from this WORK, wherever the fixtures were
# written, so that a copied WORK does not read the original's files.
read_fixtures <- function(side) {
  f <- fixture_file(side)
  if (!file.exists(f)) stop("No fixtures; run `Rscript timing.R prepare` first.")
  lapply(readRDS(f), function(x) {
    x$json <- file.path(work, "fixtures", side, basename(x$json))
    x
  })
}
# What the candidate fixtures are built from: the md5 of this checkout's R
# sources and of the scripts that build them, one line per file. It is written
# beside new.rds, which is rebuilt when the record differs or is missing. The
# old fixtures come from the pinned base tree and need no record.
fixture_record <- function() file.path(work, "fixtures", "new.sources")
fixture_sources <- function() {
  files <- c(sort(list.files(file.path(root, "R"), "[.][Rr]$", full.names = TRUE)),
             file.path(root, c("DESCRIPTION", "NAMESPACE")),
             file.path(here, "fixtures.R"), file.path(parity_dir, "reuse-fixtures.R"))
  paste(unname(tools::md5sum(files)), rel(files))
}
# The executable a run uses must be current: built from the program and
# includes it would be built from now (reuse-cmdstan.R's key) and not older
# than its program.
require_current <- function(side, stem) {
  stan_file <- file.path(src[[side]], paste0(stem, ".stan"))
  if (!compiled_already(stan_file, src[[side]], exe_dir(side))) {
    stop("No current executable for ", side, "/", stem,
         "; run `Rscript timing.R prepare`.")
  }
  stan_file
}

# ---- prepare --------------------------------------------------------------------

check_manifest <- function() {
  for (entry in strsplit(manifest[-1L], " ", fixed = TRUE)) {
    hash <- system2("git", c("hash-object",
                             shQuote(file.path(frozen_dir, entry[[2L]]))),
                    stdout = TRUE)
    if (!identical(hash, entry[[1L]])) {
      stop("Frozen file differs from its manifest: ", entry[[2L]])
    }
  }
}

# A copy of a source directory, made once; its files must equal the
# originals by md5 (a fresh copy has new mtimes and is compiled afresh).
copy_sources <- function(from, to, replace = NULL) {
  if (!dir.exists(to)) {
    dir.create(to, recursive = TRUE)
    file.copy(file.path(from, "."), to, recursive = TRUE)
    unlink(file.path(to, "MANIFEST.txt"))
    for (f in names(replace)) file.copy(replace[[f]], file.path(to, f), overwrite = TRUE)
  }
  rel <- c(basename(list.files(from, "[.]stan$")),
           file.path("include", basename(list.files(file.path(from, "include"),
                                                    "[.]stan$"))))
  want <- tools::md5sum(file.path(from, rel))
  for (f in names(replace)) want[match(f, rel)] <- tools::md5sum(replace[[f]])
  if (!identical(unname(want), unname(tools::md5sum(file.path(to, rel))))) {
    stop("The copy in ", to, " differs from its sources; delete it and rerun.")
  }
}

build_programs <- function() {
  file <- file.path(results, "build.csv")
  before <- read_if(file)
  plan <- rbind(data.frame(side = "old", program = old_stems),
                data.frame(side = "new", program = new_stems),
                data.frame(side = "control", program = old_stems))
  rows <- lapply(seq_len(nrow(plan)), function(i) {
    side <- plan$side[i]
    stem <- plan$program[i]
    stan_file <- file.path(src[[side]], paste0(stem, ".stan"))
    dir <- exe_dir(side)
    reused <- compiled_already(stan_file, src[[side]], dir)
    seconds <- NA_real_
    if (!reused) {
      gate()
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      unlink(file.path(dir, paste0(stem, ".md5")))
      t0 <- Sys.time()
      mod <- cmdstanr::cmdstan_model(stan_file, include_paths = src[[side]],
                                     dir = dir, compile_model_methods = FALSE,
                                     force_recompile = TRUE, quiet = TRUE)
      seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      mod$save_hpp_file(dir)
      writeLines(model_key(stan_file, src[[side]]),
                 file.path(dir, paste0(stem, ".md5")))
      cat(sprintf("compiled %s/%s in %.0f s\n", basename(dir), stem, seconds))
    }
    key <- key_of(side, stem)
    if (reused && !is.null(before)) {
      hit <- before$key == key & before$side == basename(dir) & before$program == stem
      if (any(hit)) seconds <- before$compile_seconds[which(hit)[1L]]
    }
    data.frame(side = basename(dir), program = stem, source = rel(src[[side]]),
               key = key, reused = reused, compile_seconds = seconds,
               exe_bytes = file.size(exe_of(side, stem)),
               cmdstan = as.character(cmdstanr::cmdstan_version()),
               stringsAsFactors = FALSE)
  })
  utils::write.csv(do.call(rbind, rows), file, row.names = FALSE)
}

# Old program on old data against new program on new data: at the origin and
# two N(0, 1) points, the log density with and without the Jacobian and its
# gradient, and every output under the gate's two-treatment view.
gate_defs <- function(names) {
  env <- new.env()
  for (e in parse(file.path(parity_dir, "survival-consolidation-gate.R"))) {
    is_def <- is.call(e) && identical(e[[1L]], as.name("<-")) &&
      is.name(e[[2L]]) && as.character(e[[2L]]) %in% names
    if (is_def) eval(e, env)
  }
  env
}

open_model <- function(side, stem) {
  compile_model(require_current(side, stem), src[[side]], exe_dir(side))
}

check_models <- function(old, new) {
  source(file.path(parity_dir, "layout-reference.R"))
  source(file.path(parity_dir, "survival-reference.R"))
  g <- gate_defs(c("near", "two_treatment_view"))
  models <- new.env()
  get_model <- function(side, stem) {
    k <- paste(side, stem)
    if (is.null(models[[k]])) models[[k]] <- open_model(side, stem)
    models[[k]]
  }
  set.seed(2026)
  rows <- lapply(names(new), function(f) {
    o <- skeleton(get_model("old", old[[f]]$model_name), old[[f]]$json)
    n <- skeleton(get_model("new", new[[f]]$program), new[[f]]$json)
    dim <- n_survival_unconstrained(new[[f]]$stan_data)
    pts <- list(rep(0, dim), stats::rnorm(dim), stats::rnorm(dim))
    exact <- 0L
    lp_grad <- 0L
    within <- 0L
    outputs <- 0L
    for (u in pts) {
      while (!is.finite(o$log_prob(u))) u <- u / 2
      for (jac in c(FALSE, TRUE)) {
        pair <- list(c(o$log_prob(u, jacobian = jac), n$log_prob(u, jacobian = jac)),
                     list(o$grad_log_prob(u, jacobian = jac),
                          n$grad_log_prob(u, jacobian = jac)))
        for (p in pair) {
          r <- g$near(p[[1L]], p[[2L]])
          if (!r$pass) stop("Old and new disagree on ", f)
          exact <- exact + r$exact
          lp_grad <- lp_grad + 1L
        }
      }
      vo <- o$constrain_variables(u, transformed_parameters = TRUE,
                                  generated_quantities = TRUE)
      vn <- n$constrain_variables(u, transformed_parameters = TRUE,
                                  generated_quantities = TRUE)
      vn <- g$two_treatment_view(vn, new[[f]]$stan_data)
      if (!setequal(names(vo), names(vn))) stop("Output names differ on ", f)
      for (v in names(vo)) {
        within <- within + g$near(vo[[v]], vn[[v]])$pass
        outputs <- outputs + 1L
      }
    }
    per_call <- function(fit) {
      t0 <- Sys.time()
      for (i in 1:20) fit$grad_log_prob(pts[[1L]])
      as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20
    }
    a <- old[[f]]$stan_data
    b <- new[[f]]$stan_data
    same <- all(vapply(names(a), function(k) identical(a[[k]], b[[k]]),
                       logical(1)))
    data.frame(fixture = f, old_program = old[[f]]$model_name,
               new_program = new[[f]]$program, old_fields_identical = same,
               new_fields_added = length(setdiff(names(b), names(a))),
               lp_grad_exact = exact, lp_grad_compared = lp_grad,
               outputs_within_tolerance = within, outputs_compared = outputs,
               old_ms_per_gradient = round(1000 * per_call(o), 3),
               new_ms_per_gradient = round(1000 * per_call(n), 3),
               stringsAsFactors = FALSE)
  })
  rows <- do.call(rbind, rows)
  utils::write.csv(rows, file.path(results, "equivalence.csv"), row.names = FALSE)
  if (!all(rows$old_fields_identical) ||
        any(rows$outputs_within_tolerance < rows$outputs_compared)) {
    print(rows)
    stop("Old and new data do not describe the same model on every fixture.")
  }
  cat(sprintf("equivalence: %d fixtures; log density and gradient exactly equal in %d of %d\n",
              nrow(rows), sum(rows$lp_grad_exact), sum(rows$lp_grad_compared)))
}

prepare <- function() {
  check_manifest()
  if (!file.exists(file.path(base_tree, "DESCRIPTION"))) {
    dir.create(base_tree, recursive = TRUE, showWarnings = FALSE)
    status <- system(sprintf("git -C %s archive %s | tar -x -C %s",
                             shQuote(root), pin, shQuote(base_tree)))
    if (status != 0L) stop("git archive of ", pin, " failed.")
  }
  if (!file.exists(file.path(base_tree, "src", "mlumr.so"))) {
    stopifnot(file.copy(file.path(root, "src", "mlumr.so"),
                        file.path(base_tree, "src")))
  }
  for (side in c("old", "new")) {
    if (side == "new" && file.exists(fixture_file(side))) {
      record <- if (file.exists(fixture_record())) readLines(fixture_record())
      if (!identical(record, fixture_sources())) {
        cat("new fixtures were built from other sources; rebuilding them\n")
        unlink(c(fixture_file(side), fixture_record()))
      }
    }
    if (!file.exists(fixture_file(side))) {
      tree <- if (side == "old") base_tree else root
      status <- system2(file.path(R.home("bin"), "Rscript"),
                        shQuote(c(file.path(here, "fixtures.R"), "build", tree,
                                  side, work)))
      if (status != 0L) stop("fixtures.R build ", side, " failed.")
      if (side == "new") writeLines(fixture_sources(), fixture_record())
    }
  }
  copy_sources(frozen_dir, src[["control"]])
  if (frozen_include) {
    copy_sources(file.path(root, "inst", "stan"), src[["new"]],
                 replace = c(`include/survival_functions.stan` =
                               file.path(frozen_dir, "include",
                                         "survival_functions.stan")))
  }
  build_programs()
  writeLines(rel(c(
    paste("checkout", system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"),
                              stdout = TRUE)),
    paste("base", pin, "loaded from", base_tree,
          "with pkgload::load_all(compile = FALSE)"),
    paste("CmdStan", cmdstanr::cmdstan_version(), cmdstanr::cmdstan_path()),
    paste("make/local:", readLines(file.path(cmdstanr::cmdstan_path(), "make",
                                             "local"), warn = FALSE)),
    "cpp_options: none; stanc_options: none; MAKEFLAGS=-j2",
    paste("machine:", system2("sysctl", c("-n", "machdep.cpu.brand_string"),
                              stdout = TRUE),
          system2("sysctl", c("-n", "hw.ncpu"), stdout = TRUE), "cores"),
    utils::capture.output(utils::sessionInfo())
  )), file.path(results, "session.txt"))
  check_models(read_fixtures("old"), read_fixtures("new"))
}

# ---- fits -------------------------------------------------------------------------

arm_files <- function(arm, old, new) {
  switch(arm,
         old = , base1 = c(exe_of("old", old$model_name), old$json, "old"),
         base2 = c(exe_of("control", old$model_name), old$json, "control"),
         new = c(exe_of("new", new$program), new$json, "new"))
}

read_cmdstan_csv <- function(csv) {
  lines <- readLines(csv)
  time <- function(phase) {
    hit <- regmatches(lines, regexec(sprintf("([0-9.eE+-]+) seconds \\(%s\\)",
                                             phase), lines))
    as.numeric(unlist(lapply(hit[lengths(hit) == 2L], `[`, 2L)))
  }
  body <- lines[!startsWith(lines, "#") & nzchar(lines)]
  d <- data.table::fread(text = body, select = c("n_leapfrog__", "divergent__"))
  list(warmup_s = time("Warm-up"), sampling_s = time("Sampling"), draws = d)
}

run_blocks <- function(name, fixtures, blocks) {
  file <- file.path(results, paste0(name, ".csv"))
  done <- read_if(file)
  if (!is.null(done) && any(done$new_build != new_side)) {
    stop(file, " holds runs of another new build; use --out.")
  }
  # A run is resumed only into runs of the executables it would use now: a
  # rebuilt executable (another program, include or CmdStan) has another key.
  if (!is.null(done)) {
    kept <- unique(done[c("exe_side", "exe", "exe_key")])
    now <- vapply(seq_len(nrow(kept)), function(i) {
      unname(key_of(kept$exe_side[i], kept$exe[i]))
    }, character(1))
    stale <- is.na(now) | now != kept$exe_key
    if (any(stale)) {
      stop(file, " holds runs of executables since rebuilt (",
           paste(unique(paste0(kept$exe_side, "/", kept$exe)[stale]),
                 collapse = ", "),
           "); use a fresh --out.")
    }
  }
  plans <- read_if(file.path(results, "plan.csv"))
  if (!is.null(plans)) plans <- plans[plans$mode != name, , drop = FALSE]
  plan <- data.frame(mode = name, blocks = max(blocks),
                     fixtures = paste(fixtures, collapse = " "),
                     warmup = cfg$iter, sampling = cfg$iter)
  plans <- rbind(plans, plan)
  utils::write.csv(plans, file.path(results, "plan.csv"), row.names = FALSE)
  old <- read_fixtures("old")
  new <- read_fixtures("new")
  stopifnot(all(fixtures %in% names(new)))
  for (f in fixtures) {
    require_current("old", old[[f]]$model_name)
    require_current("control", old[[f]]$model_name)
    require_current("new", new[[f]]$program)
  }
  for (b in blocks) for (f in fixtures) for (p in 1:8) {
    # Only a finished run is skipped; a failed one is tried again.
    if (!is.null(done) && any(done$fixture == f & done$block == b &
                                done$position == p & done$status == "ok")) next
    arm <- block_schedule(b)[p]
    use <- arm_files(arm, old[[f]], new[[f]])
    seed <- 2026L + b
    csv <- file.path(tmp, sprintf("%s-%s-%d-%d.csv", name, f, b, p))
    log <- sub("[.]csv$", ".log", csv)
    load_start <- gate()
    started <- stamp()
    cmd <- c("sample", paste0("num_warmup=", cfg$iter),
             paste0("num_samples=", cfg$iter), "save_warmup=1", "adapt",
             paste0("delta=", cfg$adapt_delta), "data",
             paste0("file=", shQuote(use[[2L]])), "output",
             paste0("file=", shQuote(csv)),
             "refresh=0", "random", paste0("seed=", seed))
    status <- system2(use[[1L]], cmd, stdout = log, stderr = log)
    ended <- stamp()
    load_end <- load_average()
    row <- data.frame(fixture = f, block = b, position = p, arm = arm,
                      seed = seed, warmup_iter = cfg$iter,
                      sampling_iter = cfg$iter, warmup_s = NA_real_,
                      sampling_s = NA_real_, leapfrog_warmup = NA_real_,
                      leapfrog_sampling = NA_real_, divergences = NA_integer_,
                      status = "ok", load_start = load_start,
                      load_end = load_end, started = started, ended = ended,
                      exe = basename(use[[1L]]), exe_side = use[[3L]],
                      exe_key = key_of(use[[3L]], basename(use[[1L]])),
                      new_build = new_side, stringsAsFactors = FALSE)
    r <- if (status == 0L && file.exists(csv)) {
      tryCatch(read_cmdstan_csv(csv), error = function(e) NULL)
    }
    if (is.null(r) || nrow(r$draws) != 2L * cfg$iter ||
          length(r$warmup_s) != 1L || length(r$sampling_s) != 1L) {
      row$status <- sprintf("failed (exit %d)", status)
      file.copy(log, file.path(results, sprintf("failed-%s-%s-%d-%d.log",
                                                name, f, b, p)))
    } else {
      w <- seq_len(cfg$iter)
      row$warmup_s <- r$warmup_s
      row$sampling_s <- r$sampling_s
      row$leapfrog_warmup <- sum(r$draws$n_leapfrog__[w])
      row$leapfrog_sampling <- sum(r$draws$n_leapfrog__[-w])
      row$divergences <- sum(r$draws$divergent__)
    }
    # The smoke run keeps its (short) CSVs, so a run can be checked by hand.
    if (name == "smoke" && file.exists(csv)) {
      dir.create(file.path(out, "csv"), showWarnings = FALSE)
      file.copy(csv, file.path(out, "csv", basename(csv)), overwrite = TRUE)
    }
    unlink(c(csv, log))
    append_row(row, file)
    cat(sprintf("%s %-22s block %d run %d %-5s %s %.1f s, %s steps, load %.2f to %.2f\n",
                name, f, b, p, arm, row$status, row$warmup_s + row$sampling_s,
                row$leapfrog_warmup + row$leapfrog_sampling, load_start,
                load_end))
  }
}

pilot_report <- function() {
  runs <- read_if(file.path(results, "pilot.csv"))
  blocks <- block_table(runs)
  if (is.null(blocks)) return(cat("pilot: no complete block\n"))
  p <- pilot_size(blocks)
  cat(sprintf(paste("pilot: %d complete blocks; s = %.4f (residual SD of the",
                    "block log q; between-fixture SD %.4f) implies B = %d\n"),
              nrow(blocks), p$s, p$tau, p$B))
  if (!is.na(p$B) && p$B > 10L) {
    cat(paste("B is above 10: the fits cannot resolve 3 percent on this",
              "machine in reasonable time. By design section 6.3 the judgment",
              "moves to the fixed point series, the fits run with B = 3 as a",
              "check on gross differences, and the user is told before the",
              "study runs.\n"))
  }
}

# ---- fixed point series --------------------------------------------------------

fixed_series <- function(fixtures) {
  file <- file.path(results, "fixed.csv")
  done <- read_if(file)
  old <- read_fixtures("old")
  new <- read_fixtures("new")
  source(file.path(parity_dir, "layout-reference.R"))
  source(file.path(parity_dir, "survival-reference.R"))
  models <- new.env()
  get_model <- function(side, stem) {
    k <- paste(side, stem)
    if (is.null(models[[k]])) models[[k]] <- open_model(side, stem)
    models[[k]]
  }
  for (f in fixtures) {
    if (!is.null(done) && sum(done$fixture == f) >= 2L * cfg$fixed_reps) next
    fits <- list(old = skeleton(get_model("old", old[[f]]$model_name),
                                old[[f]]$json),
                 new = skeleton(get_model("new", new[[f]]$program),
                                new[[f]]$json))
    u <- rep(0, n_survival_unconstrained(new[[f]]$stan_data))
    for (rep in seq_len(cfg$fixed_reps)) {
      order <- if (rep %% 2L == 1L) c("old", "new") else c("new", "old")
      for (pos in 1:2) {
        side <- order[pos]
        if (!is.null(done) && any(done$fixture == f & done$rep == rep &
                                    done$side == side)) next
        load_start <- gate()
        t0 <- Sys.time()
        for (i in seq_len(cfg$fixed_calls)) fits[[side]]$grad_log_prob(u)
        seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        append_row(data.frame(fixture = f, rep = rep, side = side,
                              position = pos, calls = cfg$fixed_calls,
                              seconds = seconds, load_start = load_start,
                              load_end = load_average(), ended = stamp(),
                              new_build = new_side),
                   file)
      }
    }
    cat(sprintf("fixed %s: %d replicates\n", f, cfg$fixed_reps))
  }
}

# ---- R preparation ------------------------------------------------------------

rprep <- function() {
  file <- file.path(results, "rprep.csv")
  for (rep in seq_len(cfg$rprep_reps)) {
    done <- read_if(file)
    order <- if (rep %% 2L == 1L) c("old", "new") else c("new", "old")
    for (side in order) {
      if (!is.null(done) && any(done$rep == rep & done$side == side)) next
      gate()
      tree <- if (side == "old") base_tree else root
      status <- system2(file.path(R.home("bin"), "Rscript"),
                        shQuote(c(file.path(here, "fixtures.R"), "time", tree,
                                  side, work, rep, file, cfg$rprep_pattern)))
      if (status != 0L) stop("fixtures.R time ", side, " ", rep, " failed.")
    }
    cat(sprintf("rprep replicate %d done\n", rep))
  }
}

# ---- modes ------------------------------------------------------------------------

all_fixtures <- function() names(read_fixtures("new"))
switch(mode,
  prepare = prepare(),
  pilot = {
    run_blocks("pilot", cfg$pilot, seq_len(cfg$pilot_blocks))
    pilot_report()
  },
  study = {
    B <- suppressWarnings(as.integer(args[2L]))
    if (is.na(B) || B < 1L) stop("study needs the number of blocks B.")
    run_blocks("study", all_fixtures(), seq_len(B))
    cat(sprintf("study: %d blocks recorded; next: Rscript judge.R %s\n", B, out))
  },
  fixed = fixed_series(all_fixtures()),
  rprep = rprep(),
  smoke = {
    run_blocks("smoke", cfg$fixtures, 1L)
    fixed_series(cfg$fixtures)
    rprep()
    judge(out)
    cat("smoke: wrote", file.path(out, "RESULTS.md"), "\n")
  }
)
