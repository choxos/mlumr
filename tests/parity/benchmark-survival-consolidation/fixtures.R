#!/usr/bin/env Rscript
# Fixtures of the survival timing study, and the R preparation timing. This is
# the only script of the study that loads mlumr; timing.R runs it in a child
# process, once per source tree.
#
# Usage (timing.R calls it; a direct call is for checking):
#   Rscript fixtures.R build TREE SIDE WORK
#   Rscript fixtures.R time  TREE SIDE WORK REP CSV [PATTERN]
#
# TREE is a source tree of mlumr: the frozen base (an extract of the commit
# whose programs are in tests/parity/survival-consolidation-baseline-<pin>/)
# for SIDE "old", this checkout for SIDE "new". The tree is loaded with
# pkgload::load_all(compile = FALSE), so nothing is compiled; the package's
# sampler is replaced by the capture of that tree's
# tests/parity/reuse-fixtures.R, whose simulators (make_data()) build the
# data through the public route: set_ipd(), set_agd_surv(), combine_data(),
# add_integration(), mlumr(). The top-level load_all() of reuse-fixtures.R is
# not evaluated (this script has loaded the tree already).
#
# build: the Stan data of every fixture, as mlumr() of TREE sends them, in
#   WORK/fixtures/SIDE/<fixture>.json and, with the program each was sent to,
#   WORK/fixtures/SIDE.rds.
# time: one replicate of the R preparation time: each fixture's mlumr() call
#   up to the sampler (the capture), once untimed and then once timed, in
#   seconds of elapsed time; one row per fixture appended to CSV. The data
#   are integrated before the timed call, as a user's would be.
#
# The 26 fixtures of design section 6.2: eleven distributions by SPFA and
# relaxed, then the Weibull and the M-spline with one shape for both studies
# (`aux_by = "none"`), the Weibull with delayed entry, and the piecewise
# exponential with interval censoring (the simulator's mixed pattern: events,
# right, left and interval censored rows). The last four are SPFA. Every
# fixture is simulated with seed 2026: 300 patients, 300 pseudo-individuals
# in one comparator arm, two covariates, 64 integration points, and an RMST
# horizon of 3 on both sides.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || !args[[1L]] %in% c("build", "time")) {
  stop("Usage: Rscript fixtures.R build TREE SIDE WORK | ",
       "time TREE SIDE WORK REP CSV [PATTERN]")
}
mode <- args[[1L]]
tree <- normalizePath(args[[2L]], mustWork = TRUE)
side <- args[[3L]]
work <- args[[4L]]

suppressMessages(pkgload::load_all(tree, compile = FALSE, quiet = TRUE))
helpers <- parse(file.path(tree, "tests", "parity", "reuse-fixtures.R"))
loads <- vapply(helpers, function(e) {
  is.call(e) && identical(e[[1L]], quote(pkgload::load_all))
}, logical(1))
stopifnot(sum(loads) == 1L)
for (e in helpers[!loads]) eval(e, globalenv())

fixtures <- local({
  dists <- c("exponential", "weibull", "gompertz", "exponential-aft",
             "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma",
             "mspline", "pexp")
  core <- expand.grid(model = c("spfa", "relaxed"), distribution = dists,
                      stringsAsFactors = FALSE)
  out <- lapply(seq_len(nrow(core)), function(i) {
    list(distribution = core$distribution[i], model = core$model[i])
  })
  names(out) <- sprintf("%s_%s", gsub("-", "_", core$distribution), core$model)
  c(out, list(
    weibull_spfa_none = list(distribution = "weibull", model = "spfa",
                             aux_by = "none"),
    mspline_spfa_none = list(distribution = "mspline", model = "spfa",
                             aux_by = "none"),
    weibull_spfa_entry = list(distribution = "weibull", model = "spfa",
                              entry = TRUE),
    pexp_spfa_interval = list(distribution = "pexp", model = "spfa",
                              censoring = "mixed")
  ))
})
stopifnot(length(fixtures) == 26L)
if (mode == "time" && length(args) >= 7L) {
  fixtures <- fixtures[grepl(args[[7L]], names(fixtures))]
}

# One data set per simulation setting, shared by the fixtures that fit it.
data_key <- function(f) {
  paste(f$censoring %||% "right", isTRUE(f$entry))
}
data_sets <- list()
for (f in fixtures) {
  key <- data_key(f)
  if (is.null(data_sets[[key]])) {
    data_sets[[key]] <- make_data(seed = 2026, n_ipd = 300, n_agd = 300,
                                  n_cov = 2, n_int = 64,
                                  censoring = f$censoring %||% "right",
                                  entry = isTRUE(f$entry))
  }
}
# The RMST horizon is given: its default moved between the base and the
# candidate (one default for every method), and the estimands of the two
# sides would otherwise be taken over different grids.
fit_args <- function(f) {
  c(list(distribution = f$distribution, model = f$model, rmst_horizon = 3),
    if (!is.null(f$aux_by)) list(aux_by = f$aux_by))
}

if (mode == "build") {
  dir <- file.path(work, "fixtures", side)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- lapply(names(fixtures), function(name) {
    f <- fixtures[[name]]
    cap <- do.call(capture_stan_data, c(list(data_sets[[data_key(f)]]),
                                        fit_args(f)))
    json <- file.path(dir, paste0(name, ".json"))
    cmdstanr::write_stan_json(cap$stan_data, json)
    stopifnot(cap$stan_data$n_ipd == 300L, cap$stan_data$n_int == 64L)
    # The base's capture names the program it sends to; the candidate's
    # names that program `program` and the two-treatment program it
    # replaces `model_name`.
    list(stan_data = cap$stan_data, model_name = cap$model_name,
         program = cap$program %||% cap$model_name, json = json,
         spec = f)
  })
  names(out) <- names(fixtures)
  saveRDS(out, file.path(work, "fixtures", paste0(side, ".rds")))
  cat(sprintf("%s: %d fixtures from %s\n", side, length(out), tree))
} else {
  rep <- as.integer(args[[5L]])
  csv <- args[[6L]]
  # load_average() from this checkout: the base tree's copy predates it.
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                     value = TRUE))
  source(file.path(dirname(dirname(normalizePath(script))), "reuse-cmdstan.R"))
  load_start <- load_average()
  call_mlumr <- function(f) {
    call_args <- c(list(data_sets[[data_key(f)]]), fit_args(f),
                   list(chains = 1, iter = 2, warmup = 1, refresh = 0,
                        verbose = FALSE, seed = 2026))
    res <- tryCatch(suppressWarnings(do.call(mlumr, call_args)),
                    reuse_capture = function(cond) cond)
    if (!inherits(res, "reuse_capture")) stop("mlumr() did not reach the sampler.")
  }
  for (f in fixtures) call_mlumr(f)
  seconds <- vapply(fixtures, function(f) {
    t0 <- Sys.time()
    call_mlumr(f)
    as.numeric(difftime(Sys.time(), t0, units = "secs"))
  }, numeric(1))
  rows <- data.frame(side = side, rep = rep, fixture = names(fixtures),
                     seconds = unname(seconds), load_start = load_start,
                     load_end = load_average(),
                     ended = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                     stringsAsFactors = FALSE)
  utils::write.table(rows, csv, sep = ",", append = file.exists(csv),
                     col.names = !file.exists(csv), row.names = FALSE)
}
