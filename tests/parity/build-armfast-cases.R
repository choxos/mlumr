#!/usr/bin/env Rscript
# Build the Stan data fixtures for the survival parity gate.
#
# Usage:
#   Rscript tests/parity/build-armfast-cases.R OUTPUT.rds
#
# Every fixture comes from the public route (set_ipd(), set_agd_surv(),
# combine_data(), add_integration(), mlumr()) with the sampler replaced by a
# capture, so the Stan data are exactly what a user's call would send and no
# MCMC runs. A fixture the package refuses aborts the builder; nothing is
# skipped. The gate (armfast-parity-gate.R) reads the result in a process that
# does not load mlumr, because cmdstanr's model methods cannot be loaded next
# to the package's own copy of TBB.
#
# Each case carries the data mlumr(optimization = "armfast") sends (`data`,
# every multiplicity 1), the data mlumr() sends by default, with tied rows
# aggregated (`collapsed`), the map
# from each original comparator row to its retained row (`map`), and what the
# collapse is expected to do (`expect`: "ties", "no_ties" or "all_ties").
#
# The multi-arm fixtures are assembled by hand from a captured single-arm data
# list: set_agd_surv() refuses more than one comparator arm, so they check the
# Stan array code defensively and are not a supported public workflow.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript build-armfast-cases.R OUTPUT.rds")
out_file <- args[[1L]]


script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
source(file.path(dirname(script), "armfast-fixtures.R"))

specs <- list()
add <- function(id, model, distribution, fixture = list(), fit = list()) {
  ties <- fixture$ties %||% "none"
  expect <- switch(ties, none = "no_ties", all = "all_ties", "ties")
  specs[[length(specs) + 1L]] <<- list(id = id, model = model,
                                       distribution = distribution,
                                       fixture = fixture, fit = fit,
                                       expect = expect)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

parametric <- c("exponential", "weibull", "gompertz", "exponential-aft",
                "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma")
for (d in c(parametric, "mspline", "pexp")) {
  for (m in c("spfa", "relaxed")) add(sprintf("%s_%s_base", d, m), m, d)
}
# One baseline shared by both studies instead of the default two strata.
add("weibull_spfa_aux_none", "spfa", "weibull", fit = list(aux_by = "none"))
add("lognormal_relaxed_aux_none", "relaxed", "lognormal", fit = list(aux_by = "none"))
add("mspline_spfa_aux_none", "spfa", "mspline", fit = list(aux_by = "none"))
add("pexp_relaxed_aux_none", "relaxed", "pexp", fit = list(aux_by = "none"))
# Centering and QR controls.
add("weibull_spfa_no_center", "spfa", "weibull", fit = list(center = FALSE))
add("weibull_spfa_qr", "spfa", "weibull", fit = list(qr = TRUE))
add("gengamma_relaxed_qr", "relaxed", "gengamma", fit = list(qr = TRUE))
add("mspline_relaxed_qr", "relaxed", "mspline", fit = list(qr = TRUE))
add("gompertz_spfa_qr_no_center", "spfa", "gompertz",
    fit = list(qr = TRUE, center = FALSE))
# Covariate dimension.
add("exponential_spfa_one_covariate", "spfa", "exponential",
    fixture = list(n_cov = 1))
add("weibull-aft_relaxed_three_covariates", "relaxed", "weibull-aft",
    fixture = list(n_cov = 3))
add("pexp_spfa_three_covariates", "spfa", "pexp", fixture = list(n_cov = 3))
# Censoring statuses and delayed entry.
add("weibull_spfa_mixed_censoring_entry", "spfa", "weibull",
    fixture = list(censoring = "mixed", entry = TRUE))
add("gengamma_relaxed_mixed_censoring_entry", "relaxed", "gengamma",
    fixture = list(censoring = "mixed", entry = TRUE))
add("lognormal_spfa_mixed_censoring", "spfa", "lognormal",
    fixture = list(censoring = "mixed"))
add("loglogistic_relaxed_entry", "relaxed", "loglogistic",
    fixture = list(entry = TRUE))
add("mspline_spfa_mixed_censoring_entry", "spfa", "mspline",
    fixture = list(censoring = "mixed", entry = TRUE))
add("pexp_relaxed_mixed_censoring_entry", "relaxed", "pexp",
    fixture = list(censoring = "mixed", entry = TRUE))
# Integration resolution.
add("weibull_spfa_n_int_64", "spfa", "weibull", fixture = list(n_int = 64))
add("mspline_relaxed_n_int_64", "relaxed", "mspline", fixture = list(n_int = 64))
add("gamma_spfa_n_int_8", "spfa", "gamma", fixture = list(n_int = 8))
# Knot count.
add("mspline_spfa_three_knots", "spfa", "mspline", fit = list(n_knots = 3))
add("pexp_relaxed_ten_knots", "relaxed", "pexp", fit = list(n_knots = 10))
# A comparator prior with its own family and degrees of freedom.
add("weibull_relaxed_comparator_student_t", "relaxed", "weibull",
    fit = list(prior_beta_comparator = prior_student_t(df = 4, mean = 0, sd = 1)))
add("mspline_relaxed_comparator_student_t", "relaxed", "mspline",
    fit = list(prior_beta_comparator = prior_student_t(df = 3, mean = 0.1, sd = 0.8)))
# A larger fixture.
add("weibull_spfa_larger", "spfa", "weibull",
    fixture = list(n_ipd = 150, n_agd = 300))

# Tied comparator times: one case per program, then what the row key must
# respect (status, interval bound and entry time, adjacent doubles, row order)
# and the two extremes of the collapse.
tied <- list(ties = "moderate")
add("weibull_spfa_tied", "spfa", "weibull", fixture = tied)
add("weibull_relaxed_tied", "relaxed", "weibull", fixture = tied)
add("mspline_spfa_tied", "spfa", "mspline", fixture = tied)
add("mspline_relaxed_tied", "relaxed", "mspline", fixture = tied)
add("gengamma_relaxed_tied", "relaxed", "gengamma", fixture = tied)
add("pexp_relaxed_tied", "relaxed", "pexp", fixture = tied)
add("weibull_relaxed_tied_heavy", "relaxed", "weibull",
    fixture = list(ties = "heavy"))
# Every row identical: one retained row, the smallest array Stan can receive.
add("weibull_spfa_all_tied", "spfa", "weibull", fixture = list(ties = "all"))
add("mspline_spfa_all_tied", "spfa", "mspline", fixture = list(ties = "all"))
add("weibull_spfa_tied_sorted", "spfa", "weibull",
    fixture = list(ties = "moderate", order = "sorted"))
add("mspline_relaxed_tied_shuffled", "relaxed", "mspline",
    fixture = list(ties = "moderate", order = "shuffled"))
add("weibull_spfa_tied_adjacent", "spfa", "weibull",
    fixture = list(ties = "moderate", adjacent = 6L))
add("lognormal_relaxed_tied_adjacent", "relaxed", "lognormal",
    fixture = list(ties = "heavy", adjacent = 10L))
add("weibull_spfa_tied_mixed_censoring_entry", "spfa", "weibull",
    fixture = list(ties = "moderate", censoring = "mixed", entry = TRUE))
add("gengamma_relaxed_tied_mixed_censoring_entry", "relaxed", "gengamma",
    fixture = list(ties = "moderate", censoring = "mixed", entry = TRUE))
add("mspline_spfa_tied_mixed_censoring_entry", "spfa", "mspline",
    fixture = list(ties = "moderate", censoring = "mixed", entry = TRUE))
add("pexp_relaxed_tied_mixed_censoring_entry", "relaxed", "pexp",
    fixture = list(ties = "heavy", censoring = "mixed", entry = TRUE))
add("weibull_spfa_tied_qr", "spfa", "weibull", fixture = tied,
    fit = list(qr = TRUE))
add("mspline_relaxed_tied_qr", "relaxed", "mspline", fixture = tied,
    fit = list(qr = TRUE))
add("weibull_spfa_tied_larger", "spfa", "weibull",
    fixture = list(ties = "heavy", n_ipd = 150, n_agd = 300))

row_fields <- c("agd_time", "agd_start_time", "agd_delay_time", "agd_status",
                "agd_arm", "b_agd", "ib_agd", "ib_agd_start", "ib_agd_delay")
strip_attributes <- function(x) {
  attributes(x) <- attributes(x)["names"]
  x
}
drop_1d <- function(v) if (length(dim(v)) == 1L) as.vector(v) else v

# Attach the collapsed data and the row map to a case, and check what the
# collapse did against the original rows. `sent` is what mlumr(), with tie aggregation,
# handed to the sampler, when the case came through the public route.
add_collapse <- function(case, sent = NULL) {
  sd <- case$data
  stopifnot(identical(sd$agd_count, rep.int(1L, sd$n_agd)))
  prepared <- mlumr:::.tieagg_collapse_survival(sd[names(sd) != "agd_count"])
  collapsed <- strip_attributes(prepared)
  # With one retained row mlumr() sends the per-row fields as one-dimensional
  # arrays; the values must be the helper's either way.
  if (!is.null(sent)) {
    stopifnot(identical(lapply(sent, drop_1d), lapply(collapsed, drop_1d)))
  }
  map <- attr(prepared, "tieagg_map")
  n_original <- sd$n_agd
  n_retained <- collapsed$n_agd
  stopifnot(length(map) == n_original, sum(collapsed$agd_count) == n_original,
            identical(collapsed$agd_count, tabulate(map, n_retained)),
            identical(collapsed[setdiff(names(sd), c(row_fields, "n_agd",
                                                     "agd_count"))],
                      sd[setdiff(names(sd), c(row_fields, "n_agd",
                                              "agd_count"))]))
  # The map restores every per-row field of the original data exactly.
  for (f in intersect(row_fields, names(sd))) {
    restored <- if (is.matrix(sd[[f]])) {
      collapsed[[f]][map, , drop = FALSE]
    } else {
      collapsed[[f]][map]
    }
    stopifnot(identical(unname(restored), unname(sd[[f]])))
  }
  if (case$expect == "no_ties") {
    stopifnot(n_retained == n_original)
  } else if (case$expect == "all_ties") {
    stopifnot(n_retained == length(unique(sd$agd_arm)),
              all(collapsed$agd_count >= 2L))
  } else {
    stopifnot(n_retained < n_original, any(collapsed$agd_count > 1L))
  }
  for (i in seq_len(case$fixture$adjacent %||% 0L)) {
    stopifnot(sd$agd_time[2L * i] == next_double(sd$agd_time[2L * i - 1L]),
              map[2L * i] != map[2L * i - 1L])
  }
  # The gate gets what was sent, when the case came through mlumr().
  case$collapsed <- if (is.null(sent)) collapsed else sent
  case$map <- map
  case
}

cases <- vector("list", length(specs))
for (i in seq_along(specs)) {
  s <- specs[[i]]
  fixture <- c(list(seed = 2026 + i), s$fixture)
  dat <- do.call(make_data, fixture)
  cond <- do.call(capture_stan_data, c(
    list(dat = dat, model = s$model, distribution = s$distribution,
         optimization = "armfast"), s$fit))
  sd <- cond$stan_data
  # mlumr()'s default, "all".
  sent <- do.call(capture_stan_data, c(
    list(dat = dat, model = s$model, distribution = s$distribution), s$fit))$stan_data
  # The gate sets the reuse flag itself and runs each case under both values.
  stopifnot(sd$n_agd_rows == 1L, identical(sd$reuse_arm_eta, 1L))
  if (identical(s$fixture$censoring, "mixed")) {
    stopifnot(all(0:3 %in% sd$ipd_status), all(0:3 %in% sd$agd_status))
  }
  if (isTRUE(s$fixture$entry)) {
    stopifnot(any(sd$ipd_delay_time > 0), any(sd$agd_delay_time > 0))
  }
  cases[[i]] <- add_collapse(
    list(id = s$id, stem = cond$model_name, model = s$model,
         distribution = s$distribution, fixture = fixture, fit = s$fit,
         arms = 1L, expect = s$expect, data = sd),
    sent = sent)
  cat(sprintf("%-44s %-32s n_ipd=%3d n_agd=%3d distinct=%3d n_int=%2d qr=%d strata=%d\n",
              s$id, cond$model_name, sd$n_ipd, sd$n_agd,
              cases[[i]]$collapsed$n_agd, sd$n_int, sd$qr, sd$n_strata))
}

ids <- vapply(cases, `[[`, character(1), "id")
for (base in c("weibull_spfa_base", "weibull_relaxed_base",
               "mspline_spfa_base", "mspline_relaxed_base",
               "weibull_spfa_tied", "weibull_relaxed_tied",
               "mspline_spfa_tied", "mspline_relaxed_tied")) {
  src <- cases[[match(base, ids)]]
  multi <- src
  multi$id <- paste0(base, "_multiarm_defensive")
  multi$arms <- 3L
  multi$data <- make_multi_arm(src$data)
  multi <- add_collapse(multi)
  if (multi$expect == "ties") {
    # Equal (time, status) in different arms must exist and must stay apart.
    sd <- multi$data
    same <- paste(sd$agd_time, sd$agd_status)
    cross <- tapply(sd$agd_arm, same, function(a) length(unique(a)) > 1L)
    stopifnot(any(cross))
    for (key in names(cross)[cross]) {
      rows <- which(same == key)
      stopifnot(length(unique(multi$map[rows])) ==
                  length(unique(sd$agd_arm[rows])))
    }
  }
  cases[[length(cases) + 1L]] <- multi
  cat(sprintf("%-44s %-32s three interleaved arms, %s rows each, distinct=%d\n",
              multi$id, multi$stem,
              paste(tabulate(multi$data$agd_arm), collapse = "/"),
              multi$collapsed$n_agd))
}

stopifnot(!anyDuplicated(vapply(cases, `[[`, character(1), "id")))
# Record which source tree built the fixtures: armfast-fixtures.R loads the
# checkout this script sits in, so its commit and whether it had local edits.
root <- normalizePath(file.path(dirname(script), "..", ".."))
git_head <- tryCatch(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"),
                             stdout = TRUE), error = function(e) NA_character_)
git_dirty <- tryCatch(length(system2("git", c("-C", shQuote(root), "status",
                                              "--porcelain"), stdout = TRUE)) > 0,
                      error = function(e) NA)
meta <- list(created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
             mlumr_version = as.character(utils::packageVersion("mlumr")),
             source_root = root, git_head = git_head, git_dirty = git_dirty,
             r_version = R.version.string,
             n_cases = length(cases))
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(meta = meta, cases = cases), out_file)
cat(sprintf("Wrote %d cases to %s (mlumr %s, %s%s)\n", length(cases), out_file,
            meta$mlumr_version, git_head,
            if (isTRUE(git_dirty)) ", with local edits" else ""))
