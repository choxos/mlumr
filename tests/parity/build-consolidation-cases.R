#!/usr/bin/env Rscript
# Build the Stan data fixtures for the survival consolidation gate.
#
# Usage:
#   Rscript tests/parity/build-consolidation-cases.R OUTPUT.rds
#
# Every fixture is the data a two-treatment call sends to the sampler,
# captured from the public route (set_ipd(), set_agd_surv(), combine_data(),
# add_integration(), mlumr()) with the sampler replaced by a capture, through
# the simulators of reuse-fixtures.R. A fixture the package refuses aborts the
# builder; nothing is skipped. Three groups:
#
# * core: the eleven distributions, SPFA and relaxed, a baseline shape per
#   study (`aux_by = ".study"`) and one shared (`"none"`): 44 cases. The
#   generalized gamma cases give the second shape its own prior, and the
#   relaxed cases with a shape per study a comparator slope prior of its own,
#   so that a prior read from the wrong field shows.
# * paths: for the Weibull, lognormal, gamma, generalized gamma, M-spline and
#   piecewise exponential baselines, tied comparator times collapsed to rows
#   with multiplicities (the default) and kept row by row with the arm
#   predictor recomputed per row (`optimization = "none"`), QR with and
#   without centering, all four censoring statuses with delayed entry in both
#   sources, one or three covariates, and three comparator arms of unequal
#   sizes with different covariate distributions (assembled from a captured
#   list by make_multi_arm(): mlumr() refuses several comparator arms): 36
#   cases. Five more give the exponential, Gompertz, exponential AFT, Weibull
#   AFT and log-logistic distributions all four statuses with delayed entry.
# * extremes: gamma and generalized gamma shapes on both sides of 500, where
#   the programs move to their functions for large shapes, and generalized
#   gamma second shapes of 1e3, 1e4 and 1e5; a
#   lognormal far tail (times multiplied by 1e4); a Gompertz with long follow
#   up (times multiplied by 10) at shapes whose cumulative hazard reaches
#   exp(690): 8 cases.
#
# Each case carries the unconstrained points the gate evaluates, fixed here:
# the origin, three draws from N(0, 1), two from N(0, 4), and two with every
# shape coordinate at +4 and at -4 and the rest at zero. A point is usable
# where the model's log density and every generated quantity are finite and
# the log density is at most 1e6 in size: the gate's relative tolerance would
# hide every term below 1e-10 of a larger one, the priors and most rows among
# them. Any point but the origin that is not usable is halved until it is, at
# most four times, and the case records the factor. In the extremes group the
# bound does not apply, and the shape points that group adds keep their
# designed values and need only be finite.
#
# The gate (survival-consolidation-gate.R) reads the result in a process that
# does not load mlumr, because cmdstanr's model methods cannot be loaded next
# to the package's own copy of TBB.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript build-consolidation-cases.R OUTPUT.rds")
}
out_file <- args[[1L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
source(file.path(parity_dir, "reuse-fixtures.R"))
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "survival-reference.R"))

registry <- new.env()
registry$specs <- list()
add <- function(id, group, model, distribution, fixture = list(),
                fit = list(), arms = 1L, time_scale = 1, shape_points = NULL) {
  spec <- list(id = id, group = group, model = model,
               distribution = distribution, fixture = fixture, fit = fit,
               arms = arms, time_scale = time_scale,
               shape_points = shape_points)
  registry$specs[[length(registry$specs) + 1L]] <- spec
}
parametric <- c("exponential", "weibull", "gompertz", "exponential-aft",
                "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma")
own_aux2_prior <- list(prior_aux2 = prior_student_t(df = 4, mean = 0.5, sd = 1.5))
gengamma_fit <- function(d) if (d == "gengamma") own_aux2_prior else list()

# ---- core --------------------------------------------------------------------

for (d in c(parametric, "mspline", "pexp")) {
  for (m in c("spfa", "relaxed")) {
    for (by in c("study", "none")) {
      fit <- c(list(aux_by = if (by == "study") ".study" else "none"),
               gengamma_fit(d))
      if (m == "relaxed" && by == "study") {
        fit$prior_beta_comparator <- prior_student_t(df = 4, mean = 0.1, sd = 1.5)
      }
      add(sprintf("%s_%s_%s", d, m, by), "core", m, d, fit = fit)
    }
  }
}

# ---- paths -------------------------------------------------------------------

path_models <- c(weibull = "spfa", lognormal = "relaxed", gamma = "spfa",
                 gengamma = "relaxed", mspline = "spfa", pexp = "relaxed")
for (d in names(path_models)) {
  m <- path_models[[d]]
  stem <- paste0(d, "_", m)
  base <- gengamma_fit(d)
  tied <- list(ties = "moderate", seed = 3001L)
  add(paste0(stem, "_tied"), "paths", m, d, fixture = tied, fit = base)
  add(paste0(stem, "_tied_kept"), "paths", m, d, fixture = tied,
      fit = c(base, list(optimization = "none")))
  centered <- d %in% c("lognormal", "gengamma", "pexp")
  add(paste0(stem, if (centered) "_qr" else "_qr_no_center"), "paths", m, d,
      fit = c(base, list(qr = TRUE, center = centered)))
  add(paste0(stem, "_mixed_entry"), "paths", m, d,
      fixture = list(censoring = "mixed", entry = TRUE), fit = base)
  n_cov <- if (centered) 3L else 1L
  add(sprintf("%s_%s_covariate%s", stem, if (n_cov == 1L) "one" else "three",
              if (n_cov == 1L) "" else "s"),
      "paths", m, d, fixture = list(n_cov = n_cov), fit = base)
  add(paste0(stem, "_three_arms"), "paths", m, d,
      fit = c(base, list(aux_by = "none", optimization = "reuse")), arms = 3L)
}

# ---- extremes ----------------------------------------------------------------

for (m in c("spfa", "relaxed")) {
  around_500 <- log(c(480, 520))
  add(paste0("gamma_", m, "_shape_500"), "extremes", m, "gamma",
      shape_points = list(aux = around_500))
  # The generalized gamma also at second shapes of 1e3, 1e4 and 1e5, where
  # its incomplete gamma argument sits near the shape.
  add(paste0("gengamma_", m, "_shape_500"), "extremes", m, "gengamma",
      fit = own_aux2_prior,
      shape_points = list(aux = numeric(5),
                          aux2 = c(around_500, log(c(1e3, 1e4, 1e5)))))
  add(paste0("lognormal_", m, "_far_tail"), "extremes", m, "lognormal",
      time_scale = 1e4, shape_points = list(aux = log(c(0.2, 0.5))))
  # The Gompertz shapes are set from the largest time once it is known.
  add(paste0("gompertz_", m, "_long_follow_up"), "extremes", m, "gompertz",
      time_scale = 10, shape_points = list(aux_times_max = c(600, 690)))
}

# ---- entry for the remaining distributions -----------------------------------

# The four censoring statuses with delayed entry for the parametric
# distributions the paths group leaves out, whose closed-form cumulative hazard
# and log-logistic interval routes no other case reaches. Registered last, so
# the seeds of the cases above are unchanged.
entry_models <- c(exponential = "relaxed", gompertz = "spfa",
                  `exponential-aft` = "spfa", `weibull-aft` = "relaxed",
                  loglogistic = "spfa")
for (d in names(entry_models)) {
  m <- entry_models[[d]]
  add(sprintf("%s_%s_mixed_entry", d, m), "paths", m, d,
      fixture = list(censoring = "mixed", entry = TRUE))
}

# ---- building ----------------------------------------------------------------

time_fields <- c("ipd_time", "ipd_start_time", "ipd_delay_time", "agd_time",
                 "agd_start_time", "agd_delay_time", "pred_times",
                 "rmst_grid_times")
scale_times <- function(sd, f) {
  for (field in time_fields) sd[[field]] <- sd[[field]] * f
  sd
}

shape_coordinates <- function(sd) {
  sd <- survival_layout(sd)
  sd$nB + seq_len(sum(shape_sizes(sd)))
}
finite_at <- function(sd, u, bound = Inf) {
  lp <- tryCatch(survival_lp(sd, u), error = function(e) NA_real_)
  if (!is.finite(lp) || abs(lp) > bound) return(FALSE)
  out <- tryCatch(unlist(two_treatment_outputs(sd, u)), error = function(e) NA)
  all(is.finite(out))
}

# The gate's points for one case, named, and the factor each point was
# scaled by.
case_points <- function(sd, spec) {
  n <- n_survival_unconstrained(sd)
  shape <- shape_coordinates(sd)
  # The extremes test the numerics far out, where the log density is large
  # by design.
  bound <- if (spec$group == "extremes") Inf else 1e6
  draw <- function() {
    list(origin = numeric(n),
         normal_1 = stats::rnorm(n), normal_2 = stats::rnorm(n),
         normal_3 = stats::rnorm(n),
         wide_1 = stats::rnorm(n, sd = 2), wide_2 = stats::rnorm(n, sd = 2))
  }
  pts <- withr::with_seed(2026, draw())
  pts$shapes_plus <- replace(numeric(n), shape, 4)
  pts$shapes_minus <- replace(numeric(n), shape, -4)
  scale <- stats::setNames(rep(1, length(pts)), names(pts))
  for (nm in names(pts)) {
    while (!finite_at(sd, pts[[nm]] * scale[[nm]], bound)) {
      if (nm == "origin" || scale[[nm]] < 0.1) {
        stop(spec$id, ": the model is not usable at point ", nm, ".")
      }
      scale[[nm]] <- scale[[nm]] / 2
    }
    pts[[nm]] <- pts[[nm]] * scale[[nm]]
  }
  sp <- spec$shape_points
  if (!is.null(sp)) {
    g <- survival_layout(sd)$n_aux_group
    if (!is.null(sp$aux_times_max)) {
      sp <- list(aux = log(sp$aux_times_max / max(sd$ipd_time, sd$agd_time)))
    }
    for (k in seq_along(sp[[1L]])) {
      # Shape coordinates by group: the first shape, then the second.
      u <- replace(numeric(n), shape,
                   unlist(lapply(sp, function(v) rep(v[[k]], g))))
      nm <- sprintf("extreme_%d", k)
      if (!finite_at(sd, u)) stop(spec$id, ": the model is not finite at ", nm)
      pts[[nm]] <- u
      scale[[nm]] <- 1
    }
  }
  list(points = pts, scale = scale)
}

specs <- registry$specs
cases <- list()
for (i in seq_along(specs)) {
  s <- specs[[i]]
  fixture <- utils::modifyList(list(seed = 2026L + i), s$fixture)
  dat <- do.call(make_data, fixture)
  call_args <- c(list(dat = dat, model = s$model,
                      distribution = s$distribution), s$fit)
  cond <- do.call(capture_stan_data, call_args)
  sd <- cond$stan_data
  if (s$arms > 1L) sd <- make_multi_arm(sd, s$arms)
  if (s$time_scale != 1) sd <- scale_times(sd, s$time_scale)
  # What each path is for must hold in its data.
  opt <- s$fit$optimization %||% "all"
  strata <- if (identical(s$fit$aux_by, "none")) 1L else 2L
  reuse <- if (opt == "none") 0L else 1L
  stopifnot(sd$n_strata == strata, sd$reuse_arm_eta == reuse,
            sd$n_agd_rows == s$arms, sd$qr == isTRUE(s$fit$qr))
  if (identical(s$fixture$ties, "moderate")) {
    if (opt == "none") {
      stopifnot(all(sd$agd_count == 1L), anyDuplicated(sd$agd_time) > 0L)
    } else {
      stopifnot(any(sd$agd_count > 1L))
    }
  }
  if (identical(s$fixture$censoring, "mixed")) {
    stopifnot(all(0:3 %in% sd$ipd_status), all(0:3 %in% sd$agd_status),
              any(sd$ipd_delay_time > 0), any(sd$agd_delay_time > 0))
  }
  if (s$distribution == "gengamma") {
    stopifnot(sd$prior_aux2_location != sd$prior_aux_location)
  }
  pts <- case_points(sd, s)
  cases[[s$id]] <- list(id = s$id, group = s$group, stem = cond$model_name,
                        model = s$model, distribution = s$distribution,
                        fixture = fixture, fit = s$fit, data = sd,
                        points = pts$points, scale = pts$scale)
  moved <- pts$scale[pts$scale != 1]
  note <- ""
  if (length(moved)) {
    note <- paste0(" scaled ",
                   paste(names(moved), moved, sep = " x", collapse = ", "))
  }
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d strata=%d qr=%d%s\n",
              s$id, cond$model_name, sd$n_ipd, sd$n_agd, sd$n_agd_rows,
              sd$n_strata, sd$qr, note))
}

root <- normalizePath(file.path(parity_dir, "..", ".."))
git <- function(...) {
  tryCatch(system2("git", c("-C", shQuote(root), ...), stdout = TRUE),
           error = function(e) NA_character_)
}
meta <- list(created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
             mlumr_version = as.character(utils::packageVersion("mlumr")),
             source_root = root, git_head = git("rev-parse", "HEAD"),
             git_dirty = length(git("status", "--porcelain")) > 0,
             r_version = R.version.string, n_cases = length(cases))
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(meta = meta, cases = cases), out_file)
cat(sprintf("Wrote %d cases to %s (%s)\n", length(cases), out_file,
            meta$git_head))
