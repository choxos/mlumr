# Layouts of every family for the invariance of the identification verdicts
# to an affine change of the covariates: the same data with each covariate
# moved by `shift` and multiplied by `scale` (patients, aggregate means and
# SDs, subgroup thresholds and integration points alike).

.aff_cats <- c("k1", "k2", "k3", "k4")

# The aggregate rows of a layout before the change: treatment, study,
# subgroup, the means and SDs of x and z, and outcome numbers.
.aff_rows <- function(variant) {
  base <- function(trt, study, xm, zm, sub = NA_character_) {
    data.frame(trt = trt, study = study, sub = sub, x_mean = xm, x_sd = 1,
               z_mean = zm, z_sd = 1, stringsAsFactors = FALSE)
  }
  switch(
    variant,
    one = base("C", "S3", 0.3, -0.2),
    two = base("C", "S3", c(0.13, 0.71), c(-0.37, 0.29)),
    strata = base("C", "S3", c(-0.6, 0.1, 0.8), c(0.2, -0.3, 0.4)),
    joint = {
      r <- base("C", "S3", c(0.2, NA, NA, NA, NA), c(-0.1, NA, NA, NA, NA),
                sub = c(NA, "x < T", "x >= T", "z < T", "z >= T"))
      r$x_sd[-1L] <- NA
      r$z_sd[-1L] <- NA
      r
    },
    none = base(rep(c("A", "B", "C"), each = 2L), paste0("S", 1:6),
                c(-0.4, 0.3, 0.1, 0.6, -0.2, 0.5),
                c(0.3, -0.5, 0.45, -0.25, 0.6, -0.35)),
    none_strata = base(c("A", "A", "A", "A", "B", "B", "C", "C"),
                       c("S1", "S1", "S1", "S2", "S3", "S4", "S5", "S6"),
                       c(-1, -0.3, 0.4, 0.3, 0.1, 0.6, -0.2, 0.5),
                       c(0.2, 0.5, -0.3, -0.5, 0.45, -0.25, 0.6, -0.35))
  )
}

# The data of one layout under the change.
.aff_data <- function(family, variant, shift = 0, scale = 1, seed = 2026,
                      covs = c("x", "z")) {
  set.seed(seed)
  move <- function(v) shift + scale * v
  rows <- .aff_rows(variant)
  k <- nrow(rows)
  rows$x_mean <- move(rows$x_mean)
  rows$z_mean <- move(rows$z_mean)
  rows$x_sd <- scale * rows$x_sd
  rows$z_sd <- scale * rows$z_sd
  rows$sub <- gsub("T", sprintf("%.17g", shift), rows$sub, fixed = TRUE)
  rows$n <- 100 + 10 * seq_len(k)
  rows$r <- 30 + 7 * seq_len(k)
  rows$E <- 150 + 5 * seq_len(k)
  rows$m <- 1 + seq_len(k) / 10
  rows$se <- 0.2
  if (variant == "joint") {
    rows$n <- c(200, 90, 110, 120, 80)
    rows$r <- c(80, 30, 50, 45, 35)
    rows$E <- c(300, 135, 165, 180, 120)
  }
  counts <- matrix(c(12, 15, 9, 14) + seq_len(k) - 1L, k, 4L, byrow = TRUE)
  if (variant == "joint") {
    counts <- rbind(c(50, 60, 40, 50), c(20, 25, 25, 20), c(30, 35, 15, 30),
                    c(30, 35, 25, 30), c(20, 25, 15, 20))
  }
  rows[paste0("c", 1:4)] <- as.data.frame(counts)
  agd_args <- function(d) {
    a <- list(d, "trt", family = family, cov_means = paste0(covs, "_mean"),
              cov_sds = paste0(covs, "_sd"), study = "study")
    if (any(!is.na(d$sub))) {
      a$subgroup <- "sub"
      a$subgroup_method <- "joint"
    }
    c(a, switch(
      family,
      binomial = list(outcome_n = "n", outcome_r = "r"),
      poisson = , negbinomial = list(outcome_n = "n", outcome_r = "r",
                                     outcome_E = "E"),
      normal = list(outcome_n = "n", outcome_mean = "m", outcome_se = "se"),
      ordered = list(outcome_r = paste0("c", 1:4), categories = .aff_cats)
    ))
  }
  agd <- lapply(split(rows, factor(rows$study, unique(rows$study))),
                function(d) do.call(set_agd, agd_args(d)))
  ipd <- NULL
  if (!startsWith(variant, "none")) {
    n <- 40L
    frame <- data.frame(trt = rep(c("A", "B"), each = n),
                        study = rep(c("S1", "S2"), each = n),
                        x = move(stats::rnorm(2L * n)),
                        z = move(stats::rnorm(2L * n)), E = 1)
    frame$y <- switch(
      family,
      binomial = stats::rbinom(2L * n, 1L, 0.5),
      poisson = , negbinomial = stats::rpois(2L * n, 2),
      normal = stats::rnorm(2L * n),
      ordered = .aff_cats[c(1:4, sample(4L, 2L * n - 4L, TRUE))]
    )
    ipd <- switch(
      family,
      poisson = , negbinomial = set_ipd(frame, "trt", "y", covs,
                                        family = family, study = "study",
                                        exposure = "E"),
      ordered = set_ipd(frame, "trt", "y", covs, family = "ordered",
                        study = "study", categories = .aff_cats),
      set_ipd(frame, "trt", "y", covs, family = family, study = "study")
    )
  }
  dat <- suppressMessages(if (is.null(ipd)) {
    combine_data(agd = unname(agd))
  } else {
    combine_data(ipd, unname(agd))
  })
  ds <- list(x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
             z = distr(stats::qnorm, mean = z_mean, sd = z_sd))[covs]
  suppressWarnings(suppressMessages(do.call(add_integration, c(
    list(dat, n_int = 32L, verbose = FALSE), ds
  ))))
}

# The layouts: every family, with and without patients, strata and joint
# arms, the models and intercepts that give each finding.
.aff_specs <- function() {
  fams <- c("ordered", "binomial", "poisson", "negbinomial", "normal")
  cases <- list(
    list(variant = "one", model = "relaxed", intercepts = "study"),
    list(variant = "one", model = "relaxed", intercepts = "study",
         covs = "x"),
    list(variant = "two", model = "relaxed", intercepts = "treatment"),
    list(variant = "two", model = "spfa", intercepts = "study"),
    list(variant = "strata", model = "relaxed", intercepts = "study"),
    list(variant = "joint", model = "relaxed", intercepts = "study"),
    list(variant = "none", model = "relaxed", intercepts = "treatment"),
    list(variant = "none_strata", model = "relaxed", intercepts = "treatment")
  )
  out <- list()
  for (f in fams) for (cs in cases) {
    cs$family <- f
    out[[paste(f, cs$variant, paste(cs$covs %||% c("x", "z"), collapse = ""),
               cs$model, cs$intercepts)]] <- cs
  }
  out
}

# A condition as a finding: the kind of refusal, with numbers removed.
.aff_condition <- function(e) {
  msg <- conditionMessage(e)
  kind <- if (grepl("mirror image", msg)) "mirror" else
    if (grepl("not identified as a set", msg)) "set" else
      if (grepl("do not identify", msg)) "not identified" else "other"
  paste(kind, gsub("[-+0-9.e]+", "#", substr(msg, 1L, 160L)))
}

# What check_identification() and the check of mlumr() find for a layout.
.aff_outcome <- function(spec, shift = 0, scale = 1) {
  dat <- tryCatch(.aff_data(spec$family, spec$variant, shift, scale,
                            covs = spec$covs %||% c("x", "z")),
                  error = function(e) .aff_condition(e))
  if (is.character(dat)) return(list(data = dat))
  cut <- if (spec$family == "ordered") "shared"
  link <- if (spec$family == "ordered") "logit"
  check <- tryCatch({
    lay <- .layout_skeleton(dat, model = spec$model,
                            intercepts = spec$intercepts, cutpoints = cut)
    tab <- .identification_table(dat, lay, link)
    sets <- if (exists(".deficient_sets", mode = "function")) {
      lapply(.deficient_sets(dat, lay)$parameters, sort)
    }
    list(identified = ifelse(is.na(tab$identified), "NA",
                             as.character(tab$identified)),
         mirror = .mirror_symmetries(dat, lay, link)[
           c("covariates", "scope", "transport")
         ], sets = sets)
  }, error = function(e) .aff_condition(e))
  warned <- character(0)
  fit <- tryCatch(withCallingHandlers({
    .build_layout(dat, model = spec$model, intercepts = spec$intercepts,
                  link = link, cutpoints = cut)
    "fitted"
  }, warning = function(w) {
    warned <<- c(warned, .aff_condition(w))
    invokeRestart("muffleWarning")
  }), error = function(e) .aff_condition(e))
  list(check = check, fit = fit, warnings = sort(unique(warned)))
}
