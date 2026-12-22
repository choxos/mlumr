# Data for the checks of a declared categorical group in data of several
# studies (test-integration-check-categorical.R and the paths of
# test-integration-check-paths.R).

.cc_covs <- c("x", "b", "g2", "g3")

# Patients with a continuous `x`, a binary `b` and a three-level variable
# coded by `g2` and `g3`, `x` rising with the level.
.cc_ipd_frame <- function(n, seed) {
  withr::local_seed(seed)
  code <- sample(0:2, n, TRUE, prob = c(0.6, 0.2, 0.2))
  data.frame(y = stats::rbinom(n, 1, 0.4), x = stats::rnorm(n) + 0.5 * code,
             b = stats::rbinom(n, 1, 0.4), g2 = as.integer(code == 1),
             g3 = as.integer(code == 2))
}

.cc_distr <- function(ordered) {
  list(x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
       b = distr(qbern, prob = b_mean),
       g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered))
}

# The latent correlation of the generator's dimensions, by name, given with
# `cor_adjust = "none"`: a nominal group is drawn independently, so it
# takes no row.
.cc_cor <- function(ordered) {
  nm <- if (ordered) c("x", "b", "g") else c("x", "b")
  m <- diag(length(nm))
  m[1L, 2L] <- m[2L, 1L] <- 0.3
  if (ordered) m[1L, 3L] <- m[3L, 1L] <- 0.4
  dimnames(m) <- list(nm, nm)
  m
}

.cc_row <- data.frame(trt = "A", study = "S2", n = 150, r = 50, x_mean = 0.3,
                      x_sd = 1, b_mean = 0.4, g2_mean = 0.25, g3_mean = 0.2)

.cc_strata <- data.frame(x = c(-0.5, 0, 0.5, 1), b = c(0, 1, 0, 1),
                         g2 = c(0, 1, 0, 0), g3 = c(0, 0, 1, 1),
                         count = c(40, 30, 20, 10))

.cc_agd <- function(rows) {
  set_agd(rows, "trt", study = if ("study" %in% names(rows)) "study",
          outcome_n = "n", outcome_r = "r",
          cov_means = paste0(.cc_covs, "_mean"),
          cov_sds = c("x_sd", NA, NA, NA),
          cov_types = c("continuous", "binary", "binary", "binary"))
}

# Patient-level studies S1 (A) and S3 (B); a drawn row of S2 (A) and a study
# S4 (B) given wholly as strata.
.cc_network <- function(ordered, cor = .cc_cor(ordered), rows = .cc_row,
                        n_int = 64L) {
  ipd <- lapply(list(c("A", "S1", 1), c("B", "S3", 2)), function(s) {
    d <- .cc_ipd_frame(200, 2026 + as.integer(s[3]))
    d$trt <- s[1]
    d$study <- s[2]
    set_ipd(d, "trt", "y", .cc_covs, study = "study")
  })
  rows <- rbind(rows, data.frame(
    trt = "B", study = "S4", n = 100, r = 40, x_mean = 0.2, x_sd = 1,
    b_mean = 0.35, g2_mean = 0.3, g3_mean = 0.3
  ))
  agd <- suppressWarnings(set_strata(.cc_agd(rows),
                                     cbind(row = 2, .cc_strata)))
  dat <- suppressMessages(combine_data(ipd = ipd, agd = list(agd)))
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = n_int, verbose = FALSE, cor = cor,
         cor_adjust = if (!is.null(cor)) "none"),
    .cc_distr(ordered)
  )))
}

# The two-treatment data of one aggregate row: the patients of S1, the row
# (`strata` given: as strata), the same declarations and correlation.
.cc_two <- function(ordered, row, strata = NULL, n_int = 64L) {
  d <- .cc_ipd_frame(200, 2027)
  d$trt <- "A"
  row$trt <- "Q"
  row$study <- NULL
  agd <- .cc_agd(row)
  if (!is.null(strata)) {
    agd <- suppressWarnings(set_strata(agd, cbind(row = 1, strata)))
  }
  dat <- combine_data(set_ipd(d, "trt", "y", .cc_covs), agd)
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = n_int, verbose = FALSE, cor = .cc_cor(ordered),
         cor_adjust = "none"),
    .cc_distr(ordered)
  )))
}

.cc_check_two <- function(dat, ordered) {
  suppressWarnings(do.call(check_integration, c(list(dat, verbose = FALSE),
                                                .cc_distr(ordered))))
}

# A joint arm, tables on `x` and `b`, with a declared group `g` (`g2`, `g3`)
# as a further covariate: alone, or as study S6 beside the data above.
.cj_group_arm <- function(network = FALSE) {
  rows <- data.frame(
    trt = "C", study = "S6",
    sub = c(NA, "x < 0", "x >= 0", "b == 0", "b == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x_mean = c(0, NA, NA, NA, NA), x_sd = c(1, NA, NA, NA, NA),
    b_mean = c(0.4, NA, NA, NA, NA), g2_mean = c(0.3, NA, NA, NA, NA),
    g3_mean = c(0.3, NA, NA, NA, NA)
  )
  if (!network) rows$study <- NULL
  set_agd(rows, "trt", study = if (network) "study", outcome_n = "n",
          outcome_r = "r", cov_means = paste0(.cc_covs, "_mean"),
          cov_sds = c("x_sd", NA, NA, NA),
          cov_types = c("continuous", "binary", "binary", "binary"),
          subgroup = "sub", subgroup_method = "joint")
}

.cj_group_data <- function(ordered, cor, network) {
  if (network) {
    ipd <- lapply(list(c("A", "S1", 1), c("B", "S3", 2)), function(s) {
      d <- .cc_ipd_frame(200, 2026 + as.integer(s[3]))
      d$trt <- s[1]
      d$study <- s[2]
      set_ipd(d, "trt", "y", .cc_covs, study = "study")
    })
    rows <- .cc_row
    dat <- suppressMessages(combine_data(
      ipd = ipd, agd = list(.cc_agd(rows), .cj_group_arm(TRUE))
    ))
  } else {
    d <- .cc_ipd_frame(200, 2027)
    d$trt <- "A"
    dat <- combine_data(set_ipd(d, "trt", "y", .cc_covs), .cj_group_arm())
  }
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = 64L, verbose = FALSE, cor = cor, cor_adjust = "none"),
    .cc_distr(ordered)
  )))
}
