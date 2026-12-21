# The expected Fisher information of ordered data, and random layouts of
# ordered data, for the tests of the ordered identification rule. The
# information is written from the model's definition with the link
# functions of R/ordered.R, independently of the rule.

# The weighted Jacobian A of the expected group probabilities of every
# patient and aggregate row, so that t(A) %*% A is the expected Fisher
# information: a unit of n patients with group probabilities p contributes
# the rows sqrt(n / p_j) * dp_j / dtheta. theta is (intercepts, the free cut
# points of each set, the slope parameters).
.oi_weighted_jacobian <- function(data, layout, link, mu, cuts, beta) {
  covs <- data$covariates
  n_cat <- length(data$categories)
  set_of_mu <- .ordered_set_of_mu(layout)
  n_set <- nrow(cuts)
  n_free <- n_cat - 2L
  n_mu <- layout$n_mu
  n_theta <- n_mu + n_set * n_free + layout$n_slope_par
  map <- layout$slope_map
  small_f <- function(z) exp(.ordered_log_density(z, link))
  unit_rows <- function(x, a, starts, n) {
    g <- layout$slope_of_mu[[a]]
    t <- set_of_mu[[a]]
    eta <- mu[[a]] + drop(x %*% beta[map[g, ]])
    # d eta / d theta at each point.
    d_eta <- matrix(0, nrow(x), n_theta)
    d_eta[, a] <- 1
    for (j in seq_along(covs)) {
      col <- n_mu + n_set * n_free + map[g, j]
      d_eta[, col] <- d_eta[, col] + x[, j]
    }
    # Derivatives of the exceedance at boundaries 0..C (constant at the
    # ends).
    dq <- matrix(0, n_cat + 1L, n_theta)
    for (k in seq_len(n_cat - 1L)) {
      z <- eta - cuts[t, k]
      dz <- d_eta
      if (k >= 2L) {
        dz[, n_mu + (t - 1L) * n_free + k - 1L] <- -1
      }
      dq[k + 1L, ] <- colMeans(small_f(z) * dz)
    }
    hi <- c(starts[-1L] - 1L, n_cat)
    # Group probabilities from the stable interval forms of R/ordered.R.
    gap <- diff(cuts[t, ])
    p <- vapply(seq_along(starts), function(j) {
      mean(exp(.ordered_group_log_prob(eta, starts[[j]] - 1L, hi[[j]], gap,
                                       link)))
    }, numeric(1))
    dp <- dq[starts, , drop = FALSE] - dq[hi + 1L, , drop = FALSE]
    sqrt(n / p) * dp
  }
  rows <- list()
  x_ipd <- as.matrix(data$ipd$data[, covs, drop = FALSE])
  for (i in seq_len(nrow(x_ipd))) {
    rows[[length(rows) + 1L]] <- unit_rows(x_ipd[i, , drop = FALSE],
                                           layout$mu_ipd[[i]],
                                           seq_len(n_cat), 1)
  }
  reported <- .ordered_stan_outcomes(data)$reported
  x_int <- data$integration_points
  n_agd <- .ordered_stan_outcomes(data)$n_agd
  for (r in seq_len(nrow(reported))) {
    x <- matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs))
    rows[[length(rows) + 1L]] <- unit_rows(x, layout$mu_agd[[r]],
                                           which(reported[r, ] == 1L),
                                           n_agd[[r]])
  }
  do.call(rbind, rows)
}

# Which slope parameters the information identifies: deleting the
# parameter's column lowers the rank of A (singular values above `rel`
# times the largest). Returns a logical vector and the smallest singular
# value kept and largest dropped, relative, as a record of the margin.
.oi_identified <- function(A, n_par, rel = 1e-9) {
  n_theta <- ncol(A)
  slope_cols <- n_theta - n_par + seq_len(n_par)
  rank_of <- function(m) {
    d <- svd(m, nu = 0L, nv = 0L)$d
    sum(d > rel * max(d))
  }
  d <- svd(A, nu = 0L, nv = 0L)$d
  full <- sum(d > rel * max(d))
  list(identified = vapply(slope_cols, function(cl) {
    full - rank_of(A[, -cl, drop = FALSE]) == 1L
  }, logical(1)),
  margin = c(kept = min(d[d > rel * max(d)]) / max(d),
             dropped = max(c(0, d[d <= rel * max(d)])) / max(d)))
}

# Parameter values: `zero` sets every slope to 0; otherwise slopes of
# magnitude 0.4 to 1.2 with random signs. Intercepts and cut points are
# random. Each cut point set is 0 followed by gaps of 0.5 to 1.5.
.oi_theta <- function(layout, n_cat, zero = FALSE) {
  n_set <- max(.ordered_set_of_mu(layout))
  cuts <- t(vapply(seq_len(n_set), function(t) {
    c(0, cumsum(stats::runif(n_cat - 2L, 0.5, 1.5)))
  }, numeric(n_cat - 1L)))
  cuts <- matrix(cuts, n_set, n_cat - 1L)
  n_par <- layout$n_slope_par
  beta <- if (zero) {
    rep(0, n_par)
  } else {
    sample(c(-1, 1), n_par, TRUE) * stats::runif(n_par, 0.4, 1.2)
  }
  list(mu = stats::rnorm(layout$n_mu, 0.5, 0.5), cuts = cuts, beta = beta)
}

# The oracle's verdict per slope parameter: "TRUE" when the information is
# full at zero slopes and at every generic draw, "shape" when it is full at
# every generic draw but not at zero, "FALSE" when it is deficient at every
# generic draw, and "mixed" otherwise.
.oi_oracle <- function(data, layout, link, n_draws = 3L) {
  n_cat <- length(data$categories)
  n_par <- layout$n_slope_par
  at <- function(zero) {
    th <- .oi_theta(layout, n_cat, zero)
    A <- .oi_weighted_jacobian(data, layout, link, th$mu, th$cuts, th$beta)
    .oi_identified(A, n_par)
  }
  zero <- at(TRUE)
  generic <- lapply(seq_len(n_draws), function(i) at(FALSE))
  g <- vapply(generic, `[[`, logical(n_par), "identified")
  g <- matrix(g, n_par)
  verdict <- ifelse(zero$identified & apply(g, 1L, all), "TRUE",
                    ifelse(!zero$identified & apply(g, 1L, all), "shape",
                           ifelse(!apply(g, 1L, any), "FALSE", "mixed")))
  margins <- rbind(zero$margin,
                   do.call(rbind, lapply(generic, `[[`, "margin")))
  list(verdict = verdict, margins = margins)
}

# sample() without its rule for a vector of one number.
.oi_pick <- function(x, size) x[sample.int(length(x), size)]

# Random ordered data of the second shape: `n_trt` treatments with
# `studies` studies each, a patient-level study in treatment 1 and in other
# treatments with probability `p_ipd`, aggregate rows (one or two a study)
# complete, merged or dichotomized, and one or two covariates (the second
# binary when `binary`). Integration with 16 points.
.oi_make_data <- function(n_cat, n_trt, studies, n_cov = 1L, binary = FALSE,
                          p_ipd = 0.3, symmetric_binary = FALSE,
                          n_int = 16L, x_binary = FALSE) {
  cats <- paste0("k", seq_len(n_cat))
  ipd <- list()
  agd <- list()
  s <- 0L
  for (t in seq_len(n_trt)) {
    for (i in seq_len(studies[[t]])) {
      s <- s + 1L
      study <- sprintf("S%d", s)
      trt <- LETTERS[[t]]
      last <- t == n_trt && i == studies[[t]]
      is_ipd <- (t == 1L && i == 1L) ||
        (stats::runif(1L) < p_ipd && !(last && !length(agd)))
      if (is_ipd) {
        n <- 14L
        d <- data.frame(trt = trt, study = study,
                        x = if (x_binary) stats::rbinom(n, 1L, 0.5) else
                          stats::rnorm(n, stats::runif(1L, -0.5, 0.5)))
        if (x_binary && length(unique(d$x)) < 2L) d$x[1:2] <- c(0, 1)
        if (n_cov == 2L) {
          d$z <- if (binary) stats::rbinom(n, 1L, 0.4) else stats::rnorm(n)
          if (binary && length(unique(d$z)) < 2L) d$z[1:2] <- c(0, 1)
        }
        d$y <- cats[c(seq_len(n_cat), sample(n_cat, n - n_cat, TRUE))]
        ipd[[length(ipd) + 1L]] <- d
      } else {
        for (r in seq_len(sample(1:2, 1L))) {
          counts <- sample(5:20, n_cat, TRUE)
          kind <- sample(c("complete", "merged", "dichotomized"), 1L)
          if (kind == "merged" && n_cat >= 3L) {
            drop <- .oi_pick(2:n_cat, .oi_pick(seq_len(n_cat - 2L), 1L))
            counts[drop] <- NA
          } else if (kind == "dichotomized") {
            keep <- .oi_pick(2:n_cat, 1L)
            counts[setdiff(2:n_cat, keep)] <- NA
          }
          row <- data.frame(trt = trt, study = study,
                            x_mean = if (x_binary) {
                              round(stats::runif(1L, 0.2, 0.8), 2)
                            } else {
                              round(stats::runif(1L, -0.6, 0.6), 2)
                            },
                            x_sd = round(stats::runif(1L, 0.7, 1.3), 2))
          if (n_cov == 2L) {
            if (binary) {
              row$z_mean <- if (symmetric_binary) 0.5 else
                round(stats::runif(1L, 0.2, 0.8), 2)
            } else {
              row$z_mean <- round(stats::runif(1L, -0.5, 0.5), 2)
              row$z_sd <- 1
            }
          }
          row[paste0("c", seq_len(n_cat))] <- as.list(counts)
          agd[[length(agd) + 1L]] <- row
        }
      }
    }
  }
  ipd <- do.call(rbind, ipd)
  agd <- do.call(rbind, agd)
  covs <- if (n_cov == 2L) c("x", "z") else "x"
  ipd_set <- set_ipd(ipd, "trt", "y", covs, family = "ordered",
                     study = "study", categories = cats)
  means <- paste0(covs, "_mean")
  x_sd <- if (x_binary) NA else "x_sd"
  sds <- if (n_cov == 1L) x_sd else if (binary) c(x_sd, NA) else
    c(x_sd, "z_sd")
  types <- c(if (x_binary) "binary" else "continuous",
             if (n_cov == 2L) if (binary) "binary" else "continuous")
  agd_set <- set_agd(agd, "trt", family = "ordered",
                     outcome_r = paste0("c", seq_len(n_cat)),
                     categories = cats, cov_means = means, cov_sds = sds,
                     study = "study",
                     cov_types = types)
  ds <- list(x = if (x_binary) {
    distr(qbern, prob = x_mean)
  } else {
    distr(stats::qnorm, mean = x_mean, sd = x_sd)
  })
  if (n_cov == 2L) {
    ds$z <- if (binary) {
      distr(qbern, prob = z_mean)
    } else {
      distr(stats::qnorm, mean = z_mean, sd = z_sd)
    }
  }
  suppressWarnings(suppressMessages(do.call(add_integration, c(
    list(combine_data(ipd_set, agd_set), n_int = n_int, verbose = FALSE), ds
  ))))
}

# The source frames of combined ordered data with normal covariates (and an
# optional binary covariate `z`), and the data rebuilt from them: as binary
# data at two categories (`binary = TRUE`, or `family` "binomial",
# "poisson", "negbinomial" or "normal", with the same rows and covariates),
# or with the rows of each source in reverse order (`reverse = TRUE`).
.oi_rebuild <- function(dat, binary = FALSE, reverse = FALSE,
                        family = if (binary) "binomial" else "ordered") {
  covs <- dat$covariates
  n_cat <- length(dat$categories)
  ipd <- dat$ipd$data
  ipd <- data.frame(trt = as.character(ipd$.trt),
                    study = as.character(ipd$.study), ipd[covs],
                    y = dat$categories[ipd$.outcome])
  agd <- dat$agd$data
  frame <- data.frame(trt = as.character(agd$.trt),
                      study = as.character(agd$.study),
                      agd[paste0(covs, "_mean")])
  counts <- .ordered_row_counts(agd, n_cat)
  types <- vapply(covs, function(cv) dat$agd$cov_info[[cv]][["type"]], "")
  sds <- ifelse(types == "binary", NA, paste0(covs, "_sd"))
  for (cv in covs[types != "binary"]) {
    frame[[paste0(cv, "_sd")]] <- agd[[paste0(cv, "_sd")]]
  }
  if (reverse) {
    ipd <- ipd[rev(seq_len(nrow(ipd))), , drop = FALSE]
    frame <- frame[rev(seq_len(nrow(frame))), , drop = FALSE]
    counts <- counts[rev(seq_len(nrow(counts))), , drop = FALSE]
  }
  if (family %in% c("poisson", "negbinomial", "normal")) {
    n <- rowSums(counts)
    ipd$E <- 1
    if (family == "normal") {
      ipd$y <- match(ipd$y, dat$categories) + 0.5
      frame$m <- 1 + seq_len(nrow(frame)) / 10
      frame$se <- 0.2
      frame$n <- n
      ipd_set <- set_ipd(ipd, "trt", "y", covs, family = "normal",
                         study = "study")
      agd_set <- set_agd(frame, "trt", family = "normal", outcome_n = "n",
                         outcome_mean = "m", outcome_se = "se",
                         cov_means = paste0(covs, "_mean"), cov_sds = sds,
                         cov_types = types, study = "study")
    } else {
      ipd$y <- match(ipd$y, dat$categories) - 1L
      frame$n <- n
      frame$r <- counts[, 2L]
      frame$E <- n
      ipd_set <- set_ipd(ipd, "trt", "y", covs, family = family,
                         study = "study", exposure = "E")
      agd_set <- set_agd(frame, "trt", family = family, outcome_n = "n",
                         outcome_r = "r", outcome_E = "E",
                         cov_means = paste0(covs, "_mean"), cov_sds = sds,
                         cov_types = types, study = "study")
    }
  } else if (binary || family == "binomial") {
    ipd$y <- as.integer(ipd$y == dat$categories[[2L]])
    frame$n <- rowSums(counts)
    frame$r <- counts[, 2L]
    ipd_set <- set_ipd(ipd, "trt", "y", covs, study = "study")
    agd_set <- set_agd(frame, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = paste0(covs, "_mean"), cov_sds = sds,
                       cov_types = types, study = "study")
  } else {
    frame[paste0("c", seq_len(n_cat))] <- as.data.frame(counts)
    ipd_set <- set_ipd(ipd, "trt", "y", covs, family = "ordered",
                       study = "study", categories = dat$categories)
    agd_set <- set_agd(frame, "trt", family = "ordered",
                       outcome_r = paste0("c", seq_len(n_cat)),
                       categories = dat$categories,
                       cov_means = paste0(covs, "_mean"), cov_sds = sds,
                       cov_types = types, study = "study")
  }
  ds <- lapply(covs, function(cv) {
    if (types[[cv]] == "binary") {
      eval(bquote(distr(qbern, prob = .(as.name(paste0(cv, "_mean"))))))
    } else {
      eval(bquote(distr(stats::qnorm, mean = .(as.name(paste0(cv, "_mean"))),
                        sd = .(as.name(paste0(cv, "_sd"))))))
    }
  })
  names(ds) <- covs
  suppressWarnings(suppressMessages(do.call(add_integration, c(
    list(combine_data(ipd_set, agd_set),
         n_int = dim(dat$integration_points)[[2L]], verbose = FALSE), ds
  ))))
}

# The information of mean-type aggregate rows and patients: a row of points
# x_i reports m = mean h(eta_i), whose gradient is mean h'(eta_i) (e(mu) +
# x_i); a patient is a row of one point. h' is the logistic density
# (binomial, logit), exp (Poisson and the negative binomial mean, log link)
# or 1 (normal, identity). For the negative binomial this is the mean's
# information alone, a lower bound of the row's.
.oi_mean_jacobian <- function(data, layout, family, mu, beta) {
  covs <- data$covariates
  map <- layout$slope_map
  n_mu <- layout$n_mu
  h1 <- switch(family,
               binomial = function(e) stats::plogis(e) * stats::plogis(-e),
               poisson = , negbinomial = function(e) exp(e),
               normal = function(e) 1 + 0 * e)
  grad <- function(x, a) {
    g <- layout$slope_of_mu[[a]]
    eta <- mu[[a]] + drop(x %*% beta[map[g, ]])
    w <- h1(eta)
    out <- numeric(n_mu + layout$n_slope_par)
    out[[a]] <- mean(w)
    for (j in seq_along(covs)) {
      out[n_mu + map[g, j]] <- out[n_mu + map[g, j]] + mean(w * x[, j])
    }
    out
  }
  x_ipd <- as.matrix(data$ipd$data[, covs, drop = FALSE])
  x_int <- data$integration_points
  rbind(
    t(vapply(seq_len(nrow(x_ipd)), function(i) {
      grad(x_ipd[i, , drop = FALSE], layout$mu_ipd[[i]])
    }, numeric(n_mu + layout$n_slope_par))),
    t(vapply(seq_len(dim(x_int)[[1L]]), function(r) {
      grad(matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs)),
           layout$mu_agd[[r]])
    }, numeric(n_mu + layout$n_slope_par)))
  )
}

# The Jacobian of what negative binomial data report, the dispersion's
# column first: each patient's mean and size, and each aggregate row's mean
# rate and size n * phi * (mean rate)^2 / mean(rate^2), on the log scale.
# `patients_nb` is FALSE when the patients are Poisson (no size to report).
.oi_nb_jacobian <- function(data, layout, mu, beta, patients_nb = TRUE) {
  covs <- data$covariates
  map <- layout$slope_map
  n_mu <- layout$n_mu
  n_th <- 1L + n_mu + layout$n_slope_par
  rows_of <- function(x, a, patient) {
    g <- layout$slope_of_mu[[a]]
    eta <- mu[[a]] + drop(x %*% beta[map[g, ]])
    d_eta <- matrix(0, nrow(x), n_th)
    d_eta[, 1L + a] <- 1
    for (j in seq_along(covs)) {
      cl <- 1L + n_mu + map[g, j]
      d_eta[, cl] <- d_eta[, cl] + x[, j]
    }
    r1 <- exp(eta)
    r2 <- exp(2 * eta)
    log_m <- colSums(r1 * d_eta) / sum(r1)
    log_m2 <- colSums(2 * r2 * d_eta) / sum(r2)
    size <- 2 * log_m - log_m2
    size[[1L]] <- 1
    if (patient && !patients_nb) return(rbind(log_m))
    rbind(log_m, size)
  }
  x_ipd <- if (is.null(data$ipd)) matrix(0, 0L, length(covs)) else
    as.matrix(data$ipd$data[, covs, drop = FALSE])
  x_int <- data$integration_points
  out <- lapply(seq_len(nrow(x_ipd)), function(i) {
    rows_of(x_ipd[i, , drop = FALSE], layout$mu_ipd[[i]], TRUE)
  })
  do.call(rbind, c(out, lapply(seq_len(dim(x_int)[[1L]]), function(r) {
    rows_of(matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs)),
            layout$mu_agd[[r]], FALSE)
  })))
}

# The oracle's verdict per slope for a mean-type family, as `.oi_oracle()`.
.oi_mean_oracle <- function(data, layout, family, n_draws = 3L) {
  n_par <- layout$n_slope_par
  at <- function(zero) {
    mu <- stats::rnorm(layout$n_mu, 0, 0.5)
    beta <- if (zero) rep(0, n_par) else
      sample(c(-1, 1), n_par, TRUE) * stats::runif(n_par, 0.4, 1.2)
    .oi_identified(.oi_mean_jacobian(data, layout, family, mu, beta), n_par)
  }
  zero <- at(TRUE)
  g <- matrix(vapply(seq_len(n_draws), function(i) at(FALSE)$identified,
                     logical(n_par)), n_par)
  ifelse(zero$identified & apply(g, 1L, all), "TRUE",
         ifelse(!zero$identified & apply(g, 1L, all), "shape",
                ifelse(!apply(g, 1L, any), "FALSE", "mixed")))
}

# The verdicts of a layout with and without the certificates of the slope
# verdicts (without them: the rule as it was before them).
.oi_verdicts <- function(data, layout, link = NULL) {
  design <- .identification_design(data, layout, link)
  new <- .identification_table(data, layout, link, design)
  old_design <- design
  old_design$verdicts <- NULL
  if (!is.null(old_design$ordered$aliased_numeric)) {
    old_design$ordered$aliased <- old_design$ordered$aliased_numeric
  }
  old <- .identification_table(data, layout, link, old_design)
  flat <- function(v) ifelse(is.na(v), "NA", as.character(v))
  data.frame(parameter = new$parameter, old = flat(old$identified),
             new = flat(new$identified),
             mirror = new$parameter %in% unlist(
               .mirror_symmetries(data, layout, link)$parameters
             ),
             stringsAsFactors = FALSE)
}

# Data builders of the ordered identification tests.
.oid_cats <- c("k1", "k2", "k3", "k4")

# Patients of A (S1) and B (S2), and aggregate rows given as a matrix of
# counts (NA merges a category into the group below) with their treatment,
# study and covariate mean. `cov` is "normal", "logis", "unif" or "gamma"
# (SD `x_sd`), or "binary".
.oid_data <- function(trt, study, x_mean, counts, cov = "normal",
                      n_cat = 4L, n_int = 32L, seed = 2026, scale = 1,
                      x_sd = 1, ipd_x = NULL, construction = "ranked") {
  cats <- .oid_cats[seq_len(n_cat)]
  set.seed(seed)
  n <- 40L
  x <- switch(cov, normal = stats::rnorm(2L * n),
              binary = stats::rbinom(2L * n, 1L, 0.4),
              gamma = stats::rgamma(2L * n, 4, 4),
              logis = stats::rlogis(2L * n),
              unif = stats::runif(2L * n, -1, 1))
  if (!is.null(ipd_x)) x <- ipd_x
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n), x = x * scale,
                    y = cats[c(seq_len(n_cat), sample(n_cat, 2L * n - n_cat,
                                                      TRUE))])
  agd <- data.frame(trt = trt, study = study, x_mean = x_mean * scale,
                    x_sd = x_sd * scale)
  counts <- matrix(counts, length(trt))
  agd[paste0("c", seq_len(n_cat))] <- as.data.frame(counts)
  ipd_set <- set_ipd(ipd, "trt", "y", "x", family = "ordered",
                     study = "study", categories = cats)
  agd_set <- if (cov != "binary") {
    set_agd(agd, "trt", family = "ordered",
            outcome_r = paste0("c", seq_len(n_cat)), categories = cats,
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  } else {
    set_agd(agd, "trt", family = "ordered",
            outcome_r = paste0("c", seq_len(n_cat)), categories = cats,
            cov_means = "x_mean", cov_sds = NA, cov_types = "binary",
            study = "study")
  }
  ds <- switch(cov,
    normal = list(x = distr(stats::qnorm, mean = x_mean, sd = x_sd)),
    binary = list(x = distr(qbern, prob = x_mean)),
    gamma = list(x = distr(stats::qgamma, shape = (x_mean / x_sd)^2,
                           rate = x_mean / x_sd^2)),
    logis = list(x = distr(stats::qlogis, location = x_mean,
                           scale = x_sd * sqrt(3) / pi)),
    unif = list(x = distr(stats::qunif, min = x_mean - sqrt(3) * x_sd,
                          max = x_mean + sqrt(3) * x_sd))
  )
  suppressWarnings(suppressMessages(do.call(add_integration, c(
    list(combine_data(ipd_set, agd_set), n_int = n_int, verbose = FALSE,
         construction = construction), ds
  ))))
}

# Two normal covariates: x and z.
.oid_data2 <- function(trt, study, x_mean, z_mean, x_sd, counts,
                       z_binary = FALSE, n_int = 32L) {
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n),
                    z = if (z_binary) stats::rbinom(2L * n, 1L, 0.4) else
                      stats::rnorm(2L * n),
                    y = .oid_cats[c(1:4, sample(4L, 2L * n - 4L, TRUE))])
  agd <- data.frame(trt = trt, study = study, x_mean = x_mean,
                    x_sd = x_sd, z_mean = z_mean, z_sd = 1)
  agd[paste0("c", 1:4)] <- as.data.frame(matrix(counts, length(trt)))
  z_distr <- if (z_binary) distr(qbern, prob = z_mean) else
    distr(stats::qnorm, mean = z_mean, sd = z_sd)
  suppressWarnings(suppressMessages(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", c("x", "z"), family = "ordered",
              study = "study", categories = .oid_cats),
      set_agd(agd, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
              categories = .oid_cats, cov_means = c("x_mean", "z_mean"),
              cov_sds = c("x_sd", if (z_binary) NA else "z_sd"),
              cov_types = if (z_binary) c("continuous", "binary"),
              study = "study")
    ),
    n_int = n_int, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd), z = z_distr
  )))
}
