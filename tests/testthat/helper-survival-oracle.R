# The information of reported survival data with free baseline shapes, with no
# Stan, and random layouts whose arms may report few times: the evidence for
# the survival verdicts of check_identification(), in the manner of
# helper-ordered-identification.R.

# The information of the reported survival data at given parameter values:
# one row per reported event or censoring, the derivative of its log density
# or log survival. An arm reports its curve at the distinct times and
# statuses of its pseudo-individuals, a mixture over its integration
# points; a patient reports one. theta is (intercepts, slope parameters, log
# shapes). Written from the definitions of the distributions, independently
# of the rule.
.so_jacobian <- function(data, layout, aux_by, dist, theta) {
  covs <- data$covariates
  n_mu <- layout$n_mu
  n_par <- layout$n_slope_par
  shape_of <- .survival_arm_shape_group(data, layout, aux_by)
  arm <- .layout_rows(data)
  n_shape <- if (dist == "exponential") 0L else max(shape_of)
  row <- function(x, a, s, time, event) {
    g <- layout$slope_of_mu[[a]]
    eta <- theta$mu[[a]] + drop(x %*% theta$beta[layout$slope_map[g, ]])
    ls <- if (n_shape) theta$shape[[s]] else 0
    if (dist == "lognormal") {
      z <- (log(time) - eta) / exp(ls)
      if (event) {
        lc <- stats::dnorm(z, log = TRUE) - ls
        de <- z / exp(ls)
        ds <- z^2 - 1
      } else {
        lc <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
        haz <- exp(stats::dnorm(z, log = TRUE) - lc)
        de <- haz / exp(ls)
        ds <- haz * z
      }
    } else {
      k <- exp(ls)
      h <- exp(k * log(time) + eta)
      lc <- -h + if (event) ls + (k - 1) * log(time) + eta else 0
      de <- event - h
      ds <- event * (1 + k * log(time)) - h * k * log(time)
    }
    w <- exp(lc - max(lc))
    w <- w / sum(w)
    out <- numeric(n_mu + n_par + n_shape)
    out[[a]] <- sum(w * de)
    for (j in seq_along(covs)) {
      col <- n_mu + layout$slope_map[g, j]
      out[[col]] <- out[[col]] + sum(w * de * x[, j])
    }
    if (n_shape) out[[n_mu + n_par + s]] <- sum(w * ds)
    out
  }
  ipd <- data$ipd$data
  x_ipd <- as.matrix(ipd[, covs, drop = FALSE])
  rows <- lapply(seq_len(nrow(ipd)), function(i) {
    row(x_ipd[i, , drop = FALSE], layout$mu_ipd[[i]],
        shape_of[[arm$arm_ipd[[i]]]], ipd$.time[[i]], ipd$.status[[i]] == 1)
  })
  pseudo <- data$agd$pseudo_ipd
  pts <- data$integration_points
  for (r in seq_len(dim(pts)[[1L]])) {
    d <- unique(pseudo[pseudo$.arm == data$agd$data$.arm[[r]],
                       c(".time", ".status")])
    x <- matrix(pts[r, , ], dim(pts)[[2L]])
    rows <- c(rows, lapply(seq_len(nrow(d)), function(i) {
      row(x, layout$mu_agd[[r]], shape_of[[arm$arm_agd[[r]]]],
          d$.time[[i]], d$.status[[i]] == 1)
    }))
  }
  do.call(rbind, rows)
}

# The oracle's verdict per slope parameter, in the words of .oi_oracle():
# "TRUE" (full at zero slopes and at every generic draw), "shape" (full at
# the generic draws alone), "late" (full at zero slopes alone), "FALSE"
# (deficient at every generic draw) or "mixed".
.so_oracle <- function(data, layout, aux_by, dist, n_draws = 3L, rel = 1e-9) {
  n_par <- layout$n_slope_par
  n_group <- max(.survival_arm_shape_group(data, layout, aux_by))
  margin <- c(kept = 1, dropped = 0)
  at <- function(zero) {
    a <- .so_jacobian(data, layout, aux_by, dist, list(
      mu = stats::rnorm(layout$n_mu, -1, 0.3),
      beta = if (zero) numeric(n_par) else
        sample(c(-1, 1), n_par, TRUE) * stats::runif(n_par, 0.4, 1),
      shape = stats::rnorm(n_group, 0.2, 0.15)
    ))
    size <- sqrt(colSums(a^2))
    # A column of rounding error (a covariate whose points average to 0 up
    # to it) is one of zeros.
    zero_col <- size <= 1e-12 * max(size)
    a <- sweep(a, 2L, ifelse(zero_col, Inf, size), "/")
    rank_of <- function(m) {
      d <- svd(m, nu = 0L, nv = 0L)$d
      d <- d / max(d)
      margin[["kept"]] <<- min(margin[["kept"]], d[d > rel])
      margin[["dropped"]] <<- max(margin[["dropped"]], d[d <= rel])
      sum(d > rel)
    }
    full <- rank_of(a)
    vapply(layout$n_mu + seq_len(n_par), function(col) {
      full - rank_of(a[, -col, drop = FALSE]) == 1L
    }, logical(1))
  }
  zero <- at(TRUE)
  g <- matrix(vapply(seq_len(n_draws), function(i) at(FALSE),
                     logical(n_par)), n_par)
  some <- rowSums(g)
  verdict <- ifelse(some == n_draws, ifelse(zero, "TRUE", "shape"),
                    ifelse(some == 0L, ifelse(zero, "late", "FALSE"),
                           "mixed"))
  list(verdict = verdict, margin = margin)
}

# Survival data in which arm `a` (patient-level arms first) reports `full`
# (its own times), `events` (all events, at one time), `censored` (all
# censored at one time) or `both` (events and censorings at one time).
.so_reports <- function(dat, reports) {
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  set <- function(d, rows, how, time) {
    if (how == "full") return(d)
    d$.time[rows] <- time
    d$.status[rows] <- switch(how, events = 1, censored = 0,
                              both = rep(0:1, length.out = length(rows)))
    d
  }
  key <- paste(ipd$.study, ipd$.trt)
  ids <- unique(key)
  arms <- dat$agd$data$.arm
  for (a in seq_along(ids)) {
    ipd <- set(ipd, which(key == ids[[a]]), reports[[a]], 1 + a / 4)
  }
  for (a in seq_along(arms)) {
    pseudo <- set(pseudo, which(pseudo$.arm == arms[[a]]),
                  reports[[length(ids) + a]], 1.1 + a / 3)
  }
  dat$ipd$data <- ipd
  dat$agd$pseudo_ipd <- pseudo
  dat
}

# `dat` with a third covariate `x3`, given by `f` from the matrix of x1 and
# x2 at every patient (`how = "all"` or `"patients"`) and integration point
# (`"all"` or `"arms"`), and otherwise by `x2` of the next patient or point.
# The values are first rounded to multiples of 1/1024, so that a sum or a
# double is exact.
.so_third <- function(dat, f, how = "all") {
  exact <- function(x) round(x * 1024) / 1024
  shifted <- function(x) c(x[-1L, 2L], x[1L, 2L])
  ipd <- dat$ipd$data
  x <- exact(as.matrix(ipd[c("x1", "x2")]))
  ipd[c("x1", "x2")] <- x
  ipd$x3 <- if (how == "arms") shifted(x) else f(x)
  pts <- exact(dat$integration_points)
  out <- array(0, dim(pts) + c(0L, 0L, 1L))
  out[, , 1:2] <- pts
  for (r in seq_len(dim(pts)[[1L]])) {
    out[r, , 3L] <- if (how == "patients") shifted(pts[r, , ]) else
      f(pts[r, , ])
  }
  dimnames(out) <- list(dimnames(pts)[[1L]], dimnames(pts)[[2L]],
                        c("x1", "x2", "x3"))
  agd <- dat$agd$data
  for (j in 1:3) {
    m <- matrix(out[, , j], dim(out)[[1L]])
    agd[[paste0("x", j, "_mean")]] <- rowMeans(m)
    agd[[paste0("x", j, "_sd")]] <- apply(m, 1L, stats::sd)
  }
  dat$ipd$data <- ipd
  dat$agd$data <- agd
  dat$agd$cov_info[["x3"]] <- dat$agd$cov_info[["x1"]]
  dat$integration_points <- out
  dat$covariates <- c("x1", "x2", "x3")
  dat
}

# Random survival data of the second shape for .so_oracle(). With `alias`, a
# third covariate is 2 x2 or x1 + x2 at all rows, the arms or the patients.
.so_make_data <- function(seed, alias = FALSE) {
  withr::local_seed(seed)
  pick <- function(x, n) x[sample.int(length(x), n, TRUE)]
  cell <- function(trt, study, spread) {
    data.frame(trt = trt, study = study, x1_mean = pick(c(0, 0.5, 1), 1),
               x1_sd = pick(spread, 1), x2_mean = pick(c(0, 0.5), 1),
               x2_sd = pick(spread, 1))
  }
  ipd <- cell("A", "S1", 1)
  if (stats::runif(1) < 0.3) ipd <- rbind(ipd, cell("B", "S2", 1))
  n_b <- sample(1:4, 1L)
  agd <- do.call(rbind, lapply(seq_len(n_b), function(i) {
    cell("B", paste0("T", i), c(0, 0.6, 1))
  }))
  n_c <- sample(1:3, 1L)
  agd <- rbind(agd, do.call(rbind, lapply(seq_len(n_c), function(i) {
    cell("C", paste0("U", i), c(0, 0.6, 1))
  })))
  dat <- .ssi_data(ipd, agd, seed = seed)
  how <- if (stats::runif(1) < 0.7) c("full", "events", "censored", "both") else "full"
  if (seed %% 2) {
    for (cv in if (seed %% 3) "x1" else c("x1", "x2")) {
      dat$ipd$data[[cv]] <- as.numeric(dat$ipd$data[[cv]] > 0)
    }
  }
  dat <- .so_reports(dat, pick(how, nrow(ipd) + nrow(agd)))
  if (!alias) return(dat)
  f <- list(function(x) 2 * x[, 2L], function(x) x[, 1L] + x[, 2L])
  .so_third(dat, f[[sample.int(2L, 1L)]],
            pick(c("all", "arms", "patients"), 1L))
}

# The log likelihood contributions of every patient and pseudo-individual
# under any distribution of mlumr(), status, delayed entry and shape
# regression, from the distribution functions of stats and flexsurv and the
# splines of splines2. theta is (intercepts, slope parameters, the shapes of
# each group on the log scale or the log ratios of its spline weights, the
# shape coefficients of the covariates `aux`). `knots` gives a flexible
# baseline: `internal`, `boundary` and `degree`, one set for every group or
# a list with one per group.
.so_contributions <- function(data, layout, aux_by, dist, theta, aux = NULL,
                              knots = NULL) {
  covs <- data$covariates
  shape_of <- .survival_arm_shape_group(data, layout, aux_by)
  arm <- .layout_rows(data)
  n_type <- .so_n_type(dist, knots)
  n_group <- max(shape_of)
  sizes <- c(layout$n_mu, layout$n_slope_par, n_type * n_group,
             n_type * length(aux))
  at <- split(theta, factor(rep(1:4, sizes), 1:4))
  shapes <- matrix(at[["3"]], n_group, n_type)
  coefs <- matrix(at[["4"]], length(aux), n_type)
  one <- function(x, a, g, d) {
    eta <- at[["1"]][[a]] +
      drop(x %*% at[["2"]][layout$slope_map[layout$slope_of_mu[[a]], ]])
    sh <- matrix(shapes[g, ], nrow(x), n_type, byrow = TRUE) +
      x[, match(aux, covs), drop = FALSE] %*% coefs
    lik <- vapply(seq_len(nrow(x)), function(m) {
      f <- .so_functions(dist, eta[[m]], sh[m, ],
                         if (is.null(knots$internal)) knots[[g]] else knots)
      entry <- if (d$.delay_time > 0) f$surv(d$.delay_time) else 1
      part <- switch(d$.status + 1, f$surv(d$.time), f$dens(d$.time),
                     entry - f$surv(d$.time),
                     f$surv(d$.start_time) - f$surv(d$.time))
      part / entry
    }, numeric(1))
    log(mean(lik))
  }
  ipd <- data$ipd$data
  x_ipd <- as.matrix(ipd[, covs, drop = FALSE])
  pseudo <- unique(data$agd$pseudo_ipd[c(".arm", ".time", ".start_time",
                                         ".delay_time", ".status")])
  row <- match(pseudo$.arm, data$agd$data$.arm)
  pts <- data$integration_points
  c(vapply(seq_len(NROW(ipd)), function(i) {
    one(x_ipd[i, , drop = FALSE], layout$mu_ipd[[i]],
        shape_of[[arm$arm_ipd[[i]]]], ipd[i, ])
  }, numeric(1)),
  vapply(seq_along(row), function(i) {
    r <- row[[i]]
    one(matrix(pts[r, , ], dim(pts)[[2L]]), layout$mu_agd[[r]],
        shape_of[[arm$arm_agd[[r]]]], pseudo[i, ])
  }, numeric(1)))
}

.so_n_type <- function(dist, knots = NULL) {
  if (dist %in% c("pexp", "mspline")) {
    k <- if (is.null(knots$internal)) knots[[1L]] else knots
    return(length(k$internal) + k$degree)
  }
  switch(dist, exponential = , `exponential-aft` = 0L, gengamma = 2L, 1L)
}

.so_functions <- function(dist, eta, sh, knots) {
  a <- if (length(sh)) exp(sh[[1L]])
  up <- function(p, ...) function(t) p(t, ..., lower.tail = FALSE)
  de <- function(d, ...) function(t) d(t, ...)
  both <- function(p, d, ...) list(surv = up(p, ...), dens = de(d, ...))
  switch(
    dist,
    exponential = both(stats::pexp, stats::dexp, exp(eta)),
    `exponential-aft` = both(stats::pexp, stats::dexp, exp(-eta)),
    weibull = both(stats::pweibull, stats::dweibull, a, exp(-eta / a)),
    `weibull-aft` = both(stats::pweibull, stats::dweibull, a, exp(eta)),
    gompertz = both(flexsurv::pgompertz, flexsurv::dgompertz, a, exp(eta)),
    lognormal = both(stats::plnorm, stats::dlnorm, eta, a),
    loglogistic = both(flexsurv::pllogis, flexsurv::dllogis, a, exp(eta)),
    gamma = both(stats::pgamma, stats::dgamma, a, exp(-eta)),
    gengamma = both(flexsurv::pgengamma, flexsurv::dgengamma, eta, a,
                    exp(-sh[[2L]] / 2)),
    {
      w <- exp(c(0, sh))
      w <- w / sum(w)
      basis <- function(t, integral) {
        drop(splines2::mSpline(
          t, knots = knots$internal, degree = knots$degree,
          Boundary.knots = knots$boundary, intercept = TRUE,
          integral = integral
        ) %*% w) * exp(eta)
      }
      surv <- function(t) exp(-basis(t, TRUE))
      list(surv = surv, dens = function(t) basis(t, FALSE) * surv(t))
    }
  )
}

# Is each slope and each shape coefficient told by the rank of the
# derivatives of the contributions, at zero slopes and shape coefficients
# and at `n_draws` generic draws? The words of .so_oracle().
.so_any_oracle <- function(data, layout, aux_by, dist, aux = NULL,
                           knots = NULL, n_draws = 2L, rel = 1e-6) {
  n_type <- .so_n_type(dist, knots)
  n_shape <- n_type * max(.survival_arm_shape_group(data, layout, aux_by))
  n_coef <- n_type * length(aux)
  sizes <- c(layout$n_mu, layout$n_slope_par, n_shape, n_coef)
  flexible <- dist %in% c("pexp", "mspline")
  aft <- dist %in% c("exponential-aft", "weibull-aft", "lognormal",
                     "loglogistic", "gamma", "gengamma")
  # A Gompertz hazard grows so fast that a shape near 1 underflows here.
  middle <- if (flexible) 0 else if (dist == "gompertz") -1 else 0.15
  col <- c(sizes[[1L]] + seq_len(sizes[[2L]]),
           sum(sizes[1:3]) + seq_len(n_coef))
  at <- function(zero) {
    away <- function(n, size) {
      if (zero) return(numeric(n))
      sample(c(-1, 1), n, TRUE) * stats::runif(n, 0.5, 1) * size
    }
    theta <- c(stats::rnorm(sizes[[1L]], if (aft) 0.3 else -0.5, 0.15),
               away(sizes[[2L]], 0.6),
               stats::rnorm(n_shape, middle, 0.1),
               away(n_coef, 0.4))
    f <- function(j, h) {
      theta[[j]] <- theta[[j]] + h
      .so_contributions(data, layout, aux_by, dist, theta, aux, knots)
    }
    h <- 1e-3
    a <- vapply(seq_along(theta), function(j) {
      (8 * (f(j, h) - f(j, -h)) - f(j, 2 * h) + f(j, -2 * h)) / (12 * h)
    }, numeric(length(f(1L, 0))))
    size <- sqrt(colSums(a^2))
    a <- sweep(a, 2L, ifelse(size <= 1e-9 * max(size), Inf, size), "/")
    rank_of <- function(m) {
      d <- svd(m, nu = 0L, nv = 0L)$d
      sum(d > rel * max(d))
    }
    full <- rank_of(a)
    vapply(col, function(k) full - rank_of(a[, -k, drop = FALSE]) == 1L,
           logical(1))
  }
  zero <- at(TRUE)
  some <- rowSums(matrix(vapply(seq_len(n_draws), function(i) at(FALSE),
                                logical(length(col))), length(col)))
  verdict <- ifelse(some == n_draws, ifelse(zero, "TRUE", "shape"),
                    ifelse(some == 0L, ifelse(zero, "late", "FALSE"),
                           "mixed"))
  list(slope = verdict[seq_len(sizes[[2L]])],
       coef = matrix(verdict[-seq_len(sizes[[2L]])], length(aux), n_type))
}

# `dat` with few patients a study and with every arm's reports redrawn from
# few times, all four statuses and two entries: each arm keeps one pattern,
# or mixes a few.
.so_few_reports <- function(dat, seed, n_patients = 6L) {
  withr::local_seed(seed)
  redraw <- function(d) {
    m <- sample(1:4, 1L)
    pattern <- data.frame(time = sample(c(1, 1.6, 2.5), m, TRUE),
                          status = sample(0:3, m, TRUE),
                          entry = sample(c(0, 0, 0.5), m, TRUE))
    # Both censorings of one time are the design that looks like two.
    if (m > 1L && stats::runif(1) < 0.4) {
      pattern$time <- pattern$time[[1L]]
      pattern$entry <- pattern$entry[[1L]]
      pattern$status <- rep_len(c(0, 2), m)
    }
    p <- pattern[rep_len(seq_len(m), nrow(d)), ]
    d$.time <- p$time
    d$.status <- p$status
    d$.delay_time <- p$entry
    d$.start_time <- ifelse(p$status == 3, (p$entry + p$time) / 2, 0)
    d
  }
  ipd <- dat$ipd$data
  ipd <- do.call(rbind, lapply(split(ipd, ipd$.study), function(d) {
    d <- d[seq_len(n_patients), ]
    for (cv in dat$covariates) {
      d[[cv]] <- as.numeric(rep_len(sample(0:2, 3L, TRUE), n_patients))
    }
    # Each profile with every report of the study, or each with its own.
    if (stats::runif(1) < 0.5) d <- d[rep(seq_len(n_patients), each = 4L), ]
    redraw(d)
  }))
  dat$ipd$data <- ipd
  pseudo <- dat$agd$pseudo_ipd
  dat$agd$pseudo_ipd <- do.call(rbind, lapply(split(pseudo, pseudo$.arm),
                                              redraw))
  dat
}
