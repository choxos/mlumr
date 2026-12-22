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
