# The expected Fisher information of survival arms under a shape regression,
# with no Stan: the evidence for the rule that
# .survival_shape_regression_identification() applies.
#
# A unit is a patient (one point) or a reconstructed arm (a mixture over its
# integration points), observed to its own follow-up with administrative
# censoring there. Each unit has an intercept (one per arm) and a shape
# group. Parameters, in order: the intercepts, the slopes of every
# covariate, the shapes of each group, and the shape regression
# coefficients of `zcols`, one vector for every group:
#
#   weibull    S = exp(-exp(eta) t^a),       a = a_g exp(z' gamma)
#   lognormal  log T ~ N(eta, s),            s = s_g exp(z' gamma)
#   gengamma   flexsurv's (mu = eta, sigma, Q = 1 / sqrt(k)),
#              sigma = s_g exp(z' gamma), k = k_g exp(z' gamma2)
#   mspline    h = exp(eta) M(t)' c,         c = softmax(0, l_g + z' G)
#
# The scores are central differences of log f and log S (step 1e-5, so an
# error near 1e-10 of the information); the information of a unit is the
# integral of s s' f over a log-time grid plus S(tau) s_S s_S'. A zero
# eigenvalue comes out near 1e-14, the smallest real one at 1e-6, so the
# rank counts eigenvalues above 1e-7 of the largest.

.ssi_point_logs <- function(t, eta, sh, dist, bas = NULL) {
  if (dist == "weibull") {
    a <- sh$a
    H <- exp(eta + a * log(t))
    return(list(lf = log(a) + (a - 1) * log(t) + eta - H, ls = -H))
  }
  if (dist == "lognormal") {
    z <- (log(t) - eta) / sh$s
    return(list(lf = stats::dnorm(z, log = TRUE) - log(sh$s) - log(t),
                ls = stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)))
  }
  if (dist == "gengamma") {
    q <- 1 / sqrt(sh$k)
    return(list(
      lf = flexsurv::dgengamma(t, mu = eta, sigma = sh$s, Q = q, log = TRUE),
      ls = flexsurv::pgengamma(t, mu = eta, sigma = sh$s, Q = q,
                               lower.tail = FALSE, log.p = TRUE)
    ))
  }
  l <- c(0, sh$l)
  cc <- exp(l - max(l))
  cc <- cc / sum(cc)
  list(lf = log(exp(eta) * drop(bas$M %*% cc)) - exp(eta) * drop(bas$I %*% cc),
       ls = -exp(eta) * drop(bas$I %*% cc))
}

.ssi_layout <- function(n_mu, K, G, Kz, dist, J = NULL) {
  n_shape <- switch(dist, gengamma = 2L * G, mspline = G * (J - 1L), G)
  n_gamma <- switch(dist, gengamma = 2L * Kz, mspline = Kz * (J - 1L), Kz)
  idx <- cumsum(c(n_mu, K, n_shape, n_gamma))
  list(mu = seq_len(n_mu), beta = n_mu + seq_len(K),
       shape = idx[[2L]] + seq_len(n_shape),
       gamma = idx[[3L]] + seq_len(n_gamma), p = idx[[4L]], n_mu = n_mu,
       K = K, G = G, Kz = Kz, dist = dist, J = J)
}

.ssi_unit_logs <- function(theta, u, L, zcols, tt, bas_t, bas_tau) {
  beta <- theta[L$beta]
  sh <- theta[L$shape]
  gm <- theta[L$gamma]
  M <- nrow(u$X)
  lf <- matrix(0, length(tt), M)
  ls <- numeric(M)
  for (m in seq_len(M)) {
    eta <- theta[L$mu][[u$mu]] + sum(u$X[m, ] * beta)
    z <- u$X[m, zcols]
    g <- u$group
    s <- if (L$dist == "gengamma") {
      list(s = exp(sh[[g]] + sum(z * gm[seq_len(L$Kz)])),
           k = exp(sh[[L$G + g]] + sum(z * gm[L$Kz + seq_len(L$Kz)])))
    } else if (L$dist == "mspline") {
      j1 <- L$J - 1L
      list(l = sh[(g - 1L) * j1 + seq_len(j1)] +
             drop(z %*% matrix(gm, L$Kz, j1)))
    } else {
      list(a = exp(sh[[g]] + sum(z * gm)), s = exp(sh[[g]] + sum(z * gm)))
    }
    a <- .ssi_point_logs(tt, eta, s, L$dist, bas_t)
    b <- .ssi_point_logs(u$tau, eta, s, L$dist, bas_tau)
    lf[, m] <- a$lf
    ls[[m]] <- b$ls
  }
  top <- apply(lf, 1L, max)
  top_s <- max(ls)
  list(lf = top + log(rowSums(exp(lf - top))) - log(M),
       ls = top_s + log(sum(exp(ls - top_s))) - log(M))
}

.ssi_info <- function(theta, units, L, zcols, knots = NULL, n_grid = 200L,
                      h = 1e-5) {
  basis <- function(t) {
    list(M = splines2::mSpline(t, knots = knots$internal,
                               degree = knots$degree %||% 3L,
                               Boundary.knots = knots$boundary,
                               intercept = TRUE),
         I = splines2::iSpline(t, knots = knots$internal,
                               degree = knots$degree %||% 3L,
                               Boundary.knots = knots$boundary,
                               intercept = TRUE))
  }
  info <- matrix(0, L$p, L$p)
  for (u in units) {
    # A unit that enters late (`entry`) is observed on (entry, tau], with
    # density f / S(entry), as the program's likelihood subtracts the
    # cumulative hazard at entry.
    e <- u$entry %||% 0
    be <- if (e > 0 && L$dist == "mspline") basis(e)
    logs <- function(th) {
      out <- .ssi_unit_logs(th, u, L, zcols, tt, bt, bs)
      if (e > 0) {
        at_e <- .ssi_unit_logs(th, utils::modifyList(u, list(tau = e)), L,
                               zcols, e, be, be)
        out$lf <- out$lf - at_e$ls
        out$ls <- out$ls - at_e$ls
      }
      out
    }
    uu <- seq(log(max(e, u$tau * 1e-4)), log(u$tau), length.out = n_grid)
    tt <- exp(uu)
    du <- uu[[2L]] - uu[[1L]]
    wq <- rep(du, n_grid)
    wq[c(1L, n_grid)] <- du / 2
    bt <- if (L$dist == "mspline") basis(tt)
    bs <- if (L$dist == "mspline") basis(u$tau)
    base <- logs(theta)
    sf <- matrix(0, n_grid, L$p)
    s_s <- numeric(L$p)
    for (j in seq_len(L$p)) {
      up <- theta
      dn <- theta
      up[[j]] <- up[[j]] + h
      dn[[j]] <- dn[[j]] - h
      a <- logs(up)
      b <- logs(dn)
      sf[, j] <- (a$lf - b$lf) / (2 * h)
      s_s[[j]] <- (a$ls - b$ls) / (2 * h)
    }
    info <- info + u$weight * (crossprod(sf * sqrt(exp(base$lf) * tt * wq)) +
                                 exp(base$ls) * tcrossprod(s_s))
  }
  info
}

# The rank of the shape regression block, profiled over every other
# parameter (a generalized inverse, as a slope may be unidentified itself).
.ssi_gamma_rank <- function(info, L, tol = 1e-7) {
  b <- L$gamma
  n <- setdiff(seq_len(nrow(info)), b)
  s <- info[b, b, drop = FALSE] - info[b, n, drop = FALSE] %*%
    MASS::ginv(info[n, n, drop = FALSE]) %*% info[n, b, drop = FALSE]
  e <- eigen((s + t(s)) / 2, symmetric = TRUE, only.values = TRUE)$values
  top <- max(eigen(info[b, b, drop = FALSE], symmetric = TRUE,
                   only.values = TRUE)$values)
  # A block with no information at all has rank 0.
  if (top <= 0) return(0L)
  sum(e / top > tol)
}

# Survival data of the second shape with two continuous covariates. `ipd`
# gives each patient-level arm: trt, study, and the mean and SD of x1 and
# x2 of its patients; `agd` each reconstructed arm, with its declared means
# and SDs. Patients are followed to `ipd_tau`, arms to `agd_tau`.
.ssi_data <- function(ipd, agd, n = 20L, ipd_tau = 5, agd_tau = 5,
                      n_int = 12L, seed = 2026, collinear = FALSE) {
  withr::local_seed(seed)
  draw <- function(m, tau) {
    t <- stats::rexp(m, 0.3)
    list(time = pmin(t, tau), status = as.integer(t < tau))
  }
  frames <- lapply(seq_len(NROW(ipd)), function(a) {
    r <- ipd[a, ]
    tt <- draw(n, ipd_tau)
    x1 <- r$x1_mean + r$x1_sd * stats::rnorm(n)
    x2 <- if (collinear) 2 * x1 else r$x2_mean + r$x2_sd * stats::rnorm(n)
    data.frame(trt = r$trt, study = r$study, time = tt$time,
               status = tt$status, x1 = x1, x2 = x2)
  })
  # One source per patient-level study, which may hold several arms; none
  # when `ipd` is NULL.
  if (length(frames)) {
    frames <- split(do.call(rbind, frames),
                    factor(ipd$study[rep(seq_len(nrow(ipd)), each = n)],
                           levels = unique(ipd$study)))
  }
  # A covariate constant over the patients is the point of some designs.
  ipd_obj <- lapply(unname(frames), function(d) {
    suppressWarnings(set_ipd(d, "trt", covariates = c("x1", "x2"),
                             family = "survival", time = "time",
                             status = "status", study = "study"))
  })
  agd_obj <- lapply(seq_len(nrow(agd)), function(a) {
    r <- agd[a, ]
    tt <- draw(30L, agd_tau)
    set_agd_surv(data.frame(trt = r$trt, study = r$study, time = tt$time,
                            status = tt$status, x1_mean = r$x1_mean,
                            x1_sd = r$x1_sd, x2_mean = r$x2_mean,
                            x2_sd = r$x2_sd),
                 "trt", time = "time", status = "status",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(if (length(ipd_obj)) ipd_obj, agd_obj))
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}

# The units of `dat` for .ssi_info(): each patient followed to its own time,
# each reconstructed arm to its last time, the arms' shape groups those of
# the package, the covariates centered at the patients' means (without
# patients, at the points').
.ssi_units <- function(dat, aux_by) {
  layout <- mlumr:::.layout_skeleton(dat, model = "spfa")
  rows <- mlumr:::.layout_rows(dat)
  group <- mlumr:::.survival_arm_shape_group(dat, layout, aux_by)
  covs <- dat$covariates
  ipd <- dat$ipd$data
  pts <- dat$integration_points
  center <- if (is.null(ipd)) apply(pts, 3L, mean) else
    colMeans(as.matrix(ipd[, covs]))
  pseudo <- dat$agd$pseudo_ipd
  patients <- lapply(seq_len(NROW(ipd)), function(i) {
    list(X = matrix(as.numeric(ipd[i, covs]) - center, 1L),
         mu = rows$arm_ipd[[i]], group = group[[rows$arm_ipd[[i]]]],
         tau = ipd$.time[[i]], entry = ipd$.delay_time[[i]] %||% 0,
         weight = 1)
  })
  arms <- lapply(seq_len(dim(pts)[[1L]]), function(a) {
    arm <- dat$agd$data$.arm[[a]]
    list(X = sweep(matrix(pts[a, , ], dim(pts)[[2L]]), 2L, center),
         mu = rows$arm_agd[[a]], group = group[[rows$arm_agd[[a]]]],
         tau = max(pseudo$.time[pseudo$.arm == arm]),
         entry = min(pseudo$.delay_time[pseudo$.arm == arm] %||% 0),
         weight = 30)
  })
  list(units = c(patients, arms), n_mu = nrow(rows$arms),
       n_group = max(group))
}

# The ranks of the shape regression block of covariate `zcol` at zero
# shape coefficients and slopes, and at `n_draws` generic draws (seed 2026).
.ssi_ranks <- function(dat, aux_by, dist, zcol = 1L, knots = NULL,
                       n_draws = 3L) {
  u <- .ssi_units(dat, aux_by)
  J <- if (dist == "mspline") {
    length(knots$internal) + (knots$degree %||% 3L) + 1L
  }
  L <- .ssi_layout(u$n_mu, length(dat$covariates), u$n_group, length(zcol),
                   dist, J)
  withr::local_seed(2026)
  vapply(0:n_draws, function(k) {
    zero <- k == 0L
    th <- numeric(L$p)
    th[L$mu] <- -1.5 + if (zero) 0 else stats::rnorm(L$n_mu, 0, 0.2)
    th[L$beta] <- if (zero) 0 else stats::rnorm(L$K, 0, 0.3)
    th[L$shape] <- switch(
      dist,
      gengamma = c(log(stats::runif(L$G, 0.6, 1.2)),
                   log(stats::runif(L$G, 0.5, 2))),
      mspline = stats::rnorm(length(L$shape), 0, 0.3),
      log(stats::runif(L$G, 0.8, 1.4))
    )
    th[L$gamma] <- if (zero) 0 else stats::rnorm(length(L$gamma), 0, 0.3)
    .ssi_gamma_rank(.ssi_info(th, u$units, L, zcol, knots), L)
  }, integer(1))
}

# The data with covariate `x1` moved to `scale * x1 + shift` everywhere it
# is stored: the patients, the integration points and the declared means
# and SDs of the aggregate arms. With `collinear`, `x2` is set to `2 * x1`
# afterwards, so the two stay exactly collinear on the stored values.
.ssi_transform <- function(dat, scale = 1, shift = 0, collinear = FALSE) {
  move <- function(v) scale * v + shift
  dat$ipd$data$x1 <- move(dat$ipd$data$x1)
  pts <- dat$integration_points
  pts[, , 1L] <- move(pts[, , 1L])
  agd <- dat$agd$data
  agd$x1_mean <- move(agd$x1_mean)
  agd$x1_sd <- scale * agd$x1_sd
  if (collinear) {
    dat$ipd$data$x2 <- 2 * dat$ipd$data$x1
    pts[, , 2L] <- 2 * pts[, , 1L]
    agd$x2_mean <- 2 * agd$x1_mean
    agd$x2_sd <- 2 * agd$x1_sd
  }
  dat$integration_points <- pts
  dat$agd$data <- agd
  dat
}

# What mlumr() does with a table of verdicts: stop on FALSE, warn on NA.
.ssi_decision <- function(identified) {
  if (any(identified %in% FALSE)) "stop" else
    if (anyNA(identified)) "warn" else "fit"
}

# Multiply imputed survival data of the second shape: treatment A in S1,
# 40 patients, half followed to time 1 and half to time 5; B and C
# reconstructed over 6. In imputation 1 the long-followed patients vary in
# x1; in imputation 2 only the short-followed ones do, with the same
# overall spread. `ks` gives the imputations.
.ssi_imputed_reach <- function(ks = 1:2) {
  withr::local_seed(2026)
  long <- rep(c(FALSE, TRUE), each = 20)
  time <- ifelse(long, stats::runif(40, 4, 5), stats::runif(40, 0.1, 1))
  wave <- rep(c(-1, 1), 10)
  x2 <- stats::rnorm(40)
  frame <- function(k) {
    x1 <- if (k == 1L) ifelse(long, wave, 0) else ifelse(long, 0, wave)
    data.frame(trt = "A", study = "S1", time = time, status = 1L, x1 = x1,
               x2 = x2)
  }
  ipd <- suppressWarnings(set_ipd(imputations(lapply(ks, frame)), "trt",
                                  covariates = c("x1", "x2"),
                                  family = "survival", time = "time",
                                  status = "status", study = "study"))
  agd <- lapply(c(B = "S2", C = "S3"), function(s) {
    d <- data.frame(trt = if (s == "S2") "B" else "C", study = s,
                    time = stats::runif(30, 0.1, 6), status = 1L,
                    x1_mean = 0, x1_sd = 0.7, x2_mean = 0, x2_sd = 1)
    set_agd_surv(d, "trt", time = "time", status = "status",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), unname(agd)))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}

# Survival data of one shape group (aux_by = "none") for a flexible
# baseline: treatment A in S1, whose `n_early` patients are followed to
# before `knot` and vary in x1, and whose `n_late` patients, followed past
# it, have x1 = 0; B and C reconstructed over 5 with every point at x1 = 0.
.ssi_early_only <- function(n_early = 40L, n_late = 40L, knot = 2) {
  withr::local_seed(2026)
  ipd <- data.frame(
    trt = "A", study = "S1",
    time = c(stats::runif(n_early, 0.1, 0.95 * knot),
             stats::runif(n_late, knot + 0.5, 5)),
    status = 1L,
    x1 = c(stats::rnorm(n_early), rep(0, n_late)),
    x2 = stats::rnorm(n_early + n_late)
  )
  ipd <- set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
                 time = "time", status = "status", study = "study")
  agd <- lapply(c("S2", "S3"), function(s) {
    d <- data.frame(trt = if (s == "S2") "B" else "C", study = s,
                    time = stats::runif(30, 0.1, 5), status = 1L,
                    x1_mean = 0, x1_sd = 0, x2_mean = 0, x2_sd = 1)
    set_agd_surv(d, "trt", time = "time", status = "status",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), agd))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}

# One shape group (aux_by = "none"): treatment A in S1, whose `n_vary`
# patients vary in x1 and enter at `entry` (exiting between `entry` + 0.3
# and 5), and whose `n_rest` patients have x1 = 0 and are followed from 0
# over the whole support; B and C reconstructed over 5, every point at
# x1 = 0 unless `arm_sd` > 0, when B's points vary and its reconstructed
# patients enter at `arm_entry`.
.ssi_entry_data <- function(entry, n_vary = 40L, n_rest = 40L, arm_sd = 0,
                            arm_entry = 0) {
  withr::local_seed(2026)
  ipd <- data.frame(
    trt = "A", study = "S1",
    time = c(stats::runif(n_vary, entry + 0.3, 5),
             stats::runif(n_rest, 0.1, 5)),
    status = 1L, entry = c(rep(entry, n_vary), rep(0, n_rest)),
    x1 = c(if (arm_sd > 0) rep(0, n_vary) else stats::rnorm(n_vary),
           rep(0, n_rest)),
    x2 = stats::rnorm(n_vary + n_rest)
  )
  # x1 constant over the patients is the point of the arm case.
  ipd <- suppressWarnings(set_ipd(
    ipd, "trt", covariates = c("x1", "x2"), family = "survival",
    time = "time", status = "status", entry_time = "entry", study = "study"
  ))
  agd <- lapply(c("S2", "S3"), function(s) {
    varies <- s == "S2" && arm_sd > 0
    start <- if (varies) arm_entry else 0
    d <- data.frame(trt = if (s == "S2") "B" else "C", study = s,
                    time = stats::runif(30, start + 0.3, 5), status = 1L,
                    entry = start, x1_mean = 0,
                    x1_sd = if (varies) arm_sd else 0, x2_mean = 0,
                    x2_sd = 1)
    set_agd_surv(d, "trt", time = "time", status = "status",
                 entry_time = "entry", cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), agd))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}

# The shape coefficients the expected information identifies one at a
# time at zero coefficients and slopes: each profiled over every other
# parameter, the other shape coefficients included.
.ssi_known_at_zero <- function(dat, aux_by, dist, zcol = 1L, knots = NULL,
                               tol = 1e-7) {
  u <- .ssi_units(dat, aux_by)
  J <- if (dist == "mspline") {
    length(knots$internal) + (knots$degree %||% 3L) + 1L
  }
  L <- .ssi_layout(u$n_mu, length(dat$covariates), u$n_group, length(zcol),
                   dist, J)
  th <- numeric(L$p)
  th[L$mu] <- -1.5
  th[L$shape] <- if (dist == "mspline") 0 else log(1.1)
  info <- .ssi_info(th, u$units, L, zcol, knots)
  sum(vapply(L$gamma, function(j) {
    n <- setdiff(seq_len(nrow(info)), j)
    s <- info[j, j] - info[j, n, drop = FALSE] %*%
      MASS::ginv(info[n, n, drop = FALSE]) %*% info[n, j, drop = FALSE]
    # Relative to the largest information of any parameter, so that a
    # coefficient with no information at all (rounding only) is not known.
    s > tol * max(diag(info))
  }, logical(1)))
}

# As .ssi_entry_data(), with two sets of varying patients: 40 followed from
# 0 to before time 0.9 and 40 entering at 2.5, beside 40 at x1 = 0 followed
# over the whole support.
.ssi_two_window_data <- function() {
  withr::local_seed(2026)
  ipd <- data.frame(
    trt = "A", study = "S1",
    time = c(stats::runif(40, 0.2, 0.9), stats::runif(40, 2.8, 5),
             stats::runif(40, 0.1, 5)),
    status = 1L, entry = c(rep(0, 40), rep(2.5, 40), rep(0, 40)),
    x1 = c(stats::rnorm(80), rep(0, 40)), x2 = stats::rnorm(120)
  )
  ipd <- set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
                 time = "time", status = "status", entry_time = "entry",
                 study = "study")
  agd <- lapply(c("S2", "S3"), function(s) {
    d <- data.frame(trt = if (s == "S2") "B" else "C", study = s,
                    time = stats::runif(30, 0.3, 5), status = 1L, entry = 0,
                    x1_mean = 0, x1_sd = 0, x2_mean = 0, x2_sd = 1)
    set_agd_surv(d, "trt", time = "time", status = "status",
                 entry_time = "entry", cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), agd))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}

# One shape group: 40 patients followed from 0 to before time 1.8 and 40
# entering at 2.5, both varying in x1; x2 is 0 for the early patients and
# x1 for the late ones; the reconstructed arms' points are all 0. With one
# internal knot at 2, the late patients reach only the second piece, where
# the slope of x2 absorbs the shift of the shape coefficient of x1.
.ssi_absorbed_data <- function() {
  withr::local_seed(2026)
  x1 <- stats::rnorm(80)
  late <- rep(c(FALSE, TRUE), each = 40)
  ipd <- data.frame(
    trt = "A", study = "S1",
    time = ifelse(late, stats::runif(80, 2.8, 5), stats::runif(80, 0.2, 1.8)),
    status = 1L, entry = ifelse(late, 2.5, 0), x1 = x1,
    x2 = ifelse(late, x1, 0)
  )
  ipd <- set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
                 time = "time", status = "status", entry_time = "entry",
                 study = "study")
  agd <- lapply(c("S2", "S3"), function(s) {
    d <- data.frame(trt = if (s == "S2") "B" else "C", study = s,
                    time = stats::runif(30, 0.3, 5), status = 1L, entry = 0,
                    x1_mean = 0, x1_sd = 0, x2_mean = 0, x2_sd = 0)
    set_agd_surv(d, "trt", time = "time", status = "status",
                 entry_time = "entry", cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"),
                 cov_types = c("continuous", "continuous"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), agd))
  suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE, cor = diag(2), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}
