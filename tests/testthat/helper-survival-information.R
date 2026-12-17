# The expected Fisher information of reconstructed survival arms at a fixed
# baseline, with no Stan: the evidence for the rule check_identification()
# applies to survival data (one location profile per arm).
#
# Each arm k is a mixture over its integration points x_km (rows of a
# matrix), S_k(t) = mean_m S0(t | mu + x_km' beta), observed to `tau` with
# administrative censoring there. The information of one patient of arm k is
#   int_0^tau s(t) s(t)' f_k(t) dt + S_k(tau) s_S s_S',
# with s the score of log f_k(t) (and s_S of log S_k(tau)), integrated on a
# log-time grid. The parameters are the intercept (one shared by the arms,
# or one per arm), the slopes, and the log shape (none when it is known,
# one shared by the arms, or one per arm).
#
# dist: "exponential", "weibull" (proportional hazards) or "lognormal"
# (accelerated failure time; the shape is the log SD).
.si_info <- function(arms, beta, dist = "weibull", shape = "shared",
                     intercept = "shared", mu = 0, log_shape = log(1.3),
                     tau = 5, n_grid = 3000L) {
  K <- length(beta)
  A <- length(arms)
  n_shape <- if (dist == "exponential" || shape == "known") 0L else
    if (shape == "shared") 1L else A
  n_mu <- if (intercept == "shared") 1L else A
  p <- n_mu + K + n_shape
  u <- seq(log(1e-5), log(tau), length.out = n_grid)
  tt <- exp(u)
  du <- u[[2L]] - u[[1L]]
  wq <- rep(du, n_grid)
  wq[c(1L, n_grid)] <- du / 2
  info <- matrix(0, p, p)
  for (a in seq_len(A)) {
    X <- arms[[a]]
    M <- nrow(X)
    eta <- mu + drop(X %*% beta)
    mu_col <- if (n_mu == 1L) 1L else a
    s_col <- if (n_shape == 0L) NA else if (shape == "shared") n_mu + K + 1L
    else n_mu + K + a
    part <- function(t, density) {
      if (dist == "lognormal") {
        sig <- exp(log_shape)
        z <- outer(log(t), eta, "-") / sig
        if (density) {
          lc <- stats::dnorm(z, log = TRUE) - log_shape - log(t)
          de <- z / sig
          ds <- z^2 - 1
        } else {
          lc <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
          lam <- exp(stats::dnorm(z, log = TRUE) - lc)
          de <- lam / sig
          ds <- lam * z
        }
      } else {
        al <- if (dist == "exponential") 1 else exp(log_shape)
        H <- exp(outer(al * log(t), eta, "+"))
        lt <- matrix(log(t), length(t), M)
        if (density) {
          lc <- log(al) + (al - 1) * lt +
            matrix(eta, length(t), M, byrow = TRUE) - H
          de <- 1 - H
          ds <- 1 + al * lt - H * al * lt
        } else {
          lc <- -H
          de <- -H
          ds <- -H * al * lt
        }
      }
      top <- apply(lc, 1L, max)
      w <- exp(lc - top)
      tot <- rowSums(w)
      w <- w / tot
      score <- matrix(0, length(t), p)
      score[, mu_col] <- rowSums(w * de)
      for (j in seq_len(K)) score[, n_mu + j] <- drop((w * de) %*% X[, j])
      if (!is.na(s_col)) score[, s_col] <- rowSums(w * ds)
      list(logp = top + log(tot) - log(M), score = score)
    }
    f <- part(tt, TRUE)
    info <- info + crossprod(f$score * sqrt(exp(f$logp) * tt * wq))
    s <- part(tau, FALSE)
    info <- info + exp(s$logp) * crossprod(s$score)
  }
  list(info = info, beta = n_mu + seq_len(K))
}

# The slopes' information once the intercepts and shapes are profiled out,
# and its eigenvalues on the scale of the unprofiled slope block, so that a
# zero matrix has rank 0.
.si_slope_eigen <- function(res) {
  I <- res$info
  b <- res$beta
  n <- setdiff(seq_len(nrow(I)), b)
  S <- I[b, b, drop = FALSE] -
    I[b, n, drop = FALSE] %*% solve(I[n, n, drop = FALSE],
                                    I[n, b, drop = FALSE])
  e <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
  e / max(eigen(I[b, b, drop = FALSE], symmetric = TRUE,
                only.values = TRUE)$values)
}

.si_rank <- function(res, tol = 1e-8) sum(.si_slope_eigen(res) > tol)

# Survival data of the second shape: treatment A in a patient-level study S1,
# and treatment B in one aggregate study per row of `b`, with the declared
# covariate summaries `x1_mean`, `x1_sd` (continuous) and `x2_mean` (binary)
# of each. The times are simulated with zero slopes; the check does not read
# them.
.si_data <- function(b, n_int = 16L, seed = 2026) {
  withr::local_seed(seed)
  n <- 40L
  ipd <- data.frame(trt = "A", study = "S1",
                    time = stats::rexp(n, 0.3), status = 1L,
                    x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1L, 0.5))
  ipd <- set_ipd(ipd, "trt", covariates = c("x1", "x2"), family = "survival",
                 time = "time", status = "status", study = "study")
  agd <- lapply(seq_len(nrow(b)), function(k) {
    d <- data.frame(trt = "B", study = paste0("S", k + 1L),
                    time = stats::rexp(30L, 0.3), status = 1L,
                    x1_mean = b$x1_mean[[k]], x1_sd = b$x1_sd[[k]],
                    x2_mean = b$x2_mean[[k]])
    set_agd_surv(d, "trt", time = "time", status = "status",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), study = "study")
  })
  dat <- suppressMessages(combine_data(list(ipd), agd))
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# The integration points of the aggregate arms of treatment B, one matrix
# per arm, centered on the IPD means so the intercept sits mid-data.
.si_arms <- function(dat) {
  x <- dat$integration_points
  rows <- which(dat$agd$data[[".trt"]] == "B")
  center <- colMeans(as.matrix(dat$ipd$data[, dat$covariates]))
  lapply(rows, function(k) sweep(matrix(x[k, , ], dim(x)[[2L]]), 2L, center))
}

# The same covariate design declared as a binary outcome: the same studies,
# the same declared summaries and the same integration points.
.si_as_binary <- function(dat) {
  ipd <- dat$ipd$data
  ipd$y <- ipd$.status %% 2L
  ipd_obj <- set_ipd(ipd, ".trt", "y", dat$covariates, family = "binomial",
                     study = ".study")
  agd <- lapply(split(dat$agd$data, dat$agd$data[[".study"]]), function(r) {
    r$n <- 30L
    r$r <- 10L
    set_agd(r, ".trt", outcome_n = "n", outcome_r = "r", family = "binomial",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            cov_types = c("continuous", "binary"), study = ".study")
  })
  out <- suppressMessages(combine_data(list(ipd_obj), unname(agd)))
  suppressWarnings(add_integration(
    out, n_int = dim(dat$integration_points)[[2L]], verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}
