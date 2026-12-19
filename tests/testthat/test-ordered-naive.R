# naive() for ordered categorical outcomes: the binary benchmark at each
# dichotomy, category differences, and the unadjusted shift of one cumulative
# link model. Every expected value is formed here from the definitions, not
# from the code under test.

.onv_cats <- c("none", "mild", "moderate", "severe")

.onv_ipd <- function(trt, study, prob, n, seed) {
  set.seed(seed)
  df <- data.frame(trt = trt, study = study, x = stats::rnorm(n),
                   y = sample(.onv_cats, n, replace = TRUE, prob = prob))
  set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
          categories = .onv_cats)
}

.onv_agd <- function(counts, trt, study) {
  counts <- matrix(counts, ncol = 4L)
  df <- data.frame(trt = rep_len(trt, nrow(counts)),
                   study = rep_len(study, nrow(counts)),
                   c1 = counts[, 1L], c2 = counts[, 2L], c3 = counts[, 3L],
                   c4 = counts[, 4L], x_mean = 0.1, x_sd = 1)
  set_agd(df, "trt", family = "ordered", outcome_r = c("c1", "c2", "c3", "c4"),
          categories = .onv_cats, cov_means = "x_mean", cov_sds = "x_sd",
          study = "study")
}

# Three treatments, every category reported: two patient-level arms, an
# aggregate arm of two rows and an aggregate arm of B in a fourth study.
# With `boundary`, C's second row has no patient in the last category.
.onv_complete <- function(boundary = TRUE) {
  combine_data(
    list(.onv_ipd("A", "S1", c(0.3, 0.3, 0.2, 0.2), 70, 2026),
         .onv_ipd("B", "S2", c(0.1, 0.2, 0.3, 0.4), 60, 2027)),
    list(.onv_agd(rbind(c(10, 14, 12, 8), c(9, 6, 5, if (boundary) 0 else 2)),
                  "C", "S3"),
         .onv_agd(c(20, 10, 6, 5), "B", "S4"))
  )
}

# Category counts of each arm, in the order of the arms of the data.
.onv_arm_rows <- function(dat) {
  lay <- .layout_skeleton(dat, model = "spfa", intercepts = "study")
  lapply(seq_len(nrow(dat$arms)), function(a) {
    ipd <- dat$ipd$data[lay$arm_ipd == a, , drop = FALSE]
    if (nrow(ipd)) return(matrix(tabulate(ipd$.outcome, 4L), 1L))
    as.matrix(dat$agd$data[lay$arm_agd == a, paste0(".cat_", 1:4),
                           drop = FALSE])
  })
}

# Binary data at the dichotomy "above category k": patients y > k, and each
# aggregate row's count above k of its total. Arms whose rows do not all
# report the boundary are left out.
.onv_dichotomize <- function(dat, k) {
  lay <- .layout_skeleton(dat, model = "spfa", intercepts = "study")
  ipd <- dat$ipd$data
  ipd_list <- lapply(split(ipd, ipd$.study), function(d) {
    set_ipd(data.frame(trt = d$.trt, study = d$.study, x = d$x,
                       y = as.integer(d$.outcome > k)),
            "trt", "y", "x", study = "study")
  })
  agd <- dat$agd$data
  m <- as.matrix(agd[paste0(".cat_", 1:4)])
  ok_row <- !is.na(m[, k + 1L])
  ok_arm <- tapply(ok_row, agd$.arm, all)
  keep <- ok_arm[as.character(agd$.arm)]
  agd <- agd[keep, , drop = FALSE]
  m <- m[keep, , drop = FALSE]
  m[is.na(m)] <- 0
  above <- rowSums(m[, (k + 1L):4, drop = FALSE])
  agd_list <- lapply(split(seq_len(nrow(agd)), agd$.study), function(i) {
    set_agd(data.frame(trt = agd$.trt[i], study = agd$.study[i],
                       n = rowSums(m[i, , drop = FALSE]), r = above[i],
                       x_mean = agd$x_mean[i], x_sd = agd$x_sd[i]),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_sds = "x_sd", study = "study")
  })
  combine_data(ipd_list, agd_list)
}

# The ordered rows of one effect at cut k, named as the binary rows are.
.onv_at_cut <- function(res, eff, k) {
  cut <- paste("at least", .onv_cats[k + 1L])
  rows <- res[res$effect == eff & res$cut %in% cut, , drop = FALSE]
  rows$variable <- sub(paste0(", ", cut, "\\]$"), "]", rows$variable)
  rows
}

test_that("each cut gives the binary naive() of its dichotomy", {
  dat <- .onv_complete()
  res <- naive(dat)
  expect_s3_class(res, "mlumr_naive_network")
  V <- attr(res, "vcov")
  for (k in 1:3) {
    bin <- naive(.onv_dichotomize(dat, k))
    Vb <- attr(bin, "vcov")
    for (eff in c("LOR", "RD", "RR")) {
      ord <- .onv_at_cut(res, eff, k)
      b <- bin[bin$effect == eff, ]
      expect_identical(ord$variable, b$variable)
      for (col in c("estimate", "se", "lower", "upper")) {
        expect_equal(ord[[col]], b[[col]], tolerance = 1e-12,
                     info = paste(eff, k, col))
      }
      sel <- res$variable[res$effect == eff & res$cut %in%
                            paste("at least", .onv_cats[k + 1L])]
      expect_equal(unname(V[sel, sel]), unname(Vb[b$variable, b$variable]),
                   tolerance = 1e-12)
    }
  }
  # Pooled over the two arms of B, with patient weights.
  pooled <- naive(dat, pool = "treatment", weights = "n")
  for (k in 1:3) {
    bin <- naive(.onv_dichotomize(dat, k), pool = "treatment", weights = "n")
    for (eff in c("LOR", "RD", "RR")) {
      ord <- .onv_at_cut(pooled, eff, k)
      b <- bin[bin$effect == eff, ]
      expect_equal(ord$estimate, b$estimate, tolerance = 1e-12)
      expect_equal(ord$se, b$se, tolerance = 1e-12)
    }
  }
})

test_that("the covariance across cuts and categories is the multinomial one", {
  dat <- .onv_complete(boundary = FALSE)
  res <- naive(dat)
  V <- attr(res, "vcov")
  rows <- .onv_arm_rows(dat)
  # Cell probabilities and their multinomial covariance, row by row; an
  # arm's category probabilities are its rows' weighted by their patients.
  arm_cov <- function(m) {
    n_r <- rowSums(m)
    w <- n_r / sum(n_r)
    Reduce(`+`, lapply(seq_len(nrow(m)), function(r) {
      p <- m[r, ] / n_r[r]
      w[r]^2 * (diag(p) - outer(p, p)) / n_r[r]
    }))
  }
  arm_p <- function(m) colSums(m) / sum(m)
  # Exceedances are sums of cells: E[k, j] = 1 when j > k.
  E <- outer(1:3, 1:4, function(k, j) (j > k) * 1)
  a <- 1L
  b <- 3L
  for (k in 1:3) {
    for (l in 1:3) {
      qa <- E %*% arm_p(rows[[a]])
      qb <- E %*% arm_p(rows[[b]])
      ca <- (E %*% arm_cov(rows[[a]]) %*% t(E))[k, l]
      cb <- (E %*% arm_cov(rows[[b]]) %*% t(E))[k, l]
      expected <- ca / (qa[k] * (1 - qa[k]) * qa[l] * (1 - qa[l])) +
        cb / (qb[k] * (1 - qb[k]) * qb[l] * (1 - qb[l]))
      vk <- sprintf("lor[S1 (A) vs S3 (C), at least %s]", .onv_cats[k + 1L])
      vl <- sprintf("lor[S1 (A) vs S3 (C), at least %s]", .onv_cats[l + 1L])
      expect_equal(V[vk, vl], expected, tolerance = 1e-12)
    }
  }
  # Category differences: the cells themselves.
  pa <- arm_p(rows[[a]])
  pb <- arm_p(rows[[b]])
  cat_rows <- res[res$effect == "RD_CATEGORY" &
                    res$contrast == "S1 (A) vs S3 (C)", ]
  expect_equal(cat_rows$estimate, unname(pa - pb), tolerance = 1e-12)
  expect_identical(cat_rows$category, .onv_cats)
  expect_equal(unname(V[cat_rows$variable, cat_rows$variable]),
               unname(arm_cov(rows[[a]]) + arm_cov(rows[[b]])),
               tolerance = 1e-12)
  # Rows that share an arm covary through it: A vs B and A vs C at one cut
  # share A's variance.
  ab <- "rd[S1 (A) vs S2 (B), at least moderate]"
  ac <- "rd[S1 (A) vs S3 (C), at least moderate]"
  expect_equal(V[ab, ac], (E %*% arm_cov(rows[[a]]) %*% t(E))[2, 2],
               tolerance = 1e-12)
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  expect_gt(min(ev), -1e-12)
})

test_that("an arm at a boundary keeps a covariance of its corrected cuts", {
  # S3's second row has no patient in `severe`, and arm D has every patient
  # above `none`: their exceedances 0 and 1 are read at (r + 0.5) / (n + 1).
  dat <- combine_data(
    .onv_ipd("A", "S1", c(0.3, 0.3, 0.2, 0.2), 70, 2026),
    list(.onv_agd(c(0, 12, 10, 0), "D", "S5"),
         .onv_agd(c(10, 14, 12, 8), "C", "S3"))
  )
  res <- naive(dat)
  V <- attr(res, "vcov")
  n <- 22
  q <- c(1, 10 / 22, 0)
  q_eff <- c((n + 0.5) / (n + 1), 10 / 22, 0.5 / (n + 1))
  # The exceedances of a distribution, so a covariance of indicators.
  cov_d <- (outer(q_eff, q_eff, function(x, y) pmin(x, y)) -
              outer(q_eff, q_eff)) / n
  vars <- sprintf("rd[S1 (A) vs S5 (D), at least %s]", .onv_cats[-1L])
  rows <- .onv_arm_rows(dat)
  pa <- tabulate(rep(1:4, rows[[1]][1, ]), 4L) / sum(rows[[1]])
  qa <- rev(cumsum(rev(pa)))[-1L]
  cov_a <- (outer(qa, qa, function(x, y) pmin(x, y)) - outer(qa, qa)) /
    sum(rows[[1]])
  expect_equal(unname(V[vars, vars]), unname(cov_a + cov_d), tolerance = 1e-12)
  expect_equal(res$estimate[match(vars, res$variable)], qa - q,
               tolerance = 1e-12)
  ev <- eigen(V[!is.na(res$se), !is.na(res$se)], symmetric = TRUE,
              only.values = TRUE)$values
  expect_gt(min(ev), -1e-12)
  # A category difference lies in [-1, 1], and so does its interval.
  small <- combine_data(
    set_ipd(data.frame(trt = "A", study = "S1", x = c(0.1, 0.2, 0.3),
                       y = "none"), "trt", "y", "x", family = "ordered",
            study = "study", categories = .onv_cats),
    .onv_agd(c(0, 1, 1, 1), "B", "S2")
  )
  rd1 <- suppressWarnings(naive(small))
  rd1 <- rd1[rd1$effect == "RD_CATEGORY" & rd1$category == "none", ]
  expect_equal(rd1$estimate, 1)
  expect_gt(rd1$estimate + 1.96 * rd1$se, 1)
  expect_identical(rd1$upper, 1)
})

# The polr fit of complete counts: the arms as a factor, case weights.
.onv_polr <- function(rows, method) {
  cells <- do.call(rbind, lapply(seq_along(rows), function(a) {
    data.frame(arm = a, y = 1:4, w = colSums(rows[[a]]))
  }))
  cells <- cells[cells$w > 0, ]
  cells$arm <- factor(cells$arm, levels = seq_along(rows))
  cells$y <- factor(cells$y, levels = 1:4, ordered = TRUE)
  MASS::polr(y ~ arm, data = cells, weights = w, method = method,
             Hess = TRUE, control = list(reltol = 1e-15, maxit = 5000))
}

test_that("the shift is the polr fit of complete counts under each link", {
  skip_if_not_installed("MASS")
  dat <- .onv_complete()
  rows <- .onv_arm_rows(dat)
  pairs <- utils::combn(4L, 2L)
  arm_trt <- c(1L, 2L, 3L, 2L)
  labels <- c("S1 (A)", "S2 (B)", "S3 (C)", "S4 (B)")
  for (link in c("logit", "probit", "cloglog")) {
    method <- c(logit = "logistic", probit = "probit",
                cloglog = "loglog")[[link]]
    fit <- .onv_polr(rows, method)
    beta <- unname(c(0, stats::coef(fit)))
    res <- naive(dat, link = link)
    shift <- res[res$effect == "LINK_EFFECT", ]
    for (p in seq_len(ncol(pairs))) {
      i <- pairs[1L, p]
      j <- pairs[2L, p]
      # The table pairs the earlier treatment with the later.
      if (arm_trt[i] > arm_trt[j]) {
        tmp <- i
        i <- j
        j <- tmp
      }
      if (arm_trt[i] == arm_trt[j]) next
      v <- sprintf("link_effect[%s vs %s]", labels[i], labels[j])
      # Agreement in the coefficients to 1e-6, on their own scale.
      expect_lt(abs(shift$estimate[shift$variable == v] - (beta[i] - beta[j])),
                1e-6, label = paste(link, v))
    }
    # Where the two differ, the fitter's maximum is at least polr's: the
    # multinomial log likelihood less its coefficient is polr's.
    coefficient <- sum(vapply(rows, function(m) {
      sum(lgamma(rowSums(m) + 1)) - sum(lgamma(m + 1))
    }, numeric(1)))
    expect_gte(attr(res, "shift")$loglik - coefficient,
               as.numeric(stats::logLik(fit)) - 1e-9)
    # The model information agrees with polr's: mu_a - c_k = beta_a - zeta_k.
    vm <- attr(res, "shift")$vcov_model[1:4, 1:4]
    g <- c(1, -1, 0, 0)
    vb <- stats::vcov(fit)[1:3, 1:3]
    expect_equal(drop(g %*% vm %*% g), vb[1, 1], tolerance = 1e-4)
    expect_equal(unname(attr(res, "shift")$cut[-1L]),
                 unname(fit$zeta[-1L] - fit$zeta[1L]), tolerance = 1e-6)
  }
})

# The polr parameterization, P(Y <= k) = G(zeta_k - beta_arm), with
# theta = (beta_2, ..., beta_m, zeta_1, ..., zeta_3): G, its density g and
# g', from the definitions, for the three links (cloglog is polr's loglog).
.onv_links <- list(
  logit = list(G = stats::plogis, g = stats::dlogis,
               gp = function(z) stats::dlogis(z) * (1 - 2 * stats::plogis(z))),
  probit = list(G = stats::pnorm, g = stats::dnorm,
                gp = function(z) -z * stats::dnorm(z)),
  cloglog = list(G = function(z) exp(-exp(-z)),
                 g = function(z) exp(-z - exp(-z)),
                 gp = function(z) exp(-z - exp(-z)) * (exp(-z) - 1))
)

# The analytic score and Hessian of one cell's log probability:
# p = G(z_hi) - G(z_lo), z = zeta - beta_arm; the score is
# (g(z_hi) e_hi - g(z_lo) e_lo) / p and the Hessian
# (g'(z_hi) e_hi e_hi' - g'(z_lo) e_lo e_lo') / p - score score'.
.onv_cell <- function(theta, arm, y, n_arm, f) {
  n_beta <- n_arm - 1L
  beta <- c(0, theta[seq_len(n_beta)])
  zeta <- c(-Inf, theta[n_beta + 1:3], Inf)
  e <- function(k) {
    v <- numeric(length(theta))
    if (is.finite(zeta[k])) {
      v[n_beta + k - 1L] <- 1
      if (arm > 1L) v[arm - 1L] <- -1
    }
    v
  }
  at <- function(fun, z, inf) if (is.finite(z)) fun(z) else inf
  zl <- zeta[y] - beta[arm]
  zh <- zeta[y + 1L] - beta[arm]
  p <- at(f$G, zh, 1) - at(f$G, zl, 0)
  s <- (at(f$g, zh, 0) * e(y + 1L) - at(f$g, zl, 0) * e(y)) / p
  h <- (at(f$gp, zh, 0) * outer(e(y + 1L), e(y + 1L)) -
          at(f$gp, zl, 0) * outer(e(y), e(y))) / p - outer(s, s)
  list(s = s, h = h)
}

test_that("the shift's covariance with every row is its sandwich", {
  skip_if_not_installed("MASS")
  dat <- .onv_complete(boundary = FALSE)
  rows <- .onv_arm_rows(dat)
  n_arm <- length(rows)
  counts <- lapply(rows, colSums)
  for (link in c("logit", "probit", "cloglog")) {
    f <- .onv_links[[link]]
    fit <- .onv_polr(rows, c(logit = "logistic", probit = "probit",
                             cloglog = "loglog")[[link]])
    total <- function(theta) {
      s <- 0
      h <- 0
      for (a in seq_len(n_arm)) {
        for (y in which(counts[[a]] > 0)) {
          cc <- .onv_cell(theta, a, y, n_arm, f)
          s <- s + counts[[a]][y] * cc$s
          h <- h + counts[[a]][y] * cc$h
        }
      }
      list(s = s, h = h)
    }
    # polr's estimate, polished by Newton steps on the analytic score and
    # Hessian until the step is below 1e-14, so the reference is at the
    # maximum to rounding.
    theta <- unname(c(stats::coef(fit), fit$zeta))
    for (i in 1:50) {
      tt <- total(theta)
      step <- solve(-tt$h, tt$s)
      theta <- theta + step
      if (max(abs(step)) < 1e-14) break
    }
    A <- solve(-total(theta)$h)
    # Influence of each patient: the shift through its score, centered
    # within its row (each arm here is one row, or rows given as strata),
    # and the crude log odds through its indicators.
    infl <- list()
    for (a in seq_len(n_arm)) {
      m <- rows[[a]]
      n_a <- sum(m)
      q_a <- rev(cumsum(rev(colSums(m) / n_a)))[-1L]
      s <- t(vapply(1:4, function(y) {
        .onv_cell(theta, a, y, n_arm, f)$s
      }, numeric(length(theta))))
      for (r in seq_len(nrow(m))) {
        cnt <- m[r, ]
        n_r <- sum(cnt)
        s_bar <- colSums(cnt * s) / n_r
        q_row <- rev(cumsum(rev(cnt / n_r)))[-1L]
        for (y in which(cnt > 0)) {
          if_q <- ((y > 1:3) - q_row) / n_a
          infl[[length(infl) + 1L]] <- list(
            w = cnt[y], arm = a, theta = drop(A %*% (s[y, ] - s_bar)),
            lor = if_q / (q_a * (1 - q_a))
          )
        }
      }
    }
    # Rows: link_effect of S1 (A) vs S2 (B), and lor of S1 (A) vs S3 (C) at
    # each cut.
    vars <- c("link_effect[S1 (A) vs S2 (B)]",
              sprintf("lor[S1 (A) vs S3 (C), at least %s]", .onv_cats[-1L]))
    g_shift <- c(-1, 0, 0, rep(0, 3))
    expected <- Reduce(`+`, lapply(infl, function(z) {
      v <- c(sum(g_shift * z$theta),
             if (z$arm == 1L) z$lor else if (z$arm == 3L) -z$lor else
               numeric(3))
      z$w * outer(v, v)
    }))
    res <- naive(dat, link = link)
    V <- attr(res, "vcov")
    # The reference is analytic at a maximum polished to rounding, so its
    # error is a few units of 1e-15; the fitter stops when its Newton step
    # is below 1e-10. A finite-difference reference (nested differences)
    # carries rounding error near 1e-5 that differs between platforms.
    expect_equal(unname(V[vars, vars]), unname(expected), tolerance = 1e-8,
                 info = link)
  }
})

test_that("the shift's covariance does not depend on where the fitter starts", {
  dat <- .onv_complete(boundary = FALSE)
  base <- naive(dat)
  fitter <- .fit_ordered_ml
  # A stopping tolerance far looser than the default, and a quasi-Newton
  # phase cut short so that the Newton steps start from another point.
  for (ctl in list(list(reltol = 1e-6), list(maxit = 3L))) {
    local_mocked_bindings(.fit_ordered_ml = function(...) {
      fitter(..., control = ctl)
    })
    alt <- naive(dat)
    expect_equal(attr(alt, "vcov"), attr(base, "vcov"), tolerance = 1e-8)
    expect_equal(alt$estimate, base$estimate, tolerance = 1e-8)
  }
})

test_that("merged categories enter the shift as reported groups", {
  dat <- combine_data(
    list(.onv_ipd("A", "S1", c(0.3, 0.3, 0.2, 0.2), 70, 2026),
         .onv_ipd("B", "S2", c(0.1, 0.2, 0.3, 0.4), 60, 2027)),
    list(.onv_agd(rbind(c(10, NA, 12, 8), c(9, 6, NA, 4)), "C", "S3"),
         .onv_agd(c(20, NA, NA, 11), "B", "S4"))
  )
  rows <- .onv_arm_rows(dat)
  # The grouped multinomial likelihood from the definitions: a group of
  # categories l..u has probability F(mu - c_(l-1)) - F(mu - c_u).
  for (link in c("logit", "probit", "cloglog")) {
    cdf <- switch(link, logit = stats::plogis, probit = stats::pnorm,
                  cloglog = function(z) 1 - exp(-exp(z)))
    nll <- function(th) {
      mu <- th[1:4]
      cut <- c(-Inf, 0, cumsum(exp(th[5:6])), Inf)
      out <- 0
      for (a in 1:4) {
        for (r in seq_len(nrow(rows[[a]]))) {
          cnt <- rows[[a]][r, ]
          starts <- which(!is.na(cnt))
          ends <- c(starts[-1L] - 1L, 4L)
          for (g in seq_along(starts)) {
            p <- cdf(mu[a] - cut[starts[g]]) - cdf(mu[a] - cut[ends[g] + 1L])
            out <- out - cnt[starts[g]] * log(p)
          }
        }
      }
      out
    }
    opt <- stats::optim(c(0, 0, 0, 0, 0, 0), nll, method = "BFGS",
                        control = list(reltol = 1e-15, maxit = 10000))
    opt <- stats::optim(opt$par, nll, method = "Nelder-Mead",
                        control = list(reltol = 1e-15, maxit = 20000))
    opt <- stats::optim(opt$par, nll, method = "BFGS",
                        control = list(reltol = 1e-15, maxit = 10000))
    res <- naive(dat, link = link)
    sh <- attr(res, "shift")
    expect_equal(unname(sh$mu), opt$par[1:4], tolerance = 1e-5, info = link)
    ab <- res$estimate[res$variable == "link_effect[S1 (A) vs S3 (C)]"]
    expect_equal(ab, opt$par[1] - opt$par[3], tolerance = 1e-5)
  }
  res <- naive(dat)
  # Arms whose rows merge a boundary give no row at that cut; a category
  # needs both of its boundaries in every row.
  merged <- res[res$contrast == "S1 (A) vs S3 (C)", ]
  available <- !is.na(merged$estimate)
  names(available) <- ifelse(is.na(merged$cut), merged$category, merged$cut)
  # S3's first row reports the boundaries above `mild` and `moderate`, its
  # second those above `none` and `moderate`: only the last is common.
  expect_identical(
    unname(available[merged$effect == "LOR"]), c(FALSE, FALSE, TRUE)
  )
  expect_identical(unname(available[merged$effect == "RD_CATEGORY"]),
                   c(FALSE, FALSE, FALSE, TRUE))
  expect_match(merged$note[merged$effect == "LOR"][1],
               paste("not available: the rows of S3 \\(C\\) do not report",
                     "the boundary between categories `none` and `mild`"))
  expect_match(merged$note[merged$effect == "RD_CATEGORY"][1],
               "do not report category `none` apart from its neighbors")
  # S4's row reports only the boundary above `moderate`.
  b4 <- res[res$contrast == "S1 (A) vs S4 (B)" & res$effect == "RD_CATEGORY", ]
  expect_identical(!is.na(b4$estimate), c(FALSE, FALSE, FALSE, TRUE))
  # The arm table counts each arm on the partition all its rows report.
  arms <- attr(res, "arms")
  expect_identical(unlist(arms[arms$label == "S3 (C)",
                               paste0("n[", .onv_cats, "]")], use.names = FALSE),
                   c(37, NA, NA, 12))
  ex <- attr(res, "exceedance")
  expect_identical(is.na(ex$proportion[ex$label == "S3 (C)"]),
                   c(TRUE, TRUE, FALSE))
})

test_that("an empty extreme category of one arm leaves the shift finite", {
  skip_if_not_installed("MASS")
  # 30, 40, 30 against 0, 45, 55 in three categories: a finite shift.
  cats <- c("low", "mid", "high")
  df <- data.frame(trt = "A", study = "S1", x = seq_len(100) / 100,
                   y = rep(cats, c(30, 40, 30)))
  ipd <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                 categories = cats)
  agd <- set_agd(data.frame(trt = "B", study = "S2", c1 = 0, c2 = 45,
                            c3 = 55, x_mean = 0.5, x_sd = 0.3),
                 "trt", family = "ordered", outcome_r = c("c1", "c2", "c3"),
                 categories = cats, cov_means = "x_mean", cov_sds = "x_sd",
                 study = "study")
  res <- naive(combine_data(ipd, agd))
  cells <- data.frame(arm = factor(c(1, 1, 1, 2, 2)),
                      y = factor(c(1, 2, 3, 2, 3), ordered = TRUE),
                      w = c(30, 40, 30, 45, 55))
  fit <- MASS::polr(y ~ arm, data = cells, weights = w,
                    control = list(reltol = 1e-15))
  shift <- res$estimate[res$effect == "LINK_EFFECT"]
  expect_equal(shift, -unname(stats::coef(fit)), tolerance = 1e-6)
  expect_equal(shift, -1.4614, tolerance = 1e-4)
})

test_that("crude contrasts stay when the shift has no finite maximum", {
  # Every patient of C is in the highest category: its intercept diverges.
  dat <- combine_data(
    list(.onv_ipd("A", "S1", c(0.3, 0.3, 0.2, 0.2), 70, 2026),
         .onv_ipd("B", "S2", c(0.1, 0.2, 0.3, 0.4), 60, 2027)),
    .onv_agd(c(0, 0, 0, 25), "C", "S3")
  )
  expect_warning(res <- naive(dat),
                 "The unadjusted shift of naive\\(\\) is not reported")
  shift <- res[res$effect == "LINK_EFFECT", ]
  expect_true(all(is.na(shift$estimate)))
  expect_true(all(shift$adjustment == "not available"))
  expect_match(shift$note[1], "proportional odds shift has no finite maximum")
  lor <- res[res$effect == "LOR" & res$contrast == "S1 (A) vs S3 (C)", ]
  q_c <- (25 + 0.5) / (25 + 1)
  rows <- .onv_arm_rows(dat)
  qa <- rev(cumsum(rev(colSums(rows[[1]]) / sum(rows[[1]]))))[-1L]
  expect_equal(lor$estimate, stats::qlogis(qa) - stats::qlogis(q_c),
               tolerance = 1e-12)
  expect_null(attr(res, "shift")$mu)
  expect_match(attr(res, "shift")$reason, "not finite")
})

test_that("pooled rows are the weighted means of their pairs", {
  dat <- .onv_complete()
  wts <- c(S1 = 1, S2 = 2, S3 = 1, S4 = 3)
  pooled <- naive(dat, pool = "treatment", weights = wts)
  each <- naive(dat)
  V <- attr(each, "vcov")
  wb <- c(S2 = 2, S4 = 3) / 5
  for (eff in c("lor[%s vs %s, at least moderate]", "link_effect[%s vs %s]",
                "rd_category[%s vs %s, mild]")) {
    parts <- sprintf(eff, "S1 (A)", c("S2 (B)", "S4 (B)"))
    est <- sum(wb * each$estimate[match(parts, each$variable)])
    var <- drop(wb %*% V[parts, parts] %*% wb)
    v <- sprintf(eff, "A", "B")
    expect_equal(pooled$estimate[pooled$variable == v], est, tolerance = 1e-12)
    expect_equal(pooled$se[pooled$variable == v], sqrt(var), tolerance = 1e-9)
  }
  expect_identical(unique(pooled$averaged_on[pooled$effect == "RR"]),
                   "log probability")
  expect_identical(unique(pooled$averaged_on[pooled$effect == "LINK_EFFECT"]),
                   "link scale")
  expect_identical(unique(pooled$averaged_on[pooled$effect == "RD_CATEGORY"]),
                   "probability")
})

test_that("two categories give the binary benchmark, link contrast included", {
  cats <- c("no", "yes")
  set.seed(2026)
  df <- data.frame(trt = "A", study = "S1", x = stats::rnorm(80),
                   y = sample(cats, 80, replace = TRUE, prob = c(0.6, 0.4)))
  ipd <- set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
                 categories = cats)
  agd <- set_agd(data.frame(trt = "B", study = "S2", c1 = 55, c2 = 45,
                            x_mean = 0, x_sd = 1),
                 "trt", family = "ordered", outcome_r = c("c1", "c2"),
                 categories = cats, cov_means = "x_mean", cov_sds = "x_sd",
                 study = "study")
  bin <- combine_data(
    set_ipd(transform(df, y = as.integer(y == "yes")), "trt", "y", "x",
            study = "study"),
    set_agd(data.frame(trt = "B", study = "S2", n = 100, r = 45, x_mean = 0,
                       x_sd = 1), "trt", outcome_n = "n", outcome_r = "r",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  )
  for (link in c("logit", "probit", "cloglog")) {
    res <- naive(combine_data(ipd, agd), link = link)
    two <- naive(bin, link = link)
    le <- res[res$effect == "LINK_EFFECT", ]
    expect_equal(le$estimate, two$estimate, tolerance = 1e-12)
    expect_equal(le$se, two$se, tolerance = 1e-12)
    expect_equal(res$estimate[res$effect == "RD"], two$rd, tolerance = 1e-12)
    expect_equal(res$se[res$effect == "RD"], two$rd_se, tolerance = 1e-12)
    expect_equal(log(res$estimate[res$effect == "RR"]), two$log_rr,
                 tolerance = 1e-12)
    expect_equal(res$se[res$effect == "RR"], two$log_rr_se, tolerance = 1e-12)
    expect_null(attr(res, "shift"))
  }
  # An arm with no event: the link contrast reads the corrected proportion.
  agd0 <- set_agd(data.frame(trt = "B", study = "S2", c1 = 30, c2 = 0,
                             x_mean = 0, x_sd = 1),
                  "trt", family = "ordered", outcome_r = c("c1", "c2"),
                  categories = cats, cov_means = "x_mean", cov_sds = "x_sd",
                  study = "study")
  bin0 <- combine_data(
    set_ipd(transform(df, y = as.integer(y == "yes")), "trt", "y", "x",
            study = "study"),
    set_agd(data.frame(trt = "B", study = "S2", n = 30, r = 0, x_mean = 0,
                       x_sd = 1), "trt", outcome_n = "n", outcome_r = "r",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  )
  res0 <- naive(combine_data(ipd, agd0))
  two0 <- naive(bin0)
  le0 <- res0[res0$effect == "LINK_EFFECT", ]
  expect_equal(le0$estimate, two0$estimate, tolerance = 1e-12)
  expect_equal(le0$se, two0$se, tolerance = 1e-12)
})

test_that("ordered naive() prints its rows and refuses what it cannot take", {
  dat <- .onv_complete()
  res <- naive(dat, link = "probit")
  out <- utils::capture.output(print(res))
  expect_true(any(grepl("Categories, lowest to highest: none < mild", out)))
  expect_true(any(grepl("shift of one cumulative probit model", out)))
  expect_true(any(grepl("cumulative probit location shift", out)))
  expect_false(any(grepl("proportional odds", out)))
  expect_true(any(grepl("proportional odds shift",
                        utils::capture.output(print(naive(dat))))))
  s <- utils::capture.output(summary(res))
  expect_true(any(grepl("Exceedance of each arm at each cut", s)))
  expect_true(any(grepl("cumulative probit location shift model", s)))
  expect_error(naive(dat, link = "log"), "`link` must be one of")
  expect_error(naive(dat, rmst_horizon = 2), "applies to survival data")
  expect_error(naive(dat, pool = "treatment"), "needs `weights`")
  ex <- attr(res, "exceedance")
  first <- ex[ex$label == "S1 (A)", ][1, ]
  ci <- stats::binom.test(first$above, first$n)$conf.int
  expect_equal(c(first$lower, first$upper), as.numeric(ci), tolerance = 1e-10)
  # Multiply imputed ordered data are refused as the other tables are.
  set.seed(2026)
  df <- data.frame(trt = "A", study = "S1", x = stats::rnorm(40),
                   y = sample(.onv_cats, 40, replace = TRUE))
  df2 <- transform(df, x = x + 0.1)
  ipd <- set_ipd(imputations(df, df2), "trt", "y", "x", family = "ordered",
                 study = "study", categories = .onv_cats)
  dat <- combine_data(ipd, .onv_agd(c(10, 14, 12, 8), "C", "S3"))
  expect_error(naive(dat), "naive\\(\\) does not take multiply imputed data")
})

test_that("the data print says which benchmark takes which families", {
  out <- paste(utils::capture.output(print(.onv_dichotomize(.onv_complete(),
                                                            1L))),
               collapse = " ")
  expect_match(out, paste(
    "naive\\(\\) and stc\\(\\) compare its arms for the binomial,",
    "normal, poisson, negbinomial and survival families, and naive\\(\\)",
    "also the ordered family, with two or more treatments"
  ))
})
