# The maximum likelihood fitter of the cumulative link model, against
# MASS::polr, glm() at two categories, and its own existence checks.

simulate_ordered <- function(n, link, cuts, seed = 2026) {
  set.seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1, 0.4)
  eta <- 0.3 + 0.8 * x1 - 0.5 * x2
  cdf <- switch(link, logit = stats::plogis, probit = stats::pnorm,
                cloglog = function(z) -expm1(-exp(z)))
  q <- cdf(outer(eta, cuts, "-"))
  y <- 1L + as.integer(rowSums(stats::runif(n) < q))
  list(y = y, X = cbind(x1 = x1, x2 = x2))
}
polr_method <- c(logit = "logistic", probit = "probit", cloglog = "loglog")

test_that("the fitter agrees with MASS::polr under each link", {
  skip_if_not_installed("MASS")
  for (link in names(polr_method)) {
    d <- simulate_ordered(400, link, c(0, 0.9, 2.1))
    fit <- .fit_ordered_ml(.ordered_counts_from_outcome(d$y, 4L), X = d$X,
                           link = link)
    pf <- MASS::polr(factor(d$y) ~ d$X, method = polr_method[[link]],
                     Hess = TRUE, control = list(reltol = 1e-14, maxit = 5000))
    zeta <- unname(pf$zeta)
    # mu = -zeta_1 and c_k = zeta_k - zeta_1.
    expect_equal(unname(fit$coefficients[1]), -zeta[1], tolerance = 1e-6)
    expect_equal(unname(fit$coefficients[2:3]), unname(stats::coef(pf)),
                 tolerance = 1e-6)
    expect_equal(unname(fit$cut[1, ]), zeta - zeta[1], tolerance = 1e-6)
    expect_equal(fit$loglik, -pf$deviance / 2, tolerance = 1e-10)
    # polr's covariance is the inverse of a numerical Hessian in
    # (beta, zeta); map ours to those coordinates.
    k <- ncol(d$X)
    lg <- unname(fit$coefficients[-(1:(k + 1))])
    jac <- matrix(0, k + 3, k + 3)
    jac[seq_len(k), 1 + seq_len(k)] <- diag(k)
    jac[k + 1:3, 1] <- -1
    jac[k + 2, k + 2] <- exp(lg[1])
    jac[k + 3, k + 2:3] <- exp(lg)
    v <- jac %*% fit$vcov %*% t(jac)
    expect_equal(sqrt(diag(v)), unname(sqrt(diag(stats::vcov(pf)))),
                 tolerance = 1e-4)
  }
})

test_that("grouped counts give the fit of the patients they summarize", {
  d <- simulate_ordered(300, "probit", c(0, 0.7, 1.6))
  grp <- factor(d$X[, "x2"])
  per_patient <- .fit_ordered_ml(.ordered_counts_from_outcome(d$y, 4L),
                                 X = d$X[, "x2", drop = FALSE],
                                 link = "probit")
  counts <- t(sapply(levels(grp), function(g) tabulate(d$y[grp == g], 4L)))
  grouped <- .fit_ordered_ml(counts, X = cbind(x2 = c(0, 1)),
                             link = "probit")
  expect_equal(grouped$coefficients, per_patient$coefficients,
               tolerance = 1e-8)
  # The grouped likelihood carries the multinomial coefficients.
  coef <- sum(lgamma(rowSums(counts) + 1)) - sum(lgamma(counts + 1))
  expect_equal(grouped$loglik, per_patient$loglik + coef, tolerance = 1e-10)
})

test_that("merged categories enter through their reported groups", {
  d <- simulate_ordered(500, "logit", c(0, 0.9, 2.1))
  full <- .ordered_counts_from_outcome(d$y, 4L)
  # Half the patients are reported only as categories 1 and 2 merged, and
  # 3 and 4 merged.
  coarse <- full
  half <- seq_len(250)
  coarse[half, 1] <- full[half, 1] + full[half, 2]
  coarse[half, 2] <- NA
  coarse[half, 3] <- full[half, 3] + full[half, 4]
  coarse[half, 4] <- NA
  fit <- .fit_ordered_ml(coarse, X = d$X, link = "logit")
  expect_lt(max(abs(fit$gradient)), 1e-7)
  # The maximized log likelihood is that of the coarsened data written out.
  eta <- drop(fit$coefficients[1] + d$X %*% fit$coefficients[2:3])
  gap <- diff(fit$cut[1, ])
  ll <- sum(vapply(seq_len(500), function(i) {
    .ordered_row_loglik(coarse[i, ], eta[i], gap, "logit")
  }, numeric(1)))
  expect_equal(fit$loglik, ll, tolerance = 1e-10)
  expect_true(all(eigen(-fit$hessian, only.values = TRUE)$values > 0))
})

test_that("the analytic gradient and Hessian match finite differences", {
  d <- simulate_ordered(200, "cloglog", c(0, 0.5, 1.4))
  counts <- .ordered_counts_from_outcome(d$y, 4L)
  counts[1:60, 3] <- counts[1:60, 3] + counts[1:60, 4]
  counts[1:60, 4] <- NA
  for (link in names(polr_method)) {
    long <- .ordered_long_groups(counts)
    long$set <- rep(1L, nrow(long))
    setup <- list(n_cat = 4L, n_set = 1L, Z = cbind(1, d$X), long = long,
                  link = link, constant = 0)
    theta <- c(0.2, 0.5, -0.3, log(0.6), log(1.1))
    full <- .ordered_ml_objective(theta, setup, 2L)
    h <- 1e-6
    num_g <- vapply(seq_along(theta), function(j) {
      e <- replace(numeric(5), j, h)
      (.ordered_ml_objective(theta + e, setup)$value -
         .ordered_ml_objective(theta - e, setup)$value) / (2 * h)
    }, numeric(1))
    expect_equal(unname(full$gradient), num_g, tolerance = 1e-7)
    num_h <- sapply(seq_along(theta), function(j) {
      e <- replace(numeric(5), j, h)
      (.ordered_ml_objective(theta + e, setup, 1L)$gradient -
         .ordered_ml_objective(theta - e, setup, 1L)$gradient) / (2 * h)
    })
    expect_equal(unname(full$hessian), unname(num_h), tolerance = 1e-6)
  }
})

test_that("two categories reproduce glm() estimates", {
  for (link in names(polr_method)) {
    d <- simulate_ordered(300, link, 0)
    fit <- .fit_ordered_ml(.ordered_counts_from_outcome(d$y, 2L), X = d$X,
                           link = link)
    g <- stats::glm(I(d$y == 2L) ~ d$X, family = stats::binomial(link),
                    control = list(epsilon = 1e-14, maxit = 100))
    expect_equal(unname(fit$coefficients), unname(stats::coef(g)),
                 tolerance = 1e-7)
    expect_equal(fit$loglik, as.numeric(stats::logLik(g)), tolerance = 1e-10)
  }
})

test_that("cut points per treatment are each treatment's own", {
  # Without covariates, each treatment's cut points and intercept fit its
  # own category proportions exactly.
  counts <- rbind(a = c(30, 40, 20, 10), b = c(10, 25, 35, 30))
  for (link in names(polr_method)) {
    fit <- .fit_ordered_ml(counts, intercept = c("a", "b"),
                           cut_set = c("a", "b"), link = link)
    g <- switch(link, logit = stats::qlogis, probit = stats::qnorm,
                cloglog = function(q) log(-log1p(-q)))
    for (arm in c("a", "b")) {
      q <- rev(cumsum(rev(counts[arm, ])))[-1] / sum(counts[arm, ])
      expect_equal(unname(fit$coefficients[paste0("mu[", arm, "]")]),
                   g(q[1]), tolerance = 1e-8)
      expect_equal(unname(fit$cut[arm, ]), g(q[1]) - g(q), tolerance = 1e-8)
    }
  }
})

test_that("a pooled shift with an empty extreme in one arm is finite", {
  # A = (30, 40, 30), B = (0, 45, 55): B has no patient in the lowest
  # category, yet with shared cut points the shift is finite.
  counts <- rbind(c(30, 40, 30), c(0, 45, 55))
  fit <- .fit_ordered_ml(counts, X = cbind(b = c(0, 1)), link = "logit")
  expect_equal(unname(fit$coefficients["b"]), 1.4614, tolerance = 1e-4)
  skip_if_not_installed("MASS")
  long <- data.frame(y = factor(rep(1:3, 2)), b = rep(0:1, each = 3),
                     w = c(counts[1, ], counts[2, ]))
  pf <- MASS::polr(y ~ b, weights = w, data = long[long$w > 0, ],
                   control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(unname(fit$coefficients["b"]), unname(stats::coef(pf)),
               tolerance = 1e-6)
})

test_that("fits without a finite maximum are refused by name", {
  # An empty interior category: its gap collapses.
  counts <- rbind(c(20, 15, 0, 10))
  expect_error(.fit_ordered_ml(counts, link = "logit"),
               "gap between cut points 2 and 3 collapses")
  # An empty top category in one treatment's own cut points.
  counts <- rbind(a = c(10, 20, 15, 5), b = c(12, 18, 10, 0))
  expect_error(.fit_ordered_ml(counts, intercept = c("a", "b"),
                               cut_set = c("a", "b"), link = "probit"),
               "Categories 4 to 4 are empty in cut point set b")
  # A boundary nobody reports.
  counts <- rbind(c(10, 5, NA, 7), c(4, 6, NA, 9))
  expect_error(.fit_ordered_ml(counts, link = "logit"),
               "categories 2 and 3, so cut point 2 is not identified")
  # A rank deficient design.
  y <- rep(1:3, 10)
  x <- rep(c(0, 1), 15)
  expect_error(.fit_ordered_ml(.ordered_counts_from_outcome(y, 3L),
                               X = cbind(x = x, x2 = 2 * x)),
               "rank deficient")
  # Complete separation by a covariate with every category present.
  x <- c(1:10, 11:20, 21:30)
  y <- rep(1:3, each = 10)
  expect_error(.fit_ordered_ml(.ordered_counts_from_outcome(y, 3L),
                               X = cbind(x = x), link = "logit"),
               "not finite or not established")
})

test_that("observed information differs from glm's expected information under noncanonical links", {
  # At two categories the standard error of the fitted risk at x = 1 from the
  # observed information equals glm's under logit only; the binary
  # benchmark keeps glm's convention.
  set.seed(2026)
  x <- stats::rnorm(80)
  se <- list()
  for (link in names(polr_method)) {
    cdf <- switch(link, logit = stats::plogis, probit = stats::pnorm,
                  cloglog = function(z) -expm1(-exp(z)))
    y <- 1L + as.integer(stats::runif(80) < cdf(-0.2 + 0.9 * x))
    fit <- .fit_ordered_ml(.ordered_counts_from_outcome(y, 2L),
                           X = cbind(x = x), link = link)
    g <- stats::glm(I(y == 2L) ~ x, family = stats::binomial(link))
    dens <- switch(link, logit = function(z) stats::dlogis(z),
                   probit = stats::dnorm,
                   cloglog = function(z) exp(z - exp(z)))
    grad <- dens(sum(fit$coefficients)) * c(1, 1)
    se[[link]] <- c(observed = sqrt(drop(grad %*% fit$vcov %*% grad)),
                    expected = sqrt(drop(grad %*% stats::vcov(g) %*% grad)))
  }
  expect_equal(se$logit[["observed"]], se$logit[["expected"]],
               tolerance = 1e-6)
  expect_gt(abs(se$probit[["observed"]] / se$probit[["expected"]] - 1), 1e-4)
  expect_gt(abs(se$cloglog[["observed"]] / se$cloglog[["expected"]] - 1), 1e-4)
})

test_that("two categories with a cut point set per treatment fit each arm's proportion", {
  counts <- rbind(c(30, 70), c(60, 40))
  for (link in names(polr_method)) {
    g <- switch(link, logit = stats::qlogis, probit = stats::qnorm,
                cloglog = function(q) log(-log1p(-q)))
    fit <- .fit_ordered_ml(counts, intercept = c("a", "b"),
                           cut_set = c("a", "b"), link = link)
    expect_equal(unname(fit$coefficients), g(c(0.7, 0.4)), tolerance = 1e-8)
    expect_identical(dim(fit$cut), c(2L, 1L))
    expect_identical(unname(fit$cut[, 1]), c(0, 0))
  }
})

# The observed information of a binary model, written from the binomial log
# likelihood: d2l/deta2 = y (f'/F - (f/F)^2) - (1 - y) (f'/S + (f/S)^2).
binary_observed_info <- function(X, y, beta, link) {
  eta <- drop(X %*% beta)
  cdf <- switch(link, logit = stats::plogis(eta), probit = stats::pnorm(eta),
                cloglog = -expm1(-exp(eta)))
  dens <- switch(link, logit = stats::dlogis(eta), probit = stats::dnorm(eta),
                 cloglog = exp(eta - exp(eta)))
  dens1 <- switch(link, logit = dens * (1 - 2 * cdf), probit = -eta * dens,
                  cloglog = dens * (1 - exp(eta)))
  w <- y * (dens1 / cdf - (dens / cdf)^2) -
    (1 - y) * (dens1 / (1 - cdf) + (dens / (1 - cdf))^2)
  -crossprod(X, X * w)
}

test_that("two categories equal a binomial glm in estimates and observed-information standard errors", {
  set.seed(2026)
  n <- 240
  arm <- rep(c("a", "b"), each = n / 2)
  x <- stats::rnorm(n)
  for (link in names(polr_method)) {
    cdf <- switch(link, logit = stats::plogis, probit = stats::pnorm,
                  cloglog = function(z) -expm1(-exp(z)))
    y <- as.integer(stats::runif(n) < cdf(ifelse(arm == "a", -0.3, 0.4) +
                                            0.7 * x))
    g <- stats::glm(y ~ 0 + arm + x, family = stats::binomial(link),
                    control = list(epsilon = 1e-15, maxit = 100))
    X <- stats::model.matrix(g)
    se_glm <- sqrt(diag(solve(binary_observed_info(X, y, stats::coef(g),
                                                   link))))
    counts <- .ordered_counts_from_outcome(y + 1L, 2L)
    for (sets in list(NULL, arm)) {
      fit <- .fit_ordered_ml(counts, X = cbind(x = x), intercept = arm,
                             cut_set = sets, link = link)
      expect_equal(unname(fit$coefficients), unname(stats::coef(g)),
                   tolerance = 1e-8)
      expect_equal(unname(sqrt(diag(fit$vcov))), unname(se_glm),
                   tolerance = 1e-7)
      expect_equal(fit$loglik, as.numeric(stats::logLik(g)),
                   tolerance = 1e-10)
    }
  }
})

test_that("a set that reports only a later boundary borrows its location from a shared intercept", {
  # Set a reports both boundaries, set b only the second; they share the
  # intercept. mu = log(7/3), c_2 = 2 mu in set a and mu in set b reproduce
  # every reported proportion.
  counts <- rbind(c(30, 40, 30), c(50, NA, 50))
  fit <- .fit_ordered_ml(counts, cut_set = c("a", "b"), link = "logit")
  mu <- log(7 / 3)
  expect_equal(unname(fit$coefficients[1]), mu, tolerance = 1e-8)
  expect_equal(unname(fit$cut[, 2]), c(2 * mu, mu), tolerance = 1e-8)
  expect_equal(unname(stats::plogis(mu - fit$cut["a", ])), c(0.7, 0.3),
               tolerance = 1e-8)
  expect_equal(stats::plogis(mu - fit$cut["b", 2]), 0.5, tolerance = 1e-8)
  # A row whose only reported boundary is the first pins its intercept.
  counts <- rbind(c(10, 20, 30), c(25, 35, NA))
  fit <- .fit_ordered_ml(counts, intercept = c("a", "b"), link = "logit")
  expect_equal(unname(fit$coefficients["mu[b]"]), stats::qlogis(35 / 60),
               tolerance = 1e-8)
})

test_that("parameters the reported boundaries do not reach are refused by name", {
  refused <- function(counts, ...) {
    tryCatch({
      .fit_ordered_ml(counts, ...)
      ""
    }, error = conditionMessage)
  }
  # A free boundary no row of its set reports.
  expect_match(refused(rbind(c(10, 20, 30, 40), c(10, 20, 30, NA)),
                       cut_set = c("a", "b")),
               "categories 3 and 4, so cut point 3 of set b is not identified")
  # A set that reports no boundary at all.
  expect_match(refused(rbind(c(10, 20, 30), c(60, NA, NA)),
                       cut_set = c("a", "b")),
               "categories 2 and 3, so cut point 2 of set b is not identified")
  # An intercept carried only by a row that reports no boundary.
  expect_match(refused(rbind(c(10, 20, 30), c(60, NA, NA)),
                       intercept = c("a", "b")),
               paste("intercept b reports a boundary between categories,",
                     "so intercept b is not identified"))
  # An intercept and a set that only see each other.
  expect_match(refused(rbind(c(10, 20, 30), c(25, NA, 35)),
                       intercept = c("a", "b"), cut_set = c("a", "b")),
               paste("intercept b, cut point 2 of set b are fixed only",
                     "relative to one another"))
  # A covariate that aliases with a set's cut point: set b reports only
  # boundary 2 and x is 1 exactly on set b's rows.
  expect_match(refused(rbind(c(30, 40, 30), c(50, NA, 50), c(20, NA, 60)),
                       X = cbind(x = c(0, 1, 1)), cut_set = c("a", "b", "b")),
               "rank deficient")
})

test_that("the identification certificate equals the rank of the Jacobian of the reported probabilities", {
  set.seed(2026)
  agree <- 0
  for (rep_i in seq_len(200)) {
    n_cat <- sample(2:5, 1)
    n_set <- sample(1:3, 1)
    n_int <- sample(1:3, 1)
    n_row <- sample(1:6, 1)
    a <- sample(n_int, n_row, replace = TRUE)
    a <- match(a, unique(a))
    n_int <- max(a)
    t <- sample(n_set, n_row, replace = TRUE)
    mask <- cbind(TRUE, matrix(stats::runif(n_row * (n_cat - 1)) < 0.5,
                               n_row, n_cat - 1))
    cert <- .ordered_identification(mask, a, t, n_int, n_set)
    # The reported probabilities F(mu_a - c_k^(t)) as a function of the free
    # parameters, differentiated numerically at a random point.
    n_free <- n_cat - 2L
    prob <- function(theta) {
      mu <- theta[seq_len(n_int)]
      cuts <- matrix(theta[-seq_len(n_int)], n_set, n_free, byrow = TRUE)
      out <- numeric()
      for (i in seq_len(n_row)) {
        for (k in which(mask[i, -1L])) {
          ck <- if (k == 1L) 0 else cuts[t[i], k - 1L]
          out <- c(out, stats::plogis(mu[a[i]] - ck))
        }
      }
      out
    }
    theta <- c(stats::rnorm(n_int), stats::runif(n_set * n_free, 0.5, 3))
    p <- length(theta)
    if (!length(prob(theta))) {
      expect_false(any(cert$determined))
      agree <- agree + 1
      next
    }
    jac <- vapply(seq_len(p), function(j) {
      e <- replace(numeric(p), j, 1e-6)
      (prob(theta + e) - prob(theta - e)) / 2e-6
    }, numeric(length(prob(theta))))
    jac <- matrix(jac, ncol = p)
    r <- qr(jac, tol = 1e-7)$rank
    determined <- vapply(seq_len(p), function(j) {
      qr(rbind(jac, replace(numeric(p), j, 1)), tol = 1e-7)$rank == r
    }, logical(1))
    agree <- agree + (identical(determined, cert$determined) &&
                        (r == p) == all(cert$determined))
  }
  expect_identical(agree, 200)
})
