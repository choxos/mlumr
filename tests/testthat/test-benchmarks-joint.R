# naive() and stc() on joint arms (set_agd(subgroup_method = "joint")): an
# aggregate arm that reports its events overall and by two one-way subgroup
# tables of the same patients. naive() reads the overall row; stc()
# standardizes over the arm's cells at their reported shares, the points
# mlumr() reads, and over the nodes of an estimated latent correlation as
# mlumr() pools them. Expected values are formed here from the definitions.

# The arm: 200 patients, split by `x1 < 0` and by `x2`. With `joint = FALSE`
# the same arm is its overall row alone.
.bj_agd <- function(joint = TRUE, trt = "B", study = NULL,
                    n = c(200, 100, 100, 120, 80),
                    r = c(60, 20, 40, 30, 30)) {
  rows <- data.frame(
    trt = trt, sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = n, r = r, x1_mean = c(0, NA, NA, NA, NA),
    x1_sd = c(1, NA, NA, NA, NA), x2_mean = c(0.4, NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )
  if (!is.null(study)) rows$study <- study
  if (!joint) rows <- rows[1L, ]
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"),
          subgroup = if (joint) "sub",
          subgroup_method = if (joint) "joint" else "primary",
          study = if (!is.null(study)) "study")
}

.bj_ipd <- function(trt = "A", study = NULL, n = 300L, seed = 2026) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  df <- data.frame(trt = trt, x1 = x1,
                   x2 = stats::rbinom(n, 1, stats::plogis(0.5 * x1)),
                   y = 0L)
  df$y <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * x1 - 0.4 * df$x2))
  if (!is.null(study)) df$study <- study
  set_ipd(df, "trt", "y", c("x1", "x2"),
          study = if (!is.null(study)) "study")
}

# `cor` a latent correlation supplied (no nodes); `NULL` estimates it from
# the patient-level data.
.bj_points <- function(dat, n_int = 64L, cor = 0.5) {
  suppressMessages(suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE,
    cor = if (!is.null(cor)) matrix(c(1, cor, cor, 1), 2L),
    cor_adjust = if (!is.null(cor)) "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  )))
}

.bj_two <- function(joint = TRUE, ...) {
  .bj_points(combine_data(.bj_ipd(), .bj_agd(joint)), ...)
}

.bj_three <- function(joint = TRUE, ...) {
  .bj_points(combine_data(
    list(.bj_ipd("A", "S1"), .bj_ipd("B", "S2", n = 250L, seed = 2027)),
    .bj_agd(joint, trt = "C", study = "S3")
  ), ...)
}

# The arm's population from the definitions: every cell's points at the
# cell's reported share over the points of the cell.
.bj_cells <- function(dat) {
  cl <- dat$joint_cells[[1L]]
  use <- which(cl$q > 0)
  x <- do.call(rbind, lapply(use, function(c) cl$X[c, , ]))
  list(x = x, w = rep(cl$q[use] / cl$n_int, each = cl$n_int))
}

test_that("naive() reads a joint arm's overall row and nothing else", {
  for (shape in c("two", "three")) {
    build <- if (shape == "two") .bj_two else .bj_three
    joint <- suppressMessages(naive(build(TRUE)))
    plain <- naive(build(FALSE))
    if (shape == "two") {
      for (f in c("estimate", "se", "ci_lower", "ci_upper", "p_comparator",
                  "p_comparator_se", "rd", "rd_se", "log_rr", "log_rr_se",
                  "n_comparator")) {
        expect_identical(joint[[f]], plain[[f]], info = f)
      }
    } else {
      for (col in c("variable", "estimate", "se", "lower", "upper")) {
        expect_identical(joint[[col]], plain[[col]], info = col)
      }
      expect_identical(attr(joint, "vcov"), attr(plain, "vcov"))
      expect_match(attr(joint, "left_out"), "joint law of tables")
    }
  }
  # The tables are named in a message, not read.
  expect_message(naive(.bj_two(TRUE)), "joint law of tables `x1`")
})

test_that("stc() standardizes over the joint arm's cells at their shares", {
  dat <- .bj_two(TRUE)
  res <- suppressMessages(stc(dat))
  beta <- stats::coef(res$glm_fit)
  V <- stats::vcov(res$glm_fit)
  pop <- .bj_cells(dat)
  X <- cbind(1, pop$x[, c("x1", "x2")])
  p_i <- stats::plogis(drop(X %*% beta))
  p <- sum(pop$w * p_i)
  expect_equal(res$p_hat_index, p, tolerance = 1e-12)
  # The delta method from the definitions: d p / d beta.
  grad <- colSums(pop$w * p_i * (1 - p_i) * X)
  expect_equal(res$p_hat_index_se, sqrt(drop(grad %*% V %*% grad)),
               tolerance = 1e-10)
  p_b <- 60 / 200
  expect_equal(res$estimate, stats::qlogis(p) - stats::qlogis(p_b),
               tolerance = 1e-12)
  # The reported shares, not the declared cell probabilities, weigh the
  # cells: with 100 patients in `x2 == 1` against the declared 0.4 of 200
  # they differ, and the result follows the shares.
  far <- .bj_points(combine_data(
    .bj_ipd(), .bj_agd(n = c(200, 100, 100, 100, 100))
  ))
  cl <- far$joint_cells[[1L]]
  expect_gt(max(abs(cl$q - cl$pi / sum(cl$pi))), 1e-2)
  pop <- .bj_cells(far)
  X <- cbind(1, pop$x[, c("x1", "x2")])
  expect_equal(suppressMessages(stc(far))$p_hat_index,
               sum(pop$w * stats::plogis(drop(X %*% beta))), tolerance = 1e-12)
})

test_that("several treatments standardize to the joint arm's population", {
  dat <- .bj_three(TRUE)
  res <- suppressMessages(stc(dat, population = "S3"))
  models <- attr(res, "models")
  pop <- .bj_cells(dat)
  X <- cbind(1, pop$x[, c("x1", "x2")])
  q_of <- function(fit) sum(pop$w * stats::plogis(drop(X %*% stats::coef(fit))))
  qa <- q_of(models[["S1 (A)"]])
  qb <- q_of(models[["S2 (B)"]])
  lor <- function(v) res$estimate[res$variable == v]
  expect_equal(lor("lor[S1 (A) vs S2 (B), S3]"),
               stats::qlogis(qa) - stats::qlogis(qb), tolerance = 1e-12)
  expect_equal(lor("lor[S1 (A) vs S3 (C), S3]"),
               stats::qlogis(qa) - stats::qlogis(60 / 200), tolerance = 1e-12)
  expect_identical(res$adjustment[res$variable == "lor[S1 (A) vs S3 (C), S3]"],
                   "adjusted")
})

test_that("a population of a joint cohort and an ordinary row weighs both", {
  # Study S3 holds the joint arm C (200 patients) and the ordinary arm D
  # (150): the population is C's cells at 200 times their shares and D's
  # points at 150 over their number.
  rows <- data.frame(
    trt = c(rep("C", 5L), "D"), study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1", NA),
    n = c(200, 100, 100, 120, 80, 150), r = c(60, 20, 40, 30, 30, 50),
    x1_mean = c(0, NA, NA, NA, NA, 0.5), x1_sd = c(1, NA, NA, NA, NA, 1),
    x2_mean = c(0.4, NA, NA, NA, NA, 0.3)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), subgroup = "sub",
                 subgroup_method = "joint", study = "study")
  dat <- .bj_points(combine_data(
    list(.bj_ipd("A", "S1"), .bj_ipd("B", "S2", n = 250L, seed = 2027)), agd
  ))
  res <- suppressMessages(stc(dat, population = "S3"))
  cells <- .bj_cells(dat)
  d_points <- dat$integration_points[2L, , ]
  q_of <- function(fit) {
    b <- stats::coef(fit)
    pc <- stats::plogis(drop(cbind(1, cells$x[, c("x1", "x2")]) %*% b))
    pd <- stats::plogis(drop(cbind(1, d_points[, c("x1", "x2")]) %*% b))
    (200 * sum(cells$w * pc) + 150 * mean(pd)) / 350
  }
  models <- attr(res, "models")
  expect_equal(
    res$estimate[res$variable == "lor[S1 (A) vs S2 (B), S3]"],
    stats::qlogis(q_of(models[["S1 (A)"]])) -
      stats::qlogis(q_of(models[["S2 (B)"]])),
    tolerance = 1e-12
  )
})

test_that("independent splits give the benchmark of the arm without the law", {
  # Latent correlation 0 and margins equal to the declared ones: the
  # reported shares are the declared cell probabilities, and the cells are
  # the declared distribution drawn by another rule. The two benchmarks then
  # differ only by the integration error of their points. At 1024 points
  # per cell or row it is 3.1e-5 for the ordinary row's points and smaller
  # for the cells (measured against the exact integral, computed below), so
  # the bound on the probability is 1e-4, and on the log odds ratio, whose
  # derivative in it is about 1 / (p (1 - p)) = 4.2, 5e-4.
  joint_dat <- .bj_two(TRUE, n_int = 1024L, cor = 0)
  cl <- joint_dat$joint_cells[[1L]]
  expect_equal(unname(cl$q), unname(cl$pi / sum(cl$pi)), tolerance = 1e-12)
  joint <- suppressMessages(stc(joint_dat))
  plain <- stc(.bj_two(FALSE, n_int = 1024L, cor = 0))
  beta <- stats::coef(plain$glm_fit)
  expect_identical(beta, stats::coef(joint$glm_fit))
  exact <- 0.6 * stats::integrate(function(x) {
    stats::plogis(beta[[1L]] + beta[[2L]] * x) * stats::dnorm(x)
  }, -Inf, Inf, rel.tol = 1e-12)$value +
    0.4 * stats::integrate(function(x) {
      stats::plogis(beta[[1L]] + beta[[2L]] * x + beta[[3L]]) * stats::dnorm(x)
    }, -Inf, Inf, rel.tol = 1e-12)$value
  expect_lt(abs(joint$p_hat_index - plain$p_hat_index), 1e-4)
  expect_lt(abs(joint$p_hat_index - exact), 1e-4)
  expect_lt(abs(plain$p_hat_index - exact), 1e-4)
  expect_lt(abs(joint$estimate - plain$estimate), 5e-4)
  expect_lt(abs(joint$se - plain$se), 5e-4)
  expect_identical(joint$p_comparator, plain$p_comparator)
})

test_that("an estimated correlation is pooled over the nodes mlumr() fits", {
  for (shape in c("two", "three")) {
    dat <- if (shape == "two") .bj_two(TRUE, cor = NULL) else
      .bj_three(TRUE, cor = NULL)
    nodes <- .joint_pooling_nodes(dat)
    expect_false(is.null(nodes))
    call_stc <- function(d) {
      if (shape == "two") {
        return(suppressMessages(stc(d)))
      }
      suppressMessages(stc(d, population = "S3"))
    }
    pooled <- call_stc(dat)
    each <- lapply(1:3, function(k) call_stc(.joint_node_data(dat, nodes, k)))
    w <- c(1, 4, 1) / 6
    if (shape == "two") {
      th <- vapply(each, `[[`, numeric(1), "estimate")
      se <- vapply(each, `[[`, numeric(1), "se")
      tbar <- sum(w * th)
      expect_equal(pooled$estimate, tbar, tolerance = 1e-12)
      expect_equal(pooled$se, sqrt(sum(w * se^2) + sum(w * (th - tbar)^2)),
                   tolerance = 1e-12)
      z <- stats::qnorm(0.975)
      expect_equal(pooled$ci_lower, tbar - z * pooled$se, tolerance = 1e-12)
      # The outcome model is the central node's, the same at every node.
      expect_identical(stats::coef(pooled$glm_fit),
                       stats::coef(each[[2L]]$glm_fit))
    } else {
      ratio <- pooled$effect == "RR"
      q <- t(vapply(each, function(r) {
        e <- r$estimate
        e[ratio] <- log(e[ratio])
        e
      }, numeric(nrow(pooled))))
      tbar <- colSums(w * q)
      got <- pooled$estimate
      got[ratio] <- log(got[ratio])
      ok <- !is.na(tbar)
      expect_equal(got[ok], tbar[ok], tolerance = 1e-12)
      dev <- sweep(q, 2L, tbar)
      V <- Reduce(`+`, Map(`*`, w, lapply(each, attr, "vcov"))) +
        crossprod(dev * sqrt(w))
      expect_equal(unname(attr(pooled, "vcov")[ok, ok]), unname(V[ok, ok]),
                   tolerance = 1e-12)
      expect_identical(attr(pooled, "joint_pool")$nodes$weight, w)
      # What is not pooled is the central node's: its line names the
      # estimated correlation, not an outer node's.
      expect_identical(attr(pooled, "left_out"), attr(each[[2L]], "left_out"))
      expect_false(identical(attr(each[[1L]], "left_out"),
                             attr(each[[2L]], "left_out")))
    }
  }
})

test_that("check_integration() still refuses a joint arm", {
  expect_error(check_integration(.bj_two(TRUE)),
               "check_integration() has no joint law", fixed = TRUE)
})
