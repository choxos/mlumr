# A margin declared on its upper tail (`lower.tail = FALSE`) has the same
# distribution as on its lower tail, but its quantile function decreases in
# the probability. The points are `Q(pnorm(z))` for the copula scores `z`,
# so add_integration() reads every margin on its lower tail: a covariate
# declared either way gets the same points, and each correlation keeps the
# sign of the one in `cor` or estimated from the patient-level data.

# Two-treatment data: two normal covariates, two binaries (prevalences 0.6
# and 0.3) and a count, from latent scores correlated 0.5.
.ut_data <- function(agd = NULL) {
  withr::local_seed(2026)
  n <- 400
  z <- matrix(stats::rnorm(n * 5), n) %*% chol(matrix(0.5, 5, 5) + diag(0.5, 5))
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = z[, 1],
                    x2 = z[, 2], a = as.numeric(z[, 3] > stats::qnorm(0.4)),
                    b = as.numeric(z[, 4] > stats::qnorm(0.7)),
                    k = stats::qpois(stats::pnorm(z[, 5]), 2))
  agd <- agd %||% data.frame(trt = "B", n = 200, r = 70, x1_mean = 0.2,
                             x1_sd = 1.1, x2_mean = -0.1, x2_sd = 0.9,
                             a_mean = 0.6, b_mean = 0.3, k_mean = 2,
                             k_sd = sqrt(2))
  combine_data(
    set_ipd(ipd, "trt", "y", c("x1", "x2", "a", "b", "k")),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean", "a_mean", "b_mean", "k_mean"),
            cov_sds = c("x1_sd", "x2_sd", NA, NA, "k_sd"),
            cov_types = c("continuous", "continuous", "binary", "binary",
                          "continuous"))
  )
}

# The margins on the lower tail, and the same with x2, b and k declared on
# the upper tail: pairs with one member on each tail of every kind, and
# pairs with both on the upper tail.
.ut_lower <- function() {
  list(x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
       x2 = distr(qnorm, mean = x2_mean, sd = x2_sd),
       a = distr(qbern, prob = a_mean),
       b = distr(qbern, prob = b_mean),
       k = distr(stats::qpois, lambda = k_mean))
}

.ut_upper <- function() {
  list(x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
       x2 = distr(qnorm, mean = x2_mean, sd = x2_sd, lower.tail = FALSE),
       a = distr(qbern, prob = a_mean),
       b = distr(qbern, prob = b_mean, lower.tail = FALSE),
       k = distr(stats::qpois, lambda = k_mean, lower.tail = FALSE))
}

.ut_covs <- c("x1", "x2", "a", "b", "k")

.ut_cor <- function(r = 0.4) {
  m <- matrix(r, 5, 5, dimnames = list(.ut_covs, .ut_covs))
  diag(m) <- 1
  m
}

.ut_margins <- list(a = distr(qbern, prob = 0.6), b = distr(qbern, prob = 0.3),
                    k = distr(stats::qpois, lambda = 2))

.ut_integrate <- function(dat, ds, ..., n_int = 64L) {
  suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = n_int, verbose = FALSE), ds, list(...)
  )))
}

# Everything stored but the distr() calls, which differ by the argument
# that reads the upper margins on their lower tail.
.ut_without_ds <- function(dat) {
  drop_ds <- function(st) {
    st$ds <- NULL
    st
  }
  dat$integration_specs$studies <- lapply(dat$integration_specs$studies,
                                          drop_ds)
  dat
}

test_that("a supplied correlation keeps its sign and size on every pair", {
  dat <- .ut_data()
  up <- .ut_integrate(dat, .ut_upper(), cor = .ut_cor(),
                      cor_adjust = "spearman", cor_margins = .ut_margins,
                      n_int = 1024L)
  # The source margins are those of every row, so each pair's target is
  # the supplied 0.4, on the Spearman scale of the points.
  achieved <- stats::cor(up$integration_points[1, , ], method = "spearman")
  off <- upper.tri(achieved)
  expect_true(all(achieved[off] > 0))
  expect_lt(max(abs(achieved[off] - 0.4)), 0.05)
  lo <- .ut_integrate(dat, .ut_lower(), cor = .ut_cor(),
                      cor_adjust = "spearman", cor_margins = .ut_margins,
                      n_int = 1024L)
  expect_identical(up$integration_points, lo$integration_points)
  expect_identical(.ut_without_ds(up), .ut_without_ds(lo))
  # The stored calls read the declared margins on their lower tail; the
  # others are stored as written.
  ds <- up$integration_specs$studies[[1L]]$ds
  expect_identical(ds$b$args$lower.tail, TRUE)
  expect_identical(ds$k$args$lower.tail, TRUE)
  expect_null(ds$x1$args$lower.tail)
  expect_null(ds$a$args$lower.tail)
})

test_that("a Pearson correlation of two normal margins keeps its sign", {
  dat <- .ut_data()
  cor2 <- .ut_cor(0)
  cor2["x1", "x2"] <- cor2["x2", "x1"] <- 0.6
  up <- .ut_integrate(dat, .ut_upper(), cor = cor2, n_int = 1024L)
  x <- up$integration_points[1, , ]
  expect_lt(abs(stats::cor(x[, "x1"], x[, "x2"]) - 0.6), 0.02)
  expect_identical(up$int_copula_cor["x1", "x2"], 0.6)
})

test_that("a correlation estimated from the patient-level data keeps its sign", {
  dat <- .ut_data()
  for (mapping in c("exact", "legacy")) {
    up <- .ut_integrate(dat, .ut_upper(), cor_mapping = mapping, n_int = 1024L)
    lo <- .ut_integrate(dat, .ut_lower(), cor_mapping = mapping, n_int = 1024L)
    expect_identical(up$integration_points, lo$integration_points,
                     info = mapping)
    expect_identical(.ut_without_ds(up), .ut_without_ds(lo), info = mapping)
    achieved <- stats::cor(up$integration_points[1, , ], method = "spearman")
    expect_true(all(achieved[upper.tri(achieved)] > 0.2), info = mapping)
  }
  # A supplied matrix under the legacy maps, too.
  up <- .ut_integrate(dat, .ut_upper(), cor = .ut_cor(), cor_mapping = "legacy")
  lo <- .ut_integrate(dat, .ut_lower(), cor = .ut_cor(), cor_mapping = "legacy")
  expect_identical(up$integration_points, lo$integration_points)
})

test_that("the rows of a subgroup table are drawn on the lower tail", {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x2 < 0", "x2 >= 0", "b == 0", "b == 1"),
    n = c(200, 100, 100, 140, 60), r = c(70, 30, 40, 50, 20),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0, NA, NA, NA, NA), x2_sd = c(1, NA, NA, NA, NA),
    b_mean = c(0.3, NA, NA, NA, NA)
  )
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(60, 1, 0.4),
                            x1 = stats::rnorm(60), x2 = stats::rnorm(60),
                            b = stats::rbinom(60, 1, 0.3)),
                 "trt", "y", c("x1", "x2", "b"))
  latent <- matrix(c(1, 0.6, 0.6, 0.6, 1, 0.6, 0.6, 0.6, 1), 3)
  # E[Z1 | Z > c] = dnorm(c) / P(Z > c) times the latent correlation 0.6.
  given <- list(x2 = c("x2 >= 0" = 0.6 * 2 * stats::dnorm(0),
                       "x2 < 0" = -0.6 * 2 * stats::dnorm(0)),
                b = c("b == 1" = 0.6 * stats::dnorm(stats::qnorm(0.7)) / 0.3,
                      "b == 0" = -0.6 * stats::dnorm(stats::qnorm(0.7)) / 0.7))
  for (primary in c("x2", "b")) {
    agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x1_mean", "x2_mean", "b_mean"),
                   cov_sds = c("x1_sd", "x2_sd", NA), subgroup = "sub",
                   subgroup_primary = primary)
    dat <- combine_data(ipd, agd)
    integrate <- function(tail) {
      suppressWarnings(add_integration(
        dat, n_int = 1024L, verbose = FALSE, cor = latent,
        cor_adjust = "none",
        x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
        x2 = distr(qnorm, mean = x2_mean, sd = x2_sd, lower.tail = tail),
        b = distr(qbern, prob = b_mean, lower.tail = tail)
      ))
    }
    up <- integrate(FALSE)
    lo <- integrate(TRUE)
    expect_identical(up$integration_points, lo$integration_points,
                     info = primary)
    conds <- up$agd$data$.subgroup
    for (cond in names(given[[primary]])) {
      x1 <- up$integration_points[which(conds == cond), , "x1"]
      expect_lt(abs(mean(x1) - given[[primary]][[cond]]), 0.03,
                label = paste(primary, cond))
    }
  }
})

test_that("the cells of a joint arm are built on the lower tail", {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "b == 0", "b == 1"),
    n = c(200, 100, 100, 140, 60), r = c(70, 30, 40, 50, 20),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    b_mean = c(0.3, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "b_mean"), cov_sds = c("x1_sd", NA),
                 subgroup = "sub", subgroup_method = "joint")
  withr::local_seed(2026)
  z <- matrix(stats::rnorm(240), 120) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2))
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(120, 1, 0.4),
                            x1 = z[, 1],
                            b = as.numeric(z[, 2] > stats::qnorm(0.7))),
                 "trt", "y", c("x1", "b"))
  dat <- combine_data(ipd, agd)
  integrate <- function(tail, ...) {
    suppressWarnings(add_integration(
      dat, n_int = 256L, verbose = FALSE, ...,
      x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
      b = distr(qbern, prob = b_mean, lower.tail = tail)
    ))
  }
  for (latent in list(NULL, matrix(c(1, 0.6, 0.6, 1), 2))) {
    args <- if (is.null(latent)) list() else list(cor = latent, cor_adjust = "none")
    up <- do.call(integrate, c(list(FALSE), args))
    lo <- do.call(integrate, c(list(TRUE), args))
    expect_identical(up$joint_cells, lo$joint_cells)
    expect_identical(up$integration_points, lo$integration_points)
    expect_identical(.ut_without_ds(up)$integration_specs,
                     .ut_without_ds(lo)$integration_specs)
    # A positive latent correlation puts more than the product of the
    # margins in the cell x1 >= 0, b == 1.
    cells <- up$joint_cells[[1L]]
    expect_gt(cells$rho, 0.3)
    expect_gt(cells$pi[["11"]], 0.5 * 0.3 + 0.03)
  }
})

test_that("data of the second shape read by_study margins on the lower tail", {
  d <- .net_distr()
  integrate <- function(tail) {
    suppressWarnings(.net_integrate(
      .net_data(), x1 = d$x1, x2 = d$x2, n_int = 1024L,
      by_study = list(S4 = list(
        x2 = distr(qbern, prob = x2_mean, lower.tail = tail)
      ))
    ))
  }
  up <- integrate(FALSE)
  lo <- integrate(TRUE)
  expect_identical(up$integration_points, lo$integration_points)
  expect_identical(up$integration_specs$studies$S4$ds$x2$args$lower.tail,
                   TRUE)
  expect_null(up$integration_specs$studies$S3$ds$x2$args$lower.tail)
})

test_that("each kind of quantile function is read on its lower tail or refused", {
  dat <- .ut_data()
  ds <- .ut_lower()
  base <- .ut_integrate(dat, ds)$integration_points
  with_x2 <- function(x2) {
    one <- ds
    one$x2 <- x2
    .ut_integrate(dat, one)$integration_points
  }
  # A lower.tail formal whose default is FALSE.
  upper_default <- function(p, mean = 0, sd = 1, lower.tail = FALSE) {
    stats::qnorm(p, mean, sd, lower.tail = lower.tail)
  }
  expect_identical(with_x2(distr(upper_default, mean = x2_mean, sd = x2_sd)),
                   base)
  # lower.tail read from the aggregate row, positionally, and abbreviated.
  row_dat <- .ut_data(data.frame(trt = "B", n = 200, r = 70, x1_mean = 0.2,
                                 x1_sd = 1.1, x2_mean = -0.1, x2_sd = 0.9,
                                 a_mean = 0.6, b_mean = 0.3, k_mean = 2,
                                 k_sd = sqrt(2), up = FALSE))
  expect_identical(
    .ut_integrate(row_dat, c(ds[-2], list(
      x2 = distr(qnorm, mean = x2_mean, sd = x2_sd, lower.tail = up)
    )))$integration_points,
    .ut_integrate(row_dat, ds)$integration_points
  )
  expect_identical(with_x2(distr(qnorm, x2_mean, x2_sd, FALSE)), base)
  expect_identical(with_x2(distr(qnorm, mean = x2_mean, sd = x2_sd,
                                 lower = FALSE)), base)
  # A function that only accepts `...`: read when it reads the lower tail,
  # refused when it is passed lower.tail or decreases.
  wrap <- function(p, ...) stats::qnorm(p, ...)
  expect_identical(with_x2(distr(wrap, mean = x2_mean, sd = x2_sd)), base)
  expect_identical(with_x2(distr(wrap, mean = x2_mean, sd = x2_sd,
                                 lower.tail = TRUE)), base)
  expect_error(with_x2(distr(wrap, mean = x2_mean, sd = x2_sd,
                             lower.tail = FALSE)),
               "passes `lower.tail` to a quantile function that has no")
  expect_error(with_x2(distr(wrap, mean = x2_mean, sd = x2_sd, lower = FALSE)),
               "passes `lower`")
  # Formals of its own that abbreviate lower.tail are its own arguments.
  band <- function(p, lower, upper) lower + p * (upper - lower)
  expect_identical(with_x2(distr(band, lower = x2_mean - 1, upper = x2_mean + 1)),
                   with_x2(distr(stats::qunif, min = x2_mean - 1,
                                 max = x2_mean + 1)))
  flip <- function(p, ...) stats::qnorm(p, ..., lower.tail = FALSE)
  expect_error(with_x2(distr(flip, mean = x2_mean, sd = x2_sd)),
               "The margin of `x2` decreases in the probability, reading the upper")
  # In a study of data of the second shape the message names it.
  d <- .net_distr()
  flipped <- list(S3 = list(x1 = distr(flip, mean = x1_mean, sd = x1_sd)))
  expect_error(.net_integrate(.net_data(), x1 = d$x1, x2 = d$x2,
                              by_study = flipped),
               "`x1` in study S3 decreases")
})

test_that("lower.tail forwarded through ... is read on every aggregate row", {
  # set_agd() keeps the declared columns; others are added to the data.
  two_rows <- function(flag) {
    dat <- .ut_data(data.frame(trt = "B", n = 200, r = 70,
                               x1_mean = c(0.2, 0.4), x1_sd = 1.1,
                               x2_mean = -0.1, x2_sd = 0.9, a_mean = 0.6,
                               b_mean = 0.3, k_mean = 2, k_sd = sqrt(2)))
    dat$agd$data$tail_flag <- flag
    dat
  }
  wrap <- function(p, ...) stats::qnorm(p, ...)
  with_x2 <- function(dat, x2) {
    one <- .ut_lower()
    one$x2 <- x2
    .ut_integrate(dat, one)$integration_points
  }
  # A column TRUE on every row is the lower tail, as any other argument
  # naming an aggregate column is read.
  dat <- two_rows(TRUE)
  expect_identical(
    with_x2(dat, distr(wrap, mean = x2_mean, sd = x2_sd,
                       lower.tail = tail_flag)),
    .ut_integrate(dat, .ut_lower())$integration_points
  )
  # FALSE on a row, or on every row, is refused, naming the row.
  expect_error(with_x2(two_rows(c(TRUE, FALSE)),
                       distr(wrap, mean = x2_mean, sd = x2_sd,
                             lower.tail = tail_flag)),
               "it is not TRUE on aggregate row 2, so")
  expect_error(with_x2(two_rows(FALSE),
                       distr(wrap, mean = x2_mean, sd = x2_sd,
                             lower.tail = tail_flag)),
               "it is not TRUE, so")
  # A named formal is read on the lower tail on every row, whatever the
  # column holds.
  for (flag in list(c(TRUE, FALSE), FALSE)) {
    dat <- two_rows(flag)
    expect_identical(
      with_x2(dat, distr(qnorm, mean = x2_mean, sd = x2_sd,
                         lower.tail = tail_flag)),
      .ut_integrate(dat, .ut_lower())$integration_points
    )
  }
  # Data of the second shape: the column of the study's own rows.
  d <- .net_distr()
  net <- .net_data()
  net$agd$data$tail_flag <- TRUE
  by_wrap <- list(S4 = list(x1 = distr(wrap, mean = x1_mean, sd = x1_sd,
                                       lower.tail = tail_flag)))
  expect_identical(
    .net_integrate(net, x1 = d$x1, x2 = d$x2,
                   by_study = by_wrap)$integration_points,
    .net_integrate(net, x1 = d$x1, x2 = d$x2)$integration_points
  )
  net$agd$data$tail_flag[net$agd$data$.study == "S4"] <- FALSE
  expect_error(.net_integrate(net, x1 = d$x1, x2 = d$x2, by_study = by_wrap),
               "`x1` in study S4 passes `lower.tail`")
})

# Data integrated before every margin was read on its lower tail: the
# specification holds the call as written, and the points read it on the
# upper tail. Built from the correct data by drawing that reading; such data
# record no construction, and their points are those of the legacy
# construction (`dat` must be integrated with it).
.ut_legacy <- function(dat) {
  st <- dat$integration_specs$studies[[1L]]
  st$ds$b <- distr(qbern, prob = b_mean, lower.tail = FALSE)
  dat$integration_specs$studies[[1L]] <- st
  dat$integration_specs$construction <- NULL
  dat$integration_specs$format <- NULL
  u <- .generate_copula_uniforms(dat$n_int, 5L, st$copula_cor)
  dat$integration_points[1, , "b"] <- stats::qbinom(
    u[, 4], 1, dat$agd$data$b_mean, lower.tail = FALSE
  )
  dat
}

.ut_mock <- function(env = parent.frame()) {
  sent <- new.env(parent = emptyenv())
  sent$X_int <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent$X_int[[length(sent$X_int) + 1L]] <- stan_data$X_int
      result <- .capture_backend_result(
        .program_variable_names(model_name, stan_data)
      )
      result$draws[] <- sum(stan_data$X_int)
      result$draws <- result$draws[c(1L, 1L, 1L), , drop = FALSE] +
        c(0, 0.1, 0.3)
      result
    },
    .package = "mlumr", .env = env
  )
  sent
}

test_that("a fit stored before the change replays its points with one warning", {
  dat <- .ut_integrate(.ut_data(), .ut_lower(), cor = .ut_cor(),
                       cor_adjust = "spearman", cor_margins = .ut_margins,
                       construction = "legacy")
  old <- .ut_legacy(dat)
  expect_lt(stats::cor(old$integration_points[1, , "x1"],
                       old$integration_points[1, , "b"]), 0)
  # Rebuilt as stored: the points it was fitted with.
  expect_identical(.regenerate_integration(old)$data$integration_points,
                   old$integration_points)
  sent <- .ut_mock()
  fit <- suppressWarnings(mlumr(old, engine = "rstan", chains = 2, iter = 40,
                                warmup = 20, seed = 77, refresh = 0,
                                verbose = FALSE))
  messages <- character(0)
  withCallingHandlers(
    integration_sensitivity(fit, cor_scale = c(0, 0.5), verbose = FALSE,
                            chains = 2, iter = 40, warmup = 20, refresh = 0),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  tail_warnings <- grep("read the margin of `b` on its upper tail", messages,
                        value = TRUE)
  expect_length(tail_warnings, 1L)
  expect_match(tail_warnings, "Every scenario is rebuilt as stored")
  # The original refit is sent the fit's own points.
  expect_identical(sent$X_int[[2L]], sent$X_int[[1L]])
  # Data integrated now carry no such margin, and warn of nothing.
  expect_length(.stored_upper_tail(dat)[[1L]], 0L)
  expect_identical(.stored_upper_tail(old), list("b"))
  expect_warning(compare_populations(old, method = "energy"),
                 "measures that depend on the correlation")
  expect_warning(
    check_integration(old, verbose = FALSE, x1 = .ut_lower()$x1,
                      x2 = .ut_lower()$x2, a = .ut_lower()$a,
                      b = .ut_upper()$b, k = .ut_lower()$k),
    "draws the doubled grid on the lower tail"
  )
  quiet <- character(0)
  withCallingHandlers(compare_populations(dat, method = "energy"),
                      warning = function(w) {
                        quiet <<- c(quiet, conditionMessage(w))
                        invokeRestart("muffleWarning")
                      })
  expect_false(any(grepl("upper tail", quiet)))
})
