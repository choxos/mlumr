# The QR step builds the design from the layout: any number of intercepts,
# any slope map, and hierarchical intercepts left out of the rotation.

.qr_inputs <- function(dat) {
  list(X_ipd = as.matrix(dat$ipd$data[, dat$covariates]),
       X_int = dat$integration_points)
}

test_that("two-treatment designs are the ones qr() has always given", {
  dat <- .net_integrate(.net_classic(), x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                        x2 = distr(qbern, prob = x2_mean))
  sd0 <- .qr_inputs(dat)
  for (model in c("spfa", "relaxed")) {
    lay <- mlumr:::.build_layout(dat, model = model)
    # The design as it was written before the layout: indicators, then the
    # index covariates, then (relaxed) the comparator covariates.
    flat <- matrix(aperm(sd0$X_int, c(2, 1, 3)), ncol = 2)
    zero_ipd <- matrix(0, nrow(sd0$X_ipd), 2)
    zero_int <- matrix(0, nrow(flat), 2)
    old <- if (model == "relaxed") {
      rbind(cbind(1, 0, sd0$X_ipd, zero_ipd), cbind(0, 1, zero_int, flat))
    } else {
      rbind(cbind(1, 0, sd0$X_ipd), cbind(0, 1, flat))
    }
    n_ipd <- nrow(sd0$X_ipd)
    plain <- mlumr:::.mlumr_qr_design(sd0, lay, qr = FALSE)
    expect_identical(plain$Xq_ipd, old[seq_len(n_ipd), ])
    expect_identical(plain$R_inv, diag(ncol(old)))

    rotated <- mlumr:::.mlumr_qr_design(sd0, lay, qr = TRUE)
    qr_old <- qr(old)
    scale <- sqrt(nrow(old) - 1)
    expect_identical(rotated$R_inv, solve(qr.R(qr_old) / scale))
    expect_identical(rotated$Xq_ipd,
                     (qr.Q(qr_old) * scale)[seq_len(n_ipd), , drop = FALSE])
  }
})

test_that("a network design has one column per intercept and slope parameter", {
  dat <- .net_integrate(.net_data(), x1 = .net_distr()$x1,
                        x2 = .net_distr()$x2)
  sd0 <- .qr_inputs(dat)
  lay <- mlumr:::.build_layout(dat, model = "relaxed", relax = "x1")
  expect_identical(lay$n_slope_par, 4L)
  for (qr in c(FALSE, TRUE)) {
    out <- mlumr:::.mlumr_qr_design(sd0, lay, qr = qr)
    expect_identical(out$nB, lay$n_mu + lay$n_slope_par)
    design <- mlumr:::.layout_design(lay, sd0$X_ipd, sd0$X_int)
    # Xq times the inverse of R_inv is the design, for patients and for
    # every integration point.
    back <- out$Xq_ipd %*% solve(out$R_inv)
    expect_equal(unname(back), design$ipd, tolerance = 1e-12)
    for (k in seq_len(dim(sd0$X_int)[1])) {
      expect_equal(unname(out$Xq_int[k, , ] %*% solve(out$R_inv)),
                   design$int[k, , ],
                   tolerance = 1e-12)
    }
    if (qr) {
      # The rotated design has orthogonal columns of squared norm N - 1.
      q_all <- rbind(out$Xq_ipd,
                     matrix(aperm(out$Xq_int, c(2, 1, 3)), ncol = out$nB))
      expect_equal(crossprod(q_all) / (nrow(q_all) - 1), diag(out$nB),
                   tolerance = 1e-10)
    }
  }
})

test_that("hierarchical intercepts are left out of the rotation", {
  dat <- .net_integrate(.net_data(), x1 = .net_distr()$x1,
                        x2 = .net_distr()$x2)
  sd0 <- .qr_inputs(dat)
  lay <- mlumr:::.build_layout(dat, model = "spfa", intercepts = "hierarchical")
  out <- mlumr:::.mlumr_qr_design(sd0, lay, qr = TRUE)
  mu <- seq_len(lay$n_mu)
  slope <- lay$n_mu + seq_len(lay$n_slope_par)
  expect_identical(out$R_inv[mu, mu], diag(lay$n_mu))
  expect_true(all(out$R_inv[mu, slope] == 0) && all(out$R_inv[slope, mu] == 0))
  design <- mlumr:::.layout_design(lay, sd0$X_ipd, sd0$X_int)
  expect_identical(out$Xq_ipd[, mu], design$ipd[, mu])
  expect_equal(unname(out$Xq_ipd %*% solve(out$R_inv)), design$ipd, tolerance = 1e-12)
  # The rotated slopes are uncorrelated with each other once the intercepts
  # are projected out, which is what the slope block of R gives.
  n_rows <- nrow(sd0$X_ipd) + prod(dim(sd0$X_int)[1:2])
  flat <- matrix(aperm(out$Xq_int, c(2, 1, 3)), ncol = out$nB)
  q_all <- rbind(out$Xq_ipd, flat)
  resid <- qr.resid(qr(q_all[, mu]), q_all[, slope])
  expect_equal(crossprod(resid) / (n_rows - 1), diag(length(slope)),
               tolerance = 1e-10)
})

test_that("the QR step refuses a layout of other rows", {
  dat <- .net_integrate(.net_data(), x1 = .net_distr()$x1,
                        x2 = .net_distr()$x2)
  sd0 <- .qr_inputs(dat)
  lay <- mlumr:::.build_layout(dat, model = "spfa")
  sd0$X_ipd <- sd0$X_ipd[-1, ]
  expect_error(mlumr:::.mlumr_qr_design(sd0, lay), "different rows")
})

test_that("the compiled programs refuse rotated hierarchical intercepts", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  dat <- .net_integrate(.net_classic(), x1 = .net_distr()$x1,
                        x2 = .net_distr()$x2)
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("layout_qr_capture", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  captured <- tryCatch(
    suppressWarnings(mlumr(dat, qr = TRUE, chains = 1, iter = 2, warmup = 1,
                           refresh = 0, verbose = FALSE, seed = 2026)),
    layout_qr_capture = function(cond) cond$stan_data
  )
  expect_identical(captured$hierarchical, 0L)
  # The same data read as hierarchical intercepts, with the rotation of
  # fixed intercepts: the intercept block of R_inv is not the identity.
  d <- captured
  d$hierarchical <- 1L
  d$prior_het_scale <- 1
  # rstan reports a refused data set as a message, not an error; chains = 0
  # only reads the data.
  load <- function(d) {
    paste(utils::capture.output(
      invisible(utils::capture.output(suppressWarnings(rstan::sampling(
        mlumr:::stanmodels$mlumr_binary, data = d, chains = 0
      )))),
      type = "message"
    ), collapse = "\n")
  }
  expect_match(load(d), "intercept block of R_inv must be the identity")
  # With the intercepts left out of the rotation the data load.
  mu <- seq_len(d$n_mu)
  d$R_inv[mu, ] <- 0
  d$R_inv[, mu] <- 0
  d$R_inv[cbind(mu, mu)] <- 1
  loaded <- load(d)
  expect_no_match(loaded, "failed to create the sampler")
  expect_match(loaded, "number of chains is less than 1")
})
