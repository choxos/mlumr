# check_integration(): the resolution line reads the margins whose two grids
# can differ by more than the rounding of the construction.

.irl_data <- function(n_int, both = TRUE, construction = "ranked") {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", y = rep(0:1, 50), b = rep(0:1, each = 50),
                    x = stats::rnorm(100))
  covs <- if (both) c("b", "x") else "b"
  agd <- data.frame(trt = "B", n = 100, r = 40, b_mean = 0.4, x_mean = 0.2,
                    x_sd = 1)
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", covs),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = paste0(covs, "_mean"),
            cov_sds = c(NA, "x_sd")[seq_along(covs)],
            cov_types = c("binary", "continuous")[seq_along(covs)])
  )
  ds <- list(b = distr(qbern, prob = b_mean),
             x = distr(stats::qnorm, mean = x_mean, sd = x_sd))[covs]
  list(data = suppressWarnings(do.call(add_integration, c(
    list(dat, n_int = n_int, verbose = FALSE, construction = construction),
    ds
  ))), ds = ds)
}

.irl_check <- function(d) {
  out <- NULL
  printed <- utils::capture.output(
    out <- suppressWarnings(do.call(check_integration,
                                    c(list(d$data), d$ds)))
  )
  list(result = out, printed = printed)
}

test_that("binary margins are left out of the resolution line, named", {
  lines <- c()
  for (n in c(64L, 256L)) {
    ck <- .irl_check(.irl_data(n))
    m <- ck$result$marginals
    # The binary margin's error stays at the same fraction of its budget.
    expect_equal(m$resolution_error[m$covariate == "b"], 0.6667,
                 tolerance = 1e-3)
    line <- grep("^Resolution", ck$printed, value = TRUE)
    expect_match(line, "Resolution of the other margins")
    value <- as.numeric(sub("^.*: ([0-9.]+).*$", "\\1", line))
    # Printed to three decimals.
    expect_lte(abs(value - m$resolution_error[m$covariate == "x"]), 6e-4)
    expect_true(any(grepl("Binary and categorical margins are left out",
                          ck$printed)))
    lines <- c(lines, value)
  }
  # The line moves with n_int.
  expect_lt(lines[[2L]], lines[[1L]] / 2)
})

test_that("with only binary margins resolution is not measured", {
  ck <- .irl_check(.irl_data(64L, both = FALSE))
  expect_true(any(grepl("^Resolution: not measured, every margin is binary",
                        ck$printed)))
  expect_identical(ck$result$verdict$resolution, "unavailable")
  expect_false(is.na(ck$result$marginals$resolution_error))
})

test_that("under the legacy construction every margin is read", {
  ck <- .irl_check(.irl_data(64L, construction = "legacy"))
  m <- ck$result$marginals
  line <- grep("^Resolution", ck$printed, value = TRUE)
  expect_match(line, "^Resolution, largest difference")
  value <- as.numeric(sub("^.*: ([0-9.]+).*$", "\\1", line))
  expect_lte(abs(value - max(m$resolution_error)), 6e-4)
  expect_false(any(grepl("left out", ck$printed)))
})

test_that("data of binary or categorical covariates keep their other verdicts", {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", y = stats::rbinom(200, 1, 0.4),
                    b1 = stats::rbinom(200, 1, 0.4),
                    b2 = stats::rbinom(200, 1, 0.3))
  code <- sample(0:2, 200, TRUE, prob = c(0.6, 0.2, 0.2))
  ipd$g2 <- as.integer(code == 1)
  ipd$g3 <- as.integer(code == 2)
  agd <- data.frame(trt = "B", n = 100, r = 40, b1_mean = 0.4, b2_mean = 0.3,
                    g2_mean = 0.2, g3_mean = 0.3)
  cases <- list(
    binary = list(covs = c("b1", "b2"),
                  ds = list(b1 = distr(qbern, prob = b1_mean),
                            b2 = distr(qbern, prob = b2_mean))),
    categorical = list(covs = c("g2", "g3"),
                       ds = list(g = categorical(g2 = g2_mean,
                                                 g3 = g3_mean)))
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    dat <- combine_data(
      set_ipd(ipd, "trt", "y", cs$covs),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = paste0(cs$covs, "_mean"))
    )
    d <- suppressWarnings(do.call(add_integration, c(
      list(dat, n_int = 64L, verbose = FALSE), cs$ds
    )))
    out <- NULL
    printed <- utils::capture.output(expect_no_warning(
      out <- do.call(check_integration, c(list(d), cs$ds))
    ))
    expect_identical(out$verdict$resolution, "unavailable", label = nm)
    expect_identical(out$verdict$target_moments, "close", label = nm)
    expect_identical(out$verdict$declaration, "close", label = nm)
    expect_false(any(grepl("beyond budget|Increase n_int", printed)),
                 label = nm)
    expect_true(any(grepl("^Grid against the declared distributions",
                          printed)), label = nm)
  }
})
