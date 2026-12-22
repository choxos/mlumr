# The certificates behind the slope verdicts: an identified slope needs a
# certificate that holds away from zero slopes, and a slope reported as not
# identified needs an alias confirmed exactly on the stored values.

test_that("a slope the means separate only at zero slopes is not established", {
  # Two binary rows of C's intercept: x equally at +-0.74 and +-1.28 (SDs
  # 0.74 and 1.28 on two points), z fixed at -0.27 and -0.11. At zero
  # slopes the means separate z's slope; away from zero x's slope moves
  # the rows' tilted means of z too, and the two rows cannot hold three
  # unknowns.
  rows <- data.frame(study = "S3", x_mean = 0, x_sd = c(0.74, 1.28),
                     z_mean = c(-0.27, -0.11), z_sd = 0)
  dat <- .ic_data("binomial", rows, n_int = 2L)
  v <- .ic_c(dat)
  expect_true(is.na(v$identified[["z"]]))
  expect_match(v$reason[["z"]], "no subset of the rows certifies",
               fixed = TRUE)
  # The ridge through the truth: (a, b_z) solved at fixed b_x reproduce
  # both probabilities.
  x1 <- c(-0.74, 0.74)
  x2 <- c(-1.28, 1.28)
  p <- function(a, bx, bz) {
    c(mean(stats::plogis(a + bx * x1 - 0.27 * bz)),
      mean(stats::plogis(a + bx * x2 - 0.11 * bz)))
  }
  target <- p(0.4, 0, 0)
  for (bx in c(0.5, 1)) {
    f <- function(v) sum((p(v[[1L]], bx, v[[2L]]) - target)^2)
    o <- stats::optim(c(0.4, 0), f, method = "BFGS",
                      control = list(reltol = 1e-20, maxit = 1e4))
    expect_lt(max(abs(p(o$par[[1L]], bx, o$par[[2L]]) - target)), 1e-7)
    expect_gt(abs(o$par[[2L]]), 0.1)
  }
  # The binary information at generic values does not separate z's slope.
  set.seed(2026)
  orc <- .oi_mean_oracle(dat, v$layout, "binomial")
  expect_identical(orc[[which(v$table$label %in% "C" &
                                v$table$covariate == "z")]], "FALSE")
})

test_that("under the identity link the row means stay exact", {
  rows <- data.frame(study = "S3", x_mean = 0, x_sd = c(0.74, 1.28),
                     z_mean = c(-0.27, -0.11), z_sd = 0)
  dat <- .ic_data("normal", rows, n_int = 2L)
  v <- .ic_c(dat)
  expect_true(v$identified[["z"]])
  expect_false(v$identified[["x"]])
})

test_that("a slope the patients identify stays identified in a deficient block", {
  # x's slope is shared by every group and z's relaxed: C's own z slope
  # rests on one row and is not identified, and its block holds the shared
  # x slope, which the patients of A and B identify.
  rows <- data.frame(study = "S3", x_mean = 0.2, x_sd = 1, z_mean = 0.1,
                     z_sd = 1)
  dat <- .ic_data("binomial", rows)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          relax = "z")
  tab <- .identification_table(dat, lay, NULL)
  expect_true(tab$identified[tab$covariate == "x"])
  expect_false(isTRUE(tab$identified[tab$label %in% "C" &
                                       tab$covariate == "z"]))
})

test_that("a confirmed alias stays not identified beside an identified slope", {
  # C's rows under one intercept: z is 1 in every row and every point, x
  # varies between rows. x's slope is identified, z's aliased exactly.
  rows <- data.frame(study = "S3", x_mean = c(-0.5, 0.5), x_sd = 1,
                     z_mean = 1, z_sd = 0)
  dat <- .ic_data("binomial", rows)
  v <- .ic_c(dat)
  expect_true(v$identified[["x"]])
  expect_false(v$identified[["z"]])
})

test_that("an alias with coefficients from the data is confirmed exactly", {
  # Normal identity link, two rows of one intercept and two slopes: the
  # alias direction is (dz, -dx), from the stored means.
  rows <- data.frame(study = "S3", x_mean = c(0.13, 0.71), x_sd = 1,
                     z_mean = c(-0.37, 0.29), z_sd = 1)
  for (fam in c("normal", "binomial")) {
    dat <- .ic_data(fam, rows)
    v <- .ic_c(dat)
    if (fam == "normal") {
      expect_false(any(v$identified), label = fam)
    } else {
      expect_true(all(is.na(v$identified)), label = fam)
    }
  }
})

test_that("rounding alone does not make an alias", {
  # z constant at 0 and at 1e-14 in two rows of one intercept, x constant
  # too: the stored values separate z's slope, at the scale of rounding.
  for (delta in c(1e-14, 1e-300)) {
    rows <- data.frame(study = "S3", x_mean = 0.3, x_sd = 0,
                       z_mean = c(0, delta), z_sd = 0)
    dat <- .ic_data("binomial", rows)
    v <- .ic_c(dat)
    expect_false(isFALSE(v$identified[["z"]]), label = delta)
    expect_false(v$identified[["x"]], label = delta)
  }
  rows <- data.frame(study = "S3", x_mean = 0.3, x_sd = 0,
                     z_mean = c(0, 1e-14), z_sd = 0)
  v <- .ic_c(.ic_data("binomial", rows))
  expect_match(v$reason[["z"]], "scale of rounding", fixed = TRUE)
})

test_that("before integration the declared points decide, through every covariate", {
  # Three Poisson rows: (0, 0) and (1, 1) fixed, and x spread about 1 with
  # z = 1. z has no spread of its own, but x's spread in the third row
  # separates |b_x|, which separates z's slope through the second row.
  rows <- data.frame(study = "S3", x_mean = c(0, 1, 1), x_sd = c(0, 0, 1),
                     z_mean = c(0, 1, 1), z_sd = 0)
  dat <- .ic_data("poisson", rows, integrate = FALSE)
  v <- .ic_c(dat)
  expect_false(isFALSE(v$identified[["z"]]))
  # The information on the answer's points: rank 2 at zero, 3 at a generic
  # point, and 2 without c there.
  rates <- function(th) {
    c(exp(th[[1L]]), exp(th[[1L]] + th[[2L]] + th[[3L]]),
      exp(th[[1L]] + th[[3L]]) * (1 + exp(2 * th[[2L]])) / 2)
  }
  jac <- function(th) {
    vapply(1:3, function(j) {
      h <- 1e-6
      (rates(replace(th, j, th[[j]] + h)) -
         rates(replace(th, j, th[[j]] - h))) / (2 * h)
    }, numeric(3))
  }
  rk <- function(m) {
    d <- svd(m)$d
    sum(d > 1e-9 * max(d))
  }
  expect_identical(rk(jac(c(0.2, 0, 0))), 2L)
  expect_identical(rk(jac(c(0.2, 0.5, 0.3))), 3L)
  expect_identical(rk(jac(c(0.2, 0.5, 0.3))[, -3L]), 2L)
  # A covariate that cannot vary in any row, nor move with another's
  # spread, is still aliased before integration.
  fixed <- data.frame(study = "S3", x_mean = c(-0.5, 0.5), x_sd = 1,
                      z_mean = 1, z_sd = 0)
  v <- .ic_c(.ic_data("poisson", fixed, integrate = FALSE))
  expect_false(v$identified[["z"]])
})

test_that("a slope can lose identification at exceptional values", {
  # Three Poisson rows of one intercept: {(0,0),(1,0)}, {(0,1),(1,1)},
  # {(0,0),(0,0),(1,1)}. Full rank at zero and generic values; at
  # c = log 2 every b reproduces the rates with a moved intercept. The
  # verdict does not promise identification at every value.
  rates <- function(a, b, c) {
    m1 <- exp(a) * (1 + exp(b)) / 2
    c(m1, exp(c) * m1, exp(a) * (2 + exp(b + c)) / 3)
  }
  target <- rates(0.4, 0.5, log(2))
  m1 <- target[[1L]]
  dev <- vapply(seq(-2, 2, length.out = 41L), function(b) {
    max(abs(rates(log(2 * m1) - log(1 + exp(b)), b, log(2)) - target))
  }, numeric(1))
  expect_lt(max(dev), 1e-13)
  rd <- test_path("..", "..", "man", "check_identification.Rd")
  skip_if_not(file.exists(rd))
  help <- paste(readLines(rd), collapse = " ")
  expect_match(help, "at exceptional values a slope can lose", fixed = TRUE)
  expect_match(help, "the identity link of the normal family the information",
               fixed = TRUE)
})

test_that("the certificates agree with the information on random layouts", {
  set.seed(2026)
  seen <- character(0)
  for (i in seq_len(10L)) {
    n_trt <- sample(3:4, 1L)
    base <- .oi_make_data(2L, n_trt, sample(1:3, n_trt, TRUE),
                          sample(1:2, 1L), FALSE)
    for (fam in c("binomial", "poisson", "normal")) {
      d <- .oi_rebuild(base, family = fam)
      lay <- .layout_skeleton(d, model = "relaxed",
                              intercepts = sample(c("study", "treatment"), 1L))
      tab <- .identification_table(d, lay, NULL)
      orc <- .oi_mean_oracle(d, lay, fam)
      rule <- ifelse(is.na(tab$identified), "NA",
                     as.character(tab$identified))
      expect_true(all(orc[rule == "TRUE"] == "TRUE"), label = paste(i, fam))
      expect_true(all(orc[rule == "FALSE"] == "FALSE"),
                  label = paste(i, fam))
      seen <- c(seen, rule)
    }
  }
  expect_true(all(c("TRUE", "FALSE", "NA") %in% seen))
})

test_that("a slope the rows of another group make certain is identified", {
  # x relaxed, z shared; every row has one value of each (SD 0). The
  # patients have z = 0, so only aggregate rows can inform the shared z
  # slope: D's two rows differ in z alone, and with z's slope known C's two
  # rows, which differ in both, separate C's x slope. C's rows alone cannot.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), z = 0,
                    y = stats::rbinom(2L * n, 1L, 0.5))
  agd <- data.frame(trt = c("C", "C", "D", "D"),
                    study = c("S3", "S3", "S4", "S4"),
                    x_mean = c(0.2, 0.7, 0.3, 0.3), x_sd = 0,
                    z_mean = c(0.1, 0.6, 0.2, 0.9), z_sd = 0,
                    n = 100L, r = 40L)
  dat <- suppressWarnings(suppressMessages(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", c("x", "z"), study = "study"),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c("x_mean", "z_mean"), cov_sds = c("x_sd", "z_sd"),
              study = "study")
    ),
    n_int = 8L, verbose = FALSE, cor_adjust = "none",
    cor = matrix(c(1, 0, 0, 1), 2L, dimnames = list(c("x", "z"),
                                                    c("x", "z"))),
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
  )))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          relax = "x")
  tab <- .identification_table(dat, lay, NULL)
  cx <- tab$label %in% "C" & tab$covariate == "x"
  expect_true(tab$identified[cx])
  set.seed(2026)
  expect_identical(.oi_mean_oracle(dat, lay, "binomial")[cx], "TRUE")
})

test_that("a null direction is checked against every row", {
  # Three rows of one intercept at (0, 0), (1, 1) and (2, 2 + 2^-51): the
  # first two propose the direction (1, -1), which the third breaks by
  # 2^-51, below the numerical rank tolerance. Neither slope is aliased on
  # the stored values.
  rows <- data.frame(study = "S3", x_mean = c(0, 1, 2), x_sd = 0,
                     z_mean = c(0, 1, 2 + 2^-51), z_sd = 0)
  v <- .ic_c(.ic_data("normal", rows))
  expect_false(any(v$identified %in% FALSE))
  # At (2, 2) the direction holds exactly.
  rows$z_mean[[3L]] <- 2
  v <- .ic_c(.ic_data("normal", rows))
  expect_true(all(v$identified %in% FALSE))
})

test_that("systems without patients or rows are empty, not errors", {
  none <- .verdict_rows(list(), NULL, integer(0), integer(0), integer(0),
                        character(0), logical(0), 2L)
  both <- .verdict_bind(none, none)
  expect_length(both$mu, 0L)
  lay <- list(n_mu = 1L, n_slope_par = 1L, slope_map = matrix(1L, 1L, 1L),
              slope_of_mu = 1L)
  # No row left (no patients, every row absorbed): every slope is aliased.
  expect_identical(.exact_alias_test(both, lay, 1L, 1)(1L), "alias")
})

test_that("rank certificates are lower bounds with a stated margin", {
  set.seed(2026)
  a <- matrix(stats::rnorm(40), 20L, 2L)
  u <- stats::rnorm(20)
  u <- qr.resid(qr(a), u)
  near <- function(delta) {
    cbind(a, a %*% c(0.3, -1.7) + delta * u / sqrt(sum(u^2)))
  }
  # Full column rank to the floating point rank, inside the margin.
  m <- near(2e-13)
  expect_identical(.verdict_rank(m), 3L)
  expect_false(.verdict_full(m))
  expect_false(.verdict_drop(m, 3L))
  # Well beyond it.
  m <- near(1e-6)
  expect_true(.verdict_full(m))
  expect_true(.verdict_drop(m, 3L))
  # An intercept column is eliminated exactly, whatever the location.
  big <- cbind(1, 1e9 + c(0.25, 0.5, 0.75), 1e9 + c(0.5, 1, 1.5))
  expect_identical(.verdict_rank(big, 1L), 2L)
  expect_false(.verdict_drop(big, 3L, 1L))
  # Rows that each solve their own intercept leave nothing to rank.
  one <- cbind(diag(2), c(1e9, 2e9))
  expect_identical(.verdict_rank(one, 1:2), 2L)
})

test_that("before integration distinct strata of one declared mean and SD stay apart", {
  # Two Poisson rows of C's intercept, strata at (-1, 1) with counts (5, 5)
  # and at (-2, 0.5) with counts (2, 8): mean 0 and SD sqrt(10 / 9) both,
  # but their mean rates are different functions of the slope away from
  # zero, so the slope is not an exact alias before integration or after.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), y = stats::rpois(2L * n, 2),
                    E = 1)
  agd <- data.frame(trt = "C", study = "S3", x_mean = 0, x_sd = sqrt(10 / 9),
                    n = 10L, r = c(12L, 20L), E = 10)
  a <- set_agd(agd, "trt", family = "poisson", outcome_n = "n",
               outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
               cov_sds = "x_sd", study = "study")
  a <- set_strata(a, data.frame(row = c(1, 1, 2, 2), x = c(-1, 1, -2, 0.5),
                                count = c(5, 5, 2, 8)))
  dat <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", "y", "x", family = "poisson", study = "study",
            exposure = "E"), a
  ))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  keys <- .agd_declared_row_keys(dat)
  expect_false(identical(keys[[1L]], keys[[2L]]))
  before <- .identification_table(dat, lay, NULL)
  expect_true(is.na(before$identified[before$label %in% "C"]))
  after <- .identification_table(suppressWarnings(suppressMessages(
    add_integration(dat, n_int = 16L, verbose = FALSE,
                    x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
  )), lay, NULL)
  expect_identical(after$identified[after$label %in% "C"],
                   before$identified[before$label %in% "C"])
})

test_that("before integration binary rows at different follow-up times stay apart", {
  # Count patients, and two binary rows of C's intercept with one declared
  # proportion of a binary covariate at follow-up times 1 and 3.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    z = stats::rbinom(2L * n, 1L, 0.4),
                    y = stats::rpois(2L * n, 2), E = 1)
  agd <- data.frame(trt = "C", study = "S3", z_mean = 0.4, n = 100L,
                    r = c(30L, 55L), fu = c(1, 3))
  dat <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", "y", "z", family = "poisson", study = "study",
            exposure = "E"),
    set_agd(agd, "trt", family = "binomial", outcome_n = "n",
            outcome_r = "r", cov_means = "z_mean", cov_types = "binary",
            study = "study", follow_up = "fu")
  ))
  keys <- .agd_declared_row_keys(dat)
  expect_false(identical(keys[[1L]], keys[[2L]]))
  # A row whose covariate cannot vary is keyed without its time.
  fixed <- dat
  fixed$agd$data$z_mean <- 1
  keys <- .agd_declared_row_keys(fixed)
  expect_identical(keys[[1L]], keys[[2L]])
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  tab <- .identification_table(dat, lay, NULL)
  expect_true(is.na(tab$identified[tab$label %in% "C"]))
})

test_that("before integration the strata, not the declared spread, give the points", {
  # C's three rows are strata on which z equals x: their declared means and
  # SDs allow x and z to vary apart, but at every patient of the strata the
  # two slopes enter only as their sum, an exact alias.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), z = stats::rnorm(2L * n),
                    y = stats::rpois(2L * n, 2), E = 1)
  st <- data.frame(row = rep(1:3, each = 2L),
                   x = c(-1, 1, -0.5, 1.5, 0, 2), count = 5)
  st$z <- st$x
  m <- as.numeric(tapply(st$x, st$row, mean))
  s <- as.numeric(tapply(st$x, st$row, stats::sd))
  agd <- data.frame(trt = "C", study = "S3", x_mean = m, x_sd = s,
                    z_mean = m, z_sd = s, n = 10L, r = c(12L, 20L, 25L),
                    E = 10)
  a <- set_agd(agd, "trt", family = "poisson", outcome_n = "n",
               outcome_r = "r", outcome_E = "E",
               cov_means = c("x_mean", "z_mean"),
               cov_sds = c("x_sd", "z_sd"), study = "study")
  dat <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", "y", c("x", "z"), family = "poisson",
            study = "study", exposure = "E"),
    set_strata(a, st)
  ))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  tab <- .identification_table(dat, lay, NULL)
  expect_false(any(tab$identified[tab$label %in% "C"]))
})

test_that("before integration a covariate without an SD column may vary", {
  # set_agd() accepts a continuous covariate without `cov_sds` and stores
  # no SD column. Until add_integration() declares its law, the
  # certificate reads that SD as unreported, as it reads a missing value:
  # the covariate may vary in every row, like one of a reported SD.
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), z = stats::rnorm(2L * n),
                    y = stats::rpois(2L * n, 2), E = 1)
  agd <- data.frame(trt = "C", study = "S3", x_mean = c(0, 1, 1),
                    x_sd = c(0, 0, 1), z_mean = c(0, 1, 1), z_sd = 1,
                    n = 100L, r = 40L, E = 100)
  build <- function(z_sd) {
    a <- set_agd(agd, "trt", family = "poisson", outcome_n = "n",
                 outcome_r = "r", outcome_E = "E",
                 cov_means = c("x_mean", "z_mean"), cov_sds = c("x_sd", z_sd),
                 cov_types = c("continuous", "continuous"), study = "study")
    suppressMessages(combine_data(
      set_ipd(ipd, "trt", "y", c("x", "z"), family = "poisson",
              study = "study", exposure = "E"),
      a
    ))
  }
  absent <- build(NA)
  expect_false("z_sd" %in% names(absent$agd$data))
  got <- .ic_c(absent)
  want <- .ic_c(build("z_sd"))
  expect_identical(got$identified, want$identified)
  expect_identical(got$reason, want$reason)
  expect_no_error(suppressWarnings(suppressMessages(
    check_identification(absent, model = "relaxed", intercepts = "treatment")
  )))
})

# Three treatments with patients of A on `patients`, ordinary rows, and one
# arm declared by its margins (`subgroup_method = "joint"`) over two binary
# covariates: the ordinary rows keep the verdicts they have without it.
.ic_binomial <- function(patients, trt, study) {
  patients$trt <- trt
  patients$study <- study
  set_ipd(patients, "trt", "y", setdiff(names(patients),
                                        c("trt", "study", "y")),
          study = "study")
}

.ic_arm <- function(rows, types, ...) {
  covs <- names(types)
  sds <- ifelse(types == "continuous", paste0(covs, "_sd"), NA)
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = paste0(covs, "_mean"), cov_sds = sds,
          cov_types = unname(types), study = "study", ...)
}

.ic_joint <- function(trt, study, split, overall, types) {
  rows <- data.frame(
    trt = trt, study = study, n = c(200, 100, 100, 100, 100),
    r = c(60, 20, 40, 25, 35),
    sub = c(NA, paste(split[[1L]], "==", 0:1), paste(split[[2L]], "==", 0:1))
  )
  for (v in names(overall)) rows[[v]] <- c(overall[[v]], rep(NA, 4L))
  .ic_arm(rows, types, subgroup = "sub", subgroup_method = "joint")
}

.ic_integrate <- function(ipd, agd, n_int, ...) {
  dat <- suppressMessages(combine_data(ipd, agd))
  suppressWarnings(suppressMessages(add_integration(
    dat, n_int = n_int, verbose = FALSE, cor = diag(length(dat$covariates)),
    cor_adjust = "none", ...
  )))
}

test_that("a joint arm does not certify the slopes of ordinary rows", {
  types <- c(x = "continuous", z = "binary", u = "binary", v = "binary")
  patients <- expand.grid(x = -1:2, z = 0:1, u = 0:1, v = 0:1, y = 0:1)
  # x is -1 or 2 with chances 2/3 and 1/3 in B's second study.
  two <- function(p, mean, sd) {
    if (all(sd == 0)) rep_len(mean, length(p)) else ifelse(p < 2 / 3, -1, 2)
  }
  b <- .ic_arm(data.frame(trt = "B", study = c("B1", "B2"), n = c(100, 90),
                          r = c(50, 45), x_mean = 0, x_sd = c(0, sqrt(2)),
                          z_mean = 0:1, u_mean = 0, v_mean = 0), types)
  joint <- .ic_joint("C", "S3", c("u", "v"),
                     list(x_mean = 0, x_sd = 0, z_mean = 0, u_mean = 0.5,
                          v_mean = 0.5), types)
  verdict <- function(ipd, agd) {
    dat <- .ic_integrate(ipd, agd, 6, x = distr(two, mean = x_mean, sd = x_sd),
                         z = distr(qbern, prob = z_mean),
                         u = distr(qbern, prob = u_mean),
                         v = distr(qbern, prob = v_mean))
    tab <- check_identification(
      dat, model = "relaxed", relax = c("x", "z"), intercepts = "treatment",
      slope_class = c(A = "ac", B = "b", C = "ac"), verbose = FALSE
    )$parameters
    stats::setNames(tab$identified, paste(tab$label, tab$covariate))
  }
  a <- .ic_binomial(patients, "A", "S1")
  with_joint <- verdict(list(a), list(b, joint))
  expect_true(is.na(with_joint[["b z"]]))
  expect_true(with_joint[["ac x"]])
  expect_identical(
    with_joint, verdict(list(a, .ic_binomial(patients, "C", "S3")), list(b))
  )
  # Both of B's rows are at 1/2 at zero slopes and at this other setting.
  bx <- log(10) / 3
  expect_equal(sum(c(2, 1) / 3 * stats::plogis(bx - log(2) + bx * c(-1, 2))),
               0.5)
})

test_that("a joint arm does not turn a near alias of the rows into a refusal", {
  # z differs between C's rows, and x only by 2^-60, which the patients'
  # scale hides from the rank: an alias of the working precision alone.
  types <- c(x = "continuous", z = "binary")
  patients <- expand.grid(x = c(-1, 1), z = 0:1, y = 0:1)
  margins <- data.frame(
    trt = "B", study = "S2", n = c(200, 100, 100, 100, 100),
    r = c(60, 20, 40, 30, 30), x_mean = c(0, rep(NA, 4L)),
    x_sd = c(1, rep(NA, 4L)), z_mean = c(0.5, rep(NA, 4L)),
    sub = c(NA, "x < 0", "x >= 0", "z == 0", "z == 1")
  )
  joint <- .ic_arm(margins, types, subgroup = "sub",
                   subgroup_method = "joint")
  c_rows <- .ic_arm(data.frame(trt = "C", study = "S3", n = 100,
                               r = c(50, 60, 55), x_mean = c(0, 0, 2^-60),
                               x_sd = 0, z_mean = c(0, 1, 0)), types)
  dat <- .ic_integrate(list(.ic_binomial(patients, "A", "S1")),
                       list(joint, c_rows), 2,
                       x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
                       z = distr(qbern, prob = z_mean))
  tab <- check_identification(dat, model = "relaxed",
                              verbose = FALSE)$parameters
  expect_true(is.na(tab$identified[tab$label == "C" & tab$covariate == "x"]))
  expect_true(all(tab$identified[tab$label %in% c("A", "B")]))
})

test_that("a joint arm and a far aggregate mean do not hide patients' slopes", {
  types <- c(x = "continuous", z = "continuous", u = "binary", v = "binary")
  patients <- expand.grid(x = 2:3, z = 2:3, u = 0:1, v = 0:1, y = 0:1)
  far <- list(x_mean = 2^50, x_sd = 0, z_mean = 2.5, z_sd = 0.2,
              u_mean = 0.5, v_mean = 0.5)
  b <- .ic_arm(data.frame(trt = "B", study = "S2", n = 100, r = 40, far),
               types)
  dat <- .ic_integrate(
    list(.ic_binomial(patients, "A", "S1")),
    list(b, .ic_joint("C", "S3", c("u", "v"), far, types)), 16,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = distr(stats::qnorm, mean = z_mean, sd = z_sd),
    u = distr(qbern, prob = u_mean), v = distr(qbern, prob = v_mean)
  )
  tab <- check_identification(dat, model = "spfa", verbose = FALSE)$parameters
  # A pair of patients one unit of x apart holds the slope.
  expect_true(is.na(tab$identified[tab$covariate == "x"]))
  expect_false(any(tab$identified %in% FALSE))
})
