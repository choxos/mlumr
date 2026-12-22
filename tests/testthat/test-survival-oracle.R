# The survival verdicts of check_identification() against the rank of the
# information of the reported data (helper-survival-oracle.R): identified
# slopes have full information at zero slopes and at generic values, slopes
# not identified have deficient information at every generic value.

.so_both <- function(dat, dist, aux_by = ".trt", intercepts = "treatment",
                     model = "relaxed") {
  lay <- .layout_skeleton(dat, model = model, intercepts = intercepts)
  tab <- .identification_table(
    dat, lay, NULL, aux_by = aux_by,
    baseline = if (dist == "exponential") "none" else "parametric"
  )
  set.seed(2026)
  or <- .so_oracle(dat, lay, aux_by, dist)
  tab$oracle <- or$verdict
  list(table = tab, margin = or$margin)
}

# Patients of A, two arms of B and one of C; x2 is constant.
.so_arms <- function(x1_sd = 1, x2_sd = 0) {
  .ssi_data(
    data.frame(trt = "A", study = "S1", x1_mean = 0, x1_sd = 1, x2_mean = 0,
               x2_sd = 1),
    data.frame(trt = c("B", "B", "C"), study = c("S2", "S3", "S4"),
               x1_mean = c(0, 0.5, 0), x1_sd = x1_sd, x2_mean = 0,
               x2_sd = x2_sd)
  )
}

.so_x1_of <- function(got, label) {
  got$table[got$table$label %in% label & got$table$covariate == "x1", ]
}

test_that("the survival verdicts agree with the information of the reports", {
  dists <- c("exponential", "weibull", "lognormal")
  seen <- character(0)
  for (i in 3101:3136) {
    # The last layouts have a third covariate aliased with the others.
    dat <- .so_make_data(i, alias = i > 3124L)
    pooled <- i %% 3L > 0L
    got <- .so_both(dat, dists[[i %% 3L + 1L]],
                    aux_by = if (i %% 2L) ".trt" else "none",
                    intercepts = if (pooled) "treatment" else "study")
    rule <- ifelse(is.na(got$table$identified), "NA",
                   as.character(got$table$identified))
    or <- got$table$oracle
    lab <- sprintf("layout %d", i)
    expect_true(all(or[rule == "TRUE"] == "TRUE"), label = lab)
    expect_true(all(or[rule == "FALSE"] == "FALSE"), label = lab)
    # The rank decisions have a wide margin.
    expect_lt(got$margin[["dropped"]], 1e-12, label = lab)
    expect_gt(got$margin[["kept"]], 1e-7, label = lab)
    seen <- c(seen, paste(rule, or))
  }
  expect_true(all(c("TRUE TRUE", "FALSE FALSE", "NA shape", "NA late") %in%
                    seen))
})

test_that("two arms with one report each do not identify a slope and a shape", {
  dat <- .so_arms()
  for (dist in c("weibull", "lognormal")) {
    full <- .so_x1_of(.so_both(dat, dist), "B")
    expect_true(full$identified, label = dist)
    expect_identical(full$oracle, "TRUE", label = dist)
    # Two numbers for an intercept, a slope and a shape.
    few <- .so_reports(dat, c("full", "censored", "events", "full"))
    v <- .so_x1_of(.so_both(few, dist), "B")
    expect_identical(v$oracle, "FALSE", label = dist)
    expect_true(is.na(v$identified), label = dist)
    expect_match(v$reason, "report too few distinct times", label = dist)
    # One more reported number settles it.
    more <- .so_reports(dat, c("full", "censored", "both", "full"))
    v <- .so_x1_of(.so_both(more, dist), "B")
    expect_identical(v$oracle, "TRUE", label = dist)
    expect_true(v$identified, label = dist)
  }
})

test_that("without a shape the spread of another covariate uses a report up", {
  # Exponential arms, one report each: the locations give the x1 slope at
  # zero slopes, and elsewhere the x2 slope moves with it.
  few <- c("full", "censored", "censored", "full")
  one <- .so_x1_of(.so_both(.so_reports(.so_arms(), few), "exponential"), "B")
  expect_identical(one$oracle, "TRUE")
  expect_true(one$identified)
  two <- .so_reports(.so_arms(x2_sd = 1), few)
  v <- .so_x1_of(.so_both(two, "exponential"), "B")
  expect_identical(v$oracle, "late")
  expect_true(is.na(v$identified))
})

test_that("an arm without covariate spread reports one linear predictor", {
  # Exponential arms of B: S2 on one covariate value, with all its times,
  # and S3 with one report and a spread x2. Two numbers for an intercept
  # and two slopes; the 30 times of S2 add none.
  dat <- .ssi_data(
    data.frame(trt = "A", study = "S1", x1_mean = 0, x1_sd = 1, x2_mean = 0,
               x2_sd = 1),
    data.frame(trt = c("B", "B", "C"), study = c("S2", "S3", "S4"),
               x1_mean = c(0.5, 1, 0), x1_sd = 0, x2_mean = 0.5,
               x2_sd = c(0, 1, 1))
  )
  v <- .so_x1_of(.so_both(dat, "exponential"), "B")
  expect_identical(v$oracle, "TRUE")
  expect_true(v$identified)
  dat <- .so_reports(dat, c("full", "full", "censored", "full"))
  v <- .so_x1_of(.so_both(dat, "exponential"), "B")
  expect_identical(v$oracle, "late")
  expect_true(is.na(v$identified))
})

test_that("nuisance slopes that alias each other use one report between them", {
  # Three exponential arms of B without covariate spread, at (0, 0, 0),
  # (1, 0, 0) and (0, 1, 1): their linear predictors give the intercept, the
  # x1 slope and the sum of the other two.
  arms <- function(x2_sd = 0) {
    .ssi_data(
      data.frame(trt = "A", study = "S1", x1_mean = 0, x1_sd = 1,
                 x2_mean = 0, x2_sd = 1),
      data.frame(trt = c("B", "B", "B", "C"),
                 study = c("S2", "S3", "S4", "S5"),
                 x1_mean = c(0, 1, 0, 0), x1_sd = 0,
                 x2_mean = c(0, 0, 1, 0), x2_sd = x2_sd)
    )
  }
  same <- function(x) x[, 2L]
  dat <- .so_third(arms(), same, "arms")
  b <- .so_both(dat, "exponential")$table
  b <- b[b$label %in% "B", ]
  expect_identical(b$oracle, c("TRUE", "FALSE", "FALSE"))
  expect_identical(b$identified, c(TRUE, FALSE, FALSE))
  # With one report each and a spread in x2, x3 = x2 at every point still
  # counts once; the three reports give x1 at zero slopes and elsewhere.
  few <- c("full", rep("censored", 4L))
  one <- .so_reports(.so_third(arms(c(0, 1, 1, 1)), same, "arms"), few)
  v <- .so_x1_of(.so_both(one, "exponential"), "B")
  expect_identical(v$oracle, "TRUE")
  expect_true(v$identified)
  # x3 agrees with x2 in the arms' means alone: two slopes for one number.
  own <- .so_third(arms(c(0, 1, 1, 1)), same, "patients")
  q <- dim(own$integration_points)[[2L]]
  own$integration_points[, , 3L] <- own$integration_points[, q:1, 3L]
  means <- apply(own$integration_points, c(1L, 3L), mean)
  expect_equal(means[, 3L], means[, 2L])
  v <- .so_x1_of(.so_both(.so_reports(own, few), "exponential"), "B")
  expect_identical(v$oracle, "late")
  expect_true(is.na(v$identified))
})

test_that("a slope must be separated at zero slopes beside the shape", {
  # Patients of B all with their event at one time, x3 = 2 x2 in them, and
  # an arm of B with one report. At zero slopes the patients do not separate
  # the shape from the intercept, so the arm's report cannot settle both the
  # shape and what tells x2 from x3; at other values it can.
  dat <- .ssi_data(
    data.frame(trt = c("A", "B"), study = c("S1", "S2"), x1_mean = 0,
               x1_sd = 1, x2_mean = 0, x2_sd = 1),
    data.frame(trt = c("B", "C"), study = c("S3", "S4"), x1_mean = c(1, 0),
               x1_sd = 1, x2_mean = c(0.5, 0), x2_sd = 1)
  )
  dat <- .so_third(dat, function(x) 2 * x[, 2L], "patients")
  dat <- .so_reports(dat, c("full", "events", "events", "full"))
  for (dist in c("weibull", "lognormal")) {
    b <- .so_both(dat, dist)$table
    b <- b[b$label %in% "B", ]
    expect_identical(b$oracle, c("TRUE", "shape", "shape"), label = dist)
    expect_identical(b$identified, c(TRUE, NA, NA), label = dist)
  }
  # The shape column against differences of the Weibull log likelihood.
  d <- data.frame(.time = c(2, 2, 2, 2, 4, 2),
                  .start_time = c(0, 0, 0, 1, 0, 0),
                  .delay_time = c(0, 0, 0.5, 0, 0, 0.5),
                  .status = c(0, 1, 1, 3, 2, 2))
  loglik <- function(mu, ls) {
    haz <- function(u) exp(mu) * u^exp(ls)
    from <- ifelse(d$.status == 3, d$.start_time, d$.delay_time)
    haz(d$.delay_time) + ifelse(
      d$.status == 0, -haz(d$.time),
      ifelse(d$.status == 1,
             mu + ls + (exp(ls) - 1) * log(d$.time) - haz(d$.time),
             log(exp(-haz(from)) - exp(-haz(d$.time))))
    )
  }
  mu <- log(1 / 8)
  h <- 1e-5
  expect_equal(.zero_slope_shape(d),
               (loglik(mu, h) - loglik(mu, -h)) /
                 (loglik(mu + h, 0) - loglik(mu - h, 0)), tolerance = 1e-8)
})

test_that("patients all censored at one time leave the slopes a free scale", {
  dat <- .so_reports(.so_arms(), c("censored", "full", "full", "full"))
  a <- .so_x1_of(.so_both(dat, "lognormal"), "A")
  expect_identical(a$oracle, "late")
  expect_true(is.na(a$identified))
  # The ridge: sigma, the slope and log(t) - mu doubled together.
  x <- dat$ipd$data$x1
  s <- function(k) {
    stats::pnorm((log(1.25) - (log(1.25) - 0.4 * k) - 0.7 * k * x) / (1.3 * k),
                 lower.tail = FALSE)
  }
  expect_equal(s(2), s(1), tolerance = 1e-14)
  # The same with one shape for every arm, unless another arm settles it.
  every <- .so_reports(.so_arms(), rep("censored", 4L))
  a <- .so_x1_of(.so_both(every, "lognormal", "none"), "A")
  expect_identical(a$oracle, "late")
  expect_true(is.na(a$identified))
  a <- .so_x1_of(.so_both(dat, "lognormal", "none"), "A")
  expect_identical(a$oracle, "TRUE")
  expect_true(a$identified)
  # A slope another group with events shares keeps its verdict.
  spfa <- .so_both(.so_reports(.so_arms(x2_sd = 1),
                               c("full", "censored", "full", "full")),
                   "lognormal", model = "spfa")
  expect_true(all(spfa$table$identified))
  expect_true(all(spfa$table$oracle == "TRUE"))
  # Under one exponential shape there is no scale to free.
  a <- .so_x1_of(.so_both(dat, "exponential"), "A")
  expect_identical(a$oracle, "TRUE")
  expect_true(a$identified)
})

test_that("a largest matching counts what each intercept's reports can hold", {
  enters <- rbind(c(TRUE, TRUE, FALSE), c(TRUE, FALSE, TRUE))
  expect_equal(.match_reports(enters, c(1L, 1L)), 2)
  expect_equal(.match_reports(enters, c(1L, 2L)), 3)
  expect_equal(.match_reports(enters, c(0L, 5L)), 2)
  # Three unknowns, one intercept: 2 and 3 are dependent there.
  apart <- function(a, set) a != 1L || !all(2:3 %in% set)
  expect_equal(.match_reports(matrix(TRUE, 1L, 3L), 3L, apart), 2)
  # A chain: 1 gives its place to 3 only by moving to the second intercept.
  chain <- rbind(c(TRUE, FALSE, TRUE), c(TRUE, TRUE, FALSE))
  expect_equal(.match_reports(chain, c(1L, 2L)), 3)
})
