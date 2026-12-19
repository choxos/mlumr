# The joint law of two subgroup tables of one cohort, declared with
# set_agd(subgroup_method = "joint"): what it takes and refuses, the cohort
# record and the roles of the reported rows, how they survive combine_data()
# and imputation, and the refusal of every fit and benchmark until the Stan
# program reads the law. No sampler runs.

# An arm of 200 patients reported overall, by `x1` (a cut) and by `x2` (a
# binary covariate).
.jl_rows <- function() {
  data.frame(
    trt = "B",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
}

.jl_agd <- function(rows = .jl_rows(), method = "joint", ...) {
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), subgroup = "sub",
          subgroup_method = method, ...)
}

.jl_ipd <- function(n = 200) {
  withr::local_seed(2026)
  set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                     x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1, 0.5)),
          "trt", "y", c("x1", "x2"))
}

.jl_data <- function(agd = .jl_agd(), n_int = 64L, ...) {
  suppressWarnings(add_integration(
    combine_data(.jl_ipd(), agd), n_int = n_int, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean), ...
  ))
}

test_that("a joint arm is one cohort record and its rows keep their roles", {
  agd <- .jl_agd()
  d <- agd$data
  expect_identical(nrow(d), 1L)
  expect_identical(d$.subgroup_method, "joint")
  expect_identical(d$.n, 200)
  expect_identical(d$.r, 60)
  expect_true(is.na(d$.subgroup))
  expect_identical(d$.input_row, 1L)
  expect_identical(
    unlist(d[c(".joint_table1", ".joint_table2", ".joint_level1",
               ".joint_rest1", ".joint_level2", ".joint_rest2")],
           use.names = FALSE),
    c("x1", "x2", "x1 >= 0", "x1 < 0", "x2 == 1", "x2 == 0")
  )
  expect_identical(unlist(d[c(".joint_a", ".joint_b", ".joint_ra",
                              ".joint_rb")], use.names = FALSE),
                   c(100, 80, 40, 30))
  # The record carries the arm's covariate summaries.
  expect_identical(c(d$x1_mean, d$x1_sd, d$x2_mean), c(0, 1, 0.4))
  s <- agd$subgroups
  expect_identical(s$.role, c("redundant_overall", rep("joint_margin", 4)))
  expect_identical(s$.subgroup_method, rep("joint", 5))
  expect_false(any(s$.fitted))
  expect_identical(s$.input_row, 1:5)
  # Each patient is counted once.
  expect_identical(agd$n, 200)
  expect_identical(agd$n_events, 60)
  # Without an overall row the record is carried by the first row.
  rows <- .jl_rows()[-1, ]
  rows[1, c("x1_mean", "x1_sd", "x2_mean")] <- c(0, 1, 0.4)
  no_overall <- .jl_agd(rows)
  expect_identical(no_overall$data$.n, 200)
  expect_identical(no_overall$data$.input_row, 1L)
  expect_identical(no_overall$subgroups$.role, rep("joint_margin", 4))
})

test_that("the primary method keeps its rows and names their roles", {
  agd <- .jl_agd(method = "primary", subgroup_primary = "x1")
  expect_identical(agd$data$.subgroup, c("x1 < 0", "x1 >= 0"))
  expect_null(agd$data$.subgroup_method)
  expect_identical(agd$subgroups$.role,
                   c("reported_only", "ordinary_row", "ordinary_row",
                     "reported_only", "reported_only"))
  expect_identical(agd$subgroups$.subgroup_method, rep("primary", 5))
  # The default is the primary method.
  expect_identical(.jl_agd(method = "primary", subgroup_primary = "x1"),
                   set_agd(.jl_rows(), "trt", outcome_n = "n",
                           outcome_r = "r",
                           cov_means = c("x1_mean", "x2_mean"),
                           cov_sds = c("x1_sd", NA),
                           cov_types = c("continuous", "binary"),
                           subgroup = "sub", subgroup_primary = "x1"))
})

test_that("the record does not depend on the order of the tables or rows", {
  ref <- .jl_agd()$data
  swapped <- .jl_agd(.jl_rows()[c(1, 5, 4, 3, 2), ])$data
  expect_identical(swapped[setdiff(names(swapped), ".input_row")],
                   ref[setdiff(names(ref), ".input_row")])
  # A primary table named or not changes nothing.
  named <- .jl_agd(subgroup_primary = "x2")
  expect_identical(named$data, ref)
  expect_identical(
    .jl_data(.jl_agd(.jl_rows()[c(1, 5, 4, 3, 2), ]))$joint_cells[[1L]]$X,
    .jl_data()$joint_cells[[1L]]$X
  )
})

test_that("the joint law takes binary outcomes of binomial rows only", {
  normal <- data.frame(trt = "B", sub = c("x1 < 0", "x1 >= 0", "x2 == 0",
                                          "x2 == 1"),
                       n = c(100, 100, 120, 80), y = 1, se = 0.1,
                       x1_mean = 0, x1_sd = 1, x2_mean = 0.4)
  expect_error(
    set_agd(normal, "trt", family = "normal", outcome_n = "n",
            outcome_mean = "y", outcome_se = "se",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            subgroup = "sub", subgroup_method = "joint"),
    paste0("`subgroup_method = \"joint\"` takes binary outcomes (`family = ",
           "\"binomial\"`): the joint law is the law of the event counts of ",
           "two binary splits of one cohort. `family = \"normal\"` is ",
           "refused; give `subgroup_method = \"primary\"` to fit one table ",
           "and report the others."), fixed = TRUE
  )
  counts <- transform(.jl_rows(), E = n * 2)
  for (fam in c("poisson", "negbinomial")) {
    expect_error(
      set_agd(counts, "trt", family = fam, outcome_n = "n", outcome_r = "r",
              outcome_E = "E", cov_means = c("x1_mean", "x2_mean"),
              cov_sds = c("x1_sd", NA), subgroup = "sub",
              subgroup_method = "joint"),
      sprintf("`family = \"%s\"` is refused", fam), fixed = TRUE
    )
  }
  expect_error(
    .jl_agd(transform(.jl_rows(), fu = 1), follow_up = "fu"),
    paste0("`subgroup_method = \"joint\"` reads binomial rows. Binary rows ",
           "given `follow_up` are fitted with counts over person-time"),
    fixed = TRUE
  )
  expect_error(
    set_agd(.jl_rows(), "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            subgroup_method = "joint"),
    "`subgroup_method` says how the tables that `subgroup` declares are",
    fixed = TRUE
  )
})

test_that("the joint law takes two binary splits of two covariates", {
  expect_error(.jl_agd(.jl_rows()[1:3, ]), paste0(
    "Arm AgD_Study (B) reports 1 table (`x1`). `subgroup_method = ",
    "\"joint\"` takes exactly two complete tables per arm, each a binary ",
    "split; give `subgroup_method = \"primary\"` to fit one table and ",
    "report the others."
  ), fixed = TRUE)
  three <- rbind(.jl_rows(),
                 data.frame(trt = "B", sub = c("x3 < 1", "x3 >= 1"),
                            n = c(150, 50), r = c(40, 20), x1_mean = NA,
                            x1_sd = NA, x2_mean = NA))
  three$x3_mean <- c(0.5, rep(NA, 6))
  three$x3_sd <- c(1, rep(NA, 6))
  expect_error(
    set_agd(three, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean", "x3_mean"),
            cov_sds = c("x1_sd", NA, "x3_sd"), subgroup = "sub",
            subgroup_method = "joint"),
    "Arm AgD_Study (B) reports 3 tables (`x1`, `x2`, `x3`).", fixed = TRUE
  )
  levels <- .jl_rows()
  levels <- rbind(levels[1, ], data.frame(
    trt = "B", sub = c("x1 < -1", "x1 >= -1 & x1 < 1", "x1 >= 1"),
    n = c(30, 140, 30), r = c(5, 40, 15), x1_mean = NA, x1_sd = NA,
    x2_mean = NA
  ), levels[4:5, ])
  expect_error(.jl_agd(levels), paste0(
    "Table `x1` of arm AgD_Study (B) has 3 rows (`x1 < -1`, `x1 >= -1 & ",
    "x1 < 1`, `x1 >= 1`). `subgroup_method = \"joint\"` takes binary ",
    "splits, a binary covariate (`x == 0` and `x == 1`) or one cut of a ",
    "continuous one (`x < c` and `x >= c`); levels beyond two are refused."
  ), fixed = TRUE)
  same <- .jl_rows()
  same$tab <- c(NA, "a", "a", "b", "b")
  same$sub[4:5] <- c("x1 < 1", "x1 >= 1")
  same$n[4:5] <- c(160, 40)
  same$r[4:5] <- c(40, 20)
  expect_error(.jl_agd(same, subgroup_table = "tab"), paste0(
    "Tables `a` and `b` of arm AgD_Study (B) both split `x1`. ",
    "`subgroup_method = \"joint\"` takes two tables of two covariates; two ",
    "tables of one covariate refine one table, which the joint law does ",
    "not take."
  ), fixed = TRUE)
  gap <- .jl_rows()
  gap$sub[[3]] <- "x1 > 1"
  expect_error(.jl_agd(gap), "incomplete tables are not supported",
               fixed = TRUE)
})

test_that("margins must agree exactly, not within the tolerance", {
  off <- .jl_rows()
  off$n[4:5] <- c(121, 80)
  expect_error(.jl_agd(off, subgroup_tolerance = 1), paste0(
    "In arm AgD_Study (B), the overall row counts 200, table `x1` counts ",
    "200, table `x2` counts 201 patients: they agree within ",
    "`subgroup_tolerance` = 1 but not exactly. `subgroup_method = ",
    "\"joint\"` reads one cohort whose integer margins agree exactly across ",
    "the overall row and both tables; give `subgroup_method = \"primary\"` ",
    "to fit one table within the tolerance and report the others."
  ), fixed = TRUE)
  events <- .jl_rows()
  events$r[[3]] <- 41
  expect_error(.jl_agd(events, subgroup_tolerance = 2),
               "table `x1` counts 61, table `x2` counts 60 events",
               fixed = TRUE)
  # Beyond the tolerance, the check of every method speaks first.
  expect_error(.jl_agd(off), "(`subgroup_tolerance` = 0)", fixed = TRUE)
  # The same rows are accepted by the primary method within the tolerance.
  expect_s3_class(.jl_agd(off, method = "primary", subgroup_primary = "x1",
                          subgroup_tolerance = 1), "mlumr_agd")
})

test_that("a reported subgroup of probability zero is refused", {
  rows <- .jl_rows()
  rows$x2_mean[[1]] <- 0
  expect_error(.jl_data(.jl_agd(rows)), paste0(
    "In arm AgD_Study (B), row `x2 == 1` of table `x2` reports 80 patients, ",
    "and the arm's distribution of `x2` in add_integration() gives that row ",
    "probability zero."
  ), fixed = TRUE)
  # The primary method keeps its warning.
  expect_warning(
    add_integration(combine_data(.jl_ipd(), .jl_agd(rows, "primary",
                                                    subgroup_primary = "x1")),
                    n_int = 64L, verbose = FALSE,
                    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                    x2 = distr(qbern, prob = x2_mean)),
    "beyond three binomial standard errors", fixed = TRUE
  )
})

test_that("the cells need the exact maps of an unrepaired matrix", {
  expect_error(.jl_data(cor_mapping = "legacy"), paste0(
    "Arm AgD_Study (B) is declared `subgroup_method = \"joint\"`, and its ",
    "study AgD_Study was integrated with `cor_mapping = \"legacy\"`. The ",
    "cell probabilities of the joint law rest on the latent correlation of ",
    "the two table covariates estimated by the exact maps, and are refused ",
    "on a repaired or legacy matrix."
  ), fixed = TRUE)
  # A table of patient-level binaries with an empty cell: its estimate is
  # at a bound, and its repair by half counts is refused.
  sparse <- function() {
    i <- seq_len(60)
    set_ipd(data.frame(trt = "A", y = rep(0:1, 30), x1 = sin(1.3 * i),
                       x2 = as.numeric(sin(1.3 * i) > 0.3)),
            "trt", "y", c("x1", "x2"))
  }
  bin <- .jl_rows()
  bin$sub[2:3] <- c("x3 == 0", "x3 == 1")
  bin$x3_mean <- c(0.5, NA, NA, NA, NA)
  agd <- set_agd(bin, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean", "x3_mean"),
                 cov_sds = c("x1_sd", NA, NA), subgroup = "sub",
                 subgroup_method = "joint")
  ipd <- function() {
    i <- seq_len(60)
    x2 <- as.numeric(sin(1.3 * i) > 0.3)
    set_ipd(data.frame(trt = "A", y = rep(0:1, 30), x1 = cos(1.7 * i),
                       x2 = x2, x3 = x2),
            "trt", "y", c("x1", "x2", "x3"))
  }
  integrate <- function(...) {
    suppressWarnings(add_integration(
      combine_data(ipd(), agd), n_int = 64L, verbose = FALSE,
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean), x3 = distr(qbern, prob = x3_mean),
      ...
    ))
  }
  expect_error(integrate(cor_repair = "regularize"), paste0(
    "and the latent correlation matrix of its study AgD_Study was repaired ",
    "(`cor_repair = \"regularize\"`)."
  ), fixed = TRUE)
  # Without the repair, the estimate at a bound is refused for every method.
  expect_error(integrate(), "at 1 or indistinguishably near it",
               fixed = TRUE)
})

test_that("the benchmarks refuse a joint arm and mlumr() takes the binomial", {
  # compare_populations() and check_identification() read it
  # (test-subgroup-joint-readers.R); mlumr() fits it
  # (test-subgroup-joint-fit.R); check_integration() judges its cells.
  dat <- .jl_data()
  msg <- function(what) {
    sprintf(paste0(
      "Arm AgD_Study (B) is declared `subgroup_method = \"joint\"`. %s() has ",
      "no joint law of two tables; mlumr() fits it. Give `subgroup_method = ",
      "\"primary\"` in set_agd() to read one table here and report the ",
      "others."
    ), what)
  }
  expect_error(naive(dat), msg("naive"), fixed = TRUE)
  expect_error(stc(dat), msg("stc"), fixed = TRUE)
  # check_integration() judges the arm's cells
  # (test-integration-check-joint.R).
  ck <- suppressWarnings(check_integration(
    dat, verbose = FALSE, x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  expect_false(is.null(ck$cells))
  for (lik in c("binomial2", "binomial_moments", "binomial_exact")) {
    expect_error(mlumr(dat, seed = 2026, verbose = FALSE,
                       agd_likelihood = lik),
                 sprintf(paste0(
                   "`agd_likelihood = \"%s\"` is refused for arm AgD_Study ",
                   "(B), declared `subgroup_method = \"joint\"`: the joint ",
                   "law reads binomial rows, the default `agd_likelihood = ",
                   "\"binomial\"`."
                 ), lik), fixed = TRUE)
  }
  # Data are still read: their print names what the law reads.
  expect_output(print(dat), paste0(
    "AgD_Study (B): joint law of tables `x1` (x1 < 0, x1 >= 0) and `x2` ",
    "(x2 == 0, x2 == 1), one cohort; the overall row is redundant"
  ), fixed = TRUE)
})

# Data of the second shape: a joint arm of treatment C in study S3, beside an
# ordinary arm of B in study S4.
.jl_network <- function(method = "joint") {
  c_rows <- data.frame(
    trt = "C", study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  tables <- set_agd(c_rows, "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("x1_mean", "x2_mean"),
                    cov_sds = c("x1_sd", NA), study = "study",
                    subgroup = "sub", subgroup_method = method,
                    subgroup_primary = if (method == "primary") "x1")
  combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)),
               tables)
  )
}

test_that("combine_data() keeps the method, the record and the arm keys", {
  dat <- .jl_network()
  agd <- dat$agd$data
  k <- which(agd$.subgroup_method %in% "joint")
  expect_identical(length(k), 1L)
  expect_identical(c(agd$.n[k], agd$.r[k], agd$.joint_a[k], agd$.joint_rb[k]),
                   c(120, 40, 60, 10))
  # Rows of the other source read as the primary method.
  expect_true(is.na(agd$.subgroup_method[-k]))
  s <- dat$agd$subgroups
  expect_identical(s$.source, rep(2L, 5))
  expect_identical(s$.arm, rep(agd$.arm[k], 5))
  expect_identical(dat$arms$n[dat$arms$arm == agd$.arm[k]], 120)
  expect_identical(dat$arms$n_rows[dat$arms$arm == agd$.arm[k]], 1L)
  expect_identical(sum(dat$studies$n[dat$studies$study == "S3"]), 120)
  # The arm key of a table row of the primary method too.
  prim <- .jl_network("primary")
  expect_identical(prim$agd$subgroups$.arm,
                   rep(unique(prim$agd$data$.arm[prim$agd$data$.study ==
                                                   "S3"]), 5))
  d <- .net_distr()
  cells <- suppressWarnings(.net_integrate(dat, x1 = d$x1,
                                           x2 = d$x2))$joint_cells
  expect_identical(names(cells), as.character(k))
  expect_identical(cells[[1L]]$arm, agd$.arm[k])
  expect_identical(cells[[1L]]$study, "S3")
  expect_true(all(cells[[1L]]$X["11", , "x1"] >= 0))
  expect_true(all(cells[[1L]]$X["01", , "x2"] == 1))
})

test_that("imputation and integration again keep the record and the cells", {
  frame <- function(k) {
    i <- seq_len(40)
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 40),
               x1 = round(sin(1.3 * i) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k) > 0))
  }
  ipd <- suppressWarnings(set_ipd(imputations(frame(1), frame(2)), "trt",
                                  "y", c("x1", "x2")))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, .jl_agd()), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  for (k in 1:2) {
    imp <- dat$imputations[[k]]
    expect_identical(imp$agd$data, .jl_agd()$data)
    expect_identical(imp$agd$subgroups, .jl_agd()$subgroups)
    expect_length(imp$joint_cells, 1L)
  }
  # Each imputation's correlation gives its own cells.
  expect_false(identical(dat$imputations[[1L]]$joint_cells[[1L]]$pi,
                         dat$imputations[[2L]]$joint_cells[[1L]]$pi))
  # Another likelihood is refused before the imputations are read, with no
  # warning about them.
  expect_no_warning(expect_error(
    mlumr(dat, seed = 2026, verbose = FALSE, agd_likelihood = "binomial2"),
    "declared `subgroup_method = \"joint\"`: the joint law reads binomial",
    fixed = TRUE
  ))
  expect_no_warning(expect_error(naive(dat), "naive() has no joint law",
                                 fixed = TRUE))
  # The points drawn again from the stored specification give the cells
  # stored.
  one <- .jl_data()
  again <- .regenerate_integration(one)$data
  expect_identical(again$joint_cells, one$joint_cells)
  expect_identical(again$integration_points, one$integration_points)
})

test_that("a joint arm needs a correlation estimated or supplied", {
  c_rows <- data.frame(
    trt = "C", study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  tables <- set_agd(c_rows, "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("x1_mean", "x2_mean"),
                    cov_sds = c("x1_sd", NA), study = "study",
                    subgroup = "sub", subgroup_method = "joint")
  dat <- combine_data(agd = list(
    tables, .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30))
  ))
  d <- .net_distr()
  # Without patient-level data and without `cor`, independence would be
  # taken by default: refused for the joint law.
  expect_error(.net_integrate(dat, x1 = d$x1, x2 = d$x2), paste0(
    "Arm S3 (C) is declared `subgroup_method = \"joint\"`, and its study S3 ",
    "has no patient-level data to estimate the latent correlation of its ",
    "table covariates from, and no `cor` was given: the covariates would be ",
    "taken as independent by default. The joint law is sensitive to that ",
    "correlation, so it must be estimated or chosen: give it in ",
    "`add_integration(cor = ...)`, an identity matrix to assume ",
    "independence, or give `subgroup_method = \"primary\"`."
  ), fixed = TRUE)
  # An identity given explicitly is a choice, and is recorded as supplied.
  chosen <- suppressWarnings(.net_integrate(dat, x1 = d$x1, x2 = d$x2,
                                            cor = diag(2)))
  cells <- chosen$joint_cells[[1L]]
  expect_identical(cells$cor_source, "supplied")
  expect_identical(cells$rho, 0)
  # A correlation estimated from patient-level data is recorded as such.
  expect_identical(.jl_data()$joint_cells[[1L]]$cor_source, "estimated")
})
