# check_integration() and unnest_integration() on every way an aggregate row
# reaches its points: drawn, given as strata (within a study beside drawn
# rows, as a whole study beside drawn studies, or every row, with or without
# declarations), by_study, rows of a subgroup table, and no patient-level
# source, in both shapes. The invariants: no error, one status per row from
# the documented set, and each row judged only by what applies to how its
# points were built.

# Three strata of whole patients for each of `rows` of an aggregate source
# whose sizes are `n`.
.cp_strata <- function(rows, n) {
  do.call(rbind, lapply(rows, function(r) {
    k <- n[[r]]
    data.frame(row = r, x1 = c(-0.6, 0.1, 0.9) + r / 10, x2 = c(0, 1, 1),
               count = c(round(k / 3), round(k / 3), k - 2 * round(k / 3)))
  }))
}

.cp_distr <- list(x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean))

# Data of the second shape: patient-level studies S1 (A) and S3 (B), and
# aggregate rows of S2 (two of A), S4 (one of B) and S5 (one of C, or with
# `subgroup` a subgroup table of C by x2).
.cp_network <- function(strata = integer(0), declare = TRUE, ipd = TRUE,
                        by_study = NULL, subgroup = FALSE, joint = FALSE,
                        cor = NULL) {
  withr::local_seed(2026)
  ipd_list <- lapply(list(c("A", "S1", 0), c("B", "S3", 0.4)), function(s) {
    n <- 80
    x1 <- stats::rnorm(n, as.numeric(s[3]))
    x2 <- stats::rbinom(n, 1, stats::plogis(0.8 * x1))
    set_ipd(data.frame(trt = s[1], study = s[2],
                       y = stats::rbinom(n, 1, 0.4), x1 = x1, x2 = x2),
            "trt", "y", c("x1", "x2"), study = "study")
  })
  rows <- data.frame(trt = c("A", "A", "B", "C"),
                     study = c("S2", "S2", "S4", "S5"), sub = NA_character_,
                     n = c(60, 90, 90, 100), r = c(20, 30, 30, 40),
                     x1_mean = c(0.2, -0.1, 0.4, 0.1), x1_sd = 0.9,
                     x2_mean = c(0.5, 0.4, 0.6, 0.45))
  if (subgroup) {
    rows <- rbind(rows, data.frame(
      trt = "C", study = "S5", sub = c("x2 == 0", "x2 == 1"), n = c(55, 45),
      r = c(20, 20), x1_mean = NA, x1_sd = NA, x2_mean = NA
    ))
  }
  agd <- set_agd(rows, "trt", study = "study", outcome_n = "n",
                 outcome_r = "r", cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"),
                 subgroup = if (subgroup) "sub")
  if (length(strata)) {
    agd <- suppressWarnings(set_strata(agd, .cp_strata(strata, rows$n)))
  }
  # With `joint`, a joint arm of C in study S6, tables by x1 and by x2.
  joint_arm <- if (joint) {
    set_agd(data.frame(trt = "C", study = "S6",
                       sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
                       n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
                       x1_mean = c(0, NA, NA, NA, NA),
                       x1_sd = c(1, NA, NA, NA, NA),
                       x2_mean = c(0.4, NA, NA, NA, NA)),
            "trt", study = "study", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            cov_types = c("continuous", "binary"), subgroup = "sub",
            subgroup_method = "joint")
  }
  dat <- suppressMessages(combine_data(ipd = if (ipd) ipd_list,
                                       agd = c(list(agd), if (joint) list(joint_arm))))
  args <- list(dat, n_int = 32L, verbose = FALSE)
  if (declare) args <- c(args, .cp_distr)
  if (!is.null(by_study)) args$by_study <- by_study
  if (!is.null(cor)) args$cor <- cor
  suppressWarnings(do.call(add_integration, args))
}

# Two-treatment data: patients of A, two aggregate rows of B.
.cp_two <- function(strata = integer(0), declare = TRUE, joint = FALSE) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(80)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(80, 1, 0.4), x1 = x1,
                            x2 = stats::rbinom(80, 1, stats::plogis(x1))),
                 "trt", "y", c("x1", "x2"))
  rows <- data.frame(trt = "B", n = c(60, 90), r = c(20, 30),
                     x1_mean = c(0.2, -0.1), x1_sd = 0.9, x2_mean = c(0.5, 0.4))
  if (joint) {
    rows <- data.frame(
      trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
      n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
      x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
      x2_mean = c(0.4, NA, NA, NA, NA)
    )
  }
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"),
                 subgroup = if (joint) "sub",
                 subgroup_method = if (joint) "joint" else "primary")
  if (length(strata)) {
    agd <- suppressWarnings(set_strata(agd, .cp_strata(strata, rows$n)))
  }
  args <- list(combine_data(ipd, agd), n_int = 32L, verbose = FALSE)
  if (declare) args <- c(args, .cp_distr)
  suppressWarnings(do.call(add_integration, args))
}

.cp_network_paths <- list(
  drawn = list(),
  strata_within_a_study = list(strata = 1L),
  strata_a_whole_study = list(strata = 3L),
  strata_within_and_across = list(strata = c(1L, 3L)),
  every_row_strata_undeclared = list(strata = 1:4, declare = FALSE),
  every_row_strata_declared = list(strata = 1:4),
  by_study = list(by_study = list(S4 = list(
    x1 = distr(qgamma, shape = 4, rate = 4 / (x1_mean + 1))
  ))),
  subgroup_rows = list(subgroup = TRUE),
  subgroup_rows_and_strata = list(subgroup = TRUE, strata = 1L),
  no_patient_level_source = list(ipd = FALSE),
  no_patient_level_source_and_strata = list(ipd = FALSE, strata = 3L),
  joint_arm = list(joint = TRUE),
  joint_arm_and_strata = list(joint = TRUE, strata = c(1L, 3L)),
  joint_arm_without_patient_level_source = list(joint = TRUE, ipd = FALSE,
                                                cor = diag(2))
)

# Run `expr`, naming the path in any error.
.cp_run <- function(expr, nm) {
  tryCatch(expr, error = function(e) {
    stop(nm, ": ", conditionMessage(e), call. = FALSE)
  })
}

.cp_statuses <- c("close", "review", "unavailable", "given as strata",
                  "not finite")
.cp_drawn_only <- c("resolution", "target_moments", "target_correlation",
                    "resolution_correlation")

test_that("every way a row reaches its points is checked in the second shape", {
  paths <- c(.cp_network_paths, list(
    declared_ordered_group_and_strata_study = list(group = TRUE),
    declared_nominal_group_and_strata_study = list(group = FALSE),
    declared_ordered_group_in_joint_arm = list(joint_group = TRUE),
    declared_nominal_group_in_joint_arm = list(joint_group = FALSE)
  ))
  for (nm in names(paths)) {
    p <- paths[[nm]]
    # A declared categorical group (categorical()) beside a study given
    # wholly as strata (helper-check-categorical.R).
    dat <- if (!is.null(p$group)) {
      .cc_network(p$group)
    } else if (!is.null(p$joint_group)) {
      .cj_group_data(p$joint_group, .cc_cor(p$joint_group), TRUE)
    } else {
      do.call(.cp_network, p)
    }
    agd <- dat$agd$data
    strata <- as.integer(.strata_rows_of(dat))
    sub <- .subgroup_rows(agd)
    ck <- .cp_run(suppressWarnings(check_integration(dat, verbose = FALSE)),
                  nm)
    rows <- ck$rows
    expect_identical(rows$agd_row, seq_len(nrow(agd)), info = nm)
    # A declared group is judged on its level code, not its indicators.
    if (!is.null(p$group) || !is.null(p$joint_group)) {
      expect_identical(unique(ck$marginals$covariate), c("x", "b", "g"),
                       info = nm)
    }
    expect_true(all(rows$status %in% .cp_statuses), info = nm)
    for (v in c(.cp_drawn_only, "declaration")) {
      expect_true(all(rows[[v]] %in% .cp_statuses), info = paste(nm, v))
    }
    expect_true(all(unlist(ck$verdict) %in% c(.cp_statuses, "stable",
                                              "partial")), info = nm)
    is_strata <- rows$agd_row %in% strata
    expect_identical(rows$points == "given as strata", is_strata, info = nm)
    joint <- as.integer(unique(ck$cells$agd_row))
    expect_identical(rows$points == "drawn given a subgroup",
                     rows$agd_row %in% sub & !rows$agd_row %in% joint,
                     info = nm)
    expect_identical(rows$points == "joint cells", rows$agd_row %in% joint,
                     info = nm)
    if (length(joint)) {
      for (v in c("cell_moments", "cell_resolution", "cell_probabilities",
                  "cell_shares")) {
        on <- rows$agd_row %in% joint
        expect_true(all(rows[[v]][on] %in% .cp_statuses), info = paste(nm, v))
        expect_true(all(is.na(rows[[v]][!on])), info = paste(nm, v))
      }
    }
    expect_false(any(rows$status == "not finite"), info = nm)
    # Rows given as strata: nothing drawn is judged, their declarations are.
    for (v in .cp_drawn_only) {
      expect_true(all(rows[[v]][is_strata] == "given as strata"),
                  info = paste(nm, v))
      expect_false(any(rows[[v]][!is_strata] == "given as strata"),
                   info = paste(nm, v))
    }
    expect_false(any(rows$declaration == "given as strata"), info = nm)
    declared_strata <- is_strata & vapply(rows$agd_row, function(r) {
      st <- Filter(function(s) r %in% s$rows, dat$integration_specs$studies)
      length(st) == 1L && !is.null(st[[1L]]$ds)
    }, logical(1))
    expect_true(all(rows$declaration[declared_strata] != "unavailable"),
                info = nm)
    # Drawn rows outside subgroup tables, and the record rows of joint arms,
    # are judged on every count.
    drawn <- rows$points %in% c("drawn", "joint cells")
    for (v in c("resolution", "target_moments", "declaration")) {
      expect_true(all(rows[[v]][drawn] %in% c("close", "review")),
                  info = paste(nm, v))
    }
    # The realized correlation of every row is reported, weighted on strata
    # (a subgroup by x2 holds x2 constant).
    expect_true(all(is.finite(ck$correlations$cor_current[
      !ck$correlations$agd_row %in% sub
    ])), info = nm)
    expect_true(all(is.na(ck$correlations$abs_diff[
      ck$correlations$agd_row %in% strata
    ])), info = nm)
    expect_false(any(ck$correlation_pairs$omitted$agd_row %in% strata),
                 info = nm)
    expect_identical(sort(unique(ck$correlation_pairs$given_as_strata$agd_row)),
                     as.integer(strata), info = nm)
    m_strata <- ck$marginals$agd_row %in% strata
    expect_true(all(is.na(ck$marginals$resolution_error[m_strata])),
                info = nm)
    expect_true(all(is.na(ck$marginals$grid_error[m_strata])), info = nm)
    if (all(is_strata)) {
      expect_identical(unlist(ck$verdict[.cp_drawn_only], use.names = FALSE),
                       rep("given as strata", 4L), info = nm)
    }
    un <- .cp_run(unnest_integration(dat), nm)
    expect_identical(nrow(un), nrow(agd) * dat$n_int, info = nm)
    expect_true(all(c(".study", ".trt") %in% names(un)), info = nm)
  }
})

test_that("every way a row reaches its points is checked in two-treatment data", {
  paths <- list(drawn = list(), one_row_strata = list(strata = 1L),
                joint_arm = list(joint = TRUE),
                every_row_strata_declared = list(strata = 1:2),
                every_row_strata_undeclared = list(strata = 1:2,
                                                   declare = FALSE))
  for (nm in names(paths)) {
    dat <- do.call(.cp_two, paths[[nm]])
    args <- list(dat, verbose = FALSE)
    if (!is.null(dat$integration_specs)) args <- c(args, .cp_distr)
    ck <- .cp_run(suppressWarnings(do.call(check_integration, args)), nm)
    expect_true(is.list(ck$verdict) && length(ck$verdict) > 0L, info = nm)
    expect_false("not finite" %in% unlist(ck$verdict), info = nm)
    expect_identical(!is.null(ck$cells), isTRUE(paths[[nm]]$joint), info = nm)
    un <- .cp_run(unnest_integration(dat), nm)
    expect_identical(nrow(un), nrow(dat$agd$data) * dat$n_int, info = nm)
  }
})

test_that("data whose rows are all strata take no correlation to check at", {
  dat <- .cp_network(strata = 1:4, declare = FALSE)
  expect_error(check_integration(dat, verbose = FALSE,
                                 cor = diag(2)),
               "given as strata, so no points are drawn at any correlation")
  out <- capture.output(check_integration(dat))
  expect_true(any(grepl("every one of 4 aggregate rows is given as strata",
                        out, fixed = TRUE)))
  expect_true(any(grepl("4 given as strata", out, fixed = TRUE)))
})

test_that("a correlation is refused for all-strata data with declarations", {
  msg <- "given as strata, so no points are drawn at any correlation"
  dat <- .cp_network(strata = 1:4, declare = TRUE)
  expect_false(is.null(dat$integration_specs))
  expect_error(check_integration(dat, verbose = FALSE, cor = diag(2)), msg)
  expect_error(check_integration(dat, verbose = FALSE,
                                 cor = list(S2 = diag(2))), msg)
  for (declare in c(TRUE, FALSE)) {
    two <- .cp_two(strata = 1:2, declare = declare)
    args <- list(two, verbose = FALSE, cor = diag(2))
    if (declare) args <- c(args, .cp_distr)
    expect_error(do.call(check_integration, args), msg, info = declare)
  }
  raw <- .cp_two(strata = 1:2, declare = FALSE)
  raw$has_integration <- FALSE
  expect_error(add_integration(raw, n_int = 32L, cor = diag(2),
                               verbose = FALSE), msg)
})
