# Survival data of more than two treatments or studies in mlumr(): the shape
# groups, the knots of each group, the refusals, and the readers, checked
# against the program's generated quantities computed by rstan::gqs() from
# random parameter draws (helper-several-estimands.R). Nothing is sampled.

# The note on transported shapes is tested on its own.
withr::local_options(mlumr.transport_baseline_note = TRUE)

test_that("aux_by = \".trt\" builds the model of \".study\" with one study per treatment", {
  # Two treatments in the two-treatment shape, and three in the second shape.
  for (layout in c("two", "three")) {
    dat <- .sim_survival_several(layout)
    for (d in c("weibull", "mspline")) {
      study <- .surv_several_fit(dat, distribution = d)
      trt <- .surv_several_fit(dat, distribution = d, aux_by = ".trt")
      expect_identical(trt$sent, study$sent, info = paste(layout, d))
    }
  }
})

test_that("each arm takes its intercept's shape group", {
  dat <- .sim_survival_several("replicated")
  group <- function(...) .surv_several_fit(dat, ...)$sent
  # Arms S1 to S6 on treatments A, B, C, A, B, C.
  by_study <- group()
  expect_identical(by_study$n_aux_group, 6L)
  expect_identical(as.vector(by_study$aux_group_of_mu), 1:6)
  by_trt <- group(aux_by = ".trt")
  expect_identical(by_trt$n_aux_group, 3L)
  expect_identical(as.vector(by_trt$aux_group_of_mu), c(1:3, 1:3))
  shared <- group(aux_by = "none")
  expect_identical(shared$n_aux_group, 1L)
  expect_identical(as.vector(shared$aux_group_of_mu), rep(1L, 6))
  # Treatment intercepts: one per treatment, each with its treatment's shape.
  pooled <- group(aux_by = ".trt", intercepts = "treatment")
  expect_identical(as.vector(pooled$aux_group_of_mu), 1:3)
  # Two-treatment data send no shape groups beyond the strata of before.
  classic <- .surv_several_fit(.sim_survival_several("two"))$sent
  expect_identical(classic$n_strata, 2L)
  expect_identical(as.vector(classic$aux_group_of_mu), 1:2)
})

test_that("treatment intercepts refuse a baseline shape per study", {
  dat <- .sim_survival_several("replicated")
  expect_error(
    .surv_several_fit(dat, intercepts = "treatment"),
    paste0("`intercepts = \"treatment\"` pools a treatment's studies into ",
           "one intercept, so its baseline shape cannot differ by study. ",
           "Use `aux_by = \".trt\"` or `\"none\"`."),
    fixed = TRUE
  )
  # With one study per treatment the pooled intercept is one arm.
  expect_no_error(.surv_several_fit(.sim_survival_several("three"),
                                    intercepts = "treatment"))
})

test_that("each shape group has its own knots, with one coefficient count", {
  dat <- .sim_survival_several("replicated")
  # The upper boundary knot of a group is the largest time of its rows,
  # where every I-spline is one; below it the last is less than one.
  boundary_check <- function(sd, label) {
    time <- c(sd$ipd_time, sd$agd_time)
    ib <- rbind(sd$ib_ipd, sd$ib_agd)
    mu <- c(sd$mu_ipd, sd$mu_agd[sd$agd_arm])
    g <- sd$aux_group_of_mu[mu]
    last <- ib[, sd$n_scoef]
    for (k in unique(g)) {
      in_k <- g == k
      top <- max(time[in_k])
      expect_equal(last[in_k & time == top], rep(1, sum(in_k & time == top)),
                   info = label)
      expect_true(all(last[in_k & time < top] < 1), info = label)
    }
    tapply(time, g, max)
  }
  for (aux_by in c(".study", ".trt", "none")) {
    sd <- .surv_several_fit(dat, distribution = "mspline", aux_by = aux_by,
                            n_knots = 3)$sent
    boundary_check(sd, aux_by)
    expect_identical(dim(sd$pred_ibasis_group),
                     c(sd$n_aux_group, length(sd$pred_times), sd$n_scoef))
    # The default RMST horizon is the smallest largest time of the study
    # arms, whatever the shape groups.
    expect_equal(max(sd$rmst_grid_times), .arm_followup_min(dat),
                 info = aux_by)
  }
  # ".trt" pools the times of a treatment's studies.
  sd <- .surv_several_fit(dat, distribution = "pexp", aux_by = ".trt",
                          n_knots = 3)$sent
  expect_identical(sd$n_aux_group, 3L)
  boundary_check(sd, "pexp .trt")
})

test_that("the default RMST horizon is the same under every aux_by and intercepts", {
  het <- list(prior_het = prior_normal(0, 0.5), prior_trt = prior_normal(0, 3))
  # Treatment intercepts pool a treatment's arms, so a shape per study is
  # refused there when a treatment has several studies.
  settings <- list(
    list(intercepts = "study", aux_by = ".study"),
    list(intercepts = "study", aux_by = ".trt"),
    list(intercepts = "study", aux_by = "none"),
    list(intercepts = "treatment", aux_by = ".trt"),
    list(intercepts = "treatment", aux_by = "none"),
    c(list(intercepts = "hierarchical", aux_by = ".trt"), het),
    c(list(intercepts = "hierarchical", aux_by = "none"), het)
  )
  env <- new.env()
  for (layout in c("replicated", "two_arm")) {
    dat <- .sim_survival_several(layout)
    for (s in settings) {
      if (layout == "two_arm" && s$intercepts == "hierarchical") next
      info <- paste(layout, s$intercepts, s$aux_by)
      sent <- do.call(.surv_several_fit, c(list(dat), s))$sent
      expect_equal(max(sent$rmst_grid_times), .arm_followup_min(dat),
                   info = info)
      # The default never passes an arm, under any setting. (Hierarchical
      # intercepts with two studies per treatment warn about their prior.)
      local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                            .package = "mlumr")
      past <- 0L
      withCallingHandlers(
        suppressMessages(do.call(
          .several_fit,
          c(list(dat, model = "spfa", distribution = "weibull"), s)
        )),
        mlumr_rmst_extrapolation = function(w) past <<- past + 1L,
        warning = function(w) invokeRestart("muffleWarning")
      )
      expect_identical(past, 0L, info = info)
    }
  }
  expect_equal(.arm_followup_min(.sim_survival_several("replicated")), 2.519909,
               tolerance = 1e-6)
  expect_equal(.arm_followup_min(.sim_survival_several("two_arm")), 2.820905,
               tolerance = 1e-6)
})

test_that("treatment intercepts warn for a study arm past its follow-up", {
  # S2 (B) ends at 2.52 and S5 (B) at 3.546: a horizon of 3 passes the
  # first arm of B but not its treatment.
  dat <- .sim_survival_several("replicated")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  for (a in c(".trt", "none")) {
    w <- expect_warning(suppressMessages(.several_fit(
      dat, model = "spfa", distribution = "weibull", intercepts = "treatment",
      aux_by = a, rmst_horizon = 3
    )), class = "mlumr_rmst_extrapolation")
    msg <- conditionMessage(w)
    expect_match(msg, "beyond the follow-up of these study arms", fixed = TRUE)
    expect_match(msg, "S2 (B) (2.52): ", fixed = TRUE)
    expect_match(msg, "has rows past the horizon", fixed = TRUE)
    expect_no_match(msg, "S5 (B)", fixed = TRUE)
  }
})

test_that("a horizon past an arm's follow-up names it and its group's reach", {
  dat <- .sim_survival_several("replicated")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  warned <- function(...) {
    tryCatch(suppressMessages(.several_fit(dat, model = "spfa",
                                           rmst_horizon = 5, ...)),
             mlumr_rmst_extrapolation = function(w) conditionMessage(w))
  }
  # S2 (B), S4 (A) and S5 (B) end before 5; another study of A goes past
  # it, and none of B.
  msg <- warned(distribution = "mspline", aux_by = ".trt")
  expect_type(msg, "character")
  expect_match(msg, "S2 (B) (2.52): treatment B has no rows past", fixed = TRUE)
  expect_match(msg, "S4 (A) (3.163): treatment A has rows past", fixed = TRUE)
  expect_match(msg, "past the data and knots of the group", fixed = TRUE)
  expect_no_match(msg, "S1 (A)", fixed = TRUE)
  msg <- warned(distribution = "weibull", aux_by = "none")
  expect_match(msg, "S5 (B) (3.546): the shared baseline has rows past",
               fixed = TRUE)
  expect_match(warned(distribution = "weibull", aux_by = ".study"),
               paste("study S4 has no rows past the horizon, so its",
                     "baseline is extrapolated past the data of the group"),
               fixed = TRUE)
})

test_that("arms of different shape groups may share an event time", {
  # Equal times of two arms on different knots have different basis rows;
  # only within an arm must equal times give one row.
  dat <- .sim_survival_several("three")
  sd <- .surv_several_fit(dat, distribution = "mspline")$sent
  i2 <- which(sd$agd_arm == 1L)[[1L]]
  t2 <- sd$agd_time[[i2]]
  tied <- .sim_survival_several("three")
  pseudo <- tied$agd$pseudo_ipd
  first_c <- which(pseudo$.arm == max(pseudo$.arm))[[1L]]
  tied$agd$pseudo_ipd$.time[[first_c]] <- t2
  expect_no_error(.surv_several_fit(tied, distribution = "mspline"))
})

test_that("an aggregate arm without patients is refused by the centering", {
  expect_error(
    mlumr:::.require_arm_patients(c(3, 0)),
    "AgD arm\\(s\\) 2 have no reconstructed pseudo-individuals"
  )
})

test_that("relaxed survival fits name the slopes seen only through curves", {
  dat <- .sim_survival_several("three")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_warning(
    suppressMessages(.several_fit(dat, model = "relaxed", relax = "x1",
                                  distribution = "weibull")),
    "Beyond its location a curve informs the slopes only through the spread"
  )
})

test_that("a large set of generated quantities is announced before sampling", {
  dat <- .sim_survival_several("three")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  times <- seq(0.05, 3, length.out = 400)
  expect_message(
    suppressWarnings(mlumr(dat, model = "spfa", distribution = "weibull",
                           pred_times = times,
                           chains = 4, iter = 30000, warmup = 1000,
                           seed = 2026, refresh = 0, verbose = FALSE)),
    "will hold about [0-9]+ MB.*Fewer `pred_times`"
  )
  # The size is of the stored doubles, and the default grid stays quiet.
  sd <- env$stan_data
  n_values <- 9 * (3 * 400 + 1) + sd$n_ipd + sd$n_agd
  expect_equal(suppressMessages(
    mlumr:::.message_survival_storage(sd, 4, 30000, 1000)
  ), 8 * 4 * 29000 * n_values)
  expect_silent(mlumr:::.message_survival_storage(sd, 1, 2000, 1000))
})

test_that("the transported shape note names the setting in use", {
  withr::local_options(mlumr.transport_baseline_note = NULL)
  fit <- .estimand_draws(.surv_several_fit(.sim_survival_several("three"),
                                           aux_by = ".trt"), 4L)
  expect_message(predict(fit, population = "S1"),
                 paste0("Note: this fit gives each treatment its own ",
                        "baseline shape (`aux_by = \".trt\"`). With one arm ",
                        "per study that shape is aliased with the treatment ",
                        "and the study, so predicting a treatment in another ",
                        "population carries its own shape with it."),
                 fixed = TRUE)
  # One shape for every arm: nothing is transported.
  withr::local_options(mlumr.transport_baseline_note = NULL)
  shared <- .estimand_draws(.surv_several_fit(.sim_survival_several("three"),
                                              aux_by = "none"), 4L)
  msgs <- capture_messages(predict(shared, population = "S1"))
  expect_false(any(grepl("baseline shape", msgs, fixed = TRUE)))
})

test_that("network fits have no duplicate conditional contrast per population", {
  fit <- .estimand_draws(.surv_several_fit(.sim_survival_several("three")), 2L)
  expect_identical(fit$sent$n_effect, 0L)
  expect_false(any(grepl("^(delta|delta_conditional|loghr)\\[",
                         names(fit$draws))))
})

# The R mirror of the readers against the program, draw by draw.
.mirror_cases <- list(
  list(layout = "three", d = "weibull", args = list()),
  list(layout = "three", d = "mspline", args = list(aux_by = ".trt")),
  list(layout = "two_arm", d = "lognormal", args = list()),
  list(layout = "two_arm", d = "pexp", args = list(aux_by = "none")),
  list(layout = "replicated", d = "gompertz",
       args = list(intercepts = "treatment", aux_by = ".trt")),
  list(layout = "replicated", d = "gengamma",
       args = list(model = "relaxed", relax = "x1"))
)

test_that("the R mirror equals the program in every intercept and population", {
  for (cs in .mirror_cases) {
    dat <- .sim_survival_several(cs$layout)
    fit <- .estimand_draws(do.call(.surv_several_fit,
                                   c(list(dat, distribution = cs$d), cs$args)),
                           8L)
    units <- mlumr:::.network_units(fit)
    for (pop in seq_len(fit$stan_data$n_pop)) {
      rows <- mlumr:::.target_rows(fit, pop)
      for (j in seq_len(nrow(units))) {
        r <- mlumr:::.surv_rows_estimands(
          fit, mlumr:::.unit_intercept(fit, units[j, ]),
          mlumr:::.group_slopes(fit, units$group[j]),
          mlumr:::.surv_unit_group(fit, units[j, ]), rows
        )
        p <- mlumr:::.surv_program_estimands(fit, units$mu[j], pop)
        info <- sprintf("%s %s unit %d pop %d", cs$layout, cs$d, j, pop)
        expect_equal(exp(r$log_s), p$s, tolerance = 1e-10, info = info,
                     ignore_attr = TRUE)
        expect_equal(r$log_h, p$log_h, tolerance = 1e-8, info = info,
                     ignore_attr = TRUE)
        expect_equal(r$rmst, p$rmst, tolerance = 1e-10, info = info)
      }
    }
  }
})

test_that("a patient-level study's own rows as newdata give its population", {
  dat <- .sim_survival_several("two_arm")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  rows <- dat$ipd$data[dat$ipd$data$.study == "S2", c("x1", "x2")]
  as_new <- predict(fit, newdata = rows, summary = FALSE, type = "rmst")
  in_pop <- predict(fit, population = "S2", summary = FALSE, type = "rmst")
  expect_identical(as_new$study, in_pop$study)
  expect_equal(as_new$value, in_pop$value, tolerance = 1e-10)
  expect_false(anyNA(as_new$value))
})

test_that("a population of two arms is the patient-weighted mixture of its arms", {
  # S3 holds arms of B (40 patients) and C (20).
  dat <- .sim_survival_several("two_arm")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  sd <- fit$stan_data
  pop <- match("S3", fit$layout$populations$label)
  rows <- which(fit$layout$pop_agd == pop)
  expect_equal(as.vector(sd$agd_row_weight[rows]), c(40, 20))
  units <- mlumr:::.network_units(fit)
  for (j in seq_len(nrow(units))) {
    a <- mlumr:::.unit_intercept(fit, units[j, ])
    beta <- mlumr:::.group_slopes(fit, units$group[j])
    g <- mlumr:::.surv_unit_group(fit, units[j, ])
    s_arm <- lapply(rows, function(k) {
      x <- matrix(sd$X_int[k, , ], ncol = sd$n_cov)
      exp(mlumr:::.surv_rows_estimands(
        fit, a, beta, g, list(x = x, w = rep(1 / nrow(x), nrow(x)))
      )$log_s)
    })
    mixture <- (40 * s_arm[[1]] + 20 * s_arm[[2]]) / 60
    p <- mlumr:::.surv_program_estimands(fit, units$mu[j], pop)
    expect_equal(p$s, mixture, tolerance = 1e-10, ignore_attr = TRUE)
  }
})

test_that("predict() reads the program's curves and labels study arms", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  out <- predict(fit, population = "S2", times = fit$stan_data$pred_times[3],
                 type = "hazard")
  expect_identical(out$study, c("S1", "S2", "S3"))
  expect_identical(out$treatment, c("A", "B", "C"))
  expect_equal(out$mean, colMeans(fit$draws[sprintf("haz_pop[%d,2,3]", 1:3)]),
               ignore_attr = TRUE)
  rmst <- predict(fit, population = ".all", type = "rmst")
  expect_identical(nrow(rmst), 9L)
  expect_equal(rmst$mean[rmst$study == "S3" & rmst$population == "S1"],
               mean(fit$draws[["rmst_pop[3,1]"]]))
  expect_error(predict(fit, population = "S1", type = "loghr"),
               "use marginal_effects()", fixed = TRUE)
  # The curves of a profile are those of the profile as newdata.
  prof <- data.frame(x1 = c(0, 1), x2 = c(1, 0))
  cp <- conditional_predict(fit, newdata = prof, type = "cumhaz")
  one <- predict(fit, newdata = prof[2, ], type = "cumhaz")
  expect_equal(cp$mean[cp$profile == 2], one$mean)
})

test_that("the scalar effect follows the shape groups and the family", {
  w_lme <- function(eta, w) mlumr:::.log_wmean_exp_rows(eta, w)
  scalar <- function(fit, at = NULL) {
    me <- marginal_effects(fit, population = "S2", summary = FALSE,
                           effect = mlumr:::.surv_scalar_effect_name(
                             mlumr:::.network_surv_label(fit)
                           ), at_time = at)
    log(me[[1L]])
  }
  dat <- .sim_survival_several("three")
  # One shape: the marginal hazard ratio at the start of follow-up.
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = "none"), 6L)
  rows <- mlumr:::.target_rows(fit, 2L)
  eta <- function(j) {
    fit$draws[[sprintf("mu[%d]", j)]] +
      as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")]) %*% t(rows$x)
  }
  expect_equal(scalar(fit), w_lme(eta(1), rows$w) - w_lme(eta(2), rows$w))
  expect_equal(scalar(fit, 0), scalar(fit))
  # A positive time is read at that time for arms of one shape too: the
  # ratio of the marginal hazards there.
  t1 <- fit$stan_data$pred_times[1]
  expect_equal(scalar(fit, t1),
               log(fit$draws[["haz_pop[1,2,1]"]] /
                     fit$draws[["haz_pop[2,2,1]"]]))
  # Shapes per study: the ratio of the marginal hazards at a time, which
  # has no default.
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  expect_error(scalar(fit), "has no default time")
  expect_equal(scalar(fit, t1),
               log(fit$draws[["haz_pop[1,2,1]"]] /
                     fit$draws[["haz_pop[2,2,1]"]]))
  t5 <- fit$stan_data$pred_times[5]
  expect_equal(scalar(fit, t5),
               log(fit$draws[["haz_pop[1,2,5]"]] /
                     fit$draws[["haz_pop[2,2,5]"]]))
  # AFT: the mean location contrast.
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "lognormal",
                                           aux_by = "none"), 6L)
  eta <- function(j) {
    fit$draws[[sprintf("mu[%d]", j)]] +
      as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")]) %*% t(rows$x)
  }
  expect_equal(scalar(fit), as.vector((eta(1) - eta(2)) %*% rows$w))
  expect_error(marginal_effects(fit, population = "S2", at_time = 1),
               "applies only to the marginal hazard ratio")
})

test_that("pooled contrasts are the pair-weighted average of the arm contrasts", {
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = "none"), 6L)
  me <- marginal_effects(fit, population = c("S1", "S2"), pool = "treatment",
                         weights = "n")
  w <- attr(me, "weights")
  rmst <- predict(fit, population = "S2", type = "rmst", summary = FALSE)
  arm <- function(study) rmst$value[rmst$study == study]
  wt <- function(study) w$weight[w$study == study]
  pairs <- expand.grid(a = c("S1", "S4"), b = c("S2", "S5"),
                       stringsAsFactors = FALSE)
  manual <- Reduce(`+`, Map(function(a, b) {
    wt(a) * wt(b) * (arm(a) - arm(b))
  }, pairs$a, pairs$b))
  row <- me$effect == "RMSTD" & me$treatment_a == "A" &
    me$treatment_b == "B" & me$population == "S2"
  expect_equal(me$mean[row], mean(manual))
  # Each scalar row carries its time and each RMST row the horizon, in both
  # targets.
  expect_true(all(me$at_time[me$effect == "HR"] == 0))
  expect_true(all(is.na(me$at_time[me$effect != "HR"])))
  expect_true(all(is.na(me$horizon[me$effect == "HR"])))
  expect_true(all(me$horizon[me$effect != "HR"] ==
                    max(fit$stan_data$rmst_grid_times)))
})

test_that("conditional contrasts are those of each profile as newdata", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  prof <- data.frame(x1 = c(0, 1), x2 = c(1, 0))
  draws <- conditional_effects(fit, newdata = prof, summary = FALSE)
  one <- marginal_effects(fit, newdata = prof[2, ], summary = FALSE)
  # A profile has no cumulative hazard ratio; every other contrast matches.
  one <- one[!startsWith(names(one), "chr[")]
  expect_identical(ncol(draws), 2L * ncol(one))
  expect_equal(draws[[sub(", Target]", ", 2]", names(one)[4], fixed = TRUE)]],
               one[[4]])
  ce <- conditional_effects(fit, newdata = prof, effect = "rmstd")
  expect_identical(ce$profile, rep(1:2, each = 3))
})

test_that("ranks follow the RMST and the log survival of each treatment", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  r <- posterior_ranks(fit, lower_better = FALSE, population = "S2",
                       type = "rmst", summary = FALSE)
  rmst <- predict(fit, population = "S2", type = "rmst", summary = FALSE)
  m <- matrix(rmst$value, ncol = 3)
  expect_equal(unname(as.matrix(r[1:3])),
               t(apply(-m, 1, rank, ties.method = "min")), ignore_attr = TRUE)
  t3 <- fit$stan_data$pred_times[3]
  r <- posterior_ranks(fit, lower_better = TRUE, population = "S2",
                       times = t3, summary = FALSE)
  s <- sapply(1:3, function(j) fit$draws[[sprintf("cumhaz_pop[%d,2,3]", j)]])
  expect_equal(unname(as.matrix(r[1:3])),
               t(apply(-s, 1, rank, ties.method = "min")), ignore_attr = TRUE)
  expect_error(posterior_ranks(fit, lower_better = FALSE, population = "S2",
                               effect = "rmstd", type = "rmst"),
               "`effect` sets the scale")
})

test_that("hierarchical intercepts give typical and new studies their group's shape", {
  dat <- .sim_survival_several("replicated")
  het <- list(intercepts = "hierarchical", prior_het = prior_normal(0, 0.5),
              prior_trt = prior_normal(0, 3))
  fit <- .estimand_draws(do.call(.surv_several_fit, c(
    list(dat, distribution = "weibull", aux_by = ".trt"), het
  )), 6L)
  out <- predict(fit, population = "S2", type = "rmst", summary = FALSE)
  # A typical study of B: intercept mu_0 + d_B, shape group B.
  rows <- mlumr:::.target_rows(fit, 2L)
  a <- fit$draws[["mu_0[1]"]] + fit$draws[["d_trt[1]"]]
  beta <- as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")])
  ref <- mlumr:::.surv_rows_estimands(fit, a, beta, 2L, rows)$rmst
  expect_equal(out$value[out$treatment == "B"], ref)
  # The mean over the between-study distribution has the group's shape too.
  mean <- predict(fit, population = "S2", study_effect = "mean",
                  type = "rmst", summary = FALSE)
  expect_equal(mean$value[mean$treatment == "B"],
               mlumr:::.surv_rows_estimands(fit, a, beta, 2L, rows,
                                            fit$draws[["tau[1]"]])$rmst)
  new <- predict(fit, population = "S2", study_effect = "new", seed = 1)
  expect_identical(new, predict(fit, population = "S2", study_effect = "new",
                                seed = 1))
  # A shape per study leaves a typical study without one.
  by_study <- .estimand_draws(do.call(.surv_several_fit, c(
    list(dat, distribution = "weibull"), het
  )), 4L)
  for (se in c("typical", "mean", "new", "new_shared")) {
    expect_error(predict(by_study, population = "S2", study_effect = se),
                 "a typical or new study of it has none")
  }
  expect_no_error(predict(by_study, population = "S2",
                          study_effect = "observed"))
})

test_that("a default call reads a hierarchical fit with a shape per study", {
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(
    dat, distribution = "weibull", intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5), prior_trt = prior_normal(0, 3)
  ), 4L)
  said <- "using study_effect = \"observed\", each study arm as fitted"
  # Every reader falls back to the studies as fitted, says so once, and
  # gives what the explicit "observed" gives.
  same <- function(call) {
    observed <- call
    observed$study_effect <- "observed"
    # The coarse RMST grid of random draws warns; that is not tested here.
    expect_message(out <- suppressWarnings(eval(call)), said, fixed = TRUE)
    expect_identical(out, suppressWarnings(suppressMessages(eval(observed))))
    out
  }
  out <- same(quote(predict(fit, population = "S2", type = "rmst")))
  expect_true(all(out$study_effect == "observed"))
  expect_identical(nrow(out), 6L)
  expect_s3_class(plot(out), "ggplot")
  out <- same(quote(marginal_effects(fit, population = "S2",
                                     effect = "rmstd")))
  expect_true(all(out$study_effect == "observed"))
  expect_s3_class(plot(out), "ggplot")
  profile <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
  messages <- character(0)
  out <- withCallingHandlers(
    conditional_predict(fit, newdata = profile),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_identical(sum(grepl(said, messages, fixed = TRUE)), 1L)
  expect_true(all(out$study_effect == "observed"))
  expect_identical(out, suppressMessages(
    conditional_predict(fit, newdata = profile, study_effect = "observed")
  ))
  out <- same(quote(conditional_effects(fit, newdata = profile,
                                        effect = "rmstd")))
  expect_true(all(out$study_effect == "observed"))
  out <- same(quote(posterior_ranks(fit, population = "S2", type = "rmst",
                                    lower_better = FALSE, weights = "n")))
  expect_true(all(out$study_effect == "observed"))
  expect_s3_class(plot(out), "ggplot")
  out <- same(quote(posterior_rank_probs(fit, population = "S2",
                                         type = "rmst", lower_better = FALSE,
                                         weights = "n")))
  expect_s3_class(plot(out), "ggplot")
  # A call refused for its target says nothing of the study effect first.
  for (call in list(quote(predict(fit, type = "rmst")),
                    quote(marginal_effects(fit, effect = "rmstd")),
                    quote(posterior_ranks(fit, type = "rmst",
                                          lower_better = FALSE,
                                          weights = "n")))) {
    expect_no_message(expect_error(eval(call), "population", fixed = TRUE))
  }
  # With a shape per treatment the typical study stays the default.
  by_trt <- .estimand_draws(.surv_several_fit(
    dat, distribution = "weibull", aux_by = ".trt",
    intercepts = "hierarchical", prior_het = prior_normal(0, 0.5),
    prior_trt = prior_normal(0, 3)
  ), 4L)
  expect_no_message(out <- suppressWarnings(
    predict(by_trt, population = "S2", type = "rmst")
  ))
  expect_true(all(out$study_effect == "typical"))
})

test_that("an exponential fit with a group per study keeps typical and new studies", {
  # The exponential has no shape, so aux_by = ".study" leaves one baseline.
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(
    dat, distribution = "exponential", intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5), prior_trt = prior_normal(0, 3)
  ), 4L)
  sd <- fit$stan_data
  expect_true(any(tapply(sd$aux_group_of_mu, sd$trt_of_mu,
                         function(g) length(unique(g)) > 1L)))
  expect_no_message(out <- suppressWarnings(
    predict(fit, population = "S2", type = "rmst", summary = FALSE)
  ))
  expect_true(all(out$study_effect == "typical"))
  rows <- mlumr:::.target_rows(fit, 2L)
  a <- fit$draws[["mu_0[1]"]] + fit$draws[["d_trt[1]"]]
  beta <- as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")])
  ref <- mlumr:::.surv_rows_estimands(fit, a, beta, 2L, rows)$rmst
  expect_equal(out$value[out$treatment == "B"], ref)
  for (se in c("new", "new_shared")) {
    expect_no_error(suppressWarnings(
      predict(fit, population = "S2", study_effect = se, seed = 1)
    ))
  }
  expect_no_message(suppressWarnings(
    marginal_effects(fit, population = "S2", effect = "rmstd")
  ))
  expect_no_error(suppressWarnings(
    marginal_effects(fit, population = "S2", effect = "rmstd",
                     study_effect = "typical")
  ))
})

test_that("the fit's readers refuse what survival does not have, by name", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  # check_identification() reads survival data and fits
  # (test-survival-identification.R).
  ident <- check_identification(fit, verbose = FALSE)
  expect_identical(ident$family, "survival")
  expect_identical(ident$parameters,
                   check_identification(dat, model = "spfa",
                                        verbose = FALSE)$parameters)
  expect_error(predict(fit, newdata = data.frame(x1 = 0, x2 = 1),
                       baseline = distr(qnorm, mean = 0.5, sd = 0.1),
                       baseline_trt = "A"),
               "not available for survival fits")
  printed <- paste(capture.output(print(fit)), collapse = "\n")
  expect_match(printed, "Baseline shapes: one per study (aux_by = \".study\")",
               fixed = TRUE)
  expect_match(printed, "rmst_pop[a,p] its RMST", fixed = TRUE)
})

test_that("imputed patient-level data are fitted once per imputation", {
  withr::local_seed(2026)
  arm <- function(n, trt, study, shift) {
    data.frame(trt = trt, study = study, time = stats::rexp(n, 0.3),
               status = stats::rbinom(n, 1, 0.7), x1 = stats::rnorm(n, shift),
               x2 = stats::rbinom(n, 1, 0.4))
  }
  d1 <- arm(60, "A", "S1", 0)
  d2 <- d1
  d2$x1 <- d1$x1 + stats::rnorm(60, 0, 0.3)
  ipd <- set_ipd(imputations(d1, d2), "trt", covariates = c("x1", "x2"),
                 family = "survival", time = "time", status = "status",
                 study = "study")
  agd <- lapply(list(arm(50, "B", "S2", 0.3), arm(40, "C", "S3", -0.3)),
                function(a) {
                  a$x1_mean <- mean(a$x1)
                  a$x1_sd <- stats::sd(a$x1)
                  a$x2_mean <- mean(a$x2)
                  set_agd_surv(a, "trt", time = "time", status = "status",
                               cov_means = c("x1_mean", "x2_mean"),
                               cov_sds = c("x1_sd", NA),
                               cov_types = c("continuous", "binary"),
                               study = "study")
                })
  dat <- suppressWarnings(add_integration(
    suppressMessages(combine_data(ipd, agd)), n_int = 16, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  env <- new.env()
  sent <- list()
  backend <- .several_backend(env)
  local_mocked_bindings(.mlumr_fit_backend = function(...) {
    out <- backend(...)
    sent[[length(sent) + 1L]] <<- env$stan_data
    out
  }, .package = "mlumr")
  fit <- suppressWarnings(suppressMessages(
    mlumr(dat, model = "spfa", distribution = "weibull")
  ))
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_length(sent, 2L)
  # Each imputation's patients, one shape map.
  expect_false(identical(sent[[1L]]$X_ipd, sent[[2L]]$X_ipd))
  expect_identical(sent[[1L]]$aux_group_of_mu, sent[[2L]]$aux_group_of_mu)
  expect_identical(sent[[1L]]$agd_row_weight, sent[[2L]]$agd_row_weight)
  # The pooled readers stack each imputation's draws.
  fit$fits <- lapply(fit$fits, .estimand_draws, 6L)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  pooled <- suppressWarnings(predict(fit, population = "S2", type = "rmst",
                                     summary = FALSE))
  each <- lapply(fit$fits, function(f) {
    suppressWarnings(predict(f, population = "S2", type = "rmst",
                             summary = FALSE))
  })
  expect_identical(attr(pooled, "imputation"), rep(1:2, each = 18L))
  expect_equal(pooled$value, c(each[[1L]]$value, each[[2L]]$value))
  me <- suppressWarnings(marginal_effects(fit, population = "S2",
                                          effect = "rmstd"))
  expect_identical(nrow(me), 3L)
  expect_true(all(c("between_var", "between_share") %in% names(me)))
})

test_that("a zero survival in every row standardizes to zero", {
  # Draws by rows by times: in draw 2 every row's survival is zero at both
  # times, in draw 1 only the second row's at the second time.
  logs <- list(
    log_s = array(c(-1, -Inf, -2, -Inf, -3, -Inf, -Inf, -Inf), c(2, 2, 2)),
    log_h = array(log(1:8), c(2, 2, 2))
  )
  eta <- matrix(c(0, 1, 2, 0), 2)
  out <- .surv_standardize_logs(logs, eta, c(0.5, 0.5), TRUE)
  expect_identical(out$log_s[2, ], c(-Inf, -Inf))
  expect_equal(out$log_s[1, ], c(log(0.5 * exp(-1) + 0.5 * exp(-2)),
                                 log(0.5 * exp(-3))))
  # The hazard where every survival is zero is that of the row that
  # survives longest, the lower linear predictor under proportional hazards.
  expect_equal(out$log_h[2, ], log(c(4, 8)))
  # Survival alone takes the same path.
  alone <- .surv_standardize_logs(logs["log_s"], eta, c(0.5, 0.5), TRUE)
  expect_identical(alone$log_s, out$log_s)
})

test_that("a draw whose survival underflows reads as zero survival", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 4L)
  # An intercept so large that every hazard of its first draw overflows.
  fit$draws[["mu[1]"]][1] <- 1000
  nd <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
  s <- predict(fit, newdata = nd, type = "survival", summary = FALSE)
  # Every time after the first, where every survival is one.
  times <- grep("^t_", names(s))[-1L]
  expect_true(all(unlist(s[1L, times]) == 0))
  h <- predict(fit, newdata = nd, type = "cumhaz", summary = FALSE)
  expect_true(all(unlist(h[1L, times]) == Inf))
  r <- suppressWarnings(predict(fit, newdata = nd, type = "rmst",
                                summary = FALSE))
  expect_true(all(is.finite(r$value)))
  expect_lt(r$value[[1L]], r$value[[2L]])
})

test_that("conditional_effects() keeps its class, attributes and plot", {
  nd <- data.frame(x1 = c(-1, 0.4), x2 = c(0.3, -0.5))
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(dat), 4L)
  ce <- suppressMessages(conditional_effects(fit, newdata = nd))
  expect_s3_class(ce, "mlumr_conditional_effects")
  expect_identical(attr(ce, "family"), "survival")
  expect_equal(attr(ce, "rmst_horizon"), max(fit$stan_data$rmst_grid_times))
  expect_s3_class(plot(ce), "ggplot")
  pooled <- suppressMessages(conditional_effects(
    fit, newdata = nd, pool = "treatment", weights = "n"
  ))
  expect_s3_class(pooled, "mlumr_conditional_effects")
  expect_identical(attr(pooled, "weights")$weight,
                   attr(marginal_effects(fit, population = "S1",
                                         pool = "treatment", weights = "n"),
                        "weights")$weight)
  # conditional_predict() is a plain table, as for the other families.
  cp <- suppressMessages(conditional_predict(fit, newdata = nd))
  expect_identical(class(cp), "data.frame")
})

test_that("an arm of zero weight takes no part in pooled ranks and contrasts", {
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull",
                                           aux_by = "none"), 6L)
  units <- mlumr:::.network_units(fit)
  j <- units$mu[units$treatment == "A" & units$study == "S4"]
  t3 <- fit$stan_data$pred_times[3]
  # In the first draw arm S4 of A has no survival left at any time.
  tail <- fit
  for (col in grep(sprintf("^surv_pop\\[%d,", j), names(tail$draws))) {
    tail$draws[[col]][1] <- 0
  }
  for (col in grep(sprintf("^cumhaz_pop\\[%d,", j), names(tail$draws))) {
    tail$draws[[col]][1] <- Inf
  }
  for (col in grep(sprintf("^rmst_pop\\[%d,", j), names(tail$draws))) {
    tail$draws[[col]][1] <- 0
  }
  w <- data.frame(treatment = c("A", "A", "B", "B", "C", "C"),
                  study = c("S1", "S4", "S2", "S5", "S3", "S6"),
                  weight = c(1, 0, 0.5, 0.5, 0.5, 0.5))
  rank_of <- function(f) {
    posterior_ranks(f, lower_better = TRUE, population = "S2", times = t3,
                    weights = w, summary = FALSE)
  }
  r <- rank_of(tail)
  expect_false(anyNA(r[1:3]))
  expect_identical(r, rank_of(fit))
  me <- function(f) {
    marginal_effects(f, population = "S2", pool = "treatment", weights = w,
                     effect = "rmstr", summary = FALSE)
  }
  expect_false(anyNA(me(tail)))
  expect_equal(me(tail), me(fit))
})

test_that("times and at_time past the fitted times warn once per call", {
  dat <- .sim_survival_several("three")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  pt <- fit$stan_data$pred_times
  last <- max(pt)
  # predict(): the value at the last fitted time, with one warning.
  w <- testthat::capture_warnings(
    out <- predict(fit, population = "S2", times = c(last * 2, last * 3))
  )
  expect_length(w, 1L)
  expect_match(w, "lie after the last fitted prediction time", fixed = TRUE)
  expect_true(all(out$time == last))
  # The marginal hazard ratio between shapes, read at the last fitted time.
  w <- testthat::capture_warnings(
    me <- marginal_effects(fit, population = "S2", effect = "hr",
                           at_time = last * 2)
  )
  expect_length(w, 1L)
  expect_match(w, "lies after the last fitted prediction time", fixed = TRUE)
  expect_true(all(me$at_time == last))
  # The ranks on survival at one time.
  w <- testthat::capture_warnings(
    posterior_ranks(fit, lower_better = FALSE, population = c("S1", "S2"),
                    times = last * 2)
  )
  expect_length(w, 1L)
})

test_that("no pooled hazard ratio mixes evaluation times", {
  # Layout "two_arm" with a shape per study: B of S3 and C of S3 share a
  # shape, B of S2 and C of S3 do not. B pooled against C used to average a
  # pair read at t -> 0 with a pair read at the first prediction time, also
  # when a time was given, with an `at_time` of NA.
  dat <- .sim_survival_several("two_arm")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  pt <- fit$stan_data$pred_times
  # No time: every pooled hazard ratio has a pair across shapes, so none is
  # given, and asked for by name it is refused, naming the contrasts.
  expect_message(
    all <- marginal_effects(fit, population = "S1", pool = "treatment",
                            weights = "n"),
    "The hazard ratio is left out for A vs B in S1", fixed = TRUE
  )
  expect_false("HR" %in% all$effect)
  expect_identical(unique(all$effect), c("RMSTD", "RMSTR", "CHR"))
  expect_error(marginal_effects(fit, population = "S1", effect = "hr",
                                pool = "treatment", weights = "n"),
               "B vs C in S1")
  # At two times: every pair at each time, one row per time and contrast.
  me <- marginal_effects(fit, population = "S1", effect = "hr",
                         at_time = pt[c(1L, 5L)], pool = "treatment",
                         weights = "n", summary = FALSE)
  expect_identical(unname(attr(me, "weights")$weight),
                   unname(attr(all, "weights")$weight))
  m <- marginal_effects(fit, population = "S1", effect = "hr",
                        at_time = pt[c(1L, 5L)], pool = "treatment",
                        weights = "n")
  expect_identical(nrow(m), 6L)
  expect_equal(m$at_time, rep(pt[c(1L, 5L)], each = 3L))
  expect_false(anyNA(m$at_time))
  # The pooled value is the weighted average of the pairs' log hazard
  # ratios at that one time, the same-shape pair included.
  arms <- marginal_effects(fit, population = "S1", effect = "hr",
                           at_time = pt[5L], summary = FALSE)
  w <- attr(all, "weights")
  wt <- function(study, trt) w$weight[w$study == study & w$treatment == trt]
  pooled_bc <- wt("S2", "B") * log(arms[["hr[S2 (B) vs S3 (C), S1]"]]) +
    wt("S3", "B") * log(arms[["hr[S3 (B) vs S3 (C), S1]"]])
  bc <- me[[grep("^hr\\[B vs C, S1\\] at t = ", names(me))[2L]]]
  expect_equal(log(bc), pooled_bc)
})
