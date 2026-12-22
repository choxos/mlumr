# make_knots() and geom_km() on survival data of more than two treatments or
# studies. They refused such data.

withr::local_options(mlumr.transport_baseline_note = TRUE)

.same_stan_data <- function(a, b, info) {
  expect_setequal(names(b), names(a))
  for (n in names(a)) expect_identical(b[[n]], a[[n]], info = paste(info, n))
}

test_that("make_knots() gives the knots mlumr() places, for each grouping", {
  for (layout in c("three", "replicated")) {
    dat <- .sim_survival_several(layout)
    for (d in c("mspline", "pexp")) {
      for (a in c(".study", ".trt", "none")) {
        info <- paste(layout, d, a)
        own <- .surv_several_fit(dat, distribution = d, aux_by = a,
                                 n_knots = 4)
        kn <- make_knots(dat, n_knots = 4, aux_by = a, distribution = d)
        given <- .surv_several_fit(dat, distribution = d, aux_by = a,
                                   knots = kn)
        .same_stan_data(own$sent, given$sent, info)
        if (a == "none") {
          expect_named(kn, c("internal", "boundary", "n_knots"))
        } else {
          labels <- if (a == ".trt") dat$treatments$treatment else
            dat$studies$study
          expect_named(kn, labels)
        }
      }
    }
  }
  # Under shape regression mlumr() places one set of knots for every group,
  # and make_knots() returns that set.
  for (layout in c("three", "replicated")) {
    dat <- .sim_survival_several(layout)
    for (d in c("mspline", "pexp")) {
      for (a in c(".study", ".trt", "none")) {
        info <- paste(layout, d, a, "aux_regression")
        own <- .surv_several_fit(dat, distribution = d, aux_by = a,
                                 n_knots = 4, aux_regression = ~ x1)
        kn <- make_knots(dat, n_knots = 4, aux_by = a, distribution = d,
                         aux_regression = ~ x1)
        expect_named(kn, c("internal", "boundary", "n_knots"))
        given <- .surv_several_fit(dat, distribution = d, aux_by = a,
                                   knots = kn, aux_regression = ~ x1)
        .same_stan_data(own$sent, given$sent, info)
      }
    }
  }
  dat <- .sim_survival_several("three")
  expect_error(make_knots(dat, aux_regression = ~ .study),
               "cannot hold `.study`")
  # NULL is the grouping mlumr() resolves, a baseline per study.
  expect_identical(make_knots(dat, n_knots = 4),
                   make_knots(dat, n_knots = 4, aux_by = ".study"))
})

# make_knots() and mlumr() on the same data and arguments: both refuse with
# the same message, or both accept and the knots of make_knots() give
# mlumr() the Stan data it builds on its own.
# Hierarchical intercepts take a prior with no default, which places no
# knots; the fit is given one.
.agree_with_mlumr <- function(dat, info, n_knots = 4, ...) {
  fit_args <- if (identical(list(...)$intercepts, "hierarchical")) {
    list(prior_het = prior_normal(0, 0.5))
  }
  own <- tryCatch(do.call(.surv_several_fit,
                          c(list(dat, n_knots = n_knots, ...), fit_args)),
                  error = function(e) e)
  kn <- tryCatch(make_knots(dat, n_knots = n_knots, ...),
                 error = function(e) e)
  if (inherits(own, "error")) {
    expect_s3_class(kn, "error")
    if (inherits(kn, "error")) {
      expect_identical(conditionMessage(kn), conditionMessage(own),
                       info = info)
    }
    return(invisible(FALSE))
  }
  expect_false(inherits(kn, "error"), info = info)
  if (inherits(kn, "error")) return(invisible(FALSE))
  args <- c(list(...), fit_args)
  args$knots <- kn
  given <- do.call(.surv_several_fit, c(list(dat), args))
  .same_stan_data(own$sent, given$sent, info)
  invisible(TRUE)
}

test_that("make_knots() agrees with mlumr() over the intercepts", {
  for (layout in c("three", "replicated")) {
    dat <- .sim_survival_several(layout)
    for (d in c("mspline", "pexp")) {
      for (a in c(".study", ".trt", "none")) {
        for (ic in c("study", "treatment", "hierarchical")) {
          .agree_with_mlumr(dat, paste(layout, d, a, ic), distribution = d,
                            aux_by = a, intercepts = ic)
        }
      }
    }
  }
  # mlumr() takes only the degree of its distribution, and make_knots() too.
  dat <- .sim_survival_several("three")
  .agree_with_mlumr(dat, "degree", distribution = "pexp", aux_by = "none",
                    mspline_degree = 3)
  .agree_with_mlumr(dat, "degree", distribution = "mspline", aux_by = "none",
                    mspline_degree = 3)
})

test_that("make_knots() pools the intercepts mlumr() pools", {
  # Treatment A in S1 and, from time 6, in S2; B over A's earlier times. One
  # baseline over every arm: A's arms share no spline column, so their own
  # intercepts leave the baseline unidentified, and one intercept for A
  # connects them.
  dat <- .knots_layout_data()
  args <- list(distribution = "pexp", aux_by = "none", n_knots = 1)
  pooled <- do.call(make_knots, c(list(dat, intercepts = "treatment"), args))
  expect_named(pooled, c("internal", "boundary", "n_knots"))
  expect_true(do.call(.agree_with_mlumr,
                      c(list(dat, "treatment", intercepts = "treatment"),
                        args)))
  expect_error(do.call(make_knots, c(list(dat), args)),
               "The shared baseline is unidentified")
  expect_false(do.call(.agree_with_mlumr,
                       c(list(dat, "study", intercepts = "study"), args)))
})

test_that("make_knots() reduces n_knots as mlumr() does when ties collapse knots", {
  dat <- .sim_survival_several("three")
  p <- dat$agd$pseudo_ipd
  s3 <- p$.study == "S3"
  dat$agd$pseudo_ipd$.time[s3] <- pmax(0.5, round(p$.time[s3] / 0.5) * 0.5)
  expect_message(kn <- make_knots(dat, n_knots = 7),
                 "Reduced `n_knots` from 7 to 5", fixed = TRUE)
  expect_true(all(vapply(kn, `[[`, numeric(1), "n_knots") == 5))
  own <- .surv_several_fit(dat, distribution = "mspline", n_knots = 7)
  given <- .surv_several_fit(dat, distribution = "mspline", knots = kn)
  .same_stan_data(own$sent, given$sent, "tied")
})

test_that("make_knots() of two-treatment data is unchanged", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  expect_identical(
    make_knots(dat, n_knots = 5),
    mlumr:::.knots_from_times(
      c(ipd$.time, pseudo$.time),
      c(ipd$.time[ipd$.status == 1], pseudo$.time[pseudo$.status == 1]), 5
    )
  )
  expect_error(make_knots(dat, aux_by = ".study"),
               "apply to data with more than two treatments")
  expect_error(make_knots(dat, intercepts = "study"),
               "apply to data with more than two treatments")
  mi <- structure(list(), class = c("mlumr_mi_data", "list"))
  expect_error(make_knots(mi), "does not take multiply imputed data")
  expect_error(geom_km(mi), "does not take multiply imputed data")
})

test_that("geom_km() lays each study arm under its predicted curve", {
  # Layout "two_arm": B is given in S2 and S3, beside C in S3.
  dat <- .sim_survival_several("two_arm")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  pred <- suppressMessages(predict(fit, population = c("S1", "S2", "S3")))
  p <- plot(pred) + geom_km(dat)
  b <- ggplot2::ggplot_build(p)
  panels <- b$layout$layout[c("PANEL", "population")]
  curves <- function(i) {
    d <- b$data[[i]]
    unique(d[c("PANEL", "group", "colour", "linetype")])
  }
  predicted <- curves(2L)
  observed <- curves(3L)
  arms <- unique(rbind(dat$ipd$data[c(".study", ".trt")],
                       dat$agd$pseudo_ipd[c(".study", ".trt")]))
  for (k in seq_len(nrow(panels))) {
    study <- as.character(panels$population[k])
    km <- observed[observed$PANEL == panels$PANEL[k], ]
    pr <- predicted[predicted$PANEL == panels$PANEL[k], ]
    # One observed curve per arm of the panel's study, each with the color
    # and line type of a predicted curve in the same panel.
    expect_identical(nrow(km), sum(arms$.study == study), info = study)
    expect_true(all(paste(km$colour, km$linetype) %in%
                      paste(pr$colour, pr$linetype)), info = study)
  }
  # B's two arms: one color, two line types, as in the predictions.
  blues <- unique(observed[c("colour", "linetype")])
  expect_identical(nrow(blues), 4L)
  expect_length(unique(blues$colour), 3L)
  expect_identical(p$labels$linetype, "Study")
  # A single study keeps its strip and draws its own arms only.
  one <- ggplot2::ggplot_build(
    plot(suppressMessages(predict(fit, population = "S3"))) +
      geom_km(dat, population = "S3")
  )
  expect_identical(as.character(one$layout$layout$population), "S3")
  expect_identical(nrow(unique(one$data[[3]][c("group")])), 2L)
  expect_error(geom_km(dat, population = "S9"), "names the studies")
  expect_error(geom_km(dat, treatments = "Z"), "'Z'")
})

test_that("geom_km() of many studies gives every arm a line type", {
  # Fourteen aggregate arms, A in two studies: past ggplot2's 13 line types.
  arms <- data.frame(.study = sprintf("S%02d", 1:14),
                     .trt = c("A", "A", rep("B", 12)))
  withr::local_seed(2026)
  pseudo <- do.call(rbind, lapply(seq_len(14), function(i) {
    data.frame(.time = stats::rexp(20, 0.2), .status = 1L, .delay_time = 0,
               .study = arms$.study[i], .trt = arms$.trt[i],
               .arm = paste0(arms$.study[i], arms$.trt[i]))
  }))
  dat <- structure(list(family = "survival", arms = arms,
                        studies = data.frame(study = arms$.study),
                        agd = list(pseudo_ipd = pseudo)),
                   class = c("mlumr_data", "list"))
  b <- ggplot2::ggplot_build(ggplot2::ggplot() + geom_km(dat))
  line <- unique(b$data[[1]][c("group", "linetype")])
  expect_identical(nrow(line), 14L)
  expect_false(anyNA(line$linetype))
})

test_that("geom_km() refuses an arm it cannot draw, naming it", {
  dat <- .sim_survival_several("two_arm")
  p <- dat$agd$pseudo_ipd
  dat$agd$pseudo_ipd$.status[p$.study == "S3" & p$.trt == "C"][1] <- 3L
  expect_error(geom_km(dat), "S3 \\(C\\)")
  # An arm not drawn does not stop the plot.
  expect_no_error(geom_km(dat, population = "S2"))
})

test_that("a delayed entry is a counting-process Kaplan-Meier curve", {
  o <- data.frame(entry = c(0, 1, 2, 0), time = c(3, 4, 5, 6),
                  status = c(1L, 1L, 0L, 1L), treatment = "A",
                  population = "S1")
  km <- mlumr:::.km_fit_cohort(o)$steps
  sf <- survival::survfit(survival::Surv(entry, time, status) ~ 1, data = o)
  # After the start of the curve at 1.
  expect_equal(km$time, c(0, sf$time))
  expect_equal(km$surv, c(1, sf$surv))
  expect_identical(km$population, rep("S1", length(sf$surv) + 1L))
})
