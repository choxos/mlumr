# plot_study_intercepts() on a hierarchical fit of the installed program: the
# plotted medians and intervals are the numbers summary() reports.

test_that("the plotted intercepts are the summary's numbers", {
  skip_on_cran()
  dat <- .sim_several("binomial", "hierarchical", n_int = 16L,
                      per_trt = 3L)$data
  fit <- suppressWarnings(mlumr(
    dat, model = "spfa", intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5), center = FALSE, chains = 2, iter = 600,
    warmup = 300, seed = 2026, refresh = 0, verbose = FALSE
  ))
  p <- plot_study_intercepts(fit)
  s <- fit$summary
  row <- match(sprintf("mu[%d]", fit$layout$mu$mu), s$variable)
  mid <- intersect(c("50%", "median", "q50"), names(s))[[1L]]
  lo <- intersect(c("2.5%", "q2.5"), names(s))[[1L]]
  hi <- intersect(c("97.5%", "q97.5"), names(s))[[1L]]
  expect_equal(p$data$median, s[[mid]][row], tolerance = 1e-8)
  expect_equal(p$data$lower, s[[lo]][row], tolerance = 1e-8)
  expect_equal(p$data$upper, s[[hi]][row], tolerance = 1e-8)
  # The predictive band is wider than the spread of the treatment's mean.
  trt <- attr(p, "treatments")
  expect_true(all(trt$pred_lower < trt$mean & trt$mean < trt$pred_upper))
  year <- stats::setNames(seq_along(unique(p$data$study)) + 2000,
                          unique(p$data$study))
  expect_s3_class(plot_study_intercepts(fit, by = year,
                                        scale = "response"), "ggplot")
})
