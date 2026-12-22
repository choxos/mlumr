# Moment matching evaluates each unit's terms at moved draws, away from the
# stored ones. These tests bind the installed programs to the Stan data of
# mocked fits and check, at points of the unconstrained space that no
# sampler visited, that each pointwise column is the term of its own
# record: a joint cohort placed where its record is, and the tied
# pseudo-individuals of survival data with more than two treatments
# expanded from the rows the program reads. The oracle is the program's
# log density: leaving a record out of the data lowers it by exactly that
# record's term. No sampling.

test_that("a joint cohort's term is read where its record is, at points away from the draws", {
  dat <- .mm_joint_data()
  for (link in c("logit", "probit", "cloglog")) {
    for (qr in c(FALSE, TRUE)) {
      info <- sprintf("%s, qr = %s", link, qr)
      fit <- .mm_mock_fit(dat, model = "spfa", intercepts = "treatment",
                          link = link, qr = qr)
      sd <- fit$stan_data
      # The cohort's record is the first aggregate row of the data.
      expect_identical(as.vector(sd$joint_row), 1L, info = info)
      expect_identical(as.vector(sd$ordinary_row), 2:5, info = info)
      model <- .loo_mm_model(fit)
      u <- .mm_points(model)
      ll <- .loo_mm_log_lik(model, fit, u)
      n_ipd <- sd$n_ipd
      expect_identical(dim(ll), c(3L, n_ipd + 5L), info = info)
      for (s in seq_len(nrow(u))) {
        gq <- rstan::constrain_pars(model$instance, u[s, ])
        expect_equal(ll[s, n_ipd + 1L], gq$log_lik_joint[[1L]],
                     tolerance = 1e-12, info = info)
        expect_equal(unname(ll[s, n_ipd + 2:5]), as.vector(gq$log_lik_agd),
                     tolerance = 1e-12, info = info)
        expect_equal(unname(ll[s, seq_len(n_ipd)]), as.vector(gq$log_lik_ipd),
                     tolerance = 1e-12, info = info)
      }
      # Without the cohort's margins its term leaves the log density, which
      # falls by the cohort's column and by nothing else.
      off <- .mm_bound(fit, H = sd$H * 0L, R = sd$R * 0L)
      expect_equal(.mm_log_prob(model, u) - .mm_log_prob(off, u),
                   unname(ll[, n_ipd + 1L]), tolerance = 1e-10, scale = 1,
                   info = info)
      # The cohort's column is one unit, alone or with its study's rows.
      for (unit in c("observation", "arm", "aggregate", "study")) {
        g <- .log_lik_units(fit, unit)$groups
        holds <- vapply(g, function(x) (n_ipd + 1L) %in% x, logical(1))
        expect_identical(sum(holds), 1L, info = paste(info, unit))
      }
    }
  }
})

test_that("each unit of a joint fit is named by its record's study and treatment", {
  fit <- .mm_mock_fit(.mm_joint_data(), model = "spfa", intercepts = "treatment")
  view <- .tieagg_diagnostic_view(fit)
  n_ipd <- fit$stan_data$n_ipd
  label <- function(unit) {
    g <- .log_lik_units(fit, unit)$groups
    .loo_unit_labels(view, unit, g, n_ipd, 5L)[-seq_len(n_ipd)]
  }
  expect_identical(label("observation"), c(
    "aggregate row 1 (study S2, treatment B)",
    sprintf("aggregate row %d (study S3, treatment B)", 2:4),
    "aggregate row 5 (study S4, treatment A)"
  ))
  expect_identical(label("arm"), c("study S2, treatment B",
                                   "study S3, treatment B",
                                   "study S4, treatment A"))
  expect_identical(.loo_unit_labels(view, "study",
                                    .log_lik_units(fit, "study")$groups,
                                    n_ipd, 5L),
                   paste("study", c("S1", "S2", "S3", "S4")))
})

test_that("tied pseudo-individuals of three treatments are scored as without tie aggregation", {
  dat <- .mm_tied_survival_data()
  for (dist in c("weibull", "mspline")) {
    extra <- if (dist == "mspline") list(n_knots = 3) else list()
    fit_with <- function(opt) {
      do.call(.mm_mock_fit, c(list(dat, model = "spfa", distribution = dist,
                                   aux_by = ".trt", intercepts = "treatment",
                                   optimization = opt), extra))
    }
    opts <- c("all", "tieagg", "reuse", "none")
    fits <- stats::setNames(lapply(opts, fit_with), opts)
    n_pseudo <- fits$none$stan_data$n_agd
    expect_lt(fits$all$stan_data$n_agd, n_pseudo, label = dist)
    expect_lt(fits$tieagg$stan_data$n_agd, n_pseudo, label = dist)
    plain <- .loo_mm_model(fits$none)
    u <- .mm_points(plain)
    ll <- .loo_mm_log_lik(plain, fits$none, u)
    lp <- .mm_log_prob(plain, u)
    n_ipd <- fits$none$stan_data$n_ipd
    expect_identical(ncol(ll), n_ipd + n_pseudo, label = dist)
    for (opt in c("all", "tieagg", "reuse")) {
      info <- paste(dist, opt)
      model <- .loo_mm_model(fits[[opt]])
      expect_identical(model$n_upars, plain$n_upars, info = info)
      expect_equal(.loo_mm_log_lik(model, fits[[opt]], u), ll,
                   tolerance = 1e-12, info = info)
      expect_equal(.mm_log_prob(model, u), lp, tolerance = 1e-12, info = info)
    }
    # One pseudo-individual less in a merged row lowers the log density by
    # that pseudo-individual's column.
    sd <- fits$all$stan_data
    map <- attr(sd, "tieagg_map")
    j <- which(sd$agd_count[map] > 1L)[[1L]]
    count <- sd$agd_count
    count[map[j]] <- count[map[j]] - 1L
    model <- .loo_mm_model(fits$all)
    less <- .mm_bound(fits$all, agd_count = count)
    expect_equal(.mm_log_prob(model, u) - .mm_log_prob(less, u),
                 unname(ll[, n_ipd + j]), tolerance = 1e-10, scale = 1,
                 label = dist)
  }
})

test_that("units of survival data of the second shape are named by their arms", {
  fit <- .mm_mock_fit(.mm_tied_survival_data(), model = "spfa",
                      distribution = "weibull", aux_by = ".trt",
                      intercepts = "treatment")
  view <- .tieagg_diagnostic_view(fit)
  n_ipd <- fit$stan_data$n_ipd
  pseudo <- fit$data$agd$pseudo_ipd
  n_agd <- nrow(pseudo)
  arm <- .log_lik_units(fit, "arm")
  got <- .loo_unit_labels(view, "arm", arm$groups, n_ipd, n_agd)
  # The arms of the aggregate data in the order of the data.
  want <- unique(sprintf("study %s, treatment %s", pseudo$.study, pseudo$.trt))
  expect_identical(got[-seq_len(n_ipd)], want)
  # Each arm unit holds that arm's pseudo-individuals.
  sizes <- table(factor(paste(pseudo$.study, pseudo$.trt),
                        levels = unique(paste(pseudo$.study, pseudo$.trt))))
  expect_identical(lengths(arm$groups[-seq_len(n_ipd)]), as.vector(sizes))
  obs <- .log_lik_units(fit, "observation")$groups
  got <- .loo_unit_labels(view, "observation", obs, n_ipd, n_agd)
  expect_identical(got[n_ipd + seq_len(n_agd)], sprintf(
    "comparator pseudo-individual %d (study %s, treatment %s)",
    seq_len(n_agd), pseudo$.study, pseudo$.trt
  ))
  expect_identical(got[[1L]], "patient 1 (study S1, treatment A)")
})

test_that("the study unit integrates a joint cohort over its own arm's intercept", {
  fit <- .mm_mock_fit(.mm_joint_data(), model = "spfa",
                      intercepts = "hierarchical",
                      prior_het = prior_normal(0, 0.5), qr = TRUE)
  sd <- fit$stan_data
  model <- .loo_mm_model(fit)
  u <- .mm_points(model, n = 2L)
  got <- .study_integrated(model, fit, u)
  # Study S2 holds the cohort alone: its term is the cohort's column
  # integrated over its arm's intercept, mu = m + tau z with z standard
  # normal, here on a fine grid of z.
  a <- sd$mu_joint[[1L]]
  z_col <- match(sprintf("z_mu.%d", a), model$pars)
  z <- seq(-10, 10, by = 0.005)
  for (s in seq_len(nrow(u))) {
    grid <- matrix(u[s, ], length(z), ncol(u), byrow = TRUE)
    grid[, z_col] <- z
    ll <- .loo_mm_log_lik(model, fit, grid)[, sd$n_ipd + sd$joint_row]
    h <- ll + stats::dnorm(z, log = TRUE)
    want <- max(h) + log(sum(exp(h - max(h))) * 0.005)
    expect_equal(got[s, 2L], want, tolerance = 1e-6, scale = 1,
                 info = paste("point", s))
  }
})

test_that("the study unit of tied survival data of three treatments is integrated as without tie aggregation", {
  dat <- .mm_tied_survival_data()
  fit_with <- function(opt) {
    .mm_mock_fit(dat, model = "spfa", distribution = "weibull", aux_by = ".trt",
                 intercepts = "hierarchical", prior_het = prior_normal(0, 0.5),
                 optimization = opt)
  }
  tied <- fit_with("all")
  plain <- fit_with("none")
  expect_lt(tied$stan_data$n_agd, plain$stan_data$n_agd)
  m_tied <- .loo_mm_model(tied)
  m_plain <- .loo_mm_model(plain)
  u <- .mm_points(m_plain, n = 2L)
  expect_equal(.study_integrated(m_tied, tied, u),
               .study_integrated(m_plain, plain, u), tolerance = 1e-10,
               ignore_attr = TRUE)
})

# The parameters no column outside `cols` depends on but some column in it
# does: each parameter moved by central differences at points away from the
# draws, the program's own columns compared. Without the QR rotation each
# intercept and slope is one parameter.
.mm_prior_only <- function(fit) {
  model <- .loo_mm_model(fit)
  u <- .mm_points(model)
  n_par <- model$n_upars
  moved <- function(sign) {
    do.call(rbind, lapply(seq_len(n_par), function(j) {
      v <- u
      v[, j] <- v[, j] + sign * 1e-4
      v
    }))
  }
  d <- .loo_mm_log_lik(model, fit, moved(1)) - .loo_mm_log_lik(model, fit, moved(-1))
  n <- nrow(u)
  dep <- vapply(seq_len(n_par), function(j) {
    colSums(d[(j - 1L) * n + seq_len(n), , drop = FALSE] != 0) > 0
  }, logical(ncol(d)))
  function(cols) {
    model$pars[colSums(dep[-cols, , drop = FALSE]) == 0 &
                 colSums(dep[cols, , drop = FALSE]) > 0]
  }
}

.mm_check_rule <- function(fit, units, label) {
  prior_only <- .mm_prior_only(fit)
  for (unit in units) {
    groups <- .log_lik_units(fit, unit)$groups
    integrated <- identical(unit, "study") && .integrates_study(fit)
    blocks <- .sole_informer_blocks(fit, integrated)
    for (i in seq_along(groups)) {
      g <- groups[[i]]
      rule <- unlist(lapply(blocks, function(b) if (all(b$cols %in% g)) b$pars))
      num <- prior_only(g)
      if (integrated) num <- num[!startsWith(num, "z_mu")]
      expect_setequal(as.character(rule), num)
    }
  }
}

test_that("the sole informers of each unit are the parameters only it reads", {
  # Comparator slopes under the relaxed model, informed by the aggregate
  # rows alone.
  binary <- .mm_mock_fit(.mm_binary_data(), model = "relaxed", qr = FALSE)
  .mm_check_rule(binary, c("observation", "aggregate"), "binary relaxed")
  agg <- .log_lik_units(binary, "aggregate")$groups
  sole <- .loo_sole_informers(binary, agg)
  expect_identical(sole[[length(agg)]], c(
    "the intercept of treatment B", "the slope of `x1` for treatment B",
    "the slope of `x2` for treatment B"
  ))
  expect_true(all(lengths(sole[-length(agg)]) == 0L))
  # Study effects under hierarchical intercepts, with a joint cohort.
  hier <- .mm_mock_fit(.mm_joint_data(), model = "spfa",
                       intercepts = "hierarchical",
                       prior_het = prior_normal(0, 0.5), qr = FALSE)
  .mm_check_rule(hier, c("observation", "arm", "aggregate", "study"), "joint")
  arm <- .log_lik_units(hier, "arm")$groups
  expect_identical(.loo_sole_informers(hier, arm)[[length(arm) - 2L]],
                   "the study effect of study S2, treatment B")
  # The integrated study unit reads no study effect.
  study <- .log_lik_units(hier, "study")$groups
  expect_true(all(lengths(.loo_sole_informers(hier, study, TRUE)) == 0L))
  # Baseline shape groups of tied survival data of three treatments.
  surv <- .mm_mock_fit(.mm_tied_survival_data(), model = "spfa",
                       distribution = "weibull", aux_by = ".trt",
                       intercepts = "treatment", qr = FALSE)
  .mm_check_rule(surv, c("arm", "aggregate", "study"), "survival")
  agg <- .log_lik_units(surv, "aggregate")$groups
  expect_identical(.loo_sole_informers(surv, agg)[[length(agg)]], c(
    "the intercept of treatment B", "the intercept of treatment C",
    "the baseline shape of treatment B", "the baseline shape of treatment C"
  ))
})

test_that("the note names the remedies of a flagged unit", {
  labels <- c("patient 1 (study S1, treatment A)", "study S2, treatment B")
  sole <- list(character(0), "the study effect of study S2, treatment B")
  expect_identical(.loo_sole_note(labels, sole, integer(0)), "")
  plain <- .loo_sole_note(labels, sole, 2L)
  expect_match(plain, paste0("alone inform a parameter: study S2, treatment B ",
                             "(the study effect of study S2, treatment B)"),
               fixed = TRUE)
  expect_match(plain, "A refit without each of them estimates", fixed = TRUE)
  expect_no_match(plain, "unit = \"study\"", fixed = TRUE)
  hier <- .loo_sole_note(labels, sole, 2L, hierarchical = TRUE)
  expect_match(hier, paste0("unit = \"study\" integrates each study's ",
                            "intercepts over the between-study distribution, ",
                            "and refuses, naming the study"), fixed = TRUE)
})

test_that("a unit whose covariate value alone differs informs its slope alone", {
  # Patient 1 alone has x = 1; every other patient and every point has 0.
  build <- function(x, x_agd = 0, ...) {
    n <- length(x)
    ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, length.out = n), x = x,
                              z = rep(c(0, 1, 1, 0), length.out = n)),
                   "trt", "y", c("x", "z"))
    agd <- set_agd(data.frame(trt = "B", n = c(50, 60), r = c(20, 30),
                              x_mean = x_agd, z_mean = 0.5),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x_mean", "z_mean"),
                   cov_types = c("binary", "binary"))
    dat <- suppressWarnings(add_integration(
      combine_data(ipd, agd), n_int = 8, verbose = FALSE, cor = diag(2),
      cor_adjust = "none", x = distr(qbern, prob = x_mean), z = distr(qbern, prob = z_mean)
    ))
    .mm_mock_fit(dat, ...)
  }
  informs <- function(fit, unit = "observation") {
    .loo_sole_informers(fit, .log_lik_units(fit, unit)$groups)
  }
  alone <- c(1, rep(0, 39))
  for (center in c(FALSE, TRUE)) {
    for (qr in c(FALSE, TRUE)) {
      sole <- informs(build(alone, center = center, qr = qr))
      expect_identical(sole[[1L]],
                       "the slope of `x` for treatment A and treatment B")
      expect_true(all(lengths(sole[-1L]) == 0L))
    }
  }
  # Two such patients, or points that vary, inform it without the first.
  expect_true(all(lengths(informs(build(c(1, 1, rep(0, 38))))) == 0L))
  expect_true(all(lengths(informs(build(alone, x_agd = 0.5))) == 0L))
  # The two patients as one unit.
  fit <- build(c(1, 1, rep(0, 38)))
  expect_identical(.loo_sole_informers(fit, list(1:2, 3:4)),
                   list("the slope of `x` for treatment A and treatment B",
                        character(0)))
  # Relaxed slopes: the points of B say nothing about A's slope.
  sole <- informs(build(alone, x_agd = 0.5, model = "relaxed"))
  expect_identical(sole[[1L]], "the slope of `x` for treatment A")
  # The likelihood of the others is flat along the direction reported: a
  # move of the slope that the intercepts undo.
  fit <- build(alone, center = TRUE)
  sd <- fit$stan_data
  eta <- function(mu, beta) mu + drop(sd$X_ipd %*% beta)
  shift <- sd$X_ipd[2L, 1L]
  moved <- eta(0.2 - 3 * shift, c(0.5 + 3, -0.1)) - eta(0.2, c(0.5, -0.1))
  expect_lt(max(abs(moved[-1L])), 1e-12)
  expect_gt(abs(moved[1L]), 1)
})
