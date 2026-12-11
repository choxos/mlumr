# conditional_effects() and conditional_predict() on fits of the second
# shape: each unit's mean at a covariate profile, and the contrasts of
# treatments there, against hand computations from the draws and the layout.

# Rows of `nd` less the fit's covariate center, one row per profile.
.centered_profiles <- function(fit, nd) {
  sweep(as.matrix(nd[fit$data$covariates]), 2, fit$stan_data$cov_center)
}

# The linear predictor at centered profile `x` of intercept draws `a` with
# the slopes of group `g`.
.eta_at <- function(fit, a, g, x) {
  beta <- as.matrix(fit$draws[sprintf("beta[%d,%d]", g,
                                      seq_along(fit$data$covariates))])
  a + as.vector(beta %*% x)
}

# The draws of intercept `a` of the layout.
.mu_draws <- function(fit, a) fit$draws[[sprintf("mu[%d]", a)]]

# Intercept draws of a treatment's typical study, mu_0 + d_k.
.typical <- function(fit, k) {
  d <- fit$draws
  d[["mu_0[1]"]] + if (k > 1L) d[[sprintf("d_trt[%d]", k - 1L)]] else 0
}

.profiles <- data.frame(x1 = c(-1, 0.4, 1.5), x2 = c(0.3, -0.5, 0))
.classes <- c(A = "k1", B = "k2", C = "k2")

test_that("predictions of study intercepts are each arm's mean at the profile", {
  fit <- .estimand_fit("binomial", "study")
  x <- .centered_profiles(fit, .profiles)
  mu <- fit$layout$mu
  out <- conditional_predict(fit, newdata = .profiles)
  draws <- conditional_predict(fit, newdata = .profiles, summary = FALSE)
  link <- conditional_predict(fit, newdata = .profiles, type = "link",
                              summary = FALSE)
  expect_identical(class(out), "data.frame")
  expect_identical(names(draws), out$variable)
  expect_identical(out$profile, rep(1:3, each = nrow(mu)))
  expect_identical(out$study, rep(mu$study, 3))
  expect_identical(out$treatment, rep(mu$treatment, 3))
  expect_identical(out$variable[1], "p[S1 (A), 1]")
  for (i in 1:3) {
    for (a in mu$mu) {
      eta <- .eta_at(fit, .mu_draws(fit, a), mu$group[a], x[i, ])
      col <- sprintf("p[%s (%s), %d]", mu$study[a], mu$treatment[a], i)
      expect_equal(draws[[col]], stats::plogis(eta), tolerance = 1e-12)
      expect_equal(link[[col]], eta, tolerance = 1e-12)
    }
  }
  expect_equal(out$mean, unname(colMeans(draws)))
})

test_that("unpooled effects compare every A arm with every B arm on the link", {
  # Under the probit link the link effect is a probit difference, not a log
  # odds ratio; with shared slopes it is the intercept difference at every
  # profile.
  fit <- .estimand_fit("binomial", "study", link = "probit")
  x <- .centered_profiles(fit, .profiles)
  mu <- fit$layout$mu
  out <- conditional_effects(fit, newdata = .profiles)
  draws <- conditional_effects(fit, newdata = .profiles, summary = FALSE)
  expect_s3_class(out, "mlumr_conditional_effects")
  expect_identical(names(draws), out$variable)
  # Three effects, 12 arm pairs, three profiles.
  expect_identical(nrow(out), 3L * 12L * 3L)
  expect_identical(unique(out$effect), c("LINK_EFFECT", "RD", "RR"))
  expect_identical(out$variable[1], "link_effect[S1 (A) vs S3 (B), 1]")
  expect_null(attr(out, "weights"))
  expect_false("averaged_on" %in% names(out))
  for (r in seq_len(nrow(out))) {
    a <- mu$mu[mu$study == out$study_a[r]]
    b <- mu$mu[mu$study == out$study_b[r]]
    xi <- x[out$profile[r], ]
    ea <- .eta_at(fit, .mu_draws(fit, a), 1L, xi)
    eb <- .eta_at(fit, .mu_draws(fit, b), 1L, xi)
    expected <- switch(out$effect[r],
                       LINK_EFFECT = .mu_draws(fit, a) - .mu_draws(fit, b),
                       RD = stats::pnorm(ea) - stats::pnorm(eb),
                       RR = stats::pnorm(ea) / stats::pnorm(eb))
    expect_equal(draws[[r]], expected, tolerance = 1e-10)
  }
  expect_identical(unique(paste(out$treatment_a, out$treatment_b)),
                   c("A B", "A C", "B C"))
  # The RD moves with the profile; the link effect does not.
  rd <- draws[out$effect == "RD" & out$contrast == "S1 (A) vs S3 (B)"]
  expect_false(isTRUE(all.equal(rd[[1]], rd[[3]])))
})

test_that("relaxed slopes add x' (beta_g(A) - beta_g(B)) to the link effect", {
  # relax = "x1" with A in class k1 and B, C in k2: the x1 slope differs
  # between A and the others, the x2 slope is shared.
  fit <- .estimand_fit("binomial", "study", model = "relaxed", relax = "x1",
                       slope_class = .classes, link = "cloglog")
  mu <- fit$layout$mu
  expect_identical(unique(mu$group[mu$treatment == "A"]), 1L)
  expect_identical(unique(mu$group[mu$treatment != "A"]), 2L)
  x <- .centered_profiles(fit, .profiles)
  draws <- conditional_effects(fit, newdata = .profiles,
                               effect = "link_effect", summary = FALSE)
  beta <- function(g) {
    as.matrix(fit$draws[sprintf("beta[%d,%d]", g, 1:2)])
  }
  for (i in 1:3) {
    ab <- draws[[sprintf("link_effect[S1 (A) vs S3 (B), %d]", i)]]
    expect_equal(ab, .mu_draws(fit, 1L) - .mu_draws(fit, 2L) +
                   as.vector((beta(1L) - beta(2L)) %*% x[i, ]),
                 tolerance = 1e-9)
    # B and C share a group, so their link effect is constant in x.
    bc <- draws[[sprintf("link_effect[S3 (B) vs S5 (C), %d]", i)]]
    expect_equal(bc, .mu_draws(fit, 2L) - .mu_draws(fit, 5L),
                 tolerance = 1e-9)
  }
  # Only x1 moves the A-B link effect.
  x2_only <- data.frame(x1 = 0.2, x2 = c(-2, 2))
  ab <- conditional_effects(fit, newdata = x2_only, effect = "link_effect",
                            summary = FALSE)
  expect_equal(ab[["link_effect[S1 (A) vs S3 (B), 1]"]],
               ab[["link_effect[S1 (A) vs S3 (B), 2]"]], tolerance = 1e-9)
  # The risk ratio at a profile, from the complementary log-log means.
  rr <- conditional_effects(fit, newdata = .profiles[2, ], effect = "rr",
                            summary = FALSE)
  p <- function(a) {
    1 - exp(-exp(.eta_at(fit, .mu_draws(fit, a), mu$group[a], x[2, ])))
  }
  expect_equal(rr[["rr[S2 (A) vs S6 (C), 1]"]], p(3L) / p(6L),
               tolerance = 1e-10)
})

test_that("treatment intercepts give one contrast per pair of treatments", {
  cases <- list(list("normal", link = "identity"), list("normal", link = "log"),
                list("negbinomial"), list("poisson"))
  for (case in cases) {
    fit <- do.call(.estimand_fit, c(case[1], list("treatment"), case[-1]))
    family <- case[[1]]
    x <- .centered_profiles(fit, .profiles)
    draws <- conditional_effects(fit, newdata = .profiles, summary = FALSE)
    eff <- if (family == "normal") "md" else "rr"
    pairs <- list(c(1, 2), c(1, 3), c(2, 3))
    expect_identical(names(draws), sprintf(
      "%s[%s vs %s, %d]", eff, rep(c("A", "A", "B"), 3),
      rep(c("B", "C", "C"), 3), rep(1:3, each = 3)
    ))
    pred <- conditional_predict(fit, newdata = .profiles, summary = FALSE)
    inv <- if (identical(fit$link, "identity")) identity else exp
    for (i in 1:3) {
      eta <- vapply(1:3, function(k) {
        .eta_at(fit, .mu_draws(fit, k), 1L, x[i, ])
      }, numeric(nrow(fit$draws)))
      for (k in 1:3) {
        col <- sprintf("%s[%s, %d]", get_family_config(family)$predict_prefix,
                       LETTERS[k], i)
        expect_equal(pred[[col]], inv(eta[, k]), tolerance = 1e-12)
      }
      for (pr in pairs) {
        got <- draws[[sprintf("%s[%s vs %s, %d]", eff, LETTERS[pr[1]],
                              LETTERS[pr[2]], i)]]
        expected <- if (eff == "rr") {
          exp(eta[, pr[1]] - eta[, pr[2]])
        } else {
          inv(eta[, pr[1]]) - inv(eta[, pr[2]])
        }
        expect_equal(got, expected, tolerance = 1e-10,
                     label = paste(family, fit$link, i))
      }
    }
  }
})

test_that("hierarchical targets at a profile: typical, observed, mean, new", {
  fit <- .estimand_fit("binomial", "hierarchical", link = "probit")
  d <- fit$draws
  x <- .centered_profiles(fit, .profiles)
  tau <- d[["tau[1]"]]
  typical <- conditional_predict(fit, newdata = .profiles, summary = FALSE)
  expect_identical(names(typical)[1:3], sprintf("p[%s, 1]", c("A", "B", "C")))
  mean_over <- conditional_predict(fit, newdata = .profiles,
                                   study_effect = "mean", summary = FALSE)
  for (i in 1:3) {
    for (k in 1:3) {
      eta <- .eta_at(fit, .typical(fit, k), 1L, x[i, ])
      col <- sprintf("p[%s, %d]", LETTERS[k], i)
      expect_equal(typical[[col]], stats::pnorm(eta), tolerance = 1e-12)
      # E_u[pnorm(eta + tau u)] = pnorm(eta / sqrt(1 + tau^2)).
      expect_equal(mean_over[[col]], stats::pnorm(eta / sqrt(1 + tau^2)),
                   tolerance = 1e-10)
    }
  }
  summ <- conditional_predict(fit, newdata = .profiles)
  expect_identical(summ$study_effect, rep("typical", 9))
  expect_true(all(is.na(summ$study)))
  # Link effects of the typical study are the d differences at every
  # profile; over studies they are scaled by 1 / sqrt(1 + tau^2).
  le <- conditional_effects(fit, newdata = .profiles, effect = "link_effect",
                            summary = FALSE)
  le_mean <- conditional_effects(fit, newdata = .profiles,
                                 effect = "link_effect", study_effect = "mean",
                                 summary = FALSE)
  for (i in 1:3) {
    ab <- sprintf("link_effect[A vs B, %d]", i)
    expect_equal(le[[ab]], -d[["d_trt[1]"]], tolerance = 1e-10)
    expect_equal(le_mean[[ab]], -d[["d_trt[1]"]] / sqrt(1 + tau^2),
                 tolerance = 1e-8)
  }
  # Observed arms with their shrunken intercepts.
  observed <- conditional_predict(fit, newdata = .profiles[2, ],
                                  study_effect = "observed", summary = FALSE)
  mu <- fit$layout$mu
  expect_identical(ncol(observed), nrow(mu))
  expect_equal(observed[[sprintf("p[%s (%s), 1]", mu$study[4],
                                 mu$treatment[4])]],
               stats::pnorm(.eta_at(fit, .mu_draws(fit, 4L), 1L, x[2, ])),
               tolerance = 1e-12)
  # A new study: one residual per draw and treatment, the same at every
  # profile, drawn under the seed with the session's stream left alone.
  set.seed(1)
  before <- .Random.seed
  new <- conditional_predict(fit, newdata = .profiles, study_effect = "new",
                             seed = 7, summary = FALSE)
  expect_identical(.Random.seed, before)
  shared <- conditional_predict(fit, newdata = .profiles,
                                study_effect = "new_shared", seed = 7,
                                summary = FALSE)
  u <- withr::with_seed(7, matrix(stats::rnorm(nrow(d) * 3), nrow(d)))
  for (i in 1:3) {
    for (k in 1:3) {
      eta <- .eta_at(fit, .typical(fit, k), 1L, x[i, ])
      col <- sprintf("p[%s, %d]", LETTERS[k], i)
      expect_equal(new[[col]], stats::pnorm(eta + tau * u[, k]),
                   tolerance = 1e-12)
      expect_equal(shared[[col]], stats::pnorm(eta + tau * u[, 1]),
                   tolerance = 1e-12)
    }
  }
  expect_error(conditional_effects(fit, newdata = .profiles,
                                   study_effect = "new"),
               "A new study is a prediction: use conditional_predict",
               fixed = TRUE)
  expect_error(conditional_effects(fit, newdata = .profiles,
                                   pool = "treatment", weights = "n"),
               "one value per treatment already")
  observed_pool <- conditional_effects(fit, newdata = .profiles,
                                       study_effect = "observed",
                                       pool = "treatment", weights = "n")
  expect_identical(unique(observed_pool$study_effect), "observed")
  expect_error(conditional_predict(fit, newdata = .profiles, seed = 1),
               "`seed` sets the residuals of a new study")
})

test_that("pooled effects are the product form of the pair-weighted average", {
  fit <- .estimand_fit("binomial", "study")
  mu <- fit$layout$mu
  w <- c(S1 = 1, S2 = 3, S3 = 2, S4 = 2, S5 = 5, S6 = 1)
  norm <- w / stats::ave(w, mu$treatment[match(names(w), mu$study)], FUN = sum)
  each <- conditional_effects(fit, newdata = .profiles, summary = FALSE)
  pooled <- conditional_effects(fit, newdata = .profiles, pool = "treatment",
                                weights = w, summary = FALSE)
  summ <- conditional_effects(fit, newdata = .profiles, pool = "treatment",
                              weights = w)
  expect_identical(names(pooled), summ$variable)
  expect_true(all(is.na(summ$study_a) & is.na(summ$study_b)))
  expect_identical(unique(summ$averaged_on),
                   c("log odds", "probability", "log probability"))
  expect_equal(attr(summ, "weights"),
               data.frame(treatment = mu$treatment, study = mu$study,
                          weight = unname(norm[mu$study])))
  expect_identical(attr(pooled, "weights"), attr(summ, "weights"))
  scale <- list(link_effect = identity, rd = identity, rr = log)
  for (eff in names(scale)) {
    for (i in 1:3) {
      for (pair in list(c("A", "B"), c("A", "C"), c("B", "C"))) {
        double_sum <- 0
        for (j in mu$study[mu$treatment == pair[1]]) {
          for (l in mu$study[mu$treatment == pair[2]]) {
            v <- each[[sprintf("%s[%s (%s) vs %s (%s), %d]", eff, j, pair[1],
                               l, pair[2], i)]]
            double_sum <- double_sum + norm[[j]] * norm[[l]] * scale[[eff]](v)
          }
        }
        got <- pooled[[sprintf("%s[%s vs %s, %d]", eff, pair[1], pair[2], i)]]
        expect_equal(scale[[eff]](got), double_sum, tolerance = 1e-12)
      }
    }
  }
  expect_error(conditional_effects(fit, newdata = .profiles,
                                   pool = "treatment"),
               "Pooling the arms of a treatment needs `weights`")
  expect_error(conditional_effects(fit, newdata = .profiles, weights = "n"),
               "apply with pool = \"treatment\"")
})

test_that("a study with arms of two treatments keeps both labels", {
  fit <- .estimand_fit("binomial", "study", sim = .sim_strata())
  mu <- fit$layout$mu
  x <- .centered_profiles(fit, .profiles)
  b5 <- mu$mu[mu$study == "S5" & mu$treatment == "B"]
  c5 <- mu$mu[mu$study == "S5" & mu$treatment == "C"]
  out <- conditional_effects(fit, newdata = .profiles, effect = "rd")
  draws <- conditional_effects(fit, newdata = .profiles, effect = "rd",
                               summary = FALSE)
  row <- which(out$contrast == "S5 (B) vs S5 (C)" & out$profile == 2L)
  expect_length(row, 1L)
  expect_identical(c(out$study_a[row], out$study_b[row]), c("S5", "S5"))
  p <- function(a, i) {
    stats::plogis(.eta_at(fit, .mu_draws(fit, a), 1L, x[i, ]))
  }
  expect_equal(draws[[row]], p(b5, 2) - p(c5, 2), tolerance = 1e-12)
  # A table of weights gives the two arms of S5 different weights.
  table <- data.frame(treatment = mu$treatment, study = mu$study,
                      weight = c(1, 1, 1, 1, 1, 3, 1))
  pooled <- conditional_effects(fit, newdata = .profiles, effect = "rd",
                                pool = "treatment", weights = table,
                                summary = FALSE)
  w <- attr(pooled, "weights")
  expect_identical(w$weight, c(0.5, 1 / 3, 0.5, 1 / 3, 1 / 3, 0.75, 0.25))
  score <- function(trt, i) {
    Reduce(`+`, lapply(which(mu$treatment == trt), function(r) {
      w$weight[r] * p(mu$mu[r], i)
    }))
  }
  expect_equal(pooled[["rd[B vs C, 3]"]], score("B", 3) - score("C", 3),
               tolerance = 1e-12)
})

test_that("at one profile the conditional and marginal results agree", {
  one <- .profiles[2, ]
  # The conditional estimand at x is the marginal one in a population of the
  # single profile x: the same draws under the other code path's names.
  same <- function(cond, marg) {
    expect_identical(sub(", 1]$", ", Target]", names(cond)), names(marg))
    expect_equal(unname(as.list(cond)), unname(as.list(marg)),
                 tolerance = 1e-12)
  }
  fit <- .estimand_fit("binomial", "study")
  w <- c(S1 = 1, S2 = 3, S3 = 2, S4 = 2, S5 = 5, S6 = 1)
  for (eff in c("rd", "rr")) {
    same(conditional_effects(fit, newdata = one, effect = eff,
                             summary = FALSE),
         marginal_effects(fit, newdata = one, effect = eff, summary = FALSE))
    same(conditional_effects(fit, newdata = one, effect = eff,
                             pool = "treatment", weights = w,
                             summary = FALSE),
         marginal_effects(fit, newdata = one, effect = eff,
                          pool = "treatment", weights = w, summary = FALSE))
  }
  # The link effect of a logit fit is the marginal log odds ratio there.
  cond <- conditional_effects(fit, newdata = one, effect = "link_effect",
                              summary = FALSE)
  marg <- marginal_effects(fit, newdata = one, effect = "lor",
                           summary = FALSE)
  expect_equal(unname(as.list(cond)), unname(as.list(marg)),
               tolerance = 1e-12)
  expect_identical(
    conditional_effects(fit, newdata = one, effect = "lor", summary = FALSE),
    cond
  )
  same(conditional_predict(fit, newdata = one, summary = FALSE),
       predict(fit, newdata = one, summary = FALSE))
  hier <- .estimand_fit("poisson", "hierarchical")
  same(conditional_effects(hier, newdata = one, study_effect = "mean",
                           summary = FALSE),
       marginal_effects(hier, newdata = one, study_effect = "mean",
                        summary = FALSE))
  for (effect in c("mean", "new_shared")) {
    same(conditional_predict(hier, newdata = one, study_effect = effect,
                             summary = FALSE),
         predict(hier, newdata = one, study_effect = effect, summary = FALSE))
  }
})

test_that("a fit of binary patients and count rows is evaluated on the rate", {
  # A and C have binary patients followed for a time, B Poisson rows: the
  # fit is a Poisson fit on the log rate, and a prediction at a profile is
  # a rate per unit of time, with no follow-up in it.
  f <- .sim_exponential(n_ipd = 60L, n_agd = 80L)
  ipd_a <- transform(f$ipd, study = "S1")
  ipd_c <- transform(f$ipd, trt = "C", study = "S2", x1 = x1 - 0.3)
  agd <- transform(f$agd, study = "S3")
  dat <- combine_data(
    list(set_ipd(ipd_a, "trt", "event", "x1", study = "study",
                 follow_up = "fu"),
         set_ipd(ipd_c, "trt", "event", "x1", study = "study",
                 follow_up = "fu")),
    set_agd(agd, "trt", family = "poisson", outcome_r = "r_count",
            outcome_E = "pyears", study = "study", cov_means = "x1_mean",
            cov_sds = "x1_sd")
  )
  dat <- add_integration(dat, n_int = 32L, verbose = FALSE,
                         x1 = distr(stats::qnorm, mean = x1_mean,
                                    sd = x1_sd))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- .estimand_draws(suppressWarnings(.several_fit(dat, model = "spfa")))
  expect_identical(c(fit$data$family, fit$family, fit$link),
                   c("binomial", "poisson", "log"))
  nd <- data.frame(x1 = c(-0.5, 1))
  x <- .centered_profiles(fit, nd)
  mu <- fit$layout$mu
  rate <- conditional_predict(fit, newdata = nd, summary = FALSE)
  rr <- conditional_effects(fit, newdata = nd, summary = FALSE)
  for (i in 1:2) {
    eta <- vapply(mu$mu, function(a) {
      .eta_at(fit, .mu_draws(fit, a), 1L, x[i, ])
    }, numeric(nrow(fit$draws)))
    for (a in mu$mu) {
      expect_equal(rate[[sprintf("rate[%s (%s), %d]", mu$study[a],
                                 mu$treatment[a], i)]],
                   exp(eta[, a]), tolerance = 1e-12)
    }
    a <- mu$mu[mu$treatment == "A"]
    b <- mu$mu[mu$treatment == "B"]
    expect_equal(rr[[sprintf("rr[S1 (A) vs S3 (B), %d]", i)]],
                 exp(eta[, a] - eta[, b]), tolerance = 1e-12)
  }
})

test_that("arguments of the second shape are checked and refused elsewhere", {
  fit <- .estimand_fit("normal", "study")
  expect_error(conditional_effects(fit),
               "no default covariate profile. Give the profiles in `newdata`")
  expect_error(conditional_predict(fit),
               "no default covariate profile. Give the profiles in `newdata`")
  expect_error(conditional_effects(fit, newdata = .profiles,
                                   study_effect = "mean"),
               "applies to hierarchical intercepts; this fit has intercepts")
  expect_error(conditional_predict(fit, newdata = .profiles,
                                   study_effect = "mean"),
               "applies to hierarchical intercepts; this fit has intercepts")
  expect_error(conditional_effects(fit, newdata = .profiles, effect = "smd"),
               "`effect` must be one of: all, md")
  expect_error(conditional_effects(fit, newdata = data.frame(x1 = 0)),
               "Missing covariates in `newdata`: x2")
  # A two-treatment fit refuses what it has no use for.
  classic <- structure(list(
    draws = data.frame(mu_index = 0.1, mu_comparator = 0, `beta[1]` = 0.5,
                       check.names = FALSE),
    family = "binomial", link = "logit", model = "spfa",
    data = list(covariates = "x", ipd = list(data = data.frame(x = c(0, 2))),
                index_treatment = "A", comparator_treatment = "B")
  ), class = c("mlumr_fit", "list"))
  msg <- paste0("`pool`, `weights` and `study_effect` apply to fits of data ",
                "with more than two treatments or studies.")
  expect_error(conditional_effects(classic, pool = "treatment"), msg,
               fixed = TRUE)
  expect_error(conditional_effects(classic, weights = "n"), msg, fixed = TRUE)
  expect_error(conditional_effects(classic, study_effect = "mean"), msg,
               fixed = TRUE)
  msg <- paste0("`study_effect` and `seed` apply to fits with hierarchical ",
                "intercepts, of data with more than two treatments or ",
                "studies.")
  expect_error(conditional_predict(classic, study_effect = "new"), msg,
               fixed = TRUE)
  expect_error(conditional_predict(classic, seed = 1), msg, fixed = TRUE)
  expect_no_error(conditional_effects(classic))
})

test_that("the plot puts contrasts on the axis and colors the profiles", {
  fit <- .estimand_fit("binomial", "study")
  ce <- conditional_effects(fit, newdata = .profiles[1:2, ],
                            pool = "treatment", weights = "n")
  p <- plot(ce)
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$contrast), c("A vs B", "A vs C", "B vs C"))
  built <- ggplot2::ggplot_build(p)
  # Error bars and points: one per row of the result.
  expect_identical(nrow(built$data[[2]]), nrow(ce))
  expect_identical(nrow(built$data[[3]]), nrow(ce))
  expect_identical(length(unique(built$data[[3]]$colour)), 2L)
  expect_identical(p$labels$colour, "Covariate profile")
  expect_identical(nlevels(as.factor(built$data[[3]]$PANEL)), 3L)
  # One profile: one color, contrasts of arms on the axis.
  one <- conditional_effects(fit, newdata = .profiles[1, ], effect = "rd")
  p <- plot(one)
  built <- ggplot2::ggplot_build(p)
  expect_identical(nrow(built$data[[3]]), nrow(one))
  expect_identical(unique(built$data[[3]]$colour), "#3B6B9A")
  expect_identical(levels(p$data$contrast), unique(one$contrast))
})

test_that("a fit to imputed data mixes the conditional estimands", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  mi <- suppressWarnings(.several_fit(.several_imputed(), model = "spfa"))
  expect_s3_class(mi, "mlumr_mi_fit")
  expect_error(conditional_effects(mi), paste0(
    "^Imputation 1 of 2: A fit to data with more than two treatments or ",
    "studies has several study populations"
  ))
  mi$fits <- lapply(seq_along(mi$fits), function(k) {
    .estimand_draws(mi$fits[[k]], n_draws = 15L, seed = 2026 + k)
  })
  nd <- data.frame(x1 = c(-0.5, 0.5), x2 = c(0, 1))
  calls <- list(
    function(f, ...) conditional_predict(f, newdata = nd, ...),
    function(f, ...) {
      conditional_effects(f, newdata = nd, pool = "treatment", weights = "n",
                          ...)
    }
  )
  for (call in calls) {
    per <- lapply(mi$fits, call, summary = FALSE)
    mixed <- call(mi, summary = FALSE)
    expect_equal(mixed, do.call(rbind, per), ignore_attr = TRUE)
    expect_identical(attr(mixed, "imputation"), rep(1:2, each = 15L))
    summ <- call(mi)
    expect_identical(summ$variable, names(mixed))
    # One named cell at profile 2, against the mixed draws by hand.
    cell <- grep(", 2]$", summ$variable)[2]
    v <- c(per[[1]][[cell]], per[[2]][[cell]])
    expect_equal(summ$mean[cell], mean(v), tolerance = 1e-12)
    expect_equal(summ$q97.5[cell], unname(stats::quantile(v, 0.975)),
                 tolerance = 1e-12)
    expect_equal(summ$between_var[cell],
                 stats::var(c(mean(per[[1]][[cell]]), mean(per[[2]][[cell]]))),
                 tolerance = 1e-12)
    expect_identical(summ$profile[cell], 2L)
  }
})

test_that("the link value and link effect at a profile are the linear predictor", {
  # A cloglog fit whose linear predictor at the first profile is -20 for A
  # and 3 for B: the probability of A is about 2e-9, of B nearly one, and
  # the link read back from a probability loses digits at both ends.
  for (intercepts in c("treatment", "hierarchical")) {
    fit <- .estimand_fit("binomial", intercepts, link = "cloglog")
    x <- .centered_profiles(fit, .profiles)[1L, ]
    lp <- .eta_at(fit, 0, 1L, x)
    if (intercepts == "treatment") {
      fit$draws[["mu[1]"]] <- -20 - lp
      fit$draws[["mu[2]"]] <- 3 - lp
      a <- list(fit$draws[["mu[1]"]], fit$draws[["mu[2]"]])
    } else {
      fit$draws[["mu_0[1]"]] <- -20 - lp
      fit$draws[["d_trt[1]"]] <- rep(23, nrow(fit$draws))
      a <- list(.typical(fit, 1L), .typical(fit, 2L))
    }
    eta <- lapply(a, function(ak) .eta_at(fit, ak, 1L, x))
    pred <- conditional_predict(fit, newdata = .profiles[1L, ], type = "link",
                                summary = FALSE)
    expect_equal(pred[["p[A, 1]"]], eta[[1]], tolerance = 1e-15)
    expect_equal(pred[["p[B, 1]"]], eta[[2]], tolerance = 1e-15)
    le <- conditional_effects(fit, newdata = .profiles[1L, ],
                              effect = "link_effect", summary = FALSE)
    expect_equal(le[["link_effect[A vs B, 1]"]], eta[[1]] - eta[[2]],
                 tolerance = 1e-15)
  }
})

test_that("arguments after `probs` are matched by their full names only", {
  fit <- .estimand_fit("binomial", "hierarchical")
  nd <- .profiles[1L, ]
  # A partial name or a further positional argument is refused, not
  # matched to `pool`, `weights`, `study_effect` or `seed`.
  expect_error(conditional_effects(fit, newdata = nd, st = "mean"),
               "Unused argument of conditional_effects(): `st`.",
               fixed = TRUE)
  expect_error(conditional_effects(fit, nd, "all", TRUE, c(0.1, 0.9),
                                   "treatment"),
               "Unused argument of conditional_effects(): an unnamed",
               fixed = TRUE)
  expect_error(conditional_predict(fit, newdata = nd, stu = "new", se = 1),
               "Unused arguments of conditional_predict(): `stu`, `se`.",
               fixed = TRUE)
  # In full they are taken.
  expect_identical(
    conditional_predict(fit, newdata = nd, study_effect = "mean")$study_effect,
    rep("mean", 3L)
  )
  # The abbreviations of 0.2.2 still reach `summary` and `probs`.
  draws <- conditional_predict(fit, newdata = nd, s = FALSE)
  expect_identical(draws, conditional_predict(fit, newdata = nd,
                                              summary = FALSE))
  expect_identical(conditional_effects(fit, newdata = nd, p = c(0.1, 0.9)),
                   conditional_effects(fit, newdata = nd,
                                       probs = c(0.1, 0.9)))
  # A fit to imputed data refuses them before any imputation is evaluated.
  mi <- structure(list(fits = list(fit, fit)), class = "mlumr_mi_fit")
  expect_error(conditional_effects(mi, newdata = nd, weight = "n"),
               "Unused argument of conditional_effects(): `weight`.",
               fixed = TRUE)
})
