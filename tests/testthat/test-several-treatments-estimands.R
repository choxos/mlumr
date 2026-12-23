# Estimands of fits of the second shape: target populations, the R mirror of
# the program's standardized means, predict() and marginal_effects().

test_that("the R mirror reproduces the program's standardized means", {
  cases <- list(
    list("binomial", "study"), list("binomial", "hierarchical"),
    list("normal", "study"), list("normal", "treatment", link = "log"),
    list("poisson", "study"), list("negbinomial", "hierarchical")
  )
  for (case in cases) {
    fit <- do.call(.estimand_fit, case)
    units <- .network_units(fit, if (case[[2]] == "hierarchical") "observed")
    for (p in fit$layout$populations$pop) {
      rows <- .target_rows(fit, p)
      for (j in seq_len(nrow(units))) {
        mirror <- .standardize_rows(fit, .unit_intercept(fit, units[j, ]),
                                    .group_slopes(fit, units$group[j]), rows)
        program <- .program_means(fit, units$mu[j], p)
        expect_identical(names(mirror), names(program))
        for (f in names(program)) {
          expect_equal(mirror[[f]], program[[f]], tolerance = 1e-12,
                       label = paste(case[[1]], case[[2]], p, j, f))
        }
      }
    }
  }
})

test_that("population selectors and study labels name the targets", {
  fit <- .estimand_fit("binomial", "study")
  pops <- fit$layout$populations
  targets <- function(p) .network_targets(fit, p, TRUE, NULL)$label
  expect_identical(targets("S4"), "S4")
  expect_identical(targets(c("S5", "S1")), c("S5", "S1"))
  expect_identical(targets(".ipd"), pops$label[pops$type == "ipd"])
  expect_identical(targets(".agd"), pops$label[pops$type == "agd"])
  expect_identical(targets(".all"), pops$label)
  expect_identical(targets(c(".ipd", "S1", "S2")), c("S1", "S3", "S2"))
  expect_identical(.network_targets(fit, "S1", TRUE, data.frame(x1 = 0)),
                   data.frame(label = "Target", pop = NA_integer_))
  expect_error(targets("S0"),
               "names no population of this fit: \"S0\". Name the target")
  expect_error(targets(1), "must be a character vector")
})

test_that("several populations and none named is refused with the choices", {
  fit <- .estimand_fit("binomial", "study")
  expect_error(
    .network_targets(fit, NULL, FALSE, NULL),
    paste0("several study populations and none is the target by default. ",
           "Name the target with `population`: a study population \\(S1, ",
           "S3, S2, S4, S5, S6\\), \"\\.ipd\""),
  )
  # One population needs no name.
  one <- list(layout = list(populations = data.frame(
    pop = 1L, label = "S1", study = "S1", type = "ipd", n = 10
  )))
  expect_identical(.network_targets(one, NULL, FALSE, NULL),
                   data.frame(label = "S1", pop = 1L))
  # A study labeled like a selector is refused only when that name is used.
  one$layout$populations$label <- ".all"
  expect_error(.network_targets(one, ".all", TRUE, NULL),
               "also a selector of `population`")
})

test_that("an aggregate target weights its rows as the program does", {
  fit <- .estimand_fit("poisson", "study")
  sd <- fit$stan_data
  p <- fit$layout$populations$pop[fit$layout$populations$label == "S2"]
  rows <- .target_rows(fit, p)
  k <- which(fit$layout$pop_agd == p)
  expect_identical(nrow(rows$x), length(k) * sd$n_int)
  expect_equal(sum(rows$w), 1)
  expect_equal(rows$x, matrix(sd$X_int[k, , ], ncol = sd$n_cov))
  # newdata rows are centered as the fit centered the covariates.
  nd <- data.frame(x1 = c(0, 1), x2 = c(1, 2))
  rows <- .target_rows(fit, NA, nd)
  expect_equal(rows$x, sweep(as.matrix(nd), 2, sd$cov_center))
  expect_equal(rows$w, c(0.5, 0.5))
})

# The centered covariates of a study population, computed from the data.
.pop_covariates <- function(fit, study) {
  covs <- fit$data$covariates
  ipd <- fit$data$ipd$data
  x <- as.matrix(ipd[ipd$.study == study, covs, drop = FALSE])
  sweep(x, 2, fit$stan_data$cov_center)
}

# beta[g, ] of a fit's draws, draws by covariates.
.slopes_of <- function(fit, g) {
  as.matrix(fit$draws[sprintf("beta[%d,%d]", g,
                              seq_along(fit$data$covariates))])
}

test_that("predict() gives each arm's program mean in each named population", {
  fit <- .estimand_fit("binomial", "study")
  pops <- fit$layout$populations
  mu <- fit$layout$mu
  out <- predict(fit, population = c("S2", "S4"))
  expect_s3_class(out, "mlumr_prediction")
  expect_identical(nrow(out), 2L * nrow(mu))
  expect_identical(out$study, rep(mu$study, 2))
  expect_identical(out$treatment, rep(mu$treatment, 2))
  expect_identical(out$population, rep(c("S2", "S4"), each = nrow(mu)))
  draws <- predict(fit, population = c("S2", "S4"), summary = FALSE)
  expect_identical(names(draws), out$variable)
  for (i in seq_len(nrow(out))) {
    a <- mu$mu[match(out$study[i], mu$study)]
    p <- pops$pop[match(out$population[i], pops$label)]
    expect_identical(draws[[i]], fit$draws[[sprintf("p_pop[%d,%d]", a, p)]])
    expect_equal(out$mean[i], mean(draws[[i]]))
  }
  expect_identical(out$variable[1], "p[S1 (A), S2]")
  link <- predict(fit, population = "S2", type = "link", summary = FALSE)
  expect_equal(unname(as.matrix(link)),
               unname(stats::qlogis(as.matrix(draws[seq_len(nrow(mu))]))),
               tolerance = 1e-10)
  # Selectors: every patient-level study, every study.
  ipd <- predict(fit, population = ".ipd")
  expect_identical(unique(ipd$population), pops$label[pops$type == "ipd"])
  expect_identical(nrow(predict(fit, population = ".all")),
                   nrow(mu) * nrow(pops))
})

test_that("predict() requires a named target when the fit has several", {
  fit <- .estimand_fit("poisson", "study")
  expect_error(predict(fit), "none is the target by default")
  expect_error(predict(fit, population = "both"),
               "names no population of this fit: \"both\"")
  expect_error(predict(fit, population = "S1", study_effect = "mean"),
               "applies to hierarchical intercepts; this fit has intercepts")
  expect_error(predict(fit, population = "S1", seed = 1),
               "`seed` sets the residuals of a new study")
  # newdata needs no population.
  expect_identical(unique(predict(fit, newdata = data.frame(x1 = 0, x2 = 0))
                          $population), "Target")
})

test_that("predict() standardizes intercepts to newdata as a hand computation", {
  for (family in c("binomial", "normal", "negbinomial")) {
    fit <- .estimand_fit(family, "treatment")
    nd <- data.frame(x1 = c(-1, 0.2, 1.5), x2 = c(0.3, -0.4, 0))
    x <- sweep(as.matrix(nd), 2, fit$stan_data$cov_center)
    draws <- predict(fit, newdata = nd, summary = FALSE)
    mu <- fit$layout$mu
    expect_identical(names(draws), sprintf(
      "%s[%s, Target]", get_family_config(family)$predict_prefix, mu$treatment
    ))
    inv <- switch(family, binomial = stats::plogis, normal = identity, exp)
    for (a in mu$mu) {
      eta <- fit$draws[[sprintf("mu[%d]", a)]] +
        .slopes_of(fit, mu$group[a]) %*% t(x)
      expect_equal(draws[[a]], rowMeans(inv(eta)), tolerance = 1e-12)
    }
  }
})

test_that("hierarchical predictions: typical study, observed arms, a new study", {
  fit <- .estimand_fit("binomial", "hierarchical")
  trt <- fit$data$treatments
  x <- .pop_covariates(fit, "S1")
  typical <- predict(fit, population = "S1", summary = FALSE)
  expect_identical(names(typical), sprintf("p[%s, S1]", trt$treatment))
  d <- fit$draws
  a <- d[["mu_0[1]"]] + cbind(0, d[["d_trt[1]"]], d[["d_trt[2]"]])
  for (k in trt$trt) {
    eta <- a[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(typical[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
  }
  summ <- predict(fit, population = "S1")
  expect_identical(summ$study_effect, rep("typical", 3))
  expect_true(all(is.na(summ$study)))

  observed <- predict(fit, population = "S1", study_effect = "observed",
                      summary = FALSE)
  expect_identical(ncol(observed), nrow(fit$layout$mu))
  expect_identical(observed[[2]], d[["p_pop[2,1]"]])

  # A new study: mu_0 + d_k + tau * u, with u drawn under the seed and the
  # session's stream left alone.
  set.seed(1)
  before <- .Random.seed
  new <- predict(fit, population = "S1", study_effect = "new", seed = 7,
                 summary = FALSE)
  expect_identical(.Random.seed, before)
  u <- withr::with_seed(7, matrix(stats::rnorm(nrow(d) * 3), nrow(d)))
  shared <- predict(fit, population = "S1", study_effect = "new_shared",
                    seed = 7, summary = FALSE)
  for (k in trt$trt) {
    eta <- a[, k] + d[["tau[1]"]] * u[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(new[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
    eta <- a[, k] + d[["tau[1]"]] * u[, 1] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(shared[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
  }
  expect_identical(predict(fit, population = "S1", study_effect = "new"),
                   predict(fit, population = "S1", study_effect = "new",
                           seed = 2026))
})

test_that("the mean over studies matches closed forms", {
  # Identity link: the mean over studies is the typical study.
  fit <- .estimand_fit("normal", "hierarchical")
  expect_equal(
    predict(fit, population = c("S1", "S2"), study_effect = "mean",
            summary = FALSE),
    predict(fit, population = c("S1", "S2"), summary = FALSE),
    tolerance = 1e-12, ignore_attr = TRUE
  )
  # Log link: the typical mean times exp(tau^2 / 2).
  fit <- .estimand_fit("poisson", "hierarchical")
  ratio <- predict(fit, population = "S2", study_effect = "mean",
                   summary = FALSE) /
    predict(fit, population = "S2", summary = FALSE)
  for (k in seq_along(ratio)) {
    expect_equal(ratio[[k]], exp(fit$draws[["tau[1]"]]^2 / 2),
                 tolerance = 1e-10)
  }
  # Probit link: E_u[pnorm(e + tau u)] = pnorm(e / sqrt(1 + tau^2)) per row.
  fit <- .estimand_fit("binomial", "hierarchical", link = "probit")
  x <- .pop_covariates(fit, "S3")
  d <- fit$draws
  a <- d[["mu_0[1]"]] + cbind(0, d[["d_trt[1]"]], d[["d_trt[2]"]])
  mean_over <- predict(fit, population = "S3", study_effect = "mean",
                       summary = FALSE)
  for (k in 1:3) {
    eta <- a[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(mean_over[[k]],
                 rowMeans(stats::pnorm(eta / sqrt(1 + d[["tau[1]"]]^2))),
                 tolerance = 1e-10)
  }
})

# The program's mean of intercept `a` in the population labeled `pop`.
.program_col <- function(fit, stem, a, pop) {
  p <- fit$layout$populations$pop[fit$layout$populations$label == pop]
  fit$draws[[sprintf("%s[%d,%d]", stem, a, p)]]
}

test_that("unpooled contrasts compare every A arm with every B arm", {
  fit <- .estimand_fit("binomial", "study")
  mu <- fit$layout$mu
  out <- marginal_effects(fit, population = "S2")
  draws <- marginal_effects(fit, population = "S2", summary = FALSE)
  expect_s3_class(out, "mlumr_marginal_effects")
  expect_identical(names(draws), out$variable)
  # 2 x 2 + 2 x 2 + 2 x 2 arm pairs for each of three effects.
  expect_identical(nrow(out), 3L * 12L)
  expect_identical(unique(out$effect), c("LOR", "RD", "RR"))
  expect_identical(out$variable[1], "lor[S1 (A) vs S3 (B), S2]")
  expect_null(attr(out, "weights"))
  logit <- function(a) {
    .program_col(fit, "log_p_pop", a, "S2") -
      .program_col(fit, "log_q_pop", a, "S2")
  }
  for (i in seq_len(nrow(out))) {
    a <- mu$mu[mu$study == out$study_a[i]]
    b <- mu$mu[mu$study == out$study_b[i]]
    pa <- .program_col(fit, "p_pop", a, "S2")
    pb <- .program_col(fit, "p_pop", b, "S2")
    expected <- switch(out$effect[i], LOR = logit(a) - logit(b),
                       RD = pa - pb, RR = pa / pb)
    expect_equal(draws[[i]], expected, tolerance = 1e-12)
    expect_identical(out$contrast[i], sprintf("%s (%s) vs %s (%s)",
                                              out$study_a[i],
                                              out$treatment_a[i],
                                              out$study_b[i],
                                              out$treatment_b[i]))
  }
  # Every pair of treatments, earlier against later.
  expect_identical(unique(paste(out$treatment_a, out$treatment_b)),
                   c("A B", "A C", "B C"))
})

test_that("pooled contrasts are the product form of the pair-weighted average", {
  fit <- .estimand_fit("binomial", "study")
  mu <- fit$layout$mu
  w <- c(S1 = 1, S2 = 3, S3 = 2, S4 = 2, S5 = 5, S6 = 1)
  pooled <- marginal_effects(fit, population = c("S1", "S5"),
                             pool = "treatment", weights = w,
                             summary = FALSE)
  each <- marginal_effects(fit, population = c("S1", "S5"), summary = FALSE)
  summ <- marginal_effects(fit, population = c("S1", "S5"),
                           pool = "treatment", weights = w)
  expect_identical(names(pooled), summ$variable)
  expect_identical(summ$averaged_on[summ$effect == "RR"],
                   rep("log probability", 6))
  expect_true(all(is.na(summ$study_a) & is.na(summ$study_b)))
  norm <- w / stats::ave(w, mu$treatment[match(names(w), mu$study)],
                         FUN = sum)
  expect_equal(attr(summ, "weights"),
               data.frame(treatment = mu$treatment, study = mu$study,
                          weight = unname(norm[mu$study])))
  log_scale <- c(LOR = identity, RD = identity, RR = log)
  for (eff in c("lor", "rd", "rr")) {
    for (pop in c("S1", "S5")) {
      for (pair in list(c("A", "B"), c("A", "C"), c("B", "C"))) {
        sa <- mu$study[mu$treatment == pair[1]]
        sb <- mu$study[mu$treatment == pair[2]]
        # Appendix B: sum over A arms j and B arms l of a_j b_l times the
        # contrast of the pair, on the effect's scale, draw by draw.
        double_sum <- 0
        for (j in sa) {
          for (l in sb) {
            v <- each[[sprintf("%s[%s (%s) vs %s (%s), %s]", eff, j, pair[1],
                               l, pair[2], pop)]]
            double_sum <- double_sum + norm[[j]] * norm[[l]] *
              log_scale[[toupper(eff)]](v)
          }
        }
        got <- pooled[[sprintf("%s[%s vs %s, %s]", eff, pair[1], pair[2],
                               pop)]]
        expect_equal(log_scale[[toupper(eff)]](got), double_sum,
                     tolerance = 1e-12)
      }
    }
  }
})

test_that("a pooled ratio is a weighted geometric mean, labeled as such", {
  fit <- .estimand_fit("binomial", "study", n_draws = 1L)
  # A arms at risks 0.10 and 0.80, B arms at 0.40, in population S1.
  risk <- c(`1` = 0.10, `3` = 0.80, `2` = 0.40, `4` = 0.40)
  for (a in names(risk)) {
    fit$draws[[sprintf("p_pop[%s,1]", a)]] <- risk[[a]]
    fit$draws[[sprintf("log_p_pop[%s,1]", a)]] <- log(risk[[a]])
    fit$draws[[sprintf("log_q_pop[%s,1]", a)]] <- log1p(-risk[[a]])
  }
  out <- marginal_effects(fit, population = "S1", pool = "treatment",
                          weights = c(S1 = 1, S2 = 1, S3 = 1, S4 = 1, S5 = 1,
                                      S6 = 1))
  ab <- out[out$contrast == "A vs B", ]
  expect_equal(ab$mean[ab$effect == "RD"], 0.05, tolerance = 1e-12)
  expect_equal(ab$mean[ab$effect == "RR"], sqrt(0.10 * 0.80) / 0.40,
               tolerance = 1e-12)
  expect_equal(ab$mean[ab$effect == "LOR"],
               mean(stats::qlogis(c(0.1, 0.8))) - stats::qlogis(0.4),
               tolerance = 1e-12)
  expect_identical(ab$averaged_on, c("log odds", "probability",
                                     "log probability"))
})

test_that("pooling weights are checked and normalized within treatment", {
  fit <- .estimand_fit("binomial", "study")
  mu <- fit$layout$mu
  me <- function(...) {
    marginal_effects(fit, population = "S1", effect = "rd", ...)
  }
  by_n <- me(pool = "treatment", weights = "n")
  expect_equal(attr(by_n, "weights")$weight,
               mu$n / stats::ave(mu$n, mu$trt, FUN = sum))
  named <- stats::setNames(mu$n, mu$study)
  expect_equal(me(pool = "treatment", weights = named), by_n)
  table <- data.frame(treatment = mu$treatment, study = mu$study,
                      weight = mu$n * 7)
  expect_equal(me(pool = "treatment", weights = table), by_n)
  expect_error(me(pool = "treatment"),
               "Pooling the arms of a treatment needs `weights`")
  expect_error(me(weights = "n"), "apply with pool = \"treatment\"")
  expect_error(me(pool = "treatment", weights = c(S1 = 1, S9 = 2)),
               "names studies this fit does not have: S9")
  expect_error(me(pool = "treatment", weights = named[-2]),
               "gives no weight for S3 \\(B\\)")
  expect_error(me(pool = "treatment", weights = replace(named, 1, -1)),
               "finite and nonnegative")
  expect_error(me(pool = "treatment", weights = replace(named, c("S1", "S2"), 0)),
               "The weights of A are all zero")
  expect_error(me(pool = "treatment", weights = c(named, S1 = 2)),
               "name each study once")
  expect_error(me(pool = "treatment", weights = table[c(1, 1:6), ]),
               "names an arm twice")
  expect_error(me(pool = "treatment", weights = cbind(table, weight = 1)),
               "Several columns of `weights` have the name `weight`",
               fixed = TRUE)
  expect_error(me(pool = "treatment", weights = list(1)), "must be \"n\"")
  # A factor or text column is refused, not read as its level codes.
  for (column in list(factor(table$weight), as.character(table$weight))) {
    coded <- table
    coded$weight <- column
    expect_error(me(pool = "treatment", weights = coded),
                 "The `weight` column of `weights` must be numeric",
                 fixed = TRUE)
  }
  # A treatment with one arm takes weight one; "n" needs every pooled size.
  units <- data.frame(treatment = c("A", "B", "B"), trt = c(1L, 2L, 2L),
                      study = c("S1", "S2", "S3"), n = c(NA, 10, 30),
                      label = c("S1 (A)", "S2 (B)", "S3 (B)"))
  expect_identical(.pool_weights(units, "n"), c(1, 0.25, 0.75))
  units$n[2] <- NA
  expect_error(.pool_weights(units, "n"),
               "number of patients of S2 \\(B\\) is not known")
  # Aggregate Poisson arms given without `outcome_n` cannot be pooled by "n";
  # the refusal names each of them.
  counts <- .estimand_fit("poisson", "study")
  expect_error(marginal_effects(counts, population = "S1", pool = "treatment",
                                weights = "n"),
               paste("The number of patients of S2 (A), S4 (B), S5 (C), S6 (C)",
                     "is not known"), fixed = TRUE)
  # Treatment intercepts have nothing to pool.
  trt <- .estimand_fit("binomial", "treatment")
  expect_error(marginal_effects(trt, population = "S1", pool = "treatment",
                                weights = "n"),
               "one value per treatment already")
})

test_that("count arms with known patient counts pool by them under weights = \"n\"", {
  # .sim_strata(): S1 and S3 have 150 patient rows each; the aggregate arms
  # have 60 + 180 (S2), 150 (S4), 120 (S5, B), 200 (S5, C) and 90 + 140 (S6)
  # patients, and the exposures of S2 (50, 260) are not proportional to them.
  n <- c(S1 = 150, S3 = 150, S2 = 240, S4 = 150, S5 = 120, S5 = 200,
         S6 = 230)
  trt <- c("A", "B", "A", "B", "B", "C", "C")
  expected <- unname(n / stats::ave(n, trt, FUN = sum))
  for (family in c("poisson", "negbinomial")) {
    fit <- .estimand_fit(family, "study",
                         sim = .sim_strata(family, outcome_n = TRUE))
    out <- marginal_effects(fit, population = "S1", pool = "treatment",
                            weights = "n")
    w <- attr(out, "weights")
    expect_identical(w$study, names(n))
    expect_identical(w$treatment, trt)
    expect_equal(w$weight, expected, tolerance = 1e-15)
    expect_identical(unique(out$averaged_on), "log rate")
    # The pooled rate ratio is exp of the weighted log rates of the arms of
    # A less those of B, draw by draw.
    pred <- predict(fit, population = "S1", summary = FALSE)
    score <- function(arms) {
      Reduce(`+`, lapply(arms, function(a) {
        expected[[a]] *
          log(pred[[sprintf("rate[%s (%s), S1]", names(n)[a], trt[a])]])
      }))
    }
    draws <- marginal_effects(fit, population = "S1", pool = "treatment",
                              weights = "n", summary = FALSE)
    expect_equal(draws[["rr[A vs B, S1]"]],
                 exp(score(which(trt == "A")) - score(which(trt == "B"))),
                 tolerance = 1e-12, label = family)
  }
  # Under rate_row_weights = "exposure" the counts set the pooling weights
  # only: the Stan data, the exposure weights of an aggregate target and the
  # predictions are as without them.
  with_n <- .estimand_fit("poisson", "study",
                          sim = .sim_strata("poisson", outcome_n = TRUE,
                                            weights = "exposure"))
  without <- .estimand_fit("poisson", "study", sim = .sim_strata("poisson"))
  expect_identical(with_n$stan_data, without$stan_data)
  pops <- with_n$layout$populations
  n_int <- with_n$stan_data$n_int
  expect_equal(.target_rows(with_n, pops$pop[pops$label == "S2"])$w,
               rep(c(50, 260) / 310, each = n_int) / n_int, tolerance = 1e-15)
  expect_identical(predict(with_n, population = ".all", summary = FALSE),
                   predict(without, population = ".all", summary = FALSE))
  # Under "patients", the default, they weigh the rows of a population too.
  patients <- .estimand_fit("poisson", "study",
                            sim = .sim_strata("poisson", outcome_n = TRUE))
  expect_equal(.target_rows(patients, pops$pop[pops$label == "S2"])$w,
               rep(c(60, 180) / 240, each = n_int) / n_int, tolerance = 1e-15)
})

test_that("count arms of unknown patient count are refused by weights = \"n\"", {
  # S6 comes from a second source without `outcome_n`; the arms with counts
  # are not named.
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", outcome_n = "partial"))
  expect_identical(is.na(fit$layout$mu$n), fit$layout$mu$study == "S6")
  expect_error(marginal_effects(fit, population = "S1", pool = "treatment",
                                weights = "n"),
               "The number of patients of S6 (C) is not known", fixed = TRUE)
  # set_agd() refuses a missing count, so an arm whose rows have only some
  # counts cannot be built from it; such an arm has no count.
  df <- data.frame(trt = c("A", "A", "B"), study = c("S2", "S2", "S4"),
                   n = c(60, NA, 120), r = 20, E = 100, x_mean = 0, x_sd = 1)
  agd <- function(d) {
    set_agd(d, "trt", family = "poisson", study = "study", outcome_n = "n",
            outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
            cov_sds = "x_sd")
  }
  expect_error(agd(df), "`outcome_n` must not contain NA values")
  src <- agd(transform(df, n = c(60, 180, 120)))
  src$data$.n[2] <- NA
  expect_identical(.source_arms(src, "agd", 1L)$arms$n, c(NA, 120))
})

test_that("standardized mean differences pool only over a common divisor", {
  fit <- .estimand_fit("normal", "study")
  me <- function(...) {
    marginal_effects(fit, population = "S1", summary = FALSE, ...)
  }
  md <- me(effect = "md")
  smd <- me(effect = "smd")
  expect_identical(attr(smd, "standardize_by"), "pooled")
  # By hand: shared slopes and the identity link give every arm the outcome
  # SD sqrt(sigma^2 + Var_x(x' beta)) in the population.
  x <- .pop_covariates(fit, "S1")
  lp <- .slopes_of(fit, 1L) %*% t(x)
  v <- rowMeans(lp^2) - rowMeans(lp)^2
  div <- sqrt(fit$draws$sigma^2 + v)
  for (i in seq_along(md)) {
    expect_equal(smd[[i]], md[[i]] / div, tolerance = 1e-10)
  }
  w <- c(S1 = 1, S2 = 2, S3 = 1, S4 = 1, S5 = 3, S6 = 1)
  pooled_md <- me(effect = "md", pool = "treatment", weights = w)
  pooled_smd <- me(effect = "smd", pool = "treatment", weights = w)
  for (i in seq_along(pooled_md)) {
    expect_equal(pooled_smd[[i]], pooled_md[[i]] / div, tolerance = 1e-10)
  }
  resid <- me(effect = "smd", pool = "treatment", weights = w,
              standardize_by = "residual")
  expect_equal(resid[[1]], pooled_md[[1]] / fit$draws$sigma)

  # Under the log link each arm's SD depends on its intercept.
  log_fit <- .estimand_fit("normal", "study", link = "log")
  expect_error(marginal_effects(log_fit, population = "S1", effect = "smd",
                                pool = "treatment", weights = w),
               "A pooled SMD needs one divisor")
  # At one profile the outcome SD of every arm is the residual SD.
  at_profile <- function(by) {
    suppressMessages(marginal_effects(
      log_fit, newdata = data.frame(x1 = c(0.2, 0.2), x2 = c(-0.1, -0.1)),
      effect = "smd", pool = "treatment", weights = w, standardize_by = by
    ))
  }
  expect_equal(at_profile("pooled")$mean, at_profile("residual")$mean,
               tolerance = 1e-14)
  expect_no_error(marginal_effects(log_fit, population = "S1", effect = "smd",
                                   pool = "treatment", weights = w,
                                   standardize_by = "residual"))
  unpooled <- marginal_effects(log_fit, population = "S1", effect = "smd")
  expect_true(all(is.finite(unpooled$mean)))
})

# A normal fit under the log link with arms S1 (A), S2 (A) and S3 (B) in one
# population of one patient at x = 0, whose program means have the logs
# `log_mean`; with zero slopes the outcome SD of every arm is `sigma`.
.log_mean_fit <- function(log_mean, sigma = 2) {
  draws <- as.data.frame(c(
    stats::setNames(as.list(exp(log_mean)), sprintf("y_pop[%d,1]", 1:3)),
    stats::setNames(as.list(log_mean), sprintf("link_y_pop[%d,1]", 1:3)),
    stats::setNames(as.list(log_mean), sprintf("mu[%d]", 1:3)),
    list(`beta[1,1]` = 0, sigma = sigma)
  ), check.names = FALSE)
  structure(list(
    draws = draws, family = "normal", link = "log",
    stan_data = list(n_cov = 1L, X_ipd = matrix(0, 1, 1)),
    data = list(arms = data.frame(arm = 1:3),
                treatments = data.frame(trt = 1:2, treatment = c("A", "B"))),
    layout = list(
      intercepts = "study", hierarchical = FALSE, pop_ipd = 1L,
      mu = data.frame(mu = 1:3, treatment = c("A", "A", "B"),
                      trt = c(1L, 1L, 2L), study = c("S1", "S2", "S3"),
                      group = 1L, n = 10),
      populations = data.frame(pop = 1L, label = "S1", study = "S1",
                               type = "ipd", n = 10)
    )
  ), class = c("mlumr_fit", "list"))
}

test_that("mean differences under the log link cancel on the log scale", {
  # Every mean overflows to Inf; their differences do not.
  fit <- .log_mean_fit(c(710, 709.998, 709.9999))
  expect_true(all(is.infinite(unlist(fit$draws[sprintf("y_pop[%d,1]", 1:3)]))))
  me <- function(...) {
    marginal_effects(fit, population = "S1", summary = FALSE, ...)
  }
  # The gaps between the logs are exact differences of doubles.
  up <- 710 - 709.9999
  down <- 709.9999 - 709.998
  expected <- c(exp(709.9999 + log(expm1(up))),
                -exp(709.998 + log(expm1(down))))
  md <- me(effect = "md")
  expect_equal(unname(unlist(md)), expected, tolerance = 1e-9)
  expect_equal(md[["md[S1 (A) vs S3 (B), S1]"]], 2.233883e304,
               tolerance = 1e-6)
  # The SMD divides that difference: by sigma, or by the outcome SDs, which
  # are sigma here.
  for (by in c("residual", "pooled")) {
    smd <- me(effect = "smd", standardize_by = by)
    expect_equal(unname(unlist(smd)), expected / 2, tolerance = 1e-9,
                 label = by)
  }
  # Pooled with equal weights: the mean of the A arms less the B arm.
  w <- c(S1 = 1, S2 = 1, S3 = 1)
  pooled_expected <- -exp(709.9999 + log(-(expm1(up) + expm1(-down)) / 2))
  pooled <- me(effect = "md", pool = "treatment", weights = w)
  expect_equal(pooled[["md[A vs B, S1]"]], pooled_expected, tolerance = 1e-8)
  pooled_smd <- me(effect = "smd", standardize_by = "residual",
                   pool = "treatment", weights = w)
  expect_equal(pooled_smd[["smd[A vs B, S1]"]], pooled_expected / 2,
               tolerance = 1e-8)
})

test_that("a log-link SMD in a target survives an overflowing difference", {
  # S1 (A) has log means near -711, S3 (B) log means 710 and 712, sigma 1:
  # in units of exp(711) the SMD is -sqrt(2) (1 + exp(-2)) / (1 - exp(-2)).
  fit <- .estimand_fit("normal", "study", link = "log", n_draws = 1)
  fit$draws[["mu[1]"]] <- -711
  fit$draws[["mu[2]"]] <- 711
  fit$draws[["beta[1,1]"]] <- 1
  fit$draws[["beta[1,2]"]] <- 0
  fit$draws$sigma <- 1
  nd <- data.frame(x1 = fit$stan_data$cov_center[["x1"]] + c(-1, 1), x2 = 0)
  me <- function(...) {
    marginal_effects(fit, newdata = nd, summary = FALSE, ...)
  }
  cell <- "S1 (A) vs S3 (B), Target]"
  expect_identical(me(effect = "md")[[paste0("md[", cell)]], -Inf)
  expect_equal(me(effect = "smd")[[paste0("smd[", cell)]],
               -sqrt(2) * (1 + exp(-2)) / (1 - exp(-2)), tolerance = 1e-12)
})

test_that("a weighted log mean ignores the columns of weight zero", {
  # A column of weight zero sets neither the shift nor the result.
  l <- rbind(c(1000, 0), c(-5, 2), c(Inf, 0.5))
  expect_identical(.log_wmean_exp_rows(l, c(0, 1)), c(0, 2, 0.5))
  # A log mean of -Inf with a positive weight adds nothing to the mean.
  expect_equal(.log_wmean_exp_rows(rbind(c(-Inf, 0), c(-Inf, -Inf)),
                                   c(0.5, 0.5)), c(log(0.5), -Inf))
  # Positive weights give the shifted mean of every column, bit for bit.
  withr::local_seed(2026)
  l <- matrix(stats::rnorm(40, 0, 5), 8)
  w <- stats::runif(5)
  w <- w / sum(w)
  m <- apply(l, 1L, max)
  expect_identical(.log_wmean_exp_rows(l, w),
                   m + log(as.vector(exp(l - m) %*% w)))
  # Weights with no mean are refused, as the two-treatment helper refuses
  # them.
  for (bad in list(c(0, 0), c(NA, 1), c(-1, 2))) {
    expect_error(.log_wmean_exp_rows(rbind(c(0, 1)), bad),
                 "`weights` must be finite, non-negative")
  }
})

test_that("an arm pooled with weight zero does not change the contrast", {
  fit <- .log_mean_fit(c(1000, 0, 0.5))
  w <- c(S1 = 0, S2 = 1, S3 = 1)
  pooled <- marginal_effects(fit, population = "S1", effect = "md",
                             pool = "treatment", weights = w,
                             summary = FALSE)
  expect_equal(pooled[["md[A vs B, S1]"]], 1 - exp(0.5), tolerance = 1e-14)
  smd <- marginal_effects(fit, population = "S1", effect = "smd",
                          standardize_by = "residual", pool = "treatment",
                          weights = data.frame(treatment = c("A", "A", "B"),
                                               study = c("S1", "S2", "S3"),
                                               weight = c(0, 3, 1)),
                          summary = FALSE)
  expect_equal(smd[["smd[A vs B, S1]"]], (1 - exp(0.5)) / 2,
               tolerance = 1e-14)
  # A log odds ratio pooled over an arm of weight zero whose risk is one.
  risk <- c(1, 0.4, 0.2)
  draws <- as.data.frame(c(
    stats::setNames(as.list(risk), sprintf("p_pop[%d,1]", 1:3)),
    stats::setNames(as.list(log(risk)), sprintf("log_p_pop[%d,1]", 1:3)),
    stats::setNames(as.list(log1p(-risk)), sprintf("log_q_pop[%d,1]", 1:3))
  ), check.names = FALSE)
  binary <- fit
  binary$draws <- draws
  binary$family <- "binomial"
  binary$link <- "logit"
  lor <- marginal_effects(binary, population = "S1", effect = "lor",
                          pool = "treatment", weights = w, summary = FALSE)
  expect_equal(lor[["lor[A vs B, S1]"]],
               stats::qlogis(0.4) - stats::qlogis(0.2), tolerance = 1e-14)
})

test_that("differences of means match the two-treatment formula to the bit", {
  nd <- data.frame(x1 = c(-0.5, 0.2, 1.1), x2 = c(0.3, -0.4, 0))
  cases <- list(normal = list(eff = "md", args = list(link = "log")),
                binomial = list(eff = "rd", args = list()))
  for (family in names(cases)) {
    eff <- cases[[family]]$eff
    fit <- do.call(.estimand_fit, c(list(family, "treatment"),
                                    cases[[family]]$args))
    out <- marginal_effects(fit, newdata = nd, effect = eff, summary = FALSE)
    # The log means the estimand keeps, through the formula of the
    # two-treatment path.
    rows <- .target_rows(fit, NA_integer_, nd)
    units <- .network_units(fit)
    log_mean <- function(j) {
      .standardize_rows(fit, .unit_intercept(fit, units[j, ]),
                        .group_slopes(fit, units$group[j]), rows)$log
    }
    expect_identical(out[[sprintf("%s[A vs C, Target]", eff)]],
                     .exp_difference_logs(log_mean(1L), log_mean(3L)),
                     label = family)
    # And the two-treatment path itself, given the same parameters.
    d <- fit$draws
    classic <- fit
    classic$model <- "spfa"
    classic$draws$mu_index <- d[["mu[1]"]]
    classic$draws$mu_comparator <- d[["mu[3]"]]
    classic$draws[["beta[1]"]] <- d[["beta[1,1]"]]
    classic$draws[["beta[2]"]] <- d[["beta[1,2]"]]
    two <- .marginal_effects_target(classic, nd, eff, FALSE,
                                    c(0.025, 0.975))
    expect_equal(out[[sprintf("%s[A vs C, Target]", eff)]], two[[1]],
                 tolerance = 1e-12)
  }
})

test_that("treatment intercepts give one contrast per pair; counts a rate ratio", {
  fit <- .estimand_fit("negbinomial", "treatment")
  draws <- marginal_effects(fit, newdata = data.frame(x1 = c(0, 1), x2 = 0),
                            summary = FALSE)
  expect_identical(names(draws), c("rr[A vs B, Target]", "rr[A vs C, Target]",
                                   "rr[B vs C, Target]"))
  pred <- predict(fit, newdata = data.frame(x1 = c(0, 1), x2 = 0),
                  summary = FALSE)
  expect_equal(draws[[2]], pred[[1]] / pred[[3]], tolerance = 1e-12)
  expect_error(marginal_effects(fit, effect = "lor", population = "S1"),
               "For negbinomial family, `effect` must be one of: all, rr")
})

test_that("two treatments give one contrast, the first against the second", {
  sim <- .sim_two_treatments()
  for (intercepts in c("treatment", "study")) {
    fit <- .estimand_fit("binomial", intercepts, sim = sim)
    out <- marginal_effects(fit, population = "S3", effect = "lor",
                            summary = FALSE)
    mu <- fit$layout$mu
    b <- mu$mu[mu$treatment == "B"]
    logit <- function(a) {
      .program_col(fit, "log_p_pop", a, "S3") -
        .program_col(fit, "log_q_pop", a, "S3")
    }
    expect_identical(ncol(out), sum(mu$treatment == "A"))
    for (k in seq_along(out)) {
      a <- mu$mu[mu$treatment == "A"][k]
      expect_equal(out[[k]], logit(a) - logit(b), tolerance = 1e-12)
    }
  }
})

test_that("hierarchical contrasts follow study_effect", {
  fit <- .estimand_fit("binomial", "hierarchical")
  pred <- predict(fit, population = "S2", summary = FALSE)
  rd <- marginal_effects(fit, population = "S2", effect = "rd",
                         summary = FALSE)
  expect_identical(names(rd), c("rd[A vs B, S2]", "rd[A vs C, S2]",
                                "rd[B vs C, S2]"))
  expect_equal(rd[[3]], pred[[2]] - pred[[3]], tolerance = 1e-12)
  pred <- predict(fit, population = "S2", study_effect = "mean",
                  summary = FALSE)
  rr <- marginal_effects(fit, population = "S2", effect = "rr",
                         study_effect = "mean", summary = FALSE)
  expect_equal(rr[[1]], pred[[1]] / pred[[2]], tolerance = 1e-12)
  observed <- marginal_effects(fit, population = "S2", effect = "rd",
                               study_effect = "observed", pool = "treatment",
                               weights = "n")
  expect_identical(observed$study_effect, rep("observed", 3))
  expect_error(marginal_effects(fit, population = "S2", pool = "treatment",
                                weights = "n"),
               "one value per treatment already")
  expect_error(marginal_effects(fit, population = "S2", study_effect = "new"),
               "A new study is a prediction")
  normal <- .estimand_fit("normal", "hierarchical")
  expect_error(marginal_effects(normal, population = "S2", effect = "smd",
                                study_effect = "mean"),
               "takes standardize_by = \"residual\"")
  expect_no_error(marginal_effects(normal, population = "S2", effect = "smd",
                                   study_effect = "mean",
                                   standardize_by = "residual"))
})

test_that("print() of a fit of the second shape names the estimands it takes", {
  printed <- utils::capture.output(print(.estimand_fit("binomial", "study")))
  expect_true(any(grepl("predict() and marginal_effects() standardize",
                        printed, fixed = TRUE)))
  expect_false(any(grepl("later version", printed, fixed = TRUE)))
})

test_that("results of the second shape print and plot one row per arm or contrast", {
  fit <- .estimand_fit("binomial", "study")
  pred <- predict(fit, population = c("S1", "S2"))
  p <- plot(pred)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_identical(nrow(built$data[[1]]), nrow(pred))
  expect_setequal(levels(p$data$.arm), sprintf("%s (%s)", fit$layout$mu$study,
                                               fit$layout$mu$treatment))
  me <- marginal_effects(fit, population = c("S1", "S2"), effect = "rr",
                         pool = "treatment", weights = "n")
  p <- plot(me)
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$contrast), c("A vs B", "A vs C", "B vs C"))
  expect_identical(nrow(ggplot2::ggplot_build(p)$data[[3]]), nrow(me))
  # The forest of a data frame takes one effect of the result, row by row.
  forest <- mlumr_forest(me[me$population == "S1", ])
  axis <- ggplot2::ggplot_build(forest)$layout$panel_params[[1L]]$y
  expect_identical(rev(as.character(axis$get_labels())),
                   me$variable[me$population == "S1"])
  printed <- utils::capture.output(print(me))
  expect_true(any(grepl("Pooling weights, normalized within each treatment",
                        printed, fixed = TRUE)))
  expect_identical(utils::tail(printed, 7),
                   utils::capture.output(print(attr(me, "weights"),
                                               row.names = FALSE)))
  # Unpooled contrasts in one population are drawn on one axis.
  one <- marginal_effects(fit, population = "S1", effect = "rd")
  expect_identical(nrow(ggplot2::ggplot_build(plot(one))$data[[3]]),
                   nrow(one))
  expect_false(any(grepl("Pooling weights", utils::capture.output(print(one)))))
  hier <- .estimand_fit("normal", "hierarchical")
  expect_s3_class(plot(predict(hier, population = ".ipd")), "ggplot")
  expect_s3_class(summary(marginal_effects(hier, population = "S1")),
                  "table")
})

test_that("a fit to imputed data mixes the estimands of its imputations", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  for (intercepts in c("study", "hierarchical")) {
    mi <- suppressWarnings(.several_fit(
      .several_imputed(), model = "spfa", intercepts = intercepts,
      prior_het = if (intercepts == "hierarchical") prior_normal(0, 0.5)
    ))
    expect_s3_class(mi, "mlumr_mi_fit")
    # A missing target is refused as other arguments of an estimand of an
    # imputed fit are, in the words of imputation 1.
    for (estimand in list(predict, marginal_effects)) {
      expect_error(estimand(mi), paste0(
        "^Imputation 1 of 2: This fit has several study populations and ",
        "none is the target by default"
      ))
    }
    mi$fits <- lapply(seq_along(mi$fits), function(k) {
      .estimand_draws(mi$fits[[k]], n_draws = 15L, seed = 2026 + k)
    })
    pool <- if (intercepts == "study") "treatment" else "none"
    calls <- list(
      function(f, ...) predict(f, population = c("S1", "S4"), ...),
      function(f, ...) {
        marginal_effects(f, population = "S2", pool = pool,
                         weights = if (pool == "treatment") "n", ...)
      }
    )
    if (intercepts == "hierarchical") {
      calls <- c(calls, lapply(c("mean", "new"), function(effect) {
        function(f, ...) {
          args <- list(f, population = "S1", study_effect = effect, ...)
          if (effect == "new") args$seed <- 7
          do.call(predict, args)
        }
      }))
    }
    for (call in calls) {
      per <- lapply(mi$fits, call, summary = FALSE)
      mixed <- call(mi, summary = FALSE)
      expect_equal(mixed, do.call(rbind, per), ignore_attr = TRUE)
      expect_identical(attr(mixed, "imputation"), rep(1:2, each = 15L))
      expect_identical(attr(mixed, "weights"), attr(per[[1]], "weights"))
      summ <- call(mi)
      expect_identical(summ$variable, names(mixed))
      expect_equal(summ$mean, unname(colMeans(mixed)))
      means <- sapply(per, colMeans)
      expect_equal(summ$between_var, unname(apply(means, 1, stats::var)))
      if (pool == "treatment" && inherits(summ, "mlumr_marginal_effects")) {
        expect_identical(attr(summ, "weights"), attr(per[[1]], "weights"))
        expect_equal(sum(attr(summ, "weights")$weight),
                     nrow(mi$fits[[1]]$data$treatments))
      }
    }
  }
})

test_that("every pair of K treatments is compared once, for K = 2 to 6", {
  for (k in 2:6) {
    trt <- LETTERS[seq_len(k)]
    risk <- seq(0.2, 0.6, length.out = k)
    draws <- as.data.frame(c(
      stats::setNames(as.list(risk), sprintf("p_pop[%d,1]", seq_len(k))),
      stats::setNames(as.list(log(risk)), sprintf("log_p_pop[%d,1]",
                                                  seq_len(k))),
      stats::setNames(as.list(log1p(-risk)), sprintf("log_q_pop[%d,1]",
                                                     seq_len(k)))
    ), check.names = FALSE)
    fit <- structure(list(
      draws = draws, family = "binomial", link = "logit",
      data = list(arms = data.frame(arm = seq_len(k)),
                  treatments = data.frame(trt = seq_len(k), treatment = trt)),
      layout = list(
        intercepts = "study", hierarchical = FALSE,
        mu = data.frame(mu = seq_len(k), treatment = trt, trt = seq_len(k),
                        study = "S1", group = 1L, n = 10),
        populations = data.frame(pop = 1L, label = "S1", study = "S1",
                                 type = "ipd", n = 10)
      )
    ), class = c("mlumr_fit", "list"))
    out <- marginal_effects(fit, effect = "rd", summary = FALSE)
    pairs <- utils::combn(seq_len(k), 2L)
    expect_identical(names(out), sprintf(
      "rd[S1 (%s) vs S1 (%s), S1]", trt[pairs[1, ]], trt[pairs[2, ]]
    ))
    expect_equal(unname(unlist(out)), risk[pairs[1, ]] - risk[pairs[2, ]])
  }
})

# The program's mean of each intercept in each study population against the
# R mirror, for the cases a fixture builds.
.expect_mirror <- function(fit, label) {
  hier <- isTRUE(fit$layout$hierarchical)
  units <- .network_units(fit, if (hier) "observed")
  for (p in fit$layout$populations$pop) {
    rows <- .target_rows(fit, p)
    for (j in seq_len(nrow(units))) {
      mirror <- .standardize_rows(fit, .unit_intercept(fit, units[j, ]),
                                  .group_slopes(fit, units$group[j]), rows)
      program <- .program_means(fit, units$mu[j], p)
      for (f in names(program)) {
        expect_equal(mirror[[f]], program[[f]], tolerance = 1e-12,
                     label = paste(label, p, j, f))
      }
    }
  }
}

.two_classes <- c(A = "k1", B = "k2", C = "k2")

test_that("the R mirror holds with slope groups and aggregate strata", {
  for (intercepts in c("study", "hierarchical")) {
    fit <- .estimand_fit("binomial", intercepts, model = "relaxed",
                         relax = "x1", slope_class = .two_classes)
    expect_identical(sort(unique(fit$layout$mu$group)), 1:2)
    .expect_mirror(fit, paste("relaxed", intercepts))
  }
  # S2 and S6 have two rows each, of unequal sizes and exposures, and S5 has
  # the rows of two arms; Poisson rows without sizes are weighted by
  # exposure, negative binomial rows by their patients.
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    sim <- .sim_strata(family)
    fit <- .estimand_fit(family, "study", sim = sim)
    expect_identical(as.vector(table(fit$layout$pop_agd)), c(2L, 1L, 2L, 2L))
    .expect_mirror(fit, family)
  }
  fit <- .estimand_fit("normal", "hierarchical", model = "relaxed",
                       relax = "x1", slope_class = .two_classes,
                       sim = .sim_strata("normal"))
  .expect_mirror(fit, "normal hierarchical strata")
  # Count rows under either declaration, and the hierarchical intercepts,
  # whose estimands the R mirror recomputes.
  for (family in c("poisson", "negbinomial")) {
    for (weights in c("patients", "exposure")) {
      sim <- .sim_strata(family, outcome_n = TRUE, weights = weights)
      for (intercepts in c("study", "hierarchical")) {
        # C's strata rows of one intercept cannot determine its two slopes
        # together; the mirror of the estimands is tested, not the slopes.
        fit <- .estimand_fit(family, intercepts, model = "relaxed", sim = sim,
                             allow_unidentified = "set")
        sd <- fit$stan_data
        expect_identical(as.numeric(sd$agd_target_weight),
                         as.numeric(if (weights == "patients") {
                           sim$data$agd$data$.n
                         } else {
                           sd$E_agd
                         }))
        .expect_mirror(fit, paste(family, weights, intercepts))
      }
    }
  }
})

test_that("the R mirror weighs normal rows given as strata by their counts", {
  sim <- .sim_strata("normal", strata = TRUE)
  expect_identical(sim$data$integration_counts[c(1L, 6L), 1:3],
                   rbind(c(10L, 30L, 20L), c(50L, 25L, 15L)))
  for (intercepts in c("study", "hierarchical")) {
    fit <- .estimand_fit("normal", intercepts, model = "relaxed",
                         relax = "x1", sim = sim)
    expect_identical(fit$stan_data$weighted, 1L)
    .expect_mirror(fit, paste("normal strata", intercepts))
  }
  fit <- .estimand_fit("normal", "study", sim = sim, link = "log")
  .expect_mirror(fit, "normal strata log")
  # The program's own aggregate log likelihood of a stratified row: the
  # normal density at the count-weighted mean of its points.
  sd <- fit$stan_data
  d <- fit$draws
  for (k in c(1L, 6L)) {
    x <- matrix(sd$X_int[k, , ], ncol = sd$n_cov)
    w <- sd$c_int[k, ] / sum(sd$c_int[k, ])
    a <- sd$mu_agd[k]
    g <- sd$slope_of_mu[a]
    b <- as.matrix(d[sprintf("beta[%d,%d]", g, seq_len(sd$n_cov))])
    eta <- d[[sprintf("mu[%d]", a)]] + b %*% t(x)
    m <- as.vector(exp(eta) %*% w)
    expect_equal(d[[sprintf("log_lik_agd[%d]", k)]],
                 stats::dnorm(sd$y_agd[k], m, sd$se_agd[k], log = TRUE),
                 tolerance = 1e-12, label = paste("log_lik_agd", k))
  }
})

test_that("a typical study of a treatment uses its slope group", {
  fit <- .estimand_fit("binomial", "hierarchical", model = "relaxed",
                       relax = "x1", slope_class = .two_classes)
  pred <- predict(fit, population = "S1", summary = FALSE)
  x <- .pop_covariates(fit, "S1")
  d <- fit$draws
  for (k in 1:3) {
    a <- d[["mu_0[1]"]] + if (k > 1L) d[[sprintf("d_trt[%d]", k - 1L)]] else 0
    g <- if (k == 1L) 1L else 2L
    expected <- rowMeans(stats::plogis(a + .slopes_of(fit, g) %*% t(x)))
    expect_equal(pred[[k]], expected, tolerance = 1e-12)
  }
  # The two groups differ, so the check tells them apart.
  expect_false(isTRUE(all.equal(.slopes_of(fit, 1L), .slopes_of(fit, 2L))))
})

test_that("an SMD under the identity link divides by each pair's own SDs", {
  fit <- .estimand_fit("normal", "study", model = "relaxed", relax = "x1",
                       slope_class = .two_classes)
  x <- .pop_covariates(fit, "S1")
  sd_of <- function(g) {
    lp <- .slopes_of(fit, g) %*% t(x)
    sqrt(fit$draws$sigma^2 + rowMeans(lp^2) - rowMeans(lp)^2)
  }
  sd_a <- sd_of(1L)
  sd_b <- sd_of(2L)
  expect_true(all(abs(sd_a - sd_b) > 1e-6))
  divisor <- sqrt((sd_a^2 + sd_b^2) / 2)
  md <- marginal_effects(fit, population = "S1", effect = "md",
                         summary = FALSE)
  smd <- marginal_effects(fit, population = "S1", effect = "smd",
                          summary = FALSE)
  ab <- "smd[S1 (A) vs S3 (B), S1]"
  expect_equal(smd[[ab]], md[["md[S1 (A) vs S3 (B), S1]"]] / divisor,
               tolerance = 1e-10)
  # B and C share a group, so their SDs agree and pool to either one.
  bc <- "[S3 (B) vs S5 (C), S1]"
  expect_equal(smd[[paste0("smd", bc)]], md[[paste0("md", bc)]] / sd_b,
               tolerance = 1e-10)
  # Every A arm has sd_a and every B arm sd_b, so the pooled SMD has one
  # divisor and is the pooled MD over it.
  w <- c(S1 = 1, S2 = 2, S3 = 1, S4 = 3, S5 = 1, S6 = 1)
  pooled_md <- marginal_effects(fit, population = "S1", effect = "md",
                                pool = "treatment", weights = w,
                                summary = FALSE)
  pooled_smd <- marginal_effects(fit, population = "S1", effect = "smd",
                                 pool = "treatment", weights = w,
                                 summary = FALSE)
  expect_equal(pooled_smd[["smd[A vs B, S1]"]],
               pooled_md[["md[A vs B, S1]"]] / divisor, tolerance = 1e-10)
})

test_that("a study with arms of two treatments has one population and two arms", {
  fit <- .estimand_fit("binomial", "study", sim = .sim_strata())
  pops <- fit$layout$populations
  expect_identical(sum(pops$label == "S5"), 1L)
  pred <- predict(fit, population = "S5")
  expect_identical(anyDuplicated(pred$variable), 0L)
  expect_true(all(c("p[S5 (B), S5]", "p[S5 (C), S5]") %in% pred$variable))
  p <- plot(pred)
  expect_identical(nlevels(p$data$.arm), nrow(pred))
  expect_identical(nrow(ggplot2::ggplot_build(p)$data[[1]]), nrow(pred))
  # Both arms of S5 are standardized over the same rows: the rows of S5.
  p5 <- pops$pop[pops$label == "S5"]
  mu <- fit$layout$mu
  for (a in mu$mu[mu$study == "S5"]) {
    expect_equal(pred$mean[pred$variable == sprintf("p[S5 (%s), S5]",
                                                    mu$treatment[a])],
                 mean(.program_col(fit, "p_pop", a, "S5")))
  }
  expect_equal(.target_rows(fit, p5)$x,
               do.call(rbind, lapply(which(fit$layout$pop_agd == p5),
                                     function(k) fit$stan_data$X_int[k, , ])),
               ignore_attr = TRUE)
  me <- marginal_effects(fit, population = "S5", effect = "rd",
                         summary = FALSE)
  pb <- .program_col(fit, "p_pop", mu$mu[mu$study == "S5" &
                                           mu$treatment == "B"], "S5")
  pc <- .program_col(fit, "p_pop", mu$mu[mu$study == "S5" &
                                           mu$treatment == "C"], "S5")
  expect_equal(me[["rd[S5 (B) vs S5 (C), S5]"]], pb - pc, tolerance = 1e-12)
  # A table of weights gives the two arms of S5 different weights; a weight
  # named by study gives both the same one.
  table <- data.frame(treatment = mu$treatment, study = mu$study,
                      weight = c(1, 1, 1, 1, 1, 3, 1))
  pooled <- marginal_effects(fit, population = "S5", effect = "rd",
                             pool = "treatment", weights = table,
                             summary = FALSE)
  w <- attr(pooled, "weights")
  expect_identical(w$weight, c(0.5, 1 / 3, 0.5, 1 / 3, 1 / 3, 0.75, 0.25))
  score <- function(trt) {
    Reduce(`+`, lapply(which(mu$treatment == trt), function(i) {
      w$weight[i] * .program_col(fit, "p_pop", mu$mu[i], "S5")
    }))
  }
  expect_equal(pooled[["rd[B vs C, S5]"]], score("B") - score("C"),
               tolerance = 1e-12)
  named <- marginal_effects(fit, population = "S5", effect = "rd",
                            pool = "treatment",
                            weights = c(S1 = 1, S2 = 1, S3 = 1, S4 = 1,
                                        S5 = 2, S6 = 1))
  expect_identical(attr(named, "weights")$weight[5:6], c(0.5, 2 / 3))
})

test_that("the mean over studies is accurate where it has no closed form", {
  # Logit and cloglog, at between-study SDs to 20 and far into both tails:
  # the mean and both log tails against integrate() per draw, to a relative
  # 1e-9.
  for (link in c("logit", "cloglog")) {
    fit <- .estimand_fit("binomial", "hierarchical", link = link,
                         n_draws = 6L)
    fit$draws[["tau[1]"]] <- c(0.2, 1, 5, 5, 10, 20)
    fit$draws[["mu_0[1]"]] <- c(0, -2, -8, 8, 3, -1)
    pred <- predict(fit, population = "S1", study_effect = "mean",
                    summary = FALSE)
    x <- .pop_covariates(fit, "S1")
    w <- rep(1 / nrow(x), nrow(x))
    inv <- switch(link, logit = stats::plogis,
                  cloglog = function(e) -expm1(-exp(e)))
    for (i in 1:6) {
      a <- fit$draws[["mu_0[1]"]][i]
      lp <- as.vector(x %*% .slopes_of(fit, 1L)[i, ])
      tau <- fit$draws[["tau[1]"]][i]
      exact <- stats::integrate(function(u) {
        vapply(u, function(v) sum(w * inv(a + tau * v + lp)), numeric(1)) *
          stats::dnorm(u)
      }, -Inf, Inf, rel.tol = 1e-12, abs.tol = 0)$value
      expect_equal(pred[[1]][i], exact, tolerance = 1e-9,
                   label = paste(link, i))
    }
  }
  # The nonevent tail of a cloglog row whose events are nearly certain is
  # held on the log scale: exp(-exp(eta)) of a typical study underflows.
  fit <- .estimand_fit("binomial", "hierarchical", link = "cloglog",
                       n_draws = 2L)
  rows <- list(x = matrix(0, 1L, ncol(.slopes_of(fit, 1L))), w = 1)
  zero <- matrix(0, 2L, ncol(rows$x))
  fit$draws[["tau[1]"]] <- c(0.2, 1)
  got <- .between_study_mean(fit, c(8, 20), zero, rows)
  for (i in 1:2) {
    tau <- fit$draws[["tau[1]"]][i]
    e <- c(8, 20)[i]
    # The log of integral exp(-exp(e + tau u)) phi(u) du, by integrate()
    # after taking out the peak.
    f <- function(u) -exp(e + tau * u) + stats::dnorm(u, log = TRUE)
    peak <- stats::optimize(f, c(-200, 50), maximum = TRUE)$objective
    rest <- stats::integrate(function(u) exp(f(u) - peak), -Inf, Inf,
                             rel.tol = 1e-12, abs.tol = 0)$value
    expect_equal(got$log_q[i], peak + log(rest), tolerance = 1e-9)
  }
})

# The log of E[t(eta + tau u)], u ~ N(0, 1), for the event (`event`) or the
# nonevent probability `t`, by a dense trapezoid sum of 400,001 nodes over
# the range where the integrand is within exp(-60) of its mode: an oracle
# that shares no step with the package's rule.
.dense_tail_log_mean <- function(link, event, eta, tau) {
  lt <- function(w) {
    if (link == "logit") {
      return(stats::plogis(if (event) w else -w, log.p = TRUE))
    }
    if (!event) return(-exp(w))
    ifelse(w < -30, w - exp(w) / 2, log(-expm1(-exp(w))))
  }
  if (tau == 0) return(lt(eta))
  g <- function(u) stats::dnorm(u, log = TRUE) + lt(eta + tau * u)
  span <- (abs(eta) + 60) / tau + tau + 20
  m <- suppressWarnings(stats::optimize(g, c(-span, span), maximum = TRUE,
                                        tol = 1e-12)$maximum)
  top <- g(m)
  drop <- function(u) max(g(u) - top, -1e10) + 60
  ends <- c(stats::uniroot(drop, c(m - 40, m), tol = 1e-12)$root,
            stats::uniroot(drop, c(m, m + 40), tol = 1e-12)$root)
  u <- seq(ends[[1L]], ends[[2L]], length.out = 400001L)
  # The step from the ends: u[2] - u[1] would lose digits to rounding.
  top + log(sum(exp(g(u) - top)) * (ends[[2L]] - ends[[1L]]) / 400000)
}

test_that("the mean over studies keeps the digits of the smaller probability", {
  # Every pair of a link, a linear predictor and a between-study SD, the SDs
  # of one predictor as draws of one call (from 0 and 1e-8 to 20): each
  # log tail against the oracle, to 1e-9 relative on the smaller of the two
  # probabilities. These include the event tail of the logit at -45 and SD
  # 4.2, the nonevent tail of the cloglog at 4.5 and SD 0.2, and the
  # cloglog at 12 and SD 0.05, whose nonevent integrand peaks at u = -90.
  taus <- c(0, 1e-8, 0.05, 0.2, 1, 4.2, 20)
  rows <- list(x = matrix(0, 1L, 1L), w = 1)
  for (link in c("logit", "cloglog")) {
    for (eta in c(-45, -12, -8, -4.5, 0, 4.5, 8, 12, 45)) {
      got <- .between_study_quadrature(
        list(family = "binomial", link = link), rep(eta, length(taus)),
        matrix(0, length(taus), 1L), rows, taus
      )
      for (j in seq_along(taus)) {
        p <- .dense_tail_log_mean(link, TRUE, eta, taus[j])
        q <- .dense_tail_log_mean(link, FALSE, eta, taus[j])
        info <- sprintf("%s, eta %g, tau %g", link, eta, taus[j])
        # Above 1e-300; below it, a log that is finite or -Inf.
        if (min(p, q) > log(1e-300)) {
          expect_lt(abs(expm1(got$log[j] - p)), 1e-9, label = info)
          expect_lt(abs(expm1(got$log_q[j] - q)), 1e-9, label = info)
        } else {
          expect_false(anyNA(c(got$log[j], got$log_q[j])), label = info)
        }
      }
    }
  }
  # Below 1e-300 the log is still kept: the cloglog at 12 and SD 0.05, where
  # the typical study's nonevent log is -exp(12), and at 1000 and SD 20,
  # where it is -Inf. Predictors no data give, and an SD of 4e-25 whose
  # mode lies at u = -1.8e22, return without an error.
  far <- .between_study_quadrature(
    list(family = "binomial", link = "cloglog"), c(1000, -1000, 12, 107.4),
    matrix(0, 4L, 1L), rows, c(20, 20, 0.05, 4e-25)
  )
  expect_identical(far$log[[1L]], 0)
  expect_equal(far$log_q[[1L]],
               .dense_tail_log_mean("cloglog", FALSE, 1000, 20),
               tolerance = 1e-12)
  expect_equal(far$log_q[[3L]],
               .dense_tail_log_mean("cloglog", FALSE, 12, 0.05),
               tolerance = 1e-12)
  expect_true(all(is.finite(far$log)) && all(far$log_q <= 0))
  logit <- .between_study_quadrature(
    list(family = "binomial", link = "logit"), c(1000, -1000),
    matrix(0, 2L, 1L), rows, c(0.05, 20)
  )
  expect_identical(logit$log_q[[1L]] < -900, TRUE)
  expect_identical(logit$log[[2L]] < -500, TRUE)
})

test_that("the mean over studies is certified where linear predictors stay within 800 and tau within 100", {
  rows <- list(x = matrix(0, 1L, 1L), w = 1)
  one <- function(link, eta, tau) {
    .between_study_quadrature(list(family = "binomial", link = link), eta,
                              matrix(0, length(eta), 1L), rows, tau)
  }
  # Inside the domain: tails whose integrand has a feature of width
  # 1 / (tau sigma) where the link saturates, which a step halved from 0.5
  # missed (errors 1.9e-3, 1.1e-3, 1.1e-3 and 6.4e-7), and the predictor
  # 1e-9 below the last, on the other side of the switch to the
  # small-tail rule.
  cases <- list(
    list("cloglog", TRUE, -797.6371138927454, 28),
    list("logit", TRUE, -799.5255317159351, 27.9),
    list("logit", FALSE, 799.5255317159351, 27.9),
    list("cloglog", FALSE, 273.70161716911144, 73.73946179363782),
    list("cloglog", FALSE, 273.70161716911144 - 1e-9, 73.73946179363782)
  )
  for (cs in cases) {
    m <- one(cs[[1L]], cs[[3L]], cs[[4L]])
    got <- if (cs[[2L]]) m$log else m$log_q
    ref <- .dense_tail_log_mean(cs[[1L]], cs[[2L]], cs[[3L]], cs[[4L]])
    expect_lt(abs(expm1(got - ref)), 1e-9,
              label = sprintf("%s, eta %.17g, tau %g", cs[[1L]], cs[[3L]],
                              cs[[4L]]))
  }
  # A draw's value does not depend on the other draws of the call.
  alone <- one("cloglog", -777.58216049153827, 28)
  both <- one("cloglog", c(-777.58216049153827, -100), c(28, 7))
  expect_identical(both$log[[1L]], alone$log)
  expect_identical(both$log_q[[1L]], alone$log_q)
  # Every SD lies at or below the upper end of its bucket, including those
  # whose logarithm rounds the bucket down.
  for (c0 in c(0.9 * pi, pi / 2)) {
    t0 <- c0 / sqrt(72)
    tau <- t0 * 1.25^(1:300)
    tau <- c(tau, tau * (1 + 2^-52), tau * (1 - 2^-52), 0, t0 / 2)
    expect_true(all(t0 * 1.25^.tau_bucket(tau, t0) >= tau))
  }
  # Outside the domain: a finite probability, without an error.
  set.seed(2026)
  for (link in c("logit", "cloglog")) {
    eta <- c(runif(50, -1e5, 1e5), -1e5, 1e5)
    tau <- c(exp(runif(50, log(1e-30), log(1e4))), 1e4, 1e-30)
    m <- one(link, eta, tau)
    expect_true(all(m$log <= 0 & m$log_q <= 0 & !is.na(m$log) &
                      !is.na(m$log_q)))
  }
  # An SD so small that sqrt(3) / tau overflows: the nonevent tail of the
  # cloglog at 5 is exp(-exp(5)).
  tiny <- one("cloglog", c(5, 5), c(1e-310, 5e-324))
  expect_equal(tiny$log_q, rep(-exp(5), 2L), tolerance = 1e-12)
  mixed <- one("cloglog",
               c(-299.54, -157.89, 747.45, -189.33, -119.91, -692.97, 625.26),
               c(4e-67, 1.2e-8, 5.4e-275, 9.2e-211, 4.8e-47, 8.1e-273, 1.9e-39))
  expect_true(all(mixed$log <= 0 & mixed$log_q <= 0 & !is.na(mixed$log) &
                    !is.na(mixed$log_q)))
})
