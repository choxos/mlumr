# The estimands of ordered fits: predict(), marginal_effects(),
# conditional_effects(), conditional_predict() and the ranks, read on the
# program's own draws at points of its unconstrained space (.om_gq_fit())
# and checked against R/ordered.R computed draw by draw (.om_mirror()).

.oe_units_mu <- function(fit, unit) {
  fit$draws[[sprintf("mu[%d]", unit)]]
}

.oe_beta <- function(fit, group = 1L) {
  as.matrix(fit$draws[sprintf("beta[%d,%d]", group,
                              seq_len(fit$stan_data$n_cov))])
}

# The draws of a reader's columns, as a matrix in the order of `variables`.
.oe_cols <- function(draws, variables) {
  unname(as.matrix(draws[variables]))
}

test_that("the program's population estimands equal R/ordered.R on its draws", {
  skip_if_not_installed("rstan")
  for (link in c("logit", "probit", "cloglog")) {
    fit <- .om_gq_fit(.om_data(), model = "relaxed", intercepts = "treatment",
                      cutpoints = "treatment", link = link, S = 25)
    lay <- fit$layout
    for (pop in seq_len(lay$n_pop)) {
      rows <- .om_population_rows(fit, pop)
      for (a in seq_len(lay$n_mu)) {
        trt <- lay$mu$trt[[a]]
        ref <- .om_mirror(fit, .oe_units_mu(fit, a),
                          .oe_beta(fit, lay$mu$group[[a]]), trt, rows$x,
                          rows$w)
        prog <- .ordered_program_means(fit, a, pop)
        expect_equal(prog$log_mass, ref, tolerance = 1e-10,
                     label = paste(link, pop, a))
        # The reader's R path gives the same, from the same rows.
        r <- .ordered_standardize_draws(
          fit, .oe_units_mu(fit, a), .oe_beta(fit, lay$mu$group[[a]]),
          list(x = rows$x, w = rows$w / sum(rows$w)),
          .ordered_cut_draws(fit, trt)
        )
        expect_equal(r$log_mass, ref, tolerance = 1e-10,
                     label = paste(link, pop, a, "R path"))
        expect_equal(r$log_exceed, prog$log_exceed, tolerance = 1e-10)
        expect_equal(r$log_below, prog$log_below, tolerance = 1e-10)
      }
    }
  }
})

test_that("predict() reads categories, exceedances and links as R/ordered.R", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    link = "probit", S = 25)
  nd <- data.frame(x = c(-1, 0.3, 2))
  rows <- .conditional_profiles(fit, nd)$X
  ref <- lapply(1:3, function(a) {
    .om_mirror(fit, .oe_units_mu(fit, a), .oe_beta(fit), 1L, rows, c(1, 1, 1))
  })
  trt <- fit$data$treatments$treatment
  cats <- .om_cats
  cuts <- .ordered_cut_labels(cats)
  resp <- predict(fit, newdata = nd, summary = FALSE)
  cum <- predict(fit, newdata = nd, type = "cumulative", summary = FALSE)
  lnk <- predict(fit, newdata = nd, type = "link", summary = FALSE)
  for (a in 1:3) {
    v <- sprintf("p[%s, Target, %s]", trt[[a]], cats)
    expect_equal(.oe_cols(resp, v), exp(ref[[a]]), tolerance = 1e-10)
    q <- t(apply(exp(ref[[a]]), 1L, function(p) rev(cumsum(rev(p)))[-1L]))
    v <- sprintf("p[%s, Target, %s]", trt[[a]], cuts)
    expect_equal(.oe_cols(cum, v), q, tolerance = 1e-10)
    expect_equal(.oe_cols(lnk, v), stats::qnorm(q), tolerance = 1e-8)
  }
  tab <- predict(fit, newdata = nd, type = "cumulative")
  expect_identical(unique(tab$cut), cuts)
  expect_true(all(is.na(tab$category)))
  expect_identical(attr(tab, "ptype"), "cumulative")
  expect_identical(names(tab)[1:6], c("variable", "study", "treatment",
                                      "population", "cut", "category"))
})

test_that("categories are probabilities and exceedances fall, every option", {
  skip_if_not_installed("rstan")
  for (link in c("logit", "probit", "cloglog")) {
    fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "hierarchical",
                      link = link, prior_het = prior_normal(0, 1), S = 25,
                      sd = 1.5)
    # Some large between-study SDs and extreme intercepts, where the
    # quadrature refines small tails.
    fit$draws[["tau[1]"]][1:5] <- c(0.01, 3, 8, 15, 40)
    fit$draws[["mu_0[1]"]][6:8] <- c(-12, 9, 25)
    for (se in c("typical", "mean", "new", "new_shared", "observed")) {
      pop <- if (se == "observed") "S1" else c("S1", "S2")
      p <- predict(fit, population = pop, study_effect = se, summary = FALSE)
      lab <- predict(fit, population = pop, study_effect = se)
      m <- as.matrix(p)
      expect_true(all(m >= 0), label = paste(link, se))
      key <- paste(lab$study, lab$treatment, lab$population)
      sums <- vapply(split(seq_len(ncol(m)), key), function(j) {
        rowSums(m[, j, drop = FALSE])
      }, numeric(nrow(m)))
      expect_equal(unname(sums), matrix(1, nrow(m), ncol(sums)),
                   tolerance = 1e-12, label = paste(link, se))
      cum <- as.matrix(predict(fit, population = pop, study_effect = se,
                               type = "cumulative", summary = FALSE))
      for (j in split(seq_len(ncol(cum)), rep(seq_len(ncol(cum) / 3), 3))) {
        expect_true(all(cum[, j[-1L]] <= cum[, j[-length(j)]]),
                    label = paste(link, se, "exceedances fall"))
      }
    }
  }
})

test_that("the mean over studies is the integral of each category", {
  skip_if_not_installed("rstan")
  # A dense trapezoid in u, whose error for these smooth integrands is far
  # below the tolerance.
  u <- seq(-12, 12, by = 0.005)
  nodes <- list(x = u, w = stats::dnorm(u) * 0.005)
  for (link in c("logit", "probit", "cloglog")) {
    fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "hierarchical",
                      link = link, prior_het = prior_normal(0, 1), S = 12)
    nd <- data.frame(x = 0.4)
    x <- .conditional_profiles(fit, nd)$X
    got <- predict(fit, newdata = nd, study_effect = "mean", summary = FALSE)
    tau <- fit$draws[["tau[1]"]]
    a <- fit$draws[["mu_0[1]"]] + fit$draws[["d_trt[1]"]]
    ref <- t(vapply(seq_len(nrow(fit$draws)), function(s) {
      gap <- c(fit$draws[["cut_gap[1,1]"]][[s]],
               fit$draws[["cut_gap[1,2]"]][[s]])
      eta <- a[[s]] + drop(x %*% .oe_beta(fit)[s, ]) + tau[[s]] * nodes$x
      p <- exp(vapply(seq_along(eta), function(i) {
        .ordered_log_category_mass(eta[[i]], gap, link)$log_mass
      }, numeric(4)))
      drop(p %*% nodes$w)
    }, numeric(4)))
    v <- sprintf("p[B, Target, %s]", .om_cats)
    expect_equal(.oe_cols(got, v), ref, tolerance = 1e-7, label = link)
  }
})

test_that("marginal effects per cut and category are R/ordered.R's contrasts", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", link = "cloglog", S = 25)
  lay <- fit$layout
  pop <- 1L
  rows <- .om_population_rows(fit, pop)
  p <- lapply(seq_len(lay$n_mu), function(a) {
    exp(.om_mirror(fit, .oe_units_mu(fit, a), .oe_beta(fit), 1L, rows$x,
                   rows$w))
  })
  q <- lapply(p, function(m) t(apply(m, 1L, function(v) rev(cumsum(rev(v)))[-1L])))
  me <- marginal_effects(fit, population = "S1", summary = FALSE)
  tab <- marginal_effects(fit, population = "S1")
  first <- tab[tab$contrast == "S1 (A) vs S4 (B)", ]
  a <- 1L
  b <- match("S4", lay$mu$study)
  for (k in 1:3) {
    v <- first$variable[first$effect == "LOR" & first$cut == .ordered_cut_labels(.om_cats)[k]]
    expect_equal(me[[v]], stats::qlogis(q[[a]][, k]) - stats::qlogis(q[[b]][, k]),
                 tolerance = 1e-8)
    v <- first$variable[first$effect == "RD" & first$cut == .ordered_cut_labels(.om_cats)[k]]
    expect_equal(me[[v]], q[[a]][, k] - q[[b]][, k], tolerance = 1e-10)
    v <- first$variable[first$effect == "RR" & first$cut == .ordered_cut_labels(.om_cats)[k]]
    expect_equal(me[[v]], q[[a]][, k] / q[[b]][, k], tolerance = 1e-10)
  }
  for (j in 1:4) {
    v <- first$variable[first$effect == "RD_CATEGORY" & first$category == .om_cats[j]]
    expect_equal(me[[v]], p[[a]][, j] - p[[b]][, j], tolerance = 1e-10)
  }
  # The benchmarks' names: variables, columns and strings.
  expect_identical(first$variable[1],
                   "lor[S1 (A) vs S4 (B), S1, at least mild]")
  expect_identical(names(tab)[1:10],
                   c("variable", "effect", "treatment_a", "study_a",
                     "treatment_b", "study_b", "contrast", "population",
                     "cut", "category"))
  expect_setequal(unique(tab$effect), c("LOR", "RD", "RR", "RD_CATEGORY"))
  pooled <- marginal_effects(fit, population = "S1", pool = "treatment",
                             weights = "n")
  expect_identical(unique(pooled$averaged_on),
                   c("log odds", "probability", "log probability"))
})

test_that("pooled ordered contrasts average the arms on the effect's scale", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", S = 20)
  lay <- fit$layout
  rows <- .om_population_rows(fit, 1L)
  q2 <- lapply(seq_len(lay$n_mu), function(a) {
    m <- exp(.om_mirror(fit, .oe_units_mu(fit, a), .oe_beta(fit), 1L, rows$x,
                        rows$w))
    m[, 3] + m[, 4]
  })
  w <- c(S1 = 2, S6 = 1, S4 = 1, S2 = 3, S3 = 1, S5 = 1)
  me <- marginal_effects(fit, population = "S1", pool = "treatment",
                         weights = w, effect = "lor", summary = FALSE)
  arm <- function(s) match(s, lay$mu$study)
  score <- function(st) {
    ww <- w[st] / sum(w[st])
    Reduce(`+`, Map(function(s, x) x * stats::qlogis(q2[[arm(s)]]), st, ww))
  }
  expect_equal(me[["lor[A vs B, S1, at least moderate]"]],
               score(c("S1", "S6")) - score(c("S4", "S2")), tolerance = 1e-8)
})

test_that("shared slopes and cut points give one shift and one order", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    S = 25)
  nd <- data.frame(x = c(-1, 2))
  lnk <- conditional_predict(fit, newdata = nd, type = "link",
                             summary = FALSE)
  cuts <- .ordered_cut_labels(.om_cats)
  shift <- conditional_effects(fit, newdata = nd, effect = "link_effect",
                               summary = FALSE)
  for (prof in 1:2) {
    d <- vapply(cuts, function(k) {
      lnk[[sprintf("p[A, %d, %s]", prof, k)]] -
        lnk[[sprintf("p[C, %d, %s]", prof, k)]]
    }, numeric(nrow(fit$draws)))
    expect_equal(d[, 2], d[, 1], tolerance = 1e-12)
    expect_equal(d[, 3], d[, 1], tolerance = 1e-12)
    expect_equal(shift[[sprintf("link_effect[A vs C, %d]", prof)]], d[, 1],
                 tolerance = 1e-12)
  }
  # Under SPFA the shift is the same at both profiles.
  expect_equal(shift[["link_effect[A vs C, 1]"]],
               shift[["link_effect[A vs C, 2]"]], tolerance = 1e-12)
  ranks <- lapply(.om_cats[-1L], function(k) {
    as.matrix(posterior_ranks(fit, lower_better = FALSE, population = "S2",
                              cut = k, summary = FALSE))
  })
  expect_identical(ranks[[2]], ranks[[1]])
  expect_identical(ranks[[3]], ranks[[1]])
  default <- posterior_ranks(fit, lower_better = FALSE, population = "S2",
                             summary = FALSE)
  expect_identical(as.matrix(default), ranks[[1]])
  expect_match(attr(default, "reading"), "the same at every cut")
})

test_that("per-treatment cut points report the link effect at each cut", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    cutpoints = "treatment", S = 15)
  nd <- data.frame(x = 0.5)
  tab <- conditional_effects(fit, newdata = nd, effect = "link_effect")
  expect_identical(unique(tab$cut), .ordered_cut_labels(.om_cats))
  lnk <- conditional_predict(fit, newdata = nd, type = "link",
                             summary = FALSE)
  d <- conditional_effects(fit, newdata = nd, effect = "link_effect",
                           summary = FALSE)
  expect_equal(d[["link_effect[A vs B, 1, at least severe]"]],
               lnk[["p[A, 1, at least severe]"]] -
                 lnk[["p[B, 1, at least severe]"]], tolerance = 1e-12)
  expect_error(posterior_ranks(fit, lower_better = TRUE, population = "S1"),
               "each treatment has its own cut points.*`cut`")
})

test_that("two categories are the binary readers on the same draws", {
  skip_if_not_installed("rstan")
  pair <- .om_two_category_pair()
  for (link in c("logit", "probit", "cloglog")) {
    args <- list(model = "spfa", intercepts = "hierarchical", link = link,
                 prior_het = prior_normal(0, 0.5))
    ord <- do.call(.om_gq_fit, c(list(pair$ordered, S = 20), args))
    bin <- do.call(.om_gq_fit, c(list(pair$binary, points = ord$points),
                                 args))
    same <- function(o, b, what) {
      expect_equal(unname(as.matrix(o)), unname(as.matrix(b)),
                   tolerance = 1e-10, label = paste(link, what))
    }
    nd <- data.frame(x = c(-0.5, 1))
    for (se in c("typical", "mean", "new", "observed")) {
      pop <- if (se == "observed") "S1" else c("S1", "S2")
      for (type in c("response", "link")) {
        o <- predict(ord, population = pop, study_effect = se,
                     type = if (type == "link") "link" else "cumulative",
                     summary = FALSE)
        b <- predict(bin, population = pop, study_effect = se, type = type,
                     summary = FALSE)
        same(o, b, paste("predict", se, type))
      }
      if (se != "new") {
        o <- marginal_effects(ord, population = pop, study_effect = se,
                              summary = FALSE)
        b <- marginal_effects(bin, population = pop, study_effect = se,
                              summary = FALSE)
        same(o[grep("^(lor|rd|rr)\\[", names(o))], b, paste("effects", se))
        same(o[grep("^rd_category\\[.*mild\\]$", names(o))],
             b[grep("^rd\\[", names(b))], paste("category", se))
        o <- conditional_effects(ord, newdata = nd, study_effect = se,
                                 summary = FALSE)
        b <- conditional_effects(bin, newdata = nd, study_effect = se,
                                 summary = FALSE)
        same(o[grep("^(link_effect|rd|rr)\\[", names(o))], b,
             paste("conditional", se))
      }
      o <- conditional_predict(ord, newdata = nd, study_effect = se,
                               type = "cumulative", summary = FALSE)
      b <- conditional_predict(bin, newdata = nd, study_effect = se,
                               summary = FALSE)
      same(o, b, paste("conditional_predict", se))
      pool <- if (se == "observed") list(weights = "n", effect = "lor")
      o <- do.call(posterior_ranks, c(list(ord, lower_better = TRUE,
                                           population = pop,
                                           study_effect = se,
                                           summary = FALSE), pool))
      b <- do.call(posterior_ranks, c(list(bin, lower_better = TRUE,
                                           population = pop,
                                           study_effect = se,
                                           summary = FALSE), pool))
      expect_identical(unname(as.matrix(o)), unname(as.matrix(b)),
                       label = paste(link, "ranks", se))
    }
  }
})

test_that("the mean score is the scores averaged over the categories", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    S = 15)
  s <- c(none = 0, mild = 1, moderate = 3, severe = 7)
  p <- predict(fit, population = "S1", summary = FALSE)
  sc <- predict(fit, population = "S1", type = "score", scores = s,
                summary = FALSE)
  for (t in c("A", "B")) {
    pt <- .oe_cols(p, sprintf("p[%s, S1, %s]", t, .om_cats))
    expect_equal(sc[[sprintf("score[%s, S1]", t)]], drop(pt %*% s),
                 tolerance = 1e-12)
  }
  md <- marginal_effects(fit, population = "S1", effect = "md_score",
                         scores = s, summary = FALSE)
  expect_equal(md[["md_score[A vs B, S1]"]],
               sc[["score[A, S1]"]] - sc[["score[B, S1]"]], tolerance = 1e-12)
  r <- posterior_ranks(fit, lower_better = TRUE, population = "S1",
                       scores = s, summary = FALSE)
  expect_equal(r[["rank[A, S1]"]],
               1 + (sc[["score[A, S1]"]] > sc[["score[B, S1]"]]) +
                 (sc[["score[A, S1]"]] > sc[["score[C, S1]"]]))
  expect_identical(attr(r, "reading"),
                   "the mean score (category scores 0, 1, 3, 7)")
  # Scores are given, never assumed.
  expect_error(predict(fit, population = "S1", type = "score"),
               "no scores are assumed")
  expect_error(marginal_effects(fit, population = "S1", effect = "md_score"),
               "no scores are assumed")
  expect_error(predict(fit, population = "S1", type = "score",
                       scores = 1:3), "one finite number per category")
  expect_error(predict(fit, population = "S1", scores = s),
               "`scores` apply to type = \"score\"")
  expect_error(marginal_effects(fit, population = "S1", effect = "lor",
                                scores = s),
               "`scores` apply to effect = \"md_score\"")
  expect_error(predict(fit, population = "S1", type = "score",
                       scores = c(a = 0, b = 1, c = 2, d = 3)),
               "must name each category once")
  expect_identical(
    predict(fit, population = "S1", type = "score", summary = FALSE,
            scores = rev(s))[["score[A, S1]"]],
    sc[["score[A, S1]"]]
  )
})

test_that("arguments the readers do not take for ordered fits are refused", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    S = 10)
  expect_error(marginal_effects(fit, population = "S1",
                                effect = "link_effect"),
               "link scale shift is a conditional effect.*not collapsible")
  expect_error(marginal_effects(fit, population = "S1", effect = "md"),
               "For ordered family, `effect` must be one of")
  expect_error(marginal_effects(fit, population = "S1", effect = "smd"),
               "defined for the normal family only")
  expect_error(marginal_effects(fit, population = "S1", at_time = 1),
               "has no time axis")
  expect_error(conditional_effects(fit, newdata = data.frame(x = 0),
                                   at_time = 1),
               "`at_time` applies to.*an ordered fit has no time axis")
  expect_error(conditional_effects(fit, newdata = data.frame(x = 0),
                                   effect = "rd", at_time = c(1, 2)),
               "an ordered fit has no time axis")
  expect_error(predict(fit, population = "S1", times = 1),
               "`times` applies to survival fits")
  expect_error(predict(fit, population = "S1", type = "survival"),
               "`type` must be one of")
  expect_error(predict(fit, newdata = data.frame(x = 0), baseline = 0.3,
                       baseline_trt = "A"),
               "does not calibrate fits of ordered.*distribution over the")
  expect_error(marginal_effects(fit, newdata = data.frame(x = 0),
                                baseline = 0.3, baseline_trt = "A"),
               "marginal_effects\\(\\) does not calibrate fits of ordered")
  expect_error(marginal_effects(fit, population = "S1", seed = 1),
               "`seed` of marginal_effects\\(\\) sets the draws of a")
  expect_error(posterior_ranks(fit, lower_better = TRUE, population = "S1",
                               newdata = NULL, baseline = 0.3),
               "posterior_ranks\\(\\) does not calibrate fits of ordered")
  expect_error(posterior_ranks(fit, lower_better = TRUE, population = "S1",
                               type = "rmst"),
               "`type` and `times` apply to survival fits")
  expect_error(posterior_ranks(fit, lower_better = TRUE, population = "S1",
                               cut = "none"),
               "`cut` names one cut by the category it starts")
  expect_error(posterior_ranks(fit, lower_better = TRUE, population = "S1",
                               cut = "mild", scores = 1:4),
               "Give `cut` or `scores`, not both")
  expect_identical(
    attr(posterior_ranks(fit, lower_better = TRUE, population = "S1",
                         cut = "at least severe"), "reading"),
    "the probability of at least severe"
  )
  expect_error(conditional_effects(fit, newdata = data.frame(x = 0),
                                   effect = "rd_category", study_effect =
                                     "typical"),
               "applies to hierarchical intercepts")
  probit <- .om_gq_fit(.om_data(), model = "spfa", link = "probit", S = 5)
  expect_error(conditional_effects(probit, newdata = data.frame(x = 0),
                                   effect = "lor"),
               "'lor' is only valid when link is 'logit'")
  # Other families do not take the ordered arguments.
  sim <- .sim_several("binomial", "treatment")
  bfit <- .om_fit(sim$data, model = "spfa", intercepts = "treatment")$fit
  expect_error(predict(bfit, population = ".all", scores = 1:2),
               "`scores` apply to fits of ordered")
  expect_error(posterior_ranks(bfit, lower_better = TRUE, population = ".all",
                               cut = "x"),
               "`cut` and `scores` apply to fits of ordered")
})

test_that("ordered results plot with one label per strip", {
  skip_if_not_installed("rstan")
  skip_if_not_installed("ggplot2")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    S = 10)
  me <- plot(marginal_effects(fit, population = c("S1", "S2")))
  expect_s3_class(me, "ggplot")
  strips <- levels(me$data$.facet)
  expect_true("LOR, at least mild" %in% strips)
  expect_true("RD_CATEGORY, severe" %in% strips)
  pr <- plot(predict(fit, population = "S1"))
  expect_s3_class(pr, "ggplot")
  expect_identical(levels(pr$data$.panel), .om_cats)
  ce <- plot(conditional_effects(fit, newdata = data.frame(x = c(0, 1))))
  expect_identical(levels(ce$data$.facet)[1], "LINK_EFFECT")
  expect_true("RR, at least severe" %in% levels(ce$data$.facet))
  rp <- plot(posterior_ranks(fit, lower_better = TRUE, population = "S1"))
  expect_s3_class(rp, "ggplot")
  expect_match(rp$labels$caption,
               "^Ranked on the probability of at least each category")
  expect_s3_class(plot(posterior_rank_probs(fit, lower_better = TRUE,
                                            population = "S1")), "ggplot")
})

test_that("multiply imputed ordered fits mix the readers' draws", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  fit <- .om_fit(dat, model = "spfa", intercepts = "treatment")$fit
  mi <- structure(list(fits = list(fit, fit), m = 2L, family = "ordered"),
                  class = c("mlumr_mi_fit", "list"))
  one <- predict(fit, population = "S1", summary = FALSE)
  two <- predict(mi, population = "S1", summary = FALSE)
  expect_identical(nrow(two), 2L * nrow(one))
})

test_that("exceedances the quadrature puts out of order are put back", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "hierarchical",
                    prior_het = prior_normal(0, 1), S = 3)
  # The rule's second cut comes out above its first by 1e-7, as a small
  # tail's refinement could.
  calls <- 0L
  tails <- c(0.3, 0.3 + 1e-7, 0.1)
  local_mocked_bindings(.between_study_log_probs = function(eta, tau, link) {
    calls <<- calls + 1L
    q <- tails[[calls]]
    list(log_p = matrix(log(q), nrow(eta), ncol(eta)),
         log_q = matrix(log1p(-q), nrow(eta), ncol(eta)))
  })
  m <- .ordered_between_study_mean(
    fit, fit$draws[["mu_0[1]"]], .oe_beta(fit),
    list(x = matrix(0, 1L, 1L), w = 1), .ordered_cut_draws(fit, 1L)
  )
  p <- exp(m$log_mass)
  expect_equal(unname(p[1L, ]), c(0.7, 0, 0.2, 0.1), tolerance = 1e-12)
  expect_equal(rowSums(p), rep(1, nrow(p)), tolerance = 1e-14)
  expect_true(all(diff(t(m$log_exceed)) <= 0))
})

test_that("each unit reads its own cut point set", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", intercepts = "treatment",
                    cutpoints = "treatment", link = "logit", S = 15)
  nd <- data.frame(x = c(-0.4, 1.1))
  rows <- .conditional_profiles(fit, nd)$X
  resp <- predict(fit, newdata = nd, summary = FALSE)
  for (a in 1:3) {
    ref <- .om_mirror(fit, .oe_units_mu(fit, a), .oe_beta(fit), a, rows,
                      c(1, 1))
    v <- sprintf("p[%s, Target, %s]", c("A", "B", "C")[a], .om_cats)
    expect_equal(.oe_cols(resp, v), exp(ref), tolerance = 1e-10,
                 label = paste("set", a))
  }
  # At a profile the link of a fixed intercept is eta - c_k of its own set.
  lnk <- conditional_predict(fit, newdata = nd, type = "link",
                             summary = FALSE)
  cum <- conditional_predict(fit, newdata = nd, type = "cumulative",
                             summary = FALSE)
  for (v in names(lnk)) {
    expect_equal(lnk[[v]], stats::qlogis(cum[[v]]), tolerance = 1e-8,
                 label = v)
  }
})

test_that("every reader of newdata refuses a row that breaks a declared group", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_group_data(TRUE), model = "spfa", S = 8L)
  ok <- data.frame(x = c(0, 0.5), g2 = c(1, 0), g3 = c(0, 0))
  bad <- data.frame(x = c(0, 0.5), g2 = c(1, 1), g3 = c(0, 1))
  rank_args <- list(cut = "mild", lower_better = TRUE, weights = "n",
                    effect = "rd")
  calls <- list(
    predict = function(nd) predict(fit, newdata = nd),
    cumulative = function(nd) predict(fit, newdata = nd, type = "cumulative"),
    marginal_effects = function(nd) marginal_effects(fit, newdata = nd),
    conditional_effects = function(nd) conditional_effects(fit, newdata = nd),
    conditional_predict = function(nd) conditional_predict(fit, newdata = nd),
    posterior_ranks = function(nd) {
      do.call(posterior_ranks, c(list(fit, newdata = nd), rank_args))
    },
    posterior_rank_probs = function(nd) {
      do.call(posterior_rank_probs, c(list(fit, newdata = nd), rank_args))
    }
  )
  for (nm in names(calls)) {
    expect_error(suppressWarnings(suppressMessages(calls[[nm]](bad))),
                 "`newdata` row 2 breaks the categorical group `g` (g2, g3)",
                 fixed = TRUE, label = nm)
    expect_error(suppressWarnings(suppressMessages(calls[[nm]](ok))), NA,
                 label = nm)
  }
})

test_that("a target of an ordered fit is read at one retained draw", {
  fit <- .om_fit(.om_data(), model = "spfa")$fit
  fit$draws <- fit$draws[rep(1L, 2L), ]
  fit$draws[["beta[1,1]"]] <- 0.4
  fit$draws[["tau[1]"]] <- 0.5
  one <- fit
  one$draws <- fit$draws[1L, ]
  nd <- data.frame(x = c(-1, 1))
  expect_identical(nrow(one$draws), 1L)
  for (reader in list(predict, marginal_effects)) {
    a <- reader(one, newdata = nd, summary = FALSE)
    b <- reader(fit, newdata = nd, summary = FALSE)
    expect_equal(.oe_cols(a, names(a)), .oe_cols(b[1L, ], names(a)),
                 tolerance = 1e-14)
  }
  rows <- list(x = cbind(c(-1, 1)), w = c(0.5, 0.5))
  std <- function(f) {
    n <- nrow(f$draws)
    .ordered_between_study_mean(f, rep(0.1, n), matrix(0.4, n, 1L), rows,
                                .ordered_cut_draws(f, 1L))
  }
  expect_equal(std(one)$log_mass, std(fit)$log_mass[1L, , drop = FALSE],
               tolerance = 1e-14)
})
