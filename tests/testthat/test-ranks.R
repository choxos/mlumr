# Posterior ranks, rank probabilities and SUCRA. Fits of the second shape
# have draws that hang together (helper-several-estimands.R); two-treatment
# fits are built by hand. Nothing is sampled.

# Set the program's standardized mean of intercept `mu` in population `pop`
# of a binomial fit to `p`, draw by draw.
.set_program_p <- function(fit, mu, pop, p) {
  p <- rep_len(p, nrow(fit$draws))
  fit$draws[[sprintf("p_pop[%d,%d]", mu, pop)]] <- p
  fit$draws[[sprintf("log_p_pop[%d,%d]", mu, pop)]] <- log(p)
  fit$draws[[sprintf("log_q_pop[%d,%d]", mu, pop)]] <- log1p(-p)
  fit
}

.pop_of <- function(fit, label) {
  fit$layout$populations$pop[match(label, fit$layout$populations$label)]
}

# Binomial data of the second shape with K treatments: the first in a
# patient-level study S1, each other in an aggregate study of its own.
.sim_k <- function(k) {
  withr::local_seed(2026)
  trt <- LETTERS[seq_len(k)]
  n <- 120
  x1 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.5 * x1))
  ipd <- set_ipd(data.frame(trt = trt[[1L]], study = "S1", y = y, x1 = x1),
                 "trt", "y", "x1", study = "study")
  others <- seq_len(k)[-1L]
  agd <- set_agd(data.frame(trt = trt[others], study = paste0("S", others),
                            n = 150, r = 40 + 7 * others,
                            x1_mean = 0.1 * others, x1_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r", study = "study",
                 cov_means = "x1_mean", cov_sds = "x1_sd")
  dat <- suppressMessages(combine_data(ipd = list(ipd), agd = list(agd)))
  list(data = add_integration(
    dat, n_int = 32L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd)
  ))
}

# A two-treatment binomial fit built by hand, with `n` draws.
.classic_rank_fit <- function(n = 200L, seed = 2026) {
  withr::local_seed(seed)
  draws <- list()
  for (nm in c("index_index", "comparator_index", "index_comparator",
               "comparator_comparator")) {
    p <- stats::plogis(stats::rnorm(n, 0, 0.4))
    draws[[paste0("p_", nm)]] <- p
  }
  draws <- as.data.frame(draws)
  for (pop in c("index", "comparator")) {
    a <- draws[[sprintf("p_index_%s", pop)]]
    b <- draws[[sprintf("p_comparator_%s", pop)]]
    draws[[sprintf("rd_%s", pop)]] <- a - b
  }
  structure(list(draws = draws, family = "binomial", link = "logit",
                 model = "spfa",
                 data = list(covariates = "x", index_treatment = "A",
                             comparator_treatment = "B")),
            class = c("mlumr_fit", "list"))
}

# A two-treatment survival fit built by hand, with `n` draws on three times.
.classic_surv_fit <- function(n = 200L) {
  withr::local_seed(2026)
  draws <- list()
  for (cell in c("index_index", "comparator_index", "index_comparator",
                 "comparator_comparator")) {
    rate <- stats::rlnorm(n, log(0.3), 0.2)
    for (t in 1:3) {
      draws[[sprintf("surv_%s[%d]", cell, t)]] <- exp(-rate * t)
      draws[[sprintf("cumhaz_%s[%d]", cell, t)]] <- rate * t
    }
    draws[[sprintf("rmst_%s", cell)]] <- (1 - exp(-rate * 3)) / rate
  }
  structure(list(family = "survival",
                 draws = as.data.frame(draws, check.names = FALSE),
                 pred_times = c(1, 2, 3),
                 data = list(index_treatment = "A",
                             comparator_treatment = "B")),
            class = "mlumr_fit")
}

test_that("a rank counts the treatments strictly better in the same draw", {
  withr::local_seed(2026)
  for (k in 2:6) {
    # Rounded scores give ties.
    s <- matrix(round(stats::rnorm(400 * k), 1), ncol = k)
    r <- .rank_rows(s)
    expect_identical(r, t(apply(s, 1L, rank, ties.method = "min")) * 1L,
                     label = paste("K =", k))
    # Every pair, from the pairs themselves.
    better <- matrix(0L, nrow(s), k)
    pairs <- utils::combn(seq_len(k), 2L)
    for (p in seq_len(ncol(pairs))) {
      a <- pairs[1L, p]
      b <- pairs[2L, p]
      better[, a] <- better[, a] + (s[, b] < s[, a])
      better[, b] <- better[, b] + (s[, a] < s[, b])
    }
    expect_identical(r, better + 1L)
  }
  expect_identical(.rank_rows(matrix(c(1, NaN, 2, 3), 1L)),
                   matrix(NA_integer_, 1L, 4L))
})

test_that("the direction of benefit must be stated", {
  fit <- .classic_rank_fit()
  expect_error(posterior_ranks(fit), "`lower_better` has no default")
  expect_error(posterior_rank_probs(fit), "`lower_better` has no default")
  expect_error(posterior_ranks(fit, lower_better = NA),
               "`lower_better` must be TRUE or FALSE")
})

test_that("two treatments of a two-source fit: rank 1 is the effect's sign", {
  fit <- .classic_rank_fit()
  for (pop in c("index", "comparator")) {
    rd <- fit$draws[[paste0("rd_", pop)]]
    for (lower in c(FALSE, TRUE)) {
      probs <- posterior_rank_probs(fit, lower_better = lower,
                                    population = pop)
      favors <- if (lower) mean(rd < 0) else mean(rd > 0)
      expect_equal(probs[["p_rank[1]"]], c(favors, 1 - favors))
      expect_identical(probs$treatment, c("A", "B"))
      expect_identical(unique(probs$population),
                       paste0(toupper(substring(pop, 1, 1)),
                              substring(pop, 2)))
    }
  }
  both <- posterior_ranks(fit, lower_better = FALSE)
  expect_setequal(both$population, c("Index", "Comparator"))
  expect_identical(attr(both, "lower_better"), FALSE)
})

test_that("two treatments of a fit of the second shape agree with the pooled contrast", {
  fit <- .estimand_fit("binomial", "study", sim = .sim_two_treatments(),
                       n_draws = 200L)
  nulls <- c(lor = 0, rd = 0, rr = 1)
  for (eff in names(nulls)) {
    me <- marginal_effects(fit, population = "S3", effect = eff,
                           pool = "treatment", weights = "n",
                           summary = FALSE)[[1L]]
    for (lower in c(FALSE, TRUE)) {
      r <- posterior_ranks(fit, lower_better = lower, population = "S3",
                           effect = eff, weights = "n", summary = FALSE)
      a_first <- r[["rank[A, S3]"]] == 1L
      favors_a <- if (lower) me < nulls[[eff]] else me > nulls[[eff]]
      expect_identical(a_first, favors_a, label = paste(eff, lower))
      probs <- posterior_rank_probs(fit, lower_better = lower,
                                    population = "S3", effect = eff,
                                    weights = "n")
      expect_equal(probs[["p_rank[1]"]][probs$treatment == "A"],
                   mean(favors_a))
    }
  }
})

test_that("three to six treatments: every pair of ranks orders as its contrast", {
  for (k in 3:6) {
    fit <- .estimand_fit("binomial", "study", sim = .sim_k(k), n_draws = 60L)
    trt <- LETTERS[seq_len(k)]
    for (lower in c(FALSE, TRUE)) {
      r <- posterior_ranks(fit, lower_better = lower, population = "S1",
                           summary = FALSE)
      ranks <- as.matrix(r[sprintf("rank[%s, S1]", trt)])
      # No ties: each draw is a permutation of 1 to K.
      expect_true(all(apply(ranks, 1L, function(v) {
        identical(unname(sort(v)), seq_len(k))
      })))
      me <- marginal_effects(fit, population = "S1", effect = "lor",
                             summary = FALSE)
      pairs <- utils::combn(seq_len(k), 2L)
      for (p in seq_len(ncol(pairs))) {
        a <- pairs[1L, p]
        b <- pairs[2L, p]
        a_better <- if (lower) me[[p]] < 0 else me[[p]] > 0
        expect_identical(ranks[, a] < ranks[, b], a_better,
                         label = paste(k, lower, a, b))
      }
      probs <- posterior_rank_probs(fit, lower_better = lower,
                                    population = "S1")
      p_mat <- as.matrix(probs[sprintf("p_rank[%d]", seq_len(k))])
      expect_equal(unname(rowSums(p_mat)), rep(1, k))
      expect_equal(unname(colSums(p_mat)), rep(1, k))
      cum <- posterior_rank_probs(fit, lower_better = lower,
                                  population = "S1", cumulative = TRUE)
      expect_equal(unname(as.matrix(cum[colnames(p_mat)])),
                   unname(t(apply(p_mat, 1L, cumsum))))
      expect_equal(cum[[sprintf("p_rank[%d]", k)]], rep(1, k))
      s <- posterior_ranks(fit, lower_better = lower, population = "S1")
      rank_mean <- s$mean[s$quantity == "rank"]
      sucra_mean <- s$mean[s$quantity == "sucra"]
      expect_equal(sucra_mean, (k - rank_mean) / (k - 1))
      expect_equal(rank_mean, unname(colMeans(ranks)))
      expect_identical(s$treatment[s$quantity == "rank"], trt)
    }
  }
})

test_that("the score averages h over the arms, not h of the pooled mean", {
  fit <- .estimand_fit("binomial", "study", sim = .sim_two_treatments(),
                       n_draws = 20L)
  pop <- .pop_of(fit, "S3")
  # A's arms: p = 0.5 and 0.999, equally weighted; B's arm: p = 0.85. The
  # mean log odds of A (3.45) is above B's (1.73), but the log odds of A's
  # mean probability (1.10) is below.
  fit <- .set_program_p(fit, 1L, pop, 0.5)
  fit <- .set_program_p(fit, 2L, pop, 0.999)
  fit <- .set_program_p(fit, 3L, pop, 0.85)
  w <- c(S1 = 1, S2 = 1)
  lor <- posterior_ranks(fit, lower_better = FALSE, population = "S3",
                         effect = "lor", weights = w, summary = FALSE)
  expect_true(all(lor[["rank[A, S3]"]] == 1L))
  rd <- posterior_ranks(fit, lower_better = FALSE, population = "S3",
                        effect = "rd", weights = w, summary = FALSE)
  expect_true(all(rd[["rank[B, S3]"]] == 1L))
  out <- posterior_ranks(fit, lower_better = FALSE, population = "S3",
                         effect = "lor", weights = w)
  expect_identical(attr(out, "effect"), "lor")
  expect_equal(attr(out, "weights")$weight, c(0.5, 0.5, 1))
})

test_that("ties take the lowest rank they share", {
  fit <- .estimand_fit("binomial", "treatment", n_draws = 10L)
  pop <- .pop_of(fit, "S1")
  fit <- .set_program_p(fit, 1L, pop, 0.4)
  fit <- .set_program_p(fit, 2L, pop, 0.4)
  fit <- .set_program_p(fit, 3L, pop, 0.2)
  r <- posterior_ranks(fit, lower_better = FALSE, population = "S1",
                       summary = FALSE)
  expect_true(all(r[["rank[A, S1]"]] == 1L & r[["rank[B, S1]"]] == 1L &
                    r[["rank[C, S1]"]] == 3L))
  expect_equal(r[["sucra[A, S1]"]], rep(1, 10))
  expect_equal(r[["sucra[C, S1]"]], rep(0, 10))
  probs <- posterior_rank_probs(fit, lower_better = FALSE, population = "S1")
  expect_equal(probs[["p_rank[1]"]], c(1, 1, 0))
  expect_equal(probs[["p_rank[2]"]], c(0, 0, 0))
  expect_equal(probs[["p_rank[3]"]], c(0, 0, 1))
  low <- posterior_ranks(fit, lower_better = TRUE, population = "S1",
                         summary = FALSE)
  expect_true(all(low[["rank[C, S1]"]] == 1L & low[["rank[A, S1]"]] == 2L &
                    low[["rank[B, S1]"]] == 2L))
})

test_that("a draw whose score is missing has no ranks", {
  fit <- .estimand_fit("binomial", "treatment", n_draws = 10L)
  pop <- .pop_of(fit, "S1")
  fit$draws[[sprintf("p_pop[3,%d]", pop)]][1L] <- NaN
  fit$draws[[sprintf("log_p_pop[3,%d]", pop)]][1L] <- NaN
  fit$draws[[sprintf("log_q_pop[3,%d]", pop)]][1L] <- NaN
  r <- posterior_ranks(fit, lower_better = FALSE, population = "S1",
                       summary = FALSE)
  expect_true(all(is.na(unlist(r[1L, ]))))
  expect_false(anyNA(r[-1L, ]))
  expect_warning(posterior_ranks(fit, lower_better = FALSE, population = "S1"),
                 "dropped")
})

test_that("pooled arms need weights and a scale, and are refused as marginal_effects() refuses them", {
  fit <- .estimand_fit("binomial", "study")
  expect_error(posterior_ranks(fit, FALSE, population = "S1"),
               "Pooling the arms of a treatment needs `weights`")
  expect_error(posterior_ranks(fit, FALSE, population = "S1", weights = "n"),
               "give `effect`")
  expect_error(posterior_ranks(fit, FALSE, population = "S1", weights = "n",
                               effect = "smd"),
               "`effect` must be")
  expect_no_error(posterior_ranks(fit, FALSE, population = "S1",
                                  weights = "n", effect = "rr"))
  # A count's one scale needs no naming; an arm whose size is not known
  # cannot be weighted by it.
  counts <- .estimand_fit("poisson", "study", sim = .sim_strata("poisson"))
  expect_error(posterior_ranks(counts, FALSE, population = "S1",
                               weights = "n"),
               "is not known")
  w <- c(S1 = 1, S2 = 2, S3 = 1, S4 = 1, S5 = 1, S6 = 3)
  expect_no_error(posterior_ranks(counts, FALSE, population = "S1",
                                  weights = w))
  one <- .estimand_fit("normal", "treatment")
  expect_error(posterior_ranks(one, FALSE, population = "S1", weights = "n"),
               "one value per treatment")
})

test_that("a fit with several populations needs one named, and each is ranked on its own", {
  fit <- .estimand_fit("binomial", "treatment")
  expect_error(posterior_ranks(fit, FALSE),
               "several study populations and none is the target by default")
  expect_error(posterior_rank_probs(fit, FALSE),
               "several study populations and none is the target by default")
  out <- posterior_ranks(fit, FALSE, population = ".ipd", summary = FALSE)
  ipd <- fit$layout$populations$label[fit$layout$populations$type == "ipd"]
  for (p in ipd) {
    alone <- posterior_ranks(fit, FALSE, population = p, summary = FALSE)
    expect_identical(out[names(alone)], alone[names(alone)])
  }
  target <- posterior_ranks(fit, FALSE, newdata = data.frame(x1 = 0, x2 = 1))
  expect_identical(unique(target$population), "Target")
})

test_that("hierarchical fits rank as predict() offers each study effect", {
  fit <- .estimand_fit("binomial", "hierarchical", n_draws = 30L)
  pred <- predict(fit, population = "S1", summary = FALSE)
  r <- posterior_ranks(fit, FALSE, population = "S1", summary = FALSE)
  expect_identical(unname(as.matrix(r[grep("^rank", names(r))])),
                   .rank_rows(-as.matrix(pred)))
  s <- posterior_ranks(fit, FALSE, population = "S1")
  expect_identical(unique(s$study_effect), "typical")
  expect_error(posterior_ranks(fit, FALSE, population = "S1",
                               study_effect = "observed"),
               "needs `weights`")
  obs <- posterior_ranks(fit, FALSE, population = "S1",
                         study_effect = "observed", weights = "n",
                         effect = "lor")
  expect_identical(unique(obs$study_effect), "observed")
  expect_error(posterior_ranks(fit, FALSE, population = "S1", seed = 1),
               "`seed` sets the residuals of a new study")
  # A new study draws its residuals from its own seed.
  set.seed(1)
  before <- .Random.seed
  new <- posterior_ranks(fit, FALSE, population = "S1", study_effect = "new",
                         summary = FALSE)
  expect_identical(.Random.seed, before)
  expect_identical(
    posterior_ranks(fit, FALSE, population = "S1", study_effect = "new",
                    seed = 2026, summary = FALSE),
    new
  )
  pred_new <- predict(fit, population = "S1", study_effect = "new",
                      summary = FALSE)
  expect_identical(unname(as.matrix(new[grep("^rank", names(new))])),
                   .rank_rows(-as.matrix(pred_new)))
  expect_false(identical(
    posterior_ranks(fit, FALSE, population = "S1", study_effect = "new",
                    seed = 7, summary = FALSE),
    new
  ))
  shared <- posterior_ranks(fit, FALSE, population = "S1",
                            study_effect = "new_shared", summary = FALSE)
  expect_identical(.Random.seed, before)
  expect_identical(dim(shared), dim(new))
  two <- .estimand_fit("binomial", "study")
  expect_error(posterior_ranks(two, FALSE, population = "S1", weights = "n",
                               effect = "lor", study_effect = "typical"),
               "`study_effect` applies to hierarchical intercepts")
})

test_that("ranks leave the session's random numbers as they were", {
  fit <- .estimand_fit("binomial", "study")
  set.seed(3)
  before <- .Random.seed
  posterior_ranks(fit, FALSE, population = ".all", weights = "n",
                  effect = "lor")
  posterior_rank_probs(fit, TRUE, population = "S2", weights = "n",
                       effect = "rd")
  expect_identical(.Random.seed, before)
})

test_that("two-treatment survival fits rank RMST and survival at one time", {
  fit <- .classic_surv_fit()
  d <- fit$draws
  rmst <- posterior_rank_probs(fit, lower_better = FALSE, population = "index",
                               type = "rmst")
  expect_equal(rmst[["p_rank[1]"]][1L],
               mean(d$rmst_index_index > d$rmst_comparator_index))
  surv <- posterior_ranks(fit, lower_better = FALSE,
                          population = "comparator", type = "survival",
                          times = 2, summary = FALSE)
  expect_identical(
    surv[["rank[A, Comparator]"]] == 1L,
    d[["surv_index_comparator[2]"]] > d[["surv_comparator_comparator[2]"]]
  )
  expect_error(posterior_ranks(fit, FALSE, type = "survival"),
               "one time")
  expect_error(posterior_ranks(fit, FALSE, type = "survival", times = 1:2),
               "one time")
  expect_error(posterior_ranks(fit, FALSE, type = "median"), "`type` must be")
  expect_error(posterior_ranks(fit, FALSE, type = "rmst", effect = "rr"),
               "apply to fits of data with more than two treatments")
})

test_that("survival ranked past the fitted times warns once for both populations", {
  # The ranks read predict() once per population, so a time outside the
  # fitted times warned once for each.
  fit <- .classic_surv_fit()
  d <- fit$draws
  w <- testthat::capture_warnings(
    surv <- posterior_ranks(fit, lower_better = FALSE, type = "survival",
                            times = 10, summary = FALSE)
  )
  expect_length(w, 1L)
  expect_match(w, "after the last fitted prediction time, 3", fixed = TRUE)
  expect_identical(
    surv[["rank[A, Index]"]] == 1L,
    d[["surv_index_index[3]"]] > d[["surv_comparator_index[3]"]]
  )
})

test_that("arguments that do not apply are refused", {
  fit <- .classic_rank_fit()
  expect_error(posterior_ranks(fit, FALSE, weights = "n"),
               "apply to fits of data with more than two treatments")
  expect_error(posterior_ranks(fit, FALSE, type = "link"),
               "apply to survival fits")
  net <- .estimand_fit("binomial", "treatment")
  expect_error(posterior_ranks(net, FALSE, population = "S1", times = 1),
               "apply to survival fits")
  expect_error(posterior_ranks(fit, FALSE, probs = 2), "probs")
  expect_error(posterior_rank_probs(fit, FALSE, cumulative = NA),
               "`cumulative` must be TRUE or FALSE")
})

test_that("a fit to imputed data stacks the draws of its imputations", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  mi <- suppressWarnings(.several_fit(.several_imputed(), model = "spfa",
                                      intercepts = "study"))
  mi$fits <- lapply(seq_along(mi$fits), function(k) {
    .estimand_draws(mi$fits[[k]], n_draws = 15L, seed = 2026 + k)
  })
  args <- list(lower_better = FALSE, population = "S2", weights = "n",
               effect = "lor")
  draws <- do.call(posterior_ranks, c(list(mi, summary = FALSE), args))
  each <- lapply(mi$fits, function(f) {
    do.call(posterior_ranks, c(list(f, summary = FALSE), args))
  })
  expect_equal(unname(as.matrix(draws)),
               unname(do.call(rbind, lapply(each, as.matrix))))
  expect_identical(attr(draws, "imputation"), rep(1:2, each = 15L))
  s <- do.call(posterior_ranks, c(list(mi), args))
  expect_true(all(c("between_var", "between_share") %in% names(s)))
  expect_equal(s$mean, unname(colMeans(as.matrix(draws))))
  probs <- do.call(posterior_rank_probs, c(list(mi), args))
  rank_cols <- grep("^rank", names(draws), value = TRUE)
  expect_equal(probs[["p_rank[1]"]],
               unname(colMeans(as.matrix(draws[rank_cols]) == 1L)))
})

test_that("a two-treatment fit to imputed data stacks its imputations", {
  fits <- list(.classic_rank_fit(50L, 1), .classic_rank_fit(50L, 2))
  mi <- structure(list(fits = fits, m = 2L, family = "binomial",
                       model = "spfa"), class = "mlumr_mi_fit")
  draws <- posterior_ranks(mi, lower_better = FALSE, population = "index",
                           summary = FALSE)
  each <- lapply(fits, posterior_ranks, lower_better = FALSE,
                 population = "index", summary = FALSE)
  expect_equal(unname(as.matrix(draws)),
               unname(do.call(rbind, lapply(each, as.matrix))))
  rd <- unlist(lapply(fits, function(f) f$draws$rd_index))
  probs <- posterior_rank_probs(mi, lower_better = FALSE,
                                population = "index")
  expect_equal(probs[["p_rank[1]"]], c(mean(rd > 0), mean(rd < 0)))
})

test_that("results print with their direction and pooling weights", {
  fit <- .estimand_fit("binomial", "study")
  out <- posterior_ranks(fit, FALSE, population = "S1", weights = "n",
                         effect = "lor")
  expect_s3_class(out, c("mlumr_ranks", "data.frame"))
  printed <- utils::capture.output(print(out))
  expect_true(any(grepl("Rank 1 is the highest", printed)))
  expect_true(any(grepl("Pooling weights", printed)))
  probs <- posterior_rank_probs(fit, TRUE, population = "S1", weights = "n",
                                effect = "lor", cumulative = TRUE)
  expect_s3_class(probs, c("mlumr_rank_probs", "data.frame"))
  printed <- utils::capture.output(print(probs))
  expect_true(any(grepl("Rank 1 is the lowest", printed)))
  expect_true(any(grepl("cumulative", printed)))
  expect_s3_class(as.data.frame(out), "data.frame")
})

# A two-treatment binomial fit of the relaxed model with the parameter draws
# that predict(newdata =) standardizes, one covariate `x`.
.classic_newdata_fit <- function(n = 200L) {
  withr::local_seed(2026)
  draws <- data.frame(mu_index = stats::rnorm(n, 0, 0.3),
                      mu_comparator = stats::rnorm(n, 0, 0.3),
                      `beta_index[1]` = stats::rnorm(n, 0.5, 0.3),
                      `beta_comparator[1]` = stats::rnorm(n, -0.5, 0.3),
                      check.names = FALSE)
  structure(list(draws = draws, family = "binomial", link = "logit",
                 model = "relaxed",
                 data = list(covariates = "x", index_treatment = "A",
                             comparator_treatment = "B")),
            class = c("mlumr_fit", "list"))
}

test_that("two treatments rank in a newdata population by the per-draw difference", {
  fit <- .classic_newdata_fit()
  target <- data.frame(x = c(-1, 0.5, 2))
  pred <- predict(fit, newdata = target, summary = FALSE)
  diff <- pred[[1L]] - pred[[2L]]
  for (lower in c(FALSE, TRUE)) {
    r <- posterior_ranks(fit, lower_better = lower, newdata = target,
                         summary = FALSE)
    expect_identical(names(r)[1:2], c("rank[A, Target]", "rank[B, Target]"))
    expect_identical(r[["rank[A, Target]"]] == 1L,
                     if (lower) diff < 0 else diff > 0)
  }
  # The relaxed model's slopes differ, so the target matters: the sign
  # changes across the draws here.
  expect_true(any(diff > 0) && any(diff < 0))
})

test_that("two-treatment survival ranks in a newdata population by the per-draw difference", {
  fit <- .classic_surv_fit(50L)
  withr::local_seed(2026)
  s_a <- exp(-outer(stats::rlnorm(50, log(0.3), 0.2), fit$pred_times))
  s_b <- exp(-outer(stats::rlnorm(50, log(0.3), 0.2), fit$pred_times))
  local_mocked_bindings(
    .standardize_target_survival_s = function(..., log_scale = FALSE) {
      if (log_scale) return(list(index = log(s_a), comparator = log(s_b)))
      list(index = s_a, comparator = s_b)
    }, .package = "mlumr"
  )
  r <- posterior_ranks(fit, lower_better = FALSE, newdata = data.frame(x = 0),
                       type = "survival", times = 2, summary = FALSE)
  expect_identical(r[["rank[A, Target]"]] == 1L, s_a[, 2] > s_b[, 2])
})

test_that("draws of an unexpected layout are refused rather than recycled", {
  fit <- .classic_rank_fit(20L)
  local_mocked_bindings(predict.mlumr_fit = function(object, ...) {
    data.frame(a = 1:20, b = 1:20, c = 1:20)
  }, .package = "mlumr")
  expect_error(posterior_ranks(fit, FALSE, population = "index"),
               "expected two columns")
  surv <- .classic_surv_fit(20L)
  local_mocked_bindings(predict.mlumr_fit = function(object, ...) {
    data.frame(treatment = rep(c("A", "B"), each = 20), t_1 = 1, t_2 = 2)
  }, .package = "mlumr")
  expect_error(posterior_ranks(surv, FALSE, population = "index",
                               times = 1),
               "expected one value column")
})

test_that("weights given where every treatment has one arm are said to be unused", {
  fit <- .estimand_fit("binomial", "study", sim = .sim_k(3L), n_draws = 10L)
  w <- c(S1 = 1, S2 = 2, S3 = 3)
  expect_message(
    out <- posterior_ranks(fit, FALSE, population = "S1", weights = w),
    "each treatment has one arm, so `weights` are not used", fixed = TRUE
  )
  expect_identical(out, posterior_ranks(fit, FALSE, population = "S1"))
  expect_message(posterior_rank_probs(fit, FALSE, population = "S1",
                                      weights = "n"),
                 "are not used")
  expect_no_message(posterior_ranks(fit, FALSE, population = "S1"))
  pooled <- .estimand_fit("binomial", "study")
  expect_no_message(posterior_ranks(pooled, FALSE, population = "S1",
                                    weights = "n", effect = "lor"))
  # marginal_effects(), naive() and stc() pool through the same weights and
  # say the same.
  expect_message(
    me <- marginal_effects(fit, population = "S1", pool = "treatment",
                           weights = w),
    "each treatment has one arm, so `weights` are not used", fixed = TRUE
  )
  expect_identical(me, marginal_effects(fit, population = "S1",
                                        pool = "treatment"))
  expect_message(naive(fit$data, pool = "treatment", weights = "n"),
                 "are not used")
  expect_message(stc(fit$data, population = "S1", pool = "treatment",
                     weights = w), "are not used")
  # Once per call, whatever the number of effects.
  said <- testthat::capture_messages(
    marginal_effects(fit, population = "S1", effect = "all",
                     pool = "treatment", weights = w)
  )
  expect_identical(sum(grepl("are not used", said, fixed = TRUE)), 1L)
})

# The geoms of a plot's layers, in order.
.geoms <- function(p) {
  unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1)))
}

test_that("plot() of ranks draws a point and interval per treatment", {
  fit <- .estimand_fit("binomial", "treatment", n_draws = 30L)
  out <- posterior_ranks(fit, FALSE, population = "S1")
  p <- plot(out)
  expect_s3_class(p, "ggplot")
  geoms <- .geoms(p)
  expect_identical(geoms, c("GeomErrorbar", "GeomPoint"))
  expect_identical(levels(p$data$treatment), c("C", "B", "A"))
  expect_true(all(p$data$quantity == "rank"))
  expect_identical(p$data$.lo, p$data$q2.5)
  expect_identical(p$data$.hi, p$data$q97.5)
  sucra <- plot(out, quantity = "sucra")
  expect_true(all(sucra$data$quantity == "sucra"))
  expect_no_error(ggplot2::ggplot_build(sucra))
  expect_error(plot(out, quantity = "mean"), "`quantity` must be one of")
  two <- posterior_ranks(fit, FALSE, population = c("S1", "S2"),
                         probs = c(0.1, 0.9))
  p2 <- plot(two)
  expect_s3_class(p2$facet, "FacetWrap")
  expect_identical(p2$data$.lo, p2$data$q10)
  # No quantile columns, or draws instead of a summary: refused.
  bare <- out
  for (q in c("q2.5", "q50", "q97.5")) bare[[q]] <- NULL
  expect_error(plot(bare), "no quantile columns")
  draws <- posterior_ranks(fit, FALSE, population = "S1", summary = FALSE)
  expect_error(plot.mlumr_ranks(draws), "summary = FALSE")
})

test_that("plot() of rank probabilities is a rankogram, cumulative as lines", {
  fit <- .estimand_fit("binomial", "treatment", n_draws = 30L)
  probs <- posterior_rank_probs(fit, FALSE, population = "S1")
  p <- plot(probs)
  expect_s3_class(p, "ggplot")
  geoms <- .geoms(p)
  expect_identical(geoms, "GeomCol")
  # One population keeps its strip: the grid names the target.
  expect_s3_class(p$facet, "FacetGrid")
  expect_equal(nrow(p$data), 9L)
  sums <- tapply(p$data$probability, p$data$treatment, sum)
  expect_equal(as.vector(sums), rep(1, 3))
  cum <- plot(posterior_rank_probs(fit, FALSE, population = "S1",
                                   cumulative = TRUE))
  geoms <- .geoms(cum)
  expect_identical(geoms, c("GeomLine", "GeomPoint"))
  expect_equal(cum$data$probability[cum$data$rank == 3L], rep(1, 3))
  several <- plot(posterior_rank_probs(fit, FALSE, population = c("S1", "S2")))
  expect_s3_class(several$facet, "FacetGrid")
  expect_no_error(ggplot2::ggplot_build(several))
  bare <- probs
  for (k in 1:3) bare[[sprintf("p_rank[%d]", k)]] <- NULL
  expect_error(plot(bare), "no rank probabilities")
})

# A two-treatment fit with given marginal means in both populations, as the
# program reports them: the means and their stable logs.
.classic_extreme_fit <- function(family, log_a, log_b, log_q_a = NULL,
                                 log_q_b = NULL) {
  prefix <- get_family_config(family)$predict_prefix
  draws <- list()
  for (pop in c("index", "comparator")) {
    for (arm in c("index", "comparator")) {
      cell <- sprintf("%s_%s", arm, pop)
      l <- if (arm == "index") log_a else log_b
      draws[[sprintf("%s_%s", prefix, cell)]] <- exp(l)
      if (family == "binomial") {
        draws[[sprintf("log_p_%s", cell)]] <- l
        draws[[sprintf("log_q_%s", cell)]] <- if (arm == "index") log_q_a else
          log_q_b
      } else {
        draws[[sprintf("log_rate_%s", cell)]] <- l
      }
    }
    if (family == "binomial") {
      draws[[sprintf("lor_%s", pop)]] <- (log_a - log_q_a) - (log_b - log_q_b)
    }
    draws[[sprintf("delta_%s", pop)]] <- log_a - log_b
  }
  structure(list(draws = as.data.frame(draws), family = family,
                 link = get_family_config(family)$link_default,
                 model = "spfa",
                 data = list(covariates = "x", index_treatment = "A",
                             comparator_treatment = "B")),
            class = c("mlumr_fit", "list"))
}

test_that("two-treatment means that round to the same value still rank by their logs", {
  withr::local_seed(2026)
  # Marginal log odds near 40 and 41: both probabilities round to one.
  eta_a <- 40 + stats::rnorm(50, 0, 0.6)
  eta_b <- 40.5 + stats::rnorm(50, 0, 0.6)
  lp <- function(eta) .binary_log_probs(eta, "logit")
  fit <- .classic_extreme_fit("binomial", lp(eta_a)$event, lp(eta_b)$event,
                              lp(eta_a)$nonevent, lp(eta_b)$nonevent)
  expect_true(all(fit$draws$p_index_index == 1))
  lor <- marginal_effects(fit, population = "index", effect = "lor",
                          summary = FALSE)$lor_index
  for (lower in c(FALSE, TRUE)) {
    r <- posterior_ranks(fit, lower, population = "index", summary = FALSE)
    expect_identical(r[["rank[A, Index]"]] == 1L,
                     if (lower) lor < 0 else lor > 0)
    expect_false(any(r[["rank[A, Index]"]] == r[["rank[B, Index]"]]))
  }
  # Log rates of 800 and 801: both rates overflow.
  log_a <- 800 + stats::rnorm(50, 0, 0.6)
  log_b <- 800.5 + stats::rnorm(50, 0, 0.6)
  counts <- .classic_extreme_fit("poisson", log_a, log_b)
  expect_true(all(is.infinite(counts$draws$rate_index_comparator)))
  delta <- marginal_effects(counts, population = "comparator",
                            summary = FALSE)$delta_comparator
  r <- posterior_ranks(counts, FALSE, population = "comparator",
                       summary = FALSE)
  expect_identical(r[["rank[A, Comparator]"]] == 1L, delta > 0)
  expect_false(any(r[["rank[A, Comparator]"]] == r[["rank[B, Comparator]"]]))
})

test_that("two-treatment means that round to the same value rank by their logs in newdata", {
  withr::local_seed(2026)
  target <- data.frame(x = c(-1, 0, 1))
  for (case in list(list("binomial", "logit", 40, "lor", 0),
                    list("poisson", "log", 800, "rr", 1),
                    list("normal", "log", 800, "md", 0))) {
    fit <- .classic_newdata_fit(50L)
    fit$family <- case[[1]]
    fit$link <- case[[2]]
    fit$draws$mu_index <- case[[3]] + stats::rnorm(50, 0, 0.6)
    fit$draws$mu_comparator <- case[[3]] + 0.5 + stats::rnorm(50, 0, 0.6)
    fit$draws[["beta_index[1]"]] <- stats::rnorm(50, 0, 0.1)
    fit$draws[["beta_comparator[1]"]] <- stats::rnorm(50, 0, 0.1)
    effect <- marginal_effects(fit, newdata = target, effect = case[[4]],
                               summary = FALSE)[[1L]]
    r <- posterior_ranks(fit, FALSE, newdata = target, summary = FALSE)
    expect_identical(r[["rank[A, Target]"]] == 1L, effect > case[[5]],
                     label = case[[1]])
    expect_false(any(r[["rank[A, Target]"]] == r[["rank[B, Target]"]]),
                 label = case[[1]])
  }
})

test_that("survival that rounds to one still ranks by the cumulative hazard", {
  fit <- .classic_surv_fit(40L)
  withr::local_seed(2026)
  h_a <- stats::rlnorm(40, log(1e-20), 0.3)
  h_b <- stats::rlnorm(40, log(1e-20), 0.3)
  fit$draws[["cumhaz_index_index[2]"]] <- h_a
  fit$draws[["cumhaz_comparator_index[2]"]] <- h_b
  fit$draws[["surv_index_index[2]"]] <- exp(-h_a)
  fit$draws[["surv_comparator_index[2]"]] <- exp(-h_b)
  expect_true(all(fit$draws[["surv_index_index[2]"]] == 1))
  r <- posterior_ranks(fit, FALSE, population = "index", times = 2,
                       summary = FALSE)
  expect_identical(r[["rank[A, Index]"]] == 1L, h_a < h_b)
})

test_that("treatments of one arm each rank on the stable scale whatever `effect` names", {
  fit <- .estimand_fit("binomial", "treatment", n_draws = 20L)
  pop <- .pop_of(fit, "S1")
  withr::local_seed(2026)
  eta <- list(800 + stats::rnorm(20), 800.5 + stats::rnorm(20), 0)
  for (j in 1:3) {
    lp <- .binary_log_probs(rep_len(eta[[j]], 20), "logit")
    fit$draws[[sprintf("p_pop[%d,%d]", j, pop)]] <- exp(lp$event)
    fit$draws[[sprintf("log_p_pop[%d,%d]", j, pop)]] <- lp$event
    fit$draws[[sprintf("log_q_pop[%d,%d]", j, pop)]] <- lp$nonevent
  }
  # The log probabilities of A and B are both zero.
  expect_true(all(fit$draws[[sprintf("log_p_pop[1,%d]", pop)]] == 0))
  for (eff in c("lor", "rd", "rr")) {
    r <- posterior_ranks(fit, FALSE, population = "S1", effect = eff,
                         summary = FALSE)
    expect_identical(r[["rank[A, S1]"]] == 1L, eta[[1]] > eta[[2]],
                     label = eff)
  }
})

test_that("two-treatment fits saved by 0.2.2 rank under their labels", {
  # 0.2.2 stored each label as its column gave it: here a number and a
  # factor, whose c() is two codes.
  as_022 <- function(fit) {
    fit$data$index_treatment <- 1
    fit$data$comparator_treatment <- factor("Placebo")
    fit
  }
  fit <- as_022(.classic_rank_fit())
  probs <- posterior_rank_probs(fit, lower_better = FALSE,
                                population = "index")
  expect_identical(probs$treatment, c("1", "Placebo"))
  rd <- fit$draws$rd_index
  expect_equal(probs[["p_rank[1]"]], c(mean(rd > 0), mean(rd <= 0)))
  ranks <- posterior_ranks(fit, lower_better = FALSE, population = "index",
                           summary = FALSE)
  expect_true(all(c("rank[1, Index]", "rank[Placebo, Index]") %in%
                    names(ranks)))
  expect_false(anyDuplicated(names(ranks)) > 0L)

  surv <- as_022(.classic_surv_fit())
  d <- surv$draws
  rmst <- posterior_rank_probs(surv, lower_better = FALSE,
                               population = "index", type = "rmst")
  expect_identical(rmst$treatment, c("1", "Placebo"))
  expect_equal(rmst[["p_rank[1]"]][1L],
               mean(d$rmst_index_index > d$rmst_comparator_index))
  at2 <- posterior_ranks(surv, lower_better = FALSE,
                         population = "comparator", type = "survival",
                         times = 2, summary = FALSE)
  expect_identical(
    at2[["rank[1, Comparator]"]] == 1L,
    d[["surv_index_comparator[2]"]] > d[["surv_comparator_comparator[2]"]]
  )
})
