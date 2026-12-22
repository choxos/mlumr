# Fitting the joint law of two subgroup tables of one cohort
# (set_agd(subgroup_method = "joint")): the Stan data, the pointwise unit,
# the pooling over an estimated latent correlation, the refusals and, with
# the package's compiled program, the parity of the Stan law with the R law
# and the recovery of known coefficients.

.jf_agd <- function(method = "joint", n2 = c(120, 80), r = c(60, 20, 40, 30, 30),
                    ...) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, n2), r = r,
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), subgroup = "sub",
          subgroup_method = method, ...)
}

.jf_ipd <- function(n = 300) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(n)
  set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                     x2 = stats::rbinom(n, 1, stats::plogis(1.2 * x1))),
          "trt", "y", c("x1", "x2"))
}

# `cor = NULL`: the latent correlation is estimated from the patients.
.jf_data <- function(agd = .jf_agd(), n_int = 64L, cor = NULL) {
  suppressWarnings(add_integration(
    combine_data(.jf_ipd(), agd), n_int = n_int, verbose = FALSE, cor = cor,
    cor_adjust = if (is.null(cor)) "spearman" else "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

.jf_cor <- function(r = 0.3) matrix(c(1, r, r, 1), 2L)

.jf_stan <- function(dat, qr = FALSE, model = "spfa") {
  layout <- .build_layout(dat, model = model)
  .mlumr_build_stan_data(dat, "binomial", check_link("binomial", NULL),
                         prior_intercept = default_prior_intercept(),
                         prior_beta = default_prior_beta(),
                         prior_sigma = default_prior_sigma(), qr = qr,
                         model = model, layout = layout)$stan_data
}

# A backend that returns `S` draws per call, the call's number in
# `beta_tilde` but for `beta_tilde[2]`, the draw's position, and log
# likelihood columns from `ll(call)`.
.jf_backend <- function(env, S = 8L, ll = NULL) {
  function(engine, model_name, stan_data, chains, ...) {
    env$calls <- (env$calls %||% 0L) + 1L
    env$sent[[env$calls]] <- stan_data
    v <- .program_variable_names(model_name, stan_data)
    n <- S * chains
    draws <- as.data.frame(matrix(0, n, length(v), dimnames = list(NULL, v)),
                           optional = TRUE)
    draws[grep("^beta_tilde", v)] <- env$calls
    # Intercepts and slopes that differ by call, so that each node's draws
    # give their own estimands.
    draws[grep("^(mu|beta)\\[", v)] <- env$calls / 10
    # The position of each draw in its fit.
    draws[["beta_tilde[2]"]] <- seq_len(n)
    if (!is.null(ll)) {
      cols <- grep("^log_lik_", v, value = TRUE)
      draws[cols] <- ll(env$calls, n, length(cols))
    }
    list(native_fit = NULL, draws = draws, chain_ids = rep(seq_len(chains), each = S),
         summary_df = data.frame(variable = v, mean = 0, sd = 0, `2.5%` = 0,
                                 `97.5%` = 0, Rhat = 1 + env$calls / 100,
                                 n_eff = 1000 - env$calls, ess_tail = 1000,
                                 check.names = FALSE),
         n_divergent = env$calls - 1L, n_max_td = 0L,
         n_chains_requested = chains, n_chains_returned = chains)
  }
}

.jf_fit <- function(data, env, ..., S = 8L, ll = NULL) {
  local_mocked_bindings(.mlumr_fit_backend = .jf_backend(env, S, ll),
                        .package = "mlumr")
  suppressWarnings(mlumr(data, ..., chains = 1, iter = S + 1L, warmup = 1,
                         seed = 2026, refresh = 0, verbose = FALSE))
}

test_that("the cohort leaves the aggregate rows and enters as a joint arm", {
  dat <- .jf_data(cor = .jf_cor())
  sd <- .jf_stan(dat)
  cells <- dat$joint_cells[["1"]]
  expect_identical(sd$n_agd_rows, 0L)
  expect_identical(dim(sd$X_int)[[1L]], 0L)
  expect_length(sd$n_agd, 0L)
  expect_length(sd$r_agd, 0L)
  expect_identical(sd$G, 1L)
  expect_identical(unname(sd$H[1, ]), c(200L, 100L, 80L))
  expect_identical(unname(sd$R[1, ]), c(60L, 40L, 30L))
  expect_identical(unname(sd$log_pi[1, ]), unname(cells$log_pi))
  expect_identical(unname(sd$q_joint[1, ]), unname(cells$q))
  expect_identical(unname(sd$cell_in[1, ]), rep(1L, 4L))
  # The cohort's population is listed after the (no) ordinary rows.
  expect_identical(as.vector(sd$pop_agd), 2L)
  expect_identical(as.vector(sd$joint_row), 1L)
  for (c in 1:4) {
    centered <- sweep(cells$X[c, , ], 2L, sd$cov_center)
    expect_identical(unname(sd$X_cell[1, c, , ]), unname(centered))
    expect_identical(unname(sd$Xq_cell[1, c, , ]), unname(cbind(0, 1, centered)))
  }
  # A fit without joint arms sends empty fields and keeps its rows.
  prim <- .jf_stan(.jf_data(.jf_agd("primary", subgroup_primary = "x1"),
                            cor = .jf_cor()))
  expect_identical(prim$G, 0L)
  expect_identical(prim$n_agd_rows, 2L)
  expect_identical(dim(prim$Xq_cell), c(0L, 4L, 64L, as.integer(prim$nB)))
  expect_null(prim$joint_row)
})

test_that("the rotation reads the patients and the cells, not the record", {
  dat <- .jf_data(cor = .jf_cor())
  sd <- .jf_stan(dat, qr = TRUE)
  raw <- .jf_stan(dat, qr = FALSE)
  design <- rbind(raw$Xq_ipd, do.call(rbind, lapply(1:4, function(c) {
    raw$Xq_cell[1, c, , ]
  })))
  r <- qr.R(qr(design)) / sqrt(nrow(design) - 1)
  expect_equal(unname(abs(solve(sd$R_inv))), unname(abs(r)),
               tolerance = 1e-12)
  for (c in 1:4) {
    expect_equal(sd$Xq_cell[1, c, , ] %*% solve(sd$R_inv),
                 raw$Xq_cell[1, c, , ], tolerance = 1e-10,
                 ignore_attr = TRUE)
  }
  # A cell of probability zero is no row of the rotation.
  parts <- .joint_stan_parts(dat, raw, .build_layout(dat, model = "spfa"))
  parts$design[1, 4, , ] <- 0
  out <- .mlumr_qr_design(raw, modifyList(.build_layout(dat, model = "spfa"),
                                          list(mu_agd = integer(0),
                                               pop_agd = integer(0))),
                          qr = TRUE, cells = parts$design)
  three <- rbind(raw$Xq_ipd, do.call(rbind, lapply(1:3, function(c) {
    raw$Xq_cell[1, c, , ]
  })))
  expect_equal(unname(abs(solve(out$R_inv))),
               unname(abs(qr.R(qr(three)) / sqrt(nrow(three) - 1))),
               tolerance = 1e-12)
  expect_true(all(out$Xq_cell[1, 4, , ] == 0))
})

test_that("each cohort is one pointwise unit under every unit", {
  env <- new.env()
  dat <- .jf_data(cor = .jf_cor())
  fit <- .jf_fit(dat, env, ll = function(k, n, m) -seq_len(n * m) / 100)
  expect_identical(env$calls, 1L)
  ll <- extract_log_lik(fit)
  n_ipd <- fit$stan_data$n_ipd
  expect_identical(ncol(ll), n_ipd + 1L)
  expect_identical(unname(ll[, n_ipd + 1L]),
                   unname(fit$draws[["log_lik_joint[1]"]]))
  for (unit in c("observation", "arm", "aggregate")) {
    g <- .log_lik_units(fit, unit)$groups
    expect_identical(g[[length(g)]], n_ipd + 1L, info = unit)
  }
})

test_that("an estimated correlation is fitted at three nodes and pooled 1 : 4 : 1", {
  dat <- .jf_data()
  cl <- dat$joint_cells[["1"]]
  expect_identical(cl$cor_source, "estimated")
  nodes <- .joint_pooling_nodes(dat)
  se_z <- cl$rho_se / (1 - cl$rho^2)
  expect_equal(nodes$z, atanh(cl$rho) + c(-1, 0, 1) * sqrt(3) * se_z,
               tolerance = 1e-14)
  expect_identical(nodes$rho[[2L]], cl$rho)
  expect_equal(nodes$rho[c(1L, 3L)], tanh(nodes$z[c(1L, 3L)]), tolerance = 1e-15)
  expect_identical(nodes$weight, c(1, 4, 1) / 6)
  # Each node's data read the node's correlation, and the middle node's
  # points are those of the data.
  for (k in 1:3) {
    nd <- .joint_node_data(dat, nodes, k)
    expect_identical(nd$joint_cells[["1"]]$rho, nodes$rho[[k]])
    expect_identical(nd$joint_cells[["1"]]$cor_source, "node")
  }
  expect_identical(.joint_node_data(dat, nodes, 2L)$integration_points,
                   dat$integration_points)
  env <- new.env()
  fit <- .jf_fit(dat, env, S = 10L)
  expect_identical(env$calls, 3L)
  sent_rho <- vapply(env$sent, function(s) {
    pi <- exp(s$log_pi[1, ])
    pi[[1L]] * pi[[4L]] / (pi[[2L]] * pi[[3L]])
  }, numeric(1))
  expect_true(sent_rho[[1L]] < sent_rho[[2L]] && sent_rho[[2L]] < sent_rho[[3L]])
  # m = floor(10 / 4) = 2: draws 4 and 8 of each outer node, the first 8
  # of the middle one.
  node <- fit$draws[["beta_tilde[1]"]]
  expect_identical(as.vector(table(node)), c(2L, 8L, 2L))
  expect_identical(fit$draws[["beta_tilde[2]"]], c(4L, 8L, 1:8, 4L, 8L))
  expect_identical(fit$joint_pool$draw_node, rep(1:3, c(2L, 8L, 2L)))
  expect_identical(fit$joint_pool$nodes$draws, c(2L, 8L, 2L))
  expect_identical(fit$chain_ids, rep(1:3, c(2L, 8L, 2L)))
  expect_null(fit$stanfit)
  expect_length(fit$joint_pool$fits, 3L)
  # The summary takes the worst node's Rhat and effective sample size.
  expect_equal(unique(fit$summary$Rhat), 1.03)
  expect_equal(unique(fit$summary$n_eff), 997)
  expect_message(suppressWarnings(check_diagnostics(fit)),
                 "the worst of the three", fixed = TRUE)
  expect_output(print(fit), "pooled 1 : 4 : 1 (2 + 8 + 2 draws)", fixed = TRUE)
})

test_that("LOO of a pooled fit mixes the nodes; WAIC and DIC are refused", {
  env <- new.env()
  ll <- function(k, n, m) {
    withr::with_seed(2026 + k, matrix(-stats::rexp(n * m, 1 + k / 3), n, m))
  }
  fit <- .jf_fit(.jf_data(), env, S = 40L, ll = ll)
  got <- suppressWarnings(calculate_loo(fit))
  per <- lapply(fit$joint_pool$fits, function(f) {
    suppressWarnings(calculate_loo(f))
  })
  w <- c(1, 4, 1) / 6
  e <- sapply(per, function(l) l$pointwise[, "elpd_loo"])
  expect_equal(got$pointwise[, "elpd_loo"], log(exp(e) %*% w)[, 1],
               tolerance = 1e-12)
  lpd <- sapply(per, function(l) {
    l$pointwise[, "elpd_loo"] + l$pointwise[, "p_loo"]
  })
  expect_equal(got$pointwise[, "p_loo"],
               log(exp(lpd) %*% w)[, 1] - log(exp(e) %*% w)[, 1],
               tolerance = 1e-12)
  expect_equal(got$estimates["elpd_loo", "Estimate"],
               sum(log(exp(e) %*% w)), tolerance = 1e-12)
  k <- sapply(per, function(l) l$diagnostics$pareto_k)
  expect_identical(got$diagnostics$pareto_k, apply(k, 1L, max))
  expect_identical(attr(got, "pareto_k_nodes"), k)
  expect_error(calculate_waic(fit), "calculate_waic() is refused for a fit pooled",
               fixed = TRUE)
  expect_error(calculate_dic(fit), "calculate_dic() is refused for a fit pooled",
               fixed = TRUE)
  expect_error(calculate_loo(fit, moment_match = TRUE),
               "a fit pooled over the nodes of an estimated correlation has three",
               fixed = TRUE)
  expect_error(calculate_loo(fit, moment_match = TRUE),
               paste0("A node fit's leave-one-out holds that node's correlation ",
                      "fixed, so it describes that node's model, not the pooled ",
                      "one."), fixed = TRUE)
})

test_that("an estimate without a standard error is fitted once, and says so", {
  dat <- .jf_data()
  dat$joint_cells[["1"]]$rho_se <- NA_real_
  dat$integration_specs$studies[[1L]]$latent_se[["x1\rx2"]] <- NA_real_
  expect_message(expect_null(.joint_pooling_nodes(dat)),
                 "its standard error is not available, so the joint law is fitted once",
                 fixed = TRUE)
  env <- new.env()
  fit <- suppressMessages(.jf_fit(dat, env))
  expect_identical(env$calls, 1L)
  expect_null(fit$joint_pool)
  expect_output(print(fit), paste0(
    "estimated from patient-level data; its standard error is not available, ",
    "so this is one fit at the estimate and its uncertainty is not in the ",
    "posterior"
  ), fixed = TRUE)
  expect_output(print(dat), "standard error not defined", fixed = TRUE)
})

test_that("imputed data pool each imputation over its own estimate", {
  frame <- function(k) {
    i <- seq_len(60)
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 60),
               x1 = round(sin(1.3 * i) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k) > 0))
  }
  ipd <- suppressWarnings(set_ipd(imputations(frame(1), frame(2)), "trt",
                                  "y", c("x1", "x2")))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, .jf_agd()), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  env <- new.env()
  fit <- suppressMessages(.jf_fit(dat, env))
  expect_s3_class(fit, "mlumr_mi_fit")
  # Three node fits per imputation, each at its imputation's estimate.
  expect_identical(env$calls, 6L)
  for (k in 1:2) {
    f <- fit$fits[[k]]
    cl <- dat$imputations[[k]]$joint_cells[["1"]]
    expect_identical(f$joint_pool$nodes$rho[[2L]], cl$rho)
    expect_identical(f$joint_pool$nodes, transform(
      .joint_pooling_nodes(dat$imputations[[k]]), draws = c(2L, 8L, 2L)
    ), ignore_attr = TRUE)
  }
  expect_false(identical(fit$fits[[1L]]$joint_pool$nodes$rho,
                         fit$fits[[2L]]$joint_pool$nodes$rho))
  # Each imputation says where it was fitted.
  shown <- capture.output(print(fit))
  for (k in 1:2) {
    expect_true(any(grepl(sprintf(
      "imputation %d, AgD_Study (B): joint law of `x1` and `x2` at latent correlation %s",
      k, format(signif(fit$fits[[k]]$joint_pool$nodes$rho[[2L]], 4L))
    ), shown, fixed = TRUE)), info = paste("imputation", k))
  }
  # The mixed draws hold each imputation's pooled draws.
  me <- marginal_effects(fit)
  expect_true(all(is.finite(me$mean)))
  expect_message(suppressWarnings(check_diagnostics(fit$fits[[1L]])),
                 "the worst of the three", fixed = TRUE)
})

# Data of the second shape: a joint arm of treatment C in study S3, beside
# an ordinary arm of B in study S4.
.jf_network <- function() {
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
  dat <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)),
               tables)
  )
  suppressWarnings(add_integration(
    dat, n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

test_that("a pooled fit of the second shape reads each node's cells", {
  dat <- .jf_network()
  env <- new.env()
  fit <- .jf_fit(dat, env, model = "spfa")
  expect_identical(env$calls, 3L)
  sd <- fit$stan_data
  pop <- fit$layout$pop_agd[sd$joint_row]
  jrows <- which(fit$layout$pop_agd == pop)
  rows <- .target_rows(fit, pop)
  expect_length(rows$by_node, 3L)
  expect_identical(rows$draw_node, fit$joint_pool$draw_node)
  for (k in 1:3) {
    expect_identical(rows$by_node[[k]],
                     .joint_target_rows(fit$joint_pool$fits[[k]], jrows))
  }
  # The nodes' cells differ, so the split matters.
  expect_false(isTRUE(all.equal(rows$by_node[[1L]]$x, rows$by_node[[3L]]$x)))
  mu <- grep("^mu\\[", names(fit$draws), value = TRUE)[[4L]]
  a <- fit$draws[[mu]]
  beta <- as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")])
  m <- .standardize_rows(fit, a, beta, rows)
  for (k in 1:3) {
    i <- which(fit$joint_pool$draw_node == k)
    node <- fit$joint_pool$fits[[k]]
    mk <- .standardize_rows(node, a[i], beta[i, , drop = FALSE],
                            .joint_target_rows(node, jrows))
    expect_equal(m$mean[i], mk$mean, tolerance = 1e-15)
    expect_equal(m$log_q[i], mk$log_q, tolerance = 1e-15)
  }
  # Draws other than those stored are refused.
  expect_error(.standardize_rows(fit, a[-1], beta[-1, , drop = FALSE], rows),
               "the draws of a pooled fit are not those stored", fixed = TRUE)
  me <- marginal_effects(fit, population = "S3")
  expect_true(all(is.finite(me$mean)))
  expect_s3_class(predict(fit, population = "S3"), "data.frame")
})

test_that("the mean over studies of a pooled fit reads each node's cells", {
  fit <- .jf_fit(.jf_network(), new.env(), model = "spfa")
  pop <- fit$layout$pop_agd[fit$stan_data$joint_row]
  rows <- .target_rows(fit, pop)
  a <- fit$draws[["mu[4]"]]
  beta <- as.matrix(fit$draws[c("beta[1,1]", "beta[1,2]")])
  fit$draws[["tau[1]"]] <- seq(0.2, 1, length.out = nrow(fit$draws))
  for (link in c("logit", "cloglog", "probit")) {
    fit$link <- link
    m <- .between_study_mean(fit, a, beta, rows)
    for (k in 1:3) {
      i <- which(fit$joint_pool$draw_node == k)
      node <- fit$joint_pool$fits[[k]]
      node$link <- link
      node$draws <- fit$draws[i, ]
      mk <- .between_study_mean(node, a[i], beta[i, , drop = FALSE],
                                .target_rows(node, pop))
      expect_equal(m$log[i], mk$log, tolerance = 1e-14,
                   label = paste(link, "node", k))
      expect_equal(m$log_q[i], mk$log_q, tolerance = 1e-14)
    }
  }
})

test_that("patient-level leave-one-out means of a pooled fit are mixed by node", {
  skip_if_not_installed("loo")
  # Each node's fitted means do not vary over its draws, so a node's
  # leave-one-out mean is its fitted mean whatever its weights.
  fit <- .jf_fit(.jf_data(cor = NULL), new.env(), S = 40L, ll = function(k, n, m) {
    withr::with_seed(2026 + k, matrix(stats::rnorm(n * m, -k, 0.2), n))
  })
  w <- c(1, 4, 1) / 6
  mu <- vapply(fit$joint_pool$fits, function(f) {
    suppressMessages(.ipd_fitted_means(f, aux = FALSE))$mu[1L, ]
  }, numeric(300))
  y <- fit$stan_data$y_ipd
  want <- as.vector(mu %*% w)
  mse <- suppressMessages(suppressWarnings(
    loo::loo_predictive_metric(fit, metric = "mse")
  ))
  expect_equal(mse$estimate, mean((y - want)^2), tolerance = 1e-12)
  r2 <- suppressMessages(suppressWarnings(loo_R2(fit, summary = FALSE)))
  bb <- withr::with_seed(2026, matrix(stats::rexp(nrow(fit$draws) * 300),
                                      nrow(fit$draws), 300))
  expect_equal(as.vector(as.matrix(r2)),
               .loo_r2_from_weights(y, want, bb / rowSums(bb)),
               tolerance = 1e-10)
  # The result of calculate_loo() carries no node's weights as its own.
  loo <- suppressWarnings(calculate_loo(fit, save_psis = TRUE))
  per <- attr(loo, "node_loo")
  expect_null(loo$psis_object)
  expect_s3_class(per[[2L]]$psis_object, "psis")
  expect_identical(loo$diagnostics$n_eff,
                   do.call(pmin, lapply(per, function(l) l$diagnostics$n_eff)))
  expect_output(print(loo), "elpd_loo")
})

test_that("joint arms with different estimated correlations are refused", {
  dat <- .jf_data()
  cl <- dat$joint_cells[["1"]]
  dat$joint_cells[["2"]] <- utils::modifyList(cl, list(rho = cl$rho / 2))
  expect_error(.joint_pooling_nodes(dat), "are not one estimate", fixed = TRUE)
})

test_that("a supplied correlation gives one fit, and says so", {
  env <- new.env()
  fit <- .jf_fit(.jf_data(cor = .jf_cor(0.3)), env)
  expect_identical(env$calls, 1L)
  expect_null(fit$joint_pool)
  expect_output(print(fit), paste0(
    "AgD_Study (B): joint law of `x1` and `x2` at latent correlation"
  ), fixed = TRUE)
  expect_output(summary(fit), "its uncertainty is not in the posterior",
                fixed = TRUE)
})

test_that("comparisons across readings of an arm are refused", {
  env <- new.env()
  joint <- .jf_fit(.jf_data(cor = .jf_cor()), env)
  prim <- .jf_fit(.jf_data(.jf_agd("primary", subgroup_primary = "x1"),
                           cor = .jf_cor()), env)
  for (criterion in c("dic", "loo", "waic")) {
    expect_error(
      compare_models(joint = joint, primary = prim, criterion = criterion),
      paste0("compare_models() cannot compare joint, which reads arm ",
             "AgD_Study (B) through the joint law of its two tables, with ",
             "primary, which reads it through single tables or its overall ",
             "row: the two predict different reported outcomes"),
      fixed = TRUE, info = criterion
    )
  }
})

test_that("naive(), stc() and check_integration() read a joint arm", {
  dat <- .jf_data(cor = .jf_cor())
  expect_s3_class(suppressMessages(naive(dat)), "mlumr_naive")
  expect_s3_class(suppressMessages(stc(dat)), "mlumr_stc")
  # check_integration() judges the arm's cells
  # (test-integration-check-joint.R).
  ck <- check_integration(dat, verbose = FALSE,
                          x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                          x2 = distr(qbern, prob = x2_mean))
  expect_identical(sort(unique(ck$cells$cell)), c("00", "01", "10", "11"))
})

test_that("the population of a joint arm reads the reported cohort", {
  dat <- .jf_data(.jf_agd(n2 = c(110, 90)), cor = .jf_cor())
  env <- new.env()
  fit <- .jf_fit(dat, env)
  sd <- fit$stan_data
  rows <- .joint_target_rows(fit, 1L)
  mix <- .joint_mixture(dat$joint_cells[["1"]], "reported")
  expect_equal(rows$w, unname(mix$w), tolerance = 1e-15)
  expect_equal(rows$x, sweep(mix$X, 2L, sd$cov_center), tolerance = 1e-15,
               ignore_attr = TRUE)
  # The reported cohort holds 90 of 200 patients in `x2 == 1`.
  expect_equal(sum(rows$w * (rows$x[, 2] + sd$cov_center[[2L]])), 0.45,
               tolerance = 1e-12)
  # marginal_effects() and predict() read the program's population draws.
  expect_s3_class(marginal_effects(fit), "data.frame")
  expect_true(is.list(predict(fit)) || is.data.frame(predict(fit)))
  expect_s3_class(compare_populations(fit$data), "mlumr_population_comparison")
})

# The package's compiled program --------------------------------------------------

# A stanfit of the binary program bound to `sd`, for its log density.
.jf_stanfit <- function(sd) {
  suppressWarnings(suppressMessages(rstan::sampling(
    stanmodels$mlumr_binary, data = sd, chains = 1, iter = 1,
    algorithm = "Fixed_param", refresh = 0, seed = 2026
  )))
}

# The R law summed over cohorts at the coefficients `b` (qr = FALSE, so the
# design multiplies `b` itself), each cell's risk and its complement on the
# log scale of the link, as the program forms them.
.jf_r_law <- function(sd, b) {
  lse <- function(x) {
    m <- max(x)
    if (m == -Inf) -Inf else m + log(sum(exp(x - m)))
  }
  sum(vapply(seq_len(sd$G), function(g) {
    lu <- lv <- numeric(4)
    for (c in 1:4) {
      if (sd$cell_in[g, c] == 0L) next
      lp <- .binary_log_probs(as.vector(sd$Xq_cell[g, c, , ] %*% b),
                              c("logit", "probit", "cloglog")[[sd$link]])
      lu[[c]] <- lse(lp$event) - log(length(lp$event))
      lv[[c]] <- lse(lp$nonevent) - log(length(lp$nonevent))
    }
    log_pi <- ifelse(sd$cell_in[g, ] == 1L, sd$log_pi[g, ], -Inf)
    .joint_log_law(exp(lu), log_pi, sd$H[g, ], sd$R[g, ], log_u = lu,
                   log_v = lv)
  }, numeric(1)))
}

# The cohort's population (population 2) in the generated quantities
# against the R mean over its reported mixture of cells, for both
# intercepts.
.jf_expect_population <- function(sd, gq, info) {
  rows <- .joint_target_rows(list(stan_data = sd), 1L)
  link <- c("logit", "probit", "cloglog")[[sd$link]]
  for (a in 1:2) {
    eta <- gq$mu[[a]] + as.vector(rows$x %*% gq$beta[sd$slope_of_mu[[a]], ])
    lp <- .binary_log_probs(eta, link)
    lse <- function(x) {
      m <- max(x)
      m + log(sum(exp(x - m)))
    }
    # Absolute: a log probability near zero carries rounding of 1e-15.
    expect_lt(abs(gq$log_p_pop[a, 2L] - lse(lp$event + log(rows$w))), 1e-10,
              label = paste(info, a, "log_p_pop"))
    expect_lt(abs(gq$log_q_pop[a, 2L] - lse(lp$nonevent + log(rows$w))), 1e-10,
              label = paste(info, a, "log_q_pop"))
  }
}

test_that("the program's law is the R law, in value and gradient", {
  skip_on_cran()
  base <- .jf_stan(.jf_data(cor = .jf_cor(0.4)))
  cases <- list(
    reported = list(),
    no_events = list(R = c(0L, 0L, 0L)),
    all_events = list(R = c(200L, 100L, 80L)),
    margin_ends = list(R = c(100L, 0L, 80L)),
    structural_zero = list(R = c(60L, 40L, 20L), cell_in = c(0L, 1L, 1L, 1L)),
    full_split = list(H = c(200L, 200L, 80L), R = c(70L, 70L, 30L))
  )
  worst <- worst_grad <- 0
  for (nm in names(cases)) {
    for (link in 1:3) {
      sd <- base
      sd$link <- link
      cs <- cases[[nm]]
      if (!is.null(cs$H)) sd$H[1, ] <- cs$H
      if (!is.null(cs$R)) sd$R[1, ] <- cs$R
      if (!is.null(cs$cell_in)) {
        sd$cell_in[1, ] <- cs$cell_in
        off <- cs$cell_in == 0L
        sd$log_pi[1, off] <- 0
        sd$Xq_cell[1, off, , ] <- 0
        sd$X_cell[1, off, , ] <- 0
        sd$q_joint[1, off] <- 0
        sd$q_joint[1, ] <- sd$q_joint[1, ] / sum(sd$q_joint[1, ])
      }
      if (nm == "full_split") {
        # Every patient in the designated level of the first split: cells
        # 01 and 00 hold no one, whatever their probabilities.
        sd$q_joint[1, ] <- c(0.4, 0.6, 0, 0)
      }
      off_sd <- sd
      off_sd$H[1, ] <- 0L
      off_sd$R[1, ] <- 0L
      with_law <- .jf_stanfit(sd)
      without <- .jf_stanfit(off_sd)
      np <- rstan::get_num_upars(with_law)
      u <- withr::with_seed(2026 + link, rbind(
        matrix(stats::rnorm(4 * np, sd = 0.5), 4),
        c(-6, rep(1.5, np - 1)), c(5, rep(-1, np - 1))
      ))
      for (i in seq_len(nrow(u))) {
        info <- sprintf("%s, link %d, point %d", nm, link, i)
        stan <- rstan::log_prob(with_law, u[i, ]) - rstan::log_prob(without, u[i, ])
        r <- .jf_r_law(sd, u[i, ])
        expect_equal(stan, r, tolerance = 1e-10, scale = 1, info = info)
        worst <- max(worst, abs(stan - r))
        # The generated quantities: the cohort's term, and the estimands of
        # its population over its reported mixture of cells.
        gq <- rstan::constrain_pars(with_law, u[i, ])
        expect_equal(gq$log_lik_joint[[1L]], r, tolerance = 1e-10, scale = 1,
                     info = info)
        .jf_expect_population(sd, gq, info)
        g <- rstan::grad_log_prob(with_law, u[i, ]) -
          rstan::grad_log_prob(without, u[i, ])
        fd <- vapply(seq_len(np), function(j) {
          h <- 1e-5 * max(1, abs(u[i, j]))
          up <- dn <- u[i, ]
          up[j] <- up[j] + h
          dn[j] <- dn[j] - h
          (.jf_r_law(sd, up) - .jf_r_law(sd, dn)) / (2 * h)
        }, numeric(1))
        # Under the probit link the program's reverse mode differs from
        # central differences of its own log density by about 1e-6 of the
        # gradient in the tails (the derivative of std_normal_lcdf(), which
        # the ordinary rows read too), so it is held to 1e-5 there.
        expect_equal(as.vector(g), fd, tolerance = if (link == 2) 1e-5 else 1e-6,
                     scale = max(1, max(abs(fd))), info = info)
        worst_grad <- max(worst_grad, max(abs(as.vector(g) - fd)) /
                            max(1, max(abs(fd))))
      }
    }
  }
  # Under the QR rotation the likelihood reads `Xq_cell` and the generated
  # quantities `X_cell`; both give the R law.
  qr_sd <- .jf_stan(.jf_data(cor = .jf_cor(0.4)), qr = TRUE)
  with_law <- .jf_stanfit(qr_sd)
  off_sd <- qr_sd
  off_sd$H[1, ] <- 0L
  off_sd$R[1, ] <- 0L
  without <- .jf_stanfit(off_sd)
  np <- rstan::get_num_upars(with_law)
  u <- withr::with_seed(2026, matrix(stats::rnorm(3 * np, sd = 0.5), 3))
  for (i in seq_len(nrow(u))) {
    info <- sprintf("qr, point %d", i)
    stan <- rstan::log_prob(with_law, u[i, ]) - rstan::log_prob(without, u[i, ])
    gq <- rstan::constrain_pars(with_law, u[i, ])
    expect_equal(stan, .jf_r_law(qr_sd, u[i, ]), tolerance = 1e-10, scale = 1,
                 info = info)
    expect_equal(gq$log_lik_joint[[1L]], stan, tolerance = 1e-10, scale = 1,
                 info = info)
    .jf_expect_population(qr_sd, gq, info)
  }
  message(sprintf("parity: largest |Stan - R| %.3g; gradient %.3g", worst,
                  worst_grad))
})

test_that("a simulated joint cohort recovers its coefficients", {
  skip_on_cran()
  withr::local_seed(2026)
  rho <- 0.4
  beta <- c(0.8, -0.6)
  mu <- c(A = -0.5, B = -1)
  x_of <- function(n) {
    z <- matrix(stats::rnorm(2 * n), n) %*% chol(matrix(c(1, rho, rho, 1), 2))
    cbind(x1 = z[, 1], x2 = as.numeric(z[, 2] > stats::qnorm(0.6)))
  }
  xi <- x_of(600)
  ipd <- data.frame(trt = "A", xi,
                    y = stats::rbinom(600, 1, stats::plogis(mu[["A"]] + xi %*% beta)))
  xa <- x_of(3000)
  ya <- stats::rbinom(3000, 1, stats::plogis(mu[["B"]] + xa %*% beta))
  lv1 <- xa[, 1] >= 0
  lv2 <- xa[, 2] == 1
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(3000, sum(!lv1), sum(lv1), sum(!lv2), sum(lv2)),
    r = c(sum(ya), sum(ya[!lv1]), sum(ya[lv1]), sum(ya[!lv2]), sum(ya[lv2])),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), subgroup = "sub",
                 subgroup_method = "joint")
  dat <- suppressWarnings(add_integration(
    combine_data(set_ipd(ipd, "trt", "y", c("x1", "x2")), agd), n_int = 64,
    verbose = FALSE, cor = .jf_cor(rho), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  fit <- suppressWarnings(mlumr(dat, model = "relaxed", chains = 2, iter = 1500,
                                warmup = 750, seed = 2026, refresh = 0,
                                verbose = FALSE, engine = "rstan"))
  d <- fit$draws
  # The intercept is that of the centered covariates.
  center <- fit$stan_data$cov_center
  truth <- c(mu_comparator = mu[["B"]] + sum(center * beta),
             `beta_comparator[1]` = beta[[1L]],
             `beta_comparator[2]` = beta[[2L]])
  for (nm in names(truth)) {
    z <- abs(mean(d[[nm]]) - truth[[nm]]) / stats::sd(d[[nm]])
    expect_lt(z, 3, label = nm)
  }
})

test_that("joint cohorts alone, without patients, reach the program", {
  # No patient and no ordinary row: the design holds the cells only.
  rows <- data.frame(
    study = rep(c("SA", "SB"), each = 5), trt = rep(c("A", "B"), each = 5),
    sub = rep(c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"), 2),
    n = rep(c(200, 100, 100, 120, 80), 2), r = rep(c(60, 20, 40, 30, 30), 2),
    x1_mean = 0, x1_sd = 1, x2_mean = 0.4
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"), study = "study",
                 subgroup = "sub", subgroup_method = "joint")
  dat <- suppressWarnings(add_integration(
    combine_data(agd = agd), n_int = 16L, verbose = FALSE, cor = diag(2),
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  raw <- .jf_stan(dat)
  rotated <- .jf_stan(dat, qr = TRUE)
  expect_identical(c(raw$n_ipd, raw$n_agd_rows, raw$G), c(0L, 0L, 2L))
  for (g in 1:2) for (c in 1:4) {
    expect_identical(unname(raw$Xq_cell[g, c, , ]),
                     unname(cbind(g == 1, g == 2, raw$X_cell[g, c, , ])))
    expect_equal(rotated$Xq_cell[g, c, , ] %*% solve(rotated$R_inv),
                 raw$Xq_cell[g, c, , ], tolerance = 1e-10,
                 ignore_attr = TRUE)
  }
  # The message that opens the fit counts the cohorts.
  expect_message(
    .mlumr_log_fit_start("m", "binomial", "logit", raw, "rstan",
                         list(value = 2026L, source = "user"), TRUE),
    "AgD cohorts of two tables: 2, total n = 400"
  )
})

test_that("power-scaling refuses the pooled draws and takes a node's fit", {
  skip_if_not_installed("priorsense")
  fit <- .jf_fit(.jf_data(), new.env())
  expect_error(priorsense::create_priorsense_data(fit),
               "Power-scaling is refused for a fit pooled over the three nodes")
})

test_that("the error of a movement over equal parts is that of one part", {
  withr::local_seed(2026)
  part <- function(weight) {
    list(score = cbind(x, -x), est = cbind(x + e), chain_id = rep(1:4, 100),
         weight = weight)
  }
  x <- stats::rnorm(400)
  e <- stats::rnorm(400)
  one <- .joint_association_movement(list(part(1)), 1)
  three <- .joint_association_movement(lapply(c(1, 4, 1) / 6, part), 1)
  expect_equal(three, one, tolerance = 1e-12)
})
