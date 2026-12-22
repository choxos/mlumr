# The joint law of a table of two rows against a table of several levels
# (set_agd(subgroup_method = "joint")): bands of a continuous covariate, the
# levels of an ordered categorical group, and those of a nominal group under
# its declared independence. The declaration, the cells and their points, the
# Stan fields, the readers and, with the compiled program, the law.

# An arm of 200 patients split by `x` (two rows) and by three bands of `z` or
# the three levels of the group `g`.
.js_rows <- function(second = c("z < -1", "z >= -1 & z < 1", "z >= 1"),
                     n2 = c(40, 130, 30), r2 = c(10, 36, 14)) {
  sub <- c(NA, "x < 0", "x >= 0", second)
  data.frame(trt = "B", study = "S1", sub = sub, n = c(200, 100, 100, n2),
             r = c(60, 20, 40, r2), x_mean = 0, x_sd = 1, z_mean = 0,
             z_sd = 1, g2_mean = 0.3, g3_mean = 0.2,
             stringsAsFactors = FALSE)
}

.js_levels <- c('g == "reference"', 'g == "g2"', 'g == "g3"')

.js_agd <- function(rows = .js_rows(), ...) {
  set_agd(rows, "trt", study = "study", outcome_n = "n", outcome_r = "r",
          cov_means = c("x_mean", "z_mean", "g2_mean", "g3_mean"),
          cov_sds = c("x_sd", "z_sd", NA, NA),
          cov_types = c("continuous", "continuous", "binary", "binary"),
          subgroup = "sub", subgroup_method = "joint",
          subgroup_categorical = "g", ...)
}

.js_ipd <- function(n = 400) {
  withr::local_seed(2026)
  x <- stats::rnorm(n)
  z <- 0.4 * x + sqrt(0.84) * stats::rnorm(n)
  g <- findInterval(0.3 * x + sqrt(0.91) * stats::rnorm(n),
                    stats::qnorm(c(0.5, 0.8)))
  set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x = x, z = z,
                     g2 = as.integer(g == 1), g3 = as.integer(g == 2)),
          "trt", "y", c("x", "z", "g2", "g3"))
}

.js_data <- function(agd = .js_agd(), ordered = TRUE, n_int = 64L, ...) {
  suppressWarnings(add_integration(
    combine_data(.js_ipd(), agd), n_int = n_int, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = distr(stats::qnorm, mean = z_mean, sd = z_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered), ...
  ))
}

.js_stan <- function(dat, model = "spfa") {
  layout <- .build_layout(dat, model = model)
  .mlumr_build_stan_data(dat, "binomial", check_link("binomial", NULL),
                         prior_intercept = default_prior_intercept(),
                         prior_beta = default_prior_beta(),
                         prior_sigma = default_prior_sigma(), qr = FALSE,
                         model = model, layout = layout)$stan_data
}

test_that("the record of a table of several levels lists its upper levels", {
  d <- .js_agd()$data
  expect_identical(nrow(d), 1L)
  expect_identical(c(d$.joint_table1, d$.joint_table2), c("x", "z"))
  expect_identical(d$.joint_level1, "x >= 0")
  expect_identical(d$.joint_level2[[1L]], c("z >= -1 & z < 1", "z >= 1"))
  expect_identical(d$.joint_rest2, "z < -1")
  expect_identical(d$.joint_b[[1L]], c(130, 30))
  expect_identical(d$.joint_rb[[1L]], c(36, 14))
  # The table of two rows is the first whatever the order of the covariates,
  # and the order of the rows does not matter.
  rows <- .js_rows()
  rows$sub <- chartr("xz", "zx", rows$sub)
  swapped <- .js_agd(rows)$data
  expect_identical(c(swapped$.joint_table1, swapped$.joint_table2),
                   c("z", "x"))
  for (rows in list(.js_rows(), .js_rows(.js_levels))) {
    turned <- .js_agd(rows[c(1, 6, 3, 5, 2, 4), ])$data
    keep <- grep("^[.]joint_", names(d), value = TRUE)
    expect_identical(turned[keep], .js_agd(rows)$data[keep])
  }
})

test_that("arms of two and of three levels stand in one data set", {
  two <- .js_rows()
  two$study <- "S2"
  two$sub[4:5] <- c("z < 1", "z >= 1")
  two$n[4:5] <- c(170, 30)
  two$r[4:5] <- c(46, 14)
  dat <- .js_data(.js_agd(rbind(.js_rows(), two[-6, ])))
  sd <- .js_stan(dat)
  expect_identical(sd$n_cell, 6L)
  expect_identical(as.integer(sd$n_lev), 3:2)
  expect_identical(unname(sd$H), rbind(c(200L, 100L, 130L, 30L),
                                       c(200L, 100L, 30L, 0L)))
  expect_identical(unname(sd$R), rbind(c(60L, 40L, 36L, 14L),
                                       c(60L, 40L, 14L, 0L)))
  expect_identical(unname(sd$cell_in[2, ]), c(1L, 1L, 1L, 1L, 0L, 0L))
  expect_true(all(sd$X_cell[2, 5:6, , ] == 0))
  expect_true(all(sd$Xq_cell[2, 5:6, , ] == 0))
  # The arm of two levels alone has the four cells it has here.
  alone <- .js_stan(.js_data(.js_agd(two[-6, ])))
  expect_identical(alone$n_cell, 4L)
  expect_identical(alone$log_pi[1, ], sd$log_pi[2, 1:4])
  expect_identical(alone$q_joint[1, ], sd$q_joint[2, 1:4])
})

test_that("the cells of bands and of ordered levels are latent rectangles", {
  for (rows in list(.js_rows(), .js_rows(.js_levels, c(100, 60, 40),
                                         c(30, 16, 14)))) {
    dat <- .js_data(.js_agd(rows))
    cl <- dat$joint_cells[[1L]]
    d <- dat$agd$data
    expect_identical(names(cl$pi), c("11", "12", "10", "01", "02", "00"))
    expect_identical(cl$cor_source, "estimated")
    expect_gt(cl$rho_se, 0)
    # An independent evaluation, by the bivariate normal rectangles of the
    # latent correlation.
    band <- if (d$.joint_table2 == "z") c(-1, 1) else stats::qnorm(c(0.5, 0.8))
    rect <- function(lo, hi, row) {
      stats::integrate(function(v) {
        p <- stats::pnorm(cl$rho * v / sqrt(1 - cl$rho^2))
        stats::dnorm(v) * if (row == 1L) p else 1 - p
      }, lo, hi, rel.tol = 1e-12)$value
    }
    ends <- c(-Inf, band, Inf)
    want <- unlist(lapply(1:2, function(i) {
      vapply(c(2, 3, 1), function(j) rect(ends[[j]], ends[[j + 1L]], i), 0)
    }))
    # The levels of a group are sorted by the text of their conditions, g2,
    # g3 and the reference, the first of them the rest.
    if (d$.joint_table2 == "g") {
      expect_identical(d$.joint_level2[[1L]], .js_levels[c(3, 1)])
      want <- want[c(2, 3, 1, 5, 6, 4)]
    }
    expect_equal(unname(cl$pi), want, tolerance = 1e-9)
    # The reported cohort keeps every reported margin.
    N <- d$.n
    q <- matrix(cl$q, 2L, byrow = TRUE)
    expect_equal(rowSums(q) * N, c(d$.joint_a, N - d$.joint_a),
                 tolerance = 1e-12)
    b <- d$.joint_b[[1L]]
    expect_equal(colSums(q) * N, c(b, N - sum(b)), tolerance = 1e-12)
    # The mean of each further covariate over the cells at `pi` is that of
    # the arm.
    mix <- .joint_mixture(cl, "declared")
    m <- colSums(mix$w * mix$X)
    expect_equal(unname(m), c(0, 0, 0.3, 0.2), tolerance = 0.03)
  }
})

test_that("two tables of one group and an impossible band are refused", {
  rows <- .js_rows()[c(1, 2, 3, 4, 5), ]
  rows$sub <- c(NA, "g2 == 0", "g2 == 1", "g3 == 0", "g3 == 1")
  rows$n <- c(200, 140, 60, 160, 40)
  rows$r <- c(60, 40, 20, 46, 14)
  expect_error(.js_data(.js_agd(rows), ordered = FALSE),
               "both of its tables split the categorical group `g`",
               fixed = TRUE)
  expect_error(.js_data(.js_agd(.js_rows(
    c('g %in% c("reference", "g3")', 'g == "g2"'), c(140, 60), c(40, 20)
  )[-6, ])), "not next to each other in its order", fixed = TRUE)
})

test_that("a nominal split has product cells and shares its points", {
  rows <- .js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))
  dat <- .js_data(.js_agd(rows), ordered = FALSE)
  cl <- dat$joint_cells[[1L]]
  # Columns: g3, the reference, and g2 as the rest.
  p <- c(0.2, 0.5, 0.3)
  expect_equal(unname(cl$pi), c(0.5 * p, 0.5 * p), tolerance = 1e-12)
  # Under independence the reported shares are the products of the margins.
  expect_equal(unname(cl$q), as.vector(outer(c(40, 100, 60), c(100, 100))) /
                 200^2, tolerance = 1e-12)
  expect_identical(cl$cor_source, "independent")
  expect_true(is.na(cl$rho))
  expect_null(cl$rho_se)
  # One fit: there is no estimated correlation to pool over.
  expect_null(.joint_pooling_nodes(dat))
  # The other covariates' points of a row of `x` do not depend on the level.
  for (c in list(1:3, 4:6)) {
    for (k in c[-1L]) {
      expect_identical(cl$X[k, , c("x", "z")], cl$X[c[[1L]], , c("x", "z")])
    }
  }
  expect_true(all(cl$X[1:3, , "x"] >= 0) && all(cl$X[4:6, , "x"] < 0))
  expect_true(all(cl$X[c(1, 4), , "g3"] == 1))
  expect_true(all(cl$X[c(2, 5), , c("g2", "g3")] == 0))
  expect_true(all(cl$X[c(3, 6), , "g2"] == 1))
  # A row holding two levels draws them at their declared masses.
  grouped <- .js_data(.js_agd(.js_rows(
    c('g %in% c("reference", "g3")', 'g == "g2"'), c(140, 60), c(40, 20)
  )[-6, ]), ordered = FALSE)$joint_cells[[1L]]
  held <- which(colSums(apply(grouped$X[, , "g2"], 1L, range)) == 0)
  expect_length(held, 2L)
  for (k in held) {
    expect_lte(abs(mean(grouped$X[k, , "g3"]) - 0.2 / 0.7), 1 / 64)
  }
  expect_match(.joint_left_out(dat$agd$subgroups, dat$joint_cells), paste0(
    "`x` and `g` independent (`categorical(ordered = FALSE)`), every odds ",
    "ratio between the two tables fixed at 1"
  ), fixed = TRUE)
})

test_that("two nominal groups have product cells and an ordinary row's points", {
  rows <- .js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))
  rows$sub[2:3] <- c('h == "reference"', 'h %in% c("h2", "h3")')
  rows$n[2:3] <- c(120, 80)
  rows$h2_mean <- 0.25
  rows$h3_mean <- 0.15
  agd <- set_agd(rows, "trt", study = "study", outcome_n = "n",
                 outcome_r = "r", subgroup = "sub", subgroup_method = "joint",
                 cov_means = c("x_mean", "g2_mean", "g3_mean", "h2_mean",
                               "h3_mean"),
                 cov_sds = c("x_sd", NA, NA, NA, NA),
                 cov_types = c("continuous", rep("binary", 4)),
                 subgroup_categorical = c("g", "h"))
  d <- .js_ipd()$data
  h <- withr::with_seed(2026, sample(0:2, nrow(d), TRUE, c(0.6, 0.25, 0.15)))
  ipd <- set_ipd(data.frame(trt = "A", y = d$.outcome, x = d$x, g2 = d$g2,
                            g3 = d$g3, h2 = as.integer(h == 1),
                            h3 = as.integer(h == 2)), "trt", "y",
                 c("x", "g2", "g3", "h2", "h3"))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE),
    h = categorical(h2 = h2_mean, h3 = h3_mean, ordered = FALSE)
  ))
  cl <- dat$joint_cells[[1L]]
  rec <- dat$agd$data
  expect_identical(rec$.joint_table1, "h")
  p1 <- if (rec$.joint_a == 120) c(0.6, 0.4) else c(0.4, 0.6)
  expect_equal(unname(cl$pi), as.vector(outer(c(0.2, 0.5, 0.3), p1)),
               tolerance = 1e-12)
  expect_identical(cl$cor_source, "independent")
  ref <- which(rowSums(cl$X[, , "h2"] + cl$X[, , "h3"]) == 0)
  expect_identical(unname(ref), if (rec$.joint_a == 120) 1:3 else 4:6)
  # The other covariate has the arm's distribution in every cell.
  for (c in 1:6) expect_identical(cl$X[c, , "x"], cl$X[1L, , "x"])
  expect_lt(abs(mean(cl$X[1L, , "x"])), 0.02)
})

test_that("a nominal arm keeps its cells at the nodes of another arm's pair", {
  nominal <- .js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))
  nominal$study <- "S2"
  dat <- .js_data(.js_agd(rbind(.js_rows(), nominal)), ordered = FALSE)
  expect_identical(unname(vapply(dat$joint_cells, `[[`, "", "cor_source")),
                   c("estimated", "independent"))
  nodes <- .joint_pooling_nodes(dat)
  expect_identical(attr(nodes, "studies"), "S1")
  at <- lapply(1:3, function(k) {
    suppressMessages(.joint_node_data(dat, nodes, k))$joint_cells
  })
  for (k in c(1L, 3L)) {
    expect_identical(at[[k]][[2L]], at[[2L]][[2L]])
    expect_gt(max(abs(at[[k]][[1L]]$pi - at[[2L]][[1L]]$pi)), 1e-3)
  }
  expect_identical(at[[2L]][[2L]]$X, dat$joint_cells[[2L]]$X)
})

test_that("the benchmarks and the populations read bands", {
  dat <- .js_data()
  crude <- suppressMessages(naive(dat))
  y <- dat$ipd$data$.outcome
  expect_equal(crude$estimate, stats::qlogis(mean(y)) - stats::qlogis(0.3),
               tolerance = 1e-10)
  # stc() standardizes at the three nodes and pools: weights 1/6, 2/3, 1/6.
  whole <- suppressWarnings(suppressMessages(stc(dat)))
  nodes <- .joint_pooling_nodes(dat)
  each <- vapply(1:3, function(k) {
    f <- suppressWarnings(suppressMessages(
      stc(.joint_node_data(dat, nodes, k))
    ))
    c(f$estimate, f$se)
  }, numeric(2))
  w <- c(1, 4, 1) / 6
  m <- sum(w * each[1L, ])
  expect_equal(whole$estimate, m, tolerance = 1e-10)
  expect_equal(whole$se, sqrt(sum(w * each[2L, ]^2) +
                                sum(w * (each[1L, ] - m)^2)),
               tolerance = 1e-10)
  # The cohort compared holds the reported share of each band.
  pop <- .population_rows(dat, dat$covariates)[[2L]]
  z <- pop$x[, "z"]
  expect_equal(c(sum(pop$q[z < -1]), sum(pop$q[z >= 1])), c(40, 30) / 200,
               tolerance = 1e-12)
  expect_s3_class(compare_populations(dat), "mlumr_population_comparison")
})

test_that("identification reads the free margins of a table of three levels", {
  dat <- .js_data()
  jr <- .joint_design_rows(dat)
  expect_identical(jr$src, rep(1L, 3L))
  expect_identical(sub(".*margin ", "", jr$text),
                   c("`x >= 0`", "`z >= -1 & z < 1`", "`z >= 1`"))
  cl <- dat$joint_cells[[1L]]
  for (t in 2:3) {
    at <- c(t - 1L, t + 2L)
    w <- cl$q[at] / sum(cl$q[at])
    want <- w[[1L]] * colMeans(cl$X[at[[1L]], , ]) +
      w[[2L]] * colMeans(cl$X[at[[2L]], , ])
    expect_equal(jr$levels[t, ], want, tolerance = 1e-12)
  }
  out <- check_identification(dat, verbose = FALSE)
  expect_identical(out$n_rows, 4L)
  expect_identical(out$joint$n_margin, 4L)
  expect_identical(out$joint$jacobian_rank, 4L)
})

test_that("a cohort whose joint law is slow to compute is named", {
  big <- .js_rows()
  big[c("n", "r")] <- 100 * big[c("n", "r")]
  # 20,000 patients in three rows are named; 200 patients, or a table of two
  # rows, are not.
  expect_warning(.warn_joint_cost(.js_data(.js_agd(big))),
                 "joint law of the subgroup tables of these data sums about")
  expect_no_warning(.warn_joint_cost(.js_data()))
  two <- big[-6, ]
  two$sub[4:5] <- c("z < 1", "z >= 1")
  two$n[4:5] <- c(17000, 3000)
  two$r[4:5] <- c(4600, 1400)
  expect_no_warning(.warn_joint_cost(.js_data(.js_agd(two))))
})

# The package's compiled program ------------------------------------------------

.js_stanfit <- function(sd) {
  suppressWarnings(suppressMessages(rstan::sampling(
    stanmodels$mlumr_binary, data = sd, chains = 1, iter = 1,
    algorithm = "Fixed_param", refresh = 0, seed = 2026
  )))
}

# The R law of the one cohort at the coefficients `b`.
.js_r_law <- function(sd, b) {
  K <- 2L * sd$n_lev[[1L]]
  lse <- function(x) {
    m <- max(x)
    if (m == -Inf) -Inf else m + log(mean(exp(x - m)))
  }
  l <- vapply(seq_len(K), function(c) {
    lp <- .binary_log_probs(as.vector(sd$Xq_cell[1, c, , ] %*% b),
                            c("logit", "probit", "cloglog")[[sd$link]])
    c(lse(lp$event), lse(lp$nonevent))
  }, numeric(2))
  two <- function(v) matrix(v, 2L, byrow = TRUE)
  full <- function(h) c(h, h[[1L]] - sum(h[-(1:2)]))
  log_pi <- ifelse(sd$cell_in[1, 1:K] == 1L, sd$log_pi[1, 1:K], -Inf)
  .levels_log_law(two(exp(l[1L, ])), two(log_pi), full(sd$H[1, ]),
                  full(sd$R[1, ]), log_u = two(l[1L, ]),
                  log_v = two(l[2L, ]))
}

test_that("the program's law of several levels is the R law", {
  skip_on_cran()
  four <- .js_rows(c("z < -1", "z >= -1 & z < 0", "z >= 0 & z < 1", "z >= 1")[1:3])
  four <- rbind(four, four[6, ])
  four$sub[4:7] <- c("z < -1", "z >= -1 & z < 0", "z >= 0 & z < 1", "z >= 1")
  four$n[4:7] <- c(30, 70, 72, 28)
  four$r[4:7] <- c(6, 18, 22, 14)
  bases <- list(three = .js_stan(.js_data()),
                four = .js_stan(.js_data(.js_agd(four))),
                nominal = .js_stan(.js_data(
                  .js_agd(.js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))),
                  ordered = FALSE
                )))
  cases <- list(reported = function(sd) sd,
                no_events = function(sd) {
                  sd$R[] <- 0L
                  sd
                },
                all_events = function(sd) {
                  sd$R <- sd$H
                  sd
                },
                # The cell of the first row and the smallest level, whose
                # patients all fit in the other row.
                structural_zero = function(sd) {
                  L <- sd$n_lev[[1L]]
                  b <- sd$H[1, 2 + seq_len(L - 1L)]
                  c <- which.min(c(b, sd$H[[1L]] - sum(b)))
                  sd$cell_in[1, c] <- 0L
                  sd$log_pi[1, c] <- 0
                  sd$Xq_cell[1, c, , ] <- 0
                  sd$X_cell[1, c, , ] <- 0
                  sd$q_joint[1, c] <- 0
                  sd
                })
  worst <- worst_grad <- 0
  for (nm in names(bases)) {
    for (cs in names(cases)) {
      for (link in 1:3) {
        sd <- cases[[cs]](bases[[nm]])
        sd$link <- link
        off <- sd
        off$H[] <- 0L
        off$R[] <- 0L
        with_law <- .js_stanfit(sd)
        without <- .js_stanfit(off)
        np <- rstan::get_num_upars(with_law)
        u <- withr::with_seed(2026 + link, rbind(
          matrix(stats::rnorm(3 * np, sd = 0.5), 3), c(-5, rep(1, np - 1))
        ))
        for (i in seq_len(nrow(u))) {
          info <- sprintf("%s, %s, link %d, point %d", nm, cs, link, i)
          stan <- rstan::log_prob(with_law, u[i, ]) -
            rstan::log_prob(without, u[i, ])
          r <- .js_r_law(sd, u[i, ])
          expect_equal(stan, r, tolerance = 1e-10, info = info)
          worst <- max(worst, abs(stan - r) / max(1, abs(r)))
          gq <- rstan::constrain_pars(with_law, u[i, ])
          expect_equal(gq$log_lik_joint[[1L]], r, tolerance = 1e-10,
                       info = info)
          g <- rstan::grad_log_prob(with_law, u[i, ]) -
            rstan::grad_log_prob(without, u[i, ])
          fd <- vapply(seq_len(np), function(j) {
            up <- dn <- u[i, ]
            up[j] <- up[j] + 1e-5
            dn[j] <- dn[j] - 1e-5
            (.js_r_law(sd, up) - .js_r_law(sd, dn)) / 2e-5
          }, numeric(1))
          gap <- max(abs(as.vector(g) - fd)) / max(1, max(abs(fd)))
          expect_lt(gap, 1e-5, label = info)
          worst_grad <- max(worst_grad, gap)
        }
      }
    }
  }
  message(sprintf("parity of several levels: |Stan - R| %.3g; gradient %.3g",
                  worst, worst_grad))
})

test_that("the law of several levels holds where the risks are far apart", {
  skip_on_cran()
  # Six patients and no event under the cloglog link, the predictors of the
  # cells (60, 0, 0) and (0, -60, -60): the log odds of the two rows differ
  # by exp(60) between the levels. Both patients of the first row are in the
  # last two levels.
  rows <- .js_rows(.js_levels, c(2, 2, 2), c(0, 0, 0))
  rows$n[1:3] <- c(6, 4, 2)
  rows$r <- 0
  sd <- .js_stan(.js_data(.js_agd(rows), ordered = FALSE))
  sd$link <- 3L
  law <- function(eta) {
    sd$Xq_cell[] <- 0
    sd$X_cell[] <- 0
    for (c in 1:6) {
      sd$Xq_cell[1, c, , 3] <- sd$X_cell[1, c, , 1] <- as.vector(t(eta))[c]
    }
    with_law <- .js_stanfit(sd)
    off <- sd
    off$H[] <- 0L
    off$R[] <- 0L
    u <- c(0, 0, 1, rep(0, rstan::get_num_upars(with_law) - 3L))
    expect_equal(rstan::constrain_pars(with_law, u)$log_lik_joint[[1L]],
                 .js_r_law(sd, u), tolerance = 1e-10)
    # The gradient at the two intercepts and the slope, whose derivative
    # sums every cell's.
    as.vector(rstan::grad_log_prob(with_law, u) -
                rstan::grad_log_prob(.js_stanfit(off), u))
  }
  far <- law(rbind(c(60, 0, 0), c(0, -60, -60)))
  expect_true(all(is.finite(far)))
  # At 40 the law is the same to double precision.
  expect_equal(far[1:2], law(rbind(c(40, 0, 0), c(0, -40, -40)))[1:2],
               tolerance = 1e-10)
})

# A fit of an arm whose second table is nominal, made once per model. The
# relaxed model's arm has events that differ strongly by both tables.
.js_fits <- new.env()
.js_nominal_fit <- function(model = "spfa") {
  if (is.null(.js_fits[[model]])) {
    rows <- .js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))
    if (model == "relaxed") rows$r <- c(60, 10, 50, 10, 20, 30)
    .js_fits[[model]] <- suppressWarnings(mlumr(
      .js_data(.js_agd(rows), ordered = FALSE), model = model, chains = 2,
      iter = 400, warmup = 200, seed = 2026, refresh = 0, verbose = FALSE,
      engine = "rstan"
    ))
  }
  .js_fits[[model]]
}

test_that("a joint arm of three levels fits, predicts and gives one unit", {
  skip_on_cran()
  fit <- .js_nominal_fit()
  dat <- fit$data
  expect_null(fit$joint_pool)
  expect_identical(ncol(extract_log_lik(fit)), fit$stan_data$n_ipd + 1L)
  # The cohort's marginal risk is the mean over its reported cells.
  out <- predict(fit, population = "comparator", summary = FALSE)
  expect_true(all(is.finite(as.matrix(out[vapply(out, is.numeric, NA)]))))
  expect_output(print(fit), "every odds ratio between the two tables fixed at 1")
  expect_s3_class(naive(dat), "mlumr_naive")
  expect_no_error(suppressWarnings(stc(dat)))
  # One fit, so every criterion reads it, the cohort as one unit.
  units <- fit$stan_data$n_ipd + 1L
  loo <- suppressWarnings(calculate_loo(fit))
  expect_identical(nrow(loo$pointwise), units)
  expect_true(all(is.finite(loo$pointwise[, "elpd_loo"])))
  waic <- suppressWarnings(calculate_waic(fit))
  expect_true(is.finite(waic$estimates["waic", "Estimate"]))
  dic <- suppressWarnings(suppressMessages(calculate_dic(fit)))
  expect_true(is.finite(dic$DIC) && dic$pD > 0)
  res <- suppressWarnings(suppressMessages(check_resolution(fit)))
  expect_false(is.null(res))
})

# The association a nominal split leaves out -----------------------------------

# Cell probabilities with the margins of `pi` and the log odds ratios `theta`
# against the last column.
.js_associated <- function(pi, theta) {
  col <- colSums(pi)
  top <- function(a) col * stats::plogis(a + theta)
  a <- stats::uniroot(function(a) sum(top(a)) - sum(pi[1, ]), c(-20, 20),
                      tol = 1e-14)$root
  rbind(top(a), col - top(a))
}

test_that("the linear time mean of a table's first row is the recursion's", {
  withr::local_seed(2026)
  for (i in 1:60) {
    L <- sample(2:6, 1)
    b <- sample(0:40, L, replace = TRUE)
    if (sum(b) == 0) next
    w <- matrix(stats::rnorm(2 * L, sd = sample(c(0.5, 4), 1)), 2)
    if (i %% 3 == 0) w[sample(2, 1), sample(L, 1)] <- -Inf
    for (a in unique(c(0, 1, sum(b), sample(0:sum(b), 3)))) {
      z <- .levels_log_z(w, b, a, moment = TRUE)
      got <- .levels_row_mean(w, b, a)
      expect_identical(anyNA(got), z$log_z == -Inf)
      if (z$log_z > -Inf) expect_equal(got, z$mean, tolerance = 1e-9)
    }
  }
})

test_that("an arm's score is the slope of its law in the log odds ratios", {
  for (link in c("logit", "probit", "cloglog")) {
    sd <- .js_stan(.js_data(.js_agd(.js_rows(
      .js_levels, c(100, 60, 40), c(30, 16, 14)
    )), ordered = FALSE))
    sd$link <- match(link, c("logit", "probit", "cloglog"))
    b <- withr::with_seed(2026, matrix(stats::rnorm(3 * sd$nB, sd = 0.4), 3))
    n_mu <- sd$n_mu
    fit <- list(stan_data = sd, link = link)
    coef <- list(mu = b[, seq_len(n_mu), drop = FALSE],
                 beta = list(b[, -seq_len(n_mu), drop = FALSE]))
    arm <- .joint_arm_draws(fit, 1L, coef, 1:3)
    score <- .joint_arm_score(arm)
    expect_equal(rowSums(score), rep(0, 3), tolerance = 1e-10)
    two <- function(v) matrix(v, 2L, byrow = TRUE)
    law <- function(s, theta) {
      .levels_log_law(two(exp(arm$log_u[s, ])),
                      log(.js_associated(exp(arm$log_pi), theta)), arm$h,
                      arm$r, log_u = two(arm$log_u[s, ]),
                      log_v = two(arm$log_v[s, ]))
    }
    for (s in 1:3) {
      expect_equal(law(s, c(0, 0, 0)), .js_r_law(sd, b[s, ]),
                   tolerance = 1e-10)
      slope <- vapply(1:2, function(j) {
        e <- 1e-4 * (1:3 == j)
        (law(s, e) - law(s, -e)) / 2e-4
      }, numeric(1))
      expect_equal(score[s, 1:2], slope, tolerance = 1e-6)
    }
  }
})

test_that("an arm's cells are read at its own place among several arms", {
  nominal <- .js_rows(.js_levels, c(100, 60, 40), c(30, 16, 14))
  nominal$study <- "S2"
  long <- .js_rows()[c(1:6, 6), ]
  long$sub[4:7] <- c("z < -1", "z >= -1 & z < 0", "z >= 0 & z < 1", "z >= 1")
  long$n[4:7] <- c(30, 70, 72, 28)
  long$r[4:7] <- c(6, 18, 22, 14)
  dat <- .js_data(.js_agd(rbind(long, nominal)), ordered = FALSE)
  sd <- .js_stan(dat)
  expect_identical(as.integer(sd$n_lev), 4:3)
  fit <- list(data = dat, stan_data = sd, link = "logit")
  at <- .joint_independent_arms(fit)
  expect_identical(at, c("S2 (B)" = 2L))
  # The arm's fields put alone are read the same.
  one <- sd
  for (nm in c("H", "R", "cell_in", "log_pi")) {
    one[[nm]] <- sd[[nm]][2, , drop = FALSE]
  }
  one$X_cell <- sd$X_cell[2, , , , drop = FALSE]
  one$n_lev <- sd$n_lev[2]
  one$mu_joint <- sd$mu_joint[2]
  b <- withr::with_seed(2026, matrix(stats::rnorm(2 * sd$nB, sd = 0.4), 2))
  coef <- list(mu = b[, seq_len(sd$n_mu), drop = FALSE],
               beta = list(b[, -seq_len(sd$n_mu), drop = FALSE]))
  arm <- .joint_arm_draws(fit, at[[1L]], coef, 1:2)
  expect_identical(arm, .joint_arm_draws(list(stan_data = one, link = "logit"),
                                         1L, coef, 1:2))
  # The levels are sorted by the text of their conditions: g3, the
  # reference, and g2 the rest.
  expect_identical(unname(arm$h), c(200, 100, 40, 100, 60))
  expect_identical(unname(arm$r), c(60, 40, 14, 30, 16))
  expect_identical(ncol(arm$log_u), 6L)
})

test_that("the movement is the largest over the associations it allows", {
  withr::local_seed(2026)
  for (L in 2:6) {
    n <- 200
    raw <- matrix(stats::rnorm(n * L), n)
    score <- raw - rowMeans(raw)
    est <- score %*% matrix(stats::rnorm(2 * L), L) + stats::rnorm(n)
    parts <- list(list(score = score, est = est, weight = 1,
                       chain_id = rep(1:2, each = n / 2)))
    got <- .joint_association_movement(parts, apply(est, 2, stats::sd))
    # Every pattern of the L levels, shifted so that the last is at zero.
    at <- as.matrix(expand.grid(rep(list(0:1), L))) * log(2)
    at <- (at - at[, L])[, -L, drop = FALSE]
    slope <- stats::cov(est, score[, -L, drop = FALSE]) /
      apply(est, 2, stats::sd)
    moved <- abs(slope %*% t(at))
    expect_equal(got$movement, apply(moved, 1, max), tolerance = 1e-12)
    # No association inside the set exceeds the vertices.
    inside <- matrix(stats::runif(500 * L, 0, log(2)), 500)
    inside <- (inside - inside[, L])[, -L, drop = FALSE]
    expect_true(all(abs(slope %*% t(inside)) <= got$movement + 1e-12))
  }
  # Two parts at fixed weights: a difference between them is no movement.
  far <- parts[[1L]]
  far$est <- far$est + 100
  far$score <- far$score + 5
  both <- lapply(list(parts[[1L]], far), function(p) {
    p$weight <- 0.5
    p
  })
  sd <- apply(est, 2, stats::sd)
  mixed <- .joint_association_movement(both, sd)
  expect_equal(mixed$movement, got$movement, tolerance = 1e-10)
  # Both parts hold the same draws, which are no more than one part's.
  expect_equal(mixed$mcse, got$mcse, tolerance = 1e-10)
})

test_that("draws are taken evenly and equally from the chains", {
  at <- .even_draws(rep(1:4, each = 1000), 4000, 400)
  expect_identical(as.integer(table(at$chain_id)), rep(100L, 4))
  expect_identical(range(at$rows), c(1L, 4000L))
  expect_identical(.even_draws(rep(1:2, c(30, 50)), 80, 400)$chain_id,
                   rep(1:2, each = 30))
  expect_length(.even_draws(NULL, 90, 400)$rows, 90)
})

test_that("a fit's movements agree with reweighting its draws", {
  skip_on_cran()
  fit <- .js_nominal_fit("relaxed")
  tab <- nominal_independence(fit)
  data_tab <- nominal_independence(fit$data)
  move <- attr(tab, "movement")
  expect_identical(as.data.frame(tab), as.data.frame(data_tab),
                   ignore_attr = TRUE)
  expect_null(attr(data_tab, "movement"))
  expect_identical(unique(move$arm), "S1 (B)")
  expect_identical(nrow(move), nrow(marginal_effects(fit)))
  expect_true(all(move$movement > 0 & is.finite(move$mcse)))

  # The law rebuilt at the draws is the one the program stored.
  rows <- seq_len(nrow(fit$draws))
  arm <- .joint_arm_draws(fit, 1L, .row_coefficient_draws(fit), rows)
  two <- function(v) matrix(v, 2L, byrow = TRUE)
  law <- function(pi) {
    vapply(rows, function(s) {
      as.numeric(.levels_log_law(
        two(exp(arm$log_u[s, ])), log(pi), arm$h, arm$r,
        log_u = two(arm$log_u[s, ]), log_v = two(arm$log_v[s, ])
      ))
    }, numeric(1))
  }
  base <- law(exp(arm$log_pi))
  expect_equal(base, fit$draws[["log_lik_joint[1]"]], tolerance = 1e-8)

  # Reweighted means against the first order: the gap falls as the square.
  g <- as.matrix(marginal_effects(fit, summary = FALSE))
  slope <- stats::cov(g, .joint_arm_score(arm)) * (1 - 1 / length(rows))
  gap <- vapply(c(0.1, 0.05), function(size) {
    theta <- size * c(1, 0, 0)
    w <- exp(law(.js_associated(exp(arm$log_pi), theta)) - base)
    exact <- drop(crossprod(g, w / sum(w))) - colMeans(g)
    first <- drop(slope %*% theta)
    expect_equal(exact, first, tolerance = 0.2)
    max(abs(exact - first) / apply(g, 2, stats::sd))
  }, numeric(1))
  expect_lt(gap[[2L]] / gap[[1L]], 0.3)

  # The arm says nothing about the index treatment's own slopes, and much
  # about the comparator's.
  slopes <- as.matrix(fit$draws[c("beta_index[1]", "beta_comparator[1]")])
  each <- .joint_association_movement(
    list(list(score = .joint_arm_score(arm), est = slopes, weight = 1,
              chain_id = fit$chain_ids)), apply(slopes, 2, stats::sd)
  )
  expect_lt(each$movement[[1L]], 4 * each$mcse[[1L]])
  expect_gt(each$movement[[2L]], 4 * each$mcse[[2L]])
})

test_that("flagged arms are named once, with what to do", {
  skip_on_cran()
  fit <- .js_nominal_fit()
  said <- function(x) {
    out <- character(0)
    withCallingHandlers(suppressMessages(check_diagnostics(x)),
                        warning = function(w) {
                          if (inherits(w, "mlumr_joint_association")) {
                            out <<- c(out, conditionMessage(w))
                          }
                          invokeRestart("muffleWarning")
                        })
    out
  }
  pooled <- fit
  pooled$joint_pool <- list(
    nodes = data.frame(rho = c(0.1, 0.2, 0.3), weight = c(1, 4, 1) / 6),
    fits = list(fit, fit, fit)
  )
  imputed <- structure(list(fits = list(fit, fit), m = 2L,
                            family = fit$family, model = fit$model,
                            link = fit$link), class = "mlumr_mi_fit")
  local_mocked_bindings(.joint_association_flag = -1, .package = "mlumr")
  for (x in list(fit, pooled, imputed)) {
    line <- said(x)
    expect_length(line, 1L)
    expect_match(line, "S1 (B)", fixed = TRUE)
    expect_match(line, 'subgroup_method = "primary"', fixed = TRUE)
    # The parts are copies of one fit, so each combination is that fit.
    move <- attr(nominal_independence(x), "movement")
    expect_equal(move$movement,
                 attr(nominal_independence(fit), "movement")$movement,
                 tolerance = 0.5)
  }
  # The fits mlumr() makes on the way leave the warning to the whole.
  expect_warning(.warn_joint_association(fit), "S1 (B)", fixed = TRUE)
  expect_no_warning(.mi_lapply(1:2, function(k) .warn_joint_association(fit)))
  expect_no_warning(.resolution_quietly(.warn_joint_association(fit)))
  expect_output(print(nominal_independence(fit)), "For a flagged arm, refit",
                fixed = TRUE)
  local_mocked_bindings(.joint_association_flag = 1e6, .package = "mlumr")
  expect_length(said(fit), 0L)
  expect_false(any(attr(nominal_independence(fit), "movement")$flag))
  # Without the coefficients the check is said, not failed.
  bare <- fit
  bare$draws <- bare$draws[!grepl("^beta", names(bare$draws))]
  expect_message(.warn_joint_association(bare), "was not computed",
                 fixed = TRUE)
  # A fit whose patients do not hold the group still gives the movements.
  local_mocked_bindings(.data_independence = function(...) NULL,
                        .package = "mlumr")
  alone <- nominal_independence(fit)
  expect_identical(nrow(alone), 0L)
  expect_s3_class(attr(alone, "movement"), "data.frame")
  expect_output(print(alone), "hold no pair", fixed = TRUE)
})
