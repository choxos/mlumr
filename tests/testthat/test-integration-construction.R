# The construction of the integration points: the legacy construction
# against the release 0.2.2, the centered complete block, the ranks of the
# margins, the order of the covariates, the stored specification and the
# defaults.

# The pure R of the tag v0.2.2, sourced into an environment from the git
# history of the source tree. Skipped where the tree has no history (an
# installed or built package) or no such tag.
.v022_env <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
  git <- Sys.which("git")
  testthat::skip_if(!nzchar(git), "git is not available")
  has_tag <- suppressWarnings(system2(
    git, c("-C", shQuote(root), "rev-parse", "-q", "--verify", "refs/tags/v0.2.2"),
    stdout = FALSE, stderr = FALSE
  ))
  testthat::skip_if(!identical(as.integer(has_tag), 0L),
                    "the source tree has no tag v0.2.2")
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  env <- new.env(parent = globalenv())
  for (f in c("utils.R", "data_setup.R", "integration.R", "distributions.R",
              "numerical_guards.R", "link_functions.R", "family_config.R")) {
    out <- file.path(dir, f)
    writeLines(system2(git, c("-C", shQuote(root), "show",
                              paste0("v0.2.2:R/", f)), stdout = TRUE), out)
    sys.source(out, envir = env)
  }
  env
}

# Two-treatment data with one, two and four covariates; continuous, binary
# and count margins. Evaluated in the environment of one version, so that
# its own constructors and quantile functions are used.
.v022_build <- quote({
  i <- seq_len(60)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1, 0), 10),
                    b = rep(c(0, 1, 1, 0, 0, 1, 0, 1, 1, 0), 6),
                    x = round(sin(1.3 * i) * 2 + 50, 3),
                    z = round(cos(0.7 * i), 3),
                    k = rep(c(0, 1, 2, 3, 1, 2, 0, 1, 4, 2), 6))
  agd <- data.frame(trt = "B", n = 80, r = 30, b_mean = 0.35, x_mean = 51,
                    x_sd = 1.9, z_mean = 0.1, z_sd = 0.7, k_mean = 1.6)
  all_ds <- list(b = distr(qbern, prob = b_mean),
                 x = distr(qnorm, mean = x_mean, sd = x_sd),
                 z = distr(qnorm, mean = z_mean, sd = z_sd),
                 k = distr(qpois, lambda = k_mean))
  sds <- c(b = NA, x = "x_sd", z = "z_sd", k = NA)
  types <- c(b = "binary", x = "continuous", z = "continuous", k = "continuous")
  lapply(sets, function(covs) {
    d <- combine_data(
      set_ipd(ipd, "trt", "y", covs),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = paste0(covs, "_mean"), cov_sds = unname(sds[covs]),
              cov_types = unname(types[covs]))
    )
    a <- suppressWarnings(suppressMessages(do.call(add_integration, c(
      list(d, n_int = 64L, verbose = FALSE), extra, all_ds[covs]
    ))))
    a$integration_points
  })
})

.v022_sets <- list(one_continuous = "x", one_binary = "b", one_count = "k",
                   two = c("x", "b"), two_count = c("k", "z"),
                   four = c("b", "x", "z", "k"),
                   four_reordered = c("k", "z", "x", "b"))

test_that("the legacy construction reproduces the points of release 0.2.2", {
  skip_on_cran()
  tag <- .v022_env()
  tag$sets <- .v022_sets
  tag$extra <- list()
  here <- new.env(parent = asNamespace("mlumr"))
  here$sets <- .v022_sets
  here$extra <- list(cor_mapping = "legacy", construction = "legacy")
  old <- eval(.v022_build, tag)
  new <- eval(.v022_build, here)
  for (nm in names(.v022_sets)) {
    po <- unname(old[[nm]])
    pn <- unname(new[[nm]])
    # Same platform, same arithmetic: the arrays are identical.
    expect_identical(pn, po, label = nm)
  }
})

# Two-treatment data with the covariates listed in `covs` order.
.gc_data <- function(covs = c("age", "Bmi", "sex"), family = "binomial") {
  i <- seq_len(60)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1, 0), 10),
                    age = round(50 + 8 * sin(1.3 * i), 2),
                    Bmi = round(27 + 3 * cos(0.7 * i + 0.4 * sin(1.3 * i)), 2),
                    sex = rep(c(0, 1, 1, 0, 0, 1, 0, 1, 1, 0), 6))
  agd <- data.frame(trt = "B", n = 80, r = 30, age_mean = 55, age_sd = 9,
                    Bmi_mean = 28, Bmi_sd = 4, sex_mean = 0.3)
  sds <- c(age = "age_sd", Bmi = "Bmi_sd", sex = NA)
  combine_data(set_ipd(ipd, "trt", "y", covs),
               set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = paste0(covs, "_mean"),
                       cov_sds = unname(sds[covs])))
}

.gc_integrate <- function(dat, ...) {
  suppressWarnings(add_integration(
    dat, verbose = FALSE, ...,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    Bmi = distr(qnorm, mean = Bmi_mean, sd = Bmi_sd),
    sex = distr(qbern, prob = sex_mean)
  ))
}

test_that("each column of the block holds every bin center once", {
  for (n in c(1L, 2L, 4L, 64L, 256L, 1024L)) {
    s <- .sobol_block(n, c("b", "a", "c", "d"), "ranked")
    for (k in seq_len(ncol(s))) {
      expect_identical(sort(s[, k]), (seq_len(n) - 0.5) / n)
    }
  }
  # Not a power of two: distinct centers of the bins of the next power.
  s <- .sobol_block(48L, c("a", "b", "c"), "ranked")
  expect_true(all(apply(s, 2L, anyDuplicated) == 0L))
  expect_true(all((s * 64) %% 1 == 0.5))
  # The origin is the first point.
  expect_identical(.sobol_block(8L, "a", "ranked")[1L, 1L], 1 / 16)
})

test_that("every margin is read at the midpoint quantiles", {
  dat <- .gc_integrate(.gc_data(), n_int = 64L)
  X <- dat$integration_points[1L, , ]
  expect_equal(sort(X[, "age"]), qnorm((1:64 - 0.5) / 64, 55, 9),
               tolerance = 1e-14)
  expect_equal(sort(X[, "Bmi"]), qnorm((1:64 - 0.5) / 64, 28, 4),
               tolerance = 1e-14)
  # A prevalence within 1 / (2 N), exact when N p is an integer.
  expect_identical(sum(X[, "sex"]), 19)
  for (p in c(0.25, 0.3, 0.01, 0.99)) {
    agd <- .gc_data()
    agd$agd$data$sex_mean <- p
    Y <- .gc_integrate(agd, n_int = 64L)$integration_points[1L, , "sex"]
    expect_lte(abs(mean(Y) - p), 1 / 128 + 1e-12)
  }
  # A count margin: every cumulative probability within 1 / (2 N).
  cnt <- .gc_data(c("age", "sex"))
  cnt$agd$data$sex_mean <- 1.7
  Y <- suppressWarnings(add_integration(
    cnt, n_int = 64L, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    sex = distr(qpois, lambda = sex_mean)
  ))$integration_points[1L, , "sex"]
  for (k in 0:6) {
    expect_lte(abs(mean(Y <= k) - ppois(k, 1.7)), 1 / 128 + 1e-12)
  }
})

test_that("the points do not depend on the order of the covariates", {
  expect_identical(.canonical_order(c("b", "B", "a", "A", "a2")),
                   c("A", "B", "a", "a2", "b"))
  orders <- list(c("age", "Bmi", "sex"), c("sex", "age", "Bmi"),
                 c("Bmi", "sex", "age"))
  cm <- matrix(c(1, 0.3, 0.2, 0.3, 1, -0.4, 0.2, -0.4, 1), 3,
               dimnames = rep(list(c("age", "Bmi", "sex")), 2))
  ref <- NULL
  for (o in orders) {
    dat <- .gc_integrate(.gc_data(o), n_int = 64L, cor = cm[o, o],
                         cor_adjust = "none")
    X <- dat$integration_points[1L, , c("age", "Bmi", "sex")]
    if (is.null(ref)) ref <- X else expect_identical(X, ref)
  }
  # The legacy construction follows the data's order.
  a <- .gc_integrate(.gc_data(orders[[1]]), n_int = 64L, cor = cm,
                     cor_adjust = "none", construction = "legacy")
  b <- .gc_integrate(.gc_data(orders[[2]]), n_int = 64L,
                     cor = cm[orders[[2]], orders[[2]]], cor_adjust = "none",
                     construction = "legacy")
  expect_false(identical(a$integration_points[1L, , c("age", "Bmi", "sex")],
                         b$integration_points[1L, , c("age", "Bmi", "sex")]))
})

test_that("the stored specification records its construction", {
  dat <- .gc_integrate(.gc_data(), n_int = 64L)
  rec <- dat$integration_specs$construction
  expect_identical(rec$method, "ranked")
  expect_identical(rec$order, c("Bmi", "age", "sex"))
  expect_identical(dat$integration_specs$format, 2L)
  leg <- .gc_integrate(.gc_data(), n_int = 64L, construction = "legacy")
  expect_identical(leg$integration_specs$construction$method, "legacy")
  expect_identical(leg$integration_specs$construction$order,
                   c("age", "Bmi", "sex"))
  expect_error(.gc_integrate(.gc_data(), construction = "scrambled"),
               "construction")
})

test_that("the points are rebuilt under the stored construction", {
  for (cons in c("ranked", "legacy")) {
    dat <- .gc_integrate(.gc_data(), n_int = 64L, construction = cons)
    again <- .regenerate_integration(dat)$data
    expect_identical(again$integration_points, dat$integration_points)
  }
  # A specification that records no construction (stored by an earlier
  # version) replays as legacy.
  old <- .gc_integrate(.gc_data(), n_int = 64L, construction = "legacy")
  old$integration_specs$construction <- NULL
  old$integration_specs$format <- NULL
  expect_identical(.regenerate_integration(old)$data$integration_points,
                   old$integration_points)
  # The doubled grid of check_integration() follows it too.
  ranked <- .gc_integrate(.gc_data(), n_int = 32L)
  doubled <- .gc_integrate(.gc_data(), n_int = 64L)
  expect_identical(.integration_at_n_int(ranked, 64L)$integration_points,
                   doubled$integration_points)
  expect_identical(.integration_at_n_int(ranked, 64L)$integration_specs$n_int,
                   64L)
})

# Environments other than namespaces and the global and base environments,
# anywhere in `x`, closures included.
.gc_frames <- function(x, path = "x", seen = new.env()) {
  shared <- function(e) {
    isNamespace(e) || identical(e, globalenv()) || identical(e, baseenv()) ||
      identical(e, emptyenv()) || environmentName(e) %in% search()
  }
  if (is.environment(x)) {
    return(if (shared(x)) character() else path)
  }
  if (is.function(x)) {
    e <- environment(x)
    return(if (is.null(e) || shared(e)) character() else path)
  }
  if (is.list(x)) {
    out <- character()
    for (i in seq_along(x)) {
      nm <- names(x)[i]
      nm <- if (is.null(nm) || !nzchar(nm)) paste0("[[", i, "]]") else nm
      out <- c(out, .gc_frames(x[[i]], paste0(path, "$", nm), seen))
    }
    return(out)
  }
  character()
}

test_that("the stored specification keeps values, not environments", {
  build <- function() {
    spread <- 9
    rate <- 0.3
    offset <- 1
    suppressWarnings(add_integration(
      .gc_data(c("age", "sex")), n_int = 64L, verbose = FALSE,
      age = distr(qnorm, mean = age_mean + offset, sd = spread),
      sex = distr(qbern, prob = rate)
    ))
  }
  dat <- build()
  ds <- dat$integration_specs$studies[[1L]]$ds
  expect_identical(.gc_frames(dat$integration_specs), character())
  expect_identical(ds$sex$args$prob, 0.3)
  expect_identical(ds$age$args$sd, 9)
  expect_identical(unclass(ds$age$envir), list(offset = 1))
  # Rebuilt where none of those names exists.
  expect_identical(.regenerate_integration(dat)$data$integration_points,
                   dat$integration_points)
  expect_equal(mean(dat$integration_points[1L, , "age"]), 56,
               tolerance = 1e-12)
  # Specifications stored with their environment (by an earlier version)
  # still evaluate.
  legacy_ds <- list(age = distr(qnorm, mean = age_mean, sd = age_sd))
  expect_true(is.environment(legacy_ds$age$envir))
  expect_equal(eval_distr(legacy_ds$age, 0.5, list(age_mean = 3, age_sd = 1)),
               3)
})

test_that("imputed data carry no environment per imputation", {
  dat <- .several_imputed()
  for (k in seq_along(dat$imputations)) {
    expect_identical(.gc_frames(dat$imputations[[k]]$integration_specs),
                     character())
    expect_identical(dat$imputations[[k]]$integration_specs$construction$method,
                     "ranked")
  }
  leg <- suppressWarnings(add_integration(
    dat, n_int = 16L, verbose = FALSE,
    construction = "legacy",
    x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  expect_identical(leg$imputations[[2L]]$integration_specs$construction$method,
                   "legacy")
})

test_that("the default number of points follows the family", {
  expect_identical(.default_n_int("binomial"), 256L)
  expect_identical(.default_n_int("normal"), 256L)
  expect_identical(.default_n_int("poisson"), 256L)
  expect_identical(.default_n_int("negbinomial"), 256L)
  expect_identical(.default_n_int("survival"), 64L)
  dat <- .gc_integrate(.gc_data())
  expect_identical(dat$n_int, 256L)
  expect_identical(dim(dat$integration_points)[[2L]], 256L)
  ipd <- data.frame(trt = "A", time = c(2, 3, 5, 7, 8, 11),
                    status = c(1, 0, 1, 1, 0, 1),
                    x = c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4))
  agd <- data.frame(trt = "B", time = c(3, 6, 4, 9), status = c(1, 0, 1, 1),
                    x_mean = 0.2, x_sd = 1)
  surv <- suppressMessages(combine_data(
    set_ipd(ipd, "trt", covariates = "x", family = "survival",
            time = "time", status = "status"),
    set_agd_surv(agd, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd")
  ))
  s <- add_integration(surv, verbose = FALSE,
                       x = distr(qnorm, mean = x_mean, sd = x_sd))
  expect_identical(s$n_int, 64L)
  # An explicit value is honored.
  expect_identical(.gc_integrate(.gc_data(), n_int = 100L)$n_int, 100L)
})

test_that("the checks judge the grid and the declaration apart", {
  dat <- .gc_data(c("age", "sex"))
  # A declared SD that is not the row's: an error of the declaration, not of
  # the points.
  expect_warning(
    add_integration(dat, n_int = 64L, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = 12),
                    sex = distr(qbern, prob = sex_mean)),
    class = "mlumr_integration_declaration"
  )
  # A heavy tail: an error of the points at this resolution.
  heavy <- dat
  heavy$agd$data$age_mean <- exp(2)
  heavy$agd$data$age_sd <- sqrt((exp(4) - 1) * exp(4))
  expect_warning(
    add_integration(heavy, n_int = 64L, verbose = FALSE,
                    age = distr(qlnorm, meanlog = 0, sdlog = 2),
                    sex = distr(qbern, prob = sex_mean)),
    class = "mlumr_integration_grid"
  )
  # Within budget: no warning of either class.
  ok <- withCallingHandlers(
    add_integration(dat, n_int = 64L, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd),
                    sex = distr(qbern, prob = sex_mean)),
    mlumr_integration_grid = function(w) stop("grid warning"),
    mlumr_integration_declaration = function(w) stop("declaration warning")
  )
  ck <- check_integration(ok, verbose = FALSE,
                          age = distr(qnorm, mean = age_mean, sd = age_sd),
                          sex = distr(qbern, prob = sex_mean))
  m <- ck$marginals
  expect_true(all(m$grid_error <= 1))
  expect_lt(max(m$declaration_error), 1e-6)
  expect_identical(ck$verdict$target_moments, "close")
  expect_identical(ck$verdict$declaration, "close")
  # The binary error is the prevalence error over 1 / (2 n_int).
  s <- m[m$covariate == "sex", ]
  expect_equal(s$grid_error, abs(19 / 64 - 0.3) * 128, tolerance = 1e-3)
  # The normal SD error over 0.02 SD.
  a <- m[m$covariate == "age", ]
  pop <- function(x) sqrt(mean((x - mean(x))^2))
  expect_equal(a$grid_error,
               abs(pop(qnorm((1:64 - 0.5) / 64)) - 1) / 0.02, tolerance = 1e-3)
  # At 16 points the SD is outside its budget.
  coarse <- suppressWarnings(add_integration(
    dat, n_int = 16L, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    sex = distr(qbern, prob = sex_mean)
  ))
  ck16 <- check_integration(coarse, verbose = FALSE,
                            age = distr(qnorm, mean = age_mean, sd = age_sd),
                            sex = distr(qbern, prob = sex_mean))
  expect_identical(ck16$verdict$target_moments, "review")
})

# X standard normal cut at zero, B binary of prevalence 0.4, latent
# correlation 0.7: the cells of a joint arm and a row of a subgroup table.
.gc_cells <- function(n_int, construction) {
  ds <- list(X = distr(qnorm, mean = 0, sd = 1), B = distr(qbern, prob = 0.4))
  R <- matrix(c(1, 0.7, 0.7, 1), 2, dimnames = rep(list(c("X", "B")), 2))
  z <- list(
    list(level = .subgroup_latent_z(.subgroup_interval("X >= 0"), ds$X, list()),
         rest = .subgroup_latent_z(.subgroup_interval("X < 0"), ds$X, list())),
    list(level = .subgroup_latent_z(.subgroup_interval("B == 1"), ds$B, list()),
         rest = .subgroup_latent_z(.subgroup_interval("B == 0"), ds$B, list()))
  )
  pi <- .joint_cell_pi(z[[1]], z[[2]], 0.7)
  pts <- .joint_cell_points(z[[1]], z[[2]], pi$log_pi, 0.7, 1:2, ds, list(),
                            c("X", "B"), n_int, R, NULL, construction)
  list(z = z, pi = pi, X = pts$X)
}

test_that("the cells of a joint arm read the first score at its midpoints", {
  cl <- .gc_cells(64L, "ranked")
  risk <- function(x, b) stats::plogis(-1 + 0.8 * x + 0.5 * b)
  lv <- list(c(1, 1), c(1, 2), c(2, 1), c(2, 2))
  s <- sqrt(1 - 0.49)
  err <- vapply(1:4, function(c) {
    i1 <- cl$z[[1]][[lv[[c]][1]]]
    i2 <- cl$z[[2]][[lv[[c]][2]]]
    b <- if (lv[[c]][2] == 1) 1 else 0
    w <- function(z) {
      stats::dnorm(z) * (stats::pnorm((i2[2] - 0.7 * z) / s) -
                           stats::pnorm((i2[1] - 0.7 * z) / s))
    }
    lo <- max(i1[1], -40)
    hi <- min(i1[2], 40)
    exact <- stats::integrate(function(z) w(z) * risk(z, b), lo, hi,
                              rel.tol = 1e-12)$value /
      stats::integrate(w, lo, hi, rel.tol = 1e-12)$value
    mean(risk(cl$X[c, , "X"], cl$X[c, , "B"])) - exact
  }, numeric(1))
  # The raw first coordinate (mean 0.4926 at 64 points) biased every cell
  # risk the same way, up to 3.8e-3; the bin centers leave 2e-4.
  expect_lt(max(abs(err)), 5e-4)
  leg <- .gc_cells(64L, "legacy")
  expect_false(identical(leg$X, cl$X))
})

test_that("a row of a subgroup table reads its laws at their midpoints", {
  ds <- list(X = distr(qnorm, mean = 0, sd = 1), B = distr(qbern, prob = 0.4),
             Z = distr(qnorm, mean = 0, sd = 1))
  R <- matrix(c(1, 0.7, 0.3, 0.7, 1, 0.2, 0.3, 0.2, 1), 3,
              dimnames = rep(list(c("X", "B", "Z")), 2))
  for (n in c(64L, 256L)) {
    u <- .subgroup_row_uniforms("X >= 0.5", list(), ds, c("X", "B", "Z"), n,
                                R, "row", "ranked")
    # The table covariate at the midpoints of its condition's interval.
    lo <- stats::pnorm(0.5)
    expect_equal(sort(u[, 1]), lo + (1:n - 0.5) / n * (1 - lo),
                 tolerance = 1e-12)
    # B at its prevalence given the condition, within 1 / (2 n).
    p <- stats::integrate(function(z) {
      stats::dnorm(z) * stats::pnorm((0.7 * z - stats::qnorm(0.6)) / sqrt(0.51))
    }, 0.5, Inf, rel.tol = 1e-13)$value / stats::pnorm(-0.5)
    expect_lte(abs(mean(u[, 2] > 0.6) - p), 0.5 / n + 1e-12)
    # Z at the midpoint quantiles of its law given the condition.
    zs <- sort(stats::qnorm(u[, 3]))
    cdf <- vapply(zs, function(t) {
      stats::integrate(function(z) {
        stats::dnorm(z) * stats::pnorm((t - 0.3 * z) / sqrt(0.91))
      }, 0.5, Inf, rel.tol = 1e-13)$value / stats::pnorm(-0.5)
    }, numeric(1))
    expect_lt(max(abs(cdf - (1:n - 0.5) / n)), 1e-9)
  }
})

test_that("a further covariate of a cell is read at the midpoints of its law", {
  # X cut at 0, B binary 0.4, and W binary 0.3 correlated with both.
  R <- matrix(c(1, 0.7, 0.4, 0.7, 1, 0.5, 0.4, 0.5, 1), 3,
              dimnames = rep(list(c("X", "B", "W")), 2))
  ds <- list(X = distr(qnorm, mean = 0, sd = 1), B = distr(qbern, prob = 0.4),
             W = distr(qbern, prob = 0.3))
  lat <- function(text, d) .subgroup_latent_z(.subgroup_interval(text), d, list())
  z <- list(list(level = lat("X >= 0", ds$X), rest = lat("X < 0", ds$X)),
            list(level = lat("B == 1", ds$B), rest = lat("B == 0", ds$B)))
  pi <- .joint_cell_pi(z[[1]], z[[2]], 0.7)
  b <- drop(R[3, 1:2] %*% solve(R[1:2, 1:2]))
  s3 <- sqrt(1 - sum(b * R[3, 1:2]))
  s2 <- sqrt(1 - 0.49)
  lv <- list(c(1, 1), c(1, 2), c(2, 1), c(2, 2))
  for (n in c(64L, 256L)) {
    X <- .joint_cell_points(z[[1]], z[[2]], pi$log_pi, 0.7, 1:2, ds, list(),
                            c("X", "B", "W"), n, R, NULL, "ranked")$X
    for (c in 1:4) {
      i1 <- z[[1]][[lv[[c]][1]]]
      i2 <- z[[2]][[lv[[c]][2]]]
      # P(W = 1 | cell) by quadrature over the first score, the second in
      # closed form given the first.
      inner <- function(z1) {
        vapply(z1, function(v) {
          stats::integrate(function(z2) {
            stats::dnorm((z2 - 0.7 * v) / s2) / s2 *
              stats::pnorm((b[1] * v + b[2] * z2 - stats::qnorm(0.7)) / s3)
          }, max(i2[1], -40), min(i2[2], 40), rel.tol = 1e-12)$value
        }, numeric(1))
      }
      g <- function(z1) {
        stats::pnorm((i2[2] - 0.7 * z1) / s2) - stats::pnorm((i2[1] - 0.7 * z1) / s2)
      }
      lo <- max(i1[1], -40)
      hi <- min(i1[2], 40)
      p <- stats::integrate(function(v) stats::dnorm(v) * inner(v), lo, hi,
                            rel.tol = 1e-11)$value /
        stats::integrate(function(v) stats::dnorm(v) * g(v), lo, hi,
                         rel.tol = 1e-11)$value
      expect_lte(abs(mean(X[c, , "W"]) - p), 0.5 / n + 1e-9)
    }
  }
})

test_that("a margin declared constant is judged by equality", {
  dat <- .gc_data(c("age", "sex"))
  dat$agd$data$age_sd <- 0
  # A normal quantile function with SD zero: every point at the mean, which
  # is neither a grid error nor a declaration error.
  out <- withCallingHandlers(
    add_integration(dat, n_int = 64L, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd),
                    sex = distr(qbern, prob = sex_mean)),
    mlumr_integration_grid = function(w) stop(conditionMessage(w)),
    mlumr_integration_declaration = function(w) stop(conditionMessage(w))
  )
  m <- .margin_judgments(out$integration_points, out$agd$data,
                         out$integration_specs)
  expect_identical(m$grid_error[m$covariate == "age"], 0)
  expect_identical(m$declaration_error[m$covariate == "age"], 0)
  # A constant declared away from the reported mean is a declaration error.
  expect_warning(
    add_integration(dat, n_int = 64L, verbose = FALSE,
                    age = distr(qnorm, mean = 50, sd = age_sd),
                    sex = distr(qbern, prob = sex_mean)),
    class = "mlumr_integration_declaration"
  )
})

# The stored values of `distr()` arguments, case by case.
.gc_two <- function(age_sd = 9, sex_mean = 0.3) {
  dat <- .gc_data(c("age", "sex"))
  dat$agd$data$age_sd <- age_sd
  dat$agd$data$sex_mean <- sex_mean
  dat
}

test_that("a binding that holds NULL is kept, not lost", {
  build <- function() {
    offset <- NULL
    suppressWarnings(add_integration(
      .gc_two(), n_int = 64L, verbose = FALSE,
      age = distr(qnorm,
                  mean = if (is.null(offset)) age_mean else age_mean + offset,
                  sd = age_sd),
      sex = distr(qbern, prob = sex_mean)
    ))
  }
  dat <- build()
  vals <- unclass(dat$integration_specs$studies[[1L]]$ds$age$envir)
  expect_true("offset" %in% names(vals))
  expect_null(vals$offset)
  expect_equal(mean(dat$integration_points[1L, , "age"]), 55, tolerance = 1e-12)
  expect_identical(.regenerate_integration(dat)$data$integration_points,
                   dat$integration_points)
})

test_that("the capture rule keeps what each kind of name needs", {
  age_mean <- 999
  big <- rep(0.5, 1e5)
  shift <- function(m) m + 1
  gshift <- 3
  reads_global <- function(m) m + gshift
  makeActiveBinding("active", function() 2, environment())
  build <- function(o) {
    suppressWarnings(add_integration(
      .gc_two(), n_int = 64L, verbose = FALSE,
      age = distr(qnorm, mean = shift(age_mean) + o + active + big[[1L]] +
                    stats::qlogis(0.5) + plogis(0) - 0.5 + reads_global(0) -
                    gshift, sd = age_sd),
      sex = distr(qbern, prob = sex_mean)
    ))
  }
  dat <- build(o = 4)
  vals <- unclass(dat$integration_specs$studies[[1L]]$ds$age$envir)
  # The column shadows the global `age_mean`: not captured, and the row wins.
  expect_false("age_mean" %in% names(vals))
  expect_equal(mean(dat$integration_points[1L, , "age"]),
               55 + 1 + 4 + 2 + 0.5 + 0 + 0.5 - 0.5 + 3 - 3, tolerance = 1e-12)
  # A function is kept as it is, its environment with it.
  expect_identical(vals$shift, shift)
  expect_identical(vals$reads_global, reads_global)
  # A promise (the argument `o`) and an active binding are read once.
  expect_identical(vals$o, 4)
  expect_identical(vals$active, 2)
  # A large object is kept whole.
  expect_identical(vals$big, big)
  # A function of a package other than base is kept, bound to its namespace,
  # so that it resolves where the package is not attached.
  expect_identical(vals$plogis, stats::plogis)
  expect_true(isNamespace(environment(vals$plogis)))
  # Base R is not copied.
  expect_false(any(c("if", "+", "-", "[[", "::") %in% names(vals)))
})

test_that("the declaration check reads a reported SD of zero as a constant", {
  judge <- function(dat, ...) {
    out <- suppressWarnings(add_integration(dat, n_int = 64L, verbose = FALSE,
                                            ...))
    m <- .margin_judgments(out$integration_points, out$agd$data,
                           out$integration_specs)
    stats::setNames(m$declaration_error, m$covariate)
  }
  sex <- distr(qbern, prob = sex_mean)
  # Reported constant, declared variable: an error at equal means.
  expect_identical(judge(.gc_two(age_sd = 0),
                         age = distr(qnorm, mean = age_mean, sd = 9),
                         sex = sex)[["age"]], Inf)
  expect_warning(
    add_integration(.gc_two(age_sd = 0), n_int = 64L, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = 9), sex = sex),
    class = "mlumr_integration_declaration"
  )
  # Declared constant, reported variable.
  expect_identical(judge(.gc_two(age_sd = 9),
                         age = distr(qnorm, mean = age_mean, sd = 0),
                         sex = sex)[["age"]], Inf)
  # Both constant at the same mean.
  expect_identical(judge(.gc_two(age_sd = 0),
                         age = distr(qnorm, mean = age_mean, sd = age_sd),
                         sex = sex)[["age"]], 0)
  # An unreported SD is not compared.
  expect_lt(judge(.gc_two(age_sd = NA),
                  age = distr(qnorm, mean = age_mean, sd = 12),
                  sex = sex)[["age"]], 1e-9)
  # A binary covariate reported at prevalence 0 or 1.
  for (p in c(0, 1)) {
    expect_identical(judge(.gc_two(sex_mean = p),
                           age = distr(qnorm, mean = age_mean, sd = age_sd),
                           sex = sex)[["sex"]], 0)
    expect_identical(judge(.gc_two(sex_mean = p),
                           age = distr(qnorm, mean = age_mean, sd = age_sd),
                           sex = distr(qbern, prob = 0.3))[["sex"]] > 1, TRUE)
  }
})

test_that("a spread at a far location is not taken for a constant", {
  # SD 1 at a mean of 1e14: some 45 units of rounding, a real spread that a
  # tolerance of 1e-8 times the mean (1e6) would take for none.
  judge <- function(dat, flatten = FALSE) {
    out <- suppressWarnings(add_integration(
      dat, n_int = 64L, verbose = FALSE,
      age = distr(qnorm, mean = age_mean, sd = 1),
      sex = distr(qbern, prob = sex_mean)
    ))
    if (flatten) out$integration_points[, , "age"] <- 1e14
    m <- .margin_judgments(out$integration_points, out$agd$data,
                           out$integration_specs)
    m[m$covariate == "age", ]
  }
  dat <- .gc_two(age_sd = 1)
  dat$agd$data$age_mean <- 1e14
  m <- judge(dat)
  expect_equal(m$declared_sd, 1, tolerance = 1e-4)
  expect_lt(m$grid_error, 1)
  expect_lt(m$declaration_error, 1)
  # Every point at the mean removes the declared spread: a grid error.
  expect_gt(judge(dat, flatten = TRUE)$grid_error, 1)
  # A reported SD of 5 is not the declared SD of 1.
  dat$agd$data$age_sd <- 5
  expect_gt(judge(dat)$declaration_error, 1)
  # A constant at that location is still judged by equality.
  dat$agd$data$age_sd <- 0
  out <- suppressWarnings(add_integration(
    dat, n_int = 64L, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    sex = distr(qbern, prob = sex_mean)
  ))
  m <- .margin_judgments(out$integration_points, out$agd$data,
                         out$integration_specs)
  m <- m[m$covariate == "age", ]
  expect_identical(c(m$grid_error, m$declaration_error), c(0, 0))
})

test_that("rows sharing a declaration are each judged against their summaries", {
  # Two rows declared by the same constants: one set of points and one
  # declared distribution, but each row reports its own mean.
  i <- seq_len(60)
  ipd <- data.frame(trt = "A", y = rep(0:1, 30),
                    age = round(50 + 8 * sin(1.3 * i), 2))
  agd <- data.frame(trt = "B", n = 80, r = c(30, 35), age_mean = c(50, 60),
                    age_sd = 10)
  dat <- combine_data(set_ipd(ipd, "trt", "y", "age"),
                      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                              cov_means = "age_mean", cov_sds = "age_sd"))
  expect_warning(
    out <- add_integration(dat, n_int = 64L, verbose = FALSE,
                           age = distr(qnorm, mean = 50, sd = 10)),
    "age \\(AgD row 2\\): declared mean 50, SD 10; reported mean 60",
    class = "mlumr_integration_declaration"
  )
  m <- .margin_judgments(out$integration_points, out$agd$data,
                         out$integration_specs)
  expect_identical(m$summary_mean, c(50, 60))
  expect_lt(m$declaration_error[[1L]], 1e-9)
  expect_equal(m$declaration_error[[2L]], 100, tolerance = 1e-9)
  # The grid error, a property of the shared points, is the same.
  expect_identical(m$grid_error[[1L]], m$grid_error[[2L]])
  ck <- check_integration(out, verbose = FALSE,
                          age = distr(qnorm, mean = 50, sd = 10))
  expect_identical(ck$verdict$declaration, "review")
})
