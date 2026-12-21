# The association of a nominal group with the other covariates in the
# patient-level data: the statistics, their null distributions, the Holm
# adjustment, and the warnings of add_integration() and check_integration().

test_that("a small source gives the exact statistic and p value by hand", {
  # Levels 0, 0, 1, 1, 2, 2 and a binary covariate 1, 1, 0, 0, 1, 0: k = (2,
  # 0, 1), b = (2, 2, 2), f = 1/2, so T = sum (k - 1)^2 / (2 / 4) = 4. The 20
  # arrangements of three 1s: the 12 with counts (2, 1, 0) in some order give
  # T = 4 and the 8 with (1, 1, 1) give 0, so p = 12 / 20. Cramer's V is
  # sqrt(4 / (6 * 1)).
  g <- c(0, 0, 1, 1, 2, 2)
  x <- c(1, 1, 0, 0, 1, 0)
  r <- mlumr:::.independence_pair(g, x, rep("s", 6), "discrete", 2026, 99)
  expect_equal(r$statistic, 4, tolerance = 1e-12)
  expect_identical(r$null, "exact")
  expect_equal(r$p_value, 12 / 20, tolerance = 1e-12)
  expect_equal(r$effect, sqrt(4 / 6), tolerance = 1e-12)
  expect_equal(unname(r$means), c(1, 0, 0.5))
})

test_that("the statistic does not depend on level labels or source order", {
  g <- c(0, 0, 1, 1, 2, 2, 0, 1, 2, 2, 1, 0)
  x <- c(1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1)
  src <- rep(c("S1", "S2"), each = 6)
  base <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 99)
  expect_identical(base$null, "exact")
  relabeled <- mlumr:::.independence_pair(c(2, 0, 1)[g + 1], x, src,
                                          "discrete", 2026, 99)
  o <- c(7:12, 1:6)
  reordered <- mlumr:::.independence_pair(g[o], x[o], src[o], "discrete",
                                          2026, 99)
  for (r in list(relabeled, reordered)) {
    expect_equal(r$statistic, base$statistic, tolerance = 1e-12)
    expect_equal(r$p_value, base$p_value, tolerance = 1e-12)
  }
  # By permutation too: the draws do not depend on the labels, and the
  # sources are taken in the order of their labels.
  set.seed(1)
  gl <- sample(0:2, 300, TRUE)
  xl <- stats::rbinom(300, 1, 0.5)
  sl <- rep(c("A", "B"), each = 150)
  pair <- function(g, x, s) {
    mlumr:::.independence_pair(g, x, s, "discrete", 7, 199,
                               asymptotic = FALSE)
  }
  p1 <- pair(gl, xl, sl)
  p2 <- pair(c(1, 2, 0)[gl + 1], xl, sl)
  o <- c(151:300, 1:150)
  p3 <- pair(gl[o], xl[o], sl[o])
  expect_identical(p1$null, "permutation")
  expect_equal(p2$p_value, p1$p_value, tolerance = 1e-12)
  expect_equal(p3$p_value, p1$p_value, tolerance = 1e-12)
})

test_that("the covariate is permuted within each source", {
  # Within each source the covariate does not depend on the level; between
  # sources both differ, so pooled they look associated.
  g <- c(rep(0:1, 20), rep(1:2, 20))
  x <- c(rep(c(1, 1, 1, 1, 0), 8), rep(c(0, 0, 0, 0, 1), 8))
  src <- rep(c("S1", "S2"), each = 40)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 999)
  expect_identical(r$null, "exact")
  expect_gt(r$p_value, 0.5)
  pooled <- mlumr:::.independence_pair(g, x, rep("all", 80), "discrete", 2026,
                                       999)
  expect_lt(pooled$p_value, 0.01)
})

test_that("the permutation p value carries the plus-one correction", {
  # Two sources of 300: too many tables to list, and permutations asked for.
  g <- rep(rep(0:2, each = 100), 2)
  x <- rep(rep(c(0, 1, 1), each = 100), 2)
  r <- mlumr:::.independence_pair(g, x, rep(c("s", "t"), each = 300),
                                  "discrete", 2026, 99, asymptotic = FALSE)
  expect_identical(r$null, "permutation")
  expect_identical(r$p_value, 1 / 100)
})

test_that("a continuous covariate is read by the Kruskal and Wallis statistic", {
  set.seed(3)
  g <- rep(0:2, each = 30)
  x <- stats::rnorm(90) + 0.3 * g
  x[5] <- x[6]
  r <- mlumr:::.independence_pair(g, x, rep("s", 90), "continuous", 2026, 199)
  expect_equal(r$statistic,
               unname(stats::kruskal.test(x, factor(g))$statistic),
               tolerance = 1e-10)
  expect_equal(r$effect, r$statistic / 89, tolerance = 1e-12)
  expect_equal(unname(r$means), as.vector(tapply(x, g, mean)))
})

test_that("uninformative sources are left out and named", {
  g <- c(0, 1, 2, 0, 1, 2, 0, 0, 0)
  x <- c(1, 0, 1, 1, 1, 1, 0, 1, 0)
  src <- rep(c("S1", "S2", "S3"), each = 3)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 99)
  expect_identical(r$left_out, c("S2 (the covariate is constant)",
                                 "S3 (one level of the group)"))
  expect_identical(r$n, 3L)
  none <- mlumr:::.independence_pair(g[4:9], x[4:9], src[4:9], "discrete",
                                     2026, 99)
  expect_true(is.na(none$p_value))
})

test_that("the p values are adjusted by Holm's method over the pairs", {
  set.seed(5)
  n <- 240
  code <- sample(0:2, n, TRUE)
  ipd <- data.frame(x1 = stats::rbinom(n, 1, c(0.3, 0.5, 0.7)[code + 1]),
                    x2 = stats::rbinom(n, 1, 0.5),
                    x3 = stats::rbinom(n, 1, c(0.45, 0.5, 0.55)[code + 1]),
                    g2 = as.integer(code == 1), g3 = as.integer(code == 2))
  groups <- list(g = list(name = "g", indicators = c("g2", "g3"),
                          ordered = FALSE, reference = "first",
                          reference_label = "reference"))
  tab <- mlumr:::.nominal_association(
    ipd, groups, c("x1", "x2", "x3", "g2", "g3"),
    c(x1 = "discrete", x2 = "discrete", x3 = "discrete", g = "discrete"),
    2026, 999
  )
  p <- tab$p_value
  o <- order(p)
  holm <- numeric(3)
  holm[o] <- pmin(1, cummax(p[o] * (3:1)))
  expect_equal(tab$p_adjusted, holm, tolerance = 1e-15)
  expect_s3_class(tab, "mlumr_nominal_independence")
  expect_identical(tab$covariate, c("x1", "x2", "x3"))
})

test_that("the permutations leave the session's random numbers alone", {
  g <- rep(rep(0:2, each = 50), 2)
  x <- rep(c(0, 1), 150)
  src <- rep(c("s", "t"), each = 150)
  pair <- function(kind) {
    mlumr:::.independence_pair(g, if (kind == "continuous") seq_along(x) %% 7 +
                                 x / 10 else x, src, kind, 2026, 99,
                               asymptotic = FALSE)
  }
  for (kind in c("discrete", "continuous")) {
    set.seed(11)
    first <- stats::runif(1)
    set.seed(11)
    r1 <- pair(kind)
    second <- stats::runif(1)
    expect_identical(r1$null, "permutation")
    expect_identical(first, second)
    expect_identical(pair(kind)$p_value, r1$p_value)
  }
})

# Patients with an association of `x` with the nominal group (and `w`
# without one), and one aggregate row.
.ni_data <- function(shift = 0.8) {
  withr::local_seed(2026)
  n <- 400
  code <- sample(0:2, n, TRUE)
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                    x = stats::rnorm(n) + shift * code,
                    w = stats::rnorm(n),
                    g2 = as.integer(code == 1), g3 = as.integer(code == 2))
  agd <- data.frame(trt = "B", n = 200, r = 80, x_mean = 0, x_sd = 1,
                    w_mean = 0, w_sd = 1, g2_mean = 0.3, g3_mean = 0.3)
  combine_data(set_ipd(ipd, "trt", "y", c("x", "w", "g2", "g3")),
               set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x_mean", "w_mean", "g2_mean", "g3_mean"),
                       cov_sds = c("x_sd", "w_sd", NA, NA)))
}

.ni_integrate <- function(dat, ...) {
  add_integration(dat, n_int = 128L, verbose = FALSE,
                  x = distr(qnorm, mean = x_mean, sd = x_sd),
                  w = distr(qnorm, mean = w_mean, sd = w_sd),
                  g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE),
                  ...)
}

test_that("add_integration() warns on a clear association, never refuses", {
  expect_warning(dat <- .ni_integrate(.ni_data()),
                 paste0("`g` and `x` \\(location\\): epsilon squared .*; mean ",
                        "by level of `g`: reference"),
                 class = "mlumr_nominal_association")
  tab <- dat$integration_specs$independence
  expect_identical(tab$covariate, c("x", "x", "w", "w"))
  expect_identical(tab$test, c("location", "spread", "location", "spread"))
  expect_lte(tab$p_adjusted[[1]], 0.01)
  expect_true(all(tab$p_adjusted[3:4] > 0.01))
  expect_identical(nominal_independence(dat)$p_value, tab$p_value)
  # Without an association: no warning, and the message gives the effect.
  msgs <- character()
  expect_no_warning(withCallingHandlers(
    add_integration(.ni_data(0), n_int = 128L,
                    x = distr(qnorm, mean = x_mean, sd = x_sd),
                    w = distr(qnorm, mean = w_mean, sd = w_sd),
                    g = categorical(g2 = g2_mean, g3 = g3_mean,
                                    ordered = FALSE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ), class = "mlumr_nominal_association")
  expect_true(any(grepl("set aside \\(strongest association in the patient-level data: `", msgs)))
  # An ordered group is not tested: it carries its association.
  ord <- suppressWarnings(add_integration(
    .ni_data(), n_int = 128L, verbose = FALSE,
    x = distr(qnorm, mean = x_mean, sd = x_sd),
    w = distr(qnorm, mean = w_mean, sd = w_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  expect_null(ord$integration_specs$independence)
  expect_null(nominal_independence(ord))
})

test_that("check_integration() and compare_populations() read the table", {
  dat <- suppressWarnings(.ni_integrate(.ni_data()))
  expect_warning(
    ci <- check_integration(dat, x = distr(qnorm, mean = x_mean, sd = x_sd),
                            w = distr(qnorm, mean = w_mean, sd = w_sd),
                            g = categorical(g2 = g2_mean, g3 = g3_mean,
                                            ordered = FALSE),
                            verbose = FALSE),
    class = "mlumr_nominal_association"
  )
  expect_identical(ci$nominal_independence$p_value,
                   dat$integration_specs$independence$p_value)
  cp <- compare_populations(dat)
  expect_identical(attr(cp, "nominal_independence"),
                   dat$integration_specs$independence)
  expect_output(print(cp), "g ~ x \\(location\\): epsilon squared")
  expect_output(print(nominal_independence(dat)), "Holm")
})


test_that("a count declared only through by_study is read as a table", {
  # The count is 2 at level 0, 0 or 4 at level 1, 1 or 3 at level 2: its
  # distribution differs between levels, its mean ranks do not.
  ipd_of <- function(trt, study) {
    withr::local_seed(if (study == "S1") 1 else 2)
    n <- 150
    code <- rep(0:2, length.out = n)
    k <- ifelse(code == 0, 2, ifelse(code == 1, sample(c(0, 4), n, TRUE),
                                     sample(c(1, 3), n, TRUE)))
    set_ipd(data.frame(trt = trt, study = study, y = rep(0:1, 75), k = k,
                       g2 = as.integer(code == 1), g3 = as.integer(code == 2)),
            "trt", "y", c("k", "g2", "g3"), study = "study")
  }
  agd <- set_agd(data.frame(trt = c("C", "B"), study = c("S3", "S4"), n = 100,
                            r = 40, k_mean = 2, k_sd = 1.4, g2_mean = 1 / 3,
                            g3_mean = 1 / 3),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("k_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("k_sd", NA, NA), study = "study")
  dat <- combine_data(ipd = list(ipd_of("A", "S1"), ipd_of("B", "S2")),
                      agd = list(agd))
  expect_warning(
    d <- add_integration(
      dat, n_int = 64L, verbose = FALSE,
      g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE),
      by_study = list(S3 = list(k = distr(qpois, lambda = k_mean)),
                      S4 = list(k = distr(qpois, lambda = k_mean)))
    ),
    "`g` and `k`: Cramer's V", class = "mlumr_nominal_association"
  )
  tab <- d$integration_specs$independence
  expect_identical(tab$kind, "discrete")
  expect_identical(tab$test, "table")
  expect_identical(tab, nominal_independence(d))
})

test_that("the kind of a covariate is read from the patient-level data", {
  groups <- list(g = list(name = "g", indicators = c("g2", "g3"),
                          ordered = FALSE, reference = "first",
                          reference_label = "reference"))
  ipd <- data.frame(few = rep(c(1.5, 2.5, 3.5), 20),
                    many_whole = rep(1:20, 3),
                    many = seq(0.05, 3, by = 0.05),
                    g2 = rep(c(0, 1, 0), 20), g3 = rep(c(0, 0, 1), 20))
  ds <- list(few = distr(qnorm, mean = 0, sd = 1),
             many_whole = distr(qpois, lambda = 10),
             many = distr(qnorm, mean = 0, sd = 1))
  kinds <- mlumr:::.independence_kinds(
    ipd, groups, c("few", "many_whole", "many", "g2", "g3"), list(ds),
    data.frame(x = 1)
  )
  expect_identical(kinds, c(few = "discrete", many_whole = "discrete",
                            many = "continuous", g = "discrete"))
  # Without the declaration, a whole-valued covariate of many values is read
  # through its ranks.
  ds$many_whole <- distr(qnorm, mean = 10, sd = 3)
  kinds <- mlumr:::.independence_kinds(
    ipd, groups, c("few", "many_whole", "many", "g2", "g3"), list(ds),
    data.frame(x = 1)
  )
  expect_identical(kinds[["many_whole"]], "continuous")
})

test_that("a difference of spread is seen beside a shift of ranks", {
  set.seed(9)
  code <- rep(0:2, each = 100)
  x <- stats::rnorm(300, 0, c(0.5, 1, 2)[code + 1])
  ipd <- data.frame(x = x, g2 = as.integer(code == 1),
                    g3 = as.integer(code == 2))
  groups <- list(g = list(name = "g", indicators = c("g2", "g3"),
                          ordered = FALSE, reference = "first",
                          reference_label = "reference"))
  tab <- mlumr:::.nominal_association(ipd, groups, c("x", "g2", "g3"),
                                      c(x = "continuous", g = "discrete"),
                                      2026, 999)
  expect_identical(tab$test, c("location", "spread"))
  expect_gt(tab$p_value[[1]], 0.05)
  expect_lt(tab$p_value[[2]], 0.01)
  d <- abs(x - stats::median(x))
  expect_equal(tab$statistic[[2]],
               unname(stats::kruskal.test(d, factor(code))$statistic),
               tolerance = 1e-10)
  # Two sources with different centers: the deviations are from each
  # source's own median, and the statistic is the sum over sources.
  ipd$.study <- rep(c("A", "B"), 150)
  ipd$x <- x + ifelse(ipd$.study == "B", 10, 0)
  tab <- mlumr:::.nominal_association(ipd, groups, c("x", "g2", "g3"),
                                      c(x = "continuous", g = "discrete"),
                                      2026, 999)
  h <- sum(vapply(c("A", "B"), function(s) {
    i <- ipd$.study == s
    # Ranks, not the deviations: kruskal.test() counts ties on values
    # printed to 15 digits, and two deviations about the median can differ
    # in the last bit.
    dev <- abs(ipd$x[i] - stats::median(ipd$x[i]))
    unname(stats::kruskal.test(rank(dev), factor(code[i]))$statistic)
  }, 0))
  expect_equal(tab$statistic[[2]], h, tolerance = 1e-10)
})

# Every distinct arrangement of a vector, one per column: the null by brute
# force, against which the listed tables are checked.
.ni_arrangements <- function(x) {
  vals <- unique(x)
  if (length(vals) <= 1L) return(matrix(x, length(x), 1L))
  first <- vals[[1L]]
  rest <- x[x != first]
  sub <- .ni_arrangements(rest)
  pos <- utils::combn(length(x), sum(x == first), simplify = FALSE)
  do.call(cbind, lapply(pos, function(p) {
    b <- matrix(NA_real_, length(x), ncol(sub))
    b[p, ] <- first
    b[-p, ] <- sub
    b
  }))
}

.ni_brute <- function(g, x, src, kind) {
  parts <- lapply(sort(unique(src)), function(s) {
    i <- src == s
    list(g = g[i], x = if (kind == "continuous") rank(x[i]) else x[i])
  })
  stat <- function(p, xs) {
    if (kind == "continuous") {
      n <- length(xs)
      tt <- table(xs)
      mlumr:::.independence_kw(xs, p$g, 1 - sum(tt^3 - tt) / (n^3 - n))
    } else {
      mlumr:::.independence_pearson(xs, p$g)
    }
  }
  observed <- sum(vapply(parts, function(p) stat(p, p$x), 0))
  per <- lapply(parts, function(p) {
    a <- .ni_arrangements(p$x)
    vapply(seq_len(ncol(a)), function(k) stat(p, a[, k]), 0)
  })
  total <- Reduce(function(a, b) as.vector(outer(a, b, `+`)), per)
  mean(total >= observed - 1e-9 * max(1, abs(observed)))
}

test_that("the listed tables give the p value of every arrangement", {
  withr::local_seed(2026)
  checked <- 0L
  for (rep in 1:200) {
    ns <- sample(4:9, sample(1:2, 1))
    src <- rep(c("a", "b")[seq_along(ns)], ns)
    g <- unlist(lapply(ns, function(n) sample(0:sample(1:3, 1), n, TRUE)))
    kind <- sample(c("discrete", "continuous"), 1)
    x <- unlist(lapply(ns, function(n) {
      if (kind == "discrete") sample(0:sample(1:3, 1), n, TRUE) else
        round(stats::rnorm(n), sample(0:1, 1))
    }))
    # Only cases the brute force can reach: at most 10,000 arrangements.
    arr <- sum(vapply(split(x, src), function(v) {
      mlumr:::.log_arrangements(if (kind == "continuous") rank(v) else v)
    }, 0))
    if (arr > log(1e4)) next
    r <- mlumr:::.independence_pair(g, x, src, kind, 2026, 99)
    if (is.na(r$p_value)) next
    expect_identical(r$null, "exact")
    expect_equal(r$p_value, .ni_brute(g, x, src, kind), tolerance = 1e-12)
    checked <- checked + 1L
  }
  expect_gt(checked, 50L)
  # Deterministic cases: three values against three levels; a table listed
  # by its columns (one patient per level, so the columns bound is smaller);
  # statistics that tie with the observed one.
  cases <- list(
    list(g = c(0, 0, 0, 1, 1, 1, 2, 2, 2), x = c(0, 1, 2, 0, 0, 1, 2, 2, 1)),
    list(g = c(0, 1, 2, 3), x = c(0, 0, 1, 1)),
    list(g = c(0, 0, 1, 1), x = c(0, 1, 0, 1))
  )
  for (cs in cases) {
    st <- mlumr:::.source_table(list(g = cs$g, x = cs$x), "discrete")
    r <- mlumr:::.independence_pair(cs$g, cs$x, rep("s", length(cs$g)),
                                    "discrete", 2026, 99)
    expect_equal(r$p_value, .ni_brute(cs$g, cs$x, rep("s", length(cs$g)),
                                      "discrete"), tolerance = 1e-12)
  }
  b <- mlumr:::.margin_table_bound(c(2, 2), c(1, 1, 1, 1))
  expect_lt(b[["cols"]], b[["rows"]])
})

test_that("a two by two table gives the hypergeometric p value", {
  # 60 patients, 30 at each level, 25 with the covariate: the table is fixed
  # by k, the patients with it at the first level, hypergeometric.
  g <- rep(0:1, each = 30)
  x <- c(rep(1, 17), rep(0, 13), rep(1, 8), rep(0, 22))
  k <- 0:25
  e <- 25 * 30 / 60
  stat <- function(k) {
    o <- c(k, 25 - k, 30 - k, 5 + k)
    ex <- c(e, e, 30 - e, 30 - e)
    sum((o - ex)^2 / ex)
  }
  t_k <- vapply(k, stat, 0)
  expected <- sum(stats::dhyper(k, 25, 35, 30)[t_k >= stat(17) - 1e-9])
  r <- mlumr:::.independence_pair(g, x, rep("s", 60), "discrete", 2026, 99)
  expect_identical(r$null, "exact")
  expect_equal(r$statistic, stat(17), tolerance = 1e-12)
  expect_equal(r$p_value, expected, tolerance = 1e-12)
})

test_that("a rare covariate in a large source is listed, not arranged", {
  # 5,000 patients, one with the covariate: 5,000 arrangements but 3 tables.
  n <- 5000
  g <- rep(0:2, length.out = n)
  x <- c(rep(0, n - 1), 1)
  setTimeLimit(elapsed = 30, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  r <- mlumr:::.independence_pair(g, x, rep("s", n), "discrete", 2026, 9999)
  setTimeLimit(elapsed = Inf)
  expect_identical(r$null, "exact")
  expect_equal(r$p_value, 1, tolerance = 1e-9)
  # What is held: the three tables, not a matrix of arrangements.
  tabs <- mlumr:::.margin_tables(c(n - 1, 1), c(1667, 1667, 1666))
  expect_identical(dim(tabs), c(3L, 6L))
  expect_lt(as.numeric(utils::object.size(tabs)), 1e3)
})

test_that("large sources are referred to the chi-square distribution", {
  withr::local_seed(4)
  n <- 600
  g <- sample(0:2, n, TRUE)
  x <- stats::rbinom(n, 1, c(0.4, 0.45, 0.5)[g + 1])
  src <- rep(c("A", "B"), each = 300)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 9999)
  expect_identical(r$null, "asymptotic")
  expect_equal(r$p_value, stats::pchisq(r$statistic, 4, lower.tail = FALSE),
               tolerance = 1e-12)
  perm <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 9999,
                                     asymptotic = FALSE)
  expect_identical(perm$null, "permutation")
  expect_lt(abs(perm$p_value - r$p_value), 4 * sqrt(r$p_value / 9999) + 0.01)
  # Three values against three levels in two sources: 2 x 2 x 2 degrees.
  x3 <- stats::rbinom(n, 2, 0.5)
  r3 <- mlumr:::.independence_pair(g, x3, src, "discrete", 2026, 9999)
  expect_identical(r3$null, "asymptotic")
  expect_equal(r3$p_value, stats::pchisq(r3$statistic, 8, lower.tail = FALSE),
               tolerance = 1e-12)
  y <- stats::rnorm(n) + 0.15 * g
  k <- mlumr:::.independence_pair(g, y, src, "continuous", 2026, 9999)
  expect_identical(k$null, "asymptotic")
  expect_equal(k$p_value, stats::pchisq(k$statistic, 4, lower.tail = FALSE),
               tolerance = 1e-12)
  # A level with fewer than 20 patients in a source: permutations.
  few <- mlumr:::.independence_pair(c(rep(2, 10), g[-(1:10)] %% 2), y, src,
                                    "continuous", 2026, 99)
  expect_identical(few$null, "permutation")
})

# Patients with `x` associated with the nominal group, and aggregate rows
# given as strata: `assoc` says whether the strata hold the association,
# `rows` how many rows there are and which of them are given as strata.
.ni_strata_data <- function(assoc = TRUE, rows = 1L, stratified = 1L) {
  withr::local_seed(2026)
  n <- 400
  code <- sample(0:2, n, TRUE)
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                    x = stats::rnorm(n) + 0.8 * code, w = stats::rnorm(n),
                    g2 = as.integer(code == 1), g3 = as.integer(code == 2))
  st <- expand.grid(code = 0:2, dx = c(-0.5, 0.5), w = c(-1, 1))
  st$x <- (if (assoc) 0.8 * st$code else 0.8) + st$dx
  st$g2 <- as.integer(st$code == 1)
  st$g3 <- as.integer(st$code == 2)
  st$count <- 20
  m <- function(v) sum(st[[v]] * st$count) / sum(st$count)
  s <- function(v) sqrt(sum((st[[v]] - m(v))^2 * st$count) / (sum(st$count) - 1))
  agd <- data.frame(trt = "B", n = sum(st$count), r = 100 + seq_len(rows),
                    x_mean = m("x"), x_sd = s("x"), w_mean = m("w"),
                    w_sd = s("w"), g2_mean = m("g2"), g3_mean = m("g3"))
  agd <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "w_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", "w_sd", NA, NA))
  strata <- do.call(rbind, lapply(stratified, function(k) {
    cbind(row = k, st[, c("x", "w", "g2", "g3", "count")])
  }))
  agd <- suppressWarnings(set_strata(agd, strata))
  combine_data(set_ipd(ipd, "trt", "y", c("x", "w", "g2", "g3")), agd)
}

test_that("rows given as strata are not warned of, and their association is shown", {
  # Every row given as strata that hold the association: no warning, the
  # table kept, and the strata's effect near the patients'.
  expect_no_warning(d <- suppressMessages(.ni_integrate(.ni_strata_data())))
  tab <- d$integration_specs$independence
  expect_s3_class(tab, "mlumr_nominal_independence")
  expect_identical(attr(tab, "drawn_rows"), character(0))
  expect_identical(attr(tab, "strata_rows"), "row 1 (study AgD_Study)")
  loc <- tab$test == "location" & tab$covariate == "x"
  expect_lte(tab$p_adjusted[loc], 0.01)
  expect_gt(tab$strata_effect[loc], 0.5 * tab$effect[loc])
  expect_identical(nominal_independence(d), tab)
  cp <- suppressWarnings(suppressMessages(compare_populations(d)))
  out <- capture.output(print(cp))
  expect_true(any(grepl("Every aggregate row is given as", out)))
  expect_true(any(grepl("describes the patients only", out)))
  expect_true(any(grepl("in the strata: epsilon squared", out)))
  expect_false(any(grepl("integrated as independent but", out)))
  expect_output(print(tab), "the table describes the patients only")
  # Strata that hold the group independent of `x`: the strata effect shows it.
  d0 <- suppressWarnings(suppressMessages(.ni_integrate(
    .ni_strata_data(assoc = FALSE)
  )))
  tab0 <- d0$integration_specs$independence
  expect_lt(tab0$strata_effect[loc], 0.05)
  # A drawn row beside a row given as strata: the warning names the drawn
  # row only.
  expect_warning(
    d2 <- suppressMessages(.ni_integrate(.ni_strata_data(rows = 2L))),
    "aggregate row 2 \\(study AgD_Study\\) draw the group.*row 1 .* is given as strata",
    class = "mlumr_nominal_association"
  )
  tab2 <- d2$integration_specs$independence
  expect_identical(attr(tab2, "drawn_rows"), "row 2 (study AgD_Study)")
  expect_identical(attr(tab2, "strata_rows"), "row 1 (study AgD_Study)")
  expect_output(print(suppressWarnings(compare_populations(d2))),
                "drawn independently in aggregate row 2")
  # No strata: every row drawn, and no strata effect.
  tab3 <- suppressWarnings(.ni_integrate(.ni_data()))$integration_specs$independence
  expect_true(all(is.na(tab3$strata_effect)))
  expect_identical(attr(tab3, "strata_rows"), character(0))
})

test_that("the warning reacts at an adjusted p of 0.01", {
  tab <- data.frame(group = "g", covariate = "x", kind = "discrete",
                    test = "table", statistic = 9, p_value = 0.005,
                    p_adjusted = 0.005, null = "asymptotic", effect = 0.2,
                    effect_measure = "cramer_v", strata_effect = NA_real_,
                    n = 100L, by_level = "reference 0.2, g2 0.5",
                    left_out = NA_character_)
  attr(tab, "drawn_rows") <- "row 1"
  attr(tab, "strata_rows") <- character(0)
  expect_warning(mlumr:::.warn_nominal_association(tab),
                 "aggregate row 1 draw the group",
                 class = "mlumr_nominal_association")
  tab$p_adjusted <- 0.02
  expect_no_warning(mlumr:::.warn_nominal_association(tab))
})

test_that("the strata effect from the counts equals the repeated rows", {
  withr::local_seed(2026)
  for (rep in 1:60) {
    m <- sample(4:12, 1)
    src <- sample(c("r1", "r2"), m, TRUE)
    g <- sample(0:2, m, TRUE)
    x <- if (rep %% 2) sample(0:3, m, TRUE) else round(stats::rnorm(m), 1)
    x[2] <- x[1]
    w <- sample(0:9, m, TRUE)
    rows <- rep(seq_len(m), w)
    for (test in if (rep %% 2) "table" else c("location", "spread")) {
      got <- mlumr:::.weighted_pair_effect(g, x, w, src, test)
      xs <- x[rows]
      ss <- src[rows]
      if (test == "spread") xs <- abs(xs - stats::ave(xs, ss, FUN = stats::median))
      want <- mlumr:::.independence_pair(g[rows], xs, ss,
                                         if (test == "table") "discrete" else
                                           "continuous", 2026, 9,
                                         with_null = FALSE)
      expect_equal(got$effect, want$effect, tolerance = 1e-12)
      expect_equal(got$statistic, want$statistic, tolerance = 1e-12)
      expect_identical(got$left_out, want$left_out)
    }
  }
  # Through the reader: the table's strata effect against the strata
  # repeated into patients.
  dat <- .ni_strata_data()
  d <- suppressWarnings(suppressMessages(.ni_integrate(dat)))
  # Unequal counts, so that reading the profiles without them would differ.
  d$agd$strata$.count <- as.integer(3 * seq_len(nrow(d$agd$strata)))
  tab <- nominal_independence(d)
  s <- d$agd$strata
  take <- rep(seq_len(nrow(s)), s$.count)
  pseudo <- s[take, d$covariates, drop = FALSE]
  pseudo[[".study"]] <- "row 1 (study AgD_Study)"
  groups <- mlumr:::.data_groups(d)
  kinds <- stats::setNames(tab$kind[!duplicated(tab$covariate)],
                           tab$covariate[!duplicated(tab$covariate)])
  held <- mlumr:::.nominal_association(pseudo, groups, d$covariates,
                                       c(kinds, g = "discrete"),
                                       with_null = FALSE)
  expect_equal(tab$strata_effect, held$effect, tolerance = 1e-12)
})

test_that("strata standing for 10^8 patients cost what their profiles cost", {
  d <- suppressWarnings(suppressMessages(.ni_integrate(.ni_strata_data())))
  small <- d$integration_specs$independence
  d$agd$strata$.count <- rep(8333333L, nrow(d$agd$strata))
  setTimeLimit(elapsed = 10, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  tab <- mlumr:::.data_independence(d)
  setTimeLimit(elapsed = Inf)
  # The same pairs measured as with counts of 20 (`w` against the group has
  # no spread to rank: its deviations from the median are all 1), and the
  # same effects, the profiles' shares being unchanged.
  expect_identical(is.na(tab$strata_effect), is.na(small$strata_effect))
  expect_equal(tab$strata_effect, small$strata_effect, tolerance = 1e-3)
  # Nothing of the size of the population is built: the weighted table of a
  # pair holds one cell per distinct value and level.
  x <- d$agd$strata$x
  g <- d$agd$strata$g2 + 2 * d$agd$strata$g3
  w <- d$agd$strata$.count
  expect_lt(as.numeric(utils::object.size(list(x, g, w))), 1e3)
  e <- mlumr:::.weighted_pair_effect(g, x, w, rep("r", length(x)), "location")
  expect_equal(e$n, sum(as.numeric(w)))
})

# The rank permutations as they were drawn before memory was bounded: every
# block of up to 1000 permutations held as a patients by permutations matrix.
.ni_block_permutations <- function(g, x, src, n_perm, seed) {
  parts <- lapply(sort(unique(src)), function(s) {
    i <- src == s
    xr <- rank(x[i])
    tt <- table(xr)
    n <- sum(i)
    list(g = g[i], x = xr, ties = 1 - sum(tt^3 - tt) / (n^3 - n))
  })
  observed <- sum(vapply(parts, function(p) {
    mlumr:::.independence_kw(p$x, p$g, p$ties)
  }, 0))
  tol <- 1e-9 * max(1, observed)
  block <- function(part, m) {
    n <- length(part$x)
    idx <- vapply(seq_len(m), function(b) sample.int(n), integer(n))
    xs <- matrix(part$x[idx], nrow = n)
    G <- outer(part$g, sort(unique(part$g)), `==`) * 1
    sums <- crossprod(G, xs)
    (12 / (n * (n + 1)) * colSums(sums^2 / colSums(G)) - 3 * (n + 1)) /
      part$ties
  }
  count <- mlumr:::.with_local_seed(seed, {
    hits <- 0L
    done <- 0L
    while (done < n_perm) {
      m <- min(1000L, n_perm - done)
      t_b <- numeric(m)
      for (p in parts) t_b <- t_b + block(p, m)
      hits <- hits + sum(t_b >= observed - tol)
      done <- done + m
    }
    hits
  })
  (1 + count) / (n_perm + 1)
}

test_that("rank permutations give the p value of the block matrices", {
  withr::local_seed(1)
  n <- 400
  g <- c(rep(2, 12), sample(0:1, n - 12, TRUE))
  x <- round(stats::rnorm(n) + 0.2 * (g == 2), 1)
  src <- rep(c("A", "B"), each = 200)
  r <- mlumr:::.independence_pair(g, x, src, "continuous", 7, 2999,
                                  asymptotic = FALSE)
  expect_identical(r$null, "permutation")
  expect_identical(r$p_value, .ni_block_permutations(g, x, src, 2999, 7))
})

test_that("a rare level in a large source takes the conditional reference", {
  withr::local_seed(2026)
  n <- 3000
  levels_of <- list(
    two_others = c(rep(2, 15), rep(0:1, length.out = n - 15)),
    one_other = c(rep(1, 15), rep(0, n - 15)),
    two_rare = c(rep(2, 8), rep(3, 12), rep(0:1, length.out = n - 20))
  )
  for (case in names(levels_of)) {
    g <- levels_of[[case]]
    x <- round(stats::rnorm(n) + 0.5 * (g >= 2), 1)
    cond <- mlumr:::.independence_pair(g, x, rep("S", n), "continuous", 2026,
                                       9999)
    perm <- mlumr:::.independence_pair(g, x, rep("S", n), "continuous", 2026,
                                       9999, asymptotic = FALSE)
    expect_identical(cond$null, "conditional", label = case)
    expect_identical(perm$null, "permutation", label = case)
    se <- sqrt(2 * perm$p_value * (1 - perm$p_value) / 9999)
    expect_lt(abs(cond$p_value - perm$p_value), 4 * se + 0.002, label = case)
  }
  # The reference adds over sources: one large source with a rare level and
  # one without (its part is chi-square).
  src <- rep(c("A", "B"), c(1500, 1500))
  g <- c(rep(2, 15), rep(0:1, length.out = 1485), rep(0:2, length.out = 1500))
  x <- stats::rnorm(n) + 0.15 * (g == 2)
  cond <- mlumr:::.independence_pair(g, x, src, "continuous", 2026, 9999)
  perm <- mlumr:::.independence_pair(g, x, src, "continuous", 2026, 9999,
                                     asymptotic = FALSE)
  expect_identical(cond$null, "conditional")
  se <- sqrt(2 * perm$p_value * (1 - perm$p_value) / 9999)
  expect_lt(abs(cond$p_value - perm$p_value), 4 * se + 0.002)
})

test_that("a source of 10^6 patients with a rare level costs little", {
  n <- 1e6
  withr::local_seed(2026)
  g <- c(rep(2, 15), rep(0:1, length.out = n - 15))
  x <- stats::rnorm(n) + 1.5 * (g == 2)
  invisible(gc(reset = TRUE))
  base <- sum(gc()[, 2])
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  r <- mlumr:::.independence_pair(g, x, rep("S", n), "continuous", 2026, 9999)
  setTimeLimit(elapsed = Inf)
  used <- gc()
  peak <- sum(used[, ncol(used)]) - base
  expect_identical(r$null, "conditional")
  expect_lt(r$p_value, 0.01)
  # The data are 16 Mb; the old blocks of 1000 permutations held 12 Gb. The
  # call takes about 500 Mb, a little more when coverage is recorded.
  expect_lt(peak, 2000)
})

test_that("with one other level the conditional reference is exact", {
  # Twelve patients, a rare level of three: the reference permutes only the
  # rare level's positions, so it estimates the exact permutation p value,
  # here listed over all choose(12, 3) positions.
  g <- c(1, 1, 1, rep(0, 9))
  x <- c(9.5, 11, 3, 1, 2, 4, 5, 6, 7, 8, 10, 12)
  r <- rank(x)
  tt <- table(r)
  ties <- 1 - sum(tt^3 - tt) / (12^3 - 12)
  observed <- mlumr:::.independence_kw(r, g, ties)
  pos <- utils::combn(12, 3)
  all_t <- apply(pos, 2, function(p) {
    gp <- rep(0, 12)
    gp[p] <- 1
    mlumr:::.independence_kw(r, gp, ties)
  })
  exact <- mean(all_t >= observed - 1e-9)
  part <- list(list(g = g, x = r, ties = ties))
  p <- mlumr:::.conditional_rank_p(part, observed, 1e-9, 2026, 99999)
  expect_lt(abs(p - exact), 4 * sqrt(exact * (1 - exact) / 99999) + 1e-4)
})

# The table permutations as they were drawn before memory was bounded: every
# block of up to 1000 tables held at once.
.ni_table_blocks <- function(g, x, src, n_perm, seed) {
  tabs <- lapply(sort(unique(src)), function(s) {
    i <- src == s
    mlumr:::.source_table(list(g = g[i], x = x[i]), "discrete")
  })
  observed <- sum(vapply(sort(unique(src)), function(s) {
    i <- src == s
    mlumr:::.independence_pearson(x[i], g[i])
  }, 0))
  tol <- 1e-9 * max(1, observed)
  count <- mlumr:::.with_local_seed(seed, {
    hits <- 0L
    done <- 0L
    while (done < n_perm) {
      m <- min(1000L, n_perm - done)
      t_b <- numeric(m)
      for (st in tabs) {
        drawn <- stats::r2dtable(m, st$rs, st$cs)
        t_b <- t_b + st$stat(matrix(unlist(drawn, use.names = FALSE),
                                    nrow = m, byrow = TRUE))
      }
      hits <- hits + sum(t_b >= observed - tol)
      done <- done + m
    }
    hits
  })
  (1 + count) / (n_perm + 1)
}

test_that("table permutations in sub-blocks give the p value of whole blocks", {
  # 500 values against 3 levels: 1,500 cells a table, so a block of 1000
  # tables is drawn in sub-blocks of 666.
  withr::local_seed(2026)
  n <- 3000
  g <- rep(0:2, length.out = n)
  x <- sample.int(500, n, TRUE) + 40L * g
  src <- rep(c("A", "B"), each = n / 2)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 7, 1999)
  expect_identical(r$null, "permutation")
  expect_identical(r$p_value, .ni_table_blocks(g, x, src, 1999, 7))
})

test_that("a discrete covariate of many values keeps few tables in memory", {
  # 10,000 distinct values against 3 levels: 30,000 cells a table; the old
  # block of 1000 tables held over 1 Gb. The bound sits halfway, since the
  # peak R reports differs by platform (about 140 Mb on macOS, 350 Mb on
  # Linux) while the old algorithm stays above 1 Gb on both.
  n <- 1e4
  withr::local_seed(2026)
  g <- rep(0:2, length.out = n)
  x <- sample.int(n)
  invisible(gc(reset = TRUE))
  base <- sum(gc()[, 2])
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  r <- mlumr:::.independence_pair(g, x, rep("S", n), "discrete", 2026, 1999)
  setTimeLimit(elapsed = Inf)
  used <- gc()
  peak <- sum(used[, ncol(used)]) - base
  expect_identical(r$null, "permutation")
  expect_lt(peak, 600)
})
