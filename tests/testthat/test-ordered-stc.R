# stc() for ordered categorical outcomes: a cumulative link regression per
# patient-level arm, standardized over each target population at each cut.
# Every expected value is formed here from the definitions, not from the code
# under test.

.ost_cats <- c("none", "mild", "moderate", "severe")

.ost_cdf <- function(link) {
  switch(link, logit = stats::plogis, probit = stats::pnorm,
         cloglog = function(z) 1 - exp(-exp(z)))
}

# Patients whose latent value is a shift plus 0.8 x plus logistic noise,
# cut at 0, 1 and 2 (or at 0 alone for two categories).
.ost_frame <- function(trt, study, n, shift, seed, cats = .ost_cats) {
  set.seed(seed)
  x <- stats::rnorm(n)
  latent <- shift + 0.8 * x + stats::rlogis(n)
  breaks <- c(-Inf, seq(0, length.out = length(cats) - 1L), Inf)
  data.frame(trt = trt, study = study, x = x,
             y = as.character(cut(latent, breaks, labels = cats)))
}

.ost_ipd <- function(df, cats = .ost_cats) {
  set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
          categories = cats)
}

.ost_agd <- function(counts, trt, study, x_mean) {
  counts <- matrix(counts, ncol = 4L)
  df <- data.frame(trt = trt, study = study, c1 = counts[, 1L],
                   c2 = counts[, 2L], c3 = counts[, 3L], c4 = counts[, 4L],
                   x_mean = x_mean, x_sd = 1)
  set_agd(df, "trt", family = "ordered", outcome_r = c("c1", "c2", "c3", "c4"),
          categories = .ost_cats, cov_means = "x_mean", cov_sds = "x_sd",
          study = "study")
}

.ost_points <- function(dat) {
  add_integration(dat, n_int = 64L, verbose = FALSE,
                  x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
}

# Two patient-level arms (A, B) and an aggregate arm C of two rows, the
# first of which merges `mild` into `none`.
.ost_data <- function() {
  .ost_points(combine_data(
    list(.ost_ipd(.ost_frame("A", "S1", 150, 0.5, 2026)),
         .ost_ipd(.ost_frame("B", "S2", 120, 1, 2027))),
    .ost_agd(rbind(c(30, NA, 25, 20), c(25, 20, 15, 10)), "C", "S3",
             c(0.2, 0.4))
  ))
}

# The target's covariate rows and weights from the definitions: an
# aggregate population is the integration points of its rows, each row
# weighted by its patients and its points equally.
.ost_target <- function(dat, study) {
  agd <- dat$agd$data
  rows <- which(agd$.study == study)
  n_int <- dim(dat$integration_points)[2L]
  x <- as.vector(t(matrix(dat$integration_points[rows, , "x"],
                          nrow = length(rows))))
  w <- rep(agd$.n[rows], each = n_int)
  list(x = x, w = w / sum(w))
}

# Exceedances of a fitted model at each cut, standardized: sum w F(eta - c).
.ost_q <- function(theta, target, link) {
  cut <- c(0, cumsum(exp(theta[3:4])))
  cdf <- .ost_cdf(link)
  vapply(1:3, function(k) {
    sum(target$w * cdf(theta[[1L]] + theta[[2L]] * target$x - cut[[k]]))
  }, numeric(1))
}

test_that("each arm's model is the polr fit of its patients", {
  skip_if_not_installed("MASS")
  dat <- .ost_data()
  for (link in c("logit", "probit", "cloglog")) {
    res <- stc(dat, link = link, population = "S3")
    models <- attr(res, "models")
    for (arm in c("S1 (A)", "S2 (B)")) {
      ipd <- dat$ipd$data[dat$ipd$data$.study == substr(arm, 1L, 2L), ]
      fit <- MASS::polr(factor(.outcome, levels = 1:4, ordered = TRUE) ~ x,
                        data = ipd,
                        method = c(logit = "logistic", probit = "probit",
                                   cloglog = "loglog")[[link]],
                        control = list(reltol = 1e-15, maxit = 5000))
      theta <- models[[arm]]$coefficients
      zeta <- unname(fit$zeta)
      expect_lt(abs(theta[[1L]] + zeta[1L]), 1e-5, label = paste(link, arm))
      expect_lt(abs(theta[[2L]] - unname(stats::coef(fit))), 1e-5)
      expect_lt(max(abs(cumsum(exp(theta[3:4])) - (zeta[2:3] - zeta[1L]))),
                1e-5)
      coefficient <- sum(lgamma(2)) * nrow(ipd)
      expect_gte(models[[arm]]$loglik - coefficient,
                 as.numeric(stats::logLik(fit)) - 1e-9)
    }
  }
})

test_that("rows are standardized exceedances with delta-method covariance", {
  dat <- .ost_data()
  for (link in c("logit", "probit", "cloglog")) {
    res <- stc(dat, link = link, population = "S3")
    V <- attr(res, "vcov")
    models <- attr(res, "models")
    theta_a <- models[["S1 (A)"]]$coefficients
    theta_b <- models[["S2 (B)"]]$coefficients
    VA <- models[["S1 (A)"]]$vcov
    VB <- models[["S2 (B)"]]$vcov
    target <- .ost_target(dat, "S3")
    qa <- .ost_q(theta_a, target, link)
    qb <- .ost_q(theta_b, target, link)
    # Every A vs B row as a function of the two coefficient vectors.
    rows <- function(ta, tb) {
      a <- .ost_q(ta, target, link)
      b <- .ost_q(tb, target, link)
      pa <- -diff(c(1, a, 0))
      pb <- -diff(c(1, b, 0))
      c(stats::qlogis(a) - stats::qlogis(b), a - b, log(a) - log(b), pa - pb)
    }
    vars <- c(sprintf("%s[S1 (A) vs S2 (B), S3, at least %s]",
                      rep(c("lor", "rd", "rr"), each = 3L),
                      rep(.ost_cats[-1L], 3L)),
              sprintf("rd_category[S1 (A) vs S2 (B), S3, %s]", .ost_cats))
    expected <- rows(theta_a, theta_b)
    got <- res$estimate[match(vars, res$variable)]
    ratio <- grepl("^rr", vars)
    got[ratio] <- log(got[ratio])
    expect_equal(got, expected, tolerance = 1e-10, info = link)
    # Gradients by central differences in each coefficient.
    jac <- function(theta, side) {
      vapply(seq_along(theta), function(i) {
        h <- 1e-6
        up <- theta
        dn <- theta
        up[i] <- up[i] + h
        dn[i] <- dn[i] - h
        if (side == "a") {
          (rows(up, theta_b) - rows(dn, theta_b)) / (2 * h)
        } else {
          (rows(theta_a, up) - rows(theta_a, dn)) / (2 * h)
        }
      }, numeric(length(expected)))
    }
    ja <- jac(theta_a, "a")
    jb <- jac(theta_b, "b")
    cov_expected <- ja %*% VA %*% t(ja) + jb %*% VB %*% t(jb)
    expect_equal(unname(V[vars, vars]), unname(cov_expected),
                 tolerance = 1e-6, info = link)
  }
})

test_that("an aggregate arm in its own population enters as observed", {
  dat <- .ost_data()
  res <- stc(dat, population = "S3")
  V <- attr(res, "vcov")
  models <- attr(res, "models")
  target <- .ost_target(dat, "S3")
  theta_a <- models[["S1 (A)"]]$coefficients
  qa <- .ost_q(theta_a, target, "logit")
  # The row 30, NA, 25, 20 merges `none` and `mild`, and 25, 20, 15, 10
  # reports every category: C gives the two upper cuts only.
  agd <- dat$agd$data
  m <- as.matrix(agd[agd$.study == "S3", paste0(".cat_", 1:4)])
  n_r <- rowSums(m, na.rm = TRUE)
  m[is.na(m)] <- 0
  q_rows <- t(apply(m, 1L, function(r) rev(cumsum(rev(r)))[-1L])) / n_r
  qc <- unname(colSums(n_r * q_rows) / sum(n_r))
  rd <- res[res$effect == "RD" & res$contrast == "S1 (A) vs S3 (C)", ]
  expect_identical(is.na(rd$estimate), c(TRUE, FALSE, FALSE))
  expect_match(rd$note[1L], "do not report the boundary between categories `none` and `mild`")
  expect_equal(rd$estimate[2:3], qa[2:3] - qc[2:3], tolerance = 1e-10)
  # The covariance of the two rows: A's model part plus C's multinomial
  # rows, `(Q_max - Q_k Q_l) / n` weighted by the rows' shares.
  ga <- vapply(2:3, function(k) {
    vapply(1:4, function(i) {
      h <- 1e-6
      up <- theta_a
      dn <- theta_a
      up[i] <- up[i] + h
      dn[i] <- dn[i] - h
      (.ost_q(up, target, "logit")[k] - .ost_q(dn, target, "logit")[k]) /
        (2 * h)
    }, numeric(1))
  }, numeric(4))
  w <- n_r / sum(n_r)
  cov_c <- Reduce(`+`, lapply(1:2, function(r) {
    q <- q_rows[r, 2:3]
    w[r]^2 * (outer(q, q, pmin) - outer(q, q)) / n_r[r]
  }))
  expected <- t(ga) %*% models[["S1 (A)"]]$vcov %*% ga + cov_c
  expect_equal(unname(V[rd$variable[2:3], rd$variable[2:3]]),
               unname(expected), tolerance = 1e-6)
  expect_identical(unique(rd$adjustment[2:3]), "adjusted")
  # Outside its own population C has no row.
  in_s1 <- stc(dat, population = "S1")
  away <- in_s1[in_s1$contrast == "S1 (A) vs S3 (C)", ]
  expect_true(all(is.na(away$estimate)))
  expect_match(away$note[1L], "is an aggregate arm, observed in its own")
  # Rows of a patient-level target weigh its patients equally.
  theta_b <- models[["S2 (B)"]]$coefficients
  pat <- list(x = dat$ipd$data$x[dat$ipd$data$.study == "S1"])
  pat$w <- rep(1 / length(pat$x), length(pat$x))
  lor <- in_s1$estimate[in_s1$variable ==
                          "lor[S1 (A) vs S2 (B), S1, at least severe]"]
  expect_equal(lor, stats::qlogis(.ost_q(theta_a, pat, "logit")[3]) -
                 stats::qlogis(.ost_q(theta_b, pat, "logit")[3]), tolerance = 1e-10)
})

test_that("two categories give the binary stc() exactly", {
  cats <- c("no", "yes")
  frames <- list(.ost_frame("A", "S1", 150, 0.2, 2026, cats),
                 .ost_frame("B", "S2", 120, 0.6, 2027, cats))
  agd_frame <- data.frame(trt = "C", study = "S3", c1 = c(40, 35),
                          c2 = c(30, 25), x_mean = c(0.2, 0.4), x_sd = 1)
  ord <- .ost_points(combine_data(
    lapply(frames, .ost_ipd, cats = cats),
    set_agd(agd_frame, "trt", family = "ordered", outcome_r = c("c1", "c2"),
            categories = cats, cov_means = "x_mean", cov_sds = "x_sd",
            study = "study")
  ))
  bin <- .ost_points(combine_data(
    lapply(frames, function(f) {
      set_ipd(transform(f, y = as.integer(y == "yes")), "trt", "y", "x",
              study = "study")
    }),
    set_agd(transform(agd_frame, n = c1 + c2), "trt", outcome_n = "n",
            outcome_r = "c2", cov_means = "x_mean", cov_sds = "x_sd",
            study = "study")
  ))
  expect_identical(ord$integration_points, bin$integration_points)
  for (link in c("logit", "probit", "cloglog")) {
    for (pop in c("S3", "S1")) {
      o <- stc(ord, link = link, population = pop)
      b <- stc(bin, link = link, population = pop)
      ob <- o[o$effect %in% c("LOR", "RD", "RR"), ]
      expect_identical(sub(", at least yes\\]$", "]", ob$variable), b$variable)
      for (col in c("estimate", "se", "lower", "upper")) {
        expect_equal(ob[[col]], b[[col]], tolerance = 1e-12,
                     info = paste(link, pop, col))
      }
      expect_equal(unname(attr(o, "vcov")[ob$variable, ob$variable]),
                   unname(attr(b, "vcov")), tolerance = 1e-12)
      expect_equal(stats::coef(attr(o, "models")[[1L]]),
                   stats::coef(attr(b, "models")[[1L]]))
      # The categories: `yes` is the exceedance, `no` its complement.
      yes <- o[o$effect == "RD_CATEGORY" & o$category == "yes", ]
      no <- o[o$effect == "RD_CATEGORY" & o$category == "no", ]
      rd <- b[b$effect == "RD", ]
      expect_equal(yes$estimate, rd$estimate, tolerance = 1e-12)
      expect_equal(no$estimate, -rd$estimate, tolerance = 1e-12)
      expect_equal(no$se, rd$se, tolerance = 1e-12)
      vo <- attr(o, "vcov")
      expect_equal(unname(diag(vo[no$variable,
                                  ob$variable[ob$effect == "RD"]])),
                   -rd$se^2, tolerance = 1e-12)
    }
  }
})

test_that("pooled rows and rows across treatments share one covariance", {
  dat <- .ost_points(combine_data(
    list(.ost_ipd(.ost_frame("A", "S1", 150, 0.5, 2026)),
         .ost_ipd(.ost_frame("B", "S2", 120, 1, 2027)),
         .ost_ipd(.ost_frame("B", "S4", 100, 0.8, 2028))),
    .ost_agd(c(25, 20, 15, 10), "C", "S3", 0.3)
  ))
  each <- stc(dat, population = "S3")
  V <- attr(each, "vcov")
  pooled <- stc(dat, population = "S3", pool = "treatment",
                weights = c(S1 = 1, S2 = 2, S3 = 1, S4 = 3))
  wb <- c(2, 3) / 5
  for (form in c("lor[%s vs %s, S3, at least moderate]",
                 "rd_category[%s vs %s, S3, mild]")) {
    parts <- sprintf(form, "S1 (A)", c("S2 (B)", "S4 (B)"))
    v <- sprintf(form, "A", "B")
    expect_equal(pooled$estimate[pooled$variable == v],
                 sum(wb * each$estimate[match(parts, each$variable)]),
                 tolerance = 1e-12)
    expect_equal(pooled$se[pooled$variable == v],
                 sqrt(drop(wb %*% V[parts, parts] %*% wb)), tolerance = 1e-9)
  }
  # Rows that share arm A covary through its model; rows of disjoint arms
  # do not.
  ab <- "lor[S1 (A) vs S2 (B), S3, at least mild]"
  ac <- "rd[S1 (A) vs S3 (C), S3, at least severe]"
  bc <- "rd[S4 (B) vs S3 (C), S3, at least severe]"
  expect_gt(abs(V[ab, ac]), 1e-6)
  expect_equal(V["lor[S1 (A) vs S2 (B), S3, at least mild]",
                 "lor[S4 (B) vs S3 (C), S3, at least mild]"], 0)
  expect_gt(abs(V[ac, bc]), 0)
  ok <- !is.na(each$se)
  expect_gt(min(eigen(V[ok, ok], symmetric = TRUE,
                      only.values = TRUE)$values), -1e-12)
})

test_that("ordered stc() refuses what it cannot fit, by name", {
  # Nobody of A in the highest category: its last cut point diverges.
  df <- .ost_frame("A", "S1", 150, 0.5, 2026)
  df$y[df$y == "severe"] <- "moderate"
  dat <- .ost_points(combine_data(
    list(.ost_ipd(df), .ost_ipd(.ost_frame("B", "S2", 120, 1, 2027))),
    .ost_agd(c(25, 20, 15, 10), "C", "S3", 0.3)
  ))
  expect_error(stc(dat, population = "S3"),
               "The outcome model of S1 \\(A\\): Categories 4 to 4 are empty")
  good <- .ost_data()
  expect_error(stc(good, link = "log", population = "S3"),
               "`link` must be one of")
  expect_error(stc(good), "Name the target with `population`")
  expect_error(stc(good, population = "S3", at_time = 1),
               "`at_time` applies to survival data")
  no_points <- combine_data(
    list(.ost_ipd(.ost_frame("A", "S1", 150, 0.5, 2026)),
         .ost_ipd(.ost_frame("B", "S2", 120, 1, 2027))),
    .ost_agd(c(25, 20, 15, 10), "C", "S3", 0.3)
  )
  expect_error(stc(no_points, population = "S3"),
               "requires comparator-population integration points")
  out <- utils::capture.output(print(stc(good, population = "S3",
                                         link = "probit")))
  expect_true(any(grepl("own cumulative probit model", out)))
  expect_true(any(grepl("Categories, lowest to highest: none < mild", out)))
  s <- utils::capture.output(summary(stc(good, population = "S3")))
  expect_true(any(grepl("Outcome model of S1 \\(A\\)", s)))
  # Multiply imputed ordered data are pooled as the other tables are.
  df2 <- transform(.ost_frame("A", "S1", 150, 0.5, 2026), x = x + 0.1)
  mi <- combine_data(
    set_ipd(imputations(.ost_frame("A", "S1", 150, 0.5, 2026), df2), "trt",
            "y", "x", family = "ordered", study = "study",
            categories = .ost_cats),
    .ost_agd(c(25, 20, 15, 10), "C", "S3", 0.3)
  )
  mi <- add_integration(mi, n_int = 64L, verbose = FALSE,
                        x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
  expect_identical(attr(stc(mi, population = "S3"), "mi")$m, 2L)
})
