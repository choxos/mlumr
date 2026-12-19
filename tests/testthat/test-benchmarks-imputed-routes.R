# Every route by which naive() or stc() gives an estimate without a standard
# error, or no estimate, and how the pool over imputations reads it. A row is
# in one of three states in each imputation: an estimate with its variance,
# an estimate without a variance, or no estimate. The pooled estimate is the
# mean when every imputation has an estimate; its variance, interval,
# degrees of freedom and fraction of missing information need every
# imputation's variance; a row missing in some imputations is NA with that
# imputation's note, and one missing in all keeps its own note.

# Imputed data as combine_data() builds them: the first covariate moves by
# `shifts`; `edit(d, k)` may change imputation k further.
.ir_mi <- function(dat, shifts, edit = NULL) {
  cov <- dat$covariates[[1L]]
  dats <- lapply(seq_along(shifts), function(k) {
    d <- dat
    d$ipd$data[[cov]] <- d$ipd$data[[cov]] + shifts[[k]]
    if (!is.null(edit)) d <- edit(d, k)
    d
  })
  structure(list(imputations = dats, m = length(dats), family = dat$family,
                 covariates = dat$covariates,
                 index_treatment = dat$index_treatment,
                 comparator_treatment = dat$comparator_treatment,
                 has_integration = FALSE),
            class = "mlumr_mi_data")
}

.ir_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The pool from the definitions, row by row, on the scale of `vcov`.
.ir_scale <- function(r) {
  e <- r$estimate
  ratio <- tolower(r$effect) %in% c("rr", "hr", "rmstr", "chr", "tr")
  e[ratio] <- log(e[ratio])
  e
}

test_that("survival stc() without a bootstrap pools estimates only", {
  # The reproduction of the reported failure: every row has an estimate and
  # no variance in every imputation.
  mi <- .ir_mi(.sim_survival_several("three"), c(0, 0.15, -0.1))
  pooled <- .ir_quiet(stc(mi, population = "S2", n_boot = 0L))
  each <- lapply(mi$imputations, function(d) {
    .ir_quiet(stc(d, population = "S2", n_boot = 0L))
  })
  q <- t(vapply(each, .ir_scale, numeric(nrow(pooled))))
  has <- colSums(is.na(q)) == 0
  expect_true(any(has))
  expect_equal(attr(pooled, "estimate_vcov_scale")[has], colMeans(q)[has],
               tolerance = 1e-12)
  expect_true(all(is.na(pooled$se)))
  expect_true(all(is.na(pooled$lower) & is.na(pooled$upper)))
  expect_true(all(is.na(attr(pooled, "vcov"))))
  mi_tab <- attr(pooled, "mi")$pooled
  expect_true(all(is.na(mi_tab$total) & is.na(mi_tab$df) & is.na(mi_tab$fmi)))
  # The between-imputation variance is kept, labeled as such, not as an SE.
  expect_equal(mi_tab$between[has], apply(q[, has], 2L, stats::var),
               tolerance = 1e-12)
  out <- utils::capture.output(print(pooled))
  expect_true(any(grepl("is not a standard error", out)))
  # Rows no imputation gives keep their own note.
  away <- !has
  expect_identical(pooled$note[away], each[[1L]]$note[away])
  # Two treatments: the scalar pool already keeps the estimate.
  two <- .ir_mi(.sim_survival_several("two"), c(0, 0.15, -0.1))
  p2 <- .ir_quiet(stc(two, n_boot = 0L))
  e2 <- vapply(two$imputations, function(d) {
    .ir_quiet(stc(d, n_boot = 0L))$estimate
  }, numeric(1))
  expect_equal(p2$estimate, mean(e2), tolerance = 1e-12)
  expect_true(is.na(p2$se) && is.na(p2$ci_lower))
})

test_that("an unknown dispersion leaves its rows without SE, the rest pooled", {
  fr <- .sim_exponential()
  three <- function() {
    ipd <- lapply(c("A", "B"), function(trt) {
      d <- fr$ipd
      d$trt <- trt
      d$study <- paste0("S", trt)
      if (trt == "B") d$x1 <- d$x1 + 0.2
      set_ipd(d, "trt", "count", "x1", family = "poisson", study = "study",
              exposure = "pyears")
    })
    a <- fr$agd
    a$trt <- "C"
    a$study <- "SC"
    agd <- set_agd(a, "trt", family = "negbinomial", outcome_r = "r_count",
                   outcome_n = "n", outcome_E = "pyears",
                   cov_means = "x1_mean", cov_sds = "x1_sd", study = "study")
    add_integration(combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
                    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
  }
  mi <- .ir_mi(three(), c(0, 0.2, -0.1))
  calls <- list(naive = function(d) naive(d),
                stc = function(d) stc(d, population = "SC"))
  for (nm in names(calls)) {
    pooled <- .ir_quiet(calls[[nm]](mi))
    each <- lapply(mi$imputations, function(d) .ir_quiet(calls[[nm]](d)))
    q <- t(vapply(each, .ir_scale, numeric(nrow(pooled))))
    se1 <- vapply(each, function(r) r$se, numeric(nrow(pooled)))
    has <- colSums(is.na(q)) == 0
    no_var <- has & rowSums(is.na(se1)) > 0
    expect_true(any(no_var) && any(has & !no_var), info = nm)
    expect_equal(attr(pooled, "estimate_vcov_scale")[has], colMeans(q)[has],
                 tolerance = 1e-12)
    expect_true(all(is.na(pooled$se[no_var])))
    V <- attr(pooled, "vcov")
    expect_true(all(is.na(V[no_var, ])) && all(is.na(V[, no_var])))
    ok <- has & !no_var
    expect_false(anyNA(V[ok, ok]))
    expect_gt(min(eigen(V[ok, ok], symmetric = TRUE,
                        only.values = TRUE)$values), -1e-12)
  }
})

test_that("a row with a variance missing in one imputation only", {
  tab <- function(q, v) {
    out <- data.frame(variable = paste0("row", 1:3), effect = "LOR",
                      estimate = q, se = sqrt(diag(v)), lower = NA_real_,
                      upper = NA_real_, adjustment = "unadjusted",
                      note = "a note", stringsAsFactors = FALSE)
    dimnames(v) <- list(out$variable, out$variable)
    .mlumr_result(out, "mlumr_naive_network", vcov = v,
                  estimate_vcov_scale = q)
  }
  v <- matrix(c(0.10, 0.02, 0.01, 0.02, 0.08, 0.01, 0.01, 0.01, 0.09), 3)
  v2 <- v
  v2[2L, ] <- v2[, 2L] <- NA
  tabs <- list(tab(c(0.1, 0.2, 0.3), v), tab(c(0.2, 0.1, 0.5), v2),
               tab(c(0.3, 0.3, 0.4), v))
  pooled <- .rubin_pool_table(tabs, 0.95)
  expect_equal(pooled$estimate, c(0.2, 0.2, 0.4), tolerance = 1e-12)
  expect_true(is.na(pooled$se[[2L]]))
  expect_false(anyNA(pooled$se[c(1L, 3L)]))
  expect_identical(pooled$adjustment[[2L]], "unadjusted")
  expect_identical(pooled$note[[2L]], "a note")
  V <- attr(pooled, "vcov")
  expect_true(all(is.na(V[2L, ])) && all(is.na(V[, 2L])))
  b <- stats::cov(rbind(c(0.1, 0.3), c(0.2, 0.5), c(0.3, 0.4)))
  expect_equal(unname(V[c(1L, 3L), c(1L, 3L)]),
               unname(v[c(1L, 3L), c(1L, 3L)] + (4 / 3) * b),
               tolerance = 1e-12)
  pt <- attr(pooled, "mi")$pooled
  expect_true(is.na(pt$df[[2L]]) && is.na(pt$fmi[[2L]]) &&
                is.na(pt$lambda[[2L]]))
  expect_equal(pt$between[[2L]], stats::var(c(0.2, 0.1, 0.3)),
               tolerance = 1e-12)
  # Only the variance missing, the covariances given: the row still has no
  # covariance in the pool, since its variance is unknown.
  v3 <- v
  v3[2L, 2L] <- NA
  tabs[[2L]] <- tab(c(0.2, 0.1, 0.5), v3)
  V3 <- attr(.rubin_pool_table(tabs, 0.95), "vcov")
  expect_true(all(is.na(V3[2L, ])) && all(is.na(V3[, 2L])))
  expect_false(anyNA(V3[c(1L, 3L), c(1L, 3L)]))
})

test_that("ordered rows: a shift missing in one imputation, a cut in all", {
  cats <- c("none", "mild", "moderate", "severe")
  frame <- function(trt, study, n, seed) {
    set.seed(seed)
    x <- stats::rnorm(n)
    df <- data.frame(trt = trt, study = study, x = x,
                     y = sample(cats, n, replace = TRUE))
    set_ipd(df, "trt", "y", "x", family = "ordered", study = "study",
            categories = cats)
  }
  agd <- set_agd(data.frame(trt = "C", study = "S3", c1 = 30, c2 = NA,
                            c3 = 25, c4 = 20, x_mean = 0.2, x_sd = 1),
                 "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- combine_data(list(frame("A", "S1", 80, 2026),
                           frame("B", "S2", 70, 2027)), agd)
  # In imputation 2 every patient of A is in the highest category: the shift
  # has no finite maximum there, while the crude rows have estimates.
  mi <- .ir_mi(dat, c(0, 0.1, 0.2), edit = function(d, k) {
    if (k == 2L) {
      d$ipd$data$.outcome[d$ipd$data$.study == "S1"] <- 4L
    }
    d
  })
  pooled <- .ir_quiet(naive(mi))
  shift <- pooled$effect == "LINK_EFFECT" & grepl("S1 \\(A\\)", pooled$contrast)
  expect_true(all(is.na(pooled$estimate[shift])))
  expect_true(all(pooled$adjustment[shift] == "not available"))
  expect_match(pooled$note[shift][[1L]],
               "^not available in imputation 2: not available: the")
  # The crude rows of A are pooled with their variances.
  crude <- pooled$effect == "RD" & grepl("S1 \\(A\\)", pooled$contrast) &
    !is.na(pooled$estimate)
  expect_true(any(crude))
  expect_false(anyNA(pooled$se[crude]))
  # A cut C's row does not report is missing in every imputation and keeps
  # its own note.
  cut <- pooled$effect == "LOR" & pooled$cut %in% "at least mild" &
    grepl("S3 \\(C\\)", pooled$contrast)
  expect_true(all(is.na(pooled$estimate[cut])))
  expect_match(pooled$note[cut][[1L]],
               "^not available: the rows of S3 \\(C\\) do not report")
})
