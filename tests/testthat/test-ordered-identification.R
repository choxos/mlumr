# The identification of ordered categorical data: which slopes the reported
# boundaries establish, in check_identification() and in the check mlumr()
# runs, judged against the rank of the expected Fisher information
# (helper-ordered-identification.R).

.oid_cats <- c("k1", "k2", "k3", "k4")

# Patients of A (S1) and B (S2), and aggregate rows given as a matrix of
# counts (NA merges a category into the group below) with their treatment,
# study and covariate mean. `cov` is "normal", "logis", "unif" or "gamma"
# (SD `x_sd`), or "binary".
.oid_data <- function(trt, study, x_mean, counts, cov = "normal",
                      n_cat = 4L, n_int = 32L, seed = 2026, scale = 1,
                      x_sd = 1, ipd_x = NULL, construction = "ranked") {
  cats <- .oid_cats[seq_len(n_cat)]
  set.seed(seed)
  n <- 40L
  x <- switch(cov, normal = stats::rnorm(2L * n),
              binary = stats::rbinom(2L * n, 1L, 0.4),
              gamma = stats::rgamma(2L * n, 4, 4),
              logis = stats::rlogis(2L * n),
              unif = stats::runif(2L * n, -1, 1))
  if (!is.null(ipd_x)) x <- ipd_x
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n), x = x * scale,
                    y = cats[c(seq_len(n_cat), sample(n_cat, 2L * n - n_cat,
                                                      TRUE))])
  agd <- data.frame(trt = trt, study = study, x_mean = x_mean * scale,
                    x_sd = x_sd * scale)
  counts <- matrix(counts, length(trt))
  agd[paste0("c", seq_len(n_cat))] <- as.data.frame(counts)
  ipd_set <- set_ipd(ipd, "trt", "y", "x", family = "ordered",
                     study = "study", categories = cats)
  agd_set <- if (cov != "binary") {
    set_agd(agd, "trt", family = "ordered",
            outcome_r = paste0("c", seq_len(n_cat)), categories = cats,
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  } else {
    set_agd(agd, "trt", family = "ordered",
            outcome_r = paste0("c", seq_len(n_cat)), categories = cats,
            cov_means = "x_mean", cov_sds = NA, cov_types = "binary",
            study = "study")
  }
  ds <- switch(cov,
    normal = list(x = distr(stats::qnorm, mean = x_mean, sd = x_sd)),
    binary = list(x = distr(qbern, prob = x_mean)),
    gamma = list(x = distr(stats::qgamma, shape = (x_mean / x_sd)^2,
                           rate = x_mean / x_sd^2)),
    logis = list(x = distr(stats::qlogis, location = x_mean,
                           scale = x_sd * sqrt(3) / pi)),
    unif = list(x = distr(stats::qunif, min = x_mean - sqrt(3) * x_sd,
                          max = x_mean + sqrt(3) * x_sd))
  )
  suppressWarnings(suppressMessages(do.call(add_integration, c(
    list(combine_data(ipd_set, agd_set), n_int = n_int, verbose = FALSE,
         construction = construction), ds
  ))))
}

.oid_table <- function(dat, intercepts = "study", cutpoints = "shared",
                       link = "logit", model = "relaxed") {
  lay <- .layout_skeleton(dat, model = model, intercepts = intercepts,
                          cutpoints = cutpoints)
  list(table = .identification_table(dat, lay, link), layout = lay)
}

# The verdict of treatment C's slope, and the oracle's.
.oid_c <- function(dat, ..., link = "logit") {
  got <- .oid_table(dat, ..., link = link)
  p <- got$table$parameter[got$table$label %in% "C"]
  set.seed(2026)
  oracle <- .oi_oracle(dat, got$layout, link)$verdict[[p]]
  list(identified = got$table$identified[[p]],
       reason = got$table$reason[[p]], oracle = oracle)
}

test_that("a dichotomized row alone in its intercept is one mean constraint", {
  dat <- .oid_data("C", "S3", 0.3, c(20, NA, 15, NA))
  v <- .oid_c(dat)
  expect_false(v$identified)
  expect_match(v$reason, "report one boundary on one covariate distribution")
  expect_identical(v$oracle, "FALSE")
})

test_that("two dichotomies at different cuts of one distribution are two constraints", {
  # One study, two rows on one distribution, cut at boundaries 1 and 3.
  counts <- rbind(c(20, 15, NA, NA), c(18, NA, NA, 12))
  for (cov in c("binary", "normal")) {
    dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), counts,
                     cov = cov)
    v <- .oid_c(dat)
    expect_identical(v$oracle, "shape", label = cov)
    if (cov == "binary") {
      # A binary covariate of mean 0.3 is not symmetric: not established.
      expect_true(is.na(v$identified))
      expect_match(v$reason, "shape of their category counts")
    } else {
      # Normal: the slope and its mirror image fit alike, refused.
      expect_false(v$identified)
      expect_match(v$reason, "mirror image")
    }
  }
  # The same rows at one cut give one constraint, absorbed.
  one <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.3),
                   rbind(c(20, 15, NA, NA), c(18, 13, NA, NA)), cov = "binary")
  v <- .oid_c(one)
  expect_false(v$identified)
  expect_identical(v$oracle, "FALSE")
})

test_that("dichotomies at one cut with different covariate means identify a slope", {
  counts <- rbind(c(20, NA, 15, NA), c(18, NA, 12, NA))
  dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(-0.4, 0.5), counts)
  v <- .oid_c(dat)
  expect_true(v$identified)
  expect_identical(v$oracle, "TRUE")
  # Under study intercepts of their own the means are absorbed.
  apart <- .oid_data(c("C", "C"), c("S3", "S4"), c(-0.4, 0.5), counts)
  expect_false(.oid_c(apart)$identified)
  expect_identical(.oid_c(apart, intercepts = "treatment")$identified, TRUE)
})

test_that("a complete row informs its slope through category shape only", {
  complete <- c(12, 15, 9, 14)
  asym <- .oid_data("C", "S3", 0.3, complete, cov = "binary")
  v <- .oid_c(asym)
  expect_true(is.na(v$identified))
  expect_identical(v$oracle, "shape")
  # A merged middle category keeps two boundaries.
  merged <- .oid_data("C", "S3", 0.3, c(12, NA, 9, 14), cov = "binary")
  expect_true(is.na(.oid_c(merged)$identified))
  expect_identical(.oid_c(merged)$oracle, "shape")
  for (link in c("probit", "cloglog")) {
    expect_identical(.oid_c(asym, link = link)$oracle, "shape", label = link)
    expect_true(is.na(.oid_c(asym, link = link)$identified), label = link)
  }
  # A skewed continuous covariate: not established, no mirror.
  skewed <- .oid_data("C", "S3", 1.4, complete, cov = "gamma")
  v <- .oid_c(skewed)
  expect_true(is.na(v$identified))
  expect_false(grepl("mirror", v$reason))
  expect_identical(v$oracle, "shape")
})

test_that("a symmetric covariate gives an exact mirror, refused unless asked for", {
  complete <- c(12, 15, 9, 14)
  for (spec in list(list(cov = "normal", mean = 0.3),
                    list(cov = "binary", mean = 0.5))) {
    dat <- .oid_data("C", "S3", spec$mean, complete, cov = spec$cov)
    v <- .oid_c(dat)
    expect_false(v$identified, label = spec$cov)
    expect_match(v$reason, "mirror image", label = spec$cov)
    # Locally the information is of full rank: only the mirror is exact.
    expect_identical(v$oracle, "shape", label = spec$cov)
    # The option changes the decision to fit, never the finding.
    v <- withr::with_options(list(mlumr.mirror_slopes = "fit"), .oid_c(dat))
    expect_false(v$identified, label = spec$cov)
    expect_match(v$reason, "mirror image", label = spec$cov)
  }
  # A grid symmetric to the last bit: the mirror leaves every reported
  # probability equal and moves a category probability in a population of
  # another mean.
  x <- c(-1.5, -0.5, 0.5, 1.5) + 0.3
  gap <- c(0.8, 1.1)
  probs <- function(mu, b, xx) {
    vapply(1:4, function(j) {
      mean(exp(.ordered_group_log_prob(mu + b * xx, j - 1L, j, gap,
                                       "logit")))
    }, numeric(1))
  }
  b <- 0.7
  mu <- 0.4
  mirror_mu <- mu + 2 * 0.3 * b
  expect_equal(probs(mirror_mu, -b, x), probs(mu, b, x), tolerance = 1e-14)
  target <- c(-1, 0, 1)
  expect_gt(max(abs(probs(mirror_mu, -b, target) - probs(mu, b, target))),
            0.05)
})

test_that("the mirror certificate needs every condition it states", {
  complete <- c(12, 15, 9, 14)
  # Two rows of one intercept with different means: identified by the means.
  two <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, -0.2),
                   rbind(complete, complete))
  expect_true(.oid_c(two)$identified)
  # Two studies of C under treatment intercepts with other means: identified.
  expect_true(.oid_c(.oid_data(c("C", "C"), c("S3", "S4"), c(0.3, -0.2),
                               rbind(complete, complete)),
                     intercepts = "treatment")$identified)
  # A slope shared with a group that has patients: no mirror.
  dat <- .oid_data("C", "S3", 0.3, complete)
  shared <- .oid_table(dat, model = "spfa")$table
  expect_true(all(shared$identified))
  # Classes: C shares A's slope; no mirror, A's patients identify it.
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          slope_class = c(A = "a", B = "b", C = "a"),
                          cutpoints = "shared")
  expect_true(all(.identification_table(dat, lay, "logit")$identified))
  # Before integration points the declared distribution is not known.
  bare <- dat
  bare$integration_points <- NULL
  bare$integration_specs <- NULL
  bare$integration_counts <- NULL
  v <- .identification_table(bare, .layout_skeleton(
    bare, model = "relaxed", intercepts = "study", cutpoints = "shared"
  ), "logit")
  expect_true(is.na(v$identified[v$label %in% "C"]))
})

# Two normal covariates: x and z.
.oid_data2 <- function(trt, study, x_mean, z_mean, x_sd, counts,
                       z_binary = FALSE, n_int = 32L) {
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n),
                    z = if (z_binary) stats::rbinom(2L * n, 1L, 0.4) else
                      stats::rnorm(2L * n),
                    y = .oid_cats[c(1:4, sample(4L, 2L * n - 4L, TRUE))])
  agd <- data.frame(trt = trt, study = study, x_mean = x_mean,
                    x_sd = x_sd, z_mean = z_mean, z_sd = 1)
  agd[paste0("c", 1:4)] <- as.data.frame(matrix(counts, length(trt)))
  z_distr <- if (z_binary) distr(qbern, prob = z_mean) else
    distr(stats::qnorm, mean = z_mean, sd = z_sd)
  suppressWarnings(suppressMessages(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", c("x", "z"), family = "ordered",
              study = "study", categories = .oid_cats),
      set_agd(agd, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
              categories = .oid_cats, cov_means = c("x_mean", "z_mean"),
              cov_sds = c("x_sd", if (z_binary) NA else "z_sd"),
              cov_types = if (z_binary) c("continuous", "binary"),
              study = "study")
    ),
    n_int = n_int, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd), z = z_distr
  )))
}

test_that("the mirror needs one mean per intercept and slopes of the group alone", {
  complete <- c(12, 15, 9, 14)
  # Two rows of C's intercept whose means differ in z only: the means
  # separate the z slope, not the x slope, and the mirror would move the
  # two rows' intercepts apart: not established, no mirror.
  dat <- .oid_data2(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), c(-0.4, 0.5),
                    c(1, 1), rbind(complete, complete))
  tab <- .oid_table(dat)$table
  c_rows <- tab[tab$label %in% "C", ]
  # The means separate z's slope at zero slopes only; x's slope is not
  # identified on the same rows, so no subset certifies z's away from zero.
  expect_true(is.na(c_rows$identified[c_rows$covariate == "z"]))
  expect_match(c_rows$reason[c_rows$covariate == "z"],
               "no subset of the rows certifies", fixed = TRUE)
  expect_true(is.na(c_rows$identified[c_rows$covariate == "x"]))
  expect_false(grepl("mirror", c_rows$reason[c_rows$covariate == "x"]))
  # One row of C, x relaxed and z shared: z varies within the row with a
  # slope the patients' groups share, so no mirror.
  one <- .oid_data2("C", "S3", 0.3, -0.2, 1, complete)
  lay <- .layout_skeleton(one, model = "relaxed", intercepts = "study",
                          relax = "x", cutpoints = "shared")
  tab <- .identification_table(one, lay, "logit")
  x_c <- tab[tab$label %in% "C" & tab$covariate == "x", ]
  expect_true(is.na(x_c$identified))
  expect_match(x_c$reason, "shape of their category counts")
  # Both relaxed: the mirror flips both slopes of C.
  both <- .oid_table(one)$table
  expect_true(all(both$identified[both$label %in% "C"] %in% FALSE))
  # Patients of C whose x varies and z does not: they identify C's x slope
  # and leave its z slope to the row, but the mirror would flip the x slope
  # their outcomes read, so no mirror.
  with_patients <- function(counts) {
    set.seed(2026)
    ipd <- one$ipd$data
    frame <- data.frame(trt = c(as.character(ipd$.trt), rep("C", 30L)),
                        study = c(as.character(ipd$.study), rep("S5", 30L)),
                        x = c(ipd$x, stats::rnorm(30L)),
                        z = c(ipd$z, rep(0, 30L)),
                        y = .oid_cats[c(ipd$.outcome, sample(4L, 30L, TRUE))])
    agd_frame <- data.frame(trt = "C", study = "S3", x_mean = 0.3, x_sd = 1,
                            z_mean = -0.2, z_sd = 1)
    agd_frame[paste0("c", 1:4)] <- as.list(counts)
    suppressWarnings(suppressMessages(add_integration(
      combine_data(
        set_ipd(frame, "trt", "y", c("x", "z"), family = "ordered",
                study = "study", categories = .oid_cats),
        set_agd(agd_frame, "trt", family = "ordered",
                outcome_r = paste0("c", 1:4), categories = .oid_cats,
                cov_means = c("x_mean", "z_mean"),
                cov_sds = c("x_sd", "z_sd"), study = "study")
      ),
      n_int = 32L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
      z = distr(stats::qnorm, mean = z_mean, sd = z_sd)
    )))
  }
  with_ipd <- with_patients(complete)
  tab <- .oid_table(with_ipd)$table
  c_rows <- tab[tab$label %in% "C", ]
  expect_true(c_rows$identified[c_rows$covariate == "x"])
  expect_true(is.na(c_rows$identified[c_rows$covariate == "z"]))
  # A trichotomized row: two numbers, but the group has patients, so the
  # count statement does not apply.
  tri <- .oid_table(with_patients(c(12, 15, NA, 14)))$table
  z_c <- tri[tri$label %in% "C" & tri$covariate == "z", ]
  expect_true(is.na(z_c$identified))
  expect_false(grepl("unknowns", z_c$reason))
})

test_that("rows of one intercept on different distributions at one cut are row distributions", {
  # Same mean, other SD: one constraint per row at one boundary. The
  # means cannot separate the slope; the distributions may.
  counts <- rbind(c(20, NA, 15, NA), c(18, NA, 12, NA))
  dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), counts)
  dat2 <- .oid_data2(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), c(0, 0),
                     c(0.6, 1.4), counts)
  lay <- .layout_skeleton(dat2, model = "relaxed", intercepts = "study",
                          relax = "x", cutpoints = "shared")
  tab <- .identification_table(dat2, lay, "logit")
  x_c <- tab[tab$label %in% "C" & tab$covariate == "x", ]
  expect_true(is.na(x_c$identified))
  expect_match(x_c$reason, "differing integration points")
  expect_false(grepl("category counts", x_c$reason))
  expect_false(.oid_c(dat)$identified)
  # One normal covariate, one mean, other SDs: no category shape, so no
  # mirror refusal, as for a binary outcome.
  spread <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), counts,
                      x_sd = c(0.6, 1.4))
  v <- .oid_c(spread)
  expect_true(is.na(v$identified))
  expect_match(v$reason, "differing integration points")
})

test_that("a mirror that moves no population is not refused", {
  # Every population has the mean 0.25 of C's row: the mirror changes no
  # transported answer, and the slope is not established.
  ipd_x <- 0.25 + rep(c(-1, 1, -0.5, 0.5), 20L)
  dat <- .oid_data(c("C", "D"), c("S3", "S4"), c(0.25, 0.25),
                   rbind(c(12, 15, 9, 14), c(20, NA, 15, NA)), ipd_x = ipd_x)
  v <- .oid_c(dat)
  expect_true(is.na(v$identified))
  expect_false(grepl("mirror", v$reason))
  # Another mean in one population, and the mirror is refused.
  moved <- .oid_data(c("C", "D"), c("S3", "S4"), c(0.25, 0.5),
                     rbind(c(12, 15, 9, 14), c(20, NA, 15, NA)),
                     ipd_x = ipd_x)
  expect_false(.oid_c(moved)$identified)
})

test_that("an intercept with patients does not absorb its rows' constraints", {
  # A's patients all have x = 0; A's dichotomized row has mean 0.5. Under
  # treatment intercepts the row and the patients separate A's slope.
  dat <- .oid_data(c("A", "C"), c("S3", "S4"), c(0.5, 0.2),
                   rbind(c(20, NA, 15, NA), c(12, 15, 9, 14)))
  dat$ipd$data$x[dat$ipd$data$.trt == "A"] <- 0
  got <- .oid_table(dat, intercepts = "treatment")
  a <- got$table$parameter[got$table$label %in% "A"]
  expect_true(got$table$identified[[a]])
  set.seed(2026)
  expect_identical(.oi_oracle(dat, got$layout, "logit")$verdict[[a]], "TRUE")
})

test_that("cut points of a treatment without patients absorb what only they read", {
  complete <- c(12, 15, 9, 14)
  # One complete row of C with C's own cut points: saturated.
  dat <- .oid_data("C", "S3", 0.3, complete, cov = "binary")
  v <- .oid_c(dat, cutpoints = "treatment")
  expect_false(v$identified)
  expect_identical(v$oracle, "FALSE")
  expect_match(v$reason, "cut points only they inform")
  # Two rows of C under one intercept: boundaries 1 and 2 in one, 3 in the
  # other at another mean. The centered means would separate the slope;
  # C's cut point at boundary 3 absorbs the second row.
  counts <- rbind(c(12, 15, 9, NA), c(10, NA, NA, 14))
  dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, 0.7), counts,
                   cov = "binary")
  v <- .oid_c(dat, cutpoints = "treatment")
  expect_false(v$identified)
  expect_identical(v$oracle, "FALSE")
  expect_match(v$reason, "cut points only they inform")
  # Under shared cut points the patients pin that cut point.
  v <- .oid_c(dat, cutpoints = "shared")
  expect_true(v$identified)
  expect_identical(v$oracle, "TRUE")
  # Two rows of C, each on one covariate value (0 and 1): the first reports
  # boundaries 1 and 3, the second boundary 3 alone. The first ties C's cut
  # point at boundary 3 to 0, so the second is a constraint at another
  # covariate value, also at the points.
  fixed <- .oid_data(c("C", "C"), c("S3", "S3"), c(1, 0),
                     rbind(c(12, 15, NA, 14), c(30, NA, NA, 14)),
                     cov = "binary")
  v <- .oid_c(fixed, intercepts = "treatment", cutpoints = "treatment")
  expect_true(v$identified)
  expect_identical(v$oracle, "TRUE")
  # Two rows of one mean and other SDs at boundary 1, and a row of another
  # mean at boundary 3 alone: the row means differ, but C's cut point at
  # boundary 3 absorbs the third row, so the means do not separate the
  # slope; the two distributions may.
  three <- .oid_data(c("C", "C", "C"), c("S3", "S3", "S3"), c(0.3, 0.3, -0.4),
                     rbind(c(12, 15, NA, NA), c(14, 13, NA, NA),
                           c(30, NA, NA, 14)), x_sd = c(0.6, 1.4, 1))
  v <- .oid_c(three, intercepts = "treatment", cutpoints = "treatment")
  expect_true(is.na(v$identified))
  expect_match(v$reason, "differing integration points")
  expect_identical(.oid_c(three, intercepts = "treatment")$identified, TRUE)
})

test_that("the verdicts agree with the expected Fisher information", {
  set.seed(2026)
  seen <- character(0)
  for (i in seq_len(14L)) {
    n_cat <- sample(3:5, 1L)
    n_trt <- sample(2:4, 1L)
    n_cov <- sample(1:2, 1L)
    binary <- n_cov == 2L && stats::runif(1L) < 0.5
    link <- sample(c("logit", "probit", "cloglog"), 1L)
    cp <- sample(c("shared", "treatment"), 1L)
    ic <- sample(c("study", "treatment"), 1L)
    dat <- .oi_make_data(n_cat, n_trt, sample(1:3, n_trt, TRUE), n_cov,
                         binary)
    lay <- .layout_skeleton(dat, model = "relaxed", intercepts = ic,
                            cutpoints = cp)
    if (!is.null(.ordered_layout_graph(dat, lay, cp)$message)) next
    tab <- .identification_table(dat, lay, link)
    or <- .oi_oracle(dat, lay, link)
    mirror <- grepl("mirror image", tab$reason)
    rule <- ifelse(is.na(tab$identified), "NA", as.character(tab$identified))
    lab <- sprintf("layout %d", i)
    # Identified: full rank at zero slopes and at generic values.
    expect_true(all(or$verdict[rule == "TRUE"] == "TRUE"), label = lab)
    # Aliased: deficient at generic values.
    expect_true(all(or$verdict[rule == "FALSE" & !mirror] == "FALSE"),
                label = lab)
    # Not established, or a mirror: deficient at zero slopes.
    expect_true(all(or$verdict[rule == "NA" | mirror] %in%
                      c("shape", "FALSE")), label = lab)
    # The rank decisions have a wide margin.
    expect_lt(max(or$margins[, "dropped"]), 1e-12, label = lab)
    expect_gt(min(or$margins[, "kept"]), 1e-6, label = lab)
    seen <- c(seen, rule)
  }
  expect_true(all(c("TRUE", "NA") %in% seen))
})

test_that("with two categories the verdicts are the binary family's", {
  set.seed(2026)
  for (i in seq_len(6L)) {
    # Three or more treatments, so that the binary data have the second
    # shape too.
    n_trt <- sample(3:4, 1L)
    dat <- .oi_make_data(2L, n_trt, sample(1:3, n_trt, TRUE),
                         sample(1:2, 1L), FALSE)
    twin <- .oi_rebuild(dat, binary = TRUE)
    expect_identical(unname(twin$integration_points),
                     unname(dat$integration_points))
    for (ic in c("study", "treatment")) {
      ord <- .identification_table(dat, .layout_skeleton(
        dat, model = "relaxed", intercepts = ic, cutpoints = "shared"
      ), "logit")
      bin <- .identification_table(twin, .layout_skeleton(
        twin, model = "relaxed", intercepts = ic
      ), "logit")
      expect_identical(ord$identified, bin$identified,
                       label = paste(i, ic))
      expect_identical(ord$reason, bin$reason, label = paste(i, ic))
    }
  }
})

test_that("the verdicts do not depend on scale, order, labels or reference", {
  counts <- rbind(c(12, 15, 9, 14), c(20, NA, 15, NA), c(9, 11, NA, 7))
  args <- list(c("C", "C", "D"), c("S3", "S3", "S4"), c(0.3, -0.2, 0.1),
               counts)
  verdicts <- function(dat, ...) {
    tab <- .oid_table(dat, ...)$table
    stats::setNames(tab$identified, tab$label)
  }
  base <- do.call(.oid_data, args)
  for (ic in c("study", "treatment")) {
    for (cp in c("shared", "treatment")) {
      ref <- verdicts(base, intercepts = ic, cutpoints = cp)
      # A covariate in other units.
      scaled <- do.call(.oid_data, c(args, list(scale = 1000)))
      expect_identical(verdicts(scaled, intercepts = ic, cutpoints = cp),
                       ref)
      # Rows given in another order.
      perm <- c(3L, 1L, 2L)
      moved <- .oid_data(args[[1L]][perm], args[[2L]][perm],
                         args[[3L]][perm], counts[perm, ])
      expect_identical(verdicts(moved, intercepts = ic,
                                cutpoints = cp)[names(ref)], ref)
    }
  }
  # Category labels relabeled in the same order give the same verdicts.
  relabeled <- base
  relabeled$categories <- c("none", "mild", "moderate", "severe")
  expect_identical(verdicts(relabeled), verdicts(base))
  # Sources combined in another order, and another reference treatment.
  swapped <- .oi_rebuild(base, reverse = TRUE)
  expect_false(identical(swapped$treatments$treatment,
                         base$treatments$treatment))
  expect_identical(verdicts(swapped)[names(verdicts(base))], verdicts(base))
})

test_that("check_identification() reports ordered data and fits", {
  dat <- .oid_data(c("C", "C"), c("S3", "S4"), c(0.3, 0.7),
                   rbind(c(12, 15, 9, 14), c(20, NA, 15, NA)),
                   cov = "binary")
  out <- capture.output(res <- check_identification(dat, model = "relaxed"))
  expect_identical(res$family, "ordered")
  expect_identical(res$cutpoints, "shared")
  expect_true(all(res$boundaries$table$identified))
  expect_null(res$boundaries$message)
  expect_identical(res$boundaries$table$between,
                   c("k1 | k2", "k2 | k3", "k3 | k4"))
  # S4 merges k2 into k1 and k4 into k3: it reports the middle boundary.
  expect_identical(res$boundaries$table$studies,
                   c("S1, S2, S3", "S1, S2, S3, S4", "S1, S2, S3"))
  expect_true(any(grepl("one set for every intercept", out, fixed = TRUE)))
  expect_true(any(grepl("possibly informed by the category", out,
                        fixed = TRUE)))
  text <- paste(out, collapse = " ")
  expect_match(text, "NOT ESTABLISHED")
  expect_match(text, "fits\\s+this\\s+layout\\s+with\\s+a\\s+warning")
  c_row <- res$parameters[res$parameters$label %in% "C", ]
  expect_identical(c_row$basis, "aggregate category shapes")
  # The cut point sets of treatments.
  per <- check_identification(dat, model = "relaxed", cutpoints = "treatment",
                              verbose = FALSE)
  expect_identical(unique(per$boundaries$table$set), c("A", "B", "C"))
  expect_error(check_identification(dat, model = "relaxed",
                                    cutpoints = "arm"),
               "`cutpoints` must be \"shared\"")
  # A study of D that reports no boundary of its own set leaves D's cut
  # points free: reported, and refused by mlumr().
  free <- .oid_data(c("C", "D"), c("S3", "S4"), c(0.3, -0.2),
                    rbind(c(12, 15, 9, 14), c(20, 15, NA, NA)))
  out <- capture.output(res <- check_identification(
    free, model = "spfa", cutpoints = "treatment"
  ))
  expect_false(all(res$boundaries$table$identified))
  expect_match(res$boundaries$message, "not identified")
  expect_true(any(grepl("mlumr() refuses this layout", out, fixed = TRUE)))
  # Other families refuse the argument.
  expect_error(check_identification(.bench_three(), model = "spfa",
                                    cutpoints = "shared"),
               "applies to family = \"ordered\" only")
})

test_that("a NOT IDENTIFIED slope of ordered data is printed with its remedies", {
  dat <- .oid_data("C", "S3", 0.3, c(20, NA, 15, NA))
  out <- paste(capture.output(check_identification(dat, model = "relaxed")),
               collapse = " ")
  expect_match(out, "NOT IDENTIFIED")
  expect_match(out, "Share the slope")
  expect_match(out, "pool the intercepts of\\s+a treatment")
})

test_that("mlumr() runs the same rule before fitting", {
  skip_if_not_installed("rstan")
  complete <- c(12, 15, 9, 14)
  # Not established: fitted with the category shape warning.
  asym <- .oid_data("C", "S3", 0.3, complete, cov = "binary")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_warning(fit <- suppressMessages(.several_fit(asym,
                                                      model = "relaxed")),
                 "shape of their category counts")
  expect_true(is.na(fit$layout$identification$identified[[3L]]))
  expect_identical(fit$layout$cutpoints, "shared")
  # The mirror: refused, and fitted with the option.
  sym <- .oid_data("C", "S3", 0.3, complete)
  expect_error(suppressMessages(.several_fit(sym, model = "relaxed")),
               "mirror image")
  # The refusal says how to fit it today.
  expect_error(suppressMessages(.several_fit(sym, model = "relaxed")),
               "options(mlumr.mirror_slopes = \"fit\")", fixed = TRUE)
  withr::local_options(mlumr.mirror_slopes = "fit")
  expect_warning(mirrored <- suppressMessages(.several_fit(sym,
                                                           model = "relaxed")),
                 "Fitted although not identified")
  expect_false(mirrored$layout$identification$identified[[3L]])
  # One dichotomy alone in its intercept: refused.
  one <- .oid_data("C", "S3", 0.3, c(20, NA, 15, NA))
  expect_error(suppressMessages(.several_fit(one, model = "relaxed")),
               "report one boundary on one covariate distribution")
  # A fit reports through check_identification(), its cut points fixed.
  res <- check_identification(fit, verbose = FALSE)
  expect_identical(res$cutpoints, "shared")
  expect_error(check_identification(fit, cutpoints = "treatment"),
               "`cutpoints` is determined by the fitted object")
})

test_that("multiply imputed ordered data follow the function's rule", {
  skip_if_not_installed("rstan")
  frame <- function(k, trt, study, n) {
    i <- seq_len(n)
    data.frame(trt = trt, study = study,
               x = round(sin(1.3 * i + n) + 0.1 * k, 3),
               y = .om_cats[(i %% 4L) + 1L])
  }
  ipd <- lapply(list(c("A", "S1", 40), c("B", "S4", 30)), function(a) {
    set_ipd(imputations(lapply(1:2, frame, trt = a[[1]], study = a[[2]],
                               n = as.integer(a[[3]]))),
            "trt", "y", "x", family = "ordered", study = "study",
            categories = .om_cats)
  })
  agd_df <- data.frame(trt = c("B", "C", "C"), study = c("S2", "S3", "S3"),
                       c1 = c(20, 15, 11), c2 = c(25, NA, 14),
                       c3 = c(15, 30, 9), c4 = c(10, 12, 7),
                       x_mean = c(0.2, -0.1, 0.4), x_sd = 1)
  agd <- set_agd(agd_df, "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = .om_cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  # Data: refused as for every family, naming one imputation.
  expect_error(check_identification(dat, model = "relaxed"),
               "does not take multiply imputed data")
  # A fit: read from its first imputation, with its own cut points.
  fit <- .om_fit(dat, model = "relaxed", cutpoints = "treatment")$fit
  expect_s3_class(fit, "mlumr_mi_fit")
  res <- check_identification(fit, verbose = FALSE)
  expect_identical(res$cutpoints, "treatment")
  expect_identical(unique(res$boundaries$table$set), c("A", "B", "C"))
  expect_true(all(res$parameters$identified))
  expect_length(res$imputations_differing, 0L)
})

test_that("logistic and uniform margins are symmetric too", {
  complete <- c(12, 15, 9, 14)
  for (cov in c("logis", "unif")) {
    v <- .oid_c(.oid_data("C", "S3", 0.3, complete, cov = cov))
    expect_false(v$identified, label = cov)
    expect_match(v$reason, "mirror image", label = cov)
  }
})

test_that("the mirror map leaves every kept unit's probabilities equal", {
  # Two intercepts of C, two normal covariates: at the mirrored parameters
  # each row's probabilities on its points reflected about the row's center
  # equal those at the parameters on its points, for every row; this is
  # the map the certificate uses, with the intercepts of both rows moved.
  complete <- c(12, 15, 9, 14)
  dat <- .oid_data2(c("C", "C"), c("S3", "S4"), c(0.3, -0.2), c(0.1, 0.4),
                    c(1, 1.3), rbind(complete, complete))
  got <- .oid_table(dat)
  c_rows <- got$table[got$table$label %in% "C", ]
  expect_true(all(c_rows$identified %in% FALSE))
  expect_true(all(grepl("mirror image", c_rows$reason)))
  lay <- got$layout
  gap <- c(0.8, 1.1)
  beta <- c(0.7, -0.5)
  for (r in 1:2) {
    a <- lay$mu_agd[[r]]
    m <- as.numeric(dat$agd$data[r, c("x_mean", "z_mean")])
    x <- dat$integration_points[r, , ]
    reflected <- sweep(-x, 2L, 2 * m, "+")
    mu <- 0.2 * a
    probs <- function(mu_a, b, pts) {
      vapply(1:4, function(j) {
        mean(exp(.ordered_group_log_prob(mu_a + drop(pts %*% b), j - 1L, j,
                                         gap, "logit")))
      }, numeric(1))
    }
    expect_equal(probs(mu + 2 * sum(m * beta), -beta, x),
                 probs(mu, beta, reflected), tolerance = 1e-12,
                 label = paste("row", r))
  }
})

test_that("points that realize one value alias a slope the declared means separate", {
  # A binary covariate of means 0.1 and 0.05 on four points a row: every
  # point is 0, so the intercept absorbs the slope whatever the means say.
  counts <- rbind(c(20, NA, 15, NA), c(18, NA, 12, NA))
  dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.1, 0.05), counts,
                   cov = "binary", n_int = 4L)
  expect_true(all(dat$integration_points[, , 1L] == 0))
  v <- .oid_c(dat)
  expect_false(v$identified)
  expect_match(v$reason, "integration merged aggregate rows 1 and 2")
  # The same with x on other SDs, so the rows keep their own point sets:
  # the declared z means separate the z slope and the points alias it.
  two <- .oid_data2(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), c(0.1, 0.05),
                    c(0.7, 1.3), rbind(c(12, 15, 9, 14), c(10, 11, 13, 9)),
                    z_binary = TRUE, n_int = 4L)
  expect_true(all(two$integration_points[, , 2L] == 0))
  tab <- .oid_table(two)$table
  z_c <- tab[tab$label %in% "C" & tab$covariate == "z", ]
  expect_false(z_c$identified)
  expect_match(z_c$reason, "realize one value")
})

test_that("a slope the declared means separate and the points' means do not is not established", {
  # z binary of means 0.2 and 0.15 on four points: both rows realize
  # 0, 0, 0, 1, so their means are equal; x differs in SD, so the rows' point
  # sets differ and the slope is not aliased.
  counts <- rbind(c(12, 15, 9, 14), c(10, 11, 13, 9))
  dat <- .oid_data2(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), c(0.2, 0.15),
                    c(0.7, 1.3), counts, z_binary = TRUE, n_int = 4L)
  z <- dat$integration_points[, , 2L]
  expect_identical(rowMeans(z), c(0.25, 0.25))
  tab <- .oid_table(dat)$table
  z_c <- tab[tab$label %in% "C" & tab$covariate == "z", ]
  expect_true(is.na(z_c$identified))
  expect_match(z_c$reason, "declared means separate")
})

test_that("before add_integration() the declared distributions stand for the points", {
  strip <- function(d) {
    d$integration_points <- NULL
    d$integration_specs <- NULL
    d$integration_counts <- NULL
    d
  }
  one <- strip(.oid_data("C", "S3", 0.3, c(20, NA, 15, NA)))
  tab <- .oid_table(one)$table
  expect_false(tab$identified[tab$label %in% "C"])
  full <- strip(.oid_data("C", "S3", 0.3, c(12, 15, 9, 14), cov = "binary"))
  tab <- .oid_table(full)$table
  expect_true(is.na(tab$identified[tab$label %in% "C"]))
  # A binary covariate declared at 0 cannot vary: aliased before points.
  fixed <- strip(.oid_data("C", "S3", 0, c(12, 15, 9, 14), cov = "binary"))
  tab <- .oid_table(fixed)$table
  expect_false(tab$identified[tab$label %in% "C"])
})

test_that("hierarchical intercepts are judged as intercepts per study", {
  counts <- rbind(c(12, 15, 9, 14), c(20, NA, 15, NA), c(9, 11, NA, 7))
  dat <- .oid_data(c("C", "C", "D"), c("S3", "S4", "S5"), c(0.3, -0.2, 0.1),
                   counts)
  for (cp in c("shared", "treatment")) {
    study <- .oid_table(dat, intercepts = "study", cutpoints = cp)$table
    hier <- .oid_table(dat, intercepts = "hierarchical", cutpoints = cp)$table
    expect_identical(hier$identified, study$identified, label = cp)
    expect_identical(hier$reason, study$reason, label = cp)
  }
})

test_that("the mirror reads its center from the declared law", {
  # Every population and row has the mean column 0.25, but the rows'
  # law is declared normal about twice their mean column, 0.5: the mirror
  # moves predictions in the populations at 0.25, so it is refused.
  set.seed(2026)
  ipd <- data.frame(trt = rep(c("A", "B"), each = 40L),
                    study = rep(c("S1", "S2"), each = 40L),
                    x = 0.25 + rep(c(-1, 1, -0.5, 0.5), 20L),
                    y = .oid_cats[c(1:4, sample(4L, 76L, TRUE))])
  agd <- data.frame(trt = c("C", "D"), study = c("S3", "S4"),
                    x_mean = c(0.25, 0.25), x_sd = 1)
  agd[paste0("c", 1:4)] <- as.data.frame(rbind(c(12, 15, 9, 14),
                                               c(20, NA, 15, NA)))
  dat <- suppressWarnings(suppressMessages(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", "x", family = "ordered", study = "study",
              categories = .oid_cats),
      set_agd(agd, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
              categories = .oid_cats, cov_means = "x_mean",
              cov_sds = "x_sd", study = "study")
    ),
    n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = 2 * x_mean, sd = x_sd)
  )))
  v <- .oid_c(dat)
  expect_false(v$identified)
  expect_match(v$reason, "mirror image")
})

test_that("a group with fewer kept constraints than unknowns says so", {
  # One trichotomized row of C, both slopes relaxed, z binary of mean 0.3
  # (no mirror): two numbers for C's intercept and two slopes.
  dat <- .oid_data2("C", "S3", 0.3, 0.3, 1, c(12, 15, NA, 14),
                    z_binary = TRUE)
  tab <- .oid_table(dat)$table
  c_rows <- tab[tab$label %in% "C", ]
  expect_true(all(is.na(c_rows$identified)))
  expect_true(all(grepl("report 2 numbers for 3 unknowns", c_rows$reason)))
  expect_true(all(grepl("short by at\\s+least 1 direction at every value",
                        c_rows$reason)))
  expect_true(all(grepl("cannot be determined together", c_rows$reason)))
  # One complete row and one slope: three numbers for two unknowns.
  full <- .oid_data("C", "S3", 0.3, c(12, 15, 9, 14), cov = "binary")
  v <- .oid_c(full)
  expect_true(is.na(v$identified))
  expect_false(grepl("unknowns", v$reason))
})

test_that("the count statement appears only where the information is short", {
  set.seed(2026)
  hits <- 0L
  for (i in seq_len(30L)) {
    n_trt <- sample(2:4, 1L)
    dat <- .oi_make_data(sample(3:5, 1L), n_trt, sample(1:3, n_trt, TRUE),
                         2L, FALSE)
    lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                            cutpoints = sample(c("shared", "treatment"), 1L))
    if (!is.null(.ordered_layout_graph(dat, lay, lay$cutpoints)$message)) next
    tab <- .identification_table(dat, lay, "logit")
    said <- grepl("unknowns", tab$reason)
    if (!any(is.na(tab$identified))) next
    or <- .oi_oracle(dat, lay, "logit")$verdict
    # Exact: a short count means deficient information at generic values.
    expect_true(all(or[said] == "FALSE"), label = i)
    # Information at generic values: never said.
    expect_false(any(said & or == "shape"), label = i)
    hits <- hits + sum(said)
  }
  expect_gt(hits, 0L)
})

test_that("roles under cut points of a treatment without patients read the cut points", {
  role_of <- function(dat, cp, study) {
    lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "treatment",
                            cutpoints = cp)
    src <- .slope_sources(dat, lay, "logit")$sources
    src$role[src$label %in% "C" & src$study == study]
  }
  # Two rows of one mean at boundary 1 and a row of another mean whose only
  # boundary C's own cut point absorbs: the means do not inform the slope.
  three <- .oid_data(c("C", "C", "C"), c("S3", "S3", "S3"), c(0.3, 0.3, -0.4),
                     rbind(c(12, 15, NA, NA), c(14, 13, NA, NA),
                           c(30, NA, NA, 14)), x_sd = c(0.6, 1.4, 1))
  expect_identical(role_of(three, "treatment", "S3"), "row distributions")
  # Shared cut points: the patients pin it, and the means inform.
  expect_identical(role_of(three, "shared", "S3"), "within-study")
  # Rows that pin C's cut points between them keep their mean role.
  pinned <- .oid_data(c("C", "C"), c("S3", "S4"), c(0.3, -0.4),
                      rbind(c(12, 15, 9, 14), c(10, 11, 13, 9)))
  expect_match(role_of(pinned, "treatment", "S3"), "^between-study")
  # Under shared cut points and at two categories the centered roles stand.
  lay <- .layout_skeleton(three, model = "relaxed", intercepts = "study",
                          cutpoints = "shared")
  ord <- .identification_design(three, lay, "logit")$ordered
  for (a in unique(lay$arm_agd)) {
    expect_identical(ord$mean_role(3L, a), NA)
  }
  two <- .oid_data(c("C", "C"), c("S3", "S3"), c(0.3, -0.4),
                   rbind(c(12, 15), c(14, 13)), n_cat = 2L)
  expect_null(.identification_design(two, .layout_skeleton(
    two, model = "relaxed", intercepts = "study", cutpoints = "treatment"
  ), "logit")$ordered)
})

test_that("the count includes the free cut points only the group reaches", {
  # C under its own cut points: one row at boundaries 1 and 2, another at
  # 2 alone, on one mean; z binary of mean 0.3. Three numbers for C's
  # intercept, its cut point at boundary 2 and two slopes.
  dat <- .oid_data2(c("C", "C"), c("S3", "S3"), c(0.3, 0.3), c(0.3, 0.3),
                    c(0.7, 1.3), rbind(c(12, 15, 9, NA), c(20, NA, 15, NA)),
                    z_binary = TRUE)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          cutpoints = "treatment")
  tab <- .identification_table(dat, lay, "logit")
  c_rows <- tab[tab$label %in% "C", ]
  expect_true(all(is.na(c_rows$identified)))
  expect_true(all(grepl("report 3 numbers for 4 unknowns", c_rows$reason)))
  set.seed(2026)
  or <- .oi_oracle(dat, lay, "logit")$verdict
  expect_true(all(or[c_rows$parameter] == "FALSE"))
})

test_that("a constraint a cut point absorbed voids the mirror", {
  # The counterexample: C's own cut points, one intercept; rows 1 and 2
  # symmetric about 0 report boundaries 1 and 2, row 3 symmetric about 1
  # reports boundary 3, which C's cut point at boundary 3 absorbs. After
  # the reflection, row 3 needs that cut point at 0, below the one at
  # boundary 2: the reflected parameter is not allowed.
  counts <- rbind(c(12, 15, 9, NA), c(10, 11, 13, NA), c(30, NA, NA, 14))
  dat <- .oid_data(c("C", "C", "C"), c("S3", "S3", "S3"), c(0, 0, 1),
                   counts, x_sd = c(1, 2, 1))
  v <- .oid_c(dat, intercepts = "treatment", cutpoints = "treatment")
  expect_false(grepl("mirror", v$reason))
  expect_true(is.na(v$identified))
  # The arithmetic of the counterexample, at a fixed intercept 0.3.
  q <- function(pts, mu, b, ck) mean(stats::plogis(mu + b * pts - ck))
  target <- q(c(0, 2), 0.3, 1, 2)
  expect_equal(target, 0.364454, tolerance = 1e-6)
  expect_lt(q(c(0, 2), 0.3, -1, 1), target)
  # Under shared cut points the patients pin boundary 3, and row 3's other
  # mean separates the slope.
  shared <- .oid_c(dat, intercepts = "treatment", cutpoints = "shared")
  expect_true(shared$identified)
})

test_that("a mirror finding says whether the grid is symmetric too", {
  complete <- c(12, 15, 9, 14)
  binary <- .oid_c(.oid_data("C", "S3", 0.5, complete, cov = "binary"))
  expect_match(binary$reason, "in the declared law and on the integration")
  # The ranked construction reads a normal margin at its midpoint
  # quantiles, symmetric about the center for any number of points; the
  # stored points agree with their reflection up to rounding (to the last
  # bit or within a few units in the last place, by platform), which is a
  # symmetric grid.
  for (spec in list(list(m = 0, n = 32L), list(m = 0.3, n = 32L),
                    list(m = 0, n = 7L))) {
    v <- .oid_c(.oid_data("C", "S3", spec$m, complete, n_int = spec$n))
    expect_false(v$identified)
    expect_match(v$reason, "in the declared law and on the integration")
  }
  # A grid symmetric to the last bit, with one point moved by about one
  # unit in its last place as another platform's arithmetic can: still
  # symmetric.
  dat <- .oid_data("C", "S3", 0, complete)
  r <- which(dat$agd$data$.trt == "C")
  k <- which.max(dat$integration_points[r[[1L]], , 1L])
  dat$integration_points[r, k, 1L] <- dat$integration_points[r, k, 1L] *
    (1 + .Machine$double.eps)
  v <- .oid_c(dat)
  expect_match(v$reason, "in the declared law and on the integration")
  # The construction of mlumr 0.2.2 reads Sobol points 1 to n without the
  # origin, which are not symmetric: a finding about the declared law, and
  # the message says the grid differs.
  v <- .oid_c(.oid_data("C", "S3", 0.3, complete, construction = "legacy"))
  expect_false(v$identified)
  expect_match(v$reason, "not exactly symmetric")
})

test_that("a grid is symmetric when its reflection matches up to rounding", {
  x <- matrix(stats::qnorm((seq_len(8L) - 0.5) / 8), ncol = 1L)
  expect_true(.ordered_grid_reflects(x, 1L, 0))
  # Rounding: a few units in the last place.
  nudged <- x * (1 + 4 * .Machine$double.eps)
  expect_true(.ordered_grid_reflects(nudged, 1L, 0))
  # About a center of 100, the reflection 200 - x rounds at that scale.
  expect_true(.ordered_grid_reflects(x + 100, 1L, 100))
  # One point moved by a thousandth of the spacing is not rounding.
  moved <- x
  moved[8L, 1L] <- moved[8L, 1L] + 1e-3 * diff(x[7:8, 1L])
  expect_false(.ordered_grid_reflects(moved, 1L, 0))
  # Repeated points count with their multiplicity.
  expect_true(.ordered_grid_reflects(matrix(c(-1, -1, 1, 1)), 1L, 0))
  expect_false(.ordered_grid_reflects(matrix(c(-1, -1, -1, 1)), 1L, 0))
  # Two columns reflected together: central symmetry of the pairs, not of
  # each margin alone.
  pairs <- cbind(c(-1, 1, -2, 2), c(-2, 2, 1, -1))
  expect_true(.ordered_grid_reflects(pairs, 1:2, c(0, 0)))
  skew <- cbind(c(-1, 1, -2, 2), c(-2, 1, 2, -1))
  expect_false(.ordered_grid_reflects(skew, 1:2, c(0, 0)))
  # A column left alone must match as it is.
  expect_true(.ordered_grid_reflects(cbind(c(-1, 1), c(3, 3)), 1L, c(0, 3)))
  expect_false(.ordered_grid_reflects(cbind(c(-1, 1), c(3, 4)), 1L, c(0, 3)))
})

test_that("the count spends one unknown per independent nuisance direction", {
  # Two rows of C's intercept of one mean and other spreads (a skewed
  # covariate, so no mirror), both dichotomized at boundary 2 of C's own
  # cut points: the intercept and that cut point enter both constraints
  # alike, so together they take one number, and two numbers for one more
  # slope are not short.
  counts <- rbind(c(20, NA, 15, NA), c(18, NA, 12, NA))
  dat <- .oid_data(c("C", "C"), c("S3", "S3"), c(1.4, 1.4), counts,
                   cov = "gamma", x_sd = c(0.6, 1.2))
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          cutpoints = "treatment")
  tab <- .identification_table(dat, lay, "logit")
  c_row <- tab[tab$label %in% "C", ]
  expect_true(is.na(c_row$identified))
  expect_false(grepl("unknowns", c_row$reason))
})

test_that("an arm whose constraints a cut point absorbs enters no contrast", {
  # C under treatment intercepts and its own cut points: S3 has two rows
  # at boundary 1 of other means; S4 one row at boundary 3 alone, which
  # C's cut point at boundary 3 absorbs.
  counts <- rbind(c(12, 15, NA, NA), c(14, 13, NA, NA), c(30, NA, NA, 14))
  dat <- .oid_data(c("C", "C", "C"), c("S3", "S3", "S4"), c(0.3, -0.4, 0.1),
                   counts)
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "treatment",
                          cutpoints = "treatment")
  src <- .slope_sources(dat, lay, "logit")$sources
  expect_identical(src$role[src$label %in% "C" & src$study == "S3"],
                   "within-study")
  expect_false(startsWith(src$role[src$label %in% "C" & src$study == "S4"],
                          "between-study"))
})

test_that("a declared categorical group is aliased only on its exact relation", {
  # The indicators of a group are never 1 together, so with the intercept
  # they carry an exact linear relation only when the reference level is
  # absent from the row's points. A row holding one level makes both of
  # C's group slopes constant over its points (aliased with the intercept
  # or zero); a row without the reference makes g2 + g3 = 1 at every
  # point, so each is the intercept less the other; a row holding every
  # level carries no such relation, and its slopes are not established.
  for (ordered in c(TRUE, FALSE)) {
    what <- if (ordered) "ordered group" else "nominal group"
    for (one in list(c(1, 0), c(0, 0), c(0.6, 0.4))) {
      v <- .cg_c(.cg_data(one[[1L]], one[[2L]], ordered))
      expect_false(v$identified[["g2"]], label = paste(what, one[[1L]]))
      expect_false(v$identified[["g3"]], label = paste(what, one[[1L]]))
    }
    v <- .cg_c(.cg_data(0.3, 0.2, ordered))
    expect_true(all(is.na(v$identified[c("x", "g2", "g3")])), label = what)
    # The patients' slopes, every level present in each study, are
    # identified.
    pat <- v$table[v$table$label %in% c("A", "B"), ]
    expect_true(all(pat$identified), label = what)
  }
})
