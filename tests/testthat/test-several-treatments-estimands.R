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
