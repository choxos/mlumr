# check_integration() on data of several studies with a declared categorical
# group (categorical()), ordered and nominal: each row judged as the
# two-treatment check judges it, the group on its level code; a study given
# wholly as strata read at its patients' counts; an impossible point an
# error.

test_that("a declared group is judged on its level code in every study", {
  keys <- c("agd_row", "study", "treatment")
  for (ordered in c(TRUE, FALSE)) {
    info <- if (ordered) "ordered" else "nominal"
    net <- .cc_network(ordered)
    ck <- suppressWarnings(check_integration(net, verbose = FALSE))
    expect_identical(unique(ck$marginals$covariate), c("x", "b", "g"),
                     info = info)
    expect_identical(ck$rows$points, c("drawn", "given as strata"),
                     info = info)
    # The drawn row as the merged two-treatment check judges it alone.
    one <- .cc_check_two(.cc_two(ordered, .cc_row), ordered)
    got <- ck$marginals[ck$marginals$agd_row == 1L,
                        setdiff(names(ck$marginals), keys)]
    want <- one$marginals[, setdiff(names(one$marginals), "agd_row")]
    rownames(got) <- rownames(want) <- NULL
    expect_equal(got, want[, names(got)], tolerance = 1e-12, info = info)
    gc <- ck$correlations[ck$correlations$agd_row == 1L,
                          setdiff(names(ck$correlations), keys)]
    wc <- one$correlations[, setdiff(names(one$correlations), "agd_row")]
    rownames(gc) <- rownames(wc) <- NULL
    expect_equal(gc, wc[, names(gc)], tolerance = 1e-12, info = info)
    for (v in c("resolution", "target_moments", "declaration")) {
      expect_identical(ck$rows[[v]][[1L]],
                       if (one$verdict[[v]] == "stable") "close" else
                         one$verdict[[v]], info = paste(info, v))
    }
    # The study given as strata: its level code read at its patients'
    # counts (codes 0, 1, 2, 2 at 40, 30, 20, 10), as the two-treatment
    # check reads it.
    strata <- .cc_check_two(.cc_two(ordered, transform(
      .cc_row, n = 100, x_mean = 0.2, b_mean = 0.35, g2_mean = 0.3,
      g3_mean = 0.3
    ), .cc_strata), ordered)
    g_net <- ck$marginals[ck$marginals$agd_row == 2L &
                            ck$marginals$covariate == "g", ]
    g_two <- strata$marginals[strata$marginals$covariate == "g", ]
    expect_equal(g_net$mean_current, 0.9, tolerance = 1e-12, info = info)
    expect_equal(g_net$mean_current, g_two$mean_current, tolerance = 1e-12,
                 info = info)
    expect_equal(g_net$sd_current, g_two$sd_current, tolerance = 1e-12,
                 info = info)
    expect_true(is.na(g_net$resolution_error), info = info)
  }
})

test_that("a declared group with an estimated correlation is checked", {
  # The correlation of the patient-level studies, the exact maps: the
  # latent matrix is over the generator's dimensions, the group's included.
  for (ordered in c(TRUE, FALSE)) {
    info <- if (ordered) "ordered" else "nominal"
    net <- .cc_network(ordered, cor = NULL)
    ck <- suppressWarnings(check_integration(net, verbose = FALSE))
    expect_identical(unique(ck$marginals$covariate), c("x", "b", "g"),
                     info = info)
    expect_identical(sort(unique(ck$correlations$pair)),
                     c("b~g", "x~b", "x~g"), info = info)
    expect_true(all(ck$rows$status %in% c("close", "review",
                                          "given as strata")), info = info)
  }
})

test_that("an impossible point of a declared group is an error", {
  net <- .cc_network(TRUE)
  # A copy that pads the strata to the grid carries no mass.
  pad <- which(net$integration_counts[2L, ] == 0)[[1L]]
  odd <- net
  odd$integration_points[2L, pad, c("g2", "g3")] <- 1
  expect_no_error(suppressWarnings(check_integration(odd, verbose = FALSE)))
  odd$integration_points[1L, 3L, c("g2", "g3")] <- 1
  expect_error(suppressWarnings(check_integration(odd, verbose = FALSE)),
               "impossible profiles of the categorical group `g`")
  real <- which(net$integration_counts[2L, ] > 0)[[1L]]
  odd <- net
  odd$integration_points[2L, real, c("g2", "g3")] <- 1
  expect_error(suppressWarnings(check_integration(odd, verbose = FALSE)),
               "of the mass of aggregate row 2")
})

test_that("a group's resolution is its cumulative probabilities in both shapes", {
  # Level probabilities 0.98, 0.01 and 0.01 at 32 points: the moments of
  # the code move between the grids by far more than their budget, its
  # cumulative probabilities by 0.667 of theirs.
  row <- transform(.cc_row, g2_mean = 0.01, g3_mean = 0.01)
  net <- .cc_network(TRUE, rows = row, n_int = 32L)
  ck <- suppressWarnings(check_integration(net, verbose = FALSE))
  one <- .cc_check_two(.cc_two(TRUE, row, n_int = 32L), TRUE)
  g <- ck$marginals[ck$marginals$agd_row == 1L &
                      ck$marginals$covariate == "g", ]
  g_two <- one$marginals[one$marginals$covariate == "g", ]
  expect_equal(g$resolution_error, g_two$resolution_error, tolerance = 1e-12)
  expect_equal(g$resolution_error, 0.6667, tolerance = 1e-4)
  expect_identical(ck$rows$resolution[[1L]], "close")
  expect_identical(one$verdict$resolution, "stable")
})

test_that("points are checked for impossible profiles before any collapse", {
  # With level codes 0, 1 and 2, (g2, g3) = (2, 0) collapses to the code of
  # (0, 1): the collapse alone cannot see it.
  net <- .cc_network(TRUE)
  groups <- .data_groups(net)
  X <- net$integration_points
  hit <- which(X[1L, , "g2"] == 0 & X[1L, , "g3"] == 1)[[1L]]
  X[1L, hit, c("g2", "g3")] <- c(2, 0)
  expect_identical(unname(.collapse_points(X, groups)[1L, hit, "g"]), 2)
  expect_error(.collapse_checked(X, groups, "These points"),
               "impossible profiles of the categorical group `g`")
  expect_error(.judged_points(X, net$integration_specs$studies[[1L]]),
               "impossible profiles of the categorical group `g`")
  odd <- net
  odd$integration_points <- X
  expect_error(suppressWarnings(check_integration(odd, verbose = FALSE)),
               "impossible profiles of the categorical group `g`")
  # A point that is not a finite number is not an impossible profile: its
  # code is not a number.
  Y <- net$integration_points
  Y[1L, 2L, "g2"] <- NaN
  expect_true(is.nan(.collapse_checked(Y, groups, "These points")[1L, 2L, "g"]))
  # The doubled grid is checked too.
  local_mocked_bindings(.regenerate_integration = function(data, ...) {
    d <- data
    d$integration_points <- X
    list(data = d)
  })
  expect_error(suppressWarnings(check_integration(net, verbose = FALSE)),
               "The points of the doubled grid hold impossible profiles")
})
