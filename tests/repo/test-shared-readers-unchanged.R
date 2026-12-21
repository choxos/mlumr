# The functions the ordered family shares with every other family return,
# for a fit of each other family, what they returned on the release tip
# before the ordered readers (228501cd, where mlumr() fits ordered data):
# the same data frames with the same attributes, printed text, messages,
# warnings, errors and plot labels, panels and layer data. The stored copy
# was captured there with helper-shared-readers.R.
#
# Names, text, integers and attributes must match exactly. Doubles are
# compared to a relative tolerance of sqrt(.Machine$double.eps): the
# simulated covariates come from stats::rnorm(), whose inversion calls the
# platform's log(), so the stored values and the values drawn on another
# operating system can differ in the last bit, and that difference travels
# through every output computed from them. For the same reason the draw
# columns named by an evaluation time ("t_" and the time printed to 15
# significant digits) are compared with the time rounded to 10.

# `x` with every name of the form "t_<number>" rewritten with the number
# rounded to 10 significant digits, at every depth.
.shared_time_names <- function(x) {
  nm <- names(x)
  if (!is.null(nm)) {
    is_time <- grepl("^t_[-+.0-9eE]+$", nm)
    nm[is_time] <- sprintf("t_%.10g", as.numeric(sub("^t_", "", nm[is_time])))
    names(x) <- nm
  }
  if (is.list(x)) {
    a <- attributes(x)
    x <- lapply(x, .shared_time_names)
    attributes(x) <- a
    names(x) <- nm
  }
  x
}

test_that("the shared readers return for other families what they returned", {
  skip_if_not_installed("rstan")
  skip_if_not_installed("ggplot2")
  stored <- readRDS(file.path(.shared_root(), "tests", "repo", "fixtures",
                              "shared-readers-228501cd.rds"))
  current <- .shared_capture()
  expect_identical(names(current), names(stored))
  for (fit in names(stored)) {
    expect_identical(names(current[[fit]]), names(stored[[fit]]), label = fit)
    for (out in names(stored[[fit]])) {
      expect_equal(.shared_time_names(current[[fit]][[out]]),
                   .shared_time_names(stored[[fit]][[out]]),
                   label = paste(fit, out))
    }
  }
})
