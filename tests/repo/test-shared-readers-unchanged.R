# The functions the ordered family shares with every other family return,
# for a fit of each other family, exactly what they returned on the release
# tip before the ordered readers (228501cd, where mlumr() fits ordered
# data): the same data frames with the same attributes, printed text,
# messages, warnings, errors and plot labels, panels and layer data. The
# stored copy was captured there with helper-shared-readers.R.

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
      expect_identical(current[[fit]][[out]], stored[[fit]][[out]],
                       label = paste(fit, out))
    }
  }
})
