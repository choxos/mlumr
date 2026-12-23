# BLOCKER class: a precompiled vignette carries captured output, so a change to
# what a function PRINTS leaves the shipped article asserting the old text while
# every check stays green. This pins the one printed block whose wording is a
# claim about the method rather than a number, so it cannot drift again without
# a test failing.

test_that("the shipped vignette shows the interpretation the code prints", {
  articles <- testthat::test_path("..", "..", "vignettes",
                                  c("fitting-and-diagnostics",
                                    "subgroup-identification"))
  rmd <- paste0(articles, ".Rmd")
  html <- paste0(articles, ".html")
  skip_if_not(all(file.exists(rmd, html)),
              "run from a source checkout, not an installed package")

  # What the function prints now, taken by CALLING it. An earlier version
  # located these lines by matching the source text and skipped when the
  # markers moved, so editing the printed wording, the one change this gate
  # exists to catch, made the gate disappear instead of fail.
  # Both articles print it for a fit of several treatments.
  printed <- .prior_sensitivity_interpretation(network = TRUE)
  printed <- printed[nzchar(printed)]
  expect_gt(length(printed), 3L)

  # The superseded claim must be gone, not merely joined by the new one.
  stale <- "the inference is data-driven rather than prior-driven"
  # Quotation marks and apostrophes can be written as entities in the page.
  plain <- function(x) gsub("&#39;", "'", x, fixed = TRUE)
  for (i in seq_along(articles)) {
    rmd_txt <- readLines(rmd[[i]], warn = FALSE)
    html_txt <- plain(paste(readLines(html[[i]], warn = FALSE), collapse = "\n"))
    for (line in printed) {
      expect_true(any(grepl(line, rmd_txt, fixed = TRUE)),
                  label = paste(basename(rmd[[i]]), "shows the printed line:", line))
      expect_true(grepl(line, html_txt, fixed = TRUE),
                  label = paste(basename(html[[i]]), "shows the printed line:", line))
    }
    expect_false(any(grepl(stale, rmd_txt, fixed = TRUE)))
    expect_false(grepl(stale, html_txt, fixed = TRUE))
  }
})
