# expect_converged() (helper-stan.R): a sampled parameter without its
# diagnostics is no evidence of convergence.

test_that("a missing diagnostic of a sampled parameter fails", {
  fit <- list(summary = data.frame(
    variable = c("mu_index", "beta_tilde[1]", "constant"),
    Rhat = c(1.001, 1.002, NA), n_eff = c(900, 800, NA)
  ))
  expect_converged(fit)
  stuck <- fit
  stuck$summary[1L, c("Rhat", "n_eff")] <- NA
  # Leaving missing values out finds nothing wrong.
  expect_true(all(stuck$summary$Rhat < 1.05, na.rm = TRUE))
  expect_failure(expect_converged(stuck))
  slow <- fit
  slow$summary$Rhat[2L] <- 1.2
  expect_failure(expect_converged(slow))
  none <- fit
  none$summary <- fit$summary[0L, ]
  expect_failure(expect_converged(none))
})

test_that("every parameter of the programs is known as sampled", {
  files <- list.files(system.file("stan", package = "mlumr"), "[.]stan$",
                      full.names = TRUE)
  skip_if(!length(files), "the Stan sources are not installed")
  for (file in files) {
    code <- sub("//.*", "", readLines(file))
    from <- grep("^parameters *\\{", code)
    to <- grep("^\\}", code)
    block <- code[(from + 1L):(min(to[to > from]) - 1L)]
    # The name is what precedes the semicolon that ends a declaration.
    names <- sub(".*[] >a-z]\\b *([A-Za-z_0-9]+) *;.*", "\\1",
                 grep(";", block, value = TRUE))
    expect_gt(length(names), 0L)
    expect_identical(setdiff(names, .sampled_stems), character(0),
                     label = basename(file))
  }
})
