# The guard of every CmdStan test. cmdstanr returns NULL for the version of an
# installation it cannot read or no longer supports, and skip_if(!x) lets a
# test through when x has length zero.

test_that("CmdStan counts as unusable when cmdstanr reports no version", {
  skip_if_not_installed("cmdstanr")
  local_mocked_bindings(cmdstan_version = function(error_on_NA = TRUE) NULL,
                        .package = "cmdstanr")
  expect_identical(cmdstan_is_usable(), FALSE)
  local_mocked_bindings(
    cmdstan_version = function(error_on_NA = TRUE) NA_character_,
    .package = "cmdstanr"
  )
  expect_identical(cmdstan_is_usable(), FALSE)
  local_mocked_bindings(
    cmdstan_version = function(error_on_NA = TRUE) stop("no path"),
    .package = "cmdstanr"
  )
  expect_identical(cmdstan_is_usable(), FALSE)
})

test_that("CmdStan counts as usable when cmdstanr reports a version", {
  skip_if_not_installed("cmdstanr")
  local_mocked_bindings(cmdstan_version = function(error_on_NA = TRUE) "2.37.0",
                        .package = "cmdstanr")
  expect_identical(cmdstan_is_usable(), TRUE)
})
