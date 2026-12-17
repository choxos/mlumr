# cmdstanr 1.0.0 refuses a model whose executable another process replaced,
# with a condition of class cmdstanr_stale_executable, before CmdStan starts.

stale <- function() {
  stop(errorCondition("The executable is out of date",
                      class = "cmdstanr_stale_executable"))
}

test_that("a model whose executable was replaced is created again and sampled", {
  built <- 0L
  calls <- 0L
  model <- function(refuse) {
    list(sample = function(...) {
      calls <<- calls + 1L
      if (refuse) stale() else list(args = list(...))
    })
  }
  fit <- .cmdstan_sample_current(model(TRUE), list(chains = 2L), function() {
    built <<- built + 1L
    model(FALSE)
  })
  expect_identical(fit$args, list(chains = 2L))
  expect_identical(built, 1L)
  expect_identical(calls, 2L)
})

test_that("a refusal that persists is passed on, and other errors at once", {
  built <- 0L
  refusing <- list(sample = function(...) stale())
  expect_error(
    .cmdstan_sample_current(refusing, list(), function() {
      built <<- built + 1L
      refusing
    }),
    class = "cmdstanr_stale_executable"
  )
  expect_identical(built, 2L)

  built <- 0L
  failing <- list(sample = function(...) stop("CmdStan failed"))
  expect_error(
    .cmdstan_sample_current(failing, list(), function() {
      built <<- built + 1L
      failing
    }),
    "CmdStan failed"
  )
  expect_identical(built, 0L)
})

test_that("fit_cmdstanr() builds the model again when its executable was replaced", {
  skip_if_not_installed("cmdstanr")
  n_model <- 0L
  local_mocked_bindings(
    cmdstan_model = function(...) {
      n_model <<- n_model + 1L
      first <- n_model == 1L
      list(sample = function(...) {
        if (first) stale()
        stop("sample reached")
      })
    },
    .package = "cmdstanr"
  )
  local_mocked_bindings(.cmdstanr_compile_dir = function(...) tempdir())
  expect_error(
    fit_cmdstanr("mlumr_binary", list(), chains = 1, iter = 20, warmup = 10,
                 seed = 2026, adapt_delta = 0.8, max_treedepth = 10,
                 refresh = 0, verbose = FALSE),
    "sample reached"
  )
  expect_identical(n_model, 2L)
})
