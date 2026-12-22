# The cache key decides whether an existing compiled executable is reused. It
# was `substr(paste0(md5s), 1, 32)`, and an MD5 digest is exactly 32 characters,
# so the key was the FIRST digest and every include hash was discarded. Editing
# an include left the key identical, and a user could keep running a binary
# built from the old likelihood.

test_that("the cache key changes when an include changes", {
  dir <- file.path(tempdir(), paste0("cachekey-", Sys.getpid()))
  inc <- file.path(dir, "include")
  dir.create(inc, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  main <- file.path(dir, "m.stan")
  writeLines("// main model", main)
  a <- file.path(inc, "a.stan")
  b <- file.path(inc, "b.stan")
  writeLines("// include a", a)
  writeLines("// include b", b)
  files <- c(main, a, b)

  before <- .cmdstanr_cache_key(files)
  expect_match(before, "^[0-9a-f]{32}$")

  # Change ONLY an include. The main model is untouched.
  writeLines("// include b, edited", b)
  after <- .cmdstanr_cache_key(files)
  expect_false(identical(before, after))

  # Restoring the content restores the key: it is content-addressed, not
  # time-addressed.
  writeLines("// include b", b)
  expect_identical(.cmdstanr_cache_key(files), before)
})

test_that("the cache key changes when the main model changes", {
  dir <- file.path(tempdir(), paste0("cachekey2-", Sys.getpid()))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  main <- file.path(dir, "m.stan")
  writeLines("// v1", main)
  k1 <- .cmdstanr_cache_key(main)
  writeLines("// v2", main)
  expect_false(identical(k1, .cmdstanr_cache_key(main)))
})

test_that("two different include sets do not share a key", {
  # The precise failure of the old expression: identical main file, different
  # includes, one key.
  dir <- file.path(tempdir(), paste0("cachekey3-", Sys.getpid()))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  main <- file.path(dir, "m.stan")
  writeLines("// main", main)
  i1 <- file.path(dir, "i1.stan")
  writeLines("// one", i1)
  i2 <- file.path(dir, "i2.stan")
  writeLines("// two", i2)

  expect_false(identical(.cmdstanr_cache_key(c(main, i1)),
                         .cmdstanr_cache_key(c(main, i2))))
})

test_that("a missing source does not collapse onto a shared key", {
  dir <- file.path(tempdir(), paste0("cachekey4-", Sys.getpid()))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  main <- file.path(dir, "m.stan")
  writeLines("// main", main)
  gone1 <- file.path(dir, "absent1.stan")
  gone2 <- file.path(dir, "absent2.stan")
  # Different absent names are still different builds.
  expect_false(identical(.cmdstanr_cache_key(c(main, gone1)),
                         .cmdstanr_cache_key(c(main, gone2))))
})

test_that("the key follows the CmdStan installation and its build flags", {
  skip_if_not_installed("cmdstanr")
  main <- withr::local_tempfile(fileext = ".stan")
  writeLines("data {} parameters {} model {}", main)
  install_a <- withr::local_tempdir()
  install_b <- withr::local_tempdir()
  dir.create(file.path(install_a, "make"))
  dir.create(file.path(install_b, "make"))
  key_for <- function(path) {
    testthat::local_mocked_bindings(cmdstan_path = function() path,
                                    .package = "cmdstanr")
    .cmdstanr_cache_key(main)
  }
  # Same sources, same version, different installation: not the same binary.
  expect_false(identical(key_for(install_a), key_for(install_b)))
  # The same installation with build flags added: the executable changes with
  # them (threading, say), so the key must too, and it must settle once the
  # flags are in place.
  plain <- key_for(install_a)
  writeLines("STAN_THREADS=true", file.path(install_a, "make", "local"))
  threaded <- key_for(install_a)
  expect_false(identical(plain, threaded))
  expect_identical(key_for(install_a), threaded)
})

test_that("a new cache directory removes a model's old executables only", {
  root <- withr::local_tempdir()
  key <- function(ch) strrep(ch, 32L)
  dirs <- file.path(root, c(paste0("mlumr_normal-", key("a")),
                            paste0("mlumr_normal-", key("b")),
                            paste0("mlumr_binary-", key("a")),
                            "mlumr_normal-notes"))
  for (d in dirs) {
    dir.create(d)
    writeLines("x", file.path(d, "exe"))
  }
  Sys.setFileTime(dirs[c(1, 3, 4)], Sys.time() - 200 * 24 * 3600)
  .prune_cmdstanr_cache(root, "mlumr_normal")
  expect_identical(dir.exists(dirs), c(FALSE, TRUE, TRUE, TRUE))
})
