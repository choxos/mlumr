# Aggregate rows given as strata: the Stan data -------------------------------

test_that("binary and count programs receive no strata unless rows have them", {
  for (pair in list(c("binomial", "binomial"), c("poisson", "poisson"),
                    c("negbinomial", "negbinomial"), c("binomial", "poisson"),
                    c("poisson", "binomial"))) {
    dat <- .mixed_data(pair[[1L]], pair[[2L]])
    sd <- .mixed_capture(dat)$stan_data
    expect_identical(sd$weighted, 0L, info = paste(pair, collapse = "/"))
    expect_length(sd$stratified, 0L)
    expect_identical(dim(sd$c_int), c(0L, dat$n_int))
  }
  normal <- .mixed_capture(.sim_several("normal")$data,
                           model = "spfa")$stan_data
  expect_null(normal$weighted)
})

test_that("strata fields mark stratified rows and zero the others", {
  counts <- rbind(c(3L, 0L, 7L), rep(NA_integer_, 3L), c(0L, 10L, 0L))
  out <- .strata_stan_fields(list(integration_counts = counts, n_int = 3L))
  expect_identical(out$weighted, 1L)
  expect_identical(as.integer(out$stratified), c(1L, 0L, 1L))
  expect_identical(out$c_int,
                   rbind(c(3L, 0L, 7L), c(0L, 0L, 0L), c(0L, 10L, 0L)))
})
