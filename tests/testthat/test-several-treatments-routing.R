# The same patients packaged two ways. One patient-level source holding
# studies A1 and A2 of A, with an aggregate source for B, is two-treatment
# data: one intercept per treatment, A1 and A2 pooled, and a message that
# says so. A1 and A2 as separate sources are data of the second shape: one
# intercept per study under the default intercepts = "study".

.routing_frame <- function(study, n, shift = 0) {
  i <- seq_len(n)
  data.frame(trt = "A", study = study,
             y = rep(c(0, 1, 1, 0, 1), length.out = n),
             x1 = round(shift + sin(1.7 * i) * 1.2, 2),
             x2 = rep(c(0, 1, 1, 0, 0, 1, 0), length.out = n),
             stringsAsFactors = FALSE)
}

.routing_ipd <- function(df) {
  set_ipd(df, "trt", "y", c("x1", "x2"), study = "study")
}

.routing_data <- function(split) {
  a1 <- .routing_frame("A1", 30)
  a2 <- .routing_frame("A2", 20, shift = 0.3)
  b <- .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30))
  dat <- if (split) {
    combine_data(ipd = list(.routing_ipd(a1), .routing_ipd(a2)),
                 agd = list(b))
  } else {
    combine_data(.routing_ipd(rbind(a1, a2)), b)
  }
  d <- .net_distr()
  .net_integrate(dat, x1 = d$x1, x2 = d$x2)
}

.routing_fit <- function(dat, env) {
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  messages <- character(0)
  withCallingHandlers(
    mlumr(dat, model = "spfa", chains = 1, iter = 2, warmup = 1,
          seed = 2026, refresh = 0, verbose = TRUE),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  messages
}

.pooled_note <- "holds 2 studies of A \\(A1, A2\\); a two-treatment fit gives them one intercept"

test_that("studies in one source are pooled into one intercept, with a note", {
  env <- new.env()
  messages <- .routing_fit(.routing_data(split = FALSE), env)
  sd <- env$stan_data
  expect_identical(sd$n_mu, 2L)
  expect_identical(as.integer(sd$mu_ipd), rep(1L, 50L))
  expect_identical(as.integer(sd$mu_agd), 2L)
  note <- grepl(.pooled_note, messages)
  expect_identical(sum(note), 1L)
  expect_match(messages[note],
               "Supply each study as its own source in combine_data\\(\\)")
  expect_match(messages[note], "^The patient-level source")
})

test_that("the same studies as separate sources take one intercept each", {
  env <- new.env()
  messages <- .routing_fit(.routing_data(split = TRUE), env)
  sd <- env$stan_data
  expect_identical(sd$n_mu, 3L)
  expect_identical(as.integer(sd$trt_of_mu), c(1L, 1L, 2L))
  expect_identical(as.integer(sd$mu_ipd), c(rep(1L, 30L), rep(2L, 20L)))
  expect_identical(as.integer(sd$mu_agd), 3L)
  expect_false(any(grepl("two-treatment fit gives them one intercept",
                         messages)))
})

test_that("one study per source gives no note, and verbose = FALSE none", {
  env <- new.env()
  d <- .net_distr()
  messages <- .routing_fit(.net_integrate(.net_classic(), x1 = d$x1,
                                          x2 = d$x2), env)
  expect_identical(env$stan_data$n_mu, 2L)
  expect_false(any(grepl("one intercept", messages)))
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_no_message(.several_fit(.routing_data(split = FALSE), model = "spfa"))
})
