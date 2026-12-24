# Two-treatment fits stay as they are: the objects combine_data() and
# add_integration() return, the Stan data each program is sent, the names the
# program reports and the fit stores, and the fit metadata later code reads.
# What is compared, and when the references may be regenerated, is described
# at the top of helper-two-treatment-captures.R.

test_that("every captured case has a frozen reference and the reverse", {
  cases <- .two_treatment_capture_cases()
  for (group in .two_treatment_capture_groups) {
    frozen <- .read_two_treatment_captures(group)
    now <- names(cases)[vapply(cases, function(x) x$group == group,
                               logical(1))]
    expect_identical(sort(now), sort(names(frozen)), label = group)
  }
})

test_that("combine_data() and add_integration() return the frozen objects", {
  frozen <- .read_two_treatment_captures("data")
  now <- .two_treatment_capture_data()
  expect_identical(sort(names(now)), sort(names(frozen)))
  for (id in names(frozen)) {
    expect_frozen(now[[id]]$combined, frozen[[id]]$combined,
                  paste0(id, ": combine_data()"))
    expect_frozen(now[[id]]$integrated, frozen[[id]]$integrated,
                  paste0(id, ": add_integration()"))
  }
})

expect_frozen_fits <- function(group) {
  frozen <- .read_two_treatment_captures(group)
  data <- .two_treatment_capture_data()
  cases <- .two_treatment_capture_cases()
  for (id in intersect(names(frozen), names(cases))) {
    case <- cases[[id]]
    was <- frozen[[id]]
    # A default prior records the version of the package that set it, which is
    # the running one and not the one the references were made with.
    was$metadata$priors[] <- lapply(was$metadata$priors, function(prior) {
      if (is.list(prior) && !is.null(prior$version)) {
        prior$version <- as.character(utils::packageVersion("mlumr"))
      }
      prior
    })
    now <- .two_treatment_capture_fit(data[[case$data]]$integrated, case$args)
    expect_identical(now$program, was$program, label = paste0(id, ": program"))
    expect_frozen(.qr_sign_convention(now$sampler_data),
                  .qr_sign_convention(was$sampler_data),
                  paste0(id, ": Stan data"))
    expect_frozen(now$fit_stan_data_attributes, was$fit_stan_data_attributes,
                  paste0(id, ": attributes of the Stan data kept on the fit"))
    kept <- now$fit$stan_data
    attributes(kept) <- list(names = names(kept))
    kept[.two_treatment_not_frozen] <- NULL
    expect_frozen(.qr_sign_convention(kept),
                  .qr_sign_convention(was$sampler_data),
                  paste0(id, ": Stan data kept on the fit"))
    expect_frozen(now$metadata, was$metadata, paste0(id, ": fit metadata"))
    named <- now[c("program_variables", "stored_variables",
                   "summary_variables")]
    expect_identical(
      unlist(lapply(named, function(v) v[duplicated(v)]), use.names = FALSE),
      character(), label = paste0(id, ": names that occur twice")
    )
    expect_frozen_names(now$program_variables, was$program_variables,
                        paste0(id, ": variables the program reports"))
    expect_frozen_names(now$stored_variables, was$stored_variables,
                        paste0(id, ": variables the fit stores"))
    expect_frozen_names(now$summary_variables, was$summary_variables,
                        paste0(id, ": variables in the fit summary"))
  }
}

test_that("binary fits are frozen", {
  expect_frozen_fits("binomial")
})

test_that("normal fits are frozen", {
  expect_frozen_fits("normal")
})

test_that("Poisson and negative binomial fits are frozen", {
  expect_frozen_fits("count")
})

test_that("survival fits are frozen", {
  expect_frozen_fits("survival")
})
