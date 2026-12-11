# The Stan data mlumr() sends for data with more than two treatments or
# studies, against the six network cases of the parity gate's case builder
# (tests/parity/build-layout-cases.R), which assembles them from the layout
# functions directly and which the gate checks against the compiled programs.
# Every field the builder sets is compared, except a named set: the outcomes
# (the builder draws synthetic ones), the slope priors (the builder gives each
# slope parameter its own prior, which `prior_beta` cannot express) and the
# effects and slope differences the builder appends (this layout reports
# none; mlumr() sends zero of each). Prior fields the programs do not read
# (the df of a normal prior, the location of an exponential one, and the
# hierarchical priors of a fit without hierarchical intercepts) are compared
# as the programs read them.

.parity_builder <- function() {
  path <- testthat::test_path("..", "parity", "build-layout-cases.R")
  if (!file.exists(path)) testthat::skip("tests/parity is not in this build")
  env <- new.env(parent = asNamespace("mlumr"))
  env$ns <- asNamespace("mlumr")
  env$cases <- list()
  env$family <- "binomial"
  # Only the builder's definitions are evaluated: its top level writes a file.
  keep <- c("strata_families", "base_family", "links", "design",
            "outcome_fields", "strata_fields", "homogeneous_fallback",
            "hierarchical_fields",
            "network_cache", "network_data", "slope_class_k", "build_network")
  for (e in parse(path, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
          as.character(e[[2L]]) %in% keep) {
      eval(e, env)
    }
  }
  missing <- setdiff(keep, ls(env))
  if (length(missing)) {
    stop("The case builder no longer defines: ", paste(missing, collapse = ", "))
  }
  env
}

# The six network cases, with the arguments mlumr() takes for each.
.parity_cases <- list(
  net_partial_relax = list(link = "logit", model = "relaxed", relax = "x1"),
  net_slope_class_qr = list(link = "cloglog", model = "relaxed",
                            slope_class = TRUE, intercepts = "treatment",
                            qr = TRUE),
  net_class_partial = list(link = "logit", model = "relaxed", relax = "x1",
                           slope_class = TRUE),
  net_hier_spfa = list(link = "logit", model = "spfa",
                       intercepts = "hierarchical", student = TRUE,
                       het_dist = 1L),
  net_hier_partial_relax_qr = list(link = "logit", model = "relaxed",
                                   relax = "x1", intercepts = "hierarchical",
                                   qr = TRUE, het_dist = 0L),
  net_hier_class = list(link = "logit", model = "relaxed", slope_class = TRUE,
                        intercepts = "hierarchical", het_dist = 2L)
)

# The priors the builder writes, as mlumr() arguments.
.parity_het <- function(het_dist) {
  switch(as.character(het_dist),
         "0" = prior_normal(0.2, 0.8),
         "1" = prior_student_t(df = 3, mean = 0.2, sd = 0.8),
         "2" = prior_exponential(1 / 0.8))
}

# The prior fields as the programs read them.
.parity_as_read <- function(d) {
  hier <- c("prior_trt_mean", "prior_trt_sd", "prior_trt_dist", "prior_trt_df",
            "prior_het_location", "prior_het_scale", "prior_het_dist",
            "prior_het_df")
  if (d$hierarchical == 0L) d[hier] <- NA
  for (p in c("prior_intercept", "prior_trt", "prior_het")) {
    dist <- d[[paste0(p, "_dist")]]
    if (!is.na(dist) && dist != 1L) d[[paste0(p, "_df")]] <- NA
  }
  if (!is.na(d$prior_het_dist) && d$prior_het_dist == 2L) {
    d$prior_het_location <- NA
  }
  d
}

.parity_not_compared <- c(
  "y_ipd", "n_agd", "r_agd",
  "prior_slope_mean", "prior_slope_sd", "prior_slope_dist", "prior_slope_df",
  "n_effect", "effect_mu", "effect_ref", "effect_pop",
  "n_delta", "delta_slope", "delta_ref"
)

test_that("mlumr() sends the network cases of the parity gate field by field", {
  builder <- .parity_builder()
  withr::local_preserve_seed()
  dat <- builder$network_data()
  for (id in names(.parity_cases)) {
    spec <- .parity_cases[[id]]
    slope_class <- if (isTRUE(spec$slope_class)) builder$slope_class_k
    builder$build_network(id, spec$link, spec$model, relax = spec$relax,
                          slope_class = slope_class,
                          intercepts = spec$intercepts %||% "study",
                          qr = isTRUE(spec$qr), student = isTRUE(spec$student),
                          het_dist = spec$het_dist)
    want <- builder$cases[[id]]$data

    student <- isTRUE(spec$student)
    hier <- identical(spec$intercepts, "hierarchical")
    sent <- NULL
    local_mocked_bindings(
      .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
        sent <<- stan_data
        .capture_backend_result(.program_variable_names(model_name, stan_data))
      },
      .package = "mlumr"
    )
    mlumr(dat, model = spec$model, link = spec$link, relax = spec$relax,
          slope_class = slope_class, intercepts = spec$intercepts,
          qr = isTRUE(spec$qr), center = FALSE,
          prior_intercept = if (student) prior_student_t(4, 0.1, 4) else
            prior_normal(0.1, 4),
          prior_trt = if (hier) {
            if (student) prior_student_t(4, 0.4, 1.5) else prior_normal(0.4, 1.5)
          },
          prior_het = if (hier) .parity_het(spec$het_dist),
          chains = 1, iter = 2, warmup = 1, seed = 2026, refresh = 0,
          verbose = FALSE)

    expect_true(all(.parity_not_compared %in% names(want)), label = id)
    compared <- setdiff(names(want), .parity_not_compared)
    expect_true(all(compared %in% names(sent)), label = id)
    want <- .parity_as_read(want)
    got <- .parity_as_read(sent)
    for (field in compared) {
      expect_equal(unname(got[[field]]), unname(want[[field]]),
                   tolerance = 1e-12,
                   label = sprintf("%s: `%s` sent", id, field),
                   expected.label = "the builder's")
    }
    expect_identical(c(sent$n_effect, sent$n_delta), c(0L, 0L), label = id)
    expect_identical(dim(sent$prior_slope_mean), dim(want$prior_slope_mean),
                     label = id)
  }
})
