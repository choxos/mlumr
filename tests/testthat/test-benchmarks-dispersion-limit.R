# Where naive() and stc() cannot estimate a negative binomial dispersion,
# the standard errors that need it are NA and the result gives beside them
# the standard errors at the Poisson limit, without the variation the
# dispersion adds: lower bounds. The Poisson limit is checked against the
# same data declared Poisson, whose standard errors are the Poisson ones.

# Two treatments: patients of `ipd_family` beside rows of `agd_family`.
.dl_two <- function(ipd_family, agd_family, frames = .sim_exponential()) {
  .mixed_data(ipd_family, agd_family, frames = frames)
}

# Three treatments: two patient-level arms and one aggregate arm.
.dl_three <- function(ipd_family, agd_family, zero = FALSE) {
  fr <- .sim_exponential()
  ipd <- lapply(c("A", "B"), function(trt) {
    d <- fr$ipd
    d$trt <- trt
    d$study <- paste0("S", trt)
    if (trt == "B") d$x1 <- d$x1 + 0.2
    if (zero) d$count <- 0L
    set_ipd(d, "trt", "count", "x1", family = ipd_family, study = "study",
            exposure = "pyears")
  })
  a <- fr$agd
  a$trt <- "C"
  a$study <- "SC"
  agd <- set_agd(a, "trt", family = agd_family, outcome_r = "r_count",
                 outcome_n = if (agd_family == "negbinomial") "n",
                 outcome_E = "pyears", cov_means = "x1_mean",
                 cov_sds = "x1_sd", study = "study")
  add_integration(combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
}

test_that("two treatments give the Poisson-limit SE beside the NA", {
  # Poisson patients beside negative binomial rows.
  nb <- suppressWarnings(naive(.dl_two("poisson", "negbinomial")))
  po <- naive(.dl_two("poisson", "poisson"))
  expect_true(is.na(nb$se))
  expect_identical(nb$se_poisson_limit, po$se)
  expect_identical(nb$rd_se_poisson_limit, po$rd_se)
  expect_identical(nb$estimate, po$estimate)
  out <- utils::capture.output(print(nb))
  expect_true(any(grepl("Poisson-limit SE of the log rate ratio", out)))
  expect_true(any(grepl("a lower bound", out)))
  s_nb <- suppressWarnings(stc(.dl_two("poisson", "negbinomial")))
  s_po <- stc(.dl_two("poisson", "poisson"))
  expect_true(is.na(s_nb$se))
  expect_equal(s_nb$se_poisson_limit, s_po$se, tolerance = 1e-12)
  expect_equal(s_nb$rd_se_poisson_limit, s_po$rd_se, tolerance = 1e-12)
  # Negative binomial patients with no events: the dispersion is not
  # estimated, and the limit is the Poisson standard error with the
  # continuity-corrected count: sqrt(1 / 0.5 + 1 / R).
  fr <- .sim_exponential()
  fr$ipd$count <- 0L
  zero <- suppressWarnings(naive(.dl_two("negbinomial", "poisson", fr)))
  expect_true(is.na(zero$se))
  expect_equal(zero$se_poisson_limit, sqrt(1 / 0.5 + 1 / fr$agd$r_count),
               tolerance = 1e-12)
  # Where the dispersion is estimated there is no limit to report.
  expect_null(naive(.dl_two("negbinomial", "poisson"))$se_poisson_limit)
  expect_null(stc(.dl_two("negbinomial", "negbinomial"))$se_poisson_limit)
})

test_that("tables give the Poisson-limit SE in the rows whose SE is NA", {
  for (zero in c(FALSE, TRUE)) {
    fams <- if (zero) c("negbinomial", "poisson") else
      c("poisson", "negbinomial")
    nb_dat <- .dl_three(fams[[1L]], fams[[2L]], zero = zero)
    po_dat <- .dl_three("poisson", "poisson", zero = zero)
    calls <- list(naive = function(d) naive(d),
                  stc = function(d) stc(d, population = "SC"))
    for (nm in names(calls)) {
      if (zero && nm == "stc") next
      nb <- suppressWarnings(calls[[nm]](nb_dat))
      po <- calls[[nm]](po_dat)
      need <- is.na(nb$se) & !is.na(po$se)
      expect_true(any(need), info = nm)
      expect_equal(nb$se_poisson_limit[need], po$se[need],
                   tolerance = 1e-12, info = nm)
      expect_true(all(is.na(nb$se_poisson_limit[!is.na(nb$se)])))
      withr::local_options(width = 250)
      out <- utils::capture.output(print(nb))
      # The column, beside the interval, and the line that explains it.
      expect_true(any(grepl("upper .*se_poisson_limit", out)), info = nm)
      expect_true(any(grepl("a lower bound", out)), info = nm)
    }
  }
  # Data whose dispersion is estimated have no such column.
  expect_null(naive(.sim_several("negbinomial")$data)$se_poisson_limit)
})

test_that("the Poisson-limit SE pools as the Poisson SE of the same data", {
  mi_of <- function(dat, shifts) {
    dats <- lapply(shifts, function(s) {
      d <- dat
      d$ipd$data$x1 <- d$ipd$data$x1 + s
      d
    })
    structure(list(imputations = dats, m = length(dats), family = dat$family,
                   covariates = dat$covariates,
                   index_treatment = dat$index_treatment,
                   comparator_treatment = dat$comparator_treatment,
                   has_integration = FALSE),
              class = "mlumr_mi_data")
  }
  shifts <- c(0, 0.2, -0.1)
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  # Two treatments: stc() moves with the imputations.
  nb <- quiet(stc(mi_of(.dl_two("poisson", "negbinomial"), shifts)))
  po <- quiet(stc(mi_of(.dl_two("poisson", "poisson"), shifts)))
  expect_true(is.na(nb$se))
  expect_equal(nb$estimate, po$estimate, tolerance = 1e-12)
  expect_equal(nb$se_poisson_limit, po$se, tolerance = 1e-12)
  expect_equal(nb$rd_se_poisson_limit, po$rd_se, tolerance = 1e-12)
  # Several treatments.
  nb3 <- quiet(stc(mi_of(.dl_three("poisson", "negbinomial"), shifts),
                   population = "SC"))
  po3 <- quiet(stc(mi_of(.dl_three("poisson", "poisson"), shifts),
                   population = "SC"))
  need <- is.na(nb3$se) & !is.na(po3$se)
  expect_true(any(need))
  expect_equal(nb3$se_poisson_limit[need], po3$se[need], tolerance = 1e-12)
  expect_true(all(is.na(nb3$se_poisson_limit[!is.na(nb3$se)])))
  expect_false("se_poisson_limit" %in% attr(nb3, "mi")$unpooled)
})
