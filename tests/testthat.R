library(testthat)
library(mlumr)

# CRAN gives a whole check a few minutes, and the suite takes far longer. The
# files below take seconds together and cover the data functions, every
# outcome family and the functions that read a fit. The whole suite runs with
# NOT_CRAN=true, and its tests that do not sample also with
# MLUMR_ALL_TESTS=true, which the scheduled checks on every platform set.
quick <- c(
  "copula-integration-exact", "count-row-likelihoods", "data-tables",
  "data_setup", "diagnostics", "general-layout", "identification",
  "integration", "integration-network", "layout", "link_functions",
  "loo_waic", "mlumr", "mlumr-validation", "naive", "ordered-data",
  "ordered-fit", "predict", "prior_sensitivity", "priors",
  "several-treatments-fit", "stc", "stc-separation-and-control", "strata",
  "subgroup-joint-declaration", "survival-data", "survival-fit",
  "survival-likelihood", "survival-predict", "utils"
)
all_tests <- "true" %in% Sys.getenv(c("NOT_CRAN", "MLUMR_ALL_TESTS"))

test_check("mlumr", filter = if (!all_tests) {
  paste0("^(", paste(quick, collapse = "|"), ")$")
})
