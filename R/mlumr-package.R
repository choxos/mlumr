#' mlumr: Multilevel Unanchored Meta-Regression for Indirect Treatment
#' Comparisons
#'
#' Bayesian multilevel unanchored meta-regression (ML-UMR) for population-
#' adjusted indirect comparisons of two or more treatments studied in single
#' arms, from individual patient data (IPD) on some and aggregate data (AgD)
#' on others. Two model variants are provided: a shared-prognostic-factor
#' (SPFA) model and a relaxed-SPFA model that allows treatment-specific
#' covariate coefficients. Supports binary (binomial), continuous (normal),
#' count (Poisson or negative binomial), ordered categorical, and
#' time-to-event (survival) outcomes, each with
#' appropriate link functions. Frequentist outcome regression (Simulated
#' Treatment Comparison) and a naive unadjusted benchmark are included for
#' side-by-side comparison.
#'
#' @section Typical workflow:
#' \enumerate{
#'   \item [set_ipd()]: declare the individual patient data and its
#'     covariates.
#'   \item [set_agd()], or [set_agd_surv()] for survival outcomes: declare the
#'     aggregate data.
#'   \item [combine_data()]: join the sources into an `mlumr_data` object.
#'   \item [add_integration()]: build the Gaussian-copula QMC
#'     integration points used to marginalize over the AgD covariate
#'     distribution.
#'   \item [mlumr()]: fit the Bayesian ML-UMR model (SPFA or relaxed).
#'   \item [prior_summary()], [check_integration()], [check_diagnostics()],
#'     [check_resolution()]: check the model before inferring from it.
#'   \item [predict()][predict.mlumr_fit()], [marginal_effects()],
#'     [conditional_effects()], [conditional_predict()]: extract
#'     population-level and profile-specific quantities.
#'   \item [calculate_dic()], [calculate_loo()], [calculate_waic()],
#'     [compare_models()]: compare SPFA vs relaxed or competing
#'     specifications.
#'   \item [prior_sensitivity()]: examine robustness over specified prior
#'     choices.
#' }
#'
#' @section Priors:
#' The prior constructors [prior_normal()], [prior_student_t()],
#' [prior_cauchy()], and [prior_exponential()] all plug into [mlumr()] via
#' `prior_intercept`, `prior_beta`, and (normal family only) `prior_sigma`.
#' [prior_lognormal()] and [prior_log_student_t()] are for the positive
#' parameters, and [prior_flat()] for intercepts, treatment differences and
#' coefficients that the data determine on their own.
#' `prior_aux` is the prior of the parametric survival shape or scale
#' parameter(s) (Weibull/Gompertz shape, log-normal sdlog, generalized gamma
#' shapes; see [default_prior_aux()]), of the negative binomial dispersion
#' ([default_prior_dispersion()]) or of the gaps between ordered cut points;
#' `prior_smooth` is that of the M-spline / piecewise-exponential baseline
#' smoothing standard deviation ([default_prior_smooth()]), and `prior_aux_reg`
#' and `prior_aux_reg_smooth` those of a shape regression. Hierarchical
#' intercepts add `prior_trt` and `prior_het`, which has no default.
#' The package defaults are generic starting values;
#' calibrate them using prior predictive checks and subject-matter knowledge.
#'
#' @section Quiet mode:
#' Set `options(mlumr.quiet = TRUE)` to suppress the package startup banner in
#' scripted sessions (in addition to the standard
#' `suppressPackageStartupMessages()`).
#'
#' @section Alternative methods:
#' For two treatments, [stc()] performs G-computation by fitting a one-arm
#' outcome model and standardizing index-treatment
#' predictions to the comparator population before contrasting them with the
#' observed comparator outcome there. It does not standardize to the index
#' population. With several treatments or studies it models every arm with
#' patient-level data and standardizes to the study populations named in
#' `population`. [naive()] computes an unadjusted contrast between the observed
#' studies, so it does not have a single common target
#' population. Both consume the same `mlumr_data` object as [mlumr()], but their
#' estimands must be interpreted before numerical results are compared.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib mlumr, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstantools rstan_config
#' @importFrom survival is.Surv
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom stats as.formula binomial coef complete.cases cor dbinom glm
#' @importFrom stats pbinom plogis predict qbinom qlogis qnorm quantile sd
#' @importFrom stats setNames var vcov weighted.mean
## usethis namespace: end
NULL
