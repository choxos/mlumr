#' Family metadata registry
#'
#' Family-specific Stan model names, AgD weighting, prediction-variable
#' prefixes, and supported links and effect measures, looked up by every
#' family branch in the R code.
#'
#' Fields:
#' \describe{
#'   \item{`stan_prefix`}{Prefix for the Stan model name (the full name
#'     is `<stan_prefix>_{spfa,relaxed}`).}
#'   \item{`general_layout`}{`TRUE` when one Stan program, named
#'     `<stan_prefix>`, fits both models through the coefficient layout of
#'     `.mlumr_general_layout()`: any number of intercepts and slope groups,
#'     with the generated quantities indexed by intercept and population.}
#'   \item{`program_estimands`}{For a `general_layout` family, the program's
#'     matrices of standardized predictions, `[intercept, population]`, named
#'     by the stem a two-treatment fit stores each under
#'     (`<stem>_<treatment>_<population>`). The response scale comes first.}
#'   \item{`predict_prefix`}{Column prefix for generated-quantity variables
#'     in [predict.mlumr_fit()] (e.g. `"p"`, `"y"`, `"rate"`).}
#'   \item{`link_default`}{The default link when the user passes
#'     `link = NULL`.}
#'   \item{`links`}{Vector of supported links. Should match the branches
#'     in [check_link()].}
#'   \item{`effect_measures`}{Supported values of the `effect` argument in
#'     [marginal_effects()] (excluding `"all"`). For `"survival"` the scalar
#'     contrast is chosen per fit by `.surv_scalar_effect_name()`; `"hr"`
#'     stands for it here.}
#'   \item{`marginal_effect_vars`}{Generated-quantity column names for each
#'     effect measure, per population. Expanded in [marginal_effects()].}
#'   \item{`comp_weight_field`}{The Stan-data field the comparator-population
#'     marginal predictions are weighted by, which must match the field the
#'     family's `generated quantities` block uses: `n_agd` (binomial),
#'     `agd_target_weight` (poisson and negbinomial), `agd_weight` (normal),
#'     `n_agd` (ordered, the patients of each row) and `NULL` for survival.
#'     `agd_target_weight` holds the rows' patients or their exposures, as `rate_row_weights` of [set_agd()]
#'     declares (`.rate_target_weights()`), and for binary rows fitted
#'     with counts their patients or `n * t`; the binomial program reads it
#'     for its Poisson rows, and those rows' weights are read from it
#'     whichever family the fit has. `.fit_row_target_weights()` gives the
#'     order in which the fields are read, the `E_agd` of a fit made before
#'     `agd_target_weight` existed included.}
#' }
#'
#' @noRd
family_config <- list(
  binomial = list(
    stan_prefix          = "mlumr_binary",
    general_layout       = TRUE,
    program_estimands    = c(p_pop = "p", log_p_pop = "log_p",
                             log_q_pop = "log_q"),
    predict_prefix       = "p",
    link_default         = "logit",
    links                = c("logit", "probit", "cloglog"),
    effect_measures      = c("lor", "rd", "rr"),
    marginal_effect_vars = list(
      lor = c("lor_index", "lor_comparator"),
      rd  = c("rd_index",  "rd_comparator"),
      rr  = c("rr_index",  "rr_comparator")
    ),
    comp_weight_field    = "n_agd"
  ),
  normal = list(
    stan_prefix          = "mlumr_normal",
    general_layout       = TRUE,
    program_estimands    = c(y_pop = "y", link_y_pop = "link_y"),
    predict_prefix       = "y",
    link_default         = "identity",
    links                = c("identity", "log"),
    # `smd` is formed in marginal_effects() from the `md` draws and an outcome
    # SD computed in R, so it has no draw column and no entry below.
    effect_measures      = c("md", "smd"),
    marginal_effect_vars = list(
      md = c("delta_index", "delta_comparator")
    ),
    # The normal Stan models weight the comparator-population marginal by
    # `agd_weight` (outcome_n, required for a population of several rows, or
    # one for a row that is a population of its own), so every marginal path
    # must use the same target weights.
    comp_weight_field    = "agd_weight"
  ),
  poisson = list(
    stan_prefix          = "mlumr_poisson",
    general_layout       = TRUE,
    program_estimands    = c(rate_pop = "rate", log_rate_pop = "log_rate"),
    predict_prefix       = "rate",
    link_default         = "log",
    links                = c("log"),
    effect_measures      = c("rr"),
    marginal_effect_vars = list(
      rr = c("delta_index", "delta_comparator")
    ),
    comp_weight_field    = "agd_target_weight"
  ),
  # The count program again, with its negative binomial likelihood. The mean
  # structure, the estimands and their names are those of the Poisson family.
  negbinomial = list(
    stan_prefix          = "mlumr_poisson",
    general_layout       = TRUE,
    program_estimands    = c(rate_pop = "rate", log_rate_pop = "log_rate"),
    predict_prefix       = "rate",
    link_default         = "log",
    links                = c("log"),
    effect_measures      = c("rr"),
    marginal_effect_vars = list(
      rr = c("delta_index", "delta_comparator")
    ),
    comp_weight_field    = "agd_target_weight"
  ),
  # Ordered categorical outcomes: one program for every layout. The program
  # reports the log category probabilities and their tails by intercept and
  # population, which R/ordered_estimands.R reads: the log odds ratio, risk
  # difference and risk ratio at each cut, and the risk difference of each
  # category.
  ordered = list(
    stan_prefix          = "mlumr_ordered",
    general_layout       = TRUE,
    program_estimands    = c(log_mass_pop = "log_mass",
                             log_exceed_pop = "log_exceed",
                             log_below_pop = "log_below"),
    predict_prefix       = "p",
    link_default         = "logit",
    links                = c("logit", "probit", "cloglog"),
    effect_measures      = c("lor", "rd", "rr", "rd_category"),
    marginal_effect_vars = list(),
    comp_weight_field    = "n_agd"
  ),
  survival = list(
    # NB stan_prefix is overridden to "mlumr_survival_mspline" in mlumr() for
    # the flexible-baseline distributions ("mspline", "pexp"); see
    # .survival_distribution_info().
    stan_prefix          = "mlumr_survival",
    general_layout       = TRUE,
    # Each also indexed by prediction time, except the RMST.
    program_estimands    = c(surv_pop = "surv", haz_pop = "haz",
                             cumhaz_pop = "cumhaz", rmst_pop = "rmst"),
    predict_prefix       = "surv",
    link_default         = "log",
    links                = c("log"),
    # `delta_*` is a log HR or log time ratio, exponentiated by
    # marginal_effects(); `rmstr` is formed there from the rmst_* draws.
    effect_measures      = c("hr", "rmstd", "rmstr"),
    # `rmstr` has no draw column of its own, so it has no entry here.
    marginal_effect_vars = list(
      hr    = c("delta_index", "delta_comparator"),
      rmstd = c("rmst_diff_index", "rmst_diff_comparator")
    ),
    comp_weight_field    = NULL
  )
)

#' Lookup helper for the family registry
#' @noRd
get_family_config <- function(family) {
  if (!is.character(family) || length(family) != 1L) {
    stop("`family` must be a single string", call. = FALSE)
  }
  cfg <- family_config[[family]]
  if (is.null(cfg)) {
    stop(sprintf("Unknown family '%s'. Supported: %s.",
                 family, paste(names(family_config), collapse = ", ")),
         call. = FALSE)
  }
  cfg
}

#' Is the outcome an event count over an exposure?
#'
#' The Poisson and negative binomial families share the count program, the log
#' link and the rate estimands; they differ in the likelihood only.
#' @noRd
.is_count_family <- function(family) {
  family %in% c("poisson", "negbinomial")
}
