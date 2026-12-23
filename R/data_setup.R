#' Set up individual patient data (IPD)
#'
#' Prepare IPD from the index treatment for an unanchored indirect comparison.
#' One data frame may also hold several treatments, as arms of one or more
#' studies; [combine_data()] then builds the treatment, study and arm tables.
#'
#' @param data Data frame containing IPD; or multiply imputed IPD, as
#'   [imputations()] or a `mids` object from mice, which every later step
#'   (and [mlumr()], [naive()] and [stc()]) handles imputation by imputation.
#'   One imputation gives exactly the result for that data frame.
#' @param treatment Column name for treatment variable. With more than one
#'   treatment, `study` is required: an arm is one treatment in one study.
#'   Missing or empty labels are refused.
#' @param outcome Column name for outcome variable. For `family = "binomial"`,
#'   must be binary (0/1). For `family = "normal"`, any numeric. For
#'   `family = "poisson"` and `family = "negbinomial"`, non-negative integer
#'   counts. For `family = "ordered"`, the category of each patient: a value
#'   of `categories`, or an ordered factor. Not used (leave `NULL`) for
#'   `family = "survival"`, which uses `Surv`/`time`/`status` instead.
#' @param covariates Character vector of covariate column names. `NULL`, the
#'   default, or `character(0)` declares none: [mlumr()] then fits an
#'   unadjusted comparison.
#' @param family Outcome family: `"binomial"`, `"normal"`, `"poisson"`,
#'   `"negbinomial"` (counts with more variation than the Poisson allows; see
#'   the details of [set_agd()]), `"survival"` (time-to-event), or
#'   `"ordered"` (ordered categories; see "Ordered categorical outcomes" in
#'   [set_agd()]). An argument that names an outcome column the family does
#'   not read is refused.
#' @param exposure Column name for exposure/time-at-risk (required when
#'   `family` is `"poisson"` or `"negbinomial"`)
#' @param study Column name for study identifier (optional; required when
#'   `data` holds more than one treatment). Missing or empty labels are
#'   refused.
#' @param Surv For `family = "survival"`, an optional [survival::Surv()] object
#'   describing the outcome (use for left/interval censoring or delayed entry).
#' @param time,status,entry_time For `family = "survival"`, character column
#'   names as an alternative to `Surv` (right-censoring with status `0`/`1`,
#'   plus optional delayed entry). Times of class `difftime` are read in the
#'   unit of `time`, and [combine_data()] refuses sources whose times are in
#'   different units, or in a unit in one source and plain numbers in another.
#' @param follow_up For `family = "binomial"` only: column name of each
#'   patient's follow-up time, the time by which the outcome records whether
#'   the event happened. Required when the aggregate data are counts over
#'   person-time (`family = "poisson"` in [set_agd()]) and refused otherwise;
#'   see "Binary and count data together" in [combine_data()]. Positive and
#'   finite, in the time unit of the aggregate exposures.
#' @param categories For `family = "ordered"` only: the categories of the
#'   outcome, from lowest to highest, as text labels or finite numbers in
#'   that order. With an ordered factor `outcome` it may be left `NULL`, and
#'   the factor's levels are taken; any other outcome needs it. Numeric
#'   labels are stored as text with 15 significant digits in fixed notation
#'   and no trailing zeros (`formatC(x, digits = 15, format = "fg")`), and a
#'   numeric value of `outcome` matches a label when their texts are equal:
#'   `0.5` matches `0.5`, and `1.50` matches `1.5`. Numeric labels not in
#'   increasing order are kept in the order given, which is the order of the
#'   outcome, with a warning. A value of `outcome` outside `categories` is
#'   refused, naming the rows that hold it; a missing value is a missing
#'   outcome.
#'
#' @return An object of class `mlumr_ipd`. Its `$data` holds the treatment,
#'   study and outcome columns under internal names beginning with a dot,
#'   and the covariates under their own names, so a covariate cannot be
#'   named as an internal column. Treatment and study labels are stored
#'   as character, whatever the class of their columns: a factor or numeric
#'   label enters as the text it prints as, and its level order plays no
#'   part. A column of class `integer64` is read as the doubles it converts
#'   to, and one that only labels studies or treatments as its digits. For
#'   `family = "ordered"`, the outcome is stored as the position of each
#'   patient's category in `categories` (1 for the lowest), the categories
#'   are kept as `categories`, and `category_counts` counts the patients in
#'   each.
#' @export
#'
#' @examples
#' \dontrun{
#' # Binary outcome
#' ipd <- set_ipd(
#'   data = trial_a,
#'   treatment = "trt",
#'   outcome = "response",
#'   covariates = c("age", "sex")
#' )
#'
#' # Continuous outcome
#' ipd <- set_ipd(
#'   data = trial_a,
#'   treatment = "trt",
#'   outcome = "score",
#'   covariates = c("age", "sex"),
#'   family = "normal"
#' )
#'
#' # Count outcome with exposure
#' ipd <- set_ipd(
#'   data = trial_a,
#'   treatment = "trt",
#'   outcome = "events",
#'   covariates = c("age", "sex"),
#'   family = "poisson",
#'   exposure = "person_years"
#' )
#' }
set_ipd <- function(data, treatment, outcome = NULL, covariates = NULL,
                    family = c("binomial", "normal", "poisson", "negbinomial",
                               "survival", "ordered"),
                    exposure = NULL, study = NULL,
                    Surv = NULL, time = NULL, status = NULL, entry_time = NULL,
                    follow_up = NULL, categories = NULL) {

  family <- match.arg(family)
  .validate_follow_up_family(follow_up, family)
  .ordered_args_family(family, categories, FALSE)
  .refuse_unread_args(
    family,
    given = list(outcome = outcome, exposure = exposure, Surv = Surv,
                 time = time, status = status, entry_time = entry_time),
    read = switch(family,
      survival = c("Surv", "time", "status", "entry_time"),
      poisson = , negbinomial = c("outcome", "exposure"),
      "outcome"
    )
  )

  if (inherits(data, c("mids", "mlumr_imputations"))) {
    return(.set_ipd_imputations(imputations(data), treatment, outcome,
                                covariates, family, exposure, study, Surv,
                                time, status, entry_time, follow_up,
                                categories))
  }
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame, or imputed data from imputations() ",
         "or a `mids` object from mice", call. = FALSE)
  }
  data <- .as_double_columns(data, c(outcome, covariates, exposure,
                                     follow_up, time, status, entry_time))
  covariates <- .model_covariates(covariates, "covariates")

  if (family == "survival") {
    return(.set_ipd_survival(data, treatment, covariates, study,
                             Surv, time, status, entry_time))
  }

  if (is.null(outcome)) {
    stop("`outcome` is required for binomial, normal, poisson, ",
         "negbinomial and ordered families", call. = FALSE)
  }
  .validate_non_empty_data(data, "IPD")

  required_cols <- .ipd_required_columns(treatment, outcome, covariates,
                                         exposure, study, follow_up)

  .check_required_columns(data, required_cols)
  # Before the complete-case filter, which would drop such rows unnamed.
  .require_identity(data[[treatment]], "treatment", treatment)
  if (!is.null(study)) .require_identity(data[[study]], "study", study)
  # The categories, checked on every row as given, so that a refusal names
  # the rows of `data`.
  ordered <- if (family == "ordered") {
    .ordered_ipd_outcome(data[[outcome]], categories)
  }
  if (family != "ordered") .validate_ipd_outcome(data, outcome, family, exposure)
  .validate_reserved_internal_names(covariates, "Covariate name(s)",
                                    .reserved_columns$ipd)
  .validate_ipd_covariates(data, covariates)
  if (family != "ordered") {
    .validate_ipd_finite_columns(data, outcome, exposure, family)
  }
  if (!is.null(follow_up)) {
    .validate_follow_up(data[[follow_up]][!is.na(data[[follow_up]])])
  }

  data <- .drop_missing_rows(data, required_cols)
  .validate_complete_rows_remain(data, "IPD")
  .warn_constant_ipd_covariates(data, covariates)
  .warn_collinear_ipd_covariates(data, covariates)
  .validate_treatment_labels(data, treatment, "IPD", !is.null(study))
  ipd_data <- .standardize_ipd_data(data, treatment, outcome, covariates,
                                    family, exposure, study,
                                    ordered$categories)
  if (!is.null(follow_up)) {
    ipd_data[[".follow_up"]] <- as.numeric(data[[follow_up]])
  }

  out <- c(
    list(
      data = ipd_data,
      n = nrow(ipd_data),
      treatment = unique(ipd_data[[".trt"]]),
      covariates = covariates,
      family = family,
      type = "ipd"
    ),
    if (family == "ordered") list(categories = ordered$categories),
    .ipd_outcome_summary(ipd_data, family, ordered$categories)
  )

  # The follow-up column the caller named: timing is read from the argument,
  # never from a column name.
  if (!is.null(follow_up)) out$follow_up <- follow_up
  class(out) <- c("mlumr_ipd", "list")
  out
}

#' Refuse the outcome arguments a family does not read
#'
#' Such a column would not enter the model, and a missing value in it would
#' still drop its row.
#' @param family The outcome family.
#' @param given The arguments as given, by name; `NULL` for one left out.
#' @param read Names of those the family reads.
#' @noRd
.refuse_unread_args <- function(family, given, read) {
  given <- names(given)[!vapply(given, is.null, logical(1))]
  unread <- setdiff(given, read)
  if (length(unread)) {
    several <- length(unread) > 1L
    stop(sprintf("%s %s not read for %s family; leave %s out.",
                 paste0("`", unread, "`", collapse = " and "),
                 if (several) "are" else "is", family,
                 if (several) "them" else "it"), call. = FALSE)
  }
  invisible(TRUE)
}

#' Required source columns for IPD setup
#' @noRd
.ipd_required_columns <- function(treatment, outcome, covariates,
                                  exposure = NULL, study = NULL,
                                  follow_up = NULL) {
  cols <- c(treatment, outcome, covariates)
  if (!is.null(exposure)) cols <- c(cols, exposure)
  if (!is.null(study)) cols <- c(cols, study)
  c(cols, follow_up)
}

#' `follow_up` is a column name, and only the binomial family reads one
#' @noRd
.validate_follow_up_family <- function(follow_up, family) {
  if (is.null(follow_up)) return(invisible(TRUE))
  if (!is.character(follow_up) || length(follow_up) != 1L || is.na(follow_up)) {
    stop("`follow_up` must be one column name.", call. = FALSE)
  }
  if (family != "binomial") {
    stop("`follow_up` is the follow-up time of binary outcomes and is read ",
         "for family = \"binomial\" only; family = \"", family, "\" does ",
         "not use it.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Follow-up times must be positive and finite
#'
#' They enter the binomial likelihood as `log(follow_up)`, and the Stan
#' programs bound them below at 1e-12, as they do the exposures.
#' @noRd
.validate_follow_up <- function(vals) {
  if (!is.numeric(vals) || anyNA(vals) || any(!is.finite(vals)) ||
        any(vals < .mlumr_min_positive)) {
    stop("`follow_up` must be positive finite numbers of at least 1e-12.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate that required columns are present, each once
#' @noRd
.check_required_columns <- function(data, required_cols) {
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Missing columns in data: %s",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  .refuse_repeated_columns(data, required_cols)
}

#' Refuse a column name that two columns of the data share
#'
#' `[[` reads the first column of a name, so with two columns of one name
#' their order would decide which values are read.
#' @param data A data frame.
#' @param cols The names that are read from it.
#' @param what What to call it in the message.
#' @noRd
.refuse_repeated_columns <- function(data, cols, what = "data") {
  repeated <- intersect(cols, names(data)[duplicated(names(data))])
  if (length(repeated)) {
    stop(sprintf(paste("Several columns of `%s` have the name %s; rename them",
                       "so that each name read from it is one column."),
                 what, paste0("`", repeated, "`", collapse = ", ")),
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate that input data contain at least one row
#' @noRd
.validate_non_empty_data <- function(data, label) {
  if (nrow(data) == 0L) {
    stop(sprintf("%s data must contain at least one row", label),
         call. = FALSE)
  }
  invisible(TRUE)
}

#' The covariate columns of a constructor, `character(0)` for none
#' @noRd
.model_covariates <- function(covariates, arg_name) {
  if (!length(covariates)) return(character(0))
  .validate_required_covariates(covariates, arg_name)
  covariates
}

#' Validate covariate argument shape before column lookup
#' @noRd
.validate_required_covariates <- function(covariates, arg_name) {
  if (!is.character(covariates) || length(covariates) == 0L) {
    stop(sprintf("`%s` must be a non-empty character vector", arg_name),
         call. = FALSE)
  }
  if (any(is.na(covariates)) || any(covariates == "")) {
    stop(sprintf("`%s` must not contain missing or empty names", arg_name),
         call. = FALSE)
  }
  dup_covariates <- unique(covariates[duplicated(covariates)])
  if (length(dup_covariates) > 0L) {
    stop(sprintf("Duplicate covariates: %s",
                 paste(dup_covariates, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate IPD outcome and exposure columns
#' @noRd
.validate_ipd_outcome <- function(data, outcome, family, exposure = NULL) {
  if (family == "binomial") {
    outcome_vals <- data[[outcome]]
    if (!is.numeric(outcome_vals) && !is.logical(outcome_vals)) {
      stop("`outcome` must be numeric or logical 0/1 for binomial family",
           call. = FALSE)
    }
    invalid <- !is.na(outcome_vals) & !(outcome_vals %in% c(0, 1))
    if (any(invalid)) {
      stop("`outcome` must be binary (0/1) for binomial family", call. = FALSE)
    }
  } else if (family == "normal") {
    if (!is.numeric(data[[outcome]])) {
      stop("`outcome` must be numeric for normal family", call. = FALSE)
    }
  } else {
    if (is.null(exposure)) {
      stop("`exposure` is required for ", family, " family", call. = FALSE)
    }
    outcome_vals <- data[[outcome]]
    if (!.is_whole_number_count(outcome_vals, allow_missing = TRUE)) {
      stop("`outcome` must be non-negative integer counts for ", family,
           " family", call. = FALSE)
    }
    exposure_vals <- data[[exposure]]
    # The Stan models declare the exposures `<lower=1e-12>`.
    if (!is.numeric(exposure_vals) ||
          any(exposure_vals < .mlumr_min_positive, na.rm = TRUE)) {
      stop("`exposure` must be positive numeric values of at least 1e-12",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Validate the treatment labels of a data source
#'
#' Several treatments in one data frame are several arms, and an arm is one
#' treatment in one study, so they need a study column to say which rows go
#' together.
#' @param has_study Whether the rows carry a study (or arm) identifier.
#' @noRd
.validate_treatment_labels <- function(data, treatment, label, has_study) {
  # Missing labels were refused by .require_identity().
  trt_vals <- unique(as.character(data[[treatment]]))
  if (length(trt_vals) < 1L) {
    stop(sprintf("%s treatment column '%s' has no values.", label, treatment),
         call. = FALSE)
  }
  if (length(trt_vals) > 1L && !has_study) {
    stop(sprintf(paste0("%s contains several treatments (%s). Supply `study`, ",
                        "the column saying which study each row comes from: ",
                        "an arm is one treatment in one study."),
                 label, paste(trt_vals, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Reject covariate names that a column the package writes would overwrite
#'
#' Covariates keep their names in the data, beside the columns the package
#' writes for that kind of data (an element of `.reserved_columns`), so a
#' covariate of one of those names is refused. The treatment, outcome and
#' other columns are read into the internal columns and not kept under their
#' own names, so they may be named anything. Internal columns are read by exact name (`[[`), so a name that
#' only begins with an internal one is not read in its place. The count
#' columns of ordered rows, `.cat_` and a number, are reserved by pattern.
#' @noRd
.validate_reserved_internal_names <- function(user_names, label, reserved) {
  user_names <- unique(as.character(user_names))
  # The category counts of ordered aggregate rows, `.cat_1`, `.cat_2`, ...,
  # one per category, are reserved by their pattern.
  reserved <- c(reserved, grep(.ordered_cat_pattern, user_names, value = TRUE))
  hit <- user_names[user_names %in% reserved]
  if (length(hit)) {
    msg <- sprintf(paste(
      "%s collide with reserved internal columns: %s. The package writes",
      "columns of these names (%s) beside the covariates. Please rename and",
      "retry."
    ), label, paste(hit, collapse = ", "), paste(reserved, collapse = ", "))
    stop(msg, call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate IPD covariates
#' @noRd
.validate_ipd_covariates <- function(data, covariates) {
  for (cov in covariates) {
    if (!is.numeric(data[[cov]])) {
      stop(sprintf("Covariate '%s' must be numeric", cov), call. = FALSE)
    }
    vals <- data[[cov]][!is.na(data[[cov]])]
    if (any(!is.finite(vals))) {
      stop(sprintf("Covariate '%s' contains non-finite values (Inf, -Inf, or NaN)", cov),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Validate finite IPD outcome and exposure values
#' @noRd
.validate_ipd_finite_columns <- function(data, outcome, exposure, family) {
  outcome_nona <- data[[outcome]][!is.na(data[[outcome]])]
  if (any(!is.finite(outcome_nona))) {
    stop("`outcome` contains non-finite values", call. = FALSE)
  }
  if (.is_count_family(family)) {
    exposure_nona <- data[[exposure]][!is.na(data[[exposure]])]
    if (any(!is.finite(exposure_nona))) {
      stop("`exposure` contains non-finite values", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Drop rows with missing setup inputs
#' @noRd
.drop_missing_rows <- function(data, required_cols) {
  complete <- stats::complete.cases(data[, required_cols])
  if (!all(complete)) {
    n_missing <- sum(!complete)
    warning(sprintf("%d rows with missing values will be excluded", n_missing),
            call. = FALSE)
    data <- data[complete, ]
  }
  data
}

#' Validate that complete-case filtering left rows to analyze
#' @noRd
.validate_complete_rows_remain <- function(data, label) {
  if (nrow(data) == 0L) {
    stop(sprintf("No complete %s rows remain after excluding missing values",
                 label), call. = FALSE)
  }
  invisible(TRUE)
}

#' Warn when IPD covariates have no empirical variation
#' @noRd
.warn_constant_ipd_covariates <- function(data, covariates) {
  constant <- vapply(covariates, function(cov) {
    length(unique(data[[cov]])) <= 1L
  }, logical(1))

  if (any(constant)) {
    warning(
      paste(
        "IPD covariate(s) have zero empirical variation after missing-row",
        "filtering:",
        paste(covariates[constant], collapse = ", "),
        "Regression coefficients for constant covariates are not identified",
        "from the IPD; consider removing them or using informative priors."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Warn when two or more varying IPD covariates are near-linearly dependent
# (condition number of their correlation matrix above 1000). Constant
# covariates are handled by .warn_constant_ipd_covariates().
.warn_collinear_ipd_covariates <- function(data, covariates) {
  if (length(covariates) < 2L) {
    return(invisible(TRUE))
  }
  x <- data[stats::complete.cases(data[, covariates, drop = FALSE]), covariates,
            drop = FALSE]
  sds <- vapply(x, function(col) stats::sd(as.numeric(col)), numeric(1))
  keep <- is.finite(sds) & sds > 0
  x <- x[, keep, drop = FALSE]
  if (ncol(x) < 2L) {
    return(invisible(TRUE))
  }
  if (nrow(x) < ncol(x) + 1L) {
    # Fewer complete rows than intercept plus covariates: rank deficient.
    warning(
      paste0(
        "Only ", nrow(x), " complete IPD row(s) for ", ncol(x),
        " varying covariate(s): ", paste(colnames(x), collapse = ", "),
        ". The covariate design is rank deficient, so these coefficients are",
        " not separately identified from the IPD; consider dropping covariates",
        " or using informative priors."
      ),
      call. = FALSE
    )
    return(invisible(TRUE))
  }
  cor_mat <- suppressWarnings(stats::cor(data.matrix(x)))
  if (anyNA(cor_mat)) {
    return(invisible(TRUE))
  }
  ev <- eigen(cor_mat, symmetric = TRUE, only.values = TRUE)$values
  min_ev <- min(ev)
  condition_number <- if (min_ev > 0) max(ev) / min_ev else Inf
  if (condition_number > 1000) {
    warning(
      paste(
        "IPD covariates are highly collinear (condition number",
        format(round(condition_number), big.mark = ","),
        "of the covariate correlation matrix):",
        paste(colnames(x), collapse = ", "),
        ". Near-linearly-dependent covariates are only weakly identified and can",
        "cause slow sampling or divergences; consider dropping or combining",
        "redundant covariates."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Standardize IPD to mlumr's internal column contract
#' @noRd
.standardize_ipd_data <- function(data, treatment, outcome, covariates,
                                  family, exposure = NULL, study = NULL,
                                  categories = NULL) {
  # Labels are stored as character, whatever the class of the column: a
  # factor would print its code and a number would be a continuous scale.
  ipd_data <- data.frame(
    .study = if (!is.null(study)) as.character(data[[study]]) else "IPD_Study",
    .trt = as.character(data[[treatment]]),
    stringsAsFactors = FALSE
  )

  if (family == "normal") {
    ipd_data[[".outcome"]] <- as.numeric(data[[outcome]])
  } else if (family == "ordered") {
    # The position of each patient's category, 1 for the lowest.
    ipd_data[[".outcome"]] <- .ordered_ipd_outcome(data[[outcome]],
                                                   categories)$code
  } else {
    ipd_data[[".outcome"]] <- .as_count_integer(data[[outcome]])
  }
  if (.is_count_family(family)) {
    ipd_data[[".exposure"]] <- as.numeric(data[[exposure]])
  }

  for (cov in covariates) {
    ipd_data[[cov]] <- data[[cov]]
  }
  ipd_data
}

#' Summarize standardized IPD outcomes
#' @noRd
.ipd_outcome_summary <- function(ipd_data, family, categories = NULL) {
  switch(family,
    ordered = list(category_counts = stats::setNames(
      tabulate(ipd_data[[".outcome"]], length(categories)), categories
    )),
    binomial = list(n_events = sum(ipd_data[[".outcome"]])),
    normal = list(mean_outcome = mean(ipd_data[[".outcome"]]),
                  sd_outcome = sd(ipd_data[[".outcome"]])),
    poisson = ,
    negbinomial = list(total_events = sum(ipd_data[[".outcome"]]),
                       total_exposure = sum(ipd_data[[".exposure"]]))
  )
}


#' Set up aggregate data (AgD)
#'
#' Prepare AgD from the comparator treatment for an unanchored indirect
#' comparison. One data frame may also hold several treatments, as arms of
#' one or more studies; [combine_data()] then builds the treatment, study and
#' arm tables.
#'
#' @param data Data frame containing AgD summary statistics
#' @param treatment Column name for treatment variable. With more than one
#'   treatment, `study` is required: an arm is one treatment in one study.
#'   Missing or empty labels are refused.
#' @param family Outcome family: `"binomial"`, `"normal"`, `"poisson"`,
#'   `"negbinomial"`, or `"ordered"` (counts of ordered categories; see
#'   "Ordered categorical outcomes" below). Time-to-event comparator data go
#'   to [set_agd_surv()] instead, which takes reconstructed pseudo-IPD rather
#'   than a scalar outcome summary. An argument that names an outcome
#'   column the family does not read is refused; `outcome_n` is read for all.
#' @param outcome_n Column name for sample size. Required for binomial and
#'   for negbinomial, where the variation of a row's total count depends on
#'   how many patients it sums over. For normal, required when a study has
#'   more than one row (without `study`, every row belongs to one study),
#'   because the study's population is the size-weighted mixture of its rows
#'   and they cannot be combined without knowing how large each is; optional
#'   for a study of one row, a population of its own whose weight cancels,
#'   whose entry may then be `NA` beside the sizes of other studies. A
#'   two-treatment fit takes all aggregate rows as one comparator population,
#'   so [mlumr()], [naive()] and [stc()] need it there whenever there are
#'   several rows. Optional for poisson,
#'   whose likelihood uses the exposure: when given, it is the study size of
#'   [summary.mlumr_data()] and of the pooled covariance in
#'   [compare_populations()], and `print()` shows it; in the propensity
#'   overlap of [compare_populations()] it also gives the patient shares of
#'   a study's rows, which without it are unknown for a study with several
#'   rows. Optional for ordered, whose row totals are the sums of the
#'   category counts: when given it must equal them.
#' @param outcome_r Column name for number of events (required for binomial,
#'   poisson and negbinomial). For ordered, one column name per category, in
#'   the order of `categories`: the count of each category, `NA` where a row
#'   does not report the category separately.
#' @param outcome_mean Column name for mean outcome (required for normal)
#' @param outcome_se Column name for standard error of outcome (required for
#'   normal)
#' @param outcome_E Column name for total exposure (required for poisson and
#'   negbinomial)
#' @param cov_means Character vector of column names for covariate
#'   means/proportions. `NULL`, the default, or `character(0)` declares none:
#'   [mlumr()] then fits an unadjusted comparison.
#' @param cov_sds Character vector of column names for covariate SDs
#'   (`NA` for binary covariates)
#' @param cov_types Character vector specifying `"continuous"` or `"binary"` for
#'   each covariate. If `NULL`, inferred from presence of SD.
#' @param study Column name for study identifier (optional; required when
#'   `data` holds more than one treatment). Missing or empty labels are
#'   refused.
#' @param follow_up For `family = "binomial"` only: column name of each row's
#'   follow-up time, the time by which `outcome_r` counts the events, common
#'   to the row's patients. Required when the patient-level data are counts
#'   over person-time (`family = "poisson"` in [set_ipd()]) and refused
#'   otherwise; see "Binary and count data together" in [combine_data()].
#'   Positive and finite, in the time unit of the patients' exposures.
#' @param subgroup Column name of each row's subgroup condition, which
#'   declares the arm's one-way subgroup tables (see "Subgroup tables"
#'   below); `NA` or empty for the arm's overall row. `NULL` (the default)
#'   declares none, and the rows are read as before.
#' @param subgroup_table Column name of each conditioned row's table name.
#'   Without it a row's table is the covariate its condition names, so it is
#'   needed only for two tables of one covariate.
#' @param subgroup_primary Table names: for each arm that reports more than
#'   one table, the one the likelihood fits. Exactly one of the arm's tables
#'   must be named; an arm with one table fits it.
#' @param subgroup_tolerance How many patients, and how many events, the
#'   tables of an arm and its overall row may differ by: 0 by default. A
#'   table that lost patients is compared with the overall row in its
#'   person-time (no more than the arm's) and not in the sums of a normal
#'   outcome. Under `subgroup_method = "joint"` they must agree exactly.
#' @param subgroup_method How the tables of an arm are fitted, declared by
#'   the analyst and never chosen from the data: `"primary"` (the default)
#'   fits one table per arm and reports the others; `"joint"` declares the
#'   joint law of two tables of one cohort (see "Two tables of one cohort"
#'   below). The resolved method is stored with the rows, so it survives
#'   [combine_data()] and refits; data built without it read as
#'   `"primary"`.
#' @param subgroup_categorical Names of categorical groups that
#'   [add_integration()] declares with [categorical()] over their indicator
#'   covariates, by whose levels a table of `subgroup` splits (see "Tables by
#'   the levels of a categorical variable" below). `NULL` (the default)
#'   declares none. These groups are covariates; the categories of an
#'   ordered outcome are given in `categories`.
#' @param rate_row_weights How the aggregate rows of one population are
#'   weighted in its rates, for counts (`"poisson"`, `"negbinomial"`) and for
#'   binary rows declared with `follow_up`, which are fitted with counts:
#'   `"patients"` (the default) or `"exposure"`. Under `"patients"` each row
#'   weighs its patients, `outcome_n`, and the population's rate is the rate
#'   standardized to its patients; under `"exposure"` each row weighs its
#'   person-time, `outcome_E` (`outcome_n` times `follow_up` for binary
#'   rows), as in mlumr 0.2.2 and earlier. A population is the comparator
#'   population in two-treatment data, whatever the rows' study labels, and
#'   a study in data with more treatments or studies. The rows of one
#'   population take one choice; populations may differ. A population of
#'   several rows under `"patients"` needs `outcome_n` for every row, and
#'   [combine_data()] refuses it otherwise. `outcome_n` is the size
#'   `"patients"` reads even for a row given strata with [set_strata()],
#'   whose counts are not read as its size. A population of one row needs
#'   none, so a Poisson row that is a study of its own may leave
#'   `outcome_n` missing. Given for data of another family, it is refused.
#'   Data and fits made before this argument existed read as `"exposure"`.
#' @param categories For `family = "ordered"`: the categories of the outcome,
#'   from lowest to highest, one per column of `outcome_r`, as text labels or
#'   finite numbers in that order, stored as in [set_ipd()]. Required for
#'   ordered rows and refused for other families.
#' @param ordered_counts For `family = "ordered"`: `"exclusive"` (the
#'   default), where a column counts the patients in its category, or
#'   `"inclusive"`, where it counts the patients in its category or above
#'   ("at least" counts, such as PASI 50, 75 and 90 responders), so that the
#'   first column is the row's total. Inclusive counts are converted: each
#'   reported count less the next reported one.
#'
#'   Patient shares across rows give a rate standardized to the patients
#'   when, within each row, exposure carries no information about the
#'   covariates (its mean given the covariates is the same throughout the
#'   row); this is needed for every treatment projected to the population,
#'   not only for the one observed in it. Where follow-up differs by a
#'   covariate, finer rows or a `newdata` target are the remedy. Within a row
#'   nothing changes: its likelihood reads its events and its person-time.
#'
#' @details
#' **Rows must partition the aggregate sample.** Each row contributes its own
#' likelihood factor, as if the rows were disjoint sets of patients. One arm,
#' or one set of mutually exclusive subgroup cells, is right; several
#' overlapping subgroup tables of the same participants count every patient
#' once per table and overstate the precision. Rows given without
#' `subgroup` are taken to be such a partition, which nothing in the data
#' can confirm; tables declared with `subgroup` are checked as below. See
#' `vignette("subgroup-identification", "mlumr")` for how many rows the
#' relaxed model needs.
#'
#' **Subgroup tables.** An arm (one treatment in one study) often reports its
#' outcome overall and in one-way subgroup tables, each splitting the same
#' patients by one covariate. `subgroup` declares them: each row of a table
#' gives its condition, such as `"age < 65"` and `"age >= 65"`, or
#' `"male == 0"` and `"male == 1"`. A condition compares one covariate of
#' the model with a number: a binary covariate (`cov_types`) by `== 0` and
#' `== 1`; any other by a cut (`<`, `<=`, `>`, `>=`, the covariate on either
#' side) or a band of two cuts joined by `&` (`"65 <= age & age < 75"`); and
#' an ordered covariate, one whose distribution in [add_integration()] is
#' discrete, also by its levels (`"grade == 2"`), alone or with cuts that
#' group adjacent levels (`"grade <= 1"`, `"grade == 2"`, `"grade >= 3"`).
#' A table of levels must hold every level of that distribution once; its
#' coverage is checked by [add_integration()], where the levels are known.
#' Declaring rows as subgroups of one arm says
#' that they count the arm's patients and its outcome; equal totals are never
#' taken to mean that.
#'
#' The likelihood fits one table per arm: its rows are the arm's aggregate
#' rows in `agd$data`. The rows of a second table count the same patients
#' again, so the other tables and the overall row are kept in
#' `agd$subgroups` (with `.fitted`; `.input_row`, the row's position in
#' `data`; and `.role`, `ordinary_row` for a fitted row and `reported_only`
#' for the others; [combine_data()] adds the source and the arm) and left
#' out of the likelihood; every fit and every `print()`
#' names them by table and row. An arm with one table fits it; an arm with
#' several fits the one `subgroup_primary` names, which the analyst chooses
#' before seeing the outcomes: no table is chosen from the data, and there
#' is no default.
#'
#' Each row of the fitted table is integrated over the arm's covariate
#' distribution given its condition: [add_integration()] draws the arm's
#' Gaussian copula restricted to the condition on the latent scale of the
#' table's covariate, with equal weights and the full `n_int`, and every
#' point meets the condition. The rows therefore carry the arm's covariate
#' summaries, read from the overall row or from the rows that give them
#' (they must agree); a row may leave them empty, and summaries particular
#' to a subgroup are refused. For every row of every table, fitted or left
#' out, the probability `P` of its condition under the arm's distribution is
#' compared with its share of the table's `N` patients, and a warning gives
#' both when they differ by more than three binomial standard errors,
#' `3 sqrt(P (1 - P) / N)`: a screening rule for gross disagreement, not a
#' test.
#'
#' Checks, each refused by name with the row and the reason: a condition
#' that cannot be parsed, names a variable outside the model or a text
#' value, or does not suit its covariate's type; rows of a table that
#' overlap or leave a gap (a table must be complete); a table of several
#' covariates; patients or events (beyond `subgroup_tolerance`) that differ
#' between the tables and the overall row of an arm; exposures, or for normal
#' rows the sums of the outcomes and of their squares, that differ between
#' two of these with the same number of patients; a table with fewer patients
#' and more person-time than the overall row; tables of one
#' covariate that do not nest (for an ordered covariate, [add_integration()]
#' also asks that conditions holding the same levels, such as `"grade <= 1"`
#' and `"grade < 2"`, count the same patients and events); and more than one
#' overall row. Every row of a
#' table arm needs `outcome_n`, and with `follow_up` the rows of an arm share
#' one follow-up time. Not supported: a second table in the
#' likelihood, a table of a nominal variable given by text values outside a
#' group of `subgroup_categorical`, tables of several variables,
#' [set_strata()] on an
#' arm with tables,
#' `agd_likelihood = "binomial_exact"` in [mlumr()] with tables, and
#' survival aggregate data ([set_agd_surv()]).
#'
#' **Tables by the levels of a categorical variable.** A categorical
#' variable enters the model as indicator covariates, which
#' [add_integration()] declares as one group with [categorical()]. A table
#' with one row per level names the group in `subgroup_categorical` and its
#' levels in the conditions: `"stage == \"stage2\""`, or a set of levels,
#' `"stage %in% c(\"stage2\", \"stage3\")"`, each level named by its
#' indicator and the reference level by the `reference_label` of
#' [categorical()] (`"reference"` by default). The rows of a table may not
#' share a level here. Two tables of one group in one arm (one row per
#' level and a cumulative split, say) must agree on the patients and events
#' (for a normal outcome the sums of the outcomes and their squares, and any
#' exposures) of every set of levels both determine, or the first set that
#' disagrees is refused; when one refines the other the finer table carries
#' all the information, and a message says which table the likelihood fits
#' (one per arm, so no patient is counted twice); [add_integration()] refuses the table when it
#' gets no [categorical()] of that name, when a condition names a level the
#' group does not have, or when the rows do not hold every level of positive
#' probability. For an ordered group a row's levels must be a contiguous
#' range in the declared order (one row per level, or cumulative splits):
#' the row is a band of the group's latent score, and its points come from
#' the conditional inversion on that band, the other covariates given the
#' band as for a cut covariate. A nominal group is independent of the other
#' covariates, so a row may hold any set of its levels: its points hold a
#' level drawn from the declared probabilities renormalized over the set,
#' and the other covariates are those of the arm. A table on a group may be
#' one of the two tables of `subgroup_method = "joint"`. A table on one
#' indicator, `"stage3 == 0"` and `"stage3 == 1"`, is read as the set of
#' levels it holds: always for a nominal group, and for an ordered group
#' when that indicator's level is first or last in the order.
#'
#' **Two tables of one cohort.** `subgroup_method = "joint"` declares that
#' each arm with tables reports one cohort's events overall and by two
#' complete splits of its patients, one of two rows and one of two or more,
#' so that the arm's information is
#' the law of its event margins given its patient margins,
#' `P(r | h) = Z(pi u, r) Z(pi (1 - u), h - r) / Z(pi, h)`, over the
#' cells of the two splits that the publication does not report (four for
#' two tables of two rows, `2 L` for one of two rows and one of `L`): `h`
#' holds the patients overall and in each row of each table, `r` the events,
#' `pi` the probabilities of the
#' cells and `u` their risks, and `Z(w, m)` sums `prod(w^x / x!)` over the
#' cell counts `x` with margins `m`. It is the declaration that says the
#' tables count the same patients and the same outcome; equal totals never
#' do. Each such arm needs binary outcomes (`family = "binomial"`, without
#' `follow_up`), exactly two complete tables of two covariates, and integer
#' patients and events that agree exactly across the overall row and both
#' tables. One table has two rows (the two levels of a binary covariate, one
#' cut of another covariate and its complement, or two sets of levels of a
#' categorical group). The other has two or more: bands of a covariate, or
#' the levels of a group of `subgroup_categorical`. Two tables of more than
#' two rows each are refused, as is anything else, by name, and an arm that agrees only within `subgroup_tolerance` is
#' refused with its totals. The arm is kept as one aggregate row, its cohort
#' record (the overall patients and events, the patients and events of the
#' rows of each table but one, and the tables' conditions); its reported rows stay in
#' `agd$subgroups` with the role `joint_margin` or `redundant_overall`.
#' [add_integration()] builds the cells of each such arm: the
#' bivariate normal probability of each cell, a rectangle of the two latent
#' scores, at the latent correlation of
#' the two table covariates, which must come from the exact maps of an
#' unrepaired matrix (`cor_mapping = "exact"`, `cor_repair = "none"`), and
#' points of the arm's distribution in each cell with equal weights. A
#' reported subgroup that the declared distribution gives probability zero
#' is refused. A latent correlation estimated from patient-level data has
#' its standard error stored with the study's specification
#' (`latent_se`) and printed with the arm.
#' A nominal group has no latent score. Declared with
#' `categorical(ordered = FALSE)` it is independent of the other covariates,
#' and a table of its levels is read under that independence: a cell's
#' probability is the product of its two rows' and every odds ratio between
#' the two tables is one. That is an assumption of the declaration, which the
#' published margins cannot check: where the nominal variable and the other
#' covariate are associated in the arm's patients, the reported cohort's
#' cells are misplaced and the uncertainty of the association is not in the
#' posterior. print() and summary() of the fit say so, and
#' [nominal_independence()] tests the association in the patient-level data
#' and, given the fit, measures how far one could move the marginal effects.
#' A nominal group declared dependent on another covariate is refused.
#' Where a covariate of the pair is binary or discrete and the other
#' continuous, the standard error is a jackknife over groups of patients;
#' when a level is held by one patient, or the estimate without some group
#' reaches a bound, it is not defined, and is stored as `NA` with a
#' warning.
#' [mlumr()] fits the joint law: each cohort is one term of the likelihood,
#' a cell's risk the mean of the inverse link over its points. With a
#' latent correlation estimated from patient-level data it fits three times,
#' at the nodes of a three-point Gauss Hermite rule for the estimate's
#' Fisher z (`z_hat` and `z_hat -/+ sqrt(3) se_z`, `se_z` the stored
#' standard error over `1 - rho^2`, weights 1/6, 2/3 and 1/6), and pools the
#' draws in the proportions 1 : 4 : 1, so the posterior carries the
#' estimate's sampling error. A supplied correlation, or an estimate whose
#' standard error is `NA`, gives one fit, whose posterior does not carry
#' its uncertainty. The population estimands of
#' the arm's own population read its reported cohort (the cells at the
#' cohort's shares given its patient margins); regeneration reproduces the
#' declared distribution.
#' [compare_populations()] reads such an arm as its reported cohort, and
#' [check_identification()] as the profiles of its margins.
#' [naive()] reads such an arm through its overall row, the cohort's crude
#' outcome, and [stc()] standardizes over its reported cohort, as the fit's
#' population estimands do (see the sections on joint arms in their help).
#' [check_integration()] judges the points of each of its cells.
#'
#' [naive()] and [stc()] need the points of [add_integration()], which
#' completes the checks of each table, and read the fitted table's rows as
#' strata of the arm:
#' the comparator estimate is the arm's whichever table is fitted, and its
#' variance is that of the size-weighted mean of the rows,
#' `sum(w_k^2 p_k (1 - p_k) / n_k)` for binary rows, which conditions on the
#' row sizes and so depends on the table fitted. For count rows that holds
#' under `rate_row_weights = "exposure"`, whose crude rate is the same for
#' every table; under `"patients"` the comparator rate is standardized to
#' the patients of the fitted table's rows, and it depends on the table
#' fitted, as its variance does.
#'
#' **Scales.** For `family = "normal"`, `outcome_mean` and `outcome_se` are on
#' the arithmetic scale under both links; a geometric mean or a log-scale
#' summary is a different quantity and cannot be converted by the delta
#' method. For `family = "poisson"`, `outcome_r` is the total count and
#' `outcome_E` the total person-time, and the covariate distribution the rate
#' is averaged over has to describe the covariates weighted by exposure;
#' person-level moments stand in for that only when exposure carries no
#' information about the rate within the row. The rows of one population
#' are weighed against each other by their patients or by their exposures,
#' as `rate_row_weights` declares. For `family = "binomial"`,
#' `outcome_r` and `outcome_n` are counts of events and trials.
#'
#' **Ordered categorical outcomes.** `family = "ordered"` takes the counts of
#' an outcome of ordered categories, one column per category (`outcome_r`,
#' in the order of `categories`). `NA` in a cell marks a category the row
#' does not report separately: its patients are counted in the nearest
#' reported category below it. A row therefore reports a partition of the
#' categories into groups of adjacent categories, each named by its lowest
#' category. The first category is never `NA`, a row reports at least two
#' groups, and a zero is a count, which keeps its category reported: the
#' rows `(10, 0, 20)` and `(10, NA, 20)` are different data. A binary row,
#' "`r` of `n` reached the third category or above", is an ordered row with
#' two groups: `n - r` in the first column, `r` in the third and `NA` in the
#' others. The counts are stored in columns `.cat_1`, `.cat_2`, ... with
#' their `NA`, and `.n` is the row total; `categories` is kept with the
#' rows. Ordered data are always data of the second shape in
#' [combine_data()], which checks that every boundary between adjacent
#' categories is reported by some source; a category between the first and
#' the last that no source has a patient in is named in a message. These
#' categories are those of the outcome; a categorical covariate, entered as
#' indicator covariates, is declared as a group with [categorical()] in
#' [add_integration()], which ordered rows take like any other. Rows of
#' subgroup tables (a table by the levels of a categorical group included,
#' `subgroup_method = "primary"` only) and rows given to [set_strata()] may be
#' ordered. The tables and the overall row of an arm are compared on the
#' patients of each group of categories that all of its rows report.
#'
#' **Strata.** A row whose patients are known in whole counts per covariate
#' profile can be given as those profiles with [set_strata()], in every
#' family of `set_agd()`. A normal row given as strata keeps its reported
#' `outcome_mean` and `outcome_se`; its mean is then modeled as the mean of
#' its patients' means, the strata weighted by their counts.
#'
#' **Negative binomial counts.** `family = "negbinomial"` takes the data of
#' `family = "poisson"` plus `outcome_n`, the number of patients in each row.
#' A patient's count then has variance `mean + mean^2 / phi` (the NB2 form):
#' the Poisson with each patient's rate multiplied by a gamma variable of mean
#' 1 and standard deviation `1 / sqrt(phi)`. A row reports only the total over
#' its patients, and that total is given the negative binomial distribution
#' with the mean and the variance the sum has given its patients' covariates,
#' the moments of the row's covariate distribution standing in for those of
#' its patients. That is the distribution of the sum when the patients of the
#' row share a rate and close to it otherwise, and it is the Poisson total of
#' `family = "poisson"` in the limit of large `phi`. Two things follow. The
#' row's total exposure is taken to be divided equally among its patients;
#' unequal follow-up can make the total more variable than the model allows,
#' and the comparator is then estimated with too little uncertainty. And one
#' `phi` is shared by the patient-level and the aggregate data. With negative
#' binomial patient-level data the patients and the aggregate rows inform
#' it. With Poisson patient-level data (a pair [combine_data()] accepts) the
#' patients carry no information on it: it is informed only by the aggregate
#' rows, through how far their totals fall from the fitted means, and by
#' `prior_aux`.
#'
#' @return An object of class `mlumr_agd`. As for [set_ipd()], treatment and
#'   study labels are stored as character, a column of class `integer64` is
#'   read as the doubles it converts to (one that only labels studies or
#'   treatments, as its digits), and a covariate cannot be named as an
#'   internal column.
#' @export
#'
#' @examples
#' \dontrun{
#' # Binary outcome
#' agd <- set_agd(
#'   data = trial_b,
#'   treatment = "trt",
#'   outcome_n = "n_total",
#'   outcome_r = "n_events",
#'   cov_means = c("age_mean", "sex_prop"),
#'   cov_sds = c("age_sd", NA),
#'   cov_types = c("continuous", "binary")
#' )
#'
#' # Continuous outcome
#' agd <- set_agd(
#'   data = trial_b,
#'   treatment = "trt",
#'   family = "normal",
#'   outcome_mean = "mean_score",
#'   outcome_se = "se_score",
#'   outcome_n = "n_total",
#'   cov_means = c("age_mean", "sex_prop"),
#'   cov_sds = c("age_sd", NA)
#' )
#'
#' # Count outcome
#' agd <- set_agd(
#'   data = trial_b,
#'   treatment = "trt",
#'   family = "poisson",
#'   outcome_r = "n_events",
#'   outcome_E = "person_years",
#'   cov_means = c("age_mean", "sex_prop"),
#'   cov_sds = c("age_sd", NA)
#' )
#' }
set_agd <- function(data, treatment,
                    family = c("binomial", "normal", "poisson", "negbinomial",
                               "ordered"),
                    outcome_n = NULL, outcome_r = NULL,
                    outcome_mean = NULL, outcome_se = NULL,
                    outcome_E = NULL,
                    cov_means = NULL, cov_sds = NULL, cov_types = NULL,
                    study = NULL, follow_up = NULL, subgroup = NULL,
                    subgroup_table = NULL, subgroup_primary = NULL,
                    subgroup_tolerance = 0,
                    rate_row_weights = c("patients", "exposure"),
                    subgroup_method = c("primary", "joint"),
                    categories = NULL,
                    ordered_counts = c("exclusive", "inclusive"),
                    subgroup_categorical = NULL) {

  family <- match.arg(family)
  .ordered_args_family(family, categories, !missing(ordered_counts))
  ordered_counts <- match.arg(ordered_counts)
  if (is.null(subgroup) &&
        (!is.null(subgroup_table) || !is.null(subgroup_primary))) {
    stop("`subgroup_table` and `subgroup_primary` describe the tables that ",
         "`subgroup` declares; give `subgroup` too.", call. = FALSE)
  }
  subgroup_method <- match.arg(subgroup_method)
  if (is.null(subgroup) && subgroup_method == "joint") {
    stop("`subgroup_method` says how the tables that `subgroup` declares are ",
         "fitted; give `subgroup` too.", call. = FALSE)
  }
  .validate_follow_up_family(follow_up, family)
  rate_rows <- .resolve_rate_row_weights(rate_row_weights,
                                         !missing(rate_row_weights), family,
                                         follow_up)

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame", call. = FALSE)
  }
  data <- .as_double_columns(data, c(outcome_n, outcome_r, outcome_mean,
                                     outcome_se, outcome_E, follow_up,
                                     cov_means, cov_sds))
  .validate_non_empty_data(data, "AgD")
  cov_means <- .model_covariates(cov_means, "cov_means")
  if (!length(cov_means) && !is.null(subgroup)) {
    stop("Subgroup tables (`subgroup`) report outcomes at values of ",
         "covariates, and `cov_means` names none.", call. = FALSE)
  }

  .validate_agd_outcome_args(family, outcome_n, outcome_r, outcome_mean,
                             outcome_se, outcome_E, categories)
  .refuse_unread_args(
    family,
    given = list(outcome_r = outcome_r, outcome_mean = outcome_mean,
                 outcome_se = outcome_se, outcome_E = outcome_E),
    read = switch(family,
      normal = c("outcome_mean", "outcome_se"),
      poisson = , negbinomial = c("outcome_r", "outcome_E"),
      "outcome_r"
    )
  )
  categories <- if (family == "ordered") .ordered_categories(categories)
  spec <- .agd_covariate_spec(cov_means, cov_sds, cov_types)
  cov_sds <- spec$cov_sds
  cov_types <- spec$cov_types
  cov_names <- spec$cov_names

  required_cols <- .agd_required_columns(
    treatment = treatment,
    cov_means = cov_means,
    cov_sds = cov_sds,
    outcome_n = outcome_n,
    outcome_r = outcome_r,
    outcome_mean = outcome_mean,
    outcome_se = outcome_se,
    outcome_E = outcome_E,
    study = study
  )
  required_cols <- c(required_cols, follow_up, subgroup, subgroup_table)

  .check_required_columns(data, required_cols)
  .require_identity(data[[treatment]], "treatment", treatment)
  if (!is.null(study)) .require_identity(data[[study]], "study", study)
  .validate_treatment_labels(data, treatment, "AgD", !is.null(study))
  .validate_reserved_internal_names(
    cov_names, "Covariate name(s)",
    c(.reserved_columns$agd, .reserved_columns$agd_strata)
  )
  .validate_agd_covariate_names(cov_means)
  counts <- if (family == "ordered") {
    .ordered_agd_counts(data, outcome_r, categories, ordered_counts,
                        outcome_n)
  } else {
    .validate_agd_outcomes(data, family, outcome_n, outcome_r, outcome_mean,
                           outcome_se, outcome_E, study)
  }
  # Counts that pass the whole-count checks are whole numbers from here on,
  # so the subgroup checks and every reader see the integers the fit
  # receives. An integer column is kept as it is.
  for (col in if (family != "ordered") c(outcome_n, outcome_r)) {
    if (!is.integer(data[[col]])) data[[col]] <- round(data[[col]])
  }
  sg <- if (!is.null(subgroup)) {
    .subgroup_declare(data, subgroup, subgroup_table, subgroup_primary,
                      subgroup_tolerance, family, treatment, study,
                      outcome_n, outcome_r, outcome_mean, outcome_se,
                      outcome_E, cov_means, cov_sds, cov_names, cov_types,
                      follow_up, subgroup_method, subgroup_categorical,
                      counts, categories)
  }
  if (is.null(subgroup) && !is.null(subgroup_categorical)) {
    stop("`subgroup_categorical` names the groups whose levels the tables ",
         "that `subgroup` declares split by; give `subgroup` too.",
         call. = FALSE)
  }
  if (!is.null(sg)) data <- sg$data
  .validate_agd_covariates(data, cov_means, cov_sds)
  .validate_agd_cov_types(cov_types)
  .validate_agd_binary_covariates(data, cov_means, cov_sds, cov_types)
  if (!is.null(follow_up)) .validate_follow_up(data[[follow_up]])

  agd_data <- .standardize_agd_data(
    data = data,
    treatment = treatment,
    family = family,
    outcome_n = outcome_n,
    outcome_r = outcome_r,
    outcome_mean = outcome_mean,
    outcome_se = outcome_se,
    outcome_E = outcome_E,
    cov_means = cov_means,
    cov_sds = cov_sds,
    cov_names = cov_names,
    study = study
  )
  if (!is.null(follow_up)) {
    agd_data[[".follow_up"]] <- as.numeric(data[[follow_up]])
  }
  if (family == "ordered") {
    # The category counts with their NA, and the row totals.
    cat_cols <- .ordered_cat_columns(length(categories))
    for (j in seq_along(cat_cols)) agd_data[[cat_cols[[j]]]] <- counts[, j]
    agd_data[[".n"]] <- as.integer(rowSums(counts, na.rm = TRUE))
  }
  # Stored with every row, the default too, so that it survives stacking and
  # rebuilding; rows without it are read as "exposure".
  if (!is.null(rate_rows)) agd_data[[".rate_row_weights"]] <- rate_rows
  if (!is.null(sg)) {
    # The rows of each arm's fitted table stay as aggregate rows; the others
    # move to `subgroups`.
    outcomes <- intersect(c(".n", ".r", ".y", ".se", ".E", ".follow_up",
                            if (family == "ordered") cat_cols),
                          names(agd_data))
    subgroups <- cbind(sg$rows, agd_data[sg$rows[[".input_row"]], outcomes,
                                         drop = FALSE])
    rownames(subgroups) <- NULL
    agd_data <- agd_data[sg$keep, , drop = FALSE]
    agd_data[[".subgroup"]] <- sg$condition[sg$keep]
    agd_data[[".input_row"]] <- which(sg$keep)
    agd_data <- .joint_cohort_rows(agd_data, sg$cohorts, which(sg$keep))
    rownames(agd_data) <- NULL
    data <- data[sg$keep, , drop = FALSE]
  }
  cov_info <- .agd_cov_info(cov_names, cov_sds, cov_types)

  out <- c(
    list(
      data = agd_data,
      treatment = unique(agd_data[[".trt"]]),
      covariates = cov_names,
      cov_info = cov_info,
      family = family,
      type = "agd"
    ),
    if (family == "ordered") list(categories = categories),
    .agd_outcome_summary(data, agd_data, family, outcome_mean, outcome_se,
                         outcome_E)
  )

  if (!is.null(follow_up)) out$follow_up <- follow_up
  if (!is.null(sg)) {
    out$subgroups <- subgroups
    out$input_rows <- which(sg$keep)
  }
  class(out) <- c("mlumr_agd", "list")
  out
}

#' Validate AgD outcome column arguments
#' @noRd
.validate_agd_outcome_args <- function(family, outcome_n, outcome_r,
                                       outcome_mean, outcome_se, outcome_E,
                                       categories = NULL) {
  if (family == "ordered") {
    if (is.null(outcome_r) || is.null(categories)) {
      stop("`outcome_r` and `categories` are required for ordered family: ",
           "one count column per category, and the categories from lowest ",
           "to highest.", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  if (length(outcome_r) > 1L) {
    stop("`outcome_r` names one column for this family; several columns, one ",
         "per category, are read for family = \"ordered\" only.",
         call. = FALSE)
  }
  if (family == "binomial" && (is.null(outcome_n) || is.null(outcome_r))) {
    stop("`outcome_n` and `outcome_r` are required for binomial family",
         call. = FALSE)
  }
  if (family == "normal" && (is.null(outcome_mean) || is.null(outcome_se))) {
    stop("`outcome_mean` and `outcome_se` are required for normal family",
         call. = FALSE)
  }
  if (family == "poisson" && (is.null(outcome_r) || is.null(outcome_E))) {
    stop("`outcome_r` and `outcome_E` are required for poisson family",
         call. = FALSE)
  }
  if (family == "negbinomial" &&
        (is.null(outcome_n) || is.null(outcome_r) || is.null(outcome_E))) {
    stop("`outcome_n`, `outcome_r` and `outcome_E` are required for ",
         "negbinomial family: the variation of a row's total count depends ",
         "on how many patients it sums over.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Normalize AgD covariate specification
#' @noRd
.agd_covariate_spec <- function(cov_means, cov_sds = NULL, cov_types = NULL) {
  n_cov <- length(cov_means)

  if (is.null(cov_sds)) {
    cov_sds <- rep(NA_character_, n_cov)
  } else if (length(cov_sds) != n_cov) {
    stop("`cov_sds` must have same length as `cov_means` or be NULL",
         call. = FALSE)
  }

  if (is.null(cov_types)) {
    cov_types <- as.character(ifelse(is.na(cov_sds), "binary", "continuous"))
  } else if (length(cov_types) != n_cov) {
    stop("`cov_types` must have same length as `cov_means` or be NULL",
         call. = FALSE)
  }

  list(
    cov_sds = cov_sds,
    cov_types = cov_types,
    cov_names = .strip_agd_cov_suffix(cov_means)
  )
}

#' AgD source columns required for setup
#' @noRd
.agd_required_columns <- function(treatment, cov_means, cov_sds,
                                  outcome_n = NULL, outcome_r = NULL,
                                  outcome_mean = NULL, outcome_se = NULL,
                                  outcome_E = NULL, study = NULL) {
  cols <- c(treatment, cov_means)
  for (col in c(outcome_n, outcome_r, outcome_mean, outcome_se, outcome_E)) {
    if (!is.null(col)) cols <- c(cols, col)
  }
  sd_cols <- cov_sds[!is.na(cov_sds)]
  if (length(sd_cols) > 0L) cols <- c(cols, sd_cols)
  if (!is.null(study)) cols <- c(cols, study)
  cols
}

#' Columns of 64-bit integers as doubles, or as text where they are labels
#'
#' A column of class `integer64` (from bit64) keeps its class through
#' arithmetic, so a size times a follow-up of 0.25 is truncated to a whole
#' number and a product past its range is NA. The constructors read such
#' columns as doubles before any check, after checking that every value
#' survives the conversion (read back as `integer64`, it is the value given):
#' 2^53 and 2^53 + 2 do, 2^53 + 1 does not.
#' Every reader of a data frame of the user comes through here: base R reads
#' the raw bits of such a column, in `complete.cases()` and `as.matrix()` too.
#' @param cols Names of the columns read as numbers. A column that is also a
#'   study or treatment label is a double too, and the label is read from it.
#'   Any other column of class `integer64` can only be a label and becomes its
#'   digits, which no range limits.
#' @noRd
.as_double_columns <- function(data, cols) {
  for (cl in names(data)) {
    x <- data[[cl]]
    if (!inherits(x, "integer64")) next
    # bit64's methods are registered when its namespace loads; without them
    # the values would be read as their raw bits.
    if (!requireNamespace("bit64", quietly = TRUE)) {
      stop(sprintf("Column `%s` is of class integer64; install bit64 to read it.",
                   cl), call. = FALSE)
    }
    if (!cl %in% unlist(cols)) {
      data[[cl]] <- as.character(x)
      next
    }
    # bit64 warns of lost precision at 2^53 and above, where it is checked
    # here: compared as 64-bit integers, so exactly; a double past the range
    # of integer64 reads back as NA.
    dbl <- suppressWarnings(as.numeric(x))
    back <- suppressWarnings(bit64::as.integer64(dbl))
    if (any(!is.na(x) & (is.na(back) | back != x))) {
      stop(sprintf(paste("Column `%s` holds whole numbers a double cannot",
                         "hold exactly."), cl), call. = FALSE)
    }
    data[[cl]] <- dbl
  }
  data
}

#' Strip AgD covariate suffixes
#'
#' One summary suffix, `_mean` or `_prop`, once: `x_prop_mean` is the mean
#' of a covariate named `x_prop`.
#' @noRd
.strip_agd_cov_suffix <- function(cov_means) {
  sub("_(mean|prop)$", "", cov_means)
}

#' Validate AgD covariate names after suffix stripping
#' @noRd
.validate_agd_covariate_names <- function(cov_means) {
  stripped <- .strip_agd_cov_suffix(cov_means)
  empty <- cov_means[!nzchar(stripped)]
  if (length(empty) > 0L) {
    stop(sprintf(paste0(
      "`cov_means` entry %s names no covariate: the name is what remains ",
      "after the _mean or _prop suffix."
    ), paste0("'", empty, "'", collapse = ", ")), call. = FALSE)
  }
  dup_stripped <- unique(stripped[duplicated(stripped)])
  if (length(dup_stripped) > 0L) {
    msg <- sprintf(
      paste0(
        "Covariate-name collision after stripping _mean/_prop suffix: %s. ",
        "Pass distinct `cov_means` entries."
      ),
      paste(dup_stripped, collapse = ", ")
    )
    stop(msg, call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate AgD outcome summaries
#' @noRd
.validate_agd_outcomes <- function(data, family, outcome_n, outcome_r,
                                   outcome_mean, outcome_se, outcome_E,
                                   study = NULL) {
  if (family == "binomial") {
    .validate_agd_binomial_outcomes(data[[outcome_r]], data[[outcome_n]])
  } else if (family == "normal") {
    .validate_agd_normal_outcomes(data[[outcome_mean]], data[[outcome_se]])
    # The rows of one study are strata of its population, mixed by their
    # sizes; a study of one row is a population of its own and needs none.
    labels <- if (is.null(study)) rep("", nrow(data)) else
      as.character(data[[study]])
    strata <- unique(labels[duplicated(labels)])
    if (length(strata) && is.null(outcome_n)) {
      stop(sprintf(paste0(
        "`outcome_n` is required for multiple normal aggregate rows of one ",
        "study%s: they are strata of the study's population, combined by ",
        "their sample sizes. A study of one row needs none."
      ), if (is.null(study)) "" else
        sprintf(" (%s)", paste(strata, collapse = ", "))), call. = FALSE)
    }
    if (!is.null(outcome_n)) {
      # So a study of one row may leave its size missing, as its own source.
      n_vals <- data[[outcome_n]]
      n_vals <- n_vals[labels %in% strata | !is.na(n_vals)]
      if (length(n_vals)) .validate_agd_sample_size(n_vals)
    }
  } else {
    .validate_agd_poisson_outcomes(data[[outcome_r]], data[[outcome_E]])
    if (!is.null(outcome_n)) {
      n_vals <- data[[outcome_n]]
      if (family == "poisson") {
        # As for normal rows: a study of one row may leave its size missing,
        # since a population of one row needs none (see `rate_row_weights`).
        labels <- if (is.null(study)) rep("", nrow(data)) else
          as.character(data[[study]])
        n_vals <- n_vals[labels %in% labels[duplicated(labels)] |
                           !is.na(n_vals)]
      }
      if (length(n_vals)) .validate_agd_sample_size(n_vals)
    }
  }
  invisible(TRUE)
}

#' The `rate_row_weights` of set_agd(), resolved
#'
#' `NULL` for data it has no meaning for, where an explicit choice is
#' refused; otherwise the choice, the default included.
#' @noRd
.resolve_rate_row_weights <- function(rate_row_weights, given, family,
                                      follow_up) {
  if (!.rate_rows_apply(family, follow_up)) {
    if (given) {
      stop(sprintf(paste0(
        "`rate_row_weights` weighs the aggregate rows of a population of ",
        "counts, or of binary rows declared with `follow_up`; these data are ",
        "family = \"%s\"%s. Leave it out."
      ), family, if (family == "binomial") " without `follow_up`" else ""),
      call. = FALSE)
    }
    return(NULL)
  }
  if (!is.character(rate_row_weights) || !length(rate_row_weights) ||
        anyNA(rate_row_weights)) {
    stop("`rate_row_weights` must be \"patients\" or \"exposure\".",
         call. = FALSE)
  }
  match.arg(rate_row_weights, c("patients", "exposure"))
}

#' Validate binomial AgD outcomes
#' @noRd
.validate_agd_binomial_outcomes <- function(r_vals, n_vals) {
  if (any(is.na(r_vals)) || any(is.na(n_vals))) {
    stop("`outcome_r` and `outcome_n` must not contain NA values", call. = FALSE)
  }
  if (!is.numeric(r_vals) || !is.numeric(n_vals)) {
    stop("`outcome_r` and `outcome_n` must be numeric", call. = FALSE)
  }
  if (any(!is.finite(r_vals)) || any(!is.finite(n_vals))) {
    stop("`outcome_r` and `outcome_n` must be finite", call. = FALSE)
  }
  if (!.is_whole_number_count(r_vals)) {
    stop("`outcome_r` must be integer counts", call. = FALSE)
  }
  if (!.is_whole_number_count(n_vals)) {
    stop("`outcome_n` must be integer sample sizes", call. = FALSE)
  }
  # Compared as the whole numbers the fit receives.
  r_vals <- .as_count_integer(r_vals)
  n_vals <- .as_count_integer(n_vals)
  if (any(r_vals < 0)) {
    stop("`outcome_r` must be non-negative", call. = FALSE)
  }
  if (any(n_vals < 1)) {
    stop("`outcome_n` must be positive", call. = FALSE)
  }
  if (any(r_vals > n_vals)) {
    stop("`outcome_r` must not exceed `outcome_n`", call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate optional AgD sample sizes
#' @noRd
.validate_agd_sample_size <- function(n_vals) {
  if (any(is.na(n_vals))) {
    stop("`outcome_n` must not contain NA values", call. = FALSE)
  }
  if (!is.numeric(n_vals)) {
    stop("`outcome_n` must be numeric", call. = FALSE)
  }
  if (any(!is.finite(n_vals))) {
    stop("`outcome_n` must be finite", call. = FALSE)
  }
  if (!.is_whole_number_count(n_vals)) {
    stop("`outcome_n` must be integer sample sizes", call. = FALSE)
  }
  if (any(.as_count_integer(n_vals) < 1)) {
    stop("`outcome_n` must be positive", call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate normal AgD outcomes
#' @noRd
.validate_agd_normal_outcomes <- function(y_vals, se_vals) {
  if (any(is.na(y_vals)) || any(is.na(se_vals))) {
    stop("`outcome_mean` and `outcome_se` must not contain NA values",
         call. = FALSE)
  }
  if (!is.numeric(y_vals) || !is.numeric(se_vals)) {
    stop("`outcome_mean` and `outcome_se` must be numeric", call. = FALSE)
  }
  if (any(!is.finite(y_vals)) || any(!is.finite(se_vals))) {
    stop("`outcome_mean` and `outcome_se` must be finite", call. = FALSE)
  }
  # Matches the `<lower=1e-12>` bound the normal Stan models declare.
  if (any(se_vals < .mlumr_min_positive)) {
    stop("`outcome_se` must be positive and at least 1e-12", call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate Poisson AgD outcomes
#' @noRd
.validate_agd_poisson_outcomes <- function(r_vals, E_vals) {
  if (any(is.na(r_vals)) || any(is.na(E_vals))) {
    stop("`outcome_r` and `outcome_E` must not contain NA values", call. = FALSE)
  }
  if (!is.numeric(r_vals) || !is.numeric(E_vals)) {
    stop("`outcome_r` and `outcome_E` must be numeric", call. = FALSE)
  }
  if (any(!is.finite(r_vals)) || any(!is.finite(E_vals))) {
    stop("`outcome_r` and `outcome_E` must be finite", call. = FALSE)
  }
  if (!.is_whole_number_count(r_vals)) {
    stop("`outcome_r` must be integer counts", call. = FALSE)
  }
  if (any(.as_count_integer(r_vals) < 0)) {
    stop("`outcome_r` must be non-negative", call. = FALSE)
  }
  # Matches the `<lower=1e-12>` bound the poisson Stan models declare.
  if (any(E_vals < .mlumr_min_positive)) {
    stop("`outcome_E` must be positive and at least 1e-12", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check whether values are valid non-negative whole-number counts
#' @noRd
.is_whole_number_count <- function(x, allow_missing = FALSE) {
  if (!is.numeric(x)) {
    return(FALSE)
  }
  vals <- x
  if (allow_missing) {
    vals <- vals[!is.na(vals)]
  } else if (any(is.na(vals))) {
    return(FALSE)
  }
  if (length(vals) == 0L) {
    return(TRUE)
  }
  # The range is that of the whole numbers the values convert to.
  all(is.finite(vals) &
        round(vals) >= 0 &
        round(vals) <= .Machine$integer.max &
        abs(vals - round(vals)) <= sqrt(.Machine$double.eps))
}

#' Validate AgD covariate summaries
#' @noRd
.validate_agd_covariates <- function(data, cov_means, cov_sds) {
  for (cm in cov_means) {
    if (!is.numeric(data[[cm]])) {
      stop(sprintf("Covariate mean column '%s' must be numeric", cm),
           call. = FALSE)
    }
    if (any(!is.finite(data[[cm]]))) {
      stop(sprintf("Covariate mean column '%s' contains non-finite values", cm),
           call. = FALSE)
    }
  }

  for (cs in cov_sds[!is.na(cov_sds)]) {
    if (!is.numeric(data[[cs]])) {
      stop(sprintf("Covariate SD column '%s' must be numeric", cs),
           call. = FALSE)
    }
    if (any(!is.finite(data[[cs]]))) {
      stop(sprintf("Covariate SD column '%s' contains non-finite values", cs),
           call. = FALSE)
    }
    if (any(data[[cs]] < 0)) {
      stop(sprintf("Covariate SD column '%s' must be non-negative", cs),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Validate AgD covariate type labels
#' @noRd
.validate_agd_cov_types <- function(cov_types) {
  valid_cov_types <- c("binary", "continuous")
  bad_types <- setdiff(unique(cov_types), valid_cov_types)
  if (length(bad_types) > 0L) {
    stop(sprintf("Invalid cov_types: %s. Must be 'binary' or 'continuous'.",
                 paste(sQuote(bad_types), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Half a unit in the coarsest decimal place a value lands on exactly
#'
#' A published 0.53 is compared against an exact bound with an allowance of
#' 0.005, a published 0.5 with 0.05. The scan runs to the precision a double
#' can distinguish, so a value quoted to nine places gets an allowance too.
#' The allowance is lenient on purpose: it never rejects a valid summary for
#' having been rounded.
#'
#' @param x Numeric vector as reported.
#' @return Numeric vector of allowances, one per element.
#' @noRd
.rounding_allowance <- function(x) {
  # A double carries roughly 15 to 17 significant decimal digits; past that,
  # rounding is not a property of the number as written.
  max_digits <- 15L
  vapply(x, function(v) {
    if (!is.finite(v)) return(0)
    for (d in 0:max_digits) {
      if (isTRUE(all.equal(round(v, d), v, tolerance = 0))) {
        return(0.5 * 10^(-d))
      }
    }
    0
  }, numeric(1))
}

#' Validate binary AgD covariate summaries
#' @noRd
.validate_agd_binary_covariates <- function(data, cov_means, cov_sds,
                                            cov_types) {
  for (i in seq_along(cov_types)) {
    if (cov_types[[i]] != "binary") next

    mean_vals <- data[[cov_means[[i]]]]
    cov_label <- .strip_agd_cov_suffix(cov_means[[i]])

    if (any(mean_vals < 0 | mean_vals > 1)) {
      msg <- sprintf(
        "Binary covariate '%s': mean/proportion must be in [0, 1], got %s",
        cov_label,
        paste(mean_vals[mean_vals < 0 | mean_vals > 1], collapse = ", ")
      )
      stop(msg, call. = FALSE)
    }

    if (!is.na(cov_sds[[i]])) {
      sd_vals <- data[[cov_sds[[i]]]]
      # The largest sample SD of a binary column is sqrt(2 * p * (1 - p)), at
      # n = 2; the population bound sqrt(p * (1 - p)) rejects valid rows.
      # The proportion is rounded too, so take p(1-p) at the point of its
      # reported interval closest to 0.5.
      p_tol <- .rounding_allowance(mean_vals)
      p_lo <- pmax(0, mean_vals - p_tol)
      p_hi <- pmin(1, mean_vals + p_tol)
      p_worst <- pmin(pmax(0.5, p_lo), p_hi)
      max_sd <- sqrt(2 * p_worst * (1 - p_worst))
      tol <- 1e-10 + .rounding_allowance(sd_vals)
      impossible <- sd_vals > max_sd + tol
      if (any(impossible)) {
        msg <- sprintf(
          paste0(
            "Binary covariate '%s': SD exceeds the largest a binary sample ",
            "can have, sqrt(2 * p*(1-p)). ",
            "Got SD=%s for p=%s (max SD=%s)"
          ),
          cov_label,
          paste(round(sd_vals[impossible], 4), collapse = ", "),
          paste(round(mean_vals[impossible], 4), collapse = ", "),
          paste(round(max_sd[impossible], 4), collapse = ", ")
        )
        stop(msg, call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' Standardize AgD to mlumr's internal column contract
#' @noRd
.standardize_agd_data <- function(data, treatment, family, outcome_n,
                                  outcome_r, outcome_mean, outcome_se,
                                  outcome_E, cov_means, cov_sds,
                                  cov_names, study = NULL) {
  # Labels as character, as in .standardize_ipd_data().
  agd_data <- data.frame(
    .study = if (!is.null(study)) as.character(data[[study]]) else "AgD_Study",
    .trt = as.character(data[[treatment]]),
    stringsAsFactors = FALSE
  )

  # Counts and sizes are stored as the whole numbers the fit receives (the
  # checks allow a rounding off them), so every consumer reads those. An
  # integer column is kept as it is: round() would return doubles.
  whole <- function(x) if (is.integer(x)) x else round(x)
  if (family == "binomial") {
    agd_data[[".n"]] <- whole(data[[outcome_n]])
    agd_data[[".r"]] <- whole(data[[outcome_r]])
  } else if (family == "ordered") {
    # The category counts are written by set_agd(), which holds them.
  } else if (family == "normal") {
    agd_data[[".y"]] <- data[[outcome_mean]]
    agd_data[[".se"]] <- data[[outcome_se]]
    # Sizes all missing (studies of one row each) are sizes not given.
    if (!is.null(outcome_n) && !all(is.na(data[[outcome_n]]))) {
      agd_data[[".n"]] <- whole(data[[outcome_n]])
    }
  } else {
    agd_data[[".r"]] <- whole(data[[outcome_r]])
    agd_data[[".E"]] <- data[[outcome_E]]
    # Required for the negative binomial; for the Poisson it is kept when
    # given, as the patient count of the data tables and of
    # `rate_row_weights = "patients"`. Sizes all missing (studies of one row
    # each) are sizes not given.
    if (!is.null(outcome_n) && !all(is.na(data[[outcome_n]]))) {
      agd_data[[".n"]] <- whole(data[[outcome_n]])
    }
  }

  for (i in seq_along(cov_means)) {
    cov_name <- cov_names[[i]]
    agd_data[[paste0(cov_name, "_mean")]] <- data[[cov_means[[i]]]]
    if (!is.na(cov_sds[[i]])) {
      agd_data[[paste0(cov_name, "_sd")]] <- data[[cov_sds[[i]]]]
    }
  }
  agd_data
}

#' Build AgD covariate metadata
#' @noRd
.agd_cov_info <- function(cov_names, cov_sds, cov_types) {
  cov_info <- list()
  for (i in seq_along(cov_names)) {
    cov_name <- cov_names[[i]]
    cov_info[[cov_name]] <- list(
      mean_col = paste0(cov_name, "_mean"),
      sd_col = if (!is.na(cov_sds[[i]])) paste0(cov_name, "_sd") else NA,
      type = cov_types[[i]]
    )
  }
  cov_info
}

#' Summarize AgD outcomes
#'
#' Sizes and event counts are read from the stored whole numbers
#' (`stored`, the standardized rows), which the fit also receives; the
#' other summaries from the columns given.
#' @noRd
.agd_outcome_summary <- function(data, stored, family, outcome_mean,
                                 outcome_se, outcome_E) {
  n <- stored[[".n"]]
  r <- stored[[".r"]]
  switch(family,
    binomial = list(n = n, n_events = r),
    normal = list(y = data[[outcome_mean]], se = data[[outcome_se]], n = n),
    poisson = list(n = n, n_events = r, total_exposure = data[[outcome_E]]),
    negbinomial = list(n = n, n_events = r,
                       total_exposure = data[[outcome_E]]),
    ordered = list(n = n)
  )
}


#' Combine IPD and AgD for unanchored comparison
#'
#' @param ipd An `mlumr_ipd` object from [set_ipd()], a list of such objects,
#'   or `NULL` when every arm is aggregate. Imputed IPD from [set_ipd()]
#'   gives multiply imputed data: one combination per imputation, in which a
#'   source without imputations enters every imputation as it is (see
#'   [imputations()]).
#' @param agd An `mlumr_agd` object from [set_agd()] or [set_agd_surv()], a
#'   list of such objects, or `NULL` when every arm is patient-level.
#'
#' @details
#' **Two shapes.** One patient-level source with one treatment and one
#' aggregate source with another treatment give the two-treatment object that
#' [mlumr()], [naive()] and [stc()] fit. Any other data give the second shape:
#' several sources (pass lists), several treatments in one source (with a
#' `study` column), one treatment in studies of both kinds, several
#' reconstructed arms, aggregate data alone, or patient-level data alone. The
#' data functions accept it. [mlumr()] fits it for the binomial, normal,
#' poisson, negbinomial and survival families when it has two or more
#' treatments and aggregate data, with or without patient-level data, and
#' [naive()] and [stc()] compare its arms for the same families when it has
#' two or more treatments (aggregate data alone and patient-level data alone
#' included).
#' The other fitting functions, [mlumr()] for patient-level data alone, and
#' all three for one treatment, refuse it by name. Each reconstructed
#' survival curve is one arm ([set_agd_surv()]).
#'
#' The packaging decides the shape. Several studies of one treatment inside
#' one source (a `study` column with several labels) still give two-treatment
#' data, and [mlumr()] gives those studies one intercept. Passed as separate
#' sources, the same studies give the second shape, and [mlumr()] gives each
#' study its own intercept by default (see its `intercepts` argument). To get
#' study-specific intercepts, supply each study as its own source.
#'
#' **Arms and studies.** An arm is one treatment in one study within one
#' source. Treatments are numbered in the order they first appear, sources
#' with patient-level data first and then the aggregate sources, each in the
#' order given; labels are never sorted. In data of the second shape a study
#' label may appear in one source only. Contrasts are named `"A vs B"`, from
#' treatment labels or arm labels `"study (treatment)"`, so there no treatment
#' or arm label may contain `"vs"` as a word (a label `"A vs"` or `"vs B"`
#' included) and no two arms may share a label; such labels are refused by
#' name. Two-treatment data accept them, with a warning for a study label
#' that both sources have. Labels that differ only in the white space around
#' them are refused in either shape. A study with several arms (the arms of a
#' randomized trial)
#' enters as separate single-arm evidence: this ignores the randomization and
#' the dependence between the arms, and a message says so once per call.
#' Multilevel network meta-regression (ML-NMR), with bridging (ML-NMR-B) when
#' single-arm studies are also present, is the method for randomized
#' comparisons. All sources must have the same covariates, and aggregate
#' sources the same covariate types. All patient-level sources must have one
#' family and all aggregate sources one family, the same family or one of the
#' pairs below. The link is chosen once per fit, in [mlumr()].
#'
#' **Binary and count data together.** The patient-level and the aggregate
#' data may differ in family when both describe one rate:
#'
#' | Patient-level | Aggregate | Shared scale |
#' |---|---|---|
#' | `"binomial"` | `"poisson"` | log hazard |
#' | `"poisson"` | `"binomial"` | log hazard |
#' | `"negbinomial"` | `"poisson"` | log rate |
#' | `"poisson"` | `"negbinomial"` | log rate |
#'
#' A binary outcome then records whether the event happened by a follow-up
#' time `t`, given by `follow_up` in [set_ipd()] or [set_agd()], and is
#' fitted with the complementary log-log link and `log(t)` as an offset.
#' This rests on a constant hazard over the follow-up: then
#' `P(event by t) = 1 - exp(-t * hazard)`, so
#' `cloglog(P(event by t)) = log(t) + log(hazard)`, the linear predictor of
#' the count's log rate. When the hazard changes over the follow-up, the two
#' kinds of data describe different quantities, and a survival fit
#' (`family = "survival"`, with reconstructed comparator data from
#' [set_agd_surv()]) is the analysis to use. Any other pair of families is
#' refused.
#'
#' **Ordered categorical outcomes.** Every source of ordered data must have
#' `family = "ordered"` and the same `categories` in the same order; anything
#' else is refused, naming the sources and their categories. Ordered data
#' always give the second shape, also with one patient-level and one
#' aggregate source. A boundary between two adjacent categories is reported
#' by a source with patient-level data, and by an aggregate row that has the
#' upper category as the lowest of one of its groups. A boundary no source
#' reports is refused: its cut point would be informed by nothing, and the
#' two categories are to be merged in `categories`. A boundary whose
#' reporting sources hold every patient on one side of it gives a warning
#' naming it, since the likelihood then has its largest value at an
#' infinite distance between that boundary and the linear predictors, and
#' only the priors hold the fit there. A category between the first
#' and the last that no source has a patient in is named in a message: the
#' likelihood pulls the gap between its two cut points toward zero, and the
#' gap prior holds it. `print()` lists the aggregate rows
#' that merge categories, with their reported groups.
#'
#' @return An object of class `mlumr_data`. For the two-treatment shape:
#'   `ipd`, `agd`, `family`, `covariates`, `n_covariates`, `treatments` (the
#'   two labels, as character), `index_treatment`, `comparator_treatment` and
#'   `has_integration`. For the second shape, `treatments` is a table instead,
#'   there is no `index_treatment` or `comparator_treatment`, and there are
#'   three tables, all in input order:
#'   \describe{
#'     \item{`treatments`}{`trt` (integer code), `treatment` (label),
#'       `n_studies`, `n_arms`, `n` (patients over its arms).}
#'     \item{`studies`}{`study` (label), `type` (`"ipd"` or `"agd"`),
#'       `source` (position of the source within its type), `n_arms`, `n`.}
#'     \item{`arms`}{`arm` (integer code), `study`, `treatment`, `trt`,
#'       `type`, `source`, `n` (patients: individual rows, the sum of the
#'       aggregate rows' sample sizes, or the reconstructed rows; `NA` for
#'       aggregate rows without a sample size), `n_rows` (rows of the
#'       likelihood).}
#'   }
#'   `ipd$data` and `agd$data` (and `agd$pseudo_ipd` for survival) are then the
#'   sources' rows stacked, with three more columns:
#'   `.arm` (the arm code; for reconstructed survival data it replaces the
#'   arm label), `.source` (the source position) and, on rows from
#'   [set_agd()], `.table` (the table a row belongs to; one table per arm for
#'   now). The survival arm table `agd$data` gets `.arm` and `.source` only.
#'   Ordered data also carry `categories`, at the top and in `ipd` and `agd`.
#' @export
#'
#' @examples
#' \dontrun{
#' dat <- combine_data(ipd, agd)
#'
#' # Several sources
#' dat <- combine_data(ipd = list(ipd_a, ipd_b), agd = list(agd_c, agd_d))
#' summary(dat)
#' }
combine_data <- function(ipd = NULL, agd = NULL) {
  if (.has_imputations(ipd)) return(.combine_imputations(ipd, agd))
  ipd_list <- .as_source_list(ipd, "mlumr_ipd", "`ipd` must be created with set_ipd()")
  agd_list <- .as_source_list(agd, "mlumr_agd", "`agd` must be created with set_agd() or set_agd_surv()")
  .check_source_labels(c(ipd_list, agd_list))
  .check_time_units(c(ipd_list, agd_list))
  if (!.is_two_treatment_input(ipd_list, agd_list)) {
    return(.combine_network(ipd_list, agd_list))
  }
  ipd <- ipd_list[[1L]]
  agd <- agd_list[[1L]]

  .check_source_families(list(ipd), list(agd))
  .check_rate_row_populations(agd, network = FALSE)

  if (!identical(sort(ipd$covariates), sort(agd$covariates))) {
    stop("Covariates must match between IPD and AgD", call. = FALSE)
  }

  # A shared treatment label never reaches this point: one treatment in two
  # sources is the second shape, which the fitting functions refuse rather
  # than read a baseline difference between the studies as a treatment effect.

  # A shared study label is likely a data-entry error.
  shared_studies <- intersect(unique(ipd$data[[".study"]]),
                              unique(agd$data[[".study"]]))
  if (length(shared_studies) > 0) {
    msg <- paste0(
      "IPD and AgD share study label(s): %s. An unanchored comparison normally ",
      "draws IPD and AgD from different studies; check the `study` columns."
    )
    warning(sprintf(msg, paste(shared_studies, collapse = ", ")), call. = FALSE)
  }

  out <- list(
    ipd = ipd,
    agd = agd,
    family = ipd$family,
    covariates = ipd$covariates,
    n_covariates = length(ipd$covariates),
    treatments = c(ipd$treatment, agd$treatment),
    index_treatment = ipd$treatment,
    comparator_treatment = agd$treatment,
    has_integration = FALSE
  )

  class(out) <- c("mlumr_data", "list")
  .without_covariates(out)
}

#' Refuse labels of different sources that differ only in white space
#' @noRd
.check_source_labels <- function(sources) {
  labels <- function(col) {
    unlist(lapply(sources, function(s) {
      unique(as.character(.likelihood_rows(s)[[col]]))
    }))
  }
  .refuse_space_variants(labels(".trt"), "treatment")
  .refuse_space_variants(labels(".study"), "study")
}

#' Stop a function that reads covariates on data without any
#' @param data An `mlumr_data` object, or anything else, which passes here
#'   and is refused by the function's own checks.
#' @param fn The function's name.
#' @param why What it does with them.
#' @param instead What to use, as a sentence after a space.
#' @noRd
.require_covariates <- function(data, fn, why, instead = "") {
  if (inherits(data, "mlumr_data") && !length(data$covariates)) {
    stop(sprintf("%s() %s, and these data have no covariates.%s", fn, why,
                 instead), call. = FALSE)
  }
  invisible(TRUE)
}

#' Give data with no covariates their integration points: one point of no
#' coordinates per aggregate row, so that add_integration() is not needed
#' @noRd
.without_covariates <- function(data) {
  if (data$n_covariates > 0L || is.null(data$agd)) return(data)
  .attach_integration_points(
    data, array(numeric(0), c(nrow(data$agd$data), 1L, 0L)), 1L,
    cor = NULL, copula_cor = NULL, cor_adjust = NULL
  )
}


#' Pairs of patient-level and aggregate families fitted on one scale
#'
#' One row per pair, the patient-level family first. A binomial side has a
#' complementary log-log link and a follow-up time, so that its linear
#' predictor is a log hazard, the log rate of the count side.
#' @noRd
.likelihood_pairs <- rbind(
  c("binomial", "poisson"),
  c("poisson", "binomial"),
  c("negbinomial", "poisson"),
  c("poisson", "negbinomial")
)

#' Is this pair of families one of `.likelihood_pairs`?
#' @noRd
.is_likelihood_pair <- function(ipd_family, agd_family) {
  any(.likelihood_pairs[, 1L] == ipd_family &
        .likelihood_pairs[, 2L] == agd_family)
}

#' The likelihood of the aggregate rows
#'
#' The aggregate side's own family, which differs from `data$family` when the
#' data pair two families, or the binary likelihood `agd_likelihood` asks
#' for on binary rows (`"binomial2"`, `"binomial_moments"`,
#' `"binomial_exact"`). The identification checks read it to tell rows that match
#' their variance (`.agd_rows_match_variance()`) from rows read through their
#' mean alone.
#' @param agd_likelihood The `agd_likelihood` of [mlumr()], or `NULL`.
#' @noRd
.agd_row_likelihood <- function(data, agd_likelihood = NULL) {
  agd <- data$agd$family %||% data$family %||% "binomial"
  if (agd == "binomial" && length(agd_likelihood) == 1L &&
        agd_likelihood %in% .agd_likelihood_names) {
    return(agd_likelihood)
  }
  agd
}

#' Are the aggregate rows binary rows paired with counts?
#'
#' Such rows carry a follow-up time and enter a count fit by their
#' person-time. Decided by the families of the two sides, which
#' combine_data() has checked against the `follow_up` each source was built
#' with, never by a column name.
#' @noRd
.agd_rows_timed <- function(data) {
  ipd <- data$family %||% "binomial"
  identical(.agd_row_likelihood(data), "binomial") && ipd != "binomial" &&
    .is_likelihood_pair(ipd, "binomial")
}

#' Check the families of the patient-level and the aggregate sources
#'
#' The sources of one kind share one family. The two kinds share it too, or
#' form one of `.likelihood_pairs`, in which case every binomial source has a
#' follow-up time; binomial data without a count side have none.
#' @param ipd_list,agd_list Lists of sources, either possibly empty.
#' @param ipd_labels,agd_labels Labels of the sources for the messages.
#' @noRd
.check_source_families <- function(ipd_list, agd_list,
                                   ipd_labels = "IPD", agd_labels = "AgD") {
  one_family <- function(srcs, labels) {
    fams <- vapply(srcs, function(s) s$family, character(1))
    if (length(unique(fams)) > 1L) {
      stop(sprintf(paste0("Sources differ in outcome family: %s. All ",
                          "patient-level sources must have one family, and ",
                          "all aggregate sources one family."),
                   paste(sprintf("%s '%s'", labels, fams), collapse = ", ")),
           call. = FALSE)
    }
    fams[1L]
  }
  ipd_family <- if (length(ipd_list)) one_family(ipd_list, ipd_labels)
  agd_family <- if (length(agd_list)) one_family(agd_list, agd_labels)
  mixed <- !is.null(ipd_family) && !is.null(agd_family) &&
    ipd_family != agd_family
  if (mixed && "ordered" %in% c(ipd_family, agd_family)) {
    stop(sprintf(paste0(
      "Family mismatch: IPD uses '%s' but AgD uses '%s'. Ordered outcomes ",
      "combine with ordered outcomes only. A binary aggregate row (r of n ",
      "patients reached a category or above) is an ordered row with two ",
      "reported groups: declare it with set_agd(family = \"ordered\"), n - r ",
      "in the first category's column, r in that category's column and NA ",
      "in the others."
    ), ipd_family, agd_family), call. = FALSE)
  }
  if (mixed && !.is_likelihood_pair(ipd_family, agd_family)) {
    msg <- paste0(
      "Family mismatch: IPD uses '%s' but AgD uses '%s'. Patient-level and ",
      "aggregate data may differ in family only in these pairs (IPD / AgD): ",
      "%s."
    )
    allowed <- paste(.likelihood_pairs[, 1L], .likelihood_pairs[, 2L],
                     sep = " / ", collapse = ", ")
    stop(sprintf(msg, ipd_family, agd_family, allowed), call. = FALSE)
  }
  srcs <- c(ipd_list, agd_list)
  labels <- c(ipd_labels, agd_labels)[seq_along(srcs)]
  binomial <- vapply(srcs, function(s) identical(s$family, "binomial"),
                     logical(1))
  # Timed by the `follow_up` argument the source was built with, which
  # set_ipd() and set_agd() record; never by a column name.
  timed <- vapply(srcs, function(s) !is.null(s[["follow_up"]]), logical(1))
  count_side <- mixed && "binomial" %in% c(ipd_family, agd_family)
  if (count_side && any(binomial & !timed)) {
    msg <- paste0(
      "Binary data paired with count data need `follow_up`, the follow-up ",
      "time of each patient (set_ipd()) or aggregate row (set_agd()): %s ",
      "has none."
    )
    stop(sprintf(msg, paste(labels[binomial & !timed], collapse = ", ")),
         call. = FALSE)
  }
  if (!count_side && any(timed)) {
    msg <- paste0(
      "`follow_up` (in %s) is read only when binary data are paired with ",
      "count data, whose rate it puts on the scale of the binary outcome. ",
      "Set up the binary data without it."
    )
    stop(sprintf(msg, paste(labels[timed], collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' @method print mlumr_data
#' @export
print.mlumr_data <- function(x, ...) {
  family <- x$family %||% "binomial"
  agd_family <- .agd_row_likelihood(x)
  label <- .data_family_label(family, agd_family)
  cat(sprintf("Unanchored Comparison Data (%s)\n", label))
  cat("====================================\n\n")
  if (.is_network_data(x)) {
    .print_network_data(x)
    return(invisible(x))
  }
  trt <- .treatment_labels(x)
  cat("Index treatment (IPD):", trt[1], "\n")
  cat("  N =", x$ipd$n, "\n")

  if (family == "binomial") {
    cat("  Events =", x$ipd$n_events,
        sprintf("(%.1f%%)", 100 * x$ipd$n_events / x$ipd$n), "\n\n")
  } else if (family == "normal") {
    cat(sprintf("  Mean outcome = %.3f (SD = %.3f)\n\n",
                x$ipd$mean_outcome, x$ipd$sd_outcome))
  } else if (family == "survival") {
    cat(sprintf("  Events = %d (%.1f%%), censored = %d\n\n",
                x$ipd$n_events, 100 * x$ipd$n_events / x$ipd$n,
                x$ipd$n - x$ipd$n_events))
  } else {
    cat(sprintf("  Total events = %d, Total exposure = %.1f\n\n",
                x$ipd$total_events, x$ipd$total_exposure))
  }

  cat("Comparator treatment (AgD):", trt[2], "\n")
  family <- agd_family
  if (family == "binomial") {
    cat("  N =", x$agd[["n"]], "\n")
    cat("  Events =", x$agd$n_events,
        sprintf("(%.1f%%)", 100 * x$agd$n_events / x$agd[["n"]]), "\n\n")
  } else if (family == "normal") {
    if (!is.null(x$agd[["n"]])) cat("  N =", x$agd[["n"]], "\n")
    cat(sprintf("  Mean outcome = %s, SE = %s\n\n",
                paste(round(x$agd$y, 3), collapse = ", "),
                paste(round(x$agd$se, 3), collapse = ", ")))
  } else if (family == "survival") {
    cat(sprintf("  Reconstructed pseudo-IPD: %d row(s)\n", x$agd$n_pseudo))
    cat(sprintf("  Events = %d (%.1f%%), censored = %d\n\n",
                x$agd$n_events, 100 * x$agd$n_events / x$agd$n_pseudo,
                x$agd$n_pseudo - x$agd$n_events))
  } else {
    # `[[` matches exactly: `$n` would read `n_events` when no `n` is stored.
    if (!is.null(x$agd[["n"]])) cat("  N =", sum(x$agd[["n"]]), "\n")
    cat(sprintf("  Total events = %d, Total exposure = %.1f\n\n",
                sum(x$agd$n_events), sum(x$agd$total_exposure)))
  }

  .print_covariates_and_integration(x)
  invisible(x)
}

#' Covariate and integration lines shared by both shapes
#' @noRd
.print_covariates_and_integration <- function(x) {
  .print_subgroup_left_out(x)
  if (!x$n_covariates) {
    cat("Covariates: none (an unadjusted comparison)\n")
    return(invisible(x))
  }
  cat("Covariates (", x$n_covariates, "):",
      paste(x$covariates, collapse = ", "), "\n")
  if (x$has_integration) {
    cat("Integration points:", x$n_int, "(QMC with Gaussian copula)\n")
  } else if (is.null(x$agd)) {
    cat("Integration points: none (no aggregate rows)\n")
  } else {
    cat("Integration points: not yet added (use add_integration())\n")
  }
  invisible(x)
}

#' Display label of the families of combined data, one per side when they
#' differ
#' @noRd
.data_family_label <- function(family, agd_family = family) {
  if (identical(agd_family, family)) return(.family_label(family))
  sprintf("%s IPD, %s AgD", .family_label(family), .family_label(agd_family))
}

#' Display label of an outcome family
#' @noRd
.family_label <- function(family) {
  switch(family,
    binomial = "Binary",
    normal   = "Continuous",
    poisson  = "Count",
    negbinomial = "Count, negative binomial",
    survival = "Time-to-event",
    ordered = "Ordered categorical"
  )
}
