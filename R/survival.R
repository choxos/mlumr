#' Convert a time column, refusing a factor
#'
#' `as.numeric()` on a factor returns its level codes, which look like
#' plausible times and pass every later check.
#' @noRd
.reject_factor_time <- function(x, nm) {
  if (is.factor(x)) {
    stop("`", nm, "` is a factor; as.numeric() would use its level codes ",
         "rather than the times shown. Convert explicitly, e.g. ",
         "as.numeric(as.character(", nm, ")).", call. = FALSE)
  }
  as.numeric(x)
}


#' The unit of a time column, `NULL` for plain numbers
#' @noRd
.time_unit <- function(x) if (inherits(x, "difftime")) attr(x, "units")


#' Entry times in the unit of the event times
#'
#' Two columns of class `difftime` can be in different units, so the numbers
#' they hold cannot be compared as they are.
#' @param x The entry times.
#' @param nm Name of their column.
#' @param unit Unit of the event times, or `NULL`.
#' @noRd
.entry_in_unit <- function(x, nm, unit) {
  own <- .time_unit(x)
  if (!is.null(own) && !is.null(unit)) return(as.numeric(x, units = unit))
  out <- .reject_factor_time(x, nm)
  # Zero is zero in every unit.
  if (!identical(own, unit) && any(out != 0, na.rm = TRUE)) {
    says <- function(u) if (is.null(u)) "have no unit" else paste("are in", u)
    stop(sprintf(paste0("The event times %s and the times in `%s` %s. Give ",
                        "both as difftime or both as numbers in one unit."),
                 says(unit), nm, says(own)), call. = FALSE)
  }
  out
}


#' Refuse sources whose survival times are in different units
#'
#' Times given as `difftime` have a unit and are read in it, so two sources
#' can hold the same durations as different numbers.
#' @param sources A list of sources.
#' @noRd
.check_time_units <- function(sources) {
  sources <- Filter(function(s) identical(s$family, "survival"), sources)
  unit <- vapply(sources, function(s) s[["time_unit"]] %||% NA_character_,
                 character(1))
  if (length(unique(unit)) > 1L) {
    trt <- vapply(sources, function(s) {
      paste(unique(s$treatment), collapse = ", ")
    }, character(1))
    has <- ifelse(is.na(unit), "have no unit", paste("are in", unit))
    stop(sprintf(paste0("The survival times of the sources are in different ",
                        "units: those of %s. Give every source its times in ",
                        "one unit, as difftime (`units(x) <- \"days\"`) or ",
                        "as numbers (`as.numeric(x, units = \"days\")`)."),
                 paste(sprintf("'%s' %s", trt, has), collapse = ", those of ")),
         call. = FALSE)
  }
  invisible(TRUE)
}


#' Parse survival outcome columns into mlumr's internal contract
#'
#' Maps either a [survival::Surv()] object or character column names to the
#' internal columns `.time`, `.start_time`, `.delay_time`, `.status` with status
#' codes `0` = right-censored, `1` = event, `2` = left-censored,
#' `3` = interval-censored.
#'
#' @param data Source data frame (used for the character-column route).
#' @param Surv An optional `survival::Surv()` object.
#' @param time,status,entry_time Character column names (character route). Only
#'   right-censoring (status `0`/`1`) and optional delayed entry are supported
#'   via this route; use a `Surv` object for left/interval censoring.
#' @return A data frame with `.time`, `.start_time`, `.delay_time`, `.status`,
#'   and the attribute `time_unit` where the times have a unit. A `Surv` object
#'   of two times (interval, or start and stop) keeps the unit of its first
#'   time at most.
#' @noRd
.get_surv_data <- function(data, Surv = NULL, time = NULL, status = NULL,
                           entry_time = NULL) {
  if (!is.null(Surv)) {
    # survival::is.Surv() is the one use that justifies the survival import.
    if (!survival::is.Surv(Surv)) {
      stop("`Surv` must be a survival::Surv() object", call. = FALSE)
    }
    sm <- unclass(Surv)
    # Surv() drops the class of a difftime and records its unit here.
    unit <- attr(Surv, "inputAttributes")[["time"]][["units"]]
    if (!is.character(unit)) unit <- NULL
    type <- attr(Surv, "type")
    n <- nrow(sm)
    # A shorter Surv would be recycled across the data rows downstream.
    if (!is.null(data) && n != nrow(data)) {
      stop(sprintf(paste0("`Surv` object has %d row(s) but `data` has %d ",
                          "row(s); they must match exactly."),
                   n, nrow(data)), call. = FALSE)
    }
    out <- data.frame(
      .time = rep(NA_real_, n), .start_time = rep(0, n),
      .delay_time = rep(0, n), .status = rep(NA_integer_, n)
    )
    if (type == "right") {
      out[[".time"]] <- as.numeric(sm[, "time"])
      out[[".status"]] <- ifelse(sm[, "status"] == 1, 1L, 0L)
    } else if (type == "counting") {
      out[[".delay_time"]] <- as.numeric(sm[, "start"])
      out[[".time"]] <- as.numeric(sm[, "stop"])
      out[[".status"]] <- ifelse(sm[, "status"] == 1, 1L, 0L)
    } else if (type == "left") {
      out[[".time"]] <- as.numeric(sm[, "time"])
      out[[".status"]] <- ifelse(sm[, "status"] == 1, 1L, 2L)
    } else if (type %in% c("interval", "interval2")) {
      st <- as.integer(sm[, "status"])
      t1 <- as.numeric(sm[, "time1"])
      t2 <- as.numeric(sm[, "time2"])
      out[[".status"]] <- st
      out[[".time"]] <- ifelse(st == 3L, t2, t1)
      out[[".start_time"]] <- ifelse(st == 3L, t1, 0)
    } else {
      stop(sprintf("Unsupported Surv type: '%s'", type), call. = FALSE)
    }
    # A counting-type Surv already carries the entry time; for the other types
    # `entry_time` supplies `.delay_time`.
    if (!is.null(entry_time)) {
      if (type == "counting") {
        stop("Delayed entry is already encoded in the counting-type Surv() ",
             "`start` column; do not also pass `entry_time`.", call. = FALSE)
      }
      if (!entry_time %in% names(data)) {
        stop(sprintf("`entry_time` column '%s' not found in `data`", entry_time),
             call. = FALSE)
      }
      out[[".delay_time"]] <- .entry_in_unit(data[[entry_time]], entry_time,
                                             unit)
    }
    attr(out, "time_unit") <- unit
    return(out)
  }

  if (is.null(time) || is.null(status)) {
    stop("Provide either a `Surv` object or both `time` and `status` columns",
         call. = FALSE)
  }
  time_vals <- .reject_factor_time(data[[time]], time)
  status_raw <- data[[status]]
  # A factor with the single level "0" has level codes of 1, which the 0/1
  # check below would accept as events.
  if (is.factor(status_raw)) {
    stop("`", status, "` is a factor; as.numeric() would use its level codes ",
         "rather than the values shown, and a single-level factor would map ",
         "every row to 1. Convert explicitly, e.g. as.numeric(as.character(",
         status, ")).", call. = FALSE)
  }
  status_num <- if (is.logical(status_raw)) {
    as.integer(status_raw)
  } else {
    as.numeric(status_raw)
  }
  # The column route supports right-censoring only.
  non_na <- status_num[!is.na(status_num)]
  if (length(non_na) > 0L && !all(non_na %in% c(0, 1))) {
    stop("`status` must be 0/1 (or logical) for the column route. For left- or ",
         "interval-censoring or delayed entry, pass a survival::Surv() object.",
         call. = FALSE)
  }
  delay <- if (!is.null(entry_time)) {
    .entry_in_unit(data[[entry_time]], entry_time, .time_unit(data[[time]]))
  } else {
    rep(0, length(time_vals))
  }
  out <- data.frame(
    .time = time_vals,
    .start_time = rep(0, length(time_vals)),
    .delay_time = delay,
    .status = ifelse(status_num == 1, 1L, 0L),
    stringsAsFactors = FALSE
  )
  attr(out, "time_unit") <- .time_unit(data[[time]])
  out
}


#' Validate parsed survival times and status codes
#' @noRd
.validate_survival_times <- function(time, start_time, delay_time, status, label) {
  if (any(is.na(time)) || any(is.na(status))) {
    stop(sprintf("%s survival times/status must not contain NA", label),
         call. = FALSE)
  }
  if (any(!is.finite(time)) || any(time <= 0)) {
    stop(sprintf("%s survival times must be finite and strictly positive", label),
         call. = FALSE)
  }
  if (!all(status %in% c(0L, 1L, 2L, 3L))) {
    stop(sprintf("%s status must be coded 0 (right), 1 (event), 2 (left), 3 (interval)",
                 label), call. = FALSE)
  }
  if (any(!is.finite(delay_time)) || any(delay_time < 0)) {
    stop(sprintf("%s delayed-entry times must be finite and non-negative", label),
         call. = FALSE)
  }
  if (any(delay_time >= time)) {
    stop(sprintf("%s delayed-entry times must be earlier than event/censoring times",
                 label), call. = FALSE)
  }
  interval <- status == 3L
  if (any(interval) && any(start_time[interval] >= time[interval])) {
    stop(sprintf("%s interval lower bounds must be earlier than upper bounds",
                 label), call. = FALSE)
  }
  # Left-censoring with delayed entry is handled by the likelihood as interval
  # censoring on (delay, time]. An interval-censored lower bound cannot precede
  # the entry time.
  if (any(interval & start_time < delay_time)) {
    msg <- paste0(
      "%s has interval-censored observations (status 3) whose interval lower ",
      "bound precedes the delayed-entry time; the lower bound must be at or ",
      "after the entry time."
    )
    stop(sprintf(msg, label), call. = FALSE)
  }
  invisible(TRUE)
}


#' Set up survival IPD (internal; dispatched from [set_ipd()])
#' @noRd
.set_ipd_survival <- function(data, treatment, covariates, study,
                              Surv, time, status, entry_time) {
  .validate_non_empty_data(data, "IPD")

  surv_cols <- if (is.null(Surv)) {
    c(time, status, entry_time)
  } else {
    intersect(entry_time, names(data))
  }
  required_cols <- c(treatment, covariates, surv_cols, study)
  .check_required_columns(data, required_cols)
  .validate_reserved_internal_names(covariates, "Covariate name(s)",
                                    .reserved_columns$ipd_survival)
  .validate_ipd_covariates(data, covariates)

  surv_df <- .get_surv_data(data, Surv = Surv, time = time, status = status,
                            entry_time = entry_time)

  ipd_data <- data.frame(
    .study = if (!is.null(study)) {
      .require_identity(data[[study]], "study", study)
    } else {
      "IPD_Study"
    },
    # Before the complete-case filter below, which would drop such rows.
    .trt = .require_identity(data[[treatment]], "treatment", treatment),
    stringsAsFactors = FALSE
  )
  ipd_data <- cbind(ipd_data, surv_df)
  for (cov in covariates) ipd_data[[cov]] <- data[[cov]]

  # Drop incomplete rows with a warning, as the non-survival path does.
  keep <- stats::complete.cases(ipd_data[, c(".study", ".trt", ".time",
                                             ".start_time", ".delay_time",
                                             ".status", covariates)])
  if (!all(keep)) {
    warning(sprintf("%d rows with missing values will be excluded", sum(!keep)),
            call. = FALSE)
    ipd_data <- ipd_data[keep, , drop = FALSE]
  }
  .validate_complete_rows_remain(ipd_data, "IPD")
  .validate_survival_times(ipd_data[[".time"]], ipd_data[[".start_time"]],
                           ipd_data[[".delay_time"]], ipd_data[[".status"]],
                           "IPD")
  .validate_treatment_labels(ipd_data, ".trt", "IPD", !is.null(study))
  .warn_constant_ipd_covariates(ipd_data, covariates)

  out <- list(
    data = ipd_data,
    n = nrow(ipd_data),
    treatment = unique(ipd_data[[".trt"]]),
    covariates = covariates,
    family = "survival",
    type = "ipd",
    # Statuses 2 and 3 are left- and interval-censored failures: the event is
    # known to have occurred, only its time is not. Counting status 1 alone
    # reported n_events = 0 for a fully interval-censored arm.
    n_events = sum(ipd_data[[".status"]] != 0L)
  )
  out$time_unit <- attr(surv_df, "time_unit")
  class(out) <- c("mlumr_ipd", "list")
  out
}


#' Set up aggregate survival data (reconstructed pseudo-IPD)
#'
#' Prepare comparator aggregate survival data for an unanchored indirect
#' comparison. The comparator arm is supplied as **reconstructed pseudo-IPD**
#' (event/censoring times digitized from a published Kaplan-Meier curve, e.g.
#' via the Guyot algorithm) together with summary covariate moments
#' (means/SDs). The Stan model integrates the comparator likelihood over the
#' covariate distribution implied by those moments.
#'
#' @section Reconstruction uncertainty is not propagated:
#' The pseudo-individual records enter the likelihood as observed data, so
#' credible intervals are conditional on this one reconstruction and narrower
#' than the evidence supports. Treat the reconstruction as an analysis choice:
#' digitize the curve more than once or perturb the points within their
#' reading error, refit, and report the spread across refits beside the
#' within-fit interval.
#'
#' @param data Data frame of reconstructed pseudo-IPD (one row per
#'   pseudo-individual).
#' @param treatment Column name for the treatment. Several treatments are
#'   several arms, each identified by `arm` (or by `study` when `arm` is not
#'   given). Missing or empty labels are refused.
#' @param Surv Optional [survival::Surv()] object describing the outcome. Use
#'   this for left/interval censoring or delayed entry.
#' @param time,status,entry_time Character column names as an alternative to
#'   `Surv` (right-censoring with status `0`/`1`, plus optional delayed entry).
#'   Times of class `difftime` are read as in [set_ipd()].
#' @param cov_means Character vector of covariate mean/proportion column names
#'   (constant within each arm). Suffixes `_mean`/`_prop` are stripped to match
#'   the IPD covariate names. `NULL`, the default, or `character(0)` declares
#'   no covariates.
#' @param cov_sds Character vector of covariate SD column names (`NA` for binary
#'   covariates). `NULL` treats all covariates as binary.
#' @param cov_types Character vector of `"continuous"`/`"binary"` per covariate.
#'   If `NULL`, inferred from the presence of an SD column.
#' @param study Optional study identifier column. Missing or empty labels
#'   are refused, here and in `arm`.
#' @param arm Optional arm identifier column. An arm is one reconstructed
#'   curve from one study on one treatment, so each arm label must have one
#'   study and one treatment, and no two arm labels may share both. Without
#'   `arm`, each study is one arm; without either, all rows are one arm. Data
#'   with more than one arm give [combine_data()] data of the second shape,
#'   which [mlumr()] fits arm by arm: each arm is weighted in its study
#'   population by its pseudo-individuals and takes the baseline shape of
#'   its group under `aux_by` (see the section on survival data of several
#'   treatments in [mlumr()]).
#' @param subgroup Not supported: subgroup tables ([set_agd()]) are declared
#'   for binomial, normal, Poisson, negative binomial and ordered rows, and
#'   survival aggregate data are refused by name. Must be `NULL`.
#'
#' @details
#' Under delayed entry the comparator likelihood conditions each integration
#' point on survival to its entry time and then averages, so `cov_means`,
#' `cov_sds` and the distributions [add_integration()] builds must describe
#' the population observed at entry (those in the risk set), not a baseline
#' population before selection. With varying entry times that population can
#' differ by entry time while the model has one distribution per arm; pooled
#' summaries are right only under a common entry time or when the covariate
#' distribution among those observed at entry is the same at every entry
#' time. Neither condition is checkable from the summaries supplied. Delayed
#' entry in the individual arm is unaffected.
#'
#' @return An object of class `mlumr_agd_surv` (also inheriting `mlumr_agd`).
#'   A covariate cannot be named as an internal column, and a column of class
#'   `integer64` is read as the doubles it converts to, and one that only
#'   labels studies, arms or treatments as its digits.
#' @seealso [set_agd()] for non-survival aggregate data;
#'   `multinma::set_agd_surv()` is the ML-NMR equivalent.
#' @export
#'
#' @examples
#' \dontrun{
#' agd <- set_agd_surv(
#'   data = comparator_km,
#'   treatment = "trt",
#'   time = "time", status = "status",
#'   cov_means = c("age_mean", "male_prop"),
#'   cov_sds = c("age_sd", NA),
#'   cov_types = c("continuous", "binary")
#' )
#' }
set_agd_surv <- function(data, treatment, Surv = NULL,
                         time = NULL, status = NULL, entry_time = NULL,
                         cov_means = NULL, cov_sds = NULL, cov_types = NULL,
                         study = NULL, arm = NULL, subgroup = NULL) {
  if (!is.null(subgroup)) {
    stop("Subgroup tables are declared for binomial, normal, Poisson, ",
         "negative binomial and ordered aggregate rows; survival aggregate data are ",
         "reconstructed patients of one arm, and tables of them are not ",
         "supported.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame", call. = FALSE)
  }
  data <- .as_double_columns(data, c(time, status, entry_time, cov_means,
                                     cov_sds))
  .validate_non_empty_data(data, "AgD survival")
  cov_means <- .model_covariates(cov_means, "cov_means")

  spec <- .agd_covariate_spec(cov_means, cov_sds, cov_types)
  cov_sds <- spec$cov_sds
  cov_types <- spec$cov_types
  cov_names <- spec$cov_names

  surv_cols <- if (is.null(Surv)) {
    c(time, status, entry_time)
  } else {
    intersect(entry_time, names(data))
  }
  required_cols <- c(treatment, cov_means, cov_sds[!is.na(cov_sds)],
                     surv_cols, study, arm)
  .check_required_columns(data, required_cols)
  trt_vec <- .require_identity(data[[treatment]], "treatment", treatment)
  # Several treatments are several arms; the arm check below names the fix.
  .validate_treatment_labels(data, treatment, "AgD survival", TRUE)
  .validate_reserved_internal_names(cov_names, "Covariate name(s)",
                                    .reserved_columns$agd_survival)
  .validate_agd_covariate_names(cov_means)
  .validate_agd_covariates(data, cov_means, cov_sds)
  .validate_agd_cov_types(cov_types)
  .validate_agd_binary_covariates(data, cov_means, cov_sds, cov_types)

  surv_df <- .get_surv_data(data, Surv = Surv, time = time, status = status,
                            entry_time = entry_time)
  .validate_survival_times(surv_df[[".time"]], surv_df[[".start_time"]],
                           surv_df[[".delay_time"]], surv_df[[".status"]],
                           "AgD")

  arm_vec <- if (!is.null(arm)) {
    .require_identity(data[[arm]], "arm", arm)
  } else if (!is.null(study)) {
    .require_identity(data[[study]], "study", study)
  } else {
    rep("AgD_Arm", nrow(data))
  }
  study_vec <- if (!is.null(study)) {
    .require_identity(data[[study]], "study", study)
  } else {
    arm_vec
  }

  pseudo_ipd <- data.frame(
    .study = study_vec, .trt = trt_vec, .arm = arm_vec,
    .time = surv_df[[".time"]], .start_time = surv_df[[".start_time"]],
    .delay_time = surv_df[[".delay_time"]], .status = surv_df[[".status"]],
    stringsAsFactors = FALSE
  )

  arms <- unique(arm_vec)
  # An arm is one reconstructed curve from one study on one treatment. With
  # several arms the combined data are of the shape that mlumr() does not fit
  # yet, so no arm is ever averaged into another with weights nobody chose.
  .require_single_identity(study_vec, arm_vec, "study")
  .require_single_identity(trt_vec, arm_vec, "treatment")
  .require_distinct_arms(arms, arm_vec, study_vec, trt_vec)
  arm_summary <- .build_arm_summary(data, arms, arm_vec, study_vec, trt_vec,
                                    cov_means, cov_sds, cov_names)
  cov_info <- .agd_cov_info(cov_names, cov_sds, cov_types)

  out <- list(
    data = arm_summary,
    pseudo_ipd = pseudo_ipd,
    treatment = unique(trt_vec),
    covariates = cov_names,
    cov_info = cov_info,
    family = "survival",
    type = "agd",
    n_arms = length(arms),
    n_pseudo = nrow(pseudo_ipd),
    n_events = sum(pseudo_ipd[[".status"]] != 0L)
  )
  out$time_unit <- attr(surv_df, "time_unit")
  class(out) <- c("mlumr_agd_surv", "mlumr_agd", "list")
  out
}


#' Refuse a missing or empty grouping identifier
#'
#' A missing identifier matches no rows, so the arm summary would be all NA,
#' and an aggregate row without a study gets no integration specification.
#' Distinct values that print as one label (doubles 1e15 and 1e15 + 1 both
#' print as "1e+15") would merge their rows, so they are refused. A whole
#' number that does not print in full is refused also when the column holds no
#' other: another source may hold the number it prints as.
#' @param x The identifier column.
#' @param arg Name of the argument that named the column, for the message.
#' @param col Name of the column.
#' @return `as.character(x)`.
#' @noRd
.require_identity <- function(x, arg, col) {
  values <- x
  x <- as.character(x)
  if (length(unique(x)) < length(unique(values))) {
    stop(sprintf(paste0("`%s`: column '%s' holds distinct values that print ",
                        "as one label, so their rows would be merged. Give ",
                        "the labels as character."), arg, col), call. = FALSE)
  }
  if (is.numeric(values) && !is.object(values)) {
    cut <- which(is.finite(values) & values == trunc(values) &
                   suppressWarnings(as.numeric(x)) != values)
    if (length(cut)) {
      stop(sprintf(paste0("`%s`: column '%s' holds the whole number %s, which ",
                          "does not print in full as a label (\"%s\"), so ",
                          "another number can have the same label. Give the ",
                          "labels as character."),
                   arg, col, sprintf("%.0f", values[cut[1L]]), x[cut[1L]]),
           call. = FALSE)
    }
  }
  bad <- which(is.na(x) | !nzchar(trimws(x)))
  if (length(bad)) {
    shown <- paste(utils::head(bad, 10L), collapse = ", ")
    if (length(bad) > 10L) {
      shown <- sprintf("%s and %d more", shown, length(bad) - 10L)
    }
    stop(sprintf(paste0("`%s` must not contain missing values or empty ",
                        "labels: column '%s' has no label in row(s) %s. It ",
                        "identifies which rows belong together."),
                 arg, col, shown), call. = FALSE)
  }
  .refuse_space_variants(x, arg)
  x
}


#' Refuse labels that differ only in the white space around them
#'
#' They print alike and were surely meant as one label, but compare as two:
#' two sources of one treatment would be fitted as two treatments.
#' @param x Labels, as character.
#' @param what What they label: `"treatment"`, `"study"` or `"arm"`.
#' @noRd
.refuse_space_variants <- function(x, what) {
  x <- unique(x)
  bare <- trimws(x, whitespace = "[\\h\\v]")
  twice <- bare[duplicated(bare)]
  if (length(twice)) {
    stop(sprintf(paste0("The %s labels %s differ only in the white space ",
                        "around them. Give one label if they name one %s, and ",
                        "labels that differ otherwise if they do not."), what,
                 paste0("\"", x[bare == twice[1L]], "\"", collapse = " and "),
                 what), call. = FALSE)
  }
  invisible(TRUE)
}


#' Refuse an arm that spans more than one study
#'
#' @param values The identifier to check within each arm.
#' @param arm_vec Arm labels.
#' @param label Name of the identifier, for the message.
#' @noRd
.require_single_identity <- function(values, arm_vec, label) {
  for (a in unique(arm_vec)) {
    vals <- unique(values[arm_vec == a])
    if (length(vals) > 1L) {
      stop(sprintf(paste0("Arm '%s' spans more than one %s (%s). An arm is one ",
                          "reconstructed curve from one study on one ",
                          "treatment; give each its own `arm` label."),
                   a, label, paste(sQuote(vals), collapse = ", ")),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}


#' Refuse two arm labels for one treatment in one study
#'
#' Two curves for the same treatment in the same study would be one arm of
#' the combined data counted twice.
#' @noRd
.require_distinct_arms <- function(arms, arm_vec, study_vec, trt_vec) {
  first <- match(arms, arm_vec)
  key <- paste(study_vec[first], trt_vec[first], sep = "\r")
  dup <- key %in% key[duplicated(key)]
  if (any(dup)) {
    stop(sprintf(paste0("Arms %s are the same treatment in the same study. ",
                        "Give each curve its own study label, or keep one."),
                 paste(sQuote(arms[dup]), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}


#' Build the per-arm covariate-summary table for survival AgD
#' @noRd
.build_arm_summary <- function(data, arms, arm_vec, study_vec, trt_vec,
                               cov_means, cov_sds, cov_names) {
  rows <- lapply(arms, function(a) {
    idx <- which(arm_vec == a)
    row <- data.frame(
      .study = study_vec[idx[1]], .trt = trt_vec[idx[1]], .arm = a,
      stringsAsFactors = FALSE
    )
    for (i in seq_along(cov_means)) {
      mean_vals <- data[[cov_means[[i]]]][idx]
      if (length(unique(mean_vals)) > 1L) {
        stop(sprintf("Covariate '%s' must be constant within arm '%s'",
                     cov_means[[i]], a), call. = FALSE)
      }
      row[[paste0(cov_names[[i]], "_mean")]] <- mean_vals[1]
      if (!is.na(cov_sds[[i]])) {
        sd_vals <- data[[cov_sds[[i]]]][idx]
        if (length(unique(sd_vals)) > 1L) {
          stop(sprintf("Covariate SD '%s' must be constant within arm '%s'",
                       cov_sds[[i]], a), call. = FALSE)
        }
        row[[paste0(cov_names[[i]], "_sd")]] <- sd_vals[1]
      }
    }
    row
  })
  do.call(rbind, rows)
}


#' Resolve survival distribution metadata
#'
#' @param distribution One of the survival distribution strings (default
#'   `"weibull"`).
#' @return A list with the distribution name, `kind`
#'   (`"parametric"`/`"flexible"`), integer `dist_code` (1-9 for parametric,
#'   `NA` for flexible), `mspline_degree`, `is_ph` (proportional hazards flag),
#'   `n_aux` (number of shape parameters), and the Stan model `stan_prefix`.
#' @noRd
.survival_distribution_info <- function(distribution = NULL) {
  distribution <- distribution %||% "weibull"
  valid <- c("exponential", "weibull", "gompertz", "exponential-aft",
             "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma",
             "mspline", "pexp")
  if (!is.character(distribution) || length(distribution) != 1L ||
        !(distribution %in% valid)) {
    stop(sprintf("`distribution` must be one of: %s",
                 paste(valid, collapse = ", ")), call. = FALSE)
  }
  flexible <- distribution %in% c("mspline", "pexp")
  dist_code <- switch(distribution,
    exponential = 1L, weibull = 2L, gompertz = 3L,
    "exponential-aft" = 4L, "weibull-aft" = 5L, lognormal = 6L,
    loglogistic = 7L, gamma = 8L, gengamma = 9L,
    NA_integer_
  )
  n_aux <- switch(distribution,
    exponential = 0L, "exponential-aft" = 0L, gengamma = 2L,
    mspline = 0L, pexp = 0L, 1L
  )
  list(
    distribution = distribution,
    kind = if (flexible) "flexible" else "parametric",
    dist_code = dist_code,
    mspline_degree = switch(distribution, mspline = 3L, pexp = 0L, NA_integer_),
    is_ph = distribution %in% c("exponential", "weibull", "gompertz",
                                "mspline", "pexp"),
    n_aux = n_aux,
    stan_prefix = if (flexible) "mlumr_survival_mspline" else "mlumr_survival"
  )
}


#' @method print mlumr_agd_surv
#' @export
print.mlumr_agd_surv <- function(x, ...) {
  cat("Aggregate survival data (reconstructed pseudo-IPD)\n")
  cat("==================================================\n")
  cat("Comparator treatment:", x$treatment, "\n")
  cat(sprintf("  Arms = %d | pseudo-individuals = %d | events = %d\n",
              x$n_arms, x$n_pseudo, x$n_events))
  cat("  Covariates:", paste(x$covariates, collapse = ", "), "\n")
  invisible(x)
}


#' Does the baseline shape differ between strata?
#'
#' Several shape groups alone are not the question: the exponential has no
#' shape parameter to stratify, so `aux_by = ".study"` changes nothing there.
#' This mirrors the Stan gate `aux_group_of_mu[a] != aux_group_of_mu[r] &&
#' nonexp && dist <= 3`; the flexible models stratify their whole baseline.
#' Two-treatment fits made before the shape groups were sent carry
#' `n_strata` alone.
#'
#' @param object An `mlumr_fit` (survival family).
#' @return `TRUE` when the intercepts have different baseline shapes.
#' @noRd
.aux_shapes_differ <- function(object) {
  sd <- object$stan_data
  groups <- sd$aux_group_of_mu %||% c(1L, sd$n_strata %||% 1L)
  if (length(unique(groups)) <= 1L) return(FALSE)
  info <- object$surv_info
  if (is.null(info)) return(FALSE)
  identical(info$kind, "flexible") || (info$n_aux %||% 0L) > 0L
}

#' Do the marginal effects of a survival fit lose their closed form?
#'
#' Between intercepts of different baseline shapes ([.aux_shapes_differ()]),
#' or under shape regression (`aux_regression`), where the shape varies with
#' the covariates and the marginal hazard ratio at `t -> 0` is no longer
#' `log E[exp(eta_a)] - log E[exp(eta_r)]` (the points with the smallest
#' shape dominate it). The time ratio of an AFT fit is another question
#' ([.surv_scalar_label()]).
#' The conditional contrast at one profile is unaffected: both treatments
#' there have the profile's shape. This mirrors the Stan gate
#' `aux_group_of_mu[a] != aux_group_of_mu[r] || n_aux_cov > 0`.
#' @noRd
.marginal_shapes_differ <- function(object) {
  .aux_shapes_differ(object) || .has_aux_regression(object)
}


#' Label for the scalar survival treatment effect
#'
#' `delta_*` is a marginal log hazard ratio under proportional hazards, a
#' log time ratio for a shared-shape SPFA AFT fit, and otherwise a
#' location contrast that is not a time ratio: with different shapes there is no
#' constant acceleration factor, and in a relaxed fit the covariate term does
#' not cancel. A shape that depends on covariates but not on the treatment
#' keeps the time ratio: at every profile `x`,
#' `S_A(t | x) = S_B(t exp(-(mu_A - mu_B)) | x)`, since both treatments have
#' the shape of `x`, and so in the average over any population.
#' [marginal_effects()] and [prior_sensitivity()] both read this.
#'
#' @param object An `mlumr_fit` (survival family).
#' @param log_scale `TRUE` for the log-scale name (as stored in `delta_*`),
#'   `FALSE` for the natural-scale name [marginal_effects()] reports.
#' @return A list with `label`. The times of a hazard ratio come from
#'   `at_time` and the fit's shapes (`.surv_hr_times()`), not from here.
#' @noRd
.surv_scalar_label <- function(object, log_scale = FALSE) {
  is_ph <- isTRUE(object$surv_info$is_ph)
  relaxed <- identical(object$model %||% "spfa", "relaxed")
  if (is_ph) {
    list(label = if (log_scale) "LOG_HR" else "HR")
  } else if (.aux_shapes_differ(object) || relaxed) {
    list(label = if (log_scale) "DELTA_ETA" else "EXP_DELTA_ETA")
  } else {
    list(label = if (log_scale) "LOG_TR" else "TR")
  }
}

#' The one scalar `effect` name a survival fit can supply
#'
#' @param label The `label` from [.surv_scalar_label()] (natural scale).
#' @return One of `"hr"`, `"tr"`, `"exp_delta_eta"`.
#' @noRd
.surv_scalar_effect_name <- function(label) {
  switch(label, HR = "hr", TR = "tr", EXP_DELTA_ETA = "exp_delta_eta",
         stop("Unrecognized survival scalar label: ", label, call. = FALSE))
}

#' Message for an `effect` this survival fit cannot supply
#'
#' Says which scalar estimand the fit does have and why the requested one does
#' not exist for it.
#' @param effect The requested selector.
#' @param label,scalar_effect The fit's natural-scale label and its selector.
#' @param stratified `TRUE` when the baseline shapes differ by study.
#' @param valid_effects The accepted selectors for this fit.
#' @noRd
.surv_effect_scale_error <- function(effect, label, scalar_effect, stratified,
                                     valid_effects) {
  wrong_scalar <- effect %in% c("hr", "tr", "exp_delta_eta")
  if (!wrong_scalar) {
    return(sprintf("For survival family, `effect` must be one of: %s",
                   paste(valid_effects, collapse = ", ")))
  }
  if (identical(effect, "exp_delta_eta")) {
    return(paste0("`effect = \"exp_delta_eta\"` applies to an AFT fit whose ",
                  "shapes differ by study and, except at one covariate ",
                  "profile, to a relaxed AFT fit. This contrast is reported ",
                  "as ", label, "; request `effect = \"", scalar_effect,
                  "\"`."))
  }
  why <- switch(
    label,
    HR = "a proportional-hazards fit has a marginal hazard ratio, not a time ratio",
    TR = paste0("a shared-shape SPFA AFT fit has a time ratio, and its hazard ",
                "ratio is not constant in time"),
    EXP_DELTA_ETA = if (stratified) {
      "each study has its own AFT shape, so there is no constant acceleration factor"
    } else {
      paste0("this is a relaxed fit, so the covariate term does not cancel and ",
             "the time ratio varies by covariate profile")
    }
  )
  paste0("`effect = \"", effect, "\"` is not available for this fit: ", why,
         ". Request `effect = \"", scalar_effect, "\"`, `effect = \"rmstd\"` ",
         "or \"rmstr\", or conditional_effects() for profile-specific effects.")
}

#' Two-treatment names of the survival layout programs' output
#'
#' What [.two_treatment_names()] adds for survival, after the rules every
#' family shares: a prediction indexed by intercept, population and time
#' (`surv_pop[1,2,7]` is `surv_index_comparator[7]`, and likewise `haz_pop`
#' and `cumhaz_pop`), a marginal log hazard ratio indexed by effect and time
#' (`loghr[2,7]` is `loghr_comparator[7]`), the shapes of each intercept
#' (`aux_of_mu[2]` is `aux_val_cmp`, `aux2_of_mu[1]` is `aux2_val`,
#' `scoef_of_mu[1,3]` is `scoef_idx[3]`) and the first intercept contrast
#' (`delta_conditional[1]` is `delta_conditional`). The second contrast is
#' the first again, in the other population; it keeps its program name and
#' is not stored ([.two_treatment_survival_order()]).
#' @noRd
.two_treatment_survival_names <- function(x) {
  arm <- c("index", "comparator")
  rename <- function(x, pattern, make) {
    hit <- regmatches(x, regexec(pattern, x))
    found <- lengths(hit) > 0L
    x[found] <- vapply(hit[found], make, character(1))
    x
  }
  x <- rename(x, "^(surv|haz|cumhaz)_pop\\[([12]),([12]),([0-9]+)\\]$",
              function(m) {
                sprintf("%s_%s_%s[%s]", m[2], arm[as.integer(m[3])],
                        arm[as.integer(m[4])], m[5])
              })
  x <- rename(x, "^loghr\\[([12]),([0-9]+)\\]$", function(m) {
    sprintf("loghr_%s[%s]", arm[as.integer(m[2])], m[3])
  })
  x <- rename(x, "^(aux2?)_of_mu\\[([12])\\]$", function(m) {
    paste0(m[2], c("_val", "_val_cmp")[as.integer(m[3])])
  })
  x <- rename(x, "^scoef_of_mu\\[([12]),([0-9]+)\\]$", function(m) {
    sprintf("scoef_%s[%s]", c("idx", "cmp")[as.integer(m[2])], m[3])
  })
  x[x == "delta_conditional[1]"] <- "delta_conditional"
  x
}

#' Survival layout program variable that holds a two-treatment variable
#'
#' What [.two_treatment_native()] adds for survival: `aux_of_mu` for
#' `aux_val` and `aux_val_cmp`, `aux2_of_mu` for the second shapes,
#' `scoef_of_mu` for `scoef_idx` and `scoef_cmp`, `loghr` for `loghr_index`
#' and `loghr_comparator`.
#' @noRd
.two_treatment_survival_native <- function(x) {
  x <- sub("^(aux2?)_val(_cmp)?$", "\\1_of_mu", x)
  x <- sub("^scoef_(idx|cmp)$", "scoef_of_mu", x)
  sub("^loghr_(index|comparator)$", "loghr", x)
}

#' Stored order of a two-treatment survival fit's variables
#'
#' The order the four two-treatment survival programs reported in, which
#' every survival fit has stored: the parameters, the coefficients and the
#' patients' linear predictor, the shapes of each treatment (or the spline
#' coefficients and the patients' log likelihood), the effects, the
#' differences of the relaxed slopes, the survival, hazard and cumulative
#' hazard of every treatment in every population, the log hazard ratios, the
#' restricted mean survival times and their differences, and the pointwise
#' log likelihood. The layout programs' second `delta_conditional`, the first
#' contrast again, is left out. Returns positions in `x`; names it does not
#' know, such as `lp__`, keep their places.
#' @noRd
.two_treatment_survival_order <- function(x) {
  arm <- c("_index", "_comparator")
  cell <- c("_index_index", "_comparator_index", "_index_comparator",
            "_comparator_comparator")
  known <- c(
    "beta_tilde", "aux_raw", "aux2_raw", "u_lscoef", "sigma_smooth",
    "allbeta", "mu_index", "mu_comparator", "beta", "beta_index",
    "beta_comparator", "eta_ipd", "aux_val", "aux_val_cmp", "aux2_val",
    "aux2_val_cmp", "lscoef", "scoef", "scoef_idx", "scoef_cmp", "log_L_ipd",
    "delta_conditional", paste0("delta", arm), "delta_beta",
    paste0("surv", cell), paste0("haz", cell), paste0("cumhaz", cell),
    paste0("loghr", arm), paste0("rmst", cell), paste0("rmst_diff", arm),
    "log_lik_ipd", "log_lik_agd"
  )
  rank <- match(sub("\\[.*$", "", x), known)
  perm <- seq_along(x)
  slots <- which(!is.na(rank))
  # order() is stable, so the elements of a vector keep their sequence.
  perm[slots] <- slots[order(rank[slots])]
  perm[x[perm] != "delta_conditional[2]"]
}
