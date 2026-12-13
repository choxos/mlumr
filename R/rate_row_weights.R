# The weights of the aggregate rows of a count population in its rates:
# declared with the data (`rate_row_weights` of set_agd()), stored with each
# row, and turned into numbers here and nowhere else.

#' Does `rate_row_weights` apply to aggregate data of this family?
#'
#' To counts (`poisson`, `negbinomial`) and to binary rows declared with a
#' follow-up time, which are fitted with counts.
#' @noRd
.rate_rows_apply <- function(family, follow_up = NULL) {
  .is_count_family(family) ||
    (identical(family, "binomial") && !is.null(follow_up))
}

#' Are the aggregate rows of combined data rates?
#'
#' Count rows, or binary rows paired with counts (`.agd_rows_timed()`).
#' Decided by the likelihood of the rows themselves (`.agd_row_likelihood()`),
#' never by the family of a fit, which is the count family of a pair of
#' families whichever side holds the counts. The two-parameter binomial
#' (`agd_likelihood`) is a likelihood of binary rows only, so it needs no
#' separate reading here.
#' @noRd
.agd_rows_rate <- function(data) {
  !is.null(data) && !inherits(data$agd, "mlumr_agd_surv") &&
    (.agd_rows_timed(data) || .is_count_family(.agd_row_likelihood(data)))
}

#' The declared weighting of each aggregate row
#'
#' `"patients"` or `"exposure"`. Rows without a stored declaration, from
#' data or fits made before it existed, are read as `"exposure"`, the
#' weighting they were made with; nothing is inferred from `outcome_n`.
#' @noRd
.rate_row_mode <- function(rows) {
  m <- rows[[".rate_row_weights"]]
  if (is.null(m)) return(rep("exposure", nrow(rows)))
  m <- as.character(m)
  m[is.na(m)] <- "exposure"
  m
}

#' Exposure of each aggregate count row: its person-time
#'
#' `outcome_E`, or for binary rows paired with counts (`timed`) the planned
#' person-time `n * t`, as the likelihood's fields carry them.
#' @noRd
.rate_row_exposure <- function(rows, timed = FALSE) {
  as.numeric(if (timed) rows[[".n"]] * rows[[".follow_up"]] else rows[[".E"]])
}

#' Target weights of aggregate count rows in their populations
#'
#' The one place that turns the declaration into numbers. A row declared
#' `"exposure"` weighs its exposure (`.rate_row_exposure()`); a row declared
#' `"patients"` weighs its `outcome_n`. A population of one row has weight
#' `outcome_n`, or one when its size is unknown, and the weight cancels. A
#' population of several rows declared `"patients"` needs the size of each,
#' and a population whose rows carry both declarations is refused.
#' @param rows Aggregate rows (`agd$data`).
#' @param pop Population of each row; rows with one value are one
#'   population.
#' @param what Name of each row's population, for the messages.
#' @param timed Binary rows paired with counts.
#' @param scaled Scale exposures and sizes to their largest values, for
#'   shares: the weights are then proportional to those of `scaled = FALSE`
#'   within a population, not equal to them.
#' @param strata_rows Positions of the rows that carry strata of
#'   set_strata(), named in the refusal of rows without sizes.
#' @return One positive weight per row.
#' @noRd
.rate_target_weights <- function(rows, pop, what, timed = FALSE,
                                 scaled = FALSE, strata_rows = integer(0)) {
  mode <- .rate_row_mode(rows)
  w <- .rate_row_exposure(rows, timed)
  n <- if (".n" %in% names(rows)) as.numeric(rows[[".n"]]) else
    rep(NA_real_, nrow(rows))
  if (scaled) {
    # Each factor scaled to its largest value, so that neither a product nor
    # a sum overflows when person-time is huge; for shares only.
    unit <- function(v) as.numeric(v) / max(as.numeric(v))
    w <- if (timed) unit(rows[[".n"]]) * unit(rows[[".follow_up"]]) else
      unit(rows[[".E"]])
    if (!anyNA(n)) n <- unit(n)
  }
  for (p in unique(pop)) {
    k <- which(pop == p)
    m <- unique(mode[k])
    if (length(m) > 1L) .stop_rate_row_modes(what[k[[1L]]])
    if (m == "exposure") next
    if (length(k) == 1L) {
      w[k] <- if (is.na(n[k])) 1 else n[k]
    } else if (anyNA(n[k])) {
      .stop_rate_row_sizes(what[k[[1L]]], length(k), sum(is.na(n[k])),
                           strata = any(k[is.na(n[k])] %in% strata_rows))
    } else {
      w[k] <- n[k]
    }
  }
  w
}

#' @noRd
.stop_rate_row_modes <- function(what) {
  stop(sprintf(paste0(
    "The aggregate rows of %s declare both rate_row_weights = \"patients\" ",
    "and rate_row_weights = \"exposure\". The rows of one population are ",
    "weighted one way: declare one choice for all of them in set_agd()."
  ), what), call. = FALSE)
}

#' @noRd
#' @param strata Whether a row without a size carries strata of
#'   set_strata(), whose counts are not read as its size.
#' @noRd
.stop_rate_row_sizes <- function(what, n_rows, n_missing, strata = FALSE) {
  stop(sprintf(paste0(
    "The rates of %s are standardized to its patients ",
    "(rate_row_weights = \"patients\", the default), which needs `outcome_n` ",
    "for each of its %d aggregate rows; %d %s none. Give `outcome_n` for ",
    "every row; or declare rate_row_weights = \"exposure\" in set_agd() to ",
    "weigh the rows by their exposures; or, if the rows are separate studies ",
    "and not strata of one, supply them as separate sources in ",
    "combine_data().%s"
  ), what, n_rows, n_missing, if (n_missing == 1L) "has" else "have",
  if (strata) {
    paste0(" The counts of the strata that set_strata() gives a row describe ",
           "its covariates; they are not read as its size.")
  } else {
    ""
  }), call. = FALSE)
}

#' Check the count populations of combined data
#'
#' Where combine_data() knows the populations: in two-treatment data every
#' aggregate row belongs to the one comparator population, whatever its
#' study label; in data with more treatments or studies a population is a
#' study. The fit and the benchmarks check again through
#' `.rate_target_weights()`.
#' @param agd The aggregate source (`mlumr_agd`), possibly stacked.
#' @param network Data with more treatments or studies.
#' @noRd
.check_rate_row_populations <- function(agd, network) {
  if (is.null(agd) || inherits(agd, "mlumr_agd_surv") ||
        !.rate_rows_apply(agd$family, agd[["follow_up"]])) {
    return(invisible(TRUE))
  }
  rows <- agd$data
  pops <- .rate_row_populations(rows, network, agd$treatment)
  .rate_target_weights(rows, pops$pop, pops$what,
                       timed = identical(agd$family, "binomial"),
                       strata_rows = unique(agd$strata$.row))
  invisible(TRUE)
}

#' Populations of aggregate rows before a layout exists
#' @noRd
.rate_row_populations <- function(rows, network, treatment = NULL) {
  if (network) {
    study <- as.character(rows[[".study"]])
    return(list(pop = study, what = sprintf("study %s", study)))
  }
  what <- sprintf("the comparator population (%s)",
                  paste(unique(as.character(treatment %||% rows[[".trt"]])),
                        collapse = ", "))
  list(pop = rep(1L, nrow(rows)), what = rep(what, nrow(rows)))
}

#' Weighting of the count populations of several aggregate rows
#'
#' One row per population of more than one aggregate count row: its label,
#' its number of rows, its declared weighting, and the discrepancy between
#' its rows' patient and exposure shares, `sum(|w_n - w_E|) / 2` (`NA` where
#' a size is unknown): the share of the population whose weight moves
#' between the two weightings. `NULL` when there is none, so that results
#' with populations of one row are as they were.
#' @param rows,pop,timed As for `.rate_target_weights()`.
#' @param label Label of each row's population.
#' @noRd
.rate_row_table <- function(rows, pop, label, timed = FALSE) {
  if (is.null(rows) || !nrow(rows)) return(NULL)
  mode <- .rate_row_mode(rows)
  exposure <- .rate_row_exposure(rows, timed)
  n <- if (".n" %in% names(rows)) as.numeric(rows[[".n"]]) else
    rep(NA_real_, nrow(rows))
  out <- lapply(unique(pop), function(p) {
    k <- which(pop == p)
    if (length(k) < 2L) return(NULL)
    gap <- if (anyNA(n[k])) NA_real_ else
      sum(abs(n[k] / sum(n[k]) - exposure[k] / sum(exposure[k]))) / 2
    data.frame(population = label[k[[1L]]], rows = length(k),
               weighting = mode[k[[1L]]], discrepancy = gap,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  rownames(out) <- NULL
  out
}

#' The count population table of a fit
#'
#' Stored by mlumr() since the declaration existed; for a fit made before,
#' rebuilt from its data, whose rows read as `"exposure"`. Only for rows that
#' are rates (`.agd_rows_rate()`), whatever the family of the fit.
#' @noRd
.fit_rate_row_table <- function(object) {
  if (!is.null(object$rate_row_weights)) return(object$rate_row_weights)
  if (!.agd_rows_rate(object$data)) return(NULL)
  agd <- object$data$agd$data
  if (is.null(agd) || !nrow(agd)) return(NULL)
  layout <- object$layout
  if (is.null(layout)) {
    pop <- rep(1L, nrow(agd))
    label <- rep("Comparator", nrow(agd))
  } else {
    pop <- layout$pop_agd
    label <- layout$populations$label[pop]
  }
  .rate_row_table(agd, pop, label, timed = .agd_rows_timed(object$data))
}

#' The count population table of combined data, one population per study
#'
#' For compare_populations(), whose populations are studies.
#' @noRd
.data_rate_row_table <- function(data) {
  rows <- data$agd$data
  if (is.null(rows) || !.agd_rows_rate(data)) return(NULL)
  timed <- .agd_rows_timed(data)
  study <- as.character(rows[[".study"]])
  .rate_row_table(rows, study, study, timed = timed)
}

#' Label an estimand result with the weighting of its count populations
#'
#' Summaries of the fit's own populations only, and of those the result
#' names in its `population` column: a `newdata` target has equal mass per
#' profile and no aggregate rows.
#' @noRd
.label_rate_rows <- function(res, object, newdata = NULL) {
  if (!is.null(newdata) ||
        !inherits(res, c("mlumr_prediction", "mlumr_marginal_effects"))) {
    return(res)
  }
  tab <- .fit_rate_row_table(object)
  if (!is.null(tab) && "population" %in% names(res)) {
    tab <- tab[tab$population %in% res$population, , drop = FALSE]
    if (!nrow(tab)) tab <- NULL
  }
  attr(res, "rate_row_weights") <- tab
  res
}

#' Print the weighting of count populations of several rows
#' @param tab A `.rate_row_table()` result, or `NULL` (prints nothing).
#' @param lead Start with an empty line, after a table.
#' @noRd
.print_rate_row_table <- function(tab, lead = FALSE) {
  if (is.null(tab) || !nrow(tab)) return(invisible(NULL))
  if (lead) cat("\n")
  cat("Rates of aggregate count populations of several rows:\n")
  shown <- tab
  shown$discrepancy <- formatC(tab$discrepancy, format = "f", digits = 3)
  shown$discrepancy[is.na(tab$discrepancy)] <- "unknown"
  print(shown, row.names = FALSE)
  cat(paste0(
    "  weighting: \"patients\" standardizes the rates to the patients of ",
    "the rows (outcome_n);\n  \"exposure\" weighs the rows by their ",
    "person-time. discrepancy: sum |patient share -\n  exposure share| / 2 ",
    "over the rows (see rate_row_weights in ?set_agd).\n"
  ))
  if (!lead) cat("\n")
  invisible(tab)
}
