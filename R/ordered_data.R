# Ordered categorical outcomes: their declaration in set_ipd() and set_agd(),
# the checks of combine_data(), and the outcome fields of the ordered Stan
# program read from declared data.
#
# A patient's outcome is stored in `.outcome` as an integer code from 1 to C,
# the position of its category in `categories`. An aggregate row is stored in
# the columns `.cat_1`, ..., `.cat_C`: a count in a column starts a reported
# group of adjacent categories, and `NA` merges that category into the
# reported group below it. A reported zero is a count and keeps its boundary,
# so `(10, 0, 20)` reports three groups and `(10, NA, 20)` two. These are the
# rows R/ordered.R reads (`.ordered_groups()`), and `.ordered_stan_outcomes()`
# turns them into the count matrix and mask of mlumr_ordered.stan. `.n` is
# always the row's total.

#' Columns that hold the counts of an ordered aggregate row
#' @noRd
.ordered_cat_columns <- function(n_cat) paste0(".cat_", seq_len(n_cat))

#' Names of those columns, reserved for every covariate
#' @noRd
.ordered_cat_pattern <- "^[.]cat_[0-9]+$"

#' The text of numeric category labels and outcome values
#'
#' 15 significant digits in fixed notation, trailing zeros dropped
#' (`formatC(x, digits = 15, format = "fg")`): `0.5` is `"0.5"`, `1.50` is
#' `"1.5"`, `2` is `"2"`. Numbers that agree to 15 significant digits have
#' the same text, so a value matches a label when their texts are equal.
#' @noRd
.ordered_number_text <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x)
  out[ok] <- trimws(formatC(as.numeric(x[ok]), digits = 15L, format = "fg"))
  out
}

#' Validate and store the categories of an ordered outcome
#'
#' Labels from lowest to highest: text, or finite numbers in the order
#' given. Stored as character, numbers by `.ordered_number_text()`, so that
#' they compare as labels. Numeric labels not in increasing order are kept
#' in the order given, with a warning naming it, since the order is the
#' model.
#' @return A character vector.
#' @noRd
.ordered_categories <- function(categories) {
  if (is.factor(categories)) categories <- as.character(categories)
  if (!(is.character(categories) || is.numeric(categories)) ||
        length(categories) < 2L || anyNA(categories)) {
    stop("`categories` must list at least two categories of the outcome, from ",
         "lowest to highest, with no missing label.", call. = FALSE)
  }
  if (is.numeric(categories) && any(!is.finite(categories))) {
    stop("Numeric `categories` must be finite numbers, listed from lowest to ",
         "highest.", call. = FALSE)
  }
  labels <- if (is.numeric(categories)) {
    .ordered_number_text(categories)
  } else {
    as.character(categories)
  }
  if (any(!nzchar(trimws(labels)))) {
    stop("`categories` must not hold an empty label.", call. = FALSE)
  }
  twice <- unique(labels[duplicated(labels)])
  if (length(twice)) {
    stop(sprintf("`categories` lists %s more than once.",
                 paste0("`", twice, "`", collapse = ", ")), call. = FALSE)
  }
  if (is.numeric(categories) && is.unsorted(categories, strictly = TRUE)) {
    warning(sprintf(paste0(
      "Numeric `categories` are not in increasing order. They are kept in ",
      "the order given, which is the order of the outcome: %s."
    ), paste(labels, collapse = " < ")), call. = FALSE)
  }
  labels
}

#' Refuse ordered arguments for another family
#' @noRd
.ordered_args_family <- function(family, categories, ordered_counts_given) {
  if (family == "ordered") return(invisible(TRUE))
  if (!is.null(categories)) {
    stop(sprintf(paste0(
      "`categories` lists the categories of an ordered outcome and is read ",
      "for family = \"ordered\" only; family = \"%s\" does not use it."
    ), family), call. = FALSE)
  }
  if (isTRUE(ordered_counts_given)) {
    stop(sprintf(paste0(
      "`ordered_counts` says how the category counts of ordered aggregate ",
      "rows are given and is read for family = \"ordered\" only; family = ",
      "\"%s\" does not use it."
    ), family), call. = FALSE)
  }
  invisible(TRUE)
}

#' The labels of outcome values, for matching against the categories
#' @noRd
.ordered_value_labels <- function(values) {
  if (is.factor(values)) return(as.character(values))
  if (is.numeric(values)) return(.ordered_number_text(values))
  as.character(values)
}

#' The category codes of patient outcomes
#'
#' With `categories = NULL`, an ordered factor gives its levels; any other
#' outcome needs `categories`. A value outside the categories is refused,
#' naming the rows of the data that hold it; a missing value is a missing
#' outcome.
#' @param values The outcome column as given.
#' @return A list: `code` (integer, `NA` where the outcome is missing) and
#'   `categories` (the labels).
#' @noRd
.ordered_ipd_outcome <- function(values, categories) {
  if (is.null(categories)) {
    if (!is.ordered(values)) {
      stop("family = \"ordered\" needs `categories`, the categories of the ",
           "outcome from lowest to highest, unless `outcome` is an ordered ",
           "factor, whose levels are then taken in their order.",
           call. = FALSE)
    }
    categories <- levels(values)
  }
  labels <- .ordered_categories(categories)
  if (is.ordered(values) && !identical(levels(values), labels)) {
    stop(sprintf(paste0(
      "`outcome` is an ordered factor with levels %s, which differ from ",
      "`categories` (%s). Give the categories once: leave `categories` out ",
      "to take the levels, or give the levels in the order of `categories`."
    ), paste0("`", levels(values), "`", collapse = " < "),
    paste0("`", labels, "`", collapse = " < ")), call. = FALSE)
  }
  key <- .ordered_value_labels(values)
  code <- match(key, labels)
  bad <- which(!is.na(key) & is.na(code))
  if (length(bad)) {
    shown <- utils::head(bad, 10L)
    stop(sprintf(paste0(
      "`outcome` holds values that are not among `categories` (%s): %s in ",
      "row(s) %s%s."
    ), paste0("`", labels, "`", collapse = ", "),
    paste0("`", unique(key[bad]), "`", collapse = ", "),
    paste(shown, collapse = ", "),
    if (length(bad) > length(shown)) sprintf(" and %d more",
                                             length(bad) - length(shown))
    else ""), call. = FALSE)
  }
  list(code = code, categories = labels)
}

#' Rows named for a message: the first ten, and how many more
#' @noRd
.ordered_rows_text <- function(rows) {
  shown <- utils::head(rows, 10L)
  paste0(paste(shown, collapse = ", "),
         if (length(rows) > length(shown)) {
           sprintf(" and %d more", length(rows) - length(shown))
         } else {
           ""
         })
}

#' The category counts of ordered aggregate rows
#'
#' Exclusive counts (the default) give each category's patients; inclusive
#' counts (`ordered_counts = "inclusive"`) give the patients in that
#' category or above, the first column being the row's total, and are
#' converted by subtracting from each reported count the next reported one.
#' `NA` marks a category the row does not report separately, merged into
#' the reported category below it.
#' @param data The aggregate data.
#' @param outcome_r One column name per category, in the order of
#'   `categories`.
#' @param outcome_n Optional column of row totals, which must equal the sum
#'   of the row's counts.
#' @return An integer matrix, one row per data row and one column per
#'   category, with `NA` where a category is not reported.
#' @noRd
.ordered_agd_counts <- function(data, outcome_r, categories, ordered_counts,
                                outcome_n = NULL) {
  n_cat <- length(categories)
  if (!is.character(outcome_r) || length(outcome_r) != n_cat ||
        anyNA(outcome_r) || anyDuplicated(outcome_r)) {
    stop(sprintf(paste0(
      "`outcome_r` must name one count column per category, distinct and in ",
      "the order of `categories`: %d column(s) for %d categories."
    ), length(outcome_r), n_cat), call. = FALSE)
  }
  for (col in outcome_r) {
    v <- data[[col]]
    if (!(is.numeric(v) || (is.logical(v) && all(is.na(v))))) {
      stop(sprintf("Category count column '%s' must be numeric.", col),
           call. = FALSE)
    }
    if (!.is_whole_number_count(as.numeric(v), allow_missing = TRUE)) {
      stop(sprintf(paste0("Category count column '%s' must hold whole counts ",
                          "of at least 0, or NA for a category a row does ",
                          "not report."), col), call. = FALSE)
    }
  }
  given <- matrix(vapply(outcome_r, function(col) as.numeric(data[[col]]),
                         numeric(nrow(data))),
                  nrow = nrow(data), ncol = n_cat)
  given <- round(given)
  first_missing <- which(is.na(given[, 1L]))
  if (length(first_missing)) {
    stop(sprintf(paste0(
      "Every row must report its first category (`%s`, column '%s'): row(s) ",
      "%s do not. A missing count merges a category into the reported ",
      "category below it, and the first has none below."
    ), categories[[1L]], outcome_r[[1L]], .ordered_rows_text(first_missing)),
    call. = FALSE)
  }
  counts <- given
  if (ordered_counts == "inclusive") {
    increasing <- integer(0)
    for (i in seq_len(nrow(given))) {
      at <- which(!is.na(given[i, ]))
      nxt <- c(given[i, at[-1L]], 0)
      diffs <- given[i, at] - nxt
      if (any(diffs < 0)) increasing <- c(increasing, i)
      counts[i, at] <- diffs
    }
    if (length(increasing)) {
      stop(sprintf(paste0(
        "Inclusive counts (`ordered_counts = \"inclusive\"`) give the ",
        "patients in a category or above, so they cannot increase from one ",
        "reported category to the next: row(s) %s do."
      ), .ordered_rows_text(increasing)), call. = FALSE)
    }
  }
  one_group <- which(rowSums(!is.na(counts)) < 2L)
  if (length(one_group)) {
    stop(sprintf(paste0(
      "Every row must report at least two groups of categories: row(s) %s ",
      "report one, which says nothing about the outcome."
    ), .ordered_rows_text(one_group)), call. = FALSE)
  }
  total <- rowSums(counts, na.rm = TRUE)
  empty <- which(total < 1)
  if (length(empty)) {
    stop(sprintf("Every row must count at least one patient: row(s) %s count none.",
                 .ordered_rows_text(empty)), call. = FALSE)
  }
  if (any(total > .Machine$integer.max)) {
    stop("The total of a row must be a whole number below 2^31.",
         call. = FALSE)
  }
  if (!is.null(outcome_n)) {
    n_vals <- data[[outcome_n]]
    .validate_agd_sample_size(n_vals)
    differ <- which(round(n_vals) != total)
    if (length(differ)) {
      stop(sprintf(paste0(
        "`outcome_n` must equal the sum of a row's category counts: row(s) ",
        "%s differ."
      ), .ordered_rows_text(differ)), call. = FALSE)
    }
  }
  storage.mode(counts) <- "integer"
  counts
}

#' The reported groups of every row of a count matrix, as text
#'
#' Groups of one category are written by their label, merged groups as
#' `{label, label}`.
#' @noRd
.ordered_groups_text <- function(counts, categories) {
  vapply(seq_len(nrow(counts)), function(i) {
    starts <- which(!is.na(counts[i, ]))
    ends <- c(starts[-1L] - 1L, length(categories))
    paste(vapply(seq_along(starts), function(g) {
      cats <- categories[starts[g]:ends[g]]
      if (length(cats) == 1L) cats else sprintf("{%s}", paste(cats,
                                                              collapse = ", "))
    }, character(1)), collapse = " | ")
  }, character(1))
}

#' The count matrix of the rows of an ordered aggregate source
#' @noRd
.ordered_row_counts <- function(rows, n_cat) {
  cols <- .ordered_cat_columns(n_cat)
  m <- matrix(vapply(cols, function(cl) as.integer(rows[[cl]]),
                     integer(NROW(rows))),
              nrow = NROW(rows), ncol = n_cat)
  m
}

#' The sources of an ordered outcome must have one set of categories
#' @noRd
.check_ordered_categories <- function(sources, label) {
  ref <- sources[[1L]]$categories
  for (i in seq_along(sources)[-1L]) {
    cats <- sources[[i]]$categories
    if (!identical(cats, ref)) {
      stop(sprintf(paste0(
        "%s has categories %s but %s has categories %s. All sources of an ",
        "ordered outcome must list the same categories in the same order."
      ), label[[i]], paste0("`", cats, "`", collapse = " < "), label[[1L]],
      paste0("`", ref, "`", collapse = " < ")), call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Boundaries that the sources report, and those reported with every patient
#' on one side
#'
#' Boundary k lies between categories k and k + 1. A source reports it when
#' it holds patient-level data, or when one of its aggregate rows has k + 1
#' as the lowest category of a group. A boundary no source reports is
#' refused. A boundary whose reporting sources hold every patient on one
#' side of it warns: the likelihood then has its largest value at an
#' infinite distance between that cut point and the linear predictors (the
#' cut point runs off, or with the first boundary, whose cut point is pinned
#' at 0, the intercepts do), and only the priors hold the fit there.
#' @param sources The sources, patient-level first.
#' @param type `"ipd"` or `"agd"` for each.
#' @noRd
.check_ordered_boundaries <- function(sources, type) {
  categories <- sources[[1L]]$categories
  n_cat <- length(categories)
  k <- seq_len(n_cat - 1L)
  reported <- logical(n_cat - 1L)
  below <- numeric(n_cat - 1L)
  above <- numeric(n_cat - 1L)
  for (i in seq_along(sources)) {
    if (type[[i]] == "ipd") {
      y <- sources[[i]]$data[[".outcome"]]
      reported[] <- TRUE
      below <- below + vapply(k, function(j) sum(y <= j), numeric(1))
      above <- above + vapply(k, function(j) sum(y > j), numeric(1))
    } else {
      m <- .ordered_row_counts(sources[[i]]$data, n_cat)
      for (j in k) {
        rows <- !is.na(m[, j + 1L])
        if (!any(rows)) next
        reported[j] <- TRUE
        sub <- m[rows, , drop = FALSE]
        sub[is.na(sub)] <- 0L
        below[j] <- below[j] + sum(sub[, seq_len(j)])
        above[j] <- above[j] + sum(sub[, (j + 1L):n_cat])
      }
    }
  }
  .inform_empty_categories(sources, type)
  missing <- which(!reported)
  if (length(missing)) {
    stop(sprintf(paste0(
      "No source separates %s, so no data inform the cut point between them. ",
      "Merge them in `categories`, or add data that report the boundary."
    ), paste(sprintf("`%s` and `%s`", categories[missing],
                     categories[missing + 1L]), collapse = "; ")),
    call. = FALSE)
  }
  one_side <- which(below == 0 | above == 0)
  if (length(one_side)) {
    warning(sprintf(paste0(
      "Every patient that informs the boundary between %s is on one side of ",
      "it in the sources that report it. The likelihood then has its largest ",
      "value at an infinite distance between that boundary and the linear ",
      "predictors, and only the priors hold the fit there."
    ), paste(sprintf("`%s` and `%s` (%d at or below, %d above)",
                     categories[one_side], categories[one_side + 1L],
                     as.integer(below[one_side]), as.integer(above[one_side])),
             collapse = "; ")), call. = FALSE)
  }
  invisible(list(below = below, above = above))
}

#' Say which interior categories no source has a patient in
#'
#' A category between the first and the last is empty when no patient has
#' it and every aggregate group that holds it counts no patient. The
#' likelihood then pulls the gap between its two cut points toward zero,
#' and the gap prior holds it. A category empty in one source but not in
#' another is not empty. The first and the last category are the boundary
#' warning's concern.
#' @noRd
.inform_empty_categories <- function(sources, type) {
  categories <- sources[[1L]]$categories
  n_cat <- length(categories)
  if (n_cat < 3L) return(invisible(character(0)))
  held <- numeric(n_cat)
  for (i in seq_along(sources)) {
    if (type[[i]] == "ipd") {
      held <- held + tabulate(sources[[i]]$data[[".outcome"]], n_cat)
      next
    }
    m <- .ordered_row_counts(sources[[i]]$data, n_cat)
    for (r in seq_len(nrow(m))) {
      starts <- which(!is.na(m[r, ]))
      ends <- c(starts[-1L] - 1L, n_cat)
      for (g in seq_along(starts)) {
        cats <- starts[g]:ends[g]
        held[cats] <- held[cats] + m[r, starts[g]]
      }
    }
  }
  empty <- which(held == 0)
  empty <- empty[empty > 1L & empty < n_cat]
  if (length(empty)) {
    message(sprintf(paste0(
      "No source has a patient in category %s. The likelihood pulls the gap ",
      "between its two cut points toward zero, and the gap prior holds it."
    ), paste0("`", categories[empty], "`", collapse = ", ")))
  }
  invisible(categories[empty])
}

#' Print the categories of ordered data and the rows that merge categories
#' @noRd
.print_ordered_data <- function(x) {
  categories <- x$categories
  cat(sprintf("Categories (%d, lowest to highest): %s\n", length(categories),
              paste(categories, collapse = " < ")))
  agd <- x$agd$data
  if (is.null(agd) || !nrow(agd)) return(invisible(x))
  m <- .ordered_row_counts(agd, length(categories))
  merged <- which(rowSums(is.na(m)) > 0L)
  if (!length(merged)) return(invisible(x))
  source <- agd[[".source"]] %||% rep(1L, nrow(agd))
  within <- stats::ave(seq_len(nrow(agd)), source, FUN = seq_along)
  groups <- .ordered_groups_text(m[merged, , drop = FALSE], categories)
  cat("Aggregate rows that merge categories (their reported groups):\n")
  cat(sprintf("  agd[[%d]] row %d (%s, %s): %s\n", source[merged],
              within[merged], agd[[".study"]][merged], agd[[".trt"]][merged],
              groups), sep = "")
  invisible(x)
}

#' The outcome fields of mlumr_ordered.stan from declared data
#'
#' The patients' category codes and, for each aggregate row, the count of
#' each reported group at its lowest category (0 elsewhere), the mask of
#' categories that start a group, and the row's total, in the order of the
#' stored rows.
#' @param data Combined ordered data (`combine_data()`).
#' @return A list: `n_cat`, `y_ipd`, `r_agd`, `reported`, `n_agd`.
#' @noRd
.ordered_stan_outcomes <- function(data) {
  categories <- data$categories
  n_cat <- length(categories)
  y <- if (is.null(data$ipd)) integer(0) else
    as.integer(data$ipd$data[[".outcome"]])
  agd <- data$agd$data
  counts <- if (is.null(agd)) {
    matrix(integer(0), 0L, n_cat)
  } else {
    .ordered_row_counts(agd, n_cat)
  }
  reported <- matrix(as.integer(!is.na(counts)), nrow(counts), n_cat)
  r <- counts
  r[is.na(r)] <- 0L
  list(n_cat = as.integer(n_cat), y_ipd = as.array(y), r_agd = r,
       reported = reported,
       n_agd = as.array(as.integer(rowSums(r))))
}
