# Margins declared on the upper tail ------------------------------------------
#
# The points of add_integration() are `x_j = Q_j(pnorm(z_j))`, `z` the
# Gaussian copula's scores. A quantile function read on the upper tail
# (`lower.tail = FALSE`) decreases in its probability, so its covariate would
# be a decreasing function of `z_j` and every correlation with it would take
# the opposite sign to the latent one. The distribution does not depend on
# the tail it is declared on, so every margin is read on the lower tail
# before anything is drawn, and the reading is what the stored specification
# keeps; a margin that cannot be read so is refused. A specification stored
# before this rule may hold a margin read on the upper tail: its points are
# rebuilt as stored, and the reversed sign is reported.


#' Arguments that R would match to `lower.tail` through `...`
#'
#' Names in `d$args` that the quantile function takes through `...`, not
#' as formals of its own, and that a function it passes them on to would
#' match to a formal `lower.tail`, in full or abbreviated (`low` and longer;
#' `lo` is ambiguous with `log.p`). `distr()` has already named every
#' argument after the formal it matches.
#' @noRd
.dots_tail_args <- function(d) {
  formal_names <- names(formals(d$qfun))
  if (!"..." %in% formal_names) return(character(0))
  nms <- names(d$args) %||% character(0)
  nms[nzchar(nms) & !nms %in% formal_names & nchar(nms) >= 3L &
        startsWith("lower.tail", nms)]
}


#' Every margin read on its lower tail, or refused
#'
#' A quantile function with a named `lower.tail` formal is given
#' `lower.tail = TRUE` whenever it would otherwise read the upper tail: an
#' argument `lower.tail` that is not `TRUE` as written, or no such argument
#' and a default of the formal that is not `TRUE`. A margin already read on
#' the lower tail is returned unchanged, so its points do not move. One
#' without the formal cannot be told which tail to read: an argument passed
#' to it through `...` under that name is refused unless it is `TRUE` on
#' every one of `rows`, and so is a margin that decreases in its probability
#' on one of them.
#' @param ds Named list of `distr()` objects.
#' @param rows The aggregate rows whose points are drawn from `ds`.
#' @param where The study named for messages (`""` for two-treatment data).
#' @return `ds`, each margin read on the lower tail.
#' @noRd
.read_lower_tail <- function(ds, rows, where = "") {
  for (cov in names(ds)) {
    d <- ds[[cov]]
    if ("lower.tail" %in% names(formals(d$qfun))) {
      given <- "lower.tail" %in% names(d$args)
      lower <- if (given) {
        identical(d$args[["lower.tail"]], TRUE)
      } else {
        identical(formals(d$qfun)[["lower.tail"]], TRUE)
      }
      if (!lower) {
        d$args[["lower.tail"]] <- TRUE
        ds[[cov]] <- d
      }
      next
    }
    for (nm in .dots_tail_args(d)) {
      bad <- .tail_arg_not_true(d$args[[nm]], d$envir, rows)
      if (is.null(bad)) next
      stop(sprintf(paste0(
        "The margin of `%s`%s passes `%s` to a quantile function that has no ",
        "`lower.tail` formal of its own, and it is not TRUE%s, so ",
        "add_integration() cannot read it on the lower tail: the points are ",
        "the quantile function at copula probabilities, and a margin read on ",
        "the upper tail would reverse the sign of every correlation with ",
        "`%s`. Declare the same distribution without `%s`, with `%s` TRUE on ",
        "every aggregate row, or with a quantile function that has a ",
        "`lower.tail` formal."
      ), cov, where, nm, bad, cov, nm, nm), call. = FALSE)
    }
  }
  falling <- .upper_tail_margins(ds, rows)
  if (length(falling)) {
    one <- length(falling) == 1L
    stop(sprintf(paste0(
      "The %s of %s%s %s in the probability, reading the upper tail, and ",
      "add_integration() cannot make %s read the lower tail. The points ",
      "are the quantile function at copula probabilities, so a margin read ",
      "on the upper tail would reverse the sign of its correlations. Give ",
      "a quantile function that increases in its probability for the same ",
      "distribution, or one with a `lower.tail` formal that it honors."
    ), if (one) "margin" else "margins", .name_list(falling), where,
    if (one) "decreases" else "decrease", if (one) "it" else "them"),
    call. = FALSE)
  }
  ds
}


#' Where an argument forwarded as `lower.tail` is not TRUE
#'
#' Evaluated as `eval_distr()` evaluates every argument: in each of `rows`
#' (a subset of the aggregate rows, named by their row names),
#' with the environment the `distr()` call was written in; with no rows, in
#' that environment alone.
#' @return `NULL` when it is TRUE on every row; otherwise the text that
#'   says where it is not (`""` when it is not TRUE anywhere).
#' @noRd
.tail_arg_not_true <- function(expr, envir, rows) {
  n <- if (is.null(rows)) 0L else nrow(rows)
  data <- if (n) {
    lapply(seq_len(n), function(r) as.list(rows[r, , drop = FALSE]))
  } else {
    list(list())
  }
  ok <- vapply(data, function(row) {
    isTRUE(tryCatch(eval_distr_arg(expr, row, envir),
                    error = function(e) NULL))
  }, logical(1))
  if (all(ok)) return(NULL)
  if (!any(ok) || !n) return("")
  # `rows` is a subset of the aggregate rows, which keeps their row names.
  at <- which(!ok)
  text <- if (is.null(rows[[".input_row"]])) {
    rownames(rows)[at]
  } else {
    .agd_row_text(rows, at)
  }
  sprintf(" on aggregate row%s %s", if (length(at) > 1L) "s" else "",
          .and_list(text))
}


#' The margins that decrease in their probability
#'
#' Each margin evaluated on each of `rows` at the probabilities
#' `pnorm(-6)` and `pnorm(6)`: one whose value at the second is below its
#' value at the first reads the upper tail. A margin that cannot be
#' evaluated on a row is passed by there; drawing its points reports why.
#' @return The names of those margins.
#' @noRd
.upper_tail_margins <- function(ds, rows) {
  if (is.null(rows) || !nrow(rows)) return(character(0))
  u <- stats::pnorm(c(-6, 6))
  falling <- vapply(ds, function(d) {
    for (r in seq_len(nrow(rows))) {
      x <- tryCatch(suppressWarnings(
        eval_distr(d, u, as.list(rows[r, , drop = FALSE]))
      ), error = function(e) NULL)
      if (is.numeric(x) && length(x) == 2L && isTRUE(x[[2L]] < x[[1L]])) {
        return(TRUE)
      }
    }
    FALSE
  }, logical(1))
  names(ds)[falling]
}


#' Warn, once, that stored points read a margin on the upper tail
#'
#' @param flagged A list named by aggregate study of the covariates whose
#'   stored margin reads the upper tail.
#' @param what What is done with the stored points, a sentence.
#' @return `TRUE` invisibly when a warning was given.
#' @noRd
.warn_upper_tail_replay <- function(flagged, what) {
  flagged <- Filter(length, flagged)
  if (!length(flagged)) return(invisible(FALSE))
  one <- length(flagged) == 1L && is.null(names(flagged))
  where <- if (one) {
    .name_list(flagged[[1L]])
  } else {
    paste(vapply(names(flagged), function(s) {
      sprintf("%s (study %s)", .name_list(flagged[[s]]), s)
    }, character(1)), collapse = "; ")
  }
  warning(sprintf(paste0(
    "The integration points stored with these data were drawn by an earlier ",
    "version of mlumr, which read the margin of %s on its upper tail ",
    "(`lower.tail = FALSE`): those points decrease in the copula score, so ",
    "the correlation of each such covariate with every covariate read on ",
    "its lower tail has the opposite sign to the stored one. %s Rerun ",
    "add_integration(), ",
    "which reads every margin on its lower tail, and mlumr() for points with ",
    "the stored sign."
  ), where, what), call. = FALSE)
  invisible(TRUE)
}


#' The covariates whose stored margin reads the upper tail, by study
#'
#' @param data An `mlumr_data` object with `integration_specs`.
#' @return A list named by aggregate study, or for two-treatment data a list
#'   of one unnamed element; empty with one covariate, which has no
#'   correlation to reverse.
#' @noRd
.stored_upper_tail <- function(data) {
  specs <- data$integration_specs
  if (is.null(specs) || length(data$covariates) < 2L) return(list())
  agd <- data$agd$data
  skip <- .strata_rows_of(data)
  out <- lapply(specs$studies, function(st) {
    if (is.null(st$ds)) return(character(0))
    rows <- setdiff(st$rows, skip)
    .upper_tail_margins(st$ds, agd[rows, , drop = FALSE])
  })
  # Two-treatment data hold one specification under every study label.
  if (!.is_network_data(data)) out <- list(unique(unlist(out)))
  out
}
