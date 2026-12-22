# Categorical covariates in add_integration() -----------------------------------
#
# A categorical variable with K levels enters the model as K - 1 indicator
# covariates. Drawn as separate binary margins, a point can hold two
# indicators at 1, which no patient can, and the share of points in the
# reference level need not be the declared one. `categorical()` declares
# the indicators of one variable as one group: every point holds exactly one
# level, and the indicators are derived from it.
#
# The points are built in the space of the generator's dimensions: one
# dimension per covariate outside every group and one per group, named by
# the group. A group's dimension is an integer score, its level code
# `0, ..., K - 1`: the reference level first (or last, with `reference =
# "last"`), then the levels in the order the declaration lists them. The
# score is a discrete margin like any other (`.qcategorical()`), read at its
# midpoint quantiles in the order of its latent ranks, and expanded to the
# indicator columns at the end (`.expand_points()`).


#' Declare a categorical covariate
#'
#' Used in [add_integration()], beside the [distr()] calls, to declare the
#' indicator covariates of one categorical variable as one group, so that
#' every integration point holds exactly one of its levels.
#'
#' @param ... The levels other than the reference, each named by its
#'   indicator covariate in the model and given the probability of that
#'   level: an expression evaluated on the aggregate row, like an argument
#'   of [distr()], such as `stage2 = stage2_prop`. At least two levels are
#'   needed; a variable with two levels is one binary covariate, declared
#'   with `distr(qbern, prob = ...)`.
#' @param ordered `TRUE` (the default) for an ordered factor, `FALSE` for a
#'   nominal one. See Details.
#' @param reference Where the reference level (every indicator 0) stands in
#'   the order of an ordered factor: `"first"` (the default) or `"last"`.
#' @param reference_label The label of the reference level, `"reference"`
#'   by default: the name the conditions of subgroup tables give it, and the
#'   label in messages, in the stored specification and in the level shares
#'   of [compare_populations()]. It may not be a listed level nor a
#'   covariate of the model.
#'
#' @details
#' A categorical group is a covariate. An outcome of ordered categories is
#' declared with `family = "ordered"` and `categories` in [set_ipd()] and
#' [set_agd()], not here.
#'
#' The name given to the group in [add_integration()], as in
#' `stage = categorical(stage2 = stage2_prop, stage3 = stage3_prop)`, is a
#' label for messages, the stored specification and the correlation matrix;
#' it must not be a covariate of the model. Every name inside must be a
#' covariate of the model, and none may also have a [distr()] call.
#'
#' **Levels and the reference.** The reference level takes the remainder,
#' one minus the sum of the listed probabilities. A remainder below zero is
#' an error that names the row and the sum, unless the listed probabilities
#' exceed one by no more than `0.005` for each listed level, the rounding of
#' published percentages to whole numbers: then the reference takes zero and
#' the listed probabilities are divided by their sum, with a message. A
#' negative probability is an error. The same rules apply on every row, to
#' the probabilities a study gives in `by_study`, to a source margin given
#' in `cor_margins`, and to a stored specification whose points are
#' rebuilt; nothing else changes a declaration.
#'
#' **One level per point.** Each point holds one level, coded
#' `0, ..., K - 1` in the order of the levels (the reference first, or last,
#' then the levels as listed), and the indicators are derived from it, so
#' no point has two indicators at 1. The code is read at its midpoint
#' quantiles in the order of its latent ranks, as every margin is: each
#' cumulative probability of an ordered factor is within `1 / (2 n_int)` of
#' its declaration, and each level's share within `1 / n_int`.
#'
#' **Ordered factors** (`ordered = TRUE`) are one latent normal score cut at
#' the cumulative probabilities. The group takes one dimension of the
#' generator and one row and column of the copula matrix, named by the
#' group, and its association with the other covariates is declared on that
#' score. A supplied `cor` names the group, not its indicators; with
#' `cor = NULL` the correlation is estimated from the level code rebuilt
#' from the patients' indicators, through the exact maps for a discrete
#' margin. On the Pearson scale the code's values `0, ..., K - 1` are the
#' scores, so a Spearman correlation, which does not depend on them, is the
#' natural scale. Under `cor_mapping = "exact"` a supplied `cor` with a
#' nonzero correlation of the group needs its source margin in
#' `cor_margins`, given as a `categorical()` call with constant
#' probabilities.
#'
#' **Nominal factors** (`ordered = FALSE`) are drawn independently of every
#' other covariate, from a generator dimension of their own: one latent
#' score would order the levels, and an arbitrary order changes the implied
#' associations. A supplied `cor` that correlates a nominal group with
#' another covariate is refused; with `cor = NULL` its association in the
#' patient-level data is set aside, with a message that gives its strongest
#' association there. [add_integration()] and [check_integration()] test
#' each nominal group against every other covariate in the patient-level
#' data ([nominal_independence()]) and warn when the association is clear
#' (Holm-adjusted p at or below 0.01) and some aggregate row draws its
#' points: those points then hold independent what the patients do not, and
#' a table by the group would ascribe to the group what belongs to the other
#' covariate. A row given as strata ([set_strata()]) integrates over its own
#' joint profiles instead. An insignificant test in a
#' small source is weak reassurance. A nominal factor of two levels is one
#' binary covariate and needs no declaration.
#'
#' **Patient-level data.** The indicators of a declared group must be 0 or 1
#' and mutually exclusive in every patient row of every study; two
#' indicators at 1 in one row is an error that names the study and the
#' number of rows. When two binary covariates outside every group are never
#' 1 together in the patient-level data and their names share a stem (the
#' name without a trailing number, or without its last part after `_` or
#' `.`), [add_integration()] suggests the declaration in a message.
#'
#' **Subgroup tables.** A table with one row per level, or with rows that
#' hold sets of levels, is declared in [set_agd()] with
#' `subgroup_categorical` naming the group and conditions such as
#' `"stage == \"stage2\""` or `"stage %in% c(\"stage2\", \"stage3\")"`
#' (the reference level is `reference_label`, `"reference"` by default). A row of an ordered group holds a
#' contiguous range of levels and is drawn on that band of the latent score,
#' the other covariates given the band; a row of a nominal group holds any
#' set, drawn from the declared probabilities renormalized over the set, the
#' other covariates as on any row. A table on one indicator is read as the
#' set of levels it holds. A table on a group may be one of the two tables
#' of a joint arm (`subgroup_method = "joint"`): the rows of an ordered group
#' are bands of its latent score there too, and those of a nominal group are
#' read as independent of the other table.
#'
#' A declared group is refused under `construction = "legacy"` and
#' `cor_mapping = "legacy"`, which reproduce release 0.2.2, which had no
#' such declaration.
#'
#' @return A list of class `"mlumr_categorical"`.
#' @seealso [add_integration()], [distr()]
#' @export
#'
#' @examples
#' categorical(stage2 = 0.3, stage3 = 0.2, ordered = TRUE)
#' \dontrun{
#' dat <- add_integration(
#'   dat,
#'   age = distr(qnorm, mean = age_mean, sd = age_sd),
#'   stage = categorical(stage2 = stage2_prop, stage3 = stage3_prop)
#' )
#' }
categorical <- function(..., ordered = TRUE, reference = c("first", "last"),
                        reference_label = "reference") {
  args <- as.list(match.call(expand.dots = FALSE))[["..."]]
  nms <- names(args)
  if (!length(args) || is.null(nms) || any(!nzchar(nms))) {
    stop("Every level of categorical() is named by its indicator covariate, ",
         "such as `categorical(stage2 = stage2_prop, stage3 = stage3_prop)`.",
         call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    stop(sprintf("categorical() names a level twice: %s.",
                 paste(unique(nms[duplicated(nms)]), collapse = ", ")),
         call. = FALSE)
  }
  if (length(args) < 2L) {
    stop("categorical() needs two or more levels besides the reference. A ",
         "variable with two levels is one binary covariate: declare it with ",
         "distr(qbern, prob = ...).", call. = FALSE)
  }
  .validate_flag(ordered, "ordered")
  if (!is.character(reference) || anyNA(reference) || !length(reference)) {
    stop("`reference` must be \"first\" or \"last\".", call. = FALSE)
  }
  if (identical(reference, c("first", "last"))) reference <- "first"
  if (length(reference) != 1L || !reference %in% c("first", "last")) {
    stop("`reference` must be \"first\" or \"last\".", call. = FALSE)
  }
  if (!is.character(reference_label) || length(reference_label) != 1L ||
        is.na(reference_label) || !nzchar(reference_label)) {
    stop("`reference_label` must be one non-empty text value.", call. = FALSE)
  }
  if (reference_label %in% nms) {
    stop(sprintf(paste0(
      "`reference_label` is \"%s\", which is also a listed level. The ",
      "reference level (every indicator 0) needs a label of its own."
    ), reference_label), call. = FALSE)
  }
  structure(list(levels = nms, args = args, envir = parent.frame(),
                 ordered = ordered, reference = reference,
                 reference_label = reference_label),
            class = "mlumr_categorical")
}


#' @export
print.mlumr_categorical <- function(x, ...) {
  cat(sprintf("Categorical covariate (%s), levels: %s; reference %s\n",
              if (x$ordered) "ordered" else "nominal",
              paste(vapply(seq_along(x$levels), function(k) {
                sprintf("%s = %s", x$levels[[k]],
                        paste(deparse(x$args[[k]]), collapse = " "))
              }, ""), collapse = ", "),
              sprintf("\"%s\" (%s)", x$reference_label %||% "reference",
                      x$reference)))
  invisible(x)
}


# The level code -----------------------------------------------------------------

#' The tolerance of the sum of a group's listed probabilities above one
#'
#' `0.005` for each listed level: the rounding of published percentages to
#' whole numbers.
#' @noRd
.categorical_tolerance <- function(n_listed) 0.005 * n_listed


#' Check a vector of listed level probabilities
#'
#' Each must be finite and in `[0, 1]`, and their sum at most one, or above
#' one by no more than `.categorical_tolerance()`, the rounding of published
#' percentages. Every declaration of a group's probabilities is read through
#' this before it becomes a distribution: those of `...` and `by_study` on
#' every drawn row, those of `cor_margins`, and those of a stored
#' specification when its points are rebuilt.
#' @param subject What the probabilities belong to, for the messages: "the
#'   categorical group `g` on aggregate row 1", say.
#' @return `TRUE` when the sum is above one within the tolerance (the
#'   reference then takes 0), `FALSE` otherwise.
#' @noRd
.check_level_probabilities <- function(p, indicators, subject) {
  p <- suppressWarnings(as.numeric(p))
  if (length(p) != length(indicators) || any(!is.finite(p)) ||
        any(p < 0 | p > 1)) {
    stop(sprintf(paste0(
      "The level probabilities of %s are not probabilities: %s. Each must be ",
      "a finite number in [0, 1] (a proportion, not a percentage)."
    ), subject,
    paste(sprintf("%s %s", indicators,
                  .fmt_levels(p)[seq_along(indicators)]),
          collapse = ", ")), call. = FALSE)
  }
  s <- sum(p)
  tol <- .categorical_tolerance(length(indicators))
  if (s > 1 + tol + 1e-12) {
    stop(sprintf(paste0(
      "The level probabilities of %s sum to %s (%s), so the reference level ",
      "would take %s. They must sum to at most 1; a sum above 1 by no more ",
      "than %s, the rounding of published percentages, is accepted."
    ), subject, format(signif(s, 6L)),
    paste(sprintf("%s %s", indicators, .fmt_levels(p)),
          collapse = ", "), format(signif(1 - s, 4L)), format(tol)),
    call. = FALSE)
  }
  s > 1 + 1e-12
}


#' Level probabilities as text, each on its own (no shared width)
#' @noRd
.fmt_levels <- function(p) {
  vapply(p, function(v) format(signif(v, 4L)), character(1))
}


#' The masses of the levels in code order
#'
#' `prob` holds the listed levels' probabilities; the reference takes the
#' remainder. A sum above one within the rounding of published percentages
#' (`.categorical_tolerance()`) puts zero on the reference and divides the
#' listed probabilities by their sum, the one rule by which a declaration is
#' changed. Anything else that is not a set of probabilities (a negative
#' value, a sum above one beyond the tolerance) is refused: the
#' declarations are checked before they get here
#' (`.check_level_probabilities()`), so this refusal guards later callers.
#' @return The masses of codes `0, ..., K - 1`.
#' @noRd
.categorical_masses <- function(prob, reference = "first") {
  prob <- as.numeric(prob)
  s <- sum(prob)
  tol <- .categorical_tolerance(length(prob))
  if (any(!is.finite(prob)) || any(prob < 0) || s > 1 + tol + 1e-12) {
    stop(sprintf(paste0(
      "Level probabilities %s are not those of a categorical group: each ",
      "must be in [0, 1] and their sum at most 1, or above 1 by no more than ",
      "%s, the rounding of published percentages."
    ), paste(format(signif(prob, 4L)), collapse = ", "), format(tol)),
    call. = FALSE)
  }
  if (s > 1) {
    prob <- prob / s
    rest <- 0
  } else {
    rest <- 1 - s
  }
  if (identical(reference, "last")) c(prob, rest) else c(rest, prob)
}


#' Quantile function of the level code of a categorical group
#'
#' On the lower tail `Q(p)` is the least code whose cumulative probability
#' is at least `p`: the number of the cumulative probabilities of codes
#' `0, ..., K - 2` below `p`. On the upper tail (`lower.tail = FALSE`) it is
#' the least code whose upper tail probability is at most `p`, the number of
#' upper tail probabilities above `p`, each the sum of the masses above its
#' code, so that a tail probability far below the spacing of doubles near
#' one is read exactly (`.distr_levels()` reads a margin's levels so).
#' @param p Probabilities.
#' @param prob The probabilities of the listed levels, in the order listed.
#' @param reference `"first"` or `"last"`.
#' @param lower.tail Logical.
#' @noRd
.qcategorical <- function(p, prob, reference = "first", lower.tail = TRUE) {
  m <- .categorical_masses(prob, reference)
  K <- length(m)
  if (isTRUE(lower.tail)) {
    cum <- cumsum(m)[-K]
    return(as.numeric(findInterval(p, cum, left.open = TRUE)))
  }
  upper <- rev(cumsum(rev(m)))[-1L]
  as.numeric(vapply(p, function(u) sum(upper > u), numeric(1)))
}


#' The code of the `k`-th listed level, and of the reference
#' @noRd
.level_code <- function(g, k) {
  if (identical(g$reference, "last")) k - 1L else k
}

#' @noRd
.reference_code <- function(g) {
  if (identical(g$reference, "last")) length(g$indicators) else 0L
}


#' The `distr()` of a group's level code
#'
#' The listed probabilities are one argument, `prob`, a call of `c()` named
#' by the indicators, so the stored specification keeps them by value or as
#' expressions of the aggregate row like any other argument
#' (`.store_distr()`).
#' @noRd
.categorical_distr <- function(x) {
  prob <- as.call(c(list(as.name("c")), x$args))
  structure(list(qfun = .qcategorical,
                 args = list(prob = prob, reference = x$reference),
                 envir = x$envir, qfun_name = "qcategorical"),
            class = "mlumr_distr")
}


#' The record of a declared group kept in the stored specification
#' @noRd
.categorical_record <- function(name, x) {
  list(name = name, indicators = x$levels, ordered = x$ordered,
       reference = x$reference,
       reference_label = x$reference_label %||% .reference_level_name)
}


#' The label of a group's reference level; `"reference"` for a record
#' stored without one
#' @noRd
.reference_label <- function(g) g$reference_label %||% .reference_level_name


# Declarations among the distributions ----------------------------------------

#' Separate the categorical groups of `add_integration(...)`
#'
#' @param ds_all The named list of `...`: `distr()` and `categorical()`
#'   objects.
#' @param covariates The model's covariates.
#' @param require_all Whether every covariate must be declared here
#'   (`FALSE` for data of the second shape, whose `by_study` may declare
#'   some).
#' @return `NULL` when nothing is declared with `categorical()`; otherwise a
#'   list: `ds` (the distributions by dimension of the generator: covariates
#'   outside every group and each group's level code, in `draw` order),
#'   `groups` (the records, `.categorical_record()`, named by group) and
#'   `draw` (the dimensions, the model's covariate order with each group at
#'   the place of its first indicator).
#' @noRd
.categorical_split <- function(ds_all, covariates, require_all = TRUE) {
  if (!length(ds_all)) return(NULL)
  is_cat <- vapply(ds_all, inherits, logical(1), "mlumr_categorical")
  if (!any(is_cat)) return(NULL)
  nms <- names(ds_all)
  if (is.null(nms) || any(!nzchar(nms))) {
    stop("Covariate distributions should be specified as named arguments ",
         "using distr() or categorical()", call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    stop(sprintf("Duplicate distribution specifications for: %s",
                 paste(unique(nms[duplicated(nms)]), collapse = ", ")),
         call. = FALSE)
  }
  other <- !is_cat & !vapply(ds_all, inherits, logical(1), "mlumr_distr")
  if (any(other)) {
    stop("Covariate distributions should be specified as named arguments ",
         "using distr() or categorical()", call. = FALSE)
  }
  groups <- list()
  owner <- character(0)
  for (g in nms[is_cat]) {
    x <- ds_all[[g]]
    if (g %in% covariates) {
      stop(sprintf(paste0(
        "`%s = categorical(...)`: the name of a categorical group is a label ",
        "and must not be a covariate of the model. The covariates it ",
        "declares are its indicators (%s); name the group otherwise."
      ), g, paste(x$levels, collapse = ", ")), call. = FALSE)
    }
    unknown <- setdiff(x$levels, covariates)
    if (length(unknown)) {
      stop(sprintf(paste0(
        "`%s = categorical(...)` names %s, which %s not %s of the model. ",
        "The levels of a categorical group are named by its indicator ",
        "covariates."
      ), g, paste(unknown, collapse = ", "),
      if (length(unknown) > 1L) "are" else "is",
      if (length(unknown) > 1L) "covariates" else "a covariate"),
      call. = FALSE)
    }
    label <- x$reference_label %||% .reference_level_name
    if (label %in% covariates) {
      stop(sprintf(paste0(
        "`%s = categorical(...)` labels its reference level \"%s\", which ",
        "is a covariate of the model. Give `reference_label` a name of its ",
        "own."
      ), g, label), call. = FALSE)
    }
    twice <- intersect(x$levels, nms[!is_cat])
    if (length(twice)) {
      stop(sprintf(paste0(
        "%s %s a distr() of %s and is also an indicator of the categorical ",
        "group `%s`. Declare each indicator in one place: in the group, ",
        "which draws one level per point."
      ), paste(sprintf("`%s`", twice), collapse = ", "),
      if (length(twice) > 1L) "have" else "has",
      if (length(twice) > 1L) "their own" else "its own", g), call. = FALSE)
    }
    again <- intersect(x$levels, names(owner))
    if (length(again)) {
      stop(sprintf(paste0(
        "`%s` is an indicator of two categorical groups, `%s` and `%s`. An ",
        "indicator belongs to one variable."
      ), again[[1L]], owner[[again[[1L]]]], g), call. = FALSE)
    }
    owner[x$levels] <- g
    groups[[g]] <- .categorical_record(g, x)
  }
  unknown <- setdiff(nms[!is_cat], covariates)
  if (length(unknown)) {
    stop(sprintf("Unknown covariates: %s", paste(unknown, collapse = ", ")),
         call. = FALSE)
  }
  missing <- setdiff(covariates, c(nms[!is_cat], names(owner)))
  if (require_all && length(missing)) {
    stop(sprintf("Missing distribution specifications for: %s",
                 paste(missing, collapse = ", ")), call. = FALSE)
  }
  draw <- .draw_names(covariates, groups)
  given <- intersect(draw, nms)
  ds <- lapply(given, function(v) {
    if (v %in% names(groups)) .categorical_distr(ds_all[[v]]) else ds_all[[v]]
  })
  names(ds) <- given
  list(ds = ds, groups = groups[intersect(draw, names(groups))], draw = draw,
       declarations = ds_all[is_cat])
}


#' The dimensions of the generator: the model's covariates, each group at the
#' place of its first indicator
#' @noRd
.draw_names <- function(covariates, groups) {
  if (!length(groups)) return(covariates)
  owner <- character(0)
  for (g in groups) owner[g$indicators] <- g$name
  out <- character(0)
  for (v in covariates) {
    nm <- if (v %in% names(owner)) owner[[v]] else v
    if (!nm %in% out) out <- c(out, nm)
  }
  out
}


#' The declared groups of a stored study specification
#' @noRd
.spec_groups <- function(st) st$categorical %||% list()


#' The dimensions of a stored study specification
#' @noRd
.spec_draw_names <- function(st, covariates) {
  .draw_names(covariates, .spec_groups(st))
}


#' The groups of a data set's stored specification, over its studies
#'
#' Every study of two-treatment data holds the same declaration. Data of
#' the second shape may differ by study in the probabilities only, so the
#' records agree too.
#' @noRd
.data_groups <- function(data) {
  for (st in data$integration_specs$studies) {
    g <- .spec_groups(st)
    if (length(g)) return(g)
  }
  list()
}


#' The declared groups as text, for messages
#' @noRd
.groups_text <- function(groups) {
  if (!length(groups)) return("no categorical declaration")
  paste(vapply(groups, function(g) {
    sprintf("`%s = categorical(%s, ordered = %s)`", g$name,
            paste(g$indicators, collapse = ", "), g$ordered)
  }, ""), collapse = " and ")
}


#' Refuse a declared group under the constructions of release 0.2.2
#' @noRd
.refuse_categorical_legacy <- function(groups, construction, mapping) {
  if (!length(groups)) return(invisible(TRUE))
  what <- if (identical(construction, "legacy")) {
    "`construction = \"legacy\"`"
  } else if (identical(mapping, "legacy")) {
    "`cor_mapping = \"legacy\"`"
  }
  if (is.null(what)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s reproduces release 0.2.2, which had no categorical declaration, and ",
    "a declared group (%s) cannot be built under it. Use the defaults ",
    "(`construction = \"ranked\"`, `cor_mapping = \"exact\"`), or declare the ",
    "indicators with distr() to reproduce 0.2.2."
  ), what, paste(sprintf("`%s`", names(groups)), collapse = ", ")),
  call. = FALSE)
}


#' Check the level probabilities of each group on every drawn row
#'
#' Each listed probability must be finite and in `[0, 1]`. Their sum must
#' be at most one; a sum above one by no more than `0.005` for each listed
#' level (the rounding of published percentages to whole numbers) is
#' accepted, the reference taking zero and the listed probabilities divided
#' by their sum (`.categorical_masses()`), with one message.
#' @param rows The drawn rows of the aggregate data (a data frame).
#' @param labels The rows named for messages.
#' @noRd
.check_categorical_rows <- function(groups, ds, rows, labels, verbose = TRUE,
                                    where = "") {
  rounded <- character(0)
  for (g in groups) {
    d <- ds[[g$name]]
    for (r in seq_len(nrow(rows))) {
      row <- as.list(rows[r, , drop = FALSE])
      p <- tryCatch(eval_distr_arg(d$args$prob, row, d$envir),
                    error = function(e) {
                      stop(sprintf(paste0(
                        "The level probabilities of the categorical group ",
                        "`%s`%s cannot be evaluated on aggregate row %s: %s"
                      ), g$name, where, labels[[r]], conditionMessage(e)),
                      call. = FALSE)
                    })
      subject <- sprintf("the categorical group `%s`%s on aggregate row %s",
                         g$name, where, labels[[r]])
      if (.check_level_probabilities(p, g$indicators, subject)) {
        rounded <- c(rounded, sprintf("`%s` on row %s (sum %s)", g$name,
                                      labels[[r]],
                                      format(signif(sum(as.numeric(p)), 6L))))
      }
    }
  }
  if (length(rounded)) {
    mlumr_message(sprintf(paste0(
      "The level probabilities of %s%s exceed 1 by no more than the rounding ",
      "of published percentages: the reference level takes 0 and the listed ",
      "probabilities are divided by their sum."
    ), paste(unique(rounded), collapse = "; "), where), verbose = verbose)
  }
  invisible(TRUE)
}


#' A group's declared level probabilities against its indicators' reported
#' means
#'
#' For each indicator with a reported mean (`<indicator>_mean`), the
#' departure of its level's declared probability `p` over the budget of a
#' binary prevalence, `0.01 sqrt(p (1 - p))`; the largest of them, `NA` when
#' no indicator reports a mean.
#' @return A list: `error` and `detail`, the probabilities for messages.
#' @noRd
.categorical_level_judgment <- function(g, d, row, agd, r, tol = 1e-8) {
  p <- tryCatch(eval_distr_arg(d$args$prob, row, d$envir),
                error = function(e) NULL)
  if (is.null(p)) return(list(error = NA_real_, detail = NA_character_))
  m <- .categorical_masses(p, g$reference)
  declared <- vapply(seq_along(g$indicators), function(k) {
    m[[.level_code(g, k) + 1L]]
  }, numeric(1))
  reported <- vapply(g$indicators, function(v) {
    x <- suppressWarnings(as.numeric(agd[[paste0(v, "_mean")]][r]))
    if (length(x)) x else NA_real_
  }, numeric(1))
  known <- is.finite(reported)
  if (!any(known)) return(list(error = NA_real_, detail = NA_character_))
  scale <- sqrt(declared * (1 - declared))
  e <- ifelse(scale > tol,
              abs(declared - reported) / (.grid_budget$mean * scale),
              ifelse(abs(declared - reported) <= tol, 0, Inf))
  fmt <- function(v) format(signif(v, 4L))
  list(error = max(e[known]),
       detail = sprintf("declared level probabilities %s; reported means %s",
                        paste(g$indicators, fmt(declared), collapse = ", "),
                        paste(g$indicators[known], fmt(reported[known]),
                              collapse = ", ")))
}


# Points ----------------------------------------------------------------------

#' Expand points of the generator's dimensions to the model's covariates
#'
#' Each group's level code becomes its indicator columns: indicator `k` is 1
#' where the code is that of level `k`. The covariates outside every group
#' are copied.
#' @param Xd Points `[rows, n_int, dimensions]`, the third dimension named.
#' @noRd
.expand_points <- function(Xd, groups, covariates) {
  if (!length(groups)) return(Xd)
  dn <- dimnames(Xd)
  out <- array(NA_real_, c(dim(Xd)[1:2], length(covariates)),
               dimnames = list(dn[[1L]], dn[[2L]], covariates))
  plain <- intersect(covariates, dn[[3L]])
  out[, , plain] <- Xd[, , plain, drop = FALSE]
  for (g in groups) {
    code <- Xd[, , g$name, drop = FALSE]
    for (k in seq_along(g$indicators)) {
      out[, , g$indicators[[k]]] <- as.numeric(code == .level_code(g, k))
    }
  }
  out
}


#' Collapse points of the model's covariates to the generator's dimensions
#'
#' The inverse of `.expand_points()` on points whose groups are exclusive
#' (`.check_categorical_points()`): each group's indicators give its code.
#' @noRd
.collapse_points <- function(X, groups) {
  if (!length(groups)) return(X)
  covs <- dimnames(X)[[3L]]
  draw <- .draw_names(covs, groups)
  dn <- dimnames(X)
  out <- array(NA_real_, c(dim(X)[1:2], length(draw)),
               dimnames = list(dn[[1L]], dn[[2L]], draw))
  plain <- intersect(draw, covs)
  out[, , plain] <- X[, , plain, drop = FALSE]
  for (g in groups) {
    ref <- .reference_code(g)
    code <- array(ref, dim(X)[1:2])
    for (k in seq_along(g$indicators)) {
      code <- code + (.level_code(g, k) - ref) * X[, , g$indicators[[k]]]
    }
    out[, , g$name] <- code
  }
  out
}


#' Refuse points with an impossible profile of a declared group
#'
#' Every indicator of a group must be 0 or 1 at every point that carries
#' mass, and at most one of them 1. A point of zero mass (a copy that pads
#' a row given as strata to the grid) neither raises nor hides the error,
#' and the share reported is the row's mass at such points.
#' @param X Points `[rows, n_int, covariates]`.
#' @param what The points named for the message.
#' @param weights Point weights `[rows, n_int]` (`.point_weights()`), or
#'   `NULL` for equal weights.
#' @param unit,labels How the message names the rows of `X`: by default
#'   aggregate rows by position; the cells of a joint arm by their labels.
#' @noRd
.check_categorical_points <- function(X, groups, what, weights = NULL,
                                      unit = "aggregate row",
                                      labels = seq_len(dim(X)[[1L]])) {
  if (is.null(weights)) {
    weights <- matrix(1 / dim(X)[[2L]], dim(X)[[1L]], dim(X)[[2L]])
  }
  for (g in groups) {
    ind <- X[, , g$indicators, drop = FALSE]
    off <- !(ind == 0 | ind == 1)
    total <- apply(ind, c(1L, 2L), sum)
    bad <- (total > 1 | apply(off, c(1L, 2L), any)) & weights > 0
    if (any(bad)) {
      rows <- which(apply(bad, 1L, any))
      share <- sum(weights[rows, , drop = FALSE] * bad[rows, , drop = FALSE]) /
        length(rows)
      stop(sprintf(paste0(
        "%s hold impossible profiles of the categorical group `%s` (%s): %s ",
        "of the mass of %s%s %s is at points with more than one ",
        "indicator at 1 or an indicator that is not 0 or 1, which no patient ",
        "can have. This is an error of the points, not a verdict on their ",
        "accuracy: integrate with `%s = categorical(...)` in ",
        "add_integration(), which draws one level per point."
      ), what, g$name, paste(g$indicators, collapse = ", "),
      format(signif(share, 3L)), unit,
      if (length(rows) > 1L) "s" else "", paste(labels[rows], collapse = ", "),
      g$name), call. = FALSE)
    }
  }
  invisible(TRUE)
}


#' Rows given as strata hold one level of each declared group per patient
#'
#' A row given as strata ([set_strata()]) holds patients: each stratum of
#' positive count must hold each indicator of a declared group at 0 or 1
#' and at most one of them at 1.
#' @noRd
.check_categorical_strata <- function(data, groups) {
  st <- data$agd$strata
  if (is.null(st) || !nrow(st) || !length(groups)) return(invisible(TRUE))
  agd <- data$agd$data
  for (g in groups) {
    if (!all(g$indicators %in% names(st))) next
    ind <- as.matrix(st[, g$indicators, drop = FALSE])
    bad <- (rowSums(ind) > 1 | rowSums(!(ind == 0 | ind == 1)) > 0) &
      st$.count > 0
    if (any(bad)) {
      rows <- sort(unique(st$.row[bad]))
      stop(sprintf(paste0(
        "The strata of aggregate row%s %s (set_strata()) hold profiles that ",
        "break the categorical group `%s` (%s): %d patients are in strata ",
        "with more than one indicator at 1 or an indicator that is not 0 or ",
        "1. The indicators of one categorical variable are mutually exclusive: ",
        "check the strata, or declare them with distr() if they are not one ",
        "variable."
      ), if (length(rows) > 1L) "s" else "", .agd_row_text(agd, rows),
      g$name, paste(g$indicators, collapse = ", "),
      as.integer(sum(st$.count[bad]))), call. = FALSE)
    }
  }
  invisible(TRUE)
}


# Patient-level data ----------------------------------------------------------

#' Check a group's indicators in the patient-level data and add its code
#'
#' Every indicator of a declared group must be 0 or 1 (or missing) and at
#' most one of them 1 in each row of each patient-level study. The level
#' code of each row (`NA` where an indicator is missing) is added as a
#' column named by the group, for the correlation estimated from it.
#' @return `ipd` with a column per group.
#' @noRd
.categorical_ipd <- function(ipd, groups) {
  if (is.null(ipd) || !nrow(ipd) || !length(groups)) return(ipd)
  study <- if (!is.null(ipd[[".study"]])) {
    as.character(ipd[[".study"]])
  } else {
    rep("of the patient-level data", nrow(ipd))
  }
  for (g in groups) {
    ind <- as.matrix(ipd[, g$indicators, drop = FALSE])
    off <- !is.na(ind) & !(ind == 0 | ind == 1)
    if (any(off)) {
      col <- g$indicators[which(colSums(off) > 0)[[1L]]]
      stop(sprintf(paste0(
        "Patient-level column `%s`, an indicator of the categorical group ",
        "`%s`, holds values other than 0 and 1."
      ), col, g$name), call. = FALSE)
    }
    both <- rowSums(ind, na.rm = TRUE) > 1
    if (any(both)) {
      counts <- table(study[both])
      stop(sprintf(paste0(
        "The indicators of the categorical group `%s` (%s) are 1 together in ",
        "%s. The indicators of one categorical variable are mutually ",
        "exclusive: check the coding, or declare them with distr() if they ",
        "are not one variable."
      ), g$name, paste(g$indicators, collapse = ", "),
      paste(sprintf("%d row%s of patient-level study %s", as.integer(counts),
                    ifelse(as.integer(counts) > 1L, "s", ""), names(counts)),
            collapse = "; ")), call. = FALSE)
    }
    ref <- .reference_code(g)
    code <- rep(ref, nrow(ind))
    for (k in seq_along(g$indicators)) {
      code <- code + (.level_code(g, k) - ref) * ind[, k]
    }
    ipd[[g$name]] <- as.numeric(code)
  }
  ipd
}


#' The stem of a covariate's name: without a trailing number, or without its
#' last part after `_` or `.`; `NA` when nothing is left or nothing removed
#' @noRd
.name_stem <- function(x) {
  s <- sub("[._]?[0-9]+$", "", x)
  s2 <- sub("[._][^._]+$", "", x)
  out <- ifelse(s != x, s, s2)
  out[out == x | !nzchar(out)] <- NA_character_
  out
}


#' Suggest a declaration for binary covariates that look like one variable
#'
#' Binary covariates outside every group (values 0 and 1 only, both present)
#' whose names share a stem (`.name_stem()`) and that are never 1 together
#' in the patient-level data are named in one message. Nothing else changes.
#' @noRd
.suggest_categorical <- function(ipd, covs, verbose = TRUE) {
  if (!isTRUE(verbose) || is.null(ipd) || !nrow(ipd) || length(covs) < 2L) {
    return(invisible(NULL))
  }
  binary <- covs[vapply(covs, function(v) {
    x <- ipd[[v]]
    if (!is.numeric(x) && !is.logical(x)) return(FALSE)
    x <- x[!is.na(x)]
    length(x) > 0L && all(x == 0 | x == 1) && any(x == 1) && any(x == 0)
  }, logical(1))]
  if (length(binary) < 2L) return(invisible(NULL))
  stems <- .name_stem(binary)
  sets <- character(0)
  for (s in unique(stems[!is.na(stems)])) {
    members <- binary[!is.na(stems) & stems == s]
    if (length(members) < 2L) next
    x <- as.matrix(ipd[, members, drop = FALSE])
    together <- crossprod(replace(x, is.na(x), 0))
    diag(together) <- 0
    if (any(together > 0)) next
    sets <- c(sets, sprintf("%s (stem `%s`)", paste(members, collapse = ", "),
                            s))
  }
  if (length(sets)) {
    mlumr_message(sprintf(paste0(
      "These binary covariates are never 1 together in the patient-level ",
      "data and share a stem: %s. If they are the indicators of one ",
      "categorical variable, declare them as one in add_integration(), such ",
      "as `group = categorical(a = a_prop, b = b_prop, ordered = TRUE)`: ",
      "drawn separately, a point can hold two of them at 1, which no patient ",
      "can. See ?categorical."
    ), paste(sets, collapse = "; ")), verbose = verbose)
  }
  invisible(NULL)
}


# Correlation -----------------------------------------------------------------

#' The nominal groups among the declared ones
#' @noRd
.nominal_groups <- function(groups) {
  names(groups)[!vapply(groups, function(g) isTRUE(g$ordered), logical(1))]
}


#' A supplied correlation matrix over the generator's dimensions
#'
#' With a declared group `cor` must be named by row and column. It must not
#' name an indicator of a group: an ordered group takes one row and column,
#' named by the group. A nominal group may be left out (it is independent of
#' the others) or given zeros; a nonzero correlation of a nominal group is
#' refused. Every other dimension must be named.
#' @return The matrix over `draw`, in that order; a nominal group left out
#'   takes zeros.
#' @noRd
.categorical_cor <- function(cor, draw, groups, where = "") {
  cor <- as.matrix(cor)
  rn <- rownames(cor)
  cn <- colnames(cor)
  if (is.null(rn) || is.null(cn) || !identical(sort(rn), sort(cn))) {
    stop(sprintf(paste0(
      "With a categorical group declared, `cor`%s must be named by its rows ",
      "and columns: the covariates outside the groups and each group's name ",
      "(%s)."
    ), where, paste(draw, collapse = ", ")), call. = FALSE)
  }
  cor <- cor[rn, rn, drop = FALSE]
  for (g in groups) {
    hit <- intersect(rn, g$indicators)
    if (length(hit)) {
      stop(sprintf(paste0(
        "`cor`%s names %s, %s of the categorical group `%s`. A declared ",
        "group takes one row and column of the correlation matrix, named by ",
        "the group (`%s`): an ordered group's association with the other ",
        "covariates is declared on its one latent score, and the association ",
        "of its indicators with one another follows from the level ",
        "probabilities."
      ), where, paste(sprintf("`%s`", hit), collapse = ", "),
      if (length(hit) > 1L) "indicators" else "an indicator", g$name,
      g$name), call. = FALSE)
    }
  }
  unknown <- setdiff(rn, draw)
  if (length(unknown)) {
    stop(sprintf("`cor`%s names unknown covariates or groups: %s.", where,
                 paste(unknown, collapse = ", ")), call. = FALSE)
  }
  nominal <- .nominal_groups(groups)
  for (g in intersect(nominal, rn)) {
    off <- cor[g, setdiff(rn, g)]
    if (any(!is.finite(off)) || any(abs(off) > 0)) {
      partners <- setdiff(rn, g)[!is.finite(off) | abs(off) > 0]
      stop(sprintf(paste0(
        "`cor`%s gives the nominal categorical group `%s` (declared with ",
        "`ordered = FALSE`) a nonzero correlation with %s. A nominal factor ",
        "is integrated as independent of the other covariates in this ",
        "release: one latent score would order its levels, and an arbitrary ",
        "order changes the implied associations. Give it zeros, leave it ",
        "out of `cor`, or declare an ordered group."
      ), where, g, paste(sprintf("`%s`", partners), collapse = ", ")),
      call. = FALSE)
    }
  }
  missing <- setdiff(draw, c(rn, nominal))
  if (length(missing)) {
    stop(sprintf(paste0(
      "`cor`%s does not name %s. With a categorical group declared it names ",
      "every covariate outside the groups and every ordered group."
    ), where, paste(sprintf("`%s`", missing), collapse = ", ")),
    call. = FALSE)
  }
  out <- diag(length(draw))
  dimnames(out) <- list(draw, draw)
  out[rn, rn] <- cor
  out
}


#' `cor_margins` with each group's `categorical()` turned into the `distr()`
#' of its level code, and any nominal group left out (it is independent of
#' the others)
#' @noRd
.categorical_cor_margins <- function(margins, groups) {
  if (is.null(margins) || !length(groups)) return(margins)
  nominal <- .nominal_groups(groups)
  convert <- function(one) {
    if (!is.list(one) || inherits(one, "mlumr_distr")) return(one)
    nms <- names(one)
    for (k in seq_along(one)) {
      x <- one[[k]]
      nm <- nms[[k]]
      ind <- unlist(lapply(groups, `[[`, "indicators"), use.names = FALSE)
      if (nm %in% ind) {
        stop(sprintf(paste0(
          "`cor_margins` names `%s`, an indicator of a categorical group. A ",
          "group's source margin is given under the group's name as a ",
          "categorical() call with constant probabilities."
        ), nm), call. = FALSE)
      }
      if (!inherits(x, "mlumr_categorical")) next
      g <- groups[[nm]]
      if (is.null(g) || !identical(x$levels, g$indicators) ||
            !identical(x$ordered, g$ordered) ||
            !identical(x$reference, g$reference)) {
        stop(sprintf(paste0(
          "`cor_margins$%s` is a categorical() call that does not match a ",
          "declared group of the same name, its levels, `ordered` and ",
          "`reference`."
        ), nm), call. = FALSE)
      }
      # The source margin is checked as a declaration is: constants, read
      # once.
      subject <- sprintf(paste0("the source margin of the categorical group ",
                                "`%s` in `cor_margins`"), nm)
      p <- tryCatch(
        vapply(x$args, function(a) as.numeric(eval(a, envir = x$envir)), 0),
        error = function(e) {
          stop(sprintf(paste0(
            "The level probabilities of %s must be constants: %s"
          ), subject, conditionMessage(e)), call. = FALSE)
        }
      )
      if (.check_level_probabilities(p, g$indicators, subject)) {
        mlumr_message(sprintf(paste0(
          "The level probabilities of %s exceed 1 by no more than the ",
          "rounding of published percentages: the reference level takes 0 ",
          "and the listed probabilities are divided by their sum."
        ), subject))
      }
      one[[k]] <- .categorical_distr(x)
    }
    # A nominal group is independent of the others: no source margin.
    one[setdiff(names(one), nominal)]
  }
  if (all(vapply(margins, function(x) {
    inherits(x, "mlumr_distr") || inherits(x, "mlumr_categorical")
  }, logical(1)))) {
    return(convert(margins))
  }
  lapply(margins, convert)
}


#' `by_study` with each group's `categorical()` turned into the `distr()` of
#' its level code
#'
#' A study may give its own probabilities for a group declared in `...`,
#' with the same levels, `ordered` and `reference`; a `distr()` of an
#' indicator of a declared group is refused.
#' @noRd
.categorical_by_study <- function(by_study, groups) {
  if (is.null(by_study) || !is.list(by_study)) return(by_study)
  ind <- unlist(lapply(groups, `[[`, "indicators"), use.names = FALSE)
  for (s in names(by_study)) {
    one <- by_study[[s]]
    if (!is.list(one)) next
    for (nm in names(one)) {
      x <- one[[nm]]
      if (nm %in% ind) {
        stop(sprintf(paste0(
          "`by_study$%s` gives `%s` its own distribution, and it is an ",
          "indicator of a declared categorical group. Give the study's level ",
          "probabilities as a categorical() call under the group's name."
        ), s, nm), call. = FALSE)
      }
      if (!inherits(x, "mlumr_categorical")) next
      g <- groups[[nm]]
      if (is.null(g) || !identical(x$levels, g$indicators) ||
            !identical(x$ordered, g$ordered) ||
            !identical(x$reference, g$reference)) {
        stop(sprintf(paste0(
          "`by_study$%s$%s` is a categorical() call that does not match a ",
          "group declared in `...` with the same name, levels, `ordered` and ",
          "`reference`. A study may change the level probabilities only."
        ), s, nm), call. = FALSE)
      }
      one[[nm]] <- .categorical_distr(x)
    }
    by_study[[s]] <- one
  }
  by_study
}


#' A matrix over some dimensions placed in the identity over all of them
#' @noRd
.embed_cor <- function(m, keep, draw, diagonal = 1) {
  out <- diag(diagonal, length(draw))
  dimnames(out) <- list(draw, draw)
  if (length(keep)) out[keep, keep] <- m
  out
}


#' Set aside the association of a nominal group, with a message
#' @noRd
.message_nominal_set_aside <- function(nominal, verbose, where = "",
                                       independence = NULL) {
  if (!length(nominal)) return(invisible(NULL))
  mlumr_message(sprintf(paste0(
    "%s declared with `ordered = FALSE`%s: a nominal factor is integrated ",
    "as independent of the other covariates, because one latent score would ",
    "order its levels and an arbitrary order changes the implied ",
    "associations. Its association with them in the patient-level data is ",
    "set aside%s."
  ), paste(sprintf("`%s`", nominal), collapse = ", "),
  if (nzchar(where)) where else "",
  paste(vapply(nominal, function(g) .independence_summary(independence, g),
               character(1)), collapse = "")), verbose = verbose)
}


#' The correlation of two-treatment data with declared groups
#'
#' `.resolve_integration_cor()` over the dimensions other than the nominal
#' groups, on the patient-level data with each group's level code added
#' (`.categorical_ipd()`), placed in the identity over every dimension: a
#' nominal group is independent of the others.
#' @noRd
.categorical_resolve_cor <- function(data, decl, cor, cor_adjust, ds,
                                     verbose, copula_args) {
  draw <- decl$draw
  nominal <- .nominal_groups(decl$groups)
  keep <- setdiff(draw, nominal)
  if (!is.null(cor)) cor <- .categorical_cor(cor, draw, decl$groups)
  args <- copula_args
  if (is.list(args$margins)) {
    args$margins <- args$margins[setdiff(names(args$margins), nominal)]
    if (!length(args$margins)) args$margins <- NULL
  }
  if (length(keep) == 0L) {
    one <- diag(length(draw))
    dimnames(one) <- list(draw, draw)
    return(list(cor = one, copula_cor = one, cor_adjust = "none",
                unrepaired = one, repairs = list(),
                mapping = copula_args$mapping, repair = copula_args$repair,
                source = list(type = "identity")))
  }
  sub <- .resolve_integration_cor(
    data = data, cov_names = keep, n_cov = length(keep),
    cor = if (!is.null(cor)) cor[keep, keep, drop = FALSE],
    cor_adjust = cor_adjust, ds = ds[keep], verbose = verbose,
    copula_args = args
  )
  sub$cor <- .embed_cor(unname(sub$cor), keep, draw)
  sub$copula_cor <- .embed_cor(unname(sub$copula_cor), keep, draw)
  sub$unrepaired <- .embed_cor(unname(sub$unrepaired), keep, draw)
  sub
}


#' The `distr()` calls of the model's covariates, groups expanded
#'
#' A covariate outside every group keeps its own; an indicator of a group
#' takes the Bernoulli margin of its level, `P(level k)` from the group's
#' declaration (`.categorical_masses()`). For readers of one covariate at a
#' time: the margins of compare_populations() and the checks of subgroup
#' tables.
#' @noRd
.covariate_distrs <- function(ds, groups, covariates) {
  if (is.null(ds) || !length(groups)) return(ds)
  out <- list()
  for (v in covariates) {
    owner <- Filter(function(g) v %in% g$indicators, groups)
    if (!length(owner)) {
      out[[v]] <- ds[[v]]
      next
    }
    g <- owner[[1L]]
    d <- ds[[g$name]]
    if (is.null(d)) {
      out[v] <- list(NULL)
      next
    }
    k <- match(v, g$indicators)
    out[[v]] <- structure(
      list(qfun = .qcategorical_level,
           args = c(d$args, list(level = .level_code(g, k))),
           envir = d$envir, qfun_name = "qbern"),
      class = "mlumr_distr"
    )
  }
  # Each group's level code too, carrying its record, for the tables by its
  # levels.
  for (g in groups) {
    if (is.null(ds[[g$name]])) next
    d <- ds[[g$name]]
    d$group <- g
    out[[g$name]] <- d
  }
  out
}


#' Quantile function of one indicator of a group: Bernoulli with the mass
#' of its level
#' @noRd
.qcategorical_level <- function(p, prob, reference = "first", level,
                                lower.tail = TRUE) {
  m <- .categorical_masses(prob, reference)[[level + 1L]]
  qbern(p, m, lower.tail = lower.tail)
}


# Conditions of subgroup tables -----------------------------------------------

#' A condition on an indicator of a group as a condition on its level code
#'
#' A condition of a subgroup table on an indicator (`stage2 == 1`, say)
#' holds on a set of the group's levels: the level of that indicator, or
#' every other level. The conditional constructions take an interval of the
#' code, so the set must be contiguous in the code's order: the level
#' itself always is; every other level only when the indicator's level is
#' first or last in that order. Otherwise, and for a nominal group whose
#' order is arbitrary, the condition is refused by name. A condition on a
#' covariate outside every group is returned unchanged.
#' @param iv The parsed condition (`.subgroup_interval()`).
#' @return The interval of the code, with `cov` the group's name.
#' @noRd
.categorical_condition <- function(iv, groups, where = "A condition") {
  if (is.character(iv)) return(iv)
  if (isTRUE(iv$categorical)) return(.categorical_level_codes(iv, groups, where))
  if (!length(groups)) return(iv)
  owner <- Filter(function(g) iv$cov %in% g$indicators, groups)
  if (!length(owner)) return(iv)
  g <- owner[[1L]]
  k <- match(iv$cov, g$indicators)
  K <- length(g$indicators) + 1L
  code <- .level_code(g, k)
  holds <- .subgroup_in_interval(c(0, 1), iv)
  if (all(holds)) {
    lo <- 0
    hi <- K - 1
  } else if (holds[[2L]]) {
    lo <- hi <- code
  } else if (holds[[1L]]) {
    if (!isTRUE(g$ordered)) {
      # A nominal group is independent of the others: any set of levels.
      codes <- setdiff(seq_len(K) - 1L, code)
      return(list(cov = g$name, lo = min(codes), hi = max(codes),
                  lo_closed = TRUE, hi_closed = TRUE, equality = FALSE,
                  codes = codes, nominal = TRUE))
    } else if (code == 0L) {
      lo <- 1
      hi <- K - 1
    } else if (code == K - 1L) {
      lo <- 0
      hi <- K - 2
    } else {
      stop(sprintf(paste0(
        "%s holds `%s` at 0, which is %s levels of the ordered categorical ",
        "group `%s` that are not next to each other in its order. Rows of a ",
        "subgroup table on an ordered group are bands of its latent score, ",
        "so a table on an indicator is taken only when its level is first or ",
        "last in the order; a table by the group's levels is declared with ",
        "`subgroup_categorical` in set_agd()."
      ), where, iv$cov, if (K > 3L) "several" else "two", g$name),
      call. = FALSE)
    }
  } else {
    return(iv)
  }
  list(cov = g$name, lo = lo, hi = hi, lo_closed = TRUE, hi_closed = TRUE,
       equality = lo == hi)
}


# Tables by the levels of a group ---------------------------------------------

#' The name of the reference level in a condition on a group's levels
#' @noRd
.reference_level_name <- "reference"


#' Read a condition on the levels of a categorical group
#'
#' `g == "a"`, `"a" == g` or `g %in% c("a", "b")` (or `g %in% "a"`), with
#' `g` a name and the levels text: the names of the group's indicators, and
#' `"reference"` for its reference level.
#' @param expr The parsed condition.
#' @return `NULL` when `expr` is not of that form; otherwise the condition
#'   as `.subgroup_interval()` returns it, with `categorical = TRUE`,
#'   `levels` and placeholder ends (it is not an interval).
#' @noRd
.categorical_level_parse <- function(expr) {
  while (is.call(expr) && identical(expr[[1L]], as.name("("))) {
    expr <- expr[[2L]]
  }
  if (!is.call(expr) || length(expr) != 3L) return(NULL)
  op <- as.character(expr[[1L]])
  lhs <- expr[[2L]]
  rhs <- expr[[3L]]
  text_of <- function(e) {
    if (is.character(e)) return(e)
    if (is.call(e) && identical(e[[1L]], as.name("c")) && length(e) > 1L &&
          all(vapply(as.list(e)[-1L], is.character, logical(1)))) {
      return(unlist(as.list(e)[-1L]))
    }
    NULL
  }
  if (op == "==" && is.character(lhs) && is.symbol(rhs)) {
    tmp <- lhs
    lhs <- rhs
    rhs <- tmp
  }
  if (!op %in% c("==", "%in%") || !is.symbol(lhs)) return(NULL)
  levels <- text_of(rhs)
  if (is.null(levels) || (op == "==" && length(levels) != 1L) ||
        anyNA(levels) || !all(nzchar(levels))) {
    return(NULL)
  }
  list(cov = as.character(lhs), lo = 0, hi = 0, lo_closed = TRUE,
       hi_closed = TRUE, equality = FALSE, categorical = TRUE,
       levels = unique(levels))
}


#' Check `set_agd(subgroup_categorical = )`
#' @return The group names, or `character(0)`.
#' @noRd
.check_subgroup_categorical <- function(categorical, cov_names) {
  if (is.null(categorical)) return(character(0))
  if (!is.character(categorical) || anyNA(categorical) ||
        !all(nzchar(categorical)) || anyDuplicated(categorical)) {
    stop("`subgroup_categorical` must name categorical groups: distinct, ",
         "non-empty text.", call. = FALSE)
  }
  clash <- intersect(categorical, cov_names)
  if (length(clash)) {
    stop(sprintf(paste0(
      "`subgroup_categorical` names %s, a covariate of the model. It names ",
      "the categorical groups that add_integration() declares with ",
      "categorical() over their indicator covariates, under names of their ",
      "own."
    ), paste(sprintf("`%s`", clash), collapse = ", ")), call. = FALSE)
  }
  categorical
}


#' Rows of a table by the levels of a group that share a level
#' @return `NULL`, or the overlap as text.
#' @noRd
.categorical_level_overlap <- function(iv, text) {
  seen <- character(0)
  for (k in seq_along(iv)) {
    hit <- intersect(iv[[k]]$levels, seen)
    if (length(hit)) {
      return(sprintf("the level %s is in more than one row (`%s`)",
                     paste(sprintf("`%s`", hit), collapse = ", "), text[[k]]))
    }
    seen <- c(seen, iv[[k]]$levels)
  }
  NULL
}


#' The level codes of a condition on a group's levels
#'
#' For an ordered group the levels must be a contiguous range in the
#' declared order: the condition is then the band of the latent score
#' between the first and the last, an interval of the code. A nominal
#' group, independent of the other covariates, takes any set: the condition
#' keeps its codes (`codes`, `nominal = TRUE`), and the row's points hold a
#' level drawn from the declared masses renormalized over the set
#' (`.nominal_set_uniforms()`).
#' @noRd
.categorical_level_codes <- function(iv, groups, where) {
  g <- groups[[iv$cov]]
  if (is.null(g)) {
    stop(sprintf(paste0(
      "%s names the levels of the categorical group `%s`, declared in ",
      "set_agd() through `subgroup_categorical`, and add_integration() was ",
      "given no `%s = categorical(...)`. Declare the group over its indicator ",
      "covariates in add_integration()."
    ), where, iv$cov, iv$cov), call. = FALSE)
  }
  names_all <- c(g$indicators, .reference_label(g))
  unknown <- setdiff(iv$levels, names_all)
  if (length(unknown)) {
    stop(sprintf(paste0(
      "%s names %s, which %s not a level of the categorical group `%s` ",
      "declared in add_integration(). Its levels are %s."
    ), where, paste(sprintf("`%s`", unknown), collapse = ", "),
    if (length(unknown) > 1L) "are" else "is", iv$cov,
    paste(sprintf("`%s`", names_all), collapse = ", ")), call. = FALSE)
  }
  codes <- vapply(iv$levels, function(l) {
    if (l == .reference_label(g)) .reference_code(g) else
      .level_code(g, match(l, g$indicators))
  }, numeric(1))
  codes <- sort(unname(codes))
  if (!isTRUE(g$ordered)) {
    return(list(cov = g$name, lo = min(codes), hi = max(codes),
                lo_closed = TRUE, hi_closed = TRUE,
                equality = length(codes) == 1L, codes = codes,
                nominal = TRUE))
  }
  if (any(diff(codes) != 1)) {
    order_text <- names_all[order(c(vapply(seq_along(g$indicators), function(k) {
      .level_code(g, k)
    }, numeric(1)), .reference_code(g)))]
    stop(sprintf(paste0(
      "%s holds levels of the ordered categorical group `%s` that are not ",
      "next to each other in its order (%s). A row of a table on an ordered ",
      "group is a band of its latent score: a contiguous range of levels."
    ), where, g$name, paste(order_text, collapse = ", ")), call. = FALSE)
  }
  list(cov = g$name, lo = min(codes), hi = max(codes), lo_closed = TRUE,
       hi_closed = TRUE, equality = length(codes) == 1L, codes = codes)
}


#' The masses of a set of levels renormalized over the set
#'
#' The one place level probabilities are rescaled on purpose: a row of a
#' table by the levels of a nominal group holds a set of levels, drawn at
#' their declared masses divided by the set's total. A set whose levels the
#' declaration gives no mass holds no patient of the declared population and
#' is refused.
#' @param where The row named for the message.
#' @noRd
.renormalize_over_set <- function(masses, codes, where) {
  m <- masses[codes + 1L]
  if (!(sum(m) > 0)) {
    stop(sprintf(paste0(
      "%s holds only levels to which the declared probabilities give no ",
      "patients, so it has no population to integrate over. Check the ",
      "declared probabilities and the table's conditions."
    ), where), call. = FALSE)
  }
  m / sum(m)
}


#' Uniforms of a nominal group's column on a row that holds a set of levels
#'
#' The row's other columns are those of an ordinary row: a nominal group is
#' independent of them. The group's uniforms, the midpoint ranks of its
#' column, are carried piecewise linearly onto the union of the intervals of
#' the set's levels, each of length its mass, so the code reads each level
#' of the set at its mass renormalized over the set
#' (`.renormalize_over_set()`), within `1 / n_int`.
#' @noRd
.nominal_set_uniforms <- function(u, masses, codes, where = "A row") {
  cum <- c(0, cumsum(masses))
  share <- .renormalize_over_set(masses, codes, where)
  m <- masses[codes + 1L]
  w <- c(0, cumsum(share))
  k <- pmin(findInterval(u, w, left.open = TRUE), length(m))
  k <- pmax(k, 1L)
  frac <- (u - w[k]) / (w[k + 1L] - w[k])
  cum[codes[k] + 1L] + frac * m[k]
}


#' The conditions of subgroup tables on a group's levels need its declaration
#'
#' Every condition of the aggregate data, fitted or reported only, that
#' names the levels of a group must find the group among those declared in
#' add_integration(), with levels that match (`.categorical_level_codes()`).
#' @noRd
.check_categorical_tables <- function(data, groups) {
  agd <- data$agd$data
  conds <- c(agd[[".subgroup"]], data$agd$subgroups[[".subgroup"]])
  conds <- unique(conds[!is.na(conds)])
  for (text in conds) {
    iv <- .subgroup_interval(text)
    if (is.list(iv) && isTRUE(iv$categorical)) {
      .categorical_level_codes(iv, groups,
                               sprintf("The condition `%s`", text))
    }
  }
  invisible(TRUE)
}


#' The probabilities of the rows of a table by a group's levels
#'
#' Each row's probability is the declared mass of its levels on the arm's
#' row; every level of positive mass must be in a row.
#' @param d The group's level code, with its record in `group`.
#' @noRd
.categorical_table_shares <- function(iv, d, row, cov, table, label) {
  if (is.null(d) || is.null(d$group)) {
    stop(sprintf(paste0(
      "Table `%s` of arm %s splits by the levels of the categorical group ",
      "`%s`, and add_integration() was given no `%s = categorical(...)`. ",
      "Declare the group over its indicator covariates in add_integration()."
    ), table, label, cov, cov), call. = FALSE)
  }
  g <- d$group
  m <- .categorical_masses(eval_distr_arg(d$args$prob, row, d$envir),
                           g$reference)
  where <- sprintf("Table `%s` of arm %s", table, label)
  codes <- lapply(iv, function(v) {
    .categorical_level_codes(v, stats::setNames(list(g), cov), where)$codes
  })
  held <- sort(unique(unlist(codes)))
  missing <- setdiff(which(m > 0) - 1L, held)
  if (length(missing)) {
    names_all <- c(g$indicators, .reference_label(g))
    code_of <- c(vapply(seq_along(g$indicators), function(k) .level_code(g, k),
                        numeric(1)), .reference_code(g))
    stop(sprintf(paste0(
      "%s does not hold the level%s %s of `%s`, which the declared ",
      "probabilities give patients. A table must be complete, every patient ",
      "in exactly one of its rows."
    ), where, if (length(missing) > 1L) "s" else "",
    paste(sprintf("`%s`", names_all[match(missing, code_of)]), collapse = ", "),
    cov), call. = FALSE)
  }
  vapply(codes, function(k) sum(m[k + 1L]), numeric(1))
}


#' The level shares of each study for compare_populations()
#'
#' For each study and each declared group whose indicators are all among
#' `covariates`: the share of each level, the masses `q` of the study's rows
#' summed over the points that hold it; the reference under its label.
#' @return A data frame (`study`, `group`, `level`, `share`), or `NULL`
#'   without groups.
#' @noRd
.categorical_level_shares <- function(studies, groups, covariates) {
  groups <- Filter(function(g) all(g$indicators %in% covariates), groups)
  if (!length(groups)) return(NULL)
  rows <- list()
  for (st in studies) {
    if (is.null(st$x) || is.null(st$q) || anyNA(st$q)) next
    q <- st$q / sum(st$q)
    for (g in groups) {
      ind <- colSums(q * st$x[, g$indicators, drop = FALSE])
      rows[[length(rows) + 1L]] <- data.frame(
        study = st$study, group = g$name,
        level = c(.reference_label(g), g$indicators),
        share = c(1 - sum(ind), unname(ind)), stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' The indicators a row of a subgroup table fixes, for a categorical group
#'
#' A row on the levels of a group, or on one indicator of a group declared
#' in add_integration(), holds a set `S` of the group's levels: every
#' indicator of a level outside `S` is 0 on it, and when `S` is one level
#' every indicator is fixed. The group's indicators are those of its
#' declaration when the data have one; otherwise (before add_integration())
#' the covariates among the levels that the conditions of the arm's rows on
#' that group name, which hold every level of a complete table.
#' @return The fixed indicators, or `NULL` when the row is on no group.
#' @noRd
.categorical_row_fixed <- function(iv, agd, data) {
  if (!is.list(iv)) return(NULL)
  groups <- .data_groups(data)
  if (isTRUE(iv$categorical)) {
    g <- groups[[iv$cov]]
    indicators <- if (!is.null(g)) {
      g$indicators
    } else {
      conds <- agd[[".subgroup"]][!is.na(agd[[".subgroup"]])]
      named <- unlist(lapply(conds, function(text) {
        v <- .subgroup_interval(text)
        if (is.list(v) && isTRUE(v$categorical) && v$cov == iv$cov) v$levels
      }))
      intersect(unique(named), data$covariates)
    }
    held <- intersect(iv$levels, indicators)
    if (length(iv$levels) == 1L) return(indicators)
    return(setdiff(indicators, held))
  }
  owner <- Filter(function(g) iv$cov %in% g$indicators, groups)
  if (!length(owner)) return(NULL)
  g <- owner[[1L]]
  holds <- .subgroup_in_interval(c(0, 1), iv)
  if (holds[[2L]] && !holds[[1L]]) return(g$indicators)
  if (holds[[1L]] && !holds[[2L]]) {
    # Every level but this indicator's: one level only with two levels.
    if (length(g$indicators) == 1L) return(g$indicators)
    return(iv$cov)
  }
  character(0)
}


#' Two tables of one categorical group in one arm, checked against each
#' other
#'
#' The rows of each table are sets of the group's levels. Rows of the two
#' tables that share a level are joined, and each connected part is a set
#' of levels that both tables determine (the finest such sets); on each, the
#' patients and the events (for a normal outcome the sums of the outcomes
#' and of their squares, within rounding) and the exposures must agree, as
#' between a table and the overall row. The first set that disagrees is
#' refused by name. When one table refines the other (every set holds one
#' row of the coarser table) the finer one carries all the information of
#' the coarser, and a message says which one the likelihood fits: one table
#' per arm, so no patient is counted twice.
#' @param v The outcome columns (`.check_subgroup_totals()`).
#' @param primary The table the likelihood fits, `NULL` for a joint arm.
#' @noRd
.check_categorical_table_pairs <- function(v, in_table, tab, iv, tol, family,
                                           label, primary = NULL) {
  level_rows <- in_table[vapply(iv[in_table], function(x) {
    isTRUE(x$categorical)
  }, logical(1))]
  if (!length(level_rows)) return(invisible(TRUE))
  covs <- vapply(iv[level_rows], `[[`, character(1), "cov")
  for (cv in unique(covs)) {
    tables <- unique(tab[level_rows][covs == cv])
    if (length(tables) < 2L) next
    for (pair in utils::combn(tables, 2L, simplify = FALSE)) {
      ra <- level_rows[tab[level_rows] == pair[[1L]]]
      rb <- level_rows[tab[level_rows] == pair[[2L]]]
      parts <- .level_set_parts(iv, ra, rb)
      for (part in parts) {
        if (!length(part$a) || !length(part$b)) next
        set_text <- paste0("{", paste(part$levels, collapse = ", "), "}")
        units <- list(list(name = sprintf("table `%s`", pair[[1L]]),
                           rows = part$a),
                      list(name = sprintf("table `%s`", pair[[2L]]),
                           rows = part$b))
        refuse <- function(what, x, y) {
          stop(sprintf(paste0(
            "In arm %s, tables `%s` and `%s` of the categorical group `%s` ",
            "disagree on the levels %s: `%s` counts %s %s and `%s` counts %s. ",
            "Both split the arm's patients by the same levels, so every set ",
            "of levels both determine has the same patients and %s ",
            "(`subgroup_tolerance` = %s). When one table refines the other, ",
            "the finer table carries all the information of the coarser."
          ), label, pair[[1L]], pair[[2L]], cv, set_text, pair[[1L]],
          .fmt_cut(x), what, pair[[2L]], .fmt_cut(y),
          if (family == "ordered") "categories" else "events", .fmt_cut(tol)),
          call. = FALSE)
        }
        sums <- function(x) c(sum(x[part$a]), sum(x[part$b]))
        counted <- .subgroup_counts(v, family)
        for (what in names(counted)) {
          tot <- sums(counted[[what]])
          if (abs(diff(tot)) > tol) refuse(what, tot[[1L]], tot[[2L]])
        }
        if (!is.null(v$E)) {
          tot <- sums(v$E)
          allow <- sum(.rounding_allowance(v$E[c(part$a, part$b)])) + 1e-9
          if (abs(diff(tot)) > allow) refuse("person-time", tot[[1L]], tot[[2L]])
        }
        if (family == "normal") {
          tryCatch(
            .check_subgroup_normal_sums(v, units[[1L]], units[[2L]], label),
            error = function(e) {
              stop(sprintf("On the levels %s of the categorical group `%s`: %s",
                           set_text, cv, conditionMessage(e)), call. = FALSE)
            }
          )
        }
      }
      a_fine <- all(vapply(parts, function(p) length(p$b) <= 1L, logical(1)))
      b_fine <- all(vapply(parts, function(p) length(p$a) <= 1L, logical(1)))
      if ((a_fine || b_fine) && !is.null(primary)) {
        fine <- if (a_fine) pair[[1L]] else pair[[2L]]
        coarse <- if (a_fine) pair[[2L]] else pair[[1L]]
        if (a_fine && b_fine) {
          message(sprintf(paste0(
            "Arm %s: tables `%s` and `%s` of the categorical group `%s` hold ",
            "the same sets of levels. The likelihood fits one table per arm ",
            "(`%s`); the other is reported only, so no patient is counted ",
            "twice."
          ), label, pair[[1L]], pair[[2L]], cv, primary))
        } else {
          message(sprintf(paste0(
            "Arm %s: table `%s` of the categorical group `%s` refines table ",
            "`%s`, so it carries all the information of `%s`. The likelihood ",
            "fits one table per arm (`%s`); the other is reported only, so no ",
            "patient is counted twice.%s"
          ), label, fine, cv, coarse, coarse, primary,
          if (identical(primary, coarse)) {
            sprintf(" Naming `%s` in `subgroup_primary` would fit the finer one.",
                    fine)
          } else {
            ""
          }))
        }
      }
    }
  }
  invisible(TRUE)
}


#' The finest sets of levels two tables of one group both determine
#'
#' The rows of the two tables joined when they share a level; each
#' connected part gives its rows in each table and its levels.
#' @noRd
.level_set_parts <- function(iv, ra, rb) {
  rows <- c(ra, rb)
  part <- seq_along(rows)
  find <- function(i) {
    while (part[[i]] != i) i <- part[[i]]
    i
  }
  for (i in seq_along(rows)) {
    for (j in seq_along(rows)) {
      if (j <= i) next
      if (length(intersect(iv[[rows[[i]]]]$levels, iv[[rows[[j]]]]$levels))) {
        a <- find(i)
        b <- find(j)
        if (a != b) part[[b]] <- a
      }
    }
  }
  roots <- vapply(seq_along(rows), find, integer(1))
  lapply(unique(roots), function(r0) {
    members <- rows[roots == r0]
    list(a = intersect(members, ra), b = intersect(members, rb),
         levels = sort(unique(unlist(lapply(members, function(k) {
           iv[[k]]$levels
         })))))
  })
}


# predict() with newdata ------------------------------------------------------

#' Refuse `newdata` rows that break a declared group's exclusivity
#'
#' Each indicator of a group declared in add_integration() must be 0 or 1
#' in every row of `newdata`, and at most one of them 1.
#' @noRd
.check_newdata_categorical <- function(object, newdata) {
  if (is.null(newdata) || !is.data.frame(newdata) || !is.list(object) ||
        !is.list(object$data)) {
    return(invisible(TRUE))
  }
  groups <- .data_groups(object$data)
  for (g in groups) {
    if (!all(g$indicators %in% names(newdata))) next
    ind <- as.matrix(.as_double_columns(newdata[, g$indicators, drop = FALSE],
                                        g$indicators))
    if (!is.numeric(ind)) next
    bad <- (!is.na(ind) & !(ind == 0 | ind == 1))
    rows <- which(rowSums(ind, na.rm = TRUE) > 1 | rowSums(bad) > 0)
    if (length(rows)) {
      stop(sprintf(paste0(
        "`newdata` row%s %s %s the categorical group `%s` (%s), declared in ",
        "add_integration(): each indicator must be 0 or 1 and at most one of ",
        "them 1, as for a patient."
      ), if (length(rows) > 1L) "s" else "",
      paste(utils::head(rows, 10L), collapse = ", "),
      if (length(rows) > 1L) "break" else "breaks", g$name,
      paste(g$indicators, collapse = ", ")), call. = FALSE)
    }
  }
  invisible(TRUE)
}
