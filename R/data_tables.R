# Data with several treatments, studies or sources: the treatments, studies
# and arms tables, the stacked rows, the checks at the door, and the refusal
# used by every function that does not take such data yet.

# Columns that combine_data() adds to the stacked rows of the second shape;
# reserved in every set_*() function so that no covariate is overwritten.
.network_columns <- c(".arm", ".source", ".table")

# Every column the package writes beside the covariates, by the constructor
# whose data reach the write: the set_*() functions and combine_data();
# unnest_integration() beside the integration points of aggregate rows; the
# exposure the count stc() writes into its prediction data; the arm factor
# of the network negative binomial stc() in patient rows; and the event
# indicator of the survival stc() in patient and reconstructed rows.
# A covariate of one of these names is refused by that constructor, so that
# none is overwritten. tests/repo/test-reserved-columns.R holds this list to
# the writes in R/.
.reserved_columns <- lapply(list(
  ipd = c(".study", ".trt", ".outcome", ".exposure", ".follow_up", ".arm_f"),
  agd = c(".study", ".trt", ".n", ".r", ".y", ".se", ".E", ".follow_up",
          ".int_id", ".agd_row", ".exposure", ".subgroup", ".subgroup_table",
          ".fitted", ".input_row", ".subgroup_tolerance",
          ".rate_row_weights", ".subgroup_method", ".role", ".joint_table1",
          ".joint_table2", ".joint_level1", ".joint_rest1", ".joint_level2",
          ".joint_rest2", ".joint_a", ".joint_b", ".joint_ra", ".joint_rb"),
  # Written for strata (set_strata()), which take every family of set_agd()
  # and not survival aggregate data; reserved in set_agd() alone.
  agd_strata = c(".row", ".count"),
  ipd_survival = c(".study", ".trt", ".time", ".start_time", ".delay_time",
                   ".status", ".stc_event"),
  agd_survival = c(".study", ".trt", ".time", ".start_time", ".delay_time",
                   ".status", ".stc_event", ".int_id", ".agd_row")
), c, .network_columns)

#' Normalize one source object, a list of them, or NULL to a list
#' @noRd
.as_source_list <- function(x, cls, msg) {
  if (is.null(x)) return(list())
  if (inherits(x, cls)) return(list(x))
  if (is.list(x) && !is.object(x) &&
        all(vapply(x, inherits, logical(1), what = cls))) {
    return(unname(x))
  }
  stop(msg, ", or be a list of such objects.", call. = FALSE)
}

#' Is the input the two-treatment shape?
#'
#' One patient-level source with one treatment, one aggregate source with
#' another treatment, and one reconstructed arm when the aggregate data are
#' survival data. Everything else is the second shape, and so are ordered
#' outcomes, whatever their layout.
#' @noRd
.is_two_treatment_input <- function(ipd_list, agd_list) {
  if (length(ipd_list) != 1L || length(agd_list) != 1L) return(FALSE)
  # Ordered outcomes are always data of the second shape.
  if (identical(ipd_list[[1L]]$family, "ordered") ||
        identical(agd_list[[1L]]$family, "ordered")) {
    return(FALSE)
  }
  ipd_trt <- unique(as.character(ipd_list[[1L]]$treatment))
  agd_trt <- unique(as.character(agd_list[[1L]]$treatment))
  length(ipd_trt) == 1L && length(agd_trt) == 1L && ipd_trt != agd_trt &&
    (agd_list[[1L]]$n_arms %||% 1L) == 1L
}

#' Does an mlumr_data object have the second shape?
#' @noRd
.is_network_data <- function(x) {
  # A fit built by hand can carry data that are not a list.
  is.list(x) && !is.null(x[["arms"]])
}

#' Functions that take the second shape, and the families they take it for
#'
#' They take it only with two or more treatments: one treatment in several
#' studies is not a comparison.
#' @noRd
.second_shape_families <- list(
  mlumr = c("binomial", "normal", "poisson", "negbinomial", "survival"),
  check_identification = c("binomial", "normal", "poisson", "negbinomial",
                           "survival"),
  naive = c("binomial", "normal", "poisson", "negbinomial", "survival",
            "ordered"),
  stc = c("binomial", "normal", "poisson", "negbinomial", "survival")
)

#' The families of `.second_shape_families`, as words
#' @noRd
.second_shape_family_text <- function(what) {
  fam <- .second_shape_families[[what]]
  paste0(paste(utils::head(fam, -1L), collapse = ", "), " and ",
         utils::tail(fam, 1L))
}

#' The families both naive() and stc() take in the second shape, and those
#' only one of them takes, as words
#'
#' @return A list: `both` (the families of both, as words) and `extra` (a
#'   clause naming the families only one of them takes, such as ", and
#'   naive() also the ordered family"; empty when they take the same).
#' @noRd
.second_shape_bench_text <- function() {
  naive_f <- .second_shape_families$naive
  stc_f <- .second_shape_families$stc
  words <- function(f) {
    if (length(f) == 1L) return(f)
    paste0(paste(utils::head(f, -1L), collapse = ", "), " and ",
           utils::tail(f, 1L))
  }
  extra <- ""
  for (what in c("naive", "stc")) {
    only <- setdiff(if (what == "naive") naive_f else stc_f,
                    if (what == "naive") stc_f else naive_f)
    if (length(only)) {
      extra <- paste0(extra, sprintf(", and %s() also the %s %s", what,
                                     words(only),
                                     if (length(only) == 1L) "family" else
                                       "families"))
    }
  }
  list(both = words(intersect(naive_f, stc_f)), extra = extra)
}

#' Refuse the second shape in a function that does not take it yet
#'
#' @param x Any object; only an `mlumr_data` of the second shape is refused,
#'   unless `.second_shape_families` lists `what` with the data's family and
#'   the data have two or more treatments. Multiply imputed data are refused
#'   as one imputation is first, so that data of the second shape hear why.
#' @param what Name of the calling function, for the message.
#' @noRd
.require_classic_shape <- function(x, what) {
  if (inherits(x, "mlumr_mi_data")) {
    .require_classic_shape(x$imputations[[1L]], what)
  }
  .refuse_imputed(x, what)
  if (!inherits(x, "mlumr_data") || !.is_network_data(x)) {
    return(invisible(TRUE))
  }
  if ((x$family %||% "binomial") %in% .second_shape_families[[what]] &&
        nrow(x$treatments) >= 2L) {
    return(invisible(TRUE))
  }
  if (identical(x$family, "ordered")) {
    stop(sprintf(paste0(
      "%s() does not take ordered categorical outcomes yet. The data ",
      "functions declare and combine them (set_ipd(), set_agd(), ",
      "combine_data(), add_integration())."
    ), what), call. = FALSE)
  }
  msg <- paste0(
    "%s() does not yet support data with more than two treatments or more ",
    "than two sources, or any layout other than one patient-level source ",
    "with one treatment and one aggregate source with another. The data ",
    "functions accept such data. mlumr() takes those with two or more ",
    "treatments and both patient-level and aggregate data, in the %s ",
    "families; check_identification() those with two or more treatments and ",
    "patient-level data, and naive() and stc() those with two or more ",
    "treatments, in the %s families%s. ",
    "Here, family: %s; treatments: %d; sources: %d; studies: %d; arms: %d."
  )
  bench <- .second_shape_bench_text()
  stop(sprintf(msg, what, .second_shape_family_text("mlumr"),
               bench$both, bench$extra, x$family %||% "binomial",
               nrow(x$treatments), .n_sources(x$studies), nrow(x$studies),
               nrow(x$arms)),
       call. = FALSE)
}

#' Say that a two-treatment fit gives the studies of a source one intercept
#'
#' Two-treatment data take one intercept per treatment, so the studies inside
#' a source share it. Supplied as separate sources, the same studies take the
#' study intercepts of the second shape instead. Called once per fit.
#' @param data Two-treatment `mlumr_data`.
#' @param verbose Passed to `mlumr_message()`.
#' @noRd
.note_pooled_studies <- function(data, verbose = TRUE) {
  for (part in c("ipd", "agd")) {
    studies <- unique(as.character(data[[part]]$data[[".study"]]))
    if (length(studies) < 2L) next
    treatment <- unique(as.character(data[[part]]$data[[".trt"]]))
    msg <- paste0(
      "The %s source holds %d studies of %s (%s); a two-treatment fit gives ",
      "them one intercept. Supply each study as its own source in ",
      "combine_data() for one intercept per study."
    )
    kind <- if (part == "ipd") "patient-level" else "aggregate"
    mlumr_message(sprintf(msg, kind, length(studies),
                          paste(treatment, collapse = ", "),
                          paste(studies, collapse = ", ")),
                  verbose = verbose)
  }
  invisible(TRUE)
}

#' Refuse data in which every study has patient-level data
#'
#' Such data can be combined and checked, but mlumr() combines patient-level
#' data with aggregate data and integrates over the aggregate studies'
#' covariate distributions, and these data have none.
#' @noRd
.stop_patient_level_only <- function() {
  stop(paste0(
    "mlumr() does not fit data in which every study has patient-level data: it ",
    "combines patient-level data with aggregate data by integrating over the ",
    "covariate distributions of the aggregate studies, and these data have no ",
    "aggregate rows. With patient-level data for every study, a regression ",
    "of the outcome on treatment and the covariates fitted to the stacked ",
    "patients makes the comparison directly. ",
    "check_identification() and compare_populations() take these data."
  ), call. = FALSE)
}

#' Number of sources behind a studies table
#' @noRd
.n_sources <- function(studies) {
  length(unique(paste(studies$type, studies$source)))
}

#' Key of an arm within one source: its study and its treatment
#' @noRd
.arm_key <- function(study, trt) {
  paste(as.character(study), as.character(trt), sep = "\r")
}

#' The index and comparator treatment labels of two-treatment data, as text
#'
#' Every reader of the two labels goes through here. Data built by 0.2.2 or
#' earlier store each label as its column gave it, a factor or a number, and
#' `c()` of the two gives integer codes (and their `treatments`, stored that
#' way, holds no label at all), so each is converted on its own.
#' @param data A two-treatment `mlumr_data`.
#' @return Character vector: the index label, then the comparator label.
#' @noRd
.treatment_labels <- function(data) {
  c(as.character(data$index_treatment),
    as.character(data$comparator_treatment))
}

#' The rows of a source that enter the likelihood
#' @noRd
.likelihood_rows <- function(src) {
  if (inherits(src, "mlumr_agd_surv")) src$pseudo_ipd else src$data
}

#' Arms of one source, in the order they first appear
#' @noRd
.source_arms <- function(src, type, position) {
  rows <- .likelihood_rows(src)
  key <- .arm_key(rows[[".study"]], rows[[".trt"]])
  keys <- unique(key)
  id <- match(key, keys)
  first <- match(keys, key)
  n_rows <- tabulate(id, length(keys))
  n <- if (type == "ipd" || inherits(src, "mlumr_agd_surv")) {
    as.numeric(n_rows)
  } else if (".n" %in% names(rows)) {
    vapply(seq_along(keys), function(i) sum(as.numeric(rows[[".n"]][id == i])),
           numeric(1))
  } else {
    rep(NA_real_, length(keys))
  }
  list(
    keys = keys,
    arms = data.frame(
      study = as.character(rows[[".study"]][first]),
      treatment = as.character(rows[[".trt"]][first]),
      type = type,
      source = position,
      n = n,
      n_rows = n_rows,
      stringsAsFactors = FALSE
    )
  )
}

#' Treatments, studies and arms tables of a list of sources
#'
#' Everything is in input order: sources in the order given, arms in the
#' order they first appear in a source, treatments and studies in the order
#' they first appear among the arms. Nothing is sorted.
#' @noRd
.network_tables <- function(sources, type, position) {
  per_source <- lapply(seq_along(sources), function(i) {
    .source_arms(sources[[i]], type[[i]], position[[i]])
  })
  arms <- do.call(rbind, lapply(per_source, `[[`, "arms"))
  rownames(arms) <- NULL
  treatment <- unique(arms$treatment)
  arms$arm <- seq_len(nrow(arms))
  arms$trt <- match(arms$treatment, treatment)
  arms <- arms[c("arm", "study", "treatment", "trt", "type", "source", "n",
                 "n_rows")]

  treatments <- data.frame(
    trt = seq_along(treatment),
    treatment = treatment,
    n_studies = vapply(treatment, function(t) {
      length(unique(paste(arms$study, arms$type, arms$source)[arms$treatment == t]))
    }, integer(1), USE.NAMES = FALSE),
    n_arms = vapply(treatment, function(t) sum(arms$treatment == t),
                    integer(1), USE.NAMES = FALSE),
    n = vapply(treatment, function(t) sum(arms$n[arms$treatment == t]),
               numeric(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )

  study_key <- paste(arms$study, arms$type, arms$source, sep = "\r")
  keys <- unique(study_key)
  first <- match(keys, study_key)
  studies <- data.frame(
    study = arms$study[first],
    type = arms$type[first],
    source = arms$source[first],
    n_arms = tabulate(match(study_key, keys), length(keys)),
    n = vapply(keys, function(k) sum(arms$n[study_key == k]), numeric(1),
               USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )

  list(treatments = treatments, studies = studies, arms = arms,
       keys = lapply(per_source, `[[`, "keys"))
}

#' Check that the sources can be combined: one family, or one of the pairs of
#' `.likelihood_pairs`, one covariate set, and one covariate specification
#' across the aggregate sources
#' @noRd
.check_network_sources <- function(sources, type, label) {
  .check_source_families(sources[type == "ipd"], sources[type == "agd"],
                         label[type == "ipd"], label[type == "agd"])
  if (identical(sources[[1L]]$family, "ordered")) {
    .check_ordered_categories(sources, label)
  }
  ref <- sources[[1L]]$covariates
  for (i in seq_along(sources)[-1L]) {
    covs <- sources[[i]]$covariates
    if (!identical(sort(covs), sort(ref))) {
      stop(sprintf("%s has covariates %s but %s has covariates %s. All sources must have the same covariates.",
                   label[[i]], paste(covs, collapse = ", "), label[[1L]],
                   paste(ref, collapse = ", ")), call. = FALSE)
    }
  }
  agd <- which(type == "agd")
  describe <- function(info) {
    sprintf("%s (%s)", info$type, if (is.na(info$sd_col)) "no SD" else "with SD")
  }
  for (i in agd[-1L]) {
    for (cov in ref) {
      a <- sources[[agd[[1L]]]]$cov_info[[cov]]
      b <- sources[[i]]$cov_info[[cov]]
      if (!identical(a, b)) {
        stop(sprintf(paste0("Covariate '%s' is %s in %s but %s in %s. Aggregate ",
                            "sources must describe each covariate the same way."),
                     cov, describe(b), label[[i]], describe(a),
                     label[[agd[[1L]]]]), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' Stack data frames whose optional columns differ, filling with NA
#' @noRd
.stack_rows <- function(frames) {
  cols <- unique(unlist(lapply(frames, names)))
  frames <- lapply(frames, function(d) {
    for (col in setdiff(cols, names(d))) d[[col]] <- NA
    d[cols]
  })
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  out
}

#' Rows of one source with labels as character and the arm and source codes
#' @noRd
.label_rows <- function(d, keys, offset, position) {
  d[[".study"]] <- as.character(d[[".study"]])
  d[[".trt"]] <- as.character(d[[".trt"]])
  d[[".arm"]] <- offset + match(.arm_key(d[[".study"]], d[[".trt"]]), keys)
  d[[".source"]] <- position
  d
}

#' Build the second shape
#' @noRd
.combine_network <- function(ipd_list, agd_list) {
  sources <- c(ipd_list, agd_list)
  if (length(sources) == 0L) {
    stop("Supply at least one source: `ipd`, `agd` or both.", call. = FALSE)
  }
  type <- rep(c("ipd", "agd"), c(length(ipd_list), length(agd_list)))
  position <- c(seq_along(ipd_list), seq_along(agd_list))
  label <- sprintf("%s[[%d]]", type, position)
  .check_network_sources(sources, type, label)
  if (identical(sources[[1L]]$family, "ordered")) {
    .check_ordered_boundaries(sources, type)
  }

  tabs <- .network_tables(sources, type, position)
  arms <- tabs$arms
  .check_network_studies(tabs$studies, label, type, position)
  .check_contrast_labels(arms)
  .inform_multi_arm_studies(tabs$studies)

  offsets <- cumsum(c(0L, lengths(tabs$keys)))
  labeled <- lapply(seq_along(sources), function(i) {
    src <- sources[[i]]
    d <- .label_rows(src$data, tabs$keys[[i]], offsets[[i]], position[[i]])
    if (type[[i]] == "agd" && !inherits(src, "mlumr_agd_surv")) {
      d[[".table"]] <- 1L
    }
    pseudo <- if (inherits(src, "mlumr_agd_surv")) {
      .label_rows(src$pseudo_ipd, tabs$keys[[i]], offsets[[i]], position[[i]])
    }
    list(data = d, pseudo = pseudo)
  })

  family <- sources[[1L]]$family
  ipd <- if (length(ipd_list)) {
    .network_ipd(ipd_list[[1L]], .stack_rows(lapply(labeled[type == "ipd"], `[[`, "data")))
  }
  agd <- if (length(agd_list)) {
    .network_agd(agd_list[[1L]], labeled[type == "agd"])
  }
  if (!is.null(agd)) {
    # Rows of data with subgroup tables are named by their positions in the
    # data each source was given as; rows of the other sources keep theirs.
    pos <- agd$data[[".input_row"]]
    if (!is.null(pos)) {
      within <- stats::ave(seq_along(pos), agd$data[[".source"]],
                           FUN = seq_along)
      pos[is.na(pos)] <- within[is.na(pos)]
      agd$data[[".input_row"]] <- pos
    }
    agd$strata <- .stack_strata(agd_list)
    # Each table row keeps its source, since positions count within one,
    # and its arm in the stacked data.
    tables <- lapply(seq_along(agd_list), function(i) {
      s <- agd_list[[i]]$subgroups
      if (!is.null(s)) {
        k <- length(ipd_list) + i
        s[[".source"]] <- i
        s[[".arm"]] <- offsets[[k]] +
          match(.arm_key(s[[".study"]], s[[".trt"]]), tabs$keys[[k]])
      }
      s
    })
    if (any(lengths(tables) > 0L)) {
      agd$subgroups <- .stack_rows(Filter(Negate(is.null), tables))
    }
    .check_rate_row_populations(agd, network = TRUE)
  }
  covariates <- sources[[1L]]$covariates

  out <- list(
    ipd = ipd,
    agd = agd,
    family = family,
    covariates = covariates,
    n_covariates = length(covariates),
    treatments = tabs$treatments,
    studies = tabs$studies,
    arms = arms,
    has_integration = FALSE
  )
  if (identical(family, "ordered")) out$categories <- sources[[1L]]$categories
  class(out) <- c("mlumr_data", "list")
  out
}

#' A study label may belong to one source only
#' @noRd
.check_network_studies <- function(studies, label, type, position) {
  dup <- unique(studies$study[duplicated(studies$study)])
  if (length(dup)) {
    in_dup <- studies$study %in% dup
    where <- label[match(paste(studies$type, studies$source)[in_dup],
                         paste(type, position))]
    stop(sprintf(paste0("Study label(s) %s used by more than one source (%s). ",
                        "A study's arms come from one source: label each ",
                        "source's studies with `study` so that no label is ",
                        "shared."),
                 paste(sQuote(dup), collapse = ", "),
                 paste(unique(where), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Labels that keep every contrast name distinct
#'
#' A contrast is named `"A vs B"`, where each side is a treatment or, for an
#' unpooled contrast, an arm labeled `"study (treatment)"`. The rule: no
#' treatment label and no arm label contains `"vs"` as a word of its own
#' (`" vs "` once the label is padded with a space at each end, which also
#' catches a label that starts with `"vs "` or ends with `" vs"`), and no
#' two arms have the same label. Then every name contains `" vs "` once and
#' splits there into the two labels it was made from, so two contrasts never
#' share a name.
#' @param arms The arms table of the second shape.
#' @noRd
.check_contrast_labels <- function(arms) {
  arm <- sprintf("%s (%s)", arms$study, arms$treatment)
  labels <- unique(c(arms$treatment, arm))
  bad <- labels[grepl(" vs ", paste0(" ", labels, " "), fixed = TRUE)]
  if (length(bad)) {
    stop(sprintf(paste0(
      "Treatment and arm labels may not contain \"vs\" as a word, which ",
      "separates the two sides of a contrast name: %s. An arm is labeled ",
      "\"study (treatment)\". Rename the treatments or studies."
    ), paste0("`", bad, "`", collapse = ", ")), call. = FALSE)
  }
  twice <- unique(arm[duplicated(arm)])
  if (length(twice)) {
    stop(sprintf(paste0(
      "Two arms have the label %s (\"study (treatment)\"), so their ",
      "contrasts would have the same names. Rename the treatments or ",
      "studies."
    ), paste0("`", twice, "`", collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Say once per call that the arms of a study enter as single-arm evidence
#' @noRd
.inform_multi_arm_studies <- function(studies) {
  multi <- studies$study[studies$n_arms > 1L]
  if (length(multi)) {
    message(sprintf(paste0(
      "Studies with more than one arm: %s. Each arm enters as separate ",
      "single-arm evidence, which ignores the randomization and the ",
      "dependence between the arms of a study. For randomized comparisons ",
      "the method is multilevel network meta-regression (ML-NMR), with ",
      "bridging (ML-NMR-B) when single-arm studies are also present."
    ), paste(multi, collapse = ", ")))
  }
  invisible(TRUE)
}

#' Stacked patient-level data of the second shape
#' @noRd
.network_ipd <- function(first, data) {
  out <- list(
    data = data,
    n = nrow(data),
    treatment = unique(data[[".trt"]]),
    covariates = first$covariates,
    family = first$family,
    type = "ipd"
  )
  # The follow-up flag of set_ipd(), so that the stacked source can be
  # combined again (`.check_source_families()`).
  out$follow_up <- first[["follow_up"]]
  out$categories <- first[["categories"]]
  out <- c(out, if (first$family == "survival") {
    list(n_events = sum(data[[".status"]] != 0L))
  } else {
    .ipd_outcome_summary(data, first$family, first[["categories"]])
  })
  class(out) <- c("mlumr_ipd", "list")
  out
}

#' Stacked aggregate data of the second shape
#' @noRd
.network_agd <- function(first, labeled) {
  data <- .stack_rows(lapply(labeled, `[[`, "data"))
  out <- list(
    data = data,
    treatment = unique(data[[".trt"]]),
    covariates = first$covariates,
    cov_info = first$cov_info,
    family = first$family,
    type = "agd"
  )
  out$follow_up <- first[["follow_up"]]
  out$categories <- first[["categories"]]
  if (!inherits(first, "mlumr_agd_surv")) {
    class(out) <- c("mlumr_agd", "list")
    return(out)
  }
  pseudo <- .stack_rows(lapply(labeled, `[[`, "pseudo"))
  out$pseudo_ipd <- pseudo
  out$n_arms <- nrow(data)
  out$n_pseudo <- nrow(pseudo)
  out$n_events <- sum(pseudo[[".status"]] != 0L)
  class(out) <- c("mlumr_agd_surv", "mlumr_agd", "list")
  out
}

#' "1 study", "2 studies"
#' @noRd
.n_of <- function(n, one, many) {
  sprintf("%d %s", n, if (n == 1L) one else many)
}

#' Print the second shape (called from print.mlumr_data())
#' @noRd
.print_network_data <- function(x) {
  n_ipd <- length(unique(x$studies$source[x$studies$type == "ipd"]))
  n_agd <- length(unique(x$studies$source[x$studies$type == "agd"]))
  cat(sprintf("%s, %s, %s (%s: %d patient-level, %d aggregate)\n\n",
              .n_of(nrow(x$treatments), "treatment", "treatments"),
              .n_of(nrow(x$studies), "study", "studies"),
              .n_of(nrow(x$arms), "arm", "arms"),
              .n_of(n_ipd + n_agd, "source", "sources"), n_ipd, n_agd))
  cat("Treatments:\n")
  print(x$treatments, row.names = FALSE)
  cat("\nArms:\n")
  print(x$arms[c("arm", "study", "treatment", "type", "n", "n_rows")],
        row.names = FALSE)
  cat("\n")
  if (identical(x$family, "ordered")) .print_ordered_data(x)
  .print_covariates_and_integration(x)
  later <- Filter(function(f) !"ordered" %in% .second_shape_families[[f]],
                  c("mlumr", "naive", "stc"))
  if (identical(x$family, "ordered") && length(later)) {
    words <- paste0(later, "()")
    if (length(words) > 1L) {
      words <- paste(paste(utils::head(words, -1L), collapse = ", "), "and",
                     utils::tail(words, 1L))
    }
    cat(sprintf("\n%s %s not take ordered categorical outcomes yet.\n",
                words, if (length(later) == 1L) "does" else "do"))
    return(invisible(x))
  }
  cat("\nmlumr() fits data of this shape with two or more treatments and",
      "both patient-level and aggregate data,\nfor the",
      .second_shape_family_text("mlumr"), "families (see `intercepts` in",
      "?mlumr);\n")
  bench <- .second_shape_bench_text()
  cat("naive() and stc() compare its arms for the ", bench$both,
      " families", bench$extra, ",\nwith two or more treatments (see the ",
      "sections on several treatments in ?naive and ?stc).\n", sep = "")
  invisible(x)
}

#' Summarize combined data
#'
#' The treatments, studies and arms of an `mlumr_data` object, for either
#' shape. For two-treatment data the tables are built on the fly; the object
#' itself does not change.
#'
#' @param object An `mlumr_data` object from [combine_data()].
#' @param x A `summary.mlumr_data` object.
#' @param ... Unused.
#' @return An object of class `summary.mlumr_data`: a list with `family`
#'   (of the patient-level data), `agd_family` (of the aggregate data),
#'   `covariates`, `has_integration`, and the `treatments`, `studies` and
#'   `arms` tables described in [combine_data()].
#' @export
summary.mlumr_data <- function(object, ...) {
  tabs <- if (.is_network_data(object)) {
    object[c("treatments", "studies", "arms")]
  } else {
    .network_tables(list(object$ipd, object$agd), c("ipd", "agd"),
                    c(1L, 1L))[c("treatments", "studies", "arms")]
  }
  out <- c(list(family = object$family,
                agd_family = .agd_row_likelihood(object),
                covariates = object$covariates,
                has_integration = object$has_integration), tabs,
           list(left_out = .subgroup_left_out(object)))
  class(out) <- "summary.mlumr_data"
  out
}

#' @rdname summary.mlumr_data
#' @export
print.summary.mlumr_data <- function(x, ...) {
  cat(sprintf("Combined data (%s): %s, %s, %s\n\n",
              .data_family_label(x$family, x$agd_family %||% x$family),
              .n_of(nrow(x$treatments), "treatment", "treatments"),
              .n_of(nrow(x$studies), "study", "studies"),
              .n_of(nrow(x$arms), "arm", "arms")))
  cat("Treatments:\n")
  print(x$treatments, row.names = FALSE)
  cat("\nStudies:\n")
  print(x$studies, row.names = FALSE)
  cat("\nArms:\n")
  print(x$arms, row.names = FALSE)
  cat("\nCovariates:", paste(x$covariates, collapse = ", "), "\n")
  if (length(x$left_out)) {
    cat("\nSubgroup tables (rows left out are reported, not fitted):\n")
    cat(paste0("  ", x$left_out, "\n"), sep = "")
  }
  invisible(x)
}
