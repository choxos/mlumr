#' The scoring units of a fit, one row per pointwise term
#'
#' A table with one row per column of `extract_log_lik()`, in its order: the
#' patients, then the aggregate terms (one per aggregate row of the data, a
#' joint cohort at the row that carries it, or for reconstructed survival
#' data one per pseudo-individual once tied rows are expanded). Each row
#' holds what identifies the observation set the term scores:
#'
#' * `.side`, `"ipd"` or `"agd"`;
#' * the outcome inputs of the likelihood (`.scoring_identity()`), each
#'   placed at its row: a patient's outcome, exposure, follow-up or times; an
#'   aggregate row's summaries; a cohort's margins (`H`, `R`); a
#'   pseudo-individual's time and status;
#' * when the fit stores its data rows, the study and treatment of the row,
#'   and its row identity: a patient's covariates; an aggregate row's
#'   covariate summaries and, for subgroup and joint rows, the condition and
#'   margins it reports; a pseudo-individual's arm summaries.
#'
#' Local numbering (`.arm`, `.source`, `.input_row`, `agd_arm`) is left out
#' where the data rows are read, since two fits of the same data may number
#' them differently. Fields with another shape (scalars, matrices other than
#' the cohort margins) are returned in `whole`, compared as a whole.
#'
#' The data rows are read only when their number matches the terms on each
#' side; otherwise `rows` is `FALSE` and the table holds the outcome inputs
#' alone, which the caller compares in row order only.
#' @param object An `mlumr_fit` object.
#' @return A list: `table` (a data frame), `labels` (a named character
#'   vector giving each column's description for messages), `family_fields`
#'   (columns that only some likelihoods read), `whole` (a named list) and
#'   `rows` (whether the data rows were read).
#' @noRd
.scoring_units <- function(object) {
  raw <- .scoring_identity(object)
  family_fields <- attr(raw, "family_fields")
  sd <- .tieagg_expand_rows(object$stan_data)
  survival <- identical(object$family, "survival")
  n_ipd <- as.integer(sd$n_ipd %||% length(raw$y_ipd %||% raw$ipd_time))
  G <- as.integer(sd$G %||% 0L)
  n_rows <- as.integer(sd$n_agd_rows %||% 0L)
  n_agd <- if (survival) {
    times <- length(raw$agd_time)
    as.integer(if (times) times else sum(raw$n_agd %||% 0L))
  } else {
    n_rows + G
  }
  n <- n_ipd + n_agd
  ipd_at <- seq_len(n_ipd)
  agd_at <- n_ipd + seq_len(n_agd)
  ipd_fields <- c("y_ipd", "E_ipd", "ipd_time", "ipd_start_time",
                  "ipd_delay_time", "ipd_status", "follow_up_ipd")
  row_fields <- c("r_agd", "n_agd", "y_agd", "se_agd", "E_agd",
                  "n_agd_patients", "follow_up_agd")
  # Ordered rows: a count and a mask per category, one row per program row.
  matrix_row_fields <- c("r_agd", "reported")
  pseudo_fields <- c("agd_time", "agd_start_time", "agd_delay_time",
                     "agd_status", "agd_arm")
  acc <- new.env(parent = emptyenv())
  acc$tab <- list(.side = rep(c("ipd", "agd"), c(n_ipd, n_agd)))
  acc$labels <- c(.side = "the number of patients and of aggregate terms")
  label <- function(f) sprintf("`stan_data$%s`", f)
  put <- function(at, values, name, lab) {
    col <- rep(NA_real_, n)
    col[at] <- as.numeric(values)
    acc$tab[[name]] <- col
    acc$labels[[name]] <- lab
  }
  whole <- list()
  # The program's aggregate rows, at the rows of the data they read.
  program_rows <- if (G > 0L && length(sd$ordinary_row) == n_rows) {
    n_ipd + as.integer(sd$ordinary_row)
  } else if (G == 0L) {
    agd_at
  }
  for (f in names(raw)) {
    v <- raw[[f]]
    flat <- length(dim(v)) <= 1L
    if (f %in% ipd_fields && flat && length(v) == n_ipd) {
      put(ipd_at, v, f, label(f))
    } else if (!survival && f %in% row_fields && flat &&
                 length(v) == length(program_rows)) {
      put(program_rows, v, f, label(f))
    } else if (!survival && f %in% matrix_row_fields &&
                 length(dim(v)) == 2L && nrow(v) == length(program_rows)) {
      for (j in seq_len(ncol(v))) {
        put(program_rows, v[, j], sprintf("%s[,%d]", f, j), label(f))
      }
    } else if (survival && f %in% pseudo_fields && flat &&
                 length(v) == n_agd) {
      put(agd_at, v, f, label(f))
    } else if (f %in% c("H", "R") && G > 0L && length(dim(v)) == 2L &&
                 nrow(v) == G && length(sd$joint_row) == G) {
      for (j in seq_len(ncol(v))) {
        put(n_ipd + as.integer(sd$joint_row), v[, j],
            sprintf("%s[,%d]", f, j), label(f))
      }
    } else if (!(f %in% c("H", "R") && G == 0L)) {
      whole[[label(f)]] <- as.numeric(v)
    }
  }
  # The labels of an ordered outcome's categories: the codes of two fits
  # mean the same outcome only under the same labels.
  if (!is.null(object$data[["categories"]])) {
    whole[["the outcome categories"]] <-
      as.character(object$data[["categories"]])
  }
  tab <- acc$tab
  labels <- acc$labels
  data_cols <- .scoring_data_columns(object, sd, n_ipd, n_agd, survival)
  rows <- !is.null(data_cols)
  if (rows) {
    # Local numbering, which the data columns replace.
    tab$agd_arm <- NULL
    labels <- labels[names(labels) != "agd_arm"]
    for (nm in names(data_cols$table)) {
      tab[[nm]] <- data_cols$table[[nm]]
      labels[[nm]] <- data_cols$labels[[nm]]
    }
  }
  tab <- .scoring_joint_order(tab)
  # The likelihood's outcome inputs, which both fits must hold; the arm
  # number is local numbering, not an outcome.
  outcome <- setdiff(names(acc$tab), c(".side", "agd_arm"))
  list(table = as.data.frame(tab, stringsAsFactors = FALSE,
                             check.names = FALSE, optional = TRUE),
       labels = labels, family_fields = family_fields, whole = whole,
       rows = rows, outcome = outcome, strata = data_cols$strata,
       kinds = .observation_kinds(object, n_ipd, n_agd))
}


#' What each side of a fit observes, as its likelihood reads it
#'
#' A pointwise term is a log density of one observation, and two fits'
#' terms are on one scale only when they are densities of the same
#' observation with respect to the same measure. The patients' outcome is a
#' binary outcome (`binomial`), a continuous outcome (`normal`), a count
#' over an exposure (`poisson`, `negbinomial`) or an event time
#' (`survival`); an aggregate row is events out of a sample size (every
#' binary row likelihood), a mean with its standard error (`normal`),
#' events over an exposure (`poisson`, `negbinomial`) or reconstructed
#' event times (`survival`). Within one kind the likelihoods are different
#' models of the same observation (the Poisson and the negative binomial of
#' a count; the plain, two-moment and exact likelihoods of a binary row)
#' and compare; across kinds a mass is set against a density, or one
#' summary against another, and nothing compares.
#' @return A named character vector (`ipd`, `agd`, each only where the fit
#'   has such terms), or `NULL` when the fit records no data.
#' @noRd
.observation_kinds <- function(object, n_ipd, n_agd) {
  data <- object$data
  if (is.null(data)) return(NULL)
  ipd <- c(binomial = "a binary outcome", normal = "a continuous outcome",
           poisson = "a count over an exposure",
           negbinomial = "a count over an exposure",
           survival = "an event time", ordered = "an ordered category")
  agd <- c(binomial = "events out of a sample size",
           normal = "a mean with its standard error",
           poisson = "events over an exposure",
           negbinomial = "events over an exposure",
           survival = "reconstructed event times",
           ordered = "counts of reported groups of ordered categories")
  ipd_family <- data$family %||% "binomial"
  agd_family <- .agd_row_likelihood(data)
  if (agd_family %in% .agd_likelihood_names) agd_family <- "binomial"
  out <- c(ipd = if (n_ipd > 0L) unname(ipd[ipd_family]) %||% ipd_family,
           agd = if (n_agd > 0L) unname(agd[agd_family]) %||% agd_family)
  out[!is.na(out)]
}


#' The data columns of the scoring units: study, treatment and row identity
#'
#' @return `NULL` when the fit's data rows do not match its terms, else a
#'   list with `table` (named columns of length `n_ipd + n_agd`) and
#'   `labels`.
#' @noRd
.scoring_data_columns <- function(object, sd, n_ipd, n_agd, survival) {
  data <- object$data
  ipd <- data$ipd$data
  agd <- data$agd$data
  if (is.null(data) || (n_ipd > 0L && NROW(ipd) != n_ipd)) return(NULL)
  n <- n_ipd + n_agd
  # The data row of each aggregate term.
  agd_row <- if (!n_agd) {
    integer(0)
  } else if (!survival) {
    if (NROW(agd) != n_agd) return(NULL)
    seq_len(n_agd)
  } else if (.is_network_data(data)) {
    arm <- .agd_lik_arms(object$layout)
    if (length(arm) != n_agd) return(NULL)
    match(arm, object$layout$arm_agd)
  } else {
    as.integer(sd$agd_arm)
  }
  if (anyNA(agd_row) || any(agd_row < 1L | agd_row > NROW(agd))) return(NULL)
  acc <- new.env(parent = emptyenv())
  acc$out <- list()
  acc$labels <- character()
  add <- function(name, ipd_values, agd_values, lab) {
    # Compared by label: two fits may number the levels of a factor apart.
    if (is.factor(ipd_values)) ipd_values <- as.character(ipd_values)
    if (is.factor(agd_values)) agd_values <- as.character(agd_values)
    col <- if (is.character(ipd_values) || is.character(agd_values)) {
      rep(NA_character_, n)
    } else {
      rep(NA_real_, n)
    }
    cast <- if (is.character(col)) as.character else as.numeric
    if (!is.null(ipd_values)) col[seq_len(n_ipd)] <- cast(ipd_values)
    if (!is.null(agd_values)) col[n_ipd + seq_len(n_agd)] <- cast(agd_values)
    acc$out[[name]] <- col
    acc$labels[[name]] <- lab
  }
  at <- function(df, col) if (is.null(df[[col]])) NULL else df[[col]]
  pick <- function(col) {
    v <- at(agd, col)
    if (is.null(v)) NULL else v[agd_row]
  }
  # Two vectors, joined by no separator, so no label can carry the other.
  where <- "the study and treatment of each row"
  add(".study", at(ipd, ".study"), pick(".study"), where)
  add(".trt", at(ipd, ".trt"), pick(".trt"), where)
  # Read from the covariates the data were declared with, whatever their
  # names: a patient's covariates; an aggregate row's summaries, which
  # set_agd() and set_agd_surv() store as `<covariate>_mean` and
  # `<covariate>_sd`; the strata's profile columns. No list of reserved
  # names is subtracted, since a name one constructor reserves may be a
  # covariate of data another constructor built.
  covariates <- as.character(data$covariates)
  summaries <- intersect(c(rbind(sprintf("%s_mean", covariates),
                                 sprintf("%s_sd", covariates))), names(agd))
  for (cv in intersect(covariates, names(ipd))) {
    if (!is.numeric(ipd[[cv]]) && !is.logical(ipd[[cv]])) next
    add(paste0("ipd:", cv), ipd[[cv]], NULL,
        sprintf("the patients' covariate `%s`", cv))
  }
  for (cv in summaries) {
    v <- agd[[cv]]
    if (!is.numeric(v) && !is.logical(v) && !is.character(v)) next
    add(paste0("agd:", cv), NULL, v[agd_row],
        sprintf("the aggregate rows' summary `%s`", cv))
  }
  # The condition of each row, by the covariate it is on and for every
  # covariate, so that a fit without subgroup rows says that its rows have
  # none, and a fit without the covariate does not.
  if (n_agd) {
    conditions <- .scoring_conditions(data, agd_row)
    for (cv in names(conditions)) {
      add(paste0("agd:.subgroup:", cv), NULL, conditions[[cv]],
          sprintf("the aggregate rows' subgroup condition on `%s`", cv))
    }
  }
  # The tables a subgroup or joint row reports; the margins of a joint row
  # are its outcome inputs `H` and `R`.
  reported <- c(".subgroup_table", ".subgroup_method", ".joint_table1",
                ".joint_table2", ".joint_level1", ".joint_rest1",
                ".joint_level2", ".joint_rest2")
  for (cv in intersect(reported, names(agd))) {
    v <- agd[[cv]]
    v <- if (is.numeric(v)) v[agd_row] else as.character(v[agd_row])
    add(paste0("agd:", cv), NULL, v, sprintf("the aggregate rows' `%s`", cv))
  }
  # The strata a row is given as: its complete profiles with their counts
  # (`.strata_text()`), over every stratifying covariate, as one value. The
  # profiles of each term are kept, so that two fits with other stratifying
  # covariates are compared on the profiles over the covariates both hold.
  strata <- data$agd$strata
  profiles <- NULL
  if (!survival && n_agd && is.data.frame(strata) && nrow(strata)) {
    covs <- sort(intersect(covariates, names(strata)))
    per_term <- lapply(agd_row, function(k) {
      s <- strata[strata$.row == k, c(covs, ".count"), drop = FALSE]
      if (nrow(s)) s
    })
    add(paste0("strata:", paste(covs, collapse = ",")), NULL,
        vapply(per_term, .strata_text, character(1), covs = covs),
        .strata_label(covs))
    profiles <- list(covs = covs, per_term = per_term)
  }
  acc$profiles <- profiles
  list(table = acc$out, labels = acc$labels, strata = acc$profiles)
}


#' The subgroup condition of each aggregate term, by covariate
#'
#' A condition on the levels of a categorical group stands in the columns of
#' the group's indicators (of every covariate when the group is not found).
#' @param data The fit's data.
#' @param agd_row The data row of each term.
#' @return A named list with one character vector per covariate, `NA` for a
#'   term without a condition on it.
#' @noRd
.scoring_conditions <- function(data, agd_row) {
  covariates <- as.character(data$covariates)
  text <- as.character(data$agd$data[[".subgroup"]] %||%
                         rep(NA_character_, NROW(data$agd$data)))[agd_row]
  groups <- .data_groups(data)
  on <- lapply(text, function(x) {
    if (is.na(x)) return(character(0))
    cov <- .subgroup_interval(x)$cov
    if (cov %in% covariates) cov else groups[[cov]]$indicators %||% covariates
  })
  out <- lapply(covariates, function(cv) {
    ifelse(vapply(on, function(o) cv %in% o, logical(1)), text, NA_character_)
  })
  stats::setNames(out, covariates)
}


#' The two tables of each joint row in one order
#'
#' A joint record lists two tables of two rows in the order of the fit's
#' covariates, which two fits of one arm may give differently. They are put
#' in the order of their conditions' text, with their margins. Where a table
#' has more rows, the record's own order does not read the covariates.
#' @param tab The columns of the scoring table, a named list.
#' @noRd
.scoring_joint_order <- function(tab) {
  one <- tab[["agd:.joint_level1"]]
  two <- tab[["agd:.joint_level2"]]
  if (is.null(one)) return(tab)
  # A table of more rows holds its levels as one deparsed `c(...)`.
  swap <- which(!is.na(one) & !is.na(two) & !startsWith(two, "c("))
  swap <- swap[vapply(swap, function(i) {
    order(c(one[[i]], two[[i]]), method = "radix")[[1L]] == 2L
  }, logical(1))]
  for (f in list(c("H[,2]", "H[,3]"), c("R[,2]", "R[,3]"),
                 paste0("agd:.joint_table", 1:2),
                 paste0("agd:.joint_level", 1:2),
                 paste0("agd:.joint_rest", 1:2))) {
    tab[f] <- list(replace(tab[[f[[1L]]]], swap, tab[[f[[2L]]]][swap]),
                   replace(tab[[f[[2L]]]], swap, tab[[f[[1L]]]][swap]))
  }
  tab
}


#' Match the scoring units of two fits
#'
#' Compares `a` and `b` (`.scoring_units()` results) on the columns both
#' hold, leaving out a family field only one reads. In row order, equal
#' columns mean the same units. Otherwise, when both fits read their data
#' rows and the rows of `b` are those of `a` in another order, the order is
#' recovered: rows equal in every shared column are tied, and a tie is
#' resolved only when its rows are also equal in every column of one of the
#' two fits, whose terms for them are then the same function of the
#' parameters, so any pairing gives the same comparison.
#' @param ties Whether tied rows must be paired: `FALSE` for DIC, which sums
#'   the terms and pairs none.
#' @return A list: `perm` (the row of `b` paired with each row of `a`, or
#'   `NULL` when the rows are in the same order), and when they cannot be
#'   paired `why` (a sentence) and `fields` (the labels of the columns that
#'   differ in row order).
#' @noRd
.match_scoring_units <- function(a, b, ties = TRUE) {
  one_reads <- setdiff(union(a$family_fields, b$family_fields),
                       intersect(names(a$table), names(b$table)))
  common <- setdiff(intersect(names(a$table), names(b$table)), one_reads)
  ta <- a$table[common]
  tb <- b$table[common]
  # Fits stratified on other covariates: their strata over the covariates
  # both stratify on, each row's profiles projected onto them.
  .assert_scoring_unit_order(a)
  .assert_scoring_unit_order(b)
  shared <- intersect(a$strata$covs, b$strata$covs)
  if (length(shared) && !identical(a$strata$covs, b$strata$covs)) {
    project <- function(u) {
      text <- rep(NA_character_, nrow(u$table))
      text[u$table$.side == "agd"] <- vapply(u$strata$per_term,
                                             .strata_text, character(1),
                                             covs = shared)
      text
    }
    ta[["strata:shared"]] <- project(a)
    tb[["strata:shared"]] <- project(b)
    common <- c(common, "strata:shared")
    a$labels[["strata:shared"]] <- .strata_label(shared)
  }
  wa <- names(a$whole)
  wb <- names(b$whole)
  whole <- setdiff(union(wa, wb), .family_labels(one_reads))
  bad_whole <- whole[!vapply(whole, function(f) {
    identical(a$whole[[f]], b$whole[[f]])
  }, logical(1))]
  # Every outcome input either likelihood reads must be held by both, but
  # for a field only some likelihoods of one observation read.
  required <- setdiff(union(a$outcome, b$outcome), one_reads)
  absent <- setdiff(required, intersect(names(a$table), names(b$table)))
  if (length(absent)) {
    lab <- c(a$labels, b$labels)
    return(list(why = "differ",
                fields = unique(unname(lab[absent]))))
  }
  same_length <- nrow(ta) == nrow(tb)
  differ <- if (same_length) {
    common[!vapply(common, function(f) identical(ta[[f]], tb[[f]]),
                   logical(1))]
  } else {
    common
  }
  fields <- unique(c(unname(a$labels[differ]), bad_whole))
  if (!same_length) {
    fields <- unique(c(unname(a$labels[".side"]), bad_whole))
  }
  if (length(bad_whole) || !same_length) {
    return(list(why = "differ", fields = fields))
  }
  if (!length(differ)) return(list(perm = NULL))
  if (!a$rows || !b$rows) return(list(why = "differ", fields = fields))
  oa <- do.call(order, unname(as.list(ta)))
  ob <- do.call(order, unname(as.list(tb)))
  sa <- ta[oa, , drop = FALSE]
  sb <- tb[ob, , drop = FALSE]
  rownames(sa) <- rownames(sb) <- NULL
  if (!identical(sa, sb)) return(list(why = "differ", fields = fields))
  perm <- integer(nrow(ta))
  perm[oa] <- ob
  if (!ties) return(list(perm = perm))
  # Runs of rows of `a` equal in every shared column.
  n <- nrow(sa)
  same_next <- if (n > 1L) {
    Reduce(`&`, lapply(sa, function(v) {
      x <- v[-n]
      y <- v[-1L]
      (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
    }))
  } else {
    logical(0)
  }
  run <- cumsum(c(TRUE, !same_next))
  for (r in unique(run[duplicated(run)])) {
    ia <- oa[run == r]
    ib <- perm[ia]
    if (.rows_alike(a$table, ia) || .rows_alike(b$table, ib)) next
    return(list(why = "ties", fields = character(0), n_tied = length(ia)))
  }
  list(perm = perm)
}


#' Labels of stan fields, as `.scoring_units()` names them
#' @noRd
.family_labels <- function(fields) sprintf("`stan_data$%s`", fields)


#' Whether rows of a scoring table agree in every column
#' @noRd
.rows_alike <- function(table, rows) {
  sub <- table[rows, , drop = FALSE]
  all(vapply(sub, function(v) {
    length(unique(v)) == 1L
  }, logical(1)))
}


#' Map the units of two fits through a pairing of their terms
#'
#' Each unit of `a` (a vector of its columns in `groups_a`) must become,
#' through `perm`, exactly one unit of `b`.
#' @return The unit of `b` paired with each unit of `a`, or `NULL` when the
#'   units hold different terms.
#' @noRd
.match_scoring_groups <- function(groups_a, groups_b, perm) {
  if (length(groups_a) != length(groups_b)) return(NULL)
  n <- length(perm)
  unit_b <- integer(n)
  for (h in seq_along(groups_b)) unit_b[groups_b[[h]]] <- h
  if (any(unit_b == 0L)) return(NULL)
  out <- vapply(groups_a, function(g) {
    h <- unique(unit_b[perm[g]])
    if (length(h) != 1L || length(groups_b[[h]]) != length(g)) {
      return(NA_integer_)
    }
    h
  }, integer(1))
  if (anyNA(out) || anyDuplicated(out)) return(NULL)
  out
}


#' Put the units of a LOO or WAIC object in another order
#'
#' Reorders what is indexed by unit: the rows of `pointwise`, which
#' `loo::loo_compare()` pairs, the unit vectors of `diagnostics`, and the
#' unit numbers of the moment matching records (`moment_match`,
#' `moment_match_blocks` and `refit`), so that each status, indicator and
#' refit stays with its unit; for a fit pooled over the nodes of an
#' estimated correlation, also the rows of its attribute `pareto_k_nodes` and
#' the units of each node's LOO in `node_loo`.
#' @param ic A `psis_loo` or `waic` object.
#' @param perm The unit of `ic` to place at each position.
#' @noRd
.reorder_scoring_units <- function(ic, perm) {
  n <- nrow(ic$pointwise)
  ic$pointwise <- ic$pointwise[perm, , drop = FALSE]
  if (is.list(ic$diagnostics)) {
    for (nm in names(ic$diagnostics)) {
      v <- ic$diagnostics[[nm]]
      if (is.null(dim(v)) && length(v) == n) ic$diagnostics[[nm]] <- v[perm]
    }
  }
  # Every record of moment matching names its units by number: the matched
  # units, their indicators by parameter block and their refits.
  for (nm in c("moment_match", "moment_match_blocks", "refit")) {
    if (is.data.frame(ic[[nm]]) && "unit" %in% names(ic[[nm]])) {
      ic[[nm]]$unit <- match(ic[[nm]]$unit, perm)
    }
  }
  # A pooled joint fit's LOO keeps each node's Pareto k per unit, and each
  # node's own LOO object.
  k_nodes <- attr(ic, "pareto_k_nodes")
  if (is.matrix(k_nodes) && nrow(k_nodes) == n) {
    attr(ic, "pareto_k_nodes") <- k_nodes[perm, , drop = FALSE]
  }
  nodes <- attr(ic, "node_loo")
  if (is.list(nodes)) {
    attr(ic, "node_loo") <- lapply(nodes, .reorder_scoring_units, perm = perm)
  }
  if (!is.null(ic$psis_object)) ic$psis_object <- NULL
  ic
}


#' One aggregate row's strata as text, over some of its covariates
#'
#' The row's profiles projected onto `covs`, profiles that agree there
#' merged with their counts summed, ordered lexicographically as whole
#' profiles and printed with every digit: equal strata give equal text, and
#' strata with the same margins but other joint profiles do not.
#' @param s The row's strata (columns `covs` and `.count`), or `NULL`.
#' @param covs The covariates to read.
#' @return One string, or `NA` for a row without strata.
#' @noRd
.strata_text <- function(s, covs) {
  if (is.null(s) || !nrow(s)) return(NA_character_)
  v <- lapply(s[covs], as.numeric)
  key <- do.call(paste, c(lapply(v, sprintf, fmt = "%.17g"), sep = ","))
  count <- tapply(as.numeric(s$.count), key, sum)
  first <- match(names(count), key)
  o <- do.call(order, unname(lapply(v, `[`, first)))
  paste(names(count)[o], sprintf("%.17g", count[o]), sep = ":",
        collapse = ";")
}


#' The label of a strata column in messages
#' @noRd
.strata_label <- function(covs) {
  sprintf("the strata of the aggregate rows over %s",
          paste0("`", covs, "`", collapse = ", "))
}


#' Put the terms of a scoring unit object in another order
#'
#' Every component indexed by term moves together: the rows of `table`,
#' and the strata profiles of the aggregate terms (`strata$per_term`, one
#' per aggregate row of `table`, in its order). The other components
#' (`labels`, `family_fields`, `whole`, `outcome`, `kinds`, `rows`,
#' `strata$covs`) describe the fit, not its terms.
#' @param u A `.scoring_units()` result.
#' @param perm The term of `u` to place at each position, or `NULL`.
#' @noRd
.permute_scoring_unit <- function(u, perm) {
  if (!is.null(perm)) {
    agd <- which(u$table$.side == "agd")
    u$table <- u$table[perm, , drop = FALSE]
    if (!is.null(u$strata)) {
      # Aggregate terms go to aggregate positions, as `.side` is matched.
      u$strata$per_term <- u$strata$per_term[match(perm[perm %in% agd], agd)]
    }
  }
  rownames(u$table) <- NULL
  .assert_scoring_unit_order(u)
  u
}


#' Stop unless every per-term component follows the table's row order
#'
#' The strata profiles, read over all of the fit's stratifying covariates,
#' must give the table's strata column at its aggregate rows.
#' @noRd
.assert_scoring_unit_order <- function(u) {
  if (is.null(u$strata)) return(invisible(TRUE))
  covs <- u$strata$covs
  agd <- u$table$.side == "agd"
  held <- u$table[[paste0("strata:", paste(covs, collapse = ","))]][agd]
  from_terms <- vapply(u$strata$per_term, .strata_text, character(1),
                       covs = covs)
  if (!identical(unname(from_terms), unname(held))) {
    stop("Internal error: the strata profiles of the scoring units are not ",
         "in the order of their terms.", call. = FALSE)
  }
  invisible(TRUE)
}
