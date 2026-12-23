# One-way subgroup tables of aggregate rows -----------------------------------
#
# An arm (one treatment in one study) may report its outcome overall and by
# one or more one-way subgroup tables: the rows of a table split the arm's
# patients by one covariate. set_agd() keeps the rows of one table per arm,
# the table the analyst names, as the arm's aggregate rows; the other tables
# and the overall row are kept in `agd$subgroups` and stay out of the
# likelihood. A row of the fitted table is integrated over the arm's
# covariate distribution given its condition (`.subgroup_row_uniforms()`).

#' Parse one subgroup condition into an interval of one covariate
#'
#' Accepted: a level `x == v` of a binary or ordered covariate; a cut
#' `x < c`, `x <= c`, `x > c` or `x >= c`, the covariate on either side; and
#' a band, a lower and an upper cut of one covariate joined by `&`. A level
#' is the closed interval `[v, v]`. A condition on the levels of a
#' categorical group (`set_agd(subgroup_categorical = )`), `g == "a"` or
#' `g %in% c("a", "b")`, is read by `.categorical_level_parse()`.
#' @param text One condition.
#' @return A list: `cov`, `lo`, `hi`, `lo_closed`, `hi_closed` and
#'   `equality`; for a condition on the levels of a group, `categorical`
#'   (`TRUE`) and `levels` (the level names) too; or a character string
#'   saying why `text` is refused.
#' @noRd
.subgroup_interval <- function(text) {
  expr <- tryCatch(str2lang(text), error = function(e) NULL)
  if (is.null(expr)) return("it cannot be parsed")
  lv <- .categorical_level_parse(expr)
  if (!is.null(lv)) return(lv)
  bare <- function(e) {
    while (is.call(e) && identical(e[[1L]], as.name("("))) e <- e[[2L]]
    e
  }
  number <- function(e) {
    e <- bare(e)
    if (is.numeric(e) && length(e) == 1L && is.finite(e)) return(as.numeric(e))
    if (is.call(e) && identical(e[[1L]], as.name("-")) && length(e) == 2L) {
      v <- bare(e[[2L]])
      if (is.numeric(v) && length(v) == 1L && is.finite(v)) {
        return(-as.numeric(v))
      }
    }
    NULL
  }
  ops <- c("==", "<", "<=", ">", ">=")
  flip <- c("==" = "==", "<" = ">", "<=" = ">=", ">" = "<", ">=" = "<=")
  one <- function(e) {
    e <- bare(e)
    op <- if (is.call(e)) as.character(e[[1L]]) else ""
    if (!op %in% ops || length(e) != 3L) {
      return(paste0("it is not a comparison of a covariate with a number ",
                    "(==, <, <=, > or >=), nor a band of two cuts joined ",
                    "by &"))
    }
    lhs <- bare(e[[2L]])
    rhs <- bare(e[[3L]])
    if (is.character(lhs) || is.character(rhs)) {
      return(paste0("it compares with a text value: tables of a nominal ",
                    "variable are not supported"))
    }
    if (is.symbol(rhs) && !is.null(number(lhs))) {
      tmp <- lhs
      lhs <- rhs
      rhs <- tmp
      op <- flip[[op]]
    }
    v <- number(rhs)
    if (!is.symbol(lhs) || is.null(v)) {
      return("it does not compare one covariate with one number")
    }
    list(cov = as.character(lhs), op = op, v = v)
  }
  e <- bare(expr)
  parts <- if (is.call(e) && identical(e[[1L]], as.name("&"))) {
    list(e[[2L]], e[[3L]])
  } else {
    list(e)
  }
  nested <- vapply(parts, function(p) {
    p <- bare(p)
    is.call(p) && as.character(p[[1L]]) %in% c("&", "|", "&&", "||")
  }, logical(1))
  if (any(nested)) return("a band joins exactly two cuts")
  cmp <- lapply(parts, one)
  bad <- vapply(cmp, is.character, logical(1))
  if (any(bad)) return(cmp[[which(bad)[1L]]])
  out <- list(cov = cmp[[1L]]$cov, lo = -Inf, hi = Inf, lo_closed = FALSE,
              hi_closed = FALSE, equality = FALSE)
  if (length(cmp) == 1L && cmp[[1L]]$op == "==") {
    v <- cmp[[1L]]$v
    out[c("lo", "hi", "lo_closed", "hi_closed", "equality")] <-
      list(v, v, TRUE, TRUE, TRUE)
    return(out)
  }
  if (any(vapply(cmp, function(p) p$op == "==", logical(1)))) {
    return("an equality cannot be part of a band")
  }
  if (length(cmp) == 2L && cmp[[1L]]$cov != cmp[[2L]]$cov) {
    return("a band cuts one covariate")
  }
  lower <- vapply(cmp, function(p) p$op %in% c(">", ">="), logical(1))
  if (length(cmp) == 2L && sum(lower) != 1L) {
    return("a band is one lower cut (> or >=) and one upper cut (< or <=)")
  }
  for (p in cmp) {
    if (p$op %in% c(">", ">=")) {
      out$lo <- p$v
      out$lo_closed <- p$op == ">="
    } else {
      out$hi <- p$v
      out$hi_closed <- p$op == "<="
    }
  }
  if (out$lo >= out$hi) return("the band is empty")
  out
}

#' Check that the intervals of a table partition the real line
#'
#' For a covariate that may be ordered (`levels`), whose levels are known
#' only from its margin in add_integration(), a gap between two whole
#' numbers that holds no whole number (`x <= 2` and `x >= 3`) is left to
#' `.check_subgroup_tables()`, and so are the ends of a table of levels.
#' Overlaps are refused here in every case.
#' @param iv A list of intervals from `.subgroup_interval()`.
#' @param levels Whether the covariate may be ordered.
#' @return `NULL`, or a character string naming the gap or the overlap.
#' @noRd
.subgroup_partition_gap <- function(iv, text, levels = FALSE) {
  o <- .subgroup_order(iv)
  iv <- iv[o]
  text <- text[o]
  k <- length(iv)
  for (i in seq_len(k - 1L)) {
    a <- iv[[i]]
    b <- iv[[i + 1L]]
    pair <- sprintf("`%s` and `%s`", text[[i]], text[[i + 1L]])
    if (a$hi > b$lo || (a$hi == b$lo && a$hi_closed && b$lo_closed)) {
      return(sprintf("rows %s overlap", pair))
    }
    if (a$hi < b$lo || (a$hi == b$lo && !a$hi_closed && !b$lo_closed)) {
      if (levels && .subgroup_gap_holds_no_level(a, b)) next
      return(sprintf("rows %s leave a gap", pair))
    }
  }
  if (levels && any(vapply(iv, `[[`, logical(1), "equality"))) return(NULL)
  if (is.finite(iv[[1L]]$lo)) {
    return(sprintf("no row holds values below %s", .fmt_cut(iv[[1L]]$lo)))
  }
  if (is.finite(iv[[k]]$hi)) {
    return(sprintf("no row holds values above %s", .fmt_cut(iv[[k]]$hi)))
  }
  NULL
}

#' The order of a table's rows on the real line
#'
#' By lower end, a closed end before an open one at the same value, so
#' `k == 0` comes before `k > 0` whatever order the rows are given in.
#' @param iv The rows' intervals (`.subgroup_interval()`).
#' @noRd
.subgroup_order <- function(iv) {
  lo <- vapply(iv, `[[`, numeric(1), "lo")
  lo_closed <- vapply(iv, `[[`, logical(1), "lo_closed")
  order(lo, !lo_closed)
}

#' Whether the gap between two intervals holds no whole number
#' @noRd
.subgroup_gap_holds_no_level <- function(a, b) {
  whole <- function(x) x == round(x)
  if (!whole(a$hi) || !whole(b$lo)) return(FALSE)
  first <- if (a$hi_closed) a$hi + 1 else a$hi
  last <- if (b$lo_closed) b$lo - 1 else b$lo
  first > last
}

#' A cut point as text
#' @noRd
.fmt_cut <- function(x) format(x, digits = 15L)

#' Arm labels "study (treatment)" of rows
#' @noRd
.subgroup_arm_label <- function(study, trt) sprintf("%s (%s)", study, trt)

#' Declare the subgroup tables of aggregate data
#'
#' Called by set_agd() with the data as given, after the outcome checks and
#' before the covariate checks. Validates the declaration, fills each table
#' arm's covariate summaries into every row of the arm, and decides which
#' rows the likelihood fits.
#' @param method `"primary"` or `"joint"` (`subgroup_method` of set_agd()).
#' @param counts,categories For ordered rows, the category counts
#'   (`.ordered_agd_counts()`) and the category labels; the row totals are
#'   then the sizes.
#' @return A list: `data` (the data, summaries filled), `keep` (rows kept as
#'   aggregate rows), `condition` (each row's condition, `NA` for rows
#'   without one), `rows` (one row per row of a table arm: `.study`,
#'   `.trt`, `.subgroup_table`, `.subgroup`, `.fitted`, `.input_row`,
#'   `.subgroup_tolerance`, `.subgroup_method`, `.role`) and `cohorts` (the
#'   cohort records of joint arms, `.joint_cohort_record()`, or `NULL`).
#' @noRd
.subgroup_declare <- function(data, subgroup, subgroup_table,
                              subgroup_primary, subgroup_tolerance, family,
                              treatment, study, outcome_n, outcome_r,
                              outcome_mean, outcome_se, outcome_E, cov_means,
                              cov_sds, cov_names, cov_types,
                              follow_up = NULL, method = "primary",
                              categorical = NULL, counts = NULL,
                              categories = NULL) {
  joint <- identical(method, "joint")
  categorical <- .check_subgroup_categorical(categorical, cov_names)
  if (joint) .check_joint_family(family, follow_up)
  one_column <- function(x, name) {
    if (!is.null(x) && (!is.character(x) || length(x) != 1L || is.na(x))) {
      stop(sprintf("`%s` must be one column name.", name), call. = FALSE)
    }
  }
  one_column(subgroup, "subgroup")
  one_column(subgroup_table, "subgroup_table")
  if (!is.null(subgroup_primary) &&
        (!is.character(subgroup_primary) || anyNA(subgroup_primary) ||
           !length(subgroup_primary))) {
    stop("`subgroup_primary` must name tables: a character vector.",
         call. = FALSE)
  }
  tol <- subgroup_tolerance
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("`subgroup_tolerance` must be one non-negative number of patients ",
         "and events.", call. = FALSE)
  }
  text_of <- function(col) {
    v <- data[[col]]
    if (!is.character(v) && !is.factor(v) && !all(is.na(v))) {
      stop(sprintf("Column `%s` must hold text.", col), call. = FALSE)
    }
    v <- trimws(as.character(v))
    v[!is.na(v) & !nzchar(v)] <- NA_character_
    v
  }
  cond <- text_of(subgroup)
  if (all(is.na(cond))) {
    stop(sprintf(paste0("Column `%s` gives no condition, so it declares no ",
                        "subgroup table."), subgroup), call. = FALSE)
  }
  tab <- if (is.null(subgroup_table)) {
    rep(NA_character_, nrow(data))
  } else {
    text_of(subgroup_table)
  }
  named <- which(is.na(cond) & !is.na(tab))
  if (length(named)) {
    stop(sprintf(paste0("Row %s names a table in `%s` but gives no ",
                        "condition in `%s`."),
                 named[[1L]], subgroup_table, subgroup), call. = FALSE)
  }
  study_lab <- if (is.null(study)) {
    rep("AgD_Study", nrow(data))
  } else {
    as.character(data[[study]])
  }
  trt_lab <- as.character(data[[treatment]])
  arm <- paste(study_lab, trt_lab, sep = "\r")
  types <- stats::setNames(cov_types, cov_names)

  # Each condition: one covariate of the model, its kind matching the
  # covariate's type.
  iv <- vector("list", nrow(data))
  for (k in which(!is.na(cond))) {
    v <- .subgroup_interval(cond[[k]])
    where <- sprintf("The condition `%s` of row %d", cond[[k]], k)
    # The levels of a categorical group declared in add_integration().
    if (is.list(v) && isTRUE(v$categorical)) {
      if (!v$cov %in% categorical) {
        stop(sprintf(paste0(
          "%s names levels of `%s` by text: tables of a nominal variable ",
          "are not supported, unless it is a categorical group whose ",
          "indicators add_integration() declares with categorical() and ",
          "which `subgroup_categorical` lists."
        ), where, v$cov), call. = FALSE)
      }
      iv[[k]] <- v
      if (is.na(tab[[k]])) tab[[k]] <- v$cov
      next
    }
    if (is.list(v) && v$cov %in% categorical) {
      stop(sprintf(paste0(
        "%s cuts `%s`, a categorical group: its rows name its levels, such ",
        "as `%s == \"a\"` or `%s %%in%% c(\"a\", \"b\")`."
      ), where, v$cov, v$cov, v$cov), call. = FALSE)
    }
    if (is.character(v)) {
      stop(sprintf("%s is refused: %s.", where, v), call. = FALSE)
    }
    if (!v$cov %in% cov_names) {
      stop(sprintf(paste0("%s names `%s`, which is not a covariate of the ",
                          "model (%s). A table splits the patients by one ",
                          "covariate the model adjusts for; a variable ",
                          "outside the model or a nominal variable is not ",
                          "supported. For a categorical variable entered as ",
                          "indicators, a table by its levels names the group ",
                          "declared with categorical() in add_integration() ",
                          "in `subgroup_categorical` and its levels in the ",
                          "conditions, such as `stage == \"stage2\"`."),
                   where, v$cov, paste(cov_names, collapse = ", ")),
           call. = FALSE)
    }
    if (types[[v$cov]] == "binary") {
      if (!v$equality) {
        stop(sprintf(paste0("%s cuts the binary covariate `%s`: its rows ",
                            "are `%s == 0` and `%s == 1`."),
                     where, v$cov, v$cov, v$cov), call. = FALSE)
      }
      if (!v$lo %in% c(0, 1)) {
        stop(sprintf(paste0("%s is refused: an equality names a level of a ",
                            "binary covariate, 0 or 1."), where),
             call. = FALSE)
      }
      # The two levels as half lines, so that the real line check of a
      # table's partition finds a missing level.
      v[c("lo", "hi", "lo_closed", "hi_closed")] <- if (v$lo == 0) {
        list(-Inf, 0, FALSE, TRUE)
      } else {
        list(0, Inf, FALSE, FALSE)
      }
    }
    iv[[k]] <- v
    if (is.na(tab[[k]])) tab[[k]] <- v$cov
  }

  if (!is.null(subgroup_primary)) {
    unknown <- setdiff(subgroup_primary, tab[!is.na(cond)])
    if (length(unknown)) {
      stop(sprintf("`subgroup_primary` names %s, which no arm declares.",
                   paste0("`", unknown, "`", collapse = ", ")),
           call. = FALSE)
    }
  }
  ordered <- identical(family, "ordered")
  n <- if (ordered) {
    rowSums(counts, na.rm = TRUE)
  } else if (!is.null(outcome_n)) {
    as.numeric(data[[outcome_n]])
  }
  r <- if (!ordered && !is.null(outcome_r)) as.numeric(data[[outcome_r]])
  E <- if (!is.null(outcome_E)) as.numeric(data[[outcome_E]])
  ybar <- if (!is.null(outcome_mean)) as.numeric(data[[outcome_mean]])
  se <- if (!is.null(outcome_se)) as.numeric(data[[outcome_se]])
  fitted <- rep(NA_character_, nrow(data))
  table_arms <- unique(arm[!is.na(cond)])
  cohorts <- list()
  for (a in table_arms) {
    rows <- which(arm == a)
    label <- .subgroup_arm_label(study_lab[rows[[1L]]], trt_lab[rows[[1L]]])
    if (is.null(n) || anyNA(n[rows])) {
      stop(sprintf(paste0("Arm %s declares subgroup tables, which need ",
                          "`outcome_n` on every row: the rows of a table ",
                          "share the arm's patients by their sizes."),
                   label), call. = FALSE)
    }
    fu <- if (!is.null(follow_up)) unique(data[[follow_up]][rows])
    if (length(fu) > 1L) {
      stop(sprintf(paste0("Arm %s declares subgroup tables, and its rows ",
                          "give the follow-up times %s: the rows of a table ",
                          "follow the arm's patients for one time."),
                   label, paste(fu, collapse = ", ")), call. = FALSE)
    }
    overall <- rows[is.na(cond[rows])]
    if (length(overall) > 1L) {
      stop(sprintf(paste0("Arm %s has subgroup tables and %d rows without ",
                          "a condition (rows %s); an arm with tables has at ",
                          "most one overall row."),
                   label, length(overall), paste(overall, collapse = ", ")),
           call. = FALSE)
    }
    in_table <- rows[!is.na(cond[rows])]
    tables <- unique(tab[in_table])
    for (t in tables) {
      tr <- in_table[tab[in_table] == t]
      covs_t <- unique(vapply(iv[tr], `[[`, character(1), "cov"))
      if (length(covs_t) > 1L) {
        stop(sprintf(paste0("Table `%s` of arm %s splits by %s: a table ",
                            "splits by one covariate. Name the tables in ",
                            "`subgroup_table`, one per covariate, or give ",
                            "one-way tables only; tables of several ",
                            "variables, and of a nominal variable given as ",
                            "indicator columns, are not supported."),
                     t, label, paste0("`", covs_t, "`", collapse = " and ")),
             call. = FALSE)
      }
      gap <- if (isTRUE(iv[[tr[[1L]]]]$categorical)) {
        .categorical_level_overlap(iv[tr], cond[tr])
      } else {
        .subgroup_partition_gap(iv[tr], cond[tr],
                                levels = types[[covs_t]] != "binary")
      }
      if (!is.null(gap)) {
        hint <- if (is.null(subgroup_table) && length(tr) > 2L) {
          paste0(" Two tables of one covariate need `subgroup_table` to ",
                 "tell them apart.")
        } else {
          ""
        }
        stop(sprintf(paste0("Table `%s` of arm %s does not partition the ",
                            "arm's patients: %s. A table must be complete, ",
                            "every patient in exactly one of its rows; ",
                            "incomplete tables are not supported.%s"),
                     t, label, gap, hint), call. = FALSE)
      }
    }
    if (joint) .check_joint_tables(tables, in_table, tab, iv, cond, label)
    if (!joint) {
      fitted[rows] <- .subgroup_fitted_table(tables, subgroup_primary, label)
    }
    v <- list(n = n, r = r, E = E, ybar = ybar, se = se,
              groups = if (ordered) {
                .ordered_common_groups(counts, rows, categories)
              })
    .check_subgroup_totals(v, rows, overall, in_table, tab, iv, tol, family,
                           label)
    .check_categorical_table_pairs(v, in_table, tab, iv, tol, family, label,
                                   if (!joint) fitted[rows[[1L]]])
    if (joint) {
      .check_joint_totals(n, r, overall, in_table, tab, tol, label)
      cohorts[[a]] <- .joint_cohort_record(rows, overall, in_table, tab, iv,
                                           cond, n, r, cov_names)
    }
  }
  data <- .subgroup_fill_summaries(data, arm, table_arms, cond,
                                   c(cov_means, cov_sds[!is.na(cov_sds)]),
                                   study_lab, trt_lab)
  in_arms <- arm %in% table_arms
  keep <- !in_arms | (!is.na(cond) & tab == fitted)
  keep[is.na(keep)] <- FALSE
  idx <- which(in_arms)
  role <- if (joint) {
    ifelse(is.na(cond[idx]), "redundant_overall", "joint_margin")
  } else {
    ifelse(keep[idx], "ordinary_row", "reported_only")
  }
  rows <- data.frame(
    .study = study_lab[idx], .trt = trt_lab[idx],
    .subgroup_table = ifelse(is.na(cond[idx]), NA_character_, tab[idx]),
    .subgroup = cond[idx], .fitted = keep[idx], .input_row = idx,
    .subgroup_tolerance = tol, .subgroup_method = method, .role = role,
    stringsAsFactors = FALSE
  )
  # A joint arm keeps one row in the aggregate data, its cohort record,
  # carried by its first row as given.
  cohorts <- if (length(cohorts)) do.call(rbind, unname(cohorts))
  if (!is.null(cohorts)) keep[cohorts$carrier] <- TRUE
  list(data = data, keep = keep, condition = cond, rows = rows,
       cohorts = cohorts)
}

#' The table an arm fits: its only table, or the one `subgroup_primary` names
#' @noRd
.subgroup_fitted_table <- function(tables, primary, label) {
  if (length(tables) == 1L) return(tables)
  hit <- intersect(tables, primary)
  if (length(hit) == 1L) return(hit)
  listed <- paste0("`", tables, "`", collapse = ", ")
  if (!length(hit)) {
    stop(sprintf(paste0("Arm %s reports the tables %s. The likelihood fits ",
                        "one table per arm, which the analyst names before ",
                        "seeing the outcomes: name it in `subgroup_primary`. ",
                        "The other tables are kept and reported, not ",
                        "fitted."), label, listed), call. = FALSE)
  }
  stop(sprintf(paste0("`subgroup_primary` names %s of arm %s. The ",
                      "likelihood fits one table per arm: the rows of a ",
                      "second table count the same patients again, and a ",
                      "second table in the likelihood is not supported."),
               paste0("`", hit, "`", collapse = " and "), label),
       call. = FALSE)
}

#' Check that the tables and the overall row of an arm agree
#'
#' The declaration says the tables split one cohort and one outcome; the
#' totals are checked against it. Patients and events agree across tables
#' and the overall row within `tol`: over every reporting unit of the arm,
#' the largest total less the smallest is at most `tol`, the patients and
#' the events each on their own. Tables of one covariate must nest:
#' the patients, events and (for binary rows) non-events below each cut
#' cannot fall as the cut rises. Ordered rows are compared by the patients of
#' each group of categories every row of the arm reports
#' (`.ordered_common_groups()`). Exposures agree within their rounding, and
#' for normal rows the sum of the outcomes and of their squares, which every
#' partition of the cohort shares, agree within the rounding of the reported
#' means and standard errors. The last two are checked between every two
#' units with the same patients, since the outcomes of patients one table
#' lost are unknown. A table that lost patients of the overall row can still
#' not have more person-time than it. Two tables that lost different patients
#' say nothing of each other.
#' @param v The outcome columns as numbers: `n`, `r`, `E`, `ybar`, `se`, and
#'   `groups` for ordered rows.
#' @noRd
.check_subgroup_totals <- function(v, rows, overall, in_table, tab, iv, tol,
                                   family, label) {
  units <- c(if (length(overall)) list(list(name = "the overall row",
                                            rows = overall)),
             lapply(unique(tab[in_table]), function(t) {
               list(name = sprintf("table `%s`", t),
                    rows = in_table[tab[in_table] == t])
             }))
  counted <- .subgroup_counts(v, family)
  for (what in names(counted)) {
    tot <- vapply(units, function(u) sum(counted[[what]][u$rows]), numeric(1))
    lo <- which.min(tot)
    hi <- which.max(tot)
    if (tot[[hi]] - tot[[lo]] > tol) {
      # The two units that differ most, the later one named first.
      pair <- sort(c(lo, hi), decreasing = TRUE)
      stop(sprintf(paste0("In arm %s, %s counts %s %s and %s counts %s. ",
                          "The rows of a table split the arm's patients, ",
                          "so every table and the overall row count the ",
                          "same patients and %s (`subgroup_tolerance` ",
                          "= %s)."),
                   label, units[[pair[[1L]]]]$name, .fmt_cut(tot[[pair[[1L]]]]),
                   what, units[[pair[[2L]]]]$name,
                   .fmt_cut(tot[[pair[[2L]]]]),
                   if (family == "ordered") "categories" else "events",
                   .fmt_cut(tol)), call. = FALSE)
    }
  }
  for (j in seq_along(units)[-1L]) {
    for (i in seq_len(j - 1L)) {
      ref <- units[[i]]
      u <- units[[j]]
      same_n <- sum(v$n[ref$rows]) == sum(v$n[u$rows])
      if (same_n && !is.null(v$E)) {
        allow <- sum(.rounding_allowance(v$E[c(ref$rows, u$rows)])) + 1e-9
        if (abs(sum(v$E[ref$rows]) - sum(v$E[u$rows])) > allow) {
          stop(sprintf(paste0("In arm %s, %s has a total exposure of %s and ",
                              "%s of %s; the rows of a table split the ",
                              "arm's person-time."),
                       label, u$name, .fmt_cut(sum(v$E[u$rows])), ref$name,
                       .fmt_cut(sum(v$E[ref$rows]))), call. = FALSE)
        }
      }
      fewer <- i == 1L && length(overall) &&
        sum(v$n[u$rows]) < sum(v$n[ref$rows])
      if (fewer && !is.null(v$E)) {
        allow <- sum(.rounding_allowance(v$E[c(ref$rows, u$rows)])) + 1e-9
        if (sum(v$E[u$rows]) - sum(v$E[ref$rows]) > allow) {
          stop(sprintf(paste0("In arm %s, %s has a total exposure of %s for ",
                              "%s of the %s patients of the overall row, ",
                              "whose exposure is %s; a part of the patients ",
                              "cannot have more person-time than all."),
                       label, u$name, .fmt_cut(sum(v$E[u$rows])),
                       .fmt_cut(sum(v$n[u$rows])),
                       .fmt_cut(sum(v$n[ref$rows])),
                       .fmt_cut(sum(v$E[ref$rows]))), call. = FALSE)
        }
      }
      if (same_n && family == "normal") {
        .check_subgroup_normal_sums(v, ref, u, label)
      }
    }
  }
  .check_subgroup_nesting(v, in_table, tab, iv, tol, family, label)
  invisible(TRUE)
}

#' Sums of normal outcomes and of their squares over two units of one arm
#'
#' A row of `n` patients with mean `y` and standard error `s` has outcome sum
#' `n y` and sum of squares `n (n - 1) s^2 + n y^2`. Each is bounded over the
#' rounding of `y` and `s` (half a unit of their last decimal), and the
#' bounds of the two units must meet.
#' @noRd
.check_subgroup_normal_sums <- function(v, a, b, label) {
  bounds <- function(r) {
    n <- v$n[r]
    y <- v$ybar[r]
    s <- v$se[r]
    ay <- .rounding_allowance(y)
    as <- .rounding_allowance(s)
    y_lo <- y - ay
    y_hi <- y + ay
    sq_lo <- ifelse(y_lo <= 0 & y_hi >= 0, 0, pmin(y_lo^2, y_hi^2))
    sq_hi <- pmax(y_lo^2, y_hi^2)
    s_lo <- pmax(0, s - as)
    s_hi <- s + as
    list(sum = c(sum(n * y_lo), sum(n * y_hi)),
         sq = c(sum(n * (n - 1) * s_lo^2 + n * sq_lo),
                sum(n * (n - 1) * s_hi^2 + n * sq_hi)))
  }
  ba <- bounds(a$rows)
  bb <- bounds(b$rows)
  meet <- function(x, y) {
    eps <- 1e-9 * max(1, abs(c(x, y)))
    max(x[[1L]], y[[1L]]) <= min(x[[2L]], y[[2L]]) + eps
  }
  what <- c(sum = "sum of the outcomes", sq = "sum of the squared outcomes")
  for (f in names(what)) {
    if (!meet(ba[[f]], bb[[f]])) {
      stop(sprintf(paste0("In arm %s, the %s that %s implies (%s to %s) ",
                          "and that %s implies (%s to %s) do not meet ",
                          "within the rounding of the reported means and ",
                          "standard errors, so they do not describe the ",
                          "same patients."),
                   label, what[[f]], b$name, signif(bb[[f]][[1L]], 6),
                   signif(bb[[f]][[2L]], 6), a$name,
                   signif(ba[[f]][[1L]], 6), signif(ba[[f]][[2L]], 6)),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Tables of one covariate nest: counts below a cut rise with the cut
#'
#' Each boundary between two rows of a table gives the patients (and the
#' events, and for binary rows the non-events) below a cut, at `c` itself
#' when the lower row closes there and just below `c` otherwise. Across the
#' tables of one covariate these counts cannot fall as the cut rises. Every
#' two boundaries are compared: between neighbors alone, differences within
#' `tol` could add up, and the order of the tables would decide which cuts at
#' one value are neighbors.
#' @noRd
.check_subgroup_nesting <- function(v, in_table, tab, iv, tol, family,
                                    label) {
  cov_of <- vapply(iv[in_table], `[[`, character(1), "cov")
  # Tables of the levels of a categorical group do not cut a line; their
  # levels are known only in add_integration().
  level_rows <- vapply(iv[in_table], function(x) isTRUE(x$categorical),
                       logical(1))
  counts <- .subgroup_counts(v, family, nonevents = TRUE)
  for (cv in unique(cov_of[!level_rows])) {
    tables <- unique(tab[in_table][cov_of == cv])
    if (length(tables) < 2L) next
    pts <- do.call(rbind, lapply(tables, function(t) {
      tr <- in_table[tab[in_table] == t]
      tr <- tr[.subgroup_order(iv[tr])]
      if (length(tr) < 2L) return(NULL)
      b <- tr[-length(tr)]
      data.frame(
        table = t,
        cut = vapply(iv[b], `[[`, numeric(1), "hi"),
        closed = vapply(iv[b], `[[`, logical(1), "hi_closed"),
        lapply(counts, function(x) cumsum(x[tr])[-length(tr)]),
        check.names = FALSE, stringsAsFactors = FALSE
      )
    }))
    if (is.null(pts)) next
    pts <- pts[order(pts$cut, pts$closed), , drop = FALSE]
    pairs <- which(upper.tri(diag(nrow(pts))), arr.ind = TRUE)
    for (k in seq_len(nrow(pairs))) {
      a <- pts[pairs[k, 1L], ]
      b <- pts[pairs[k, 2L], ]
      tie <- a$cut == b$cut && a$closed == b$closed
      for (f in names(counts)) {
        d <- b[[f]] - a[[f]]
        if ((tie && abs(d) > tol) || d < -tol) {
          stop(sprintf(paste0("In arm %s, tables `%s` and `%s` of `%s` do ",
                              "not nest: %s counts %s %s below %s and %s ",
                              "counts %s below %s."),
                       label, a$table, b$table, cv, a$table,
                       .fmt_cut(a[[f]]), f, .fmt_cut(a$cut), b$table, .fmt_cut(b[[f]]),
                       .fmt_cut(b$cut)), call. = FALSE)
        }
      }
    }
  }
  invisible(TRUE)
}

#' The counts the subgroup checks compare, named as messages call them
#'
#' Patients; events for binary and count rows, with the non-events of binary
#' rows where `nonevents`; and for ordered rows the patients of each group of
#' categories that every row of the arm reports.
#' @param v The outcome columns (`.check_subgroup_totals()`).
#' @noRd
.subgroup_counts <- function(v, family, nonevents = FALSE) {
  c(list(patients = v$n),
    if (family %in% c("binomial", "poisson", "negbinomial")) {
      list(events = v$r)
    },
    if (nonevents && family == "binomial") {
      list("non-events" = v$n - v$r)
    },
    if (family == "ordered") v$groups)
}

#' The groups of categories every row of an arm reports
#'
#' Rows of one arm may merge different neighboring categories. They are
#' compared on the finest groups all of them count: those split at the
#' boundaries every row reports.
#' @param counts The category counts, `NA` where a category is merged into
#'   the one below it.
#' @param rows The arm's rows.
#' @return A list of counts, one element per group, named "patients in ...",
#'   each with one value per row of `counts` (`NA` outside `rows`); `NULL`
#'   when the rows share no boundary.
#' @noRd
.ordered_common_groups <- function(counts, rows, categories) {
  starts <- which(colSums(is.na(counts[rows, , drop = FALSE])) == 0)
  if (length(starts) < 2L) return(NULL)
  of <- findInterval(seq_along(categories), starts)
  out <- lapply(seq_along(starts), function(g) {
    x <- rep(NA_real_, nrow(counts))
    x[rows] <- rowSums(counts[rows, of == g, drop = FALSE], na.rm = TRUE)
    x
  })
  names(out) <- vapply(seq_along(starts), function(g) {
    paste("patients in", paste0("`", categories[of == g], "`",
                                collapse = " or "))
  }, character(1))
  out
}

#' Give every row of a table arm the arm's covariate summaries
#'
#' The rows of a table carry the arm's summaries: a row is integrated over
#' the arm's distribution given its condition, so it has no summaries of its
#' own. Within an arm a summary is given once or identically (equal up to
#' floating point, with no rounding allowance); empty cells take it.
#' @noRd
.subgroup_fill_summaries <- function(data, arm, table_arms, cond, cols,
                                     study_lab, trt_lab) {
  for (a in table_arms) {
    rows <- which(arm == a)
    label <- .subgroup_arm_label(study_lab[rows[[1L]]], trt_lab[rows[[1L]]])
    for (col in cols) {
      x <- as.numeric(data[[col]][rows])
      given <- rows[!is.na(x)]
      if (!length(given)) {
        stop(sprintf(paste0("Arm %s gives no value of `%s` on any row; the ",
                            "rows of a table carry the arm's covariate ",
                            "summaries."), label, col), call. = FALSE)
      }
      vals <- as.numeric(data[[col]][given])
      # Whatever the order of the rows, the arm takes one value.
      ref <- max(vals)
      if (diff(range(vals)) > sqrt(.Machine$double.eps) * max(1, abs(vals))) {
        stop(sprintf(paste0("Arm %s gives `%s` = %s on rows %s. Every row ",
                            "of a table arm carries the arm's covariate ",
                            "summaries, given once or identically (or left ",
                            "empty): a row is integrated over the arm's ",
                            "distribution given its condition, so a ",
                            "subgroup's own covariate summaries are not ",
                            "read."),
                     label, col, .and_list(vapply(vals, .fmt_cut, "")),
                     .and_list(as.character(given))), call. = FALSE)
      }
      data[[col]][rows] <- ref
    }
  }
  data
}

#' Rows of aggregate data that belong to a fitted subgroup table
#' @noRd
.subgroup_rows <- function(agd) {
  s <- agd[[".subgroup"]]
  if (is.null(s)) integer(0) else which(!is.na(s))
}

#' Uniforms of one table row's integration points
#'
#' The arm's Gaussian copula restricted to the row's condition. With `j` the
#' table's covariate and `Q_j` its quantile function on the row's data, the
#' condition holds for `u_j` in `[u_lo, u_hi]` (`.subgroup_latent_ends()`).
#' The Sobol block `s` of the construction (`.sobol_block()`) gives
#' `u_j = u_lo + s_j (u_hi - u_lo)`, uniform on that interval, and the normal
#' score `z_j = qnorm(u_j)` the others' scores
#' `z_k = R_kj z_j + (qnorm(s_-j) chol(R_-j,-j - R_-j,j R_j,-j))_k`: the
#' copula's conditional law given `z_j`. Under the ranked construction the
#' block's coordinates are bin centers, so `u_j` is read at the midpoints of
#' the condition's interval, and the scores are formed in the canonical
#' order of the covariates (`.construction_order()`); the other columns are
#' not ranked, as their margins in the row are conditional laws. Each point
#' weighs `1 / n_int`, as on every other row.
#' @param text The row's condition.
#' @param row The row as a list, read by the distributions.
#' @param copula_cor The copula correlation of the row's study.
#' @param where The row named for messages.
#' @param construction `"ranked"` or `"legacy"`.
#' @param groups The declared categorical groups (`categorical()`), whose
#'   level codes are among `cov_names`.
#' @return The uniforms, `[n_int, n_cov]`, with attribute `share`, the
#'   probability of the condition under the arm's distribution, and `cov`.
#' @noRd
.subgroup_row_uniforms <- function(text, row, ds, cov_names, n_int,
                                   copula_cor, where,
                                   construction = "legacy",
                                   groups = list()) {
  # A condition on an indicator of a categorical group is a condition on
  # the group's level code.
  iv <- .categorical_condition(.subgroup_interval(text), groups, where)
  j <- match(iv$cov, cov_names)
  d <- ds[[iv$cov]]
  type <- do.call(get_distribution_type,
                  c(stats::setNames(list(d), iv$cov), list(data = row)))
  # A level is a condition on a binary or ordered margin; a continuous one
  # gives a single value no probability.
  if (type == "continuous" && iv$equality) {
    stop(sprintf(paste0("%s names the level `%s` of `%s`, whose ",
                        "distribution in add_integration() is continuous: ",
                        "its rows are cuts or bands, such as `%s < %s` and ",
                        "`%s >= %s`."),
                 where, text, iv$cov, iv$cov, .fmt_cut(iv$lo), iv$cov,
                 .fmt_cut(iv$lo)), call. = FALSE)
  }
  zends <- .subgroup_latent_z(iv, d, row)
  ends <- if (!is.null(zends)) stats::pnorm(zends)
  if (is.null(ends) || ends[[2L]] <= ends[[1L]]) {
    stop(sprintf(paste0("%s: the arm's distribution of `%s` in ",
                        "add_integration() puts no patients in `%s`."),
                 where, iv$cov, text), call. = FALSE)
  }
  n_cov <- length(cov_names)
  # Worked in the construction's order, restored to the covariates' order.
  o <- .construction_order(cov_names, construction)
  s <- .sobol_block(n_int, cov_names, construction)[, o$to, drop = FALSE]
  j <- o$back[[j]]
  u <- s
  uj <- ends[[1L]] + s[, j] * (ends[[2L]] - ends[[1L]])
  u[, j] <- pmin(pmax(uj, ends[[1L]]), ends[[2L]])
  if (n_cov > 1L) {
    given <- .copula_given_factor(copula_cor[o$to, o$to, drop = FALSE], j)
    z <- .copula_given_scores(stats::qnorm(u[, j]),
                              s[, given$rest, drop = FALSE], given)
    if (!identical(construction, "legacy")) {
      # Each other score is read at the midpoint quantiles of its law in the
      # row, in the order of its ranks, as on an ordinary row.
      for (k in seq_along(given$rest)) {
        z[, k] <- .row_conditional_scores(z[, k], given$B[[k]], zends)
      }
    }
    u[, given$rest] <- stats::pnorm(z)
  }
  u <- u[, o$back, drop = FALSE]
  attr(u, "share") <- ends[[2L]] - ends[[1L]]
  attr(u, "interval") <- iv
  u
}

#' Midpoint quantiles of a score's law in a row of a subgroup table
#'
#' On a row whose condition puts the table's score `z_j` in `[za, zb]`,
#' another score is `z_k = b z_j + e`, `e ~ N(0, 1 - b^2)` independent of
#' `z_j`, so its law in the row has the distribution function
#' `F(t) = E[pnorm((t - b z_j) / sqrt(1 - b^2)) | za <= z_j <= zb]`. The
#' expectation is a Gauss Legendre sum over the levels of `z_j`'s truncated
#' normal law (`.trunc_norm_q()`), on panels that shrink geometrically
#' toward both ends; each point's score is replaced by `F^-1((r - 1/2) / n)`,
#' `r` its rank among the row's scores (ties by point), found by Newton
#' steps within a bisection bracket until `F` is within `1e-12` of its level.
#' A score with `|b|` within `1e-8` of one is a multiple of `z_j`, which the
#' row already reads at the midpoints of its law, and is kept.
#' @param z The scores of the row's points.
#' @param b The correlation of the score with the table's score.
#' @param zends `c(za, zb)`.
#' @noRd
.row_conditional_scores <- function(z, b, zends) {
  sd_e <- sqrt((1 - b) * (1 + b))
  if (sd_e < 1e-8) return(z)
  geo <- 2^-(40:2)
  edges <- c(0, geo, seq(0.25, 0.75, by = 0.0625), 1 - rev(geo), 1)
  gl <- .gauss_legendre(20L)
  half <- diff(edges) / 2
  mid <- (edges[-1L] + edges[-length(edges)]) / 2
  v <- as.vector(outer(gl$x, half) + rep(mid, each = length(gl$x)))
  w <- as.vector(outer(gl$w, half))
  q <- .trunc_norm_q(v, rep(zends[[1L]], length(v)), rep(zends[[2L]], length(v)))
  .midpoint_scores(z, b * q, w, sd_e)
}

#' Scores at the midpoint quantiles of a normal mixture, in rank order
#'
#' The law `F(t) = sum_i w_i pnorm((t - m_i) / sd_e)` (weights summing to
#' one); each of `z` is replaced by `F^-1((r - 1/2) / n)`, `r` its rank (ties
#' by position), by Newton steps within a bisection bracket until `F` is
#' within `1e-12` of its level.
#' @noRd
.midpoint_scores <- function(z, m, w, sd_e) {
  n <- length(z)
  p <- (rank(z, ties.method = "first") - 0.5) / n
  t <- z
  lo <- rep(-45, n)
  hi <- rep(45, n)
  for (it in 1:200) {
    a <- outer(t, m, "-") / sd_e
    r <- drop(stats::pnorm(a) %*% w) - p
    if (max(abs(r)) <= 1e-12) break
    lo[r < 0] <- t[r < 0]
    hi[r > 0] <- t[r > 0]
    step <- t - r / (drop(stats::dnorm(a) %*% w) / sd_e)
    inside <- is.finite(step) & step > lo & step < hi
    t <- ifelse(inside, step, (lo + hi) / 2)
  }
  t
}

#' The uniforms of a covariate's margin at which a condition holds
#'
#' A quantile function is monotone, so each side of the condition holds on
#' an interval of the normal score `z` that reaches one end of
#' `[-37, 8.2]`, the scores whose probabilities are doubles strictly inside
#' (0, 1). Each end is found by bisection and the end where the side holds
#' is kept, so the margin at `pnorm()` of each kept end meets the condition
#' and so does every uniform between them. Works for a margin declared on
#' its upper tail, which decreases in `z`.
#' @return `c(u_lo, u_hi)`, or `NULL` when the condition holds nowhere.
#' @noRd
.subgroup_latent_ends <- function(iv, d, row) {
  z <- .subgroup_latent_z(iv, d, row)
  if (is.null(z)) NULL else stats::pnorm(z)
}

#' The normal scores of a covariate's margin at which a condition holds
#'
#' The scores of `.subgroup_latent_ends()`, before `pnorm()`: `c(z_lo,
#' z_hi)`, an infinite end where the condition holds to that end of
#' `[-37, 8.2]`, or `NULL` when it holds nowhere. Each finite end is a score
#' at which the condition holds.
#' @noRd
.subgroup_latent_z <- function(iv, d, row) {
  x_at <- function(z) eval_distr(d, stats::pnorm(z), row)
  sides <- list(
    function(x) if (iv$lo_closed) x >= iv$lo else x > iv$lo,
    function(x) if (iv$hi_closed) x <= iv$hi else x < iv$hi
  )
  lim <- c(-37, 8.2)
  z <- c(-Inf, Inf)
  for (ok in sides) {
    holds <- function(zz) isTRUE(ok(x_at(zz)))
    at <- c(holds(lim[[1L]]), holds(lim[[2L]]))
    if (all(at)) next
    if (!any(at)) return(NULL)
    fail <- lim[!at]
    hold <- lim[at]
    repeat {
      mid <- (fail + hold) / 2
      if (mid == fail || mid == hold) break
      if (holds(mid)) hold <- mid else fail <- mid
    }
    if (at[[2L]]) {
      z[[1L]] <- max(z[[1L]], hold)
    } else {
      z[[2L]] <- min(z[[2L]], hold)
    }
  }
  if (z[[1L]] > z[[2L]]) return(NULL)
  z
}

#' The copula's conditional law of the other scores given some scores
#'
#' With `S` the given scores and `D` the rest, `z_D | z_S` is normal with
#' mean `R_DS R_SS^-1 z_S` and covariance `R_DD - R_DS R_SS^-1 R_SD`; the
#' factor holds the coefficients and the Cholesky factor of that
#' covariance, computed once and shared by every point drawn with it. One
#' given score (a row of a subgroup table) keeps the arithmetic of the
#' first stage: `R_SS` is one.
#' @param copula_cor The copula correlation.
#' @param given Positions of the given scores.
#' @return A list: `rest` (the other positions), `single`, `B` and `L`.
#' @noRd
.copula_given_factor <- function(copula_cor, given) {
  rest <- seq_len(ncol(copula_cor))[-given]
  if (length(given) == 1L) {
    b <- copula_cor[rest, given]
    cond_cov <- copula_cor[rest, rest, drop = FALSE] - tcrossprod(b)
    return(list(rest = rest, single = TRUE, B = b, L = chol(cond_cov)))
  }
  r_ds <- copula_cor[rest, given, drop = FALSE]
  B <- t(solve(copula_cor[given, given], t(r_ds)))
  cond_cov <- copula_cor[rest, rest, drop = FALSE] - B %*% t(r_ds)
  list(rest = rest, single = FALSE, B = B,
       L = chol((cond_cov + t(cond_cov)) / 2))
}

#' Draw the other scores given some scores (`.copula_given_factor()`)
#' @param z_given The given scores: a vector for one, a matrix otherwise.
#' @param s_rest The uniforms of the other scores, one column each.
#' @noRd
.copula_given_scores <- function(z_given, s_rest, factor) {
  lead <- if (factor$single) {
    outer(z_given, factor$B)
  } else {
    z_given %*% t(factor$B)
  }
  lead + stats::qnorm(s_rest) %*% factor$L
}

#' Whether values meet a condition's interval (`.subgroup_interval()`)
#' @noRd
.subgroup_in_interval <- function(x, iv) {
  (if (iv$lo_closed) x >= iv$lo else x > iv$lo) &
    (if (iv$hi_closed) x <= iv$hi else x < iv$hi)
}

#' Check that every point of a table row meets its condition
#'
#' By construction; a failure is an internal error.
#' @noRd
.check_subgroup_points <- function(X, agd, skip, where, groups = list()) {
  rows <- setdiff(.subgroup_rows(agd), skip)
  for (k in rows) {
    iv <- .categorical_condition(.subgroup_interval(agd[[".subgroup"]][[k]]),
                                 groups, where[[k]])
    if (isTRUE(iv$nominal)) {
      if (!all(X[k, , iv$cov] %in% iv$codes)) {
        stop(sprintf("Internal error: points of %s break its condition.",
                     where[[k]]), call. = FALSE)
      }
      next
    }
    if (!all(.subgroup_in_interval(X[k, , iv$cov], iv))) {
      stop(sprintf("Internal error: points of %s break its condition.",
                   where[[k]]), call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Check every subgroup table against its arm's covariate distribution
#'
#' For each table of each arm, the fitted one and those left out, the
#' uniforms of the margin of the table's covariate at which each row's
#' condition holds (`.subgroup_latent_ends()`) are computed on the arm's
#' summaries. A table must cover (0, 1): a stretch no row holds is a level
#' or a range of values the arm's distribution gives and no row counts, and
#' it is refused. This completes the partition check of set_agd() for a
#' covariate whose margin is discrete, whose levels set_agd() cannot see.
#' The probability `P` of each row's condition is compared with its share
#' of the table's patients, `n / N`; a difference beyond three binomial
#' standard errors, `3 sqrt(P (1 - P) / N)`, a screening rule, is a warning
#' naming table and row.
#' @param ds The distributions, or `NULL` with `ds_by_study`, those of each
#'   study by name (data of the second shape).
#' @noRd
.check_subgroup_tables <- function(data, ds = NULL, ds_by_study = NULL) {
  slot <- data$agd$subgroups
  if (is.null(slot)) return(invisible(TRUE))
  agd <- data$agd$data
  .check_subgroup_arm_distr(agd, slot, ds, ds_by_study)
  slot <- slot[!is.na(slot[[".subgroup"]]), , drop = FALSE]
  arm_agd <- paste(agd[[".study"]], agd[[".trt"]], sep = "\r")
  arm_slot <- paste(slot[[".study"]], slot[[".trt"]], sep = "\r")
  off <- character(0)
  for (a in unique(arm_slot)) {
    # The rows of an arm carry its summaries: any fitted row gives them.
    row <- as.list(agd[match(a, arm_agd), , drop = FALSE])
    s <- slot[arm_slot == a, , drop = FALSE]
    label <- .subgroup_arm_label(s[[".study"]][[1L]], s[[".trt"]][[1L]])
    bounds <- list()
    counted <- .subgroup_slot_counts(s, data$agd,
                                     data$agd$family %||% data$family)
    for (t in unique(s[[".subgroup_table"]])) {
      st <- s[s[[".subgroup_table"]] == t, , drop = FALSE]
      iv <- lapply(st[[".subgroup"]], .subgroup_interval)
      cov <- iv[[1L]]$cov
      d <- (ds %||% ds_by_study[[s[[".study"]][[1L]]]])[[cov]]
      if (isTRUE(iv[[1L]]$categorical)) {
        # A table by the levels of a group: each row's probability is the
        # mass of its levels, and the rows must hold every level.
        P <- .categorical_table_shares(iv, d, row, cov, t, label)
      } else {
        ends <- vapply(iv, function(v) {
          .subgroup_latent_ends(v, d, row) %||% c(NA_real_, NA_real_)
        }, numeric(2))
        .check_subgroup_coverage(ends, d, row, cov, t, label)
        type <- do.call(get_distribution_type,
                        c(stats::setNames(list(d), cov), list(data = row)))
        if (type != "continuous") {
          bounds[[t]] <- .subgroup_latent_bounds(
            lapply(counted, `[`, which(s[[".subgroup_table"]] == t)),
            st[[".subgroup"]], ends, t, cov
          )
        }
        P <- ends[2L, ] - ends[1L, ]
      }
      P[is.na(P)] <- 0
      n <- as.numeric(st[[".n"]])
      N <- sum(n)
      if (any(st[[".subgroup_method"]] %in% "joint")) {
        .check_joint_zero_rows(P, n, st, t, cov, label)
      }
      big <- abs(P - n / N) > 3 * sqrt(P * (1 - P) / N)
      off <- c(off, sprintf(paste0("%s, table `%s`, row %s `%s`: %.3g of ",
                                   "the declared distribution, %.3g of the ",
                                   "patients"),
                            label, t, .agd_row_text(st, which(big)),
                            st[[".subgroup"]][big], P[big], (n / N)[big]))
    }
    .check_subgroup_latent_nesting(bounds, s[[".subgroup_tolerance"]][[1L]],
                                   label)
  }
  if (length(off)) {
    warning(paste0(
      "Rows of subgroup tables hold shares of their arm's patients that ",
      "the arm's covariate distribution in add_integration() does not ",
      "give (beyond three binomial standard errors):\n  ",
      paste(off, collapse = "\n  "), "\nThe rows of a fitted table are ",
      "fitted at their reported sizes, so the population the fit integrates ",
      "over departs from the declared one. Check the declared summaries and ",
      "the distr() of the table's covariate."
    ), call. = FALSE)
  }
  invisible(TRUE)
}

#' The rows of a table arm share one covariate distribution
#'
#' Each fitted row is drawn with its distributions' arguments evaluated on
#' its own data, so an argument that reads a column differing between the
#' rows of an arm (a size or an outcome) would draw them from different
#' laws. The arguments of every covariate's distribution are evaluated on
#' every row of each table arm, the fitted rows and the others (read with
#' the arm's summaries), and must agree up to floating point.
#' @noRd
.check_subgroup_arm_distr <- function(agd, slot, ds, ds_by_study) {
  arm_agd <- paste(agd[[".study"]], agd[[".trt"]], sep = "\r")
  arm_slot <- paste(slot[[".study"]], slot[[".trt"]], sep = "\r")
  for (a in unique(arm_slot)) {
    fit <- which(arm_agd == a)
    base <- as.list(agd[fit[[1L]], , drop = FALSE])
    others <- which(arm_slot == a & !slot[[".fitted"]])
    rows <- c(lapply(fit, function(k) as.list(agd[k, , drop = FALSE])),
              lapply(others, function(k) {
                utils::modifyList(base, as.list(slot[k, , drop = FALSE]))
              }))
    where <- c(.agd_row_text(agd, fit), .agd_row_text(slot, others))
    study <- agd[[".study"]][[fit[[1L]]]]
    label <- .subgroup_arm_label(study, agd[[".trt"]][[fit[[1L]]]])
    d_all <- ds %||% ds_by_study[[study]]
    as_text <- function(v) {
      paste(format(unlist(v), digits = 6L), collapse = ", ")
    }
    for (cov in names(d_all)) {
      d <- d_all[[cov]]
      enc <- if (is.environment(d$envir) ||
                   inherits(d$envir, "mlumr_distr_values")) {
        d$envir
      } else {
        globalenv()
      }
      for (arg in names(d$args)) {
        vals <- lapply(rows, function(row) {
          tryCatch(eval_distr_arg(d$args[[arg]], row, enc),
                   error = function(e) NULL)
        })
        ok <- !vapply(vals, is.null, logical(1))
        if (!any(ok)) next
        ref <- vals[ok][[1L]]
        same <- vapply(vals[ok], function(v) {
          isTRUE(all.equal(v, ref, tolerance = sqrt(.Machine$double.eps),
                           check.attributes = FALSE))
        }, logical(1))
        if (all(same)) next
        j <- which(ok)[!same][[1L]]
        i <- which(ok)[[1L]]
        stop(sprintf(paste0(
          "In arm %s, the argument `%s` of the distribution of `%s` given to ",
          "add_integration() is %s on row %s and %s on row %s. The rows of a ",
          "table share the arm's distribution, so its arguments cannot read ",
          "a column that differs between them (a row's size or outcome)."
        ), label, arg, cov, as_text(vals[[i]]), where[[i]], as_text(vals[[j]]),
        where[[j]]), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' The boundaries between the rows of one table on the latent scale
#'
#' Each boundary is the upper end of a row (`.subgroup_latent_ends()`), the
#' rows ordered by their lower ends, with each count (`.subgroup_counts()`)
#' of the rows up to it. The rows of a table do not overlap, so
#' two rows share a lower end only when one holds nothing; such a row has
#' no latent interval (`NA` ends), is left out here, and the share warning
#' names it when it counts patients.
#' @param counts The counts of the table's rows.
#' @param condition Their conditions.
#' @return A data frame, `NULL` for a table of fewer than two rows that
#'   hold something.
#' @noRd
.subgroup_latent_bounds <- function(counts, condition, ends, table, cov) {
  held <- which(!is.na(ends[1L, ]))
  o <- held[order(ends[1L, held])]
  if (length(o) < 2L) return(NULL)
  b <- -length(o)
  data.frame(table = table, cov = cov, condition = condition[o][b],
             at = ends[2L, o][b], lapply(counts, function(x) cumsum(x[o])[b]),
             check.names = FALSE, stringsAsFactors = FALSE)
}

#' The counts of the stored rows of one arm's tables
#'
#' `.subgroup_counts()` of rows of `agd$subgroups`.
#' @param s The rows.
#' @param agd The aggregate data (`data$agd`).
#' @param family The family of the rows.
#' @noRd
.subgroup_slot_counts <- function(s, agd, family) {
  v <- list(n = as.numeric(s[[".n"]]),
            r = if (!is.null(s[[".r"]])) as.numeric(s[[".r"]]))
  if (identical(family, "ordered")) {
    v$groups <- .ordered_common_groups(
      .ordered_row_counts(s, length(agd$categories)), seq_len(nrow(s)),
      agd$categories
    )
  }
  .subgroup_counts(v, family, nonevents = TRUE)
}

#' Tables of one covariate nest where their boundaries meet
#'
#' On a discrete margin two conditions that differ as text can hold the
#' same levels (`k <= 1` and `k < 2`): their boundaries sit at one latent
#' position. Across the tables of one covariate of an arm, the patients,
#' events and (for binary rows) non-events up to a boundary cannot fall as
#' its position rises, and boundaries at one position (within 1e-10) tie,
#' both within `tol`.
#' @param bounds A list of `.subgroup_latent_bounds()`, one per table.
#' @noRd
.check_subgroup_latent_nesting <- function(bounds, tol, label) {
  b <- do.call(rbind, bounds)
  if (is.null(b)) return(invisible(TRUE))
  counts <- setdiff(names(b), c("table", "cov", "condition", "at"))
  for (cv in unique(b$cov)) {
    p <- b[b$cov == cv, , drop = FALSE]
    if (length(unique(p$table)) < 2L) next
    p <- p[order(p$at), , drop = FALSE]
    for (i in seq_len(nrow(p) - 1L)) {
      a <- p[i, ]
      z <- p[i + 1L, ]
      if (a$table == z$table) next
      tie <- z$at - a$at <= 1e-10
      for (f in counts) {
        d <- z[[f]] - a[[f]]
        if (!(tie && abs(d) > tol) && !(d < -tol)) next
        stop(sprintf(paste0(
          "In arm %s, tables `%s` and `%s` of `%s` do not nest: table `%s` ",
          "counts %s %s up to its row `%s`, and table `%s` counts %s up to ",
          "its row `%s`. %s (`subgroup_tolerance` = %s)."
        ), label, a$table, z$table, cv, a$table, .fmt_cut(a[[f]]),
        f, a$condition, z$table, .fmt_cut(z[[f]]), z$condition,
        if (tie) {
          paste0("Under the distribution of `", cv, "` given to ",
                 "add_integration() the two hold the same patients, so ",
                 "their counts agree")
        } else {
          paste0("Under the distribution of `", cv, "` given to ",
                 "add_integration() the second holds the first's patients ",
                 "and more, so its counts cannot be smaller")
        }, .fmt_cut(tol)), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' Refuse a table that leaves part of its arm's distribution uncovered
#'
#' @param ends The latent ends of the table's rows, one column per row,
#'   `NA` for a row whose condition holds nowhere.
#' @noRd
.check_subgroup_coverage <- function(ends, d, row, cov, table, label) {
  held <- !is.na(ends[1L, ])
  lo <- ends[1L, held]
  hi <- ends[2L, held]
  o <- order(lo)
  from <- c(0, hi[o])
  to <- c(lo[o], 1)
  gap <- which(to - from > 1e-10)
  if (!length(gap)) return(invisible(TRUE))
  g <- gap[[1L]]
  value <- eval_distr(d, (from[[g]] + to[[g]]) / 2, row)
  type <- do.call(get_distribution_type,
                  c(stats::setNames(list(d), cov), list(data = row)))
  what <- if (type == "continuous") {
    sprintf("values of `%s` around %s", cov, signif(value, 6L))
  } else {
    sprintf("`%s` = %s", cov, .fmt_cut(value))
  }
  stop(sprintf(paste0("Table `%s` of arm %s does not partition the arm's ",
                      "patients: the distribution of `%s` in ",
                      "add_integration() puts probability %.3g on %s, which ",
                      "no row holds. A table must be complete, every ",
                      "patient in exactly one of its rows; incomplete tables ",
                      "are not supported."),
               table, label, cov, to[[g]] - from[[g]], what), call. = FALSE)
}

#' What the likelihood leaves out of the declared subgroup tables
#'
#' @param data An `mlumr_data` object.
#' @return Character lines, one per arm with tables; empty without tables.
#' @noRd
.subgroup_left_out <- function(data) {
  slot <- data$agd$subgroups
  if (is.null(slot) || !nrow(slot)) return(character(0))
  arm <- paste(slot[[".study"]], slot[[".trt"]], sep = "\r")
  vapply(unique(arm), function(a) {
    s <- slot[arm == a, , drop = FALSE]
    rows_of <- function(x) paste(x[[".subgroup"]], collapse = ", ")
    if (any(s[[".subgroup_method"]] %in% "joint")) {
      return(.joint_left_out(s, data$joint_cells))
    }
    fit <- s[s[[".fitted"]], , drop = FALSE]
    out <- s[!s[[".fitted"]], , drop = FALSE]
    tables <- unique(out[[".subgroup_table"]][!is.na(out[[".subgroup"]])])
    left <- vapply(tables, function(t) {
      in_t <- out[[".subgroup_table"]] %in% t
      sprintf("table `%s` (%s)", t, rows_of(out[in_t, , drop = FALSE]))
    }, character(1))
    if (anyNA(out[[".subgroup"]])) left <- c(left, "the overall row")
    sprintf("%s: fits table `%s` (%s); left out: %s",
            .subgroup_arm_label(s[[".study"]][[1L]], s[[".trt"]][[1L]]),
            fit[[".subgroup_table"]][[1L]], rows_of(fit),
            if (length(left)) paste(left, collapse = ", ") else "nothing")
  }, character(1), USE.NAMES = FALSE)
}

#' Positions of aggregate rows in the data as given to set_agd()
#'
#' Data with subgroup tables keep only the fitted table's rows in
#' `agd$data`, so a row's index there is not its position in the data the
#' user gave; `.input_row` holds that position. Messages name rows by it.
#' @param agd The aggregate rows (`data$agd$data`).
#' @param rows Indices into them.
#' @noRd
.agd_input_rows <- function(agd, rows) {
  pos <- agd[[".input_row"]]
  if (is.null(pos)) rows else pos[rows]
}

#' Aggregate rows named for messages
#'
#' By their positions in the data as given (`.agd_input_rows()`). In data
#' of the second shape with subgroup tables a position counts within its
#' source, so the source is named too: "3 of agd[[2]]".
#' @param agd The aggregate rows (`data$agd$data`) or the rows of
#'   `data$agd$subgroups`.
#' @param rows Indices into them.
#' @return Character, one per row.
#' @noRd
.agd_row_text <- function(agd, rows) {
  pos <- .agd_input_rows(agd, rows)
  src <- agd[[".source"]]
  if (is.null(agd[[".input_row"]]) || is.null(src)) return(as.character(pos))
  sprintf("%s of agd[[%s]]", pos, src[rows])
}

#' Print what the likelihood leaves out of the subgroup tables
#' @noRd
.print_subgroup_left_out <- function(data) {
  .print_left_out_lines(.subgroup_left_out(data))
}

#' @noRd
.print_left_out_lines <- function(lines) {
  if (!length(lines)) return(invisible())
  cat("Subgroup tables (rows left out are reported, not fitted):\n")
  cat(paste0("  ", lines, "\n"), sep = "")
  cat("\n")
  invisible()
}

#' Map positions in the data as given to set_agd() to aggregate rows
#'
#' Rows of an arm with subgroup tables cannot be given as strata: the rows
#' of its fitted table are integrated given their conditions, and its other
#' rows are not aggregate rows.
#' @noRd
.subgroup_strata_rows <- function(agd, key, col) {
  slot <- agd$subgroups
  if (is.null(slot)) return(key)
  n_input <- max(c(agd$input_rows, slot[[".input_row"]]))
  key <- .strata_rows(key, n_input, col)
  hit <- intersect(key, slot[[".input_row"]])
  if (length(hit)) {
    stop(sprintf(paste0("Row(s) %s belong to an arm with subgroup tables, ",
                        "which cannot be given as strata: its rows are ",
                        "integrated over the arm's distribution given ",
                        "their conditions."),
                 paste(sort(hit), collapse = ", ")), call. = FALSE)
  }
  match(key, agd$input_rows)
}

#' Say at fit time what the likelihood leaves out of the subgroup tables
#' @noRd
.note_subgroup_tables <- function(data, verbose = TRUE) {
  lines <- .subgroup_left_out(data)
  if (!length(lines)) return(invisible())
  # add_integration() completes the check that each table partitions its
  # arm (the levels of an ordered covariate are known only there).
  if (!isTRUE(data$has_integration)) {
    stop("These data declare subgroup tables, whose partition of each arm ",
         "is completed by add_integration(), where the levels of each ",
         "table's covariate are known. Run add_integration() first.",
         call. = FALSE)
  }
  mlumr_message(paste0("Subgroup tables: each arm's likelihood fits one ",
                       "table; the other rows are reported, not fitted.\n  ",
                       paste(lines, collapse = "\n  ")), verbose = verbose)
  invisible()
}

#' The declared covariate means of the aggregate rows as profiles
#'
#' `<covariate>_mean` per row, except on rows of a subgroup table, which
#' carry their arm's summaries: their profile is the mean of their points,
#' the arm's distribution given the row's condition. Those rows need
#' integration points.
#' @return A matrix, one row per aggregate row and one column per covariate.
#' @noRd
.agd_declared_means <- function(data, covs = data$covariates) {
  agd <- data$agd$data
  means <- as.matrix(agd[, paste0(covs, "_mean"), drop = FALSE])
  storage.mode(means) <- "double"
  sub <- .subgroup_rows(agd)
  if (length(sub)) {
    realized <- .agd_realized_profiles(data, covs)
    if (is.null(realized)) {
      stop("The rows of a subgroup table carry their arm's covariate ",
           "summaries; their own means are those of the arm's distribution ",
           "given each row's condition, which add_integration() draws. Run ",
           "add_integration() first.", call. = FALSE)
    }
    means[sub, ] <- realized[sub, ]
  }
  means
}

#' Split each table arm's share of a study among its rows by their patients
#'
#' The rows of a subgroup table divide the arm's patients, so the arm's
#' covariate distribution is the mixture of its rows by `outcome_n`, whatever
#' weight the family gives the arm (its exposure, for counts).
#' @param agd The aggregate rows of one study.
#' @param share Their shares of the study.
#' @noRd
.subgroup_patient_shares <- function(agd, share) {
  sub <- .subgroup_rows(agd)
  arm <- paste(agd[[".study"]], agd[[".trt"]], sep = "\r")
  for (a in unique(arm[sub])) {
    r <- sub[arm[sub] == a]
    n <- as.numeric(agd[[".n"]][r])
    share[r] <- sum(share[r]) * n / sum(n)
  }
  share
}
