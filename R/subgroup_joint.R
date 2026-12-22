# The joint law of two subgroup tables of one cohort ---------------------------
#
# Declared with set_agd(subgroup_method = "joint"): an arm of binary rows
# that reports its events overall and by two complete splits of its patients,
# one of two levels and one of L levels (L = 2 for two binary splits). The
# 2 L cells of the two splits are never reported; given the reported patient
# margins `h = (N, a, b)`, the event margins `r = (R, r_a, r_b)` have the law
#
#   P(r | h) = Z(pi * u, r) Z(pi * (1 - u), h - r) / Z(pi, h),
#
# with cell probabilities `pi` and cell risks `u`. Cells are listed by row:
# those of the designated level of the first split over the L levels of the
# second, then those of its rest (at L = 2 the order 11, 10, 01, 00, 1 the
# designated level). At L = 2 `Z(w, (t, a, b)) = sum_j prod_c w_c^x_c / x_c!`
# over the counts `x = (j, a - j, b - j, t - a - b + j)` with those margins,
# one sum over `j`; with more levels it is a sum over the 2 by L tables of
# counts (R/subgroup_joint_levels.R). The multinomial coefficient `t!` of
# each `Z` is left out: with it the law carries the factor
# `N! / (R! (N - R)!)`, which the reported margins fix.
#
# This file holds the declaration's checks, the cohort record, the cell
# probabilities, the cells' points by equal-weight conditional inversion,
# the two mixtures of the cells, the R law and the Stan fields. mlumr()
# fits a joint arm (include/joint_law_functions.stan holds the law in Stan);
# naive() reads its overall row and stc() its reported cohort
# (`.joint_population()`, `.stc_joint_pooled()`); check_integration()
# judges the points of its cells (integration_check_cells.R).

# Declaration -----------------------------------------------------------------

#' Refuse a family the joint law does not take
#' @noRd
.check_joint_family <- function(family, follow_up) {
  if (!identical(family, "binomial")) {
    stop(sprintf(paste0(
      "`subgroup_method = \"joint\"` takes binary outcomes (`family = ",
      "\"binomial\"`): the joint law is the law of the event counts of two ",
      "binary splits of one cohort. `family = \"%s\"` is refused; give ",
      "`subgroup_method = \"primary\"` to fit one table and report the ",
      "others."
    ), family), call. = FALSE)
  }
  if (!is.null(follow_up)) {
    stop(paste0(
      "`subgroup_method = \"joint\"` reads binomial rows. Binary rows given ",
      "`follow_up` are fitted with counts over person-time, which the joint ",
      "law does not take; give `subgroup_method = \"primary\"` to fit one ",
      "table and report the others."
    ), call. = FALSE)
  }
  invisible(TRUE)
}

#' The tables of a joint arm: a split of two levels and one of two or more
#'
#' Each table is complete (set_agd() has checked its partition). Its rows are
#' the levels of a binary covariate, bands of another covariate, or the
#' levels of a categorical group.
#' @noRd
.check_joint_tables <- function(tables, in_table, tab, iv, cond, label) {
  rows_of <- function(t) in_table[tab[in_table] == t]
  listed <- paste0("`", tables, "`", collapse = ", ")
  if (length(tables) != 2L) {
    stop(sprintf(paste0(
      "Arm %s reports %d table%s (%s). `subgroup_method = \"joint\"` takes ",
      "exactly two complete tables per arm, one of them with two rows; give ",
      "`subgroup_method = \"primary\"` to fit one table and report the ",
      "others."
    ), label, length(tables), if (length(tables) == 1L) "" else "s",
    listed), call. = FALSE)
  }
  size <- vapply(tables, function(t) length(rows_of(t)), integer(1))
  if (any(size < 2L)) {
    t <- tables[[which(size < 2L)[[1L]]]]
    stop(sprintf(paste0(
      "Table `%s` of arm %s has one row (`%s`), which splits nothing. ",
      "`subgroup_method = \"joint\"` takes two tables of two rows or more."
    ), t, label, cond[rows_of(t)]), call. = FALSE)
  }
  if (all(size > 2L)) {
    stop(sprintf(paste0(
      "Tables `%s` and `%s` of arm %s have %d and %d rows. ",
      "`subgroup_method = \"joint\"` takes one table of two rows against one ",
      "of two or more; two tables of more than two rows each are refused. ",
      "Add up the rows of one of them into two (their patients and events ",
      "add), or give `subgroup_method = \"primary\"` to fit one table and ",
      "report the others."
    ), tables[[1L]], tables[[2L]], label, size[[1L]], size[[2L]]),
    call. = FALSE)
  }
  covs <- vapply(tables, function(t) iv[[rows_of(t)[[1L]]]]$cov, "")
  if (covs[[1L]] == covs[[2L]]) {
    stop(sprintf(paste0(
      "Tables `%s` and `%s` of arm %s both split `%s`. ",
      "`subgroup_method = \"joint\"` takes two tables of two covariates; two ",
      "tables of one covariate refine one table, which the joint law does ",
      "not take."
    ), tables[[1L]], tables[[2L]], label, covs[[1L]]), call. = FALSE)
  }
  invisible(TRUE)
}

#' Patients and events of a joint arm agree exactly
#'
#' The joint law reads one cohort: its integer margins must agree across
#' the overall row and both tables, with no slack. Disagreement beyond
#' `subgroup_tolerance` has been refused by `.check_subgroup_totals()`;
#' agreement within it is refused here.
#' @noRd
.check_joint_totals <- function(n, r, overall, in_table, tab, tol, label) {
  units <- c(if (length(overall)) list(list(name = "the overall row",
                                            rows = overall)),
             lapply(unique(tab[in_table]), function(t) {
               list(name = sprintf("table `%s`", t),
                    rows = in_table[tab[in_table] == t])
             }))
  for (what in c("patients", "events")) {
    v <- if (what == "patients") n else r
    tot <- vapply(units, function(u) sum(v[u$rows]), numeric(1))
    if (all(tot == tot[[1L]])) next
    shown <- paste(sprintf("%s counts %s", vapply(units, `[[`, "", "name"),
                           vapply(tot, .fmt_cut, "")), collapse = ", ")
    stop(sprintf(paste0(
      "In arm %s, %s %s: they agree within `subgroup_tolerance` = %s but ",
      "not exactly. `subgroup_method = \"joint\"` reads one cohort whose ",
      "integer margins agree exactly across the overall row and both ",
      "tables; give `subgroup_method = \"primary\"` to fit one table within ",
      "the tolerance and report the others."
    ), label, shown, what, .fmt_cut(tol)), call. = FALSE)
  }
  invisible(TRUE)
}

#' The cohort record of a joint arm
#'
#' The first table is the one of two rows; when both have two, they stand in
#' the order of their covariates in the model, a categorical group after
#' them, so that the order the tables are given in does not matter. The
#' designated level of the first table is the row above the other (`x == 1`,
#' or `x > c` and `x >= c`). The levels of the second are listed from the
#' second lowest up, with the lowest as the rest, so that a table of two rows
#' gives its upper row and its lower one. The rows of a categorical group
#' have no order here and are sorted by the text of their conditions.
#' `a` and `b` are the patients of the designated level and of the listed
#' levels, `r_a` and `r_b` their events.
#' @return A one-row data frame: `carrier` (the row that carries the record
#'   into the aggregate data), `N`, `R`, and the `.joint_*` fields, of which
#'   `.joint_level2`, `.joint_b` and `.joint_rb` are lists holding one entry
#'   per listed level of the second table.
#' @noRd
.joint_cohort_record <- function(rows, overall, in_table, tab, iv, cond, n,
                                 r, cov_names) {
  tables <- unique(tab[in_table])
  covs <- vapply(tables, function(t) {
    iv[[in_table[tab[in_table] == t][[1L]]]]$cov
  }, "")
  size <- vapply(tables, function(t) sum(tab[in_table] == t), integer(1))
  tables <- tables[order(size, match(covs, cov_names), covs)]
  split <- lapply(tables, function(t) {
    tr <- in_table[tab[in_table] == t]
    if (isTRUE(iv[[tr[[1L]]]]$categorical)) {
      tr[order(cond[tr], method = "radix")]
    } else {
      tr[.subgroup_order(iv[tr])]
    }
  })
  any_table <- split[[1L]]
  one <- split[[1L]]
  two <- split[[2L]]
  data.frame(
    carrier = rows[[1L]], N = sum(n[any_table]), R = sum(r[any_table]),
    .joint_table1 = tables[[1L]], .joint_table2 = tables[[2L]],
    .joint_level1 = cond[[one[[2L]]]], .joint_rest1 = cond[[one[[1L]]]],
    .joint_level2 = I(list(cond[two[-1L]])),
    .joint_rest2 = cond[[two[[1L]]]],
    .joint_a = n[[one[[2L]]]], .joint_b = I(list(n[two[-1L]])),
    .joint_ra = r[[one[[2L]]]], .joint_rb = I(list(r[two[-1L]])),
    stringsAsFactors = FALSE
  )
}

#' Write the cohort records into the aggregate rows that carry them
#'
#' The carrier row becomes the arm's one aggregate row: its patients and
#' events are the cohort's, it has no condition, and it is marked
#' `.subgroup_method = "joint"`. The fields with one entry per level of the
#' second table are plain columns when every table has two rows, and lists
#' otherwise.
#' @param agd_data The aggregate rows kept (`keep`).
#' @param cohorts `cohorts` of `.subgroup_declare()`.
#' @param kept The input positions of `agd_data`'s rows.
#' @noRd
.joint_cohort_rows <- function(agd_data, cohorts, kept) {
  if (is.null(cohorts)) return(agd_data)
  at <- match(cohorts$carrier, kept)
  agd_data[[".subgroup_method"]] <- NA_character_
  agd_data[[".subgroup_method"]][at] <- "joint"
  agd_data[[".subgroup"]][at] <- NA_character_
  agd_data[[".n"]][at] <- cohorts$N
  agd_data[[".r"]][at] <- cohorts$R
  from <- match(seq_len(nrow(agd_data)), at)
  for (f in grep("^[.]joint_", names(cohorts), value = TRUE)) {
    v <- cohorts[[f]]
    agd_data[[f]] <- if (!is.list(v)) {
      v[from]
    } else if (all(lengths(v) == 1L)) {
      unlist(v)[from]
    } else {
      lapply(from, function(i) if (is.na(i)) NA else v[[i]])
    }
  }
  agd_data
}

#' Aggregate rows that are cohort records of joint arms
#'
#' Data without the column (data of a single-table fit, or built before
#' the joint law existed) read as `"primary"`.
#' @noRd
.joint_rows <- function(agd) {
  m <- agd[[".subgroup_method"]]
  if (is.null(m)) integer(0) else which(m %in% "joint")
}

#' Refuse a joint arm under a likelihood other than the binomial
#'
#' The joint law reads binomial rows with binary patients: the default
#' `agd_likelihood`, and a fit of the binary program on the binomial
#' family.
#' @param likelihoods `.resolve_likelihoods()`, once known.
#' @noRd
.refuse_joint_likelihood <- function(data, agd_likelihood = NULL,
                                     likelihoods = NULL) {
  if (inherits(data, "mlumr_mi_data")) data <- data$imputations[[1L]]
  agd <- if (is.list(data) && is.list(data$agd)) data$agd$data
  k <- .joint_rows(agd)
  if (!length(k)) return(invisible(TRUE))
  arms <- .and_list(unique(.subgroup_arm_label(agd[[".study"]][k],
                                               agd[[".trt"]][k])))
  if (length(agd_likelihood) == 1L &&
        agd_likelihood %in% setdiff(.agd_likelihood_names, "binomial")) {
    stop(sprintf(paste0(
      "`agd_likelihood = \"%s\"` is refused for arm %s, declared ",
      "`subgroup_method = \"joint\"`: the joint law reads binomial rows, ",
      "the default `agd_likelihood = \"binomial\"`."
    ), agd_likelihood, arms), call. = FALSE)
  }
  if (!is.null(likelihoods) &&
        !(identical(likelihoods$family, "binomial") &&
            identical(likelihoods$agd, "binomial"))) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`, and these data are ",
      "fitted as `family = \"%s\"`. The joint law reads binary patients ",
      "and binomial rows; give `subgroup_method = \"primary\"` in set_agd() ",
      "to fit one table and report the others."
    ), arms, likelihoods$family), call. = FALSE)
  }
  invisible(TRUE)
}

#' What the joint law of an arm reads, as one line of `.subgroup_left_out()`
#'
#' With the cells built, the latent correlation of the two table covariates
#' follows: its value, whether it was estimated from patient-level data or
#' supplied, and the standard error of an estimate, whose sampling error
#' mlumr() carries into the fit (`.joint_pooling_nodes()`).
#' @param s The arm's rows of `agd$subgroups`.
#' @param cells `data$joint_cells`, or `NULL` before add_integration().
#' @noRd
.joint_left_out <- function(s, cells = NULL) {
  tables <- unique(s[[".subgroup_table"]][!is.na(s[[".subgroup"]])])
  shown <- vapply(tables, function(t) {
    in_t <- s[[".subgroup_table"]] %in% t
    sprintf("`%s` (%s)", t, paste(s[[".subgroup"]][in_t], collapse = ", "))
  }, character(1))
  line <- sprintf("%s: joint law of tables %s, one cohort%s",
                  .subgroup_arm_label(s[[".study"]][[1L]], s[[".trt"]][[1L]]),
                  paste(shown, collapse = " and "),
                  if (anyNA(s[[".subgroup"]])) {
                    "; the overall row is redundant"
                  } else {
                    ""
                  })
  hit <- Filter(function(cl) {
    identical(cl$study, as.character(s[[".study"]][[1L]])) &&
      identical(cl$trt, as.character(s[[".trt"]][[1L]]))
  }, cells %||% list())
  if (!length(hit)) return(line)
  cl <- hit[[1L]]
  if (identical(cl$cor_source, "independent")) {
    return(sprintf("%s; %s", line, .joint_independence_text(cl)))
  }
  paste0(line, sprintf(
    "; latent correlation of `%s` and `%s` %s, %s%s",
    cl$covs[[1L]], cl$covs[[2L]], format(signif(cl$rho, 4L)),
    if (is.null(cl$scenario)) cl$cor_source else
      paste("scenario", cl$scenario),
    if (is.null(cl$rho_se)) {
      ""
    } else if (is.na(cl$rho_se)) {
      paste0(" (standard error not defined: the estimate rests on very few ",
             "patients; mlumr() fits once at the estimate)")
    } else {
      sprintf(paste0(" (standard error %s; mlumr() fits three nodes of ",
                     "its distribution and pools them)"),
              format(signif(cl$rho_se, 2L)))
    }
  ))
}

#' What a nominal split assumes about the other table
#' @noRd
.joint_independence_text <- function(cl) {
  sprintf(paste0("`%s` and `%s` independent (`categorical(ordered = FALSE)`), ",
                 "every odds ratio between the two tables fixed at 1"),
          cl$covs[[1L]], cl$covs[[2L]])
}

# Cell probabilities ------------------------------------------------------------

#' Log of the integral of a log-concave function
#'
#' `log integral_lo^hi exp(f(x)) dx` for a concave `f`. The integrand is
#' scaled by its maximum, so a small integral keeps its relative precision,
#' and the range is broken where `f` falls by 0.5, 2, 8, 30 and 80 below its
#' maximum on each side (found by bisection: a concave `f` is monotone on
#' each side of its maximum), so that every piece is well scaled whatever
#' the width of the peak; beyond the last break the integrand is below
#' `exp(-80)` of its maximum and is left out. The relative tolerance is
#' `1e-12`, or the rounding of `f` itself when its maximum is far below
#' zero (`64 eps |max f|`): the logarithm is then accurate relative to its
#' size.
#' @param f A vectorized concave function; `lo` and `hi` finite.
#' @param at Further breaks, where `f` has a feature too small to change its
#'   level much.
#' @noRd
.log_concave_integral <- function(f, lo, hi, at = numeric(0)) {
  xm <- stats::optimize(f, c(lo, hi), maximum = TRUE, tol = 1e-14)$maximum
  fm <- f(xm)
  drop_to <- c(0.5, 2, 8, 30, 80)
  level_at <- function(from, t) {
    if (f(from) - fm >= -t) return(from)
    a <- from
    b <- xm
    for (it in 1:100) {
      mid <- (a + b) / 2
      if (mid == a || mid == b) break
      if (f(mid) - fm >= -t) b <- mid else a <- mid
    }
    a
  }
  br <- c(vapply(drop_to, function(t) level_at(lo, t), 0), xm,
          vapply(drop_to, function(t) level_at(hi, t), 0))
  at <- at[at > min(br) & at < max(br)]
  br <- sort(unique(c(br, at)))
  g <- function(x) exp(f(x) - fm)
  # The logarithm carries a rounding error near eps |f|, which bounds the
  # relative accuracy of the integral of a very small integrand.
  tol <- max(1e-12, 64 * .Machine$double.eps * abs(fm))
  tot <- 0
  for (i in seq_len(length(br) - 1L)) {
    it <- stats::integrate(g, br[[i]], br[[i + 1L]], rel.tol = tol,
                           abs.tol = 0, subdivisions = 2000L,
                           stop.on.error = FALSE)
    if (!identical(it$message, "OK")) {
      stop(sprintf("A cell probability could not be integrated: %s.",
                   it$message), call. = FALSE)
    }
    tot <- tot + it$value
  }
  fm + log(tot)
}

#' Log of a bivariate normal orthant probability by one integral
#'
#' `log P(Z1 < h, Z2 < k)` for standard normal scores of correlation `r`, as
#' the integral over `x < h` of `phi(x) Phi((k - r x) / s)`,
#' `s = sqrt((1 - r) (1 + r))`, whose logarithm is concave
#' (`.log_concave_integral()`). The variable is the distance `t = h - x`
#' from the end, and the argument of `Phi` is `(k - r h) / s + (r / s) t`:
#' near a correlation of one that argument is steep in `x`, and written in
#' `t` it does not inherit the rounding of `x`. The step of `Phi` is a
#' feature of the integrand however small its level change, so the range is
#' also broken where that argument is -40, -10, -3, -1, 0, 1, 3, 5, 8, 10
#' and 40. Integrating over the second
#' score instead (`.log_orthant(k, h, r)`) is an independent evaluation.
#' @return One number; `-Inf` for an empty orthant.
#' @noRd
.log_orthant <- function(h, k, r) {
  if (h == -Inf || k == -Inf) return(-Inf)
  if (h == Inf) return(stats::pnorm(k, log.p = TRUE))
  if (k == Inf) return(stats::pnorm(h, log.p = TRUE))
  if (r == 0) return(stats::pnorm(h, log.p = TRUE) + stats::pnorm(k, log.p = TRUE))
  if (abs(r) >= 1) {
    stop("Internal error: an orthant at a latent correlation of one.",
         call. = FALSE)
  }
  s <- sqrt((1 - r) * (1 + r))
  a0 <- (k - r * h) / s
  f <- function(t) {
    stats::dnorm(h - t, log = TRUE) + stats::pnorm(a0 + (r / s) * t,
                                                   log.p = TRUE)
  }
  step <- (c(-40, -10, -3, -1, 0, 1, 3, 5, 8, 10, 40) - a0) * s / r
  .log_concave_integral(f, 0, max(40, h + 40), step)
}

#' A half line of the latent scale as an orthant side
#'
#' `(-Inf, c]` is `Z < c` (sign 1); `[c, Inf)` is `-Z < -c` (sign -1); the
#' whole line is `Z < Inf`.
#' @param z The interval's ends (`.subgroup_latent_z()`).
#' @noRd
.joint_side <- function(z) {
  if (z[[1L]] == -Inf) return(c(sign = 1, at = z[[2L]]))
  if (z[[2L]] == Inf) return(c(sign = -1, at = -z[[1L]]))
  stop("Internal error: a row of a binary split is not a half line.",
       call. = FALSE)
}

#' The cells of a joint arm, in their one order
#'
#' Cell `c` of the `2 L` stands in row `row[c]` of the first table (1 its
#' designated level, 2 its rest) and in level `col[c]` of the second, by row.
#' @return A list: `row`, `col` and `name`, `"11"`, ..., `"10"`, `"01"`, ...,
#'   `"00"`: 1 or 0 for the first table, the level's position for the second,
#'   0 its last.
#' @noRd
.joint_cell_index <- function(L) {
  row <- rep(1:2, each = L)
  col <- rep(seq_len(L), 2L)
  list(row = row, col = col, name = paste0(2L - row, col %% L))
}

#' The cell probabilities of a joint arm
#'
#' Two latent splits: the bivariate normal rectangles of
#' `.levels_cell_pi()` at the latent correlation `rho`. A nominal split,
#' whose group is declared independent of the other covariates, has product
#' cells: the probability of the first table's row times that of the second
#' table's.
#' @param z1,z2 Lists of the rows' latent intervals of each table, `NULL`
#'   for an empty row; read when neither split is nominal.
#' @param log_p1,log_p2 The log probabilities of each table's rows, given
#'   when a split is nominal.
#' @return A list: `log_pi` (`.joint_cell_index()`), `pi`, `abs_dev` and
#'   `log_dev` (the largest disagreements of the checks).
#' @noRd
.joint_cell_pi <- function(z1, z2, rho, log_p1 = NULL, log_p2 = NULL) {
  out <- if (is.null(log_p1)) {
    .levels_cell_pi(z1, z2, rho)
  } else {
    list(log_pi = outer(log_p1, log_p2, `+`), abs_dev = 0, log_dev = 0)
  }
  log_pi <- as.vector(t(out$log_pi))
  names(log_pi) <- .joint_cell_index(ncol(out$log_pi))$name
  list(log_pi = log_pi, pi = exp(log_pi), abs_dev = out$abs_dev,
       log_dev = out$log_dev)
}

# Cells by equal-weight conditional inversion -----------------------------------

#' Gauss Legendre nodes and weights on [-1, 1] (Golub and Welsch)
#' @noRd
.gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- b
  J[cbind(k + 1L, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1L, o]^2)
}

#' `log(Phi(b) - Phi(a))`, from the better conditioned tail
#' @noRd
.log_norm_interval <- function(a, b) {
  out <- numeric(length(a))
  up <- a > 0
  down <- !up & b < 0
  mid <- !up & !down
  if (any(up)) {
    lqa <- stats::pnorm(a[up], lower.tail = FALSE, log.p = TRUE)
    lqb <- stats::pnorm(b[up], lower.tail = FALSE, log.p = TRUE)
    out[up] <- lqa + log1p(-exp(lqb - lqa))
  }
  if (any(down)) {
    lpa <- stats::pnorm(a[down], log.p = TRUE)
    lpb <- stats::pnorm(b[down], log.p = TRUE)
    out[down] <- lpb + log1p(-exp(lpa - lpb))
  }
  if (any(mid)) {
    out[mid] <- log1p(-(stats::pnorm(a[mid]) +
                          stats::pnorm(b[mid], lower.tail = FALSE)))
  }
  out
}

#' Quantiles of a standard normal truncated to `(a, b)`
#'
#' At level `v`, with the arithmetic of the tail the interval lies in: upper
#' tails above zero and lower tails below it, on the log scale, so that an
#' interval far in a tail keeps its precision.
#' @noRd
.trunc_norm_q <- function(v, a, b) {
  out <- numeric(length(v))
  up <- a > 0
  down <- !up & b < 0
  mid <- !up & !down
  if (any(up)) {
    lqa <- stats::pnorm(a[up], lower.tail = FALSE, log.p = TRUE)
    lqb <- stats::pnorm(b[up], lower.tail = FALSE, log.p = TRUE)
    lq <- lqa + log1p(v[up] * expm1(lqb - lqa))
    out[up] <- stats::qnorm(lq, lower.tail = FALSE, log.p = TRUE)
  }
  if (any(down)) {
    lpa <- stats::pnorm(a[down], log.p = TRUE)
    lpb <- stats::pnorm(b[down], log.p = TRUE)
    lp <- lpb + log1p((1 - v[down]) * expm1(lpa - lpb))
    out[down] <- stats::qnorm(lp, log.p = TRUE)
  }
  if (any(mid)) {
    pa <- stats::pnorm(a[mid])
    pb <- stats::pnorm(b[mid])
    qa <- stats::pnorm(a[mid], lower.tail = FALSE)
    qb <- stats::pnorm(b[mid], lower.tail = FALSE)
    p <- pa + v[mid] * (pb - pa)
    q <- qa - v[mid] * (qa - qb)
    out[mid] <- ifelse(p < 0.5, stats::qnorm(p),
                       stats::qnorm(q, lower.tail = FALSE))
  }
  pmin(pmax(out, a), b)
}

#' The first score of a cell by inversion of its conditional distribution
#'
#' In the cell `Z1 in i1, Z2 in i2` the first score has the density
#' `phi(z) g(z) / pi_c`, `g(z) = P(Z2 in i2 | Z1 = z)`, log-concave. Its
#' distribution function is tabulated on a grid of the scores where the
#' density is within `exp(-60)` of its maximum, by Gauss Legendre rules on
#' each segment, splitting a segment until its rule and the rules of its
#' halves agree within `1e-15` of the total (adaptive refinement); the
#' table is monotone. Each level `v` is inverted by bracketed root finding
#' on that integral: the segment holding `v` is the bracket, a Newton step
#' on the exact integral from the segment's start (its derivative is the
#' density) is taken when it stays inside, and a bisection otherwise, until
#' the integral reaches `v` within `1e-13` of the total.
#' @return The scores, with attributes `log_total` (the log of the
#'   integral, the cell's probability), `max_residual` (the largest
#'   remaining error in the distribution function), `bisections` (points
#'   that needed a bisection step) and `segments`.
#' @noRd
.joint_first_scores <- function(v, i1, i2, rho) {
  s <- sqrt((1 - rho) * (1 + rho))
  lf <- function(z) {
    stats::dnorm(z, log = TRUE) +
      .log_norm_interval((i2[[1L]] - rho * z) / s, (i2[[2L]] - rho * z) / s)
  }
  dom <- c(max(i1[[1L]], -45), min(i1[[2L]], 45))
  zm <- stats::optimize(lf, dom, maximum = TRUE, tol = 1e-12)$maximum
  fm <- lf(zm)
  edge <- function(from) {
    if (lf(from) - fm >= -60) return(from)
    lo <- from
    hi <- zm
    for (it in 1:200) {
      mid <- (lo + hi) / 2
      if (lf(mid) - fm >= -60) hi <- mid else lo <- mid
    }
    lo
  }
  za <- edge(dom[[1L]])
  zb <- edge(dom[[2L]])
  gl <- .gauss_legendre(20L)
  rule <- function(a, b) {
    h <- (b - a) / 2
    x <- outer(h, gl$x) + (a + b) / 2
    h * drop(exp(matrix(lf(x), nrow(x)) - fm) %*% gl$w)
  }
  nodes <- sort(unique(c(seq(za, zb, length.out = 65L), zm)))
  for (round in 1:60) {
    a <- nodes[-length(nodes)]
    b <- nodes[-1L]
    m <- (a + b) / 2
    whole <- rule(a, b)
    halves <- rule(a, m) + rule(m, b)
    total <- sum(halves)
    bad <- abs(whole - halves) > 1e-15 * total
    if (!any(bad)) break
    nodes <- sort(c(nodes, m[bad]))
  }
  seg <- halves
  C <- c(0, cumsum(seg))
  total <- C[[length(C)]]
  target <- v * total
  k <- findInterval(target, C, all.inside = TRUE)
  lo <- nodes[k]
  hi <- nodes[k + 1L]
  z <- lo + (target - C[k]) / pmax(seg[k], .Machine$double.xmin) * (hi - lo)
  from <- nodes[k]
  base <- C[k]
  bisected <- logical(length(v))
  resid <- rep(Inf, length(v))
  active <- rep(TRUE, length(v))
  for (it in 1:100) {
    i <- which(active)
    if (!length(i)) break
    r <- base[i] + rule(from[i], z[i]) - target[i]
    resid[i] <- abs(r) / total
    done <- resid[i] <= 1e-13 | (hi[i] - lo[i]) <= 4 * .Machine$double.eps *
      pmax(1, abs(z[i]))
    active[i[done]] <- FALSE
    i <- i[!done]
    r <- r[!done]
    if (!length(i)) break
    hi[i] <- ifelse(r > 0, z[i], hi[i])
    lo[i] <- ifelse(r > 0, lo[i], z[i])
    step <- z[i] - r / exp(lf(z[i]) - fm)
    inside <- is.finite(step) & step > lo[i] & step < hi[i]
    bisected[i[!inside]] <- TRUE
    z[i] <- ifelse(inside, step, (lo[i] + hi[i]) / 2)
  }
  structure(z, log_total = fm + log(total), max_residual = max(resid),
            bisections = sum(bisected), segments = length(nodes) - 1L)
}

#' The points of the cells of a joint arm
#'
#' One grid per arm and integration specification, from the Sobol block of
#' the construction (`.sobol_block()`, `n_int` by the number of
#' covariates; under the ranked construction its coordinates are bin
#' centers and the scores are formed in the canonical order of the
#' covariates, `.construction_order()`, and each other score is read at the
#' midpoint quantiles of its law in the cell, `.cell_conditional_scores()`).
#' In each cell the
#' first table's score is the inverse of its conditional distribution in the
#' cell (`.joint_first_scores()`) at its Sobol coordinate, the second
#' table's score is drawn from its truncated conditional normal given the
#' first (`.trunc_norm_q()`), and the other scores jointly given both, with
#' one conditional Cholesky factor (`.copula_given_factor()`); the
#' covariates are the margins' quantile functions at those scores. Every
#' point weighs `1 / n_int`. When the only covariates are the two table
#' covariates and both are binary, the cells are the four profiles and
#' nothing is integrated. Scores are kept within `[-37, 8.2]`, where the
#' margins' quantile functions are evaluated.
#' @param z1,z2 The latent intervals of each table's rows, in the order of
#'   `.joint_cell_index()`: the first table's are half lines.
#' @param log_pi The cells' log probabilities, an empty cell `-Inf`.
#' @param construction `"ranked"` or `"legacy"`.
#' @return A list: `X` (`[2 L, n_int, n_cov]`, `NA` in an empty cell) and
#'   `inversion` (the largest residual, the bisections, the segments and the
#'   scores kept within the limits).
#' @noRd
.joint_cell_points <- function(z1, z2, log_pi, rho, j, ds, row, cov_names,
                               n_int, copula_cor, levels = NULL,
                               construction = "legacy") {
  n_cov <- length(cov_names)
  X <- array(NA_real_, c(length(log_pi), n_int, n_cov),
             dimnames = list(names(log_pi), NULL, cov_names))
  at <- .joint_cell_index(length(z2))
  info <- list(max_residual = 0, bisections = 0L, segments = 0L, kept = 0L)
  if (!is.null(levels)) {
    for (c in which(is.finite(log_pi))) {
      X[c, , j[[1L]]] <- levels[[1L]][[at$row[[c]]]]
      X[c, , j[[2L]]] <- levels[[2L]][[at$col[[c]]]]
    }
    return(list(X = X, inversion = info))
  }
  # Worked in the construction's order; the covariates are evaluated from
  # the scores restored to their own order.
  o <- .construction_order(cov_names, construction)
  s <- .sobol_block(n_int, cov_names, construction)[, o$to, drop = FALSE]
  jc <- o$back[j]
  given <- if (n_cov > 2L) {
    .copula_given_factor(copula_cor[o$to, o$to, drop = FALSE], jc)
  }
  sd2 <- sqrt((1 - rho) * (1 + rho))
  keep <- function(z, i) {
    lo <- max(i[[1L]], -37)
    hi <- min(i[[2L]], 8.2)
    structure(pmin(pmax(z, lo), hi), kept = sum(z < lo | z > hi))
  }
  for (c in which(is.finite(log_pi))) {
    i1 <- z1[[at$row[[c]]]]
    i2 <- z2[[at$col[[c]]]]
    first <- .joint_first_scores(s[, jc[[1L]]], i1, i2, rho)
    info$max_residual <- max(info$max_residual, attr(first, "max_residual"))
    info$bisections <- info$bisections + attr(first, "bisections")
    info$segments <- info$segments + attr(first, "segments")
    if (abs(attr(first, "log_total") - log_pi[[c]]) > 1e-8) {
      stop(sprintf(paste0("Internal error: the tabulated probability of ",
                          "cell %s departs from its rectangle probability ",
                          "by %.3g on the log scale."), names(log_pi)[[c]],
                   abs(attr(first, "log_total") - log_pi[[c]])),
           call. = FALSE)
    }
    z <- matrix(0, n_int, n_cov)
    score1 <- keep(as.vector(first), i1)
    w <- .trunc_norm_q(s[, jc[[2L]]], (i2[[1L]] - rho * score1) / sd2,
                       (i2[[2L]] - rho * score1) / sd2)
    score2 <- keep(rho * score1 + sd2 * w, i2)
    info$kept <- info$kept + attr(score1, "kept") + attr(score2, "kept")
    z[, jc[[1L]]] <- score1
    z[, jc[[2L]]] <- score2
    if (!is.null(given)) {
      z[, given$rest] <- .copula_given_scores(z[, jc, drop = FALSE],
                                              s[, given$rest, drop = FALSE],
                                              given)
      if (!identical(construction, "legacy")) {
        z[, given$rest] <- .cell_conditional_scores(
          z[, given$rest, drop = FALSE], i1, i2, rho, given, n_int
        )
      }
    }
    u <- stats::pnorm(z[, o$back, drop = FALSE])
    for (i in seq_len(n_cov)) {
      X[c, , i] <- eval_distr(ds[[cov_names[[i]]]], u[, i], row)
    }
  }
  list(X = X, inversion = info)
}

#' The other scores of a cell at the midpoint quantiles of their laws
#'
#' In a cell the other scores are `z_k = B_k (z_1, z_2) + e_k`, `e_k` normal
#' with variance `sd_k^2` (the conditional factor, `.copula_given_factor()`),
#' so the law of `z_k` in the cell is
#' `F_k(t) = E[pnorm((t - B_k (z_1, z_2)) / sd_k) | cell]`. The expectation
#' is the mean over `M = max(4096, 4 n_int)` pairs of the cell built as its
#' points are (the first score by inversion, the second from its truncated
#' law given the first) from the centered block of `M` points; the integrand
#' is smooth, so this mean is accurate far below `1 / (2 n_int)`. Each score
#' is then read at `F_k^-1((r - 1/2) / n_int)` in the order of its ranks
#' (`.midpoint_scores()`). A score with `sd_k` below `1e-8`, a function of
#' the two table scores, is kept.
#' @param zr The other scores of the cell's points, one column each.
#' @noRd
.cell_conditional_scores <- function(zr, i1, i2, rho, given, n_int) {
  m <- max(4096L, 4L * n_int)
  ref <- .sobol_block(m, c("a", "b"), "ranked")
  sd2 <- sqrt((1 - rho) * (1 + rho))
  r1 <- pmin(pmax(as.vector(.joint_first_scores(ref[, 1L], i1, i2, rho)),
                  max(i1[[1L]], -37)), min(i1[[2L]], 8.2))
  w2 <- .trunc_norm_q(ref[, 2L], (i2[[1L]] - rho * r1) / sd2,
                      (i2[[2L]] - rho * r1) / sd2)
  y <- cbind(r1, rho * r1 + sd2 * w2) %*% t(given$B)
  sd_e <- sqrt(colSums(given$L^2))
  for (k in seq_len(ncol(zr))) {
    if (sd_e[[k]] < 1e-8) next
    zr[, k] <- .midpoint_scores(zr[, k], y[, k], rep(1 / m, m), sd_e[[k]])
  }
  zr
}

#' The cells of one joint arm under its study's integration specification
#'
#' Refuses a study integrated under `cor_mapping = "legacy"` (the joint law
#' reads the latent correlation of the exact maps), a study whose matrix was
#' repaired (`cor_repair = "regularize"`), and a pair of table covariates at
#' a bound of the latent correlation. The latent correlation is estimated
#' from patient-level data by the exact maps or supplied in `cor`; the
#' independence taken by default when a study has neither is refused.
#' @param agd The aggregate rows; `k` the cohort record's row.
#' @param st The study's integration specification.
#' @return A list: the arm (`row`, `study`, `trt`, `arm`), the table
#'   covariates `covs` and their positions `j`, `rho`, `cor_source`
#'   (`"estimated"`, `"supplied"`, `"scenario"` for the correlation of a
#'   sensitivity scenario, which the analyst did not supply for the fit, or
#'   `"node"` for a node of the pooling over an estimated correlation,
#'   `.joint_node_data()`), `node` (that node, `NULL` otherwise),
#'   `scenario` (that scenario's name, `NULL` otherwise), the
#'   latent intervals `z` (one per row of each table), `log_pi`,
#'   `pi`, `pi_check`, `q` and `jbar` (`.joint_reported_shares()`), `X`,
#'   `n_int`, `profiles` and `inversion`; `.attach_joint_cells()` adds
#'   `rho_se` for an estimated correlation.
#' @noRd
.joint_cells <- function(agd, k, st, cov_names, n_int,
                         construction = "legacy", covariates = cov_names) {
  label <- .subgroup_arm_label(agd[[".study"]][[k]], agd[[".trt"]][[k]])
  # A declared categorical group is one dimension of the cells, its level
  # code (`cov_names` holds the dimensions, `covariates` the model's
  # covariates), expanded to its indicators once the points are drawn. The
  # rows of a table on an ordered group are bands of its latent score; those
  # of a table on a nominal group are sets of its levels.
  groups <- .spec_groups(st)
  row <- as.list(agd[k, , drop = FALSE])
  conds <- list(c(agd[[".joint_level1"]][[k]], agd[[".joint_rest1"]][[k]]),
                c(agd[[".joint_level2"]][[k]], agd[[".joint_rest2"]][[k]]))
  ivs <- lapply(conds, function(x) {
    lapply(x, function(text) {
      .categorical_condition(.subgroup_interval(text), groups, sprintf(
        "Arm %s, declared `subgroup_method = \"joint\"`: `%s`", label, text
      ))
    })
  })
  covs <- vapply(ivs, function(x) x[[1L]]$cov, "")
  if (covs[[1L]] == covs[[2L]]) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`, and both of its ",
      "tables split the categorical group `%s`. The joint law takes two ",
      "tables of two covariates; give `subgroup_method = \"primary\"`."
    ), label, covs[[1L]]), call. = FALSE)
  }
  arm <- list(row = k, study = as.character(agd[[".study"]][[k]]),
              trt = as.character(agd[[".trt"]][[k]]),
              arm = if (!is.null(agd[[".arm"]])) agd[[".arm"]][[k]] else
                NA_integer_,
              covs = covs, j = match(covs, covariates))
  h <- c(agd[[".n"]][[k]], agd[[".joint_a"]][[k]], agd[[".joint_b"]][[k]])
  if (any(covs %in% .nominal_groups(groups))) {
    return(c(arm, .joint_nominal_cells(ivs, conds, covs, st, row, cov_names,
                                       n_int, construction, groups,
                                       covariates, h, label)))
  }
  why <- if (!identical(st$cor_mapping, "exact")) {
    sprintf("its study %s was integrated with `cor_mapping = \"legacy\"`",
            st$study)
  } else if (.spec_repaired(st)) {
    sprintf(paste0("the latent correlation matrix of its study %s was ",
                   "repaired (`cor_repair = \"regularize\"`)"), st$study)
  }
  if (!is.null(why)) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`, and %s. The cell ",
      "probabilities of the joint law rest on the latent correlation of the ",
      "two table covariates estimated by the exact maps, and are refused on ",
      "a repaired or legacy matrix. Integrate with `cor_mapping = \"exact\"` ",
      "and `cor_repair = \"none\"`, or give `subgroup_method = \"primary\"`."
    ), label, why), call. = FALSE)
  }
  if (identical(st$cor_source, "identity")) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`, and its study %s ",
      "has no patient-level data to estimate the latent correlation of its ",
      "table covariates from, and no `cor` was given: the covariates would ",
      "be taken as independent by default. The joint law is sensitive to ",
      "that correlation, so it must be estimated or chosen: give it in ",
      "`add_integration(cor = ...)`, an identity matrix to assume ",
      "independence, or give `subgroup_method = \"primary\"`."
    ), label, st$study), call. = FALSE)
  }
  origin <- if (!is.null(st$joint_node)) {
    "node"
  } else if (!is.null(st$scenario)) {
    "scenario"
  } else if (identical(st$cor_source, "user")) {
    "supplied"
  } else {
    "estimated"
  }
  j <- match(covs, cov_names)
  rho <- st$copula_cor[j[[1L]], j[[2L]]]
  if (abs(rho) >= 1) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`, and the latent ",
      "correlation of `%s` and `%s` in its study %s is at a bound (%s). The ",
      "cells of the joint law need a correlation inside (-1, 1); give ",
      "`subgroup_method = \"primary\"`."
    ), label, covs[[1L]], covs[[2L]], st$study, .fmt_cut(rho)), call. = FALSE)
  }
  z <- lapply(seq_along(ivs), function(t) {
    d <- st$ds[[covs[[t]]]]
    lapply(ivs[[t]], .subgroup_latent_z, d = d, row = row)
  })
  pi <- .joint_cell_pi(z[[1L]], z[[2L]], rho)
  binary <- vapply(seq_along(covs), function(t) {
    type <- do.call(get_distribution_type,
                    c(stats::setNames(list(st$ds[[covs[[t]]]]), covs[[t]]),
                      list(data = row)))
    identical(unname(type), "binary") && ivs[[t]][[1L]]$equality &&
      ivs[[t]][[2L]]$equality
  }, logical(1))
  levels <- if (length(cov_names) == 2L && all(binary)) {
    lapply(ivs, function(x) list(x[[1L]]$lo, x[[2L]]$lo))
  }
  pts <- .joint_cell_points(z[[1L]], z[[2L]], pi$log_pi, rho, j, st$ds, row,
                            cov_names, n_int, st$copula_cor, levels,
                            construction)
  .check_joint_points(pts$X, ivs, label)
  shares <- .joint_reported_shares(pi$log_pi, h)
  c(arm, list(
    rho = rho, cor_source = origin, scenario = st$scenario,
    node = st$joint_node, z = z, log_pi = pi$log_pi, pi = pi$pi,
    pi_check = c(abs_dev = pi$abs_dev, log_dev = pi$log_dev),
    q = shares$q, jbar = shares$jbar,
    X = .expand_points(pts$X, groups, covariates), n_int = n_int,
    profiles = !is.null(levels), inversion = pts$inversion
  ))
}

#' The cells of a joint arm with a nominal split
#'
#' A group declared `categorical(ordered = FALSE)` is independent of the
#' other covariates, so its split has no latent score and no latent
#' correlation with the other split: every odds ratio between the two tables
#' is one. A cell's probability is the product of its two rows'
#' (`.joint_cell_pi()`), and its points are those of the other table's row
#' (`.subgroup_row_uniforms()`), the same in every level of the nominal
#' table, with the nominal group's level drawn from its declared masses
#' over the row's set of levels (`.nominal_set_uniforms()`). When both
#' splits are nominal the points of the other covariates are those of an
#' ordinary row.
#' @param ivs,conds The conditions of each table's rows, parsed and as text.
#' @return The fields of `.joint_cells()` after the arm's own; `rho` is
#'   `NA` and `cor_source` `"independent"`; `z` is `NULL` at a nominal
#'   table, whose rows' sets of level codes are in `codes`.
#' @noRd
.joint_nominal_cells <- function(ivs, conds, covs, st, row, cov_names, n_int,
                                 construction, groups, covariates, h, label) {
  nominal <- covs %in% .nominal_groups(groups)
  masses <- lapply(covs, function(v) {
    if (!isTRUE(groups[[v]]$ordered) && !is.null(groups[[v]])) {
      d <- st$ds[[v]]
      .categorical_masses(eval_distr_arg(d$args$prob, row, d$envir),
                          groups[[v]]$reference)
    }
  })
  z <- lapply(1:2, function(t) {
    if (nominal[[t]]) return(NULL)
    lapply(ivs[[t]], .subgroup_latent_z, d = st$ds[[covs[[t]]]], row = row)
  })
  codes <- lapply(1:2, function(t) {
    if (nominal[[t]]) lapply(ivs[[t]], `[[`, "codes")
  })
  log_p <- lapply(1:2, function(t) {
    if (nominal[[t]]) {
      return(vapply(codes[[t]], function(s) log(sum(masses[[t]][s + 1L])), 0))
    }
    vapply(z[[t]], function(i) {
      if (is.null(i)) -Inf else .log_norm_interval(i[[1L]], i[[2L]])
    }, 0)
  })
  pi <- .joint_cell_pi(log_p1 = log_p[[1L]], log_p2 = log_p[[2L]])
  at <- .joint_cell_index(length(ivs[[2L]]))
  # The uniforms of the points of each row of the latent split; one ordinary
  # set when both splits are nominal.
  latent <- which(!nominal)
  base <- if (length(latent)) {
    lapply(seq_along(ivs[[latent]]), function(i) {
      if (log_p[[latent]][[i]] == -Inf) return(NULL)
      .subgroup_row_uniforms(conds[[latent]][[i]], row, st$ds, cov_names,
                             n_int, st$copula_cor,
                             sprintf("Arm %s", label), construction, groups)
    })
  } else {
    list(.generate_copula_uniforms(n_int, length(cov_names), st$copula_cor,
                                   cov_names, construction))
  }
  X <- array(NA_real_, c(length(at$row), n_int, length(cov_names)),
             dimnames = list(at$name, NULL, cov_names))
  for (c in which(is.finite(pi$log_pi))) {
    in_row <- c(at$row[[c]], at$col[[c]])
    u <- base[[if (length(latent)) in_row[[latent]] else 1L]]
    for (t in which(nominal)) {
      v <- match(covs[[t]], cov_names)
      u[, v] <- .nominal_set_uniforms(u[, v], masses[[t]],
                                      codes[[t]][[in_row[[t]]]], label)
    }
    for (v in seq_along(cov_names)) {
      X[c, , v] <- eval_distr(st$ds[[cov_names[[v]]]], as.vector(u[, v]), row)
    }
  }
  .check_joint_points(X, ivs, label)
  shares <- .joint_reported_shares(pi$log_pi, h)
  list(rho = NA_real_, cor_source = "independent", scenario = NULL,
       node = NULL, z = z, codes = codes, log_pi = pi$log_pi, pi = pi$pi,
       pi_check = c(abs_dev = 0, log_dev = 0), q = shares$q,
       jbar = shares$jbar, X = .expand_points(X, groups, covariates),
       n_int = n_int, profiles = FALSE, inversion = NULL)
}

#' Every point of a cell meets the conditions of its two rows
#'
#' By construction; a failure is an internal error.
#' @noRd
.check_joint_points <- function(X, ivs, label) {
  at <- .joint_cell_index(length(ivs[[2L]]))
  for (c in which(!is.na(X[, 1L, 1L]))) {
    for (t in 1:2) {
      iv <- ivs[[t]][[if (t == 1L) at$row[[c]] else at$col[[c]]]]
      x <- X[c, , iv$cov]
      ok <- if (isTRUE(iv$nominal)) x %in% iv$codes else
        .subgroup_in_interval(x, iv)
      if (!all(ok)) {
        stop(sprintf(paste0("Internal error: points of cell %s of arm %s ",
                            "break the condition on `%s`."),
                     dimnames(X)[[1L]][[c]], label, iv$cov), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' Build the cells of every joint arm from the stored specifications
#'
#' Called where the integration points are drawn or drawn again, so that
#' the cells always belong to the points and the specification stored.
#' @param data An `mlumr_data` object.
#' @param specs Its integration specifications.
#' @return `data`, with `joint_cells`: a list named by the cohort record's
#'   row, `NULL` without joint arms; and `integration_specs`, where a study
#'   whose latent correlation of a joint arm's pair was estimated from
#'   patient-level data holds its standard error in `latent_se`, named by
#'   the pair (`"a\rb"`); `NA`, with a warning, where it is not defined
#'   (`.joint_latent_se()`).
#' @noRd
.attach_joint_cells <- function(data, specs = data$integration_specs) {
  agd <- data$agd$data
  rows <- .joint_rows(agd)
  if (!length(rows)) return(data)
  cells <- vector("list", length(rows))
  for (i in seq_along(rows)) {
    k <- rows[[i]]
    s <- which(vapply(specs$studies, function(st) k %in% st$rows, logical(1)))
    st <- specs$studies[[s]]
    out <- .joint_cells(agd, k, st, .spec_draw_names(st, data$covariates),
                        specs$n_int, .spec_construction(specs),
                        covariates = data$covariates)
    if (out$cor_source == "estimated") {
      out$rho_se <- .joint_latent_se(data, st, out$covs, agd[k, , drop = FALSE])
      if (is.na(out$rho_se)) {
        warning(sprintf(paste0(
          "Arm %s: the standard error of the latent correlation of `%s` and ",
          "`%s` (%s) is not defined. Its jackknife recomputes the estimate ",
          "without each group of patients, and without some group there is ",
          "none: a level of the discrete covariate is held by one patient, ",
          "or the correlation reaches a bound of its attainable interval. ",
          "The estimate rests on very few patients; the cells are built at ",
          "it, and the standard error is stored as NA."
        ), .subgroup_arm_label(agd[[".study"]][[k]], agd[[".trt"]][[k]]),
        out$covs[[1L]], out$covs[[2L]], format(signif(out$rho, 4L))),
        call. = FALSE)
      }
      key <- paste(out$covs, collapse = "\r")
      specs$studies[[s]]$latent_se[[key]] <- out$rho_se
    }
    cells[[i]] <- out
  }
  names(cells) <- as.character(rows)
  data$joint_cells <- cells
  data$integration_specs <- specs
  data
}

# The standard error of the latent correlation ---------------------------------

#' Standard error of the latent correlation of a pair from patient-level data
#'
#' For the pair of table covariates of a joint arm whose latent correlation
#' `add_integration()` estimated from patient-level data, in each source
#' that estimated it, then over the sources on the scale on which
#' `.ipd_latent()` pools the estimate, with its weights (their complete
#' rows, `sqrt(sum (w se)^2) / sum w`):
#'
#' * two discrete margins: the delta method through the exact map. The
#'   estimate is a function `g(p)` of the source's joint table of relative
#'   frequencies (its correlation on the scale of the estimate, inverted at
#'   its own margins), so its variance is
#'   `(sum p g_c^2 - (sum p g_c)^2) / n` with `g_c` the derivative in cell
#'   `c` (the influence function of the estimate);
#' * two continuous margins: the sample correlations are pooled and mapped
#'   once by the closed form `rho = 2 sin(pi rbar / 6)` (Spearman's) or
#'   `rho = rbar` (Pearson's), so the standard errors of the correlations,
#'   from the variance of Fisher's z (`1.06 / (n - 3)` for Spearman's,
#'   `1 / (n - 3)` for Pearson's), are pooled and multiplied by the
#'   derivative of the map at the pooled `rbar`;
#' * one of each: a jackknife over 50 groups of patients, dealt to the
#'   groups in order of the discrete covariate and, within each level, in
#'   a fixed random permutation of the ranks of the continuous one, so that
#'   each group holds a near equal share of each level and the groups do
#'   not depend on the order of the rows, the estimate
#'   recomputed with its margins. It is `NA` when a group's replicate has no estimate (a
#'   level held by one patient, or a correlation at a bound of its
#'   attainable interval): leaving such a group out would drop the patients
#'   the estimate rests on most and understate its error.
#' @param st The study's integration specification (`cor_adjust` is the
#'   scale).
#' @param covs The two covariates; `row` the cohort record, read by the
#'   distributions.
#' @return One number, `NA` when the jackknife of a source has no value.
#' @noRd
.joint_latent_se <- function(data, st, covs, row) {
  scale <- st$cor_adjust %||% "spearman"
  # The dimensions the correlation was estimated over: each ordered group by
  # its level code, the nominal groups set aside.
  groups <- .spec_groups(st)
  sources <- .ipd_cor_sources(
    .categorical_ipd(data$ipd$data, groups),
    setdiff(.spec_draw_names(st, data$covariates), .nominal_groups(groups)),
    .is_network_data(data)
  )
  types <- vapply(covs, function(cv) {
    unname(do.call(get_distribution_type,
                   c(stats::setNames(list(st$ds[[cv]]), cv),
                     list(data = as.list(row)))))
  }, "")
  discrete <- types != "continuous"
  gaussian <- vapply(covs, function(cv) {
    identical(st$ds[[cv]]$qfun_name, "qnorm")
  }, logical(1))
  # Two continuous margins: `.ipd_latent()` pools the sample correlations
  # and maps the pooled value, so their standard errors are pooled on the
  # correlation scale and mapped by the derivative at the pooled value.
  closed <- !any(discrete)
  se <- r <- w <- numeric(0)
  for (src in sources) {
    x <- src$x[[covs[[1L]]]]
    y <- src$x[[covs[[2L]]]]
    if (length(unique(x)) < 2L || length(unique(y)) < 2L) next
    if (closed) {
      r <- c(r, stats::cor(x, y, method = scale))
      se <- c(se, .cor_se(r[[length(r)]], length(x), scale))
    } else {
      se <- c(se, .latent_se_one(x, y, discrete, gaussian, scale))
    }
    w <- c(w, src$n)
  }
  pooled <- sqrt(sum((w * se)^2)) / sum(w)
  if (closed) pooled <- .closed_form_slope(sum(w * r) / sum(w), scale) * pooled
  pooled
}

#' Standard error of a sample correlation of two continuous covariates
#'
#' On its own scale, from the variance of Fisher's z: `1.06 / (n - 3)` for
#' Spearman's and `1 / (n - 3)` for Pearson's.
#' @noRd
.cor_se <- function(r, n, scale) {
  (1 - r^2) * sqrt((if (scale == "spearman") 1.06 else 1) / (n - 3))
}

#' Derivative of the closed form of two continuous margins
#'
#' `d/dr 2 sin(pi r / 6) = pi / 3 cos(pi r / 6)` for Spearman's; 1 for
#' Pearson's (`.invert_pair()`).
#' @noRd
.closed_form_slope <- function(r, scale) {
  if (scale == "spearman") pi / 3 * cos(pi * r / 6) else 1
}

#' The latent correlation of two covariates in one source
#'
#' As `.ipd_latent()` estimates it: the sample correlation on `scale`,
#' inverted at the source's margins. `NA` where `.ipd_latent()` has no
#' estimate: a constant covariate, or a correlation at a bound of its
#' attainable interval.
#' @noRd
.latent_estimate_one <- function(x, y, discrete, gaussian, scale) {
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
  margin <- function(v, d, g) {
    if (!d) return(.copula_margin(continuous = TRUE, gaussian = g))
    lv <- sort(unique(v))
    .copula_margin(lv, tabulate(match(v, lv), length(lv)) / length(v))
  }
  r <- stats::cor(x, y, method = scale)
  .invert_pair(r, margin(x, discrete[[1L]], gaussian[[1L]]),
               margin(y, discrete[[2L]], gaussian[[2L]]), scale)$rho
}

#' The standard error of `.latent_estimate_one()` (see `.joint_latent_se()`)
#' @noRd
.latent_se_one <- function(x, y, discrete, gaussian, scale) {
  n <- length(x)
  if (all(discrete)) {
    sx <- sort(unique(x))
    sy <- sort(unique(y))
    p <- table(factor(x, sx), factor(y, sy)) / n
    g <- function(p) {
      p <- p / sum(p)
      m1 <- .copula_margin(sx, rowSums(p))
      m2 <- .copula_margin(sy, colSums(p))
      .invert_pair(.table_cor(p, sx, sy, scale), m1, m2, scale)$rho
    }
    h <- 1e-6
    d <- vapply(seq_along(p), function(c) {
      up <- p
      up[c] <- up[c] + h
      if (p[c] > h) {
        down <- p
        down[c] <- down[c] - h
        (g(up) - g(down)) / (2 * h)
      } else {
        (g(up) - g(p)) / h
      }
    }, numeric(1))
    pv <- as.vector(p)
    return(sqrt(max(sum(pv * d^2) - sum(pv * d)^2, 0) / n))
  }
  if (!any(discrete)) {
    r <- stats::cor(x, y, method = scale)
    return(.closed_form_slope(r, scale) * .cor_se(r, n, scale))
  }
  # The grouped jackknife is not the delta method; against 500 simulated
  # data sets at a latent 0.4 its mean over the sampling SD of the estimate
  # was 0.989 at 100 patients and 0.988 at 1,000.
  # The patients are dealt to the groups in order of the discrete covariate,
  # so that every group holds a near equal share of each level and no
  # replicate loses a level that two or more patients hold. Within a level
  # the order is a fixed random permutation of the ranks of the continuous
  # covariate (its own seed, the global stream untouched), so the groups do
  # not depend on the order of the rows. Dealt in the order of the rows,
  # rows sorted by the continuous covariate balanced it over the groups too
  # and shrank the error toward zero; a permutation of row positions would
  # leave one row order that does the same.
  G <- min(n, 50L)
  groups <- integer(n)
  cont <- if (discrete[[1L]]) y else x
  shuffle <- .with_local_seed(2026L, sample.int(n))
  groups[order(if (discrete[[1L]]) x else y,
               shuffle[rank(cont, ties.method = "first")])] <-
    (seq_len(n) - 1L) %% G
  est <- vapply(seq_len(G) - 1L, function(gi) {
    keep <- groups != gi
    .latent_estimate_one(x[keep], y[keep], discrete, gaussian, scale)
  }, numeric(1))
  # A replicate without an estimate leaves the jackknife undefined: leaving
  # its group out would drop the patients the estimate rests on most.
  if (anyNA(est)) return(NA_real_)
  sqrt((G - 1) / G * sum((est - mean(est))^2))
}

# The two mixtures of the cells ---------------------------------------------------

#' The reported cohort's shares of the cells
#'
#' `q = E_pi(X | h) / N`: the expected cell counts of a cohort of `N`
#' patients with `a` in the designated level of the first table and `b` in
#' the listed levels of the second, under the cell probabilities, from the
#' normalized summands of `Z(pi, h)`. For two tables of two rows
#' `q = (jbar, a - jbar, b - jbar, N - a - b + jbar) / N`; with more levels
#' `.levels_reported_shares()`. It reproduces every patient margin and does
#' not read the outcomes.
#' @param h The patient margins `(N, a, b)`.
#' @return A list: `q` and `jbar`, the expected counts of the designated row
#'   of the first table over the listed levels of the second.
#' @noRd
.joint_reported_shares <- function(log_pi, h) {
  N <- h[[1L]]
  a <- h[[2L]]
  b <- h[-(1:2)]
  L <- length(b) + 1L
  if (L == 2L) {
    jbar <- .joint_log_z(log_pi, N, a, b, moment = TRUE)[["mean_j"]]
    q <- c(jbar, a - jbar, b - jbar, N - a - b + jbar) / N
  } else {
    q <- as.vector(t(.levels_reported_shares(
      matrix(log_pi, 2L, L, byrow = TRUE), c(h, N - sum(b))
    )))
    jbar <- q[seq_len(L - 1L)] * N
  }
  names(q) <- .joint_cell_index(L)$name
  list(q = q, jbar = jbar)
}

#' Cell masses of one of the two mixtures of a joint arm
#'
#' `"declared"`: the arm's distribution in add_integration(), the cells at
#' their probabilities `pi`. `"reported"`: the reported cohort given its
#' patient margins, the cells at `q`. The two differ whenever the reported
#' shares differ from the declared ones, and are never mixed.
#' @param cells One element of `data$joint_cells`.
#' @noRd
.joint_cell_masses <- function(cells, mixture = c("declared", "reported")) {
  mixture <- match.arg(mixture)
  if (mixture == "declared") cells$pi / sum(cells$pi) else cells$q
}

#' The points and weights of a mixture of cells
#'
#' Every point weighs its cell's mass over `n_int`. With `table` and
#' `level`, the mixture of the cells of one reported subgroup, the masses
#' renormalized within it.
#' @param table 1 or 2; `level` the position of the subgroup's row in that
#'   table, 1 the designated one.
#' @return A list: `X` (`[n, n_cov]`) and `w` (summing to one).
#' @noRd
.joint_mixture <- function(cells, mixture = c("declared", "reported"),
                           table = NULL, level = 1L) {
  m <- .joint_cell_masses(cells, mixture)
  if (!is.null(table)) {
    at <- .joint_cell_index(length(m) / 2L)
    m[at[[table]] != level] <- 0
    m <- m / sum(m)
  }
  use <- which(m > 0)
  n_int <- cells$n_int
  X <- do.call(rbind, lapply(use, function(c) {
    matrix(cells$X[c, , ], n_int, dim(cells$X)[[3L]],
           dimnames = list(NULL, dimnames(cells$X)[[3L]]))
  }))
  list(X = X, w = rep(m[use] / n_int, each = n_int))
}

# The R law -------------------------------------------------------------------------

#' `log Z(w, (t, a, b))`, one sum over the free count
#'
#' `Z = sum_j prod_c w_c^x_c / x_c!` over `x = (j, a - j, b - j,
#' t - a - b + j)`, cells 11, 10, 01, 00, from the log weights `logw`. A
#' count of zero in a cell of weight zero contributes one. `-Inf` when no
#' table has the margins or every one has a zero weight.
#' @param moment Also return `mean_j`, the mean of `j` under the normalized
#'   summands.
#' @noRd
.joint_log_z <- function(logw, t, a, b, moment = FALSE) {
  lo <- max(0, a + b - t)
  hi <- min(a, b)
  if (lo > hi) {
    return(if (moment) c(log_z = -Inf, mean_j = NaN) else -Inf)
  }
  j <- lo:hi
  x <- cbind(j, a - j, b - j, t - a - b + j)
  term <- -rowSums(lfactorial(x))
  for (c in 1:4) {
    term <- term + ifelse(x[, c] == 0, 0, x[, c] * logw[[c]])
  }
  m <- max(term)
  if (m == -Inf) {
    return(if (moment) c(log_z = -Inf, mean_j = NaN) else -Inf)
  }
  e <- exp(term - m)
  log_z <- m + log(sum(e))
  if (!moment) return(log_z)
  c(log_z = log_z, mean_j = sum(j * e) / sum(e))
}

#' The joint law of one cohort's event margins
#'
#' `log P(r | h) = log Z(pi u, r) + log Z(pi (1 - u), h - r) - log Z(pi, h)`
#' (`.joint_log_z()`), cells 11, 10, 01, 00. This is the R mirror the Stan
#' program is held to. It depends on `pi` only through the log odds ratio
#' `lambda = log(pi_11 pi_00 / (pi_10 pi_01))`; its derivative in `lambda`
#' at fixed `u`, `E_{pi u, r}(J) + E_{pi (1 - u), h - r}(J) - E_{pi, h}(J)`,
#' `J` the count of cell 11, is returned with `score = TRUE` as a
#' diagnostic.
#' @param u The cell risks.
#' @param log_pi The cells' log probabilities (`-Inf` for an empty cell).
#' @param log_u,log_v The logs of the cell risks and of their complements,
#'   `log(u)` and `log1p(-u)` by default; given from the link's log scale
#'   they keep the precision of a risk near zero or one, as the Stan
#'   program does.
#' @param h The patient margins `(N, a, b)`; `r` the event margins
#'   `(R, r_a, r_b)`.
#' @return `log P(r | h)`; with `score`, the attribute `score`.
#' @noRd
.joint_log_law <- function(u, log_pi, h, r, score = FALSE, log_u = log(u),
                           log_v = log1p(-u)) {
  if (length(u) != 4L || anyNA(u) || any(u < 0 | u > 1)) {
    stop("Internal error: four cell risks in [0, 1] are needed.",
         call. = FALSE)
  }
  ev <- .joint_log_z(log_pi + log_u, r[[1L]], r[[2L]], r[[3L]], TRUE)
  non <- .joint_log_z(log_pi + log_v, h[[1L]] - r[[1L]],
                      h[[2L]] - r[[2L]], h[[3L]] - r[[3L]], TRUE)
  den <- .joint_log_z(log_pi, h[[1L]], h[[2L]], h[[3L]], TRUE)
  if (den[["log_z"]] == -Inf) {
    stop("Internal error: the patient margins are impossible under the ",
         "cell probabilities.", call. = FALSE)
  }
  out <- ev[["log_z"]] + non[["log_z"]] - den[["log_z"]]
  if (score) {
    attr(out, "score") <- if (out == -Inf) NaN else
      ev[["mean_j"]] + non[["mean_j"]] - den[["mean_j"]]
  }
  out
}

#' Refuse a reported subgroup the declared distribution gives no patients
#'
#' A row of probability zero holds no patients of the cells of the joint
#' law, so a row of a joint arm that reports patients there is refused; one
#' that reports none is a structural zero.
#' @noRd
.check_joint_zero_rows <- function(P, n, st, table, cov, label) {
  bad <- which(P == 0 & n > 0)
  if (!length(bad)) return(invisible(TRUE))
  i <- bad[[1L]]
  stop(sprintf(paste0(
    "In arm %s, row `%s` of table `%s` reports %s patients, and the arm's ",
    "distribution of `%s` in add_integration() gives that row probability ",
    "zero. The joint law (`subgroup_method = \"joint\"`) reads the cells of ",
    "the two tables under that distribution and cannot place a positive ",
    "subgroup in cells of probability zero. Check the declared summaries ",
    "and the distr() of `%s`, or give `subgroup_method = \"primary\"`."
  ), label, st[[".subgroup"]][[i]], table, .fmt_cut(n[[i]]), cov, cov),
  call. = FALSE)
}

# Identification of a joint arm -------------------------------------------------

#' The expected-margin profiles of the joint arms
#'
#' A joint cohort reports `L + 1` free outcome margins, `L` the levels of its
#' second table: its events overall, in the designated level of the first
#' table and in the `L - 1` listed levels of the second. Identification
#' reads it as as many profiles, the mean covariates of the patients each
#' margin counts under the reported cohort's mixture of cells
#' (`.joint_mixture()`), and never as `2 L` observed cells. In the rows of
#' the identification design the cohort record keeps its place and its
#' overall profile, and the margins of the levels follow every aggregate
#' row, in the order of the records.
#' @param data An `mlumr_data` object; with joint arms, refused before
#'   add_integration() has built their cells (`joint_cells`), as the rows of
#'   a subgroup table are (`.agd_declared_means()`).
#' @return `NULL` without joint arms; else a list: `rows` (the records),
#'   `src` (the aggregate row of each added row), `overall` and `levels`
#'   (profile matrices), `key_overall` and `key_levels` (the keys of their
#'   point sets, `.profile_share_key()`), and `text` (the added rows named
#'   for messages).
#' @noRd
.joint_design_rows <- function(data) {
  agd <- data$agd$data
  rows <- .joint_rows(agd)
  if (!length(rows)) return(NULL)
  if (is.null(data$joint_cells)) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"`: identification ",
      "reads its cohort as the profiles of its outcome margins, the mean ",
      "covariates of the patients each margin counts under the joint law ",
      "of its two tables, which add_integration() builds from the arm's ",
      "distribution. Run add_integration() first."
    ), .subgroup_arm_label(agd[[".study"]][[rows[[1L]]]],
                           agd[[".trt"]][[rows[[1L]]]])), call. = FALSE)
  }
  covs <- data$covariates
  mean_of <- function(m) colSums(m$w * m$X[, covs, drop = FALSE])
  key_of <- function(m) .profile_share_key(m$X[, covs, drop = FALSE], m$w)
  # The added margins of each arm: one, and one per listed level.
  added <- 1L + lengths(lapply(rows, function(k) agd[[".joint_b"]][[k]]))
  first <- cumsum(c(0L, added))
  out <- list(rows = rows, src = rep(rows, times = added),
              overall = matrix(NA_real_, length(rows), length(covs),
                               dimnames = list(NULL, covs)),
              levels = matrix(NA_real_, sum(added), length(covs),
                              dimnames = list(NULL, covs)),
              key_overall = character(length(rows)),
              key_levels = character(sum(added)),
              text = character(sum(added)))
  label <- .agd_row_text(agd, rows)
  for (i in seq_along(rows)) {
    k <- rows[[i]]
    cl <- data$joint_cells[[as.character(k)]]
    all <- .joint_mixture(cl, "reported")
    out$overall[i, ] <- mean_of(all)
    out$key_overall[[i]] <- key_of(all)
    margin <- c(agd[[".joint_level1"]][[k]], agd[[".joint_level2"]][[k]])
    for (t in seq_along(margin)) {
      m <- if (t == 1L) .joint_mixture(cl, "reported", table = 1L) else
        .joint_mixture(cl, "reported", table = 2L, level = t - 1L)
      j <- first[[i]] + t
      out$levels[j, ] <- mean_of(m)
      out$key_levels[[j]] <- paste0(key_of(m), "\r\rjoint level ", t)
      out$text[[j]] <- sprintf("%s, margin `%s`", label[[i]], margin[[t]])
    }
  }
  out
}

#' Profiles of the aggregate rows with the margins of the joint arms
#'
#' `x` holds one row per aggregate row and one column per covariate, in the
#' order of the model; the rows of joint arms take their
#' overall profile and the profiles of their designated levels follow
#' (`.joint_design_rows()`). Without joint arms `x` is returned as it is.
#' @noRd
.joint_expand_profiles <- function(x, data, jr = .joint_design_rows(data)) {
  if (is.null(jr)) return(x)
  x[jr$rows, ] <- jr$overall
  levels <- jr$levels
  colnames(levels) <- colnames(x)
  rbind(x, levels)
}

#' Keys of the aggregate rows with the margins of the joint arms
#' @noRd
.joint_expand_keys <- function(key, data, jr = .joint_design_rows(data)) {
  if (is.null(jr)) return(key)
  key[jr$rows] <- jr$key_overall
  c(key, jr$key_levels)
}

#' Aggregate row of each row of the identification design
#' @noRd
.joint_expand_index <- function(n_agd, data, jr = .joint_design_rows(data)) {
  c(seq_len(n_agd), if (!is.null(jr)) jr$src)
}

#' What the cells of each joint arm tell about the slopes
#'
#' For each joint arm, two diagnostics that its margins need beyond
#' the screening of their profiles:
#'
#' * structural aliases: a covariate that takes one value over every point
#'   of the arm's cells cannot be told apart from the intercept by the arm,
#'   whatever its margins (`aliased`), and the rank of the cell predictor
#'   design (intercept and covariates over the points of the cells of
#'   positive share, `cell_rank` of `1 + n_cov`);
#' * the local Jacobian of the expected event margins `N sum_c q_c ubar_c`
#'   (over every cell, over the cells of the designated level of the first
#'   table and over those of each listed level of the second) in the
#'   intercept and the slopes, `ubar_c`
#'   the mean risk over the points of cell `c`, at the intercept of the
#'   cohort's event rate and zero slopes, under the link: its rank (at most
#'   the number of margins, `n_margin`, so at most one slope fewer beside
#'   the intercept can rest on one cohort) and its singular values, a diagnostic under a nonlinear link
#'   where the profiles alone do not decide.
#' @param link The link name.
#' @return A data frame, one row per joint arm; `NULL` without one.
#' @noRd
.joint_identification <- function(data, link) {
  agd <- data$agd$data
  rows <- .joint_rows(agd)
  if (!length(rows) || is.null(data$joint_cells)) return(NULL)
  covs <- data$covariates
  lk <- stats::make.link(link)
  out <- lapply(rows, function(k) {
    cl <- data$joint_cells[[as.character(k)]]
    use <- which(cl$q > 0)
    X <- do.call(rbind, lapply(use, function(c) {
      matrix(cl$X[c, , covs], cl$n_int, length(covs))
    }))
    design <- cbind(1, X)
    sv_d <- svd(scale(design, center = FALSE,
                      scale = pmax(apply(abs(design), 2L, max), 1)))$d
    cell_rank <- sum(sv_d > max(dim(design)) * .Machine$double.eps * sv_d[[1L]])
    aliased <- covs[apply(X, 2L, function(v) all(v == v[[1L]]))]
    N <- agd[[".n"]][[k]]
    rate <- min(max(agd[[".r"]][[k]] / N, 0.5 / N), 1 - 0.5 / N)
    eta0 <- lk$linkfun(rate)
    at <- .joint_cell_index(length(cl$q) / 2L)
    n_margin <- 1L + max(at$col)
    J <- matrix(0, n_margin, 1L + length(covs))
    for (c in use) {
      Xc <- cbind(1, matrix(cl$X[c, , covs], cl$n_int, length(covs)))
      grad <- colMeans(lk$mu.eta(rep(eta0, cl$n_int)) * Xc)
      weight <- c(1, at$row[[c]] == 1L,
                  at$col[[c]] == seq_len(n_margin - 2L)) * cl$q[[c]] * N
      J <- J + outer(weight, grad)
    }
    sv <- svd(J)$d
    data.frame(
      row = k, arm = .subgroup_arm_label(agd[[".study"]][[k]],
                                         agd[[".trt"]][[k]]),
      n_margin = n_margin, n_cell = length(cl$q), cell_rank = cell_rank,
      n_par = 1L + length(covs),
      aliased = if (length(aliased)) paste(aliased, collapse = ", ") else
        NA_character_,
      jacobian_rank = sum(sv > 3 * max(dim(J)) * .Machine$double.eps * sv[[1L]]),
      jacobian_min_sv = min(sv), jacobian_max_sv = max(sv),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

# What the Stan program reads ------------------------------------------------------

#' The joint arms as the Stan program reads them
#'
#' Built from the Stan data of the other rows (`.mlumr_build_stan_data()`)
#' after their centering, before the QR step, which reads the cells
#' (`.mlumr_qr_design()`): the points of each cell less `cov_center`
#' (`X_cell`), and laid out on the coefficients of the record's intercept
#' and slope group (`.layout_design()`, `design`). A cell of probability
#' zero holds no points; its `cell_in` is 0 and its fields are zeros, which
#' the program does not read. The records leave the ordinary aggregate rows
#' (`ordinary`).
#' @param data An `mlumr_data` object with `joint_cells`.
#' @param stan_data The Stan data, with `cov_center`.
#' @param layout The fit's `mlumr_layout`.
#' @return `NULL` without joint arms; else a list: `G`, `row` (the record of
#'   each arm), `ordinary` (the other aggregate rows), `mu_joint` (each
#'   arm's intercept), `n_lev` (the levels of each arm's second table),
#'   `H` and `R` (`[G, n_cell / 2 + 1]`: patients and events overall, in the
#'   designated level of the first table and in the listed levels of the
#'   second), `cell_in` (`[G, n_cell]`), `log_pi` (`[G, n_cell]`, 0 in a cell
#'   left out), `q` (`[G, n_cell]`, the reported cohort's shares), `X_cell`
#'   (`[G, n_cell, n_int, n_cov]`, centered) and `design` (`[G, n_cell,
#'   n_int, nB]`, before any rotation). `n_cell` is twice the most levels of
#'   any arm; an arm of fewer has zeros in the places it does not use.
#' @noRd
.joint_stan_parts <- function(data, stan_data, layout) {
  agd <- data$agd$data
  rows <- .joint_rows(agd)
  if (!length(rows)) return(NULL)
  counts <- data$integration_counts
  if (!is.null(counts) && any(!is.na(counts[rows, 1L]))) {
    stop(sprintf(paste0(
      "Arm %s is declared `subgroup_method = \"joint\"` and given as strata ",
      "(set_strata()). The joint law reads its cohort through the cells of ",
      "its two tables, not through strata; give the arm without strata, or ",
      "give `subgroup_method = \"primary\"`."
    ), .and_list(unique(.subgroup_arm_label(agd[[".study"]][rows],
                                            agd[[".trt"]][rows])))),
    call. = FALSE)
  }
  covs <- data$covariates
  n_cov <- length(covs)
  cells <- lapply(as.character(rows), function(k) data$joint_cells[[k]])
  n_int <- cells[[1L]]$n_int
  xbar <- as.numeric(stan_data$cov_center %||% rep(0, n_cov))
  nB <- as.integer(layout$n_mu + layout$n_slope_par)
  G <- length(rows)
  n_lev <- vapply(cells, function(cl) length(cl$log_pi), integer(1)) %/% 2L
  n_cell <- 2L * max(n_lev)
  X_cell <- array(0, c(G, n_cell, n_int, n_cov))
  design <- array(0, c(G, n_cell, n_int, nB))
  cell_in <- matrix(0L, G, n_cell)
  log_pi <- q <- matrix(0, G, n_cell)
  H <- R <- matrix(0, G, n_cell / 2L + 1L)
  mu_joint <- layout$mu_agd[rows]
  for (g in seq_len(G)) {
    k <- rows[[g]]
    on <- is.finite(cells[[g]]$log_pi)
    use <- seq_along(on)
    cell_in[g, use] <- as.integer(on)
    log_pi[g, use[on]] <- cells[[g]]$log_pi[on]
    q[g, use] <- cells[[g]]$q
    H[g, seq_len(n_lev[[g]] + 1L)] <-
      c(agd[[".n"]][[k]], agd[[".joint_a"]][[k]], agd[[".joint_b"]][[k]])
    R[g, seq_len(n_lev[[g]] + 1L)] <-
      c(agd[[".r"]][[k]], agd[[".joint_ra"]][[k]], agd[[".joint_rb"]][[k]])
    X <- sweep(cells[[g]]$X[, , covs, drop = FALSE], 3L, xbar)
    X[!on, , ] <- 0
    X_cell[g, use, , ] <- X
    one <- utils::modifyList(layout, list(mu_ipd = integer(0),
                                          mu_agd = rep(mu_joint[[g]],
                                                       length(on))))
    design[g, use, , ] <- .layout_design(one, matrix(0, 0L, n_cov), X)$int
    design[g, use[!on], , ] <- 0
  }
  list(
    G = G, row = rows, ordinary = setdiff(seq_len(nrow(agd)), rows),
    mu_joint = as.integer(mu_joint), n_lev = n_lev, H = H, R = R,
    cell_in = cell_in, log_pi = log_pi, q = q, X_cell = X_cell,
    design = design
  )
}

#' Take the records of joint arms out of the ordinary aggregate rows
#'
#' The fields of the Stan data with one entry per aggregate row keep the
#' rows in `ordinary` only.
#' @noRd
.joint_drop_records <- function(stan_data, ordinary) {
  keep1 <- function(x) as.array(x[ordinary])
  stan_data$n_agd_rows <- length(ordinary)
  stan_data$n_agd <- keep1(stan_data$n_agd)
  stan_data$r_agd <- keep1(stan_data$r_agd)
  stan_data$X_int <- stan_data$X_int[ordinary, , , drop = FALSE]
  if (isTRUE(stan_data$weighted == 1L)) {
    stan_data$stratified <- keep1(stan_data$stratified)
    stan_data$c_int <- stan_data$c_int[ordinary, , drop = FALSE]
  }
  stan_data
}

#' Warn when the joint law of a table of several rows is slow to compute
#'
#' The program convolves the rows of the table one by one, and its time is
#' proportional to the summands of the convolutions (`.levels_transitions()`,
#' for the events and for the rest): 8 to 15 ms per million in a gradient, on
#' 3 to 8 rows and 1,000 to 10,000 patients, on one busy machine. A chain of
#' 2,000 iterations takes about 16,000 gradients, so 5 million summands are
#' some quarter of an hour per chain. Time is the only cost, so no size is
#' refused. A table of two rows has a direct sum of its own and is not counted;
#' the node fits of an estimated correlation do not repeat the warning.
#' @noRd
.warn_joint_cost <- function(data) {
  agd <- data$agd$data
  if (any(lengths(lapply(data$joint_cells, `[[`, "node")))) return(invisible())
  n <- vapply(data$joint_cells, function(cl) {
    k <- cl$row
    if (length(cl$log_pi) == 4L) return(0)
    h <- c(agd[[".n"]][[k]], agd[[".joint_a"]][[k]], agd[[".joint_b"]][[k]])
    r <- c(agd[[".r"]][[k]], agd[[".joint_ra"]][[k]], agd[[".joint_rb"]][[k]])
    sum(vapply(list(r, h - r), function(m) {
      b <- m[-(1:2)]
      .levels_transitions(c(b, m[[1L]] - sum(b)), m[[2L]])[["transitions"]]
    }, 0))
  }, 0)
  if (sum(n) <= 5e6) return(invisible())
  warning(sprintf(paste0(
    "The joint law of the subgroup tables of these data sums about %s ",
    "million products at each gradient, and a chain of 2,000 iterations may ",
    "take a quarter of an hour or more. The time grows with the square ",
    "of the cohort's size. Fewer rows in the longer table shorten it a ",
    "little; `subgroup_method = \"primary\"` in set_agd() avoids it."
  ), format(round(sum(n) / 1e6), big.mark = ",")), call. = FALSE)
  invisible()
}

#' The Stan fields of the joint arms
#'
#' Added to the Stan data of every fit of the binary program, empty (`G` 0)
#' without joint arms, so that the program reads one set of fields. With
#' joint arms, `pop_agd` lists the population of each ordinary row and then
#' that of each cohort, and `joint_row` and `ordinary_row` (which the
#' program does not read) map the cohorts and the rows the program reads
#' back to the aggregate rows of the data.
#' @param stan_data The Stan data after the QR step (`Xq_cell`) and the
#'   layout fields.
#' @param joint `.joint_stan_parts()`, or `NULL`.
#' @param layout The fit's `mlumr_layout`, one entry per aggregate row.
#' @noRd
.joint_stan_fields <- function(stan_data, joint, layout) {
  n_int <- stan_data$n_int
  n_cov <- stan_data$n_cov
  nB <- stan_data$nB
  if (is.null(joint)) {
    stan_data$G <- 0L
    stan_data$n_cell <- 4L
    stan_data$n_lev <- array(integer(0))
    stan_data$mu_joint <- array(integer(0))
    stan_data$H <- matrix(integer(0), 0L, 3L)
    stan_data$R <- matrix(integer(0), 0L, 3L)
    stan_data$cell_in <- matrix(integer(0), 0L, 4L)
    stan_data$log_pi <- matrix(numeric(0), 0L, 4L)
    stan_data$Xq_cell <- array(numeric(0), c(0L, 4L, n_int, nB))
    stan_data$X_cell <- array(numeric(0), c(0L, 4L, n_int, n_cov))
    stan_data$q_joint <- matrix(numeric(0), 0L, 4L)
    return(stan_data)
  }
  stan_data$G <- as.integer(joint$G)
  stan_data$n_cell <- as.integer(ncol(joint$cell_in))
  stan_data$n_lev <- as.array(joint$n_lev)
  stan_data$mu_joint <- as.array(joint$mu_joint)
  stan_data$H <- matrix(.as_count_integer(joint$H), joint$G, ncol(joint$H))
  stan_data$R <- matrix(.as_count_integer(joint$R), joint$G, ncol(joint$R))
  stan_data$cell_in <- joint$cell_in
  stan_data$log_pi <- joint$log_pi
  stan_data$X_cell <- joint$X_cell
  stan_data$q_joint <- joint$q
  stan_data$pop_agd <- as.array(as.integer(
    layout$pop_agd[c(joint$ordinary, joint$row)]
  ))
  stan_data$joint_row <- as.array(as.integer(joint$row))
  stan_data$ordinary_row <- as.array(as.integer(joint$ordinary))
  stan_data
}

#' The points and weights of a population of aggregate rows, with joint
#' cohorts read through their cells
#'
#' As the program reads a population (`.joint_target_rows()`): an ordinary
#' row's points carry its row weight, spread over them as
#' `.stacked_point_weights()` spreads it (by their counts on a row given as
#' strata); a joint cohort's cell points carry its row weight times its
#' reported share of the cell over `n_int` (`.joint_mixture()`, the reported
#' cohort's mixture). The benchmarks standardize over these points where a
#' population holds a joint cohort.
#' @param rows The aggregate rows of the population; `row_w` their weights.
#' @return A list: `newdata` (a data frame of the covariates) and `w` (the
#'   weights, each row's summing to its row weight).
#' @noRd
.joint_population <- function(data, rows, row_w) {
  n_int <- dim(data$integration_points)[2L]
  covs <- data$covariates
  parts <- Map(function(k, rw) {
    cl <- data$joint_cells[[as.character(k)]]
    if (is.null(cl)) {
      return(list(
        x = matrix(data$integration_points[k, , ], n_int,
                   dimnames = list(NULL, covs)),
        w = .stacked_point_weights(data, rw, n_int, k) / n_int
      ))
    }
    m <- .joint_mixture(cl, "reported")
    list(x = m$X[, covs, drop = FALSE], w = rw * m$w)
  }, rows, row_w)
  list(newdata = as.data.frame(do.call(rbind, lapply(parts, `[[`, "x"))),
       w = unlist(lapply(parts, `[[`, "w")))
}

#' stc() over an estimated latent correlation of a joint arm
#'
#' Where `mlumr()` pools three fits at the nodes of the correlation's
#' sampling distribution (`.joint_pooling_nodes()`), stc() is run at each
#' node's data (`.joint_node_data()`) and the three results are pooled as
#' the mixture the pooled posterior is: the estimate is `sum(w theta)` over
#' the node weights 1/6, 2/3 and 1/6, and its covariance
#' `sum(w V) + sum(w (theta - thetabar) (theta - thetabar)')`, with normal
#' intervals. The outcome models are the same at every node; only the joint
#' arm's population moves.
#' @param call,frame The matched call and the frame of stc().
#' @noRd
.stc_joint_pooled <- function(call, frame, nodes, data) {
  args <- .call_args(call, frame)
  conf_level <- args[["conf_level"]] %||% 0.95
  .note_subgroup_tables(data)
  mlumr_message(sprintf(paste0(
    "Joint law: stc() standardizes at the three nodes of the latent ",
    "correlation of `%s` and `%s` (%s) and pools them at weights 1/6, 2/3 ",
    "and 1/6, as mlumr() pools its fits."
  ), attr(nodes, "covs")[[1L]], attr(nodes, "covs")[[2L]],
  paste(format(signif(nodes$rho, 4L)), collapse = ", ")))
  results <- lapply(seq_len(nrow(nodes)), function(k) {
    a <- args
    a$data <- .joint_node_data(data, nodes, k)
    # The note of the subgroup tables is given once, above.
    withCallingHandlers(do.call(stc, a), message = function(m) {
      if (startsWith(conditionMessage(m), "Subgroup tables:")) {
        invokeRestart("muffleMessage")
      }
    })
  })
  out <- if (is.data.frame(results[[1L]])) {
    .rubin_pool_table(results, conf_level, nodes$weight)
  } else {
    .rubin_pool(results, conf_level, nodes$weight)
  }
  if (is.data.frame(out)) {
    attr(out, "joint_pool")$nodes <- as.data.frame(nodes)
  } else {
    out$joint_pool$nodes <- as.data.frame(nodes)
    out$data <- data
  }
  out
}

# Pooling over an estimated latent correlation ----------------------------------

#' The three nodes of the pooling over an estimated latent correlation
#'
#' When the latent correlation of a joint arm's table covariates was
#' estimated from patient-level data, its sampling error is carried into
#' the fit by fitting at the three nodes of a Gauss Hermite rule for a
#' normal distribution of its Fisher z, `z = atanh(rho)`, centered at the
#' estimate with standard deviation `se_z = se / (1 - rho^2)` (the stored
#' standard error `latent_se` by the delta method): `z_hat` and
#' `z_hat -/+ sqrt(3) se_z`, of weights 1/6, 2/3 and 1/6, and pooling the
#' three posteriors. The middle node is the estimate itself.
#'
#' Arms whose correlations were estimated read one rule when they read one
#' estimate (the same pair of covariates at the same value and standard
#' error, as every aggregate study does with the correlation pooled from
#' the patient-level data): the same node moves every such pair. Estimates
#' that differ come from the same patients, so their errors are not
#' independent and a product of their rules (3^m fits) would treat them as
#' if they were; such data are refused.
#' @param data An `mlumr_data` object.
#' An estimate whose standard error is not available (`NA`, when a
#' jackknife replicate of a mixed pair has no estimate) is fitted once at
#' the estimate, with a message.
#' @return `NULL` when no joint arm reads an estimated correlation, or its
#'   standard error is not available; else a
#'   data frame: `node`, `z`, `rho`, `weight`, with the attributes `covs`
#'   (the pair), `studies` (the studies whose correlation moves), `rho_hat`
#'   and `se`.
#' @noRd
.joint_pooling_nodes <- function(data) {
  est <- Filter(function(cl) identical(cl$cor_source, "estimated"),
                data$joint_cells %||% list())
  if (!length(est)) return(NULL)
  key <- vapply(est, function(cl) {
    paste(c(sort(cl$covs), format(cl$rho, digits = 17L),
            format(cl$rho_se, digits = 17L)), collapse = "\r")
  }, "")
  if (length(unique(key)) > 1L) {
    shown <- vapply(est, function(cl) {
      sprintf("%s (`%s` and `%s`, %s)",
              .subgroup_arm_label(cl$study, cl$trt), cl$covs[[1L]],
              cl$covs[[2L]], format(signif(cl$rho, 4L)))
    }, "")
    stop(sprintf(paste0(
      "The joint arms %s read latent correlations estimated from ",
      "patient-level data that are not one estimate. mlumr() carries the ",
      "sampling error of one estimated correlation into the fit, by three ",
      "fits at the nodes of its distribution; estimates from the same ",
      "patients are not independent, so a product of their rules is not ",
      "built. Give the correlations in `add_integration(cor = ...)`, or ",
      "study them with integration_sensitivity()."
    ), paste(unique(shown), collapse = "; ")), call. = FALSE)
  }
  cl <- est[[1L]]
  rho <- cl$rho
  se <- cl$rho_se
  if (length(se) == 1L && is.na(se)) {
    # add_integration() warned that the standard error is not available.
    message(sprintf(paste0(
      "The latent correlation of `%s` and `%s` was estimated from ",
      "patient-level data, but its standard error is not available, so the ",
      "joint law is fitted once at the estimate (%s) and its sampling error ",
      "is not in the posterior."
    ), cl$covs[[1L]], cl$covs[[2L]], format(signif(rho, 4L))))
    return(NULL)
  }
  if (length(se) != 1L || !is.finite(se) || se < 0) {
    stop(sprintf(paste0(
      "The latent correlation of `%s` and `%s` was estimated, but its ",
      "standard error is not available, so its sampling error cannot be ",
      "carried into the fit. Give the correlation in `add_integration(cor ",
      "= ...)`."
    ), cl$covs[[1L]], cl$covs[[2L]]), call. = FALSE)
  }
  z_hat <- atanh(rho)
  se_z <- se / ((1 - rho) * (1 + rho))
  z <- z_hat + c(-1, 0, 1) * sqrt(3) * se_z
  rho_k <- c(tanh(z[[1L]]), rho, tanh(z[[3L]]))
  nodes <- data.frame(node = 1:3, z = z, rho = rho_k,
                      weight = c(1, 4, 1) / 6)
  structure(nodes, covs = cl$covs,
            studies = unique(vapply(est, `[[`, "", "study")),
            rho_hat = rho, se = se)
}

#' The data of one node of the pooling
#'
#' The latent correlation of the pair in each study of the pooling is set
#' to the node's value in the study's copula matrix, and the study's points
#' and the cells are drawn again from it (`.regenerate_integration()`, which
#' draws every study from its stored copula matrix); the cells then read
#' the correlation as the node's (`cor_source = "node"`).
#' @param nodes `.joint_pooling_nodes()`.
#' @param k The node.
#' @noRd
.joint_node_data <- function(data, nodes, k) {
  specs <- data$integration_specs
  covs <- attr(nodes, "covs")
  for (s in names(specs$studies)) {
    st <- specs$studies[[s]]
    if (!st$study %in% attr(nodes, "studies")) next
    j <- match(covs, rownames(st$copula_cor) %||%
                 .spec_draw_names(st, data$covariates))
    m <- st$copula_cor
    m[j[[1L]], j[[2L]]] <- m[j[[2L]], j[[1L]]] <- nodes$rho[[k]]
    if (inherits(try(chol(m), silent = TRUE), "try-error")) {
      stop(sprintf(paste0(
        "At the node %s of the latent correlation of `%s` and `%s` (the ",
        "estimate %s moved by sqrt(3) standard errors of its Fisher z), the ",
        "latent correlation matrix of study %s is not positive definite, so ",
        "the node cannot be fitted. Give the correlations in ",
        "`add_integration(cor = ...)`."
      ), format(signif(nodes$rho[[k]], 4L)), covs[[1L]], covs[[2L]],
      format(signif(attr(nodes, "rho_hat"), 4L)), st$study), call. = FALSE)
    }
    st$copula_cor <- m
    st$joint_node <- list(node = k, rho = nodes$rho[[k]],
                          weight = nodes$weight[[k]],
                          rho_hat = attr(nodes, "rho_hat"),
                          se = attr(nodes, "se"))
    specs$studies[[s]] <- st
  }
  data$integration_specs <- specs
  .regenerate_integration(data)$data
}

#' mlumr() over an estimated latent correlation: three fits, pooled
#'
#' The call is replayed at each node (`.joint_node_data()`) with only
#' `data` changed and one seed, and the three posteriors are pooled
#' (`.joint_pool_fits()`).
#' @param call,frame The matched call and the frame of mlumr().
#' @noRd
.mlumr_joint_pooled <- function(call, frame, nodes) {
  args <- .call_args(call, frame)
  data <- args[["data"]]
  if (is.null(args[["seed"]])) args$seed <- .resolve_mlumr_seed(NULL)$value
  verbose <- args[["verbose"]] %||% TRUE
  fits <- .resolution_quietly(lapply(seq_len(nrow(nodes)), function(k) {
    mlumr_message(sprintf(paste0(
      "Joint law: fit %d of 3, latent correlation of `%s` and `%s` at %s ",
      "(weight %s)"
    ), k, attr(nodes, "covs")[[1L]], attr(nodes, "covs")[[2L]],
    format(signif(nodes$rho[[k]], 4L)), c("1/6", "2/3", "1/6")[[k]]),
    verbose = verbose)
    a <- args
    a$data <- .joint_node_data(data, nodes, k)
    do.call(mlumr, a)
  }))
  out <- .joint_pool_fits(fits, nodes, data)
  .resolution_message(out, verbose = verbose)
  .warn_joint_association(out)
  out
}

#' Pool the fits at the three nodes
#'
#' The pooled draws are the mixture of the three posteriors at the rule's
#' weights, in the exact proportions 1 : 4 : 1: with `S` draws per node fit
#' and `m = floor(S / 4)`, the first `4 m` draws of the middle node and the
#' draws `4, 8, ..., 4 m` of each outer node (every fourth draw, from each
#' chain in turn as the draws are stored). Chains keep their labels within
#' a node and are numbered on across nodes, so no chain mixes two nodes.
#' The summary gives the pooled draws' mean, standard deviation and
#' quantiles, and for each variable the largest Rhat and the smallest
#' effective sample sizes of the three nodes. The node fits stay in
#' `joint_pool$fits`, with the nodes in `joint_pool$nodes`; the pooled fit
#' has no single program fit (`stanfit` is `NULL`).
#' @param fits The three node fits, in the order of `nodes`.
#' @param data The data as given to mlumr(), with the estimated correlation.
#' @noRd
.joint_pool_fits <- function(fits, nodes, data) {
  S <- vapply(fits, function(f) nrow(f$draws), integer(1))
  m <- floor(min(S) / 4)
  if (m < 1L) {
    stop("Each node fit needs at least four draws to pool in the ",
         "proportions 1 : 4 : 1.", call. = FALSE)
  }
  take <- list(4L * seq_len(m), seq_len(4L * m), 4L * seq_len(m))
  n_chain <- vapply(fits, function(f) {
    max(c(1L, f$chain_ids), na.rm = TRUE)
  }, numeric(1))
  offset <- c(0, cumsum(n_chain))[1:3]
  draws <- do.call(rbind, Map(function(f, i) f$draws[i, , drop = FALSE],
                              fits, take))
  rownames(draws) <- NULL
  chain_ids <- unlist(Map(function(f, i, o) {
    if (is.null(f$chain_ids)) rep(NA_integer_, length(i)) else
      as.integer(f$chain_ids[i] + o)
  }, fits, take, offset))
  draw_node <- rep(1:3, lengths(take))
  out <- fits[[2L]]
  out$stanfit <- NULL
  out$data <- data
  out$draws <- draws
  out$chain_ids <- chain_ids
  out$summary <- .joint_pool_summary(fits, draws)
  sum_of <- function(f) {
    v <- lapply(fits, function(x) x$diagnostics[[f]])
    if (any(vapply(v, is.null, logical(1)))) NULL else Reduce(`+`, v)
  }
  out$diagnostics <- list(
    n_divergent = sum_of("n_divergent"),
    n_max_treedepth = sum_of("n_max_treedepth"),
    n_chains_requested = sum_of("n_chains_requested"),
    n_chains_returned = sum_of("n_chains_returned")
  )
  nodes$draws <- lengths(take)
  out$joint_pool <- list(nodes = nodes, fits = fits, draw_node = draw_node)
  out
}

#' The summary of the pooled draws
#' @noRd
.joint_pool_summary <- function(fits, draws) {
  base <- fits[[2L]]$summary
  v <- base$variable
  num <- vapply(draws, is.numeric, logical(1))
  pooled <- intersect(v, names(draws)[num])
  at <- match(pooled, v)
  x <- as.matrix(draws[, pooled, drop = FALSE])
  if ("mean" %in% names(base)) base$mean[at] <- colMeans(x)
  if ("sd" %in% names(base)) base$sd[at] <- apply(x, 2L, stats::sd)
  for (col in grep("^(q[0-9.]+|[0-9.]+%)$", names(base), value = TRUE)) {
    p <- as.numeric(sub("%$", "", sub("^q", "", col))) / 100
    base[[col]][at] <- apply(x, 2L, stats::quantile, probs = p, names = FALSE)
  }
  pick <- function(col, f) {
    vals <- lapply(fits, function(fi) fi$summary[[col]][match(v, fi$summary$variable)])
    Reduce(function(a, b) f(a, b), vals)
  }
  if ("Rhat" %in% names(base)) base$Rhat <- pick("Rhat", pmax)
  for (col in intersect(c("n_eff", "ess_bulk", "ess_tail"), names(base))) {
    base[[col]] <- pick(col, pmin)
  }
  if ("se_mean" %in% names(base)) base$se_mean <- NA_real_
  base
}

#' The node fit with the worst sampler diagnostics
#'
#' Divergent transitions first, then iterations at the maximum tree depth,
#' then the largest Rhat.
#' @noRd
.joint_worst_node <- function(fit) {
  fits <- fit$joint_pool$fits
  score <- vapply(fits, function(f) {
    d <- f$diagnostics
    rhat <- suppressWarnings(max(f$summary$Rhat, na.rm = TRUE))
    na_inf <- function(x) if (is.na(x)) Inf else x
    c(na_inf(.transition_count(d$n_divergent)),
      na_inf(.transition_count(d$n_max_treedepth)),
      if (is.finite(rhat)) rhat else Inf)
  }, numeric(3))
  order(-score[1L, ], -score[2L, ], -score[3L, ])[[1L]]
}

#' What the fit reads for the latent correlation of each joint arm
#'
#' One line per joint arm: the latent correlation used, its source, and
#' either the pooling over its three nodes (estimated) or that its
#' uncertainty is not in the posterior.
#' @noRd
.joint_correlation_lines <- function(fit) {
  cells <- fit$data$joint_cells
  if (!length(cells)) return(character())
  pool <- fit$joint_pool
  vapply(cells, function(cl) {
    if (identical(cl$cor_source, "independent")) {
      return(sprintf("%s: joint law of %s; %s",
                     .subgroup_arm_label(cl$study, cl$trt),
                     .joint_independence_text(cl),
                     "an association of the two is not in the posterior"))
    }
    head <- sprintf("%s: joint law of `%s` and `%s` at latent correlation %s",
                    .subgroup_arm_label(cl$study, cl$trt), cl$covs[[1L]],
                    cl$covs[[2L]], format(signif(cl$rho, 4L)))
    if (identical(cl$cor_source, "estimated") && !is.null(pool)) {
      n <- pool$nodes
      return(sprintf(paste0(
        "%s, estimated from patient-level data (standard error %s); its ",
        "sampling error is in the posterior: fits at %s, pooled 1 : 4 : 1 ",
        "(%s draws)"
      ), head, format(signif(cl$rho_se, 2L)),
      paste(vapply(signif(n$rho, 4L), format, ""), collapse = ", "),
      paste(n$draws, collapse = " + ")))
    }
    if (identical(cl$cor_source, "estimated") && is.na(cl$rho_se %||% NA)) {
      return(sprintf(paste0(
        "%s, estimated from patient-level data; its standard error is not ",
        "available, so this is one fit at the estimate and its uncertainty ",
        "is not in the posterior"
      ), head))
    }
    src <- switch(cl$cor_source,
                  supplied = "supplied in add_integration(cor = ...)",
                  scenario = sprintf("from scenario %s", cl$scenario),
                  node = sprintf("node %d of the pooling over an estimate",
                                 cl$node$node),
                  estimated = "estimated from patient-level data",
                  cl$cor_source)
    sprintf("%s, %s; its uncertainty is not in the posterior", head, src)
  }, character(1), USE.NAMES = FALSE)
}

#' Print what a fit reads for the latent correlation of its joint arms
#'
#' A fit to multiply imputed data gives one line per imputation and arm:
#' each imputation estimates its own correlation, and is fitted (and pooled
#' over its own nodes) at it.
#' @noRd
.print_joint_correlation <- function(fit) {
  lines <- if (inherits(fit, "mlumr_mi_fit")) {
    unlist(lapply(seq_along(fit$fits), function(k) {
      one <- .joint_correlation_lines(fit$fits[[k]])
      if (length(one)) paste0("imputation ", k, ", ", one)
    }))
  } else {
    .joint_correlation_lines(fit)
  }
  if (!length(lines)) return(invisible())
  cat("Joint arms (association of the table covariates):\n")
  cat(paste0("  ", lines, "\n"), sep = "")
  cat("\n")
  invisible()
}
