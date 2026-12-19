# The independence a nominal group is integrated under --------------------------
#
# A nominal categorical group (`categorical(ordered = FALSE)`) is drawn
# independently of every other covariate. When a patient-level source holds
# the group and another covariate, their association is measured there: a
# permutation test within each source, a Holm adjustment over the pairs, and
# an effect size. add_integration() and check_integration() warn when the
# association is clear; nominal_independence() returns the table.


#' Association of nominal categorical groups with the other covariates
#'
#' A nominal group declared with `categorical(ordered = FALSE)` in
#' [add_integration()] is integrated as independent of every other
#' covariate. This measures, in the patient-level data, how far that holds:
#' for each nominal group and each other covariate (or group), a test of
#' their association within each patient-level source, with the sources
#' pooled.
#'
#' @param data An `mlumr_data` object integrated with [add_integration()]
#'   with a nominal group, or multiply imputed data (the first imputation is
#'   read).
#' @param seed Seed of the permutations, drawn from a stream of their own so
#'   that the session's random numbers are left untouched.
#' @param n_perm Number of random permutations when the null distribution is
#'   too large to enumerate.
#'
#' @details
#' **Sources.** Each patient-level study is a source (the study label of
#' its rows); the statistic is the sum over sources, and its null
#' distribution permutes the covariate within each source, holding the
#' group's levels fixed, so differences between sources in either variable
#' do not count as association. A source in which the covariate is constant,
#' or the group takes one level, carries no information on the pair and is
#' left out and named.
#'
#' **Kind of a covariate.** Read from the patient-level data the test reads,
#' whatever its declaration: a covariate whose complete values take at most
#' 10 distinct values (a binary covariate, a count with few values, an
#' ordered category) and another group's levels are read as a table; a
#' covariate with more distinct values is read through its ranks, unless it
#' is declared binary or discrete in some study and its values are whole
#' numbers, which breaks the doubt toward a table.
#'
#' **Statistics.** For a covariate read as a table, with `r` values against
#' a group with `L` levels in a source, the Pearson statistic of the `r` by
#' `L` table, `X^2 = sum (O - E)^2 / E` over its cells with positive expected
#' count; for a binary covariate this is
#' `sum_j (k_j - f b_j)^2 / (b_j f (1 - f))`, with `b_j` the patients of
#' level `j`, `k_j` those with the covariate at 1 and `f` the covariate's
#' prevalence in the source. The table sees any difference of the
#' covariate's distribution between levels. For a covariate read through
#' its ranks, two statistics (two rows): `location`, the Kruskal and Wallis
#' statistic of its ranks across the levels, which sees a shift of the
#' distribution; and `spread`, the same statistic of the ranks of its
#' absolute deviations from its median in the source, which sees a
#' difference of spread that leaves the ranks centered (a covariate more
#' variable at one level than another). Neither sees every difference of
#' shape: two distributions with the same center and spread but different
#' shapes pass both. The copula reads a continuous covariate through its
#' ranks, but the points assume the whole distribution of the covariate the
#' same at every level, so a difference of spread is as much a departure as
#' a shift. Both rank statistics are corrected for ties. The effect size is
#' Cramer's V, `sqrt(T / sum_s N_s (min(r_s, L_s) - 1))`, for a table, and
#' epsilon squared, `sum_s H_s / sum_s (N_s - 1)`, for a rank statistic,
#' both 0 under independence and at most 1.
#'
#' **Null distribution.** The arrangements of the covariate within the
#' sources are enumerated when there are at most 10,000 of them, and the p
#' value is the share of arrangements with a statistic at least the
#' observed one; otherwise `n_perm` random permutations give
#' `(1 + #{T_b >= T}) / (n_perm + 1)`. Permuting the covariate within a
#' source permutes its absolute deviations from the source's median too, so
#' both rank statistics share that null. The p values are adjusted by Holm's
#' method over all the rows (pairs and statistics).
#'
#' **Reading it.** A clear association (adjusted p at or below 0.01) means
#' the integration points hold the two independent while the patient-level
#' data do not; [add_integration()] and [check_integration()] warn. An
#' insignificant test in a small source is weak reassurance: for three
#' equally frequent levels whose prevalence of a binary covariate is 0.4,
#' 0.5 and 0.6 (largest odds ratio 2.25), the test at 1% detects the
#' association in a single source of 60, 120, 300 and 600 patients with
#' probability about 0.06, 0.15, 0.49 and 0.87. It checks only the pairs
#' the data hold. [add_integration()], [check_integration()] and this
#' function read the same table, from the stored specification.
#'
#' @return A data frame of class `"mlumr_nominal_independence"`, one row per
#'   pair and statistic: `group`, `covariate`, `kind` (`"discrete"` or
#'   `"continuous"`), `test` (`"table"`, `"location"` or `"spread"`),
#'   `statistic`, `p_value`, `p_adjusted` (Holm), `null` (`"exact"` or
#'   `"permutation"`), `effect`, `effect_measure` (`"cramer_v"` or
#'   `"epsilon_squared"`), `n` (patients in the informative sources),
#'   `by_level` (by level of the group, as text: the covariate's mean, its
#'   prevalence when binary, or for `spread` its mean absolute deviation from
#'   the source median) and `left_out` (sources left out, with the reason);
#'   `NULL` without a nominal group or patient-level data.
#' @seealso [categorical()], [add_integration()], [check_integration()]
#' @export
nominal_independence <- function(data, seed = 2026, n_perm = 9999) {
  if (inherits(data, "mlumr_mi_data")) data <- data$imputations[[1L]]
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be an mlumr_data object", call. = FALSE)
  }
  .check_independence_args(seed, n_perm)
  .data_independence(data, seed, n_perm)
}


#' The association table of a data set, from its stored specification
#'
#' The one reader behind add_integration() (after the specification is
#' stored), check_integration() and nominal_independence(), so that the three
#' give the same table: the groups and the declared distributions of every
#' study whose points are drawn, read from `integration_specs`, and the
#' patient-level data.
#' @noRd
.data_independence <- function(data, seed = 2026, n_perm = 9999) {
  groups <- .data_groups(data)
  if (!length(.nominal_groups(groups))) return(NULL)
  ds_lists <- lapply(Filter(function(x) !is.null(x$ds),
                            data$integration_specs$studies), `[[`, "ds")
  kinds <- .independence_kinds(data$ipd$data, groups, data$covariates,
                               ds_lists, data$agd$data)
  .nominal_association(data$ipd$data, groups, data$covariates, kinds,
                       seed, n_perm)
}


#' Store the association table, warn, and say the association is set aside
#'
#' Called by add_integration() once the specification is stored: the table
#' of `.data_independence()` is kept as `integration_specs$independence`, a
#' clear association is a warning, and when the association was set aside
#' (estimated from the patients, not supplied) the message says so with the
#' strongest association.
#' @noRd
.store_nominal_independence <- function(data, verbose, set_aside) {
  groups <- .data_groups(data)
  nominal <- .nominal_groups(groups)
  if (!length(nominal)) return(data)
  independence <- .data_independence(data)
  if (isTRUE(set_aside)) {
    .message_nominal_set_aside(nominal, verbose, independence = independence)
  }
  .warn_nominal_association(independence)
  if (!is.null(independence)) data$integration_specs$independence <- independence
  data
}


#' Check `seed` and `n_perm`
#' @noRd
.check_independence_args <- function(seed, n_perm) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)) {
    stop("`seed` must be one finite number.", call. = FALSE)
  }
  if (!is.numeric(n_perm) || length(n_perm) != 1L || !is.finite(n_perm) ||
        n_perm < 1 || n_perm != round(n_perm)) {
    stop("`n_perm` must be a positive whole number.", call. = FALSE)
  }
  invisible(TRUE)
}


#' The most distinct values a covariate can take and be read as discrete
#' @noRd
.independence_max_levels <- 10L


#' The kind of each dimension for the association test
#'
#' Read from the patient-level data the test reads, not from how the
#' distribution was declared: a group's level code, and a covariate whose
#' complete values take at most `.independence_max_levels` distinct values,
#' are discrete (a contingency table); a covariate with more distinct values
#' is continuous (ranks), unless every declaration of it is binary or
#' discrete in some study and its values are whole numbers, which breaks the
#' doubt toward a table.
#' @param ds_lists The declared distributions of each study whose points are
#'   drawn.
#' @return A named character vector over the dimensions.
#' @noRd
.independence_kinds <- function(ipd, groups, covariates, ds_lists, agd) {
  draw <- .draw_names(covariates, groups)
  declared <- function(v) {
    any(vapply(ds_lists, function(ds) {
      if (is.null(ds[[v]])) return(FALSE)
      t <- tryCatch(unname(get_distribution_type(ds[[v]],
                                                 data = as.list(agd[1L, ]))),
                    error = function(e) "continuous")
      t != "continuous"
    }, logical(1)))
  }
  vapply(draw, function(v) {
    if (v %in% names(groups)) return("discrete")
    x <- ipd[[v]]
    x <- x[!is.na(x)]
    if (length(unique(x)) <= .independence_max_levels) return("discrete")
    whole <- all(abs(x - round(x)) < sqrt(.Machine$double.eps))
    if (whole && declared(v)) "discrete" else "continuous"
  }, character(1))
}


#' Pearson statistic of the table of `x` (rows) by level `g` (columns)
#' @noRd
.independence_pearson <- function(x, g) {
  tab <- table(x, g)
  n <- sum(tab)
  e <- outer(rowSums(tab), colSums(tab)) / n
  keep <- e > 0
  sum((tab[keep] - e[keep])^2 / e[keep])
}


#' Kruskal and Wallis statistic of ranks `rk` across levels `g`
#' @param ties The tie correction `1 - sum(t^3 - t) / (n^3 - n)`.
#' @noRd
.independence_kw <- function(rk, g, ties) {
  n <- length(rk)
  rs <- rowsum(rk, g)
  ng <- rowsum(rep(1, n), g)
  h <- 12 / (n * (n + 1)) * sum(rs^2 / ng) - 3 * (n + 1)
  h / ties
}


#' The distinct arrangements of a vector, one per column
#' @noRd
.multiset_arrangements <- function(x) {
  if (length(x) <= 1L) return(matrix(x, length(x), 1L))
  vals <- unique(x)
  if (length(vals) == 1L) return(matrix(x, length(x), 1L))
  first <- vals[[1L]]
  k <- sum(x == first)
  rest <- x[x != first]
  pos <- utils::combn(length(x), k, simplify = FALSE)
  sub <- .multiset_arrangements(rest)
  out <- NULL
  for (p in pos) {
    block <- matrix(NA, length(x), ncol(sub))
    block[p, ] <- first
    block[-p, ] <- sub
    out <- cbind(out, block)
  }
  out
}


#' The number of distinct arrangements of a vector
#' @noRd
.n_arrangements <- function(x) {
  counts <- tabulate(match(x, unique(x)))
  exp(lfactorial(length(x)) - sum(lfactorial(counts)))
}


#' The association test of one nominal group with one covariate
#'
#' @param g The group's level code by patient; `x` the covariate; `src` the
#'   source of each patient (complete rows only).
#' @param kind `"discrete"` or `"continuous"`.
#' @return A list: `statistic`, `p_value`, `null`, `effect`, `n`, `means`
#'   (the covariate's mean by level, on its own scale, over the informative
#'   sources) and
#'   `left_out` (the sources left out, with the reason).
#' @noRd
.independence_pair <- function(g, x, src, kind, seed, n_perm,
                               max_exact = 10000) {
  sources <- sort(unique(src))
  left <- character(0)
  parts <- list()
  for (s in sources) {
    i <- which(src == s)
    if (length(unique(x[i])) < 2L) {
      left <- c(left, sprintf("%s (the covariate is constant)", s))
      next
    }
    if (length(unique(g[i])) < 2L) {
      left <- c(left, sprintf("%s (one level of the group)", s))
      next
    }
    part <- list(g = g[i], x = x[i], raw = x[i])
    if (kind == "continuous") {
      part$x <- rank(part$x)
      tt <- table(part$x)
      n <- length(i)
      part$ties <- 1 - sum(tt^3 - tt) / (n^3 - n)
    }
    parts[[length(parts) + 1L]] <- part
  }
  if (!length(parts)) {
    return(list(statistic = NA_real_, p_value = NA_real_, null = NA_character_,
                effect = NA_real_, n = 0L, means = NULL, left_out = left))
  }
  stat_of <- function(part, xs) {
    if (kind == "continuous") {
      .independence_kw(xs, part$g, part$ties)
    } else {
      .independence_pearson(xs, part$g)
    }
  }
  observed <- sum(vapply(parts, function(p) stat_of(p, p$x), numeric(1)))
  tol <- 1e-9 * max(1, abs(observed))
  size <- prod(vapply(parts, function(p) .n_arrangements(p$x), numeric(1)))
  if (size <= max_exact) {
    # Every arrangement of the covariate within every source, equally likely
    # under the null.
    per <- lapply(parts, function(p) {
      a <- .multiset_arrangements(p$x)
      vapply(seq_len(ncol(a)), function(k) stat_of(p, a[, k]), numeric(1))
    })
    total <- Reduce(function(a, b) as.vector(outer(a, b, `+`)), per)
    p_value <- mean(total >= observed - tol)
    null <- "exact"
  } else {
    # Random permutations within each source, in blocks: the statistic of a
    # block of arrangements from the level sums (ranks) or the level counts
    # of each value (a table whose margins the permutation keeps).
    stat_block <- function(part, idx) {
      xs <- matrix(part$x[idx], nrow = length(part$x))
      G <- outer(part$g, sort(unique(part$g)), `==`) * 1
      if (kind == "continuous") {
        n <- length(part$x)
        sums <- crossprod(G, xs)
        (12 / (n * (n + 1)) * colSums(sums^2 / colSums(G)) - 3 * (n + 1)) /
          part$ties
      } else {
        vals <- sort(unique(part$x))
        n <- length(part$x)
        cs <- colSums(G)
        tot <- 0
        for (v in vals) {
          o <- crossprod(G, xs == v)
          e <- cs * sum(part$x == v) / n
          tot <- tot + colSums(o^2 / e)
        }
        tot - n
      }
    }
    count <- .with_local_seed(seed, {
      hits <- 0L
      done <- 0L
      while (done < n_perm) {
        m <- min(1000L, n_perm - done)
        t_b <- numeric(m)
        for (p in parts) {
          n <- length(p$x)
          idx <- vapply(seq_len(m), function(b) sample.int(n), integer(n))
          t_b <- t_b + stat_block(p, idx)
        }
        hits <- hits + sum(t_b >= observed - tol)
        done <- done + m
      }
      hits
    })
    p_value <- (1 + count) / (n_perm + 1)
    null <- "permutation"
  }
  n_all <- vapply(parts, function(p) length(p$x), numeric(1))
  effect <- if (kind == "continuous") {
    observed / sum(n_all - 1)
  } else {
    dims <- vapply(parts, function(p) {
      min(length(unique(p$x)), length(unique(p$g))) - 1
    }, numeric(1))
    sqrt(observed / sum(n_all * dims))
  }
  gg <- unlist(lapply(parts, `[[`, "g"))
  xx <- unlist(lapply(parts, `[[`, "raw"))
  list(statistic = observed, p_value = p_value, null = null, effect = effect,
       n = as.integer(sum(n_all)), means = vapply(split(xx, gg), mean, 0),
       left_out = left)
}


#' The association of each nominal group with each other dimension
#'
#' @param ipd The patient-level data (indicators as columns).
#' @param types The kind of each dimension (`.independence_kinds()`).
#' @return The table of `nominal_independence()`, or `NULL`.
#' @noRd
.nominal_association <- function(ipd, groups, covariates, types,
                                 seed = 2026, n_perm = 9999) {
  nominal <- .nominal_groups(groups)
  if (!length(nominal) || is.null(ipd) || !nrow(ipd)) return(NULL)
  ipd <- .categorical_ipd(ipd, groups)
  src <- if (!is.null(ipd[[".study"]])) as.character(ipd[[".study"]]) else
    rep("the patient-level data", nrow(ipd))
  draw <- .draw_names(covariates, groups)
  rows <- list()
  done <- character(0)
  for (gname in nominal) {
    g <- groups[[gname]]
    labels <- .group_level_labels(g)
    for (v in setdiff(draw, gname)) {
      key <- paste(sort(c(gname, v)), collapse = "\r")
      if (key %in% done) next
      done <- c(done, key)
      ok <- !is.na(ipd[[gname]]) & !is.na(ipd[[v]])
      kind <- if (v %in% names(types)) types[[v]] else "continuous"
      xv <- ipd[[v]][ok]
      sv <- src[ok]
      # A continuous covariate is tested for a shift of its ranks across
      # levels and, beside it, for a difference of spread: the ranks of its
      # absolute deviations from its median in the source.
      tests <- if (kind == "continuous") c("location", "spread") else "table"
      for (test in tests) {
        xt <- if (test == "spread") {
          abs(xv - stats::ave(xv, sv, FUN = stats::median))
        } else {
          xv
        }
        res <- .independence_pair(ipd[[gname]][ok], xt, sv,
                                  if (test == "table") "discrete" else
                                    "continuous", seed, n_perm)
        m <- res$means
        by_level <- if (is.null(m)) {
          NA_character_
        } else {
          paste(sprintf("%s %s", labels[as.numeric(names(m)) + 1L],
                        format(signif(m, 3L))), collapse = ", ")
        }
        rows[[length(rows) + 1L]] <- data.frame(
          group = gname, covariate = v, kind = kind, test = test,
          statistic = res$statistic, p_value = res$p_value,
          null = res$null, effect = res$effect,
          effect_measure = if (test == "table") "cramer_v" else
            "epsilon_squared",
          n = res$n, by_level = by_level,
          left_out = if (length(res$left_out)) {
            paste(res$left_out, collapse = "; ")
          } else {
            NA_character_
          },
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  tested <- !is.na(out$p_value)
  out$p_adjusted <- NA_real_
  out$p_adjusted[tested] <- stats::p.adjust(out$p_value[tested],
                                            method = "holm")
  out <- out[, c("group", "covariate", "kind", "test", "statistic", "p_value",
                 "p_adjusted", "null", "effect", "effect_measure", "n",
                 "by_level", "left_out")]
  rownames(out) <- NULL
  class(out) <- c("mlumr_nominal_independence", "data.frame")
  out
}


#' The labels of a group's levels in code order
#' @noRd
.group_level_labels <- function(g) {
  codes <- c(.reference_code(g), vapply(seq_along(g$indicators), function(k) {
    .level_code(g, k)
  }, numeric(1)))
  labels <- c(.reference_label(g), g$indicators)
  labels[order(codes)]
}


#' The threshold of the warning on an association
#' @noRd
.independence_alpha <- 0.01


#' Warn on clear associations of nominal groups
#'
#' One warning of class `mlumr_nominal_association` naming each pair whose
#' Holm-adjusted p value is at or below 0.01, with its effect size and the
#' covariate's mean by level. Never an error.
#' @param tab The table of `.nominal_association()`.
#' @noRd
.warn_nominal_association <- function(tab) {
  if (is.null(tab)) return(invisible(NULL))
  hit <- tab[!is.na(tab$p_adjusted) &
               tab$p_adjusted <= .independence_alpha, , drop = FALSE]
  if (!nrow(hit)) return(invisible(NULL))
  lines <- sprintf("`%s` and `%s`%s: %s; %s by level of `%s`: %s",
                   hit$group, hit$covariate,
                   ifelse(hit$test == "table", "", sprintf(" (%s)", hit$test)),
                   .independence_effect_text(hit),
                   .independence_summary_name(hit$test), hit$group,
                   hit$by_level)
  .warn_classed(sprintf(paste0(
    "The patient-level data associate a nominal categorical group with ",
    "another covariate (Holm-adjusted p at or below %s):\n  %s\nThe ",
    "integration points hold these independent; the patient-level data do ",
    "not. A nominal group is integrated as independent of every other ",
    "covariate, so the population the fit integrates over lacks this ",
    "association, and a table by the group would ascribe to the group ",
    "differences that belong to the other covariate. Remedies: give the ",
    "aggregate population as strata (set_strata()), which carry its joint ",
    "profiles; and do not read a table by this group as evidence about the ",
    "group without a sensitivity analysis. See ?nominal_independence."
  ), format(.independence_alpha), paste(lines, collapse = "\n  ")),
  "mlumr_nominal_association")
  invisible(NULL)
}


#' What the `by_level` column summarizes, by test
#' @noRd
.independence_summary_name <- function(test) {
  c(table = "mean (share)", location = "mean",
    spread = "mean absolute deviation from the source median")[test]
}


#' The effect size and test of rows of the association table, as text
#' @noRd
.independence_effect_text <- function(tab) {
  sprintf("%s %s, Holm-adjusted p %s",
          ifelse(tab$effect_measure == "cramer_v", "Cramer's V",
                 "epsilon squared"),
          format(signif(tab$effect, 2L)),
          format(signif(tab$p_adjusted, 2L)))
}


#' The strongest association of each nominal group, as text for the message
#' that sets the association aside
#' @noRd
.independence_summary <- function(tab, group) {
  if (is.null(tab)) return("")
  one <- tab[tab$group == group & !is.na(tab$effect), , drop = FALSE]
  if (!nrow(one)) return("")
  top <- one[which.max(one$effect), , drop = FALSE]
  sprintf(" (strongest association in the patient-level data: `%s`%s, %s)",
          top$covariate, if (top$test == "table") "" else
            sprintf(" (%s)", top$test), .independence_effect_text(top))
}


#' The pairs of a clear association, printed under a population comparison
#' @noRd
.print_nominal_association <- function(tab) {
  if (is.null(tab)) return(invisible(NULL))
  hit <- tab[!is.na(tab$p_adjusted) &
               tab$p_adjusted <= .independence_alpha, , drop = FALSE]
  if (!nrow(hit)) {
    cat("No nominal group is clearly associated with another covariate in the",
        "patient-level\ndata (nominal_independence()).\n")
    return(invisible(NULL))
  }
  cat("Nominal groups integrated as independent but associated in the ",
      "patient-level data\n(nominal_independence()):\n",
      paste(sprintf("  %s ~ %s%s: %s\n", hit$group, hit$covariate,
                    ifelse(hit$test == "table", "", sprintf(" (%s)", hit$test)),
                    .independence_effect_text(hit)), collapse = ""), sep = "")
  invisible(NULL)
}


#' @export
print.mlumr_nominal_independence <- function(x, digits = 3, ...) {
  cat("Association of nominal categorical groups with the other covariates",
      "in the\npatient-level data (permutation within source; Holm",
      "adjustment over the pairs)\n")
  show <- as.data.frame(x)[, c("group", "covariate", "test", "statistic",
                               "p_adjusted", "effect", "effect_measure",
                               "by_level")]
  show$statistic <- signif(show$statistic, digits)
  show$p_adjusted <- signif(show$p_adjusted, digits)
  show$effect <- signif(show$effect, digits)
  print(show, row.names = FALSE)
  left <- x$left_out[!is.na(x$left_out)]
  if (length(left)) {
    cat("Sources left out:", paste(unique(left), collapse = "; "), "\n")
  }
  invisible(x)
}
