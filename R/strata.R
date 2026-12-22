# Aggregate rows given as strata ----------------------------------------------

#' The Stan fields of strata
#'
#' `data$integration_counts`, when present, holds one row per aggregate row
#' in the order of `data$integration_points`: the whole counts of a
#' stratified row's patients at its integration points (0 on padding), or
#' `NA` on a row without strata. Without it no row has strata, and the
#' programs keep their unweighted expressions (`weighted = 0`).
#' @noRd
.strata_stan_fields <- function(data) {
  counts <- data$integration_counts
  n_int <- data$n_int
  if (is.null(counts)) {
    return(list(weighted = 0L, stratified = array(integer(0)),
                c_int = matrix(integer(0), nrow = 0L, ncol = n_int)))
  }
  stratified <- !is.na(counts[, 1L])
  counts[!stratified, ] <- 0L
  storage.mode(counts) <- "integer"
  list(weighted = 1L, stratified = array(as.integer(stratified)),
       c_int = unname(counts))
}

#' Give aggregate rows as strata of patients
#'
#' A row of aggregate data reports its patients' covariates as summaries,
#' and the fit averages over integration points drawn from the declared
#' distribution. When the row's patients are known in whole counts per
#' covariate profile (a baseline table of a binary covariate, or a joint
#' table of several), `set_strata()` gives the row as those profiles: the
#' fit then reads the row's integration points as the profiles, each
#' weighted by its share of the row's patients, instead of points drawn
#' from a distribution. A row given as strata needs no [distr()] and no
#' correlation in [add_integration()]; rows without strata keep their drawn
#' points. When every row is given as strata, `cor` is refused by
#' [add_integration()] without distributions and by [check_integration()],
#' as no point is drawn at any correlation.
#'
#' Every likelihood of binary rows reads the weights, as do the Poisson and
#' negative binomial totals of count rows, the means of normal rows, the
#' category counts of ordered rows, the predictions, marginal effects and populations of the fit,
#' [compare_populations()] and [stc()]. A table of the margins of several
#' covariates is not a joint table, and a table from another sample is not
#' the row's patients: give such rows by their summaries.
#'
#' **Normal rows.** A patient with profile `x` has mean `g^-1(eta(x))`,
#' with `eta(x) = mu + x' beta` and `g` the link, and outcome variance
#' `sigma^2`. A row whose `n` patients are `c_j` at profile `x_j` then has
#' mean `sum_j (c_j / n) g^-1(eta(x_j))`, the mean of its patients, and its
#' reported mean has variance `sigma^2 / n` given the strata. The fit reads
#' the row as `y ~ normal(sum_j (c_j / n) g^-1(eta(x_j)), se)` with `se` the
#' reported standard error, as it reads a row without strata, where the
#' mean is over the row's integration points with equal weights. The
#' reported `se` is the sample SD of the row's outcomes over `sqrt(n)`, and
#' that SD also holds the spread of the patients' means between strata, so
#' `se^2` estimates `sigma^2 / n + V / (n - 1)`, where
#' `V = sum_j (c_j / n) (g^-1(eta(x_j)) - m)^2` is the variance of the
#' patients' means between strata and `m` the row's mean. Where `V` is not
#' small against `sigma^2`, the row is read with less precision than its
#' strata would allow. The fit takes `se` as reported, with strata as
#' without, and does not subtract `V / (n - 1)` from it: that would make
#' the variance depend on the parameters and could leave it negative.
#'
#' **Ordered rows.** A row's category probabilities are the averages of its
#' strata's, weighted by their counts, and the fit reads the row's category
#' counts as one multinomial with those probabilities. Given the strata, the
#' counts are a sum of independent multinomials, one per stratum, which
#' varies less: at each cut point its variance is
#' `sum_j (c_j / n) Q_j (1 - Q_j) / (Q (1 - Q))` times the multinomial's,
#' with `Q_j` the probability of a category above the cut in stratum `j` and
#' `Q` the row's. The multinomial is therefore a working likelihood: exact
#' when the strata have equal category probabilities, and otherwise giving
#' the row somewhat less weight than its strata would allow.
#' [check_row_fit()] reports the ratio at every cut point.
#'
#' **Checks.** Every stratum gives every covariate of the model; binary
#' covariates are 0 or 1, and a factor is given as the indicator columns of
#' the patient-level data. Counts are positive whole numbers that sum to
#' the row's `outcome_n`; a normal row of a study of one row may leave
#' `outcome_n` missing ([set_agd()]), and its counts are then its patients.
#' Profiles that are equal within a row are merged.
#' The means and SDs `set_agd()` declared for the row are compared with
#' those of its strata (SDs with the `n - 1` denominator, skipped for a row
#' of one patient). A number does not carry its reporting precision, so
#' without `tolerance` a difference larger than half a unit in the last
#' decimal of the declared value is a warning; with `tolerance`, a
#' difference larger than it is an error.
#'
#' One count likelihood belongs to one reported row: an overall row beside
#' its own subgroup rows counts its patients twice.
#'
#' Rows can be given in several calls: each call gives the strata of the
#' rows it names, replacing any strata those rows had, and keeps the strata
#' of the others.
#'
#' The exact likelihood (`agd_likelihood = "binomial_exact"` in [mlumr()])
#' reads each stratum as patients with exactly its profile. A continuous
#' covariate must then be given by the patients' own values; a table that
#' puts the patients of a band at its midpoint can match every summary the
#' row reports and still give another count distribution.
#'
#' A target population given as strata for `newdata` is passed as patient
#' rows, one row per patient.
#'
#' @param agd An object from [set_agd()]: binomial, normal, Poisson,
#'   negative binomial or ordered rows. Survival aggregate data are refused: their rows
#'   are reconstructed patients, not counts of a profile.
#' @param strata A data frame with one row per stratum: the column `row`, a
#'   column per covariate of the model named as in `agd`, and the column
#'   `count`.
#' @param row Name of the column of `strata` that gives the position of the
#'   stratum's aggregate row in the data as given to [set_agd()]: 1 for its
#'   first row, and so on. A wrong position is caught only where the counts
#'   do not sum to that row's `outcome_n` or the strata's means disagree with
#'   that row's declared means.
#' @param count Name of the column of `strata` with the number of patients
#'   of the stratum.
#' @param tolerance `NULL`, or the largest difference allowed between a
#'   declared summary and the strata's: one number, or a named vector with
#'   one value per summary column of `agd` (`age_mean`, `age_sd`, ...).
#' @return `agd` with the strata stored in `agd$strata`.
#' @seealso [set_agd()], [add_integration()], [mlumr()]
#' @export
#' @examples
#' agd <- set_agd(
#'   data.frame(trt = "B", n = 100, r = 30, male_prop = 0.4),
#'   treatment = "trt", outcome_n = "n", outcome_r = "r",
#'   cov_means = "male_prop", cov_types = "binary"
#' )
#' agd <- set_strata(agd, data.frame(row = 1, male = c(0, 1),
#'                                   count = c(60, 40)))
#' agd$strata
set_strata <- function(agd, strata, row = "row", count = "count",
                       tolerance = NULL) {
  if (inherits(agd, "mlumr_agd_surv")) {
    stop("Survival aggregate data cannot be given as strata: their rows are ",
         "reconstructed patients, each with its own time, not counts of a ",
         "covariate profile.", call. = FALSE)
  }
  if (!inherits(agd, "mlumr_agd")) {
    stop("`agd` must be created with set_agd().", call. = FALSE)
  }
  if (!agd$family %in% c("binomial", "normal", "poisson", "negbinomial",
                         "ordered")) {
    stop("Strata are read by binomial, normal, Poisson, negative binomial ",
         "and ordered aggregate rows; these rows are ", agd$family, ".",
         call. = FALSE)
  }
  if (!is.data.frame(strata)) {
    stop("`strata` must be a data frame.", call. = FALSE)
  }
  for (a in c("row", "count")) {
    v <- get(a)
    if (!is.character(v) || length(v) != 1L || is.na(v)) {
      stop(sprintf("`%s` must be one column name.", a), call. = FALSE)
    }
  }
  covs <- agd$covariates
  if (!length(covs)) {
    stop("Strata count the patients at each covariate profile, and these ",
         "aggregate rows have no covariates.", call. = FALSE)
  }
  roles <- c(row, count, covs)
  if (anyDuplicated(roles)) {
    stop(sprintf(paste("Column `%s` of the strata cannot give two of the",
                       "row, the count and the covariates."),
                 roles[duplicated(roles)][1L]), call. = FALSE)
  }
  .check_required_columns(strata, c(row, covs, count))
  strata <- .as_double_columns(strata, c(row, count, covs))
  # Positions in the data as given, which subgroup tables can move.
  strata[[row]] <- .subgroup_strata_rows(agd, strata[[row]], row)
  rows <- .strata_rows(strata[[row]], nrow(agd$data), row)
  counts <- .strata_counts(strata[[count]], count)
  x <- .strata_profiles(strata, covs, agd$cov_info)

  merged <- .merge_strata(rows, x, counts, covs)
  # Counts are stored as integers: a merged count or a row's total beyond
  # the integer range would become NA, and the row would lose its strata.
  total <- vapply(split(merged$.count, merged$.row), sum, numeric(1))
  if (any(merged$.count > .Machine$integer.max) ||
        any(total > .Machine$integer.max)) {
    big <- unique(c(merged$.row[merged$.count > .Machine$integer.max],
                    as.integer(names(total))[total > .Machine$integer.max]))
    stop(sprintf(paste("The strata of row(s) %s count more patients than",
                       "an integer can hold (%s)."),
                 paste(.agd_row_text(agd$data, sort(big)), collapse = ", "),
                 format(.Machine$integer.max, big.mark = ",")), call. = FALSE)
  }
  n <- agd$data[[".n"]]
  if (!is.null(n)) {
    total <- vapply(split(merged$.count, merged$.row), sum, numeric(1))
    rows_n <- as.integer(names(total))
    # A normal row of a study of one row may have no size; its counts are
    # its patients.
    off <- !is.na(n[rows_n]) & total != n[rows_n]
    if (any(off)) {
      stop(sprintf(paste("The counts of the strata of row(s) %s sum to %s,",
                         "not to the row's outcome_n %s."),
                   paste(.agd_row_text(agd$data, rows_n[off]),
                         collapse = ", "),
                   paste(total[off], collapse = ", "),
                   paste(n[rows_n][off], collapse = ", ")), call. = FALSE)
    }
  }
  .check_strata_summaries(agd, merged, covs, tolerance)
  # A later call replaces the strata of the rows it names and keeps the
  # others.
  old <- agd$strata
  if (!is.null(old)) {
    merged <- rbind(old[!old$.row %in% merged$.row, , drop = FALSE], merged)
    merged <- merged[order(merged$.row), , drop = FALSE]
    rownames(merged) <- NULL
  }
  agd$strata <- merged
  agd
}

#' Row keys of the strata: whole positions of rows of the aggregate data
#' @noRd
.strata_rows <- function(key, n_rows, col) {
  if (!is.numeric(key)) {
    stop(sprintf("Column `%s` must hold row positions of the aggregate data.",
                 col), call. = FALSE)
  }
  bad <- is.na(key) | !is.finite(key) | key != round(key) | key < 1 |
    key > n_rows
  if (any(bad)) {
    stop(sprintf(paste("Column `%s` must give rows 1 to %d of the aggregate",
                       "data; these are not: %s."),
                 col, n_rows, paste(unique(key[bad]), collapse = ", ")),
         call. = FALSE)
  }
  as.integer(key)
}

#' Stratum counts: positive whole numbers within integer range
#' @noRd
.strata_counts <- function(x, col) {
  if (!is.numeric(x)) {
    stop(sprintf("Column `%s` must hold counts of patients.", col),
         call. = FALSE)
  }
  bad <- is.na(x) | !is.finite(x) | x <= 0 | x != round(x) |
    x > .Machine$integer.max
  if (any(bad)) {
    stop(sprintf(paste("Column `%s` must hold positive whole counts of",
                       "patients; these are not: %s."),
                 col, paste(unique(x[bad]), collapse = ", ")), call. = FALSE)
  }
  x
}

#' The covariate profile of each stratum
#'
#' Every covariate is a number in every stratum: a missing value would make
#' the table a set of margins, not a joint table. Binary covariates are 0 or
#' 1, and factors are given as their indicator columns.
#' @noRd
.strata_profiles <- function(strata, covs, cov_info) {
  for (cv in covs) {
    v <- strata[[cv]]
    if (!is.numeric(v)) {
      stop(sprintf(paste("Covariate `%s` of the strata must be numeric; give",
                         "a factor as the indicator columns of the",
                         "patient-level data."), cv), call. = FALSE)
    }
    if (anyNA(v) || any(!is.finite(v))) {
      stop(sprintf(paste("Covariate `%s` is missing in some strata. Strata",
                         "give each covariate's value in every stratum; a",
                         "table of the margins of several covariates is not",
                         "a joint table."), cv), call. = FALSE)
    }
    if (identical(cov_info[[cv]][["type"]], "binary") && any(!v %in% c(0, 1))) {
      stop(sprintf("Binary covariate `%s` must be 0 or 1 in every stratum.",
                   cv), call. = FALSE)
    }
  }
  as.matrix(strata[, covs, drop = FALSE])
}

#' Strata with equal profiles in one row merged, their counts summed
#'
#' Rows in order, and within a row the profiles in order of first
#' appearance.
#' @noRd
.merge_strata <- function(rows, x, counts, covs) {
  key <- paste(rows, apply(x, 1L, function(v) {
    paste(sprintf("%.17g", v + 0), collapse = "\r")
  }), sep = "\n")
  first <- match(key, key)
  keep <- sort(unique(first))
  keep <- keep[order(rows[keep], keep)]
  total <- vapply(keep, function(i) sum(counts[first == i]), numeric(1))
  out <- data.frame(.row = rows[keep], check.names = FALSE)
  for (j in seq_along(covs)) out[[covs[[j]]]] <- unname(x[keep, j])
  out$.count <- total
  rownames(out) <- NULL
  out
}

#' Declared summaries against those of the strata
#'
#' A declared mean or SD differing from the strata's by more than the
#' allowance is a warning, or an error when `tolerance` is given.
#' @noRd
.check_strata_summaries <- function(agd, strata, covs, tolerance) {
  d <- agd$data
  cols <- unlist(lapply(covs, function(cv) {
    c(paste0(cv, "_mean"), if (!is.na(agd$cov_info[[cv]]$sd_col)) {
      paste0(cv, "_sd")
    })
  }))
  if (!is.null(tolerance)) {
    named <- !is.null(names(tolerance))
    if (!is.numeric(tolerance) || anyNA(tolerance) || any(tolerance < 0) ||
          (!named && length(tolerance) != 1L) ||
          (named && !setequal(names(tolerance), cols))) {
      stop(sprintf(paste("`tolerance` must be one nonnegative number, or one",
                         "for each summary named by its column: %s."),
                   paste(cols, collapse = ", ")), call. = FALSE)
    }
    if (!named) tolerance <- stats::setNames(rep(tolerance, length(cols)), cols)
  }
  found <- character()
  for (k in unique(strata$.row)) {
    s <- strata[strata$.row == k, , drop = FALSE]
    n <- sum(s$.count)
    for (cv in covs) {
      m <- sum(s$.count * s[[cv]]) / n
      implied <- c(m)
      names(implied) <- paste0(cv, "_mean")
      if (paste0(cv, "_sd") %in% cols && n > 1) {
        ss <- sum(s$.count * (s[[cv]] - m)^2)
        implied[paste0(cv, "_sd")] <- sqrt(ss / (n - 1))
      }
      for (col in names(implied)) {
        declared <- as.numeric(d[[col]][k])
        gap <- abs(declared - implied[[col]])
        slack <- 8 * .Machine$double.eps *
          max(1, abs(declared), abs(implied[[col]]))
        allowed <- if (is.null(tolerance)) {
          .half_last_decimal(declared)
        } else {
          tolerance[[col]]
        }
        if (is.na(declared) || gap > allowed + slack) {
          found <- c(found, sprintf("row %s, %s: declared %s, strata %s",
                                    .agd_row_text(d, k),
                                    col, format(declared, digits = 15),
                                    format(implied[[col]], digits = 15)))
        }
      }
    }
  }
  if (!length(found)) return(invisible(TRUE))
  if (is.null(tolerance)) {
    warning(sprintf(paste("The strata disagree with the declared summaries",
                          "beyond the precision they are given to (%s). Set",
                          "`tolerance` to the precision the summaries were",
                          "reported to; the fit reads the strata."),
                    paste(found, collapse = "; ")), call. = FALSE)
  } else {
    stop(sprintf(paste("The strata disagree with the declared summaries",
                       "beyond `tolerance`: %s."),
                 paste(found, collapse = "; ")), call. = FALSE)
  }
  invisible(FALSE)
}

#' Half a unit in the last decimal of a number's shortest representation
#' @noRd
.half_last_decimal <- function(x) {
  if (!is.finite(x)) return(0)
  s <- sprintf("%.15g", x)
  exponent <- if (grepl("e", s)) as.integer(sub(".*e", "", s)) else 0L
  mantissa <- sub("e.*", "", s)
  decimals <- if (grepl(".", mantissa, fixed = TRUE)) {
    nchar(sub(".*\\.", "", mantissa))
  } else {
    0L
  }
  0.5 * 10^(exponent - decimals)
}

# Strata in the combined data and the grid -------------------------------------

#' The strata of stacked aggregate sources, their row keys offset
#'
#' Row keys are local to a source; stacked, a source's rows follow those of
#' the sources before it.
#' @noRd
.stack_strata <- function(agd_list) {
  offsets <- cumsum(c(0L, vapply(agd_list, function(a) nrow(a$data),
                                 integer(1))))
  parts <- lapply(seq_along(agd_list), function(i) {
    s <- agd_list[[i]]$strata
    if (is.null(s)) return(NULL)
    s$.row <- s$.row + offsets[[i]]
    s
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(NULL)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

#' The most strata of any row, or 0 without strata
#' @noRd
.strata_width <- function(data) {
  s <- data$agd$strata
  if (is.null(s)) return(0L)
  max(tabulate(s$.row))
}

#' Is every aggregate row given as strata?
#' @noRd
.all_rows_stratified <- function(data) {
  s <- data$agd$strata
  !is.null(s) && !is.null(data$agd$data) &&
    all(seq_len(nrow(data$agd$data)) %in% s$.row)
}

#' Refuse a correlation for data whose rows are all given as strata
#'
#' Their points are their strata, which no correlation draws, whether or
#' not distributions were also declared, so a supplied `cor` would be
#' ignored.
#' @param data An `mlumr_data` object.
#' @param cor The `cor` argument, or `NULL`.
#' @noRd
.refuse_cor_all_strata <- function(data, cor) {
  if (!is.null(cor) && .all_rows_stratified(data)) {
    stop("Every aggregate row of these data is given as strata, so no ",
         "points are drawn at any correlation; `cor` has nothing to change.",
         call. = FALSE)
  }
  invisible(NULL)
}

#' The counts per point of the rows of `x_int`, when they are the data's
#' own points; `NULL` otherwise
#' @noRd
.grid_counts <- function(data, x_int) {
  counts <- data$integration_counts
  if (is.null(counts) || !identical(dim(x_int), dim(data$integration_points))) {
    return(NULL)
  }
  counts
}

#' One string per aggregate row from its strata: the key of its profiles
#' and their shares (`.profile_share_key()`), empty for a row without strata
#' @noRd
.strata_keys <- function(data) {
  s <- data$agd$strata
  out <- rep("", nrow(data$agd$data))
  if (is.null(s)) return(out)
  for (k in unique(s$.row)) {
    sk <- s[s$.row == k, , drop = FALSE]
    x <- as.matrix(sk[, data$covariates, drop = FALSE])
    out[k] <- paste0("\r\rstrata\r", .profile_share_key(x, sk$.count))
  }
  out
}

#' Put the strata of stratified rows on the grid
#'
#' A stratified row's integration points become its profiles, followed by
#' copies of its last profile with count 0 up to the width of the grid;
#' `data$integration_counts` holds the counts, `NA` on rows without strata.
#' Without strata it is removed and the data are returned unchanged.
#' @noRd
.apply_strata <- function(data) {
  s <- data$agd$strata
  data$integration_counts <- NULL
  if (is.null(s)) return(data)
  pts <- data$integration_points
  n_int <- dim(pts)[[2L]]
  covs <- data$covariates
  counts <- matrix(NA_integer_, dim(pts)[[1L]], n_int)
  for (k in unique(s$.row)) {
    sk <- s[s$.row == k, , drop = FALSE]
    m <- nrow(sk)
    if (m > n_int) {
      stop(sprintf(paste("Aggregate row %s has %d strata, more than the %d",
                         "integration points; use n_int of at least %d."),
                   .agd_row_text(data$agd$data, k), m, n_int, m),
           call. = FALSE)
    }
    take <- c(seq_len(m), rep(m, n_int - m))
    pts[k, , ] <- as.matrix(sk[take, covs, drop = FALSE])
    counts[k, ] <- c(as.integer(sk$.count), rep(0L, n_int - m))
  }
  data$integration_points <- pts
  data$integration_counts <- counts
  data
}

#' The grid of data whose rows are all given as strata
#'
#' No distribution is drawn from: every row's points are its strata, as many
#' as the row with the most.
#' @noRd
.strata_grid <- function(data, verbose = TRUE) {
  n_int <- .strata_width(data)
  covs <- data$covariates
  points <- array(0, c(nrow(data$agd$data), n_int, length(covs)),
                  dimnames = list(NULL, NULL, covs))
  data <- .attach_integration_points(data, points, n_int, cor = NULL,
                                     copula_cor = NULL, cor_adjust = NULL)
  mlumr_message(sprintf(paste("Every aggregate row is given as strata: %d",
                              "points per row, no distribution drawn from"),
                        n_int), verbose = verbose)
  .apply_strata(data)
}

#' `n_int` raised to the most strata of a row, saying so
#'
#' Only a number of points is raised: anything else is left for the check of
#' the argument to refuse.
#' @noRd
.strata_n_int <- function(data, n_int, verbose) {
  width <- .strata_width(data)
  if (is.numeric(n_int) && length(n_int) == 1L &&
        isTRUE(n_int >= 1 && n_int == trunc(n_int) && n_int < width)) {
    mlumr_message(sprintf(paste("n_int raised from %s to %d, the most strata",
                                "of an aggregate row."), n_int, width),
                  verbose = verbose)
    n_int <- width
  }
  n_int
}

# Weights of the integration points ---------------------------------------------

#' Weights of each aggregate row's points, one row per aggregate row summing
#' to one: c / n on a row given as strata, 1 / n_int on the others. `NULL`
#' when no row has strata, so that callers keep their unweighted arithmetic.
#' @param counts `data$integration_counts`.
#' @noRd
.point_weights <- function(counts) {
  if (is.null(counts)) return(NULL)
  n_int <- ncol(counts)
  w <- matrix(1 / n_int, nrow(counts), n_int)
  s <- !is.na(counts[, 1L])
  w[s, ] <- counts[s, , drop = FALSE] / rowSums(counts[s, , drop = FALSE])
  w
}

#' The point weights of a fit, from the Stan data it was sent
#' @noRd
.fit_point_weights <- function(stan_data) {
  if (!isTRUE(stan_data$weighted == 1L)) return(NULL)
  counts <- stan_data$c_int
  counts[stan_data$stratified == 0L, ] <- NA
  .point_weights(counts)
}

#' Weights of the points of every aggregate row, stacked row by row
#'
#' `row_w` repeated over each row's points, as the estimators read it; a
#' row given as strata weighs its points by their counts. Without strata
#' the repetition alone, so unweighted arithmetic is unchanged.
#' @param rows The aggregate rows `row_w` belongs to, all by default.
#' @noRd
.stacked_point_weights <- function(data, row_w, n_int,
                                   rows = seq_along(row_w)) {
  pw <- .point_weights(data$integration_counts)
  if (is.null(pw)) return(rep(row_w, each = n_int))
  as.vector(t(pw[rows, , drop = FALSE] * n_int * row_w))
}

#' Column means of a points-by-rows matrix, each row's points weighted
#' @param rows The aggregate rows of the columns of `m`, all by default.
#' @noRd
.point_col_means <- function(data, m, rows = seq_len(ncol(m))) {
  pw <- .point_weights(data$integration_counts)
  if (is.null(pw)) return(colMeans(m))
  colSums(t(pw[rows, , drop = FALSE]) * m)
}
