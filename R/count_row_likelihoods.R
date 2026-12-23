#' The likelihood codes of binary aggregate rows
#'
#' The Stan programs read binary aggregate rows under `agd_family` 1 (the
#' binomial at the averaged probability), 2 (the two-parameter binomial), 5
#' (the two-moment count model) and 6 (the exact Poisson binomial of the
#' strata); 3 and 4 are Poisson and negative binomial rows.
#' @noRd
.binary_agd_codes <- c(binomial = 1L, binomial2 = 2L, binomial_moments = 5L,
                       binomial_exact = 6L)

#' Is an `agd_family` code one of binary rows?
#'
#' `FALSE` for a missing code, which survival Stan data carry.
#' @noRd
.binary_agd_code <- function(code) {
  length(code) == 1L && !is.na(code) && code %in% .binary_agd_codes
}

#' The `agd_likelihood` names other than the default
#' @noRd
.agd_likelihood_names <- c("binomial2", "binomial_moments", "binomial_exact")

#' Check the `agd_likelihood` argument and the rows it reads
#'
#' Called with binary aggregate data. `"binomial2"` keeps its own checks.
#' The rows of `"binomial_exact"` are checked where the Stan data are
#' assembled (`.check_exact_stan_data()`); here its cost, the number of
#' terms of the truncated convolution per evaluation of the log density.
#' @noRd
.check_agd_likelihood_rows <- function(data, agd_likelihood) {
  if (agd_likelihood == "binomial2") {
    .check_binomial2_rows(data)
    .warn_binomial2_few_nonevents(data)
  } else if (agd_likelihood == "binomial_exact") {
    .check_exact_cost(data)
  }
  invisible(TRUE)
}

#' Refuse Stan data that the exact likelihood would misread
#'
#' Run where the Stan data are assembled, so that every fit, refit and
#' scenario passes through it. The program reads a row without strata as
#' the binomial at its averaged probability, which is its exact law only
#' when its patients share one profile: such a row must be declared
#' homogeneous (no covariate that can vary in it) and its points sent
#' equal. A stratified row is read by its counts, which must be the row's
#' strata table (set_strata()) at the points sent, positive counts summing
#' to the row's patients. A table that the points do not carry, set after
#' add_integration(), is refused rather than dropped.
#' @param stan_data The Stan data with the strata fields, before centering.
#' @noRd
.check_exact_stan_data <- function(data, stan_data) {
  if (!identical(as.integer(stan_data$agd_family), 6L)) {
    return(invisible(TRUE))
  }
  if (length(.subgroup_rows(data$agd$data))) {
    stop("`agd_likelihood = \"binomial_exact\"` reads rows given as strata ",
         "(set_strata()), and the rows of a subgroup table cannot be: they ",
         "are integrated over the arm's distribution given their ",
         "conditions. Use agd_likelihood = NULL, \"binomial2\" or ",
         "\"binomial_moments\".", call. = FALSE)
  }
  n_rows <- nrow(data$agd$data)
  s <- data$agd$strata
  in_table <- seq_len(n_rows) %in% s$.row
  sent <- if (isTRUE(stan_data$weighted == 1L)) {
    stan_data$stratified == 1L
  } else {
    rep(FALSE, n_rows)
  }
  late <- which(in_table & !sent)
  if (length(late)) {
    stop(.binomial2_row_names(data, late), " ",
         if (length(late) == 1L) "has" else "have",
         " strata (set_strata()) that the integration points do not carry: ",
         "the strata were given after add_integration(). Call ",
         "add_integration() again, so that `agd_likelihood = ",
         "\"binomial_exact\"` reads them.", call. = FALSE)
  }
  vary <- apply(.agd_row_spread(data, x_int = NULL), 1L, any) |
    apply(.agd_row_spread(data, x_int = stan_data$X_int), 1L, any)
  bad <- which(!sent & vary)
  if (length(bad)) {
    stop("`agd_likelihood = \"binomial_exact\"` reads the whole counts of ",
         "a row's strata, and ", .binomial2_row_names(data, bad), " ",
         if (length(bad) == 1L) "has" else "have",
         " none while ", if (length(bad) == 1L) "its" else "their",
         " covariates can vary or vary at ",
         if (length(bad) == 1L) "its" else "their",
         " integration points. Give the rows' joint profile counts with ",
         "set_strata(), or use agd_likelihood = NULL or ",
         "\"binomial_moments\".", call. = FALSE)
  }
  off <- Filter(function(k) !.exact_row_reconciled(data, stan_data, k),
                which(sent))
  if (length(off)) {
    stop("The integration points of ", .binomial2_row_names(data, off),
         " do not carry ", if (length(off) == 1L) "its" else "their",
         " strata as set_strata() gave them (positive counts summing to ",
         "the row's patients at the strata's profiles). Call ",
         "add_integration() again.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Are the counts and points a stratified row sends its strata table?
#' @noRd
.exact_row_reconciled <- function(data, stan_data, k) {
  covs <- data$covariates
  c_k <- stan_data$c_int[k, ]
  s <- data$agd$strata
  s <- s[s$.row == k, , drop = FALSE]
  if (!nrow(s) || anyNA(c_k) || any(c_k < 0) ||
        sum(c_k) != stan_data$n_agd[k]) {
    return(FALSE)
  }
  pos <- c_k > 0
  sent <- cbind(matrix(stan_data$X_int[k, pos, ], sum(pos), length(covs)),
                c_k[pos]) + 0
  table <- cbind(as.matrix(s[, covs, drop = FALSE]), s$.count) + 0
  if (nrow(sent) != nrow(table)) return(FALSE)
  sorted <- function(m) {
    # Without names: a covariate can be named as an argument of order().
    unname(m[do.call(order, unname(as.data.frame(m))), , drop = FALSE])
  }
  identical(sorted(sent), sorted(table))
}

#' Terms of the exact likelihood of one row per evaluation
#'
#' The log_sum_exp terms of the truncated convolution in
#' `integrated_binomial_exact_lpmf()`, with every stratum of positive count
#' live: the bound the program reaches when no stratum sits at a link
#' endpoint.
#' @param counts The row's whole counts per point.
#' @param r The row's events.
#' @noRd
.exact_row_terms <- function(counts, r) {
  cc <- counts[counts > 0]
  n <- sum(cc)
  t <- min(r, n - r)
  J <- length(cc)
  if (J < 2L || t <= 0) return(0)
  after <- rev(cumsum(rev(c(cc[-1L], 0))))
  cum <- cc[1L]
  out <- 0
  for (m in seq(2L, J)) {
    lo <- if (m == J) t else max(0, t - after[m])
    hi <- if (m == J) t else min(t, cum + cc[m])
    s <- seq(lo, hi)
    out <- out + sum(pmin(cc[m], s) - pmax(0, s - cum) + 1)
    cum <- cum + cc[m]
  }
  out
}

#' Note what a comparison of binary row likelihoods ranks
#'
#' Once per call, when the fits read their binary aggregate rows by more than
#' one of the plain binomial, the two-moment count model and the exact
#' likelihood.
#' @noRd
.note_count_row_models <- function(models) {
  agd <- vapply(models, function(m) {
    lik <- m$likelihood[["agd"]]
    if (length(lik) == 1L) lik else NA_character_
  }, character(1))
  read <- c("binomial", "binomial_moments", "binomial_exact")
  if (anyNA(agd) || !all(agd %in% read) || length(unique(agd)) < 2L) {
    return(invisible(FALSE))
  }
  message("These fits read the counts of the binary aggregate rows by ",
          "different observation models (", paste(unique(agd),
                                                  collapse = ", "),
          "). The ranking says which reading predicts the counts better; a ",
          "row read exactly given its strata and a row read without a known ",
          "composition answer different predictive questions.")
  invisible(TRUE)
}

#' Warn or stop when the exact likelihood is costly
#'
#' The cost of a stratified row per evaluation of the log density is the
#' terms of its convolution (`.exact_row_terms()`) and the values the
#' program stores for it: its share of the table of log binomial
#' coefficients (`c + 1` per point, padding included) and three work
#' vectors of `t + 1`. Above `getOption("mlumr.exact_max_terms", 5e6)` an
#' error, above `2e5` a warning; both name the heaviest rows. A table
#' beyond the integer range, which the program cannot index, is refused
#' whatever the option. The limits are provisional: they are not yet timed.
#' @noRd
.check_exact_cost <- function(data) {
  s <- data$agd$strata
  if (is.null(s)) return(invisible(0))
  r <- .as_count_integer(data$agd$data[[".r"]])
  rows <- sort(unique(s$.row))
  n_int <- max(data$n_int %||% 0, tabulate(s$.row))
  terms <- vapply(rows, function(k) {
    .exact_row_terms(s$.count[s$.row == k], r[k])
  }, numeric(1))
  stored <- vapply(rows, function(k) {
    cc <- s$.count[s$.row == k]
    t <- max(0, min(r[k], sum(cc) - r[k]))
    sum(cc) + n_int + 3 * (t + 1)
  }, numeric(1))
  if (sum(s$.count) + n_int * length(rows) > .Machine$integer.max) {
    stop("`agd_likelihood = \"binomial_exact\"` would store a table of log ",
         "binomial coefficients longer than the integer range for the ",
         "strata of ", .binomial2_row_names(data, rows), "; ",
         "\"binomial_moments\" reads the same rows without it.",
         call. = FALSE)
  }
  cost <- terms + stored
  total <- sum(cost)
  limit <- getOption("mlumr.exact_max_terms", 5e6)
  if (total <= min(2e5, limit)) return(invisible(total))
  heavy <- rows[order(cost, decreasing = TRUE)][seq_len(min(3L, length(rows)))]
  msg <- sprintf(paste0(
    "`agd_likelihood = \"binomial_exact\"` takes about %s terms per ",
    "evaluation of the log density and stores %s values, most in %s."
  ), format(sum(terms), big.mark = ",", scientific = FALSE),
  format(sum(stored), big.mark = ",", scientific = FALSE),
  .binomial2_row_names(data, heavy))
  if (total > limit) {
    stop(msg, " That is above the limit of ", format(limit, big.mark = ","),
         " (options(mlumr.exact_max_terms = ...) raises it); ",
         "\"binomial_moments\" reads the same rows at a cost that grows ",
         "with the events alone.", call. = FALSE)
  }
  warning(msg, " Sampling can be slow.", call. = FALSE)
  invisible(total)
}

#' @section Likelihoods of binary aggregate rows:
#' A binary aggregate row reports `r` events among `n` patients whose
#' covariates differ. `agd_likelihood` chooses how the count is read.
#'
#' * `NULL` (the default): the binomial at the event probability averaged
#'   over the row's covariate distribution. It is the law of the count when
#'   the row's patients are drawn independently from a common population.
#' * `"binomial_moments"`: the count of a fixed case mix, the row's patients
#'   at the risks of its integration points (at the strata's counts when the
#'   row has strata), approximated by a law with its mean and variance. It
#'   approximates the exact count of that case mix from the risks at the
#'   row's points. On a first set of 8,670 test rows (8 to 1000 patients;
#'   skewed, bimodal and point-mass covariates, binary and ordinal splits,
#'   three links, risks .01 to .95) the total variation distance from the
#'   exact count law had a median of 6.1e-4 on its 5,040 rows of 50 to 1000
#'   patients and 1.1e-3 over all of them. Its worst on rows of 50 or more
#'   was .144, at 75 patients and risk .01 with a strongly right-skewed
#'   covariate; its worst over all rows was .19, on a row of 8 patients with
#'   strongly skewed covariates. On a second set of 3,000 random rows of 2 to
#'   6 whole strata (8 to 150 patients) the worst was .14 under the probit
#'   link and .17 under the complementary log-log link. These are examples,
#'   not bounds; for small rows use `"binomial_exact"` when the strata are
#'   known. The guarantees of the law (every count possible, a continuous
#'   gradient) hold where the variance is above the least an integer count
#'   of that mean can have. In floating point the law was checked against
#'   the exact one on rows of two patients only: over a grid of logits from
#'   -45 to 45, and at the logits 40 and 80, -20 and -40, and -800 and -801.
#'   The gradient is continuous but its curvature jumps where a row's
#'   expected count on either tail is a whole number. At or below that least variance the row is read as the
#'   least-variance law, a repair that [check_binomial2()] reports.
#' * `"binomial_exact"`: the exact Poisson binomial of a row given as strata
#'   ([set_strata()]). It is for a cohort whose joint profile counts are
#'   known: a count from the same cohort for one binary predictor qualifies;
#'   rounded means, separate margins or a table from another sample do not.
#'   Conditioning on a composition rebuilt from summaries leaves out the
#'   variance of the composition and is anti-conservative: in one example
#'   the count's variance was 1.8 under the fixed composition against 5.0
#'   when the patients were drawn at random.
#' * `"binomial2"`: the two-parameter binomial of `multinma`, kept for
#'   comparison with that package. It is not a normalized distribution.
#'
#' The rows of a subgroup table ([set_agd()], `subgroup`) are rows like
#' any other: each is read under the law chosen here, at its own size and
#' events and over its own integration points, the arm's covariate
#' distribution given the row's condition, each point weighted equally.
#' `NULL`, `"binomial_moments"` and `"binomial2"` read nothing else of a
#' row, so they read the rows of the fitted table as they read other rows.
#' `"binomial_exact"` reads rows given as strata, which the rows of a table
#' cannot be, and is refused with tables. The other tables and the overall
#' row of an arm are not in the likelihood: the fit says which, by table and
#' row, when it starts and when it is printed.
#' @name mlumr
#' @rdname mlumr
NULL
