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
#' `"binomial_exact"` reads the whole counts of a row's strata, so a row
#' without strata is accepted only when its declared design shows it
#' homogeneous (no covariate that can vary in it); a grid of equal points is
#' not evidence. Its cost is the number of terms of the truncated
#' convolution per evaluation of the log density.
#' @noRd
.check_agd_likelihood_rows <- function(data, agd_likelihood) {
  if (agd_likelihood == "binomial2") {
    .check_binomial2_rows(data)
    .warn_binomial2_few_nonevents(data)
  } else if (agd_likelihood == "binomial_exact") {
    .check_exact_rows(data)
    .check_exact_cost(data)
  }
  invisible(TRUE)
}

#' Refuse rows without strata that the exact likelihood cannot read
#' @noRd
.check_exact_rows <- function(data) {
  stratified <- seq_len(nrow(data$agd$data)) %in% data$agd$strata$.row
  vary <- apply(.agd_row_spread(data, x_int = NULL), 1L, any)
  bad <- which(!stratified & vary)
  if (!length(bad)) return(invisible(TRUE))
  stop("`agd_likelihood = \"binomial_exact\"` reads the whole counts of a ",
       "row's strata, and ", .binomial2_row_names(data, bad), " ",
       if (length(bad) == 1L) "has" else "have",
       " none while the declared covariates can vary within ",
       if (length(bad) == 1L) "it" else "them",
       ". Give the rows' joint profile counts with set_strata(), or use ",
       "agd_likelihood = NULL or \"binomial_moments\".", call. = FALSE)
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
#' Above `2e5` terms per evaluation of the log density a warning, above
#' `getOption("mlumr.exact_max_terms", 5e6)` an error; both name the
#' heaviest rows. The limits are provisional: they are not yet timed.
#' @noRd
.check_exact_cost <- function(data) {
  s <- data$agd$strata
  if (is.null(s)) return(invisible(0))
  r <- .as_count_integer(data$agd$data[[".r"]])
  rows <- sort(unique(s$.row))
  terms <- vapply(rows, function(k) {
    .exact_row_terms(s$.count[s$.row == k], r[k])
  }, numeric(1))
  total <- sum(terms)
  limit <- getOption("mlumr.exact_max_terms", 5e6)
  if (total <= 2e5) return(invisible(total))
  heavy <- rows[order(terms, decreasing = TRUE)][seq_len(min(3L, length(rows)))]
  msg <- sprintf(paste0(
    "`agd_likelihood = \"binomial_exact\"` takes about %s terms per ",
    "evaluation of the log density, most in %s."
  ), format(total, big.mark = ","), .binomial2_row_names(data, heavy))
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
#'   row's points. On test rows the total variation distance from the exact
#'   count law had a median of 6.1e-4 on rows of 50 to 1000 patients and
#'   1.1e-3 over all rows; the worst was .144, at 75 patients and risk .01
#'   with a strongly right-skewed covariate. On rows of 8 to 30 patients with
#'   strongly skewed covariates the worst was .19 (8 patients), and widely
#'   separated risks at 8 patients reached .14 to .17. These are examples,
#'   not bounds; for such rows use `"binomial_exact"` when the strata are
#'   known. The guarantees of the law (every count possible, a continuous
#'   gradient) hold where the variance is above the least an integer count
#'   of that mean can have. At or below it the row is read as that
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
#' @name mlumr
#' @rdname mlumr
NULL
