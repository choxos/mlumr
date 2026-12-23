#' Compare the covariate distributions of the studies
#'
#' Measures, for every pair of studies in combined data, how similar their
#' covariate distributions are, before any model is fitted: by the overlap
#' effective sample size of a propensity score, by a distance between the
#' covariate means (standardized Euclidean or Mahalanobis), by the energy
#' distance between the whole distributions, or covariate by covariate by
#' standardized mean differences. Little overlap means that the comparison
#' of the two populations rests on extrapolation by the outcome model.
#'
#' @param data An `mlumr_data` object from [combine_data()]. When an
#'   aggregate study is present it needs integration points from
#'   [add_integration()].
#' @param method `"propensity"` (the default) for the overlap effective
#'   sample size, `"euclidean"` for the standardized Euclidean distance
#'   between the covariate means, `"mahalanobis"` for the Mahalanobis
#'   distance between them, `"energy"` for the normalized energy distance
#'   between the covariate distributions, or `"smd"` for the standardized
#'   mean difference of every covariate.
#' @param covariates Character vector of covariates to compare on, a subset
#'   of the covariates of `data`. `NULL` (the default) uses all of them.
#'
#' @details
#' **Where the numbers come from.** The SMDs, the Euclidean distance and the
#' variances of the Mahalanobis distance use one covariate at a time, so
#' they come from the moments of each margin: for a patient-level study the
#' sample mean and SD of its patients, for an aggregate study the mean and
#' SD of each declared distribution, the [distr()] calls of
#' [add_integration()], evaluated in each aggregate row. A Bernoulli margin
#' of prevalence `p` has variance `p (1 - p)`. The integration points enter
#' only where the joint distribution is needed: the correlations of the
#' Mahalanobis distance, the energy distance and the propensity overlap. So
#' the one-dimensional measures do not depend on `n_int`; the others depend
#' on it only as far as the points approximate the declared distributions.
#'
#' **Rows, masses and sizes.** A patient-level study of `n` patients
#' contributes its rows, each with mass `1 / n`. An aggregate study
#' contributes the integration points of its rows. Row `r` has the share
#' `w_r / sum(w)` of its study, where `w` is the weight the model gives the
#' row in the comparator population: the sample size (`outcome_n`) for
#' binomial and normal data, and for counts the rows' patients (`outcome_n`)
#' or their exposure (`outcome_E`), as `rate_row_weights` of [set_agd()]
#' declares; a
#' reconstructed survival arm is a single row, weighted by its number of
#' pseudo-patients when a study has several arms. Binary rows paired with
#' counts (see "Binary and count data together" in [mlumr()]) weigh by their
#' patients, or under `"exposure"` by their person-time, `outcome_n` times
#' the follow-up time, as the fit weighs them. These weights combine the rows
#' of a study. Within a row, the declared covariate means and SDs are read
#' as they are given: they describe the row's patients, or its person-time
#' if the study reports them that way. The two agree when every patient has
#' the same follow-up, and differ when follow-up differs across covariate
#' levels, since patients followed longer then weigh more in the
#' person-time. For counts, the moments,
#' the distances and the energy distance weight rows as the model does, by
#' their patients or by their exposure, while the propensity
#' overlap and its effective sample size weight them by patients
#' (`outcome_n` over the study's total), because the propensity model
#' classifies patients. Those patient shares are unknown, and both overlap
#' measures of the study's pairs are `NA`, when a study with several rows
#' does not give `outcome_n` for every row. Each of a row's
#' `n_int` points has mass `w_r / sum(w) / n_int`; on a row given as strata
#' ([set_strata()]) a point's mass is `w_r / sum(w)` times its stratum's
#' share of the row's patients, and the row's mean and covariance are those
#' of its strata (the covariance with the `n - 1` denominator). The masses
#' of every study sum to 1, and the moments of an aggregate study are those
#' of the mixture of its rows: mean `sum_r a_r mu_r` and covariance
#' `sum_r a_r (S_r + (mu_r - mu) (mu_r - mu)')`, with `a_r` the shares, so
#' the spread between subgroups counts. Splitting a row into identical rows
#' whose sizes add up to the original changes nothing. A study whose rows
#' are all given as strata and weighed by patients holds known patients,
#' and its moments are theirs:
#' the sums of squares within and between its rows are pooled and divided
#' by `n - 1` for its `n` patients, as for a patient-level study, so four
#' patients have one covariance however they are split into rows. The columns `n1` and
#' `n2` of the result are the study sizes from the studies table of
#' [summary.mlumr_data()]: patients, pseudo-patients, or the total
#' `outcome_n` of an aggregate study; `NA` when the data give no sample
#' size, as for an aggregate study whose rows carry no `outcome_n`.
#'
#' **Overlap effective sample size** (`method = "propensity"`). The rows of
#' the two studies are stacked and a logistic regression of the indicator of
#' the first study on the covariates is fitted with the masses above, which
#' sum to 1 in each study. The fitted model, and so `ps`, its inverse
#' logit, is then the propensity score of two populations of equal size,
#' and depends on the two distributions only: not on the study sizes, nor
#' on how many rows or points carry them. (Fitted with one weight per
#' patient and one per point, the slopes of this main-effects model would
#' move with the totals of the two studies, because the model is never
#' exactly true of the data; a shift of the intercept afterwards does not
#' undo that.) The overlap weight (Li, Morgan and Zaslavsky 2018) is
#' `o = 1 - ps` for a row of the first study and `o = ps` for a row of the
#' second. Each row stands for `c = n_j q` patients, its mass `q` times its
#' study's size `n_j`, so a patient counts 1, and the effective sample size
#' (Kish 1965) is `ESS = sum(c * o)^2 / sum(c * o^2)` over both studies. The
#' result is the percentage `ess_percent = 100 * ESS / (n1 + n2)` of the
#' patients of the pair: 100 for identical populations, near 0 for
#' populations that hardly overlap. A row's patients enter its sums once, so
#' dividing a point into identical smaller ones changes nothing, and the
#' percentage does not depend on `n_int` beyond how well the points
#' approximate the declared distributions. The swap of the two studies
#' gives the same percentage. When either study's size is unknown the
#' percentage is `NA`: it counts patients, and the data do not say how many
#' the study has. It is a model-based diagnostic: the overlap of two
#' populations as a main-effects logistic regression sees them.
#'
#' The column `c_statistic` is the c-statistic of the same fitted model: the
#' probability, with the masses of each study, that a row of `study1` has a
#' higher fitted linear predictor than a row of `study2`, ties counting one
#' half. It measures how well the covariates
#' tell the two studies apart: 0.5 means they cannot, 1 means complete
#' separation. Swapping the pair gives the same value. It is an in-sample
#' value of the same fitted model, so it is optimistic with many covariates
#' or few patients, and it rises above 0.5 by chance even for identical
#' populations sampled separately. For aggregate studies it depends on the
#' assumed correlation, like the overlap. It is reported as computed, also
#' below 0.5.
#'
#' The propensity model has main effects only, so it is blind to
#' differences in spread and correlation at equal means. Energy distance is
#' the measure that sees the whole distribution.
#'
#' **Separation.** When the fitted logistic regression puts every row on the
#' side of its own study (a linear predictor above 0 for every row of the
#' first study and below 0 for every row of the second), the samples are
#' completely separated: no combination of covariate values occurs in both,
#' every overlap weight tends to 0 and the ratio above is numerically
#' meaningless. The percentage is then reported as 0 with a warning (one for
#' all such pairs, naming the first five), also when a study's size is unknown: the samples have no
#' overlap whatever their sizes. Samples that are not separated can never
#' meet this rule, however little they overlap. Quasi-complete separation, where only some
#' rows have no counterpart in the other study (for example a binary
#' covariate that is 0 throughout one study), is not set to 0: those rows
#' get overlap weight 0 and the percentage measures the overlap of the rest.
#' Warnings of the logistic regression itself are not passed on.
#'
#' **Standardized Euclidean distance** (`method = "euclidean"`). Each study's
#' covariate means and SDs are those above: the sample mean and SD (dividing
#' by `n - 1`) of a patient-level study, and the mean and SD of the declared
#' mixture of an aggregate study. For each covariate the standardizing SD is
#' pooled over all studies in `data`, not only the pair:
#' `sqrt(weighted.mean(sd_j^2, n_j - 1))`, where `n_j` is the study's size
#' `n1` or `n2`. When any study's size is unknown every study gets the same
#' weight, `sqrt(mean(sd_j^2))`; the attribute `pooling` (`"n - 1"` or
#' `"equal"`) and the printed result say which. The distance is
#' `sqrt(sum(((mean_1 - mean_2) / sd)^2))` over the covariates. The SD of a
#' binary covariate is the SD of the proportion, used as it is. A covariate
#' whose pooled SD is zero is an error; so is one whose pooled SD is at most
#' `sqrt(.Machine$double.eps)` times its largest absolute study mean, the
#' rounding noise of a covariate that does not vary, a rule that does not
#' depend on units. The distance compares locations only, not spread or
#' joint structure.
#'
#' **Mahalanobis distance** (`method = "mahalanobis"`; Mahalanobis 1936).
#' `sqrt(t(d) %*% solve(S) %*% d)`, where `d` is the difference of the two
#' studies' covariate means and `S` is the within-study covariance matrix
#' pooled over all studies in `data` with the weights of the Euclidean
#' standardizing SD: `S = sum((n_j - 1) * S_j) / sum(n_j - 1)`, or the
#' plain mean of the `S_j` under equal pooling. `S_j` is the sample
#' covariance matrix of a patient-level study; for an aggregate study each
#' row's covariance has the declared SDs and the correlations of the row's
#' integration points, the joint quantity the points supply, combined over
#' the rows as above. The diagonal of `S` holds the squares of the Euclidean standardizing SDs, so with one
#' covariate the two distances are equal. The Mahalanobis distance does not
#' change when the covariates of every study are replaced by the same
#' invertible linear transformation of them; the Euclidean distance is
#' unchanged only by rescaling each covariate on its own. `S` is checked on
#' its correlation form `R` (`S` divided by the product of the SDs), so the
#' check does not depend on units: when the smallest eigenvalue of `R` is at
#' most `sqrt(.Machine$double.eps)` (about 1.5e-8) times the largest, `S` is
#' treated as singular. Some covariates are then, within the studies, a
#' linear combination of others (for example a binary covariate and its
#' complement), and the error names those with a loading above 0.001 in
#' absolute value in the eigenvectors of the small eigenvalues. Leave one of
#' them out with `covariates`.
#'
#' **Energy distance** (`method = "energy"`). Each covariate is divided by its
#' Euclidean standardizing SD, and the distance between two rows is the
#' Euclidean norm of the difference of their standardized covariates. With
#' the masses above, which sum to 1 within each study, `p_i` for the
#' rows `x_i` of the first study and `q_j` for the rows `y_j` of the second,
#' `E|X-Y| = sum_i sum_j p_i q_j |x_i - y_j|`, and `E|X-X'|` and `E|Y-Y'|`
#' are the same sums within one study, every pair of rows included: the
#' V-statistic of Székely and Rizzo (2013), here with masses. The
#' normalization makes splitting a row change nothing; the U-statistic,
#' which leaves out the pair of a row with itself, would not. The reported
#' value is the coefficient
#' `H = (2 E|X-Y| - E|X-X'| - E|Y-Y'|) / (2 E|X-Y|)` of Rizzo and Székely
#' (2016). Its numerator is the energy distance, which is 0 if and only if
#' the two distributions are identical (Székely and Rizzo 2013), so `H` lies
#' between 0 and 1 and is 0 only for identical distributions; it reads next
#' to the overlap percentage. Two samples drawn from one population have a
#' small positive `H`, which shrinks as the samples grow, so compare a value
#' with those of other pairs rather than with 0. The distances are summed in
#' blocks of about a million at a time, so memory stays bounded; time grows
#' with the product of the row counts.
#'
#' **Standardized mean differences** (`method = "smd"`). For each pair and
#' covariate, `smd = (mean_1 - mean_2) / sd`, with the means of `study1`
#' and `study2` above and the pooled SD over all studies that
#' standardizes the Euclidean distance (not the SD of the two groups alone).
#' The sign is that of `study1` minus `study2`, so swapping the pair flips
#' it. The SMDs of a pair form a vector whose Euclidean (L2) norm
#' `sqrt(sum(smd^2))` is the Euclidean distance; the sum of the absolute
#' SMDs (L1, Manhattan) or any other norm follows from the returned table in
#' one line, so they are not separate methods. The largest absolute SMD of
#' each pair (the Chebyshev, L-infinity, norm, and the usual balance
#' criterion) is printed and returned as the attribute `max_abs_smd`. For
#' the SMD as a balance diagnostic see Austin (2009); the line at 0.1 in the
#' plot marks a conventional threshold, not a test.
#'
#' **Categorical groups.** An indicator of a group declared with
#' [categorical()] in [add_integration()] takes the margin of its level from
#' the declaration: a Bernoulli margin with the level's probability, the
#' reference level taking the remainder.
#'
#' The result's attribute `category_levels` holds, for each study and each
#' declared group whose indicators are compared, the share of each level (the
#' reference under the group's `reference_label`), from the patients of a
#' patient-level study and from the points at their masses of an aggregate
#' one. The shares of a drawn row are those its points realize: under the
#' ranked construction each cumulative share is within `1 / (2 n_int)` of
#' the declared probability. With a nominal group, the
#' attribute `nominal_independence` holds the table of
#' [nominal_independence()] stored by [add_integration()], and the print
#' method shows the pairs with a clear association.
#'
#' **What each measure depends on.** The Euclidean distance and the SMDs
#' depend for an aggregate study on its declared margins only, not on the
#' correlation assumed in [add_integration()] nor on `n_int`. The
#' Mahalanobis distance depends on the assumed correlation through `S_j`.
#' The energy distance and the propensity overlap depend on the whole point
#' set, so on margins and correlation.
#'
#' **Data of the second shape** (see [combine_data()]). [add_integration()]
#' gives each aggregate study its own points, from its own [distr()] calls
#' and correlation, stored per aggregate row; every study has the same
#' `n_int`. The declared distributions are read from each study's own
#' specification in `integration_specs`, so those replaced through
#' `by_study` count. An aggregate study enters through all its rows,
#' whatever their treatment, each row weighted by its share of the study as
#' above. Rows of one arm that are subgroups mix in proportion to their
#' sizes. An arm reported by subgroup tables ([set_agd()]) enters as its
#' fitted table's rows, each drawn from the arm's distribution given its
#' condition and weighted by its patients: its masses, means and
#' covariance are all those of that mixture of points, which differs from
#' the declared distribution when the rows' shares differ from the shares
#' the declared distribution gives their conditions. An arm declared with
#' `subgroup_method = "joint"` enters as its reported cohort: the points of
#' the cells of its two tables, each cell at its expected share of the
#' cohort given the reported patient margins, from which its masses, means
#' and covariance all come. The arms of a
#' randomized study share its population: arms that
#' report the same covariate summaries carry identical points, so the study
#' enters as that one population however many arms it has and whatever
#' their sizes, and arms that report their own summaries enter as their
#' size-weighted mixture, the population of the whole study. Splitting a
#' row into rows with the same summaries, within one arm or across arms,
#' changes nothing when the sizes add up to the original. The study's
#' `n_j` above is its total over all its arms in the studies table.
#'
#' **Multiply imputed data.** `compare_populations()` takes one imputation
#' at a time: call it on `data$imputations[[k]]`, whose integration points
#' and specification are its own.
#'
#' @return A data frame of class `mlumr_population_comparison` with one row
#'   per pair of studies, in the order of the studies table: `study1`,
#'   `type1` (`"ipd"` or `"agd"`), `study2`, `type2`, the measure
#'   (`ess_percent` and `c_statistic`, `distance` for both distances, or
#'   `energy` for `H`), and `n1` and `n2`, the study sizes (`NA` when
#'   unknown). For `"smd"` there is one row per pair and covariate, with the
#'   columns `covariate` and `smd` in place of the measure. Attributes
#'   `method` and `covariates`; for `"propensity"`, `no_patient_shares`,
#'   the count studies whose rows have no known patient shares;
#'   `rate_row_weights`, for count studies of several aggregate rows, their
#'   weighting (`rate_row_weights` of [set_agd()]) and the discrepancy
#'   between their patient and exposure shares (`NULL` when there is none);
#'   for every method but `"propensity"`,
#'   `pooled_sd`, the standardizing SD of each covariate, and `pooling`,
#'   `"n - 1"` or `"equal"`; for `"smd"`, `max_abs_smd`, a data frame with
#'   `study1`, `study2`, `covariate` and `max_abs_smd`, the largest absolute SMD of each pair and
#'   the covariate it belongs to. Its `plot()` method draws the pairs as a
#'   heat map, or for `"smd"` the absolute SMDs by covariate, one point per
#'   pair (a Love plot).
#'
#' @references
#' Austin PC (2009). Balance diagnostics for comparing the distribution of
#' baseline covariates between treatment groups in propensity-score matched
#' samples. *Statistics in Medicine*, 28(25), 3083-3107.
#' \doi{10.1002/sim.3697}
#'
#' Kish L (1965). *Survey Sampling*. Wiley, New York.
#'
#' Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via propensity
#' score weighting. *Journal of the American Statistical Association*,
#' 113(521), 390-400. \doi{10.1080/01621459.2016.1260466}
#'
#' Mahalanobis PC (1936). On the generalised distance in statistics.
#' Reprinted in *Sankhya A*, 80(S1), 1-7 (2018).
#' \doi{10.1007/s13171-019-00164-5}
#'
#' Rizzo ML, Székely GJ (2016). Energy distance. *WIREs Computational
#' Statistics*, 8(1), 27-38. \doi{10.1002/wics.1375}
#'
#' Székely GJ, Rizzo ML (2013). Energy statistics: a class of statistics
#' based on distances. *Journal of Statistical Planning and Inference*,
#' 143(8), 1249-1272. \doi{10.1016/j.jspi.2013.03.018}
#'
#' @seealso [add_integration()], [check_integration()],
#'   [summary.mlumr_data()]
#' @export
#'
#' @examples
#' \dontrun{
#' dat <- combine_data(ipd, agd)
#' dat <- add_integration(
#'   dat,
#'   x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
#'   x2 = distr(qbern, prob = x2_mean)
#' )
#' compare_populations(dat)
#' compare_populations(dat, method = "euclidean", covariates = "x1")
#' compare_populations(dat, method = "energy")
#' plot(compare_populations(dat))
#' plot(compare_populations(dat, method = "smd"))
#' }
compare_populations <- function(data,
                                method = c("propensity", "euclidean",
                                           "mahalanobis", "energy", "smd"),
                                covariates = NULL) {
  .validate_mlumr_data_object(data)
  .require_covariates(data, "compare_populations",
                      "compares the studies' covariate distributions")
  method <- match.arg(method)
  covariates <- .resolve_comparison_covariates(covariates, data$covariates)
  .warn_upper_tail_replay(.stored_upper_tail(data), paste0(
    "compare_populations() reads the stored points, so the measures that ",
    "depend on the correlation describe the reversed one."
  ))
  studies <- .population_rows(data, covariates, method != "propensity")

  pairs <- utils::combn(length(studies), 2L)
  out <- data.frame(
    study1 = vapply(studies[pairs[1L, ]], `[[`, "", "study"),
    type1 = vapply(studies[pairs[1L, ]], `[[`, "", "type"),
    study2 = vapply(studies[pairs[2L, ]], `[[`, "", "study"),
    type2 = vapply(studies[pairs[2L, ]], `[[`, "", "type"),
    stringsAsFactors = FALSE
  )
  n1 <- vapply(studies[pairs[1L, ]], `[[`, numeric(1), "n")
  n2 <- vapply(studies[pairs[2L, ]], `[[`, numeric(1), "n")
  pooled_sd <- NULL
  pooling <- NULL
  max_abs_smd <- NULL
  shareless <- NULL
  if (method == "propensity") {
    shareless <- vapply(studies, function(s) anyNA(s$q), logical(1))
    shareless <- vapply(studies[shareless], `[[`, "", "study")
    fits <- apply(pairs, 2L, function(p) {
      .propensity_overlap(studies[[p[1L]]], studies[[p[2L]]])
    })
    out$ess_percent <- fits[1L, ]
    out$c_statistic <- fits[2L, ]
    .warn_separated(out[fits[3L, ] == 1, ], ncol(pairs))
  } else {
    pooled_cov <- .pooled_cov(studies)
    pooling <- attr(pooled_cov, "pooling")
    pooled_sd <- .pooled_sd(pooled_cov, studies, covariates)
    # Standardized mean differences, study1 minus study2: one column per pair.
    z <- matrix(vapply(seq_len(ncol(pairs)), function(k) {
      (studies[[pairs[1L, k]]]$mean - studies[[pairs[2L, k]]]$mean) / pooled_sd
    }, numeric(length(covariates))), nrow = length(covariates))
    if (method == "euclidean") {
      out$distance <- sqrt(colSums(z^2))
    } else if (method == "mahalanobis") {
      e <- .pooled_correlation_eigen(pooled_cov, pooled_sd, covariates)
      out$distance <- sqrt(colSums(crossprod(e$vectors, z)^2 / e$values))
    } else if (method == "energy") {
      out$energy <- .energy_coefficients(studies, pairs, pooled_sd)
    } else {
      out <- out[rep(seq_len(ncol(pairs)), each = length(covariates)), ]
      out$covariate <- rep(covariates, ncol(pairs))
      out$smd <- as.vector(z)
      rownames(out) <- NULL
      n1 <- rep(n1, each = length(covariates))
      n2 <- rep(n2, each = length(covariates))
      max_abs_smd <- data.frame(
        study1 = vapply(studies[pairs[1L, ]], `[[`, "", "study"),
        study2 = vapply(studies[pairs[2L, ]], `[[`, "", "study"),
        covariate = covariates[apply(abs(z), 2L, which.max)],
        max_abs_smd = apply(abs(z), 2L, max),
        stringsAsFactors = FALSE
      )
    }
  }
  out$n1 <- n1
  out$n2 <- n2
  # The shares of the levels of each declared categorical group, the
  # reference under its label.
  levels <- .categorical_level_shares(studies, .data_groups(data), covariates)
  .mlumr_result(out, "mlumr_population_comparison", method = method,
                category_levels = levels,
                nominal_independence = data$integration_specs$independence,
                covariates = covariates, pooled_sd = pooled_sd,
                pooling = pooling, max_abs_smd = max_abs_smd,
                no_patient_shares = shareless,
                rate_row_weights = .data_rate_row_table(data))
}

#' Check the `covariates` argument of compare_populations()
#' @noRd
.resolve_comparison_covariates <- function(covariates, available) {
  if (is.null(covariates)) return(available)
  if (!is.character(covariates) || !length(covariates) ||
        anyNA(covariates) || anyDuplicated(covariates)) {
    stop("`covariates` must be a character vector of distinct covariate ",
         "names, or NULL for all of them.", call. = FALSE)
  }
  unknown <- setdiff(covariates, available)
  if (length(unknown)) {
    stop(sprintf("Unknown covariate(s): %s. The data have: %s.",
                 paste(unknown, collapse = ", "),
                 paste(available, collapse = ", ")), call. = FALSE)
  }
  covariates
}

#' Covariate rows, masses and moments of every study
#'
#' One element per row of the studies table: `study`, `type`, `n` (sample
#' size, `NA` when unknown), `x` (a matrix with one column per covariate),
#' `q` (the within-study probability mass of each row of `x`, summing to 1),
#' and, when `moments` is `TRUE`, `mean` and `cov`, the study's covariate
#' means and covariance matrix. Patient-level rows each have mass `1 / n`
#' and sample moments; the integration points of an aggregate row share its
#' comparator-population share equally, and its moments come from the
#' declared distributions.
#' @noRd
.population_rows <- function(data, covariates, moments = TRUE) {
  studies <- summary(data)$studies
  if (nrow(studies) < 2L) {
    stop("compare_populations() needs at least two studies; the data have ",
         nrow(studies), ".", call. = FALSE)
  }
  lapply(seq_len(nrow(studies)), function(i) {
    study <- studies$study[[i]]
    rows <- if (studies$type[[i]] == "ipd") {
      .ipd_population_rows(data, study, covariates)
    } else {
      .agd_population_rows(data, study, covariates, moments)
    }
    c(list(study = study, type = studies$type[[i]], n = studies$n[[i]]),
      rows)
  })
}

#' @noRd
.ipd_population_rows <- function(data, study, covariates) {
  d <- data$ipd$data
  x <- as.matrix(d[d[[".study"]] == study, covariates, drop = FALSE])
  m <- colMeans(x)
  dev <- sweep(x, 2L, m)
  list(x = x, q = rep(1 / nrow(x), nrow(x)), mean = m,
       cov = crossprod(dev) / max(nrow(x) - 1, 1))
}

#' @noRd
.agd_population_rows <- function(data, study, covariates, moments = TRUE) {
  if (!isTRUE(data$has_integration)) {
    msg <- paste0(
      "Aggregate study '%s' has no integration points. Run add_integration() ",
      "first: an aggregate study enters through them."
    )
    stop(sprintf(msg, study), call. = FALSE)
  }
  agd <- data$agd$data
  idx <- which(agd[[".study"]] == study)
  X <- data$integration_points
  n_int <- dim(X)[2L]
  # The aggregate rows' own family: binary rows paired with counts weigh by
  # person-time in the model and by patients in the overlap.
  agd_family <- .agd_row_likelihood(data)
  timed <- .agd_rows_timed(data)
  share <- .agd_row_shares(agd[idx, , drop = FALSE], agd_family, data$arms,
                           timed = timed, study = study)
  share <- .subgroup_patient_shares(agd[idx, , drop = FALSE], share)
  points <- lapply(idx, function(r) {
    matrix(X[r, , covariates], nrow = n_int,
           dimnames = list(NULL, covariates))
  })
  # A row given as strata weighs its points by their counts (set_strata()).
  pw <- .point_weights(data$integration_counts)
  stratified <- if (is.null(pw)) {
    rep(FALSE, length(idx))
  } else {
    !is.na(data$integration_counts[idx, 1L])
  }
  within <- lapply(seq_along(idx), function(i) {
    if (stratified[[i]]) pw[idx[[i]], ]
  })
  # A joint arm is its reported cohort: the points of its cells at the
  # cohort's shares `q` (`.joint_mixture()`), which give its masses and its
  # moments alike.
  joint <- idx %in% .joint_rows(agd)
  for (i in which(joint)) {
    mix <- .joint_mixture(data$joint_cells[[as.character(idx[[i]])]],
                          "reported")
    points[[i]] <- mix$X[, covariates, drop = FALSE]
    within[[i]] <- mix$w
  }
  masses <- function(share) {
    unlist(Map(function(w, a) if (is.null(w)) rep(a / n_int, n_int) else w * a,
               within, share), use.names = FALSE)
  }
  if (!moments) {
    share <- .agd_patient_shares(agd[idx, , drop = FALSE], agd_family, share,
                                 timed = timed)
    return(list(x = do.call(rbind, points), q = masses(share)))
  }
  q <- masses(share)
  # A declared categorical group gives each indicator the Bernoulli margin
  # of its level.
  st <- data$integration_specs$studies[[study]]
  ds <- .covariate_distrs(st$ds, .spec_groups(st), data$covariates)
  if (is.null(ds) && !all(stratified)) {
    stop("These data store no integration specification to read the ",
         "declared distributions from; they were integrated by an earlier ",
         "version of mlumr. Rerun add_integration() on the data, then call ",
         "compare_populations() on the result.", call. = FALSE)
  }
  n_rows <- NULL
  if (!is.null(data$integration_counts)) {
    n_rows <- rowSums(data$integration_counts[idx, , drop = FALSE])
  }
  patient_shares <- !is.null(n_rows) && !anyNA(n_rows) &&
    isTRUE(all.equal(unname(share), unname(n_rows / sum(n_rows)),
                     tolerance = 1e-12))
  if (length(idx) && all(stratified) && patient_shares) {
    # Every row given as strata: the study's patients are known, and their
    # mean and covariance are taken as of a patient-level study, the sums of
    # squares within and between rows pooled over the n - 1 denominator of
    # all of them.
    x <- do.call(rbind, points)
    c_all <- as.vector(t(data$integration_counts[idx, , drop = FALSE]))
    n <- sum(c_all)
    m <- colSums(c_all * x) / n
    cov <- crossprod(sqrt(c_all) * sweep(x, 2L, m)) / max(n - 1, 1)
    return(list(x = x, q = q, mean = m, cov = cov))
  }
  # Each row's means and SDs are those of its declared distributions; the
  # points supply only the correlation, a joint quantity. A row of a
  # subgroup table holds its arm's points given its condition: its moments
  # are those of its points, so the arm's are those of the mixture of its
  # rows' points weighted by their patients, the masses `q` above.
  table_row <- !is.na(agd[[".subgroup"]] %||% rep(NA, nrow(agd)))[idx]
  rows <- Map(function(r, x, strat, sub, joint, wj) {
    # The strata are the row's patients: their own mean and covariance,
    # with the n - 1 denominator of a patient-level study.
    if (strat) {
      w <- pw[r, ]
      n <- sum(data$integration_counts[r, ])
      m <- colSums(w * x)
      cov <- crossprod(sqrt(w) * sweep(x, 2L, m)) * n / max(n - 1, 1)
      return(list(mean = m, cov = cov))
    }
    if (sub) {
      m <- colMeans(x)
      return(list(mean = m, cov = crossprod(sweep(x, 2L, m)) / nrow(x)))
    }
    if (joint) {
      m <- colSums(wj * x)
      return(list(mean = m, cov = crossprod(sqrt(wj) * sweep(x, 2L, m))))
    }
    row <- as.list(agd[r, , drop = FALSE])
    m <- vapply(covariates, function(k) {
      .distr_moments(ds[[k]], row, k, study)
    }, numeric(2))
    corr <- .grid_correlation(x)
    list(mean = m[1L, ], cov = corr * outer(m[2L, ], m[2L, ]))
  }, idx, points, stratified, table_row, joint, within)
  # The study is the mixture of its rows: the spread between the row means
  # adds to the covariance within them.
  mean <- Reduce(`+`, Map(`*`, lapply(rows, `[[`, "mean"), share))
  cov <- Reduce(`+`, Map(function(r, a) {
    a * (r$cov + tcrossprod(r$mean - mean))
  }, rows, share))
  list(x = do.call(rbind, points), q = q, mean = mean, cov = cov)
}

#' Mean and SD of one declared distribution in one aggregate row
#'
#' In closed form for the discrete laws that have one
#' (`.closed_moments()`). A continuous margin by `.continuous_moments()`.
#' Another margin on separate values from `P(X > k)` at every level `k` of
#' its support (`.distr_level_tail()`): the mean is the lower end plus the
#' sum of each step times the probability above it. A margin declared with
#' `lower.tail = FALSE` is read on the lower tail, which has the same
#' distribution. Stops, naming the covariate and
#' the study, when the variance is shown to be infinite or cannot be
#' established.
#' @noRd
.distr_moments <- function(d, row, covariate, study) {
  q <- function(u) eval_distr(d, u, row)
  out <- tryCatch({
    closed <- .closed_moments(d, row)
    if (!is.null(closed)) {
      closed
    } else if (get_distribution_type(d, data = row) == "continuous") {
      .continuous_moments(d, row, q)
    } else {
      lv <- .distr_level_tail(d, row)
      if (!length(lv$k)) {
        c(lv$lo, 0)
      } else {
        # The increments of `x` and of its square over the levels.
        above <- c(lv$k, lv$hi) - lv$lo
        gain <- sum(diff(above) * lv$upper)
        c(lv$lo + gain, sum(diff(above^2) * lv$upper) - gain^2)
      }
    }
  }, error = function(e) "unresolved")
  if (identical(out, "infinite")) {
    msg <- paste0(
      "The declared distribution of covariate '%s' in aggregate study '%s' ",
      "has an infinite variance: its tail falls off too slowly. Leave the ",
      "covariate out with `covariates`."
    )
    stop(sprintf(msg, covariate, study), call. = FALSE)
  }
  if (!is.numeric(out) || !all(is.finite(out)) || out[[2L]] < 0) {
    msg <- paste0(
      "The mean and SD of the declared distribution of covariate '%s' in ",
      "aggregate study '%s' could not be established: its variance is ",
      "infinite or converges too slowly to compute. Leave the covariate out ",
      "with `covariates`."
    )
    stop(sprintf(msg, covariate, study), call. = FALSE)
  }
  c(out[[1L]], sqrt(out[[2L]]))
}

#' Mean and variance of a discrete margin with a closed form
#'
#' Read off the parameters, so that a support cut at a quantile never
#' decides them: a prevalence of 1e-13 is a variable, not a constant.
#' @return `c(mean, variance)`, or `NULL` for another quantile function or
#'   for parameters that are not single valid numbers.
#' @noRd
.closed_moments <- function(d, row) {
  is_fun <- function(f) identical(d$qfun, f)
  if (!any(vapply(list(qbern, .qcategorical_level, stats::qbinom,
                       stats::qpois, stats::qgeom, stats::qnbinom),
                  is_fun, logical(1)))) {
    return(NULL)
  }
  a <- lapply(d$args, eval_distr_arg, data = row, enclos = d$envir)
  out <- if (is_fun(qbern)) {
    c(a$prob, a$prob * (1 - a$prob))
  } else if (is_fun(.qcategorical_level)) {
    p <- .categorical_masses(a$prob, a$reference %||%
                               "first")[[a$level + 1L]]
    c(p, p * (1 - p))
  } else if (is_fun(stats::qbinom)) {
    a$size * a$prob * c(1, 1 - a$prob)
  } else if (is_fun(stats::qpois)) {
    c(a$lambda, a$lambda)
  } else if (is_fun(stats::qgeom)) {
    (1 - a$prob) / a$prob * c(1, 1 / a$prob)
  } else {
    mu <- a$mu %||% (a$size * (1 - a$prob) / a$prob)
    c(mu, mu + mu^2 / a$size)
  }
  if (length(out) == 2L && all(is.finite(out)) && all(out >= 0)) out
}

#' The levels of a declared margin that takes separate values
#'
#' `P(X > k)` at every level `k` from the lower end of the support to the
#' level below its upper end, each found by bisection on the quantile
#' function read on its lower tail; the support is cut at the quantiles
#' `1e-12` and `1 - 1e-12`. Levels that are not all whole numbers are those
#' of `.distr_levels()`.
#' @return A list: `lo` and `hi` (the ends of the support), `k` (the levels
#'   below `hi`, empty for a margin with one value) and `upper`
#'   (`P(X > k)`).
#' @noRd
.distr_level_tail <- function(d, row) {
  q <- .tail_reader(d, row, TRUE) %||% function(u) eval_distr(d, u, row)
  lo <- q(1e-12)
  hi <- q(1 - 1e-12)
  if (hi <= lo) {
    return(list(lo = lo, hi = lo, k = numeric(0), upper = numeric(0)))
  }
  if (!.whole_numbers(q(.probe_points()))) {
    lv <- .distr_levels(d, row)
    n <- length(lv$support)
    return(list(lo = lv$support[[1L]], hi = lv$support[[n]],
                k = lv$support[-n], upper = rev(cumsum(rev(lv$prob)))[-1L]))
  }
  k <- seq(lo, hi - 1)
  a <- rep(0, length(k))
  b <- rep(1, length(k))
  for (i in 1:60) {
    mid <- (a + b) / 2
    below <- q(mid) <= k
    a[below] <- mid[below]
    b[!below] <- mid[!below]
  }
  list(lo = lo, hi = hi, k = k, upper = 1 - (a + b) / 2)
}

#' Quantile function of a declared margin read on a given tail
#'
#' A margin has the same distribution whichever tail it is declared on, by
#' `lower.tail` or by the default of that formal, and add_integration()
#' draws every margin on its lower tail (`.read_lower_tail()`). So it is
#' read on the tail asked for, the declaration replaced. `NULL` when the
#' quantile function has no named `lower.tail` formal to take it; one that
#' only accepts `...` may ignore it.
#' @noRd
.tail_reader <- function(d, row, lower.tail) {
  if (!"lower.tail" %in% names(formals(d$qfun))) return(NULL)
  d$args$lower.tail <- lower.tail
  function(u) eval_distr(d, u, row)
}

#' Mean and variance of a continuous declared margin
#'
#' Each half of the distribution is integrated over the normal score `z` of
#' its own tail probability, `|z| <= 30` (tail probability `p_c`, about
#' 4.9e-198), so that no quantile is lost to the rounding of `u` near 1;
#' below `p_c` some quantile functions lose accuracy (stats::qt() at small
#' `df` is off by 7e-4 in `p`).
#' With a named `lower.tail` formal the halves are read on the lower and
#' the upper tail by `.tail_reader()`. Only a named formal is taken as
#' honored, since a function that merely accepts `...` may ignore it and
#' return the same half twice. Without one, the upper half is integrated
#' over `u` in (0.5, 1), where the quadrature stops on a divergent integral
#' itself, and it is resolved down to the spacing of doubles below 1.
#'
#' The mass beyond `p_c` is added from the tail index `xi` of each tail
#' read through tail probabilities: the slope of `log|x - median|` against
#' `-log p` between `p = 1e-100` and `p_c`. A tail with quantiles
#' `x ~ C p^(-xi)` has a finite `k`th moment if and only if `k xi < 1`, and
#' then `int_0^p_c x^k dp = x(p_c)^k p_c / (1 - k xi)`. For a light tail
#' (normal, gamma, lognormal, logistic) the slope is near 0 and falls as `p`
#' does, and the remainder is far below the precision of the rest. A slope
#' that rises from the decade range 1e-50 to 1e-100 to the one beyond marks
#' a tail heavier than any power (the exponential of a t variable), whose
#' moments are infinite or at least cannot be bounded this way. Returns
#' `"infinite"` when `2 xi` exceeds 1 by more than 1e-3 on a slope that
#' moves by at most 1e-3 between the two ranges, and for [qlogt()] at a
#' finite `df`; `"unresolved"` within 1e-3 of 1, for a slope above 1/2 that
#' is still falling, for a rising slope, or when a quantile there is not
#' finite; and otherwise `c(mean, variance)`.
#' @noRd
.continuous_moments <- function(d, row, q) {
  # The exponential of a t variable has no finite moment at any finite df,
  # which its quantiles cannot show when df is large. distr() has already
  # named positional and partial arguments after the formals they match.
  if (identical(d$qfun, qlogt) && !is.null(d$args[["df"]]) &&
        all(is.finite(eval_distr_arg(d$args[["df"]], row, d$envir)))) {
    return("infinite")
  }
  lower <- .tail_reader(d, row, TRUE)
  honored <- !is.null(lower)
  tails <- if (honored) list(lower, .tail_reader(d, row, FALSE)) else list(q)
  lim <- 30
  p_c <- stats::pnorm(-lim)
  med <- q(0.5)
  # Local tail slopes over (1e-50, 1e-100) and (1e-100, p_c), by tail.
  slopes <- vapply(tails, function(qq) {
    p <- c(1e-50, 1e-100, p_c)
    # Floored so that a margin with no spread has slope 0, not NaN.
    x <- log(pmax(abs(qq(p) - med), .Machine$double.xmin))
    diff(x) / -diff(log(p))
  }, numeric(2))
  if (!all(is.finite(slopes))) return("unresolved")
  xi <- slopes[2L, ]
  # Infinite only on a settled slope; a falling one (a lognormal with a
  # large sdlog) may still drop below 1/2 further out.
  settled <- abs(xi - slopes[1L, ]) <= 1e-3
  if (any(2 * xi > 1 + 1e-3 & settled)) return("infinite")
  if (any(2 * xi > 1 - 1e-3) || any(xi - slopes[1L, ] > 1e-4)) {
    return("unresolved")
  }
  # The integral of f(x) = (x - center)^k over one tail: up to p_c by
  # quadrature, beyond it from the tail index.
  tail_integral <- function(qq, k, center, xi_tail) {
    body <- stats::integrate(function(z) {
      (qq(stats::pnorm(-z)) - center)^k * stats::dnorm(z)
    }, 0, lim, rel.tol = 1e-10, subdivisions = 1000L)$value
    edge <- qq(p_c) - center
    body + sign(edge)^k * exp(k * log(abs(edge)) + log(p_c)) / (1 - k * xi_tail)
  }
  whole <- function(k, center) {
    upper <- if (honored) {
      tail_integral(tails[[2L]], k, center, xi[[2L]])
    } else {
      stats::integrate(function(u) (q(u) - center)^k, 0.5, 1,
                       rel.tol = 1e-10, subdivisions = 1000L)$value
    }
    tail_integral(tails[[1L]], k, center, xi[[1L]]) + upper
  }
  m <- whole(1, 0)
  c(m, whole(2, m))
}

#' Correlation matrix of one aggregate row's integration points
#'
#' A covariate constant on the points (a prevalence of 0 or 1, or a rare
#' level the points miss) gets correlation 0 with the others.
#' @noRd
.grid_correlation <- function(x) {
  r <- suppressWarnings(stats::cor(x))
  r[is.na(r)] <- 0
  diag(r) <- 1
  r
}

#' Shares of the comparator population of the rows of one aggregate study
#'
#' The weight a fitted model gives each row in the comparator population:
#' the sample size, or the number of pseudo-patients of a reconstructed
#' survival arm (from the arms table, one row per arm). Count rows, and
#' binary rows paired with counts, weigh as their declaration says
#' (`rate_row_weights` of set_agd(), resolved by `.rate_target_weights()`):
#' by their patients, or by their person-time (the exposure, or `n` times the
#' follow-up time for binary rows), as the fit weighs them. `family` is the
#' aggregate data's, and `timed` whether its rows are binary rows paired
#' with counts (`.agd_rows_timed()`). One row needs none; set_agd() and
#' combine_data() already require the weight of several rows. Every row of
#' the study enters, whatever its arm.
#' @param study The study's label, for the messages.
#' @noRd
.agd_row_shares <- function(rows, family, arms = NULL, timed = FALSE,
                            study = NULL) {
  if (nrow(rows) == 1L) return(1)
  field <- get_family_config(family)$comp_weight_field
  # Each factor is scaled to its largest value first, so that neither a
  # product nor the sum overflows when person-time is huge.
  unit <- function(v) as.numeric(v) / max(as.numeric(v))
  w <- if (is.null(field)) {
    unit(arms$n[match(rows[[".arm"]], arms$arm)])
  } else if (timed || .is_count_family(family)) {
    what <- sprintf("study %s", study %||% rows[[".study"]][[1L]])
    .rate_target_weights(rows, rep(1L, nrow(rows)), rep(what, nrow(rows)),
                         timed = timed, scaled = TRUE)
  } else {
    unit(rows[[".n"]])
  }
  w / sum(w)
}

#' Patient shares of the rows of one aggregate study
#'
#' The propensity overlap weights each row by its patients. Count rows, and
#' binary rows paired with counts, declared `rate_row_weights = "exposure"`
#' are weighted by person-time in the model, so their shares are
#' `outcome_n / sum(outcome_n)` instead, and `NA` when a row of a study with
#' several rows has no `outcome_n`. Other rows' model shares already count
#' patients.
#' @noRd
.agd_patient_shares <- function(rows, family, share, timed = FALSE) {
  by_exposure <- (.is_count_family(family) || timed) &&
    all(.rate_row_mode(rows) == "exposure")
  if (nrow(rows) == 1L || !by_exposure) {
    return(share)
  }
  n <- if (".n" %in% names(rows)) as.numeric(rows[[".n"]]) else NA_real_
  if (anyNA(n)) return(rep(NA_real_, nrow(rows)))
  n <- n / max(n)
  n / sum(n)
}

#' Overlap ESS percentage and c-statistic of one pair of studies
#'
#' The logistic regression is fitted with each study's masses summing to 1,
#' so its slopes depend on the two distributions only, not on how many rows
#' or patients either has. The percentage counts patients: `NA` when either
#' study's size is unknown. Both are `NA` when either study's rows have no
#' known patient shares.
#' @noRd
.propensity_overlap <- function(a, b) {
  if (anyNA(a$q) || anyNA(b$q)) return(c(NA_real_, NA_real_, 0))
  y <- rep(c(1, 0), c(nrow(a$x), nrow(b$x)))
  q <- c(a$q, b$q)
  # quasibinomial gives the binomial estimates without the warning about
  # non-integer case weights; the fit's other warnings are not passed on.
  fit <- suppressWarnings(stats::glm.fit(
    cbind(1, rbind(a$x, b$x)), y, weights = q,
    family = stats::quasibinomial(),
    control = stats::glm.control(epsilon = 1e-12, maxit = 100)
  ))
  eta <- fit$linear.predictors
  c_statistic <- .c_statistic(eta, y, q)
  # Every row on its own study's side: the fitted line separates the samples.
  if (all((eta > 0) == (y == 1))) {
    return(c(0, c_statistic, 1))
  }
  if (is.na(a$n) || is.na(b$n)) return(c(NA_real_, c_statistic, 0))
  ps <- stats::plogis(eta)
  o <- ifelse(y == 1, 1 - ps, ps)
  # Each row stands for its share of its study's patients.
  cm <- c(a$n * a$q, b$n * b$q)
  c(100 * sum(cm * o)^2 / ((a$n + b$n) * sum(cm * o^2)), c_statistic, 0)
}

#' One warning for the completely separated pairs of a comparison
#' @param pairs The rows of the result for those pairs.
#' @param compared The number of pairs compared.
#' @noRd
.warn_separated <- function(pairs, compared) {
  n <- nrow(pairs)
  if (n == 0L) return(invisible(NULL))
  named <- sprintf("'%s' and '%s'", pairs$study1, pairs$study2)
  if (n == 1L) {
    msg <- sprintf(paste0(
      "Studies %s are completely separated by their covariates: no ",
      "combination of covariate values occurs in both. Their overlap ESS ",
      "percentage is reported as 0."
    ), named)
  } else {
    msg <- sprintf(paste0(
      "%d of the %d pairs of studies compared are completely separated by ",
      "their covariates: no combination of covariate values occurs in both ",
      "studies of a pair. Their overlap ESS percentage is reported as 0. ",
      "The pairs: %s%s."
    ), n, compared, paste(utils::head(named, 5L), collapse = ", "),
    if (n > 5L) sprintf(", and %d more", n - 5L) else "")
  }
  warning(msg, call. = FALSE)
}

#' Case-weighted c-statistic of a fitted linear predictor
#'
#' The weighted probability that a row of the modeled study (`y == 1`) has a
#' higher linear predictor than a row of the other, ties counting one half,
#' divided by the product of the two weight totals. The linear predictor,
#' not the probability, so that near separation no false ties appear. Sorted
#' tie groups and cumulative weights: O(n log n), no n1 by n2 matrix.
#' @noRd
.c_statistic <- function(eta, y, cw) {
  group <- match(eta, sort(unique(eta)))
  w1 <- as.vector(rowsum(cw * (y == 1), group))
  w0 <- as.vector(rowsum(cw * (y == 0), group))
  below0 <- cumsum(w0) - w0
  sum(w1 * (below0 + 0.5 * w0)) / (sum(cw[y == 1]) * sum(cw[y == 0]))
}

#' Within-study covariance matrix pooled over all studies
#'
#' Weighted by `n_j - 1`, with `n_j` the sample size of the studies table;
#' with equal weights when any study's size is unknown. The attribute
#' `pooling` says which: `"n - 1"` or `"equal"`.
#' @noRd
.pooled_cov <- function(studies) {
  n <- vapply(studies, `[[`, numeric(1), "n")
  equal <- anyNA(n)
  k <- if (equal) rep(1, length(n)) else n - 1
  out <- Reduce(`+`, Map(function(s, kj) s$cov * kj, studies, k)) / sum(k)
  attr(out, "pooling") <- if (equal) "equal" else "n - 1"
  out
}

#' Standardizing SD per covariate, pooled over all studies
#' @noRd
.pooled_sd <- function(pooled_cov, studies, covariates) {
  pooled <- sqrt(diag(pooled_cov))
  scale <- apply(abs(do.call(rbind, lapply(studies, `[[`, "mean"))), 2L, max)
  zero <- !is.finite(pooled) |
    pooled <= sqrt(.Machine$double.eps) * scale
  if (any(zero)) {
    msg <- paste0(
      "The pooled SD of covariate(s) %s is zero: the covariate does not vary ",
      "within any study, so it cannot standardize a distance. Leave it out ",
      "with `covariates`."
    )
    named <- paste(sQuote(covariates[zero], FALSE), collapse = ", ")
    stop(sprintf(msg, named), call. = FALSE)
  }
  stats::setNames(pooled, covariates)
}

#' Eigen decomposition of the pooled within-study correlation matrix
#'
#' Refuses a matrix whose smallest eigenvalue is at most sqrt(eps) times its
#' largest, naming the covariates that load on the small eigenvalues.
#' @noRd
.pooled_correlation_eigen <- function(pooled_cov, pooled_sd, covariates) {
  R <- pooled_cov / outer(pooled_sd, pooled_sd)
  diag(R) <- 1
  e <- eigen(R, symmetric = TRUE)
  small <- e$values <= sqrt(.Machine$double.eps) * e$values[[1L]]
  if (any(small)) {
    load <- rowSums(abs(e$vectors[, small, drop = FALSE])) > 1e-3
    msg <- paste0(
      "The pooled within-study covariance matrix of the covariates is ",
      "singular or nearly so: covariates %s are, within the studies, a ",
      "linear combination of one another, so the Mahalanobis distance is ",
      "not defined. Leave one of them out with `covariates`."
    )
    named <- paste(sQuote(covariates[load], FALSE), collapse = ", ")
    stop(sprintf(msg, named), call. = FALSE)
  }
  e
}

#' Normalized energy distance H of every pair of studies
#'
#' Covariates divided by the pooled SDs, case weights normalized to sum to 1
#' within each study (the V-statistic). Each study's own term is computed
#' once.
#' @noRd
.energy_coefficients <- function(studies, pairs, pooled_sd) {
  scaled <- lapply(studies, function(s) {
    list(x = sweep(s$x, 2L, pooled_sd, "/"), p = s$q)
  })
  within <- vapply(scaled, function(a) .mean_distance(a, a), numeric(1))
  apply(pairs, 2L, function(k) {
    between <- .mean_distance(scaled[[k[1L]]], scaled[[k[2L]]])
    # Both studies a single point, the same one: identical distributions.
    if (between == 0) return(0)
    (2 * between - within[[k[1L]]] - within[[k[2L]]]) / (2 * between)
  })
}

#' Case-weighted mean Euclidean distance between the rows of two studies
#'
#' `sum_i sum_j a$p[i] b$p[j] |a$x[i, ] - b$x[j, ]|`, over blocks of rows of
#' `a` holding about `cells` distances each, so memory stays bounded. The
#' squared differences are summed covariate by covariate, which keeps the
#' distance of two close rows accurate.
#' @noRd
.mean_distance <- function(a, b, cells = 1e6) {
  size <- max(1L, floor(cells / nrow(b$x)))
  total <- 0
  for (start in seq(1L, nrow(a$x), by = size)) {
    i <- start:min(start + size - 1L, nrow(a$x))
    d2 <- 0
    for (k in seq_len(ncol(a$x))) {
      d2 <- d2 + outer(a$x[i, k], b$x[, k], "-")^2
    }
    total <- total + sum(a$p[i] * (sqrt(d2) %*% b$p))
  }
  total
}

#' @rdname compare_populations
#' @param x An `mlumr_population_comparison` object.
#' @param digits Number of decimal places to print.
#' @param ... Unused.
#' @export
print.mlumr_population_comparison <- function(x, digits = 2, ...) {
  method <- attr(x, "method")
  cat(switch(
    method,
    propensity = paste("Overlap effective sample size (percent of the",
                       "patients of the pair) and c-statistic"),
    euclidean = "Standardized Euclidean distance between covariate means",
    mahalanobis = paste("Mahalanobis distance between covariate means",
                        "(pooled within-study covariance)"),
    energy = paste("Normalized energy distance H between covariate",
                   "distributions (0 when identical, at most 1)"),
    smd = "Standardized mean differences (study1 minus study2)"
  ), "\n", sep = "")
  cat("Covariates:", paste(attr(x, "covariates"), collapse = ", "), "\n\n")
  .print_rounded(x, digits)
  .print_rate_row_table(attr(x, "rate_row_weights"), lead = TRUE)
  agd <- any(c(x$type1, x$type2) == "agd")
  unknown <- unique(c(x$study1[is.na(x$n1)], x$study2[is.na(x$n2)]))
  if (method == "propensity") {
    if (agd) {
      cat("\nAn aggregate study enters through its integration points, each",
          "standing for its share\nof the study's patients (n1, n2).\n")
    }
    shareless <- attr(x, "no_patient_shares")
    if (length(shareless)) {
      cat("ess_percent and c_statistic are NA for a pair with a count study ",
          "whose rows do not all\ngive outcome_n (",
          paste(shareless, collapse = ", "), "): the propensity model weights ",
          "each row by its patients.\n", sep = "")
    }
    unknown <- setdiff(unknown, shareless)
    if (length(unknown)) {
      cat("ess_percent is NA for a pair with a study of unknown size (",
          paste(unknown, collapse = ", "), "): the percentage counts ",
          "patients.\n", sep = "")
    }
    .print_nominal_association(attr(x, "nominal_independence"))
    return(invisible(x))
  }
  if (method == "smd") {
    cat("\nLargest absolute SMD of each pair:\n")
    .print_rounded(attr(x, "max_abs_smd"), digits)
  }
  if (agd) {
    cat("\nAggregate studies: means and SDs of the declared distributions",
        "(distr() in add_integration())")
    cat(switch(method,
               mahalanobis = ";\ncorrelations from the integration points.\n",
               energy = ";\ndistributions from the integration points.\n",
               ".\n"))
  }
  pooling <- if (identical(attr(x, "pooling"), "equal")) {
    sprintf("equal study weights; size unknown: %s",
            paste(unknown, collapse = ", "))
  } else {
    "study weights n - 1"
  }
  cat(if (!agd) "\n", "Standardizing SD (", pooling, "): ",
      paste(sprintf("%s %s", names(attr(x, "pooled_sd")),
                    format(attr(x, "pooled_sd"), digits = 3)),
            collapse = ", "), "\n", sep = "")
  .print_nominal_association(attr(x, "nominal_independence"))
  invisible(x)
}

#' Print a data frame with its numeric columns rounded and no row names
#' @noRd
.print_rounded <- function(x, digits) {
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], round, digits = digits)
  print(df, row.names = FALSE)
}

#' @rdname compare_populations
#' @export
plot.mlumr_population_comparison <- function(x, ...) {
  method <- attr(x, "method")
  if (method == "smd") return(.love_plot(x))
  prop <- method == "propensity"
  value <- x[[switch(method, propensity = "ess_percent", energy = "energy",
                     "distance")]]
  side <- .population_labels(x)
  labels <- unique(unlist(side))
  df <- data.frame(
    study1 = factor(c(side[[1L]], side[[2L]], labels), levels = labels),
    study2 = factor(c(side[[2L]], side[[1L]], labels), levels = rev(labels)),
    value = c(value, value, rep(if (prop) 100 else 0, length(labels)))
  )
  places <- if (method == "energy") 2 else 1
  ggplot2::ggplot(df, ggplot2::aes(x = .data$study1, y = .data$study2,
                                   fill = .data$value)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = format(round(.data$value, places),
                                                   nsmall = places)),
                       size = 3) +
    ggplot2::scale_fill_gradient(
      name = switch(method, propensity = "ESS %", energy = "Energy H",
                    "Distance"),
      low = if (prop) "#F2F2F2" else "#3B6B9A",
      high = if (prop) "#3B6B9A" else "#F2F2F2",
      limits = switch(method, propensity = c(0, 100), energy = c(0, 1), NULL)
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#' Labels of the two populations of each pair: the study, and the type of its
#' data where a patient-level and an aggregate study share one label
#' @return A list of two character vectors.
#' @noRd
.population_labels <- function(x) {
  study <- c(x$study1, x$study2)
  type <- c(x$type1, x$type2)
  shared <- study %in% intersect(study[type == "ipd"], study[type == "agd"])
  label <- ifelse(shared, sprintf("%s (%s)", study,
                                  ifelse(type == "ipd", "IPD", "AgD")), study)
  first <- seq_along(x$study1)
  list(label[first], label[-first])
}

#' Love plot of the absolute SMDs: one row per covariate, one point per pair
#' @noRd
.love_plot <- function(x) {
  side <- .population_labels(x)
  df <- data.frame(
    covariate = factor(x$covariate, levels = rev(attr(x, "covariates"))),
    smd = abs(x$smd),
    pair = paste(side[[1L]], "vs", side[[2L]])
  )
  ggplot2::ggplot(df, ggplot2::aes(x = .data$smd, y = .data$covariate,
                                   color = .data$pair)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey60") +
    ggplot2::geom_vline(xintercept = 0.1, linetype = "dashed",
                        color = "grey40") +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::labs(x = "Absolute standardized mean difference", y = NULL,
                  color = "Pair") +
    ggplot2::theme_minimal(base_size = 11)
}
