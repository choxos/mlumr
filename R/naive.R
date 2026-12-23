#' Naive unadjusted indirect comparison
#'
#' Compute an unadjusted (naive) indirect treatment comparison by comparing
#' crude outcomes from the IPD and AgD without any covariate adjustment.
#' The index outcome remains marginal over the index-study population and the
#' comparator outcome remains marginal over the comparator population. The
#' contrast therefore has no single standardized target population. It returns
#' the link-scale contrast plus the two observed marginal outcomes and available
#' natural-scale contrasts. [mlumr()] on data without covariates is the
#' Bayesian analogue.
#'
#' The two arms are observed directly, so their intervals are exact: the
#' Clopper-Pearson interval for a binomial proportion and the Garwood interval
#' for a Poisson rate, pooled across aggregate rows. The arm standard errors
#' and the contrasts use the boundary pseudo-count `(r + 0.5) / (n + 1)` when
#' an arm has zero or all events, or 0.5 events for a zero Poisson count; the
#' reported crude proportions and rates are unchanged. The link-scale
#' contrast, the log risk ratio and the risk difference get Wald intervals,
#' whose coverage is approximate. A risk difference lies in \[-1, 1\], so
#' its interval is bounded there; that leaves its coverage as it is, since
#' the bounds cut off only values no risk difference takes.
#'
#' Count rows weighted by their patients (`rate_row_weights = "patients"`,
#' the default of [set_agd()]): the comparator rate of several rows is the
#' rate of the comparator's patients, the rows' rates weighted by their
#' patients, so the naive contrast compares the index study's crude rate
#' with the rate its comparator population would have, row by row, as
#' reported. Its interval is then the gamma interval of Fay and Feuer
#' (1997), which is not exact; it is the Garwood interval when the rows'
#' patients are in proportion to their exposures. Rows weighted by their
#' exposures have the crude rate pooled across them. Binary rows paired
#' with counts keep their schedule-based rate, a constant rate fitted to
#' their risks by their follow-up times, whatever their weighting. With
#' negative binomial counts every rate interval is approximate.
#'
#' Scale note: `$estimate` is the contrast on the scale of the link, where
#' the null is 0. For a binomial outcome it is the difference of the
#' link-transformed proportions: under the default logit link
#' `exp(result$estimate)` is the odds ratio, under the cloglog link it is the
#' ratio of `-log(1 - p)`, and under the probit link it has no ratio scale.
#' The binomial risk ratio is `exp(result$log_rr)`. For a count outcome
#' `exp(result$estimate)` is the rate ratio, for a normal outcome
#' `$estimate` is the mean difference, and for survival
#' `exp(result$estimate)` is the hazard ratio. In [marginal_effects()] the
#' binomial `lor` is a log odds ratio, comparable with `$estimate` under the
#' logit link, while its risk, rate and hazard ratios are on the natural
#' scale, where the null is 1: compare the risk ratio with
#' `exp(result$log_rr)`.
#'
#' @param data An `mlumr_data` object from [combine_data()], or multiply
#'   imputed data, whose per-imputation results are pooled by Rubin's rules
#'   (see the section on multiple imputation)
#' @param link Link function. For binomial: `"logit"` (default), `"probit"`,
#'   or `"cloglog"`. For normal and count outcomes: ignored (identity/log always used).
#'   For data with more than two treatments or studies it is checked and does
#'   not change the effects, which are those of [marginal_effects()].
#'   For survival: ignored (an unadjusted proportional-hazards log hazard
#'   ratio is returned; see the section on survival outcomes). For
#'   patient-level and aggregate data of two families: `NULL` or `"log"`;
#'   where one side is binary, also `"cloglog"`, which names the same
#'   reading on the shared rate. `"logit"` and `"probit"` are refused, and
#'   so is `"cloglog"` for negative binomial patients beside Poisson rows or
#'   Poisson patients beside negative binomial rows. If `NULL`, uses the
#'   canonical default. For ordered outcomes: the link of the shift row,
#'   `"logit"` (default), `"probit"` or `"cloglog"`; the crude rows do not
#'   depend on it (see the section on ordered outcomes).
#' @param conf_level Confidence level for the interval (default 0.95)
#' @param pool,weights For data with more than two treatments or studies:
#'   `pool = "none"` (default) gives one contrast per pair of arms, and
#'   `pool = "treatment"` pools the arms of each treatment with `weights`,
#'   as [marginal_effects()] takes them: `"n"`, numbers named by study, or a
#'   data frame with columns `treatment`, `study` and a numeric `weight`.
#'   Weights are required when a treatment has several arms. See the section
#'   on several treatments.
#' @param rmst_horizon For survival data with more than two treatments or
#'   studies: the restriction time of the RMST rows. Defaults to the rule of
#'   [mlumr()], the smallest over the study arms of each arm's largest
#'   observed time, censored or not, so that a fit of the same data reports
#'   the RMST to the same time under every `intercepts` and `aux_by`. A
#'   horizon past an arm's follow-up warns and names the arm.
#' @param aux_regression Not used: `naive()` has no covariates, so the shape
#'   regression of [mlumr()] has nothing to act on, and a formula here is
#'   refused with that reason. [stc()] takes it.
#'
#' @section Several treatments or studies:
#' For data of more than two treatments or studies (see [combine_data()]) in
#' the binomial, normal, poisson and negbinomial families, the result is a
#' table with the rows, effects and scales of [marginal_effects()] for a fit
#' of the same data: for each pair of treatments, the earlier in the data
#' (A) against the later (B), one contrast per pair of an A arm and a B arm,
#' as `h(A) - h(B)` on the effect's scale `h`: the log odds ratio, the risk
#' difference and the risk ratio for the binomial family (whatever `link`),
#' the mean difference for the normal family and the rate ratio for counts.
#' Each arm's crude outcome is that of its own data, formed as for the two
#' arms of the two-treatment comparison, with the same standard errors, so
#' every row compares two populations without covariate adjustment and says
#' so. With `pool = "treatment"` the arms of each treatment are pooled on
#' the effect's scale, `sum_j a_j h(A_j) - sum_l b_l h(B_l)` with the
#' weights normalized within each treatment, which is the mean of the pair
#' contrasts with pair weights `a_j b_l`; a pooled ratio is a weighted
#' geometric mean, and `averaged_on` names the scale averaged.
#'
#' The arms are independent, and a contrast is a difference of two arm
#' scores, so contrasts that share an arm covary through it: the `vcov`
#' attribute holds the covariance of all the rows, and a pooled row's
#' standard error comes from it. For a ratio (`RR`) the estimate and the
#' interval are ratios and `se` is that of the log ratio, the scale of
#' `vcov`. For the negative binomial family the dispersion is estimated
#' once from every patient-level arm, with one rate per arm and the exposure
#' offset, which is the two-treatment model when there is one such arm; with
#' none, or none with events, it is not estimated, and the standard errors
#' and intervals that need it are `NA`, with a warning; the
#' `se_poisson_limit` column gives, in those rows, the standard error at the
#' Poisson limit, without the variation the dispersion adds: a lower bound,
#' from which no interval is formed.
#'
#' The result has class `mlumr_naive_network`: a data frame with columns
#' `variable`, `effect`, `treatment_a`, `study_a`, `treatment_b`, `study_b`,
#' `contrast`, `population` (`NA`: there is no target), `averaged_on` when
#' pooled, `estimate`, `se`, `lower`, `upper`, `adjustment` and `note`, and
#' attributes `vcov`, `weights` (when pooled), `arms` (each arm's crude
#' outcome), `phi`, `family` and `conf_level`. With `pool = "treatment"`
#' every row is pooled, so an arm of weight zero is read by no row and
#' nothing of it is estimated: not its summary (`NA`, with `in_rows` false
#' in `arms`) nor, for the negative binomial, its share of the dispersion.
#' Multiply imputed data of this shape are pooled by Rubin's rules (see the
#' section on multiple imputation).
#'
#' Survival data of this shape give the effects of [marginal_effects()] for
#' a survival fit: the hazard ratio (`HR`), the RMST difference (`RMSTD`)
#' and the RMST ratio (`RMSTR`), the last two to `rmst_horizon`, which the
#' `horizon` column and the `rmst_horizon` attribute hold. The hazard
#' ratios are those of one proportional-hazards model of every arm compared,
#' with the arm as a factor and one baseline hazard (the treatment as a
#' factor when each treatment has one arm), as [mlumr()] has with
#' `aux_by = "none"`: the Cox model, or where a time is left- or
#' interval-censored the piecewise-constant baseline of the two-treatment
#' comparison, which `method` and `knots` attributes name. The arms'
#' coefficients covary, and `vcov` carries their covariance. It also holds
#' the covariance of the hazard ratios with the RMST rows, which read the
#' same patients: from the change of the Cox coefficients and of the
#' Kaplan-Meier RMST per unit weight of each patient, scaled to the
#' reported standard errors. Under the piecewise-constant baseline that
#' covariance is not estimated and those entries are `NA`. A partial
#' likelihood monotone in a coefficient, or a fit that did not converge, is
#' refused, as with two treatments. The RMST of each arm is that of its own
#' nonparametric estimate, Kaplan-Meier with delayed entry where the arm
#' has it, or Turnbull for left- or interval-censored times, as
#' [survival::survfit()] gives it with its standard error; past an arm's
#' last time the estimate stays at its last value. An arm with nobody at
#' risk for part of the time before the horizon, as when every patient
#' enters late, has no such estimate of survival from time zero: its RMST
#' rows are `NA`, with a warning that says when. The Turnbull estimate
#' does not take delayed entry, so an arm with both has no RMST and its RMST
#' rows are `NA`. Every arm compared needs an event. The rows compare the
#' arms' own populations, as for the other families: a fit's hazard ratio
#' and RMST are standardized to a target population, which a crude
#' comparison has not. With two treatments in this shape the hazard ratio
#' is that of the two-treatment comparison.
#'
#' @section Ordered categorical outcomes:
#' Ordered outcomes (`family = "ordered"` in [set_ipd()] and [set_agd()])
#' are always data of the second shape, so the result is the table of the
#' section on several treatments, for two treatments or more, with two more
#' columns, `cut` and `category`. Cut `k` lies between categories `k` and
#' `k + 1`, and an arm's exceedance `Q_a(k)` there is the share of its
#' patients in category `k + 1` or above (the `cut` label "at least" that
#' category). The `LOR`, `RD` and `RR` rows at a cut are the rows the binary
#' comparison gives for the dichotomy at that cut, with its boundary
#' pseudo-count and its aggregate rows as strata, whatever `link`. The
#' `RD_CATEGORY` rows are the differences of the category probabilities
#' `Q_a(j - 1) - Q_a(j)`, with `Q_a(0) = 1` and `Q_a(C) = 0`.
#'
#' A row compares only what its arms report. An aggregate row whose `NA`
#' merges two categories does not report the boundary between them, so an
#' arm gives a cut only where every one of its rows reports that boundary,
#' and a category only where every row reports both of its boundaries; the
#' other rows are `NA`, with a note naming the arm. `summary()` shows each
#' arm's counts on the partition all its rows report, and the `exceedance`
#' attribute each arm's exceedance at each cut, with the Clopper-Pearson
#' interval of its pooled counts.
#'
#' Covariance. The patients of a row are a multinomial sample, so its
#' exceedances at cuts `k <= l` covary as `(Q(l) - Q(k) Q(l)) / n`; the rows
#' of an arm are pooled by their patients, as strata, and rows of different
#' arms are independent. The `vcov` attribute holds the covariance of every
#' row of the table: across cuts and categories, between pairs that share an
#' arm, and through pooling. An exceedance of 0 or 1 is read at the
#' pseudo-count `(r + 0.5) / (n + 1)` of its arm for its score and its
#' variance, at every cut, so the corrected exceedances are still those of a
#' distribution and their covariance stays positive semidefinite.
#'
#' The `LINK_EFFECT` rows are the shift of one cumulative link model of
#' every arm in the rows, `P(Y > k) = F(mu_a - c_k)`, with an intercept
#' `mu_a` per arm and cut points `c_1 = 0 < c_2 < ...` shared by the arms,
#' fitted by maximum likelihood to the arms' patients and reported groups;
#' a row is `mu_a - mu_b`. Under the logit link this is the proportional odds
#' model, and `exp()` of the row is its common odds ratio; under the probit
#' and cloglog links it is a location shift on the scale of that link (the
#' cloglog model is the one [MASS::polr()] fits with `method = "loglog"`).
#' The cut points are shared, so arms outside a pair inform its shift.
#' The shift is the estimate of a working model with shared cut points, and
#' its standard error does not assume that this model holds.
#' [marginal_effects()] has no counterpart of these rows. Their standard
#' error is the sandwich one, each row's scores centered within it, and it
#' is the variance that covaries with the crude rows, which read the same
#' counts. The `shift` attribute holds the
#' intercepts, the cut points and their model-based covariance (the inverse
#' observed information). With two categories the row is the binary
#' comparison's link contrast of the corrected proportions. Where the model
#' has no finite maximum, as when every patient of an arm is in the highest
#' category, the rows are `NA` with the reason, a warning says so, and the
#' crude rows are reported.
#'
#' @section Patient-level and aggregate data of two families:
#' The patient-level and the aggregate data may be of two families that
#' share one rate, the pairs [mlumr()] fits: binary patients followed for a
#' time `follow_up` against Poisson rows, Poisson patients against binary
#' rows with a follow-up, negative binomial patients against Poisson rows,
#' and Poisson patients against negative binomial rows. The result is that
#' of the count family, `"poisson"` for the first two and `"negbinomial"`
#' for the last two. With two treatments `result$estimate` is the log rate
#' ratio, so `exp(result$estimate)` is the rate ratio; with several, the
#' table's `RR` rows are already rate ratios, and `se` is that of the log
#' ratio in both.
#'
#' A binary side is read under a constant hazard. An arm of rows of `n_k`
#' patients, `r_k` of them with the event by the time `t_k`, has the log
#' rate of the intercept-only binomial model with the complementary log-log
#' link and offset `log(t_k)`, fitted by maximum likelihood to the rows'
#' counts (one row per patient for patient-level data). At one common time
#' this is the rate `-log(1 - p) / t` of the pooled proportion `p`. Patient
#' rows take the model variance of the log rate, and aggregate rows the
#' variance of fixed strata, each row's proportion observed independently;
#' the two agree for a single row. An arm with no events, or with the event
#' in every patient, is read once at `(r + 0.5) / (n + 1)` of its pooled
#' counts, and its crude rate is reported as 0 or `Inf`; with an infinite
#' crude rate the rate difference and its standard error and interval are
#' `NA`, while the rate ratio uses the corrected rate. The interval of a
#' binary arm's rate is the exact Clopper-Pearson interval carried to the
#' rate at one time, and the Wald interval of the log rate at several. Each
#' aggregate row enters through its `r` events of `n` patients and its
#' `t`, with the ordinary binomial working variance.
#'
#' Negative binomial patients beside Poisson rows: the dispersion is
#' estimated from the patients as for the negative binomial family and adds
#' to their arm only; the rows have the Poisson variance. Poisson patients
#' beside negative binomial rows: the patients carry no information on the
#' dispersion and `naive()` does not estimate it from the rows' totals, so
#' the point estimates are reported while the standard errors and intervals
#' that need the dispersion are `NA`, `phi` is `NA`, and a warning names the
#' arms. Beside them the result gives the standard errors at the Poisson
#' limit, as for negative binomial counts.
#'
#' Two limits of scope hold for a binary side. Its rows are taken to be
#' disjoint groups of patients. Its `exposure` is the planned person-time
#' `sum(n * t)`, not the person-time at risk, which events shorten. With
#' several treatments, every arm is read as here and the table reports rate
#' ratios.
#'
#' @section Normal-family weighting:
#' Across multiple AgD rows the normal-family comparator mean here is
#' population weighted using `outcome_n`, matching the Bayesian ML-UMR
#' comparator-population estimand. `outcome_n` is required when there is more
#' than one row; a single row has weight one. The comparator-mean variance
#' combines independent, mutually exclusive strata as `sum(w^2 * se^2)` using
#' normalized population weights. The same weighting applies to [stc()].
#'
#' @section Survival outcomes:
#' For right-censored data, with or without delayed entry, the result is the
#' log hazard ratio of a Cox model with the treatment as its only covariate,
#' and `$method` is `"cox"`. The median survival times are Kaplan-Meier ones;
#' where an arm has nobody at risk at first, because every patient enters
#' late, its median is that of patients who survive to the first entry, and
#' a warning says so. The partial likelihood needs exact event times,
#' so where a time is left- or interval-censored the same proportional-hazards
#' model is fitted by maximum likelihood with a piecewise-constant baseline
#' hazard in place of the unspecified one, and `$method` is `"pexp"`. Its
#' knots (up to seven, and no more than half the number of events) are at
#' quantiles of where the pooled events are: an exact time, or the middle
#' of the interval a time is known to. The result holds them as `knots`.
#' On exact times this model approaches the Cox model as its knots
#' multiply; it is not the same estimator. The median survival times are
#' then those of the nonparametric (Turnbull) estimate for interval-censored
#' data, and are not estimated for an arm with delayed entry. That estimate
#' gives each of its intervals a mass but does not say where in the interval
#' the mass lies, so where the survival curve reaches one half inside an
#' interval the data are compatible with any median in it:
#' [survival::survfit()] reports its midpoint, `median_interval` holds the
#' interval (`NA` where the median is a single time), and the printed result
#' says so. The comparison needs an
#' event in each arm, and is refused where the censoring leaves the hazard
#' ratio unidentified. Both models have one baseline hazard for the two arms,
#' as [mlumr()] has with `aux_by = "none"`, so `naive()` has no `aux_by`;
#' the median survival times are each arm's own.
#'
#' @section Negative binomial counts:
#' For `family = "negbinomial"` the crude rates and their contrasts are those
#' of the Poisson family; the standard errors allow for the extra variation.
#' A comparator row reports one total count, which says little about the
#' dispersion of the counts it sums, so the dispersion `phi` is estimated
#' from the index patients (the negative binomial model with an intercept
#' and the exposure offset, fitted by maximum likelihood) and taken to hold
#' in the comparator study, with a row's exposure divided equally
#' among its `outcome_n` patients. That model has no covariates, so variation
#' in rate that covariates would explain counts as extra variation, and its
#' `phi` is typically smaller than the one [stc()] estimates. The variance of
#' a log rate is then
#' `1 / events + sum(e^2) / (phi * sum(e)^2)` over the arm's patient
#' exposures `e`. `phi` is used as if known, so the intervals are somewhat
#' narrow in a small index study. Where the patients' counts are no more
#' variable than a Poisson model allows, the estimate of `1 / phi` is zero
#' and the result is the Poisson one. With no events in the index IPD, or
#' where no maximum of the likelihood over the dispersion is found, the
#' dispersion is not estimated: `phi` is `NA`, a warning says so, and the
#' standard errors and intervals that need it are `NA`, as are those of
#' Poisson patients beside negative binomial rows; the point estimates are
#' reported. Beside each such `NA` the result gives the standard error at
#' the Poisson limit, without the variation the dispersion adds
#' (`se_poisson_limit` for the log rate ratio, `rd_se_poisson_limit` for the
#' rate difference; a column `se_poisson_limit` of a table): a lower bound,
#' from which no interval is formed. The result holds `phi`; each limit
#' of an arm interval is the wider of the exact Poisson limit and the Wald
#' limit on the log scale, since the exact Poisson interval does not allow
#' for the extra variation. The comparator rows are taken to share one
#' baseline rate. [stc()] treats the family the same way, with the
#' dispersion of its covariate model.
#'
#' @section Multiple imputation:
#' With multiply imputed data (see [imputations()]) the comparison is
#' computed in each imputation and pooled by Rubin's rules: the estimate is
#' the mean of the `m` estimates, its variance the total
#' `T = W + (1 + 1/m) B` of the mean within-imputation variance `W` and the
#' between-imputation variance `B`, and its interval uses the t distribution
#' with Rubin's (1987) degrees of freedom `(m - 1) (1 + 1/r)^2`, where
#' the ratio `r` is `(1 + 1/m) B / W`. The intervals here use normal quantiles, so the
#' complete-data degrees of freedom are infinite and the Barnard and Rubin
#' (1999) degrees of freedom are Rubin's. Every estimate with a standard
#' error is pooled this way, and its interval is replaced where it is a Wald
#' interval; an interval that is not a Wald interval and differs between
#' imputations is `NA`, since averaging interval limits does not give an
#' interval. A number that differs between imputations and has no standard
#' error is averaged (Rubin's point estimate) and named in `$mi$averaged`;
#' anything else that differs is `NULL`. The limits and values not pooled are
#' named in `$mi$unpooled`.
#' `$mi$pooled` holds, per
#' pooled quantity, `estimate`, `within` (`W`), `between` (`B`), `total`
#' (`T`), `df`, `lambda` (`(1 + 1/m) B / T`, the share of the total variance
#' due to the missing data), and `lower` and `upper`, the limits the result
#' reports for the quantity (`NA` where it reports none); `$imputations`
#' holds the `m` results. `naive()` reads no covariates, so its estimates are the same
#' in every imputation and `B` is 0.
#'
#' Data with more than two treatments or studies give a table, and every
#' row of it is pooled: its estimate on the scale of `vcov` (the log of a
#' ratio, the effect itself otherwise) is the mean over imputations, its
#' variance the total `W + (1 + 1/m) B`, and its interval the t interval on
#' its own degrees of freedom, as for one scalar; a ratio is shown as the
#' exponential of the pooled log and a risk difference is bounded to
#' `[-1, 1]`. The `vcov` attribute is the total covariance of all the rows,
#' `W + (1 + 1/m) B` with `W` the mean of the imputations' `vcov` and `B`
#' the covariance of their rows across imputations; it has no degrees of
#' freedom of its own. Rows pooled over arms (`pool = "treatment"`) are
#' linear in the pair rows on that scale, so they equal the same pooling
#' of the pooled pairs. A row that some imputation cannot give is `NA`,
#' with that imputation's note. The `mi` attribute holds, per row, the
#' within, between and total variances, the degrees of freedom, `lambda`
#' and the fraction of missing information `fmi`. A row with an estimate in
#' every imputation but no standard error in some (survival [stc()] with
#' `n_boot = 0`, an unknown negative binomial dispersion) has the pooled
#' estimate and no variance, interval, degrees of freedom or `fmi`, and its
#' row and column of `vcov` are `NA`; its `between` is kept, and is not a
#' standard error; an attribute that differs
#' between imputations is averaged where it is a number (named in
#' `mi$averaged`) and `NULL` otherwise (named in `mi$unpooled`, as the
#' outcome models of [stc()] are), and the `imputations` attribute holds
#' the `m` tables.
#'
#' @section Joint arms:
#' An arm declared with `subgroup_method = "joint"` in [set_agd()] reports
#' its events overall and by two one-way subgroup tables of the same
#' patients. `naive()` reads its overall row, the cohort's crude outcome,
#' exactly as for the arm declared without its tables: the two tables split
#' the same patients two ways, so they carry no further information on the
#' arm's crude outcome, and reading them as well would count its patients
#' twice. They are not reported as contrasts of their own: a crude contrast
#' of a subgroup against a whole patient-level arm compares two different
#' populations twice over, and the subgroup comparison that adjusts for the
#' split is that of [mlumr()]. The message on subgroup tables, and the
#' `left_out` attribute of a table, name the tables.
#'
#' @return An object of class `mlumr_naive`; for data with more than two
#'   treatments or studies, one of class `mlumr_naive_network` (see the
#'   section on several treatments).
#' @export
#'
#' @examples
#' \dontrun{
#' result <- naive(dat)
#' print(result)
#' }
#'
#' # Three treatments: A and B with patient-level data, C aggregate only.
#' ipd <- lapply(c("A", "B"), function(trt) {
#'   set_ipd(data.frame(trt = trt, study = paste0("S", trt),
#'                      y = rep(c(0, 1, 1, 0, 1), 8),
#'                      x = sin(seq_len(40) + (trt == "B"))),
#'           "trt", "y", "x", study = "study")
#' })
#' agd <- set_agd(data.frame(trt = "C", study = "SC", n = 120, r = 50,
#'                           x_mean = 0.1, x_sd = 0.7),
#'                "trt", outcome_n = "n", outcome_r = "r",
#'                cov_means = "x_mean", cov_sds = "x_sd", study = "study")
#' dat3 <- combine_data(ipd, agd)
#' naive(dat3)
naive <- function(data, link = NULL, conf_level = 0.95,
                  pool = c("none", "treatment"), weights = NULL,
                  rmst_horizon = NULL, aux_regression = NULL) {

  if (inherits(data, "mlumr_mi_data")) {
    return(.mi_benchmark(naive, match.call(), environment()))
  }
  if (!is.null(aux_regression)) {
    stop("naive() fits no covariates, so a shape regression ",
         "(`aux_regression`) has nothing to act on: its baseline is each ",
         "arm's own, or one shared, with no covariate in it. Use stc() or ",
         "mlumr() for a shape that depends on covariates.", call. = FALSE)
  }
  .validate_mlumr_data_object(data)
  .require_classic_shape(data, "naive")
  .note_subgroup_tables(data)
  .refuse_network_arguments(
    data, c("pool", "weights", "rmst_horizon")[
      c(!missing(pool), !is.null(weights), !is.null(rmst_horizon))
    ]
  )
  if (.is_network_data(data) && identical(data$family, "survival")) {
    return(.naive_network_survival(data, conf_level, pool, weights,
                                   rmst_horizon))
  }
  if (!is.null(rmst_horizon)) {
    stop("`rmst_horizon` applies to survival data.", call. = FALSE)
  }
  if (identical(data$family, "ordered")) {
    return(.naive_ordered(data, link, conf_level, pool, weights))
  }
  if (.is_network_data(data)) {
    return(.naive_network(data, link, conf_level, pool, weights))
  }

  family <- data$family %||% "binomial"
  # A pair of families reports the count family of the rate they share.
  if (.is_likelihood_pair(family, .agd_row_likelihood(data))) {
    family <- .resolve_likelihoods(data, link, verbose = FALSE)$family
  }
  ipd <- data$ipd$data
  agd <- data$agd$data
  z <- .z_from_conf_level(conf_level)

  out <- switch(
    family,
    binomial = .naive_binomial(data, ipd, agd, link, conf_level, z),
    normal = .naive_normal(data, ipd, agd, conf_level, z),
    poisson = ,
    negbinomial = .naive_count(data, ipd, agd, conf_level, z, family),
    survival = .naive_survival(data, conf_level, z),
    stop("Unsupported outcome family.", call. = FALSE)
  )

  class(out) <- c("mlumr_naive", "list")
  out
}


#' Naive comparison for binomial outcomes
#' @noRd
.naive_binomial <- function(data, ipd, agd, link, conf_level, z) {
  link_info <- check_link("binomial", link)
  link_resolved <- link_info$link

  n_index <- nrow(ipd)
  n_comparator <- sum(agd[[".n"]])
  p_index <- mean(ipd[[".outcome"]])
  p_comparator <- sum(agd[[".r"]]) / n_comparator
  p_index_effect <- bound_probability(p_index, n_index)
  p_comparator_effect <- bound_probability(p_comparator, n_comparator)

  estimate <- link_fun(p_index_effect, link_resolved) -
    link_fun(p_comparator_effect, link_resolved)

  # Boundary-corrected, so an all-events or no-events arm keeps its variance.
  p_index_se <- sqrt(p_index_effect * (1 - p_index_effect) / n_index)
  # Several aggregate rows are strata: the variance of their size-weighted
  # proportion is sum(w_k^2 p_k (1 - p_k) / n_k).
  row_p <- agd[[".r"]] / agd[[".n"]]
  row_w <- .normalize_weights(agd[[".n"]])
  # The boundary correction uses the pooled n, so equivalent tabulations of
  # one arm agree; the row-level variance keeps heterogeneous strata apart.
  row_p_effect <- bound_probability(row_p, n_comparator)
  var_p_comparator_effect <- sum(
    row_w^2 * row_p_effect * (1 - row_p_effect) / agd[[".n"]]
  )
  var_link_index <- binomial_link_variance(
    p_index_effect, n_index, link_resolved
  )
  var_link_comparator <- link_derivative_response(
    p_comparator_effect, link_resolved
  )^2 * var_p_comparator_effect
  se <- sqrt(var_link_index + var_link_comparator)
  # Boundary-corrected on the absolute scale too.
  p_comparator_se <- sqrt(var_p_comparator_effect)
  # The arms are observed directly, so their intervals are exact.
  p_index_ci <- .clopper_pearson_interval(sum(ipd[[".outcome"]]), n_index,
                                          conf_level)
  p_comparator_ci <- .clopper_pearson_interval(sum(agd[[".r"]]), n_comparator,
                                               conf_level)
  rd <- p_index - p_comparator
  rd_se <- sqrt(p_index_se^2 + p_comparator_se^2)
  log_rr <- log(p_index_effect) - log(p_comparator_effect)
  log_rr_se <- sqrt(
    (1 - p_index_effect) / (n_index * p_index_effect) +
      var_p_comparator_effect / p_comparator_effect^2
  )

  list(
    estimate = estimate,
    link_effect = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "binomial",
    link = link_resolved,
    p_index = p_index,
    p_index_se = p_index_se,
    p_index_lower = p_index_ci$lower,
    p_index_upper = p_index_ci$upper,
    p_comparator = p_comparator,
    p_comparator_se = p_comparator_se,
    p_comparator_lower = p_comparator_ci$lower,
    p_comparator_upper = p_comparator_ci$upper,
    rd = rd,
    rd_se = rd_se,
    rd_lower = max(rd - z * rd_se, -1),
    rd_upper = min(rd + z * rd_se, 1),
    log_rr = log_rr,
    log_rr_se = log_rr_se,
    log_rr_lower = log_rr - z * log_rr_se,
    log_rr_upper = log_rr + z * log_rr_se,
    n_index = n_index,
    n_comparator = n_comparator,
    data = data
  )
}


#' Naive comparison for normal outcomes
#' @noRd
.naive_normal <- function(data, ipd, agd, conf_level, z) {
  mean_index <- mean(ipd[[".outcome"]])
  n_index <- nrow(ipd)
  if (n_index < 2L) {
    stop("The naive normal benchmark needs at least two IPD observations to ",
         "estimate the index-mean variance; ", n_index, " supplied.",
         call. = FALSE)
  }
  var_index <- var(ipd[[".outcome"]]) / n_index

  if (nrow(agd) > 1L && is.null(agd[[".n"]])) {
    stop("`outcome_n` is required for multiple normal AgD rows.", call. = FALSE)
  }
  agd_weights <- agd[[".n"]] %||% 1
  w_norm <- .normalize_weights(agd_weights)
  mean_comparator <- sum(w_norm * agd[[".y"]])
  var_comparator <- sum(w_norm^2 * agd[[".se"]]^2)

  estimate <- mean_index - mean_comparator
  se <- sqrt(var_index + var_comparator)
  mean_index_se <- sqrt(var_index)
  mean_comparator_se <- sqrt(var_comparator)

  list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "normal",
    mean_index = mean_index,
    mean_index_se = mean_index_se,
    mean_index_lower = mean_index - z * mean_index_se,
    mean_index_upper = mean_index + z * mean_index_se,
    mean_comparator = mean_comparator,
    mean_comparator_se = mean_comparator_se,
    mean_comparator_lower = mean_comparator - z * mean_comparator_se,
    mean_comparator_upper = mean_comparator + z * mean_comparator_se,
    n_index = n_index,
    data = data
  )
}


#' Naive comparison for count outcomes
#'
#' The crude rates and their contrasts are the same for both count families.
#' The negative binomial family adds, to the variance of each arm's log rate,
#' the variation of its patients beyond the Poisson: `sum(m^2) / phi` over
#' the patients' means `m`, which are proportional to their exposures when
#' the arm has one rate. `1 / phi` comes from the index patients and is zero
#' for the Poisson family. Where the dispersion is not estimated the
#' standard errors that need it are `NA`, and the result also holds them at
#' the Poisson limit, with no variation beyond the Poisson
#' (`se_poisson_limit`, `rd_se_poisson_limit`): lower bounds.
#' @param poisson_limit Read a dispersion that is not estimated as none.
#' @noRd
.naive_count <- function(data, ipd, agd, conf_level, z, family,
                         poisson_limit = FALSE) {
  # Each arm is read with its own side's family: a pair of families reports
  # the count family of the rate they share.
  ipd_family <- data$family %||% "binomial"
  agd_family <- .agd_row_likelihood(data)
  inv_phi <- 0
  if (ipd_family == "negbinomial") {
    count_fit <- .fit_count_glm(.outcome ~ 1 + offset(log(.exposure)), ipd,
                                family)
    inv_phi <- count_fit$inv_phi
    if (count_fit$dispersion == "not_estimated" && poisson_limit) {
      inv_phi <- 0
    } else if (count_fit$dispersion == "not_estimated") {
      # Nothing to estimate it from: say so, and do not call it Poisson.
      inv_phi <- NA_real_
      warning("The dispersion of the negative binomial model could not be ",
              "estimated from the index IPD (",
              if (all(ipd[[".outcome"]] == 0)) {
                "it has no events"
              } else {
                count_fit$reason %||% "its intercept-only fit did not converge"
              },
              "), so the standard errors and intervals that need it are ",
              "NA; the point estimates are reported.", call. = FALSE)
    }
  }
  # The comparator rows' target weights (`rate_row_weights` of set_agd()):
  # their exposures, or their patients, whose rates are then directly
  # standardized.
  w_comparator <- if (agd_family != "binomial") {
    .rate_target_weights(agd, rep(1L, nrow(agd)),
                         rep("the comparator population", nrow(agd)))
  }
  standardized <- .count_rows_standardized(agd, agd_family)
  extra_index <- extra_comparator <- 0
  if (is.na(inv_phi)) {
    # Unknown, not zero: the Poisson errors would be too narrow.
    extra_index <- NA_real_
    if (agd_family == "negbinomial") extra_comparator <- NA_real_
  } else if (inv_phi > 0) {
    # Shares of the exposure: its square need not be representable.
    share_index <- ipd[[".exposure"]] / sum(ipd[[".exposure"]])
    extra_index <- inv_phi * sum(share_index^2)
    # Poisson aggregate rows have no extra variation.
    if (agd_family == "negbinomial") {
      share_comparator <- w_comparator / sum(w_comparator)
      # A row's target weight divided equally among its patients, under the
      # arm's one rate.
      extra_comparator <- inv_phi * sum(share_comparator^2 / agd[[".n"]])
    }
  }
  if (agd_family == "negbinomial" && ipd_family != "negbinomial" &&
        !poisson_limit) {
    extra_comparator <- NA_real_
    .warn_agd_dispersion(.treatment_labels(data)[[2L]])
  }

  index <- if (ipd_family == "binomial") {
    .naive_timed_arm(rep(1, nrow(ipd)), ipd[[".outcome"]],
                     ipd[[".follow_up"]], FALSE, conf_level, z)
  } else {
    .naive_count_arm(sum(ipd[[".outcome"]]), sum(ipd[[".exposure"]]),
                     extra_index, conf_level, z)
  }
  comparator <- if (agd_family == "binomial") {
    .naive_timed_arm(agd[[".n"]], agd[[".r"]], agd[[".follow_up"]], TRUE,
                     conf_level, z)
  } else if (standardized) {
    .naive_standardized_arm(agd[[".r"]], agd[[".E"]], w_comparator,
                            extra_comparator, conf_level, z)
  } else {
    .naive_count_arm(sum(agd[[".r"]]), sum(agd[[".E"]]), extra_comparator,
                     conf_level, z)
  }

  estimate <- index$score - comparator$score
  se <- sqrt(index$var + comparator$var)
  # Rate difference per unit exposure; the arms are independent. A binary
  # arm with every event has an infinite crude rate and no difference.
  rd <- index$rate - comparator$rate
  rd_se <- sqrt(index$rate_se^2 + comparator$rate_se^2)
  if (is.infinite(index$rate) || is.infinite(comparator$rate)) {
    rd <- rd_se <- NA_real_
  }

  out <- list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = family,
    rd = rd,
    rd_se = rd_se,
    rd_lower = rd - z * rd_se,
    rd_upper = rd + z * rd_se,
    rate_index = index$rate,
    rate_index_se = index$rate_se,
    rate_index_lower = index$lower,
    rate_index_upper = index$upper,
    rate_comparator = comparator$rate,
    rate_comparator_se = comparator$rate_se,
    rate_comparator_lower = comparator$lower,
    rate_comparator_upper = comparator$upper,
    n_index = nrow(ipd),
    events_index = index$events,
    exposure_index = index$exposure,
    events_comparator = comparator$events,
    exposure_comparator = comparator$exposure,
    data = data
  )
  # How the comparator's rows make its rate, where there are several.
  out$comparator_rate <- .comparator_rate_kind(agd, agd_family)
  if (family == "negbinomial") {
    # The dispersion of the patient-level counts; for Poisson patients beside
    # negative binomial rows, that of the rows, which is not estimated.
    out$phi <- if (ipd_family == "negbinomial") 1 / inv_phi else NA_real_
  }
  if (!poisson_limit && (is.na(extra_index) || is.na(extra_comparator))) {
    # The standard errors at the Poisson limit, beside the NA: lower bounds.
    limit <- .naive_count(data, ipd, agd, conf_level, z, family,
                          poisson_limit = TRUE)
    out$se_poisson_limit <- limit$se
    out$rd_se_poisson_limit <- limit$rd_se
  }
  out
}

#' One count arm of a naive comparison
#'
#' The crude rate, and the log rate `score` with its variance `var` from the
#' count with the 0.5 continuity correction of a zero count, plus `extra`,
#' the negative binomial variation beyond the Poisson (`NA` where it is
#' unknown, which leaves the standard error and interval `NA`). The Poisson
#' interval is exact (Garwood); with extra variation each limit is the wider
#' of it and the Wald limit on the log scale.
#' @noRd
.naive_count_arm <- function(events, exposure, extra, conf_level, z) {
  adjusted <- max(events, 0.5)
  var <- 1 / adjusted + extra
  ci <- .garwood_interval(events, exposure, conf_level)
  if (is.na(extra)) {
    ci <- list(lower = NA_real_, upper = NA_real_)
  } else if (extra > 0) {
    # The exact Poisson interval does not allow for the extra variation, and
    # extra variation does not narrow it: each limit is the wider of the two.
    ci <- .widen_interval(ci, .log_wald_rate_interval(events, adjusted,
                                                      exposure, var, z))
  }
  # Continuity-corrected on the absolute scale too.
  list(events = events, exposure = exposure, rate = events / exposure,
       score = log(adjusted / exposure), var = var,
       rate_se = sqrt(adjusted + adjusted^2 * extra) / exposure,
       lower = ci$lower, upper = ci$upper)
}

#' Are the count rows of one population directly standardized?
#'
#' Rows of a count family weighted by their patients
#' (`rate_row_weights = "patients"`), when there are several: their
#' population's rate is then `sum(a_k r_k)`, `a_k` the row's patient share
#' over its exposure (`.std_count_rate()`). Rows weighted by exposure, and
#' one row, keep the crude rate, which is the same number.
#' @noRd
.count_rows_standardized <- function(rows, family) {
  .is_count_family(family) && nrow(rows) > 1L &&
    all(.rate_row_mode(rows) == "patients")
}

#' What the comparator rate of a benchmark is, for its print
#'
#' `"schedule"` for binary rows fitted with counts (a rate fitted to their
#' risks on their follow-up schedule, whatever their weighting), and for
#' several count rows `"standardized"` (weighted by their patients) or
#' `"crude"` (by their exposures); `NULL` for one count row or other data.
#' @noRd
.comparator_rate_kind <- function(rows, family) {
  if (is.null(rows)) return(NULL)
  if (identical(family, "binomial") && !is.null(rows[[".follow_up"]])) {
    return("schedule")
  }
  if (nrow(rows) < 2L || !.is_count_family(family)) return(NULL)
  if (.count_rows_standardized(rows, family)) "standardized" else "crude"
}

#' The directly standardized rate of count rows
#'
#' `D = sum(a_k r_k)` with `a_k = w_k / E_k`, `w_k` the rows' target shares
#' and `E_k` their exposures. Under independent Poisson row totals its
#' variance is `V_P = sum(a_k^2 r_k)` and that of `log(D)` is `V_P / D^2`
#' (delta method); `B`, the negative binomial variation beyond the Poisson,
#' adds `D^2 B` and `B`. A zero row beside rows with events adds nothing.
#' When no row has an event the log takes half an event over the total
#' exposure, `h = 0.5 / sum(E)`, with variance `V_0 = h sum(w_k^2 / E_k) +
#' h^2 B` and `V_0 / h^2` on the log scale. With exposure shares `a_k` is
#' `1 / sum(E)`: `D` is the crude rate, the log variance `1 / sum(r)` (or
#' `2` at zero events), plus `B`, the crude formulas.
#' @param r,E Events and exposures of the rows.
#' @param w Target weights of the rows, on any scale.
#' @param B The extra variance on the log scale: zero for Poisson rows,
#'   `NA` where the dispersion is unknown.
#' @return A list: `rate` (`D`, 0 when no row has an event), `score` (the
#'   log rate used in contrasts), `var` (its variance), `var_rate` (the
#'   variance of the rate, `exp(score)^2 * var`, which can leave the doubles
#'   where its square root does not: a standard error on the rate scale is
#'   `exp(score) * sqrt(var)`) and `a`.
#' @noRd
.std_count_rate <- function(r, E, w, B) {
  w <- w / max(w)
  w <- w / sum(w)
  a <- w / E
  # The sums are formed with the a_k divided by the largest, which cancels
  # in the log variance, so that neither sum(a * r) nor sum(a^2 * r) leaves
  # the doubles while log(D) and its variance are ordinary numbers:
  # log(D) = log(max(a)) + log(sum(a_scaled * r)).
  a_max <- max(a)
  s <- a / a_max
  d <- sum(s * r)
  if (d > 0) {
    var_log <- sum(s^2 * r) / d^2 + B
    rate <- a_max * d
    return(list(rate = rate, score = log(a_max) + log(d), var = var_log,
                var_rate = rate^2 * var_log, a = a))
  }
  h <- 0.5 / sum(E)
  # V_0 / h^2, without the square of h.
  var_log <- sum(w^2 / E) / h + B
  list(rate = 0, score = log(h), var = var_log, var_rate = h^2 * var_log,
       a = a)
}

#' The comparator arm of a naive comparison, directly standardized
#'
#' `.std_count_rate()` with its interval: Garwood's when the `a_k` are
#' equal, otherwise the gamma interval of Fay and Feuer
#' (`.fay_feuer_interval()`); with negative binomial variation each limit
#' is the wider of it and the Wald limit on the log scale, an approximate
#' interval, as for one row.
#' @noRd
.naive_standardized_arm <- function(r, E, w, extra, conf_level, z) {
  s <- .std_count_rate(r, E, w, extra)
  events <- sum(r)
  equal <- max(s$a) - min(s$a) <= 1e-12 * max(s$a)
  ci <- if (equal) {
    .garwood_interval(events, sum(E), conf_level)
  } else {
    .fay_feuer_interval(r, s$a, conf_level)
  }
  if (is.na(extra)) {
    ci <- list(lower = NA_real_, upper = NA_real_)
  } else if (extra > 0) {
    ci <- .widen_interval(ci, .log_wald_rate_interval(events, exp(s$score), 1,
                                                      s$var, z))
  }
  list(events = events, exposure = sum(E), rate = s$rate, score = s$score,
       var = s$var, rate_se = exp(s$score) * sqrt(s$var), lower = ci$lower,
       upper = ci$upper)
}

#' One binary arm of a naive comparison of rates, followed for given times
#'
#' The log rate and its variance from `.timed_binary_arm()`. At one common
#' follow-up time `t` the interval is the exact Clopper-Pearson interval of
#' the proportion carried to the rate `-log(1 - p) / t`, open above when
#' every patient had the event; at several times it is the Wald interval on
#' the log scale. `exposure` is the planned person-time `sum(n * t)`.
#' @noRd
.naive_timed_arm <- function(n, r, t, strata, conf_level, z) {
  fit <- .timed_binary_arm(n, r, t, strata)
  events <- sum(r)
  ci <- if (all(t == t[[1L]])) {
    cp <- .clopper_pearson_interval(events, sum(n), conf_level)
    list(lower = -log1p(-cp$lower) / t[[1L]],
         upper = -log1p(-cp$upper) / t[[1L]])
  } else {
    wald <- .log_wald_rate_interval(events, exp(fit$score), 1, fit$var, z)
    if (events == sum(n)) wald$upper <- Inf
    wald
  }
  list(events = events, exposure = sum(n * t), rate = fit$rate,
       score = fit$score, var = fit$var,
       rate_se = exp(fit$score) * sqrt(fit$var),
       lower = ci$lower, upper = ci$upper)
}

#' The log rate of binary rows followed for given times
#'
#' Rows of `n_k` patients, `r_k` of them with the event by the follow-up
#' time `t_k` (one row per patient, `n_k = 1`, for patient-level data), read
#' under a constant hazard `exp(a)`, so that a patient of row `k` has the
#' event with probability `P_k(a) = 1 - exp(-t_k exp(a))`. The log rate is
#' the intercept-only grouped complementary log-log fit with offset
#' `log(t_k)`; see `.grouped_cloglog()`. Patient rows (`strata = FALSE`)
#' take its model variance `1 / I(a)`. Aggregate rows are fixed strata,
#' whose risks may differ: their variance is `sum(b_k^2 v_k)` with
#' `v_k = q_k (1 - q_k) / n_k`, each `q_k` with the boundary correction of
#' the pooled `N`, as the binomial [naive()] forms it. At one row, or under
#' a common rate, the two agree.
#'
#' An arm with no events, or with every patient an event, has no finite
#' rate: it takes the boundary-only correction once, `p* = (R + 0.5) /
#' (N + 1)`, the log rate solving `sum(n_k P_k(a)) = N p*`, and the variance
#' `1 / I(a)` there.
#' @return A list of `rate` (`exp(a)` uncorrected: 0 or `Inf` at the
#'   boundary), `score` (the log rate used in contrasts) and `var`.
#' @noRd
.timed_binary_arm <- function(n, r, t, strata) {
  n_total <- sum(n)
  events <- sum(r)
  if (events > 0 && events < n_total) {
    fit <- .grouped_cloglog(n, t, (n - r) / n, r / n)
    q <- bound_probability(r / n, n_total)
    return(list(rate = exp(fit$log_rate), score = fit$log_rate,
                var = if (strata) sum(fit$b^2 * q * (1 - q) / n) else
                  1 / fit$info))
  }
  p <- bound_probability(events / n_total, n_total)
  a <- if (all(t == t[[1L]])) {
    log(-log1p(-p)) - log(t[[1L]])
  } else {
    stats::uniroot(function(a) sum(n * -expm1(-t * exp(a))) - n_total * p,
                   .cloglog_start(n, t, -log1p(-p)), extendInt = "upX",
                   tol = 1e-12)$root
  }
  z <- t * exp(a)
  list(rate = if (events == 0) 0 else Inf, score = a,
       var = 1 / sum(n * z^2 / expm1(z)))
}

#' The grouped complementary log-log fit with an intercept only
#'
#' For rows of `n_k` patients with survival proportions `s_k` and event
#' proportions `q_k = 1 - s_k` (any numbers in \[0, 1\], neither all 1 nor
#' all 0) by follow-up times `t_k`, the log rate `a` solving the score
#' equation `sum(n_k t_k (q_k / P_k(a) - 1)) = 0`, `P_k(a) = 1 - exp(-z_k)`,
#' `z_k = t_k exp(a)`: at one common time `log(H) - log(t)` for the pooled
#' cumulative hazard `H = -log(s)`. Both proportions are taken, each formed
#' by the caller without going through the other, so that the residual
#' `q_k / P_k - 1` is a difference of two event probabilities,
#' `(q_k - P_k) / P_k`, where `q_k` is at most one half, and of two
#' survivals, `(exp(-z_k) - s_k) / P_k`, where it is above: neither rounds
#' away at a very short or a very long follow-up. Its information is
#' `I(a) = sum(n_k z_k^2 (1 - P_k) / P_k)`, and its derivative in `q_k` is
#' `b_k = n_k t_k / (P_k J)`, `J = sum(n_k t_k q_k z_k (1 - P_k) / P_k^2)`.
#' Scaling every time by `c` moves `a` by `-log(c)` and leaves `I` and
#' `b_k` as they are.
#' @return A list of `log_rate`, `info` and `b`.
#' @noRd
.grouped_cloglog <- function(n, t, s, q) {
  q_pooled <- sum(n * q) / sum(n)
  hazard <- if (q_pooled <= 0.5) {
    -log1p(-q_pooled)
  } else {
    -log(sum(n * s) / sum(n))
  }
  short <- q <= 0.5
  log_rate <- if (all(t == t[[1L]])) {
    log(hazard) - log(t[[1L]])
  } else {
    stats::uniroot(function(a) {
      z <- t * exp(a)
      big_p <- -expm1(-z)
      sum(n * t * ifelse(short, q - big_p, exp(-z) - s) / big_p)
    }, .cloglog_start(n, t, hazard), extendInt = "downX",
    tol = 1e-12)$root
  }
  z <- t * exp(log_rate)
  # (1 - P) / P, and P, from z without cancellation.
  odds <- 1 / expm1(z)
  big_p <- -expm1(-z)
  j <- sum(n * t * q * z * odds / big_p)
  list(log_rate = log_rate, info = sum(n * z^2 * odds),
       b = n * t / (big_p * j))
}

#' A bracket for the log rate of binary rows: the common-time answer at
#' their mean follow-up for the pooled cumulative hazard, widened by one on
#' each side
#' @noRd
.cloglog_start <- function(n, t, hazard) {
  log(hazard) - log(sum(n * t) / sum(n)) + c(-1, 1)
}

#' Warn that negative binomial aggregate rows have no standard error
#'
#' Beside Poisson patient-level counts nothing in the data estimates their
#' dispersion: the patients carry no information on it, and the benchmarks
#' do not estimate it from the rows' totals.
#' @param arms Labels of the aggregate arms.
#' @noRd
.warn_agd_dispersion <- function(arms) {
  warning(sprintf(paste0(
    "The dispersion of the negative binomial aggregate rows of %s is not ",
    "estimated: the patient-level counts are Poisson and carry no ",
    "information on it, and naive() and stc() do not estimate it from the ",
    "rows' totals. The standard errors and intervals that need it are NA; ",
    "the point estimates are reported."
  ), paste(arms, collapse = ", ")), call. = FALSE)
}

#' The interval that covers two intervals for one quantity
#' @noRd
.widen_interval <- function(a, b) {
  list(lower = min(a$lower, b$lower), upper = max(a$upper, b$upper))
}

#' Wald interval for a rate on the log scale
#'
#' From the continuity-corrected count, with a lower limit of zero when no
#' event was seen.
#' @noRd
.log_wald_rate_interval <- function(events, events_adjusted, exposure,
                                    var_log, z) {
  half <- z * sqrt(var_log)
  rate <- events_adjusted / exposure
  list(lower = if (events > 0) rate * exp(-half) else 0,
       upper = rate * exp(half))
}


#' Naive comparison for survival outcomes
#'
#' Unadjusted Cox proportional-hazards log hazard ratio comparing the index IPD
#' against the reconstructed comparator pseudo-IPD, plus Kaplan-Meier median
#' survival per arm. The partial likelihood needs exact event times, so data
#' with left- or interval-censored records (internal status 2/3) go to
#' `.naive_survival_pexp()`.
#' @noRd
.naive_survival <- function(data, conf_level, z) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd

  # The Cox partial likelihood needs exact event times.
  if (any(c(ipd[[".status"]], pseudo[[".status"]]) %in% c(2L, 3L))) {
    return(.naive_survival_pexp(data, conf_level, z))
  }

  pooled <- data.frame(
    time = c(ipd[[".time"]], pseudo[[".time"]]),
    entry = c(ipd[[".delay_time"]], pseudo[[".delay_time"]]),
    event = as.integer(c(ipd[[".status"]], pseudo[[".status"]]) == 1L),
    arm = factor(c(rep("index", nrow(ipd)), rep("comparator", nrow(pseudo))),
                 levels = c("comparator", "index")),
    stringsAsFactors = FALSE
  )
  # An explicit column: a factor in the formula would be coded by the
  # session's `contrasts` option.
  pooled$index <- as.numeric(pooled$arm == "index")
  has_delay <- any(pooled$entry > 0)
  surv_obj <- if (has_delay) {
    survival::Surv(pooled$entry, pooled$time, pooled$event)
  } else {
    survival::Surv(pooled$time, pooled$event)
  }

  # The partial likelihood needs events in both arms.
  events_by_arm <- tapply(pooled$event, pooled$arm, sum)
  events_by_arm[is.na(events_by_arm)] <- 0L
  if (sum(pooled$event) == 0L || any(events_by_arm == 0L)) {
    stop("The naive Cox comparison needs at least one event in each arm: ",
         sprintf("observed %d in the comparator arm and %d in the index arm. ",
                 as.integer(events_by_arm[["comparator"]]),
                 as.integer(events_by_arm[["index"]])),
         "With an event-free arm the treatment coefficient is not identified ",
         "by the partial likelihood.", call. = FALSE)
  }

  # Events in both arms is necessary and not sufficient: the partial
  # likelihood can be monotone in the coefficient, in which case coxph()
  # stops on its convergence criterion with finite numbers and a warning.
  # That warning is what is read; the arrangement of event times is not.
  cox_warnings <- character(0)
  cox <- withCallingHandlers(
    survival::coxph(surv_obj ~ index, data = pooled),
    warning = function(w) {
      cox_warnings <<- c(cox_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  monotone <- grepl("may be infinite", cox_warnings, fixed = TRUE)
  # A fit that ran out of iterations is not an estimate either.
  unconverged <- !monotone &
    (grepl("did not converge", cox_warnings, fixed = TRUE) |
       grepl("Ran out of iterations", cox_warnings, fixed = TRUE))
  # Anything coxph() reported that is neither is still the caller's to see.
  for (w in cox_warnings[!monotone & !unconverged]) warning(w, call. = FALSE)

  estimate <- unname(stats::coef(cox)[1])
  se <- unname(sqrt(diag(stats::vcov(cox))[1]))
  if (any(monotone)) {
    stop("The naive Cox comparison has no interior maximum: the partial ",
         "likelihood is monotone in the treatment coefficient, which happens ",
         "when no risk set ever compares the two arms in both directions. ",
         "coxph() returned a coefficient of ", format(estimate, digits = 4),
         " with a standard error of ", format(se, digits = 4),
         ", which describe where the iteration stopped rather than the data. ",
         "Use mlumr(), whose prior makes the posterior proper.", call. = FALSE)
  }
  if (any(unconverged)) {
    stop("The naive Cox comparison did not converge: coxph() reported ",
         paste(sQuote(cox_warnings[unconverged]), collapse = "; "),
         ". Its coefficient of ", format(estimate, digits = 4),
         " with a standard error of ", format(se, digits = 4),
         " describes the state the iteration stopped in, not an estimate. ",
         "Use mlumr(), whose prior makes the posterior proper.", call. = FALSE)
  }
  if (!is.finite(estimate) || !is.finite(se) || se <= 0) {
    stop("The naive Cox comparison did not produce an estimable treatment ",
         "effect (coefficient ", format(estimate), ", standard error ",
         format(se), "). This usually means the arms are separated in time, ",
         "so the partial likelihood has no interior maximum.", call. = FALSE)
  }

  if (has_delay) {
    unseen <- vapply(split(pooled, pooled$arm), function(d) {
      .unobserved_time(d$entry, d$time, d$event == 1L)
    }, character(1))
    if (!all(is.na(unseen))) {
      warning("The Kaplan-Meier median of an arm with delayed entry is that ",
              "of patients who survive to a time at which the arm is ",
              "observed, not a median from time zero, for the ",
              paste(sprintf("%s arm (%s)", names(unseen),
                            unseen)[!is.na(unseen)], collapse = " and the "),
              ". The hazard ratio does not depend on that time.",
              call. = FALSE)
    }
  }
  km <- survival::survfit(surv_obj ~ arm, data = pooled)
  km_tab <- summary(km)$table
  med <- if (is.matrix(km_tab)) km_tab[, "median"] else km_tab["median"]
  med_comparator <- unname(med[grep("comparator", names(med))][1])
  med_index <- unname(med[grep("index", names(med))][1])

  list(
    estimate = estimate,
    log_hr = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "survival",
    method = "cox",
    median_index = med_index,
    median_comparator = med_comparator,
    n_index = nrow(ipd),
    n_comparator = nrow(pseudo),
    events_index = sum(ipd[[".status"]] == 1L),
    events_comparator = sum(pseudo[[".status"]] == 1L),
    data = data
  )
}

#' Naive comparison for left- or interval-censored survival data
#'
#' The proportional-hazards model of the Cox comparison, the treatment its
#' only covariate, with a piecewise-constant baseline hazard so that its full
#' likelihood exists: `.surv_ml_fit()` maximizes it over events, right, left
#' and interval censoring, and delayed entry. On exact times it approaches
#' the Cox model as its knots multiply. The baseline is not smoothed: the
#' knots follow the events, so most pieces have events to estimate their
#' hazard. A piece can still have a hazard estimated as zero, and where events
#' are known only to visit intervals, the hazards of pieces between the same
#' two visits are not told apart. Neither moves the hazard ratio, the one
#' number the comparison reports, so neither is a reason to refuse it.
#' @param n_knots The most internal knots of the baseline, at quantiles of
#'   where the pooled events are.
#' @noRd
.naive_survival_pexp <- function(data, conf_level, z, n_knots = 7L) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  columns <- c(".time", ".start_time", ".delay_time", ".status")
  pooled <- rbind(ipd[, columns], pseudo[, columns])
  index <- rep(c(1, 0), c(nrow(ipd), nrow(pseudo)))

  # A left- or interval-censored time is an event known to an interval.
  events <- c(index = sum(ipd[[".status"]] >= 1L),
              comparator = sum(pseudo[[".status"]] >= 1L))
  if (any(events == 0L)) {
    stop("The naive comparison needs at least one event in each arm: ",
         sprintf("observed %d in the comparator arm and %d in the index arm. ",
                 events[["comparator"]], events[["index"]]),
         "With an event-free arm the treatment coefficient is not ",
         "identified.", call. = FALSE)
  }
  .surv_require_time_survived(list(index = ipd, comparator = pseudo))
  knots <- .naive_pexp_knots(pooled, n_knots)
  fit <- .surv_ml_fit(pooled, cbind(index = index),
                      .surv_model_spline(.build_mspline_basis(knots, 0L)))
  .validate_surv_ml_fit(fit, "pooled")
  estimate <- unname(fit$beta)
  last <- length(fit$par)
  # Only the hazard ratio is reported, so a baseline the censoring does not
  # identify in every direction is no reason to refuse it.
  se <- sqrt(.surv_ml_covariance(fit, "pooled", reported = last)[last, last])
  # The coefficient runs away, or its standard error does, where the data
  # do not compare the arms: separated in time, or every event known only
  # to have happened before one time.
  if (!is.finite(estimate) || !is.finite(se) || se <= 0 ||
        abs(estimate) > 20 || se > 10) {
    stop("The naive comparison did not produce an estimable treatment ",
         "effect (coefficient ", format(estimate), ", standard error ",
         format(se), "). This usually means the arms are separated in time, ",
         "or the censoring leaves the hazard ratio unidentified, so the ",
         "likelihood has no interior maximum.", call. = FALSE)
  }

  medians <- .turnbull_medians(pooled, index)
  list(
    estimate = estimate,
    log_hr = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "survival",
    method = "pexp",
    knots = knots[c("internal", "boundary")],
    median_index = medians$median[["index"]],
    median_comparator = medians$median[["comparator"]],
    # Where a median is a point of a Turnbull interval, that interval.
    median_interval = medians$interval,
    # FALSE where an arm has delayed entry, which the estimate does not take.
    median_estimated = c(
      index = !any(ipd[[".delay_time"]] > 0, na.rm = TRUE),
      comparator = !any(pseudo[[".delay_time"]] > 0, na.rm = TRUE)
    ),
    n_index = nrow(ipd),
    n_comparator = nrow(pseudo),
    events_index = events[["index"]],
    events_comparator = events[["comparator"]],
    data = data
  )
}

#' Knots of the piecewise-constant baseline of the naive comparison
#'
#' Where the events are: an exact time, or the middle of the interval a time
#' is known to. With few exact times their quantiles alone would leave most
#' of the events in one piece. No more pieces than half the events, so that
#' a piece has events to estimate its hazard from.
#' @param pooled The rows of every arm compared.
#' @noRd
.naive_pexp_knots <- function(pooled, n_knots) {
  inside <- pooled[[".status"]] >= 2L
  from <- ifelse(pooled[[".status"]] == 3L, pooled[[".start_time"]],
                 pooled[[".delay_time"]])
  location <- ifelse(inside, (from + pooled[[".time"]]) / 2, pooled[[".time"]])
  has_event <- pooled[[".status"]] >= 1L
  .knots_from_times(
    pooled[[".time"]], location[has_event],
    min(n_knots, max(1L, sum(has_event) %/% 2L))
  )
}

#' Median survival by arm for interval-censored times
#'
#' From the nonparametric maximum likelihood (Turnbull) estimate of each
#' arm's survival function. `NA` for an arm with delayed entry, which that
#' estimate does not take. The estimate places each probability mass
#' somewhere inside a Turnbull interval: where an interval opens, up to
#' where the next one closes, with no endpoint between them. [survival::survfit()] draws the
#' step at the interval's midpoint, so a median there is one point of an
#' interval any point of which the data allow as the median. That interval is returned
#' with the median, and `NA` limits where the median is not inside one.
#' @return A list of `median`, named by arm, and `interval`, a matrix with
#'   a row per arm and columns `lower` and `upper`.
#' @noRd
.turnbull_medians <- function(pooled, index) {
  one_arm <- function(arm) {
    none <- c(NA_real_, NA_real_, NA_real_)
    if (any(arm[[".delay_time"]] > 0, na.rm = TRUE)) return(none)
    lower <- ifelse(arm[[".status"]] == 2L, NA,
                    ifelse(arm[[".status"]] == 3L, arm[[".start_time"]],
                           arm[[".time"]]))
    upper <- ifelse(arm[[".status"]] == 0L, NA, arm[[".time"]])
    median <- tryCatch({
      fit <- survival::survfit(
        survival::Surv(lower, upper, type = "interval2") ~ 1
      )
      unname(summary(fit)$table["median"])
    }, error = function(e) NA_real_)
    if (is.na(median)) return(none)
    # Between two neighboring endpoints the estimate can place mass where an
    # interval (a, b] opens at the lower one and another closes at the
    # upper; an exact time is a point, which opens nothing.
    status <- arm[[".status"]]
    opens <- c(lower[status %in% c(0L, 3L)], if (any(status == 2L)) 0)
    closes <- upper[status %in% c(2L, 3L)]
    ends <- c(opens, closes, arm[[".time"]][status == 1L])
    below <- max(ends[ends < median], -Inf)
    above <- min(ends[ends > median], Inf)
    # Where the curve stays at one half survfit() averages two midpoints.
    if (median %in% ends || !below %in% opens || !above %in% closes ||
          !isTRUE(all.equal(median, (below + above) / 2))) {
      return(c(median, NA_real_, NA_real_))
    }
    c(median, below, above)
  }
  arms <- rbind(index = one_arm(pooled[index == 1, , drop = FALSE]),
                comparator = one_arm(pooled[index == 0, , drop = FALSE]))
  interval <- arms[, 2:3, drop = FALSE]
  colnames(interval) <- c("lower", "upper")
  list(median = arms[, 1L], interval = interval)
}
