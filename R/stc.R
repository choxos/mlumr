#' Simulated treatment comparison via G-computation
#'
#' Perform an unanchored simulated treatment comparison (STC) with marginal
#' standardization. Fits an outcome regression to the single IPD treatment arm,
#' standardizes its predictions over the comparator-population covariate
#' distribution, and contrasts that outcome with the reported comparator-arm
#' outcome in the same population. It does not standardize either treatment to
#' the index population.
#'
#' For binomial outcomes the result carries the link-scale effect, the
#' standardized and observed event probabilities, the risk difference and the
#' log risk ratio. The link-scale effect, the risk difference and the log
#' risk ratio get delta-method Wald intervals; that of the risk difference
#' is bounded to \[-1, 1\], which leaves its coverage as it is. The
#' standardized probability
#' `$p_hat_index` has a delta-method standard error on the probability scale
#' and an interval formed on its logit,
#' `plogis(qlogis(p) -/+ z se / (p (1 - p)))`, so the interval stays inside
#' (0, 1); a probability of exactly 0 or 1 has no logit, and its interval is
#' the Wald interval bounded to \[0, 1\]. Like every standard error here, it
#' is conditional on the integration points and the comparator's reported
#' covariate summaries. The observed comparator
#' proportion gets the exact Clopper-Pearson interval, as in [naive()]. An
#' observed comparator arm with zero or all events uses the pseudo-count
#' `(r + 0.5) / (n + 1)` in transformed measures. For Poisson outcomes `$rd`
#' is a rate difference per unit exposure and `$estimate` the log rate ratio,
#' with a 0.5 continuity correction for a zero comparator count. The
#' comparator rows of a count arm are weighted as `rate_row_weights` of
#' [set_agd()] declares: under `"patients"`, the default, the model's rate is
#' standardized to the rows' patients and the observed rate of several rows
#' is their rates weighted by their patients, as in [naive()]; under
#' `"exposure"` both weigh the rows by their exposures, and the observed
#' rate is the crude rate.
#'
#' Negative binomial counts: for `family = "negbinomial"` the outcome model
#' is the negative binomial (NB2) regression, fitted by maximum likelihood
#' with the dispersion found on the likelihood profiled over the
#' coefficients, and the estimands are those of the Poisson family. The
#' observed comparator count is one total per row, which says little about
#' the dispersion of the counts it sums, so its variance uses the dispersion
#' `phi` of the outcome model, with each row's exposure divided equally
#' among its `outcome_n` patients and with the patients' rates spread over
#' the row's covariate distribution as the fitted coefficients say: the
#' variance [mlumr()] gives a row's total under shared prognostic factors,
#' the rows sharing one comparator baseline rate. `phi` and that spread are
#' used as if known, so the intervals are somewhat narrow in a small index
#' study. Where the patients' counts are no more variable than a Poisson
#' model allows, the estimate of `1 / phi` is zero and the result is the
#' Poisson one. Where no maximum of the likelihood over the dispersion is
#' found, the fit is refused. The result holds `phi`.
#'
#' Scale note: `$estimate` is the contrast on the scale of the link, where
#' the null is 0. For a binomial outcome it is the difference of the
#' link-transformed probabilities: under the default logit link
#' `exp(result$estimate)` is the odds ratio, under the cloglog link it is the
#' ratio of `-log(1 - p)`, and under the probit link it has no ratio scale.
#' The binomial risk ratio is `exp(result$log_rr)`. For a count outcome
#' `exp(result$estimate)` is the rate ratio. For a normal outcome
#' `$estimate` is the mean difference under the identity link and the log
#' ratio of means under the log link. For survival it is the RMST
#' difference, not a logarithm, and `exp(result$log_chr)` is the
#' cumulative-hazard ratio. In [marginal_effects()] the binomial `lor` is a
#' log odds ratio, comparable with `$estimate` under the logit link, while
#' its risk, rate and hazard ratios are on the natural scale, where the null
#' is 1: compare the risk ratio with `exp(result$log_rr)`.
#'
#' Normal-family weighting note: across multiple AgD rows, the normal STC
#' comparator-population prediction and observed mean use sample-size
#' (`outcome_n`) weights, matching the Bayesian ML-UMR comparator-population
#' estimand. `outcome_n` is required when there is more than one row; a single
#' row has weight one. The observed comparator-mean variance combines
#' independent, mutually exclusive strata as `sum(w^2 * se^2)` using normalized
#' population weights.
#'
#' @param data An `mlumr_data` object from [combine_data()]. Integration points
#'   from [add_integration()] are required whenever the outcome model uses a
#'   nonlinear link (binomial, Poisson, normal-log, or survival). Substitution
#'   of aggregate means is exact only for a normal identity-link model.
#'   Multiply imputed data give one STC per imputation, pooled by Rubin's
#'   rules (see the section on multiple imputation).
#' @param link Link function. For binomial: `"logit"` (default), `"probit"`,
#'   or `"cloglog"`. For normal: `"identity"` (default) or `"log"`. For
#'   poisson and negbinomial: `"log"` (default). Ignored for survival. For
#'   patient-level and aggregate data of two families: `NULL` or `"log"`;
#'   where one side is binary, also `"cloglog"`, which names the same
#'   reading on the shared rate. `"logit"` and `"probit"` are refused, and
#'   so is `"cloglog"` for negative binomial patients beside Poisson rows or
#'   Poisson patients beside negative binomial rows. If `NULL`, uses the
#'   canonical default. For ordered outcomes: the link of the cumulative
#'   link models, `"logit"` (default), `"probit"` or `"cloglog"`.
#' @param conf_level Confidence level for the interval (default 0.95)
#' @param distribution For `family = "survival"`: the distribution of the
#'   survival G-computation (default `"weibull"`), any of those [mlumr()]
#'   fits; the estimand is the restricted mean survival time difference.
#'   Each arm is fitted by maximum likelihood, with the contributions
#'   [mlumr()] gives events, right, left and interval censoring, and delayed
#'   entry. Fitted per arm (the default), the index arm has the covariates
#'   and the comparator arm has none, so its curve is the marginal one of its
#'   own population; see `aux_by` for one fit of both. The parametric
#'   distributions are in \pkg{flexsurv}'s parameterization and, per arm on
#'   right-censored data without delayed entry, fitted by
#'   [flexsurv::flexsurvreg()]; its Gompertz shape and generalized gamma `Q`
#'   may be negative, which [mlumr()] does not allow, and a fit there warns.
#'   `"mspline"` and `"pexp"` use the M-spline and piecewise-constant
#'   baseline hazards of [mlumr()], each arm with the knots [mlumr()] places
#'   for a study-specific baseline, and with its random-walk smoothing as a
#'   penalty on the likelihood. The smoothing standard deviation of each arm
#'   is the value between 0.01 and 10 where its posterior under the default
#'   [default_prior_smooth()] is largest, with the spline coefficients
#'   integrated out by Laplace's approximation; the result holds it as
#'   `smoothing_sd`. The bootstrap keeps the knots and chooses the smoothing
#'   again in every resample, so the standard errors carry that choice; this
#'   takes a few tenths of a second per resample. By default each arm
#'   is fitted on its own, the counterpart of the study-specific baselines
#'   that are the default of [mlumr()]; `aux_by = "none"` fits one baseline
#'   shape shared by both arms. Survival STC needs an event in each arm.
#' @param n_knots For `distribution = "mspline"` or `"pexp"`: the number of
#'   internal knots of each arm's baseline (default `7`, as in [mlumr()]),
#'   placed at quantiles of the arm's exact event times, or of all its
#'   times when it has none. Tied times can leave an arm fewer distinct
#'   knots; both arms then take the count they can share, with a message.
#'   With `aux_by = "none"` the one baseline has the knots [make_knots()]
#'   places over both arms' times, as in [mlumr()]. The result holds the
#'   knots as `knots`.
#' @param knots For `distribution = "mspline"` or `"pexp"`: optional knots
#'   in place of `n_knots`, as `list(index = ..., comparator = ...)` with
#'   the structure [mlumr()] takes for its study-specific baselines (each
#'   element has `internal` and `boundary`), or with `aux_by = "none"` one
#'   [make_knots()] result, as [mlumr()] takes for its shared baseline. They
#'   get the checks [mlumr()] gives them, so a basis with a column that no
#'   time observed in its arm supports is refused. For data with more than
#'   two treatments or studies see the section on several treatments.
#' @param n_boot For `family = "survival"` only: number of bootstrap resamples
#'   for the RMST-difference standard error (default `200`; 0 gives a point
#'   estimate with no interval). Other families use the delta method.
#' @param seed For `family = "survival"` only: optional integer seed for the
#'   bootstrap, making the standard error reproducible. The global random
#'   number stream is restored on exit. Ignored for other families.
#' @param rmst_horizon For `family = "survival"` only: the restriction time of
#'   the RMST difference and of the cumulative-hazard ratio. Defaults to the
#'   follow-up both arms observed: the smaller of the two arms' largest
#'   observed times, censored or not, for every `distribution` and `aux_by`,
#'   as in [mlumr()], since the horizon is part of the estimand. All
#'   follow-up is still used for the fit, and every bootstrap resample
#'   integrates to the same horizon. A horizon given past an arm's
#'   follow-up warns and names the arm, as the RMST then extrapolates its
#'   curve; with `aux_by = "none"` that arm's tail is borrowed from the
#'   other through the shared baseline and the fitted relationship between
#'   the arms.
#' @param aux_by For `family = "survival"` only: how the baseline hazard is
#'   shared, as in [mlumr()]. `".study"` (the default, and what `NULL`
#'   means) fits each arm on its own, with its own baseline; it requires one
#'   study in the index data and one in the comparator data, as [mlumr()]
#'   does, since one baseline per source cannot represent several studies
#'   within a source. `".trt"` gives each treatment its own baseline, which
#'   with two treatments is the same per arm fit, and accepts several
#'   studies of a treatment within its source. `"none"` fits one baseline shape for both arms by
#'   maximum likelihood, the counterpart of [mlumr()] with
#'   `model = "spfa", aux_by = "none"`: the index patients enter with their
#'   own covariates, the comparator differs from them only in a shift of
#'   the linear predictor, and each comparator pseudo-patient's likelihood
#'   is the mean over the comparator integration points, each conditioned
#'   on surviving to entry at that point's covariates, as the Stan models
#'   read delayed entry. Its comparator covariate effects are therefore the
#'   index ones. Every bootstrap resample is fitted again, starting from the
#'   fit to the data, and a spline baseline's smoothing is chosen again in
#'   each. For data with more than two treatments or studies see the section
#'   on several treatments.
#' @param aux_regression For `family = "survival"` only: the shape
#'   regression of [mlumr()], a one-sided formula of covariates on which the
#'   baseline shape depends, with the same refusals. The arms with
#'   patient-level data take the covariates in their shapes as well as in
#'   their linear predictor; an aggregate arm fitted on its own has no
#'   covariates, so nothing changes there; under `aux_by = "none"` the
#'   shared-shape fit takes the shape regression, the comparator's
#'   likelihood averaged over its integration points with each point's
#'   shapes. A parametric distribution multiplies each ancillary parameter
#'   by `exp(z' gamma)`: for the Weibull, log-logistic and gamma shape, the
#'   lognormal `sdlog` and the generalized gamma `sigma` that is
#'   `flexsurv::flexsurvreg()`'s `anc` model; for the Gompertz shape and the
#'   generalized gamma `Q` it is [mlumr()]'s model (a factor on the Gompertz
#'   shape, and `log k` linear for `Q = 1 / sqrt(k)`), which flexsurv's
#'   `anc`, linear on those parameters' own scale, is not. Where the linear
#'   predictor sits matters once the shape varies: for the proportional
#'   hazards families (`"weibull"`, `"gompertz"`) it is the log of the
#'   hazard scale, so `H(t) = exp(eta) H0(t)` with the regressed shape inside
#'   `H0` (the `"weibull"` is then fitted as flexsurv's `weibullPH`, not its
#'   accelerated failure time `weibull`, whose regressed shape would also
#'   multiply the linear predictor); for the accelerated failure time
#'   families (`"weibull-aft"`, `"lognormal"`, `"loglogistic"`, `"gamma"`,
#'   `"gengamma"`) it is the location of log time, and the regressed shape
#'   or scale acts on `log t - eta`. Both are the models [mlumr()] samples
#'   under the same name. A flexible
#'   baseline puts every arm on one set of knots and adds `z' B` to its
#'   log-ratio coefficients, each covariate's row of `B` a random walk whose
#'   standardized steps carry a standard normal penalty. Its SD, one for
#'   every shape covariate and per IPD SD of each, the scale on which
#'   [mlumr()] puts [default_prior_aux_reg_smooth()], is chosen as the
#'   baseline's smoothing is: where the Laplace approximation to its
#'   posterior under that half-normal(0, 1) prior peaks, again in every
#'   bootstrap resample, and `aux_reg_sd` reports it. The covariates are
#'   centered for the fit, as in [mlumr()]. A flexible baseline's fit has an
#'   analytic gradient and an analytic curvature for the choice of the SD; a
#'   parametric one's is found by quasi-Newton steps on numerical
#'   derivatives. These fits and their bootstrap take longer than those
#'   without shape regression: with the default 200 resamples on
#'   two-treatment data of 60 patients and 50 pseudo-individuals, measured
#'   at about 35 seconds for a Weibull and 140 seconds for an M-spline with
#'   one shared shape and one shape covariate (4 and 7 seconds without shape
#'   regression); the M-spline's cost grows with the patients and the
#'   integration points.
#' @param mspline_degree For `family = "survival"` only: the spline degree,
#'   as [mlumr()] takes it. It names the distribution (3 for `"mspline"`, 0
#'   for `"pexp"`), so it confirms the degree and cannot change it: any
#'   other value, or a value for a parametric distribution, is refused.
#'
#' @param population For data with more than two treatments or studies: the
#'   target populations, as [marginal_effects()] names them: study labels,
#'   `".ipd"` (every patient-level study), `".agd"` (every aggregate study)
#'   or `".all"`. Required when the data have several study populations.
#' @param pool,weights For data with more than two treatments or studies:
#'   `pool = "none"` (default) gives one contrast per pair of arms, and
#'   `pool = "treatment"` pools the arms of each treatment with `weights`,
#'   as in [naive()] and [marginal_effects()].
#' @param at_time For survival data with more than two treatments or studies
#'   under a proportional-hazards distribution: the times at which the
#'   hazard ratio is read, as in [marginal_effects()]; `0` is the limit at
#'   the start of follow-up, available only between arms of one baseline
#'   shape and without `aux_regression`. Each time is used as given: to compare like with like, pass the
#'   fit's fitted prediction times (`fit$stan_data$pred_times`), at which
#'   [marginal_effects()] reads them. Refused for other data.
#' @param penalty For binary patients: `"none"` (default) fits the outcome
#'   model by maximum likelihood and refuses separated outcomes; `"firth"`
#'   fits it by penalized likelihood, whose estimate is finite for them too
#'   (see the section on the penalized outcome model). Ordered data with two
#'   categories and binary patients paired with counts take it as well.
#'   Refused where `stc()` fits no binary outcome model.
#'
#' @section Several treatments or studies:
#' For data of more than two treatments or studies in the binomial, normal,
#' poisson and negbinomial families, every arm with patient-level data gets
#' its own outcome model, the GLM of the two-treatment STC with the same
#' link, covariates and checks, and every contrast is formed in each target
#' population named in `population`. The rows, effects and scales are those
#' of [marginal_effects()] for a fit of the same data: for each pair of
#' treatments, the earlier in the data (A) against the later (B), one
#' contrast per pair of arms and target, `h(A) - h(B)` on the effect's scale
#' `h` (the log odds ratio whatever the link, the risk difference and the
#' risk ratio for the binomial family; the mean difference for the normal
#' family; the rate ratio for counts). A modeled arm's outcome in a target is
#' its model's prediction standardized over that population as
#' [marginal_effects()] standardizes: a patient-level population's patients,
#' equally weighted, or an aggregate population's integration points, each
#' row weighted by `outcome_n` (binomial and normal) or, for counts, by its
#' patients or its exposure as `rate_row_weights` of [set_agd()] declares.
#' An aggregate arm has no model, so its outcome is known in its
#' own study's population only. A row under a target population is a
#' contrast in that population, and its `adjustment` says how it is formed:
#'
#' * `"adjusted"`: at least one arm has a model, and every arm has an
#'   outcome in the target, from its model or observed there.
#' * `"observed"`: both arms are aggregate arms of the target's own study,
#'   so both are observed in it and no adjustment is needed.
#' * `"not available"`: an arm is aggregate only and the target is not its
#'   population; `estimate` is `NA` and `note` says why. Populations are
#'   never mixed.
#'
#' A pair of aggregate arms of different studies has no target in which
#' both are observed. Its crude contrast, the [naive()] number, comes once,
#' after the rows of the targets, as an `"unadjusted"` row with
#' `population = NA` and a `variable` of the [naive()] form, its `note`
#' naming the populations it compares. A pair of aggregate arms of one study
#' has no such row: its `"observed"` row in that study's population is that
#' number. For survival data these rows contrast fitted curves instead (see
#' the survival part of this section).
#'
#' With `pool = "treatment"` the weights are used as given. A pooled row
#' under a target exists only when every arm of positive weight has an
#' outcome there (a model, or an aggregate arm of that study): it is
#' `"adjusted"` when one of them has a model and `"observed"` otherwise.
#' Otherwise it is not available, and its note names the arms that cannot
#' be evaluated in the target; weight zero on them, or `pool = "none"`,
#' gives the rows that can be formed. When no arm of positive weight has
#' patient-level data and they are not all of one study, the crude pooled
#' contrast comes once as an `"unadjusted"` row without a target. Arms of
#' weight zero enter no row, so nothing of them is estimated: no model, no
#' summary, and no share of the negative binomial dispersion or of the
#' common slopes.
#'
#' Standard errors are the delta-method ones of the two-treatment STC. Every
#' row is a difference of arm scores, each a function of that arm's own
#' estimates (its model's coefficients, or its observed summary), so the
#' covariance of all rows, in the `vcov` attribute, follows from the arms'
#' covariances: two rows covary when they share an arm, also across target
#' populations, through its model's coefficients, and a pooled row's
#' standard error comes from it.
#'
#' For the negative binomial family the arms' models share one dispersion,
#' as a fit of [mlumr()] has one: it maximizes the profile likelihood of the
#' arms' regressions, each with its own coefficients, and with one modeled
#' arm it is that arm's own estimate. As in the two-treatment STC its
#' uncertainty is not propagated. Each aggregate arm has one variance for
#' its observed total, used in every row it enters: the Poisson variance
#' plus the extra variation of its patients' rates over its rows' covariate
#' distributions, which comes from the regression of the modeled arms with
#' one intercept per arm and common slopes (the shape of the model
#' `mlumr(model = "spfa")` fits) at the shared dispersion. With one modeled
#' arm that is the two-treatment calculation. The `phi` attribute holds the
#' shared dispersion. With no modeled arm, the standard errors of the
#' negative binomial aggregate arms are `NA`, as in [naive()], with a
#' warning, and the `se_poisson_limit` column gives in those rows the
#' standard error at the Poisson limit, a lower bound.
#'
#' The result has class `mlumr_stc_network`: a data frame with the columns
#' of the [naive()] result for these data, `population` naming the target,
#' or `NA` for the crude rows, and attributes `vcov`, `weights` (when
#' pooled), `arms`, `models` (the fitted GLM of each modeled arm),
#' `separation`, `phi`, `family`, `link` and `conf_level`. Multiply
#' imputed data of this shape are pooled by Rubin's rules (see the section
#' on multiple imputation).
#'
#' Survival data of this shape give the effects [marginal_effects()]
#' reports for a fit of the same data with the same `distribution` and
#' `aux_by`: the scalar effect (the hazard ratio `HR` for a
#' proportional-hazards distribution; for an accelerated failure time one
#' the time ratio `TR`, or `EXP_DELTA_ETA`, the exponentiated location
#' contrast, where the arms' shapes differ), the RMST difference (`RMSTD`),
#' the RMST ratio (`RMSTR`) and the cumulative hazard ratio at the RMST
#' horizon (`CHR`, the ratio of the cumulative hazards `-log` of each arm's
#' standardized survival, pooled on its log as the hazard ratio is, its
#' interval from the same resamples), with the `at_time` and `horizon`
#' columns of [marginal_effects()]. The hazard ratio follows the time contract of
#' [marginal_effects()]: between arms of one baseline shape it is the limit
#' at the start of follow-up; with a baseline shape per arm it has no
#' default time and is left out, with a message, unless `at_time` gives the
#' times to read it at; at a time given every pair is read at that time,
#' `log E[h S] - log E[S]` of each arm standardized over the target, the
#' same times for the point estimate and every bootstrap resample. Each time
#' is used as given, while [marginal_effects()] reads a time at its nearest
#' fitted prediction time: to compare like with like, pass the fit's fitted
#' times (`fit$stan_data$pred_times`), the ones [marginal_effects()] reports
#' in its `at_time` column. The RMST horizon is `rmst_horizon`, by default
#' the rule of [mlumr()]: the smallest over the study arms of each arm's
#' largest observed time, censored or not, which is a fit's default under
#' every `intercepts` and `aux_by`. A horizon past an arm's follow-up warns and
#' names the arm. Every arm in a row is fitted as the two-treatment STC
#' fits its two arms, with the same distributions, checks and likelihoods:
#'
#' * `aux_by = ".study"` and `".trt"`: each arm on its own, a patient-level
#'   arm with its covariates and an aggregate arm without, so every arm has
#'   a baseline shape of its own; with two treatments this is the
#'   two-treatment per arm fit. A flexible baseline has knots over each
#'   arm's own times, the arms taking the coefficient count they can share,
#'   or `knots` as a list named by the arm labels (`"S1 (A)"`). The hazard
#'   ratio between two arms of different shapes changes with time and has
#'   no default time: it is left out, with a message, unless `at_time`
#'   gives the times to read it at, as in [marginal_effects()]. The
#'   exponential distribution has no shape, so its hazard ratio is reported
#'   without `at_time`: the t -> 0 limit, the ratio of the standardized
#'   hazards, with `at_time` 0, as [marginal_effects()] reads it.
#' * `aux_by = "none"`: each pair of arms of two treatments with one
#'   baseline shape, the comparison differing by a shift of the linear
#'   predictor and the covariate effects those of the patient-level arms,
#'   as in the two-treatment shared-shape fit. A patient-level arm and an
#'   aggregate arm are that fit; two patient-level arms, or two aggregate
#'   arms, are one likelihood with the shift. Under proportional hazards
#'   the hazard ratio of two patients with the same covariates is constant
#'   in time. The marginal one, of the standardized curves, in general is
#'   not where covariates act, because the arms' survivors come to differ;
#'   the value reported is its limit at the start of follow-up, as
#'   [marginal_effects()] reads a fit with one shape. A flexible baseline
#'   has the knots [mlumr()] places over every arm's times, or `knots` as
#'   one [make_knots()] result.
#'
#' An arm's scores in a target population are its fitted curve standardized
#' over the target's rows: a patient-level population's patients, equally
#' weighted, or an aggregate population's integration points, each arm of
#' the population weighted by its pseudo-individuals, as [mlumr()] weighs
#' the arms of one population. Rows are formed in a target, observed, not
#' available or unadjusted as for the other families. An `"observed"` or
#' `"unadjusted"` row also contrasts fitted curves, those of the
#' distribution to each aggregate arm, so its numbers are not the Cox and
#' Kaplan-Meier ones of [naive()]. The arms have no
#' intercepts of their own across studies, so a fit's `intercepts =
#' "hierarchical"` or `"treatment"` has no counterpart here: the benchmark
#' is that of an intercept per study arm. The standard errors and
#' `vcov` come from a bootstrap of every arm's rows, each resampled on its
#' own, with `n_boot` resamples and `seed`; with two arms it is the
#' bootstrap of the two-treatment STC, number for number, and with
#' `n_boot = 0` there are no standard errors. The target populations are
#' held fixed. A resample in which an arm's fit fails is left out of every
#' row, with a warning. The result has the attributes of the other families
#' but the dispersion, link, models and separation, and also
#' `distribution`, `aux_by`, `rmst_horizon`, `n_boot` (the resamples used),
#' `knots` and `fits`.
#'
#' @section Ordered categorical outcomes:
#' Ordered outcomes (`family = "ordered"` in [set_ipd()] and [set_agd()])
#' are data of the second shape, so the result is the table of the section
#' on several treatments, with the columns `cut` and `category` and the rows
#' of the ordered [naive()]: at each cut `k` (the label "at least" category
#' `k + 1`) the `LOR`, `RD` and `RR` of the exceedance `Q(k)`, and per
#' category the `RD_CATEGORY` of its probability. There is no `LINK_EFFECT`
#' row: each arm has cut points of its own, so no shift is common to two
#' arms.
#'
#' Each patient-level arm in the rows gets its own cumulative link
#' regression, `P(Y > k | x) = F(mu + x' beta - c_k)` with `c_1 = 0`, fitted
#' by maximum likelihood (the model [MASS::polr()] fits, with `method =
#' "loglog"` for the cloglog link). In a target population its exceedance
#' is standardized at each cut, `Q(k) = sum_i w_i F(mu + x_i' beta - c_k)`
#' over the target's rows and weights as for the other families, the
#' integration points of an aggregate population being those [mlumr()]
#' reads. A category's probability is the difference of the exceedances at
#' its two boundaries, formed from the standardized category masses. The
#' standard errors come from the delta method in the coefficients
#' `(mu, beta, log gaps)`, with their covariance the inverse observed
#' information. An aggregate arm in its own population is read as the
#' ordered [naive()] reads it, at the cuts all its rows report and with the
#' multinomial covariance of its rows. The `vcov` attribute holds the
#' covariance of every row: across cuts and categories, between rows that
#' share an arm, across targets and through pooling.
#'
#' An arm whose model has no finite maximum is refused, naming the arm: a
#' category no patient of the arm is in sends a cut point or a gap to the
#' boundary, and a covariate that separates the categories sends a
#' coefficient to infinity. With two categories the model is the binomial
#' `glm()` of the binary comparison, with its covariance, so the rows equal
#' those of binary data.
#'
#' @section Penalized outcome model of binary patients:
#' Where a combination of the covariates separates the patients with the
#' event from those without, or no patient or every patient has the event,
#' the maximum likelihood estimate of the outcome model is not finite and
#' `stc()` refuses the fit. `penalty = "firth"` gives a finite one. The
#' slopes maximize the log likelihood plus half the log determinant of the
#' expected information, Jeffreys' prior as a penalty: for the logit link
#' the bias-reducing penalty of Firth (1993), which Heinze and Schemper
#' (2002) proposed for separated data. Kosmidis and Firth (2021) show for the
#' logit, probit and complementary log-log links that this estimate is finite
#' whenever the design has full rank. Their model has no offset; with the
#' follow-up offset of binary patients paired with counts the finiteness was
#' checked numerically only. In a small data set the penalized likelihood can
#' have several local maxima, mostly under the complementary log-log link; the
#' fit is started from several points and keeps the highest maximum it
#' reaches, which is not proof that there is no higher one. Collinear
#' covariates are refused as without the penalty. The penalty is never chosen
#' for you: the refusal names it.
#'
#' The penalty also draws the predicted probabilities toward 1/2 (logit and
#' probit) or about 0.8 (complementary log-log), and the standardized risk is
#' an average of predictions. So the intercept is estimated again by maximum
#' likelihood with the penalized slopes held fixed, as Puhr et al. (2017)
#' proposed for the logit link; the mean fitted probability of the patients
#' is then their observed proportion under that link. Where no patient or
#' every patient has the event, that likelihood has no finite maximum either,
#' and the intercept takes its own one-parameter penalized fit: with zero
#' slopes and the logit link, `(r + 0.5) / (n + 1)`, the correction of
#' [naive()].
#'
#' For separated data the likelihood sets no limit to the separating
#' coefficients, so their size comes from the penalty and not from the data.
#' A standardized effect that rests on them does too. The printout says when
#' the data are separated, and `separation` records it. [mlumr()] is the
#' alternative: its prior is stated, can be changed and can be varied in
#' [prior_sensitivity()].
#'
#' The intervals are the delta-method ones, with the inverse expected
#' information at the estimate as the covariance. In simulations of nine
#' designs (30 to 200 patients, true standardized risks from 0.01 to 0.63, all
#' three links, 2000 samples each) the 95% intervals of the link-scale effect,
#' the risk difference and the standardized risk covered the truth in 94% to
#' 99% of all samples. In the samples that were separated they can fall short:
#' in the seven designs that gave such samples at a risk of 5% or more, the
#' interval of the risk difference covered in 89% to 96% of them. With 150
#' patients, four covariates and a risk of 5%, the risk of the separated
#' samples was underestimated by 0.017 on average, and every interval of the
#' risk difference that missed lay below the truth. With 30 patients and a
#' strong covariate the interval of the standardized risk covered in 87% of the
#' 78 separated samples; with a stronger one, in 96% of 721. With a risk of 1%
#' in 60 patients the intervals were wide and covered in 97% to 99% of all
#' samples.
#'
#' In the samples that were not separated the root mean squared errors of the
#' three quantities were at most 2% above those of maximum likelihood, and
#' mostly below. The second estimate of the intercept is what keeps a low risk
#' low: without it the standardized risk was 0.070 on average where the truth
#' was 0.053, and 0.025 where it was 0.010. It has a price: the root mean
#' squared errors were up to 5% larger with it at risks between 0.2 and 0.7,
#' and that of the link-scale effect was 11% larger at the risk of 0.053.
#'
#' @section Patient-level and aggregate data of two families:
#' The patient-level and the aggregate data may be of two families that
#' share one rate, the pairs [mlumr()] fits (see [naive()]). The outcome
#' model has the family of the patients: binary patients take the binomial
#' model with the complementary log-log link and offset `log(follow_up)`,
#' whose linear predictor is `log(t rate)`, the log cumulative hazard
#' through the follow-up `t`, and without the offset the log rate; count
#' patients take their own count model with the exposure offset. Only the
#' offset of the fitted model is set to `log(1)` when the model predicts at
#' the comparator's covariates. The result is that of the count family:
#' with two treatments `exp(result$estimate)` is the rate ratio, and with
#' several the table's `RR` rows are already rate ratios.
#'
#' Against count rows (binary patients against Poisson rows, negative
#' binomial patients against Poisson rows, and Poisson patients against
#' negative binomial rows) the model's rate is standardized over the rows'
#' integration points with the rows' weights (`rate_row_weights` of
#' [set_agd()]) and compared with the rows' observed rate, as for counts. The dispersion of a
#' negative binomial model adds nothing to Poisson rows. Poisson patients
#' carry no information on the dispersion of negative binomial rows, and
#' `stc()` does not estimate it from the rows' totals: the point estimates
#' are reported, the standard errors and intervals that need the dispersion
#' are `NA`, `phi` is `NA`, and a warning names the arm. Beside them the
#' result gives the standard errors at the Poisson limit, without the
#' variation the dispersion adds (`se_poisson_limit`,
#' `rd_se_poisson_limit`, or a column `se_poisson_limit` of a table): lower
#' bounds, from which no interval is formed. The exact
#' separation check of binary patients runs on the design without the
#' offset, which does not change whether the outcome is separated.
#'
#' Poisson patients against binary rows of `n_k` patients, `r_k` of them
#' with the event by `t_k`: one proportion observed by a time does not
#' identify the comparator's mean rate, so both arms are read on the rows'
#' follow-up schedule. The model's risk of the event by `t_k`,
#' `1 - exp(-t_k rate)`, averaged over row k's integration points, is the
#' index arm's proportion for that row, and each arm takes the log rate of
#' the grouped complementary log-log fit that [naive()] gives binary rows:
#' the index arm from these standardized proportions, the comparator from
#' its observed ones, with the variance of fixed strata. At one common time
#' `t` the contrast is the log ratio of the marginal cumulative hazards
#' through `t`, `log(-log S_A(t)) - log(-log S_B(t))`, with `S_A(t)` the
#' standardized survival through `t` over the rows' patients and `S_B(t)`
#' the observed one; at unequal times it is the ratio of the constant rates
#' fitted to that schedule, which depends on the schedule. [mlumr()] reports
#' for such data the ratio of mean rates, the marginal hazard ratio at time
#' zero; the two agree when the rate does not vary across the comparator's
#' patients. The result holds the schedule as `follow_up`. The limits of
#' scope of [naive()] apply: the rows are disjoint groups of patients, and
#' `n t` is the planned person-time. Each aggregate binary row enters
#' through its `r` events of `n` patients and its `t`, with the ordinary
#' binomial working variance. Rows with every event have an infinite crude
#' rate, and the rate difference and its standard error and interval are
#' `NA`. At unequal times a row whose standardized survival through `t`
#' underflows to zero is refused by name.
#'
#' With several treatments, each modeled arm has the model of its patients'
#' family. Standardized over binary rows, a modeled arm weighs the rows by
#' their patients `n`, or under `rate_row_weights = "exposure"` by their
#' planned person-time `n t`, as the fit weighs them, and two modeled
#' arms compare mean rates. A modeled arm compared with a binary aggregate
#' arm is read on that arm's follow-up schedule, which the row's note gives.
#' A row takes one binary aggregate arm of positive weight only: a row in
#' which a modeled arm meets two or more of them is not available, even when
#' they share a schedule, and its note names them.
#'
#' @section Multiple imputation:
#' With multiply imputed data (see [imputations()]) each imputation gets its
#' own STC, with its own outcome model and integration points and the same
#' arguments, and the results are pooled by
#' Rubin's rules as [naive()] describes: every estimate with a standard error
#' is the mean over imputations with the total variance
#' `W + (1 + 1/m) B` and a t interval on Rubin's (1987) degrees of freedom,
#' which are the Barnard and Rubin (1999) ones here because the
#' complete-data intervals use normal quantiles. The standardized
#' probability `p_hat_index` and its standard error are pooled on the
#' probability scale, and its interval is formed from them on the logit as
#' for one fit, with the t quantile, so identical imputations give the
#' complete-data interval. An interval
#' that is not a Wald interval and differs between imputations is `NA`. A
#' number that differs between imputations and has no standard error (a
#' dispersion `phi`) is averaged and named in `$mi$averaged`; anything else
#' that differs (the outcome model `glm_fit`) is `NULL` and named in
#' `$mi$unpooled`.
#' `$mi$pooled` has the pooling table and `$imputations` the `m` results.
#' For survival every imputation's bootstrap uses the same `seed`; when `seed`
#' is `NULL`, one is drawn from the session's random number stream.
#' Data with more than two treatments or studies give a table, pooled row
#' by row with its total covariance as [naive()] describes.
#'
#' @section Joint arms:
#' An arm declared with `subgroup_method = "joint"` in [set_agd()] is read
#' as the fit reads it. Its own outcome is its overall row's, as in
#' [naive()]. Its population, where a modeled arm is standardized to it, is
#' its reported cohort: the points of the cells of its two tables
#' (from [add_integration()]), each cell weighted by the share of the
#' cohort the reported margins give it, as [mlumr()]'s population
#' estimands read the arm. Where the latent correlation of the two table
#' covariates was estimated from patient-level data with a standard error,
#' [mlumr()] fits three nodes of its sampling distribution and pools them;
#' `stc()` standardizes at the same three nodes and pools the results as the
#' same mixture, at weights 1/6, 2/3 and 1/6: the estimate is
#' `sum(w theta)` and its variance `sum(w se^2) + sum(w (theta - thetabar)^2)`
#' (for a table, the same with covariance matrices), with normal intervals.
#' So the benchmark carries the uncertainty of the arm's population that
#' the fit carries, and it estimates the same quantity. The outcome models
#' are the same at every node. The `joint_pool` element (an attribute for a
#' table) holds the nodes, each node's result and the pooling table; the
#' central node's result is the one at the estimated correlation. A
#' supplied correlation gives one standardization.
#'
#' @return An object of class `mlumr_stc`, or for data with more than two
#'   treatments or studies one of class `mlumr_stc_network` (see the
#'   section on several treatments). Its `separation` component records
#'   the outcome of the binomial separation check: `status` is
#'   `"not_separated"` when the exact check ran and found none, `"unknown"`
#'   when only the fitted-value screen ran (it cannot see quasi-complete
#'   separation), and `"not_applicable"` for other outcome models. A
#'   separated fit, a count fit with no events, and a count fit whose
#'   finite maximum the exact check could not confirm are refused rather
#'   than returned. For binary patients `penalty` records the argument; under
#'   `"firth"` the fit is returned whatever the check finds, `status` can be
#'   `"separated"`, and `"unknown"` means that the check did not run.
#' @importFrom stats gaussian poisson dnorm
#' @export
#'
#' @details
#' A GLM is fitted to the IPD, its predictions are averaged over the
#' comparator covariate distribution (the integration points, or the AgD means
#' for the identity-link normal case) on the response scale, and the average
#' is contrasted with the reported comparator outcome, as in Ren et al.'s
#' unanchored STC. Standard errors are first-order delta-method values,
#' conditional on the integration grid and the reported comparator summaries.
#' The estimand is `E_B[m_A(X)] - E_B[Y_B]` in the comparator population
#' (`$rd` for binomial, `$md` for normal); `$estimate` is the link-scale
#' contrast of the two standardized quantities. Survival STC contrasts the
#' index RMST standardized to the comparator covariates with the RMST of a
#' fit to the pseudo-IPD: with no covariates when each arm is fitted on its
#' own, and at the comparator's integration points with the index
#' covariate effects when the baseline shape is shared. The effect
#' is not transported to the index population; `mlumr(model = "relaxed")`
#' estimates comparator-specific covariate effects for any other target.
#'
#' @references
#' Ren S, Ren S, Welton NJ, Strong M (2024). Advancing unanchored simulated
#' treatment comparisons: A novel implementation and simulation study.
#' *Research Synthesis Methods*, 15(4), 657-670.
#' \doi{10.1002/jrsm.1718}
#'
#' Remiro-Azocar A, Heath A, Baio G (2022). Parametric G-computation for
#' compatible indirect treatment comparisons with limited individual patient
#' data. *Research Synthesis Methods*, 13(6), 716-744.
#' \doi{10.1002/jrsm.1565}
#'
#' Firth D (1993). Bias reduction of maximum likelihood estimates.
#' *Biometrika*, 80(1), 27-38. \doi{10.1093/biomet/80.1.27}
#'
#' Heinze G, Schemper M (2002). A solution to the problem of separation in
#' logistic regression. *Statistics in Medicine*, 21(16), 2409-2419.
#' \doi{10.1002/sim.1047}
#'
#' Kosmidis I, Firth D (2021). Jeffreys-prior penalty, finiteness and
#' shrinkage in binomial-response generalized linear models. *Biometrika*,
#' 108(1), 71-82. \doi{10.1093/biomet/asaa052}
#'
#' Puhr R, Heinze G, Nold M, Lusa L, Geroldinger A (2017). Firth's logistic
#' regression with rare events: accurate effect estimates and predictions?
#' *Statistics in Medicine*, 36(14), 2302-2317. \doi{10.1002/sim.7273}
#'
#' @examples
#' \dontrun{
#' result <- stc(dat)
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
#' dat3 <- add_integration(combine_data(ipd, agd), n_int = 32,
#'                         x = distr(qnorm, mean = x_mean, sd = x_sd),
#'                         verbose = FALSE)
#' stc(dat3, population = "SC")
stc <- function(data, link = NULL, conf_level = 0.95, distribution = "weibull",
                n_boot = 200L, seed = NULL, rmst_horizon = NULL,
                n_knots = 7L, knots = NULL, aux_by = ".study",
                mspline_degree = NULL, population = NULL,
                pool = c("none", "treatment"), weights = NULL,
                at_time = NULL, aux_regression = NULL,
                penalty = c("none", "firth")) {

  penalty <- match.arg(penalty)
  if (inherits(data, "mlumr_mi_data")) {
    return(.mi_benchmark(stc, match.call(), environment()))
  }
  .validate_mlumr_data_object(data)
  .require_covariates(data, "stc",
                      "adjusts for covariates with an outcome regression",
                      " Use naive(), the comparison without covariates.")
  # A joint arm whose latent correlation was estimated: the nodes mlumr()
  # pools over, each read at its own cells.
  nodes <- .joint_pooling_nodes(data)
  if (!is.null(nodes)) {
    return(.stc_joint_pooled(match.call(), environment(), nodes, data))
  }
  .require_classic_shape(data, "stc")
  .note_subgroup_tables(data)
  .refuse_network_arguments(
    data, c("population", "pool", "weights")[
      c(!is.null(population), !missing(pool), !is.null(weights))
    ]
  )

  family <- data$family %||% "binomial"
  z <- .z_from_conf_level(conf_level)
  if (penalty != "none") .stc_refuse_penalty(data, family)

  if (family == "survival") {
    shared <- .resolve_aux_strata(aux_by) == 1L
    if (!is.null(mspline_degree) &&
          !(is.numeric(mspline_degree) && length(mspline_degree) == 1L &&
              is.finite(mspline_degree) && mspline_degree >= 0 &&
              mspline_degree == floor(mspline_degree))) {
      stop("`mspline_degree` must be a non-negative integer.", call. = FALSE)
    }
    network <- .is_network_data(data)
    # Data of the second shape have no index and comparator sources; every
    # arm gets a baseline of its own or shares one.
    if (!network) .validate_survival_studies(data, aux_by)
    if (!isTRUE(data$has_integration) && !(network && is.null(data$agd))) {
      stop("Survival STC requires comparator-population integration points. ",
           "Call add_integration() with a joint covariate distribution; ",
           "substituting aggregate means is not marginal standardization.",
           call. = FALSE)
    }
    .validate_mlumr_integer(n_boot, "n_boot", lower = 0L)
    if (n_boot == 1L) {
      stop("`n_boot` must be 0 (no bootstrap) or at least 2: the standard ",
           "error of a single resample is undefined.", call. = FALSE)
    }
    if (!is.null(seed)) {
      .validate_mlumr_integer(seed, "seed", lower = 0L)
    }
    .validate_mlumr_integer(n_knots, "n_knots", lower = 0L)
    aux_reg <- if (!is.null(aux_regression)) {
      .stc_survival_distribution(distribution, mspline_degree)
      .resolve_aux_regression(aux_regression, data,
                              .survival_distribution_info(distribution),
                              knots)
    }
    if (network) {
      return(.stc_mark_patients(.stc_network_survival(
        data, conf_level, population, pool, weights, distribution,
        n_boot = as.integer(n_boot), seed = seed, rmst_horizon = rmst_horizon,
        n_knots = as.integer(n_knots), knots = knots, shared = shared,
        mspline_degree = mspline_degree, at_time = at_time,
        aux_reg = aux_reg
      ), data))
    }
    if (!is.null(at_time)) {
      stop("`at_time` sets the times of the hazard ratio of survival data ",
           "with more than two treatments or studies; the two-treatment ",
           "survival STC reports the RMST difference and the cumulative ",
           "hazard ratio at the horizon, which have no evaluation time.",
           call. = FALSE)
    }
    out <- .stc_survival(data, conf_level, z, distribution,
                         n_boot = as.integer(n_boot), seed = seed,
                         rmst_horizon = rmst_horizon,
                         n_knots = as.integer(n_knots), knots = knots,
                         shared = shared, mspline_degree = mspline_degree,
                         aux_reg = aux_reg)
    # No binomial GLM, so the separation field says so instead of being absent.
    out$separation <- list(
      status = "not_applicable",
      reason = paste("survival STC fits no binomial GLM, so the separation",
                     "test does not apply")
    )
    class(out) <- c("mlumr_stc", "list")
    return(out)
  }
  if (!is.null(at_time)) {
    stop("`at_time` applies to survival data, whose hazard ratio is read at ",
         "a time; family '", family, "' has no time axis.", call. = FALSE)
  }
  # Refused as mlumr() refuses them: the other families have no baseline
  # hazard. `aux_by` has a default, so only a value given is refused.
  if (!is.null(aux_regression)) {
    stop("`aux_regression` is only used for family = 'survival': it ",
         "regresses the baseline shape, which the other families do not ",
         "have.", call. = FALSE)
  }
  if (!missing(aux_by)) {
    stop("`aux_by` is only used for family = 'survival': it stratifies the ",
         "baseline hazard, which the other families do not have.",
         call. = FALSE)
  }
  if (!is.null(mspline_degree)) {
    stop("`mspline_degree` describes a survival baseline hazard, which ",
         "family = '", family, "' does not have.", call. = FALSE)
  }
  if (identical(family, "ordered")) {
    return(.stc_mark_patients(
      .stc_ordered(data, link, conf_level, population, pool, weights,
                   penalty), data
    ))
  }
  if (.is_network_data(data)) {
    return(.stc_mark_patients(
      .stc_network(data, link, conf_level, population, pool, weights,
                   penalty), data
    ))
  }

  ipd <- data$ipd$data
  agd <- data$agd$data
  cov_names <- data$covariates

  # Each side is read with its own family; a pair of families reports the
  # count family of the rate they share.
  likelihoods <- .resolve_likelihoods(data, link, verbose = FALSE)
  family <- likelihoods$family
  link_resolved <- likelihoods$link_info$link
  ipd_family <- data$family %||% "binomial"
  agd_family <- .agd_row_likelihood(data)
  # Binary patients paired with counts: the complementary log-log model with
  # the follow-up offset, whose linear predictor is the log rate.
  timed <- ipd_family == "binomial" && family != "binomial"

  if (!isTRUE(data$has_integration) &&
        !(family == "normal" && link_resolved == "identity")) {
    stop("STC with a nonlinear link requires comparator-population integration ",
         "points. Call add_integration(); substituting aggregate covariate ",
         "means is generally biased.", call. = FALSE)
  }

  model <- .stc_outcome_model(ipd, cov_names, ipd_family,
                              if (timed) "cloglog" else link_resolved,
                              timed = timed, penalty = penalty)
  fit <- model$fit
  inv_phi <- model$inv_phi
  glm_params <- model$params

  comparator <- .stc_comparator_data(data, cov_names, family)
  newdata <- comparator$newdata
  n_int <- comparator$n_int

  beta_hat <- glm_params$beta_hat
  V <- glm_params$V

  out <- switch(family,
    binomial = .stc_binomial(data, fit, ipd, agd, newdata, link_resolved,
                             conf_level, z, beta_hat, V, n_int),
    normal = .stc_normal(data, fit, ipd, agd, newdata, link_resolved,
                         conf_level, z, beta_hat, V, n_int),
    poisson = ,
    negbinomial = if (agd_family == "binomial") {
      .stc_count_timed(data, fit, agd, newdata, conf_level, z, beta_hat, V,
                       n_int)
    } else {
      # The dispersion of the comparator rows: the outcome model's beside
      # negative binomial patients, none for Poisson rows, and not
      # estimated beside Poisson patients.
      agd_inv_phi <- if (agd_family != "negbinomial") {
        0
      } else if (ipd_family == "negbinomial") {
        inv_phi
      } else {
        .warn_agd_dispersion(.treatment_labels(data)[[2L]])
        NA_real_
      }
      res <- .stc_count(data, fit, ipd, agd, newdata, link_resolved,
                        conf_level, z, beta_hat, V, n_int, family,
                        agd_inv_phi)
      if (is.na(agd_inv_phi)) {
        # The standard errors at the Poisson limit, beside the NA: lower
        # bounds, without the variation the rows' dispersion adds.
        limit <- .stc_count(data, fit, ipd, agd, newdata, link_resolved,
                            conf_level, z, beta_hat, V, n_int, family, 0)
        res$se_poisson_limit <- limit$se
        res$rd_se_poisson_limit <- limit$rd_se
      }
      res
    },
    stop("Unsupported outcome family.", call. = FALSE)
  )
  if (family == "negbinomial") {
    out$phi <- if (ipd_family == "negbinomial") 1 / inv_phi else NA_real_
  }

  out$separation <- glm_params$separation
  if (ipd_family == "binomial") out$penalty <- penalty
  class(out) <- c("mlumr_stc", "list")
  out
}

#' Refuse a penalty where stc() fits no binary outcome model
#' @noRd
.stc_refuse_penalty <- function(data, family) {
  fits <- if (family == "binomial" ||
                (family == "ordered" && length(data$categories) == 2L)) {
    if (!is.null(data$ipd)) return(invisible())
    "these data hold aggregate sources only, so stc() fits no outcome model"
  } else if (family == "survival") {
    "survival STC fits survival curves"
  } else if (family == "ordered") {
    paste("the outcome model of ordered data with more than two categories",
          "is a cumulative link model")
  } else {
    paste0("the outcome model of family = '", family, "' is not binary")
  }
  stop("`penalty = \"firth\"` penalizes the outcome model of binary ",
       "patients; ", fits, ".", call. = FALSE)
}

#' Fit the STC outcome model to the patients of one arm
#'
#' The GLM of the family and link on the covariates (with the exposure
#' offset for counts), checked by [.stc_glm_parameters()].
#' @param inv_phi For the negative binomial family, a dispersion `1 / phi`
#'   to fit at (one shared by several arms' models), or `NULL` to estimate
#'   it from this arm.
#' @param timed For binary patients paired with count data: the binomial
#'   model takes the offset `log(.follow_up)`, so that under the
#'   complementary log-log link its linear predictor is the log rate.
#' @param penalty For the binomial family, `"firth"` for the penalized fit of
#'   [.stc_penalized_fit()].
#' @return A list of `fit`, `inv_phi` (the estimate of `1 / phi`, zero but
#'   for the negative binomial family) and `params`, the checked
#'   coefficients, their covariance and the separation status.
#' @noRd
.stc_outcome_model <- function(ipd, cov_names, family, link_resolved,
                               inv_phi = NULL, timed = FALSE,
                               penalty = "none") {
  if (family == "negbinomial" && !is.null(inv_phi)) {
    formula <- .stc_formula(cov_names, family)
    fit <- glm(formula, family = poisson(link = "log"), data = ipd)
    if (inv_phi > 0) {
      start <- stats::coef(fit)
      fit <- suppressWarnings(glm(
        formula, family = MASS::negative.binomial(1 / inv_phi), data = ipd,
        start = if (!anyNA(start)) start
      ))
    }
    return(list(fit = fit, inv_phi = inv_phi,
                params = .stc_glm_parameters(fit, family)))
  }
  inv_phi <- 0
  if (.is_count_family(family)) {
    count_fit <- .fit_count_glm(.stc_formula(cov_names, family), ipd, family)
    # A fit that did not converge or has no events is refused below, with
    # its own reason.
    if (!is.null(count_fit$reason)) {
      stop("The dispersion of the STC negative binomial outcome model could ",
           "not be estimated: ", count_fit$reason, ". Use mlumr(), which ",
           "puts a prior on the dispersion.", call. = FALSE)
    }
    fit <- count_fit$fit
    inv_phi <- count_fit$inv_phi
  } else {
    glm_family <- if (family == "binomial") {
      binomial(link = link_resolved)
    } else {
      gaussian(link = link_resolved)
    }
    formula <- .stc_formula(cov_names, family, timed)
    start <- NULL
    if (family == "normal" && link_resolved == "log") {
      # glm() would start a log link at the outcomes themselves, which a
      # zero outcome rules out; it starts at their mean instead.
      mean_outcome <- mean(ipd[[".outcome"]])
      if (!is.finite(mean_outcome) || mean_outcome <= 0) {
        stop("A log link models a positive mean, and the mean outcome of ",
             "the index IPD is ", format(mean_outcome, digits = 4),
             ", so it has no starting value. Use link = \"identity\".",
             call. = FALSE)
      }
      start <- c(log(mean_outcome),
                 rep(0, ncol(stats::model.matrix(formula, ipd)) - 1L))
    }
    fit <- if (penalty == "firth") {
      glm(formula, family = glm_family, data = ipd,
          method = .stc_penalized_fit)
    } else {
      glm(formula, family = glm_family, data = ipd, start = start)
    }
  }
  list(fit = fit, inv_phi = inv_phi,
       params = .stc_glm_parameters(fit, family, penalty))
}

#' Build the STC GLM formula without assuming syntactic covariate names
#'
#' Counts take the offset `log(.exposure)`, and binary patients paired with
#' counts (`timed`) the offset `log(.follow_up)`.
#' @noRd
.stc_formula <- function(cov_names, family, timed = FALSE) {
  terms <- lapply(cov_names, as.name)
  offset <- if (.is_count_family(family)) ".exposure" else if (timed) {
    ".follow_up"
  }
  if (!is.null(offset)) {
    terms <- c(terms, list(call("offset", call("log", as.name(offset)))))
  }
  rhs <- Reduce(function(left, right) call("+", left, right), terms)
  stats::as.formula(call("~", as.name(".outcome"), rhs),
                    env = parent.frame())
}

#' Validate fitted STC GLM parameters before delta-method calculations
#' @noRd
.stc_glm_parameters <- function(fit, family, penalty = "none") {
  if (!isTRUE(fit$converged)) {
    stop("STC GLM did not converge; check the IPD model or use ",
         if (family == "binomial" && penalty == "none") {
           "penalty = \"firth\" or "
         }, "mlumr().", call. = FALSE)
  }
  # Decided before the coefficients are read: a fit with no finite maximum
  # can stop at finite numbers.
  separation <- if (.is_count_family(family)) {
    .stc_refuse_count_recession(fit, family)
  } else if (penalty == "firth") {
    # The estimate is finite either way, so the check only informs.
    .stc_separation_status(.stc_drop_offset(fit))
  } else {
    .stc_refuse_separation(fit)
  }
  beta_hat <- coef(fit)
  # The scale of a count model is one: a negative binomial `glm` at a fixed
  # dispersion would otherwise estimate it.
  V <- if (.is_count_family(family)) vcov(fit, dispersion = 1) else vcov(fit)
  if (anyNA(beta_hat) || anyNA(V)) {
    .stc_stop_aliased()
  }
  if (any(!is.finite(beta_hat)) || any(!is.finite(V))) {
    stop(
      paste(
        "STC GLM produced non-finite coefficients or covariance terms.",
        "This can occur with separation, collinearity, or insufficient",
        "outcome variation; consider mlumr() for a Bayesian fit."
      ),
      call. = FALSE
    )
  }
  list(beta_hat = beta_hat, V = V, separation = separation)
}

#' Refuse an outcome model with a rank-deficient design
#' @noRd
.stc_stop_aliased <- function() {
  stop("STC GLM produced aliased coefficients or covariance terms. Check for ",
       "collinear covariates or insufficient variation.", call. = FALSE)
}

#' Refuse a count fit whose likelihood has no finite maximum
#'
#' The log likelihood of a log-linear count model rises toward a supremum it
#' never attains along a direction `d` of the coefficients where the linear
#' predictor is unchanged for every row with events and falls for a row
#' without: with no events at all, or with a covariate stratum that has
#' none. Iterative reweighting stops there and reports convergence. That
#' direction separates the binary data in which a row with events is both a
#' success and a failure and a row without is a failure, so the linear
#' program of [.stc_separation_status()] finds it. Where the rows with
#' events span the design there is no such direction and no program is run;
#' where they do not and the program cannot run, the fit is refused.
#' @param fit A fitted count `glm`.
#' @param family `"poisson"` or `"negbinomial"`.
#' @return The status list recorded on the result, invisibly.
#' @noRd
.stc_refuse_count_recession <- function(fit, family) {
  label <- if (family == "poisson") "Poisson" else "negative binomial"
  refuse <- function(why) {
    stop("The STC outcome model has ", why, ", so the ", label,
         " likelihood has no finite maximum and the fit would describe ",
         "where the iteration stopped. Use mlumr(), whose prior makes the ",
         "posterior proper.", call. = FALSE)
  }
  has_events <- fit$y > 0
  if (!any(has_events)) refuse("no events")
  status <- list(
    status = "not_applicable",
    reason = paste("the outcome model is", paste0(label, ","),
                   "so the binomial separation test does not apply")
  )
  X <- stats::model.matrix(fit)
  rank_of <- function(m) qr(m)$rank
  if (rank_of(X[has_events, , drop = FALSE]) == rank_of(X)) {
    return(invisible(status))
  }
  screen <- data.frame(.events = as.integer(has_events), .none = 1L)
  screen$.X <- X
  exact <- .stc_separation_status(
    suppressWarnings(glm(cbind(.events, .none) ~ .X - 1, family = binomial(),
                         data = screen))
  )
  if (identical(exact$status, "separated")) {
    refuse("no events along a direction of its covariates")
  }
  # Here a finite maximum is in doubt, and a fit without one stops at finite
  # numbers that look like an estimate: unchecked, it is not returned.
  if (!identical(exact$status, "not_separated")) {
    # Installing the package helps only when it is what is missing.
    install <- if (requireNamespace("detectseparation", quietly = TRUE)) {
      ""
    } else {
      " Install detectseparation to run it."
    }
    stop("The STC outcome model has rows without events that the rows with ",
         "events do not span, and the check that its ", label,
         " likelihood has a finite maximum did not run, because ",
         exact$reason, ".", install, " Use mlumr(), whose prior makes the ",
         "posterior proper.", call. = FALSE)
  }
  invisible(status)
}

#' Fit the count outcome model of the frequentist benchmarks
#'
#' The Poisson regression for `family = "poisson"`, and for
#' `family = "negbinomial"` the negative binomial (NB2) regression, a count
#' of mean `m` having variance `m + m^2 / phi`. The Poisson model is the
#' boundary `1 / phi = 0`.
#' @return A list of `fit`, of `inv_phi`, the estimate of `1 / phi`, of
#'   `dispersion`: `"poisson"` for the Poisson family, `"estimated"`,
#'   `"boundary"` where the Poisson fit is the maximum, and
#'   `"not_estimated"` where the Poisson fit did not converge, there are no
#'   events or the profile has no maximum to report, which leaves the caller
#'   to refuse or to say so, and of `reason`, which says why in the last
#'   case.
#' @noRd
.fit_count_glm <- function(formula, data, family) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  result <- function(fit, inv_phi, dispersion, reason = NULL) {
    list(fit = fit, inv_phi = inv_phi, dispersion = dispersion,
         reason = reason)
  }
  if (family == "poisson") return(result(fit, 0, "poisson"))
  if (!isTRUE(fit$converged) || all(fit$y == 0)) {
    return(result(fit, 0, "not_estimated"))
  }
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("family = \"negbinomial\" needs the MASS package for naive() and ",
         "stc(). Install it with install.packages(\"MASS\").", call. = FALSE)
  }
  profile <- .nb_dispersion_profile(formula, data, fit)
  if (is.na(profile$inv_phi)) {
    return(result(fit, 0, "not_estimated", profile$reason))
  }
  if (profile$inv_phi == 0) return(result(fit, 0, "boundary"))
  result(profile$fit, profile$inv_phi, "estimated")
}

#' Maximize the negative binomial likelihood over its dispersion
#'
#' The likelihood profiled over the coefficients, as a function of
#' `1 / phi`. It need not have one maximum: the Poisson boundary can be a
#' local maximum, the likelihood falling as `1 / phi` leaves zero, while a
#' higher one lies further out, narrower than a decade. So the profile is
#' read on a grid of eight points a decade, every local maximum of the grid
#' is refined between its neighbors, and the best of them is compared with
#' the Poisson fit.
#'
#' The grid ends where no dispersion can improve on the Poisson fit. No
#' negative binomial likelihood at a given `1 / phi` exceeds the saturated
#' one, each count at its own mean, and that falls as `1 / phi` grows: in the
#' size `s = phi` its derivative for a count `y > 0` is
#' `sum(1 / (s + 0:(y - 1))) - log(1 + y / s)`, positive because the sum
#' exceeds the integral of `1 / t` from `s` to `s + y`. Past the `1 / phi`
#' where it falls to the Poisson likelihood, every fit is below the Poisson
#' one. Where `1 / phi` is small against the counts the profile is near its
#' quadratic expansion about the boundary, with at most one maximum, so
#' there the grid holds whole decades, from `1e-8`, and is extended below
#' it, a decade at a time, only while its first point is the best and
#' improves on the Poisson fit. A search stopped
#' by `limit` with the likelihood still rising, or a maximum found against a
#' point whose fit failed, is not reported. Near the boundary an iteration
#' in `phi` itself, as in [MASS::glm.nb()], runs to its limit; the profile
#' has no such difficulty.
#' @param poisson_fit The Poisson fit of the same model.
#' @param limit The smallest and the largest `1 / phi` the search may reach.
#' @return A list of `inv_phi`, zero where no negative binomial model
#'   improves on the Poisson fit and `NA` where no maximum was found, of
#'   `fit`, the regression at that dispersion, and of `reason`, which says
#'   why no maximum was found.
#' @noRd
.nb_dispersion_profile <- function(formula, data, poisson_fit,
                                   limit = c(1e-16, 1e12)) {
  y <- poisson_fit$y
  loglik_poisson <- sum(stats::dpois(y, stats::fitted(poisson_fit),
                                     log = TRUE))
  start <- stats::coef(poisson_fit)
  if (anyNA(start)) start <- NULL
  at <- function(log_inv_phi) {
    size <- exp(-log_inv_phi)
    fit <- tryCatch(
      suppressWarnings(glm(formula, family = MASS::negative.binomial(size),
                           data = data, start = start)),
      error = function(e) NULL
    )
    if (is.null(fit) || !isTRUE(fit$converged)) {
      return(list(loglik = -Inf, fit = NULL))
    }
    loglik <- sum(stats::dnbinom(y, size = size, mu = stats::fitted(fit),
                                 log = TRUE))
    list(loglik = if (is.finite(loglik)) loglik else -Inf, fit = fit)
  }
  score <- function(v) at(v)$loglik
  not_found <- function(reason) {
    list(inv_phi = NA_real_, fit = NULL, reason = reason)
  }
  poisson <- list(inv_phi = 0, fit = poisson_fit)
  improves <- function(loglik) loglik > loglik_poisson + 1e-7
  ends <- log10(limit)
  events <- y[y > 0]
  saturated <- function(decade) {
    sum(stats::dnbinom(events, size = 10^-decade, mu = events, log = TRUE))
  }
  # Near the boundary the saturated likelihood is the Poisson one, so here
  # no dispersion can improve on the Poisson fit.
  if (!improves(saturated(ends[1L]))) return(poisson)
  top <- if (saturated(ends[2L]) < loglik_poisson) {
    stats::uniroot(function(d) saturated(d) - loglik_poisson, ends,
                   tol = 1e-6)$root
  } else {
    ends[2L]
  }
  # In decades of 1 / phi up to the first point at or past `top`: eight to
  # a decade, and whole decades where `1 / phi` times the largest count or
  # mean is below 1e-3. There the profile is within a relative 1e-3 of its
  # quadratic expansion about the boundary, with at most one maximum.
  last <- ceiling(round(8 * top, 6)) / 8
  fine <- min(floor(log10(1e-3 / max(y, stats::fitted(poisson_fit)))),
              floor(last) - 1)
  decades <- unique(pmin(c(if (fine > -8) -8:(fine - 1),
                           seq(8 * fine, 8 * last) / 8), ends[2L]))
  on_grid <- vapply(decades * log(10), score, numeric(1))
  if (!any(is.finite(on_grid))) {
    return(not_found("no negative binomial fit converged"))
  }
  while (which.max(on_grid) == 1L && improves(on_grid[1L]) &&
           decades[1L] > ends[1L]) {
    decades <- c(decades[1L] - 1, decades)
    on_grid <- c(score(decades[1L] * log(10)), on_grid)
  }
  grid <- decades * log(10)
  n <- length(grid)
  # Every local maximum of the grid; a plateau counts once.
  peaks <- which(is.finite(on_grid) &
                   on_grid > c(-Inf, on_grid[-n]) &
                   on_grid >= c(on_grid[-1L], -Inf))
  # A failed fit scores -Inf, which optimize() reports replacing.
  found <- lapply(peaks, function(i) {
    if (i == 1L || i == n) {
      return(list(at = grid[i], loglik = on_grid[i], i = i))
    }
    refined <- suppressWarnings(stats::optimize(
      score, interval = grid[c(i - 1L, i + 1L)], maximum = TRUE, tol = 1e-9
    ))
    if (refined$objective >= on_grid[i]) {
      list(at = refined$maximum, loglik = refined$objective, i = i)
    } else {
      list(at = grid[i], loglik = on_grid[i], i = i)
    }
  })
  best <- found[[which.max(vapply(found, `[[`, numeric(1), "loglik"))]]
  if (!improves(best$loglik)) return(poisson)
  if (best$i == 1L || best$i == n) {
    return(not_found(sprintf(
      "the likelihood still rises at 1 / phi = %s, where the search ends",
      format(exp(best$at), digits = 3)
    )))
  }
  log_inv_phi <- best$at
  # A neighbor whose fit failed brackets nothing. Where the fits also fail
  # just past the maximum found, toward it, that is where the fits stop,
  # not where the likelihood does.
  bracket <- grid[best$i + c(-1L, 1L)]
  failed <- bracket[!is.finite(on_grid[best$i + c(-1L, 1L)])]
  past <- log_inv_phi + 0.01 * sign(failed - log_inv_phi)
  if (!all(is.finite(vapply(past, score, numeric(1))))) {
    return(not_found(sprintf(
      "the likelihood still rises at 1 / phi = %s, where the fits stop",
      format(exp(log_inv_phi), digits = 3)
    )))
  }
  list(inv_phi = exp(log_inv_phi), fit = at(log_inv_phi)$fit)
}

#' Refuse a separated binomial fit
#'
#' A separated GLM reports convergence with finite coefficients. Complete
#' separation shows in the fitted values; quasi-complete separation needs the
#' linear program in [.stc_separation_status()].
#' @return The separation status, invisibly (`status` and `reason`). A
#'   separated fit throws instead.
#' @noRd
.stc_refuse_separation <- function(fit) {
  fam <- tryCatch(stats::family(fit)$family, error = function(e) NA_character_)
  if (!identical(fam, "binomial")) {
    return(invisible(list(
      status = "not_applicable",
      reason = paste("the outcome model is not binomial, so the separation",
                     "test does not apply")
    )))
  }
  if (!is.null(fit$offset)) {
    # glm() bounds a probability at zero and one within rounding, and with
    # it the likelihood of a patient fitted on the wrong side, so it can
    # report convergence far from the maximum, which has no such bound.
    if (any(abs(fit$y - stats::fitted(fit)) >= 1 - 4 * .Machine$double.eps)) {
      stop("The STC outcome model did not reach its maximum: the fitted rate ",
           "gives the outcome of a patient a probability of zero. The ",
           "events of patients with a very short follow-up do not fit one ",
           "rate with the patients followed for longer; check `follow_up`, ",
           "or use mlumr().", call. = FALSE)
    }
    fit <- .stc_drop_offset(fit)
  }
  mu <- stats::fitted(fit)
  mu <- mu[is.finite(mu)]
  if (!length(mu)) {
    return(invisible(list(
      status = "unknown",
      reason = "the fit has no finite fitted values to screen"
    )))
  }
  eps <- .Machine$double.eps^0.5
  # Every fitted probability at a boundary, not all at the same one: a
  # perfectly separating covariate sends the two groups to opposite ends.
  if (all(mu < eps | mu > 1 - eps)) {
    stop("The STC outcome model is separated: every fitted probability sits ",
         "at 0 or 1, so the maximum likelihood estimate is not finite. Use ",
         "mlumr(), whose prior makes the posterior proper, or ",
         "penalty = \"firth\", the penalized fit.", call. = FALSE)
  }
  exact <- .stc_separation_status(fit)
  if (identical(exact$status, "unknown")) {
    warning("The exact separation check did not run for the STC outcome ",
            "model, because ", exact$reason, ". The fitted-value screen ",
            "cannot see quasi-complete separation, so treat the estimate as ",
            "unverified; install detectseparation to run the check.",
            call. = FALSE)
  }
  if (identical(exact$status, "separated")) {
    stop("The STC outcome model is separated: a linear combination of the ",
         "covariates separates the outcome, so the maximum likelihood ",
         "estimate is not finite. Use mlumr(), whose prior makes the ",
         "posterior proper, or penalty = \"firth\", the penalized fit.",
         call. = FALSE)
  }
  invisible(exact)
}

#' The design of a binomial fit without its offset, for the separation check
#'
#' An offset (the follow-up of binary patients paired with counts) only
#' shifts the linear predictor, so whether the outcomes are separated is a
#' question of the design alone, while a fitted probability is near zero or
#' one for a very short or long follow-up too. `glm()` also refits the null
#' model of an offset fit with its `method`, which the linear program cannot
#' be. So both read the same design without the offset.
#' @return A `glm` without an offset; `fit` itself when it has none.
#' @noRd
.stc_drop_offset <- function(fit) {
  if (is.null(fit$offset)) return(fit)
  screen <- data.frame(.y = fit$y)
  screen$.X <- stats::model.matrix(fit)
  suppressWarnings(glm(.y ~ .X - 1, family = binomial(), data = screen))
}


#' Exact separation test, when the optional dependency is present
#'
#' Separation is a linear-programming question, which \pkg{detectseparation}
#' solves. Without it, or when the refit errors, the status is `"unknown"`
#' with the reason; a warning from the refit is muffled, since a separated
#' fit is the case that warns.
#'
#' @param fit A fitted binomial `glm`.
#' @return A list with `status`, one of `"separated"`, `"not_separated"` or
#'   `"unknown"`, and `reason`, a string explaining an unknown.
#' @noRd
.stc_separation_status <- function(fit) {
  unknown <- function(reason) list(status = "unknown", reason = reason)
  if (!requireNamespace("detectseparation", quietly = TRUE)) {
    return(unknown(paste("the optional detectseparation package is not",
                         "installed, so the linear program was not run")))
  }
  # Rebuild the fit's own call in the environment its formula was built in;
  # `update()` would evaluate in this frame and not find the data.
  cl <- stats::getCall(fit)
  if (is.null(cl)) {
    return(unknown("the fit records no call, so it could not be re-run"))
  }
  cl$method <- quote(detectseparation::detect_separation)
  env <- environment(stats::formula(fit))
  if (!is.environment(env)) {
    env <- parent.frame()
  }
  # Warnings are muffled: a separated refit is the case that warns.
  failure <- NULL
  outcome <- tryCatch(
    withCallingHandlers(eval(cl, env)$outcome,
                        warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) {
      failure <<- conditionMessage(e)
      NA
    }
  )
  if (!is.null(failure)) {
    return(unknown(paste0("the linear program could not be run: ", failure)))
  }
  if (length(outcome) != 1L || !is.logical(outcome) || is.na(outcome)) {
    return(unknown("the linear program returned no usable outcome"))
  }
  list(status = if (outcome) "separated" else "not_separated", reason = NA)
}

#' Build a model matrix aligned with fitted GLM coefficients
#' @noRd
.stc_model_matrix <- function(fit, newdata) {
  X <- stats::model.matrix(stats::delete.response(stats::terms(fit)), newdata)
  beta_names <- names(coef(fit))
  missing_cols <- setdiff(beta_names, colnames(X))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Cannot build STC model matrix columns: %s",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  X[, beta_names, drop = FALSE]
}

#' Binomial STC estimator
#' @noRd
.stc_binomial <- function(data, fit, ipd, agd, newdata, link_resolved,
                          conf_level, z, beta_hat, V, n_int) {
  weights <- if (!is.null(attr(newdata, "point_weights"))) {
    attr(newdata, "point_weights")
  } else if (data$has_integration) {
    .stacked_point_weights(data, agd[[".n"]], n_int)
  } else {
    agd[[".n"]]
  }
  eta_comp <- as.numeric(predict(fit, newdata = newdata, type = "link"))
  lp_comp <- .binary_log_probs(eta_comp, link_resolved)
  log_p_A_comp <- .weighted_log_mean_exp(lp_comp$event, weights)
  log_q_A_comp <- .weighted_log_mean_exp(lp_comp$nonevent, weights)
  p_hat_A_comp <- exp(log_p_A_comp)
  n_B <- sum(agd[[".n"]])
  p_B <- sum(agd[[".r"]]) / n_B
  p_B_effect <- bound_probability(p_B, n_B)
  row_p <- agd[[".r"]] / agd[[".n"]]
  row_w <- .normalize_weights(agd[[".n"]])
  # Boundary correction from the pooled n, as `.naive_binomial()` does, so
  # the answer does not depend on how the arm was tabulated.
  row_p_effect <- bound_probability(row_p, n_B)
  var_p_B_effect <- sum(
    row_w^2 * row_p_effect * (1 - row_p_effect) / agd[[".n"]]
  )

  comp_delta <- .stc_binomial_comparator_delta(
    fit, newdata, weights, beta_hat, V, link_resolved,
    log_p_A_comp, log_q_A_comp, p_B_effect, var_p_B_effect
  )

  estimate <- comp_delta$link_effect
  se <- comp_delta$link_effect_se
  # A variance on the risk scale underflows for a risk below about 1e-154;
  # the logit interval would then need the gradient of log p.
  p_hat_A_comp_se <- .sqrt_variance(comp_delta$var_p_A,
                                    "comparator probability variance")
  # Boundary-corrected variance on the absolute scale too, so a zero-event
  # comparator arm still contributes uncertainty.
  p_B_se <- .sqrt_variance(var_p_B_effect, "comparator probability variance")
  # The standardized index probability is a prediction (delta-method
  # interval on its logit); the observed comparator arm gets an exact one.
  p_hat_A_comp_ci <- .risk_interval(p_hat_A_comp, p_hat_A_comp_se, z)
  p_B_ci <- .clopper_pearson_interval(sum(agd[[".r"]]), n_B, conf_level)

  rd <- p_hat_A_comp - p_B
  se_rd <- .sqrt_variance(comp_delta$var_p_A + var_p_B_effect,
                          "risk-difference variance")

  log_rr <- log_p_A_comp - log(p_B_effect)
  se_log_rr <- .sqrt_variance(
    comp_delta$var_log_p_A + var_p_B_effect / p_B_effect^2,
    "log-risk-ratio variance"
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
    population = "comparator",
    p_index_comparator = p_hat_A_comp,
    p_hat_index = p_hat_A_comp,
    p_hat_index_se = p_hat_A_comp_se,
    p_hat_index_lower = p_hat_A_comp_ci$lower,
    p_hat_index_upper = p_hat_A_comp_ci$upper,
    p_comparator_comparator = p_B,
    p_comparator = p_B,
    p_comparator_se = p_B_se,
    p_comparator_lower = p_B_ci$lower,
    p_comparator_upper = p_B_ci$upper,
    rd = rd,
    rd_se = se_rd,
    rd_lower = max(rd - z * se_rd, -1),
    rd_upper = min(rd + z * se_rd, 1),
    log_rr = log_rr,
    log_rr_se = se_log_rr,
    log_rr_lower = log_rr - z * se_log_rr,
    log_rr_upper = log_rr + z * se_log_rr,
    glm_fit = fit,
    data = data
  )
}

#' Comparator-population delta-method terms for binomial STC
#'
#' The standardized event probability is `p = sum(w_i p_i) / sum(w_i)` over
#' the comparator grid; its gradient in the coefficients is analytic, so the
#' uncertainty does not depend on the predictors' units. The gradients are
#' formed from the log probabilities; see [.stc_binomial_gradients()].
#' @noRd
.stc_binomial_comparator_delta <- function(fit, newdata, weights,
                                           beta_hat, V, link_resolved,
                                           log_p_A, log_q_A, p_B,
                                           var_p_B) {
  X_comp_design <- .stc_model_matrix(fit, newdata)
  eta <- as.vector(X_comp_design %*% beta_hat)
  grads <- .stc_binomial_gradients(X_comp_design, eta, weights, link_resolved)
  grad_link <- grads$link
  grad_mean <- grads$mean
  grad_log_p <- grads$log_mean

  var_link_A <- as.numeric(t(grad_link) %*% V %*% grad_link)
  var_link_B <- link_derivative_response(p_B, link_resolved)^2 * var_p_B
  var_link_effect <- .nonnegative_variance(var_link_A + var_link_B,
                                           "comparator link-effect variance")
  var_p_A <- .nonnegative_variance(as.numeric(t(grad_mean) %*% V %*% grad_mean),
                                   "comparator probability variance")
  var_log_p_A <- .nonnegative_variance(
    as.numeric(t(grad_log_p) %*% V %*% grad_log_p),
    "comparator log-probability variance"
  )

  list(
    link_effect = .binary_link_from_logs(log_p_A, log_q_A, link_resolved) -
      link_fun(p_B, link_resolved),
    link_effect_se = sqrt(var_link_effect),
    var_link_effect = var_link_effect,
    var_p_A = var_p_A,
    var_log_p_A = var_log_p_A
  )
}

#' Analytic gradients of the standardized binomial functionals
#'
#' With `log p_i` and `log q_i` the event and non-event log probabilities at
#' each grid point, the standardized log probability is
#' `log(sum(w_i p_i) / sum(w_i))` and its gradient is
#' `sum(c_i (d log p_i / d eta) X_i)` with `c_i = w_i p_i / sum(w p)`. The
#' per-point derivatives are `q_i` (logit), `phi(eta) / Phi(eta)` (probit)
#' and `exp(eta - exp(eta)) / p_i` (cloglog), formed from the log
#' probabilities so tail points keep their share. The link-scale functional
#' follows by the chain rule on the two log means.
#'
#' @param X Comparator design, one row per grid point.
#' @param eta Linear predictor at each grid point.
#' @param weights Non-negative weights, one per grid point.
#' @param link The binomial link.
#' @return List of gradient vectors `log_mean`, `log_nonevent_mean`, `mean`
#'   and `link`, one entry per coefficient.
#' @noRd
.stc_binomial_gradients <- function(X, eta, weights,
                                    link = c("logit", "probit", "cloglog")) {
  link <- match.arg(link)
  if (any(!is.finite(weights)) || any(weights < 0)) {
    stop("`weights` must be finite and non-negative.", call. = FALSE)
  }
  # A point with no weight has no share; keeping it would put log(0) beside
  # a log probability of -Inf and make NaN of nothing.
  keep <- weights > 0
  X <- X[keep, , drop = FALSE]
  eta <- eta[keep]
  weights <- weights[keep]
  lp <- .binary_log_probs(eta, link)
  if (link == "logit") {
    d_log_p <- exp(lp$nonevent)
    d_log_q <- -exp(lp$event)
  } else if (link == "probit") {
    log_phi <- stats::dnorm(eta, log = TRUE)
    d_log_p <- exp(log_phi - lp$event)
    d_log_q <- -exp(log_phi - lp$nonevent)
  } else {
    d_log_p <- exp(eta - exp(eta) - lp$event)
    d_log_q <- NULL
  }
  # Normalized by a shifted log-sum-exp, as [.weighted_log_mean_exp()] does.
  log_weights <- log(weights)
  m_w <- max(log_weights)
  log_w <- log_weights - (m_w + log(sum(exp(log_weights - m_w))))
  log_p_mean <- .weighted_log_mean_exp(lp$event, weights)
  log_q_mean <- .weighted_log_mean_exp(lp$nonevent, weights)
  # The share `w_i p_i / sum(w p)`, formed after cancelling the largest log
  # probability so the shares sum to 1 by construction even when the log
  # probabilities are of order 1e17.
  log_shares <- function(x) {
    m_x <- max(x)
    z <- (x - m_x) + log_w
    m_z <- max(z)
    z - (m_z + log(sum(exp(z - m_z))))
  }
  log_share_p <- log_shares(lp$event)
  log_share_q <- log_shares(lp$nonevent)
  share_p <- exp(log_share_p)
  share_q <- exp(log_share_q)
  grad_log_p <- colSums(share_p * d_log_p * X)
  grad_log_q <- if (link == "cloglog") {
    # Formed as one exponent so a saturated point (share 0, derivative
    # -Inf) underflows to 0 rather than NaN.
    colSums(-exp(log_share_q + eta) * X)
  } else {
    colSums(share_q * d_log_q * X)
  }
  grad_mean <- exp(log_p_mean) * grad_log_p
  grad_link <- if (link == "logit") {
    grad_log_p - grad_log_q
  } else if (link == "probit") {
    z <- .binary_link_from_logs(log_p_mean, log_q_mean, link)
    log_phi_z <- stats::dnorm(z, log = TRUE)
    if (log_p_mean <= log(0.5)) {
      exp(log_p_mean - log_phi_z) * grad_log_p
    } else {
      -exp(log_q_mean - log_phi_z) * grad_log_q
    }
  } else if (log_q_mean == 0) {
    # Only where `log q` has rounded to zero is the link `log p` to double
    # precision.
    grad_log_p
  } else {
    grad_log_q / log_q_mean
  }
  list(log_mean = grad_log_p, log_nonevent_mean = grad_log_q,
       mean = grad_mean, link = grad_link)
}

#' Stable Euclidean norm of two standard errors
#' @noRd
.stc_hypot <- function(x, y) {
  if (anyNA(c(x, y))) return(NA_real_)
  if (any(is.infinite(c(x, y)))) return(Inf)
  scale <- max(abs(c(x, y)))
  if (scale == 0) return(0)
  scale * sqrt((x / scale)^2 + (y / scale)^2)
}

#' Normal-outcome STC estimator
#' @noRd
.stc_normal <- function(data, fit, ipd, agd, newdata, link_resolved,
                        conf_level, z, beta_hat, V, n_int) {
  if (nrow(agd) > 1L && is.null(agd[[".n"]])) {
    stop("`outcome_n` is required for multiple normal AgD rows.", call. = FALSE)
  }
  agd_weights <- agd[[".n"]] %||% 1
  weights <- if (data$has_integration) {
    .stacked_point_weights(data, agd_weights, n_int)
  } else {
    agd_weights
  }
  y_B <- sum(.normalize_weights(agd_weights) * agd[[".y"]])
  X_comp_design <- .stc_model_matrix(fit, newdata)
  w_norm <- .normalize_weights(weights)
  eta_comp <- as.vector(X_comp_design %*% beta_hat)

  if (link_resolved == "identity") {
    y_hat_A <- sum(w_norm * eta_comp)
    grad <- colSums(w_norm * X_comp_design)
    var_A <- .nonnegative_variance(as.numeric(t(grad) %*% V %*% grad),
                                   "normal STC standardized-mean variance")
    se_A <- sqrt(var_A)
  } else {
    log_y_hat_A <- .weighted_log_mean_exp(eta_comp, weights)
    y_hat_A <- exp(log_y_hat_A)
    log_contribution <- log(weights) + eta_comp
    contribution_max <- max(log_contribution)
    centered_weights <- exp(log_contribution - contribution_max)
    centered_weights <- centered_weights / sum(centered_weights)
    grad_log <- colSums(centered_weights * X_comp_design)
    var_log_A <- .nonnegative_variance(
      as.numeric(t(grad_log) %*% V %*% grad_log),
      "normal STC standardized log-mean variance"
    )
    se_A <- if (var_log_A == 0) 0 else
      exp(log_y_hat_A + 0.5 * log(var_log_A))
  }
  w_B <- .normalize_weights(agd_weights)
  var_B <- sum(w_B^2 * agd[[".se"]]^2)
  se_B <- sqrt(var_B)
  md <- if (link_resolved == "log" && y_B > 0) {
    .exp_difference_logs(log_y_hat_A, log(y_B))
  } else {
    y_hat_A - y_B
  }
  md_se <- .stc_hypot(se_A, se_B)
  if (link_resolved == "log") {
    if (!is.finite(y_B) || y_B <= 0) {
      stop("Normal-log STC requires a positive comparator aggregate mean.",
           call. = FALSE)
    }
    estimate <- log_y_hat_A - log(y_B)
    se <- .sqrt_variance(var_log_A + var_B / y_B^2,
                         "normal STC log-mean-ratio variance")
  } else {
    estimate <- md
    se <- md_se
  }
  list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "normal",
    link = link_resolved,
    population = "comparator",
    md = md,
    md_se = md_se,
    md_lower = md - z * md_se,
    md_upper = md + z * md_se,
    y_index_comparator = y_hat_A,
    y_hat_index = y_hat_A,
    y_hat_index_se = se_A,
    y_comparator = y_B,
    y_comparator_se = sqrt(var_B),
    glm_fit = fit,
    data = data
  )
}

#' Count-outcome STC estimator
#'
#' `inv_phi` is the `1 / phi` of the comparator rows: the outcome model's
#' estimate for negative binomial rows beside negative binomial patients,
#' zero for Poisson rows, and `NA` where it is not estimated, which leaves
#' the standard errors that need it `NA`. The observed comparator total of
#' row k then has variance
#' `M_k + M_k^2 / (n_k * phi * f_k)` around its mean `M_k`, where `f_k` is
#' `mean(rate)^2 / mean(rate^2)` over the row's covariate distribution: the
#' variance of a sum of `n_k` negative binomial counts of equal exposure.
#' The rates of the comparator's patients are taken to vary with the
#' covariates as the fitted coefficients say, as the row means `M_k` are.
#' The outcome model is any whose linear predictor without its offset is the
#' log rate: a count model, or for binary patients paired with counts the
#' complementary log-log model with the follow-up offset.
#' @noRd
.stc_count <- function(data, fit, ipd, agd, newdata, link_resolved,
                       conf_level, z, beta_hat, V, n_int, family, inv_phi) {
  # A variance that needs an unknown dispersion has no square root.
  root <- function(v, name) if (is.na(v)) NA_real_ else .sqrt_variance(v, name)
  # The comparator rows' target weights: their exposures, or their patients.
  w_rows <- .rate_target_weights(agd, rep(1L, nrow(agd)),
                                 rep("the comparator population", nrow(agd)))
  standardized <- .count_rows_standardized(agd, family)
  weights <- if (data$has_integration) {
    .stacked_point_weights(data, w_rows, n_int)
  } else {
    w_rows
  }
  events_B <- sum(agd[[".r"]])
  exposure_B <- sum(agd[[".E"]])
  rate_B <- events_B / exposure_B
  events_B_adjusted <- max(events_B, 0.5)
  rate_B_for_log <- events_B_adjusted / exposure_B
  X_comp_design <- .stc_model_matrix(fit, newdata)
  eta_comp <- as.vector(X_comp_design %*% beta_hat)
  log_rate_hat_A <- .weighted_log_mean_exp(eta_comp, weights)
  rate_hat_A <- exp(log_rate_hat_A)
  estimate <- log_rate_hat_A - log(rate_B_for_log)
  log_contribution <- log(weights) + eta_comp
  contribution_max <- max(log_contribution)
  contribution <- exp(log_contribution - contribution_max)
  contribution <- contribution / sum(contribution)
  grad_log_rate <- colSums(contribution * X_comp_design)
  var_lrr_A <- .nonnegative_variance(
    as.numeric(t(grad_log_rate) %*% V %*% grad_log_rate),
    "count STC standardized log-rate variance"
  )
  extra_B <- if (is.na(inv_phi)) NA_real_ else 0
  if (isTRUE(inv_phi > 0)) {
    # The patients' means, exposure times rate, one column per aggregate
    # row, scaled by the largest, which cancels. Exposure and rate are scaled
    # together: apart, the largest of each can sit in different rows and
    # leave every square below the smallest double. Under patient weights a
    # row's count enters the rate as its patient share over its exposure:
    # its mean is then that share times its mean rate.
    log_mean <- eta_comp + rep(log(w_rows), each = n_int)
    mean_rows <- matrix(exp(log_mean - max(log_mean)), nrow = n_int)
    extra_B <- inv_phi * sum(.point_col_means(data, mean_rows^2) /
                               agd[[".n"]]) /
      sum(.point_col_means(data, mean_rows))^2
  }
  var_lrr_B <- 1 / events_B_adjusted + extra_B
  score_B <- log(rate_B_for_log)
  if (standardized) {
    # Rows weighted by their patients: the directly standardized rate.
    std <- .std_count_rate(agd[[".r"]], agd[[".E"]], w_rows, extra_B)
    rate_B <- std$rate
    score_B <- std$score
    estimate <- log_rate_hat_A - std$score
    var_lrr_B <- std$var
  }
  se <- root(var_lrr_A + var_lrr_B, "count STC contrast variance")

  # Standard errors of the rates themselves. The gradient of the
  # standardized rate is the rate times the gradient of its log, so each is
  # the rate times the standard error of its log; the comparator's carries
  # its continuity correction. Formed this way, a rate whose square is not
  # a double still has a standard error that is.
  rate_A_se <- rate_hat_A * sqrt(var_lrr_A)
  rate_B_se <- exp(score_B) * sqrt(var_lrr_B)
  # Rate difference per unit exposure; the arms are independent, so the
  # variances add.
  rd <- rate_hat_A - rate_B
  se_rd <- .stc_hypot(rate_A_se, rate_B_se)
  if (!is.finite(rate_hat_A) || !is.finite(rate_A_se)) {
    # The log rate is an ordinary number; the rate, or its standard error,
    # is beyond the largest double.
    warning(sprintf(paste0(
      "The standardized rate of the index treatment in the comparator ",
      "population (log rate %.4g, standard error of the log %.4g) cannot be ",
      "held as a number on the rate scale: the rate and its standard error ",
      "are reported as infinite, and the rate difference and its standard ",
      "error and interval as NA. The log rate ratio and its standard error ",
      "are unaffected."
    ), log_rate_hat_A, sqrt(var_lrr_A)), call. = FALSE)
    rd <- se_rd <- NA_real_
  }

  list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = family,
    link = link_resolved,
    population = "comparator",
    rd = rd,
    rd_se = se_rd,
    rd_lower = rd - z * se_rd,
    rd_upper = rd + z * se_rd,
    rate_hat_index = rate_hat_A,
    rate_hat_index_se = rate_A_se,
    rate_comparator = rate_B,
    rate_comparator_se = rate_B_se,
    events_comparator = events_B,
    exposure_comparator = exposure_B,
    events_comparator_adjusted = events_B_adjusted,
    comparator_rate = .comparator_rate_kind(agd, family),
    glm_fit = fit,
    data = data
  )
}

#' Count STC against binary comparator rows followed for given times
#'
#' The comparator reports, per row, `r_k` of `n_k` patients with an event by
#' `t_k`, which identifies no mean rate. Both sides are therefore read the
#' same way, as the log rate of `.timed_binary_arm()` fitted to the
#' comparator's schedule: the index arm through its standardized risks
#' (see `.stc_timed_projection()`), the comparator through its observed
#' proportions, with the variance of fixed strata. At one common `t` the
#' contrast is the log ratio of the marginal cumulative hazards through `t`.
#' The standard error is that of the delta method, conditional on the grid.
#' @noRd
.stc_count_timed <- function(data, fit, agd, newdata, conf_level, z,
                             beta_hat, V, n_int) {
  n <- agd[[".n"]]
  t <- agd[[".follow_up"]]
  index <- .stc_timed_projection(fit, newdata, beta_hat, n, t, n_int,
                                 .point_weights(data$integration_counts),
                                 rows = .agd_row_text(agd, seq_along(n)))
  comparator <- .timed_binary_arm(n, agd[[".r"]], t, strata = TRUE)
  var_index <- .nonnegative_variance(
    as.numeric(t(index$grad) %*% V %*% index$grad),
    "count STC standardized log-rate variance"
  )
  estimate <- index$score - comparator$score
  se <- sqrt(var_index + comparator$var)
  rate_index <- exp(index$score)
  rate_index_se <- rate_index * sqrt(var_index)
  rate_comparator_se <- exp(comparator$score) * sqrt(comparator$var)
  rd <- rate_index - comparator$rate
  rd_se <- sqrt(rate_index_se^2 + rate_comparator_se^2)
  # Comparator rows with every event: an infinite crude rate, no difference.
  if (is.infinite(comparator$rate)) rd <- rd_se <- NA_real_
  list(
    estimate = estimate,
    se = se,
    ci_lower = estimate - z * se,
    ci_upper = estimate + z * se,
    conf_level = conf_level,
    family = "poisson",
    link = "log",
    population = "comparator",
    rd = rd,
    rd_se = rd_se,
    rd_lower = rd - z * rd_se,
    rd_upper = rd + z * rd_se,
    rate_hat_index = rate_index,
    rate_hat_index_se = rate_index_se,
    rate_comparator = comparator$rate,
    rate_comparator_se = rate_comparator_se,
    events_comparator = sum(agd[[".r"]]),
    n_comparator = sum(n),
    follow_up = t,
    comparator_rate = "schedule",
    glm_fit = fit,
    data = data
  )
}

#' A rate model's log rate on binary rows' follow-up schedule
#'
#' The model's survival through `t_k`, `exp(-t_k rate)`, averaged over row
#' k's grid, is the row's survival `s_k`, and the log rate is that of
#' `.grouped_cloglog()` for `(n_k, t_k, s_k)`, with the event proportions
#' formed alongside; a row whose survival
#' underflows to zero is refused. Its gradient in the coefficients is
#' `sum(b_k dq_k)`, with `dq_k` the row mean of `t_k rate exp(-t_k rate) x`.
#' At one common `t` it is `log(-log(S)) - log(t)` for the survival `S`
#' standardized with patient weights (`n_k` per row), formed from the log
#' cumulative hazards `X beta + log(t)`, with the gradient
#' `sum(w z exp(-z) x) / (S H)`, `H = -log(S)`.
#' @param newdata The grid, `n_int` points per row, stacked by row, with
#'   the offsets of the fitted formula at one.
#' @param pw The weights of each row's points (`.point_weights()`), one row
#'   per row of `n`, or `NULL` for equal weights. A row given as strata
#'   weighs its points by their counts.
#' @param rows The rows named for messages (`.agd_row_text()`), when
#'   subgroup tables moved them; `NULL` names rows by their index.
#' @return A list of `score` and `grad`.
#' @noRd
.stc_timed_projection <- function(fit, newdata, beta, n, t, n_int,
                                  pw = NULL, rows = NULL) {
  X <- .stc_model_matrix(fit, newdata)
  eta <- as.vector(X %*% beta)
  # Each point's weight within its row, stacked as the grid is.
  p <- if (!is.null(pw)) as.vector(t(pw))
  if (all(t == t[[1L]])) {
    # Each point's log cumulative hazard h = eta + log(t), and the pooled
    # survival S = sum(w exp(-exp(h))) formed around the smallest h, so that
    # neither the hazard nor the survival is rounded away:
    # -log(S) = exp(h_min) - L, with L = log(sum(w exp(-e))) and
    # e = exp(h) - exp(h_min). L is formed from the deficits expm1(-e), as
    # exp(-e) rounds to one when the hazards are small.
    h <- eta + log(t[[1L]])
    w <- rep(n, each = n_int)
    if (!is.null(p)) w <- w * p
    w <- w / sum(w)
    h_min <- min(h)
    # exp(h) - exp(h_min) from the larger of the two, whose factor
    # 1 - exp(h_min - h) cannot overflow however far apart they are.
    e <- exp(h + log(-expm1(h_min - h)))
    big_l <- log1p(sum(w * expm1(-e)))
    log_hazard <- .logspace_add(h_min, log(-big_l))
    # The gradient sum(w z exp(-z) x) / (S H), each weight on the log scale.
    omega <- exp(log(w) + h - log_hazard - e - big_l)
    return(list(score = log_hazard - log(t[[1L]]),
                grad = colSums(omega * X)))
  }
  row <- rep(seq_along(n), each = n_int)
  h <- eta + log(rep(t, each = n_int))
  # Each row's mean over its points.
  row_mean <- function(v) {
    if (is.null(p)) rowsum(v, row) / n_int else rowsum(p * v, row)
  }
  # Each row's survival through its t and its event probability, each
  # formed directly so that neither is rounded through the other, and the
  # derivative of the event probability, z exp(-z) = exp(h - exp(h)).
  s <- as.vector(row_mean(exp(-exp(h))))
  q <- as.vector(row_mean(-expm1(-exp(h))))
  if (any(s == 0)) {
    stop(sprintf(paste0(
      "The comparison through the comparator's follow-up cannot be formed: ",
      "the fitted rates leave no survivor through t in double precision in ",
      "the comparator row(s) %s (t = %s)."
    ), paste((rows %||% seq_along(s))[s == 0], collapse = ", "),
    paste(format(t[s == 0]), collapse = ", ")), call. = FALSE)
  }
  dq <- row_mean(exp(h - exp(h)) * X)
  fit_t <- .grouped_cloglog(n, t, s, q)
  list(score = fit_t$log_rate, grad = colSums(fit_t$b * dq))
}

#' Prediction at unit rates: the offset of the fitted formula at log(1)
#'
#' Only the column the patients' model offsets by is set: the exposure of
#' a count model, or the follow-up of binary patients paired with counts. A
#' covariate of the other name is left as it is.
#' @noRd
.stc_unit_offset <- function(newdata, data) {
  if ((data$family %||% "binomial") == "binomial") {
    newdata[[".follow_up"]] <- 1
  } else {
    newdata[[".exposure"]] <- 1
  }
  newdata
}

#' Build comparator-population covariates for STC prediction
#' @noRd
.stc_comparator_data <- function(data, cov_names, family) {
  agd <- data$agd$data
  n_int <- NULL

  if (data$has_integration && length(.joint_rows(agd))) {
    # A joint cohort: its cells, at its reported shares, as mlumr() reads it;
    # the points carry their weights.
    jp <- .joint_population(data, seq_len(nrow(agd)), agd[[".n"]])
    newdata <- jp$newdata
    attr(newdata, "point_weights") <- jp$w
    return(list(newdata = newdata, n_int = dim(data$integration_points)[2L]))
  }
  if (data$has_integration) {
    X_int <- data$integration_points
    n_agd_rows <- dim(X_int)[1]
    n_int <- dim(X_int)[2]

    X_comp <- matrix(NA_real_,
                     nrow = n_agd_rows * n_int,
                     ncol = length(cov_names))
    colnames(X_comp) <- cov_names
    for (k in seq_len(n_agd_rows)) {
      rows <- ((k - 1) * n_int + 1):(k * n_int)
      X_comp[rows, ] <- X_int[k, , ]
    }
    newdata <- as.data.frame(X_comp)
  } else {
    # Reached only where the mean profile IS the standardized quantity: stc()
    # rejects a nonlinear link without integration points up front, because
    # g^-1(mu + Xbar'beta) is not E_X[g^-1(mu + X'beta)] there.
    newdata <- .stc_agd_mean_newdata(agd, cov_names)
  }

  if (.is_count_family(family)) newdata <- .stc_unit_offset(newdata, data)

  list(newdata = newdata, n_int = n_int)
}

#' Package-specific parametric survival G-computation (RMST difference)
#'
#' Fits a parametric survival model to the index IPD (adjusting for
#' covariates), G-computes the marginal restricted mean survival time (RMST) in
#' the comparator population, and contrasts it with the comparator RMST from the
#' reconstructed pseudo-IPD. Standard errors come from a nonparametric
#' bootstrap. This survival extension is a package benchmark, not the
#' established binary/continuous/count STC procedure. Requires the `flexsurv`
#' package.
#' @noRd
.stc_survival <- function(data, conf_level, z, distribution, n_boot = 200L,
                          seed = NULL, rmst_horizon = NULL, n_knots = 7L,
                          knots = NULL, shared = FALSE,
                          mspline_degree = NULL, aux_reg = NULL) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  cov_names <- data$covariates
  dist <- .stc_survival_distribution(distribution, mspline_degree,
                                     regressed = !is.null(aux_reg))
  flexible <- dist$flexible
  approximated <- FALSE
  dist_fit <- distribution
  dist_fs <- dist$dist_fs
  # RMST at another horizon is another estimand, so the horizon is settable.
  # Its default is the follow-up both arms observed, as in mlumr(), for
  # every baseline. It is resolved once here, so every bootstrap resample
  # integrates to the same time.
  followup <- c(index = max(ipd[[".time"]]),
                comparator = max(pseudo[[".time"]]))
  if (!is.null(rmst_horizon) &&
        (!is.numeric(rmst_horizon) || length(rmst_horizon) != 1L ||
           !is.finite(rmst_horizon) || rmst_horizon <= 0)) {
    stop("`rmst_horizon` must be a single positive finite time.",
         call. = FALSE)
  }
  horizon <- rmst_horizon %||% min(followup)
  .warn_rmst_extrapolation(horizon, followup, shared = shared)
  comp_cov <- .stc_comparator_data(data, cov_names, "survival")$newdata

  .validate_stc_survival_events(ipd, pseudo)
  models <- .stc_survival_models(ipd, pseudo, distribution, dist_fs, n_knots,
                                 knots, cov_names, shared = shared,
                                 data = data, comp_cov = comp_cov,
                                 aux_reg = aux_reg)
  if (!is.null(aux_reg)) {
    models$aux_cols <- aux_reg$index
    models$aux_scale <- .stc_aux_scale(ipd, cov_names[aux_reg$index])
  }

  point <- .stc_survival_point(ipd, pseudo, cov_names, comp_cov, dist_fs,
                               horizon, models)

  # A negative fitted shape or Q is outside the parameter space of the
  # Bayesian model of the same name, so the two are different families there.
  out_of_family <- NULL
  if (!is.null(point$family_par_name) && any(point$family_par < 0)) {
    out_of_family <- point$family_par_name
    approximated <- TRUE
    dist_fit <- sprintf("flexsurv %s, unrestricted %s", distribution,
                        point$family_par_name)
    warning(sprintf(
      paste0("The STC '%s' fit has %s = %s, outside the parameter space of ",
             "mlumr()'s '%s' model (%s > 0), so the two fits are different ",
             "families here. Compare the RMST estimands, or choose a ",
             "distribution whose parameter spaces agree."),
      distribution, point$family_par_name,
      paste(sprintf("%.4g", point$family_par), collapse = " / "),
      distribution, point$family_par_name
    ), call. = FALSE)
  }

  if (n_boot > 0L) {
    # Seed the bootstrap reproducibly without perturbing the user's global RNG
    # stream: snapshot .Random.seed and restore it when this function returns.
    if (!is.null(seed)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        saved_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
        on.exit(assign(".Random.seed", saved_seed, envir = globalenv()), # nolint: object_name_linter.
                add = TRUE)
      } else {
        on.exit(suppressWarnings(rm(".Random.seed", envir = globalenv())),
                add = TRUE)
      }
      set.seed(seed)
    }
    # Each replicate carries its family parameter too, since a resample can
    # leave mlumr()'s parameter space while the point estimate stays inside.
    boot <- vapply(seq_len(n_boot), function(b) {
      ib <- ipd[sample(nrow(ipd), replace = TRUE), , drop = FALSE]
      pb <- pseudo[sample(nrow(pseudo), replace = TRUE), , drop = FALSE]
      # A resample with no events in an arm is a failed fit, whatever
      # the optimizer returns.
      if (!any(ib[[".status"]] >= 1L) || !any(pb[[".status"]] >= 1L)) {
        return(rep(NA_real_, 4L))
      }
      tryCatch({
        .surv_require_time_survived(list(index = ib, comparator = pb))
        models_b <- models
        # A shared-shape resample starts from the full data's fit.
        if (flexible) {
          models_b <- .stc_smooth_baselines(models, ib, pb, cov_names,
                                            comp_cov, warm = point$fit)
          if (!is.null(aux_reg)) {
            models_b$aux_cols <- models$aux_cols
            models_b$aux_scale <- models$aux_scale
          }
        }
        pt <- .stc_survival_point(ib, pb, cov_names, comp_cov, dist_fs,
                                  horizon, models_b, warm = point$fit)
        # One value for a shared shape, one per arm otherwise.
        par_b <- c(NA_real_, NA_real_)
        par_b[seq_along(pt$family_par)] <- unname(pt$family_par)
        c(pt$rmst_diff, pt$log_chr, par_b)
      }, error = function(e) rep(NA_real_, 4L))
    }, numeric(4))
    se <- stats::sd(boot[1, ], na.rm = TRUE)
    log_chr_se <- stats::sd(boot[2, ], na.rm = TRUE)
    # Counted separately: the cumulative-hazard ratio can be undefined where
    # the RMST difference is finite.
    n_boot_ok <- sum(!is.na(boot[1, ]))
    n_boot_ok_chr <- sum(!is.na(boot[2, ]))
    if (n_boot_ok < n_boot || n_boot_ok_chr < n_boot) {
      warning(sprintf(
        paste0("Bootstrap successes: RMST difference %d/%d; log cumulative-",
               "hazard ratio %d/%d. Each standard error uses its own ",
               "successful resamples; consider another `distribution` or a ",
               "larger `n_boot`."),
        n_boot_ok, n_boot, n_boot_ok_chr, n_boot
      ), call. = FALSE)
    }
    # NA_integer_ when the distribution has no such parameter.
    n_boot_out_of_family <- if (is.null(point$family_par_name)) {
      NA_integer_
    } else {
      as.integer(sum(apply(boot[3:4, , drop = FALSE], 2L,
                           function(v) any(!is.na(v) & v < 0))))
    }
    if (!is.na(n_boot_out_of_family) && n_boot_out_of_family > 0L) {
      warning(sprintf(
        paste0("%d of %d bootstrap resample(s) fitted %s < 0, outside the ",
               "parameter space of mlumr()'s '%s' model, and are included ",
               "in the standard error."),
        n_boot_out_of_family, n_boot, point$family_par_name, distribution
      ), call. = FALSE)
    }
    # Fewer than two successes leaves sd() undefined.
    if (n_boot_ok < 2L) se <- NA_real_
    if (n_boot_ok_chr < 2L) log_chr_se <- NA_real_
  } else {
    se <- NA_real_
    log_chr_se <- NA_real_
    n_boot_ok <- 0L
    n_boot_ok_chr <- 0L
    n_boot_out_of_family <- NA_integer_
  }

  list(
    estimate = point$rmst_diff,
    rmst_diff = point$rmst_diff,
    se = se,
    ci_lower = if (is.na(se)) NA_real_ else point$rmst_diff - z * se,
    ci_upper = if (is.na(se)) NA_real_ else point$rmst_diff + z * se,
    conf_level = conf_level,
    family = "survival",
    population = "comparator",
    method = if (flexible) {
      "package-specific flexible-baseline survival G-computation"
    } else {
      "package-specific parametric survival G-computation"
    },
    distribution = distribution,
    distribution_fit = dist_fit,
    approximated = approximated,
    aux_by = if (shared) "none" else ".study",
    # The shape regression's covariates, and its coefficients of the point
    # estimate (parametric: per unit of each covariate, one column per
    # ancillary parameter of flexsurv's parameterization).
    aux_regression = aux_reg$covariates,
    aux_reg_coef = point$aux_coef,
    # A flexible baseline's random walk SD of the shape coefficients, per
    # IPD SD of each covariate, as chosen for the data.
    aux_reg_sd = point$aux_sd,
    # The knots of a flexible baseline, as realized for each arm, and the
    # smoothing standard deviation chosen for it; a shared baseline's knots
    # in the form `knots` takes them.
    knots = if (flexible && shared) {
      models$shared$spec[c("internal", "boundary")]
    } else if (flexible) {
      lapply(Filter(is.list, models), function(m) m$spec[c("internal", "boundary")])
    },
    smoothing_sd = if (flexible) {
      vapply(Filter(is.list, models), function(m) m$smoothing_sd %||% NA_real_,
             numeric(1))
    },
    # Non-NULL when the fitted shape/Q left the Bayesian model's parameter
    # space; names the parameter that did so.
    out_of_family = out_of_family,
    family_par = point$family_par,
    # The parameter whose sign decides family membership, NULL when none.
    family_par_name = point$family_par_name,
    horizon = horizon,
    rmst_index_comparator = point$rmst_index,
    rmst_index = point$rmst_index,
    rmst_comparator = point$rmst_comparator,
    # Cumulative-hazard ratio at the horizon, not a hazard ratio in general.
    log_chr = point$log_chr,
    chr = exp(point$log_chr),
    log_chr_se = log_chr_se,
    log_chr_lower = if (is.na(log_chr_se)) NA_real_ else point$log_chr - z * log_chr_se,
    log_chr_upper = if (is.na(log_chr_se)) NA_real_ else point$log_chr + z * log_chr_se,
    n_index = nrow(ipd),
    n_comparator = nrow(pseudo),
    n_boot = n_boot_ok,
    n_boot_requested = as.integer(n_boot),
    n_boot_ok = n_boot_ok,
    n_boot_ok_log_chr = n_boot_ok_chr,
    n_boot_out_of_family = n_boot_out_of_family,
    data = data
  )
}

#' Check the distribution of a survival STC
#'
#' One of the distributions of [mlumr()], with `mspline_degree` confirming
#' the degree it names, and flexsurv installed for a parametric one.
#' @return A list of `flexible` and `dist_fs`, the flexsurv name of a
#'   parametric distribution.
#' @noRd
.stc_survival_distribution <- function(distribution, mspline_degree,
                                       regressed = FALSE) {
  valid_distributions <- c("exponential", "weibull", "gompertz",
                           "exponential-aft", "weibull-aft", "lognormal",
                           "loglogistic", "gamma", "gengamma",
                           "mspline", "pexp")
  if (!is.character(distribution) || length(distribution) != 1L ||
        is.na(distribution) || !distribution %in% valid_distributions) {
    stop("`distribution` must be one of: ",
         paste(valid_distributions, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.null(mspline_degree)) {
    .resolve_mspline_degree(
      mspline_degree, .survival_distribution_info(distribution)$mspline_degree,
      distribution
    )
  }
  flexible <- distribution %in% c("mspline", "pexp")
  if (!flexible && !requireNamespace("flexsurv", quietly = TRUE)) {
    stop("Package 'flexsurv' is required for a parametric survival STC. ",
         "Install it, or use distribution = \"mspline\" or \"pexp\", ",
         "mlumr() or naive().", call. = FALSE)
  }
  list(flexible = flexible,
       dist_fs = if (flexible) NULL else
         .stc_flexsurv_dist(distribution, regressed))
}

#' Require events in both arms before a parametric survival STC
#'
#' With no events in an arm the likelihood for its event-time distribution has
#' no finite interior maximum. `flexsurvreg()` returns optimizer-boundary
#' parameters with a warning rather than failing, after which an RMST
#' difference and its interval look ordinary.
#' @noRd
.validate_stc_survival_events <- function(ipd, pseudo) {
  # A left- or interval-censored time is an event known to an interval.
  n_idx <- sum(ipd[[".status"]] >= 1L)
  n_cmp <- sum(pseudo[[".status"]] >= 1L)
  if (n_idx == 0L || n_cmp == 0L) {
    stop("Survival STC needs at least one event in each arm: observed ",
         n_idx, " in the index arm and ", n_cmp, " in the comparator arm.",
         call. = FALSE)
  }
  .surv_require_time_survived(list(index = ipd, comparator = pseudo))
  invisible(TRUE)
}

#' Baseline models for the two arms of a survival STC
#'
#' `NULL` where `flexsurv::flexsurvreg()` fits the data as it stands: a
#' parametric distribution, right-censored data and no delayed entry.
#' Otherwise the baseline each arm's likelihood is maximized over in
#' [.surv_ml_fit()]: the parametric distribution, or for `"mspline"` and
#' `"pexp"` a spline basis with knots over that arm's own times, smoothed as
#' [.surv_smoothing_sd()] chooses for that arm. The knots stay those of the
#' data when the arms are resampled; the smoothing is chosen again.
#'
#' With `shared = TRUE`, one model `shared` for both arms, fitted by the
#' shared-shape fitters: the parametric distribution, or a spline basis
#' over both arms' times with [mlumr()]'s checks, smoothed as
#' [.surv_joint_smoothing_sd()] chooses.
#' @param data,comp_cov For `shared`: the combined data, for the knots, and
#'   the comparator's integration points.
#' @noRd
.stc_survival_models <- function(ipd, pseudo, distribution, dist_fs, n_knots,
                                 knots = NULL, cov_names = character(0),
                                 shared = FALSE, data = NULL,
                                 comp_cov = NULL, aux_reg = NULL) {
  flexible <- distribution %in% c("mspline", "pexp")
  if (!is.null(knots) && !flexible) {
    stop("`knots` applies only to `distribution = \"mspline\"` or ",
         "\"pexp\".", call. = FALSE)
  }
  if (shared) {
    if (!flexible) return(list(shared = .surv_model_parametric(dist_fs)))
    # The basis, knots and checks mlumr() uses for its shared baseline.
    degree <- if (distribution == "mspline") 3L else 0L
    spec <- .shared_basis(data, ipd, pseudo, knots, n_knots, degree)
    return(.stc_smooth_baselines(list(shared = .surv_model_spline(spec)),
                                 ipd, pseudo, cov_names, comp_cov))
  }
  if (flexible && !is.null(aux_reg)) {
    # Shape regression: one set of knots for both arms, each with
    # coefficients of its own, as in mlumr().
    degree <- if (distribution == "mspline") 3L else 0L
    spec <- .shared_basis(data, ipd, pseudo, knots, n_knots, degree,
                          parts = list())
    .warn_group_baselines(
      list(spec, spec), list(list(index = ipd), list(comparator = pseudo)),
      c("the index arm", "the comparator arm"), "the smoothing decides"
    )
    return(.stc_smooth_baselines(
      list(index = .surv_model_spline(spec),
           comparator = .surv_model_spline(spec)),
      ipd, pseudo, cov_names
    ))
  }
  if (flexible) {
    degree <- if (distribution == "mspline") 3L else 0L
    # The bases, and the checks, mlumr() uses for study-specific baselines.
    specs <- if (is.null(knots)) {
      .matched_per_study_bases(ipd, pseudo, n_knots, degree)
    } else {
      .user_per_study_bases(knots, ipd, pseudo, degree)
    }
    return(.stc_smooth_baselines(
      list(index = .surv_model_spline(specs$index),
           comparator = .surv_model_spline(specs$comparator)),
      ipd, pseudo, cov_names
    ))
  }
  status <- c(ipd[[".status"]], pseudo[[".status"]])
  delay <- c(ipd[[".delay_time"]], pseudo[[".delay_time"]])
  # flexsurvreg() has no shape regression in mlumr()'s parameterization.
  if (is.null(aux_reg) && all(status %in% c(0L, 1L)) &&
        !any(delay > 0, na.rm = TRUE)) {
    return(NULL)
  }
  list(index = .surv_model_parametric(dist_fs),
       comparator = .surv_model_parametric(dist_fs))
}

#' Choose the smoothing of each arm's flexible baseline for its data
#'
#' The bases stay as they are; [.surv_smoothing_sd()] chooses the smoothing
#' standard deviation of each for the data given. The bootstrap calls this
#' on every resample, so its standard errors carry that choice.
#' @param models The two spline models of [.stc_survival_models()], or its
#'   one shared model.
#' @param comp_cov,warm For a shared model: the comparator's integration
#'   points, and a fit to nearby data to start from.
#' @noRd
.stc_smooth_baselines <- function(models, ipd, pseudo, cov_names,
                                  comp_cov = NULL, warm = NULL) {
  if (!is.null(models$shared)) {
    spec <- models$shared$spec
    smoothing_sd <- .surv_joint_smoothing_sd(
      ipd, .stc_survival_design(ipd, cov_names), pseudo,
      .stc_survival_design(comp_cov, cov_names), spec, warm = warm
    )
    return(list(shared = .surv_model_spline(spec, smoothing_sd)))
  }
  smoothed <- function(model, obs, X) {
    .surv_model_spline(model$spec, .surv_smoothing_sd(obs, X, model$spec))
  }
  list(
    index = smoothed(models$index, ipd, .stc_survival_design(ipd, cov_names)),
    comparator = smoothed(models$comparator, pseudo,
                          .stc_survival_design(pseudo, character(0)))
  )
}

#' The covariate matrix of one arm's survival model
#'
#' The covariates are numeric columns, so the frame is the design.
#' @noRd
.stc_survival_design <- function(frame, cov_names) {
  X <- as.matrix(frame[, cov_names, drop = FALSE])
  storage.mode(X) <- "double"
  X
}

#' Require a flexsurv fit that converged to a maximum
#'
#' `flexsurvreg()` warns rather than fails at an optimizer boundary, so this
#' raises an error and the bootstrap counts such a replicate as failed.
#' @noRd
.validate_flexsurv_fit <- function(fit, arm) {
  conv <- fit$opt$convergence
  if (!is.null(conv) && !identical(as.integer(conv), 0L)) {
    stop("The survival STC fit for the ", arm, " arm did not converge ",
         "(optimizer code ", as.integer(conv), ").", call. = FALSE)
  }
  est <- tryCatch(fit$res[, "est"], error = function(e) NULL)
  if (is.null(est) || anyNA(est) || any(!is.finite(est))) {
    stop("The survival STC fit for the ", arm, " arm returned non-finite ",
         "parameter estimates.", call. = FALSE)
  }
  if (!is.null(fit$cov) && (anyNA(fit$cov) || any(!is.finite(fit$cov)))) {
    stop("The survival STC fit for the ", arm, " arm returned a non-finite ",
         "covariance matrix, so its uncertainty cannot be quantified.",
         call. = FALSE)
  }
  # A finite covariance that is not positive definite is a saddle or
  # boundary point, not a maximum.
  if (!is.null(fit$cov) && length(fit$cov) > 0L) {
    v <- diag(as.matrix(fit$cov))
    ev <- tryCatch(
      eigen(as.matrix(fit$cov), symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NA_real_
    )
    if (any(v <= 0) || anyNA(ev) || min(ev) <= 0) {
      stop("The survival STC fit for the ", arm, " arm returned a covariance ",
           "matrix that is not positive definite, so the optimizer did not ",
           "stop at a maximum.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' One STC survival point estimate (RMST_index, RMST_comparator, difference)
#'
#' @param models `NULL` to fit both arms with `flexsurv::flexsurvreg()`, or
#'   the two baseline models of [.stc_survival_models()], or its one shared
#'   model.
#' @param warm For a shared model, a fit to nearby data to start from.
#' @return The estimates, and for a shared model its `fit`.
#' @noRd
.stc_survival_point <- function(ipd, pseudo, cov_names, comp_cov, dist_fs,
                                horizon, models = NULL, warm = NULL) {
  # Built from symbols, as `.stc_formula()` does, so any column name parses.
  rhs <- Reduce(function(left, right) call("+", left, right),
                lapply(cov_names, as.name))
  # flexsurv admits the negative Gompertz shape and negative Q, which the
  # Bayesian models of the same name do not; report the parameter so stc()
  # can say so.
  par_name <- if (is.null(dist_fs)) {
    NULL
  } else {
    switch(dist_fs, gompertz = "shape", gengamma = "Q", NULL)
  }
  family_par <- NULL
  natural <- function(fit) unname(fit$model$natural_base(fit$base)[par_name])
  fit <- NULL
  aux_cols <- models$aux_cols
  aux_coef <- NULL

  if (!is.null(models$shared)) {
    # One fit of both arms; the comparator is the index arm shifted, so each
    # arm's curve is the fit's at its own value of the first column.
    X_int <- .stc_survival_design(comp_cov, cov_names)
    fitter <- if (is.null(models$shared$map)) {
      .surv_joint_fit_parametric
    } else {
      .surv_joint_fit_spline
    }
    fit <- if (!is.null(aux_cols)) {
      .stc_anc_fit(ipd, .stc_survival_design(ipd, cov_names), models$shared,
                   aux_cols, models$aux_scale, obs_b = pseudo, X_int = X_int,
                   warm = warm)
    } else {
      fitter(ipd, .stc_survival_design(ipd, cov_names), pseudo, X_int,
             models$shared, warm = warm)
    }
    aux_coef <- fit$anc$coef
    .validate_surv_ml_fit(fit, "both")
    .surv_ml_covariance(fit, "both")
    std_a <- .surv_ml_standardize(fit, cbind(0, X_int), horizon)
    std_b <- .surv_ml_standardize(fit, cbind(1, X_int), horizon)
    rmst_index <- std_a$rmst
    rmst_b <- std_b$rmst
    cumhaz_a <- std_a$cumhaz
    cumhaz_b <- std_b$cumhaz
    if (!is.null(par_name)) family_par <- c(shared = natural(fit))
  } else if (is.null(models)) {
    ipd$.stc_event <- as.integer(ipd[[".status"]] == 1L)
    pseudo$.stc_event <- as.integer(pseudo[[".status"]] == 1L)
    form_a <- stats::as.formula(
      call("~", quote(survival::Surv(.time, .stc_event)), rhs),
      env = parent.frame()
    )
    fit_a <- flexsurv::flexsurvreg(form_a, data = ipd, dist = dist_fs)
    .validate_flexsurv_fit(fit_a, "index")
    fit_b <- flexsurv::flexsurvreg(survival::Surv(.time, .stc_event) ~ 1,
                                   data = pseudo, dist = dist_fs)
    .validate_flexsurv_fit(fit_b, "comparator")
    # flexsurv's own restricted mean falls toward zero at long horizons, so
    # the integral is taken as for the likelihood fits, over the flexsurv
    # estimates. Survival AgD carries one arm, so the grid points are equally
    # weighted.
    rmst_of <- function(fit, frame, X_new) {
      est <- unname(fit$res.t[, "est"])
      n_base <- length(flexsurv::flexsurv.dists[[dist_fs]]$pars)
      as_ml <- list(base = est[seq_len(n_base)], beta = est[-seq_len(n_base)],
                    model = .surv_model_parametric(dist_fs),
                    time_scale = max(frame[[".time"]]))
      .surv_ml_standardize(as_ml, X_new, horizon)$rmst
    }
    rmst_index <- rmst_of(fit_a, ipd,
                          .stc_survival_design(comp_cov, cov_names))
    rmst_b <- rmst_of(fit_b, pseudo, matrix(numeric(0), nrow = 1L, ncol = 0L))

    cumhaz_a_rows <- summary(fit_a, newdata = comp_cov, type = "cumhaz",
                             t = horizon, ci = FALSE, tidy = TRUE)$est
    cumhaz_a <- -.weighted_log_mean_exp(-cumhaz_a_rows)
    cumhaz_b <- summary(fit_b, type = "cumhaz", t = horizon, ci = FALSE,
                        tidy = TRUE)$est[1]
    if (!is.null(par_name)) {
      family_par <- c(index = unname(fit_a$res[par_name, "est"]),
                      comparator = unname(fit_b$res[par_name, "est"]))
    }
  } else {
    design <- function(frame) .stc_survival_design(frame, cov_names)
    none <- function(n) matrix(numeric(0), nrow = n, ncol = 0L)
    fit_a <- if (!is.null(aux_cols)) {
      .stc_anc_fit(ipd, design(ipd), models$index, aux_cols, models$aux_scale)
    } else {
      .surv_ml_fit(ipd, design(ipd), models$index)
    }
    aux_coef <- fit_a$anc$coef
    fit_b <- .surv_ml_fit(pseudo, none(nrow(pseudo)), models$comparator)
    .validate_surv_ml_fit(fit_a, "index")
    .validate_surv_ml_fit(fit_b, "comparator")
    # As for a flexsurvreg() fit: the estimate must be a maximum, with every
    # parameter the data bear on identified.
    .surv_ml_covariance(fit_a, "index")
    .surv_ml_covariance(fit_b, "comparator")
    std_a <- .surv_ml_standardize(fit_a, design(comp_cov), horizon)
    std_b <- .surv_ml_standardize(fit_b, none(1L), horizon)
    rmst_index <- std_a$rmst
    rmst_b <- std_b$rmst
    cumhaz_a <- std_a$cumhaz
    cumhaz_b <- std_b$cumhaz
    if (!is.null(par_name)) {
      family_par <- c(index = natural(fit_a), comparator = natural(fit_b))
    }
  }

  # Cumulative-hazard ratio at the horizon, H(t) = -log S(t), for the
  # standardized index survival against the comparator. Not a hazard ratio
  # in general; NA where either survival sits at a boundary.
  log_chr <- if (is.finite(cumhaz_a) && is.finite(cumhaz_b) &&
                   cumhaz_a > 0 && cumhaz_b > 0) {
    log(cumhaz_a) - log(cumhaz_b)
  } else {
    NA_real_
  }

  list(rmst_index = rmst_index, rmst_comparator = rmst_b,
       rmst_diff = rmst_index - rmst_b, log_chr = log_chr,
       family_par = family_par, family_par_name = par_name, fit = fit,
       aux_coef = aux_coef,
       aux_sd = if (!is.null(aux_cols) && !is.null(models[[1L]]$spec)) {
         (fit %||% fit_a)$anc$aux_sd
       })
}

#' A survival fit with shape regression, as `stc()` makes it
#'
#' [.surv_ml_fit_anc()] with the shape covariates on the scale of their IPD
#' SDs (`scale`), as [mlumr()] puts its prior on them; a flexible baseline's
#' random walk SD is chosen first for the data given
#' ([.surv_anc_smoothing_sd()]), so the bootstrap carries that choice.
#' @noRd
.stc_anc_fit <- function(obs, X, model, cols, scale, obs_b = NULL,
                         X_int = NULL, warm = NULL) {
  aux_sd <- 1
  if (!is.null(model$spec)) {
    aux_sd <- .surv_anc_smoothing_sd(obs, X, model, cols, obs_b = obs_b,
                                     X_int = X_int, aux_scale = scale,
                                     warm = warm)
  }
  .surv_ml_fit_anc(obs, X, model, cols, obs_b = obs_b, X_int = X_int,
                   warm = warm, aux_sd = aux_sd, aux_scale = scale)
}

#' The IPD SDs of the shape covariates, the unit of [mlumr()]'s prior
#' @noRd
.stc_aux_scale <- function(ipd, covs) {
  out <- vapply(covs, function(v) stats::sd(ipd[[v]]), numeric(1))
  out[!is.finite(out) | out <= 0] <- 1
  out
}

#' Map an mlumr survival distribution to a flexsurv distribution name
#'
#' flexsurv's `weibull` is the accelerated failure time Weibull, the
#' parameterization of `"weibull-aft"`: `H(t) = exp(shape (log t - eta))`,
#' `eta` the log scale. Without a shape regression it is also the
#' proportional hazards Weibull of `"weibull"`, whose `exp(shape log t +
#' eta)` it gives with `eta_PH = -shape eta_AFT`. With a shape that depends
#' on covariates that equivalence is lost, `shape(x) eta(x)` not being
#' linear in `x`, so under a shape regression (`regressed`) `"weibull"` is
#' fitted as flexsurv's `weibullPH`, `H(t) = scale t^shape` with the linear
#' predictor on `log(scale)`, the model mlumr() samples.
#' @noRd
.stc_flexsurv_dist <- function(distribution, regressed = FALSE) {
  if (regressed && identical(distribution, "weibull")) return("weibullPH")
  switch(distribution,
    exponential = "exp", "exponential-aft" = "exp",
    weibull = "weibull", "weibull-aft" = "weibull",
    gompertz = "gompertz", lognormal = "lnorm", loglogistic = "llogis",
    gamma = "gamma", gengamma = "gengamma",
    # No unnamed default: stc() validates the name first.
    stop("Unsupported survival distribution: ", distribution, call. = FALSE)
  )
}

#' Build comparator-population covariates from AgD means
#' @noRd
.stc_agd_mean_newdata <- function(agd, cov_names) {
  newdata <- data.frame(row.names = seq_len(nrow(agd)))
  for (cov in cov_names) {
    mean_col <- paste0(cov, "_mean")
    if (!mean_col %in% names(agd)) {
      stop(sprintf(
        paste0(
          "Cannot find mean for covariate '%s' in AgD. ",
          "Either add integration points or ensure AgD has '%s' column."
        ),
        cov, mean_col
      ), call. = FALSE)
    }
    newdata[[cov]] <- agd[[mean_col]]
  }
  newdata
}
