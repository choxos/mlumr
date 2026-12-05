# Changelog

## mlumr 0.2.2

- Feature: Survival models can aggregate tied comparator
  pseudo-individuals. Those with the same arm, status and times enter
  the likelihood as one row weighted by their number, so an evaluation
  of the log density costs less when the reconstructed data hold many
  tied times. The model and its posterior are unchanged, and LOO, WAIC
  and DIC still use one term per pseudo-individual. The `log_lik_agd`
  columns of `fit$draws` and `fit$stanfit` then hold one term per
  retained row: pass the fit to
  [`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md),
  [`calculate_waic()`](https://choxos.github.io/mlumr/reference/calculate_waic.md)
  or
  [`calculate_dic()`](https://choxos.github.io/mlumr/reference/calculate_dic.md),
  which expand them, rather than these columns to
  [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html).

- Improvement: The `optimization` argument of
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) now
  selects the optimizations by name: `"all"` (the default), `"reuse"`
  (the predictor reuse of 0.2.1), `"tieagg"` (tie aggregation) or
  `"none"`. `TRUE` and `FALSE` are still accepted with their 0.2.1
  meaning, `"reuse"` and `"none"`. The default therefore adds tie
  aggregation: for survival data with tied comparator times, the draws
  under one seed can differ from those of 0.2.1 while agreeing in
  distribution, and `optimization = "reuse"` repeats the 0.2.1
  computation. `fit$model_controls$optimization` holds the name, and
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  replays it.

- Documentation: The article “Survival fits with and without
  optimization” reports a new run of its simulation study. It now times
  tie aggregation alone and together with predictor reuse, with
  comparator times exact, rounded to the day and rounded to the month,
  in addition to the complete fits.

## mlumr 0.2.1

CRAN release: 2026-12-03

- Improvement: The four survival models compute each comparator arm’s
  linear predictor once per parameter evaluation instead of once per
  pseudo-individual. The statistical model and every pointwise
  log-likelihood are unchanged. Suggested by Tim Disher
  ([@timdisher](https://github.com/timdisher)).
- Feature: New
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md)
  argument `optimization` (default `TRUE`). `FALSE` disables the
  optimization above and repeats the order of computation of earlier
  releases, for benchmarking. It reproduces an earlier fit exactly only
  for distributions the two likelihood fixes below leave unchanged.
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  refits with the setting of the fit, and with `FALSE` for a fit made
  with an earlier release. The new article “Survival fits with and
  without optimization” reports a simulation study comparing the
  computation time of the two.
- Fix: A survival likelihood with a finite value could have a non-finite
  gradient. When one integration point’s cumulative hazard exceeded the
  double range (a linear predictor above about 710 for the exponential,
  Weibull, Gompertz and M-spline baselines), its zero-weight term still
  produced `NaN` in the gradient, and the sampler treated the step as
  divergent. The log survival is now `-Inf` there without forming the
  overflowing exponential.
- Fix: Gradients of the gamma and generalized gamma likelihoods with
  respect to the shape were inexact. The continued fraction for the
  upper tail stopped one term after its value terminated at a
  whole-number shape, and below the tail the derivatives of Stan’s
  `gamma_p()` and `gamma_q()` were off by up to 1 percent for the gamma
  and by far more for the generalized gamma at large shapes, where they
  could also be `NaN`. Both now agree with finite differences; below the
  tail that covers shapes up to 500, and larger shapes still use Stan’s
  functions there. Log likelihood values change only in their last
  digits; NUTS was already sampling the correct posterior, less
  efficiently.
- Fix:
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  stops with an error when a refit has no draws for one of the two
  marginal effects, for example after `pars` and `include = FALSE`
  reached an rstan refit through `...`. It used to return a table that
  silently omitted that population.
- Documentation: `citation("mlumr")` gives standard references for the
  ML-UMR methodology, the software with its Zenodo DOI, and the two
  conference abstracts, each with a BibTeX key for use in manuscripts.

## mlumr 0.2.0

CRAN release: 2026-10-13

### Time-to-event outcomes

- Feature: New `"survival"` outcome family.
  [`set_ipd()`](https://choxos.github.io/mlumr/reference/set_ipd.md)
  accepts time-to-event data with right, left, interval and
  delayed-entry censoring through a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  object or `time`/`status`/`entry_time` columns, and
  [`set_agd_surv()`](https://choxos.github.io/mlumr/reference/set_agd_surv.md)
  takes the comparator arm as reconstructed pseudo-IPD plus its
  covariate moments. `outcome` is not required for this family.
- Feature: Parametric and flexible baselines through the `distribution`
  argument of
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md):
  proportional hazards (`"exponential"`, `"weibull"`, `"gompertz"`),
  accelerated failure time (`"exponential-aft"`, `"weibull-aft"`,
  `"lognormal"`, `"loglogistic"`, `"gamma"`, `"gengamma"`) and flexible
  hazards (`"mspline"`, `"pexp"`) with a random-walk smoothing prior.
  [`make_knots()`](https://choxos.github.io/mlumr/reference/make_knots.md)
  places spline knots; `knots` accepts a custom set.
- Feature: The baseline hazard is estimated per study by default
  (`aux_by = ".study"`), each stratum with its own knots over its own
  observed support, as `multinma::nma()` does. `aux_by = "none"` shares
  one baseline across studies.
- Feature: New priors `prior_aux`, `prior_aux2` (second
  generalized-gamma auxiliary) and `prior_smooth`, with
  [`default_prior_aux()`](https://choxos.github.io/mlumr/reference/default_priors.md)
  and
  [`default_prior_smooth()`](https://choxos.github.io/mlumr/reference/default_priors.md).
- Feature: [`predict()`](https://rdrr.io/r/stats/predict.html) on a
  survival fit returns `"survival"`, `"hazard"`, `"cumhaz"`, `"rmst"`,
  `"median"` and `"loghr"` curves. `times` picks evaluation times
  (snapped to the fitted grid, with a message when they move),
  `pred_times` sets the grid, `"median"` carries `p_not_reached`, and
  RMST rows carry their `horizon`.
  [`conditional_effects()`](https://choxos.github.io/mlumr/reference/conditional_effects.md)
  and
  [`conditional_predict()`](https://choxos.github.io/mlumr/reference/conditional_predict.md)
  give covariate-conditional versions.
- Feature:
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md)
  reports survival effects on the natural scale: the hazard ratio (`HR`)
  for proportional-hazards fits, the time ratio (`TR`) for shared-shape
  AFT fits, the exponentiated contrast (`EXP_DELTA_ETA`) otherwise, plus
  the RMST difference (`RMSTD`) and ratio (`RMSTR`). Marginal hazard
  ratios carry an `at_time` column because they are time-varying and
  non-collapsible; `predict(type = "loghr")` gives the whole curve.
- Improvement: An effect a fit cannot supply is an error naming the
  alternative, not a substitution: `effect = "tr"` on a
  proportional-hazards fit, `effect = "hr"` on an AFT fit, and either on
  a relaxed or study-specific-shape AFT fit.
- Feature: Survival benchmarks.
  [`naive()`](https://choxos.github.io/mlumr/reference/naive.md) returns
  the unadjusted Cox log hazard ratio and refuses a partial likelihood
  with no maximum or no convergence.
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) returns the
  RMST difference by parametric G-computation with `flexsurv`, with a
  bootstrap interval (`n_boot`, default 200) and an `rmst_horizon`
  argument.
- Feature: `survival_unit` on
  [`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md),
  [`calculate_waic()`](https://choxos.github.io/mlumr/reference/calculate_waic.md)
  and
  [`compare_models()`](https://choxos.github.io/mlumr/reference/compare_models.md)
  chooses what one held-out unit is for the reconstructed comparator:
  `"observation"` (default, optimistic), `"arm"` or `"aggregate"`.
- Improvement: Coefficient rows in
  [`summary()`](https://rdrr.io/r/base/summary.html) are labeled by
  covariate name (`beta[age]`, `beta_index[age]`,
  `beta_comparator[age]`); the stored `variable` strings are unchanged.
- Fix: Interval- and left-censored likelihoods under delayed entry are
  evaluated in whichever of the difference, increment or quadrature
  forms keeps its digits, and the exponential, Weibull, Gompertz and
  log-logistic use closed forms. See
  [`?mlumr`](https://choxos.github.io/mlumr/reference/mlumr.md).
- Fix: [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md)
  refuses an M-spline basis column that no subject was at risk under,
  judged over the merged `[entry, exit]` intervals of each study, and
  refuses a shared baseline (`aux_by = "none"`) whose studies never
  overlap on a spline column. See
  [`?mlumr`](https://choxos.github.io/mlumr/reference/mlumr.md).
- Improvement: `predict(type = "rmst")` and `predict(type = "median")`
  warn when the prediction grid is too coarse to trust and point at a
  finer `n_rmst_grid` or `pred_times`.
- Improvement:
  [`?set_agd_surv`](https://choxos.github.io/mlumr/reference/set_agd_surv.md)
  states that reconstruction uncertainty is not propagated and which
  population the covariate moments must describe under delayed entry.

### Transport to any target population

- Feature: A `newdata` argument on
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) standardizes
  effects and absolute predictions to an arbitrary target population by
  Bayesian g-computation, for every family. Standardizing to the index
  covariates reproduces `population = "index"` exactly. Survival RMST
  effects and absolute predictions transport; the marginal hazard ratio
  is reported for a target too, with its `at_time`.
- Improvement:
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md)
  on a relaxed fit queried for the index population prints a one-line
  note with the marginal posterior variance change of `beta_comparator`
  per covariate, descriptive only. Silence it with
  `options(mlumr.quiet_relaxed_index = TRUE)`.

### Plotting

- Feature: [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods for
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md)
  (forest), [`predict()`](https://rdrr.io/r/stats/predict.html) (curves
  with credible bands, or point-intervals for scalar types) and
  [`conditional_effects()`](https://choxos.github.io/mlumr/reference/conditional_effects.md)
  (effects by profile). Each forest draws the null its measure implies,
  uses a log axis for ratio measures, and reads its interval level from
  the result.
- Feature:
  [`geom_km()`](https://choxos.github.io/mlumr/reference/geom_km.md)
  overlays the observed Kaplan-Meier curves on a model survival plot,
  colored by treatment, honoring delayed entry, one panel per
  population. It draws right-censored data only.
- Feature:
  [`plot_prior_posterior()`](https://choxos.github.io/mlumr/reference/plot_prior_posterior.md)
  overlays each named parameter’s posterior on the prior the fit
  recorded for it.
- Feature:
  [`mlumr_forest()`](https://choxos.github.io/mlumr/reference/mlumr_forest.md)
  draws a forest from a plain data frame, for mixed comparisons such as
  [`naive()`](https://choxos.github.io/mlumr/reference/naive.md),
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) and both
  ML-UMR models on one axis; a single very wide interval is clipped with
  an arrow instead of squeezing the rest.
- Improvement:
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`conditional_effects()`](https://choxos.github.io/mlumr/reference/conditional_effects.md)
  return lightweight `data.frame` subclasses so the methods dispatch;
  data frame behavior is unchanged.

### Identification of the relaxed comparator coefficients

- Feature:
  [`check_identification()`](https://choxos.github.io/mlumr/reference/check_identification.md)
  reports, before fitting, whether the aggregate subgroup rows can
  identify `beta_comparator` in `model = "relaxed"`: the row count
  against `K + 1`, and the balance, effective dimension and spread of
  the centered subgroup-mean matrix, with a descriptive-only label for
  nonlinear links.
- Feature: `prior_beta_comparator` argument to
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) sets a
  separate prior on `beta_comparator`, including a different family.
  Defaults to `prior_beta`; ignored for `model = "spfa"`; reported by
  [`prior_summary()`](https://choxos.github.io/mlumr/reference/prior_summary.md)
  and swept by
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md).
- Fix: The weak-identifiability warning no longer counts a duplicated
  [`set_agd()`](https://choxos.github.io/mlumr/reference/set_agd.md) row
  as evidence; it triggers on the rank of the mean design under the
  identity link and on the number of distinct integration grids
  otherwise.

### Data preparation and integration

- Fix: [`distr()`](https://choxos.github.io/mlumr/reference/distr.md)
  honors arguments passed by position. `distr(qnorm, 10, 2)` previously
  integrated a standard normal without any message. Positional and
  abbreviated arguments are now matched against the quantile function’s
  formals at construction, and an argument matching nothing is an error.
- Feature: Moment-parameterized
  [`qgamma()`](https://choxos.github.io/mlumr/reference/GammaDist.md)/[`pgamma()`](https://choxos.github.io/mlumr/reference/GammaDist.md)/[`dgamma()`](https://choxos.github.io/mlumr/reference/GammaDist.md)
  and
  [`qlogitnorm()`](https://choxos.github.io/mlumr/reference/logitNormal.md)/[`plogitnorm()`](https://choxos.github.io/mlumr/reference/logitNormal.md)/[`dlogitnorm()`](https://choxos.github.io/mlumr/reference/logitNormal.md)
  accept `mean` and `sd`, so
  `distr(qgamma, mean = age_mean, sd = age_sd)` works as printed in a
  baseline table. Without those arguments they forward to `stats`. See
  [`?GammaDist`](https://choxos.github.io/mlumr/reference/GammaDist.md)
  and
  [`?logitNormal`](https://choxos.github.io/mlumr/reference/logitNormal.md).
- Fix:
  [`set_agd()`](https://choxos.github.io/mlumr/reference/set_agd.md) no
  longer rejects a valid binary covariate SD. The bound was the
  population SD `sqrt(p (1 - p))`; it is now the finite-sample maximum
  with a rounding allowance. See
  [`?set_agd`](https://choxos.github.io/mlumr/reference/set_agd.md).
- Improvement:
  [`set_agd()`](https://choxos.github.io/mlumr/reference/set_agd.md)
  requires `outcome_n` when normal aggregate data have more than one
  row, and the multi-row comparator estimand for the normal family is
  the sample-size-weighted mean of the strata rather than an
  inverse-variance average.
  [`naive()`](https://choxos.github.io/mlumr/reference/naive.md) and
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) use the
  same weights.
- Improvement:
  [`set_ipd()`](https://choxos.github.io/mlumr/reference/set_ipd.md)
  warns about a rank-deficient or nearly collinear covariate design and
  names the near-redundant covariates. Autoscaling of a covariate with
  no usable empirical scale falls back to the unscaled prior with a
  warning.
- Fix:
  [`add_integration()`](https://choxos.github.io/mlumr/reference/add_integration.md)
  rejects `cor_adjust = "pearson"` with non-Gaussian margins, warns
  about a nonbinary discrete margin (count or ordered category) that the
  copula correction does not cover, and warns when a supplied
  [`distr()`](https://choxos.github.io/mlumr/reference/distr.md) grossly
  contradicts the declared
  [`set_agd()`](https://choxos.github.io/mlumr/reference/set_agd.md)
  moments.
- Improvement:
  [`check_integration()`](https://choxos.github.io/mlumr/reference/check_integration.md)
  compares realized and target correlations on the same method (Pearson
  or Spearman), reports fidelity of each grid margin to the declared
  mean and SD, lists which correlation pairs it could and could not
  measure (`correlation_pairs`, with `"partial"` and `"review"`
  verdicts), withholds the comparison under `cor_adjust = "none"`, and
  reports a comparison it could not make as `"unavailable"` instead of
  `"close"`.

### Priors and sensitivity

- Breaking: for `family = "normal"` the default priors are on the
  outcome’s scale. Under the identity link the intercepts and
  coefficients are in the outcome’s units, and the residual SD is under
  either link, so the fixed `normal(0, 10)` intercept and half-normal(0,
  2.5) residual-SD defaults were informative for an outcome such as a 0
  to 100 score or a blood pressure in mmHg. They pulled each intercept
  toward zero, the comparator’s (resting on one aggregate mean) the
  most, which moved the mean difference, and they understated the
  residual SD, which narrowed the intervals. With `sd(y)` the IPD
  outcome SD, the defaults are now `normal(0, 10 * sd(y))` for the
  intercepts and `normal(0, 2.5 * sd(y))` for the coefficients (identity
  link), and a half-normal with scale `2.5 * sd(y)` for the residual SD
  (either link); `autoscale = TRUE` multiplies a coefficient’s scale by
  `sd(y)` as well as dividing it by `sd(x)` under the identity link.
  Priors written out in full are used as given.
  [`prior_summary()`](https://choxos.github.io/mlumr/reference/prior_summary.md)
  prints the scales the model used, and
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  sweeps a default or autoscaled `prior_beta` in the same outcome-SD
  units. Refit normal-family analyses that relied on the defaults or on
  `autoscale`.
- Fix: `prior_normal(autoscale = TRUE)` rescales the prior location as
  well as the scale, so a nonzero prior mean is on the covariate’s own
  scale.
- Improvement:
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  varies the prior and nothing else: every model-defining setting is
  replayed from the fit and `...` may not override it. Relaxed fits
  sweep the comparator prior alongside the index one
  (`prior_beta_comparator_scales`, reported in `scale_comparator`),
  survival rows carry `effect` and `at_time`, and a refit that cannot
  replay a sampler argument the original fit used (such as `thin` or
  `init`) warns and names it.
- Breaking:
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  quantile columns are named `q2.5`, `q50`, `q97.5`, matching
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md),
  rather than `q2` and `q98`. Duplicate `probs` are refused.
- Improvement:
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
  no longer claims a scale sweep proves the inference is data-driven;
  its interpretation text points at
  [`check_identification()`](https://choxos.github.io/mlumr/reference/check_identification.md).
- Fix:
  [`prior_summary()`](https://choxos.github.io/mlumr/reference/prior_summary.md)
  names constrained priors correctly: a truncated normal or t with a
  nonzero location is not a half-normal or half-t, and an exponential is
  not truncated at all.

### Benchmarks: `naive()` and `stc()`

- Breaking: [`stc()`](https://choxos.github.io/mlumr/reference/stc.md)
  no longer reports an index-population contrast. That estimate assumed
  a constant link-scale effect, which population adjustment exists to
  avoid. [`stc()`](https://choxos.github.io/mlumr/reference/stc.md)
  returns the comparator-population estimand only; use
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) when
  the index population is the target.
- Breaking: A normal-family
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) under a log
  link reports the log mean ratio in `$estimate` and the mean difference
  in `$md`, `$md_se`, `$md_lower`, `$md_upper`. Under the identity link
  the two coincide.
- Fix: [`stc()`](https://choxos.github.io/mlumr/reference/stc.md)
  refuses a binomial outcome model with complete separation and, when
  `detectseparation` is installed, tests exactly for quasi-complete
  separation; the result records a `separation` status. A Poisson model
  with no events is refused the same way. See
  [`?stc`](https://choxos.github.io/mlumr/reference/stc.md).
- Fix: Directly observed arm proportions and rates in
  [`naive()`](https://choxos.github.io/mlumr/reference/naive.md), and
  the observed comparator proportion in a binomial
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md), use exact
  Clopper-Pearson and Garwood intervals instead of Wald intervals, which
  excluded the truth at zero counts. Contrasts remain Wald.
- Fix: [`naive()`](https://choxos.github.io/mlumr/reference/naive.md)
  combines several aggregate rows as strata; the comparator standard
  error is that of the size-weighted mean of the row proportions.
- Fix: [`naive()`](https://choxos.github.io/mlumr/reference/naive.md)
  and [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) apply a
  continuity correction only to an observed proportion of 0 or 1 instead
  of clamping every proportion, which slightly changes the reported
  effect for arms with no events or no non-events.

### Fitting, diagnostics and model comparison

- Breaking:
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) gains
  model-defining arguments ahead of `chains`, `iter` and the other
  sampler controls. Pass sampler settings by name.
- Improvement:
  [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) centers
  covariates by default (`center = TRUE`), which removes the
  intercept-versus-slope collinearity that pushed the sampler into deep
  trajectories on raw-scale covariates. Reported contrasts are
  unchanged; `prior_intercept` then applies at the pooled covariate
  mean. `qr = TRUE` offers a QR-rotated design instead.
- Improvement: The binary, continuous and count IPD likelihoods use
  Stan’s fused GLM densities on their canonical links; results agree
  with 0.1.0 to Monte Carlo error.
- Fix: With the cmdstanr engine, `fit$summary$se_mean` is the Monte
  Carlo standard error of the posterior mean from
  [`posterior::mcse_mean()`](https://mc-stan.org/posterior/reference/mcse_mean.html).
  It was the posterior SD over the square root of the bulk ESS, which is
  computed on rank-normalized draws and misstates the error for skewed
  quantities such as a ratio.
- Fix: [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md)
  refuses a normal fit whose outcome is constant or reproduced exactly
  by its covariates, where the posterior for the residual SD is
  improper, and warns when the design is saturated.
- Fix: Marginal probabilities, means, rates and their contrasts are
  formed on the log scale; the `safe_logit()` and `safe_divide()` clamps
  are gone, so ratios with a near-zero comparator are no longer
  understated and `lor_*` is finite where it used to hit the clamp. A
  ratio beyond double precision is `Inf`. See
  `?mlumr-numerical-evaluation`.
- Breaking: `predict(type = "link")` returns the marginal link
  `g(E[g^-1(eta)])` rather than the mean linear predictor `E[eta]`; the
  two agree for the identity link only. This differs from `multinma` on
  purpose, since every effect mlumr reports is population-standardized.
- Improvement: `seed = NULL` uses the documented default of 2026 with a
  warning instead of drawing an unrecorded seed from the session RNG.
- Improvement: `verbose = FALSE` silences the cmdstanr sampler banner as
  well.
- Fix: A caller’s rstan `control` list is merged with the backend’s
  instead of failing argument matching.
- Fix: A cmdstanr run that produced no draws reports how many chains
  wrote nothing and where CmdStan’s messages are, instead of failing
  inside `checkmate` on a temporary path.
- Fix: The cmdstanr executable cache key now covers every `#include`,
  the CmdStan version and its build flags; a changed include no longer
  reuses a stale executable. Expect one recompile after upgrading.
- Fix:
  [`check_diagnostics()`](https://choxos.github.io/mlumr/reference/check_diagnostics.md)
  and the fit summary no longer drop an infinite Rhat before taking the
  maximum, report missing or non-numeric diagnostics as unknown rather
  than as zero, and compute tail ESS.
- Improvement: [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md),
  [`conditional_effects()`](https://choxos.github.io/mlumr/reference/conditional_effects.md)
  and
  [`conditional_predict()`](https://choxos.github.io/mlumr/reference/conditional_predict.md)
  warn once per call when `NA` or `NaN` draws were dropped from a
  summary.
- Fix:
  [`conditional_predict()`](https://choxos.github.io/mlumr/reference/conditional_predict.md)
  names quantile columns from the requested probabilities, so non-round
  `probs` no longer return `NA`.
- Fix:
  [`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md)
  refuses `moment_match = TRUE`, which `loo` ignores for a matrix.
- Fix:
  [`compare_models()`](https://choxos.github.io/mlumr/reference/compare_models.md)
  with `"loo"` or `"waic"` refuses fits whose stored outcomes differ.
  `loo_compare()` pairs the pointwise scores by position, so the same
  data fitted in another row order gave a wrong `se_diff`. The
  [`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md)
  and
  [`calculate_waic()`](https://choxos.github.io/mlumr/reference/calculate_waic.md)
  results carry the outcomes as `loo`’s `yhash`, so
  [`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
  warns on the same mismatch.
- Improvement: The
  [`compare_models()`](https://choxos.github.io/mlumr/reference/compare_models.md)
  printout no longer presents `se_diff > 2` as a decision rule.

### Example data and documentation

- Feature: Bundled datasets derived from published trials replace the
  invented data of 0.1.0: `psoriasis_ipd`/`psoriasis_agd` (binary),
  `shoulder_ipd`/`shoulder_agd` (continuous), `caries_ipd`/`caries_agd`
  (count) and `ndmm_ipd`/`ndmm_agd`/`ndmm_agd_covs` (survival).
  Provenance and known quirks are on each help page;
  `data-raw/prepare_multinma_subsets.R` rebuilds them.
- Improvement: Nine outcome-focused vignettes (`introduction`,
  `data-preparation`, `binary-outcomes`, `continuous-outcomes`,
  `count-outcomes`, `survival-outcomes`, `subgroup-identification`,
  `fitting-and-diagnostics`, `choosing-a-method`), precompiled through
  `R.rsp` so no Stan model runs at check time.
- Improvement:
  [`?set_agd`](https://choxos.github.io/mlumr/reference/set_agd.md)
  states what an aggregate Poisson row assumes about exposure, and the
  `shoulder` and `caries` help pages describe their reference comparison
  as an estimate rather than a known truth.
- Improvement: The README and vignettes state that ML-UMR is for
  single-arm indirect comparisons of fully disconnected evidence, and
  that each worked example builds hypothetical single-arm trials from
  randomized trials only to illustrate the method; randomized trials
  connected through a common arm call for ML-NMR or another appropriate
  method.
  [`vignette("count-outcomes")`](https://choxos.github.io/mlumr/articles/count-outcomes.md)
  explains why its SPFA rate ratio is the same in both populations and
  at every covariate profile (a directly transportable effect), and the
  README states that the marginal hazard ratio varies over time even
  when both studies share one baseline shape.
- Feature: New hex-sticker logo with a broken-anchor motif.

### Dependencies

- `splines2` and `survival` added to Imports; `ggplot2` moved from
  Suggests to Imports (`>= 3.4.0`).
- `flexsurv`, `detectseparation`, `ggsurvfit` and `R.rsp` added to
  Suggests.
- `copula` is no longer imported: the Gaussian-copula integration points
  are built from the Cholesky factor in base R.
- `Additional_repositories` is pinned to
  `https://mc-stan.org/r-packages` so that `rstan` and `StanHeaders`
  resolve from one source. cmdstanr itself comes from
  `https://stan-dev.r-universe.dev`; `mlumr_engine("cmdstanr")` offers
  to install it from there.

## mlumr 0.1.0

CRAN release: 2026-05-20

Initial CRAN release.

- ML-UMR models for a disconnected two-study comparison: SPFA (shared
  covariate effects) and relaxed SPFA (treatment-specific coefficients),
  for binomial (logit, probit, cloglog), normal (identity, log) and
  Poisson (log) outcomes.
- rstan backend by default, optional cmdstanr through
  [`mlumr_engine()`](https://choxos.github.io/mlumr/reference/mlumr_engine.md)
  or the `engine` argument.
- [`set_ipd()`](https://choxos.github.io/mlumr/reference/set_ipd.md),
  [`set_agd()`](https://choxos.github.io/mlumr/reference/set_agd.md),
  [`combine_data()`](https://choxos.github.io/mlumr/reference/combine_data.md)
  and
  [`add_integration()`](https://choxos.github.io/mlumr/reference/add_integration.md)
  (Sobol quasi-Monte Carlo points with a Gaussian copula), mirroring the
  `multinma` interface.
- Prior constructors
  [`prior_normal()`](https://choxos.github.io/mlumr/reference/prior_normal.md),
  [`prior_student_t()`](https://choxos.github.io/mlumr/reference/prior_student_t.md),
  [`prior_cauchy()`](https://choxos.github.io/mlumr/reference/prior_cauchy.md)
  and
  [`prior_exponential()`](https://choxos.github.io/mlumr/reference/prior_exponential.md),
  per-coefficient priors, `autoscale`,
  [`prior_summary()`](https://choxos.github.io/mlumr/reference/prior_summary.md)
  and
  [`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md).
- [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](https://choxos.github.io/mlumr/reference/marginal_effects.md),
  [`conditional_effects()`](https://choxos.github.io/mlumr/reference/conditional_effects.md)
  and
  [`conditional_predict()`](https://choxos.github.io/mlumr/reference/conditional_predict.md).
- [`calculate_dic()`](https://choxos.github.io/mlumr/reference/calculate_dic.md),
  [`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md),
  [`calculate_waic()`](https://choxos.github.io/mlumr/reference/calculate_waic.md)
  and
  [`compare_models()`](https://choxos.github.io/mlumr/reference/compare_models.md).
- [`check_diagnostics()`](https://choxos.github.io/mlumr/reference/check_diagnostics.md)
  and
  [`check_integration()`](https://choxos.github.io/mlumr/reference/check_integration.md).
- Frequentist benchmarks
  [`stc()`](https://choxos.github.io/mlumr/reference/stc.md) (parametric
  G-computation) and
  [`naive()`](https://choxos.github.io/mlumr/reference/naive.md).
