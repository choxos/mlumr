# mlumr (development version)

## Data of more than two treatments or studies

* Feature: The data functions accept more than two treatments, more than one
  study and more than two sources. `combine_data()` takes one source object, a
  list of them, or `NULL` for each of the patient-level and aggregate sides;
  `set_ipd()` and `set_agd()` take several treatments in one data frame when
  `study` says which study each row comes from; and `set_agd_surv()` takes
  several reconstructed arms. Data other than one patient-level source with one
  treatment and one aggregate source with another give a second shape of
  `mlumr_data`, with a `treatments`, a `studies` and an `arms` table in input
  order (labels are never sorted) and the sources' rows stacked with their arm,
  source and table codes. A study label may belong to one source only, and all
  sources must share the family and the covariates. The arms of one study enter
  as separate single-arm evidence, with a message that this ignores the
  randomization and that multilevel network meta-regression is the method for
  randomized comparisons. `print()` shows the tables, and the new `summary()`
  method returns them for either shape. `combine_data()` refuses labels that
  would give two contrasts one name. Two inputs that were refused are now data
  of the second shape: one treatment in both sources, and several reconstructed
  survival arms. Data of the two-treatment shape are unchanged.

* Feature: `mlumr()` fits data with more than two treatments or studies for
  every family: binomial, normal, Poisson, negative binomial, ordered and
  survival. It needs two or more treatments and aggregate data; data with one
  treatment, and data in which every study has patient-level data, are refused
  with the reason. Five arguments set the layout. `intercepts` shares the
  intercepts between studies: `"study"` (the default for these data) gives
  each study arm its own, the primary specification of Chandler and Ishak;
  `"treatment"` pools the studies of a treatment completely; `"hierarchical"`
  draws the intercepts of the study arms around a mean for each treatment with
  a between-study SD `tau`, the paper's sensitivity analysis when there is
  enough replication. Hierarchical intercepts are refused when no treatment
  has two studies, warn once when a treatment has fewer than three, and need
  `prior_het`, the prior of `tau`, which has no default; `prior_trt` is the
  prior of the treatment differences, by default the new
  `default_prior_trt()`, normal(0, 10) (times `sd(y)` for a normal outcome
  under the identity link). `model` has no default for these data. Under
  `model = "relaxed"`, `relax` names the covariates whose slopes differ
  between treatments and `slope_class` lets treatments share their slopes.
  Two-treatment data accept only `intercepts = NULL` or `"treatment"`, which
  is the model they have always been given, and their fits are unchanged.

* Feature: Slope identification for these data is judged on the rows as the
  likelihood reads them, on their integration points, so rows that integration
  merges (equal means of their points under the normal identity link, or
  exactly the same points under any other link) count once. A slope the
  likelihood demonstrably aliases stops the fit with an error that names the
  group, the covariate, the rows (with their declared and realized means when
  integration merged them) and the remedies: share the slopes, share them
  within classes, relax fewer covariates, pool the intercepts of a treatment,
  add subgroup rows or more integration points. A slope is reported as
  identified only where that is shown for slopes away from zero too. One the
  row means do not separate but the rows may still inform (the variances of
  negative binomial or two-parameter binomial rows, or rows with equal declared
  means on different points under a nonlinear link) is fitted with a warning.

* Feature: A fit of such data keeps the Stan program's names (`mu[a]`,
  `beta[s,c]`, `mu_0`, `d_trt`, `tau`, and the estimands of every intercept in
  every study population, such as `p_pop[a,p]`) and stores the layout that
  maps them to arms, studies, treatments, slope groups and populations in
  `fit$layout`. The functions that read a fit take it (those that refuse
  ordered fits are listed under "Ordered categorical outcomes"); the headings
  of `print()`, `summary()` and `prior_summary()` count the intercepts per
  study arm. `conditional_effects()` and `conditional_predict()` need the
  covariate profiles in `newdata`, each evaluated as a target population of
  one row. `prior_sensitivity()` and `integration_sensitivity()` replay the
  layout arguments, which their `...` cannot override.

* Feature: `add_integration()` gives each aggregate study of the second
  shape its own integration points, from its own specification: the
  `distr()` calls in `...`, any of which the new `by_study` argument
  replaces for a named study, and its own correlation. `cor` may be one
  matrix or a list named by study. Without `cor`, the correlation is the
  size-weighted average of the within-study correlations of the
  patient-level studies, and without patient-level data the covariates are
  taken as independent, with a message. Every study's specification is
  stored in `integration_specs`. Two-treatment data keep one specification
  for every aggregate row.

* Feature: `check_identification()` takes data with more than two treatments
  or studies, and fits to them. The new arguments `model`, `intercepts`,
  `slope_class`, `relax` and `agd_likelihood` give the layout before
  fitting, and `reference` the reference treatment of a relaxed fit. For
  every slope it reports which studies inform it (within a study, or
  between studies through a shared treatment intercept) and which only
  borrow it, and marks a relaxed group's own slope that rests on a single
  study or on aggregate rows alone. `identified` is `TRUE`, `FALSE`, or `NA`
  for not established. For a relaxed fit the slopes are reported as the
  reference treatment's prognostic slopes plus each group's interaction
  (its slope minus the reference slope, the opposite sign of the
  two-treatment `delta_beta`).

* Feature: `check_identification()` also reports two findings about slopes
  together. A set of slopes is not identified when the rows of a slope group
  without patients report fewer numbers than the slopes, intercepts, cut points
  and dispersion that only they inform. A group of slopes has an exact mirror
  image when the covariates that vary within its rows are distributed
  symmetrically about one center per intercept: the slopes and their negatives
  then give the same likelihood, and can transport differently to another
  population (`symmetries`). `mlumr()` refuses such data unless
  `allow_unidentified` includes `"set"` or `"mirror"`, which fits them with a
  warning and keeps the finding on the fit.

* Feature: `mlumr()` fits binomial, normal, Poisson, negative binomial and
  survival data of the second shape whose sources are all aggregate, where the
  identification table allows it: a slope the rows do not identify is refused
  with the reason, and one they do not establish is fitted with a warning. A
  message names the slopes informed between studies only; such a slope is an
  association between studies, and the effect of the covariate in patients only
  if the model holds in every study. The covariate center, the SDs `autoscale`
  divides by and the outcome SD of the normal default priors are computed from
  the rows' summaries. The rows do not inform the residual SD of a normal fit,
  which follows its prior, so `effect = "smd"` is refused; so are `bayes_R2()`,
  `loo_R2()` and `unit = "aggregate"`. Reconstructed curves with an intercept
  per arm inform the slopes through their shapes only, which is fitted with a
  warning; `aux_regression` works on them, with a prior per covariate SD of the
  population the arms describe together. `naive()` compares the arms
  unadjusted, and `stc()`, with no arm to model, gives the crude contrasts.
  Ordered data with covariates still need patient-level data. See "Aggregate
  data alone" in `?mlumr`.

* Feature: `mlumr()` fits data without covariates, in every family and with or
  without patient-level data: an unadjusted comparison, the Bayesian analogue
  of `naive()`, and a message says that differences between the studies'
  populations are not adjusted for. `covariates` of `set_ipd()` and `cov_means`
  of `set_agd()` and `set_agd_surv()` may be left out, and `add_integration()`
  is then not needed. Functions that read covariates refuse such data by name.

* Feature: `plot_study_intercepts()` draws the study intercepts of a fit with
  `intercepts = "hierarchical"` as posterior medians and intervals, with each
  treatment's mean intercept and the predictive interval of the intercept of a
  new study. `by` puts a study-level variable, such as the year of the study,
  on the horizontal axis, which shows whether the intercepts drift.
  `scale = "response"` draws them on the response scale at the covariate
  profile the fit is centered at (not for survival fits).

* Improvement: When a source of two-treatment data holds several studies (a
  `study` column with several labels), `mlumr()` notes in a message that
  such a fit gives those studies one intercept. The same studies supplied
  as separate sources are data of the second shape and take one intercept
  per study arm; `?mlumr` and `?combine_data` say how the packaging decides
  which.

## Estimands and ranks

* Feature: `predict()` and `marginal_effects()` take fits of more than two
  treatments or studies. `population` names the target: one or more study
  labels, `".ipd"` (every patient-level study), `".agd"` (every aggregate
  study), `".all"`, or a `newdata` data frame; with several study
  populations a target is required. `predict()` reports each arm's
  standardized mean under study intercepts and each treatment's under
  treatment intercepts. Under hierarchical intercepts, `study_effect`
  chooses what is predicted for a treatment: `"typical"` (the default),
  `"mean"` (the mean over the between-study distribution), `"observed"`,
  and in `predict()` and `conditional_predict()` also `"new"` and
  `"new_shared"` (one new study shared by every treatment, drawn under
  `seed` without disturbing the session's random number stream).
  `marginal_effects()` compares each pair of treatments: by default one
  contrast per pair of arms, and with `pool = "treatment"` the arms of each
  treatment pooled with `weights`, which are never chosen for the user
  (`"n"` for the analyzed patients, numbers named by study, or a data
  frame of `treatment`, `study` and `weight`). Weights are normalized
  within each treatment and applied on the effect's scale, so a pooled
  ratio is a weighted geometric mean; the scale is returned as
  `averaged_on` and the weights are printed. Plots draw one row per arm, or
  the contrasts with several target populations in color.
  `conditional_effects()` takes `pool`, `weights` and `study_effect` with
  the same meanings, and `conditional_predict()` takes `study_effect` and
  `seed`.

* Feature: `posterior_ranks()` and `posterior_rank_probs()` rank the
  treatments jointly within each posterior draw on a marginal estimand in
  one named target population, never on a location parameter, with the
  required argument `lower_better` stating the direction of benefit. Ties
  take the minimum rank. A pooled treatment is scored as the pooled
  contrasts of `marginal_effects(pool = "treatment")` score it, so a
  treatment ranks above another exactly when that contrast favors it in the
  draw. `posterior_ranks()` reports the mean rank and SUCRA, computed per
  draw as `(K - R) / (K - 1)`, with intervals; `posterior_rank_probs()`
  reports the rank probabilities, cumulative if asked. Two-treatment fits,
  `newdata` targets, survival fits (on survival at one time or the RMST)
  and fits to imputed data are taken. `plot()` draws the mean rank or SUCRA
  per treatment, and a rankogram.

* Feature: `predict()`, `marginal_effects()`, `posterior_ranks()` and
  `posterior_rank_probs()` take `baseline`, `baseline_trt` and
  `baseline_type`, which calibrate the estimands in a `newdata` target to an
  external mean outcome of one treatment there, as a sensitivity analysis.
  Each posterior draw is paired with a draw of the baseline (a `distr()` or
  one number, on the response scale or, with `baseline_type = "link"`, on
  the link scale); the anchor's intercept is solved so that its
  standardized mean over the rows of `newdata` equals that draw, and every
  other intercept keeps its fitted difference from the anchor. This assumes
  that the covariate effects and the differences between the intercepts
  carry over to the target. The result carries a `calibration` attribute
  with the intercept shift. Survival fits are not calibrated; a calibration
  in which any draw fails is refused, with the failed draws counted.

* Feature: `marginal_effects(effect = "smd")` gives the standardized mean
  difference of a normal fit, for the fit's own populations and for
  `newdata`. Each draw of the mean difference is divided by the outcome SD
  the model implies in the population: for each treatment,
  `sqrt(sigma^2 + Var_X[mean outcome given X])` over the covariate
  distribution that gives the marginal mean, pooled over the two treatments
  as `sqrt((sd_index^2 + sd_comparator^2) / 2)`. The new argument
  `standardize_by = "residual"` divides by `sigma` alone instead, the
  conditional SMD. Both links are supported; under the log link the SD is
  on the outcome scale and the SMD stays finite when the two means
  overflow. `effect = "all"` does not include the SMD, and `naive()` and
  `stc()` do not report it.

* Feature: `marginal_effects(effect = "chr")` gives the cumulative hazard
  ratio of a survival fit at the RMST horizon: the ratio of the cumulative
  hazards of the survival curves standardized over the target population, with
  the horizon in the `horizon` column. It is part of `effect = "all"` and is
  the quantity `stc()` reports at the same horizon. With several arms of a
  treatment it is pooled on its log with the weights of the hazard ratio. It
  depends on the horizon and is not a hazard ratio.

* Feature: `at_time` of `marginal_effects()` takes one or more fitted
  prediction times, with one row per time and contrast, and
  `conditional_effects()` and `stc()` for survival data of more than two
  treatments or studies gain it. The marginal hazard ratio between arms of
  different baseline shapes has no default time; see "Fixes that change
  results of the previous release".

## Survival

* Feature: `mlumr()` fits survival data with more than two treatments or
  studies: patient-level data and reconstructed curves, every distribution,
  and `aux_by` `".study"`, `"none"` and the newly accepted `".trt"`, which
  gives each treatment its own baseline shape. Each reconstructed curve
  is one arm, and flexible baselines take knots per shape group. The
  default RMST horizon is the smallest over the study arms of each arm's
  largest observed time. `predict()`, `marginal_effects()`,
  `conditional_predict()`, `conditional_effects()`, `posterior_ranks()` and
  `posterior_rank_probs()` read such fits in every study population and in
  a `newdata` target. `plot()` of a survival prediction draws each study
  arm as its own curve, colored by treatment, with a line type per study
  where a treatment has several arms in one population.

* Feature: Under hierarchical intercepts, the survival readers take
  `study_effect = "mean"`: each curve is averaged over the between-study
  distribution of the intercept within each draw, in closed form for the
  lognormal and by quadrature rules for the other distributions (within a
  relative 1e-12 of numerical integration in the checks). The time ratio
  equals that of the typical study, and so does the hazard ratio between
  treatments of one baseline shape at the start of follow-up, where it is
  read by default; at a later time the averaged hazards have a ratio closer
  to 1. `effect = "exp_delta_eta"` is refused under
  `"mean"`. The averaged curves take about 25 to 30 times as long as the
  typical study's.

* Feature: A population of several reconstructed survival arms weighs each
  arm by its pseudo-individuals, counted before tied rows are aggregated.
  A population of one arm, as in every two-treatment fit, is unchanged.

* Feature: `check_identification()` takes survival data and fits, of two
  treatments or several. Each reconstructed arm counts as one location
  profile of its slope group, whatever its number of events. A slope the
  arms' locations leave free is reported as not established (role "curve
  shapes"), since a curve informs it beyond its location only through the
  spread of the linear predictor over the arm, which a free shape or a
  flexible baseline can absorb. So is a slope, or a coefficient of a
  parametric shape, that the reported times cannot separate from the
  baseline, as when patients are only left- or right-censored at one time.
  The new argument `aux_by` gives the shape groups for data.

* Improvement: `mlumr()` and `stc()` warn when a flexible baseline has spline
  columns that none of its own arms reach, or when its arms are observed over
  disjoint columns, since the likelihood then does not determine the baseline.

* Feature: `mlumr()` builds the identification table of a survival fit with
  more than two treatments or studies, as it does for the other families,
  and stores it: a slope the arms' locations leave aliased stops the fit,
  and a slope they leave free warns with the reason
  `check_identification()` gives. The warning that named the slope groups
  seen only through reconstructed curves is replaced by it. `print()` and
  `summary()` show the stored table in place of "not assessed", and the
  printed verdicts say what `mlumr()` does with each.

* Feature: `aux_regression` in `mlumr()` and `stc()`, a one-sided formula of
  covariates of the model, lets the baseline shape depend on covariates. Each
  positive shape of a parametric distribution is multiplied by
  `exp(z' beta_aux)`, with `z` the centered covariates (the generalized
  gamma's `k` has coefficients of its own); for M-spline and piecewise
  exponential baselines the covariates move the log-ratio spline coefficients,
  with a random walk over the basis for each covariate, and every arm shares
  one set of knots. The priors are `prior_aux_reg`, by default normal(0, 1)
  for one patient-level SD of the covariate, and `prior_aux_reg_smooth`, by
  default half-normal(0, 1) for each random-walk SD (new
  `default_prior_aux_reg()` and `default_prior_aux_reg_smooth()`). The
  exponential distributions, `.trt` and `.study` terms, interactions, and
  knots given by group are refused. The predictions and effects read the shape
  at each patient, integration point or profile. Under a shape regression the
  marginal hazard ratio has no default time even between arms of one shape
  group, because their marginal hazards are not proportional; give a positive
  `at_time`, or read `effect = "chr"`. `stc()` fits the same model by maximum
  likelihood, and `naive()` refuses the argument.

* Feature: `mlumr()` checks the identification of the `aux_regression`
  coefficients over every arm. A coefficient is identified when its
  covariate varies within a shape group of `aux_by` over the patients or
  the means of the reconstructed arms; it is not established, with a
  warning, when only the integration points of reconstructed arms vary
  within a group, since at zero coefficients an arm's shape moves only with
  its mean; and the fit stops when the covariate varies nowhere within a
  group or is collinear with the others there, exactly on the stored
  values; a design only close to such an alias is not established. A
  survival slope is likewise refused only on an exact alias. The ranks are
  taken within the shape groups, so a covariate's offset and units do not
  change a verdict. On a flexible baseline each spline coefficient is
  identified by rows at risk, from entry to exit, over both the support of
  its basis function and that of the reference function; other rows inform
  it only through the normalization of the spline coefficients, which
  leaves it not established, never refused.
  `check_identification()` of the fit reports each
  verdict, and for a fit to imputed data it compares each imputation's
  whole identification, the shape verdicts and the verdicts `mlumr()` acted
  on included, and warns naming the imputations and what differs.

* Feature: `make_knots()` and `geom_km()` take survival data of more than two
  treatments or studies. `make_knots()` returns the knots `mlumr()` places for
  the same data and arguments, one set or a list named by shape group, and
  gains `aux_by`, `distribution`, `mspline_degree`, `intercepts` and
  `aux_regression` to describe the planned fit. `geom_km()` draws one
  Kaplan-Meier curve per study arm in the population of its study, in the
  colors and line types of the prediction plot; its `population` takes study
  labels. Results for two-treatment data are unchanged.

* Improvement: When knots given by hand leave a spline column without data
  in a study, the refusal of `mlumr()` and `stc()` names the study and the
  knot interval that column spans and asks for that knot to be moved or
  removed. Knots placed automatically are still refused with the advice to
  reduce `n_knots`.

* Improvement: The four two-treatment survival programs are replaced by two
  programs that fit every survival model, `mlumr_survival.stan` (parametric
  distributions) and `mlumr_survival_mspline.stan` (M-spline and piecewise
  exponential baselines), each for the SPFA and the relaxed model. The new
  programs give a two-treatment fit the draws the old programs gave it under the
  same data and seed, apart from the changes listed under "Fixes that change
  results of the previous release", and `fit$draws`, `fit$summary` and
  `fit$model_name` are unchanged.

## Counts and the negative binomial family

* Feature: `family = "negbinomial"` fits an overdispersed count with the
  negative binomial (NB2) model, next to the Poisson model and with the
  same data plus one column. A patient's count has mean `exposure * rate`
  and variance `mean + mean^2 / phi`, with the logarithm of the exposure as
  an offset; the Poisson model is the limit `phi` to infinity. `set_ipd()`
  takes the counts and `exposure` as for `family = "poisson"`; `set_agd()`
  takes `outcome_r` and `outcome_E` and also needs `outcome_n`, the number
  of patients behind each row, because the dispersion of a total depends on
  how many counts it sums. The total of an aggregate row is given the
  negative binomial with the mean and the variance that sum has given its
  patients' covariates, with the moments of the row's covariate
  distribution in place of theirs; the patients of a row are taken to have
  equal exposures. One `phi` is shared by all studies and is learned mostly
  from patient-level counts, so a comparator study more dispersed than the
  index study has intervals that are too narrow; where the patient-level
  data are Poisson, only the aggregate rows and the prior inform it. The
  sampled parameter is
  `inv_sqrt_phi`, `1 / sqrt(phi)`, with prior `prior_aux` (default
  `default_prior_dispersion()`, a half-normal(0, 1)); a fit stores it and
  `phi`, and `summary()` reports `phi` by quantiles. The estimands, links,
  predictions and effect measures are those of the Poisson family, and
  `compare_models()` scores a negative binomial fit against a Poisson fit
  of the same data.

* Feature: `naive()` and `stc()` take the negative binomial family. `naive()`
  keeps the crude rates; `stc()` fits the negative binomial regression by
  maximum likelihood, with the dispersion found on the likelihood profiled
  over the coefficients, read at eight points a decade of `1 / phi` with every
  local maximum refined, so that a narrow interior maximum is found (MASS is
  now suggested). Both estimate the dispersion from the patient-level data and
  use it for the variance of the aggregate total, give the Poisson result
  where the counts are no more variable than Poisson, and report `NA` standard
  errors where the dispersion is not estimated, with the standard error at the
  Poisson limit, a lower bound, beside them (`se_poisson_limit`). `stc()`
  refuses a count model, Poisson or negative binomial, with a covariate
  stratum that has no events, where the likelihood has no finite maximum, and
  one where that cannot be ruled out because detectseparation is not
  installed.

* Feature: `mlumr()` fits patient-level and aggregate data of two families
  on the rate they share: binomial with Poisson in either direction, and
  negative binomial with Poisson in either direction. A binary outcome
  observed over a follow-up time (the new `follow_up` argument of
  `set_ipd()` and `set_agd()`) takes the complementary log-log link with
  the offset `log(follow_up)`, which is the log hazard under a constant
  hazard; when the hazard is not constant, fit the outcome as time to
  event. Predictions and contrasts are rates and rate ratios whichever side
  is binary, and LOO, WAIC and `bayes_R2()` read each side by its own
  likelihood. `naive()` and `stc()` take the same pairs, with two
  treatments and with several; the help states the link for each pair.
  Other pairs are refused by name.

* Feature: `set_agd()` gains `rate_row_weights`, which says how the rows of a
  count population are weighted in its rates: `"patients"` (the default)
  weighs each row by its `outcome_n`, giving the rate standardized to the
  population's patients; `"exposure"` weighs each row by its person-time, as
  in mlumr 0.2.2. It applies to Poisson and negative binomial rows and to
  binary rows declared with `follow_up` beside counts. A population of
  several rows under `"patients"` needs `outcome_n` for every row, and
  `combine_data()` refuses it otherwise, naming the population; a
  population of one row needs no size. Only the population estimands read
  the choice: each row's likelihood still reads its events and its
  person-time. `naive()` and `stc()` read such a comparator as its directly
  standardized rate, `naive()` with the gamma interval of Fay and Feuer
  (1997). See "Fixes that change results of the previous release".

* Feature: `fitted_rate()` reports, for every observed arm of a count fit,
  the events the model expects in the arm's own patients and aggregate rows
  over the person-time they report, divided by that person-time, beside
  the arm's observed events, person-time, crude rate and the ratio of the
  two. It reads the likelihood's person-time only, so it does not change
  with `rate_row_weights`, and it is not a population estimand. It takes
  Poisson and negative binomial fits, binary data with `follow_up` fitted
  beside counts, both shapes of data, every intercept structure, rows given
  as strata, subgroup tables and imputed fits.

* Feature: `set_agd(family = "poisson")` validates and keeps `outcome_n`
  when given. It becomes the aggregate study size in `summary()` and
  `compare_populations()`, and `print()` shows N only when it is known (it
  showed the event count). The likelihood of a Poisson row does not read
  it; the population rates do under `rate_row_weights = "patients"`.

* Feature: `center` in `mlumr()` also accepts a finite numeric vector with
  one value per covariate: the profile to center at, read in the model's
  covariate order or, when named, by name. The fit records it, refits
  replay it, and with imputed data every imputation uses it. With
  `center = TRUE`, a count fit weighs each patient by its exposure (see
  "Fixes that change results of the previous release"), and a fit of two
  families weighs both sides by planned person-time.

## Ordered categorical outcomes

* Feature: `family = "ordered"` in `set_ipd()` and `set_agd()` declares an
  outcome of ordered categories, listed from the lowest in the new argument
  `categories`. The patients' outcome is one of the categories or an ordered
  factor; an aggregate row gives one count per category (`outcome_r`, one
  column each), with `NA` for a category it does not report separately, whose
  patients are counted in the reported category below. A row that reports a
  single dichotomy is thus an ordered row of two groups.
  `ordered_counts = "inclusive"` reads "at least" counts. `combine_data()`
  needs the same categories in every source, refuses a boundary between
  categories that no source reports, and always gives data of the second shape,
  also for two treatments. `set_strata()` and the subgroup tables of
  `subgroup_method = "primary"` take ordered rows; the tables and the overall
  row of an arm must agree on the patients of every group of categories that
  all its rows report.

* Feature: `mlumr()` fits these data with the cumulative link model
  `P(Y > k) = F(eta - c_k)`, under the logit, probit or complementary log-log
  link, for every choice of `intercepts`, `model`, `relax` and `slope_class`
  and for multiply imputed data. `cutpoints` gives every intercept one set of
  cut points (`"shared"`, the default) or each treatment its own
  (`"treatment"`); intercepts and cut points that no reported boundary ties
  down are refused before sampling. `prior_aux` is the prior of the gaps
  between successive cut points, by default a flat Dirichlet on the shares of
  the categories above the first at a reference intercept, and an intercept
  prior left at its default is centered for the number of categories, with a
  width chosen for each link. The model is one new Stan program,
  `mlumr_ordered.stan`. The functions that read a fit take an ordered one;
  `bayes_R2()`, `loo_R2()`, `loo_predictive_metric()` and `fitted_rate()`
  refuse it, because the categories have no numeric values.
  `prior_sensitivity()` sweeps the prior of the gaps with the new argument
  `prior_aux_scales`, as independent half-normal gaps, since the default prior
  has no scale.

* Feature: `predict()`, `marginal_effects()`, `conditional_effects()`,
  `conditional_predict()`, `posterior_ranks()` and `posterior_rank_probs()`
  read ordered fits. `predict()` gives the probability of each category
  (`type = "response"`), of at least each category (`"cumulative"`), its link
  (`"link"`), or the mean of given `scores` (`"score"`). `marginal_effects()`
  gives the log odds ratio, risk difference and risk ratio at each cut, the
  difference of each category's probability (`"rd_category"`) and, with
  `scores`, the difference of mean scores (`"md_score"`), in the columns of the
  benchmark tables. `conditional_effects()` gives the shift on the link scale.
  The rank functions need `cut` or `scores`, unless the order cannot depend on
  the cut. Calibration to an external baseline is refused.

* Feature: `check_identification()` takes ordered data and fits, and `mlumr()`
  judges their slopes by the same rule, on the boundaries each row reports. A
  row that reports one boundary alone in its intercept does not identify a
  slope, and a slope that rests on the shape of the category counts only is
  reported as not established. The new argument `cutpoints` gives the cut
  points of the planned fit, and the result lists the studies that report each
  boundary.

* Feature: `check_row_fit()` compares each ordered aggregate row with the fit:
  the observed and fitted count of each reported group with a predictive
  interval, a residual at each reported boundary, and the probabilities the fit
  extrapolates at boundaries the row merges. It flags a row whose category
  pattern the shared cut points do not reproduce, and `check_diagnostics()`
  names flagged rows. An unflagged row does not show that the cut points are
  shared.

* Feature: `naive()` and `stc()` take ordered data. At each cut ("at least" a
  category) they report the log odds ratio, risk difference and risk ratio of
  the dichotomy at that cut, and for each category the difference of its
  probabilities, in the new columns `cut` and `category`, with one covariance
  of every row. `naive()` adds the shift of one cumulative link model with cut
  points shared by the arms, under logit the log of the common odds ratio.
  `stc()` fits a cumulative link regression to each arm with patient-level
  data and standardizes it at every cut. A cut or category that some row of an
  arm does not report is `NA`, with a note.

## Likelihoods of binary aggregate rows

* Feature: `mlumr()` gains `agd_likelihood`, the likelihood of binary
  aggregate rows. The default, `NULL`, is the binomial at the averaged
  event probability, as before. `"binomial2"` is the two-parameter binomial
  of multinma, which matches the mean and variance of the events when the
  patients' event probabilities differ with their covariates; it is not a
  normalized distribution, and `mlumr()` warns for rows with fewer than 5
  non-events whose probabilities can differ. `"binomial_moments"` is a
  normalized two-moment count model, and `"binomial_exact"` the exact
  Poisson binomial of a row given as strata. `print()` and
  `prior_summary()` name the likelihood a fit used, and refits replay it.

* Feature: `set_strata()` gives an aggregate row as strata with whole
  counts: the row's integration points become the strata, weighted by
  their counts, in the fit, its estimands and `naive()` and `stc()`. It
  takes binomial, count and normal rows. A stratified normal row's
  reported standard error stays the standard deviation of its mean.

* Feature: `check_binomial2()` reports the draws in which the two-parameter
  binomial loses probability or the moment model sits at its floor;
  `check_diagnostics()`, `summary()` and `compare_models()` use it.

## Subgroup tables and the joint law

* Feature: `set_agd()` declares the one-way subgroup tables an aggregate arm
  reports beside its overall row, through `subgroup` (each row's condition
  on one covariate: `== 0` or `== 1` for a binary covariate, a cut or a band
  for a continuous one, levels or cuts for an ordered one),
  `subgroup_table`, `subgroup_primary` and `subgroup_tolerance`. Each table
  must partition its arm, and its totals must agree with the overall row;
  overlaps, gaps and disagreeing totals are refused by row and reason.
  Fitting every row would count each patient once per table, so the
  likelihood fits one table per arm, the only one or the one
  `subgroup_primary` names; the other rows are kept in `agd$subgroups` and
  named in prints and messages. `add_integration()` draws each fitted row
  from the arm's Gaussian copula given its condition, and warns when a
  condition's probability departs from the row's share of patients by more
  than three binomial standard errors. Survival aggregate data,
  `set_strata()` on such an arm and `agd_likelihood = "binomial_exact"`
  are refused with tables.

* Feature: `subgroup_categorical` in `set_agd()` names the categorical
  covariates by whose levels a subgroup table splits, with conditions on one
  level or a set of levels. The covariate is declared with `categorical()` in
  `add_integration()`, and the rows are drawn at the levels they hold. Such a
  table can identify the slopes of the levels, which an overall row cannot.

* Feature: `set_agd(subgroup_method = "joint")` fits two complete subgroup
  tables of one cohort of binary outcomes together, by the exact law of the
  cohort's reported event margins given its reported patient margins. One table
  has two rows; the other may have more, bands of a covariate or the levels of
  a categorical group named in `subgroup_categorical`. The cells of the two
  splits are built at `add_integration()` from the latent correlation of the
  two covariates, which must be estimated from patient-level data or supplied
  in `cor`. When the correlation was estimated, `mlumr()` fits at three nodes
  of a Gauss-Hermite rule for its Fisher z and pools the draws, so the
  posterior carries the estimate's sampling error; the node fits are kept in
  `fit$joint_pool`. WAIC, DIC, moment matching and power-scaling are refused
  for such a fit, and the functions that summarize it combine the nodes at
  the weights of the rule. `print()` and
  `summary()` state the correlation used, its source and whether its
  uncertainty is in the posterior, and `add_integration()` stores and prints
  the standard error of an estimated latent correlation.
  `check_identification()` reads each cohort as one expected margin profile per
  free row of each table and one for the arm, and returns a `joint` element
  with the rank of the cell design. `compare_models()` refuses to compare a fit
  that reads an arm by the joint law with one that reads it by a table or by
  its overall row. `naive()` reads the arm's overall row; `stc()` standardizes
  over the arm's reported cohort, at the same three nodes when the correlation
  was estimated. `check_integration()` judges each of the arm's cells: its
  points against the law they are drawn from and against twice the points, the
  cell probabilities against the declared margins, and the reported shares
  against the cell probabilities, at each node of an estimated correlation (new
  element `cells`). `mlumr()` warns when a large cohort makes the law slow to
  compute.

* Feature: A table of a nominal group in such an arm is read under the
  independence that `categorical(ordered = FALSE)` declares, which the
  published margins cannot check; `print()` and `summary()` say so.
  `nominal_independence()` of the fit gives, for each such arm, the largest
  first-order movement of each marginal effect, in posterior SDs, over
  associations between the two tables whose pairwise odds ratios are at most 2,
  and `mlumr()` and `check_diagnostics()` name the arms whose movement is above
  0.5.

## Multiply imputed covariates

* Feature: `imputations()` collects multiply imputed patient-level data
  sets (data frames, a list of them, or a `mids` object from mice, which
  `set_ipd()` also takes directly). Every step then runs once per
  imputation: `set_ipd()` refuses imputations that differ in their number
  of rows or in any column it reads other than the covariates, or that
  leave a covariate missing; `add_integration()` builds each imputation's
  points from the correlation of its own completed data (a supplied `cor`
  is the same for all); and `mlumr()` fits each with the same arguments and
  seed and returns an `mlumr_mi_fit`. `marginal_effects()`,
  `conditional_effects()`, `predict()` and `conditional_predict()`
  summarize the mixed draws (Zhou and Reiter 2010), with the variance of the
  per-imputation posterior means (`between_var`) and its share of the
  variance of the mixed draws (`between_share`); the rank functions stack
  the ranks of the imputations. `summary()` mixes the parameters whose
  meaning does not depend on the data and reports the intercepts per
  imputation when the centers differ;
  `check_diagnostics()`, `prior_summary()` and `print()` report each
  imputation. The information criteria, `compare_models()`, R squared and
  the sensitivity functions refuse imputed fits by name. `mlumr()` warns
  with fewer than 100 imputations, the number Zhou and Reiter found
  reliable. One imputation is ordinary data. See `?imputations`.

* Feature: `naive()` and `stc()` take multiply imputed data: each is computed
  in every imputation with the same arguments and pooled by Rubin's rules,
  with the total variance `W + (1 + 1/m) B` and a t interval on Rubin's
  degrees of freedom. An interval that is not a Wald interval and differs
  between imputations is `NA`; a number without a standard error, such as a
  dispersion, is averaged. `$mi$pooled` holds the pooling table and
  `$imputations` the results of the imputations. For data of more than two
  treatments or studies each row of the table is pooled on the scale of its
  covariance, with its own degrees of freedom, and `vcov` holds the joint
  covariance.

## Diagnostics and model comparison

* Feature: `calculate_loo()`, `calculate_waic()` and `compare_models()` take
  `unit` in place of `survival_unit`, for every family: `"observation"` (the
  default, as before), `"arm"` (the aggregate terms of each arm summed into one
  unit) or `"aggregate"` (all of them summed into one unit); the index patients
  stay one unit each. `"study"` holds out one study at a time. For
  two-treatment data whose sources give a `study` column with several studies,
  the held-out study is predicted from the others of its source, which share
  its intercept. For data with more than two treatments or studies it holds out
  each study's patients and rows as one unit, under treatment or hierarchical
  intercepts with two or more studies of every treatment. Under hierarchical
  intercepts each study's intercepts are integrated, per draw and arm, over the
  between-study distribution by an adaptive Gauss-Hermite rule evaluated with
  the fit's own Stan program, so each study's term is the predictive density of
  its data as a new study; every draw and arm is checked against a second rule
  and, where the likelihood is not concave in the intercept, by a scan for
  further modes, and an arm that fails is integrated by a composite rule or
  refused by study. `survival_unit` still works with a deprecation warning.

* Feature: `calculate_loo()` and `compare_models()` take `moment_match`. With
  `TRUE`, or a list of settings (`k_threshold`, `max_iters`, `split`, `cov`,
  and `refit` with its controls), each unit whose Pareto k is above the
  threshold, `min(0.5, 1 - 1 / log10(S))` by default, is matched by implicitly
  adaptive importance sampling (Paananen et al. 2021), on every unit and for
  every family. The log density and the pointwise log likelihood at the moved
  draws come from the fit's own Stan program, bound to the data stored on the
  fit, so it works for fits from either engine and for fits read back from
  disk; a fit the installed program does not reproduce is refused by name. A
  Pareto k at or below the threshold after matching shows that the weights of
  the moved draws can be smoothed, not that the moved draws cover the posterior
  without the unit, so no matched unit is called reliable: each has a `status`,
  `"matched"`, `"high k"`, `"sole informer"` or `"refitted"`. A sole informer
  is a unit whose removal takes away every likelihood term of some parameter
  (an intercept, a slope, a baseline shape group, a study effect, a
  residual SD or a dispersion), so that the parameter's leave-one-out posterior
  is its prior, which the moved draws never reach. The `moment_match` table has
  one row per matched unit, with its status, its k before and after matching,
  why matching stopped, the parameters it alone informs and four indicators of
  how far its draws moved. The message names the units still above the
  threshold; the message and `print()` give the counts by status and name the
  sole informers with the parameters they alone inform and the remedies. A
  matched unit's Monte Carlo SE is `NA`.
  `moment_match = list(refit = "flagged")`, or unit numbers, samples the fit's
  own program on its stored data without the unit's likelihood terms and with
  everything else kept, and replaces the unit's estimate when the refit's
  chains and its estimate pass their checks; a refit with divergent transitions
  is declined, and `refit_adapt_delta` (by default the fit's `adapt_delta`)
  lets it sample with a smaller step. `compare_models()` prints each model's
  units by status and names the units matched in one fit and not in the other.

* Feature: `bayes_R2()` and `loo_R2()` report how much of the variation in the
  patients' outcomes a binary, continuous or count fit explains. The Bayesian R
  squared is, per draw, the variance of the patients' fitted means over that
  variance plus the residual variance the model implies. The leave-one-out R
  squared uses the PSIS leave-one-out means and a Bayesian bootstrap over the
  patients, with the mean squared error as the numerator; `seed` (default 2026)
  fixes the bootstrap without changing the global random number stream, and it
  warns on a high Pareto k of a leave-one-out mean. Both leave out the
  aggregate rows and say so; survival and ordered fits are refused.

* Feature: `loo_predictive_metric()` of the loo package takes fits: the mean
  absolute error, root mean squared error or mean squared error of the
  patients' outcomes against their PSIS leave-one-out predicted means, or for
  binary outcomes the accuracy or balanced accuracy.

* Feature: `compare_models()` checks, for every criterion, that the fits
  score the same units: each pointwise term must hold the same outcome
  inputs (outcomes, aggregate summaries and their sizes, exposures or
  standard errors, survival times and event indicators), the same study
  and treatment, and the same patient covariates, aggregate covariate
  summaries, subgroup margins and strata where both fits hold them; for
  LOO and WAIC each unit must hold the terms of one unit of the other.
  Every pair is compared, and a difference stops the comparison, naming
  the fields and the two models, never their values. Fits of the same rows
  in another order are matched with a message, and their LOO and WAIC
  units are paired by what they hold. An input only some likelihoods read
  is compared only when both fits read it, so a negative binomial fit
  still ranks against a Poisson fit of the same counts; fits that read the
  same data as different observations, such as 0 and 1 outcomes as binary
  and as continuous, are refused. It ranks fits of one data set across
  covariates, priors, links, slope models and intercept modes, and the
  plain, moment and exact readings of binary rows with a note; it refuses
  a two-treatment fit beside a fit of the second shape, a fit with
  `agd_likelihood = "binomial2"` beside a binomial fit, and `mlumr_dic`
  objects, which do not record the data they scored.

* Feature: PSIS-LOO is refused for a fit whose binary aggregate rows are read
  with `agd_likelihood = "binomial2"` or `"binomial_moments"`, whose likelihood
  can be zero on part of the posterior without the row; WAIC warns for such
  fits. `moment_match = list(refit = "flagged")`, or unit numbers, scores every
  unit that holds such a row by sampling the posterior without it, once per
  unit. Under hierarchical intercepts DIC is the conditional DIC on the
  realized intercepts, described as such.

* Improvement: Both engines report the same convergence quantities: the
  rank-normalized split Rhat (`Rhat`), the bulk ESS (`n_eff`) and the tail
  ESS (`ess_tail`), from the draws laid out as iterations by chains.

* Improvement: `calculate_loo()` and `calculate_waic()` no longer attach the
  `yhash` attribute, which held the scored outcomes (or survival times and
  event indicators). `loo::loo_compare()` on mlumr objects therefore gets
  no check from mlumr that two objects score the same data;
  `compare_models()` checks that on the fits.

* Improvement: Under the cmdstanr engine, `mlumr()` asks CmdStan for 18
  significant digits (`sig_figs = 18`) when the installed cmdstanr accepts
  the argument. mlumr reads the draws back from CmdStan's output files,
  which by default round them to 6 significant digits (8 since CmdStan
  2.37), so a quantity computed in R from the stored draws differed from
  the same quantity reported by the Stan program by more than rounding
  error. The draws now keep the precision the rstan engine gives them. The
  output files are larger and take longer to read; pass `sig_figs` to
  `mlumr()` to write fewer digits.

## Benchmarks: `naive()` and `stc()`

* Feature: `naive()` and `stc()` take data with more than two treatments or
  studies, in every family, and return a table whose rows, labels, effect
  scales and pooling match `marginal_effects()` for a fit of the same
  data. `naive()` contrasts the crude arm outcomes, each arm in its own
  population; for survival data it fits one Cox model with the arm as a
  factor, or a piecewise-constant baseline for left- or interval-censored
  times, and gains `rmst_horizon`; the restricted mean of an arm with nobody
  at risk for part of the time before the horizon is `NA`, with a warning.
  `stc()` fits the outcome model to every
  arm with patient-level data (for survival each arm on its own, or each
  pair of arms with one shape under `aux_by = "none"`) and standardizes it
  to each named target population, with the new arguments `population`,
  `pool` and `weights`. The covariance of all rows is returned (`NA` between a
  piecewise-constant hazard ratio and the restricted means), and pooled
  standard errors use it.

* Feature: `stc(penalty = "firth")` fits the outcome model of binary patients
  by penalized likelihood, which gives a finite estimate where the outcomes are
  separated and the default refuses the fit. The intercept is estimated again
  after the penalized fit, so that a low risk is not drawn upward. The size of
  a separating coefficient then comes from the penalty and not from the data,
  and the printout says so. The default is unchanged.

* Feature: `naive()` and `stc()` take every survival model and censoring
  pattern `mlumr()` fits. `stc()` fits `distribution = "mspline"` and
  `"pexp"` with the baseline hazards of `mlumr()` (new arguments `n_knots`
  and `knots`), by maximum likelihood with the random-walk smoothing of the
  Bayesian model as a penalty, chosen again in every bootstrap resample. It
  takes delayed entry and left- and interval-censored times, and `aux_by`
  and `mspline_degree` with the meanings they have in `mlumr()`:
  `aux_by = "none"` fits one baseline shape shared by both arms, the
  counterpart of `mlumr(model = "spfa", aux_by = "none")`. `naive()` takes
  left- and interval-censored times, fitting the same proportional-hazards
  comparison with a piecewise-constant baseline because the Cox partial
  likelihood needs exact event times; `$method` (`"cox"` or `"pexp"`) and
  the print say which. The median of an interval-censored arm comes from
  the Turnbull estimate; when it is the midpoint of an interval, the result
  holds the interval as `median_interval` and the print says that the data
  are compatible with any median in it.

* Breaking: `stc()` on survival data with more than one study in the index
  data or in the comparator data stops under the default
  `aux_by = ".study"`, as `mlumr()` does, and points to `aux_by = "none"`.
  Such calls used to pool the studies of each source into one baseline per
  arm without saying so.

* Feature: `naive()` and `stc()` read rows given as strata, and the
  aggregate rows of a count population as `rate_row_weights` declares
  them.

* Improvement: The warnings of each outcome model name the arm, and the
  table of effect measures that `naive()` and `stc()` print sizes its label
  column to the longest label. The scale notes of `?stc` and `?naive` say
  that under the logit link `exp(result$estimate)` is the odds ratio and
  `exp(result$log_rr)` the risk ratio.

## Priors

* Feature: `autoscale` in `prior_normal()` and `prior_student_t()` also takes
  `"scale"` and `"standardized"`, which state what is rescaled. With
  `k = 1 / sd(x)`, or `sd(y) / sd(x)` under the normal identity link,
  `"scale"` keeps `mean` as written and uses the scale `k * sd`: a prior
  whose mean is an effect per original unit, with a data-dependent width.
  `"standardized"` uses the location `k * mean` and the scale `k * sd`: a
  prior on the effect per SD of the covariate. `TRUE` means
  `"standardized"`, as in 0.2.2, and with a zero mean the modes agree. A fit
  with a bare `autoscale = TRUE` and a nonzero mean in `prior_beta` or
  `prior_beta_comparator` warns once, listing the location used and the
  location `"scale"` would give. `prior_summary()` shows each coefficient's
  mode, and refits replay it.

* Feature: Names in a `prior_beta` or `prior_beta_comparator` list identify
  covariates. Once any element is named, every covariate must be named
  exactly once; unknown, missing, duplicated and unnamed elements are
  refused with the model's covariates listed. A list named in another order
  than the covariates is honored, with a warning that shows the
  reassignment. See "Fixes that change results of the previous release".

* Feature: `prior_sensitivity()` sweeps `prior_trt` and `prior_het` under
  hierarchical intercepts (new `prior_trt_scales` and `prior_het_scales`),
  and `prior_sensitivity()` and `integration_sensitivity()` take
  `estimand`, a list of `marginal_effects()` arguments by their full names,
  checked on the fit before any refit.

* Feature: Fits work with the priorsense package:
  `priorsense::powerscale_sensitivity(fit)` and its companions scale the whole
  prior or, with `prior_selection`, one component of it, without a refit. The
  Stan programs store the log prior density of every draw, `lprior`, and its
  components, `lprior_parts`, up to constants that are the same for all draws.

* Feature: `prior_lognormal()` and `prior_log_student_t()` are priors for
  positive parameters: standard deviations, dispersions, survival shapes and
  smoothing SDs. `prior_flat()` is a flat prior for intercepts, treatment
  differences and slopes; it is refused where the data are not shown to make
  the posterior proper.

## Integration and population comparison

* Feature: `add_integration()` builds the points of each aggregate row from
  one complete block of the Sobol sequence, the origin included, with each
  coordinate at the center of its bin and the generator's dimensions
  assigned to the covariates in the order of their names, so the points do
  not depend on the order in which the covariates are listed. After the
  copula, every column is read at the midpoint quantiles of its margin in
  the order of its latent ranks: a binary prevalence and every cumulative
  probability of a count are within `1 / (2 n_int)` of the declaration, a
  continuous margin sits at the midpoints of its law, and only the pairing
  of the columns comes from the copula. Rows of subgroup tables and cells
  of joint arms start from the same block. The new argument `construction`
  is `"ranked"` (the default) or `"legacy"`, the construction of 0.2.2.
  `n_int` now defaults to 256 for binomial, normal and count data and to
  64 for survival data, whose cost grows fastest with the points;
  `?add_integration` gives the accuracy behind both. `add_integration()`
  warns when the points of a margin miss its declared distribution by more
  than a budget (a prevalence or a cumulative probability by more than
  `1 / (2 n_int)`, a mean by more than 0.01 SD, an SD by more than 0.02
  SD), with the remedies of more points or a scale on which the margin's
  tail is not heavy, and separately when a declared distribution disagrees
  with the summaries its row reports. The stored specification records the
  construction, its version and the order of the covariates, and holds the
  value of every `distr()` argument that reads no column of the data in
  place of the environment it was written in, so the points rebuilt from a
  fit saved and loaded in a new session are the same. See "Fixes that
  change results of the previous release".

* Improvement: `check_integration()` judges the points against the declared
  distributions, and the declared distributions against the summaries each row
  reports, by the budgets of the warnings of `add_integration()` and a budget
  of 0.02 for a correlation, and compares the points with those built at twice
  `n_int` under the same construction. `marginals` gains `mean_declared`,
  `sd_declared`, `grid_error`, `declaration_error` and `resolution_error`, in
  units of the budget (the printed resolution line leaves out binary and
  categorical margins, whose masses the ranked construction holds at every
  `n_int`), and `verdict` gains `declaration`. Under the ranked construction
  the doubled grid is a new block of the sequence, not a superset of the
  current one.

* Feature: `check_integration()` and `unnest_integration()` take data of more
  than two treatments or studies. `check_integration()` judges each aggregate
  row under its own study's stored specification, by the budgets used for
  two-treatment data, and returns `study` and `treatment` beside `agd_row` and
  a `rows` table with one verdict per row; the overall verdict is that of the
  worst row. The distributions and the copula settings come from the stored
  specifications and are refused as arguments; `cor` takes one matrix or a list
  named by study. `unnest_integration()` keys each row by `.study` and `.trt`.

* Feature: `check_resolution()` asks whether more integration points would
  move what a fit reports. It rebuilds the fit's data at twice the points
  (`factor`) under the stored construction, evaluates the fit's Stan program
  on both at every stored draw, reweights the draws by the Pareto-smoothed
  ratio, and reads the marginal effects and predictions on the finer points.
  For each it reports the shift in posterior SDs with its Monte Carlo error,
  split into the move of the estimand's own integral and the move of the
  posterior, and a verdict: within tolerance (by default 0.05 posterior SD),
  beyond it, or not assessed, with the reason, as where the finer points allow
  parameters the fitted ones exclude. `refit = TRUE` refits at more
  points until the verdict is within tolerance or `max_n_int` is reached. Fits
  to imputed data and fits pooled over an estimated latent correlation are
  checked part by part.

* Feature: `categorical()` declares the indicator covariates of one
  categorical variable as one group in `add_integration()`, beside the
  `distr()` calls, so that every integration point holds exactly one level.
  Declared one by one, two indicators can be 1 at the same point, and more
  points do not remove this. An ordered group (the default) is one latent
  score cut at its cumulative probabilities and correlated with the other
  covariates on that score; a nominal group (`ordered = FALSE`) is drawn
  independently of them. The reference level takes the remainder of the listed
  probabilities. The indicators must be exclusive in every patient row, and
  `add_integration()` suggests the declaration for binary covariates that
  share a name stem and are never 1 together. The legacy construction and maps
  refuse a group.

* Feature: `nominal_independence()` measures, in the patient-level data, the
  association with the other covariates that a nominal group is integrated
  without: a table or rank statistic per pair, summed over the patient-level
  studies, with a permutation null distribution (exact, simulated or its
  chi-square limit), Holm-adjusted p values and an effect size.
  `add_integration()` and `check_integration()` run it and warn when an
  adjusted p value is at or below 0.01.

* Feature: `add_integration()` maps covariate correlations to the Gaussian
  copula exactly. The correlation of a pair with a binary or discrete member
  depends on both margins, and the default `cor_mapping = "exact"` inverts
  it at the margins of the population in which it was observed: the
  observed frequencies of the patient-level data with `cor = NULL`, or the
  `distr()` calls of the new `cor_margins` for a supplied `cor`. Several
  patient-level studies are pooled by pair after the inversion. Two
  continuous covariates keep the maps they had. A supplied `cor` with a
  nonzero correlation of a binary or discrete covariate needs
  `cor_margins`, and `cor_adjust = "none"` needs a supplied `cor`. An
  estimate at a bound of what a Gaussian copula can reach (an empty cell of
  a table of two binaries), a supplied target at or outside that range, and
  a latent matrix that is not positive definite are errors that name the
  pair. The new `cor_repair = "regularize"` estimates a pair of two discrete
  covariates at a bound from its table with one half added to every cell
  and replaces a matrix that is not positive definite by the nearest
  correlation matrix, each with a warning and a record in the stored
  specification. The warning that a nonbinary discrete margin is treated as
  continuous is gone under the exact maps. `check_integration()` compares
  each row with the correlation the latent matrix implies at that row's own
  margins (new columns `cor_latent` and `cor_implied`). See "Fixes that
  change results of the previous release".

* Feature: `integration_sensitivity()` refits an `mlumr()` fit with the
  integration points rebuilt under other correlations of the covariates, and
  tabulates the marginal treatment effects per scenario in the columns of
  `prior_sensitivity()`, the original correlation first. A scenario is one
  matrix for every aggregate study or a list of matrices named by study
  (`cor`), or a multiplier of the off-diagonal elements of each study's own
  correlation (`cor_scale`, by default 0 and 0.5). Each study keeps its
  margins, scenarios are mapped at the stored source margins, and every refit
  uses the original fit's priors, settings and seed. Before any refit, the
  original scenario is rebuilt and must reproduce the stored points, and the
  stored specification must cover every aggregate row exactly once. Only the
  studies a scenario names are rebuilt, and rows given as strata are kept. A
  scenario whose points equal those of an earlier one, as can happen at a
  small `n_int`, is named in a message. The `correlations` attribute gives, by
  scenario and drawn aggregate row, the requested, latent, implied and
  realized correlation of every pair of covariates.

* Feature: `compare_populations()` measures, before any fit, how similar the
  covariate distributions of every pair of studies are. With
  `method = "propensity"` (the default) it fits a logistic regression of
  the study on the covariates, with each study's masses summing to one so
  that the model depends on the two distributions only, and reports the
  overlap effective sample size as a percentage of the pair's patients
  (100 for identical populations) with the c-statistic of the model.
  `method = "euclidean"` reports the distance between the covariate means
  standardized by a pooled SD; `"mahalanobis"` the distance in the metric
  of the pooled within-study covariance; `"energy"` the normalized energy
  distance between the whole standardized distributions, the one measure
  that sees differences in spread and correlation at equal means; and
  `"smd"` the standardized mean difference of every covariate. The SMDs
  and the Euclidean distance read an aggregate study's declared `distr()`
  margins; the integration points enter only the Mahalanobis correlations,
  the energy distance and the overlap, so the percentage depends on
  `n_int` only through how well the points follow the declared
  distributions. The columns `n1` and `n2` are the study sizes; the
  percentage is `NA`, with a note, when a size is unknown, and completely
  separated samples are reported as 0 percent with a warning. `covariates`
  restricts the comparison to a subset, and `plot()` draws the pairs as a
  heat map, or the SMDs as a Love plot. Patient-level studies, aggregate
  studies, subgroup tables and joint arms of either shape of data are
  taken.

* Feature: `qgent()` and `qlogt()` are quantile functions for covariates with
  heavier tails than the normal, for use in `distr()` with
  `add_integration()`. `qgent(p, df, location, scale)` is the generalized
  (location-scale) Student t, `location + scale * qt(p, df)`, and also
  takes the `mean` and `sd` a baseline table reports (for `df` above 2).
  `qlogt(p, df, location, scale)` is the log Student t,
  `exp(location + scale * qt(p, df))`, for a positive, right-skewed
  covariate. Both take `lower.tail` and `log.p`. See `?StudentT`.

* Improvement: `add_integration()` reads every margin on its lower tail.
  See "Fixes that change results of the previous release".

## Fixes that change results of the previous release

* Breaking: The 0.2.2 points of an aggregate row took the Sobol points as
  the generator gives them, without the origin, so each coordinate sat off
  the centers of its bins (at 64 points the first coordinate has mean
  0.4926), and the margins of the points departed from their declarations.
  Under the default `construction = "ranked"` and the new default `n_int`
  (256 for binomial, normal and count data; 64 for survival data, as
  before), the points of every aggregate row change, and with them the
  estimates of every fit with aggregate data, the measures of
  `compare_populations()` that read the points, and the rows of subgroup
  tables and joint arms. `add_integration(construction = "legacy",
  cor_mapping = "legacy", n_int = 64)` reproduces the 0.2.2 points exactly,
  except for a margin declared on the upper tail (see below). Data and
  fits integrated by 0.2.2 keep their stored points.

* Breaking: The 0.2.2 maps of a covariate-scale correlation to the Gaussian
  copula ignored the margins, so for a pair with a binary, ordered or count
  member the points did not realize the stated correlation, and a pair at a
  bound was clamped and a matrix that was not positive definite repaired
  silently. Under the exact maps, the default integration points, and so the
  estimates, change for data with such a covariate correlated with another
  covariate; the map of two continuous covariates is unchanged. A supplied
  `cor` with a nonzero correlation of a binary or discrete covariate now stops
  and asks for `cor_margins`, and an estimate or target at a bound, or a matrix
  that is not positive definite, is an error that names the pair.
  `cor_mapping = "legacy"` restores the 0.2.2 maps with their warnings and
  messages; with `construction = "legacy"` and `n_int = 64` it reproduces
  the 0.2.2 points exactly, except for a margin declared on the upper tail
  (next item).

* Fix: A margin declared with `lower.tail = FALSE`, or through a quantile
  function whose `lower.tail` defaults to `FALSE`, gave points whose correlation
  with every other covariate had the opposite sign to the one supplied or
  estimated (for example -0.598 against a supplied 0.6). `add_integration()` now
  reads such a margin on its lower tail, the same distribution, and refuses a
  quantile function that cannot be read so. With independent covariates the
  points move too, but only within the error of the quadrature. No option
  reproduces the 0.2.2 points of such a
  margin; data and fits integrated before keep their stored points.

* Breaking: Under the default `rate_row_weights = "patients"` the population
  rates of a comparator of several Poisson or negative binomial rows weigh each
  row by its patients rather than by its person-time, and such data need
  `outcome_n` for every row. The estimands move where the rows' patients are not
  in proportion to their person-time; the likelihood, and so the posterior of
  the parameters, is unchanged. `rate_row_weights = "exposure"` in `set_agd()`
  reproduces 0.2.2.

* Breaking: With `center = TRUE`, Poisson and negative binomial fits weigh each
  patient by its exposure when computing the covariate center, as each aggregate
  row is already weighted by its person-time. Each patient used to count once,
  so the center depended on the unit of time (120 patients of mean age 50 and an
  aggregate arm of 120 patients of mean age 70, each followed one year, centered
  at 60.00 in years and 68.46 in months; both now give 60.00). This moves
  `cov_center`, the reported intercepts, and the profile at which
  `prior_intercept` and a relaxed model's treatment differences apply; the
  marginal estimands change only through those priors. Centers are unchanged
  when every patient's exposure is 1 in the aggregate data's unit, and binomial,
  normal and survival centers are unchanged. To reproduce a 0.2.2 center, pass
  it as a numeric `center`: the `cov_center` of the 0.2.2 fit.

* Breaking: The default `rmst_horizon` of `mlumr()` and `stc()` is now the
  follow-up both arms observed, the smaller of the two arms' largest observed
  times, censored or not, for every survival `distribution` and `aux_by`. In
  0.2.2 only a flexible baseline stratified by study had this default, and every
  other fit integrated the restricted mean to the longer follow-up,
  extrapolating the shorter arm without a warning. With unequal follow-up, every
  survival `stc()` fit and every parametric or shared-baseline `mlumr()` fit
  therefore moves: its RMST estimates change, and so does the cumulative-hazard
  ratio at the horizon of `stc()`. In one example, a Weibull `stc()` with
  follow-up 12 and 24, the RMST difference moved from 0.253 to 0.261 with a
  shape per arm and from 0.268 to 0.103 with a shared shape. The horizon is part
  of the estimand, so `distribution` and `aux_by` no longer change the period
  over which survival is compared; all follow-up is still used for the fit. To
  reproduce a 0.2.2 result, pass its horizon as `rmst_horizon`:
  `old_fit$surv_controls$rmst_horizon` for `mlumr()`, or the `horizon` of the
  `stc()` result.

* Breaking: The marginal hazard ratio between arms of different baseline
  shapes has no default time. This concerns the default `aux_by = ".study"`
  with a Weibull, Gompertz, M-spline or piecewise exponential baseline, where
  the ratio changes with time and 0.2.2 reported it at the first prediction
  time (for the default grid, one fiftieth of the longest follow-up).
  `marginal_effects()` with `effect = "all"` now reports the RMST difference
  and ratio and the cumulative hazard ratio, and leaves the hazard ratio out
  with a message; `effect = "hr"` without `at_time` is an error. The number of
  0.2.2 is
  `marginal_effects(fit, effect = "hr", at_time = fit$pred_times[1])`.
  `print()` and `summary()` of such a fit no longer show `delta_index` and
  `delta_comparator`, the log hazard ratios at that time; the stored draws are
  unchanged. `prior_sensitivity()` of a survival fit summarizes each refit
  with `marginal_effects()` in place of those two parameters, and takes
  `estimand` to choose the effects;
  `estimand = list(effect = "hr", at_time = t)` gives the hazard ratio at a
  fitted time `t`. Between arms of one shape (`aux_by = "none"`, or an
  exponential distribution) the hazard ratio is still read at the start of
  follow-up.

* Fix: `stc(distribution = "mspline")` and `"pexp"` fit those baselines. They
  used to fit a Weibull in their place with a warning, so those estimates
  change.

* Fix: For a parametric `stc()` fit on right-censored data without delayed
  entry, the restricted mean survival times are now integrated by
  the package, as for every other survival fit, rather than taken from
  flexsurv's restricted mean, which falls toward zero at long horizons.
  Within the observed follow-up the two agree to within 2e-7 relative; the
  cumulative-hazard ratio is unchanged.

* Fix: The interval of `p_hat_index` from a binary `stc()` is formed on the
  logit of the risk, so it stays inside (0, 1); in 0.2.2 it was a Wald interval
  truncated to [0, 1], which could end at exactly 0 for a small risk (0.04082
  with SE 0.02096: 0 to 0.08191 before, 0.01468 to 0.10837 now). The risk and
  its standard error are unchanged, and a risk of exactly 0 or 1 keeps the
  truncated Wald interval.

* Fix: The Wald interval of a binomial risk difference in `naive()` and
  `stc()` is bounded to [-1, 1]. It could extend beyond.

* Fix: Names in a `prior_beta` or `prior_beta_comparator` list were ignored, so
  a list named in another order than the covariates put each prior on the wrong
  covariate. Such a list is now applied by name, with a warning; `unname()`
  keeps the positional reading of 0.2.2.

* Fix: Survival `conditional_predict()` ignored `type` and returned the
  survival probability for every type. It now honors `"survival"` (the
  default), `"hazard"` and `"cumhaz"`, and refuses any other type by name,
  pointing to `predict()` with a one-row `newdata`. The default output is
  unchanged.

* Fix: In gamma and generalized gamma survival fits, above a shape (or
  second shape) of 500 the package fell back to Stan's incomplete gamma
  functions, whose shape derivatives are wrong, and the gradient was `NaN`
  for times near the shape. The cap is removed. Log densities and
  generated quantities change at the rounding level up to a shape of 1e5.
  Warmup can pass through such shapes even when every saved draw stays
  below 500, so a seeded gamma or generalized gamma fit can give different
  draws from 0.2.2.

* Fix: The rstan engine now reports the
  rank-normalized split Rhat and the bulk and tail ESS, as the cmdstanr
  engine does, so the `Rhat` and `n_eff` of rstan fits and the warnings
  based on them change. Summaries stored in fits saved by 0.2.2 are not
  recomputed.

* Fix: A binary, continuous or count fit given `survival_unit = "arm"` or
  `"aggregate"` used to ignore it; it is now grouped.

* Breaking: `compare_models()` refuses fits that score different data, such as
  one outcome in grams and in milligrams, which 0.2.2 ranked by DIC, and refuses
  `mlumr_dic` objects. It also refuses fits whose rows differ in a covariate
  both use, in their study or treatment, or in an aggregate covariate summary,
  and with LOO or WAIC arms paired differently, all of which the 0.2.2 check on
  the outcomes accepted. Fits of the same rows in another order are matched
  row by row, with a message.

* Breaking: `combine_data()` refuses survival times of class `difftime` whose
  units differ between the sources, or that have a unit in one source only,
  and delayed entry is converted to the unit of `time`. The units used to be
  dropped, so times in days were combined with times in hours as if they were
  one unit.

* Breaking: `set_ipd()` and `set_agd()` refuse outcome arguments that the
  family does not read, such as `exposure` for a binary outcome. A missing
  value in such a column used to drop the patient without a message.

* Breaking: `mlumr()` refuses more fits whose posterior is improper, for which
  0.2.2 returned draws. In survival fits this happens when the locations fit
  tied or few event times exactly and no censored patient contradicts that
  fit: for the log-normal and the generalized gamma, and, under a Student t
  prior of the shape with few degrees of freedom, for the accelerated Weibull,
  the log-logistic and a proportional hazards Weibull with every event at time
  1. Other proportional hazards Weibull fits, and Gompertz and gamma fits, are
  refused if the intercept or the coefficients have such a prior as well. In
  normal fits under the log link it happens when zero outcomes leave the
  residual SD without a lower bound. A log-normal prior of the shape or of the
  residual SD (`prior_lognormal()`) gives a proper posterior.

* Fix: `calculate_loo()` gives no score for a unit without which the posterior
  is not shown to be proper, such as a patient without whom the coefficients
  fit the other normal outcomes exactly: the scores of that unit and the
  totals are `NA`, with a warning that names it. Importance sampling used to
  return a number for it. `calculate_waic()` warns.

* Fix: `stc()` could return a wrong estimate for binary data under the cloglog
  link, because `glm()` can report convergence far from the maximum of the
  likelihood in small samples. It happened in 5 of 1513 simulated samples of 60
  patients. The maximum is found now.

* Fix: The log hazard ratio of a survival `naive()` depended on the session's
  `options(contrasts = )`. Under `contr.sum` it had the wrong sign and half
  the size; under the default contrasts it is unchanged.

* Fix: `distr()` recognizes a quantile function by the function itself and not
  by its name. A function of your own called `qnorm` was taken for the normal
  one, a covariate on separate values that are not whole numbers, such as 0
  and 0.5, was mapped as a continuous one, and a function written over several
  lines stopped.

* Fix: A marginal cumulative hazard close to zero, as at early times, keeps its
  digits. It was read from a survival probability rounded near 1, so
  `predict(type = "cumhaz")` could give 0.

## Other fixes

* Fix: The gradient of a binary fit under the cloglog link was `NaN` where an
  event is certain, and that of a gamma or generalized gamma survival fit
  where the argument of the gamma function is close to the smallest double.
  Both are finite now, so a trajectory that visits such values goes on.

* Fix: `mlumr()` with the rstan engine takes data with one patient and
  survival fits with one prediction time, which stopped with a message about
  dimensions.

* Fix: Under delayed entry, `naive()` warns when nobody of an arm is at risk
  from time zero, because the median is then that of patients who survive to
  the first entry, and `geom_km()` starts such a curve at the first entry.

* Fix: Plots read quantile columns whose names have an exponent, such as
  `q1e-05`, and `mlumr_forest()` gives rows with the same label separate
  positions; they were drawn on top of each other.

* Fix: A covariate may be named `distribution`: a list of priors that names it
  is no longer read as one prior. `prior_summary()` prints significant digits,
  so a small scale no longer prints as 0.

* Fix: Under the cmdstanr engine, two fits of one Stan program started in
  the same minute from the same state of R's random number generator, as
  after `set.seed()`, no longer share their CmdStan output files. The later
  fit overwrote the files the earlier one reads, and removing either fit
  deleted the files of both, after which reading them failed with "File
  does not exist". Each run now has its own file names; pass
  `output_basename` to choose them.

* Fix: An `rmst_horizon` past an arm's follow-up warns, once per call, naming
  the arm and its follow-up, in `mlumr()` and `stc()` alike and for every
  baseline. `mlumr()` with a parametric baseline used to say nothing, and
  `stc()` compared a parametric horizon with the longer follow-up only. With a
  shared baseline the warning adds that the shorter arm borrows its tail from
  the longer one; past both arms it says that both curves extrapolate.
  `prior_sensitivity()` and `integration_sensitivity()` report it once per call
  rather than once per refit, and a flexible fit whose prediction times end
  within that horizon no longer warns about them a second time.

* Fix: Treatment and study labels are stored as character. A factor label
  printed as its integer code in `print()`, `summary()` and `predict()`,
  and numeric labels drew both arms as one curve in prediction plots. A
  factor level no row has is no longer a treatment.

* Fix: `NA`, empty and whitespace-only treatment or study labels are refused
  in `set_ipd()`, `set_agd()` and `set_agd_surv()`, naming the argument,
  the column and the rows. Patient rows with such labels used to be dropped
  by the complete-case filter. Labels are refused when distinct values print
  alike or differ only in surrounding white space.

* Fix: A column name that two columns of a data frame share is refused where
  the data functions, `newdata` and `weights` read it. The first of the two
  used to be taken without a message.

* Fix: A normal-family `stc()` under a log link starts its fit at the
  logarithm of the mean outcome with zero coefficients. It used the start
  `glm()` takes by default and stopped with "cannot find valid starting
  values" whenever an outcome was zero or negative, as for the 30 zeros
  among the 147 patients of `shoulder_ipd`. Only index data whose mean
  outcome is not positive are refused.

* Fix: The weak-identifiability warning of a two-treatment relaxed fit
  counted two aggregate rows on the same integration points as distinct
  when one held `-0` where the other held `0`. Under the normal identity
  link, `mlumr()` also warns, and `check_identification()` reports the
  comparator slopes as not identified, when the integration means of the
  rows span fewer directions than their declared means and fewer than the
  comparator needs, naming the merged rows. The fit's results are
  unchanged.

* Fix: `set_agd()` asks for `outcome_n` of normal rows where one study has
  several rows, and `mlumr()` where one population mixes several rows, so a
  frame of several single-row studies labeled by `study` is accepted.
  Two-treatment data still need sizes for several aggregate rows.

* Fix: A covariate named as a column the package writes for that kind of
  data (such as `.row` and `.count`) is refused, and a `cov_means` entry
  that is only the `_mean` or `_prop` suffix is refused.

* Fix: Columns of class `integer64` are read by their values, whether or not
  bit64 is loaded: as doubles in the data, in `newdata` and as pooling
  weights, where a value a double cannot hold exactly is refused, and as their
  digits where they label studies or treatments. In `newdata` they gave wrong
  predictions, and as study labels they dropped patients.

* Fix: A survival time requested after the last fitted prediction time, or
  before the first, in the `times` of a survival prediction, the `at_time`
  of a marginal hazard ratio or the time of a survival rank, is answered
  with the value at that last or first fitted time, which is not an
  extrapolation. It was reported by the message for a move to the nearest
  fitted time; it now raises one warning per call, of class
  `mlumr_time_outside_fit`, that names the times and asks for a refit with
  `pred_times` covering them. A move inside the fitted times stays a
  message.

* Fix: `check_diagnostics()`, `summary()` and `print()` no longer count the
  shapes a parametric survival fit holds at 1 (`aux_val` and `aux_val_cmp`
  under the exponential distributions, `aux2_val` and `aux2_val_cmp` under
  every distribution but the generalized gamma) among the quantities
  without a diagnostic. A quantity the model lets vary whose draws are all
  equal gets a warning that names it.

* Fix: cmdstanr 1.0.0 refuses to sample from a model whose executable
  another process rebuilt after the model was created, as when parallel
  workers build one program at once. `mlumr()` then creates the model again
  and samples again, up to three attempts in all.

* Improvement: When a model gets a new executable, those that cmdstanr compiled
  for its earlier sources or toolchains more than 90 days before are removed
  from mlumr's cache directory, which grew with every version until now.

## Changes to defaults and to stored objects

* Breaking: `fit$stanfit`, the engine's own object, names its variables as the
  Stan program does, for every family. For a binary, continuous or count outcome
  these are `mu[1]` and `mu[2]` for `mu_index` and `mu_comparator`, `beta[g, j]`
  for covariate `j` in slope group `g`, and `delta_beta[1, j]` for effect
  modification; treatment `t` standardized to population `p` (1 is the index, 2
  the comparator) is `p_pop[t, p]`, `log_p_pop[t, p]` and `log_q_pop[t, p]` for
  a binary outcome, `y_pop[t, p]` and `link_y_pop[t, p]` for a continuous one,
  and `rate_pop[t, p]` and `log_rate_pop[t, p]` for a count, with the effects in
  population `p` in `lor[p]`, `rd[p]` and `rr[p]` or `delta[p]`. For a survival
  outcome the curves are `surv_pop[t, p, k]`, `haz_pop[t, p, k]` and
  `cumhaz_pop[t, p, k]` at time `k`, the log hazard ratios `loghr[p, k]`, the
  shapes `aux_of_mu[t]` and `aux2_of_mu[t]`, and the spline coefficients
  `scoef_of_mu[t, j]`. Code that reads `fit$stanfit` by variable name needs
  these names. `fit$draws`, `fit$summary` and `fit$model_name` keep the names of
  0.2.2, and so does everything computed from them; rstan's `pars` and `include`
  take the names a fit stores, and also these. The reason is that the SPFA and
  relaxed models of each family are now one Stan program (`mlumr_binary.stan`,
  `mlumr_normal.stan`, `mlumr_poisson.stan`, `mlumr_survival.stan`,
  `mlumr_survival_mspline.stan`), which reads the layout from its data. A
  two-treatment fit runs the sampling statements of 0.2.2, so the consolidation
  alone does not change its draws under one seed; the changes listed under
  "Fixes that change results of the previous release" and the precision of
  cmdstanr draws do.

* Breaking: Seven defaults change results: `construction = "ranked"`, the
  default `n_int` (256 for binomial, normal and count data) and
  `cor_mapping = "exact"` in `add_integration()`,
  `rate_row_weights = "patients"` in `set_agd()`, the exposure-weighted center
  of count fits under `center = TRUE`, the default `rmst_horizon` of `mlumr()`
  and `stc()`, and the time of the marginal hazard ratio between arms of
  different baseline shapes, which must now be given. Each is described, with
  what reproduces 0.2.2, under "Fixes that change results of the previous
  release". Under the cmdstanr engine, the default `sig_figs = 18` changes the
  stored draws in their last digits (see "Diagnostics and model comparison").
  New arguments whose defaults keep the 0.2.2 behavior: `intercepts`,
  `agd_likelihood`, `subgroup_method = "primary"`, `unit = "observation"` and
  `moment_match = FALSE`.

* Improvement: After a fit with integration points, `mlumr()` says once that
  their resolution has not been checked and names `check_resolution()`, unless
  `verbose = FALSE`; `check_diagnostics()` says the same. No check is run.

* Fits saved by 0.2.2 with factor or numeric treatment columns print,
  predict and plot their labels instead of integer codes without a refit,
  and so do saved data and benchmark results; fitted values do not change.

* A two-treatment survival fit saved by 0.2.2 whose arms have different
  baseline shapes prints without `delta_index` and `delta_comparator`, as a
  new fit does; its draws still hold them.

* `prior_sensitivity()` refits a fit saved by 0.2.2 as it was fitted: its
  prior lists by position, `autoscale = TRUE` as `"standardized"`, its
  stored `rmst_horizon` (a default included), and the stored `cov_center` of
  a count fit as a numeric `center`; a count fit that stores no center is
  refitted under the current rule, with a warning. Data and fits made
  before `rate_row_weights` read as `"exposure"`.

* Data integrated by 0.2.2 store no integration specification:
  `integration_sensitivity()` refuses a fit of such data, and
  `compare_populations()` every method but `"propensity"` for such data with
  aggregate studies, with a message to rerun `add_integration()` (and
  `mlumr()`). Their integration points are kept wherever they are reused.

* `calculate_loo()` objects saved by 0.2.2, and those of `calculate_waic()`,
  carry the `yhash` attribute, which holds the scored outcomes (or the
  survival times and event indicators); remove it with
  `attr(x, "yhash") <- NULL` before sharing such an object.

* Moment matching and the study unit under hierarchical intercepts evaluate
  the fit's own Stan program, so they refuse a fit sampled from a program
  this version no longer installs, such as the ten programs of 0.2.2; refit
  such a fit with this version.

* Counts a rounding error away from a whole number are rounded when data are
  built. `naive()` and `stc()` read data saved by 0.2.2 as they were stored, so
  rebuild such data.

* The summaries stored in fits saved by 0.2.2 keep the convergence
  diagnostics they were saved with; they are not recomputed with the
  rank-normalized definitions.

## Documentation

* Improvement: The README is a concise overview of the package, and the help
  pages and vignettes describe fits of several treatments or studies, the
  separately declared margins of `add_integration()` (the indicator columns of
  one categorical variable can be 1 together at a point unless `categorical()`
  declares them), the construction of the points and the stored `distr()`
  specifications, and the shared default RMST horizon.

* Improvement: The articles analyze every study of their examples, with the
  control arms left out, in place of one patient-level and one aggregate arm.
  The binary article models PASI 75, 90 and 100 of nine psoriasis studies as
  one ordered outcome as well. New sections cover shape regression, aggregate
  data alone, slopes that are not identified together, two subgroup tables of
  one arm and the units of leave-one-out.

## Example data

* Feature: New example data hold several studies and treatments, with the
  control arms left out for illustration: `psoriasis_studies_ipd` and
  `psoriasis_studies_agd`; `ndmm_studies_ipd`, `ndmm_studies_agd` and
  `ndmm_studies_agd_covs` (both sets from multinma); `caries_studies_ipd` and
  `caries_studies_agd`, trials of fluoride toothpastes with a count outcome;
  and `pain_studies_ipd` and `pain_studies_agd`, trials of treatments of
  chronic low back pain with a continuous outcome. The patients of the last two
  sets are simulated from published summaries.

## Dependencies

* `MASS`, `mice`, `bit64` and `priorsense` added to Suggests.

# mlumr 0.2.2

* Feature: Survival models can aggregate tied comparator pseudo-individuals.
  Those with the same arm, status and times enter the likelihood as one row
  weighted by their number, so an evaluation of the log density costs less
  when the reconstructed data hold many tied times. The model and its
  posterior are unchanged, and LOO, WAIC and DIC still use one term per
  pseudo-individual. The `log_lik_agd` columns of `fit$draws` and
  `fit$stanfit` then hold one term per retained row: pass the fit to
  `calculate_loo()`, `calculate_waic()` or `calculate_dic()`, which expand
  them, rather than these columns to `loo::loo()`.

* Improvement: The `optimization` argument of `mlumr()` now selects the
  optimizations by name: `"all"` (the default), `"reuse"` (the predictor
  reuse of 0.2.1), `"tieagg"` (tie aggregation) or `"none"`. `TRUE` and `FALSE`
  are still accepted with their 0.2.1 meaning, `"reuse"` and `"none"`. The
  default therefore adds tie aggregation: for survival data with tied
  comparator times, the draws under one seed can differ from those of 0.2.1
  while agreeing in distribution, and `optimization = "reuse"` repeats the
  0.2.1 computation. `fit$model_controls$optimization` holds the name, and
  `prior_sensitivity()` replays it.

* Documentation: The article "Survival fits with and without optimization"
  reports a new run of its simulation study. It now times tie aggregation
  alone and together with predictor reuse, with comparator times exact,
  rounded to the day and rounded to the month, in addition to the complete
  fits.

# mlumr 0.2.1

* Improvement: The four survival models compute each comparator arm's linear
  predictor once per parameter evaluation instead of once per pseudo-individual.
  The statistical model and every pointwise log-likelihood are unchanged.
  Suggested by Tim Disher (@timdisher).
* Feature: New `mlumr()` argument `optimization` (default `TRUE`). `FALSE`
  disables the optimization above and repeats the order of computation of
  earlier releases, for benchmarking. It reproduces an earlier fit exactly
  only for distributions the two likelihood fixes below leave unchanged.
  `prior_sensitivity()` refits with the setting of the fit, and with `FALSE`
  for a fit made with an earlier release. The new article
  "Survival fits with and without optimization" reports a simulation study
  comparing the computation time of the two.
* Fix: A survival likelihood with a finite value could have a non-finite
  gradient. When one integration point's cumulative hazard exceeded the
  double range (a linear predictor above about 710 for the exponential,
  Weibull, Gompertz and M-spline baselines), its zero-weight term still
  produced `NaN` in the gradient, and the sampler treated the step as
  divergent. The log survival is now `-Inf` there without forming the
  overflowing exponential.
* Fix: Gradients of the gamma and generalized gamma likelihoods with respect
  to the shape were inexact. The continued fraction for the upper tail
  stopped one term after its value terminated at a whole-number shape, and
  below the tail the derivatives of Stan's `gamma_p()` and `gamma_q()` were
  off by up to 1 percent for the gamma and by far more for the generalized
  gamma at large shapes, where they could also be `NaN`. Both now agree with
  finite differences; below the tail that covers shapes up to 500, and larger
  shapes still use Stan's functions there. Log likelihood values change only
  in their last digits; NUTS was already sampling the correct posterior, less
  efficiently.
* Fix: `prior_sensitivity()` stops with an error when a refit has no draws for
  one of the two marginal effects, for example after `pars` and
  `include = FALSE` reached an rstan refit through `...`. It used to return a
  table that silently omitted that population.
* Documentation: `citation("mlumr")` gives standard references for the ML-UMR
  methodology, the software with its Zenodo DOI, and the two conference
  abstracts, each with a BibTeX key for use in manuscripts.

# mlumr 0.2.0

## Time-to-event outcomes

* Feature: New `"survival"` outcome family. `set_ipd()` accepts time-to-event
  data with right, left, interval and delayed-entry censoring through a
  `survival::Surv()` object or `time`/`status`/`entry_time` columns, and
  `set_agd_surv()` takes the comparator arm as reconstructed pseudo-IPD plus
  its covariate moments. `outcome` is not required for this family.
* Feature: Parametric and flexible baselines through the `distribution`
  argument of `mlumr()`: proportional hazards (`"exponential"`, `"weibull"`,
  `"gompertz"`), accelerated failure time (`"exponential-aft"`,
  `"weibull-aft"`, `"lognormal"`, `"loglogistic"`, `"gamma"`, `"gengamma"`)
  and flexible hazards (`"mspline"`, `"pexp"`) with a random-walk smoothing
  prior. `make_knots()` places spline knots; `knots` accepts a custom set.
* Feature: The baseline hazard is estimated per study by default
  (`aux_by = ".study"`), each stratum with its own knots over its own
  observed support, as `multinma::nma()` does. `aux_by = "none"` shares one
  baseline across studies.
* Feature: New priors `prior_aux`, `prior_aux2` (second generalized-gamma
  auxiliary) and `prior_smooth`, with `default_prior_aux()` and
  `default_prior_smooth()`.
* Feature: `predict()` on a survival fit returns `"survival"`, `"hazard"`,
  `"cumhaz"`, `"rmst"`, `"median"` and `"loghr"` curves. `times` picks
  evaluation times (snapped to the fitted grid, with a message when they
  move), `pred_times` sets the grid, `"median"` carries `p_not_reached`, and
  RMST rows carry their `horizon`. `conditional_effects()` and
  `conditional_predict()` give covariate-conditional versions.
* Feature: `marginal_effects()` reports survival effects on the natural scale:
  the hazard ratio (`HR`) for proportional-hazards fits, the time ratio (`TR`)
  for shared-shape AFT fits, the exponentiated contrast (`EXP_DELTA_ETA`)
  otherwise, plus the RMST difference (`RMSTD`) and ratio (`RMSTR`). Marginal
  hazard ratios carry an `at_time` column because they are time-varying and
  non-collapsible; `predict(type = "loghr")` gives the whole curve.
* Improvement: An effect a fit cannot supply is an error naming the
  alternative, not a substitution: `effect = "tr"` on a proportional-hazards
  fit, `effect = "hr"` on an AFT fit, and either on a relaxed or
  study-specific-shape AFT fit.
* Feature: Survival benchmarks. `naive()` returns the unadjusted Cox log
  hazard ratio and refuses a partial likelihood with no maximum or no
  convergence. `stc()` returns the RMST difference by parametric
  G-computation with `flexsurv`, with a bootstrap interval (`n_boot`,
  default 200) and an `rmst_horizon` argument.
* Feature: `survival_unit` on `calculate_loo()`, `calculate_waic()` and
  `compare_models()` chooses what one held-out unit is for the reconstructed
  comparator: `"observation"` (default, optimistic), `"arm"` or
  `"aggregate"`.
* Improvement: Coefficient rows in `summary()` are labeled by covariate name
  (`beta[age]`, `beta_index[age]`, `beta_comparator[age]`); the stored
  `variable` strings are unchanged.
* Fix: Interval- and left-censored likelihoods under delayed entry are
  evaluated in whichever of the difference, increment or quadrature forms
  keeps its digits, and the exponential, Weibull, Gompertz and log-logistic
  use closed forms. See `?mlumr`.
* Fix: `mlumr()` refuses an M-spline basis column that no subject was at risk
  under, judged over the merged `[entry, exit]` intervals of each study, and
  refuses a shared baseline (`aux_by = "none"`) whose studies never overlap
  on a spline column. See `?mlumr`.
* Improvement: `predict(type = "rmst")` and `predict(type = "median")` warn
  when the prediction grid is too coarse to trust and point at a finer
  `n_rmst_grid` or `pred_times`.
* Improvement: `?set_agd_surv` states that reconstruction uncertainty is not
  propagated and which population the covariate moments must describe under
  delayed entry.

## Transport to any target population

* Feature: A `newdata` argument on `marginal_effects()` and `predict()`
  standardizes effects and absolute predictions to an arbitrary target
  population by Bayesian g-computation, for every family. Standardizing to the
  index covariates reproduces `population = "index"` exactly. Survival RMST
  effects and absolute predictions transport; the marginal hazard ratio is
  reported for a target too, with its `at_time`.
* Improvement: `marginal_effects()` on a relaxed fit queried for the index
  population prints a one-line note with the marginal posterior variance
  change of `beta_comparator` per covariate, descriptive only. Silence it
  with `options(mlumr.quiet_relaxed_index = TRUE)`.

## Plotting

* Feature: `plot()` methods for `marginal_effects()` (forest),
  `predict()` (curves with credible bands, or point-intervals for scalar
  types) and `conditional_effects()` (effects by profile). Each forest draws
  the null its measure implies, uses a log axis for ratio measures, and reads
  its interval level from the result.
* Feature: `geom_km()` overlays the observed Kaplan-Meier curves on a model
  survival plot, colored by treatment, honoring delayed entry, one panel per
  population. It draws right-censored data only.
* Feature: `plot_prior_posterior()` overlays each named parameter's posterior
  on the prior the fit recorded for it.
* Feature: `mlumr_forest()` draws a forest from a plain data frame, for mixed
  comparisons such as `naive()`, `stc()` and both ML-UMR models on one axis;
  a single very wide interval is clipped with an arrow instead of squeezing
  the rest.
* Improvement: `marginal_effects()`, `predict()` and `conditional_effects()`
  return lightweight `data.frame` subclasses so the methods dispatch; data
  frame behavior is unchanged.

## Identification of the relaxed comparator coefficients

* Feature: `check_identification()` reports, before fitting, whether the
  aggregate subgroup rows can identify `beta_comparator` in
  `model = "relaxed"`: the row count against `K + 1`, and the balance,
  effective dimension and spread of the centered subgroup-mean matrix, with a
  descriptive-only label for nonlinear links.
* Feature: `prior_beta_comparator` argument to `mlumr()` sets a separate
  prior on `beta_comparator`, including a different family. Defaults to
  `prior_beta`; ignored for `model = "spfa"`; reported by `prior_summary()`
  and swept by `prior_sensitivity()`.
* Fix: The weak-identifiability warning no longer counts a duplicated
  `set_agd()` row as evidence; it triggers on the rank of the mean design
  under the identity link and on the number of distinct integration grids
  otherwise.

## Data preparation and integration

* Fix: `distr()` honors arguments passed by position. `distr(qnorm, 10, 2)`
  previously integrated a standard normal without any message. Positional
  and abbreviated arguments are now matched against the quantile function's
  formals at construction, and an argument matching nothing is an error.
* Feature: Moment-parameterized `qgamma()`/`pgamma()`/`dgamma()` and
  `qlogitnorm()`/`plogitnorm()`/`dlogitnorm()` accept `mean` and `sd`, so
  `distr(qgamma, mean = age_mean, sd = age_sd)` works as printed in a
  baseline table. Without those arguments they forward to `stats`. See
  `?GammaDist` and `?logitNormal`.
* Fix: `set_agd()` no longer rejects a valid binary covariate SD. The bound
  was the population SD `sqrt(p (1 - p))`; it is now the finite-sample
  maximum with a rounding allowance. See `?set_agd`.
* Improvement: `set_agd()` requires `outcome_n` when normal aggregate data
  have more than one row, and the multi-row comparator estimand for the
  normal family is the sample-size-weighted mean of the strata rather than
  an inverse-variance average. `naive()` and `stc()` use the same weights.
* Improvement: `set_ipd()` warns about a rank-deficient or nearly collinear
  covariate design and names the near-redundant covariates. Autoscaling of a
  covariate with no usable empirical scale falls back to the unscaled prior
  with a warning.
* Fix: `add_integration()` rejects `cor_adjust = "pearson"` with
  non-Gaussian margins, warns about a nonbinary discrete margin (count or
  ordered category) that the copula correction does not cover, and warns when
  a supplied `distr()` grossly contradicts the declared `set_agd()` moments.
* Improvement: `check_integration()` compares realized and target correlations
  on the same method (Pearson or Spearman), reports fidelity of each grid
  margin to the declared mean and SD, lists which correlation pairs it could
  and could not measure (`correlation_pairs`, with `"partial"` and `"review"`
  verdicts), withholds the comparison under `cor_adjust = "none"`, and reports
  a comparison it could not make as `"unavailable"` instead of `"close"`.

## Priors and sensitivity

* Breaking: for `family = "normal"` the default priors are on the outcome's
  scale. Under the identity link the intercepts and coefficients are in the
  outcome's units, and the residual SD is under either link, so the fixed
  `normal(0, 10)` intercept and half-normal(0, 2.5) residual-SD defaults were
  informative for an outcome such as a 0 to 100 score or a blood pressure in
  mmHg. They pulled each intercept toward zero, the comparator's (resting on
  one aggregate mean) the most, which moved the mean difference, and they
  understated the residual SD, which narrowed the intervals. With `sd(y)` the
  IPD outcome SD, the defaults are now `normal(0, 10 * sd(y))` for the
  intercepts and `normal(0, 2.5 * sd(y))` for the coefficients (identity
  link), and a half-normal with scale `2.5 * sd(y)` for the residual SD
  (either link); `autoscale = TRUE` multiplies a coefficient's scale by
  `sd(y)` as well as dividing it by `sd(x)` under the identity link. Priors
  written out in full are used as given. `prior_summary()` prints the scales
  the model used, and `prior_sensitivity()` sweeps a default or autoscaled
  `prior_beta` in the same outcome-SD units. Refit normal-family analyses
  that relied on the defaults or on `autoscale`.
* Fix: `prior_normal(autoscale = TRUE)` rescales the prior location as well
  as the scale, so a nonzero prior mean is on the covariate's own scale.
* Improvement: `prior_sensitivity()` varies the prior and nothing else: every
  model-defining setting is replayed from the fit and `...` may not override
  it. Relaxed fits sweep the comparator prior alongside the index one
  (`prior_beta_comparator_scales`, reported in `scale_comparator`), survival
  rows carry `effect` and `at_time`, and a refit that cannot replay a sampler
  argument the original fit used (such as `thin` or `init`) warns and names
  it.
* Breaking: `prior_sensitivity()` quantile columns are named `q2.5`, `q50`,
  `q97.5`, matching `marginal_effects()`, rather than `q2` and `q98`. Duplicate
  `probs` are refused.
* Improvement: `prior_sensitivity()` no longer claims a scale sweep proves the
  inference is data-driven; its interpretation text points at
  `check_identification()`.
* Fix: `prior_summary()` names constrained priors correctly: a truncated
  normal or t with a nonzero location is not a half-normal or half-t, and an
  exponential is not truncated at all.

## Benchmarks: `naive()` and `stc()`

* Breaking: `stc()` no longer reports an index-population contrast. That
  estimate assumed a constant link-scale effect, which population adjustment
  exists to avoid. `stc()` returns the comparator-population estimand only;
  use `mlumr()` when the index population is the target.
* Breaking: A normal-family `stc()` under a log link reports the log mean
  ratio in `$estimate` and the mean difference in `$md`, `$md_se`,
  `$md_lower`, `$md_upper`. Under the identity link the two coincide.
* Fix: `stc()` refuses a binomial outcome model with complete separation and,
  when `detectseparation` is installed, tests exactly for quasi-complete
  separation; the result records a `separation` status. A Poisson model with
  no events is refused the same way. See `?stc`.
* Fix: Directly observed arm proportions and rates in `naive()`, and the
  observed comparator proportion in a binomial `stc()`, use exact
  Clopper-Pearson and Garwood intervals instead of Wald intervals, which
  excluded the truth at zero counts. Contrasts remain Wald.
* Fix: `naive()` combines several aggregate rows as strata; the comparator
  standard error is that of the size-weighted mean of the row proportions.
* Fix: `naive()` and `stc()` apply a continuity correction only to an
  observed proportion of 0 or 1 instead of clamping every proportion, which
  slightly changes the reported effect for arms with no events or no
  non-events.

## Fitting, diagnostics and model comparison

* Breaking: `mlumr()` gains model-defining arguments ahead of `chains`,
  `iter` and the other sampler controls. Pass sampler settings by name.
* Improvement: `mlumr()` centers covariates by default (`center = TRUE`),
  which removes the intercept-versus-slope collinearity that pushed the
  sampler into deep trajectories on raw-scale covariates. Reported contrasts
  are unchanged; `prior_intercept` then applies at the pooled covariate mean.
  `qr = TRUE` offers a QR-rotated design instead.
* Improvement: The binary, continuous and count IPD likelihoods use Stan's
  fused GLM densities on their canonical links; results agree with 0.1.0 to
  Monte Carlo error.
* Fix: With the cmdstanr engine, `fit$summary$se_mean` is the Monte Carlo
  standard error of the posterior mean from `posterior::mcse_mean()`. It was
  the posterior SD over the square root of the bulk ESS, which is computed on
  rank-normalized draws and misstates the error for skewed quantities such as
  a ratio.
* Fix: `mlumr()` refuses a normal fit whose outcome is constant or reproduced
  exactly by its covariates, where the posterior for the residual SD is
  improper, and warns when the design is saturated.
* Fix: Marginal probabilities, means, rates and their contrasts are formed on
  the log scale; the `safe_logit()` and `safe_divide()` clamps are gone, so
  ratios with a near-zero comparator are no longer understated and `lor_*`
  is finite where it used to hit the clamp. A ratio beyond double precision
  is `Inf`. See `?mlumr-numerical-evaluation`.
* Breaking: `predict(type = "link")` returns the marginal link
  `g(E[g^-1(eta)])` rather than the mean linear predictor `E[eta]`; the two
  agree for the identity link only. This differs from `multinma` on purpose,
  since every effect mlumr reports is population-standardized.
* Improvement: `seed = NULL` uses the documented default of 2026 with a
  warning instead of drawing an unrecorded seed from the session RNG.
* Improvement: `verbose = FALSE` silences the cmdstanr sampler banner as well.
* Fix: A caller's rstan `control` list is merged with the backend's instead
  of failing argument matching.
* Fix: A cmdstanr run that produced no draws reports how many chains wrote
  nothing and where CmdStan's messages are, instead of failing inside
  `checkmate` on a temporary path.
* Fix: The cmdstanr executable cache key now covers every `#include`, the
  CmdStan version and its build flags; a changed include no longer reuses a
  stale executable. Expect one recompile after upgrading.
* Fix: `check_diagnostics()` and the fit summary no longer drop an infinite
  Rhat before taking the maximum, report missing or non-numeric diagnostics
  as unknown rather than as zero, and compute tail ESS.
* Improvement: `predict()`, `marginal_effects()`, `conditional_effects()` and
  `conditional_predict()` warn once per call when `NA` or `NaN` draws were
  dropped from a summary.
* Fix: `conditional_predict()` names quantile columns from the requested
  probabilities, so non-round `probs` no longer return `NA`.
* Fix: `calculate_loo()` refuses `moment_match = TRUE`, which `loo` ignores
  for a matrix.
* Fix: `compare_models()` with `"loo"` or `"waic"` refuses fits whose stored
  outcomes differ. `loo_compare()` pairs the pointwise scores by position, so
  the same data fitted in another row order gave a wrong `se_diff`. The
  `calculate_loo()` and `calculate_waic()` results carry the outcomes as
  `loo`'s `yhash`, so `loo::loo_compare()` warns on the same mismatch.
* Improvement: The `compare_models()` printout no longer presents
  `se_diff > 2` as a decision rule.

## Example data and documentation

* Feature: Bundled datasets derived from published trials replace the
  invented data of 0.1.0: `psoriasis_ipd`/`psoriasis_agd` (binary),
  `shoulder_ipd`/`shoulder_agd` (continuous), `caries_ipd`/`caries_agd`
  (count) and `ndmm_ipd`/`ndmm_agd`/`ndmm_agd_covs` (survival). Provenance
  and known quirks are on each help page;
  `data-raw/prepare_multinma_subsets.R` rebuilds them.
* Improvement: Nine outcome-focused vignettes (`introduction`,
  `data-preparation`, `binary-outcomes`, `continuous-outcomes`,
  `count-outcomes`, `survival-outcomes`, `subgroup-identification`,
  `fitting-and-diagnostics`, `choosing-a-method`), precompiled through
  `R.rsp` so no Stan model runs at check time.
* Improvement: `?set_agd` states what an aggregate Poisson row assumes about
  exposure, and the `shoulder` and `caries` help pages describe their
  reference comparison as an estimate rather than a known truth.
* Improvement: The README and vignettes state that ML-UMR is for single-arm
  indirect comparisons of fully disconnected evidence, and that each worked
  example builds hypothetical single-arm trials from randomized trials only to
  illustrate the method; randomized trials connected through a common arm call
  for ML-NMR or another appropriate method. `vignette("count-outcomes")` explains why its SPFA rate
  ratio is the same in both populations and at every covariate profile (a
  directly transportable effect), and the README states that the marginal
  hazard ratio varies over time even when both studies share one baseline shape.
* Feature: New hex-sticker logo with a broken-anchor motif.

## Dependencies

* `splines2` and `survival` added to Imports; `ggplot2` moved from Suggests
  to Imports (`>= 3.4.0`).
* `flexsurv`, `detectseparation`, `ggsurvfit` and `R.rsp` added to Suggests.
* `copula` is no longer imported: the Gaussian-copula integration points are
  built from the Cholesky factor in base R.
* `Additional_repositories` is pinned to `https://mc-stan.org/r-packages`
  so that `rstan` and `StanHeaders` resolve from one source. cmdstanr itself
  comes from `https://stan-dev.r-universe.dev`; `mlumr_engine("cmdstanr")`
  offers to install it from there.

# mlumr 0.1.0

Initial CRAN release.

* ML-UMR models for a disconnected two-study comparison: SPFA (shared
  covariate effects) and relaxed SPFA (treatment-specific coefficients), for
  binomial (logit, probit, cloglog), normal (identity, log) and Poisson (log)
  outcomes.
* rstan backend by default, optional cmdstanr through `mlumr_engine()` or the
  `engine` argument.
* `set_ipd()`, `set_agd()`, `combine_data()` and `add_integration()`
  (Sobol quasi-Monte Carlo points with a Gaussian copula), mirroring the
  `multinma` interface.
* Prior constructors `prior_normal()`, `prior_student_t()`, `prior_cauchy()`
  and `prior_exponential()`, per-coefficient priors, `autoscale`,
  `prior_summary()` and `prior_sensitivity()`.
* `predict()`, `marginal_effects()`, `conditional_effects()` and
  `conditional_predict()`.
* `calculate_dic()`, `calculate_loo()`, `calculate_waic()` and
  `compare_models()`.
* `check_diagnostics()` and `check_integration()`.
* Frequentist benchmarks `stc()` (parametric G-computation) and `naive()`.
