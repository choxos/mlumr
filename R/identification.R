#' Can the aggregate data identify the comparator coefficients?
#'
#' In the relaxed model the comparator coefficients `beta_comparator` are
#' informed only by the aggregate rows. With `K` covariates there are `K + 1`
#' comparator parameters, so the row means need at least `K + 1` distinct
#' aggregate rows, and under an identity link the rows must also differ in
#' every covariate direction. For `family = "negbinomial"` a row's size also
#' depends on the comparator coefficients, through the ratio of the first two
#' moments of the rate over the row's covariate distribution, so one row can
#' inform more than one combination of them and the row-count verdict there
#' describes the means alone.
#'
#' The subgroup mean profiles are centered, divided by the IPD covariate SDs
#' and decomposed. `cond_inv` is the ratio of the smallest to the largest
#' singular value and goes to 0 as the rows collapse onto a lower-dimensional
#' set. `eff_dim` is the participation ratio of the squared singular values,
#' the number of directions the rows effectively spread along, from 1 to
#' `K`; it is 0 when the rows do not vary or cannot be decomposed. `spread`
#' is the RMS distance of the rows from their center along the
#' dominant direction, in IPD SDs; it supplies the absolute scale `cond_inv`
#' lacks. For a normal identity-link model the subgroup means are the
#' aggregate design and the screen flags `cond_inv < 0.2` or `spread < 0.05`,
#' which are package heuristics. For other links the integrated response also
#' depends on each row's covariate distribution, so the geometry is
#' descriptive only and `flagged` is `NA` unless there are too few rows
#' for the means. Rows on exactly the same integration points count once,
#' except binary rows paired with counts whose follow-up times differ and
#' whose points vary in a covariate: their event probabilities
#' `1 - mean(exp(-t * rate))` differ with the follow-up time `t` in a way
#' the mean rate does not, so each counts. Count rows that differ only in
#' exposure count once: their expected totals are the exposure times one
#' mean rate. Negative binomial rows that differ only in exposure add no
#' covariate constraint either, but each informs the dispersion.
#' Under the identity link a row's likelihood reads the mean of its
#' integration points, so when those means span fewer directions than the
#' declared means and fewer than `K + 1`, the check reports the slopes as
#' not identified and names the rows that integration merged, with their
#' declared and realized means; the geometry above stays on the declared
#' means.
#' Reconstructed survival arms are read as below (section Survival data).
#' Neither measure sees subgroup sizes or outcome precision,
#' so confirm any verdict with the coefficient posterior and
#' [prior_sensitivity()]. The subgroup-identification vignette works through
#' the cases.
#'
#' @section Several treatments or studies:
#' For data with more than two treatments or studies, and fits to them, the
#' check reports, for every slope parameter of the layout [mlumr()] builds
#' from `model`, `intercepts`, `slope_class` and `relax`, which studies inform
#' it and which only borrow it. A study informs a slope within the study when
#' its rows (its patients, or its aggregate rows) vary in that covariate
#' around their own mean. Under `intercepts = "treatment"` the
#' studies of a treatment share one intercept, so a study with one aggregate
#' row informs the slope between studies, through its difference from the
#' treatment's other studies; that assumes those studies differ in nothing
#' else. Aggregate rows whose likelihood also matches their variance (the
#' negative binomial, and `agd_likelihood = "binomial2"`) may inform a slope
#' through the spread of the covariate within each row even when their means
#' do not; such a study has the role `"row variances"` when the covariate
#' varies over the points of its rows or, before [add_integration()], when
#' its declared distribution can vary (an SD above 0, or a binary covariate
#' with a mean strictly between 0 and 1). Otherwise a study borrows the
#' slope: its intercept absorbs its rows. Under a nonlinear link, rows of
#' one intercept whose covariate distributions differ (a row that fixes the
#' intercept beside a row over which the covariate varies, for example) may
#' inform a slope through the means the likelihood integrates over their
#' points; their studies have the role `"row distributions"`. Binary rows
#' paired with counts may inform a slope through rows of one intercept at
#' different follow-up times over which the covariate varies (or, before
#' [add_integration()], can vary); their studies have the role
#' `"follow-up times"`. A contrast between rows that share an intercept
#' belongs to every study whose rows or patients enter it, and a study whose
#' rows enter several such contrasts has their roles joined by "and". Row
#' variances and follow-up times are also joined to `"within-study"` or
#' `"between-study"`, as sources beside the rows' means.
#' Hierarchical intercepts are judged as one fixed intercept per study arm, so
#' the information their prior shares between studies is not credited. A
#' parameter is identified when the rows that inform it are not explained by
#' the intercepts and the other slopes. When they are, the parameter is not
#' identified if the likelihood itself has an alias: a change of the slope,
#' with the intercepts and other slopes moving, that leaves the linear
#' predictor unchanged at every patient and every integration point, or,
#' where an aggregate row's likelihood reads only its mean outcome, an
#' intercept whose rows share one set of integration points and so give one
#' mean constraint, which the intercept absorbs. [mlumr()] refuses such a
#' layout, and the check reports it instead of stopping. Otherwise the
#' parameter is not established (`identified` is `NA`): a negative binomial
#' row, or a row of the two-parameter binomial (`agd_likelihood =
#' "binomial2"`), also matches its variance, whose spread over the
#' integration points may constrain the slope, under a nonlinear link
#' rows with equal declared means on different integration points may
#' separate it, weakly, and so may binary rows paired with counts at
#' different follow-up times. [mlumr()] fits such a layout with a warning. Under
#' the identity link of the normal family the row means are what the
#' likelihood reads, so there a parameter is either identified or not.
#'
#' Outside survival data, an identified parameter also needs a certificate
#' that the identification holds away from zero slopes: the row means
#' separate a slope at zero slopes, but when another slope of the same rows
#' is not identified, the two can move together elsewhere (two binary rows
#' of one intercept whose `x` spreads differ and whose `z` values differ
#' separate the `z` slope at zero and not at any other value). The
#' certificates are: the patients' rows alone identify it; the patients
#' with the rows of its slope groups, or its block (the rows and parameters
#' joined to it), have full rank at zero slopes, every parameter they reach
#' included; or on those rows the rank without the slope, bounded by the
#' rows' integration points, cannot exceed its value at zero. A slope the
#' means separate at zero with no certificate is not established. Under the
#' identity link of the normal family the information is the linear system
#' of the row means at every value, so there the means decide alone.
#' Identified means that the likelihood separates the slope locally at zero
#' slopes and at almost every other value. It does not promise
#' identification at every value (at exceptional values a slope can lose
#' it), that no distant value fits as well, or that the data estimate the
#' slope precisely.
#'
#' @section Slopes not identified as a set:
#' Beside the slopes, the check reports sets of slopes the data cannot
#' determine together (`deficient_sets`). Hold every parameter a slope
#' group without patients shares with other groups fixed: its aggregate
#' rows then report `E` numbers (one per distinct constraint for a row read
#' through its mean, one per reported boundary of a row of ordered data,
#' two for a negative binomial row or a row of the two-parameter or
#' moment-matched binomial, at most one per cell of positive weight for an
#' arm declared with `subgroup_method = "joint"`), and they depend on the
#' group's own slopes whose covariates vary (`n`) and on the nuisance only
#' its rows reach (its intercepts, the free cut points of a set no other row
#' or patient reports, and the dispersion when no other row or patient
#' informs it), counted by the rank `q` of its incidence in those numbers. A
#' shared cut point, dispersion or slope is held fixed rather than counted.
#' When `d = n + q - E` is positive, the information is short by at least
#' `d` directions at every value of the parameters, and these slopes cannot
#' be determined together: no continuous map into fewer dimensions is one
#' to one. At a singular value the slopes can still be unique (a row
#' symmetric about the origin reports `(cosh(b) + cosh(c)) / 2`, which
#' equals 1 only at `b = c = 0`), so this is a statement about the
#' information and about the set, not about a value or about which slope.
#' Rows of the exact strata likelihood and reconstructed survival arms are
#' not counted. The per-slope verdicts are unchanged by the finding.
#' [mlumr()] refuses a layout with such a set unless `allow_unidentified`
#' includes `"set"`; with it the fit proceeds with a warning, and the
#' finding stays on the fit and in `summary()`.
#'
#' Not identified is an exact statement. A numerical rank only proposes an
#' alias; it is confirmed on the stored values (the patients' covariates,
#' the integration points or, before [add_integration()], the declared
#' summaries) with exact arithmetic: rational weights on the slopes, or a
#' null direction built from an exactly nonzero minor, under which every
#' row is exactly explained by the intercepts and cut points. A slope the
#' rows separate only at the scale of rounding is not established, with a
#' sentence saying so. Before [add_integration()] the declared summaries
#' stand for the points as a whole: each row's mean and that mean moved by
#' its SD in each covariate that can vary, so a covariate without spread of
#' its own can still be separated through the spread of another.
#'
#' Without integration points the verdict is for the declared summaries: the
#' check cannot know what a grid will realize. A grid with few points can
#' realize less variation than declared, in particular for a rare binary
#' covariate, whose points can all be 0; a slope whose covariate takes one
#' value over the points of the rows that would inform it is then not
#' identified. The verdict after [add_integration()] is the one that describes
#' the fit; a mirror image (section Slopes with a mirror image) is a finding
#' about the declared law and says whether the fit's points share it. The rows
#' of a subgroup table, and the margins of an arm declared with
#' `subgroup_method = "joint"`, have no declared means of their own: their
#' profiles are those of the arm's distribution given each condition, which
#' [add_integration()] builds, so such data are refused until then.
#'
#' An aggregate row enters as the likelihood sees it once the data have
#' integration points. Under the identity link of the normal family that is
#' the mean of the row's integration points, which can differ from its
#' declared means: two rows whose declared means differ by less than the
#' spacing of the points can have equal means of their points, and then the
#' likelihood cannot tell them apart. Under every other link it is the whole
#' set of points, and rows of one intercept with exactly the same points
#' count as one row (binary rows paired with counts also need the same
#' follow-up time when a covariate varies over their points). A slope lost this way is reported with the rows, their
#' declared and realized means, and the remedies: more integration points
#' (`n_int` in [add_integration()]) or a shared slope.
#'
#' A slope of one group of a relaxed model (not shared by every group) that
#' rests on a single study, or on aggregate rows alone, is marked with a
#' caution. Shared slopes resting on one patient-level study are the design
#' of the shared prognostic factor assumption and are not marked.
#'
#' Where aggregate rows alone inform a group's own slopes, the two-treatment
#' geometry is computed on them: the rows' declared means centered within
#' their intercept and divided by the IPD covariate SDs, leaving out
#' intercepts with one row. Data without patient-level data are judged the
#' same way, with the covariate SDs of the population their aggregate rows
#' describe together (see "Aggregate data alone" in [mlumr()]) in place of
#' the IPD SDs; ordered data without patient-level data are refused, as
#' [mlumr()] refuses them. With one aggregate intercept this is the
#' two-treatment design, and the row count, distinct rows less one per
#' intercept against the number of slopes, is the `K + 1` rule. The flags
#' apply to the normal identity link only, as above.
#'
#' For a relaxed fit the slopes are also given as a prognostic slope plus
#' interactions: the prognostic slope of a covariate is the slope of the
#' reference treatment's group, and the interaction of another group is its
#' slope minus the reference slope, computed per draw. This is the opposite
#' sign of the two-treatment `delta_beta` (index minus comparator). Groups
#' that share the reference's slope of a covariate (a shared covariate, or a
#' treatment in the reference's `slope_class`) have no interaction for it.
#' Each row carries the weaker of its two slopes' sources: aggregate rows if
#' either rests on them, a single study if either does, and the worse
#' geometry verdict. For a fit to multiply imputed data the interactions are
#' summarized from the mixed draws of every imputation, and the sources come
#' from the first imputation, with a note naming any imputation whose sources
#' differ.
#'
#' @section Slopes with a mirror image:
#' The check also reports slopes the data cannot tell from their negatives
#' (`symmetries`), in every family. In a slope group without patients let
#' `F` be the covariates that vary within its aggregate rows, and let their
#' joint law in every row of intercept `a` be symmetric about one center
#' `m_a`. Then replacing the slopes `beta_F` by `-beta_F` and `mu_a` by
#' `mu_a + 2 m_a' beta_F` leaves the law of the linear predictor over every
#' row unchanged, and with it everything an aggregate row reports: its mean
#' outcome, variance, category probabilities, or survival curve, under any
#' link, dispersion, cut points or baseline shape. A population whose mean of
#' `F` is not `m_a` can have another mean outcome at the two, so the
#' transported answer can depend on a sign the data do not give.
#'
#' The check certifies this from the declared distributions of
#' [add_integration()]: normal, logistic or uniform margins, a binary
#' covariate of probability 1/2, or a row given as strata whose table is
#' symmetric ([set_strata()]), with exactly one center per intercept (a
#' covariate constant in a row must be constant at the center). All of `F`
#' is reflected together: the Gaussian copula with symmetric margins is
#' symmetric under reflecting every coordinate, whatever the correlations,
#' and not under reflecting a part of them, so a covariate whose slope
#' another group shares must not vary within the rows. Nor may a covariate of
#' a shape regression, on which the curve depends outside the linear
#' predictor. A row alone in its intercept that is read through its mean is
#' set aside, since the intercept solves it again (`peeled`); a constraint of
#' ordered rows that a cut point absorbed voids the certificate, since the
#' cut point could need a value out of order. Rows of a subgroup table, joint
#' arms and categorical indicators are not certified. The check is
#' sufficient, not necessary: slopes it does not certify may still have a
#' mirror image. Under the identity link of the normal family such slopes are
#' aliased outright, so none is reported.
#'
#' The per-slope verdicts are unchanged by the finding: the rows can separate
#' the slope locally around either image. `scope` says whether the stored
#' integration points, on which the fit computes its likelihood, are
#' symmetric too, up to the rounding of their computation (then the two fit
#' alike) or not (then nearly alike, by integration error, which is no
#' evidence for a sign). `transport` is `"can change"` when a study
#' population has another mean of a reflected covariate, the first of which
#' is `witness`, and `"not shown"` otherwise. [mlumr()] refuses a layout with
#' an image that can change transport unless `allow_unidentified` includes
#' `"mirror"`; with it the fit proceeds with a warning, and the finding stays
#' on the fit and in `summary()`. The posterior of such a fit can have two
#' modes that the chains do not move between: the share of chains in each is
#' not its posterior probability, so report the transported answers of both.
#'
#' @section Survival data:
#' For survival data and fits, of two treatments or several, the linear
#' predictor is judged exactly as for the other families: each reconstructed
#' arm of [set_agd_surv()] is one aggregate row, whose profile is its
#' declared covariate means (or its integration points), with the intercepts
#' and slope groups of the layout. The rule is that an arm counts once,
#' whatever its number of pseudo-individuals, events or censorings. Its
#' curve is
#' \deqn{S_k(t) = \frac{1}{M} \sum_{m = 1}^{M} S_0(t \mid \mu_{a(k)} +
#'   x_{km}^\top \beta_g)}{S_k(t) = mean over m of S_0(t | mu_a(k) + x_km'
#'   beta_g)}
#' over its integration points \eqn{x_{km}}, and at zero slopes its
#' derivative in \eqn{\beta_g} is \eqn{\bar x_k} times its derivative in
#' \eqn{\mu_{a(k)}}, for every distribution, proportional hazards or
#' accelerated failure time, and every shape. The information about the
#' slopes is then exactly that of one row at the arm's mean: a group's
#' slopes are informed by the location of its arms when their means,
#' centered within each intercept, span as many directions as the group has
#' slopes (with one intercept, `K + 1` arms whose means are not on a
#' lower-dimensional set). Under `intercepts = "study"` each arm has its own
#' intercept, which absorbs its location.
#'
#' An arm gives its location only through the times it reports, and the
#' baseline shape is estimated from the same reports. An arm whose
#' pseudo-individuals are all censored at one time reports one number,
#' whatever its size, so two such arms do not determine an intercept, a slope
#' and a shape. Right and left censoring at one time are also one number, a
#' survival and its complement: under an accelerated failure time
#' distribution the scale of the baseline and the slopes can then grow
#' together at an unchanged likelihood, however many patients there are. The
#' check therefore takes the distinct reports (one covariate profile or arm
#' at one time, status and entry) and the derivatives of their likelihood
#' contributions in the intercepts, shapes, slopes and shape coefficients.
#' A slope is identified only when its derivatives are separated from the
#' others both at zero slopes and at another value fixed in advance;
#' otherwise it is not established. A fit is judged under its own
#' distribution. For `"mspline"` and `"pexp"` that is the fitted basis over
#' the times each row is at risk: when two profiles are never at risk over
#' the same piece of time, the baseline absorbs the difference between them.
#' Data have no distribution yet, so a slope is identified there when each of
#' the distributions with one shape identifies it, and a generalized gamma or
#' flexible fit to the same data can still find it not established.
#'
#' Away from zero slopes a curve carries more than its location: the mixture
#' depends on the whole law of \eqn{x^\top \beta_g} over the arm's points,
#' so a slope the locations leave free is reported as not established
#' (`identified` is `NA`, with the role `"curve shapes"` and the basis
#' `"aggregate curve shapes"`), not as not identified. That extra information vanishes at zero slopes, does not give
#' the sign of a slope on a covariate distributed symmetrically, and rests on
#' the parametric form of the baseline: a free shape absorbs part of it
#' (all of it for one arm, or a shape per arm, with a lognormal baseline and
#' a normal covariate, since a normal mixture of normal locations is again
#' normal), and a flexible baseline can absorb it. The tests compare the
#' rule with the rank of the expected information of exponential, Weibull
#' (proportional hazards) and lognormal (accelerated failure time) curves at
#' a fixed baseline and zero slopes, with a known shape, a shared one, or one
#' per arm. A slope is not identified (`FALSE`) only when the likelihood has
#' an alias at the patients and the integration points, for example a
#' covariate that takes one value over every point of the arms of an
#' intercept.
#'
#' The rule reads the declared means, as for the other nonlinear families,
#' while the information at zero slopes follows the means of the
#' integration points. A coarse grid can realize a binary proportion other
#' than the declared one, so arms declared on a line can have points whose
#' means are not; the check then reports the slope as not established where
#' the points carry a weak location constraint of their own. More
#' integration points (`n_int` in [add_integration()]) bring the two
#' together.
#'
#' The result also gives the baseline shape groups of `aux_by` (`shapes`),
#' and says when a group's shape is estimated from one arm or from
#' reconstructed arms alone, in which case it absorbs part of what the
#' curves say beyond their locations. A fit reads its distribution: one
#' without a shape parameter (the exponential distributions) has no shape
#' groups, and a flexible baseline (`"mspline"`, `"pexp"`) can absorb most
#' or all of that spread. Data are read as a parametric shape. A message on a slope the arms do not
#' identify names its group, the group's arms, the location profiles they
#' give against the group's slopes, and the ways out: share the slopes, add
#' arms whose covariate distributions differ, or drop the covariate.
#' [mlumr()] fits such layouts and warns about slope groups that only
#' reconstructed curves inform.
#'
#' @section Ordered categorical data:
#' For ordered categorical outcomes (`family = "ordered"` in [set_ipd()] and
#' [set_agd()]) a patient reports the probability \eqn{F(\eta - c_k)} of a
#' category above each boundary \eqn{k}, and an aggregate row its mean over
#' the row's integration points at the boundaries between its reported
#' groups. The check first reads the intercepts and cut points: each is
#' identified when a chain of reported boundaries through shared intercepts
#' and cut points joins it to the boundary between the first two
#' categories, whose cut point is 0. `boundaries` lists the boundaries of
#' each cut point set with the studies that report them; with `cutpoints =
#' "treatment"` each treatment has its own set. [mlumr()] refuses a layout
#' that leaves an intercept or a cut point free. For a treatment without
#' patients under `cutpoints = "treatment"`, the roles `"within-study"` and
#' `"between-study"` read the rows after their intercepts and the free cut
#' points, so a row whose only boundary a cut point of its own absorbs
#' informs nothing through its mean.
#'
#' A slope is judged on every reported boundary. Rows of one intercept on
#' one covariate distribution report the union of their boundaries, so two
#' rows dichotomized at different boundaries of one distribution are two
#' constraints, and rows of one intercept dichotomized at one boundary with
#' different covariate means separate a slope as rows of a binary outcome
#' do. A slope is identified (`TRUE`) when the rows at their mean profiles,
#' one constraint per reported boundary, with the patients, separate it
#' from the intercepts, the cut points and the other slopes: the expected
#' information at zero slopes then identifies it, and when every slope
#' those rows use is identified so, the information is of full rank there
#' and so near zero and at almost every other value. It is not identified
#' (`FALSE`) when
#' a change of the slope, with the intercepts, cut points and other slopes
#' moving, leaves every reported probability unchanged at every patient and
#' integration point, once the constraints are set aside that a parameter
#' informed by them alone solves: a cut point that one row reports, of a
#' set without patients, or the intercept of an intercept without patients
#' left with one constraint. An intercept without patients whose rows
#' report one boundary on one distribution is the common case: its rows
#' give one mean constraint, which the intercept absorbs.
#'
#' Otherwise the slope is not established (`NA`). A row that keeps two or more
#' boundaries may inform it through the shape of its category counts (role
#' `"category shapes"`, basis `"aggregate category shapes"`), which depends on
#' the spread of the linear predictor over the row's points. That information
#' vanishes as the slope goes to 0; for normal covariates it reads only the
#' variance of the linear predictor; and for covariates distributed
#' symmetrically about the row's mean it does not give the sign (section
#' Slopes with a mirror image). When the rows of a slope group without
#' patients keep fewer numbers than the unknowns they must determine (its own
#' slopes whose covariates vary, and its intercepts and the free cut points
#' only they reach, counted by the rank of their incidence), the reason says
#' so with both counts: the information is short by at least their difference
#' at every value of the parameters, and the slopes cannot be determined
#' together. At a singular value they can still be unique, so this is a
#' statement about the information and about the set, not about which slope.
#'
#' With two categories the check is that of a binary outcome.
#'
#' @param x An `mlumr_data` object or a fitted relaxed `mlumr_fit`; for data
#'   with more than two treatments or studies, a fit of either model, or a
#'   fit to multiply imputed data.
#' @param verbose Print a readable report (default `TRUE`).
#' @param link Planned link for an unfitted data object. Defaults to the
#'   family default. A fitted object always uses its stored link.
#' @param model,intercepts,slope_class,relax For data with more than two
#'   treatments or studies: the layout to check, as in [mlumr()]. `model` is
#'   required there, as in [mlumr()]. A fit uses its own layout, and
#'   two-treatment data and fits take none of them.
#' @param reference For a relaxed fit to data with more than two treatments
#'   or studies: the treatment whose slope is the prognostic slope. `NULL`
#'   (the default) takes the first treatment, the one the treatment
#'   differences of hierarchical intercepts are measured from.
#' @param agd_likelihood Planned aggregate likelihood for unfitted data, as
#'   in [mlumr()]. A fitted object always uses its own. Survival data take
#'   neither `link` nor `agd_likelihood`.
#' @param aux_by For survival data: the planned `aux_by` of [mlumr()], which
#'   groups the baseline shapes; `NULL` takes `".study"`, as [mlumr()] does.
#'   A fit uses its own, and other families take none.
#' @param cutpoints For ordered data: the planned `cutpoints` of [mlumr()],
#'   `"shared"` (the default) or `"treatment"`. A fit uses its own, and
#'   other families take none.
#' @param allow_unidentified For data with more than two treatments or
#'   studies: the planned `allow_unidentified` of [mlumr()], which changes
#'   only what the report says [mlumr()] decides. A fit uses its own.
#'
#' @return Invisibly, a list with `n_rows`, `n_distinct` (rows that do not
#'   repeat another's integration grid), `n_cov`, `n_rows_needed` (`K + 1`,
#'   the rows the means need),
#'   `cond_inv`, `eff_dim`, `spread`, `singular_values`, `means` (the scaled,
#'   centered subgroup mean matrix), `diagnostic_scope` (`"identity"` or
#'   `"descriptive"`) and `flagged`; and `merged`, naming the rows
#'   integration merged, only when it lost a direction under the identity
#'   link. An arm declared with `subgroup_method = "joint"` in [set_agd()]
#'   counts as one row per free outcome margin, three for two tables of two
#'   rows and `L + 1` for one of two rows and one of `L`: the profiles of the
#'   patients each margin counts (overall, one row of the table of two and
#'   all rows but one of the other) under its reported cohort's mixture of
#'   cells, and never as its cells; and
#'   `joint` has one row per such arm: `n_margin` and `n_cell`, `cell_rank` of `n_par` (the rank of
#'   the intercept and covariates over the points of its cells), `aliased`
#'   (covariates that take one value over all of them), and `jacobian_rank`,
#'   `jacobian_min_sv` and `jacobian_max_sv` (the local Jacobian of the
#'   expected event margins in the intercept and slopes, at the
#'   cohort's event rate and zero slopes, a diagnostic under a nonlinear
#'   link). Data of the second shape read such an arm the same way and
#'   return `joint` too.
#'
#'   For two-treatment survival data and fits the rows are the reconstructed
#'   comparator arms, and the result adds `family` (`"survival"`),
#'   `location_rank` (the location profiles the arms give, at most their
#'   distinct point sets and the rank of their centered means plus one),
#'   `arms`, `aux_by`, `baseline` (for a fit `"none"`, `"parametric"` or
#'   `"flexible"`, for data `NULL`) and `shapes` (below); `flagged` is
#'   `TRUE` when `location_rank` is below `K + 1`, as it always is with the
#'   one comparator arm of two-treatment data.
#'
#'   For data with more than two treatments or studies, invisibly, a list
#'   with `shape` (`"network"`), `model`, `intercepts` and:
#'   \describe{
#'     \item{`parameters`}{One row per slope parameter: `parameter`, `group`
#'       and `label` (its slope group; `NA` for a slope every group shares),
#'       `covariate`, `shared`, `n_ipd` and `n_agd` (patients and aggregate
#'       rows of the groups that use it), `identified` and `reason`; `basis`
#'       (every one that applies of `"patient-level"`, `"aggregate rows"`,
#'       `"aggregate row variances"`, `"aggregate row distributions"`,
#'       `"aggregate follow-up times"`, `"aggregate curve shapes"` and
#'       `"aggregate category shapes"`, joined by "and", or `"none"`),
#'       `n_studies` and `studies` (the studies that inform it
#'       or may), `between_study_only`,
#'       `caution`, and `geometry` (the verdict of its group's aggregate rows,
#'       or `NA`).}
#'     \item{`sources`}{One row per slope parameter and study of the groups
#'       that use it: `parameter`, `covariate`, `label`, `study`,
#'       `treatment`, `type`, `rows`, `margins` (the outcome summaries of
#'       those rows: one per row, and for an arm declared with
#'       `subgroup_method = "joint"` its free outcome margins, three or
#'       more) and `role` (`"within-study"`, `"between-study"`,
#'       `"row variances"`, `"row distributions"`, `"follow-up times"`,
#'       `"curve shapes"`, `"category shapes"`, joined by "and" when several
#'       apply, or `"borrows"`).}
#'     \item{`geometry`}{One row per slope group whose own slopes rest on
#'       aggregate rows alone: `group`, `label`, `covariates`, `n_rows`,
#'       `n_margins` (as `margins` above), `n_distinct`, `n_intercepts`, `n_needed`, `cond_inv`, `eff_dim`,
#'       `spread`, `diagnostic_scope`, `flagged`, `verdict` and `parameters`.}
#'   }
#'   A relaxed fit adds `reference` and `interactions`, one row per
#'   prognostic slope and interaction: `covariate`, `term` (`"prognostic"` or
#'   `"interaction"`), `contrast` (the group, or `"<group> minus
#'   <reference group>"`), `treatments` (of the group), `mean`, `sd`, `q2.5`
#'   and `q97.5` (with `between_var` and `between_share` for imputed data),
#'   `identified`, `basis`, `single_study`, `geometry` and `studies`. A fit to
#'   imputed data adds `imputations_differing` (the imputations whose
#'   identification differs from the first's anywhere in this result or in
#'   the tables the fit stored) and `imputations_differ_in` (the names of
#'   the fields that differ), and warns when there are any.
#'
#'   Data of the second shape and their fits add `deficient_sets`, one row
#'   per set of slopes not identified as a set (`set`, `group`, `label`,
#'   `parameters`, `covariates`, `rows`, `observables`, `nuisance_rank`,
#'   `slopes`, `deficiency` and `proof`); `symmetries`, one row per group
#'   of slopes with a mirror image (`group`, `label`, `covariates`,
#'   `transformation`, `scope`, `transport`, `witness`, `peeled`,
#'   `parameters`, `centers`, a matrix of the center of each reflected
#'   covariate by intercept, and `rows`); and `allow_unidentified`.
#'
#'   Ordered data and fits add `family` (`"ordered"`), `cutpoints` and
#'   `boundaries`, a list of `table`, one row per cut point set and boundary
#'   (`set`, `cut`, `between`, the two categories, `studies`, those that
#'   report it in the set, `pinned`, the first boundary, and `identified`),
#'   and `message`, the refusal of [mlumr()] when an intercept or a cut
#'   point is not identified, else `NULL`.
#'
#'   Survival data and fits of either shape add `family`, `aux_by`,
#'   `baseline` and `shapes`, one row per baseline shape group (none for a
#'   distribution without a shape): `group`, `label`, `kind`,
#'   `arms`, `n_arms`, `n_ipd_arms`, `n_agd_arms`, `one_arm` and
#'   `aggregate_only` (the shape is estimated from reconstructed arms
#'   alone). Their sources may have the role `"curve shapes"`, and their
#'   parameters the basis `"aggregate curve shapes"`, where a reconstructed
#'   arm's covariate varies over its points.
#'
#' @seealso [mlumr()] for `model = "relaxed"`; [prior_sensitivity()].
#' @export
#' @examples
#' \dontrun{
#' dat <- add_integration(combine_data(ipd, agd), n_int = 64, ...)
#' check_identification(dat)
#' }
check_identification <- function(x, verbose = TRUE, link = NULL, model = NULL,
                                 intercepts = NULL, slope_class = NULL,
                                 relax = NULL, reference = NULL,
                                 agd_likelihood = NULL, aux_by = NULL,
                                 cutpoints = NULL, allow_unidentified = NULL) {
  .require_covariates(if (inherits(x, "mlumr_fit")) x$data else x,
                      "check_identification",
                      "judges the slopes of the covariates")
  layout_args <- list(model = model, intercepts = intercepts,
                      slope_class = slope_class, relax = relax)
  aux_by <- .identification_aux_by(x, aux_by)
  baseline <- .identification_baseline(x)
  if (.is_network_fit(x)) {
    fixed <- c(list(link = link, agd_likelihood = agd_likelihood), layout_args,
               list(cutpoints = cutpoints,
                    allow_unidentified = allow_unidentified))
    return(.slope_sources_fit(x, verbose, fixed, reference, aux_by, baseline))
  }
  .require_classic_shape(x, "check_identification")
  shape_regression <- .fit_shape_regression(x)
  if (is.list(x)) {
    # As mlumr() reads it: ordered data take "shared" or "treatment", and
    # other families refuse the argument.
    cutpoints <- .resolve_cutpoints(cutpoints, x[["family"]],
                                    !is.null(cutpoints))
    if (!is.null(cutpoints)) layout_args$cutpoints <- cutpoints
  }
  if (!is.null(allow_unidentified)) {
    layout_args$allow_unidentified <- .resolve_allow_unidentified(
      allow_unidentified
    )
  }
  if (inherits(x, "mlumr_data") && identical(x$family, "survival")) {
    .refuse_survival_link_args(link, agd_likelihood)
  } else if (inherits(x, "mlumr_data")) {
    # The link as mlumr() resolves it, on the shared scale of a pair of
    # likelihoods, so that the check and the fit accept the same links.
    link <- .resolve_likelihoods(x, link, agd_likelihood,
                                 verbose = FALSE)$link_info$link
  }
  if (inherits(x, "mlumr_data") && .is_network_data(x) &&
        identical(x$family, "ordered") && is.null(x$ipd)) {
    # As mlumr() refuses these data, so does the check that it reads.
    stop("check_identification() does not yet check ordered data without ",
         "patient-level data, which mlumr() does not fit either: each slope ",
         "would rest on the aggregate rows' category counts alone.",
         call. = FALSE)
  }
  if (inherits(x, "mlumr_data") && .is_network_data(x)) {
    return(.slope_sources_data(x, verbose, link, c(layout_args, list(
      agd_likelihood = agd_likelihood
    )), reference, aux_by))
  }
  .refuse_network_args(c(layout_args, list(reference = reference)))
  is_fit <- inherits(x, "mlumr_fit")
  if (is_fit && !is.null(link)) {
    stop("`link` is determined by the fitted object and cannot be overridden.",
         call. = FALSE)
  }
  if (is_fit && !is.null(agd_likelihood)) {
    stop("`agd_likelihood` is determined by the fitted object and cannot be ",
         "overridden.", call. = FALSE)
  }
  if (is_fit && !identical(x$model, "relaxed") && !is.null(shape_regression)) {
    # The shape regression does not depend on the slope model, so a fit
    # with shared slopes still has its shape coefficients to report.
    out <- list(
      family = "survival", model = x$model, aux_by = aux_by,
      baseline = baseline,
      shapes = .survival_shapes(x$data, x$layout, aux_by, baseline),
      shape_regression = .survival_shape_regression_identification(
        x$data, x$layout %||% .layout_skeleton(x$data, model = x$model),
        shape_regression, aux_by
      )
    )
    if (verbose) {
      cat("\nShape regression identification (SPFA model)\n\n")
      .print_survival_shapes(out$shapes, aux_by, baseline)
      .print_shape_regression_identification(out$shape_regression)
      cat(strwrap(paste(
        "The slopes are shared (model = \"spfa\"), so the fit has no",
        "comparator-only coefficients to diagnose."
      ), width = 78), sep = "\n")
    }
    return(invisible(out))
  }
  if (is_fit && !identical(x$model, "relaxed")) {
    stop("check_identification() diagnoses the comparator coefficients of a ",
         "relaxed fit. This fit used model = \"", x$model, "\", which shares ",
         "one coefficient vector across treatments and so has no ",
         "comparator-only coefficients. Pass the mlumr_data object to see ",
         "the aggregate design geometry on its own.", call. = FALSE)
  }
  data <- if (is_fit) x$data else x
  if (!inherits(data, "mlumr_data")) {
    stop("`x` must be an mlumr_data object (from combine_data()) or an ",
         "mlumr_fit.", call. = FALSE)
  }
  family <- data$family %||% "binomial"
  covs <- data$covariates
  n_cov <- length(covs)

  means <- .agd_mean_profiles(data)
  ref_sd <- apply(as.matrix(data$ipd$data[, covs, drop = FALSE]), 2, stats::sd)
  geom <- .subgroup_geometry(means, ref_sd)

  out <- c(list(n_rows = nrow(means), n_cov = n_cov,
                n_rows_needed = n_cov + 1L,
                n_distinct = .agd_distinct_profiles(data)), geom)
  resolved_link <- if (is_fit) x$link else link
  out$diagnostic_scope <- if (family == "normal" && resolved_link == "identity") {
    "identity"
  } else {
    "descriptive"
  }
  # Under the identity link the verdict reads the means of the integration
  # points; `merged` is set only when integration lost a direction.
  merged <- if (out$diagnostic_scope == "identity") .classic_merged_rows(data)
  if (!is.null(merged)) out$merged <- paste0(merged$text, "; ", merged$remedy)
  out$joint <- .joint_identification(
    data, check_link(family, resolved_link)$link
  )
  out$flagged <- if (out$n_distinct < out$n_rows_needed || !is.null(merged)) {
    TRUE
  } else if (out$diagnostic_scope == "identity") {
    out$cond_inv < 0.2 || !.at_least(out$spread, 0.05)
  } else {
    NA
  }

  rows <- .agd_row_likelihood(
    data, if (is_fit) x$likelihood[["agd"]] else agd_likelihood
  )
  if (family == "survival") {
    out <- .survival_classic_identification(data, if (is_fit) x$layout,
                                            aux_by, out, baseline,
                                            shape_regression)
  }
  if (verbose) .print_identification(out, covs, rows)
  invisible(out)
}


# The declared `<covariate>_mean` columns define the aggregate design and do
# not move with the integration resolution, so they are preferred. The
# realized integration means are the fallback for objects without those
# columns and the check that each `distr()` reads its own row. A joint arm
# is read as its expected-margin profiles (`.joint_design_rows()`).
.agd_mean_profiles <- function(data) {
  covs <- data$covariates
  mean_cols <- paste0(covs, "_mean")
  agd <- data$agd$data
  realized <- .agd_realized_profiles(data, covs)
  if (all(mean_cols %in% names(agd))) {
    means <- .agd_declared_means(data, covs)
    if (all(is.finite(means))) {
      colnames(means) <- covs
      ref_sd <- .reference_covariate_sds(data)
      if (!.realized_matches_declared(means, realized, ref_sd)) {
        warning("The integration distributions do not reproduce the declared ",
                "aggregate covariate means, so the realized integration ",
                "means, which are what the likelihood sees, are reported. ",
                "Check that each `distr()` reads its row's summaries.",
                call. = FALSE)
        return(.joint_expand_profiles(realized, data))
      }
      return(.joint_expand_profiles(means, data))
    }
  }
  if (is.null(realized)) {
    stop("Aggregate covariate means are unavailable: this object has no ",
         "`<covariate>_mean` columns and no integration points. Run ",
         "add_integration().", call. = FALSE)
  }
  .joint_expand_profiles(realized, data)
}


#' Mean covariate profile realized by each row's integration points
#'
#' On a row given as strata the points are weighted by their counts.
#' @noRd
.agd_realized_profiles <- function(data, covs) {
  x_int <- data$integration_points
  if (is.null(x_int)) return(NULL)
  pw <- .point_weights(data$integration_counts)
  means <- if (is.null(pw)) {
    apply(x_int, c(1L, 3L), mean)
  } else {
    apply(x_int, 3L, function(x) rowSums(x * pw))
  }
  means <- matrix(means, nrow = dim(x_int)[1L], ncol = dim(x_int)[3L])
  colnames(means) <- covs
  means
}


#' Singular-value geometry of the subgroup mean profiles
#'
#' Rows are centered and divided by the IPD SDs, so a covariate measured in
#' large units cannot dominate by units alone. Returns `cond_inv` (smallest
#' over largest singular value), `eff_dim` (participation ratio of the squared
#' singular values, the number of directions effectively spanned), `spread`
#' (RMS distance of the rows from their center along the dominant direction,
#' in IPD SDs), `singular_values` and the scaled `means`. A design whose rows
#' do not vary or cannot be decomposed reports zero geometry, `eff_dim`
#' included, as `.profile_rank()` does.
#' @noRd
.subgroup_geometry <- function(means, ref_sd) {
  M <- .center_exact(as.matrix(means))
  k <- ncol(M)
  ref_sd <- as.numeric(ref_sd)
  ref_sd[!is.finite(ref_sd) | ref_sd <= 0] <- 1
  M <- sweep(M, 2, ref_sd, "/")
  degenerate <- list(cond_inv = 0, eff_dim = 0, spread = 0,
                     singular_values = rep(0, k), means = M)
  if (nrow(M) < 2L || !all(is.finite(M))) return(degenerate)
  d <- tryCatch(svd(M)$d, error = function(e) NULL)
  if (is.null(d)) return(degenerate)
  d <- d[is.finite(d)]
  if (!length(d) || max(d) <= 0) return(degenerate)
  if (length(d) < k) d <- c(d, rep(0, k - length(d)))
  # The participation ratio is scale-free, but its fourth powers overflow for
  # huge singular values, so normalize first.
  dn <- d / max(d)
  list(cond_inv = min(d) / max(d),
       eff_dim = sum(dn^2)^2 / sum(dn^4),
       spread = max(d) / sqrt(nrow(M)),
       singular_values = d,
       means = M)
}


# Relative slack shared by every comparison of a spread against a threshold in
# this file, so screens that measure one design through different
# decompositions cannot disagree by a few ULPs.
.spread_tol <- 1e-8

.at_least <- function(x, threshold) {
  if (!all(is.finite(threshold))) return(x >= threshold)
  x >= threshold - abs(threshold) * .spread_tol
}


#' Number of directions an aggregate design spreads along, plus the intercept
#'
#' Profiles are centered and divided by the IPD SDs, then the directions whose
#' RMS spread reaches `min_spread` IPD SDs are counted; the floor is the value
#' [check_identification()] screens `spread` on, so the two agree. `qr()` is
#' not used because it judges each column against its own norm: an offset of
#' 1e7 collapses the rank and a separation of 1e-11 still counts. A design
#' that cannot be decomposed returns 0.
#' @noRd
.profile_rank <- function(profiles, ref_sd, min_spread = 0.05) {
  M <- .center_exact(as.matrix(profiles))
  ref_sd <- as.numeric(ref_sd)
  ref_sd[!is.finite(ref_sd) | ref_sd <= 0] <- 1
  M <- sweep(M, 2L, ref_sd, "/")
  if (!all(is.finite(M))) return(0L)
  d <- tryCatch(svd(M)$d, error = function(e) NULL)
  if (is.null(d) || !length(d) || any(!is.finite(d))) return(0L)
  as.integer(sum(.at_least(d / sqrt(nrow(M)), min_spread))) + 1L
}


#' Numerical rank of the centered aggregate profile matrix, plus the intercept
#'
#' `.profile_rank()` says how far a design moves; this says whether the
#' directions exist at all, with the usual `max(dim) * eps * max(d)`
#' tolerance. Profiles at -0.01 and 0.01 have a spread below the screen and a
#' numerical rank of 2, and precise aggregate outcomes can still pin the slope
#' down there.
#' @noRd
.profile_numeric_rank <- function(profiles, ref_sd) {
  M <- .center_exact(as.matrix(profiles))
  ref_sd <- as.numeric(ref_sd)
  ref_sd[!is.finite(ref_sd) | ref_sd <= 0] <- 1
  M <- sweep(M, 2L, ref_sd, "/")
  if (!all(is.finite(M))) return(0L)
  d <- tryCatch(svd(M)$d, error = function(e) NULL)
  if (is.null(d) || !length(d) || any(!is.finite(d))) return(0L)
  tol <- max(dim(M)) * .Machine$double.eps * max(d)
  as.integer(sum(d > tol)) + 1L
}


#' Number of distinct aggregate likelihood profiles
#'
#' Two rows built from the same integration grid contribute the same
#' likelihood term whatever the link, so the second adds no constraint. Each
#' grid is sorted into a canonical order before comparing, because the
#' likelihood sees the multiset of points and not their order. Binary rows
#' paired with counts also differ by their follow-up time
#' (`.agd_row_keys()`). Returns the row count when there are no integration
#' points.
#' @noRd
.agd_distinct_profiles <- function(data) {
  x_int <- data$integration_points
  n_rows <- nrow(data$agd$data)
  if (is.null(x_int) || length(dim(x_int)) != 3L) return(n_rows)
  n <- dim(x_int)[[1L]]
  if (n < 2L && !length(.joint_rows(data$agd$data))) return(n)
  length(unique(.agd_row_keys(data, x_int)))
}

#' One key per aggregate row: its point set, and its follow-up time where the
#' likelihood reads one
#'
#' A binary row paired with counts has event probability
#' `1 - mean(exp(-t * rate))` over its points, which is not a function of the
#' mean rate alone when a covariate varies over the points: rows on one such
#' grid with different follow-up times `t` give different constraints, so
#' they are distinct summaries (`.agd_rows_differ_in_time()`). On a grid
#' whose points are all equal, `t` and the intercept enter together and the
#' rows count once. A count row's expected total is its exposure times the
#' mean rate, so rows that differ only in exposure constrain the rate alike,
#' and their keys are their grids'.
#' @param x_int Integration points `[n_agd_rows, n_int, n_cov]`.
#' @param covs The covariates whose variation lets the follow-up time count.
#' @return One key per row of the identification design: a joint arm's
#'   record is keyed by its cells and its margins follow
#'   (`.joint_expand_keys()`).
#' @noRd
.agd_row_keys <- function(data, x_int = data$integration_points,
                          covs = data$covariates) {
  key <- .agd_grid_keys(x_int, .grid_counts(data, x_int))
  t <- data$agd$data[[".follow_up"]]
  if (!.agd_rows_timed(data) || is.null(t)) {
    return(.joint_expand_keys(key, data))
  }
  vary <- apply(.agd_row_spread(data, x_int)[, covs, drop = FALSE], 1L, any)
  ifelse(vary, paste(key, sprintf("%.17g", as.numeric(t)), sep = "\r\r"),
         key)
}

#' One key per aggregate row: its integration points as a multiset
#'
#' Two rows have the same key exactly when their point sets are equal, value
#' for value, once each is sorted into a canonical order: the likelihood sees
#' the multiset of points and not their order. Equality is exact, as in the
#' check that centering kept every integration point
#' (`.check_grid_nodes_kept()`). Centering subtracts the same constants from
#' every row, so rows equal before centering are equal after it, and rows
#' that centering would merge are refused there. `-0` and `0` are one value,
#' as `==` treats them: a signed zero is not a different covariate value.
#' A row is keyed by its profiles of positive weight, equal profiles
#' coalesced, and the share of the row at each: the counts of a row given as
#' strata, one per point otherwise. Two rows with one distribution of
#' patients get one key whether either is given as strata or as a grid, two
#' rows on one set of profiles with other shares differ, and the padding of
#' a grid does not count.
#' @param x_int Integration points `[n_agd_rows, n_int, n_cov]`.
#' @param counts The rows' counts per point (`.grid_counts()`), or `NULL`.
#' @return A character vector, one key per row.
#' @noRd
.agd_grid_keys <- function(x_int, counts = NULL) {
  vapply(seq_len(dim(x_int)[[1L]]), function(i) {
    grid <- x_int[i, , , drop = FALSE]
    dim(grid) <- dim(x_int)[2:3]
    w <- if (!is.null(counts) && !is.na(counts[i, 1L])) {
      counts[i, ]
    } else {
      rep(1, nrow(grid))
    }
    .profile_share_key(grid, w)
  }, character(1))
}

#' The key of one distribution of patients: its profiles of positive weight
#' `w`, equal profiles coalesced, each with its share of the total, in a
#' canonical order
#' @noRd
.profile_share_key <- function(x, w) {
  x <- x[w > 0, , drop = FALSE] + 0
  w <- w[w > 0]
  id <- apply(x, 1L, function(v) paste(sprintf("%.17g", v), collapse = "\r"))
  first <- !duplicated(id)
  total <- vapply(id[first], function(k) sum(w[id == k]), numeric(1))
  key <- cbind(x[first, , drop = FALSE], unname(total) / sum(w))
  key <- key[do.call(order, as.data.frame(key)), , drop = FALSE]
  paste(sprintf("%.17g", key), collapse = "\r")
}


#' The qualification a row count needs when rows also match their variance
#'
#' The count of `K + 1` rows is what the row means need. A row whose
#' likelihood also matches its variance (`.agd_rows_match_variance()`) can
#' carry more, so for those likelihoods a message built on the count says it
#' describes the means alone and that the variances may constrain the
#' coefficients.
#' @param likelihood The rows' likelihood, from `.agd_row_likelihood()`.
#' @return A clause to follow "separate(d)", empty for the other likelihoods.
#' @noRd
.row_count_means_only <- function(likelihood) {
  if (!.agd_rows_match_variance(likelihood)) return("")
  paste(" by the row means alone. The moment-matched variances of the rows",
        "may constrain them, so check how the coefficients and the",
        "transported treatment effect change under other priors")
}

#' Print the identification report
#' @param likelihood The aggregate rows' likelihood (`.agd_row_likelihood()`).
#' @noRd
.print_identification <- function(x, covs, likelihood = NULL) {
  cat("\nComparator identification (relaxed model)\n\n")
  survival <- identical(x$family, "survival")
  cat(sprintf("%s %d (%d distinct)\n", if (survival) {
    "Aggregate arms:     "
  } else {
    "Aggregate rows:     "
  }, x$n_rows, x$n_distinct))
  cat(sprintf("Covariates:          %d (%s)\n", x$n_cov,
              paste(covs, collapse = ", ")))
  needed <- if (survival) "Arms needed" else "Rows needed"
  cat(sprintf("%s (K + 1): %d\n", needed, x$n_rows_needed))
  if (survival) {
    .print_survival_shapes(x$shapes, x$aux_by, x$baseline)
    .print_shape_regression_identification(x$shape_regression)
  }
  cat(sprintf("Spectral dimension:  %.2f of %d (eff_dim)\n", x$eff_dim, x$n_cov))
  cat(sprintf("Balance (cond_inv):  %.4f\n", x$cond_inv))
  cat(sprintf("Spread (IPD SDs):    %.4g\n\n", x$spread))
  verdict <- if (survival) {
    .survival_classic_verdict(x)
  } else if (!is.null(x$merged)) {
    paste0("NOT IDENTIFIED: ", x$merged, ", supply jointly defined ",
           "subgroup rows, or use model = \"spfa\".")
  } else if (x$n_distinct < x$n_rows_needed) {
    sprintf(paste0("WEAK: %d distinct aggregate row(s) cannot separate the %d ",
                   "comparator parameters", .row_count_means_only(likelihood),
                   "; supply jointly defined subgroup rows or use ",
                   "model = \"spfa\"."),
            x$n_distinct, x$n_rows_needed)
  } else if (x$diagnostic_scope == "descriptive") {
    paste("DESCRIPTIVE ONLY: under a nonlinear link the subgroup means do not",
          "determine the likelihood geometry, so the spread reported above",
          "neither flags nor clears identification.")
  } else if (x$cond_inv < 0.2) {
    paste("WEAK: the subgroup means lie close to a lower-dimensional set, as",
          "when subgroups are reported one variable at a time, so some",
          "comparator coefficients are barely separated.")
  } else if (!.at_least(x$spread, 0.05)) {
    sprintf(paste("WEAK: the subgroup means sit within %.3g IPD SD of their",
                  "center, so every comparator slope rests on a short lever."),
            x$spread)
  } else {
    paste("NOT FLAGGED: the row count, balance and spread are above the",
          "screening values. This does not establish identification.")
  }
  cat(strwrap(paste(verdict, "Confirm with the coefficient posterior and",
                    "prior_sensitivity()."), width = 78), sep = "\n")
  .print_joint_identification(x$joint)
  invisible(x)
}

#' Print what the cells of each joint arm tell about the slopes
#' @param joint `.joint_identification()`, or `NULL`.
#' @noRd
.print_joint_identification <- function(joint) {
  if (is.null(joint) || !nrow(joint)) return(invisible())
  cat("\nJoint arms (read by their margins; their cells are not rows):\n")
  for (i in seq_len(nrow(joint))) {
    j <- joint[i, ]
    cat(strwrap(sprintf(paste0(
      "%s: %d margins of %d cells; cell design rank %d of %d%s; local ",
      "Jacobian of the expected event margins rank %d, singular values ",
      "%.3g to %.3g."
    ), j$arm, j$n_margin, j$n_cell, j$cell_rank, j$n_par,
    if (is.na(j$aliased)) "" else sprintf(", aliased: %s", j$aliased),
    j$jacobian_rank, j$jacobian_min_sv, j$jacobian_max_sv),
    width = 76, prefix = "  ", initial = "  "), sep = "\n")
  }
  invisible()
}


#' Does the realized integration design reproduce the declared one?
#'
#' Compares each row's realized integration means with its declared
#' `<covariate>_mean` values, in reference SDs. A finite grid misses its
#' declared mean by a few hundredths of an SD, while a `distr()` that ignores
#' its row misses by the whole distance to whatever it was given, so a quarter
#' of an SD separates the two. `TRUE` when there is nothing to compare, or
#' when the two cannot be compared (with a warning).
#'
#' @param declared Matrix of declared mean profiles, rows by covariates.
#' @param realized Matrix of realized integration means, or `NULL`.
#' @param ref_sd Reference SD per covariate; `NULL` falls back to each
#'   declared column's range.
#' @param max_location_gap Largest per-row distance, in reference SDs, that
#'   still counts as a match.
#' @noRd
.realized_matches_declared <- function(declared, realized, ref_sd = NULL,
                                       max_location_gap = 0.25) {
  if (is.null(realized)) return(TRUE)
  if (!identical(dim(declared), dim(realized))) {
    warning("The realized integration means could not be compared with the ",
            "declared aggregate means because the two have different shapes; ",
            "the declared columns are reported unchecked.", call. = FALSE)
    return(TRUE)
  }
  scale_by <- if (is.null(ref_sd)) {
    apply(declared, 2L, function(col) {
      s <- diff(range(col))
      if (!is.finite(s) || s <= 0) s <- max(abs(col))
      if (!is.finite(s) || s <= 0) s <- 1
      s
    })
  } else {
    s <- as.numeric(ref_sd)
    s[!is.finite(s) | s <= 0] <- 1
    s
  }
  gap <- sweep(as.matrix(realized) - as.matrix(declared), 2L, scale_by, "/")
  if (!all(is.finite(gap))) {
    warning("The realized integration means could not be compared with the ",
            "declared aggregate means because one of them is not finite; ",
            "the declared columns are reported unchecked.", call. = FALSE)
    return(TRUE)
  }
  all(sqrt(rowSums(gap^2)) <= max_location_gap)
}


#' Which slope parameters of a layout do the data identify?
#'
#' Every row is a covariate profile: a patient's values, or an aggregate
#' row's profile as its likelihood term reads it (see
#' `.identification_design()`). Profiles are centered within their
#' intercept, which removes what the intercept absorbs, and scaled by each
#' covariate's SD over all rows. Column `p` of the resulting design holds the centered covariate
#' of every row whose slope group uses parameter `p`. A parameter is
#' identified when dropping its column lowers the numerical rank of the
#' design (tolerance `max(dim) * eps * largest singular value`, as
#' `.profile_numeric_rank()` uses). This is the geometry of the linear
#' predictor at the row means. Under the identity link of the normal family
#' it is exact. Under any other link an aggregate row's likelihood also
#' depends on the spread of its integration points, so a parameter the row
#' means do not identify is reported as not identified only when
#' `.slope_alias_test()` demonstrates an alias, and as not established
#' (`identified` `NA`) otherwise. Hierarchical intercepts are treated as one
#' fixed intercept per arm.
#'
#' @param data An `mlumr_data` object.
#' @param layout An `mlumr_layout` (from `.layout_skeleton()` or
#'   `.build_layout()`).
#' @param link The link of the fit; `NULL` takes the family default.
#' @param design The design, from `.identification_design()`.
#' @param aux_by,baseline For survival data: the shape groups, and
#'   `.identification_baseline()`.
#' @param surv The baseline of a survival fit,
#'   `.survival_baseline_model()`; `NULL` for data.
#' @return A data frame, one row per slope parameter, in parameter order:
#'   \describe{
#'     \item{`parameter`}{Integer: the slope parameter (1 to `n_slope_par`).}
#'     \item{`group`, `label`}{The slope group using it and its label; `NA`
#'       for a parameter every group shares when there are several groups.}
#'     \item{`covariate`}{Character.}
#'     \item{`shared`}{Logical: every slope group uses it.}
#'     \item{`n_ipd`, `n_agd`}{Integer: patients and aggregate rows whose
#'       slope group uses it.}
#'     \item{`identified`}{Logical: `TRUE` when the patients or the row means
#'       identify it, `FALSE` for a demonstrated alias, `NA` when the row
#'       means do not identify it and no alias is demonstrated.}
#'     \item{`reason`}{Character, `NA` when identified. For `FALSE`: the
#'       intercepts each hold a single row; the covariate does not vary
#'       within any intercept; the informing rows span fewer directions than
#'       the group has slopes; or integration merged the rows. For `NA`: what
#'       the rows may still carry (`.not_established_reason()`).}
#'   }
#' @noRd
.identification_table <- function(data, layout, link = NULL,
                                  design = .identification_design(data,
                                                                  layout,
                                                                  link),
                                  aux_by = NULL, baseline = NULL,
                                  surv = NULL) {
  covs <- data$covariates
  z <- design$z
  tol <- design$tol
  is_ipd <- design$is_ipd
  mu <- design$mu
  group <- design$group
  map <- layout$slope_map
  n_par <- layout$n_slope_par
  rank_of <- function(m) .design_rank(m, tol)
  full <- rank_of(z)
  aliased <- .slope_alias_test(data, layout, design, link)
  realized <- .realized_alias_test(data, layout, design, link)
  rows_likelihood <- .agd_row_likelihood(data, layout$agd_likelihood)

  if (identical(data$family, "survival")) {
    reports <- .survival_reports_settle(data, layout, aux_by %||% ".study",
                                        surv, baseline)
  }

  ord <- design$ordered
  sys <- design$verdicts
  if (!is.null(sys)) {
    # A numerical alias is a candidate; `sys$alias()` says whether it is
    # confirmed exactly.
    candidate <- function(p) sys$alias(p) != "none"
    aliased <- candidate
    if (!is.null(realized)) realized <- candidate
  }
  if (!is.null(ord)) {
    # Ordered rows: the first order system with the cut points, and the
    # alias test at the points of the units the nuisance does not absorb.
    aliased <- ord$aliased
    realized <- if (is.null(ord$l0_realized)) NULL else ord$aliased
  }
  rows <- lapply(seq_len(n_par), function(p) {
    groups <- which(apply(map == p, 1L, any))
    j <- which(apply(map == p, 2L, any))
    shared <- length(groups) == nrow(map)
    informing <- group %in% groups
    identified <- if (is.null(ord)) {
      full - rank_of(z[, -p, drop = FALSE]) == 1L
    } else {
      ord$l0(p)
    }
    # A floating point rank that calls the slope identified must clear the
    # rounding bound; otherwise the verdict is not established.
    weak <- is.null(ord) && identified && !.column_separated(z, p)
    reason <- NA_character_
    one_label <- !shared || nrow(map) == 1L
    ordered <- if (!is.null(ord)) {
      .ordered_verdict(ord, p, .slope_words(covs[[j]], if (one_label) {
        rownames(map)[groups[[1L]]]
      }), .absorbed_by(length(unique(mu[informing])),
                       all(abs(z[informing, p]) <= tol)))
    }
    if (!is.null(ordered)) {
      identified <- ordered$identified
      reason <- ordered$reason
      if (isFALSE(identified) && ord$aliased(p)) {
        reason <- .merged_reason(design, p, j, covs, groups) %||% reason
      }
    } else if (weak) {
      identified <- NA
      reason <- .rounding_scale_reason(.slope_words(
        covs[[j]], if (one_label) rownames(map)[groups[[1L]]]
      ))
    } else if (identified && !is.null(realized) && realized(p)) {
      identified <- FALSE
      reason <- .realized_alias_reason(data, layout, p, j)
    } else if (identified && !is.null(design$z_realized) &&
                 !.identified_realized(design, ord, p)) {
      # The declared means separate the slope and the realized means do
      # not: the points may, but that is not established.
      identified <- NA
      reason <- sprintf(paste(
        "The declared means separate the `%s` slope%s, but the means of the",
        "rows' integration points do not, as when a coarse grid realizes one",
        "proportion of a binary covariate in rows declared with different",
        "ones. The points may still separate it, weakly; increase `n_int`,",
        "or check how the slope and the transported treatment effect change",
        "under other priors or a shared slope."
      ), covs[[j]], if (one_label) {
        paste(" for group", rownames(map)[groups[[1L]]])
      } else {
        ""
      })
    } else if (!identified) {
      merged <- .merged_reason(design, p, j, covs, groups)
      if (aliased(p)) {
        reason <- merged %||%
          .unidentified_reason(z, p, informing, mu, map, groups, tol, rank_of)
      } else {
        identified <- NA
        reason <- .not_established_reason(
          data, covs[[j]], if (one_label) rownames(map)[groups[[1L]]],
          from_intercepts = max(abs(z[informing, p])) <= tol,
          n_intercepts = length(unique(mu[informing])), merged = merged,
          likelihood = rows_likelihood
        )
      }
    }
    # A survival slope is refused only when the stored values confirm the
    # alias exactly; a numerical alias alone is not established.
    if (isFALSE(identified) && identical(data$family, "survival") &&
          !.survival_slope_alias_exact(data, layout, p)) {
      identified <- NA
      reason <- sprintf(paste(
        "The rows nearly fail to separate the `%s` slope%s; their design is",
        "close to an alias, which the stored values do not confirm exactly."
      ), covs[[j]], if (one_label) {
        paste(" for group", rownames(map)[groups[[1L]]])
      } else {
        ""
      })
    }
    # The reports must also settle the slope beside the baseline.
    if (isTRUE(identified) && identical(data$family, "survival") &&
          !reports$slope(p)) {
      identified <- NA
      reason <- .few_reports_reason(.slope_words(
        covs[[j]], if (one_label) rownames(map)[groups[[1L]]]
      ))
    }
    if (!is.null(sys)) {
      checked <- .certified_verdict(sys, p, identified, reason,
                                    .slope_words(covs[[j]], if (one_label) {
                                      rownames(map)[groups[[1L]]]
                                    }))
      identified <- checked$identified
      reason <- checked$reason
    }
    short <- if (!is.null(ord) && is.na(identified)) ord$count(p)
    if (!is.null(short)) {
      free <- short$n - short$e
      reason <- paste0(reason, sprintf(paste(
        " Its rows report %d numbers for %d unknowns (its own slopes whose",
        "covariates vary, and the intercepts and free cut points only they",
        "reach, counted by their rank), so the information is short by at",
        "least %d %s at every value of the parameters, and these slopes",
        "cannot be determined together."
      ), short$e, short$n, free, if (free == 1L) "direction" else
        "directions"))
    }
    if (!isTRUE(identified) && identical(data$family, "survival")) {
      reason <- .survival_slope_reason(data, layout, design, p, groups,
                                       reason, aux_by %||% ".study",
                                       established = !is.na(identified),
                                       baseline = baseline)
    }
    data.frame(
      parameter = p,
      group = if (one_label) groups[[1L]] else NA_integer_,
      label = if (one_label) rownames(map)[groups[[1L]]] else NA_character_,
      covariate = covs[[j]],
      shared = shared,
      n_ipd = sum(informing & is_ipd),
      n_agd = sum(informing & !is_ipd),
      identified = identified,
      reason = reason,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  # Read by `.stop_unidentified()`, whose survival reasons are sentences.
  if (identical(data$family, "survival")) attr(out, "survival") <- TRUE
  out
}

#' Do the means of the rows' points identify parameter `p`?
#' @param ord `design$ordered`, or `NULL` for the design of one mean per
#'   row.
#' @noRd
.identified_realized <- function(design, ord, p) {
  if (is.null(ord)) {
    z <- design$z_realized
    return(.identified_on(z, p, design$tol_realized) &&
             .column_separated(z, p))
  }
  ord$l0_realized(p)
}

#' The design the identification of a layout is judged on
#'
#' Every row is a covariate profile, patients first: a patient's values, or
#' the profile the likelihood gives an aggregate row. Profiles are centered
#' within a set of rows (each intercept, or each arm), then scaled by each
#' covariate's SD over all rows, and spread into one column per slope
#' parameter.
#'
#' An aggregate row's profile is what its likelihood term reads, once there
#' are integration points. Under the identity link of the normal family the
#' term reads the mean of the row's integration points, so that mean is the
#' profile. Under every other link and family the term reads the whole point
#' set; the declared means are kept as the profile, as before, except that
#' rows of one intercept whose point sets are equal (`.agd_grid_keys()`)
#' have one likelihood profile, so they take the declared means of the first
#' of them. Without integration points the declared means are used.
#' @param link The link of the fit; `NULL` takes the family default.
#' @return A list: `z` (centered within each intercept) and `z_arm`
#'   (centered within each arm), matrices of one row per profile and one
#'   column per slope parameter; `tol`, the numerical tolerance taken from
#'   the largest singular value of `z`; per row `mu` (intercept), `arm`,
#'   `group` (slope group) and `is_ipd`; and, when the profiles differ from
#'   the declared means, `z_declared` and `tol_declared`, the same design on
#'   the declared means, and `profiles` (`.agd_likelihood_profiles()`);
#'   with points under a link other than the normal identity link,
#'   `z_realized` and `tol_realized`, the design on the means of each row's
#'   points, which a slope the declared means identify must also be
#'   identified on.
#' @noRd
.identification_design <- function(data, layout, link = NULL) {
  covs <- data$covariates
  n_ipd <- length(layout$mu_ipd)
  ipd_x <- if (n_ipd) as.matrix(data$ipd$data[, covs, drop = FALSE])
  jr <- .joint_design_rows(data)
  idx <- .joint_expand_index(length(layout$mu_agd), data, jr)
  declared <- if (length(layout$mu_agd)) {
    .joint_expand_profiles(.agd_declared_means(data, covs), data, jr)
  }
  mu <- c(layout$mu_ipd, layout$mu_agd[idx])
  arm <- c(layout$arm_ipd, layout$arm_agd[idx])
  group <- layout$slope_of_mu[mu]
  scale_sd <- apply(rbind(ipd_x, declared), 2L, stats::sd)
  scale_sd[!is.finite(scale_sd) | scale_sd <= 0] <- 1
  map <- layout$slope_map
  stack <- function(agd_x) {
    x <- rbind(ipd_x, agd_x)
    storage.mode(x) <- "double"
    colnames(x) <- covs
    x
  }
  spread <- function(x, by) {
    .spread_design(x, by, group, map, layout$n_slope_par, scale_sd)
  }
  tol_of <- function(z) {
    max(dim(z)) * .Machine$double.eps * max(c(.design_singular_values(z), 0))
  }
  profiles <- .agd_likelihood_profiles(data, layout, link, declared)
  x <- stack(if (is.null(profiles)) declared else profiles$x)
  z <- spread(x, mu)
  out <- list(z = z, z_arm = spread(x, arm), tol = tol_of(z), mu = mu,
              arm = arm, group = group, is_ipd = seq_len(nrow(x)) <= n_ipd,
              scale_sd = scale_sd,
              study_agd = as.character(data$agd$data[[".study"]])[idx],
              src_agd = idx,
              input_agd = .agd_input_rows(data$agd$data, idx),
              text_agd = c(.agd_row_text(
                data$agd$data, seq_along(data$agd$data[[".study"]])
              ), jr$text))
  if (!is.null(profiles) && !identical(profiles$x, declared)) {
    out$z_declared <- spread(stack(declared), mu)
    out$tol_declared <- tol_of(out$z_declared)
    out$profiles <- profiles
  }
  if (!is.null(profiles) && !profiles$linear) {
    # The means the points realize, which a coarse grid of a binary
    # covariate can make equal where the declared means differ.
    out$z_realized <- spread(stack(profiles$realized), mu)
    out$tol_realized <- tol_of(out$z_realized)
  }
  # Ordered rows of three or more categories: the rule of their reported
  # boundaries, intercepts and cut points.
  out$ordered <- if (length(layout$mu_agd)) {
    .ordered_slope_rule(data, layout,
                        if (is.null(profiles)) declared else profiles$x,
                        declared, profiles$realized, scale_sd)
  }
  # The certificates of `TRUE` and the exact alias test of `FALSE`.
  out$verdicts <- .verdict_systems(data, layout, link, declared, scale_sd)
  if (!is.null(out$verdicts) && !is.null(out$ordered)) {
    alias <- out$verdicts$alias
    out$ordered$aliased_numeric <- out$ordered$aliased
    out$ordered$aliased <- function(p) alias(p) != "none"
  }
  out
}

#' The profile the likelihood gives each aggregate row
#'
#' See `.identification_design()`.
#' @param declared The declared means, one row per aggregate row.
#' @return `NULL` when there are no integration points, else a list: `x`,
#'   the profiles; `declared` and `realized` (the means of each row's
#'   integration points); `key`, one key per row of its point set and,
#'   where it counts, its follow-up time (`.agd_row_keys()`); `linear`;
#'   `n_int`; and `remedy`
#'   (`.merged_remedy()`).
#' @noRd
.agd_likelihood_profiles <- function(data, layout, link, declared) {
  x_int <- data$integration_points
  if (is.null(declared) || is.null(x_int) || length(dim(x_int)) != 3L) {
    return(NULL)
  }
  family <- data$family %||% "binomial"
  linear <- family == "normal" &&
    identical(check_link(family, link)$link, "identity")
  jr <- .joint_design_rows(data)
  realized <- .joint_expand_profiles(
    .agd_realized_profiles(data, data$covariates), data, jr
  )
  key <- .agd_row_keys(data, x_int)
  mu <- layout$mu_agd[.joint_expand_index(length(layout$mu_agd), data, jr)]
  # Rows on one point set share a profile whatever their follow-up times,
  # which inform the slope only through the alias test.
  grid <- paste(mu, .joint_expand_keys(
    .agd_grid_keys(x_int, .grid_counts(data, x_int)), data, jr
  ), sep = "\n")
  first <- match(grid, grid)
  x <- if (linear) realized else declared[first, , drop = FALSE]
  dimnames(x) <- dimnames(declared)
  ref_sd <- .reference_covariate_sds(data)
  list(x = x, declared = declared, realized = realized, key = key,
       linear = linear, n_int = dim(x_int)[[2L]],
       remedy = .merged_remedy(declared, realized, ref_sd))
}

#' Why a slope parameter is not identified: integration merged its rows
#'
#' When the declared means identify parameter `p` and the likelihood
#' profiles do not, integration merged rows that the declared means keep
#' apart: rows of one intercept in the parameter's slope groups whose
#' declared means of its covariate differ and whose realized means of it
#' (identity link) or whole point sets (other links) are equal. Names those
#' rows, their declared and realized means, and the remedies.
#' @return A character reason, or `NULL` when this is not the cause.
#' @noRd
.merged_reason <- function(design, p, j, covs, groups) {
  prof <- design$profiles
  if (is.null(prof)) return(NULL)
  tol <- design$tol_declared
  rank_of <- function(m) .design_rank(m, tol)
  z <- design$z_declared
  if (rank_of(z) - rank_of(z[, -p, drop = FALSE]) != 1L) return(NULL)
  agd <- !design$is_ipd
  rows <- which(design$group[agd] %in% groups)
  same <- if (prof$linear) sprintf("%.17g", prof$realized[, j] + 0) else
    prof$key
  set <- paste(design$mu[agd], same, sep = "\n")
  what <- character(0)
  for (s in unique(set[rows])) {
    r <- rows[set[rows] == s]
    if (length(unique(prof$declared[r, j])) < 2L) next
    what <- c(what, .merged_rows_text(
      design$text_agd[r], paste(unique(design$study_agd[r]), collapse = ", "),
      covs[[j]],
      prof$declared[r, j, drop = FALSE], prof$realized[r, j, drop = FALSE],
      prof$n_int, same_points = !prof$linear
    ))
  }
  if (!length(what)) return(NULL)
  paste0("integration merged ", paste(what, collapse = "; "),
         ", so the likelihood cannot tell them apart; ", prof$remedy,
         ", or share this slope")
}

#' The remedy for rows that integration merged
#'
#' A grid too coarse for the declared means needs more points. A grid that
#' does not reproduce the declared means at all (a `distr()` that ignores its
#' row, as `.realized_matches_declared()` judges it) needs its distributions
#' fixed; more points would not help.
#' @return A clause.
#' @noRd
.merged_remedy <- function(declared, realized, ref_sd) {
  if (suppressWarnings(.realized_matches_declared(declared, realized,
                                                  ref_sd))) {
    "use more integration points (`n_int` in add_integration())"
  } else {
    paste0("check that each `distr()` reads its row's summaries, since the ",
           "integration points do not reproduce the declared means")
  }
}

#' Name aggregate rows that integration merged
#'
#' Shared by the several-treatment reason and the two-treatment check, so
#' both name merged rows the same way.
#' @param rows Aggregate row numbers.
#' @param study Their study, or `NULL` to leave it out.
#' @param covs The covariates whose declared means differ between the rows.
#' @param declared,realized Their declared means and the means of their
#'   integration points, rows by `covs`.
#' @param n_int Integration points per row.
#' @param same_points The rows share their whole point set, rather than only
#'   its means.
#' @return A phrase such as "aggregate rows 1 and 2 (study S), declared
#'   `x` means 0.3 and 0.35, realized 0.297 and 0.297 on 64 integration
#'   points".
#' @noRd
.merged_rows_text <- function(rows, study, covs, declared, realized, n_int,
                              same_points) {
  fmt <- function(v) .and_list(as.character(signif(v, 6L)))
  means <- vapply(seq_along(covs), function(j) {
    sprintf("declared `%s` means %s, realized %s", covs[[j]],
            fmt(declared[, j]), fmt(realized[, j]))
  }, character(1))
  sprintf("aggregate rows %s%s, %s on %s%d integration points",
          .and_list(as.character(rows)),
          if (is.null(study)) "" else sprintf(" (study %s)", study),
          paste(means, collapse = ", "), if (same_points) "the same " else "",
          n_int)
}

#' Did integration merge two-treatment aggregate rows under the identity link?
#'
#' Under the identity link of the normal family an aggregate row's
#' likelihood reads the mean of its integration points. When those means
#' span fewer directions than the declared means do, and fewer than the
#' `K + 1` the comparator needs, integration lost a direction the declared
#' design has.
#' @param data An `mlumr_data` object of two treatments.
#' @return `NULL` when integration lost no needed direction, else a list:
#'   `text`, naming the rows whose integration means are equal while their
#'   declared means differ, with both, or saying the directions were lost
#'   when no two rows are equal; `rank_realized` and `rank_declared`, the
#'   numerical ranks including the intercept; and `remedy`
#'   (`.merged_remedy()`).
#' @noRd
.classic_merged_rows <- function(data) {
  x_int <- data$integration_points
  covs <- data$covariates
  agd <- data$agd$data
  mean_cols <- paste0(covs, "_mean")
  if (is.null(x_int) || length(dim(x_int)) != 3L ||
        !all(mean_cols %in% names(agd))) {
    return(NULL)
  }
  declared <- .agd_declared_means(data, covs)
  if (!all(is.finite(declared))) return(NULL)
  colnames(declared) <- covs
  realized <- .agd_realized_profiles(data, covs)
  ref_sd <- apply(as.matrix(data$ipd$data[, covs, drop = FALSE]), 2L,
                  stats::sd)
  rank_realized <- .profile_numeric_rank(realized, ref_sd)
  rank_declared <- .profile_numeric_rank(declared, ref_sd)
  if (rank_realized >= length(covs) + 1L || rank_realized >= rank_declared) {
    return(NULL)
  }
  exact <- matrix(sprintf("%.17g", realized + 0), nrow(realized))
  key <- apply(exact, 1L, paste, collapse = "\r")
  what <- character(0)
  for (k in unique(key[duplicated(key)])) {
    r <- which(key == k)
    differ <- apply(declared[r, , drop = FALSE], 2L,
                    function(v) length(unique(v)) > 1L)
    if (!any(differ)) next
    what <- c(what, .merged_rows_text(
      .agd_row_text(agd, r), NULL, covs[differ],
      declared[r, differ, drop = FALSE],
      realized[r, differ, drop = FALSE], dim(x_int)[[2L]],
      same_points = FALSE
    ))
  }
  text <- if (length(what)) {
    paste0("integration merged ", paste(what, collapse = "; "),
           ", so the likelihood cannot tell them apart")
  } else {
    sprintf(paste0("the means of the integration points span %d directions ",
                   "where the declared means span %d"),
            rank_realized, rank_declared)
  }
  list(text = text, rank_realized = rank_realized,
       rank_declared = rank_declared,
       remedy = .merged_remedy(declared, realized, ref_sd))
}

#' Center rows on the first row of their set
#'
#' Subtracting the set's first row rather than its mean removes the
#' constant direction exactly: two stored values within a factor of two of
#' each other differ by an exactly representable number (Sterbenz), so a
#' covariate constant within the set gives exact zeros however large its
#' location, and any other difference carries a relative error of at most
#' one rounding.
#' @param x A numeric matrix, the rows of one set.
#' @noRd
.center_on_first <- function(x) {
  if (!nrow(x)) return(x)
  sweep(x, 2L, x[1L, ], "-")
}

#' Center rows on their mean, the constant direction removed exactly
#'
#' The differences from the first row (`.center_on_first()`), centered on
#' their mean: the rounding of that mean is relative to the spread of the
#' rows, not their location, and a constant column gives exact zeros.
#' @noRd
.center_exact <- function(x) {
  d <- .center_on_first(x)
  if (!nrow(d)) return(d)
  sweep(d, 2L, colMeans(d))
}

#' Is column `p` of `z` separated from the others by more than rounding?
#'
#' The distance of the column from the span of the other columns, against
#' a bound on what rounding can produce when the column lies in that span:
#' if `z[, p] = z[, -p] w` exactly, the computed residual of a backward
#' stable least squares solve is of order `max(dim) * eps * (||z[, p]|| +
#' ||z[, -p]|| ||w||)`. The bound takes the computed `w` and a factor of
#' 16; a column that does not clear it is not certified separated. Every
#' slope that the floating point rank calls identified must clear it, so
#' that such a verdict is a lower bound on the rank with a stated margin.
#' @noRd
.column_separated <- function(z, p) {
  zp <- z[, p]
  others <- z[, -p, drop = FALSE]
  size <- function(v) sqrt(sum(v^2))
  if (!length(others) || all(others == 0)) {
    res <- zp
    w <- 0
    spread <- 0
  } else {
    q <- qr(others, tol = max(dim(z)) * .Machine$double.eps)
    res <- qr.resid(q, zp)
    w <- qr.coef(q, zp)
    w[is.na(w)] <- 0
    spread <- max(svd(others, nu = 0L, nv = 0L)$d)
  }
  bound <- 16 * max(dim(z)) * .Machine$double.eps *
    (size(zp) + spread * size(w))
  size(res) > bound
}

#' The reason of a slope separated only at the scale of rounding
#' @param slope The slope's words (`.slope_words()`).
#' @noRd
.rounding_scale_reason <- function(slope) {
  sprintf(paste(
    "%s is separated from the intercepts and the other slopes only by",
    "differences at the scale of rounding: over the patients and the",
    "integration points its covariate is nearly, not exactly, a",
    "combination of the others, so the rows inform it at best weakly.",
    "Check how the slope and the transported treatment effect change",
    "under other priors or a shared slope."
  ), paste0(toupper(substr(slope, 1L, 1L)), substring(slope, 2L)))
}

#' Center covariate rows within sets and spread them into slope columns
#'
#' @param x Covariate rows, one column per covariate.
#' @param by The set of each row (its intercept, or its arm).
#' @param group The slope group of each row.
#' @param map The layout's slope map, group by covariate.
#' @param n_par The number of slope parameters.
#' @param scale_sd The SD each covariate is divided by.
#' @return A matrix, one row per row of `x` and one column per parameter.
#' @noRd
.spread_design <- function(x, by, group, map, n_par, scale_sd) {
  for (a in unique(by)) {
    x[by == a, ] <- .center_exact(x[by == a, , drop = FALSE])
  }
  x <- sweep(x, 2L, scale_sd, "/")
  z <- matrix(0, nrow(x), n_par)
  for (j in seq_len(ncol(x))) {
    z[cbind(seq_len(nrow(x)), map[group, j])] <- x[, j]
  }
  z
}

#' Singular values and numerical rank of an identification design
#'
#' A design with no rows or no columns, such as the design left after
#' dropping the only slope column, has no singular values and rank 0.
#' @param m A numeric matrix.
#' @noRd
.design_singular_values <- function(m) {
  if (!length(m)) return(numeric(0))
  svd(m, nu = 0L, nv = 0L)$d
}

#' Is parameter `p` identified in design `z`?
#' @noRd
.identified_on <- function(z, p, tol) {
  .design_rank(z, tol) - .design_rank(z[, -p, drop = FALSE], tol) == 1L
}

#' The numerical rank of `m`: its singular values above `tol`
#' @noRd
.design_rank <- function(m, tol) {
  sum(.design_singular_values(m) > tol)
}

#' Is the slope aliased in the likelihood itself?
#'
#' Called for a slope parameter the row means do not identify. Under the
#' identity link of the normal family the row means are what the likelihood
#' reads, so that verdict is exact; so it is for data without integration
#' points, which are judged on their declared means as before. Otherwise the
#' test is exact at the level of patients and integration points: the slope
#' is aliased when a change of it, with the intercepts and other slopes
#' moving, leaves the linear predictor unchanged at every patient and every
#' integration point. Each patient and each integration point is a row,
#' centered within its intercept, as the row profiles are in
#' `.identification_design()`.
#'
#' Where an aggregate row's likelihood reads only the mean outcome over its
#' points (every likelihood but those of `.agd_rows_match_variance()`), an
#' intercept with no patients whose rows all share one point set gives one
#' mean constraint, which the intercept absorbs whatever the slopes; its
#' points are left out first. Where the row's variance is also matched, its
#' points stay: their spread can constrain the slope. Before there are
#' points, the declared distributions stand for them
#' (`.declared_alias_test()`).
#' @return A function of a parameter number, `TRUE` when the parameter is
#'   aliased.
#' @noRd
.slope_alias_test <- function(data, layout, design, link) {
  realized <- .realized_alias_test(data, layout, design, link)
  if (!is.null(realized)) return(realized)
  family <- data$family %||% "binomial"
  if (!length(layout$mu_agd) ||
        (family == "normal" &&
           identical(check_link(family, link)$link, "identity"))) {
    return(function(p) TRUE)
  }
  .declared_alias_test(data, layout)
}

#' The alias test at the patients and integration points
#'
#' See `.slope_alias_test()`. It is exact whenever there are integration
#' points and a link other than the identity link of the normal family, so
#' it also overrules a slope the declared row means identify: a covariate
#' that takes one value over the realized points of the rows that would
#' inform its slope cannot be identified on those rows.
#' @return `NULL` without integration points or aggregate rows, or under the
#'   identity link of the normal family; else a function of a parameter
#'   number, `TRUE` when the parameter is aliased.
#' @noRd
.realized_alias_test <- function(data, layout, design, link) {
  x_int <- data$integration_points
  family <- data$family %||% "binomial"
  mu_agd <- layout$mu_agd
  if (length(dim(x_int)) != 3L || !length(mu_agd) ||
        (family == "normal" &&
           identical(check_link(family, link)$link, "identity"))) {
    return(NULL)
  }
  variance <- .agd_rows_read_spread(
    .agd_row_likelihood(data, layout$agd_likelihood)
  )
  covs <- data$covariates
  keep <- rep(TRUE, length(mu_agd))
  joint <- .joint_rows(data$agd$data)
  if (!variance) {
    key <- .agd_row_keys(data, x_int)[seq_along(mu_agd)]
    for (a in setdiff(unique(mu_agd), layout$mu_ipd)) {
      rows <- mu_agd == a
      # A joint arm's margins constrain more than one mean.
      if (length(unique(key[rows])) == 1L && !any(which(rows) %in% joint)) {
        keep[rows] <- FALSE
      }
    }
  }
  n_int <- dim(x_int)[[2L]]
  # A joint arm enters through the points of its cells.
  sets <- lapply(which(keep), function(k) {
    if (k %in% joint) {
      cl <- data$joint_cells[[as.character(k)]]
      use <- which(cl$q > 0)
      return(do.call(rbind, lapply(use, function(c) {
        matrix(cl$X[c, , covs], cl$n_int, length(covs))
      })))
    }
    matrix(x_int[k, , ], n_int, length(covs))
  })
  points <- do.call(rbind, c(list(matrix(0, 0L, length(covs))), sets))
  x <- rbind(if (length(layout$mu_ipd)) {
    as.matrix(data$ipd$data[, covs, drop = FALSE])
  }, points)
  storage.mode(x) <- "double"
  mu <- c(layout$mu_ipd, rep(mu_agd[keep], vapply(sets, nrow, integer(1))))
  z <- .spread_design(x, mu, layout$slope_of_mu[mu], layout$slope_map,
                      layout$n_slope_par, design$scale_sd)
  tol <- max(dim(z)) * .Machine$double.eps *
    max(c(.design_singular_values(z), 0))
  full <- .design_rank(z, tol)
  function(p) full - .design_rank(z[, -p, drop = FALSE], tol) != 1L
}

#' Why a slope the declared means identify is aliased at the points
#'
#' The integration points of the rows that inform the slope, with the
#' patients of their intercepts, realize one value of its covariate within
#' each intercept, as a rare binary covariate on a coarse grid does; or the
#' covariate is a combination of the others over them.
#' @return A character reason.
#' @noRd
.realized_alias_reason <- function(data, layout, p, j) {
  x_int <- data$integration_points
  map <- layout$slope_map
  groups <- which(apply(map == p, 1L, any))
  mu <- c(layout$mu_ipd, layout$mu_agd)
  n_ipd <- length(layout$mu_ipd)
  x <- c(if (n_ipd) as.numeric(data$ipd$data[[data$covariates[[j]]]]),
         as.vector(t(x_int[, , j, drop = TRUE])))
  at <- c(seq_len(n_ipd),
          rep(n_ipd + seq_along(layout$mu_agd), each = dim(x_int)[[2L]]))
  use <- layout$slope_of_mu[mu[at]] %in% groups
  one_value <- all(tapply(x[use], mu[at][use],
                          function(v) all(v == v[[1L]])))
  if (one_value) {
    sprintf(paste0("the integration points of its rows realize one value ",
                   "of `%s` within each intercept (%d points a row), so the ",
                   "intercepts absorb the slope whatever the declared means; ",
                   "use more integration points (`n_int` in ",
                   "add_integration()), or share this slope"),
            data$covariates[[j]], dim(x_int)[[2L]])
  } else {
    paste0("over the patients and integration points the covariate is a ",
           "combination of the intercepts and the other covariates, so the ",
           "slope is aliased whatever the declared means")
  }
}

#' Does an aggregate row's likelihood also match its variance?
#'
#' The negative binomial row total, and the binary rows of
#' `agd_likelihood = "binomial2"` or `"binomial_moments"`, take the mean and
#' the variance the row's covariate distribution implies (and
#' `"binomial_exact"` the whole law of the row's strata), so the spread of the row's integration
#' points enters through its size as well as through its mean. Every other
#' likelihood's row reads the mean outcome over its points alone.
#' @param likelihood The rows' likelihood, from `.agd_row_likelihood()`.
#' @noRd
.agd_rows_match_variance <- function(likelihood) {
  likelihood %in% c("negbinomial", "binomial2", "binomial_moments",
                    "binomial_exact")
}

#' Does an aggregate row's likelihood read the spread of its points?
#'
#' The likelihoods that match a row's variance do
#' (`.agd_rows_match_variance()`), and so does a reconstructed survival arm:
#' its curve is the mean over the arm's integration points of the survival
#' at each point's linear predictor, a function of the whole law of the
#' linear predictor over the points and not of its mean alone. Where the
#' rows read the spread, an intercept whose rows share one point set is not
#' absorbed by the intercept, and a slope the row means leave free is not
#' established rather than aliased.
#' @param likelihood The rows' likelihood, from `.agd_row_likelihood()`.
#' @noRd
.agd_rows_read_spread <- function(likelihood) {
  .agd_rows_match_variance(likelihood) || identical(likelihood, "survival")
}

#' Why a slope parameter is not established
#'
#' The row means do not identify the slope and no alias is demonstrated.
#' @param slope_cov The covariate.
#' @param label The slope group's label, `NULL` for a slope every group
#'   shares.
#' @param from_intercepts The row means are explained by the intercepts
#'   alone, rather than by the intercepts and the other slopes.
#' @param n_intercepts Intercepts of the rows that use the slope.
#' @param merged The reason from `.merged_reason()`, or `NULL`.
#' @param likelihood The rows' likelihood, from `.agd_row_likelihood()`.
#' @return Sentences.
#' @noRd
.not_established_reason <- function(data, slope_cov, label, from_intercepts,
                                    n_intercepts, merged,
                                    likelihood = .agd_row_likelihood(data)) {
  slope <- .slope_words(slope_cov, label)
  from <- .absorbed_by(n_intercepts, from_intercepts)
  check <- paste("check how the slope and the transported treatment effect",
                 "change under other priors or a shared slope.")
  out <- if (identical(likelihood, "survival")) {
    .survival_beyond_location(slope, from)
  } else if (.agd_rows_match_variance(likelihood)) {
    sprintf(paste("The aggregate means cannot separate %s from %s. The",
                  "moment-matched variances of its rows may constrain the",
                  "slope, so %s"), slope, from, check)
  } else {
    over <- if (.agd_rows_timed(data)) {
      "integration points or follow-up times"
    } else {
      "integration points"
    }
    sprintf(paste("The declared means cannot separate %s from %s. The means",
                  "the likelihood integrates over the rows' differing",
                  "%s may separate it, weakly, so %s"),
            slope, from, over, check)
  }
  if (is.null(merged)) return(out)
  paste0(out, " ", toupper(substr(merged, 1L, 1L)), substring(merged, 2L), ".")
}

#' A slope parameter in words
#' @param label The slope group's label, `NULL` for a slope every group
#'   shares.
#' @noRd
.slope_words <- function(slope_cov, label) {
  if (is.null(label)) {
    sprintf("the shared `%s` slope", slope_cov)
  } else {
    sprintf("the `%s` slope for group %s", slope_cov, label)
  }
}

#' What explains the row means of a slope the means do not identify
#' @param n_intercepts Intercepts of the rows that use the slope.
#' @param from_intercepts The intercepts alone explain them.
#' @noRd
.absorbed_by <- function(n_intercepts, from_intercepts) {
  paste0(if (n_intercepts == 1L) "its intercept" else "its intercepts",
         if (!from_intercepts) " and the other slopes")
}

#' Warn when the identification table has a parameter not established
#' @noRd
.warn_not_established <- function(table) {
  bad <- table[is.na(table$identified), , drop = FALSE]
  if (!nrow(bad)) return(invisible(TRUE))
  warning(paste(bad$reason, collapse = " "), call. = FALSE)
  invisible(FALSE)
}

#' Why a slope parameter is not identified
#' @noRd
.unidentified_reason <- function(z, p, informing, mu, map, groups, tol,
                                 rank_of) {
  if (max(abs(z[informing, p])) <= tol) {
    per_mu <- tabulate(match(mu[informing], unique(mu[informing])))
    if (all(per_mu == 1L)) {
      return("each intercept of the group holds a single row, which the intercept absorbs")
    }
    return("the covariate does not vary within any intercept of the group")
  }
  block <- sort(unique(as.vector(map[groups, ])))
  if (length(groups) < nrow(map)) {
    shared <- which(apply(map, 2L, function(col) length(unique(col)) == 1L))
    block <- setdiff(block, map[1L, shared])
  }
  sprintf("the rows that inform the group span %d of %d directions",
          rank_of(z[informing, block, drop = FALSE]), length(block))
}

#' Stop when the identification table has an unidentified parameter
#' @noRd
.stop_unidentified <- function(table) {
  bad <- table[table$identified %in% FALSE, , drop = FALSE]
  if (!nrow(bad)) return(invisible(TRUE))
  what <- ifelse(is.na(bad$label),
                 sprintf("shared slope of %s", bad$covariate),
                 sprintf("group '%s', covariate %s", bad$label, bad$covariate))
  if (isTRUE(attr(table, "survival"))) {
    # A survival reason is sentences that name their own ways out.
    stop(paste0("The data do not identify these slopes. ",
                paste(sprintf("%s: %s", .upper_first(what), bad$reason),
                      collapse = " ")), call. = FALSE)
  }
  fmt <- paste0(
    "The data do not identify these slopes: %s. Share them (model = ",
    "\"spfa\"), share them within classes (`slope_class`), relax fewer ",
    "covariates (`relax`), pool the intercepts of a treatment ",
    "(intercepts = \"treatment\"), or add subgroup rows to the aggregate ",
    "studies."
  )
  stop(sprintf(fmt, paste(sprintf("%s (%s)", what, bad$reason),
                          collapse = "; ")), call. = FALSE)
}
