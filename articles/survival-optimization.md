# Survival fits with and without optimization

Survival fits spend most of their time on the comparator likelihood.
Each reconstructed comparator pseudo-individual is integrated over the
covariate distribution of the comparator population ([Phillippo et al.
2026](#ref-Phillippo2025surv); [Chandler and Ishak
2026](#ref-ChandlerIshakMLUMR)), so the comparator contributes one
likelihood term per pseudo-individual and integration point, and the
sampler evaluates all of them, with their gradient, at every leapfrog
step.

Two optimizations reduce this cost. From version 0.2.1 the survival
models compute the comparator linear predictor once per arm instead of
once per pseudo-individual (*predictor reuse*). From version 0.2.2 they
can also keep a single row for each group of tied pseudo-individuals,
weighted by the size of the group (*tie aggregation*). Both are on by
default. Each changes how the log density is computed, not the model and
not the posterior distribution.

This vignette covers three things:

1.  how to choose the optimizations, and when to turn them off;
2.  what each optimization changes in the computation, and why draws can
    still differ in their final digits;
3.  a simulation study that compares the four settings and the models of
    version 0.2.0 per evaluation of the log density, and the settings
    `"all"`, `"reuse"` and `"none"` in complete fits.

## The `optimization` argument

``` r

library(mlumr)

# Every optimization (the default).
fit <- mlumr(dat, distribution = "weibull")
# Predictor reuse alone: the computation of 0.2.1.
fit_021 <- mlumr(dat, distribution = "weibull", optimization = "reuse")
# The computation of releases before 0.2.1.
fit_ref <- mlumr(dat, distribution = "weibull", optimization = "none")
```

The argument takes four values. `"reuse"` turns on predictor reuse and
`"tieagg"` tie aggregation; `"all"`, the default, applies both, and
`"none"` neither. In 0.2.1 the argument was logical, and `TRUE` and
`FALSE` are still accepted with the meaning they had then, `"reuse"` and
`"none"`.

The setting is stored in the fit as `fit$model_controls$optimization`,
and
[`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
refits the model with the same setting. A fit made with 0.2.1 stores
`TRUE` or `FALSE`, which
[`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
reads as `"reuse"` or `"none"`. A fit made with a release before 0.2.1
records no setting;
[`prior_sensitivity()`](https://choxos.github.io/mlumr/reference/prior_sensitivity.md)
refits it with `optimization = "none"`, the computation it used.

The argument affects survival fits only. Binary, continuous, and count
fits ignore it. It is unrelated to Stan’s optimization algorithms: the
posterior distribution is always explored by Markov chain Monte Carlo
sampling.

There are three reasons to choose a setting other than the default:

- to benchmark the optimizations, as in the study below;
- to repeat the computation of 0.2.1 with `optimization = "reuse"`. With
  the same Stan version, compiler, and seed, this reproduces a survival
  fit made with 0.2.1;
- to repeat the computation of a release before 0.2.1 with
  `optimization = "none"`. This reproduces a fit made with such a
  release in the same way, except for the gamma and generalized gamma
  distributions and for evaluations where a cumulative hazard overflows;
  0.2.1 changed those computations to correct their gradients.

Data without tied pseudo-individuals are sent to the sampler unchanged
under every setting, so for them `"all"` computes exactly as `"reuse"`,
and `"tieagg"` exactly as `"none"`.

## What predictor reuse changes

The comparator evidence in a survival fit is reconstructed
pseudo-individual data. The likelihood of each pseudo-individual is
integrated over the covariate distribution of the comparator population,
as in multilevel network meta-regression for general likelihoods
([Phillippo et al. 2026](#ref-Phillippo2025surv)) and its unanchored
form, multilevel unanchored meta-regression ([Chandler and Ishak
2026](#ref-ChandlerIshakMLUMR)). With integration points x\_{a1}, \dots,
x\_{aM} for comparator arm a, the likelihood contribution of
pseudo-individual j, with observed time t_j and event indicator d_j, is

L_j = \frac{1}{M} \sum\_{m=1}^{M} f\\\left(t_j, d_j \mid
\eta\_{am}\right), \qquad \eta\_{am} = \mu\_{C} + x\_{am}^{\top} \beta,

where f is the density or survival function of the chosen distribution,
\mu_C is the comparator intercept, and \beta is the vector of comparator
covariate coefficients.

The linear predictors \eta\_{a1}, \dots, \eta\_{aM} depend on the arm
and the parameters but not on j. Releases before 0.2.1 nevertheless
recomputed them for every pseudo-individual: one product of the M \times
n_B design matrix with the coefficient vector per pseudo-individual and
per evaluation of the log density, where n_B is the number of design
columns. With predictor reuse they are computed once per arm and
evaluation, and shared by all pseudo-individuals in the arm.

Stan computes the gradient of the log density by reverse-mode automatic
differentiation ([Carpenter et al. 2017](#ref-Carpenter2017)), and the
No-U-Turn sampler ([Hoffman and Gelman 2014](#ref-Hoffman2014))
evaluates this gradient at every leapfrog step. Each matrix-vector
product creates M new values in the expression graph, with the
bookkeeping needed to differentiate them, and in the reverse pass
propagates M adjoints into n_B coefficients. Predictor reuse removes all
but one product per arm. It leaves unchanged the n\_{\text{agd}} \times
M likelihood terms f, the likelihood of the index study, and the priors.

The saving per evaluation is therefore the share of the total cost that
the removed products account for. It should be larger when the design is
wider (more covariates, or the relaxed model with its separate
comparator coefficients) and the likelihood terms are inexpensive. It
should be smaller when the likelihood terms or the index study dominate
the cost.

## What tie aggregation changes

Reconstructed comparator data often contain ties. Data reconstructed
from a digitized Kaplan-Meier curve place the events at the times of the
curve’s steps, so pseudo-individuals with an event at the same step
share a time, and trial data are often recorded to the day or to the
month. Two pseudo-individuals in the same arm with the same event
indicator and the same times (the observed time, and where present the
lower bound of an interval and the time of delayed entry) have the same
likelihood contribution L_j.

With tie aggregation,
[`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) keeps one
row for each group g of tied pseudo-individuals and multiplies its
log-likelihood by the group’s size n_g:

\sum\_{j=1}^{n\_{\text{agd}}} \log L_j = \sum\_{g=1}^{G} n_g \log L_g ,

where G is the number of distinct rows. The comparator then contributes
G \times M likelihood terms instead of n\_{\text{agd}} \times M. The
saving per evaluation should follow the share of rows removed, 1 - G /
n\_{\text{agd}}, multiplied by the share of the total cost that the
comparator likelihood terms account for. Censoring at the end of
follow-up makes a tied group even when every event time is distinct.

Rows are merged after the data have been prepared and checked,
immediately before the sampler is called, so centering, the design, the
spline bases, and the checks on the data all see every
pseudo-individual. The fit records which row each pseudo-individual was
merged into, and the pointwise log-likelihood used by
[`calculate_loo()`](https://choxos.github.io/mlumr/reference/calculate_loo.md),
[`calculate_waic()`](https://choxos.github.io/mlumr/reference/calculate_waic.md),
[`calculate_dic()`](https://choxos.github.io/mlumr/reference/calculate_dic.md),
and
[`compare_models()`](https://choxos.github.io/mlumr/reference/compare_models.md)
has one term per pseudo-individual, as without aggregation. When no two
pseudo-individuals are tied the models take the same sum over rows as
without aggregation.

### Same posterior, different final digits

Under every setting the models evaluate the same function. The values
agree, but the sums are formed in a different order. With predictor
reuse the reverse pass adds up the contributions to each coefficient’s
gradient once per arm after summing over pseudo-individuals, instead of
once per pseudo-individual; with tie aggregation the log density adds up
groups instead of pseudo-individuals. Floating-point addition is not
associative, so the log density and its gradient can differ in their
final digits.

The posterior distribution is the same. Under a common seed the draws
coincide until such differences accumulate along the sampler’s
trajectory, which can happen as early as warmup, and they agree in
distribution throughout. The package’s parity tests (`tests/parity/` in
the source repository) compare, for each of 76 test cases, the log
density, its gradient, the parameter transforms, and every generated
quantity against the 0.2.0 models, with predictor reuse on and off and,
for the 24 cases with ties, with tied rows merged and not.

## Simulation design

The study answers four questions:

1.  How much time does predictor reuse save per evaluation of the log
    density and its gradient, the operation repeated at every leapfrog
    step, and how does the saving depend on the distribution, the model,
    the number of comparator pseudo-individuals n\_{\text{agd}}, the
    number of integration points M, and the number of covariates K?
2.  How much more does tie aggregation save when the comparator’s times
    are recorded to the day or to the month, and what does it cost when
    almost every time is distinct?
3.  How much of these savings reaches a complete
    [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) fit?
4.  Did the four settings and the 0.2.0 models give the same values in
    every run?

The questions concern computation time and numerical agreement, not bias
or coverage. The script that ran the study is a development file, kept
in the package repository and not installed with the package:
[`data-raw/simulate_survival_optimization.R`](https://github.com/choxos/mlumr/blob/main/data-raw/simulate_survival_optimization.R).
It writes a manifest beside its results recording the software and
hardware used. The numbers below were read from results files with MD5
digests bbf92c08e8099f636e29bb6ce7a7855a (per-evaluation timings) and
d903b1162763706b9a0af2c37c4a8cb5 (complete fits); a package test
compares these digests against the files in the repository.

### The data

One data-generating mechanism is used throughout, as a benchmark.
Computation time depends mainly on the code path of the fitted model and
on the sample sizes. It also depends on the data values: through the mix
of event and censoring indicators, through branches of the generalized
gamma likelihood that the values of time and of the parameters select,
and, in complete fits, through the sampler’s trajectories. The study
does not vary these systematically.

- An index study of 200 individuals and a comparator cohort of
  n\_{\text{agd}} individuals are generated in the same way.
- The K covariates alternate between continuous (normal, SD 1) and
  binary. The comparator population is shifted by 0.2 on the continuous
  covariates and has prevalence 0.45, against 0.5 in the index
  population, on the binary covariates.
- Event times follow a Weibull proportional hazards model with shape
  1.2, coefficients 0.3, -0.2, 0.15, -0.1, 0.25, and -0.15 (the first K
  of these), a baseline median of about five months, and a conditional
  log hazard ratio of -0.4 for the index treatment.
- Censoring times are independent and exponential with rate 0.02 per
  month, with administrative censoring at 24 months: right censoring
  only, without delayed entry.
- The comparator’s observed times are recorded at one of three
  resolutions: as simulated (*exact*), rounded up to the next day, or
  rounded up to the next month, and at most 24 months. The index study’s
  times are not rounded. The same individuals are used at every
  resolution. Rounding changes the observed times as well as the number
  of ties, and with the M-spline baseline it can move the knots, which
  are placed at quantiles of the observed times, so results at different
  resolutions are for slightly different models. The optimizations are
  compared within each data set and resolution.
- The comparator cohort’s times and event indicators are supplied to
  [`set_agd_surv()`](https://choxos.github.io/mlumr/reference/set_agd_surv.md)
  as its pseudo-individual data, with its realized covariate means,
  standard deviations, and proportions. For computation this is
  equivalent to a digitized Kaplan-Meier curve.
- Integration points come from
  [`add_integration()`](https://choxos.github.io/mlumr/reference/add_integration.md)
  with its default Gaussian copula. The restricted mean survival time
  (RMST) is computed to 18 months, and predictions are made at 6, 12,
  and 18 months.

Each data set is shared by every distribution, model, and resolution of
the same size, so those comparisons are made on the same individuals.

### Five computations

- **`optimization = "all"`**, the default: predictor reuse and tie
  aggregation.
- **`optimization = "reuse"`**: predictor reuse alone, the computation
  of 0.2.1.
- **`optimization = "tieagg"`**: tie aggregation alone.
- **`optimization = "none"`**: neither, the computation of releases
  before 0.2.1.
- **Version 0.2.0**: the survival models as released in mlumr 0.2.0,
  kept unchanged in the repository for the parity tests and compiled
  with the survival helpers of the current source, which 0.2.1
  corrected. They answer whether the switches between the computations
  add any cost when both optimizations are off. They always receive one
  row per pseudo-individual.

### Level A: one evaluation at a time

**Workloads.** With exact times, every combination of distribution
(Weibull, log-normal, generalized gamma, and the M-spline flexible
baseline), model (SPFA and relaxed), n\_{\text{agd}} (100, 500, 2000), M
(16, 64, 256), and K (1, 3, 6): 216 workloads. With times to the day and
to the month, the same combinations with three covariates: 144
workloads. Each workload is timed on two data sets, which gives 720
units, one for each workload and data set. Workloads of one size share
their data sets, so the units come from 54 simulated data sets. The
piecewise exponential baseline shares the likelihood code of the
M-spline baseline and is not measured separately.

**Measurement.** Time is measured inside the CmdStan executable that
`mlumr(engine = "cmdstanr")` uses, through CmdStan’s `log_prob` method.
It reads a file of parameter values and, for each row, evaluates the log
density and its gradient and writes the result. The CPU time of a run
over N rows, minus the CPU time of a run over five rows made with the
same computation directly before it, divided by N - 5, estimates the
cost per row without process start-up, data input, and model
construction.

The cost per row is one evaluation of the log density and its gradient,
plus reading one row of parameter values and writing one row of results.
The reading and writing are the same for all computations; they dilute
the relative savings slightly for the least expensive workloads without
favoring any of them. N is chosen per data set so that a run with
predictor reuse alone lasts about 0.5 s, with a minimum of 20 rows, and
is the same for all five computations. The minimum applied to 16% of
runs, and the longest run took 8.5 s of CPU time.

**Parameter values.** The timings use five draws from CmdStan’s Laplace
approximation at the posterior mode of each data set, so that they are
taken where the sampler spends its time. For 105 of the 720 units the
posterior mode could not be located, and the origin together with four
small perturbations of it was used instead. Before any run is timed,
every computation evaluates the log density and its gradient at these
values, and the unit stops unless all five agree.

**Pairing.** Each data set is timed in ten blocks, and each block runs
each of the five computations once. The orders of the blocks form a
Williams design: every computation runs in every position, and directly
after every other computation, in two of the ten blocks of every data
set. Blocks and data sets are processed in random order, so that any
drift in timing over the run is spread across the experimental factors.

**Estimate and interval.** For each block the quantity of interest is
the log ratio of the times per evaluation of two computations. The
blocks of a data set share its parameter values and run one after
another, so the data set, not the block, is the independent unit. The
estimate for a workload is the mean of its two data-set means, each the
mean of ten block log ratios.

With two data sets per workload, the variance between data-set means
cannot be estimated reliably for each workload on its own. It is pooled
over the 18 workloads that share the distribution and either, with exact
times, the number of integration points or, with rounded times, the
resolution. The two models of a given size are fitted to the same data
sets, so each pool holds 9 independent pairs of data sets, and the 95%
interval for a workload uses the t distribution with 9 degrees of
freedom. Results are reported as the percentage saving in time per
evaluation, 100\\(1 - 1/\text{ratio}).

### Level B: complete fits

**Scenarios.** Two SPFA scenarios with three covariates and 64
integration points: a Weibull baseline with 500 comparator
pseudo-individuals and an M-spline baseline with 300. Each is run with
exact times and with times to the month, on six data sets shared by the
two resolutions.

**Fits.** Each data set is fitted with `optimization = "all"`,
`"reuse"`, and `"none"` through `mlumr(engine = "cmdstanr")` with the
default sampler settings (four chains of 2000 iterations, 1000 of them
warmup, `adapt_delta = 0.95`, `max_treedepth = 15`). The four chains run
in parallel, and all three fits use the same seed and hence the same
initial values. The six data sets of a scenario use the six orders of
the three settings, so each setting is fitted first, second, and third
equally often. Draws are written with 18 significant digits.

A chain *follows a common trajectory* with the fit under `"reuse"` when,
at every sampling iteration, each sampled parameter (the regression
coefficients and the auxiliary and spline parameters) differs from that
fit’s by at most 10^{-6} \max(1, \|x\|), where x is its value under the
setting compared with `"reuse"`. This tolerance admits the rounding
differences described above but not a separation of trajectories.

**What is compared.** The main quantity is the sampling time per
leapfrog step, paired by data set and chain. It is dominated by the cost
of a step within the actual sampler. The sampling time also includes
work done once per iteration (the generated quantities and the writing
of draws), so it is not entirely independent of the number of steps per
iteration, but it is much less sensitive to that number than the elapsed
time is. The elapsed time of the
[`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) call and
the bulk effective sample size (ESS) of the comparator-population RMST
difference per second of elapsed time are also reported. Predictor reuse
is measured by `"none"` against `"reuse"` and tie aggregation by
`"reuse"` against `"all"`. Each is summarized as the mean of the log
ratios over the six data sets, with a t interval; with six data sets
these intervals are wide.

### The machine

| Item        | Value                                         |
|:------------|:----------------------------------------------|
| Processor   | Apple M2                                      |
| Cores       | 4 performance, 4 efficiency                   |
| Memory (GB) | 24                                            |
| Platform    | aarch64-apple-darwin23                        |
| R           | 4.6.0                                         |
| CmdStan     | 2.40.0                                        |
| cmdstanr    | 0.9.0.9002                                    |
| Compiler    | Apple clang version 21.0.0 (clang-2100.4.1.1) |
| mlumr       | 0.2.1.9000                                    |
| Commit      | a60adf4415813bf0c357aa06759f0278ff63c6a7      |

Hardware and software used. {.table}

Everything ran on the single machine above; mlumr 0.2.1.9000 is the
development version of 0.2.2. Level A ran one CmdStan process at a time;
Level B ran the four chains of each fit in parallel. A unit of Level A,
and each fit of Level B, started only when the one-minute load average
was below 6. The load average was recorded right after each timed run in
Level A, with median 3.0 (range 1.8 to 19.7), and at the start of each
fit in Level B, with median 4.7 (range 3.3 to 6.0). The one-minute load
average decays over about a minute, so these values include the unit’s
own preceding runs as well as other activity on the machine, and the two
cannot be separated.

## What the study found

In short: with exact times, where almost every comparator row is
distinct, predictor reuse cut the time per evaluation of the log density
and its gradient by 12.5% in the median workload and by up to 26%, most
with the M-spline baseline and least with the generalized gamma
distribution. Tie aggregation saved about the share of rows it merged,
somewhat less with the generalized gamma distribution: with times
rounded to the month, where 2.3% to 28% of the rows were kept, it cut
the time per evaluation by 48% to 98%. In complete fits the default,
`"all"`, took 14% and 18% less elapsed time than `"none"` with exact
times (Weibull and M-spline baselines), and 95% and 90% less with times
to the month. Both optimizations are on by default, so survival fits get
these savings without any change to user code.

### The computations agree to the final digits

Across the 720 units of Level A, the largest absolute difference in the
log density or in any component of its gradient between predictor reuse
alone and the other computations, over all parameter values timed, was
4.1e-08 for the default, 4.2e-08 for tie aggregation alone, 5.1e-08
without optimization, and 5.1e-08 for the 0.2.0 models. The computation
without optimization and the 0.2.0 models gave identical output in every
data set.

| Scenario | Data sets | Chains | Common trajectory, “all” | Common trajectory, “none” | Largest difference in posterior mean (posterior SDs) | Divergent transitions | Transitions at maximum tree depth | Largest R-hat |
|:---|---:|---:|---:|---:|:---|---:|---:|:---|
| Weibull, 500, exact times | 6 | 24 | 19 | 19 | 0.011 | 0 | 0 | 1.008 |
| Weibull, 500, times to the month | 6 | 24 | 14 | 13 | 0.024 | 0 | 0 | 1.005 |
| M-spline, 300, exact times | 6 | 24 | 4 | 0 | 0.035 | 0 | 0 | 1.007 |
| M-spline, 300, times to the month | 6 | 24 | 0 | 0 | 0.053 | 0 | 0 | 1.007 |

Agreement of the complete fits under “all” and “none” with the fit under
“reuse”. A chain followed a common trajectory when every sampled
parameter agreed with the “reuse” fit to within 1e-6 max(1, \|x\|) at
every sampling iteration. Divergent transitions, transitions at the
maximum tree depth, and R-hat cover all three fits of every data set.
{.table style="width:100%;"}

In the complete fits, 37 of the 96 chains under `"all"` and 32 under
`"none"` followed a common trajectory with the fit under `"reuse"`
throughout sampling. With times to the month, where `"all"` sent the
sampler about a tenth of the comparator rows, 14 of the 24 Weibull
chains still did: the weighted sum over distinct rows and the sum over
every pseudo-individual differ in rounding only. Of the 123 chains that
separated, 119 already differed at the first sampling iteration. The
study saves no warmup draws, so it cannot tell whether those chains
separated during warmup or in the first sampling transition.

Separated chains still sample the same posterior. In every pair of fits
the posterior means of the RMST difference differed by at most 0.053
posterior standard deviations. The two fits of a pair share their seeds,
so their Monte Carlo errors need not be independent; the difference is
therefore not compared with Monte Carlo standard errors estimated for
each fit alone.

### Predictor reuse: every distribution and both models run faster

The results in this section are for exact times, where almost every
comparator row is distinct and tie aggregation removes few rows.

| Distribution | Model | ms per evaluation, “reuse” | Saving from predictor reuse, % | Saving of the default vs 0.2.0, % |
|:---|:---|:---|:---|:---|
| Weibull | SPFA | 3.57 | 10 (8 to 13) | 10 (7 to 13) |
| Weibull | relaxed | 3.60 | 9 (7 to 11) | 11 (8 to 13) |
| log-normal | SPFA | 2.59 | 12 (10 to 13) | 13 (11 to 15) |
| log-normal | relaxed | 2.65 | 13 (12 to 14) | 16 (15 to 18) |
| generalized gamma | SPFA | 15.63 | 2 (0 to 4) | 2 (-3 to 6) |
| generalized gamma | relaxed | 14.50 | 2 (-1 to 4) | 6 (2 to 11) |
| M-spline | SPFA | 1.95 | 15 (13 to 17) | 15 (13 to 17) |
| M-spline | relaxed | 2.00 | 16 (14 to 18) | 17 (15 to 19) |

Time per evaluation of the log density and its gradient with 500
pseudo-individuals, 64 integration points, three covariates, and exact
times. The saving from predictor reuse compares “none” with “reuse”; the
last column compares the 0.2.0 models with the default, “all”. 95%
intervals in parentheses. {.table}

Across the 216 workloads with exact times, the estimated saving in time
per evaluation from predictor reuse ranged from 1.1% to 26%; a negative
value is an increase. The 95% interval excluded no change in 201 of the
216 workloads, and in none did it indicate an increase. The median time
per evaluation under the default, by workload, ranged from 0.16 ms to
219 ms.

![Saving in time per evaluation from predictor reuse ("none" against
"reuse") with exact times, by distribution (columns), number of
covariates (rows), number of integration points (horizontal axis),
number of pseudo-individuals (color), and model (line type). Each point
is a workload estimate, expressed as a
percentage.](figure/survival-optimization/reuse-figure-1.png)

Saving in time per evaluation from predictor reuse (“none” against
“reuse”) with exact times, by distribution (columns), number of
covariates (rows), number of integration points (horizontal axis),
number of pseudo-individuals (color), and model (line type). Each point
is a workload estimate, expressed as a percentage.

| Factor             | Level             | Saving from predictor reuse, % |
|:-------------------|:------------------|:-------------------------------|
| Distribution       | Weibull           | 11                             |
| Distribution       | log-normal        | 15                             |
| Distribution       | generalized gamma | 4                              |
| Distribution       | M-spline          | 18                             |
| Model              | SPFA              | 11                             |
| Model              | relaxed           | 13                             |
| Pseudo-individuals | 100               | 11                             |
| Pseudo-individuals | 500               | 13                             |
| Pseudo-individuals | 2000              | 13                             |
| Integration points | 16                | 15                             |
| Integration points | 64                | 10                             |
| Integration points | 256               | 10                             |
| Covariates         | 1                 | 11                             |
| Covariates         | 3                 | 12                             |
| Covariates         | 6                 | 14                             |

Saving in time per evaluation from predictor reuse with exact times, by
level of each factor, averaged over the other factors (geometric mean of
the time ratios). {.table}

The saving was largest for the M-spline baseline (17.5% on average over
the other factors) and smallest for the generalized gamma distribution
(3.7%), whose likelihood terms evaluate incomplete gamma functions and
so leave the removed products a smaller share of the total cost.

The other factors behave as the structure of the computation predicts.
The saving grew with the number of covariates, from 10.6% with one
covariate to 12.0% with three and 13.6% with six, and was larger for the
relaxed model than for the SPFA model (12.8% against 11.3%), since both
widen the design. It grew from 10.6% at 100 pseudo-individuals to 12.6%
at 500, as the fixed cost of the index study’s likelihood became a
smaller share of the total, and changed little beyond that (13.0% at
2000).

It fell with the number of integration points, from 15.4% at 16 to 10.4%
at 64 and 10.3% at 256. The operation count alone does not predict this,
because both the removed products and the likelihood terms grow linearly
with M. A fall followed by a plateau is consistent with a cost per
product that does not grow with M, such as the bookkeeping needed to
differentiate each product, which is a larger share of the total when M
is small.

### Tie aggregation follows the share of rows removed

| Distribution | Times | Rows kept, % | ms per evaluation, “reuse” | ms per evaluation, “all” | Saving from tie aggregation, % | Saving of “all” vs “none”, % |
|:---|:---|:---|:---|:---|:---|:---|
| Weibull | exact | 99 | 3.57 | 3.55 | 1 (-2 to 4) | 11 (10 to 13) |
| Weibull | to the day | 65 | 3.55 | 2.28 | 35 (33 to 38) | 42 (40 to 45) |
| Weibull | to the month | 8 | 4.00 | 0.28 | 93 (92 to 93) | 93 (93 to 94) |
| log-normal | exact | 99 | 2.59 | 2.56 | 1 (-1 to 3) | 13 (11 to 14) |
| log-normal | to the day | 65 | 2.59 | 1.73 | 33 (30 to 35) | 41 (38 to 43) |
| log-normal | to the month | 8 | 2.69 | 0.26 | 90 (89 to 91) | 91 (91 to 92) |
| generalized gamma | exact | 99 | 15.63 | 15.43 | 2 (-3 to 6) | 4 (-1 to 8) |
| generalized gamma | to the day | 65 | 15.90 | 12.15 | 23 (19 to 28) | 26 (22 to 30) |
| generalized gamma | to the month | 8 | 16.23 | 2.33 | 86 (78 to 91) | 86 (78 to 91) |
| M-spline | exact | 99 | 1.95 | 1.94 | 0 (-2 to 2) | 15 (13 to 16) |
| M-spline | to the day | 65 | 1.96 | 1.30 | 34 (31 to 37) | 44 (41 to 47) |
| M-spline | to the month | 8 | 1.96 | 0.20 | 90 (89 to 90) | 91 (91 to 92) |

Tie aggregation for the SPFA model with 500 pseudo-individuals, 64
integration points, and three covariates. Rows kept is the number of
distinct comparator rows as a percentage of the pseudo-individuals,
averaged over the two data sets. The saving from tie aggregation
compares “reuse” with “all”; the last column compares “none” with “all”.
95% intervals in parentheses. {.table}

![Saving in time per evaluation from tie aggregation ("reuse" against
"all") against the share of comparator rows kept, for every workload
with three covariates, by distribution (columns) and resolution of the
comparator's times (color). The dashed line is the share of rows
removed.](figure/survival-optimization/tie-figure-1.png)

Saving in time per evaluation from tie aggregation (“reuse” against
“all”) against the share of comparator rows kept, for every workload
with three covariates, by distribution (columns) and resolution of the
comparator’s times (color). The dashed line is the share of rows
removed.

With times rounded to the day, between 33% and 92% of the comparator
rows were kept, and tie aggregation cut the time per evaluation by 2% to
73%. With times rounded to the month, between 2.3% and 28% were kept,
and the saving was 48% to 98%. The 95% interval indicated a saving in 68
of the 72 workloads with times to the day and in all 72 with times to
the month.

The saving follows the share of rows removed (correlation 0.98 across
the workloads with rounded times). With the Weibull, log-normal, and
M-spline distributions it was on average between 95% and 101% of that
share; with the generalized gamma distribution it was 79%. The cost of a
generalized gamma likelihood term depends on the values of time and of
the parameters, so the rows merged need not cost as much as the average
row. Tie aggregation alone (`"none"` against `"tieagg"`) saved about as
much as when added to predictor reuse, on average 0.4 percentage points
more.

With exact times tie aggregation has little to merge: between 97.5% and
100% of the comparator rows were kept, the only ties being among the
pseudo-individuals censored at the end of follow-up. Adding it to
predictor reuse saved 1.8% on average (95% interval 1.2% to 2.3%,
computed over the 27 data-set sizes). In the 112 units without any tied
row (from 14 simulated data sets), where `"all"` sends the sampler the
same data as `"reuse"` and the two run the same computation, the mean
difference was 0.1%. The 95% interval for a workload indicated a saving
in 60 of the 216 workloads and an increase in two, of at most 2.7%; with
216 intervals at the 95% level, a few are expected to exclude no change
by chance.

### With both optimizations off, the cost is that of 0.2.0

Averaged over the workloads with exact times, the 0.2.0 models took 0.3%
longer than the computation without optimization (95% interval 0.0% to
0.5%, computed over the 27 data-set sizes). On average, then, the
computation without optimization costs what the 0.2.0 models cost, to
within 1%: the switches between the computations add no measurable cost
when both optimizations are off. The study does not estimate this
difference for each workload separately, and single workloads vary in
both directions.

### The savings reach complete fits

| Scenario | Rows, “all” | Elapsed (s), “all” | Elapsed (s), “reuse” | Elapsed (s), “none” |
|:---|---:|---:|---:|---:|
| Weibull, 500, exact times | 495.5 | 328 | 355 | 391 |
| Weibull, 500, times to the month | 40.5 | 24 | 359 | 423 |
| M-spline, 300, exact times | 297.0 | 241 | 238 | 285 |
| M-spline, 300, times to the month | 36.5 | 35 | 292 | 371 |

Comparator rows sent to the sampler under “all” and the elapsed times of
the mlumr() calls, as medians over the six data sets of each scenario.
{.table}

| Scenario | Predictor reuse, per leapfrog step, % | Predictor reuse, elapsed, % | Tie aggregation, per leapfrog step, % | Tie aggregation, elapsed, % |
|:---|:---|:---|:---|:---|
| Weibull, 500, exact times | 6 (2 to 10) | 9 (3 to 14) | 5 (-1 to 11) | 6 (0 to 11) |
| Weibull, 500, times to the month | 11 (6 to 16) | 15 (7 to 22) | 95 (94 to 95) | 94 (93 to 95) |
| M-spline, 300, exact times | 28 (9 to 43) | 25 (4 to 41) | -4 (-23 to 12) | -9 (-36 to 13) |
| M-spline, 300, times to the month | 20 (14 to 26) | 23 (16 to 30) | 90 (87 to 91) | 87 (86 to 89) |

Savings in complete fits: predictor reuse compares “none” with “reuse”,
and tie aggregation compares “reuse” with “all”. Savings are means of
the log ratios over the six data sets, expressed as percentages, with
95% t intervals. {.table style="width:100%;"}

Predictor reuse cut the sampling time per leapfrog step in the Weibull
scenarios by 5.9% (95% interval 2.0% to 9.6%) with exact times and 11.0%
(95% interval 5.6% to 16.0%) with times to the month, against 10.3% (95%
interval 8.0% to 12.5%) per evaluation in the Level A workload with the
same distribution, model, number of integration points, and number of
covariates. In the M-spline scenarios it cut it by 27.9% (95% interval
9.0% to 42.9%) and 20.1% (95% interval 14.1% to 25.6%), against 14.8%
(95% interval 12.9% to 16.7%) per evaluation in Level A with 500
pseudo-individuals. All four intervals exclude no change.

With times to the month, tie aggregation sent the sampler a median of
40.5 of the 500 Weibull rows and 36.5 of the 300 M-spline rows. It cut
the sampling time per leapfrog step by 94.8% (95% interval 94.2% to
95.3%) and 89.6% (95% interval 87.4% to 91.4%), and the elapsed time of
the [`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) call
by 93.9% (95% interval 93.1% to 94.6%) and 87.1% (95% interval 85.6% to
88.5%). Against `"none"`, the default raised the bulk ESS of the RMST
difference per second of elapsed time by a factor of 18.6 (95% interval
16.6 to 20.8) in the Weibull scenario and 9.8 (95% interval 8.0 to 12.1)
in the M-spline scenario. With exact times, where it merged at most 5
Weibull and 7 M-spline rows, the intervals for its saving per leapfrog
step include no change.

The elapsed time also depends on how many leapfrog steps the sampler
takes, which differs between the settings by chance once the
trajectories separate. In the M-spline scenario with exact times the
fits under `"all"` took 6.4% more leapfrog steps in sampling than those
under `"reuse"`. Their elapsed time was 8.9% longer on average, and the
time per step was 4.1% longer, with a 95% interval that includes no
change. Differences of this kind reflect the sampler’s paths rather than
an effect of either optimization, which is why the time per leapfrog
step is the main quantity compared.

### Checks on the timing design

**Position within a block.** Relative to the first position of a block,
times were on average 0.01%, 0.06%, 0.05%, and 0.04% longer in the
second to fifth positions, estimated by a linear model for the log time
per workload with effects of block, computation, and position; a
negative value is a shorter time. Every computation occupies every
position equally often in every data set, so adjusting for position
leaves the estimates of the savings unchanged: with exact times the
largest change in a workload’s estimate of the saving from predictor
reuse was 1e-13 percentage points, which is rounding.

**Fallback parameter values.** In the 38 workloads with exact times in
which one data set was timed at the fallback parameter values and the
other at Laplace draws, the log time ratio for predictor reuse at the
fallback values minus that at the Laplace draws, averaged within each of
the 23 data-set sizes involved and then over sizes, was -0.002 (95%
interval -0.008 to 0.003), with standard deviation 0.016 across
workloads. For comparison, the difference between the two data sets of
the workloads in which both used Laplace draws had standard deviation
0.019.

## What this vignette does not claim

The timings come from one machine and one compiler, through CmdStan
(`engine = "cmdstanr"`) only. Absolute times, and to a lesser extent the
relative savings, depend on the processor, the compiler, and its
optimization flags. The results are not claimed to hold on other
hardware or for the rstan engine.

The two levels measure different things. Level A is the CPU time of a
single process evaluating the log density and its gradient at fixed
parameter values. Level B is the elapsed time of complete
[`mlumr()`](https://choxos.github.io/mlumr/reference/mlumr.md) calls
whose four chains ran in parallel, which also includes data preparation,
the generated quantities, reading the sampler output, and
post-processing, and depends on how many leapfrog steps the sampler
takes. When two settings take the same number of steps, the work that an
optimization does not touch dilutes its saving, so the saving in elapsed
time should be smaller than the saving per evaluation. Once trajectories
separate, the number of steps differs between the settings by chance,
and the saving in elapsed time of a single fit can be larger or smaller
than the saving per evaluation.

The Level A intervals assume that the variance between the data-set
means of a workload is the same for all workloads in its pool. With two
data sets per workload this cannot be checked for each workload, and the
pooled estimates for workloads that share data sets are correlated.

Level B has four scenarios with six data sets each, and its intervals
are wide. The saving in elapsed time for other distributions, sample
sizes, numbers of integration points, times to the day, or for the
relaxed model was not measured directly; it can be inferred only from
the corresponding Level A workloads.

One data-generating mechanism was used, with right censoring only.
Delayed entry and left or interval censoring add terms to each
likelihood evaluation and would be expected to shrink the share of the
cost that predictor reuse removes; they also make ties less likely,
because a tie needs every time of a row to agree. Ties were produced
here by rounding simulated times. Data reconstructed from a digitized
curve can contain more or fewer ties than these, and the saving from tie
aggregation depends on how many. The share of rows kept is reported so
that the results can be read against it. For 105 units the timings were
taken at fallback parameter values rather than at draws near the
posterior mode. Each unit and each fit started only when the load
average was below the stated threshold, but the machine was not
otherwise idle; the recorded load averages are reported above.
Background activity adds variability to single timings. In Level A, the
random order of data sets and the balanced placement of every
computation within blocks limit its effect on the comparison. In Level B
each order of the three settings was used for one data set of each
scenario.

The processor has four performance cores and four efficiency cores, and
the operating system decided which processes ran on which. A chain
scheduled on an efficiency core runs more slowly, which is a plausible
source of the variability between data sets in Level B, where four
chains ran at once.

## Reproducing the study

From the root of the package source, with that source installed:

``` r

# Each stage records every completed unit and resumes from there if interrupted.
system("Rscript data-raw/simulate_survival_optimization.R fixed")
system("Rscript data-raw/simulate_survival_optimization.R fits")
system("Rscript data-raw/simulate_survival_optimization.R assemble")
```

The final stage writes the results files and the manifest, which records
the commit of the package source, the software versions, and the
machine. The machine is read when the results are assembled, so run the
last stage on the machine that ran the first two. The recorded commit
was merged into the release history as part of one squashed commit and
is not on a release branch itself; the study script and the Stan models
of release 0.2.2 are unchanged from it except for comments. To repeat
the study, use the source of that release.

## References

Carpenter, Bob, Andrew Gelman, Matthew D. Hoffman, et al. 2017. “Stan: A
Probabilistic Programming Language.” *Journal of Statistical Software*
76 (1): 1–32. <https://doi.org/10.18637/jss.v076.i01>.

Chandler, C., and K. J. Ishak. 2026. *Anchors Away: Navigating
Single-Arm Indirect Comparisons with Multilevel Unanchored
Meta-Regression (ML-UMR-SA)*. Preprint.
<https://doi.org/10.48550/arXiv.2606.20341>.

Hoffman, Matthew D., and Andrew Gelman. 2014. “The No-U-Turn Sampler:
Adaptively Setting Path Lengths in Hamiltonian Monte Carlo.” *Journal of
Machine Learning Research* 15 (47): 1593–623.

Phillippo, D. M., S. Dias, A. E. Ades, and N. J. Welton. 2026.
“Multilevel Network Meta-Regression for General Likelihoods: Synthesis
of Individual and Aggregate Data with Applications to Survival
Analysis.” *Journal of the Royal Statistical Society Series A:
Statistics in Society* 189 (3): 1856–75.
<https://doi.org/10.1093/jrsssa/qnaf169>.
