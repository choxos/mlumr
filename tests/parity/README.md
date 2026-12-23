# Parity gates

Two gates live here, both excluded from the package build (`.Rbuildignore`):
the survival gate and the layout gate. Neither loads mlumr in the process
that compares, because cmdstanr's model methods link their own copy of TBB,
which cannot share a process with the package's.

## Survival parity gate

The four two-treatment survival models compute each comparator arm's linear
predictor once per parameter evaluation and reuse it across the arm's
pseudo-individuals, a change suggested by Tim Disher (@timdisher). They also
accept a multiplicity per comparator row, so that `mlumr()` can send one row
for each group of tied pseudo-individuals. `mlumr(optimization = )` selects
both, either or neither. This directory holds
the evidence that neither changes anything the models compute, and the gate
that keeps it that way. It is excluded from the package build
(`.Rbuildignore`). The two layout programs that now fit every survival model
replaced the four in `inst/stan`; the four are kept as they last were in
production in `survival-consolidation-baseline-f3a3942/`, which is the
candidate side of this gate, and the consolidation gate below compares the
layout programs with those copies.

* `survival-baseline-6a366a0/`: the four survival models as they were at
  commit `6a366a0`, before the reuse, and their eight includes, with
  `MANIFEST.txt` listing their git blob hashes. Five includes are as they were
  at `6a366a0`. `survival_functions.stan` and
  `survival_mspline_functions.stan` were refreshed to the production copies
  when 0.2.1 fixed two gradient defects in them (an overflowing cumulative
  hazard and the gamma shape derivatives), so that the gate keeps comparing
  the reuse alone. `survival_functions.stan` was refreshed again, in the
  same pull request, when the incomplete gamma tails above a shape of 500
  gained routes of their own; the four frozen models were not changed.
  Both were refreshed once more when the averaged log survival kept a
  cumulative hazard below the resolution of a survival near one, and when the
  series for a small gamma argument began to take over before the argument
  underflows.
  `binary_functions.stan`, which no frozen model includes, was refreshed
  when the plain binomial row began to form its `lgamma()` arguments in
  reals, and has not followed production since. The models are therefore 0.2.0's models with the current survival
  helpers.
  These are frozen: the gate stops if one changes, and an
  include may only be refreshed deliberately, with its hash, in the same
  change as the production include. They live outside `inst/stan` so that `rstantools`
  does not register them as package models.
* `build-reuse-cases.R` and `reuse-fixtures.R`: build 76 Stan data
  fixtures from the source tree this directory belongs to. Sixty-eight come
  through the public route (`set_ipd()`, `set_agd_surv()`, `combine_data()`,
  `add_integration()`, `mlumr()`) with the sampler replaced by a capture. The
  other eight are defensive: they copy four base and four tied fixtures and
  give them three comparator arms with different designs after `mlumr()` has
  built the data, so that the per-arm lookup is tested with arms whose
  designs differ. They test the Stan code on data that no public call made.
  Twenty-four have tied comparator times, made by rounding simulated times. Each fixture
  holds the data `mlumr(optimization = "reuse")` sends (every row), the
  data `mlumr()` sends by default (tied rows aggregated), and the map from each original comparator row to its retained row.
* `reuse-parity-gate.R` and `reuse-cmdstan.R`: compile both sides with
  CmdStan, against the includes in `survival-baseline-6a366a0/include`, each
  of which must still hash to its production copy unless it is named as
  retired (`priors_hyperparameters.stan`, which only the four models read,
  `priors_functions.stan`, `priors_sigma_hyperparameters.stan` and
  `survival_aux_hyperparameters.stan`, whose production copies have more
  families, and
  `binary_functions.stan`, which none of the four reads),
  and compare, at the same unconstrained points, the log density and
  its gradient (with and without the Jacobian), the constrained parameters and
  every generated quantity, componentwise within `1e-8 + 1e-10 * max(|x|, |y|)`.
  A fixture with ties runs again with the collapsed rows on the candidate
  side and every row on the frozen side; the candidate `log_lik_agd` is
  repeated over the original rows by the row map before it is compared. With
  every multiplicity 1 and the reuse off, the log density and gradient must
  equal the frozen model's exactly. `--mutations` also checks that
  deliberately wrong models, and a wrong row map, are caught.
* `benchmark/`: the per-evaluation timing, memory and full-fit measurements
  behind the NEWS statement.

`tests/repo/test-survival-consolidation-contract.R` checks both frozen
directories against their manifests and that none of the four models is a
package program.

Run from the package root, in two processes:

```sh
Rscript tests/parity/build-reuse-cases.R /tmp/parity/cases.rds
Rscript tests/parity/reuse-parity-gate.R /tmp/parity/cases.rds /tmp/parity/out \
        --mutations --exe-dir /tmp/parity/exe
```

The gate never loads mlumr: cmdstanr's model methods link their own copy of
TBB, which cannot share a process with the package's. Both sides of the gate
are frozen, so it judges nothing the package installs; what it still guards
is that the includes of `survival-baseline-6a366a0/` equal the shipped ones.
CI runs it without `--mutations` in the "Survival reuse gate (frozen copies)"
job: weekly, on dispatch, and on a pull request that touches `inst/stan`,
`tests/parity`, `src` or the workflow, the only changes that can alter its
result. Its mutation controls edit only the frozen copies and run locally.

## Survival consolidation baseline

The four survival programs were replaced by two that take the layout of
the other families (`mlumr_survival.stan` for the nine parametric
distributions, `mlumr_survival_mspline.stan` for the M-spline and piecewise
exponential baselines). The programs they replaced are frozen here so that the
new ones are compared with what the package fitted before.

* `survival-consolidation-baseline-f3a3942/`: the four programs
  (`mlumr_survival_{spfa,relaxed}.stan` and
  `mlumr_survival_mspline_{spfa,relaxed}.stan`) and the five includes they
  read, copied from commit `f3a3942`, with a `MANIFEST.txt` of git blob hashes.
  The programs and includes did not change between `f3a3942` and the commit
  that froze them, so the copies are also the production files at that
  commit. They are frozen: an include may only be refreshed deliberately, with
  its hash, in the same change as the production include.
  The averaged log survival of `survival_functions.stan` and
  `survival_mspline_functions.stan` was refreshed so when it began to keep a
  cumulative hazard below the resolution of a survival near one; the layout
  programs call its helpers, so `survival-draw-identity.R` needs them here.
* `survival-reference.R` writes the survival models in R from their
  definitions, in the layout's terms (intercepts, slope groups, shape groups,
  populations with arm weights, effects); for two-treatment data it derives
  those fields from the two-treatment list. Its parametric kernels are the
  package's R mirrors of the Stan dispatch (`.r_log_surv()`, `.r_log_haz()`,
  `.r_log_density()`), read from `R/conditional_effects.R` without loading
  the package; from them it composes the four censoring statuses and delayed
  entry. Its flexible kernel is the cumulative hazard and hazard on the bases
  R sends. Intercepts, slopes and their priors come from
  `layout-reference.R`, so the reference never reads the design.
* `build-consolidation-cases.R` builds 95 two-treatment fixtures from the
  data the public route sends to the sampler, captured with the sampler
  replaced by a capture. Six are then given three comparator arms by
  `make_multi_arm()`, four have their times scaled and two their
  covariates, so those twelve are data no public call made. There are 44 core cases (eleven
  distributions, both models, a shape per study and one shared), 41 path
  cases (over the Weibull, lognormal, gamma, generalized gamma, M-spline and
  piecewise exponential baselines: tied comparator times collapsed and kept,
  QR with and without centering, all four censoring statuses with delayed
  entry, one and three covariates, three comparator arms of 40, 27 and 13
  patients assembled with `make_multi_arm()`, each weighted in its
  population by its patients as `mlumr()` counts them; and all four statuses with delayed entry
  for the exponential, Gompertz, exponential AFT, Weibull AFT and
  log-logistic distributions), and 8 extremes (gamma and generalized gamma
  shapes either side of 500, a lognormal far tail, a Gompertz with long
  follow up). Each case carries its evaluation points: the origin, three
  draws from N(0, 1), two from N(0, 4), and every shape coordinate at plus
  and minus 4; the generalized gamma extremes add second shapes of 1e3, 1e4
  and 1e5. Outside the extremes, a point at which the model is not finite
  or its log density exceeds 1e6 in size is halved until it is not, and the
  case records the factor. The captured data carry the fields the layout
  programs read (the layout, the shape groups, the AgD arm
  weights and, for the flexible baselines, the prediction and RMST bases by
  shape group), and it checks that R's layout fields are those the reference
  derives from the two-treatment fields. It then builds 23 network cases
  (group `networks`) directly in the layout's terms: three, four and six arms, replicated
  treatments, slope classes, relaxed subsets, hierarchical intercepts,
  shapes per treatment, tied comparator times and mixed entry, a network
  without patients and one without AgD arms, 13 over every parametric
  distribution and 10 over the M-spline and piecewise exponential
  baselines, each shape group of those with knots of its own placed on its
  own times; their AgD arms are weighted by arm size. Last come two more
  extremes, an M-spline and a piecewise exponential case with every
  covariate multiplied by 10 and every slope at -1 and at +1, built after
  the networks so that every earlier case keeps its seed. Eight more network
  cases (also group `networks`, named `mlumr_net_*`) are the data `mlumr()`
  itself sends for survival data of several treatments, captured with the
  sampler replaced by a capture: shapes per study, per treatment and shared,
  study, treatment and hierarchical intercepts, a study with arms of two
  treatments, both models, and the Weibull, generalized gamma, lognormal,
  Gompertz, M-spline and piecewise exponential baselines. These are checked
  like the other network cases, so the gate holds the public route's group
  map, knots, bases and arm weights to the reference. The hand-built
  `net_mspline_tied_kept` places its knots on the collapsed rows on
  purpose, as an input of its own; `mlumr()` places them on every
  pseudo-individual before ties are collapsed, so collapsing does not move
  them, and `mlumr_net_mspline_study` and `mlumr_net_pexp_two_arm_relaxed`,
  both with tied comparator times, hold that placement. Nine more network
  cases, named `*_no_covariates*`, have no covariate and so
  no slope parameter: both programs with patients, with aggregate arms
  alone and with hierarchical intercepts. Four cases named
  `net_prior_families_*` are copies of network cases with a flat prior on
  the intercepts, treatment differences and slopes and a log-normal or log
  Student t prior on every positive parameter (`prior-families.R`, which the
  layout and ordered builders use for theirs).
* `survival-consolidation-gate.R` compares, at every point of every case,
  within `1e-8 + 1e-10 * max(|x|, |y|)`: the frozen program against the R
  reference (the log density with and without the Jacobian and every
  parameter, transformed parameter and generated quantity the program
  reports, each with a reference value, the per-row log likelihoods among
  them), and the frozen program against the program in `inst/stan` that fits
  the same model (the log density and its gradient with and without the
  Jacobian, and every output by name). It counts the log density and
  gradient comparisons that are exactly equal. Two further comparisons judge
  the reference itself and the gradient:
  * the frozen program's gradient against Richardson extrapolated central
    differences of the reference log density (step `1e-4 * max(1, |u_j|)`
    halved five times), within `1e-7 + 1e-6 * max(|g|, |d|)` plus twice the
    gap between the four and six step extrapolations plus the rounding of
    the log density over the smallest step (`64 * eps * |f| / h`), at every
    point whose log density is at most 1e6 in size and at every point of the
    two far-covariate extremes, whose log densities reach 1e31 but whose
    differences stay finite. A coordinate whose two
    extrapolations disagree by more than the first term is retried from base
    steps `1e-5`, `1e-6` and `1e-7`, and the first step at which they agree is used
    in place of the gap, so that it is judged sharply; the summary counts
    the coordinates retried and those that settled. The lognormal is allowed a further
    `5e-5` of its largest component for the known error of Stan's
    `std_normal_lcdf()` derivative;
  * for the parametric distributions, the reference's log density, log
    survival, log CDF and log hazard at every row and integration point, and
    each row's log likelihood under its censoring status and entry, against
    the same quantities built from flexsurv's `d` and `p` functions. Values
    flexsurv cannot represent are skipped and counted.

  A nonfinite value passes only where `nonfinite_allowed` in the script
  names its case, point and quantity, and an entry no comparison uses fails
  the run; the list is empty. At a point whose gamma shape or generalized
  gamma second shape exceeds 500, the frozen programs' gradient is not
  finite (they reach Stan's `gamma_p()` and `gamma_q()`), so there the
  `inst/stan` program's gradient is judged against the same finite
  differences of its own log density instead of against the frozen program
  (the reference reaches R's `pgamma()` through x, whose differences in the
  shape drift by up to 4e-4 at a shape of 1e5); the summary counts those
  points.

  The layout programs weigh each comparator arm by its patients
  (`agd_row_weight`, from `.survival_arm_sizes()`), the frozen programs
  weighed the arms equally, and the two agree only where a population has
  one arm or arms of one size. On a two-treatment case whose comparator
  arms differ in size (the six `*_three_arms` cases) the comparisons above
  are made on the case's data with every arm weighted one; then the layout
  program on the patients' weights is compared with itself on those equal
  weights (side `weights`): the log density and gradient with and without
  the Jacobian and every output must be identical, except the moved ones,
  every prediction cell of the comparator population and every effect in
  it, which are judged against the reference on the patients' weights. The
  summary counts both. `--mutations` compiles
  deliberately wrong copies of the frozen programs and of their survival
  includes and requires each to be rejected by both program comparisons:
  each distribution's log survival, each censoring status of the parametric
  and the flexible row likelihoods, delayed entry of the index patients and
  of the comparator, the comparator arm or its predictions under the index
  study's shape or second shape, the index shape dropped where the studies
  share one, the spline coefficients without their random walk, the
  integration average over one point too few, tie multiplicities dropped, an
  interval's lower bound read from its upper bound or moved to its middle,
  the index treatment's predictions on the comparator's knots, the
  closed-form effect kept under different shapes, an effect with its
  treatments swapped, the comparator population read from the first arm
  only, the first shape given the second shape's prior, and under both
  relaxed programs the comparator slopes and their prior read from the index
  group. Every row of the coverage table (each kernel, each status, delayed
  entry, the shape structures, each program) must hold a mutation rejected
  by a wrong finite value, not only by a throw; the table is written to
  `coverage.csv`. On the `inst/stan` side the parametric cases are fitted
  by `mlumr_survival.stan` and the flexible cases by
  `mlumr_survival_mspline.stan`. The layout programs' outputs are read
  under the frozen programs' names (`mu[1]` as `mu_index`, `aux_of_mu[2]` as
  `aux_val_cmp`, `scoef_of_mu[2, k]` as `scoef_cmp[k]`, `surv_pop[1, 2]` as
  `surv_index_comparator`, and so on, with the duplicate
  `delta_conditional[2]` and the stored log prior dropped), and any other variable of nonzero size
  fails the name check. The program comparison must be exact,
  except above a shape of 500, where the values agree within the tolerance
  and the gradient is judged as above. The mutations of the layout program
  (the shape group of the AgD or the IPD rows, the second shape from the
  first group, the heterogeneity prior dropped, tie multiplicities dropped,
  the slope map's first column used throughout, the population arms weighted
  equally, every population averaged without weights, each arm given the
  size of another arm of its population, the weighted hazard's denominator,
  the effect intercepts swapped, the closed form kept under different
  shapes) must each be rejected, on two-treatment cases against the frozen
  programs, and on network cases and on the multi-arm cases whose
  estimands the frozen programs do not compute against the reference; the
  three weight controls are rejected by value on `weibull_spfa_three_arms`
  or `mspline_spfa_three_arms` and on a network population of two arms of
  40 and 20; so must their counterparts in
  `mlumr_survival_mspline.stan`, the weighted survival and effect at the
  start of follow-up, and the spline's own parts: predictions on another
  group's knots and the random-walk anchor of another group's knots, the
  integrated basis in place of the hazard basis, the restricted mean on
  another group's basis, the entry and an interval's lower bound dropped
  from the integrated basis increments, the random walk dropped, and the
  smoothing prior read from the first group or with another scale. A network case has no frozen program: the layout
  program is compared with the reference (the log density with and without
  the Jacobian, every output under its layout name) and its gradient with
  finite differences of the reference.
* `survival-rstan-check.R` loads the source tree and repeats the log density
  comparison with the package's rstan builds of the layout programs, each
  case with the program that fits its model, then samples two parametric
  and two flexible fixtures briefly, two of them with comparator arms of
  40, 27 and 13 patients, and compares every stored variable the reference
  computes, under the layout names, with the reference.
* `survival-draw-identity.R` samples one chain of each core case with the
  frozen program and with the layout program that fits its model, on the same data
  with the same seed, and requires every draw, under the frozen names, and
  every sampler diagnostic to be `identical()`. The layout program is built
  with the frozen `survival_functions.stan`, so that the programs alone are
  compared: an early warmup trajectory can reach a shape above 500, where
  the production include's gradient differs from the frozen one.
  `--production` compares the layout programs in `inst/stan` with the
  frozen programs built on the production `survival_functions.stan`, the
  pairing that shipped until the four programs left `inst/stan`.
* `build-incomplete-gamma-reference.R` writes
  `tests/testthat/incomplete-gamma-reference.rds`: both log tails of the
  regularized incomplete gamma function and the gamma and generalized gamma
  row likelihoods and log hazards, with their derivatives, in 256-bit
  arithmetic with Rmpfr, over shapes from 1e-12 to 1e8 (see its header).
  The shipped test `test-survival-gamma-large-shape.R` reads the file, so
  the tests need no Rmpfr. `incomplete-gamma-check.R` compiles a probe of
  `survival_functions.stan` with cmdstanr and compares every reference row,
  values and gradients, with the rows' tolerances; `--stan-dir` points it at
  another include directory, such as the frozen baseline. The log Q rows at
  a shape of 1e-12, whose shape derivative is inaccurate on the unchanged
  routes (up to 1e-2 relative, as in the frozen programs), are reported as
  known rather than failed.

```sh
Rscript tests/parity/build-consolidation-cases.R /tmp/survival/cases.rds
Rscript tests/parity/survival-consolidation-gate.R /tmp/survival/cases.rds \
  /tmp/survival/out --mutations
Rscript tests/parity/survival-rstan-check.R /tmp/survival/cases.rds
Rscript tests/parity/survival-draw-identity.R /tmp/survival/cases.rds \
  /tmp/survival/draws
Rscript tests/parity/build-incomplete-gamma-reference.R
Rscript tests/parity/incomplete-gamma-check.R /tmp/survival/gamma
```

`--only PATTERN` keeps the cases whose name matches; a mutation control then
runs only on the cases the pattern kept.

`--program NAME` keeps the cases whose stem is one of the six programs (the
four frozen programs and the two layout programs) and, with `--mutations`,
runs exactly that program's controls, each on every case it names. It relaxes
nothing: the run stops on an unknown program, on a case of no known program,
on a missing case that any control names, and on a row of the coverage table
that no control of any program serves; a row the program's own controls
serve must hold one of them rejected by value. `--list` prints the cases and
the controls a run would take, compiling nothing, which shows that the six
runs together compare every case and run every control:

```sh
for p in mlumr_survival_spfa mlumr_survival_relaxed \
         mlumr_survival_mspline_spfa mlumr_survival_mspline_relaxed \
         mlumr_survival mlumr_survival_mspline; do
  Rscript tests/parity/survival-consolidation-gate.R /tmp/survival/cases.rds \
    /tmp/survival/out --mutations --list --program "$p"
done | sort > /tmp/survival/programs.txt
Rscript tests/parity/survival-consolidation-gate.R /tmp/survival/cases.rds \
  /tmp/survival/out --mutations --list | sort | diff - /tmp/survival/programs.txt
```

CI runs the gate without `--mutations` on every pull request, in the "Parity
gates" job, and with them as one job per program, the programs read from the
gate's coverage rows: weekly, on dispatch, and on a pull request that touches
`inst/stan`, `tests/parity`, `src` or the workflow. The rstan check and the
draw identity script run locally only.

## Survival consolidation timing

`benchmark-survival-consolidation/` times the two layout programs against
the four frozen programs they replace, on 26 two-treatment fixtures, with
the frozen programs compiled a second time from a copy as a control (base
against base). Each side's Stan data are written once per fixture: the old
data by the R code of the pinned base commit (extracted with `git archive`
and loaded with `pkgload::load_all(compile = FALSE)`), the new data by this
checkout's. Before anything is timed, every fixture's old data must be a
subset of its new data, field by field `identical()`, and the old program
on the old data must equal the new program on the new data in log density
and gradient, and in every output under the gate's two-treatment view.

* `fixtures.R` builds the fixtures of one tree, and times its `mlumr()` up
  to the sampler (the capture of `reuse-fixtures.R`); it is the only script
  of the study that loads mlumr.
* `timing.R` prepares (fixtures, compilation of the ten executables with
  their build times and sizes, the equivalence check), and runs the pilot,
  the study, the fixed point series and the R preparation timing. A run is
  one chain run by the CmdStan executable itself; its measure is warmup
  plus sampling seconds over the leapfrog steps of both phases. Every run,
  compile, replicate and R process waits until the one-minute load is 6 or
  less. Each run is appended to `results/` as it ends and a rerun skips
  what is recorded.
* `judge.R` reads `results/` and writes `RESULTS.md`: the pooled ratio of
  ratios from a mixed model with a random intercept per fixture, the
  control on its own, the same without runs that ended above a load of 6,
  and the verdict against 1.03. `--selftest DIR` checks it on simulated
  studies with ratios 1.00 and 1.05.

```sh
Rscript tests/parity/benchmark-survival-consolidation/timing.R prepare
Rscript tests/parity/benchmark-survival-consolidation/timing.R pilot
Rscript tests/parity/benchmark-survival-consolidation/timing.R study 2
Rscript tests/parity/benchmark-survival-consolidation/timing.R fixed
Rscript tests/parity/benchmark-survival-consolidation/timing.R rprep
Rscript tests/parity/benchmark-survival-consolidation/judge.R \
  tests/parity/benchmark-survival-consolidation
```

The study as run (`RESULTS.md`, 12 December 2026). The pilot gave a
residual SD of the block log ratio of 0.016, for which one block per
fixture is enough; two were run, so that each fixture has both orders of
its quartets. The pooled ratio of ratios is 1.0085 (0.9949 to 1.0223),
with the control at 1.0091 (0.9976 to 1.0207): the bar of 1.03 is met.
The study was noisier than the pilot (residual SD 0.050, a half-width of
1.4 percent where 1 percent was planned), and one block is the reason:
block 1 of `lognormal_spfa`, in which a control run ended at a load of 133
and the control ratio is 1.145. Without the 16 runs that ended above a
load of 6 the ratio is 1.0143 (1.0074 to 1.0212), the cleaner figure, and
the bar is met there too. New over old without the control is 1.018 and
the fixed point series gives 1.018: the layout programs cost between one
and two percent per gradient evaluation.

The frozen programs carry the frozen `survival_functions.stan` and the
layout programs the current one, whose incomplete gamma code is newer.
Three things in the results come from that:

* The two gamma fixtures are 7 percent slower per gradient at the fixed
  point (1.066 and 1.075; 1.03 in the fits). With the layout programs
  built on the frozen include (`timing.R --frozen-include`, results in
  `frozen-include/`) the same series gives 0.99 and 1.03 for them and
  1.020 over all fixtures, so the layout costs gamma what it costs the
  others and the rest is the newer gamma code.
* One generalized gamma block took different leapfrog steps on the two
  sides.
* In one pilot block the frozen generalized gamma program stopped at
  initialization (the series of `boost::math::tgamma` did not converge)
  where the layout program ran.

R preparation is about 2 ms slower per fit: 24 of the 26 fixtures pass the
ratio flag of 1.25 (most between 1.35 and 1.78, one at 3.1 on 9 ms), and
none comes near the 50 ms flag. It is reported and accepted on absolute
time.

## Layout parity gate

`inst/stan/mlumr_binary.stan`, `mlumr_normal.stan` and `mlumr_poisson.stan`
each fit both models of their family with any number of treatments; the last
fits a count under the Poisson or the negative binomial likelihood, chosen by
its data. The binary and count programs also take a second likelihood for
their aggregate rows, chosen by `agd_family`: the two-parameter binomial,
Poisson counts with patients' binary outcomes by a follow-up time (the
complementary log-log link with the offset `log(t)`), binary rows by a
follow-up time with patients' counts, and the negative binomial on one side
only. Every
linear predictor is a row of one design times one coefficient vector: the
leading columns select an intercept (one per treatment, or one per study when
studies keep their own baselines, optionally with a hierarchical prior around
a treatment mean) and the rest hold the slope parameters: slope group s uses
parameter `slope_map[s, c]` for covariate c (one group under the shared
prognostic factor assumption, one per treatment or per class of treatments
under the relaxed model, where a covariate may keep one slope shared by every
group). Hierarchical intercepts are `mu_0 + d_trt + tau * z`, non-centered,
and are left out of the QR rotation. Individual patient data and
aggregate arms may come from any treatment. The generated quantities are
indexed by intercept and target population, and the reported effects are pairs
of intercepts in a population, all read from the data. The three programs
share that layout through `inst/stan/include/layout_*.stan` and
`estimand_data.stan`.

With two treatments each program has to reproduce mlumr 0.2.2, which had one
program per family and model.

* `two-treatment-baseline-0.2.2/`: the six programs
  (`mlumr_{binary,normal,poisson}_{spfa,relaxed}.stan`) and the includes they
  read, as they were at the 0.2.2 release, with a `MANIFEST.txt` of git blob
  hashes that the gate checks before it compiles anything.
* `build-layout-cases.R` builds the fixtures for each family. The "public"
  ones are the data a two-treatment call sends to the sampler, captured from
  the public route with the sampler replaced by a capture: every link, both
  models, QR, two aggregate rows of unequal size, one and three covariates,
  Student t priors, a separate comparator slope prior and no centering, and
  for the normal family a half Student t and an exponential prior on the
  residual SD. The 0.2.2 programs read the same list. Nine "layout" fixtures
  per family are layouts no public call builds yet, assembled from index
  vectors: three and four treatments, patients on two treatments, both models,
  every link, QR, Student t priors, study intercepts, a population pooled from
  five aggregate rows, and aggregate data alone. Patients have unequal
  exposures and aggregate rows unequal sample sizes and exposures, and the
  residual SD prior has a location away from zero. The negative binomial
  family has the same fixtures, with a half Student t and an exponential
  prior on its dispersion, and no 0.2.2 program to read them. Six "net_"
  fixtures per family are built by the package's own layout, design and QR
  code (`.build_layout()`, `.mlumr_qr_design()`, `.layout_stan_fields()`)
  from data of three treatments in nine studies: one covariate relaxed and
  one shared, slope classes, treatment intercepts under QR, and hierarchical
  intercepts under SPFA (Student t priors), with partial relaxation under QR
  and with slope classes, the between-study SD prior a half Student t, a
  half normal and an exponential in turn. The builder adds effects and slope
  contrasts to them, which the layout of that shape does not report. The
  same fifteen layout and network fixtures are built for each pair of
  likelihoods, named `<IPD>_<AgD>`: `binomial2` (the binary program with the
  two-parameter binomial, under every link), `binomial_poisson` (the binary
  program with Poisson rows and the patients' follow-up times),
  `poisson_binomial` and `poisson_binomial2` (the count program with binary
  rows and their follow-up times), `negbinomial_poisson` and
  `poisson_negbinomial`; `binomial_poisson` holds sixteen, the fifteen and
  the patients fixture named below. The aggregate rows of a count
  population are weighted by `agd_target_weight`, which only the generated
  quantities read.
  The fixtures send their rows' exposures there (`n * t` for binary rows),
  and the public count cases declare `rate_row_weights = "exposure"`, so
  that they stay the record of the weighting 0.2.2 fitted; two cases send
  the rows' sizes instead (`rate_row_weights = "patients"`): the Poisson
  public case `log_relaxed_two_agd_rows_patients`, compared with the R
  reference because 0.2.2 could not weigh it, and the layout fixture
  `two_pooled_populations_patients_relaxed_<link>` of `poisson` and
  `binomial_poisson`, two populations of two rows whose sizes and exposures
  give different shares. They have no
  0.2.2 program. Ten families end in `_strata`. Seven of them (`binomial`,
  `binomial2`, `binomial_poisson`, `poisson`, `negbinomial`,
  `poisson_binomial2`, `normal`) are the
  same fixtures with the first, third, ... aggregate rows given as strata
  (`set_strata()`), their patients in whole counts `c_int` at the points, a
  third of the points with count 0, so that every average over a stratified
  row's points is weighted by `c / n` (the kernels of
  `count-row-reference.R`). Every other fixture sends `weighted = 0`. The
  two-moment count model (`agd_family = 5`) and the exact likelihood
  (`agd_family = 6`) have the families `binomial_moments` and
  `binomial_exact` (the binary program under every link, the second reading
  every row without strata at the averaged probability),
  `poisson_binomial_moments` (the count program), and
  the other three, `binomial_moments_strata`, `binomial_exact_strata` and
  `poisson_binomial_exact_strata`, whose stratified rows are read at their
  weights or, exactly, at their counts. `binomial_moments` adds one fixture,
  `floor_row_spfa_logit`: a row of two patients whose first point lies far
  from its other fifteen, so that its variance falls below the floor of its
  mean. Last, `no_covariates_*` are models without covariates, whose design
  is the intercept columns alone, under the binomial (logit and probit), the
  two-parameter binomial, the normal (identity and log), the Poisson and the
  negative binomial: patients of one intercept and of two, two empty slope
  groups, the QR form, aggregate rows alone, and hierarchical intercepts with
  and without patients. `prior_families_net_*` are copies of three "net_"
  fixtures of the binomial, normal, Poisson and negative binomial families
  with the flat, log-normal and log Student t priors of `prior-families.R`.
* `layout-parity-gate.R` compares, at the origin and six seeded unconstrained
  points, within `1e-8 + 1e-10 * max(|x|, |y|)`:
  * for a two-treatment fixture of a family 0.2.2 fitted, the 0.2.2 program
    and the current program on
    the same data: the log density, the gradient, and every transformed
    parameter and generated quantity the 0.2.2 program reports (coefficients,
    the residual SD, predictions on the response and link scales in both
    populations, effects, effect modification, pointwise log likelihoods),
    each matched by name to the current program's output;
  * for the other fixtures, every negative binomial one among them, the
    current program and the model written in R
    from its definition (`layout-reference.R`): the log density, the pointwise
    log likelihoods, the stored log prior by component, every estimand, and the gradient against Richardson
    central differences of the R density (within
    `1e-7 + 1e-6 * max(|x|, |y|)`). The reference forms each linear predictor
    from the index vectors and the slope map and never reads the design; it
    gives each slope parameter one prior, and hierarchical intercepts their
    own priors, and recovers their slopes from the slope block of `R_inv`. A
    sampling statement leaves the terms without a parameter out of the log
    density, so the reference subtracts them there and keeps them in the
    pointwise terms.

  `--mutations` also compiles deliberately wrong copies of each program and
  requires each to be rejected, by the 0.2.2 comparison and by the R
  comparison where both apply: one prior for every slope group, a wrong
  intercept in each form of the fused GLM, the aggregate likelihood at the
  average predictor (for the normal family under the log link, since the
  identity link cannot tell), a shifted pointwise term, equal weights for the
  aggregate rows of a population (for the count families also their
  exposures, and the target weights of the other population, in place of
  their target weights, rejected on the cases that send sizes), one slope group for every estimand, an
  effect read in the wrong population; for the normal family also the
  residual SD in place of an aggregate standard error and a residual SD prior
  moved to zero; for the Poisson family also the patients' exposures dropped
  from either form of the likelihood, with and without hierarchical
  intercepts, and patients weighted by exposure in a
  population; for the negative binomial family the Poisson statements under
  its switch, the size taken as `1 / inv_sqrt_phi`, the patients' exposures
  dropped with and without hierarchical intercepts, the total of a row given one patient's size, the size it has
  under equal rates or no exposure, and a dispersion prior moved to zero,
  dropped, or the Poisson statements for the patients or for the rows.
  For the two-parameter binomial: the plain binomial in its place in the
  density and in the pointwise terms, the size `n` in place of
  `n * mean(p)^2 / mean(p^2)`, the averaged probability in place of
  `mean(p^2) / mean(p)`, and rows weighted equally; for binary data with
  Poisson rows: the follow-up offsets dropped, the rows sent to the binomial
  branch, the rows reading the first intercept, a pointwise term without its
  exposure, a hazard estimand with the offset, rows weighted equally and an
  effect read in the wrong population; for counts with binary rows: the
  rows' follow-up offsets dropped in the density or the pointwise terms, the
  first intercept for every row, equal weights, and the plain binomial in
  place of the two-parameter one; for the negative binomial on one side:
  each side under the other side's likelihood, in the density and in the
  pointwise terms, and no dispersion prior. For rows given as strata: the
  counts ignored, the points weighted equally, the model block's unweighted
  functions, the pointwise terms and the populations read unweighted, and
  for the two-parameter binomial the size `n` and the plain binomial in its
  place, for the negative binomial the size `n * phi`, for the count
  program's binary rows the follow-up times dropped, and for the normal
  program the weighted mean of each link read unweighted, a stratified row
  at twice its standard error, and the coefficients of hierarchical
  intercepts not formed for the weighted rows. For the two-moment
  count model: `s = 0` (the binomial at the averaged probability), the
  Bernoulli piece dropped, the floor not applied, and the count program's
  rows read by the plain binomial. For the exact likelihood: the count
  alone changed by one, one stratum dropped, the counts of another
  stratified row, and the plain binomial in its place; there the points
  weighted equally change only the populations.
  In every program, the slope map read from the first group, a shared slope
  given its prior once per group, every group given the prior of all its
  slopes, one prior for every group that takes only the slopes it is first
  to use, consecutive slopes read from the first group's start and the
  others from the first group's positions, slopes that are not consecutive
  read as if they were, and for hierarchical intercepts: no
  treatment effect in their mean, deviations not scaled by the between-study
  SD, the treatment of an intercept read as its slope group, the aggregate
  likelihood reading the first intercept for every intercept, no prior on the
  deviations, the between-study SD prior moved to zero, the intercept prior
  on the treatment differences, the fixed intercept prior in place of the
  hierarchical ones, coefficients not mapped back from the QR scale with and
  without hierarchical intercepts, and estimands
  standardized with the treatment mean. Mutations of an include are compiled
  with an edited copy of `inst/stan/include`. A mutant that throws on a
  case counts as rejected there (the program would refuse the fit), and
  `mutations.csv` marks it in `threw`; one that fails to compile stops the
  gate. A data control swaps two design columns of a fixture, which the
  comparison must also reject.

* `layout-rstan-check.R` loads the source tree and repeats the log density
  and gradient comparison against the R density on every fixture with the
  programs as the package compiles them for rstan, then samples a
  three-treatment fixture and a hierarchical fixture under QR of each family
  briefly and compares their estimand draws with the reference. rstan reads
  empty and length-one arrays differently from CmdStan, and the gate above
  never loads the package's own build.

Under the probit link the gradient differs from finite differences of the
program's own log density by up to 6.2e-6 of the largest component, because
Stan's derivative of `std_normal_lcdf()` is inexact; the log density agrees to
1e-10. The 0.2.2 probit programs call the same helper, and the two-treatment
comparison between programs is exact under every link. The gate allows 5e-5 of
the largest gradient component for probit layouts compared with finite
differences and nothing extra under the other links, where the same
structures are compared exactly.

The central differences take a step of 1e-3, except in the two-moment count
model (`agd_family = 5`, `grad_step()` in `layout-reference.R`), which takes
1e-5. Its log mass has a continuous gradient, but its curvature jumps where
the expected count of a row's smaller tail is a whole number, and a window of
1e-3 straddles such a point in about one gradient point in five; the gate
stops if any case of a moment family, or any other case, takes the other step.

```sh
Rscript tests/parity/build-layout-cases.R /tmp/layout/cases.rds
Rscript tests/parity/layout-parity-gate.R /tmp/layout/cases.rds /tmp/layout/out \
  --mutations
Rscript tests/parity/layout-rstan-check.R /tmp/layout/cases.rds
```

`--only PATTERN` keeps the cases whose name matches, for example
`--only '^normal_'` for one family. A mutation control then runs on the
cases the pattern kept, and not at all when it kept none of them. A run
without `--only` must hold a case of every family and every case a control
names.

`--family NAME` keeps the cases of one family of `families` and, with
`--mutations`, runs exactly that family's controls. It relaxes nothing: the
run stops on an unknown family, on a cases file without a case of every
family, and on a missing case that one of the family's controls names. CI
runs the mutation controls as one job per family, and the runs of all the
families together compare every case and run every control of a run of
everything. `--list` prints the cases and the controls a run would take,
compiling nothing, which shows that over every family of `families`:

```sh
families=$(Rscript -e 'source("tests/parity/count-row-reference.R")
  source("tests/parity/layout-reference.R"); cat(names(families))')
for f in $families; do
  Rscript tests/parity/layout-parity-gate.R /tmp/layout/cases.rds /tmp/layout/out \
    --mutations --list --family "$f"
done | sort > /tmp/layout/families.txt
Rscript tests/parity/layout-parity-gate.R /tmp/layout/cases.rds /tmp/layout/out \
  --mutations --list | sort | diff - /tmp/layout/families.txt
```
