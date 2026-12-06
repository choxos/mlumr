# Parity gates

Two gates live here, both excluded from the package build (`.Rbuildignore`):
the survival gate and the binary gate. Neither loads mlumr in the process
that compares, because cmdstanr's model methods link their own copy of TBB,
which cannot share a process with the package's.

## Survival parity gate

The four survival models in `inst/stan` compute each comparator arm's linear
predictor once per parameter evaluation and reuse it across the arm's
pseudo-individuals, a change suggested by Tim Disher (@timdisher). They also
accept a multiplicity per comparator row, so that `mlumr()` can send one row
for each group of tied pseudo-individuals. `mlumr(optimization = )` selects
both, either or neither. This directory holds
the evidence that neither changes anything the models compute, and the gate
that keeps it that way. It is excluded from the package build
(`.Rbuildignore`).

* `survival-baseline-6a366a0/`: the four survival models as they were at
  commit `6a366a0`, before the reuse, and their eight includes, with
  `MANIFEST.txt` listing their git blob hashes. Six includes are as they were
  at `6a366a0`. `survival_functions.stan` and
  `survival_mspline_functions.stan` were refreshed to the production copies
  when 0.2.1 fixed two gradient defects in them (an overflowing cumulative
  hazard and the gamma shape derivatives), so that the gate keeps comparing
  the reuse alone. The models are therefore 0.2.0's models with 0.2.1's
  survival helpers. These are frozen: the gate stops if one changes, and an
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
  CmdStan and compare, at the same unconstrained points, the log density and
  its gradient (with and without the Jacobian), the constrained parameters and
  every generated quantity, componentwise within `1e-8 + 1e-10 * max(|x|, |y|)`.
  A fixture with ties runs again with the collapsed rows on the production
  side and every row on the frozen side; the production `log_lik_agd` is
  repeated over the original rows by the row map before it is compared. With
  every multiplicity 1 and the reuse off, the log density and gradient must
  equal the frozen model's exactly. `--mutations` also checks that
  deliberately wrong models, and a wrong row map, are caught.
* `benchmark/`: the per-evaluation timing, memory and full-fit measurements
  behind the NEWS statement.

The source contract (each production model is the frozen model plus the reuse
and the multiplicity, token for token) is
`tests/repo/test-survival-reuse-contract.R`.

Run from the package root, in two processes:

```sh
Rscript tests/parity/build-reuse-cases.R /tmp/parity/cases.rds
Rscript tests/parity/reuse-parity-gate.R /tmp/parity/cases.rds /tmp/parity/out \
        --mutations --exe-dir /tmp/parity/exe
```

The gate never loads mlumr: cmdstanr's model methods link their own copy of
TBB, which cannot share a process with the package's. CI runs both steps in the
full-test-suite job.

## Binary parity gate

`inst/stan/mlumr_binary.stan` fits both binary models with any number of
treatments. Every linear predictor is a row of one design times one coefficient
vector: the leading columns select an intercept (one per treatment, or one per
study when studies keep their own baselines) and the rest hold the covariates
in the row's slope group (one group under the shared prognostic factor
assumption, one per treatment under the relaxed model). Individual patient
data and aggregate arms may come from any treatment. The generated quantities
are indexed by intercept and target population, and the reported effects are
pairs of intercepts in a population, all read from the data.

With two treatments the program has to reproduce mlumr 0.2.2, which had one
program per model.

* `two-treatment-baseline-0.2.2/`: `mlumr_binary_spfa.stan`,
  `mlumr_binary_relaxed.stan` and the includes they read, as they were at the
  0.2.2 release, with a `MANIFEST.txt` of git blob hashes that the gate checks
  before it compiles anything.
* `build-binary-cases.R` builds the fixtures. Sixteen are the data a
  two-treatment call sends to the sampler, captured from the public route with
  the sampler replaced by a capture: three links, both models, QR, two
  aggregate rows, one and three covariates, Student t priors, a separate
  comparator slope prior and no centering. The 0.2.2 programs read the same
  list. Nine are layouts no public call builds yet, assembled from index
  vectors: three and four treatments, patients on two treatments, both models,
  three links, QR, Student t priors, study intercepts, a population pooled
  from five aggregate rows, and aggregate data alone.
* `binary-parity-gate.R` compares, at the origin and six seeded unconstrained
  points, within `1e-8 + 1e-10 * max(|x|, |y|)`:
  * for a two-treatment fixture, the 0.2.2 program and the current program on
    the same data: the log density, the gradient, and every transformed
    parameter and generated quantity the 0.2.2 program reports (coefficients,
    probabilities and their logs in both populations, odds ratios, risk
    differences, risk ratios, effect modification, pointwise log
    likelihoods), each matched by name to the current program's output;
  * for the other fixtures, the current program and the model written in R
    from its definition (`binary-reference.R`): the log density, the pointwise
    log likelihoods, every estimand, and the gradient against Richardson
    central differences of the R density (within
    `1e-7 + 1e-6 * max(|x|, |y|)`). The reference forms each linear predictor
    from the index vectors and never reads the design.

  `--mutations` also compiles deliberately wrong copies of the program (one
  prior for every slope group, a wrong intercept in each form of the fused
  GLM, the binomial probability at the average predictor, a shifted pointwise
  term, equal weights for the aggregate rows of a population, one slope group
  for every estimand, an effect read in the wrong population) and requires
  each to be rejected, by the 0.2.2 comparison and by the R comparison where
  both apply.

* `binary-rstan-check.R` loads the source tree and repeats the log density
  and gradient comparison against the R density on every fixture with the
  program as the package compiles it for rstan, then samples a three-treatment
  fixture briefly and compares its estimand draws with the reference. rstan
  reads empty and length-one arrays differently from CmdStan, and the gate
  above never loads the package's own build.

Under the probit link the gradient differs from finite differences of the
program's own log density by up to 6.2e-6 of the largest component, because
Stan's derivative of `std_normal_lcdf()` is inexact; the log density agrees to
1e-10. The 0.2.2 probit programs call the same helper, and the two-treatment
comparison between programs is exact under every link. The gate allows 5e-5 of
the largest gradient component for probit layouts compared with finite
differences and nothing extra under the other links, where the same
structures are compared exactly.

```sh
Rscript tests/parity/build-binary-cases.R /tmp/binary/cases.rds
Rscript tests/parity/binary-parity-gate.R /tmp/binary/cases.rds /tmp/binary/out \
  --mutations
Rscript tests/parity/binary-rstan-check.R /tmp/binary/cases.rds
```
