# Survival parity gate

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
