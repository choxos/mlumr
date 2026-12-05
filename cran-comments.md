## Submission

This is an update of mlumr from 0.2.1, which is on CRAN, to 0.2.2. `NEWS.md`
lists the changes. The survival models can enter tied comparator
pseudo-individuals into the likelihood as one row weighted by their number,
which shortens sampling without changing the statistical model or the
pointwise log-likelihood used by LOO, WAIC and DIC. The `optimization`
argument of `mlumr()` now selects the optimizations by name; the logical
values of 0.2.1 are still accepted with their earlier meaning. The article
"Survival fits with and without optimization" reports a new run of its
simulation study.

## R CMD check results

Local `R CMD check --as-cran mlumr_0.2.2.tar.gz` on macOS 27.2.1
(aarch64-apple-darwin23), R 4.6.0:

* 0 errors
* 0 warnings
* 1 note, from the CRAN incoming feasibility check:
  * "Days since last update: 2". 0.2.1 was accepted on 2026-12-03.
  * It also reports that `cmdstanr` is in Suggests and is not in a mainstream
    repository. It is available from the declared
    `Additional_repositories: https://mc-stan.org/r-packages`.

Tests under `--as-cran`: `[ FAIL 0 | WARN 32 | SKIP 102 | PASS 3170 ]`. Of the
102 skips, 101 are the Stan-sampling tests, which are marked `skip_on_cran()`
because each one compiles or samples a model. They run in a separate CI job
with `NOT_CRAN=true` (below), where they pass. The other one reads a file that
exists only in a source checkout, and runs in that CI job too.

## Test environments

* local macOS 27.2.1 (aarch64-apple-darwin23), R 4.6.0
* GitHub Actions, `R CMD check --no-manual --as-cran`, R release: macOS,
  Windows and Ubuntu. Status OK on all three.
* GitHub Actions, `R CMD check --no-manual --as-cran`, Ubuntu: R devel and
  R oldrel-1. Status OK on both.
* GitHub Actions, Ubuntu, R release, full test suite with the Stan tests
  enabled under CmdStan: 5144 passed, 0 failed, 0 skipped.

## Reverse dependencies

None. No CRAN package depends on, imports, suggests or links to mlumr.

## Notes to CRAN reviewers

* The package embeds ten Stan models: binomial, normal and Poisson, each with
  SPFA and relaxed variants, plus parametric and M-spline survival in both
  variants. They are compiled at install time through the standard rstantools
  pipeline, so installation takes several minutes of C++ compilation.
* The installed size is 15.4 Mb: `libs` 10.3 Mb (the compiled Stan models),
  `R` 2.0 Mb and `doc` 2.3 Mb. As with other Stan-backed packages such as
  `rstanarm` and `brms`, the shared library dominates. The source tarball is
  2.2 Mb.
* `cmdstanr` is an optional backend. rstan is the default engine and is on
  CRAN. Examples and tests do not require cmdstanr, and the cmdstanr
  comparison code is skipped unless cmdstanr and CmdStan are available.
* Eight of the ten vignettes report Stan fits or a timing study, so they are
  pre-rendered and shipped through the `R.rsp::asis` engine; re-building them
  runs no Stan. The other two are knitr vignettes: `introduction` evaluates no
  code, and `data-preparation` runs data-setup code only, with no model
  fitting.
