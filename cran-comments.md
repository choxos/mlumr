## Submission

This is an update of mlumr from 0.2.0, which is on CRAN, to 0.2.1. `NEWS.md`
lists the changes. The four survival models compute each comparator arm's
linear predictor once per evaluation, which shortens sampling without changing
the statistical model, and a new `mlumr()` argument, `optimization`, turns
that off. Two fixes to the gradients of the survival likelihoods make them
finite where a cumulative hazard overflows and make the shape gradients of the
gamma and generalized gamma distributions agree with finite differences, and
`prior_sensitivity()` stops with an error where it used to return an
incomplete table.

## R CMD check results

Local `R CMD check --as-cran mlumr_0.2.1.tar.gz` on macOS 27.2.1
(aarch64-apple-darwin23), R 4.6.0:

* 0 errors
* 0 warnings
* 0 notes. The CRAN incoming feasibility check reports, as information, that
  `cmdstanr` is in Suggests and is not in a mainstream repository. It is
  available from the declared
  `Additional_repositories: https://mc-stan.org/r-packages`.

Tests under `--as-cran`: `[ FAIL 0 | WARN 32 | SKIP 98 | PASS 2874 ]`. Of the
98 skips, 97 are the Stan-sampling tests, which are marked `skip_on_cran()`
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
  enabled under CmdStan: 4768 passed, 0 failed, 0 skipped.

## Reverse dependencies

None. No CRAN package depends on, imports, suggests or links to mlumr.

## Notes to CRAN reviewers

* The package embeds ten Stan models: binomial, normal and Poisson, each with
  SPFA and relaxed variants, plus parametric and M-spline survival in both
  variants. They are compiled at install time through the standard rstantools
  pipeline, so installation takes several minutes of C++ compilation.
* The installed size is 15.2 Mb: `libs` 10.2 Mb (the compiled Stan models),
  `R` 2.0 Mb and `doc` 2.2 Mb. As with other Stan-backed packages such as
  `rstanarm` and `brms`, the shared library dominates. The source tarball is
  2.0 Mb.
* `cmdstanr` is an optional backend. rstan is the default engine and is on
  CRAN. Examples and tests do not require cmdstanr, and the cmdstanr
  comparison code is skipped unless cmdstanr and CmdStan are available.
* Eight of the ten vignettes report Stan fits or a timing study, so they are
  pre-rendered and shipped through the `R.rsp::asis` engine; re-building them
  runs no Stan. The other two are knitr vignettes: `introduction` evaluates no
  code, and `data-preparation` runs data-setup code only, with no model
  fitting.
