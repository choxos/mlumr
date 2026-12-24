## Submission

This is an update of mlumr from 0.2.2, which was accepted on 2026-12-07, to
0.3.0. `NEWS.md` lists the changes. The main ones are models for more than two
treatments or studies, negative binomial and ordered categorical outcomes, and
a new default construction of the integration points. Some defaults change
results; `NEWS.md` lists each one with the call that reproduces the results of
0.2.2.

## R CMD check results

Local `R CMD check --as-cran mlumr_0.3.0.tar.gz` on macOS 27.2.1
(aarch64-apple-darwin23), R 4.6.2:

* 0 errors
* 0 warnings
* 0 notes

`cmdstanr` is in Suggests and is not in a mainstream repository. It is
available from the declared
`Additional_repositories: https://mc-stan.org/r-packages`.

Tests under `--as-cran`: `[ FAIL 0 | WARN 25 | SKIP 23 | PASS 2230 ]`. To keep
the check short, CRAN runs a quick part of the suite: 30 files that cover the
data functions, every outcome family and the functions that read a fit. The
Stan-sampling tests in them are marked `skip_on_cran()` because each one
samples a model. The whole suite runs in a separate CI job with
`NOT_CRAN=true` (below).

## Test environments

* local macOS 27.2.1 (aarch64-apple-darwin23), R 4.6.2
* GitHub Actions, `R CMD check --no-manual --as-cran`, R release: macOS,
  Windows and Ubuntu. Status OK on each.
* GitHub Actions, `R CMD check --no-manual --as-cran`, Ubuntu: R oldrel-1,
  Status OK, and R devel (2026-12-22 r91143), 1 NOTE, explained below.
* GitHub Actions, Ubuntu, R release, full test suite with the Stan tests
  enabled under CmdStan: 45367 passed, 0 failed, 0 skipped.

The note on R devel comes from the check of native routine registration added
in r91138:

    Please ensure forceSymbols = TRUE in dynlib 'mlumr'.

The package registers its routines and turns dynamic lookup off. It cannot
force symbols yet: its Stan models are Rcpp modules, and `Rcpp::Module()` looks
up the entry point of a module by name, which fails once symbols are forced, so
the package would not load. The Rcpp maintainers are changing this
(<https://github.com/RcppCore/Rcpp/issues/1539>), and we will force symbols
once a released Rcpp allows it.

## Reverse dependencies

There are none on CRAN.

## Notes to CRAN reviewers

* The package embeds six Stan models: binary, normal, count, ordered
  categorical, and parametric and M-spline survival. 0.2.2 had ten; the shared
  and relaxed variants of a model are now one program. They are compiled at
  install time through the standard rstantools pipeline, so installation takes
  several minutes of C++ compilation.
* The installed size is 21.2 Mb: `libs` 10.0 Mb (the compiled Stan models),
  `R` 5.0 Mb and `doc` 4.7 Mb. As with other Stan-backed packages such as
  `rstanarm`, the shared library is the largest part. The source tarball is
  5.6 Mb.
* `cmdstanr` is an optional backend. rstan is the default engine and is on
  CRAN. Examples and tests do not require cmdstanr, and the cmdstanr
  comparison code is skipped unless cmdstanr and CmdStan are available.
* Eight of the ten vignettes report Stan fits or a timing study, so they are
  pre-rendered and shipped through the `R.rsp::asis` engine; re-building them
  runs no Stan. The other two are knitr vignettes: `introduction` evaluates no
  code, and `data-preparation` runs data-setup code only, with no model
  fitting.
