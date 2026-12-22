# mlumr: Multilevel Unanchored Meta-Regression <img src="man/figures/logo.png" align="right" height="139" alt="mlumr logo" />

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/mlumr)](https://CRAN.R-project.org/package=mlumr)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/mlumr)](https://cran.r-project.org/package=mlumr)
[![R-universe](https://choxos.r-universe.dev/mlumr/badges/version)](https://choxos.r-universe.dev/mlumr)
[![R-CMD-check](https://github.com/choxos/mlumr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/choxos/mlumr/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/choxos/mlumr/graph/badge.svg)](https://app.codecov.io/gh/choxos/mlumr)
[![pkgdown](https://github.com/choxos/mlumr/actions/workflows/pkgdown.yaml/badge.svg)](https://choxos.github.io/mlumr/)
[![Lifecycle: maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html#maturing)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![DOI](https://zenodo.org/badge/1177379123.svg)](https://doi.org/10.5281/zenodo.23341927)
[![Archived on Software Heritage](https://archive.softwareheritage.org/badge/origin/https://github.com/choxos/mlumr/)](https://archive.softwareheritage.org/browse/origin/?origin_url=https://github.com/choxos/mlumr)
<!-- badges: end -->

**mlumr** implements multilevel unanchored meta-regression (ML-UMR), a
population-adjusted method for indirect comparisons of treatments studied in
single-arm trials, where no common comparator connects the evidence. It
combines individual patient data (IPD) for some treatments with published
aggregate data (AgD) for others, adjusts for differences in prognostic factors
between the study populations, and reports treatment effects in any chosen
target population. ML-UMR adapts multilevel network meta-regression (ML-NMR;
Phillippo et al., 2020) to fully unanchored evidence.

## Features

- Bayesian ML-UMR models fitted with [Stan](https://mc-stan.org/): the shared
  prognostic factor assumption (SPFA) model and the relaxed model, which
  estimates effect modification.
- Binary, continuous, count, ordered categorical and time-to-event outcomes.
- Two treatments, or several treatments and studies in one model.
- Population adjustment by quasi-Monte Carlo integration over each aggregate
  population, with covariate dependence through a Gaussian copula.
- Marginal and conditional estimands in the index, comparator or any
  user-specified target population, with treatment rankings for several
  treatments.
- Frequentist benchmarks behind the same data interface: simulated treatment
  comparison (STC) and a naive unadjusted comparison.
- Diagnostics and sensitivity analyses: population overlap, integration
  accuracy, identification of the relaxed model, prior sensitivity, and
  model comparison by LOO-CV, WAIC and DIC.

## Installation

Install the released version from CRAN:

```r
install.packages("mlumr")
```

or the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("choxos/mlumr")
```

mlumr compiles its Stan models at installation, so a C++ toolchain is needed:
the Xcode Command Line Tools on macOS,
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, and `g++`
with `make` on Linux. The default backend is
[rstan](https://mc-stan.org/rstan/); [cmdstanr](https://mc-stan.org/cmdstanr/)
can be used instead (see `?mlumr_engine`).

## Example

A binary outcome with IPD for treatment A and aggregate data for treatment B:

```r
library(mlumr)
set.seed(2026)

# Individual patient data for the index treatment
ipd_df <- data.frame(
  trt = "A",
  response = rbinom(500, 1, 0.55),
  older = rbinom(500, 1, 0.40),
  female = rbinom(500, 1, 0.55)
)
ipd <- set_ipd(ipd_df, treatment = "trt", outcome = "response",
               covariates = c("older", "female"))

# Published aggregate data for the comparator
agd_df <- data.frame(
  trt = "B", n = 400, r = 148,
  older_mean = 0.35, female_mean = 0.50
)
agd <- set_agd(agd_df, treatment = "trt", outcome_n = "n", outcome_r = "r",
               cov_means = c("older_mean", "female_mean"),
               cov_types = c("binary", "binary"))

# Combine the sources and add integration points
dat <- combine_data(ipd, agd)
dat <- add_integration(dat, n_int = 64,
  older = distr(qbern, prob = older_mean),
  female = distr(qbern, prob = female_mean)
)

# Fit the SPFA model and summarize the marginal log odds ratio
fit <- mlumr(dat, model = "spfa", chains = 4, iter = 2000, seed = 2026)
marginal_effects(fit, effect = "lor")

# Frequentist benchmarks on the same data
stc(dat)
naive(dat)
```

## Outcomes and models

| Outcome | Family | Links or baselines |
|:--------|:-------|:-------------------|
| Binary | `binomial` | logit, probit, cloglog |
| Continuous | `normal` | identity, log |
| Count | `poisson`, `negbinomial` | log, with exposure |
| Ordered categorical | `ordered` | logit, probit, cloglog |
| Time to event | `survival` | parametric (exponential, Weibull, Gompertz, lognormal, log-logistic, gamma, generalized gamma) or flexible (M-spline, piecewise exponential) baselines |

For survival outcomes the aggregate arms are reconstructed from published
Kaplan-Meier curves (`set_agd_surv()`), and effects are reported as hazard
ratios or time ratios and as differences and ratios of restricted mean survival
time. `vignette("survival-outcomes")` explains the choice of baseline, the
handling of the baseline shape across studies, and how to read the marginal
hazard ratio.

## Choosing a method

| | ML-UMR SPFA | ML-UMR relaxed | STC | Naive |
|:--|:--:|:--:|:--:|:--:|
| Covariate adjustment | Joint model | Joint model | Outcome regression | None |
| Effect modification | Assumed absent | Estimated | Not captured | Not applicable |
| Uncertainty | Posterior | Posterior | Delta method or bootstrap | Delta method |
| Target population | Any | Any | Comparator, or any study population with several treatments | Observed populations |

ML-UMR is intended for fully unanchored comparisons, where the treatments of
interest come from single-arm studies. When randomized trials share a common
arm or are otherwise connected, use an anchored method such as ML-NMR (for
example with [multinma](https://dmphillippo.github.io/multinma/)); connected
evidence should not be broken into single-arm data to fit ML-UMR.
`vignette("choosing-a-method")` compares the assumptions of each method and
gives a decision guide.

## Documentation

The [package website](https://choxos.github.io/mlumr/) hosts the reference
manual and the articles:

- **Getting started:** `vignette("introduction")` and
  `vignette("data-preparation")`.
- **Worked examples by outcome:** `vignette("binary-outcomes")` (binary and ordered),
  `vignette("continuous-outcomes")`, `vignette("count-outcomes")` and
  `vignette("survival-outcomes")`.
- **Methods:** `vignette("fitting-and-diagnostics")`,
  `vignette("choosing-a-method")`, `vignette("subgroup-identification")` and
  `vignette("survival-optimization")`.

## Relation to multinma

mlumr builds on the [multinma](https://github.com/dmphillippo/multinma)
package and reuses several of its function names (`set_ipd()`, `set_agd()`,
`add_integration()`, `distr()`, `marginal_effects()` and others) for related
concepts. The two packages are not interchangeable: their data objects,
arguments and models differ, so a multinma analysis has to be translated
explicitly. When both packages are attached, call functions with the namespace
prefix (`mlumr::set_ipd()`, `multinma::set_ipd()`).

## Citation

To cite mlumr, use `citation("mlumr")`. Each release is archived on
[Zenodo](https://doi.org/10.5281/zenodo.23341927); citation and software
metadata are provided in [`CITATION.cff`](CITATION.cff) and
[`codemeta.json`](codemeta.json).

The method is described in:

> Chandler, C. & Ishak, K. J. (2026). Anchors away: navigating single-arm
> indirect comparisons with multilevel unanchored meta-regression (ML-UMR-SA).
> arXiv:2606.20341.
> [doi:10.48550/arXiv.2606.20341](https://doi.org/10.48550/arXiv.2606.20341)

> Chandler, C. & Ishak, J. (2025). Anchors away: navigating unanchored indirect
> comparisons with multilevel unanchored meta-regression (ML-UMR). *Value in
> Health*, 28(12), S498.
> [doi:10.1016/j.jval.2025.09.3319](https://doi.org/10.1016/j.jval.2025.09.3319)

> Chandler, C. & Ishak, J. (2026). Surviving unanchored indirect comparisons:
> an extension of multilevel unanchored meta-regression (ML-UMR) for survival
> analyses. *Value in Health*, 29(6), S324.
> [doi:10.1016/j.jval.2026.03.1630](https://doi.org/10.1016/j.jval.2026.03.1630)

> Phillippo, D. M., Dias, S., Ades, A. E., Belger, M., Brnabic, A., Schacht,
> A., Saure, D., Kadziola, Z. & Welton, N. J. (2020). Multilevel network
> meta-regression for population-adjusted treatment comparisons. *Journal of
> the Royal Statistical Society: Series A*, 183(3), 1189-1210.
> [doi:10.1111/rssa.12579](https://doi.org/10.1111/rssa.12579)

## Authors

- [Ahmad Sofi-Mahmudi](https://orcid.org/0000-0001-6829-0823) (author, maintainer)
- [Conor Chandler](https://orcid.org/0000-0002-1365-9002) (author)

## Acknowledgments

mlumr is an adaptation of the GPL-3 licensed
[multinma](https://github.com/dmphillippo/multinma) package, whose quasi-Monte
Carlo and Gaussian copula integration it reuses. The reuse of each aggregate
arm's linear predictor across its reconstructed patients in the survival models
was suggested by [Tim Disher](https://github.com/timdisher) (Sandpiper Analytics).

Portions of the package code, documentation, and Stan models were drafted and
reviewed with the assistance of large language models: Anthropic's Claude Opus
4.6 to 5.5 and Claude Fable 5.1 and 5.2 (via
[Claude Code](https://www.anthropic.com/claude-code)) and OpenAI's ChatGPT 5.4
to 6.3 (via [Codex](https://openai.com/codex/)).
All methodological choices, design decisions, and the final review and
validation were performed by the named authors, who take responsibility for the
package's contents.

## License

GPL-3. See [LICENSE](https://www.gnu.org/licenses/gpl-3.0) for the full text.
