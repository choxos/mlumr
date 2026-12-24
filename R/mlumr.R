#' Refuse normal IPD that its own covariates fit exactly
#'
#' With an exact fit the marginal density of the residual SD behaves as
#' `sigma^(rank - n)` near zero and does not integrate, and the sampler
#' drifts toward zero with ordinary-looking diagnostics. A constant outcome
#' and a least-squares fit that is exact to numerical precision (residual
#' sum of squares at most 1e-12 of the total) are refused; a saturated design
#' (`n <= rank`) has a proper posterior whose residual SD is not separated
#' from the coefficients, so it warns. A log-normal prior of the residual SD
#' has every negative moment, so the posterior stays proper; the prior alone
#' then sets the residual SD, which warns.
#'
#' Under `link = "log"` the question is asked on `log(y)`. A zero outcome is
#' fitted exactly in the limit of a fitted mean of zero, which the linear
#' predictor reaches at minus infinity: as `sigma` goes to zero it must fall
#' below `log(sigma)`. A Student t prior leaves that region a power of
#' `1 / |log(sigma)|`, too much to make `sigma^(rank - n)` integrable for
#' `n - rank` of 2 or more; at 1 the integral diverges for a power of at most
#' 1, as with a Cauchy prior. A normal prior leaves it less than any power of
#' `sigma`, and the posterior is proper through that prior alone. A negative
#' outcome is never fitted exactly. The mean of an aggregate row may go to
#' zero with the others, but not to infinity.
#'
#' With hierarchical intercepts the residual SD and the between-study SD can
#' vanish together. Integrating the study deviations leaves
#' `r^(p - n)` at distance `r` from the origin of the two SDs, `p` the rank
#' of the design with one intercept per treatment, against the area `r dr`:
#' it diverges when that design fits exactly and `n - p` is 2 or more.
#'
#' @param d The Stan data list, after centering.
#' @param link The resolved link, `"identity"` or `"log"`.
#' @param certify Whether to stop at any exact fit, however few the patients:
#'   passing then also shows that no larger set of patients is fitted exactly.
#' @return `TRUE` invisibly if the data were warned about.
#' @noRd
.check_normal_residual_variation <- function(d, link = "identity",
                                             certify = FALSE) {
  y <- as.vector(d$y_ipd)
  # Without patients there is no patient-level design to fit exactly.
  if (!length(y)) {
    if (certify) .stop_improper("No patients are left.")
    return(invisible(FALSE))
  }
  design <- .layout_design(d, d$X_ipd, d$X_int)
  X <- design$ipd
  zero <- logical(length(y))
  if (identical(link, "log")) {
    if (any(y < 0)) return(invisible(FALSE))
    zero <- y == 0
    y <- log(y[!zero])
  }
  n <- length(zero)
  fit <- .exact_fit(X[!zero, , drop = FALSE], y)
  if (certify && fit$exact) .stop_improper("The patients are fitted exactly.")
  prior_alone <- function(why) {
    warning(why, ", so nothing in the data keeps the residual SD away from ",
            "zero. The posterior is proper only through the priors, which ",
            "alone set the residual SD.", call. = FALSE)
    invisible(TRUE)
  }
  bounded <- .vanishes_at_zero(d$prior_sigma_dist)
  if (any(zero)) {
    if (!fit$exact) return(invisible(FALSE))
    falls <- function(map, agd = X[0L, , drop = FALSE]) {
      .falls_only_at(X[!zero, , drop = FALSE] %*% map,
                     X[zero, , drop = FALSE] %*% map, agd %*% map)
    }
    if (isFALSE(falls(diag(1, ncol(X))))) return(invisible(FALSE))
    # The patients beyond the rank, with one more for a log Student t prior,
    # whose density at zero is almost that of 1 / sigma.
    excess <- n - fit$rank +
      (as.vector(d$prior_sigma_dist) == .prior_dist_codes[["log_student_t"]])
    moves <- .heavy_tailed_moves(d)
    sets <- if (excess >= 2) list(seq_along(moves)) else .move_sets(moves, 1)
    improper <- function(...) {
      any(vapply(if (!bounded && n > fit$rank) sets, function(k) {
        move <- .joint_moves(moves[k], X[0L, , drop = FALSE])
        held <- qr(X[!zero, , drop = FALSE] %*% move$map)$rank
        (excess >= 2 || move$df + held <= 1) && isTRUE(falls(move$map, ...))
      }, logical(1)))
    }
    if (improper(matrix(design$int, ncol = ncol(X)))) {
      .stop_improper(
        "The IPD outcomes of zero are fitted exactly as their mean goes to ",
        "zero under the log link, and so are the others, and a prior of the ",
        "linear predictor has tails too heavy to prevent it, so the ",
        "posterior for the residual SD is improper. Use normal priors, or an ",
        "outcome with variation the covariates do not explain."
      )
    }
    if (improper()) {
      warning(warningCondition(paste0(
        "The IPD outcomes of zero are fitted exactly as their mean goes to ",
        "zero under the log link, and so are the others. Whether the ",
        "aggregate data prevent that is not established, so the posterior ",
        "may be improper. Use normal priors of the linear predictor."
      ), class = "mlumr_posterior_not_established"))
      return(invisible(TRUE))
    }
    return(prior_alone(paste0(
      "The IPD outcomes of zero are fitted exactly as their mean goes to ",
      "zero under the log link, and so are the others"
    )))
  }
  if (fit$exact && n > fit$rank) {
    constant <- all(y == y[1L])
    if (bounded) {
      return(prior_alone(paste("The IPD", if (constant) {
        "outcome is constant"
      } else {
        "covariates fit the outcome exactly"
      })))
    }
    if (constant) {
      .stop_improper(
        "The IPD outcome is constant, so the normal model has no residual ",
        "variation and the posterior for the residual SD is improper. The ",
        "outcome needs variation the covariates do not explain."
      )
    }
    .stop_improper(
      "The IPD covariates fit the outcome exactly, so the posterior for ",
      "the residual SD is improper. The outcome needs variation the ",
      "covariates do not explain."
    )
  }
  if (isTRUE(d$hierarchical == 1L)) {
    pooled <- .exact_fit(X %*% .pooled_columns(d), y)
    if (pooled$exact && n - pooled$rank >= .two_scale_excess(
      c(d$prior_sigma_dist, d$prior_het_dist),
      c(d$prior_sigma_df, d$prior_het_df)
    )) {
      why <- paste0("The treatments' mean intercepts and the covariates fit ",
                    "the IPD outcome exactly")
      if (bounded || .vanishes_at_zero(d$prior_het_dist)) {
        return(prior_alone(why))
      }
      .stop_improper(
        why, ", so the posterior is improper where the residual SD and the ",
        "between-study SD `tau` go to zero together. The outcome needs ",
        "variation that the treatments and the covariates do not explain."
      )
    }
  }
  if (n <= fit$rank) {
    warning("The IPD design has as many free columns as rows (", n, " rows, ",
            "rank ", fit$rank, "), so nothing in the data separates the ",
            "residual SD from the coefficients and its estimate follows the ",
            "priors.", call. = FALSE)
  }
  invisible(n <= fit$rank)
}


#' Fit ML-UMR Model
#'
#' Fit a Bayesian multilevel unanchored meta-regression model using individual
#' patient data (IPD) and aggregate data (AgD). Supports binary, continuous,
#' count, ordered categorical, and time-to-event outcomes.
#'
#' @param data An `mlumr_data` object with integration points (from
#'   [add_integration()]): one patient-level source with one treatment and
#'   one aggregate source with another, or, for the binomial, normal,
#'   poisson, negbinomial, survival and ordered families, data with more
#'   than two treatments or studies that hold aggregate data; the binomial,
#'   normal, poisson and negbinomial families also take such data without
#'   patient-level data (see "Several treatments or studies" and "Aggregate
#'   data alone" below).
#' @param model Model type: `"spfa"` (shared prognostic factor assumption) or
#'   `"relaxed"` (treatment-specific coefficients). Default `"spfa"` for
#'   two-treatment data; data with more than two treatments or studies have
#'   no default, so the slope rule is always stated.
#' @param link Link function. For binomial and ordered: `"logit"`
#'   (default), `"probit"`, or `"cloglog"`. For normal: `"identity"`
#'   (default) or `"log"`. For poisson, negbinomial and survival: `"log"`
#'   (default, only option). If `NULL`, uses the canonical default for the family. For binary data
#'   paired with count data (see "Binary and count data together" below):
#'   `NULL`, `"log"` (the link of the shared rate) or `"cloglog"` (the link
#'   of the binary side), which name the same model.
#' @param prior_intercept Prior for treatment intercepts (for data with more
#'   than two treatments or studies: every intercept, or under
#'   `intercepts = "hierarchical"` the mean intercept `mu_0` of the first
#'   treatment). Default from
#'   [default_prior_intercept()] (`prior_normal(0, 10)`), on the
#'   linear-predictor scale; for `family = "normal"` with the identity link,
#'   where the intercepts are in outcome units, `normal(0, 10 * sd(y))` with
#'   `sd(y)` the IPD outcome SD. For `family = "ordered"` with three or
#'   more categories, an intercept prior left at its default is replaced by
#'   the family's own, `normal(g((C - 1) / C), s)`: centered at the linear
#'   predictor at which the lowest of the `C` categories has probability
#'   `1 / C`, with `s` = 2.25 (logit), 1.15 (probit) or 1.25 (cloglog). Each
#'   `s` is solved for its link under one criterion, not rescaled from
#'   another: the widest scale at which, with the default gap prior, the
#'   prior probability that one category exceeds 0.99 at the centered
#'   profile of a typical study is at most 0.05 for every `C` from 3 to 10.
#'   Two categories have no gaps and keep the binary default, so the default
#'   jumps from `normal(0, 10)` at two categories to this prior at three. A
#'   prior given is used as given, even one equal to
#'   [default_prior_intercept()]. See [prior_normal()]. [prior_flat()] is
#'   accepted when the data show that the posterior is proper.
#' @param prior_beta Prior for regression coefficients. A single prior
#'   broadcast to all covariates, or a `list` of priors of length `n_cov`
#'   sharing one family (and, for Student-t, one df). An unnamed list is
#'   read in the order of the covariates. Names identify covariates: once
#'   any element is named, every covariate must be named exactly once, as
#'   in `list(age = prior_normal(0, 0.1), sex = prior_normal(0, 1))`, in
#'   any order. mlumr 0.2.2 read a named list by position; `unname()` keeps
#'   that reading. Default from
#'   [default_prior_beta()] (`prior_normal(0, 2.5)`, times `sd(y)` for
#'   `family = "normal"` with the identity link). The `autoscale` argument
#'   of the prior relates it to each covariate's empirical SD (and, for the
#'   normal identity link, to `sd(y)`): `autoscale = "scale"` rescales only
#'   the scale, keeping the mean per original covariate unit, and
#'   `autoscale = "standardized"` (or `TRUE`) rescales the mean and scale
#'   together, from a prior on the effect per covariate SD; see
#'   [prior_normal()]. For
#'   `model = "spfa"` this is the prior on the shared `beta`; for
#'   `model = "relaxed"` on `beta_index`, with `beta_comparator` taking
#'   `prior_beta_comparator`. For data with more than two treatments or
#'   studies it is the prior of the slopes of every slope group.
#'   [prior_flat()], for every covariate at once, is accepted when the
#'   patient-level data show that the posterior is proper; a two-treatment
#'   relaxed model then needs a proper `prior_beta_comparator`.
#' @param prior_beta_comparator Relaxed model only: prior for the
#'   comparator-arm coefficients `beta_comparator`, with the same
#'   specification rules as `prior_beta`, names included, and any supported
#'   family other than [prior_flat()]. `NULL`
#'   (the default) reuses `prior_beta`. `beta_comparator` is informed only by
#'   the aggregate likelihood, so a tighter prior here regularizes the
#'   index-population estimand; see [check_identification()] and
#'   [prior_sensitivity()]. Ignored for `model = "spfa"`. Refused for data
#'   with more than two treatments or studies, which have no comparator.
#' @param prior_sigma Prior for residual SD (normal family only). Default
#'   from [default_prior_sigma()], a half-normal (through the Stan
#'   `<lower=0>` constraint) with scale `2.5 * sd(y)`, the residual SD being
#'   in outcome units under either link. [prior_exponential()],
#'   [prior_lognormal()] and [prior_log_student_t()] are also supported for
#'   sigma.
#' @param distribution For `family = "survival"` only: the survival
#'   distribution. Proportional hazards: `"exponential"`, `"weibull"`
#'   (default), `"gompertz"` (positive shape, so an increasing hazard).
#'   Accelerated failure time: `"exponential-aft"`, `"weibull-aft"`,
#'   `"lognormal"`, `"loglogistic"`, `"gamma"`, `"gengamma"` (the positive
#'   Lawless `Q` subfamily). Flexible baseline hazard: `"mspline"` and
#'   `"pexp"` (piecewise exponential). `"gengamma"` is the least numerically
#'   robust option, so inspect its MCMC diagnostics. Must be `NULL` for other
#'   families.
#' @param prior_aux The prior of the family's auxiliary parameters, which
#'   differ by family. Each form is a half-normal, half Student t or half
#'   Cauchy prior (through the parameter's `<lower=0>` constraint),
#'   [prior_exponential()], [prior_lognormal()] or [prior_log_student_t()].
#'   * `family = "survival"`, parametric distributions: the shape or scale
#'     parameter(s). Default [default_prior_aux()]. The Gompertz shape has
#'     units of 1 / time, so set this explicitly for a Gompertz baseline and
#'     check it against the time unit.
#'   * `family = "negbinomial"`: the dispersion `1 / sqrt(phi)`, the
#'     standard deviation of the gamma multiplier on each patient's rate.
#'     Default [default_prior_dispersion()], a half-normal(0, 1). The
#'     Poisson model is the value 0, so the prior says how far from the
#'     Poisson the counts are expected to be.
#'   * `family = "ordered"`: the gaps between successive cut points of each
#'     set. `NULL` (the default) is the anchored conditional Dirichlet: at
#'     the linear predictor `g((C - 1) / C)` the categories above the first
#'     share their probability `(C - 1) / C` by a flat Dirichlet: every way
#'     to share it is equally likely. A prior given here is put on each gap
#'     independently instead.
#'   * Other families have no auxiliary parameter; a prior given warns and
#'     is ignored.
#' @param prior_aux2 For `distribution = "gengamma"` only: prior for the
#'   second auxiliary parameter. `NULL` (the default) reuses `prior_aux`.
#'   Supplying it for any other distribution warns and has no effect.
#' @param prior_smooth For `family = "survival"` flexible baselines
#'   (`"mspline"`/`"pexp"`): prior for the random-walk smoothing SD. Default
#'   [default_prior_smooth()].
#' @param n_knots For `family = "survival"` flexible baselines: number of
#'   internal spline knots (default 7). See [make_knots()].
#' @param knots Optional custom knots for a flexible survival baseline. With a
#'   shared baseline (`aux_by = "none"`), supply one [make_knots()] result. With
#'   study-specific baselines, supply `list(index = ..., comparator = ...)`,
#'   where each element has the same structure and coefficient count. For
#'   data with more than two treatments or studies, supply one such element
#'   per shape group, in a list named by the groups: the study labels under
#'   `aux_by = ".study"`, the treatment labels under `".trt"`.
#' @param aux_by For `family = "survival"`: how the baseline hazard is shared
#'   between arms, the unanchored analogue of `multinma::nma()`'s `aux_by`.
#'   `".study"` (the default, and what `NULL` means) gives each study its own
#'   baseline shape, with its own knots over its own observed support for a
#'   flexible baseline. `".trt"` gives each treatment its own shape, shared
#'   by its studies, with knots over their pooled times. `"none"` gives every
#'   arm one shared shape, a stronger assumption that buys precision; fit it
#'   as a sensitivity analysis when the Kaplan-Meier curves plainly share a
#'   shape. With two treatments each study contributes one arm, so `".trt"`
#'   builds the model of `".study"`, and in general a study-specific and a
#'   treatment-specific baseline shape cannot be told apart when every
#'   study has one treatment and every treatment one study. Each flexible
#'   baseline has spline coefficients of its own, which its own arms must
#'   determine: the fit warns when no arm of a baseline is at risk where one
#'   of its spline columns is positive (possible under `aux_regression`,
#'   whose knots are common to every baseline), or when its arms are observed
#'   over disjoint columns, since the priors then decide the baseline there.
#'   A stratified fit carries each arm's shape with its treatment when
#'   predictions are transported; where that is doubtful, prefer the RMST
#'   estimands and report both settings. With a
#'   shape per study or treatment the marginal hazard ratio varies with
#'   time and has no default time: [marginal_effects()] reports it only at
#'   the `at_time` given.
#' @param mspline_degree For `family = "survival"` flexible baselines: spline
#'   degree override (default derived from `distribution`: 3 for `"mspline"`,
#'   0 for `"pexp"`).
#' @param pred_times For `family = "survival"`: times at which survival,
#'   hazard and cumulative-hazard predictions are produced. If `NULL`, a grid
#'   up to the maximum observed time is used.
#' @param rmst_horizon For `family = "survival"`: the upper time limit for the
#'   restricted mean survival time. If `NULL`, the follow-up both studies
#'   observed: the smaller of the two studies' largest observed times,
#'   censored or not, for every `distribution` and `aux_by`, since the
#'   horizon is part of the estimand. For data with more than two
#'   treatments or studies, the smallest largest observed time over the
#'   study arms (each arm of a patient-level study and each reconstructed
#'   curve), the same for every `intercepts` and `aux_by`. All follow-up is
#'   still used
#'   for the fit. A horizon given past a study's follow-up warns and names
#'   the study, as the RMST then extrapolates its curve; with a shared
#'   baseline that study's tail is borrowed from the other through the
#'   baseline and the fitted relationship between them. With more than two
#'   treatments or studies the warning names each study arm the horizon
#'   passes and says whether its shape group has rows past the horizon (its
#'   curve is then read from a baseline other studies inform) or not (its
#'   baseline is extrapolated past the data, and for a flexible baseline
#'   past its knots). Refits such as
#'   [prior_sensitivity()] keep the horizon of the fit.
#' @param n_rmst_grid For `family = "survival"`: number of equally spaced nodes
#'   (default `100`) on `[0, rmst_horizon]` for the trapezoidal RMST integral.
#'   Increase for sharp early hazards or long horizons.
#' @param center `TRUE` (default), `FALSE`, or a numeric vector with one
#'   finite value per covariate. Centering subtracts one covariate profile
#'   from every patient and every integration point before fitting. The
#'   likelihood is unchanged and sampling is usually easier, but
#'   `prior_intercept` then applies to the intercepts at that profile, the
#'   reported intercepts (and the treatment differences of a relaxed model)
#'   are those at that profile, and the marginal estimands move with the
#'   profile only through the priors that are stated at it: that of the
#'   intercepts, `prior_trt` in a relaxed model, and that of the baseline
#'   shape under `aux_regression`. The profile is stored as
#'   `fit$stan_data$cov_center`.
#'
#'   With `TRUE` the profile is the pooled mean of the patients' covariates
#'   and the declared aggregate means, each side weighted by the population
#'   it represents: for the binomial family each patient counts once and each
#'   aggregate row by its sample size; for the normal family each patient
#'   once and each row by its `outcome_n` (a row without one, which is then a
#'   study population of its own, counts once); for the survival family each
#'   patient once and each aggregate arm by its reconstructed patients; for
#'   the poisson and negbinomial families each patient by its exposure and
#'   each aggregate row by its total exposure, so person-time on both sides
#'   and a center that does not depend on the unit of time. Binary and count
#'   data fitted together (see "Binary and count data together" below) are
#'   centered on person-time the same way: each binary patient by its
#'   follow-up time and each binary aggregate row by `n` times its follow-up
#'   time. That is planned person-time, the follow-up as scheduled, not the
#'   time at risk up to a first event, which binary data do not record.
#'   These weights set the center only; the population-standardized
#'   estimands keep their own weights, which for counts are the rows'
#'   patients or their exposures, as `rate_row_weights` of [set_agd()]
#'   declares.
#'
#'   A numeric vector is the profile itself. Unnamed, it is read in the order
#'   of the model's covariates; named, every covariate must be named exactly
#'   once and the values are matched by name. Refits replay it. Use it to fix
#'   the profile at which `prior_intercept` applies, for example to keep the
#'   same center across analyses. `FALSE` fits on the raw covariate scale
#'   (a profile of zeros). A fit whose centering rounds two integration
#'   points onto one is refused.
#' @param qr Logical (default `FALSE`). Apply a thin-QR reparameterization to
#'   the combined design matrix, which decorrelates its columns for HMC. The
#'   priors still apply to the original coefficients. Useful with many
#'   correlated or ill-scaled covariates.
#' @param optimization Which of mlumr's computational optimizations to apply:
#'   `"all"` (default), `"reuse"`, `"tieagg"` or `"none"`. They change how
#'   the log density is evaluated but not the model or its posterior. This is
#'   unrelated to Stan's optimizer ([rstan::optimizing()]); the model is always
#'   sampled. The optimizations currently affect `family = "survival"` only,
#'   and the argument is ignored for the other families.
#'
#'   * `"reuse"`: each comparator arm's linear predictor at the integration
#'     points is computed once per evaluation of the log density and reused
#'     for every pseudo-individual in the arm, instead of being recomputed for
#'     each of them.
#'   * `"tieagg"`: tied comparator pseudo-individuals are aggregated.
#'     Reconstructed pseudo-individuals with the same arm, status and times
#'     (event or censoring time, interval lower bound and delayed-entry time)
#'     have identical likelihood terms, so one row is kept for each such group
#'     and its term is multiplied by the number of pseudo-individuals it
#'     stands for. An evaluation of the log density costs less when the
#'     comparator data hold many ties, for example times recorded in whole
#'     days or months. Data without ties are sent unchanged. LOO, WAIC and DIC
#'     still use one term per pseudo-individual: [calculate_loo()],
#'     [calculate_waic()] and [calculate_dic()] expand the fitted rows. The
#'     `log_lik_agd` columns in the returned `draws` and `stanfit` hold one
#'     unweighted term per retained row, not per pseudo-individual, so pass
#'     the fit to those functions rather than these columns to [loo::loo()].
#'   * `"all"` applies both, and `"none"` neither.
#'
#'   The settings accumulate floating-point sums in different orders, so the
#'   log density and its gradient can differ in their last digits; under one
#'   seed the draws can therefore separate, often from the first saved draw,
#'   while agreeing in distribution. `"reuse"` is the computation of the 0.2.1
#'   default. `"all"` gives the same computation when the comparator data hold
#'   no ties, and so does `"tieagg"` for `"none"`. `"none"` repeats the order
#'   of computation of releases before 0.2.1, for benchmarking: exactly for
#'   the Weibull, exponential, Gompertz, log-normal, log-logistic and
#'   M-spline baselines away from overflowing cumulative hazards; 0.2.1 changed
#'   the gamma and generalized gamma computations to correct their gradients.
#'   To reproduce an earlier fit, the Stan version, compiler, seed,
#'   integration points and `rmst_horizon` must be those of that fit too.
#'
#'   `TRUE` and `FALSE` are accepted with the meaning they had in 0.2.1, where
#'   the argument was logical: `"reuse"` and `"none"`. See
#'   `vignette("survival-optimization", package = "mlumr")` for a simulation
#'   study of the computation time `"reuse"` saves.
#' @param intercepts For data with more than two treatments or studies: how
#'   the intercepts, the outcome at the covariate values 0 (or at the
#'   covariate center), are shared between studies. An arm is one treatment
#'   in one study; a study with several arms enters as separate single-arm
#'   evidence (see [combine_data()]).
#'
#'   * `"study"` (what `NULL` means): one intercept per study arm, which is
#'     one per study when every study has one arm, with no pooling. The
#'     paper's primary specification (Chandler and Ishak, Section 3.2 and
#'     Appendix B): baseline outcomes may differ between
#'     studies of a treatment, so a treatment comparison is a comparison of
#'     studies.
#'   * `"treatment"`: one intercept per treatment, shared by all of its
#'     studies. Complete pooling assumes no residual heterogeneity between
#'     studies of a treatment once the covariates are accounted for, a strong
#'     assumption that the paper finds plausible only when those studies are
#'     close replications.
#'   * `"hierarchical"`: one intercept per study arm, drawn around a mean for
#'     each treatment, `mu = mu_0 + d_trt + tau * z`, with `mu_0` the mean
#'     intercept of the first treatment, `d_trt` each other treatment's
#'     difference from it and `tau` the between-study SD, common to all
#'     treatments. The paper recommends it as a sensitivity analysis when
#'     there is enough replication: `tau` is estimated from the studies of
#'     each treatment, ideally three or four of them, and is otherwise
#'     informed mostly by `prior_het`. Refused when no treatment has two
#'     studies; warns once when some treatment has fewer than three.
#'
#'   For two-treatment data only `NULL` or `"treatment"` is accepted, which
#'   is the model those data have always been given.
#'
#'   For survival data the intercepts also carry the baseline shapes of
#'   `aux_by`: under `"treatment"`, `aux_by = ".study"` is refused when a
#'   treatment has more than one study, because its one intercept cannot
#'   have a shape per study; use `aux_by = ".trt"` or `"none"`.
#'
#'   How the studies are packaged decides which of the two applies. One
#'   patient-level source holding studies A1 and A2 of treatment A, with an
#'   aggregate source for B, is two-treatment data: A1 and A2 share A's
#'   intercept, and `mlumr()` says so in a message (unless `verbose =
#'   FALSE`). Supplied as two sources
#'   (`combine_data(ipd = list(a1, a2), agd = list(b))`), the same patients
#'   are data of the second shape and take one intercept per study arm under
#'   the default `"study"`. For study-specific intercepts, supply each study as
#'   its own source.
#' @param relax For `model = "relaxed"` on data with more than two treatments
#'   or studies: the covariates whose slopes differ between slope groups;
#'   the others are shared by every group. `NULL` relaxes all of them.
#' @param slope_class For `model = "relaxed"` on data with more than two
#'   treatments or studies: a named character vector giving each treatment
#'   label a class label; treatments of one class share their slopes. `NULL`
#'   gives every treatment its own.
#'
#'   With more than two treatments or studies, every slope the layout leaves
#'   free must be identified by the data. A slope group whose aggregate rows
#'   cannot separate its slopes from its intercepts stops the fit with an
#'   error that names the group, the covariate, the reason and the remedies:
#'   share the slopes (`model = "spfa"`), share them within classes
#'   (`slope_class`), relax fewer covariates (`relax`), pool the intercepts
#'   of a treatment, or add subgroup rows. The rows are judged as the
#'   likelihood sees them, so rows that integration merges (equal means of
#'   their integration points under the normal identity link, or exactly
#'   the same points under any other link) count once; the error then names
#'   those rows and adds more integration points to the remedies. The stop
#'   is for an alias the likelihood demonstrably has; a slope the row means
#'   do not separate but the rows may still inform (the variances of
#'   negative binomial or two-parameter binomial rows, or rows with equal
#'   declared means on different integration points under a nonlinear link)
#'   gives a warning instead. [check_identification()] with the same
#'   arguments reports this before fitting, with the studies that inform
#'   each slope and those that only borrow it.
#' @param prior_trt For `intercepts = "hierarchical"`: the prior of each
#'   treatment difference `d_trt` on the linear predictor scale, a normal,
#'   Student t or Cauchy prior. Default from [default_prior_trt()],
#'   `prior_normal(0, 10)`, times `sd(y)` for `family = "normal"` with the
#'   identity link. The default is the same for `family = "ordered"`: the
#'   treatment difference is the estimand, and a narrower default would
#'   shrink it toward zero, by 1 to 2 percent with 100 patients per
#'   treatment and no heterogeneity and by 10 percent or more when the
#'   between-study SD is large and a treatment has one study. To regularize
#'   it, give `prior_trt = prior_normal(0, s)` with the `s` of the ordered
#'   intercept prior.
#' @param prior_het For `intercepts = "hierarchical"`: the prior of the
#'   between-study SD `tau` on the linear predictor scale, a half-normal,
#'   half Student t or half Cauchy prior (through its `<lower=0>` constraint),
#'   [prior_exponential()], [prior_lognormal()] or [prior_log_student_t()].
#'   Required there, with no default: with each
#'   study on one treatment, what separates the treatment differences from
#'   the variation between studies is this prior, and the paper warns that
#'   inference can be highly sensitive to it. Refit with others to see how
#'   far the results move, as [prior_sensitivity()] does with
#'   `prior_het_scales`. `prior_trt` and `prior_het` warn and are ignored
#'   for other intercepts.
#' @param chains Number of MCMC chains (default 4)
#' @param iter Total iterations per chain (default 2000)
#' @param warmup Number of warmup iterations (default 1000)
#' @param seed Random seed for reproducibility. If `NULL` (default), the fixed
#'   seed 2026 is used and a warning says so. The seed used is reported in the
#'   fitting messages.
#' @param adapt_delta Target acceptance rate (default 0.95)
#' @param max_treedepth Maximum tree depth for NUTS (default 15)
#' @param refresh How often to print progress (0 = silent, default 200)
#' @param engine Stan backend: `"rstan"` (default) or `"cmdstanr"`. If `NULL`,
#'   uses the engine set by [mlumr_engine()]. See [mlumr_engine()] for setup.
#' @param verbose Logical; if `FALSE`, suppresses mlumr progress messages
#'   and notes, among them the line saying whether the resolution of the
#'   integration points has been checked (see the status line in
#'   [check_resolution()]).
#'   Stan sampler progress is still controlled by `refresh`.
#' @param agd_likelihood The likelihood of binary aggregate rows. `NULL`
#'   (the default) is the binomial at the event probability averaged over
#'   the row's covariate distribution. `"binomial2"` is the two-parameter
#'   binomial of `multinma` (Phillippo et al., 2020): the binomial whose mean
#'   and variance are those of the row's events when the patients' event
#'   probabilities `p` differ with their covariates, of real size
#'   `n* = n * mean(p)^2 / mean(p^2)` and probability
#'   `q = mean(p^2) / mean(p)`, the averages taken over the row's integration
#'   points. With no spread in `p` it is the plain binomial.
#'
#'   It reproduces the published approximation and is not a normalized
#'   distribution. Its count probabilities can sum to less than one, by an
#'   amount that moves with the fitted risks and is negligible when the
#'   matched binomial has more than a handful of effective non-events; a
#'   count above `n*` gets zero weight, except within the rounding allowance
#'   of `n*`, where the row is read at `n* = r`. The missing probability is at most `q^(k + 1)`, where `k` is the
#'   whole part of `n*`, and so at most `exp(-n* * (1 - q))`: below 1% once
#'   the effective non-events `n* * (1 - q)` reach 4.61. These are not the
#'   patients' expected non-events: with `n = 101` and risks .001 and .999
#'   the patients expect 50.5 non-events, the matched binomial 0.101, and 73%
#'   of the probability is missing. `mlumr()` warns before sampling for each
#'   row with fewer than 5 observed non-events whose event probabilities can
#'   differ; a strong spread of the risks within a row reduces the effective
#'   non-events, so that warning, which sees only the counts, is a screen
#'   and cannot see such a row. The size can also fall below the number of
#'   events, where the matched binomial gives the observed count zero
#'   probability; such a draw, short of it by more than the rounding of the
#'   computed `n*`, has log density minus infinity and the sampler rejects
#'   it. A row whose every patient had the
#'   event is refused when its event probabilities can differ, since its
#'   size is then below `n`; fit those data with the plain binomial.
#'
#'   `"binomial_moments"` is the two-moment count model: the law of the
#'   row's count with the mean and the variance of the events of its
#'   patients, whose risks are those of the row's points (under the strata's
#'   counts when the row has strata), read as a sum of two binomials and one
#'   Bernoulli trial. It is a normalized distribution and an approximation
#'   of the count of a fixed case mix. Where the variance falls at or below
#'   the least an integer count of that mean can have, the row is read as
#'   that least-variance law.
#'
#'   `"binomial_exact"` is the exact Poisson binomial of a row given as
#'   strata ([set_strata()]): the count of the row's patients, each with the
#'   risk of their stratum. A row without strata is accepted only when its
#'   declared covariates cannot vary within it and its integration points
#'   are equal; strata set after [add_integration()] must be integrated
#'   again before they are read. Its cost grows with the
#'   patients and the events of the row: counting the terms per evaluation
#'   of the log density and the values stored for the row (a table of
#'   `c + 1` coefficients per point and the work vectors), `mlumr()` warns
#'   above 200,000 and stops above 5,000,000
#'   (`options(mlumr.exact_max_terms = ...)` sets that limit); a table
#'   longer than the integer range is refused.
#'
#'   Only for aggregate data of `family = "binomial"`. [print()] and
#'   [prior_summary()] say which likelihood the fit used. The pointwise log
#'   likelihoods of [calculate_waic()] and [calculate_dic()] score the
#'   approximation for `"binomial2"` rows, so do not compare them with those
#'   of a fit whose rows are read by another likelihood; [compare_models()]
#'   refuses that comparison. The likelihood of `"binomial2"` and
#'   `"binomial_moments"` rows is zero for some parameter values, so
#'   [calculate_loo()] refuses such a fit on every unit and
#'   [calculate_waic()] warns that it is then not a leave-one-out estimate
#'   for those rows.
#' @param aux_regression For `family = "survival"`: a one-sided formula of
#'   covariates of the model on which the baseline shape depends, such as
#'   `~ age`, multinma's `aux_regression` on mlumr's own shapes. `NULL` (the
#'   default) gives none. For a parametric distribution each positive shape
#'   is multiplied by `exp(z' beta_aux)`, `z` the covariates centered as the
#'   linear predictor's are, so the shape of each group of `aux_by` is the
#'   shape at the covariate center: the Weibull, Gompertz, log-logistic and
#'   gamma shape, the lognormal `sdlog`, and both the `sigma` and the `k` of
#'   the generalized gamma (`Q = 1 / sqrt(k)`), with coefficients of their
#'   own (`beta_aux2` for `k`). For `"mspline"` and `"pexp"`, `z' beta_aux`
#'   is added to the log-ratio spline coefficients, each covariate's row of
#'   `beta_aux` a random walk over the basis index, so a covariate changes
#'   the shape of the hazard smoothly in time; every arm then shares one set
#'   of knots over all the times, whatever `aux_by` is, and a message says
#'   so. One set of coefficients serves every intercept. A patient's shape is
#'   read from the patient's covariates, and an aggregate arm's
#'   pseudo-individual averages its likelihood over the arm's integration
#'   points, each with its own shape. A coefficient is identified only when
#'   its covariate varies within a shape group of `aux_by` over the patients or
#'   the means of the reconstructed arms: within an arm of patients, or
#'   between the arms of the group. The rows that hold its values must also
#'   report enough distinct times: patients all censored at one time tell
#'   their location but not their shape, and the coefficient of a parametric
#'   shape is then not established, with a warning. Varying only over the
#'   points of reconstructed arms, it is not established, since at zero coefficients
#'   an arm's shape moves only with its mean, and the fit warns; varying
#'   nowhere, or collinear with the other covariates within the groups,
#'   exactly on the stored values, it is refused. A design only close to
#'   such an alias is not established, and the fit warns. On a flexible
#'   baseline a coefficient of a basis function is identified by rows at
#'   risk, from entry to exit, over both its support and the reference
#'   function's; other rows inform it only through the normalization of the
#'   spline coefficients, which leaves it not established.
#'   [check_identification()] of the fit reports each verdict. Refused also:
#'   the exponential distributions, which have
#'   no shape; `.trt` and `.study`, which `aux_by` sets; interactions; names
#'   that are not covariates of the model; `knots` given by study or group.
#'   Under proportional hazards the marginal hazards of two arms are then
#'   not proportional in any population whose covariates vary, so the
#'   marginal hazard ratio has no
#'   default time: [marginal_effects()] reads it at a positive `at_time`, or
#'   `effect = "chr"` gives the cumulative hazard ratio at the RMST horizon;
#'   for an accelerated failure time distribution the scalar effect is the
#'   exponentiated location contrast. Generalized gamma gradients are
#'   verified up to a shape `k` of 1e5 and down to 1e-3 at the shapes the
#'   regression reaches.
#' @param prior_aux_reg For a parametric `aux_regression`: the prior of each
#'   coefficient of the log shape for one IPD SD of its covariate, a normal,
#'   Student t or Cauchy prior; the coefficient per covariate unit takes it
#'   divided by that SD. Default [default_prior_aux_reg()], normal(0, 1). The
#'   generalized gamma's `k` coefficients take the same prior.
#' @param prior_aux_reg_smooth For an `aux_regression` of `"mspline"` or
#'   `"pexp"`: the prior of each covariate's random-walk SD, for one IPD SD of
#'   the covariate, half-normal, half-t or exponential through the
#'   `<lower=0>` constraint. Default [default_prior_aux_reg_smooth()],
#'   half-normal(0, 1).
#' @param cutpoints For `family = "ordered"` only: `"shared"` (the default),
#'   one set of cut points for every intercept, so that the treatments
#'   differ by a shift of the linear predictor; or `"treatment"`, one set per
#'   treatment, each intercept taking its treatment's set. Every intercept
#'   and every cut point must be tied by reported boundaries to the boundary
#'   between the first two categories, whose cut point is 0; data that leave
#'   one free are refused before sampling.
#' @param allow_unidentified For data with more than two treatments or
#'   studies: the findings of [check_identification()] a fit may proceed
#'   with, as a sensitivity analysis. `"set"`: slopes not identified as a set
#'   (the aggregate rows of a slope group without patients report fewer
#'   numbers than the unknowns they must determine); `"mirror"`: slopes with an
#'   exact mirror image that can transport differently. Both may be given.
#'   By default (`character()`)
#'   such layouts are refused. With one of them the fit proceeds with a
#'   warning naming the finding, and the finding stays on the fit
#'   (`fit$layout`) and in `summary()`. A slope the data alias exactly is
#'   refused whatever this argument says.
#' @param ... Additional arguments passed to the Stan sampling function
#'   ([rstan::sampling()] or cmdstanr's `$sample()` method). With cmdstanr,
#'   `sig_figs` defaults to 18, so the draws keep the precision rstan gives
#'   them; pass `sig_figs` to write fewer digits. Stan starts every parameter
#'   at random between -2 and 2 on its unconstrained scale. A slope is per unit
#'   of its covariate, so with a covariate of wide range, such as age in years,
#'   and a log link a chain can start where the hazard or rate is
#'   astronomically large and spend most of its warmup on the way back.
#'   `init = 0.1` with cmdstanr, or `init_r = 0.1` with rstan, starts every
#'   parameter between -0.1 and 0.1; `qr = TRUE` also helps.
#'
#' @details
#' For two-treatment data, the model assumes that all AgD rows come from the
#' same comparator treatment and that, conditional on covariates, there is no
#' between-study heterogeneity. No random effects for study-level
#' heterogeneity are included.
#'
#' **Several treatments or studies.** Data with more than two treatments or
#' studies (built by [combine_data()] from several sources) are fitted for
#' the binomial, normal, poisson, negbinomial, survival and ordered
#' families; data with one treatment, patient-level data with no aggregate
#' data, and ordered data with covariates and no patient-level data are
#' refused (see "Aggregate data alone" below). `intercepts` sets how the
#' intercepts are shared between studies, and `model`, `relax` and
#' `slope_class` how the slopes are shared between treatments. The fit keeps
#' the Stan program's names: `mu[a]` is intercept `a`, `beta[s,c]` the slope
#' of covariate `c` in slope group `s`, with `mu_0`, `d_trt` and `tau` under
#' hierarchical intercepts, and `p_pop[a,p]` (and the other estimands of the
#' family) the mean outcome of intercept `a` standardized to study
#' population `p`. `fit$layout` maps them to arms, studies, treatments,
#' slope groups and populations, and holds the identification table. Every
#' function that
#' reads a fit takes such a fit, among them `print()`, `summary()`,
#' [prior_summary()], [check_diagnostics()], [check_identification()],
#' [predict()] (each arm's, or each treatment's, standardized mean in a named
#' target population), [marginal_effects()] (each pair of arms, or pooled
#' over the studies of each treatment with stated weights, as the paper
#' defines them), [conditional_effects()] and [conditional_predict()] (the
#' means and contrasts at given covariate profiles), [posterior_ranks()],
#' [posterior_rank_probs()], the model criteria [calculate_dic()],
#' [calculate_loo()], [calculate_waic()] and [compare_models()], [bayes_R2()],
#' [loo_R2()], [prior_sensitivity()], [integration_sensitivity()] and
#' [plot_prior_posterior()].
#'
#' **Aggregate data alone.** Data of the second shape that hold aggregate
#' sources only are fitted for the binomial, normal, poisson, negbinomial and
#' survival families, under the same identification table as data with
#' patients: a slope the rows identify fits, one they do not identify is
#' refused, and one they do not establish fits with a warning ([check_identification()]
#' reports the table before fitting). Ordered data with covariates and no
#' patient-level data are refused. A study of one row is absorbed by its
#' intercept under `intercepts = "study"` and `"hierarchical"`, so the
#' slopes are identified by rows within a study (strata or subgroup rows)
#' or, under `intercepts = "treatment"`, by the differences between the
#' studies of a treatment. A slope informed between studies only is the
#' association between the studies' outcomes and their covariate
#' distributions: it is the patient-level effect of the covariate only under
#' the model's assumption that the patient-level model holds in every
#' study, and differences between the studies that the covariates do not
#' capture enter it. The fit says so in a message naming those slopes. A few
#' rows can often be explained by slopes of either sign when the prior allows
#' large ones. The posterior then has several modes and the chains disagree
#' (a high Rhat). More iterations do not settle which mode is right; a
#' tighter `prior_beta`, where it can be justified, does.
#' `vignette("choosing-a-method")` has an example.
#'
#' What patients set otherwise, the rows set here. The automatic covariate
#' center is the mean of the rows' declared means weighted by their patients
#' (person-time for count fits), `sum_k w_k m_k / sum_k w_k`, the center with
#' patients less the patients' terms. The covariate SDs that `autoscale`
#' divides by are those of the population the rows describe together, the
#' mixture of their declared laws with the same weights,
#' `sqrt(sum_k w_k (s_k^2 + (m_k - xbar)^2) / sum_k w_k)` with `m_k` and
#' `s_k^2` the mean and variance of row `k`'s law, taken at the midpoints of
#' 4096 equal-probability bins of its quantile function (its strata, for a
#' row given as strata; the declared level mass, exactly, for an indicator
#' of a group declared with [categorical()]). They do not depend on the
#' integration points, so every refit at other points has the same priors.
#' The outcome SD that the normal family's default priors are multiples of is
#' the SD of the rows' patients stacked, computed from their summaries: with `s_k = se_k sqrt(n_k)`,
#' `sqrt((sum (n_k - 1) s_k^2 + sum n_k (y_k - ybar)^2) / (N - 1))`; a prior
#' that needs it is refused when a row has no `outcome_n`. A normal fit
#' without patients does not estimate the residual SD `sigma`, since the
#' rows' likelihood reads their means and standard errors only: `sigma`
#' follows its prior, the fit says so, and `effect = "smd"` is refused.
#' [bayes_R2()] and [loo_R2()], defined on patients' outcomes, are refused;
#' [calculate_loo()] and [calculate_waic()] take every unit but
#' `"aggregate"`, which would hold all the data; [naive()] compares the arms
#' unadjusted and [stc()] gives the contrasts observed within a study and
#' the crude ones, having no arm to model. With survival data every arm is a
#' reconstructed curve, which counts as one row for the slopes: under study
#' or hierarchical intercepts nothing but the shape of the curves informs a
#' slope, and the fit warns. If the covariate distribution of every curve is
#' also symmetric, as a normal one is, a slope and its negative fit the curves
#' equally well, and the fit is refused unless `allow_unidentified` names
#' `"mirror"`. The SDs of `prior_aux_reg` and
#' `prior_aux_reg_smooth` are then the covariate SDs above, and
#' `aux_regression` is judged on the arms' means and points.
#'
#' **No covariates.** Data set up without covariates (`covariates` of
#' [set_ipd()] and `cov_means` of [set_agd()] or [set_agd_surv()] left
#' `NULL`) are fitted in every family, with or without patients, as an
#' unadjusted comparison: the linear predictor is the row's intercept, with
#' the priors, the baseline shapes, the `intercepts` and the readers of the
#' other fits. It is the Bayesian analogue of [naive()], with the same
#' limits: differences between the studies' populations are not adjusted
#' for, so every population has the same predictions from an intercept, and
#' the marginal and the conditional effect are one. No integration points
#' are needed ([add_integration()] returns the data as they are). There are
#' no slopes, so `model` is `"spfa"`, a `prior_beta` is ignored with a
#' warning, and `aux_regression` is refused. The functions that read
#' covariates refuse such data or fits by name: [check_identification()],
#' [check_integration()], [check_resolution()], [integration_sensitivity()],
#' [compare_populations()], [conditional_effects()], [conditional_predict()],
#' [set_strata()] and [stc()].
#'
#' **Survival data of several treatments or studies.** Each reconstructed
#' curve is one arm, weighted in its study population by its
#' pseudo-individuals. Each intercept takes the baseline shape of its group
#' under `aux_by`: its study's, its treatment's, or the one shared shape. A
#' flexible baseline has knots per group with one coefficient count, and
#' each row's spline basis is evaluated on its group's knots. Under
#' `intercepts = "treatment"`, `aux_by = ".study"` is refused when a
#' treatment has studies of its own, since one intercept cannot carry a
#' shape per study. With one study per treatment and one treatment per study
#' a study's shape and its treatment's are one parameter, so `".trt"` and
#' `".study"` give the same fit, and predicting a treatment in another
#' population carries its shape
#' with it; a note says so once per session. The fit keeps
#' `surv_pop[a,p,r]`, `haz_pop[a,p,r]` and `cumhaz_pop[a,p,r]`, the
#' standardized survival, hazard and cumulative hazard of intercept `a` in
#' study population `p` at prediction time `r`, and `rmst_pop[a,p]`, its
#' RMST to the horizon; [predict()] and [marginal_effects()] read these,
#' and form the same quantities in a `newdata` target or for a typical or
#' new study of hierarchical intercepts from the posterior draws. A typical
#' study has a shape only when the studies of its treatment share one, so
#' under hierarchical intercepts with `aux_by = ".study"` the readers use
#' the studies as fitted (`study_effect = "observed"`) when `study_effect`
#' is not given, and say so; `aux_by = ".trt"` or `"none"` gives typical
#' and new studies. As for the other families the fit builds the
#' identification table of [check_identification()] and stores it: a slope
#' the arms' locations leave aliased stops the fit, and one they leave free
#' is not established (a reconstructed curve informs it beyond its
#' location, model-dependently), and the fit warns about it. These
#' fits store the curves of every
#' intercept in every population at every prediction time, and a message
#' gives their size before sampling when it passes 500 MB; fewer
#' `pred_times` make them smaller.
#'
#' **AgD scale (family = `"normal"`).** The AgD likelihood is
#' `y_agd ~ normal(E[exp(eta)], se_agd)` under `link = "log"` and
#' `y_agd ~ normal(E[eta], se_agd)` under `link = "identity"`; in both cases
#' [set_agd()] expects `outcome_mean` and `outcome_se` on the arithmetic
#' scale. `E` is the mean over the row's integration points, equally
#' weighted, or on a row given as strata ([set_strata()]) the mean over its
#' strata weighted by their counts, `sum_j (c_j / n) g^-1(eta(x_j))`.
#' `se_agd` is the reported standard error with or without strata.
#'
#' **Which aggregate rows read strata.** Binary rows under every
#' `agd_likelihood`, Poisson and negative binomial count rows, and normal
#' rows read the counts of a row given as strata, in the likelihood, the
#' pointwise log likelihood and the population estimands; survival
#' aggregate data cannot be given as strata.
#'
#' **The comparator population is the size-weighted mixture of its aggregate
#' rows.** Comparator-population predictions weight each row by the
#' population it represents: `n_agd` for binomial, `outcome_n` for normal
#' (required for a population of more than one row) and, for poisson and
#' negbinomial, the rows' patients or their exposures, as `rate_row_weights`
#' of [set_agd()] declares; a reconstructed survival arm is weighted by its
#' pseudo-individuals, the rows of its pseudo-IPD (counted before tied rows
#' are aggregated). These are
#' mixing weights, separate from the likelihood's precision weights:
#' splitting a comparator population into subgroup rows leaves the estimand
#' unchanged only when the rows' weights match the shares of the population
#' that the subgroups hold.
#'
#' **Two tables of one cohort.** An arm declared with
#' `subgroup_method = "joint"` in [set_agd()] is fitted through the joint
#' law of its event margins given its patient margins, one term
#' per cohort (`log_lik_joint`; one unit of [calculate_loo()] under every
#' `unit`), its cells' risks the mean of the inverse link over each
#' cell's points. Its cohort is not an aggregate row: its population is
#' weighted by its patients and reads its reported cohort, the cells at the
#' cohort's shares given its patient margins. When the latent correlation of
#' its two table covariates was estimated from patient-level data, the fit
#' is three fits at the nodes `z_hat` and `z_hat -/+ sqrt(3) se_z` of the
#' estimate's Fisher z, pooled 1 : 4 : 1 (the middle node's first `4 m`
#' draws and every fourth draw of each outer node, `m` a quarter of the
#' draws of a node), so that its sampling error is in the posterior; the
#' node fits are kept in `fit$joint_pool`, [check_diagnostics()] reports
#' the worst of them, [calculate_loo()] mixes their leave-one-out densities
#' (`log(sum_k w_k exp(elpd_k))`) and [calculate_waic()] and
#' [calculate_dic()] refuse the pooled fit. Joint arms whose estimated
#' correlations differ are refused. A supplied correlation gives one fit,
#' and print() and summary() say that its uncertainty is not in the
#' posterior; so does an arm with a table on a nominal group, whose cells
#' are products of the two tables' margins. The sum of a table of more than
#' two rows takes time that grows with the square of the cohort's size, and
#' `mlumr()` warns when it is large, from about 10,000 patients; the number of
#' cross tables summed over grows much faster, as a power of the size, but they
#' are never listed. Only the default `agd_likelihood` reads a joint arm.
#'
#' **Identifying the relaxed model.** `beta_comparator` is informed only by
#' the aggregate likelihood. Jointly defined subgroup rows, one [set_agd()]
#' row per stratum, are what can separate it from the comparator intercept;
#' a single aggregate summary constrains one combination of them through
#' its mean, and the size of a negative binomial or two-parameter binomial
#' row can constrain another. Use [check_identification()] before fitting
#' and [prior_sensitivity()] after;
#' the subgroup-identification vignette works through the geometry.
#'
#' **Negative binomial counts.** `family = "negbinomial"` fits the count
#' model of `family = "poisson"` with one more parameter, `inv_sqrt_phi`: a
#' patient's count has variance `mean + mean^2 / phi` (NB2) and
#' `inv_sqrt_phi = 1 / sqrt(phi)` is the standard deviation of the gamma
#' multiplier on the patient's rate. Its prior is `prior_aux`; the Poisson
#' model is `inv_sqrt_phi = 0`. `phi` is stored next to it; read it by its
#' quantiles, because under the default prior its posterior has no mean while
#' the Poisson model is not ruled out. An aggregate row's total count is given
#' the negative
#' binomial distribution with the mean and the variance that the sum over
#' its `outcome_n` patients has given their covariates, with the row's
#' exposure divided equally among them and with the `phi` of the individual
#' patient data; see the details of [set_agd()] for what those choices
#' assume. Fit both families and compare them with [calculate_loo()] to see
#' whether the extra parameter is needed.
#'
#' **Ordered categorical outcomes.** `family = "ordered"` (see [set_ipd()]
#' and [set_agd()]) fits the cumulative link model
#' `P(Y > k) = F(eta - c_k)`, with `F` the inverse link, `c_1 = 0` and
#' positive gaps between successive cut points, on data of several
#' treatments or studies. A patient contributes the probability of the
#' patient's category; an aggregate row the multinomial probability of its
#' reported groups, averaged over its integration points. The draws hold
#' the cut points `cut[t,k]` of each set `t`, and `log_mass_pop[a,p,j]`,
#' the log probability of category `j` under intercept `a` standardized to
#' study population `p`, with its tails `log_exceed_pop` (`log P(Y > k)`)
#' and `log_below_pop` (`log P(Y <= k)`). [calculate_loo()] and
#' [calculate_waic()] score a patient and an aggregate row by their own log
#' likelihood, on the observation, arm and aggregate units. [predict()],
#' [marginal_effects()], [conditional_effects()], [conditional_predict()],
#' [posterior_ranks()] and [posterior_rank_probs()] read the estimands at
#' each cut and category (see "Ordered categorical outcomes" in
#' [predict.mlumr_fit()]). [check_row_fit()] compares the counts of each
#' aggregate row with the fit's, and [prior_sensitivity()] sweeps the prior
#' of the gaps. [bayes_R2()], [loo_R2()] and [fitted_rate()] have no meaning
#' for categories without numeric values and refuse ordered fits. Before
#' sampling, the identification table reads each aggregate row as one mean
#' when it judges the slopes.
#'
#' **Binary and count data together.** Patient-level and aggregate data of
#' different families are fitted on the scale they share: binomial with
#' poisson in either direction, and negbinomial with poisson in either
#' direction (see [combine_data()]). A binary outcome by a follow-up time `t`
#' (`follow_up` in [set_ipd()] and [set_agd()]) takes the complementary
#' log-log link with the offset `log(t)`, which under a constant hazard makes
#' its linear predictor the log hazard, the log rate of the counts:
#' `cloglog(P(event by t)) = log(t) + log(hazard)`. When the hazard is not
#' constant over the follow-up, the two kinds of data describe different
#' quantities; fit the outcome as time to event instead (`family =
#' "survival"`). The fit is then a count fit: `fit$family` is `"poisson"`
#' for a binary and count pair and `"negbinomial"` for a negative binomial
#' and Poisson pair, `fit$link` is `"log"`, and the predictions and
#' contrasts of [predict()] and [marginal_effects()] are rates per unit time
#' and rate ratios, whichever side is binary. Under constant hazards a rate
#' ratio at given covariates is the conditional hazard ratio. A ratio of
#' standardized rates equals the marginal hazard ratio under the same
#' weights at time zero; later the populations at risk change as patients
#' with higher hazards have their events, so the marginal hazard ratio moves
#' away from it (hazards 2 and 4 against 1 and 2, equally weighted, give 2
#' at time zero and 1.764 at time 1), except in special cases such as no
#' covariate effect. A binary aggregate row
#' weighs in its population by its patients `n` under `rate_row_weights =
#' "patients"`, the default of [set_agd()], and by `n * t`, its person-time
#' under the follow-up, under `"exposure"`. `fit$likelihood` records the likelihood of each side, and the
#' pointwise log likelihoods of [calculate_loo()] and the fitted means of
#' [bayes_R2()] use each row's own. The program is the one of the
#' patient-level family. With Poisson patient-level data and negative
#' binomial aggregate rows, the dispersion `phi` is informed only by the
#' aggregate rows, through how far their totals fall from the fitted means,
#' and by `prior_aux`; the fit says how many rows inform it.
#'
#' **Normal outcomes.** A normal fit whose IPD covariates reproduce the
#' outcome exactly has an improper posterior for the residual SD, so
#' `mlumr()` refuses a constant outcome and a least-squares fit that is exact
#' to numerical precision (residual sum of squares at most 1e-12 of the
#' total) before sampling, and warns when the design is saturated. Under
#' hierarchical intercepts the same holds for a fit with one intercept per
#' treatment, where the residual and between-study SDs can vanish together,
#' and under the log link for outcomes of zero, which a fitted mean near zero
#' reproduces. With a log-normal `prior_sigma`, which has no mass near zero,
#' the posterior is proper and `mlumr()` warns that this prior alone sets the
#' residual SD. Everything else is left to the sampler and its diagnostics.
#'
#' **Few or tied event times.** The same happens to the scale of a
#' log-normal or generalized gamma survival model when its locations fit
#' every exact event time that shares the scale, as with two tied events and
#' no others in an arm: `mlumr()` refuses the fit unless a censored patient
#' contradicts it or `prior_aux` is log-normal. A Student t `prior_aux` with
#' few degrees of freedom is refused in the same case for the shape of an
#' accelerated Weibull or log-logistic model, which then grows without bound.
#'
#' @seealso [prior_sensitivity()], [check_identification()], [set_agd()],
#'   [prior_summary()].
#'
#' @references
#' Chandler, C. and Ishak, K. J. (2026). Anchors Away: Navigating Single-Arm
#' Indirect Comparisons with Multilevel Unanchored Meta-Regression
#' (ML-UMR-SA). arXiv:2606.20341.
#'
#' @return An object of class `mlumr_fit`
#' @export
#'
#' @examples
#' \dontrun{
#' # Binary SPFA model
#' fit_spfa <- mlumr(dat, model = "spfa")
#'
#' # Relaxed SPFA (allows effect modification)
#' fit_relaxed <- mlumr(dat, model = "relaxed")
#'
#' # Three treatments in several studies: one intercept per study arm, then
#' # hierarchical intercepts as a sensitivity analysis
#' fit_study <- mlumr(network_dat, model = "spfa")
#' fit_hier <- mlumr(network_dat, model = "spfa", intercepts = "hierarchical",
#'                   prior_het = prior_normal(0, 0.5))
#'
#' # Three treatments with survival outcomes: patients on A in study S1, and
#' # reconstructed curves of B in S2 and of C in S3, a baseline shape per
#' # treatment.
#' set.seed(2026)
#' arm <- function(n, trt, study, mu, shift) {
#'   age <- rnorm(n, 60 + shift, 8)
#'   eta <- mu + 0.02 * (age - 60)
#'   event <- rweibull(n, shape = 1.2, scale = exp(-eta / 1.2))
#'   censor <- rexp(n, 0.05)
#'   data.frame(trt = trt, study = study, time = pmin(event, censor),
#'              status = as.integer(event <= censor), age = age)
#' }
#' ipd <- set_ipd(arm(150, "A", "S1", -2.5, 0), "trt", covariates = "age",
#'                family = "survival", time = "time", status = "status",
#'                study = "study")
#' agd <- lapply(list(arm(120, "B", "S2", -2.8, 3),
#'                    arm(100, "C", "S3", -2.2, -3)), function(d) {
#'   d$age_mean <- mean(d$age)
#'   d$age_sd <- sd(d$age)
#'   set_agd_surv(d, "trt", time = "time", status = "status",
#'                cov_means = "age_mean", cov_sds = "age_sd", study = "study")
#' })
#' surv_net <- add_integration(combine_data(ipd, agd), n_int = 64,
#'                             age = distr(qnorm, mean = age_mean, sd = age_sd))
#' fit_surv <- mlumr(surv_net, model = "spfa", distribution = "weibull",
#'                   aux_by = ".trt", seed = 2026)
#' predict(fit_surv, population = "S2", type = "rmst")
#' marginal_effects(fit_surv, population = "S2", effect = "rmstd")
#' }
mlumr <- function(data,
                  model = c("spfa", "relaxed"),
                  link = NULL,
                  prior_intercept = default_prior_intercept(),
                  prior_beta = default_prior_beta(),
                  prior_sigma = default_prior_sigma(),
                  distribution = NULL,
                  prior_aux = NULL,
                  prior_smooth = NULL,
                  n_knots = 7L,
                  knots = NULL,
                  mspline_degree = NULL,
                  aux_by = ".study",
                  pred_times = NULL,
                  rmst_horizon = NULL,
                  n_rmst_grid = 100L,
                  center = TRUE,
                  qr = FALSE,
                  chains = 4,
                  iter = 2000,
                  warmup = 1000,
                  seed = NULL,
                  adapt_delta = 0.95,
                  max_treedepth = 15,
                  refresh = 200,
                  engine = NULL,
                  verbose = TRUE,
                  prior_beta_comparator = NULL,
                  prior_aux2 = NULL,
                  optimization = "all",
                  intercepts = NULL,
                  relax = NULL,
                  slope_class = NULL,
                  prior_trt = NULL,
                  prior_het = NULL,
                  agd_likelihood = NULL,
                  aux_regression = NULL,
                  prior_aux_reg = NULL,
                  prior_aux_reg_smooth = NULL,
                  cutpoints = c("shared", "treatment"),
                  allow_unidentified = character(),
                  ...) {
  # Asked before any argument is changed: an ordered fit replaces an
  # intercept prior left at its default by the family's own.
  intercept_default <- missing(prior_intercept)
  cutpoints_given <- !missing(cutpoints)
  # Before the imputations are read, so that a joint arm under another
  # likelihood is refused first.
  .refuse_joint_likelihood(data, agd_likelihood)
  if (inherits(data, "mlumr_mi_data")) {
    return(.mlumr_imputations(match.call(), environment()))
  }
  .require_classic_shape(data, "mlumr")
  # Data of the second shape have no default model: the slope rule is stated.
  network <- inherits(data, "mlumr_data") && .is_network_data(data)
  model <- if (network && missing(model)) NULL else match.arg(model)

  .validate_flag(verbose, "verbose")
  .resolve_center(center)
  .validate_flag(qr, "qr")
  optimization <- .resolve_optimization(optimization)
  reuse_arm_eta <- optimization %in% c("all", "reuse")
  aggregate_ties <- optimization %in% c("all", "tieagg")
  .validate_mlumr_sampling_args(
    chains = chains,
    iter = iter,
    warmup = warmup,
    seed = seed,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    refresh = refresh
  )
  engine <- .resolve_mlumr_engine(engine)
  seed_info <- .resolve_mlumr_seed(seed)
  seed <- seed_info$value

  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be created with combine_data()", call. = FALSE)
  }
  ordered <- identical(data$family, "ordered")
  cutpoints <- .resolve_cutpoints(cutpoints, data$family, cutpoints_given)
  if (ordered) {
    n_cat <- length(data$categories)
    ordered_link <- check_link("ordered", link)$link
    # A prior given is used as given, even one equal to the generic default.
    if (intercept_default) {
      prior_intercept <- .ordered_default_prior_intercept(n_cat, ordered_link)
    }
  }
  # Asked before the integration points, which add_integration() cannot add
  # to data without aggregate rows.
  if (network && is.null(data$agd)) .stop_patient_level_only()
  if (!data$has_integration && .all_rows_stratified(data)) {
    data <- .strata_grid(data, verbose = FALSE)
  }
  if (!data$has_integration) {
    stop("Integration points not found. Use add_integration() first.", call. = FALSE)
  }
  # A joint arm whose latent correlation was estimated is fitted at three
  # nodes of the estimate's distribution and pooled.
  .warn_joint_cost(data)
  nodes <- .joint_pooling_nodes(data)
  if (!is.null(nodes)) {
    return(.mlumr_joint_pooled(match.call(), environment(), nodes))
  }
  # The profile the covariates are centered at, when one is given; the fit
  # records `center` as it was given.
  center_used <- .resolve_center(center, data$covariates)
  no_patients <- network && is.null(data$ipd)
  if (no_patients && identical(data$family, "ordered") &&
        data$n_covariates > 0L) {
    stop("mlumr() does not yet fit ordered data without patient-level ",
         "data. Each slope would rest on the aggregate rows' category ",
         "counts alone, and the ordered fit does not yet read the ",
         "identification table of check_identification() for these data.",
         call. = FALSE)
  }
  if (network && identical(intercepts, "hierarchical")) {
    prior_trt <- .validate_hierarchical_priors(prior_trt, prior_het)
  }
  # The layout, built once: intercepts, slope groups and slope map, and for
  # the second shape the identification table, which stops on a slope the
  # data do not identify.
  layout <- .build_layout(data, model = model, intercepts = intercepts,
                          slope_class = slope_class, relax = relax,
                          link = link, agd_likelihood = agd_likelihood,
                          cutpoints = cutpoints,
                          allow_unidentified = allow_unidentified)
  model <- layout$model
  if (layout$hierarchical) {
    .warn_few_studies(data$arms, data$treatments$treatment)
  } else if (!is.null(prior_trt) || !is.null(prior_het)) {
    warning("`prior_trt` and `prior_het` are the priors of hierarchical ",
            "intercepts (intercepts = \"hierarchical\"), which this fit does ",
            "not have, so they are ignored.", call. = FALSE)
    prior_trt <- prior_het <- NULL
  }
  if (network && !is.null(prior_beta_comparator)) {
    stop("`prior_beta_comparator` is the prior of the comparator slopes of ",
         "two-treatment data. With more treatments or studies, `prior_beta` ",
         "is the prior of the slopes of every group.", call. = FALSE)
  }
  if (!data$n_covariates) {
    if (!isTRUE(prior_beta[["default"]])) {
      warning("`prior_beta` is the prior of the covariate slopes, and these ",
              "data have no covariates, so it is ignored.", call. = FALSE)
      prior_beta <- default_prior_beta()
    }
    if (!is.null(aux_regression)) {
      stop("`aux_regression` lets the baseline shape depend on covariates, ",
           "and these data have none.", call. = FALSE)
    }
    mlumr_message(
      "No covariates: an unadjusted comparison. Differences between the ",
      "studies' populations are not adjusted for.", verbose = verbose
    )
  }
  if (!network) .note_pooled_studies(data, verbose)
  .note_subgroup_tables(data, verbose)

  validate_prior(prior_intercept, "intercept")
  .refuse_positive_prior(
    prior_intercept, "prior_intercept",
    "treatment intercepts are unconstrained on the link scale"
  )
  # prior_beta may be a single prior or a list of per-coefficient priors;
  # per-coefficient validation happens inside stan_prior_fields_beta().
  if (is_single_prior(prior_beta)) {
    validate_prior(prior_beta, "beta")
    .refuse_positive_prior(
      prior_beta, "prior_beta",
      "coefficients are unconstrained on the link scale"
    )
  } else if (!is.list(prior_beta)) {
    stop("`prior_beta` must be a prior list or a list of priors.", call. = FALSE)
  }

  # autoscale applies to the coefficient priors only.
  if (.autoscale_mode(prior_intercept) != "none") {
    warning("`autoscale` on prior_intercept is ignored; ",
            "autoscaling is only applied to prior_beta and ",
            "prior_beta_comparator.", call. = FALSE)
  }

  # The likelihood of each side, the family of the scale they share and the
  # link on it.
  likelihoods <- .resolve_likelihoods(data, link, agd_likelihood, verbose)
  .refuse_joint_likelihood(data, agd_likelihood, likelihoods)
  family <- likelihoods$family
  link_info <- likelihoods$link_info

  if (!is.null(prior_beta_comparator)) {
    if (model == "spfa") {
      # Warn rather than validate: the SPFA model never reads it.
      warning("`prior_beta_comparator` is ignored for the SPFA model ",
              "(which has a single shared `beta`); only the relaxed model ",
              "has a comparator-specific coefficient vector.",
              call. = FALSE)
      prior_beta_comparator <- NULL
    } else if (is_single_prior(prior_beta_comparator)) {
      validate_prior(prior_beta_comparator, "beta_comparator")
      .refuse_positive_prior(
        prior_beta_comparator, "prior_beta_comparator",
        "coefficients are unconstrained on the link scale", flat = FALSE
      )
    } else if (!is.list(prior_beta_comparator)) {
      stop("`prior_beta_comparator` must be a prior list or a list of priors.",
           call. = FALSE)
    }
  }
  if (model == "relaxed" && !network) {
    # The comparator coefficients take `prior_beta` when they have no prior of
    # their own, and never a flat one.
    .refuse_flat_prior(prior_beta_comparator %||% prior_beta,
                       "prior_beta_comparator")
  }
  # Names identify covariates. The fit stores, and a refit replays, the lists
  # in model order.
  resolved <- .resolve_prior_names(prior_beta, prior_beta_comparator,
                                   data$covariates)
  prior_beta <- resolved$prior_beta
  prior_beta_comparator <- resolved$prior_beta_comparator
  # A bare `autoscale = TRUE` means "standardized". The fit warns where the
  # modes differ, and stores the mode stated, so a refit replays it quietly.
  .warn_bare_autoscale(prior_beta, prior_beta_comparator, data, family,
                       link_info$link)
  prior_beta <- .state_autoscale_mode(prior_beta)
  prior_beta_comparator <- .state_autoscale_mode(prior_beta_comparator)

  # Survival distribution + auxiliary/smoothing priors
  surv_info <- NULL
  aux_reg <- NULL
  aux_reg_priors <- NULL
  if (family == "survival") {
    surv_info <- .survival_distribution_info(distribution)
    if (!is.null(knots) && surv_info$kind != "flexible") {
      stop("`knots` can only be supplied with `distribution = \"mspline\"` ",
           "or `distribution = \"pexp\"`.", call. = FALSE)
    }
    if (!is.null(mspline_degree)) {
      surv_info$mspline_degree <- .resolve_mspline_degree(
        mspline_degree, surv_info$mspline_degree, distribution
      )
    }
    prior_aux <- prior_aux %||% default_prior_aux()
    # Only the generalized gamma has a second auxiliary parameter.
    if (!is.null(prior_aux2) && (surv_info$n_aux %||% 0L) < 2L) {
      warning("`prior_aux2` applies to the second auxiliary parameter of ",
              "`distribution = \"gengamma\"`; `distribution = \"",
              surv_info$distribution, "\"` has ",
              if ((surv_info$n_aux %||% 0L) == 0L) "no" else "one",
              " auxiliary parameter, so it is ignored. Use `prior_aux`.",
              call. = FALSE)
      # Dropped before validation, so an ignored prior warns whether or not
      # it is well formed.
      prior_aux2 <- NULL
    }
    prior_aux2 <- prior_aux2 %||% prior_aux
    prior_smooth <- prior_smooth %||% default_prior_smooth()
    .validate_positive_prior(prior_aux, "prior_aux")
    .validate_positive_prior(prior_aux2, "prior_aux2")
    .validate_positive_prior(prior_smooth, "prior_smooth")
    .validate_survival_controls(pred_times, rmst_horizon, mspline_degree,
                                n_knots, n_rmst_grid,
                                distribution = distribution,
                                knots = knots)
    invisible(.resolve_aux_strata(aux_by))   # fail on a bad value before fitting
    .validate_survival_studies(data, aux_by, layout)
    aux_reg <- .resolve_aux_regression(aux_regression, data, surv_info, knots,
                                       check_ipd = FALSE)
    # The identification check_identification() reports, built once: the
    # slopes of the second shape and the shape regression coefficients.
    # Either stops on what the data do not identify and warns on what they
    # do not establish.
    if (network && layout$n_slope_par > 0L) {
      layout$identification <- .identification_table(
        data, layout, NULL, aux_by = aux_by,
        baseline = .survival_baseline_kind(surv_info),
        surv = .survival_baseline_model(data, layout, aux_by, surv_info,
                                        aux_reg$covariates, knots, n_knots)
      )
      .stop_unidentified(layout$identification)
      layout$symmetries <- .mirror_symmetries(
        data, layout, aux_covariates = aux_reg$covariates
      )
      .stop_findings(NULL, layout$symmetries, layout$allow_unidentified)
      .warn_not_established(layout$identification)
    }
    layout$shape_regression <- .survival_shape_regression_identification(
      data, layout,
      .shape_regression_spec(data, aux_reg$covariates, surv_info, knots,
                             n_knots),
      aux_by
    )
    if (!is.null(layout$shape_regression)) {
      .stop_unidentified_shape_regression(layout$shape_regression)
      .warn_not_established(layout$shape_regression)
    }
    aux_reg_priors <- .resolve_aux_reg_priors(aux_reg, surv_info,
                                              prior_aux_reg,
                                              prior_aux_reg_smooth)
    if (!is.null(aux_reg) && surv_info$kind == "flexible" &&
          !identical(aux_by, "none")) {
      mlumr_message(paste0(
        "Shape regression on a flexible baseline: every arm shares one set ",
        "of knots over all the times, so that each coefficient means the ",
        "same basis function in every arm; `aux_by` still gives each group ",
        "its own spline coefficients on those knots."
      ), verbose = verbose)
    }
  } else {
    if (!is.null(aux_regression)) {
      stop("`aux_regression` is only used for family = 'survival': it ",
           "regresses the baseline shape, which the other families do not ",
           "have.", call. = FALSE)
    }
    if (!is.null(prior_aux_reg) || !is.null(prior_aux_reg_smooth)) {
      warning("`prior_aux_reg` / `prior_aux_reg_smooth` are ignored for ",
              "non-survival families.", call. = FALSE)
    }
    if (!is.null(knots)) {
      stop("`knots` is only used for flexible survival models.", call. = FALSE)
    }
    if (!is.null(distribution)) {
      stop("`distribution` is only used for family = 'survival'.", call. = FALSE)
    }
    # `aux_by` has a default, so object only when it was supplied.
    if (!missing(aux_by)) {
      stop("`aux_by` is only used for family = 'survival': it stratifies the ",
           "baseline hazard, which the other families do not have.",
           call. = FALSE)
    }
    # Controls with a NULL default are evidence when non-NULL; n_knots and
    # n_rmst_grid have real defaults, so use missing().
    unused <- c(
      if (!is.null(mspline_degree)) "mspline_degree",
      if (!is.null(pred_times)) "pred_times",
      if (!is.null(rmst_horizon)) "rmst_horizon",
      if (!missing(n_knots)) "n_knots",
      if (!missing(n_rmst_grid)) "n_rmst_grid"
    )
    if (length(unused)) {
      stop("`", paste(unused, collapse = "`, `"), "` ",
           if (length(unused) == 1L) "describes" else "describe",
           " a survival baseline hazard or its prediction grid, which ",
           "family = '", family, "' does not have.", call. = FALSE)
    }
    if (family == "negbinomial") {
      # The one auxiliary parameter is the dispersion, 1 / sqrt(phi).
      prior_aux <- prior_aux %||% default_prior_dispersion()
      .validate_positive_prior(prior_aux, "prior_aux")
      if (!is.null(prior_aux2) || !is.null(prior_smooth)) {
        warning("`prior_aux2` / `prior_smooth` are ignored for family = ",
                "'negbinomial', whose one auxiliary parameter, the ",
                "dispersion, takes `prior_aux`.", call. = FALSE)
      }
    } else if (family == "ordered") {
      # The gap prior: NULL is the anchored conditional Dirichlet.
      .validate_ordered_gap_prior(prior_aux)
      if (!is.null(prior_aux2) || !is.null(prior_smooth)) {
        warning("`prior_aux2` / `prior_smooth` are ignored for family = ",
                "'ordered', whose gaps between cut points take `prior_aux`.",
                call. = FALSE)
      }
      prior_aux2 <- prior_smooth <- NULL
    } else if (!is.null(prior_aux) || !is.null(prior_aux2) ||
                 !is.null(prior_smooth)) {
      warning("`prior_aux` / `prior_aux2` / `prior_smooth` are ignored for ",
              "non-survival families.", call. = FALSE)
      # Ignored, so nothing downstream may read or validate them.
      prior_aux <- prior_aux2 <- prior_smooth <- NULL
    }
  }

  if (family == "normal") {
    validate_prior(prior_sigma, "sigma")
    .refuse_flat_prior(prior_sigma, "prior_sigma")
    if (.autoscale_mode(prior_sigma) != "none") {
      warning("`autoscale` on prior_sigma is ignored; ",
              "autoscaling is only applied to prior_beta and ",
              "prior_beta_comparator.", call. = FALSE)
    }
  } else if (!is.null(prior_sigma) && !isTRUE(prior_sigma[["default"]])) {
    warning("`prior_sigma` is ignored for non-normal families.",
            call. = FALSE)
  }

  # Weak identifiability of `beta_comparator` in relaxed models. It is informed
  # only by the aggregate likelihood, so the note differs by what that
  # likelihood actually is. The second shape has the identification table.
  if (model == "relaxed" && !network) {
    n_cov_check <- data$n_covariates
    # The remedy depends on whether a comparator prior is already set.
    remedy <- if (is.null(prior_beta_comparator)) {
      paste0("Add jointly defined subgroup rows, set an informative ",
             "`prior_beta_comparator`, or use model = \"spfa\".")
    } else {
      paste0("With `prior_beta_comparator` supplied those directions follow ",
             "the prior; refit at other scales to see how far the ",
             "index-population estimand moves, or add jointly defined ",
             "subgroup rows.")
    }
    if (family == "survival") {
      # A reconstructed curve is not one scalar constraint, so nothing here
      # gates on a row or event count.
      warning(sprintf(
        paste0("Relaxed survival model with %d covariate(s): the comparator ",
               "coefficients are informed only through the reconstructed ",
               "comparator curve, which may leave some directions weakly ",
               "determined. Inspect their posterior and run ",
               "prior_sensitivity() with `prior_beta_comparator_scales`; ",
               "`prior_beta_comparator` regularizes them and ",
               "model = \"spfa\" avoids them. The comparator's one ",
               "reconstructed arm gives one location profile for its K + 1 ",
               "parameters; see check_identification()."),
        n_cov_check
      ), call. = FALSE)
    } else if (family == "normal" && link_info$link == "identity") {
      n_agd_rows_check <- nrow(data$agd$data)
      agd_rank <- .agd_covariate_rank(data)
      # The numerical rank counts directions that exist; `.profile_rank()`
      # counts those with practical spread.
      agd_numeric_rank <- .agd_covariate_numeric_rank(data)
      # The likelihood reads the means of the integration points, which
      # can merge rows whose declared means differ.
      merged <- .classic_merged_rows(data)
      if (!is.null(merged)) {
        warning(sprintf(
          paste0("Relaxed model with %d AgD row(s) and %d covariate(s): %s. ",
                 "The means of the integration points span only %d of the ",
                 "%d independent directions the identity-link design needs, ",
                 "so some comparator coefficients are not separated by the ",
                 "likelihood. To separate them, %s. %s"),
          n_agd_rows_check, n_cov_check, merged$text, merged$rank_realized,
          n_cov_check + 1L, merged$remedy, remedy
        ), call. = FALSE)
      } else if (agd_numeric_rank < n_cov_check + 1L) {
        warning(sprintf(
          paste0("Relaxed model with %d AgD row(s) and %d covariate(s): the ",
                 "aggregate mean profiles span only %d of the %d independent ",
                 "directions the identity-link design needs, so some ",
                 "comparator coefficients are not separated by the ",
                 "likelihood. Supply the comparator as jointly defined ",
                 "subgroup rows, one set_agd() row per stratum. %s"),
          n_agd_rows_check, n_cov_check, agd_numeric_rank, n_cov_check + 1L,
          remedy
        ), call. = FALSE)
      } else if (agd_rank < n_cov_check + 1L) {
        warning(sprintf(
          paste0("Relaxed model with %d AgD row(s) and %d covariate(s): the ",
                 "aggregate mean profiles span the %d directions needed, but ",
                 "%d of them move less than 0.05 IPD SD, so the corresponding ",
                 "comparator coefficients lean on the precision of each row's ",
                 "outcome. This is a screening heuristic about spread; read ",
                 "the fitted intervals. %s"),
          n_agd_rows_check, n_cov_check, n_cov_check + 1L,
          n_cov_check + 1L - agd_rank, remedy
        ), call. = FALSE)
      }
    } else {
      n_agd_rows_check <- nrow(data$agd$data)
      # Under a nonlinear link rows with equal means can still differ in
      # spread, so count distinct integration grids rather than rows.
      n_distinct_check <- .agd_distinct_profiles(data)
      rows <- .agd_row_likelihood(data, agd_likelihood)
      if (n_distinct_check < n_cov_check + 1L) {
        warning(sprintf(
          paste0("Relaxed model with %d AgD row(s), %d of them distinct, and ",
                 "%d covariate(s): the comparator side has %d parameters but ",
                 "only %d distinct aggregate summaries, so its coefficients ",
                 "cannot all be separated", .row_count_means_only(rows),
                 if (!.agd_rows_match_variance(rows)) {
                   " without prior information"
                 }, ". %s"),
          n_agd_rows_check, n_distinct_check, n_cov_check, n_cov_check + 1L,
          n_distinct_check, remedy
        ), call. = FALSE)
      }
    }
  }

  if (network) {
    .message_between_study_slopes(data, layout, link_info$link, verbose)
  }
  if (no_patients && family == "normal") {
    mlumr_message(
      "The residual SD `sigma` follows its prior (`prior_sigma`): with no ",
      "patients, the likelihood reads each normal aggregate row's mean and ",
      "standard error only, which do not depend on it. The means and their ",
      "contrasts do not depend on `sigma`; `effect = \"smd\"` does and is ",
      "refused.", verbose = verbose
    )
  }

  prepared <- .mlumr_build_stan_data(
    data = data,
    family = family,
    link_info = link_info,
    prior_intercept = prior_intercept,
    prior_beta = prior_beta,
    prior_beta_comparator = prior_beta_comparator,
    prior_sigma = prior_sigma,
    surv_info = surv_info,
    prior_aux = prior_aux,
    prior_aux2 = prior_aux2,
    prior_smooth = prior_smooth,
    n_knots = n_knots,
    knots = knots,
    pred_times = pred_times,
    rmst_horizon = rmst_horizon,
    n_rmst_grid = n_rmst_grid,
    aux_by = aux_by,
    model = model,
    center = center_used,
    qr = qr,
    optimization = reuse_arm_eta,
    layout = layout,
    prior_trt = prior_trt,
    prior_het = prior_het,
    likelihoods = likelihoods,
    aux_reg = aux_reg,
    aux_reg_priors = aux_reg_priors,
    cutpoints = cutpoints
  )
  stan_data <- prepared$stan_data
  # Judged on the data the program receives, before any backend is chosen.
  .check_proper_posterior(stan_data, likelihoods, link_info$link)

  # Select Stan model. family_config gives the default prefix; the survival
  # family overrides it for the flexible-baseline distributions.
  # The program is the patient-level family's.
  stan_prefix <- if (family == "survival") {
    surv_info$stan_prefix
  } else {
    get_family_config(likelihoods$ipd)$stan_prefix
  }
  model_name <- paste0(stan_prefix, "_", model)
  # Under the general layout one Stan program fits both models.
  general_layout <- isTRUE(get_family_config(family)$general_layout)
  stan_program <- if (general_layout) stan_prefix else model_name

  .mlumr_log_fit_start(model_name, family, link_info$link, stan_data,
                       engine, seed_info, verbose)

  # Tied comparator rows are merged last, so centering, the QR design and
  # every guard above saw each pseudo-individual. Both settings add
  # `agd_count`. The fit keeps the list with its map back to the original
  # rows; the sampler gets a copy without attributes, which cmdstanr's JSON
  # writer refuses.
  sampler_data <- stan_data
  if (family == "survival") {
    stan_data <- .tieagg_prepare_survival(stan_data, collapse = aggregate_ties)
    sampler_data <- stan_data
    attributes(sampler_data) <- attributes(stan_data)["names"]
    # One retained row: rstan reads a length-one vector as a scalar and
    # refuses it for a declared array, so give each per-row field its dim.
    if (sampler_data$n_agd == 1L) {
      per_row <- c("agd_time", "agd_start_time", "agd_delay_time",
                   "agd_status", "agd_arm", "agd_count")
      sampler_data[per_row] <- lapply(sampler_data[per_row], as.array)
    }
    n_pseudo <- sum(stan_data$agd_count)
    if (stan_data$n_agd < n_pseudo) {
      msg <- sprintf("  Tie aggregation: %d comparator pseudo-individuals in %d rows",
                     n_pseudo, stan_data$n_agd)
      mlumr_message(msg, verbose = verbose)
    }
    if (network) .message_survival_storage(stan_data, chains, iter, warmup)
  }

  # rstan's `pars` and `include` choose the variables to store, and a caller
  # names them as a fit does (`mu_index`, `p_index_comparator`). Under the
  # general layout the sampler is asked for the program's variables that hold
  # them, and the selection is applied to the stored names below. cmdstanr
  # has no such arguments and refuses them itself. A fit of the second shape
  # stores the program's own names, so its selection needs no translation.
  dots <- list(...)
  selection <- NULL
  if (general_layout && !network && engine == "rstan" &&
        .is_pars_selection(dots[["pars"]], dots[["include"]])) {
    selection <- list(pars = dots[["pars"]], include = !isFALSE(dots[["include"]]))
    dots <- .two_treatment_pars(dots, family)
  }

  # Fit model. Only the caller's own arguments are spliced into the call, so
  # that a condition raised by the backend does not carry the data in its call.
  fit_backend <- function(...) {
    .mlumr_fit_backend(
      engine = engine,
      model_name = stan_program,
      stan_data = sampler_data,
      chains = chains,
      iter = iter,
      warmup = warmup,
      seed = seed,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      refresh = refresh,
      verbose = verbose,
      ...
    )
  }
  result <- do.call(fit_backend, dots)

  fit <- result$native_fit
  draws <- result$draws
  chain_ids <- result$chain_ids
  summary_df <- result$summary_df
  if (general_layout && !network) {
    # The program indexes its output by intercept, slope group and
    # population; a two-treatment fit is stored under the index/comparator
    # names, in the order it has always had. The native fit keeps the
    # program's own names.
    names(draws) <- .two_treatment_names(names(draws), family, model)
    draws <- draws[, .two_treatment_order(names(draws), family), drop = FALSE]
    summary_df$variable <- .two_treatment_names(summary_df$variable, family,
                                                model)
    named_rows <- !identical(rownames(summary_df),
                             as.character(seq_len(nrow(summary_df))))
    summary_df <- summary_df[.two_treatment_order(summary_df$variable, family),
                             , drop = FALSE]
    rownames(summary_df) <- if (named_rows) summary_df$variable else NULL
    if (!is.null(selection)) {
      draws <- draws[, .two_treatment_stored(names(draws), selection, family),
                     drop = FALSE]
      summary_df <- summary_df[
        .two_treatment_stored(summary_df$variable, selection, family), ,
        drop = FALSE
      ]
      if (!named_rows) rownames(summary_df) <- NULL
    }
  }
  n_divergent <- result$n_divergent
  n_max_td <- result$n_max_td

  # User priors plus the Stan-scale values used, for prior_summary().
  priors <- .mlumr_prior_metadata(
    data = data,
    family = family,
    model = model,
    prior_intercept = prior_intercept,
    prior_beta = prior_beta,
    prior_beta_comparator = prior_beta_comparator,
    prior_sigma = prior_sigma,
    prior_aux = prior_aux,
    prior_aux2 = prior_aux2,
    prior_smooth = prior_smooth,
    surv_info = surv_info,
    beta_fields = prepared$beta_fields,
    beta_comparator_fields = prepared$beta_comparator_fields,
    sd_x = prepared$sd_x,
    intercept_resolved = prepared$prior_intercept,
    sigma_resolved = prepared$prior_sigma,
    sd_y = prepared$sd_y,
    link = link_info$link
  )
  # The shape regression priors, where they are read.
  priors$aux_reg <- aux_reg_priors$aux_reg
  priors$aux_reg_smooth <- aux_reg_priors$aux_reg_smooth
  if (network) {
    # Every slope group takes `prior_beta`; there is no comparator. The
    # priors of hierarchical intercepts are recorded only where they apply.
    priors$beta_comparator <- priors$beta_comparator_resolved <- NULL
    if (layout$hierarchical) {
      priors$trt <- prior_trt
      priors$trt_resolved <- prepared$prior_trt
      priors$het <- prior_het
      priors$het_resolved <- prior_het
    }
  }

  out <- list(
    stanfit = fit,
    draws = draws,
    # Per-draw chain labels from the backend, NULL if unavailable.
    chain_ids = chain_ids,
    summary = summary_df,
    diagnostics = list(
      n_divergent = n_divergent,
      n_max_treedepth = n_max_td,
      n_chains_requested = result$n_chains_requested %||% as.integer(chains),
      n_chains_returned = result$n_chains_returned %||% as.integer(chains)
    ),
    data = data,
    family = family,
    link = link_info$link,
    link_code = link_info$code,
    # The likelihood of the patients and of the aggregate rows.
    likelihood = c(ipd = likelihoods$ipd, agd = likelihoods$agd),
    model = model,
    model_name = model_name,
    # What was fitted, kept on the fit: prior_sensitivity() and predict()
    # read these.
    distribution = if (!is.null(surv_info)) surv_info$distribution else NULL,
    surv_info = surv_info,
    pred_times = stan_data$pred_times,
    # Survival-only controls are stored as NULL for other families so a
    # replay does not pass them.
    surv_controls = list(
      n_knots = n_knots,
      knots = if (!is.null(surv_info) && surv_info$kind == "flexible") knots else NULL,
      aux_by = if (family == "survival") aux_by else NULL,
      # The shape regression formula, or NULL.
      aux_regression = if (!is.null(aux_reg)) aux_regression,
      mspline_degree = if (!is.null(surv_info) &&
                             surv_info$kind == "flexible") {
        surv_info$mspline_degree
      } else {
        NULL
      },
      pred_times = stan_data$pred_times,
      # Replayed as a number by every refit, so a default horizon stays the
      # estimand it was.
      rmst_horizon = if (family == "survival")
        max(stan_data$rmst_grid_times) else NULL,
      n_rmst_grid = if (family == "survival")
        length(stan_data$rmst_grid_times) else NULL
    ),
    stan_data = stan_data,
    # Design controls travel with the fit so a refit reproduces the same
    # parameterization.
    model_controls = c(
      list(center = center, qr = qr, optimization = optimization),
      # Count fits weight patients by exposure in the automatic center; a
      # count fit without this mark was centered with one per patient.
      if (.is_count_family(family)) list(count_center = "exposure"),
      # The arguments that set the layout of the second shape.
      if (network) {
        list(intercepts = layout$intercepts, relax = relax,
             slope_class = slope_class)
      }
    ),
    engine = engine,
    priors = priors,
    sampling_args = list(
      chains = chains,
      iter = iter,
      warmup = warmup,
      seed = seed,
      # The effective settings when the backend reports them; rstan's
      # `control` can change them.
      adapt_delta = result$adapt_delta_used %||% adapt_delta,
      max_treedepth = result$max_treedepth_used %||% max_treedepth,
      # The merged sampler control (NULL for cmdstanr), and the names of
      # anything else forwarded to the backend, so a replay can say what it
      # cannot reproduce.
      control = result$control_used,
      extra_backend_args = setdiff(
        names(list(...)),
        c("chains", "iter", "warmup", "seed", "adapt_delta", "max_treedepth",
          "control")
      )
    )
  )

  # The weighting of each count population of several aggregate rows, as
  # this fit read it (`rate_row_weights` of set_agd()): decided by the rows'
  # likelihood, not by the family of the fit.
  if (.agd_rows_rate(data)) {
    out$rate_row_weights <- .rate_row_table(
      data$agd$data, layout$pop_agd,
      layout$populations$label[layout$pop_agd], timed = .agd_rows_timed(data)
    )
  }
  # The second shape keeps the program's variable names; the layout maps them
  # to arms, studies, treatments, slope groups and populations.
  if (network) {
    out$layout <- layout
    # The findings the fit was allowed to proceed with, replayed by refits.
    out$allow_unidentified <- layout$allow_unidentified
  }
  # The categories, lowest first, and the cut point sets of an ordered fit.
  if (ordered) {
    out$categories <- data$categories
    out$cutpoints <- cutpoints
  }
  # The verdicts of the shape regression coefficients, for data of either
  # shape (two-treatment fits keep no layout).
  out$shape_identification <- layout$shape_regression
  class(out) <- c("mlumr_fit", "list")

  .stop_on_strata_deficit(out)
  # The lines said once for a whole fit follow below.
  part <- out
  part$resolution_part <- TRUE
  check_diagnostics(part)

  mlumr_message("Fitting complete!", verbose = verbose)
  .resolution_message(out, verbose = verbose)
  .warn_joint_association(out)
  out
}

#' The likelihood of each side of a fit and the scale they share
#'
#' The patients take their family's likelihood and the aggregate rows theirs,
#' or the two-parameter binomial when `agd_likelihood = "binomial2"`. Two
#' families that differ share the scale of a rate (`combine_data()` admits
#' only such pairs), and the fit is a count fit on it: the Poisson family for
#' a binary and count pair, the negative binomial for a negative binomial and
#' Poisson pair, under the log link. A binary side then takes the
#' complementary log-log link with its follow-up offset, which the program
#' sets.
#' @return A list: `ipd` and `agd`, the likelihood of each side; `family`,
#'   the family of the shared scale; `link_info`, from [check_link()] for that
#'   family.
#' @noRd
.resolve_likelihoods <- function(data, link = NULL, agd_likelihood = NULL,
                                 verbose = TRUE) {
  ipd <- data$family %||% "binomial"
  agd <- .agd_row_likelihood(data)
  if (!is.null(agd_likelihood)) {
    if (!(is.character(agd_likelihood) && length(agd_likelihood) == 1L &&
            agd_likelihood %in% .agd_likelihood_names)) {
      stop("`agd_likelihood` must be NULL (the binomial at the averaged ",
           "event probability), \"binomial2\" (the two-parameter ",
           "binomial), \"binomial_moments\" (the two-moment count model) ",
           "or \"binomial_exact\" (the exact Poisson binomial of rows ",
           "given as strata).", call. = FALSE)
    }
    if (agd != "binomial") {
      stop("`agd_likelihood = \"", agd_likelihood, "\"` is a likelihood of ",
           "binary aggregate rows, and these aggregate data are family = \"",
           agd, "\".", call. = FALSE)
    }
    .check_agd_likelihood_rows(data, agd_likelihood)
  }
  family <- ipd
  # Only the pairs combine_data() accepts; other differences are left to the
  # family checks of the patient-level family.
  if (.is_likelihood_pair(ipd, agd)) {
    family <- if ("negbinomial" %in% c(ipd, agd)) "negbinomial" else "poisson"
    if ("binomial" %in% c(ipd, agd)) {
      if (!is.null(link) &&
            !(is.character(link) && length(link) == 1L &&
                tolower(link) %in% c("log", "cloglog"))) {
        stop("Binary data paired with count data are fitted on the log rate: ",
             "the binary side takes the complementary log-log link with its ",
             "follow-up offset. Use link = NULL, \"log\" or \"cloglog\".",
             call. = FALSE)
      }
      link <- NULL
    }
    if (ipd == "poisson" && agd == "negbinomial") {
      n_rows <- nrow(data$agd$data)
      msg <- sprintf(paste0(
        "The patient-level counts are Poisson, so the dispersion `phi` is ",
        "informed only by the %d negative binomial aggregate row%s, through ",
        "how far their totals fall from the fitted means, and by its prior ",
        "(`prior_aux`)."
      ), n_rows, if (n_rows == 1L) "" else "s")
      mlumr_message(msg, verbose = verbose)
    }
  }
  list(ipd = ipd, agd = agd_likelihood %||% agd, family = family,
       link_info = check_link(family, link))
}

#' Refuse the two-parameter binomial for rows whose every patient had the
#' event, where the event probabilities can differ
#'
#' Its size n * mean(p)^2 / mean(p^2) is below n whenever the event
#' probabilities differ, so the matched binomial gives r = n zero
#' probability. A row whose probabilities cannot differ, its integration
#' points all equal or one point, or before [add_integration()] its declared
#' covariate distributions unable to vary (`.agd_row_spread()`), has size n:
#' it is the plain binomial and it fits. The counts are read as the fit will
#' read them, after conversion to integers.
#' @noRd
.check_binomial2_rows <- function(data) {
  full <- .binomial2_rows_that_vary(data, function(n, r) r >= n)
  if (!length(full)) return(invisible(TRUE))
  stop("`agd_likelihood = \"binomial2\"` cannot fit an aggregate row whose ",
       "every patient had the event and whose event probabilities can ",
       "differ: ", .binomial2_row_names(data, full), ". Its size ",
       "n * mean(p)^2 / mean(p^2) is below n whenever the probabilities ",
       "differ, so the matched binomial gives r = n zero probability. Fit ",
       "these data with the plain binomial (agd_likelihood = NULL).",
       call. = FALSE)
}

#' Warn about two-parameter binomial rows with few non-events
#'
#' The approximation's count probabilities sum to `1 - M`, with
#' `M <= q^(k + 1) <= exp(-n* * (1 - q))` (`n*` its size, `k` the whole part
#' of `n*`, `q` its probability), so `M` is below 1% once the effective
#' non-events `n* * (1 - q)` reach 4.61; hence the threshold of 5. Those
#' effective non-events are unknown before the fit, so the observed
#' non-events `n - r` stand in for them, and the warning says only that the
#' probabilities can fall short. A strong spread of the risks makes the
#' effective non-events fewer than the observed ones, which the warning
#' cannot see: it is a screen. A row whose probabilities cannot differ is
#' the plain binomial, whose probabilities sum to one, and is not named.
#' @noRd
.warn_binomial2_few_nonevents <- function(data) {
  few <- .binomial2_rows_that_vary(data, function(n, r) n - r < 5)
  if (!length(few)) return(invisible(TRUE))
  warning("`agd_likelihood = \"binomial2\"`: fewer than 5 patients without ",
          "the event in ", .binomial2_row_names(data, few), ". With so few ",
          "non-events the two-parameter binomial's count probabilities can ",
          "fall well short of one, and the row's likelihood is then a poor ",
          "approximation; the plain binomial (agd_likelihood = NULL) has no ",
          "such gap.", call. = FALSE)
  invisible(FALSE)
}

#' Build the Stan data list for mlumr()
#' @noRd
.mlumr_build_stan_data <- function(data, family, link_info, prior_intercept,
                                   prior_beta, prior_beta_comparator = NULL,
                                   prior_sigma,
                                   surv_info = NULL, prior_aux = NULL,
                                   prior_aux2 = NULL,
                                   prior_smooth = NULL, n_knots = 7L,
                                   knots = NULL,
                                   pred_times = NULL, rmst_horizon = NULL,
                                   n_rmst_grid = 100L, aux_by = NULL,
                                   model = "spfa", center = TRUE, qr = FALSE,
                                   optimization = TRUE,
                                   layout = .build_layout(data, model = model),
                                   prior_trt = NULL, prior_het = NULL,
                                   likelihoods = NULL, aux_reg = NULL,
                                   aux_reg_priors = NULL,
                                   cutpoints = "shared") {
  ipd_data <- data$ipd$data
  agd_data <- data$agd$data
  # The likelihood of each side: the family's own unless the data pair two.
  ipd_side <- likelihoods$ipd %||% family
  agd_side <- likelihoods$agd %||% family
  # Data without patients have none of their rows; see
  # `.aggregate_only_stan_fields()`.
  no_patients <- is.null(ipd_data)
  ipd_outcome <- if (no_patients) numeric(0) else ipd_data[[".outcome"]]
  X_ipd <- if (no_patients) {
    matrix(numeric(0), 0L, data$n_covariates,
           dimnames = list(NULL, data$covariates))
  } else {
    as.matrix(ipd_data[, data$covariates])
  }

  # The normal family's intercepts and coefficients (identity link) and its
  # residual SD (either link) are in the outcome's units, so the package
  # defaults are read in units of the IPD outcome SD there, and without
  # patients in units of the outcome SD of the aggregate rows' patients.
  sd_y <- if (family != "normal") {
    1
  } else if (no_patients) {
    .agd_outcome_sd(data)
  } else {
    .outcome_sd(ipd_data[[".outcome"]])
  }
  # Both coefficient blocks use the IPD SDs as the autoscaling reference.
  ref <- .prior_reference_sds(data, family, link_info$link)
  sd_y_eta <- ref$sd_y
  sd_x <- ref$sd_x
  prior_intercept <- .outcome_scaled_prior(prior_intercept, sd_y_eta)
  prior_sigma <- .outcome_scaled_prior(prior_sigma, sd_y)
  if (!is.null(prior_trt)) {
    prior_trt <- .outcome_scaled_prior(prior_trt, sd_y_eta)
  }

  intercept_fields <- stan_prior_fields(prior_intercept)
  beta_fields <- stan_prior_fields_beta(
    prior_beta,
    data$n_covariates,
    sd_x = sd_x,
    covariate_names = data$covariates,
    sd_y = sd_y_eta
  )
  # The comparator prior carries its own family and df into Stan; NULL
  # reuses prior_beta.
  beta_comparator_fields <- if (is.null(prior_beta_comparator)) {
    beta_fields
  } else {
    stan_prior_fields_beta(
      prior_beta_comparator,
      data$n_covariates,
      sd_x = sd_x,
      covariate_names = data$covariates,
      sd_y = sd_y_eta
    )
  }

  stan_data <- list(
    n_ipd = if (no_patients) 0L else nrow(ipd_data),
    n_cov = data$n_covariates,
    X_ipd = X_ipd,
    n_agd_rows = nrow(agd_data),
    n_int = data$n_int,
    X_int = data$integration_points,
    prior_intercept_mean = intercept_fields$mean,
    prior_intercept_sd = intercept_fields$sd,
    prior_intercept_dist = intercept_fields$dist,
    prior_intercept_df = intercept_fields$df,
    prior_beta_mean = as.array(beta_fields$mean),
    prior_beta_sd = as.array(beta_fields$sd),
    prior_beta_dist = beta_fields$dist,
    prior_beta_df = beta_fields$df,
    # Always passed; SPFA models ignore the unused entries.
    prior_beta_comparator_mean = as.array(beta_comparator_fields$mean),
    prior_beta_comparator_sd = as.array(beta_comparator_fields$sd),
    prior_beta_comparator_dist = beta_comparator_fields$dist,
    prior_beta_comparator_df = beta_comparator_fields$df,
    link = link_info$code
  )

  if (ipd_side == "binomial" && agd_side == "poisson") {
    # Binary patients with Poisson AgD rows: the binary program on the log
    # hazard, with each patient's follow-up time as an offset under the
    # complementary log-log link.
    stan_data$y_ipd <- .as_count_integer(ipd_outcome)
    stan_data$n_agd <- array(integer(0))
    stan_data$r_agd <- array(.as_count_integer(agd_data[[".r"]]))
    stan_data$agd_family <- 3L
    stan_data$E_agd <- array(as.numeric(agd_data[[".E"]]))
    stan_data$agd_target_weight <- .agd_target_weight_field(agd_data, layout,
                                                            FALSE)
    stan_data$follow_up_ipd <- array(as.numeric(ipd_data[[".follow_up"]]))
    stan_data$link <- 3L
  } else if (family == "binomial") {
    stan_data$y_ipd <- .as_count_integer(ipd_outcome)
    stan_data$n_agd <- array(.as_count_integer(agd_data[[".n"]]))
    stan_data$r_agd <- array(.as_count_integer(agd_data[[".r"]]))
    # The binomial AgD likelihood at the averaged probability (or the
    # two-parameter binomial), with no Poisson AgD rows to read an exposure
    # or patient follow-up times.
    stan_data$agd_family <- .binary_agd_codes[[agd_side]]
    stan_data$E_agd <- array(numeric(0))
    stan_data$agd_target_weight <- array(numeric(0))
    stan_data$follow_up_ipd <- array(numeric(0))
  } else if (family == "ordered") {
    # The categories of the patients, the counts and mask of the aggregate
    # rows and their totals, the cut point sets and the gap prior.
    stan_data[c("n_cat", "y_ipd", "r_agd", "reported", "n_agd")] <-
      .ordered_stan_outcomes(data)[c("n_cat", "y_ipd", "r_agd", "reported",
                                     "n_agd")]
    stan_data$cut_per_treatment <- as.integer(identical(cutpoints,
                                                        "treatment"))
    gap <- .ordered_gap_prior_fields(prior_aux)
    stan_data[names(gap)] <- gap
  } else if (family == "normal") {
    sigma_fields <- stan_prior_fields(prior_sigma)
    stan_data$y_ipd <- as.numeric(ipd_data[[".outcome"]])
    stan_data$y_agd <- array(as.numeric(agd_data[[".y"]]))
    stan_data$se_agd <- array(as.numeric(agd_data[[".se"]]))
    stan_data$agd_weight <- .normal_agd_weights(agd_data, layout)
    stan_data$prior_sigma_location <- sigma_fields$mean
    stan_data$prior_sigma_scale <- sigma_fields$sd
    stan_data$prior_sigma_dist <- sigma_fields$dist
    stan_data$prior_sigma_df <- sigma_fields$df
  } else if (.is_count_family(ipd_side)) {
    stan_data$y_ipd <- .as_count_integer(ipd_outcome)
    stan_data$E_ipd <- as.numeric(ipd_data[[".exposure"]])
    stan_data$r_agd <- array(.as_count_integer(agd_data[[".r"]]))
    # One program fits both count families, and binary AgD rows by a
    # follow-up time with them. The negative binomial adds the patients
    # behind each aggregate row and the dispersion prior; the Poisson sends
    # neither a patient count nor a prior that is read.
    agd_code <- c(.binary_agd_codes, poisson = 3L,
                  negbinomial = 4L)[[agd_side]]
    binary_rows <- .binary_agd_code(agd_code)
    # A binary row's exposure is its person-time n * t, the weight of the row
    # in its population.
    stan_data$E_agd <- array(as.numeric(if (binary_rows) {
      agd_data[[".n"]] * agd_data[[".follow_up"]]
    } else {
      agd_data[[".E"]]
    }))
    stan_data$agd_target_weight <- .agd_target_weight_field(agd_data, layout,
                                                            binary_rows)
    ipd_overdispersed <- ipd_side == "negbinomial"
    stan_data$overdispersed <- as.integer(ipd_overdispersed || agd_code == 4L)
    stan_data$ipd_overdispersed <- as.integer(ipd_overdispersed)
    stan_data$agd_family <- agd_code
    stan_data$n_agd <- array(if (binary_rows) {
      .as_count_integer(agd_data[[".n"]])
    } else {
      integer(0)
    })
    stan_data$follow_up_agd <- array(as.numeric(if (binary_rows) {
      agd_data[[".follow_up"]]
    } else {
      numeric(0)
    }))
    stan_data$n_agd_patients <- as.array(
      if (agd_code == 4L) as.numeric(agd_data[[".n"]]) else numeric(0)
    )
    aux_fields <- stan_prior_fields(prior_aux %||% default_prior_dispersion())
    stan_data$prior_aux_location <- aux_fields$mean
    stan_data$prior_aux_scale <- aux_fields$sd
    stan_data$prior_aux_dist <- aux_fields$dist
    stan_data$prior_aux_df <- aux_fields$df
  } else {
    # Data of the second shape give each intercept its shape group.
    survival_groups <- if (identical(layout$shape, "network")) {
      .survival_shape_groups(data, layout, aux_by)
    }
    stan_data <- .build_stan_data_survival(
      stan_data = stan_data, data = data, surv_info = surv_info,
      pred_times = pred_times, n_knots = n_knots,
      knots = knots,
      rmst_horizon = rmst_horizon, n_rmst_grid = n_rmst_grid,
      prior_aux = prior_aux, prior_aux2 = prior_aux2,
      prior_smooth = prior_smooth,
      n_strata = .resolve_aux_strata(aux_by),
      groups = survival_groups, layout = layout,
      shared_knots = !is.null(aux_reg)
    )
    # Read by the two survival programs only; see `optimization` in ?mlumr.
    stan_data$reuse_arm_eta <- as.integer(optimization)
    stan_data <- c(stan_data, .aux_reg_stan_fields(aux_reg, sd_x, surv_info,
                                                   aux_reg_priors))
  }

  if (no_patients) stan_data <- .aggregate_only_stan_fields(stan_data)

  # Every program but the survival ones reads the strata of aggregate rows.
  if (family != "survival") {
    stan_data <- c(stan_data, .strata_stan_fields(data))
    .check_exact_stan_data(data, stan_data)
  }

  # Centering leaves the likelihood unchanged but not the intercept prior;
  # QR is an affine reparameterization for HMC.
  agd_means <- as.matrix(agd_data[, sprintf("%s_mean", data$covariates),
                                  drop = FALSE])
  stan_data <- .mlumr_center_covariates(
    stan_data, center = center, family = family, agd_means = agd_means
  )
  # Asked before the QR rank check, which would refuse a collapsed grid for
  # a different reason.
  .check_grid_nodes_kept(data$integration_points, stan_data$X_int,
                         covariates = data$covariates,
                         rows = .agd_row_text(agd_data,
                                              seq_len(nrow(agd_data))))
  # The records of joint arms leave the aggregate rows: the binary program
  # reads them through the joint law, and the QR step through their cells.
  binary_program <- family == "binomial" ||
    (ipd_side == "binomial" && agd_side == "poisson")
  joint <- if (binary_program) .joint_stan_parts(data, stan_data, layout)
  row_layout <- layout
  if (!is.null(joint)) {
    stan_data <- .joint_drop_records(stan_data, joint$ordinary)
    row_layout$mu_agd <- layout$mu_agd[joint$ordinary]
    row_layout$pop_agd <- layout$pop_agd[joint$ordinary]
  }
  stan_data <- .mlumr_qr_design(stan_data, row_layout, qr = qr,
                                cells = joint$design)
  if (family != "survival" && isTRUE(get_family_config(family)$general_layout)) {
    stan_data <- .mlumr_general_layout(stan_data, row_layout, prior_trt,
                                       prior_het)
  }
  if (binary_program) stan_data <- .joint_stan_fields(stan_data, joint, layout)
  if (family == "survival") {
    stan_data <- .mlumr_survival_layout(stan_data, layout, survival_groups,
                                        prior_trt, prior_het)
  }

  list(stan_data = .length_one_arrays(stan_data),
       beta_fields = beta_fields,
       beta_comparator_fields = beta_comparator_fields,
       sd_x = sd_x,
       # The intercept, sigma and treatment difference priors as the model
       # used them.
       prior_intercept = prior_intercept,
       prior_sigma = prior_sigma,
       prior_trt = prior_trt,
       # NA when no prior needed an outcome unit the data could not give.
       sd_y = sd_y)
}

#' Patient-level fields of the Stan data of a fit without patients
#'
#' Every per-patient field is sent as an empty array with its dimension, as
#' rstan reads a bare empty vector as a scalar. Nothing else changes.
#' @param stan_data The Stan data so far.
#' @noRd
.aggregate_only_stan_fields <- function(stan_data) {
  per_patient <- c("y_ipd", "E_ipd", "follow_up_ipd", "ipd_time",
                   "ipd_start_time", "ipd_delay_time", "ipd_status")
  present <- intersect(per_patient, names(stan_data))
  stan_data[present] <- lapply(stan_data[present], function(v) {
    as.array(if (is.integer(v)) integer(0) else as.numeric(v))
  })
  stan_data
}

#' Fields with one patient or one prediction time as arrays of length one
#'
#' rstan reads a bare vector of length one as a scalar and refuses it for a
#' declared array. The other fields that can have length one are built as
#' arrays.
#' @param stan_data The complete Stan data.
#' @noRd
.length_one_arrays <- function(stan_data) {
  fields <- intersect(c("y_ipd", "E_ipd", "ipd_time", "ipd_start_time",
                        "ipd_delay_time", "ipd_status", "pred_times"),
                      names(stan_data))
  one <- fields[lengths(stan_data[fields]) == 1L]
  stan_data[one] <- lapply(stan_data[one], as.array)
  stan_data
}

#' Population weights of the normal aggregate rows (`agd_weight`)
#'
#' The mean outcome of a population is the mixture of its aggregate rows
#' weighted by their sample sizes (`outcome_n`), not by the likelihood's
#' precisions. Only populations of two or more rows need the sizes: a study's
#' strata, or for two-treatment data every aggregate row, which forms the one
#' comparator population. A row that is a population of its own gets 1 when
#' its size is unknown, since its weight cancels; the automatic covariate
#' center then counts it once.
#'
#' @param agd_data `data$agd$data`.
#' @param layout The fit's layout; `pop_agd` gives each row's population.
#' @return Numeric 1-d array, one weight per aggregate row.
#' @noRd
.normal_agd_weights <- function(agd_data, layout) {
  n <- as.numeric(agd_data[[".n"]] %||% rep(NA_real_, nrow(agd_data)))
  known <- is.finite(n) & n > 0
  pop <- layout$pop_agd
  missing <- !known & pop %in% pop[duplicated(pop)]
  if (any(missing)) {
    if (identical(layout$shape, "classic")) {
      stop("`outcome_n` is required when normal aggregate data contain ",
           "multiple rows: a two-treatment fit takes every aggregate row as a ",
           "stratum of one comparator population and combines them by their ",
           "sample sizes. Studies supplied as separate sources in ",
           "combine_data() are separate populations, and a study of one row ",
           "needs none.", call. = FALSE)
    }
    studies <- unique(layout$populations$label[pop[missing]])
    stop(sprintf(paste0(
      "`outcome_n` is required for the aggregate rows of study %s: a study's ",
      "rows are strata of its population and are combined by their sample ",
      "sizes."
    ), paste(studies, collapse = ", ")), call. = FALSE)
  }
  as.array(ifelse(known, n, 1))
}

#' The `agd_target_weight` field of the count and binary programs
#'
#' The weight of each aggregate row in its population's rate estimands,
#' resolved from the declaration stored with the rows
#' (`.rate_target_weights()`), with the populations of the layout.
#' @param timed Binary rows paired with counts.
#' @noRd
.agd_target_weight_field <- function(agd_data, layout, timed) {
  what <- sprintf("population %s", layout$populations$label[layout$pop_agd])
  array(.rate_target_weights(agd_data, layout$pop_agd, what, timed = timed))
}

#' Weights of the rows that set the covariate center
#'
#' The automatic center (`center = TRUE`) is the weighted mean of the
#' patients' covariates and the aggregate rows' declared means. These weights
#' serve the center only. The comparator estimands have their own weights
#' (`comp_weight_field` of the family registry), which are not read here and
#' which the center does not change.
#'
#' * binomial: each patient 1; each aggregate row its `n_agd`.
#' * ordered: each patient 1; each aggregate row its `n_agd`, the patients
#'   it counts.
#' * normal: each patient 1; each row its `agd_weight` (`outcome_n`, or 1 for
#'   a row of unknown size that is a population of its own).
#' * poisson and negbinomial: each patient its exposure `E_ipd`; each row its
#'   `E_agd`. Person-time on both sides, so the center does not depend on the
#'   unit of time. A fit of binary and count data together is a count fit
#'   and is centered the same way, on planned person-time: a binary patient
#'   weighs its follow-up time `follow_up_ipd`, and a binary aggregate row
#'   its `E_agd`, n times its follow-up time. Planned person-time is the
#'   follow-up as scheduled, not the time at risk up to a first event,
#'   which binary data do not record.
#' * survival: each patient 1; each row its reconstructed pseudo-individuals.
#'
#' @param stan_data The assembled Stan data list.
#' @param family Outcome family name.
#' @param n_agd_rows Number of aggregate rows.
#' @return A list: `ipd`, `NULL` for one per patient or one weight per
#'   patient; `agd`, one weight per aggregate row.
#' @noRd
.center_weights <- function(stan_data, family, n_agd_rows) {
  list(
    ipd = if (.is_count_family(family)) {
      # Binary patients paired with counts send their follow-up times.
      if (length(stan_data$follow_up_ipd)) {
        as.numeric(stan_data$follow_up_ipd)
      } else if (!is.null(stan_data$E_ipd)) {
        as.numeric(stan_data$E_ipd)
      }
    },
    agd = .agd_center_weights(stan_data, family, n_agd_rows)
  )
}

#' Weights of the aggregate rows in the covariate center
#'
#' The aggregate side of `.center_weights()`: one weight per aggregate row,
#' the population or person-time it represents, or the pseudo-individual
#' count for survival. Falls back to equal weights when no usable field is
#' present. Weights must be positive and finite, and must sum over a split
#' subgroup to the same total as the unsplit one, which is what makes the
#' center invariant to how the aggregate evidence is tabulated.
#'
#' @inheritParams .center_weights
#' @return Numeric vector of length `n_agd_rows`.
#' @noRd
.agd_center_weights <- function(stan_data, family, n_agd_rows) {
  fallback <- rep(1, n_agd_rows)
  field <- c(binomial = "n_agd", normal = "agd_weight", poisson = "E_agd",
             negbinomial = "E_agd", ordered = "n_agd")[family]
  w <- if (!is.na(field)) stan_data[[field]] else NULL
  # Survival has no comparator weight field; the pseudo-IPD count per arm,
  # expanded by the tie-aggregation multiplicities, is the population size.
  if (is.null(w) && identical(family, "survival")) {
    w <- if (!is.null(stan_data$agd_arm) && n_agd_rows >= 1L) {
      counts <- .survival_arm_sizes(stan_data, n_agd_rows)
      # An arm with no pseudo-individuals is a data problem, refused by name
      # rather than weighted equally.
      .require_arm_patients(counts)
      counts
    } else {
      stan_data$n_agd
    }
  }
  if (is.null(w)) return(fallback)
  w <- as.numeric(w)
  if (length(w) == 1L && n_agd_rows > 1L) w <- rep(w / n_agd_rows, n_agd_rows)
  if (length(w) != n_agd_rows || !all(is.finite(w)) || any(w <= 0)) {
    return(fallback)
  }
  w
}

#' Patients of each reconstructed survival arm
#'
#' An arm's size is its number of pseudo-individuals: the rows of its
#' reconstructed pseudo-IPD, one per patient whatever the row's censoring
#' status or entry time. Before tie aggregation each row is one patient;
#' after it a retained row stands for `agd_count` patients, so the rows are
#' expanded by their multiplicities and the count is the same either way.
#' The covariate center (`.agd_center_weights()`) and the population weights
#' of the survival programs (`.mlumr_survival_layout()`) both read it.
#' @param stan_data Survival Stan data with `agd_arm` (each row's arm) and,
#'   after tie aggregation, `agd_count`.
#' @param n_agd_rows Number of aggregate arms.
#' @return Integer vector of length `n_agd_rows`.
#' @noRd
.survival_arm_sizes <- function(stan_data, n_agd_rows) {
  arm <- as.integer(stan_data$agd_arm)
  cnt <- stan_data$agd_count
  if (!is.null(cnt)) {
    if (length(cnt) != length(arm) || !all(is.finite(cnt)) || any(cnt < 1)) {
      stop("`stan_data$agd_count` must hold one positive multiplicity per ",
           "retained AgD row.", call. = FALSE)
    }
    arm <- rep(arm, times = .as_count_integer(cnt))
  }
  tabulate(arm, nbins = n_agd_rows)
}


#' Refuse a centered integration grid that merged declared nodes
#'
#' Centering subtracts the pooled covariate mean from every integration point
#' in floating point. When the populations sit far from the origin relative
#' to the node spacing, two declared nodes can round to one, and the sampler
#' would integrate over a distribution other than the one declared. The check
#' counts the distinct values per covariate and row before and after
#' centering.
#' @param declared The integration grid as `add_integration()` stored it,
#'   `[n_agd_rows, n_int, n_cov]`.
#' @param fitted The grid the sampler receives, centered as the model centers
#'   it, with the same dimensions.
#' @param covariates The covariate names, in the grid's order.
#' @param rows The rows named for messages (`.agd_row_text()`), when
#'   subgroup tables moved them; `NULL` names rows by their index.
#' @return `TRUE` invisibly; stops otherwise.
#' @noRd
.check_grid_nodes_kept <- function(declared, fitted, covariates = NULL,
                                   rows = NULL) {
  if (is.null(declared) || is.null(fitted)) return(invisible(TRUE))
  d <- dim(fitted)
  if (length(d) != 3L || any(d == 0L) || !identical(dim(declared), d)) {
    return(invisible(TRUE))
  }
  for (k in seq_len(d[1L])) {
    for (j in seq_len(d[3L])) {
      before <- length(unique(declared[k, , j]))
      after <- length(unique(fitted[k, , j]))
      if (after >= before) next
      name <- if (length(covariates) >= j) paste0("`", covariates[[j]], "`") else paste("covariate", j)
      stop(errorCondition(paste0(
        "Centering the covariates merged integration points: on aggregate row ",
        if (is.null(rows)) k else rows[[k]], ", ", name, " has ", before, " distinct values as declared and ",
        after, " on the centered grid, so the sampler would integrate over a ",
        "distribution other than the one declared. Re-express the covariates ",
        "near a common origin before `set_ipd()` and `set_agd()`, or fit with ",
        "`center = FALSE`."
      ), class = "mlumr_grid_representation", call = NULL))
    }
  }
  invisible(TRUE)
}


#' Center IPD and integration covariates
#'
#' The intercept then sits at the center, which removes the intercept and
#' slope collinearity that forces deep NUTS trajectories on raw-scale
#' covariates. The likelihood is unchanged; the intercept prior is not.
#' `center = TRUE` centers at the pooled mean weighted by `.center_weights()`;
#' a numeric `center`, one value per covariate in the model's order (see
#' `.resolve_center()`), centers there. `cov_center` is stored whenever both
#' covariate matrices are present (zeros when `center = FALSE`) so the
#' prediction functions can map raw covariate values onto the model scale.
#' @noRd
.mlumr_center_covariates <- function(stan_data, center = TRUE,
                                     family = "binomial", agd_means = NULL) {
  if (is.null(stan_data$X_ipd) || is.null(stan_data$X_int)) {
    return(stan_data)
  }
  X_ipd <- as.matrix(stan_data$X_ipd)              # [n_ipd, n_cov]
  X_int <- stan_data$X_int                         # [n_agd_rows, n_int, n_cov]
  n_cov <- ncol(X_ipd)
  if (is.numeric(center)) {
    # Named as the automatic center is, so equal values give equal Stan data.
    xbar <- stats::setNames(as.numeric(center), colnames(X_ipd))
  } else if (center) {
    n_ipd_rows <- nrow(X_ipd)
    n_agd_rows <- dim(X_int)[1]
    # Declared AgD means when supplied, so the center does not move with the
    # integration resolution.
    if (is.null(agd_means)) {
      agd_means <- apply(X_int, c(1, 3), mean)
    }
    agd_row_means <- matrix(as.numeric(agd_means), nrow = n_agd_rows,
                            ncol = n_cov)
    # Weight each AgD row by the population it represents, so the center does
    # not depend on how the evidence was tabulated, and count patients by
    # person-time when the aggregate side is person-time.
    w <- .center_weights(stan_data, family, n_agd_rows)
    if (n_ipd_rows == 0L) {
      # Without patients the center is the aggregate rows' alone.
      ipd_total <- stats::setNames(numeric(n_cov), colnames(X_ipd))
      ipd_weight <- 0
    } else if (is.null(w$ipd)) {
      ipd_total <- n_ipd_rows * colMeans(X_ipd)
      ipd_weight <- n_ipd_rows
    } else {
      ipd_total <- colSums(X_ipd * w$ipd)
      ipd_weight <- sum(w$ipd)
    }
    xbar <- (ipd_total + colSums(agd_row_means * w$agd)) /
      (ipd_weight + sum(w$agd))
  } else {
    stan_data$cov_center <- rep(0, n_cov)
    return(stan_data)
  }
  stan_data$X_ipd <- sweep(X_ipd, 2, xbar)
  stan_data$X_int <- sweep(X_int, 3, xbar)
  stan_data$cov_center <- xbar
  stan_data
}


#' Check `center` and put a numeric one in the model's covariate order
#'
#' `TRUE` and `FALSE` are returned as given. A numeric `center` holds one
#' finite value per covariate: unnamed, it is read in the order of
#' `covariates`; named, every covariate is named exactly once and the values
#' are matched by name. With `covariates = NULL` only the type is checked.
#' @param center The `center` argument of mlumr().
#' @param covariates The model's covariate names, in order, or `NULL`.
#' @return `center`, or an unnamed numeric vector in the order of
#'   `covariates`.
#' @noRd
.resolve_center <- function(center, covariates = NULL) {
  if (!is.numeric(center)) {
    if (!is.logical(center) || length(center) != 1L || is.na(center)) {
      stop("`center` must be TRUE, FALSE or a numeric vector with one value ",
           "per covariate.", call. = FALSE)
    }
    return(center)
  }
  if (is.null(covariates)) return(center)
  n <- length(covariates)
  if (n == 0L) {
    stop("A numeric `center` is a value per covariate, and these data have ",
         "none.", call. = FALSE)
  }
  listed <- paste0("`", covariates, "`", collapse = ", ")
  if (length(center) != n) {
    stop(sprintf(paste0("A numeric `center` needs one value per covariate ",
                        "(%d: %s), not %d."), n, listed, length(center)),
         call. = FALSE)
  }
  if (!all(is.finite(center))) {
    stop("A numeric `center` must hold finite values.", call. = FALSE)
  }
  given <- names(center)
  if (is.null(given)) return(unname(as.numeric(center)))
  if (anyNA(given) || !all(nzchar(given))) {
    stop("A named `center` must name every covariate: ", listed, ".",
         call. = FALSE)
  }
  twice <- unique(given[duplicated(given)])
  unknown <- setdiff(given, covariates)
  missing_names <- setdiff(covariates, given)
  if (length(twice) || length(unknown) || length(missing_names)) {
    stop("A named `center` must name each covariate exactly once (",
         listed, ")",
         if (length(twice)) paste0("; named more than once: ",
                                   paste0("`", twice, "`", collapse = ", ")),
         if (length(unknown)) paste0("; not a covariate: ",
                                     paste0("`", unknown, "`",
                                            collapse = ", ")),
         if (length(missing_names)) paste0("; not named: ",
                                           paste0("`", missing_names, "`",
                                                  collapse = ", ")),
         ".", call. = FALSE)
  }
  unname(as.numeric(center[covariates]))
}

#' Build the combined (intercepts + covariates) design and optional thin-QR
#'
#' The design `D` stacks the IPD rows and all AgD integration rows of the
#' layout's design (`.layout_design()`): leading indicator columns for the
#' intercepts, then one column per slope parameter of the slope map. For
#' two-treatment data that is `[index, comparator, shared slopes]` under SPFA
#' and `[index, comparator, index slopes, comparator slopes]` under the
#' relaxed model. When `qr = TRUE` the design is replaced by the scaled
#' thin-QR factor `Q` (`Q = qr.Q(D) * sqrt(N - 1)`) and
#' `R_inv = solve(qr.R(D) / sqrt(N - 1))` is returned so Stan can recover the
#' original-scale coefficients via `allbeta = R_inv * beta_tilde`. When
#' `qr = FALSE`, `Xq_*` is the raw design `D` and `R_inv` is the identity, so
#' `allbeta = beta_tilde` and the linear predictor is unchanged. The original
#' (centered) `X_ipd` / `X_int` are kept for the generated-quantities block.
#' With hierarchical intercepts only the slopes are rotated: `R_inv` is the
#' identity on the intercepts and the inverse of the slope block of `R` on
#' the slopes, and `Xq_*` is the design times `R_inv`.
#'
#' With `cells`, the design of the cells of joint arms, the rotation is that
#' of the rows the likelihood reads: the patients, the ordinary rows and the
#' points of every cell of positive probability (a cell left out is zero in
#' `cells` and stays zero), and `Xq_cell` holds the cells' rows of `Q`.
#' Without it the design and its rotation are as before joint arms.
#'
#' A column of the design is named after the covariate it holds in the IPD
#' rows and is `""` otherwise (the intercepts, and slopes no patient uses),
#' which are the names `cbind(1, 0, X_ipd)` has always given it; without
#' covariate names on `X_ipd` the design has none.
#' @param stan_data The Stan data so far, with centered `X_ipd` and `X_int`.
#' @param layout An `mlumr_layout` whose row maps match `X_ipd` and `X_int`.
#' @param qr Logical: rotate the design.
#' @param cells `NULL`, or the design of the cells of joint arms,
#'   `[G, n_cell, n_int, nB]` (`.joint_stan_parts()`).
#' @noRd
.mlumr_qr_design <- function(stan_data, layout, qr = FALSE, cells = NULL) {
  if (is.null(stan_data$X_ipd) || is.null(stan_data$X_int)) {
    return(stan_data)
  }
  X_ipd <- as.matrix(stan_data$X_ipd)              # [n_ipd, n_cov], centered
  X_int <- stan_data$X_int                         # [n_agd_rows, n_int, n_cov]
  n_ipd <- nrow(X_ipd)
  n_agd <- dim(X_int)[1]
  n_int <- dim(X_int)[2]
  if (length(layout$mu_ipd) != n_ipd || length(layout$mu_agd) != n_agd) {
    stop("Internal error: the layout and the covariates have different rows.",
         call. = FALSE)
  }
  n_mu <- layout$n_mu
  nB <- as.integer(n_mu + layout$n_slope_par)
  parts <- .layout_design(layout, X_ipd, X_int)
  d_ipd <- parts$ipd
  col_names <- NULL
  if (!is.null(colnames(X_ipd))) {
    col_names <- rep("", nB)
    groups_ipd <- unique(layout$slope_of_mu[layout$mu_ipd])
    for (j in seq_len(layout$n_cov)) {
      col_names[n_mu + layout$slope_map[groups_ipd, j]] <- colnames(X_ipd)[j]
    }
  }
  dimnames(d_ipd) <- list(rownames(X_ipd), col_names)
  # Arm-major flatten of the integration grid: row (k-1)*n_int + m = int[k, m, ].
  d_int <- matrix(aperm(parts$int, c(2, 1, 3)), nrow = n_agd * n_int, ncol = nB)
  design <- rbind(d_ipd, d_int)
  # The points of each cell of positive probability, cell by cell.
  cell_at <- NULL
  if (!is.null(cells)) {
    on <- apply(cells, c(1L, 2L), function(x) any(x != 0))
    cell_at <- which(on, arr.ind = TRUE)
    cell_at <- cell_at[order(cell_at[, 1L], cell_at[, 2L]), , drop = FALSE]
    d_cell <- do.call(rbind, lapply(seq_len(nrow(cell_at)), function(i) {
      matrix(cells[cell_at[i, 1L], cell_at[i, 2L], , ], n_int, nB)
    }))
    design <- rbind(design, d_cell)
  }
  n_rows <- nrow(design)
  # The rows of the cells come last. A logical index: `-seq_len(0)` would take
  # no row where every arm is a joint cohort and there are no patients.
  in_cells <- seq_len(n_rows) > n_ipd + n_agd * n_int

  if (qr) {
    # A thin QR inverts R, so the design needs full column rank; a constant
    # covariate is collinear with the intercept.
    if (n_rows < nB) {
      stop(sprintf(paste0("`qr = TRUE` needs at least as many rows as design ",
                          "columns, but the combined design has %d row(s) and ",
                          "%d column(s). Use `qr = FALSE`."),
                   n_rows, nB), call. = FALSE)
    }
    design_rank <- qr(design)$rank
    if (design_rank < nB) {
      stop(sprintf(paste0("`qr = TRUE` needs a full-rank design, but the ",
                          "combined (intercepts + covariates) design has rank ",
                          "%d of %d columns. A constant or collinear covariate ",
                          "is the usual cause; a constant covariate is exactly ",
                          "collinear with the intercept. Drop it, or use ",
                          "`qr = FALSE`, which does not invert the design."),
                   design_rank, nB), call. = FALSE)
    }
    # The thin QR factorization is unique only up to the signs of its
    # columns; the model does not depend on them, because Stan maps the
    # rotated coefficients back with R_inv.
    qr_decomp <- qr(design)
    scale_factor <- sqrt(n_rows - 1)
    r_mat <- qr.R(qr_decomp) / scale_factor
    if (isTRUE(layout$hierarchical)) {
      # Hierarchical intercepts stay out of the rotation, so that their prior
      # applies to them as they are: R_inv is the identity on the intercepts
      # and the inverse of the slope block of R on the slopes.
      slope <- seq.int(n_mu + 1L, length.out = layout$n_slope_par)
      r_inv <- diag(nB)
      if (length(slope)) {
        r_inv[slope, slope] <- solve(r_mat[slope, slope, drop = FALSE])
      }
      q_mat <- unname(design %*% r_inv)
    } else {
      q_mat <- qr.Q(qr_decomp) * scale_factor
      r_inv <- solve(r_mat)
    }
    xq_ipd <- q_mat[seq_len(n_ipd), , drop = FALSE]
    xq_int_flat <- q_mat[n_ipd + seq_len(n_agd * n_int), , drop = FALSE]
    xq_cell_flat <- q_mat[in_cells, , drop = FALSE]
  } else {
    xq_ipd <- d_ipd
    xq_int_flat <- d_int
    xq_cell_flat <- design[in_cells, , drop = FALSE]
    r_inv <- diag(nB)
  }
  # Reshape the AgD design rows back to [n_agd, n_int, nB] (inverse of the
  # arm-major flatten above) for Stan's `array[n_agd_rows] matrix[n_int, nB]`.
  xq_int <- aperm(array(xq_int_flat, dim = c(n_int, n_agd, nB)), c(2, 1, 3))

  stan_data$qr <- as.integer(qr)
  stan_data$nB <- nB
  stan_data$Xq_ipd <- xq_ipd
  stan_data$Xq_int <- xq_int
  stan_data$R_inv <- r_inv
  if (!is.null(cells)) {
    xq_cell <- array(0, dim(cells))
    for (i in seq_len(nrow(cell_at))) {
      xq_cell[cell_at[i, 1L], cell_at[i, 2L], , ] <-
        unname(xq_cell_flat[(i - 1L) * n_int + seq_len(n_int), , drop = FALSE])
    }
    stan_data$Xq_cell <- xq_cell
  }
  stan_data
}

#' Coefficient layout of a fit, as the Stan program reads it
#'
#' A program with `general_layout` takes any number of intercepts and slope
#' groups, and reports its generated quantities by intercept and population.
#' This writes the layout `.build_layout()` returned in those terms, next to
#' the fields `.mlumr_qr_design()` built. For two-treatment data: intercept 1
#' is the index treatment's and every patient has it, intercept 2 is the
#' comparator's and every AgD row has it; SPFA has one slope group and the
#' relaxed model one per treatment; population 1 is the patients and
#' population 2 the AgD rows; the two reported effects are index against
#' comparator in each population, and the relaxed model reports the index
#' slopes minus the comparator slopes. Their slope priors come from the index
#' and comparator prior fields. For the second shape every slope group takes
#' the `prior_beta` fields, and no effect or slope difference is reported.
#'
#' Length-one fields carry a dimension, because rstan reads a bare length-one
#' vector as a scalar and refuses it for a declared array.
#' @param stan_data The Stan data so far.
#' @param layout An `mlumr_layout` whose row maps have `stan_data$n_ipd` and
#'   `stan_data$n_agd_rows` entries.
#' @param prior_trt,prior_het The priors of hierarchical intercepts, as the
#'   model uses them; not read for other layouts.
#' @noRd
.mlumr_general_layout <- function(stan_data, layout, prior_trt = NULL,
                                  prior_het = NULL) {
  if (length(layout$mu_ipd) != stan_data$n_ipd ||
        length(layout$mu_agd) != stan_data$n_agd_rows) {
    stop("Internal error: the layout and the Stan data have different rows.",
         call. = FALSE)
  }
  # Only the relaxed model of two-treatment data has a comparator prior.
  comparator <- identical(layout$shape, "classic") &&
    identical(layout$model, "relaxed")
  n_cov <- stan_data$n_cov
  n_slope <- layout$n_slope
  slope_field <- function(suffix) {
    index <- stan_data[[paste0("prior_beta_", suffix)]]
    if (comparator) {
      list(index, stan_data[[paste0("prior_beta_comparator_", suffix)]])
    } else {
      rep(list(index), n_slope)
    }
  }
  by_group <- function(suffix) {
    matrix(unlist(slope_field(suffix)), nrow = n_slope, ncol = n_cov,
           byrow = TRUE)
  }
  fields <- .layout_stan_fields(layout)
  rows <- c("n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd")
  priors <- list(
    prior_slope_mean = by_group("mean"),
    prior_slope_sd = by_group("sd"),
    prior_slope_dist = as.array(as.integer(unlist(slope_field("dist")))),
    prior_slope_df = as.array(as.numeric(unlist(slope_field("df"))))
  )
  .check_shared_slope_priors(layout, priors)
  c(stan_data, fields[rows], priors, fields[setdiff(names(fields), rows)],
    .hierarchical_prior_fields(layout, prior_trt, prior_het))
}

#' Stan data fields of the survival layout program
#'
#' Adds what `mlumr_survival.stan` and `mlumr_survival_mspline.stan` read
#' besides the two-treatment survival fields: the layout, as
#' [.mlumr_general_layout()] sends it to the other families, the shape groups,
#' the weight of each AgD arm within its population and, for the flexible
#' baselines, the prediction and RMST bases by shape group
#' ([.survival_group_bases()]). Shape group 1 is the index study's and group
#' `n_strata` the comparator's, so intercept 2 has its own shapes exactly when the
#' two-treatment programs of 0.2.2 gave the comparator its own. Each AgD arm
#' is weighted in its population by its patients
#' ([.survival_arm_sizes()]), so a population of several arms is the mixture
#' of their patients; the programs average a population whose arms weigh
#' the same, one arm among them, with the unweighted functions, so the
#' weight of a lone arm changes nothing they compute. Nothing already in
#' `stan_data` changes.
#' @param stan_data The two-treatment survival Stan data, before tie
#'   aggregation (one row per pseudo-individual); with `agd_count` the
#'   retained rows are expanded by it.
#' @param layout The `mlumr_layout` of the same data.
#' @param groups For data of the second shape, the shape groups of
#'   `.survival_shape_groups()`, whose bases by group the Stan data already
#'   hold; `NULL` for two-treatment data.
#' @param prior_trt,prior_het The priors of hierarchical intercepts, as in
#'   [.mlumr_general_layout()].
#' @noRd
.mlumr_survival_layout <- function(stan_data, layout, groups = NULL,
                                   prior_trt = NULL, prior_het = NULL) {
  out <- .mlumr_general_layout(stan_data, layout, prior_trt, prior_het)
  if (is.null(groups)) {
    out$n_aux_group <- stan_data$n_strata
    out$aux_group_of_mu <- as.array(c(1L, stan_data$n_strata))
  } else {
    out$n_aux_group <- as.integer(groups$n)
    out$aux_group_of_mu <- as.array(groups$of_mu)
  }
  sizes <- .survival_arm_sizes(stan_data, stan_data$n_agd_rows)
  .require_arm_patients(sizes)
  out$agd_row_weight <- as.array(as.numeric(sizes))
  if (!is.null(stan_data$n_scoef) && is.null(groups)) {
    out <- c(out, .survival_group_bases(stan_data))
  }
  out
}

#' Refuse a reconstructed survival arm without pseudo-individuals
#'
#' Its population would have no weights and the covariate center no count
#' for it; both readers of `.survival_arm_sizes()` stop here.
#' @param sizes Integer, the pseudo-individuals of each aggregate arm.
#' @noRd
.require_arm_patients <- function(sizes) {
  if (any(sizes < 1L)) {
    stop(sprintf(paste0(
      "AgD arm(s) %s have no reconstructed pseudo-individuals, so their ",
      "population has no weights. Check the arm labels of the pseudo-IPD."
    ), paste(which(sizes < 1L), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Index/comparator names for the output of a general-layout program
#'
#' Maps the program's variable names (`mu[1]`, `beta[2,1]`, `p_pop[1,2]`,
#' `lor[2]`, ...) to the names a two-treatment fit has always stored
#' (`mu_index`, `beta_comparator[1]`, `p_index_comparator`,
#' `lor_comparator`, `delta_beta[1]`, ...). Names it does not know are
#' returned unchanged.
#' @noRd
.two_treatment_names <- function(x, family, model) {
  arm <- c("index", "comparator")
  swap <- function(x, pattern, make) {
    hit <- regmatches(x, regexec(pattern, x))
    found <- lengths(hit) > 0L
    x[found] <- vapply(hit[found], make, character(1))
    x
  }
  x <- swap(x, "^mu\\[([12])\\]$",
            function(m) paste0("mu_", arm[as.integer(m[2])]))
  x <- if (identical(model, "relaxed")) {
    swap(x, "^beta\\[([12]),([0-9]+)\\]$",
         function(m) sprintf("beta_%s[%s]", arm[as.integer(m[2])], m[3]))
  } else {
    swap(x, "^beta\\[1,([0-9]+)\\]$", function(m) sprintf("beta[%s]", m[2]))
  }
  x <- swap(x, "^delta_beta\\[1,([0-9]+)\\]$",
            function(m) sprintf("delta_beta[%s]", m[2]))
  # The negative binomial dispersion and size: one value each, declared as
  # vectors only so that the Poisson model can leave them empty.
  x <- swap(x, "^(inv_sqrt_phi|phi)\\[1\\]$", function(m) m[2])
  # Estimand [intercept, population] becomes <stem>_<treatment>_<population>.
  stems <- get_family_config(family)$program_estimands
  for (stem in names(stems)) {
    x <- swap(x, sprintf("^%s\\[([12]),([12])\\]$", stem), function(m) {
      paste(stems[[stem]], arm[as.integer(m[2])], arm[as.integer(m[3])],
            sep = "_")
    })
  }
  for (effect in .two_treatment_effects(family)) {
    x <- swap(x, sprintf("^%s\\[([12])\\]$", effect),
              function(m) paste0(effect, "_", arm[as.integer(m[2])]))
  }
  if (identical(family, "survival")) x <- .two_treatment_survival_names(x)
  x
}

#' Program variable that holds a two-treatment variable
#'
#' The inverse of `.two_treatment_names()` for whole variables: `mu` for
#' `mu_index`, `beta` for `beta_comparator`, `p_pop` for
#' `p_index_comparator`, `lor` for `lor_index`. Other names are returned
#' unchanged.
#' @noRd
.two_treatment_native <- function(x, family) {
  arm <- "(index|comparator)"
  x <- sub(sprintf("^(mu|beta)_%s$", arm), "\\1", x)
  stems <- get_family_config(family)$program_estimands
  for (native in names(stems)) {
    x <- sub(sprintf("^%s_%s_%s$", stems[[native]], arm, arm), native, x)
  }
  for (effect in .two_treatment_effects(family)) {
    x <- sub(sprintf("^%s_%s$", effect, arm), effect, x)
  }
  if (identical(family, "survival")) x <- .two_treatment_survival_native(x)
  x
}

# Whether rstan would apply `pars` as a selection. Keeping variables, it reads
# an empty vector or one with a missing value, such as its default `NA`, as
# every variable. Leaving variables out, it ignores missing values next to
# names, and a lone `NA` leaves out everything, which needs no translation.
.is_pars_selection <- function(pars, include = TRUE) {
  if (isFALSE(include)) return(any(!is.na(pars)))
  length(pars) > 0L && !anyNA(pars)
}

#' rstan's `pars` and `include`, in the program's variable names
#'
#' To keep variables, the sampler stores every program variable that holds
#' one of them. To leave variables out, it leaves out only those the selection
#' names whole, since one treatment's intercept is part of `mu`.
#' `.two_treatment_stored()` then applies the selection as the caller wrote
#' it.
#' @noRd
.two_treatment_pars <- function(dots, family) {
  native <- .two_treatment_native(dots[["pars"]], family)
  if (isFALSE(dots[["include"]])) {
    whole <- dots[["pars"]][which(native == dots[["pars"]])]
    if (length(whole)) {
      dots$pars <- whole
    } else {
      dots$pars <- dots$include <- NULL
    }
  } else {
    dots$pars <- unique(native)
  }
  dots
}

#' Stored variables a `pars` selection keeps, in stored order
#'
#' `x` holds the stored names; a selection may name a variable as a fit
#' stores it or as the program does. Returns positions in `x`. rstan stores
#' kept variables in the order the selection gives them, with `lp__` after
#' them, and leaves the order alone when the selection names what to drop.
#' @noRd
.two_treatment_stored <- function(x, selection, family) {
  base <- sub("\\[.*$", "", x)
  rank <- pmin(match(base, selection$pars),
               match(.two_treatment_native(base, family), selection$pars),
               na.rm = TRUE)
  if (!selection$include) return(which(is.na(rank)))
  rank[is.na(rank) & base == "lp__"] <- Inf
  keep <- which(!is.na(rank))
  keep[order(rank[keep])]
}

#' Marginal effects a general-layout program reports, by variable stem
#'
#' `lor`, `rd` and `rr` for a binary outcome; `delta` for the others.
#' @noRd
.two_treatment_effects <- function(family) {
  vars <- unlist(get_family_config(family)$marginal_effect_vars)
  unique(sub("_(index|comparator)$", "", vars))
}

#' Stored order of a two-treatment fit's variables
#'
#' The program reports its output grouped by kind (all intercepts, all slope
#' groups, each estimand as a matrix), while a two-treatment fit has always
#' listed the index slopes before the comparator slopes, the effects before
#' the predictions on the response scale, and after those, population by
#' population, the predictions on every other scale (each log probability
#' next to the log of its complement). Returns the permutation that restores
#' that order. Names it
#' does not know, such as `lp__` (last under rstan, first under CmdStan),
#' keep their positions.
#' @noRd
.two_treatment_order <- function(x, family) {
  if (identical(family, "survival")) return(.two_treatment_survival_order(x))
  stems <- unname(get_family_config(family)$program_estimands)
  # <treatment>_<population>, index population first.
  cell <- c("index_index", "comparator_index", "index_comparator",
            "comparator_comparator")
  known <- c(
    "beta_tilde", "sigma", "inv_sqrt_phi", "allbeta", "mu_index",
    "mu_comparator", "beta", "beta_index", "beta_comparator",
    # The IPD linear predictor, as each family's program calls it, and the
    # negative binomial size after it.
    "eta_ipd", "theta_ipd", "log_lambda_ipd", "phi",
    paste0(rep(.two_treatment_effects(family), each = 2L),
           c("_index", "_comparator")),
    paste0(stems[1L], "_", cell),
    paste0(stems[-1L], "_", rep(cell, each = length(stems) - 1L)),
    "delta_beta", "log_lik_ipd", "log_lik_agd"
  )
  rank <- match(sub("\\[.*$", "", x), known)
  perm <- seq_along(x)
  slots <- which(!is.na(rank))
  # order() is stable, so the elements of a vector keep their sequence.
  perm[slots] <- slots[order(rank[slots])]
  perm
}

#' Rank of the AgD comparator covariate design
#'
#' The relaxed model's `mu_comparator` and `beta_comparator` are informed only
#' by the AgD likelihood, which contributes one term per AgD row evaluated at
#' that row's integration grid. The number of comparator parameters those terms
#' can separate is therefore the rank of the per-row mean covariate profiles
#' augmented with an intercept column, not the number of rows: rows that repeat
#' the same covariate summaries add likelihood terms but no new direction.
#'
#' Uses the declared aggregate covariate means, which define the identity-link
#' design exactly and do not vary with integration resolution.
#'
#' @param data An `mlumr_data` object with integration points.
#' @return Integer rank, at least 1.
#' @noRd
.agd_covariate_rank <- function(data) {
  covs <- data$covariates
  ipd_cov <- data$ipd$data[, covs, drop = FALSE]
  ref_sd <- apply(as.matrix(ipd_cov), 2L, stats::sd)
  .profile_rank(.agd_mean_profiles(data), ref_sd)
}

#' Numerical rank of the aggregate mean profiles
#'
#' The companion to [.agd_covariate_rank()] that answers the different question
#' of whether the directions exist at all, rather than whether they are spread
#' widely enough to be informative in practice.
#' @param data An `mlumr_data` object.
#' @return Integer rank including the intercept.
#' @noRd
.agd_covariate_numeric_rank <- function(data) {
  covs <- data$covariates
  ipd_cov <- data$ipd$data[, covs, drop = FALSE]
  ref_sd <- apply(as.matrix(ipd_cov), 2L, stats::sd)
  .profile_numeric_rank(.agd_mean_profiles(data), ref_sd)
}

#' Map `aux_by` onto the number of baseline strata of two-treatment data
#'
#' `".study"` (and `NULL`, as in multinma) means one baseline per study, 2;
#' `"none"` means one shared baseline, 1. `".trt"`, one baseline per
#' treatment, is the same two strata for two-treatment data, whose two
#' studies each hold one treatment.
#' @param aux_by `NULL`, `".study"`, `".trt"` or `"none"`.
#' @return Integer number of baseline strata (1 or 2).
#' @noRd
.resolve_aux_strata <- function(aux_by) {
  if (is.null(aux_by)) return(2L)
  if (!is.character(aux_by) || length(aux_by) != 1L) {
    stop("`aux_by` must be NULL or \".study\" (a baseline per study), ",
         "\".trt\" (a baseline per treatment), or \"none\" (one shared ",
         "baseline).", call. = FALSE)
  }
  if (aux_by %in% c(".study", ".trt")) return(2L)
  if (identical(aux_by, "none")) return(1L)
  stop("`aux_by` must be NULL or \".study\" (a baseline per study, the ",
       "default, as in multinma), \".trt\" (a baseline per treatment), or ",
       "\"none\" (one shared baseline). Got \"", aux_by, "\".", call. = FALSE)
}

#' Shape groups of a survival fit
#'
#' The baseline shape (the parametric shapes, or the spline coefficients) of
#' each intercept comes from its shape group: one group under
#' `aux_by = "none"`, the study of the intercept under `".study"`, its
#' treatment under `".trt"`. Two-treatment data have the groups of
#' `.resolve_aux_strata()`: intercept 1 (the index treatment) in group 1 and
#' intercept 2 in group `n_strata`. For data of the second shape the groups
#' are numbered in the order of the studies or treatments tables. The group
#' must be a function of the intercept; `.validate_survival_studies()`
#' refuses a layout where it is not.
#' @param data An `mlumr_data` object.
#' @param layout Its `mlumr_layout`.
#' @param aux_by The `aux_by` of [mlumr()].
#' @return A list: `n` (groups), `of_mu` (integer, the group of each
#'   intercept), `of_arm` (integer, the group of each arm of the layout's
#'   arms table), `label` (one per group) and `kind` (`"study"`,
#'   `"treatment"`, `"shared"`, or `"classic"` for two-treatment data).
#' @noRd
.survival_shape_groups <- function(data, layout, aux_by) {
  n_strata <- .resolve_aux_strata(aux_by)
  if (!.is_network_data(data)) {
    return(list(n = n_strata, of_mu = c(1L, n_strata),
                of_arm = c(1L, n_strata),
                label = c("index", "comparator")[seq_len(n_strata)],
                kind = "classic"))
  }
  arms <- data$arms
  aux_by <- aux_by %||% ".study"
  if (identical(aux_by, "none")) {
    of_arm <- rep(1L, nrow(arms))
    label <- "shared"
    kind <- "shared"
  } else if (identical(aux_by, ".trt")) {
    of_arm <- as.integer(arms$trt)
    label <- data$treatments$treatment
    kind <- "treatment"
  } else {
    of_arm <- match(arms$study, data$studies$study)
    label <- data$studies$study
    kind <- "study"
  }
  # The intercept of each arm: the arm's own, or its treatment's.
  mu_of_arm <- if (layout$intercepts == "treatment") arms$trt else arms$arm
  of_mu <- of_arm[match(seq_len(layout$n_mu), mu_of_arm)]
  list(n = length(label), of_mu = as.integer(of_mu), of_arm = of_arm,
       label = label, kind = kind)
}

#' Validate the study contract of the survival models
#'
#' Two-treatment data: under `aux_by = ".study"` (or `".trt"`) each source
#' holds one study, since each source gets a baseline of its own. Data of the
#' second shape: each arm takes the shape group of its intercept, so the
#' groups of the arms that share an intercept must agree, which fails only
#' when treatment intercepts pool the studies of a treatment under
#' `aux_by = ".study"`.
#' @param data An `mlumr_data` object.
#' @param aux_by The `aux_by` of [mlumr()].
#' @param layout Its `mlumr_layout`; needed for data of the second shape.
#' @noRd
.validate_survival_studies <- function(data, aux_by, layout = NULL) {
  if (.is_network_data(data)) {
    groups <- .survival_shape_groups(data, layout, aux_by)
    mu_of_arm <- if (layout$intercepts == "treatment") {
      data$arms$trt
    } else {
      data$arms$arm
    }
    if (any(groups$of_arm != groups$of_mu[mu_of_arm])) {
      stop("`intercepts = \"treatment\"` pools a treatment's studies into ",
           "one intercept, so its baseline shape cannot differ by study. Use ",
           "`aux_by = \".trt\"` or `\"none\"`.", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  # A source's studies share its treatment, so a baseline per treatment
  # needs no single study.
  if (isTRUE(aux_by %in% c("none", ".trt"))) return(invisible(TRUE))
  ipd_studies <- unique(as.character(data$ipd$data[[".study"]]))
  agd_studies <- unique(as.character(data$agd$pseudo_ipd[[".study"]]))
  if (length(ipd_studies) != 1L || length(agd_studies) != 1L) {
    stop(
      "Survival fits with the default `aux_by = \".study\"` require exactly ",
      "one index study and one comparator study: that setting gives each ",
      "source a baseline of its own, which cannot represent several studies ",
      "within a source. Use `aux_by = \"none\"` only if complete baseline ",
      "pooling across those studies is scientifically intended.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Augment the Stan data list with survival-specific arrays
#'
#' @param stan_data The partially built Stan data list to add to.
#' @param data The combined `mlumr_data` object holding the IPD and pseudo-IPD.
#' @param surv_info Distribution metadata from `.survival_distribution_info()`.
#' @param pred_times Prediction grid, or `NULL` for the default grid.
#' @param n_knots Number of internal knots for a flexible baseline.
#' @param knots Explicit [make_knots()] result, or `NULL` to derive them.
#' @param rmst_horizon RMST restriction time, or `NULL` for the default.
#' @param n_rmst_grid Number of RMST integration points.
#' @param prior_aux Prior on the parametric auxiliary shape parameters.
#' @param prior_aux2 Prior on the second generalized-gamma auxiliary parameter,
#'   or `NULL` to reuse `prior_aux`.
#' @param prior_smooth Prior on the flexible-baseline smoothing SD.
#' @param n_strata Number of baseline strata (1 or 2), from `.resolve_aux_strata()`.
#' @param groups For data of the second shape, the shape groups of
#'   `.survival_shape_groups()`; `NULL` for two-treatment data.
#' @param layout For data of the second shape, the `mlumr_layout`.
#' @param shared_knots `TRUE` under shape regression: a flexible baseline
#'   then places one set of knots over every row, whatever the shape groups.
#' @return `stan_data` with the survival arrays, bases and grids added.
#' @noRd
.build_stan_data_survival <- function(stan_data, data, surv_info, pred_times,
                                      n_knots, knots = NULL, rmst_horizon,
                                      n_rmst_grid = 100L,
                                      prior_aux, prior_aux2 = NULL,
                                      prior_smooth, n_strata = 1L,
                                      groups = NULL, layout = NULL,
                                      shared_knots = FALSE) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  arm_summary <- data$agd$data
  # 1 = one baseline shared by both studies; 2 = one per study (see `aux_by`).
  # Data of the second shape send their shape groups instead.
  if (is.null(groups)) stan_data$n_strata <- as.integer(n_strata)

  # IPD survival arrays (index treatment)
  stan_data$ipd_time <- as.numeric(ipd[[".time"]])
  stan_data$ipd_start_time <- as.numeric(ipd[[".start_time"]])
  stan_data$ipd_delay_time <- as.numeric(ipd[[".delay_time"]])
  stan_data$ipd_status <- as.integer(ipd[[".status"]])

  # Comparator pseudo-IPD arrays + map each pseudo-individual to its arm
  stan_data$n_agd <- nrow(pseudo)
  stan_data$agd_time <- as.numeric(pseudo[[".time"]])
  stan_data$agd_start_time <- as.numeric(pseudo[[".start_time"]])
  stan_data$agd_delay_time <- as.numeric(pseudo[[".delay_time"]])
  stan_data$agd_status <- as.integer(pseudo[[".status"]])
  stan_data$agd_arm <- as.integer(match(pseudo[[".arm"]],
                                        arm_summary[[".arm"]]))

  # Prediction + RMST grids (avoid t = 0 for the hazard-bearing pred grid).
  # Sort + unique so curve/median interpolation sees an increasing grid.
  max_time <- max(c(ipd[[".time"]], pseudo[[".time"]]))
  if (is.null(pred_times)) {
    pred_times <- seq(max_time / 50, max_time, length.out = 50)
  }
  pred_times <- sort(unique(as.numeric(pred_times)))
  stan_data$n_pred_times <- length(pred_times)
  stan_data$pred_times <- pred_times
  if (!is.null(groups)) {
    return(.survival_stan_data_by_group(
      stan_data, data, surv_info, pred_times, n_knots, knots, rmst_horizon,
      n_rmst_grid, prior_aux, prior_aux2, prior_smooth, groups, layout,
      shared_knots
    ))
  }

  # The horizon is part of the estimand, so one rule for every baseline: the
  # follow-up both studies observed, so the default never extrapolates
  # either one.
  followup <- c(index = max(ipd[[".time"]]),
                comparator = max(pseudo[[".time"]]))
  horizon <- rmst_horizon %||% min(followup)
  horizon_warned <- .warn_rmst_extrapolation(horizon, followup,
                                             shared = n_strata == 1L)
  # RMST is the trapezoidal integral of the survival curve on this grid.
  rmst_grid <- seq(0, horizon, length.out = n_rmst_grid)
  stan_data$n_rmst_grid <- length(rmst_grid)
  stan_data$rmst_grid_times <- rmst_grid

  if (surv_info$kind == "parametric") {
    stan_data <- .survival_aux_prior_fields(stan_data, surv_info, prior_aux,
                                            prior_aux2)
  } else {
    # One basis per stratum over its own observed support (multinma's
    # `type = "quantile"`): a pooled basis leaves the shorter study columns it
    # never observes, along which the intercept and the simplex trade off
    # with the likelihood flat.
    degree <- surv_info$mspline_degree
    if (n_strata > 1L && shared_knots) {
      # Shape regression: one set of knots for both studies, so that a
      # coefficient means the same basis function in each.
      spec_idx <- spec_cmp <- .shared_basis(data, ipd, pseudo, knots,
                                            n_knots, degree, parts = list())
      .warn_group_baselines(
        list(spec_idx, spec_cmp),
        list(list(index = ipd), list(comparator = pseudo)),
        c("the index study", "the comparator study")
      )
    } else if (n_strata > 1L) {
      if (is.null(knots)) {
        specs <- .matched_per_study_bases(ipd, pseudo, n_knots, degree)
        spec_idx <- specs$index
        spec_cmp <- specs$comparator
      } else {
        specs <- .user_per_study_bases(knots, ipd, pseudo, degree)
        spec_idx <- specs$index
        spec_cmp <- specs$comparator
        if (spec_idx$n_scoef != spec_cmp$n_scoef) {
          stop("The index and comparator knot specifications must produce ",
               "the same number of spline coefficients.", call. = FALSE)
        }
      }
    } else {
      spec_idx <- spec_cmp <- .shared_basis(data, ipd, pseudo, knots,
                                            n_knots, degree)
    }
    spec <- spec_idx
    if (spec$n_scoef < 2L) {
      # Reachable only at degree 0 with no internal knot: one constant hazard
      # and no increments to smooth.
      stop("Baseline basis has < 2 coefficients, so the random-walk smoothing ",
           "prior has no increments to smooth. A degree-", spec$degree,
           " basis needs at least one internal knot for that; use ",
           "`n_knots >= 1`, or `distribution = \"exponential\"` if a single ",
           "constant hazard is what you want. Got n_scoef = ", spec$n_scoef,
           ".", call. = FALSE)
    }
    # The baseline is a constant hazard past the upper boundary knot. Where
    # the prediction times end within a horizon whose warning already
    # named every arm they extrapolate, that warning is the one statement.
    upper <- min(spec_idx$boundary[2], spec_cmp$boundary[2])
    past <- c(spec_idx$boundary[2], spec_cmp$boundary[2]) < max(pred_times)
    covered <- max(pred_times) <= horizon && all(horizon_warned[past])
    if (any(past) && !covered) {
      which_arm <- if (n_strata > 1L && spec_cmp$boundary[2] < spec_idx$boundary[2]) {
        "the comparator study's baseline (its follow-up is the shorter one)"
      } else if (n_strata > 1L && spec_idx$boundary[2] < spec_cmp$boundary[2]) {
        "the index study's baseline (its follow-up is the shorter one)"
      } else {
        "the M-spline baseline"
      }
      warning("Flexible-baseline prediction times extend beyond the ",
              "largest time that study observed (",
              format(upper, digits = 4L), "); ", which_arm,
              " is extrapolated as constant there, so extrapolated estimates ",
              "are unreliable. Reduce `pred_times`.",
              call. = FALSE)
    }
    stan_data$n_scoef <- spec$n_scoef
    # Each likelihood block uses its own stratum's basis; the prediction and
    # RMST grids are evaluated on both.
    stan_data$b_ipd <- .eval_basis(spec_idx, ipd[[".time"]], integral = FALSE)
    stan_data$ib_ipd <- .eval_basis(spec_idx, ipd[[".time"]], integral = TRUE)
    stan_data$ib_ipd_start <- .eval_basis(spec_idx, ipd[[".start_time"]],
                                          integral = TRUE)
    stan_data$ib_ipd_delay <- .eval_basis(spec_idx, ipd[[".delay_time"]],
                                          integral = TRUE)
    stan_data$b_agd <- .eval_basis(spec_cmp, pseudo[[".time"]],
                                   integral = FALSE)
    stan_data$ib_agd <- .eval_basis(spec_cmp, pseudo[[".time"]],
                                    integral = TRUE)
    stan_data$ib_agd_start <- .eval_basis(spec_cmp, pseudo[[".start_time"]],
                                          integral = TRUE)
    stan_data$ib_agd_delay <- .eval_basis(spec_cmp, pseudo[[".delay_time"]],
                                          integral = TRUE)
    stan_data$pred_basis <- .eval_basis(spec_idx, pred_times, integral = FALSE)
    stan_data$pred_ibasis <- .eval_basis(spec_idx, pred_times, integral = TRUE)
    stan_data$rmst_ibasis <- .eval_basis(spec_idx, rmst_grid, integral = TRUE)
    stan_data$pred_basis_cmp <- .eval_basis(spec_cmp, pred_times, integral = FALSE)
    stan_data$pred_ibasis_cmp <- .eval_basis(spec_cmp, pred_times, integral = TRUE)
    stan_data$rmst_ibasis_cmp <- .eval_basis(spec_cmp, rmst_grid, integral = TRUE)
    # Per stratum, since the constant-hazard centering and RW1 weights are
    # properties of a basis.
    stan_data$lscoef_prior_mean <- cbind(.mspline_constant_hazard(spec_idx),
                                         .mspline_constant_hazard(spec_cmp))[, seq_len(n_strata),
                                                                             drop = FALSE]
    stan_data$lscoef_weights <- cbind(.rw1_prior_weights(spec_idx),
                                      .rw1_prior_weights(spec_cmp))[, seq_len(n_strata),
                                                                    drop = FALSE]
    smooth_fields <- stan_prior_fields(prior_smooth)
    stan_data$prior_sigma_smooth_location <- smooth_fields$mean
    stan_data$prior_sigma_smooth_scale <- smooth_fields$sd
    stan_data$prior_sigma_smooth_dist <- smooth_fields$dist
    stan_data$prior_sigma_smooth_df <- smooth_fields$df
  }
  stan_data
}

#' Prior fields of the parametric shapes
#' @noRd
.survival_aux_prior_fields <- function(stan_data, surv_info, prior_aux,
                                       prior_aux2) {
  stan_data$dist <- surv_info$dist_code
  aux_fields <- stan_prior_fields(prior_aux)
  stan_data$prior_aux_location <- aux_fields$mean
  stan_data$prior_aux_scale <- aux_fields$sd
  stan_data$prior_aux_dist <- aux_fields$dist
  stan_data$prior_aux_df <- aux_fields$df
  # The second generalized-gamma auxiliary has its own four slots.
  aux2_fields <- stan_prior_fields(prior_aux2 %||% prior_aux)
  stan_data$prior_aux2_location <- aux2_fields$mean
  stan_data$prior_aux2_scale <- aux2_fields$sd
  stan_data$prior_aux2_dist <- aux2_fields$dist
  stan_data$prior_aux2_df <- aux2_fields$df
  stan_data
}

#' Shape groups in words, for messages
#' @noRd
.shape_group_words <- function(groups, g = seq_len(groups$n)) {
  switch(groups$kind,
         study = paste("study", groups$label[g]),
         treatment = paste("treatment", groups$label[g]),
         rep("the shared baseline", length(g)))
}

#' The survival rows of data of the second shape, by shape group and by
#' intercept
#'
#' Patient-level rows, then the reconstructed patients, as
#' `.survival_stan_data_by_group()` sends them. Read by it and by
#' [make_knots()], so that both place knots on the same rows.
#' @param groups `.survival_shape_groups()` of the layout.
#' @return A list: `parts` (the rows of each shape group, named by its
#'   label) and `by_mu` (the rows of each intercept, named by
#'   `.layout_mu_labels()`).
#' @noRd
.survival_group_rows <- function(data, layout, groups) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  cols <- c(".time", ".start_time", ".delay_time", ".status")
  agd_arm <- match(pseudo[[".arm"]], data$agd$data[[".arm"]])
  rows <- rbind(ipd[cols], pseudo[cols])
  g_rows <- c(groups$of_mu[layout$mu_ipd],
              groups$of_mu[layout$mu_agd][agd_arm])
  parts <- split(rows, factor(g_rows, levels = seq_len(groups$n)))
  names(parts) <- groups$label
  mu_rows <- c(layout$mu_ipd, layout$mu_agd[agd_arm])
  by_mu <- split(rows, factor(mu_rows, levels = seq_len(layout$n_mu)))
  names(by_mu) <- .layout_mu_labels(layout)
  list(parts = parts, by_mu = by_mu)
}

#' The flexible bases of data of the second shape
#'
#' One basis shared by every arm, whose intercepts must overlap on some
#' column under one baseline, or one per shape group: matched knots, or the
#' knots given. Stops when the basis has fewer than two coefficients. Read by
#' `.survival_stan_data_by_group()` and [make_knots()].
#' @param rows `.survival_group_rows()`.
#' @param shared_knots `TRUE` under shape regression: every shape group
#'   takes the one set of knots over every row, as with one group.
#' @return A list of basis specs, one per shape group.
#' @noRd
.survival_group_basis_specs <- function(data, groups, rows, n_knots,
                                        knots, degree, shared_knots = FALSE) {
  specs <- if (groups$n == 1L || shared_knots) {
    # One baseline, whose intercepts must overlap on some column, or under
    # shape regression one set of knots for the baselines of every group.
    rep(list(.shared_basis(data, data$ipd$data, data$agd$pseudo_ipd, knots,
                           n_knots, degree,
                           parts = if (groups$n == 1L) rows$by_mu else list())),
        groups$n)
  } else if (is.null(knots)) {
    .matched_group_bases(rows$parts, n_knots, degree,
                         .shape_group_words(groups))
  } else {
    .user_group_bases(knots, rows$parts, degree)
  }
  n_scoef <- specs[[1L]]$n_scoef
  if (n_scoef < 2L) {
    stop("Baseline basis has < 2 coefficients, so the random-walk smoothing ",
         "prior has no increments to smooth. A degree-", specs[[1L]]$degree,
         " basis needs at least one internal knot for that; use ",
         "`n_knots >= 1`, or `distribution = \"exponential\"` if a single ",
         "constant hazard is what you want. Got n_scoef = ", n_scoef, ".",
         call. = FALSE)
  }
  specs
}

#' The survival grids and baselines of data of the second shape
#'
#' The second half of `.build_stan_data_survival()` for data of the second
#' shape, where each intercept takes the baseline of its shape group
#' (`.survival_shape_groups()`). The rows of a group are the patients and
#' pseudo-individuals of its intercepts.
#'
#' * RMST horizon: by default the smallest, over the study arms (each arm
#'   of a patient-level study and each reconstructed curve), of the arm's
#'   largest time (censored or not), from [.survival_arm_followup()]. It is
#'   the same under every `intercepts` and `aux_by`, so it is part of the
#'   estimand rather than of the model, and no arm's data are passed by it.
#'   A horizon past an arm's largest time warns, naming the arm and whether
#'   the shape group its curve reads has rows past the horizon.
#' * Flexible baselines: under `".study"` and `".trt"` each group gets knots
#'   on its own rows' times (a treatment's over its studies' pooled times),
#'   with one number of coefficients for every group; under `"none"` one set
#'   of knots over every row. Each row's bases are evaluated on its group's
#'   knots, and the prediction and RMST grids on every group's. Under shape
#'   regression (`shared_knots`) every group takes the one set of knots.
#' @inheritParams .build_stan_data_survival
#' @noRd
.survival_stan_data_by_group <- function(stan_data, data, surv_info,
                                         pred_times, n_knots, knots,
                                         rmst_horizon, n_rmst_grid, prior_aux,
                                         prior_aux2, prior_smooth, groups,
                                         layout, shared_knots = FALSE) {
  split_rows <- .survival_group_rows(data, layout, groups)
  parts <- split_rows$parts
  words <- .shape_group_words(groups)

  followup <- vapply(parts, function(p) max(p[[".time"]]), numeric(1))
  followup_arm <- .survival_arm_followup(data)
  mu_of_arm <- integer(length(followup_arm))
  mu_of_arm[c(layout$arm_ipd, layout$arm_agd)] <- c(layout$mu_ipd,
                                                    layout$mu_agd)
  group_of_arm <- groups$of_mu[mu_of_arm]
  horizon <- rmst_horizon %||% min(followup_arm)
  .warn_rmst_extrapolation(
    horizon, followup_arm, shared = FALSE,
    groups = list(followup = followup[group_of_arm],
                  words = words[group_of_arm],
                  flexible = surv_info$kind != "parametric")
  )
  # A group whose rows all end before the horizon; each of its arms was
  # named above as extrapolating the group's baseline.
  horizon_warned <- followup < horizon
  rmst_grid <- seq(0, horizon, length.out = n_rmst_grid)
  stan_data$n_rmst_grid <- length(rmst_grid)
  stan_data$rmst_grid_times <- rmst_grid

  if (surv_info$kind == "parametric") {
    return(.survival_aux_prior_fields(stan_data, surv_info, prior_aux,
                                      prior_aux2))
  }
  specs <- .survival_group_basis_specs(data, groups, split_rows, n_knots,
                                       knots, surv_info$mspline_degree,
                                       shared_knots = shared_knots)
  if (groups$n > 1L) {
    .warn_group_baselines(
      specs,
      split(split_rows$by_mu, factor(groups$of_mu, levels = seq_len(groups$n))),
      words
    )
  }
  n_scoef <- specs[[1L]]$n_scoef
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  g_ipd <- groups$of_mu[layout$mu_ipd]
  g_agd <- groups$of_mu[layout$mu_agd][stan_data$agd_arm]
  upper <- vapply(specs, function(s) s$boundary[2], numeric(1))
  past <- upper < max(pred_times)
  covered <- max(pred_times) <= horizon && all(horizon_warned[past])
  if (any(past) && !covered) {
    warning("Flexible-baseline prediction times extend beyond the largest ",
            "time observed by ",
            paste(sprintf("%s (%s)", words[past],
                          format(upper[past], digits = 4L)), collapse = ", "),
            "; each such baseline is extrapolated as constant there, so ",
            "extrapolated estimates are unreliable. Reduce `pred_times`.",
            call. = FALSE)
  }
  stan_data$n_scoef <- n_scoef
  on_rows <- function(times, group, integral) {
    out <- matrix(0, length(times), n_scoef)
    for (g in unique(group)) {
      out[group == g, ] <- .eval_basis(specs[[g]], as.numeric(times[group == g]),
                                       integral = integral)
    }
    out
  }
  for (src in c("ipd", "agd")) {
    d <- if (src == "ipd") ipd else pseudo
    g <- if (src == "ipd") g_ipd else g_agd
    stan_data[[paste0("b_", src)]] <- on_rows(d[[".time"]], g, FALSE)
    stan_data[[paste0("ib_", src)]] <- on_rows(d[[".time"]], g, TRUE)
    stan_data[[paste0("ib_", src, "_start")]] <-
      on_rows(d[[".start_time"]], g, TRUE)
    stan_data[[paste0("ib_", src, "_delay")]] <-
      on_rows(d[[".delay_time"]], g, TRUE)
  }
  on_grid <- function(times, integral) {
    out <- array(0, c(groups$n, length(times), n_scoef))
    for (g in seq_len(groups$n)) {
      out[g, , ] <- .eval_basis(specs[[g]], as.numeric(times),
                                integral = integral)
    }
    out
  }
  stan_data$pred_basis_group <- on_grid(pred_times, FALSE)
  stan_data$pred_ibasis_group <- on_grid(pred_times, TRUE)
  stan_data$rmst_ibasis_group <- on_grid(rmst_grid, TRUE)
  by_group <- function(f) {
    matrix(unlist(lapply(specs, f)), n_scoef - 1L, groups$n)
  }
  stan_data$lscoef_prior_mean <- by_group(.mspline_constant_hazard)
  stan_data$lscoef_weights <- by_group(.rw1_prior_weights)
  smooth_fields <- stan_prior_fields(prior_smooth)
  stan_data$prior_sigma_smooth_location <- smooth_fields$mean
  stan_data$prior_sigma_smooth_scale <- smooth_fields$sd
  stan_data$prior_sigma_smooth_dist <- smooth_fields$dist
  stan_data$prior_sigma_smooth_df <- smooth_fields$df
  stan_data
}

#' The largest observed time of each study arm of survival data
#'
#' Each arm of a patient-level study and each reconstructed curve, censored
#' or not, in the order of `data$arms`: the RMST horizon of [mlumr()] and of
#' [naive()] and [stc()] is by default the smallest of them.
#' @param data Survival data of the second shape.
#' @return A numeric vector named `"study (treatment)"`.
#' @noRd
.survival_arm_followup <- function(data) {
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  time <- c(ipd[[".time"]], pseudo[[".time"]])
  arm <- as.integer(c(ipd[[".arm"]], pseudo[[".arm"]]))
  arms <- data$arms
  stats::setNames(vapply(arms$arm, function(a) max(time[arm == a]),
                         numeric(1)),
                  sprintf("%s (%s)", arms$study, arms$treatment))
}

#' Labels of a layout's intercepts: `"study (treatment)"`, or the treatment
#' @noRd
.layout_mu_labels <- function(layout) {
  mu <- layout$mu
  ifelse(is.na(mu$study), mu$treatment,
         sprintf("%s (%s)", mu$study, mu$treatment))
}


#' Warn that an RMST horizon extrapolates an arm past its follow-up
#'
#' One check for [mlumr()] and [stc()], every baseline alike, on the horizon
#' the call resolved to. Each arm is extrapolated past its own follow-up,
#' whether its baseline is its own or shared: a shared one carries the
#' longer arm's tail to the shorter through the fitted relationship between
#' the arms, which the data of the shorter arm never test. The default, the
#' shorter follow-up, never warns.
#' @param horizon The resolved RMST horizon.
#' @param followup The largest observed time of each arm, censored or not,
#'   named `index` and `comparator`.
#' @param shared Whether the arms share one baseline.
#' @param groups For data of the second shape: `followup` then holds the
#'   largest time of each study arm, named by its label, and `groups` a list
#'   of the shape group the arm's curve reads, in words (`words`), that
#'   group's largest time (`followup`) and whether the baseline is flexible
#'   (`flexible`). The warning names each study arm the horizon passes and
#'   says whether its curve beyond its own data is read from a baseline other
#'   studies inform or extrapolates the baseline past every row of its group.
#' @return Whether the warning named each arm, invisibly, as a logical vector
#'   in the order of `followup`.
#' @noRd
.warn_rmst_extrapolation <- function(horizon, followup, shared,
                                     groups = NULL) {
  short <- followup < horizon
  if (!any(short)) return(invisible(short))
  lead <- sprintf("`rmst_horizon` = %.4g is beyond the follow-up of ", horizon)
  msg <- if (!is.null(groups)) {
    past <- if (groups$flexible) "the data and knots" else "the data"
    why <- ifelse(
      groups$followup >= horizon,
      sprintf(paste0("%s has rows past the horizon, so beyond its own data ",
                     "the curve is read from a baseline that other studies ",
                     "inform"), groups$words),
      sprintf(paste0("%s has no rows past the horizon, so its baseline is ",
                     "extrapolated past %s of the group"), groups$words, past)
    )
    items <- sprintf("%s (%.4g): %s", names(followup), followup, why)
    paste0(lead, "these study arms. ", paste(items[short], collapse = "; "),
           ".")
  } else if (all(short)) {
    sprintf(paste0("%sboth arms (index %.4g, comparator %.4g), so both ",
                   "curves extrapolate the fitted survival past the data."),
            lead, followup[["index"]], followup[["comparator"]])
  } else {
    arm <- names(followup)[short]
    paste0(
      sprintf(paste0("%sthe %s arm (%.4g), so the RMST extrapolates the %s ",
                     "curve past its data."), lead, arm, followup[[arm]], arm),
      if (shared) {
        sprintf(paste0(" Through the shared baseline and the fitted ",
                       "relationship between the arms, the %s arm borrows ",
                       "its tail from the %s arm."),
                arm, names(followup)[!short])
      }
    )
  }
  # Classed, so a call that refits with one horizon reports it once.
  warning(warningCondition(msg, class = "mlumr_rmst_extrapolation"))
  invisible(short)
}


#' Validate user-supplied flexible-baseline knots
#' @noRd
.validate_user_knots <- function(knots, max_time, label) {
  if (!is.list(knots) ||
        !all(c("internal", "boundary") %in% names(knots))) {
    stop("The ", label, " knot specification must contain `internal` and ",
         "`boundary`.", call. = FALSE)
  }
  internal <- knots$internal
  boundary <- knots$boundary
  valid_internal <- is.numeric(internal) && all(is.finite(internal)) &&
    (length(internal) < 2L || all(diff(internal) > 0))
  valid_boundary <- is.numeric(boundary) && length(boundary) == 2L &&
    all(is.finite(boundary)) && boundary[1] == 0 && boundary[2] >= max_time
  if (!valid_internal || !valid_boundary ||
        any(internal <= boundary[1] | internal >= boundary[2])) {
    stop("The ", label, " knots must have strictly increasing finite internal ",
         "knots inside `boundary = c(0, upper)`, with `upper` covering all ",
         "observed times for that baseline.", call. = FALSE)
  }
  list(internal = internal, boundary = boundary,
       n_knots = length(internal))
}

#' Validate `adapt_delta`, wherever it arrived from
#'
#' Shared by the argument validator and the rstan control merge.
#' @param adapt_delta The value to check.
#' @return `NULL`, invisibly; called for the error.
#' @noRd
.validate_mlumr_adapt_delta <- function(adapt_delta) {
  if (!is.numeric(adapt_delta) || length(adapt_delta) != 1L ||
        !is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
    stop("`adapt_delta` must be a single finite number between 0 and 1.",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Validate mlumr() sampler controls before backend dispatch
#' @noRd
.validate_mlumr_sampling_args <- function(chains, iter, warmup, seed,
                                          adapt_delta, max_treedepth,
                                          refresh) {
  .validate_mlumr_integer(chains, "chains", lower = 1L)
  .validate_mlumr_integer(iter, "iter", lower = 1L)
  .validate_mlumr_integer(warmup, "warmup", lower = 0L)
  if (warmup >= iter) {
    stop("`warmup` must be smaller than `iter` so post-warmup draws remain.",
         call. = FALSE)
  }
  if (!is.null(seed)) {
    .validate_mlumr_integer(seed, "seed", lower = 0L)
  }
  .validate_mlumr_adapt_delta(adapt_delta)
  .validate_mlumr_integer(max_treedepth, "max_treedepth", lower = 1L)
  .validate_mlumr_integer(refresh, "refresh", lower = 0L)
  invisible(TRUE)
}


#' Validate an integer-like mlumr() argument
#' @noRd
.validate_mlumr_integer <- function(x, name, lower) {
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    x == floor(x) &&
    x >= lower &&
    x <= .Machine$integer.max
  if (!valid) {
    # Enforce the upper bound too: without it a value such as seed = 2^31 passes
    # every finite/floor check here and only becomes NA_integer_ later at
    # as.integer(), silently discarding the seed.
    stop(sprintf("`%s` must be a single integer >= %d and <= %.0f.",
                 name, lower, .Machine$integer.max), call. = FALSE)
  }
  invisible(TRUE)
}


#' Validate survival-specific prediction grids and spline controls
#' @noRd
.validate_survival_controls <- function(pred_times, rmst_horizon,
                                        mspline_degree, n_knots,
                                        n_rmst_grid = 100L,
                                        distribution = NULL,
                                        knots = NULL) {
  valid_grid <- is.numeric(n_rmst_grid) && length(n_rmst_grid) == 1L &&
    is.finite(n_rmst_grid) && n_rmst_grid >= 2 &&
    n_rmst_grid == floor(n_rmst_grid)
  if (!valid_grid) {
    stop("`n_rmst_grid` must be a single integer >= 2 (RMST trapezoid nodes).",
         call. = FALSE)
  }
  if (!is.null(pred_times)) {
    valid <- is.numeric(pred_times) && length(pred_times) >= 1L &&
      all(is.finite(pred_times)) && all(pred_times > 0)
    if (!valid) {
      stop("`pred_times` must be finite, positive numbers.", call. = FALSE)
    }
  }
  if (!is.null(rmst_horizon)) {
    valid <- is.numeric(rmst_horizon) && length(rmst_horizon) == 1L &&
      is.finite(rmst_horizon) && rmst_horizon > 0
    if (!valid) {
      stop("`rmst_horizon` must be a single finite, positive number.",
           call. = FALSE)
    }
  }
  if (!is.null(mspline_degree)) {
    valid <- is.numeric(mspline_degree) && length(mspline_degree) == 1L &&
      is.finite(mspline_degree) && mspline_degree >= 0 &&
      mspline_degree == floor(mspline_degree)
    if (!valid) {
      stop("`mspline_degree` must be a non-negative integer.", call. = FALSE)
    }
  }
  # `n_knots` is read only when no custom knots are supplied.
  if (!is.null(knots)) {
    return(invisible(TRUE))
  }
  valid_knots <- is.numeric(n_knots) && length(n_knots) == 1L &&
    is.finite(n_knots) && n_knots >= 0 && n_knots == floor(n_knots) &&
    n_knots <= 50
  if (!valid_knots) {
    stop("`n_knots` must be an integer in [0, 50]. (Flexible baselines rarely ",
         "need more than a handful of internal knots; the cap also blocks ",
         "accidental enormous allocations.)", call. = FALSE)
  }
  # At degree 0 no internal knot leaves one coefficient and no increments for
  # the smoothing prior; a cubic basis with no internal knots still has four.
  if (!is.null(distribution) && identical(distribution, "pexp") && n_knots < 1) {
    stop("`n_knots = 0` cannot be used with `distribution = \"pexp\"`: a ",
         "degree-0 basis with no internal knots leaves a single spline ",
         "coefficient, and the random-walk smoothing prior is defined on ",
         "differences between coefficients, so it needs at least two. Use ",
         "`n_knots >= 1`, or `distribution = \"exponential\"` for a constant ",
         "baseline hazard.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Resolve and validate mlumr() backend engine
#' @noRd
.resolve_mlumr_engine <- function(engine) {
  .validate_engine_name(engine %||% get_engine())
}

#' Resolve the sampling seed
#'
#' An explicit `seed` wins; otherwise the fixed default 2026 is used with a
#' warning, rather than a draw from the session RNG that nothing records.
#' @noRd
.resolve_mlumr_seed <- function(seed) {
  if (!is.null(seed)) {
    return(list(value = as.integer(seed), source = "user"))
  }
  warning("No `seed` supplied; using the default seed 2026 so the fit is ",
          "reproducible. Pass `seed = ` to control it.", call. = FALSE)
  list(value = 2026L, source = "default")
}

#' Log mlumr() fit metadata
#' @noRd
.mlumr_log_fit_start <- function(model_name, family, link, stan_data,
                                 engine, seed_info, verbose) {
  mlumr_message(sprintf("Fitting ML-UMR (%s, %s, link=%s)...",
                        model_name, family, link),
                verbose = verbose)
  mlumr_message(sprintf("  IPD: n = %d", stan_data$n_ipd),
                verbose = verbose)

  if (family %in% c("binomial", "ordered")) {
    mlumr_message(sprintf("  AgD: %d rows, total n = %d",
                          stan_data$n_agd_rows, sum(stan_data$n_agd)),
                  verbose = verbose)
    # The cohorts of two tables are not among the rows.
    if (isTRUE(stan_data$G > 0L)) {
      mlumr_message(sprintf("  AgD cohorts of two tables: %d, total n = %d",
                            stan_data$G, sum(stan_data$H[, 1L])),
                    verbose = verbose)
    }
  } else if (family == "normal") {
    mlumr_message(sprintf("  AgD: %d rows", stan_data$n_agd_rows),
                  verbose = verbose)
  } else if (family == "survival") {
    mlumr_message(sprintf("  AgD: %d rows, %d reconstructed pseudo-individuals",
                          stan_data$n_agd_rows, stan_data$n_agd),
                  verbose = verbose)
  } else {
    mlumr_message(sprintf("  AgD: %d rows, total exposure = %.1f",
                          stan_data$n_agd_rows, sum(stan_data$E_agd)),
                  verbose = verbose)
  }

  mlumr_message(sprintf("  Covariates: %d, Integration points: %d",
                        stan_data$n_cov, stan_data$n_int),
                verbose = verbose)
  mlumr_message(sprintf("  Engine: %s", engine), verbose = verbose)
  seed_note <- if (identical(seed_info$source, "default")) " (default)" else ""
  mlumr_message(sprintf("  Seed: %d%s", seed_info$value, seed_note),
                verbose = verbose)
}

#' Dispatch mlumr() sampling to the selected backend
#' @noRd
.mlumr_fit_backend <- function(engine, model_name, stan_data, chains, iter,
                               warmup, seed, adapt_delta, max_treedepth,
                               refresh, verbose = TRUE, ...) {
  if (engine == "cmdstanr") {
    fit_cmdstanr(model_name, stan_data, chains, iter, warmup,
                 seed, adapt_delta, max_treedepth, refresh,
                 verbose = verbose, ...)
  } else {
    fit_rstan(model_name, stan_data, chains, iter, warmup,
              seed, adapt_delta, max_treedepth, refresh, ...)
  }
}

#' Store user priors plus the resolved Stan-scale beta prior
#' @noRd
.mlumr_prior_metadata <- function(data, family, model = "spfa",
                                  prior_intercept, prior_beta,
                                  prior_beta_comparator = NULL,
                                  prior_sigma,
                                  beta_fields,
                                  beta_comparator_fields = NULL,
                                  sd_x,
                                  prior_aux = NULL, prior_aux2 = NULL,
                                  prior_smooth = NULL,
                                  surv_info = NULL,
                                  intercept_resolved = NULL,
                                  sigma_resolved = NULL,
                                  sd_y = 1, link = NULL) {
  # `intercept` and `sigma` are what the user passed, which a refit replays;
  # the `_resolved` entries are what the model used.
  priors <- list(
    intercept = prior_intercept,
    intercept_resolved = intercept_resolved %||% prior_intercept,
    beta = prior_beta,
    beta_resolved = list(
      covariate_names = data$covariates,
      mean = beta_fields$mean,
      sd = beta_fields$sd,
      dist = beta_fields$dist,
      df = beta_fields$df,
      autoscale = beta_fields$autoscale,
      autoscale_mode = beta_fields$autoscale_mode,
      sd_x = sd_x,
      sd_y = beta_fields$sd_y
    )
  )

  # Only relaxed fits consume the comparator prior; NULL resolved to
  # prior_beta, and the resolved block reflects that.
  if (identical(model, "relaxed")) {
    priors$beta_comparator <- prior_beta_comparator %||% prior_beta
    if (!is.null(beta_comparator_fields)) {
      priors$beta_comparator_resolved <- list(
        covariate_names = data$covariates,
        mean = beta_comparator_fields$mean,
        sd = beta_comparator_fields$sd,
        dist = beta_comparator_fields$dist,
        df = beta_comparator_fields$df,
        autoscale = beta_comparator_fields$autoscale,
        autoscale_mode = beta_comparator_fields$autoscale_mode,
        sd_x = sd_x,
        sd_y = beta_comparator_fields$sd_y,
        user_specified = !is.null(prior_beta_comparator)
      )
    }
  }

  if (family == "normal") {
    priors$sigma <- prior_sigma
    priors$sigma_resolved <- sigma_resolved %||% prior_sigma
    priors$outcome_sd <- sd_y
  }

  if (family == "negbinomial") priors$aux <- prior_aux
  # The gap prior of an ordered fit: what was passed (NULL for the anchored
  # conditional Dirichlet), which a refit replays, and what it was.
  if (family == "ordered") {
    priors$aux <- prior_aux
    priors$gap_resolved <- .ordered_gap_prior_resolved(
      prior_aux, length(data$categories), link
    )
  }

  if (family == "survival") {
    if (!is.null(surv_info) && surv_info$n_aux > 0) {
      priors$aux <- prior_aux
      if (surv_info$n_aux > 1L) priors$aux2 <- prior_aux2 %||% prior_aux
    }
    if (!is.null(surv_info) && surv_info$kind == "flexible") {
      priors$smooth <- prior_smooth
    }
  }

  # The coefficient prior lists are stored in model order, names resolved.
  # A fit without this mark stored them as written, and they were read by
  # position.
  priors$beta_order <- "model"
  priors
}

#' Say when the generated quantities of a survival fit will be large
#'
#' A survival fit of the second shape reports the survival, hazard and
#' cumulative hazard of every intercept in every study population at every
#' prediction time, so its draws grow with the product. The size is that of
#' the stored doubles, computed from the Stan data before sampling.
#' @return The size in bytes, invisibly.
#' @noRd
.message_survival_storage <- function(stan_data, chains, iter, warmup) {
  n_draws <- chains * (iter - warmup)
  cells <- stan_data$n_mu * stan_data$n_pop
  n_values <- cells * (3 * length(stan_data$pred_times) + 1) +
    stan_data$n_ipd + stan_data$n_agd
  bytes <- 8 * n_draws * n_values
  if (bytes > 500 * 1024^2) {
    message(sprintf(paste0(
      "The generated quantities of this fit will hold about %.0f MB: %d ",
      "draws of %d values, mostly the survival, hazard and cumulative hazard ",
      "of %d intercepts in %d study populations at %d prediction times. ",
      "Fewer `pred_times` make them smaller."
    ), bytes / 1024^2, as.integer(n_draws), as.integer(n_values),
    as.integer(stan_data$n_mu), as.integer(stan_data$n_pop),
    length(stan_data$pred_times)))
  }
  invisible(bytes)
}
