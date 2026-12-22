#' Add numerical integration points
#'
#' Generate quasi-Monte Carlo integration points using Sobol sequences and a
#' Gaussian copula to account for correlations between covariates in the AgD.
#'
#' @param data An `mlumr_data` object from [combine_data()]
#' @param n_int Number of integration points. `NULL` (the default) takes 256
#'   for binomial, normal and count data and 64 for survival data. The
#'   defaults differ because the cost of a survival fit grows with the points
#'   far more than that of the other families. In a binary example the
#'   treatment estimate at 256 points was within 0.003 of its standard error
#'   of a 16,384-point reference; in Weibull and lognormal examples the
#'   standardized survival and restricted mean survival at 64 points were
#'   within 0.04 of the standard error of an arm of 200 patients, and
#'   `n_int = 256` halves that error for about 1.4 times the sampling time.
#'   A power of two is recommended. More
#'   points can improve quasi-Monte Carlo integration of the AgD likelihood
#'   and comparator-population estimands. Increase it when
#'   [check_integration()] shows numerical sensitivity. Wider posterior
#'   intervals alone indicate neither an inadequate grid nor a need for more
#'   points. Larger values cost more sampling time.
#' @param cor Correlation matrix for covariates, on the covariate scale, or a
#'   latent Gaussian-copula matrix under `cor_adjust = "none"`. If `NULL` (the
#'   default) it is estimated from the IPD; see the correlation-transport note
#'   and the correlation mapping in Details. With a group declared by
#'   [categorical()] it is named by row and column, and the group takes one
#'   row and column under its own name, not those of its indicators.
#' @param cor_adjust The scale of the correlation: `"spearman"`, `"pearson"`,
#'   or `"none"`. With `cor = NULL` it is the scale the IPD correlation is
#'   measured on (default `"spearman"`); with a supplied `cor` it is the scale
#'   of that matrix (default `"pearson"`). `"none"` declares `cor` a latent
#'   Gaussian-copula matrix, used as given; under `cor_mapping = "exact"` it
#'   needs a supplied `cor`.
#' @param verbose Logical; if `FALSE`, suppresses progress messages.
#' @param ... Distribution specifications for each covariate using [distr()],
#'   and the indicator covariates of a categorical variable declared as one
#'   group with [categorical()], such as
#'   `stage = categorical(stage2 = stage2_prop, stage3 = stage3_prop)`.
#' @param by_study For data with more treatments, studies or sources (see
#'   [combine_data()]): a list named by aggregate study label, each element a
#'   named list of [distr()] specifications that replace those in `...` for
#'   that study. Covariates it does not name keep the specification in
#'   `...`. A study may give a [categorical()] call for a group declared in
#'   `...`, with the same levels, `ordered` and `reference`, to change its
#'   level probabilities; a [distr()] of an indicator of a declared group is
#'   refused. Refused for two-treatment data, which take one specification
#'   in `...`.
#' @param cor_mapping How a covariate-scale correlation becomes the
#'   correlation of the Gaussian copula: `"exact"` (the default) inverts the
#'   exact map at the margins of the population in which the correlation was
#'   observed; `"legacy"` uses the maps of earlier versions, which do not
#'   depend on the margins, and reproduces their points, warnings and
#'   messages exactly, except for a margin declared on its upper tail, which
#'   every mapping reads on its lower tail. See the correlation mapping in
#'   Details.
#' @param cor_margins For a supplied `cor` under `cor_mapping = "exact"`: the
#'   margins of the covariates in the population in which `cor` was
#'   observed, as a named list of [distr()] calls whose arguments are
#'   constants, such as `list(sex = distr(qbern, prob = 0.45))`. Required for
#'   each covariate whose declared margin is binary or discrete and that has
#'   a nonzero correlation in `cor`. A margin given for a continuous
#'   covariate is ignored on the Spearman scale and must be Gaussian
#'   ([stats::qnorm()]) on the Pearson scale. For data with more treatments,
#'   studies or sources and `cor` a list named by aggregate study, it may
#'   also be a list of such lists named by study. For a group declared with
#'   [categorical()], its source margin is a `categorical()` call with
#'   constant probabilities under the group's name; a nominal group needs
#'   none. Refused under `cor_mapping = "legacy"`.
#' @param cor_repair `"none"` (the default) or `"regularize"`, under
#'   `cor_mapping = "exact"`: whether a pair estimated at a bound from a
#'   table, or a latent matrix that is not positive definite, is an error or
#'   is repaired. See Details. Refused under `cor_mapping = "legacy"`, which
#'   always repairs a matrix that is not positive definite.
#' @param construction How the points are constructed: `"ranked"` (the
#'   default) or `"legacy"`, the construction of mlumr 0.2.2. See the
#'   construction of the points in Details. With `cor_mapping = "legacy"`
#'   and `n_int = 64`, `"legacy"` reproduces the points of mlumr 0.2.2.
#'
#' @return An `mlumr_data` object with integration points added
#' @export
#'
#' @details
#' **The construction of the points.** Under `construction = "ranked"`
#' the points start from one complete block of the Sobol sequence, its
#' points 0 to `n_int - 1` with the origin included, each coordinate moved
#' to the center of its bin (of width `1 / n_int` for a power of two). The
#' generator's dimensions are assigned to the covariates in the order of
#' their names (sorted in the C locale), not in the order the data list
#' them, so the points of a data set do not change when the same covariates
#' are listed in another order. The normal scores of the block are
#' correlated by the Cholesky factor of the latent matrix (reordered to
#' that order before it is factored, the columns restored afterward), and
#' every column, continuous ones included, is read at
#' `x_ij = Q_j((r_ij - 1/2) / n_int)`, with `r_ij` the rank of point `i` in
#' its correlated latent column (ties broken by the point's index). Each
#' margin is therefore read at its midpoint quantiles whatever the
#' correlation: a binary prevalence is within `1 / (2 n_int)` of its
#' declaration, exactly right when `n_int * p` is an integer, and every
#' cumulative probability of a count within `1 / (2 n_int)`. Only the
#' pairing of the columns comes from the copula. For an `n_int` that is not
#' a power of two the first `n_int` points of the next complete block are
#' used, centered in the bins of that block, so no column has ties; the
#' margins are read at the midpoint quantiles of `n_int` as before.
#'
#' A row of a subgroup table ([set_agd()]) reads its table covariate at the
#' midpoints of its condition's interval and each other covariate at the
#' midpoint quantiles of its law given the condition, in the order of the
#' latent ranks; the cells of a joint arm read the first table's score by
#' inversion of its law in the cell at the bin centers, the second from its
#' law given the first, and each further covariate at the midpoint
#' quantiles of its law in the cell, in the order of the latent ranks.
#' Every point weighs `1 / n_int`.
#'
#' Midpoint quantiles leave the outer `1 / n_int` of each margin at its
#' median, so a margin with a heavy tail (a lognormal with a large log SD)
#' has its mean and SD understated at any resolution; `add_integration()`
#' warns when a grid's mean departs from the declared distribution's by more
#' than 0.01 of its SD, an SD by more than 0.02 of it, or a binary
#' prevalence or a cumulative probability of a count by more than
#' `1 / (2 n_int)`; the remedies are a larger `n_int` or declaring the
#' covariate on a scale where its tail is not heavy (its logarithm, for
#' example). Correlations are judged by [check_integration()] only: the
#' realized correlation of a discrete and a continuous margin converges
#' slowly as `n_int` grows. It warns
#' separately when a declared distribution's own mean or SD departs from the
#' summaries the row reports by more than those fractions: that is an error
#' of the declaration, not of the points.
#'
#' `construction = "legacy"` uses the construction of mlumr 0.2.2: the
#' Sobol points 1 to `n_int` as the generator gives them (the origin left
#' out), dimensions in the order of the data's covariates, each margin read
#' at `Q_j(pnorm(z_ij))` without ranks, and the warning of that release.
#' Data and fits stored by earlier versions keep their points: their stored
#' specification records no construction and is rebuilt as legacy by
#' [integration_sensitivity()] and [check_integration()].
#'
#' **The correlation structure is assumed to transport.** Aggregate data
#' report marginal summaries only, so with `cor = NULL` the within-row
#' correlation is estimated from the IPD and applied to every comparator
#' row, as in ML-NMR (Phillippo et al. 2020). The assumption is untestable
#' from the data; supply `cor` from an external source to vary it, and use
#' [check_integration()] to confirm the realized moments and correlations.
#'
#' **The correlation mapping.** The points are `x_j = Q_j(pnorm(z_j))` with
#' `z ~ N(0, R)`, `Q_j` the quantile function of covariate `j`'s [distr()]
#' and `R` the latent (copula) correlation matrix. The covariate-scale
#' correlation of a pair is a function `g(rho; F_j, F_k)` of the latent value
#' `rho` and of both margins: on the Pearson scale `cor(X_j, X_k)`; on the
#' Spearman scale the Pearson correlation of the midranks
#' `M(x) = F(x-) + P(X = x) / 2`, which for a discrete margin is what the
#' sample Spearman correlation estimates. For two continuous margins `g` does
#' not depend on the margins: `(6 / pi) asin(rho / 2)` on the Spearman scale,
#' and `rho` on the Pearson scale for two Gaussian margins. For a binary or
#' discrete margin (a binary, a count or an ordered category, as read from
#' the quantile function of its [distr()]) `g` depends on the margins:
#' the same latent value gives a smaller correlation the rarer a binary
#' covariate is.
#'
#' Under `cor_mapping = "exact"` each pair with a binary or discrete member
#' gets the latent value that the exact map, at the source margins, carries
#' to the observed correlation: the margins of the population in which that
#' correlation was observed. Two continuous covariates keep the closed forms
#' above, and a Pearson correlation with a continuous margin that is not
#' Gaussian stays refused.
#' * With `cor = NULL` the source is the patient-level data, read in its
#'   complete rows: the pooled patient-level rows of two-treatment data, and
#'   each patient-level study of data with more treatments, studies or
#'   sources. The source margin of a binary or discrete covariate is its
#'   observed values with their relative frequencies; a continuous covariate
#'   has a continuous margin (Gaussian on the Pearson scale), and its ties are
#'   not modeled. The sample correlation ([stats::cor()] on the scale of
#'   `cor_adjust`) is inverted at those margins. With several patient-level
#'   studies the latent values of each pair are averaged with weights equal
#'   to the studies' complete rows (for two continuous covariates the
#'   covariate-scale correlations are averaged and then mapped, as before); a
#'   study in which a covariate of the pair is constant is left out of that
#'   pair only, with a message, and a pair no study can estimate is an error.
#'   `cor_adjust = "none"` needs a supplied `cor`.
#' * With a supplied `cor` the source margins are those of `cor_margins`. A
#'   discrete [distr()] becomes support and masses by reading its quantile
#'   function on the normal score: each change of level is located by
#'   bisection, and a mass is the difference of [stats::pnorm()] at the scores
#'   of two changes, each taken on its own tail. The tail of an unbounded
#'   count is put on its last level `x_K`, cut where lumping it moves a
#'   correlation by at most 1e-10. With `T = P(X > x_K)` and
#'   `P = P(X >= x_K)` the bound is `sqrt(T P (T + P)) / sd(M)` on the
#'   Spearman scale; on the Pearson scale it rests on the tail moment
#'   `E[(X - x_K)^2; X > x_K]`, bounded for [stats::qpois()],
#'   [stats::qnbinom()] and [stats::qgeom()] by the ratio of successive masses
#'   and not bounded, so refused, for other unbounded quantile functions.
#'
#' The latent matrix is used unchanged in every row of the aggregate study:
#' the covariate-scale correlation it implies in a row is `g` at that row's
#' margins, so two rows with different prevalences realize different
#' correlations, and [check_integration()] compares each row with its own.
#'
#' Not every correlation can be reached. For given margins `g` runs over an
#' attainable interval as `rho` runs over `[-1, 1]`; for a balanced binary
#' and a continuous covariate on the Spearman scale it is
#' `[-sqrt(3) / 2, sqrt(3) / 2]`. An estimate from the patient-level data at
#' a bound of that interval, as an empty cell of the table of two binaries
#' gives, puts the latent value at 1 or -1, where it is not identified: an
#' error names the pair, the source, the table for two discrete covariates,
#' and the remedies. A supplied target at or outside the interval is an
#' error that names the interval. A latent matrix that is not positive
#' definite is an error that reports its least eigenvalue: the pairwise
#' correlations are not those of one Gaussian copula. The exact maps do not
#' clamp the latent values.
#'
#' `cor_repair = "regularize"` repairs two of these, each with a warning and
#' a record in the stored specification (`repairs`). A pair of two discrete
#' covariates estimated at a bound from the patient-level data is estimated
#' again from its table with one half added to every cell, the posterior
#' mean of the cell probabilities under the Jeffreys prior, with its margins
#' and correlation recomputed from that table. In simulated sparse tables the
#' estimate at the bound had a root mean squared error of 0.4 to 0.9 on the
#' latent scale and the half-count estimate one of 0.14 to 0.28, shrinking
#' the latent value toward zero by 0.2 to 0.6. When the expected count of the
#' empty cell is below one half the half-count estimate can take the wrong
#' sign; the warning says that it rests on the prior, not on the data. A
#' latent matrix that is not positive definite is replaced by the nearest
#' correlation matrix (`Matrix::nearPD()`), and the warning reports the least
#' eigenvalue before and after and the largest change of an entry. A mixed
#' pair at a bound, and a supplied target at a bound or outside the
#' interval, stay errors.
#'
#' `cor_mapping = "legacy"` uses the maps of earlier versions, which do not
#' depend on the margins: on the Spearman scale `2 sin(pi r / 6)` for two
#' continuous margins, `sin(pi r / 2)` for two binaries and
#' `sqrt(2) sin(pi r / (2 sqrt(3)))` for a binary and a continuous margin; on
#' the Pearson scale `sin(pi r / 2)` for two binaries and `sqrt(pi / 2) r`
#' for a binary and a continuous margin; the mixed maps are clamped to
#' `[-0.999, 0.999]`. A nonbinary discrete margin is treated as continuous,
#' with a warning, and a matrix that is not positive definite is always
#' repaired with `Matrix::nearPD()`. Use it to reproduce results obtained
#' before the exact maps; a margin declared on its upper tail is read on its
#' lower tail under both mappings (see below), so its points are not those
#' of earlier versions.
#'
#' **Data with more treatments, studies or sources.** Each aggregate study
#' gets its own integration points, from its own specification: the
#' [distr()] calls in `...`, with any replaced through `by_study`, and its
#' own correlation. `cor` may then be one matrix for every study or a list
#' named by aggregate study label; a study it does not name gets the default.
#' With `cor = NULL` the default is the within-study correlation of the
#' patient-level studies, each computed as above and averaged with weights
#' equal to the study sizes: under the exact maps the latent values of each
#' pair are averaged, and a study in which a covariate of the pair is
#' constant is left out of that pair only; under the legacy maps a study
#' whose correlation cannot be computed is left out altogether. Without
#' patient-level data the covariates are taken as independent, and a message
#' says so. The default `cor_adjust` follows each study's correlation as
#' above: `"spearman"` for one computed from the patients, `"pearson"` for
#' one supplied, `"none"` for independence. All studies use the same
#' `n_int`. [mlumr()] fits these data for the binomial, normal, poisson and
#' negbinomial families when they have two or more treatments;
#' [check_integration()] judges each aggregate row under its own study's
#' specification, and [unnest_integration()] keys each row by its study and
#' treatment.
#' Data with no aggregate rows (patient-level data alone) are refused, as
#' there is nothing to integrate over; [mlumr()] refuses them too, and
#' [naive()], [stc()], [check_identification()] and [compare_populations()]
#' take them without integration points.
#'
#' **Every margin is read on its lower tail.** The points increase in the
#' copula scores only when each `Q_j` increases in its probability. A
#' quantile function read on its upper tail decreases, and every correlation
#' with its covariate would take the opposite sign to the one in `cor` or
#' estimated from the patient-level data. The distribution does not depend on
#' the tail it is declared on, so a [distr()] call whose quantile function
#' has a `lower.tail` formal is read with `lower.tail = TRUE`, whether it was
#' given `lower.tail = FALSE` or the formal's own default is `FALSE`, and is
#' stored so. A quantile function without that formal cannot be told which
#' tail to read: a `lower.tail` argument passed to it through `...` is
#' refused unless it is `TRUE`, and so is a margin that decreases in its
#' probability. Data integrated by an earlier version, which drew such a
#' margin on its upper tail, keep their points: [integration_sensitivity()]
#' rebuilds them as stored, and it, [check_integration()] and
#' [compare_populations()] warn that their correlation with that covariate
#' has the opposite sign.
#'
#' **Each covariate is drawn from its own margin.** The copula correlates
#' the covariates, but each column of the points comes from its own
#' [distr()] call, so margins declared separately carry no joint
#' constraint. The indicator columns of one categorical variable (`g2` and
#' `g3` for a variable with three levels, say) declared as two binary
#' covariates are drawn as two margins, so a point can have both equal to
#' 1, which no patient can, and the share of points with neither need not
#' be the share of the third level that the declared proportions imply.
#' Declare them as one group with [categorical()] instead, as in
#' `g = categorical(g2 = g2_prop, g3 = g3_prop)`: every point then holds
#' one level and the indicators are derived from it. The group takes one
#' dimension of the generator and one row and column of the copula matrix,
#' named by the group; an ordered group (`ordered = TRUE`) is one latent
#' score cut at its cumulative probabilities, each within `1 / (2 n_int)`
#' of its declaration, and a nominal group (`ordered = FALSE`) is drawn
#' independently of the other covariates. See [categorical()]. A declared
#' group is refused under `construction = "legacy"` and
#' `cor_mapping = "legacy"`.
#'
#' A column that is a function of another, such as `x2` declared for `x^2`,
#' is drawn from its own margin and does not equal that function at the
#' points. The moments, the correlations and the verdicts of
#' [check_integration()] can look right while the points hold such
#' profiles, and more points do not remove them. When the covariates include
#' such columns, inspect the points: with [unnest_integration()] for
#' two-treatment data, or in `integration_points` (aggregate row by point by
#' covariate).
#'
#' **The stored specification.** For data of either shape the specification
#' of every aggregate study is stored in `integration_specs`, so the points
#' can be rebuilt (as [integration_sensitivity()] does): a list with
#' `format` (2), `n_int`, `construction` (`method`, `"ranked"` or
#' `"legacy"`; `version`; `order`, the covariates in the order of the
#' generator's dimensions; `generator`; `scramble`, `NULL`) and `studies`, a
#' list named by study label whose elements hold `study`,
#' `rows` (the rows of the aggregate data), `ds` (the [distr()] calls, by
#' covariate), `cor_source` (`"ipd"`, the correlation of the patient-level
#' rows of two-treatment data; `"ipd_within_study"`; `"user"`; `"identity"`
#' or `"single_covariate"`), `cor_adjust`, `cor` (covariate scale),
#' `copula_cor` (the latent matrix the points are drawn from), `cor_mapping`,
#' `copula_cor_unrepaired` (the latent matrix before any repair), `repairs`
#' (the repair records), `cor_repair` and `source` (under the exact maps, the
#' source of the correlation: for each patient-level source its size,
#' margins, covariate-scale and latent correlations, and the pairs estimated
#' from half counts). The points are rebuilt from `copula_cor`; a
#' specification stored by an earlier version has no `cor_mapping` and is
#' rebuilt as legacy, and one with no `construction` is rebuilt under the
#' legacy construction. For two-treatment data every study has the one
#' specification, which is also kept in `int_cor`, `int_copula_cor` and
#' `int_cor_adjust`. With groups declared by [categorical()], each study's
#' entry also holds `categorical`, the declarations by value (for each group
#' its `name`, `indicators`, `ordered` and `reference`); `ds` then holds a
#' group's level code under its name (the listed probabilities in one
#' argument, `prob`), and `cor`, `copula_cor` and `construction$order` run
#' over the generator's dimensions, a group in place of its indicators. The
#' [distr()] calls are stored read on the lower tail
#' as above and without the environment they were written in: an argument
#' that reads no column of the aggregate data is stored as its value, and an
#' argument that reads a column keeps its expression with the values of the
#' other names it reads where it was written, a binding that holds `NULL`
#' included; only objects of base R are left to be looked up again, and a
#' name that is also a column of the aggregate data reads the column. A
#' promise or an active binding is read once, when the points are built. An
#' object is kept whole, however large, and each imputation of multiply
#' imputed data keeps its own copy. A function passed as a quantile
#' function or named in an argument is stored as it is, with whatever its
#' own environment holds (a function of a package is stored as a reference
#' to its namespace). They are evaluated from these
#' values when the points are rebuilt and by [compare_populations()], so a
#' fit saved and loaded in a new session rebuilds the same points.
#'
#' **Multiply imputed data.** Each imputation gets its own points, built as
#' above from its own data: with `cor = NULL` from the correlation of its own
#' completed IPD, and with a supplied `cor` from that matrix, the same for
#' every imputation. See [imputations()].
#'
#' @examples
#' \dontrun{
#' dat <- add_integration(
#'   dat,
#'   x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
#'   x2 = distr(qbern, prob = x2_mean)
#' )
#' }
add_integration <- function(data, n_int = NULL, cor = NULL,
                            cor_adjust = NULL, verbose = TRUE, ...,
                            by_study = NULL,
                            cor_mapping = c("exact", "legacy"),
                            cor_margins = NULL,
                            cor_repair = c("none", "regularize"),
                            construction = c("ranked", "legacy")) {
  copula_args <- .check_copula_args(cor_mapping, cor_margins, cor_repair)
  copula_args$margins <- cor_margins
  construction <- .check_construction(construction)
  if (inherits(data, "mlumr_data") && !length(data$covariates)) {
    if (...length()) .require_covariates(
      data, "add_integration", "takes a distribution for each covariate"
    )
    mlumr_message("No covariates, so there is nothing to integrate over: ",
                  "the data are ready for mlumr().", verbose = verbose)
    return(data)
  }
  if (is.null(n_int) && inherits(data, c("mlumr_data", "mlumr_mi_data"))) {
    n_int <- .data_default_n_int(data)
  }
  if (inherits(data, "mlumr_mi_data")) {
    # `construction` rides with the distributions, which each imputation's
    # call receives by name.
    return(.add_integration_imputations(data, n_int, cor, cor_adjust,
                                        verbose,
                                        c(list(...),
                                          list(construction = construction)),
                                        by_study, copula_args))
  }
  if (inherits(data, "mlumr_data")) {
    # Rows given as strata take their strata as points (set_strata()).
    if (!...length() && .all_rows_stratified(data)) {
      .refuse_cor_all_strata(data, cor)
      return(.strata_grid(data, verbose))
    }
    n_int <- .strata_n_int(data, n_int, verbose)
  }
  if (inherits(data, "mlumr_data") && .is_network_data(data)) {
    return(.apply_strata(.add_integration_network(data, n_int, cor, cor_adjust,
                                                  verbose, list(...),
                                                  by_study, copula_args,
                                                  construction)))
  }
  if (!is.null(by_study)) {
    stop("`by_study` applies to data with more treatments, studies or ",
         "sources; two-treatment data take one specification in `...`.",
         call. = FALSE)
  }
  ds <- list(...)
  # Categorical groups (categorical()) are drawn as one dimension each, their
  # level code, and expanded to their indicators at the end.
  decl <- .categorical_split(ds, data$covariates)
  groups <- decl$groups
  .refuse_categorical_legacy(groups, construction, copula_args$mapping)
  # Tables by the levels of a group need its declaration; rows given as
  # strata hold one level per patient.
  .check_categorical_tables(data, groups)
  .check_categorical_strata(data, groups)
  if (!is.null(decl)) {
    .validate_integration_args(data, n_int, cor_adjust, verbose, decl$ds)
    ds <- decl$ds
    cov_names <- decl$draw
  } else {
    .validate_integration_args(data, n_int, cor_adjust, verbose, ds)
    .validate_integration_distributions(ds, data)
    # Stan receives integration arrays without dimnames, so the third array
    # dimension must use the same covariate order as the IPD design matrix.
    cov_names <- data$covariates
  }
  ds <- ds[cov_names]
  skip <- .strata_rows_of(data)
  drawn <- setdiff(seq_len(nrow(data$agd$data)), skip)
  # Every margin is read on its lower tail, so that each covariate increases
  # in its copula score.
  ds <- .read_lower_tail(ds, .drawn_rows(data$agd$data, skip))
  # Stored with values in place of their environments, and read in that form
  # from here on, so that the points rebuilt from the stored specification
  # are these.
  ds <- .store_distrs(ds, names(data$agd$data))
  n_cov <- length(ds)
  n_int <- as.integer(n_int)

  .warn_integration_size(n_int, n_cov)

  data_cor <- data
  if (length(groups)) {
    .check_categorical_rows(groups, ds, data$agd$data[drawn, , drop = FALSE],
                            .agd_row_text(data$agd$data, drawn), verbose)
    data_cor$ipd$data <- .categorical_ipd(data$ipd$data, groups)
    copula_args$margins <- .categorical_cor_margins(copula_args$margins,
                                                    groups)
  }
  .suggest_categorical(data$ipd$data, intersect(cov_names, data$covariates),
                       verbose)
  cor_info <- if (length(groups)) {
    .categorical_resolve_cor(data_cor, decl, cor, cor_adjust, ds, verbose,
                             copula_args)
  } else {
    .resolve_integration_cor(
      data = data,
      cov_names = cov_names,
      n_cov = n_cov,
      cor = cor,
      cor_adjust = cor_adjust,
      ds = ds,
      verbose = verbose,
      copula_args = copula_args
    )
  }

  u_cor <- .generate_copula_uniforms(n_int, n_cov, cor_info$copula_cor,
                                     cov_names, construction)
  integration_points <- .transform_integration_points(
    u_cor = u_cor,
    data = data,
    ds = ds,
    cov_names = cov_names,
    n_int = n_int,
    n_cov = n_cov,
    skip = skip,
    copula_cor = cor_info$copula_cor,
    construction = construction,
    groups = groups
  )
  integration_points <- .expand_points(integration_points, groups,
                                       data$covariates)
  .check_subgroup_tables(data, .covariate_distrs(ds, groups, data$covariates))

  data <- .attach_integration_points(
    data = data,
    X_int_array = integration_points,
    n_int = n_int,
    cor = cor_info$cor,
    copula_cor = cor_info$copula_cor,
    cor_adjust = cor_info$cor_adjust
  )
  source <- if (n_cov == 1L) {
    "single_covariate"
  } else if (is.null(cor)) {
    "ipd"
  } else {
    "user"
  }
  data$integration_specs <- .two_treatment_integration_specs(
    data$agd$data, ds, n_int, cor_info, source, construction, groups
  )
  # A nominal group is integrated as independent of the others: how far the
  # patient-level data agree, read from the stored specification as
  # nominal_independence() and check_integration() read it.
  data <- .store_nominal_independence(
    data, verbose,
    set_aside = is.null(cor) && n_cov > 1L &&
      length(setdiff(cov_names, .nominal_groups(groups))) > 0L
  )
  data <- .attach_joint_cells(data)
  data <- .apply_strata(data)
  .warn_integration_accuracy(data, construction)

  mlumr_message(sprintf("Added %d integration points for AgD", n_int),
                verbose = verbose)
  data
}


#' The integration specification of two-treatment data
#'
#' The structure `.add_integration_network()` stores, with one entry per
#' aggregate study label in row order. Every entry holds the one specification
#' the points of all rows were drawn from, so the points can be rebuilt.
#' @noRd
.two_treatment_integration_specs <- function(agd, ds, n_int, cor_info,
                                             source, construction,
                                             groups = list()) {
  covs <- names(ds)
  cor <- cor_info$cor
  dimnames(cor) <- list(covs, covs)
  labels <- as.character(agd[[".study"]])
  rows <- split(seq_len(nrow(agd)), factor(labels, levels = unique(labels)))
  studies <- lapply(names(rows), function(s) {
    list(study = s, rows = rows[[s]], ds = ds, cor_source = source,
         cor_adjust = cor_info$cor_adjust, cor = cor,
         copula_cor = cor_info$copula_cor, cor_mapping = cor_info$mapping,
         copula_cor_unrepaired = cor_info$unrepaired,
         repairs = cor_info$repairs, cor_repair = cor_info$repair,
         source = cor_info$source)
  })
  # The declared categorical groups, by value, where there are any.
  if (length(groups)) {
    studies <- lapply(studies, function(st) c(st, list(categorical = groups)))
  }
  names(studies) <- names(rows)
  .integration_specs(n_int, construction, covs, studies)
}


#' The stored integration specification
#'
#' One format for data of either shape: `format` (2), `n_int`,
#' `construction` (`.construction_record()`) and `studies`. A study entry
#' may take further fields, such as per-covariate declarations.
#' @noRd
.integration_specs <- function(n_int, construction, covs, studies) {
  list(format = 2L, n_int = n_int,
       construction = .construction_record(construction, covs),
       studies = studies)
}


#' Validate top-level integration arguments
#' @noRd
.validate_integration_args <- function(data, n_int, cor_adjust, verbose, ds,
                                       require_ds = TRUE, check_data = TRUE) {
  if (check_data && !inherits(data, "mlumr_data")) {
    stop("`data` must be created with combine_data()", call. = FALSE)
  }
  .validate_flag(verbose, "verbose")
  valid_cor_adjust <- c("spearman", "pearson", "none")
  invalid_cor_adjust <- !is.null(cor_adjust) &&
    (!is.character(cor_adjust) ||
       length(cor_adjust) != 1L ||
       is.na(cor_adjust) ||
       !cor_adjust %in% valid_cor_adjust)
  if (invalid_cor_adjust) {
    stop(sprintf("`cor_adjust` must be one of: %s",
                 paste(valid_cor_adjust, collapse = ", ")), call. = FALSE)
  }
  invalid_n_int <- !is.numeric(n_int) || length(n_int) != 1 ||
    !is.finite(n_int) || n_int <= 0 || n_int != floor(n_int)
  if (invalid_n_int) {
    stop("`n_int` should be a positive integer", call. = FALSE)
  }
  if (require_ds && length(ds) == 0) {
    stop("No covariate distributions specified. Use distr() to specify distributions.",
         call. = FALSE)
  }
  if (length(ds) == 0) return(invisible(TRUE))
  invalid_ds <- any(vapply(ds, function(x) !inherits(x, "mlumr_distr"), logical(1))) ||
    is.null(names(ds)) || any(!nzchar(names(ds)))
  if (invalid_ds) {
    stop("Covariate distributions should be specified as named arguments using distr()",
         call. = FALSE)
  }
  if (anyDuplicated(names(ds)) > 0L) {
    duplicates <- unique(names(ds)[duplicated(names(ds))])
    stop(sprintf("Duplicate distribution specifications for: %s",
                 paste(duplicates, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}


#' Validate integration distributions against the combined data
#' @noRd
.validate_integration_distributions <- function(ds, data) {
  cov_names <- names(ds)
  if (anyDuplicated(cov_names) > 0L) {
    duplicates <- unique(cov_names[duplicated(cov_names)])
    stop(sprintf("Duplicate distribution specifications for: %s",
                 paste(duplicates, collapse = ", ")), call. = FALSE)
  }

  if (!all(cov_names %in% data$covariates)) {
    missing <- setdiff(cov_names, data$covariates)
    stop(sprintf("Unknown covariates: %s", paste(missing, collapse = ", ")),
         call. = FALSE)
  }

  if (length(cov_names) != length(data$covariates)) {
    missing <- setdiff(data$covariates, cov_names)
    stop(sprintf("Missing distribution specifications for: %s",
                 paste(missing, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}


#' Warn when the generated grid contradicts the declared AgD moments
#'
#' A hand-written `distr()` that ignores the AgD columns integrates the wrong
#' population silently. Only gross contradictions are flagged; suppress with
#' `options(mlumr.quiet_integration_moments = TRUE)`.
#' @param skip Rows given as strata, whose drawn points their strata replace.
#' @noRd
.warn_integration_vs_agd_moments <- function(X_int_array, agd_data, cov_names,
                                             skip = integer(0)) {
  if (isTRUE(getOption("mlumr.quiet_integration_moments", FALSE))) {
    return(invisible())
  }
  if (is.null(agd_data) || is.null(dim(X_int_array))) return(invisible())
  # A row of a subgroup table carries its arm's summaries and is drawn given
  # its condition; the shares of its arm are checked where it is drawn.
  skip <- union(skip, .subgroup_rows(agd_data))
  n_agd_rows <- dim(X_int_array)[1]
  issues <- character(0)
  for (j in setdiff(seq_len(n_agd_rows), skip)) {
    for (i in seq_along(cov_names)) {
      cov <- cov_names[[i]]
      mean_col <- paste0(cov, "_mean")
      if (!mean_col %in% names(agd_data)) next
      declared_mean <- suppressWarnings(as.numeric(agd_data[[mean_col]][j]))
      if (!is.finite(declared_mean)) next
      sd_col <- paste0(cov, "_sd")
      declared_sd <- if (sd_col %in% names(agd_data)) {
        suppressWarnings(as.numeric(agd_data[[sd_col]][j]))
      } else {
        NA_real_
      }
      grid_mean <- mean(X_int_array[j, , i])
      has_sd <- is.finite(declared_sd) && declared_sd > 0
      grid_sd <- if (has_sd) stats::sd(X_int_array[j, , i]) else NA_real_
      # Scale for a "gross contradiction": prefer the declared SD; fall back to
      # a fraction of |declared mean| for SD-less (binary) covariates.
      scale <- if (has_sd) declared_sd else max(0.1 * abs(declared_mean), 1e-6)
      mean_off <- abs(grid_mean - declared_mean) > scale &&
        abs(grid_mean - declared_mean) > 0.25 * abs(declared_mean)
      sd_off <- has_sd && abs(grid_sd - declared_sd) > 0.5 * declared_sd
      if (isTRUE(mean_off) || isTRUE(sd_off)) {
        sd_dec <- if (has_sd) sprintf("%.3g", declared_sd) else "NA"
        sd_grid <- if (has_sd) sprintf("%.3g", grid_sd) else "NA"
        fmt <- paste("%s (AgD row %s): declared mean=%.3g, sd=%s;",
                     "grid mean=%.3g, sd=%s")
        one <- sprintf(fmt, cov, .agd_row_text(agd_data, j), declared_mean,
                       sd_dec, grid_mean, sd_grid)
        issues <- c(issues, one)
      }
    }
  }
  if (length(issues)) {
    msg <- paste0(
      "The integration grid contradicts the declared AgD moments for:\n  %s\n",
      "Check that each distr() references the AgD mean/SD columns. ",
      "Suppress with options(mlumr.quiet_integration_moments = TRUE)."
    )
    warning(sprintf(msg, paste(issues, collapse = "\n  ")), call. = FALSE)
  }
  invisible()
}


#' Warn when integration resolution is low for the covariate dimension
#' @noRd
.warn_integration_size <- function(n_int, n_cov) {
  min_recommended <- 2^(n_cov + 4)
  if (n_int < min_recommended) {
    warning(sprintf(
      paste0("n_int = %d may be insufficient for %d covariate(s). ",
             "Package heuristic: %d (= 2^(n_cov+4)). ",
             "Consider increasing n_int or using check_integration() to assess accuracy."),
      n_int, n_cov, min_recommended
    ), call. = FALSE)
  }
  invisible(TRUE)
}


#' Resolve raw and copula correlation matrices for integration
#' @noRd
.resolve_integration_cor <- function(data, cov_names, n_cov, cor, cor_adjust,
                                     ds, verbose, copula_args) {
  mapping <- copula_args$mapping
  repair <- copula_args$repair
  if (mapping == "exact") {
    margins <- .check_cor_margins(copula_args$margins, cov_names, "all",
                                  if (!is.null(cor)) "all", FALSE)[["all"]]
  }
  if (n_cov == 1L) {
    list(cor = matrix(1), copula_cor = matrix(1), cor_adjust = "none",
         unrepaired = matrix(1), repairs = list(), mapping = mapping,
         repair = repair, source = list(type = "single_covariate"))
  } else if (mapping == "exact") {
    type_rows <- .drawn_type_rows(data$agd$data, .strata_rows_of(data))
    if (is.null(cor)) {
      mlumr_message("Computing correlation matrix from IPD...", verbose = verbose)
      sources <- .ipd_cor_sources(data$ipd$data, cov_names, FALSE)
    } else {
      cor <- .validate_integration_cor(cor, n_cov, cov_names = cov_names)
      sources <- NULL
    }
    out <- .exact_copula(cor, cor_adjust, margins, repair, ds, cov_names,
                         type_rows, sources = sources, verbose = verbose)
    c(out, list(mapping = mapping, repair = repair))
  } else {
    if (is.null(cor)) {
      mlumr_message("Computing correlation matrix from IPD...", verbose = verbose)
      if (is.null(cor_adjust)) cor_adjust <- "spearman"
      cor_method <- if (cor_adjust == "none") "pearson" else cor_adjust
      cor <- suppressWarnings(stats::cor(
        data$ipd$data[, cov_names],
        method = cor_method,
        use = "complete.obs"
      ))
      .validate_computed_integration_cor(cor)
    } else {
      cor <- .validate_integration_cor(cor, n_cov, cov_names = cov_names)
      if (is.null(cor_adjust)) cor_adjust <- "pearson"
    }
    copula <- .legacy_copula(cor, cor_adjust, ds, cov_names,
                             .drawn_type_rows(data$agd$data,
                                              .strata_rows_of(data)))
    list(cor = cor, copula_cor = copula$copula_cor, cor_adjust = cor_adjust,
         unrepaired = copula$unrepaired, repairs = copula$repairs,
         mapping = mapping, repair = repair, source = NULL)
  }
}


#' Rows given as strata, whose points are not drawn
#' @noRd
.strata_rows_of <- function(data) {
  sort(unique(data$agd$strata$.row))
}


#' The rows whose points are drawn
#' @noRd
.drawn_rows <- function(agd, skip) {
  agd[setdiff(seq_len(nrow(agd)), skip), , drop = FALSE]
}


#' The first rows whose points are drawn, read for distribution types; all
#' rows' first when every row is given as strata
#' @noRd
.drawn_type_rows <- function(agd, skip) {
  drawn <- setdiff(seq_len(nrow(agd)), skip)
  if (!length(drawn)) drawn <- seq_len(nrow(agd))
  utils::head(agd[drawn, , drop = FALSE])
}


#' Gaussian-copula correlation for a covariate-scale correlation
#'
#' Reads the distribution types from `agd_rows`, refuses a Pearson
#' correlation with non-Gaussian continuous margins, warns about nonbinary
#' discrete margins, maps `cor` to the copula scale and repairs a matrix that
#' is not positive definite.
#' @return The copula correlation matrix.
#' @noRd
.integration_copula <- function(cor, cor_adjust, ds, cov_names, agd_rows) {
  dtypes <- do.call(get_distribution_type, c(ds, list(data = agd_rows)))
  if (identical(cor_adjust, "pearson")) {
    non_gaussian <- dtypes == "continuous" &
      vapply(ds, function(d) !identical(d$qfun_name, "qnorm"), logical(1))
    off_diagonal <- cor
    diag(off_diagonal) <- 0
    affected <- non_gaussian &
      apply(abs(off_diagonal) > sqrt(.Machine$double.eps), 1, any)
    if (any(affected)) {
      stop("`cor_adjust = \"pearson\"` cannot be used with non-Gaussian ",
           "continuous margins: a covariate-scale Pearson correlation is ",
           "not the Gaussian-copula correlation for ",
           paste(cov_names[affected], collapse = ", "), ". Supply a ",
           "Spearman correlation matrix with `cor_adjust = \"spearman\"`, ",
           "use Gaussian margins for an observed Pearson matrix, or supply ",
           "a latent Gaussian-copula matrix with `cor_adjust = \"none\"`.",
           call. = FALSE)
    }
  }
  .warn_discrete_copula(dtypes, cov_names, cor_adjust)
  copula_cor <- .adjust_integration_cor(cor, cor_adjust, dtypes)
  .ensure_positive_definite_cor(copula_cor)
}


#' Warn that the copula correction does not cover nonbinary discrete margins
#'
#' Raised under `cor_mapping = "legacy"` only; the exact maps invert at the
#' discrete margins. The legacy Spearman and Pearson corrections cover
#' continuous margins exactly and
#' binary margins heuristically. A count or ordinal margin goes through the
#' continuous branch, so its realized association need not match the target.
#'
#' @param dtypes Distribution types from [get_distribution_type()].
#' @param cov_names Covariate names, same order as `dtypes`.
#' @param cor_adjust The adjustment method in force.
#' @return `TRUE` invisibly if a warning was issued, `FALSE` otherwise.
#' @noRd
.warn_discrete_copula <- function(dtypes, cov_names, cor_adjust) {
  if (identical(cor_adjust, "none")) return(invisible(FALSE))
  hit <- which(dtypes == "discrete")
  if (!length(hit)) return(invisible(FALSE))
  nms <- if (length(cov_names) == length(dtypes)) cov_names[hit] else hit
  msg <- paste0(
    "Covariate(s) %s have a nonbinary discrete marginal (a count or ordered ",
    "category). The `cor_adjust = \"%s\"` copula correction covers ",
    "continuous margins exactly and binary margins heuristically, so the ",
    "realized association for these need not match the target. Check it with ",
    "check_integration(), passing the same `cor`."
  )
  warning(sprintf(msg, paste(nms, collapse = ", "), cor_adjust), call. = FALSE)
  invisible(TRUE)
}


#' Validate a user-supplied integration correlation matrix
#' @noRd
.validate_integration_cor <- function(cor, n_cov, cov_names = NULL) {
  cor <- as.matrix(cor)
  if (!is.numeric(cor) || nrow(cor) != n_cov || ncol(cor) != n_cov) {
    stop("Correlation matrix dimensions don't match number of covariates",
         call. = FALSE)
  }
  if (!is.null(cov_names)) {
    row_names <- rownames(cor)
    col_names <- colnames(cor)
    has_dimnames <- !is.null(row_names) || !is.null(col_names)
    if (has_dimnames) {
      dimnames_match <- !is.null(row_names) &&
        !is.null(col_names) &&
        setequal(row_names, cov_names) &&
        setequal(col_names, cov_names)
      if (!dimnames_match) {
        stop("`cor` dimnames must match covariate names when provided",
             call. = FALSE)
      }
      cor <- cor[cov_names, cov_names, drop = FALSE]
    }
  }
  valid <- all(is.finite(cor)) &&
    isSymmetric(cor) &&
    max(abs(diag(cor) - 1)) <= sqrt(.Machine$double.eps) &&
    all(eigen(cor, symmetric = TRUE)$values > 0)

  if (!valid) {
    stop("`cor` must be a valid correlation matrix", call. = FALSE)
  }
  cor
}


#' Validate an IPD-derived correlation matrix before copula adjustment
#' @noRd
.validate_computed_integration_cor <- function(cor) {
  if (any(!is.finite(cor))) {
    stop("Computed IPD correlation matrix contains non-finite values. ",
         "Check for constant or missing covariates, or provide `cor` manually.",
         call. = FALSE)
  }
  if (!isSymmetric(cor) ||
        max(abs(diag(cor) - 1)) > sqrt(.Machine$double.eps)) {
    stop("Computed IPD correlation matrix is invalid. Provide `cor` manually.",
         call. = FALSE)
  }
  invisible(TRUE)
}


#' Adjust correlations to Gaussian-copula scale
#' @noRd
.adjust_integration_cor <- function(cor, cor_adjust, dtypes) {
  if (cor_adjust == "spearman") {
    cor_adjust_spearman(cor, types = dtypes)
  } else if (cor_adjust == "pearson") {
    cor_adjust_pearson(cor, types = dtypes)
  } else {
    cor
  }
}


#' Ensure adjusted integration correlation is positive definite
#' @noRd
.ensure_positive_definite_cor <- function(copula_cor) {
  eigen_tol <- .Machine$double.eps * max(dim(copula_cor)) * 100
  if (all(eigen(copula_cor, symmetric = TRUE)$values > eigen_tol)) {
    return(copula_cor)
  }
  # Classed, so that a caller can tell a repair from other warnings without
  # reading the message.
  warning(structure(
    class = c("mlumr_copula_repair", "warning", "condition"),
    list(message = paste0("Adjusted correlation matrix not positive ",
                          "definite; applying nearPD correction."),
         call = NULL)
  ))
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Package 'Matrix' is required to repair a correlation matrix that ",
         "is not positive definite.", call. = FALSE)
  }
  result <- as.matrix(Matrix::nearPD(copula_cor, corr = TRUE)$mat)
  # nearPD can leave the smallest eigenvalue marginally negative.
  if (!all(eigen(result, symmetric = TRUE)$values > eigen_tol)) {
    stop("Could not produce a positive-definite integration correlation matrix ",
         "after nearPD correction. Supply a valid positive-definite `cor` or ",
         "reduce the correlation magnitudes.", call. = FALSE)
  }
  result
}


#' The legacy copula matrix with its record
#'
#' `.integration_copula()`, and beside it the matrix before the repair of a
#' matrix that is not positive definite and the record of that repair.
#' @return A list: `copula_cor` (used), `unrepaired` and `repairs` (a list of
#'   records, empty when nothing was repaired).
#' @noRd
.legacy_copula <- function(cor, cor_adjust, ds, cov_names, agd_rows) {
  copula_cor <- .integration_copula(cor, cor_adjust, ds, cov_names, agd_rows)
  dtypes <- do.call(get_distribution_type, c(ds, list(data = agd_rows)))
  unrepaired <- .adjust_integration_cor(cor, cor_adjust, dtypes)
  repairs <- if (identical(unname(unrepaired), unname(copula_cor))) {
    list()
  } else {
    list(.nearest_pd_record(unrepaired, copula_cor))
  }
  list(copula_cor = copula_cor, unrepaired = unrepaired, repairs = repairs)
}


#' The record of a repair by the nearest correlation matrix
#' @noRd
.nearest_pd_record <- function(before, after) {
  least <- function(m) min(eigen(m, symmetric = TRUE, only.values = TRUE)$values)
  list(type = "nearest_pd", least_eigenvalue_before = least(before),
       least_eigenvalue_after = least(after),
       largest_change = max(abs(after - before)))
}


#' Whether a study's stored record holds a repair
#' @noRd
.spec_repaired <- function(st) {
  any(vapply(st$repairs %||% list(), function(r) {
    identical(r$type, "nearest_pd") || identical(r$type, "half_counts")
  }, logical(1)))
}


#' Transform uniform integration points to covariate scales
#'
#' A row of a subgroup table (set_agd()) takes the uniforms of the copula
#' `copula_cor` given its condition (`.subgroup_row_uniforms()`); every
#' other row takes `u_cor`.
#' @noRd
.transform_integration_points <- function(u_cor, data, ds, cov_names, n_int,
                                          n_cov, skip = integer(0),
                                          copula_cor = NULL,
                                          construction = "legacy",
                                          groups = list()) {
  agd_data <- data$agd$data
  n_agd_rows <- nrow(agd_data)
  condition <- agd_data[[".subgroup"]]
  where <- sprintf("Aggregate row %s (%s)",
                   .agd_row_text(agd_data, seq_len(n_agd_rows)),
                   .subgroup_arm_label(agd_data[[".study"]],
                                       agd_data[[".trt"]]))

  # Rows given as strata (`skip`) are not drawn: their strata replace their
  # points, and their declared distributions are never evaluated.
  X_int_array <- array(NA_real_, dim = c(n_agd_rows, n_int, n_cov))
  dimnames(X_int_array)[[3]] <- cov_names
  X_int_array[skip, , ] <- 0

  for (j in setdiff(seq_len(n_agd_rows), skip)) {
    row_data <- as.list(agd_data[j, , drop = FALSE])
    u_row <- u_cor
    if (!is.null(condition) && !is.na(condition[[j]])) {
      iv <- .categorical_condition(.subgroup_interval(condition[[j]]), groups,
                                   where[[j]])
      if (is.list(iv) && isTRUE(iv$nominal)) {
        # A set of levels of a nominal group: the other columns are those
        # of an ordinary row, the group's renormalized over the set.
        d <- ds[[iv$cov]]
        m <- .categorical_masses(eval_distr_arg(d$args$prob, row_data,
                                                d$envir),
                                 groups[[iv$cov]]$reference)
        u_row[, match(iv$cov, cov_names)] <- .nominal_set_uniforms(
          u_cor[, match(iv$cov, cov_names)], m, iv$codes, where[[j]]
        )
      } else {
        u_row <- .subgroup_row_uniforms(condition[[j]], row_data, ds,
                                        cov_names, n_int, copula_cor,
                                        where[[j]], construction, groups)
      }
    }
    for (i in seq_along(cov_names)) {
      cov <- cov_names[i]
      u_i <- as.vector(u_row[, i])
      X_int_array[j, , i] <- eval_distr(ds[[cov]], u_i, row_data)
    }
  }
  if (!is.null(condition)) {
    .check_subgroup_points(X_int_array, agd_data, skip, where, groups)
  }

  if (any(is.na(X_int_array) | is.infinite(X_int_array) | is.nan(X_int_array))) {
    stop("Invalid integration points generated. Check covariate distribution parameters.",
         call. = FALSE)
  }
  X_int_array
}


#' Attach generated integration points to an mlumr_data object
#' @noRd
.attach_integration_points <- function(data, X_int_array, n_int, cor, copula_cor,
                                       cor_adjust) {
  data$integration_points <- X_int_array
  data$n_int <- n_int
  data$int_cor <- cor
  data$int_copula_cor <- copula_cor
  data$int_cor_adjust <- cor_adjust
  data$has_integration <- TRUE
  data
}


#' Expand integration points into a long-format data frame
#'
#' @param data An `mlumr_data` object with integration points
#'
#' @return A data frame with columns for each covariate plus `.int_id` and
#'   `.agd_row`, the row's position in the aggregate data. For data with more
#'   treatments, studies or sources (see [combine_data()]) also `.study` and
#'   `.trt`, each row's aggregate study and treatment, and, with subgroup
#'   tables, `.input_row`, its position in the data as given. When some rows
#'   are given as strata ([set_strata()]), also `.count`: the patients of a
#'   stratified row at each point (0 on the copies that pad it to the grid),
#'   `NA` on the other rows. Multiply imputed data are refused; call it on
#'   one imputation.
#' @export
unnest_integration <- function(data) {
  .require_classic_shape(data, "unnest_integration")
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be an mlumr_data object", call. = FALSE)
  }
  if (!data$has_integration) {
    stop("No integration points found. Use add_integration() first.", call. = FALSE)
  }

  X_int <- data$integration_points
  dims <- dim(X_int)
  n_agd <- dims[1]
  n_int <- dims[2]
  cov_names <- dimnames(X_int)[[3]]

  out_list <- vector("list", n_agd)
  counts <- data$integration_counts
  network <- .is_network_data(data)
  agd <- data$agd$data
  for (i in 1:n_agd) {
    mat <- X_int[i, , , drop = FALSE]
    dim(mat) <- dims[2:3]
    colnames(mat) <- cov_names
    df <- as.data.frame(mat)
    df$.int_id <- seq_len(n_int)
    df$.agd_row <- i
    # Data of the second shape: each row's study and treatment, and its
    # position in the data as given.
    if (network) {
      df[[".study"]] <- as.character(agd[[".study"]])[[i]]
      df[[".trt"]] <- as.character(agd[[".trt"]])[[i]]
      if (!is.null(agd[[".input_row"]])) {
        df$.input_row <- .agd_input_rows(agd, i)
      }
    }
    # A row given as strata: its patients at each point, 0 on padding.
    if (!is.null(counts)) df$.count <- counts[i, ]
    out_list[[i]] <- df
  }

  do.call(rbind, out_list)
}


#' Check integration point adequacy
#'
#' Judge the integration points against the distributions declared for
#' them, judge those distributions against the summaries each aggregate row
#' reports, and compare the points with those drawn at twice the number,
#' under the construction the points were built with. The doubled grid is a
#' new block of the Sobol sequence, not a superset of the current one; the
#' difference between the two is a convergence heuristic, not an error
#' bound. Agreement between the two grids does not establish accuracy for a
#' final treatment-effect estimand.
#'
#' @param data An `mlumr_data` object with integration points
#' @param ... Distribution specifications (same as passed to
#'   [add_integration()]), with the same [categorical()] declarations. A
#'   declared group is judged on its level code: each cumulative probability
#'   against `1 / (2 n_int)`, and the two grids by the largest difference of
#'   a cumulative probability over `3 / (4 n_int)`. Points that hold two
#'   indicators of a declared group at 1 are an error, not a verdict: no
#'   patient has that profile.
#' @param cor Correlation matrix (same as passed to [add_integration()]).
#'   Under the exact maps with `cor = NULL` the doubled grid is drawn from the
#'   stored latent matrix, so it is the grid [add_integration()] would draw
#'   at twice the points.
#' @param cor_adjust Adjustment method (same as passed to [add_integration()])
#' @param cor_mapping,cor_margins,cor_repair As in [add_integration()].
#'   `cor_mapping = NULL` (the default) takes the mapping stored with the
#'   points, `"legacy"` for points stored by an earlier version; the others
#'   matter only with a supplied `cor`, and `cor_repair = NULL` takes the
#'   stored one.
#' @param check_joint If `TRUE` (default), also compare pairwise correlation
#'   matrices between the current and doubled `n_int`, and the maximum
#'   per-AgD-row absolute deviation from the user-supplied `cor`. The
#'   pairwise comparison catches cases where marginals converge but joint
#'   dependence structure does not (rare in practice for QMC with sensible
#'   `cor_adjust` but worth flagging when `n_int` is small).
#'
#' @return A list with `marginals`, a data frame of grid means and SDs at the
#'   current and doubled `n_int` against the declared targets, and `verdict`,
#'   whose entries are `"stable"` or `"close"` when a comparison was within
#'   its budget, `"review"` when it was not, `"partial"` when the measured
#'   correlation pairs passed but some pair could not be measured, and
#'   `"unavailable"` when there was nothing finite to compare (a latent
#'   matrix under `cor_adjust = "none"` is never compared).
#'
#'   The budgets are those of the warning of [add_integration()]: a binary
#'   prevalence or a cumulative probability of a count within
#'   `1 / (2 n_int)`, a mean within 0.01 SD, an SD within 0.02 SD (the
#'   declared distribution's SD; grid SDs are population SDs), a correlation
#'   within 0.02. `marginals` holds, beside the relative differences of
#'   earlier versions, `mean_declared` and `sd_declared` (the moments of the
#'   declared distribution of the stored specification), `grid_error` (the
#'   grid's largest departure from the declared distribution in units of
#'   its budget: the mean error over 0.01 SD and the SD error over 0.02 SD,
#'   or for a binary or count margin the largest error of a cumulative
#'   probability over `1 / (2 n_int)`), `declaration_error` (the declared
#'   distribution's departure from the row's reported mean and, but for a
#'   binary margin, SD, in the same units) and `resolution_error` (the
#'   difference between the grid at `n_int` and the grid at `2 n_int`: for a
#'   continuous or count margin
#'   `max(|m_1 - m_2| / (0.01 s), |s_1 - s_2| / (0.02 s))`, with `m` and `s`
#'   the grids' means and SDs and `s` the declared SD; for a binary margin
#'   `|p_1 - p_2| / (3 / (4 n_int))`; for a categorical group the largest
#'   difference of a cumulative level probability over `3 / (4 n_int)`). A
#'   value at or below 1 is within budget, judged before the tables are
#'   rounded for display.
#'
#'   The printed resolution line is the largest `resolution_error` over the
#'   margins it can judge. Under the ranked construction a binary or
#'   categorical margin is held to within `1 / (2 n_int)` of its declared
#'   masses at `n_int` and `1 / (4 n_int)` at `2 n_int`, so its difference
#'   is within `3 / (4 n_int)` by construction and its `resolution_error`
#'   stays near one fraction of the budget whatever `n_int` is (a
#'   prevalence of 0.4 gives 0.667 at 64, 256 and 1024 points): it does not
#'   measure resolution. Those margins are left out of the line, which says
#'   so, and their level masses are judged against the declarations by the
#'   grid line; their `resolution_error` is still reported. When every
#'   margin is binary or categorical the line says that resolution is not
#'   measured and `verdict$resolution` is `"unavailable"`. Under the legacy
#'   construction no bound holds and every margin is read.
#'   `verdict` holds `resolution`, `target_moments` (the grid against the
#'   declared distributions) and `declaration` (the declared distributions
#'   against the reported summaries) from these, and, with two or more
#'   covariates, `target_correlation` and `resolution_correlation` against
#'   0.02. The realized correlation of a discrete and a continuous margin
#'   converges slowly as `n_int` grows (about `n_int^(-3/4)`); a larger
#'   `n_int` is the remedy for a pair outside the budget, which
#'   [add_integration()] does not warn about. With
#'   `check_joint = TRUE` and two or more covariates it also holds
#'   `correlations`, the pairwise correlations per AgD row on both grids, and
#'   `correlation_pairs`, which counts the pairs measured and names the rest.
#'   With a nominal categorical group and patient-level data, the result
#'   also holds `nominal_independence`, the table of [nominal_independence()],
#'   and a warning names each clear association.
#'   Rows are given by `agd_row`, their index in `data$agd$data`; for data
#'   with subgroup tables ([set_agd()]) an `input_row` column beside each
#'   `agd_row` gives the row's position in the data as given, which the
#'   printed messages use.
#'   A binary margin's target SD is `sqrt(p * (1 - p))` from the declared
#'   mean, and grid SDs are population SDs. On a row given as strata
#'   ([set_strata()]) the points are weighted by their counts, padding not
#'   at all, in the means, the SDs and the correlations (Spearman's from the
#'   patients' mid-ranks); its SD of a continuous covariate is compared with
#'   the declared one as a sample SD, with denominator `N - 1` for its `N`
#'   patients, and reported as a population SD.
#'
#'   Under the exact maps the target of a drawn row's pair is the correlation
#'   the latent matrix implies at that row's own margins, the forward map of
#'   [add_integration()] on the scale of `cor_adjust`, so rows with different
#'   prevalences have different targets. `correlations` then also holds
#'   `cor_latent`, the latent value of the pair, and `cor_implied`, the
#'   implied correlation, and `abs_diff_target` compares the doubled grid
#'   with `cor_implied`. A row given as strata is compared with `cor_target`,
#'   as before. A row of a subgroup table, whose points are drawn from a
#'   conditional distribution, has no target to compare (`NA`). A drawn row
#'   whose margin cannot be read as support and masses (a discrete
#'   quantile function whose levels or tail cannot be resolved) is listed in
#'   `correlation_pairs$unresolved` with the reason, is not compared, and
#'   leaves the target verdict `"partial"`. Under the legacy maps the target
#'   is the supplied or estimated `cor`, as before.
#' @param verbose Logical; if `FALSE`, suppresses printed diagnostic messages.
#'
#' @details
#' **Data with more treatments, studies or sources** (see [combine_data()]).
#' Each aggregate row is judged as a row of two-treatment data, by the same
#' budgets, under its own study's stored specification: its distributions
#' (those given through `by_study` included), its latent matrix, its
#' `cor_adjust`, mapping and source margins, and the construction of the
#' points. The doubled grid is drawn from those specifications at twice
#' `n_int`. Each row's correlation target is the value its study's latent
#' matrix implies at the row's margins under the exact maps, or its study's
#' covariate-scale `cor` under the legacy maps. A group declared with
#' [categorical()] is judged on its level code and its points must hold one
#' level each, as for two-treatment data. Because the specification
#' already holds them, the distributions in `...` and `cor_adjust`,
#' `cor_mapping`, `cor_margins` and `cor_repair` are refused for these data.
#' `cor` may give one covariate-scale matrix for every aggregate study or a
#' list named by study, read on each study's own scale, as
#' [integration_sensitivity()] reads a scenario: the doubled grid is drawn
#' at it, and it becomes the target of the studies it names.
#'
#' The result holds the same tables as for two-treatment data, with `study`
#' and `treatment` beside `agd_row` in `marginals` and `correlations`. Its
#' `verdict` is formed over every row, as for two-treatment data: an entry
#' is `"review"` when the worst row's error is beyond its budget. It also
#' holds `rows`, one line per aggregate row: `agd_row`, `study`,
#' `treatment`, `points` (how the row reached its points: `"drawn"`,
#' `"given as strata"` or `"drawn given a subgroup"`), the row's own
#' verdicts (`"close"`, `"review"`, `"unavailable"`, `"given as strata"`
#' or `"not finite"`), `worst` (its largest error in units of the budgets,
#' correlation differences over 0.02) and `status` (`"review"` when any of
#' its verdicts is). The binary and categorical margins of the ranked
#' construction enter neither the `resolution` verdicts nor `worst`, which
#' measure no resolution on them: a row with no other margin reads
#' `"unavailable"` there. The printed summary counts the rows by status and
#' lists the ten with the largest errors.
#'
#' A row given as strata ([set_strata()]) takes its strata as points,
#' weighted by their counts, the same at any `n_int` and not drawn from a
#' declaration. Its resolution, its points against its declarations and its
#' correlations against a target do not apply and read `"given as strata"`;
#' its declarations against the summaries it reports are judged when its
#' study declares distributions, and its realized correlations, weighted by
#' the counts, are reported. Data whose rows are all given as strata are
#' checked in the same way, whether or not distributions were declared.
#'
#' In either shape, `cor` is refused for data whose rows are all given as
#' strata, whether or not distributions were declared, as no point is drawn
#' at any correlation.
#'
#' **Joint arms** (`subgroup_method = "joint"` in [set_agd()]), in data of
#' either shape. Each of an arm's cells, the crossings of the rows of its
#' two tables, is judged as a row, under its study's stored specification, and
#' the result holds `cells`, one line per arm, cell and covariate. A cell's
#' points are judged against the law they are drawn from: the first table's
#' latent score given both cell conditions, the second given the first, and
#' each other covariate given both, its moments computed by quadrature
#' (`mean_target`, `sd_target`; a covariate constant in the cell, such as a
#' binary table covariate, by equality; a binary or count one through its
#' cumulative probabilities). The budgets are those of a row: `grid_error`
#' for the points against that law, `resolution_error` for the points against
#' the cell rebuilt at twice `n_int`. With `cor`, the law, the cell's
#' probability and the rebuilt cell are those at that correlation
#' (`rho`). `probability_error` is the largest
#' departure, over the arm, of the cell probabilities from one in all and
#' from the declared margins of the two tables, in units of `1e-8`.
#' The reported share of each cell (`reported_share`, the share the arm's
#' reported table margins imply under the joint law) is a count over the
#' cohort's size `N`, so it departs from the cell's probability `p` by
#' sampling as well as by any error of the declarations. It is judged on
#' that sampling scale: `share_z` is the difference over the multinomial
#' standard error of a share, `sqrt(p (1 - p) / N)`, and `share_error` its
#' absolute value over 3, so that a share within 3 standard errors is within
#' budget, the threshold of the margin warning of subgroup tables. The cell
#' probabilities against the declared margins keep the deterministic budget
#' of `probability_error`. A constant covariate, whether a table covariate
#' constant in a cell or a further one declared with no spread (such as
#' `distr(qnorm, mean = 0, sd = 0)`), is judged by equality. A latent
#' correlation estimated from patient-level data, which [mlumr()] fits at
#' the three nodes of its sampling distribution, is judged at each node
#' (`node`; `NA` otherwise). `verdict` gains `cell_moments`,
#' `cell_resolution`, `cell_probabilities` and `cell_shares`. For data of
#' the second shape the arm's line in `rows` reads `points` `"joint
#' cells"` and holds the verdicts of its own cells. Earlier versions refused
#' joint arms.
#'
#' An error that should be a number and is not (`NaN`) is never left out:
#' the verdict it enters is `"not finite"`, so is the status of its row, and
#' check_integration() warns. `NA` marks a judgment that does not apply or
#' could not be formed (`"unavailable"`); an equality judged unequal is
#' `Inf`, beyond every budget.
#' @export
check_integration <- function(data, ..., cor = NULL, cor_adjust = NULL,
                              check_joint = TRUE, verbose = TRUE,
                              cor_mapping = NULL, cor_margins = NULL,
                              cor_repair = NULL) {
  .require_covariates(data, "check_integration",
                      "judges the integration over the covariates")
  .require_classic_shape(data, "check_integration")
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be an mlumr_data object", call. = FALSE)
  }
  .validate_flag(verbose, "verbose")
  .validate_flag(check_joint, "check_joint")
  if (!data$has_integration) {
    stop("No integration points found. Use add_integration() first.", call. = FALSE)
  }
  # Checked on the rows themselves, not on whether specifications were
  # stored: rows given as strata are never drawn, declared or not.
  .refuse_cor_all_strata(data, cor)
  if (.is_network_data(data)) {
    return(.check_integration_studies(data, list(...), cor, cor_adjust,
                                      check_joint, verbose, cor_mapping,
                                      cor_margins, cor_repair))
  }

  n_int_orig <- data$n_int
  n_int_double <- n_int_orig * 2

  # Compute stats at current resolution
  X_orig <- data$integration_points
  # Declared categorical groups are judged on their level codes. The points
  # must hold one level each: an impossible profile is an error, not a
  # verdict on accuracy.
  dots <- list(...)
  decl <- .categorical_split(dots, data$covariates)
  stored_groups <- .data_groups(data)
  if (!is.null(decl)) {
    .check_categorical_points(X_orig, decl$groups, "The integration points",
                              .point_weights(data$integration_counts))
  }
  given_groups <- decl$groups %||% list()
  if ((length(stored_groups) || length(given_groups)) &&
        !identical(unname(stored_groups), unname(given_groups))) {
    stop(sprintf(paste0(
      "The data were integrated with %s, and check_integration() is given ",
      "%s. Pass the distributions and declarations given to ",
      "add_integration()."
    ), .groups_text(stored_groups), .groups_text(decl$groups)),
    call. = FALSE)
  }
  groups <- decl$groups %||% list()
  ds_dots <- if (length(groups)) decl$ds else dots
  # Checked above, before the declarations are compared, so that points
  # drawn without the declaration are named for what they hold.
  X_orig <- .collapse_points(X_orig, groups)
  cov_names <- dimnames(X_orig)[[3]]
  n_agd <- dim(X_orig)[1]

  stats_orig <- .int_stats(X_orig, cov_names, n_agd, data$integration_counts)

  # The mapping the points were built under; data stored by an earlier
  # version were built by the legacy maps.
  stored <- data$integration_specs$studies[[1L]]
  .warn_upper_tail_replay(.stored_upper_tail(data), paste0(
    "check_integration() draws the doubled grid on the lower tail, so the ",
    "correlations of the two grids differ in sign for those covariates."
  ))
  stored_mapping <- if (is.null(stored)) "legacy" else .spec_mapping(stored)
  mapping <- if (is.null(cor_mapping)) {
    stored_mapping
  } else {
    .copula_choice(cor_mapping, c("exact", "legacy"), "cor_mapping")
  }
  repair <- if (mapping == "legacy") {
    "none"
  } else {
    cor_repair %||% stored$cor_repair %||% "none"
  }
  # Re-run at doubled resolution (temporarily), under the construction the
  # points were built under.
  construction <- .spec_construction(data$integration_specs)
  data_copy <- data
  data_copy$has_integration <- FALSE
  # Reuse the correlation the original integration used unless overridden:
  # under the exact maps, the latent matrix the points were drawn from.
  replay_latent <- mapping == "exact" && is.null(cor) &&
    stored_mapping == "exact" && !is.null(data$int_copula_cor)
  data_doubled <- suppressMessages(suppressWarnings(
    if (replay_latent) {
      add_integration(data_copy, n_int = n_int_double,
                      cor = data$int_copula_cor, cor_adjust = "none",
                      cor_mapping = "exact", verbose = FALSE,
                      construction = construction, ...)
    } else {
      add_integration(data_copy, n_int = n_int_double,
                      cor = cor %||% data$int_cor,
                      cor_adjust = cor_adjust %||% data$int_cor_adjust,
                      cor_mapping = mapping, cor_margins = cor_margins,
                      cor_repair = repair, verbose = FALSE,
                      construction = construction, ...)
    }
  ))
  X_double <- .collapse_checked(data_doubled$integration_points, groups,
                                "The points of the doubled grid",
                                .point_weights(data_doubled$integration_counts))
  stats_double <- .int_stats(X_double, cov_names, n_agd,
                             data_doubled$integration_counts)

  # The mean denominator includes the SD so a near-zero target mean does not
  # inflate the relative difference.
  rel_diff_mean <- abs(stats_orig$mean - stats_double$mean) /
    (abs(stats_double$mean) + abs(stats_double$sd) + 1e-8)
  rel_diff_sd <- abs(stats_orig$sd - stats_double$sd) /
    (abs(stats_double$sd) + 1e-8)

  agd <- data$agd$data
  # The target SD comes from the declared distribution: sqrt(m * (1 - m)) for
  # a binary margin, whatever `_sd` column the AgD carries, and the declared
  # SD column otherwise.
  dtypes <- do.call(
    get_distribution_type,
    c(ds_dots, list(data = .drawn_type_rows(agd, .strata_rows_of(data))))
  )
  target_mean <- target_sd <- numeric(nrow(stats_orig))
  for (i in seq_len(nrow(stats_orig))) {
    cov <- stats_orig$covariate[i]
    row <- stats_orig$agd_row[i]
    # A categorical group reports no summary of its level code.
    mean_col <- agd[[paste0(cov, "_mean")]]
    target_mean[i] <- if (is.null(mean_col)) NA_real_ else
      as.numeric(mean_col[row])
    sd_col <- paste0(cov, "_sd")
    is_binary <- isTRUE(unname(dtypes[cov]) == "binary")
    target_sd[i] <- if (is_binary) {
      if (isTRUE(target_mean[i] >= 0 && target_mean[i] <= 1)) {
        sqrt(target_mean[i] * (1 - target_mean[i]))
      } else {
        NA_real_
      }
    } else if (sd_col %in% names(agd)) {
      as.numeric(agd[[sd_col]][row])
    } else {
      NA_real_
    }
  }
  # A row of a subgroup table carries its arm's summaries and is drawn given
  # its condition, so they are not its targets; its resolution is compared.
  conditional <- stats_orig$agd_row %in% .subgroup_rows(agd)
  target_mean[conditional] <- NA_real_
  target_sd[conditional] <- NA_real_
  target_scale <- abs(target_mean) +
    ifelse(is.finite(target_sd), abs(target_sd), 0) + 1e-8
  target_diff_mean <- abs(stats_orig$mean - target_mean) / target_scale
  # A declared SD of a continuous covariate is a sample SD. A row given as
  # strata holds its patients, so its SD is compared on the same
  # denominator, N - 1; a grid stands for a distribution and keeps its
  # population SD, as does every binary margin.
  n_row <- .grid_row_patients(data$integration_counts, n_agd)
  binary <- vapply(stats_orig$covariate, function(cv) {
    isTRUE(unname(dtypes[cv]) == "binary")
  }, logical(1))
  N <- n_row[stats_orig$agd_row]
  sample_sd <- !binary & is.finite(N) & N > 1
  sd_for_target <- stats_orig$sd
  sd_for_target[sample_sd] <- sd_for_target[sample_sd] *
    sqrt(N[sample_sd] / (N[sample_sd] - 1))
  target_diff_sd <- abs(sd_for_target - target_sd) /
    (abs(target_sd) + 1e-8)

  # The declared distributions of the stored specification (or, for data
  # stored without one, those given in `...`) judged by the budgets of
  # `.grid_budget`: the grid against them, and they against the summaries.
  specs <- data$integration_specs %||% list(studies = list(list(
    study = "AgD", rows = seq_len(n_agd), ds = ds_dots[cov_names],
    cor_adjust = data$int_cor_adjust, copula_cor = data$int_copula_cor,
    cor = data$int_cor
  )))
  judged <- .margin_judgments(X_orig, agd, specs, .strata_rows_of(data))
  key <- paste(stats_orig$agd_row, stats_orig$covariate)
  at <- if (is.null(judged)) integer(0) else
    match(key, paste(judged$agd_row, judged$covariate))
  pick <- function(col) {
    if (is.null(judged)) rep(NA_real_, length(key)) else judged[[col]][at]
  }
  sd_declared <- pick("declared_sd")
  # Resolution in the same units: the difference between the grids over the
  # budget, a binary prevalence over the sum of the two grids' rounding.
  scale_res <- ifelse(is.finite(sd_declared) & sd_declared > 0, sd_declared,
                      stats_double$sd)
  res_ratio <- ifelse(
    binary,
    abs(stats_orig$mean - stats_double$mean) / (0.75 / n_int_orig),
    pmax(abs(stats_orig$mean - stats_double$mean) /
           (.grid_budget$mean * scale_res),
         abs(stats_orig$sd - stats_double$sd) / (.grid_budget$sd * scale_res))
  )
  res_ratio <- .group_resolution(res_ratio, stats_orig, groups, X_orig,
                                 X_double, data$integration_counts,
                                 data_doubled$integration_counts, n_int_orig)
  res_ratio[!is.finite(res_ratio)] <- NA_real_

  result <- data.frame(
    covariate = stats_orig$covariate,
    agd_row = stats_orig$agd_row,
    mean_current = round(stats_orig$mean, 6),
    mean_doubled = round(stats_double$mean, 6),
    rel_diff_mean = round(rel_diff_mean, 6),
    mean_target = round(target_mean, 6),
    rel_diff_mean_target = round(target_diff_mean, 6),
    sd_current = round(stats_orig$sd, 6),
    sd_doubled = round(stats_double$sd, 6),
    rel_diff_sd = round(rel_diff_sd, 6),
    sd_target = round(target_sd, 6),
    rel_diff_sd_target = round(target_diff_sd, 6),
    mean_declared = round(pick("declared_mean"), 6),
    sd_declared = round(sd_declared, 6),
    resolution_error = round(res_ratio, 4),
    grid_error = round(pick("grid_error"), 4),
    declaration_error = round(pick("declaration_error"), 4),
    stringsAsFactors = FALSE
  )

  # An infinite error (a declared distribution without a finite mean and
  # SD) is beyond budget, not missing.
  max_known <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  # Under the ranked construction a binary or categorical margin sits on the
  # lattice of its midpoint quantiles: each grid is within 1 / (2 n_int) of
  # the declared mass (1 / (4 n_int) for the doubled one), so their
  # difference is within 3 / (4 n_int) by construction and its error stays
  # near the same fraction of the budget at every n_int. It says nothing of
  # resolution, so the line reads the other margins; the level masses of the
  # discrete ones are judged against their declarations (the grid line).
  # Under the legacy construction no such bound holds and every margin is
  # read.
  lattice <- identical(construction, "ranked") &
    (binary | stats_orig$covariate %in% names(groups))
  max_diff <- max_known(res_ratio[!lattice])
  # Judged before rounding: the table rounds what it displays.
  max_grid <- max_known(pick("grid_error"))
  max_declared <- max_known(pick("declaration_error"))

  if (verbose) {
    cat(sprintf("Integration check: n_int = %d vs %d\n", n_int_orig, n_int_double))
    cat("Errors in units of the accuracy budget (within budget at 1 or below):",
        "a binary prevalence\nor cumulative probability of a count within",
        "1 / (2 n_int), a mean within 0.01 SD,\nan SD within 0.02 SD.\n")
    budget_line <- function(what, v) {
      if (is.na(v)) {
        cat(sprintf("%s: not available (no finite comparison).\n", what))
      } else {
        cat(sprintf("%s: %.3f%s\n", what, v,
                    if (v > 1 + 1e-9) " (beyond budget)" else ""))
      }
    }
    if (any(lattice) && all(lattice)) {
      cat(paste0(
        "Resolution: not measured, every margin is binary or categorical. ",
        "Their two grids\ndiffer only by rounding, within 3 / (4 n_int) by ",
        "construction; their level masses\nare judged against the ",
        "declarations below.\n"
      ))
    } else {
      budget_line(paste(
        if (any(lattice)) "Resolution of the other margins," else "Resolution,",
        "largest difference between the two grids"
      ), max_diff)
      if (any(lattice)) {
        cat(paste0(
          "Binary and categorical margins are left out of that line: their ",
          "two grids differ only\nby rounding, within 3 / (4 n_int) by ",
          "construction; their level masses are judged\nagainst the ",
          "declarations below.\n"
        ))
      }
    }
    if (any(conditional)) {
      cat("Rows of subgroup tables are drawn given their conditions: their",
          "declared arm\nsummaries are not their targets, and only their",
          "resolution is compared.\n")
    }
    budget_line("Grid against the declared distributions, largest error",
                max_grid)
    budget_line(paste("Declared distributions against the reported",
                      "summaries, largest departure"), max_declared)
    if (is.finite(max_grid) && max_grid > 1 + 1e-9) {
      cat("Increase n_int; a margin with a heavy tail may need many more",
          "points.\n")
    }
  }

  # A verdict needs a comparison: an all-NA maximum is "unavailable".
  out <- list(
    marginals = result,
    verdict = list(
      resolution = .moment_verdict(max_diff, 1 + 1e-9, "stable"),
      target_moments = .moment_verdict(max_grid, 1 + 1e-9, "close"),
      declaration = .moment_verdict(max_declared, 1 + 1e-9, "close")
    )
  )

  if (isTRUE(check_joint) && length(cov_names) >= 2L) {
    # Measure the realized correlation on the method that defined the target,
    # and put a caller-supplied matrix in covariate order first.
    cor_target <- if (is.null(cor)) {
      data$int_cor
    } else if (length(groups)) {
      .validate_integration_cor(.categorical_cor(cor, cov_names, groups),
                                length(cov_names), cov_names = cov_names)
    } else {
      .validate_integration_cor(cor, length(cov_names), cov_names = cov_names)
    }
    target_method <- cor_adjust %||% data$int_cor_adjust %||% "pearson"
    latent_target <- identical(target_method, "none")
    latent <- implied <- NULL
    if (mapping == "exact" && !latent_target) {
      # The target of a drawn row is the correlation the latent matrix used
      # implies at that row's margins, on the scale of the correlation the
      # latent matrix was mapped from.
      latent <- data_doubled$int_copula_cor
      targets <- .exact_row_targets(latent, ds_dots, dtypes, agd,
                                    target_method, .strata_rows_of(data),
                                    .subgroup_rows(agd))
      implied <- targets$implied
    } else if (latent_target) {
      # A latent matrix under `cor_adjust = "none"` is not what the realized
      # covariate-scale correlation estimates, so it is not compared.
      target_method <- "pearson"
      cor_target <- NULL
    }
    cor_result <- .int_cor_stats(X_orig, X_double, cov_names, n_agd,
                                 cor_target = cor_target,
                                 cor_method = target_method,
                                 counts = data$integration_counts,
                                 counts_double = data_doubled$integration_counts,
                                 latent = latent, implied = implied)
    if (!is.null(cor_result$diff$abs_diff_target)) {
      conditional_pair <- cor_result$diff$agd_row %in% .subgroup_rows(agd)
      cor_result$diff$abs_diff_target[conditional_pair] <- NA_real_
      cor_result$exact$abs_diff_target[conditional_pair] <- NA_real_
    }
    # The maxima run over the pairs with a correlation to realize; the rest
    # are counted and named.
    pairs <- .int_cor_pair_status(cor_result$diff, stats_orig, target_sd)
    applicable <- cor_result$exact[pairs$applicable, , drop = FALSE]
    max_cor_diff <- .max_finite(applicable$abs_diff)
    compared_target <- !is.null(cor_target) || !is.null(implied)
    max_target_cor_diff <- if (!compared_target) NA_real_ else
      .max_finite(applicable$abs_diff_target)
    # Drawn rows whose target could not be resolved (a margin whose levels
    # cannot be read) are named and leave the verdict partial.
    unresolved <- if (is.null(implied)) NULL else targets$unresolved
    if (verbose) {
      if (is.na(max_cor_diff)) {
        cat("Joint resolution: not available (no finite comparison).\n")
      } else {
        cat(sprintf("Joint: max |cor(current) - cor(doubled)|: %.4f\n",
                    max_cor_diff))
        if (max_cor_diff > .grid_budget$cor) {
          cat("Pairwise correlations differ by more than 0.02 between",
              "resolutions.\n")
        } else {
          cat("Joint resolution within the budget of 0.02.\n")
        }
        cat("The realized correlation of a discrete and a continuous margin",
            "converges slowly as\nn_int grows; a larger n_int is the",
            "remedy for a pair outside the budget.\n")
      }
      nominal <- .nominal_groups(groups)
      if (latent_target && length(nominal) &&
            length(setdiff(cov_names, nominal)) < 2L) {
        # Every pair holds a nominal group: "none" is stored, not declared.
        cat(sprintf(paste0(
          "Target correlation: not compared. %s %s nominal ",
          "(`ordered = FALSE`) and drawn independently of the other ",
          "covariates.\nnominal_independence() measures the association this ",
          "sets aside in the patient-level data.\n"
        ), .name_list(nominal), if (length(nominal) > 1L) "are" else "is"))
      } else if (latent_target) {
        cat("Target correlation: not compared. `cor_adjust = \"none\"` declares",
            "a latent Gaussian-copula matrix, which the realized covariate-scale",
            "correlation does not estimate.\n")
      } else if (!is.null(implied) && !is.na(max_target_cor_diff)) {
        cat(sprintf(paste0("Target (%s, implied by the copula correlation at ",
                           "each row's margins): max |cor(doubled) - ",
                           "cor_implied|: %.4f\n"),
                    target_method, max_target_cor_diff))
      } else if (!is.null(cor_target) && !is.na(max_target_cor_diff)) {
        cat(sprintf("Target (%s): max |cor(doubled) - cor_target|: %.4f\n",
                    target_method, max_target_cor_diff))
      } else if (compared_target) {
        cat("Target correlation: not available (no finite comparison).\n")
      }
      if (length(unresolved) && nrow(unresolved)) {
        cat(sprintf("Target not resolved, so not compared: %s.\n",
                    paste(sprintf("%s (row %s: %s)", unresolved$pair,
                                  .agd_row_text(agd, unresolved$agd_row),
                                  unresolved$reason),
                          collapse = "; ")))
      }
      if (nrow(pairs$omitted)) {
        cat(sprintf(paste0("Pairs measured: %d of %d on the doubled grid, %d ",
                           "of %d between resolutions. Not measured: %s. ",
                           "A maximum above is over the measured pairs ",
                           "only.\n"),
                    pairs$measured, pairs$expected,
                    pairs$measured_resolution, pairs$expected,
                    paste(sprintf("%s (row %s, %s)", pairs$omitted$pair,
                                  .agd_row_text(agd, pairs$omitted$agd_row),
                                  pairs$omitted$reason),
                          collapse = "; ")))
      }
      if (nrow(pairs$not_applicable)) {
        na_rows <- .agd_row_text(agd, pairs$not_applicable$agd_row)
        cat(sprintf(paste0("Pairs with a margin declared without variance, ",
                           "which have no correlation to realize: %s.\n"),
                    paste(sprintf("%s (row %s)", pairs$not_applicable$pair,
                                  na_rows),
                          collapse = "; ")))
      }
    }
    # `partial`: the measured pairs passed and some pair was not measured.
    qualify <- function(verdict, pass, measured) {
      if (identical(verdict, pass) && measured < pairs$expected) {
        "partial"
      } else {
        verdict
      }
    }
    out$verdict$target_correlation <- if (!compared_target) {
      "unavailable"
    } else {
      qualify(.moment_verdict(max_target_cor_diff, .grid_budget$cor, "close"),
              "close",
              pairs$measured - if (length(unresolved)) nrow(unresolved) else 0L)
    }
    out$verdict$resolution_correlation <- qualify(
      .moment_verdict(max_cor_diff, .grid_budget$cor, "stable"), "stable",
      pairs$measured_resolution
    )
    out$correlations <- cor_result$diff
    if (!is.null(implied)) pairs$unresolved <- unresolved
    out$correlation_pairs <- pairs
  }
  out <- .with_nominal_check(out, data, groups, verbose)
  # Data with subgroup tables: each table's rows also by their positions in
  # the data as given.
  if (!is.null(agd[[".input_row"]])) {
    out$marginals <- .with_input_row(out$marginals, agd)
    out$correlations <- .with_input_row(out$correlations, agd)
    for (k in c("omitted", "not_applicable", "unresolved")) {
      if (!is.null(out$correlation_pairs[[k]])) {
        out$correlation_pairs[[k]] <- .with_input_row(
          out$correlation_pairs[[k]], agd
        )
      }
    }
  }

  # The cells of joint arms, judged as rows.
  # Under choices of the call, those of the doubled grid just drawn.
  chosen <- !replay_latent &&
    !(is.null(cor) && is.null(cor_adjust) && is.null(cor_mapping) &&
        is.null(cor_margins) && is.null(cor_repair))
  out <- .with_joint_cell_checks(out, data, if (chosen) data_doubled)
  if (verbose) .print_joint_cells(out)
  .warn_not_finite(out)
  invisible(out)
}

#' How far the patient-level data agree with a nominal group's independence
#'
#' A nominal group is integrated as independent of the other covariates:
#' the table of [nominal_independence()] is added to the result and printed,
#' and each clear association warned of. Used by both shapes of
#' check_integration().
#' @noRd
.with_nominal_check <- function(out, data, groups, verbose) {
  if (!length(.nominal_groups(groups))) return(out)
  independence <- .data_independence(data)
  .warn_nominal_association(independence)
  out$nominal_independence <- independence
  if (verbose && !is.null(independence)) {
    tested <- independence[!is.na(independence$effect), , drop = FALSE]
    if (nrow(tested)) {
      cat("Nominal groups against the other covariates in the patient-level",
          "data:\n", paste(sprintf("  %s ~ %s%s: %s%s\n", tested$group,
                                   tested$covariate,
                                   ifelse(tested$test == "table", "",
                                          sprintf(" (%s)", tested$test)),
                                   .independence_effect_text(tested),
                                   .independence_strata_text(tested)),
                           collapse = ""), sep = "")
    }
  }
  out
}


#' The resolution error of each declared categorical group's level code
#'
#' The largest difference of a cumulative probability of the code between
#' the grid and the doubled grid, over the sum of the two grids' rounding,
#' `3 / (4 n_int)`. Each grid's points weigh what the row integrates over:
#' equally on a drawn row, by their counts on a row given as strata, whose
#' padding has none. Used by both shapes of check_integration().
#' @param res_ratio The resolution errors of the rows of `stats_orig`; the
#'   entries of the groups are replaced.
#' @param counts,counts_double `integration_counts` of the two grids.
#' @noRd
.group_resolution <- function(res_ratio, stats_orig, groups, X_orig,
                              X_double, counts, counts_double, n_int) {
  w_orig <- .point_weights(counts)
  w_double <- .point_weights(counts_double)
  cdf <- function(x, w, k) if (is.null(w)) mean(x <= k) else sum(w * (x <= k))
  for (i in which(stats_orig$covariate %in% names(groups))) {
    v <- stats_orig$covariate[[i]]
    r <- stats_orig$agd_row[[i]]
    lv <- seq_along(groups[[v]]$indicators) - 1
    f_o <- vapply(lv, function(k) cdf(X_orig[r, , v], w_orig[r, ], k), 0)
    f_d <- vapply(lv, function(k) cdf(X_double[r, , v], w_double[r, ], k), 0)
    res_ratio[[i]] <- max(abs(f_o - f_d)) / (0.75 / n_int)
  }
  res_ratio
}


#' Add `input_row` beside `agd_row`: the row's position in the data as given
#' @noRd
.with_input_row <- function(df, agd) {
  if (is.null(df) || !"agd_row" %in% names(df)) return(df)
  at <- seq_len(match("agd_row", names(df)))
  cbind(df[at], input_row = .agd_input_rows(agd, df$agd_row), df[-at])
}


#' Pairwise-correlation diagnostics for integration points
#' @return A list of `diff`, the table of the pairs, rounded, and `exact`,
#'   its two differences before rounding, by which they are judged.
#' @noRd
.int_cor_stats <- function(X_orig, X_double, cov_names, n_agd, cor_target = NULL,
                           cor_method = "pearson", counts = NULL,
                           counts_double = NULL, latent = NULL,
                           implied = NULL) {
  K <- length(cov_names)
  pairs <- utils::combn(seq_len(K), 2, simplify = FALSE)
  rows <- exact <- vector("list", length(pairs) * n_agd)
  idx <- 1L
  for (k in seq_len(n_agd)) {
    Xo <- X_orig[k, , , drop = FALSE]
    Xd <- X_double[k, , , drop = FALSE]
    dim(Xo) <- dim(X_orig)[2:3]
    dim(Xd) <- dim(X_double)[2:3]
    colnames(Xo) <- cov_names
    colnames(Xd) <- cov_names
    # Measured on the method the target was measured on; a row given as
    # strata weighs its points by their counts, its padding not at all.
    cor_o <- .grid_cor(Xo, counts[k, ], cor_method)
    cor_d <- .grid_cor(Xd, counts_double[k, ], cor_method)
    for (ij in pairs) {
      i <- ij[[1L]]
      j <- ij[[2L]]
      rho_o <- cor_o[i, j]
      rho_d <- cor_d[i, j]
      rho_t <- if (!is.null(cor_target)) cor_target[i, j] else NA_real_
      # Under the exact maps the target of a drawn row is the correlation
      # the latent matrix implies at the row's margins.
      rho_i <- if (!is.null(implied)) implied[k, i, j] else NA_real_
      rho_l <- if (!is.null(latent)) latent[i, j] else NA_real_
      compared <- if (!is.null(implied) && attr(implied, "drawn")[k]) rho_i else
        rho_t
      rows[[idx]] <- data.frame(
        agd_row = k,
        # `pair` is a label; `covariate_1` and `covariate_2` identify the members.
        covariate_1 = cov_names[i],
        covariate_2 = cov_names[j],
        pair = sprintf("%s~%s", cov_names[i], cov_names[j]),
        cor_method = cor_method,
        cor_current = round(rho_o, 4),
        cor_doubled = round(rho_d, 4),
        cor_target = round(rho_t, 4),
        cor_latent = round(rho_l, 4),
        cor_implied = round(rho_i, 4),
        abs_diff = round(abs(rho_o - rho_d), 4),
        abs_diff_target = round(abs(rho_d - compared), 4),
        stringsAsFactors = FALSE
      )
      exact[[idx]] <- data.frame(abs_diff = abs(rho_o - rho_d),
                                 abs_diff_target = abs(rho_d - compared))
      idx <- idx + 1L
    }
  }
  list(diff = do.call(rbind, rows), exact = do.call(rbind, exact))
}


#' The correlation of one row's points
#'
#' Unweighted on a row without strata (`w` `NULL` or `NA`). On a row given
#' as strata, the correlation of its patients: Pearson's of the points
#' weighted by their counts, Spearman's of the mid-ranks the patients would
#' have, so both equal the correlation of the table expanded patient by
#' patient.
#' @noRd
.grid_cor <- function(x, w, method) {
  if (is.null(w) || is.na(w[1L])) {
    return(suppressWarnings(stats::cor(x, method = method)))
  }
  x <- x[w > 0, , drop = FALSE]
  w <- w[w > 0]
  if (method == "spearman") {
    ranks <- apply(x, 2L, function(v) {
      vapply(v, function(u) sum(w[v < u]) + (sum(w[v == u]) + 1) / 2,
             numeric(1))
    })
    x <- matrix(ranks, ncol = ncol(x), dimnames = dimnames(x))
  }
  m <- colSums(x * w) / sum(w)
  d <- sweep(x, 2L, m)
  v <- crossprod(d * sqrt(w))
  out <- suppressWarnings(v / sqrt(outer(diag(v), diag(v))))
  out[!is.finite(out)] <- NA_real_
  out
}


#' Which correlation pairs were measured, and why the others were not
#'
#' @param diff The pair table from [.int_cor_stats()].
#' @param stats The marginal statistics of the current grid.
#' @param target_sd Declared target SDs, one per row of `stats`.
#' @return List with `expected` (pairs that have a correlation to realize),
#'   `measured` and `measured_resolution` (how many had a finite correlation on
#'   the doubled grid, and on both grids), `omitted` (the expected pairs that
#'   fell short, with a reason), `not_applicable` (pairs in which a margin is
#'   declared with no variance) and `applicable`, the logical vector the
#'   maxima are taken over.
#' @noRd
.int_cor_pair_status <- function(diff, stats, target_sd) {
  degenerate <- vapply(seq_len(nrow(diff)), function(i) {
    members <- c(diff$covariate_1[i], diff$covariate_2[i])
    rows <- stats$covariate %in% members & stats$agd_row == diff$agd_row[i]
    any(is.finite(target_sd[rows]) & target_sd[rows] == 0)
  }, logical(1))
  applicable <- !degenerate
  measured <- applicable & is.finite(diff$cor_doubled)
  measured_resolution <- applicable & is.finite(diff$abs_diff)
  short <- applicable & !(measured & measured_resolution)
  omitted <- diff[short, c("agd_row", "pair"), drop = FALSE]
  omitted$reason <- ifelse(measured[short], "constant_on_current_grid",
                           "constant_on_grid")
  rownames(omitted) <- NULL
  not_applicable <- diff[degenerate, c("agd_row", "pair"), drop = FALSE]
  rownames(not_applicable) <- NULL
  list(expected = sum(applicable), measured = sum(measured),
       measured_resolution = sum(measured_resolution), omitted = omitted,
       not_applicable = not_applicable, applicable = applicable)
}


#' Patients of each aggregate row given as strata, `NA` for the others
#' @noRd
.grid_row_patients <- function(counts, n_agd) {
  if (is.null(counts)) return(rep(NA_real_, n_agd))
  rowSums(counts)
}


#' Compute summary statistics for integration points
#'
#' The SD is the population one: the grid represents a distribution rather
#' than sampling it, and a sample SD carries a `sqrt(m / (m - 1))` factor
#' that no target shares.
#' @noRd
.int_stats <- function(X_int, cov_names, n_agd, counts = NULL) {
  # A row given as strata weighs its points by their counts.
  w <- .point_weights(counts)
  rows <- vector("list", n_agd * length(cov_names))
  idx <- 1
  for (k in seq_len(n_agd)) {
    for (j in seq_along(cov_names)) {
      vals <- X_int[k, , j]
      m <- if (is.null(w)) mean(vals) else sum(w[k, ] * vals)
      v <- if (is.null(w)) mean((vals - m)^2) else sum(w[k, ] * (vals - m)^2)
      rows[[idx]] <- data.frame(
        covariate = cov_names[j], agd_row = k, mean = m, sd = sqrt(v),
        stringsAsFactors = FALSE
      )
      idx <- idx + 1
    }
  }
  do.call(rbind, rows)
}


#' Largest finite value, or NA when there is none
#'
#' `max(x, na.rm = TRUE)` returns `-Inf` for an all-missing vector.
#' @noRd
.max_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}


#' Turn a difference into a verdict, keeping "not measured" distinct from "close"
#' @noRd
.moment_verdict <- function(value, threshold, pass) {
  if (is.na(value)) {
    "unavailable"
  } else if (value <= threshold) {
    pass
  } else {
    "review"
  }
}


#' Integration points for data with more treatments, studies or sources
#'
#' One set of points per aggregate study, each from that study's
#' specification (see the details of [add_integration()]). The arguments are
#' those of [add_integration()], with `ds` the list of `...`.
#' @return `data` with:
#'   \describe{
#'     \item{`integration_points`}{Numeric array `[n_agd_rows, n_int, n_cov]`,
#'       rows in the order of `data$agd$data`, third dimension named by
#'       covariate in `data$covariates` order.}
#'     \item{`n_int`}{Integer.}
#'     \item{`has_integration`}{`TRUE`.}
#'     \item{`int_cor`, `int_copula_cor`, `int_cor_adjust`}{`NULL`: with
#'       several studies these are per study, in `integration_specs`.}
#'     \item{`integration_specs`}{A list: `n_int` (integer) and `studies`, a
#'       list named by aggregate study label, in the order of the `studies`
#'       table, whose elements are lists with `study` (label), `rows`
#'       (integer rows of `data$agd$data`), `ds` (named list of `distr()`
#'       objects, in covariate order), `cor_source` (`"ipd_within_study"`:
#'       the size-weighted average of the within-study correlations of the
#'       patient-level studies; `"user"`; `"identity"`: no patient-level data;
#'       `"single_covariate"`), `cor_adjust` (`"spearman"`, `"pearson"` or
#'       `"none"`), `cor` (covariate-scale matrix with dimnames) and
#'       `copula_cor` (the Gaussian-copula matrix the points were drawn
#'       with).}
#'   }
#' @noRd
.add_integration_network <- function(data, n_int, cor, cor_adjust, verbose,
                                     ds, by_study,
                                     copula_args = .check_copula_args(
                                       "legacy", NULL, "none"
                                     ),
                                     construction = "ranked") {
  covs <- data$covariates
  n_cov <- length(covs)
  # Categorical groups (categorical()) are drawn as one dimension each, their
  # level code, and expanded to their indicators at the end.
  decl <- .categorical_split(ds, covs, require_all = FALSE)
  groups <- decl$groups %||% list()
  .refuse_categorical_legacy(groups, construction, copula_args$mapping)
  .check_categorical_tables(data, groups)
  .check_categorical_strata(data, groups)
  if (length(groups)) ds <- decl$ds
  draw <- .draw_names(covs, groups)
  n_draw <- length(draw)
  keep <- setdiff(draw, .nominal_groups(groups))
  .validate_integration_args(data, n_int, cor_adjust, verbose, ds,
                             require_ds = FALSE)
  n_int <- as.integer(n_int)
  agd <- data$agd$data
  if (is.null(agd) || !nrow(agd)) {
    stop("These data have no aggregate rows to integrate over: integration ",
         "points describe the covariate distributions of aggregate studies, ",
         "and every study here has patient-level data. mlumr() does not fit ",
         "such data; see ?mlumr.", call. = FALSE)
  }
  agd_studies <- data$studies$study[data$studies$type == "agd"]
  unknown_ds <- setdiff(names(ds), draw)
  if (length(unknown_ds)) {
    stop(sprintf("Unknown covariates: %s", paste(unknown_ds, collapse = ", ")),
         call. = FALSE)
  }
  by_study <- .categorical_by_study(by_study, groups)
  by_study <- .check_by_study(by_study, agd_studies, draw, verbose)
  cor_by_study <- .check_cor_by_study(cor, agd_studies)
  mapping <- copula_args$mapping
  repair <- copula_args$repair
  exact <- mapping == "exact"
  ipd_draw <- .categorical_ipd(data$ipd$data, groups)
  .suggest_categorical(data$ipd$data, intersect(draw, covs), verbose)
  set_aside <- FALSE
  if (exact) {
    margins_by_study <- .check_cor_margins(
      .categorical_cor_margins(copula_args$margins, groups), keep,
      agd_studies,
      names(Filter(Negate(is.null), cor_by_study)),
      is.list(cor) && !is.data.frame(cor)
    )
    # Patient-level estimates by the declared types they depend on, shared
    # by the studies whose types agree.
    cache <- new.env(parent = emptyenv())
    sources <- NULL
  }

  .warn_integration_size(n_int, n_draw)
  pooled <- NULL
  studies <- list()
  skip <- .strata_rows_of(data)
  for (s in agd_studies) {
    rows <- which(agd[[".study"]] == s)
    ds_s <- ds
    ds_s[names(by_study[[s]])] <- by_study[[s]]
    # A study whose rows are all given as strata draws nothing: it needs no
    # distribution and no correlation.
    if (all(rows %in% skip)) {
      studies[[s]] <- list(study = s, rows = rows, ds = NULL,
                           cor_source = "strata", cor_adjust = NULL,
                           cor = NULL, copula_cor = NULL,
                           cor_mapping = mapping)
      # Its strata hold the group's levels (checked above), and the
      # declaration is stored as for every other study, for the readers
      # that enforce or report it.
      if (length(groups)) studies[[s]]$categorical <- groups
      next
    }
    missing <- setdiff(draw, names(ds_s))
    if (length(missing)) {
      stop(sprintf(paste0("Missing distribution specifications for study ",
                          "%s: %s. Give them in `...` or in `by_study`."),
                   s, paste(missing, collapse = ", ")), call. = FALSE)
    }
    ds_s <- ds_s[draw]
    ds_s <- .read_lower_tail(ds_s, agd[setdiff(rows, skip), , drop = FALSE],
                             sprintf(" in study %s", s))
    ds_s <- .store_distrs(ds_s, names(agd))
    if (length(groups)) {
      drawn_s <- setdiff(rows, skip)
      .check_categorical_rows(groups, ds_s, agd[drawn_s, , drop = FALSE],
                              .agd_row_text(agd, drawn_s), verbose,
                              sprintf(" in study %s", s))
    }
    cor_s <- cor_by_study[[s]]
    if (n_draw == 1L) {
      source <- "single_covariate"
      cor_s <- matrix(1, dimnames = list(draw, draw))
      adjust <- "none"
    } else if (!is.null(cor_s)) {
      source <- "user"
      if (length(groups)) {
        cor_s <- .categorical_cor(cor_s, draw, groups,
                                  sprintf(" for study %s", s))
      }
      cor_s <- .validate_integration_cor(cor_s, n_draw, cov_names = draw)
      adjust <- cor_adjust %||% "pearson"
    } else if (is.null(data$ipd$data) || !nrow(data$ipd$data)) {
      source <- "identity"
      cor_s <- diag(n_draw)
      adjust <- "none"
    } else if (exact) {
      source <- "ipd_within_study"
      if (is.null(sources)) {
        mlumr_message("Computing the within-study correlation of the ",
                      "patient-level studies...", verbose = verbose)
        sources <- .ipd_cor_sources(ipd_draw, keep, TRUE)
        set_aside <- TRUE
      }
      cor_s <- NULL
    } else {
      source <- "ipd_within_study"
      adjust <- cor_adjust %||% "spearman"
      pooled <- pooled %||% .pooled_within_study_cor(
        data$ipd$data, covs, if (adjust == "none") "pearson" else adjust,
        verbose
      )
      cor_s <- pooled
    }
    type_rows <- .drawn_type_rows(agd[rows, , drop = FALSE],
                                  which(rows %in% skip))
    if (n_draw == 1L) {
      copula <- list(copula_cor = matrix(1), unrepaired = matrix(1),
                     repairs = list(), source = list(type = source))
    } else if (exact && source %in% c("user", "ipd_within_study") &&
                 !length(keep)) {
      # Every dimension a nominal group: independent.
      copula <- list(copula_cor = diag(n_draw), unrepaired = diag(n_draw),
                     repairs = list(), source = list(type = "identity"),
                     cor = diag(n_draw), cor_adjust = "none")
      cor_s <- copula$cor
      adjust <- copula$cor_adjust
    } else if (exact && source %in% c("user", "ipd_within_study")) {
      # A nominal group is independent of the others: the copula is that
      # of the other dimensions, placed in the identity.
      copula <- .exact_copula(
        if (!is.null(cor_s)) {
          cor_s[match(keep, draw), match(keep, draw), drop = FALSE]
        },
        cor_adjust,
        margins_by_study[[s]], repair, ds_s[keep], keep,
        type_rows, sources = sources, cache = cache,
        where = sprintf(" for study %s", s), verbose = verbose
      )
      if (length(groups)) {
        for (m in c("cor", "copula_cor", "unrepaired")) {
          copula[[m]] <- .embed_cor(unname(copula[[m]]), keep, draw)
        }
      }
      cor_s <- copula$cor
      adjust <- copula$cor_adjust
    } else {
      copula <- .legacy_copula(cor_s, adjust, ds_s, draw, type_rows)
      if (length(groups)) {
        dimnames(copula$copula_cor) <- list(draw, draw)
      }
      copula$source <- if (exact) list(type = source)
    }
    dimnames(cor_s) <- list(draw, draw)
    studies[[s]] <- list(study = s, rows = rows, ds = ds_s, cor_source = source,
                         cor_adjust = adjust, cor = cor_s,
                         copula_cor = copula$copula_cor,
                         cor_mapping = mapping,
                         copula_cor_unrepaired = copula$unrepaired,
                         repairs = copula$repairs,
                         cor_repair = repair, source = copula$source)
    # The declared categorical groups, by value, where there are any.
    if (length(groups)) studies[[s]]$categorical <- groups
  }
  if (any(vapply(studies, function(x) x$cor_source == "identity", logical(1)))) {
    mlumr_message(
      "There are no patient-level data to estimate the correlation of the ",
      "covariates from, so they are taken as independent in each aggregate ",
      "study. Give `cor` to change this.", verbose = verbose
    )
  }

  points <- array(NA_real_, dim = c(nrow(agd), n_int, n_cov),
                  dimnames = list(NULL, NULL, covs))
  for (st in studies) {
    if (identical(st$cor_source, "strata")) {
      points[st$rows, , ] <- 0
      next
    }
    u <- .generate_copula_uniforms(n_int, n_draw, st$copula_cor, draw,
                                   construction)
    one <- list(agd = list(data = agd[st$rows, , drop = FALSE]))
    points[st$rows, , ] <- .expand_points(.transform_integration_points(
      u, one, st$ds, draw, n_int, n_draw, skip = which(st$rows %in% skip),
      copula_cor = st$copula_cor, construction = construction,
      groups = groups
    ), groups, covs)
  }
  .check_subgroup_tables(data, ds_by_study = lapply(studies, function(st) {
    .covariate_distrs(st$ds, groups, covs)
  }))

  data <- .attach_integration_points(data, points, n_int, cor = NULL,
                                     copula_cor = NULL, cor_adjust = NULL)
  data$integration_specs <- .integration_specs(n_int, construction, draw,
                                               studies)
  data <- .store_nominal_independence(data, verbose, set_aside)
  data <- .attach_joint_cells(data)
  .warn_integration_accuracy(data, construction)
  mlumr_message(sprintf("Added %d integration points for each of %d aggregate studies",
                        n_int, length(studies)), verbose = verbose)
  data
}


#' Check `by_study`: a list named by aggregate study of `distr()` lists
#' @return `by_study`, or an empty list.
#' @noRd
.check_by_study <- function(by_study, agd_studies, covs, verbose) {
  if (is.null(by_study)) return(list())
  if (!is.list(by_study) || is.null(names(by_study)) ||
        any(!nzchar(names(by_study))) || anyDuplicated(names(by_study))) {
    stop("`by_study` must be a list named by aggregate study label.",
         call. = FALSE)
  }
  unknown <- setdiff(names(by_study), agd_studies)
  if (length(unknown)) {
    stop(sprintf(paste0("`by_study` names studies that are not aggregate ",
                        "studies of these data: %s. Aggregate studies: %s."),
                 paste(unknown, collapse = ", "),
                 paste(agd_studies, collapse = ", ")), call. = FALSE)
  }
  for (s in names(by_study)) {
    one <- by_study[[s]]
    if (!is.list(one) || !length(one)) {
      stop(sprintf("`by_study$%s` must be a named list of distr() calls.", s),
           call. = FALSE)
    }
    .validate_integration_args(list(), 1L, NULL, verbose, one,
                               require_ds = FALSE, check_data = FALSE)
    unknown_cov <- setdiff(names(one), covs)
    if (length(unknown_cov)) {
      stop(sprintf("`by_study$%s` names unknown covariates: %s.", s,
                   paste(unknown_cov, collapse = ", ")), call. = FALSE)
    }
  }
  by_study
}


#' Check `cor` for data of the second shape
#' @return A list named by aggregate study, `NULL` where the default applies.
#' @noRd
.check_cor_by_study <- function(cor, agd_studies) {
  out <- stats::setNames(vector("list", length(agd_studies)), agd_studies)
  if (is.null(cor)) return(out)
  if (!is.list(cor) || is.data.frame(cor)) {
    for (s in agd_studies) out[[s]] <- cor
    return(out)
  }
  if (is.null(names(cor)) || any(!nzchar(names(cor))) || anyDuplicated(names(cor))) {
    stop("A list `cor` must be named by aggregate study label.", call. = FALSE)
  }
  unknown <- setdiff(names(cor), agd_studies)
  if (length(unknown)) {
    stop(sprintf(paste0("`cor` names studies that are not aggregate studies ",
                        "of these data: %s. Aggregate studies: %s."),
                 paste(unknown, collapse = ", "),
                 paste(agd_studies, collapse = ", ")), call. = FALSE)
  }
  out[names(cor)] <- cor
  out
}


#' Size-weighted average of within-study correlations
#'
#' A study whose correlation is not finite (a constant covariate, too few
#' complete rows) is left out; if none is left, the error of the
#' two-treatment path is raised.
#' @noRd
.pooled_within_study_cor <- function(ipd, covs, method, verbose) {
  mlumr_message("Computing the within-study correlation of the patient-level studies...",
                verbose = verbose)
  by_study <- split(ipd[, covs, drop = FALSE], ipd[[".study"]])
  per_study <- lapply(by_study, function(d) {
    list(cor = suppressWarnings(stats::cor(d, method = method,
                                           use = "complete.obs")),
         n = sum(stats::complete.cases(d)))
  })
  ok <- Filter(function(x) all(is.finite(x$cor)), per_study)
  if (!length(ok)) {
    .validate_computed_integration_cor(per_study[[1L]]$cor)
  }
  w <- vapply(ok, function(x) x$n, numeric(1))
  pooled <- Reduce(`+`, Map(function(x, wi) x$cor * wi, ok, w)) / sum(w)
  .validate_computed_integration_cor(pooled)
  pooled
}


#' Rebuild the integration points from the stored specifications
#'
#' Each aggregate study's points are drawn again from its stored `distr()`
#' calls. A study `cor` gives no correlation is drawn from its stored copula
#' matrix, the one its points were drawn from, so its points are those
#' stored. A study `cor` gives a covariate-scale matrix has it mapped to the
#' copula under its stored `cor_adjust`, with the machinery of
#' [add_integration()]: the copula map with its repair of a copula-scale
#' matrix that is not positive definite, the Sobol points and the quantile
#' functions. A repair is read from the study's record (`repairs`); a study
#' stored by an earlier version keeps no record, and its stored correlation
#' is mapped again to read it.
#'
#' @param data An `mlumr_data` object with `integration_specs`.
#' @param cor `NULL`, one covariate-scale matrix for every aggregate study, or
#'   a list of them named by study, as [add_integration()] takes `cor` for
#'   data of the second shape; a study not named keeps its own. Each matrix
#'   is read under the study's own `cor_adjust`.
#' @param label Name of the scenario, for messages.
#' @return A list: `data`, with the points replaced and the specifications of
#'   the studies given a correlation updated, and `repaired`, the studies
#'   whose copula matrix, stored or rebuilt, was repaired.
#' @noRd
.regenerate_integration <- function(data, cor = NULL, label = "`cor`",
                                    n_int = NULL) {
  specs <- data$integration_specs
  if (is.null(specs)) {
    stop("These data store no integration specification. Rerun ",
         "add_integration() and mlumr().", call. = FALSE)
  }
  # The construction the points were built under; legacy for a
  # specification that does not record one.
  construction <- .spec_construction(specs)
  covs <- data$covariates
  n_cov <- length(covs)
  agd <- data$agd$data
  # A row outside every specification would keep its old points and be
  # refitted under a scenario it was never given.
  covered <- unlist(lapply(specs$studies, `[[`, "rows"), use.names = FALSE)
  if (!identical(sort(as.integer(covered)), seq_len(nrow(agd)))) {
    uncovered <- setdiff(seq_len(nrow(agd)), covered)
    stop(sprintf(paste0("The stored integration specification does not ",
                        "cover each aggregate row exactly once (rows not ",
                        "covered: %s). Rerun add_integration() and mlumr()."),
                 if (length(uncovered)) paste(uncovered, collapse = ", ") else
                   "none; some are covered twice"), call. = FALSE)
  }
  network <- .is_network_data(data)
  given <- .in_scenario(.check_cor_by_study(cor, names(specs$studies)), label)
  points <- data$integration_points
  resized <- !is.null(n_int) && !identical(as.integer(n_int),
                                           as.integer(specs$n_int))
  if (resized) {
    specs$n_int <- as.integer(n_int)
    points <- array(0, c(nrow(agd), specs$n_int, n_cov),
                    dimnames = list(NULL, NULL, covs))
    data$n_int <- specs$n_int
  }
  repaired <- character()
  # Raised when the data were integrated: muffled here, a repair is read
  # from the record and reported by the caller.
  quiet <- function(expr) {
    withCallingHandlers(expr, mlumr_copula_repair = function(w) {
      invokeRestart("muffleWarning")
    }, warning = function(w) {
      if (grepl("nonbinary discrete marginal", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    })
  }
  skip <- .strata_rows_of(data)
  named_cor <- is.list(cor) && !is.data.frame(cor)
  for (s in names(specs$studies)) {
    st <- specs$studies[[s]]
    # A study of strata alone has nothing to draw, and its joint table fixes
    # its correlation.
    if (identical(st$cor_source, "strata") || all(st$rows %in% skip)) {
      # Refused only when the scenario names the study; one matrix for
      # every study passes it by.
      if (named_cor && !is.null(given[[s]])) {
        stop(sprintf(paste0("%s gives a correlation for study %s, whose rows ",
                            "are all given as strata; their joint table fixes ",
                            "it."), label, s), call. = FALSE)
      }
      next
    }
    # The distribution types are read from the rows add_integration() read.
    type_rows <- if (network) {
      .drawn_type_rows(agd[st$rows, , drop = FALSE], which(st$rows %in% skip))
    } else {
      .drawn_type_rows(agd, skip)
    }
    # A declared categorical group is one dimension, its level code; a
    # nominal group is independent of the others. Its probabilities are
    # checked again on the rows they are read on, as when the data were
    # integrated, so a specification read back from a fit is not taken on
    # trust.
    groups <- .spec_groups(st)
    if (length(groups)) {
      drawn_s <- setdiff(st$rows, skip)
      .check_categorical_rows(groups, st$ds, agd[drawn_s, , drop = FALSE],
                              .agd_row_text(agd, drawn_s), verbose = FALSE,
                              where = if (network) sprintf(" in study %s", s)
                              else "")
    }
    draw <- .draw_names(covs, groups)
    n_draw <- length(draw)
    keep <- setdiff(draw, .nominal_groups(groups))
    changed <- !is.null(given[[s]])
    if (changed) {
      # A scaled scenario of integration_sensitivity() under the exact maps
      # scales each source's own correlation.
      cor_scale <- attr(given[[s]], "cor_scale")
      st$cor <- .in_scenario({
        m <- given[[s]]
        if (length(groups)) m <- .categorical_cor(m, draw, groups)
        .validate_integration_cor(m, n_draw, cov_names = draw)
      }, label, s)
      dimnames(st$cor) <- list(draw, draw)
      st$cor_source <- "user"
      # Named, so that the cells of a joint arm say where their latent
      # correlation came from.
      st$scenario <- sub("^Scenario ", "", label)
      copula <- if (n_draw == 1L) {
        list(copula_cor = matrix(1), unrepaired = matrix(1), repairs = list())
      } else if (.spec_mapping(st) == "exact" && length(groups)) {
        st_keep <- st
        st_keep$ds <- st$ds[keep]
        one <- if (length(keep) > 1L) {
          quiet(.in_scenario(.exact_scenario_copula(
            st$cor[keep, keep, drop = FALSE], cor_scale, st_keep, keep,
            type_rows
          ), label, s))
        } else {
          list(copula_cor = diag(length(keep)), unrepaired = diag(length(keep)),
               repairs = list())
        }
        one$copula_cor <- .embed_cor(unname(one$copula_cor), keep, draw)
        one$unrepaired <- .embed_cor(unname(one$unrepaired), keep, draw)
        one
      } else if (.spec_mapping(st) == "exact") {
        quiet(.in_scenario(.exact_scenario_copula(st$cor, cor_scale, st, covs,
                                                  type_rows), label, s))
      } else {
        quiet(.in_scenario(.legacy_copula(st$cor, st$cor_adjust, st$ds, covs,
                                          type_rows), label, s))
      }
      st$copula_cor <- copula$copula_cor
      st$copula_cor_unrepaired <- copula$unrepaired
      st$repairs <- copula$repairs
      st$cor_mapping <- st$cor_mapping %||% "legacy"
      specs$studies[[s]] <- st
    } else if (is.null(st$cor_mapping) && n_cov > 1L) {
      # Stored by an earlier version, which kept no record: the repair is
      # read by mapping the stored correlation again.
      st$repairs <- quiet(.in_scenario(
        .legacy_copula(st$cor, st$cor_adjust, st$ds, covs, type_rows),
        label, s
      ))$repairs
    }
    if (.spec_repaired(st)) repaired <- c(repaired, s)
    # The points are drawn from the copula matrix used, as stored.
    u <- .generate_copula_uniforms(specs$n_int, n_draw, st$copula_cor, draw,
                                   construction)
    one <- list(agd = list(data = agd[st$rows, , drop = FALSE]))
    points[st$rows, , ] <- .expand_points(.transform_integration_points(
      u, one, st$ds, draw, specs$n_int, n_draw,
      skip = which(st$rows %in% skip), copula_cor = st$copula_cor,
      construction = construction, groups = groups
    ), groups, covs)
  }
  data$integration_points <- points
  data <- .attach_joint_cells(data, specs)
  data <- .apply_strata(data)
  if (resized) data$integration_specs <- specs
  if (any(!vapply(given, is.null, logical(1)))) {
    data$integration_specs <- specs
    if (!network) {
      # Two-treatment data also keep the one specification at the top level.
      cors <- lapply(specs$studies, `[[`, "cor")
      shared <- all(vapply(cors, identical, logical(1), cors[[1L]]))
      data["int_cor"] <- list(if (shared) cors[[1L]])
      data["int_copula_cor"] <- list(if (shared) {
        specs$studies[[1L]]$copula_cor
      })
    }
  }
  list(data = data, repaired = unique(repaired))
}


#' Evaluate `expr`, prefixing any error with the scenario and study
#' @noRd
.in_scenario <- function(expr, label, study = NULL) {
  where <- if (is.null(study)) label else sprintf("%s, study %s", label, study)
  tryCatch(expr, error = function(e) {
    stop(sprintf("%s: %s", where, conditionMessage(e)), call. = FALSE)
  })
}
