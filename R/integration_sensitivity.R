#' Sensitivity of an ML-UMR fit to the correlation of the covariates
#'
#' Rebuild the integration points of every aggregate study under alternative
#' correlations of the covariates, refit the [mlumr()] model under each, and
#' summarize how the posterior of the marginal treatment effects moves.
#'
#' Aggregate data report marginal summaries only, so the correlation used to
#' build the integration points is taken from the patient-level data (or
#' supplied to [add_integration()]) and assumed to hold in each aggregate
#' study's population. That assumption cannot be checked from the data; this
#' function shows how much the estimates depend on it.
#'
#' @param fit A fitted `mlumr_fit` object whose data were integrated by this
#'   version of [add_integration()], which stores the specification the
#'   points are rebuilt from. A fit to multiply imputed data is refused; call
#'   this function on one imputation's fit, `fit$fits[[k]]`.
#' @param cor A list of correlation scenarios, named or labeled
#'   automatically (`cor[[1]]`, `cor[[2]]`, ...). Each scenario is one
#'   correlation matrix for every aggregate study, or a list of matrices
#'   named by aggregate study label, as [add_integration()] takes `cor` for
#'   data of the second shape, in which a study not named keeps its own
#'   correlation. A single matrix is taken as one scenario. With a group
#'   declared by [categorical()] in [add_integration()], a scenario matrix
#'   names the group, not its indicators, and the points are rebuilt with
#'   one level each; a scenario that correlates a nominal group is refused.
#' @param cor_scale Numeric multipliers of the off-diagonal elements of each
#'   study's own correlation; each multiplier is one scenario. `0` gives
#'   independent covariates and `1` the fit's own correlation. The default
#'   `c(0, 0.5)` gives independence and half the correlation. `NULL` for
#'   none.
#' @param probs Quantiles for summarizing each posterior
#'   (default `c(0.025, 0.5, 0.975)`).
#' @param verbose Logical; if `FALSE`, suppresses progress messages and the
#'   printed summary table.
#' @param ... Sampler and backend controls forwarded to [mlumr()] on each
#'   refit (e.g. `chains`, `iter`, `refresh`). Everything else, the seed
#'   included, comes from the original fit.
#' @param estimand For a survival fit, and for a fit to data with more than
#'   two treatments or studies: a named list of arguments of
#'   [marginal_effects()] that define the effects summarized for each refit,
#'   as in [prior_sensitivity()]. `population` (or `newdata`) is required
#'   when the fit has several study populations. Refused for a two-treatment
#'   fit of another family.
#'
#' @details
#' Each matrix is a correlation on the covariate scale, read the way the
#' study's own correlation was read: under the `cor_adjust` stored for the
#' study (`"spearman"` for a correlation estimated from the patient-level
#' data, `"pearson"` for one supplied to [add_integration()] without
#' `cor_adjust`). Only the correlation changes: each study keeps its
#' [distr()] calls, so every covariate keeps its marginal distribution in
#' every row, and its number of integration points.
#'
#' Every matrix, supplied or scaled, must be a valid correlation matrix for
#' the fit's covariates: square with one row per covariate, with dimnames
#' (if any) naming them, symmetric, with a unit diagonal and positive
#' definite. A matrix that is not is refused, naming the scenario and the
#' study, as [add_integration()] refuses such a `cor`; scaling up a strong
#' correlation can produce one.
#'
#' A study integrated under `cor_mapping = "exact"` maps each scenario at
#' its stored source margins: those of its patient-level sources, or the
#' `cor_margins` it was given, never the margins of the aggregate rows. For
#' `cor_scale` each source's own covariate-scale correlation is scaled and
#' inverted at that source's margins, and the latent values are pooled as
#' [add_integration()] pools them, so a multiplier of 1 gives back the
#' study's own latent matrix; a pair estimated from half counts is scaled
#' from its half-count correlation. A scenario correlation that the source
#' margins cannot attain, or that needs a source margin [add_integration()]
#' was not given in `cor_margins`, is refused, naming the scenario, the
#' study and the pair. A latent matrix that is not positive definite is repaired with
#' `Matrix::nearPD()` only when the study was integrated with
#' `cor_repair = "regularize"`, and refused otherwise; a repair is reported
#' in the `copula_repaired` column. A study integrated under
#' `cor_mapping = "legacy"`, or by an earlier version, maps each scenario
#' with the legacy maps, whose matrices are always repaired with
#' `Matrix::nearPD()` when not positive definite.
#'
#' Every scenario, the original included, is refitted with the original
#' fit's data, priors, model, design controls, seed and sampler settings,
#' so the rows differ only in the correlation. The points of the original
#' scenario are rebuilt first and must equal the fit's own.
#'
#' The correlation decides only how the covariates are paired at the
#' points: each margin is read at the same quantiles in every scenario
#' (see the construction of the points in [add_integration()]). With few
#' points a change of correlation may move no point, a binary covariate
#' most easily, as it reads only which points rank above its cut. A
#' message then names each scenario that gives its refit the same data as
#' an earlier one (the same points, counts and joint cells, the cells'
#' probabilities and reported shares included), which tests nothing, and
#' more points are the remedy. A joint arm whose cells are fixed profiles
#' still changes its cell probabilities with the correlation, and such a
#' scenario is not named.
#'
#' For data with more than two treatments or studies each aggregate study
#' has its own specification, and a scenario given as a list of matrices
#' named by study rebuilds the points of the studies it names only; the
#' others keep their points. Rows given as strata ([set_strata()]) have no
#' points to rebuild: their strata and counts are kept in every scenario, a
#' study whose rows are all strata is passed by when one matrix is given for
#' every study and refused when a scenario names it, and a fit whose
#' aggregate rows are all strata is refused. The layout of the fit
#' (`intercepts`, `relax`, `slope_class`) and its priors are replayed, and
#' each refit is summarized by the rows [marginal_effects()] gives for it
#' with the arguments in `estimand`. When the target is an aggregate study
#' whose points a scenario rebuilds, the scenario changes both the fitted
#' model and the population standardized over; a fixed `newdata` target
#' isolates the change in the fitted model.
#'
#' @return A data frame with one row per (scenario, summarized parameter)
#'   pair, the original correlation first, and columns `scenario`
#'   (`"original"`, the scenario's name, or `cor_scale` with its
#'   multiplier), `description`, `copula_repaired` (`TRUE` when the
#'   copula-scale matrix of some study was repaired), `parameter`, `effect`,
#'   `at_time` (present only when the summarized effect has an evaluation
#'   time), `mean`, `sd`, and one column per requested quantile, named as in
#'   [prior_sensitivity()]. For a survival fit, and for a fit to data with
#'   more than two treatments or studies, the columns after
#'   `copula_repaired` are those of the summary
#'   [marginal_effects()] returns with the arguments in `estimand`, one block
#'   of its rows per scenario, and pooling weights are returned in the
#'   `weights` attribute. The `correlations` attribute is a data frame of the
#'   correlation each scenario realizes in each drawn aggregate row (rows
#'   given as strata and rows of subgroup tables are left out), with the
#'   columns of [check_integration()]: `scenario`, `agd_row` (and
#'   `input_row` for data with subgroup tables), `covariate_1`,
#'   `covariate_2`, `pair`, `cor_method` (the scale of the study's
#'   `cor_adjust`, Pearson for a latent matrix), `cor_target` (the
#'   correlation requested on that scale), `cor_latent` (the latent value the
#'   points were drawn with), `cor_implied` (the value the latent matrix
#'   implies at the row's margins, under the exact maps) and `cor_realized`
#'   (the value the points realize). Side effect: prints the table when
#'   `verbose = TRUE`.
#' @seealso [prior_sensitivity()] for the same analysis of the coefficient
#'   prior; [add_integration()] for the integration points and their
#'   correlation; [check_integration()] for the correlation the points
#'   realize.
#' @export
#' @examples
#' \dontrun{
#' strong <- matrix(c(1, 0.6, 0.6, 1), 2,
#'                  dimnames = list(c("age", "sex"), c("age", "sex")))
#' sens <- integration_sensitivity(fit_spfa, cor = list(strong = strong),
#'                                 cor_scale = c(0, 0.5, 1.5))
#' }
integration_sensitivity <- function(fit, cor = NULL, cor_scale = c(0, 0.5),
                                    probs = c(0.025, 0.5, 0.975),
                                    verbose = TRUE, ..., estimand = list()) {
  .refit_full_names(sys.call(), sys.function(), names(list(...)),
                    "integration_sensitivity", parent.frame())
  .refuse_imputed(fit, "integration_sensitivity")
  if (!inherits(fit, "mlumr_fit")) {
    stop("`fit` must be an mlumr_fit object", call. = FALSE)
  }
  .validate_probs(probs)
  .validate_flag(verbose, "verbose")
  data <- fit$data
  .require_covariates(data, "integration_sensitivity",
                      "varies the correlation of the covariates")
  if (.all_rows_stratified(data)) {
    stop("Every aggregate row of this fit is given as strata (set_strata()), ",
         "whose joint table fixes the covariates' correlation; there is no ",
         "correlation to vary.", call. = FALSE)
  }
  if (is.null(data$integration_specs)) {
    stop("This fit's data store no integration specification to rebuild the ",
         "points from; they were integrated by an earlier version of mlumr. ",
         "Rerun add_integration() on the data and mlumr() on the result, then ",
         "call integration_sensitivity() on the new fit.", call. = FALSE)
  }
  if (length(data$covariates) < 2L) {
    stop("This fit has one covariate, so there is no correlation to vary.",
         call. = FALSE)
  }
  # A categorical group is one dimension of the points, and a nominal group
  # is independent of the others: the pairs that can vary are those of the
  # other dimensions.
  groups <- .data_groups(data)
  if (length(groups)) {
    free <- setdiff(.draw_names(data$covariates, groups),
                    .nominal_groups(groups))
    if (length(free) < 2L) {
      stop(sprintf(paste0(
        "This fit's points have no pair of dimensions whose correlation can ",
        "vary: %s %s one dimension each, and a nominal group is independent ",
        "of the others. There is no correlation to vary."
      ), paste(sprintf("`%s`", names(groups)), collapse = ", "),
      if (length(groups) > 1L) "are categorical groups," else
        "is a categorical group,"), call. = FALSE)
    }
  }
  base <- .refit_args(fit, verbose)
  dots <- .refit_dots(list(...), "integration_sensitivity", names(base))
  weights <- .sensitivity_estimand(fit, estimand, probs)
  scenarios <- .integration_scenarios(data$integration_specs, cor, cor_scale)

  # Every scenario is rebuilt before any refit, so a bad one stops the call
  # at once.
  rebuilt <- lapply(names(scenarios), function(nm) {
    .regenerate_integration(data, scenarios[[nm]]$cor,
                            sprintf("Scenario `%s`", nm))
  })
  names(rebuilt) <- names(scenarios)
  if (!identical(rebuilt$original$data$integration_points,
                 data$integration_points)) {
    stop("The stored integration specification no longer reproduces this ",
         "fit's integration points. Rerun add_integration() and mlumr().",
         call. = FALSE)
  }
  .note_unchanged_scenarios(rebuilt, data$n_int)
  # A specification stored before every margin was read on its lower tail
  # is replayed as stored, its reversed sign reported once.
  .warn_upper_tail_replay(.stored_upper_tail(data), paste0(
    "Every scenario is rebuilt as stored, so that each refit replays the ",
    "fit's own points, and the correlation of each scenario is reversed ",
    "for those covariates in the same way."
  ))
  repaired <- vapply(rebuilt, function(r) paste(r$repaired, collapse = ", "),
                     character(1))
  new_repair <- nzchar(repaired) & names(rebuilt) != "original"
  if (any(new_repair)) {
    warning(sprintf(paste0(
      "The Gaussian-copula correlation was not positive definite and was ",
      "repaired with nearPD, as add_integration() does, in %s. See the ",
      "`copula_repaired` column."
    ), paste(sprintf("scenario `%s` (study %s)", names(rebuilt)[new_repair],
                     repaired[new_repair]), collapse = "; ")), call. = FALSE)
  }

  .warn_unreplayed_backend_args(
    (fit$sampling_args %||% list())$extra_backend_args, names(dots)
  )
  .warn_replayed_center(fit)
  results <- vector("list", length(scenarios))
  once <- new.env()
  for (i in seq_along(scenarios)) {
    nm <- names(scenarios)[[i]]
    mlumr_message(sprintf("Integration sensitivity: refit %d/%d, scenario %s",
                          i, length(scenarios), nm), verbose = verbose)
    args <- base
    args$data <- rebuilt[[nm]]$data
    fit_i <- .refit(args, dots, once)
    rows <- .summarize_sensitivity(fit_i, scale = NA_real_, probs = probs,
                                   what = sprintf("for scenario `%s`", nm),
                                   estimand = estimand)
    rows$scale <- rows$scale_comparator <- NULL
    results[[i]] <- data.frame(scenario = nm,
                               description = scenarios[[nm]]$description,
                               copula_repaired = nzchar(repaired[[nm]]),
                               rows, stringsAsFactors = FALSE,
                               check.names = FALSE)
  }

  out <- do.call(rbind, results)
  rownames(out) <- NULL
  if (!is.null(out$at_time) && all(is.na(out$at_time))) out$at_time <- NULL
  attr(out, "weights") <- weights
  attr(out, "correlations") <- .scenario_correlations(rebuilt, data)

  if (verbose) {
    cat("\nIntegration sensitivity: posterior of marginal treatment effects\n")
    cat("================================================================\n\n")
    print(out, row.names = FALSE)
    lead <- if (.is_network_data(data)) {
      c("Each scenario rebuilds the integration points of the aggregate",
        "studies it gives a correlation, with the margins unchanged, and",
        "refits; rows given as strata keep their strata.")
    } else {
      c("Each scenario rebuilds the integration points of every aggregate",
        "study at its correlation, with the margins unchanged, and refits.")
    }
    cat("", lead,
        "Summaries that move little show that these estimates depend little",
        "on the correlation assumed for the aggregate populations, which the",
        "data cannot check.", "", sep = "\n")
  }

  invisible(out)
}


#' Say which scenarios rebuilt the points of an earlier scenario
#'
#' What each scenario hands to its refit (`.scenario_fit_input()`: the
#' points, the counts, the joint cells with their probabilities and shares)
#' is compared with that of every earlier scenario, the original first. A
#' scenario equal to an earlier one is refitted on the same data, so it
#' tests nothing: with midpoint ranks only the pairing of the columns comes from
#' the latent correlation, and at a small `n_int` a change of correlation can
#' leave every rank that decides a point where it was (a binary column, for
#' one, reads only which points rank above its cut). The message names each
#' such scenario and the one it repeats; class
#' `mlumr_scenario_points_unchanged`.
#' @param rebuilt The rebuilt data of each scenario, named by scenario, the
#'   original first.
#' @noRd
.note_unchanged_scenarios <- function(rebuilt, n_int) {
  pts <- lapply(rebuilt, function(r) .scenario_fit_input(r$data))
  same <- character()
  for (i in seq_along(pts)[-1L]) {
    j <- which(vapply(pts[seq_len(i - 1L)], identical, logical(1), pts[[i]]))
    if (length(j)) {
      same <- c(same, sprintf("`%s` (those of `%s`)", names(pts)[[i]],
                              names(pts)[[j[[1L]]]]))
    }
  }
  if (!length(same)) return(invisible(character()))
  msg <- sprintf(paste0(
    "At n_int = %d these scenarios give the refit the same data as an ",
    "earlier scenario: %s. Only the pairing of the covariates at the points ",
    "comes from the correlation, and at this resolution the change of ",
    "correlation moves no point (and no cell probability of a joint arm), ",
    "so each refits the same data and tests nothing. Use more integration ",
    "points (`n_int` in add_integration()) to vary the correlation."
  ), n_int, paste(same, collapse = ", "))
  message(structure(class = c("mlumr_scenario_points_unchanged", "message",
                              "condition"),
                    list(message = msg, call = NULL)))
  invisible(same)
}


#' What a rebuilt scenario hands to its refit
#'
#' The scenario's data with the record of its specification taken out: the
#' stored specifications and the two-treatment copies of the correlation
#' (`integration_specs`, `int_cor`, `int_copula_cor`, `int_cor_adjust`),
#' which describe the correlation rather than enter the fit, and in each
#' joint arm the labels of where its correlation came from (`cor_source`,
#' `scenario`, `node`). Everything else is kept: the points, the counts of
#' rows given as strata, the subgroup rows and every field of the joint
#' cells (their points, latent correlation, probabilities and reported
#' shares), so a field added later counts as a difference unless it is
#' named here as a record.
#' @noRd
.scenario_fit_input <- function(data) {
  data[c("integration_specs", "int_cor", "int_copula_cor",
         "int_cor_adjust")] <- NULL
  if (!is.null(data$joint_cells)) {
    data$joint_cells <- lapply(data$joint_cells, function(cl) {
      cl[c("cor_source", "scenario", "node")] <- NULL
      cl
    })
  }
  data
}


#' The correlations each scenario realizes, by aggregate row
#'
#' `.row_correlations()` on each scenario's rebuilt points: the columns of
#' check_integration() (requested, latent, implied, realized), one block of
#' rows per scenario.
#' @param rebuilt The rebuilt data of each scenario, named by scenario.
#' @noRd
.scenario_correlations <- function(rebuilt, data) {
  agd <- data$agd$data
  tabs <- lapply(names(rebuilt), function(nm) {
    d <- rebuilt[[nm]]$data
    tab <- .row_correlations(d$integration_points, agd, d$integration_specs,
                             .strata_rows_of(d), d$integration_counts)
    if (is.null(tab)) return(NULL)
    if (!is.null(agd[[".input_row"]])) tab <- .with_input_row(tab, agd)
    cbind(scenario = nm, tab, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, tabs)
  if (!is.null(out)) rownames(out) <- NULL
  out
}


#' The scenarios of integration_sensitivity(), the original first
#'
#' @param specs The `integration_specs` of the fit's data.
#' @return A list named by scenario label; each element holds `description`
#'   and `cor` (`NULL`, one matrix, or a list of matrices named by study)
#'   for `.regenerate_integration()`.
#' @noRd
.integration_scenarios <- function(specs, cor, cor_scale) {
  studies <- names(specs$studies)
  sources <- unique(vapply(specs$studies, `[[`, character(1), "cor_source"))
  out <- list(original = list(
    description = sprintf("the fit's own correlation (%s)",
                          paste(sources, collapse = ", ")),
    cor = NULL
  ))

  if (!is.null(cor)) {
    if (is.matrix(cor) || is.data.frame(cor)) cor <- list(cor)
    if (!is.list(cor) || !length(cor)) {
      stop("`cor` must be a list of correlation scenarios, each one matrix ",
           "for every aggregate study or a list of matrices named by study.",
           call. = FALSE)
    }
    labels <- names(cor) %||% character(length(cor))
    auto <- is.na(labels) | !nzchar(labels)
    labels[auto] <- sprintf("cor[[%d]]", which(auto))
    for (i in seq_along(cor)) {
      one <- cor[[i]]
      named <- is.list(one) && !is.data.frame(one)
      description <- if (!named) {
        "one matrix for every aggregate study"
      } else {
        rest <- setdiff(studies, names(one))
        paste0("matrices for ", paste(names(one), collapse = ", "),
               if (length(rest)) {
                 paste0("; ", paste(rest, collapse = ", "), " keep their own")
               })
      }
      out[[length(out) + 1L]] <- list(description = description, cor = one)
      names(out)[length(out)] <- labels[[i]]
    }
  }

  if (!is.null(cor_scale)) {
    if (!is.numeric(cor_scale) || !length(cor_scale) ||
          any(!is.finite(cor_scale))) {
      stop("`cor_scale` must be one or more finite numbers.", call. = FALSE)
    }
    for (s in cor_scale) {
      scaled <- lapply(specs$studies, function(st) {
        # A study of strata alone has no correlation to scale.
        if (is.null(st$cor)) return(NULL)
        m <- st$cor * s
        diag(m) <- diag(st$cor)
        # Under the exact maps a study estimated from several sources scales
        # each source's own correlation, which the attribute asks for.
        attr(m, "cor_scale") <- s
        m
      })
      out[[length(out) + 1L]] <- list(
        description = sprintf(
          "each study's own off-diagonal correlations times %g", s
        ),
        cor = scaled
      )
      names(out)[length(out)] <- sprintf("cor_scale %g", s)
    }
  }

  if (length(out) == 1L) {
    stop("Give at least one scenario in `cor` or `cor_scale`.", call. = FALSE)
  }
  if (anyDuplicated(names(out))) {
    stop(sprintf(paste0("Scenario labels must be unique, and `original` is ",
                        "the fit's own: %s."),
                 paste(unique(names(out)[duplicated(names(out))]),
                       collapse = ", ")), call. = FALSE)
  }
  out
}
