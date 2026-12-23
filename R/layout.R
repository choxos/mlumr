# The coefficient layout of a fit: which intercept each row has, which slope
# group each intercept takes its slopes from, which slope parameter each
# group uses for each covariate, and the populations and effects the
# generated quantities report. One builder serves both shapes of
# combined data. For two-treatment data it returns exactly the layout
# mlumr() has always sent; for data of the second shape it follows the
# design of one intercept per arm (or per treatment, or per arm with a
# hierarchical prior), shared or grouped slopes, and a slope map over groups
# and covariates.

#' Build the layout of a fit
#'
#' Calls `.layout_skeleton()` and, for data of the second shape, adds the
#' identification table and stops when a slope parameter is not identified.
#' Two-treatment data are not checked here: their fits warn about an
#' uninformed comparator slope elsewhere, as before.
#'
#' @param data An `mlumr_data` object.
#' @param model `"spfa"` or `"relaxed"`. Required for the second shape;
#'   defaults to `"spfa"` for two-treatment data.
#' @param intercepts `"study"` (default for the second shape), `"treatment"`
#'   or `"hierarchical"`. Two-treatment data take `NULL` or `"treatment"`.
#' @param slope_class With `model = "relaxed"`: a named character vector,
#'   treatment label to class label, covering every treatment. Treatments of
#'   one class share one slope group.
#' @param relax With `model = "relaxed"`: the covariates whose slopes differ
#'   between groups; the others are shared by all groups. `NULL` relaxes
#'   every covariate.
#' @param link The link of the fit, which decides what an aggregate row's
#'   likelihood reads (see `.identification_design()`); `NULL` takes the
#'   family default.
#' @param agd_likelihood The `agd_likelihood` of [mlumr()]: `NULL`, or
#'   `"binomial2"`, whose rows also match their variance (see
#'   `.agd_row_likelihood()`).
#' @param cutpoints For ordered data, the `cutpoints` of [mlumr()]; `NULL`
#'   is `"shared"`.
#' @param allow_unidentified The `allow_unidentified` of [mlumr()].
#' @return An object of class `mlumr_layout`, a list with:
#'   \describe{
#'     \item{`shape`}{`"classic"` or `"network"`.}
#'     \item{`model`}{`"spfa"` or `"relaxed"`.}
#'     \item{`intercepts`}{`"treatment"`, `"study"` or `"hierarchical"`
#'       (always `"treatment"` for two-treatment data).}
#'     \item{`hierarchical`}{Logical: the intercepts of a treatment's arms
#'       share a normal prior around a treatment mean, with one SD.}
#'     \item{`relax`}{Character: covariates with a slope per group (all
#'       covariates under `"relaxed"` without `relax`; none under `"spfa"`).}
#'     \item{`slope_class`}{The named character vector given, or `NULL`.}
#'     \item{`n_cov`, `n_mu`, `n_slope`, `n_slope_par`}{Integers: covariates,
#'       intercepts, slope groups, and distinct slope parameters.}
#'     \item{`mu`}{Data frame, one row per intercept: `mu` (integer code),
#'       `treatment` (label), `trt` (treatment code), `study` and `arm` (the
#'       arm's study label and arm code; `NA` for treatment intercepts),
#'       `group` (slope group), `n` (patients over its arms; `NA` when an
#'       aggregate arm has no sample size).}
#'     \item{`groups`}{Data frame, one row per slope group: `group`, `label`
#'       (`"shared"` under SPFA, the treatment label, or the class label),
#'       `treatments` (labels joined by ", "), `n_mu` (intercepts in it).}
#'     \item{`slope_of_mu`}{Integer, length `n_mu`: the slope group of each
#'       intercept.}
#'     \item{`slope_map`}{Integer matrix, slope group by covariate, with
#'       dimnames (group labels, covariates): the slope parameter (1 to
#'       `n_slope_par`) that group uses for that covariate. A shared covariate
#'       has the same parameter in every row. Parameters are numbered group
#'       by group and covariate by covariate, so with every covariate relaxed
#'       (or one group) parameter `(g - 1) * n_cov + c` is block `g` of the
#'       Stan programs.}
#'     \item{`mu_ipd`, `arm_ipd`, `pop_ipd`}{Integer, one per row of
#'       `data$ipd$data`: its intercept, its arm (the `arms` table of
#'       [combine_data()], or of `summary()` for two-treatment data) and its
#'       population.}
#'     \item{`mu_agd`, `arm_agd`, `pop_agd`}{The same, one per row of
#'       `data$agd$data`: the rows that carry the covariate summaries and
#'       get integration points (for reconstructed survival data, one row
#'       per arm).}
#'     \item{`arm_agd_lik`}{Integer, one per aggregate likelihood row: the
#'       rows of `data$agd$data`, or for reconstructed survival data the
#'       pseudo-individuals of `data$agd$pseudo_ipd`, before any tie
#'       aggregation. Its intercept is the row of `mu` with that `arm`, or
#'       the row of its treatment for treatment intercepts.}
#'     \item{`populations`}{Data frame: `pop`, `label` (`"Index"` and
#'       `"Comparator"` for two-treatment data, else the study label),
#'       `study` (`NA` for two-treatment data), `type` (`"ipd"` or `"agd"`),
#'       `n`. A population holds patients or aggregate rows, not both.}
#'     \item{`n_pop`}{Integer.}
#'     \item{`effects`, `n_effect`}{Data frame `effect`, `mu`, `ref`, `pop`:
#'       the marginal effects the programs report (intercept `mu` against
#'       `ref` in population `pop`). Two for two-treatment data; none for the
#'       second shape, whose effects are formed in R from the population
#'       estimands.}
#'     \item{`deltas`, `n_delta`}{Data frame `delta`, `slope`, `ref`: slope
#'       differences to report. One for relaxed two-treatment data; none
#'       otherwise.}
#'     \item{`identification`}{The table of `.identification_table()` for the
#'       second shape; `NULL` for two-treatment data, and here for survival
#'       data, whose table [mlumr()] adds once it knows the distribution.}
#'     \item{`agd_likelihood`}{The argument, when given.}
#'     \item{`cutpoints`}{For ordered data, `"shared"` or `"treatment"`.}
#'     \item{`allow_unidentified`}{The findings a fit may proceed with
#'       (`"set"`, `"mirror"`).}
#'     \item{`deficient_sets`}{`.deficient_sets()` for the second shape.}
#'     \item{`symmetries`}{`.mirror_symmetries()` for the second shape.}
#'   }
#' @noRd
.build_layout <- function(data, model = NULL, intercepts = NULL,
                          slope_class = NULL, relax = NULL, link = NULL,
                          agd_likelihood = NULL, cutpoints = NULL,
                          allow_unidentified = NULL) {
  layout <- .layout_skeleton(data, model = model, intercepts = intercepts,
                             slope_class = slope_class, relax = relax,
                             agd_likelihood = agd_likelihood,
                             cutpoints = cutpoints,
                             allow_unidentified = allow_unidentified)
  # Ordered outcomes: the intercepts and cut points must be tied to the
  # first boundary by reported boundaries. The slopes are judged below, on
  # the boundaries each row reports (`.ordered_slope_rule()`).
  if (identical(data$family, "ordered")) {
    .check_ordered_layout(data, layout, layout$cutpoints)
  }
  # The survival table reads the baseline kind and `aux_by`, so mlumr()
  # builds it once it has resolved the distribution.
  # With no covariates there is no slope to identify, and no table.
  if (identical(layout$shape, "network") && layout$n_slope_par > 0L &&
        !identical(data$family, "survival")) {
    layout$identification <- .identification_table(data, layout, link)
    .stop_unidentified(layout$identification)
    # Slopes not identified as a set, or with an exact mirror image:
    # refused unless allowed.
    layout$deficient_sets <- .deficient_sets(data, layout,
                                             layout$identification)
    layout$symmetries <- .mirror_symmetries(data, layout, link)
    .stop_findings(layout$deficient_sets, layout$symmetries,
                   layout$allow_unidentified)
    .warn_not_established(layout$identification)
  }
  layout
}

#' The layout without the identification check
#'
#' Same arguments and same object as `.build_layout()`, with
#' `identification = NULL`. The identification table is computed from it.
#' @noRd
.layout_skeleton <- function(data, model = NULL, intercepts = NULL,
                             slope_class = NULL, relax = NULL,
                             agd_likelihood = NULL, cutpoints = NULL,
                             allow_unidentified = NULL) {
  network <- .is_network_data(data)
  covs <- data$covariates
  rows <- .layout_rows(data)
  arms <- rows$arms
  treatments <- rows$treatments$treatment

  if (network) {
    # With no covariates there are no slopes to share or relax.
    if (is.null(model) && !length(covs)) model <- "spfa"
    if (is.null(model)) {
      stop("Data with more than two treatments or more than two sources need ",
           "`model`: \"spfa\" shares one set of slopes, \"relaxed\" gives each ",
           "treatment (or each `slope_class`) its own.", call. = FALSE)
    }
    intercepts <- intercepts %||% "study"
    if (!is.character(intercepts) || length(intercepts) != 1L ||
          !intercepts %in% c("study", "treatment", "hierarchical")) {
      stop("`intercepts` must be \"study\", \"treatment\" or \"hierarchical\".",
           call. = FALSE)
    }
  } else {
    if (!is.null(intercepts) && !identical(intercepts, "treatment")) {
      stop("Two-treatment data have one intercept per treatment; `intercepts` ",
           "applies to data with more treatments, studies or sources.",
           call. = FALSE)
    }
    if (!is.null(slope_class) || !is.null(relax)) {
      stop("`slope_class` and `relax` apply to data with more treatments, ",
           "studies or sources; two-treatment data take model = \"spfa\" or ",
           "\"relaxed\".", call. = FALSE)
    }
    if (length(.resolve_allow_unidentified(allow_unidentified))) {
      stop("`allow_unidentified` applies to data with more treatments, ",
           "studies or sources, whose slopes check_identification() judges.",
           call. = FALSE)
    }
    model <- model %||% "spfa"
    intercepts <- "treatment"
  }
  if (!is.character(model) || length(model) != 1L ||
        !model %in% c("spfa", "relaxed")) {
    stop("`model` must be \"spfa\" or \"relaxed\".", call. = FALSE)
  }
  relaxed <- model == "relaxed"
  if (relaxed && !length(covs)) {
    stop("model = \"relaxed\" gives each treatment its own slopes, and these ",
         "data have no covariates, so there are none to relax: use model = ",
         "\"spfa\".", call. = FALSE)
  }

  # Intercepts: one per treatment, or one per arm.
  per_arm <- intercepts != "treatment"
  mu_of_arm <- if (per_arm) arms$arm else match(arms$treatment, treatments)
  n_mu <- if (per_arm) nrow(arms) else length(treatments)
  mu_trt <- if (per_arm) arms$trt else seq_along(treatments)

  groups <- .slope_groups(treatments, relaxed, slope_class)
  group_of_trt <- groups$of_trt
  slope_of_mu <- group_of_trt[mu_trt]
  relax <- .resolve_relax(relax, relaxed, covs)
  slope_map <- .slope_map(groups$table$label, covs, relax)

  mu <- data.frame(
    mu = seq_len(n_mu),
    treatment = treatments[mu_trt],
    trt = mu_trt,
    study = if (per_arm) arms$study else rep(NA_character_, n_mu),
    arm = if (per_arm) arms$arm else rep(NA_integer_, n_mu),
    group = slope_of_mu,
    n = vapply(seq_len(n_mu), function(a) sum(arms$n[mu_of_arm == a]),
               numeric(1)),
    stringsAsFactors = FALSE
  )
  groups$table$n_mu <- tabulate(slope_of_mu, nrow(groups$table))

  if (intercepts == "hierarchical") .stop_unreplicated(arms, treatments)

  mu_ipd <- mu_of_arm[rows$arm_ipd]
  mu_agd <- mu_of_arm[rows$arm_agd]
  pops <- .layout_populations(data, network, rows)

  effects <- if (network) {
    data.frame(effect = integer(0), mu = integer(0), ref = integer(0),
               pop = integer(0))
  } else {
    data.frame(effect = 1:2, mu = c(1L, 1L), ref = c(2L, 2L), pop = 1:2)
  }
  deltas <- if (!network && relaxed) {
    data.frame(delta = 1L, slope = 1L, ref = 2L)
  } else {
    data.frame(delta = integer(0), slope = integer(0), ref = integer(0))
  }

  out <- list(
    shape = if (network) "network" else "classic",
    model = model,
    intercepts = intercepts,
    hierarchical = intercepts == "hierarchical",
    relax = relax,
    slope_class = slope_class,
    n_cov = length(covs),
    n_mu = n_mu,
    n_slope = nrow(groups$table),
    n_slope_par = max(0L, slope_map),
    mu = mu,
    groups = groups$table,
    slope_of_mu = slope_of_mu,
    slope_map = slope_map,
    mu_ipd = mu_ipd,
    arm_ipd = rows$arm_ipd,
    pop_ipd = pops$pop_ipd,
    mu_agd = mu_agd,
    arm_agd = rows$arm_agd,
    pop_agd = pops$pop_agd,
    arm_agd_lik = rows$arm_agd_lik,
    populations = pops$table,
    n_pop = nrow(pops$table),
    effects = effects,
    n_effect = nrow(effects),
    deltas = deltas,
    n_delta = nrow(deltas),
    identification = NULL
  )
  out$agd_likelihood <- agd_likelihood
  out$allow_unidentified <- .resolve_allow_unidentified(allow_unidentified)
  if (identical(data$family, "ordered")) out$cutpoints <- cutpoints %||% "shared"
  class(out) <- c("mlumr_layout", "list")
  out
}

#' Arm, treatment and study tables, and the arm of every row, for either shape
#'
#' Two-treatment data have no `.arm` column; their arms come from the same
#' tables `summary()` shows, matched on study and treatment.
#' @return A list: `treatments`, `studies` and `arms` (the tables of
#'   [combine_data()]), `arm_ipd` and `arm_agd` (integer arm codes, one per
#'   row of `data$ipd$data` and `data$agd$data`), and `arm_agd_lik` (one per
#'   aggregate likelihood row: the reconstructed pseudo-individuals of
#'   survival data, else the rows of `data$agd$data`).
#' @noRd
.layout_rows <- function(data) {
  lik_agd <- if (is.null(data$agd)) NULL else .likelihood_rows(data$agd)
  if (.is_network_data(data)) {
    return(list(
      treatments = data$treatments, studies = data$studies, arms = data$arms,
      arm_ipd = as.integer(data$ipd$data[[".arm"]] %||% integer(0)),
      arm_agd = as.integer(data$agd$data[[".arm"]] %||% integer(0)),
      arm_agd_lik = as.integer(lik_agd[[".arm"]] %||% integer(0))
    ))
  }
  tabs <- .network_tables(list(data$ipd, data$agd), c("ipd", "agd"), c(1L, 1L))
  arm_of <- function(d, keys, offset) {
    offset + match(.arm_key(d[[".study"]], d[[".trt"]]), keys)
  }
  n_ipd_arms <- length(tabs$keys[[1L]])
  c(tabs[c("treatments", "studies", "arms")],
    list(arm_ipd = arm_of(data$ipd$data, tabs$keys[[1L]], 0L),
         arm_agd = arm_of(data$agd$data, tabs$keys[[2L]], n_ipd_arms),
         arm_agd_lik = arm_of(lik_agd, tabs$keys[[2L]], n_ipd_arms)))
}

#' Slope groups: one, one per treatment, or one per class
#' @return A list: `table` (data frame `group`, `label`, `treatments`) and
#'   `of_trt` (integer, the group of each treatment code).
#' @noRd
.slope_groups <- function(treatments, relaxed, slope_class) {
  if (!is.null(slope_class) && !relaxed) {
    stop("`slope_class` groups the slopes of model = \"relaxed\"; under ",
         "model = \"spfa\" every treatment already shares one set.",
         call. = FALSE)
  }
  if (!relaxed) {
    label <- "shared"
    of_trt <- rep(1L, length(treatments))
  } else if (is.null(slope_class)) {
    label <- treatments
    of_trt <- seq_along(treatments)
  } else {
    if (!is.character(slope_class) || is.null(names(slope_class)) ||
          anyNA(slope_class) || anyDuplicated(names(slope_class))) {
      stop("`slope_class` must be a named character vector: one class label ",
           "per treatment label.", call. = FALSE)
    }
    missing <- setdiff(treatments, names(slope_class))
    unknown <- setdiff(names(slope_class), treatments)
    if (length(missing) || length(unknown)) {
      stop(sprintf(paste0("`slope_class` must name every treatment once. ",
                          "Missing: %s. Unknown: %s."),
                   if (length(missing)) paste(missing, collapse = ", ") else "none",
                   if (length(unknown)) paste(unknown, collapse = ", ") else "none"),
           call. = FALSE)
    }
    class_of_trt <- unname(slope_class[treatments])
    label <- unique(class_of_trt)
    of_trt <- match(class_of_trt, label)
  }
  table <- data.frame(
    group = seq_along(label),
    label = label,
    treatments = vapply(seq_along(label), function(g) {
      paste(treatments[of_trt == g], collapse = ", ")
    }, character(1)),
    stringsAsFactors = FALSE
  )
  list(table = table, of_trt = of_trt)
}

#' The covariates whose slopes differ between groups
#' @noRd
.resolve_relax <- function(relax, relaxed, covs) {
  if (!relaxed) {
    if (!is.null(relax)) {
      stop("`relax` names covariates with a slope per group under model = ",
           "\"relaxed\"; under model = \"spfa\" every slope is shared.",
           call. = FALSE)
    }
    return(character(0))
  }
  if (is.null(relax)) return(covs)
  if (!is.character(relax) || !length(relax) || anyNA(relax)) {
    stop("`relax` must name at least one covariate; with none relaxed, use ",
         "model = \"spfa\".", call. = FALSE)
  }
  unknown <- setdiff(relax, covs)
  if (length(unknown)) {
    stop(sprintf("`relax` names covariates the data do not have: %s.",
                 paste(unknown, collapse = ", ")), call. = FALSE)
  }
  covs[covs %in% relax]
}

#' The slope parameter of each group and covariate
#' @noRd
.slope_map <- function(labels, covs, relax) {
  map <- matrix(NA_integer_, length(labels), length(covs),
                dimnames = list(labels, covs))
  next_par <- 0L
  for (g in seq_along(labels)) {
    for (j in seq_along(covs)) {
      if (g == 1L || covs[[j]] %in% relax) {
        next_par <- next_par + 1L
        map[g, j] <- next_par
      } else {
        map[g, j] <- map[1L, j]
      }
    }
  }
  map
}

#' Populations of the layout and each row's population
#' @noRd
.layout_populations <- function(data, network, rows) {
  if (!network) {
    n <- vapply(c("ipd", "agd"), function(t) {
      sum(rows$arms$n[rows$arms$type == t])
    }, numeric(1), USE.NAMES = FALSE)
    return(list(
      table = data.frame(pop = 1:2, label = c("Index", "Comparator"),
                         study = NA_character_, type = c("ipd", "agd"), n = n,
                         stringsAsFactors = FALSE),
      pop_ipd = rep(1L, length(rows$arm_ipd)),
      pop_agd = rep(2L, length(rows$arm_agd))
    ))
  }
  studies <- rows$studies
  study_of_arm <- match(rows$arms$study, studies$study)
  list(
    table = data.frame(pop = seq_len(nrow(studies)), label = studies$study,
                       study = studies$study, type = studies$type,
                       n = studies$n, stringsAsFactors = FALSE),
    pop_ipd = study_of_arm[rows$arm_ipd],
    pop_agd = study_of_arm[rows$arm_agd]
  )
}

#' Refuse hierarchical intercepts when no treatment has two studies
#'
#' The between-study SD is informed only by treatments with arms in several
#' studies; with none, it is informed by its prior alone.
#' @noRd
.stop_unreplicated <- function(arms, treatments) {
  n_studies <- vapply(treatments, function(t) {
    length(unique(arms$study[arms$treatment == t]))
  }, integer(1))
  if (all(n_studies < 2L)) {
    stop("Hierarchical intercepts need a treatment with two or more studies: ",
         "the between-study SD is estimated from the studies of a treatment, ",
         "and every treatment here has one.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Warn when few studies inform the between-study SD
#'
#' The SD is common to the treatments, so what informs it is the number of
#' studies beyond the first of each treatment, over all of them. A treatment
#' with few studies has an uncertain mean, which its interval shows.
#'
#' Not called by the layout builder, so that a fit warns once: [mlumr()]
#' calls it when it fits hierarchical intercepts.
#' @noRd
.warn_few_studies <- function(arms, treatments) {
  n_studies <- vapply(treatments, function(t) {
    length(unique(arms$study[arms$treatment == t]))
  }, integer(1))
  repeats <- sum(n_studies - 1L)
  if (repeats < 5L) {
    warning("The between-study SD of hierarchical intercepts is learned from ",
            "the studies beyond the first of each treatment, here ", repeats,
            " in all: with fewer than five its prior carries much of the ",
            "posterior.", call. = FALSE)
  }
  invisible(TRUE)
}

#' The layout fields of the Stan programs
#'
#' @param layout An `mlumr_layout`.
#' @return A list, in this order and with these types: `n_mu`, `n_slope`
#'   (integers), `slope_of_mu` (integer vector), `mu_ipd`, `mu_agd` (integer
#'   1-d arrays), `n_pop` (integer), `pop_ipd`, `pop_agd` (integer 1-d
#'   arrays), `n_effect` (integer), `effect_mu`, `effect_ref`, `effect_pop`
#'   (integer vectors), `n_delta` (integer), `delta_slope`, `delta_ref`
#'   (integer 1-d arrays), `n_slope_par` (integer) and `slope_map` (integer
#'   matrix, slope group by covariate, no dimnames), `hierarchical` (0 or
#'   1), `n_trt` (integer) and `trt_of_mu` (integer 1-d array, the treatment
#'   code of each intercept). The priors of hierarchical intercepts come from
#'   `.hierarchical_prior_fields()`.
#' @noRd
.layout_stan_fields <- function(layout) {
  slope_map <- unname(layout$slope_map)
  storage.mode(slope_map) <- "integer"
  list(
    n_mu = layout$n_mu,
    n_slope = layout$n_slope,
    slope_of_mu = layout$slope_of_mu,
    mu_ipd = as.array(layout$mu_ipd),
    mu_agd = as.array(layout$mu_agd),
    n_pop = layout$n_pop,
    pop_ipd = as.array(layout$pop_ipd),
    pop_agd = as.array(layout$pop_agd),
    n_effect = layout$n_effect,
    effect_mu = layout$effects$mu,
    effect_ref = layout$effects$ref,
    effect_pop = layout$effects$pop,
    n_delta = layout$n_delta,
    delta_slope = as.array(layout$deltas$slope),
    delta_ref = as.array(layout$deltas$ref),
    n_slope_par = as.integer(layout$n_slope_par),
    slope_map = slope_map,
    hierarchical = as.integer(isTRUE(layout$hierarchical)),
    n_trt = as.integer(max(layout$mu$trt)),
    trt_of_mu = as.array(as.integer(layout$mu$trt))
  )
}

#' Refuse slope priors that differ between groups sharing a slope
#'
#' The Stan programs give a slope parameter one prior, read from the first
#' slope group that uses it. Groups that share a covariate's slope must
#' therefore be given the same prior for it: the same mean and SD for that
#' covariate, and the same distribution and degrees of freedom.
#' @param layout An `mlumr_layout`.
#' @param fields The slope prior fields: `prior_slope_mean` and
#'   `prior_slope_sd` (slope group by covariate), `prior_slope_dist` and
#'   `prior_slope_df` (one per group).
#' @return `invisible(TRUE)`, or an error naming the covariate and the groups.
#' @noRd
.check_shared_slope_priors <- function(layout, fields) {
  map <- layout$slope_map
  labels <- layout$groups$label
  covs <- colnames(map) %||% paste0("covariate ", seq_len(ncol(map)))
  for (j in seq_len(ncol(map))) {
    for (p in unique(map[, j])) {
      g <- which(map[, j] == p)
      if (length(g) < 2L) next
      dist <- fields$prior_slope_dist[g]
      # The degrees of freedom are read only by the Student t.
      df <- ifelse(dist == 1L, fields$prior_slope_df[g], 0)
      prior <- cbind(fields$prior_slope_mean[g, j], fields$prior_slope_sd[g, j],
                     dist, df)
      if (any(apply(prior, 2L, function(v) any(v != v[1L])))) {
        stop(sprintf(paste0("The slope groups %s share the slope of `%s`, ",
                            "so they need the same prior for it, but their ",
                            "priors for it differ."),
                     paste(labels[g], collapse = ", "), covs[j]),
             call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' The combined design of a layout
#'
#' The leading `n_mu` columns select a row's intercept; column
#' `n_mu + slope_map[g, c]` holds covariate `c` of a row in slope group `g`.
#' For two-treatment data this is the design `.mlumr_qr_design()` builds
#' before any QR step.
#'
#' @param layout An `mlumr_layout`.
#' @param X_ipd Numeric matrix, one row per patient, covariates in
#'   `data$covariates` order (centered or not; the design takes them as
#'   given).
#' @param X_int Numeric array `[n_agd_rows, n_int, n_cov]` of integration
#'   points.
#' @return A list: `ipd`, a matrix `[n_ipd, n_mu + n_slope_par]`, and `int`,
#'   an array `[n_agd_rows, n_int, n_mu + n_slope_par]`; no dimnames.
#' @noRd
.layout_design <- function(layout, X_ipd, X_int) {
  n_b <- layout$n_mu + layout$n_slope_par
  n_ipd <- length(layout$mu_ipd)
  ipd <- matrix(0, n_ipd, n_b)
  rows <- seq_len(n_ipd)
  ipd[cbind(rows, layout$mu_ipd)] <- 1
  group_ipd <- layout$slope_of_mu[layout$mu_ipd]
  for (j in seq_len(layout$n_cov)) {
    ipd[cbind(rows, layout$n_mu + layout$slope_map[group_ipd, j])] <- X_ipd[, j]
  }
  n_agd <- length(layout$mu_agd)
  n_int <- if (n_agd) dim(X_int)[2L] else 0L
  int <- array(0, dim = c(n_agd, n_int, n_b))
  for (k in seq_len(n_agd)) {
    g <- layout$slope_of_mu[layout$mu_agd[k]]
    int[k, , layout$mu_agd[k]] <- 1
    for (j in seq_len(layout$n_cov)) {
      int[k, , layout$n_mu + layout$slope_map[g, j]] <- X_int[k, , j]
    }
  }
  list(ipd = ipd, int = int)
}
