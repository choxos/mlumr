# Fits of ordered categorical outcomes: the family's default priors, the cut
# point argument, the gap prior, the check of which intercepts and cut points
# the reported boundaries determine, and the functions that do not read
# ordered fits yet.

#' The default intercept prior of ordered fits
#'
#' The one place that holds it. For three or more categories the prior is
#' normal, centered at the anchor `eta* = g((C - 1) / C)`, where the first
#' category has probability `1 / C` whatever the gaps, with a scale for each
#' link. Each scale is the widest that keeps the prior probability of a
#' collapsed outcome, one category above 0.99 at the centered profile of a
#' typical study under the anchored conditional Dirichlet gaps, at or below
#' 0.05 for every C from 3 to 10; the three are solved separately under
#' that one criterion, not rescaled from one another, and do not change
#' with C. Two categories have no gaps and keep the default of the binary
#' family. The treatment differences of hierarchical intercepts take the
#' package default [default_prior_trt()], and `prior_het` has no default,
#' as in every family.
#' @param n_cat The number of categories, C.
#' @param link `"logit"`, `"probit"` or `"cloglog"`.
#' @return A list: `intercept_location` and `intercept_sd`.
#' @noRd
.ordered_default_priors <- function(n_cat, link) {
  if (n_cat == 2L) {
    binary <- default_prior_intercept()
    return(list(intercept_location = binary$mean,
                intercept_sd = binary$sd))
  }
  list(intercept_location = .ordered_anchor(n_cat, link)$eta,
       intercept_sd = c(logit = 2.25, probit = 1.15, cloglog = 1.25)[[link]])
}

#' The default intercept prior of an ordered fit, as a prior list
#'
#' Two categories return [default_prior_intercept()] itself, so that the
#' fit is the binary family's.
#' @noRd
.ordered_default_prior_intercept <- function(n_cat, link) {
  if (n_cat == 2L) return(default_prior_intercept())
  d <- .ordered_default_priors(n_cat, link)
  .tag_default(prior_normal(d$intercept_location, d$intercept_sd))
}

#' Check `cutpoints`
#'
#' @param cutpoints The argument of mlumr().
#' @param family The family of the data.
#' @param given Whether the caller gave it.
#' @return `"shared"` or `"treatment"` for ordered data, else `NULL`.
#' @noRd
.resolve_cutpoints <- function(cutpoints, family, given) {
  if (!identical(family, "ordered")) {
    if (given) {
      stop("`cutpoints` applies to family = \"ordered\" only: it says ",
           "whether the treatments share one set of cut points.",
           call. = FALSE)
    }
    return(NULL)
  }
  if (!given) return("shared")
  if (!is.character(cutpoints) || length(cutpoints) != 1L ||
        is.na(cutpoints) || !cutpoints %in% c("shared", "treatment")) {
    stop("`cutpoints` must be \"shared\" (one set of cut points for every ",
         "intercept) or \"treatment\" (one set per treatment).",
         call. = FALSE)
  }
  cutpoints
}

#' Check the gap prior of an ordered fit
#'
#' `NULL` is the anchored conditional Dirichlet; a half-normal, half Student
#' t, half Cauchy or exponential prior is put on each gap independently.
#' @noRd
.validate_ordered_gap_prior <- function(prior_aux) {
  if (is.null(prior_aux)) return(invisible(NULL))
  validate_prior(prior_aux, "prior_aux")
  if (.autoscale_mode(prior_aux) != "none") {
    warning("`autoscale` on prior_aux is ignored; autoscaling is only ",
            "applied to prior_beta.", call. = FALSE)
  }
  invisible(prior_aux)
}

#' Stan data fields of the gap prior
#' @param prior_aux `NULL` for the anchored conditional Dirichlet, or a
#'   prior list for independent half priors on the gaps.
#' @noRd
.ordered_gap_prior_fields <- function(prior_aux) {
  if (is.null(prior_aux)) {
    # Placeholders, which the program does not read with the Dirichlet.
    return(list(prior_gap_dirichlet = 1L, prior_aux_location = 0,
                prior_aux_scale = 1, prior_aux_dist = 0L, prior_aux_df = 3))
  }
  f <- stan_prior_fields(prior_aux)
  list(prior_gap_dirichlet = 0L, prior_aux_location = f$mean,
       prior_aux_scale = f$sd, prior_aux_dist = f$dist, prior_aux_df = f$df)
}

#' The gap prior an ordered fit used, for the fit object
#' @noRd
.ordered_gap_prior_resolved <- function(prior_aux, n_cat, link) {
  if (is.null(prior_aux)) {
    anchor <- .ordered_anchor(n_cat, link)
    return(list(type = "dirichlet", anchor_eta = anchor$eta,
                anchor_q = anchor$q))
  }
  list(type = "independent", prior = prior_aux)
}

#' Refuse intercepts and cut points that the reported boundaries leave free
#'
#' Stops with the message of `.ordered_layout_graph()`.
#' @param data Ordered data of the second shape.
#' @param layout The fit's layout.
#' @param cutpoints `"shared"` or `"treatment"`.
#' @noRd
.check_ordered_layout <- function(data, layout, cutpoints = "shared") {
  msg <- .ordered_layout_graph(data, layout, cutpoints)$message
  if (!is.null(msg)) stop(msg, call. = FALSE)
  invisible(TRUE)
}

#' Which intercepts and cut points the reported boundaries determine
#'
#' A patient reports every boundary; an aggregate row the boundaries between
#' its reported groups. `.ordered_identification()` reads them as a graph of
#' the intercepts and the free cut points of each set: a parameter is
#' determined exactly when a chain of reported boundaries joins it to a
#' boundary between the first two categories, whose cut point is 0. The
#' slopes are not judged here.
#' @param data Ordered data of the second shape.
#' @param layout The layout.
#' @param cutpoints `"shared"` or `"treatment"`.
#' @return A list: `id` (`.ordered_identification()`) and `message`, the
#'   refusal naming the first component that no chain anchors, or `NULL`.
#' @noRd
.ordered_layout_graph <- function(data, layout, cutpoints = "shared") {
  cats <- data$categories
  n_cat <- length(cats)
  outcomes <- .ordered_stan_outcomes(data)
  mask <- rbind(matrix(TRUE, length(layout$mu_ipd), n_cat),
                outcomes$reported == 1L)
  a_index <- c(layout$mu_ipd, layout$mu_agd)
  mu <- layout$mu
  per_trt <- identical(cutpoints, "treatment")
  set_of_mu <- if (per_trt) mu$trt else rep(1L, nrow(mu))
  set_names <- if (per_trt) data$treatments$treatment else "shared"
  n_set <- length(set_names)
  id <- .ordered_identification(mask, a_index, set_of_mu[a_index], nrow(mu),
                                n_set)
  if (all(id$determined)) return(list(id = id, message = NULL))
  n_int <- nrow(mu)
  n_free <- n_cat - 2L
  label <- function(j) {
    if (j <= n_int) {
      return(if (is.na(mu$study[[j]])) {
        sprintf("the intercept of %s", mu$treatment[[j]])
      } else {
        sprintf("the intercept of %s in study %s", mu$treatment[[j]],
                mu$study[[j]])
      })
    }
    t <- (j - n_int - 1L) %/% n_free + 1L
    k <- (j - n_int - 1L) %% n_free + 2L
    sprintf("the cut point between `%s` and `%s`%s", cats[[k]],
            cats[[k + 1L]],
            if (per_trt) sprintf(" of %s", set_names[[t]]) else "")
  }
  bad <- which(!id$determined)
  first <- bad[id$component[bad] == id$component[bad[1L]]]
  message <- if (length(first) == 1L) {
    paste0("No patient and no reported boundary of an aggregate row ties ",
           label(first), " to the boundary between `", cats[[1L]], "` and `",
           cats[[2L]], "`, whose cut point is 0, so it is not identified. ",
           "Report that boundary in the rows concerned, merge categories in ",
           "`categories`, or use cutpoints = \"shared\".")
  } else {
    paste0(paste(vapply(first, label, ""), collapse = ", "), " are fixed ",
           "only relative to one another: no chain of reported boundaries ",
           "through shared intercepts and cut points reaches the boundary ",
           "between `", cats[[1L]], "` and `", cats[[2L]], "`, whose cut ",
           "point is 0, so they are not identified. Report that boundary in ",
           "the rows concerned, merge categories in `categories`, or use ",
           "cutpoints = \"shared\".")
  }
  list(id = id, message = message)
}

#' Refuse a fit of ordered outcomes in a function that does not read it yet
#' @param object An `mlumr_fit` or `mlumr_mi_fit`, or anything else, which
#'   passes.
#' @param what The function's name, for the message.
#' @noRd
.refuse_ordered_fit <- function(object, what) {
  if (is.list(object) && identical(object[["family"]], "ordered") &&
        inherits(object, c("mlumr_fit", "mlumr_mi_fit"))) {
    stop(sprintf("%s() does not read fits of ordered categorical outcomes yet.",
                 what), call. = FALSE)
  }
  invisible(TRUE)
}

#' Refuse the scores of an ordered fit that are not built yet
#'
#' The pointwise log likelihood of a patient and of an aggregate row is the
#' program's, and the observation, arm and aggregate units sum it. The study
#' unit and moment matching need code of their own for the gaps.
#' @noRd
.refuse_ordered_scores <- function(object, unit, moment_match, what) {
  if (!identical(object[["family"]], "ordered")) return(invisible(TRUE))
  if (identical(unit, "study")) {
    stop(sprintf(paste0("%s() does not read fits of ordered categorical ",
                        "outcomes by study yet: use unit = \"observation\", ",
                        "\"arm\" or \"aggregate\"."), what), call. = FALSE)
  }
  if (!is.null(moment_match)) {
    stop(sprintf(paste0("%s() does not moment match fits of ordered ",
                        "categorical outcomes yet: use moment_match = FALSE."),
                 what), call. = FALSE)
  }
  invisible(TRUE)
}
