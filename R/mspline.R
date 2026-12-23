#' Choose M-spline knots for a flexible-baseline survival model
#'
#' Place boundary and internal knots for the M-spline baseline hazard used by
#' the flexible survival models (`distribution = "mspline"` or `"pexp"`). Knots
#' are chosen from the pooled event/censoring times of the index IPD and the
#' reconstructed comparator pseudo-IPD.
#'
#' @param data An `mlumr_data` object (survival family) from [combine_data()].
#' @param n_knots Number of internal knots (default 7; capped at 50). Use a
#'   smaller value when events are scarce; the recommended rule of thumb is to
#'   keep the number of spline coefficients (`n_knots + degree + 1`) below half
#'   the number of events.
#' @param type Internal-knot placement: `"quantile"` (default, at quantiles of
#'   the pooled event times) or `"equal"` (evenly spaced between the boundaries).
#' @param aux_by,distribution,mspline_degree,intercepts For data with more
#'   than two treatments or studies: the baseline grouping, the flexible
#'   baseline and the intercepts of the planned fit, as in [mlumr()], with
#'   its defaults. `aux_by = NULL` means `".study"` and `intercepts = NULL`
#'   means `"study"`; `distribution` is `"mspline"` (default) or `"pexp"`,
#'   which sets the spline degree (3 or 0), and `mspline_degree`, when
#'   given, must agree with it, as in [mlumr()]. The intercepts decide which
#'   arms must share a spline column under one baseline. For two-treatment
#'   data they are not used and must be left at their defaults.
#' @param aux_regression The shape regression of the planned fit, as in
#'   [mlumr()], with its refusals. Under it every arm shares one set of
#'   knots over all the times, whatever `aux_by` is, and the result is that
#'   one set, the only form `knots` then takes. For two-treatment data the
#'   knots are those of the shared baseline either way.
#'
#' @return A list with `internal` (internal knot locations), `boundary` (lower
#'   and upper boundary knots) and `n_knots` (the realized number of internal
#'   knots after dropping any that coincide with the boundaries). For data
#'   with more than two treatments or studies and a baseline per study or
#'   treatment, a list of such knots named by the shape groups (the study
#'   labels under `aux_by = ".study"`, the treatment labels under `".trt"`),
#'   the form the `knots` argument of [mlumr()] takes.
#'
#' @details
#' The lower boundary knot is fixed at 0 (not the minimum delayed-entry time),
#' so the cumulative hazard is anchored at `H(0) = 0` and stays continuous with
#' the backward constant-hazard extrapolation; delayed-entry times (> 0) are
#' evaluated on the basis. The upper boundary knot is the maximum observed time
#' across both data sources. The M-spline basis is normalized so that the
#' baseline cumulative hazard equals 1 at the upper boundary; the hazard scale
#' is carried by the model intercepts.
#'
#' For data with more than two treatments or studies the knots are those
#' [mlumr()] places for the same data and arguments, so passing the result as
#' `knots` gives the same fit. With `aux_by = "none"` one set of knots is
#' placed over the times of every arm. With a baseline per study or
#' treatment each shape group gets knots over its own arms' times
#' (patient-level rows and reconstructed patients), and the number of
#' internal knots is reduced, with a message, until every group realizes the
#' same number of spline coefficients, which happens when tied event times
#' collapse quantile knots in some groups only. With `type = "equal"` each
#' group's knots are evenly spaced over its own follow-up, which [mlumr()]
#' does not place itself.
#'
#' @examples
#' \dontrun{
#' # Build a survival network, then choose M-spline baseline knots:
#' dat <- combine_data(index_ipd, comparator_agd)
#' knots <- make_knots(dat, n_knots = 5)
#' knots$boundary  # lower (0) and upper boundary knots
#' knots$internal  # internal knot locations
#' }
#' @seealso [mlumr()] with `distribution = "mspline"`.
#' @export
make_knots <- function(data, n_knots = 7, type = c("quantile", "equal"),
                       aux_by = NULL, distribution = c("mspline", "pexp"),
                       mspline_degree = NULL, intercepts = NULL,
                       aux_regression = NULL) {
  .refuse_imputed(data, "make_knots")
  type <- match.arg(type)
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be created with combine_data()", call. = FALSE)
  }
  if ((data$family %||% "") != "survival") {
    stop("make_knots() requires a survival mlumr_data object", call. = FALSE)
  }
  if (!is.numeric(n_knots) || length(n_knots) != 1L || n_knots < 0 ||
        n_knots != floor(n_knots) || n_knots > 50) {
    stop("`n_knots` must be an integer in [0, 50]", call. = FALSE)
  }

  # The shape regression's own checks, as mlumr() makes them; mlumr()
  # judges the coefficients' identification over every arm, not within the
  # patient-level arms.
  aux_reg <- .resolve_aux_regression(
    aux_regression, data, .survival_distribution_info(match.arg(distribution)),
    check_ipd = FALSE
  )
  if (.is_network_data(data)) {
    return(.network_knots(data, n_knots, type, aux_by,
                          match.arg(distribution), mspline_degree,
                          intercepts, shared_knots = !is.null(aux_reg)))
  }
  if (!is.null(aux_by) || !missing(distribution) ||
        !is.null(mspline_degree) || !is.null(intercepts)) {
    stop("`aux_by`, `distribution`, `mspline_degree` and `intercepts` apply ",
         "to data with more than two treatments or studies. For ",
         "two-treatment data make_knots() places the knots of a shared ",
         "baseline.", call. = FALSE)
  }

  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  all_times <- c(ipd[[".time"]], pseudo[[".time"]])
  event_times <- c(ipd[[".time"]][ipd[[".status"]] == 1],
                   pseudo[[".time"]][pseudo[[".status"]] == 1])
  .knots_from_times(all_times, event_times, n_knots, type)
}

#' Knots of data of the second shape, as mlumr() places them
#'
#' The layout of `.layout_skeleton()` with the planned intercepts (the
#' slope model does not move the intercepts, so `"spfa"` stands for
#' either), the study check of `.validate_survival_studies()`, the shape
#' groups of `.survival_shape_groups()`, the rows of
#' `.survival_group_rows()` and the bases of `.survival_group_basis_specs()`:
#' the functions mlumr() calls, with their checks and messages. Under shape
#' regression (`shared_knots`) one set of knots for every group, as mlumr()
#' places it.
#' @noRd
.network_knots <- function(data, n_knots, type, aux_by, distribution,
                           mspline_degree, intercepts = NULL,
                           shared_knots = FALSE) {
  .resolve_aux_strata(aux_by)
  # The degree and the controls as mlumr() resolves and checks them.
  degree <- .survival_distribution_info(distribution)$mspline_degree
  if (!is.null(mspline_degree)) {
    degree <- .resolve_mspline_degree(mspline_degree, degree, distribution)
  }
  .validate_survival_controls(NULL, NULL, mspline_degree, n_knots,
                              distribution = distribution)
  layout <- .layout_skeleton(data, model = "spfa", intercepts = intercepts)
  .validate_survival_studies(data, aux_by, layout)
  groups <- .survival_shape_groups(data, layout, aux_by)
  rows <- .survival_group_rows(data, layout, groups)
  shape <- function(knots) {
    list(internal = knots$internal, boundary = knots$boundary,
         n_knots = length(knots$internal))
  }
  if (type == "equal") {
    # Evenly spaced knots, which mlumr() does not place itself.
    equal <- function(p) {
      .knots_from_times(p[[".time"]], p[[".time"]][p[[".status"]] == 1],
                        n_knots, "equal")
    }
    if (groups$n == 1L || shared_knots) {
      return(equal(do.call(rbind, rows$parts)))
    }
    return(lapply(rows$parts, equal))
  }
  specs <- .survival_group_basis_specs(data, groups, rows, n_knots, NULL,
                                       degree, shared_knots = shared_knots)
  if (groups$n == 1L || shared_knots) return(shape(specs[[1L]]))
  stats::setNames(lapply(specs, shape), groups$label)
}



#' Knot placement from a single set of survival times
#'
#' The core of [make_knots()], applied either to the pooled times (one shared
#' baseline) or to each study's own times (`aux_by = ".study"`). Per-study
#' boundary knots keep a stratified baseline identified: a basis function with
#' no support over a study's observed period leaves its spline scale free to
#' trade off against the intercept.
#'
#' @param all_times All observed times for the stratum (events and censorings).
#' @param event_times Event times only; falls back to `all_times` if empty.
#' @param n_knots Number of internal knots.
#' @param type `"quantile"` (event-time quantiles) or `"equal"` (equally spaced).
#' @return A list with `internal`, `boundary`, and `n_knots`.
#' @noRd
.knots_from_times <- function(all_times, event_times, n_knots,
                              type = c("quantile", "equal")) {
  type <- match.arg(type)
  if (length(event_times) == 0L) event_times <- all_times

  # Anchor at t = 0, not at the minimum entry time, so H(0) = 0 stays
  # continuous with the backward extrapolation under delayed entry.
  lower <- 0
  upper <- max(all_times, na.rm = TRUE)
  if (!is.finite(upper) || upper <= lower) {
    stop("Could not determine valid boundary knots from the survival times",
         call. = FALSE)
  }

  internal <- numeric(0)
  if (n_knots >= 1L) {
    probs <- seq_len(n_knots) / (n_knots + 1)
    internal <- if (type == "quantile") {
      unname(stats::quantile(event_times, probs = probs, names = FALSE))
    } else {
      lower + probs * (upper - lower)
    }
  }
  internal <- sort(unique(internal[internal > lower & internal < upper]))

  list(internal = internal, boundary = c(lower, upper), n_knots = length(internal))
}


#' Build an M-spline basis specification
#'
#' @param knots A list from [make_knots()] (`internal`, `boundary`).
#' @param degree Spline degree: 3 (cubic M-spline) or 0 (piecewise exponential).
#' @return A basis spec list with `internal`, `boundary`, `degree`, `n_scoef`.
#' @noRd
.build_mspline_basis <- function(knots, degree) {
  spec <- list(
    internal = knots$internal,
    boundary = knots$boundary,
    degree = as.integer(degree)
  )
  probe <- splines2::mSpline(
    mean(knots$boundary),
    knots = spec$internal, degree = spec$degree,
    Boundary.knots = spec$boundary, intercept = TRUE
  )
  spec$n_scoef <- ncol(probe)
  spec
}


#' Evaluate an M-spline (or integrated I-spline) basis at given times
#'
#' Values outside the boundary knots are extrapolated with constant boundary
#' hazards. For the integrated basis, this adds a linear tail beyond the
#' boundary so cumulative hazards continue increasing. Times at or before zero
#' contribute no cumulative hazard.
#'
#' @param spec A basis spec from [.build_mspline_basis()].
#' @param times Numeric vector of evaluation times.
#' @param integral If `TRUE`, return the integrated (I-spline) basis; otherwise
#'   the M-spline basis.
#' @return A numeric matrix with `length(times)` rows and `spec$n_scoef` columns.
#' @noRd
.eval_basis <- function(spec, times, integral = FALSE) {
  if (length(times) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = spec$n_scoef))
  }
  lower <- spec$boundary[1]
  upper <- spec$boundary[2]
  times_clamped <- pmin(pmax(times, lower), upper)
  basis <- splines2::mSpline(
    times_clamped,
    knots = spec$internal, degree = spec$degree,
    Boundary.knots = spec$boundary, intercept = TRUE, integral = integral
  )
  basis <- matrix(as.numeric(basis), nrow = length(times), ncol = spec$n_scoef)
  if (integral) {
    before_zero <- times <= 0
    before_lower <- times > 0 & times < lower
    after_upper <- times > upper

    if (any(before_lower)) {
      lower_haz <- splines2::mSpline(
        rep(lower, sum(before_lower)),
        knots = spec$internal, degree = spec$degree,
        Boundary.knots = spec$boundary, intercept = TRUE, integral = FALSE
      )
      lower_haz <- matrix(as.numeric(lower_haz), nrow = sum(before_lower),
                          ncol = spec$n_scoef)
      basis[before_lower, ] <- times[before_lower] * lower_haz
    }

    if (any(after_upper)) {
      upper_haz <- splines2::mSpline(
        rep(upper, sum(after_upper)),
        knots = spec$internal, degree = spec$degree,
        Boundary.knots = spec$boundary, intercept = TRUE, integral = FALSE
      )
      upper_haz <- matrix(as.numeric(upper_haz), nrow = sum(after_upper),
                          ncol = spec$n_scoef)
      basis[after_upper, ] <- basis[after_upper, ] +
        (times[after_upper] - upper) * upper_haz
    }

    if (any(before_zero)) {
      basis[before_zero, ] <- 0
    }
  }
  basis
}


#' RW1 anchor for the log-ratio spline coefficients (centers on a flat baseline)
#'
#' Returns the inverse-softmax (length `n_scoef - 1`) of the M-spline coefficient
#' vector that produces a **constant baseline hazard**, so the RW1 smoothing
#' prior is centered on a flat baseline even when the knots are unevenly spaced.
#' Combined in Stan as `softmax(append_row(0, lscoef_prior_mean))`, this recovers
#' the constant-hazard simplex exactly. Uses the knot-spacing construction of
#' Jackson (arXiv:2306.03957); reimplemented from `multinma`
#' (GPL-3, `multinma:::mspline_constant_hazard`).
#' @noRd
.mspline_constant_hazard <- function(spec) {
  ord <- spec$degree + 1L
  n <- spec$n_scoef
  knots <- c(rep(spec$boundary[1], ord), spec$internal, rep(spec$boundary[2], ord))
  coefs <- (knots[(1:n) + ord] - knots[1:n]) / (ord * diff(spec$boundary))
  log(coefs[-1]) - log(coefs[1])           # inverse softmax (reference = coef 1)
}


#' Each shape group's bases on the prediction and RMST grids
#'
#' The flexible layout program (`mlumr_survival_mspline.stan`) reads the
#' prediction and RMST bases by shape group, as arrays whose first index is
#' the group. For two-treatment data group 1 is the index study's and group
#' `n_strata` the comparator's, so the arrays hold `pred_basis` and
#' `pred_basis_cmp` (and their integrated and RMST companions) in that order,
#' or `pred_basis` alone when the studies share a baseline.
#' @param stan_data Two-treatment flexible survival Stan data.
#' @return A list of `pred_basis_group`, `pred_ibasis_group` and
#'   `rmst_ibasis_group`, each `[n_strata, rows, n_scoef]`.
#' @noRd
.survival_group_bases <- function(stan_data) {
  source_of_group <- c(1L, rep(2L, stan_data$n_strata - 1L))
  by_group <- function(index, comparator) {
    out <- array(0, c(length(source_of_group), dim(index)))
    for (g in seq_along(source_of_group)) {
      out[g, , ] <- list(index, comparator)[[source_of_group[[g]]]]
    }
    out
  }
  list(
    pred_basis_group = by_group(stan_data$pred_basis, stan_data$pred_basis_cmp),
    pred_ibasis_group = by_group(stan_data$pred_ibasis,
                                 stan_data$pred_ibasis_cmp),
    rmst_ibasis_group = by_group(stan_data$rmst_ibasis,
                                 stan_data$rmst_ibasis_cmp)
  )
}


#' Knot-spacing-aware RW1 step weights for the spline coefficients
#'
#' Returns `sqrt` of the normalized knot gaps (length `n_scoef - 1`) so the RW1
#' increments are scaled by interval width under unevenly spaced knots.
#' Reimplemented from `multinma` (GPL-3, `multinma:::rw1_prior_weights`).
#' @noRd
.rw1_prior_weights <- function(spec) {
  ord <- spec$degree + 1L
  n <- spec$n_scoef
  knots <- c(rep(spec$boundary[1], ord), spec$internal, rep(spec$boundary[2], ord))
  wts <- if (ord == 1L) {
    (knots[2:n] - knots[1:(n - 1)]) / (knots[n] - spec$boundary[1])
  } else {
    (knots[(ord + 1):(n + ord - 1)] - knots[2:n]) / ((ord - 1) * diff(spec$boundary))
  }
  sqrt(wts)
}



#' The degree of a flexible baseline, confirmed against the distribution
#'
#' The degree defines the distribution ("pexp" is 0, "mspline" is 3), so a
#' contradicting override is refused.
#' @param mspline_degree The degree the caller asked for.
#' @param canonical The distribution's own degree, `NA` for a parametric one.
#' @param distribution The distribution name, for the messages.
#' @return The requested degree as an integer.
#' @noRd
.resolve_mspline_degree <- function(mspline_degree, canonical, distribution) {
  requested <- as.integer(mspline_degree)
  if (is.na(canonical)) {
    stop("`mspline_degree` applies only to the flexible baselines, ",
         "`distribution = \"mspline\"` (degree 3) or \"pexp\" ",
         "(degree 0). Got distribution = \"", distribution, "\".",
         call. = FALSE)
  }
  if (!identical(requested, canonical)) {
    stop("`mspline_degree = ", requested, "` contradicts `distribution = \"",
         distribution, "\"`, which is degree ", canonical, ". Use ",
         "`distribution = \"pexp\"` for a degree-0 piecewise-exponential ",
         "baseline or `distribution = \"mspline\"` for the degree-3 ",
         "M-spline; the fit would otherwise be reported under the wrong ",
         "name.", call. = FALSE)
  }
  requested
}

#' The knots of one basis over every arm's times
#'
#' The given knots, validated, or make_knots() on the rows of every study,
#' which it reads for two-treatment data alone. Read by `.shared_basis()`
#' and by the identification of a shape regression, which share this set.
#' @noRd
.shared_knot_set <- function(ipd, pseudo, knots, n_knots) {
  if (!is.null(knots)) {
    return(.validate_user_knots(knots, max(c(ipd[[".time"]],
                                             pseudo[[".time"]])), "shared"))
  }
  .knots_from_times(c(ipd[[".time"]], pseudo[[".time"]]),
                    c(ipd[[".time"]][ipd[[".status"]] == 1],
                      pseudo[[".time"]][pseudo[[".status"]] == 1]),
                    n_knots)
}

#' One M-spline basis shared by the index and comparator studies
#'
#' Pooled knots (or the knots given), checked for support on the pooled data
#' and for an overlap between the two studies.
#' @param data The combined data, for [make_knots()].
#' @param ipd The index study's individual data.
#' @param pseudo The comparator study's reconstructed pseudo-IPD.
#' @param knots Knots given by hand, or `NULL`.
#' @param n_knots Requested number of internal knots.
#' @param degree Spline degree.
#' @param parts For data of the second shape, the rows of each intercept as
#'   a named list of data frames (`.time`, `.status`, `.delay_time`); the
#'   overlap is then required among the intercepts. `NULL` for the index and
#'   comparator studies of two-treatment data. An empty list where several
#'   shape groups take these knots: each has coefficients of its own, so no
#'   overlap between groups is needed, and `.warn_group_baselines()` judges
#'   each group.
#' @return The basis spec.
#' @noRd
.shared_basis <- function(data, ipd, pseudo, knots, n_knots, degree,
                          parts = NULL) {
  observed_max <- max(c(ipd[[".time"]], pseudo[[".time"]]))
  spec <- .build_mspline_basis(.shared_knot_set(ipd, pseudo, knots, n_knots),
                               degree)
  # The shared basis needs the same support check: a boundary far past
  # the data leaves unsupported columns.
  .assert_basis_support(spec, observed_max, "shared",
                        c(ipd[[".delay_time"]], pseudo[[".delay_time"]]),
                        c(ipd[[".time"]], pseudo[[".time"]]),
                        c(ipd[[".time"]][ipd[[".status"]] == 1],
                          pseudo[[".time"]][pseudo[[".status"]] == 1]),
                        user_knots = !is.null(knots))
  # Support per column is not enough with one shared simplex: the two
  # studies must overlap on some column.
  if (!is.null(parts)) {
    .assert_shared_basis_identified(spec, .basis_studies(parts))
    return(spec)
  }
  .assert_shared_basis_identified(
    spec, .basis_studies(list(index = ipd, comparator = pseudo))
  )
  spec
}

#' Per-study M-spline bases of matching dimension
#'
#' One basis per stratum from that study's own observed times, which is what
#' keeps a stratified flexible baseline identified. The Stan models share one
#' simplex dimension across strata, so when tied event times collapse
#' quantile knots in one study only, the internal-knot count is reduced until
#' both studies agree; a pooled fallback would restore the nonidentified
#' configuration the per-study knots exist to prevent.
#'
#' @param ipd The index study's individual data (`.time`, `.status`).
#' @param pseudo The comparator study's reconstructed pseudo-IPD.
#' @param n_knots Requested number of internal knots.
#' @param degree Spline degree (3 = cubic M-spline, 0 = piecewise exponential).
#' @return A list with `index` and `comparator` basis specs of equal
#'   `n_scoef`, and `n_knots` (the realized count actually used).
#' @noRd
.matched_per_study_bases <- function(ipd, pseudo, n_knots, degree) {
  specs <- .matched_group_bases(list(index = ipd, comparator = pseudo),
                                n_knots, degree)
  list(index = specs[[1L]], comparator = specs[[2L]],
       n_knots = attr(specs, "n_knots"))
}

#' M-spline bases of matching dimension, one per group of rows
#'
#' The rule of [.matched_per_study_bases()] for any number of groups: each
#' group's knots at quantiles of its own event times, the internal-knot
#' count reduced until every group realizes the same number of
#' coefficients, and each basis checked for support over its group's risk
#' set.
#' @param parts A named list of data frames (`.time`, `.status`,
#'   `.delay_time`), one per group; the names label the support checks.
#' @param words The groups in words for the messages, or `NULL` for the
#'   index and comparator studies of two-treatment data.
#' @inheritParams .matched_per_study_bases
#' @return A list of basis specs, one per group, with attribute `n_knots`
#'   (the realized count).
#' @noRd
.matched_group_bases <- function(parts, n_knots, degree, words = NULL) {
  build <- function(nk) {
    lapply(parts, function(p) {
      .build_mspline_basis(.knots_from_times(
        p[[".time"]], p[[".time"]][p[[".status"]] == 1], nk
      ), degree)
    })
  }
  together <- if (is.null(words)) {
    "the index and comparator"
  } else {
    sprintf("the shape groups' (%s)", paste(words, collapse = ", "))
  }

  # A degree-3 basis with no internal knots still has four coefficients; a
  # degree-0 one collapses to a constant hazard, so it keeps one knot.
  min_nk <- if (degree >= 1L) 0L else 1L

  nk <- as.integer(n_knots)
  repeat {
    specs <- build(nk)
    if (length(unique(vapply(specs, `[[`, numeric(1), "n_scoef"))) == 1L) {
      break
    }
    nk <- nk - 1L
    if (nk < min_nk) {
      if (is.null(words)) {
        stop("Could not place per-study M-spline knots of equal dimension: ",
             "the index and comparator studies realize different numbers of ",
             "internal knots at every `n_knots` down to ", min_nk, ", which ",
             "happens when tied event times collapse quantile knots in one ",
             "study only. Reduce the number of distinct tied times in the ",
             "reconstructed comparator curve, or fit a parametric ",
             "`distribution` instead.", call. = FALSE)
      }
      stop("Could not place M-spline knots of equal dimension for ", together,
           " bases: they realize different numbers of internal knots at ",
           "every `n_knots` down to ", min_nk, ", which happens when tied ",
           "event times collapse quantile knots in some groups only. Reduce ",
           "the number of distinct tied times in the reconstructed curves, ",
           "use `aux_by = \"none\"`, or fit a parametric `distribution` ",
           "instead.", call. = FALSE)
    }
  }

  if (nk < as.integer(n_knots)) {
    if (is.null(words)) {
      message("Reduced `n_knots` from ", n_knots, " to ", nk,
              " so the index and comparator M-spline bases have the same ",
              "dimension (tied event times collapsed quantile knots in one ",
              "study). Each study still gets knots over its own observed ",
              "times.")
    } else {
      message("Reduced `n_knots` from ", n_knots, " to ", nk, " so ",
              together, " M-spline bases have the same dimension (tied ",
              "event times collapsed quantile knots in some groups). Each ",
              "group still gets knots over its own observed times.")
    }
  }

  attr(specs, "n_knots") <- nk
  # Support is judged over the period each study was at risk, so a column
  # living only before the earliest entry counts as unsupported.
  for (g in seq_along(parts)) {
    p <- parts[[g]]
    .assert_basis_support(specs[[g]], max(p[[".time"]]), names(parts)[[g]],
                          p[[".delay_time"]], p[[".time"]],
                          p[[".time"]][p[[".status"]] == 1])
  }
  specs
}

#' M-spline bases from knots given by hand, one per group of rows
#'
#' For data of the second shape with a baseline per study or treatment:
#' `knots` is a list named by the group labels (study or treatment labels),
#' one [make_knots()]-like specification each, every group's covering its
#' own follow-up, with one number of coefficients for every group.
#' @param knots The `knots` of [mlumr()].
#' @param parts As in [.matched_group_bases()], named by the group labels.
#' @param degree Spline degree.
#' @return A list of basis specs, one per group.
#' @noRd
.user_group_bases <- function(knots, parts, degree) {
  groups <- names(parts)
  if (!is.list(knots) || is.null(names(knots)) ||
        !setequal(names(knots), groups) || anyDuplicated(names(knots))) {
    stop(sprintf(paste0(
      "With a baseline per shape group, `knots` must be a list named by the ",
      "groups (%s), one knot specification each."
    ), paste(groups, collapse = ", ")), call. = FALSE)
  }
  specs <- lapply(groups, function(g) {
    p <- parts[[g]]
    spec <- .build_mspline_basis(
      .validate_user_knots(knots[[g]], max(p[[".time"]]), g), degree
    )
    .assert_basis_support(spec, max(p[[".time"]]), g, p[[".delay_time"]],
                          p[[".time"]], p[[".time"]][p[[".status"]] == 1],
                          user_knots = TRUE)
    spec
  })
  if (length(unique(vapply(specs, `[[`, numeric(1), "n_scoef"))) > 1L) {
    stop("The knot specifications of the shape groups must produce the same ",
         "number of spline coefficients.", call. = FALSE)
  }
  specs
}


#' Per-study M-spline bases from knots given by hand
#'
#' Each study's knots must cover its own follow-up, and its basis gets the
#' support check [.matched_per_study_bases()] gives the knots it places.
#' @param knots A named list with `index` and `comparator` knot
#'   specifications.
#' @inheritParams .matched_per_study_bases
#' @return A list with `index` and `comparator` basis specs.
#' @noRd
.user_per_study_bases <- function(knots, ipd, pseudo, degree) {
  if (!is.list(knots) || !all(c("index", "comparator") %in% names(knots))) {
    stop("With `aux_by = \".study\"`, `knots` must be a named list with ",
         "`index` and `comparator` knot specifications.", call. = FALSE)
  }
  one <- function(arm, label) {
    spec <- .build_mspline_basis(
      .validate_user_knots(knots[[label]], max(arm[[".time"]]), label), degree
    )
    .assert_basis_support(spec, max(arm[[".time"]]), label,
                          arm[[".delay_time"]], arm[[".time"]],
                          arm[[".time"]][arm[[".status"]] == 1],
                          user_knots = TRUE)
    spec
  }
  list(index = one(ipd, "index"), comparator = one(pseudo, "comparator"))
}


#' Which basis columns carry likelihood over one study's observed risk set
#'
#' Shared by [.assert_basis_support()] and
#' [.assert_shared_basis_identified()], so what counts as support is decided
#' once.
#'
#' @param spec A basis spec from [.build_mspline_basis()].
#' @param observed_max Largest observed time; used when `exit` is absent.
#' @param entry,exit,event Delayed-entry, exit and event times.
#' @return A logical vector with one entry per basis column. All `TRUE` when
#'   there is no risk period to evaluate over, which is not this function's to
#'   refuse.
#' @noRd
.live_basis_columns <- function(spec, observed_max, entry = NULL, exit = NULL,
                                event = NULL) {
  # Evaluate at structural points (knots, inter-knot midpoints, boundaries),
  # not a uniform grid that can miss a narrow degree-0 interval.
  risk <- .risk_intervals(entry, exit, observed_max)
  knots <- sort(unique(c(spec$boundary, spec$internal)))
  # Only within each covered stretch: nobody is at risk in the gaps.
  grid <- unlist(lapply(risk, function(iv) {
    b <- sort(unique(c(iv[["lo"]], iv[["hi"]],
                       knots[knots > iv[["lo"]] & knots < iv[["hi"]]])))
    if (length(b) < 2L) {
      return(numeric(0))
    }
    mids <- (utils::head(b, -1L) + b[-1L]) / 2
    inner <- seq(iv[["lo"]], iv[["hi"]], length.out = 66L)
    # Strictly inside: an endpoint carries no exposure.
    c(mids, inner[-c(1L, length(inner))])
  }))
  # The event term evaluates the hazard at each event time, so a column
  # positive only there still carries likelihood.
  grid <- c(grid, event[is.finite(event)])
  grid <- sort(unique(grid[is.finite(grid)]))
  if (!length(grid)) {
    return(rep(TRUE, spec$n_scoef))
  }
  b <- .eval_basis(spec, grid, integral = FALSE)
  # Support is structural: positive somewhere, whatever the time unit.
  apply(is.finite(b) & b > 0, 2, any)
}


#' Refuse a shared baseline whose weights float against the study intercepts
#'
#' With `aux_by = "none"` the model carries one weight simplex and a
#' separate intercept per study, so if the studies' exposure falls on
#' disjoint sets of basis columns, mass can be moved between the sets and
#' absorbed exactly by the intercepts while the treatment contrast moves
#' freely. What rules it out is that the studies and the columns they touch
#' form one connected component. Connectivity is exact for a degree-0 basis
#' and necessary rather than sufficient above it.
#'
#' @param spec A basis spec from [.build_mspline_basis()].
#' @param studies A named list; each element a list with `observed_max`,
#'   `entry`, `exit` and `event`.
#' @return `TRUE`, invisibly.
#' @noRd
.assert_shared_basis_identified <- function(spec, studies) {
  seen_study <- .linked_studies(.study_basis_columns(spec, studies))
  if (all(seen_study)) {
    return(invisible(TRUE))
  }
  reached <- names(studies)[seen_study]
  cut_off <- names(studies)[!seen_study]
  stop("The shared baseline is unidentified: ",
       paste(reached, collapse = ", "), " and ",
       paste(cut_off, collapse = ", "),
       " are observed over disjoint sets of spline columns, so the weights on ",
       "one set can be rescaled and absorbed exactly by the study intercepts. ",
       "Give each study its own baseline with `aux_by = \".study\"`, or ",
       "reduce `n_knots` until the studies share a column.", call. = FALSE)
}

#' The basis columns each study informs, one matrix column per study
#' @inheritParams .assert_shared_basis_identified
#' @noRd
.study_basis_columns <- function(spec, studies) {
  inc <- vapply(studies, function(st) {
    .live_basis_columns(spec, st$observed_max, st$entry, st$exit, st$event)
  }, logical(spec$n_scoef))
  matrix(inc, nrow = spec$n_scoef, ncol = length(studies),
         dimnames = list(NULL, names(studies)))
}

#' Which studies the basis columns tie to the first one
#' @param inc `.study_basis_columns()`.
#' @noRd
.linked_studies <- function(inc) {
  if (ncol(inc) < 2L) return(rep(TRUE, ncol(inc)))
  # Grow one component out from the first study.
  seen_study <- c(TRUE, rep(FALSE, ncol(inc) - 1L))
  seen_col <- rep(FALSE, nrow(inc))
  repeat {
    next_col <- seen_col | apply(inc[, seen_study, drop = FALSE], 1, any)
    next_study <- seen_study | apply(inc[next_col, , drop = FALSE], 2, any)
    if (identical(next_col, seen_col) && identical(next_study, seen_study)) {
      break
    }
    seen_col <- next_col
    seen_study <- next_study
  }
  seen_study
}

#' Warn about spline baselines their own shape group does not determine
#'
#' Each shape group has a simplex of its own, so its own rows must reach
#' every column, and its own intercepts must be tied by shared columns. A
#' column nobody of the group reaches, or two sets of intercepts over
#' disjoint columns, leave weight that moves against the intercepts at no
#' cost in fit. One group over every row is refused instead
#' (`.shared_basis()`).
#' @param specs One basis spec per group.
#' @param rows Per group, the rows of each of its intercepts as a named list
#'   of data frames (`.time`, `.status`, `.delay_time`).
#' @param words The groups in words.
#' @param decide What sets such a baseline: the priors of [mlumr()], or the
#'   smoothing of [stc()].
#' @noRd
.warn_group_baselines <- function(specs, rows, words,
                                  decide = "the priors decide") {
  said <- unlist(lapply(seq_along(specs), function(g) {
    inc <- .study_basis_columns(specs[[g]], .basis_studies(rows[[g]]))
    unseen <- which(!apply(inc, 1L, any))
    tied <- .linked_studies(inc)
    c(if (length(unseen)) {
      sprintf(paste("nobody of %s is at risk where spline column%s %s of %d",
                    "%s positive"),
              words[[g]], if (length(unseen) > 1L) "s" else "",
              paste(unseen, collapse = ", "), nrow(inc),
              if (length(unseen) > 1L) "are" else "is")
    },
    if (!all(tied)) {
      sprintf("within %s, %s and %s are observed over disjoint spline columns",
              words[[g]], paste(colnames(inc)[tied], collapse = ", "),
              paste(colnames(inc)[!tied], collapse = ", "))
    })
  }))
  if (length(said)) {
    warning("The data do not determine a flexible baseline: ",
            paste(said, collapse = "; "), ". Weight on those columns can ",
            "move against the intercepts with little or no change in the ",
            "likelihood, so ", decide, " the baseline there, and with ",
            "it predictions at other times or covariate values. Reduce ",
            "`n_knots`, choose another `aux_by`, or fit a parametric ",
            "`distribution`.", call. = FALSE)
  }
  invisible(NULL)
}

#' The arguments of `.live_basis_columns()` for lists of rows
#' @noRd
.basis_studies <- function(parts) {
  lapply(parts, function(p) {
    list(observed_max = max(p[[".time"]]), entry = p[[".delay_time"]],
         exit = p[[".time"]], event = p[[".time"]][p[[".status"]] == 1])
  })
}


#' What to change when basis columns have no support
#'
#' Knots placed automatically are fixed by asking for fewer; knots given by
#' hand are fixed by moving the one that bounds an empty column, so each
#' column is named with the knot interval it spans.
#' @param spec A basis spec from [.build_mspline_basis()].
#' @param dead The unsupported column indices.
#' @param label Study label.
#' @param user_knots Whether the knots were given by hand.
#' @return The sentence to end the refusal with.
#' @noRd
.basis_support_remedy <- function(spec, dead, label, user_knots) {
  if (!user_knots) return("Reduce `n_knots`.")
  # Column j of a degree-d basis spans knots j to j + d + 1 of the full
  # sequence, with each boundary repeated d + 1 times.
  full <- c(rep(spec$boundary[1], spec$degree + 1L), sort(spec$internal),
            rep(spec$boundary[2], spec$degree + 1L))
  spans <- vapply(dead, function(j) {
    sprintf("(%s, %s] for column %d", format(full[j], digits = 4),
            format(full[j + spec$degree + 1L], digits = 4), j)
  }, character(1))
  paste0("Move or remove the knot that leaves the ", label, " study without ",
         "data in a column's knot interval: ", paste(spans, collapse = ", "),
         ".")
}


#' Stop if any basis column has no support over a study's observed period
#'
#' An unsupported column is the nonidentification condition: simplex mass can
#' be parked on it and traded against the study intercept at no cost in fit.
#'
#' @param spec A basis spec from [.build_mspline_basis()].
#' @param observed_max The largest time that study actually observed.
#' @param label Study label used in the error message.
#' @param entry,exit The study's per-subject entry and exit times; omit both
#'   for data with no delayed entry.
#' @param event The study's event times, or `NULL`.
#' @param user_knots Whether the knots were given by hand, so the refusal
#'   names the knot interval to change rather than asking for fewer knots.
#' @return `TRUE`, invisibly.
#' @noRd
.assert_basis_support <- function(spec, observed_max, label,
                                  entry = NULL, exit = NULL, event = NULL,
                                  user_knots = FALSE) {
  risk <- .risk_intervals(entry, exit, observed_max)
  at_risk_start <- risk[[1L]][["lo"]]
  live <- .live_basis_columns(spec, observed_max, entry, exit, event)
  dead <- which(!live)
  if (length(dead) > 0L) {
    where <- if (length(risk) > 1L || at_risk_start > 0) {
      paste0("its observed risk set (",
             paste(vapply(risk, function(iv) {
               sprintf("[%s, %s]", format(iv[["lo"]], digits = 4),
                       format(iv[["hi"]], digits = 4))
             }, character(1)), collapse = " and "), ")")
    } else {
      "its observed follow-up"
    }
    stop("The ", label, " study's M-spline basis has ", length(dead),
         " column(s) with no support over ", where, " (columns ",
         paste(dead, collapse = ", "), "). That is an exact likelihood ridge: ",
         "the spline scale is unidentified against the study intercept. ",
         if (length(risk) > 1L || at_risk_start > 0) {
           paste0("Nobody is under observation outside that risk set, so a ",
                  "column supported only there enters no event hazard and no ",
                  "exposure increment. ")
         } else {
           ""
         },
         .basis_support_remedy(spec, dead, label, user_knots), call. = FALSE)
  }
  if (at_risk_start > 0) {
    # Below the earliest entry the hazard is extrapolated under the spline
    # restrictions; conditioning on survival to a landmark cancels it.
    message("The ", label, " study enters at ",
            format(at_risk_start, digits = 4),
            ", so nobody was at risk below that time and its hazard there is ",
            "extrapolated under the spline restrictions rather than observed. ",
            "Absolute survival and RMST integrate from 0 and depend on that ",
            "stretch; conditioning on survival to a landmark cancels it, so ",
            "compare survival conditional on reaching entry, or report RMST ",
            "from a landmark at or after it.")
  }
  invisible(TRUE)
}


#' The stretches of time a study actually had someone under observation
#'
#' The union of each subject's `[entry, exit]`, merged, so a gap with an
#' empty risk set is not treated as observed. Without entry times this is
#' one interval from zero.
#'
#' @param entry Entry times, or `NULL`.
#' @param exit Exit times, or `NULL`.
#' @param observed_max Last observed time, used when `exit` is absent.
#' @return A list of `c(lo, hi)` intervals, in increasing order.
#' @noRd
.risk_intervals <- function(entry, exit, observed_max) {
  whole <- list(c(lo = 0, hi = observed_max))
  if (is.null(entry) || !is.numeric(entry) || !length(entry)) {
    return(whole)
  }
  if (is.null(exit) || !is.numeric(exit) || length(exit) != length(entry)) {
    # Entry times without exits still say where observation starts.
    lo <- suppressWarnings(min(entry[is.finite(entry)]))
    if (!is.finite(lo)) {
      return(whole)
    }
    return(list(c(lo = max(0, lo), hi = observed_max)))
  }
  # Compare against the clamped lower bound, so an interval entirely before
  # zero is dropped rather than inverted.
  keep <- is.finite(entry) & is.finite(exit) & exit > pmax(0, entry)
  if (!any(keep)) {
    return(whole)
  }
  lo <- pmax(0, entry[keep])
  hi <- exit[keep]
  ord <- order(lo)
  lo <- lo[ord]
  hi <- hi[ord]
  out <- list()
  cur <- c(lo = lo[[1L]], hi = hi[[1L]])
  for (i in seq_along(lo)[-1L]) {
    if (lo[[i]] <= cur[["hi"]]) {
      cur[["hi"]] <- max(cur[["hi"]], hi[[i]])
    } else {
      out[[length(out) + 1L]] <- cur
      cur <- c(lo = lo[[i]], hi = hi[[i]])
    }
  }
  out[[length(out) + 1L]] <- cur
  out
}
