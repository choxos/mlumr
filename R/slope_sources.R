# check_identification() for data with more than two treatments or studies:
# which studies inform each slope parameter, which only borrow it, the
# aggregate row geometry where aggregate rows alone inform a slope group, and
# for a relaxed fit the slopes as a prognostic slope plus interactions.

#' Is this a fit, or a fit to imputed data, of the second shape?
#' @noRd
.is_network_fit <- function(x) {
  if (inherits(x, "mlumr_mi_fit")) x <- x$fits[[1L]]
  inherits(x, "mlumr_fit") && .is_network_data(x$data)
}

#' Refuse the arguments of the second shape for two-treatment input
#' @param args Named list of the arguments as given.
#' @noRd
.refuse_network_args <- function(args) {
  given <- names(args)[!vapply(args, is.null, logical(1))]
  if (!length(given)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s apply to data with more than two treatments or studies. For ",
    "two-treatment data and fits, check_identification() reads the ",
    "comparator coefficients of the relaxed model."
  ), .name_list(given)), call. = FALSE)
}

#' Backquoted names joined as prose: `a`, `b` and `c`
#' @noRd
.name_list <- function(x) .and_list(sprintf("`%s`", x))

#' Words joined as prose: a, b and c
#' @noRd
.and_list <- function(x) {
  if (length(x) == 1L) return(x)
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

#' The report for data of the second shape, before fitting
#' @noRd
.slope_sources_data <- function(data, verbose, link, layout_args,
                                reference, aux_by = NULL) {
  if (!is.null(reference)) {
    stop("`reference` names the reference treatment of the interactions a ",
         "relaxed fit reports; data have no posterior to take them from.",
         call. = FALSE)
  }
  layout <- do.call(.layout_skeleton, c(list(data), layout_args))
  if (identical(data$family, "survival")) {
    .validate_survival_studies(data, aux_by, layout)
  }
  # `link` is resolved by check_identification() through
  # .resolve_likelihoods(), as mlumr() resolves it.
  out <- .slope_sources(data, layout, link, aux_by)
  out$joint <- .joint_identification(
    data, check_link(data$family %||% "binomial", link)$link
  )
  if (verbose) {
    .print_slope_sources(out)
    .print_joint_identification(out$joint)
  }
  invisible(out)
}

#' Which imputations' identification differs from the first's, and in what
#'
#' The whole verdict of each imputation is compared: the report of
#' `.slope_sources()` (slopes, sources and their roles, geometry, shape
#' groups, baseline kind, shape regression verdicts and whatever else it
#' carries) and the tables the fit stored, from which mlumr() stopped or
#' warned. Only the fields named in `exclude` are left out, so a field
#' added later is compared without being listed here. The fields of the
#' report that hold no verdict are those computed after this comparison.
#' @param verdicts One `.slope_sources()` result per imputation.
#' @param fits The fits, one per imputation.
#' @param exclude Names left out of the comparison.
#' @return A list: `imputations` (those that differ from the first) and
#'   `fields` (the names of the fields that differ, in the order of the
#'   first imputation's verdict).
#' @noRd
.imputations_differ <- function(verdicts, fits, exclude = character(0)) {
  whole <- function(k) {
    v <- verdicts[[k]]
    v$stored <- list(slopes = fits[[k]]$layout$identification,
                     shape_regression = fits[[k]]$shape_identification)
    v[setdiff(names(v), exclude)]
  }
  first <- whole(1L)
  fields <- character(0)
  imputations <- integer(0)
  for (k in seq_along(verdicts)[-1L]) {
    other <- whole(k)
    keys <- union(names(first), names(other))
    hit <- keys[!vapply(keys, function(n) {
      identical(first[[n]], other[[n]])
    }, logical(1))]
    if (length(hit)) {
      imputations <- c(imputations, k)
      fields <- union(fields, hit)
    }
  }
  list(imputations = imputations, fields = fields)
}

#' The sentence naming the imputations whose identification differs
#' @noRd
.imputations_differ_text <- function(differ) {
  words <- c(parameters = "the slope verdicts", sources = "the slope sources",
             geometry = "the geometry of the aggregate rows",
             shapes = "the baseline shape groups",
             symmetries = "the mirror images",
             baseline = "the baseline kind",
             shape_regression = "the shape regression verdicts",
             stored = "the verdicts mlumr() acted on")
  fields <- differ$fields %||% character(0)
  named <- ifelse(fields %in% names(words), words[fields],
                  sprintf("`%s`", fields))
  sprintf(paste("The identification of imputation%s %s differs from the",
                "first%s; the first is shown. check_identification() on",
                "`fit$fits[[k]]` shows imputation k."),
          if (length(differ$imputations) > 1L) "s" else "",
          paste(differ$imputations, collapse = ", "),
          if (length(named)) paste(" in", .and_list(unique(named))) else "")
}

#' The report for a fit of the second shape, or a fit to imputed data
#' @noRd
.slope_sources_fit <- function(x, verbose, fixed_args, reference,
                               aux_by = NULL, baseline = NULL) {
  given <- names(fixed_args)[!vapply(fixed_args, is.null, logical(1))]
  if (length(given)) {
    stop(sprintf("%s %s determined by the fitted object and cannot be ",
                 .name_list(given), if (length(given) == 1L) "is" else "are"),
         "overridden.", call. = FALSE)
  }
  fits <- if (inherits(x, "mlumr_mi_fit")) x$fits else list(x)
  first <- fits[[1L]]
  layout <- first$layout
  verdicts <- lapply(fits, function(f) {
    .slope_sources(f$data, f$layout, f$link, aux_by, baseline,
                   .fit_shape_regression(f), .fit_baseline_model(f, aux_by))
  })
  out <- verdicts[[1L]]
  if (length(fits) > 1L) {
    differ <- .imputations_differ(verdicts, fits)
    out$imputations_differing <- differ$imputations
    out$imputations_differ_in <- differ$fields
    if (length(differ$imputations)) {
      warning(.imputations_differ_text(differ), call. = FALSE)
    }
  }
  if (identical(layout$model, "relaxed")) {
    out$reference <- .slope_reference(first$data, reference)
    out$interactions <- .slope_interactions(fits, layout, out$parameters,
                                            out$reference)
  } else if (!is.null(reference)) {
    stop("`reference` names the reference treatment of the interactions of ",
         "a relaxed fit; this fit shares its slopes, so it has none.",
         call. = FALSE)
  }
  if (verbose) .print_slope_sources(out)
  invisible(out)
}

#' The reference treatment of the interactions
#' @noRd
.slope_reference <- function(data, reference) {
  treatments <- data$treatments$treatment
  if (is.null(reference)) return(treatments[[1L]])
  if (!is.character(reference) || length(reference) != 1L ||
        !reference %in% treatments) {
    stop(sprintf("`reference` must be one treatment label: %s.",
                 paste(treatments, collapse = ", ")), call. = FALSE)
  }
  reference
}

#' Which studies inform each slope parameter, and how well
#'
#' @param data An `mlumr_data` object of the second shape.
#' @param layout An `mlumr_layout` of it.
#' @param link The link the fit has or would have.
#' @param aux_by For survival data, the `aux_by` of the fit or of the
#'   planned fit.
#' @param baseline For a survival fit, `.identification_baseline()`.
#' @param shape_regression For a survival fit with a shape regression,
#'   `.fit_shape_regression()`.
#' @param surv For a survival fit, `.fit_baseline_model()`.
#' @return A list: `shape`, `model`, `intercepts`, and the tables
#'   `parameters`, `sources` and `geometry` documented in
#'   [check_identification()]; for survival data also `family`, `aux_by`,
#'   `shapes` (`.survival_shapes()`) and `shape_regression`
#'   (`.survival_shape_regression_identification()`, `NULL` without one).
#' @noRd
.slope_sources <- function(data, layout, link, aux_by = NULL,
                           baseline = NULL, shape_regression = NULL,
                           surv = NULL) {
  design <- .identification_design(data, layout, link)
  params <- .identification_table(data, layout, link, design, aux_by,
                                  baseline, surv)
  sources <- .slope_source_rows(data, layout, design, link)

  informing <- sources[sources$role != "borrows", , drop = FALSE]
  by_par <- split(informing, factor(informing$parameter,
                                    levels = params$parameter))
  # Every basis that applies, in this order.
  bases <- c("patient-level", "aggregate rows", "aggregate row variances",
             "aggregate row distributions", "aggregate follow-up times",
             "aggregate curve shapes", "aggregate category shapes")
  params$basis <- vapply(by_par, function(s) {
    parts <- strsplit(s$role, " and ", fixed = TRUE)
    roles <- unlist(parts)
    # A study's rows inform through their means when its role begins so.
    means <- vapply(parts, function(v) {
      any(v %in% c("within-study", "between-study"))
    }, logical(1))
    agd <- s$type != "ipd"
    have <- c(any(!agd & means), any(agd & means),
              .beyond_mean_roles %in% roles)
    if (any(have)) paste(bases[have], collapse = " and ") else "none"
  }, character(1), USE.NAMES = FALSE)
  params$n_studies <- vapply(by_par, function(s) length(unique(s$study)),
                             integer(1), USE.NAMES = FALSE)
  params$studies <- vapply(by_par, function(s) {
    paste(unique(s$study), collapse = ", ")
  }, character(1), USE.NAMES = FALSE)
  params$between_study_only <- vapply(by_par, function(s) {
    nrow(s) > 0L && all(s$role == "between-study")
  }, logical(1), USE.NAMES = FALSE)
  params$caution <- identical(layout$model, "relaxed") & !params$shared &
    params$basis != "none" &
    (params$n_studies == 1L | startsWith(params$basis, "aggregate"))

  geometry <- .slope_geometry(data, layout, design, params, link)
  params$geometry <- NA_character_
  for (g in seq_len(nrow(geometry))) {
    hit <- params$parameter %in% geometry$parameters[[g]]
    params$geometry[hit] <- geometry$verdict[[g]]
  }
  rownames(params) <- NULL
  out <- list(shape = "network", model = layout$model,
              intercepts = layout$intercepts, parameters = params,
              sources = sources, geometry = geometry,
              deficient_sets = layout$deficient_sets %||%
                .deficient_sets(data, layout, params),
              symmetries = layout$symmetries %||% .mirror_symmetries(
                data, layout, link,
                aux_covariates = shape_regression$covariates
              ),
              allow_unidentified = layout$allow_unidentified %||%
                character(0))
  if (identical(data$family, "ordered")) {
    out$family <- "ordered"
    out$cutpoints <- layout$cutpoints
    out$boundaries <- .ordered_boundary_table(data, layout)
  }
  if (identical(data$family, "survival")) {
    aux_by <- aux_by %||% ".study"
    out$family <- "survival"
    out$aux_by <- aux_by
    out$baseline <- baseline
    out$shapes <- .survival_shapes(data, layout, aux_by, baseline)
    out$shape_regression <- .survival_shape_regression_identification(
      data, layout, shape_regression, aux_by
    )
  }
  out
}

#' The roles of a study's rows beyond their means, by the names of
#' `.agd_rows_beyond_means()`
#' @noRd
.beyond_mean_roles <- c(variances = "row variances",
                        distributions = "row distributions",
                        times = "follow-up times", curves = "curve shapes",
                        shapes = "category shapes")

#' One row per slope parameter and study of the slope groups that use it
#'
#' A study informs a parameter within the study when its rows vary in that
#' covariate around their own mean; between studies when they vary only
#' around the mean of an intercept they share with other studies. Beyond
#' their means (`.agd_rows_beyond_means()`), aggregate rows may inform it
#' through the covariate's spread within a row whose variance is matched
#' (`"row variances"`), through the differing covariate distributions of
#' rows of one intercept (`"row distributions"`), and through binary rows
#' paired with counts at different follow-up times (`"follow-up times"`); a
#' study whose rows enter several of these has them all, joined by " and ",
#' after `"within-study"` or `"between-study"` when its rows' means also
#' inform it. Rows whose means differ differ in distribution too, so
#' `"row distributions"` is not joined to those; the patients of an
#' intercept whose rows' distributions are contrasted enter the contrast.
#' Under the identity link of the normal family the likelihood reads the row
#' means, so none of these applies.
#' A slope aliased at the integration points (`.realized_alias_test()`) is
#' borrowed by every study. Otherwise the study borrows the parameter.
#' @noRd
.slope_source_rows <- function(data, layout, design, link) {
  arms <- data$arms
  map <- layout$slope_map
  n_ipd <- sum(design$is_ipd)
  # Under the identity link of the normal family the likelihood reads the
  # row means, so no row informs a slope beyond its mean.
  identity <- identical(data$family %||% "binomial", "normal") &&
    identical(check_link("normal", link)$link, "identity")
  beyond <- if (identity) {
    function(p) {
      list(variances = integer(0), distributions = integer(0),
           times = integer(0), curves = integer(0), shapes = integer(0))
    }
  } else {
    .agd_rows_beyond_means(data, layout)
  }
  realized <- .realized_alias_test(data, layout, design, link)
  ord <- design$ordered
  if (!is.null(ord)) {
    # Ordered rows: aliased by the test at the points of the units the
    # intercepts and cut points do not absorb, and possibly informed through
    # the shape of the category counts of units that report two or more
    # kept boundaries.
    realized <- ord$aliased
    means_beyond <- beyond
    beyond <- function(p) {
      out <- means_beyond(p)
      out$shapes <- ord$shapes(p)
      out
    }
  }
  ident_label <- function(groups) {
    if (length(groups) == nrow(map) && nrow(map) > 1L) NA_character_
    else rownames(map)[groups[[1L]]]
  }
  rows <- lapply(seq_len(layout$n_slope_par), function(p) {
    groups <- which(apply(map == p, 1L, any))
    j <- which(apply(map == p, 2L, any))
    use <- design$group %in% groups
    codes <- sort(unique(design$arm[use]))
    aliased <- !is.null(realized) && realized(p)
    extra <- beyond(p)
    # Intercepts whose rows' distributions differ from each other or from
    # the intercept's patients: their patients enter the contrast too.
    contrasted <- layout$mu_agd[extra$distributions]
    role <- vapply(codes, function(a) {
      r <- use & design$arm == a
      if (aliased) return("borrows")
      main <- if (any(abs(design$z_arm[r, p]) > design$tol)) {
        "within-study"
      } else if (any(abs(design$z[r, p]) > design$tol)) {
        "between-study"
      }
      if (!is.null(ord)) {
        # Under cut points of a set without patients, the means as the
        # intercepts and free cut points leave them.
        own <- ord$mean_role(p, a)
        if (!identical(own, NA)) main <- own
      }
      k <- which(r & !design$is_ipd) - n_ipd
      hit <- vapply(extra, function(rows) any(k %in% rows), logical(1))
      # Rows whose means differ differ in distribution too, so that adds
      # nothing to a role through the means; variances and follow-up times
      # are sources of their own.
      patients <- any(design$mu[r & design$is_ipd] %in% contrasted)
      hit[["distributions"]] <- is.null(main) &&
        (hit[["distributions"]] || patients)
      roles <- c(main, .beyond_mean_roles[names(extra)][hit])
      if (!length(roles)) return("borrows")
      paste(roles, collapse = " and ")
    }, character(1))
    arm <- arms[match(codes, arms$arm), , drop = FALSE]
    data.frame(
      parameter = rep(p, length(codes)),
      covariate = rep(colnames(map)[which(apply(map == p, 2L, any))],
                      length(codes)),
      label = rep(ident_label(groups), length(codes)),
      study = arm$study, treatment = arm$treatment, type = arm$type,
      rows = vapply(codes, function(a) {
        r <- use & design$arm == a
        sum(r & design$is_ipd) +
          length(unique(design$src_agd[which(r & !design$is_ipd) - n_ipd]))
      }, integer(1)),
      # A joint arm is one row with several margins.
      margins = vapply(codes, function(a) sum(use & design$arm == a),
                       integer(1)),
      role = role, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Geometry of the aggregate rows that alone inform a slope group
#'
#' For each group whose own slope parameters are informed by aggregate rows
#' and no patients, the rows' means are centered within their intercept and
#' divided by the IPD SDs, which with one intercept is the design the
#' two-treatment check measures. Under the normal identity link the means
#' are those of the integration points, which the likelihood reads;
#' otherwise the declared means. Intercepts holding one row are left out:
#' the intercept absorbs that row. The rows count as constraints beyond the
#' intercepts: distinct rows less one per intercept, against the number of
#' parameters, where rows are distinct as the likelihood reads them (their
#' integration means of the group's own covariates under the identity link,
#' their point sets otherwise).
#' @noRd
.slope_geometry <- function(data, layout, design, params, link) {
  empty <- data.frame(group = integer(0), label = character(0),
                      covariates = character(0), n_rows = integer(0),
                      n_margins = integer(0),
                      n_distinct = integer(0), n_intercepts = integer(0),
                      n_needed = integer(0), cond_inv = numeric(0),
                      eff_dim = numeric(0), spread = numeric(0),
                      diagnostic_scope = character(0), flagged = logical(0),
                      verdict = character(0), stringsAsFactors = FALSE)
  empty$parameters <- list()
  own <- params[!params$shared & .has_basis(params$basis, "aggregate rows") &
                  !.has_basis(params$basis, "patient-level"), ,
                drop = FALSE]
  if (!nrow(own)) return(empty)
  covs <- data$covariates
  family <- data$family %||% "binomial"
  scope <- if (family == "normal" && link == "identity") "identity" else
    "descriptive"
  # The rows as the likelihood reads them (see .identification_design()):
  # under the identity link the means of their integration points, rows with
  # equal means of the group's own covariates counting once (a row that
  # differs only in a shared covariate adds nothing to the group's own
  # slopes); otherwise rows on equal point sets count once, unless they are
  # binary rows paired with counts at different follow-up times over which
  # the group's covariates vary (.agd_row_keys()). Without points,
  # every row counts. The count feeds the "WEAK: too few rows" verdict.
  x_int <- data$integration_points
  means <- if (scope == "identity" && !is.null(x_int)) {
    .agd_realized_profiles(data, covs)
  } else {
    .agd_mean_profiles(data)
  }
  by_points <- !is.null(x_int) && scope != "identity"
  ref_sd <- .reference_covariate_sds(data)
  n_ipd <- sum(design$is_ipd)
  rows <- lapply(split(own, own$group), function(block) {
    g <- block$group[[1L]]
    agd <- which(!design$is_ipd & design$group == g)
    mu <- design$mu[agd]
    k <- agd - n_ipd
    kept <- mu %in% mu[duplicated(mu)]
    m <- means[k[kept], block$covariate, drop = FALSE]
    for (a in unique(mu[kept])) {
      in_a <- mu[kept] == a
      m[in_a, ] <- .center_exact(m[in_a, , drop = FALSE])
    }
    geom <- .subgroup_geometry(m, ref_sd[block$covariate])
    key <- if (is.null(x_int)) {
      k
    } else if (by_points) {
      .agd_row_keys(data, x_int, block$covariate)[k]
    } else {
      own_means <- means[k, block$covariate, drop = FALSE] + 0
      exact <- matrix(sprintf("%.17g", own_means), length(k))
      apply(exact, 1L, paste, collapse = "\r")
    }
    n_distinct <- sum(vapply(unique(mu), function(a) {
      length(unique(key[mu == a]))
    }, integer(1)))
    n_free <- n_distinct - length(unique(mu))
    verdict <- if (n_free < nrow(block)) {
      if (family == "survival") "WEAK: too few arms" else "WEAK: too few rows"
    } else if (scope == "descriptive") {
      "DESCRIPTIVE ONLY"
    } else if (geom$cond_inv < 0.2) {
      "WEAK: rows close to a lower-dimensional set"
    } else if (!.at_least(geom$spread, 0.05)) {
      "WEAK: short spread"
    } else {
      "NOT FLAGGED"
    }
    out <- data.frame(
      group = g, label = layout$groups$label[[g]],
      covariates = paste(block$covariate, collapse = ", "),
      n_rows = length(unique(design$src_agd[k])), n_margins = length(agd),
      n_distinct = n_distinct,
      n_intercepts = length(unique(mu)), n_needed = nrow(block),
      cond_inv = geom$cond_inv, eff_dim = geom$eff_dim, spread = geom$spread,
      diagnostic_scope = scope,
      flagged = if (n_free < nrow(block)) TRUE else if (scope == "identity") {
        startsWith(verdict, "WEAK")
      } else {
        NA
      },
      verdict = verdict, stringsAsFactors = FALSE
    )
    out$parameters <- list(block$parameter)
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Prognostic slopes and interactions of a relaxed fit
#'
#' The prognostic slope of a covariate is the reference treatment's slope;
#' the interaction of a slope group is its slope minus the reference slope,
#' per draw. Covariates every group shares, and groups that share the
#' reference's slope, have no interaction.
#' @param fits The fit, or the fits to the imputations, whose draws are mixed.
#' @noRd
.slope_interactions <- function(fits, layout, params, reference) {
  map <- layout$slope_map
  groups <- layout$groups
  ref_g <- layout$slope_of_mu[match(reference, layout$mu$treatment)]
  covs <- colnames(map)
  terms <- list()
  for (j in seq_along(covs)) {
    terms[[length(terms) + 1L]] <- list(g = ref_g, j = j, ref = NA_integer_)
    for (g in seq_len(nrow(map))[-ref_g]) {
      if (map[g, j] != map[ref_g, j]) {
        terms[[length(terms) + 1L]] <- list(g = g, j = j, ref = ref_g)
      }
    }
  }
  column <- function(g, j) sprintf("beta[%d,%d]", g, j)
  draws_of <- function(fit) {
    d <- fit$draws
    vapply(terms, function(t) {
      v <- d[[column(t$g, t$j)]]
      if (is.na(t$ref)) v else v - d[[column(t$ref, t$j)]]
    }, numeric(nrow(d)))
  }
  probs <- c(0.025, 0.975)
  mats <- lapply(fits, function(f) matrix(draws_of(f), ncol = length(terms)))
  summ <- if (length(fits) > 1L) {
    .mi_mix_draws(mats, probs)
  } else {
    .summarize_draw_matrix(mats[[1L]], probs)
  }
  grade <- function(p) params[params$parameter == p, , drop = FALSE]
  worst <- function(v) {
    order <- c("WEAK", "DESCRIPTIVE ONLY", "NOT FLAGGED")
    v <- v[!is.na(v)]
    if (!length(v)) return(NA_character_)
    rank <- vapply(v, function(s) which(startsWith(s, order))[[1L]],
                   integer(1))
    v[[which.min(rank)]]
  }
  rows <- lapply(terms, function(t) {
    own <- grade(map[t$g, t$j])
    sides <- if (is.na(t$ref)) own else rbind(own, grade(map[t$ref, t$j]))
    data.frame(
      covariate = covs[[t$j]],
      term = if (is.na(t$ref)) "prognostic" else "interaction",
      contrast = if (is.na(t$ref)) {
        groups$label[[t$g]]
      } else {
        sprintf("%s minus %s", groups$label[[t$g]], groups$label[[t$ref]])
      },
      treatments = groups$treatments[[t$g]],
      identified = all(sides$identified),
      basis = if (any(sides$basis != "patient-level")) "aggregate rows" else
        "patient-level",
      single_study = any(sides$n_studies == 1L & !sides$shared),
      geometry = worst(sides$geometry),
      studies = paste(sprintf("%s: %s", ifelse(is.na(sides$label), "shared",
                                               sides$label),
                              sides$studies), collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  out <- cbind(do.call(rbind, rows), summ)
  rownames(out) <- NULL
  out <- out[, c("covariate", "term", "contrast", "treatments", names(summ),
                 "identified", "basis", "single_study", "geometry",
                 "studies")]
  attr(out, "reference_group") <- groups$label[[ref_g]]
  attr(out, "reference_shared") <- setdiff(
    unique(layout$mu$treatment[layout$mu$group == ref_g]), reference
  )
  out
}

#' Print the slopes not identified as a set
#' @param sets `.deficient_sets()`, or `NULL`.
#' @param allow The `allow_unidentified` of the fit or planned fit.
#' @noRd
.print_deficient_sets <- function(sets, allow, survival = FALSE) {
  if (is.null(sets) || !nrow(sets) || survival) return(invisible())
  for (i in seq_len(nrow(sets))) {
    tail <- if ("set" %in% allow) {
      paste("mlumr() fits this layout, with a warning, because",
            "allow_unidentified includes \"set\".")
    } else {
      paste("mlumr() refuses this layout unless allow_unidentified includes",
            "\"set\". Share the slopes, relax fewer covariates, or add rows",
            "of other covariate distributions or more reported boundaries.")
    }
    cat(strwrap(sprintf("NOT IDENTIFIED AS A SET: %s. %s",
                        .deficient_set_text(sets[i, ]), tail),
                width = 78, exdent = 4), sep = "\n")
  }
  invisible()
}

#' Print the slopes with an exact mirror image
#' @param symmetries `.mirror_symmetries()`, or `NULL`.
#' @param allow The `allow_unidentified` of the fit or planned fit.
#' @noRd
.print_symmetries <- function(symmetries, allow) {
  for (i in seq_len(NROW(symmetries))) {
    s <- symmetries[i, ]
    tail <- if (s$transport != "can change") {
      "mlumr() fits this layout."
    } else if ("mirror" %in% allow) {
      paste("mlumr() fits this layout, with a warning, because",
            "allow_unidentified includes \"mirror\".")
    } else {
      paste("mlumr() refuses this layout unless allow_unidentified includes",
            "\"mirror\". Share the slopes, add rows of another covariate",
            "mean to an intercept of the group, or add patients.")
    }
    cat(strwrap(sprintf("MIRROR IMAGE: %s. %s", .symmetry_text(s), tail),
                width = 78, exdent = 4), sep = "\n")
  }
  invisible()
}

#' Print the cut points of ordered data and the studies that report them
#' @param b `.ordered_boundary_table()`.
#' @param cutpoints `"shared"` or `"treatment"`.
#' @noRd
.print_ordered_boundaries <- function(b, cutpoints) {
  tab <- b$table
  per_trt <- identical(cutpoints, "treatment")
  cat(if (per_trt) {
    "Cut points: one set per treatment (cutpoints = \"treatment\")\n"
  } else {
    "Cut points: one set for every intercept (cutpoints = \"shared\")\n"
  })
  for (i in seq_len(nrow(tab))) {
    r <- tab[i, ]
    what <- if (r$pinned) {
      "0 by definition"
    } else if (r$identified) {
      "identified"
    } else {
      "NOT IDENTIFIED"
    }
    by <- if (nzchar(r$studies)) {
      sprintf("; reported by %s", r$studies)
    } else {
      "; reported by no study"
    }
    cat(strwrap(sprintf("%s%s: %s%s", if (per_trt) paste0(r$set, ", ") else "",
                        r$between, what, by),
                width = 78, indent = 2, exdent = 4), sep = "\n")
  }
  if (!is.null(b$message)) {
    cat(strwrap(sprintf("NOT IDENTIFIED: %s mlumr() refuses this layout.",
                        b$message), width = 78, indent = 2, exdent = 4),
        sep = "\n")
  }
  cat("\n")
  invisible()
}

#' Does a basis, possibly several joined by " and ", include each of `what`?
#' @noRd
.has_basis <- function(basis, what) {
  if (length(basis) == 1L && length(what) > 1L) {
    return(what %in% strsplit(basis, " and ", fixed = TRUE)[[1L]])
  }
  vapply(strsplit(basis, " and ", fixed = TRUE), function(v) what %in% v,
         logical(1))
}

#' "1 row", "3 rows"
#' @noRd
.count_noun <- function(n, noun) {
  sprintf("%d %s%s", n, noun, ifelse(n == 1L, "", "s"))
}

#' Print the slope sources report
#' @noRd
.print_slope_sources <- function(x) {
  intercept_label <- c(study = "study intercepts",
                       treatment = "treatment intercepts",
                       hierarchical = "hierarchical intercepts")
  cat(sprintf("\nSlope sources (%s model, %s)\n\n",
              if (identical(x$model, "spfa")) "SPFA" else "relaxed",
              intercept_label[[x$intercepts]]))
  params <- x$parameters
  src <- x$sources
  survival <- identical(x$family, "survival")
  if (survival) {
    .print_survival_shapes(x$shapes, x$aux_by, x$baseline)
    .print_shape_regression_identification(x$shape_regression)
  }
  ordered <- identical(x$family, "ordered")
  if (ordered) .print_ordered_boundaries(x$boundaries, x$cutpoints)
  mirrored <- if (!"mirror" %in% x$allow_unidentified) {
    unlist(.refused_symmetries(x$symmetries)$parameters)
  }
  for (i in seq_len(nrow(params))) {
    p <- params[i, ]
    s <- src[src$parameter == p$parameter, , drop = FALSE]
    where <- if (is.na(p$label)) "shared by every group" else
      sprintf("group %s", p$label)
    roles <- c("within-study" = "informed within study by",
               "between-study" = "informed between studies by",
               "row variances" = "possibly informed by the row variances of",
               "row distributions" = paste("possibly informed by the differing",
                                           "covariate distributions of"),
               "follow-up times" = "possibly informed by the follow-up times of",
               "curve shapes" = paste("possibly informed by the curve shapes",
                                      "of"),
               "category shapes" = paste("possibly informed by the category",
                                         "shapes of"),
               borrows = "borrowed by")
    has_role <- strsplit(s$role, " and ", fixed = TRUE)
    lines <- vapply(names(roles), function(r) {
      hit <- vapply(has_role, function(v) r %in% v, logical(1))
      if (!any(hit)) return(NA_character_)
      # The arms of one study are counted together.
      key <- paste(s$study[hit], s$type[hit], sep = "\r")
      per_study <- function(v) {
        as.vector(tapply(v, factor(key, unique(key)), sum))
      }
      one <- s[hit, , drop = FALSE][!duplicated(key), , drop = FALSE]
      rows <- per_study(s$rows[hit])
      margins <- per_study(s$margins[hit] %||% s$rows[hit])
      noun <- ifelse(one$type == "ipd", "patient",
                     if (survival) "arm" else "row")
      count <- .count_noun(rows, noun)
      count <- ifelse(margins > rows,
                      paste0(count, ", ", margins, " margins"), count)
      sprintf("%s %s", roles[[r]],
              paste(sprintf("%s (%s, %s)", one$study, one$type, count),
                    collapse = ", "))
    }, character(1))
    head <- sprintf("%s, %s: %s", p$covariate, where, p$basis)
    said <- paste(lines[!is.na(lines)], collapse = "; ")
    cat(strwrap(paste0(head, "; ", said, "."), width = 78, exdent = 4),
        sep = "\n")
    if (isFALSE(p$identified)) {
      # A survival reason is sentences, another family's a clause.
      cat(strwrap(if (survival) {
        sprintf("NOT IDENTIFIED: %s mlumr() refuses this layout.", p$reason)
      } else if (ordered) {
        sprintf(paste(
          "NOT IDENTIFIED: %s; mlumr() refuses this layout. Share the slope",
          "(model = \"spfa\", or a `slope_class`), relax fewer covariates",
          "(`relax`), pool the intercepts of a treatment (intercepts =",
          "\"treatment\"), or add rows of other covariate means or more",
          "reported boundaries."
        ), p$reason)
      } else {
        sprintf("NOT IDENTIFIED: %s; mlumr() refuses this layout.", p$reason)
      }, width = 78, indent = 2, exdent = 4), sep = "\n")
    } else if (is.na(p$identified)) {
      in_set <- p$parameter %in% unlist(x$deficient_sets$parameters)
      cat(strwrap(if (in_set && !"set" %in% x$allow_unidentified) {
        sprintf(paste("NOT ESTABLISHED: %s It belongs to a set of slopes not",
                      "identified together (below), which mlumr() refuses."),
                p$reason)
      } else if (p$parameter %in% mirrored) {
        sprintf(paste("NOT ESTABLISHED: %s It has an exact mirror image",
                      "(below), which mlumr() refuses."), p$reason)
      } else {
        sprintf("NOT ESTABLISHED: %s mlumr() fits this layout with a warning.",
                p$reason)
      }, width = 78, indent = 2, exdent = 4), sep = "\n")
    } else if (isTRUE(p$caution)) {
      alone <- c("aggregate rows" = "the means of aggregate rows",
                 "aggregate row variances" = "the variances of aggregate rows",
                 "aggregate row distributions" = paste(
                   "the differing covariate distributions of aggregate rows"
                 ),
                 "aggregate follow-up times" = "the follow-up times of aggregate rows",
                 "aggregate curve shapes" = paste(
                   "the curve shapes of reconstructed arms"
                 ),
                 "aggregate category shapes" = paste(
                   "the category shapes of aggregate rows"
                 ))
      on <- names(alone)[.has_basis(p$basis, names(alone))]
      why <- c(if (p$n_studies == 1L) "a single study",
               if (!.has_basis(p$basis, "patient-level") && length(on)) {
                 paste(.and_list(alone[on]), "alone")
               })
      cat(strwrap(sprintf("CAUTION: this slope rests on %s.",
                          paste(why, collapse = " and on ")),
                  width = 78, indent = 2, exdent = 4), sep = "\n")
    }
    if (isTRUE(p$between_study_only)) {
      cat(strwrap(paste("Informed only by differences between studies that",
                        "share an intercept, which assumes those studies",
                        "differ in nothing else."),
                  width = 78, indent = 2, exdent = 4), sep = "\n")
    }
  }
  .print_deficient_sets(x$deficient_sets, x$allow_unidentified, survival)
  .print_symmetries(x$symmetries, x$allow_unidentified)
  geo <- x$geometry
  for (i in seq_len(nrow(geo))) {
    g <- geo[i, ]
    cat(sprintf("\nAggregate %s of group %s (%s):\n",
                if (survival) "arms" else "rows", g$label, g$covariates))
    margins <- g$n_margins %||% g$n_rows
    cat(sprintf(paste0("  ", if (survival) "Arms" else "Rows",
                       ": %d%s (%d distinct) in %d intercept(s); %d ",
                       "needed beyond the intercepts\n"),
                g$n_rows, if (margins > g$n_rows) {
                  sprintf(", %d margins", margins)
                } else {
                  ""
                }, g$n_distinct, g$n_intercepts, g$n_needed))
    cat(sprintf("  eff_dim %.2f, cond_inv %.4f, spread %.4g IPD SDs: %s\n",
                g$eff_dim, g$cond_inv, g$spread, g$verdict))
  }
  if (length(x$imputations_differing)) {
    cat("\n")
    cat(strwrap(.imputations_differ_text(list(
      imputations = x$imputations_differing,
      fields = x$imputations_differ_in
    )), width = 78), sep = "\n")
  }
  if (!is.null(x$interactions)) {
    tab <- x$interactions
    ref_group <- attr(tab, "reference_group")
    shared <- attr(tab, "reference_shared")
    cat(sprintf("\nPrognostic slopes and interactions (reference treatment %s%s);\n",
                x$reference, if (identical(ref_group, x$reference)) "" else
                  sprintf(", slope group %s", ref_group)))
    cat("an interaction is a group's slope minus the reference slope.\n")
    if (length(shared)) {
      cat(strwrap(sprintf(paste("%s %s the slopes of %s (slope group %s), so",
                                "%s no interaction rows."),
                          .and_list(shared),
                          if (length(shared) == 1L) "shares" else "share",
                          x$reference, ref_group,
                          if (length(shared) == 1L) "it has" else "they have"),
                  width = 78), sep = "\n")
    }
    show <- tab[, c("covariate", "contrast", "treatments", "mean", "sd",
                    "q2.5", "q97.5", "basis", "geometry")]
    show$geometry[is.na(show$geometry)] <- ""
    print(show, row.names = FALSE, digits = 3)
  }
  cat("\n")
  invisible(x)
}

#' Slope parameters a fit learns between studies only
#'
#' A parameter is informed between studies only when no row that uses it,
#' patient or aggregate, varies in its covariate around the row's own arm,
#' and some row varies around the mean of an intercept several studies
#' share: the design of `.identification_design()` centered within each arm
#' (`z_arm`) is zero for the parameter and centered within each intercept
#' (`z`) is not. Parameters the table refuses are left out.
#' @param data,layout The data and the layout of a fit of the second shape,
#'   with its identification table.
#' @param link The fit's link.
#' @return The rows of `layout$identification` for those parameters.
#' @noRd
.between_study_slopes <- function(data, layout, link) {
  tab <- layout$identification
  if (is.null(tab) || !nrow(tab)) return(tab)
  design <- .identification_design(data, layout, link)
  map <- layout$slope_map
  keep <- vapply(seq_len(nrow(tab)), function(p) {
    if (isFALSE(tab$identified[[p]])) return(FALSE)
    use <- design$group %in% which(apply(map == p, 1L, any))
    within <- any(abs(design$z_arm[use, p]) > design$tol)
    between <- any(abs(design$z[use, p]) > design$tol)
    between && !within
  }, logical(1))
  tab[keep, , drop = FALSE]
}

#' Say once that some slopes are associations between studies
#'
#' @inheritParams .between_study_slopes
#' @param verbose The fit's `verbose`; nothing is computed without it.
#' @return `invisible(TRUE)` when it gave the message.
#' @noRd
.message_between_study_slopes <- function(data, layout, link, verbose) {
  if (!isTRUE(verbose)) return(invisible(FALSE))
  rows <- .between_study_slopes(data, layout, link)
  if (is.null(rows) || !nrow(rows)) return(invisible(FALSE))
  one_group <- nrow(layout$slope_map) == 1L
  what <- ifelse(is.na(rows$label) | one_group,
                 paste0("`", rows$covariate, "`"),
                 sprintf("`%s` (group '%s')", rows$covariate, rows$label))
  mlumr_message(sprintf(paste0(
    "The %s of %s %s informed between studies only: no patient-level data ",
    "and no rows within one study (strata or subgroup rows) vary in %s. ",
    "Such a slope is the association between the studies' outcomes and ",
    "their covariate distributions. It is the patient-level effect of the ",
    "covariate only under the model's assumption that its patient-level ",
    "model holds in every study, and differences between the studies that ",
    "the covariates do not capture enter it. check_identification(fit) ",
    "lists the studies behind each slope."
  ), if (nrow(rows) == 1L) "slope" else "slopes", .and_list(what),
  if (nrow(rows) == 1L) "is" else "are",
  if (nrow(rows) == 1L) "that covariate" else "those covariates"),
  verbose = verbose)
  invisible(TRUE)
}
