# check_identification() for survival data and fits: the shape groups, what
# a reconstructed arm tells about the slopes of its group, and the hook for
# the shape regression check.

#' The `aux_by` a survival check reads
#'
#' Data take the planned `aux_by` (default `".study"`, as in [mlumr()]); a fit
#' uses its own and refuses one given. Other families refuse it.
#' @param x The data or fit given to [check_identification()].
#' @param aux_by The argument as given.
#' @return The `aux_by` to use, or `NULL` for families other than survival.
#' @noRd
.identification_aux_by <- function(x, aux_by) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  is_fit <- inherits(inner, "mlumr_fit")
  data <- if (is_fit) inner$data else inner
  if (!identical(data$family, "survival")) {
    if (!is.null(aux_by)) {
      stop("`aux_by` applies to survival data, whose baseline shapes it ",
           "groups.", call. = FALSE)
    }
    return(NULL)
  }
  if (is_fit) {
    if (!is.null(aux_by)) {
      stop("`aux_by` is determined by the fitted object and cannot be ",
           "overridden.", call. = FALSE)
    }
    return(inner$surv_controls$aux_by %||% inner$aux_by %||% ".study")
  }
  invisible(.resolve_aux_strata(aux_by))
  aux_by %||% ".study"
}

#' The baseline a survival check reads
#'
#' A fit knows its distribution: `"none"` when it has no shape parameter
#' (the exponential distributions), `"flexible"` for the M-spline and
#' piecewise exponential baselines, else `"parametric"`. Data have no
#' distribution yet, so `NULL`, read as a parametric shape.
#' @param x The data or fit given to [check_identification()].
#' @noRd
.identification_baseline <- function(x) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  if (!inherits(inner, "mlumr_fit") ||
        !identical(inner$data$family, "survival")) {
    return(NULL)
  }
  .survival_baseline_kind(.survival_distribution_info(inner$distribution))
}

#' The baseline kind of a survival distribution
#' @param surv_info `.survival_distribution_info()`.
#' @return `"none"`, `"parametric"` or `"flexible"`.
#' @noRd
.survival_baseline_kind <- function(surv_info) {
  if (identical(surv_info$kind, "flexible")) return("flexible")
  if ((surv_info$n_aux %||% 0L) == 0L) "none" else "parametric"
}

#' What a group's shape, estimated from reconstructed arms alone, takes from
#' the spread their curves carry
#' @param baseline From `.identification_baseline()`.
#' @param whose The noun phrase of the arms, as "these arms".
#' @return A sentence followed by a space, or `""` without a shape.
#' @noRd
.survival_shape_sentence <- function(baseline, aux_by, whose) {
  if (identical(baseline, "none")) return("")
  if (identical(baseline, "flexible")) {
    return(sprintf(paste0("The flexible baseline of %s (aux_by = \"%s\") is ",
                          "estimated from reconstructed arms alone, so it can ",
                          "absorb most or all of that spread. "), whose,
                   aux_by))
  }
  sprintf(paste0("The baseline shape of %s (aux_by = \"%s\") is estimated ",
                 "from reconstructed arms alone, so it absorbs part of that ",
                 "spread. "), whose, aux_by)
}

#' Refuse the arguments of the other families for survival data
#'
#' A survival fit has a distribution, not a link, and its aggregate arms are
#' reconstructed curves, not rows with an `agd_likelihood`.
#' @noRd
.refuse_survival_link_args <- function(link, agd_likelihood) {
  given <- c("link", "agd_likelihood")[!c(is.null(link),
                                          is.null(agd_likelihood))]
  if (!length(given)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s %s not apply to survival data: its aggregate arms are reconstructed ",
    "curves, read through the `distribution` of mlumr(), and the check ",
    "does not depend on it."
  ), .name_list(given), if (length(given) == 1L) "does" else "do"),
  call. = FALSE)
}

#' The baseline shape groups of survival data or a fit
#'
#' One row per shape group of `.survival_shape_groups()`: its arms, how many
#' hold patients and how many are reconstructed curves, and whether the
#' shape rests on one arm (`one_arm`) or on aggregate arms alone
#' (`aggregate_only`). A shape that rests on aggregate arms alone is
#' estimated from their curves, and absorbs part of what the spread of the
#' linear predictor over each arm says about the slopes (see
#' [check_identification()]).
#' @param data An `mlumr_data` object of survival data.
#' @param layout Its `mlumr_layout`.
#' @param aux_by The `aux_by` of the fit or of the planned fit.
#' @param baseline From `.identification_baseline()`; under `"none"` the
#'   table has no rows.
#' @return A data frame: `group`, `label`, `kind`, `arms` (study and
#'   treatment of each, joined by ", "), `n_arms`, `n_ipd_arms`,
#'   `n_agd_arms`, `one_arm`, `aggregate_only`.
#' @noRd
.survival_shapes <- function(data, layout, aux_by, baseline = NULL) {
  groups <- .survival_shape_groups(data, layout, aux_by)
  arms <- .layout_rows(data)$arms
  of_arm <- if (identical(groups$kind, "classic")) {
    # The index source's arms take group 1, the comparator's the last.
    ifelse(arms$type == "ipd", 1L, groups$n)
  } else {
    groups$of_arm
  }
  # One shape for both arms of two-treatment data is shared.
  label <- if (groups$n == 1L) "shared" else groups$label
  rows <- lapply(seq_len(groups$n), function(g) {
    a <- arms[of_arm == g, , drop = FALSE]
    data.frame(
      group = g, label = label[[g]], kind = groups$kind,
      arms = paste(sprintf("%s (%s)", a$study, a$treatment), collapse = ", "),
      n_arms = nrow(a), n_ipd_arms = sum(a$type == "ipd"),
      n_agd_arms = sum(a$type != "ipd"), one_arm = nrow(a) == 1L,
      aggregate_only = nrow(a) > 0L && all(a$type != "ipd"),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  # A distribution without a shape parameter has no shape groups.
  if (identical(baseline, "none")) out <- out[0L, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Why the arms of a survival slope group do not identify a slope
#'
#' Names the group, its aggregate arms, the count of location profiles
#' they give beyond their intercepts against the group's own slopes, what a
#' curve carries beyond its location, the shapes estimated from those arms
#' alone, and the ways out.
#' @param design The design of `.identification_design()`.
#' @param p The slope parameter.
#' @param groups Its slope groups.
#' @param base The reason the shared table gives.
#' @param aux_by The `aux_by` of the fit or of the planned fit.
#' @param established `TRUE` for a demonstrated alias (`identified` is
#'   `FALSE`), whose reason is a clause; `FALSE` when not established.
#' @param baseline From `.identification_baseline()`.
#' @return Sentences.
#' @noRd
.survival_slope_reason <- function(data, layout, design, p, groups, base,
                                   aux_by, established = FALSE,
                                   baseline = NULL) {
  map <- layout$slope_map
  agd <- which(!design$is_ipd & design$group %in% groups)
  block <- sort(unique(as.vector(map[groups, , drop = FALSE])))
  if (length(groups) < nrow(map)) {
    shared <- which(apply(map, 2L, function(col) length(unique(col)) == 1L))
    block <- setdiff(block, map[1L, shared])
  }
  # The directions the arms' locations span beyond their intercepts.
  n_free <- .design_rank(design$z[agd, block, drop = FALSE], design$tol)
  arm_rows <- data$arms[match(unique(design$arm[agd]), data$arms$arm), ,
                        drop = FALSE]
  where <- if (length(groups) == 1L) {
    sprintf("group %s", rownames(map)[groups])
  } else {
    sprintf("groups %s", .and_list(rownames(map)[groups]))
  }
  arms <- if (nrow(arm_rows)) {
    sprintf("The aggregate arms of %s (%s) give %d location %s beyond their ",
            where, paste(sprintf("%s, %s", arm_rows$study,
                                 arm_rows$treatment), collapse = "; "),
            max(n_free, 0L), if (n_free == 1L) "profile" else "profiles")
  } else {
    sprintf("%s has no aggregate arms and gives 0 location profiles beyond ",
            .upper_first(where))
  }
  count <- sprintf("%sintercepts for its %d own %s. ", arms, length(block),
                   if (length(block) == 1L) "slope" else "slopes")
  shapes <- .survival_shapes(data, layout, aux_by)
  arm_group <- .survival_arm_shape_group(data, layout, aux_by)
  alone <- shapes$aggregate_only[unique(arm_group[unique(design$arm[agd])])]
  if (established) {
    # A demonstrated alias: the shape does not enter.
    alone <- logical(0)
    base <- paste0(.upper_first(base), ".")
  }
  shape <- if (length(alone) && all(alone)) {
    .survival_shape_sentence(baseline, aux_by, "these arms")
  } else {
    ""
  }
  # Under arm intercepts an added arm brings its own intercept; arms add
  # profiles once a treatment's arms share one.
  pool <- if (layout$intercepts != "treatment") {
    " under treatment intercepts (intercepts = \"treatment\")"
  } else {
    ""
  }
  ways <- paste0(
    "Share the slopes (`slope_class`, `relax` or model = \"spfa\"), add ",
    "aggregate arms of the group whose covariate distributions differ ",
    "(curves of subgroups or of other studies)", pool, ", or drop the ",
    "covariate."
  )
  paste0(count, base, " ", shape, ways)
}

#' The shape group of each arm of the layout's arms table
#' @noRd
.survival_arm_shape_group <- function(data, layout, aux_by) {
  groups <- .survival_shape_groups(data, layout, aux_by)
  if (!identical(groups$kind, "classic")) return(groups$of_arm)
  arms <- .layout_rows(data)$arms
  ifelse(arms$type == "ipd", 1L, groups$n)
}

#' Upper-case the first letter
#' @noRd
.upper_first <- function(x) {
  paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
}

#' What a reconstructed curve tells about a slope beyond its arm's location
#'
#' The reason a survival slope is not established, for
#' `.not_established_reason()`.
#' @param slope The slope, as a phrase.
#' @param from What the arms' locations cannot separate it from.
#' @noRd
.survival_beyond_location <- function(slope, from) {
  sprintf(paste(
    "Their locations cannot separate %s from %s. Beyond its location a",
    "curve informs the slopes only through the spread of the linear",
    "predictor over its arm's covariate distribution, which is nothing at",
    "zero slopes, misses the sign of a slope on a symmetric covariate, and",
    "holds only as far as the parametric baseline does (a free shape or a",
    "flexible baseline can absorb it); check how the slope and the",
    "transported treatment effect change under other priors."
  ), slope, from)
}

#' The shape regression a survival check reads
#'
#' From [mlumr()] (the resolved covariates, `surv_info`, `knots` and
#' `n_knots` as given) or from a fit (`.fit_shape_regression()`): the
#' covariates, whether the generalized gamma's second shape is regressed
#' too, and for a flexible baseline the support of the basis function of
#' each spline coefficient on the one set of knots every arm shares.
#' @return A list with `covariates`, `kind`, `second` and, for a flexible
#'   baseline, `starts` and `ends` (the support of each coefficient's basis
#'   function, the reference function excluded); `NULL` without
#'   covariates.
#' @noRd
.shape_regression_spec <- function(data, covariates, surv_info, knots = NULL,
                                   n_knots = 7L) {
  if (!length(covariates)) return(NULL)
  out <- list(covariates = covariates, kind = surv_info$kind,
              second = identical(surv_info$dist_code, 9L),
              dist = surv_info$dist_code)
  if (identical(surv_info$kind, "flexible")) {
    k <- .shared_knot_set(data$ipd$data, data$agd$pseudo_ipd, knots, n_knots)
    degree <- surv_info$mspline_degree
    aug <- c(rep(k$boundary[[1L]], degree + 1L), k$internal,
             rep(k$boundary[[2L]], degree + 1L))
    n_scoef <- length(k$internal) + degree + 1L
    out$starts <- aug[seq_len(n_scoef)][-1L]
    out$ends <- aug[seq_len(n_scoef) + degree + 1L][-1L]
    # The reference basis function, whose coefficient the softmax fixes.
    out$reference <- c(aug[[1L]], aug[[degree + 2L]])
  }
  out
}

#' The shape regression of a fit, for its check
#' @noRd
.fit_shape_regression <- function(x) {
  inner <- if (inherits(x, "mlumr_mi_fit")) x$fits[[1L]] else x
  if (!inherits(inner, "mlumr_fit") || !.has_aux_regression(inner)) {
    return(NULL)
  }
  sc <- inner$surv_controls
  .shape_regression_spec(inner$data,
                         inner$data$covariates[inner$stan_data$aux_cov],
                         inner$surv_info, sc$knots, sc$n_knots %||% 7L)
}

#' Identification of the shape regression coefficients
#'
#' With `aux_regression` a group's shape is its own times
#' `exp(z' beta_aux)`, one coefficient vector for every group. At zero
#' coefficients the score of a coefficient is the covariate times the
#' score of the shape: for a patient, the patient's value; for a
#' reconstructed arm, whose points share the linear predictor there, the
#' mean of its points. The group's shape absorbs a constant, so a
#' coefficient is identified only when the design of the patients and of the
#' arms' means, centered within the shape groups, separates its covariate
#' (the slope rule with shape groups in place of intercepts): within an
#' arm of patients, between the arms of a group, or between the means of
#' reconstructed arms of a group. For a parametric shape the reports must
#' also settle it (`.survival_reports_settle()`): rows censored at one time
#' tell one number, their location, so the coefficient is then not
#' established. When only the points of reconstructed
#' arms vary within a group, the coefficient has no information at zero
#' coefficients and some at others, so it is not established (`NA`); when
#' nothing varies, or the covariates are collinear within the groups, it
#' is not identified (`FALSE`). On a flexible baseline a coefficient of a
#' basis function is identified at first order only by rows at risk over
#' its support (their interval from entry to exit meets it, so that the
#' integrated basis differs between entry and exit) and over the reference
#' function's, or by the slope those rows fix: each (row, basis function)
#' pair is a row of a design whose columns are the intercepts, the shape
#' groups' spline coefficients, the slopes and the shape coefficients, since
#' a shift common to the functions a row reaches is absorbed by the
#' intercept and the slope. Rows that reach the function alone, or not at
#' all, still inform it
#' through the normalization of the spline coefficients (a softmax), whose
#' dependence on the covariate is, at zero coefficients, the covariate times
#' a constant that the slope absorbs, so variation among those rows alone
#' leaves it not established. A refusal is decided over every row, as the
#' softmax couples every coefficient to every row, and only on an alias the
#' stored values confirm exactly (`.exact_design_alias()`). The design is
#' scaled by the covariates' SDs, so the verdict does not depend on their
#' units, the order of the rows or the reference treatment.
#' @param data An `mlumr_data` object of survival data with integration
#'   points.
#' @param layout Its `mlumr_layout`.
#' @param spec `.shape_regression_spec()`, or `NULL`.
#' @param aux_by The `aux_by` of the fit.
#' @return `NULL` without a shape regression; else one row per covariate:
#'   `covariate`, `parameters` (the Stan names), `n_coef`, `n_identified`,
#'   `identified` (`TRUE`, `FALSE` or `NA`), `basis` (`"patient-level"`,
#'   `"aggregate arm means"` or `"none"`) and `reason`.
#' @noRd
.survival_shape_regression_identification <- function(data, layout,
                                                      spec = NULL,
                                                      aux_by = ".study") {
  if (is.null(spec)) return(NULL)
  covs <- spec$covariates
  j <- match(covs, data$covariates)
  rows <- .layout_rows(data)
  arm_group <- .survival_arm_shape_group(data, layout, aux_by)
  ipd <- .patient_rows(data)
  x_ipd <- matrix(as.numeric(as.matrix(ipd[, covs, drop = FALSE])),
                  ncol = length(covs))
  g_ipd <- arm_group[rows$arm_ipd]
  # The risk interval (entry, exit] of each patient: the program subtracts
  # the integrated basis at entry from that at exit.
  t_ipd <- as.numeric(ipd[[".time"]])
  e_ipd <- as.numeric(ipd[[".delay_time"]] %||% rep(0, nrow(ipd)))
  e_ipd[is.na(e_ipd)] <- 0
  x_int <- data$integration_points
  n_agd <- dim(x_int)[[1L]]
  n_int <- dim(x_int)[[2L]]
  pw <- .point_weights(data$integration_counts) %||%
    matrix(1 / n_int, n_agd, n_int)
  pts <- lapply(seq_len(n_agd), function(a) {
    m <- matrix(x_int[a, , j], n_int, length(j))
    m[pw[a, ] > 0, , drop = FALSE]
  })
  # An arm's mean, exactly its points' value when they all share one.
  means <- matrix(vapply(seq_len(n_agd), function(a) {
    m <- matrix(x_int[a, , j], n_int, length(j))
    vapply(seq_along(j), function(c) {
      v <- m[pw[a, ] > 0, c]
      if (all(v == v[[1L]])) v[[1L]] else sum(m[, c] * pw[a, ])
    }, numeric(1))
  }, numeric(length(j))), ncol = length(j), byrow = TRUE)
  g_agd <- arm_group[rows$arm_agd]
  pseudo <- data$agd$pseudo_ipd
  e_pseudo <- as.numeric(pseudo[[".delay_time"]] %||% rep(0, nrow(pseudo)))
  e_pseudo[is.na(e_pseudo)] <- 0
  arm_of_pseudo <- split(seq_len(nrow(pseudo)), pseudo[[".arm"]])
  starts <- spec$starts %||% 0
  ends <- spec$ends %||% Inf
  # Does a risk interval (entry, exit] meet the support of basis k, where
  # the integrated basis differs between entry and exit? Coefficient 0
  # stands for every row.
  at_risk <- function(entry, exit, k) {
    if (k == 0L) return(rep(TRUE, length(exit)))
    entry < ends[[k]] & exit > starts[[k]]
  }
  # A reconstructed arm reaches basis k when one of its patients does.
  agd_at_risk <- function(k) {
    vapply(data$agd$data[[".arm"]], function(a) {
      i <- arm_of_pseudo[[as.character(a)]]
      any(at_risk(e_pseudo[i], pseudo[[".time"]][i], k))
    }, logical(1))
  }

  # The rows at risk over basis k (every row for k = 0): patients and arm
  # means (`first`), the patients alone (`ipd`), or patients and the points
  # of the arms (`points`), as stored and as `.within_group_design()`
  # centers and scales them within the shape groups.
  design <- function(k, use = c("first", "points", "ipd")) {
    use <- match.arg(use)
    ki <- at_risk(e_ipd, t_ipd, k)
    ka <- if (use == "ipd") rep(FALSE, n_agd) else agd_at_risk(k)
    x <- rbind(x_ipd[ki, , drop = FALSE],
               if (use == "first") means[ka, , drop = FALSE] else
                 do.call(rbind, c(list(matrix(0, 0L, length(j))), pts[ka])))
    g_rows <- if (use == "first") {
      g_agd[ka]
    } else {
      rep(g_agd[ka], vapply(pts[ka], nrow, integer(1)))
    }
    c(list(raw = x, g = c(g_ipd[ki], g_rows)),
      .within_group_design(x, c(g_ipd[ki], g_rows)))
  }
  separates <- function(d, p) {
    if (!nrow(d$x)) return(FALSE)
    .design_rank(d$x, d$tol) -
      .design_rank(d$x[, -p, drop = FALSE], d$tol) == 1L
  }
  coefs <- if (is.null(spec$starts)) 0L else seq_along(starts)
  # A flexible baseline at zero coefficients: a row at risk over the basis
  # functions S (the reference one included when reached) sees the log
  # hazard of each moved by its covariate times that function's
  # coefficient (0 for the reference), up to a shift common to S that the
  # intercept and the slope of the covariate absorb, the denominator of
  # the softmax included. So each (row, basis function) pair is one row of
  # a design with the intercepts, each shape group's spline coefficients,
  # each slope group's slope and the shape coefficients as columns, and a
  # coefficient is identified at first order when its column is estimable.
  pair_known <- NULL
  if (identical(spec$kind, "flexible")) {
    ref <- spec$reference
    reach_of <- function(entry, exit) {
      matrix(c(entry < ref[[2L]] & exit > ref[[1L]],
               unlist(lapply(coefs, function(k) at_risk(entry, exit, k)))),
             nrow = length(exit), ncol = length(coefs) + 1L)
    }
    reach_ipd <- reach_of(e_ipd, t_ipd)
    reach_agd <- t(vapply(data$agd$data[[".arm"]], function(a) {
      i <- arm_of_pseudo[[as.character(a)]]
      colSums(reach_of(e_pseudo[i], pseudo[[".time"]][i])) > 0
    }, logical(length(coefs) + 1L)))
    reach_agd <- matrix(reach_agd, nrow = n_agd)
    mu_ipd <- layout$mu_ipd
    mu_agd <- layout$mu_agd
    n_mu <- max(c(mu_ipd, mu_agd))
    # Every fitted slope is a nuisance column, not only those of the
    # covariates of `aux_regression`: another covariate's slope can absorb
    # the shift a coefficient would make. The slope parameter of each
    # covariate in each row's slope group comes from the slope map.
    all_covs <- data$covariates
    slope_group <- layout$slope_of_mu %||% rep(1L, n_mu)
    slope_par <- layout$slope_map %||%
      matrix(seq_along(all_covs), 1L, length(all_covs))
    x_ipd_all <- matrix(as.numeric(as.matrix(ipd[, all_covs, drop = FALSE])),
                        ncol = length(all_covs))
    pts_all <- lapply(seq_len(n_agd), function(a) {
      m <- matrix(x_int[a, , ], n_int, length(all_covs))
      m[pw[a, ] > 0, , drop = FALSE]
    })
    means_all <- matrix(vapply(seq_len(n_agd), function(a) {
      m <- pts_all[[a]]
      w <- pw[a, pw[a, ] > 0]
      vapply(seq_along(all_covs), function(c) {
        v <- m[, c]
        if (all(v == v[[1L]])) v[[1L]] else sum(v * w) / sum(w)
      }, numeric(1))
    }, numeric(length(all_covs))), ncol = length(all_covs), byrow = TRUE)
    pair_known <- function(use) {
      n_pts <- vapply(pts_all, nrow, integer(1))
      take <- switch(use, ipd = integer(0), first = seq_len(n_agd),
                     points = rep(seq_len(n_agd), n_pts))
      x <- rbind(x_ipd_all, switch(use, ipd = NULL, first = means_all,
                                   points = do.call(rbind, pts_all)))
      g <- c(g_ipd, g_agd[take])
      mu <- c(mu_ipd, mu_agd[take])
      reach <- rbind(reach_ipd, reach_agd[take, , drop = FALSE])
      xs <- .within_group_design(x, g)$x
      n_k <- length(coefs)
      n_g <- max(arm_group)
      n_b <- max(slope_par)
      n_c <- length(j)
      cols <- c(n_mu, n_g * n_k, n_b, n_c * n_k)
      off <- cumsum(c(0L, cols))
      blocks <- lapply(0:n_k, function(b) {
        r <- which(reach[, b + 1L])
        m <- matrix(0, length(r), sum(cols))
        if (!length(r)) return(m)
        i <- seq_along(r)
        m[cbind(i, mu[r])] <- 1
        if (b > 0L) m[cbind(i, off[[2L]] + (g[r] - 1L) * n_k + b)] <- 1
        for (q in seq_along(all_covs)) {
          beta_col <- off[[3L]] + slope_par[cbind(slope_group[mu[r]], q)]
          m[cbind(i, beta_col)] <- xs[r, q]
        }
        if (b > 0L) {
          for (c in seq_len(n_c)) {
            m[i, off[[4L]] + (c - 1L) * n_k + b] <- xs[r, j[[c]]]
          }
        }
        m
      })
      a <- do.call(rbind, blocks)
      gamma <- off[[4L]] + seq_len(n_c * n_k)
      if (!nrow(a)) return(matrix(FALSE, n_c, n_k))
      pad <- max(0L, ncol(a) - nrow(a))
      s <- svd(rbind(a, matrix(0, pad, ncol(a))), nu = 0L, nv = ncol(a))
      tol <- max(dim(a)) * .Machine$double.eps * max(c(s$d, 0))
      null <- s$v[, c(s$d, rep(0, ncol(a) - length(s$d)))[seq_len(ncol(a))] <=
                    tol, drop = FALSE]
      known <- if (ncol(null)) {
        apply(abs(null[gamma, , drop = FALSE]), 1L, max) < 1e-6
      } else {
        rep(TRUE, length(gamma))
      }
      matrix(known, n_c, n_k, byrow = TRUE)
    }
    known_first <- pair_known("first")
    known_points <- pair_known("points")
    known_ipd <- pair_known("ipd")
  }
  # A parametric shape must also be told by the reports of the rows that
  # hold the covariate, beside their linear predictors.
  settles <- if (is.null(pair_known)) {
    .survival_reports_settle(data, layout, aux_by, spec)$shape
  }
  prior <- if (identical(spec$kind, "flexible")) "prior_aux_reg_smooth" else
    "prior_aux_reg"
  arm_names <- sprintf("%s, %s", rows$arms$study, rows$arms$treatment)
  out <- lapply(seq_along(covs), function(p) {
    # Per coefficient: identified at first order by the rows that reach it;
    # beyond first order by the points of reconstructed arms that reach it
    # (`second`), or, for a spline coefficient, through the normalization
    # of the spline coefficients by rows that do not reach it
    # (`normalization`); otherwise not identified, but only when the stored
    # values confirm the alias exactly over every row (the softmax couples
    # each spline coefficient to every row), else close to an alias. A
    # parametric coefficient the rows separate can still be one their
    # reports do not settle (`reports`).
    kind <- vapply(coefs, function(k) {
      if (k > 0L) {
        if (known_first[p, k]) return("first")
        if (known_points[p, k]) return("second")
      } else {
        if (separates(design(k, "first"), p)) {
          return(if (settles(p)) "first" else "reports")
        }
        if (separates(design(k, "points"), p)) return("second")
      }
      every <- design(0L, "points")
      if (k > 0L && separates(every, p)) return("normalization")
      .exact_design_alias(every, p)
    }, character(1))
    verdict <- ifelse(kind == "first", TRUE,
                      ifelse(kind %in% c("flat", "collinear"), FALSE, NA))
    by_ipd <- all(vapply(coefs[verdict %in% TRUE], function(k) {
      if (k > 0L) known_ipd[p, k] else separates(design(k, "ipd"), p)
    }, logical(1)))
    identified <- if (any(verdict %in% FALSE)) FALSE else
      if (anyNA(verdict)) NA else TRUE
    # The coefficients a sentence is about, when not all of them.
    which_of <- function(hit, phrase) {
      if (all(hit)) return("")
      span <- sprintf("%s to %s", format(signif(starts[hit], 4L)),
                      format(signif(ends[hit], 4L)))
      sprintf(paste(" on the %d of its %d spline coefficients whose basis",
                    "functions cover times %s%s"),
              sum(hit), length(starts), .and_list(span), phrase)
    }
    tail <- sprintf(paste(
      "mlumr() fits it with a warning; check how the coefficient and the",
      "transported treatment effect change under other priors (`%s`)."
    ), prior)
    reason <- NA_character_
    if (isFALSE(identified)) {
      # Exact over every row, so the whole row of coefficients.
      reason <- if ("flat" %in% kind) {
        sprintf(paste0("`%s` takes one value within every baseline shape ",
                       "group (aux_by = \"%s\"), over the patients and the ",
                       "integration points of reconstructed arms alike, ",
                       "so its shape coefficient is aliased with the group ",
                       "shapes"), covs[[p]], aux_by)
      } else {
        sprintf(paste0("`%s` is collinear with the other covariates of ",
                       "`aux_regression` within the baseline shape groups ",
                       "(aux_by = \"%s\"), exactly on the stored values, ",
                       "so their shape coefficients are aliased with one ",
                       "another"), covs[[p]], aux_by)
      }
    } else if (is.na(identified)) {
      said <- character(0)
      if (any(kind == "second")) {
        spread <- vapply(seq_len(n_agd), function(a) {
          nrow(pts[[a]]) > 1L && any(pts[[a]][, p] != pts[[a]][1L, p])
        }, logical(1))
        arms <- unique(arm_names[rows$arm_agd[spread]])
        said <- c(said, sprintf(paste(
          "`%s` varies within its baseline shape group (aux_by = \"%s\")",
          "only over the integration points of reconstructed arms (%s)%s.",
          "At zero shape coefficients such an arm's shape moves with its",
          "covariate distribution only through the arm's mean, which the",
          "group's shape absorbs, so beyond that the coefficient is",
          "informed only by the spread of the shape over the arm's points,",
          "which is nothing at zero coefficients and holds only as far as",
          "the baseline distribution does."
        ), covs[[p]], aux_by, paste(arms, collapse = "; "),
        which_of(kind == "second", "")))
      }
      if (any(kind == "normalization")) {
        said <- c(said, sprintf(paste(
          "`%s` varies within its baseline shape group (aux_by = \"%s\")",
          "only among rows whose intervals from entry to exit do not reach",
          "both the basis function%s and the reference basis function",
          "(times %s to %s). At zero shape coefficients such rows inform at",
          "most differences between the coefficients of the basis functions",
          "they reach, as a shift common to those coefficients is absorbed",
          "by the slope of the covariate through the normalization of the",
          "spline coefficients, so the coefficient is informed only beyond",
          "first order. Its sign is then weakly",
          "informed, and its posterior may have two modes of opposite sign;",
          "a baseline shape per group through `aux_by` in place of the",
          "regression on this covariate, or dropping the covariate from",
          "`aux_regression`, avoids it."
        ), covs[[p]], aux_by, which_of(kind == "normalization", ""),
        format(signif(spec$reference[[1L]], 4L)),
        format(signif(spec$reference[[2L]], 4L))))
      }
      if (any(kind == "reports")) {
        said <- c(said, sprintf(paste(
          "`%s` varies within its baseline shape group (aux_by = \"%s\"),",
          "but the rows that hold its values report too few distinct times",
          "to settle its shape coefficient beside the slopes, as when they",
          "are all censored at one time."
        ), covs[[p]], aux_by))
      }
      if (any(kind == "weak")) {
        said <- c(said, sprintf(paste(
          "The rows nearly fail to separate the shape coefficient of `%s`",
          "within the baseline shape groups (aux_by = \"%s\")%s; their",
          "design is close to an alias, which the stored values do not",
          "confirm exactly."
        ), covs[[p]], aux_by, which_of(kind == "weak", "")))
      }
      reason <- paste(c(said, tail), collapse = " ")
    }
    data.frame(
      covariate = covs[[p]],
      parameters = if (identical(spec$kind, "flexible")) {
        sprintf("beta_aux[%d,1:%d]", p, length(starts))
      } else if (isTRUE(spec$second)) {
        sprintf("beta_aux[%d] and beta_aux2[%d]", p, p)
      } else {
        sprintf("beta_aux[%d]", p)
      },
      n_coef = length(starts) * (1L + isTRUE(spec$second)),
      n_identified = sum(verdict %in% TRUE) * (1L + isTRUE(spec$second)),
      identified = identified,
      basis = if (!any(verdict %in% TRUE)) "none" else
        if (by_ipd) "patient-level" else "aggregate arm means",
      reason = reason, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' A design centered and scaled within groups, for its rank
#'
#' Each column is centered within each group, to exactly 0 where the
#' group's stored values are all equal, and scaled by the root mean square
#' of its centered values, so that the rank depends neither on a
#' covariate's offset nor on its units. The tolerance is relative to the
#' largest singular value of that design.
#' @param x The stored rows.
#' @param g The group of each row.
#' @return A list: `x` (the design), `scale` (each column's scale, 1 for a
#'   column that is 0) and `tol`.
#' @noRd
.within_group_design <- function(x, g) {
  for (a in unique(g)) {
    in_a <- g == a
    for (c in seq_len(ncol(x))) {
      v <- x[in_a, c]
      x[in_a, c] <- if (all(v == v[[1L]])) 0 else v - mean(v)
    }
  }
  scale <- if (nrow(x)) sqrt(colMeans(x^2)) else rep(1, ncol(x))
  scale[!is.finite(scale) | scale == 0] <- 1
  x <- sweep(x, 2L, scale, "/")
  tol <- max(dim(x)) * .Machine$double.eps *
    max(c(.design_singular_values(x), 0))
  list(x = x, scale = scale, tol = tol)
}

#' Is a column that the numerical rank does not separate aliased exactly?
#'
#' The numerical rank only proposes that column `p` of a within-group
#' design (`.within_group_design()`, with its stored rows `raw` and groups
#' `g`) is not separated. The proposal is confirmed on the stored values:
#' the column takes one stored value within every group (`"flat"`), or the
#' null direction of the design nearest to the column's axis, in rational
#' weights (`.rational_weights()`), gives every row of a group exactly the
#' same value, by error-free arithmetic (`"collinear"`). Otherwise the
#' design is only close to an alias (`"weak"`).
#' @param d A design with `raw`, `g`, `x`, `scale` and `tol`.
#' @return `"flat"`, `"collinear"` or `"weak"`.
#' @noRd
.exact_design_alias <- function(d, p) {
  raw <- d$raw
  if (all(tapply(raw[, p], d$g, function(v) all(v == v[[1L]])))) {
    return("flat")
  }
  x <- d$x
  pad <- max(0L, ncol(x) - nrow(x))
  s <- svd(rbind(x, matrix(0, pad, ncol(x))), nu = 0L, nv = ncol(x))
  null <- s$v[, s$d <= d$tol, drop = FALSE]
  if (!ncol(null)) return("weak")
  v <- drop(null %*% null[p, ])
  if (abs(v[[p]]) <= 1e-12) return("weak")
  w <- .rational_weights(v / d$scale, p)
  if (is.null(w)) return("weak")
  for (a in unique(d$g)) {
    idx <- which(d$g == a)
    ref <- .eft_products(raw[idx[[1L]], ], w)
    for (i in idx[-1L]) {
      row <- .eft_products(raw[i, ], w)
      # Outside the range of the exact arithmetic: not confirmed.
      if (is.null(ref) || is.null(row)) return("weak")
      if (!isTRUE(.exact_sum_is_zero(c(row, -ref)))) return("weak")
    }
  }
  "collinear"
}

#' Do the reports of survival data settle a slope or a shape coefficient?
#'
#' The design rank judges a slope as if every curve gave its location and
#' its shape. The likelihood reads less: one contribution per distinct
#' report (one covariate profile or arm at one time, status, interval and
#' entry). What the reports of one profile tell together is what their
#' probabilities determine. Those of right and left censoring at one time
#' are `S` and `1 - S`, one number for a location and a shape; under an
#' accelerated failure time distribution that number is a function of
#' `(log(t) - eta) / sigma`, so the slopes and `sigma` can grow together.
#' With a shape per profile (`aux_regression`) one number a profile cannot
#' tell the slope from the shape coefficient. A flexible baseline has a
#' hazard of its own over each piece of time, which absorbs a difference
#' between profiles that are never at risk over the same piece.
#'
#' All of this is the rank of the derivatives of the distinct
#' contributions in the intercepts, slopes, shapes and shape coefficients.
#' A parameter is settled when its column is separated from the others at
#' zero slopes and shape coefficients, and at a fixed other value: the
#' derivatives are analytic in the parameters, so the rank there is the
#' rank at almost every value. Data have no distribution yet, so every
#' distribution of one shape must settle it.
#' @param aux_by As for `.identification_table()`.
#' @param surv From `.survival_baseline_model()`, or `NULL` for data.
#' @param baseline From `.identification_baseline()`.
#' @return A list of two functions, both `TRUE` when the reports settle the
#'   parameter: `slope`, of a slope parameter, and `shape`, of the position
#'   of a covariate in `surv$covariates` (each of its coefficients).
#' @noRd
.survival_reports_settle <- function(data, layout, aux_by, surv = NULL,
                                     baseline = NULL) {
  dists <- surv$dist %||% if (identical(baseline, "none")) 1L else
    c(2L, 3L, 5L, 6L, 7L, 8L)
  found <- new.env()
  # A few reports of each arm settle most parameters, and more reports
  # never undo that; all of them are read only for the others.
  systems <- function(which) {
    if (is.null(found[[which]])) {
      if (is.null(found$reports)) {
        found$reports <- .survival_distinct_reports(data, layout, aux_by,
                                                    surv$covariates)
        found$bases <- if (anyNA(dists)) surv$bases()
      }
      reports <- found$reports
      if (which == "few") reports <- .fewer_reports(reports)
      found[[which]] <- unlist(lapply(dists, function(d) {
        lapply(c(FALSE, TRUE), function(away) {
          .survival_report_derivatives(reports, d, away, found$bases)
        })
      }), recursive = FALSE)
    }
    found[[which]]
  }
  settled <- function(block, p) {
    by <- function(which) {
      all(vapply(systems(which), function(s) {
        cols <- s[[block]][p, ]
        all(vapply(cols, function(k) .report_column_separated(s$a, k),
                   logical(1)))
      }, logical(1)))
    }
    by("few") || by("all")
  }
  list(slope = function(p) settled("slope", p),
       shape = function(c) settled("coef", c))
}

#' At most `n` reports of each arm or profile and status, spread over its
#' times
#' @param reports `.survival_distinct_reports()`.
#' @return The same list with those reports.
#' @noRd
.fewer_reports <- function(reports, n = 12L) {
  obs <- reports$obs
  group <- paste(obs$mu, match(obs$law, unique(obs$law)), obs[[".status"]])
  rank <- stats::ave(obs[[".time"]], group, FUN = function(t) {
    rank(t, ties.method = "first")
  })
  size <- stats::ave(obs[[".time"]], group, FUN = length)
  keep <- size <= n |
    ceiling(rank * n / size) > ceiling((rank - 1) * n / size)
  on <- keep[reports$at]
  reports$obs <- obs[keep, ]
  reports$at <- match(reports$at[on], which(keep))
  reports$logw <- reports$logw[on]
  reports$x <- reports$x[on, , drop = FALSE]
  reports$z <- reports$z[on, , drop = FALSE]
  reports
}

#' Is a column of the report derivatives separated from the others?
#'
#' Rows and columns have unit length, and the derivatives errors near
#' 1e-12, so a distance above 1e-7 is more than rounding.
#' @noRd
.report_column_separated <- function(a, k) {
  if (all(a[, k] == 0)) return(FALSE)
  res <- qr.resid(qr(a[, -k, drop = FALSE], tol = 1e-9), a[, k])
  sqrt(sum(res^2)) > 1e-7
}

#' The baseline a survival fit gives its identification check
#' @param covariates The covariates of `aux_regression`, or `NULL`.
#' @return A list: `dist` (the program's code, `NA` for a flexible
#'   baseline), `covariates`, and `bases`, a function giving the basis of
#'   each shape group.
#' @noRd
.survival_baseline_model <- function(data, layout, aux_by, surv_info,
                                     covariates = NULL, knots = NULL,
                                     n_knots = 7L) {
  list(dist = surv_info$dist_code, covariates = covariates,
       bases = function() {
         groups <- .survival_shape_groups(data, layout, aux_by)
         # The fit gives the messages and warnings of these bases itself.
         suppressWarnings(suppressMessages(.survival_group_basis_specs(
           data, groups, .survival_group_rows(data, layout, groups), n_knots,
           knots, surv_info$mspline_degree,
           shared_knots = length(covariates) > 0L
         )))
       })
}

#' The baseline model of a fit of the second shape, for its check
#' @noRd
.fit_baseline_model <- function(fit, aux_by) {
  if (!identical(fit$data$family, "survival")) return(NULL)
  sc <- fit$surv_controls
  .survival_baseline_model(
    fit$data, fit$layout, aux_by,
    .survival_distribution_info(fit$distribution),
    if (.has_aux_regression(fit)) fit$data$covariates[fit$stan_data$aux_cov],
    sc$knots, sc$n_knots %||% 7L
  )
}

#' The distinct reports of survival data at their covariate points
#'
#' Patients and pseudo-individuals of one intercept, covariate law, times
#' and status report the same thing. Before [add_integration()] an arm is
#' its declared mean, with that mean moved both ways along each covariate
#' that varies within it.
#' @param aux_covariates The covariates of the shapes, or `NULL`.
#' @return A list: `obs` (one row per report: the times, status, intercept
#'   `mu` and shape group `shape`); per point of a report `at` (its
#'   report), `logw` (its log weight), `x` (its slope columns, centered
#'   within its intercept) and `z` (the covariates of the shapes, centered
#'   within its shape group), each column scaled to unit size; `n_mu` and
#'   `n_shape`.
#' @noRd
.survival_distinct_reports <- function(data, layout, aux_by,
                                       aux_covariates = NULL) {
  covs <- data$covariates
  ipd <- data$ipd$data
  pseudo <- data$agd$pseudo_ipd
  n_ipd <- length(layout$mu_ipd)
  pts <- .survival_arm_points(data, layout)
  weights <- lapply(pts, function(x) rep(1 / nrow(x), nrow(x)))
  counts <- .point_weights(data$integration_counts)
  if (length(pts) && !is.null(counts)) {
    weights <- lapply(seq_along(pts), function(r) counts[r, counts[r, ] > 0])
  }
  if (!length(pts) && length(layout$mu_agd)) {
    means <- .agd_declared_means(data)
    spread <- .agd_row_spread(data)
    pts <- lapply(seq_len(nrow(means)), function(r) {
      steps <- diag(length(covs))[spread[r, ], , drop = FALSE]
      if (!nrow(steps)) return(means[r, , drop = FALSE])
      sweep(rbind(steps, -steps), 2L, means[r, ], "+")
    })
    weights <- lapply(pts, function(x) rep(1 / nrow(x), nrow(x)))
  }
  # One key per law: its points and their weights.
  text <- function(m) {
    do.call(paste, c(lapply(seq_len(ncol(m)), function(j) {
      sprintf("%.17g", m[, j] + 0)
    }), sep = "\r"))
  }
  x_ipd <- as.matrix(.patient_rows(data)[, covs, drop = FALSE])
  storage.mode(x_ipd) <- "double"
  # An arm without spread is a patient's profile, one point.
  flat <- vapply(pts, function(x) nrow(unique(x)) == 1L, logical(1))
  pts[flat] <- lapply(pts[flat], function(x) x[1L, , drop = FALSE])
  weights[flat] <- 1
  law <- c(if (n_ipd) text(x_ipd), vapply(seq_along(pts), function(r) {
    if (flat[[r]]) return(text(pts[[r]]))
    paste(sort(text(cbind(pts[[r]], weights[[r]]))), collapse = "\n")
  }, character(1)))
  arm <- n_ipd + match(pseudo[[".arm"]], data$agd$data[[".arm"]])
  unit <- c(seq_len(n_ipd), arm)
  mu_of <- c(layout$mu_ipd, layout$mu_agd)
  columns <- c(".time", ".start_time", ".delay_time", ".status")
  obs <- data.frame(mu = mu_of[unit], law = law[unit],
                    rbind(ipd[columns], pseudo[columns]))
  keep <- !duplicated(obs)
  obs <- obs[keep, ]
  unit <- unit[keep]
  obs$shape <- .survival_shape_groups(data, layout, aux_by)$of_mu[obs$mu]

  points <- c(lapply(seq_len(n_ipd), function(i) x_ipd[i, , drop = FALSE]),
              pts)
  weights <- c(rep(list(1), n_ipd), weights)
  at <- rep(seq_along(unit), vapply(points[unit], nrow, integer(1)))
  raw <- do.call(rbind, points[unit])
  mu <- obs$mu[at]
  unit_size <- function(m) {
    size <- sqrt(colMeans(m^2))
    sweep(m, 2L, ifelse(size > 0, size, 1), "/")
  }
  z <- raw[, match(aux_covariates, covs), drop = FALSE]
  for (g in unique(obs$shape)) {
    in_g <- obs$shape[at] == g
    z[in_g, ] <- .center_exact(z[in_g, , drop = FALSE])
  }
  list(obs = obs, at = at, logw = log(unlist(weights[unit])),
       x = unit_size(.spread_design(raw, mu, layout$slope_of_mu[mu],
                                    layout$slope_map, layout$n_slope_par,
                                    rep(1, length(covs)))),
       z = unit_size(z), n_mu = layout$n_mu, n_shape = max(obs$shape))
}

#' The derivatives of the distinct contributions of survival data
#'
#' A contribution is the mean over the report's points of the likelihood at
#' each point's linear predictor and shapes, so its log has the points'
#' derivatives averaged by their share of that mean. The baselines are
#' centered on the times each intercept reports.
#' @param reports `.survival_distinct_reports()`.
#' @param dist The distribution code, `NA` for a flexible baseline.
#' @param away `FALSE` for zero slopes and shape coefficients, `TRUE` for a
#'   fixed other value.
#' @param bases The basis of each shape group of a flexible baseline.
#' @return A list: `a`, one row per report and one column per parameter,
#'   and the columns of the slopes (`slope`) and of the shape coefficients
#'   (`coef`), one row per slope or covariate.
#' @noRd
.survival_report_derivatives <- function(reports, dist, away, bases = NULL) {
  obs <- reports$obs
  at <- reports$at
  mu <- obs$mu[at]
  shape <- obs$shape[at]
  n_type <- if (is.na(dist)) bases[[1L]]$n_scoef - 1L else
    c(0L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 2L)[[dist]]
  n_slope <- ncol(reports$x)
  n_coef <- ncol(reports$z)
  # Values without pattern in (lo, hi): multiples of the golden ratio.
  drawn <- new.env()
  drawn$n <- 0
  values <- function(n, lo, hi) {
    k <- drawn$n + seq_len(n)
    drawn$n <- drawn$n + n
    lo + (hi - lo) * ((k * (sqrt(5) - 1) / 2) %% 1)
  }
  signed <- function(n, size) {
    values(n, 0.5, 1) * rep_len(c(1, -1, -1), n) * size / sqrt(max(n, 1L))
  }
  # The shapes on the log scale, or the log ratios of a spline's weights.
  middle <- vapply(seq_len(reports$n_shape), function(g) {
    stats::median(obs[[".time"]][obs$shape == g])
  }, numeric(1))
  theta <- matrix(0, reports$n_shape, n_type)
  if (is.na(dist)) {
    for (g in seq_len(reports$n_shape)) {
      theta[g, ] <- .mspline_constant_hazard(bases[[g]])
    }
  } else if (n_type) {
    theta[] <- 0.2
    if (dist == 3L) theta[, 1L] <- -log(middle)
  }
  slope <- numeric(n_slope)
  coef <- matrix(0, n_coef, n_type)
  if (away) {
    theta <- theta + values(length(theta), -0.3, 0.3)
    slope <- signed(n_slope, 0.8)
    coef[] <- signed(length(coef), 0.3)
  }
  shapes <- theta[shape, , drop = FALSE] + reports$z %*% coef
  times <- obs[at, c(".time", ".start_time", ".delay_time")]
  rows <- if (is.na(dist)) .report_basis_rows(times, shape, bases)
  loglik <- function(eta, shapes) {
    .survival_contribution(dist, times, obs[[".status"]][at], eta, shapes,
                           rows)
  }
  # Each intercept puts the cumulative hazard near 1/2 at its middle time:
  # at 1 an event there would not move with the location.
  start <- vapply(seq_len(reports$n_mu), function(a) {
    i <- which(obs$mu == a)
    if (!length(i)) return(0)
    t <- stats::median(obs[[".time"]][i])
    if (dist %in% 4:9) return(log(t) + 0.4)
    g <- obs$shape[[i[[1L]]]]
    one <- data.frame(.time = t, .start_time = 0, .delay_time = 0)
    log(0.5) - log(-.survival_contribution(
      dist, one, 0, 0, theta[g, , drop = FALSE],
      if (is.na(dist)) .report_basis_rows(one, g, bases)
    ))
  }, numeric(1))
  if (away) start <- start + values(length(start), -0.4, 0.4)
  eta <- start[mu] + drop(reports$x %*% slope)

  share <- loglik(eta, shapes) + reports$logw
  top <- vapply(split(share, at), max, numeric(1))
  share <- exp(share - top[at])
  share <- share / rowsum(share, at)[at]
  # Fourth-order central differences.
  slope_of <- function(f) {
    h <- 1e-3
    (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)
  }
  d_eta <- share * slope_of(function(h) loglik(eta + h, shapes))
  d_shape <- lapply(seq_len(n_type), function(k) {
    share * slope_of(function(h) {
      shapes[, k] <- shapes[, k] + h
      loglik(eta, shapes)
    })
  })
  on <- function(index, n) outer(index, seq_len(n), "==") + 0
  parts <- c(list(d_eta * on(mu, reports$n_mu), d_eta * reports$x),
             lapply(d_shape, function(d) d * on(shape, reports$n_shape)),
             lapply(d_shape, function(d) d * reports$z))
  a <- unname(rowsum(do.call(cbind, parts), at))
  # Rows, then columns, of unit length; one of rounding alone is 0.
  a[!is.finite(a)] <- 0
  size <- sqrt(rowSums(a^2))
  a <- a[size > 0, , drop = FALSE] / size[size > 0]
  size <- sqrt(colSums(a^2))
  size[size <= 1e-11 * max(size, 0)] <- Inf
  a <- sweep(a, 2L, size, "/")
  first <- reports$n_mu + n_slope + n_type * reports$n_shape
  list(a = a, slope = matrix(reports$n_mu + seq_len(n_slope), ncol = 1L),
       coef = first + matrix(seq_len(n_coef * n_type), n_coef, n_type))
}

#' The spline bases of the times of each report point
#' @param times The columns `.time`, `.start_time` and `.delay_time`.
#' @param shape The shape group of each row.
#' @return A list of matrices: the basis at the time (`event`) and the
#'   integrated basis from entry to the time (`whole`), from entry to the
#'   start of the interval (`before`) and from there to the time (`within`).
#' @noRd
.report_basis_rows <- function(times, shape, bases) {
  basis <- function(t, integral) {
    out <- matrix(0, length(t), bases[[1L]]$n_scoef)
    for (g in unique(shape)) {
      i <- shape == g
      out[i, ] <- .eval_basis(bases[[g]], t[i], integral = integral)
    }
    out
  }
  to <- basis(times[[".time"]], TRUE)
  from <- basis(times[[".start_time"]], TRUE)
  entry <- basis(times[[".delay_time"]], TRUE)
  list(event = basis(times[[".time"]], FALSE), whole = to - entry,
       before = from - entry, within = to - from)
}

#' The log likelihood contribution of survival reports at one point each
#'
#' The definitions of `inst/stan/include/survival_functions.stan`, at the
#' moderate values of `.survival_report_derivatives()`.
#' @param dist The distribution code, `NA` for a flexible baseline.
#' @param times,status The times and status codes.
#' @param eta,shapes The linear predictor and the shapes (log scale; the log
#'   ratios of the weights of a flexible baseline).
#' @param rows `.report_basis_rows()` for a flexible baseline.
#' @noRd
.survival_contribution <- function(dist, times, status, eta, shapes,
                                   rows = NULL) {
  t <- times[[".time"]]
  if (is.na(dist)) {
    w <- exp(cbind(0, shapes))
    w <- w / rowSums(w)
    part <- function(b) rowSums(b * w) * exp(eta)
    event <- log(part(rows$event))
    whole <- part(rows$whole)
    before <- part(rows$before)
    within <- part(rows$within)
  } else {
    a <- if (ncol(shapes)) exp(shapes[, 1L]) else 1
    k <- if (dist == 9L) exp(shapes[, 2L]) else a
    # The gamma argument: log(t) - eta, or that of the generalized gamma.
    arg <- function(u) {
      if (dist == 9L) (log(u) - eta) / (a * sqrt(k)) + log(k) else
        log(u) - eta
    }
    cumhaz <- function(u) {
      switch(
        dist, u * exp(eta), exp(a * log(u) + eta),
        exp(eta) * expm1(a * u) / a, u * exp(-eta),
        exp(a * (log(u) - eta)),
        -stats::pnorm((log(u) - eta) / a, lower.tail = FALSE, log.p = TRUE),
        log1p(exp(a * (log(u) - eta))),
        -stats::pgamma(exp(arg(u)), k, lower.tail = FALSE, log.p = TRUE),
        -stats::pgamma(exp(arg(u)), k, lower.tail = FALSE, log.p = TRUE)
      )
    }
    to <- cumhaz(t)
    whole <- to - cumhaz(times[[".delay_time"]])
    before <- cumhaz(times[[".start_time"]]) - cumhaz(times[[".delay_time"]])
    within <- to - cumhaz(times[[".start_time"]])
    event <- switch(
      dist, eta, log(a) + (a - 1) * log(t) + eta, eta + a * t, -eta,
      log(a) + a * (log(t) - eta) - log(t),
      stats::dnorm((log(t) - eta) / a, log = TRUE) - log(a) - log(t) + to,
      log(a) - log(t) + stats::plogis(a * (log(t) - eta), log.p = TRUE),
      stats::dgamma(exp(arg(t)), k, log = TRUE) + arg(t) - log(t) + to,
      stats::dgamma(exp(arg(t)), k, log = TRUE) + arg(t) -
        log(a * sqrt(k) * t) + to
    )
  }
  # log(1 - exp(-h)), the probability of an event over a cumulative hazard.
  reached <- function(h) {
    h <- pmax(h, 0)
    ifelse(h < log(2), log(-expm1(-h)), log1p(-exp(-h)))
  }
  ifelse(status == 0, -whole,
         ifelse(status == 1, event - whole,
                ifelse(status == 2, reached(whole),
                       reached(within) - before)))
}

#' The reason of a slope the reported times cannot settle
#' @param slope From `.slope_words()`.
#' @noRd
.few_reports_reason <- function(slope) {
  sprintf(paste(
    "The arms' locations separate %s, but they report too few distinct times,",
    "or times at risk that overlap too little, to settle it together with the",
    "intercepts, the baseline shape and the other slopes; check how the slope and the transported treatment effect",
    "change under other priors."
  ), slope)
}

#' Is a survival slope that the table finds aliased aliased exactly?
#'
#' The point system of the likelihood: each patient, and each point of
#' each reconstructed arm, spread into the slope parameters of its slope
#' group, centered within its intercept (`.within_group_design()`). The
#' alias the numerical rank proposes stands only if `.exact_design_alias()`
#' confirms it on the stored values.
#' @param p The slope parameter.
#' @return `TRUE` when confirmed.
#' @noRd
.survival_slope_alias_exact <- function(data, layout, p) {
  at <- .survival_point_rows(data, layout, .survival_arm_points(data, layout))
  d <- c(at, .within_group_design(at$raw, at$g))
  .exact_design_alias(d, p) != "weak"
}

#' The integration points of each reconstructed arm that carry weight
#' @return A list of matrices, empty before [add_integration()].
#' @noRd
.survival_arm_points <- function(data, layout) {
  x_int <- data$integration_points
  n_agd <- length(layout$mu_agd)
  if (!n_agd || length(dim(x_int)) != 3L) return(list())
  n_int <- dim(x_int)[[2L]]
  pw <- .point_weights(data$integration_counts) %||%
    matrix(1 / n_int, n_agd, n_int)
  lapply(seq_len(n_agd), function(k) {
    m <- matrix(x_int[k, , ], n_int, length(data$covariates))
    m[pw[k, ] > 0, , drop = FALSE]
  })
}

#' Patients and arm points spread into the slope parameters of their group
#' @param pts The points of each arm, or an empty list.
#' @return A list: `raw`, one row per point, and `g`, its intercept.
#' @noRd
.survival_point_rows <- function(data, layout, pts) {
  covs <- data$covariates
  x <- rbind(as.matrix(.patient_rows(data)[, covs, drop = FALSE]),
             do.call(rbind, c(list(matrix(0, 0L, length(covs))), pts)))
  storage.mode(x) <- "double"
  mu <- c(layout$mu_ipd,
          rep(layout$mu_agd[seq_along(pts)], vapply(pts, nrow, integer(1))))
  group <- layout$slope_of_mu[mu]
  raw <- matrix(0, nrow(x), layout$n_slope_par)
  for (c in seq_along(covs)) {
    raw[cbind(seq_len(nrow(x)), layout$slope_map[group, c])] <- x[, c]
  }
  list(raw = raw, g = mu)
}

#' Stop when a shape regression coefficient is not identified
#' @noRd
.stop_unidentified_shape_regression <- function(table) {
  bad <- table[table$identified %in% FALSE, , drop = FALSE]
  if (!nrow(bad)) return(invisible(TRUE))
  stop(sprintf(paste0(
    "The data do not identify the shape regression coefficients of %s: %s. ",
    "Drop the covariate from `aux_regression`, or choose an `aux_by` whose ",
    "shape groups hold patients or arms that differ in it."
  ), .name_list(bad$covariate), paste(bad$reason, collapse = "; ")),
  call. = FALSE)
}

#' The survival parts of the two-treatment check
#'
#' Adds to the result of [check_identification()] `family = "survival"`,
#' `location_rank` (the location profiles of the comparator arms: their
#' distinct point sets, and at most the rank of their centered means plus
#' one), the shape groups (`shapes`), the comparator arms (`arms`, study and
#' treatment of each), `aux_by`, `baseline` (`.identification_baseline()`),
#' and the shape regression check of a fit that has one (`shape_regression`,
#' from `.fit_shape_regression()`). Two-treatment survival
#' data hold one comparator arm, so `location_rank` is 1 and `flagged`
#' `TRUE` whenever there is a covariate.
#' @param layout The layout of a fit, or `NULL` for data.
#' @param out The two-treatment result so far.
#' @noRd
.survival_classic_identification <- function(data, layout, aux_by, out,
                                             baseline = NULL,
                                             shape_regression = NULL) {
  if (is.null(layout)) {
    .validate_survival_studies(data, aux_by)
    layout <- .layout_skeleton(data, model = "relaxed")
  }
  arms <- .layout_rows(data)$arms
  agd <- arms[arms$type != "ipd", , drop = FALSE]
  out$family <- "survival"
  # Profiles beyond the intercept, plus it: distinct arms, and directions.
  out$location_rank <- min(out$n_distinct, .profile_numeric_rank(
    out$means, rep(1, ncol(out$means))
  ))
  out$flagged <- if (out$location_rank < out$n_rows_needed) TRUE else NA
  out$arms <- paste(sprintf("%s, %s", agd$study, agd$treatment),
                    collapse = "; ")
  out$aux_by <- aux_by
  out$baseline <- baseline
  out$shapes <- .survival_shapes(data, layout, aux_by, baseline)
  out$shape_regression <- .survival_shape_regression_identification(
    data, layout, shape_regression, aux_by
  )
  out
}

#' The verdict of the two-treatment check for survival data
#'
#' The comparator's reconstructed arm gives one location profile (an arm
#' counts once, whatever its events); the intercept and the `K` slopes need
#' `K + 1`. Two-treatment data hold one such arm (more arms make data of the
#' second shape), so the locations never separate the slopes here.
#' @param x The result of [check_identification()].
#' @return A paragraph.
#' @noRd
.survival_classic_verdict <- function(x) {
  comparator <- x$shapes[x$shapes$label %in% c("comparator", "shared"), ,
                         drop = FALSE]
  shape <- if (nrow(comparator) && all(comparator$aggregate_only)) {
    .survival_shape_sentence(x$baseline, x$aux_by, "the comparator arm")
  } else {
    ""
  }
  paste0(sprintf(paste(
    "NOT IDENTIFIED BY THE ARMS' LOCATIONS: the %d distinct comparator",
    "arm(s) (%s) give %d location profile(s) for the %d comparator",
    "parameters, the intercept and %d slope(s)."
  ), x$n_distinct, x$arms, x$location_rank, x$n_rows_needed, x$n_cov), " ",
  .survival_beyond_location("some comparator slopes",
                            "the intercept and the other slopes"), " ",
  shape, paste(
    "Share the slopes (model = \"spfa\"), add comparator arms whose",
    "covariate distributions differ (curves of subgroups or of other",
    "studies), or drop a covariate. mlumr() fits a relaxed model on these",
    "data with a warning."
  ))
}

#' Print the shape groups of a survival check
#' @param shapes `.survival_shapes()`.
#' @param baseline From `.identification_baseline()`.
#' @noRd
.print_survival_shapes <- function(shapes, aux_by, baseline = NULL) {
  if (identical(baseline, "none")) {
    cat("Baseline shapes:     none (the distribution has no shape)\n")
    return(invisible())
  }
  cat(sprintf("Baseline %s %d (aux_by = \"%s\")\n",
              if (identical(baseline, "flexible")) "(flexible):" else
                "shapes:    ", nrow(shapes), aux_by))
  for (i in seq_len(nrow(shapes))) {
    s <- shapes[i, ]
    note <- if (s$one_arm && s$aggregate_only) {
      " [estimated from one reconstructed arm]"
    } else if (s$one_arm) {
      " [estimated from one patient-level arm]"
    } else if (s$aggregate_only) {
      " [estimated from reconstructed arms alone]"
    } else {
      ""
    }
    cat(strwrap(sprintf("%s: %s%s", s$label, s$arms, note), width = 76,
                indent = 2, exdent = 4), sep = "\n")
  }
  invisible()
}

#' Print the identification of the shape regression coefficients
#' @param table `.survival_shape_regression_identification()`, or `NULL`.
#' @noRd
.print_shape_regression_identification <- function(table) {
  if (is.null(table)) return(invisible())
  cat("Shape regression:\n")
  for (i in seq_len(nrow(table))) {
    r <- table[i, ]
    head <- sprintf("%s (%s): %d of %d coefficient(s) identified, %s",
                    r$covariate, r$parameters, r$n_identified, r$n_coef,
                    if (identical(r$basis, "none")) "by no row" else
                      sprintf("by the %s rows", r$basis))
    cat(strwrap(head, width = 76, indent = 2, exdent = 4), sep = "\n")
    if (isFALSE(r$identified)) {
      cat(strwrap(sprintf(paste("NOT IDENTIFIED: %s; mlumr() refuses this",
                                "shape regression."), r$reason),
                  width = 76, indent = 4, exdent = 6), sep = "\n")
    } else if (is.na(r$identified)) {
      cat(strwrap(sprintf("NOT ESTABLISHED: %s", r$reason), width = 76,
                  indent = 4, exdent = 6), sep = "\n")
    }
  }
  invisible()
}
