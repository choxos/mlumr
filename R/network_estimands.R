# Estimands of fits to data with more than two treatments or studies: the
# standardized mean of each intercept (or of each treatment, under
# hierarchical intercepts) in a target population, and the contrasts of those
# means between treatments, one per pair of arms or pooled over the arms of a
# treatment with stated weights (Chandler and Ishak, arXiv 2606.20341,
# Section 3.2 and Appendix B). The program reports the means of every
# intercept in every study population; the rest is formed here from the
# draws and the layout.

#' Selectors of `population` for a fit of the second shape
#' @noRd
.population_selectors <- c(".ipd", ".agd", ".all")

#' Target populations of an estimand of the second shape
#'
#' @param object An `mlumr_fit` of the second shape.
#' @param population Character: study labels and the selectors `".ipd"`
#'   (every patient-level study), `".agd"` (every aggregate study) and
#'   `".all"`.
#' @param chosen `FALSE` when the caller gave no `population`.
#' @param newdata A data frame of covariate profiles, or `NULL`.
#' @return A data frame, one row per target: `label` and `pop` (the
#'   population code of the layout; `NA` for `newdata`).
#' @noRd
.network_targets <- function(object, population, chosen, newdata) {
  if (!is.null(newdata)) {
    return(data.frame(label = "Target", pop = NA_integer_,
                      stringsAsFactors = FALSE))
  }
  pops <- object$layout$populations
  choices <- sprintf(paste0(
    "Name the target with `population`: a study population (%s), \".ipd\" ",
    "(every patient-level study), \".agd\" (every aggregate study) or ",
    "\".all\"; or give `newdata`."
  ), paste(pops$label, collapse = ", "))
  if (!chosen) {
    if (nrow(pops) == 1L) {
      return(data.frame(label = pops$label, pop = pops$pop,
                        stringsAsFactors = FALSE))
    }
    stop("This fit has several study populations and none is the target ",
         "by default. ", choices, call. = FALSE)
  }
  if (!is.character(population) || !length(population) || anyNA(population)) {
    stop("`population` must be a character vector. ", choices, call. = FALSE)
  }
  clash <- intersect(population, intersect(pops$label, .population_selectors))
  if (length(clash)) {
    stop(sprintf(paste0("A study is labeled %s, which is also a selector of ",
                        "`population`; relabel the study."),
                 paste(dQuote(clash, FALSE), collapse = ", ")), call. = FALSE)
  }
  pick <- lapply(population, function(p) {
    switch(p,
           .ipd = pops$pop[pops$type == "ipd"],
           .agd = pops$pop[pops$type == "agd"],
           .all = pops$pop,
           pops$pop[match(p, pops$label)])
  })
  unknown <- population[vapply(pick, anyNA, logical(1))]
  if (length(unknown)) {
    stop(sprintf("`population` names no population of this fit: %s. %s",
                 paste(dQuote(unknown, FALSE), collapse = ", "), choices),
         call. = FALSE)
  }
  pop <- unique(unlist(pick))
  if (!length(pop)) {
    stop("`population` selects no study population of this fit. ", choices,
         call. = FALSE)
  }
  data.frame(label = pops$label[pop], pop = pop, stringsAsFactors = FALSE)
}

#' Centered covariate rows of a target population and their weights
#'
#' A patient-level population is its patients, equally weighted; an
#' aggregate one is the integration points of its rows, each row weighted as
#' the family's program weights it (`n_agd`, `agd_weight` or `E_agd`) and
#' its points equally; `newdata` is its rows, equally weighted, centered as
#' the fit centered the covariates.
#' @param pop The population code, or `NA` for `newdata`.
#' @return A list: `x` (matrix, one row per profile) and `w` (weights that
#'   sum to one).
#' @noRd
.target_rows <- function(object, pop, newdata = NULL) {
  if (is.na(pop)) {
    x <- .conditional_profiles(object, newdata)$X
    return(list(x = x, w = rep(1 / nrow(x), nrow(x))))
  }
  sd <- object$stan_data
  layout <- object$layout
  n_cov <- sd$n_cov
  ipd <- which(layout$pop_ipd == pop)
  if (length(ipd)) {
    x <- matrix(as.numeric(sd$X_ipd), ncol = n_cov)[ipd, , drop = FALSE]
    return(list(x = x, w = rep(1 / length(ipd), length(ipd))))
  }
  rows <- which(layout$pop_agd == pop)
  n_int <- sd$n_int
  x <- do.call(rbind, lapply(rows, function(k) {
    matrix(sd$X_int[k, , ], ncol = n_cov)
  }))
  field <- get_family_config(object$family)$comp_weight_field
  row_w <- as.numeric(sd[[field]] %||% rep(1, sd$n_agd_rows))[rows]
  list(x = x, w = rep(row_w / sum(row_w), each = n_int) / n_int)
}

#' Weighted log mean of exponentiated values, one per row (draw)
#' @param l Matrix, draws by profiles.
#' @param w Profile weights that sum to one.
#' @noRd
.log_wmean_exp_rows <- function(l, w) {
  m <- apply(l, 1L, max)
  m[!is.finite(m)] <- 0
  m + log(as.vector(exp(l - m) %*% w))
}

#' Standardized mean of one intercept over the rows of a target, per draw
#'
#' The R mirror of the program's population estimands: the average of
#' `g^{-1}(a + x' beta)` over the rows, on the response scale.
#' @param a Intercept draws.
#' @param beta Slope draws of the intercept's group, draws by covariates.
#' @param rows `.target_rows()` output.
#' @return A list of draw vectors: `mean`, and `log` (its logarithm) except
#'   under the identity link, and `log_q` (the log of one minus it) for the
#'   binomial family.
#' @noRd
.standardize_rows <- function(object, a, beta, rows) {
  eta <- a + beta %*% t(rows$x)
  family <- object$family
  link <- object$link
  if (family == "binomial") {
    lp <- .binary_log_probs(eta, link)
    shape <- function(v) matrix(v, nrow = nrow(eta))
    log_p <- .log_wmean_exp_rows(shape(lp$event), rows$w)
    return(list(mean = exp(log_p), log = log_p,
                log_q = .log_wmean_exp_rows(shape(lp$nonevent), rows$w)))
  }
  if (identical(link, "identity")) {
    return(list(mean = as.vector(eta %*% rows$w)))
  }
  log_m <- .log_wmean_exp_rows(eta, rows$w)
  list(mean = exp(log_m), log = log_m)
}

#' Nodes and weights of Gauss-Hermite quadrature for a standard normal
#'
#' Golub and Welsch: the nodes are the eigenvalues of the Jacobi matrix of
#' the probabilists' Hermite polynomials and the weights the squared first
#' components of its eigenvectors; the weights sum to one.
#' @noRd
.normal_nodes <- function(n = 40L) {
  j <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  j[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- off
  j[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- off
  e <- eigen(j, symmetric = TRUE)
  list(u = e$values, w = e$vectors[1L, ]^2)
}

#' Units whose means an estimand reports
#'
#' One per intercept of the fit (a study arm, or a treatment under
#' `intercepts = "treatment"`); under hierarchical intercepts one per
#' treatment, except for the observed arms.
#' @param study_effect `NULL` (no hierarchy), or the option of
#'   `predict()` and `marginal_effects()`.
#' @return A data frame: `treatment`, `trt`, `study` (`NA` for a
#'   treatment), `mu` (the intercept; `NA` for a treatment), `group` (the
#'   slope group), `n` (patients; `NA` when unknown) and `label`.
#' @noRd
.network_units <- function(object, study_effect = NULL) {
  mu <- object$layout$mu
  if (is.null(study_effect) || study_effect == "observed") {
    units <- mu[c("treatment", "trt", "study", "mu", "group", "n")]
  } else {
    trt <- object$data$treatments
    units <- data.frame(treatment = trt$treatment, trt = trt$trt,
                        study = NA_character_, mu = NA_integer_,
                        group = mu$group[match(trt$trt, mu$trt)],
                        n = NA_real_, stringsAsFactors = FALSE)
  }
  units$label <- ifelse(is.na(units$study), units$treatment,
                        sprintf("%s (%s)", units$study, units$treatment))
  units
}

#' Intercept draws of a unit: its own, or `mu_0 + d_k` for a treatment
#' @noRd
.unit_intercept <- function(object, unit) {
  d <- object$draws
  if (!is.na(unit$mu)) {
    col <- sprintf("mu[%d]", unit$mu)
    .require_draw_columns(d, col, "intercept")
    return(d[[col]])
  }
  cols <- c("mu_0[1]", if (unit$trt > 1L) sprintf("d_trt[%d]", unit$trt - 1L))
  .require_draw_columns(d, cols, "intercept")
  a <- d[[cols[[1L]]]]
  if (length(cols) > 1L) a <- a + d[[cols[[2L]]]]
  a
}

#' Slope draws of a slope group, draws by covariates
#' @noRd
.group_slopes <- function(object, group) {
  cols <- sprintf("beta[%d,%d]", group, seq_len(object$stan_data$n_cov))
  .require_draw_columns(object$draws, cols, "slope")
  as.matrix(object$draws[cols])
}

#' The program's standardized means of an intercept in a study population
#' @return The list `.standardize_rows()` returns.
#' @noRd
.program_means <- function(object, mu, pop) {
  stems <- names(get_family_config(object$family)$program_estimands)
  cols <- sprintf("%s[%d,%d]", stems, mu, pop)
  .require_draw_columns(object$draws, cols, "prediction")
  v <- lapply(cols, function(col) object$draws[[col]])
  out <- list(mean = v[[1L]])
  if (!identical(object$link, "identity")) out$log <- v[[2L]]
  if (length(v) > 2L) out$log_q <- v[[3L]]
  out
}

#' Standardized mean averaged over the between-study distribution
#'
#' Within each draw, the mean of `.standardize_rows()` at `a + tau * u` over
#' `u ~ N(0, 1)`, by Gauss-Hermite quadrature.
#' @noRd
.between_study_mean <- function(object, a, beta, rows) {
  .require_draw_columns(object$draws, "tau[1]", "between-study SD")
  tau <- object$draws[["tau[1]"]]
  nodes <- .normal_nodes()
  parts <- lapply(nodes$u, function(u) {
    .standardize_rows(object, a + tau * u, beta, rows)
  })
  across <- function(f) {
    matrix(vapply(parts, `[[`, numeric(length(a)), f), nrow = length(a))
  }
  if (is.null(parts[[1L]]$log)) {
    return(list(mean = as.vector(across("mean") %*% nodes$w)))
  }
  log_m <- .log_wmean_exp_rows(across("log"), nodes$w)
  out <- list(mean = exp(log_m), log = log_m)
  if (!is.null(parts[[1L]]$log_q)) {
    out$log_q <- .log_wmean_exp_rows(across("log_q"), nodes$w)
  }
  out
}

#' Standardized means of every unit in every target
#'
#' An intercept of the fit in a study population is read from the program's
#' generated quantities; anything else (a `newdata` target, a treatment of a
#' hierarchical fit) is computed by `.standardize_rows()`.
#' @param study_effect `NULL`, `"observed"`, `"typical"`, `"mean"`, `"new"`
#'   (one new study per treatment) or `"new_shared"` (one new study in which
#'   every treatment is given).
#' @param seed The seed of the residuals of a new study.
#' @return A list over targets of lists over units of `.standardize_rows()`
#'   lists.
#' @noRd
.network_means <- function(object, units, targets, newdata,
                           study_effect = NULL, seed = NULL) {
  u <- NULL
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    .require_draw_columns(object$draws, "tau[1]", "between-study SD")
    n <- nrow(object$draws)
    k <- if (study_effect == "new") nrow(units) else 1L
    u <- .with_local_seed(seed, matrix(stats::rnorm(n * k), n, k))
    u <- u[, if (k == 1L) rep(1L, nrow(units)) else seq_len(k), drop = FALSE]
    u <- u * object$draws[["tau[1]"]]
  }
  lapply(seq_len(nrow(targets)), function(t) {
    pop <- targets$pop[[t]]
    rows <- if (is.na(pop) || anyNA(units$mu)) {
      .target_rows(object, pop, newdata)
    }
    lapply(seq_len(nrow(units)), function(j) {
      unit <- units[j, ]
      if (!is.na(unit$mu) && !is.na(pop)) {
        return(.program_means(object, unit$mu, pop))
      }
      a <- .unit_intercept(object, unit)
      beta <- .group_slopes(object, unit$group)
      if (identical(study_effect, "mean")) {
        return(.between_study_mean(object, a, beta, rows))
      }
      if (!is.null(u)) a <- a + u[, j]
      .standardize_rows(object, a, beta, rows)
    })
  })
}

#' The hierarchical option of an estimand, or `NULL` without a hierarchy
#' @param study_effect The caller's choice, or `NULL` when not given.
#' @noRd
.resolve_study_effect <- function(object, study_effect, choices) {
  if (!isTRUE(object$layout$hierarchical)) {
    if (!is.null(study_effect)) {
      stop(sprintf(paste0("`study_effect` applies to hierarchical intercepts; ",
                          "this fit has intercepts = \"%s\"."),
                   object$layout$intercepts), call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(study_effect)) return("typical")
  .validate_choice(study_effect, choices, "study_effect")
}

#' predict() for a fit of the second shape
#' @param chosen `FALSE` when the caller gave no `population`.
#' @param study_effect,seed The caller's values, or `NULL` when not given.
#' @noRd
.predict_network <- function(object, population, chosen, type, summary, probs,
                             newdata, study_effect, seed) {
  family <- object$family
  type <- .validate_choice(type %||% "response", c("response", "link"),
                           "type")
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  new_study <- isTRUE(study_effect %in% c("new", "new_shared"))
  if (!is.null(seed) && !new_study) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  targets <- .network_targets(object, population, chosen, newdata)
  units <- .network_units(object, study_effect)
  means <- .network_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026)
  value <- function(m) {
    if (type == "response") return(m$mean)
    if (family == "binomial") {
      return(.binary_link_from_logs(m$log, m$log_q, object$link))
    }
    m$log %||% m$mean
  }
  j <- rep(seq_len(nrow(units)), nrow(targets))
  t <- rep(seq_len(nrow(targets)), each = nrow(units))
  variable <- sprintf("%s[%s, %s]", get_family_config(family)$predict_prefix,
                      units$label[j], targets$label[t])
  draws <- as.data.frame(
    stats::setNames(Map(function(j, t) value(means[[t]][[j]]), j, t),
                    variable),
    check.names = FALSE
  )
  if (!summary) return(draws)
  labels <- data.frame(variable = variable, study = units$study[j],
                       treatment = units$treatment[j],
                       population = targets$label[t], stringsAsFactors = FALSE)
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  .mlumr_result(cbind(labels, .summarize_draw_matrix(draws, probs),
                      row.names = NULL),
                "mlumr_prediction", ptype = type, family = family)
}
