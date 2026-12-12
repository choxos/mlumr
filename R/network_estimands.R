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
#' @param newdata_ok `FALSE` for a caller that reads data rather than a fit
#'   and takes no `newdata` ([stc()]), so that the messages do not offer it.
#' @return A data frame, one row per target: `label` and `pop` (the
#'   population code of the layout; `NA` for `newdata`).
#' @noRd
.network_targets <- function(object, population, chosen, newdata,
                             newdata_ok = TRUE) {
  if (!is.null(newdata)) {
    return(data.frame(label = "Target", pop = NA_integer_,
                      stringsAsFactors = FALSE))
  }
  pops <- object$layout$populations
  choices <- sprintf(paste0(
    "Name the target with `population`: a study population (%s), \".ipd\" ",
    "(every patient-level study), \".agd\" (every aggregate study) or ",
    "\".all\"%s."
  ), paste(pops$label, collapse = ", "),
  if (newdata_ok) "; or give `newdata`" else "")
  if (!chosen) {
    if (nrow(pops) == 1L) {
      return(data.frame(label = pops$label, pop = pops$pop,
                        stringsAsFactors = FALSE))
    }
    stop(if (newdata_ok) "This fit has" else "These data have",
         " several study populations and none is the target by default. ",
         choices, call. = FALSE)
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
#' its points equally, or by their counts on a row given as strata;
#' `newdata` is its rows, equally weighted, centered as the fit centered the
#' covariates.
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
  # A row given as strata weighs its points by their counts (set_strata()).
  pw <- .fit_point_weights(sd)
  if (is.null(pw)) {
    return(list(x = x, w = rep(row_w / sum(row_w), each = n_int) / n_int))
  }
  list(x = x, w = as.vector(t(pw[rows, , drop = FALSE] * row_w / sum(row_w))))
}

#' Weighted log mean of exponentiated values, one per row (draw)
#'
#' A column of weight zero contributes nothing and is dropped before the
#' shift, so neither a large nor an infinite value in it changes the result;
#' weights with no mean are refused, as `.weighted_log_mean_exp()` refuses
#' them.
#' @param l Matrix, draws by profiles.
#' @param w Profile weights that sum to one.
#' @noRd
.log_wmean_exp_rows <- function(l, w) {
  if (any(!is.finite(w)) || any(w < 0) || !any(w > 0)) {
    stop("`weights` must be finite, non-negative and not all zero.",
         call. = FALSE)
  }
  if (!all(w > 0)) {
    l <- l[, w > 0, drop = FALSE]
    w <- w[w > 0]
  }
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
#' `u ~ N(0, 1)`, row by row before the rows are averaged. In closed form
#' where one exists: under the identity link the mean is that of the typical
#' study; under the log link `E[exp(eta + tau u)] = exp(eta + tau^2 / 2)`;
#' under the probit link `E[pnorm(eta + tau u)] = pnorm(eta / sqrt(1 +
#' tau^2))`. Under the logit and cloglog links by
#' `.between_study_quadrature()`.
#' @noRd
.between_study_mean <- function(object, a, beta, rows) {
  .require_draw_columns(object$draws, "tau[1]", "between-study SD")
  tau <- object$draws[["tau[1]"]]
  link <- object$link
  # The branches of .standardize_rows(): a mean that is not a probability
  # is the linear predictor or its exponential.
  if (!identical(object$family, "binomial")) {
    if (identical(link, "identity")) {
      return(.standardize_rows(object, a, beta, rows))
    }
    return(.standardize_rows(object, a + tau^2 / 2, beta, rows))
  }
  if (identical(link, "probit")) {
    s <- sqrt(1 + tau^2)
    return(.standardize_rows(object, a / s, beta / s, rows))
  }
  .between_study_quadrature(object, a, beta, rows, tau)
}

#' The mean over the between-study distribution by a checked trapezoid rule
#'
#' `E[g^{-1}(eta + tau u)]` for `u ~ N(0, 1)` as the ratio of the sums of
#' `phi(u_k) p(u_k)` and `phi(u_k)` over equally spaced nodes on
#' `[-U, U]`, on the log scale for both tails of a binary mean. For an
#' integrand analytic in a strip, the trapezoid rule converges geometrically
#' in the number of nodes once the integrand is negligible at the ends, and
#' its nodes are nested. The range starts at `U = 10` and is doubled while
#' the end nodes carry `tol` or more of a tail's sum; the step then starts at
#' `0.7 / max(1, tau)` and is halved until no log tail of any draw moves by
#' more than `tol`. The logistic curve has poles at `Im(u) = pi / tau`, so
#' that step is accurate to about `exp(-2 pi^2 / 0.7)`, 6e-13, and one
#' halving usually confirms it. One grid serves every draw, so the
#' draw with the largest `tau` sets its size.
#' @param tau Between-study SD draws.
#' @return The list `.standardize_rows()` returns.
#' @noRd
.between_study_quadrature <- function(object, a, beta, rows, tau,
                                      tol = 1e-9, max_halvings = 10L,
                                      max_widenings = 3L) {
  tails <- c("log", "log_q")
  # Elementwise log(exp(x) + exp(y)), keeping -Inf.
  lse <- function(x, y) {
    m <- pmax(x, y)
    out <- m + log1p(exp(-abs(x - y)))
    out[m == -Inf] <- -Inf
    out
  }
  # The log terms log phi(u) + log p(u) of the nodes `u`, summed per draw.
  sums <- function(u) {
    out <- list(den = -Inf, log = rep(-Inf, length(a)),
                log_q = rep(-Inf, length(a)), ends = NULL)
    for (v in u) {
      m <- .standardize_rows(object, a + tau * v, beta, rows)
      w <- stats::dnorm(v, log = TRUE)
      out$den <- lse(out$den, w)
      for (tl in tails) out[[tl]] <- lse(out[[tl]], w + m[[tl]])
    }
    out
  }
  ratio <- function(acc) lapply(acc[tails], function(l) l - acc$den)
  moved <- function(x, y) {
    d <- abs(unlist(x) - unlist(y))
    max(c(0, d[is.finite(d)]))
  }
  big <- max(c(0, tau[is.finite(tau)]))
  # The share of a tail's sum that its two end nodes carry, on the log scale.
  end_share <- function(u, acc) {
    ends <- sums(range(u))
    max(unlist(lapply(tails, function(tl) {
      d <- ends[[tl]] - acc[[tl]]
      d[is.finite(d)]
    })), -Inf)
  }
  for (widening in 0:max_widenings) {
    half <- 10 * 2^widening
    h <- 0.7 / max(1, big)
    u <- seq(-half, half, by = h)
    acc <- sums(u)
    # A tail cut off at the ends converges only as h^2: widen first.
    if (end_share(u, acc) >= log(tol) && widening < max_widenings) next
    est <- ratio(acc)
    for (i in seq_len(max_halvings)) {
      mids <- u[-length(u)] + h / 2
      more <- sums(mids)
      acc$den <- lse(acc$den, more$den)
      for (tl in tails) acc[[tl]] <- lse(acc[[tl]], more[[tl]])
      u <- sort(c(u, mids))
      h <- h / 2
      new <- ratio(acc)
      step <- moved(new, est)
      est <- new
      if (step < tol) {
        if (end_share(u, acc) >= log(tol)) break
        return(list(mean = exp(est$log), log = est$log, log_q = est$log_q))
      }
    }
    break
  }
  stop(sprintf(paste0(
    "The mean over the between-study distribution did not reach a relative ",
    "accuracy of %g within %d nodes (largest between-study SD of the draws: ",
    "%.3g). Use study_effect = \"typical\" or \"observed\"."
  ), tol, length(u), big), call. = FALSE)
}

#' Standardized means of every unit in every target
#'
#' An intercept of the fit in a study population is read from the program's
#' generated quantities; anything else (a `newdata` target, a treatment of a
#' hierarchical fit) is computed by `.standardize_rows()`. A target with a
#' `row` is that one row of `newdata`, a covariate profile, so its mean is
#' the prediction at the profile. The residuals of a new study are drawn
#' once for every target: the targets are patients of the same new study.
#' @param study_effect `NULL`, `"observed"`, `"typical"`, `"mean"`, `"new"`
#'   (one new study per treatment) or `"new_shared"` (one new study in which
#'   every treatment is given).
#' @param seed The seed of the residuals of a new study.
#' @param eta `TRUE` to add the linear predictor `eta` of a target of one
#'   row, a profile, under a fixed or drawn intercept, so that the link scale
#'   is read exactly (`.link_scale()`). The conditional functions set it.
#' @return A list over targets of lists over units of `.standardize_rows()`
#'   lists.
#' @noRd
.network_means <- function(object, units, targets, newdata,
                           study_effect = NULL, seed = NULL, eta = FALSE) {
  u <- NULL
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    .require_draw_columns(object$draws, "tau[1]", "between-study SD")
    n <- nrow(object$draws)
    k <- if (study_effect == "new") nrow(units) else 1L
    u <- .with_local_seed(seed, matrix(stats::rnorm(n * k), n, k))
    u <- u[, if (k == 1L) rep(1L, nrow(units)) else seq_len(k), drop = FALSE]
    u <- u * object$draws[["tau[1]"]]
  }
  # Profiles are prepared once, not once per profile.
  profiles <- if (!is.null(targets[["row"]])) {
    .conditional_profiles(object, newdata)$X
  }
  lapply(seq_len(nrow(targets)), function(t) {
    pop <- targets$pop[[t]]
    rows <- if (!is.null(profiles)) {
      list(x = profiles[targets$row[[t]], , drop = FALSE], w = 1)
    } else if (is.na(pop) || anyNA(units$mu)) {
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
      m <- .standardize_rows(object, a, beta, rows)
      if (eta && nrow(rows$x) == 1L) {
        m$eta <- as.vector(a + beta %*% t(rows$x))
      }
      m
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

#' A standardized mean on the fitted link scale
#'
#' The link of the mean, `g(m)`: the log odds, probit or complementary
#' log-log of a probability from its two logs, the log of a mean or rate
#' under the log link, the mean itself under the identity link. At one
#' covariate profile and a fixed or drawn intercept this is the linear
#' predictor, which `m$eta` then carries exactly.
#' @param m A `.standardize_rows()` list.
#' @noRd
.link_scale <- function(object, m) {
  if (!is.null(m$eta)) return(m$eta)
  if (object$family == "binomial") {
    return(.binary_link_from_logs(m$log, m$log_q, object$link))
  }
  m$log %||% m$mean
}

#' The type and hierarchical option of a prediction of the second shape
#' @param study_effect,seed The caller's values, or `NULL` when not given.
#' @return A list: `type` and `study_effect` (`NULL` without a hierarchy).
#' @noRd
.prediction_options <- function(object, type, study_effect, seed) {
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
  list(type = type, study_effect = study_effect)
}

#' Means of every unit in every target, as draws and their labels
#'
#' Shared by [predict()] (targets are populations) and
#' [conditional_predict()] (targets are covariate profiles).
#' @param type,study_effect From `.prediction_options()`.
#' @param seed The caller's seed, or `NULL`.
#' @param by The column of the labels that names each target, and the
#'   column of `targets` it is read from: `c(population = "label")` or
#'   `c(profile = "row")`.
#' @param eta As in `.network_means()`.
#' @return A list: `draws` (one column per unit and target) and `labels`.
#' @noRd
.prediction_draws <- function(object, targets, newdata, type, study_effect,
                              seed, by, eta = FALSE) {
  units <- .network_units(object, study_effect)
  means <- .network_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026, eta)
  value <- function(m) if (type == "response") m$mean else .link_scale(object, m)
  j <- rep(seq_len(nrow(units)), nrow(targets))
  t <- rep(seq_len(nrow(targets)), each = nrow(units))
  variable <- sprintf("%s[%s, %s]",
                      get_family_config(object$family)$predict_prefix,
                      units$label[j], targets$label[t])
  draws <- as.data.frame(
    stats::setNames(Map(function(j, t) value(means[[t]][[j]]), j, t),
                    variable),
    check.names = FALSE
  )
  labels <- data.frame(variable = variable, study = units$study[j],
                       treatment = units$treatment[j],
                       stats::setNames(list(targets[[by]][t]), names(by)),
                       stringsAsFactors = FALSE)
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  list(draws = draws, labels = labels)
}

#' predict() for a fit of the second shape
#' @param chosen `FALSE` when the caller gave no `population`.
#' @param study_effect,seed The caller's values, or `NULL` when not given.
#' @noRd
.predict_network <- function(object, population, chosen, type, summary, probs,
                             newdata, study_effect, seed) {
  opts <- .prediction_options(object, type, study_effect, seed)
  targets <- .network_targets(object, population, chosen, newdata)
  out <- .prediction_draws(object, targets, newdata, opts$type,
                           opts$study_effect, seed, c(population = "label"))
  if (!summary) return(out$draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
                      row.names = NULL),
                "mlumr_prediction", ptype = opts$type, family = object$family)
}

#' Pooling weights of the arms of each treatment, normalized within it
#'
#' A treatment with one arm gets weight one whatever is given; one with
#' several needs a weight for each, finite, nonnegative and not all zero.
#' @param units `.network_units()` of arms.
#' @param weights `NULL`, `"n"` (the analyzed patients of each arm), a
#'   numeric vector named by study, or a data frame with columns
#'   `treatment`, `study` and `weight`.
#' @return Numeric, one weight per unit, summing to one within each treatment.
#' @noRd
.pool_weights <- function(units, weights) {
  several <- units$trt %in% units$trt[duplicated(units$trt)]
  arms <- function(i) paste(units$label[i], collapse = ", ")
  forms <- paste0("\"n\" (the patients of each arm), numbers named by study, ",
                  "or a data frame with columns `treatment`, `study` and ",
                  "`weight`")
  if (is.null(weights)) {
    if (any(several)) {
      stop(sprintf(paste0("Pooling the arms of a treatment needs `weights`: ",
                          "%s. No weights are chosen for you. Arms to pool: ",
                          "%s."), forms, arms(several)), call. = FALSE)
    }
    return(rep(1, nrow(units)))
  }
  if (identical(weights, "n")) {
    w <- units$n
    if (anyNA(w[several])) {
      stop(sprintf(paste0("The number of patients of %s is not known, so ",
                          "`weights = \"n\"` cannot pool it; give the weights ",
                          "as numbers."), arms(several & is.na(w))),
           call. = FALSE)
    }
  } else if (is.data.frame(weights)) {
    if (!all(c("treatment", "study", "weight") %in% names(weights))) {
      stop("A data frame of `weights` needs the columns `treatment`, ",
           "`study` and `weight`.", call. = FALSE)
    }
    if (!is.numeric(weights$weight)) {
      stop(sprintf(paste0("The `weight` column of `weights` must be numeric, ",
                          "not %s: a factor would be read as its level ",
                          "codes."), class(weights$weight)[[1L]]),
           call. = FALSE)
    }
    key <- paste(weights$treatment, weights$study, sep = "\r")
    unit_key <- paste(units$treatment, units$study, sep = "\r")
    if (anyDuplicated(key)) {
      stop("`weights` names an arm twice.", call. = FALSE)
    }
    if (!all(key %in% unit_key)) {
      bad <- !key %in% unit_key
      stop(sprintf("`weights` names arms this fit does not have: %s.",
                   paste(sprintf("%s (%s)", weights$study[bad],
                                 weights$treatment[bad]), collapse = ", ")),
           call. = FALSE)
    }
    w <- as.numeric(weights$weight)[match(unit_key, key)]
  } else if (is.numeric(weights) && !is.null(names(weights))) {
    if (anyDuplicated(names(weights)) || any(!nzchar(names(weights)))) {
      stop("`weights` must name each study once.", call. = FALSE)
    }
    unknown <- setdiff(names(weights), units$study)
    if (length(unknown)) {
      stop(sprintf("`weights` names studies this fit does not have: %s.",
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    w <- unname(as.numeric(weights)[match(units$study, names(weights))])
  } else {
    stop(sprintf("`weights` must be %s.", forms), call. = FALSE)
  }
  w[!several] <- 1
  if (anyNA(w)) {
    stop(sprintf("`weights` gives no weight for %s.", arms(is.na(w))),
         call. = FALSE)
  }
  if (any(!is.finite(w) | w < 0)) {
    stop("`weights` must be finite and nonnegative.", call. = FALSE)
  }
  top <- stats::ave(w, units$trt, FUN = max)
  if (any(top <= 0)) {
    stop(sprintf("The weights of %s are all zero.",
                 paste(unique(units$treatment[top <= 0]), collapse = ", ")),
         call. = FALSE)
  }
  # Scaled by the largest first: a sum of very large weights overflows.
  w <- w / top
  w / stats::ave(w, units$trt, FUN = sum)
}

#' A standardized mean on the scale an effect is averaged on
#'
#' `link_effect` reads the mean on the fitted link, which
#' [conditional_effects()] adds to each mean as `link` (`.link_scale()`).
#' @noRd
.effect_scale <- function(m, effect) {
  switch(effect, lor = m$log - m$log_q, rr = m$log, link_effect = m$link,
         m$mean)
}

#' Is a weighted score on an effect's scale kept as a log?
#'
#' A difference of means whose logs are kept (`rd`; `md` and the `smd` it
#' divides under the log link) is formed from logs, so the score of such a
#' set is the log of its weighted mean.
#' @param m A list of `.standardize_rows()` lists.
#' @noRd
.score_on_log <- function(m, effect) {
  effect %in% c("rd", "md", "smd") && !is.null(m[[1L]]$log)
}

#' Weighted score of a set of units on an effect's scale, per draw
#'
#' `sum_j w_j h(m_j)`, the weights summing to one; under `.score_on_log()`
#' the log of `sum_j w_j m_j`, kept as a log by `.log_wmean_exp_rows()` so a
#' mean too large to represent still has a finite score. An arm of weight
#' zero is left out, whatever its mean. The contrasts of
#' `marginal_effects()` and the ranks of `posterior_ranks()` are formed from
#' this score.
#' @param m A list of `.standardize_rows()` lists, one per unit.
#' @param w Their weights.
#' @noRd
.network_score <- function(m, w, effect) {
  m <- m[w > 0]
  w <- w[w > 0]
  if (.score_on_log(m, effect)) {
    if (length(m) == 1L) return(m[[1L]]$log)
    n <- length(m[[1L]]$log)
    l <- matrix(vapply(m, `[[`, numeric(n), "log"), nrow = n)
    return(.log_wmean_exp_rows(l, w))
  }
  Reduce(`+`, Map(function(mj, wj) wj * .effect_scale(mj, effect), m, w))
}

#' Contrast of two weighted sets of units on an effect's scale, per draw
#'
#' `sum_j a_j h(m_j) - sum_l b_l h(m_l)`, each set's weights summing to one
#' (one unit with weight one for a contrast of two arms). A difference of
#' means whose logs are kept is formed from the logs of the two weighted
#' means by `.exp_difference_logs()`, as for a two-treatment fit, so two
#' means too large to represent still have a finite difference.
#' @param ma,mb Lists of `.standardize_rows()` lists, one per unit.
#' @param wa,wb Their weights.
#' @noRd
.network_contrast <- function(ma, mb, wa, wb, effect) {
  a <- .network_score(ma, wa, effect)
  b <- .network_score(mb, wb, effect)
  if (.score_on_log(ma, effect)) return(.exp_difference_logs(a, b))
  a - b
}

#' Standardized mean difference of a pair of units in one target
#'
#' The mean difference over the residual SD, or over the outcome SD the
#' model implies in the target pooled over the two units, as
#' `.smd_from_md()` forms it for a two-treatment fit.
#' @param logs Under the log link, the two units' log means (see
#'   `.smd_scaled_md()`).
#' @noRd
.network_smd <- function(object, md, unit_a, unit_b, rows, standardize_by,
                         logs = NULL) {
  .require_draw_columns(object$draws, "sigma", "standardized mean difference")
  sigma <- object$draws$sigma
  if (identical(standardize_by, "residual")) return(md / sigma)
  params <- list(is_relaxed = TRUE,
                 mu_index = .unit_intercept(object, unit_a),
                 mu_comparator = .unit_intercept(object, unit_b),
                 beta_index = .group_slopes(object, unit_a$group),
                 beta_comparator = .group_slopes(object, unit_b$group))
  sds <- .smd_outcome_sd(params, rows$x, rows$w, object$link,
                         list(index = sigma, comparator = sigma))
  md <- .smd_scaled_md(md, sds$log_scale, logs)
  md / .smd_hypot(sds$index, sds$comparator)
}

#' The hierarchical option and the pooling of a contrast of the second shape
#'
#' @param study_effect The caller's value, or `NULL` when not given.
#' @param predictor The function that offers a new study, for the message.
#' @return A list: `study_effect` (`NULL` without a hierarchy) and `pooled`.
#' @noRd
.contrast_options <- function(object, study_effect, pool, weights, predictor) {
  if (isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("A new study is a prediction: use ", predictor, "(study_effect = \"",
         study_effect, "\").", call. = FALSE)
  }
  study_effect <- .resolve_study_effect(object, study_effect,
                                        c("typical", "mean", "observed"))
  pool <- .validate_choice(pool, c("none", "treatment"), "pool")
  if (pool == "none" && !is.null(weights)) {
    stop("`weights` apply with pool = \"treatment\".", call. = FALSE)
  }
  list(study_effect = study_effect, pooled = pool == "treatment")
}

#' Units of a contrast of the second shape and their pooling weights
#'
#' @return A list: `units` (`.network_units()`), `w` (`.pool_weights()`, or
#'   `NULL` unpooled) and `table` (the weights by treatment and study, or
#'   `NULL`).
#' @noRd
.contrast_units <- function(object, study_effect, pooled, weights) {
  units <- .network_units(object, study_effect)
  if (!pooled) return(list(units = units, w = NULL, table = NULL))
  if (anyNA(units$study)) {
    stop("`pool` pools the arms of each treatment's studies, but these ",
         "estimands have one value per treatment already.", call. = FALSE)
  }
  w <- .pool_weights(units, weights)
  list(units = units, w = w,
       table = data.frame(treatment = units$treatment, study = units$study,
                          weight = w, stringsAsFactors = FALSE))
}

#' Contrasts of every pair of treatments in every target, per draw
#'
#' For each effect, target and pair of treatments (the earlier in the data
#' against the later, `h(A) - h(B)` on the effect's scale `h`), one contrast
#' per pair of their units, or with weights the contrast of the weighted
#' scores `sum_j a_j h(mu_j) - sum_l b_l h(mu_l)`, which equals the
#' pair-weighted average of the unit contrasts with weights `a_j b_l`.
#' Shared by [marginal_effects()] (targets are populations) and
#' [conditional_effects()] (targets are covariate profiles).
#' @param means `.network_means()` of `units` in `targets`.
#' @param w Pooling weights, or `NULL` for one contrast per pair of units.
#' @param by As in `.prediction_draws()`.
#' @param finish `function(eff, t, ia, ib, diff)`: the reported value of a
#'   difference `diff` on the effect's scale in target `t`, between the units
#'   `ia` and `ib` (one each unpooled; every unit of each treatment pooled).
#' @return A list: `draws` (one column per contrast) and `labels`.
#' @noRd
.contrast_draws <- function(object, units, targets, means, effects, w,
                            study_effect, by, finish) {
  pooled <- !is.null(w)
  pairs <- utils::combn(seq_len(nrow(object$data$treatments)), 2L)
  averaged_on <- c(lor = "log odds", rd = "probability",
                   rr = if (object$family == "binomial") "log probability" else
                     "log rate",
                   md = "mean", smd = "mean",
                   link_effect = if (identical(object$link, "logit")) {
                     "log odds"
                   } else {
                     paste(object$link, "of the probability")
                   })

  cells <- list()
  for (eff in effects) {
    for (t in seq_len(nrow(targets))) {
      diff_of <- function(ia, ib, wa, wb) {
        .network_contrast(means[[t]][ia], means[[t]][ib], wa, wb, eff)
      }
      for (p in seq_len(ncol(pairs))) {
        ia <- which(units$trt == pairs[1L, p])
        ib <- which(units$trt == pairs[2L, p])
        if (pooled) {
          pair <- list(list(a = ia, b = ib,
                            diff = diff_of(ia, ib, w[ia], w[ib])))
        } else {
          grid <- expand.grid(b = ib, a = ia)
          pair <- Map(function(a, b) {
            list(a = a, b = b, diff = diff_of(a, b, 1, 1))
          }, grid$a, grid$b)
        }
        for (cell in pair) {
          value <- finish(eff, t, cell$a, cell$b, cell$diff)
          ua <- cell$a[[1L]]
          ub <- cell$b[[1L]]
          a <- if (pooled) units$treatment[[ua]] else units$label[[ua]]
          b <- if (pooled) units$treatment[[ub]] else units$label[[ub]]
          contrast <- sprintf("%s vs %s", a, b)
          cells[[length(cells) + 1L]] <- list(
            value = value,
            label = data.frame(
              variable = sprintf("%s[%s, %s]", eff, contrast,
                                 targets$label[[t]]),
              effect = toupper(eff),
              treatment_a = units$treatment[[ua]],
              study_a = if (pooled) NA_character_ else units$study[[ua]],
              treatment_b = units$treatment[[ub]],
              study_b = if (pooled) NA_character_ else units$study[[ub]],
              contrast = contrast,
              stats::setNames(list(targets[[by]][[t]]), names(by)),
              stringsAsFactors = FALSE
            )
          )
        }
      }
    }
  }
  labels <- do.call(rbind, lapply(cells, `[[`, "label"))
  if (pooled) labels$averaged_on <- unname(averaged_on[tolower(labels$effect)])
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  draws <- as.data.frame(stats::setNames(lapply(cells, `[[`, "value"),
                                         labels$variable),
                         check.names = FALSE)
  list(draws = draws, labels = labels)
}

#' marginal_effects() for a fit of the second shape
#'
#' The contrasts of `.contrast_draws()` in each target population; a ratio
#' is `exp` of its difference of logs, and an SMD divides its mean
#' difference by `.network_smd()`.
#' @noRd
.marginal_effects_network <- function(object, population, chosen, effect,
                                      summary, probs, newdata, standardize_by,
                                      pool, weights, study_effect) {
  family <- object$family
  cfg <- get_family_config(family)
  valid <- c("all", cfg$effect_measures)
  if (!effect %in% valid) {
    stop(sprintf("For %s family, `effect` must be one of: %s", family,
                 paste(valid, collapse = ", ")), call. = FALSE)
  }
  opts <- .contrast_options(object, study_effect, pool, weights, "predict")
  study_effect <- opts$study_effect
  smd_sd <- effect == "smd" && standardize_by == "pooled"
  if (smd_sd && identical(study_effect, "mean")) {
    stop("The outcome SD over the between-study distribution is not formed, ",
         "so an SMD of the mean over studies takes ",
         "standardize_by = \"residual\".", call. = FALSE)
  }
  targets <- .network_targets(object, population, chosen, newdata)
  set <- .contrast_units(object, study_effect, opts$pooled, weights)
  units <- set$units
  means <- .network_means(object, units, targets, newdata, study_effect)
  effects <- if (effect == "all") setdiff(cfg$effect_measures, "smd") else effect
  rows <- if (effect == "smd") {
    lapply(targets$pop, function(p) .target_rows(object, p, newdata))
  }
  finish <- function(eff, t, ia, ib, diff) {
    if (eff == "rr") return(exp(diff))
    if (eff != "smd") return(diff)
    if (smd_sd && opts$pooled && identical(object$link, "log") &&
          (length(ia) > 1L || length(ib) > 1L)) {
      stop("A pooled SMD needs one divisor for every pair of arms it ",
           "pools, but under the log link the outcome SD of an arm ",
           "depends on its intercept. Use standardize_by = ",
           "\"residual\", effect = \"md\", or pool = \"none\".",
           call. = FALSE)
    }
    a <- ia[[1L]]
    b <- ib[[1L]]
    .network_smd(object, diff, units[a, ], units[b, ], rows[[t]],
                 standardize_by, logs = list(means[[t]][[a]]$log,
                                             means[[t]][[b]]$log))
  }
  out <- .contrast_draws(object, units, targets, means, effects, set$w,
                         study_effect, c(population = "label"), finish)
  draws <- out$draws
  smd_by <- if (effect == "smd") standardize_by
  attr(draws, "standardize_by") <- smd_by
  attr(draws, "weights") <- set$table
  if (!summary) return(draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(draws, probs),
                      row.names = NULL),
                "mlumr_marginal_effects", family = family,
                standardize_by = smd_by, weights = set$table)
}

#' Print marginal effects, with the pooling weights when there are any
#'
#' The table prints as a data frame; contrasts pooled over the arms of each
#' treatment are followed by the normalized weights they used.
#' @param x A `marginal_effects()` result.
#' @param ... Passed to the data frame method.
#' @return `x`, invisibly.
#' @method print mlumr_marginal_effects
#' @export
#' @noRd
print.mlumr_marginal_effects <- function(x, ...) {
  NextMethod()
  w <- attr(x, "weights")
  if (!is.null(w)) {
    cat("\nPooling weights, normalized within each treatment:\n")
    print(w, row.names = FALSE)
  }
  .print_calibration(x)
  invisible(x)
}
