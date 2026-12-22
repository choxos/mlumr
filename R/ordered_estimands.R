# Estimands of ordered fits: category and exceedance probabilities of each
# intercept (or treatment) standardized to a target, their contrasts per cut
# and per category, the conditional link scale shift, and the scalar a rank
# reads. The units, targets, pooling weights and the hierarchical options are
# those of the other families (network_estimands.R); an estimand at cut k is
# the binary estimand of the dichotomy "at least category k + 1", so the
# contrasts are formed by the binary machinery cut by cut.
#
# A unit's standardized category probabilities are formed as the program
# forms them: the log probability of each category at every row of the
# target, averaged over the rows on the log scale, and the tails rebuilt as
# log sums of the masses. So the exceedances are non-increasing across cuts
# and the categories are nonnegative and sum to one, in every draw.

#' Log of the sum of the exponentials of the columns, per row
#'
#' One column is returned as it is, so two categories give the binary tails
#' exactly; a row whose terms are all `-Inf` gives `-Inf`.
#' @param m Matrix, draws by terms.
#' @noRd
.ordered_lse_cols <- function(m) {
  m <- as.matrix(m)
  if (ncol(m) == 1L) return(m[, 1L])
  top <- apply(m, 1L, max)
  shift <- ifelse(is.finite(top), top, 0)
  out <- shift + log(rowSums(exp(m - shift)))
  out[is.infinite(top) & top < 0] <- -Inf
  out
}

#' A unit's ordered estimands from its log category probabilities
#' @param log_mass Matrix, draws by categories.
#' @return A list: `log_mass`, `log_exceed` (`log P(Y > k)`) and `log_below`
#'   (`log P(Y <= k)`), each draws by cuts for the tails.
#' @noRd
.ordered_m <- function(log_mass) {
  log_mass <- as.matrix(log_mass)
  n_cat <- ncol(log_mass)
  k <- seq_len(n_cat - 1L)
  shape <- function(v) matrix(v, nrow = nrow(log_mass))
  list(
    log_mass = log_mass,
    log_exceed = shape(vapply(k, function(i) {
      .ordered_lse_cols(log_mass[, (i + 1L):n_cat, drop = FALSE])
    }, numeric(nrow(log_mass)))),
    log_below = shape(vapply(k, function(i) {
      .ordered_lse_cols(log_mass[, seq_len(i), drop = FALSE])
    }, numeric(nrow(log_mass))))
  )
}

#' The cut point set a treatment reads
#' @noRd
.ordered_unit_set <- function(object, trt) {
  if (identical(object$cutpoints, "treatment")) trt else 1L
}

#' Cut point draws of one set
#' @return A list: `gap` (draws by `C - 2`) and `cut` (draws by `C - 1`,
#'   the first column 0), the cut points as the program forms them.
#' @noRd
.ordered_cut_draws <- function(object, set) {
  n_cat <- length(object$categories)
  n <- nrow(object$draws)
  if (n_cat < 3L) {
    return(list(gap = matrix(0, n, 0L), cut = matrix(0, n, 1L)))
  }
  cols <- sprintf("cut_gap[%d,%d]", set, seq_len(n_cat - 2L))
  .require_draw_columns(object$draws, cols, "cut point")
  gap <- as.matrix(object$draws[cols])
  dimnames(gap) <- NULL
  list(gap = gap, cut = cbind(0, .ordered_row_cumsum(gap)))
}

#' Log category probabilities at every draw and row
#'
#' Category 1 is `log(1 - F(eta - c_1))` and category C `log F(eta -
#' c_(C-1))`, by the binary family's log probabilities; an interior
#' category `j` is the interval `log(F(eta - c_(j-1)) - F(eta - c_j))` of
#' R/ordered.R, from the gap between its cut points.
#' @param eta Linear predictors, draws by rows.
#' @param cuts `.ordered_cut_draws()`.
#' @return A list of C matrices like `eta`.
#' @noRd
.ordered_log_masses <- function(eta, cuts, link) {
  cut <- cuts$cut
  n_cat <- ncol(cut) + 1L
  shape <- function(v) matrix(v, nrow = nrow(eta))
  out <- vector("list", n_cat)
  out[[1L]] <- shape(.binary_log_probs(as.vector(eta - cut[, 1L]),
                                       link)$nonevent)
  out[[n_cat]] <- shape(.binary_log_probs(as.vector(eta - cut[, n_cat - 1L]),
                                          link)$event)
  for (j in seq_len(n_cat)[-c(1L, n_cat)]) {
    out[[j]] <- shape(.ordered_log_interval(
      as.vector(eta - cut[, j - 1L]), rep(cuts$gap[, j - 1L], ncol(eta)), link
    ))
  }
  out
}

#' The ordered estimands of category masses averaged over a target's rows
#'
#' A matrix of draws by categories also at one draw, where `vapply()` drops
#' the dimension.
#' @param masses One matrix of log masses, draws by rows, per category.
#' @noRd
.ordered_mean_masses <- function(masses, w) {
  m <- vapply(masses, .log_wmean_exp_rows, numeric(nrow(masses[[1L]])), w = w)
  .ordered_m(matrix(m, ncol = length(masses)))
}

#' Standardized ordered estimands of one intercept over a target's rows
#'
#' The R mirror of the program's `log_mass_pop`, `log_exceed_pop` and
#' `log_below_pop`: each category's log probability averaged over the rows
#' with their weights, then the tails.
#' @param a Intercept draws.
#' @param beta Slope draws, draws by covariates.
#' @param rows `.target_rows()`.
#' @param cuts `.ordered_cut_draws()` of the unit's set.
#' @noRd
.ordered_standardize_draws <- function(object, a, beta, rows, cuts) {
  eta <- a + beta %*% t(rows$x)
  masses <- .ordered_log_masses(eta, cuts, object$link)
  .ordered_mean_masses(masses, rows$w)
}

#' The program's ordered estimands of an intercept in a study population
#' @noRd
.ordered_program_means <- function(object, mu, pop) {
  n_cat <- length(object$categories)
  read <- function(stem, n) {
    cols <- sprintf("%s[%d,%d,%d]", stem, mu, pop, seq_len(n))
    .require_draw_columns(object$draws, cols, "prediction")
    m <- as.matrix(object$draws[cols])
    dimnames(m) <- NULL
    m
  }
  list(log_mass = read("log_mass_pop", n_cat),
       log_exceed = read("log_exceed_pop", n_cat - 1L),
       log_below = read("log_below_pop", n_cat - 1L))
}

#' Ordered estimands averaged over the between-study distribution
#'
#' Within each draw, the mean over `u ~ N(0, 1)` of the category
#' probabilities at `a + tau u`, row by row, before the rows are averaged.
#' Under the probit link in closed form: the model at `a / s`, `beta / s`
#' and cut points `c / s`, `s = sqrt(1 + tau^2)`. Under the logit and
#' cloglog links each exceedance is averaged by the binary family's rule
#' (`.between_study_log_probs()`), whose nodes depend on `tau` only and so
#' are shared by every cut; where its refinement of a small tail moves an
#' exceedance above the one before it, by less than the rule's error, the
#' exceedances are put back in order before the categories are formed as
#' their differences.
#' @noRd
.ordered_between_study_mean <- function(object, a, beta, rows, cuts) {
  .require_draw_columns(object$draws, "tau[1]", "between-study SD")
  tau <- object$draws[["tau[1]"]]
  link <- object$link
  if (identical(link, "probit")) {
    s <- sqrt(1 + tau^2)
    return(.ordered_standardize_draws(
      object, a / s, beta / s, rows,
      list(gap = cuts$gap / s, cut = cuts$cut / s)
    ))
  }
  eta <- a + beta %*% t(rows$x)
  n_cut <- ncol(cuts$cut)
  lp <- lapply(seq_len(n_cut), function(k) {
    .between_study_log_probs(eta - cuts$cut[, k], tau, link)
  })
  le <- lapply(lp, `[[`, "log_p")
  lb <- lapply(lp, `[[`, "log_q")
  for (k in seq_len(n_cut)[-1L]) {
    le[[k]] <- pmin(le[[k]], le[[k - 1L]])
    lb[[k]] <- pmax(lb[[k]], lb[[k - 1L]])
  }
  n_cat <- n_cut + 1L
  masses <- vector("list", n_cat)
  masses[[1L]] <- lb[[1L]]
  masses[[n_cat]] <- le[[n_cut]]
  for (j in seq_len(n_cat)[-c(1L, n_cat)]) {
    upper <- le[[j - 1L]]
    # The difference of the smaller tails keeps the digits.
    # Both forms are evaluated; the one not chosen can be NaN where its
    # tails are both zero.
    from_exceed <- suppressWarnings(upper + .ordered_log1mexp(upper - le[[j]]))
    from_below <- suppressWarnings(lb[[j]] +
                                     .ordered_log1mexp(lb[[j]] - lb[[j - 1L]]))
    v <- ifelse(upper <= log(0.5), from_exceed, from_below)
    v[is.nan(v)] <- -Inf
    masses[[j]] <- v
  }
  .ordered_mean_masses(masses, rows$w)
}

#' Ordered estimands of every unit in every target
#'
#' The ordered counterpart of `.network_means()`, with the same units,
#' targets, hierarchical options and residuals of a new study (one residual
#' per draw and treatment, shared by every cut).
#' @param eta `TRUE` to add, at a target of one row and a fixed or drawn
#'   intercept, the linear predictor `eta` and the cut points `cut` of the
#'   unit's set, so the link scale is read exactly at each cut.
#' @return A list over targets of lists over units of `.ordered_m()` lists.
#' @noRd
.ordered_means <- function(object, units, targets, newdata,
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
        return(.ordered_program_means(object, unit$mu, pop))
      }
      a <- .unit_intercept(object, unit)
      beta <- .group_slopes(object, unit$group)
      cuts <- .ordered_cut_draws(object, .ordered_unit_set(object, unit$trt))
      if (identical(study_effect, "mean")) {
        return(.ordered_between_study_mean(object, a, beta, rows, cuts))
      }
      if (!is.null(u)) a <- a + u[, j]
      m <- .ordered_standardize_draws(object, a, beta, rows, cuts)
      if (eta && nrow(rows$x) == 1L) {
        m$eta <- as.vector(a + beta %*% t(rows$x))
        m$cut <- cuts$cut
      }
      m
    })
  })
}

#' The rows of an ordered estimand: one per effect and cut, category or
#' neither
#'
#' @param effects Effect names: per cut (`lor`, `rd`, `rr`, `link_effect`
#'   at a cut), per category (`rd_category`, `response`), or one value
#'   (`shift`, the conditional link scale effect of shared cut points;
#'   `score`, the mean score).
#' @param per_cut,per_category,single Which effects take which index.
#' @return A data frame: `key`, `effect`, `kind` (`"cut"`, `"category"` or
#'   `"single"`), `at`, `cut`, `category` and `suffix` (the label added to
#'   a variable name, `NA` for none).
#' @noRd
.ordered_index <- function(categories, effects, per_cut = character(),
                           per_category = character(), single = character()) {
  cuts <- .ordered_cut_labels(categories)
  parts <- lapply(effects, function(e) {
    if (e %in% per_cut) {
      k <- seq_along(cuts)
      data.frame(effect = e, kind = "cut", at = k, cut = cuts[k],
                 category = NA_character_, stringsAsFactors = FALSE)
    } else if (e %in% per_category) {
      j <- seq_along(categories)
      data.frame(effect = e, kind = "category", at = j, cut = NA_character_,
                 category = categories[j], stringsAsFactors = FALSE)
    } else if (e %in% single) {
      data.frame(effect = e, kind = "single", at = NA_integer_,
                 cut = NA_character_, category = NA_character_,
                 stringsAsFactors = FALSE)
    } else {
      stop("Internal error: no index for effect ", e, ".", call. = FALSE)
    }
  })
  out <- do.call(rbind, parts)
  out$key <- ifelse(is.na(out$at), out$effect,
                    paste0(out$effect, ":", out$at))
  out$suffix <- ifelse(out$kind == "cut", out$cut,
                       ifelse(out$kind == "category", out$category,
                              NA_character_))
  out
}

#' One unit's estimand at one row of the index, as the binary machinery
#' reads it
#'
#' At a cut, the exceedance as an event probability (`mean`, `log`,
#' `log_q`) and its link (`link`: exactly `eta - c_k` at a profile of a
#' fixed or drawn intercept, else the link of the exceedance); at a category,
#' its probability (`mean`, `log`); the shift, the linear predictor
#' (`link`); the score, `mean`.
#' @noRd
.ordered_key_m <- function(m, kind, at, link, scores = NULL,
                           with_link = FALSE) {
  if (kind == "cut") {
    le <- m$log_exceed[, at]
    lb <- m$log_below[, at]
    lnk <- if (!with_link) {
      NULL
    } else if (!is.null(m$eta)) {
      m$eta - m$cut[, at]
    } else {
      .binary_link_from_logs(le, lb, link)
    }
    return(list(mean = exp(le), log = le, log_q = lb, link = lnk))
  }
  if (kind == "category") {
    lm <- m$log_mass[, at]
    return(list(mean = exp(lm), log = lm))
  }
  if (!is.null(scores)) {
    return(list(mean = as.vector(exp(m$log_mass) %*% scores)))
  }
  list(link = m$eta)
}

#' Check the scores of the categories
#' @return The scores as a numeric vector in category order, or `NULL`.
#' @noRd
.ordered_scores <- function(scores, categories) {
  if (is.null(scores)) return(NULL)
  n_cat <- length(categories)
  if (!is.numeric(scores) || length(scores) != n_cat ||
        any(!is.finite(scores))) {
    stop(sprintf(paste0(
      "`scores` must give one finite number per category, %d in all, in ",
      "the order of the categories (%s)."
    ), n_cat, paste(categories, collapse = " < ")), call. = FALSE)
  }
  if (!is.null(names(scores))) {
    if (!setequal(names(scores), categories) || anyDuplicated(names(scores))) {
      stop("A named `scores` must name each category once: ",
           paste(categories, collapse = ", "), ".", call. = FALSE)
    }
    scores <- scores[categories]
  }
  unname(as.numeric(scores))
}

#' Refuse a calibration to an external baseline for an ordered fit
#' @noRd
.refuse_ordered_baseline <- function(what) {
  stop(sprintf(paste0(
    "%s() does not calibrate fits of ordered categorical outcomes to a ",
    "baseline: an external baseline of an ordered outcome is a distribution ",
    "over the categories, and calibrating one intercept can match one ",
    "exceedance but not the others, so the calibrated estimands would ",
    "depend on which cut was matched. Leave out `baseline`, `baseline_trt` ",
    "and `baseline_type`."
  ), what), call. = FALSE)
}

#' Draws and labels of an ordered estimand of every unit in every target
#'
#' Shared by [predict()] (targets are populations) and
#' [conditional_predict()] (targets are profiles).
#' @param type `"response"` (category probabilities), `"cumulative"`
#'   (exceedance at each cut), `"link"` (the link of the exceedance at each
#'   cut) or `"score"` (the mean score).
#' @noRd
.ordered_prediction_draws <- function(object, targets, newdata, type,
                                      study_effect, seed, by, eta = FALSE,
                                      scores = NULL) {
  units <- .network_units(object, study_effect)
  means <- .ordered_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026, eta)
  index <- switch(type,
    response = .ordered_index(object$categories, "response",
                              per_category = "response"),
    score = .ordered_index(object$categories, "score", single = "score"),
    .ordered_index(object$categories, type, per_cut = type)
  )
  cells <- list()
  for (i in seq_len(nrow(index))) {
    for (t in seq_len(nrow(targets))) {
      for (j in seq_len(nrow(units))) {
        km <- .ordered_key_m(means[[t]][[j]], index$kind[[i]], index$at[[i]],
                             object$link, scores, with_link = type == "link")
        value <- if (type == "link") km$link else km$mean
        inner <- sprintf("%s, %s", units$label[[j]], targets$label[[t]])
        if (!is.na(index$suffix[[i]])) {
          inner <- sprintf("%s, %s", inner, index$suffix[[i]])
        }
        cells[[length(cells) + 1L]] <- list(
          value = value,
          label = data.frame(
            variable = sprintf("%s[%s]", if (type == "score") "score" else "p",
                               inner),
            study = units$study[[j]], treatment = units$treatment[[j]],
            stats::setNames(list(targets[[by]][[t]]), names(by)),
            cut = index$cut[[i]], category = index$category[[i]],
            stringsAsFactors = FALSE
          )
        )
      }
    }
  }
  labels <- do.call(rbind, lapply(cells, `[[`, "label"))
  if (!is.null(study_effect)) labels$study_effect <- study_effect
  draws <- as.data.frame(stats::setNames(lapply(cells, `[[`, "value"),
                                         labels$variable),
                         check.names = FALSE)
  list(draws = draws, labels = labels)
}

#' The type of an ordered prediction
#' @noRd
.ordered_prediction_type <- function(type, scores) {
  type <- .validate_choice(type %||% "response",
                           c("response", "cumulative", "link", "score"),
                           "type")
  if (type == "score" && is.null(scores)) {
    stop("type = \"score\" is the mean of scores given to the categories, ",
         "and no scores are assumed: give `scores`, one number per ",
         "category.", call. = FALSE)
  }
  if (type != "score" && !is.null(scores)) {
    stop("`scores` apply to type = \"score\".", call. = FALSE)
  }
  type
}

#' predict() for an ordered fit
#' @noRd
.predict_ordered <- function(object, population, chosen, type, summary, probs,
                             newdata, study_effect, seed, scores) {
  scores <- .ordered_scores(scores, object$categories)
  type <- .ordered_prediction_type(type, scores)
  opts <- .prediction_options(object, NULL, study_effect, seed)
  targets <- .network_targets(object, population, chosen, newdata)
  out <- .ordered_prediction_draws(object, targets, newdata, type,
                                   opts$study_effect, seed,
                                   c(population = "label"), scores = scores)
  if (!summary) return(out$draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
                      row.names = NULL),
                "mlumr_prediction", ptype = type, family = object$family,
                scores = scores)
}

#' conditional_predict() for an ordered fit
#' @noRd
.conditional_predict_ordered <- function(object, newdata, type, summary,
                                         probs, study_effect, seed) {
  type <- .ordered_prediction_type(type, NULL)
  opts <- .prediction_options(object, NULL, study_effect, seed)
  out <- .ordered_prediction_draws(object, .profile_targets(object, newdata),
                                   newdata, type, opts$study_effect, seed,
                                   c(profile = "row"), eta = TRUE)
  if (!summary) return(out$draws)
  cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
        row.names = NULL)
}

#' The scale a pooled ordered contrast is averaged on
#'
#' The strings of the benchmarks' tables.
#' @noRd
.ordered_averaged_on <- c(lor = "log odds", rd = "probability",
                          rr = "log probability", rd_category = "probability",
                          link_effect = "link scale", md_score = "mean")

#' Contrasts of an ordered estimand, one block per row of the index
#'
#' Each block is `.contrast_draws()` of the binary readers on the units'
#' estimands at that cut or category; the variable gains the index's
#' suffix, and the table the `cut` and `category` columns, as the
#' benchmarks name them.
#' @param finish As in `.contrast_draws()`.
#' @noRd
.ordered_contrasts <- function(object, units, targets, means, index, w,
                               study_effect, by, finish, scores = NULL) {
  blocks <- lapply(seq_len(nrow(index)), function(i) {
    eff <- index$effect[[i]]
    km <- lapply(means, lapply, .ordered_key_m, kind = index$kind[[i]],
                 at = index$at[[i]], link = object$link, scores = scores,
                 with_link = eff == "link_effect")
    scale <- switch(eff, shift = "link_effect", md_score = "md", eff)
    out <- .contrast_draws(object, units, targets, km, scale, w,
                           study_effect, by, finish)
    lab <- out$labels
    lab$effect <- toupper(switch(eff, shift = "link_effect", eff))
    stem <- tolower(lab$effect)
    inner <- sub("^[^[]*\\[(.*)\\]$", "\\1", lab$variable)
    if (!is.na(index$suffix[[i]])) {
      inner <- sprintf("%s, %s", inner, index$suffix[[i]])
    }
    lab$variable <- sprintf("%s[%s]", stem, inner)
    names(out$draws) <- lab$variable
    keep <- setdiff(names(lab), c("averaged_on", "study_effect"))
    lab <- cbind(lab[keep], cut = index$cut[[i]],
                 category = index$category[[i]], stringsAsFactors = FALSE)
    if (!is.null(w)) lab$averaged_on <- unname(.ordered_averaged_on[stem])
    if (!is.null(study_effect)) lab$study_effect <- study_effect
    list(draws = out$draws, labels = lab)
  })
  list(draws = do.call(cbind, lapply(blocks, `[[`, "draws")),
       labels = do.call(rbind, lapply(blocks, `[[`, "labels")))
}

#' The effects of marginal_effects() for an ordered fit
#' @noRd
.ordered_marginal_choices <- c("lor", "rd", "rr", "rd_category", "md_score")

#' marginal_effects() for an ordered fit
#' @noRd
.marginal_effects_ordered <- function(object, population, chosen, effect,
                                      summary, probs, newdata, pool, weights,
                                      study_effect, scores) {
  scores <- .ordered_scores(scores, object$categories)
  if (identical(effect, "link_effect")) {
    stop("The link scale shift is a conditional effect of an ordered fit: ",
         "standardized to a population, the exceedances of two treatments ",
         "differ on the link scale by a different amount at each cut ",
         "(odds ratios are not collapsible). Use conditional_effects(effect ",
         "= \"link_effect\") for the shift at a covariate profile, or ",
         "effect = \"lor\" for the marginal log odds ratio at each cut.",
         call. = FALSE)
  }
  valid <- c("all", .ordered_marginal_choices)
  if (!effect %in% valid) {
    stop(sprintf("For ordered family, `effect` must be one of: %s",
                 paste(valid, collapse = ", ")), call. = FALSE)
  }
  if (effect == "md_score" && is.null(scores)) {
    stop("effect = \"md_score\" is the difference of the mean scores of the ",
         "categories, and no scores are assumed: give `scores`, one number ",
         "per category.", call. = FALSE)
  }
  if (effect != "md_score" && !is.null(scores)) {
    stop("`scores` apply to effect = \"md_score\".", call. = FALSE)
  }
  opts <- .contrast_options(object, study_effect, pool, weights, "predict")
  targets <- .network_targets(object, population, chosen, newdata)
  set <- .contrast_units(object, opts$study_effect, opts$pooled, weights)
  means <- .ordered_means(object, set$units, targets, newdata,
                          opts$study_effect)
  effects <- if (effect == "all") c("lor", "rd", "rr", "rd_category") else
    effect
  index <- .ordered_index(object$categories, effects,
                          per_cut = c("lor", "rd", "rr"),
                          per_category = "rd_category", single = "md_score")
  out <- .ordered_contrasts(object, set$units, targets, means, index, set$w,
                            opts$study_effect, c(population = "label"),
                            function(eff, t, ia, ib, diff) {
                              if (eff == "rr") exp(diff) else diff
                            }, scores)
  draws <- out$draws
  attr(draws, "weights") <- set$table
  if (!summary) return(draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(draws, probs),
                      row.names = NULL),
                "mlumr_marginal_effects", family = object$family,
                weights = set$table, scores = scores)
}

#' conditional_effects() for an ordered fit
#'
#' The link scale shift is one value per contrast and profile when the
#' treatments share their cut points and the intercepts are fixed or drawn
#' (every `study_effect` but `"mean"`): `eta_A(x) - eta_B(x)`, the same at
#' every cut. Otherwise it is reported at each cut, `g(Q_A(k)) - g(Q_B(k))`
#' at the profile.
#' @noRd
.conditional_effects_ordered <- function(object, newdata, effect, summary,
                                         probs, pool, weights, study_effect) {
  valid <- c("all", "link_effect", "rd", "rr", "rd_category")
  if (effect == "lor") {
    if (!identical(object$link, "logit")) {
      stop(sprintf(paste0("'lor' is only valid when link is 'logit'. For ",
                          "link '%s', use 'link_effect' instead."),
                   object$link), call. = FALSE)
    }
    effect <- "link_effect"
  }
  if (!effect %in% valid) {
    stop(sprintf("For ordered family, `effect` must be one of: %s",
                 paste(valid, collapse = ", ")), call. = FALSE)
  }
  opts <- .contrast_options(object, study_effect, pool, weights,
                            "conditional_predict")
  targets <- .profile_targets(object, newdata)
  set <- .contrast_units(object, opts$study_effect, opts$pooled, weights)
  means <- .ordered_means(object, set$units, targets, newdata,
                          opts$study_effect, eta = TRUE)
  effects <- if (effect == "all") setdiff(valid, "all") else effect
  one_shift <- !identical(object$cutpoints, "treatment") &&
    !identical(opts$study_effect, "mean")
  effects[effects == "link_effect" & one_shift] <- "shift"
  index <- .ordered_index(object$categories, effects,
                          per_cut = c("link_effect", "rd", "rr"),
                          per_category = "rd_category", single = "shift")
  out <- .ordered_contrasts(object, set$units, targets, means, index, set$w,
                            opts$study_effect, c(profile = "row"),
                            function(eff, t, ia, ib, diff) {
                              if (eff == "rr") exp(diff) else diff
                            })
  attr(out$draws, "weights") <- set$table
  if (!summary) return(out$draws)
  .mlumr_result(cbind(out$labels, .summarize_draw_matrix(out$draws, probs),
                      row.names = NULL),
                "mlumr_conditional_effects", family = object$family,
                weights = set$table)
}

#' Does the order of the treatments depend on the cut?
#'
#' It does not, in any draw, when every treatment has one unit, the slopes
#' are shared (SPFA) and so are the cut points: each exceedance is then an
#' average of `F(mu_t + x' beta - c_k + r)` with the same rows, slopes and
#' cut point for every treatment, which orders the treatments as their
#' intercepts (with the residual `r` of a new study added) at every cut.
#' @noRd
.ordered_cut_matters <- function(object, units) {
  n_cat <- length(object$categories)
  n_cat > 2L && (anyDuplicated(units$trt) > 0L ||
                   !identical(object$model, "spfa") ||
                   identical(object$cutpoints, "treatment"))
}

#' Read a cut named by its upper category or by its label
#' @return The cut's index.
#' @noRd
.ordered_resolve_cut <- function(cut, categories) {
  names <- .ordered_cut_labels(categories)
  ok <- is.character(cut) && length(cut) == 1L && !is.na(cut) &&
    (cut %in% categories[-1L] || cut %in% names)
  if (!ok) {
    stop(sprintf(paste0(
      "`cut` names one cut by the category it starts: one of %s (or its ",
      "label, \"%s\")."
    ), paste(sprintf("\"%s\"", categories[-1L]), collapse = ", "),
    names[[1L]]), call. = FALSE)
  }
  k <- match(cut, categories[-1L])
  if (is.na(k)) k <- match(cut, names)
  k
}

#' Treatment scores of an ordered fit for its ranks, per draw and target
#'
#' The scalar is the exceedance at one cut, `P(Y >= category k + 1)`, or the
#' mean score of given category scores. A cut is required unless the order
#' cannot depend on it (`.ordered_cut_matters()`), where the first is used
#' and the result says the order is the same at every cut.
#' @noRd
.ordered_rank_scores <- function(object, population, newdata, effect,
                                 weights, study_effect, seed, cut, scores) {
  categories <- object$categories
  scores <- .ordered_scores(scores, categories)
  study_effect <- .resolve_study_effect(
    object, study_effect, c("typical", "mean", "new", "new_shared", "observed")
  )
  if (!is.null(seed) && !isTRUE(study_effect %in% c("new", "new_shared"))) {
    stop("`seed` sets the residuals of a new study; it applies to ",
         "study_effect = \"new\" or \"new_shared\".", call. = FALSE)
  }
  if (!is.null(cut) && !is.null(scores)) {
    stop("Give `cut` or `scores`, not both: the ranks read one scalar per ",
         "treatment.", call. = FALSE)
  }
  targets <- .network_targets(object, population, !is.null(population),
                              newdata)
  units <- .network_units(object, study_effect)
  if (!is.null(weights) && anyNA(units$study)) {
    stop("`weights` pool the arms of each treatment's studies, but these ",
         "estimands have one value per treatment already.", call. = FALSE)
  }
  w <- .pool_weights(units, weights)
  pooled <- anyDuplicated(units$trt) > 0L
  every_cut <- FALSE
  if (!is.null(scores)) {
    kind <- "single"
    at <- NA_integer_
    scales <- "md"
    label <- "mean score"
  } else {
    if (is.null(cut)) {
      if (.ordered_cut_matters(object, units)) {
        stop(sprintf(paste0(
          "An ordered fit is ranked on one scalar per treatment: the ",
          "exceedance at one cut, P(Y >= category), or a mean score. Here ",
          "the order can differ between cuts (%s), so name the cut with ",
          "`cut` (one of %s), or give `scores`, one number per category."
        ), if (pooled) {
          "the arms of a treatment are pooled"
        } else if (!identical(object$model, "spfa")) {
          "the slopes differ between treatments"
        } else {
          "each treatment has its own cut points"
        }, paste(sprintf("\"%s\"", categories[-1L]), collapse = ", ")),
        call. = FALSE)
      }
      every_cut <- length(categories) > 2L
      at <- 1L
    } else {
      at <- .ordered_resolve_cut(cut, categories)
    }
    kind <- "cut"
    scales <- c("lor", "rd", "rr")
    label <- .ordered_cut_labels(categories)[[at]]
  }
  if (!is.null(effect)) {
    effect <- .validate_choice(effect, scales, "effect")
  } else if (length(scales) == 1L || !pooled) {
    effect <- scales[[1L]]
  } else {
    stop(sprintf(paste0(
      "The arms of a treatment are averaged on an effect scale, and the ",
      "ranks can depend on which: give `effect` (one of %s), the scale of ",
      "the pooled contrasts of marginal_effects(pool = \"treatment\")."
    ), paste(sprintf("\"%s\"", scales), collapse = ", ")), call. = FALSE)
  }
  means <- .ordered_means(object, units, targets, newdata, study_effect,
                          seed %||% 2026)
  trt <- object$data$treatments
  n <- nrow(object$draws)
  score_on <- if (pooled) effect else scales[[1L]]
  values <- lapply(means, function(m) {
    km <- lapply(m, .ordered_key_m, kind = kind, at = at,
                 link = object$link, scores = scores)
    matrix(vapply(trt$trt, function(k) {
      i <- which(units$trt == k)
      .network_score(km[i], w[i], score_on)
    }, numeric(n)), nrow = n)
  })
  list(values = values, treatments = as.character(trt$treatment),
       targets = targets$label, study_effect = study_effect,
       effect = if (pooled) effect,
       weights = if (pooled) {
         data.frame(treatment = units$treatment, study = units$study,
                    weight = w, stringsAsFactors = FALSE)
       },
       reading = if (!is.null(scores)) {
         sprintf("the mean score (category scores %s)",
                 paste(format(scores, digits = 4L), collapse = ", "))
       } else if (every_cut) {
         paste("the probability of at least each category, whose order is",
               "the same at every cut")
       } else {
         sprintf("the probability of %s", label)
       })
}
