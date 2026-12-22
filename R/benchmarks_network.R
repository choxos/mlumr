# naive() and stc() for data with more than two treatments or studies. The
# rows, effect scales and pooling are those of marginal_effects() for a fit
# of the same data (network_estimands.R): one contrast per pair of an arm of
# the earlier treatment and an arm of the later one, or with
# pool = "treatment" the weighted scores of the arms of each treatment, on
# the effect's scale `h`. Every contrast is a difference of arm scores, and
# every arm score is a function of that arm's own estimates: the crude
# summary of its data, or for stc() the coefficients of its outcome model.
# The arms are independent given the shared negative binomial dispersion,
# so the covariance of all the rows is `L Sigma L'`, with `Sigma` block
# diagonal over the arms and `L` the delta-method loadings of each row on
# them; rows that share an arm covary through it, and a pooled row is the
# weighted sum of its pairs' rows.

#' Refuse the arguments of several treatments for two-treatment data
#' @param given Names of the arguments the caller gave.
#' @noRd
.refuse_network_arguments <- function(data, given) {
  if (length(given) && !.is_network_data(data)) {
    stop(sprintf("%s apply to data with more than two treatments or studies.",
                 paste0("`", given, "`", collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

#' Arms, populations, pooling weights and effects of a benchmark
#'
#' The layout of a fit with one intercept per arm gives the arms (as the
#' units of marginal_effects()) and the study populations.
#' @param family The family the benchmark reports, whose effects the rows
#'   take: for a pair of families the count family of the rate they share
#'   (`.resolve_likelihoods()`).
#' @param index For ordered outcomes, the rows of each contrast: a data frame
#'   of `key` (passed to the cell function), `effect`, `cut`, `category` and
#'   `suffix` (added to `variable`), one row per effect and cut or category.
#'   `NULL` takes the family's effects, one row each.
#' @noRd
.bench_setup <- function(data, pool, weights, family, index = NULL) {
  layout <- .layout_skeleton(data, model = "spfa", intercepts = "study")
  units <- .network_units(list(layout = layout))
  units$type <- data$arms$type
  units$pop <- layout$populations$pop[match(units$study,
                                            layout$populations$study)]
  pool <- .validate_choice(pool, c("none", "treatment"), "pool")
  if (pool == "none" && !is.null(weights)) {
    stop("`weights` apply with pool = \"treatment\".", call. = FALSE)
  }
  w <- if (pool == "treatment") .pool_weights(units, weights)
  # Every row is pooled or every row is per arm, so an arm of weight zero
  # under pooling is read by no row: nothing of it is estimated.
  list(layout = layout, units = units, family = family,
       pooled = pool == "treatment", w = w,
       in_rows = if (is.null(w)) rep(TRUE, nrow(units)) else w > 0,
       effects = if (is.null(index)) {
         setdiff(get_family_config(family)$effect_measures, "smd")
       } else {
         index$key
       },
       index = index)
}

#' The arm table of a result: each arm, whether a row reads it, and its
#' summary (`NA` for an arm no row reads, which is not estimated)
#' @param summaries List of one-row data frames, `NULL` for an arm no row
#'   reads.
#' @noRd
.bench_arm_table <- function(units, in_rows, summaries) {
  template <- summaries[[which(in_rows)[[1L]]]]
  template[] <- NA
  rows <- lapply(summaries, function(x) x %||% template)
  cbind(units[c("label", "study", "treatment", "type")], in_rows = in_rows,
        do.call(rbind, rows))
}

#' Rows of one arm in the patient-level or the aggregate data
#' @noRd
.bench_arm_rows <- function(data, layout, arm, part) {
  d <- data[[part]]$data
  if (is.null(d)) return(NULL)
  codes <- if (part == "ipd") layout$arm_ipd else layout$arm_agd
  d[codes == arm, , drop = FALSE]
}

#' Weights of aggregate rows: the family's comparator weights
#'
#' `n` (binomial), for counts the target weights the rows declare
#' (`.rate_target_weights()`: their exposures, or their patients), and for
#' the normal family `outcome_n`, required where there is more than one
#' row. The rows are those of one population.
#' @noRd
.bench_row_weights <- function(agd, family) {
  if (.is_count_family(family)) {
    what <- sprintf("study %s", as.character(agd[[".study"]]))
    return(.rate_target_weights(agd, rep(1L, nrow(agd)), what))
  }
  n <- as.numeric(agd[[".n"]] %||% rep(NA_real_, nrow(agd)))
  if (family == "normal" && nrow(agd) == 1L) return(1)
  if (anyNA(n)) {
    stop("`outcome_n` is required for multiple normal AgD rows.",
         call. = FALSE)
  }
  n
}

#' The crude summary of one arm, and its score on each effect scale
#'
#' As [naive()] forms them for its two arms: the boundary pseudo-count for
#' binomial scores, `outcome_n` weights over normal strata, the 0.5
#' continuity correction of a zero count, and for the negative binomial the
#' variation of the arm's patients beyond the Poisson at `1 / phi`. Each arm
#' is read with its own side's family: in a pair of families a binary arm
#' has the log rate of `.timed_binary_arm()`, and Poisson arms beside
#' negative binomial ones have no extra variation.
#' @param family The family the benchmark reports.
#' @param inv_phi The estimate of `1 / phi`; zero adds nothing, and `NA`
#'   (not estimated) leaves the standard error of a negative binomial arm
#'   `NA`.
#' @return A list: `summary` (a one-row data frame) and one element per
#'   effect, each a list of `score` and `se` on the effect's scale.
#' @noRd
.bench_crude <- function(data, layout, arm, family, inv_phi = 0) {
  ipd <- .bench_arm_rows(data, layout, arm, "ipd")
  is_ipd <- !is.null(ipd) && nrow(ipd) > 0L
  agd <- if (!is_ipd) .bench_arm_rows(data, layout, arm, "agd")
  side <- if (is_ipd) data$family %||% "binomial" else .agd_row_likelihood(data)
  if (side == "binomial" && family != "binomial") {
    fit <- if (is_ipd) {
      .timed_binary_arm(rep(1, nrow(ipd)), ipd[[".outcome"]],
                        ipd[[".follow_up"]], FALSE)
    } else {
      .timed_binary_arm(agd[[".n"]], agd[[".r"]], agd[[".follow_up"]], TRUE)
    }
    n <- if (is_ipd) rep(1, nrow(ipd)) else agd[[".n"]]
    t <- if (is_ipd) ipd[[".follow_up"]] else agd[[".follow_up"]]
    r <- if (is_ipd) ipd[[".outcome"]] else agd[[".r"]]
    # The exposure of binary rows is their planned person-time.
    return(list(summary = data.frame(n = sum(n), events = sum(r),
                                     exposure = sum(n * t),
                                     outcome = fit$rate),
                rr = list(score = fit$score, se = sqrt(fit$var))))
  }
  if (family == "binomial") {
    if (is_ipd) {
      n <- nrow(ipd)
      r <- sum(ipd[[".outcome"]])
      p_eff <- bound_probability(r / n, n)
      var_p <- p_eff * (1 - p_eff) / n
    } else {
      n <- sum(agd[[".n"]])
      r <- sum(agd[[".r"]])
      p_eff <- bound_probability(r / n, n)
      # The strata of an arm, with the boundary correction of the pooled n.
      row_p <- bound_probability(agd[[".r"]] / agd[[".n"]], n)
      var_p <- sum(.normalize_weights(agd[[".n"]])^2 * row_p * (1 - row_p) /
                     agd[[".n"]])
    }
    return(list(
      summary = data.frame(n = n, events = r, outcome = r / n),
      lor = list(score = stats::qlogis(p_eff),
                 se = sqrt(var_p) / (p_eff * (1 - p_eff))),
      rd = list(score = r / n, se = sqrt(var_p)),
      rr = list(score = log(p_eff), se = sqrt(var_p) / p_eff)
    ))
  }
  if (family == "normal") {
    if (is_ipd) {
      n <- nrow(ipd)
      if (n < 2L) {
        stop("The naive normal benchmark needs at least two IPD observations ",
             "to estimate the mean's variance; arm ", layout$mu$study[arm],
             " has ", n, ".", call. = FALSE)
      }
      m <- mean(ipd[[".outcome"]])
      v <- stats::var(ipd[[".outcome"]]) / n
    } else {
      w <- .normalize_weights(.bench_row_weights(agd, family))
      n <- sum(agd[[".n"]] %||% NA_real_)
      m <- sum(w * agd[[".y"]])
      v <- sum(w^2 * agd[[".se"]]^2)
    }
    return(list(summary = data.frame(n = n, outcome = m),
                md = list(score = m, se = sqrt(v))))
  }
  if (is_ipd) {
    n <- nrow(ipd)
    events <- sum(ipd[[".outcome"]])
    exposure <- ipd[[".exposure"]]
    per_patient <- rep(1, n)
    target <- exposure
  } else {
    n <- sum(agd[[".n"]] %||% NA_real_)
    events <- sum(agd[[".r"]])
    exposure <- agd[[".E"]]
    per_patient <- agd[[".n"]]
    # The rows' target weights: their exposures, or their patients.
    target <- .bench_row_weights(agd, family)
  }
  extra <- 0
  if (side == "negbinomial" && is.na(inv_phi)) {
    extra <- NA_real_
  } else if (side == "negbinomial" && inv_phi > 0) {
    # A row's target weight divided equally among its patients, under the
    # arm's one rate.
    share <- target / sum(target)
    extra <- inv_phi * sum(share^2 / per_patient)
  }
  if (!is_ipd && .count_rows_standardized(agd, family)) {
    # Rows weighted by their patients: the directly standardized rate.
    s <- .std_count_rate(agd[[".r"]], exposure, target, extra)
    return(list(summary = data.frame(n = n, events = events,
                                     exposure = sum(exposure),
                                     outcome = s$rate),
                rr = list(score = s$score, se = sqrt(s$var))))
  }
  adjusted <- max(events, 0.5)
  list(summary = data.frame(n = n, events = events,
                            exposure = sum(exposure),
                            outcome = events / sum(exposure)),
       rr = list(score = log(adjusted / sum(exposure)),
                 se = sqrt(1 / adjusted + extra)))
}

#' The negative binomial dispersion of naive() from the patient-level arms
#'
#' One rate per patient-level arm in `arms`, with the exposure offset, and
#' one dispersion: with one such arm the intercept-only model of the
#' two-treatment [naive()]. `NA`, with a warning, where there is none to
#' estimate it from.
#' @return The estimate of `1 / phi`, or `NA`.
#' @noRd
.bench_naive_dispersion <- function(data, layout, arms) {
  ipd <- data$ipd$data
  if (!is.null(ipd)) {
    keep <- layout$arm_ipd %in% arms
    ipd <- ipd[keep, , drop = FALSE]
    codes <- layout$arm_ipd[keep]
  }
  reason <- if (is.null(ipd) || !nrow(ipd)) {
    "there are no patient-level arms in the comparison"
  } else if (all(ipd[[".outcome"]] == 0)) {
    "they have no events"
  }
  if (is.null(reason)) {
    ipd$.arm_f <- factor(codes)
    formula <- if (nlevels(ipd$.arm_f) > 1L) {
      .outcome ~ 0 + .arm_f + offset(log(.exposure))
    } else {
      .outcome ~ 1 + offset(log(.exposure))
    }
    fit <- .fit_count_glm(formula, ipd, "negbinomial")
    if (fit$dispersion != "not_estimated") return(fit$inv_phi)
    reason <- fit$reason %||% "their fit did not converge"
  }
  warning("The dispersion of the negative binomial model could not be ",
          "estimated from the patient-level arms (", reason, "), so the ",
          "standard errors and intervals that need it are NA; the point ",
          "estimates are reported.", call. = FALSE)
  NA_real_
}

#' "the populations of S1 and S3", or "the population of study S5"
#' @noRd
.bench_compares <- function(study_a, study_b) {
  a <- unique(study_a)
  b <- unique(study_b)
  if (length(a) == 1L && identical(a, b)) {
    return(sprintf("the population of study %s", a))
  }
  sprintf("the populations of %s and %s", paste(a, collapse = ", "),
          paste(b, collapse = ", "))
}

#' A contrast of two arm terms
#'
#' A term is a list of `score`, `load` (its loadings on the components, a
#' vector over all of them) and, for a mean whose log is kept (a binomial
#' risk, a normal mean under the log link), `log`; a difference of two such
#' means is formed from the logs, as marginal_effects() forms it.
#' @return A list of `estimate` and `load`.
#' @noRd
.bench_pair <- function(ta, tb) {
  estimate <- if (!is.null(ta$log) && !is.null(tb$log)) {
    .exp_difference_logs(ta$log, tb$log)
  } else {
    ta$score - tb$score
  }
  list(estimate = estimate, load = ta$load - tb$load)
}

#' The contrast of two sets of arms: the pair contrasts, weighted
#'
#' `sum_j a_j h(A_j) - sum_l b_l h(B_l)` is the sum of the pair contrasts
#' with weights `a_j b_l`, the weights summing to one within each set.
#' @param w Weights of all the arms, or `NULL` for one arm on each side.
#' @param pair Function `(a, b)` returning a `.bench_pair()` list.
#' @noRd
.bench_combine <- function(ia, ib, w, pair) {
  grid <- expand.grid(b = ib, a = ia)
  pw <- if (is.null(w)) rep(1, nrow(grid)) else w[grid$a] * w[grid$b]
  rows <- Map(pair, grid$a, grid$b)
  list(estimate = sum(pw * vapply(rows, `[[`, numeric(1), "estimate")),
       load = Reduce(`+`, Map(`*`, pw, lapply(rows, `[[`, "load"))))
}

#' The effects a benchmark table reports as ratios, estimated on the log
#' scale
#' @noRd
.bench_ratio_effects <- c("rr", "hr", "rmstr", "chr", "tr", "exp_delta_eta")

#' Assemble the rows of a benchmark in the order of marginal_effects()
#'
#' The rows of each target population, in the order of marginal_effects()
#' (effect, target, pair of treatments, then the arm pairs with the later
#' arm varying fastest), then the extra rows without a target, one per
#' effect and pair, where `crude` gives one.
#' @param setup `.bench_setup()` output.
#' @param targets Data frame of `label` and `pop`; one row with `NA` label
#'   for naive(), which has no target.
#' @param cell Function `(ia, ib, effect, t)` returning a row: a list of
#'   `estimate`, `load`, `adjustment` and `note`. `ia` and `ib` are the arms
#'   (of positive weight, when pooled) of the two treatments.
#' @param sigma Block-diagonal covariance of the components.
#' @param crude Function `(ia, ib, effect)` returning a row without a target,
#'   or `NULL`.
#' @return A list: `table`, `vcov` and `weights`.
#' @noRd
.bench_table <- function(setup, targets, cell, sigma, conf_level,
                         crude = NULL) {
  units <- setup$units
  family <- setup$family
  z <- .z_from_conf_level(conf_level)
  pairs <- utils::combn(seq_len(max(units$trt)), 2L)
  n_comp <- nrow(sigma)
  sets <- list()
  for (p in seq_len(ncol(pairs))) {
    ia <- which(units$trt == pairs[1L, p])
    ib <- which(units$trt == pairs[2L, p])
    if (setup$pooled) {
      # Arms of weight zero are not in the contrast.
      ia <- ia[setup$w[ia] > 0]
      ib <- ib[setup$w[ib] > 0]
      sets[[length(sets) + 1L]] <- list(
        ia = ia, ib = ib, a = ia[[1L]], b = ib[[1L]],
        label_a = units$treatment[[ia[[1L]]]],
        label_b = units$treatment[[ib[[1L]]]]
      )
    } else {
      grid <- expand.grid(b = ib, a = ia)
      for (g in seq_len(nrow(grid))) {
        a <- grid$a[[g]]
        b <- grid$b[[g]]
        sets[[length(sets) + 1L]] <- list(
          ia = a, ib = b, a = a, b = b, label_a = units$label[[a]],
          label_b = units$label[[b]]
        )
      }
    }
  }
  entry <- function(row, set, eff, t) {
    c(row[c("estimate", "load", "adjustment", "note")],
      set[c("a", "b", "label_a", "label_b")], list(effect = eff, t = t))
  }
  cells <- list()
  for (eff in setup$effects) {
    for (t in seq_len(nrow(targets))) {
      for (set in sets) {
        cells[[length(cells) + 1L]] <- entry(cell(set$ia, set$ib, eff, t),
                                             set, eff, t)
      }
    }
  }
  if (!is.null(crude)) {
    for (eff in setup$effects) {
      for (set in sets) {
        row <- crude(set$ia, set$ib, eff)
        if (!is.null(row)) {
          cells[[length(cells) + 1L]] <- entry(row, set, eff, NA_integer_)
        }
      }
    }
  }
  get <- function(f, type) vapply(cells, `[[`, type, f)
  a <- get("a", integer(1))
  b <- get("b", integer(1))
  eff <- get("effect", character(1))
  index <- setup$index
  # Ordered outcomes: a key names the effect and its cut or category.
  at <- if (!is.null(index)) match(eff, index$key)
  if (!is.null(index)) eff <- index$effect[at]
  population <- targets$label[get("t", integer(1))]
  contrast <- sprintf("%s vs %s", get("label_a", character(1)),
                      get("label_b", character(1)))
  inner <- ifelse(is.na(population), contrast,
                  sprintf("%s, %s", contrast, population))
  if (!is.null(index)) {
    inner <- ifelse(is.na(index$suffix[at]), inner,
                    sprintf("%s, %s", inner, index$suffix[at]))
  }
  variable <- sprintf("%s[%s]", eff, inner)
  estimate <- get("estimate", numeric(1))
  load <- matrix(unlist(lapply(cells, `[[`, "load")), ncol = n_comp,
                 byrow = TRUE)
  vcov <- load %*% sigma %*% t(load)
  dimnames(vcov) <- list(variable, variable)
  se <- sqrt(pmax(diag(vcov), 0))
  ratio <- eff %in% .bench_ratio_effects
  shown <- function(x) ifelse(ratio, exp(x), x)
  out <- data.frame(
    variable = variable, effect = toupper(eff),
    treatment_a = units$treatment[a],
    study_a = if (setup$pooled) NA_character_ else units$study[a],
    treatment_b = units$treatment[b],
    study_b = if (setup$pooled) NA_character_ else units$study[b],
    contrast = contrast, population = population,
    stringsAsFactors = FALSE
  )
  if (!is.null(index)) {
    out$cut <- index$cut[at]
    out$category <- index$category[at]
  }
  if (setup$pooled) {
    averaged_on <- c(lor = "log odds", rd = "probability",
                     rr = if (family %in% c("binomial", "ordered")) {
                       "log probability"
                     } else {
                       "log rate"
                     },
                     md = "mean", hr = "log hazard", rmstd = "RMST",
                     rmstr = "log RMST", tr = "linear predictor",
                     exp_delta_eta = "linear predictor",
                     rd_category = "probability", link_effect = "link scale")
    out$averaged_on <- unname(averaged_on[eff])
  }
  out$estimate <- shown(estimate)
  out$se <- se
  # A risk difference lies in [-1, 1]; bounding its Wald interval there
  # keeps the coverage, since only values it cannot take are cut off.
  bounded <- eff %in% c("rd", "rd_category")
  out$lower <- ifelse(bounded, pmax(estimate - z * se, -1),
                      shown(estimate - z * se))
  out$upper <- ifelse(bounded, pmin(estimate + z * se, 1),
                      shown(estimate + z * se))
  out$adjustment <- get("adjustment", character(1))
  out$note <- get("note", character(1))
  # The estimates on the scale of `vcov` (the log of a ratio), which
  # multiple imputation pools.
  attr(out, "estimate_vcov_scale") <- estimate
  weight_table <- if (setup$pooled) {
    data.frame(treatment = units$treatment, study = units$study,
               weight = setup$w, stringsAsFactors = FALSE)
  }
  list(table = out, vcov = vcov, weights = weight_table)
}

#' naive() for data of the second shape
#' @noRd
.naive_network <- function(data, link, conf_level, pool, weights) {
  family <- .resolve_likelihoods(data, link, verbose = FALSE)$family
  ipd_nb <- identical(data$family, "negbinomial")
  agd_nb <- .agd_row_likelihood(data) == "negbinomial"
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights, family)
  units <- setup$units
  ipd_arms <- which(units$type == "ipd" & setup$in_rows)
  agd_arms <- which(units$type == "agd" & setup$in_rows)
  # The dispersion of negative binomial patients; Poisson aggregate arms
  # beside them do not need it, and with no patient arm in the rows nothing
  # estimates it.
  inv_phi <- if (ipd_nb && (agd_nb || length(ipd_arms))) {
    .bench_naive_dispersion(data, setup$layout, ipd_arms)
  } else if (ipd_nb) {
    NA_real_
  } else {
    0
  }
  crude <- lapply(seq_len(nrow(units)), function(a) {
    if (setup$in_rows[[a]]) {
      .bench_crude(data, setup$layout, a, family, inv_phi)
    }
  })
  # Negative binomial aggregate arms beside Poisson patients: nothing
  # estimates their dispersion.
  if (agd_nb && !ipd_nb && length(agd_arms)) {
    .warn_agd_dispersion(units$label[agd_arms])
    for (a in agd_arms) crude[[a]]$rr$se <- NA_real_
  }
  n_comp <- nrow(units)
  term <- function(a, eff, src = crude) {
    cr <- src[[a]][[eff]]
    list(score = cr$score, load = replace(numeric(n_comp), a, cr$se))
  }
  cell <- function(ia, ib, eff, t, src = crude) {
    c(.bench_combine(ia, ib, setup$w, function(a, b) {
      .bench_pair(term(a, eff, src), term(b, eff, src))
    }), list(adjustment = "unadjusted", note = paste(
      "unadjusted: compares", .bench_compares(units$study[ia], units$study[ib])
    )))
  }
  tab <- .bench_table(setup, data.frame(label = NA_character_, pop = NA),
                      cell, diag(n_comp), conf_level)
  if (is.na(inv_phi) || (agd_nb && !ipd_nb && length(agd_arms))) {
    # The dispersion is not estimated: beside the NA standard errors, those
    # at the Poisson limit, without the variation it adds (lower bounds).
    limit <- lapply(seq_len(nrow(units)), function(a) {
      if (setup$in_rows[[a]]) {
        .bench_crude(data, setup$layout, a, family,
                     if (is.na(inv_phi)) 0 else inv_phi)
      }
    })
    tab0 <- .bench_table(setup, data.frame(label = NA_character_, pop = NA),
                         function(ia, ib, eff, t) {
                           cell(ia, ib, eff, t, limit)
                         }, diag(n_comp), conf_level)
    tab$table$se_poisson_limit <- ifelse(is.na(tab$table$se),
                                         tab0$table$se, NA_real_)
  }
  arms <- .bench_arm_table(units, setup$in_rows,
                           lapply(crude, `[[`, "summary"))
  .mlumr_result(tab$table, "mlumr_naive_network", family = family,
                left_out = .subgroup_left_out(data),
                # Observed binary arms paired with counts have a rate fitted
                # to their schedule, whatever their rows' weighting.
                rate_row_weights = if (!.agd_rows_timed(data)) {
                  .data_rate_row_table(data)
                },
                schedule = .agd_rows_timed(data),
                conf_level = conf_level, vcov = tab$vcov,
                weights = tab$weights, arms = arms,
                phi = if (family == "negbinomial") {
                  if (ipd_nb) 1 / inv_phi else NA_real_
                })
}

#' Covariate rows of a target population and their weights, for stc()
#'
#' As marginal_effects() standardizes: a patient-level population is its
#' patients, equally weighted; an aggregate one the integration points of
#' its rows, each row weighted by the family's comparator weight and its
#' points equally (by their counts on a row given as strata); binary rows
#' paired with counts weigh by their planned person-time `n * t`, as the fit
#' weighs them. Without integration points, the identity-link normal model
#' takes the rows' covariate means, as the two-treatment [stc()] does.
#' @return A list: `newdata` and `w` (weights that sum to one).
#' @noRd
.bench_target_rows <- function(data, layout, pop, family, link) {
  cov_names <- data$covariates
  ipd <- which(layout$pop_ipd == pop)
  if (length(ipd)) {
    newdata <- data$ipd$data[ipd, cov_names, drop = FALSE]
    w <- rep(1, length(ipd))
  } else {
    rows <- which(layout$pop_agd == pop)
    agd <- data$agd$data[rows, , drop = FALSE]
    row_w <- if (.agd_rows_timed(data)) {
      .agd_row_shares(agd, "binomial", timed = TRUE)
    } else {
      .bench_row_weights(agd, family)
    }
    if (any(rows %in% .joint_rows(data$agd$data))) {
      # A joint cohort: its cells, at its reported shares, as mlumr() reads it.
      if (is.null(data$joint_cells)) .bench_refuse_no_points()
      jp <- .joint_population(data, rows, row_w)
      newdata <- jp$newdata
      w <- jp$w
    } else if (isTRUE(data$has_integration)) {
      newdata <- .bench_points(data, rows)
      w <- .stacked_point_weights(data, row_w,
                                  dim(data$integration_points)[2L], rows)
    } else if (family == "normal" && link == "identity") {
      newdata <- .stc_agd_mean_newdata(agd, cov_names)
      w <- row_w
    } else {
      .bench_refuse_no_points()
    }
  }
  if (.is_count_family(family)) newdata <- .stc_unit_offset(newdata, data)
  list(newdata = newdata, w = .normalize_weights(w))
}

#' A modeled arm's log rate on the follow-up schedule of a binary
#' aggregate arm
#'
#' The arm's model projected on the rows of the aggregate arm `sched`, each
#' at its own follow-up time and over its own integration points, as the
#' two-treatment [stc()] projects its index arm
#' (`.stc_timed_projection()`).
#' @return A list over effects (`rr`) of a list of `score` and `grad`.
#' @noRd
.bench_timed_projection <- function(data, layout, model, sched) {
  rows <- which(layout$arm_agd == sched)
  agd <- data$agd$data[rows, , drop = FALSE]
  newdata <- .bench_points(data, rows)
  newdata <- .stc_unit_offset(newdata, data)
  pw <- .point_weights(data$integration_counts)
  s <- .stc_timed_projection(model$fit, newdata, model$params$beta_hat,
                             agd[[".n"]], agd[[".follow_up"]],
                             dim(data$integration_points)[2L],
                             pw[rows, , drop = FALSE])
  list(rr = s)
}

#' The integration points of some aggregate rows, stacked by row
#' @noRd
.bench_points <- function(data, rows) {
  if (!isTRUE(data$has_integration)) .bench_refuse_no_points()
  n_int <- dim(data$integration_points)[2L]
  as.data.frame(do.call(rbind, lapply(rows, function(k) {
    matrix(data$integration_points[k, , ], nrow = n_int,
           dimnames = list(NULL, data$covariates))
  })))
}

#' @noRd
.bench_refuse_no_points <- function() {
  stop("STC with a nonlinear link requires comparator-population ",
       "integration points. Call add_integration(); substituting ",
       "aggregate covariate means is generally biased.", call. = FALSE)
}

#' One arm's outcome model standardized to a target: score and gradient
#' @return A list over effects of lists of `score`, `grad` and, for a mean
#'   whose log is kept (a binomial risk, a normal mean under the log link),
#'   `log`.
#' @noRd
.bench_standardize <- function(fit, target, family, link, beta) {
  X <- .stc_model_matrix(fit, target$newdata)
  eta <- as.vector(X %*% beta)
  w <- target$w
  if (family == "binomial") {
    lp <- .binary_log_probs(eta, link)
    log_p <- .weighted_log_mean_exp(lp$event, w)
    log_q <- .weighted_log_mean_exp(lp$nonevent, w)
    g <- .stc_binomial_gradients(X, eta, w, link)
    return(list(lor = list(score = log_p - log_q,
                           grad = g$log_mean - g$log_nonevent_mean),
                rd = list(score = exp(log_p), log = log_p, grad = g$mean),
                rr = list(score = log_p, grad = g$log_mean)))
  }
  if (family == "normal" && link == "identity") {
    return(list(md = list(score = sum(w * eta), grad = colSums(w * X))))
  }
  # A log link: the gradient of the log of the weighted mean.
  log_m <- .weighted_log_mean_exp(eta, w)
  contribution <- log(w) + eta
  contribution <- exp(contribution - max(contribution))
  grad_log <- colSums(contribution / sum(contribution) * X)
  if (family == "normal") {
    return(list(md = list(score = exp(log_m), log = log_m,
                          grad = exp(log_m) * grad_log)))
  }
  list(rr = list(score = log_m, grad = grad_log))
}

#' The negative binomial dispersion shared by the arms' outcome models
#'
#' The profile likelihood over `1 / phi` of the arms' regressions, each with
#' its own coefficients: one model whose design is block diagonal over the
#' arms, as [.fit_count_glm()] profiles a single regression. With one arm
#' it is that arm's own model.
#' @return The estimate of `1 / phi`.
#' @noRd
.bench_shared_dispersion <- function(data, layout, arms) {
  formula <- .stc_formula(data$covariates, "negbinomial")
  rows <- lapply(arms, function(a) .bench_arm_rows(data, layout, a, "ipd"))
  blocks <- lapply(rows, function(r) stats::model.matrix(formula, r))
  n <- vapply(blocks, nrow, integer(1))
  p <- vapply(blocks, ncol, integer(1))
  X <- matrix(0, sum(n), sum(p))
  for (k in seq_along(blocks)) {
    X[sum(n[seq_len(k - 1L)]) + seq_len(n[[k]]),
      sum(p[seq_len(k - 1L)]) + seq_len(p[[k]])] <- blocks[[k]]
  }
  stacked <- data.frame(
    .outcome = unlist(lapply(rows, `[[`, ".outcome"), use.names = FALSE),
    .exposure = unlist(lapply(rows, `[[`, ".exposure"), use.names = FALSE)
  )
  stacked$.X <- X
  fit <- .fit_count_glm(.outcome ~ 0 + .X + offset(log(.exposure)), stacked,
                        "negbinomial")
  if (!is.null(fit$reason)) {
    stop("The dispersion shared by the STC negative binomial outcome models ",
         "could not be estimated: ", fit$reason, ". Use mlumr(), which puts ",
         "a prior on the dispersion.", call. = FALSE)
  }
  fit$inv_phi
}

#' Common slopes of the patient-level arms at the shared dispersion
#'
#' The regression with one intercept per arm and slopes common to them, the
#' shape of the model `mlumr(model = "spfa")` fits, at the shared dispersion.
#' With one arm, that arm's own slopes.
#' @noRd
.bench_common_slopes <- function(data, layout, arms, models, inv_phi) {
  cov_names <- data$covariates
  if (length(arms) == 1L) return(stats::coef(models[[arms]]$fit)[-1L])
  rows <- do.call(rbind, lapply(arms, function(a) {
    r <- .bench_arm_rows(data, layout, a, "ipd")
    r$.arm_f <- a
    r
  }))
  rows$.arm_f <- factor(rows$.arm_f)
  terms <- c(list(0, as.name(".arm_f")), lapply(cov_names, as.name),
             list(call("offset", call("log", as.name(".exposure")))))
  rhs <- Reduce(function(left, right) call("+", left, right), terms)
  formula <- stats::as.formula(call("~", as.name(".outcome"), rhs))
  fit <- suppressWarnings(glm(formula, data = rows,
                              family = MASS::negative.binomial(1 / inv_phi)))
  slopes <- stats::coef(fit)[nlevels(rows$.arm_f) + seq_along(cov_names)]
  if (!isTRUE(fit$converged) || anyNA(slopes) || any(!is.finite(slopes))) {
    stop("The common-slopes model that gives the spread of the aggregate ",
         "arms' rates did not converge to finite coefficients. Use mlumr().",
         call. = FALSE)
  }
  slopes
}

#' The extra-Poisson variance of an aggregate arm's log rate
#'
#' The arm's patients' rates spread over each row's covariate distribution
#' by the common slopes, at the shared dispersion, as the two-treatment
#' [stc()] forms it for its comparator; the arm intercept cancels.
#' @noRd
.bench_nb_extra <- function(data, layout, arm, slopes, inv_phi) {
  rows <- which(layout$arm_agd == arm)
  agd <- data$agd$data[rows, , drop = FALSE]
  points <- .bench_points(data, rows)
  n_int <- dim(data$integration_points)[2L]
  eta <- as.vector(as.matrix(points[data$covariates]) %*% slopes)
  # Each row's mean count over its exposure, times its target weight: the
  # exposure itself under exposure weights.
  log_mean <- eta + rep(log(.bench_row_weights(agd, "poisson")),
                        each = n_int)
  mean_rows <- matrix(exp(log_mean - max(log_mean)), nrow = n_int)
  inv_phi * sum(.point_col_means(data, mean_rows^2, rows) / agd[[".n"]]) /
    sum(.point_col_means(data, mean_rows, rows))^2
}

#' stc() for data of the second shape
#' @param poisson_limit Read a dispersion that is not estimated as none, for
#'   the standard errors at the Poisson limit that the result gives beside
#'   the `NA` ones (`se_poisson_limit`).
#' @noRd
.stc_network <- function(data, link, conf_level, population, pool, weights,
                         penalty = "none", poisson_limit = FALSE) {
  # Each side is read with its own family; a pair of families reports the
  # count family of the rate they share.
  likelihoods <- .resolve_likelihoods(data, link, verbose = FALSE)
  family <- likelihoods$family
  link <- likelihoods$link_info$link
  ipd_family <- data$family %||% "binomial"
  agd_nb <- .agd_row_likelihood(data) == "negbinomial"
  # Binary patients paired with counts: the complementary log-log model with
  # the follow-up offset. Binary aggregate arms paired with counts: compared
  # on their own follow-up schedule.
  timed_ipd <- ipd_family == "binomial" && family != "binomial"
  timed_agd <- .agd_rows_timed(data)
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights, family)
  layout <- setup$layout
  units <- setup$units
  pops <- layout$populations
  if (is.null(population) && nrow(pops) == 1L) population <- pops$label
  targets <- .network_targets(list(layout = layout), population,
                              !is.null(population), NULL, newdata_ok = FALSE)

  # The outcome model of every arm with patient-level data that enters a
  # row, at one dispersion shared by the negative binomial models, and the
  # components: its coefficients, or one standardized scalar per aggregate
  # arm for its observed summary.
  is_ipd <- units$type == "ipd"
  fitted <- which(is_ipd & setup$in_rows)
  # The models share a dispersion when the patients are negative binomial.
  nb <- ipd_family == "negbinomial"
  fit_arm <- function(a, inv_phi = NULL) {
    # Errors and warnings name the arm whose model raised them.
    tryCatch(
      withCallingHandlers(
        .stc_outcome_model(.bench_arm_rows(data, layout, a, "ipd"),
                           data$covariates, ipd_family,
                           if (timed_ipd) "cloglog" else link, inv_phi,
                           timed = timed_ipd, penalty = penalty),
        warning = function(w) {
          warning(sprintf("The outcome model of %s: %s", units$label[[a]],
                          conditionMessage(w)), call. = FALSE)
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        stop(sprintf("The outcome model of %s: %s", units$label[[a]],
                     conditionMessage(e)), call. = FALSE)
      }
    )
  }
  models <- vector("list", nrow(units))
  inv_phi <- 0
  if (nb && length(fitted) == 1L) {
    models[[fitted]] <- fit_arm(fitted)
    inv_phi <- models[[fitted]]$inv_phi
  } else if (nb && length(fitted)) {
    inv_phi <- .bench_shared_dispersion(data, layout, fitted)
  } else if (nb && agd_nb) {
    # No modeled arm: the rule of naive(), no standard error for the
    # negative binomial arms, with a warning.
    inv_phi <- .bench_naive_dispersion(data, layout, fitted)
  } else if (nb) {
    # No modeled arm, and the aggregate arms are Poisson: none needs it.
    inv_phi <- NA_real_
  }
  # Negative binomial aggregate arms beside Poisson patients: nothing
  # estimates their dispersion.
  no_dispersion <- agd_nb && !nb
  if (no_dispersion && any(!is_ipd & setup$in_rows) && !poisson_limit) {
    .warn_agd_dispersion(units$label[!is_ipd & setup$in_rows])
  }
  size <- rep(1L, nrow(units))
  for (a in fitted) {
    if (is.null(models[[a]])) models[[a]] <- fit_arm(a, if (nb) inv_phi)
    size[[a]] <- length(models[[a]]$params$beta_hat)
  }
  first <- cumsum(c(1L, size))[seq_along(size)]
  n_comp <- sum(size)
  sigma <- matrix(0, n_comp, n_comp)
  for (a in seq_along(size)) {
    idx <- first[[a]] - 1L + seq_len(size[[a]])
    sigma[idx, idx] <- if (a %in% fitted) models[[a]]$params$V else 1
  }

  # Standardized predictions, computed once per arm and target.
  cache <- new.env(parent = emptyenv())
  cached <- function(key, value) {
    if (is.null(cache[[key]])) cache[[key]] <- value()
    cache[[key]]
  }
  model_term <- function(a, eff, t, sched = NULL) {
    s <- if (is.null(sched)) {
      target <- cached(paste("target", t), function() {
        .bench_target_rows(data, layout, targets$pop[[t]], family, link)
      })
      cached(paste("arm", a, t), function() {
        .bench_standardize(models[[a]]$fit, target, family, link,
                           models[[a]]$params$beta_hat)
      })
    } else {
      # On the follow-up schedule of a binary aggregate arm, part of the key.
      cached(paste("arm", a, "schedule", sched), function() {
        .bench_timed_projection(data, layout, models[[a]], sched)
      })
    }
    s <- s[[eff]]
    load <- numeric(n_comp)
    load[first[[a]] - 1L + seq_len(size[[a]])] <- s$grad
    list(score = s$score, log = s$log, load = load)
  }
  # An aggregate arm's observed summary, with one variance in every row it
  # enters: for the negative binomial, the spread of its patients' rates
  # under the common slopes at the shared dispersion.
  observed <- lapply(seq_len(nrow(units)), function(a) {
    if (!is_ipd[[a]] && setup$in_rows[[a]]) {
      .bench_crude(data, layout, a, family, 0)
    }
  })
  agg_term <- function(a, eff) {
    cr <- observed[[a]][[eff]]
    se <- cr$se
    if (poisson_limit && (no_dispersion || (agd_nb && is.na(inv_phi)))) {
      # The Poisson limit: no variation beyond the Poisson.
      se <- cr$se
    } else if (no_dispersion || (agd_nb && is.na(inv_phi))) {
      se <- NA_real_
    } else if (nb && agd_nb && length(fitted) && inv_phi > 0) {
      slopes <- cached("slopes", function() {
        .bench_common_slopes(data, layout, fitted, models, inv_phi)
      })
      se <- sqrt(se^2 + cached(paste("extra", a), function() {
        .bench_nb_extra(data, layout, a, slopes, inv_phi)
      }))
    }
    out <- list(score = cr$score,
                load = replace(numeric(n_comp), first[[a]], se))
    if (eff == "rd") out$log <- log(cr$score)
    if (family == "normal" && link == "log" && cr$score > 0) {
      out$log <- log(cr$score)
    }
    out
  }
  term <- function(a, eff, t, sched = NULL) {
    if (is_ipd[[a]]) model_term(a, eff, t, sched) else agg_term(a, eff)
  }
  missing <- function(note) {
    list(estimate = NA_real_, load = rep(NA_real_, n_comp),
         adjustment = "not available", note = note)
  }
  # A row in target P needs every arm in it to have an outcome in P: a
  # model, or an aggregate arm whose own population is P.
  cell <- function(ia, ib, eff, t) {
    arms <- c(ia, ib)
    away <- .bench_unavailable(setup, targets, is_ipd, ia, ib, t)
    if (!is.null(away)) return(missing(away))
    # Beside a binary aggregate arm paired with counts, a modeled arm is
    # read on that arm's follow-up schedule, so a row takes one binary
    # aggregate arm only, even where two share a schedule; a row of modeled
    # arms alone compares mean rates.
    sched <- NULL
    note <- NA_character_
    if (timed_agd && any(is_ipd[arms])) {
      timed <- arms[!is_ipd[arms]]
      if (length(timed) > 1L) {
        return(missing(sprintf(paste0(
          "not available: the row meets the binary aggregate arms %s, and ",
          "a modeled arm is read on the follow-up schedule of one binary ",
          "aggregate arm only, even where two share a schedule; weight zero ",
          "on all but one of them, or pool = \"none\", gives the rows that ",
          "can be formed"
        ), paste(units$label[timed], collapse = ", "))))
      }
      if (length(timed)) {
        sched <- timed
        follow_up <- data$agd$data[[".follow_up"]][layout$arm_agd == sched]
        note <- sprintf(
          "ratio of constant rates fitted to the follow-up of %s (t = %s)",
          units$label[[sched]], paste(format(unique(follow_up)),
                                      collapse = ", ")
        )
      } else {
        note <- "ratio of mean rates"
      }
    }
    row <- .bench_combine(ia, ib, setup$w, function(a, b) {
      .bench_pair(term(a, eff, t, sched), term(b, eff, t, sched))
    })
    if (any(is_ipd[arms])) {
      return(c(row, list(adjustment = "adjusted", note = note)))
    }
    c(row, list(adjustment = "observed",
                note = .bench_observed_note(setup$pooled)))
  }
  # The crude contrast of aggregate arms of different studies, once.
  crude <- function(ia, ib, eff) {
    note <- .bench_crude_note(units, is_ipd, ia, ib)
    if (is.null(note)) return(NULL)
    c(.bench_combine(ia, ib, setup$w, function(a, b) {
      .bench_pair(agg_term(a, eff), agg_term(b, eff))
    }), list(adjustment = "unadjusted", note = note))
  }
  tab <- .bench_table(setup, targets, cell, sigma, conf_level, crude)
  if (!poisson_limit && (no_dispersion || (agd_nb && is.na(inv_phi)))) {
    # The dispersion of the aggregate rows is not estimated: beside the NA
    # standard errors, those at the Poisson limit (lower bounds).
    limit <- suppressWarnings(.stc_network(data, link, conf_level, population,
                                           pool, weights, penalty,
                                           poisson_limit = TRUE))
    tab$table$se_poisson_limit <- ifelse(is.na(tab$table$se), limit$se,
                                         NA_real_)
  }

  arms <- .bench_arm_table(units, setup$in_rows, lapply(
    seq_len(nrow(units)), function(a) {
      if (!setup$in_rows[[a]]) return(NULL)
      n <- if (is_ipd[[a]]) {
        nrow(.bench_arm_rows(data, layout, a, "ipd"))
      } else {
        observed[[a]]$summary$n
      }
      data.frame(model = a %in% fitted, n = n)
    }
  ))
  .mlumr_result(tab$table, "mlumr_stc_network", family = family, link = link,
                left_out = .subgroup_left_out(data),
                rate_row_weights = .data_rate_row_table(data),
                conf_level = conf_level, vcov = tab$vcov,
                weights = tab$weights, arms = arms,
                phi = if (family == "negbinomial") {
                  if (nb) 1 / inv_phi else NA_real_
                },
                models = stats::setNames(lapply(models[fitted], `[[`, "fit"),
                                         units$label[fitted]),
                separation = stats::setNames(
                  lapply(models[fitted], function(m) m$params$separation),
                  units$label[fitted]
                ),
                penalty = if (ipd_family == "binomial") penalty)
}

#' Why a row of stc() in a target population cannot be formed
#'
#' A row in target P needs every arm in it to have an outcome in P: a
#' model, or an aggregate arm whose own population is P.
#' @param ia,ib The arms of the two treatments.
#' @param t The target's row in `targets`.
#' @return The note of a row that is not available, or `NULL`.
#' @noRd
.bench_unavailable <- function(setup, targets, is_ipd, ia, ib, t) {
  units <- setup$units
  arms <- c(ia, ib)
  P <- targets$label[[t]]
  here <- is_ipd[arms] | units$pop[arms] == targets$pop[[t]]
  if (all(here)) return(NULL)
  away <- arms[!here]
  if (setup$pooled) {
    sprintf(paste0(
      "not available: %s cannot be evaluated in %s (an aggregate arm is ",
      "observed in its own population only, with no patient-level data ",
      "to standardize it); weight zero on them, or pool = \"none\", ",
      "gives the rows that can be formed"
    ), paste(units$label[away], collapse = ", "), P)
  } else if (any(is_ipd[arms])) {
    sprintf(paste0(
      "not available: %s is an aggregate arm, observed in its own ",
      "population (%s) only, with no patient-level data to standardize ",
      "it to %s"
    ), units$label[[away]], units$study[[away]], P)
  } else if (units$study[[ia]] == units$study[[ib]]) {
    sprintf(paste0(
      "not available: neither arm has patient-level data, and both are ",
      "observed in the population of study %s only, not in %s"
    ), units$study[[ia]], P)
  } else {
    sprintf(paste0(
      "not available: neither arm has patient-level data, and they are ",
      "not both observed in %s; their unadjusted contrast is the row ",
      "without a target population"
    ), P)
  }
}

#' The note of an stc() row of aggregate arms observed in the target
#' @noRd
.bench_observed_note <- function(pooled) {
  if (pooled) {
    paste0("every arm pooled is observed in this population; no ",
           "adjustment is needed")
  } else {
    "both arms are observed in this population; no adjustment is needed"
  }
}

#' The note of the crude stc() row of aggregate arms of different studies
#' @return The note, or `NULL` where the arms have no such row.
#' @noRd
.bench_crude_note <- function(units, is_ipd, ia, ib) {
  arms <- c(ia, ib)
  if (any(is_ipd[arms]) || length(unique(units$study[arms])) == 1L) {
    return(NULL)
  }
  paste0("unadjusted: no arm has patient-level data, so no covariate ",
         "adjustment is possible; it compares ",
         .bench_compares(units$study[ia], units$study[ib]))
}

#' Print and summarize naive() and stc() results for several treatments
#'
#' The contrasts, with what each row compares; `summary()` adds the arms
#' and, for [stc()], each arm's outcome model.
#' @param x,object A result of [naive()] or [stc()] for data with more than
#'   two treatments or studies.
#' @param ... Unused.
#' @return The object, invisibly.
#' @method print mlumr_naive_network
#' @export
#' @noRd
print.mlumr_naive_network <- function(x, ...) {
  # A subset of the rows keeps the class but not the attributes.
  if (is.null(attr(x, "family"))) return(NextMethod())
  cat("Naive Unadjusted Comparison of Arms\n")
  cat("===================================\n\n")
  .print_left_out_lines(attr(x, "left_out"))
  .print_bench_mi(x)
  cat(sprintf("Family: %s.\n", .family_label(attr(x, "family"))))
  if (identical(attr(x, "family"), "survival")) {
    cat(sprintf(paste0(
      "Hazard ratios from one %s model with the arm as a factor and one ",
      "baseline;\nRMST to t = %.4g from each arm's nonparametric estimate.\n"
    ), if (identical(attr(x, "method"), "cox")) "Cox" else
      "piecewise-exponential", attr(x, "rmst_horizon")))
  }
  cat("Each contrast compares the crude outcomes of two arms, or of the",
      "pooled arms of two\ntreatments, each in its own study population",
      "and without covariate adjustment:\nthere is no common target",
      "population.\n\n")
  if (identical(attr(x, "family"), "ordered")) {
    .print_naive_ordered(x)
    return(invisible(x))
  }
  .print_bench_table(x, c("contrast", "effect", "estimate", "se", "lower",
                          "upper"))
  .print_rate_row_table(attr(x, "rate_row_weights"), lead = TRUE)
  if (isTRUE(attr(x, "schedule"))) {
    cat("\nThe binary aggregate arms have schedule-based rates: a constant",
        "rate fitted to the risks\nof their rows by their follow-up times,",
        "whatever their rate_row_weights.\n")
  }
  phi <- attr(x, "phi")
  if (!is.null(phi)) {
    cat(if (is.na(phi) && anyNA(x$se)) {
      "\nDispersion: not estimated; no standard error where it is needed\n"
    } else if (is.na(phi)) {
      "\nDispersion: not estimated; Poisson standard errors\n"
    } else if (is.finite(phi)) {
      sprintf("\nDispersion (from the patient-level arms): phi = %.4g\n", phi)
    } else {
      "\nDispersion (from the patient-level arms): none beyond the Poisson model\n"
    })
  }
  invisible(x)
}

#' @method summary mlumr_naive_network
#' @export
#' @noRd
summary.mlumr_naive_network <- function(object, ...) {
  print(object)
  if (!is.null(attr(object, "arms"))) {
    cat("\nArms:\n")
    print(attr(object, "arms"), row.names = FALSE, digits = 4)
  }
  if (identical(attr(object, "family"), "ordered") &&
        !is.null(attr(object, "exceedance"))) {
    cat("\nExceedance of each arm at each cut (the interval is Clopper-Pearson",
        "of the arm's pooled\ncounts; the standard error is that of the",
        "contrasts):\n")
    print(attr(object, "exceedance"), row.names = FALSE, digits = 4)
    shift <- attr(object, "shift")
    if (!is.null(shift$mu)) {
      cat(sprintf("\nThe %s model: arm intercepts and cut points\n",
                  shift$name))
      print(round(c(shift$mu, shift$cut), 4))
    }
  }
  invisible(object)
}

#' The ordered rows of naive(), with what each effect reads
#' @noRd
.print_naive_ordered <- function(x) {
  categories <- attr(x, "categories")
  cat(sprintf("Categories, lowest to highest: %s.\n",
              paste(categories, collapse = " < ")))
  cat("LOR, RD and RR compare the exceedance P(at least a category) at each",
      "cut; RD_CATEGORY\ncompares the probability of each category.",
      if (length(categories) > 2L) {
        paste("LINK_EFFECT is the shift of one cumulative", attr(x, "link"),
              "model of the\narms compared, with an intercept per arm and",
              "shared cut points.")
      } else {
        paste("LINK_EFFECT is the", attr(x, "link"), "contrast of the",
              "crude proportions.")
      }, "\n\n")
  .print_bench_table(x, c("contrast", "effect", "cut", "category", "estimate",
                          "se", "lower", "upper"))
  notes <- unique(stats::na.omit(x$note[x$adjustment == "not available" |
                                          x$effect == "LINK_EFFECT"]))
  if (length(notes)) {
    cat("\nNotes:\n")
    cat(paste0("  ", notes, "\n"), sep = "")
  }
  invisible(x)
}

#' Record on an STC result of the second shape whether its data held no
#' patient-level source, which its printout says once
#' @noRd
.stc_mark_patients <- function(res, data) {
  attr(res, "aggregate_only") <- is.null(data$ipd)
  res
}

#' @method print mlumr_stc_network
#' @export
#' @noRd
print.mlumr_stc_network <- function(x, ...) {
  # A subset of the rows keeps the class but not the attributes.
  if (is.null(attr(x, "family"))) return(NextMethod())
  cat("Simulated Treatment Comparison of Arms (G-computation)\n")
  cat("======================================================\n\n")
  .print_left_out_lines(attr(x, "left_out"))
  .print_bench_mi(x)
  if (identical(attr(x, "family"), "survival")) {
    cat(sprintf(paste0(
      "Family: %s, distribution: %s, baseline shapes: %s, RMST to t = %.4g.\n",
      "Standard errors from %s.\n"
    ), .family_label("survival"), attr(x, "distribution"),
    if (identical(attr(x, "aux_by"), "none")) "one per pair of arms" else
      "one per arm", attr(x, "rmst_horizon"),
    .bench_boot_count(attr(x, "n_boot"), if (is.null(attr(x, "joint_pool"))) {
      "imputations"
    } else {
      "fits at the nodes of the latent correlation"
    })))
  } else {
    cat(sprintf("Family: %s, link: %s.\n", .family_label(attr(x, "family")),
                attr(x, "link")))
  }
  cat("Each row with a population is the contrast in that target population:\n",
      "  adjusted       an arm's outcome model standardized to the target,\n",
      "                 beside a modeled arm or an aggregate arm observed there\n",
      "  observed       two aggregate arms of the target's own study; no\n",
      "                 adjustment needed\n",
      "  not available  an aggregate arm outside its own population; see the\n",
      "                 note\n",
      "Rows without a population are the crude contrasts of aggregate arms of\n",
      "different studies, unadjusted, each given once.\n\n", sep = "")
  ordered <- identical(attr(x, "family"), "ordered")
  if (ordered) {
    cat(sprintf(paste0(
      "Categories, lowest to highest: %s.\nEach patient-level arm has its ",
      "own cumulative %s model. LOR, RD and RR compare the\nexceedance ",
      "P(at least a category) at each cut; RD_CATEGORY compares the ",
      "probability\nof each category.\n\n"
    ), paste(attr(x, "categories"), collapse = " < "), attr(x, "link")))
  }
  if (isTRUE(attr(x, "aggregate_only"))) {
    cat("No row is adjusted: these data hold aggregate sources only, so no ",
        "arm has a\npatient-level outcome model to standardize.\n\n",
        sep = "")
  }
  .print_bench_table(x, c("contrast", "population", "effect",
                          if (ordered) c("cut", "category"), "estimate",
                          "lower", "upper", "adjustment"))
  .print_rate_row_table(attr(x, "rate_row_weights"), lead = TRUE)
  notes <- unique(stats::na.omit(x$note))
  if (length(notes)) {
    cat("\nNotes:\n")
    cat(paste0("  ", notes, "\n"), sep = "")
  }
  if (identical(attr(x, "penalty"), "firth")) {
    cat("\n")
    .print_stc_penalty(attr(x, "separation"),
                       lapply(attr(x, "imputations"), attr, "separation"))
    return(invisible(x))
  }
  unverified <- names(Filter(function(s) identical(s$status, "unknown"),
                             attr(x, "separation")))
  if (length(unverified)) {
    cat("\nSeparation: NOT VERIFIED for", paste(unverified, collapse = ", "),
        "(only the fitted-value screen ran).\n")
  }
  invisible(x)
}

#' @method summary mlumr_stc_network
#' @export
#' @noRd
summary.mlumr_stc_network <- function(object, ...) {
  print(object)
  if (!is.null(attr(object, "arms"))) {
    cat("\nArms:\n")
    print(attr(object, "arms"), row.names = FALSE)
  }
  phi <- attr(object, "phi")
  if (!is.null(phi)) {
    cat(if (is.na(phi)) {
      "\nDispersion: not estimated\n"
    } else {
      sprintf("\nDispersion shared by the outcome models: phi = %.4g\n", phi)
    })
  }
  for (arm in names(attr(object, "models"))) {
    cat(sprintf("\nOutcome model of %s:\n", arm))
    print(round(stats::coef(attr(object, "models")[[arm]]), 4))
  }
  invisible(object)
}

#' The bootstrap resamples kept, one count or one per imputation or node
#' @noRd
.bench_boot_count <- function(n, over = "imputations") {
  if (length(unique(n)) == 1L) {
    return(sprintf("%d bootstrap resamples", n[[1L]]))
  }
  sprintf(paste("%d to %d bootstrap resamples (the fewest and the most of",
                "%d %s)"), min(n), max(n), length(n), over)
}

#' The line of a benchmark pooled over imputations
#' @noRd
.print_bench_mi <- function(x) {
  mi <- attr(x, "mi")
  if (is.null(mi)) return(invisible(x))
  cat(sprintf(paste0(
    "Pooled over %d imputations by Rubin's rules: each row's interval uses ",
    "the t distribution\nwith its own degrees of freedom (attr(x, \"mi\")",
    "$pooled); `vcov` is the total covariance.\n"
  ), mi$m))
  if (any(!is.na(x$estimate) & is.na(x$se))) {
    cat("Rows with an estimate but no SE in some imputation give the pooled",
        "estimate only; their\nbetween-imputation variance",
        "(attr(x, \"mi\")$pooled$between) is not a standard error.\n")
  }
  if (length(mi$unpooled)) {
    cat("Differing between imputations and not pooled:",
        paste(mi$unpooled, collapse = ", "), "(see attr(x, \"imputations\")).\n")
  }
  cat("\n")
  invisible(x)
}

#' The table of a several-treatment benchmark, with the pooling weights
#' @noRd
.print_bench_table <- function(x, cols) {
  if (!is.null(x$averaged_on)) cols <- c(cols, "averaged_on")
  limit <- !is.null(x$se_poisson_limit) && any(!is.na(x$se_poisson_limit))
  if (limit) cols <- c(cols, "se_poisson_limit")
  shown <- as.data.frame(x)[cols]
  numbers <- vapply(shown, is.numeric, logical(1))
  shown[numbers] <- lapply(shown[numbers], round, 4L)
  print(shown, row.names = FALSE)
  ratios <- intersect(toupper(.bench_ratio_effects), x$effect)
  if (length(ratios)) {
    cat(paste(ratios, collapse = ", "), "rows give the ratio and its",
        "interval; their SE is that of the log ratio.\n")
  }
  if (limit) {
    cat("se_poisson_limit: where the dispersion is not estimated and SE is",
        "NA, the SE at the\nPoisson limit, without the variation the",
        "dispersion adds: a lower bound.\n")
  }
  w <- attr(x, "weights")
  if (!is.null(w)) {
    cat("\nPooling weights, normalized within each treatment:\n")
    print(w, row.names = FALSE)
  }
  invisible(x)
}
