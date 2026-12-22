# naive() and stc() for survival data of the second shape. The rows, pooling
# and populations are those of the other families' benchmarks
# (benchmarks_network.R), and the effects those marginal_effects() reports
# for a fit of the same data (network_survival.R): the scalar effect (the
# hazard ratio, or for an accelerated failure time model the location
# contrast), the RMST difference and the RMST ratio, to the RMST horizon of
# mlumr(). Every row is a difference of arm scores, so its covariance is
# `L Sigma L'` over the arm scores, as for the other families.

#' The rows of one arm, as the survival likelihoods take them
#'
#' A patient-level arm's patients, or an aggregate arm's reconstructed
#' pseudo-individuals.
#' @noRd
.bench_surv_rows <- function(data, layout, units, a) {
  if (units$type[[a]] == "ipd") {
    return(.bench_arm_rows(data, layout, a, "ipd"))
  }
  pseudo <- data$agd$pseudo_ipd
  arm <- data$agd$data[[".arm"]][layout$arm_agd == a]
  pseudo[pseudo[[".arm"]] %in% arm, , drop = FALSE]
}

#' The RMST horizon of a survival benchmark, as mlumr() sets it
#'
#' Given, or the smallest over the study arms of each arm's largest observed
#' time, censored or not, from [.survival_arm_followup()], as a fit takes it
#' under every `intercepts` and `aux_by`.
#' @param setup The result of [.bench_setup()], whose units are the arms.
#' @return A list of `horizon` and `followup`, each unit's largest time.
#' @noRd
.bench_surv_horizon <- function(data, setup, rmst_horizon) {
  if (!is.null(rmst_horizon) &&
        (!is.numeric(rmst_horizon) || length(rmst_horizon) != 1L ||
           !is.finite(rmst_horizon) || rmst_horizon <= 0)) {
    stop("`rmst_horizon` must be a single positive finite time.",
         call. = FALSE)
  }
  arm <- setup$layout$mu$arm[setup$units$mu]
  followup <- stats::setNames(.survival_arm_followup(data)[arm],
                              setup$units$label)
  list(horizon = rmst_horizon %||% min(followup), followup = followup)
}

#' Require an event, and time survived without one, in every arm compared
#' @noRd
.bench_surv_events <- function(rows, labels, what) {
  # A left- or interval-censored time is an event known to an interval.
  none <- vapply(rows, function(r) !any(r[[".status"]] >= 1L), logical(1))
  if (any(none)) {
    stop(sprintf("%s needs at least one event in each arm; %s %s none.",
                 what, paste(labels[none], collapse = ", "),
                 if (sum(none) == 1L) "has" else "have"), call. = FALSE)
  }
  .surv_require_time_survived(stats::setNames(rows, labels))
}

#' naive() for survival data of the second shape
#'
#' The hazard ratios of one proportional-hazards model of every arm compared,
#' with the arm as a factor and one baseline hazard: a Cox model, or where a
#' time is left- or interval-censored the piecewise-constant baseline of the
#' two-treatment [naive()]. The RMST of each arm is that of its own
#' nonparametric estimate (Kaplan-Meier, or Turnbull for interval-censored
#' times) to the horizon, with its standard error. The arms are independent;
#' an arm's hazard and its RMST are not.
#' @noRd
.naive_network_survival <- function(data, conf_level, pool, weights,
                                    rmst_horizon) {
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights, "survival")
  units <- setup$units
  rows <- lapply(seq_len(nrow(units)), function(a) {
    .bench_surv_rows(data, setup$layout, units, a)
  })
  h <- .bench_surv_horizon(data, setup, rmst_horizon)
  keep <- which(setup$in_rows)
  labels <- units$label[keep]
  .bench_surv_events(rows[keep], labels, "The naive comparison")
  short <- h$followup[keep] < h$horizon
  if (any(short)) {
    warning(warningCondition(sprintf(paste0(
      "`rmst_horizon` = %.4g is beyond the follow-up of %s, so the ",
      "nonparametric estimate of each is carried at its last value past its ",
      "last time."
    ), h$horizon, paste(sprintf("%s (%.4g)", labels[short],
                                h$followup[keep][short]), collapse = ", ")),
    class = "mlumr_rmst_extrapolation"))
  }
  hr <- .naive_surv_hazard_ratios(rows[keep], labels)
  rmst <- lapply(rows[keep], .naive_surv_rmst, horizon = h$horizon)
  unseen <- vapply(rmst, `[[`, character(1), "unobserved")
  if (!all(is.na(unseen))) {
    warning("The RMST integrates survival from time zero, and an arm with ",
            "nobody at risk for part of that time has no nonparametric ",
            "estimate of it. The RMST rows are NA for ",
            paste(sprintf("%s (%s)", labels, unseen)[!is.na(unseen)],
                  collapse = ", "),
            ". stc() extrapolates a fitted survival model over such a time.",
            call. = FALSE)
  }

  # The components: the arms' log hazards (the first zero, as the reference),
  # then their RMSTs.
  k <- length(keep)
  n_comp <- 2L * k
  sigma <- matrix(0, n_comp, n_comp)
  sigma[seq_len(k), seq_len(k)] <- hr$vcov
  rmst_se <- vapply(rmst, `[[`, numeric(1), "se")
  diag(sigma)[k + seq_len(k)] <- ifelse(is.finite(rmst_se), rmst_se^2, 0)
  if (!is.null(hr$influence)) {
    cross <- .naive_surv_covariance(hr, rmst)
    sigma[seq_len(k), k + seq_len(k)] <- cross
    sigma[k + seq_len(k), seq_len(k)] <- t(cross)
  }
  pos <- integer(nrow(units))
  pos[keep] <- seq_len(k)
  term <- function(a, eff) {
    j <- pos[[a]]
    if (eff == "hr") {
      return(list(score = hr$coef[[j]],
                  load = replace(numeric(n_comp), j, 1)))
    }
    r <- rmst[[j]]$rmst
    # An arm with no estimate leaves only its own rows without one.
    unit <- if (is.finite(r)) 1 else NA_real_
    list(score = if (eff == "rmstd") r else log(r),
         load = replace(numeric(n_comp), k + j,
                        if (eff == "rmstd") unit else unit / r))
  }
  cell <- function(ia, ib, eff, t) {
    c(.bench_combine(ia, ib, setup$w, function(a, b) {
      .bench_pair(term(a, eff), term(b, eff))
    }), list(adjustment = "unadjusted", note = paste(
      "unadjusted: compares", .bench_compares(units$study[ia], units$study[ib])
    )))
  }
  tab <- .bench_table(setup, data.frame(label = NA_character_, pop = NA),
                      cell, sigma, conf_level)
  if (is.null(hr$influence)) {
    # The hazard ratios and the RMSTs read the same patients, so a zero
    # would be wrong; the piecewise-constant fit gives no covariance.
    is_hr <- tab$table$effect == "HR"
    tab$vcov[is_hr, !is_hr] <- NA_real_
    tab$vcov[!is_hr, is_hr] <- NA_real_
  }
  tab$table$horizon <- ifelse(tab$table$effect == "HR", NA_real_, h$horizon)
  summaries <- vector("list", nrow(units))
  summaries[keep] <- Map(function(r, m) {
    data.frame(n = nrow(r), events = sum(r[[".status"]] >= 1L),
               rmst = m$rmst, rmst_se = m$se)
  }, rows[keep], rmst)
  .mlumr_result(tab$table, "mlumr_naive_network", family = "survival",
                left_out = .subgroup_left_out(data), conf_level = conf_level,
                vcov = tab$vcov, weights = tab$weights,
                arms = .bench_arm_table(units, setup$in_rows, summaries),
                method = hr$method, knots = hr$knots, rmst_horizon = h$horizon)
}

#' The covariance of the arms' log hazards with their RMSTs
#'
#' Both are functions of the same patients, so to first order their
#' covariance is `C = sum_i u_i v_i'`, with `u_i` the change of the Cox
#' coefficients per unit weight of patient `i` and `v_i` that of the RMSTs,
#' which is zero but for the patient's own arm. The table reports the
#' model-based covariance `V` of the coefficients rather than
#' `R = sum_i u_i u_i'`, so the coefficients' influence is rescaled to it:
#' `T u_i`, with `T` the matrix for which `T R` is symmetric and positive
#' definite and `T R T' = V`. `v_i` is rescaled to the reported standard
#' error alike. The joint matrix of the table is then that of the rescaled
#' influences, a covariance matrix. `T` tends to the identity where the
#' hazards are proportional, and does not depend on the reference arm.
#' @param hr,rmst The results of [.naive_surv_hazard_ratios()] and
#'   [.naive_surv_rmst()] of each arm.
#' @return A matrix with a row per arm's log hazard and a column per arm's
#'   RMST.
#' @noRd
.naive_surv_covariance <- function(hr, rmst) {
  root <- function(m, power) {
    e <- eigen((m + t(m)) / 2, symmetric = TRUE)
    values <- pmax(e$values, max(e$values) * 1e-12)
    e$vectors %*% (values^power * t(e$vectors))
  }
  robust <- crossprod(hr$influence)
  half <- root(robust, 0.5)
  inverse <- root(robust, -0.5)
  rescale <- half %*%
    root(inverse %*% hr$vcov[-1L, -1L, drop = FALSE] %*% inverse, 0.5) %*%
    inverse
  out <- matrix(0, length(rmst), length(rmst))
  for (a in seq_along(rmst)) {
    v <- rmst[[a]]$influence
    # An arm without an estimate, or with no event before the horizon.
    if (is.null(v) || all(v == 0)) next
    v <- v * rmst[[a]]$se / sqrt(sum(v^2))
    own <- hr$influence[hr$arm == a, , drop = FALSE]
    out[-1L, a] <- rescale %*% crossprod(own, v)
  }
  out
}

#' The change of an arm's Kaplan-Meier RMST per unit weight of each patient
#'
#' With `d_j` deaths among `n_j` at risk at time `t_j`, and `A_j` the area
#' under the curve from `t_j` to the horizon, the derivative of the RMST is
#' `-sum_j A_j / (n_j - d_j) (dN_ij - Y_ij d_j / n_j)`: patient `i`'s own
#' death at `t_j` less the one expected while at risk. A time at which
#' everybody at risk dies leaves no area. Without delayed entry the squares
#' sum to Greenwood's variance.
#' @param y The [survival::Surv()] times, ties resolved by
#'   [survival::aeqSurv()] as in `fit`.
#' @param fit Their [survival::survfit()].
#' @noRd
.km_rmst_influence <- function(y, fit, horizon) {
  y <- unclass(y)
  exit <- y[, ncol(y) - 1L]
  entry <- if (ncol(y) == 3L) y[, 1L] else rep(-Inf, nrow(y))
  at <- fit$n.event > 0 & fit$time <= horizon
  if (!any(at)) return(numeric(nrow(y)))
  t <- fit$time[at]
  n <- fit$n.risk[at]
  d <- fit$n.event[at]
  area <- rev(cumsum(rev(diff(c(t, horizon)) * fit$surv[at])))
  weight <- ifelse(n > d, area / (n - d), 0)
  dies <- outer(exit, t, "==") & y[, ncol(y)] == 1
  at_risk <- outer(exit, t, ">=") & outer(entry, t, "<")
  -drop(dies %*% weight - at_risk %*% (weight * d / n))
}

#' The hazard ratios of the naive comparison of several arms
#'
#' One proportional-hazards model with the arm as a factor, the first arm
#' its reference. The Cox model where every time is exact, read as the
#' two-treatment [naive()] reads it: a partial likelihood monotone in a
#' coefficient, or a fit that did not converge, is refused. Otherwise the
#' piecewise-constant baseline of [.naive_survival_pexp()].
#' @param rows The rows of each arm, named by arm.
#' @return A list of `coef` (the log hazard of each arm against the first,
#'   zero for the first), `vcov`, `method`, for the piecewise baseline
#'   `knots`, and for the Cox model `influence` (the change of each
#'   coefficient per unit weight of each patient) and `arm`, the patients'
#'   arms.
#' @noRd
.naive_surv_hazard_ratios <- function(rows, labels) {
  cols <- c(".time", ".start_time", ".delay_time", ".status")
  pooled <- do.call(rbind, lapply(rows, `[`, cols))
  k <- length(labels)
  # One 0/1 column per arm but the first: a factor in a formula would be
  # coded by the session's `contrasts` option.
  arm <- rep(seq_len(k), vapply(rows, nrow, integer(1)))
  X <- outer(arm, seq_len(k)[-1L], "==") * 1
  pad <- function(coef, V) {
    list(coef = c(0, unname(coef)), vcov = rbind(0, cbind(0, unname(V))))
  }
  if (any(pooled[[".status"]] %in% c(2L, 3L))) {
    knots <- .naive_pexp_knots(pooled, 7L)
    fit <- .surv_ml_fit(pooled, X,
                        .surv_model_spline(.build_mspline_basis(knots, 0L)))
    .validate_surv_ml_fit(fit, "pooled")
    beta <- length(fit$par) - k + 1L + seq_len(k - 1L)
    V <- .surv_ml_covariance(fit, "pooled", reported = beta)[beta, beta,
                                                             drop = FALSE]
    se <- sqrt(diag(V))
    if (any(!is.finite(fit$beta)) || any(!is.finite(se)) || any(se <= 0) ||
          any(abs(fit$beta) > 20) || any(se > 10)) {
      stop("The naive comparison did not produce estimable hazard ratios ",
           "(coefficients ", paste(format(fit$beta, digits = 4), collapse = ", "),
           "). This usually means some arms are separated in time, or the ",
           "censoring leaves a hazard ratio unidentified, so the likelihood ",
           "has no interior maximum.", call. = FALSE)
    }
    return(c(pad(fit$beta, V), list(method = "pexp",
                                    knots = knots[c("internal", "boundary")])))
  }
  frame <- data.frame(entry = pooled[[".delay_time"]], time = pooled[[".time"]],
                      event = as.integer(pooled[[".status"]] == 1L))
  formula <- if (any(frame$entry > 0)) {
    survival::Surv(entry, time, event) ~ X
  } else {
    survival::Surv(time, event) ~ X
  }
  # As in the two-treatment comparison, coxph()'s warnings are what say the
  # partial likelihood has no interior maximum.
  cox_warnings <- character(0)
  cox <- withCallingHandlers(
    survival::coxph(formula, data = frame),
    warning = function(w) {
      cox_warnings <<- c(cox_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  monotone <- grepl("may be infinite", cox_warnings, fixed = TRUE)
  unconverged <- !monotone &
    (grepl("did not converge", cox_warnings, fixed = TRUE) |
       grepl("Ran out of iterations", cox_warnings, fixed = TRUE))
  for (w in cox_warnings[!monotone & !unconverged]) warning(w, call. = FALSE)
  coef <- stats::coef(cox)
  V <- stats::vcov(cox)
  if (any(monotone) || any(unconverged)) {
    stop("The naive Cox comparison has no interior maximum: coxph() ",
         "reported ", paste(sQuote(cox_warnings[monotone | unconverged]),
                            collapse = "; "),
         ", which happens when no risk set compares two arms in both ",
         "directions. Its coefficients describe where the iteration stopped ",
         "rather than the data. Use mlumr(), whose prior makes the posterior ",
         "proper.", call. = FALSE)
  }
  if (any(!is.finite(coef)) || any(!is.finite(V)) || any(diag(V) <= 0)) {
    stop("The naive Cox comparison did not produce estimable hazard ratios. ",
         "This usually means some arms are separated in time, so the ",
         "partial likelihood has no interior maximum.", call. = FALSE)
  }
  c(pad(coef, V), list(
    method = "cox", knots = NULL, arm = arm,
    influence = as.matrix(stats::residuals(cox, type = "dfbeta"))
  ))
}

#' The RMST of one arm's nonparametric survival estimate, and its standard
#' error
#'
#' Kaplan-Meier, with delayed entry where the arm has it, or for left- or
#' interval-censored times the Turnbull estimate, as [survival::survfit()]
#' gives them; the restricted mean carries the curve at its last value past
#' the arm's last time. The Turnbull estimate does not take delayed entry, so
#' an arm with both has no estimate (`NA`). Neither has an arm with nobody at
#' risk for part of the time before the horizon.
#' @return A list of `rmst`, `se`, `unobserved` ([.unobserved_time()]) and,
#'   for exact times, `influence` ([.km_rmst_influence()]).
#' @noRd
.naive_surv_rmst <- function(r, horizon) {
  status <- r[[".status"]]
  interval <- any(status %in% c(2L, 3L))
  delayed <- any(r[[".delay_time"]] > 0, na.rm = TRUE)
  none <- list(rmst = NA_real_, se = NA_real_, unobserved = NA_character_)
  if (interval && delayed) return(none)
  if (delayed) {
    none$unobserved <- .unobserved_time(r[[".delay_time"]], r[[".time"]],
                                        status == 1L, horizon)
    if (!is.na(none$unobserved)) return(none)
  }
  fit <- if (interval) {
    lower <- ifelse(status == 2L, NA,
                    ifelse(status == 3L, r[[".start_time"]], r[[".time"]]))
    upper <- ifelse(status == 0L, NA, r[[".time"]])
    survival::survfit(survival::Surv(lower, upper, type = "interval2") ~ 1)
  } else {
    y <- survival::aeqSurv(if (delayed) {
      survival::Surv(r[[".delay_time"]], r[[".time"]], status == 1L)
    } else {
      survival::Surv(r[[".time"]], status == 1L)
    })
    survival::survfit(y ~ 1)
  }
  # Before its first time the curve is at one, which summary() refuses.
  tab <- if (horizon < min(fit$time)) {
    c(rmean = horizon, `se(rmean)` = 0)
  } else {
    summary(fit, rmean = horizon)$table
  }
  list(rmst = unname(tab[["rmean"]]), se = unname(tab[["se(rmean)"]]),
       unobserved = NA_character_,
       influence = if (!interval) .km_rmst_influence(y, fit, horizon))
}

#' The first time before `horizon` at which an arm has nobody at risk while
#' some of its patients have still to enter
#'
#' A delayed-entry Kaplan-Meier estimate is conditional on survival to the
#' first entry, takes survival as constant over a gap in the risk set, and
#' stays at zero once everybody at risk has died, whoever enters later.
#' @param event Logical: the exit is an event.
#' @return A phrase saying when, or `NA` where somebody is always at risk.
#' @noRd
.unobserved_time <- function(entry, time, event, horizon = Inf) {
  phrase <- function(from, to) {
    sprintf("nobody at risk from %.4g to %.4g", from, to)
  }
  observed <- .risk_intervals(entry, time, max(time))
  start <- observed[[1L]][["lo"]]
  if (start > 0) return(phrase(0, start))
  end <- observed[[1L]][["hi"]]
  out <- NA_character_
  if (length(observed) > 1L && end < horizon) {
    out <- phrase(end, observed[[2L]][["lo"]])
  }
  # Somebody enters at the very time the last one at risk dies: no gap, but
  # the estimate is zero from there on.
  later <- entry[entry > 0 & entry < end]
  for (u in sort(unique(later[later < horizon]))) {
    at_risk <- entry < u & time >= u
    if (all(time[at_risk] == u & event[at_risk])) {
      return(sprintf("everybody at risk dies at %.4g, when others enter", u))
    }
  }
  out
}

#' Covariate rows of a target population and their weights, for survival
#'
#' As marginal_effects() standardizes: a patient-level population's patients,
#' equally weighted; an aggregate one the integration points of its arms,
#' each arm weighted by its pseudo-individuals and its points equally.
#' @return A list of `X` and `w` (weights that sum to one).
#' @noRd
.bench_surv_target <- function(data, layout, pop) {
  cov_names <- data$covariates
  ipd <- which(layout$pop_ipd == pop)
  if (length(ipd)) {
    return(list(X = .stc_survival_design(data$ipd$data[ipd, , drop = FALSE],
                                         cov_names),
                w = rep(1 / length(ipd), length(ipd))))
  }
  rows <- which(layout$pop_agd == pop)
  agd <- data$agd$data
  n_arm <- tabulate(match(data$agd$pseudo_ipd[[".arm"]], agd[[".arm"]]),
                    nrow(agd))[rows]
  w <- .stacked_point_weights(data, n_arm, dim(data$integration_points)[2L],
                              rows)
  list(X = .stc_survival_design(.bench_points(data, rows), cov_names),
       w = w / sum(w))
}

#' stc() for survival data of the second shape
#'
#' Every arm in a row is fitted, as the two-treatment STC fits its two arms:
#' with `aux_by = ".study"` or `".trt"` each on its own, a patient-level arm
#' with its covariates and an aggregate arm without; with `"none"` each pair
#' of arms of two treatments together, with one baseline shape and the
#' covariate effects of the patient-level arm, an aggregate arm entering
#' through its integration points as in the two-treatment shared-shape fit.
#' An arm's scores in a target are its fitted curve standardized over the
#' target's rows. The standard errors come from a bootstrap of every arm's
#' rows, which reproduces the two-treatment one for two arms.
#' @noRd
.stc_network_survival <- function(data, conf_level, population, pool,
                                  weights, distribution, n_boot, seed,
                                  rmst_horizon, n_knots, knots, shared,
                                  mspline_degree, at_time = NULL,
                                  aux_reg = NULL) {
  # The shape regression's covariates, or NULL, and their SDs over the
  # patient-level data, the unit of mlumr()'s prior.
  anc <- aux_reg$index
  anc_scale <- if (!is.null(anc)) {
    .stc_aux_scale(data$ipd$data, data$covariates[anc])
  }
  dist <- .stc_survival_distribution(distribution, mspline_degree,
                                     regressed = !is.null(anc))
  info <- .survival_distribution_info(distribution)
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights, "survival")
  layout <- setup$layout
  units <- setup$units
  pops <- layout$populations
  if (is.null(population) && nrow(pops) == 1L) population <- pops$label
  targets <- .network_targets(list(layout = layout), population,
                              !is.null(population), NULL, newdata_ok = FALSE)
  is_ipd <- units$type == "ipd"
  rows <- lapply(seq_len(nrow(units)), function(a) {
    .bench_surv_rows(data, layout, units, a)
  })
  h <- .bench_surv_horizon(data, setup, rmst_horizon)
  keep <- which(setup$in_rows)
  .bench_surv_events(rows[keep], units$label[keep], "Survival STC")
  .warn_rmst_extrapolation(
    h$horizon, h$followup[keep], shared = shared,
    groups = list(
      followup = if (shared) {
        rep(max(h$followup[keep]), length(keep))
      } else {
        h$followup[keep]
      },
      words = if (shared) "the shared baseline" else units$label[keep],
      flexible = dist$flexible
    )
  )

  # The scalar effect of mlumr() for this distribution and sharing.
  scalar <- if (info$is_ph) {
    "hr"
  } else if ((!shared && info$n_aux > 0L) || !is.null(anc)) {
    "exp_delta_eta"
  } else {
    "tr"
  }
  # The times the scalar is read at, as marginal_effects() reads them: a
  # hazard ratio between arms of different shapes (a shape per arm, for a
  # distribution with one), or under a shape regression, where the shape
  # varies with the covariates, has no default time and is left out unless
  # `at_time` gives times; between arms of one shape it is by default the
  # limit at the start of follow-up. The same times serve the point
  # estimate and every resample. `NA` stands for the AFT contrast.
  by_time <- info$is_ph && (dist$flexible || info$n_aux > 0L) &&
    (!shared || !is.null(anc))
  if (!is.null(at_time) && !info$is_ph) {
    stop("`at_time` applies only to the hazard ratio of a ",
         "proportional-hazards distribution; the scalar of this ",
         "distribution is a location contrast with no evaluation time.",
         call. = FALSE)
  }
  slots <- if (!info$is_ph) {
    NA_real_
  } else if (!is.null(at_time)) {
    if (!is.numeric(at_time) || !length(at_time) || anyNA(at_time) ||
          any(!is.finite(at_time)) || any(at_time < 0) ||
          anyDuplicated(at_time)) {
      stop("`at_time` must be distinct finite non-negative times.",
           call. = FALSE)
    }
    if (by_time && !is.null(anc) && any(at_time == 0)) {
      stop(.hr_regressed_text("zero"), call. = FALSE)
    }
    if (by_time && any(at_time == 0)) {
      stop("`at_time = 0` is the limit at the start of follow-up, which has ",
           "a closed form only between arms of one baseline shape; with a ",
           "shape per arm give positive times.", call. = FALSE)
    }
    at_time
  } else if (by_time) {
    text <- if (!is.null(anc)) .hr_regressed_text("omit") else paste0(
      "The hazard ratio is left out: with a baseline shape per arm it ",
      "changes with time and has no default time. Pass `at_time` with the ",
      "fitted prediction times marginal_effects() reads it at for the ",
      "hazard ratio at those times; the RMST effects do not depend on a ",
      "time."
    )
    .hr_omitted_signal(text)
    numeric(0)
  } else {
    0
  }
  setup$effects <- c("rmstd", "rmstr", "chr", rep(scalar, length(slots)))
  # mlumr()'s linear predictor of an accelerated failure time model is the
  # log time scale; flexsurv's exponential and gamma locate by the log rate.
  aft_sign <- if (isTRUE(dist$dist_fs %in% c("exp", "gamma"))) -1 else 1

  cov_names <- data$covariates
  design <- function(a, frame) {
    if (is_ipd[[a]]) {
      .stc_survival_design(frame, cov_names)
    } else {
      matrix(numeric(0), nrow(frame), 0L)
    }
  }
  status <- unlist(lapply(rows[keep], `[[`, ".status"))
  delay <- unlist(lapply(rows[keep], `[[`, ".delay_time"))
  # flexsurvreg() where it fits the data as they stand, as in the
  # two-treatment STC.
  use_flexsurv <- !dist$flexible && !shared && all(status %in% c(0L, 1L)) &&
    !any(delay > 0, na.rm = TRUE) && is.null(anc)
  parts <- stats::setNames(rows[keep], units$label[keep])
  degree <- info$mspline_degree
  specs <- if (dist$flexible && (shared || !is.null(anc))) {
    # One set of knots for every arm, shared or under shape regression.
    cols <- c(".time", ".start_time", ".delay_time", ".status")
    every <- do.call(rbind, lapply(parts, `[`, cols))
    spec <- .shared_basis(data, every, every[0L, ], knots, n_knots, degree,
                          parts = if (shared) parts else list())
    if (!shared) {
      .warn_group_baselines(rep(list(spec), length(parts)),
                            lapply(seq_along(parts), function(i) parts[i]),
                            names(parts), "the smoothing decides")
    }
    list(spec)
  } else if (dist$flexible && is.null(knots)) {
    .matched_group_bases(parts, n_knots, degree, words = names(parts))
  } else if (dist$flexible) {
    .user_group_bases(knots, parts, degree)
  } else if (!is.null(knots)) {
    stop("`knots` applies only to `distribution = \"mspline\"` or ",
         "\"pexp\".", call. = FALSE)
  }
  spec_of <- function(a) {
    if (shared || !is.null(anc)) specs[[1L]] else specs[[match(a, keep)]]
  }

  # One arm on its own.
  fit_arm <- function(a, frame) {
    X <- design(a, frame)
    label <- units$label[[a]]
    if (use_flexsurv) {
      frame$.stc_event <- as.integer(frame[[".status"]] == 1L)
      rhs <- if (ncol(X)) {
        Reduce(function(left, right) call("+", left, right),
               lapply(cov_names, as.name))
      } else {
        1
      }
      fs <- flexsurv::flexsurvreg(
        stats::as.formula(call("~", quote(survival::Surv(.time, .stc_event)),
                               rhs)),
        data = frame, dist = dist$dist_fs
      )
      .validate_flexsurv_fit(fs, label)
      est <- unname(fs$res.t[, "est"])
      n_base <- length(flexsurv::flexsurv.dists[[dist$dist_fs]]$pars)
      return(list(base = est[seq_len(n_base)], beta = est[-seq_len(n_base)],
                  model = .surv_model_parametric(dist$dist_fs),
                  time_scale = max(frame[[".time"]])))
    }
    model <- if (dist$flexible) {
      spec <- spec_of(a)
      .surv_model_spline(spec, .surv_smoothing_sd(frame, X, spec))
    } else {
      .surv_model_parametric(dist$dist_fs)
    }
    fit <- if (!is.null(anc) && ncol(X) > 0L) {
      .stc_anc_fit(frame, X, model, anc, anc_scale)
    } else {
      .surv_ml_fit(frame, X, model)
    }
    .validate_surv_ml_fit(fit, label)
    .surv_ml_covariance(fit, label)
    fit
  }
  # Two arms with one baseline shape: the shared-shape fit of the
  # two-treatment STC for a patient-level arm and an aggregate one, and one
  # likelihood with a shift for the second arm otherwise. Returns the fit
  # and the value of the shift's column for each arm.
  fit_pair <- function(a, b, fa, fb, warm = NULL) {
    if (xor(is_ipd[[a]], is_ipd[[b]])) {
      i <- if (is_ipd[[a]]) a else b
      m <- if (is_ipd[[a]]) b else a
      obs_i <- if (i == a) fa else fb
      obs_m <- if (m == a) fa else fb
      X_i <- design(i, obs_i)
      X_int <- .stc_survival_design(
        .bench_points(data, which(layout$arm_agd == m)), cov_names
      )
      model <- if (dist$flexible) {
        spec <- spec_of(a)
        .surv_model_spline(spec, .surv_joint_smoothing_sd(
          obs_i, X_i, obs_m, X_int, spec, warm = warm
        ))
      } else {
        .surv_model_parametric(dist$dist_fs)
      }
      fitter <- if (dist$flexible) {
        .surv_joint_fit_spline
      } else {
        .surv_joint_fit_parametric
      }
      fit <- if (!is.null(anc)) {
        .stc_anc_fit(obs_i, X_i, model, anc, anc_scale, obs_b = obs_m,
                     X_int = X_int, warm = warm)
      } else {
        fitter(obs_i, X_i, obs_m, X_int, model, warm = warm)
      }
      shift <- stats::setNames(c(0, 1), c(i, m))
    } else {
      cols <- c(".time", ".start_time", ".delay_time", ".status")
      obs <- rbind(fa[cols], fb[cols])
      X <- cbind(second = rep(c(0, 1), c(nrow(fa), nrow(fb))),
                 rbind(design(a, fa), design(b, fb)))
      model <- if (dist$flexible) {
        spec <- spec_of(a)
        .surv_model_spline(spec, .surv_smoothing_sd(obs, X, spec))
      } else {
        .surv_model_parametric(dist$dist_fs)
      }
      fit <- if (!is.null(anc) && ncol(X) > 1L) {
        .stc_anc_fit(obs, X, model, anc + 1L, anc_scale)
      } else {
        .surv_ml_fit(obs, X, model)
      }
      shift <- stats::setNames(c(0, 1), c(a, b))
    }
    .validate_surv_ml_fit(fit, "both")
    .surv_ml_covariance(fit, "both")
    list(fit = fit, shift = shift)
  }
  # An arm's scores over rows `X` with weights `w`: the scalar at each slot
  # (`s1`, `s2`, ...), the RMST and its logarithm, and the log of the
  # cumulative hazard -log S of the standardized curve at the horizon.
  score_arm <- function(fit, X, w) {
    lp <- if (length(fit$beta)) drop(X %*% fit$beta) else rep(0, nrow(X))
    std <- .surv_ml_standardize(fit, X, h$horizon, w)
    n <- length(lp)
    # The shifts of the regressed shapes at these rows (zero without one).
    la <- .surv_anc_shift(fit, X)
    s <- vapply(slots, function(at) {
      if (!info$is_ph) {
        return(aft_sign * sum(w * (fit$base[fit$model$lp_base] + lp)) /
                 sum(w))
      }
      if (at == 0) {
        # One shape: at the start of follow-up the survival weights are
        # one, and the limit is that of the hazards alone, read where the
        # baseline ratio of the two arms of a pair cancels.
        log_h <- fit$model$hazard(rep(fit$time_scale, n))$logh(fit$base, lp)
        return(.weighted_log_mean_exp(log_h, w))
      }
      # At a time: the marginal hazard E[h S] / E[S] over the rows.
      log_h <- fit$model$hazard(rep(at, n))$logh(fit$base, lp, la)
      H <- fit$model$between(numeric(n), rep(at, n))$H(fit$base, lp, la)
      .weighted_log_mean_exp(log_h - H, w) - .weighted_log_mean_exp(-H, w)
    }, numeric(1))
    c(stats::setNames(s, sprintf("s%d", seq_along(s))), r = std$rmst,
      l = log(std$rmst), c = log(std$cumhaz))
  }
  goals <- lapply(seq_len(nrow(targets)), function(t) {
    .bench_surv_target(data, layout, targets$pop[[t]])
  })
  one_row <- list(X = matrix(numeric(0), 1L, 0L), w = 1)
  # The components a row reads: per arm, or per pair of arms with one
  # shape, and per target, where the arm has covariates to standardize.
  key <- function(a, b, arm, t) {
    pair <- if (shared) paste(min(a, b), max(a, b), sep = "-") else "0"
    covariates <- if (shared) any(is_ipd[c(a, b)]) else is_ipd[[arm]]
    sprintf("%s|%d|%d", pair, arm, if (covariates) t else 0L)
  }
  pairs <- if (shared) {
    grid <- utils::combn(keep, 2L)
    grid[, units$trt[grid[1L, ]] != units$trt[grid[2L, ]], drop = FALSE]
  }
  scores <- function(frames, warm = NULL) {
    out <- list()
    fits <- list()
    if (!shared) {
      for (a in keep) {
        fit <- fit_arm(a, frames[[a]])
        fits[[units$label[[a]]]] <- fit
        if (!is_ipd[[a]]) {
          out[[key(a, a, a, 0L)]] <- score_arm(fit, one_row$X, one_row$w)
          next
        }
        for (t in seq_along(goals)) {
          out[[key(a, a, a, t)]] <- score_arm(fit, goals[[t]]$X, goals[[t]]$w)
        }
      }
    } else {
      for (p in seq_len(ncol(pairs))) {
        a <- pairs[1L, p]
        b <- pairs[2L, p]
        agd <- c(a, b)[!is_ipd[c(a, b)]]
        # The targets the pair's rows are formed in: where its aggregate arms
        # are observed, and with no patient-level arm none (their contrast is
        # observed or crude).
        at <- if (length(agd) == 2L) {
          0L
        } else {
          which(vapply(seq_along(goals), function(t) {
            all(units$pop[agd] == targets$pop[[t]])
          }, logical(1)))
        }
        if (!length(at)) next
        name <- paste(units$label[c(a, b)], collapse = " and ")
        pf <- fit_pair(a, b, frames[[a]], frames[[b]], warm[[name]]$fit)
        fits[[name]] <- pf
        for (t in at) {
          X <- if (t == 0L) one_row else goals[[t]]
          for (arm in c(a, b)) {
            out[[key(a, b, arm, t)]] <- score_arm(
              pf$fit, cbind(pf$shift[[as.character(arm)]], X$X), X$w
            )
          }
        }
      }
    }
    list(values = unlist(out), fits = fits)
  }

  point_run <- scores(rows)
  point <- point_run$values
  n_comp <- length(point)
  .stc_network_out_of_family(point_run$fits, dist$dist_fs, distribution,
                             shared)
  sigma <- matrix(NA_real_, n_comp, n_comp)
  n_ok <- 0L
  if (n_boot > 0L) {
    # Seeded without perturbing the session's random number stream.
    if (!is.null(seed)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        saved_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
        on.exit(assign(".Random.seed", saved_seed, envir = globalenv()), # nolint: object_name_linter.
                add = TRUE)
      } else {
        on.exit(suppressWarnings(rm(".Random.seed", envir = globalenv())),
                add = TRUE)
      }
      set.seed(seed)
    }
    # Each arm's rows are resampled on their own, in the order of the arms,
    # as the two-treatment STC resamples its index and comparator arms.
    boot <- vapply(seq_len(n_boot), function(b) {
      frames <- rows
      for (a in keep) {
        frames[[a]] <- rows[[a]][sample(nrow(rows[[a]]), replace = TRUE), ,
                                 drop = FALSE]
      }
      if (any(vapply(frames[keep], function(r) !any(r[[".status"]] >= 1L),
                     logical(1)))) {
        return(rep(NA_real_, n_comp))
      }
      tryCatch({
        .surv_require_time_survived(stats::setNames(frames[keep],
                                                    units$label[keep]))
        unname(scores(frames, point_run$fits)$values[names(point)])
      }, error = function(e) rep(NA_real_, n_comp))
    }, numeric(n_comp))
    boot <- matrix(boot, nrow = n_comp)
    ok <- colSums(!is.finite(boot)) == 0L
    n_ok <- sum(ok)
    if (n_ok < n_boot) {
      warning(sprintf(paste0(
        "Bootstrap successes: %d/%d. The standard errors use the successful ",
        "resamples; consider another `distribution` or a larger `n_boot`."
      ), n_ok, n_boot), call. = FALSE)
    }
    if (n_ok >= 2L) sigma <- stats::cov(t(boot[, ok, drop = FALSE]))
  }

  quantity <- c(rmstd = "r", rmstr = "l", chr = "c")
  # .bench_table() reads the effects in order, every target and pair of
  # each before the next, and the crude rows after them in the same order:
  # the k-th block of the scalar is the k-th slot. Each row's slot is kept.
  calls_per_effect <- NULL
  slot_of_call <- function(eff, n_call) {
    if (eff %in% names(quantity)) return(NA_integer_)
    as.integer((n_call - 1L) %/% calls_per_effect) + 1L
  }
  slots_seen <- new.env(parent = emptyenv())
  slots_seen$row <- integer(0)
  slots_seen$crude <- integer(0)
  slots_seen$n_scalar <- 0L
  slots_seen$n_crude <- 0L
  pair_row <- function(a, b, eff, t, slot = NA_integer_) {
    q <- if (eff %in% names(quantity)) quantity[[eff]] else sprintf("s%d", slot)
    names <- paste(c(key(a, b, a, t), key(a, b, b, t)), q, sep = ".")
    j <- match(names, names(point))
    load <- numeric(n_comp)
    load[j[1L]] <- 1
    load[j[2L]] <- load[j[2L]] - 1
    list(estimate = unname(point[j[1L]] - point[j[2L]]), load = load)
  }
  missing <- function(note) {
    list(estimate = NA_real_, load = rep(NA_real_, n_comp),
         adjustment = "not available", note = note)
  }
  cell <- function(ia, ib, eff, t) {
    slot <- NA_integer_
    if (!eff %in% names(quantity)) {
      slots_seen$n_scalar <- slots_seen$n_scalar + 1L
      slot <- slot_of_call(eff, slots_seen$n_scalar)
    }
    slots_seen$row <- c(slots_seen$row, slot)
    away <- .bench_unavailable(setup, targets, is_ipd, ia, ib, t)
    if (!is.null(away)) return(missing(away))
    row <- .bench_combine(ia, ib, setup$w, function(a, b) {
      pair_row(a, b, eff, t, slot)
    })
    if (any(is_ipd[c(ia, ib)])) {
      return(c(row, list(adjustment = "adjusted", note = NA_character_)))
    }
    c(row, list(adjustment = "observed",
                note = .bench_observed_note(setup$pooled)))
  }
  crude <- function(ia, ib, eff) {
    note <- .bench_crude_note(units, is_ipd, ia, ib)
    if (!is.null(note)) {
      note <- paste0(note, ", by the arms' fitted curves; naive() gives the ",
                     "Cox and Kaplan-Meier contrasts")
    }
    slot <- NA_integer_
    if (!eff %in% names(quantity)) {
      slots_seen$n_crude <- slots_seen$n_crude + 1L
      slot <- as.integer((slots_seen$n_crude - 1L) %/% crude_per_effect) + 1L
    }
    if (is.null(note)) return(NULL)
    slots_seen$crude <- c(slots_seen$crude, slot)
    c(.bench_combine(ia, ib, setup$w, function(a, b) {
      pair_row(a, b, eff, 0L, slot)
    }), list(adjustment = "unadjusted", note = note))
  }
  # Calls of `cell` per effect: every target and contrast.
  trt_pairs <- utils::combn(seq_len(max(units$trt)), 2L)
  n_sets <- sum(apply(trt_pairs, 2L, function(p) {
    if (setup$pooled) 1L else sum(units$trt == p[1L]) * sum(units$trt == p[2L])
  }))
  calls_per_effect <- nrow(targets) * n_sets
  crude_per_effect <- n_sets
  tab <- .bench_table(setup, targets, cell, sigma, conf_level, crude)
  slot <- c(slots_seen$row, slots_seen$crude)
  if (!is.null(tab$table$averaged_on)) {
    tab$table$averaged_on[tab$table$effect == "CHR"] <- "log cumulative hazard"
  }
  scalar_row <- tab$table$effect == toupper(scalar)
  # As in marginal_effects(): no `at_time` column without a scalar row.
  tab$table$at_time <- if (any(scalar_row)) {
    ifelse(scalar_row, slots[pmax(slot, 1L)], NA_real_)
  }
  if (length(slots) > 1L) {
    # Several times: each row names its time.
    named <- ifelse(scalar_row,
                    sprintf("%s at t = %s", tab$table$variable,
                            .surv_time_labels(slots)[pmax(slot, 1L)]),
                    tab$table$variable)
    tab$table$variable <- named
    dimnames(tab$vcov) <- list(named, named)
  }
  tab$table$horizon <- ifelse(scalar_row, NA_real_, h$horizon)
  summaries <- vector("list", nrow(units))
  summaries[keep] <- lapply(rows[keep], function(r) {
    data.frame(model = TRUE, n = nrow(r), events = sum(r[[".status"]] >= 1L))
  })
  .mlumr_result(tab$table, "mlumr_stc_network", family = "survival",
                left_out = .subgroup_left_out(data), conf_level = conf_level,
                vcov = tab$vcov, weights = tab$weights,
                arms = .bench_arm_table(units, setup$in_rows, summaries),
                distribution = distribution,
                aux_by = if (shared) "none" else "per arm",
                rmst_horizon = h$horizon, n_boot = n_ok,
                n_boot_requested = n_boot,
                knots = if (dist$flexible) {
                  lapply(specs, `[`, c("internal", "boundary"))
                },
                fits = if (shared) {
                  lapply(point_run$fits, `[[`, "fit")
                } else {
                  point_run$fits
                })
}

#' Warn where an STC fit left the parameter space of mlumr()'s model
#'
#' flexsurv admits a negative Gompertz shape and a negative generalized gamma
#' `Q`, which the Bayesian models of the same name do not, as the
#' two-treatment [stc()] says.
#' @param fits The fits of [.stc_network_survival()], named by arm or pair.
#' @noRd
.stc_network_out_of_family <- function(fits, dist_fs, distribution, shared) {
  par_name <- switch(dist_fs %||% "", gompertz = "shape", gengamma = "Q", NULL)
  if (is.null(par_name)) return(invisible(NULL))
  value <- vapply(fits, function(f) {
    fit <- if (shared) f$fit else f
    unname(fit$model$natural_base(fit$base)[par_name])
  }, numeric(1))
  if (any(value < 0)) {
    warning(sprintf(paste0(
      "The STC '%s' fit of %s has %s < 0, outside the parameter space of ",
      "mlumr()'s '%s' model (%s > 0), so the two fits are different families ",
      "there. Compare the RMST estimands, or choose a distribution whose ",
      "parameter spaces agree."
    ), distribution, paste(names(value)[value < 0], collapse = ", "),
    par_name, distribution, par_name), call. = FALSE)
  }
  invisible(NULL)
}
