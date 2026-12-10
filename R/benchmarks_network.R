# naive() and stc() for data with more than two treatments or studies. The
# rows, effect scales and pooling are those of marginal_effects() for a fit
# of the same data (network_estimands.R): one contrast per pair of an arm of
# the earlier treatment and an arm of the later one, or with
# pool = "treatment" the weighted scores of the arms of each treatment, on
# the effect's scale `h`. Every contrast is a difference of arm scores, and
# every arm score is a function of that arm's own estimates: the crude
# summary of its data, or for stc() the coefficients of its outcome model.
# The arms are independent, so the covariance of all the rows is
# `L Sigma L'`, with `Sigma` block diagonal over the arms and `L` the
# delta-method loadings of each row on them; rows that share an arm covary
# through it, and a pooled row is the weighted sum of its pairs' rows.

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

#' Refuse multiply imputed data of the second shape in naive() and stc()
#'
#' Rubin's rules in [.rubin_pool()] pool the scalar fields of a two-treatment
#' result; a table of contrasts with its covariance is not pooled.
#' @param data One imputation.
#' @noRd
.refuse_imputed_network <- function(data, what) {
  if (.is_network_data(data)) {
    stop(sprintf(paste0(
      "%s() does not take multiply imputed data of several treatments or ",
      "studies: its result is a table of contrasts, which is not pooled ",
      "across imputations. Call it on one imputation, ",
      "`data$imputations[[k]]`."
    ), what), call. = FALSE)
  }
  invisible(TRUE)
}

#' Arms, populations, pooling weights and effects of a benchmark
#'
#' The layout of a fit with one intercept per arm gives the arms (as the
#' units of marginal_effects()) and the study populations.
#' @noRd
.bench_setup <- function(data, pool, weights) {
  layout <- .layout_skeleton(data, model = "spfa", intercepts = "study")
  units <- .network_units(list(layout = layout))
  units$type <- data$arms$type
  units$pop <- layout$populations$pop[match(units$study,
                                            layout$populations$study)]
  pool <- .validate_choice(pool, c("none", "treatment"), "pool")
  if (pool == "none" && !is.null(weights)) {
    stop("`weights` apply with pool = \"treatment\".", call. = FALSE)
  }
  family <- data$family
  list(layout = layout, units = units, family = family,
       pooled = pool == "treatment",
       w = if (pool == "treatment") .pool_weights(units, weights),
       effects = setdiff(get_family_config(family)$effect_measures, "smd"))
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
#' `n` (binomial), `E` (counts), and for the normal family `outcome_n`,
#' required where there is more than one row.
#' @noRd
.bench_row_weights <- function(agd, family) {
  if (.is_count_family(family)) return(as.numeric(agd$.E))
  n <- as.numeric(agd$.n %||% rep(NA_real_, nrow(agd)))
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
#' variation of the arm's patients beyond the Poisson at `1 / phi`.
#' @param inv_phi The estimate of `1 / phi`; zero or `NA` adds nothing.
#' @return A list: `summary` (a one-row data frame) and one element per
#'   effect, each a list of `score` and `se` on the effect's scale.
#' @noRd
.bench_crude <- function(data, layout, arm, family, inv_phi = 0) {
  ipd <- .bench_arm_rows(data, layout, arm, "ipd")
  is_ipd <- !is.null(ipd) && nrow(ipd) > 0L
  agd <- if (!is_ipd) .bench_arm_rows(data, layout, arm, "agd")
  if (family == "binomial") {
    if (is_ipd) {
      n <- nrow(ipd)
      r <- sum(ipd$.outcome)
      p_eff <- bound_probability(r / n, n)
      var_p <- p_eff * (1 - p_eff) / n
    } else {
      n <- sum(agd$.n)
      r <- sum(agd$.r)
      p_eff <- bound_probability(r / n, n)
      # The strata of an arm, with the boundary correction of the pooled n.
      row_p <- bound_probability(agd$.r / agd$.n, n)
      var_p <- sum(.normalize_weights(agd$.n)^2 * row_p * (1 - row_p) /
                     agd$.n)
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
      m <- mean(ipd$.outcome)
      v <- stats::var(ipd$.outcome) / n
    } else {
      w <- .normalize_weights(.bench_row_weights(agd, family))
      n <- sum(agd$.n %||% NA_real_)
      m <- sum(w * agd$.y)
      v <- sum(w^2 * agd$.se^2)
    }
    return(list(summary = data.frame(n = n, outcome = m),
                md = list(score = m, se = sqrt(v))))
  }
  if (is_ipd) {
    n <- nrow(ipd)
    events <- sum(ipd$.outcome)
    exposure <- ipd$.exposure
    per_patient <- rep(1, n)
  } else {
    n <- sum(agd$.n %||% NA_real_)
    events <- sum(agd$.r)
    exposure <- agd$.E
    per_patient <- agd$.n
  }
  extra <- 0
  if (isTRUE(inv_phi > 0)) {
    # A row's exposure divided equally among its patients.
    share <- exposure / sum(exposure)
    extra <- inv_phi * sum(share^2 / per_patient)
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
#' One rate per patient-level arm, with the exposure offset, and one
#' dispersion: with one such arm the intercept-only model of the
#' two-treatment [naive()]. `NA`, with a warning, where there is none to
#' estimate it from.
#' @return The estimate of `1 / phi`, or `NA`.
#' @noRd
.bench_naive_dispersion <- function(data, layout) {
  ipd <- data$ipd$data
  reason <- if (is.null(ipd) || !nrow(ipd)) {
    "there are no patient-level arms"
  } else if (all(ipd$.outcome == 0)) {
    "they have no events"
  }
  if (is.null(reason)) {
    ipd$.arm_f <- factor(layout$arm_ipd)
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
          "standard errors and intervals are the Poisson ones, which are too ",
          "narrow for overdispersed counts.", call. = FALSE)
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
#' vector over all of them) and, for a normal mean whose log is kept, `log`;
#' a difference of two such means is formed from the logs.
#' @noRd
.bench_pair <- function(ta, tb, adjustment, note = NA_character_) {
  estimate <- if (!is.null(ta$log) && !is.null(tb$log)) {
    .exp_difference_logs(ta$log, tb$log)
  } else {
    ta$score - tb$score
  }
  list(adjustment = adjustment, estimate = estimate, load = ta$load - tb$load,
       note = note)
}

#' A row that is not available, with its reason
#' @noRd
.bench_missing <- function(n_comp, note) {
  list(adjustment = "not available", estimate = NA_real_,
       load = rep(NA_real_, n_comp), note = note)
}

#' Assemble the rows of a benchmark in the order of marginal_effects()
#'
#' @param setup `.bench_setup()` output.
#' @param targets Data frame of `label` and `pop`; one row with `NA` label
#'   for naive(), which has no target.
#' @param pair_row Function `(a, b, effect, t)` returning a row list.
#' @param pooled_note Function `(ia, ib, t, adjustment)` returning the note
#'   of a pooled row: why it is not available, or why it is unadjusted.
#' @param sigma Block-diagonal covariance of the components.
#' @return The result data frame, with attributes `vcov` and `weights`.
#' @noRd
.bench_table <- function(setup, targets, pair_row, pooled_note, sigma,
                         conf_level) {
  units <- setup$units
  family <- setup$family
  z <- .z_from_conf_level(conf_level)
  pairs <- utils::combn(seq_len(max(units$trt)), 2L)
  n_comp <- nrow(sigma)
  cells <- list()
  for (eff in setup$effects) {
    for (t in seq_len(nrow(targets))) {
      for (p in seq_len(ncol(pairs))) {
        ia <- which(units$trt == pairs[1L, p])
        ib <- which(units$trt == pairs[2L, p])
        if (setup$pooled) {
          # Arms of weight zero are not in the contrast.
          ia <- ia[setup$w[ia] > 0]
          ib <- ib[setup$w[ib] > 0]
          grid <- expand.grid(b = ib, a = ia)
          rows <- Map(function(a, b) pair_row(a, b, eff, t), grid$a, grid$b)
          pw <- setup$w[grid$a] * setup$w[grid$b]
          status <- unique(vapply(rows, `[[`, character(1), "adjustment"))
          row <- if (length(status) == 1L && status != "not available") {
            list(adjustment = status,
                 estimate = sum(pw * vapply(rows, `[[`, numeric(1),
                                            "estimate")),
                 load = Reduce(`+`, Map(`*`, pw, lapply(rows, `[[`, "load"))),
                 note = pooled_note(ia, ib, t, status))
          } else {
            .bench_missing(n_comp, pooled_note(ia, ib, t, "not available"))
          }
          label_a <- units$treatment[[ia[[1L]]]]
          label_b <- units$treatment[[ib[[1L]]]]
          cells[[length(cells) + 1L]] <- c(row, list(
            a = ia[[1L]], b = ib[[1L]], label_a = label_a, label_b = label_b,
            effect = eff, t = t
          ))
        } else {
          grid <- expand.grid(b = ib, a = ia)
          for (g in seq_len(nrow(grid))) {
            a <- grid$a[[g]]
            b <- grid$b[[g]]
            cells[[length(cells) + 1L]] <- c(pair_row(a, b, eff, t), list(
              a = a, b = b, label_a = units$label[[a]],
              label_b = units$label[[b]], effect = eff, t = t
            ))
          }
        }
      }
    }
  }
  get <- function(f, type) vapply(cells, `[[`, type, f)
  a <- get("a", integer(1))
  b <- get("b", integer(1))
  eff <- get("effect", character(1))
  population <- targets$label[get("t", integer(1))]
  contrast <- sprintf("%s vs %s", get("label_a", character(1)),
                      get("label_b", character(1)))
  variable <- ifelse(is.na(population),
                     sprintf("%s[%s]", eff, contrast),
                     sprintf("%s[%s, %s]", eff, contrast, population))
  estimate <- get("estimate", numeric(1))
  load <- matrix(unlist(lapply(cells, `[[`, "load")), ncol = n_comp,
                 byrow = TRUE)
  vcov <- load %*% sigma %*% t(load)
  dimnames(vcov) <- list(variable, variable)
  se <- sqrt(pmax(diag(vcov), 0))
  ratio <- eff == "rr"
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
  if (setup$pooled) {
    averaged_on <- c(lor = "log odds", rd = "probability",
                     rr = if (family == "binomial") "log probability" else
                       "log rate",
                     md = "mean")
    out$averaged_on <- unname(averaged_on[eff])
  }
  out$estimate <- shown(estimate)
  out$se <- se
  out$lower <- shown(estimate - z * se)
  out$upper <- shown(estimate + z * se)
  out$adjustment <- get("adjustment", character(1))
  out$note <- get("note", character(1))
  weight_table <- if (setup$pooled) {
    data.frame(treatment = units$treatment, study = units$study,
               weight = setup$w, stringsAsFactors = FALSE)
  }
  list(table = out, vcov = vcov, weights = weight_table)
}

#' naive() for data of the second shape
#' @noRd
.naive_network <- function(data, link, conf_level, pool, weights) {
  family <- data$family %||% "binomial"
  check_link(family, link)
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights)
  units <- setup$units
  inv_phi <- if (family == "negbinomial") {
    .bench_naive_dispersion(data, setup$layout)
  } else {
    0
  }
  crude <- lapply(seq_len(nrow(units)), function(a) {
    .bench_crude(data, setup$layout, a, family, inv_phi)
  })
  n_comp <- nrow(units)
  term <- function(a, eff) {
    cr <- crude[[a]][[eff]]
    list(score = cr$score, load = replace(numeric(n_comp), a, cr$se))
  }
  pair_row <- function(a, b, eff, t) {
    .bench_pair(term(a, eff), term(b, eff), "unadjusted", paste(
      "unadjusted: compares", .bench_compares(units$study[a], units$study[b])
    ))
  }
  pooled_note <- function(ia, ib, t, adjustment) {
    paste("unadjusted: compares",
          .bench_compares(units$study[ia], units$study[ib]))
  }
  tab <- .bench_table(setup, data.frame(label = NA_character_, pop = NA),
                      pair_row, pooled_note, diag(n_comp), conf_level)
  arms <- cbind(units[c("label", "study", "treatment", "type")],
                do.call(rbind, lapply(crude, `[[`, "summary")))
  .mlumr_result(tab$table, "mlumr_naive_network", family = family,
                conf_level = conf_level, vcov = tab$vcov,
                weights = tab$weights, arms = arms,
                phi = if (family == "negbinomial") 1 / inv_phi)
}

#' Covariate rows of a target population and their weights, for stc()
#'
#' As marginal_effects() standardizes: a patient-level population is its
#' patients, equally weighted; an aggregate one the integration points of
#' its rows, each row weighted by the family's comparator weight and its
#' points equally. Without integration points, the identity-link normal
#' model takes the rows' covariate means, as the two-treatment [stc()] does.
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
    row_w <- .bench_row_weights(agd, family)
    if (isTRUE(data$has_integration)) {
      n_int <- dim(data$integration_points)[2L]
      newdata <- as.data.frame(do.call(rbind, lapply(rows, function(k) {
        matrix(data$integration_points[k, , ], nrow = n_int,
               dimnames = list(NULL, cov_names))
      })))
      w <- rep(row_w, each = n_int)
    } else if (family == "normal" && link == "identity") {
      newdata <- .stc_agd_mean_newdata(agd, cov_names)
      w <- row_w
    } else {
      stop("STC with a nonlinear link requires comparator-population ",
           "integration points. Call add_integration(); substituting ",
           "aggregate covariate means is generally biased.", call. = FALSE)
    }
  }
  if (.is_count_family(family)) newdata$.exposure <- 1
  list(newdata = newdata, w = .normalize_weights(w))
}

#' One arm's outcome model standardized to a target: score and gradient
#' @return A list over effects of lists of `score`, `grad` and, for a normal
#'   mean under the log link, `log`.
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
                rd = list(score = exp(log_p), grad = g$mean),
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

#' The extra variance of an aggregate arm's log rate under a partner's model
#'
#' As the two-treatment [stc()] forms it for its comparator: the arm's
#' patients' rates spread over each row's covariate distribution as the
#' partner arm's coefficients say, at the partner's dispersion.
#' @noRd
.bench_nb_extra <- function(data, layout, arm, model) {
  if (!(model$inv_phi > 0)) return(0)
  rows <- which(layout$arm_agd == arm)
  agd <- data$agd$data[rows, , drop = FALSE]
  n_int <- dim(data$integration_points)[2L]
  newdata <- as.data.frame(do.call(rbind, lapply(rows, function(k) {
    matrix(data$integration_points[k, , ], nrow = n_int,
           dimnames = list(NULL, data$covariates))
  })))
  newdata$.exposure <- 1
  eta <- as.vector(.stc_model_matrix(model$fit, newdata) %*%
                     model$params$beta_hat)
  log_mean <- eta + rep(log(agd$.E), each = n_int)
  mean_rows <- matrix(exp(log_mean - max(log_mean)), nrow = n_int)
  model$inv_phi * sum(colMeans(mean_rows^2) / agd$.n) /
    sum(colMeans(mean_rows))^2
}

#' stc() for data of the second shape
#' @noRd
.stc_network <- function(data, link, conf_level, population, pool, weights) {
  family <- data$family %||% "binomial"
  link <- check_link(family, link)$link
  .z_from_conf_level(conf_level)
  setup <- .bench_setup(data, pool, weights)
  layout <- setup$layout
  units <- setup$units
  pops <- layout$populations
  if (is.null(population) && nrow(pops) == 1L) population <- pops$label
  targets <- .network_targets(list(layout = layout), population,
                              !is.null(population), NULL, newdata_ok = FALSE)

  # The outcome model of every arm with patient-level data, and the
  # components: its coefficients, or one standardized scalar per aggregate
  # arm for its observed summary.
  is_ipd <- units$type == "ipd"
  models <- vector("list", nrow(units))
  size <- rep(1L, nrow(units))
  for (a in which(is_ipd)) {
    rows <- .bench_arm_rows(data, layout, a, "ipd")
    models[[a]] <- tryCatch(
      .stc_outcome_model(rows, data$covariates, family, link),
      error = function(e) {
        stop(sprintf("The outcome model of %s: %s", units$label[[a]],
                     conditionMessage(e)), call. = FALSE)
      }
    )
    size[[a]] <- length(models[[a]]$params$beta_hat)
  }
  first <- cumsum(c(1L, size))[seq_along(size)]
  n_comp <- sum(size)
  sigma <- matrix(0, n_comp, n_comp)
  for (a in seq_along(size)) {
    idx <- first[[a]] - 1L + seq_len(size[[a]])
    sigma[idx, idx] <- if (is_ipd[[a]]) models[[a]]$params$V else 1
  }

  # Standardized predictions, computed once per arm and target.
  cache <- new.env(parent = emptyenv())
  standardized <- function(a, t) {
    key <- paste(a, t)
    if (is.null(cache[[key]])) {
      tk <- paste("target", t)
      if (is.null(cache[[tk]])) {
        cache[[tk]] <- .bench_target_rows(data, layout, targets$pop[[t]],
                                          family, link)
      }
      cache[[key]] <- .bench_standardize(models[[a]]$fit, cache[[tk]], family,
                                         link, models[[a]]$params$beta_hat)
    }
    cache[[key]]
  }
  crude_of <- function(inv_phi) {
    lapply(seq_len(nrow(units)), function(a) {
      if (!is_ipd[[a]]) .bench_crude(data, layout, a, family, inv_phi)
    })
  }
  observed <- crude_of(0)
  naive_crude <- NULL
  # The terms of naive() for a pair with no patient-level arm; for the
  # negative binomial its dispersion, estimated when first needed.
  naive_term <- function(a, eff) {
    if (is.null(naive_crude)) {
      naive_crude <<- if (family == "negbinomial") {
        crude_of(.bench_naive_dispersion(data, layout))
      } else {
        observed
      }
    }
    cr <- naive_crude[[a]][[eff]]
    list(score = cr$score, load = replace(numeric(n_comp), first[[a]], cr$se))
  }
  model_term <- function(a, eff, t) {
    s <- standardized(a, t)[[eff]]
    load <- numeric(n_comp)
    load[first[[a]] - 1L + seq_len(size[[a]])] <- s$grad
    list(score = s$score, log = s$log, load = load)
  }
  # An aggregate arm in its own population beside a modeled arm: the
  # partner's dispersion and coefficients give the negative binomial spread.
  observed_term <- function(a, eff, partner) {
    cr <- observed[[a]][[eff]]
    se <- cr$se
    if (family == "negbinomial") {
      extra <- .bench_nb_extra(data, layout, a, models[[partner]])
      se <- sqrt(se^2 + extra)
    }
    out <- list(score = cr$score,
                load = replace(numeric(n_comp), first[[a]], se))
    if (family == "normal" && link == "log" && cr$score > 0) {
      out$log <- log(cr$score)
    }
    out
  }
  not_here <- function(a, t) {
    sprintf(paste0("not available: %s is an aggregate arm, observed in its ",
                   "own population (%s) only, with no patient-level data to ",
                   "standardize it to %s"),
            units$label[[a]], units$study[[a]], targets$label[[t]])
  }
  pair_row <- function(a, b, eff, t) {
    own <- units$pop[c(a, b)] == targets$pop[[t]]
    if (is_ipd[[a]] && is_ipd[[b]]) {
      return(.bench_pair(model_term(a, eff, t), model_term(b, eff, t),
                         "adjusted"))
    }
    if (is_ipd[[a]] || is_ipd[[b]]) {
      agg <- if (is_ipd[[a]]) b else a
      if (!own[[if (is_ipd[[a]]) 2L else 1L]]) {
        return(.bench_missing(n_comp, not_here(agg, t)))
      }
      # The modeled arm first: without integration points its error is the
      # one to show.
      modeled <- model_term(if (is_ipd[[a]]) a else b, eff, t)
      ta <- if (is_ipd[[a]]) modeled else observed_term(a, eff, b)
      tb <- if (is_ipd[[b]]) modeled else observed_term(b, eff, a)
      return(.bench_pair(ta, tb, "adjusted"))
    }
    if (all(own)) {
      return(.bench_pair(naive_term(a, eff), naive_term(b, eff), "adjusted"))
    }
    .bench_pair(naive_term(a, eff), naive_term(b, eff), "unadjusted", paste0(
      "unadjusted: neither arm has patient-level data, so no covariate ",
      "adjustment is possible; it compares ",
      .bench_compares(units$study[[a]], units$study[[b]])
    ))
  }
  pooled_note <- function(ia, ib, t, adjustment) {
    if (adjustment == "adjusted") return(NA_character_)
    if (adjustment == "unadjusted") {
      return(paste0("unadjusted: no arm pooled has patient-level data; it ",
                    "compares ",
                    .bench_compares(units$study[ia], units$study[ib])))
    }
    away <- c(ia, ib)
    away <- away[!is_ipd[away] & units$pop[away] != targets$pop[[t]]]
    sprintf(paste0("not available: the aggregate arm(s) %s are observed in ",
                   "their own populations only, with no patient-level data ",
                   "to standardize them to %s, and pooling them with arms ",
                   "in %s would mix populations"),
            paste(units$label[away], collapse = ", "), targets$label[[t]],
            targets$label[[t]])
  }
  tab <- .bench_table(setup, targets, pair_row, pooled_note, sigma,
                      conf_level)

  fitted <- which(is_ipd)
  arms <- cbind(units[c("label", "study", "treatment", "type")],
                do.call(rbind, lapply(seq_len(nrow(units)), function(a) {
                  if (is_ipd[[a]]) {
                    data.frame(model = TRUE, n = nrow(models[[a]]$fit$data))
                  } else {
                    data.frame(model = FALSE, n = observed[[a]]$summary$n)
                  }
                })))
  phi <- if (family == "negbinomial") {
    stats::setNames(vapply(models[fitted], function(m) 1 / m$inv_phi,
                           numeric(1)), units$label[fitted])
  }
  .mlumr_result(tab$table, "mlumr_stc_network", family = family, link = link,
                conf_level = conf_level, vcov = tab$vcov,
                weights = tab$weights, arms = arms, phi = phi,
                models = stats::setNames(lapply(models[fitted], `[[`, "fit"),
                                         units$label[fitted]),
                separation = stats::setNames(
                  lapply(models[fitted], function(m) m$params$separation),
                  units$label[fitted]
                ))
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
  cat(sprintf("Family: %s.\n", .family_label(attr(x, "family"))))
  cat("Each contrast compares the crude outcomes of two arms, or of the",
      "pooled arms of two\ntreatments, each in its own study population",
      "and without covariate adjustment:\nthere is no common target",
      "population.\n\n")
  .print_bench_table(x, c("contrast", "effect", "estimate", "se", "lower",
                          "upper"))
  phi <- attr(x, "phi")
  if (!is.null(phi)) {
    cat(if (is.na(phi)) {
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
  cat("\nArms:\n")
  print(attr(object, "arms"), row.names = FALSE, digits = 4)
  invisible(object)
}

#' @method print mlumr_stc_network
#' @export
#' @noRd
print.mlumr_stc_network <- function(x, ...) {
  # A subset of the rows keeps the class but not the attributes.
  if (is.null(attr(x, "family"))) return(NextMethod())
  cat("Simulated Treatment Comparison of Arms (G-computation)\n")
  cat("======================================================\n\n")
  cat(sprintf("Family: %s, link: %s.\n", .family_label(attr(x, "family")),
              attr(x, "link")))
  cat("Each adjusted row is the contrast in its target population: the",
      "outcome model of an\narm with patient-level data standardized to it,",
      "or an aggregate arm observed in its\nown population. Other rows are",
      "unadjusted or not available, as the notes say.\n\n")
  .print_bench_table(x, c("contrast", "population", "effect", "estimate",
                          "lower", "upper", "adjustment"))
  notes <- unique(stats::na.omit(x$note))
  if (length(notes)) {
    cat("\nNotes:\n")
    cat(paste0("  ", notes, "\n"), sep = "")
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
  cat("\nArms:\n")
  print(attr(object, "arms"), row.names = FALSE)
  phi <- attr(object, "phi")
  for (arm in names(attr(object, "models"))) {
    cat(sprintf("\nOutcome model of %s", arm))
    if (!is.null(phi)) cat(sprintf(" (phi = %.4g)", phi[[arm]]))
    cat(":\n")
    print(round(stats::coef(attr(object, "models")[[arm]]), 4))
  }
  invisible(object)
}

#' The table of a several-treatment benchmark, with the pooling weights
#' @noRd
.print_bench_table <- function(x, cols) {
  if (!is.null(x$averaged_on)) cols <- c(cols, "averaged_on")
  shown <- as.data.frame(x)[cols]
  numbers <- vapply(shown, is.numeric, logical(1))
  shown[numbers] <- lapply(shown[numbers], round, 4L)
  print(shown, row.names = FALSE)
  if ("RR" %in% x$effect) {
    cat("RR rows give the ratio and its interval; their SE is that of the",
        "log ratio.\n")
  }
  w <- attr(x, "weights")
  if (!is.null(w)) {
    cat("\nPooling weights, normalized within each treatment:\n")
    print(w, row.names = FALSE)
  }
  invisible(x)
}
