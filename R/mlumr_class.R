#' Select the summary columns that are present
#'
#' A fit whose summary lacks a diagnostic column reports it as unavailable and
#' must still print.
#' @noRd
.summary_columns <- function(df, cols) {
  df[, intersect(cols, names(df)), drop = FALSE]
}


#' @method print mlumr_fit
#' @export
print.mlumr_fit <- function(x, ...) {
  if (.is_network_data(x$data)) return(.print_network_fit(x, full = FALSE))
  cat("ML-UMR Fit\n")
  cat("==========\n\n")
  .print_subgroup_left_out(x$data)
  .print_joint_correlation(x)
  .print_resolution_record(x)
  .print_rate_row_table(.fit_rate_row_table(x))

  family <- x$family %||% "binomial"
  family_label <- switch(family,
    binomial = "Binary",
    normal   = "Continuous (Normal)",
    poisson  = "Count (Poisson)",
    negbinomial = "Count (Negative binomial)",
    survival = "Time-to-event"
  )
  if (family == "survival" && !is.null(x$distribution)) {
    family_label <- sprintf("%s [%s]", family_label, x$distribution)
  }

  model_label <- if (x$model == "spfa") {
    "SPFA (Shared Prognostic Factors)"
  } else {
    "Relaxed SPFA (Treatment-specific effects)"
  }

  link_label <- x$link %||% switch(family, binomial = "logit",
                                   normal = "identity", poisson = "log",
                                   negbinomial = "log", survival = "log")

  cat("Model:", model_label, "\n")
  cat("Family:", family_label, "\n")
  cat("Link:", link_label, "\n")
  .cat_likelihood(x)
  if (!is.null(x$engine)) cat("Engine:", x$engine, "\n")
  trt <- .treatment_labels(x$data)
  cat("Treatments:\n")
  cat("  Index (IPD):", trt[1], "\n")
  cat("  Comparator (AgD):", trt[2], "\n\n")

  cat("Data:\n")
  cat("  IPD: n =", x$stan_data$n_ipd, "observations\n")
  cat("  AgD:", x$stan_data$n_agd_rows, "rows\n")
  cat("  Covariates:", x$stan_data$n_cov, "\n")
  cat("  Integration points:", x$stan_data$n_int, "\n\n")

  cat("Sampling:\n")
  cat("  Chains:", x$sampling_args[["chains"]], "\n")
  cat("  Iterations:", x$sampling_args[["iter"]],
      "(warmup:", x$sampling_args[["warmup"]], ")\n\n")

  # Key parameters depend on family
  if (family == "binomial") {
    params <- c("mu_index", "mu_comparator",
                "lor_index", "lor_comparator",
                "rd_index", "rd_comparator")
  } else if (family == "normal") {
    params <- c("mu_index", "mu_comparator", "sigma",
                "delta_index", "delta_comparator")
  } else if (.is_count_family(family)) {
    # A Poisson fit has no dispersion; the match below is on exact names.
    params <- c("mu_index", "mu_comparator", "inv_sqrt_phi",
                "delta_index", "delta_comparator")
  } else {
    # aux_val_cmp / sigma_smooth[2] only exist when aux_by = ".study"; the
    # match below is on exact names, so listing them is harmless otherwise.
    params <- c("mu_index", "mu_comparator", "aux_val", "aux_val_cmp",
                "sigma_smooth", "sigma_smooth[1]", "sigma_smooth[2]",
                "delta_conditional", "delta_index", "delta_comparator")
    # Between arms of different shapes `delta_*` is the hazard ratio at the
    # first prediction time, which is no default: it is not shown.
    if (.surv_hr_needs_time(x)) {
      params <- setdiff(params, c("delta_index", "delta_comparator"))
    }
  }

  idx <- x$summary$variable %in% params
  if (any(idx)) {
    cat("Key Parameters:\n")
    keep_cols <- c("variable", "mean", "sd", "2.5%", "97.5%", "Rhat")
    sub_df <- .summary_columns(x$summary[idx, , drop = FALSE], keep_cols)
    print(sub_df, row.names = FALSE)
    # `delta_conditional` is mu_index - mu_comparator. A shared baseline shape
    # makes it a conditional log hazard or time ratio at the reference
    # profile; shared coefficients make it constant across profiles.
    if ("delta_conditional" %in% x$summary$variable[idx]) {
      differs <- .aux_shapes_differ(x)
      relaxed <- identical(x$model %||% "spfa", "relaxed")
      # `center = TRUE` (the default) shifts the design to the pooled covariate
      # mean, and a numeric `center` to the profile it gives, so the reference
      # profile is that point rather than raw zero.
      center <- x$model_controls$center %||% TRUE
      ref <- if (is.numeric(center)) {
        "the covariate profile given in `center`"
      } else if (isTRUE(center)) {
        "the pooled covariate mean"
      } else {
        "x = 0"
      }
      if (differs) {
        cat("   (delta_conditional is mu_index - mu_comparator. With",
            " study-specific\n    baseline shapes the baseline ratio does not",
            " cancel, so this is an\n    intercept contrast under this fit's",
            " normalization, not a conditional\n    hazard or time ratio. Use",
            " marginal_effects() for the treatment effect.)\n", sep = "")
      } else if (relaxed) {
        cat("   (delta_conditional is the conditional log effect at ", ref,
            ".\n    The coefficients are treatment-specific, so it varies with",
            " the\n    covariates and is not one number for the population.)\n",
            sep = "")
      }
    }
  }
  if (family == "survival" && isTRUE(x$surv_info$is_ph)) {
    if (.surv_hr_needs_time(x)) {
      cat(.surv_hr_needs_time_note(.has_aux_regression(x)), sep = "\n")
    } else if (any(c("delta_index", "delta_comparator") %in%
                     x$summary$variable)) {
      cat("   (delta_index and delta_comparator are marginal log hazard",
          "ratios at the\n    start of follow-up, t -> 0.)\n")
    }
  }
  if (identical(family, "survival")) .cat_shape_regression(x)

  cat("\nUse summary() for full results\n")
  invisible(x)
}


#' @method summary mlumr_fit
#' @export
summary.mlumr_fit <- function(object, ...) {
  if (.is_network_data(object$data)) {
    return(.print_network_fit(object, full = TRUE))
  }

  cat("ML-UMR Model Summary\n")
  cat("====================\n\n")
  .print_subgroup_left_out(object$data)
  .print_joint_correlation(object)
  .print_resolution_record(object)
  .print_rate_row_table(.fit_rate_row_table(object))

  family <- object$family %||% "binomial"
  model_label <- if (object$model == "spfa") "SPFA" else "Relaxed SPFA"
  family_label <- switch(family,
    binomial = "Binary",
    normal   = "Continuous (Normal)",
    poisson  = "Count (Poisson)",
    negbinomial = "Count (Negative binomial)",
    survival = "Time-to-event"
  )
  if (family == "survival" && !is.null(object$distribution)) {
    family_label <- sprintf("%s [%s]", family_label, object$distribution)
  }

  link_label <- object$link %||% switch(family, binomial = "logit",
                                        normal = "identity", poisson = "log",
                                        negbinomial = "log", survival = "log")

  cat("Model:", model_label, "\n")
  cat("Family:", family_label, "\n")
  cat("Link:", link_label, "\n")
  .cat_likelihood(object)
  if (!is.null(object$engine)) cat("Engine:", object$engine, "\n")
  trt <- .treatment_labels(object$data)
  cat("Treatments:", trt[1], "(IPD) vs", trt[2], "(AgD)\n\n")

  # Diagnostics
  cat("MCMC Diagnostics:\n")
  n_req <- object$diagnostics$n_chains_requested
  n_got <- object$diagnostics$n_chains_returned
  if (!is.null(n_req) && !is.null(n_got) && isTRUE(n_got < n_req)) {
    cat(sprintf("  Chains: %d of %d returned (INCOMPLETE, see warnings)\n",
                n_got, n_req))
  } else if (!is.null(n_req) && (is.null(n_got) || any(is.na(n_got)))) {
    cat(sprintf("  Chains: %d requested, layout UNKNOWN (see warnings)\n",
                n_req))
  }
  # Same resolver as the warning path, so the two cannot disagree.
  cat("  Divergent transitions:",
      .diagnostic_display(.transition_count(object$diagnostics$n_divergent)), "\n")
  cat("  Max treedepth hits:",
      .diagnostic_display(.transition_count(object$diagnostics$n_max_treedepth)), "\n")
  # A summary without the column still prints the line, as unavailable. A
  # quantity the program fixes is not counted (.judged_summary()).
  judged <- .judged_summary(object)
  n_par <- nrow(judged)
  rhat <- .usable_diagnostic_values(judged$Rhat, n_par)
  cat("  Max Rhat:",
      if (length(rhat$values)) {
        .format_diagnostic(max(rhat$values))
      } else {
        "unavailable"
      },
      .missing_suffix(rhat), "\n")
  ess <- .usable_diagnostic_values(judged$n_eff, n_par)
  cat("  Min ESS:",
      if (length(ess$values)) {
        .format_diagnostic(min(ess$values))
      } else {
        "unavailable"
      },
      .missing_suffix(ess), "\n")
  .cat_binomial2_line(object)
  cat("\n")

  # Intercepts
  scale_label <- paste0(link_label, " scale")
  cat(sprintf("Intercepts (%s):\n", scale_label))
  mu_idx <- grep("^mu_", object$summary$variable)
  keep_cols <- c("variable", "mean", "sd", "2.5%", "97.5%", "Rhat")
  print(.summary_columns(object$summary[mu_idx, , drop = FALSE], keep_cols),
        row.names = FALSE)

  # Residual SD (normal only)
  if (family == "normal") {
    sigma_idx <- which(object$summary$variable == "sigma")
    if (length(sigma_idx) > 0) {
      cat("\nResidual SD:\n")
      print(.summary_columns(object$summary[sigma_idx, , drop = FALSE],
                             keep_cols),
            row.names = FALSE)
    }
  }

  # Dispersion (negative binomial only)
  if (family == "negbinomial") {
    rows <- function(name) {
      object$summary[object$summary$variable == name, , drop = FALSE]
    }
    if (nrow(rows("inv_sqrt_phi")) > 0) {
      cat("\nDispersion (count variance = mean + mean^2 / phi):\n")
      print(.summary_columns(rows("inv_sqrt_phi"), keep_cols),
            row.names = FALSE)
      # phi = 1 / inv_sqrt_phi^2 has no posterior mean while the Poisson
      # model, inv_sqrt_phi = 0, is not ruled out: quantiles only.
      if (nrow(rows("phi")) > 0) {
        print(.summary_columns(rows("phi"),
                               c("variable", "2.5%", "50%", "97.5%")),
              row.names = FALSE)
      }
    }
  }

  # Regression coefficients
  cat(if (length(object$data$covariates)) {
    "\nRegression Coefficients:\n"
  } else {
    "\nNo covariates: an unadjusted comparison.\n"
  })
  if (object$model == "spfa") {
    beta_idx <- grep("^beta\\[", object$summary$variable)
  } else {
    beta_idx <- grep("^beta_(index|comparator)\\[", object$summary$variable)
  }
  if (length(beta_idx) > 0) {
    # Relabel beta[1] as beta[age] in the printed copy only.
    beta_df <- .summary_columns(object$summary[beta_idx, , drop = FALSE],
                                keep_cols)
    print(.label_beta_rows(beta_df, object$data$covariates), row.names = FALSE)

  }

  # Shape / smoothing parameters (survival)
  if (family == "survival") {
    # A stratified baseline makes the hazard ratio time-varying, which changes
    # how delta_* reads.
    n_strata <- object$stan_data$n_strata %||% 1L
    differs <- .aux_shapes_differ(object)
    cat("\nBaseline hazard: ",
        if (!differs && n_strata > 1L) {
          # The exponential has no shape to stratify; each study keeps its own
          # hazard level through its intercept.
          paste0("constant within study; the exponential has no shape ",
                 "parameter for `aux_by` to stratify, and each study's hazard ",
                 "level is carried by its own intercept")
        } else if (differs) {
          "stratified by study (aux_by = \".study\")"
        } else {
          "shared by both studies"
        },
        "\n", sep = "")
    aux_idx <- which(object$summary$variable %in%
                       c("aux_val", "aux2_val", "aux_val_cmp", "aux2_val_cmp",
                         "sigma_smooth", "sigma_smooth[1]", "sigma_smooth[2]"))
    if (length(aux_idx) > 0) {
      cat("\nShape / smoothing parameters:\n")
      aux_df <- .summary_columns(object$summary[aux_idx, , drop = FALSE],
                                 keep_cols)
      print(aux_df, row.names = FALSE)
    }
    .cat_shape_regression(object)
  }

  # Marginal effects
  cat("\nMarginal Treatment Effects:\n")
  if (family == "binomial") {
    lor_idx <- grep("^lor_", object$summary$variable)
    if (length(lor_idx) > 0) {
      cat("  Log Odds Ratios:\n")
      print(object$summary[lor_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }

    rd_idx <- grep("^rd_", object$summary$variable)
    if (length(rd_idx) > 0) {
      cat("  Risk Differences:\n")
      print(object$summary[rd_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }

    rr_idx <- grep("^rr_", object$summary$variable)
    if (length(rr_idx) > 0) {
      cat("  Risk Ratios:\n")
      print(object$summary[rr_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }
  } else if (family == "normal") {
    delta_idx <- grep("^delta_(index|comparator)$", object$summary$variable)
    if (length(delta_idx) > 0) {
      cat("  Mean Differences:\n")
      print(object$summary[delta_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }
  } else if (family == "survival") {
    # The RMST effects first: they do not depend on a time.
    rmst_idx <- grep("^rmst_diff_(index|comparator)$", object$summary$variable)
    if (length(rmst_idx) > 0) {
      # An RMST without its horizon is not an estimand.
      g <- object$stan_data$rmst_grid_times
      tau <- if (is.null(g)) NA_real_ else max(g)
      cat("  RMST Differences",
          if (is.na(tau)) "" else paste0(" (to t = ", format(tau, digits = 4L), ")"),
          ":\n", sep = "")
      print(object$summary[rmst_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }
    # Heading from the fit's own label helper. Between arms of different
    # shapes the stored `delta_*` is the hazard ratio at the first
    # prediction time, which is no default, so it is not shown.
    delta_idx <- grep("^delta_(index|comparator)$", object$summary$variable)
    if (length(delta_idx) > 0) {
      lab <- .surv_scalar_label(object, log_scale = TRUE)
      if (.surv_hr_needs_time(object)) {
        cat(.surv_hr_needs_time_note(.has_aux_regression(object)),
            sep = "\n")
      } else {
        heading <- switch(lab$label,
                          LOG_HR = "Log Hazard Ratios",
                          LOG_TR = "Log Time Ratios",
                          DELTA_ETA = "Location Contrasts (not a time ratio)")
        when <- if (identical(lab$label, "LOG_HR")) {
          " at the start of follow-up (t -> 0)"
        } else {
          ""
        }
        cat("  ", heading, when, ":\n", sep = "")
        print(object$summary[delta_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
              row.names = FALSE)
      }
    }
  } else if (.is_count_family(family)) {
    delta_idx <- grep("^delta_(index|comparator)$", object$summary$variable)
    if (length(delta_idx) > 0) {
      cat("  Rate Ratios:\n")
      print(object$summary[delta_idx, c("variable", "mean", "sd", "2.5%", "97.5%")],
            row.names = FALSE)
    }
  }

  cat("\n")
  invisible(object)
}




#' Say that a naive() or stc() result is pooled over imputations
#' @noRd
.print_mi_pooled <- function(x) {
  if (is.null(x$mi)) return(invisible(FALSE))
  cat(sprintf(paste0("Pooled over %d imputations by Rubin's rules; ",
                     "`$mi$pooled` has the pooling table.\n"), x$mi$m))
  if (length(x$mi$averaged)) {
    cat("Averaged over imputations (no standard error):",
        paste(x$mi$averaged, collapse = ", "), "\n")
  }
  if (length(x$mi$unpooled)) {
    cat("Not pooled (differ between imputations):",
        paste(x$mi$unpooled, collapse = ", "), "\n")
  }
  # An estimate pooled without its uncertainty says which imputations lack
  # a standard error.
  tab <- x$mi$pooled
  bare <- tab$quantity[!is.na(tab$estimate) & is.na(tab$total)]
  if (length(bare) && length(x$imputations)) {
    lacking <- vapply(bare, function(q) {
      se <- if (q == "estimate") "se" else paste0(q, "_se")
      ks <- which(vapply(x$imputations, function(r) is.na(r[[se]]),
                         logical(1)))
      sprintf("imputation%s %s", if (length(ks) > 1L) "s" else "",
              paste(ks, collapse = ", "))
    }, character(1))
    for (where in unique(lacking)) {
      cat(sprintf(paste0("Point estimate only for %s: no standard error in ",
                         "%s, and Rubin's rules need one from every ",
                         "imputation, so the standard error and interval ",
                         "are NA.\n"),
                  paste(bare[lacking == where], collapse = ", "), where))
    }
  }
  cat("\n")
  invisible(TRUE)
}


#' Print a fit to data with more than two treatments or studies
#'
#' The parameters keep the program's names and are labeled from the stored
#' layout: each intercept with its study and treatment (or its treatment when
#' the intercepts are pooled), each distinct slope parameter with its
#' covariate and the slope groups that share it, and under hierarchical
#' intercepts `mu_0`, each `d_trt` with the treatments it compares, and
#' `tau`.
#' @param x An `mlumr_fit` of the second shape.
#' @param full `FALSE` for `print()`, `TRUE` for `summary()`, which adds the
#'   sampler diagnostics, the slopes and the identification table.
#' @param mi For a fit to multiply imputed data, a list with the
#'   `mlumr_mi_fit` as `fit` and the tables of `.mi_tables()`; `x` is then its
#'   first fit, whose layout, labels and data sizes every fit shares. The
#'   numbers come from the mixed draws, the sampler diagnostics are given per
#'   imputation, and so are the intercepts when the centers differ.
#' @return `x`, invisibly.
#' @noRd
.print_network_fit <- function(x, full, mi = NULL) {
  .print_subgroup_left_out(x$data)
  .print_joint_correlation(if (is.null(mi)) x else mi$fit)
  .print_resolution_record(if (is.null(mi)) x else mi$fit)
  .print_rate_row_table(.fit_rate_row_table(x))
  layout <- x$layout
  family <- x$family %||% "binomial"
  tab <- if (is.null(mi)) x$summary else mi$parameters
  keep_cols <- if (is.null(mi)) {
    c("variable", "label", "mean", "sd", "2.5%", "97.5%", "Rhat")
  } else {
    c("variable", "label", setdiff(names(tab), "variable"))
  }
  rows <- function(variables, labels) {
    hit <- match(variables, tab$variable)
    out <- tab[hit[!is.na(hit)], , drop = FALSE]
    out$label <- unname(labels[!is.na(hit)])
    .summary_columns(out, keep_cols)
  }
  show <- function(title, df) {
    if (!nrow(df)) return(invisible())
    cat(title, "\n", sep = "")
    print(df, row.names = FALSE)
    cat("\n")
  }

  title <- if (full) "ML-UMR Model Summary" else "ML-UMR Fit"
  if (!is.null(mi)) {
    title <- paste0(title, if (full) ", Multiply Imputed Data" else
                      " to Multiply Imputed Data")
  }
  cat(title, "\n", strrep("=", nchar(title)), "\n\n", sep = "")
  intercepts <- layout$intercepts
  model_label <- if (identical(x$model, "spfa")) {
    "SPFA (shared slopes)"
  } else {
    "Relaxed SPFA (slopes by group)"
  }
  cat("Model:", model_label, "\n")
  cat("Family:", family, "\n")
  cat("Link:", x$link, "\n")
  .cat_likelihood(x)
  if (!is.null(x$engine)) cat("Engine:", x$engine, "\n")
  if (!is.null(mi)) .cat_mi_imputations(mi$fit)
  # Study and hierarchical intercepts belong to arms: a study with two arms
  # has two.
  intercept_label <- c(
    study = "one per study arm (study)",
    treatment = "one per treatment (treatment)",
    hierarchical = "one per study arm, around a mean per treatment (hierarchical)"
  )
  cat("Intercepts:", intercept_label[[intercepts]], "\n")
  if (identical(family, "ordered")) .cat_ordered_fit(x)
  trt <- x$data$treatments
  cat("Treatments:", paste(sprintf("%s (%d %s)", trt$treatment, trt$n_studies,
                                   ifelse(trt$n_studies == 1L, "study",
                                          "studies")),
                           collapse = ", "), "\n")
  cat("Slope groups:", paste(sprintf("%s [%s]", layout$groups$label,
                                     layout$groups$treatments),
                             collapse = "; "), "\n")
  if (identical(family, "survival")) .cat_network_shapes(x)
  cat("Data:", x$stan_data$n_ipd, "patients,", x$stan_data$n_agd_rows,
      "aggregate rows,", nrow(x$data$studies), "studies,",
      x$stan_data$n_cov, "covariates,", x$stan_data$n_int,
      "integration points\n\n")

  if (!is.null(mi)) {
    if (full) {
      cat("Sampler diagnostics per imputation:\n")
      print(mi$diagnostics, row.names = FALSE)
      cat("\nMixed posterior (between_var: variance of the per-imputation",
          "means;\nbetween_share: its part of the variance of the mixed",
          "draws).\n\n")
    } else {
      .cat_mi_divergences(mi$diagnostics)
      cat("\n")
    }
  } else if (full) {
    d <- x$diagnostics
    cat("MCMC Diagnostics:\n")
    cat("  Divergent transitions:",
        .diagnostic_display(.transition_count(d$n_divergent)), "\n")
    cat("  Max treedepth hits:",
        .diagnostic_display(.transition_count(d$n_max_treedepth)), "\n")
    judged <- .judged_summary(x)
    rhat <- .usable_diagnostic_values(judged$Rhat, nrow(judged))
    cat("  Max Rhat:", if (length(rhat$values)) {
      .format_diagnostic(max(rhat$values))
    } else {
      "unavailable"
    }, .missing_suffix(rhat), "\n")
    .cat_binomial2_line(x)
    cat("\n")
  }

  mu <- layout$mu
  mu_label <- if (identical(intercepts, "treatment")) {
    mu$treatment
  } else {
    sprintf("%s (%s)", mu$study, mu$treatment)
  }
  scale <- sprintf("%s scale", x$link)
  labels <- stats::setNames(mu_label, sprintf("mu[%d]", mu$mu))
  show(sprintf("Intercepts (%s):", scale), rows(names(labels), labels))
  if (isTRUE(layout$hierarchical)) {
    k <- seq_len(nrow(trt))[-1L]
    hier <- stats::setNames(
      c(sprintf("mean intercept of %s", trt$treatment[[1L]]),
        sprintf("%s vs %s", trt$treatment[k], trt$treatment[[1L]]),
        "between-study SD"),
      c("mu_0[1]", sprintf("d_trt[%d]", k - 1L), "tau[1]")
    )
    show("Hierarchical intercepts:", rows(names(hier), hier))
    labels <- c(labels, hier)
  }
  if (!is.null(mi$intercepts)) {
    if (full) {
      per <- mi$intercepts
      per$label <- unname(labels[per$variable])
      show(paste0("Intercepts per imputation (each fit centers the ",
                  "covariates at its own mean,\nso these are not mixed):"),
           .summary_columns(per, c("imputation", keep_cols)))
    } else {
      cat("Each fit centers the covariates at its own mean, so the",
          "intercepts are not\nmixed; summary() gives them per imputation.\n\n")
    }
  }
  if (identical(family, "ordered")) {
    cuts <- .ordered_print_cut_labels(x)
    show(sprintf("Cut points (%s scale; the first is 0):", x$link),
         rows(names(cuts), cuts))
  }
  if (family == "normal") show("Residual SD:", rows("sigma", "sigma"))
  if (family == "negbinomial") {
    show("Dispersion (count variance = mean + mean^2 / phi):",
         rows("inv_sqrt_phi[1]", "1 / sqrt(phi)"))
    # phi has no posterior mean while the Poisson model is not ruled out.
    phi <- tab[tab$variable == "phi[1]", , drop = FALSE]
    if (full && nrow(phi)) {
      print(.summary_columns(phi, c("variable", "2.5%", "50%", "97.5%")),
            row.names = FALSE)
      cat("\n")
    }
  }

  if (!length(x$data$covariates)) {
    cat("No covariates: an unadjusted comparison.\n\n")
  } else if (full) {
    # One row per slope parameter, at its first cell of the slope map.
    map <- layout$slope_map
    par <- seq_len(max(map))
    cell <- vapply(par, function(p) which(map == p)[[1L]], integer(1))
    g <- row(map)[cell]
    j <- col(map)[cell]
    groups <- vapply(par, function(p) {
      paste(layout$groups$label[unique(row(map)[map == p])], collapse = ", ")
    }, character(1))
    show(sprintf("Slopes (%s, per unit of covariate):", scale),
         rows(sprintf("beta[%d,%d]", g, j),
              sprintf("%s: %s", colnames(map)[j], groups)))
    cat("Identification:\n")
    if (is.null(layout$identification)) {
      # A survival fit made before mlumr() stored the table.
      cat("not stored with this fit; check_identification() computes it.\n\n")
    } else {
      ident <- layout$identification[
        , c("parameter", "label", "covariate", "n_ipd", "n_agd", "identified")
      ]
      ident$label[is.na(ident$label)] <- "all groups"
      print(ident, row.names = FALSE)
      if (anyNA(ident$identified)) {
        cat(if (identical(family, "survival")) {
          paste("identified NA: the arms' locations do not establish the",
                "slope, and no alias\nin the likelihood is demonstrated;",
                "mlumr() fitted it with a warning.\n")
        } else {
          paste("identified NA: the row means do not establish the slope,",
                "and no alias in the likelihood is demonstrated.\n")
        })
      }
      .print_deficient_sets(layout$deficient_sets,
                            x$allow_unidentified %||% character(0))
      .print_symmetries(layout$symmetries,
                        x$allow_unidentified %||% character(0))
      if (identical(family, "ordered")) {
        cat("The table reads each aggregate row at the boundaries it",
            "reports; check_identification()\nnames the studies that",
            "inform each slope.\n\n")
      } else {
        cat("check_identification() names the studies that inform each",
            "slope.\n\n")
      }
    }
  } else if (is.null(layout$identification)) {
    cat("Use summary() for the slopes.\n")
  } else {
    cat("Use summary() for the slopes and the identification table, and",
        "check_identification()\nfor the studies that inform each slope.\n")
  }
  if (identical(family, "survival")) {
    cat("surv_pop[a,p,r], haz_pop and cumhaz_pop hold the survival, hazard and",
        "cumulative hazard
of intercept a standardized to study population",
        "p at prediction time r, and
rmst_pop[a,p] its RMST. predict() and",
        "marginal_effects() standardize them and
contrast the treatments in",
        "a named target population.\n")
    return(invisible(x))
  }
  if (identical(family, "ordered")) {
    cat("log_mass_pop[a,p,j] holds the log probability of category j under ",
        "intercept a, standardized\nto study population p, and ",
        "log_exceed_pop and log_below_pop its tails. predict() and\n",
        "marginal_effects() standardize them and contrast the treatments at ",
        "each cut and category\nin a named target population.\n", sep = "")
    return(invisible(x))
  }
  estimand <- names(get_family_config(family)$program_estimands)[[1L]]
  cat(sprintf(paste0(
    "%s[a,p] holds the mean outcome of intercept a standardized to study ",
    "population p.\npredict() and marginal_effects() standardize the means ",
    "and contrast the treatments\nin a named target population.\n"
  ), estimand))
  invisible(x)
}


#' The categories and cut point sets of an ordered fit
#' @noRd
.cat_ordered_fit <- function(x) {
  cats <- x$categories
  cat(sprintf("Categories (%d, lowest to highest): %s\n", length(cats),
              paste(cats, collapse = " < ")))
  cat("Cut points:", if (identical(x$cutpoints, "treatment")) {
    "one set per treatment (cutpoints = \"treatment\")"
  } else {
    "one set for every intercept (cutpoints = \"shared\")"
  }, "\n")
}

#' Labels of the free cut points of an ordered fit, named by variable
#' @noRd
.ordered_print_cut_labels <- function(x) {
  cats <- x$categories
  n_cat <- length(cats)
  if (n_cat < 3L) return(stats::setNames(character(0), character(0)))
  per_trt <- identical(x$cutpoints, "treatment")
  sets <- if (per_trt) x$data$treatments$treatment else ""
  grid <- expand.grid(k = seq.int(2L, n_cat - 1L), t = seq_along(sets))
  stats::setNames(
    sprintf("%s%s | %s", if (per_trt) paste0(sets[grid$t], ": ") else "",
            cats[grid$k], cats[grid$k + 1L]),
    sprintf("cut[%d,%d]", grid$t, grid$k)
  )
}


#' The distribution and baseline shape groups of a survival fit of the
#' second shape
#' @noRd
.cat_network_shapes <- function(x) {
  aux_by <- x$surv_controls$aux_by %||% ".study"
  groups <- .survival_shape_groups(x$data, x$layout, aux_by)
  cat("Distribution:", x$distribution, "\n")
  cat(sprintf("Baseline shapes: %s (aux_by = \"%s\")\n",
              switch(groups$kind,
                     shared = "one, shared by every arm",
                     treatment = "one per treatment",
                     study = "one per study"), aux_by))
  .cat_shape_regression(x)
}

#' The shape regression of a survival fit, if it has one
#'
#' The formula and its coefficients: `beta_aux` (and `beta_aux2`), the
#' change in each log shape per unit of the covariate, for a parametric
#' distribution; for a flexible baseline the random-walk SD of each
#' covariate's coefficients, `sigma_beta_aux`, for one IPD SD of it.
#' @noRd
.cat_shape_regression <- function(x) {
  if (!.has_aux_regression(x)) return(invisible(FALSE))
  sd <- x$stan_data
  covs <- x$data$covariates[sd$aux_cov]
  form <- x$surv_controls$aux_regression
  cat("\nShape regression: ",
      if (!is.null(form)) paste(deparse(form), collapse = " ") else
        paste("~", paste(covs, collapse = " + ")),
      if (identical(x$surv_info$kind, "flexible")) {
        paste0("\n  (random-walk SD of each covariate's spline coefficients, per ",
               if (is.null(x$data$ipd)) "covariate SD)" else "IPD SD)")
      } else {
        "\n  (change in the log shape per unit of each covariate)"
      }, "\n", sep = "")
  stems <- if (identical(x$surv_info$kind, "flexible")) {
    "sigma_beta_aux"
  } else {
    c("beta_aux", "beta_aux2")
  }
  vars <- unlist(lapply(stems, function(s) {
    sprintf("%s[%d]", s, seq_along(covs))
  }))
  rows <- x$summary[x$summary$variable %in% vars, , drop = FALSE]
  if (nrow(rows)) {
    keep <- c("variable", "mean", "sd", "2.5%", "97.5%", "Rhat")
    out <- .summary_columns(rows, keep)
    out$covariate <- covs[as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1",
                                         out$variable))]
    print(out, row.names = FALSE)
  }
  # The verdict mlumr() stored, on fits made since it stores one.
  sr <- x$shape_identification
  if (!is.null(sr)) {
    cat("Identification of the shape coefficients",
        "(check_identification() gives the reasons):\n")
    print(sr[, c("covariate", "parameters", "identified", "basis")],
          row.names = FALSE)
  }
  invisible(TRUE)
}


#' @method print mlumr_naive
#' @export
print.mlumr_naive <- function(x, ...) {
  family <- x$family %||% "binomial"
  cat("Naive Unadjusted Indirect Comparison\n")
  cat("=====================================\n\n")
  .print_subgroup_left_out(x$data)
  cat("Treatments:", paste(.treatment_labels(x$data), collapse = " vs "),
      "\n\n")
  .print_mi_pooled(x)
  cat("Population basis: index-study outcome versus comparator-population outcome; no common standardized target.\n\n")

  if (family == "binomial") {
    cat("Event rates:\n")
    cat(sprintf("  Index (IPD):      %.3f (%d/%d)\n",
                x$p_index, round(x$p_index * x$n_index), x$n_index))
    cat(sprintf("  Comparator (AgD): %.3f (%d/%d)\n",
                x$p_comparator, round(x$p_comparator * x$n_comparator), x$n_comparator))
    link_label <- switch(x$link %||% "logit",
      logit   = "Log Odds Ratio",
      probit  = "Probit Difference",
      cloglog = "Cloglog Difference"
    )
    cat(sprintf("\n%s: %.4f (SE: %.4f)\n", link_label, x$estimate, x$se))
  } else if (family == "normal") {
    cat("Mean outcomes:\n")
    cat(sprintf("  Index (IPD):      %.4f\n", x$mean_index))
    cat(sprintf("  Comparator (AgD): %.4f\n", x$mean_comparator))
    cat(sprintf("\nMean Difference: %.4f (SE: %.4f)\n", x$estimate, x$se))
  } else if (.is_count_family(family)) {
    cat("Rates:\n")
    cat(sprintf("  Index (IPD):      %.4f\n", x$rate_index))
    cat(sprintf("  Comparator (AgD): %.4f\n", x$rate_comparator))
    .print_comparator_rate(x)
    .print_count_dispersion(x)
    cat(sprintf("\nLog Rate Ratio: %.4f (SE: %.4f)\n", x$estimate, x$se))
  } else {
    fmt_med <- function(m, arm) {
      if (!is.na(m)) return(sprintf("%.3f", m))
      if (isFALSE(x$median_estimated[[arm]])) {
        return("not estimated under delayed entry")
      }
      "not reached"
    }
    cat("Median survival:\n")
    cat(sprintf("  Index (IPD):      %s (%d events / %d)\n",
                fmt_med(x$median_index, "index"), x$events_index, x$n_index))
    cat(sprintf("  Comparator (AgD): %s (%d events / %d)\n",
                fmt_med(x$median_comparator, "comparator"),
                x$events_comparator, x$n_comparator))
    # An interval-censored median can be one point of an interval of them.
    within <- x$median_interval
    noted <- if (is.matrix(within)) rownames(within)[!is.na(within[, 1L])]
    for (arm in noted) {
      cat(sprintf(paste0("  The %s median is the midpoint of the Turnbull ",
                         "interval (%.4g, %.4g]: the data are compatible ",
                         "with any median in it.\n"),
                  arm, within[arm, "lower"], within[arm, "upper"]))
    }
    model <- if (identical(x$method, "pexp")) {
      "piecewise-exponential baseline"
    } else {
      "Cox"
    }
    cat(sprintf("\nLog Hazard Ratio (%s): %.4f (SE: %.4f)\n", model,
                x$estimate, x$se))
  }

  cat(sprintf("%.0f%% CI: [%.4f, %.4f]\n",
              x$conf_level * 100, x$ci_lower, x$ci_upper))
  .print_effect_measures(x)
  invisible(x)
}


#' Print how the comparator rows make the comparator rate of a benchmark
#'
#' Nothing for one count row, or a result made before the field existed.
#' @noRd
.print_comparator_rate <- function(x) {
  kind <- x$comparator_rate
  if (is.null(kind)) return(invisible())
  # Imputed data hold the rows in each imputation.
  agd <- x$data$agd$data %||% x$data$imputations[[1L]]$agd$data
  rows <- nrow(agd)
  standardized <- paste0(
    "  The comparator rate is standardized to the patients of its %d ",
    "aggregate rows (rate_row_weights = \"patients\"): the rows' rates\n",
    "  weighted by their patients.\n"
  )
  crude <- paste0(
    "  The comparator rate is the crude rate of its %d aggregate rows ",
    "(rate_row_weights = \"exposure\"): their events over their\n",
    "  exposure.\n"
  )
  schedule <- paste0(
    "  The comparator rate is schedule-based: a constant rate fitted to ",
    "the risks of its binary rows by their follow-up\n  times, whatever ",
    "their rate_row_weights.\n"
  )
  text <- list(standardized = standardized, crude = crude)
  cat(if (kind == "schedule") schedule else sprintf(text[[kind]], rows))
  invisible()
}


#' Print the dispersion a negative binomial benchmark used
#' @noRd
.print_count_dispersion <- function(x) {
  if (!identical(x$family, "negbinomial")) return(invisible())
  if (is.na(x$phi) && is.na(x$se) &&
        !identical(x$data$family, "negbinomial")) {
    cat("Dispersion of the aggregate rows: not estimated (the patient-level",
        "counts are Poisson); no standard error\n")
  } else if (is.na(x$phi) && is.na(x$se)) {
    cat("Dispersion: not estimated; no standard error\n")
  } else if (is.na(x$phi)) {
    cat("Dispersion: not estimated; Poisson standard errors\n")
  } else if (is.finite(x$phi)) {
    cat(sprintf("Dispersion (from the index IPD): phi = %.4g\n", x$phi))
  } else {
    cat("Dispersion (from the index IPD): none beyond the Poisson model\n")
  }
  if (!is.null(x$se_poisson_limit)) {
    cat(sprintf(paste0(
      "Poisson-limit SE of the log rate ratio: %.4f, a lower bound (the ",
      "variation the\ndispersion adds is left out)\n"
    ), x$se_poisson_limit))
  }
}


#' @method summary mlumr_naive
#' @export
summary.mlumr_naive <- function(object, ...) {
  print.mlumr_naive(object, ...)
}


#' @method print mlumr_stc
#' @export
print.mlumr_stc <- function(x, ...) {
  family <- x$family %||% "binomial"
  cat("Simulated Treatment Comparison (G-computation)\n")
  cat("===============================================\n\n")
  .print_subgroup_left_out(x$data)
  cat("Treatments:", paste(.treatment_labels(x$data), collapse = " vs "),
      "\n\n")
  .print_mi_pooled(x)
  cat("Estimand population: comparator\n")
  cat("Treating this as the index-population effect requires a separate ",
      "effect-equality assumption; this calculation does not transport to ",
      "the index population.\n\n", sep = "")

  # An unverified estimate must not print like a verified one.
  if (identical(x$penalty, "firth")) {
    index <- .treatment_labels(x$data)[[1L]]
    of_index <- function(s) stats::setNames(list(s), index)
    .print_stc_penalty(
      if (!is.null(x$separation)) of_index(x$separation),
      lapply(x$imputations, function(r) of_index(r$separation))
    )
    cat("\n")
  } else if (identical((x$separation %||% list())$status, "unknown")) {
    cat("Separation: NOT VERIFIED (", x$separation$reason, "). Only the ",
        "fitted-value screen ran, which cannot see quasi-complete ",
        "separation.\n\n", sep = "")
  }

  if (family == "binomial") {
    cat(sprintf("Marginalized P(Y=1|index trt, comp pop): %.4f\n", x$p_hat_index))
    cat(sprintf("Observed P(Y=1|comp trt, comp pop):      %.4f\n", x$p_comparator))
    link_label <- switch(x$link %||% "logit",
      logit   = "Log Odds Ratio",
      probit  = "Probit Difference",
      cloglog = "Cloglog Difference"
    )
    cat(sprintf("\n%s: %.4f (SE: %.4f)\n", link_label, x$estimate, x$se))
  } else if (family == "normal") {
    cat(sprintf("Marginalized E[Y|index trt, comp pop]: %.4f\n", x$y_hat_index))
    cat(sprintf("Observed E[Y|comp trt, comp pop]:      %.4f\n", x$y_comparator))
    # Under a log link `estimate` is the log mean ratio and `md` the mean
    # difference; a v0.1.0 result has no `md` and holds the difference in
    # `estimate`.
    if (identical(x$link, "log") && !is.null(x$md)) {
      cat(sprintf("\nLog Mean Ratio: %.4f (SE: %.4f)\n", x$estimate, x$se))
    } else {
      cat(sprintf("\nMean Difference: %.4f (SE: %.4f)\n", x$estimate, x$se))
    }
  } else if (.is_count_family(family)) {
    cat(sprintf("Marginalized rate (index trt, comp pop): %.4f\n", x$rate_hat_index))
    cat(sprintf("Observed rate (comp trt, comp pop):      %.4f\n", x$rate_comparator))
    # Binary comparator rows say what their rate is just below.
    if (is.null(x$follow_up)) .print_comparator_rate(x)
    .print_count_dispersion(x)
    if (!is.null(x$follow_up)) {
      # Binary comparator rows: both rates are fitted to their schedule.
      cat(sprintf(paste("Both rates are constant rates fitted to the",
                        "comparator's follow-up (t = %s): at one time the",
                        "ratio is that of the\nmarginal cumulative hazards",
                        "through t.\n"),
                  paste(format(unique(x$follow_up)), collapse = ", ")))
    }
    cat(sprintf("\nLog Rate Ratio: %.4f (SE: %.4f)\n", x$estimate, x$se))
  } else {
    cat(sprintf("Method note: package-specific %s survival extension.\n",
                if (x$distribution %in% c("mspline", "pexp") &&
                      !isTRUE(x$approximated)) {
                  "flexible-baseline"
                } else {
                  "parametric"
                }))
    if (!is.null(x$out_of_family)) {
      # The fitted shape or Q left the Bayesian model's parameter space.
      cat(sprintf(paste0("Distribution: %s (%s = %s is outside mlumr()'s '%s' ",
                         "parameter space) | RMST horizon: %.3f\n"),
                  x$distribution_fit, x$out_of_family,
                  paste(sprintf("%.4g", x$family_par), collapse = " / "),
                  x$distribution, x$horizon))
    } else if (isTRUE(x$approximated)) {
      # A result from a version that fitted a Weibull in place of a flexible
      # baseline.
      cat(sprintf(paste0("Distribution: %s (Weibull approximation of '%s') | ",
                         "RMST horizon: %.3f\n"),
                  x$distribution_fit %||% "weibull", x$distribution, x$horizon))
    } else {
      cat(sprintf("Distribution: %s | RMST horizon: %.3f\n",
                  x$distribution, x$horizon))
    }
    shared <- identical(x$aux_by, "none")
    if (shared) {
      cat("Baseline shape: shared by both arms (aux_by = \"none\"); ",
          "comparator covariate effects are the index ones (SPFA)\n", sep = "")
    }
    if (!is.null(x$smoothing_sd)) {
      if (shared) {
        cat(sprintf("Smoothing SD: %.3g (shared baseline)\n",
                    x$smoothing_sd[["shared"]]))
      } else {
        cat(sprintf("Smoothing SD: %.3g (index), %.3g (comparator)\n",
                    x$smoothing_sd[["index"]], x$smoothing_sd[["comparator"]]))
      }
    }
    # The comparator RMST is a parametric fit too, not a Kaplan-Meier area.
    cat(sprintf("Marginalized RMST (index trt, comp pop): %.4f\n", x$rmst_index))
    cat(sprintf("Fitted RMST (comp trt, comp pop):        %.4f\n",
                x$rmst_comparator))
    req <- x$n_boot_requested %||% x$n_boot %||% 0L
    # Pooling averages counts that differ between imputations, so read each
    # imputation's own counts and print their range.
    each <- function(get) {
      rs <- if (is.null(x$mi)) list(x) else x$imputations
      vapply(rs, function(r) as.integer(get(r)), integer(1))
    }
    span <- function(v) {
      if (min(v) == max(v)) sprintf("%d", min(v)) else
        sprintf("%d to %d", min(v), max(v))
    }
    oks <- each(function(r) r$n_boot_ok %||% r$n_boot %||% 0L)
    okn <- min(oks)
    if (is.na(x$se)) {
      # Branch on the success count: one surviving resample is not a failure.
      if (req == 0L) {
        cat(sprintf(paste0("\nRMST Difference: %.4f (point estimate only; ",
                           "bootstrap disabled, n_boot = 0)\n"), x$estimate))
      } else if (!is.null(x$mi)) {
        # Pooled counts can be averages; the note above names the imputations.
        cat(sprintf(paste0("\nRMST Difference: %.4f (point estimate only; too ",
                           "few bootstrap resamples succeeded in some ",
                           "imputations)\n"), x$estimate))
      } else if (okn == 0L) {
        cat(sprintf(paste0("\nRMST Difference: %.4f (point estimate only; all ",
                           "%d bootstrap resample(s) failed)\n"),
                    x$estimate, req))
      } else {
        cat(sprintf(paste0("\nRMST Difference: %.4f (point estimate only; ",
                           "%d of %d bootstrap resample(s) succeeded, too few ",
                           "for a standard error)\n"),
                    x$estimate, okn, req))
      }
    } else if (okn < req) {
      cat(sprintf(paste0("\nRMST Difference: %.4f (bootstrap SE: %.4f, %s of %d ",
                         "reps succeeded, %s failed)\n"),
                  x$estimate, x$se, span(oks), req, span(req - oks)))
    } else {
      cat(sprintf("\nRMST Difference: %.4f (bootstrap SE: %.4f, %d reps)\n",
                  x$estimate, x$se, okn))
    }
    # The cumulative-hazard ratio can rest on fewer resamples than the RMST.
    okc <- each(function(r) r$n_boot_ok_log_chr %||% NA_integer_)
    if (req > 0L && !anyNA(okc) && !identical(okc, oks)) {
      cat(sprintf(paste0("Log cumulative-hazard-ratio SE based on %s of %d ",
                         "resample(s)\n"), span(okc), req))
    }
    # Resamples can leave the parameter space while the point estimate stays
    # inside; they still enter the standard error.
    oof <- each(function(r) r$n_boot_out_of_family %||% NA_integer_)
    if (!anyNA(oof) && max(oof) > 0L) {
      cat(sprintf(paste0("Bootstrap: %s of %d resample(s) fitted %s < 0, ",
                         "outside mlumr()'s '%s' parameter space, and are ",
                         "included in the SE\n"),
                  span(oof), req, x$family_par_name %||% "the shape",
                  x$distribution))
    }
  }

  if (!is.na(x$ci_lower)) {
    cat(sprintf("%.0f%% CI: [%.4f, %.4f]\n",
                x$conf_level * 100, x$ci_lower, x$ci_upper))
  }
  .print_effect_measures(x)

  if (!is.null(x$glm_fit)) {
    cat("\nOutcome model coefficients:\n")
    print(round(coef(x$glm_fit), 4))
  }
  invisible(x)
}


#' @method summary mlumr_stc
#' @export
summary.mlumr_stc <- function(object, ...) {
  print.mlumr_stc(object, ...)
  # A survival STC has no GLM behind it.
  if (!is.null(object$glm_fit)) {
    cat("\nFull GLM summary:\n")
    # The scale of a count model is one, as in the reported standard errors.
    if (.is_count_family(object$family)) {
      print(summary(object$glm_fit, dispersion = 1))
    } else {
      print(summary(object$glm_fit))
    }
  }
  invisible(object)
}


#' Whether a survival fit's hazard ratio needs a time to be read at
#'
#' Under proportional hazards with a baseline shape per study or treatment,
#' or under a shape regression, the marginal hazard ratio changes with time
#' and has no default time ([.marginal_shapes_differ()]).
#' @noRd
.surv_hr_needs_time <- function(object) {
  identical(object$family, "survival") && isTRUE(object$surv_info$is_ph) &&
    .marginal_shapes_differ(object)
}

#' The note printed in place of a hazard ratio that needs a time
#' @param regressed Whether the reason is a shape regression.
#' @noRd
.surv_hr_needs_time_note <- function(regressed = FALSE) {
  if (regressed) {
    return(c(
      "  Marginal hazard ratio: not shown. Under a shape regression the shape",
      "  varies with the covariates, so the hazards of two arms are not",
      "  proportional in any population whose covariates vary, and it has",
      "  no default time. Use",
      "  marginal_effects(fit, at_time = ) with positive fitted times, or",
      "  effect = \"chr\", the cumulative hazard ratio at the RMST horizon."
    ))
  }
  c("  Marginal hazard ratio: not shown. Between arms of different baseline",
    "  shapes it changes with time and has no default time. Use",
    "  marginal_effects(fit, at_time = ) for the hazard ratio at chosen",
    "  fitted times, or the RMST effects, which do not depend on a time.")
}


# Attach an mlumr result class (+ attributes) while keeping data.frame as a parent
# so existing data-frame behavior (indexing, knitr::kable, the reporting engine,
# tests using inherits()) is unchanged. S3 print dispatch falls through to
# print.data.frame, so these print as ordinary tables.
#' @noRd
.mlumr_result <- function(df, subclass, ...) {
  df <- as.data.frame(df)
  attrs <- list(...)
  for (nm in names(attrs)) attr(df, nm) <- attrs[[nm]]
  class(df) <- c(subclass, "data.frame")
  df
}


# All effect measures derivable from a naive/STC result, as a tidy data frame
# (Measure, Estimate, SE, CI_lower, CI_upper). The per-arm absolute outcomes
# yield every comparative measure for the family, so the benchmarks are reported
# as completely as the method allows.
.effect_measures_df <- function(x) {
  fam <- x$family %||% "binomial"
  link <- x$link %||% "logit"
  # A missing bound is NULL on some results and NA on others; normalize to
  # NA_real_ and keep Inf, which an exact ratio can reach.
  num <- function(v) {
    if (is.null(v) || length(v) != 1L || !is.numeric(v) || is.na(v) || is.nan(v)) {
      return(NA_real_)
    }
    as.numeric(v)
  }
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  add <- function(measure, est, se = NA_real_, lo = NA_real_, hi = NA_real_) {
    est <- num(est)
    if (is.na(est)) return(invisible())
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(
      Measure = measure,
      Estimate = est,
      SE = num(se),
      CI_lower = num(lo),
      CI_upper = num(hi),
      stringsAsFactors = FALSE
    )
    invisible()
  }
  # exp() of a normalized bound, so NULL stays NA.
  eexp <- function(v) exp(num(v))
  if (fam == "binomial") {
    lab <- switch(link, logit = "Log odds ratio", probit = "Probit difference",
                  cloglog = "Cloglog difference", "Link-scale difference")
    add(lab, x$estimate, x$se, x$ci_lower, x$ci_upper)
    if (identical(link, "logit")) {
      add("Odds ratio", eexp(x$estimate), NA_real_, eexp(x$ci_lower), eexp(x$ci_upper))
    }
    add("Risk difference", x$rd, x$rd_se, x$rd_lower, x$rd_upper)
    if (!is.null(x$log_rr)) {
      add("Risk ratio", eexp(x$log_rr), NA_real_, eexp(x$log_rr_lower), eexp(x$log_rr_upper))
    }
  } else if (fam == "normal") {
    if (is.null(x$md)) {
      # naive() and a v0.1.0 stc() result hold the response-scale mean
      # difference in `estimate` under every link, and carry no `md`.
      add("Mean difference", x$estimate, x$se, x$ci_lower, x$ci_upper)
    } else {
      # Under a log link `estimate` is the log mean ratio and gets its own rows.
      if (identical(link, "log")) {
        add("Log mean ratio", x$estimate, x$se, x$ci_lower, x$ci_upper)
        add("Mean ratio", eexp(x$estimate), NA_real_, eexp(x$ci_lower), eexp(x$ci_upper))
      }
      add("Mean difference", x$md, x$md_se, x$md_lower, x$md_upper)
    }
  } else if (.is_count_family(fam)) {
    add("Log rate ratio", x$estimate, x$se, x$ci_lower, x$ci_upper)
    add("Rate ratio", eexp(x$estimate), NA_real_, eexp(x$ci_lower), eexp(x$ci_upper))
    # Rate difference per unit exposure; an older result without it omits the row.
    add("Rate difference", x$rd, x$rd_se, x$rd_lower, x$rd_upper)
  } else {  # survival
    if (!is.null(x$rmst_diff)) {                       # STC: RMST + cumhaz ratio
      add("RMST difference", x$rmst_diff, x$se, x$ci_lower, x$ci_upper)
      if (!is.null(x$log_chr)) {
        # A ratio of cumulative hazards at the horizon, not a hazard ratio.
        add("Log cumulative-hazard ratio (at horizon)",
            x$log_chr, x$log_chr_se, x$log_chr_lower, x$log_chr_upper)
        add("Cumulative-hazard ratio (at horizon)",
            eexp(x$log_chr), NA_real_, eexp(x$log_chr_lower), eexp(x$log_chr_upper))
      }
    } else {                                           # naive: conditional HR
      # A result without `method` is from a version that fitted only Cox.
      model <- if (identical(x$method, "pexp")) "piecewise-exponential" else "Cox"
      add(sprintf("Log hazard ratio (%s)", model), x$estimate, x$se,
          x$ci_lower, x$ci_upper)
      add(sprintf("Hazard ratio (%s)", model), eexp(x$estimate), NA_real_,
          eexp(x$ci_lower), eexp(x$ci_upper))
    }
  }
  if (!length(acc$rows)) return(NULL)
  do.call(rbind, acc$rows)
}

#' Label indexed beta rows with covariate names for display
#'
#' Rewrites `beta[1]` to `beta[age]` (and `beta_index[1]`,
#' `beta_comparator[1]` likewise) in the printed copy, as multinma does.
#'
#' @param df A slice of `fit$summary`.
#' @param covariates Character vector of covariate names, in model order.
#' @return `df` with its `variable` column relabeled where possible.
#' @noRd
.label_beta_rows <- function(df, covariates) {
  if (!length(covariates) || !nrow(df)) return(df)
  m <- regmatches(df$variable,
                  regexec("^(beta|beta_index|beta_comparator)\\[([0-9]+)\\]$",
                          df$variable))
  df$variable <- vapply(seq_along(m), function(i) {
    p <- m[[i]]
    if (length(p) != 3L) return(df$variable[i])
    k <- as.integer(p[[3]])
    if (is.na(k) || k < 1L || k > length(covariates)) return(df$variable[i])
    sprintf("%s[%s]", p[[2]], covariates[k])
  }, character(1))
  df
}

# Print the full effect-measures table for a naive/STC benchmark.
.print_effect_measures <- function(x) {
  df <- tryCatch(.effect_measures_df(x), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(invisible())
  cl <- x$conf_level %||% 0.95
  fmt <- function(v) if (is.na(v)) "" else formatC(v, format = "f", digits = 4)
  cat(sprintf("\nAll effect measures (%.0f%% CI):\n", cl * 100))
  width <- max(nchar(df$Measure))
  for (i in seq_len(nrow(df))) {
    se <- if (is.na(df$SE[i])) "" else sprintf(" (SE %s)", fmt(df$SE[i]))
    ci <- if (is.na(df$CI_lower[i])) "" else
      sprintf(" [%s, %s]", fmt(df$CI_lower[i]), fmt(df$CI_upper[i]))
    cat(sprintf("  %-*s %8s%s%s\n", width, df$Measure[i], fmt(df$Estimate[i]),
                se, ci))
  }
  invisible()
}

#' The likelihoods of a fit, in words, when they are not its family's own
#'
#' `NULL` for a fit whose patients and aggregate rows both take the family's
#' likelihood, which is every fit made before `fit$likelihood` existed.
#' @noRd
.likelihood_label <- function(fit) {
  lik <- fit$likelihood
  if (is.null(lik) || (lik[["ipd"]] == lik[["agd"]] &&
                         lik[["agd"]] == (fit$family %||% "binomial"))) {
    return(NULL)
  }
  # A binary side paired with counts is on the log hazard.
  offset <- if (fit$family != "binomial") {
    ", complementary log-log link with the follow-up time offset"
  }
  describe <- function(side) {
    switch(lik[[side]],
      binomial = paste0(if (side == "ipd") "Bernoulli" else {
        "binomial at the averaged event probability"
      }, offset),
      binomial2 = paste0("two-parameter binomial", offset),
      binomial_moments = paste0(
        "two-moment count model (approximation)", offset
      ),
      binomial_exact = paste0(
        "exact Poisson binomial conditional on declared strata", offset
      ),
      poisson = "Poisson",
      negbinomial = "negative binomial",
      lik[[side]])
  }
  paste0(describe("ipd"), " (IPD); ", describe("agd"), " (AgD)")
}

#' Print the likelihood line of a fit, when it has one
#' @noRd
.cat_likelihood <- function(fit) {
  label <- .likelihood_label(fit)
  if (!is.null(label)) cat("Likelihood:", label, "\n")
  invisible(label)
}
