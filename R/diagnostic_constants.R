#' Quantities that a fit's program fixes, which the diagnostics do not judge
#'
#' The parametric survival program reports the shapes of each intercept,
#' `aux_of_mu[a]` and `aux2_of_mu[a]` (`aux_val`, `aux_val_cmp`, `aux2_val`
#' and `aux2_val_cmp` in a two-treatment fit). A distribution without a
#' shape (`stan_data$dist` 1, exponential, or 4, exponential AFT) has no
#' first shape, and every distribution but the generalized gamma (code 9)
#' has no second shape: the program sets each such entry to 1 in every
#' draw. Their Rhat and effective sample sizes cannot be computed and say
#' nothing about convergence, so they are left out of the checks. The
#' ordered program reports the first cut point of each set, `cut[t,1]`,
#' which is 0 in every draw. No other
#' quantity any program reports is fixed by construction: the binary,
#' normal, count and spline survival programs derive every reported
#' quantity from sampled parameters.
#'
#' The rule reads the program's structure and the fit's data (`dist`), not
#' the draws, so a shape that the model lets vary is judged even when its
#' draws are all equal.
#' @param fit An `mlumr_fit` object.
#' @return The names of the fixed quantities among the summary's variables.
#' @noRd
.fixed_by_construction <- function(fit) {
  vars <- as.character(fit$summary$variable)
  if (identical(fit$family, "ordered")) {
    return(grep("^cut\\[[0-9]+,1\\]$", vars, value = TRUE))
  }
  dist <- fit$stan_data$dist
  if (!identical(fit$family, "survival") || !length(vars) ||
        length(dist) != 1L || is.na(dist)) {
    return(character(0))
  }
  dist <- as.integer(dist)
  fixed <- character(0)
  if (dist %in% c(1L, 4L)) {
    fixed <- grep("^aux_of_mu\\[[0-9]+\\]$|^aux_val(_cmp)?$", vars,
                  value = TRUE)
  }
  if (dist != 9L) {
    fixed <- c(fixed, grep("^aux2_of_mu\\[[0-9]+\\]$|^aux2_val(_cmp)?$", vars,
                           value = TRUE))
  }
  fixed
}


#' The summary rows the convergence diagnostics judge
#'
#' The summary without the quantities `.fixed_by_construction()` names, and
#' without the stored log prior (`lprior`, `lprior_parts`): it is a function
#' of the parameters, which are judged themselves, and a component with only
#' flat priors is zero in every draw.
#' @param fit An `mlumr_fit` object.
#' @return A data frame, `fit$summary` less those rows.
#' @noRd
.judged_summary <- function(fit) {
  s <- fit$summary
  if (!is.data.frame(s)) return(s)
  fixed <- c(.fixed_by_construction(fit),
             grep("^lprior", s$variable, value = TRUE))
  if (!length(fixed)) return(s)
  s[!as.character(s$variable) %in% fixed, , drop = FALSE]
}


#' Why judged quantities have no Rhat or effective sample size, from draws
#'
#' A quantity the model lets vary whose stored draws are all equal is a
#' chain that did not move or a parameter held at a bound; one with a
#' draw that is not finite has no diagnostic either. Others, and every
#' quantity of a fit without stored draws, have no cause the fit records.
#' @param fit An `mlumr_fit` object.
#' @param summary `.judged_summary(fit)`.
#' @return A list: `constant` and `nonfinite`, the names of such quantities
#'   among those whose Rhat, bulk or tail effective sample size is missing.
#' @noRd
.missing_diagnostic_causes <- function(fit, summary) {
  none <- list(constant = character(0), nonfinite = character(0))
  draws <- fit$draws
  if (!is.data.frame(summary) || !nrow(summary) || is.null(draws) ||
        !length(colnames(draws))) {
    return(none)
  }
  missing <- rep(FALSE, nrow(summary))
  for (col in c("Rhat", "n_eff", "ess_tail")) {
    v <- summary[[col]]
    if (is.numeric(v)) missing <- missing | is.na(v)
  }
  vars <- intersect(as.character(summary$variable[missing]), colnames(draws))
  kind <- vapply(vars, function(v) {
    x <- draws[[v]]
    if (!is.numeric(x) || !length(x)) return("")
    if (!all(is.finite(x))) return("nonfinite")
    if (all(x == x[[1L]])) return("constant")
    ""
  }, character(1))
  list(constant = vars[kind == "constant"],
       nonfinite = vars[kind == "nonfinite"])
}


#' Warn about judged quantities whose draws explain a missing diagnostic
#'
#' @param causes `.missing_diagnostic_causes()`.
#' @return `NULL`, invisibly.
#' @noRd
.warn_missing_diagnostic_causes <- function(causes) {
  some <- function(x) {
    shown <- utils::head(x, 6L)
    paste0(paste(shown, collapse = ", "),
           if (length(x) > length(shown)) {
             sprintf(" and %d more", length(x) - length(shown))
           } else {
             ""
           })
  }
  if (length(causes$constant)) {
    warning(sprintf(paste0(
      "%d quantit%s that the model lets vary %s the same value in every ",
      "draw: %s. A chain that did not move, or a parameter held at a bound ",
      "of its support, leaves its Rhat and effective sample sizes ",
      "undefined, so convergence was not checked for %s. Inspect the ",
      "chains before reporting these results."
    ), length(causes$constant),
    if (length(causes$constant) == 1L) "y" else "ies",
    if (length(causes$constant) == 1L) "has" else "have",
    some(causes$constant),
    if (length(causes$constant) == 1L) "it" else "them"), call. = FALSE)
  }
  if (length(causes$nonfinite)) {
    warning(sprintf(paste0(
      "%d quantit%s %s draws that are not finite: %s. Rhat and the ",
      "effective sample sizes cannot be computed for %s, so convergence ",
      "was not checked there."
    ), length(causes$nonfinite),
    if (length(causes$nonfinite) == 1L) "y" else "ies",
    if (length(causes$nonfinite) == 1L) "has" else "have",
    some(causes$nonfinite),
    if (length(causes$nonfinite) == 1L) "it" else "them"), call. = FALSE)
  }
  invisible(NULL)
}
