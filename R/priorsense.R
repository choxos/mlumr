# The log prior density of each draw, for power-scaling with the priorsense
# package. The Stan programs report it as generated quantities: `lprior`, the
# total, and `lprior_parts`, one element per component, whose order is that of
# inst/stan/include/layout_prior_parts.stan and then the program's own.

#' The components of a program's stored log prior, in its order
#' @param program The Stan program.
#' @param d The Stan data the fit was sampled with.
#' @noRd
.lprior_tags <- function(program, d) {
  on <- function(x) isTRUE(as.integer(x) > 0L)
  hierarchical <- on(d$hierarchical)
  own <- switch(
    program,
    mlumr_normal = c(sigma = TRUE),
    mlumr_poisson = c(dispersion = on(d$overdispersed)),
    mlumr_ordered = c(cut = d$n_cat > 2L),
    mlumr_survival = c(aux = !d$dist %in% c(1L, 4L), aux2 = d$dist == 9L,
                       aux_reg = on(d$n_aux_cov)),
    mlumr_survival_mspline = c(smooth = TRUE, aux_reg = on(d$n_aux_cov))
  )
  present <- c(intercept = TRUE, trt = hierarchical && d$n_trt > 1L,
               het = hierarchical, slope = on(d$n_cov), own)
  names(present)[present]
}

#' The log prior of every draw: the total, then its components by name
#'
#' Read from the stored draws; for a fit without them (made before the
#' programs reported them, or with `pars` leaving them out), from the
#' installed program at the stored parameter draws.
#' @return A numeric matrix, columns `lprior` and `lprior_<component>`;
#'   components equal in every draw, those with only flat priors, are left
#'   out.
#' @noRd
.lprior_matrix <- function(object) {
  old <- .program_use$words
  .program_use$words <- list(
    lead = "The log prior of this fit cannot be computed: ",
    task = "power-scaling", off = "", moves = "which the log prior reads"
  )
  on.exit(.program_use$words <- old)
  program <- .loo_mm_program(object)
  tags <- .lprior_tags(program, object$stan_data)
  parts <- sprintf("lprior_parts[%d]", seq_along(tags))
  columns <- c("lprior", parts)
  out <- if (all(columns %in% colnames(object$draws))) {
    as.matrix(object$draws[, columns, drop = FALSE])
  } else {
    .lprior_from_program(object, columns)
  }
  dimnames(out) <- list(NULL, c("lprior", paste0("lprior_", tags)))
  varies <- apply(out, 2L, function(x) any(x != x[1L]))
  varies[1L] <- TRUE
  out[, varies, drop = FALSE]
}

# The program's log prior at the stored draws. The log density must be the
# stored one, as for moment matching, so that the priors are the fit's.
.lprior_from_program <- function(object, columns) {
  model <- .loo_mm_model(object)
  upars <- .loo_mm_unconstrain(model, .loo_mm_draws(object, model))
  if (is.null(object$draws$lp__)) {
    .loo_mm_refuse(paste0("the fit does not store the log density lp__, ",
                          "against which the installed program is checked."))
  }
  lp <- apply(upars, 1L, function(u) {
    rstan::log_prob(model$instance, u, adjust_transform = TRUE,
                    gradient = FALSE)
  })
  .loo_mm_anchor(matrix(lp), matrix(as.numeric(object$draws$lp__)),
                 model$program, what = "log density (lp__)")
  at <- match(columns, .loo_mm_column_names(model$out))
  t(vapply(seq_len(nrow(upars)), function(s) {
    model$sfi$constrain_pars(upars[s, ])[at]
  }, numeric(length(at))))
}

# A matrix or data frame of draws as posterior draws with the fit's chains.
.fit_draws_df <- function(object, x) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("Power-scaling needs the posterior package, which is not installed.",
         call. = FALSE)
  }
  x <- as.data.frame(x, optional = TRUE)
  chain <- match(.chain_id(object), unique(.chain_id(object)))
  x$.chain <- chain
  x$.iteration <- stats::ave(seq_along(chain), chain, FUN = seq_along)
  x$.draw <- seq_along(chain)
  posterior::as_draws_df(x)
}

#' Power-scaling sensitivity of a fit with the priorsense package
#'
#' Methods for the generics of the \pkg{priorsense} package, so that
#' `priorsense::powerscale_sensitivity(fit)`, `priorsense::powerscale(fit)`,
#' `priorsense::powerscale_sequence(fit)` and its plots take an `mlumr_fit`
#' (Kallioinen et al. 2024). They ask how the posterior moves when the prior
#' or the likelihood is raised to a power near one, by importance weighting
#' of the fit's draws, without a refit. They are registered when priorsense
#' is installed.
#'
#' @section Choosing a prior:
#' By default the whole prior is scaled. `prior_selection` picks components
#' by name, for example `powerscale_sensitivity(fit, prior_selection =
#' "slope")`; a fit has those that apply to it:
#' \itemize{
#'   \item `intercept`: the intercepts, or `mu_0` of hierarchical intercepts;
#'   \item `trt` and `het`: the treatment differences and the between-study SD
#'     of hierarchical intercepts;
#'   \item `slope`: the regression coefficients;
#'   \item `sigma`: the residual SD of a normal outcome;
#'   \item `dispersion`: the negative binomial dispersion;
#'   \item `cut`: the gaps between the cut points of an ordered outcome;
#'   \item `aux` and `aux2`: the shapes of a parametric survival distribution;
#'   \item `smooth`: the smoothing SDs of a flexible baseline;
#'   \item `aux_reg`: the shape regression coefficients, or for a flexible
#'     baseline their smoothing SDs.
#' }
#' A component whose priors are all [prior_flat()] does not vary and is left
#' out.
#'
#' The prior of a layer of random deviations is that of its scale. The
#' standardized deviations themselves (of the study intercepts from their
#' treatment mean, and the steps of the spline coefficients) belong to the
#' model and are not scaled; scaling them would change the model rather than
#' its prior.
#'
#' @section Likelihood:
#' The pointwise log likelihood is the one [calculate_loo()] reads: one value
#' per patient and per aggregate row, and for survival one per reconstructed
#' individual.
#'
#' @section What is not supported:
#' `moment_match = TRUE` is refused. A fit to multiply imputed data is
#' refused; use one imputation's fit, `fit$fits[[k]]`. So is a fit pooled over
#' an estimated latent correlation, since weights over its pooled draws would
#' change the fixed shares of the nodes; use one node's fit,
#' `fit$joint_pool$fits[[k]]`. A fit made before the
#' log prior was stored, or that does not keep it, is read through the
#' installed Stan program, which must reproduce the fit's log density.
#'
#' @section Relation to prior_sensitivity():
#' Power-scaling is local and quick, covers every prior of the model, and
#' tells a prior in conflict with the data from a likelihood that says
#' little. [prior_sensitivity()] refits the model over a grid of prior scales
#' and reports how the marginal effects move, which holds for large changes
#' too.
#'
#' @param x An `mlumr_fit`.
#' @param joint Return the sum over the components (for the log likelihood,
#'   over the observations) only.
#' @param log_prior_name,log_lik_name Ignored: the names are `lprior` and
#'   `log_lik`.
#' @param ... Unused.
#' @return `log_prior_draws()` and `log_lik_draws()` give
#'   \pkg{posterior} draws; `create_priorsense_data()` gives a
#'   `priorsense_data` object of the parameters and estimands with both.
#' @references Kallioinen N, Paananen T, Buerkner PC, Vehtari A (2024).
#'   Detecting and diagnosing prior and likelihood sensitivity with
#'   power-scaling. Statistics and Computing 34, 57.
#'   \doi{10.1007/s11222-023-10366-5}
#' @seealso [prior_sensitivity()], [prior_summary()]
#' @name mlumr-priorsense
#' @examples
#' \dontrun{
#' library(priorsense)
#' powerscale_sensitivity(fit, variable = c("delta_index", "delta_comparator"))
#' powerscale_sensitivity(fit, prior_selection = "slope")
#' }
NULL

#' @rdname mlumr-priorsense
#' @exportS3Method priorsense::log_prior_draws
log_prior_draws.mlumr_fit <- function(x, joint = FALSE,
                                      log_prior_name = "lprior", ...) {
  .refuse_imputed(x, "log_prior_draws")
  .validate_mlumr_fit_object(x)
  out <- .lprior_matrix(x)
  if (joint) out <- out[, "lprior", drop = FALSE]
  .fit_draws_df(x, out)
}

#' @rdname mlumr-priorsense
#' @exportS3Method priorsense::log_lik_draws
log_lik_draws.mlumr_fit <- function(x, joint = FALSE,
                                    log_lik_name = "log_lik", ...) {
  .refuse_imputed(x, "log_lik_draws")
  out <- extract_log_lik(x)
  out <- if (joint) {
    cbind(log_lik = rowSums(out))
  } else {
    `colnames<-`(out, sprintf("log_lik[%d]", seq_len(ncol(out))))
  }
  .fit_draws_df(x, out)
}

# A fit to multiply imputed data is not an `mlumr_fit`; refused by name.
#' @exportS3Method priorsense::create_priorsense_data
create_priorsense_data.mlumr_mi_fit <- function(x, ...) {
  .refuse_imputed(x, "create_priorsense_data")
}

#' @rdname mlumr-priorsense
#' @exportS3Method priorsense::create_priorsense_data
create_priorsense_data.mlumr_fit <- function(x, ...) {
  .refuse_imputed(x, "create_priorsense_data")
  .validate_mlumr_fit_object(x)
  if (!is.null(x$joint_pool)) {
    stop("Power-scaling is refused for a fit pooled over the three nodes of ",
         "an estimated latent correlation: weights over the pooled draws ",
         "would change the nodes' shares, which the pooling holds fixed. ",
         "Scale one node's fit, `fit$joint_pool$fits[[k]]`.", call. = FALSE)
  }
  # priorsense does not pass `moment_match` on; it is an argument of the
  # function that called the generic.
  if (isTRUE(get0("moment_match", parent.frame(), inherits = FALSE))) {
    stop("Power-scaling an mlumr fit does not support `moment_match = TRUE`. ",
         "Where priorsense reports a high Pareto k, refit with the changed ",
         "prior instead (see prior_sensitivity()).", call. = FALSE)
  }
  # The parameters and estimands: not the densities, nor the predictor of
  # each patient.
  keep <- !grepl("^(lprior|log_lik|log_L_ipd|eta_ipd|lp__)", names(x$draws))
  priorsense::create_priorsense_data(
    .fit_draws_df(x, x$draws[, keep, drop = FALSE]), fit = x,
    log_prior = log_prior_draws.mlumr_fit(x),
    log_lik = log_lik_draws.mlumr_fit(x)
  )
}
