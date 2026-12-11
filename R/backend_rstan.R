#' Count transitions that stopped at the sampler's treedepth limit
#'
#' @param sp Per-chain sampler parameter matrices from
#'   [rstan::get_sampler_params()].
#' @param limit The `max_treedepth` the sampler actually ran under.
#' @return A single count across all chains.
#' @noRd
.count_treedepth_hits <- function(sp, limit) {
  sum(vapply(sp, function(x) sum(x[, "treedepth__"] >= limit), numeric(1)))
}

#' Merge a caller's rstan `control` with the settings mlumr names itself
#'
#' Tested by name, since `control = NULL` is present in `dots` and would
#' still reach `rstan::sampling()` as a second `control`.
#' @return A list with the merged `control` and `dots` with `control` removed.
#' @noRd
.merge_sampler_control <- function(adapt_delta, max_treedepth, dots) {
  control <- list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)
  if ("control" %in% names(dots)) {
    supplied <- dots[["control"]]
    if (!is.null(supplied)) {
      if (!is.list(supplied)) {
        stop("`control` must be a list of sampler settings.", call. = FALSE)
      }
      # The caller's entries win.
      control <- utils::modifyList(control, supplied)
      # A NULL from the caller leaves mlumr's own value in place.
      for (nm in c("adapt_delta", "max_treedepth")) {
        if (is.null(control[[nm]])) {
          control[[nm]] <- if (identical(nm, "adapt_delta")) adapt_delta else
            max_treedepth
        }
      }
      # Same validators as the arguments.
      .validate_mlumr_adapt_delta(control[["adapt_delta"]])
      .validate_mlumr_integer(control[["max_treedepth"]], "max_treedepth",
                              lower = 1L)
    }
    dots[["control"]] <- NULL
  }
  list(control = control, dots = dots)
}

#' Fit a Stan model using rstan
#' @noRd
fit_rstan <- function(model_name, stan_data, chains, iter, warmup,
                      seed, adapt_delta, max_treedepth, refresh, ...) {

  dots <- list(...)
  # A caller's `control` is merged with mlumr's rather than passed beside it.
  merged <- .merge_sampler_control(adapt_delta, max_treedepth, dots)
  control <- merged$control
  dots <- merged$dots

  fit <- do.call(rstan::sampling, c(
    list(
      stanmodels[[model_name]],
      data = stan_data,
      chains = chains,
      iter = iter,
      warmup = warmup,
      seed = seed,
      control = control,
      refresh = refresh
    ),
    dots
  ))

  draws <- as.data.frame(fit)

  # Draws are chain-major; label them from the fitted chain count.
  n_chains_fit <- tryCatch(as.integer(fit@sim$chains),
                           error = function(e) NA_integer_)
  chain_ids <- if (!is.na(n_chains_fit) && n_chains_fit >= 1L &&
                     nrow(draws) %% n_chains_fit == 0L) {
    rep(seq_len(n_chains_fit), each = nrow(draws) %/% n_chains_fit)
  } else {
    NULL
  }

  summary_stats <- rstan::summary(fit)$summary
  summary_df <- as.data.frame(summary_stats)
  summary_df$variable <- rownames(summary_stats)
  summary_df <- summary_df[, c("variable", setdiff(names(summary_df), "variable"))]
  # rstan's summary has the classic split Rhat and ESS; replace them with the
  # rank-normalized ones cmdstanr reports.
  summary_df <- .add_convergence_columns(summary_df, draws, chain_ids)

  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_divergent <- sum(vapply(sp, function(x) sum(x[, "divergent__"]), numeric(1)))
  # Count against the limit the sampler ran under, which is the merged one.
  n_max_td <- .count_treedepth_hits(sp, control[["max_treedepth"]])

  list(
    native_fit = fit,
    draws = draws,
    chain_ids = chain_ids,
    summary_df = summary_df,
    n_divergent = n_divergent,
    n_max_td = n_max_td,
    # What the sampler ran under, quoted by the diagnostics.
    adapt_delta_used = control[["adapt_delta"]],
    max_treedepth_used = control[["max_treedepth"]],
    # The whole merged list, so a refit can replay it.
    control_used = control,
    n_chains_requested = as.integer(chains),
    n_chains_returned = .n_chains_returned(chain_ids, chains)
  )
}


#' Whether the posterior package is installed
#' @noRd
.posterior_available <- function() requireNamespace("posterior", quietly = TRUE)


#' Rank-normalized Rhat and bulk and tail ESS from the draws
#'
#' Both engines report these under rstan's column names, so a fit's
#' convergence diagnostics mean the same whichever engine ran it: `Rhat` is
#' the rank-normalized split Rhat, `n_eff` the bulk effective sample size and
#' `ess_tail` the tail effective sample size (Vehtari, Gelman, Simpson,
#' Carpenter and Buerkner 2021), each computed from the post-warmup draws laid
#' out as iterations by chains. `posterior` computes them when installed, and
#' otherwise rstan's implementations of the same definitions, which agree with
#' it to about four significant digits. Draws that cannot be laid out as
#' chains of equal length get `NA` rather than a guess.
#' @param summary_df The engine's summary, one row per `variable`.
#' @param draws The post-warmup draws, one column per variable.
#' @param chain_ids The chain of each draw.
#' @return `summary_df` with the columns `n_eff`, `ess_tail` and `Rhat` set,
#'   matched on the variable name; a column it already has keeps its place.
#' @noRd
.add_convergence_columns <- function(summary_df, draws, chain_ids) {
  fns <- if (.posterior_available()) {
    list(n_eff = posterior::ess_bulk, ess_tail = posterior::ess_tail,
         Rhat = posterior::rhat)
  } else {
    list(n_eff = rstan::ess_bulk, ess_tail = rstan::ess_tail,
         Rhat = rstan::Rhat)
  }
  vars <- colnames(draws)
  out <- matrix(NA_real_, length(vars), length(fns),
                dimnames = list(NULL, names(fns)))
  chain <- match(chain_ids, unique(chain_ids))
  per_chain <- tabulate(chain)
  if (length(vars) && nrow(draws) && length(chain) == nrow(draws) &&
        length(unique(per_chain)) == 1L) {
    # Chain-major, each chain's draws in their stored order.
    mat <- as.matrix(draws)[order(chain), , drop = FALSE]
    for (k in seq_along(vars)) {
      col <- matrix(mat[, k], ncol = length(per_chain))
      out[k, ] <- vapply(fns, function(f) suppressWarnings(f(col)),
                         numeric(1))
    }
  }
  row <- match(summary_df$variable, vars)
  for (nm in names(fns)) summary_df[[nm]] <- out[row, nm]
  summary_df
}
