# Exact-target refits of chosen units for calculate_loo()
#
# `moment_match = list(refit = ...)` samples, for each chosen unit, the
# posterior without it: the fit's own installed program bound to the fit's
# stored Stan data with the unit's likelihood terms taken out and nothing
# else changed (basis and knots, centering, integration points, priors, QR
# rotation and layout are stored in the data and kept). A patient's rows and
# an aggregate row's rows are dropped, a joint cohort's margins are set to
# zero, and a tied pseudo-individual is taken off its retained row's
# multiplicity, the row dropped when none is left; a survival arm keeps its
# own row, so its basis and integration points stay. Before sampling, the
# log density of the full program minus that of the program without the unit
# must equal the sum of the unit's terms at stored draws, so the data
# without the unit are checked to remove exactly its terms. The unit's log
# predictive density is then estimated from the refit's draws, by the plain
# mean of its likelihood when that mean is well estimated, otherwise by the
# bridge between the full posterior's draws and the refit's.

#' The first dimension of each field of an installed program's data block
#'
#' Read from the program's source with its includes in place, as
#' `.loo_mm_declared_data()` reads the names: for `array[d1, ...] T x` it is
#' `d1`, for `vector[n] x` or `matrix[r, c] x` it is `n` or `r`, and empty
#' for a scalar.
#' @return A named character vector, one expression per field.
#' @noRd
.loo_refit_declared_dims <- function(program) {
  code <- stanmodels[[program]]@model_code
  code <- gsub("/\\*.*?\\*/", "", code, perl = TRUE)
  code <- gsub("//[^\n]*", "", code)
  start <- regexpr("(^|\n)[[:space:]]*data[[:space:]]*\\{", code)
  if (start < 0L) return(character(0))
  rest <- strsplit(substring(code, start + attr(start, "match.length")), "")[[1L]]
  depth <- cumsum((rest == "{") - (rest == "}"))
  block <- paste(rest[seq_len(which(depth < 0L)[1L] - 1L)], collapse = "")
  stmts <- trimws(gsub("[[:space:]]+", " ", strsplit(block, ";", fixed = TRUE)[[1L]]))
  stmts <- stmts[nzchar(stmts)]
  first_dim <- function(s) {
    open <- regexpr("[", s, fixed = TRUE)
    if (open < 0L) return("")
    ch <- strsplit(substring(s, open + 1L), "")[[1L]]
    lvl <- 0L
    for (j in seq_along(ch)) {
      if (ch[j] %in% c("[", "(")) lvl <- lvl + 1L
      if (ch[j] %in% c("]", ")")) {
        if (lvl == 0L) return(trimws(paste(ch[seq_len(j - 1L)], collapse = "")))
        lvl <- lvl - 1L
      }
      if (ch[j] == "," && lvl == 0L) {
        return(trimws(paste(ch[seq_len(j - 1L)], collapse = "")))
      }
    }
    ""
  }
  stats::setNames(vapply(stmts, first_dim, character(1), USE.NAMES = FALSE),
                  sub("^.*?([A-Za-z][A-Za-z0-9_]*)[[:space:]]*$", "\\1", stmts,
                      perl = TRUE))
}


#' Rows `keep` of a vector, matrix or array along its first dimension
#' @noRd
.loo_refit_take <- function(x, keep) {
  if (is.null(dim(x))) return(as.array(x[keep]))
  # Whole extents by number: TRUE is refused on an extent of zero.
  idx <- c(list(keep), lapply(dim(x)[-1L], seq_len))
  do.call(`[`, c(list(x), idx, list(drop = FALSE)))
}


#' The fit's Stan data without some pointwise columns
#'
#' `cols` index the expanded pointwise columns of `.log_lik_units()`:
#' patients first, then the aggregate terms in data order (one per
#' pseudo-individual for survival data). Every field whose first dimension
#' the program declares by a count of patients, of aggregate rows (binary,
#' normal and count programs) or of retained survival rows loses the rows
#' taken out; the count is lowered; a joint cohort's margins are set to zero,
#' which makes its term exactly zero; a tied pseudo-individual lowers its
#' retained row's multiplicity. A population left without members is taken
#' out of the estimand fields, which enter the generated quantities only.
#' Everything else is the fit's data as stored, the grids cut as for moment
#' matching.
#' @return The data as a list for the sampler.
#' @noRd
.loo_refit_cut <- function(object, cols) {
  stored <- object$stan_data
  survival <- identical(object$family, "survival")
  map <- if (survival && !.tieagg_rows_are_original(stored)) {
    .tieagg_metadata(stored)$map
  } else {
    NULL
  }
  sd <- .loo_mm_sampler_data(object)
  dims <- .loo_refit_declared_dims(.loo_mm_program(object))
  n_ipd <- as.integer(sd$n_ipd %||% 0L)
  pat <- sort(unique(cols[cols <= n_ipd]))
  agd <- sort(unique(cols[cols > n_ipd] - n_ipd))
  drop_rows <- function(sd, count, drop) {
    n <- as.integer(sd[[count]])
    if (!length(drop) || !n) return(sd)
    keep <- setdiff(seq_len(n), drop)
    fields <- names(dims)[grepl(sprintf("\\b%s\\b", count), dims, perl = TRUE)]
    for (f in intersect(fields, names(sd))) {
      x <- sd[[f]]
      lead <- if (is.null(dim(x))) length(x) else dim(x)[1L]
      # The rows come first; binary `pop_agd` holds the cohorts after them.
      if (lead >= n) sd[[f]] <- .loo_refit_take(x, c(keep, seq_len(lead)[-seq_len(n)]))
    }
    sd[[count]] <- length(keep)
    sd
  }
  if (length(agd) && survival) {
    cnt <- as.integer(sd$agd_count %||% rep(1L, sd$n_agd))
    rows <- if (is.null(map)) agd else map[agd]
    cnt <- cnt - tabulate(rows, nbins = length(cnt))
    sd$agd_count <- as.array(pmax(cnt, 0L))
    sd <- drop_rows(sd, "n_agd", which(cnt <= 0L))
  } else if (length(agd)) {
    p <- agd
    if (isTRUE(sd$G > 0L)) {
      g <- stats::na.omit(match(agd, sd$joint_row))
      if (length(g)) {
        sd$H[g, ] <- 0L
        sd$R[g, ] <- 0L
      }
      p <- stats::na.omit(match(agd, sd$ordinary_row))
    }
    sd <- drop_rows(sd, "n_agd_rows", as.integer(p))
  }
  sd <- drop_rows(sd, "n_ipd", pat)
  .loo_refit_compact_populations(sd)
}


#' Take populations without members out of the estimand fields
#' @noRd
.loo_refit_compact_populations <- function(sd) {
  if (is.null(sd$n_pop)) return(sd)
  used <- sort(unique(c(as.vector(sd$pop_ipd), as.vector(sd$pop_agd))))
  used <- used[used > 0L]
  if (length(used) == sd$n_pop || !length(used)) return(sd)
  if (length(sd$effect_pop)) {
    keep <- as.vector(sd$effect_pop) %in% used
    for (f in c("effect_mu", "effect_ref", "effect_pop")) {
      sd[[f]] <- as.array(as.integer(as.vector(sd[[f]])[keep]))
    }
    sd$n_effect <- sum(keep)
  }
  new <- match(seq_len(sd$n_pop), used)
  renumber <- function(x) {
    v <- as.vector(x)
    v[v > 0L] <- new[v[v > 0L]]
    as.array(as.integer(v))
  }
  sd$pop_ipd <- renumber(sd$pop_ipd)
  sd$pop_agd <- renumber(sd$pop_agd)
  if (length(sd$effect_pop)) sd$effect_pop <- renumber(sd$effect_pop)
  sd$n_pop <- length(used)
  sd
}


#' The installed program bound to the data without a unit
#'
#' Bound as moment matching binds the full data; a program that cannot be
#' bound to them is an error, which the caller reports as a unit that cannot
#' be refit.
#' @noRd
.loo_refit_model <- function(object, sd_cut) {
  f <- object
  f$stan_data <- sd_cut
  .loo_mm_model(f)
}


#' Check that the data without a unit remove exactly its terms
#'
#' At stored draws `u`, the full program's log density minus that of the
#' program without the unit must be the sum of the unit's terms plus one
#' constant (the normalizing terms Stan drops).
#' @param ll_unit The sum of the unit's pointwise terms at `u`.
#' @return The largest deviation from that constant, relative to the scale
#'   of the log density.
#' @noRd
.loo_refit_identity <- function(model, model_cut, u, ll_unit) {
  lp <- function(m) {
    apply(u, 1L, function(x) {
      rstan::log_prob(m$instance, x, adjust_transform = TRUE, gradient = FALSE)
    })
  }
  full <- lp(model)
  dev <- full - lp(model_cut) - ll_unit
  (max(dev) - min(dev)) / max(1, abs(full))
}


#' Starting points of the refit's chains
#'
#' All but one chain start at distinct draws of `x` (the unit's moved draws,
#' or the stored ones for a unit that was not moved); the last starts at a
#' dispersed point, `m + 2 (x_r - m)` for another draw `x_r` and the mean `m`
#' of `x`, pulled toward `m` until the program without the unit has a finite
#' log density there; if it has none even at the draw itself, an error, which
#' declines the unit by name.
#' @return A list of initial values, one per chain, on the constrained scale.
#' @noRd
.loo_refit_inits <- function(model_cut, x, chains, seed) {
  pick <- withr::with_seed(seed, sample.int(nrow(x), chains))
  m <- colMeans(x)
  lp <- function(v) {
    tryCatch(rstan::log_prob(model_cut$instance, v, adjust_transform = TRUE,
                             gradient = FALSE), error = function(e) -Inf)
  }
  far <- x[pick[chains], ]
  start <- NULL
  for (stretch in c(2, 1.5, 1.25, 1)) {
    if (is.finite(lp(m + stretch * (far - m)))) {
      start <- m + stretch * (far - m)
      break
    }
  }
  if (is.null(start)) {
    stop("no dispersed starting point has a finite log density without the unit",
         call. = FALSE)
  }
  starts <- c(lapply(pick[-chains], function(r) x[r, ]), list(start))
  names_par <- model_cut$sfi$param_names()
  names_par <- names_par[names_par != "lp__"]
  lapply(starts, function(v) {
    vals <- rstan::constrain_pars(model_cut$instance, v)
    vals[intersect(names_par, names(vals))]
  })
}


#' Sample the program without a unit
#'
#' rstan with the installed program, `adapt_delta` (the fit's unless given)
#' and the fit's `max_treedepth`, and the given starting points. The convergence summary is
#' the package's own (`.add_convergence_columns()`): rank-normalized split
#' Rhat and bulk and tail effective sizes over the chains, for every
#' parameter; and the divergent transitions and the transitions at the
#' largest tree depth.
#' @return A list: `draws` (the parameters, one column per flat name of the
#'   program), `chain_id`, `divergent`, `treedepth`, `rhat`, `ess_bulk`,
#'   `ess_tail` (the worst over the parameters) and `seconds`.
#' @noRd
.loo_refit_sample <- function(object, model_cut, sd_cut, inits, iter, seed,
                              adapt_delta = NULL) {
  args <- object$sampling_args %||% list()
  control <- list(adapt_delta = adapt_delta %||% args$adapt_delta %||% 0.8,
                  max_treedepth = args$max_treedepth %||% 10L)
  t0 <- proc.time()[["elapsed"]]
  sf <- suppressWarnings(suppressMessages(rstan::sampling(
    stanmodels[[model_cut$program]], data = sd_cut, chains = length(inits),
    iter = iter, warmup = iter %/% 2L, init = inits, seed = seed,
    refresh = 0, control = control, cores = 1L
  )))
  cols <- .loo_mm_column_names(model_cut$pars)
  draws <- as.matrix(sf)[, cols, drop = FALSE]
  chain_id <- rep(seq_along(inits), each = nrow(draws) %/% length(inits))
  conv <- .add_convergence_columns(data.frame(variable = cols),
                                   as.data.frame(draws), chain_id)
  sp <- rstan::get_sampler_params(sf, inc_warmup = FALSE)
  worst <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
  list(draws = draws, chain_id = chain_id, adapt_delta = control$adapt_delta,
       divergent = sum(vapply(sp, function(x) sum(x[, "divergent__"]), numeric(1))),
       treedepth = .count_treedepth_hits(sp, control$max_treedepth),
       rhat = worst(conv$Rhat, max), ess_bulk = worst(conv$n_eff, min),
       ess_tail = worst(conv$ess_tail, min),
       seconds = proc.time()[["elapsed"]] - t0)
}


#' The unit's log predictive density from the refit's draws
#'
#' With `ll_h` the unit's log likelihood at the refit's draws (the posterior
#' without the unit, `h`) and `ll_f` at the full posterior's draws (`f`,
#' proportional to `h L`), the target is `log m`, `m = E_h[L]`.
#'
#' The plain mean: `log mean exp(ll_h)`, with the Monte Carlo SE of the mean
#' of `L` from its relative efficiency over the chains, divided by the mean
#' (an SE on the log scale), the Pareto k of the largest values of `L`, and
#' the estimate of each chain. It is used when its SE is at most `tol`, its
#' k at most `k_max`, and no chain's estimate is further from the pooled one
#' than four times the SE of one chain. The caller sets `k_max` to loo's
#' threshold for the fit's draws, so a refitted unit, whose k is that of
#' the estimate it reports, is never counted among high k values.
#'
#' Otherwise the bridge (Meng and Wong 1996): `m` solves
#' `mean_h[s_f L / (s_f L + s_h m)] = mean_f[s_h m / (s_f L + s_h m)]`, the
#' optimal bridge of the two samples, with `s_f` and `s_h` the shares of
#' their effective sizes (draws times the relative efficiency of `L`). Its
#' SE is the relative mean squared error of Fruhwirth-Schnatter (2004), with
#' each sample's effective size from the relative efficiency, by chain, of
#' its own bridge terms at the converged estimate;
#' the overlap is the mean over both samples of `min(1, L / m)` under `h`
#' and `min(1, m / L)` under `f`, estimates of the shared mass of the two
#' posteriors; the effective size of each term is that effective size
#' times the squared mean over the mean square of its terms. It is
#' used when its SE is at most `bridge_tol`, both effective sizes are at
#' least 100, the larger Pareto k of its two sets of terms is at most
#' `k_max`, and its fixed-point iteration met its tolerance (a change of the
#' log estimate below 1e-12) within 1000 iterations; a last iterate of an
#' iteration that hit its cap is never accepted. Otherwise no estimate is
#' confirmed. Every sum is taken on the
#' log scale: where the refit samples a parameter from its prior, the unit's
#' log likelihood at its draws can be millions of nats below the full
#' posterior's.
#' @return A list: `elpd`, `mcse`, `method` (`"mean"`, `"bridge"` or `NA`),
#'   `reason` (why neither was used), `k` and `n_eff` of the estimate used
#'   (for the plain mean, the Pareto k of the largest values of `L` and the
#'   draws times the relative efficiency; for the bridge, the larger Pareto k
#'   of its two sets of terms and the smaller of their effective sizes), and
#'   the diagnostics of both, the bridge's convergence, iteration count and
#'   last change included.
#' @noRd
.loo_refit_estimate <- function(ll_h, chain_h, ll_f, chain_f, tol = 0.02,
                                bridge_tol = 0.05, k_max = 0.7) {
  lme <- function(x) .log_sum_exp(x) - log(length(x))
  # A likelihood that is zero at every draw of the posterior without the
  # unit. Every value of the full posterior has a positive likelihood, so
  # the predictive density is positive: these draws only miss its support,
  # and give neither an estimate nor an error.
  if (length(ll_h) && all(ll_h == -Inf)) {
    return(list(elpd = NA_real_, mcse = NA_real_, method = NA_character_,
                reason = paste0("its likelihood is zero at every draw of the ",
                                "posterior without it"), k = NA_real_, n_eff = NA_real_, mean = -Inf,
                mean_mcse = NA_real_, mean_k = NA_real_, chain_spread = NA_real_,
                bridge = NA_real_, bridge_mcse = NA_real_, bridge_k = NA_real_,
                bridge_converged = NA, bridge_iterations = NA_integer_,
                bridge_change = NA_real_, overlap = NA_real_,
                ess_refit = NA_real_, ess_full = NA_real_, all_zero = TRUE))
  }
  reff <- function(x, ch) {
    r <- loo::relative_eff(matrix(exp(x - max(x)), ncol = 1L), chain_id = ch)
    if (!is.finite(r)) 1 else r
  }
  w <- exp(ll_h - max(ll_h))
  r_h <- reff(ll_h, chain_h)
  plain <- lme(ll_h)
  mcse_plain <- sqrt(stats::var(w) / (length(w) * r_h)) / mean(w)
  k_plain <- suppressWarnings(loo::psis(ll_h, r_eff = r_h, cores = 1))$diagnostics$pareto_k
  by_chain <- vapply(split(ll_h, chain_h), lme, numeric(1))
  n_ch <- length(by_chain)
  spread <- max(abs(by_chain - plain))
  plain_ok <- isTRUE(is.finite(mcse_plain) && mcse_plain <= tol &&
                       is.finite(k_plain) && k_plain <= k_max &&
                       spread <= 4 * mcse_plain * sqrt(n_ch))

  # The bridge, on the log scale throughout: the log likelihood of the two
  # samples can be thousands of nats apart.
  lse2 <- function(a, b) {
    hi <- pmax(a, b)
    hi + log1p(exp(pmin(a, b) - hi))
  }
  n_h <- length(ll_h) * r_h
  n_f <- length(ll_f) * reff(ll_f, chain_f)
  lsf <- log(n_f / (n_f + n_h))
  lsh <- log(n_h / (n_f + n_h))
  lt_h <- function(lr) ll_h - lse2(lsf + ll_h, lsh + lr)
  lt_f <- function(lr) -lse2(lsf + ll_f, lsh + lr)
  lr <- plain
  converged <- FALSE
  change <- NA_real_
  iterations <- 0L
  for (it in seq_len(1000L)) {
    iterations <- it
    lr_new <- lme(lt_h(lr)) - lme(lt_f(lr))
    if (!is.finite(lr_new)) {
      lr <- NA_real_
      break
    }
    change <- lr_new - lr
    lr <- lr_new
    if (abs(change) < 1e-12) {
      converged <- TRUE
      break
    }
  }
  rel <- function(lt) {
    t <- exp(lt - max(lt))
    list(rmse = stats::var(t) / mean(t)^2, ess = mean(t)^2 / mean(t^2))
  }
  if (is.finite(lr)) {
    # The SE and effective sizes of the bridge's terms rest on the terms'
    # own serial correlation by chain, not on that of L: the bounded terms
    # and L can be correlated very differently. The shares above only
    # weight the two samples; any shares give a consistent bridge.
    lth <- lt_h(lr)
    ltf <- lt_f(lr)
    m_h <- length(ll_h) * reff(lth, chain_h)
    m_f <- length(ll_f) * reff(ltf, chain_f)
    th <- rel(lth)
    tf <- rel(ltf)
    mcse_bridge <- sqrt(th$rmse / m_h + tf$rmse / m_f)
    ess_h <- m_h * th$ess
    ess_f <- m_f * tf$ess
    overlap <- mean(c(mean(pmin(1, exp(ll_h - lr))), mean(pmin(1, exp(lr - ll_f)))))
    # The Pareto k of the larger terms of each side, the bridge's
    # counterpart of the k of the weights.
    k_bridge <- max(vapply(list(lt_h(lr), lt_f(lr)), function(lt) {
      suppressWarnings(loo::psis(lt - max(lt), r_eff = 1, cores = 1))$diagnostics$pareto_k
    }, numeric(1)))
  } else {
    mcse_bridge <- ess_h <- ess_f <- overlap <- k_bridge <- NA_real_
  }
  bridge <- lr
  bridge_ok <- isTRUE(converged && is.finite(bridge) && is.finite(mcse_bridge) &&
                        mcse_bridge <= bridge_tol && min(ess_h, ess_f) >= 100 &&
                        is.finite(k_bridge) && k_bridge <= k_max)

  method <- if (plain_ok) "mean" else if (bridge_ok) "bridge" else NA_character_
  reason <- if (!is.na(method)) "" else if (!converged && is.finite(lr)) {
    sprintf(paste0(
      "the plain mean is too uncertain (SE %s, k %s, chains %s apart) and ",
      "the bridge did not converge (its last step moved it by %s after %d ",
      "iterations)"
    ), format(signif(mcse_plain, 2)), format(signif(k_plain, 2)),
    format(signif(spread, 2)), format(signif(change, 2)), iterations)
  } else {
    sprintf(paste0(
      "the plain mean (SE %s, k %s, chains %s apart) and the bridge (SE %s, ",
      "overlap %s) are both too uncertain"
    ), format(signif(mcse_plain, 2)), format(signif(k_plain, 2)),
    format(signif(spread, 2)), format(signif(mcse_bridge, 2)),
    format(signif(overlap, 2)))
  }
  list(elpd = switch(method %||% "none", mean = plain, bridge = bridge, NA_real_),
       mcse = switch(method %||% "none", mean = mcse_plain, bridge = mcse_bridge,
                     NA_real_),
       method = method, reason = reason,
       k = switch(method %||% "none", mean = k_plain, bridge = k_bridge, NA_real_),
       n_eff = switch(method %||% "none", mean = length(ll_h) * r_h,
                      bridge = min(ess_h, ess_f), NA_real_),
       mean = plain, mean_mcse = mcse_plain, mean_k = k_plain,
       chain_spread = spread, bridge = bridge, bridge_mcse = mcse_bridge,
       bridge_k = k_bridge, bridge_converged = converged,
       bridge_iterations = iterations, bridge_change = change,
       overlap = overlap, ess_refit = ess_h, ess_full = ess_f, all_zero = FALSE)
}


#' Refit the chosen units without their data
#'
#' For each unit: the data without it (`.loo_refit_cut()`), checked at
#' stored draws (`.loo_refit_identity()`); chains started from its moved
#' draws and one dispersed point (`.loo_refit_inits()`); the sampler's
#' convergence (no divergent transition and no transition at the largest
#' tree depth, every Rhat at most 1.01, bulk and tail effective sizes of
#' at least 400); then the estimate (`.loo_refit_estimate()`). A unit that
#' passes every check gets its estimate and Monte Carlo SE in the pointwise
#' table and status `"refitted"`; any other keeps its matched estimate and
#' status, and the reason is recorded.
#' @param out The matched `psis_loo` object, with `moment_match`.
#' @param engine The engine of `.loo_mm_stan_engine()`, with `ll` the terms
#'   the units were matched on and `model` the full program.
#' @param groups The units' pointwise columns, from `.log_lik_units()`.
#' @param maps The final map of each matched unit, by unit index.
#' @param which The units to refit.
#' @param integrated Whether each unit is a study scored on its integrated
#'   term.
#' @return `out` with the refitted units, and an element `refit`, one row
#'   per unit tried.
#' @noRd
.loo_refit_units <- function(object, out, engine, groups, maps, which,
                             integrated, settings, labels) {
  chains <- settings$refit_chains %||% 4L
  iter <- settings$refit_iter %||% 2000L
  seed <- settings$refit_seed %||% sample.int(.Machine$integer.max, 1L)
  model <- engine$model
  upars <- engine$unconstrain(engine$draws)
  check_rows <- unique(round(seq(1, nrow(upars), length.out = 20L)))
  ll_cond <- engine$ll_conditional %||% engine$ll
  rows <- vector("list", length(which))
  pw <- out$pointwise
  mm <- out$moment_match
  for (j in seq_along(which)) {
    i <- which[j]
    g <- groups[[i]]
    row <- list(unit = i, label = labels[i], result = "refitted", method = NA_character_,
                elpd = NA_real_, mcse = NA_real_, k = NA_real_, n_eff = NA_real_,
                matched_elpd = pw[i, "elpd_loo"],
                matched_k = out$diagnostics$pareto_k[i],
                chains = chains, draws = NA_integer_, divergent = NA_real_,
                treedepth = NA_real_, rhat = NA_real_, ess_bulk = NA_real_,
                ess_tail = NA_real_, mean = NA_real_, mean_mcse = NA_real_,
                mean_k = NA_real_, chain_spread = NA_real_, bridge = NA_real_,
                bridge_mcse = NA_real_, bridge_k = NA_real_,
                bridge_converged = NA, bridge_iterations = NA_integer_,
                bridge_change = NA_real_, all_zero = NA, overlap = NA_real_,
                ess_refit = NA_real_,
                ess_full = NA_real_, identity = NA_real_, seconds = NA_real_)
    fail <- function(why) {
      row$result <- paste("not refitted:", why)
      row
    }
    row <- tryCatch({
      sd_cut <- .loo_refit_cut(object, g)
      model_cut <- tryCatch(.loo_refit_model(object, sd_cut), error = function(e) e)
      if (inherits(model_cut, "error")) {
        fail(paste("the program cannot be bound to the data without it:",
                   conditionMessage(model_cut)))
      } else {
        u_chk <- upars[check_rows, , drop = FALSE]
        row$identity <- .loo_refit_identity(
          model, model_cut, u_chk, rowSums(ll_cond[check_rows, g, drop = FALSE])
        )
        if (!is.finite(row$identity) || row$identity > 1e-8) {
          fail("the data without it do not remove exactly its terms")
        } else {
          x <- if (!is.null(maps[[as.character(i)]])) {
            .loo_mm_affine(upars, maps[[as.character(i)]])
          } else {
            upars
          }
          inits <- .loo_refit_inits(model_cut, x, chains, seed + i)
          s <- .loo_refit_sample(object, model_cut, sd_cut, inits, iter, seed + i,
                                 adapt_delta = settings[["refit_adapt_delta"]])
          row[c("draws", "divergent", "treedepth", "rhat", "ess_bulk", "ess_tail",
                "seconds")] <- list(nrow(s$draws), s$divergent, s$treedepth, s$rhat,
                                    s$ess_bulk, s$ess_tail, s$seconds)
          converged <- isTRUE(s$divergent == 0 && s$treedepth == 0 &&
                                s$rhat <= 1.01 && s$ess_bulk >= 400 &&
                                s$ess_tail >= 400)
          if (!converged) {
            fail(sprintf(paste0(
              "its chains did not pass the convergence checks (divergent %d, ",
              "at the largest tree depth %d, largest Rhat %s, smallest bulk and ",
              "tail effective sizes %s and %s)%s"
            ), as.integer(s$divergent), as.integer(s$treedepth),
            # Rounded up, so an Rhat just above 1.01 does not print as 1.01.
            format(ceiling(1000 * s$rhat) / 1000), format(round(s$ess_bulk)),
            format(round(s$ess_tail)),
            if (isTRUE(s$divergent > 0)) sprintf(paste0(
              "; with divergent transitions, raise moment_match$refit_adapt_delta ",
              "(it was %s) and refit"
            ), format(s$adapt_delta %||% NA)) else ""))
          } else {
            u_h <- .loo_mm_unconstrain(model, s$draws)
            ll_h <- if (integrated) {
              .study_integrated(model, object, u_h)[, i]
            } else {
              rowSums(.loo_mm_log_lik(model, object, u_h)[, g, drop = FALSE])
            }
            ll_f <- if (integrated) engine$ll[, i] else
              rowSums(engine$ll[, g, drop = FALSE])
            # The k the estimate is read with is held to loo's threshold for
            # the fit's draws, so a refitted unit never counts among high k.
            e <- .loo_refit_estimate(ll_h, s$chain_id, ll_f, engine$chain_id,
                                     k_max = min(1 - 1 / log10(nrow(upars)), 0.7))
            keys <- c("method", "elpd", "mcse", "k", "mean", "mean_mcse",
                      "mean_k", "chain_spread", "bridge", "bridge_mcse",
                      "bridge_k", "bridge_converged", "bridge_iterations",
                      "bridge_change", "all_zero", "overlap", "ess_refit",
                      "ess_full")
            row[keys] <- e[keys]
            row$n_eff <- e$n_eff
            if (is.na(e$method)) fail(e$reason) else row
          }
        }
      }
    }, error = function(e) fail(conditionMessage(e)))
    rows[[j]] <- as.data.frame(row, stringsAsFactors = FALSE)
    if (identical(row$result, "refitted")) {
      lpd <- pw[i, "elpd_loo"] + pw[i, "p_loo"]
      pw[i, "elpd_loo"] <- row$elpd
      pw[i, "p_loo"] <- lpd - row$elpd
      pw[i, "looic"] <- -2 * row$elpd
      pw[i, "mcse_elpd_loo"] <- row$mcse
      # The k and effective size of the refit's estimate replace matching's,
      # which stay in moment_match and in the row's matched_k.
      out$diagnostics$pareto_k[i] <- row$k
      out$diagnostics$n_eff[i] <- row$n_eff
      if ("influence_pareto_k" %in% colnames(pw)) pw[i, "influence_pareto_k"] <- row$k
      mm$status[mm$unit == i] <- "refitted"
    }
  }
  out$pointwise <- pw
  out$moment_match <- mm
  out <- .loo_mm_totals(out)
  out$refit <- do.call(rbind, rows)
  out
}


#' The units a refit setting chooses
#'
#' `"none"`, `"flagged"` (the matched units whose status is not
#' `"matched"`), or unit numbers.
#' @noRd
.loo_refit_which <- function(refit, mm) {
  if (is.null(refit) || identical(refit, "none")) return(integer(0))
  if (identical(refit, "flagged")) return(mm$unit[mm$status != "matched"])
  as.integer(refit)
}
