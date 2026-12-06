# Maximum likelihood for one arm's survival model, for the frequentist
# benchmarks.
#
# flexsurv::flexsurvreg() fits the parametric distributions to right-censored
# data, to delayed entry, or to interval censoring, but not to delayed entry
# together with left or interval censoring, and it has no M-spline or
# piecewise-exponential baseline. mlumr() takes all of those, so the
# benchmarks need a likelihood that does too. It is written once here, over a
# baseline model that says what the log hazard is and how much cumulative
# hazard lies between two times.

#' The parametric survival distributions, in flexsurv's parameterization
#'
#' The parameters are optimized on flexsurv's transformed scale, with the
#' covariates on its location parameter, so a fit is the one
#' `flexsurv::flexsurvreg()` reports wherever that function can fit the data.
#' @param dist_fs A flexsurv distribution name from [.stc_flexsurv_dist()].
#' @return A baseline model for [.surv_ml_fit()].
#' @noRd
.surv_model_parametric <- function(dist_fs) {
  def <- flexsurv::flexsurv.dists[[dist_fs]]
  hazard <- getExportedValue("flexsurv", paste0("h", dist_fs))
  cumhaz <- getExportedValue("flexsurv", paste0("H", dist_fs))
  hazard_takes_log <- "log" %in% names(formals(hazard))
  location <- match(def$location, def$pars)
  natural <- function(base, lp) {
    stats::setNames(lapply(seq_along(def$pars), function(j) {
      def$inv.transforms[[j]](base[j] + if (j == location) lp else 0)
    }), def$pars)
  }
  list(
    n_base = length(def$pars),
    # The parameter a constant added to the linear predictor moves.
    lp_base = location,
    kinks = numeric(0),
    hazard = function(times) {
      list(logh = function(base, lp) {
        args <- c(list(times), natural(base, lp))
        # On the log scale where flexsurv has it: a hazard can underflow.
        if (hazard_takes_log) {
          do.call(hazard, c(args, list(log = TRUE)))
        } else {
          log(do.call(hazard, args))
        }
      })
    },
    # The difference of two cumulative hazards, which loses digits where
    # both are large and close: a short interval far into the tail. Working
    # from the log distribution function, as the Stan programs do, would
    # keep them.
    between = function(from, to) {
      list(H = function(base, lp) {
        pars <- natural(base, lp)
        do.call(cumhaz, c(list(to), pars)) -
          do.call(cumhaz, c(list(from), pars))
      })
    },
    # flexsurvreg() on the nearest data it can fit: a left- or
    # interval-censored time becomes an event at the middle of its interval.
    # Without that fit, the fit with no covariates and no covariate effects.
    init = function(obs, X) {
      inside <- obs$.status >= 2L
      lower <- ifelse(obs$.status == 3L, obs$.start_time, obs$.delay_time)
      # Names of this function's own, so no covariate name can collide.
      dat <- data.frame(
        t0 = obs$.delay_time,
        t1 = ifelse(inside, (lower + obs$.time) / 2, obs$.time),
        ev = as.integer(obs$.status >= 1L)
      )
      terms <- "1"
      if (ncol(X) > 0L) {
        covariates <- paste0("x", seq_len(ncol(X)))
        dat[covariates] <- X
        terms <- c(terms, covariates)
      }
      response <- if (any(dat$t0 > 0)) {
        "survival::Surv(t0, t1, ev)"
      } else {
        "survival::Surv(t1, ev)"
      }
      estimates <- function(terms) {
        form <- stats::as.formula(paste(response, "~",
                                        paste(terms, collapse = " + ")))
        unname(suppressWarnings(
          flexsurv::flexsurvreg(form, data = dat, dist = dist_fs)
        )$res.t[, "est"])
      }
      tryCatch(estimates(terms),
               error = function(e) c(estimates("1"), numeric(ncol(X))))
    },
    natural_base = function(base) unlist(natural(base, 0))
  )
}

#' An M-spline or piecewise-exponential baseline hazard
#'
#' The baseline of `distribution = "mspline"` (degree 3) and `"pexp"`
#' (degree 0) in [mlumr()]: the hazard is `exp(x' beta)` times a nonnegative
#' combination of the basis functions, with the coefficients optimized on
#' the log scale.
#'
#' With `smoothing_sd` the fit carries the random-walk smoothing of the
#' Bayesian model as a penalty: the steps of the log coefficients away from
#' those of a constant hazard are normal with standard deviation
#' `smoothing_sd` times the knot-spacing weights of [.rw1_prior_weights()].
#' The level is free. The optimizer then works in the level and the
#' standardized steps, as the Stan program samples them, which keeps the
#' problem well conditioned however small `smoothing_sd` is. Without it the
#' fit is the unpenalized one of the same basis, in which a coefficient may
#' go to zero.
#' @param spec A basis from [.build_mspline_basis()].
#' @param smoothing_sd The smoothing standard deviation, or `NULL` for none.
#' @return A baseline model for [.surv_ml_fit()].
#' @noRd
.surv_model_spline <- function(spec, smoothing_sd = NULL) {
  n_coef <- spec$n_scoef
  # Log coefficients of a constant hazard, up to their level.
  constant <- c(0, .mspline_constant_hazard(spec))
  smoothed <- !is.null(smoothing_sd) && n_coef > 1L
  # The log coefficients are `offset + map %*% par`: the parameters
  # themselves, or the constant hazard moved by a level and by the running
  # sum of the weighted steps.
  offset <- numeric(n_coef)
  map <- diag(n_coef)
  if (smoothed) {
    running <- outer(seq_len(n_coef), seq_len(n_coef - 1L), `>`) * 1
    offset <- constant
    map <- cbind(1, smoothing_sd *
                   sweep(running, 2L, .rw1_prior_weights(spec), `*`))
  }
  list(
    n_base = n_coef,
    offset = offset,
    map = map,
    smoothing_sd = if (smoothed) smoothing_sd,
    # A constant added to the linear predictor moves every log coefficient.
    lp_base = seq_len(spec$n_scoef),
    # The hazard, or one of its derivatives, jumps at an internal knot.
    kinks = c(spec$internal, spec$boundary[2]),
    spec = spec,
    # The cumulative hazard is exp(lp) times a function of time alone.
    proportional = TRUE,
    hazard = function(times) {
      basis <- .eval_basis(spec, times)
      list(
        logh = function(base, lp) {
          top <- max(base)
          top + log(drop(basis %*% exp(base - top))) + lp
        },
        basis = basis
      )
    },
    # Rows of the integrated basis are differenced before the coefficients
    # multiply them, as the Stan program does, so a short interval late in
    # follow-up keeps its digits.
    between = function(from, to) {
      increment <- pmax(
        .eval_basis(spec, to, integral = TRUE) -
          .eval_basis(spec, from, integral = TRUE), 0
      )
      list(
        H = function(base, lp) exp(lp) * drop(increment %*% exp(base)),
        increment = increment
      )
    },
    # A constant hazard at the crude event rate.
    init = function(obs, X) {
      rate <- max(sum(obs$.status >= 1L), 0.5) /
        sum(obs$.time - obs$.delay_time)
      at_middle <- drop(.eval_basis(spec, mean(spec$boundary)) %*%
                          exp(constant))
      level <- log(rate / at_middle)
      c(if (smoothed) c(level, numeric(n_coef - 1L)) else constant + level,
        numeric(ncol(X)))
    }
  )
}

#' Require time survived without the event in each arm
#'
#' An event pulls the fitted hazard up and time survived without one pulls
#' it down. Where every time in an arm is left-censored, each patient is
#' known to have had the event before some time and none to have survived
#' any stretch, so the likelihood rises without end as the hazard grows. An
#' arm without events is the other half, refused by its callers.
#' @param arms A named list of arm data frames, as [.surv_ml_fit()] takes.
#' @noRd
.surv_require_time_survived <- function(arms) {
  for (arm in names(arms)) {
    obs <- arms[[arm]]
    until <- ifelse(obs$.status == 2L, obs$.delay_time,
                    ifelse(obs$.status == 3L, obs$.start_time, obs$.time))
    if (!any(until > obs$.delay_time)) {
      stop("Every time in the ", arm, " arm is left-censored: each patient ",
           "is known to have had the event before a time and none to have ",
           "survived any stretch of time, so nothing bounds the hazard from ",
           "above and the likelihood has no maximum. Use mlumr(), whose ",
           "prior makes the posterior proper.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' `w / (exp(w) - 1)`, with its limits
#'
#' The derivative of `log(1 - exp(-w))` in the logarithm of `w`: one at zero
#' and zero at infinity.
#' @noRd
.surv_interval_weight <- function(w) {
  out <- w / expm1(w)
  out[w < 1e-8] <- 1
  out[!is.finite(w) | w > 700] <- 0
  out
}

#' What a likelihood fit needs of the data and of the baseline's basis
#'
#' The standardized covariates and each patient's stretches of time, with the
#' baseline evaluated over them. None of it depends on the smoothing, so the
#' choice of smoothing builds it once for all of its fits.
#' @inheritParams .surv_ml_fit
#' @noRd
.surv_ml_data <- function(obs, X, model) {
  center <- colMeans(X)
  spread <- vapply(seq_len(ncol(X)), function(j) stats::sd(X[, j]),
                   numeric(1))
  spread[!is.finite(spread) | spread == 0] <- 1
  event <- obs$.status == 1L
  inside <- obs$.status >= 2L
  certain_to <- obs$.time
  certain_to[obs$.status == 2L] <- obs$.delay_time[obs$.status == 2L]
  certain_to[obs$.status == 3L] <- obs$.start_time[obs$.status == 3L]
  list(
    center = center, spread = spread,
    Z = sweep(sweep(X, 2L, center), 2L, spread, `/`),
    event = event, inside = inside,
    at_event = model$hazard(obs$.time[event]),
    certain = model$between(obs$.delay_time, certain_to),
    interval = model$between(certain_to[inside], obs$.time[inside])
  )
}

#' Fit one arm's survival model by maximum likelihood
#'
#' The likelihood of [mlumr()]'s survival models: an event contributes its
#' density, a right-censored time its survival, a left- or interval-censored
#' time the probability of its interval, and every patient is conditioned on
#' surviving to the entry time. A left-censored time under delayed entry lies
#' between the entry time and the recorded time. Each patient has a stretch
#' of time survived for certain (entry to the event or censoring time, or to
#' the start of the interval) and, if the event is known to an interval, the
#' stretch it happened in; the likelihood is written in the cumulative hazard
#' over those two stretches.
#'
#' The covariates are centered and scaled for the optimizer and the estimates
#' returned on their own scale, so neither the origin nor the unit of a
#' covariate changes the fit.
#' @param obs A data frame with `.time`, `.start_time`, `.delay_time` and
#'   `.status` (0 right-censored, 1 event, 2 left-censored, 3
#'   interval-censored).
#' @param X The covariate matrix, without an intercept; it may have no
#'   columns.
#' @param model A baseline model from [.surv_model_parametric()] or
#'   [.surv_model_spline()].
#' @param prepared The data and baseline as [.surv_ml_data()] prepares them,
#'   for the same `obs`, `X` and basis.
#' @return A list of the estimates on the scale of `X` (`base`, `beta`), the
#'   log likelihood there and the `penalty` a smoothed spline subtracted from
#'   it, the optimizer's convergence code, the model, and what
#'   [.surv_ml_covariance()] needs: the optimizer's own parameters `par` with
#'   their objective, gradient and, for a spline, `hessian`, and
#'   `to_original`, the matrix that takes them to `c(base, beta)`.
#' @noRd
.surv_ml_fit <- function(obs, X, model,
                         prepared = .surv_ml_data(obs, X, model)) {
  n <- nrow(obs)
  n_base <- model$n_base
  n_beta <- ncol(X)
  center <- prepared$center
  spread <- prepared$spread
  Z <- prepared$Z
  event <- prepared$event
  inside <- prepared$inside
  at_event <- prepared$at_event
  certain <- prepared$certain
  interval <- prepared$interval

  # A spline's log coefficients are a linear map of its parameters.
  to_base <- function(theta) {
    own <- theta[seq_len(n_base)]
    if (is.null(model$map)) own else model$offset + drop(model$map %*% own)
  }
  parts <- function(theta) {
    base <- to_base(theta)
    lp <- if (n_beta > 0L) {
      drop(Z %*% theta[n_base + seq_len(n_beta)])
    } else {
      numeric(n)
    }
    list(base = base, lp = lp, H_certain = certain$H(base, lp),
         H_interval = if (any(inside)) interval$H(base, lp[inside]))
  }
  loglik <- function(theta) {
    p <- parts(theta)
    ll <- -p$H_certain
    if (any(event)) {
      ll[event] <- ll[event] + at_event$logh(p$base, p$lp[event])
    }
    if (any(inside)) {
      w <- p$H_interval
      ll[inside] <- ll[inside] +
        ifelse(w > log(2), log1p(-exp(-w)), log(-expm1(-w)))
    }
    sum(ll)
  }
  # The smoothing of a spline baseline: its standardized steps are standard
  # normal. The level, the first parameter, is free.
  smoothed <- !is.null(model$smoothing_sd)
  steps <- function(theta) {
    if (smoothed) c(0, theta[2:n_base]) else numeric(n_base)
  }
  penalty <- function(theta) sum(steps(theta)^2) / 2
  # The optimizers need a finite value where the likelihood is undefined.
  undefined <- .Machine$double.xmax^0.5
  negloglik <- function(theta) {
    total <- loglik(theta) - penalty(theta)
    if (is.finite(total)) -total else undefined
  }
  # For a spline baseline. A coefficient's derivative is its share of each
  # hazard, which stays finite where the hazard itself overflows.
  gradient <- function(theta) {
    p <- parts(theta)
    weight <- exp(p$base - max(p$base))
    # The column sums of each row's shares, the row scaled by `by`, as two
    # products with the basis rather than a matrix of shares.
    shares <- function(rows, by) {
      weight * drop(crossprod(rows, by / drop(rows %*% weight)))
    }
    d_base <- -exp(p$base) * drop(crossprod(certain$increment, exp(p$lp)))
    d_lp <- event - p$H_certain
    if (any(inside)) {
      interval_weight <- .surv_interval_weight(p$H_interval)
      d_base <- d_base + shares(interval$increment, interval_weight)
      d_lp[inside] <- d_lp[inside] + interval_weight
    }
    if (any(event)) d_base <- d_base + shares(at_event$basis, 1)
    d_own <- drop(crossprod(model$map, d_base)) - steps(theta)
    out <- -unname(c(d_own, drop(crossprod(Z, d_lp))))
    # Reached only where the likelihood is undefined, and the optimizer
    # stops on a gradient that is not finite.
    if (all(is.finite(out))) out else numeric(length(out))
  }
  # The second derivatives of `negloglik` for a spline baseline, which the
  # choice of smoothing needs at every fit; differencing the gradient costs
  # two gradients per parameter. The log of a row's hazard curves in the log
  # coefficients as the variance of its shares, and the log probability of
  # an interval curves in the log of its cumulative hazard `w` as `w` times
  # the derivative of the interval weight.
  hessian <- function(theta) {
    p <- parts(theta)
    weight <- exp(p$base - max(p$base))
    shares <- function(rows) {
      weighted <- rows * rep(weight, each = nrow(rows))
      weighted / rowSums(weighted)
    }
    # Each certain stretch: the cumulative hazard is linear in the
    # coefficients, and exp(lp) times it.
    at_risk <- certain$increment * rep(exp(p$base), each = n) * exp(p$lp)
    h_bb <- -diag(colSums(at_risk), n_base)
    h_bl <- -at_risk
    h_ll <- -p$H_certain
    if (any(event)) {
      s <- shares(at_event$basis)
      h_bb <- h_bb + diag(colSums(s), n_base) - crossprod(s)
    }
    if (any(inside)) {
      s <- shares(interval$increment)
      w <- p$H_interval
      g <- .surv_interval_weight(w)
      # With the interval weight g = w / (exp(w) - 1), the curvature is
      # w g'(w) = g (1 - g - w). Near zero `1 - g` loses digits, and the
      # series -w / 2 + w^2 / 6 holds them; for large w it goes to zero with
      # g, which is zero there even where w is infinite.
      curve <- ifelse(w < 1e-4, -w / 2 + w^2 / 6, g * (1 - g - w))
      curve[g == 0] <- 0
      h_bb <- h_bb + diag(colSums(g * s), n_base) +
        crossprod(s, (curve - g) * s)
      h_bl[inside, ] <- h_bl[inside, ] + curve * s
      h_ll[inside] <- h_ll[inside] + curve
    }
    h_oo <- crossprod(model$map, h_bb %*% model$map) -
      diag(steps(rep(1, n_base)), n_base)
    h_og <- crossprod(model$map, crossprod(h_bl, Z))
    h_gg <- crossprod(Z, h_ll * Z)
    -unname(rbind(cbind(h_oo, h_og), cbind(t(h_og), h_gg)))
  }

  start <- model$init(obs, Z)
  is_spline <- !is.null(certain$increment)
  lower <- rep(-Inf, n_base + n_beta)
  opt <- tryCatch(
    if (smoothed) {
      # The penalty keeps every coefficient finite, so there are no bounds.
      # With little smoothing a standardized step is a small number; the
      # optimizer then takes its steps on the scale of the log coefficients.
      unit <- rep(1, n_base + n_beta)
      unit[2:n_base] <- 1 / max(model$smoothing_sd, 1)
      stats::optim(start, negloglik, gradient, method = "BFGS",
                   control = list(maxit = 2000L, reltol = 1e-12,
                                  parscale = unit))
    } else if (is_spline) {
      # Without smoothing, a coefficient with no events under its basis
      # function goes to zero; the bound keeps its logarithm finite.
      lower[seq_len(n_base)] <- start[seq_len(n_base)] - 30
      stats::optim(start, negloglik, gradient, method = "L-BFGS-B",
                   lower = lower,
                   control = list(maxit = 2000L, factr = 1e4))
    } else {
      stats::optim(start, negloglik, method = "BFGS",
                   control = list(maxit = 1000L, reltol = 1e-12))
    },
    error = function(e) list(par = start, convergence = 99L)
  )
  par <- opt$par
  base <- to_base(par)
  beta <- par[n_base + seq_len(n_beta)] / spread
  base[model$lp_base] <- base[model$lp_base] - sum(center * beta)
  to_original <- diag(n_base + n_beta)
  if (!is.null(model$map)) {
    to_original[seq_len(n_base), seq_len(n_base)] <- model$map
  }
  if (n_beta > 0L) {
    columns <- n_base + seq_len(n_beta)
    to_original[cbind(columns, columns)] <- 1 / spread
    to_original[model$lp_base, columns] <- rep(-center / spread,
                                               each = length(model$lp_base))
  }
  # A coefficient that accounts for no events in any stretch of time at risk
  # is estimated as zero, wherever above its bound the optimizer left it.
  at_zero <- rep(FALSE, n_base + n_beta)
  if (is_spline && !smoothed) {
    p <- parts(par)
    expected <- exp(p$base) * (
      drop(crossprod(certain$increment, exp(p$lp))) +
        drop(crossprod(interval$increment, exp(p$lp[inside])))
    )
    at_zero[seq_len(n_base)] <- expected < 1e-8
  }
  list(base = base, beta = beta, par = par, loglik = loglik(par),
       penalty = penalty(par), convergence = opt$convergence,
       at_bound = at_zero,
       negloglik = negloglik, gradient = if (is_spline) gradient,
       hessian = if (is_spline) hessian,
       to_original = to_original, time_scale = max(obs$.time),
       model = model)
}

#' Require a likelihood fit that converged
#'
#' The counterpart of [.validate_flexsurv_fit()], whose check of the
#' curvature is [.surv_ml_covariance()].
#' @noRd
.validate_surv_ml_fit <- function(fit, arm) {
  if (!identical(as.integer(fit$convergence), 0L)) {
    stop("The survival fit for the ", arm, " arm did not converge ",
         "(optimizer code ", as.integer(fit$convergence), ").", call. = FALSE)
  }
  if (!is.finite(fit$loglik) || any(!is.finite(fit$par))) {
    stop("The survival fit for the ", arm, " arm returned non-finite ",
         "parameter estimates.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Choose the smoothing standard deviation of a spline baseline
#'
#' The Bayesian model gives the smoothing standard deviation a prior and
#' integrates over it. Here it is the value its posterior is largest at,
#' with the coefficients integrated out by Laplace's approximation and the
#' prior the default of [mlumr()], a half-normal(0, 1): the penalized
#' likelihood at its maximum, less half the log determinant of the penalized
#' information, in the level and the standardized steps the fit is made in.
#' Small values give the constant hazard and large ones the unpenalized fit.
#' @inheritParams .surv_ml_fit
#' @param spec A basis from [.build_mspline_basis()].
#' @return The standard deviation, or `NULL` for a basis of one coefficient,
#'   which has no steps to smooth.
#' @noRd
.surv_smoothing_sd <- function(obs, X, spec) {
  if (spec$n_scoef < 2L) return(NULL)
  # A finite number where there is no fit, for the one-dimensional search.
  no_fit <- -.Machine$double.xmax^0.5
  prepared <- .surv_ml_data(obs, X, .surv_model_spline(spec))
  log_posterior <- function(log_sd) {
    fit <- .surv_ml_fit(obs, X, .surv_model_spline(spec, exp(log_sd)),
                        prepared)
    if (!identical(as.integer(fit$convergence), 0L) ||
          !is.finite(fit$loglik)) {
      return(no_fit)
    }
    information <- fit$hessian(fit$par)
    root <- tryCatch(chol((information + t(information)) / 2),
                     error = function(e) NULL)
    if (is.null(root)) return(no_fit)
    fit$loglik - fit$penalty - sum(log(diag(root))) - exp(2 * log_sd) / 2
  }
  grid <- log(10^seq(-2, 1, by = 0.5))
  on_grid <- vapply(grid, log_posterior, numeric(1))
  best <- which.max(on_grid)
  if (on_grid[best] <= no_fit) {
    stop("The smoothed spline baseline could not be fitted at any smoothing ",
         "standard deviation: the likelihood has no maximum, or a covariate ",
         "is constant or repeats another.", call. = FALSE)
  }
  refined <- stats::optimize(
    log_posterior,
    interval = grid[c(max(best - 1L, 1L), min(best + 1L, length(grid)))],
    maximum = TRUE, tol = 0.01
  )
  exp(if (refined$objective >= on_grid[best]) refined$maximum else grid[best])
}

#' Covariance matrix of a likelihood fit, required to exist
#'
#' From the observed information, for `c(base, beta)` on the scale of the
#' covariates, with the curvature of the penalty added for a smoothed
#' spline. A spline coefficient estimated as zero is a maximum of the
#' unpenalized likelihood, so the curvature is taken in the others; its rows
#' are `NA`.
#' @noRd
.surv_ml_covariance <- function(fit, arm) {
  free <- !fit$at_bound
  hessian <- if (is.null(fit$hessian)) {
    stats::optimHess(fit$par, fit$negloglik, fit$gradient)
  } else {
    fit$hessian(fit$par)
  }
  hessian <- (hessian + t(hessian))[free, free, drop = FALSE] / 2
  ev <- tryCatch(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  # Singular to working precision is not positive definite.
  if (anyNA(ev) || min(ev) <= max(ev) * 1e-12) {
    stop("The survival fit for the ", arm, " arm has no positive definite ",
         "information matrix, so the optimizer did not stop at a maximum ",
         "or a parameter is not identified.", call. = FALSE)
  }
  take <- fit$to_original[, free, drop = FALSE]
  covariance <- take %*% solve(hessian) %*% t(take)
  covariance[!free, ] <- NA_real_
  covariance[, !free] <- NA_real_
  covariance
}

#' Restricted mean survival and cumulative hazard of a fitted arm
#'
#' The survival function is averaged over the rows of `X_new` (one row with
#' no covariates), and its integral up to the horizon is taken piece by
#' piece: between the points where the baseline is not smooth, and over
#' stretches that widen geometrically from the scale of the data, so that
#' the quadrature finds the curve however far the horizon is.
#' @param fit A fit from [.surv_ml_fit()].
#' @param X_new Covariate matrix to standardize over.
#' @param horizon The restriction time.
#' @return A list of `rmst` and `cumhaz`, the latter at the horizon.
#' @noRd
.surv_ml_standardize <- function(fit, X_new, horizon) {
  lp <- if (length(fit$beta) > 0L) drop(X_new %*% fit$beta) else 0
  n_x <- length(lp)
  log_surv <- function(times) {
    n_t <- length(times)
    H <- if (isTRUE(fit$model$proportional)) {
      baseline <- fit$model$between(numeric(n_t), times)$H(fit$base, 0)
      outer(exp(lp), baseline)
    } else {
      each <- fit$model$between(numeric(n_x * n_t), rep(times, each = n_x))
      matrix(each$H(fit$base, rep(lp, times = n_t)), nrow = n_x)
    }
    apply(-H, 2L, .weighted_log_mean_exp)
  }
  reach <- ceiling(log(horizon / fit$time_scale, base = 4))
  breaks <- c(fit$model$kinks, fit$time_scale * 4^(-3:max(reach, 0)))
  breaks <- sort(unique(c(0, breaks[breaks > 0 & breaks < horizon], horizon)))
  pieces <- vapply(seq_len(length(breaks) - 1L), function(j) {
    stats::integrate(function(times) exp(log_surv(times)), breaks[j],
                     breaks[j + 1L], rel.tol = 1e-8,
                     subdivisions = 500L)$value
  }, numeric(1))
  list(rmst = sum(pieces), cumhaz = -log_surv(horizon))
}
