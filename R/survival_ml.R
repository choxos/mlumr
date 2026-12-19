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
#' Under shape regression each closure also takes `la`, a matrix with one
#' column per ancillary parameter (`anc`) and one row per row of `lp`: that
#' parameter is multiplied by `exp(anc_power * la)`. The power is 1, except
#' for the generalized gamma's `Q = 1 / sqrt(k)`, whose regression is on
#' `log k` as in [mlumr()], so `Q` takes `exp(-la / 2)`.
#' @param dist_fs A flexsurv distribution name from [.stc_flexsurv_dist()].
#' @return A baseline model for [.surv_ml_fit()].
#' @noRd
.surv_model_parametric <- function(dist_fs) {
  def <- flexsurv::flexsurv.dists[[dist_fs]]
  hazard <- getExportedValue("flexsurv", paste0("h", dist_fs))
  cumhaz <- getExportedValue("flexsurv", paste0("H", dist_fs))
  hazard_takes_log <- "log" %in% names(formals(hazard))
  location <- match(def$location, def$pars)
  anc <- setdiff(seq_along(def$pars), location)
  anc_power <- ifelse(def$pars[anc] == "Q", -0.5, 1)
  natural <- function(base, lp, la = NULL) {
    stats::setNames(lapply(seq_along(def$pars), function(j) {
      v <- def$inv.transforms[[j]](base[j] + if (j == location) lp else 0)
      k <- match(j, anc)
      if (!is.null(la) && !is.na(k)) v <- v * exp(anc_power[k] * la[, k])
      v
    }), def$pars)
  }
  list(
    n_base = length(def$pars),
    # The parameter a constant added to the linear predictor moves.
    lp_base = location,
    # The ancillary parameters a shape regression multiplies.
    anc = anc,
    anc_power = anc_power,
    kinks = numeric(0),
    hazard = function(times) {
      list(logh = function(base, lp, la = NULL) {
        args <- c(list(times), natural(base, lp, la))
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
      list(H = function(base, lp, la = NULL) {
        pars <- natural(base, lp, la)
        do.call(cumhaz, c(list(to), pars)) -
          do.call(cumhaz, c(list(from), pars))
      })
    },
    # The cumulative hazard from time zero alone, which the shared-shape fit
    # takes for the many rows that entered at zero.
    from_zero = function(times) {
      list(H = function(base, lp, la = NULL) {
        do.call(cumhaz, c(list(times), natural(base, lp, la)))
      })
    },
    # flexsurvreg() on the nearest data it can fit: a left- or
    # interval-censored time becomes an event at the middle of its interval.
    # Without that fit, the fit with no covariates and no covariate effects.
    init = function(obs, X) {
      inside <- obs[[".status"]] >= 2L
      lower <- ifelse(obs[[".status"]] == 3L, obs[[".start_time"]],
                      obs[[".delay_time"]])
      # Names of this function's own, so no covariate name can collide.
      dat <- data.frame(
        t0 = obs[[".delay_time"]],
        t1 = ifelse(inside, (lower + obs[[".time"]]) / 2, obs[[".time"]]),
        ev = as.integer(obs[[".status"]] >= 1L)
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
    # Under shape regression `la` holds each row's shift of the log
    # coefficients (one column per coefficient).
    hazard = function(times) {
      basis <- .eval_basis(spec, times)
      list(
        logh = function(base, lp, la = NULL) {
          if (!is.null(la)) {
            b <- la + rep(base, each = nrow(la))
            top <- .row_max(b)
            return(top + log(.rowSums(basis * exp(b - top), nrow(b), ncol(b))) + lp)
          }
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
        H = function(base, lp, la = NULL) {
          if (!is.null(la)) {
            shifted <- increment * exp(la + rep(base, each = nrow(la)))
            return(exp(lp) * .rowSums(shifted, nrow(la), ncol(la)))
          }
          exp(lp) * drop(increment %*% exp(base))
        },
        increment = increment
      )
    },
    # A constant hazard at the crude event rate.
    init = function(obs, X) {
      rate <- max(sum(obs[[".status"]] >= 1L), 0.5) /
        sum(obs[[".time"]] - obs[[".delay_time"]])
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
    until <- ifelse(obs[[".status"]] == 2L, obs[[".delay_time"]],
                    ifelse(obs[[".status"]] == 3L, obs[[".start_time"]],
                           obs[[".time"]]))
    if (!any(until > obs[[".delay_time"]])) {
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

#' The interval weight and its curvature, with their limits
#'
#' For an interval row, the log likelihood holds `log(1 - exp(-w))`, `w` the
#' row's increment of the cumulative hazard. Written in `log w`, its first
#' derivative is the weight `g = w / (exp(w) - 1)` and its second is
#' `curve = w g'(w) = g (1 - g - w)`; in `w` itself the second derivative
#' is `(curve - g) / w^2 = -g (g + w) / w^2`. Each stays finite where `w`
#' does. `g` is `w / expm1(w)` below 1 and `w exp(-w) / -expm1(-w)` above,
#' which never forms `exp(w)`: it underflows to zero only where the true
#' value does, beyond about 745, and is one at zero. `curve` follows the
#' series `-w / 2 + w^2 / 6` below `1e-4` (its next term is of order
#' `w^4`), where `1 - g - w` would lose digits. Against a 256-bit reference
#' over `w` from `1e-12` to `1e4`, both are within `2e-12` relative where
#' they are not zero. Every curvature is formed from these and the row's
#' shares of `w`, never from `exp(w)`.
#' @param w Nonnegative increments.
#' @return A list of `g` and `curve`, each the length of `w`.
#' @noRd
.surv_interval_curvature <- function(w) {
  g <- ifelse(w < 1, w / expm1(w), w * exp(-w) / -expm1(-w))
  g[w == 0] <- 1
  g[is.infinite(w)] <- 0
  curve <- ifelse(w < 1e-4, -w / 2 + w^2 / 6, g * (1 - g - w))
  curve[is.infinite(w)] <- 0
  list(g = g, curve = curve)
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
  event <- obs[[".status"]] == 1L
  inside <- obs[[".status"]] >= 2L
  certain_to <- obs[[".time"]]
  sel <- obs[[".status"]] == 2L
  certain_to[sel] <- obs[[".delay_time"]][sel]
  sel <- obs[[".status"]] == 3L
  certain_to[sel] <- obs[[".start_time"]][sel]
  list(
    center = center, spread = spread,
    Z = sweep(sweep(X, 2L, center), 2L, spread, `/`),
    event = event, inside = inside,
    at_event = model$hazard(obs[[".time"]][event]),
    certain = model$between(obs[[".delay_time"]], certain_to),
    interval = model$between(certain_to[inside], obs[[".time"]][inside])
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
#'   `to_original`, the matrix that takes them to `c(base, beta)`. For an
#'   unsmoothed spline, `at_bound` marks the coefficients estimated as zero,
#'   whose logarithm in `base` and `par` is `-Inf`, and `flat` holds the
#'   directions of `par` the likelihood does not change along, as
#'   [.surv_settle_bounds()] returns them.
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

  # A smoothed spline's log coefficients are a linear map of its parameters.
  # Otherwise they are the parameters themselves, which may be -Inf: a
  # coefficient of exactly zero.
  to_base <- function(theta) {
    own <- theta[seq_len(n_base)]
    if (is.null(model$smoothing_sd)) return(own)
    model$offset + drop(model$map %*% own)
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
      # The interval weight and its curvature in log w, finite for every w
      # (.surv_interval_curvature()).
      k <- .surv_interval_curvature(p$H_interval)
      g <- k$g
      curve <- k$curve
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
  convergence <- opt$convergence
  at_zero <- rep(FALSE, n_base + n_beta)
  flat <- NULL
  # A single coefficient is positive wherever there is an event, and the
  # likelihood is not flat along it.
  if (is_spline && !smoothed && n_base > 1L) {
    settled <- .surv_settle_bounds(par, n_base, prepared, negloglik, gradient,
                                   hessian)
    par <- settled$par
    convergence <- settled$convergence
    at_zero[seq_len(n_base)] <- settled$zero
    flat <- settled$flat
  }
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
  list(base = base, beta = beta, par = par, loglik = loglik(par),
       penalty = penalty(par), convergence = convergence,
       at_bound = at_zero, flat = flat,
       negloglik = negloglik, gradient = if (is_spline) gradient,
       hessian = if (is_spline) hessian,
       to_original = to_original, time_scale = max(obs[[".time"]]),
       model = model)
}

#' Take an unsmoothed spline fit to its maximum, zero coefficients included
#'
#' Without smoothing, a coefficient `c = exp(base)` of the baseline can be
#' estimated as zero. Its logarithm then has no maximum, its derivative is
#' `c` times the derivative in `c`, and the optimizer stops wherever that
#' becomes too small to count. Whether a coefficient is zero is decided at
#' zero instead. For given covariate effects the log likelihood is concave in
#' the coefficients: each term is linear in them, the log of a linear
#' function, or `log(1 - exp(-w))` of one. So `c_j` is zero at the maximum
#' when its derivative in `c_j`, taken with `c_j` at zero, is not positive,
#' and zero at every maximum when it is negative. A coefficient with a
#' negative derivative there is held at exactly zero; one held there whose
#' derivative turns positive is let go. The others, with the covariate
#' effects, are taken to their maximum by Newton steps, and the test is
#' repeated until no coefficient changes side. A derivative within a
#' millionth of the exposure under its basis function is zero to the
#' precision of the fit, and the coefficient stays on the side it is on.
#'
#' The likelihood sees the coefficients only through the cumulative hazard
#' over each stretch of time and the hazard at each exact time, which are
#' linear in them. Where that map has a null space, as when every event is
#' known only to a visit interval and two pieces of the baseline lie between
#' the same two visits, the likelihood is unchanged along it, for any
#' covariate effects. The maxima then form a set over which those
#' coefficients move and the covariate effects do not. Such a coefficient has
#' a derivative of zero at the maximum and is not taken to zero. The Newton
#' steps are taken across those directions, and the directions are returned.
#' @param par The parameters of [.surv_ml_fit()] where a first optimizer
#'   stopped.
#' @param n_base The number of spline coefficients, which lead `par`.
#' @param prepared The data as [.surv_ml_data()] prepares them.
#' @param negloglik,gradient,hessian The objective of [.surv_ml_fit()] and
#'   its derivatives, which take `-Inf` for a coefficient of zero.
#' @return A list of `par`, with `-Inf` for a coefficient of zero; `zero`,
#'   which coefficients those are; `flat`, a matrix whose columns span the
#'   directions of `par` the likelihood does not change along at `par` (no
#'   columns if there are none); and `convergence`, zero once no coefficient
#'   changes side and the Newton steps have converged.
#' @noRd
.surv_settle_bounds <- function(par, n_base, prepared, negloglik, gradient,
                                hessian) {
  n_par <- length(par)
  coef <- seq_len(n_base)
  inside <- prepared$inside
  event <- prepared$event
  certain <- prepared$certain$increment
  interval <- prepared$interval$increment
  at_event <- prepared$at_event$basis
  risk_at <- function(theta) {
    exp(drop(prepared$Z %*% theta[-coef]))
  }
  # The derivative of the log likelihood in c_j, with c_j at `value` and
  # the other coefficients at `cc`. Only the rows that c_j enters are
  # summed: a row whose other coefficients are all zero has an infinite
  # derivative in c_j and none in them.
  score <- function(j, value, cc, risk) {
    cc[j] <- value
    out <- -sum(certain[, j] * risk)
    if (any(inside)) {
      rows <- interval[, j] > 0
      r <- risk[inside][rows]
      w <- r * drop(interval[rows, , drop = FALSE] %*% cc)
      out <- out + sum(interval[rows, j] * r / expm1(w))
    }
    if (any(event)) {
      rows <- at_event[, j] > 0
      out <- out + sum(at_event[rows, j] /
                         drop(at_event[rows, , drop = FALSE] %*% cc))
    }
    out
  }
  # Each coefficient's derivative at zero, the others where they are, over
  # the exposure under its basis function: free of the time scale.
  at_zero <- function(theta) {
    cc <- exp(theta[coef])
    risk <- risk_at(theta)
    exposure <- drop(crossprod(certain, risk))
    if (any(inside)) {
      exposure <- exposure + drop(crossprod(interval, risk[inside]))
    }
    out <- vapply(coef, function(j) score(j, 0, cc, risk), numeric(1)) /
      exposure
    # A coefficient nothing is at risk under changes nothing.
    out[exposure == 0] <- -Inf
    out
  }
  # The null space of the map from the coefficients to what the likelihood
  # sees of them, in the coefficients `free`. Rows and columns are scaled
  # to a largest entry of one, and a singular value is zero when it is zero
  # to working precision.
  null_space <- function(free) {
    seen <- rbind(certain, interval, at_event)[, free, drop = FALSE]
    seen <- seen[rowSums(seen) > 0, , drop = FALSE]
    seen <- seen / apply(seen, 1L, max)
    scale <- apply(seen, 2L, max)
    seen <- sweep(seen, 2L, scale, `/`)
    decomposition <- svd(seen, nu = 0L, nv = ncol(seen))
    d <- decomposition$d
    rank <- sum(d > max(dim(seen)) * .Machine$double.eps * d[1])
    decomposition$v[, -seq_len(rank), drop = FALSE] / scale
  }
  # The directions of `theta` along which the likelihood does not change:
  # in the logarithm of a coefficient, its step in the null space over its
  # value.
  flat_at <- function(theta, zero) {
    free <- which(!zero)
    null <- null_space(free)
    out <- matrix(0, n_par, ncol(null))
    out[free, ] <- null / exp(theta[free])
    out
  }
  tol <- 1e-6
  zero <- rep(FALSE, n_base)
  theta <- par
  polished <- FALSE
  for (round in seq_len(2L * n_base + 2L)) {
    ratio <- at_zero(theta)
    # A coefficient held at zero is let go when its derivative there is
    # positive. One coefficient at a time is taken to zero, the one whose
    # derivative there is most negative, so that no interval is left with no
    # hazard to fall in.
    release <- zero & ratio > tol
    candidates <- which(!zero & ratio < -tol)
    if (polished && !any(release) && length(candidates) == 0L) {
      return(list(par = theta, zero = zero, flat = flat_at(theta, zero),
                  convergence = 0L))
    }
    zero[release] <- FALSE
    if (length(candidates) > 0L) {
      zero[candidates[ratio[candidates] == min(ratio[candidates])]] <- TRUE
    }
    theta[coef][zero] <- -Inf
    # Each free coefficient to its maximum with the rest held: the
    # derivative in c_j falls as c_j grows, and the logarithm of a
    # coefficient far below its maximum is where Newton steps fail.
    risk <- risk_at(theta)
    for (j in which(!zero)) {
      cc <- exp(theta[coef])
      start <- if (cc[j] > 0) theta[j] else log(mean(cc[cc > 0]))
      root <- tryCatch(stats::uniroot(
        function(log_c) score(j, exp(log_c), cc, risk),
        start + c(-1, 1), extendInt = "downX", tol = 1e-10
      )$root, error = function(e) NULL)
      if (!is.null(root)) theta[j] <- root
    }
    # Newton steps in the free parameters, across the flat directions.
    keep <- c(!zero, rep(TRUE, n_par - n_base))
    flat <- flat_at(theta, zero)[keep, , drop = FALSE]
    across <- if (ncol(flat) > 0L) {
      qr.Q(qr(flat), complete = TRUE)[, -seq_len(ncol(flat)), drop = FALSE]
    } else {
      diag(sum(keep))
    }
    from <- theta
    at <- function(step) {
      out <- from
      out[keep] <- from[keep] + drop(across %*% step)
      out
    }
    objective <- function(step) negloglik(at(step))
    slope <- function(step) drop(crossprod(across, gradient(at(step))[keep]))
    newton <- .surv_newton(
      numeric(ncol(across)), objective,
      function(step) {
        list(gradient = slope(step),
             hessian = crossprod(across,
                                 hessian(at(step))[keep, keep] %*% across))
      }
    )
    # The Newton steps stall where the curvature in a free coefficient
    # vanishes, as it does when the coefficient is on its way to zero.
    # Quasi-Newton steps then go on, and the next round tests every
    # coefficient again.
    polished <- !is.null(newton)
    theta <- at(if (polished) {
      newton$par
    } else {
      stats::optim(numeric(ncol(across)), objective, slope, method = "BFGS",
                   control = list(maxit = 2000L, reltol = 1e-12))$par
    })
  }
  list(par = theta, zero = zero, flat = flat_at(theta, zero),
       convergence = 1L)
}

#' Require a likelihood fit that converged
#'
#' The counterpart of [.validate_flexsurv_fit()], whose check of the
#' curvature is [.surv_ml_covariance()].
#' @param arm `"index"`, `"comparator"`, or `"both"` for a shared-shape fit.
#' @noRd
.validate_surv_ml_fit <- function(fit, arm) {
  if (!identical(as.integer(fit$convergence), 0L)) {
    stop("The survival fit for ", .surv_fit_label(arm), " did not converge ",
         "(optimizer code ", as.integer(fit$convergence), ").", call. = FALSE)
  }
  # A spline coefficient estimated as zero has the logarithm -Inf.
  if (!is.finite(fit$loglik) || any(!is.finite(fit$par[!fit$at_bound]))) {
    stop("The survival fit for ", .surv_fit_label(arm), " returned ",
         "non-finite parameter estimates.", call. = FALSE)
  }
  invisible(TRUE)
}

#' The arms a fit is of, for its messages
#' @noRd
.surv_fit_label <- function(arm) {
  if (identical(arm, "both")) "both arms together" else paste("the", arm, "arm")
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
#'
#' A direction of the baseline the likelihood does not change along, which
#' [.surv_settle_bounds()] finds, leaves the matrix singular, and the fit is
#' refused. Unless `reported` is given: the covariate effects do not move
#' along such a direction, so their maximum and its curvature, the
#' information left once the baseline is maximized out, exist without it.
#' The curvature is then taken across those directions, and only the rows
#' and columns in `reported` are returned.
#' @param reported Indices of `c(base, beta)` the caller reports, which must
#'   not move along a flat direction; the covariate effects do not.
#' @noRd
.surv_ml_covariance <- function(fit, arm, reported = NULL) {
  free <- !fit$at_bound
  hessian <- if (is.null(fit$hessian)) {
    stats::optimHess(fit$par, fit$negloglik, fit$gradient)
  } else {
    fit$hessian(fit$par)
  }
  hessian <- (hessian + t(hessian))[free, free, drop = FALSE] / 2
  across <- diag(sum(free))
  flat <- if (!is.null(fit$flat)) fit$flat[free, , drop = FALSE]
  identified <- is.null(flat) || ncol(flat) == 0L
  if (!identified && !is.null(reported)) {
    # The flat directions are in `par`; `to_original` takes them to
    # `c(base, beta)`, the space `reported` indexes. An entry below a
    # millionth of its direction's largest is rounding in the null space.
    moved <- abs(fit$to_original %*% fit$flat)
    largest <- rep(apply(moved, 2L, max), each = length(reported))
    if (any(moved[reported, ] > 1e-6 * largest)) {
      stop("Internal error: a reported parameter moves along a direction ",
           "the likelihood does not change along.", call. = FALSE)
    }
    across <- qr.Q(qr(flat), complete = TRUE)[, -seq_len(ncol(flat)),
                                              drop = FALSE]
    hessian <- crossprod(across, hessian %*% across)
  }
  ev <- tryCatch(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  # Singular to working precision is not positive definite.
  if ((!identified && is.null(reported)) || anyNA(ev) ||
        min(ev) <= max(ev) * 1e-12) {
    stop("The survival fit for ", .surv_fit_label(arm), " has no positive ",
         "definite information matrix, so the optimizer did not stop at a ",
         "maximum or a parameter is not identified.", call. = FALSE)
  }
  take <- fit$to_original[, free, drop = FALSE] %*% across
  covariance <- take %*% solve(hessian) %*% t(take)
  covariance[!free, ] <- NA_real_
  covariance[, !free] <- NA_real_
  if (!is.null(reported)) {
    covariance[-reported, ] <- NA_real_
    covariance[, -reported] <- NA_real_
  }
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
#' @param w Weights of the rows of `X_new`, or `NULL` for equal ones.
#' @return A list of `rmst` and `cumhaz`, the latter at the horizon.
#' @noRd
.surv_ml_standardize <- function(fit, X_new, horizon, w = NULL) {
  lp <- if (length(fit$beta) > 0L) drop(X_new %*% fit$beta) else 0
  n_x <- length(lp)
  w <- w %||% rep(1, n_x)
  la <- .surv_anc_shift(fit, X_new)
  if (!is.null(la) && n_x == 1L) lp <- rep(lp, nrow(la))
  n_x <- length(lp)
  log_surv <- function(times) {
    n_t <- length(times)
    H <- if (!is.null(la)) {
      # Shape regression: each row with its own baseline.
      lan <- la[rep(seq_len(n_x), times = n_t), , drop = FALSE]
      each <- fit$model$between(numeric(n_x * n_t), rep(times, each = n_x))
      matrix(each$H(fit$base, rep(lp, times = n_t), lan), nrow = n_x)
    } else if (isTRUE(fit$model$proportional)) {
      baseline <- fit$model$between(numeric(n_t), times)$H(fit$base, 0)
      outer(exp(lp), baseline)
    } else {
      each <- fit$model$between(numeric(n_x * n_t), rep(times, each = n_x))
      matrix(each$H(fit$base, rep(lp, times = n_t)), nrow = n_x)
    }
    apply(-H, 2L, .weighted_log_mean_exp, weights = w)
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

# One baseline shape for both arms
#
# With `aux_by = "none"` the two arms share the baseline shape and the index
# covariate effects, as the shared-shape model of mlumr() does. The index
# patients enter the likelihood with their own covariates. A comparator
# pseudo-patient's likelihood is the mean over the comparator's integration
# points, each conditioned on surviving to entry at that point's covariates,
# which is how the Stan programs read delayed entry. The comparator differs
# from the index arm only in a shift of the linear predictor.

#' The design of a shared-shape fit, centered and scaled
#'
#' The first column marks the comparator; the covariates follow. The center
#' and scale are taken over the index patients and the integration points.
#' @param X_a The index covariate matrix.
#' @param X_int The comparator integration points, with the same columns.
#' @noRd
.surv_joint_design <- function(X_a, X_int) {
  X_a <- cbind(comparator = 0, X_a)
  X_int <- cbind(comparator = 1, X_int)
  both <- rbind(X_a, X_int)
  center <- colMeans(both)
  spread <- vapply(seq_len(ncol(both)), function(j) stats::sd(both[, j]),
                   numeric(1))
  spread[!is.finite(spread) | spread == 0] <- 1
  scaled <- function(X) sweep(sweep(X, 2L, center), 2L, spread, `/`)
  list(center = center, spread = spread, Za = scaled(X_a), Zm = scaled(X_int))
}

#' The matrix that takes a shared-shape fit's parameters to `c(base, beta)`
#' @noRd
.surv_joint_to_original <- function(model, center, spread) {
  n_base <- model$n_base
  n_beta <- length(center)
  out <- diag(n_base + n_beta)
  if (!is.null(model$map)) out[seq_len(n_base), seq_len(n_base)] <- model$map
  columns <- n_base + seq_len(n_beta)
  out[cbind(columns, columns)] <- 1 / spread
  out[model$lp_base, columns] <- rep(-center / spread,
                                     each = length(model$lp_base))
  out
}

#' Newton's method from a start near the maximum
#'
#' A bootstrap resample's maximum lies near the full data's, where a few
#' Newton steps find it. Where the curvature is not positive definite the
#' step is damped toward the gradient, and a step that does not lower the
#' objective is halved.
#' @param theta The start.
#' @param negloglik The objective.
#' @param gradient_hessian A function returning the objective's `gradient`
#'   and `hessian` at a point.
#' @return The minimum's `par` and `value`, or `NULL` if the steps stall.
#' @noRd
.surv_newton <- function(theta, negloglik, gradient_hessian, maxit = 50L,
                         tol = 1e-9) {
  value <- negloglik(theta)
  for (iteration in seq_len(maxit)) {
    at <- gradient_hessian(theta)
    curvature <- (at$hessian + t(at$hessian)) / 2
    if (!all(is.finite(at$gradient)) || !all(is.finite(curvature))) {
      return(NULL)
    }
    root <- tryCatch(chol(curvature), error = function(e) NULL)
    shift <- 0
    while (is.null(root)) {
      shift <- max(2 * shift, 1e-3 * max(abs(diag(curvature))), 1e-8)
      if (shift > 1e8) return(NULL)
      root <- tryCatch(chol(curvature + diag(shift, nrow(curvature))),
                       error = function(e) NULL)
    }
    step <- -backsolve(root, forwardsolve(t(root), at$gradient))
    slope <- sum(at$gradient * step)
    if (shift == 0 && -slope < tol) {
      return(list(par = theta, value = value, iterations = iteration))
    }
    length_of_step <- 1
    repeat {
      candidate <- theta + length_of_step * step
      candidate_value <- negloglik(candidate)
      if (candidate_value <= value + 1e-4 * length_of_step * slope) break
      length_of_step <- length_of_step / 2
      if (length_of_step < 1e-8) return(NULL)
    }
    theta <- candidate
    value <- candidate_value
  }
  NULL
}

#' Maximize a shared-shape likelihood
#'
#' From a start of its own, by quasi-Newton steps. From a nearby fit, by
#' [.surv_newton()]; should that stall, by at most 100 quasi-Newton steps, so
#' a resample that cannot be fitted soon is reported as not converged. The
#' fitters give a gradient of zero, and the objective `.Machine$double.xmax^0.5`,
#' where the likelihood is not finite, so a stop there is reported as not
#' converged too.
#' @noRd
.surv_joint_optimize <- function(start, negloglik, gradient, gradient_hessian,
                                 warm, unit) {
  opt <- tryCatch({
    newton <- if (warm) .surv_newton(start, negloglik, gradient_hessian)
    if (is.null(newton)) {
      stats::optim(start, negloglik, gradient, method = "BFGS",
                   control = list(maxit = if (warm) 100L else 2000L,
                                  reltol = 1e-12, parscale = unit))
    } else {
      list(par = newton$par, convergence = 0L)
    }
  }, error = function(e) list(par = start, convergence = 99L))
  if (identical(as.integer(opt$convergence), 0L) &&
        !(negloglik(opt$par) < .Machine$double.xmax^0.5)) {
    opt$convergence <- 98L
  }
  opt
}

#' The rows of a shared-shape fit, the comparator ones once per point
#' @noRd
.surv_joint_rows <- function(obs_a, obs_b, n_int) {
  columns <- c(".time", ".start_time", ".delay_time", ".status")
  rbind(obs_a[, columns],
        obs_b[rep(seq_len(nrow(obs_b)), each = n_int), columns])
}

#' Fit a parametric baseline shared by both arms by maximum likelihood
#'
#' Each comparator pseudo-patient is a block of rows, one per integration
#' point. A row's log likelihood depends on the parameters only through the
#' distribution's own parameters with the linear predictor added to its
#' location, so its derivatives in those few numbers are differenced for all
#' rows at once, and the chain rule through the weight of each point in its
#' block gives the rest. The second derivatives are differenced on a central
#' stencil for the information matrix; the Newton steps from a nearby fit use
#' a cheaper one.
#' @param obs_a,obs_b The index rows and the comparator pseudo-patients, as
#'   [.surv_ml_fit()] takes them.
#' @param X_a The index covariates.
#' @param X_int The comparator integration points.
#' @param model A baseline model from [.surv_model_parametric()].
#' @param warm A fit of the same model to nearby data, such as the full data
#'   when `obs_a` and `obs_b` are a resample of it, to start from.
#' @return As [.surv_ml_fit()] returns, with `beta` led by the comparator's
#'   shift, and `terms`, the log likelihood of each index patient and each
#'   comparator pseudo-patient at the optimizer's parameters, and `to_par`,
#'   which takes `base` and `beta` to those parameters.
#' @noRd
.surv_joint_fit_parametric <- function(obs_a, X_a, obs_b, X_int, model,
                                       warm = NULL) {
  design <- .surv_joint_design(X_a, X_int)
  n_a <- nrow(obs_a)
  n_b <- nrow(obs_b)
  n_int <- nrow(X_int)
  n_base <- model$n_base
  n_beta <- length(design$center)
  location <- model$lp_base
  obs <- .surv_joint_rows(obs_a, obs_b, n_int)
  Z <- rbind(design$Za,
             design$Zm[rep(seq_len(n_int), times = n_b), , drop = FALSE])
  n <- nrow(obs)
  prepared <- .surv_ml_data(obs, matrix(numeric(0), n, 0L), model)
  event <- prepared$event
  inside <- prepared$inside
  certain_to <- obs[[".time"]]
  sel <- obs[[".status"]] == 2L
  certain_to[sel] <- obs[[".delay_time"]][sel]
  sel <- obs[[".status"]] == 3L
  certain_to[sel] <- obs[[".start_time"]][sel]
  # The cumulative hazard at entry is zero where entry is at zero.
  later <- obs[[".delay_time"]] > 0
  to_end <- model$from_zero(certain_to)
  to_entry <- model$from_zero(obs[[".delay_time"]][later])
  cmp <- n_a + seq_len(n_b * n_int)
  block <- c(seq_len(n_a), n_a + rep(seq_len(n_b), each = n_int))

  row_ll <- function(base, lp) {
    H <- to_end$H(base, lp)
    if (any(later)) H[later] <- H[later] - to_entry$H(base, lp[later])
    ll <- -H
    if (any(event)) {
      ll[event] <- ll[event] + prepared$at_event$logh(base, lp[event])
    }
    if (any(inside)) {
      w <- prepared$interval$H(base, lp[inside])
      ll[inside] <- ll[inside] +
        ifelse(w > log(2), log1p(-exp(-w)), log(-expm1(-w)))
    }
    ll
  }
  # Each comparator block's log mean, shifted by its largest term, and the
  # weight of each row in its block (one for an index row).
  combine <- function(ll) {
    L <- matrix(ll[cmp], nrow = n_int)
    top <- L[cbind(max.col(t(L), ties.method = "first"), seq_len(n_b))]
    top[!is.finite(top)] <- 0
    E <- exp(L - rep(top, each = n_int))
    total <- colSums(E)
    list(index = ll[seq_len(n_a)], comparator = top + log(total / n_int),
         w = c(rep(1, n_a), as.vector(E / rep(total, each = n_int))))
  }
  split_par <- function(theta) {
    list(base = theta[seq_len(n_base)],
         lp = drop(Z %*% theta[n_base + seq_len(n_beta)]))
  }
  terms <- function(theta) {
    s <- split_par(theta)
    combine(row_ll(s$base, s$lp))[c("index", "comparator")]
  }
  undefined <- .Machine$double.xmax^0.5
  negloglik <- function(theta) {
    parts <- terms(theta)
    total <- sum(parts$index) + sum(parts$comparator)
    if (is.finite(total)) -total else undefined
  }
  # Each row's first and second derivatives in its own parameters.
  row_derivatives <- function(theta, second, central = TRUE) {
    s <- split_par(theta)
    shifted <- function(k, by, l = NULL, by_l = 0) {
      base <- s$base
      lp <- s$lp
      for (j in list(c(k, by), c(l, by_l))) {
        if (length(j) < 2L) next
        if (j[1] == location) lp <- lp + j[2] else base[j[1]] <- base[j[1]] + j[2]
      }
      row_ll(base, lp)
    }
    f0 <- row_ll(s$base, s$lp)
    h <- if (second) 1e-4 else 1e-5
    plus <- lapply(seq_len(n_base), shifted, by = h)
    minus <- lapply(seq_len(n_base), shifted, by = -h)
    D <- matrix(0, n, n_base)
    for (k in seq_len(n_base)) D[, k] <- (plus[[k]] - minus[[k]]) / (2 * h)
    if (!second) return(list(f0 = f0, D = D))
    D2 <- array(0, c(n, n_base, n_base))
    for (k in seq_len(n_base)) {
      D2[, k, k] <- (plus[[k]] - 2 * f0 + minus[[k]]) / h^2
    }
    for (k in seq_len(n_base - 1L)) {
      for (l in (k + 1L):n_base) {
        D2[, k, l] <- D2[, l, k] <- if (central) {
          (shifted(k, h, l, h) - shifted(k, h, l, -h) -
             shifted(k, -h, l, h) + shifted(k, -h, l, -h)) / (4 * h^2)
        } else {
          (shifted(k, h, l, h) - plus[[k]] - plus[[l]] + f0) / h^2
        }
      }
    }
    list(f0 = f0, D = D, D2 = D2)
  }
  # A row whose weight is zero adds nothing, even where its derivative is
  # not finite.
  gradient_from <- function(rows, w) {
    D <- rows$D
    D[w == 0, ] <- 0
    -unname(c(colSums(w * D), drop(crossprod(Z, w * D[, location]))))
  }
  gradient <- function(theta) {
    rows <- row_derivatives(theta, FALSE)
    out <- gradient_from(rows, combine(rows$f0)$w)
    if (all(is.finite(out))) out else numeric(length(out))
  }
  # The weighted curvature of each row, plus the spread of the row
  # gradients within each block.
  hessian_from <- function(rows) {
    w <- combine(rows$f0)$w
    keep <- !is.na(w) & w > 0
    w <- w[keep]
    D <- rows$D[keep, , drop = FALSE]
    D2 <- rows$D2[keep, , , drop = FALSE]
    Zk <- Z[keep, , drop = FALSE]
    h_bb <- apply(D2, c(2L, 3L), function(v) sum(w * v))
    h_bt <- t(vapply(seq_len(n_base), function(k) {
      drop(crossprod(Zk, w * D2[, k, location]))
    }, numeric(n_beta)))
    h_bt <- matrix(h_bt, n_base, n_beta)
    h_tt <- crossprod(Zk, w * D2[, location, location] * Zk)
    G <- cbind(D, D[, location] * Zk)
    WG <- w * G
    out <- rbind(cbind(h_bb, h_bt), cbind(t(h_bt), h_tt)) +
      crossprod(G, WG) - crossprod(rowsum(WG, block[keep]))
    -unname(out)
  }
  hessian <- function(theta) hessian_from(row_derivatives(theta, TRUE))
  gradient_hessian <- function(theta) {
    rows <- row_derivatives(theta, TRUE, central = FALSE)
    list(gradient = gradient_from(rows, combine(rows$f0)$w),
         hessian = hessian_from(rows))
  }
  to_par <- function(base, beta) {
    base[location] <- base[location] + sum(design$center * beta)
    c(base, beta * design$spread)
  }

  start <- if (is.null(warm)) {
    model$init(.surv_joint_rows(obs_a, obs_b, 1L),
               rbind(design$Za, matrix(colMeans(design$Zm), n_b, n_beta,
                                       byrow = TRUE)))
  } else {
    to_par(warm$base, warm$beta)
  }
  opt <- .surv_joint_optimize(start, negloglik, gradient, gradient_hessian,
                              warm = !is.null(warm),
                              unit = rep(1, n_base + n_beta))
  par <- opt$par
  beta <- par[n_base + seq_len(n_beta)] / design$spread
  base <- par[seq_len(n_base)]
  base[location] <- base[location] - sum(design$center * beta)
  at_par <- terms(par)
  list(base = base, beta = beta, par = par,
       loglik = sum(at_par$index) + sum(at_par$comparator),
       penalty = 0, convergence = opt$convergence,
       at_bound = rep(FALSE, n_base + n_beta),
       negloglik = negloglik, gradient = gradient, hessian = hessian,
       terms = terms, to_par = to_par,
       to_original = .surv_joint_to_original(model, design$center,
                                             design$spread),
       time_scale = max(c(obs_a[[".time"]], obs_b[[".time"]])), model = model)
}

#' Fit a spline baseline shared by both arms by maximum likelihood
#'
#' The hazard is proportional, so a comparator pseudo-patient's cumulative
#' hazards and hazard are its baseline ones times `exp(lp)` at each
#' integration point: the baseline is evaluated once per pseudo-patient, and
#' the log likelihood at every point follows from it. The gradient and the
#' information are exact.
#' @inheritParams .surv_joint_fit_parametric
#' @param model A baseline model from [.surv_model_spline()], smoothed or of
#'   one coefficient.
#' @noRd
.surv_joint_fit_spline <- function(obs_a, X_a, obs_b, X_int, model,
                                   warm = NULL) {
  n_base <- model$n_base
  smoothed <- !is.null(model$smoothing_sd)
  if (!smoothed && n_base > 1L) {
    stop("A shared spline baseline is fitted with its smoothing.",
         call. = FALSE)
  }
  design <- .surv_joint_design(X_a, X_int)
  Za <- design$Za
  Zm <- design$Zm
  n_beta <- ncol(Za)
  n_a <- nrow(obs_a)
  n_b <- nrow(obs_b)
  n_int <- nrow(Zm)
  none <- function(rows) matrix(numeric(0), rows, 0L)
  pa <- .surv_ml_data(obs_a, none(n_a), model)
  pb <- .surv_ml_data(obs_b, none(n_b), model)
  steps <- function(theta) {
    if (smoothed) c(0, theta[2:n_base]) else numeric(n_base)
  }
  penalty <- function(theta) sum(steps(theta)^2) / 2
  to_base <- function(theta) {
    model$offset + drop(model$map %*% theta[seq_len(n_base)])
  }
  log1mexp <- function(w) ifelse(w > log(2), log1p(-exp(-w)), log(-expm1(-w)))
  shares_of <- function(rows, weight) {
    weighted <- rows * rep(weight, each = nrow(rows))
    weighted / rowSums(weighted)
  }

  # What the value and its derivatives share at one point, kept for the
  # next call at the same point.
  last <- new.env()
  state <- function(theta) {
    if (!identical(theta, last$theta)) {
      last$theta <- theta
      last$value <- state_at(theta)
    }
    last$value
  }
  state_at <- function(theta) {
    base <- to_base(theta)
    e <- exp(base)
    coef <- theta[n_base + seq_len(n_beta)]
    lp_a <- drop(Za %*% coef)
    lp_m <- drop(Zm %*% coef)
    r <- exp(lp_m)
    H_a <- exp(lp_a) * drop(pa$certain$increment %*% e)
    ll_a <- -H_a
    if (any(pa$event)) {
      ll_a[pa$event] <- ll_a[pa$event] +
        pa$at_event$logh(base, lp_a[pa$event])
    }
    H_ia <- NULL
    if (any(pa$inside)) {
      H_ia <- exp(lp_a[pa$inside]) * drop(pa$interval$increment %*% e)
      ll_a[pa$inside] <- ll_a[pa$inside] + log1mexp(H_ia)
    }
    # The comparator: a pseudo-patient's baseline quantities, then its log
    # likelihood at every point.
    A <- drop(pb$certain$increment %*% e)
    LL <- -outer(A, r)
    if (any(pb$event)) {
      LL[pb$event, ] <- LL[pb$event, ] +
        outer(pb$at_event$logh(base, 0), lp_m, `+`)
    }
    BR <- NULL
    if (any(pb$inside)) {
      BR <- outer(drop(pb$interval$increment %*% e), r)
      LL[pb$inside, ] <- LL[pb$inside, ] + log1mexp(BR)
    }
    top <- LL[cbind(seq_len(n_b), max.col(LL, ties.method = "first"))]
    top[!is.finite(top)] <- 0
    E <- exp(LL - top)
    total <- rowSums(E)
    list(base = base, e = e, lp_a = lp_a, H_a = H_a, H_ia = H_ia, r = r,
         A = A, BR = BR, W = E / total, ll_a = ll_a,
         ll_b = top + log(total / n_int))
  }
  terms <- function(theta) {
    s <- state(theta)
    list(index = s$ll_a, comparator = s$ll_b)
  }
  undefined <- .Machine$double.xmax^0.5
  negloglik <- function(theta) {
    s <- state(theta)
    total <- sum(s$ll_a) + sum(s$ll_b) - penalty(theta)
    if (is.finite(total)) -total else undefined
  }
  # Comparator pseudo-patient j at point m: the derivative of its log
  # likelihood in the log coefficients is ev s_j - r_m a_j + in g_jm c_j and
  # in the linear predictor ev - A_j r_m + in g_jm, where s and c are the
  # shares of the hazard and of the interval's cumulative hazard, a the
  # coefficients' parts of A, and g the interval weight.
  derivatives <- function(theta, second = FALSE) {
    st <- state(theta)
    e <- st$e
    weight <- exp(st$base - max(st$base))
    # The index rows, as .surv_ml_fit() has them.
    d_base <- -e * drop(crossprod(pa$certain$increment, exp(st$lp_a)))
    d_lp_a <- pa$event - st$H_a
    if (any(pa$inside)) {
      g_a <- .surv_interval_weight(st$H_ia)
      d_base <- d_base + colSums(g_a * shares_of(pa$interval$increment, weight))
      d_lp_a[pa$inside] <- d_lp_a[pa$inside] + g_a
    }
    if (any(pa$event)) {
      d_base <- d_base + colSums(shares_of(pa$at_event$basis, weight))
    }
    # The comparator, through the weight of each point.
    W <- st$W
    r <- st$r
    R1 <- drop(W %*% r)
    S <- -outer(st$A, r)
    S[pb$event, ] <- S[pb$event, ] + 1
    a <- pb$certain$increment * rep(e, each = n_b)
    d_base <- d_base - colSums(R1 * a)
    if (any(pb$event)) {
      d_base <- d_base + colSums(shares_of(pb$at_event$basis, weight))
    }
    if (any(pb$inside)) {
      W_in <- W[pb$inside, , drop = FALSE]
      G <- .surv_interval_weight(st$BR)
      G[W_in == 0] <- 0
      S[pb$inside, ] <- S[pb$inside, ] + G
      G1 <- rowSums(W_in * G)
      C <- shares_of(pb$interval$increment, weight)
      d_base <- d_base + colSums(G1 * C)
    }
    S[W == 0] <- 0
    WS <- W * S
    d_lp <- drop(crossprod(Za, d_lp_a)) + drop(crossprod(Zm, colSums(WS)))
    grad <- -unname(c(drop(crossprod(model$map, d_base)) - steps(theta), d_lp))
    if (!second) {
      return(if (all(is.finite(grad))) grad else numeric(length(grad)))
    }

    # The index rows' curvature, as .surv_ml_fit() has it.
    at_risk <- pa$certain$increment * rep(e, each = n_a) * exp(st$lp_a)
    h_bb <- -diag(colSums(at_risk), n_base)
    h_bl <- crossprod(-at_risk, Za)
    h_ll <- -st$H_a
    if (any(pa$event)) {
      s <- shares_of(pa$at_event$basis, weight)
      h_bb <- h_bb + diag(colSums(s), n_base) - crossprod(s)
    }
    if (any(pa$inside)) {
      s <- shares_of(pa$interval$increment, weight)
      w <- st$H_ia
      g <- .surv_interval_weight(w)
      curve <- ifelse(w < 1e-4, -w / 2 + w^2 / 6, g * (1 - g - w))
      curve[g == 0] <- 0
      h_bb <- h_bb + diag(colSums(g * s), n_base) +
        crossprod(s, (curve - g) * s)
      h_bl <- h_bl + crossprod(curve * s, Za[pa$inside, , drop = FALSE])
      h_ll[pa$inside] <- h_ll[pa$inside] + curve
    }
    h_tt <- crossprod(Za, h_ll * Za)
    # The comparator's weighted curvature at each point ...
    h_bb <- h_bb - diag(colSums(R1 * a), n_base)
    Wr <- W * rep(r, each = n_b)
    h_bl <- h_bl - crossprod(a, Wr %*% Zm)
    L <- -W * outer(st$A, r)
    if (any(pb$event)) {
      s <- shares_of(pb$at_event$basis, weight)
      h_bb <- h_bb + diag(colSums(s), n_base) - crossprod(s)
    }
    # ... plus the spread of its gradients over the points.
    h_bb <- h_bb + crossprod(a, (drop(W %*% r^2) - R1^2) * a)
    h_bl <- h_bl - crossprod(a, ((Wr - W * R1) * S) %*% Zm)
    if (any(pb$inside)) {
      BR <- st$BR
      curve <- ifelse(BR < 1e-4, -BR / 2 + BR^2 / 6, G * (1 - G - BR))
      curve[G == 0] <- 0
      C1 <- rowSums(W_in * curve)
      h_bb <- h_bb + diag(colSums(G1 * C), n_base) + crossprod(C, (C1 - G1) * C)
      h_bl <- h_bl + crossprod(C, (W_in * curve) %*% Zm)
      L[pb$inside, ] <- L[pb$inside, ] + W_in * curve
      a_in <- a[pb$inside, , drop = FALSE]
      v_rg <- rowSums(W_in * G * rep(r, each = nrow(W_in))) -
        R1[pb$inside] * G1
      v_gg <- rowSums(W_in * G^2) - G1^2
      h_bb <- h_bb - crossprod(a_in, v_rg * C) - crossprod(C, v_rg * a_in) +
        crossprod(C, v_gg * C)
      h_bl <- h_bl + crossprod(
        C, (W_in * (G - G1) * S[pb$inside, , drop = FALSE]) %*% Zm
      )
    }
    h_tt <- h_tt + crossprod(Zm, colSums(L) * Zm) +
      crossprod(Zm, colSums(W * S^2) * Zm) - crossprod(WS %*% Zm)
    h_oo <- crossprod(model$map, h_bb %*% model$map) -
      diag(steps(rep(1, n_base)), n_base)
    h_ot <- crossprod(model$map, h_bl)
    -unname(rbind(cbind(h_oo, h_ot), cbind(t(h_ot), h_tt)))
  }
  gradient <- function(theta) derivatives(theta)
  hessian <- function(theta) derivatives(theta, second = TRUE)
  gradient_hessian <- function(theta) {
    list(gradient = gradient(theta), hessian = hessian(theta))
  }
  to_par <- function(base, beta) {
    shifted <- base + sum(design$center * beta) - model$offset
    c(solve(model$map, shifted), beta * design$spread)
  }

  start <- if (is.null(warm)) {
    # A constant hazard at the crude event rate of the two arms together.
    rate <- max(sum(obs_a[[".status"]] >= 1L) + sum(obs_b[[".status"]] >= 1L),
                0.5) /
      sum(c(obs_a[[".time"]] - obs_a[[".delay_time"]],
            obs_b[[".time"]] - obs_b[[".delay_time"]]))
    at_middle <- drop(.eval_basis(model$spec, mean(model$spec$boundary)) %*%
                        exp(model$offset))
    c(log(rate / at_middle), numeric(n_base - 1L + n_beta))
  } else {
    to_par(warm$base, warm$beta)
  }
  unit <- rep(1, n_base + n_beta)
  if (smoothed) unit[2:n_base] <- 1 / max(model$smoothing_sd, 1)
  opt <- .surv_joint_optimize(start, negloglik, gradient, gradient_hessian,
                              warm = !is.null(warm), unit = unit)
  par <- opt$par
  beta <- par[n_base + seq_len(n_beta)] / design$spread
  base <- to_base(par) - sum(design$center * beta)
  at_par <- terms(par)
  list(base = base, beta = beta, par = par,
       loglik = sum(at_par$index) + sum(at_par$comparator),
       penalty = penalty(par), convergence = opt$convergence,
       at_bound = rep(FALSE, n_base + n_beta),
       negloglik = negloglik, gradient = gradient, hessian = hessian,
       terms = terms, to_par = to_par,
       to_original = .surv_joint_to_original(model, design$center,
                                             design$spread),
       time_scale = max(c(obs_a[[".time"]], obs_b[[".time"]])), model = model)
}

#' Choose the smoothing of a spline baseline shared by both arms
#'
#' As [.surv_smoothing_sd()] chooses it for one arm, over the shared-shape
#' likelihood. From a nearby fit, each fit starts from the fit already made
#' at the nearest smoothing, or from `warm`.
#' @inheritParams .surv_joint_fit_parametric
#' @param spec A basis from [.build_mspline_basis()].
#' @return The standard deviation, or `NULL` for a basis of one coefficient.
#' @noRd
.surv_joint_smoothing_sd <- function(obs_a, X_a, obs_b, X_int, spec,
                                     warm = NULL) {
  if (spec$n_scoef < 2L) return(NULL)
  no_fit <- -.Machine$double.xmax^0.5
  # The fits made so far, to start the next from.
  made <- new.env()
  made$fits <- list()
  log_posterior <- function(log_sd) {
    nearest <- warm
    if (!is.null(warm)) {
      candidates <- c(made$fits, list(warm))
      at <- vapply(candidates, function(f) log(f$model$smoothing_sd),
                   numeric(1))
      nearest <- candidates[[which.min(abs(at - log_sd))]]
    }
    fit <- .surv_joint_fit_spline(obs_a, X_a, obs_b, X_int,
                                  .surv_model_spline(spec, exp(log_sd)),
                                  warm = nearest)
    if (!identical(as.integer(fit$convergence), 0L) ||
          !is.finite(fit$loglik)) {
      return(no_fit)
    }
    made$fits[[length(made$fits) + 1L]] <- fit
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
    stop("The smoothed spline baseline shared by both arms could not be ",
         "fitted at any smoothing standard deviation: the likelihood has no ",
         "maximum, or a covariate is constant or repeats another.",
         call. = FALSE)
  }
  refined <- stats::optimize(
    log_posterior,
    interval = grid[c(max(best - 1L, 1L), min(best + 1L, length(grid)))],
    maximum = TRUE, tol = 0.01
  )
  exp(if (refined$objective >= on_grid[best]) refined$maximum else grid[best])
}

# Shape regression
#
# With `aux_regression`, mlumr()'s shapes depend on covariates, and the
# benchmarks fit the same model: one arm's likelihood, or the shared-shape
# likelihood of an index arm and a comparator averaged over its integration
# points, with the covariates `cols` in the shapes as well as in the linear
# predictor. A parametric distribution multiplies each ancillary parameter by
# `exp(z' gamma)` (flexsurv's `anc` model where flexsurv keeps the parameter
# on the log scale, mlumr()'s for the Gompertz shape and the generalized
# gamma's `Q`). A flexible baseline adds `z' B` to its log-ratio
# coefficients, each covariate's row of `B` a random walk over the basis
# index whose standardized steps carry a standard normal penalty, as the
# Bayesian model's `u_beta_aux` do, with the walk's SD `aux_sd` per SD of the
# covariate, chosen by .surv_anc_smoothing_sd(). The parameters are found by
# quasi-Newton steps, on the analytic gradient for a flexible baseline and
# on numerical derivatives for a parametric one.

#' The shifts of the shapes of rows `Zc` (the shape covariates, standardized)
#'
#' Parametric: one column per ancillary parameter, `Zc %*% G`. Flexible: one
#' column per spline coefficient, the log of the row's coefficients less
#' those of the baseline: `[0, z' B]` with the softmax's normalization, so
#' that the coefficients of every row sum to the baseline's.
#' @param g The coefficients: `G` by column, or the standardized steps of
#'   `B` by column.
#' @noRd
.surv_anc_la <- function(model, base, Zc, g, aux_sd = 1) {
  n_c <- ncol(Zc)
  if (is.null(model$spec)) {
    return(Zc %*% matrix(g, n_c, length(model$anc)))
  }
  B <- .surv_anc_la_steps(model, g, n_c, aux_sd)
  full <- cbind(0, Zc %*% B)
  b <- full + rep(base, each = nrow(full))
  top <- .row_max(b)
  lse <- top + log(.rowSums(exp(b - top), nrow(b), ncol(b)))
  full - lse + (max(base) + log(sum(exp(base - max(base)))))
}

#' The coefficients `B` of a flexible baseline's shape regression
#'
#' Each covariate's row the random walk `cumsum(u * w) * aux_sd` of its
#' standardized steps `u` on the basis's weights `w`.
#' @noRd
.surv_anc_la_steps <- function(model, g, n_c, aux_sd) {
  k <- model$n_base - 1L
  w <- .rw1_prior_weights(model$spec)
  U <- matrix(g, n_c, k)
  matrix(t(apply(U, 1L, function(u) cumsum(u * w) * aux_sd)), n_c, k)
}

#' The shifts of the shapes of new rows under a fit's shape regression
#'
#' `NULL` for a fit without one.
#' @param X_new Rows of the fit's design (the covariates, led by the
#'   comparator's column for a shared-shape fit).
#' @noRd
.surv_anc_shift <- function(fit, X_new) {
  a <- fit$anc
  if (is.null(a)) return(NULL)
  Xc <- X_new[, a$zcols, drop = FALSE]
  Zc <- sweep(sweep(Xc, 2L, a$center), 2L, a$spread, `/`)
  .surv_anc_la(fit$model, fit$base, Zc, a$g, a$aux_sd)
}

#' Fit a survival model whose shapes depend on covariates
#'
#' One arm (`obs`, `X`), or with `obs_b` and `X_int` the shared-shape model
#' of [.surv_joint_fit_parametric()]: the comparator's pseudo-patients each
#' a mean over the integration points, the comparator a shift of the linear
#' predictor. The covariates are centered and scaled for the optimizer; the
#' location coefficients are returned on the scale of `X`, and the shape
#' coefficients in `anc`, with the center and scale of their covariates.
#' @param cols The columns of `X` (and of `X_int`) the shapes depend on.
#' @param aux_sd For a flexible baseline, the SD of the random walk of each
#'   covariate's coefficients per SD of the covariate.
#' @param aux_scale The SD of each shape covariate that `aux_sd` is per, the
#'   IPD SDs [mlumr()] puts its prior on; `NULL` for the SDs of the fit's
#'   rows.
#' @param prepared The rows as [.surv_ml_data()] prepares them for `model`
#'   (with a shared-shape fit's comparator rows once per point), or `NULL`
#'   to prepare them here.
#' @return As [.surv_ml_fit()] returns, with `anc`: `cols`, `zcols` (their
#'   columns in the fit's design), `center`, `spread`, `g` (the shape
#'   coefficients, standardized), `coef` (parametric: a matrix of the
#'   coefficients per unit of each covariate, one column per ancillary
#'   parameter) and `aux_sd`.
#' @noRd
.surv_ml_fit_anc <- function(obs, X, model, cols, obs_b = NULL, X_int = NULL,
                             warm = NULL, aux_sd = 1, aux_scale = NULL,
                             prepared = NULL) {
  joint <- !is.null(obs_b)
  if (joint) {
    design <- .surv_joint_design(X, X_int)
    n_int <- nrow(X_int)
    n_a <- nrow(obs)
    n_b <- nrow(obs_b)
    rows <- .surv_joint_rows(obs, obs_b, n_int)
    Z <- rbind(design$Za,
               design$Zm[rep(seq_len(n_int), times = n_b), , drop = FALSE])
    center <- design$center
    spread <- design$spread
    zcols <- cols + 1L
  } else {
    rows <- obs
    center <- colMeans(X)
    spread <- vapply(seq_len(ncol(X)), function(j) stats::sd(X[, j]),
                     numeric(1))
    spread[!is.finite(spread) | spread == 0] <- 1
    Z <- sweep(sweep(X, 2L, center), 2L, spread, `/`)
    zcols <- cols
  }
  # The shape covariates on the scale the random walk's SD is per: their
  # IPD SDs when given, so that the penalty is mlumr()'s prior.
  anc_spread <- if (is.null(aux_scale)) spread[zcols] else aux_scale
  n <- nrow(rows)
  n_base <- model$n_base
  n_beta <- ncol(Z)
  spline <- !is.null(model$spec)
  smoothed <- !is.null(model$smoothing_sd)
  n_g <- length(cols) * (if (spline) n_base - 1L else length(model$anc))
  X_rows <- if (joint) {
    rbind(X, X_int[rep(seq_len(n_int), times = n_b), , drop = FALSE])
  } else {
    X
  }
  Zc <- sweep(sweep(X_rows[, cols, drop = FALSE], 2L, center[zcols]), 2L,
              anc_spread, `/`)
  # The rows' stretches of time with the baseline evaluated over them, which
  # depend on neither the parameters nor the smoothing: a search over the
  # smoothing passes them in once.
  prepared <- prepared %||% .surv_ml_data(rows, matrix(numeric(0), n, 0L),
                                          model)
  event <- prepared$event
  inside <- prepared$inside
  to_base <- function(theta) {
    own <- theta[seq_len(n_base)]
    if (smoothed) model$offset + drop(model$map %*% own) else own
  }
  g_of <- function(theta) theta[n_base + n_beta + seq_len(n_g)]
  row_ll <- function(theta) {
    base <- to_base(theta)
    lp <- drop(Z %*% theta[n_base + seq_len(n_beta)])
    la <- .surv_anc_la(model, base, Zc, g_of(theta), aux_sd)
    ll <- -prepared$certain$H(base, lp, la)
    if (any(event)) {
      ll[event] <- ll[event] +
        prepared$at_event$logh(base, lp[event], la[event, , drop = FALSE])
    }
    if (any(inside)) {
      w <- prepared$interval$H(base, lp[inside], la[inside, , drop = FALSE])
      ll[inside] <- ll[inside] +
        ifelse(w > log(2), log1p(-exp(-w)), log(-expm1(-w)))
    }
    ll
  }
  terms <- function(theta) {
    ll <- row_ll(theta)
    if (!joint) return(ll)
    L <- matrix(ll[n_a + seq_len(n_b * n_int)], nrow = n_int)
    top <- .row_max(t(L))
    top[!is.finite(top)] <- 0
    c(ll[seq_len(n_a)], top + log(colMeans(exp(L - rep(top, each = n_int)))))
  }
  penalty <- function(theta) {
    steps <- if (smoothed) theta[2:n_base] else numeric(0)
    sum(steps^2) / 2 + if (spline) sum(g_of(theta)^2) / 2 else 0
  }
  loglik <- function(theta) sum(terms(theta))
  undefined <- .Machine$double.xmax^0.5
  negloglik <- function(theta) {
    total <- loglik(theta) - penalty(theta)
    if (is.finite(total)) -total else undefined
  }
  # A flexible baseline's gradient, analytic. Each row's log likelihood
  # depends on the parameters through its log coefficients L_ik = base_k +
  # f_ik - lse_i + lse_0 (f_i = [0, z_i' B], lse_i = log sum_k exp(base_k +
  # f_ik), lse_0 that of the baseline) and its linear predictor. With A_ik
  # its derivative in L_ik and s_i = sum_k A_ik, the derivative in base_j is
  # sum_i A_ij - s_i p_ij + s_i q_j (p_i and q the softmax of base + f_i and
  # of base), and in f_ij it is A_ij - s_i p_ij; B is a running sum of the
  # standardized steps, so their derivatives are reversed running sums.
  gradient <- if (spline) function(theta) {
    base <- to_base(theta)
    lp <- drop(Z %*% theta[n_base + seq_len(n_beta)])
    g <- g_of(theta)
    la <- .surv_anc_la(model, base, Zc, g, aux_sd)
    rs <- function(m) .rowSums(m, nrow(m), ncol(m))
    C <- exp(la + rep(base, each = nrow(la)))
    er <- exp(lp)
    A <- -er * prepared$certain$increment * C
    d_lp <- -er * rs(prepared$certain$increment * C)
    if (any(event)) {
      be <- prepared$at_event$basis * C[event, , drop = FALSE]
      A[event, ] <- A[event, ] + be / rs(be)
      d_lp[event] <- d_lp[event] + 1
    }
    if (any(inside)) {
      ic <- er[inside] * prepared$interval$increment * C[inside, , drop = FALSE]
      w <- rs(ic)
      A[inside, ] <- A[inside, ] + ic / expm1(w)
      d_lp[inside] <- d_lp[inside] + .surv_interval_weight(w)
    }
    if (joint) {
      # A comparator pseudo-patient is the mean of its points: each point's
      # derivative weighs by its share of the mean.
      ll <- row_ll(theta)
      cmp <- n_a + seq_len(n_b * n_int)
      L <- matrix(ll[cmp], nrow = n_int)
      top <- .row_max(t(L))
      E <- exp(L - rep(top, each = n_int))
      wt <- c(rep(1, n_a), as.vector(E / rep(colSums(E), each = n_int)))
      A <- A * wt
      d_lp <- d_lp * wt
    }
    # The softmax of base + f_i is the row's coefficients over the sum of
    # the baseline's, which the normalization of `la` makes them.
    q <- exp(base - max(base))
    P <- C / (sum(q) * exp(max(base)))
    q <- q / sum(q)
    s_i <- rs(A)
    d_base <- .colSums(A, nrow(A), ncol(A)) -
      .colSums(s_i * P, nrow(P), ncol(P)) + sum(s_i) * q
    Fm <- (A - s_i * P)[, -1L, drop = FALSE]
    d_B <- crossprod(Zc, Fm)
    w <- .rw1_prior_weights(model$spec)
    d_u <- t(apply(d_B, 1L, function(v) rev(cumsum(rev(v))))) * aux_sd
    d_u <- matrix(d_u, ncol(Zc)) * rep(w, each = ncol(Zc))
    d_own <- if (smoothed) drop(crossprod(model$map, d_base)) else d_base
    steps <- if (smoothed) c(0, theta[2:n_base]) else numeric(n_base)
    out <- -unname(c(d_own - steps, drop(crossprod(Z, d_lp)),
                     as.vector(d_u) - g))
    if (all(is.finite(out))) out else numeric(length(out))
  }
  # A flexible baseline's Hessian of `negloglik`, analytic. The Jacobian of
  # row i's log coefficients L_i in the parameters is (I - 1 p_i') J_i +
  # 1 (q' M, 0, 0), J_i that of eta_i = base + f_i (M the baseline's map, the
  # shape steps entering f through the covariates and the running sums of
  # their weights). The row's curvature in (L_i, lp_i) is a diagonal plus a
  # term of rank one for an exact event (its hazard's shares) and one for an
  # interval (its cumulative hazard), and L is curved in eta through the
  # normalizations: -s_i (diag p_i - p_i p_i') in eta and s_i (diag q - q q')
  # in the baseline. A comparator pseudo-patient's mean adds the spread of
  # its points' gradients, as in .surv_joint_fit_parametric().
  hessian <- if (spline) function(theta) {
    base <- to_base(theta)
    lp <- drop(Z %*% theta[n_base + seq_len(n_beta)])
    g <- g_of(theta)
    la <- .surv_anc_la(model, base, Zc, g, aux_sd)
    rs <- function(m) .rowSums(m, nrow(m), ncol(m))
    K <- n_base
    p_all <- n_base + n_beta + n_g
    Mb <- if (smoothed) model$map else diag(K)
    C <- exp(la + rep(base, each = nrow(la)))
    er <- exp(lp)
    q <- exp(base - max(base))
    P <- C / (sum(q) * exp(max(base)))
    q <- q / sum(q)
    # The derivatives of each row's log likelihood in L and lp.
    A <- -er * prepared$certain$increment * C
    dd <- rs(A)
    cc <- A
    dg <- A
    d_lp <- dd
    pi_ev <- matrix(0, n, K)
    v_in <- matrix(0, n, K)
    r2 <- numeric(n)
    if (any(event)) {
      be <- prepared$at_event$basis * C[event, , drop = FALSE]
      pi_ev[event, ] <- be / rs(be)
      A[event, ] <- A[event, ] + pi_ev[event, ]
      dg[event, ] <- dg[event, ] + pi_ev[event, ]
      d_lp[event] <- d_lp[event] + 1
    }
    if (any(inside)) {
      # With v the row's increments by coefficient, w = sum(v) and the
      # shares s = v / w, the derivatives of log(1 - exp(-w)) enter as
      # g s (first, in L), curve s (mixed, in L and lp), curve (in lp) and
      # (curve - g) s s' (in L), g and curve those of
      # .surv_interval_curvature(), finite for every w.
      v <- er[inside] * prepared$interval$increment * C[inside, , drop = FALSE]
      w <- rs(v)
      k <- .surv_interval_curvature(w)
      s <- v / w
      v_in[inside, ] <- s
      r2[inside] <- k$curve - k$g
      A[inside, ] <- A[inside, ] + k$g * s
      dg[inside, ] <- dg[inside, ] + k$g * s
      cc[inside, ] <- cc[inside, ] + k$curve * s
      dd[inside] <- dd[inside] + k$curve
      d_lp[inside] <- d_lp[inside] + .surv_interval_weight(w)
    }
    wt <- rep(1, n)
    if (joint) {
      ll <- row_ll(theta)
      L <- matrix(ll[n_a + seq_len(n_b * n_int)], nrow = n_int)
      top <- .row_max(t(L))
      E <- exp(L - rep(top, each = n_int))
      wt <- c(rep(1, n_a), as.vector(E / rep(.colSums(E, n_int, n_b),
                                             each = n_int)))
    }
    # The Jacobian of eta_i (one n x p slice per coefficient k) and of lp.
    D <- aux_sd * .rw1_prior_weights(model$spec) *
      outer(seq_len(K - 1L), seq_len(K - 1L), `<=`)
    ib <- seq_len(n_base)
    ig <- n_base + n_beta + seq_len(n_g)
    Jeta <- lapply(seq_len(K), function(k) {
      out <- matrix(0, n, p_all)
      out[, ib] <- rep(Mb[k, ], each = n)
      if (k > 1L) out[, ig] <- kronecker(matrix(D[, k - 1L], 1L), Zc)
      out
    })
    Jlp <- matrix(0, n, p_all)
    Jlp[, n_base + seq_len(n_beta)] <- Z
    Peta <- Reduce(`+`, lapply(seq_len(K), function(k) P[, k] * Jeta[[k]]))
    q_map <- matrix(0, n, p_all)
    q_map[, ib] <- rep(drop(q %*% Mb), each = n)
    JL <- lapply(seq_len(K), function(k) Jeta[[k]] - Peta + q_map)
    cp <- function(a, w, b = a) crossprod(a, w * b)
    H <- matrix(0, p_all, p_all)
    G <- d_lp * Jlp
    Jpi <- matrix(0, n, p_all)
    Jv <- matrix(0, n, p_all)
    JC <- matrix(0, n, p_all)
    for (k in seq_len(K)) {
      H <- H + cp(JL[[k]], wt * dg[, k])
      G <- G + A[, k] * JL[[k]]
      Jpi <- Jpi + pi_ev[, k] * JL[[k]]
      Jv <- Jv + v_in[, k] * JL[[k]]
      JC <- JC + cc[, k] * JL[[k]]
      H <- H - cp(Jeta[[k]], wt * rs(A) * P[, k])
    }
    s_i <- rs(A)
    H <- H - cp(Jpi, wt) + cp(Jv, wt * r2) + cp(Peta, wt * s_i) +
      cp(JC, wt, Jlp) + cp(Jlp, wt, JC) + cp(Jlp, wt * dd)
    H[ib, ib] <- H[ib, ib] +
      sum(wt * s_i) * crossprod(Mb, (diag(q, K) - tcrossprod(q)) %*% Mb)
    if (joint) {
      block <- c(seq_len(n_a), n_a + rep(seq_len(n_b), each = n_int))
      H <- H + cp(G, wt) - crossprod(rowsum(wt * G, block))
    }
    pen <- numeric(p_all)
    if (smoothed) pen[2:n_base] <- 1
    pen[ig] <- 1
    -H + diag(pen, p_all)
  }
  start <- if (!is.null(warm$anc) && length(warm$par) == n_base + n_beta + n_g) {
    warm$par
  } else if (joint) {
    c(model$init(.surv_joint_rows(obs, obs_b, 1L),
                 rbind(design$Za, matrix(colMeans(design$Zm), n_b, n_beta,
                                         byrow = TRUE))), numeric(n_g))
  } else {
    c(model$init(obs, Z), numeric(n_g))
  }
  # Quasi-Newton steps; Newton steps on the analytic curvature were slower
  # here, each costing more than the steps they save.
  opt <- tryCatch(
    stats::optim(start, negloglik, gradient, method = "BFGS",
                 control = list(maxit = 2000L, reltol = 1e-12)),
    error = function(e) list(par = start, convergence = 99L)
  )
  par <- opt$par
  if (!(negloglik(par) < undefined)) opt$convergence <- 98L
  base <- to_base(par)
  beta <- par[n_base + seq_len(n_beta)] / spread
  base[model$lp_base] <- base[model$lp_base] - sum(center * beta)
  n_par <- n_base + n_beta + n_g
  to_original <- diag(n_par)
  if (smoothed) to_original[seq_len(n_base), seq_len(n_base)] <- model$map
  columns <- n_base + seq_len(n_beta)
  to_original[cbind(columns, columns)] <- 1 / spread
  to_original[model$lp_base, columns] <- rep(-center / spread,
                                             each = length(model$lp_base))
  g <- g_of(par)
  list(base = base, beta = beta, par = par, loglik = loglik(par),
       penalty = penalty(par), convergence = opt$convergence,
       at_bound = rep(FALSE, n_par), negloglik = negloglik, gradient = gradient,
       hessian = hessian, to_original = to_original,
       time_scale = max(c(obs[[".time"]], obs_b[[".time"]])), model = model,
       anc = list(cols = cols, zcols = zcols, center = center[zcols],
                  spread = anc_spread, g = g, aux_sd = aux_sd,
                  coef = if (spline) {
                    .surv_anc_la_steps(model, g, length(cols), aux_sd) /
                      anc_spread
                  } else {
                    matrix(g, length(cols), length(model$anc)) / anc_spread
                  }))
}

#' Choose the random walk SD of a flexible baseline's shape regression
#'
#' As [.surv_smoothing_sd()] chooses the baseline's: the value at which the
#' posterior of the SD is largest, with the other parameters integrated out
#' by Laplace's approximation and the prior the default of [mlumr()],
#' half-normal(0, 1) on the SD per IPD SD of each covariate
#' ([default_prior_aux_reg_smooth()]): the penalized likelihood at its
#' maximum, less half the log determinant of its curvature in the parameters
#' the fit is made in (the shape steps standardized), less `sd^2 / 2`. One SD
#' serves every shape covariate. The curvature is taken numerically.
#' @inheritParams .surv_ml_fit_anc
#' @return The SD.
#' @noRd
.surv_anc_smoothing_sd <- function(obs, X, model, cols, obs_b = NULL,
                                   X_int = NULL, aux_scale = NULL,
                                   warm = NULL) {
  no_fit <- -.Machine$double.xmax^0.5
  rows <- if (is.null(obs_b)) obs else .surv_joint_rows(obs, obs_b, nrow(X_int))
  prepared <- .surv_ml_data(rows, matrix(numeric(0), nrow(rows), 0L), model)
  # Each fit starts from the last one that converged, which is near.
  last <- new.env()
  last$fit <- warm
  log_posterior <- function(log_sd) {
    fit <- .surv_ml_fit_anc(obs, X, model, cols, obs_b = obs_b, X_int = X_int,
                            warm = last$fit, aux_sd = exp(log_sd),
                            aux_scale = aux_scale, prepared = prepared)
    if (!identical(as.integer(fit$convergence), 0L) ||
          !is.finite(fit$loglik)) {
      return(no_fit)
    }
    last$fit <- fit
    information <- if (is.null(fit$hessian)) {
      stats::optimHess(fit$par, fit$negloglik, fit$gradient)
    } else {
      fit$hessian(fit$par)
    }
    root <- tryCatch(chol((information + t(information)) / 2),
                     error = function(e) NULL)
    if (is.null(root)) return(no_fit)
    fit$loglik - fit$penalty - sum(log(diag(root))) - exp(2 * log_sd) / 2
  }
  grid <- log(10^seq(-2, 1, by = 0.5))
  on_grid <- vapply(grid, log_posterior, numeric(1))
  best <- which.max(on_grid)
  if (on_grid[best] <= no_fit) {
    stop("The shape regression of the flexible baseline could not be fitted ",
         "at any smoothing standard deviation.", call. = FALSE)
  }
  refined <- stats::optimize(
    log_posterior,
    interval = grid[c(max(best - 1L, 1L), min(best + 1L, length(grid)))],
    maximum = TRUE, tol = 0.01
  )
  exp(if (refined$objective >= on_grid[best]) refined$maximum else grid[best])
}
