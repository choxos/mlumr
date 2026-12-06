# Maximum likelihood for one arm's survival model, for the frequentist
# benchmarks.
#
# flexsurv::flexsurvreg() fits the parametric distributions to right-censored
# data, to delayed entry, or to interval censoring, but not to delayed entry
# together with left or interval censoring, and it has no M-spline or
# piecewise-exponential baseline. mlumr() takes all of those, so the
# benchmarks need a likelihood that does too. It is written once here, over a
# baseline model that says what the log hazard and the cumulative hazard are.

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
  location <- match(def$location, def$pars)
  natural <- function(base, lp) {
    stats::setNames(lapply(seq_along(def$pars), function(j) {
      def$inv.transforms[[j]](base[j] + if (j == location) lp else 0)
    }), def$pars)
  }
  list(
    n_base = length(def$pars),
    kinks = numeric(0),
    at = function(times) {
      list(
        logh = function(base, lp) {
          log(do.call(hazard, c(list(times), natural(base, lp))))
        },
        H = function(base, lp) {
          do.call(cumhaz, c(list(times), natural(base, lp)))
        }
      )
    },
    # flexsurvreg() on the nearest right-censored data: a left- or
    # interval-censored time becomes an event at the middle of its interval,
    # and the entry times are dropped.
    init = function(obs, X) {
      inside <- obs$.status >= 2L
      lower <- ifelse(obs$.status == 3L, obs$.start_time, obs$.delay_time)
      dat <- data.frame(
        .t = ifelse(inside, (lower + obs$.time) / 2, obs$.time),
        .e = as.integer(obs$.status >= 1L), X, check.names = FALSE
      )
      rhs <- Reduce(function(left, right) call("+", left, right),
                    c(list(1), lapply(colnames(X), as.name)))
      form <- stats::as.formula(
        call("~", quote(survival::Surv(.t, .e)), rhs), env = parent.frame()
      )
      start <- flexsurv::flexsurvreg(form, data = dat, dist = dist_fs)
      unname(start$res.t[, "est"])
    },
    natural_base = function(base) unlist(natural(base, 0))
  )
}

#' An M-spline or piecewise-exponential baseline hazard
#'
#' The baseline of `distribution = "mspline"` (degree 3) and `"pexp"`
#' (degree 0) in [mlumr()]: the hazard is `exp(x' beta)` times a nonnegative
#' combination of the basis functions. The coefficients are optimized on the
#' log scale without the smoothing prior of the Bayesian model, so this is
#' the unpenalized fit of the same basis; a coefficient may go to zero.
#' @param spec A basis from [.build_mspline_basis()].
#' @return A baseline model for [.surv_ml_fit()].
#' @noRd
.surv_model_spline <- function(spec) {
  list(
    n_base = spec$n_scoef,
    # The hazard, or one of its derivatives, jumps at an internal knot.
    kinks = c(spec$internal, spec$boundary[2]),
    at = function(times) {
      basis <- .eval_basis(spec, times)
      ibasis <- .eval_basis(spec, times, integral = TRUE)
      list(
        logh = function(base, lp) log(drop(basis %*% exp(base))) + lp,
        H = function(base, lp) exp(lp) * drop(ibasis %*% exp(base)),
        # Derivatives in the log coefficients, one row per time.
        dlogh = function(base, lp) {
          weighted <- sweep(basis, 2L, exp(base), `*`)
          weighted / rowSums(weighted)
        },
        dH = function(base, lp) {
          exp(lp) * sweep(ibasis, 2L, exp(base), `*`)
        }
      )
    },
    # A constant hazard at the crude event rate.
    init = function(obs, X) {
      rate <- max(sum(obs$.status >= 1L), 0.5) /
        sum(obs$.time - obs$.delay_time)
      middle <- .eval_basis(spec, mean(spec$boundary))
      c(rep(log(rate / sum(middle)), spec$n_scoef), numeric(ncol(X)))
    }
  )
}

#' Fit one arm's survival model by maximum likelihood
#'
#' The likelihood of [mlumr()]'s survival models: an event contributes its
#' density, a right-censored time its survival, a left- or interval-censored
#' time the probability of its interval, and every patient is conditioned on
#' surviving to the entry time. A left-censored time under delayed entry lies
#' between the entry time and the recorded time.
#' @param obs A data frame with `.time`, `.start_time`, `.delay_time` and
#'   `.status` (0 right-censored, 1 event, 2 left-censored, 3
#'   interval-censored).
#' @param X The covariate matrix, without an intercept; it may have no
#'   columns.
#' @param model A baseline model from [.surv_model_parametric()] or
#'   [.surv_model_spline()].
#' @return A list of the estimates (`base`, `beta`), the maximized log
#'   likelihood, the optimizer's convergence code and the model.
#' @noRd
.surv_ml_fit <- function(obs, X, model) {
  n <- nrow(obs)
  n_base <- model$n_base
  n_beta <- ncol(X)
  event <- obs$.status == 1L
  inside <- obs$.status >= 2L
  lower_time <- ifelse(obs$.status == 3L, obs$.start_time, obs$.delay_time)
  at_event <- model$at(obs$.time[event])
  at_time <- model$at(obs$.time)
  at_lower <- model$at(lower_time)
  at_delay <- model$at(obs$.delay_time)

  parts <- function(theta) {
    base <- theta[seq_len(n_base)]
    lp <- if (n_beta > 0L) {
      drop(X %*% theta[n_base + seq_len(n_beta)])
    } else {
      numeric(n)
    }
    H_time <- at_time$H(base, lp)
    H_lower <- at_lower$H(base, lp)
    H_delay <- at_delay$H(base, lp)
    list(base = base, lp = lp, H_time = H_time, H_lower = H_lower,
         H_delay = H_delay, width = H_time - H_lower)
  }
  negloglik <- function(theta) {
    p <- parts(theta)
    ll <- -p$H_time
    ll[event] <- ll[event] + at_event$logh(p$base, p$lp[event])
    ll[inside] <- -p$H_lower[inside] + log(-expm1(-p$width[inside]))
    total <- sum(ll + p$H_delay)
    # The optimizers need a finite value where the likelihood is undefined.
    if (is.finite(total)) -total else .Machine$double.xmax^0.5
  }
  # For a proportional-hazards baseline that supplies its derivatives.
  gradient <- function(theta) {
    p <- parts(theta)
    ratio <- ifelse(inside, 1 / expm1(p$width), 0)
    w_time <- ifelse(inside, ratio, -1)
    w_lower <- ifelse(inside, -(1 + ratio), 0)
    d_base <- colSums(at_event$dlogh(p$base, p$lp[event])) +
      drop(crossprod(at_time$dH(p$base, p$lp), w_time)) +
      drop(crossprod(at_lower$dH(p$base, p$lp), w_lower)) +
      colSums(at_delay$dH(p$base, p$lp))
    d_lp <- event + w_time * p$H_time + w_lower * p$H_lower + p$H_delay
    -unname(c(d_base, drop(crossprod(X, d_lp))))
  }

  start <- model$init(obs, X)
  has_gradient <- !is.null(at_time$dH)
  lower <- rep(-Inf, n_base + n_beta)
  opt <- if (has_gradient) {
    # A coefficient with no events under its basis function goes to zero;
    # the bound keeps its logarithm finite.
    lower[seq_len(n_base)] <- start[seq_len(n_base)] - 30
    stats::optim(start, negloglik, gradient, method = "L-BFGS-B",
                 lower = lower, control = list(maxit = 2000L, factr = 1e4))
  } else {
    stats::optim(start, negloglik, method = "BFGS",
                 control = list(maxit = 1000L, reltol = 1e-12))
  }
  list(base = opt$par[seq_len(n_base)],
       beta = opt$par[n_base + seq_len(n_beta)],
       par = opt$par, loglik = -opt$value, convergence = opt$convergence,
       # Parameters the optimizer left on their bound.
       at_bound = opt$par <= lower + 1e-6,
       negloglik = negloglik,
       gradient = if (has_gradient) gradient,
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

#' Covariance matrix of a likelihood fit, required to exist
#'
#' From the observed information. A parameter on its bound is a spline
#' coefficient estimated as zero, which is a maximum of the unpenalized
#' likelihood, so the curvature is taken in the others; its rows are `NA`.
#' @noRd
.surv_ml_covariance <- function(fit, arm) {
  free <- !fit$at_bound
  hessian <- stats::optimHess(fit$par, fit$negloglik, fit$gradient)
  hessian <- (hessian + t(hessian))[free, free, drop = FALSE] / 2
  ev <- tryCatch(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  if (anyNA(ev) || min(ev) <= 0) {
    stop("The survival fit for the ", arm, " arm has no positive definite ",
         "information matrix, so the optimizer did not stop at a maximum.",
         call. = FALSE)
  }
  covariance <- matrix(NA_real_, length(fit$par), length(fit$par))
  covariance[free, free] <- solve(hessian)
  covariance
}

#' Restricted mean survival and cumulative hazard of a fitted arm
#'
#' The survival function is averaged over the rows of `X_new` (one row with
#' no covariates), and its integral up to the horizon is taken piece by piece
#' between the points where the baseline is not smooth.
#' @param fit A fit from [.surv_ml_fit()].
#' @param X_new Covariate matrix to standardize over.
#' @param horizon The restriction time.
#' @return A list of `rmst` and `cumhaz`, the latter at the horizon.
#' @noRd
.surv_ml_standardize <- function(fit, X_new, horizon) {
  lp <- if (length(fit$beta) > 0L) drop(X_new %*% fit$beta) else 0
  n_x <- length(lp)
  log_surv <- function(times) {
    H <- fit$model$at(rep(times, each = n_x))$H(
      fit$base, rep(lp, times = length(times))
    )
    apply(matrix(-H, nrow = n_x), 2L, .weighted_log_mean_exp)
  }
  kinks <- fit$model$kinks
  breaks <- c(0, kinks[kinks > 0 & kinks < horizon], horizon)
  pieces <- vapply(seq_len(length(breaks) - 1L), function(j) {
    stats::integrate(function(times) exp(log_surv(times)), breaks[j],
                     breaks[j + 1L], rel.tol = 1e-8)$value
  }, numeric(1))
  list(rmst = sum(pieces), cumhaz = -log_surv(horizon))
}
