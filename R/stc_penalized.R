# The penalized (Firth / Jeffreys) fit of the binary outcome model of stc(),
# and the maximum likelihood fit where glm() misses the maximum.

#' Fit a binary model by Fisher scoring, with the interface of glm.fit()
#'
#' Passed to `glm()` as its `method`, so the result is a `glm` that
#' `predict()`, `vcov()` and `summary()` read as any other. The slopes
#' maximize the likelihood penalized by Jeffreys' prior,
#' `l(beta) + 0.5 log det(X' W X)`, with `W` the weights of the expected
#' information; for the logit link that is Firth's bias-reducing penalty.
#' The intercept is then estimated again with the slopes held fixed, by
#' maximum likelihood, because the penalty also draws the predicted
#' probabilities toward the middle, and stc() averages them. Where every
#' patient has the event, or none has, that likelihood has no finite maximum
#' and the intercept takes the one-parameter penalized fit.
#'
#' The model is fitted on an orthonormal basis of the design, so the units of
#' the covariates do not matter. The `qr` of the result is that of
#' `sqrt(W) X` at the estimate, which makes `vcov()` the inverse expected
#' information.
#' @param x,y,offset,family,intercept As [stats::glm.fit()] takes them, with
#'   `y` 0 or 1 for each patient.
#' @param penalized `FALSE` maximizes the likelihood itself, which is concave
#'   for the three links.
#' @param refit_intercept Estimate the intercept again; `FALSE` gives the
#'   plain penalized fit.
#' @param ... The other arguments of [stats::glm.fit()], which `glm()` passes
#'   at their defaults: weights, starting values and `control`. Not used.
#' @noRd
.stc_scoring_fit <- function(x, y, offset = NULL, family = binomial(),
                             intercept = TRUE, penalized = TRUE,
                             refit_intercept = penalized, ...) {
  x <- as.matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  link <- family$link
  if (is.null(offset)) offset <- rep(0, n)
  # The tolerance of glm.fit().
  basis <- qr(x, tol = 1e-11)
  if (basis$rank < p) .stc_stop_aliased()
  z <- qr.Q(basis) * sqrt(n)
  fit <- .stc_jeffreys_scoring(z, y, offset, link, penalized)
  # The penalized likelihood of a small data set can have several local
  # maxima, under the cloglog link above all, so scoring starts again from
  # points on either side of the maximum found, and the highest one reached
  # is kept.
  for (move in if (penalized) c(-1.5, 1.5)) {
    for (j in seq_len(p)) {
      start <- fit$coef
      start[[j]] <- start[[j]] + move
      again <- .stc_jeffreys_scoring(z, y, offset, link, start = start)
      if (again$converged && again$objective > fit$objective + 1e-8) {
        fit <- again
      }
    }
  }
  beta <- backsolve(qr.R(basis), fit$coef * sqrt(n))
  converged <- fit$converged
  iter <- fit$iter
  one <- match("(Intercept)", colnames(x))
  if (refit_intercept && !is.na(one)) {
    slopes <- offset + drop(x[, -one, drop = FALSE] %*% beta[-one])
    fit <- .stc_jeffreys_scoring(x[, one, drop = FALSE], y, slopes, link,
                                 penalized = all(y == y[[1L]]),
                                 start = beta[[one]])
    beta[[one]] <- fit$coef
    converged <- converged && fit$converged
    iter <- iter + fit$iter
  }
  names(beta) <- colnames(x)
  eta <- drop(x %*% beta) + offset
  final <- .stc_binary_terms(eta, y, link)
  w <- exp(final$log_w)
  mu <- family$linkinv(eta)
  # No pivoting: the design has full rank.
  information <- qr(sqrt(w) * x, tol = 0)
  deviance <- -2 * final$loglik
  R <- qr.R(information)
  dimnames(R) <- list(colnames(x), colnames(x))
  list(coefficients = beta, residuals = (y - mu) / family$mu.eta(eta),
       fitted.values = mu, effects = NULL, R = R, rank = p,
       qr = structure(c(information[c("qr", "rank", "qraux", "pivot")],
                        tol = 1e-11), class = "qr"),
       family = family, linear.predictors = eta, deviance = deviance,
       aic = deviance + 2 * p,
       null.deviance = sum(family$dev.resids(y, rep(mean(y), n), rep(1, n))),
       iter = iter, weights = w, prior.weights = rep(1, n),
       df.residual = n - p, df.null = n - as.integer(intercept), y = y,
       converged = converged, boundary = FALSE)
}

#' Fisher scoring on a binary log likelihood, penalized or not
#'
#' The penalized score is `sum_i z_i (d l_i / d eta + 0.5 h_i d log w_i / d
#' eta)`, with `h_i` the leverages of `sqrt(W) Z`. A step is halved until the
#' objective does not fall.
#' @param z The design, well scaled and of full rank.
#' @param start Starting coefficients; by default those of one common
#'   probability before the offset.
#' @return A list of `coef`, `converged`, `iter` and `objective`.
#' @noRd
.stc_jeffreys_scoring <- function(z, y, offset, link, penalized = TRUE,
                                  start = NULL) {
  state <- function(coef) {
    out <- .stc_binary_terms(drop(z %*% coef) + offset, y, link)
    out$objective <- -Inf
    # Relative to the largest weight, so that small weights do not underflow.
    top <- max(out$log_w)
    if (!is.finite(top)) return(out)
    weighted <- exp((out$log_w - top) / 2) * z
    # Where the weights leave fewer rows than coefficients, the rounding
    # error in the last pivots would pass for a determinant.
    decomposed <- qr(weighted, tol = 1e-13)
    if (decomposed$rank < ncol(z)) return(out)
    R <- qr.R(decomposed)
    log_det <- 2 * sum(log(abs(diag(R)))) + ncol(z) * top
    if (!is.finite(log_det)) return(out)
    out$objective <- out$loglik
    if (penalized) {
      out$objective <- out$loglik + 0.5 * log_det
      # A row whose weight underflows has no leverage, however steep its
      # weight.
      h <- colSums(backsolve(R, t(weighted), transpose = TRUE)^2)
      out$score <- out$score + ifelse(h > 0, 0.5 * h * out$d_log_w, 0)
    }
    half <- backsolve(R, crossprod(z, out$score), transpose = TRUE)
    out$step <- drop(backsolve(R, half)) / exp(top)
    # The step's length in standard errors.
    out$length <- sqrt(sum(half^2) / exp(top))
    out
  }
  coef <- start
  if (is.null(coef)) {
    # The smoothed common probability, at the largest offset: above it a
    # long follow-up can leave a patient without an event no likelihood.
    p <- (sum(y) + 0.5) / (length(y) + 1)
    coef <- qr.coef(qr(z), rep(link_fun(p, link) - max(offset), length(y)))
  }
  now <- state(coef)
  for (iter in seq_len(10000L)) {
    if (!is.finite(now$objective) || !all(is.finite(now$step))) break
    if (now$length < 1e-9) {
      return(list(coef = coef, converged = TRUE, iter = iter,
                  objective = now$objective))
    }
    # Where the objective is flat to rounding, a step has to bring the
    # maximum nearer, or scoring that overshoots would cycle around it.
    flat <- 1e-11 * (1 + abs(now$objective))
    for (halving in 0:60) {
      proposed <- state(coef + now$step / 2^halving)
      gain <- proposed$objective - now$objective
      better <- isTRUE(gain > flat) ||
        (isTRUE(gain >= -flat) && proposed$length < now$length)
      if (better) break
    }
    if (!better) break
    coef <- coef + now$step / 2^halving
    now <- proposed
  }
  list(coef = coef, converged = FALSE, iter = iter,
       objective = now$objective)
}

#' Each patient's log likelihood, score and log information weight
#'
#' Formed from the log probabilities, so a probability that underflows keeps
#' its derivative.
#' @return A list of `loglik` (summed), `score` (`d l_i / d eta`), `log_w`,
#'   the log of `g^2 / (p q)`, and `d_log_w`, its derivative in `eta`.
#' @noRd
.stc_binary_terms <- function(eta, y, link) {
  lp <- .binary_log_probs(eta, link)
  if (link == "logit") {
    d_log_p <- exp(lp$nonevent)
    d_log_q <- -exp(lp$event)
    log_w <- lp$event + lp$nonevent
    d_log_w <- d_log_p + d_log_q
  } else if (link == "probit") {
    log_phi <- stats::dnorm(eta, log = TRUE)
    d_log_p <- exp(log_phi - lp$event)
    d_log_q <- -exp(log_phi - lp$nonevent)
    log_w <- 2 * log_phi - lp$event - lp$nonevent
    d_log_w <- -2 * eta - d_log_p - d_log_q
  } else {
    d_log_q <- -exp(eta)
    d_log_p <- exp(eta + d_log_q - lp$event)
    log_w <- 2 * eta + d_log_q - lp$event
    d_log_w <- 2 + d_log_q - d_log_p
  }
  list(loglik = sum(ifelse(y == 1, lp$event, lp$nonevent)),
       score = ifelse(y == 1, d_log_p, d_log_q), log_w = log_w,
       d_log_w = d_log_w)
}

#' Say that the outcome models are penalized, and which data are separated
#' @param separation The separation status of each model, named by what it is
#'   a model of; `NULL` when it differs between imputations.
#' @param imputations For a result pooled over imputations, each one's
#'   `separation`, read when `separation` is `NULL`.
#' @noRd
.print_stc_penalty <- function(separation, imputations = NULL) {
  if (is.null(separation) && length(imputations)) {
    names(imputations) <- paste("imputation", seq_along(imputations))
    separation <- unlist(imputations, recursive = FALSE)
  }
  cat("Outcome model: penalized likelihood (penalty = \"firth\").\n")
  having <- function(status) {
    names(Filter(function(s) identical(s$status, status), separation))
  }
  separated <- having("separated")
  if (length(separated)) {
    cat("Separation: the outcomes are separated in ",
        paste(separated, collapse = ", "), ". The data set no upper limit to ",
        "the size of the\nseparating coefficients there; the penalty sets it.\n",
        sep = "")
  }
  unknown <- having("unknown")
  if (length(unknown)) {
    cat("Separation: not checked in ", paste(unknown, collapse = ", "),
        " (the exact check did not run).\n", sep = "")
  }
}
