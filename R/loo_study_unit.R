# The study unit of LOO and WAIC under hierarchical intercepts
#
# A study's stored terms condition on its realized intercepts. The study
# unit integrates them over the between-study distribution instead: for a
# draw psi of every parameter the fit keeps, with z_mu[a] the standardized
# deviation of arm a,
#
#   L_j(psi) = prod over the arms a of j of
#              integral phi(z) exp{ sum over the rows i of a of
#                                   l_i(mu_0 + d_trt[t(a)] + tau z, psi) } dz,
#
# one dimension per arm, since the z_mu are independent a priori and every
# row's term reads its own arm's intercept only (`mu[mu_ipd[i]]` through the
# unrotated intercept columns of `Xq_ipd`, `mu[mu_agd[k]]` for an aggregate
# row, in the binary, normal and count programs alike). The row terms at any
# z are the program's own generated quantities at the draw with `z_mu`
# replaced, through the helpers of moment matching; no likelihood is written
# in R. Setting every arm's `z_mu` to its own node gives every row's term at
# that node for its arm in one pass of the program over the draws.

#' Gauss-Hermite nodes and log weights for the weight `exp(-x^2)`
#'
#' Golub and Welsch (1969): the nodes are the eigenvalues of the Jacobi
#' matrix of the Hermite polynomials, the weights `sqrt(pi)` times the
#' squared first components of its eigenvectors.
#' @noRd
.gauss_hermite <- function(n) {
  k <- seq_len(n - 1L)
  jac <- matrix(0, n, n)
  jac[cbind(k, k + 1L)] <- jac[cbind(k + 1L, k)] <- sqrt(k / 2)
  e <- eigen(jac, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], log_w = 0.5 * log(pi) + 2 * log(abs(e$vectors[1L, o])))
}

#' The number of Gauss-Hermite nodes of the study unit
#'
#' Fixed and internal. On fitted models of every family (normal, binary
#' under the logit and probit links, Poisson, negative binomial, binary
#' patients with Poisson rows), with the rule centered and scaled as
#' `.integrate_arms()` does, every study's summed term moves by less than
#' 1e-6 from 9 nodes on and by less than 1e-11 from 17 on. A sparse binary
#' arm (two events in 30 patients) is skewed and needs more: its log
#' integral is within 2e-7 of `stats::integrate()` at 17 nodes and 3e-9 at
#' 25, at eight more passes of the program.
#' @noRd
.study_unit_nodes <- 25L

#' Log of the integral of each arm's likelihood over its intercept
#'
#' For each draw `d` and arm `a`, `log integral phi(z) exp(h(z)) dz`, where
#' `h(z)` is the arm's log likelihood at the intercept `m[d, a] + tau[d] z`.
#' The integrand's mass sits near the arm's own posterior intercept, which
#' may lie far in the tail of `phi` when the arm informs its intercept well,
#' so the rule is placed on the integrand, not on `phi`: from a start on the
#' intercept scale, a central difference of `h` at a spacing gives its slope
#' `g` and curvature `c`, the Gaussian `exp(g mu - c mu^2 / 2)` times the
#' between-study density is a normal in `z` with mean
#' `tau (g + c (e - m)) / (1 + tau^2 c)` and SD `1 / sqrt(1 + tau^2 c)`, and
#' the next expansion point and spacing are that mean and SD (a negative
#' curvature is read as zero, which leaves the SD of `phi`). The slope's
#' sign at each expansion point brackets the mode, and a step that leaves
#' the bracket, as a step from a flat tail of the likelihood does, is
#' replaced by its midpoint. Once no mean is more than a tenth of its SD
#' from its expansion point, or after twelve rounds of three passes each,
#' `n_nodes` Gauss-Hermite nodes are placed at that mean and SD, and the
#' weighted terms are summed on the log scale.
#' @param arm_ll A function of a draws by arms matrix `Z` giving each arm's
#'   log likelihood with its intercept at `m + tau Z`, a matrix of the same
#'   shape; one call is one pass of the program over the draws.
#' @param m Draws by arms: each arm's treatment mean `mu_0 + d_trt[t(a)]`.
#' @param tau Between-study SD, one per draw.
#' @param start,spacing Per arm, the first expansion point and spacing on
#'   the intercept scale: the mean and SD of the arm's realized intercepts.
#' @param n_nodes Number of Gauss-Hermite nodes.
#' @return Draws by arms, with attribute `passes`.
#' @noRd
.integrate_arms <- function(arm_ll, m, tau, start, spacing,
                            n_nodes = .study_unit_nodes) {
  n_draws <- nrow(m)
  n_arms <- ncol(m)
  tau_m <- matrix(tau, n_draws, n_arms)
  e <- matrix(start, n_draws, n_arms, byrow = TRUE)
  floor_of <- function(x) 1e-4 * pmax(1, abs(x))
  dl <- pmax(matrix(spacing, n_draws, n_arms, byrow = TRUE), floor_of(e))
  ll_at <- function(mu) arm_ll((mu - m) / tau_m)
  passes <- 0L
  # The mode of the integrand lies between `lo` and `hi`, where its slope
  # was seen positive and negative.
  lo <- matrix(-Inf, n_draws, n_arms)
  hi <- matrix(Inf, n_draws, n_arms)
  for (round in seq_len(12L)) {
    l0 <- ll_at(e)
    lp <- ll_at(e + dl)
    lm <- ll_at(e - dl)
    passes <- passes + 3L
    g <- (lp - lm) / (2 * dl)
    cc <- -(lp - 2 * l0 + lm) / dl^2
    g[!is.finite(g) | !is.finite(cc)] <- 0
    cc[!is.finite(cc) | cc < 0] <- 0
    target <- tau_m * (g + cc * (e - m)) / (1 + tau_m^2 * cc)
    s <- 1 / sqrt(1 + tau_m^2 * cc)
    z_e <- (e - m) / tau_m
    zc <- target
    if (max(abs(target - z_e) / s) < 0.1) break
    up <- tau_m * g > z_e
    lo[up] <- pmax(lo[up], z_e[up])
    hi[!up] <- pmin(hi[!up], z_e[!up])
    # A Newton step that leaves the bracket overshot the mode, as it does
    # from a flat tail of the likelihood; the bracket is halved instead.
    mid <- (lo + hi) / 2
    zc <- ifelse((target >= lo & target <= hi) | !is.finite(mid), target, mid)
    e <- m + tau_m * zc
    dl <- pmax(tau_m * s, floor_of(e))
  }
  rule <- .gauss_hermite(n_nodes)
  terms <- array(NA_real_, c(n_draws, n_arms, n_nodes))
  for (k in seq_len(n_nodes)) {
    zk <- zc + sqrt(2) * s * rule$x[k]
    h <- arm_ll(zk)
    h[is.nan(h)] <- -Inf
    terms[, , k] <- rule$log_w[k] + rule$x[k]^2 + h - zk^2 / 2
  }
  passes <- passes + n_nodes
  top <- apply(terms, c(1L, 2L), max)
  sums <- apply(exp(terms - as.vector(top)), c(1L, 2L), sum)
  out <- log(sqrt(2) * s) - 0.5 * log(2 * pi) + top + log(sums)
  attr(out, "passes") <- passes
  out
}

#' Does the study unit of a fit integrate the study intercepts?
#' @noRd
.integrates_study <- function(object) {
  .is_network_data(object$data) &&
    identical(object$layout$intercepts, "hierarchical")
}

#' The integrated log likelihood of each study, stored draws
#'
#' Binds the fit's program, requires it to reproduce the stored pointwise
#' terms at the stored draws (the anchor of moment matching), and returns
#' `.study_integrated()` at the stored draws. Refusals name `caller`.
#' @param units `.log_lik_units(object, "study")`.
#' @return Draws by studies, in the order of `units$groups`.
#' @noRd
.study_log_lik_integrated <- function(object, units, caller) {
  .with_program_use(caller, {
    model <- .loo_mm_model(object)
    upars <- .loo_mm_unconstrain(model, .loo_mm_draws(object, model))
    .loo_mm_anchor(.loo_mm_log_lik(model, object, upars), units$log_lik,
                   model$program)
    .study_integrated(model, object, upars)
  })
}

#' Each study's log likelihood with its arms' intercepts integrated out
#'
#' At unconstrained draws `upars` of the fit's program. `mu_0`, `d_trt`,
#' `tau` and `z_mu` are read from their columns, `tau` through the inverse
#' of Stan's log transform of a `<lower=0>` parameter; each arm's terms at a
#' node come from `.loo_mm_log_lik()` with `z_mu` replaced.
#' @param n_nodes Gauss-Hermite nodes per arm.
#' @return Draws by studies, in the order of the study unit, with attributes
#'   `passes` and `arms` (the log integral of each arm).
#' @noRd
.study_integrated <- function(model, object, upars,
                              n_nodes = .study_unit_nodes) {
  sd <- object$stan_data
  col <- function(nm) match(nm, model$pars)
  z_col <- col(sprintf("z_mu.%d", seq_len(sd$n_mu)))
  stopifnot(length(model$pars) == ncol(upars), !anyNA(z_col))
  mean_trt <- cbind(upars[, col("mu_0.1")], upars[, col("mu_0.1")] +
                      upars[, col(sprintf("d_trt.%d", seq_len(sd$n_trt - 1L))),
                            drop = FALSE])
  m <- mean_trt[, sd$trt_of_mu, drop = FALSE]
  tau <- exp(upars[, col("tau.1")])
  lay <- object$layout
  arm_of_col <- c(lay$mu_ipd, lay$mu_agd)
  # Sums by column group, not a product with an indicator matrix, which
  # would turn a term of -Inf into NaN in the other groups.
  sum_by <- function(x, group, levels) {
    vapply(levels, function(g) rowSums(x[, group == g, drop = FALSE]),
           numeric(nrow(x)))
  }
  arm_ll <- function(z) {
    u <- upars
    u[, z_col] <- z
    matrix(sum_by(.loo_mm_log_lik(model, object, u), arm_of_col,
                  seq_len(sd$n_mu)), nrow(u))
  }
  realized <- m + tau * upars[, z_col, drop = FALSE]
  spread <- apply(realized, 2L, stats::sd)
  spread[!is.finite(spread) | spread <= 0] <- 1
  arms <- .integrate_arms(arm_ll, m, tau, colMeans(realized), spread, n_nodes)
  study <- .study_columns(object, length(lay$mu_ipd), length(lay$mu_agd))
  study_of_arm <- study[match(seq_len(sd$n_mu), arm_of_col)]
  out <- matrix(sum_by(arms, study_of_arm, sort(unique(study))), nrow(arms))
  attr(out, "passes") <- attr(arms, "passes")
  attr(out, "arms") <- unclass(arms)[, , drop = FALSE]
  out
}

#' Say what the study unit of a fit with hierarchical intercepts predicts
#' @noRd
.note_integrated_study <- function() {
  message("unit = \"study\" under intercepts = \"hierarchical\": each ",
          "study's intercepts are integrated over the between-study ",
          "distribution N(mu_0 + d_trt, tau^2), so each study's term is the ",
          "predictive density of its data as a new study of the same ",
          "treatments.")
}
