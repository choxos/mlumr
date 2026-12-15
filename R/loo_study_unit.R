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
#' 1e-6 from 9 nodes on and by less than 1e-11 from 17 on, and each arm
#' agrees with `stats::integrate()` to 1e-11. A sparse binary arm (two
#' events in 30 patients) is skewed: 2e-7 at 17 nodes, 3e-9 at 25. An arm
#' whose events are all or none is flat on one side of its mode and is the
#' worst case: over logit arms of 15/15, 0/15, 1/200, 199/200 and
#' 5000/5000 at treatment means -4, 0 and 4, the largest error of the log
#' integral is below 1e-12 for `tau` up to 0.5, 3.4e-6 at `tau = 2` and
#' 1.2e-3 at `tau = 6` (15/15 or 0/15). More nodes help slowly there (the
#' worst case is 2.4e-4 at 49 nodes and 6.4e-5 at 65), so the 25 nodes
#' are kept: the error moves a study's term by about as much, far below
#' its Monte Carlo error.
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
#' the bracket, as a step from a flat tail of the likelihood does, or that
#' is longer than half the previous one, is replaced by the bracket's
#' midpoint (Newton steps safeguarded by bisection), so the mode is found
#' whenever it is bracketed. A draw and arm is done once its mean is within
#' a tenth of its SD of its expansion point; later rounds evaluate only the
#' draws with an arm not done, and after `max_rounds` rounds any arm not done
#' is flagged, not integrated silently. Realistic fits are done after two
#' rounds of three passes. `n_nodes` Gauss-Hermite nodes are then placed at
#' each mean and SD, and the weighted terms are summed on the log scale.
#'
#' The rule is exact for a Gaussian arm. It is least accurate for an arm
#' whose events are all or none (or nearly), whose integrand is flat on one
#' side of the mode and falls off there like `phi` alone; see
#' `.study_unit_nodes` for the measured error.
#' @param arm_ll A function of a matrix `Z` (rows: the draws `rows`; columns:
#'   arms) and `rows`, giving each arm's log likelihood with its intercept at
#'   `m + tau Z` for those draws, a matrix of the same shape; one call is one
#'   pass of the program over those draws.
#' @param m Draws by arms: each arm's treatment mean `mu_0 + d_trt[t(a)]`.
#' @param tau Between-study SD, one per draw.
#' @param start,spacing Per arm, the first expansion point and spacing on
#'   the intercept scale: the mean and SD of the arm's realized intercepts.
#' @param n_nodes Number of Gauss-Hermite nodes.
#' @param max_rounds Rounds of the search for the mode.
#' @return Draws by arms, with attributes `passes` (calls of `arm_ll`) and
#'   `unconverged`, a logical draws by arms matrix of the arms whose mode
#'   was not found.
#' @noRd
.integrate_arms <- function(arm_ll, m, tau, start, spacing,
                            n_nodes = .study_unit_nodes, max_rounds = 100L) {
  n_draws <- nrow(m)
  n_arms <- ncol(m)
  cell <- function(x) matrix(x, n_draws, n_arms)
  tau_m <- cell(tau)
  e <- matrix(start, n_draws, n_arms, byrow = TRUE)
  floor_of <- function(x) 1e-4 * pmax(1, abs(x))
  dl <- pmax(matrix(spacing, n_draws, n_arms, byrow = TRUE), floor_of(e))
  zc <- s <- cell(NA_real_)
  done <- cell(FALSE)
  # The mode of the integrand lies between `lo` and `hi`, where its slope
  # was seen positive and negative; `last` is the length of the last step.
  lo <- cell(-Inf)
  hi <- cell(Inf)
  last <- cell(Inf)
  passes <- 0L
  for (round in seq_len(max_rounds)) {
    rows <- which(rowSums(!done) > 0L)
    if (!length(rows)) break
    mr <- m[rows, , drop = FALSE]
    tr <- tau_m[rows, , drop = FALSE]
    er <- e[rows, , drop = FALSE]
    dr <- dl[rows, , drop = FALSE]
    ll_at <- function(mu) arm_ll((mu - mr) / tr, rows)
    l0 <- ll_at(er)
    lp <- ll_at(er + dr)
    lm <- ll_at(er - dr)
    passes <- passes + 3L
    g <- (lp - lm) / (2 * dr)
    cc <- -(lp - 2 * l0 + lm) / dr^2
    g[!is.finite(g) | !is.finite(cc)] <- 0
    cc[!is.finite(cc) | cc < 0] <- 0
    target <- tr * (g + cc * (er - mr)) / (1 + tr^2 * cc)
    s_r <- 1 / sqrt(1 + tr^2 * cc)
    z_e <- (er - mr) / tr
    open <- !done[rows, , drop = FALSE]
    zc[rows, ][open] <- target[open]
    s[rows, ][open] <- s_r[open]
    now <- open & abs(target - z_e) / s_r < 0.1
    done[rows, ][now] <- TRUE
    still <- open & !now
    # The slope's sign is read for the bracket only where the spacing is
    # within twice the local SD: a wide central difference of a curved
    # likelihood can have the wrong sign. A bracket the signs contradict is
    # dropped.
    up <- tr * g > z_e
    local <- still & dr <= 2 * tr * s_r
    lo_r <- lo[rows, , drop = FALSE]
    hi_r <- hi[rows, , drop = FALSE]
    lo_r[local & up] <- z_e[local & up]
    hi_r[local & !up] <- z_e[local & !up]
    crossed <- lo_r >= hi_r
    lo_r[crossed] <- -Inf
    hi_r[crossed] <- Inf
    mid <- (lo_r + hi_r) / 2
    bisect <- is.finite(mid) & (target < lo_r | target > hi_r |
                                  abs(target - z_e) > last[rows, ] / 2)
    nxt <- ifelse(bisect, mid, target)
    lo[rows, ] <- lo_r
    hi[rows, ] <- hi_r
    last[rows, ][still] <- abs(nxt - z_e)[still]
    zc[rows, ][still] <- nxt[still]
    e[rows, ][still] <- (mr + tr * nxt)[still]
    dl[rows, ][still] <- pmax(tr * s_r, floor_of(mr + tr * nxt))[still]
  }
  rule <- .gauss_hermite(n_nodes)
  terms <- array(NA_real_, c(n_draws, n_arms, n_nodes))
  all_rows <- seq_len(n_draws)
  for (k in seq_len(n_nodes)) {
    zk <- zc + sqrt(2) * s * rule$x[k]
    h <- arm_ll(zk, all_rows)
    h[is.nan(h)] <- -Inf
    terms[, , k] <- rule$log_w[k] + rule$x[k]^2 + h - zk^2 / 2
  }
  passes <- passes + n_nodes
  top <- apply(terms, c(1L, 2L), max)
  sums <- apply(exp(terms - as.vector(top)), c(1L, 2L), sum)
  out <- log(sqrt(2) * s) - 0.5 * log(2 * pi) + top + log(sums)
  attr(out, "passes") <- passes
  attr(out, "unconverged") <- !done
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
  par_col <- function(nm) match(nm, model$pars)
  z_col <- par_col(sprintf("z_mu.%d", seq_len(sd$n_mu)))
  stopifnot(length(model$pars) == ncol(upars), !anyNA(z_col))
  mean_trt <- cbind(upars[, par_col("mu_0.1")], upars[, par_col("mu_0.1")] +
                      upars[, par_col(sprintf("d_trt.%d", seq_len(sd$n_trt - 1L))),
                            drop = FALSE])
  m <- mean_trt[, sd$trt_of_mu, drop = FALSE]
  tau <- exp(upars[, par_col("tau.1")])
  lay <- object$layout
  # The intercept of each column: a patient's, then each aggregate
  # likelihood row's through its arm (one intercept per arm here).
  arm_agd <- .agd_lik_arms(lay)
  arm_of_col <- c(lay$mu_ipd, lay$mu$mu[match(arm_agd, lay$mu$arm)])
  # Sums by column group, not a product with an indicator matrix, which
  # would turn a term of -Inf into NaN in the other groups.
  sum_by <- function(x, group, levels) {
    vapply(levels, function(g) rowSums(x[, group == g, drop = FALSE]),
           numeric(nrow(x)))
  }
  arm_ll <- function(z, rows) {
    u <- upars[rows, , drop = FALSE]
    u[, z_col] <- z
    matrix(sum_by(.loo_mm_log_lik(model, object, u), arm_of_col,
                  seq_len(sd$n_mu)), nrow(u))
  }
  realized <- m + tau * upars[, z_col, drop = FALSE]
  spread <- apply(realized, 2L, stats::sd)
  spread[!is.finite(spread) | spread <= 0] <- 1
  arms <- .integrate_arms(arm_ll, m, tau, colMeans(realized), spread, n_nodes)
  study <- .study_columns(object, length(lay$mu_ipd), length(arm_agd))
  study_of_arm <- study[match(seq_len(sd$n_mu), arm_of_col)]
  lost <- attr(arms, "unconverged")
  if (any(lost)) {
    bad <- sort(unique(study_of_arm[col(lost)[lost]]))
    .loo_mm_refuse(sprintf(paste0(
      "the mode of the integral over the intercepts of %s %s was not found ",
      "at %d draw(s) within 100 rounds, so the integral is not computed. ",
      "Check those draws (an intercept far from every value its study ",
      "supports), or use another unit."
    ), if (length(bad) == 1L) "study" else "studies",
    paste(object$data$studies$study[bad], collapse = ", "),
    sum(rowSums(lost) > 0L)))
  }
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
