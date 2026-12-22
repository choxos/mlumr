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
#' are kept, and `.integrate_arms()` checks them against a rule of 13
#' nodes: such an arm fails the check and is integrated by the composite
#' rule instead. Over those arms and others of 1 to 5000 patients (162
#' arms, `tau` from 0.05 to 6) the largest error is then 5e-11, on an arm
#' the check passes.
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
#' The rule is exact for a Gaussian arm. A rule centered on one mode misses
#' the mass of any other, and one fitted to the curvature at the mode
#' misses a side that falls off more slowly (an arm whose events are all or
#' none, whose integrand is flat on one side and falls off there like `phi`
#' alone), so the rule is checked on every draw and arm, and replaced by a
#' composite rule (`.composite_arms()`) where a check fails:
#' * a rule of `check_nodes` nodes at the same center and scale differs
#'   from it by more than `check_tol` (the difference bounds the error of
#'   the smaller rule, and so, all but always, of the larger);
#' * with `scan`, the log integrand on a fixed grid outside the rule's span
#'   (`.study_unit_scan()`) stands for more than `.study_unit_tail` of the
#'   integral; for the arms marked `fine`, whose likelihood may itself have
#'   several modes, the grid's step is tied to the found mode's width
#'   instead (`.study_unit_fine_scan()`), within a budget of points.
#' A second mode inside the rule's span, or a start at the valley between
#' two modes, makes the two rules differ; a mode outside the span is seen by
#' the scan only.
#' The scan sees a region of mass outside the rule's span whose log
#' integrand falls by no more than about 2 over a step of 2 in `z` from its
#' top, which covers mass held by `phi` where the likelihood is flat; a
#' mode narrower than that between the grid's points and outside the span
#' is not seen. It is skipped where every arm's log likelihood is concave in
#' its intercept (`.study_unit_log_concave()`), as the integrand then has
#' one mode. An arm whose composite rule does not agree with its doubled
#' rule is flagged `unresolved`, not returned silently.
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
#' @param scan Scan the integrand outside the rule's span.
#' @param fine Per arm: scan at a step tied to the found mode's width
#'   (`.study_unit_fine_scan()`) instead of the fixed grid.
#' @param budget The most points of that scan per draw and arm; an arm
#'   that would need more is flagged `over_budget`, not integrated.
#' @param check_nodes,check_tol Nodes of the rule that checks the main rule
#'   (none at 0), and the largest difference of the two log integrals
#'   accepted.
#' @param tol Relative tolerance of the composite rule against its doubled
#'   rule.
#' @return Draws by arms, with attributes `passes` (calls of `arm_ll`),
#'   `unconverged`, a logical draws by arms matrix of the arms whose mode
#'   was not found, `composite`, those integrated by the composite rule,
#'   `unresolved`, those whose composite rule did not converge,
#'   `over_budget`, those whose scan would exceed `budget`, and `gap`,
#'   the difference of the two rules.
#' @noRd
.integrate_arms <- function(arm_ll, m, tau, start, spacing,
                            n_nodes = .study_unit_nodes, max_rounds = 100L,
                            scan = TRUE, fine = FALSE, budget = 400L,
                            check_nodes = 13L, check_tol = 1e-8,
                            tol = 1e-10) {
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
  # The rule at each arm's center and scale; the nodes and the log
  # integrand `psi(z) = h(z) + log phi(z)` there are kept for the checks.
  all_rows <- seq_len(n_draws)
  gh_rule <- function(n) {
    rule <- .gauss_hermite(n)
    terms <- z_k <- psi_k <- array(NA_real_, c(n_draws, n_arms, n))
    for (k in seq_len(n)) {
      zk <- zc + sqrt(2) * s * rule$x[k]
      h <- arm_ll(zk, all_rows)
      h[is.nan(h)] <- -Inf
      terms[, , k] <- rule$log_w[k] + rule$x[k]^2 + h - zk^2 / 2
      z_k[, , k] <- zk
      psi_k[, , k] <- h - zk^2 / 2 - 0.5 * log(2 * pi)
    }
    top <- apply(terms, c(1L, 2L), max)
    sums <- apply(exp(terms - as.vector(top)), c(1L, 2L), sum)
    value <- log(sqrt(2) * s) - 0.5 * log(2 * pi) + top + log(sums)
    list(value = value, z = z_k, psi = psi_k, half = sqrt(2) * s * max(rule$x))
  }
  main <- gh_rule(n_nodes)
  passes <- passes + n_nodes
  out <- main$value
  ok <- done & is.finite(out)
  # Checks of the rule, then the composite rule where one fails: a rule of
  # `check_nodes` nodes at the same center and scale, and the scan. The
  # points seen are handed to the composite rule.
  flag <- matrix(FALSE, n_draws, n_arms)
  z_at <- main$z
  psi_at <- main$psi
  gap <- matrix(0, n_draws, n_arms)
  if (check_nodes > 0L) {
    chk <- gh_rule(check_nodes)
    passes <- passes + check_nodes
    gap <- abs(chk$value - out)
    gap[is.nan(gap)] <- 0
    flag <- flag | (ok & gap > check_tol)
    z_at <- .bind_points(z_at, chk$z)
    psi_at <- .bind_points(psi_at, chk$psi)
  }
  fine <- matrix(rep_len(as.logical(fine), n_arms), n_draws, n_arms,
                 byrow = TRUE) & scan
  over <- matrix(FALSE, n_draws, n_arms)
  if (scan && any(ok & !fine)) {
    sc <- .study_unit_scan(arm_ll, zc, main$half, rows_of = ok & !fine)
    passes <- passes + sc$passes
    z_at <- .bind_points(z_at, sc$z)
    psi_at <- .bind_points(psi_at, sc$psi)
    # A point stands for its density times the scan's step, 2.
    above <- sc$psi - as.vector(out) + log(2) > log(.study_unit_tail)
    flag <- flag | (ok & apply(above & !is.na(above), c(1L, 2L), any))
  }
  if (any(ok & fine)) {
    fs <- .study_unit_fine_scan(arm_ll, zc, s, tau_m, main$half, out,
                                rows_of = ok & fine, budget = budget)
    passes <- passes + fs$passes
    z_at <- .bind_points(z_at, fs$z)
    psi_at <- .bind_points(psi_at, fs$psi)
    flag <- flag | (ok & fine & fs$mass > .study_unit_tail)
    over <- fs$over
  }
  flag <- flag & !over
  unresolved <- matrix(FALSE, n_draws, n_arms)
  if (any(flag)) {
    comp <- .composite_arms(arm_ll, which(flag, arr.ind = TRUE), zc, z_at,
                            psi_at, tol = tol)
    passes <- passes + comp$passes
    out[flag] <- comp$value
    unresolved[flag] <- !comp$ok
  }
  attr(out, "passes") <- passes
  attr(out, "unconverged") <- !done
  attr(out, "unresolved") <- unresolved
  attr(out, "composite") <- flag
  attr(out, "over_budget") <- over
  attr(out, "gap") <- gap
  out
}

#' Bind two draws by arms by points arrays along the points
#' @noRd
.bind_points <- function(a, b) {
  d <- dim(a)
  array(c(a, b), c(d[1L], d[2L], d[3L] + dim(b)[3L]))
}

#' Share of an arm's integral that a point of the scan may stand for
#'
#' A point at `z` outside the rule's span stands for `exp(psi(z))` times the
#' scan's step, 2, and fails the check when that is more than this share
#' of the integral. Any stretch of length 2 on which the integrand is at
#' least `.study_unit_tail / 2` times the integral holds a point of the
#' grid, so a region of mass that wide is seen; a narrower one between two
#' points may not be.
#' @noRd
.study_unit_tail <- 1e-10

#' The log integrand of each arm on a fixed grid outside the rule
#'
#' Nine points of `z` from -8 to 8 in steps of 2, the support of `phi` to
#' a density of `exp(-32)` relative to its top, and, when the rule's span
#' lies beyond 8 (an arm that informs its intercept far better than `tau`),
#' three equally spaced points between 8 and the span. Points inside the
#' span of the rule's nodes are not evaluated (their `psi` is `NA`): the
#' nodes see that stretch. One evaluation of `arm_ll` per point, at the
#' draws with an arm that needs it.
#' @param zc,half Each arm's center and half span on the `z` scale.
#' @param rows_of Draws by arms: which arms are checked.
#' @return A list: `z` and `psi` (draws by arms by points) and `passes`.
#' @noRd
.study_unit_scan <- function(arm_ll, zc, half, rows_of) {
  n_draws <- nrow(zc)
  n_arms <- ncol(zc)
  fixed <- seq(-8, 8, by = 2)
  lo <- zc - half
  hi <- zc + half
  gap <- function(from, to, j) from + (to - from) * j / 4
  pts <- c(lapply(fixed, function(x) matrix(x, n_draws, n_arms)),
           lapply(1:3, function(j) ifelse(lo > 8, gap(8, lo, j), NA)),
           lapply(1:3, function(j) ifelse(hi < -8, gap(-8, hi, j), NA)))
  n_pts <- length(pts)
  z <- psi <- array(NA_real_, c(n_draws, n_arms, n_pts))
  passes <- 0L
  for (k in seq_len(n_pts)) {
    zk <- pts[[k]]
    use <- rows_of & !is.na(zk) & (zk < lo | zk > hi)
    rows <- which(rowSums(use) > 0L)
    if (!length(rows)) next
    zz <- ifelse(use, zk, zc)[rows, , drop = FALSE]
    h <- arm_ll(zz, rows)
    h[is.nan(h)] <- -Inf
    v <- h - zz^2 / 2 - 0.5 * log(2 * pi)
    v[!use[rows, , drop = FALSE]] <- NA
    zz[!use[rows, , drop = FALSE]] <- NA
    z[rows, , k] <- zz
    psi[rows, , k] <- v
    passes <- passes + 1L
  }
  list(z = z, psi = psi, passes = passes)
}

#' A scan of each arm's integrand at a step tied to the width of its mode
#'
#' For arms whose likelihood can have several modes in the intercept itself
#' (rows that average over points before the product), a second mode may be
#' as narrow as the one the search found, far narrower than the fixed grid
#' of `.study_unit_scan()`. Here the step in `z` is `2 w`, with
#' `w = 1 / sqrt(1 / s^2 + tau (zc + 8)^+)`, where `s` is the found mode's
#' local SD on the `z` scale. The points run from `min(-8, zc - half)` to
#' `max(8, zc + half)`, the support of `phi` and the stretch to the rule's
#' span, outside that span; the arm fails the check when the Riemann sum
#' `2 w sum exp(psi(z_k))` over them exceeds `.study_unit_tail` times the
#' integral.
#'
#' Why a mode of width `w` or wider cannot fall between the points: the
#' Riemann sum with step `D` of a normal density of SD `sigma` and mass `M`
#' is `M (1 + e)` with `|e| <= 2 exp(-2 pi^2 sigma^2 / D^2)` (Poisson
#' summation), so with `D <= 2 sigma` it is at least `0.985 M` wherever the
#' mode is placed between two points; a Gaussian-shaped mode outside the
#' span with a share of `1.02 * .study_unit_tail` or more fails the check.
#' A mode inside the span is seen by the nodes of the two rules.
#'
#' Why `w`: under proportional hazards a pseudo-individual's term at point
#' `m` is `d eta - exp(eta) H` (`eta = mu + c_m`), and the arm's likelihood
#' is a mixture, over the assignments of rows to points, of products whose
#' log `l` has `l'' = -(D_e - l')`, `D_e` the arm's events. At a mode of
#' `phi(z) exp(l)`, `tau l' = z`, so the curvature of the log integrand is
#' `1 + tau^2 D_e - tau z`, the same law for every component; a mode at `z`
#' is narrower than the found one only by `tau (zc - z)`, at most
#' `tau (zc + 8)` within the support of `phi`, which `w` allows for. A
#' narrower mode would need more events than the arm has. The same law
#' holds for Poisson rows; for other averaged rows `w` is the found mode's
#' width so adjusted, and the claim rests on it.
#'
#' An arm whose scan would take more than `budget` points is not scanned
#' and is reported in `over`.
#' @param s,tau_m Draws by arms: the found mode's SD on the `z` scale, and
#'   `tau`.
#' @param out Draws by arms: the rule's log integral.
#' @return A list: `z` and `psi` (draws by arms by points), `mass` (the
#'   Riemann sum over the integral), `over` and `passes`.
#' @noRd
.study_unit_fine_scan <- function(arm_ll, zc, s, tau_m, half, out, rows_of,
                                  budget) {
  n_draws <- nrow(zc)
  n_arms <- ncol(zc)
  w <- 1 / sqrt(1 / s^2 + tau_m * pmax(zc + 8, 0))
  step <- 2 * w
  lo <- pmin(-8, zc - half)
  hi <- pmax(8, zc + half)
  n_pts <- ceiling((hi - lo) / step)
  over <- rows_of & n_pts > budget
  use_cell <- rows_of & !over
  n_pts[!use_cell] <- 0L
  n_max <- max(0L, n_pts)
  z <- psi <- array(NA_real_, c(n_draws, n_arms, n_max))
  mass <- matrix(0, n_draws, n_arms)
  passes <- 0L
  for (k in seq_len(n_max)) {
    zk <- lo + (k - 0.5) * step
    use <- use_cell & k <= n_pts & (zk < zc - half | zk > zc + half)
    rows <- which(rowSums(use) > 0L)
    if (!length(rows)) next
    u <- use[rows, , drop = FALSE]
    zz <- ifelse(u, zk[rows, , drop = FALSE], zc[rows, , drop = FALSE])
    h <- arm_ll(zz, rows)
    h[is.nan(h)] <- -Inf
    v <- h - zz^2 / 2 - 0.5 * log(2 * pi)
    v[!u] <- NA
    zz[!u] <- NA
    z[rows, , k] <- zz
    psi[rows, , k] <- v
    add <- exp(v - out[rows, , drop = FALSE]) * step[rows, , drop = FALSE]
    add[!u | is.na(add)] <- 0
    mass[rows, ] <- mass[rows, ] + add
    passes <- passes + 1L
  }
  list(z = z, psi = psi, mass = mass, over = over, passes = passes)
}

#' A composite rule on the arms whose Gauss-Hermite rule failed a check
#'
#' On each flagged draw and arm, the line is split at the extremes of the
#' log integrand seen so far (the rule's nodes and the scan) into panels
#' that cover the stretch where it is within 50 of its largest value seen,
#' extended outward until it falls below that; each panel is integrated by
#' a Gauss-Legendre rule and compared with the same rule on its two halves
#' (the doubled rule), and panels are halved until the differences sum to at
#' most `tol` times the integral. The sum over the halves is returned. A
#' cell that has not converged when it holds `max_panels` panels or after
#' `max_rounds` rounds, or whose support's edge is not found within 40
#' steps outward (each twice the last), is reported as not resolved. On the
#' integrands of two modes and the flat sides of the tests, 7 to 12 panels
#' and 280 to 490 evaluations reach 1e-14; a cell that does not converge
#' costs about 2700.
#' @param cells A two-column matrix (draw, arm) of the flagged arms.
#' @param zc Draws by arms: the rule's centers, the value given to the arms
#'   of a draw that are not being evaluated.
#' @param z_at,psi_at Draws by arms by points: what has been seen.
#' @return A list: `value` (log integrals in the order of `cells`), `ok`
#'   and `passes`.
#' @noRd
.composite_arms <- function(arm_ll, cells, zc, z_at, psi_at, tol = 1e-10,
                            n_gl = 10L, max_rounds = 60L, max_panels = 64L) {
  n_cells <- nrow(cells)
  calls <- new.env()
  calls$passes <- 0L
  gl <- .gauss_legendre(n_gl)
  # psi at one point per cell (`z[i]` for cell `ci[i]`), cells unique.
  psi_one <- function(ci, z) {
    rows <- sort(unique(cells[ci, 1L]))
    zz <- zc[rows, , drop = FALSE]
    at <- cbind(match(cells[ci, 1L], rows), cells[ci, 2L])
    zz[at] <- z
    h <- arm_ll(zz, rows)[at]
    calls$passes <- calls$passes + 1L
    h[is.nan(h)] <- -Inf
    h - z^2 / 2
  }
  # log integral of exp(psi) over [lo, hi] for each interval of cell `ci`.
  eval_int <- function(ci, lo, hi) {
    out <- rep(-Inf, length(ci))
    if (!length(ci)) return(out)
    slot <- stats::ave(seq_along(ci), ci, FUN = seq_along)
    half <- (hi - lo) / 2
    mid <- (hi + lo) / 2
    for (j in seq_len(max(slot))) {
      k <- which(slot == j)
      lv <- vapply(seq_len(n_gl), function(i) {
        z <- mid[k] + half[k] * gl$x[i]
        log(gl$w[i]) + psi_one(ci[k], z)
      }, numeric(length(k)))
      lv <- matrix(lv, length(k))
      top <- apply(lv, 1L, max)
      fin <- is.finite(top)
      out[k[fin]] <- log(half[k[fin]]) + top[fin] +
        log(rowSums(exp(lv[fin, , drop = FALSE] - top[fin])))
    }
    out
  }
  lse <- function(a, b) {
    m <- pmax(a, b)
    ifelse(m == -Inf, -Inf, m + log(exp(a - m) + exp(b - m)))
  }
  # Support and breakpoints from the points seen.
  z_all <- matrix(z_at[cbind(rep(cells[, 1L], dim(z_at)[3L]),
                             rep(cells[, 2L], dim(z_at)[3L]),
                             rep(seq_len(dim(z_at)[3L]), each = n_cells))],
                  n_cells)
  p_all <- matrix(psi_at[cbind(rep(cells[, 1L], dim(z_at)[3L]),
                               rep(cells[, 2L], dim(z_at)[3L]),
                               rep(seq_len(dim(z_at)[3L]), each = n_cells))],
                  n_cells)
  pts <- lapply(seq_len(n_cells), function(i) {
    ok <- !is.na(z_all[i, ]) & !is.na(p_all[i, ])
    o <- order(z_all[i, ok])
    list(z = z_all[i, ok][o], p = p_all[i, ok][o] + 0.5 * log(2 * pi))
  })
  top <- vapply(pts, function(x) max(x$p), numeric(1))
  ok <- rep(TRUE, n_cells)
  # Extend each side until psi is below top - 50.
  for (side in c(-1, 1)) {
    edge <- vapply(pts, function(x) if (side < 0) x$z[1L] else x$z[length(x$z)],
                   numeric(1))
    val <- vapply(pts, function(x) if (side < 0) x$p[1L] else x$p[length(x$p)],
                  numeric(1))
    step <- rep(1, n_cells)
    for (round in seq_len(40L)) {
      need <- which(val > top - 50)
      if (!length(need)) break
      edge[need] <- edge[need] + side * step[need]
      val[need] <- psi_one(need, edge[need])
      for (i in need) {
        pts[[i]]$z <- if (side < 0) c(edge[i], pts[[i]]$z) else
          c(pts[[i]]$z, edge[i])
        pts[[i]]$p <- if (side < 0) c(val[i], pts[[i]]$p) else
          c(pts[[i]]$p, val[i])
      }
      top[need] <- pmax(top[need], val[need])
      step[need] <- 2 * step[need]
    }
    ok[val > top - 50] <- FALSE
  }
  panels <- do.call(rbind, lapply(seq_len(n_cells), function(i) {
    z <- pts[[i]]$z
    p <- pts[[i]]$p
    keep <- which(p > top[i] - 50)
    a <- z[max(1L, min(keep) - 1L)]
    b <- z[min(length(z), max(keep) + 1L)]
    inside <- z > a & z < b
    d <- diff(p)
    turn <- c(FALSE, sign(d[-1L]) != sign(d[-length(d)]), FALSE)
    br <- sort(unique(c(a, z[inside & turn], b)))
    cbind(i, br[-length(br)], br[-1L])
  }))
  ci <- panels[, 1L]
  lo <- panels[, 2L]
  hi <- panels[, 3L]
  md <- (lo + hi) / 2
  v <- eval_int(c(ci, ci, ci), c(lo, lo, md), c(hi, md, hi))
  n0 <- length(ci)
  lw <- v[seq_len(n0)]
  ll <- v[n0 + seq_len(n0)]
  lr <- v[2L * n0 + seq_len(n0)]
  value <- rep(-Inf, n_cells)
  conv <- rep(FALSE, n_cells)
  for (round in seq_len(max_rounds)) {
    lh <- lse(ll, lr)
    total <- vapply(split(lh, factor(ci, seq_len(n_cells))), function(x) {
      m <- max(x)
      if (m == -Inf) -Inf else m + log(sum(exp(x - m)))
    }, numeric(1))
    rel <- abs(exp(lw - total[ci]) - exp(lh - total[ci]))
    rel[!is.finite(rel)] <- 0
    err <- vapply(split(rel, factor(ci, seq_len(n_cells))), sum, numeric(1))
    count <- tabulate(ci, n_cells)
    conv <- err <= tol | total == -Inf
    value <- total
    # Cells that have used up their panels stop; the others go on.
    active <- !conv & count < max_panels
    if (!any(active)) break
    split_p <- active[ci] & rel > tol / count[ci]
    keep <- !split_p
    s_ci <- ci[split_p]
    s_lo <- lo[split_p]
    s_hi <- hi[split_p]
    s_md <- (s_lo + s_hi) / 2
    # Children: (lo, md) whose whole is ll, (md, hi) whose whole is lr.
    c_ci <- c(s_ci, s_ci)
    c_lo <- c(s_lo, s_md)
    c_hi <- c(s_md, s_hi)
    c_lw <- c(ll[split_p], lr[split_p])
    c_md <- (c_lo + c_hi) / 2
    nv <- eval_int(c(c_ci, c_ci), c(c_lo, c_md), c(c_md, c_hi))
    nc <- length(c_ci)
    ci <- c(ci[keep], c_ci)
    lo <- c(lo[keep], c_lo)
    hi <- c(hi[keep], c_hi)
    lw <- c(lw[keep], c_lw)
    ll <- c(ll[keep], nv[seq_len(nc)])
    lr <- c(lr[keep], nv[nc + seq_len(nc)])
  }
  list(value = value - 0.5 * log(2 * pi), ok = ok & conv,
       passes = calls$passes)
}

#' Is every arm's log likelihood concave in its intercept?
#'
#' Then `log phi(z) + h(m + tau z)` is concave, the integrand has one mode
#' whatever `m` and `tau`, and the scan of `.integrate_arms()` can find
#' nothing; it is skipped. A sum of concave row terms is concave, so the
#' fit qualifies when every row term does:
#' * Bernoulli patients under logit, probit and cloglog: `log F` and
#'   `log(1 - F)` are concave for these three log-concave densities.
#' * Normal rows under the identity link (patients, rows, strata): the mean
#'   is `mu` plus a constant, and the term is a concave quadratic in it.
#' * Poisson and negative binomial patients and rows, with exposure and
#'   strata: the log mean rate of a row is `mu` plus a constant (`mu` leaves
#'   the log mean of `exp(mu + c)`), the size of a negative binomial row
#'   `n phi mean(rate)^2 / mean(rate^2)` is free of `mu`, and
#'   `y eta - (y + s) log(exp(eta) + s)` is concave in `eta`.
#' * Exact binomial rows under logit: the Poisson binomial of `r` is
#'   `exp(r mu) e_r(exp(c)) prod_i (1 + exp(mu + c_i))^(-1)`, so its log is
#'   `r mu` plus a constant less a sum of convex softplus terms.
#' * Survival patients without delayed entry: every distribution is a
#'   location family of `log t` with a log-concave error (extreme value,
#'   normal, logistic, log gamma) or a proportional hazards form, and a
#'   density or an interval probability of a log-concave law is log-concave
#'   in its location (Prekopa). With delayed entry, `-log S(entry)` is convex;
#'   the term stays concave under proportional hazards, where it is
#'   `-exp(eta) (H(t) - H(entry))`, and is not shown concave otherwise.
#' * Ordered patients: a category is an interval of a latent variable with a
#'   log-concave error (logistic, normal, extreme value), as above.
#' Not qualifying, with integrands of two modes found for each (see the
#' tests): ordered rows, whose groups are averaged probabilities; binomial
#' rows at averaged probabilities under every link (one
#' row or several, plain or as strata), so the binary rows of the count
#' program too; normal rows under the log link, whose likelihood tends to a
#' positive constant as `mu` falls; survival pseudo-individuals, each the
#' average of its term over the arm's points; log-logistic patients with
#' delayed entry, whose `S(t) / S(entry)` tends to `(entry / t)^shape` as
#' `mu` falls. A joint subgroup arm, whose law reads a mixture over its
#' cells, and exact rows under probit and cloglog are not shown concave
#' (no case tried of the exact rows was not), so they are scanned.
#' @noRd
.study_unit_log_concave <- function(object) {
  sd <- object$stan_data
  family <- object$family
  if (identical(family, "survival")) {
    if (isTRUE(sd$n_agd > 0)) return(FALSE)
    info <- .survival_distribution_info(object$distribution)
    ph <- info$is_ph || info$distribution %in% c("exponential-aft",
                                                 "weibull-aft")
    return(ph || !any(sd$ipd_delay_time > 0))
  }
  if (identical(family, "normal")) return(identical(as.integer(sd$link), 1L))
  # A joint subgroup arm reads a mixture over its cells.
  if (isTRUE(sd$G > 0L)) return(FALSE)
  # Patients alone, then rows by their code: Poisson and negative binomial
  # rows, and exact rows under logit; any other family or code is not shown
  # concave.
  if (!family %in% c("binomial", "poisson", "negbinomial", "ordered")) {
    return(FALSE)
  }
  if (!isTRUE(sd$n_agd_rows > 0)) return(TRUE)
  code <- as.integer(sd$agd_family %||% NA_integer_)
  if (isTRUE(code %in% c(3L, 4L))) return(TRUE)
  identical(family, "binomial") && identical(as.integer(sd$link), 1L) &&
    identical(code, .binary_agd_codes[["binomial_exact"]])
}

#' Is each arm's likelihood unimodal in its intercept?
#'
#' A weaker property than `.study_unit_log_concave()`: the likelihood alone
#' has one mode, so a second mode of the integrand can only come from `phi`
#' where the likelihood is flat, as wide as `phi`, and the fixed grid of
#' `.study_unit_scan()` sees it. Shown for:
#' * an arm of patients whose terms are concave (every family but survival
#'   patients with delayed entry beyond proportional hazards);
#' * an arm of one binomial row at averaged probabilities, plain or as
#'   strata, under any link: `pbar(mu)` increases strictly, and the slope of
#'   `r log pbar + (n - r) log(1 - pbar)` is `pbar'` times
#'   `r / pbar - (n - r) / (1 - pbar)`, which changes sign once, at
#'   `pbar = r / n`;
#' * an arm of one ordered row of two reported groups, which is such a row;
#' * normal rows under the log link: every term is a quadratic in
#'   `u = exp(mu)` with a negative leading coefficient, so their sum is, and
#'   `mu` is a monotone transform of `u`.
#' Every other arm (survival pseudo-individuals, two or more averaged
#' binomial rows, exact rows under probit or cloglog, a joint subgroup
#' arm, whose law reads a mixture over its cells, unknown codes) gets the
#' scan of `.study_unit_fine_scan()`.
#' @param arm_of_col The arm of each stored column, patients first.
#' @param n_ipd The number of patient columns.
#' @return One logical per arm.
#' @noRd
.study_unit_unimodal_arms <- function(object, arm_of_col, n_ipd) {
  sd <- object$stan_data
  n_mu <- sd$n_mu
  if (.study_unit_log_concave(object)) return(rep(TRUE, n_mu))
  rows <- tabulate(arm_of_col[seq_along(arm_of_col) > n_ipd], n_mu)
  family <- object$family
  if (identical(family, "survival")) {
    info <- .survival_distribution_info(object$distribution)
    ph <- info$is_ph || info$distribution %in% c("exponential-aft",
                                                 "weibull-aft")
    delay <- sd$ipd_delay_time
    late <- if (length(delay) && !ph) {
      tabulate(arm_of_col[seq_len(n_ipd)][delay > 0], n_mu) > 0
    } else {
      rep(FALSE, n_mu)
    }
    return(rows == 0L & !late)
  }
  if (identical(family, "normal")) return(rep(TRUE, n_mu))
  code <- as.integer(sd$agd_family %||% NA_integer_)
  plain <- isTRUE(code == .binary_agd_codes[["binomial"]])
  joint <- if (isTRUE(sd$G > 0L)) {
    tabulate(arm_of_col[n_ipd + sd$joint_row], n_mu) > 0L
  } else {
    rep(FALSE, n_mu)
  }
  if (identical(family, "ordered")) {
    # Rows whose groups are more than a dichotomy, one count per arm.
    split <- tabulate(sd$mu_agd[rowSums(sd$reported) > 2L], n_mu) > 0L
    return(rows == 0L | (rows == 1L & !split))
  }
  (rows == 0L | (plain & rows == 1L)) & !joint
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
  concave <- .study_unit_log_concave(object)
  arms <- .integrate_arms(
    arm_ll, m, tau, colMeans(realized), spread, n_nodes, scan = !concave,
    fine = !concave & !.study_unit_unimodal_arms(object, arm_of_col,
                                                 length(lay$mu_ipd))
  )
  study <- .study_columns(object, length(lay$mu_ipd), length(arm_agd))
  study_of_arm <- study[match(seq_len(sd$n_mu), arm_of_col)]
  name_bad <- function(lost) {
    bad <- sort(unique(study_of_arm[col(lost)[lost]]))
    sprintf("%s %s", if (length(bad) == 1L) "study" else "studies",
            paste(object$data$studies$study[bad], collapse = ", "))
  }
  lost <- attr(arms, "unconverged")
  if (any(lost)) {
    .loo_mm_refuse(sprintf(paste0(
      "the mode of the integral over the intercepts of %s was not found ",
      "at %d draw(s) within 100 rounds, so the integral is not computed. ",
      "Check those draws (an intercept far from every value its study ",
      "supports), or use another unit."
    ), name_bad(lost), sum(rowSums(lost) > 0L)))
  }
  over <- attr(arms, "over_budget")
  if (any(over)) {
    .loo_mm_refuse(sprintf(paste0(
      "the integral over the intercepts of %s may have a second mode as ",
      "narrow as the one found, and the scan that looks for it at a step ",
      "tied to that width would take more than %d evaluations at %d ",
      "draw(s), so the integral is not computed. Use another unit."
    ), name_bad(over), 400L, sum(rowSums(over) > 0L)))
  }
  open <- attr(arms, "unresolved")
  if (any(open)) {
    .loo_mm_refuse(sprintf(paste0(
      "the integral over the intercepts of %s has mass the Gauss-Hermite ",
      "rule does not cover (a second mode or a heavy side) at %d draw(s), ",
      "and the composite rule that replaces it there did not agree with its ",
      "doubled rule, so the integral is not computed. Use another unit."
    ), name_bad(open), sum(rowSums(open) > 0L)))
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
