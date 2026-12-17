# An independent reference for the ordered categorical likelihood.
#
# Everything here is computed from the definitions in multiple precision
# (Rmpfr, 2048 bits by default) at the exact double inputs, and shares no code
# with R/ordered.R: a group's probability is the difference of two CDFs, or of
# two survival functions, whichever has the smaller terms, never one of the
# stable identities the package uses. Derivatives come from the densities and
# their derivatives at the same precision. Results are rounded to doubles only
# at the end.
#
# Model: P(Y > k | eta) = F(eta - c_k), c_1 = 0, c_(k+1) = c_k + gap_k. A group
# between boundaries lo < hi (0 is an open lower end, C an open upper end)
# has probability F(eta - c_lo) - F(eta - c_hi).
#
# Source this file; it defines functions only and needs Rmpfr.

if (!requireNamespace("Rmpfr", quietly = TRUE)) {
  stop("The ordered reference needs the Rmpfr package.")
}

ref_bits <- 2048L

ref_mp <- function(x, bits = ref_bits) Rmpfr::mpfr(x, precBits = bits)

# The CDF F, the log survival log(1 - F), the log density log f and the score
# f' / f, each by its definition.
ref_cdf <- function(z, link) {
  switch(link,
    logit = 1 / (1 + exp(-z)),
    probit = Rmpfr::pnorm(z),
    cloglog = 1 - exp(-exp(z))
  )
}
ref_log_surv <- function(z, link) {
  switch(link,
    logit = -log(1 + exp(z)),
    probit = log(Rmpfr::pnorm(-z)),
    cloglog = -exp(z)
  )
}
ref_log_dens <- function(z, link) {
  switch(link,
    logit = -z - 2 * log(1 + exp(-z)),
    probit = -z^2 / 2 - log(2 * Rmpfr::Const("pi", Rmpfr::getPrec(z))) / 2,
    cloglog = z - exp(z)
  )
}
ref_score <- function(z, link) {
  switch(link,
    logit = (exp(-z) - 1) / (exp(-z) + 1),
    probit = -z,
    cloglog = 1 - exp(z)
  )
}

# log(F(x) - F(y)) for y < x, either end possibly open (x = NULL: F(x) = 1;
# y = NULL: F(y) = 0). Below one half the CDFs are subtracted; above it the
# survival functions, as S(y) (1 - S(x) / S(y)) with the ratio formed from
# the log survivals, because the survival of a cloglog predictor above 20 is
# smaller than the multiple precision exponent range.
ref_log_prob <- function(xm, ym, link, bits) {
  if (is.null(xm)) return(ref_log_surv(ym, link))
  fx <- ref_cdf(xm, link)
  if (is.null(ym)) return(log(fx))
  if (as.numeric(fx) < 0.5) return(log(fx - ref_cdf(ym, link)))
  ly <- ref_log_surv(ym, link)
  ly + log(1 - exp(ref_log_surv(xm, link) - ly))
}

# One interval between finite boundaries at distance x = eta - c_lo and width
# d: log P and its first and second derivatives in (x, d), with y = x - d.
# With r(z) = f(z) / P: dL/dx = r(x) - r(y), dL/dd = r(y),
# d2L/dx2 = r(x) s(x) - r(y) s(y) - (dL/dx)^2, d2L/dxdd = r(y) s(y) -
# dL/dx dL/dd, d2L/dd2 = -r(y) s(y) - (dL/dd)^2, s the score.
ref_interval <- function(x, d, link, bits = ref_bits) {
  out <- matrix(NA_real_, length(x), 6L,
                dimnames = list(NULL, c("logp", "gx", "gd", "hxx", "hxd",
                                        "hdd")))
  for (i in seq_along(x)) {
    xm <- ref_mp(x[i], bits)
    ym <- xm - ref_mp(d[i], bits)
    lp <- ref_log_prob(xm, ym, link, bits)
    rx <- exp(ref_log_dens(xm, link) - lp)
    ry <- exp(ref_log_dens(ym, link) - lp)
    sx <- ref_score(xm, link)
    sy <- ref_score(ym, link)
    gx <- rx - ry
    gd <- ry
    out[i, ] <- as.numeric(c(lp, gx, gd, rx * sx - ry * sy - gx^2,
                             ry * sy - gx * gd, -ry * sy - gd^2))
  }
  out
}

# An open lower end (P = 1 - F(z)) or an open upper end (P = F(z)): log P and
# its first and second derivatives in z.
ref_open <- function(z, link, upper, bits = ref_bits) {
  out <- matrix(NA_real_, length(z), 3L,
                dimnames = list(NULL, c("logp", "g", "h")))
  for (i in seq_along(z)) {
    zm <- ref_mp(z[i], bits)
    lp <- if (upper) {
      ref_log_prob(zm, NULL, link, bits)
    } else {
      ref_log_prob(NULL, zm, link, bits)
    }
    r <- exp(ref_log_dens(zm, link) - lp)
    s <- if (upper) 1 else -1
    g <- s * r
    out[i, ] <- as.numeric(c(lp, g, s * r * ref_score(zm, link) - g^2))
  }
  out
}

# Log probability of each group (eta[i], lo[i], hi[i]) at the gaps, with its
# gradient in eta and in each gap.
ref_group <- function(eta, lo, hi, gap, link, bits = ref_bits) {
  out <- matrix(NA_real_, length(eta), 2L + length(gap),
                dimnames = list(NULL, c("logp", "geta",
                                        if (length(gap)) paste0("ggap", seq_along(gap)))))
  for (i in seq_along(eta)) {
    g <- ref_group_mp(eta[i], lo[i], hi[i], gap, link, bits)
    out[i, ] <- as.numeric(c(g$logp, g$dp_eta / g$p,
                             vapply(g$dp_gap, function(v) as.numeric(v / g$p),
                                    numeric(1))))
  }
  out
}

# Log likelihood of one aggregate row: multinomial over its reported groups
# (a count starts a group, NA merges a category into the group below), at
# the weighted mean over points of each group's probability, with the
# gradient in each point's eta and in each gap. Points of weight 0 drop out.
ref_row <- function(counts, eta, gap, link, weights = NULL, bits = ref_bits) {
  n_cat <- length(counts)
  w <- if (is.null(weights)) rep(1, length(eta)) else weights
  wm <- ref_mp(w, bits) / sum(ref_mp(w, bits))
  starts <- which(!is.na(counts))
  ends <- c(starts[-1] - 1L, n_cat)
  r <- counts[starts]
  ll <- lgamma(ref_mp(sum(r) + 1, bits)) - sum(lgamma(ref_mp(r + 1, bits)))
  geta <- rep(ref_mp(0, bits), length(eta))
  ggap <- rep(ref_mp(0, bits), length(gap))
  for (j in seq_along(starts)) {
    if (r[j] == 0) next
    lo <- starts[j] - 1L
    hi <- ends[j]
    keep <- which(w > 0)
    dp_eta <- ref_mp(rep(0, length(eta)), bits)
    pbar <- ref_mp(0, bits)
    dbar_gap <- rep(ref_mp(0, bits), length(gap))
    for (i in keep) {
      g <- ref_group_mp(eta[i], lo, hi, gap, link, bits)
      pbar <- pbar + wm[i] * g$p
      dp_eta[i] <- wm[i] * g$dp_eta
      for (k in seq_along(gap)) {
        dbar_gap[k] <- dbar_gap[k] + wm[i] * g$dp_gap[[k]]
      }
    }
    ll <- ll + r[j] * log(pbar)
    for (i in keep) geta[i] <- geta[i] + r[j] * dp_eta[i] / pbar
    for (k in seq_along(gap)) ggap[k] <- ggap[k] + r[j] * dbar_gap[k] / pbar
  }
  list(loglik = as.numeric(ll), geta = as.numeric(geta),
       ggap = as.numeric(ggap))
}

# A group's log probability, its probability and the derivatives of the
# probability in eta and in each gap, in multiple precision.
ref_group_mp <- function(eta, lo, hi, gap, link, bits = ref_bits) {
  n_cat <- length(gap) + 2L
  cut <- c(ref_mp(0, bits), cumsum(ref_mp(gap, bits)))
  e <- ref_mp(eta, bits)
  zero <- ref_mp(0, bits)
  xm <- if (lo > 0) e - cut[lo] else NULL
  ym <- if (hi < n_cat) e - cut[hi] else NULL
  lp <- if (is.null(xm) && is.null(ym)) zero else ref_log_prob(xm, ym, link, bits)
  fu <- if (is.null(xm)) zero else exp(ref_log_dens(xm, link))
  fd <- if (is.null(ym)) zero else exp(ref_log_dens(ym, link))
  dp_gap <- lapply(seq_along(gap), function(j) {
    (if (lo >= j + 1) -fu else zero) + (if (hi >= j + 1 && hi < n_cat) fd else zero)
  })
  list(logp = lp, p = exp(lp), dp_eta = fu - fd, dp_gap = dp_gap)
}

# Log category masses of a row's points, averaged with weights, by direct
# summation of each category's probability.
ref_log_mass <- function(eta, gap, link, weights = NULL, bits = ref_bits) {
  n_cat <- length(gap) + 2L
  w <- if (is.null(weights)) rep(1, length(eta)) else weights
  wm <- ref_mp(w, bits) / sum(ref_mp(w, bits))
  vapply(seq_len(n_cat), function(j) {
    s <- ref_mp(0, bits)
    for (i in which(w > 0)) {
      s <- s + wm[i] * ref_group_mp(eta[i], j - 1L, j, gap, link, bits)$p
    }
    as.numeric(log(s))
  }, numeric(1))
}

# The anchored conditional Dirichlet prior on the gaps, by the change of
# variables written out: s_k = F(eta* - c_k) / q* for k = 2, ..., C - 1 are
# uniform order statistics on (0, 1) with density (C - 2)!, and the log
# density on the gaps adds log |det ds/dgap|, here taken from the full
# Jacobian matrix rather than from its triangular structure.
ref_dirichlet_gap_logdens <- function(gap, link, bits = 256L) {
  n_gap <- length(gap)
  n_cat <- n_gap + 2L
  q <- ref_mp(n_cat - 1, bits) / n_cat
  eta_star <- switch(link,
    logit = log(q / (1 - q)),
    probit = Rmpfr::qnormI(q),
    cloglog = log(-log(1 - q))
  )
  if (n_gap == 0L) return(0)
  cut <- cumsum(ref_mp(gap, bits))
  jac <- matrix(0, n_gap, n_gap)
  for (k in seq_len(n_gap)) {
    for (j in seq_len(n_gap)) {
      if (j <= k) {
        jac[k, j] <- as.numeric(-exp(ref_log_dens(eta_star - cut[k], link)) / q)
      }
    }
  }
  as.numeric(lgamma(ref_mp(n_cat - 1, bits))) +
    as.numeric(determinant(jac, logarithm = TRUE)$modulus)
}
