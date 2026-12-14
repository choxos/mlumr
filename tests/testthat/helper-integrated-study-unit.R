# Data for the study unit under hierarchical intercepts: two treatments in
# six studies, the intercepts of the studies drawn around a mean per
# treatment with between-study SD 0.3, one covariate with slope 0.5.
#
#   S1  patient-level  A   60 patients
#   S2  patient-level  A   60
#   S3  aggregate      B  100
#   S4  aggregate      B  100
#   S5  aggregate      A  `n_large`, which informs its intercept well
#   S6  aggregate      B  100
#
# `drop` leaves studies out, so that a fit without a study can be compared
# with the study unit of the fit with every study. Whichever study is left
# out, each treatment keeps two studies, a patient-level study remains and
# A stays the first treatment, so the fit without it has the same
# parameters and priors.
.isu_data <- function(family = c("normal", "binomial"), drop = character(0),
                      n_large = NULL, seed = 2026) {
  family <- match.arg(family)
  withr::local_seed(seed)
  studies <- data.frame(
    study = paste0("S", 1:6), trt = c("A", "A", "B", "B", "A", "B"),
    ipd = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    n = c(60, 60, 100, 100,
          n_large %||% if (family == "normal") 600 else 1000, 100),
    shift = c(0, 0.3, -0.2, 0.4, 0.1, -0.3), stringsAsFactors = FALSE
  )
  mu <- -0.3 + 0.6 * (studies$trt == "B") + 0.3 * stats::rnorm(6)
  ipd <- list()
  agd <- list()
  for (s in seq_len(6)) {
    st <- studies[s, ]
    x <- stats::rnorm(st$n, st$shift)
    eta <- mu[s] + 0.5 * x
    y <- if (family == "normal") stats::rnorm(st$n, eta) else
      stats::rbinom(st$n, 1, stats::plogis(eta))
    if (st$study %in% drop) next
    if (st$ipd) {
      ipd[[length(ipd) + 1L]] <- set_ipd(
        data.frame(trt = st$trt, study = st$study, y = y, x = x),
        "trt", "y", "x", family = family, study = "study"
      )
    } else {
      agd[[length(agd) + 1L]] <- data.frame(
        trt = st$trt, study = st$study, n = st$n, r = sum(y), y_mean = mean(y),
        y_se = stats::sd(y) / sqrt(st$n), x_mean = mean(x), x_sd = stats::sd(x)
      )
    }
  }
  agd <- do.call(rbind, agd)
  outcome <- if (family == "normal") {
    list(outcome_n = "n", outcome_mean = "y_mean", outcome_se = "y_se")
  } else {
    list(outcome_n = "n", outcome_r = "r")
  }
  agd <- do.call(set_agd, c(list(agd, "trt", family = family, study = "study",
                                 cov_means = "x_mean", cov_sds = "x_sd"),
                            outcome))
  dat <- suppressMessages(combine_data(ipd = ipd, agd = list(agd)))
  add_integration(dat, n_int = 32L, verbose = FALSE,
                  x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
}

# The priors of these fits, written out so that a fit without a study has
# the priors of the fit with every study.
.isu_priors <- function() {
  list(prior_intercept = prior_normal(0, 5), prior_beta = prior_normal(0, 2),
       prior_sigma = prior_normal(0, 2), prior_trt = prior_normal(0, 3),
       prior_het = prior_normal(0, 0.5))
}

# log N(r | 0, diag(d) + tau^2 11'), by the determinant lemma and the
# Sherman-Morrison formula: the log density of an arm's residuals when its
# intercept is integrated over N(m, tau^2).
.isu_gaussian_arm <- function(r, d, tau) {
  d <- rep_len(d, length(r))
  a <- sum(1 / d)
  b <- sum(r / d)
  -0.5 * (length(r) * log(2 * pi) + sum(log(d)) + log1p(tau^2 * a) +
            sum(r^2 / d) - tau^2 * b^2 / (1 + tau^2 * a))
}

# The integrated log likelihood of each study of a normal fit with the
# identity link and hierarchical intercepts, in closed form from the drawn
# parameters: patients have variance sigma^2, an aggregate row se^2, and the
# rows of an arm share its intercept N(mu_0 + d_trt, tau^2).
.isu_normal_closed_form <- function(fit) {
  sd <- fit$stan_data
  dr <- fit$draws
  lay <- fit$layout
  x_ipd <- as.matrix(sd$X_ipd)
  n_cov <- ncol(x_ipd)
  x_agd <- t(vapply(seq_len(sd$n_agd_rows), function(k) {
    colMeans(matrix(sd$X_int[k, , ], ncol = n_cov))
  }, numeric(n_cov)))
  x_agd <- matrix(x_agd, ncol = n_cov)
  arm_of_col <- c(lay$mu_ipd, lay$mu_agd)
  study <- .study_columns(fit, length(lay$mu_ipd), length(lay$mu_agd))
  y <- c(sd$y_ipd, sd$y_agd)
  x <- rbind(x_ipd, x_agd)
  t(vapply(seq_len(nrow(dr)), function(d) {
    mean_trt <- dr[["mu_0[1]"]][d] +
      c(0, vapply(seq_len(sd$n_trt - 1L), function(t) {
        dr[[sprintf("d_trt[%d]", t)]][d]
      }, numeric(1)))
    var_row <- c(rep(dr$sigma[d]^2, length(lay$mu_ipd)), sd$se_agd^2)
    arm <- vapply(seq_len(sd$n_mu), function(a) {
      i <- which(arm_of_col == a)
      g <- sd$slope_of_mu[a]
      b <- vapply(seq_len(n_cov), function(c) {
        dr[[sprintf("beta[%d,%d]", g, c)]][d]
      }, numeric(1))
      r <- y[i] - mean_trt[sd$trt_of_mu[a]] - x[i, , drop = FALSE] %*% b
      .isu_gaussian_arm(as.vector(r), var_row[i], dr[["tau[1]"]][d])
    }, numeric(1))
    study_of_arm <- study[match(seq_len(sd$n_mu), arm_of_col)]
    vapply(sort(unique(study)), function(s) sum(arm[study_of_arm == s]),
           numeric(1))
  }, numeric(length(unique(study)))))
}

# A fit of `.sim_strata()` with draws from the program's generated
# quantities: a treatment with three studies, a study with arms of two
# treatments, arms of two rows.
.isu_strata_fit <- function(intercepts = "hierarchical", family = "binomial",
                            n_draws = 40L) {
  .estimand_fit(family, intercepts, sim = .sim_strata(family),
                n_draws = n_draws)
}

# Study j's integrated log likelihood, by the program of `fit` (the fit with
# every study), at each draw of `refit`, a fit without study j whose
# parameters other than `z_mu` have the same names and meaning. The
# deviations `z_mu` are integrated out, so they are set to zero.
.isu_held_out_terms <- function(fit, refit, j) {
  model <- .loo_mm_model(fit)
  cols <- .loo_mm_column_names(model$pars)
  draws <- matrix(0, nrow(refit$draws), length(cols),
                  dimnames = list(NULL, cols))
  kept <- !startsWith(model$pars, "z_mu.")
  draws[, kept] <- as.matrix(refit$draws[, cols[kept]])
  upars <- .loo_mm_unconstrain(model, draws)
  .study_integrated(model, fit, upars)[, j]
}

# log mean over the refit's draws of its held-out study's integrated
# likelihood, with the Monte Carlo SE of that log mean by the delta method
# and the effective size of the likelihood values over the refit's chains.
.isu_deletion_reference <- function(fit, refit, j) {
  held <- .isu_held_out_terms(fit, refit, j)
  top <- max(held)
  w <- exp(held - top)
  n_eff <- loo::relative_eff(matrix(w), chain_id = .chain_id(refit)) *
    length(w)
  list(elpd = top + log(mean(w)),
       mcse = stats::sd(w) / mean(w) / sqrt(n_eff))
}
