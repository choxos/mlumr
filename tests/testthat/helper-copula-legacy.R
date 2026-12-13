# Integrations whose points, copula matrices, warnings and messages were
# captured before the exact copula maps, in `legacy-copula-captures.rds`.
# `cor_mapping = "legacy"` must reproduce them, up to the rounding that
# differs between platforms. Every value is a fixed sequence, so no random
# numbers are drawn.

.legacy_two_treatment <- function() {
  i <- seq_len(40)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), 8),
                    b = rep(c(0, 1, 1, 0, 0, 1, 0, 1), 5),
                    x = round(sin(1.3 * i) + 0.4 * rep(c(0, 1, 1, 0, 0, 1, 0, 1), 5), 3),
                    z = round(cos(0.7 * i), 3),
                    k = rep(c(0, 1, 2, 3, 1, 2, 0, 1), 5))
  agd <- data.frame(trt = "B", n = 80, r = 30, b_mean = 0.35, x_mean = 0.1,
                    x_sd = 0.9, z_mean = 0, z_sd = 0.7, k_mean = 1.2)
  covs <- c("b", "x", "z", "k")
  combine_data(
    set_ipd(ipd, "trt", "y", covs),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = paste0(covs, "_mean"),
            cov_sds = c(NA, "x_sd", "z_sd", NA),
            cov_types = c("binary", "continuous", "continuous", "continuous"))
  )
}

.legacy_two_treatment_distr <- function() {
  list(b = distr(qbern, prob = b_mean), x = distr(qnorm, mean = x_mean, sd = x_sd),
       z = distr(qnorm, mean = z_mean, sd = z_sd),
       k = distr(qpois, lambda = k_mean))
}

.legacy_bent <- function() {
  covs <- c("b", "x", "z", "k")
  m <- diag(4)
  m[1, 2] <- m[2, 1] <- 0.9
  m[1, 3] <- m[3, 1] <- 0.9
  m[2, 3] <- m[3, 2] <- 0.65
  dimnames(m) <- list(covs, covs)
  m
}

# The cases: each a function of extra arguments to add_integration().
.legacy_cases <- function() {
  two <- .legacy_two_treatment()
  net <- .net_data()
  user <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(c("x1", "x2"), c("x1", "x2")))
  list(
    two_ipd_spearman = function(...) {
      do.call(add_integration, c(list(two, n_int = 16L), .legacy_two_treatment_distr(),
                                 list(...)))
    },
    two_ipd_pearson = function(...) {
      do.call(add_integration, c(list(two, n_int = 16L, cor_adjust = "pearson"),
                                 .legacy_two_treatment_distr(), list(...)))
    },
    two_ipd_none = function(...) {
      do.call(add_integration, c(list(two, n_int = 16L, cor_adjust = "none"),
                                 .legacy_two_treatment_distr(), list(...)))
    },
    two_user_repaired = function(...) {
      do.call(add_integration, c(list(two, n_int = 32L, cor = .legacy_bent(),
                                      cor_adjust = "spearman"),
                                 .legacy_two_treatment_distr(), list(...)))
    },
    network_ipd = function(...) {
      do.call(add_integration, c(list(net, n_int = 16L), .net_distr(), list(...)))
    },
    network_user_by_study = function(...) {
      do.call(add_integration, c(list(net, n_int = 16L, cor = list(S4 = user)),
                                 .net_distr(), list(...)))
    }
  )
}

# Points, copula matrices, and the text of the warnings and messages.
.legacy_capture <- function(f, ...) {
  warnings <- messages <- character()
  d <- withCallingHandlers(
    f(...),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(points = d$integration_points,
       copula = lapply(d$integration_specs$studies, `[[`, "copula_cor"),
       warnings = warnings, messages = messages)
}
