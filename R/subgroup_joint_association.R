# What the independence of a nominal split could hide --------------------------
#
# A joint arm with a table on a nominal group reads its cells as products of
# the two tables' margins (`.joint_nominal_cells()`): every odds ratio between
# the tables is one, and the fit cannot say otherwise. This file measures how
# far each marginal effect would move if they were associated, to first order.
#
# Let theta_j be the log odds ratio of the first table's designated level in
# level j of the second table against level L, theta_L = 0, the tables'
# margins held. The arm's law depends on the cell probabilities only through
# theta, and its derivative at a posterior draw is the score S_j
# (`.levels_log_law()`). Reweighting the posterior by the perturbed law moves
# the mean of an estimand g by sum_j delta_j Cov(g, S_j) to first order. With
# c_j that covariance and c_L = -sum_{j < L} c_j, the largest absolute
# movement over |delta_j - delta_k| <= log(OR) for every pair of levels is at
# a vertex, delta_j either 0 or log(OR) up to a shift, and is
# log(OR) sum_j max(c_j, 0), the same for the negative parts.

# Two screening conventions: the largest pairwise odds ratio considered, and
# the movement, in posterior SDs, above which an arm is named.
.joint_association_or <- 2
.joint_association_flag <- 0.5
# The draws the score is evaluated at, over the whole fit.
.joint_association_draws <- 400

#' The mean of the first row of a 2 by L table given its margins
#'
#' `E(x_1j)` under the normalized summands of `Z(w, (a, b))`, as
#' `.levels_log_z(moment = TRUE)` gives it, in time that grows with the
#' square root of the total rather than its square, so that it can be
#' evaluated at hundreds of draws. The counts are independent binomials `Y_j`
#' of `b_j` trials with odds `w_1j / w_2j`, given `sum_j Y_j = a`, and taking
#' one trial of column `j` as a success,
#' `E(Y_j | sum = a) = b_j p_j P(sum less that trial = a - 1) / P(sum = a)`.
#' Multiplying every odds by one constant leaves the conditional law as it is;
#' the constant that puts the mean of the sum at `a` makes both probabilities
#' those of a mode, which a discrete Fourier sum gives to rounding error.
#' @inheritParams .levels_log_z
#' @return Length L; `NaN` when no table has the margins and a positive
#'   weight.
#' @noRd
.levels_row_mean <- function(logw, b, a) {
  out <- numeric(length(b))
  # A cell of weight zero holds no patients, so it fixes its column.
  sure <- b > 0 & logw[2L, ] == -Inf
  never <- b > 0 & logw[1L, ] == -Inf
  if (any(sure & never)) return(rep(NaN, length(b)))
  out[sure] <- b[sure]
  a <- a - sum(b[sure])
  on <- b > 0 & !sure & !never
  t <- sum(b[on])
  if (a < 0 || a > t) return(rep(NaN, length(b)))
  if (a == 0) return(out)
  if (a == t) {
    out[on] <- b[on]
    return(out)
  }
  bj <- b[on]
  lo <- logw[1L, on] - logw[2L, on]
  mid <- stats::qlogis(a / t)
  tilt <- mid - lo[[1L]]
  if (diff(range(lo)) > 1e-9) {
    tilt <- stats::uniroot(function(s) sum(bj * stats::plogis(lo + s)) - a,
                           mid - rev(range(lo)), extendInt = "upX",
                           tol = 1e-6)$root
  }
  p <- stats::plogis(lo + tilt)
  # An odd number of frequencies above t: no alias, none at pi, where a factor
  # with p = 1/2 is zero, and each beyond the first stands for a conjugate
  # pair.
  M <- t + 1 + t %% 2
  # A term's modulus is at most exp(-V (1 - cos(angle))), V the variance of
  # the sum: the frequencies below exp(-45) are left out.
  V <- sum(bj * p * (1 - p))
  k <- 0:min((M - 1) / 2, ceiling(acos(max(-1, 1 - 45 / V)) * M / (2 * pi)))
  pair <- c(1, rep(2, length(k) - 1L))
  angle <- 2 * pi * k / M
  lz <- vapply(p, function(q) log(1 - q + q * exp(1i * angle)),
               complex(length(k)))
  lz <- matrix(lz, length(k))
  total <- as.vector(lz %*% bj)
  mass <- sum(pair * Re(exp(total - 1i * a * angle)))
  less <- total - 1i * (a - 1) * angle
  one <- vapply(seq_along(p), function(j) {
    sum(pair * Re(exp(less - lz[, j])))
  }, numeric(1))
  out[on] <- bj * p * one / mass
  out
}

#' Up to `n` draws, evenly spaced and the same number from each chain
#' @noRd
.even_draws <- function(chain_id, S, n) {
  if (length(chain_id) != S || anyNA(chain_id)) chain_id <- rep(1L, S)
  by_chain <- split(seq_len(S), chain_id)
  m <- min(lengths(by_chain), ceiling(n / length(by_chain)))
  rows <- unlist(lapply(by_chain, function(i) {
    i[round(seq(1, length(i), length.out = m))]
  }), use.names = FALSE)
  list(rows = rows, chain_id = as.integer(chain_id[rows]))
}

#' The cells of one joint arm at some draws of a fit
#'
#' The cell risks as the program's generated quantities compute them: the
#' mean of the inverse link over the points of each cell, on the log scale.
#' @param g The arm, by its place in the Stan data.
#' @param coef `.row_coefficient_draws()`.
#' @return A list: `log_u`, `log_v` (draws by cell, the logs of the risks and
#'   of their complements), `log_pi` (2 by L), `h`, `r` (margins as
#'   `.levels_log_law()` reads them).
#' @noRd
.joint_arm_draws <- function(fit, g, coef, rows) {
  sd <- fit$stan_data
  L <- sd$n_lev[[g]]
  a <- sd$mu_joint[[g]]
  mu <- coef$mu[rows, a]
  beta <- coef$beta[[sd$slope_of_mu[[a]]]][rows, , drop = FALSE]
  use <- seq_len(2L * L)
  cells <- lapply(use, function(c) {
    x <- matrix(sd$X_cell[g, c, , ], ncol = sd$n_cov)
    lp <- .binary_log_probs(as.vector(mu + beta %*% t(x)), fit$link)
    lapply(lp, function(v) {
      .levels_lse_rows(matrix(v, length(rows))) - log(nrow(x))
    })
  })
  bind <- function(nm) {
    matrix(unlist(lapply(cells, `[[`, nm)), nrow = length(rows))
  }
  full <- function(m) {
    m <- as.numeric(m[g, seq_len(L + 1L)])
    c(m, m[[1L]] - sum(m[-(1:2)]))
  }
  list(log_u = bind("event"), log_v = bind("nonevent"),
       log_pi = matrix(ifelse(sd$cell_in[g, use] == 1L, sd$log_pi[g, use],
                              -Inf), 2L, byrow = TRUE),
       h = full(sd$H), r = full(sd$R))
}

#' The score of one arm's law in the log odds ratios, draw by draw
#'
#' As the attribute `score` of `.levels_log_law()`, with a column for every
#' level: the last is minus the sum of the others, the derivative when the
#' other levels move together.
#' @param arm `.joint_arm_draws()`.
#' @return Draws by level.
#' @noRd
.joint_arm_score <- function(arm) {
  two <- function(v) matrix(v, 2L, byrow = TRUE)
  hb <- arm$h[-(1:2)]
  rb <- arm$r[-(1:2)]
  base <- .levels_row_mean(arm$log_pi, hb, arm$h[[2L]])
  score <- vapply(seq_len(nrow(arm$log_u)), function(s) {
    .levels_row_mean(arm$log_pi + two(arm$log_u[s, ]), rb, arm$r[[2L]]) +
      .levels_row_mean(arm$log_pi + two(arm$log_v[s, ]), hb - rb,
                       arm$h[[2L]] - arm$r[[2L]]) - base
  }, numeric(length(hb)))
  # The first row's total is fixed, so the levels sum to zero.
  t(score)
}

#' The largest movement of each estimand under an association in an arm
#'
#' Each part of the fit (a node of an estimated correlation, an imputation)
#' keeps its weight, so the covariances are taken within the parts and
#' averaged at those weights; the SD is that of all the draws of the mixture.
#' The Monte Carlo error is that of the mean of the centered products at the
#' vertex found (`.resolution_mc_error()`) within each part, added at the
#' weights.
#' @param parts A list, one per part: `score` (draws by level), `est` (the
#'   same draws by estimand), `chain_id` and `weight`.
#' @param sd The posterior SD of each estimand.
#' @return A data frame: `movement` and `mcse`, in posterior SDs.
#' @noRd
.joint_association_movement <- function(parts, sd) {
  center <- function(m) sweep(m, 2L, colMeans(m))
  weight <- vapply(parts, `[[`, numeric(1), "weight")
  each <- lapply(parts, function(p) {
    list(g = center(p$est), s = center(p$score), chain_id = p$chain_id)
  })
  cov_of <- function(p) crossprod(p$g, p$s) / (nrow(p$g) - 1)
  c_all <- Reduce(`+`, Map(function(p, w) w * cov_of(p), each, weight))
  size <- log(.joint_association_or) / ifelse(sd > 0, sd, NA_real_)
  mcse <- vapply(seq_along(sd), function(e) {
    if (is.na(size[[e]]) || anyNA(c_all[e, ])) return(NA_real_)
    up <- c_all[e, ] > 0
    se <- vapply(each, function(p) {
      x <- p$g[, e] * rowSums(p$s[, up, drop = FALSE])
      .resolution_mc_error(x - mean(x), p$chain_id)
    }, numeric(1))
    # The parts are sampled at one seed, so their errors can move together:
    # the sum bounds the error whatever their correlation.
    size[[e]] * sum(weight * se)
  }, numeric(1))
  data.frame(movement = size * rowSums(pmax(c_all, 0)), mcse = mcse)
}

#' The arms of a fit read under the independence of a nominal split
#' @return The arms' places in the Stan data, named by their labels.
#' @noRd
.joint_independent_arms <- function(fit) {
  cells <- fit$data$joint_cells
  if (!length(cells)) return(integer(0))
  rows <- vapply(cells, function(cl) {
    identical(cl$cor_source, "independent")
  }, logical(1))
  if (!any(rows)) return(integer(0))
  at <- match(names(cells)[rows], as.character(fit$stan_data$joint_row))
  names(at) <- vapply(cells[rows], function(cl) {
    .subgroup_arm_label(cl$study, cl$trt)
  }, character(1))
  at
}

#' How far each marginal effect could move under an association
#'
#' @param fit An `mlumr_fit` or an `mlumr_mi_fit`.
#' @return `NULL` without an arm read under independence; else a data frame
#'   of one row per arm and marginal effect: `arm`, `estimand`, `movement`,
#'   `mcse` and `flag` (`TRUE` when the movement exceeds the convention by
#'   more than two Monte Carlo errors, `FALSE` when it is below it by as
#'   much, else `NA`).
#' @noRd
.joint_association <- function(fit) {
  first <- if (inherits(fit, "mlumr_mi_fit")) fit$fits[[1L]] else fit
  if (!length(.joint_independent_arms(first))) return(NULL)
  parts <- .resolution_parts(fit)
  watch <- .resolution_watch(fit, list(), NULL)
  weight <- vapply(parts, `[[`, numeric(1), "proportion")
  read <- lapply(parts, function(p) {
    est <- .resolution_estimands(p$fit, watch)
    coef <- .row_coefficient_draws(p$fit)
    if (is.character(coef)) stop(coef, call. = FALSE)
    at <- .even_draws(p$fit$chain_ids, nrow(est$draws),
                      max(50, .joint_association_draws * p$proportion))
    arms <- .joint_independent_arms(p$fit)
    list(est = est, at = at, score = lapply(arms, function(g) {
      .joint_arm_score(.joint_arm_draws(p$fit, g, coef, at$rows))
    }))
  })
  # The SD of the mixture, from every draw.
  m <- vapply(read, function(p) colMeans(p$est$draws),
              numeric(ncol(read[[1L]]$est$draws)))
  v <- vapply(read, function(p) apply(p$est$draws, 2L, stats::var),
              numeric(ncol(read[[1L]]$est$draws)))
  m <- matrix(m, ncol = length(read))
  v <- matrix(v, ncol = length(read))
  sd <- sqrt(drop((v + (m - drop(m %*% weight))^2) %*% weight))
  out <- lapply(names(read[[1L]]$score), function(arm) {
    data.frame(
      arm = arm, estimand = read[[1L]]$est$labels$estimand,
      .joint_association_movement(Map(function(p, w) {
        list(score = p$score[[arm]],
             est = p$est$draws[p$at$rows, , drop = FALSE],
             chain_id = p$at$chain_id, weight = w)
      }, read, weight), sd),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  lo <- out$movement - 2 * out$mcse > .joint_association_flag
  hi <- out$movement + 2 * out$mcse > .joint_association_flag
  out$flag <- ifelse(lo == hi, lo, NA)
  out
}

#' What to do about a flagged arm
#' @noRd
.joint_association_advice <- paste0(
  "refit with set_agd(subgroup_method = \"primary\"), or give one of the ",
  "arm's two tables only, and read both fits"
)

#' Name the arms whose assumed independence could move a marginal effect
#'
#' The entry point for `mlumr()` and `check_diagnostics()`, beside
#' `.resolution_message()`: one warning of class `mlumr_joint_association`,
#' muffled for the parts of a fit by `.resolution_quietly()`. A measure that
#' cannot be computed is said and does not stop the fit.
#' @noRd
.warn_joint_association <- function(fit) {
  if (isTRUE(fit$resolution_part)) return(invisible(NULL))
  tab <- tryCatch(.joint_association(fit), error = function(e) {
    message("How far an association of a nominal split could move the ",
            "effects was not computed: ", conditionMessage(e))
    NULL
  })
  arms <- unique(tab$arm[tab$flag %in% TRUE])
  if (length(arms)) {
    warning(structure(
      class = c("mlumr_joint_association", "warning", "condition"),
      list(message = sprintf(paste0(
        "An association between the two subgroup tables of %s, which the fit ",
        "holds independent, could move a marginal effect by more than %s ",
        "posterior SDs (nominal_independence(fit)); %s."
      ), .and_list(arms), format(.joint_association_flag),
      .joint_association_advice), call = NULL)
    ))
  }
  invisible(tab)
}

#' Print the movements under an association
#' @noRd
.print_joint_association <- function(tab, digits = 3) {
  if (is.null(tab)) return(invisible(NULL))
  cat(sprintf(paste0(
    "\nSubgroup tables the fit holds independent: the largest first-order ",
    "movement of\neach marginal effect, in posterior SDs, over associations ",
    "whose pairwise odds\nratios are at most %s (flag: above %s by more than ",
    "two Monte Carlo errors; NA:\nwithin them)\n"
  ), format(.joint_association_or), format(.joint_association_flag)))
  show <- tab
  show$movement <- signif(show$movement, digits)
  show$mcse <- signif(show$mcse, digits)
  print(show, row.names = FALSE)
  if (any(tab$flag %in% TRUE)) {
    cat("For a flagged arm, ", .joint_association_advice, ".\n", sep = "")
  }
  invisible(NULL)
}
