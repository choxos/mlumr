# check_integration() for the cells of joint arms -----------------------------
#
# A joint arm (set_agd(subgroup_method = "joint")) is integrated over four
# cells, the crossings of its two tables, each with its own points
# (.joint_cell_points()), probability and reported share
# (.joint_reported_shares()). Each cell is judged as a row: its points
# against the conditional law they are drawn from, at twice n_int, and its
# probability and reported share against the declarations, by the budgets of
# `.grid_budget`.


#' Composite Gauss Legendre nodes on (0, 1)
#'
#' Panels shrink geometrically toward both ends, where a quantile function
#' of a normal law is steep; `mid` panels of equal width cover the middle.
#' @return A list: `v` (nodes) and `w` (weights summing to one).
#' @noRd
.unit_nodes <- function(order = 20L, deepest = 30L, mid = 8L) {
  geo <- 2^-(deepest:2)
  edges <- c(0, geo, seq(0.25, 0.75, length.out = mid + 1L), 1 - rev(geo), 1)
  edges <- sort(unique(edges))
  gl <- .gauss_legendre(order)
  half <- diff(edges) / 2
  mid_pt <- (edges[-1L] + edges[-length(edges)]) / 2
  v <- as.vector(outer(gl$x, half) + rep(mid_pt, each = length(gl$x)))
  w <- as.vector(outer(gl$w, half))
  list(v = v, w = w / sum(w))
}


#' The law of every covariate in one cell of a joint arm
#'
#' In cell `(l1, l2)` the first table's score `z1` has the density
#' `phi(z1) P(z2 in i2 | z1) / pi` on `i1`, the second `z2` given `z1` is a
#' normal law truncated to `i2`, and each other score is
#' `B_k (z1, z2) + e_k`, `e_k` normal with the conditional variance of the
#' copula (`.copula_given_factor()`). The expectations are quadratures, built
#' independently of the cell's points: `z1` at composite Gauss Legendre levels
#' of its law, inverted exactly (`.joint_first_scores()`); `z2` at such levels
#' of its truncated law (`.trunc_norm_q()`); an integer-valued other covariate
#' through its cumulative probabilities, `P(X <= x | z1, z2) =
#' pnorm((qnorm(F(x)) - m) / s)`, exactly. A quantile function may be steep
#' anywhere on the scale of its score, where no fixed nodes hold it, so a
#' continuous covariate is integrated over its own score by adaptive
#' quadrature (`.score_moments()`), against the density of that score in the
#' cell: `phi(t) P(other table's score in the cell | t)` for a table
#' covariate, and the mean over the levels of `z1` of the density of `t`
#' given `z1` and `z2` in `i2` for another. An integer-valued table covariate
#' is a step function of its
#' score, which no fixed quadrature integrates to the accuracy of the
#' budgets: its cumulative probabilities are bivariate normal probabilities
#' (`.cell_table_levels()`). Every variance is a mean of squared deviations
#' from the mean, never a raw second moment less the squared mean, which
#' loses the variance of a covariate whose location is large against its
#' spread.
#' @return A list by covariate: `type` (`"continuous"`, `"discrete"` or
#'   `"constant"`), `mean`, `sd`, and for a discrete one `levels` and `cdf`.
#' @noRd
.cell_law <- function(cl, cell, st, row, covs) {
  lv <- list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L))[[cell]]
  i1 <- cl$z[[1L]][[lv[[1L]]]]
  i2 <- cl$z[[2L]][[lv[[2L]]]]
  rho <- cl$rho
  # The table covariates by name among `covs`, the generator's dimensions:
  # `cl$j` indexes the model's covariates, which differ when a categorical
  # group's indicators come before a table covariate.
  j <- match(cl$covs, covs)
  sd2 <- sqrt((1 - rho) * (1 + rho))
  n1 <- .unit_nodes(20L, 30L, 8L)
  n2 <- .unit_nodes(10L, 20L, 4L)
  z1 <- as.vector(.joint_first_scores(n1$v, i1, i2, rho))
  z1 <- pmin(pmax(z1, max(i1[[1L]], -37)), min(i1[[2L]], 8.2))
  Z1 <- rep(z1, each = length(n2$v))
  W2 <- rep(n2$v, times = length(z1))
  w <- rep(n1$w, each = length(n2$v)) * rep(n2$w, times = length(z1))
  Z2 <- rho * Z1 + sd2 * .trunc_norm_q(W2, (i2[[1L]] - rho * Z1) / sd2,
                                       (i2[[2L]] - rho * Z1) / sd2)
  Z2 <- pmin(pmax(Z2, max(i2[[1L]], -37)), min(i2[[2L]], 8.2))
  given <- if (length(covs) > 2L) .copula_given_factor(st$copula_cor, j)
  out <- list()
  for (v in seq_along(covs)) {
    d <- st$ds[[covs[[v]]]]
    discrete <- unname(get_distribution_type(d, data = row)) != "continuous"
    if (v %in% j) {
      x <- eval_distr(d, stats::pnorm(if (v == j[[1L]]) Z1 else Z2), row)
      # Averaged about a value of its own, so that rounding of the weights'
      # sum does not move a mean far from zero.
      m <- x[[1L]] + sum(w * (x - x[[1L]]))
      if (max(x) - min(x) <= .spread_floor(m)) {
        out[[covs[[v]]]] <- list(type = "constant", mean = x[[1L]], sd = 0)
        next
      }
      first <- v == j[[1L]]
      own <- if (first) i1 else i2
      other <- if (first) i2 else i1
      out[[covs[[v]]]] <- if (discrete) {
        .cell_table_levels(d, row, own, other, rho)
      } else {
        .score_moments(
          function(t) eval_distr(d, stats::pnorm(t), row),
          function(t) {
            exp(stats::dnorm(t, log = TRUE) +
                  .log_norm_interval((other[[1L]] - rho * t) / sd2,
                                     (other[[2L]] - rho * t) / sd2))
          },
          range(if (first) Z1 else Z2)
        )
      }
      next
    }
    k <- match(v, given$rest)
    b <- given$B[k, ]
    mu <- b[[1L]] * Z1 + b[[2L]] * Z2
    s <- sqrt(sum(given$L[, k]^2))
    if (discrete) {
      lt <- .distr_level_tail(d, row)
      if (!length(lt$k)) {
        out[[covs[[v]]]] <- list(type = "constant", mean = lt$lo, sd = 0)
        next
      }
      thr <- stats::qnorm(1 - lt$upper)
      cdf <- vapply(thr, function(t) {
        if (s < 1e-12) sum(w * (mu <= t)) else
          sum(w * stats::pnorm((t - mu) / s))
      }, 0)
      out[[covs[[v]]]] <- .discrete_law(lt, cdf)
    } else {
      # A covariate declared constant through a continuous quantile function
      # (an SD of zero) is a constant in every cell (`.score_moments()`),
      # judged by equality as a table covariate constant in the cell is.
      out[[covs[[v]]]] <- .score_moments(
        function(t) eval_distr(d, stats::pnorm(t), row),
        .cell_other_density(z1, n1$w, i2, rho, st$copula_cor[v, j]),
        pmin(pmax(range(mu) + c(-8.5, 8.5) * s, -37), 8.2)
      )
    }
  }
  out
}


#' The density of another covariate's score in one cell of a joint arm
#'
#' The mean over the first table's score `z1`, at levels of its law in the
#' cell with weights `w`, of the density of the score `t` given `z1` and the
#' second table's score in `i2`: the normal density of `t` given `z1` times
#' `P(z2 in i2 | z1, t) / P(z2 in i2 | z1)`.
#' @param rho The latent correlation of the table scores; `r` those of the
#'   covariate's score with each of them.
#' @return A vectorized function of `t`.
#' @noRd
.cell_other_density <- function(z1, w, i2, rho, r) {
  s2 <- sqrt((1 - rho) * (1 + rho))
  s_t <- sqrt((1 - r[[1L]]) * (1 + r[[1L]]))
  b <- (r[[2L]] - rho * r[[1L]]) / s_t^2
  s2t <- sqrt(s2^2 - (b * s_t)^2)
  given_z1 <- .log_norm_interval((i2[[1L]] - rho * z1) / s2,
                                 (i2[[2L]] - rho * z1) / s2)
  function(t) {
    at <- rep(t, each = length(z1))
    m2 <- rho * z1 + b * (at - r[[1L]] * z1)
    f <- stats::dnorm(at, r[[1L]] * z1, s_t, log = TRUE) - given_z1 +
      .log_norm_interval((i2[[1L]] - m2) / s2t, (i2[[2L]] - m2) / s2t)
    colSums(matrix(w * exp(f), length(z1)))
  }
}


#' Mean and SD of a covariate from the density of its score
#'
#' Composite Gauss Legendre quadrature over the score. A panel is halved
#' until its share of the probability, of the mean and of the variance moves
#' by less than `1e-6` of the total (the mean's in SDs), so a quantile
#' function steep at any place is resolved there. The variance is a mean of
#' squared deviations from a value inside the law, never a raw second moment
#' less the squared mean.
#' @param x The covariate as a vectorized function of its score; `density`
#'   the density of the score, up to a constant factor; `ends` the range that
#'   holds the score but for a negligible probability.
#' @return As an entry of `.cell_law()`: `type` (`"continuous"`, or
#'   `"constant"` when the covariate spans no more than the rounding at its
#'   value), `mean` and `sd`.
#' @noRd
.score_moments <- function(x, density, ends) {
  gl <- .gauss_legendre(10L)
  nodes <- function(a, b) {
    rep((a + b) / 2, each = 10L) + as.vector(outer(gl$x, (b - a) / 2))
  }
  cuts <- seq(ends[[1L]], ends[[2L]],
              length.out = 1L + ceiling(ends[[2L]] - ends[[1L]]))
  a <- cuts[-length(cuts)]
  b <- cuts[-1L]
  at <- x(nodes(a, b))
  if (max(at) - min(at) <= .spread_floor(at[[1L]])) {
    return(list(type = "constant", mean = at[[1L]], sd = 0))
  }
  center <- at[[which.max(density(nodes(a, b)))]]
  # Probability, mean and second moment about `center` of each panel.
  parts <- function(a, b) {
    t <- nodes(a, b)
    f <- density(t) * as.vector(outer(gl$w, (b - a) / 2))
    dev <- x(t) - center
    vapply(list(f, f * dev, f * dev^2),
           function(v) colSums(matrix(v, 10L)), numeric(length(a)))
  }
  whole <- matrix(parts(a, b), ncol = 3L)
  done <- numeric(3L)
  for (halving in 1:60) {
    mid <- (a + b) / 2
    left <- matrix(parts(a, mid), ncol = 3L)
    right <- matrix(parts(mid, b), ncol = 3L)
    total <- done + colSums(left + right)
    m <- total[[2L]] / total[[1L]]
    v <- total[[3L]] / total[[1L]] - m^2
    off <- abs(left + right - whole) >
      rep(1e-6 * total[[1L]] * c(1, sqrt(max(v, 0)), max(v, 0)),
          each = length(a))
    split <- rowSums(off) > 0
    done <- done + colSums((left + right)[!split, , drop = FALSE])
    if (!any(split)) break
    whole <- rbind(left[split, , drop = FALSE], right[split, , drop = FALSE])
    left_end <- a[split]
    right_end <- b[split]
    a <- c(left_end, mid[split])
    b <- c(mid[split], right_end)
  }
  list(type = "continuous", mean = center + m, sd = sqrt(v))
}


#' The law of an integer-valued table covariate in one cell of a joint arm
#'
#' The covariate is `X = F^-1(Phi(Z))` for its table's score `Z`, so
#' `X <= k` is `Z <= t_k`, `t_k = qnorm(P(X <= k))`, at every level `k` of
#' the declared margin (`.distr_level_tail()`). In the cell `Z` lies in `iz`
#' and the other table's score in `io`, each a half line, so
#' `P(X <= k | cell)` is the probability of `Z in iz`, `Z <= t_k` and the
#' other score in `io` over the cell's probability: an orthant, or the
#' difference of two, of the bivariate normal law at the latent correlation
#' (`.log_orthant()`), exactly rather than by quadrature over the steps of
#' `X`.
#' @param d The covariate's declared distribution; `row` its row.
#' @param iz,io The latent intervals of the covariate's table and the other
#'   table in the cell.
#' @param rho The latent correlation of the two scores.
#' @return As an entry of `.cell_law()`, of type `"discrete"`.
#' @noRd
.cell_table_levels <- function(d, row, iz, io, rho) {
  lt <- .distr_level_tail(d, row)
  if (!length(lt$k)) return(list(type = "constant", mean = lt$lo, sd = 0))
  so <- .joint_side(io)
  orth <- function(sign, at) {
    exp(.log_orthant(at, so[["at"]], sign * so[["sign"]] * rho))
  }
  sz <- .joint_side(iz)
  p_cell <- orth(sz[["sign"]], sz[["at"]])
  thr <- stats::qnorm(lt$upper, lower.tail = FALSE)
  joint <- vapply(thr, function(t) {
    if (iz[[1L]] == -Inf) {
      orth(1, min(iz[[2L]], t))
    } else if (t <= iz[[1L]]) {
      0
    } else {
      p_cell - orth(-1, -t)
    }
  }, 0)
  .discrete_law(lt, pmin(pmax(joint / p_cell, 0), 1))
}


#' Moments of an integer-valued law from its cumulative probabilities
#'
#' @param lt The levels of the margin (`.distr_level_tail()`): `lo` and `k`,
#'   the levels below the upper end of the support, which `k + 1` closes.
#' @param cdf `P(X <= k)` at each level of `k`.
#' @return A list: `type` `"discrete"`, `levels` (`k`), `cdf`, `mean` and
#'   `sd`, the latter a mean of squared deviations from the mean.
#' @noRd
.discrete_law <- function(lt, cdf) {
  vals <- c(lt$k, lt$k[[length(lt$k)]] + 1)
  p <- pmax(diff(c(0, cdf, 1)), 0)
  m <- sum(p * vals)
  list(type = "discrete", levels = lt$k, cdf = cdf, mean = m,
       sd = sqrt(sum(p * (vals - m)^2)))
}


#' Weights of a joint arm's cell points: `1 / n_int` in a cell of positive
#' probability (or one whose probability is not a number), 0 in a cell of
#' probability zero, which holds no patient
#' @noRd
.cell_weights <- function(cl) {
  n <- dim(cl$X)[[2L]]
  held <- !cl$log_pi %in% -Inf
  matrix(rep(held / n, n), length(held), n)
}


#' Can the law of a cell be computed: a finite correlation and table bounds
#' that are numbers
#' @noRd
.cell_law_defined <- function(cl, cell) {
  lv <- list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L))[[cell]]
  bounds <- c(cl$z[[1L]][[lv[[1L]]]], cl$z[[2L]][[lv[[2L]]]])
  is.finite(cl$rho) && !anyNA(bounds)
}


#' A cell's reported share against its probability, in standard errors
#'
#' The reported share of a cohort of `N` patients is a count over `N`, so it
#' departs from the cell probability `p` by sampling alone: the difference is
#' standardized by the multinomial standard error `sqrt(p (1 - p) / N)` of a
#' share at that size. A probability of zero or one has no spread and is
#' judged by equality (`Inf` when unequal); an input that is not a number
#' gives `NaN`.
#' @noRd
.share_z <- function(q, p, N) {
  if (!all(is.finite(c(q, p, N))) || N <= 0) return(NaN)
  se <- sqrt(p * (1 - p) / N)
  if (se <= 0) return(if (abs(q - p) <= 1e-12) 0 else Inf)
  (q - p) / se
}


#' Judge the cells of the joint arms of one data set
#'
#' @param data The data checked; `doubled` the same data rebuilt at twice
#'   `n_int` under the stored construction (`.regenerate_integration()`).
#'   Where `doubled` was drawn from another latent matrix, the correlation
#'   check_integration() was given, its cells are the law judged against.
#' @param node The node of a pooled latent correlation, `NA` otherwise.
#' @return A data frame, one line per arm, cell and covariate: `agd_row`
#'   (the arm's record row), `study`, `treatment`, `node`, `cell`
#'   (`"11"`, `"10"`, `"01"`, `"00"`, first table's level first), `rho`,
#'   `covariate`, `mean_current`, `mean_doubled`, `mean_target`,
#'   `sd_current`, `sd_doubled`, `sd_target` (the cell's law), `grid_error`,
#'   `resolution_error`, `probability`, `probability_error`,
#'   `reported_share`, `share_z` (`.share_z()`) and `share_error`, its
#'   absolute value over 3. An error that is not a number is kept as `NaN`.
#' @noRd
.joint_cell_table <- function(data, doubled, node = NA_integer_) {
  agd <- data$agd$data
  cells <- data$joint_cells
  if (!length(cells)) return(NULL)
  covs <- data$covariates
  n_int <- data$n_int
  out <- list()
  for (nm in names(cells)) {
    cl <- cells[[nm]]
    cl2 <- doubled$joint_cells[[nm]]
    k <- cl$row
    spec_of <- function(d) {
      Filter(function(s) k %in% s$rows, d$integration_specs$studies)[[1L]]
    }
    st <- spec_of(data)
    row <- as.list(agd[k, , drop = FALSE])
    # A declared categorical group, a further covariate of the cells, is
    # judged on its level code, as the rows are.
    groups <- .spec_groups(st)
    dcovs <- .spec_draw_names(st, covs)
    # The cells' stored indicators are what the likelihood reads, so every
    # point of a cell of positive probability must hold one level of each
    # group before the collapse, which cannot see an impossible profile.
    arm <- .subgroup_arm_label(agd[[".study"]][[k]], agd[[".trt"]][[k]])
    X1 <- .collapse_checked(cl$X, groups,
                            sprintf("The cell points of joint arm %s", arm),
                            .cell_weights(cl), unit = "cell",
                            labels = names(cl$log_pi))
    X2 <- .collapse_checked(cl2$X, groups, sprintf(
      "The cell points of joint arm %s at twice n_int", arm
    ), .cell_weights(cl2), unit = "cell", labels = names(cl2$log_pi))
    # The points are read; what follows is the law they are judged against.
    st2 <- spec_of(doubled)
    if (!identical(unname(st$copula_cor), unname(st2$copula_cor))) {
      st <- st2
      cl <- cl2
    }
    # The cell probabilities against the declared margins: the two tables'
    # level probabilities from the declared distributions, and one in all.
    margin <- vapply(1:2, function(t) {
      zz <- cl$z[[t]]$level
      stats::pnorm(zz[[2L]]) - stats::pnorm(zz[[1L]])
    }, 0)
    pi <- exp(cl$log_pi)
    prob_err <- .max_or_nan(c(abs(sum(pi) - 1),
                              abs(pi[[1L]] + pi[[2L]] - margin[[1L]]),
                              abs(pi[[1L]] + pi[[3L]] - margin[[2L]]),
                              cl$pi_check[["abs_dev"]])) / 1e-8
    big_n <- agd[[".n"]][[k]]
    # A cell of probability zero holds no patient and no point; any other
    # cell is judged, one whose probability is not a number included.
    for (cell in which(!cl$log_pi %in% -Inf)) {
      # A cell whose correlation or table bounds are not numbers has no law
      # to compute: not finite. Any other failure of the law is an error of
      # the check, raised as such, never a verdict.
      law <- if (.cell_law_defined(cl, cell)) {
        .cell_law(cl, cell, st, row, dcovs)
      }
      share_z <- .share_z(cl$q[[cell]], pi[[cell]], big_n)
      for (v in dcovs) {
        x <- X1[cell, , v]
        x2 <- X2[cell, , v]
        g <- law[[v]] %||% list(type = "continuous", mean = NaN, sd = NaN)
        gm <- mean(x)
        gs <- sqrt(mean((x - gm)^2))
        dm <- mean(x2)
        ds <- sqrt(mean((x2 - dm)^2))
        # A constant is judged to the rounding at its value.
        tol <- if (is.finite(g$mean)) .spread_floor(g$mean) else 0
        # A point that is not a finite number (NaN, NA, Inf or -Inf) cannot
        # be judged by any comparison: its error is not finite, on the grid
        # it belongs to, before any equality or cumulative probability.
        bad <- c(grid = !all(is.finite(x)), res = !all(is.finite(c(x, x2))))
        errs <- if (all(bad)) c(grid = NaN, res = NaN) else switch(
          g$type,
          constant = c(grid = if (all(abs(x - g$mean) <= tol)) 0 else Inf,
                       res = if (all(abs(x2 - g$mean) <= tol)) 0 else Inf),
          discrete = {
            emp <- vapply(g$levels, function(a) mean(x <= a), 0)
            emp2 <- vapply(g$levels, function(a) mean(x2 <= a), 0)
            # A cumulative probability over the sum of the two grids'
            # rounding, as for a binary margin of a row.
            e <- c(grid = max(abs(emp - g$cdf)) * 2 * n_int,
                   res = max(abs(emp - emp2)) / (0.75 / n_int))
            # A value between two levels or beyond the last moves none of
            # these probabilities, and the likelihood reads it.
            held <- c(g$levels, g$levels[[length(g$levels)]] + 1)
            e[c(!all(x %in% held), !all(c(x, x2) %in% held))] <- Inf
            e
          },
          continuous = if (!isTRUE(g$sd > 0)) {
            # A law whose SD is not positive or not a number has no scale
            # to judge by: not finite, never dropped.
            c(grid = NaN, res = NaN)
          } else {
            c(grid = .max_or_nan(c(abs(gm - g$mean) / (.grid_budget$mean * g$sd),
                                   abs(gs - g$sd) / (.grid_budget$sd * g$sd))),
              res = .max_or_nan(c(abs(gm - dm) / (.grid_budget$mean * g$sd),
                                  abs(gs - ds) / (.grid_budget$sd * g$sd))))
          }
        )
        errs[bad] <- NaN
        out[[length(out) + 1L]] <- data.frame(
          agd_row = k, study = as.character(agd[[".study"]])[[k]],
          treatment = as.character(agd[[".trt"]])[[k]], node = node,
          cell = names(cl$log_pi)[[cell]], rho = cl$rho, covariate = v,
          mean_current = gm, mean_doubled = dm, mean_target = g$mean,
          sd_current = gs, sd_doubled = ds, sd_target = g$sd,
          grid_error = unname(errs[["grid"]]),
          resolution_error = unname(errs[["res"]]),
          probability = pi[[cell]], probability_error = prob_err,
          reported_share = cl$q[[cell]], share_z = share_z,
          share_error = abs(share_z) / 3,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}


#' The cells of every joint arm, at the nodes the fit uses
#'
#' A joint arm whose latent correlation was estimated from patient-level data
#' with a standard error is fitted at the three nodes of its distribution
#' (`.joint_pooling_nodes()`); its cells are judged at each node, on the data
#' of that node (`.joint_node_data()`), the `node` column naming it. Any
#' other arm is judged once, `node` `NA`.
#' @param doubled With a correlation given to check_integration(), the data
#'   rebuilt at it and at twice `n_int`; `NULL` rebuilds `data` as stored.
#' @return A list: `cells` (`.joint_cell_table()`, rounded) and `verdict`
#'   (`cell_moments`, `cell_resolution`, `cell_probabilities`,
#'   `cell_shares`), `NULL` without joint arms.
#' @noRd
.joint_cell_checks <- function(data, doubled = NULL) {
  if (!length(data$joint_cells)) return(NULL)
  quiet <- function(x) suppressMessages(suppressWarnings(x))
  nodes <- suppressMessages(.joint_pooling_nodes(doubled %||% data))
  at_node <- function(d, k) {
    if (is.null(k)) d else quiet(.joint_node_data(d, nodes, k))
  }
  one <- function(k = NULL) {
    d <- at_node(data, k)
    d2 <- if (is.null(doubled)) {
      quiet(.regenerate_integration(d, n_int = data$n_int * 2L))$data
    } else {
      at_node(doubled, k)
    }
    .joint_cell_table(d, d2, if (is.null(k)) NA_integer_ else nodes$node[[k]])
  }
  cells <- if (is.null(nodes)) one() else
    do.call(rbind, lapply(seq_len(nrow(nodes)), one))
  verdict <- list(
    cell_moments = .error_verdict(cells$grid_error, "close"),
    cell_resolution = .error_verdict(cells$resolution_error, "stable"),
    cell_probabilities = .error_verdict(cells$probability_error, "close"),
    cell_shares = .error_verdict(cells$share_error, "close")
  )
  num <- vapply(cells, is.double, logical(1))
  cells[num] <- lapply(cells[num], round, 6L)
  list(cells = cells, verdict = verdict)
}


#' Add the cells of joint arms to a check's result
#'
#' With `rows` (data of the second shape), each arm's record row reads
#' `points` `"joint cells"` and gains the verdicts of its own cells
#' (`cell_moments`, `cell_resolution`, `cell_probabilities`, `cell_shares`;
#' `NA` on other rows), which enter its `worst` and its `status`.
#' @noRd
.with_joint_cell_checks <- function(out, data, doubled = NULL) {
  jc <- .joint_cell_checks(data, doubled)
  if (is.null(jc)) return(out)
  out$verdict <- c(out$verdict, jc$verdict)
  out$cells <- jc$cells
  if (!is.null(out$rows)) out$rows <- .rows_with_cells(out$rows, jc$cells)
  out
}


#' Fold the verdicts of each joint arm's cells into its record row
#' @noRd
.rows_with_cells <- function(rows, cells) {
  cols <- c(cell_moments = "grid_error", cell_resolution = "resolution_error",
            cell_probabilities = "probability_error",
            cell_shares = "share_error")
  passes <- c(cell_moments = "close", cell_resolution = "stable",
              cell_probabilities = "close", cell_shares = "close")
  for (nm in names(cols)) rows[[nm]] <- NA_character_
  verdict_cols <- setdiff(names(rows), c("agd_row", "input_row", "study",
                                         "treatment", "points", "worst",
                                         "status"))
  for (r in unique(cells$agd_row)) {
    i <- which(rows$agd_row == r)
    cr <- cells[cells$agd_row == r, , drop = FALSE]
    for (nm in names(cols)) {
      v <- .error_verdict(cr[[cols[[nm]]]], passes[[nm]])
      rows[[nm]][i] <- if (v == "stable") "close" else v
    }
    rows$points[i] <- "joint cells"
    rows$worst[i] <- .max_or_nan(c(rows$worst[i], unlist(lapply(
      cols, function(col) .max_or_nan(cr[[col]])
    ))))
    rows$status[i] <- .row_status(unlist(rows[i, verdict_cols]))
  }
  rows
}


#' Print the summary of the cells of joint arms
#' @noRd
.print_joint_cells <- function(out) {
  cells <- out$cells
  if (is.null(cells)) return(invisible())
  worst <- function(col) .max_or_nan(cells[[col]])
  arms <- unique(cells[, c("study", "treatment")])
  cat(sprintf("Joint arms: %d, %s; four cells each%s.\n", nrow(arms),
              paste(sprintf("%s (%s)", arms$study, arms$treatment),
                    collapse = ", "),
              if (any(!is.na(cells$node))) {
                ", judged at the three nodes of an estimated correlation"
              } else {
                ""
              }))
  fmt <- paste0(
    "  cell points against their laws: largest error %.3f (%s)\n",
    "  cell points between the two grids: %.3f (%s)\n",
    "  cell probabilities against the declared margins: %.3g (%s)\n",
    "  reported shares against the cell probabilities, in units of three\n",
    "  standard errors of a share at the cohort's size: %.3f (%s)\n"
  )
  v <- out$verdict
  cat(sprintf(fmt, worst("grid_error"), v$cell_moments,
              worst("resolution_error"), v$cell_resolution,
              worst("probability_error"), v$cell_probabilities,
              worst("share_error"), v$cell_shares))
  invisible()
}
