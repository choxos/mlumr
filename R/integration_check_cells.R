# check_integration() for the cells of joint arms -----------------------------
#
# A joint arm (set_agd(subgroup_method = "joint")) is integrated over the
# cells of its two tables, the crossings of their rows, each with its own points
# (.joint_cell_points()), probability and reported share
# (.joint_reported_shares()). Each cell is judged as a row: its points
# against the conditional law they are drawn from, at twice n_int, and its
# probability and reported share against the declarations, by the budgets of
# `.grid_budget`.


#' The law of every covariate in one cell of a joint arm
#'
#' In cell `(l1, l2)` the first table's score `z1` has the density
#' `phi(z1) P(z2 in i2 | z1) / pi` on `i1`, the second `z2` given `z1` is a
#' normal law truncated to `i2`, and each other score is
#' `B_k (z1, z2) + e_k`, `e_k` normal with the conditional variance of the
#' copula (`.copula_given_factor()`). The expectations are quadratures, built
#' independently of the cell's points. A quantile function may be steep
#' anywhere on the scale of its score, and a score that follows a table's
#' closely has a sharp edge at that table's bound; no fixed nodes hold
#' either, so a covariate is integrated over its own score by adaptive
#' quadrature (`.score_panels()`), against the density of that score in the
#' cell: `phi(t) P(other table's score in the cell | t)` for a table
#' covariate, `phi(t) P(both tables' scores in the cell | t)` for another
#' (`.cell_other_density()`). An integer-valued covariate goes through its
#' cumulative probabilities: integrals of that density up to the score of
#' each level (`.score_cdf()`), and for a table covariate bivariate normal
#' probabilities (`.cell_table_levels()`). `z1` and `z2` at levels of their
#' laws (`.joint_first_scores()`, `.trunc_norm_q()`) give only the range of
#' the scores in the cell. Every variance is a mean of squared deviations
#' from the mean, never a raw second moment less the squared mean, which
#' loses the variance of a covariate whose location is large against its
#' spread. A table on a nominal group sets no bounds on a score: the cell is
#' that of the other table's row at a correlation of zero, and the group's
#' code has its declared masses over the row's levels, renormalized.
#' @return A list by covariate: `type` (`"continuous"`, `"discrete"` or
#'   `"constant"`), `mean`, `sd`, and for a discrete one `levels` and `cdf`.
#' @noRd
.cell_law <- function(cl, cell, st, row, covs) {
  iz <- .cell_bounds(cl, cell)
  i1 <- iz[[1L]]
  i2 <- iz[[2L]]
  rho <- if (cl$cor_source == "independent") 0 else cl$rho
  # The table covariates by name among `covs`, the generator's dimensions:
  # `cl$j` indexes the model's covariates, which differ when a categorical
  # group's indicators come before a table covariate.
  j <- match(cl$covs, covs)
  sd2 <- sqrt((1 - rho) * (1 + rho))
  p <- c(10^-(12:3), seq(0.01, 0.99, 0.02), 1 - 10^-(3:12))
  z1 <- as.vector(.joint_first_scores(p, i1, i2, rho))
  z1 <- pmin(pmax(z1, max(i1[[1L]], -37)), min(i1[[2L]], 8.2))
  Z1 <- rep(z1, each = length(p))
  Z2 <- rho * Z1 + sd2 * .trunc_norm_q(rep(p, times = length(z1)),
                                       (i2[[1L]] - rho * Z1) / sd2,
                                       (i2[[2L]] - rho * Z1) / sd2)
  Z2 <- pmin(pmax(Z2, max(i2[[1L]], -37)), min(i2[[2L]], 8.2))
  given <- if (length(covs) > 2L) .copula_given_factor(st$copula_cor, j)
  out <- list()
  for (v in seq_along(covs)) {
    d <- st$ds[[covs[[v]]]]
    discrete <- unname(get_distribution_type(d, data = row)) != "continuous"
    codes <- if (v %in% j) .cell_codes(cl, cell)[[match(v, j)]]
    if (!is.null(codes)) {
      lt <- .distr_level_tail(d, row)
      p <- diff(c(0, 1 - lt$upper, 1))
      held <- c(lt$k, lt$k[[length(lt$k)]] + 1) %in% codes
      cdf <- cumsum(p * held)[seq_along(lt$k)] / sum(p[held])
      out[[covs[[v]]]] <- if (sum(held) == 1L) {
        list(type = "constant", mean = codes[codes %in% c(lt$k, max(lt$k) + 1)],
             sd = 0)
      } else {
        .discrete_law(lt, cdf)
      }
      next
    }
    if (v %in% j) {
      first <- v == j[[1L]]
      ends <- range(if (first) Z1 else Z2)
      x <- eval_distr(d, stats::pnorm(ends), row)
      if (x[[2L]] - x[[1L]] <= .spread_floor(x[[1L]])) {
        out[[covs[[v]]]] <- list(type = "constant", mean = x[[1L]], sd = 0)
        next
      }
      own <- if (first) i1 else i2
      other <- if (first) i2 else i1
      out[[covs[[v]]]] <- if (discrete) {
        .cell_table_levels(d, row, own, other, rho)
      } else {
        .score_moments(
          function(t) eval_distr(d, stats::pnorm(t), row),
          function(t) {
            stats::dnorm(t, log = TRUE) +
              .log_norm_interval((other[[1L]] - rho * t) / sd2,
                                 (other[[2L]] - rho * t) / sd2)
          },
          ends, .score_breaks(other, rho, sd2)
        )
      }
      next
    }
    k <- match(v, given$rest)
    b <- given$B[k, ]
    mu <- b[[1L]] * Z1 + b[[2L]] * Z2
    s <- sqrt(sum(given$L[, k]^2))
    r <- st$copula_cor[v, j]
    density <- .cell_other_density(i1, i2, rho, r)
    ends <- pmin(pmax(range(mu) + c(-8.5, 8.5) * s, -37), 8.2)
    breaks <- c(
      .score_breaks(i1, r[[1L]], sqrt((1 - r[[1L]]) * (1 + r[[1L]]))),
      .score_breaks(i2, r[[2L]], sqrt((1 - r[[2L]]) * (1 + r[[2L]])))
    )
    if (discrete) {
      lt <- .distr_level_tail(d, row)
      if (!length(lt$k)) {
        out[[covs[[v]]]] <- list(type = "constant", mean = lt$lo, sd = 0)
        next
      }
      out[[covs[[v]]]] <- .discrete_law(lt, .score_cdf(
        density, ends, breaks, stats::qnorm(lt$upper, lower.tail = FALSE)
      ))
    } else {
      # A covariate declared constant through a continuous quantile function
      # (an SD of zero) is a constant in every cell (`.score_moments()`),
      # judged by equality as a table covariate constant in the cell is.
      out[[covs[[v]]]] <- .score_moments(
        function(t) eval_distr(d, stats::pnorm(t), row), density, ends, breaks
      )
    }
  }
  out
}


#' The log density of another covariate's score in one cell of a joint arm
#'
#' Up to the cell's probability, `phi(t) P(z1 in i1, z2 in i2 | t)`. Given
#' `t` the first table's score is `r1 t + s1 u`, `u` a standard normal, and
#' the second is normal with mean `r2 t + g u` and SD `s2`, so the
#' probability is the integral of `phi(u) P(z2 in i2 | u, t)` over the `u` of
#' `i1`: Gauss Legendre panels between fixed scores, the ends of that
#' interval and the edges of the second factor, placed anew at every `t`, so
#' that a correlation near one costs no accuracy.
#' @param rho The latent correlation of the table scores; `r` those of the
#'   covariate's score with each of them.
#' @return A vectorized function of `t`.
#' @noRd
.cell_other_density <- function(i1, i2, rho, r) {
  s1 <- sqrt((1 - r[[1L]]) * (1 + r[[1L]]))
  g <- (rho - r[[1L]] * r[[2L]]) / s1
  s2 <- sqrt(max((1 - r[[2L]]) * (1 + r[[2L]]) - g^2, 1e-16))
  gl <- .gauss_legendre(10L)
  fixed <- c(-9, -6, -4, -2.5, -1, 0, 1, 2.5, 4, 6, 9)
  near <- c(0, 0.1, 0.3, 1, 3)
  edges <- .score_breaks(i2, g, s2)
  function(t) {
    lo <- pmax((i1[[1L]] - r[[1L]] * t) / s1, -38)
    hi <- pmin((i1[[2L]] - r[[1L]] * t) / s1, 38)
    u <- rbind(matrix(fixed, length(fixed), length(t)),
               outer(near, lo, `+`), outer(-near, hi, `+`),
               if (length(edges)) outer(edges, r[[2L]] / g * t, `-`))
    n_u <- nrow(u)
    u <- pmin(pmax(u, rep(lo, each = n_u)), rep(hi, each = n_u))
    u <- matrix(u[order(rep(seq_along(t), each = n_u), u)], n_u)
    half <- (u[-1L, , drop = FALSE] - u[-n_u, , drop = FALSE]) / 2
    at <- rep(u[-n_u, ] + half, each = 10L) + as.vector(outer(gl$x, half))
    m2 <- r[[2L]] * rep(t, each = 10L * (n_u - 1L)) + g * at
    f <- matrix(stats::dnorm(at, log = TRUE) + log(as.vector(outer(gl$w, half))) +
                  .log_norm_interval((i2[[1L]] - m2) / s2, (i2[[2L]] - m2) / s2),
                ncol = length(t))
    top <- apply(f, 2L, max)
    top[top == -Inf] <- 0
    stats::dnorm(t, log = TRUE) + top +
      log(colSums(exp(f - rep(top, each = nrow(f)))))
  }
}


#' The scores where a normal law of mean `slope * t` and SD `sd` passes a
#' bound: the edges of `P(bounds | t)`, on the scale of `t`
#' @noRd
.score_breaks <- function(bounds, slope, sd) {
  if (abs(slope) < 1e-12) return(numeric(0))
  bounds <- bounds[is.finite(bounds)]
  as.vector(outer(c(-6, -2, 0, 2, 6) * sd, bounds, `+`)) / slope
}


#' Integrals over a score, panel by panel
#'
#' Composite Gauss Legendre quadrature: a panel is halved until its integrals
#' move by less than `allow(total)`, so a function steep at any place is
#' resolved there.
#' @param f A function of the score that returns a matrix, one column per
#'   integrand.
#' @param ends The range that holds the score but for a negligible
#'   probability; `breaks` further ends of the first panels, where `f` may
#'   have an edge.
#' @return A list: `cuts`, the ends of the first panels, and `value`, their
#'   integrals, one row per panel.
#' @noRd
.score_panels <- function(f, ends, breaks, allow) {
  gl <- .gauss_legendre(10L)
  rule <- function(a, b) {
    half <- (b - a) / 2
    t <- rep((a + b) / 2, each = 10L) + as.vector(outer(gl$x, half))
    v <- f(t) * as.vector(outer(gl$w, half))
    unname(rowsum(v, rep(seq_along(a), each = 10L), reorder = FALSE))
  }
  cuts <- sort(unique(c(
    seq(ends[[1L]], ends[[2L]],
        length.out = 1L + max(1, ceiling(ends[[2L]] - ends[[1L]]))),
    breaks[breaks > ends[[1L]] & breaks < ends[[2L]]]
  )))
  a <- cuts[-length(cuts)]
  b <- cuts[-1L]
  panel <- seq_along(a)
  whole <- rule(a, b)
  value <- 0 * whole
  for (halving in 1:60) {
    mid <- (a + b) / 2
    left <- rule(a, mid)
    right <- rule(mid, b)
    total <- colSums(value) + colSums(left + right)
    split <- rowSums(abs(left + right - whole) >
                       rep(allow(total), each = length(a))) > 0
    done <- rowsum((left + right)[!split, , drop = FALSE], panel[!split])
    at <- as.integer(rownames(done))
    value[at, ] <- value[at, , drop = FALSE] + done
    if (!any(split)) break
    whole <- rbind(left[split, , drop = FALSE], right[split, , drop = FALSE])
    a <- c(a[split], mid[split])
    b <- c(mid[split], b[split])
    panel <- rep(panel[split], 2L)
  }
  list(cuts = cuts, value = value)
}


#' A density over its largest value, from its log
#' @param log_density A vectorized function of the score.
#' @return A list: `f`, the density as a function, and `mode`, the place of
#'   the largest value on a grid that holds the `breaks`.
#' @noRd
.scaled_density <- function(log_density, ends, breaks) {
  t <- c(seq(ends[[1L]], ends[[2L]], length.out = 101L),
         breaks[breaks > ends[[1L]] & breaks < ends[[2L]]])
  l <- log_density(t)
  top <- max(l)
  list(f = function(t) exp(log_density(t) - top), mode = t[[which.max(l)]])
}


#' Mean and SD of a covariate from the density of its score
#'
#' The probability, the mean and the variance are integrated
#' (`.score_panels()`) until a panel moves none of them by more than `1e-6`
#' of the total, the mean's in SDs. The variance is a mean of squared
#' deviations from a value inside the law, never a raw second moment less the
#' squared mean.
#' @param x The covariate as a vectorized function of its score;
#'   `log_density` the log density of the score, up to a constant; `ends` and
#'   `breaks` as in `.score_panels()`.
#' @return As an entry of `.cell_law()`: `type` (`"continuous"`, or
#'   `"constant"` when the covariate spans no more than the rounding at its
#'   value), `mean` and `sd`.
#' @noRd
.score_moments <- function(x, log_density, ends, breaks = numeric(0)) {
  at <- x(ends)
  if (at[[2L]] - at[[1L]] <= .spread_floor(at[[1L]])) {
    return(list(type = "constant", mean = at[[1L]], sd = 0))
  }
  density <- .scaled_density(log_density, ends, breaks)
  center <- x(density$mode)
  moments <- function(v) {
    m <- v[[2L]] / v[[1L]]
    c(m, v[[3L]] / v[[1L]] - m^2)
  }
  v <- colSums(.score_panels(function(t) {
    dev <- x(t) - center
    density$f(t) * cbind(1, dev, dev^2)
  }, ends, breaks, function(total) {
    var <- max(moments(total)[[2L]], 0)
    1e-6 * total[[1L]] * c(1, sqrt(var), var)
  })$value)
  m <- moments(v)
  list(type = "continuous", mean = center + m[[1L]], sd = sqrt(m[[2L]]))
}


#' Cumulative probabilities of a score at `at`, from its log density
#' (`.score_panels()`)
#' @noRd
.score_cdf <- function(log_density, ends, breaks, at) {
  density <- .scaled_density(log_density, ends, breaks)$f
  p <- .score_panels(function(t) cbind(density(t)), ends, c(breaks, at),
                     function(total) 1e-9 * total)
  upto <- c(0, cumsum(p$value))
  upto[pmax(findInterval(at, p$cuts), 1L)] / upto[[length(upto)]]
}


#' The law of an integer-valued table covariate in one cell of a joint arm
#'
#' The covariate is `X = F^-1(Phi(Z))` for its table's score `Z`, so
#' `X <= k` is `Z <= t_k`, `t_k = qnorm(P(X <= k))`, at every level `k` of
#' the declared margin (`.distr_level_tail()`). In the cell `Z` lies in `iz`
#' and the other table's score in `io`, at least one of them a half line, so
#' `P(X <= k | cell)` is the probability of `Z in iz`, `Z <= t_k` and the
#' other score in `io` over the cell's probability: a rectangle, or the
#' difference of two, of the bivariate normal law at the latent correlation
#' (`.levels_log_rect()`), exactly rather than by quadrature over the steps
#' of `X`.
#' @param d The covariate's declared distribution; `row` its row.
#' @param iz,io The latent intervals of the covariate's table and the other
#'   table in the cell.
#' @param rho The latent correlation of the two scores.
#' @return As an entry of `.cell_law()`, of type `"discrete"`.
#' @noRd
.cell_table_levels <- function(d, row, iz, io, rho) {
  lt <- .distr_level_tail(d, row)
  if (!length(lt$k)) return(list(type = "constant", mean = lt$lo, sd = 0))
  rect <- function(h, band, r) exp(.levels_log_rect(h, band, r)[["a"]])
  # P(lo < Z <= hi, the other score in `io`).
  upto <- if (io[[1L]] == -Inf || io[[2L]] == Inf) {
    so <- .joint_side(io)
    function(hi) rect(so[["at"]], c(iz[[1L]], hi), so[["sign"]] * rho)
  } else if (iz[[1L]] == -Inf) {
    function(hi) rect(hi, io, rho)
  } else {
    function(hi) rect(-iz[[1L]], io, -rho) - rect(-hi, io, -rho)
  }
  thr <- stats::qnorm(lt$upper, lower.tail = FALSE)
  joint <- vapply(thr, function(t) {
    if (t <= iz[[1L]]) 0 else upto(min(iz[[2L]], t))
  }, 0)
  .discrete_law(lt, pmin(pmax(joint / upto(iz[[2L]]), 0), 1))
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


#' The latent bounds of each table's row in a cell: the whole line at a
#' table on a nominal group, which has no score
#' @noRd
.cell_bounds <- function(cl, cell) {
  at <- .joint_cell_index(length(cl$log_pi) / 2L)
  list(cl$z[[1L]][[at$row[[cell]]]] %||% c(-Inf, Inf),
       cl$z[[2L]][[at$col[[cell]]]] %||% c(-Inf, Inf))
}


#' The level codes each table's row holds in a cell, `NULL` at a table that
#' is not on a nominal group
#' @noRd
.cell_codes <- function(cl, cell) {
  at <- .joint_cell_index(length(cl$log_pi) / 2L)
  list(cl$codes[[1L]][[at$row[[cell]]]], cl$codes[[2L]][[at$col[[cell]]]])
}


#' The declared probability of each row of each table of a joint arm
#' @noRd
.cell_margins <- function(cl, st, row) {
  lapply(1:2, function(t) {
    if (is.null(cl$codes[[t]])) {
      return(vapply(cl$z[[t]], function(z) {
        if (is.null(z)) 0 else stats::pnorm(z[[2L]]) - stats::pnorm(z[[1L]])
      }, 0))
    }
    d <- st$ds[[cl$covs[[t]]]]
    m <- .categorical_masses(eval_distr_arg(d$args$prob, row, d$envir),
                             .spec_groups(st)[[cl$covs[[t]]]]$reference)
    vapply(cl$codes[[t]], function(s) sum(m[s + 1L]), 0)
  })
}


#' Can the law of a cell be computed: a finite correlation, unless the two
#' tables are independent by declaration, and table bounds that are numbers
#' @noRd
.cell_law_defined <- function(cl, cell) {
  (cl$cor_source == "independent" || is.finite(cl$rho)) &&
    !anyNA(unlist(.cell_bounds(cl, cell)))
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
#' @param arms Names of the joint arms to judge, among `data$joint_cells`.
#' @return A data frame, one line per arm, cell and covariate: `agd_row`
#'   (the arm's record row), `study`, `treatment`, `node`, `cell`
#'   (`.joint_cell_index()`, first table's level first), `rho`,
#'   `covariate`, `mean_current`, `mean_doubled`, `mean_target`,
#'   `sd_current`, `sd_doubled`, `sd_target` (the cell's law), `grid_error`,
#'   `resolution_error`, `probability`, `probability_error`,
#'   `reported_share`, `share_z` (`.share_z()`) and `share_error`, its
#'   absolute value over 3. An error that is not a number is kept as `NaN`.
#' @noRd
.joint_cell_table <- function(data, doubled, node = NA_integer_,
                              arms = names(data$joint_cells)) {
  agd <- data$agd$data
  cells <- data$joint_cells[arms]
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
    margin <- .cell_margins(cl, st, row)
    pi <- exp(cl$log_pi)
    by_row <- matrix(pi, 2L, byrow = TRUE)
    prob_err <- .max_or_nan(c(abs(sum(pi) - 1),
                              abs(rowSums(by_row) - margin[[1L]]),
                              abs(colSums(by_row) - margin[[2L]]),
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
#' of that node (`.joint_node_data()`), the `node` column naming it. An arm
#' of any other study is judged once, on its stored points, `node` `NA`.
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
  pooled <- vapply(data$joint_cells, function(cl) {
    cl$study %in% attr(nodes, "studies")
  }, NA)
  one <- function(k = NULL) {
    d <- at_node(data, k)
    d2 <- if (is.null(doubled)) {
      quiet(.regenerate_integration(d, n_int = data$n_int * 2L))$data
    } else {
      at_node(doubled, k)
    }
    .joint_cell_table(d, d2, if (is.null(k)) NA_integer_ else nodes$node[[k]],
                      names(which(pooled == !is.null(k))))
  }
  cells <- rbind(do.call(rbind, lapply(seq_len(NROW(nodes)), one)),
                 if (!all(pooled)) one())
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
  cat(sprintf("Joint arms: %d, %s; the cells of two tables each%s.\n", nrow(arms),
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
