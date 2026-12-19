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
#' of its truncated law (`.trunc_norm_q()`); a continuous other covariate by
#' Gauss Hermite in `e_k`; an integer-valued other covariate through its
#' cumulative probabilities, `P(X <= x | z1, z2) = pnorm((qnorm(F(x)) - m) /
#' s)`, exactly.
#' @return A list by covariate: `type` (`"continuous"`, `"discrete"` or
#'   `"constant"`), `mean`, `sd`, and for a discrete one `levels` and `cdf`.
#' @noRd
.cell_law <- function(cl, cell, st, row, covs) {
  lv <- list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L))[[cell]]
  i1 <- cl$z[[1L]][[lv[[1L]]]]
  i2 <- cl$z[[2L]][[lv[[2L]]]]
  rho <- cl$rho
  j <- cl$j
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
  gh <- .normal_hermite(40L)
  out <- list()
  for (v in seq_along(covs)) {
    d <- st$ds[[covs[[v]]]]
    discrete <- unname(get_distribution_type(d, data = row)) != "continuous"
    if (v %in% j) {
      x <- eval_distr(d, stats::pnorm(if (v == j[[1L]]) Z1 else Z2), row)
      m <- sum(w * x)
      if (max(x) - min(x) <= 1e-12 * max(1, abs(m))) {
        out[[covs[[v]]]] <- list(type = "constant", mean = x[[1L]], sd = 0)
        next
      }
      if (discrete) {
        lvl <- sort(unique(x))
        cdf <- vapply(lvl, function(a) sum(w[x <= a]), 0)
        out[[covs[[v]]]] <- list(type = "discrete", levels = lvl, cdf = cdf,
                                 mean = m, sd = sqrt(max(0, sum(w * x^2) - m^2)))
      } else {
        out[[covs[[v]]]] <- list(type = "continuous", mean = m,
                                 sd = sqrt(max(0, sum(w * x^2) - m^2)))
      }
      next
    }
    k <- match(v, given$rest)
    b <- if (given$single) given$B[[k]] else given$B[k, ]
    mu <- if (given$single) b * Z1 else b[[1L]] * Z1 + b[[2L]] * Z2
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
      surv <- 1 - cdf
      m <- lt$lo + sum(surv)
      v2 <- sum((2 * (lt$k - lt$lo) + 1) * surv) - sum(surv)^2
      out[[covs[[v]]]] <- list(type = "discrete", levels = lt$k, cdf = cdf,
                               mean = m, sd = sqrt(max(0, v2)))
    } else {
      # Scores kept within [-37, 8.2], where the quantile functions are
      # read; the outer Hermite nodes there carry weights below 1e-20.
      zz <- pmin(pmax(outer(mu, s * gh$x, `+`), -37), 8.2)
      x <- matrix(eval_distr(d, stats::pnorm(as.vector(zz)), row),
                  nrow(zz))
      m1 <- drop(x %*% gh$w)
      m2 <- drop(x^2 %*% gh$w)
      m <- sum(w * m1)
      out[[covs[[v]]]] <- list(type = "continuous", mean = m,
                               sd = sqrt(max(0, sum(w * m2) - m^2)))
    }
  }
  out
}


#' Gauss Hermite nodes and weights for a standard normal expectation
#' @noRd
.normal_hermite <- function(n) {
  k <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- sqrt(k)
  J[cbind(k + 1L, k)] <- sqrt(k)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1L, ]^2)
}


#' Judge the cells of the joint arms of one data set
#'
#' @param data The data checked; `doubled` the same data rebuilt at twice
#'   `n_int` under the stored construction (`.regenerate_integration()`).
#' @param node The node of a pooled latent correlation, `NA` otherwise.
#' @return A data frame, one line per arm, cell and covariate: `agd_row`
#'   (the arm's record row), `study`, `treatment`, `node`, `cell`
#'   (`"11"`, `"10"`, `"01"`, `"00"`, first table's level first), `rho`,
#'   `covariate`, `mean_current`, `mean_doubled`, `mean_target`,
#'   `sd_current`, `sd_doubled`, `sd_target` (the cell's law), `grid_error`,
#'   `resolution_error`, `probability`, `probability_error`,
#'   `reported_share`, `share_error`.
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
    st <- Filter(function(s) k %in% s$rows,
                 data$integration_specs$studies)[[1L]]
    row <- as.list(agd[k, , drop = FALSE])
    # The cell probabilities against the declared margins: the two tables'
    # level probabilities from the declared distributions, and one in all.
    margin <- vapply(1:2, function(t) {
      zz <- cl$z[[t]]$level
      stats::pnorm(zz[[2L]]) - stats::pnorm(zz[[1L]])
    }, 0)
    pi <- exp(cl$log_pi)
    prob_err <- max(abs(sum(pi) - 1), abs(pi[[1L]] + pi[[2L]] - margin[[1L]]),
                    abs(pi[[1L]] + pi[[3L]] - margin[[2L]]),
                    cl$pi_check[["abs_dev"]], na.rm = TRUE) / 1e-8
    for (cell in which(is.finite(cl$log_pi))) {
      law <- .cell_law(cl, cell, st, row, covs)
      share_err <- abs(cl$q[[cell]] - pi[[cell]]) /
        (.grid_budget$mean * sqrt(pi[[cell]] * (1 - pi[[cell]])))
      for (v in covs) {
        x <- cl$X[cell, , v]
        x2 <- cl2$X[cell, , v]
        g <- law[[v]]
        gm <- mean(x)
        gs <- sqrt(mean((x - gm)^2))
        dm <- mean(x2)
        ds <- sqrt(mean((x2 - dm)^2))
        tol <- 1e-8 * max(1, abs(g$mean))
        errs <- switch(
          g$type,
          constant = c(grid = if (all(abs(x - g$mean) <= tol)) 0 else Inf,
                       res = if (all(abs(x2 - g$mean) <= tol)) 0 else Inf),
          discrete = {
            emp <- vapply(g$levels, function(a) mean(x <= a), 0)
            emp2 <- vapply(g$levels, function(a) mean(x2 <= a), 0)
            # A cumulative probability over the sum of the two grids'
            # rounding, as for a binary margin of a row.
            c(grid = max(abs(emp - g$cdf)) * 2 * n_int,
              res = max(abs(emp - emp2)) / (0.75 / n_int))
          },
          continuous = c(
            grid = max(abs(gm - g$mean) / (.grid_budget$mean * g$sd),
                       abs(gs - g$sd) / (.grid_budget$sd * g$sd)),
            res = max(abs(gm - dm) / (.grid_budget$mean * g$sd),
                      abs(gs - ds) / (.grid_budget$sd * g$sd))
          )
        )
        out[[length(out) + 1L]] <- data.frame(
          agd_row = k, study = as.character(agd[[".study"]])[[k]],
          treatment = as.character(agd[[".trt"]])[[k]], node = node,
          cell = names(cl$log_pi)[[cell]], rho = cl$rho, covariate = v,
          mean_current = gm, mean_doubled = dm, mean_target = g$mean,
          sd_current = gs, sd_doubled = ds, sd_target = g$sd,
          grid_error = unname(errs[["grid"]]),
          resolution_error = unname(errs[["res"]]),
          probability = pi[[cell]], probability_error = prob_err,
          reported_share = cl$q[[cell]], share_error = share_err,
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
#' @return A list: `cells` (`.joint_cell_table()`, rounded) and `verdict`
#'   (`cell_moments`, `cell_resolution`, `cell_probabilities`,
#'   `cell_shares`), `NULL` without joint arms.
#' @noRd
.joint_cell_checks <- function(data) {
  if (!length(data$joint_cells)) return(NULL)
  n2 <- data$n_int * 2L
  nodes <- suppressMessages(.joint_pooling_nodes(data))
  one <- function(d, node) {
    doubled <- suppressMessages(suppressWarnings(
      .regenerate_integration(d, n_int = n2)
    ))$data
    .joint_cell_table(d, doubled, node)
  }
  cells <- if (is.null(nodes)) {
    one(data, NA_integer_)
  } else {
    do.call(rbind, lapply(seq_len(nrow(nodes)), function(k) {
      one(suppressMessages(suppressWarnings(.joint_node_data(data, nodes, k))),
          nodes$node[[k]])
    }))
  }
  max_known <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  verdict <- list(
    cell_moments = .moment_verdict(max_known(cells$grid_error), 1 + 1e-9,
                                   "close"),
    cell_resolution = .moment_verdict(max_known(cells$resolution_error),
                                      1 + 1e-9, "stable"),
    cell_probabilities = .moment_verdict(max_known(cells$probability_error),
                                         1 + 1e-9, "close"),
    cell_shares = .moment_verdict(max_known(cells$share_error), 1 + 1e-9,
                                  "close")
  )
  num <- vapply(cells, is.double, logical(1))
  cells[num] <- lapply(cells[num], round, 6L)
  list(cells = cells, verdict = verdict)
}


#' Add the cells of joint arms to a check's result and print them
#' @noRd
.with_joint_cell_checks <- function(out, data, verbose) {
  jc <- .joint_cell_checks(data)
  if (is.null(jc)) return(out)
  out$verdict <- c(out$verdict, jc$verdict)
  out$cells <- jc$cells
  if (verbose) {
    worst <- function(col) {
      v <- jc$cells[[col]]
      if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
    }
    arms <- unique(jc$cells[, c("study", "treatment")])
    cat(sprintf("Joint arms: %d, %s; four cells each%s.\n", nrow(arms),
                paste(sprintf("%s (%s)", arms$study, arms$treatment),
                      collapse = ", "),
                if (any(!is.na(jc$cells$node))) {
                  ", judged at the three nodes of an estimated correlation"
                } else {
                  ""
                }))
    fmt <- paste0(
      "  cell points against their laws: largest error %.3f (%s)\n",
      "  cell points between the two grids: %.3f (%s)\n",
      "  cell probabilities against the declared margins: %.3g (%s)\n",
      "  reported shares against the cell probabilities: %.3f (%s)\n"
    )
    cat(sprintf(fmt, worst("grid_error"), jc$verdict$cell_moments,
                worst("resolution_error"), jc$verdict$cell_resolution,
                worst("probability_error"), jc$verdict$cell_probabilities,
                worst("share_error"), jc$verdict$cell_shares))
  }
  out
}
