# Slopes not identified as a set: the aggregate rows of a slope group
# without patients report fewer numbers than the unknowns they must
# determine. Hold every parameter the group shares with others fixed; the
# group's kept constraints are then a function of its own slopes whose
# covariates vary and of the nuisance only its rows reach. The nuisance
# enters through a structure whose Jacobian has a known rank `q`, so the
# constraints inform at most `E - q` slope directions after it moves. When
# `d = n + q - E > 0` for `n` slopes, the information is short by at least
# `d` directions at every value of the parameters, and the slopes cannot be
# determined together on any open set (no continuous map into fewer
# dimensions is one to one). At a singular value they can still be unique,
# so the finding is about the information and the set, never about a value.
#
# What a row reports:
# * a binary, Poisson or normal row read through its mean: one number per
#   distinct constraint (rows of one intercept on one point set, and one
#   follow-up time where it counts, are one constraint);
# * an ordered row: one cumulative probability per reported boundary, the
#   rows of one intercept and point set reporting the union;
# * a negative binomial row: its mean and its size, two numbers; the one
#   dispersion `phi` is subtracted only when the group's rows are the only
#   ones that inform it (no other negative binomial row, and Poisson or no
#   patients);
# * a row of the two-parameter or moment-matched binomial: two numbers;
# * an arm declared with `subgroup_method = "joint"`: its joint law reads
#   the event probabilities of its cells, so it reports at most one number
#   per cell of positive weight (an upper bound, since the three margins'
#   law is a function of those probabilities);
# * rows of the exact strata likelihood and reconstructed survival arms are
#   not counted: what they report has not been bounded.

#' The deficient sets of a layout
#'
#' @param data An `mlumr_data` object of the second shape.
#' @param layout Its layout.
#' @return A data frame, one row per deficient set: `set`, `group`,
#'   `label`, `parameters` (list), `covariates`, `rows` (list of aggregate
#'   rows), `observables` (`E`), `nuisance_rank` (`q`), `slopes` (`n`),
#'   `deficiency` (`d`) and `proof` (`"count"`); no rows when none is
#'   found.
#' @noRd
.deficient_sets <- function(data, layout, table = NULL) {
  empty <- data.frame(set = integer(0), group = integer(0),
                      label = character(0), covariates = character(0),
                      observables = integer(0), nuisance_rank = integer(0),
                      slopes = integer(0), deficiency = integer(0),
                      proof = character(0), identified_alone = character(0),
                      stringsAsFactors = FALSE)
  empty$parameters <- list()
  empty$rows <- list()
  count <- .set_count(data, layout)
  if (is.null(count)) return(empty)
  map <- layout$slope_map
  out <- lapply(seq_len(nrow(map)), function(g) {
    got <- count(g)
    if (is.null(got)) return(NULL)
    d <- data.frame(group = g, label = rownames(map)[[g]],
                    covariates = paste(colnames(map)[got$covariates],
                                       collapse = ", "),
                    observables = got$e, nuisance_rank = got$q,
                    slopes = got$n, deficiency = got$n + got$q - got$e,
                    proof = "count", stringsAsFactors = FALSE)
    d$parameters <- list(got$parameters)
    d$rows <- list(got$rows)
    d
  })
  out <- do.call(rbind, Filter(Negate(is.null), out))
  if (is.null(out)) return(empty)
  out$set <- seq_len(nrow(out))
  # A member the table certifies identified on its own: the count stays
  # true, and the shortfall falls on the other members.
  out$identified_alone <- vapply(out$parameters, function(p) {
    if (is.null(table)) return("")
    hit <- table$parameter %in% p & table$identified %in% TRUE
    paste(table$covariate[hit], collapse = ", ")
  }, character(1))
  rownames(out) <- NULL
  out[, c("set", names(out)[names(out) != "set"])]
}

#' The units of the aggregate rows of a layout
#'
#' Rows of one intercept whose likelihoods agree (one point set, and for
#' binary rows paired with counts one follow-up time; before
#' [add_integration()], one declared law) are one unit; ordered rows of a
#' unit report the union of their boundaries.
#' @return A list: `units` (`unit`, `first`, `mu`, `K` and `varies`, as
#'   `.ordered_units()`), `kept` (units by boundaries, one column outside
#'   ordered data of three or more categories: the constraints left once
#'   those a cut point or an intercept absorbs are peeled off ordered rows;
#'   all of them for other rows), `ordered` and `set_of_mu`.
#' @noRd
.layout_units <- function(data, layout) {
  ordered <- identical(data$family, "ordered") &&
    length(data$categories) >= 3L
  if (ordered) {
    set_of_mu <- .ordered_set_of_mu(layout)
    units <- .ordered_units(data, layout)
    kept <- .ordered_peel(units, set_of_mu, layout$mu_ipd)
  } else {
    set_of_mu <- rep(1L, nrow(layout$mu))
    x_int <- data$integration_points
    points <- length(dim(x_int)) == 3L
    key <- if (points) .agd_row_keys(data, x_int) else
      .agd_declared_row_keys(data)
    key <- key[seq_len(nrow(data$agd$data))]
    mu <- layout$mu_agd
    id <- paste(mu, key, sep = "\n")
    unit <- match(id, unique(id))
    spread <- .agd_row_spread(data, if (points) x_int)
    n_u <- max(unit)
    varies <- matrix(FALSE, n_u, ncol(spread))
    for (r in seq_along(unit)) {
      varies[unit[[r]], ] <- varies[unit[[r]], ] | spread[r, ]
    }
    first <- match(seq_len(n_u), unit)
    units <- list(unit = unit, first = first, mu = mu[first],
                  K = matrix(TRUE, n_u, 1L), varies = varies)
    kept <- units$K
  }
  list(units = units, kept = kept, ordered = ordered, set_of_mu = set_of_mu)
}

#' The count of one slope group
#'
#' @return `NULL` when the rows' likelihood is not counted; else a function
#'   of a group number giving `NULL` (patients, no own varying slope, or no
#'   shortfall) or a list: `e`, `q`, `n`, `parameters`, `covariates`,
#'   `rows`.
#' @noRd
.set_count <- function(data, layout) {
  family <- data$family %||% "binomial"
  agd <- data$agd$data
  if (identical(family, "survival") || is.null(agd) || !nrow(agd)) {
    return(NULL)
  }
  lik <- .agd_row_likelihood(data, layout$agd_likelihood)
  if (identical(lik, "binomial_exact")) return(NULL)
  two <- c("negbinomial", "binomial2", "binomial_moments")
  per_constraint <- if (lik %in% two) 2L else 1L
  joint <- .joint_rows(agd)
  got <- .layout_units(data, layout)
  units <- got$units
  # Outside ordered data no constraint is peeled off: an intercept that
  # would absorb a lone unit's constraint is counted in `q`, which leaves
  # `d` unchanged, and a unit reporting two numbers keeps the one the
  # intercept cannot absorb.
  kept <- got$kept
  ordered <- got$ordered
  set_of_mu <- got$set_of_mu
  pinned <- unique(set_of_mu[unique(layout$mu_ipd)])
  map <- layout$slope_map
  # Whether patients inform the dispersion; without patients none do.
  patients_nb <- !is.null(data$ipd) &&
    identical(data$ipd$family %||% family, "negbinomial")
  function(g) {
    mus <- which(layout$slope_of_mu == g)
    if (any(mus %in% layout$mu_ipd)) return(NULL)
    u_g <- which(units$mu %in% mus & rowSums(kept) > 0L)
    if (!length(u_g)) return(NULL)
    own <- vapply(seq_len(ncol(map)), function(j) {
      sum(map[, j] == map[g, j]) == 1L
    }, logical(1))
    covs <- which(own & apply(units$varies[u_g, , drop = FALSE], 2L, any))
    if (!length(covs)) return(NULL)
    # Observables of each kept constraint; a joint arm reports one number
    # per cell of positive weight.
    at <- which(kept[u_g, , drop = FALSE], arr.ind = TRUE)
    per <- vapply(u_g[at[, 1L]], function(u) {
      r <- units$first[[u]]
      if (r %in% joint) {
        return(sum(data$joint_cells[[as.character(r)]]$q > 0))
      }
      per_constraint
    }, numeric(1))
    e <- as.integer(sum(per))
    # The nuisance only the group's rows reach, by the rank of its
    # incidence in the kept constraints.
    nuis <- unique(units$mu[u_g])
    set_u <- set_of_mu[units$mu]
    private <- list()
    if (ordered) {
      for (t in setdiff(unique(set_u[u_g]), pinned)) {
        others <- setdiff(which(set_u == t & rowSums(kept) > 0L), u_g)
        for (k in seq_len(ncol(kept))[-1L]) {
          if (any(kept[u_g[set_u[u_g] == t], k]) && !any(kept[others, k])) {
            private[[length(private) + 1L]] <- c(t, k)
          }
        }
      }
    }
    inc <- matrix(0, nrow(at), length(nuis) + length(private))
    inc[cbind(seq_len(nrow(at)), match(units$mu[u_g[at[, 1L]]], nuis))] <- 1
    for (i in seq_along(private)) {
      hit <- set_u[u_g[at[, 1L]]] == private[[i]][[1L]] &
        at[, 2L] == private[[i]][[2L]]
      inc[hit, length(nuis) + i] <- -1
    }
    q <- if (length(inc)) as.integer(qr(inc)$rank) else 0L
    # A dispersion only these rows inform: one more nuisance direction, the
    # size rows' (the means do not depend on it).
    if (identical(lik, "negbinomial") && !patients_nb &&
          all(layout$slope_of_mu[units$mu[rowSums(kept) > 0L]] == g)) {
      q <- q + 1L
    }
    n <- length(covs)
    if (n + q <= e) return(NULL)
    rows <- which(units$unit %in% u_g)
    list(e = e, q = q, n = n, parameters = unname(map[g, covs]),
         covariates = covs, rows = rows)
  }
}

#' Check `allow_unidentified`
#' @return A character vector, a subset of `"set"` and `"mirror"`.
#' @noRd
.resolve_allow_unidentified <- function(allow_unidentified) {
  if (is.null(allow_unidentified) || !length(allow_unidentified)) {
    return(character(0))
  }
  if (!is.character(allow_unidentified) || anyNA(allow_unidentified) ||
        !all(allow_unidentified %in% c("set", "mirror"))) {
    stop("`allow_unidentified` takes \"set\" (slopes not identified as a ",
         "set) and \"mirror\" (slopes with an exact mirror image), to fit ",
         "such a layout as a sensitivity analysis.", call. = FALSE)
  }
  unique(allow_unidentified)
}

#' The sentence of a deficient set
#' @param s One row of `.deficient_sets()`.
#' @noRd
.deficient_set_text <- function(s) {
  d <- s$deficiency
  sprintf(paste(
    "group %s (%s): its rows report %d numbers for %d unknowns (%d %s, and",
    "%d %s of the intercepts, cut points or dispersion only they reach),",
    "so the information is short by at least %d %s at every value of the",
    "parameters, and these slopes cannot be determined together"
  ), s$label, .name_list(strsplit(s$covariates, ", ", fixed = TRUE)[[1L]]),
  s$observables, s$slopes + s$nuisance_rank, s$slopes,
  if (s$slopes == 1L) "slope" else "slopes", s$nuisance_rank,
  if (s$nuisance_rank == 1L) "direction" else "directions", d,
  if (d == 1L) "direction" else "directions") |>
    paste0(.identified_alone_text(s$identified_alone))
}

#' The note on members of a set identified on their own
#' @param alone `identified_alone` of a row of `.deficient_sets()`.
#' @noRd
.identified_alone_text <- function(alone) {
  if (!nzchar(alone %||% "")) return("")
  alone <- strsplit(alone, ", ", fixed = TRUE)[[1L]]
  sprintf(paste(
    " (the %s of %s %s identified on its own, so the shortfall falls on",
    "the others)"
  ), if (length(alone) == 1L) "slope" else "slopes", .name_list(alone),
  if (length(alone) == 1L) "is" else "are")
}

#' Refuse, or warn about, a layout with a deficient set or a mirror image
#' @param sets `.deficient_sets()`, or `NULL`.
#' @param symmetries `.mirror_symmetries()`, or `NULL`; only those that can
#'   change a transported answer are refused.
#' @param allow The resolved `allow_unidentified`.
#' @noRd
.stop_findings <- function(sets, symmetries, allow) {
  symmetries <- .refused_symmetries(symmetries)
  text_of <- function(x, sentence) {
    paste(vapply(seq_len(NROW(x)), function(i) sentence(x[i, ]),
                 character(1)), collapse = "; ")
  }
  found <- list(
    set = if (NROW(sets)) text_of(sets, .deficient_set_text),
    mirror = if (NROW(symmetries)) text_of(symmetries, .symmetry_text)
  )
  found <- Filter(Negate(is.null), found)
  refused <- found[!names(found) %in% allow]
  if (length(refused)) {
    said <- c(
      set = paste0(
        "These slopes are not identified as a set: %s. Share them ",
        "(model = \"spfa\", or a `slope_class`), relax fewer covariates ",
        "(`relax`), add rows of other covariate distributions or more ",
        "reported boundaries, or fit the layout as a sensitivity analysis ",
        "with allow_unidentified = \"set\"."
      ),
      mirror = paste0(
        "These slopes have an exact mirror image: %s. Share them ",
        "(model = \"spfa\", or a `slope_class`), add rows of another ",
        "covariate mean to an intercept of the group, add patients, or fit ",
        "the layout as a sensitivity analysis with allow_unidentified = ",
        "\"mirror\"."
      )
    )
    what <- vapply(names(refused), function(n) {
      sprintf(said[[n]], refused[[n]])
    }, character(1))
    stop(paste(what, collapse = " "), if (length(refused) == 2L) {
      " Both: allow_unidentified = c(\"set\", \"mirror\")."
    }, call. = FALSE)
  }
  if (!is.null(found$set)) {
    warning(sprintf(paste0(
      "Fitted although these slopes are not identified as a set, because ",
      "allow_unidentified includes \"set\": %s. Along the directions the ",
      "rows do not inform, the posterior is the prior's."
    ), found$set), call. = FALSE)
  }
  if (!is.null(found$mirror)) {
    warning(sprintf(paste0(
      "Fitted although these slopes have an exact mirror image, because ",
      "allow_unidentified includes \"mirror\": %s. The rows do not choose ",
      "between the two: start chains at both, and report the transported ",
      "answers of both."
    ), found$mirror), call. = FALSE)
  }
  invisible(!length(found))
}
