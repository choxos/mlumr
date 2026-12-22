# The independence a nominal group is integrated under --------------------------
#
# A nominal categorical group (`categorical(ordered = FALSE)`) is drawn
# independently of every other covariate. When a patient-level source holds
# the group and another covariate, their association is measured there: a
# test within each source (exact, chi-square or by permutation), a Holm
# adjustment over the rows, and an effect size. add_integration() and check_integration() warn when the
# association is clear; nominal_independence() returns the table.


#' Association of nominal categorical groups with the other covariates
#'
#' A nominal group declared with `categorical(ordered = FALSE)` in
#' [add_integration()] is integrated as independent of every other
#' covariate. This measures, in the patient-level data, how far that holds:
#' for each nominal group and each other covariate (or group), a test of
#' their association within each patient-level source, with the sources
#' pooled.
#'
#' @param data An `mlumr_data` object integrated with [add_integration()]
#'   with a nominal group, or multiply imputed data (the first imputation is
#'   read). Or a fit of [mlumr()], whose data are read and whose joint arms
#'   are measured (**A fit** below).
#' @param seed Seed of the permutations, drawn from a stream of their own so
#'   that the session's random numbers are left untouched.
#' @param n_perm Number of random permutations when the null distribution is
#'   neither enumerated nor read from the chi-square reference.
#' @param asymptotic Whether a pair whose every source is large is referred
#'   to the chi-square distribution (`TRUE`, as [add_integration()] and
#'   [check_integration()] do) or to `n_perm` permutations (`FALSE`).
#'
#' @details
#' **Sources.** Each patient-level study is a source (the study label of
#' its rows); the statistic is the sum over sources, and its null
#' distribution permutes the covariate within each source, holding the
#' group's levels fixed, so differences between sources in either variable
#' do not count as association. A source in which the covariate is constant,
#' or the group takes one level, carries no information on the pair and is
#' left out and named.
#'
#' **Kind of a covariate.** Read from the patient-level data the test reads,
#' whatever its declaration: a covariate whose complete values take at most
#' 10 distinct values (a binary covariate, a count with few values, an
#' ordered category) and another group's levels are read as a table; a
#' covariate with more distinct values is read through its ranks, unless it
#' is declared binary or discrete in some study and its values are whole
#' numbers, which breaks the doubt toward a table.
#'
#' **Statistics.** For a covariate read as a table, with `r` values against
#' a group with `L` levels in a source, the Pearson statistic of the `r` by
#' `L` table, `X^2 = sum (O - E)^2 / E` over its cells with positive expected
#' count; for a binary covariate this is
#' `sum_j (k_j - f b_j)^2 / (b_j f (1 - f))`, with `b_j` the patients of
#' level `j`, `k_j` those with the covariate at 1 and `f` the covariate's
#' prevalence in the source. The table sees any difference of the
#' covariate's distribution between levels. For a covariate read through
#' its ranks, two statistics (two rows): `location`, the Kruskal and Wallis
#' statistic of its ranks across the levels, which sees a shift of the
#' distribution; and `spread`, the same statistic of the ranks of its
#' absolute deviations from its median in the source, which sees a
#' difference of spread that leaves the ranks centered (a covariate more
#' variable at one level than another). Neither sees every difference of
#' shape: two distributions with the same center and spread but different
#' shapes pass both. The copula reads a continuous covariate through its
#' ranks, but the points assume the whole distribution of the covariate the
#' same at every level, so a difference of spread is as much a departure as
#' a shift. Both rank statistics are corrected for ties. The effect size is
#' Cramer's V, `sqrt(T / sum_s N_s (min(r_s, L_s) - 1))`, for a table, and
#' epsilon squared, `sum_s H_s / sum_s (N_s - 1)`, for a rank statistic,
#' both 0 under independence and at most 1.
#'
#' **Null distribution.** Permuting the covariate within a source gives
#' each table of its values by level with the source's margins the
#' probability `prod(r_v!) prod(c_j!) / (N! prod(cells!))`, and both kinds of
#' statistic depend on the arrangement only through that table (the rank
#' statistics through the rank sums of the levels); permuting the covariate
#' permutes its absolute deviations from the source's median too, so both
#' rank statistics share the null. Three references, in this order:
#'
#' * Exact: every table of every source, with its probability, when the
#'   product over sources of the number of tables is at most 100,000 and
#'   listing them costs at most 10^7 cells. The number of tables is bounded
#'   by the product of `choose(m + L - 1, L - 1)` over every row of total
#'   `m` but the largest (or the same over the columns, whichever is smaller,
#'   and never more than the arrangements); a rank statistic is listed only
#'   in sources of at most 1,000 patients. A covariate positive in one
#'   patient of a source of 5,000 has 3 tables against 3 levels, whatever
#'   the size of the source.
#' * Chi-square: when every source is large, the chi-square distribution
#'   with `sum_s (r_s - 1)(L_s - 1)` degrees of freedom for a table (every
#'   expected count of every source at least 5) and `sum_s (L_s - 1)` for a
#'   rank statistic (every level of every source at least 20 patients).
#'   `asymptotic = FALSE` uses permutations instead.
#' * Conditional: a rank statistic in which some source has more than 1,000
#'   patients but a level of fewer than 20. The statistic of a source splits
#'   into the part of its rare levels (the largest level is never rare) and
#'   the between-level part of its other levels about their own mean; the
#'   rare levels' ranks are drawn by permutation, and given them the other
#'   part is referred to the chi-square distribution with one less degree of
#'   freedom than the other levels, scaled by the variance of the remaining
#'   ranks. With a single other level the reference is exact permutation.
#'   `n_perm` draws, and `(1 + #{T_b >= T}) / (n_perm + 1)`; each draw costs
#'   the size of the rare levels, not of the source. `asymptotic = FALSE`
#'   uses permutations instead.
#' * Permutation: otherwise, `n_perm` random tables with the source's
#'   margins (a table statistic, at most 10^6 cells of tables held at once)
#'   or permutations of the ranks (a rank statistic, one at a time, keeping
#'   only the rank sums of the levels), and
#'   `(1 + #{T_b >= T}) / (n_perm + 1)`.
#'
#' The `null` column says which was used. The p values are adjusted by
#' Holm's method over all the rows (pairs and statistics).
#'
#' **Reading it.** A clear association (adjusted p at or below 0.01) means
#' the patient-level data do not hold the two independent. An aggregate row
#' whose points are drawn holds them independent, and [add_integration()]
#' and [check_integration()] warn, naming those rows. An aggregate row given
#' as strata ([set_strata()]) integrates over its own joint profiles, which
#' can carry the association: `strata_effect` is the effect size of the same
#' statistic on those strata, their counts read as patients and each row a
#' source, so a strata effect near the patients' says the strata reproduce
#' the association. When every aggregate row is given as strata there is no
#' warning, and the table describes the patients only. An insignificant test
#' in a small source is weak reassurance: for three equally frequent levels
#' whose prevalence of a binary covariate is 0.4, 0.5 and 0.6 (largest odds
#' ratio 2.25), the test at 1% detects the association in a single source
#' of 60, 120, 300 and 600 patients with probability about 0.06, 0.15, 0.49
#' and 0.87. It checks only the pairs the data hold. [add_integration()],
#' [check_integration()] and this function read the same table, from the
#' stored specification.
#'
#' **A fit.** An arm declared with `subgroup_method = "joint"` in [set_agd()]
#' that has a table on a nominal group is fitted with every odds ratio between
#' its two tables fixed at one, and its margins do not say whether that holds.
#' Given a fit, this also measures how far each default marginal effect
#' ([marginal_effects()]; in every study population for data with more than two
#' treatments or studies) could move if it does not. With `theta_j` the log
#' odds ratio of the designated row of the table of two rows in row `j` of the
#' other table against its last row, and `S_j` the derivative of the arm's log
#' likelihood in `theta_j` at a posterior draw, the posterior mean of an effect
#' `g` moves by `sum_j theta_j Cov(g, S_j)` to first order. The movement
#' reported is the largest in absolute value over the associations whose odds
#' ratio between any two rows is at most 2, divided by the posterior SD of the
#' effect. It is computed from about 400 evenly spaced draws (at least 50 for
#' each imputation or node of a fit pooled over several), and `mcse` is its
#' Monte Carlo standard error; being the largest of noisy values, a movement
#' that is truly zero reads as one or two of these errors. An arm is flagged
#' when the movement less two errors is above 0.5.
#'
#' An odds ratio of 2 and half a posterior SD are screening conventions, not
#' estimates of the association or bounds on the bias. A stronger association
#' moves the effect further, and the first order can understate even the
#' movement at 2. The movement is that of the posterior through the arm's
#' likelihood; the shares of the cells over which an effect in the arm's own
#' population is averaged stay those of independence. For a flagged arm, refit
#' with `subgroup_method = "primary"`, or give one of its two tables only, and
#' read both fits. [mlumr()] and [check_diagnostics()] name the flagged arms.
#'
#' @return A data frame of class `"mlumr_nominal_independence"`, one row per
#'   pair and statistic: `group`, `covariate`, `kind` (`"discrete"` or
#'   `"continuous"`), `test` (`"table"`, `"location"` or `"spread"`),
#'   `statistic`, `p_value`, `p_adjusted` (Holm), `null` (`"exact"`,
#'   `"asymptotic"`, `"conditional"` or `"permutation"`), `effect`, `effect_measure`
#'   (`"cramer_v"` or `"epsilon_squared"`), `strata_effect` (the effect size
#'   on the strata of the rows given as strata, `NA` without them), `n`
#'   (patients in the informative sources),
#'   `by_level` (by level of the group, as text: the covariate's mean, its
#'   prevalence when binary, or for `spread` its mean absolute deviation from
#'   the source median) and `left_out` (sources left out, with the reason);
#'   `NULL` without a nominal group or patient-level data. The attributes
#'   `drawn_rows` and `strata_rows` name the aggregate rows whose points are
#'   drawn and those given as strata. For a fit with a joint arm on a nominal
#'   group, the attribute `movement` is a data frame with one row per arm and
#'   marginal effect: `arm`, `estimand`, `movement` and `mcse` (in posterior
#'   SDs) and `flag` (`TRUE`, `FALSE`, or `NA` when 0.5 is within two Monte
#'   Carlo errors of the movement); the table itself then has no rows when
#'   the patient-level data hold no pair to test.
#' @seealso [categorical()], [add_integration()], [check_integration()]
#' @export
nominal_independence <- function(data, seed = 2026, n_perm = 9999,
                                 asymptotic = TRUE) {
  fit <- NULL
  if (inherits(data, c("mlumr_fit", "mlumr_mi_fit"))) {
    fit <- data
    data <- if (inherits(fit, "mlumr_mi_fit")) fit$fits[[1L]]$data else
      fit$data
  }
  if (inherits(data, "mlumr_mi_data")) data <- data$imputations[[1L]]
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be an mlumr_data object", call. = FALSE)
  }
  .check_independence_args(seed, n_perm)
  if (!is.logical(asymptotic) || length(asymptotic) != 1L ||
        is.na(asymptotic)) {
    stop("`asymptotic` must be TRUE or FALSE.", call. = FALSE)
  }
  tab <- .data_independence(data, seed, n_perm, asymptotic)
  movement <- if (!is.null(fit)) .joint_association(fit)
  if (is.null(movement)) return(tab)
  # Without a pair to test, the movements stand on a table of no rows.
  if (is.null(tab)) {
    tab <- structure(data.frame(group = character(0), covariate = character(0)),
                     class = c("mlumr_nominal_independence", "data.frame"))
  }
  attr(tab, "movement") <- movement
  tab
}


#' The association table of a data set, from its stored specification
#'
#' The one reader behind add_integration() (after the specification is
#' stored), check_integration() and nominal_independence(), so that the three
#' give the same table: the groups and the declared distributions of every
#' study whose points are drawn, read from `integration_specs`, and the
#' patient-level data.
#' @noRd
.data_independence <- function(data, seed = 2026, n_perm = 9999,
                               asymptotic = TRUE) {
  groups <- .data_groups(data)
  if (!length(.nominal_groups(groups))) return(NULL)
  ds_lists <- lapply(Filter(function(x) !is.null(x$ds),
                            data$integration_specs$studies), `[[`, "ds")
  kinds <- .independence_kinds(data$ipd$data, groups, data$covariates,
                               ds_lists, data$agd$data)
  tab <- .nominal_association(data$ipd$data, groups, data$covariates, kinds,
                              seed, n_perm, asymptotic)
  if (is.null(tab)) return(NULL)
  .independence_rows(tab, data, groups, kinds)
}


#' The aggregate rows given as strata, by position
#' @noRd
.stratified_rows <- function(data) {
  s <- data$agd$strata
  if (is.null(s)) integer(0) else sort(unique(as.integer(s$.row)))
}


#' Aggregate rows as text: their positions, and their studies when known
#' @noRd
.independence_row_names <- function(agd, rows) {
  if (!length(rows)) return(character(0))
  pos <- .agd_row_text(agd, rows)
  st <- agd[[".study"]]
  if (is.null(st)) return(sprintf("row %s", pos))
  sprintf("row %s (study %s)", pos, as.character(st[rows]))
}


#' What the integration points do with each pair, and what the strata hold
#'
#' An aggregate row given as strata integrates over its own joint profiles;
#' every other row draws the nominal group independently of the other
#' covariates. The rows of each kind are kept as the attributes
#' `drawn_rows` and `strata_rows`, and `strata_effect` is the effect size of
#' the same statistic on the strata, their counts read as patients and each
#' row a source, computed from the counts (`.weighted_pair_effect()`); `NA`
#' without strata.
#' @noRd
.independence_rows <- function(tab, data, groups, kinds) {
  agd <- data$agd$data
  stratified <- .stratified_rows(data)
  drawn <- setdiff(seq_len(nrow(agd)), stratified)
  tab$strata_effect <- NA_real_
  if (length(stratified)) {
    # Read from the profiles and their counts, never repeated into rows: a
    # few profiles can stand for a population of any size.
    s <- data$agd$strata
    prof <- s[, data$covariates, drop = FALSE]
    prof[[".study"]] <- .independence_row_names(agd, as.integer(s$.row))
    held <- .nominal_association(prof, groups, data$covariates, kinds,
                                 with_null = FALSE,
                                 weights = as.numeric(s$.count))
    if (!is.null(held)) {
      key <- function(x) paste(x$group, x$covariate, x$test, sep = "\r")
      tab$strata_effect <- held$effect[match(key(tab), key(held))]
    }
  }
  cols <- names(tab)
  at <- match("effect_measure", cols)
  tab <- tab[, c(cols[seq_len(at)], "strata_effect",
                 setdiff(cols[-seq_len(at)], "strata_effect"))]
  attr(tab, "drawn_rows") <- .independence_row_names(agd, drawn)
  attr(tab, "strata_rows") <- .independence_row_names(agd, stratified)
  class(tab) <- c("mlumr_nominal_independence", "data.frame")
  tab
}


#' Store the association table, warn, and say the association is set aside
#'
#' Called by add_integration() once the specification is stored: the table
#' of `.data_independence()` is kept as `integration_specs$independence`, a
#' clear association is a warning, and when the association was set aside
#' (estimated from the patients, not supplied) the message says so with the
#' strongest association.
#' @noRd
.store_nominal_independence <- function(data, verbose, set_aside) {
  groups <- .data_groups(data)
  nominal <- .nominal_groups(groups)
  if (!length(nominal)) return(data)
  independence <- .data_independence(data)
  drawn <- setdiff(seq_len(nrow(data$agd$data)), .stratified_rows(data))
  if (isTRUE(set_aside) && length(drawn)) {
    .message_nominal_set_aside(nominal, verbose, independence = independence)
  }
  .warn_nominal_association(independence)
  if (!is.null(independence)) data$integration_specs$independence <- independence
  data
}


#' Check `seed` and `n_perm`
#' @noRd
.check_independence_args <- function(seed, n_perm) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)) {
    stop("`seed` must be one finite number.", call. = FALSE)
  }
  if (!is.numeric(n_perm) || length(n_perm) != 1L || !is.finite(n_perm) ||
        n_perm < 1 || n_perm != round(n_perm)) {
    stop("`n_perm` must be a positive whole number.", call. = FALSE)
  }
  invisible(TRUE)
}


#' The most distinct values a covariate can take and be read as discrete
#' @noRd
.independence_max_levels <- 10L


#' The kind of each dimension for the association test
#'
#' Read from the patient-level data the test reads, not from how the
#' distribution was declared: a group's level code, and a covariate whose
#' complete values take at most `.independence_max_levels` distinct values,
#' are discrete (a contingency table); a covariate with more distinct values
#' is continuous (ranks), unless every declaration of it is binary or
#' discrete in some study and its values are whole numbers, which breaks the
#' doubt toward a table.
#' @param ds_lists The declared distributions of each study whose points are
#'   drawn.
#' @return A named character vector over the dimensions.
#' @noRd
.independence_kinds <- function(ipd, groups, covariates, ds_lists, agd) {
  draw <- .draw_names(covariates, groups)
  declared <- function(v) {
    any(vapply(ds_lists, function(ds) {
      if (is.null(ds[[v]])) return(FALSE)
      t <- tryCatch(unname(get_distribution_type(ds[[v]],
                                                 data = as.list(agd[1L, ]))),
                    error = function(e) "continuous")
      t != "continuous"
    }, logical(1)))
  }
  vapply(draw, function(v) {
    if (v %in% names(groups)) return("discrete")
    x <- ipd[[v]]
    x <- x[!is.na(x)]
    if (length(unique(x)) <= .independence_max_levels) return("discrete")
    whole <- all(abs(x - round(x)) < sqrt(.Machine$double.eps))
    if (whole && declared(v)) "discrete" else "continuous"
  }, character(1))
}


#' Pearson statistic of the table of `x` (rows) by level `g` (columns)
#' @noRd
.independence_pearson <- function(x, g) {
  tab <- table(x, g)
  n <- sum(tab)
  e <- outer(rowSums(tab), colSums(tab)) / n
  keep <- e > 0
  sum((tab[keep] - e[keep])^2 / e[keep])
}


#' Kruskal and Wallis statistic of ranks `rk` across levels `g`
#' @param ties The tie correction `1 - sum(t^3 - t) / (n^3 - n)`.
#' @noRd
.independence_kw <- function(rk, g, ties) {
  n <- length(rk)
  rs <- rowsum(rk, g)
  ng <- rowsum(rep(1, n), g)
  h <- 12 / (n * (n + 1)) * sum(rs^2 / ng) - 3 * (n + 1)
  h / ties
}


#' Bounds of the exact null
#'
#' The exact null is listed when the product over sources of the number of
#' tables with the source's margins is at most `.independence_max_tables`
#' and listing them costs at most `.independence_max_work` cells.
#' @noRd
.independence_max_tables <- 1e5
#' @rdname dot-independence_max_tables
#' @noRd
.independence_max_work <- 1e7
#' @rdname dot-independence_max_tables
#' @noRd
.independence_max_rank_exact <- 1000L
#' The most cells of the random tables held at once by the permutations
#' @noRd
.independence_max_block_cells <- 1e6


#' When the chi-square reference is used
#'
#' A source is large for a table statistic when every expected count of its
#' table is at least `.independence_min_expected`, and for a rank statistic
#' when every level of the group holds at least `.independence_min_level`
#' patients.
#' @noRd
.independence_min_expected <- 5
#' @rdname dot-independence_min_expected
#' @noRd
.independence_min_level <- 20L


#' Log of the number of distinct arrangements of a vector
#' @noRd
.log_arrangements <- function(x) {
  counts <- tabulate(match(x, unique(x)))
  lfactorial(length(x)) - sum(lfactorial(counts))
}


#' Log upper bounds on the number of tables with margins `rs` and `cs`
#'
#' A table is fixed by all its rows but one, and a row of total `m` over `L`
#' columns takes at most `choose(m + L - 1, L - 1)` values; so the number of
#' tables is at most the product of that over every row but the largest, and
#' likewise over the columns.
#' @return `c(rows = , cols = )`, the logs of the two bounds.
#' @noRd
.margin_table_bound <- function(rs, cs) {
  one <- function(a, k) {
    a <- sort(a)
    sum(lchoose(a[-length(a)] + k - 1, k - 1))
  }
  c(rows = one(rs, length(cs)), cols = one(cs, length(rs)))
}


#' Every split of `m` into `k` ordered parts, one per row
#' @noRd
.compositions <- function(m, k) {
  if (k == 1L) return(matrix(m, 1L, 1L))
  if (m == 0) return(matrix(0, 1L, k))
  bars <- utils::combn(m + k - 1, k - 1)
  t(diff(rbind(0, bars, m + k)) - 1)
}


#' Every table with row margins `rs` and column margins `cs`
#'
#' Listed row by row, each row a split of its total within what the columns
#' have left; the largest row is the remainder. One table per row of the
#' result, flattened by columns.
#' @noRd
.margin_tables <- function(rs, cs) {
  r <- length(rs)
  big <- which.max(rs)
  cap <- matrix(cs, 1L, length(cs))
  rows <- vector("list", r)
  done <- integer(0)
  for (i in setdiff(seq_len(r), big)) {
    comp <- .compositions(rs[[i]], length(cs))
    a <- rep(seq_len(nrow(cap)), each = nrow(comp))
    b <- rep(seq_len(nrow(comp)), times = nrow(cap))
    rest <- cap[a, , drop = FALSE] - comp[b, , drop = FALSE]
    ok <- rowSums(rest < 0) == 0
    for (j in done) rows[[j]] <- rows[[j]][a[ok], , drop = FALSE]
    rows[[i]] <- comp[b[ok], , drop = FALSE]
    cap <- rest[ok, , drop = FALSE]
    done <- c(done, i)
  }
  rows[[big]] <- cap
  out <- matrix(0, nrow(cap), r * length(cs))
  for (i in seq_len(r)) {
    out[, i + (seq_along(cs) - 1L) * r] <- rows[[i]]
  }
  out
}


#' The table of one source and the statistic of tables like it
#'
#' Under the null, permuting the covariate within the source gives each
#' table with the source's margins the probability
#' `prod(rs!) prod(cs!) / (n! prod(cells!))`, and both statistics depend on
#' the arrangement only through the table of the covariate's values by level:
#' the Pearson statistic through its cells, the Kruskal and Wallis statistic
#' through the rank sums of the levels.
#' @return A list: `vals`, `rs`, `cs`, `n`, `observed` (the flattened
#'   table) and `stat`, a function of a matrix of flattened tables.
#' @noRd
.source_table <- function(part, kind) {
  vals <- sort(unique(part$x))
  # Levels in the order they first appear, so that random tables do not
  # depend on how the levels are labeled.
  levs <- unique(part$g)
  tab <- table(factor(part$x, levels = vals), factor(part$g, levels = levs))
  rs <- rowSums(tab)
  cs <- colSums(tab)
  n <- sum(tab)
  r <- length(vals)
  stat <- if (kind == "continuous") {
    function(m) {
      sums <- vapply(seq_along(cs), function(j) {
        m[, (j - 1L) * r + seq_len(r), drop = FALSE] %*% vals
      }, numeric(nrow(m)))
      sums <- matrix(sums, nrow(m))
      (12 / (n * (n + 1)) * colSums(t(sums)^2 / cs) - 3 * (n + 1)) /
        part$ties
    }
  } else {
    e <- as.vector(outer(rs, cs)) / n
    function(m) colSums((t(m) - e)^2 / e)
  }
  list(vals = vals, rs = rs, cs = cs, n = n, observed = as.vector(tab),
       stat = stat)
}


#' The exact null of a source: its statistic and probability on every table
#' @noRd
.source_exact <- function(st, by_cols) {
  if (by_cols) {
    # Listed with the roles of rows and columns exchanged, then read back.
    m <- .margin_tables(st$cs, st$rs)
    r <- length(st$rs)
    l <- length(st$cs)
    idx <- as.vector(t(matrix(seq_len(r * l), r, l)))
    back <- integer(r * l)
    back[idx] <- seq_len(r * l)
    m <- m[, back, drop = FALSE]
  } else {
    m <- .margin_tables(st$rs, st$cs)
  }
  lp <- sum(lfactorial(st$rs)) + sum(lfactorial(st$cs)) - lfactorial(st$n) -
    rowSums(lfactorial(m))
  list(stat = st$stat(m), prob = exp(lp))
}


#' The median of `x` repeated by the whole counts `w`
#'
#' As `stats::median(rep(x, w))`, without the repetition: the middle value of
#' the counts' cumulative distribution, or the mean of the two middle values
#' when the total is even.
#' @noRd
.weighted_median <- function(x, w) {
  o <- order(x)
  x <- x[o]
  cw <- cumsum(w[o])
  n <- cw[length(cw)]
  at <- function(k) x[[which(cw >= k)[[1L]]]]
  half <- (n + 1) %/% 2
  if (n %% 2 == 1) at(half) else mean(c(at(half), at(half + 1)))
}


#' The effect size of one pair on profiles with whole counts
#'
#' What `.independence_pair()` gives on the profiles repeated by their
#' counts, computed from the counts: a table of the covariate's distinct
#' values by level, weighted, per source; the Pearson statistic from its
#' cells, or the Kruskal and Wallis statistic from midranks of the weighted
#' distinct values (ties by count). The cost grows with the profiles, not
#' with the counts. No null distribution.
#' @param test `"table"`, `"location"` or `"spread"`.
#' @return A list as `.independence_pair()`'s, with `p_value` and `null`
#'   missing and no means.
#' @noRd
.weighted_pair_effect <- function(g, x, w, src, test) {
  keep <- w > 0
  g <- g[keep]
  x <- x[keep]
  w <- w[keep]
  src <- src[keep]
  observed <- 0
  denom <- 0
  n_all <- 0
  left <- character(0)
  for (s in sort(unique(src))) {
    i <- which(src == s)
    xs <- x[i]
    if (test == "spread") xs <- abs(xs - .weighted_median(xs, w[i]))
    if (length(unique(xs)) < 2L) {
      left <- c(left, sprintf("%s (the covariate is constant)", s))
      next
    }
    if (length(unique(g[i])) < 2L) {
      left <- c(left, sprintf("%s (one level of the group)", s))
      next
    }
    vals <- sort(unique(xs))
    levs <- sort(unique(g[i]))
    tab <- matrix(0, length(vals), length(levs))
    idx <- cbind(match(xs, vals), match(g[i], levs))
    for (k in seq_len(nrow(idx))) {
      tab[idx[k, 1L], idx[k, 2L]] <- tab[idx[k, 1L], idx[k, 2L]] + w[i][[k]]
    }
    rs <- rowSums(tab)
    cs <- colSums(tab)
    n <- sum(tab)
    if (test == "table") {
      e <- outer(rs, cs) / n
      ok <- e > 0
      observed <- observed + sum((tab[ok] - e[ok])^2 / e[ok])
      denom <- denom + n * (min(length(vals), length(levs)) - 1)
    } else {
      mid <- cumsum(rs) - (rs - 1) / 2
      ties <- 1 - sum(rs^3 - rs) / (n^3 - n)
      sums <- colSums(tab * mid)
      observed <- observed +
        (12 / (n * (n + 1)) * sum(sums^2 / cs) - 3 * (n + 1)) / ties
      denom <- denom + (n - 1)
    }
    n_all <- n_all + n
  }
  effect <- if (n_all == 0) {
    NA_real_
  } else if (test == "table") {
    sqrt(observed / denom)
  } else {
    observed / denom
  }
  list(statistic = if (n_all == 0) NA_real_ else observed,
       p_value = NA_real_, null = NA_character_, effect = effect,
       n = n_all, means = NULL, left_out = left)
}


#' The conditional reference of a rank statistic with rare levels
#'
#' The tie-corrected Kruskal and Wallis statistic of a source is
#' `(N - 1) B / SST`, with `B` the between-level sum of squares of the ranks
#' and `SST` their total sum of squares. Split the levels into rare ones
#' (fewer than `.independence_min_level` patients; the largest level is never
#' rare) and the others. `B` is the rare levels' part, the part of the other
#' levels pooled against the mean, and `Q`, the between-level sum of squares
#' among the other levels about their own mean. Given the ranks the rare
#' levels draw, the other levels split the remaining ranks at random, and `Q`
#' scaled by the variance of the remaining ranks is referred to the
#' chi-square distribution with one less degree of freedom than they have
#' levels, the reference of a large source. The rare levels' ranks are drawn
#' by permutation (only their positions, so each draw costs the size of the
#' rare levels, not of the source) and `Q` by a chi-square draw; with one
#' level besides the rare ones there is no `Q`, and the reference is exact
#' permutation. The sources add.
#' @return The p value, `(1 + #{T_b >= T}) / (n_perm + 1)`.
#' @noRd
.conditional_rank_p <- function(parts, observed, tol, seed, n_perm) {
  pre <- lapply(parts, function(p) {
    nj <- table(p$g)
    rare <- nj < .independence_min_level
    rare[which.max(nj)] <- FALSE
    dev <- p$x - mean(p$x)
    list(n = length(p$x), dev = dev, sst = sum(dev^2),
         ns = as.integer(nj[rare]), nb = length(p$x) - sum(nj[rare]),
         df = sum(!rare) - 1L)
  })
  .with_local_seed(seed, {
    total <- numeric(n_perm)
    for (q in pre) {
      k <- sum(q$ns)
      part_t <- numeric(n_perm)
      rem <- rep(q$sst, n_perm)
      if (k > 0L) {
        lev <- rep(seq_along(q$ns), q$ns)
        hash <- k <= q$n / 2
        for (b in seq_len(n_perm)) {
          d <- q$dev[sample.int(q$n, k, useHash = hash)]
          sj <- rowsum(d, lev, reorder = TRUE)
          s_all <- sum(d)
          part_t[b] <- sum(sj^2 / q$ns) + s_all^2 / q$nb
          rem[b] <- q$sst - sum(d^2) - s_all^2 / q$nb
        }
      }
      if (q$df > 0L) {
        part_t <- part_t + rem / (q$nb - 1) * stats::rchisq(n_perm, q$df)
      }
      total <- total + (q$n - 1) / q$sst * part_t
    }
    (1 + sum(total >= observed - tol)) / (n_perm + 1)
  })
}


#' The association test of one nominal group with one covariate
#'
#' @param g The group's level code by patient; `x` the covariate; `src` the
#'   source of each patient (complete rows only).
#' @param kind `"discrete"` or `"continuous"`.
#' @return A list: `statistic`, `p_value`, `null`, `effect`, `n`, `means`
#'   (the covariate's mean by level, on its own scale, over the informative
#'   sources) and
#'   `left_out` (the sources left out, with the reason).
#' @noRd
.independence_pair <- function(g, x, src, kind, seed, n_perm,
                               asymptotic = TRUE, with_null = TRUE) {
  sources <- sort(unique(src))
  left <- character(0)
  parts <- list()
  for (s in sources) {
    i <- which(src == s)
    if (length(unique(x[i])) < 2L) {
      left <- c(left, sprintf("%s (the covariate is constant)", s))
      next
    }
    if (length(unique(g[i])) < 2L) {
      left <- c(left, sprintf("%s (one level of the group)", s))
      next
    }
    part <- list(g = g[i], x = x[i], raw = x[i])
    if (kind == "continuous") {
      part$x <- rank(part$x)
      tt <- table(part$x)
      n <- length(i)
      part$ties <- 1 - sum(tt^3 - tt) / (n^3 - n)
    }
    parts[[length(parts) + 1L]] <- part
  }
  if (!length(parts)) {
    return(list(statistic = NA_real_, p_value = NA_real_, null = NA_character_,
                effect = NA_real_, n = 0L, means = NULL, left_out = left))
  }
  stat_of <- function(part, xs) {
    if (kind == "continuous") {
      .independence_kw(xs, part$g, part$ties)
    } else {
      .independence_pearson(xs, part$g)
    }
  }
  observed <- sum(vapply(parts, function(p) stat_of(p, p$x), numeric(1)))
  tol <- 1e-9 * max(1, abs(observed))
  tabs <- lapply(parts, .source_table, kind = kind)
  if (!with_null) {
    p_value <- NA_real_
    null <- NA_character_
  } else {
    # The tables of each source, bounded: listing them costs the bound times
    # the cells of a table, and the null combines every table of every source.
    bounds <- lapply(seq_along(parts), function(k) {
      b <- .margin_table_bound(tabs[[k]]$rs, tabs[[k]]$cs)
      list(by_cols = b[["cols"]] < b[["rows"]],
           list = min(b),
           tables = min(b, .log_arrangements(parts[[k]]$x)),
           cells = length(tabs[[k]]$rs) * length(tabs[[k]]$cs))
    })
    work <- sum(vapply(bounds, function(b) exp(b$list) * b$cells, numeric(1)))
    tables <- sum(vapply(bounds, `[[`, numeric(1), "tables"))
    n_src <- vapply(parts, function(p) length(p$x), numeric(1))
    large <- all(vapply(tabs, function(st) {
      if (kind == "continuous") {
        min(st$cs) >= .independence_min_level
      } else {
        min(outer(st$rs, st$cs)) / st$n >= .independence_min_expected
      }
    }, logical(1)))
    if (tables <= log(.independence_max_tables) &&
          work <= .independence_max_work &&
          (kind != "continuous" || max(n_src) <= .independence_max_rank_exact)) {
      # Every table of every source, with its probability under the null.
      dist <- list(stat = 0, prob = 1)
      for (k in seq_along(parts)) {
        one <- .source_exact(tabs[[k]], bounds[[k]]$by_cols)
        dist <- list(stat = as.vector(outer(dist$stat, one$stat, `+`)),
                     prob = as.vector(outer(dist$prob, one$prob)))
      }
      p_value <- min(1, sum(dist$prob[dist$stat >= observed - tol]))
      null <- "exact"
    } else if (asymptotic && large) {
      # Every source large: the chi-square reference, its degrees of freedom
      # summed over the sources.
      df <- sum(vapply(tabs, function(st) {
        (length(st$cs) - 1) * if (kind == "continuous") 1 else length(st$rs) - 1
      }, numeric(1)))
      p_value <- stats::pchisq(observed, df, lower.tail = FALSE)
      null <- "asymptotic"
    } else if (asymptotic && kind == "continuous" &&
                 max(n_src) > .independence_max_rank_exact) {
      # A large source with a rare level: its rare levels by permutation, the
      # others by the chi-square reference (`.conditional_rank_p()`).
      p_value <- .conditional_rank_p(parts, observed, tol, seed, n_perm)
      null <- "conditional"
    } else {
      # Random permutations within each source, in blocks of 1000 that fix the
      # order of the draws. A table statistic draws the tables with the
      # source's margins directly (as a permutation would give them); a rank
      # statistic permutes the ranks one permutation at a time and keeps only
      # the rank sums of the levels, so its memory grows with the source, not
      # with the permutations.
      stat_block <- function(k, m) {
        part <- parts[[k]]
        if (kind == "continuous") {
          n <- length(part$x)
          gi <- match(part$g, sort(unique(part$g)))
          nj <- tabulate(gi)
          vapply(seq_len(m), function(b) {
            sums <- rowsum(part$x[sample.int(n)], gi, reorder = TRUE)
            (12 / (n * (n + 1)) * sum(sums^2 / nj) - 3 * (n + 1)) / part$ties
          }, numeric(1))
        } else {
          # The tables in sub-blocks of at most
          # `.independence_max_block_cells` cells: r2dtable() draws them in
          # sequence, so the draws do not depend on the width.
          st <- tabs[[k]]
          cells <- length(st$rs) * length(st$cs)
          w <- max(1L, min(m, floor(.independence_max_block_cells / cells)))
          out <- numeric(m)
          done <- 0L
          while (done < m) {
            j <- min(w, m - done)
            drawn <- stats::r2dtable(j, st$rs, st$cs)
            out[done + seq_len(j)] <-
              st$stat(matrix(unlist(drawn, use.names = FALSE), nrow = j,
                             byrow = TRUE))
            done <- done + j
          }
          out
        }
      }
      count <- .with_local_seed(seed, {
        hits <- 0L
        done <- 0L
        while (done < n_perm) {
          m <- min(1000L, n_perm - done)
          t_b <- numeric(m)
          for (k in seq_along(parts)) t_b <- t_b + stat_block(k, m)
          hits <- hits + sum(t_b >= observed - tol)
          done <- done + m
        }
        hits
      })
      p_value <- (1 + count) / (n_perm + 1)
      null <- "permutation"
    }
  }
  n_all <- vapply(parts, function(p) length(p$x), numeric(1))
  effect <- if (kind == "continuous") {
    observed / sum(n_all - 1)
  } else {
    dims <- vapply(parts, function(p) {
      min(length(unique(p$x)), length(unique(p$g))) - 1
    }, numeric(1))
    sqrt(observed / sum(n_all * dims))
  }
  gg <- unlist(lapply(parts, `[[`, "g"))
  xx <- unlist(lapply(parts, `[[`, "raw"))
  list(statistic = observed, p_value = p_value, null = null, effect = effect,
       n = as.integer(sum(n_all)), means = vapply(split(xx, gg), mean, 0),
       left_out = left)
}


#' The association of each nominal group with each other dimension
#'
#' @param ipd The patient-level data (indicators as columns).
#' @param types The kind of each dimension (`.independence_kinds()`).
#' @return The table of `nominal_independence()`, or `NULL`.
#' @noRd
.nominal_association <- function(ipd, groups, covariates, types,
                                 seed = 2026, n_perm = 9999,
                                 asymptotic = TRUE, with_null = TRUE,
                                 weights = NULL) {
  nominal <- .nominal_groups(groups)
  if (!length(nominal) || is.null(ipd) || !nrow(ipd)) return(NULL)
  ipd <- .categorical_ipd(ipd, groups)
  src <- if (!is.null(ipd[[".study"]])) as.character(ipd[[".study"]]) else
    rep("the patient-level data", nrow(ipd))
  draw <- .draw_names(covariates, groups)
  rows <- list()
  done <- character(0)
  for (gname in nominal) {
    g <- groups[[gname]]
    labels <- .group_level_labels(g)
    for (v in setdiff(draw, gname)) {
      key <- paste(sort(c(gname, v)), collapse = "\r")
      if (key %in% done) next
      done <- c(done, key)
      ok <- !is.na(ipd[[gname]]) & !is.na(ipd[[v]])
      kind <- if (v %in% names(types)) types[[v]] else "continuous"
      xv <- ipd[[v]][ok]
      sv <- src[ok]
      # A continuous covariate is tested for a shift of its ranks across
      # levels and, beside it, for a difference of spread: the ranks of its
      # absolute deviations from its median in the source.
      tests <- if (kind == "continuous") c("location", "spread") else "table"
      for (test in tests) {
        if (!is.null(weights)) {
          # Profiles with whole counts: the effect from the counts.
          res <- .weighted_pair_effect(ipd[[gname]][ok], xv, weights[ok], sv,
                                       test)
        } else {
          xt <- if (test == "spread") {
            abs(xv - stats::ave(xv, sv, FUN = stats::median))
          } else {
            xv
          }
          res <- .independence_pair(ipd[[gname]][ok], xt, sv,
                                    if (test == "table") "discrete" else
                                      "continuous", seed, n_perm,
                                    asymptotic, with_null)
        }
        m <- res$means
        by_level <- if (is.null(m)) {
          NA_character_
        } else {
          paste(sprintf("%s %s", labels[as.numeric(names(m)) + 1L],
                        format(signif(m, 3L))), collapse = ", ")
        }
        rows[[length(rows) + 1L]] <- data.frame(
          group = gname, covariate = v, kind = kind, test = test,
          statistic = res$statistic, p_value = res$p_value,
          null = res$null, effect = res$effect,
          effect_measure = if (test == "table") "cramer_v" else
            "epsilon_squared",
          n = res$n, by_level = by_level,
          left_out = if (length(res$left_out)) {
            paste(res$left_out, collapse = "; ")
          } else {
            NA_character_
          },
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  tested <- !is.na(out$p_value)
  out$p_adjusted <- NA_real_
  out$p_adjusted[tested] <- stats::p.adjust(out$p_value[tested],
                                            method = "holm")
  out <- out[, c("group", "covariate", "kind", "test", "statistic", "p_value",
                 "p_adjusted", "null", "effect", "effect_measure", "n",
                 "by_level", "left_out")]
  rownames(out) <- NULL
  class(out) <- c("mlumr_nominal_independence", "data.frame")
  out
}


#' The labels of a group's levels in code order
#' @noRd
.group_level_labels <- function(g) {
  codes <- c(.reference_code(g), vapply(seq_along(g$indicators), function(k) {
    .level_code(g, k)
  }, numeric(1)))
  labels <- c(.reference_label(g), g$indicators)
  labels[order(codes)]
}


#' The threshold of the warning on an association
#' @noRd
.independence_alpha <- 0.01


#' Warn on clear associations of nominal groups
#'
#' One warning of class `mlumr_nominal_association` naming each pair whose
#' Holm-adjusted p value is at or below 0.01, with its effect size and the
#' covariate's mean by level, when at least one aggregate row draws the group
#' independently of the other covariates; it names those rows. When every
#' row is given as strata, which carry their own joint profiles, there is no
#' warning. Never an error.
#' @param tab The table of `.data_independence()`.
#' @noRd
.warn_nominal_association <- function(tab) {
  if (is.null(tab)) return(invisible(NULL))
  hit <- .independence_hits(tab)
  drawn <- attr(tab, "drawn_rows")
  if (!nrow(hit) || (!is.null(drawn) && !length(drawn))) {
    return(invisible(NULL))
  }
  strata <- attr(tab, "strata_rows")
  lines <- sprintf("`%s` and `%s`%s: %s; %s by level of `%s`: %s%s",
                   hit$group, hit$covariate,
                   ifelse(hit$test == "table", "", sprintf(" (%s)", hit$test)),
                   .independence_effect_text(hit),
                   .independence_summary_name(hit$test), hit$group,
                   hit$by_level, .independence_strata_text(hit))
  where <- if (is.null(drawn)) {
    "The integration points hold these independent"
  } else {
    sprintf(paste("The integration points of aggregate %s draw the group",
                  "independently of the other covariates"),
            paste(drawn, collapse = ", "))
  }
  held <- if (length(strata)) {
    sprintf(paste0(" Aggregate %s %s given as strata and carry their own ",
                   "joint profiles; the association those strata hold is ",
                   "given with each pair."),
            paste(strata, collapse = ", "),
            if (length(strata) == 1L) "is" else "are")
  } else {
    ""
  }
  .warn_classed(sprintf(paste0(
    "The patient-level data associate a nominal categorical group with ",
    "another covariate (Holm-adjusted p at or below %s):\n  %s\n%s; the ",
    "patient-level data do not hold them independent.%s A nominal group is ",
    "integrated as independent of every other covariate in a row whose ",
    "points are drawn, so the population the fit integrates over there lacks ",
    "this association, and a table by the group would ascribe to the group ",
    "differences that belong to the other covariate. Remedies: give those ",
    "aggregate rows as strata (set_strata()), which carry their joint ",
    "profiles; and do not read a table by this group as evidence about the ",
    "group without a sensitivity analysis. See ?nominal_independence."
  ), format(.independence_alpha), paste(lines, collapse = "\n  "), where,
  held), "mlumr_nominal_association")
  invisible(NULL)
}


#' The rows of the association table at or below the threshold
#' @noRd
.independence_hits <- function(tab) {
  tab[!is.na(tab$p_adjusted) & tab$p_adjusted <= .independence_alpha, ,
      drop = FALSE]
}


#' The association the strata hold, as text to follow a pair
#' @noRd
.independence_strata_text <- function(tab) {
  se <- tab$strata_effect
  if (is.null(se)) return(rep("", nrow(tab)))
  ifelse(is.na(se), "",
         sprintf("; in the strata: %s %s",
                 ifelse(tab$effect_measure == "cramer_v", "Cramer's V",
                        "epsilon squared"),
                 format(signif(se, 2L))))
}


#' What the `by_level` column summarizes, by test
#' @noRd
.independence_summary_name <- function(test) {
  c(table = "mean (share)", location = "mean",
    spread = "mean absolute deviation from the source median")[test]
}


#' The effect size and test of rows of the association table, as text
#' @noRd
.independence_effect_text <- function(tab) {
  sprintf("%s %s, Holm-adjusted p %s",
          ifelse(tab$effect_measure == "cramer_v", "Cramer's V",
                 "epsilon squared"),
          format(signif(tab$effect, 2L)),
          format(signif(tab$p_adjusted, 2L)))
}


#' The strongest association of each nominal group, as text for the message
#' that sets the association aside
#' @noRd
.independence_summary <- function(tab, group) {
  if (is.null(tab)) return("")
  one <- tab[tab$group == group & !is.na(tab$effect), , drop = FALSE]
  if (!nrow(one)) return("")
  top <- one[which.max(one$effect), , drop = FALSE]
  sprintf(" (strongest association in the patient-level data: `%s`%s, %s)",
          top$covariate, if (top$test == "table") "" else
            sprintf(" (%s)", top$test), .independence_effect_text(top))
}


#' The pairs of a clear association, printed under a population comparison
#'
#' Read as the warning reads them: the rows whose points draw the group
#' independently are named; when every row is given as strata the table
#' describes the patients only.
#' @noRd
.print_nominal_association <- function(tab) {
  if (is.null(tab)) return(invisible(NULL))
  hit <- .independence_hits(tab)
  if (!nrow(hit)) {
    cat("No nominal group is clearly associated with another covariate in the",
        "patient-level\ndata (nominal_independence()).\n")
    return(invisible(NULL))
  }
  drawn <- attr(tab, "drawn_rows")
  head <- if (!is.null(drawn) && !length(drawn)) {
    paste0("Nominal groups associated in the patient-level data ",
           "(nominal_independence()).\nEvery aggregate row is given as ",
           "strata, which carry their own joint distribution;\nthe table ",
           "describes the patients only:\n")
  } else if (is.null(drawn)) {
    paste0("Nominal groups integrated as independent but associated in the ",
           "patient-level data\n(nominal_independence()):\n")
  } else {
    paste0("Nominal groups drawn independently in aggregate ",
           paste(drawn, collapse = ", "),
           "\nbut associated in the patient-level data ",
           "(nominal_independence()):\n")
  }
  cat(head, paste(sprintf("  %s ~ %s%s: %s%s\n", hit$group, hit$covariate,
                          ifelse(hit$test == "table", "",
                                 sprintf(" (%s)", hit$test)),
                          .independence_effect_text(hit),
                          .independence_strata_text(hit)), collapse = ""),
      sep = "")
  invisible(NULL)
}


#' @export
print.mlumr_nominal_independence <- function(x, digits = 3, ...) {
  if (!nrow(x) && !is.null(attr(x, "movement"))) {
    cat("The patient-level data hold no pair of a nominal group and another",
        "covariate.\n")
    .print_joint_association(attr(x, "movement"), digits)
    return(invisible(x))
  }
  cat("Association of nominal categorical groups with the other covariates",
      "in the\npatient-level data (Holm adjustment over the rows)\n")
  cols <- c("group", "covariate", "test", "statistic", "null", "p_adjusted",
            "effect", "effect_measure", "strata_effect", "by_level")
  show <- as.data.frame(x)[, intersect(cols, names(x))]
  if (all(is.na(show$strata_effect))) show$strata_effect <- NULL
  for (v in intersect(c("statistic", "p_adjusted", "effect", "strata_effect"),
                      names(show))) {
    show[[v]] <- signif(show[[v]], digits)
  }
  print(show, row.names = FALSE)
  left <- x$left_out[!is.na(x$left_out)]
  if (length(left)) {
    cat("Sources left out:", paste(unique(left), collapse = "; "), "\n")
  }
  drawn <- attr(x, "drawn_rows")
  strata <- attr(x, "strata_rows")
  if (length(drawn)) {
    cat("Aggregate rows whose points draw the groups independently:",
        paste(drawn, collapse = ", "), "\n")
  }
  if (length(strata)) {
    cat("Aggregate rows given as strata, with their own joint profiles",
        "(strata_effect):", paste(strata, collapse = ", "), "\n")
  }
  if (!is.null(drawn) && !length(drawn)) {
    cat("Every aggregate row is given as strata: the table describes the",
        "patients only.\n")
  }
  .print_joint_association(attr(x, "movement"), digits)
  invisible(x)
}
