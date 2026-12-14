# Tie aggregation for the survival AgD likelihood.
#
# mlumr's survival AgD likelihood sums, over comparator pseudo-individuals j,
# the term
#
#   agd_ll[j] = logMeanExp_m surv_ll(t_j, start_j, delay_j, status_j |
#                                    mu_cmp + x_int[m]' beta)
#
# The integration grid (and hence eta) is a property of the arm, so agd_ll[j]
# depends on the row only through (arm_j, time_j, start_j, delay_j, status_j)
# for the parametric models, or through (arm_j, status_j, spline-basis rows)
# for the M-spline models. Pseudo-individuals that share that key have an
# identical likelihood contribution, so w identical copies of a term l satisfy
#
#   l + l + ... + l (w times) = w * l        (distributive law, exact).
#
# Tie aggregation keeps one retained row per key with an integer multiplicity
# `agd_count`, and the Stan model replaces `sum(agd_ll)` with the
# multiplicity-weighted sum. Two representations of the comparator rows
# therefore exist and must never be confused:
#
#   * the compact representation the sampler sees: U retained rows, `agd_count`
#     of length U summing to N, `log_lik_agd` of length U holding the
#     unweighted per-row value;
#   * the expanded representation every diagnostic needs: N original
#     observations, one `log_lik_agd` column each, in the original order, with
#     the original arm sequence.
#
# `.tieagg_prepare_survival()` produces the compact data and records the
# metadata that maps back (state "compact"); `.tieagg_restore_pointwise()`
# checks that metadata against the fitted multiplicities and expands (state
# "expanded"); `.tieagg_diagnostic_view()` applies the expansion to a fit
# object for the package's diagnostics. The sampler's data are never edited in
# place. Floating-point parity of the weighted target is verified natively at
# a stated tolerance (tests/parity/reuse-parity-gate.R), because changing the
# summation structure need not be bitwise identical.

.tieagg_version <- 1L

#' Collapse tied survival pseudo-IPD rows and attach `agd_count`
#'
#' Operates on the assembled survival `stan_data` list (parametric or
#' M-spline). Returns the same list with every per-pseudo-individual array
#' subset to its unique rows, `n_agd` reduced accordingly, and an integer
#' `agd_count` of group sizes. The compact-to-original metadata are stored as
#' attributes: `tieagg_map` (original row to retained row),
#' `tieagg_original_arm`, `tieagg_n_original`, `tieagg_state = "compact"`,
#' and `tieagg_version`.
#'
#' Exactness is structural: rows are merged only when their likelihood inputs
#' are identical, so the weighted sum equals the original sum exactly. The key
#' is conservative; equal keys imply equal contributions, and rows that differ
#' in any input stay apart.
#' @noRd
.tieagg_collapse_survival <- function(stan_data) {
  n <- .tieagg_check_fresh(stan_data)
  original_arm <- as.integer(stan_data$agd_arm)
  key <- .tieagg_row_key(stan_data)
  if (n <= 1L) {
    return(.tieagg_stamp(stan_data, count = rep.int(1L, n), map = seq_len(n),
                         original_arm = original_arm, n_original = n))
  }
  reps <- !duplicated(key)             # first occurrence of each unique key
  grp <- match(key, key[reps])         # original row -> unique row (1..U)
  count <- as.integer(tabulate(grp, nbins = sum(reps)))
  keep <- which(reps)

  vec_fields <- c("agd_time", "agd_start_time", "agd_delay_time",
                  "agd_status", "agd_arm")
  for (f in intersect(vec_fields, names(stan_data))) {
    stan_data[[f]] <- stan_data[[f]][keep]
  }
  mat_fields <- c("b_agd", "ib_agd", "ib_agd_start", "ib_agd_delay")
  for (f in intersect(mat_fields, names(stan_data))) {
    stan_data[[f]] <- stan_data[[f]][keep, , drop = FALSE]
  }
  stan_data$n_agd <- length(keep)
  .tieagg_stamp(stan_data, count = count, map = grp,
                original_arm = original_arm, n_original = n)
}

#' Prepare survival Stan data with or without row collapse
#'
#' This is the single integration point. It must be called
#' after covariate centering, QR construction, flexible-baseline basis
#' construction, and every propriety guard, so those calculations still see
#' every original pseudo-individual: immediately before backend dispatch.
#' `collapse = FALSE` supplies unit multiplicities and the same metadata
#' without changing the rows, so both settings produce the compact
#' representation the tie-aggregation models expect.
#' @noRd
.tieagg_prepare_survival <- function(stan_data, collapse = TRUE) {
  if (!is.logical(collapse) || length(collapse) != 1L || is.na(collapse)) {
    stop("`collapse` must be one non-missing logical value.", call. = FALSE)
  }
  if (collapse) return(.tieagg_collapse_survival(stan_data))
  n <- .tieagg_check_fresh(stan_data)
  .tieagg_row_key(stan_data, key = FALSE) # validates the row fields
  .tieagg_stamp(stan_data, count = rep.int(1L, n), map = seq_len(n),
                original_arm = as.integer(stan_data$agd_arm), n_original = n)
}

#' Refuse data already prepared, and return the validated row count
#' @noRd
.tieagg_check_fresh <- function(stan_data) {
  n <- stan_data$n_agd
  if (is.null(n) || length(n) != 1L || is.na(n) || n < 0 || n != as.integer(n)) {
    stop("`stan_data$n_agd` must be one non-negative integer.", call. = FALSE)
  }
  if (!is.null(stan_data$agd_count) ||
        !is.null(attr(stan_data, "tieagg_map", exact = TRUE)) ||
        !is.null(attr(stan_data, "tieagg_state", exact = TRUE))) {
    stop("The survival data have already been prepared for tie aggregation.",
         call. = FALSE)
  }
  n <- as.integer(n)
  if (length(stan_data$agd_arm) != n) {
    stop("`stan_data$agd_arm` must have one value per AgD row.", call. = FALSE)
  }
  n
}

#' Attach the multiplicities and the compact-to-original metadata
#' @noRd
.tieagg_stamp <- function(stan_data, count, map, original_arm, n_original) {
  stan_data$agd_count <- as.integer(count)
  attr(stan_data, "tieagg_map") <- as.integer(map)
  attr(stan_data, "tieagg_original_arm") <- as.integer(original_arm)
  attr(stan_data, "tieagg_n_original") <- as.integer(n_original)
  attr(stan_data, "tieagg_state") <- "compact"
  attr(stan_data, "tieagg_version") <- .tieagg_version
  stan_data
}

#' Row-identity key for survival tie aggregation
#'
#' Two pseudo-individuals get the same key only when their AgD likelihood
#' contributions are identical: arm and status always, plus the raw
#' (time, start, delay) tuple for the parametric models or the exact M-spline
#' basis rows for the flexible-baseline models. C99 hexadecimal formatting
#' (`%a`) represents each finite binary double without display rounding, so
#' adjacent representable doubles never merge.
#'
#' The normal path keys on raw times even for M-spline models. The basis-row
#' branch is retained for isolated already-transformed inputs and uses the
#' same lossless hexadecimal representation.
#'
#' With `key = FALSE` the row fields are validated and no key is built (the
#' path for settings without tie aggregation); the result is then `NULL`.
#' @noRd
.tieagg_row_key <- function(stan_data, key = TRUE) {
  parts <- list(arm = stan_data$agd_arm, status = stan_data$agd_status)
  n <- length(parts$arm)
  valid_integer_field <- function(x, lower, upper = Inf) {
    is.numeric(x) && length(x) == n && !anyNA(x) && all(is.finite(x)) &&
      all(x == floor(x)) && all(x >= lower) && all(x <= upper)
  }
  if (!valid_integer_field(parts$arm, 1L)) {
    stop("`stan_data$agd_arm` must contain one positive integer per AgD row.",
         call. = FALSE)
  }
  if (!valid_integer_field(parts$status, 0L, 3L)) {
    stop("`stan_data$agd_status` must contain one value in 0..3 per AgD row.",
         call. = FALSE)
  }
  if (!is.null(stan_data$agd_time)) {
    raw <- list(
      time = stan_data$agd_time,
      start = stan_data$agd_start_time,
      delay = stan_data$agd_delay_time
    )
    if (any(vapply(raw, length, integer(1)) != n)) {
      stop("Survival time fields must contain one value per AgD row.",
           call. = FALSE)
    }
    # This branch is the one the package builder actually takes, for M-spline
    # models as well as parametric ones, because .build_stan_data_survival()
    # always sets agd_time before the flexible-baseline branch adds the bases.
    # Keying on raw times is exact for an M-spline model only because the basis
    # is a deterministic function of time within an arm: every
    # pseudo-individual of an arm takes the knots of the arm's shape group
    # (for two-treatment data, the comparator study's), so equal times of one
    # arm imply equal basis rows. That is an invariant of the current builder,
    # not of the key, so it is asserted here rather than letting a future
    # per-row knot sequence silently merge rows whose likelihood
    # contributions differ.
    basis_fields <- intersect(c("b_agd", "ib_agd", "ib_agd_start",
                                "ib_agd_delay"), names(stan_data))
    for (f in basis_fields) {
      m <- stan_data[[f]]
      if (!is.matrix(m) || nrow(m) != n) {
        stop(sprintf("`stan_data$%s` must have one row per AgD row.", f),
             call. = FALSE)
      }
      # Without aggregation nothing is merged, so the equal-time comparison,
      # which only guards a merge, is skipped.
      if (!key) next
      src <- switch(f, b_agd = raw$time, ib_agd = raw$time,
                    ib_agd_start = raw$start, ib_agd_delay = raw$delay)
      # Rows merge only within an arm, and every row of an arm has the knots
      # of the arm's shape group, so equal times are compared within arms.
      enc <- paste(parts$arm, .tieagg_encode_double(src, f))
      dup_time <- duplicated(enc)
      if (any(dup_time)) {
        first <- match(enc[dup_time], enc)
        if (!isTRUE(all.equal(m[dup_time, , drop = FALSE],
                              m[first, , drop = FALSE], tolerance = 0))) {
          stop("Equal survival times produced different `", f, "` rows, so the ",
               "comparator basis is not a single deterministic function of ",
               "time and the raw-time key would merge rows with different ",
               "likelihood contributions.", call. = FALSE)
        }
      }
    }
    parts$time <- .tieagg_encode_double(raw$time, "agd_time")
    parts$start <- .tieagg_encode_double(raw$start, "agd_start_time")
    parts$delay <- .tieagg_encode_double(raw$delay, "agd_delay_time")
    if (!key) return(invisible(NULL))
  } else {
    serialize_rows <- function(m, name) {
      if (!is.matrix(m) || !is.numeric(m) || nrow(m) != n) {
        stop(sprintf("`stan_data$%s` must be a numeric matrix with one row per AgD row.",
                     name),
             call. = FALSE)
      }
      apply(m, 1L, function(r) {
        paste(.tieagg_encode_double(r, name), collapse = ",")
      })
    }
    parts$b <- serialize_rows(stan_data$b_agd, "b_agd")
    parts$ib <- serialize_rows(stan_data$ib_agd, "ib_agd")
    parts$ibs <- serialize_rows(stan_data$ib_agd_start, "ib_agd_start")
    parts$ibd <- serialize_rows(stan_data$ib_agd_delay, "ib_agd_delay")
    if (!key) return(invisible(NULL))
  }
  do.call(paste, c(parts, sep = "|"))
}

#' Encode finite doubles without decimal display rounding
#' @noRd
.tieagg_encode_double <- function(x, name) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) {
    stop(sprintf("`stan_data$%s` must contain only finite numeric values.", name),
         call. = FALSE)
  }
  # Adding zero turns a negative zero into a positive one, so the two zeros,
  # which give identical likelihood contributions, share a key.
  sprintf("%a", as.double(x) + 0)
}

#' Read and check the compact-to-original metadata against the fitted counts
#'
#' The invariants, with U retained rows, N original observations, weights w,
#' map g, retained arms a and original arms a0:
#'   U = length(w) = n_agd,  N = sum(w) = length(g) = length(a0),
#'   tabulate(g, U) = w,  a[g] = a0,  every w whole and at least one.
#' A map with the right length and range but the wrong histogram, or an arm
#' attribute that disagrees with the retained arms, is refused rather than
#' used. These checks cannot see a permutation that preserves the histogram
#' and the arm sequence; the native gate compares the restored values against
#' the uncollapsed model to close that gap.
#' @noRd
.tieagg_metadata <- function(stan_data) {
  state <- attr(stan_data, "tieagg_state", exact = TRUE)
  map <- attr(stan_data, "tieagg_map", exact = TRUE)
  original_arm <- attr(stan_data, "tieagg_original_arm", exact = TRUE)
  n_original <- attr(stan_data, "tieagg_n_original", exact = TRUE)
  w <- stan_data$agd_count
  if (is.null(w) || is.null(map) || is.null(original_arm) || is.null(n_original) ||
        is.null(state)) {
    stop("Tie-aggregation metadata are missing from `stan_data`: the compact ",
         "rows cannot be mapped back to the original observations.",
         call. = FALSE)
  }
  if (!identical(state, "compact")) {
    stop("`stan_data` is not in the compact tie-aggregation state (found `",
         format(state), "`).", call. = FALSE)
  }
  whole <- function(v, lower = 1) {
    is.numeric(v) && length(v) > 0L && !anyNA(v) && all(is.finite(v)) &&
      all(v == floor(v)) && all(v >= lower)
  }
  U <- stan_data$n_agd
  if (!whole(U) || length(U) != 1L || !whole(n_original) || length(n_original) != 1L) {
    stop("`stan_data$n_agd` and the original row count must be single whole ",
         "numbers of at least one.", call. = FALSE)
  }
  U <- as.integer(U)
  N <- as.integer(n_original)
  if (!whole(w) || length(w) != U) {
    stop("`stan_data$agd_count` must hold one whole multiplicity of at least ",
         "one per retained row (", U, " rows).", call. = FALSE)
  }
  if (sum(w) != N) {
    stop("The multiplicities sum to ", sum(w), " but the original row count is ",
         N, ".", call. = FALSE)
  }
  if (!whole(map) || length(map) != N || any(map > U)) {
    stop("`tieagg_map` must map each of the ", N, " original rows to a retained ",
         "row in 1..", U, ".", call. = FALSE)
  }
  if (!identical(as.integer(tabulate(as.integer(map), nbins = U)), as.integer(w))) {
    stop("The tie-aggregation map's histogram does not equal the multiplicities ",
         "the model was fitted with; the metadata do not describe these rows.",
         call. = FALSE)
  }
  retained_arm <- stan_data$agd_arm
  if (!whole(retained_arm) || length(retained_arm) != U) {
    stop("`stan_data$agd_arm` must hold one positive arm index per retained row.",
         call. = FALSE)
  }
  if (!whole(original_arm) || length(original_arm) != N ||
        !identical(as.integer(retained_arm[as.integer(map)]), as.integer(original_arm))) {
    stop("The original arm sequence disagrees with the retained arms indexed ",
         "by the tie-aggregation map.", call. = FALSE)
  }
  list(U = U, N = N, w = as.integer(w), map = as.integer(map),
       original_arm = as.integer(original_arm))
}

#' Expand a unique-row AgD log-likelihood matrix back to the original rows
#'
#' Positional expansion: column `k` of the compact matrix is repeated wherever
#' `tieagg_map` equals `k`. This is the arithmetic core; it validates the map
#' against the column count and nothing else. Diagnostics must go through
#' [.tieagg_restore_pointwise()], which checks the metadata against the fitted
#' multiplicities and names the result.
#'
#' @param log_lik_unique A `draws x n_unique` numeric matrix (one column per
#'   retained row), or a numeric vector for a single draw.
#' @param tieagg_map Integer vector mapping each original observation to its
#'   retained row.
#' @noRd
.expand_tieagg_loglik <- function(log_lik_unique, tieagg_map) {
  map <- tieagg_map
  if (!is.numeric(log_lik_unique)) {
    stop("`log_lik_unique` must be a numeric vector or matrix.", call. = FALSE)
  }
  if (is.null(dim(log_lik_unique))) {
    .check_tieagg_map(map, length(log_lik_unique))
    return(log_lik_unique[as.integer(map)])
  }
  if (!is.matrix(log_lik_unique)) {
    stop("`log_lik_unique` must be a numeric vector or matrix.", call. = FALSE)
  }
  .check_tieagg_map(map, ncol(log_lik_unique))
  log_lik_unique[, as.integer(map), drop = FALSE]
}

#' Validate a tie-aggregation column map against a unique-row count
#' @noRd
.check_tieagg_map <- function(map, n_unique) {
  if (!is.numeric(map) || !length(map) || anyNA(map) || any(!is.finite(map)) ||
        any(map != floor(map)) || any(map < 1L) || any(map > n_unique)) {
    stop(
      sprintf("`tieagg_map` must index the unique rows (1..%d); got values outside that range.",
              n_unique),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Restore the original-observation likelihood columns and arm sequence
#'
#' The one route from the compact representation to the expanded one. It
#' verifies the metadata against the fitted multiplicities
#' ([.tieagg_metadata()]), requires the compact matrix to carry exactly the
#' retained rows (named `log_lik_agd[1..U]`, each once, or unnamed and
#' positional), orders those columns numerically, expands by the original-row
#' map, names the result `log_lik_agd[1..N]`, and refuses finite-value
#' violations and a second expansion of an already expanded matrix.
#'
#' @param stan_data The compact survival Stan data with its metadata.
#' @param log_lik_unique A `draws x U` numeric matrix, or a length-U vector for
#'   one draw, of the unweighted per-retained-row `log_lik_agd` values.
#' @return A list with `log_lik_agd` (draws x N, or a length-N vector, state
#'   "expanded"), `agd_arm` (the original arm sequence, length N), and
#'   `n_original`.
#' @noRd
.tieagg_restore_pointwise <- function(stan_data, log_lik_unique) {
  meta <- .tieagg_metadata(stan_data)
  if (identical(attr(log_lik_unique, "tieagg_state", exact = TRUE), "expanded")) {
    stop("`log_lik_unique` is already in the expanded representation; ",
         "expanding it again would repeat the repetition.", call. = FALSE)
  }
  if (!is.numeric(log_lik_unique)) {
    stop("`log_lik_unique` must be a numeric vector or matrix.", call. = FALSE)
  }
  vector_form <- is.null(dim(log_lik_unique))
  x <- if (vector_form) matrix(log_lik_unique, nrow = 1L,
                               dimnames = list(NULL, names(log_lik_unique))) else log_lik_unique
  if (!is.matrix(x) || ncol(x) != meta$U || !nrow(x)) {
    stop("Expected the unweighted log-likelihood of exactly the ", meta$U,
         " retained rows (one column each); got ", ncol(x), " column(s).",
         call. = FALSE)
  }
  want <- paste0("log_lik_agd[", seq_len(meta$U), "]")
  have <- colnames(x)
  if (!is.null(have)) {
    if (anyDuplicated(have) || !setequal(have, want)) {
      stop("The compact log-likelihood columns must be `log_lik_agd[1]` to ",
           "`log_lik_agd[", meta$U, "]`, each present once.", call. = FALSE)
    }
    x <- x[, want, drop = FALSE]
  }
  if (anyNA(x) || any(!is.finite(x))) {
    stop("Pointwise diagnostics need finite log-likelihood values.",
         call. = FALSE)
  }
  out <- x[, meta$map, drop = FALSE]
  colnames(out) <- paste0("log_lik_agd[", seq_len(meta$N), "]")
  if (vector_form) out <- setNames(as.vector(out), colnames(out))
  attr(out, "tieagg_state") <- "expanded"
  list(log_lik_agd = out, agd_arm = meta$original_arm, n_original = meta$N)
}

#' A fit object in the expanded representation, for diagnostics
#'
#' Returns a copy of `fit` whose `draws` hold one `log_lik_agd` column per
#' original observation (canonical names, original order) and whose per-row
#' `stan_data` vectors (arm, status and times) are in the original sequence;
#' `agd_count`, `n_agd`, and every other field stay as fitted, so the package's
#' per-observation guard, completeness check, and arm-grouping route all see a
#' consistent expanded object. `fit$stan_data` and `fit$draws` themselves are
#' never modified; the view is a separate object built on request.
#'
#' A fit without `agd_count`, or with every multiplicity equal to one, is
#' returned unchanged when no row map or original row count says that rows
#' were merged: its rows are the original rows. When the metadata do say so,
#' the fit is refused, because its multiplicities have been lost; this includes
#' a fit with no row map whose original row count differs from its retained
#' rows. A fit whose draws are
#' already expanded (a view) is returned unchanged. So is a fit with
#' multiplicities above one and no row map: there is nothing to restore it
#' with, and `.assert_agd_loglik_per_observation()`, which every diagnostic
#' calls next, refuses it. A fit with a row map that disagrees with the fitted
#' multiplicities, or whose draws do not hold exactly the retained rows, is
#' refused here.
#' @noRd
.tieagg_diagnostic_view <- function(fit) {
  sd <- fit$stan_data
  if (.tieagg_rows_are_original(sd)) return(fit)
  if (is.null(attr(sd, "tieagg_map", exact = TRUE))) {
    # The original row count says rows were merged, but neither a row map nor
    # multiplicities above one survive: nothing restores the pointwise terms
    # and the per-observation guard would let the retained rows through.
    cnt <- sd$agd_count
    n_original <- attr(sd, "tieagg_n_original", exact = TRUE)
    n_cols <- if (is.null(colnames(fit$draws))) 0L else
      length(grep("^log_lik_agd\\[", colnames(fit$draws)))
    expanded <- identical(attr(fit$draws, "tieagg_state", exact = TRUE), "expanded") &&
      !is.null(n_original) && n_cols == as.integer(n_original)
    if (!expanded && (is.null(cnt) || isTRUE(all(cnt == 1L)))) {
      stop("The fit records that tied aggregate rows were merged, but its row ",
           "map and multiplicities (`stan_data$agd_count`) are missing, so the ",
           "pointwise log-likelihood cannot be restored to one value per ",
           "observation.", call. = FALSE)
    }
    return(fit)
  }
  draws <- fit$draws
  if (is.null(draws) || is.null(colnames(draws))) {
    stop("The fit has no named draws to expand.", call. = FALSE)
  }
  if (identical(attr(draws, "tieagg_state", exact = TRUE), "expanded")) {
    return(fit)
  }
  agd_cols <- grep("^log_lik_agd\\[", colnames(draws), value = TRUE)
  if (!length(agd_cols)) {
    stop("The fit has no `log_lik_agd` columns to expand.", call. = FALSE)
  }
  restored <- .tieagg_restore_pointwise(sd, as.matrix(draws[, agd_cols, drop = FALSE]))
  kept <- draws[, setdiff(colnames(draws), agd_cols), drop = FALSE]
  expanded <- cbind(kept, as.data.frame(restored$log_lik_agd, check.names = FALSE))
  attr(expanded, "tieagg_state") <- "expanded"
  view <- fit
  view$draws <- expanded
  view$stan_data <- .tieagg_expand_rows(sd)
  view
}

#' Whether the fitted comparator rows are the original pseudo-individuals
#'
#' A row map or original row count that covers more rows than were fitted
#' proves that rows were merged, whatever `agd_count` says, so such a fit is
#' never treated as original: a missing or overwritten `agd_count` then fails
#' the metadata checks instead of letting the diagnostics score the retained
#' rows as if they were every observation.
#' @noRd
.tieagg_rows_are_original <- function(stan_data) {
  n_fit <- length(stan_data$agd_arm)
  map <- attr(stan_data, "tieagg_map", exact = TRUE)
  n_original <- attr(stan_data, "tieagg_n_original", exact = TRUE)
  merged <- (!is.null(map) && length(map) != n_fit) ||
    (!is.null(n_original) && !identical(as.integer(n_original), n_fit))
  if (merged) return(FALSE)
  cnt <- stan_data$agd_count
  is.null(cnt) || isTRUE(all(cnt == 1L))
}

#' The per-row comparator vectors in the original observation order
#'
#' Checks the metadata against the fitted multiplicities and repeats each
#' retained row's arm, status and times wherever the map points at it. The
#' basis matrices, `agd_count` and `n_agd` stay as fitted.
#' @noRd
.tieagg_expand_rows <- function(stan_data) {
  if (.tieagg_rows_are_original(stan_data) ||
        identical(attr(stan_data, "tieagg_state", exact = TRUE), "expanded")) {
    return(stan_data)
  }
  meta <- .tieagg_metadata(stan_data)
  fields <- c("agd_time", "agd_start_time", "agd_delay_time", "agd_status",
              "agd_arm")
  for (f in intersect(fields, names(stan_data))) {
    stan_data[[f]] <- stan_data[[f]][meta$map]
  }
  attr(stan_data, "tieagg_state") <- "expanded"
  stan_data
}
