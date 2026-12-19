# A multiple precision reference for the exact arithmetic of the
# identification verdicts (Rmpfr, 2,048 bits), written from the
# definitions: the exact sum of products of doubles, and a determinant by
# Leibniz's formula. Source this file; it defines functions only.
if (!requireNamespace("Rmpfr", quietly = TRUE)) {
  stop("The exact arithmetic reference needs the Rmpfr package.")
}
ref_mp <- function(x) Rmpfr::mpfr(x, precBits = 2048L)
ref_sum_of_products_is_zero <- function(a, b) {
  as.logical(sum(ref_mp(a) * ref_mp(b)) == 0)
}
ref_det <- function(m) {
  n <- nrow(m)
  idx <- function(k) {
    if (k == 1L) return(matrix(1L, 1L, 1L))
    sub <- idx(k - 1L)
    do.call(rbind, lapply(seq_len(k), function(j) {
      cbind(j, matrix(setdiff(seq_len(k), j)[sub], nrow(sub)))
    }))
  }
  sgn <- function(p) {
    s <- 1
    for (i in seq_along(p)) for (j in seq_along(p)) {
      if (i < j && p[[i]] > p[[j]]) s <- -s
    }
    s
  }
  perms <- idx(n)
  out <- ref_mp(0)
  for (r in seq_len(nrow(perms))) {
    prod <- ref_mp(sgn(perms[r, ]))
    for (k in seq_len(n)) prod <- prod * ref_mp(m[k, perms[r, k]])
    out <- out + prod
  }
  out
}
ref_is_zero <- function(x) as.logical(x == 0)
ref_equal <- function(expansion, value) {
  as.logical(sum(ref_mp(expansion)) == value)
}
