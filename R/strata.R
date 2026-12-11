# Aggregate rows given as strata ----------------------------------------------

#' The Stan fields of strata
#'
#' `data$integration_counts`, when present, holds one row per aggregate row
#' in the order of `data$integration_points`: the whole counts of a
#' stratified row's patients at its integration points (0 on padding), or
#' `NA` on a row without strata. Without it no row has strata, and the
#' programs keep their unweighted expressions (`weighted = 0`).
#' @noRd
.strata_stan_fields <- function(data) {
  counts <- data$integration_counts
  n_int <- data$n_int
  if (is.null(counts)) {
    return(list(weighted = 0L, stratified = array(integer(0)),
                c_int = matrix(integer(0), nrow = 0L, ncol = n_int)))
  }
  stratified <- !is.na(counts[, 1L])
  counts[!stratified, ] <- 0L
  storage.mode(counts) <- "integer"
  list(weighted = 1L, stratified = array(as.integer(stratified)),
       c_int = unname(counts))
}
