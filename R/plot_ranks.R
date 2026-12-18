#' Plot posterior ranks, SUCRA and rank probabilities
#'
#' `plot()` of a [posterior_ranks()] summary draws the posterior mean rank,
#' or SUCRA, of each treatment with an interval from the first to the last
#' quantile column of the summary (with one quantile column the interval is
#' that one value). `plot()` of a [posterior_rank_probs()] result is a
#' rankogram: the probability of each rank, as bars, one panel per treatment;
#' cumulative probabilities (`cumulative = TRUE`) are drawn as a line with
#' points, rising to one at the last rank. The panels are split by target
#' population, with a strip that names it also for one population, and for
#' a survival fit the caption names what was ranked: the survival at its
#' fitted time, or the RMST to its horizon. The mlumr analogues of
#' `plot(multinma::posterior_ranks())` and
#' `plot(multinma::posterior_rank_probs())`.
#'
#' @param x A `posterior_ranks()` summary (`summary = TRUE`) or a
#'   `posterior_rank_probs()` result.
#' @param quantity `"rank"` (default) or `"sucra"`.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @seealso [posterior_ranks()]
#' @examples
#' \dontrun{
#' ranks <- posterior_ranks(fit, lower_better = FALSE, population = "S1")
#' plot(ranks)
#' plot(ranks, quantity = "sucra")
#' plot(posterior_rank_probs(fit, lower_better = FALSE, population = "S1"))
#' }
#' @export
plot.mlumr_ranks <- function(x, quantity = c("rank", "sucra"), ...) {
  quantity <- .validate_choice(quantity, c("rank", "sucra"), "quantity")
  df <- as.data.frame(x)
  if (!all(c("quantity", "treatment", "population", "mean") %in% names(df))) {
    stop("This is not a summary of posterior_ranks(): the draws of ",
         "summary = FALSE are not plotted. Plot posterior_ranks() with ",
         "summary = TRUE.", call. = FALSE)
  }
  qn <- grep("^q[0-9.]+$", names(df), value = TRUE)
  if (!length(qn)) {
    stop("The result holds no quantile columns, so there is no interval to ",
         "draw. Call posterior_ranks() with the `probs` to show.",
         call. = FALSE)
  }
  num <- as.numeric(sub("^q", "", qn))
  ci <- list(lo = qn[which.min(num)], hi = qn[which.max(num)])
  df <- df[df$quantity == quantity, , drop = FALSE]
  df$.lo <- df[[ci$lo]]
  df$.hi <- df[[ci$hi]]
  k <- length(unique(df$treatment))
  # The first treatment at the top.
  df$treatment <- factor(df$treatment, levels = rev(unique(df$treatment)))
  df$population <- factor(df$population, levels = unique(df$population))
  interval <- if (ci$lo == ci$hi) {
    sprintf("mean and %s", ci$lo)
  } else {
    sprintf("mean and %s", .ci_label(ci))
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$mean, y = .data$treatment)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$.lo, xmax = .data$.hi),
                           orientation = "y", width = 0.16,
                           color = "#3B6B9A") +
    ggplot2::geom_point(size = 2.6, color = "#3B6B9A") +
    ggplot2::labs(
      x = sprintf("%s (%s)", if (quantity == "rank") "Rank" else "SUCRA",
                  interval),
      y = NULL, caption = .rank_caption(x)
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  p <- p + if (quantity == "rank") {
    ggplot2::scale_x_continuous(breaks = seq_len(k))
  } else {
    ggplot2::scale_x_continuous(limits = c(0, 1))
  }
  # The population strip is kept for one target too: it names the target.
  p + ggplot2::facet_wrap(~ .data$population)
}

#' @rdname plot.mlumr_ranks
#' @export
plot.mlumr_rank_probs <- function(x, ...) {
  df <- as.data.frame(x)
  cols <- grep("^p_rank\\[[0-9]+\\]$", names(df), value = TRUE)
  if (!length(cols) || !all(c("treatment", "population") %in% names(df))) {
    stop("The result holds no rank probabilities to plot; plot the result ",
         "of posterior_rank_probs().", call. = FALSE)
  }
  k <- length(cols)
  long <- data.frame(
    treatment = factor(rep(df$treatment, k), levels = unique(df$treatment)),
    population = factor(rep(df$population, k),
                        levels = unique(df$population)),
    rank = rep(as.integer(sub("^p_rank\\[([0-9]+)\\]$", "\\1", cols)),
               each = nrow(df)),
    probability = unlist(df[cols], use.names = FALSE)
  )
  cumulative <- isTRUE(attr(x, "cumulative"))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$rank,
                                          y = .data$probability))
  p <- p + if (cumulative) {
    list(ggplot2::geom_line(color = "#3B6B9A"),
         ggplot2::geom_point(size = 1.8, color = "#3B6B9A"))
  } else {
    ggplot2::geom_col(fill = "#3B6B9A", width = 0.7)
  }
  p <- p +
    ggplot2::scale_x_continuous(breaks = seq_len(k)) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Rank",
      y = if (cumulative) "Probability of this rank or better" else
        "Probability of rank",
      caption = .rank_caption(x)
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  # The population strip is kept for one target too: it names the target.
  p + ggplot2::facet_grid(population ~ treatment)
}

#' Caption of a rank plot: what was ranked, and which end rank 1 is
#'
#' A survival rank is read at a time or to a horizon, which the result
#' records in its `reading` attribute; the caption names it.
#' @noRd
.rank_caption <- function(x) {
  reading <- attr(x, "reading")
  direction <- .rank_direction(x)
  if (is.null(reading)) return(direction)
  paste0("Ranked on ", reading, ". ", direction)
}

#' Caption stating which end rank 1 is
#' @noRd
.rank_direction <- function(x) {
  lower <- attr(x, "lower_better")
  if (is.null(lower)) return(NULL)
  sprintf("Rank 1 is the %s value in each draw.",
          if (isTRUE(lower)) "lowest" else "highest")
}
