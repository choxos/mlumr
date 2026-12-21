# A case's data with the prior families the builders' other cases do not use:
# flat (code 5) on every intercept, treatment difference and slope, and
# `positive`, the log-normal (3) or the Student t on the log (4), on every
# scale, shape, dispersion, gap and between-study SD. The locations and scales
# stay the case's, which for a positive parameter are then those of its log.
with_prior_families <- function(d, positive) {
  codes <- c(intercept = 5L, trt = 5L, slope = 5L, het = positive,
             sigma = positive, aux = positive, aux2 = positive,
             sigma_smooth = positive, aux_reg_smooth = positive)
  names(codes) <- paste0("prior_", names(codes), "_dist")
  for (f in intersect(names(codes), names(d))) d[[f]][] <- codes[[f]]
  d
}
