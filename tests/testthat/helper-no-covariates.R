# Data with no covariates, simulated under one intercept per treatment (seed
# 2026). `shape`:
#   "two"      patients on A and one aggregate row (or curve) of B
#   "patients" patients on A in S1; aggregate B in S2 and S3, C in S4
#   "rows"     aggregate arms alone: A in S1, B in S2 and S3, C in S4
# The number of patients differs between the arms.
.nocov_mu <- c(A = -0.3, B = 0.4, C = 0.1)
.nocov_families <- c("binomial", "normal", "poisson", "negbinomial",
                     "ordered", "survival")

.nocov_data <- function(family, shape = c("two", "patients", "rows"),
                        seed = 2026) {
  shape <- match.arg(shape)
  withr::local_seed(seed)
  trt <- c("A", "B", "B", "C")
  n <- c(200L, 150L, 250L, 180L)
  if (shape == "two") trt <- trt[1:2]
  cats <- c("low", "mid", "high")
  sources <- lapply(seq_along(trt), function(s) {
    n <- n[[s]]
    mu <- .nocov_mu[[trt[[s]]]]
    E <- stats::runif(n, 0.5, 2)
    d <- data.frame(trt = trt[[s]], study = paste0("S", s), E = E)
    d$y <- switch(
      family,
      binomial = stats::rbinom(n, 1L, stats::plogis(mu)),
      normal = stats::rnorm(n, mu, 1),
      poisson = stats::rpois(n, E * exp(mu)),
      negbinomial = stats::rnbinom(n, mu = E * exp(mu), size = 2),
      ordered = cats[1L + findInterval(stats::rlogis(n, mu), c(0, 1))],
      survival = 0
    )
    if (family == "survival") {
      event <- (stats::rexp(n) / exp(mu))^(1 / 1.2)
      cens <- stats::rexp(n, 0.1)
      d$time <- pmin(event, cens)
      d$status <- as.integer(event <= cens)
    }
    if (s == 1L && shape != "rows") {
      return(switch(
        family,
        survival = set_ipd(d, "trt", family = family, study = "study",
                           time = "time", status = "status"),
        ordered = set_ipd(d, "trt", "y", family = family, study = "study",
                          categories = cats),
        poisson = ,
        negbinomial = set_ipd(d, "trt", "y", family = family,
                              study = "study", exposure = "E"),
        set_ipd(d, "trt", "y", family = family, study = "study")
      ))
    }
    if (family == "survival") {
      return(set_agd_surv(d, "trt", study = "study", time = "time",
                          status = "status"))
    }
    row <- data.frame(trt = trt[[s]], study = paste0("S", s), n = n)
    if (family == "ordered") {
      for (k in cats) row[[k]] <- sum(d$y == k)
      return(set_agd(row, "trt", family = family, study = "study",
                     outcome_r = cats, categories = cats))
    }
    row$r <- sum(d$y)
    row$E <- sum(E)
    row$m <- mean(d$y)
    row$se <- stats::sd(d$y) / sqrt(n)
    switch(
      family,
      binomial = set_agd(row, "trt", family = family, study = "study",
                         outcome_n = "n", outcome_r = "r"),
      normal = set_agd(row, "trt", family = family, study = "study",
                       outcome_n = "n", outcome_mean = "m",
                       outcome_se = "se"),
      set_agd(row, "trt", family = family, study = "study", outcome_n = "n",
              outcome_r = "r", outcome_E = "E")
    )
  })
  is_ipd <- vapply(sources, inherits, NA, "mlumr_ipd")
  suppressMessages(combine_data(
    ipd = if (any(is_ipd)) sources[is_ipd][[1L]],
    agd = if (shape == "two") sources[[2L]] else sources[!is_ipd]
  ))
}

# mlumr() with no covariates; `...` overrides the short settings.
.nocov_fit <- function(data, ...) {
  args <- list(data = data, chains = 1, iter = 2, warmup = 1, seed = 2026,
               refresh = 0, verbose = FALSE)
  if (identical(data$family, "survival")) args$distribution <- "weibull"
  args[...names()] <- list(...)
  suppressMessages(do.call(mlumr, args))
}
