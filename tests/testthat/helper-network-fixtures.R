# Combined data of the second shape for the layout, identification and
# integration tests: three treatments in four studies. Every value is a fixed
# sequence, so no random numbers are drawn.
#
#   S1  patient-level  A  30 patients
#   S2  patient-level  B  20 patients
#   S3  aggregate      C  three subgroup rows (`c_rows` changes the number)
#   S4  aggregate      B  one row
#
# Labels are not in alphabetical order of study, so any sorting shows.

.net_ipd <- function(trt, study, n, shift = 0) {
  i <- seq_len(n)
  df <- data.frame(
    trt = trt,
    study = study,
    y = rep(c(0, 1, 1, 0, 1), length.out = n),
    x1 = round(shift + sin(1.7 * i) * 1.2, 2),
    x2 = rep(c(0, 1, 1, 0, 0, 1, 0), length.out = n),
    stringsAsFactors = FALSE
  )
  set_ipd(df, "trt", "y", c("x1", "x2"), study = "study")
}

.net_agd_frame <- function(trt, study, x1_mean, x2_mean, n = 60, r = 20) {
  data.frame(trt = trt, study = study, n = n, r = r, x1_mean = x1_mean,
             x1_sd = 1, x2_mean = x2_mean, stringsAsFactors = FALSE)
}

.net_agd <- function(df) {
  set_agd(df, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          study = "study")
}

.net_c_rows <- function(c_rows) {
  x1 <- c(-0.6, 0.4, 0.9)[seq_len(c_rows)]
  x2 <- c(0.2, 0.7, 0.4)[seq_len(c_rows)]
  .net_agd_frame("C", "S3", x1, x2, n = 40)
}

.net_data <- function(c_rows = 3L) {
  combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_c_rows(c_rows)),
               .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)))
  )
}

.net_distr <- function() {
  list(x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
       x2 = distr(qbern, prob = x2_mean))
}

# Integration points, quietly.
.net_integrate <- function(dat, ..., n_int = 64L) {
  do.call(add_integration,
          c(list(dat, n_int = n_int, verbose = FALSE), list(...)))
}

# The fields of a two-treatment layout that the QR step reads, for Stan data
# built by hand: every patient has intercept 1, every aggregate row
# intercept 2; one slope group under SPFA, one per treatment when relaxed.
.classic_qr_layout <- function(sd, model = "spfa") {
  n_cov <- ncol(as.matrix(sd$X_ipd))
  n_slope <- if (identical(model, "relaxed")) 2L else 1L
  list(n_mu = 2L, n_cov = n_cov, n_slope_par = n_slope * n_cov,
       slope_of_mu = c(1L, n_slope),
       slope_map = matrix(seq_len(n_slope * n_cov), n_slope, n_cov,
                          byrow = TRUE),
       mu_ipd = rep(1L, nrow(as.matrix(sd$X_ipd))),
       mu_agd = rep(2L, dim(sd$X_int)[1]), hierarchical = FALSE)
}

# Two-treatment data of the classic shape with the same covariates.
.net_classic <- function() {
  combine_data(.net_ipd("A", "S1", 30),
               .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30)))
}
