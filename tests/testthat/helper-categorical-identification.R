# Ordered data with a declared categorical group `g` of three levels
# (`reference`, `g2`, `g3`, entered as the indicators `g2` and `g3`) and a
# normal covariate x: patients of A (S1) and B (S2) holding every level,
# and one complete row of C (S3) whose shares of `g2` and `g3` are given.
.cg_data <- function(g2, g3, ordered = TRUE, seed = 2026) {
  cats <- c("k1", "k2", "k3", "k4")
  set.seed(seed)
  patients <- function(trt, study, n, p) {
    lev <- sample(c("reference", "g2", "g3"), n, TRUE, p)
    data.frame(trt = trt, study = study, x = stats::rnorm(n),
               g2 = as.integer(lev == "g2"), g3 = as.integer(lev == "g3"),
               y = sample(cats, n, TRUE))
  }
  ipd <- rbind(patients("A", "S1", 60, c(0.4, 0.3, 0.3)),
               patients("B", "S2", 50, c(0.5, 0.3, 0.2)))
  agd <- data.frame(trt = "C", study = "S3", x_mean = 0.2, x_sd = 1,
                    g2_mean = g2, g3_mean = g3, c1 = 20, c2 = 15, c3 = 11,
                    c4 = 9)
  covs <- c("x", "g2", "g3")
  suppressMessages(suppressWarnings(add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", covs, family = "ordered", study = "study",
              categories = cats),
      set_agd(agd, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
              categories = cats, cov_means = paste0(covs, "_mean"),
              cov_sds = c("x_sd", NA, NA), study = "study")
    ),
    n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered)
  )))
}

# C's verdicts by covariate, and the layout.
.cg_c <- function(dat) {
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                          cutpoints = "shared")
  tab <- .identification_table(dat, lay, "logit")
  c_rows <- tab$label %in% "C"
  list(identified = stats::setNames(tab$identified[c_rows],
                                    tab$covariate[c_rows]),
       table = tab, layout = lay)
}
