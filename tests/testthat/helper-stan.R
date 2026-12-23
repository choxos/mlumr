# Resolve a file under inst/stan whether the package is installed or loaded
# from source. `system.file()` returns "" in the second case unless pkgload has
# shimmed it, and `readLines("")` aborts rather than reporting what is wrong.
#
# The file is never optional. Skipping on a missing Stan source would hide
# exactly the packaging defect these checks exist to catch, so callers assert
# `file.exists()` and let a genuine absence fail.
stan_source_path <- function(...) {
  path <- system.file("stan", ..., package = "mlumr")
  if (!nzchar(path) || !file.exists(path)) {
    path <- testthat::test_path("..", "..", "inst", "stan", ...)
  }
  path
}

# Has a sampled fit converged? A chain that did not move gives no R-hat or
# effective sample size, so every sampled parameter must have both. The other
# variables may be constant, and are judged where they have them.
# `.sampled_stems` are the names in the `parameters` blocks of the programs,
# with the intercepts as fits report them.
.sampled_stems <- c("mu", "mu_index", "mu_comparator", "mu_0", "d_trt", "tau",
                    "z_mu", "beta_tilde", "sigma", "inv_sqrt_phi", "cut_gap",
                    "aux_raw", "aux2_raw", "beta_aux", "beta_aux2",
                    "u_lscoef", "sigma_smooth", "u_beta_aux",
                    "sigma_beta_aux")
.convergence_problems <- function(fit, max_rhat, min_ess) {
  s <- fit$summary
  sampled <- sub("\\[.*", "", s$variable) %in% .sampled_stems
  if (!any(sampled)) return("no sampled parameter in the summary")
  without <- sampled & !(is.finite(s$Rhat) & is.finite(s$n_eff))
  high <- which(s$Rhat >= max_rhat)
  low <- which(s$n_eff <= min_ess)
  c(sprintf("%s: no diagnostics", s$variable[without]),
    sprintf("%s: Rhat %.3f", s$variable[high], s$Rhat[high]),
    sprintf("%s: ESS %.1f", s$variable[low], s$n_eff[low]))
}
expect_converged <- function(fit, max_rhat = 1.05, min_ess = 50) {
  expect_identical(.convergence_problems(fit, max_rhat, min_ess),
                   character(0))
}
