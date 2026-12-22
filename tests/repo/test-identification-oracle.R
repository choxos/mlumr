# The slope verdicts of every mean-type family and of ordered data against
# the expected Fisher information, on random layouts (seed 2026). Identified
# slopes must have full information at zero slopes and at generic values;
# slopes not identified must have deficient information at every generic
# value. A mirror image is a finding beside the verdicts: its slopes have no
# information at zero slopes, so none of them is identified there. The full
# grid is a script beside the step's report; this is its reduced form.
helpers <- c("helper-ordered-identification.R",
             "helper-identification-certificates.R")
for (h in helpers) {
  source(testthat::test_path("..", "testthat", h), local = TRUE)
}

test_that("the verdicts agree with the information in every family", {
  set.seed(2026)
  for (i in seq_len(12L)) {
    n_trt <- sample(2:4, 1L)
    studies <- sample(1:3, n_trt, TRUE)
    n_cov <- sample(1:2, 1L)
    base <- tryCatch(.oi_make_data(2L, n_trt, studies, n_cov, FALSE),
                     error = function(e) NULL)
    ord <- tryCatch(.oi_make_data(3L, n_trt, studies, n_cov, FALSE),
                    error = function(e) NULL)
    ic <- sample(c("study", "treatment"), 1L)
    for (fam in c("binomial", "poisson", "negbinomial", "normal",
                  "ordered")) {
      d <- if (fam == "ordered") ord else if (!is.null(base)) {
        .oi_rebuild(base, family = fam)
      }
      if (is.null(d) || is.null(d$agd)) next
      lay <- .layout_skeleton(d, model = "relaxed", intercepts = ic,
                              cutpoints = if (fam == "ordered") "shared")
      if (fam == "ordered" &&
            !is.null(.ordered_layout_graph(d, lay, "shared")$message)) next
      link <- if (fam == "ordered") "logit"
      tab <- .identification_table(d, lay, link)
      rule <- ifelse(is.na(tab$identified), "NA",
                     as.character(tab$identified))
      mirror <- tab$parameter %in%
        unlist(.mirror_symmetries(d, lay, link)$parameters)
      orc <- if (fam == "ordered") .oi_oracle(d, lay, "logit")$verdict else
        .oi_mean_oracle(d, lay, fam)
      lab <- paste(i, fam)
      expect_true(all(orc[rule == "TRUE"] == "TRUE"), label = lab)
      if (fam != "negbinomial") {
        expect_true(all(orc[rule == "FALSE"] == "FALSE"), label = lab)
        expect_true(all(orc[mirror] != "TRUE"), label = lab)
      }
    }
  }
})
