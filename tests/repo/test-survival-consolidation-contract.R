# Source contract while the survival programs are consolidated: the four
# two-treatment programs in inst/stan, and the includes they read, are the
# frozen copies in tests/parity/survival-consolidation-baseline-f3a3942/,
# which the consolidation gate compares the new programs with.
#
# * The four programs and every include but survival_functions.stan are the
#   frozen files, line for line.
# * Every function of the frozen survival_functions.stan is in production
#   token for token (comments and whitespace aside), except those the
#   incomplete gamma functions for shapes above 500 changed, which are named
#   below and must differ. New functions are allowed.
# * mlumr_survival.stan and mlumr_survival_mspline.stan read the layout
#   through the shared includes and declare none of their fields themselves.
#
# Pure R, no Stan compilation. Missing inputs fail rather than skip.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.frozen <- file.path(.root, "tests", "parity",
                     "survival-consolidation-baseline-f3a3942")
.production <- file.path(.root, "inst", "stan")

.programs <- c("mlumr_survival_spfa", "mlumr_survival_relaxed",
               "mlumr_survival_mspline_spfa", "mlumr_survival_mspline_relaxed")

# The functions of the frozen include the large shape route changed: each
# now sends a gamma shape or a generalized gamma second shape above 500 to
# the new functions, and the interval increment moves its continued
# fraction threshold to 1.2 k there.
.changed_by_large_shapes <- c(
  "log_gamma_cdf_from_log_x", "log_gamma_surv_from_log_x", "log_surv_scalar",
  "log_haz_full", "log_density_offset", "log_cdf_scalar",
  "log_surv_increment", "surv_increment_is_analytic"
)

.code <- function(path) {
  x <- paste(readLines(path, warn = FALSE), collapse = "\n")
  x <- gsub("/\\*.*?\\*/", " ", x, perl = TRUE)
  gsub("//[^\n]*", " ", x, perl = TRUE)
}
.tokens <- function(x) {
  x <- gsub("\\s+", " ", x, perl = TRUE)
  x <- gsub(" ?([][(){},;=*+/<>!?:&|-]) ?", "\\1", x, perl = TRUE)
  trimws(x)
}

# Every function definition of a Stan functions include, named by its
# signature: the text from the return type to the brace that closes it.
.stan_functions <- function(path) {
  code <- .code(path)
  head <- gregexpr(
    "(?m)^(real|int|vector|row_vector|matrix|void|array\\[[^]]*\\] *[a-z_]+)[ \n]+[A-Za-z_][A-Za-z0-9_]* *\\(",
    code, perl = TRUE
  )[[1L]]
  expect_true(head[[1L]] > 0, info = path)
  chars <- strsplit(code, "")[[1L]]
  out <- list()
  for (start in head) {
    open <- start + regexpr("{", substring(code, start), fixed = TRUE) - 1L
    depth <- 0L
    for (i in open:length(chars)) {
      if (chars[[i]] == "{") depth <- depth + 1L
      if (chars[[i]] == "}") {
        depth <- depth - 1L
        if (depth == 0L) break
      }
    }
    signature <- .tokens(substr(code, start, open - 1L))
    out[[signature]] <- .tokens(substr(code, start, i))
  }
  out
}
.function_name <- function(signature) {
  sub("^.*?([A-Za-z_][A-Za-z0-9_]*)\\(.*$", "\\1", signature, perl = TRUE)
}

test_that("the two-treatment survival programs and their includes are frozen", {
  for (stem in .programs) {
    file <- paste0(stem, ".stan")
    expect_identical(readLines(file.path(.production, file)),
                     readLines(file.path(.frozen, file)), info = file)
  }
  includes <- list.files(file.path(.frozen, "include"), pattern = "[.]stan$")
  expect_length(includes, 5L)
  for (inc in setdiff(includes, "survival_functions.stan")) {
    expect_identical(readLines(file.path(.production, "include", inc)),
                     readLines(file.path(.frozen, "include", inc)), info = inc)
  }
})

test_that("survival_functions.stan changes only the large shape route", {
  frozen <- .stan_functions(file.path(.frozen, "include",
                                      "survival_functions.stan"))
  production <- .stan_functions(file.path(.production, "include",
                                          "survival_functions.stan"))
  expect_identical(length(frozen), 37L)
  for (signature in names(frozen)) {
    name <- .function_name(signature)
    expect_true(signature %in% names(production), info = signature)
    if (name %in% .changed_by_large_shapes) {
      expect_false(identical(production[[signature]], frozen[[signature]]),
                   info = paste(name, "is named as changed"))
    } else {
      expect_identical(production[[signature]], frozen[[signature]],
                       info = name)
    }
  }
  named <- vapply(names(frozen), .function_name, character(1))
  expect_true(all(.changed_by_large_shapes %in% named))
})

test_that("the layout survival programs read the layout from the shared includes", {
  shared <- c("layout_data", "layout_transformed_data", "layout_functions",
              "estimand_data", "survival_shape_data",
              "survival_population_data", "survival_functions",
              "priors_functions")
  includes <- list(
    mlumr_survival = c(shared, "survival_shape_functions"),
    mlumr_survival_mspline = c(shared, "survival_mspline_functions")
  )
  for (stem in names(includes)) {
    code <- readLines(file.path(.production, paste0(stem, ".stan")))
    for (inc in includes[[stem]]) {
      expect_identical(sum(code == paste0("#include include/", inc, ".stan")),
                       1L, info = paste(stem, inc))
    }
  }
  # No field of those includes is declared in the program itself.
  declared <- function(file) {
    text <- .code(file.path(.production, "include", file))
    m <- regmatches(text, gregexpr("[A-Za-z_][A-Za-z0-9_]*(?= *;)", text,
                                   perl = TRUE))[[1L]]
    unique(m)
  }
  fields <- unlist(lapply(c("layout_data.stan", "estimand_data.stan",
                            "survival_shape_data.stan"), declared))
  expect_true(all(c("n_mu", "slope_map", "n_pop", "effect_mu",
                    "aux_group_of_mu") %in% fields))
  for (stem in names(includes)) {
    own <- .tokens(.code(file.path(.production, paste0(stem, ".stan"))))
    for (f in fields) {
      expect_false(grepl(paste0("\\][ ]?", f, ";|\\b(int|real)(<[^>]*>)? ?", f,
                                ";"), own, perl = TRUE),
                   info = paste(stem, f))
    }
  }
})
