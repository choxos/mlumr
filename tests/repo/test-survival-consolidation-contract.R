# Source contract of the survival programs. Two survival programs fit every
# survival model: mlumr_survival.stan (the nine parametric distributions)
# and mlumr_survival_mspline.stan (the M-spline and piecewise exponential
# baselines). The four two-treatment programs they replaced are kept only as
# frozen copies in tests/parity/survival-consolidation-baseline-f3a3942/,
# the record the consolidation gate compares the two programs with, beside
# the pre-reuse copies in tests/parity/survival-baseline-6a366a0/.
#
# * Both frozen directories match their MANIFEST.txt hashes.
# * The frozen programs are not package programs, and the include only they
#   read is not installed.
# * Every function of the frozen survival_functions.stan and
#   survival_mspline_functions.stan is in production token for token
#   (comments and whitespace aside), except those the incomplete gamma
#   functions for shapes above 500 changed, which are named below and must
#   differ. New functions are allowed. The other frozen includes that
#   production still has are the frozen files, line for line, except the
#   prior densities and codes, which have since gained families.
# * mlumr_survival.stan and mlumr_survival_mspline.stan read the layout
#   through the shared includes and declare none of their fields themselves.
#
# Pure R, no Stan compilation. Missing inputs fail rather than skip.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.frozen <- file.path(.root, "tests", "parity",
                     "survival-consolidation-baseline-f3a3942")
.reuse_baseline <- file.path(.root, "tests", "parity",
                             "survival-baseline-6a366a0")
.production <- file.path(.root, "inst", "stan")

.programs <- c("mlumr_survival_spfa", "mlumr_survival_relaxed",
               "mlumr_survival_mspline_spfa", "mlumr_survival_mspline_relaxed")
# Read by the frozen programs alone; it left inst/stan with them.
.retired_includes <- "priors_hyperparameters.stan"
# Their production copies have more prior families, so they are not compared;
# the parity gates hold the densities to R's.
.extended_includes <- c("priors_functions.stan",
                        "survival_aux_hyperparameters.stan")
# Compared function by function; the other frozen includes line by line.
.function_includes <- c("survival_functions.stan",
                        "survival_mspline_functions.stan")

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

.git_blob <- function(path) {
  system2("git", c("hash-object", shQuote(path)), stdout = TRUE)
}

test_that("the frozen survival programs match their manifests", {
  expect_true(nzchar(Sys.which("git")), info = "git is required for blob hashes")
  pins <- c("f3a394288ef3a49e0ed47733d4914989a7660f40",
            "6a366a045b597b6659917badf600e50afedff41a")
  dirs <- c(.frozen, .reuse_baseline)
  for (k in seq_along(dirs)) {
    m <- read.table(file.path(dirs[[k]], "MANIFEST.txt"),
                    col.names = c("sha", "path"), stringsAsFactors = FALSE)
    expect_identical(m$path[1L], pins[[k]])
    m <- m[-1L, ]
    # One entry per frozen file: a duplicated entry would leave a file unhashed.
    expect_identical(sort(m$path),
                     sort(setdiff(list.files(dirs[[k]], recursive = TRUE),
                                  "MANIFEST.txt")))
    for (i in seq_len(nrow(m))) {
      expect_identical(.git_blob(file.path(dirs[[k]], m$path[i])), m$sha[i],
                       info = m$path[i])
    }
  }
})

test_that("the frozen survival programs are not package programs", {
  for (stem in .programs) {
    expect_true(file.exists(file.path(.frozen, paste0(stem, ".stan"))),
                info = stem)
    expect_false(file.exists(file.path(.production, paste0(stem, ".stan"))),
                 info = stem)
    expect_false(file.exists(file.path(.root, "src",
                                       paste0("stanExports_", stem, ".h"))),
                 info = stem)
  }
  registered <- readLines(file.path(.root, "R", "stanmodels.R"))
  expect_false(any(grepl(paste(.programs, collapse = "|"), registered)))
  for (inc in .retired_includes) {
    expect_true(file.exists(file.path(.frozen, "include", inc)), info = inc)
    expect_false(file.exists(file.path(.production, "include", inc)),
                 info = inc)
  }
})

test_that("the other frozen includes are the production files", {
  includes <- list.files(file.path(.frozen, "include"), pattern = "[.]stan$")
  expect_length(includes, 5L)
  for (inc in setdiff(includes, c(.function_includes, .retired_includes,
                                  .extended_includes))) {
    expect_identical(readLines(file.path(.production, "include", inc)),
                     readLines(file.path(.frozen, "include", inc)), info = inc)
  }
})

test_that("the frozen survival functions are in production unchanged", {
  counts <- c(survival_functions.stan = 37L,
              survival_mspline_functions.stan = 6L)
  named <- character(0)
  for (inc in .function_includes) {
    frozen <- .stan_functions(file.path(.frozen, "include", inc))
    production <- .stan_functions(file.path(.production, "include", inc))
    expect_identical(length(frozen), counts[[inc]], info = inc)
    for (signature in names(frozen)) {
      name <- .function_name(signature)
      named <- c(named, name)
      expect_true(signature %in% names(production), info = signature)
      if (name %in% .changed_by_large_shapes) {
        expect_false(identical(production[[signature]], frozen[[signature]]),
                     info = paste(name, "is named as changed"))
      } else {
        expect_identical(production[[signature]], frozen[[signature]],
                         info = paste(inc, name))
      }
    }
  }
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
