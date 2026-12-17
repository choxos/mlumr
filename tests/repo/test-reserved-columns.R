# Every column name beginning with a dot that the package writes into a data
# frame is reserved for covariates (`.reserved_columns`), unless the frame
# holds no covariate the package reads after the write. The scan reads the
# assignments `x$.a <-`, `x[[".a"]] <-` and `x[, ".a"] <-`, and the named
# arguments of data.frame(), cbind() and transform().

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)

.dotted_writes <- function(file) {
  found <- character(0)
  # The column a left-hand side names, read from its text: `x$.a`,
  # `x[[".a"]]` or `x[, ".a"]`.
  target <- function(lhs) {
    if (!is.call(lhs)) return(NULL)
    txt <- paste(deparse(lhs, width.cutoff = 500L), collapse = " ")
    hit <- regmatches(txt, regexec(
      '(\\$|\\[\\[ *"|, *")(\\.[A-Za-z_][A-Za-z0-9_.]*)"? *\\]{0,2}$', txt
    ))[[1L]]
    if (length(hit)) hit[[3L]]
  }
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    f <- as.character(e[[1L]])[1L]
    if (f %in% c("<-", "=") && length(e) == 3L) {
      found <<- c(found, target(e[[2L]]))
    }
    if (f %in% c("data.frame", "cbind", "transform")) {
      nm <- names(e)
      found <<- c(found, nm[!is.na(nm) & grepl("^\\.[A-Za-z_]", nm)])
    }
    lapply(as.list(e)[-1L], function(a) if (!missing(a)) walk(a))
    invisible()
  }
  for (e in parse(file, keep.source = FALSE)) walk(e)
  unique(found)
}

# Written into frames that hold no covariate the package reads afterward.
.not_beside_covariates <- c(
  # stc()'s screen of event counts and the stacked design of the shared
  # negative binomial dispersion: internal columns and a design matrix only.
  ".events", ".none", ".X",
  # Copies of summaries for plotting: the columns written are the only ones
  # read.
  ".label", ".est", ".lo", ".hi", ".dlo", ".dhi", ".alo", ".ahi", ".clo",
  ".chi", ".facet", ".series", ".line"
)

test_that("every dotted column the package writes is reserved or apart", {
  files <- list.files(file.path(.root, "R"), pattern = "[.]R$",
                      full.names = TRUE)
  written <- unique(unlist(lapply(files, .dotted_writes)))
  reserved <- unique(unlist(utils::getFromNamespace(".reserved_columns",
                                                    "mlumr")))
  expect_setequal(setdiff(written, .not_beside_covariates), reserved)
  expect_true(all(.not_beside_covariates %in% written))
})
