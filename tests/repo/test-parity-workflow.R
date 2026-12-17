# The parity gates run only where the workflow calls them, and a job that
# stops calling one fails nothing. These tests read the workflow as text: on
# every pull request the survival gate runs on every case without its
# mutation controls; in the mutation tier it runs them in one job per
# program, the programs read from the "program:" rows of the gate's coverage
# table, so that the jobs together run every control; the reuse gate runs
# there without its controls, which edit only frozen copies. The ordered gate
# runs on every pull request without its controls, and with them in the
# mutation tier.
#
# Pure R, no Stan compilation. Missing inputs fail rather than skip.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.workflow <- readLines(file.path(.root, ".github", "workflows",
                                 "R-CMD-check.yaml"))
.gate <- readLines(file.path(.root, "tests", "parity",
                             "survival-consolidation-gate.R"))

# The lines of one job: from its key to the next job's key.
.job <- function(id) {
  keys <- grep("^  [A-Za-z0-9_-]+:\\s*$", .workflow)
  start <- grep(paste0("^  ", id, ":\\s*$"), .workflow)
  expect_length(start, 1L)
  end <- c(keys[keys > start], length(.workflow) + 1L)[1L] - 1L
  .workflow[start:end]
}
.calls <- function(lines, script) grep(script, lines, fixed = TRUE)

test_that("the full test suite keeps its name", {
  expect_true(any(grepl("^    name: Full test suite \\(Stan tests enabled\\)\\s*$",
                        .workflow)))
})

test_that("every pull request runs the survival gate on every case", {
  job <- .job("parity-gates")
  expect_false(any(grepl("^    if: .*mutation-scope", job)))
  expect_length(.calls(job, "tests/parity/build-consolidation-cases.R"), 1L)
  expect_length(.calls(job, "tests/parity/survival-consolidation-gate.R"), 1L)
  expect_false(any(grepl("--(mutations|only|program)\\b", job)))
})

test_that("the mutation tier runs every survival program's controls", {
  job <- .job("survival-mutations")
  matrix <- "program: ${{ fromJSON(needs.mutation-scope.outputs.programs) }}"
  expect_true(any(grepl(matrix, job, fixed = TRUE)))
  call <- .calls(job, "tests/parity/survival-consolidation-gate.R")
  expect_length(call, 1L)
  flags <- "--mutations --program \"${{ matrix.program }}\""
  expect_true(any(grepl(flags, job, fixed = TRUE)))
  expect_false(any(grepl("--only\\b", job)))

  # The decide job reads the programs from the gate's coverage rows, and each
  # of the six programs has one.
  decide <- .job("mutation-scope")
  expect_true(any(grepl("programs=$(grep -oE '\"program: [a-z_]+\"' tests/parity/survival-consolidation-gate.R",
                        decide, fixed = TRUE)))
  expect_true(any(grepl("echo \"programs=$programs\" >> \"$GITHUB_OUTPUT\"",
                        decide, fixed = TRUE)))
  rows <- unlist(regmatches(.gate, gregexpr("\"program: [a-z_]+\"", .gate)))
  expect_setequal(gsub("\"|program: ", "", rows),
                  c("mlumr_survival_spfa", "mlumr_survival_relaxed",
                    "mlumr_survival_mspline_spfa",
                    "mlumr_survival_mspline_relaxed", "mlumr_survival",
                    "mlumr_survival_mspline"))
  expect_length(rows, 6L)
})

test_that("the reuse gate runs in the mutation tier without its controls", {
  job <- .job("survival-reuse")
  expect_true(any(grepl("^    if: needs.mutation-scope.outputs.run == 'true'\\s*$",
                        job)))
  expect_length(.calls(job, "tests/parity/reuse-parity-gate.R"), 1L)
  expect_false(any(grepl("--mutations\\b", job)))
  expect_length(.calls(.workflow, "tests/parity/reuse-parity-gate.R"), 1L)
})

test_that("every pull request runs the ordered gate on every case", {
  job <- .job("parity-gates")
  expect_length(.calls(job, "tests/parity/build-ordered-cases.R"), 1L)
  gate <- .calls(job, "tests/parity/ordered-parity-gate.R")
  expect_length(gate, 1L)
  expect_length(.calls(job, "tests/parity/ordered-rstan-check.R"), 1L)
  # The gate's call spans its folded lines up to the next step.
  call <- job[gate:(gate + 3L)]
  expect_false(any(grepl("--(mutations|only)\\b", call)))
})

test_that("the mutation tier runs the ordered gate's controls", {
  job <- .job("ordered-mutations")
  expect_true(any(grepl("^    if: needs.mutation-scope.outputs.run == 'true'\\s*$",
                        job)))
  expect_length(.calls(job, "tests/parity/build-ordered-cases.R"), 1L)
  expect_length(.calls(job, "tests/parity/ordered-parity-gate.R"), 1L)
  expect_true(any(grepl("--mutations --exe-dir", job, fixed = TRUE)))
  expect_false(any(grepl("--only\\b", job)))
  expect_length(.calls(.workflow, "tests/parity/ordered-parity-gate.R"), 2L)
})
