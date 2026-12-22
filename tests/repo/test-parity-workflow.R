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

test_that("each step of the parity job runs for a gate the matrix has", {
  job <- .job("parity-gates")
  gates <- grep("^        gate: \\[", job, value = TRUE)
  expect_length(gates, 1L)
  gates <- strsplit(gsub(".*\\[|\\].*", "", gates), ", ")[[1L]]
  scripts <- grep("tests/parity/[a-z-]+[.]R", job)
  steps <- grep("^      - ", job)
  for (i in scripts) {
    step <- job[max(steps[steps < i]):i]
    gate <- sub(".*matrix[.]gate == '([a-z]+)'.*", "\\1",
                grep("^        if: matrix[.]gate == ", step, value = TRUE))
    expect_length(gate, 1L)
    expect_true(gate %in% gates)
    gates <- c(gates, gate)
  }
  # Every gate of the matrix has a step.
  expect_true(all(table(gates) > 1L))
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

# The R scripts each job runs (`Rscript tests/parity/<file>.R`), with the
# files of tests/parity they source, read as text.
.job_ids <- function() {
  sub("^  ([A-Za-z0-9_-]+):\\s*$", "\\1",
      grep("^  [A-Za-z0-9_-]+:\\s*$", .workflow, value = TRUE))
}
.job_scripts <- function(job) {
  hits <- regmatches(job, regexpr("tests/parity/[A-Za-z0-9._-]+[.]R", job))
  unique(hits)
}
.script_texts <- function(script) {
  files <- file.path(.root, script)
  text <- readLines(files)
  pattern <- "source\\(file[.]path\\(parity_dir, \"[A-Za-z0-9._-]+[.]R\"\\)\\)"
  sourced <- unlist(regmatches(text, gregexpr(pattern, text)))
  sourced <- sub(".*\"([^\"]+)\".*", "\\1", sourced)
  c(text, unlist(lapply(file.path(.root, "tests", "parity", sourced),
                        readLines)))
}
# Packages a job has: the package's own dependencies (setup-r-dependencies
# installs them, Suggests included), its extra packages, and base R's.
.description_packages <- function() {
  d <- read.dcf(file.path(.root, "DESCRIPTION"),
                fields = c("Depends", "Imports", "Suggests"))
  fields <- unlist(strsplit(paste(d[!is.na(d)], collapse = ","), ","))
  trimws(sub("[ (].*$", "", trimws(fields)))
}
.job_extra_packages <- function(job) {
  # "any" then two colons, written as a class so that the scan for
  # undeclared namespaces (test-declared-dependencies.R) does not read it.
  prefix <- "(any[:][:]|[A-Za-z0-9-]+/)"
  hits <- regmatches(job, regexpr(paste0(prefix, "[A-Za-z][A-Za-z0-9.]*"), job))
  sub("^.*(::|/)", "", hits)
}

test_that("every script a workflow job runs exists and loads what the job has", {
  base <- c("base", "stats", "utils", "tools", "methods", "graphics",
            "grDevices", "parallel", "compiler", "splines")
  for (id in .job_ids()) {
    job <- .job(id)
    have <- c(.description_packages(), .job_extra_packages(job), base, "mlumr")
    for (script in .job_scripts(job)) {
      expect_true(file.exists(file.path(.root, script)),
                  info = paste(id, script))
      if (!file.exists(file.path(.root, script))) next
      text <- .script_texts(script)
      code <- sub("#.*$", "", text)
      # A job starts without compiled objects, so a script that loads the
      # source tree must let it compile.
      one <- gsub("[[:space:]]+", " ", paste(code, collapse = " "))
      loads <- regmatches(one, gregexpr("load_all(\\((?:[^()]|(?1))*\\))", one,
                                        perl = TRUE))[[1L]]
      expect_false(any(grepl("compile = FALSE", loads, fixed = TRUE)),
                   info = paste(id, script, "loads the package without compiling"))
      calls <- gregexpr("\\b[A-Za-z][A-Za-z0-9.]*(?=:::?)", code, perl = TRUE)
      used <- unique(unlist(regmatches(code, calls)))
      missing <- setdiff(used, have)
      expect_length(missing, 0L)
      if (length(missing)) {
        fail(paste(id, script, "uses packages the job does not install:",
                   paste(missing, collapse = ", ")))
      }
    }
  }
})

test_that("the full test suite compares the grids with the release", {
  # The checkout brings no tags, and the comparison skips without its tag.
  job <- .job("full-test-suite")
  test <- readLines(file.path(.root, "tests", "testthat",
                              "test-integration-construction.R"))
  tag <- sub(".*refs/tags/([^\"]+)\".*", "\\1",
             grep("refs/tags/", test, value = TRUE))
  expect_length(tag, 1L)
  fetch <- grep(paste("git fetch --depth=1 origin tag", tag), job, fixed = TRUE)
  expect_length(fetch, 1L)
  expect_lt(fetch, grep("- name: Run the full test suite", job, fixed = TRUE))
  # A skip of the comparison fails the job, by the reasons the test gives.
  scan <- sub(".*grep\\(\"([^\"]+)\", reasons.*", "\\1",
              grep("tag_skips <- grep(", job, fixed = TRUE, value = TRUE))
  expect_length(scan, 1L)
  reasons <- c(paste("the source tree has no tag", tag), "git is not available")
  for (reason in reasons) {
    expect_length(grep(reason, test, fixed = TRUE), 1L)
    expect_match(reason, scan)
  }
})
