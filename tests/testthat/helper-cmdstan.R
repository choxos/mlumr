# Is CmdStan actually usable, not merely pointed at?
#
# `set_cmdstan_path()` accepts any existing directory, so `cmdstan_path()` can
# return a path with no CmdStan in it and no error, and a guard built on it
# lets the test through to a compile that then fails. `cmdstan_version()` reads
# the installation and gives NA when there is nothing to read.
cmdstan_is_usable <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) return(FALSE)
  tryCatch(
    !is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE)),
    error = function(e) FALSE
  )
}

# A whole-number scalar from the data file CmdStan read for a cmdstanr fit,
# without a JSON parser among the package's dependencies.
cmdstan_data_int <- function(fit, name) {
  txt <- paste(readLines(fit$stanfit$data_file(), warn = FALSE), collapse = " ")
  pattern <- sprintf('.*"%s"[[:space:]]*:[[:space:]]*(-?[0-9]+).*', name)
  stopifnot(grepl(pattern, txt))
  as.integer(sub(pattern, "\\1", txt))
}
