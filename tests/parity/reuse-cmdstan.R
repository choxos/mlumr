# cmdstanr helpers shared by the parity gate and the benchmark: compile a
# model with its model methods available across R sessions, and open a
# data-bound fit skeleton without sampling. Not a test file; source it from a
# script that does not load mlumr (see reuse-parity-gate.R for why).

# The executable is reused only when it was built from these sources, by
# content, and by this CmdStan: an include edit changes the model as surely as
# a model edit, and a cache directory may be shared by checkouts whose sources
# differ or outlive a CmdStan upgrade. The key is written last, after the
# generated C++ is saved, so a build that was interrupted is never reused.
model_key <- function(stan_file, include_path) {
  sources <- c(stan_file, list.files(file.path(include_path, "include"),
                                     pattern = "[.]stan$", full.names = TRUE))
  c(unname(tools::md5sum(sources)),
    paste("cmdstan", cmdstanr::cmdstan_version()))
}
# Whether compile_model() would reuse the executable in `dir` rather than
# compile it, so that a caller can wait for the load only before compiling a
# program. cmdstanr also rebuilds an executable older than its program file,
# whatever the key says (a checkout or a copied cache can leave it so), and
# such an executable is not counted as cached here either. A reused
# executable still has its model methods built in the session, a single
# compiler process.
compiled_already <- function(stan_file, include_path, dir) {
  stem <- sub("[.]stan$", "", basename(stan_file))
  exe <- file.path(dir, stem)
  key_file <- file.path(dir, paste0(stem, ".md5"))
  file.exists(exe) && file.exists(file.path(dir, paste0(stem, ".hpp"))) &&
    file.exists(key_file) &&
    identical(readLines(key_file), model_key(stan_file, include_path)) &&
    file.mtime(exe) >= file.mtime(stan_file)
}

compile_model <- function(stan_file, include_path, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  key_file <- file.path(dir, sub("[.]stan$", ".md5", basename(stan_file)))
  hpp <- file.path(dir, sub("[.]stan$", ".hpp", basename(stan_file)))
  key <- model_key(stan_file, include_path)
  reuse <- compiled_already(stan_file, include_path, dir)
  if (!reuse) unlink(key_file)
  mod <- cmdstanr::cmdstan_model(stan_file, include_paths = include_path,
                                 dir = dir, compile_model_methods = !reuse,
                                 force_recompile = !reuse, quiet = TRUE)
  if (!reuse) {
    mod$save_hpp_file(dir)
    writeLines(key, key_file)
  }
  # cmdstanr keeps the generated C++ only for a model compiled in the same
  # session and refuses model methods without it. Hand it the copy saved next
  # to the executable and expose the methods once, on the model, so that every
  # fit copies them instead of rebuilding them. (cmdstanr 0.9.0 internals.)
  p <- mod$.__enclos_env__$private
  if (is.null(p$model_methods_env_)) p$model_methods_env_ <- new.env()
  env <- p$model_methods_env_
  if (length(env$hpp_code_) == 0) env$hpp_code_ <- readLines(hpp, warn = FALSE)
  if (is.null(env$model_ptr)) {
    cmdstanr:::expose_model_methods(env, verbose = FALSE)
  }
  mod
}

skeleton <- function(mod, sd) {
  # One output directory per fit. cmdstanr names a CSV in the session
  # tempdir from a timestamp and a draw from R's RNG, and a garbage-collected
  # run deletes its files, so two fits whose RNG states coincide within one
  # minute would otherwise share a file name and the older fit's finalizer
  # would remove the newer fit's output.
  out_dir <- tempfile("skeleton-")
  dir.create(out_dir)
  fit <- mod$sample(data = sd, chains = 1, iter_warmup = 0, iter_sampling = 1,
                    fixed_param = TRUE, refresh = 0, seed = 2026,
                    output_dir = out_dir, show_messages = FALSE,
                    show_exceptions = FALSE)
  files <- fit$output_files(include_failed = FALSE)
  if (length(files) != 1L || !file.exists(files)) {
    stop("The fixed_param chain for ", mod$model_name(), " wrote no output:\n",
         paste(unlist(fit$output()), collapse = "\n"), call. = FALSE)
  }
  fit$init_model_methods(verbose = FALSE)
  fit
}

# The one-minute load average: /proc/loadavg on Linux, sysctl on macOS; NA
# where neither answers (sysctl prints nothing on Linux).
load_average <- function() {
  if (file.exists("/proc/loadavg")) {
    return(as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1L]][1L]))
  }
  v <- tryCatch(system2("sysctl", c("-n", "vm.loadavg"), stdout = TRUE),
                error = function(e) "")
  v <- paste(v, collapse = " ")
  suppressWarnings(as.numeric(strsplit(trimws(gsub("[{}]", "", v)),
                                       " +")[[1L]][1L]))
}

# Wait while the load average is above `limit` (no wait when it is unknown).
wait_for_load <- function(limit = 6) {
  repeat {
    load <- load_average()
    if (is.na(load) || load <= limit) return(invisible(load))
    message(sprintf("  load %.2f above %g; waiting", load, limit))
    Sys.sleep(30)
  }
}
