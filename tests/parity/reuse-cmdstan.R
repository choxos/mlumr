# cmdstanr helpers shared by the parity gate and the benchmark: compile a
# model with its model methods available across R sessions, and open a
# data-bound fit skeleton without sampling. Not a test file; source it from a
# script that does not load mlumr (see reuse-parity-gate.R for why).

# These helpers are written against the public interface of cmdstanr 1.0.0:
# cmdstan_model() builds or reuses the executable and keeps the generated C++
# on the model, and fit$init_model_methods() compiles the model methods once
# per model object, so every fit of one model shares them. cmdstanr 0.9 had
# neither; its executables carry no build record and are rebuilt.
if (!"compile_stan_file" %in% getNamespaceExports("cmdstanr")) {
  stop("The parity gates need cmdstanr 1.0.0 or later (a cmdstanr that ",
       "exports compile_stan_file()); this one is ",
       as.character(utils::packageVersion("cmdstanr")), ".", call. = FALSE)
}

# On Linux, the first model methods built against a CmdStan whose SUNDIALS
# flags lack -fPIC make cmdstanr 1.0.0 append `CPPFLAGS_SUNDIALS += -fPIC` to
# make/local and rebuild CmdStan (check_sundials_fpic() in its R/expose.R).
# make/local is one of the build inputs cmdstanr records, by content, so every
# model object created before that is refused afterwards, as out of date. On a
# fresh installation this happened in the middle of a gate. It is settled here,
# before any model of the gate exists, by building the methods of a one-line
# program once; where make/local already holds -fPIC, or off Linux, nothing
# is done.
settle_make_local <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux")) return(invisible())
  if (any(grepl("-fPIC", cmdstanr::cmdstan_make_local(), fixed = TRUE))) {
    return(invisible())
  }
  dir <- tempfile("settle-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  file <- file.path(dir, "settle.stan")
  writeLines("parameters { real x; } model { x ~ std_normal(); }", file)
  mod <- cmdstanr::cmdstan_model(file, quiet = TRUE)
  fit <- mod$sample(chains = 1, iter_warmup = 10, iter_sampling = 10,
                    refresh = 0, seed = 2026, output_dir = dir,
                    show_messages = FALSE, show_exceptions = FALSE)
  fit$init_model_methods(verbose = FALSE, quiet = TRUE)
  invisible()
}
settle_make_local()

# The executable is reused only when it was built from these sources, by
# content, and by this CmdStan: an include edit changes the model as surely as
# a model edit, and a cache directory may be shared by checkouts whose sources
# differ or outlive a CmdStan upgrade. cmdstanr 1.0.0 makes the same checks
# against the build record it writes next to the executable, the content of
# CmdStan's make/local among them; the key here is
# what lets a caller ask, before any build, whether one is needed. It is
# written last, after a build succeeded, so a build that was interrupted is
# never counted as cached.
model_key <- function(stan_file, include_path) {
  sources <- c(stan_file, list.files(file.path(include_path, "include"),
                                     pattern = "[.]stan$", full.names = TRUE))
  make_local <- file.path(cmdstanr::cmdstan_path(), "make", "local")
  c(unname(tools::md5sum(sources)),
    paste("cmdstan", cmdstanr::cmdstan_version()),
    paste("make/local", if (file.exists(make_local)) {
      unname(tools::md5sum(make_local))
    } else {
      "none"
    }))
}
# Whether compile_model() would reuse the executable in `dir` rather than
# compile it, so that a caller can wait for the load only before compiling a
# program. An executable without cmdstanr's build record (one built by
# cmdstanr 0.9, say) is rebuilt by cmdstanr and so is not counted as cached.
# The model methods are still built in the session, a single compiler
# process, on the first fit of each model.
compiled_already <- function(stan_file, include_path, dir) {
  stem <- sub("[.]stan$", "", basename(stan_file))
  exe <- file.path(dir, stem)
  key_file <- file.path(dir, paste0(stem, ".md5"))
  record <- file.path(dir, paste0(".", stem, ".cmdstanr.json"))
  file.exists(exe) && file.exists(record) && file.exists(key_file) &&
    identical(readLines(key_file), model_key(stan_file, include_path))
}

compile_model <- function(stan_file, include_path, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  key_file <- file.path(dir, sub("[.]stan$", ".md5", basename(stan_file)))
  key <- model_key(stan_file, include_path)
  reuse <- compiled_already(stan_file, include_path, dir)
  if (!reuse) unlink(key_file)
  # cmdstanr's own build record decides whether to rebuild: it compares the
  # program, its includes, the options, make/local and the installation by
  # content, so an executable whose key file is stale but whose record still
  # matches is reused rather than built again.
  mod <- cmdstanr::cmdstan_model(stan_file, include_paths = include_path,
                                 dir = dir, quiet = TRUE)
  if (!reuse) writeLines(key, key_file)
  mod
}

# The model that runs the executable now in a model's directory. cmdstanr
# 1.0.0 refuses to run a model whose executable or build inputs changed after
# the model object was created (class cmdstanr_stale_executable): the model is
# then created again, which rebuilds the executable when its inputs changed,
# and the new object stands in for the old one for the rest of the session,
# so its model methods are compiled once.
replacements <- new.env()
current_model <- function(mod) {
  if (isTRUE(mod$is_current())) return(mod)
  exe <- mod$exe_file()
  repl <- replacements[[exe]]
  if (!is.null(repl) && isTRUE(repl$is_current())) return(repl)
  message("  ", basename(exe), " is out of date; creating its model again")
  repl <- cmdstanr::cmdstan_model(mod$stan_file(),
                                  include_paths = mod$include_paths(),
                                  dir = dirname(exe), quiet = TRUE)
  replacements[[exe]] <- repl
  repl
}

# A fit bound to `sd`, without sampling, with its model methods. The fit, its
# executable and its methods all come from one model object, the current one:
# a refused model is replaced before the chain runs, so a fit never pairs the
# draws of one build with the methods of another. The two sides of a
# comparison are two programs in two directories, each fit from its own
# current model.
skeleton <- function(mod, sd) {
  # One output directory per fit. cmdstanr names a CSV in the session
  # tempdir from a timestamp and a draw from R's RNG, and a garbage-collected
  # run deletes its files, so two fits whose RNG states coincide within one
  # minute would otherwise share a file name and the older fit's finalizer
  # would remove the newer fit's output.
  out_dir <- tempfile("skeleton-")
  dir.create(out_dir)
  run <- function(m) {
    m$sample(data = sd, chains = 1, iter_warmup = 0, iter_sampling = 1,
             fixed_param = TRUE, refresh = 0, seed = 2026,
             output_dir = out_dir, show_messages = FALSE,
             show_exceptions = FALSE)
  }
  mod <- current_model(mod)
  fit <- tryCatch(run(mod), cmdstanr_stale_executable = function(e) NULL)
  if (is.null(fit)) {
    mod <- current_model(mod)
    fit <- run(mod)
  }
  files <- fit$output_files(include_failed = FALSE)
  if (length(files) != 1L || !file.exists(files)) {
    stop("The fixed_param chain for ", mod$model_name(), " wrote no output:\n",
         paste(unlist(fit$output()), collapse = "\n"), call. = FALSE)
  }
  fit$init_model_methods(verbose = FALSE, quiet = TRUE)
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
