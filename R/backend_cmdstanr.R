#' Check that a CmdStan run left draws behind before reading them
#'
#' cmdstanr reports a queued chain's intended CSV path as readable although
#' the chain never ran, and `fit$draws()` then aborts inside `checkmate` on a
#' path under `tempdir()`. A chain that ran and failed is dropped by cmdstanr
#' and is not an error here.
#'
#' @param files The output paths the fit reports as readable.
#' @param chains The number of chains requested.
#' @param retrieval_error The message from asking the fit for its output
#'   paths, when that itself failed, or `NULL`.
#' @param return_codes CmdStan's per-chain return codes, or `NULL`.
#' @return `TRUE` invisibly. Stops when there is nothing to read.
#' @noRd
.assert_cmdstan_output <- function(files, chains, retrieval_error = NULL,
                                   return_codes = NULL) {
  files <- as.character(files)
  absent <- files[!file.exists(files)]
  if (!length(absent) && length(files)) return(invisible(TRUE))
  detail <- if (length(absent)) {
    sprintf("%d of %d chain(s) reported output that is not on disk (%s)",
            length(absent), chains,
            paste(basename(absent), collapse = ", "))
  } else {
    sprintf("none of the %d chain(s) produced output", chains)
  }
  evidence <- character(0)
  if (length(retrieval_error) && nzchar(retrieval_error[1L])) {
    evidence <- c(evidence, paste0("asking cmdstanr for the output paths ",
                                   "failed with: ", retrieval_error[1L]))
  }
  codes <- suppressWarnings(as.integer(return_codes))
  codes <- codes[!is.na(codes)]
  if (length(codes)) {
    evidence <- c(evidence, paste0("CmdStan return code(s) ",
                                   paste(codes, collapse = ", ")))
  }
  evidence <- if (length(evidence)) {
    paste0(" What is known about it: ", paste(evidence, collapse = "; "), ".")
  } else {
    " Nothing further was reported about it."
  }
  stop(sprintf(paste0(
    "The Stan run left no draws to read: %s.%s Re-run with `verbose = TRUE` ",
    "to see CmdStan's own messages, and set `output_dir` to keep them."
  ), detail, evidence), call. = FALSE)
}

#' A name for one run's CmdStan output files that no other run shares
#'
#' cmdstanr draws the random part of its default file names from R's random
#' number generator, so two fits of one program started in the same minute
#' from the same generator state, as after `set.seed()`, get the same files.
#' The later fit then overwrites the earlier one's draws, and cmdstanr deletes
#' the files of both when either fit object is garbage collected. The SPFA
#' and the relaxed model of a family are one program, so fitting both
#' after the same `set.seed()` is such a pair.
#'
#' `tempfile()` does not read or advance R's generator, and the process ID
#' keeps forked workers, which share a temporary directory, apart.
#'
#' @param model_name The Stan program's name.
#' @return A string.
#' @noRd
.cmdstan_output_basename <- function(model_name) {
  paste(model_name, Sys.getpid(), basename(tempfile("")), sep = "-")
}

#' Fit a Stan model using cmdstanr
#' @noRd
fit_cmdstanr <- function(model_name, stan_data, chains, iter, warmup,
                         seed, adapt_delta, max_treedepth, refresh,
                         verbose = TRUE, ...) {

  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("cmdstanr is required for engine = 'cmdstanr' but is not installed; see ?mlumr_engine.",
         call. = FALSE)
  }

  # Locate .stan file from installed package
  stan_file <- system.file("stan", paste0(model_name, ".stan"), package = "mlumr")
  if (stan_file == "") {
    # Development mode fallback
    stan_file <- file.path("inst", "stan", paste0(model_name, ".stan"))
  }
  if (!file.exists(stan_file)) {
    stop(sprintf("Cannot find Stan model file: %s.stan", model_name), call. = FALSE)
  }

  # Keep CmdStan executables out of inst/stan.
  compile_dir <- .cmdstanr_compile_dir(model_name, stan_file)
  mod <- cmdstanr::cmdstan_model(stan_file, dir = compile_dir)

  # Mirror rstan's mc.cores default for parallel_chains unless overridden.
  dots <- list(...)
  if (!"parallel_chains" %in% names(dots)) {
    dots$parallel_chains <- min(chains,
                                max(1L, as.integer(getOption("mc.cores", 1L))))
  }
  # cmdstanr's chain banner goes to stdout, so `verbose` controls it here;
  # `show_exceptions` is newer than `show_messages`, so ask what the method
  # accepts.
  sample_formals <- names(formals(mod$sample))
  for (nm in intersect(c("show_messages", "show_exceptions"), sample_formals)) {
    if (!nm %in% names(dots)) dots[[nm]] <- isTRUE(verbose)
  }
  if ("output_basename" %in% setdiff(sample_formals, names(dots))) {
    dots$output_basename <- .cmdstan_output_basename(model_name)
  }
  # The draws are read back from CmdStan's CSV files, which round them to 6
  # significant digits (8 since CmdStan 2.37) by default; 18 keeps them as
  # precise as rstan's, so quantities recomputed in R from the draws agree with
  # those the Stan program reports.
  if ("sig_figs" %in% setdiff(sample_formals, names(dots))) {
    dots$sig_figs <- 18
  }

  sample_args <- c(
    list(
      data = stan_data,
      chains = chains,
      iter_sampling = iter - warmup,
      iter_warmup = warmup,
      seed = seed,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      refresh = refresh
    ),
    dots
  )
  fit <- .cmdstan_sample_current(mod, sample_args, function() {
    cmdstanr::cmdstan_model(stan_file, dir = compile_dir)
  })
  # `return_codes()` is missing from older cmdstanr and can throw itself.
  retrieval <- NULL
  produced <- tryCatch(fit$output_files(include_failed = FALSE),
                       error = function(e) {
                         retrieval <<- conditionMessage(e)
                         character(0)
                       })
  .assert_cmdstan_output(
    produced, chains,
    retrieval_error = retrieval,
    return_codes = tryCatch(fit$return_codes(), error = function(e) NULL)
  )

  # Keep the per-draw chain id before dropping the metadata columns.
  draws_df <- as.data.frame(fit$draws(format = "df"))
  chain_ids <- if (".chain" %in% names(draws_df)) {
    as.integer(draws_df$.chain)
  } else {
    NULL
  }
  meta_cols <- c(".chain", ".iteration", ".draw")
  draws_df <- draws_df[, !names(draws_df) %in% meta_cols, drop = FALSE]

  # Summary with rstan's column names; cmdstanr imports posterior.
  summary_df <- as.data.frame(fit$summary(
    variables = NULL,
    mean = mean,
    # The Monte Carlo SE of the mean needs the ESS of the draws themselves;
    # bulk ESS is computed on rank-normalized draws, a different quantity.
    se_mean = posterior::mcse_mean,
    sd = stats::sd,
    `2.5%` = function(.x) stats::quantile(.x, 0.025),
    `25%` = function(.x) stats::quantile(.x, 0.25),
    `50%` = function(.x) stats::quantile(.x, 0.50),
    `75%` = function(.x) stats::quantile(.x, 0.75),
    `97.5%` = function(.x) stats::quantile(.x, 0.975)
  ))
  # The same function the rstan engine uses, so the two report one definition.
  summary_df <- .add_convergence_columns(summary_df, draws_df, chain_ids)

  # Diagnostics
  diag <- fit$diagnostic_summary(quiet = TRUE)
  n_divergent <- sum(diag$num_divergent)
  n_max_td <- sum(diag$num_max_treedepth)

  list(
    native_fit = fit,
    draws = draws_df,
    chain_ids = chain_ids,
    summary_df = summary_df,
    n_divergent = n_divergent,
    n_max_td = n_max_td,
    n_chains_requested = as.integer(chains),
    n_chains_returned = .n_chains_returned(chain_ids, chains)
  )
}


#' Sample, building the model again when its executable was replaced
#'
#' cmdstanr 1.0.0 refuses to run a model whose executable changed after the
#' model object was created, with an error of class
#' `cmdstanr_stale_executable`, and two builds of one program never give the
#' same bytes. Processes that fit one program at once from an empty cache
#' (forked workers of a simulation, say) each build it, and the last to
#' finish replaces the executable the others' model objects describe. The
#' sources are the same, so the replaced executable is as good: the model is
#' created again, which reuses it, and the sampling is asked for again. The
#' refusal comes before CmdStan starts, so nothing has run. Earlier cmdstanr
#' never raises the condition.
#' @param mod A cmdstanr model.
#' @param sample_args The arguments of its `$sample()` method.
#' @param remodel A function of no arguments returning the model again.
#' @param attempts How many times to ask before the refusal is passed on.
#' @return The fit.
#' @noRd
.cmdstan_sample_current <- function(mod, sample_args, remodel, attempts = 3L) {
  for (i in seq_len(attempts)) {
    fit <- tryCatch(do.call(mod$sample, sample_args),
                    cmdstanr_stale_executable = function(e) {
                      if (i == attempts) stop(e)
                      NULL
                    })
    if (!is.null(fit)) return(fit)
    mod <- remodel()
  }
}


#' Number of chains present in the returned draws
#'
#' Both backends return a fit assembled from the surviving chains when one
#' terminates abnormally. `NA` when the draws could not be labeled by chain.
#' @noRd
.n_chains_returned <- function(chain_ids, chains) {
  if (is.null(chain_ids) || !length(chain_ids)) {
    return(NA_integer_)
  }
  length(unique(chain_ids))
}


#' Cache directory for cmdstanr-compiled model executables
#' @noRd
.cmdstanr_compile_dir <- function(model_name, stan_file) {
  stan_dir <- dirname(stan_file)
  include_dir <- file.path(stan_dir, "include")
  include_files <- if (dir.exists(include_dir)) {
    sort(list.files(include_dir, pattern = "[.]stan$", full.names = TRUE))
  } else {
    character()
  }

  source_files <- c(stan_file, include_files)
  cache_key <- .cmdstanr_cache_key(source_files)
  cache_dir <- file.path(.cmdstanr_cache_root(), paste0(model_name, "-", cache_key))

  if (!dir.exists(cache_dir)) {
    .prune_cmdstanr_cache(dirname(cache_dir), model_name)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(cache_dir) || file.access(cache_dir, mode = 2L) != 0L) {
    stop("Could not create a writable cmdstanr cache directory.", call. = FALSE)
  }
  cache_dir
}


#' Remove a model's executables of earlier sources or toolchains
#'
#' Called when a model gets a new cache directory, so the cache does not grow
#' with every version. A directory built within the last `days` stays, because
#' another library or CmdStan version may be in use beside this one; an
#' installation that misses a removed executable compiles it again.
#' @noRd
.prune_cmdstanr_cache <- function(root, model_name, days = 90) {
  old <- list.files(root, paste0("^", model_name, "-[0-9a-f]{32}$"),
                    full.names = TRUE)
  age <- difftime(Sys.time(), file.mtime(old), units = "days")
  unlink(old[!is.na(age) & age > days], recursive = TRUE)
}


#' Resolve a writable cmdstanr cache root
#' @noRd
.cmdstanr_cache_root <- function() {
  candidates <- c(
    file.path(tools::R_user_dir("mlumr", "cache"), "cmdstanr"),
    file.path(tempdir(), "mlumr", "cmdstanr")
  )

  selected <- NULL
  for (cache_root in candidates) {
    if (!dir.exists(cache_root)) {
      dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
    }
    if (dir.exists(cache_root) && file.access(cache_root, mode = 2L) == 0L) {
      selected <- cache_root
      break
    }
  }

  if (!is.null(selected)) {
    selected
  } else {
    stop("Could not create a writable cmdstanr cache root.", call. = FALSE)
  }
}


#' Cache key covering every Stan source the model is built from
#'
#' A digest of every source file's content plus the CmdStan version, its
#' path and its `make/local`, so an edited include or a different build is a
#' different executable.
#' @param source_files Character vector of `.stan` paths; the main model first,
#'   then its includes in a stable order.
#' @return A 32-character key.
#' @noRd
.cmdstanr_cache_key <- function(source_files) {
  digests <- unname(tools::md5sum(source_files))
  # A missing file must not silently collapse to a shared key.
  digests[is.na(digests)] <- "MISSING"
  cmdstan <- tryCatch(as.character(cmdstanr::cmdstan_version()),
                      error = function(e) "unknown")
  cmdstan_path <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) "unknown")
  make_local <- file.path(cmdstan_path, "make", "local")
  make_local <- if (file.exists(make_local)) {
    unname(tools::md5sum(make_local))
  } else {
    "none"
  }
  payload <- c(paste0("cmdstan=", cmdstan),
               paste0("cmdstan_path=", cmdstan_path),
               paste0("make_local=", make_local),
               paste0(basename(source_files), "=", digests))
  tmp <- tempfile("mlumr-cache-key-")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(payload, tmp)
  key <- unname(tools::md5sum(tmp))
  if (is.na(key)) {
    # A distinct directory recompiles, which is slow but correct.
    key <- paste0("nokey-", as.integer(Sys.time()), "-", Sys.getpid())
  }
  key
}
