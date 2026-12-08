#' lapply over files with lightweight parallel workers.
#' `FUN` must be self-contained (base R and `pkg::` calls only), since workers never load GAMBLR.results.
#'
#' @param X List or vector; each element is passed to `FUN` as its first argument.
#' @param FUN Function to apply. Its environment is replaced with the global
#' environment before it is sent to the workers.
#' @param ... Further (small) arguments to `FUN`, sent with every element.
#' @param num_cores Maximum number of workers; NULL (default) uses the config's `num_cores` (see
#' [.default_num_cores]). 1 runs `lapply()` in this session.
#' @param spread If TRUE, each element of `X` is a list of arguments to `FUN`.
#' @return A list the same length as `X`. Elements that raised an error hold
#' the error condition instead of a result.
#' @noRd
.parallel_lapply = function(X, FUN, ..., num_cores = NULL, spread = FALSE){
  if(is.null(num_cores)) num_cores = .default_num_cores()
  available_cores = max(1, parallel::detectCores(), na.rm = TRUE)
  n_workers = min(num_cores, available_cores, length(X))
  # Re-home FUN (and the wrapper) so serializing them doesn't drag the
  # GAMBLR.results namespace, or this function's frame (including X), along.
  environment(FUN) = globalenv()
  safely = function(x, .f, spread, ...){
    tryCatch(if(spread) do.call(.f, c(x, list(...))) else .f(x, ...),
             error = function(e) e)
  }
  environment(safely) = globalenv()
  if(n_workers <= 1){
    return(lapply(X, safely, .f = FUN, spread = spread, ...))
  }
  message(paste("Reading", length(X), "files using", n_workers, "worker processes"))
  # --no-init-file: workers don't need anything from the user's .Rprofile
  # (e.g. renv activation); they get this session's library paths below
  cl = parallel::makePSOCKcluster(n_workers, rscript_args = "--no-init-file")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, .libPaths, .libPaths())
  # one reader thread per worker so n_workers processes don't each try to use
  # every core (read by vroom/readr and data.table when they load)
  parallel::clusterCall(cl, Sys.setenv, VROOM_THREADS = 1, R_DATATABLE_NUM_THREADS = 1)
  # chunk.size = 1: each result is sent back as soon as it's ready rather
  # than accumulating in the worker
  parallel::parLapplyLB(cl, X, safely, .f = FUN, spread = spread, ..., chunk.size = 1)
}

#' Default number of parallel workers for the per-file readers: the config's `num_cores` (each config section can
#' set its own, e.g. fewer for a laptop working on a local mirror), else 8.
#' @noRd
.default_num_cores = function(){
  n = tryCatch(suppressMessages(check_config_and_value("num_cores")), error = function(e) NULL)
  n = suppressWarnings(as.integer(n))
  if(length(n) != 1 || is.na(n) || n < 1) 8L else n
}
