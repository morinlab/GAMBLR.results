# The package's own config.yml as a base layer under any local one.
#
# config::get() reads R_CONFIG_FILE, else a config.yml in the working directory or one of its parents; the installed
# inst/extdata/config.yml is never in that search. Two failures followed from that. Outside a directory with a
# config.yml, the direct config::get() calls -- 79 of them, against 31 that go through
# GAMBLR.helpers::check_config_and_value() and so do look in the package -- failed with "Config file config.yml not
# found". And inside one, a local config.yml replaced the shipped file wholesale, so any key it did not define was
# simply absent: an out-of-date config.yml anywhere above the working directory produced "key is missing from the
# config" for keys the installed config does define.
#
# So on load the two are layered. The shipped config is the base, a local config.yml (or an R_CONFIG_FILE the user
# set) is overlaid on it key by key, and R_CONFIG_FILE is pointed at the merged result in tempdir(). A local config
# still wins for every key it defines; keys it omits come from the packaged defaults instead of going missing, which
# fixes both kinds of call site at once without touching any of them. Because that fallback would otherwise be
# silent, .onAttach names the keys it filled in: a config.yml that has drifted from the package should be visible,
# not merely survivable.
#
# Caveats: the choice is made once, at load. To pick up a different directory's config.yml afterwards, restart R
# there, or Sys.unsetenv("R_CONFIG_FILE") and reload the package. Setting R_CONFIG_FILE by hand after load bypasses
# the merge and reads that file alone.

.config_fallback <- new.env(parent = emptyenv())

# a config.yml in dir or one of its parents, as config::get() finds it
.find_config_upwards <- function(dir = getwd()) {
  dir <- normalizePath(dir, mustWork = FALSE)
  repeat {
    candidate <- file.path(dir, "config.yml")
    if (file.exists(candidate)) return(candidate)
    parent <- dirname(dir)
    if (identical(parent, dir)) return(NULL)
    dir <- parent
  }
}

# Overlay wins at every leaf; lists recurse. An empty key in the overlay ("qc_met:" with no value) parses as NULL and
# is skipped rather than erasing the base value, since the point of the layering is that a shipped key cannot go
# missing. Assignment goes through base[nm] <- list(value) so that a NULL never deletes an element.
.deep_merge <- function(base, overlay) {
  if (!is.list(base) || !is.list(overlay)) return(overlay)
  for (nm in names(overlay)) {
    value <- overlay[[nm]]
    if (is.null(value)) next
    base[nm] <- list(if (nm %in% names(base)) .deep_merge(base[[nm]], value) else value)
  }
  base
}

# leaf paths present in base but not in overlay, written the way config keys are elsewhere ("results_merged$collated")
.filled_paths <- function(base, overlay, prefix = "") {
  if (!is.list(base)) return(character())
  if (is.null(overlay)) overlay <- list()     # nothing local at this level, so all of base is a fill-in
  if (!is.list(overlay)) return(character())  # a local scalar overrides a shipped list outright
  out <- character()
  for (nm in names(base)) {
    path <- if (nzchar(prefix)) paste0(prefix, "$", nm) else nm
    if (!nm %in% names(overlay) || is.null(overlay[[nm]])) {
      out <- c(out, path)
    } else if (is.list(base[[nm]]) && is.list(overlay[[nm]])) {
      out <- c(out, .filled_paths(base[[nm]], overlay[[nm]], path))
    }
  }
  out
}

# Layer shipped under local and write the result to tempdir(). Returns the merged path, or NULL when either file
# cannot be read or the result cannot be written, in which case the caller leaves the user's own config in place
# rather than breaking a session over it.
.merge_config_files <- function(shipped, local) {
  merged <- tryCatch({
    base <- yaml::read_yaml(shipped)
    overlay <- yaml::read_yaml(local)
    # reported for the default section only: every other section inherits from it, so its keys would double-count
    .config_fallback$filled <- .filled_paths(base[["default"]], overlay[["default"]])
    .deep_merge(base, overlay)
  }, error = function(e) {
    .config_fallback$error <- conditionMessage(e)
    NULL
  })
  if (is.null(merged)) return(NULL)
  out <- file.path(tempdir(), "GAMBLR.results-config.yml")
  written <- tryCatch({
    yaml::write_yaml(merged, out)
    TRUE
  }, error = function(e) {
    .config_fallback$error <- conditionMessage(e)
    FALSE
  })
  if (written) out else NULL
}

.onLoad <- function(libname, pkgname) {
  shipped <- system.file("extdata", "config.yml", package = pkgname)
  if (!nzchar(shipped) || !file.exists(shipped)) return(invisible())

  local <- Sys.getenv("R_CONFIG_FILE")
  if (!nzchar(local)) {
    found <- .find_config_upwards()
    local <- if (is.null(found)) "" else found
  }

  # nothing local to layer under: the shipped config is the whole config
  if (!nzchar(local) || !file.exists(local) ||
      identical(normalizePath(local, mustWork = FALSE), normalizePath(shipped, mustWork = FALSE))) {
    Sys.setenv(R_CONFIG_FILE = shipped)
    .config_fallback$set <- shipped
    return(invisible())
  }

  merged <- .merge_config_files(shipped, local)
  if (!is.null(merged)) {
    Sys.setenv(R_CONFIG_FILE = merged)
    .config_fallback$set <- merged
    .config_fallback$local <- local
  }
  invisible()
}

.onAttach <- function(libname, pkgname) {
  if (!is.null(.config_fallback$error)) {
    packageStartupMessage(
      "GAMBLR.results could not layer its own config.yml under ", .config_fallback$local,
      ": ", .config_fallback$error, ". Reading the local config on its own."
    )
    return(invisible())
  }
  filled <- .config_fallback$filled
  if (is.null(filled) || !length(filled)) return(invisible())
  shown <- filled[seq_len(min(10L, length(filled)))]
  packageStartupMessage(
    length(filled), " config key", if (length(filled) == 1L) "" else "s",
    " absent from ", .config_fallback$local, ", using the packaged defaults: ",
    paste(shown, collapse = ", "),
    if (length(filled) > length(shown)) paste0(", and ", length(filled) - length(shown), " more") else ""
  )
  invisible()
}

.onUnload <- function(libpath) {
  if (!is.null(.config_fallback$set) && identical(Sys.getenv("R_CONFIG_FILE"), .config_fallback$set)) {
    Sys.unsetenv("R_CONFIG_FILE")
  }
  invisible()
}
