# Fallback to the package's own config.yml for direct config::get() calls.
#
# config::get() reads R_CONFIG_FILE, else a config.yml in the working directory or one of its parents. Functions that
# go through GAMBLR.helpers::check_config_and_value() already fall back to the config.yml shipped in inst/extdata
# when there is none, but direct config::get() calls don't, so outside a directory with a config.yml they fail
# ("Config file config.yml not found"). On load, when R_CONFIG_FILE isn't set and no config.yml is found the way
# config::get() looks for one, R_CONFIG_FILE is pointed at the shipped file, so both kinds of call read the same
# config. A config.yml in the working directory (or a parent), or an R_CONFIG_FILE the user set, still wins at load.
# Caveat: the choice is made once, at load; to switch to a directory's own config.yml after loading the package from
# elsewhere, Sys.unsetenv("R_CONFIG_FILE") (or restart R in that directory).

.config_fallback <- new.env(parent = emptyenv())

# a config.yml in dir or one of its parents, as config::get() finds it
.find_config_upwards <- function(dir = getwd()) {
  dir <- normalizePath(dir, mustWork = FALSE)
  repeat {
    if (file.exists(file.path(dir, "config.yml"))) return(file.path(dir, "config.yml"))
    parent <- dirname(dir)
    if (identical(parent, dir)) return(NULL)
    dir <- parent
  }
}

.onLoad <- function(libname, pkgname) {
  if (nzchar(Sys.getenv("R_CONFIG_FILE")) || !is.null(.find_config_upwards())) return(invisible())
  shipped <- system.file("extdata", "config.yml", package = pkgname)
  if (nzchar(shipped) && file.exists(shipped)) {
    Sys.setenv(R_CONFIG_FILE = shipped)
    .config_fallback$set <- shipped   # remembered so unloading only undoes our own setting
  }
  invisible()
}

.onUnload <- function(libpath) {
  if (!is.null(.config_fallback$set) && identical(Sys.getenv("R_CONFIG_FILE"), .config_fallback$set)) {
    Sys.unsetenv("R_CONFIG_FILE")
  }
  invisible()
}
