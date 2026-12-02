#! /usr/bin/env Rscript
# Run the full GAMBLR.results test suite, including the tests that read GAMBL
# data. Used by .github/workflows/data_tests.yaml on the self-hosted runner,
# and can be run by hand on the GSC server:
#
#   Rscript tools/run_data_tests.R [package_path] [junit_file]
#
# package_path  GAMBLR.results checkout to test (default: current directory)
# junit_file    Where to write JUnit XML results (default: test-results.xml)
#
# Environment:
#   GAMBLR_RENV_PROJECT  If set, the renv project to load first, so the tests
#                        use its library for GAMBLR.data/helpers/utils/viz
#   TEST_FILTER          If set, only test files matching this regex run
#   R_CONFIG_FILE        GAMBLR config.yml to use (default: config.yml in the
#                        launch directory, then in package_path)

args <- commandArgs(trailingOnly = TRUE)
pkg <- normalizePath(if (length(args) >= 1) args[1] else ".")
junit_file <- if (length(args) >= 2) args[2] else "test-results.xml"

renv_project <- Sys.getenv("GAMBLR_RENV_PROJECT")
if (nzchar(renv_project)) {
  renv::load(renv_project, quiet = TRUE)
}

Sys.setenv(GAMBLR_DATA_TESTS = "true")

# testthat runs the tests from tests/testthat, so a config.yml in the launch
# directory is no longer in the working directory. config::get() looks only in
# the working directory and its parents, unless R_CONFIG_FILE names the file:
# pin it to an absolute path now, before the directory changes.
config_file <- Sys.getenv("R_CONFIG_FILE")
if (!nzchar(config_file)) {
  candidates <- c("config.yml", file.path(pkg, "config.yml"))
  config_file <- candidates[file.exists(candidates)][1]
}
if (is.na(config_file) || !file.exists(config_file)) {
  stop("No config.yml found. Launch from the directory holding it, or set R_CONFIG_FILE to its path.")
}
Sys.setenv(R_CONFIG_FILE = normalizePath(config_file))
cat("Using config:", Sys.getenv("R_CONFIG_FILE"),
    "(R_CONFIG_ACTIVE =", Sys.getenv("R_CONFIG_ACTIVE", "default"), ")\n")

filter <- Sys.getenv("TEST_FILTER")
if (!nzchar(filter)) filter <- NULL

reporter <- testthat::MultiReporter$new(list(
  testthat::ProgressReporter$new(show_praise = FALSE),
  testthat::JunitReporter$new(file = junit_file)
))

cat("=== GAMBLR.results data tests:", pkg, "at", format(Sys.time()), "===\n")
results <- devtools::test(pkg, filter = filter, reporter = reporter, stop_on_failure = FALSE)

results_df <- as.data.frame(results)
n_failed <- sum(results_df$failed > 0 | results_df$error)
cat("\n=== Finished at", format(Sys.time()), "===\n")
if (n_failed > 0) {
  cat(n_failed, "test(s) failed\n")
  quit(status = 1)
}
