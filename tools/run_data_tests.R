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

args <- commandArgs(trailingOnly = TRUE)
pkg <- normalizePath(if (length(args) >= 1) args[1] else ".")
junit_file <- if (length(args) >= 2) args[2] else "test-results.xml"

renv_project <- Sys.getenv("GAMBLR_RENV_PROJECT")
if (nzchar(renv_project)) {
  renv::load(renv_project, quiet = TRUE)
}

Sys.setenv(GAMBLR_DATA_TESTS = "true")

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
