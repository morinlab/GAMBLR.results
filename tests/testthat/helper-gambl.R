# Shared helpers for tests that read GAMBL results.
#
# Data tests run only where the GAMBL results are reachable: on the GSC
# network, or anywhere GAMBLR_DATA_TESTS=true is set (e.g. the self-hosted
# runner, or a local machine with an ssh session). On GitHub-hosted runners
# they are skipped, so the offline tests (e.g. test-config.R) still run there.

gambl_data_available <- function() {
  if (identical(Sys.getenv("GAMBLR_DATA_TESTS"), "true")) {
    return(TRUE)
  }
  # check_host() returns FALSE when running on the GSC network
  !isTRUE(GAMBLR.results:::check_host())
}

# Directory the data tests run from: GAMBLR_TEST_WD (tools/run_data_tests.R
# sets it to the directory it was launched from), else the package root.
# testthat sources each test file from tests/testthat, but GAMBLR reads
# config.yml from the working directory, so data tests move back here.
gambl_test_wd <- function() {
  wd <- Sys.getenv("GAMBLR_TEST_WD")
  if (nzchar(wd)) wd else normalizePath(testthat::test_path("..", ".."))
}

# Call first in every data test: skips the test unless GAMBL data is
# reachable, then runs the rest of the test from gambl_test_wd()
local_gambl_test <- function(env = parent.frame()) {
  testthat::skip_if_not(gambl_data_available(),
                        "GAMBL data not reachable (set GAMBLR_DATA_TESTS=true to force)")
  # Resolve fixture paths before leaving tests/testthat
  if (is.null(.gambl_test_cache$fixtures_dir)) {
    .gambl_test_cache$fixtures_dir <- normalizePath(testthat::test_path("fixtures"), mustWork = FALSE)
  }
  wd <- gambl_test_wd()
  testthat::skip_if_not(file.exists(file.path(wd, "config.yml")),
                        paste("no config.yml in", wd, "(set GAMBLR_TEST_WD)"))
  withr::local_dir(wd, .local_envir = env)
}

# Slow tests (e.g. gene expression) also need GAMBLR_SLOW_TESTS=true
skip_if_no_slow_tests <- function() {
  testthat::skip_if_not(identical(Sys.getenv("GAMBLR_SLOW_TESTS"), "true"),
                        "slow test (set GAMBLR_SLOW_TESTS=true to run)")
}

# Pinned samples ------------------------------------------------------------
#
# tests/testthat/fixtures/pinned_samples.txt: one sample_id per line; blank
# lines and lines starting with # are ignored. Tests that compare exact
# results use only these samples, so new cohorts in GAMBL don't change them.

pinned_samples <- function() {
  path <- file.path(.gambl_test_cache$fixtures_dir, "pinned_samples.txt")
  testthat::skip_if_not(file.exists(path), "fixtures/pinned_samples.txt not found")
  ids <- trimws(readLines(path, warn = FALSE))
  ids <- ids[nzchar(ids) & !startsWith(ids, "#")]
  testthat::skip_if(length(ids) == 0, "fixtures/pinned_samples.txt has no sample IDs")
  unique(ids)
}

.gambl_test_cache <- new.env(parent = emptyenv())

# Full metadata, read once per test run for each collapse_redundancy setting.
# With the default (TRUE), get_gambl_metadata() keeps one DNA row per biopsy,
# so for pinned biopsies with both genome and capture only the genome is
# returned. Tests that need both use collapse_redundancy = FALSE (its warning
# is checked in test-data-metadata.R and silenced here).
all_gambl_metadata <- function(collapse_redundancy = TRUE) {
  key <- paste0("metadata_collapse_", collapse_redundancy)
  if (is.null(.gambl_test_cache[[key]])) {
    .gambl_test_cache[[key]] <- suppressWarnings(suppressMessages(
      GAMBLR.results::get_gambl_metadata(collapse_redundancy = collapse_redundancy)))
  }
  .gambl_test_cache[[key]]
}

# Metadata for the pinned samples, optionally for some seq_types. Skips the
# test if no pinned sample has them.
pinned_meta <- function(seq_type = NULL, collapse_redundancy = TRUE) {
  meta <- dplyr::filter(all_gambl_metadata(collapse_redundancy), sample_id %in% pinned_samples())
  if (!is.null(seq_type)) {
    meta <- meta[meta$seq_type %in% seq_type, ]
    testthat::skip_if(nrow(meta) == 0,
                      paste("no pinned samples with seq_type", paste(seq_type, collapse = "/")))
  }
  meta
}

# Expectations shared by several tests --------------------------------------

maf_key_cols <- c("Tumor_Sample_Barcode", "Chromosome", "Start_Position",
                  "Reference_Allele", "Tumor_Seq_Allele2")

maf_keys <- function(maf) {
  do.call(paste, c(as.data.frame(maf)[, maf_key_cols], sep = ":"))
}

expect_genome_build <- function(x, build) {
  testthat::expect_equal(attr(x, "genome_build"), build)
  chroms <- as.character(if ("Chromosome" %in% names(x)) x$Chromosome else x$chrom)
  if (length(chroms) > 0) {
    if (build == "hg38") {
      testthat::expect_true(all(startsWith(chroms, "chr")), info = "hg38 chromosomes need chr prefix")
    } else {
      testthat::expect_false(any(startsWith(chroms, "chr")), info = "grch37 chromosomes have no chr prefix")
    }
  }
}

expect_no_duplicate_variants <- function(maf) {
  dups <- maf_keys(maf)[duplicated(maf_keys(maf))]
  testthat::expect_equal(head(dups, 5), character(0), info = "duplicated variants (first 5 shown)")
}

# Per-sample variant counts as a sorted named vector, for snapshots
count_by_sample <- function(x, id_col) {
  counts <- table(as.character(x[[id_col]]))  # table() sorts by name
  as.list(stats::setNames(as.integer(counts), names(counts)))
}
