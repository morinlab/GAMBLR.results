# Prefer the source tree's inst/extdata so the tests run in CI without
# installing the package; fall back to the installed copy under R CMD check
extdata_file <- function(name) {
  src <- test_path("..", "..", "inst", "extdata", name)
  if (file.exists(src)) src else system.file("extdata", name, package = "GAMBLR.results")
}

# Keys the package reads, as listed in the manifest GAMBLR checks on attach
required_keys <- function() {
  readLines(extdata_file("required_config_keys.txt"))
}

has_config_key <- function(config_list, key) {
  x <- config_list
  for (part in strsplit(key, "$", fixed = TRUE)[[1]]) {
    if (!is.list(x) || !part %in% names(x)) {
      return(FALSE)
    }
    x <- x[[part]]
  }
  TRUE
}

test_that("template config.yml has every key in required_config_keys.txt", {
  template <- extdata_file("config.yml")
  expect_true(nzchar(template))

  config_list <- config::get(file = template, config = "default")
  keys <- required_keys()
  missing_keys <- keys[!vapply(keys, has_config_key, logical(1), config_list = config_list)]
  expect_equal(missing_keys, character(0))
})

test_that("required_config_keys.txt matches the keys read in R/", {
  # Needs the package source, so only runs under devtools::test(), not R CMD check
  pkg_root <- test_path("..", "..")
  skip_if_not(dir.exists(file.path(pkg_root, "R")), "package source not available")
  skip_if_not(file.exists(file.path(pkg_root, "tools", "update_required_config_keys.R")))

  tools_env <- new.env()
  sys.source(file.path(pkg_root, "tools", "update_required_config_keys.R"), envir = tools_env)
  current <- tools_env$find_required_config_keys(file.path(pkg_root, "R"))
  manifest <- readLines(file.path(pkg_root, "inst", "extdata", "required_config_keys.txt"))

  not_in_manifest <- setdiff(current, manifest)
  no_longer_read <- setdiff(manifest, current)
  expect(
    length(not_in_manifest) == 0 && length(no_longer_read) == 0,
    paste0(
      "required_config_keys.txt is out of date. Run `Rscript tools/update_required_config_keys.R`.\n",
      "Not in manifest: ", paste(not_in_manifest, collapse = ", "), "\n",
      "No longer read: ", paste(no_longer_read, collapse = ", ")
    )
  )
})

# The layered config: the shipped config.yml is the base, a local one the overlay.
# The test above proves the shipped config defines every key the package reads, so
# layering it underneath is what makes a missing key impossible rather than merely
# unlikely -- these cover the merge itself.

test_that("a local config wins per key, and shipped keys survive its gaps", {
  base <- list(default = list(
    project_base = "SHIPPED_BASE",
    qc_met = "SHIPPED_QC",
    results_merged = list(collated = "SHIPPED_COLLATED", collated_db = "SHIPPED_DB")
  ))
  overlay <- list(default = list(
    project_base = "LOCAL_BASE",
    qc_met = NULL,                                   # "qc_met:" with no value
    results_merged = list(collated = "LOCAL_COLLATED")
  ))
  merged <- GAMBLR.results:::.deep_merge(base, overlay)

  expect_equal(merged$default$project_base, "LOCAL_BASE")
  expect_equal(merged$default$results_merged$collated, "LOCAL_COLLATED")
  # a key the local config omits, and one it leaves empty, both keep the shipped value
  expect_equal(merged$default$results_merged$collated_db, "SHIPPED_DB")
  expect_equal(merged$default$qc_met, "SHIPPED_QC")
})

test_that("non-default sections survive the merge", {
  base <- list(default = list(project_base = "SHIPPED"), remote = list(project_base = "SHIPPED_REMOTE"))
  overlay <- list(default = list(project_base = "LOCAL"))
  merged <- GAMBLR.results:::.deep_merge(base, overlay)
  expect_equal(merged$remote$project_base, "SHIPPED_REMOTE")
})

test_that("filled-in keys are reported, so a drifted config is visible", {
  base <- list(a = "x", b = list(c = "y", d = "z"))
  overlay <- list(b = list(c = "Y"))
  expect_equal(GAMBLR.results:::.filled_paths(base, overlay), c("a", "b$d"))
  # nothing local at all means every key is a fill-in
  expect_equal(GAMBLR.results:::.filled_paths(base, NULL), c("a", "b"))
  # a config that defines everything reports nothing
  expect_equal(GAMBLR.results:::.filled_paths(base, base), character(0))
})

test_that("every required key resolves when a near-empty local config is layered on", {
  template <- extdata_file("config.yml")
  skip_if_not(nzchar(template) && file.exists(template))

  # the failure this fixes: a local config.yml that defines almost nothing
  stale <- list(default = list(project_base = "/my/local/base/"))
  merged <- GAMBLR.results:::.deep_merge(yaml::read_yaml(template), stale)

  keys <- required_keys()
  missing_keys <- keys[!vapply(keys, has_config_key, logical(1), config_list = merged$default)]
  expect_equal(missing_keys, character(0))
  expect_equal(merged$default$project_base, "/my/local/base/")
})
