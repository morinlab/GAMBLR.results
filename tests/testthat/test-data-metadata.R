# get_gambl_metadata, including its de-duplication (collapse_redundancy)

dna_types <- c("genome", "capture")

# Pinned biopsies that have both a genome and a capture sample
pinned_dual_biopsies <- function() {
  dna <- pinned_meta(dna_types, collapse_redundancy = FALSE)
  both <- dna |>
    dplyr::distinct(patient_id, biopsy_id, seq_type) |>
    dplyr::count(patient_id, biopsy_id) |>
    dplyr::filter(n == 2)
  testthat::skip_if(nrow(both) == 0, "no pinned biopsies with both genome and capture")
  both$biopsy_id
}

test_that("get_gambl_metadata returns one row per sample and seq_type", {
  local_gambl_test()
  meta <- all_gambl_metadata()

  expect_s3_class(meta, "data.frame")
  expect_true(all(c("sample_id", "patient_id", "biopsy_id", "seq_type", "pathology", "cohort") %in% names(meta)))
  expect_gt(nrow(meta), 0)
  expect_false(anyNA(meta$sample_id))
  expect_equal(sum(duplicated(meta[, c("sample_id", "seq_type")])), 0)
})

test_that("get_gambl_metadata keeps one DNA sample per biopsy by default", {
  local_gambl_test()
  dna <- dplyr::filter(all_gambl_metadata(), seq_type %in% dna_types)
  dupes <- dna |> dplyr::count(patient_id, biopsy_id) |> dplyr::filter(n > 1)
  expect(nrow(dupes) == 0,
         paste(nrow(dupes), "biopsies have >1 DNA sample, e.g.",
               paste(head(dupes$biopsy_id, 5), collapse = ", ")))
})

test_that("get_gambl_metadata prefers genome over capture by default", {
  local_gambl_test()
  biopsies <- pinned_dual_biopsies()
  kept <- dplyr::filter(all_gambl_metadata(), biopsy_id %in% biopsies, seq_type %in% dna_types)
  expect_setequal(kept$biopsy_id, biopsies)
  expect_true(all(kept$seq_type == "genome"))
})

test_that("get_gambl_metadata prefers capture with dna_seq_type_priority = 'capture'", {
  local_gambl_test()
  biopsies <- pinned_dual_biopsies()
  meta <- suppressMessages(get_gambl_metadata(dna_seq_type_priority = "capture"))
  kept <- dplyr::filter(meta, biopsy_id %in% biopsies, seq_type %in% dna_types)
  expect_setequal(kept$biopsy_id, biopsies)
  expect_true(all(kept$seq_type == "capture"))
})

test_that("get_gambl_metadata keeps every sample with collapse_redundancy = FALSE", {
  local_gambl_test()
  expect_warning(suppressMessages(get_gambl_metadata(collapse_redundancy = FALSE)),
                 "collapse_redundancy is set to FALSE")

  full <- all_gambl_metadata(collapse_redundancy = FALSE)
  collapsed <- all_gambl_metadata()
  # Collapsing only removes rows
  missing_rows <- dplyr::anti_join(collapsed, full, by = c("sample_id", "seq_type"))
  expect_equal(nrow(missing_rows), 0)
  # Both DNA samples of each pinned dual biopsy are there
  dual <- dplyr::filter(full, biopsy_id %in% pinned_dual_biopsies(), seq_type %in% dna_types)
  expect_true(all(c("genome", "capture") %in% dual$seq_type))
})

test_that("every pinned sample is in the uncollapsed metadata", {
  local_gambl_test()
  missing_ids <- setdiff(pinned_samples(), all_gambl_metadata(collapse_redundancy = FALSE)$sample_id)
  # If this fails, a pinned sample was removed or renamed: update the fixture
  expect(length(missing_ids) == 0,
         paste("Pinned samples not returned by get_gambl_metadata(collapse_redundancy = FALSE):",
               paste(missing_ids, collapse = ", ")))
})

test_that("pinned samples cover genome, capture and mrna", {
  local_gambl_test()
  # The data tests skip seq_types the pinned samples don't have, so check
  # here that none went missing
  expect_true(all(c("genome", "capture", "mrna") %in%
                    pinned_meta(collapse_redundancy = FALSE)$seq_type))
  expect_true("mrna" %in% pinned_meta()$seq_type)
})
