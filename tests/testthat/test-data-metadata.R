test_that("get_gambl_metadata returns one row per sample and seq_type", {
  local_gambl_test()
  meta <- all_gambl_metadata()

  expect_s3_class(meta, "data.frame")
  expect_true(all(c("sample_id", "patient_id", "seq_type", "pathology", "cohort") %in% names(meta)))
  expect_gt(nrow(meta), 0)
  expect_false(anyNA(meta$sample_id))
  expect_equal(sum(duplicated(meta[, c("sample_id", "seq_type")])), 0)
})

test_that("every pinned sample is in the metadata", {
  local_gambl_test()
  missing_ids <- setdiff(pinned_samples(), all_gambl_metadata()$sample_id)
  # If this fails, a pinned sample was removed, renamed, or collapsed away by
  # get_gambl_metadata()'s defaults: update the fixture
  expect(length(missing_ids) == 0,
         paste("Pinned samples not returned by get_gambl_metadata():",
               paste(missing_ids, collapse = ", ")))
})

test_that("pinned samples cover genome, capture and mrna", {
  local_gambl_test()
  # The data tests skip seq_types the pinned samples don't have, so check
  # here that none went missing (e.g. an mrna library collapsed away by
  # get_gambl_metadata's default mrna_collapse_redundancy = TRUE)
  expect_true(all(c("genome", "capture", "mrna") %in% pinned_meta()$seq_type))
})
