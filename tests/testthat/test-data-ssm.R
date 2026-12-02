# Simple somatic mutations, on the pinned samples only

# get_coding_ssm -------------------------------------------------------------

test_that("get_coding_ssm returns coding variants for the requested genomes only", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  maf <- suppressMessages(get_coding_ssm(these_samples_metadata = meta,
                                         projection = "grch37",
                                         this_seq_type = "genome"))

  expect_s3_class(maf, "maf_data")
  expect_genome_build(maf, "grch37")
  expect_gt(nrow(maf), 0)
  expect_true(all(maf$Tumor_Sample_Barcode %in% meta$sample_id))
  expect_true(all(maf$Variant_Classification %in% GAMBLR.helpers::coding_class))
  expect_no_duplicate_variants(maf)
})

test_that("get_coding_ssm drops Silent variants when include_silent = FALSE", {
  local_gambl_test()
  maf <- suppressMessages(get_coding_ssm(these_samples_metadata = pinned_meta("genome"),
                                         this_seq_type = "genome",
                                         include_silent = FALSE))
  expect_false("Silent" %in% maf$Variant_Classification)
})

test_that("get_coding_ssm hg38 projection has chr-prefixed chromosomes", {
  local_gambl_test()
  maf <- suppressMessages(get_coding_ssm(these_samples_metadata = pinned_meta("genome"),
                                         projection = "hg38",
                                         this_seq_type = "genome"))
  expect_genome_build(maf, "hg38")
  expect_gt(nrow(maf), 0)
})

test_that("get_coding_ssm works for capture samples", {
  local_gambl_test()
  meta <- pinned_meta("capture", collapse_redundancy = FALSE)
  maf <- suppressMessages(get_coding_ssm(these_samples_metadata = meta,
                                         this_seq_type = "capture"))
  expect_s3_class(maf, "maf_data")
  expect_true(all(maf$Tumor_Sample_Barcode %in% meta$sample_id))
  expect_no_duplicate_variants(maf)
})

test_that("get_coding_ssm per-sample counts are unchanged for pinned genomes", {
  local_gambl_test()
  maf <- suppressMessages(get_coding_ssm(these_samples_metadata = pinned_meta("genome"),
                                         this_seq_type = "genome"))
  # Changes when the code changes or a pinned sample is reprocessed.
  # Review with testthat::snapshot_review() and commit the _snaps/ update.
  expect_snapshot_value(count_by_sample(maf, "Tumor_Sample_Barcode"), style = "json2")
})

# get_ssm_by_samples / get_ssm_by_sample ------------------------------------

test_that("get_ssm_by_samples returns variants for the requested samples only", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  maf <- suppressMessages(get_ssm_by_samples(these_samples_metadata = meta))

  expect_s3_class(maf, "maf_data")
  expect_genome_build(maf, "grch37")
  expect_true(all(maf$Tumor_Sample_Barcode %in% meta$sample_id))
  expect_no_duplicate_variants(maf)
})

test_that("get_ssm_by_samples respects these_genes", {
  local_gambl_test()
  genes <- c("KMT2D", "CREBBP", "EZH2")
  maf <- suppressMessages(get_ssm_by_samples(these_samples_metadata = pinned_meta("genome"),
                                             these_genes = genes))
  other_genes <- setdiff(unique(maf$Hugo_Symbol), genes)
  expect(length(other_genes) == 0,
         paste0(length(other_genes), " genes not requested were returned, e.g. ",
                paste(head(other_genes, 10), collapse = ", ")))
})

test_that("get_ssm_by_samples ignores mrna rows in mixed metadata", {
  local_gambl_test()
  all_meta <- pinned_meta(collapse_redundancy = FALSE)
  skip_if_not("mrna" %in% all_meta$seq_type, "no pinned mrna samples")
  dna_meta <- pinned_meta(c("genome", "capture"), collapse_redundancy = FALSE)

  mixed <- suppressMessages(get_ssm_by_samples(these_samples_metadata = all_meta))
  dna_only <- suppressMessages(get_ssm_by_samples(these_samples_metadata = dna_meta))
  expect_setequal(maf_keys(mixed), maf_keys(dna_only))
  expect_true(all(mixed$Tumor_Sample_Barcode %in% dna_meta$sample_id))
})

test_that("get_ssm_by_samples agrees with get_ssm_by_sample for one sample", {
  local_gambl_test()
  one <- head(pinned_meta("genome"), 1)
  multi <- suppressMessages(get_ssm_by_samples(these_samples_metadata = one))
  single <- suppressMessages(get_ssm_by_sample(these_samples_metadata = one,
                                               this_sample_id = one$sample_id))
  expect_setequal(maf_keys(multi), maf_keys(single))
})

test_that("coding SSMs are a subset of all SSMs for the same samples", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  coding <- suppressMessages(get_coding_ssm(these_samples_metadata = meta, this_seq_type = "genome"))
  all_ssm <- suppressMessages(get_ssm_by_samples(these_samples_metadata = meta))
  not_in_all <- setdiff(maf_keys(coding), maf_keys(all_ssm))
  expect_equal(head(not_in_all, 5), character(0), info = "coding variants missing from get_ssm_by_samples (first 5)")
})

# get_ssm_by_region(s) -------------------------------------------------------

test_that("get_ssm_by_region returns only variants inside the region", {
  local_gambl_test()
  # BCL2, grch37
  maf <- suppressMessages(GAMBLR.results:::get_ssm_by_region(
    region = "chr18:60796500-60988073",
    these_samples_metadata = pinned_meta("genome"),
    projection = "grch37"))

  expect_s3_class(maf, "maf_data")
  expect_genome_build(maf, "grch37")
  expect_true(all(maf$Chromosome == "18"))
  expect_true(all(maf$Start_Position >= 60796500 & maf$Start_Position <= 60988073))
  expect_true(all(maf$Tumor_Sample_Barcode %in% pinned_samples()))
})

test_that("get_ssm_by_regions matches get_ssm_by_region for a single region", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  region <- "chr18:60796500-60988073"
  one <- suppressMessages(GAMBLR.results:::get_ssm_by_region(region = region,
                                                             these_samples_metadata = meta))
  many <- suppressMessages(get_ssm_by_regions(regions_list = region,
                                              these_samples_metadata = meta,
                                              basic_columns = TRUE))
  expect_setequal(maf_keys(many), maf_keys(one))
})

test_that("get_ssm_by_regions accepts comma-formatted regions", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  plain <- suppressMessages(get_ssm_by_regions(regions_list = "chr18:60796500-60988073",
                                               these_samples_metadata = meta))
  commas <- suppressMessages(get_ssm_by_regions(regions_list = "chr18:60,796,500-60,988,073",
                                                these_samples_metadata = meta))
  expect_gt(nrow(plain), 0)
  expect_setequal(maf_keys(commas), maf_keys(plain))
})
