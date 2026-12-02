# Copy number segments, on the pinned samples only

# Segments of one profile (sample + seq_type) must not overlap
overlapping_segments <- function(seg) {
  seg <- as.data.frame(seg)
  group_cols <- intersect(c("ID", "seg_seq_type", "chrom"), names(seg))
  seg <- seg[do.call(order, seg[, c(group_cols, "start")]), ]
  same_group <- c(FALSE, Reduce(`&`, lapply(group_cols, function(col) {
    seg[[col]][-1] == seg[[col]][-nrow(seg)]
  })))
  overlaps <- same_group & c(FALSE, seg$start[-1] < seg$end[-nrow(seg)])
  unique(seg$ID[overlaps])
}

test_that("get_cn_segments returns well-formed segments for the requested genomes", {
  local_gambl_test()
  meta <- pinned_meta("genome")
  seg <- suppressMessages(get_cn_segments(these_samples_metadata = meta,
                                          projection = "grch37",
                                          this_seq_type = "genome"))

  expect_s3_class(seg, "seg_data")
  expect_genome_build(seg, "grch37")
  expect_true(all(c("ID", "chrom", "start", "end", "CN") %in% names(seg)))
  expect_gt(nrow(seg), 0)
  expect_true(all(seg$ID %in% meta$sample_id))
  expect_true(all(seg$start <= seg$end))
  expect_equal(overlapping_segments(seg), character(0))
})

test_that("get_cn_segments hg38 projection has chr-prefixed chromosomes", {
  local_gambl_test()
  seg <- suppressMessages(get_cn_segments(these_samples_metadata = pinned_meta("genome"),
                                          projection = "hg38",
                                          this_seq_type = "genome"))
  expect_genome_build(seg, "hg38")
  expect_gt(nrow(seg), 0)
})

test_that("get_cn_segments labels seq_type when genomes and captures are mixed", {
  local_gambl_test()
  meta <- pinned_meta(c("genome", "capture"))
  skip_if(length(unique(meta$seq_type)) < 2, "pinned samples need both genome and capture")
  seg <- suppressMessages(get_cn_segments(these_samples_metadata = meta))
  expect_true("seg_seq_type" %in% names(seg))
  expect_true(all(seg$seg_seq_type %in% c("genome", "capture")))
})

test_that("get_cn_segments per-sample segment counts are unchanged for pinned genomes", {
  local_gambl_test()
  seg <- suppressMessages(get_cn_segments(these_samples_metadata = pinned_meta("genome"),
                                          this_seq_type = "genome"))
  # Changes when the code changes or a pinned sample is reprocessed.
  # Review with testthat::snapshot_review() and commit the _snaps/ update.
  expect_snapshot_value(count_by_sample(seg, "ID"), style = "json2")
})
