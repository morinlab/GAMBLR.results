# Gene expression, on the pinned samples only
#
# Opt-in: every get_gene_expression() call greps the whole tidy expression
# file, which can take many minutes, so these tests run only when
# GAMBLR_SLOW_TESTS=true.
#
# No snapshots of expression values here: the VST matrix is normalized across
# all RNA-seq samples, so values for the pinned samples change whenever new
# samples are added to GAMBL.

test_genes <- c("MYC", "BCL2", "BCL6", "CD19")

test_that("get_gene_expression returns the requested genes for the requested mrna samples", {
  skip_if_no_slow_tests()
  local_gambl_test()
  meta <- pinned_meta("mrna")
  expr <- suppressMessages(get_gene_expression(these_samples_metadata = meta,
                                               hugo_symbols = test_genes))

  expect_s3_class(expr, "data.frame")
  expect_true(all(test_genes %in% names(expr)))
  expect_true(all(vapply(expr[, test_genes], is.numeric, logical(1))))
  expect_setequal(expr$mrna_sample_id, meta$sample_id)
  expect_equal(sum(duplicated(expr$mrna_sample_id)), 0)
})

test_that("get_gene_expression long format has one row per sample and gene", {
  skip_if_no_slow_tests()
  local_gambl_test()
  meta <- pinned_meta("mrna")
  expr <- suppressMessages(get_gene_expression(these_samples_metadata = meta,
                                               hugo_symbols = test_genes,
                                               format = "long"))

  expect_true(all(expr$Hugo_Symbol %in% test_genes))
  expect_true(all(expr$mrna_sample_id %in% meta$sample_id))
  expect_equal(sum(duplicated(expr[, c("mrna_sample_id", "Hugo_Symbol")])), 0)
})

test_that("get_gene_expression with DNA-only metadata finds RNA-seq from the same biopsies", {
  skip_if_no_slow_tests()
  local_gambl_test()
  # No mrna rows, so the function matches on biopsy_id and patient_id instead
  dna_meta <- pinned_meta(c("genome", "capture"), collapse_redundancy = FALSE)
  expr <- suppressMessages(get_gene_expression(these_samples_metadata = dna_meta,
                                               hugo_symbols = test_genes))

  expect_setequal(expr$mrna_sample_id, pinned_meta("mrna")$sample_id)
  expect_true(all(expr$biopsy_id %in% dna_meta$biopsy_id))
})

test_that("get_gene_expression ensembl_gene_ids and hugo_symbols give the same values", {
  skip_if_no_slow_tests()
  local_gambl_test()
  meta <- pinned_meta("mrna")
  by_hugo <- suppressMessages(get_gene_expression(these_samples_metadata = meta,
                                                  hugo_symbols = "MYC"))
  by_ensg <- suppressMessages(get_gene_expression(these_samples_metadata = meta,
                                                  ensembl_gene_ids = "ENSG00000136997"))
  by_hugo <- by_hugo[order(by_hugo$mrna_sample_id), ]
  by_ensg <- by_ensg[order(by_ensg$mrna_sample_id), ]
  expect_equal(by_ensg$ENSG00000136997, by_hugo$MYC)
})
