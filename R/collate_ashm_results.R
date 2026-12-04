#' @title Compute ASHM hypermutation counts for a sample scope.
#'
#' @description Core computation behind `collate_ashm_results()`, extracted
#' so it can also be called directly by [collate_results_db()] for just the
#' subset of samples missing from its cache table. Every `sample_id` present
#' in `sample_table` gets a row back -- including one with `NA` in every
#' `ashm_*` column if it had no hypermutation calls in any of the three
#' regions at all (would otherwise not appear after the group_by/tally
#' below). This matters beyond just column completeness: `collate_results_db()`
#' treats any row present in the cache table as "already computed" and
#' won't retry it on a future run unless explicitly listed in `refresh` --
#' so a sample genuinely lacking calls gets cached as such (NA, skip next
#' time) exactly like one legitimately found to have zero.
#'
#' @param sample_table A data frame with sample_id as a column, scoping
#' which samples to compute for. Must already be filtered to the desired
#' seq_type.
#'
#' @return A data frame with `sample_id`, `ashm_CCND1`, `ashm_BCL2`, `ashm_MYC`.
#'
#' @import dplyr tidyr tibble
#'
#' @keywords internal
#' @noRd
compute_ashm_results_core <- function(sample_table){

  #just annotate BCL2, MYC and CCND1 hypermutation
  regions_df = data.frame(name = c("CCND1","BCL2","MYC"),
  region = c("chr11:69455000-69459900", "chr18:60983000-60989000", "chr8:128747615-128751834"))
  # grch37 merged MAFs have no chr prefix (get_ssm_by_region used to strip it)
  regions_df$region = gsub("^chr", "", regions_df$region)
  # one tabix query for all three regions instead of one per region
  unlisted_df = get_ssm_by_regions(regions_list = regions_df$region,
                                   these_samples_metadata = sample_table,
                                   streamlined = TRUE,
                                   apply_curated_blacklist = FALSE) %>%
    mutate(region_name = regions_df$name[match(region_name, regions_df$region)]) %>%
    dplyr::select(start, sample_id, region_name)

  tallied = unlisted_df %>%
    group_by(sample_id, region_name) %>%
    tally() %>%
    pivot_wider(values_from = n, names_from = region_name, values_fill = 0, names_prefix = "ashm_")

  # every requested sample_id gets a row back, even one absent from tallied
  # entirely (NA ashm_* columns) -- see description above.
  result <- dplyr::select(sample_table, sample_id) %>%
    left_join(tallied, by = "sample_id")

  return(result)
}

#' @title Collate ASHM Results.
#'
#' @description Determine the hypermutation status of a few genes.
#'
#' @details INTERNAL FUNCTION called by [GAMBLR.results::collate_results], not meant for out-of-package usage.
#'
#' @param sample_table A data frame with sample_id as the first column.
#' @param seq_type_filter Filtering criteria, default is genomes.
#'
#' @return Samples table.
#'
#' @import dplyr tidyr tibble
#'
#' @noRd
#'
#' @examples
#' \dontrun{
#'   sample_table = collate_ashm_results(sample_table = sample_table)
#' }
#' @keywords internal
collate_ashm_results = function(sample_table,
                                seq_type_filter = "genome"){

  if(missing(sample_table)){
    sample_table = get_gambl_metadata() %>%
      dplyr::filter(seq_type == seq_type_filter)
      dplyr::select(sample_id, patient_id, biopsy_id)
  }else{
    sample_table = dplyr::filter(sample_table, seq_type == seq_type_filter)
  }

  new_cols <- compute_ashm_results_core(sample_table)
  sample_table = left_join(sample_table, new_cols, by = "sample_id")

  return(sample_table)
}
