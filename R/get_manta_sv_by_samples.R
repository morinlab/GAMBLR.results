#' @title Get Manta SV By Samples.
#'
#' @description Load the manta output for a set of samples.
#'
#' @details This is a convenience wrapper function for [GAMBLR.results::get_manta_sv_by_sample] (and called by [GAMBLR.results::get_manta_sv]).
#' Is this function not what you are looking for? Try one of the following, similar, functions; [GAMBLR.results::get_combined_sv],
#' [GAMBLR.results::get_manta_sv], [GAMBLR.results::get_manta_sv_by_sample]
#'
#' @param these_samples_metadata The only required parameter is a metadata table (data frame) that must contain a row for each sample you want the data from. The additional columns the data frame needs to contain, besides sample_id, are: unix_group, genome_build, seq_type, pairing_status.
#' @param min_vaf The minimum tumour VAF for a SV to be returned. Default value is 0.1.
#' @param min_score The lowest Manta somatic score for a SV to be returned. Default value is 40.
#' @param pass_filters If set to TRUE, only return SVs that are annotated with PASS in the FILTER column. Set to FALSE to keep all variants, regardless if they PASS the filters. Default is TRUE.
#' @param projection The projection of returned calls. Default is grch37.
#' @param verbose Set to FALSE to prevent the path of the requested bedpe file to be printed.
#' @param num_cores Maximum number of parallel workers used to read the bedpe files (default: `num_cores` in the GAMBLR config, else 8). Set to 1 to read sequentially.
#'
#' @return A data frame containing the Manta outputs from all sample_id in these_samples_metadata in a bedpe-like format with additional columns extracted from the VCF column.
#'
#' @import dplyr stringr parallel
#' @export
#'
#' @examples
#' \dontrun{
#' all_sv = get_manta_sv()
#' metadata = get_gambl_metadata()
#' missing_samples = dplyr::anti_join(metadata,
#'   all_sv,
#'   by = c("sample_id" = "tumour_sample_id"))
#'
#' missing_from_merge = get_manta_sv_by_samples(these_samples_metadata = missing_samples, verbose = FALSE)
#' }
#' @keywords internal
get_manta_sv_by_samples = function(these_samples_metadata,
                                   min_vaf = 0.1,
                                   min_score = 40,
                                   pass_filters = TRUE,
                                   projection = "grch37",
                                   verbose = TRUE,
                                   num_cores = NULL){

  #check remote configuration
  remote_session = check_remote_configuration(auto_connect = TRUE)

  #get sample IDs from metadata.
  samples = pull(these_samples_metadata, sample_id)

  #resolve each sample's bedpe path here (this is also where any ssh fetching
  #happens); only the reading and parsing is done by parallel workers
  tasks = list()
  for(this_sample_id in samples){
    this_row = dplyr::filter(these_samples_metadata, sample_id == this_sample_id)
    file_info = .manta_bedpe_path(this_row, remote_session)
    if(verbose){
      message(paste0("Reading ", this_sample_id, " from: ", file_info$bedpe_path))
    }
    if(!file.exists(file_info$bedpe_path)){
      message("DID NOT FIND THE FILE AT THE EXPECTED PATH!!!")
      message(paste0("Skipping ", this_sample_id, " from: ", file_info$bedpe_path))
      next
    }
    tasks[[this_sample_id]] = list(
      path = file_info$bedpe_path,
      need_lift = .manta_need_lift(file_info$genome_build, projection),
      tumour_sample_id = this_sample_id,
      normal_sample_id = file_info$normal_sample_id,
      pair_status = file_info$pairing_status,
      min_vaf = min_vaf,
      min_score = min_score,
      pass_filters = pass_filters
    )
  }

  all_bedpe = .parallel_lapply(tasks, .read_manta_bedpe, num_cores = num_cores, spread = TRUE)

  failed = vapply(all_bedpe, function(x){inherits(x, "error")}, logical(1))
  if(any(failed)){
    stop(paste0("Failed to read the Manta calls for ", names(all_bedpe)[failed][1], ": ",
                conditionMessage(all_bedpe[failed][[1]])))
  }
  for(this_sample_id in names(all_bedpe)[vapply(all_bedpe, is.null, logical(1))]){
    message(paste0("WARNING! No SV calls found in flat-file for: ", this_sample_id))
  }
  all_bedpe = lapply(all_bedpe[!vapply(all_bedpe, is.null, logical(1))],
                     create_genomic_data, projection)

  #un-nest list into long format.
  merged_bedpe = bind_rows(all_bedpe)

  #take out all calls that need to be lifted
  to_be_lifted = merged_bedpe %>%
    dplyr::filter(need_lift == TRUE)

  if(nrow(to_be_lifted) > 0){
    lifted_calls = liftover(data_df = to_be_lifted, target_build = projection)

    #subset calls that does not need a "lift"
    no_lift_needed = merged_bedpe %>%
      dplyr::filter(need_lift == FALSE)

    #combine calls (lifted and not lifted), arrange and sort accordingly, drop temporary column
    merged_bedpe = bind_rows(lifted_calls, no_lift_needed) %>%
      dplyr::select(-need_lift)

  }else{ #if no samples needs to be lifted, just remove the need_lift column
    merged_bedpe = merged_bedpe %>%
      dplyr::select(-need_lift)
  }

  #add chr prefix to the chromosome name for builds that expect it, but only add when necessary
  #hg38 and hg19 (with chr prefix)
  if(projection %in% c("hg38", "hg19")){
    merged_bedpe = merged_bedpe %>%
      dplyr::mutate(CHROM_A = case_when(str_detect(CHROM_A, "chr") ~ CHROM_A, TRUE ~ paste0("chr", CHROM_A))) %>%
      dplyr::mutate(CHROM_B = case_when(str_detect(CHROM_B, "chr") ~ CHROM_B, TRUE ~ paste0("chr", CHROM_B)))
  }

  #grch37 and grch38 (no chr prefix)
  if(projection %in% c("grch37", "grch38")){
    merged_bedpe = merged_bedpe %>%
      dplyr::mutate(CHROM_A = gsub("chr", "", CHROM_A)) %>%
      dplyr::mutate(CHROM_B = gsub("chr", "", CHROM_B))
  }

  #sort data frame
  merged_bedpe = merged_bedpe %>%
    arrange(CHROM_A, CHROM_B, START_A)

  #return merged manta SVs.
  merged_bedpe = create_genomic_data(merged_bedpe,projection)
  return(merged_bedpe)
}
