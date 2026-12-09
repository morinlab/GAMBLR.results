#' @title Get MiXCR.
#'
#' @description Retrieve the top (most abundant) MiXCR clone for each BCR and/or TCR chain of each sample.
#'
#' @details For every sample in `these_samples_metadata` and every requested chain
#' (from `chains`, or else all chains of `receptor_type`), the per-sample dominant MiXCR clone table (with glycosylation annotations)
#' is loaded from the 99-outputs directory and the clone with the highest readFraction is kept.
#' Chains with a missing or empty clone file for a sample are skipped. TCR outputs are only
#' generated when requested, so most samples will not have TCR clones.
#'
#' @param these_samples_metadata A metadata table with (at least) sample_id, seq_type and unix_group columns.
#' @param receptor_type Which receptor chains to retrieve. One of "BCR" (IGH, IGK, IGL), "TCR" (TRA, TRB, TRD, TRG) or "both". Default is "BCR". Ignored if `chains` is provided.
#' @param chains Optional vector of specific chains to retrieve, e.g. "IGH" or c("IGH", "IGK"). Overrides `receptor_type`.
#' @param base_path Optional base directory to override project_base from the config.
#' @param num_cores Maximum number of parallel workers used to read the clone files (default: `num_cores` in the GAMBLR config, else 8). Set to 1 to read sequentially.
#' @param verbose Set to TRUE to print the path of each file being read. Default is FALSE.
#'
#' @return A data frame with one row per sample/chain combination with the columns
#' sample_id, seq_type, chain, cloneId, readFraction, bestVHit, bestDHit, bestJHit, bestCHit,
#' num_glycosylation_sites_cdr and potential_ags.
#'
#' @import dplyr readr glue parallel GAMBLR.helpers
#' @export
#'
#' @examples
#' 
#' my_meta = get_gambl_metadata() %>% 
#'  dplyr::filter(seq_type == "mrna", cohort == "DLBCL_DLC")
#' bcr_clones = get_mixcr(these_samples_metadata = my_meta)
#'
#' #BCR and TCR clones
#' all_clones = get_mixcr(these_samples_metadata = my_meta,
#'                        receptor_type = "both")
#' head(all_clones)
#'
#' #only heavy and kappa chain clones
#' igh_igk_clones = get_mixcr(these_samples_metadata = my_meta,
#'                            chains = c("IGH", "IGK"))
#' head(igh_igk_clones)
#'
get_mixcr = function(these_samples_metadata,
                     receptor_type = "BCR",
                     chains,
                     base_path,
                     num_cores = NULL,
                     verbose = FALSE){

  if(missing(these_samples_metadata)){
    stop("Please provide a metadata table with these_samples_metadata")
  }
  bcr_chains = c("IGH", "IGK", "IGL")
  tcr_chains = c("TRA", "TRB", "TRD", "TRG")
  if(missing(chains)){
    receptor_type = match.arg(receptor_type, c("BCR", "TCR", "both"))
    chains = switch(receptor_type,
                    BCR = bcr_chains,
                    TCR = tcr_chains,
                    both = c(bcr_chains, tcr_chains))
  }else{
    chains = unique(toupper(chains))
    invalid_chains = setdiff(chains, c(bcr_chains, tcr_chains))
    if(length(invalid_chains) > 0){
      stop(paste0("Invalid chain(s): ", paste(invalid_chains, collapse = ", "),
                  ". Valid chains are: ", paste(c(bcr_chains, tcr_chains), collapse = ", ")))
    }
  }

  if(missing(base_path)){
    base_path = GAMBLR.helpers::check_config_and_value("project_base")
  }
  clone_template = file.path(base_path,
                              GAMBLR.helpers::check_config_and_value("results_flatfiles$mixcr"))

  sample_groups = these_samples_metadata %>%
    dplyr::select(sample_id, seq_type, unix_group) %>%
    distinct()

  combos = tidyr::expand_grid(sample_groups, chain = chains) %>%
    mutate(clone_path = as.character(glue::glue_data(., clone_template)))

  if(verbose){
    for(clone_path in combos$clone_path[file.exists(combos$clone_path)]){
      message(paste("loading from:", clone_path))
    }
  }
  tasks = lapply(seq_len(nrow(combos)), function(i) as.list(combos[i, ]))
  top_clones = .parallel_lapply(tasks, .read_top_mixcr_clone, num_cores = num_cores)

  failed = vapply(top_clones, function(x){inherits(x, "error")}, logical(1))
  if(any(failed)){
    stop(paste("Failed to read:", paste(combos$clone_path[failed], collapse = ", "),
               "\n", conditionMessage(top_clones[failed][[1]])))
  }
  top_clones = bind_rows(top_clones)
  if(nrow(top_clones) == 0){
    message("No MiXCR clones found for the supplied samples")
    return(tibble::tibble(sample_id = character(), seq_type = character(), chain = character(),
                          cloneId = integer(), readFraction = numeric(), bestVHit = character(),
                          bestDHit = character(), bestJHit = character(), bestCHit = character(),
                          num_glycosylation_sites_cdr = integer(), potential_ags = character()))
  }
  top_clones = top_clones %>%
    mutate(cloneId = as.integer(cloneId),
           num_glycosylation_sites_cdr = as.integer(num_glycosylation_sites_cdr)) %>%
    arrange(sample_id, seq_type, chain)
  return(top_clones)
}

#' Read one MiXCR clone file and keep its top clone (NULL if missing or empty).
#' Self-contained (base R, readr, dplyr only) so it can run in bare parallel workers.
#' @param task List with sample_id, seq_type, chain and clone_path.
#' @noRd
.read_top_mixcr_clone = function(task){
  #file.size is NA for missing files; empty files mean no clones were assembled for that chain
  clone_size = file.size(task$clone_path)
  if(is.na(clone_size) || clone_size == 0){
    return(NULL)
  }
  clones = suppressMessages(readr::read_tsv(task$clone_path,
                                            col_types = readr::cols(.default = "c"),
                                            progress = FALSE))
  if(nrow(clones) == 0){
    return(NULL)
  }
  clones = dplyr::mutate(clones,
                         sample_id = task$sample_id,
                         seq_type = task$seq_type,
                         chain = task$chain,
                         readFraction = as.numeric(readFraction))
  clones = dplyr::slice_max(clones, readFraction, n = 1, with_ties = FALSE)
  dplyr::select(clones, sample_id, seq_type, chain, cloneId, readFraction,
                dplyr::starts_with("best"), num_glycosylation_sites_cdr, potential_ags)
}
