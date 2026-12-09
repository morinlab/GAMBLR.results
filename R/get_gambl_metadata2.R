#' @title Get GAMBL metadata.
#'
#' @description Return metadata for a selection of samples.
#'
#' @details This function returns metadata for GAMBL samples.
#' This replaces the functionality of the original version, which is still available under the new name [GAMBLR.results::og_get_gambl_metadata].
#' The purpose of this function is to provide the metadata for the non-redundant set of samples from GAMBL, dealing with all
#' types of redundancy caused by samples or biopsies that have data from >1 seq_type (genome or capture), different capture protocols (exome or targeted capture) etc.
#'
#' `sex` is patient-level: it always comes from the GAMBL outcome table
#' (gambl_all_outcomes.tsv, via [GAMBLR.results::get_gambl_outcomes]), which
#' has one value per patient, not from the per-sample metadata, whose rows
#' for one patient can disagree. It's NA for patients without a known sex.
#'
#' @param dna_seq_type_priority The default is "genome" and the only other option is "capture". For duplicate biopsy_id/patient combinations with different seq_type available, prioritize this seq_type and drop the others.
#' @param capture_protocol_priority For duplicate biopsy_id/patient combinations with different seq_type available, prioritize this seq_type and drop the others.
#' @param exome_capture_space_priority A vector specifying how to prioritize exome capture space #TODO: implement and test once examples are available
#' @param dna_preservation_priority Which to prioritize between FFPE and frozen samples from the same biopsy (default: "frozen")
#' @param mrna_collapse_redundancy Default: TRUE. Set to FALSE to obtain all rows for the mrna seq_type including those that would otherwise be collapsed.
#' @param collapse_redundancy Default: TRUE. Set to FALSE to obtain all rows (except bam_available == FALSE) for all seq_types including those that would otherwise be collapsed. 
#' @param also_normals Set to TRUE to force the return of rows where tissue_status is normal (default is to restrict to tumour)
#' @param invert Set to TRUE to force the function to return only the rows that are lost in all the prioritization steps (mostly for debugging)
#' @param include_unavailable Set to TRUE to include samples with `bam_available == FALSE`. Default: FALSE - only samples with `bam_available = TRUE` are retained.
#' @param verbose Set to TRUE for a chatty output (mostly for debugging)
#' @param exclude Specify one or more seq_type to drop from the output. 
#' @param with_outcomes Set to TRUE to add the patient-level outcome columns
#'      of [GAMBLR.results::get_gambl_outcomes] (e.g. OS_YEARS, CODE_OS,
#'      PFS_YEARS, IPI, tx_primary_class), joined by patient_id. Default:
#'      FALSE. `sex` is always included either way (see Details).
#' @param min_corrected_cov Minimum value for the MeanCorrectedCoverage QC
#'      metric for the genome and capture samples. The samples with
#'      MeanCorrectedCoverage below this value will be excluded from the
#'      metadata output. A numeric value is expected. The default is set to 15.
#' This prevents metadata from containing anythong other than the three standard
#' seq_type (genome, capture, mrna). Default setting will exclude "promethION".
#' @param ... Additional arguments
#'
#' @return A data frame with metadata for each biopsy in GAMBL
#'
#' \describe{
#'   \item{compression}{Format of the original data used as input for our analysis pipelines (cram, bam or fastq)}
#'   \item{bam_available}{Whether or not this file was available when last checked.}
#'   \item{patient_id}{The anonymized unique identifier for this patient. For BC samples, this will be Res ID.}
#'   \item{sample_id}{A unique identifier for the sample analyzed.}
#'   \item{seq_type}{The assay type used to produce this data (one of "genome","capture, "mrna", "promethION")}
#'   \item{capture_space}{Unique ID for the capture space, where applicable}
#'   \item{genome_build}{The name of the genome reference the data were aligned to.}
#'   \item{tissue_status}{Whether the sample was atumour or normal.}
#'   \item{cohort}{Name for a group of samples that were added together (usually from a single study), often in the format {pathology}_{cohort_descriptor}.}
#'   \item{library_id}{The unique identifier for the sequencing library.}
#'   \item{pathology}{The diagnosis or pathology for the sample}
#'   \item{time_point}{Timing of biopsy in increasing alphabetical order (A = diagnosis, B = first relapse etc)}
#'   \item{protocol}{General protocol for library construction. e.g. "Ribodepletion", "PolyA", or "Genome"}
#'   \item{ffpe_or_frozen}{Whether the nucleic acids were extracted from a frozen or FFPE sample}
#'   \item{read_length}{The length of reads (required for RNA-seq libraries)}
#'   \item{strandedness}{Whether the RNA-seq librayr construction was strand-specific and, if so, which strand. Required for RNAseq; "positive", "negative", or "unstranded")}
#'   \item{seq_source_type}{Required for RNAseq. Usually the same value as ffpe_or_frozen but sometimes immunotube or sorted cells}
#'   \item{data_path}{Symbolic link to the bam or cram file (not usually relevant for GAMBLR)}
#'   \item{link_name}{Standardized naming for symbolic link (not usually relevant for GAMBLR)}
#'   \item{fastq_data_path}{Symbolic link to the fastq file (not usually relevant for GAMBLR)}
#'   \item{fastq_link_name}{Standardized naming for symbolic link for FASTQ file, if used (not usually relevant for GAMBLR)}
#'   \item{sex}{Sex of the patient ("M", "F" or NA), from the patient-level GAMBL outcome table (see Details).}
#'   \item{unix_group}{Whether a source is external and restricted by data access agreements (icgc_dart) or internal (gambl)}
#'   \item{COO_consensus}{COO status for each tumour based on first NanoString then gneSeq_COO_corrected then published cohort metadata as available. Factor levels: "GCB", "UNCLASS", "ABC"}
#'   \item{DHITsig_consensus}{DHITsig status for each tumour based on first NanoString then gneSeq_DZsig as available. Factor levels: "DHITsigPOS", "DHITsig-IND", "DHITsigNEG"}
#'   \item{DZsig_consensus}{DZsig status for each tumour based on first NanoString then gneSeq_DZsig as available. Identical to DHITsig_consensus except using current "DZ" terminology. Factor levels: "DZsigPOS", "DZsig-IND", "DZsigNEG"}
#'   \item{consensus_coo_dhitsig}{Consensus refined COO classification combining COO and DHITsig status. Factor levels: "DHITsig", "GCB", "ABC", "UNCLASS"}
#'   \item{consensus_coo_dzsig}{Consensus refined COO classification combining COO and DZsig status. Identical to consensus_coo_dhitsig except using current "DZ" terminology. Factor levels: "DZ", "GCB", "ABC", "UNCLASS"}
#'   \item{DLBCL90_code_set}{Code set used for DLBCL90 call. One of DLBCL90 DLBCL90v2 DLBCL90v3}
#'   \item{DLBCL90_dlbcl_call}{NanoString DLBCL90 call for the DLBCL subtype}
#'   \item{DLBCL90_dlbcl_score}{NanoString DLBCL90 score for the DLBCL subtype}
#'   \item{DLBCL90_dhitsig_call}{NanoString DLBCL90 call for the DHITsig subtype}
#'   \item{DLBCL90_dhitsig_score}{NanoString DLBCL90 score for the DHITsig subtype}
#'   \item{DLBCL90_pmbl_call}{NanoString DLBCL90 call for the PMBL subtype}
#'   \item{DLBCL90_pmbl_score}{NanoString DLBCL90 score for the PMBL subtype}
#'   \item{gneSeq_LPS_COO}{Raw LPS scores output by gneSeqCOO. }
#'   \item{gneSeq_COO}{COO classifications based on raw gneSeqCOO LPS values. Values: "GCB", "ABC", "UNCLASS"}
#'   \item{gneSeq_LPS_COO_corrected}{Raw LPS scores output by gneSeqCOO after score correction. }
#'   \item{gneSeq_COO_corrected}{COO classifications based on score corrected gneSeqCOO LPS values. Values: "GCB", "ABC", "UNCLASS"}
#'   \item{gneSeq_LPS_DZsig}{DZsig scores output by gneSeqDZsig. }
#'   \item{gneSeq_DZsig}{DZsig classifications based on gneSeqDZsig LPS values. Values: "DZsigNEG", "DZsigPOS", "DZsig-IND"}
#'   \item{gneSeq_refined_COO}{Refined COO classification from gneSeq combining COO and DZsig status. Values: "DZsigPOS", "GCB", "ABC", "UNCLASS"}
#'   \item{gneSeq_refined_COO_corrected}{Refined COO classification from gneSeq combining COO and DZsig status. Values: "DZsigPOS", "GCB", "ABC", "UNCLASS"}
#'   \item{myc_ba}{Result from breakapart FISH for MYC locus}
#'   \item{myc_cn}{Result from copy number FISH for MYC locus}
#'   \item{bcl2_ba}{Result from breakapart FISH for BCL2 locus}
#'   \item{bcl2_cn}{Result from copy number FISH for BCL2 locus}
#'   \item{bcl6_ba}{Result from breakapart FISH for BCL6 locus}
#'   \item{bcl6_cn}{Result from copy number FISH for BCL6 locus}
#'   \item{time_since_diagnosis_years}{TODO}
#'   \item{relapse_timing}{TODO}
#'   \item{dtbx}{TODO. OR REMOVE?}
#'   \item{dtdx}{TODO. OR REMOVE?}
#'   \item{lymphgen_no_cnv}{TODO}
#'   \item{lymphgen_with_cnv}{TODO}
#'   \item{lymphgen_cnv_noA53}{TODO}
#'   \item{lymphgen_wright}{The LymphGen call for this sample from Wright et all (if applicable)}
#'   \item{fl_grade}{TODO}
#'   \item{transformation}{Transformation status of the biopsy, from the patient-level
#'     gambl_transformation_status.tsv (BC Cancer patients; NA elsewhere): "de novo" (a lymphoma from a patient
#'     who never transformed; the pathology column says which, e.g. de novo DLBCL or an FL that never
#'     transformed), "pre-transformation" (an indolent biopsy, e.g. FL, before the patient's first aggressive
#'     biopsy), "transformed" (an aggressive biopsy, e.g. DLBCL, of a patient who transformed) or
#'     "post-transformation" (an indolent biopsy after transformation). NA for other entities and for indolent
#'     biopsies that can't be ordered.}
#'   \item{relapse}{TODO}
#'   \item{ighv_mutation_original}{TODO}
#' }
#'
#' @import config dplyr tidyr readr DBI GAMBLR.helpers GAMBLR.utils
#' @export
#'
#' @examples
#' #basic usage
#' my_metadata = suppressMessages(get_gambl_metadata())
#' dplyr::group_by(my_metadata,pathology,seq_type) %>% dplyr::count()
#' 
#' meta <- get_gambl_metadata()  
#' schmitz <- dplyr::filter(meta, cohort == "dlbcl_schmitz", seq_type == "capture")  
#' table(schmitz$COO_consensus, schmitz$consensus_coo_dzsig, useNA = "ifany")  
#' 
#' \dontrun{
#'   # Rarely needed but can be useful for some applications:
#'   # override default filters and request metadata for samples
#'   # other than tumour genomes,
#'   #e.g. also get the normals
#'   tumour_and_normal_metadata = get_gambl_metadata(also_normals = TRUE))
#' 
#'   # prioritize exome results over genome results
#'   non_redundant_genome_and_capture = get_gambl_metadata(dna_seq_type_priority = "capture")
#'}
get_gambl_metadata = function(dna_seq_type_priority = "genome",
                               capture_protocol_priority = "Exome",
                               dna_preservation_priority = "frozen",
                               exome_capture_space_priority = c("agilent-sureselect-human-all-exon-v7",
                                                                "agilent-sureselect-V5-plus-utr",
                                                                "idt-xgen-v2-grch37",
                                                                "exome-utr-grch37",
                                                                "exome-utr-grch38",
                                                                "none"),
                               mrna_collapse_redundancy=TRUE,
                               collapse_redundancy = TRUE,
                               also_normals = FALSE,
                               include_unavailable=FALSE,
                               verbose=FALSE,
                               invert=FALSE,
                               exclude = "promethION",
                               min_corrected_cov = 15,
                               with_outcomes = FALSE,
                              ...){
  # arguments only the original function has (not those both have, e.g. with_outcomes)
  og_only_args = setdiff(formalArgs(og_get_gambl_metadata), formalArgs(sys.function()))
  if(any(names(match.call(expand.dots = TRUE)) %in% og_only_args)){
    args_match = names(match.call(expand.dots = TRUE))[which(names(match.call(expand.dots = TRUE)) %in% og_only_args)]
    message("one or more arguments for the original get_gambl_metadata detected, reverting to that function")
    print("THE CODE THAT CAUSED THIS SHOULD BE FIXED TO USE THE NEW FUNCTION")
    print(args_match)
    return(og_get_gambl_metadata(...))
  }
  dropped_rows = list()
  check_remote_configuration()
  #this needs to be in any function that reads files from the bundled GAMBL outputs synced by Snakemake

  base = check_config_and_value("repo_base")
  sample_flatfile = paste0(base,
    check_config_and_value("table_flatfiles$samples"))
  sample_meta = suppressMessages(read_tsv(sample_flatfile,
                                          guess_max = 100000,
                                          progress = FALSE))



  biopsy_flatfile = paste0(base,
    check_config_and_value("table_flatfiles$biopsies"))
  biopsy_meta = suppressMessages(read_tsv(biopsy_flatfile,
                                          guess_max = 100000,
                                          progress = FALSE))



  # We virtually always want to remove samples without bam_available == TRUE
  # Only keep these if the user specifies to include them
  if(!include_unavailable){
    sample_meta = dplyr::filter(sample_meta, bam_available %in% c(1, "TRUE"))
  }

  sample_meta_normal =  sample_meta %>%
    dplyr::filter(tissue_status == "normal")

  sample_meta_tumour =  sample_meta %>%
    dplyr::filter(tissue_status != "normal")

  massage_tumour_metadata = function(tumour_metadata){
    #check that capture samples have a protocol, fill in missing values and warn about it
    num_missing_protocol = filter(tumour_metadata,
                                  seq_type=="capture",is.na(protocol)) %>% nrow()
    message(paste(num_missing_protocol,
                 "capture samples are missing a value for protocol. Assuming Exome."))
    tumour_metadata = mutate(tumour_metadata,
                             protocol=case_when(seq_type == "capture" & is.na(protocol) ~ "Exome",
                                                                seq_type == "genome" & is.na(protocol) ~ "Genome",
                                                                TRUE ~ protocol))
    return(tumour_metadata)
  }
  sample_meta_tumour = massage_tumour_metadata(sample_meta_tumour)

  #currently this function just nags the user
  check_biopsy_metadata = function(tumour_metadata){
    base = check_config_and_value("repo_base")
    flatfile = paste0(base, 
      check_config_and_value("table_flatfiles$biopsies"))
    b_meta = suppressMessages(read_tsv(flatfile, guess_max = 100000, progress = FALSE))
    #sanity check biopsy_metadata contents
    missing_biopsies = filter(tumour_metadata,!biopsy_id %in% b_meta$biopsy_id) %>% select(sample_id,biopsy_id,cohort,pathology)
    n_missing_biopsies = nrow(missing_biopsies)
    if(n_missing_biopsies>0){
      message(paste(n_missing_biopsies,"biopsies are missing from the biopsy metadata. This should be fixed!"))
      cohorts_missing = unique(missing_biopsies$cohort)
      message(paste("affected cohorts: ", paste(cohorts_missing,collapse=",")))
    }
    #compare the shared columns for consistency and warn about any inconsistencies
    combined_meta = left_join(tumour_metadata,b_meta,by=c("patient_id","biopsy_id"))
    pathology_discrepancies = filter(combined_meta,pathology.x != pathology.y)
    num_path = nrow(pathology_discrepancies)
    time_point_discrepancies = filter(combined_meta,time_point.x != time_point.y)
    num_time_point = nrow(time_point_discrepancies)
    if(num_path>0){
      message(paste(num_path, "biopsies with discrepancies in the pathology field. This should be fixed!"))
      if(verbose){
        dplyr::select(pathology_discrepancies,biopsy_id,patient_id,pathology.x,pathology.y) %>% print()
      }
    }
    if(num_time_point>0){
      message(paste(num_time_point, "biopsies with discrepancies in the time_point field. This should be fixed!"))
      if(verbose){
        dplyr::select(time_point_discrepancies,biopsy_id,patient_id,time_point.x,time_point.y) %>% print()
      }
    }

  }

  check_biopsy_metadata(sample_meta_tumour)

  sample_meta_rna = filter(sample_meta,seq_type == "mrna") #includes some normals
  if(!collapse_redundancy) {
    mrna_collapse_redundancy = FALSE
    warning("collapse_redundancy is set to FALSE. Will not collapse any rows of metadata for DNA or RNA seq_types.")
  }
  if(mrna_collapse_redundancy){
    sample_subset_rna = check_gene_expression(verbose=verbose) %>% select(-protocol,-cohort,-ffpe_or_frozen)
    sample_meta_rna_dropped = suppressMessages(anti_join(sample_meta_rna,sample_subset_rna))
    sample_meta_rna_kept = suppressMessages(inner_join(sample_meta_rna,sample_subset_rna))
    dropped_rows[["mrna"]] = sample_meta_rna_dropped
  }else{
    sample_meta_rna_kept = sample_meta_rna
  }

  sample_meta_tumour_dna = sample_meta_tumour %>%
    dplyr::filter(seq_type %in% c("genome","capture", "promethION")) %>%
    dplyr::filter(!seq_type %in% exclude)

  sample_meta_normal_dna = sample_meta_normal %>%
    dplyr::filter(seq_type %in% c("genome","capture", "promethION")) %>%
    dplyr::filter(!seq_type %in% exclude)


  #helper function to prioritize systematically on the values in a column specified by column_name
  prioritize_metadata_column = function(metadata,grouping_column_name,priority_column_name,priority_value){
    #ALWAYS group by patient_id, biopsy_id
    original = nrow(metadata)
    if(missing(grouping_column_name)){
      dupes = group_by(metadata, patient_id, biopsy_id) %>% tally() %>% filter(n>1)
    }else{
      dupes = group_by(metadata, patient_id, biopsy_id,{{grouping_column_name}}) %>% tally() %>% filter(n>1)
    }

    if(missing(grouping_column_name)){
      collapsed = mutate(metadata,priority=ifelse({{priority_column_name}}==priority_value,1,2)) %>%
        group_by( patient_id, biopsy_id) %>%
        arrange(priority,sample_id,.by_group = T) %>%  #arrange on sample_id for the rare case of >1 sample ID from the same biopsy
        slice_head(n=1)
    }else{
      collapsed = mutate(metadata,priority=ifelse({{priority_column_name}}==priority_value,1,2)) %>%
        group_by( patient_id, biopsy_id,{{grouping_column_name}}) %>%
        arrange(priority,sample_id,.by_group=T) %>%
        slice_head(n=1) %>%
        ungroup()
    }
    now = nrow(collapsed)
    if(verbose){
      message(paste("started with ",original,"rows and now have ",now))
    }
    #collapsed = select(collapsed,-priority)
    return(ungroup(collapsed))
  }
  sample_meta_tumour_dna_capture = filter(sample_meta_tumour_dna,seq_type=="capture")

  sample_meta_tumour_dna_genome = filter(sample_meta_tumour_dna,seq_type=="genome")

  sample_meta_tumour_dna_promethion = filter(sample_meta_tumour_dna,seq_type=="promethION")

  #prioritize within the genome seq_type (drop any FFPE where we have a frozen)
  if(verbose){
    message(paste("prioritizing",dna_preservation_priority))
  }
  sample_meta_tumour_dna_genome_kept = prioritize_metadata_column(sample_meta_tumour_dna_genome,
                                                                  priority_column_name = ffpe_or_frozen,
                                                                  priority_value = dna_preservation_priority)

  sample_meta_tumour_dna_genome_dropped = filter(sample_meta_tumour_dna_genome,!sample_id %in% sample_meta_tumour_dna_genome_kept$sample_id)
  dropped_rows[["tumour_genome"]] = sample_meta_tumour_dna_genome_dropped

  #prioritize within the capture seq_type
  if(verbose){
    message(paste("prioritizing",capture_protocol_priority, "for the capture protocol"))
  }
  sample_meta_tumour_dna_capture_kept = prioritize_metadata_column(sample_meta_tumour_dna_capture,
                                                                   seq_type,
                                                                   protocol,
                                                                   capture_protocol_priority)

  sample_meta_tumour_dna_capture_dropped = suppressMessages(anti_join(sample_meta_tumour_dna_capture,sample_meta_tumour_dna_capture_kept)) %>% unique()
  dropped_rows[["tumour_capture"]] = sample_meta_tumour_dna_capture_dropped

  #prioritize across the DNA seq_types using dna_seq_type_priority paraameter
  sample_meta_tumour_dna = bind_rows(sample_meta_tumour_dna_genome,sample_meta_tumour_dna_capture_kept)

  if(verbose){
    message(paste("prioritizing",dna_seq_type_priority, "for tumours"))
  }
  sample_meta_tumour_dna_kept = prioritize_metadata_column(sample_meta_tumour_dna,
                                                           priority_column_name=seq_type,
                                                           priority_value=dna_seq_type_priority)

  sample_meta_tumour_dna_dropped = suppressMessages(anti_join(sample_meta_tumour_dna,sample_meta_tumour_dna_kept))
  dropped_rows[["tumour_dna"]] = sample_meta_tumour_dna_dropped



  if(invert){
    #give the user back only the metadata rows that would otherwise be suppressed/dropped by the function
    all_dropped = do.call("bind_rows",dropped_rows) %>% unique()
    if(verbose){
      message("Overview of samples dropped due to redundancy/prioritization")
      group_by(all_dropped,seq_type) %>% tally() %>% print()
    }
    return(all_dropped)
  }
  #remove redundant columns before joining, preferring the values in gambl_samples_available
  biopsy_meta = select(biopsy_meta,-time_point,-pathology,-EBV_status_inf)

  if(!collapse_redundancy){
    all_meta_kept <- bind_rows(
      sample_meta_tumour %>%
        dplyr::filter(seq_type %in% c("genome","capture", "promethION")) %>%
        dplyr::filter(!seq_type %in% exclude),
      sample_meta_rna_kept
      ) %>% 
      left_join(biopsy_meta, by = c("patient_id", "biopsy_id"))
      sample_meta_normal_dna <- sample_meta_normal %>%
          dplyr::filter(seq_type %in% c("genome","capture", "promethION")) %>%
          dplyr::filter(!seq_type %in% exclude)  
      col_sample_meta_normal_dna_rna_kept = sample_meta_normal_dna %>%
        dplyr::select(patient_id, sample_id, seq_type, genome_build) %>% as.data.frame() %>%
        dplyr::rename("normal_sample_id" = "sample_id")
  } else{
    all_meta_kept = bind_rows(sample_meta_tumour_dna_kept, filter(sample_meta_rna_kept,tissue_status=="tumour")) %>%
      ungroup() %>% select(-priority, -mrna_sample_id)
    all_meta_kept = bind_rows(all_meta_kept, sample_meta_tumour_dna_promethion)
    all_meta_kept = left_join(all_meta_kept,biopsy_meta,by=c("patient_id","biopsy_id"))
    sample_meta_normal_dna_rna_kept = bind_rows(sample_meta_normal,
                                              filter(sample_meta_rna_kept,tissue_status=="normal"))
    col_sample_meta_normal_dna_rna_kept = sample_meta_normal_dna_rna_kept %>%
      dplyr::select(patient_id, sample_id, seq_type, genome_build) %>% as.data.frame() %>%
      dplyr::rename("normal_sample_id" = "sample_id")
  }

  
  all_meta_kept = GAMBLR.utils::tidy_lymphgen(all_meta_kept,
                                         lymphgen_column_in = "lymphgen_cnv_noA53",
                                         lymphgen_column_out = "lymphgen",
                                         relevel=TRUE)

  
  all_meta_kept = left_join(all_meta_kept,
                            col_sample_meta_normal_dna_rna_kept,
                            by=c("patient_id", "seq_type","genome_build")) %>%
    mutate(
      pairing_status = case_when(
        is.na(normal_sample_id) ~ "unmatched",
        TRUE ~ "matched"
      ),
      Tumor_Sample_Barcode = sample_id
      )

  # Tidy DHITsig_consensus and create DZsig_consensus column
  all_meta_kept <- all_meta_kept %>%
    dplyr::select(-matches("PRPS")) %>% 
    dplyr::mutate(DHITsig_consensus = case_when(
      DHITsig_consensus == "NEG" ~ "DHITsigNEG",
      DHITsig_consensus == "POS" ~ "DHITsigPOS",
      DHITsig_consensus == "UNCLASS" ~ "DHITsig-IND",
      DHITsig_consensus == "DHITsigNeg" ~ "DHITsigNEG",
      DHITsig_consensus == "DHITsigPos" ~ "DHITsigPOS", 
      TRUE ~ DHITsig_consensus
    )) %>% 
    dplyr::mutate(DHITsig_consensus = factor(DHITsig_consensus, levels = c("DHITsigPOS", "DHITsig-IND", "DHITsigNEG"))) %>%
    dplyr::mutate(DZsig_consensus = factor(str_replace(DHITsig_consensus, "DHITsig", "DZsig"), levels = c("DZsigPOS", "DZsig-IND", "DZsigNEG")))
  
  # Tidy refined COO consensus_coo_dhitsig column and create consensus_coo_dzsig column
  all_meta_kept <- all_meta_kept %>%
    dplyr::mutate(consensus_coo_dhitsig = case_when(
      !pathology %in% c(
        "DLBCL", 
        "COM", 
        "COMFL", 
        "DLBCL-BL-like", 
        "DLBCL_ALK", 
        "DLBCL_CNS_relapse", 
        "DLBCL_extranodal", 
        "DLBCL_testicular",
        "HGBL", 
        "HGBL-DH-BCL2", 
        "HGBL-NOS", 
        "NS1", 
        "NS2", 
        "PCNSL", 
        "PMBCL", 
        "UNSPECIFIED"
      ) ~ NA,
      COO_consensus == "ABC" ~ COO_consensus,
      DHITsig_consensus == "DHITsigPOS" ~ "DHITsig",
      COO_consensus == "Unclassified" ~ "UNCLASS",
      !is.na(COO_consensus) ~ COO_consensus
      )) %>%
    dplyr::mutate(consensus_coo_dhitsig = factor(consensus_coo_dhitsig, levels = c("DHITsig", "GCB", "UNCLASS", "ABC"))) %>% 
    dplyr::mutate(consensus_coo_dzsig = factor(str_replace_all(consensus_coo_dhitsig, "DHITsig", "DZ"), levels = c("DZ", "GCB", "UNCLASS", "ABC")))
  
  
  
    if(also_normals){
    # add normals to the data frame
        all_meta_kept = bind_rows(all_meta_kept,sample_meta_normal_dna,filter(sample_meta_rna_kept,tissue_status=="normal")) %>% select(-any_of(c("priority", "mrna_sample_id")))
    }
    
    # Add QC and filter out samples with low coverage
    all_meta_kept <- collate_qc_results(
        all_meta_kept
    ) %>%
        filter(
            coalesce(MeanCorrectedCoverage >= min_corrected_cov, TRUE)
        )

    all_meta_kept <- add_patient_outcomes(all_meta_kept, with_outcomes = with_outcomes)

    return(all_meta_kept)

}

# Patient-level columns from the GAMBL outcome table: always sex (replacing the per-sample value, in place), and
# with with_outcomes = TRUE the outcome columns too. Joined by patient_id only, so a column in both tables can't
# become a join key. Stops if the GAMBL repo's outcome table predates patient-level sex (the code is newer than the
# data), and warns about patients whose samples have a sex but who are missing from the table (it needs
# regenerating with src/metadata/tidy_outcomes_metadata.R).
add_patient_outcomes = function(metadata, with_outcomes = FALSE){
  outcomes = get_gambl_outcomes()
  if(!"sex_source" %in% colnames(outcomes)){
    stop("The outcome table in your GAMBL repo (", check_config_and_value("table_flatfiles$outcomes"),
         " under repo_base ", check_config_and_value("repo_base"), ") predates patient-level sex, which this ",
         "version of GAMBLR.results requires (get_gambl_metadata() takes sex from that table). Update your GAMBL ",
         "clone (git pull) so the table has a sex_source column, then try again.", call. = FALSE)
  }
  sample_sex = standardize_sex(metadata$sex)
  missing = unique(metadata$patient_id[!is.na(sample_sex) & !metadata$patient_id %in% outcomes$patient_id])
  if(length(missing) > 0){
    warning(length(missing), " patient(s) with a sex in the sample metadata are missing from the outcome table, ",
            "so their sex is NA (e.g. ", paste(utils::head(missing, 5), collapse = ", "), "). The outcome table ",
            "needs regenerating in the GAMBL repo (src/metadata/tidy_outcomes_metadata.R).", call. = FALSE)
  }
  metadata$sex = outcomes$sex[match(metadata$patient_id, outcomes$patient_id)]
  if(with_outcomes){
    outcome_cols = dplyr::select(outcomes, -sex, -dplyr::any_of(setdiff(colnames(metadata), "patient_id")))
    metadata = dplyr::left_join(metadata, outcome_cols, by = "patient_id")
  }
  metadata
}
