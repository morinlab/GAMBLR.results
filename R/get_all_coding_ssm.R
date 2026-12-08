#' @title Get all Coding SSMs
#'
#' @description Retrieve all coding SSMs from GAMBL in MAF-like format,
#' regardless of seq_type.
#'
#' @details Effectively retrieve coding SSM calls from one or all DNA seq_type.
#' For additional optional arguments, see [GAMBLR.results::get_coding_ssm]

#' @param these_samples_metadata Supply a metadata table containing the
#' sample/seq_type combinations you want. 
#' @param include_silent If set to TRUE, silent/synonymous mutations in the
#' coding regions will also be returned. Default is FALSE.
#' @param apply_curated_blacklist Filter variants that appear in the curated blacklist as specified under config::get("resources")$curated_blacklist. Default: TRUE. 
#' @param ... Additional arguments passed to get_coding_ssm, e.g.
#' `these_genes` to read only those genes' mutations (filtered while each
#' MAF is read, so the whole MAF is never in memory), `augmented`,
#' `min_read_support` or `blacklist_version`.
#'
#' @param coding_in_either_build Set to TRUE to also return mutations that
#' the other genome build's annotation calls coding but this build's doesn't
#' (default FALSE). Every GAMBL call exists in both builds, but each build
#' annotates it on its own transcripts, so a coding change in one build can be
#' "Intron" or "RNA" in the other: in grch37, MAP3K14's coding changes fall on
#' a non-coding transcript, and in hg38, CSNK2B's Q201* is intronic in a
#' read-through transcript. The other build's coding MAF is read for the same
#' samples, its mutations missing from this build's are lifted over
#' ([GAMBLR.utils::liftover]) and added, keeping the other build's annotation.
#' A `coding_in_build` column says which build's annotation calls each row
#' coding. Use it where position matters more than annotation, e.g. for
#' [GAMBLR.utils::run_dndscv], which annotates mutations itself. Mutations
#' that don't lift over are left out.
#' @param with_metadata Set to TRUE to return a list with the mutations
#' (`maf_data`) and `metadata`: `these_samples_metadata`, all rows kept,
#' with an `ssm_available` column (and `all_available`) saying which samples
#' have SSM data, so samples without mutations can be told from samples
#' without data. See [annotate_data_availability]. Default FALSE.
#' @return A data frame containing all the MAF data columns (one row per
#' mutation).
#'
#' @import dplyr tidyr GAMBLR.helpers
#' @export
#'
#' @examples
#' my_meta = suppressMessages(get_gambl_metadata())
#' maf_all_seqtype = get_all_coding_ssm(my_meta)
#' 
#' table(maf_all_seqtype$maf_seq_type)
#' 
#' # most common mutations by gene and Variant_Classification
#' dplyr::group_by(maf_all_seqtype,Hugo_Symbol,Variant_Classification) %>%
#'   dplyr::count() %>%
#'   dplyr::arrange(desc(n))
#'
#' # only some genes, read without holding the whole MAF in memory
#' maf_some_genes = get_all_coding_ssm(my_meta, these_genes = c("MYD88", "CD79B", "EZH2"))
get_all_coding_ssm = function(these_samples_metadata = NULL,
                              include_silent=FALSE,
                              apply_curated_blacklist=TRUE, 
                              with_metadata = FALSE,
                              coding_in_either_build = FALSE,
                              ...){
  if(with_metadata){
    if(missing(these_samples_metadata) || is.null(these_samples_metadata)){
      stop("with_metadata = TRUE needs these_samples_metadata")
    }
    return(.with_metadata(match.call(), parent.frame(), "maf_data", function()
      annotate_ssm_availability(these_samples_metadata, source = "cds",
                                projection = if(is.null(list(...)$projection)) "grch37" else list(...)$projection,
                                augmented = !isFALSE(list(...)$augmented))))
  }
  if(missing(these_samples_metadata)){
    stop("these_samples_metadata is required")
  }
  if(isTRUE(coding_in_either_build)){
    args = list(...)
    projection = if(is.null(args$projection)) "grch37" else args$projection
    other = if(projection == "grch37") "hg38" else "grch37"
    this_maf = get_all_coding_ssm(these_samples_metadata, include_silent = include_silent,
                                  apply_curated_blacklist = apply_curated_blacklist, ...)
    args$projection = other
    other_maf = do.call(get_all_coding_ssm, c(list(these_samples_metadata = these_samples_metadata,
                                                   include_silent = include_silent,
                                                   apply_curated_blacklist = apply_curated_blacklist), args))
    this_df = as.data.frame(this_maf)
    this_df$coding_in_build = rep(projection, nrow(this_df))
    key = function(d) paste(d$Tumor_Sample_Barcode, sub("^chr", "", d$Chromosome), d$Start_Position,
                            d$Reference_Allele, d$Tumor_Seq_Allele2)
    added = 0
    if(nrow(other_maf)){
      lifted = suppressMessages(GAMBLR.utils::liftover(data_df = as.data.frame(other_maf), mode = "maf",
                                                       target_build = projection))
      lifted$Chromosome = as.character(lifted$Chromosome)
      lifted$Chromosome = if(projection == "hg38") paste0("chr", sub("^chr", "", lifted$Chromosome))
                          else sub("^chr", "", lifted$Chromosome)
      lifted = lifted[!key(lifted) %in% key(this_df), intersect(colnames(this_df), colnames(lifted)), drop = FALSE]
      lifted$coding_in_build = rep(other, nrow(lifted))
      added = nrow(lifted)
      this_df = dplyr::bind_rows(this_df, lifted)
    }
    message("coding_in_either_build: added ", added, " mutation(s) coding only in the ", other, " annotation")
    return(GAMBLR.utils::create_maf_data(this_df, projection))
  }
  these_samples_metadata = dplyr::filter(these_samples_metadata,
                                         seq_type!="mrna")
  seq_types_in_metadata = unique(these_samples_metadata$seq_type)
  if("capture" %in% seq_types_in_metadata){
    capture_ssm = suppressWarnings(suppressMessages(get_coding_ssm(these_samples_metadata = 
                                 dplyr::filter(these_samples_metadata,
                                               seq_type=="capture"),
                               this_seq_type = "capture",
                               include_silent = include_silent, 
                               apply_curated_blacklist=apply_curated_blacklist,
                               ...))) 
  }
  if("genome" %in% seq_types_in_metadata){
    genome_ssm = suppressWarnings(suppressMessages(get_coding_ssm(these_samples_metadata = 
                                dplyr::filter(these_samples_metadata,
                                              seq_type=="genome"),
                              this_seq_type = "genome", 
                              include_silent = include_silent, 
                               apply_curated_blacklist=apply_curated_blacklist,
                              ...)))
     
  }
  if(length(seq_types_in_metadata)>1){
    merged_ssm = bind_genomic_data(capture_ssm,genome_ssm)
    return(merged_ssm)
  }else if("capture" %in% seq_types_in_metadata){
    return(capture_ssm)
  }else if("genome" %in% seq_types_in_metadata){
    return(genome_ssm)
  }
}
