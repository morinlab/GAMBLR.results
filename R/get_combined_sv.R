#' @title Get Combined SV.
#'
#' @description Retrieve Combined Manta and GRIDSS-derived SVs.
#'
#' @details The bedpe files this function loads were pre-filtered
#' for a minimum VAF of 0.05, and SVs affecting common translocation regions
#' (BCL2, BCL6, MYC, CCND1) were whitelisted (e.g. no VAF filter applied).
#' Therefore if you wish to post-filter the SVs we recommend doing so as needed.
#' Further, the input bedpe file is annotated with oncogenes and superenhancers
#' from naive and germinal centre B-cells.
#' You can subset to events affecting certain loci using the
#' "oncogenes" argument. Try one of the following, similar, functions;
#' [GAMBLR.results::get_manta_sv]
#'
#' @param min_vaf The minimum tumour VAF for a SV to be returned. 
#' Recommended: 0. (default: 0)
#' @param these_samples_metadata a GAMBL metadata frame containing
#' only the samples you want returned
#' @param projection The projection genome build. Default is "grch37".
#' @param oncogenes A character vector of genes commonly involved in translocations.
#' @param these_sample_ids DEPRECATED
#'
#' You may want to include one or more e.g.: c("CCND1", "BCL2","MYC")
#' NOTE: If you are looking for SV affecting oncogenes you are more likely
#' going to want to pass the full output to [GAMBLR.utils::annotate_sv]
#' @param region Optional, region formatted like chrX:1234-5678 (chromosome can be prefixed or not prefixed) instead of specifying chromosome, start and end separately.
#' @param with_metadata Set to TRUE to return a list with the SVs
#' (`sv_data`) and `metadata`: `these_samples_metadata`, all rows kept,
#' with an `sv_available` column (and `all_available`) saying which samples
#' have SV data, so samples without SVs can be told from samples without
#' data. See [annotate_data_availability]. Default FALSE.
#' @param manta_fallback Set to TRUE to fill in genomes that are missing from
#' the combined (GRIDSS + Manta) merge, e.g. because GRIDSS failed or was never
#' run on them, with their calls from the Manta-only merge read by
#' [get_manta_sv]. Only genomes in `these_samples_metadata` (required) that
#' have no rows at all in the combined merge are filled in; genomes in the
#' combined merge keep its calls only. Fallback calls are filtered as
#' `get_manta_sv(min_vaf = manta_min_vaf, min_score = manta_min_score,
#' pass_filters = TRUE)` (and `min_vaf`, if higher), have NA in the
#' combined-only columns (`gridss_name`, `ANNOTATION_*`,
#' `DIST_TO_ANNOTATION_*`), and the result gets an `sv_source` column
#' ("combined" or "manta"). With `with_metadata = TRUE`, `sv_available` then
#' counts a genome in either merge. Default FALSE.
#' @param manta_min_vaf,manta_min_score Filters for the fallback Manta calls,
#' as `min_vaf` and `min_score` of [get_manta_sv]. Defaults 0.05 (the VAF the
#' combined merge was pre-filtered at; it has no VAF filter for SVs at BCL2,
#' BCL6, MYC and CCND1, which the fallback does not reproduce) and 40 (the
#' [get_manta_sv] default).
#' @param blacklist If TRUE (default), drop calls matching GAMBLR.utils'
#'   curated SV blacklist: likely germline SVs or artifacts that appear as
#'   somatic calls in tumour-only genomes (see
#'   [GAMBLR.utils::filter_sv_blacklist()] and
#'   [GAMBLR.utils::find_recurrent_unmatched_svs()]).
#' @return A data frame in a bedpe-like format with additional columns that allow filtering of high-confidence SVs.
#'
#' @import config dplyr readr stringr GAMBLR.helpers
#' @export
#'
#' @examples
#' # lazily get every SV in the table with default quality filters
#' all_sv <- get_combined_sv()
#' dplyr::select(all_sv,1:14)
#' 
#' # get all SVs for just one cohort
#' cohort_meta = suppressMessages(get_gambl_metadata()) %>% 
#'               dplyr::filter(cohort == "DLBCL_cell_lines")
#'
#' some_sv <- get_combined_sv(these_samples_metadata = cohort_meta)
#' dplyr::select(some_sv,1:14)
#' nrow(some_sv)
#' 
#' # get the SVs in a region around MYC
#' # WARNING: This is not the best way to find MYC SVs.
#' # Use annotate_sv on the full SV set instead.
#' myc_region_hg38 = "chr8:127710883-127761821"
#' myc_region_grch37 = "8:128723128-128774067"
#' 
#' hg38_myc_locus_sv <- get_combined_sv(region = myc_region_hg38,
#'                                 projection = "hg38")
#' dplyr::select(hg38_myc_locus_sv,1:14)
#' nrow(hg38_myc_locus_sv)
#' 
#' incorrect_myc_locus_sv <- get_combined_sv(region = myc_region_grch37,
#'                                 projection = "hg38")
#' dplyr::select(incorrect_myc_locus_sv,1:14)
#' nrow(incorrect_myc_locus_sv)
#'
#' # Despite potentially being incomplete, we can nonetheless
#' # annotate these directly for more details
#' annotated_myc_hg38 = suppressMessages(
#'          GAMBLR.utils::annotate_sv(hg38_myc_locus_sv, genome_build = "hg38")
#' )
#' head(annotated_myc_hg38)
#' table(annotated_myc_hg38$partner)
#' # The usual MYC partners are seen here
#' 
#' annotated_myc_incorrect = suppressMessages(
#'          GAMBLR.utils::annotate_sv(incorrect_myc_locus_sv, genome_build = "hg38")
#' )
#' head(annotated_myc_incorrect)
#' table(annotated_myc_incorrect$partner)
#' # The effect of specifying the wrong coordinate is evident
#' 
get_combined_sv <- function(these_samples_metadata,
                            projection = "grch37",
                            oncogenes,
                            region,
                            min_vaf = 0,
                            these_sample_ids,
                            with_metadata = FALSE,
                            manta_fallback = FALSE,
                            manta_min_vaf = 0.05,
                            manta_min_score = 40,
                            blacklist = TRUE) {
  if(manta_fallback){
    if(missing(these_samples_metadata) || is.null(these_samples_metadata)){
      stop("manta_fallback = TRUE needs these_samples_metadata (the genomes to fill in come from it)")
    }
    if(!missing(oncogenes)){
      stop("manta_fallback can't be combined with oncogenes: the Manta merge has no ANNOTATION columns. ",
           "Use GAMBLR.utils::annotate_sv() on the result instead.")
    }
  }
  if(with_metadata){
    if(missing(these_samples_metadata) || is.null(these_samples_metadata)){
      stop("with_metadata = TRUE needs these_samples_metadata")
    }
    return(.with_metadata(match.call(), parent.frame(), "sv_data", function()
      annotate_sv_availability(these_samples_metadata, projection = projection,
                               sv_source = if(manta_fallback) "combined_manta" else "combined")))
  }
  # Handle deprecated parameters
  if (!missing(these_sample_ids)) {
    stop("Parameter `these_sample_ids` is deprecated and will be ignored.
    Please use `these_samples_metadata` instead.")
  }
  if (!missing(region)) {
    region <- gsub(",", "", region)
    split_chunks <- unlist(strsplit(region, ":"))
    chromosome <- split_chunks[1]
    startend <- unlist(strsplit(split_chunks[2], "-"))
    # numeric, so positions aren't compared as text (e.g. 1000000 < "500000")
    qstart <- as.numeric(startend[1])
    qend <- as.numeric(startend[2])
  }

  base_path <- GAMBLR.helpers::check_config_and_value("project_base")
  key = "results_flatfiles$sv_combined$icgc_dart"
  sv_file <- GAMBLR.helpers::check_config_and_value(key)
  if (projection == "hg38") {
    sv_file <- str_replace(sv_file, "--grch37", "--hg38")
  }
  sv_file <- paste0(base_path, sv_file)
  permissions <- file.access(sv_file, 4)
  if (permissions == -1) {
    key = "results_flatfiles$sv_combined$gambl"
    sv_file <- GAMBLR.helpers::check_config_and_value(key)
    sv_file <- paste0(base_path, sv_file)
  }

  # check for missingness
  if (!file.exists(sv_file)) {
    print(paste("missing: ", sv_file))
    message("Cannot find file locally. If working remotely, perhaps you forgot to load your config (see below) or sync your files?")
    message('Sys.setenv(R_CONFIG_ACTIVE = "remote")')
  }

  # read lazily and keep only rows of these samples (and region) straight
  # away, so only the filter columns and the kept rows are loaded, not the
  # whole cohort file
  keep_rows = .sv_row_filter(
    sample_ids = if (!missing(these_samples_metadata)) these_samples_metadata$sample_id else NULL,
    chromosome = if (!missing(region)) chromosome else NULL,
    qstart = if (!missing(region)) qstart else NULL,
    qend = if (!missing(region)) qend else NULL)
  all_sv <- suppressMessages(read_tsv(sv_file,
                                      col_types = "cnncnncnccccnnccncn",
                                      progress = FALSE, lazy = TRUE))
  all_sv <- keep_rows(all_sv)
  all_sv <- all_sv[!is.na(all_sv$VAF) & all_sv$VAF >= min_vaf, , drop = FALSE] %>%
    dplyr::rename(c("VAF_tumour" = "VAF"))

  if (!missing(these_sample_ids)) {
    all_sv <- all_sv %>%
      dplyr::filter(tumour_sample_id %in% these_sample_ids)
  }
  if (!missing(these_samples_metadata)) {
    all_sv <- all_sv %>%
      dplyr::filter(tumour_sample_id %in% these_samples_metadata$sample_id)
  }

  if (!missing(oncogenes)) {
    all_sv <- all_sv %>%
      dplyr::filter(ANNOTATION_A %in% oncogenes | ANNOTATION_B %in% oncogenes)
  }
  # deal with chr prefixes based on the selected projection (if return is to be subset to regions...)
  if (!missing(region)) {
    if (projection == "grch37") {
      if (grepl("chr", chromosome)) {
        chromosome <- gsub("chr", "", chromosome)
      }
    } else if (projection == "hg38") {
      if (!grepl("chr", chromosome)) {
        chromosome <- paste0("chr", chromosome)
      }
    }
    all_sv <- all_sv %>%
      dplyr::filter((CHROM_A == chromosome & START_A >= qstart & START_A <= qend) | (CHROM_B == chromosome & START_B >= qstart & START_B <= qend))
  }

  if (manta_fallback) {
    all_sv$sv_source <- rep("combined", nrow(all_sv))
    # genomes with no rows anywhere in the combined merge (not just in this region)
    in_combined <- .file_samples_or_none(.sv_merged_path("combined", projection), "tumour_sample_id")
    fill_meta <- these_samples_metadata[these_samples_metadata$seq_type %in% "genome" &
                                          !these_samples_metadata$sample_id %in% in_combined, , drop = FALSE]
    if (nrow(fill_meta) > 0) {
      manta_args <- list(these_samples_metadata = fill_meta, projection = projection,
                         min_vaf = max(min_vaf, manta_min_vaf), min_score = manta_min_score,
                         pass_filters = TRUE, verbose = FALSE)
      if (!missing(region)) manta_args$region <- region
      manta_sv <- as.data.frame(do.call(get_manta_sv, manta_args))
      manta_sv <- manta_sv[, intersect(colnames(manta_sv), colnames(all_sv)), drop = FALSE]
      manta_sv$sv_source <- rep("manta", nrow(manta_sv))
      message("manta_fallback: ", length(unique(manta_sv$tumour_sample_id)), " of ", nrow(fill_meta),
              " genomes missing from the combined SV merge filled in from the Manta merge (",
              nrow(manta_sv), " SVs)")
      all_sv <- dplyr::bind_rows(as.data.frame(all_sv), manta_sv)
    }
  }

  all_sv <- all_sv %>%
    mutate(FILTER = "PASS") # i.e all variants returned with get_combined_sv() all have PASS in the FILTER column.
  all_sv = dplyr::arrange(all_sv,CHROM_A,START_A,tumour_sample_id,VAF_tumour)
  all_sv <- create_genomic_data(all_sv, projection)
  # likely germline SVs / artifacts from tumour-only genomes
  if (blacklist) all_sv <- GAMBLR.utils::filter_sv_blacklist(all_sv, projection)
  return(all_sv)
}
