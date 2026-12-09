#' @title Mutation counts across sliding windows for multiple regions.
#'
#' @description Obtain a long tidy or wide matrix of mutation counts across
#' sliding windows for multiple regions.
#'
#' @details This function takes a metadata table with `these_samples_metadata`
#' parameter and relies on [GAMBLR.results::calc_mutation_frequency_bin_region]
#' to retrieve mutation counts for sliding windows across one or more regions.
#' Instead of using core results, the user may optionally provide any
#' combination of a maf data frame, existing metadata, or a regions
#' data frame or named vector.
#'
#' @param regions_list Named vector of regions in the format
#' c(name1 = "chr:start-end", name2 = "chr:start-end"). If neither regions
#' nor regions_bed is specified, the function will use GAMBLR aSHM region
#' information.
#' @param regions_bed Data frame of regions with four columns
#' (chrom, start, end, name).
#' @param these_samples_metadata Metadata with at least sample_id column.
#' If not providing a maf data frame, seq_type is also required.
#' @param these_sample_ids Vector of sample IDs. Metadata will be subset to
#' sample IDs present in this vector.
#' @param region_padding Amount to pad the start and end coordinates by.
#' Default 1000.
#' @param projection Genome build the function will operate in.
#' Ensure this matches your provided regions and maf data for correct
#' chr prefix handling. Default "grch37".
#' @param drop_unmutated Whether to drop bins with 0 mutations.
#' If returning a matrix format, this will only drop bins with
#' no mutations in any samples.
#' @param skip_regions Optional character vector of genes to exclude
#' from the default aSHM regions.
#' @param only_regions Optional character vector of genes to include
#' from the default aSHM regions.
#' @param slide_by Slide size for sliding window. Default 100.
#' @param window_size Size of sliding window. Default 500.
#' @param return_format Return format of mutations. Accepted inputs
#' are "long" and "wide". Long returns a data frame of one sample
#' ID/window per row. Wide returns a matrix with one sample ID
#' per row and one window per column. Using the "wide" format will retain
#' all samples and windows regardless of the drop_unmutated or min_count_per_bin
#' parameters. Default is wide.
#' @return A table of mutation counts for sliding windows across
#' one or more regions. May be long or wide.
#'
#' @rawNamespace import(data.table, except = c("last", "first", "between", "transpose"))
#' @import dplyr tidyr tibble
#' @export
#'
#' @examples
#' \dontrun{
#'  #load metadata.
#'  metadata = suppressMessages(get_gambl_metadata())
#'  dlbcl_bl_meta = dplyr::filter(metadata, pathology %in% c("DLBCL", "BL"))
#'
#'  #get ashm regions
#'  some_regions = create_bed_data(GAMBLR.data::grch37_ashm_regions,
#'                                fix_names = "concat",
#'                                concat_cols = c("gene","region"),sep="-")
#'  some_regions
#'  mut_count_matrix <- calc_mutation_frequency_bin_regions(
#'    these_samples_metadata = dlbcl_bl_meta,
#'    regions_bed = some_regions
#'  )
#' }
#'
calc_mutation_frequency_bin_regions <- function(
  regions_list = NULL,
  regions_bed = NULL,
  these_samples_metadata = NULL,
  these_sample_ids = NULL,
  projection,
  region_padding = 1000,
  drop_unmutated = FALSE,
  skip_regions = NULL,
  only_regions = NULL,
  slide_by = 100,
  window_size = 500,
  return_format = "wide"
) {
  if(!missing(regions_bed)){
    if("genomic_data" %in% class(regions_bed)){
      projection = get_genome_build(regions_bed)
    }
  }
  if(missing(projection)){
    stop("Supply the desired genome_build using the projection argument or via regions_bed")
  }
  regions <- process_regions(
    regions_list = regions_list,
    regions_bed = regions_bed,
    region_padding = region_padding,
    skip_regions = skip_regions,
    only_regions = only_regions
  )
  regions_bed <- regions$regions_bed
  regions <- regions$regions_list

  if (
    (str_detect(regions_bed$chrom[1], "chr") & projection == "grch37") |
      (!str_detect(regions_bed$chrom[1], "chr") & projection == "hg38")
  ) {
    stop("chr prefixing status of provided regions and specified projection don't match. ")
  }
  # Harmonize metadata and sample IDs
  if(missing(these_samples_metadata)){
    stop("these_samples_metadata is required")
  }else{
    #drop seq_type that don't have mutations
    these_samples_metadata = dplyr::filter(these_samples_metadata,!seq_type=="mrna")
    these_sample_ids <- these_samples_metadata$sample_id
  }
  
  # Fetch the mutations for all regions at once (one tabix query per seq_type)
  # rather than letting each region below query the merged MAFs separately
  these_samples_metadata = dplyr::filter(these_samples_metadata, seq_type %in% c("genome", "capture"))
  regions_maf = get_ssm_by_regions(
    regions_list = unname(regions),
    these_samples_metadata = these_samples_metadata,
    projection = projection,
    streamlined = FALSE,
    apply_curated_blacklist = FALSE
  )

  # Obtain sliding window mutation frequencies for all regions
  dfs <- lapply(names(regions), function(x) {
    df <- calc_mutation_frequency_bin_region(
      region = regions[x],
      these_samples_metadata = these_samples_metadata,
      maf_data = regions_maf,
      projection = projection,
      drop_unmutated = drop_unmutated,
      slide_by = slide_by,
      window_size = window_size,
      min_count_per_bin = 0,
      return_count = TRUE
    ) %>%
      dplyr::mutate(name = x)
    return(df)
  })


  all <- dplyr::bind_rows(dfs) %>%
    dplyr::distinct(bin, sample_id, .keep_all = TRUE)

  # If none of the samples are mutated, return the mutation frequency df and exit.
  if (max(all$mutation_count) == 0) {
    message("No mutations found in specified regions for specified samples. Exiting. ")
    return(all)
  }

  if (return_format == "wide") {
    # Convert mutation frequency table to a matrix
    all_wide <- all %>%
      dplyr::select(sample_id, mutation_count, bin) %>%
      pivot_wider(
        names_from = bin,
        values_from = mutation_count,
        values_fill = 0
      )
    return(all_wide)
  } else {
    return(all)
  }
}
