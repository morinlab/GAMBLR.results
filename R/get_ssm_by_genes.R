

#' @title Get all available SSMs for an arbitrary set of genes
#'
#' @description Retrieve all SSMs from GAMBL for one or more genes using a coordinate-based lookup
#'
#' @details Internally, this function uses gene_to_region to obtain the genomic coordinates for each
#' gene then it uses get_ssm_by_regions to retrieve them all at once (one tabix pull per seq_type).
#' The MAF data returned by this function, unlike get_coding_ssm and get_all_coding_ssm,
#' will include all non-coding variant classes (Intron, 5'UTR, 3'UTR, etc).
#'
#' @param genes Gene symbol for one or more genes
#' @param these_samples_metadata Optional, a metadata table (with sample IDs in a column) to subset the return to.
#' @param drop_silent_outside_ashm_regions Default FALSE. Convenience feature to restrict non-coding variants to aSHM space.
#' @param ashm_regions Optional coordinates defining aSHM space if you don't want to use the default bundled with GAMBLR.data
#' @param blacklist_version "2026-11" (default; the current blacklists) or
#' "2022", to drop the calls the blacklists dropped before the 2026-11
#' audit, for results consistent with earlier analyses. See
#' [apply_blacklist_version].
#' @param expand_by Padding (bp) to expand the tabix pull region around each
#' gene's coordinates before filtering to the gene itself. Default 10000 (a
#' 2x margin over VEP's default 5kb upstream/downstream annotation window),
#' matching GAMBLR.data::assemble_bundled_data.R's GENE_PAD_BP -- without
#' this, real gene-attributed mutations just outside gene_to_region()'s exact
#' span (promoter/UTR/annotation-source discrepancies, e.g. a long first
#' intron) are never fetched in the first place, and the Hugo_Symbol filter
#' below can't recover rows that were never pulled.
#' @param apply_curated_blacklist Filter variants that appear in the curated blacklist as specified under config::get("resources")$curated_blacklist. Default: TRUE. 
#' @param projection Obtain variants projected to this reference (one of grch37 or hg38).
#'
#' @param with_metadata Set to TRUE to return a list with the mutations
#' (`maf_data`) and `metadata`: `these_samples_metadata`, all rows kept,
#' with an `ssm_available` column (and `all_available`) saying which samples
#' have SSM data, so samples without mutations can be told from samples
#' without data. See [annotate_data_availability]. Default FALSE.
#' @return A data frame containing all the MAF data columns (one row per mutation).
#'
#' @import dplyr stringr GAMBLR.helpers
#'
#' @examples
#' \dontrun{
#' dlbcl_meta = get_gambl_metadata() %>%
#'  dplyr::filter(pathology=="DLBCL", seq_type!= "mrna")
#'
#'
#' genes_maf = get_ssm_by_genes(genes = c("EZH2","KMT2D"),these_samples_metadata = dlbcl_meta)
#' genes_maf %>%
#'  dplyr::group_by(Hugo_Symbol,Tumor_Sample_Barcode) %>%
#'  count()
#'
#'  dlbcl_genes = lymphoma_genes %>% filter(DLBCL_Tier==1) %>% pull(Gene)
#'  dlbcl_gene_maf = get_ssm_by_genes(dlbcl_genes,
#'     these_samples_metadata = dlbcl_meta,
#'     drop_silent_outside_ashm_regions = T)
#' }
#'
#' # Not wrapped in \dontrun, so tools/logExampleOutputs_test.R
#' # (devtools::run_examples()) captures and diffs this on every run.
#' # Covers established drivers (EZH2, KMT2D, MYD88) alongside genes whose
#' # real mutations sit outside gene_to_region()'s unpadded span (ID3, FOXO1
#' # -- see expand_by) -- an unexpected drop in these counts flags a
#' # padding/alias regression. Restricted to two frozen cohorts (not all of
#' # get_gambl_metadata()) so counts stay stable as new, unrelated cohorts
#' # are added to GAMBL over time.
#' test_meta = suppressMessages(get_gambl_metadata()) %>%
#'   dplyr::filter(cohort %in% c("DLBCL_GenomeCanada", "DLBCL_cell_lines"),
#'                 seq_type != "mrna")
#' test_genes = c("EZH2", "KMT2D", "MYD88", "ID3", "FOXO1")
#' test_maf = get_ssm_by_genes(genes = test_genes, these_samples_metadata = test_meta)
#' dplyr::count(test_maf, Hugo_Symbol, sort = TRUE)
#'
#' # HIST1H1C was renamed to H1-2 on hg38 (grch37 still uses the old name
#' # natively, so this specifically exercises the hg38 alias-fallback path in
#' # gene_to_region() / GAMBLR.utils::expand_gene_aliases() -- a broken alias
#' # table or fallback would silently return 0 rows here).
#' hist_maf = get_ssm_by_genes(genes = "HIST1H1C", these_samples_metadata = test_meta,
#'                             projection = "hg38")
#' dplyr::count(hist_maf, Hugo_Symbol, sort = TRUE)
#' @export
get_ssm_by_genes = function(genes,
                           these_samples_metadata = NULL,
                           projection = "grch37",
                           ashm_regions,
                           drop_silent_outside_ashm_regions = FALSE,
                           expand_by = 10000,
                           blacklist_version = "2026-11",
                           apply_curated_blacklist = TRUE,
                           verbose = FALSE,
                            with_metadata = FALSE) {
  if(with_metadata){
    if(missing(these_samples_metadata) || is.null(these_samples_metadata)){
      stop("with_metadata = TRUE needs these_samples_metadata")
    }
    return(.with_metadata(match.call(), parent.frame(), "maf_data", function()
      annotate_ssm_availability(these_samples_metadata, projection = projection)))
  }

    if(!missing(ashm_regions)){
      message("ashm data frame provided, will use the contents instead of bundled data")
      ashm_coords = ashm_regions
      colnames(ashm_coords)[c(1:3)]=c("chrom","ashm_region_start","ashm_region_end")
      if(projection == "grch37"){
        ashm_coords = mutate(ashm_coords,chrom = gsub("chr","",chrom))
      }
    }else if(projection == "grch37"){
      ashm_coords = GAMBLR.data::grch37_ashm_regions %>%
        mutate(chrom = gsub("chr","",chr_name)) %>%
        rename(c("ashm_region_start"="hg19_start","ashm_region_end"="hg19_end")) %>% select(-chr_name)
    }else{
      ashm_coords = GAMBLR.data::hg38_ashm_regions %>%
        rename(c("chrom"="chr_name","ashm_region_start"="hg38_start","ashm_region_end"="hg38_end"))
    }
    # Resolve every gene's padded region first, then fetch them all in one
    # get_ssm_by_regions() call: one batch tabix -R pull per seq_type instead
    # of one tabix subprocess (plus config, exclusion-list and file checks)
    # per gene per seq_type, which was slow on networked filesystems.
    these_samples_metadata = filter(these_samples_metadata, seq_type %in% c("genome", "capture"))
    gene_regions = list()
    for(gene in unique(genes)){
        #get gene region first, padded by expand_by so real gene-attributed
        #mutations just outside gene_to_region()'s exact span aren't lost
        #before the Hugo_Symbol filter below even sees them
        gene_region = suppressMessages(gene_to_region(gene,projection=projection,pad_length=expand_by))
        if(is.null(gene_region) || length(gene_region)==0){
          warning(paste0("No coordinates found for gene: ", gene, " skipping..."))
          next
        }
        if(verbose){
          message(paste0("Processing gene: ", gene, " with region: ", gene_region))
        }
        # gene_to_region() resolves `gene` to the right coordinates even if
        # the MAF's Hugo_Symbol uses a different name (e.g. old/new HGNC
        # histone names) for that build, so rows are matched on all of the
        # gene's known aliases, not just the literal input string
        chunks = strsplit(unname(gene_region[1]), "[:-]")[[1]]
        gene_regions[[gene]] = data.frame(gene = gene, region = unname(gene_region[1]),
                                          chrom = chunks[1], start = as.numeric(chunks[2]),
                                          end = as.numeric(chunks[3]),
                                          Hugo_Symbol = unique(GAMBLR.utils::expand_gene_aliases(gene)))
    }
    if(length(gene_regions) == 0){
      stop("No coordinates found for any of the genes")
    }
    gene_regions = do.call("rbind", gene_regions)
    all_ssm_maf = get_ssm_by_regions(regions_list = unique(gene_regions$region),
                                     basic_columns = TRUE,
                                     streamlined = FALSE,
                                     these_samples_metadata = these_samples_metadata,
                                     blacklist_version = blacklist_version,
                                     # curated blacklist applied once, below
                                     apply_curated_blacklist = FALSE,
                                     projection = projection) %>%
      as.data.frame()
    # keep a row if it lies in the padded region of a gene whose aliases
    # include its Hugo_Symbol (what the per-gene pulls did); one row per
    # mutation even if it's in the regions of two requested genes
    chrom_of = function(x) gsub("^chr", "", as.character(x))
    keep = dplyr::inner_join(
      dplyr::mutate(all_ssm_maf[, c("Hugo_Symbol", "Chromosome", "Start_Position", "End_Position")],
                    .row = dplyr::row_number(), .chrom = chrom_of(Chromosome)),
      dplyr::mutate(gene_regions[, c("Hugo_Symbol", "chrom", "start", "end")], .chrom = chrom_of(chrom)),
      by = c("Hugo_Symbol", ".chrom"), relationship = "many-to-many") %>%
      dplyr::filter(Start_Position <= end, End_Position >= start) %>%
      dplyr::pull(.row) %>%
      unique() %>%
      sort()
    all_ssm_maf = all_ssm_maf[keep, , drop = FALSE]
    if(drop_silent_outside_ashm_regions){

      ashm_coords = mutate(ashm_coords,
            ashm_region_start = ashm_region_start - expand_by,
            ashm_region_end = ashm_region_end + expand_by
        )
        coding_ssm_maf = filter(all_ssm_maf,Variant_Classification %in% vc_nonSynonymous)
        silent_ssm_maf = filter(all_ssm_maf,!Variant_Classification %in% vc_nonSynonymous)
        silent_ssm_maf = cool_overlaps(silent_ssm_maf,
        ashm_coords,columns1=c("Chromosome","Start_Position","End_Position"),
        columns2=c("chrom","ashm_region_start","ashm_region_end"))
        all_ssm_maf = bind_rows(silent_ssm_maf,coding_ssm_maf)
    }
  # Apply curated blacklist if requested (default)
  if(apply_curated_blacklist){
    all_ssm_maf = annotate_ssm_blacklist(
        mutations_df = all_ssm_maf, 
        this_seq_type = unique(these_samples_metadata$seq_type), 
        genome_build = projection, 
        use_curated_blacklist = TRUE, 
        verbose = TRUE
      ) %>% 
      select(-blacklist_count)
  }
  all_ssm_maf = create_maf_data(all_ssm_maf, genome_build = projection)
  return(all_ssm_maf)
}
