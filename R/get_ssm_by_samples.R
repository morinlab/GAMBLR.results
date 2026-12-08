#' @title Get SSM By Samples.
#'
#' @description Get the genome-wide set of mutations for one or more sample including coding and non-coding mutations.
#'
#' @details
#' The user can specify a metadata table (`these_samples_metadata`), subset to the sample IDs of interest.
#' In most situations, this should never need to be run with subset_from_merge = TRUE, which is very inefficient.
#' This function does not scale well to many samples. In most cases, users will actually need either [GAMBLR.results::get_coding_ssm] or [GAMBLR.results::get_ssm_by_region].
#' See [GAMBLR.results::get_ssm_by_sample] for more information.
#'
#' When `subset_from_merge = FALSE`, per-sample MAFs are read in parallel by
#' lightweight worker processes (see `num_cores`).
#' Is this function not what you are looking for? Try one of the
#' related functions; [GAMBLR.results::get_coding_ssm],
#' [GAMBLR.results::get_ssm_by_regions]
#'
#' @param these_samples_metadata Optional metadata table.
#' If provided, it will return SSM calls for the samples in the metadata table.
#' @param tool_name Only supports slms_3 currently.
#' @param flavour One of "clustered" (slms-3, default), "sage", or "legacy"
#' (not currently supported). `subset_from_merge = TRUE` is only available
#' for "clustered" -- "sage" only has individual per-sample files (see
#' [GAMBLR.results::get_ssm_by_sample]), so `subset_from_merge` must be left
#' FALSE (the default) when using it.
#' @param these_genes Optional vector of gene symbols. If provided, only
#' variants whose Hugo_Symbol is in it are returned.
#' @param augmented default: TRUE. Set to FALSE if you instead want
#' the original MAF from each sample for multi-sample patients instead.
#' @param projection Obtain variants projected to this reference
#' (one of grch37 or hg38).
#' @param min_read_support Only returns variants with at least this
#' many reads in t_alt_count (for cleaning up augmented MAFs).
#' @param basic_columns Return first 45 columns of MAF rather than
#' full details. Default is TRUE.
#' @param maf_cols if basic_columns is set to FALSE, the user can
#' specify which columns to be returned within the MAF.
#' This parameter can either be a vector of indexes (integer)
#' or a vector of characters.
#' @param blacklist_version "2026-11" (default; the current blacklists) or
#' "2022", to drop the calls the blacklists dropped before the 2026-11
#' audit, for results consistent with earlier analyses. See
#' [apply_blacklist_version].
#' @param variant_classification_filter Optional character vector of
#' Variant_Classification values to keep (e.g. GAMBLR.helpers::vc_nonSynonymous).
#' When `subset_from_merge = FALSE` (the default), this is passed through to
#' [GAMBLR.results::get_ssm_by_sample] for each sample, where it is used to
#' grep-filter each per-sample MAF before it is parsed (see that function's
#' documentation for details) -- avoiding the cost of materializing every
#' variant for every sample when only a subset of classifications is needed.
#' When `subset_from_merge = TRUE`, an ordinary `dplyr::filter()` is applied
#' after reading the merge (no per-sample grep is possible there). Default
#' NULL returns all variant classifications (original behaviour).
#' @param subset_from_merge Instead of merging individual MAFs,
#' the data will be subset from a pre-merged MAF of samples with
#' the specified this_seq_type.
#' @param apply_curated_blacklist Filter variants that appear in the curated blacklist as specified under config::get("resources")$curated_blacklist. Default: TRUE. 
#' @param engine Specify one of readr or fread_maf (default) to
#' change how the large files are loaded prior to subsetting.
#' You may have better performance with one or the other.
#' @param num_cores Maximum number of parallel workers used to read per-sample
#' MAFs (default: `num_cores` in the GAMBLR config, else 8). Set to 1 to read sequentially.
#' @param this_seq_type Deprecated. Inferred from these_samples_metadata
#' @param these_sample_ids Deprecated. Inferred from these_samples_metadata
#'
#' @param with_metadata Set to TRUE to return a list with the mutations
#' (`maf_data`) and `metadata`: `these_samples_metadata`, all rows kept,
#' with an `ssm_available` column (and `all_available`) saying which samples
#' have SSM data, so samples without mutations can be told from samples
#' without data. See [annotate_data_availability]. Default FALSE.
#' @return A data frame in MAF format.
#'
#' @import dplyr readr tidyr glue parallel GAMBLR.helpers
#' @export
#'
#' @examples
#'
#' my_meta = get_gambl_metadata() %>%
#'             dplyr::filter(sample_id %in% c("HTMCP-01-06-00485-01A-01D",
#'                                                "14-35472_tumorA",
#'                                                "14-35472_tumorB"))
#' sample_ssms = get_ssm_by_samples(these_samples_metadata = my_meta)
#'
#' hg38_ssms = get_ssm_by_samples(projection="hg38",
#'                                these_samples_metadata = my_meta)
#'
#' dplyr::group_by(hg38_ssms,Tumor_Sample_Barcode) %>%
#'   dplyr::count()
#' hg38_ssms_no_aug = get_ssm_by_samples(projection="hg38",
#'                      these_samples_metadata = my_meta,
#'                      augmented= FALSE)
#'
#' dplyr::group_by(hg38_ssms_no_aug,Tumor_Sample_Barcode) %>%
#'   dplyr::count()
#'
#' \dontrun{
#' my_metadata = dplyr::filter(my_metadata, pathology == "FL")
#'
#' sample_ssms = get_ssm_by_samples(these_samples_metadata = my_metadata)
#' }
get_ssm_by_samples = function(these_samples_metadata,
                              tool_name = "slms_3",
                              projection = "grch37",
                              flavour = "clustered",
                              these_genes,
                              min_read_support = 3,
                              basic_columns = TRUE,
                              maf_cols = NULL,
                              variant_classification_filter = NULL,
                              subset_from_merge = FALSE,
                              augmented = TRUE,
                              blacklist_version = "2026-11",
                              apply_curated_blacklist = TRUE,
                              engine = 'fread_maf',
                              these_sample_ids,
                              this_seq_type,
                              with_metadata = FALSE,
                              num_cores = NULL){
  if(with_metadata){
    if(missing(these_samples_metadata) || is.null(these_samples_metadata)){
      stop("with_metadata = TRUE needs these_samples_metadata")
    }
    if(tool_name != "slms_3") stop("with_metadata = TRUE needs tool_name = \"slms_3\"")
    return(.with_metadata(match.call(), parent.frame(), "maf_data", function()
      annotate_ssm_availability(these_samples_metadata, projection = projection, augmented = augmented)))
  }

  if(!missing(this_seq_type) | !missing(these_sample_ids)){
    stop("this_seq_type and these_sample_ids are deprecated. Use these_samples_metadata instead")
  }

  blacklist_version = .check_blacklist_version(blacklist_version)
  to_exclude = get_excluded_samples(tool_name)

  if(missing(these_samples_metadata)){
    message("CAUTION! these_samples_metadata was not provided. Using all of get_gambl_metadata().")
    these_samples_metadata = get_gambl_metadata() %>%
      dplyr::filter(seq_type!="mrna") %>%
      dplyr::filter(!sample_id %in% to_exclude)
  }else{
    #drop unsupported seq_type
    these_samples_metadata = dplyr::filter(these_samples_metadata,seq_type!="mrna")
    if(length(unique(these_samples_metadata$seq_type))>1){
      message("metadata provided contained more than one seq_type.")
      print("The value of this_seq_type was ignored and all samples in these_samples_metadata and these_sample_ids (if provided) were included")
    }
  }
  #ensure we only have sample_id that are in the remaining metadata (no excluded/unavailable samples)
  these_sample_ids <- these_samples_metadata$sample_id

  maf_column_types = "ccccciiccccccccccccccccccccccnccccccccciiiiii" #for the first 45 standard columns

  # When variant_classification_filter is set, build a grep command that
  # cheaply drops lines that can't match before a merge is ever parsed by R
  # (grep matches whole words anywhere on the line, so this is a fast
  # superset; an exact dplyr::filter is always applied afterwards to
  # guarantee correctness). These merges are typically ~99% non-coding
  # variants, so for the subset_from_merge path below this avoids
  # materializing rows that would just be discarded -- saving both time and
  # memory. Mirrors the same approach already used in get_ssm_by_sample().
  grep_classification_cmd = function(path, classifications){
    terms = paste(shQuote(classifications, type = "sh"), collapse = " -e ")
    # a gzipped (.gz) MAF is decompressed into the grep (see resolve_maf_path())
    maf_stream_cmd(path, paste("grep -h -w -F -e Hugo_Symbol -e", terms))
  }

  if(flavour=="legacy"){
    warning("I lied. Access to the old variant calls is not currently supported in this function")
    # TODO: implement loading of the old merged MAF under icgc_dart... vcf2maf-1.2 ..level_3 as per the other from_flatfile functions
    return()

  }else if(flavour %in% c("clustered", "sage")){
    if(subset_from_merge && flavour != "clustered"){
      # Only "clustered" (slms-3) has a config$results_flatfiles$ssm$template$merged
      # entry -- "sage" only has per-sample clustered$sage$deblacklisted/augmented
      # paths (see get_ssm_by_sample(), which already handles flavour = "sage"
      # correctly). Failing loudly here avoids silently reading the wrong
      # (clustered) merge file under a "sage" label.
      stop(glue::glue(
        "subset_from_merge = TRUE is only supported for flavour = \"clustered\" ",
        "currently; flavour = \"{flavour}\" only has individual per-sample files ",
        "available. Use subset_from_merge = FALSE instead."
      ))
    }
    if(subset_from_merge && !augmented){
      if(length(unique(these_samples_metadata$seq_type))>1){
        print("more than one seq_type provided")
        print("This function needs to be updated to handle >1 seq_type")
        print("For a workaround, you can run individually for each desired seq_type")
        stop()
      }
      seq_type = these_samples_metadata$seq_type[1] #needed for glue
      maf_template = check_config_and_value("results_flatfiles$ssm$template$merged$deblacklisted")
      maf_path = glue::glue(maf_template)
      full_maf_path =  paste0(check_config_and_value("project_base"), maf_path)
      full_maf_path = resolve_maf_path(full_maf_path)   # or its gzipped copy, if only that exists
      message(paste("using existing merge:", full_maf_path))
      #if(!file.exists(full_maf_path)){
      #  full_maf_path = paste0(full_maf_path,".bgz")
      #}
      #check for missingness
      if(!file.exists(full_maf_path)){
        print(paste("missing: ", full_maf_path))
        message("Cannot find file locally. If working remotely, perhaps you forgot to load your config (see below) or sync your files?")
        message('Sys.setenv(R_CONFIG_ACTIVE = "remote")')
      }


      if(!is.null(variant_classification_filter)){
        # grep the merge before it's parsed, regardless of `engine` -- this
        # bypasses the readr/fread_maf colClasses path entirely, same as
        # get_ssm_by_sample's grep-filtered path.
        maf_df_merge = fread(cmd = grep_classification_cmd(full_maf_path, variant_classification_filter)) %>%
          dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
          dplyr::filter(t_alt_count >= min_read_support) %>%
          dplyr::filter(Variant_Classification %in% variant_classification_filter)
        if(basic_columns){
          maf_df_merge = dplyr::select(maf_df_merge, 1:45)
        }
      }else if(engine=="fread_maf"){
        if(basic_columns){
          maf_df_merge = suppressMessages(fread_maf(full_maf_path,select_cols = c(1:45))) %>%
            dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
            dplyr::filter(t_alt_count >= min_read_support)
        }else{
          maf_df_merge = suppressMessages(fread_maf(full_maf_path)) %>%
            dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
            dplyr::filter(t_alt_count >= min_read_support)
        }
      }else if(engine=="readr"){
        if(basic_columns){
          maf_df_merge = suppressMessages(
            read_tsv(full_maf_path,
              col_select = c(1:45),
              num_threads=12,col_types = maf_column_types,lazy = TRUE)) %>%
            dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
            dplyr::filter(t_alt_count >= min_read_support)
        }else{
          maf_df_merge = suppressMessages(fread_maf(full_maf_path)) %>%
            dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
            dplyr::filter(t_alt_count >= min_read_support)
        }
      }else{
        stop("specify one of readr or fread_maf as the file-reading engine")
      }

      if(!is.null(maf_cols) && !basic_columns){
        maf_df_merge = dplyr::select(maf_df_merge, all_of(maf_cols))
      }
    }

    if(subset_from_merge && augmented){
      if(length(unique(these_samples_metadata$seq_type))>1){
        print("more than one seq_type provided")
        print("This function needs to be updated to handle >1 seq_type")
        print("For a workaround, you can run individually for each desired seq_type")
        stop()
      }

      seq_type = these_samples_metadata$seq_type[1] #needed for glue
      maf_template = check_config_and_value("results_flatfiles$ssm$template$merged$augmented")
      maf_path = glue::glue(maf_template)
      full_maf_path =  paste0(check_config_and_value("project_base"), maf_path)
      full_maf_path = resolve_maf_path(full_maf_path)   # or its gzipped copy, if only that exists
      message(paste("using existing merge:", full_maf_path))

      #check for missingness
      if(!file.exists(full_maf_path)){
        print(paste("missing: ", full_maf_path))
        message("Cannot find file locally. If working remotely, perhaps you forgot to load your config (see below) or sync your files?")
        message('Sys.setenv(R_CONFIG_ACTIVE = "remote")')
      }

      #maf_df_merge = read_tsv(full_maf_path) %>%
      #  dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
      #  dplyr::filter(t_alt_count >= min_read_support)
      if(!is.null(variant_classification_filter)){
        # grep the merge before it's parsed -- see comment near
        # grep_classification_cmd's definition above.
        maf_df_merge = fread(cmd = grep_classification_cmd(full_maf_path, variant_classification_filter)) %>%
          dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
          dplyr::filter(t_alt_count >= min_read_support) %>%
          dplyr::filter(Variant_Classification %in% variant_classification_filter)
      }else if(basic_columns){
        maf_df_merge = suppressMessages(fread_maf(full_maf_path,select_cols = c(1:45))) %>%
          dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
          dplyr::filter(t_alt_count >= min_read_support)
      }else{
        maf_df_merge = suppressMessages(fread_maf(full_maf_path)) %>%
          dplyr::filter(Tumor_Sample_Barcode %in% these_sample_ids) %>%
          dplyr::filter(t_alt_count >= min_read_support)
      }
      #subset maf to only include first 43 columns (default)
      if(basic_columns){maf_df_merge = dplyr::select(maf_df_merge, c(1:45))}
      #subset maf to a specific set of columns (defined in maf_cols)
      if(!is.null(maf_cols) && !basic_columns){maf_df_merge = dplyr::select(maf_df_merge, all_of(maf_cols))}
    }

    if(subset_from_merge){
      # Both merge-reading branches above build maf_df_merge via fread/
      # fread_maf/read_tsv directly, with no genomic_data/maf_data class --
      # unlike the !subset_from_merge path below, which gets it via
      # bind_genomic_data() combining already-classed get_ssm_by_sample()
      # results. Wrap here once, after either branch has finished building
      # maf_df_merge, so the return type is consistent regardless of which
      # path was taken.
      maf_df_merge <- apply_blacklist_version(maf_df_merge, these_samples_metadata,
                                              projection = projection,
                                              blacklist_version = blacklist_version)
      maf_df_merge <- GAMBLR.utils::create_maf_data(maf_df_merge, projection)
    }

    if(!subset_from_merge){
      # one task per sample_id/seq_type combination
      task_meta = dplyr::distinct(these_samples_metadata, sample_id, seq_type, .keep_all = TRUE)
      maf_list = .get_ssm_for_samples(
        task_meta,
        projection = projection,
        augmented = augmented,
        flavour = flavour,
        min_read_support = min_read_support,
        basic_columns = basic_columns,
        maf_cols = maf_cols,
        variant_classification_filter = variant_classification_filter,
        blacklist_version = blacklist_version,
        num_cores = num_cores
      )
      # stop on the first MAF that couldn't be read, rather than returning the rest
      failed = which(vapply(maf_list, inherits, logical(1), what = "error"))
      if(length(failed) > 0){
        first = failed[1]
        stop(length(failed), " MAF(s) couldn't be read; the first, for ", task_meta$sample_id[first],
             " (", task_meta$seq_type[first], "): ", conditionMessage(maf_list[[first]]), call. = FALSE)
      }
      maf_df_list = list()
      for(a_seq_type in unique(task_meta$seq_type)){
        idx = which(task_meta$seq_type == a_seq_type)
        these_mafs = maf_list[idx]
        # drop the references held by maf_list so per-sample tables can be
        # garbage collected once this seq_type has been merged
        maf_list[idx] = list(NULL)
        these_mafs <- these_mafs[sapply(these_mafs, is.data.frame)]
        # Create a merge of the current a_seq_type maf
        maf_df_list[[a_seq_type]] <- do.call(bind_genomic_data, these_mafs)
        rm(these_mafs)
        message(glue::glue("Merged {length(unique(maf_df_list[[a_seq_type]]$Tumor_Sample_Barcode))} samples for seq_type {a_seq_type}"))
      }
      rm(maf_list)
      # Merge all the maf data frames from different seq_types
      maf_df_merge <- do.call(bind_genomic_data, maf_df_list)
      rm(maf_df_list)
    }
  }else{
    # Previously, an unrecognized flavour silently fell through the whole
    # if/else if chain without assigning maf_df_merge at all, only failing
    # later at return() with a confusing "object not found" error.
    stop(glue::glue("flavour must be one of \"clustered\", \"sage\", or \"legacy\"; got \"{flavour}\"."))
  }

  if(!missing(these_genes)){
    maf_df_merge = maf_df_merge %>%
      dplyr::filter(Hugo_Symbol %in% these_genes)
  }

  # Apply curated blacklist if requested (default)
  if(apply_curated_blacklist){
    maf_df_merge = annotate_ssm_blacklist(
      mutations_df = maf_df_merge, 
      this_seq_type = unique(these_samples_metadata$seq_type), 
      genome_build = projection, 
      use_curated_blacklist = TRUE, 
      verbose = TRUE
    ) %>% 
      select(-blacklist_count)
  }

    return(maf_df_merge)
}

#' Load per-sample SSM MAFs, optionally in parallel.
#' Paths are resolved in this session; workers only read files and never load GAMBLR.results.
#'
#' @param task_meta Metadata with one row per sample_id/seq_type to load.
#' @return A list with one element per row of `task_meta`: a maf_data
#' data frame, NULL (missing file) or an error condition.
#' @noRd
.get_ssm_for_samples = function(task_meta,
                                projection,
                                augmented,
                                flavour,
                                min_read_support,
                                basic_columns,
                                maf_cols,
                                variant_classification_filter,
                                blacklist_version = "2026-11",
                                num_cores = NULL){
  n_tasks = nrow(task_meta)
  results = vector("list", n_tasks)
  read_paths = rep(NA_character_, n_tasks)
  remote_session = check_host()

  # 1. Resolve which file to read for each sample (in this session).
  for(i in seq_len(n_tasks)){
    this_row = task_meta[i, , drop = FALSE]
    paths = tryCatch(.ssm_sample_maf_paths(this_row, projection = projection, flavour = flavour),
                     error = function(e) e)
    if(inherits(paths, "error")){
      results[[i]] = paths
      next
    }
    full_maf_path = paths$full_maf_path
    aug_maf_path = paths$aug_maf_path
    if(remote_session){
      # a gzipped local copy (.maf.gz) counts as present (see resolve_maf_path())
      if(!maf_file_exists(paths$local_aug_maf_path) && !maf_file_exists(paths$local_full_maf_path)){
        # Needs to be fetched over ssh. The ssh session can't be shared with
        # worker processes, so let get_ssm_by_sample() handle it here.
        results[[i]] = tryCatch(
          get_ssm_by_sample(
            these_samples_metadata = this_row,
            projection = projection,
            augmented = augmented,
            flavour = flavour,
            min_read_support = min_read_support,
            basic_columns = basic_columns,
            maf_cols = maf_cols,
            variant_classification_filter = variant_classification_filter,
            blacklist_version = blacklist_version,
            verbose = FALSE
          ),
          error = function(e) e)
        next
      }
      full_maf_path = paths$local_full_maf_path
      aug_maf_path = paths$local_aug_maf_path
    }
    if(augmented && maf_file_exists(aug_maf_path)){
      full_maf_path = aug_maf_path
    }
    # the MAF, or its gzipped copy (.maf.gz) if only that exists
    full_maf_path = resolve_maf_path(full_maf_path)
    if(!file.exists(full_maf_path)){
      message(paste("warning: file does not exist, skipping it.", full_maf_path))
      next
    }
    read_paths[i] = full_maf_path
  }

  to_read = which(!is.na(read_paths))
  if(length(to_read) == 0){
    return(results)
  }

  # 2. Read the files, in parallel if requested.
  read_results = .parallel_lapply(
    read_paths[to_read], .read_sample_ssm,
    col_types = GAMBLR.utils::maf_column_classes(),
    variant_classification_filter = variant_classification_filter,
    min_read_support = min_read_support,
    basic_columns = basic_columns,
    maf_cols = maf_cols,
    num_cores = num_cores
  )

  # 3. Finish each table in this session
  for(k in seq_along(to_read)){
    i = to_read[k]
    res = read_results[[k]]
    read_results[k] = list(NULL)
    if(is.data.frame(res)){
      # in this session: apply_blacklist_version() needs the package, which workers don't load
      if(blacklist_version != "2026-11"){
        res = apply_blacklist_version(res, task_meta[i, , drop = FALSE], projection = projection,
                                      blacklist_version = blacklist_version)
      }
      res = mutate(res, maf_seq_type = task_meta$seq_type[i])
      res = create_maf_data(res, projection)
    }
    results[[i]] = res
  }
  results
}
