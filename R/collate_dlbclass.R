#' @title Compute DLBClass labels for a sample scope.
#'
#' @description Core computation behind `collate_dlbclass()`, extracted so
#' it can also be called directly by [collate_results_db()] for just the
#' subset of samples missing from its cache table. The result is one row per
#' `sample_id`, matching `sample_table`'s own grain. See `collate_dlbclass()`
#' for the two sources and the columns each returns.
#'
#' @param sample_table A data frame with `sample_id` and `patient_id`
#' columns, scoping which samples to compute for.
#' @param source `"published"` (default), `"gamblr_predict"` or `"lcr_modules"`; see `collate_dlbclass()`.
#'
#' @return A data frame with `sample_id` and the source's columns.
#'
#' @import dplyr readr GAMBLR.helpers
#'
#' @keywords internal
#' @noRd
compute_dlbclass_core <- function(sample_table, source = "published"){

    source <- match.arg(source, c("published", "gamblr_predict", "lcr_modules"))

    if(source != "published"){
        return(compute_dlbclass_versioned(sample_table, source))
    }

    # published: Supplementary Table 2 of the DLBClass paper, joined via patient_id -- samples sharing a patient_id
    # (e.g. multiple biopsies) get the same `dlbclass` value
    base <- GAMBLR.helpers::check_config_value(
        config::get("project_base")
    )

    dlbclass_s_table <- "icgc_dart/exome_data/dlbclass-s02.csv"

    full_path <- paste0(base, dlbclass_s_table)

    dlbclass <- read_tsv(full_path) %>%
        dplyr::select(
            dlbclass_patient_id = MatchID,
            dlbclass = PredictedCluster
        ) %>%
        dplyr::mutate(
            dlbclass_patient_id = toupper(dlbclass_patient_id),
            dlbclass_patient_id = gsub("_NULLPAIR", "", dlbclass_patient_id),
            dlbclass_patient_id = gsub("-", "_", dlbclass_patient_id)
        )

    # one row per sample_id (the metadata has a row per sample and seq_type), so joining back doesn't add rows
    result <- dplyr::distinct(sample_table, sample_id, patient_id) %>%
        dplyr::mutate(
            dlbclass_patient_id = toupper(patient_id),
            dlbclass_patient_id = gsub("-", "_", dlbclass_patient_id)
        ) %>%
        left_join(dlbclass, by = "dlbclass_patient_id") %>%
        dplyr::select(sample_id, dlbclass)

    return(result)
}

# A GAMBL-wide run's calls in the gambl repo's versioned_results (config key results_versioned$dlbclass_template,
# one entry per source), one file per flavour, keyed by tumour sample_id. Each flavour gives a
# label (DLBclass-tool's PredictedCluster: the top cluster, C1-C5, for every tumour classified; no "Other") and its
# Confidence. A flavour file that's missing is skipped; a requested sample absent from a file gets NA.
compute_dlbclass_versioned <- function(sample_table, source){

    # check_config_and_value() also finds the package's own config.yml when the working directory has none
    repo_base <- GAMBLR.helpers::check_config_and_value("repo_base")
    template <- GAMBLR.helpers::check_config_and_value(paste0("results_versioned$dlbclass_template$", source))

    # flavour -> column stem
    flavours <- c(
        with_cnv.with_sv = "dlbclass",
        no_cnv.with_sv = "dlbclass_no_cnv",
        with_cnv.no_sv = "dlbclass_no_sv",
        no_cnv.no_sv = "dlbclass_no_cnv_no_sv"
    )

    result <- dplyr::distinct(sample_table, sample_id)
    found <- 0
    for(flavour in names(flavours)){
        path <- paste0(repo_base, glue::glue(template))
        if(!file.exists(path)){
            next
        }
        found <- found + 1
        stem <- flavours[[flavour]]
        raw <- suppressMessages(read_tsv(path, col_types = cols(.default = "c")))
        calls <- data.frame(sample_id = raw$sample, label = raw$PredictedCluster,
                            confidence = as.numeric(raw$Confidence))
        names(calls)[2:3] <- c(stem, paste0(stem, "_confidence"))
        stopifnot(!anyDuplicated(calls$sample_id))
        result <- left_join(result, calls, by = "sample_id")
    }
    if(found == 0){
        stop("No ", source, " DLBClass calls found at ", paste0(repo_base, template),
             " (any flavour); check repo_base in your config")
    }

    return(result)
}

#' @title Collate labels from the DLBClass classifier.
#'
#' @description Expand a metadata table horizontally with DLBClass labels
#'     (PMID: 39680847), from one of two sources.
#'
#' @details
#' * `source = "published"` (the default, and what [collate_results()] uses):
#'   Supplementary Table 2 of the DLBClass paper, joined by `patient_id`. Only
#'   the Schmitz and Chapuy cohorts have labels (clusters as `1`-`5`); other
#'   samples get NA. Adds one column, `dlbclass`.
#' * `source = "gamblr_predict"`: GAMBL's DLBClass run through GAMBLR.predict
#'   (the gambl repository's `versioned_results/DLBclass-GAMBLR/`).
#' * `source = "lcr_modules"`: GAMBL's DLBClass run through the LCR-modules
#'   DLBclass module (`versioned_results/DLBclass/gambl-all.*`). Some cohorts
#'   had no copy number in that run, so their with-copy-number calls are the
#'   same as their calls without it.
#'
#' Both GAMBL runs are joined by `sample_id`. Each of a run's four flavours
#' gives the top cluster (`C1`-`C5`) for every tumour it classified, with no
#' low-confidence calls relabelled, and its confidence: `dlbclass` and
#' `dlbclass_confidence` (copy number and SVs), `dlbclass_no_cnv` (SVs only),
#' `dlbclass_no_sv` (copy number only) and `dlbclass_no_cnv_no_sv` (mutations
#' only), each with its `_confidence`. Tumours a run had no copy number for are
#' absent from its with-copy-number flavours (NA there). Apply a confidence
#' cut-off yourself where needed (the GAMBLR.predict run's own default is 0.7).
#'
#' Every source fills the `dlbclass` column, so use one source per table.
#'
#' @param sample_table df with sample ids in the first column. The output of
#'  [GAMBLR.results::get_gambl_metadata] is expected.
#' @param source Where the labels come from: `"published"` (default),
#'  `"gamblr_predict"` or `"lcr_modules"`.
#'
#' @return The sample table with additional columns.
#'
#' @import dplyr readr GAMBLR.helpers
#' @export
#'
#' @examples
#' \dontrun{
#'   sample_table <- get_gambl_metadata(seq_type_filter = "capture")
#'   published <- collate_dlbclass(sample_table = sample_table)
#'   gamblr_predict <- collate_dlbclass(sample_table = sample_table, source = "gamblr_predict")
#' }
collate_dlbclass = function(
    sample_table,
    source = "published"
    ){

    source <- match.arg(source, c("published", "gamblr_predict", "lcr_modules"))
    new_cols <- compute_dlbclass_core(sample_table, source = source)
    sample_table <- left_join(sample_table, new_cols, by = "sample_id")

    return(sample_table)
}
