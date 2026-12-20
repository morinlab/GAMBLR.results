#' @title Annotate mutations target motif
#'
#' @description Checks for the presence of mutations at a given motif. A thin wrapper around
#' [GAMBLR.utils::annotate_ssm_context()], which resolves the reference FASTA itself from the
#' GAMBLR config (`project_base` + `resources$genome_fasta`) before falling back to the BSgenome
#' package for the build.
#'
#' @details In positions that reference allele has been mutated, it will capture (motif length - 1) before and (motif length + 1) alleles after the mutated position.
#' Then, it looks for the presence of motif in the captured sequence and check if the mutation has occurred in the indexed position, it will return 
#' SITE and if the the motif is present, but the mutation is not in the indexed position, it will return MOTIF. In other cases, it will return FALSE.
#' NA will be shown if the mutation is an indel mutation.
#'
#' @param maf MAF data frame (required columns: Reference_Allele, Chromosome, Start_Position, End_Position)
#' @param motif The motif sequence (default is WRCY)
#' @param index Position of the mutated allele in the motif
#' @param genome_build The genome build for the variants you are working with (default is grch37)
#' @param fastaPath Optional path to an uncompressed, `.fai`-indexed FASTA. When it is NULL
#' (the default) the reference is resolved by [GAMBLR.utils::annotate_ssm_context()]. A path that
#' does not exist produces a message and the same resolution, rather than an error.
#'
#' @param ... Further arguments for [GAMBLR.utils::annotate_ssm_context()] (e.g. `aid_alleles`, `motif_strand`).
#'
#' @return A data frame with a `seq` column and one column per motif ("SITE", "MOTIF", "FALSE" or NA for indels and multi-base substitutions).
#'
#' @rawNamespace import(IRanges, except = c("start", "end", "merge", "shift", "collapse", "union", "slice", "intersect", "setdiff", "desc", "reduce", "trim"))
#' @rawNamespace import(GenomicRanges, except = c("start", "end", "merge", "shift", "union", "intersect", "setdiff", "reduce", "trim"))
#' @import dplyr
#' @export
#'
#' @examples
#' my_maf <- get_coding_ssm() %>% 
#'   dplyr::filter(Hugo_Symbol=="BCL2") %>%
#'   dplyr::arrange(Chromosome,Start_Position,Tumor_Sample_Barcode) %>%
#'   head()
#' 
#' annotated = annotate_ssm_motif_context(maf = my_maf,
#'                                        motif = "WRCY")
#' 
#' dplyr::select(annotated,1,5,6,11,13,16,seq,WRCY)
#'
annotate_ssm_motif_context <- function(maf,
                                       motif = "WRCY",
                                       index = 3,
                                       genome_build,
                                       fastaPath = NULL,
                                       ...
){
    if(missing(genome_build)) genome_build = NULL
    if(is.null(genome_build) && "maf_data" %in% class(maf)){
        genome_build = get_genome_build(maf)
    }
    if(!is.null(fastaPath) && !file.exists(fastaPath)){
        message("fastaPath ", fastaPath, " not found; falling back to the GAMBLR config, ",
                "then to the BSgenome package")
        fastaPath = NULL
    }
    # GAMBLR.utils::annotate_ssm_context() resolves the reference itself, in order: an
    # explicit fastaPath, then options(GAMBLR.genome_fasta), then the GAMBLR config
    # (project_base + resources$genome_fasta), then the BSgenome package for the build.
    GAMBLR.utils::annotate_ssm_context(maf,
                                       motif = motif,
                                       index = index,
                                       genome_build = genome_build,
                                       fastaPath = fastaPath,
                                       ...)
}
