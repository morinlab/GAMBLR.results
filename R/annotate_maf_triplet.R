#' @title Annotate MAF with triplet context
#'
#' @description Give triple sequence of mutated base with its adjacent bases (-1
#' and +1)
#'
#' @details It gives the reference and alternative alleles and looks for the
#' rows of the data frame based on these values for + strand genes and their
#' complement alleles rows for - strand genes, then it can look for the adjacent
#' bases in that mutation position. Also, it can look for all the SNVs in
#' the MAF data frame and provide triple sequences for them (reverse complement
#' sequence for the - strand).
#'
#' @param maf MAF file (required columns: Reference_Allele, Tumor_Seq_Allele2)
#' @param all_SNVs To give us all the triplet sequences of SNVs and not
#'      specifying any specific ref and alt alleles (default is TRUE)
#' @param ref Reference allele
#' @param alt Alternative allele
#' @param genome_build The genome build for the variants you are
#'      working with (default is to infer it from the MAF)
#' @param fastaPath Optional path to an uncompressed, `.fai`-indexed FASTA.
#'      When NULL (the default) the reference is resolved by
#'      [GAMBLR.utils::get_reference_sequence()]: `options(GAMBLR.genome_fasta)`,
#'      then the GAMBLR config (`project_base` + `resources$genome_fasta`), then
#'      the BSgenome package for the build. A path that does not exist produces
#'      a message and the same resolution, rather than an error.
#' @param pyrimidine_collapse Estimate mutation_strand and
#'
#' @return A data frame with two to three extra columns, in case
#'      pyrimidine_collapse = FALSE, it will add triple sequence (seq) and the
#'      strand (mutation_strand). When pyrimidine_collapse = T, another column
#'      also will be added to the those extra columns which shows the mutation
#'      (mutation)
#'
#' @import dplyr
#' @export
#'
#' @examples
#' maf <- get_coding_ssm(projection = "grch37") %>% head(n = 500)
#' # peek at the data
#' dplyr::select(maf, 1:12) %>% head()
#'
#' maf_anno <- annotate_maf_triplet(maf)
#' dplyr::select(maf_anno, 1:12, seq) %>% head()
#' # Each mutation is now associated with it's sequence context in the
#' # reference genome in a column named seq
#' \dontrun{
#' annotate_maf_triplet(maf, all_SNVs = FALSE, "C", "T")
#' annotate_maf_triplet(maf, ref = "C", alt = "T", pyrimidine_collapse = TRUE)
#' }
annotate_maf_triplet <- function(maf,
                                 all_SNVs = TRUE,
                                 ref,
                                 alt,
                                 genome_build,
                                 fastaPath = NULL,
                                 pyrimidine_collapse = FALSE) {
  if (missing(genome_build)) genome_build <- NULL
  if (is.null(genome_build) && "maf_data" %in% class(maf)) {
    genome_build <- get_genome_build(maf)
  }
  if (!is.null(fastaPath) && !file.exists(fastaPath)) {
    message("fastaPath ", fastaPath, " not found; falling back to the GAMBLR ",
            "config, then to the BSgenome package")
    fastaPath <- NULL
  }

  # Store the complement of ref and alt alleles
  complement <- c(
    "A" = "T",
    "T" = "A",
    "C" = "G",
    "G" = "C"
  )
  if (pyrimidine_collapse) {
    maf <- maf %>%
      dplyr::mutate(
        mutation_strand = ifelse(
          Reference_Allele %in% c("A", "G"),
          "-",
          "+"
        )
      ) %>%
      dplyr::mutate(
        mutation = ifelse(
          Reference_Allele %in% c("A", "G"),
          paste0(complement[Reference_Allele], ">", complement[Tumor_Seq_Allele2]),
          paste0(Reference_Allele, ">", Tumor_Seq_Allele2)
        )
      )
  } else {
    maf <- dplyr::mutate(
      maf,
      mutation_strand = "+"
    )
  }

  CompRef <- complement[ref]
  CompAlt <- complement[alt]
  # Provide triple sequence for all the SNVs
  if (all_SNVs == TRUE) {
    is_snv <- nchar(maf$Reference_Allele) == 1 & nchar(maf$Tumor_Seq_Allele2) == 1
    sequences <- dplyr::mutate(maf, seq = .triplet(maf, is_snv, genome_build, fastaPath))
  } else {
    # Provide triple sequence of + strand and reverse complement of - strand
    # Mutations on + strand with chosen ref and alt alleles
    # Mutations on - strand with complement ref and alt alleles
    wanted <- (maf$mutation_strand == "+" &
                 maf$Reference_Allele == ref &
                 maf$Tumor_Seq_Allele2 == alt) |
              (maf$mutation_strand == "-" &
                 maf$Reference_Allele == CompRef &
                 maf$Tumor_Seq_Allele2 == CompAlt)
    sequences <- dplyr::mutate(maf, seq = .triplet(maf, wanted, genome_build, fastaPath))
  }
  return(sequences)
}

# Triplet around each Start_Position, reverse-complemented where
# mutation_strand is "-", exactly as Rsamtools::getSeq(strand = ) did. Rows
# where `use` is FALSE keep the literal "NA" string the function has always
# returned for them, rather than a real NA.
.triplet <- function(maf, use, genome_build, fastaPath) {
  out <- rep("NA", nrow(maf))
  use <- !is.na(use) & use          # an NA allele or strand means no sequence
  if (!any(use)) {
    return(out)
  }
  out[use] <- GAMBLR.utils::get_reference_sequence(
    chromosome   = maf$Chromosome[use],
    start        = maf$Start_Position[use] - 1,
    end          = maf$Start_Position[use] + 1,
    genome_build = genome_build,
    fastaPath    = fastaPath,
    strand       = maf$mutation_strand[use]
  )
  out
}
