#' Load GWAS-SSF file
#'
#' @param gwas.file Path to GWAS/QTL summary statistics file (TSV)
#' @param ssf.chromosomes Convert the GWAS-SSF chromosome codes 23, 24 and 25
#' to X, Y and MT (see Details)
#' @return data.frame with following columns present: chromosome,
#' base_pair_location, p_value
#'
#' @details
#' Input format based on GWAS-SSF (NHGRI-EBI GWAS Catalog standard).
#'
#' Required columns: `chromosome`, `base_pair_location`, `p_value`
#'
#' Optional columns: `variant_id`, `beta`, `standard_error`
#'
#' Column matching is case-insensitive. Also accepts QTL data in the same
#' format.
#'
#' Non-numeric `p_value` entries (for example `.`) are set to `NA`. If
#' `variant_id` is absent but `effect_allele` and `other_allele` are present,
#' it is constructed as `chromosome_position_effect_other` (`NA` when an
#' allele is missing or empty).
#'
#' GWAS-SSF codes the human X, Y and mitochondrial chromosomes as `23`, `24`
#' and `25`. When `ssf.chromosomes = TRUE` and every chromosome is a number
#' from 1 to 25, these are converted to `X`, `Y` and `MT`; otherwise the
#' chromosome names are unchanged. Set `ssf.chromosomes = FALSE` for species
#' where chromosomes 23-25 are autosomes.
#'
#' @importFrom data.table fread
#'
#' @references \doi{10.1101/2022.07.15.500230}
#' @concept gwas
#' @export
LoadGWAS <- function(gwas.file, ssf.chromosomes = TRUE) {
  # Read file
  gwas_data <- fread(file = gwas.file, data.table = FALSE)
  colnames(x = gwas_data) <- tolower(x = colnames(x = gwas_data))

  # Validate required columns
  required <- c("chromosome", "base_pair_location", "p_value")
  missing <- required[!required %in% colnames(x = gwas_data)]
  if (length(x = missing) > 0) {
    stop(
      "Missing required columns: ", paste(missing, collapse = ", "), "\n",
      "Found: ", paste(colnames(x = gwas_data), collapse = ", "), "\n",
      "Format: SSF-based (chromosome, base_pair_location, p_value)"
    )
  }

  # standardize the position type so that it matches the LD and credible set
  # tables when merging
  gwas_data[["base_pair_location"]] <- as.integer(
    x = gwas_data[["base_pair_location"]]
  )

  # a missing-value code such as "." makes fread read the column as character
  if (!is.numeric(x = gwas_data[["p_value"]])) {
    gwas_data[["p_value"]] <- suppressWarnings(
      expr = as.numeric(x = gwas_data[["p_value"]])
    )
  }

  # return chromosomes as character, matching LoadLDData and LoadCredibleSets
  gwas_data[["chromosome"]] <- as.character(x = gwas_data[["chromosome"]])

  if (ssf.chromosomes) {
    gwas_data[["chromosome"]] <- RecodeNumericChromosomes(
      x = gwas_data[["chromosome"]],
      codes = c("23" = "X", "24" = "Y", "25" = "MT"),
      max.code = 25
    )
  }

  # Optional columns
  variant_present <- "variant_id" %in% colnames(x = gwas_data)
  effect_allele_present <- "effect_allele" %in% colnames(x = gwas_data)
  other_allele_present <- "other_allele" %in% colnames(x = gwas_data)

  if (!variant_present && (effect_allele_present && other_allele_present)) {
    # fill in the variant id
    gwas_data[["variant_id"]] <- paste(
      gwas_data[["chromosome"]], gwas_data[["base_pair_location"]],
      gwas_data[["effect_allele"]], gwas_data[["other_allele"]],
      sep = "_"
    )
    # avoid IDs such as "1_1000_NA_NA". fread reads an empty allele as ""
    missing.allele <- gwas_data[["effect_allele"]] %in% c(NA, "") |
      gwas_data[["other_allele"]] %in% c(NA, "")
    gwas_data[["variant_id"]][missing.allele] <- NA_character_
  }

  return(gwas_data)
}

#' Load LD data for a lead SNP
#'
#' @param ld.file Path to LD file
#' @param ssf.chromosomes Convert the chromosome codes 23 and 24 to X and Y
#' (see Details)
#' @return data.frame with columns: chromosome, base_pair_location, r2
#'
#' @details
#' Required columns: `chromosome`, `position`, `r2`
#'
#' Column matching is case-insensitive. Values should be pairwise r-squared to
#' a lead SNP.
#'
#' Chromosome codes `23` and `24` (GWAS-SSF and PLINK coding for human data)
#' are converted to `X` and `Y` to match [LoadGWAS()] when
#' `ssf.chromosomes = TRUE` and every chromosome is a number from 1 to 26.
#' Because an LD file usually covers a single locus, this check cannot
#' distinguish human data from other species: set `ssf.chromosomes = FALSE`
#' for species where chromosomes 23 and 24 are autosomes.
#'
#' @importFrom data.table fread
#' @concept gwas
#' @export
LoadLDData <- function(ld.file, ssf.chromosomes = TRUE) {
  ld_data <- fread(file = ld.file, data.table = FALSE)
  colnames(x = ld_data) <- tolower(x = colnames(x = ld_data))

  # Validate required columns
  required <- c("chromosome", "position", "r2")
  missing <- required[!required %in% colnames(x = ld_data)]
  if (length(missing) > 0) {
    stop(
      "Missing required columns: ", paste(missing, collapse = ", "), "\n",
      "Found: ", paste(colnames(x = ld_data), collapse = ", "), "\n",
      "Format: chromosome, position, r2"
    )
  }

  chromosome <- as.character(x = ld_data[["chromosome"]])
  if (ssf.chromosomes) {
    chromosome <- RecodeNumericChromosomes(
      x = chromosome,
      codes = c("23" = "X", "24" = "Y"),
      max.code = 26
    )
  }

  # Extract and standardize
  result <- data.frame(
    chromosome = chromosome,
    base_pair_location = as.integer(x = ld_data[["position"]]),
    r2 = as.numeric(x = ld_data[["r2"]])
  )

  return(result)
}

#' Load fine-mapping credible sets
#'
#' @param credset.file Path to credible set file
#' @param credset.threshold Posterior inclusion probability threshold
#' (default: 0.01)
#' @param ssf.chromosomes Convert the chromosome codes 23 and 24 to X and Y
#' (see Details)
#' @return data.frame with columns: chromosome, base_pair_location, pip,
#' credset_id
#'
#' @details
#' Required columns: `chromosome`, `position`, `pip`, `cs`. The `cs` column
#' gives the credible set ID and is returned as `credset_id`, and `position` is
#' returned as `base_pair_location`.
#'
#' Column matching is case-insensitive. Variants with cs = -1 are not in a
#' credible set. Variants with a missing (`NA`) `pip` or `cs` value are
#' removed.
#'
#' Chromosome codes `23` and `24` are converted to `X` and `Y` in the same way
#' as [LoadLDData()]. Set `ssf.chromosomes = FALSE` for species where
#' chromosomes 23 and 24 are autosomes.
#'
#' @importFrom data.table fread
#' @concept gwas
#' @export
LoadCredibleSets <- function(
  credset.file,
  credset.threshold = 0.01,
  ssf.chromosomes = TRUE
) {
  cs_data <- fread(file = credset.file, data.table = FALSE)

  # Check for header
  if (all(grepl("^V[0-9]+$", colnames(x = cs_data)))) {
    stop("File has no header row")
  }
  colnames(x = cs_data) <- tolower(x = colnames(x = cs_data))

  # Validate required columns
  required <- c("chromosome", "position", "pip", "cs")
  missing <- required[!required %in% colnames(x = cs_data)]
  if (length(missing) > 0) {
    stop(
      "Missing required columns: ", paste(missing, collapse = ", "), "\n",
      "Found: ", paste(colnames(x = cs_data), collapse = ", "), "\n",
      "Format: chromosome, position, pip, cs"
    )
  }

  chromosome <- as.character(x = cs_data[["chromosome"]])
  if (ssf.chromosomes) {
    chromosome <- RecodeNumericChromosomes(
      x = chromosome,
      codes = c("23" = "X", "24" = "Y"),
      max.code = 26
    )
  }

  # Extract and standardize
  result <- data.frame(
    chromosome = chromosome,
    base_pair_location = as.integer(x = cs_data[["position"]]),
    pip = as.numeric(x = cs_data[["pip"]]),
    credset_id = cs_data[["cs"]]
  )

  # Filter: PIP >= threshold AND in a credible set (cs != -1). Missing PIP or
  # cs values are dropped explicitly: logical indexing with NA would otherwise
  # insert all-NA rows
  keep <- !is.na(x = result[["pip"]]) &
    !is.na(x = result[["credset_id"]]) &
    result[["pip"]] >= credset.threshold &
    result[["credset_id"]] != -1
  result <- result[keep, , drop = FALSE]

  if (nrow(x = result) == 0) {
    warning(
      "No variants passed filters (pip >= ",
      credset.threshold,
      " and cs != -1)"
    )
  }

  return(result)
}

# Standardize chromosome names for matching
#
# GWAS summary statistics commonly name chromosomes without the "chr" prefix
# while genome annotations use it (or the other way around), and fread will
# read a prefix-free chromosome column as integer. Reducing both sides to a
# prefix-free character vector lets them be compared and merged.
#
# The mitochondrial chromosome is named "chrM" by UCSC and "MT" by Ensembl
# and GWAS-SSF, so "M" is also converted to "MT".
#
# @param x A vector of chromosome names
#
# @return A character vector with any leading "chr" removed
#
NormalizeChromosome <- function(x) {
  x <- sub(
    pattern = "^chr", replacement = "", x = as.character(x = x),
    ignore.case = TRUE
  )
  x[x %in% c("M", "m")] <- "MT"
  return(x)
}

# Convert numeric sex chromosome codes to chromosome names
#
# In other species 23-25 can be autosomes, so codes are converted only when
# every chromosome is a bare number no larger than `max.code`.
#
# @param x A vector of chromosome names
# @param codes Named character vector mapping codes to chromosome names
# @param max.code Largest chromosome number expected in human data using
# this coding
#
# @return A character vector of chromosome names
#
RecodeNumericChromosomes <- function(x, codes, max.code) {
  x <- as.character(x = x)
  present <- unique(x = x[!is.na(x = x)])
  is.code <- grepl(pattern = "^[0-9]+$", x = present)
  if (!all(is.code) || any(as.numeric(x = present) > max.code)) {
    return(x)
  }
  recode <- x %in% names(x = codes)
  x[recode] <- codes[x[recode]]
  return(x)
}
