#' @include generics.R
#'
NULL

#' @details
#' Additional arguments in `...` (for example `p.cutoff`, `bg` or `w`) are
#' passed to [motifmatchr::matchMotifs()].
#'
#' @rdname AddMotifs
#' @method AddMotifs default
#' @concept motifs
#' @importFrom methods slot
#' @importFrom Seqinfo seqlevels seqnames seqinfo seqinfo<-
#' @export
AddMotifs.default <- function(
  object,
  genome,
  pfm,
  verbose = TRUE,
  ...
) {
  if (!requireNamespace("motifmatchr", quietly = TRUE)) {
    stop(
      "Please install motifmatchr.\n",
      "https://www.bioconductor.org/packages/motifmatchr/"
    )
  }
  if (is.null(x = names(x = pfm))) {
    warning("No 'names' attribute found in PFMatrixList. ",
      "Extracting names from individual entries.",
      immediate. = TRUE
    )
    names(x = pfm) <- vapply(
      X = pfm, FUN = slot, FUN.VALUE = "character", "name"
    )
  }
  if (verbose) {
    message("Building motif matrix")
  }
  # genome can be string
  if (is.character(x = genome)) {
    if (!requireNamespace("BSgenome", quietly = TRUE)) {
      stop("Please install BSgenome.
             https://www.bioconductor.org/packages/BSgenome/")
    }
    genome <- BSgenome::getBSgenome(genome = genome)
  }
  motif.matrix <- CreateMotifMatrix(
    features = object,
    pwm = pfm,
    genome = genome,
    use.counts = FALSE,
    ...
  )
  if (verbose) {
    message("Finding motif positions")
  }

  # for positions, a list of granges is returned
  # each element of list is a PFM name
  # each entry in granges is the position within a feature that matches motif
  obj_keep <- as.character(seqnames(x = object)) %in% seqlevels(x = genome)
  motif.positions <- motifmatchr::matchMotifs(
    pwms = pfm,
    subject = object[obj_keep],
    out = "positions",
    genome = genome,
    ...
  )
  # Since motifmatchr::matchMotifs returns a GenomicRanges without seqinfo
  seqinfo(motif.positions) <- seqinfo(genome)[seqlevels(motif.positions)]
  if (verbose) {
    message("Creating Motif object")
  }
  motif <- CreateMotifObject(
    data = motif.matrix,
    positions = motif.positions,
    pwm = pfm
  )
  return(motif)
}

#' @rdname AddMotifs
#' @importFrom SeuratObject SetAssayData
#' @method AddMotifs GRangesAssay
#' @concept motifs
#' @export
AddMotifs.GRangesAssay <- function(
  object,
  genome,
  pfm,
  verbose = TRUE,
  ...
) {
  motif <- AddMotifs(
    object = granges(x = object),
    genome = genome,
    pfm = pfm,
    verbose = verbose,
    ...
  )
  object <- SetAssayData(
    object = object,
    layer = "motifs",
    new.data = motif
  )
  return(object)
}

#' @rdname AddMotifs
#' @method AddMotifs Assay
#' @concept motifs
#' @export
AddMotifs.Assay <- function(
  object,
  genome,
  pfm,
  verbose = TRUE,
  ...
) {
  stop(
    "Attempting to run AddMotifs on a standard Assay.\n",
    "Please supply a GRangesAssay instead."
  )
}

#' @rdname AddMotifs
#' @method AddMotifs StdAssay
#' @concept motifs
#' @export
AddMotifs.StdAssay <- function(
  object,
  genome,
  pfm,
  verbose = TRUE,
  ...
) {
  stop(
    "Attempting to run AddMotifs on an Assay5 assay.\n",
    "Please supply a GRangesAssay instead."
  )
}

#' @param assay Name of assay to use. If NULL, use the default assay
#' @param genome A `BSgenome`, `DNAStringSet`, `FaFile`, or
#' string stating the genome build recognized by `getBSgenome`.
#' @param pfm A `PFMatrixList` or `PWMatrixList` object containing
#' position weight/frequency matrices to use
#' @param verbose Display messages
#' @importFrom SeuratObject DefaultAssay
#' @rdname AddMotifs
#' @method AddMotifs Seurat
#' @concept motifs
#' @export
AddMotifs.Seurat <- function(
  object,
  genome,
  pfm,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  object[[assay]] <- AddMotifs(
    object = object[[assay]],
    genome = genome,
    pfm = pfm,
    verbose = verbose,
    ...
  )
  object <- RegionStats(
    object = object,
    assay = assay,
    genome = genome,
    verbose = verbose
  )
  return(object)
}

#' Create motif matrix
#'
#' Create a motif x feature matrix from a set of genomic ranges,
#' the genome, and a set of position weight matrices.
#'
#' Requires that motifmatchr is installed
#' <https://www.bioconductor.org/packages/motifmatchr/>.
#'
#' @param features A GRanges object containing a set of genomic features
#' @param pwm A [TFBSTools::PFMatrixList()] or
#' [TFBSTools::PWMatrixList()]
#' object containing position weight/frequency matrices to use
#' @param genome Any object compatible with the `genome` argument
#' in [motifmatchr::matchMotifs()]
#' @param score Record the motif match score, rather than presence/absence
#' (default FALSE)
#' @param use.counts Record motif counts per region. If FALSE (default),
#' record presence/absence of motif. Only applicable if `score=FALSE`.
#' @param ... Additional arguments passed to
#' [motifmatchr::matchMotifs()]
#'
#' @return Returns a sparse matrix
#' @export
#' @concept motifs
#' @concept preprocessing
#' @examples
#' \dontrun{
#' library(JASPAR2018)
#' library(TFBSTools)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#'
#' pwm <- getMatrixSet(
#'   x = JASPAR2018,
#'   opts = list(
#'     collection = "CORE",
#'     tax_group = "vertebrates",
#'     all_versions = FALSE
#'   )
#' )
#' motif.matrix <- CreateMotifMatrix(
#'   features = granges(atac_small),
#'   pwm = pwm[1:10],
#'   genome = BSgenome.Hsapiens.UCSC.hg38
#' )
#' }
CreateMotifMatrix <- function(
  features,
  pwm,
  genome,
  score = FALSE,
  use.counts = FALSE,
  ...
) {
  if (!requireNamespace("motifmatchr", quietly = TRUE)) {
    stop("Please install motifmatchr.
         https://www.bioconductor.org/packages/motifmatchr/")
  }

  # genome can be string
  if (is.character(x = genome)) {
    if (!requireNamespace("BSgenome", quietly = TRUE)) {
      stop("Please install BSgenome.
             https://www.bioconductor.org/packages/BSgenome/")
    }
    genome <- BSgenome::getBSgenome(genome = genome)
  }

  # check that all seqnames in features are in genome
  # remove missing, replace later with zeros and show warning
  miss_sn <- !(as.character(seqnames(x = features)) %in% seqlevels(x = genome))
  if (sum(miss_sn) > 0) {
    warning("Not all seqlevels present in supplied genome",
      immediate. = TRUE
    )
    # remove from features and remember original order
    feature_order <- features
    features <- features[!miss_sn]
  }
  motif_ix <- motifmatchr::matchMotifs(
    pwms = pwm,
    subject = features,
    genome = genome,
    out = "scores",
    ...
  )
  if (score) {
    motif.matrix <- motifmatchr::motifScores(object = motif_ix)
  } else {
    if (use.counts) {
      motif.matrix <- motifmatchr::motifCounts(object = motif_ix)
    } else {
      motif.matrix <- motifmatchr::motifMatches(object = motif_ix)
      motif.matrix <- as(Class = "CsparseMatrix", object = motif.matrix)
    }
  }
  # name rows as the assay features are named, without the strand
  rownames(motif.matrix) <- as.character(x = features, ignore.strand = TRUE)
  if (is.null(x = names(x = pwm))) {
    warning(
      "No 'names' attribute found in PFMatrixList. ",
      "Extracting names from individual entries."
    )
    colnames(x = motif.matrix) <- vapply(
      X = pwm, FUN = slot, FUN.VALUE = "character", "name"
    )
  }
  # features on seqlevels absent from the genome were dropped above; add them
  # back as all-zero rows and restore the original feature order
  if (sum(miss_sn) > 0) {
    motif.matrix <- PadMissingFeatures(
      motif.matrix = motif.matrix,
      feature_order = as.character(x = feature_order, ignore.strand = TRUE),
      missing.features = as.character(
        x = feature_order[miss_sn], ignore.strand = TRUE
      )
    )
  }
  return(motif.matrix)
}

# Re-insert dropped features into a motif match matrix as all-zero rows,
# restoring the original feature order. Features on seqlevels not present in the
# genome cannot be scored by motifmatchr and are removed before matching (see
# CreateMotifMatrix); they carry no motif hits, so they are added back as zeros.
# @param motif.matrix Sparse motif match matrix for the scored features.
# @param feature_order Character vector of all feature names in original order.
# @param missing.features Character vector of the dropped feature names.
# @return The motif matrix with all features present, ordered by feature_order.
PadMissingFeatures <- function(motif.matrix, feature_order, missing.features) {
  # an empty sparse matrix (no nonzero entries) of the correct dimensions
  # one all-zero row per missing feature
  replacement_matrix <- sparseMatrix(
    i = integer(length = 0L),
    j = integer(length = 0L),
    dims = c(length(x = missing.features), ncol(x = motif.matrix))
  )
  rownames(x = replacement_matrix) <- missing.features
  colnames(x = replacement_matrix) <- colnames(x = motif.matrix)
  motif.matrix <- rbind(motif.matrix, replacement_matrix)
  # drop = FALSE keeps a matrix when there is a single motif column
  return(motif.matrix[feature_order, , drop = FALSE])
}

#' @importFrom SeuratObject CreateAssayObject as.sparse
#' @importFrom Matrix rowSums
#'
#' @concept motifs
#' @method RunChromVAR GRangesAssay
#' @rdname RunChromVAR
#' @export
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg19)
#' RunChromVAR(
#'   object = atac_small[["peaks"]],
#'   genome = BSgenome.Hsapiens.UCSC.hg19
#' )
#' }
RunChromVAR.GRangesAssay <- function(
  object,
  genome,
  layer = NULL,
  motif.matrix = NULL,
  verbose = TRUE,
  ...
) {
  if (!requireNamespace("chromVAR", quietly = TRUE)) {
    stop("Please install chromVAR. https://greenleaflab.github.io/chromVAR/")
  }
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Please install SummarizedExperiment")
  }
  motif.matrix <- motif.matrix %||% GetMotifData(object = object, slot = "data")
  # combine split layers (eg after merge()), with rows in assay feature order
  peak.matrix <- GetLayerData(
    object = object, layer = layer, features = rownames(x = object)
  )
  if (inherits(x = peak.matrix, what = "IterableMatrix")) {
    peak.matrix <- as.sparse(x = peak.matrix)
  }
  idx.keep <- rowSums(x = peak.matrix) > 0
  peak.matrix <- peak.matrix[idx.keep, , drop = FALSE]
  peak.ranges <- granges(x = object)
  peak.ranges <- peak.ranges[
    match(x = rownames(x = peak.matrix), table = rownames(x = object))
  ]
  # GC content is computed from the genome, so drop peaks on sequences absent
  # from it
  if (is.character(x = genome)) {
    if (!requireNamespace("BSgenome", quietly = TRUE)) {
      stop("Please install BSgenome.
             https://www.bioconductor.org/packages/BSgenome/")
    }
    genome <- BSgenome::getBSgenome(genome = genome)
  }
  in.genome <- as.character(x = seqnames(x = peak.ranges)) %in%
    seqlevels(x = genome)
  if (!all(in.genome)) {
    warning(
      "Removing ", sum(!in.genome), " features on sequences not present in ",
      "the genome",
      immediate. = TRUE
    )
    peak.matrix <- peak.matrix[in.genome, , drop = FALSE]
    peak.ranges <- peak.ranges[in.genome]
  }
  # a ChromatinAssay5 does not require the motif matrix to mirror the data
  # layer, so align on feature name rather than assuming the rows correspond
  missing.features <- setdiff(
    x = rownames(x = peak.matrix), y = rownames(x = motif.matrix)
  )
  if (length(x = missing.features) > 0) {
    stop(
      length(x = missing.features),
      " features are not present in the motif matrix, for example: ",
      paste(head(x = missing.features, n = 3), collapse = ", ")
    )
  }
  motif.matrix <- motif.matrix[rownames(x = peak.matrix), , drop = FALSE]
  chromvar.obj <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = peak.matrix),
    rowRanges = peak.ranges
  )
  if (verbose) {
    message("Computing GC bias per region")
  }
  chromvar.obj <- chromVAR::addGCBias(
    object = chromvar.obj,
    genome = genome
  )
  # Remove NA values https://github.com/GreenleafLab/chromVAR/issues/26
  # Only the GC bias is replaced: other columns hold the peak metadata
  row.data <- SummarizedExperiment::rowData(x = chromvar.obj)
  row.data$bias[is.na(x = row.data$bias)] <- 0
  SummarizedExperiment::rowData(x = chromvar.obj) <- row.data
  if (verbose) {
    message("Selecting background regions")
  }
  bg <- chromVAR::getBackgroundPeaks(
    object = chromvar.obj,
    ...
  )
  if (verbose) {
    message("Computing deviations from background")
  }
  dev <- chromVAR::computeDeviations(
    object = chromvar.obj,
    annotations = motif.matrix,
    background_peaks = bg
  )
  chromvar.z <- SummarizedExperiment::assays(dev)[[2]]
  rownames(x = chromvar.z) <- colnames(x = motif.matrix)
  if (verbose) {
    message("Constructing chromVAR assay")
  }
  # the assay stores a sparse matrix; convert explicitly so that
  # CreateAssay5Object does not warn about coercing the dense deviation matrix
  obj <- CreateAssay5Object(data = as.sparse(x = chromvar.z))
  return(obj)
}

#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param layer Name of layer to use. If NULL, use the default layer.
#' @param new.assay.name Name of new assay used to store the chromVAR results.
#' Default is "chromvar".
#' @method RunChromVAR Seurat
#' @rdname RunChromVAR
#' @export
#' @importFrom SeuratObject DefaultAssay
#' @concept motifs
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg19)
#' RunChromVAR(object = atac_small, genome = BSgenome.Hsapiens.UCSC.hg19)
#' }
RunChromVAR.Seurat <- function(
  object,
  genome,
  motif.matrix = NULL,
  assay = NULL,
  layer = NULL,
  new.assay.name = "chromvar",
  ...
) {
  if (!requireNamespace("chromVAR", quietly = TRUE)) {
    stop("Please install chromVAR. https://greenleaflab.github.io/chromVAR/")
  }
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Please install SummarizedExperiment")
  }
  assay <- assay %||% DefaultAssay(object = object)
  chromvar.assay <- RunChromVAR(
    object = object[[assay]],
    layer = layer,
    genome = genome,
    motif.matrix = motif.matrix,
    ...
  )
  object[[new.assay.name]] <- chromvar.assay
  return(object)
}

#' Resolve motifs sharing the same name
#'
#' Either make all motif names unique by appending a suffix, or retain only
#' the highest-quality motif for each name. Quality is read from the motif ID,
#' whose encoding differs between motif collections:
#'
#' * `mode = "hocomoco"`: IDs are structured as
#'   `<TF>.<collection>.<model index>.[<source>.]<quality>`, for example
#'   `ALX3.H14CORE.0.SM.B` or `AHR_HUMAN.H11MO.0.B` (v11 IDs omit the source
#'   field, so the number of fields is not fixed). Per
#'   <https://hocomoco14.autosome.org/help>, models carry "a quality rating
#'   from A to D where A represents motifs with the highest confidence", and
#'   since v11 alternative motifs for a TF are "ranked from 0 (the primary
#'   model) to 1,2,.. (the alternative motifs)". Motifs are ranked on the
#'   quality letter (the final field) and then the model index (the third
#'   field).
#' * `mode = "jaspar"`: IDs are structured as `<base ID>.<version>`, for
#'   example `MA1104.2`, and higher versions are ranked first.
#'
#' Motifs whose IDs carry no quality information are ranked last, and ties
#' are broken by the order of the motifs in `motifs`.
#'
#' @param motifs A list of motif objects
#' @param names Motif names (may contain duplicates)
#' @param ids Motif IDs
#' @param keep Either "all" or "best"
#' @param mode Which ID convention to assume, either "jaspar" or "hocomoco"
#' @return The named list of motifs, in the original order
#' @keywords internal
#' @noRd
ResolveMotifNames <- function(motifs, names, ids, keep, mode) {
  if (keep == "all") {
    names(x = motifs) <- make.unique(names = names)
    return(motifs)
  }
  parts <- strsplit(x = ids, split = ".", fixed = TRUE)
  last <- vapply(
    X = parts, FUN = function(x) rev(x = x)[1L], FUN.VALUE = character(1L)
  )
  # lower values are better, and NA quality marks no quality information
  if (mode == "hocomoco") {
    # quality runs from A to D only, so a final field outside that range is a
    # source abbreviation or some other convention rather than a rating
    quality <- match(x = toupper(x = last), table = LETTERS[1:4])
    index <- suppressWarnings(expr = as.numeric(x = vapply(
      X = parts, FUN = `[`, FUN.VALUE = character(1L), 3L
    )))
    index[is.na(x = index)] <- Inf
    # motifs without a quality rating are kept in file order
    index[is.na(x = quality)] <- 0
  } else {
    quality <- -suppressWarnings(expr = as.numeric(x = last))
    quality[lengths(x = parts) < 2] <- NA
    index <- numeric(length = length(x = ids))
  }
  # a motif has to be chosen for each duplicated name, so warn if none of the
  # IDs involved carry quality information: this usually means the wrong
  # convention was requested
  duplicated_names <- names %in% names[duplicated(x = names)]
  if (any(duplicated_names) && all(is.na(x = quality[duplicated_names]))) {
    warning(
      "No motif quality information could be read from the motif IDs using ",
      "mode = \"", mode, "\". The first motif for each name will be kept. ",
      "Check that the correct value of mode is set for this motif collection.",
      call. = FALSE
    )
  }
  idx <- order(names, quality, index)
  best <- sort(x = idx[!duplicated(x = names[idx])])
  motifs <- motifs[best]
  names(x = motifs) <- names[best]
  return(motifs)
}

#' Determine a motif name from its ID
#'
#' The first `.`-separated field of the ID holds the TF name for HOCOMOCO IDs
#' and the base matrix ID for JASPAR IDs, so this does not depend on which
#' convention the ID follows.
#'
#' @param ids Character vector of motif IDs
#' @param short_names Use the first `.`-separated field of the ID as the name
#' @return Character vector of motif names
#' @keywords internal
#' @noRd
MotifNameFromID <- function(ids, short_names) {
  if (!short_names) {
    return(ids)
  }
  vapply(
    X = strsplit(x = ids, split = ".", fixed = TRUE),
    FUN = function(x) x[[1L]],
    FUN.VALUE = character(1L)
  )
}

#' Read PWM files into a PWMatrixList
#'
#' Read position weight matrices from a directory of `.pwm` files
#' and return as a [TFBSTools::PWMatrixList]. Each `.pwm` file
#' should contain a header line starting with `>` followed by the motif
#' ID, and subsequent lines containing a position x 4 nucleotide matrix
#' (columns: A, C, G, T).
#'
#' @param pwm_dir Path to directory containing `.pwm` files
#' @param short_names Use the first section of the motif ID (before the first
#'   `.`) as the motif name. For example, `AHR.H14CORE.0.P.B` becomes `AHR`.
#'   Default is `TRUE`.
#' @param keep How to handle motifs that share the same name. This commonly
#'   happens when `short_names = TRUE`, as many collections contain several
#'   motifs per transcription factor. Options are:
#'
#'   * `"all"`: retain all motifs, appending a numeric suffix to duplicated
#'     names (`AHR`, `AHR.1`, `AHR.2`). This is the default.
#'   * `"best"`: retain only the highest-quality motif for each name. Quality
#'     is taken from the motif ID, interpreted according to `mode`. With
#'     `mode = "hocomoco"` (the default), motifs are ranked on the quality
#'     letter (A is best, D is worst) and then the model index (lower is
#'     better). For example, `AHR.H14CORE.0.P.A` is preferred over both
#'     `AHR.H14CORE.1.P.A` and `AHR.H14CORE.0.P.B`. Both the four-field v11 ID
#'     format (`AHR_HUMAN.H11MO.0.B`) and the five-field format used from v12
#'     onwards are recognised. With `mode = "jaspar"`, motifs are ranked on
#'     the matrix version (higher is better), so `MA1104.2` is preferred over
#'     `MA1104.1`. Motifs with IDs carrying no quality information are ranked
#'     last.
#' @param mode Which motif ID convention to use when ranking motif quality for
#'   `keep = "best"`. Has no effect when `keep = "all"`.
#' @return A [TFBSTools::PWMatrixList]
#' @export
#' @concept motifs
ReadPWM <- function(
  pwm_dir,
  short_names = TRUE,
  keep = c("all", "best"),
  mode = c("hocomoco", "jaspar")
) {
  keep <- match.arg(arg = keep)
  mode <- match.arg(arg = mode)
  if (!requireNamespace("TFBSTools", quietly = TRUE)) {
    stop("Please install TFBSTools.
         https://www.bioconductor.org/packages/TFBSTools/")
  }
  pwm_files <- list.files(
    path = pwm_dir, pattern = "\\.pwm$", full.names = TRUE
  )
  pwm_list <- lapply(X = pwm_files, FUN = function(f) {
    lines <- readLines(con = f)
    motif_id <- trimws(
      x = sub(pattern = "^>", replacement = "", x = lines[1])
    )
    motif_name <- MotifNameFromID(ids = motif_id, short_names = short_names)
    mat <- do.call(what = rbind, args = lapply(
      X = lines[-1],
      FUN = function(l) {
        as.numeric(x = strsplit(x = trimws(x = l), split = "\\s+")[[1]])
      }
    ))
    colnames(x = mat) <- c("A", "C", "G", "T")
    mat <- t(x = mat)
    TFBSTools::PWMatrix(
      ID = motif_id,
      name = motif_name,
      profileMatrix = mat
    )
  })
  raw_names <- vapply(
    X = pwm_list, FUN = TFBSTools::name, FUN.VALUE = character(1L)
  )
  raw_ids <- vapply(
    X = pwm_list, FUN = TFBSTools::ID, FUN.VALUE = character(1L)
  )
  pwm_list <- ResolveMotifNames(
    motifs = pwm_list, names = raw_names, ids = raw_ids, keep = keep,
    mode = mode
  )
  do.call(what = TFBSTools::PWMatrixList, args = pwm_list)
}

#' Read JASPAR-format PFMs and convert to PWMs
#'
#' Read position frequency matrices (PFMs) from a JASPAR-format file and
#' convert to position weight matrices (PWMs). Each motif entry should have
#' a header line starting with `>` followed by 4 rows (A, C, G, T). Rows
#' may optionally include nucleotide labels and brackets
#' (e.g. `A  [ 4 19 0 0 ]`).
#'
#' The header line should contain the matrix ID, optionally followed by
#' whitespace and the transcription factor name (for example
#' `>MA1104.2 GATA6`). The full matrix ID is stored as the motif ID, and the
#' transcription factor name is used to name the returned motifs. Collections
#' distributed in JASPAR format do not always include the transcription factor
#' name as a separate field: HOCOMOCO, for example, encodes it in the matrix
#' ID (`>ALX3.H14CORE.0.SM.B`). In that case the name is taken from the ID
#' according to `short_names`.
#'
#' @param file Path to JASPAR-format PFM file
#' @param pseudocount Pseudocount added during PFM to PWM conversion
#' @param short_names Use the first section of the motif ID (before the first
#'   `.`) as the motif name when the header line does not include a separate
#'   transcription factor name. For example, `ALX3.H14CORE.0.SM.B` becomes
#'   `ALX3` and `MA0004.1` becomes `MA0004`. If `FALSE`, the full matrix ID is
#'   always used as the name. Default is `TRUE`.
#' @param keep How to handle motifs that share the same name, which happens
#'   when a file contains several matrices for one transcription factor.
#'   Options are:
#'
#'   * `"all"`: retain all motifs, appending a numeric suffix to duplicated
#'     names (`ALX3`, `ALX3.1`). This is the default.
#'   * `"best"`: retain only the highest-quality motif for each name. Quality
#'     is taken from the matrix ID, interpreted according to `mode`. With
#'     `mode = "jaspar"` motifs are ranked on the matrix version (higher is
#'     better), so `MA1104.2` is preferred over `MA1104.1`. With
#'     `mode = "hocomoco"` they are ranked on the quality letter (A is best,
#'     D is worst) and then the model index (lower is better), so
#'     `ALX3.H14CORE.0.SM.B` is preferred over `ALX3.H14CORE.1.S.B`. Motifs
#'     with IDs carrying no quality information are ranked last.
#' @param mode Which motif ID convention to use when ranking motif quality for
#'   `keep = "best"`. The default is `"jaspar"`; set `"hocomoco"` when reading
#'   a HOCOMOCO collection distributed in JASPAR format, since those IDs
#'   encode a quality rating rather than a version. A warning is given if no
#'   quality information can be read from the IDs. Has no effect when
#'   `keep = "all"`.
#' @return A [TFBSTools::PWMatrixList]
#' @export
#' @concept motifs
ReadJASPAR <- function(
  file,
  pseudocount = 1,
  short_names = TRUE,
  keep = c("all", "best"),
  mode = c("jaspar", "hocomoco")
) {
  if (!requireNamespace("TFBSTools", quietly = TRUE)) {
    stop("Please install TFBSTools.
         https://www.bioconductor.org/packages/TFBSTools/")
  }
  keep <- match.arg(arg = keep)
  mode <- match.arg(arg = mode)
  lines <- trimws(x = readLines(con = file))
  motif_indices <- grep(pattern = "^>", x = lines)
  motifs <- list()
  motif_names <- character()
  motif_ids <- character()
  for (i in seq_along(along.with = motif_indices)) {
    start <- motif_indices[i]
    end <- if (i < length(x = motif_indices)) {
      motif_indices[i + 1] - 1
    } else {
      length(x = lines)
    }
    # trim whitespace after ">" so that "> MA0002.1 FOO" gives a non-empty ID
    header <- strsplit(
      x = trimws(x = sub(pattern = "^>", replacement = "", x = lines[start])),
      split = "\\s+"
    )[[1]]
    id <- header[[1]]
    # a separate TF name field takes precedence over the ID, but only when
    # short names were requested: otherwise the full ID is used as the name
    name <- if (length(x = header) > 1 && short_names) {
      header[[2]]
    } else {
      MotifNameFromID(ids = id, short_names = short_names)
    }
    if (end <= start) {
      stop("Motif ", id, " has no matrix rows")
    }
    mat_lines <- lines[(start + 1):end]
    mat <- do.call(what = rbind, args = lapply(
      X = mat_lines,
      FUN = function(x) {
        # strip a leading nucleotide label and brackets (e.g. "A  [ 1 2 3 ]"),
        # leaving numbers in scientific notation (e.g. "1.5e-04") intact
        x <- sub(pattern = "^[A-Za-z]+\\s*:?", replacement = "", x = x)
        x <- gsub(pattern = "\\[|\\]", replacement = " ", x = x)
        x <- strsplit(x = trimws(x = x), split = "\\s+")[[1]]
        vals <- suppressWarnings(expr = as.numeric(x = x))
        if (anyNA(x = vals)) {
          stop(
            "Motif ", id, " contains non-numeric matrix values: ",
            paste(x[is.na(x = vals)], collapse = ", ")
          )
        }
        vals
      }
    ))
    if (nrow(x = mat) != 4) {
      stop(
        "Motif ", id, " has ", nrow(x = mat),
        " rows; expected 4 (A,C,G,T)."
      )
    }
    rownames(x = mat) <- c("A", "C", "G", "T")
    pfm <- TFBSTools::PFMatrix(
      ID = id, name = name, profileMatrix = mat
    )
    pwm <- suppressWarnings(
      expr = TFBSTools::toPWM(x = pfm, pseudocounts = pseudocount)
    )
    motifs[[length(x = motifs) + 1]] <- pwm
    motif_names <- c(motif_names, name)
    motif_ids <- c(motif_ids, id)
  }
  motifs <- ResolveMotifNames(
    motifs = motifs, names = motif_names, ids = motif_ids, keep = keep,
    mode = mode
  )
  do.call(what = TFBSTools::PWMatrixList, args = motifs)
}

#' Find over-represented motifs in genomic regions
#'
#' Identify DNA sequence motifs that are over-represented in a set of genomic
#' features (for example, a set of differentially accessible peaks) relative to
#' a background set of features. Enrichment is quantified with a one-sided
#' hypergeometric test.
#'
#' @details
#' For each motif, `FindMotifs` compares how often the motif occurs in the
#' query features to how often it occurs in a background set of features. The
#' motif occurrences themselves are taken from the `motifs` data of the assay
#' (a binary feature-by-motif matrix created with [AddMotifs()]). The procedure is:
#'
#' 1. **Restrict to scored features.** Query and background features that are
#'    not present in the motif matrix are dropped, since motif occurrences are
#'    only known for the features that were scored.
#' 2. **Select the background set.** If `background` is a single number, that
#'    many features are selected to match the sequence characteristics (by
#'    default GC content) of the query using [MatchRegionStats()], drawn from
#'    features other than the query. If `background` is a vector of feature
#'    names it is used directly; if it is `NULL`, all features in the assay are
#'    used. Matching the background to the query's sequence composition is
#'    important, since a motif can appear enriched simply because the query
#'    features differ in base composition from the genomic average (for example,
#'    a GC-rich query will appear enriched for GC-rich motifs) rather than
#'    because of genuine biological enrichment.
#' 3. **Count motif occurrences.** For every motif the function counts the
#'    number of query features containing it (`observed`) and the number of
#'    background features containing it (`background`).
#' 4. **Compute the enrichment p-value.** The query and background features
#'    together define a population of features (their union). For each motif,
#'    let `q` be the number of query features containing the motif, `k` the
#'    number of query features, `m` the number of features in the population
#'    containing the motif, and `N` the total number of features in the
#'    population. The one-sided hypergeometric p-value is
#'    `phyper(q - 1, m, N - m, k, lower.tail = FALSE)`, the probability of
#'    observing at least `q` motif-containing features when `k` features are
#'    drawn at random from the population. Defining the population as the union
#'    of the query and background guarantees that `m >= q` and `N >= k`, so the
#'    test is always well defined whether or not the background overlaps the
#'    query.
#'    
#' 5. **Summarize and correct for multiple testing.** A fold enrichment is
#'    reported as the percentage of query features containing the motif divided
#'    by the percentage of background features containing the motif, and the
#'    p-values are adjusted across motifs with [stats::p.adjust()] using
#'    `p.adjust.method`. Results are ordered by increasing p-value, breaking
#'    ties by decreasing fold enrichment.
#'
#' @param object A Seurat object
#' @param features A vector of features to test for enrichment over the
#' background set. These should be present in the `motifs` data of the assay.
#' @param assay Which assay to use. Default is the active assay
#' @param background Either a vector of features to use as the background set,
#' or a number specifying the number of features to select as a background set.
#' If a number is provided, regions will be selected to match the sequence
#' characteristics of the query features. To match the sequence characteristics,
#' these characteristics must be stored in the feature metadata for the assay.
#' This can be added using the [RegionStats()] function. If `NULL`, use all
#' features in the requested assay.
#' @param verbose Display messages
#' @param p.adjust.method Multiple testing correction method to be applied.
#' Passed to [stats::p.adjust()].
#' @param ... Arguments passed to [MatchRegionStats()].
#'
#' @return Returns a data frame with one row per motif and the following
#' columns:
#'   - `motif`: the motif ID
#'   - `observed`: number of query features containing the motif
#'   - `background`: number of background features containing the motif
#'   - `percent.observed`: percentage of query features containing the motif
#'   - `percent.background`: percentage of background features containing the
#'   motif
#'   - `fold.enrichment`: `percent.observed` divided by `percent.background`
#'   - `pvalue`: the hypergeometric enrichment p-value
#'   - `motif.name`: the motif name, or the motif ID if no name is stored
#'   - `p.adjust`: the p-value adjusted for multiple testing
#'
#'  Rows are ordered by increasing `pvalue`, breaking ties by decreasing
#'  `fold.enrichment`.
#'
#' @importFrom Matrix colSums
#' @importFrom stats phyper p.adjust
#' @importFrom methods is
#'
#' @export
#' @concept motifs
#' @examples
#' de.motif <- head(rownames(atac_small))
#' bg.peaks <- tail(rownames(atac_small))
#' FindMotifs(
#'   object = atac_small,
#'   features = de.motif,
#'   background = bg.peaks
#' )
FindMotifs <- function(
  object,
  features,
  background = 40000,
  assay = NULL,
  verbose = TRUE,
  p.adjust.method = "BH",
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("Cannot run FindMotifs on ", class(x = object[[assay]]))
  }
  # use the features of the requested assay, not the default assay
  background <- background %||% rownames(x = object[[assay]])
  motif.all <- GetMotifData(
    object = object, assay = assay, slot = "data"
  )
  motif.names <- GetMotifData(
    object = object, assay = assay, slot = "motif.names"
  )
  motif.features <- rownames(x = motif.all)
  # the test needs presence/absence, not motif counts or scores. Pattern
  # matrices (eg ngCMatrix) are binary and have no x slot
  motif.values <- if (is(object = motif.all, class2 = "nMatrix")) {
    logical(length = 0L)
  } else if (is(object = motif.all, class2 = "sparseMatrix")) {
    slot(object = motif.all, name = "x")
  } else {
    as.vector(x = motif.all)
  }
  if (!all(motif.values %in% c(0, 1))) {
    warning(
      "The motif matrix is not binary. Motifs will be counted as present ",
      "in a feature when the matrix entry is greater than zero",
      immediate. = TRUE
    )
    motif.all <- motif.all > 0
  }

  if (anyDuplicated(x = features) > 0) {
    warning(
      "Removing ", sum(duplicated(x = features)), " duplicated features",
      immediate. = TRUE
    )
    features <- unique(x = features)
  }

  # features and background must correspond to rows of the motif matrix.
  # ChromatinAssay5 does not require the motif matrix to mirror the data layer,
  # so drop anything not present in the motif matrix before subsetting.
  missing.query <- setdiff(x = features, y = motif.features)
  if (length(x = missing.query) > 0) {
    warning(
      "The following features are not in the motif matrix ",
      "and will be ignored: ",
      paste(missing.query, collapse = ", "),
      immediate. = TRUE
    )
    features <- intersect(x = features, y = motif.features)
  }
  if (length(x = features) == 0) {
    stop("No query features are present in the motif matrix")
  }

  if (is(object = background, class2 = "numeric")) {
    if (verbose) {
      message(
        "Selecting background regions to match input ",
        "sequence characteristics"
      )
    }
    meta.feature <- object[[assay]][[]]
    # only sample candidates that are present in the motif matrix
    meta.feature <- meta.feature[
      intersect(x = rownames(x = meta.feature), y = motif.features), ,
      drop = FALSE
    ]
    mf.choose <- meta.feature[
      setdiff(x = rownames(x = meta.feature), y = features), ,
      drop = FALSE
    ]
    missing.features <- setdiff(x = features, y = rownames(x = meta.feature))
    if (length(x = missing.features) > 0) {
      warning(
        "The following features were not found in the assay: ",
        paste(missing.features, collapse = ", "),
        "\nRemoving missing features",
        immediate. = TRUE
      )
      features <- intersect(x = features, y = rownames(x = meta.feature))
    }
    if (length(x = features) == 0) {
      stop(
        "No query features are present in the assay feature metadata, ",
        "so a matched background cannot be selected"
      )
    }
    mf.query <- meta.feature[features, , drop = FALSE]

    # we can run FindMotifs on some object that does not have genomic ranges as
    # the features but the user will have to supply the meta.features containing
    # GC.percent to identify the matched background set of features
    background <- MatchRegionStats(
      meta.feature = mf.choose,
      query.feature = mf.query,
      n = background,
      verbose = verbose,
      ...
    )
  } else {
    if (anyDuplicated(x = background) > 0) {
      warning(
        "Removing ", sum(duplicated(x = background)),
        " duplicated background features",
        immediate. = TRUE
      )
      background <- unique(x = background)
    }
    missing.bg <- setdiff(x = background, y = motif.features)
    if (length(x = missing.bg) > 0) {
      warning(
        "The following background features are not in the motif matrix ",
        "and will be ignored: ",
        paste(missing.bg, collapse = ", "),
        immediate. = TRUE
      )
      background <- intersect(x = background, y = motif.features)
    }
    if (length(x = background) == 0) {
      stop("No background features are present in the motif matrix")
    }
  }
  if (verbose) {
    msg <- ifelse(
      test = length(x = features) > 1,
      yes = " regions",
      no = " region"
    )
    message("Testing motif enrichment in ", length(x = features), msg)
  }
  if (length(x = features) < 10) {
    warning(
      "Testing motif enrichment using a small number of regions is ",
      "not recommended"
    )
  }

  query.motifs <- motif.all[features, , drop = FALSE]
  background.motifs <- motif.all[background, , drop = FALSE]
  query.counts <- colSums(x = query.motifs)
  background.counts <- colSums(x = background.motifs)
  percent.observed <- query.counts / length(x = features) * 100
  percent.background <- background.counts / length(x = background) * 100
  fold.enrichment <- percent.observed / percent.background
  test.features <- union(x = features, y = background)
  test.counts <- colSums(x = motif.all[test.features, , drop = FALSE])
  p.list <- phyper(
    q = query.counts - 1,
    m = test.counts,
    n = length(x = test.features) - test.counts,
    k = length(x = features),
    lower.tail = FALSE
  )
  # look up each motif's name, falling back to the motif ID when the Motif
  # object has no name stored for it (e.g. motif.names is empty)
  motif.ids <- names(x = query.counts)
  name.idx <- match(x = motif.ids, table = names(x = motif.names))
  motif.name.use <- vapply(
    X = seq_along(along.with = motif.ids),
    FUN = function(i) {
      nm <- if (is.na(x = name.idx[[i]])) NULL else motif.names[[name.idx[[i]]]]
      if (length(x = nm) == 0 || is.na(x = nm[[1]])) {
        return(motif.ids[[i]])
      }
      return(as.character(x = nm[[1]]))
    },
    FUN.VALUE = character(length = 1L)
  )
  results <- data.frame(
    motif = names(x = query.counts),
    observed = query.counts,
    background = background.counts,
    percent.observed = percent.observed,
    percent.background = percent.background,
    fold.enrichment = fold.enrichment,
    pvalue = p.list,
    motif.name = motif.name.use,
    p.adjust = p.adjust(p = p.list, method = p.adjust.method),
    stringsAsFactors = FALSE
  )
  return(results[
    order(results$pvalue, -results$fold.enrichment),
  ])
}

#' @param name A vector of motif names
#' @param id A vector of motif IDs. Only one of `name` and `id` should
#' be supplied
#' @rdname ConvertMotifID
#' @concept motifs
#' @importFrom methods hasArg
#' @export
ConvertMotifID.default <- function(object, name, id, ...) {
  if (hasArg(name = name) && hasArg(name = id)) {
    stop("Supply either name or ID, not both")
  } else if (!hasArg(name = name) && !(hasArg(name = id))) {
    stop("Supply vector of names or IDs to convert")
  } else {
    if (hasArg(name = name)) {
      # convert name to ID
      # construct a new vector for conversion
      name.to.id <- names(x = object)
      names(x = name.to.id) <- object
      converted.names <- as.vector(x = name.to.id[name])
    } else {
      # convert ID to name
      tmp <- object[id]
      # for missing motif, change from NULL to NA
      tmp[is.na(x = names(x = tmp))] <- NA
      converted.names <- unlist(x = tmp, use.names = FALSE)
    }
    return(converted.names)
  }
}

#' @method ConvertMotifID Motif
#' @rdname ConvertMotifID
#' @concept motifs
#' @export
ConvertMotifID.Motif <- function(object, ...) {
  motif.names <- GetMotifData(object = object, slot = "motif.names")
  return(ConvertMotifID(object = motif.names, ...))
}

#' @method ConvertMotifID GRangesAssay
#' @rdname ConvertMotifID
#' @concept motifs
#' @export
ConvertMotifID.GRangesAssay <- function(object, ...) {
  motifs <- Motifs(object = object)
  if (is.null(x = motifs)) {
    stop("No motif information present in assay")
  }
  return(ConvertMotifID(object = motifs, ...))
}

#' @method ConvertMotifID Assay
#' @rdname ConvertMotifID
#' @concept motifs
#' @export
ConvertMotifID.Assay <- function(object, ...) {
  stop("Cannot run ConvertMotifID on a standard Assay object")
}

#' @method ConvertMotifID StdAssay
#' @rdname ConvertMotifID
#' @concept motifs
#' @export
ConvertMotifID.StdAssay <- function(object, ...) {
  stop("Cannot run ConvertMotifID on an Assay5 object")
}

#' @param assay For `Seurat` object. Name of assay to use.
#' If NULL, use the default assay
#'
#' @importFrom SeuratObject DefaultAssay
#'
#' @method ConvertMotifID Seurat
#' @rdname ConvertMotifID
#' @concept motifs
#' @export
ConvertMotifID.Seurat <- function(object, assay = NULL, ...) {
  assay <- assay %||% DefaultAssay(object = object)
  return(ConvertMotifID(object = object[[assay]], ...))
}
