#' @rdname AlleleFreq
#' @concept mito
#' @export
#' @importFrom stringi stri_split_fixed
AlleleFreq.default <- function(object, variants, ...) {
  variants <- unique(x = variants)
  if (length(x = variants) == 0) {
    stop("No variants supplied")
  }
  # the code below uses dgCMatrix slots. BPCells only converts to dgCMatrix
  if (inherits(x = object, what = "IterableMatrix")) {
    object <- as(object = object, Class = "dgCMatrix")
  }
  object <- as(object = object, Class = "dMatrix")
  object <- as(object = object, Class = "generalMatrix")
  object <- as(object = object, Class = "CsparseMatrix")
  # Access meta data for the counts
  meta_row_mat <- as.data.frame(
    x = stri_split_fixed(
      str = rownames(x = object),
      pattern = "-",
      simplify = TRUE
    ), stringsAsFactors = TRUE
  )
  colnames(meta_row_mat) <- c("letter", "position", "strand")

  # Access meta data for the variants
  variant_df <- data.frame(
    variant = variants,
    position = factor(
      x = substr(
        x = variants,
        start = 1,
        stop = nchar(x = variants) - 3
      ),
      levels = levels(x = meta_row_mat$position)
    ),
    alt = factor(
      x = substr(
        x = variants,
        start = nchar(x = variants),
        stop = nchar(x = variants)
      ),
      levels = levels(x = meta_row_mat$letter)
    )
  )

  # Numerator counts
  # Get the forward and reverse strands for the matching the position / letter
  # for the alternate allele
  ref_letter <- paste0(meta_row_mat$position, meta_row_mat$letter)
  alt_letter <- paste0(variant_df$position, variant_df$alt)
  idx_numerator <- lapply(
    X = alt_letter, FUN = function(x) {
      which(ref_letter == x)
    }
  )
  # each variant needs a forward and a reverse strand row in the matrix
  n.found <- sapply(X = idx_numerator, FUN = length)
  if (any(n.found != 2)) {
    stop(
      "The following variants do not have both a forward and a reverse ",
      "strand entry in the count matrix: ",
      paste(head(x = variants[n.found != 2]), collapse = ", ")
    )
  }
  fwd_half_idx <- sapply(X = idx_numerator, FUN = `[[`, 1)
  rev_half_idx <- sapply(X = idx_numerator, FUN = `[[`, 2)
  numerator_counts <- object[fwd_half_idx, , drop = FALSE] +
    object[rev_half_idx, , drop = FALSE]
  rownames(x = numerator_counts) <- variants

  # Same idea for the denominator but use all counts at each position
  # vapply + matrix keeps a cells x variants layout even for a single cell
  # (sapply would simplify a one-cell result to a vector)
  denom_counts <- vapply(
    X = variant_df$position,
    FUN = function(x) {
      idx <- which(meta_row_mat$position == x)
      total_coverage <- colSums(x = object[idx, , drop = FALSE])
      return(as.numeric(x = total_coverage))
    },
    FUN.VALUE = numeric(length = ncol(x = object))
  )
  denom_counts <- matrix(
    data = denom_counts,
    nrow = ncol(x = object),
    ncol = nrow(x = variant_df)
  )
  denom_counts <- t(x = denom_counts)
  rownames(x = denom_counts) <- variant_df$variant

  # Prepare final allele frequency matrix to be returned
  allele_freq_matrix <- numerator_counts / denom_counts
  colnames(x = allele_freq_matrix) <- colnames(x = object)

  # Set NaN value due to 0 total counts to 0
  allele_freq_matrix@x[is.nan(x = allele_freq_matrix@x)] <- 0

  # reorder before returning (drop = FALSE keeps a single variant 2-dimensional)
  return(allele_freq_matrix[variants, , drop = FALSE])
}

#' @rdname AlleleFreq
#' @importFrom SeuratObject CreateAssayObject LayerData
#' @concept mito
#' @export
#' @method AlleleFreq Assay
AlleleFreq.Assay <- function(object, variants, ...) {
  mat <- LayerData(object = object, layer = "counts")
  allele.freq <- AlleleFreq(object = mat, variants = variants, ...)
  allele.assay <- CreateAssayObject(counts = allele.freq)
  return(allele.assay)
}

#' @rdname AlleleFreq
#' @importFrom SeuratObject CreateAssayObject LayerData
#' @concept mito
#' @export
#' @method AlleleFreq StdAssay
AlleleFreq.StdAssay <- function(object, variants, ...) {
  mat <- GetLayerData(object = object, layer = "counts")
  allele.freq <- AlleleFreq(object = mat, variants = variants, ...)
  allele.assay <- CreateAssayObject(counts = allele.freq)
  return(allele.assay)
}

#' @param assay Name of assay to use
#' @param new.assay.name Name of new assay to store variant data in
#' @rdname AlleleFreq
#' @importFrom SeuratObject DefaultAssay
#' @method AlleleFreq Seurat
#' @concept mito
#' @export
AlleleFreq.Seurat <- function(
  object,
  variants,
  assay = NULL,
  new.assay.name = "alleles",
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  allele.assay <- AlleleFreq(
    object = object[[assay]],
    variants = variants,
    ...
  )
  object[[new.assay.name]] <- allele.assay
  return(object)
}

#' Find relationships between clonotypes
#'
#' Perform hierarchical clustering on clonotype data
#'
#' @param object A Seurat object
#' @param assay Name of assay to use
#' @param group.by Grouping variable for cells. If `NULL`, use the cell
#' identities. Cells with a missing (`NA`) group are excluded.
#' @param features Features (alleles) to include. If `NULL`, use all features
#' in the assay.
#'
#' @importFrom SeuratObject Idents
#' @importFrom Matrix rowMeans
#' @importFrom stats dist hclust
#'
#' @export
#' @return Returns a list containing two objects of class
#' [stats::hclust()], one for the cell clustering and one for the
#' feature (allele) clustering. With a single clonotype or feature, the
#' `hclust` object has no merges and only its `labels` and `order` are usable.
#'
#' @concept mito
ClusterClonotypes <- function(
  object,
  assay = NULL,
  group.by = NULL,
  features = NULL
) {
  if (!requireNamespace(package = "lsa", quietly = TRUE)) {
    stop("Please install lsa: install.packages('lsa')")
  }
  if (is.null(x = group.by)) {
    object$allele_ident_stash_clon <- Idents(object = object)
  } else {
    object$allele_ident_stash_clon <- object[[]][[group.by]]
  }
  # find mean allele frequency of each variant in each clonotype
  md <- object[[]]
  assay <- assay %||% DefaultAssay(object = object)
  mat <- GetLayerData(object = object[[assay]], layer = "data")
  if (!is.null(x = features)) {
    mat <- mat[features, , drop = FALSE]
  }
  if (nrow(x = mat) < 2) {
    stop("At least two features are needed for clustering")
  }
  clonotypes <- as.character(x = unique(x = object$allele_ident_stash_clon))
  # cells without a group (NA) are not a clonotype
  clonotypes <- clonotypes[!is.na(x = clonotypes)]
  if (length(x = clonotypes) < 2) {
    stop("At least two clonotypes are needed for clustering")
  }
  # drop = FALSE keeps a single-cell clonotype as a one-column matrix, and
  # vapply + matrix guarantees a features x clonotypes matrix
  matty <- vapply(
    X = clonotypes,
    FUN = function(x) {
      cells <- rownames(x = md)[which(x = md$allele_ident_stash_clon == x)]
      clone.mat <- sqrt(x = mat[, cells, drop = FALSE])
      return(as.numeric(x = rowMeans(x = clone.mat)))
    },
    FUN.VALUE = numeric(length = nrow(x = mat))
  )
  matty <- matrix(
    data = matty,
    nrow = nrow(x = mat),
    ncol = length(x = clonotypes),
    dimnames = list(rownames(x = mat), clonotypes)
  )
  object$allele_ident_stash_clon <- NULL
  # cluster
  cos_matty <- lsa::cosine(x = matty)
  cos_matty_t <- lsa::cosine(x = t(x = matty))
  # replace NaN with 0
  cos_matty[is.nan(x = cos_matty)] <- 0
  cos_matty_t[is.nan(x = cos_matty_t)] <- 0
  hc <- hclust(d = dist(x = cos_matty))
  hf <- hclust(d = dist(x = cos_matty_t))
  return(list("cells" = hc, "features" = hf))
}

#' Find clonotypes
#'
#' Identify groups of related cells from allele frequency data. This will
#' cluster the cells based on their allele frequencies, reorder the factor
#' levels for the cluster identities by hierarchical clustering the collapsed
#' (pseudobulk) cluster allele frequencies, and set the variable features for
#' the allele frequency assay to the order of features defined by hierarchical
#' clustering.
#'
#' @param object A Seurat object
#' @param assay Name of assay to use
#' @param features Features to use for the neighbor graph and for the
#' hierarchical clustering of clonotypes and features. The variable features
#' of the assay are set to these features, in clustered order. If `NULL`, use
#' all features in the assay.
#' @param metric Distance metric to use
#' @param resolution Clustering resolution to use. See
#' [Seurat::FindClusters()]
#' @param k Passed to `k.param` argument in
#' [Seurat::FindNeighbors()]
#' @param algorithm Community detection algorithm to use. See
#' [Seurat::FindClusters()]
#'
#' @return Returns a [SeuratObject::Seurat()] object
#'
#' @export
#' @concept mito
#' @importFrom SeuratObject DefaultAssay LayerData VariableFeatures
FindClonotypes <- function(
  object,
  assay = NULL,
  features = NULL,
  metric = "cosine",
  resolution = 1,
  k = 10,
  algorithm = 3
) {
  if (!requireNamespace(package = "Seurat", quietly = TRUE)) {
    stop("Please install Seurat: install.packages('Seurat')")
  }
  # get allele matrix
  assay <- assay %||% DefaultAssay(object = object)
  features <- features %||% rownames(x = object[[assay]])
  mat <- GetLayerData(object = object[[assay]], layer = "data")
  mat <- sqrt(x = t(x = mat[features, , drop = FALSE]))

  # construct neighbor graph
  graph <- Seurat::FindNeighbors(
    object = mat,
    k.param = k,
    annoy.metric = metric
  )
  object[[paste0(assay, "_nn")]] <- graph$nn
  object[[paste0(assay, "_snn")]] <- graph$snn

  # cluster
  object <- Seurat::FindClusters(
    object = object,
    graph.name = paste0(assay, "_snn"),
    resolution = resolution,
    algorithm = algorithm
  )

  # set levels based on hierarchical clustering
  hc <- ClusterClonotypes(
    object = object, assay = assay, group.by = NULL, features = features
  )
  features <- hc$features$labels[hc$features$order]
  VariableFeatures(object = object, assay = assay) <- features
  clonotype.order <- hc$cells$labels[hc$cells$order]
  # retain any identities that were not clustered, such as unused factor levels
  clonotype.order <- c(
    clonotype.order,
    setdiff(x = levels(x = object), y = clonotype.order)
  )
  levels(x = object) <- clonotype.order
  return(object)
}

#' Read MGATK output
#'
#' Read output files from MGATK (<https://github.com/caleblareau/mgatk>).
#'
#' @param dir Path to directory containing MGATK output files
#' @param verbose Display messages
#'
#' @return Returns a list containing a sparse matrix (counts) and two dataframes
#' (depth and refallele).
#'
#' The sparse matrix contains read counts for each base at each position
#' and strand.
#'
#' The depth dataframe contains the total depth for each cell.
#' The refallele dataframe contains the reference genome allele at each
#' position.
#'
#' @export
#' @concept mito
#' @importFrom utils read.table
#' @examples
#' \dontrun{
#' data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
#' mgatk <- ReadMGATK(dir = data.dir)
#' }
ReadMGATK <- function(dir, verbose = TRUE) {
  if (!dir.exists(paths = dir)) {
    stop("Directory not found")
  }
  # anchored so that, for example, checksum files are not matched
  base.paths <- lapply(X = c("A", "C", "T", "G"), FUN = function(x) {
    list.files(
      path = dir,
      pattern = paste0("\\.", x, "\\.txt\\.gz$"),
      full.names = TRUE
    )
  })
  a.path <- base.paths[[1]]
  c.path <- base.paths[[2]]
  t.path <- base.paths[[3]]
  g.path <- base.paths[[4]]

  refallele.path <- list.files(
    path = dir,
    # valid mtDNA contigs include chrM and MT
    pattern = "_refAllele\\.txt(\\.gz)?$",
    full.names = TRUE
  )

  # The depth file lists all barcodes that were genotyped. mgatk writes it
  # uncompressed, but it is often gzipped afterwards
  depthfile.path <- list.files(
    path = dir,
    pattern = "\\.depthTable\\.txt(\\.gz)?$",
    full.names = TRUE
  )

  found <- list(
    "A allele count" = a.path,
    "C allele count" = c.path,
    "T allele count" = t.path,
    "G allele count" = g.path,
    "reference allele" = refallele.path,
    "depth table" = depthfile.path
  )
  for (i in seq_along(along.with = found)) {
    if (length(x = found[[i]]) != 1) {
      stop(
        "Expected one ", names(x = found)[[i]], " file in ", dir,
        ", found ", length(x = found[[i]])
      )
    }
  }

  if (verbose) {
    message("Reading allele counts")
  }
  column.names <- c("pos", "cellbarcode", "plus", "minus")
  a.counts <- read.table(
    file = a.path,
    sep = ",",
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = column.names
  )
  c.counts <- read.table(
    file = c.path,
    sep = ",",
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = column.names
  )
  t.counts <- read.table(
    file = t.path,
    sep = ",",
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = column.names
  )
  g.counts <- read.table(
    file = g.path,
    sep = ",",
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = column.names
  )

  if (verbose) {
    message("Reading metadata")
  }
  refallele <- read.table(
    file = refallele.path,
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = c("pos", "ref")
  )
  refallele$ref <- toupper(x = refallele$ref)
  depth <- read.table(
    file = depthfile.path,
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = c("cellbarcode", "mito.depth"),
    row.names = 1
  )
  cellbarcodes <- unique(x = rownames(depth))
  cb.lookup <- seq_along(along.with = cellbarcodes)
  names(cb.lookup) <- cellbarcodes

  if (verbose) {
    message("Building matrices")
  }

  maxpos <- dim(refallele)[1]
  a.mat <- SparseMatrixFromBaseCounts(
    basecounts = a.counts, cells = cb.lookup, dna.base = "A", maxpos = maxpos
  )
  c.mat <- SparseMatrixFromBaseCounts(
    basecounts = c.counts, cells = cb.lookup, dna.base = "C", maxpos = maxpos
  )
  t.mat <- SparseMatrixFromBaseCounts(
    basecounts = t.counts, cells = cb.lookup, dna.base = "T", maxpos = maxpos
  )
  g.mat <- SparseMatrixFromBaseCounts(
    basecounts = g.counts, cells = cb.lookup, dna.base = "G", maxpos = maxpos
  )

  counts <- rbind(
    a.mat[[1]], c.mat[[1]], t.mat[[1]], g.mat[[1]],
    a.mat[[2]], c.mat[[2]], t.mat[[2]], g.mat[[2]]
  )

  return(list("counts" = counts, "depth" = depth, "refallele" = refallele))
}

#' @param refallele A dataframe containing reference alleles for the
#' mitochondrial genome.
#' @param stabilize_variance Stabilize variance
#' @param low_coverage_threshold Low coverage threshold
#' @param verbose Display messages
#'
#' @return Returns a dataframe
#' @export
#' @concept mito
#' @rdname IdentifyVariants
#' @examples
#' \dontrun{
#' data.dir <- "path/to/data/directory"
#' mgatk <- ReadMGATK(dir = data.dir)
#' variant.df <- IdentifyVariants(
#'   object = mgatk$counts,
#'   refallele = mgatk$refallele
#' )
#' }
IdentifyVariants.default <- function(
  object,
  refallele,
  stabilize_variance = TRUE,
  low_coverage_threshold = 10,
  verbose = TRUE,
  ...
) {
  # the code below uses dgCMatrix slots. BPCells only converts to dgCMatrix
  if (inherits(x = object, what = "IterableMatrix")) {
    object <- as(object = object, Class = "dgCMatrix")
  }
  object <- as(object = object, Class = "dMatrix")
  object <- as(object = object, Class = "generalMatrix")
  object <- as(object = object, Class = "CsparseMatrix")
  if (nrow(x = object) %% 8L != 0L) {
    stop(
      "Input matrix must have a row count divisible by 8 ",
      "(4 bases x 2 strands stacked by position)."
    )
  }
  n.pos <- nrow(x = object) / 8L
  if (!all(c("pos", "ref") %in% colnames(x = refallele))) {
    stop("refallele must contain 'pos' and 'ref' columns")
  }
  if (
    nrow(x = refallele) != n.pos ||
      !isTRUE(x = all(refallele$pos == seq_len(length.out = n.pos)))
  ) {
    stop(
      "refallele must contain one row for each of the ", n.pos,
      " genome positions in the count matrix, ordered by position (1 to ",
      n.pos, ")"
    )
  }
  coverages <- ComputeTotalCoverage(object = object, verbose = verbose)
  a.df <- ProcessLetter(
    object = object,
    letter = "A",
    coverage = coverages,
    ref_alleles = refallele,
    stabilize_variance = stabilize_variance,
    low_coverage_threshold = low_coverage_threshold,
    verbose = verbose
  )
  t.df <- ProcessLetter(
    object = object,
    letter = "T",
    coverage = coverages,
    ref_alleles = refallele,
    stabilize_variance = stabilize_variance,
    low_coverage_threshold = low_coverage_threshold,
    verbose = verbose
  )
  c.df <- ProcessLetter(
    object = object,
    letter = "C",
    coverage = coverages,
    ref_alleles = refallele,
    stabilize_variance = stabilize_variance,
    low_coverage_threshold = low_coverage_threshold,
    verbose = verbose
  )
  g.df <- ProcessLetter(
    object = object,
    letter = "G",
    coverage = coverages,
    ref_alleles = refallele,
    stabilize_variance = stabilize_variance,
    low_coverage_threshold = low_coverage_threshold,
    verbose = verbose
  )
  return(rbind(a.df, t.df, c.df, g.df))
}

#' @importFrom SeuratObject LayerData
#' @rdname IdentifyVariants
#' @method IdentifyVariants Assay
#' @concept mito
#' @export
IdentifyVariants.Assay <- function(
  object,
  refallele,
  ...
) {
  counts <- LayerData(object = object, layer = "counts")
  df <- IdentifyVariants(object = counts, refallele = refallele, ...)
  return(df)
}

#' @importFrom SeuratObject LayerData
#' @rdname IdentifyVariants
#' @method IdentifyVariants StdAssay
#' @concept mito
#' @export
IdentifyVariants.StdAssay <- function(
  object,
  refallele,
  ...
) {
  counts <- GetLayerData(object = object, layer = "counts")
  df <- IdentifyVariants(object = counts, refallele = refallele, ...)
  return(df)
}

#' @importFrom SeuratObject DefaultAssay
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @rdname IdentifyVariants
#' @concept mito
#' @method IdentifyVariants Seurat
#' @export
IdentifyVariants.Seurat <- function(
  object,
  refallele,
  assay = NULL,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  assay.obj <- object[[assay]]
  df <- IdentifyVariants(object = assay.obj, refallele = refallele, ...)
  return(df)
}

####### Not exported

# Create sparse matrix from base counts
#
# Create a sparse position x cell matrix for
# containing read counts for each base in each
# cell, for + and - strands.
#
# @param basecounts A dataframe containing read counts at each position for each
# cell
# @param cells A lookup table giving the cell barcode numeric ID
# @param dna.base Used to specify the alternate allele
# @param maxpos specifies the end of the mtDNA genome (otherwise, the mat will
# be of wrong dim)
#' @importFrom Matrix sparseMatrix
#
# @return Returns a list of two sparse matrices
SparseMatrixFromBaseCounts <- function(basecounts, cells, dna.base, maxpos) {
  basecounts <- basecounts[basecounts$cellbarcode %in% names(x = cells), ,
    drop = FALSE
  ]
  # set dims so that cells or positions without counts are kept
  dims <- c(maxpos, length(x = cells))
  dimnames <- list(NULL, names(x = cells))
  fwd.mat <- sparseMatrix(
    i = basecounts$pos,
    j = unname(obj = cells[basecounts$cellbarcode]),
    x = basecounts$plus,
    dims = dims,
    dimnames = dimnames
  )
  rownames(x = fwd.mat) <- paste(
    dna.base,
    seq_len(length.out = nrow(fwd.mat)),
    "fwd",
    sep = "-"
  )
  rev.mat <- sparseMatrix(
    i = basecounts$pos,
    j = unname(obj = cells[basecounts$cellbarcode]),
    x = basecounts$minus,
    dims = dims,
    dimnames = dimnames
  )
  rownames(x = rev.mat) <- paste(
    dna.base,
    seq_len(length.out = nrow(rev.mat)),
    "rev",
    sep = "-"
  )
  return(list(fwd.mat, rev.mat))
}

# Compute total mitochondrial coverage
#
# Sum the counts for each base and each strand to
# find the total coverage at each mitochondrial base
# for each cell
#
# Rows are looked up by name ("<base>-<position>-<strand>"), so the result
# does not depend on the row order of the matrix.
#
# @param object A matrix containing coverages for each
# base and each strand
# @param verbose Display messages
# @return Returns a matrix
ComputeTotalCoverage <- function(object, verbose = TRUE) {
  if (verbose) {
    message("Computing total coverage per base")
  }
  mat.list <- list()
  for (letter in c("A", "C", "T", "G")) {
    for (strand in c("fwd", "rev")) {
      mat.list[[length(x = mat.list) + 1]] <- GetMutationMatrix(
        object = object, letter = letter, strand = strand
      )
    }
  }
  coverage <- Reduce(f = `+`, x = mat.list)
  coverage <- as.matrix(x = coverage)
  rownames(x = coverage) <- seq_along(along.with = rownames(x = coverage))
  return(coverage)
}

globalVariables(
  names = c("forward", "reverse", "variant"), package = "Signac"
)
# Process mutation for one DNA base
#
# @param object A matrix containing nucleotide counts for each base and strand
# of the genome. This should be a stacked matrix, such that the number of
# rows = 8 * the length of the genome.
# @param letter DNA base to process
# @param ref_alleles A dataframe containing reference genome alleles and
# position
# @param coverage Total coverage for all bases and strands
# @param verbose Display messages
#' @importFrom Matrix summary rowMeans rowSums
#' @importFrom data.table as.data.table
ProcessLetter <- function(
  object,
  letter,
  ref_alleles,
  coverage,
  stabilize_variance = TRUE,
  low_coverage_threshold = 10,
  verbose = TRUE
) {
  if (verbose) {
    message("Processing ", letter)
  }
  boo <- ref_alleles$ref != letter & ref_alleles$ref != "N"
  # drop = FALSE keeps one-variant and one-cell inputs 2-dimensional
  cov <- coverage[boo, , drop = FALSE]

  variant_name <- paste0(
    as.character(ref_alleles$pos),
    ref_alleles$ref,
    ">",
    letter
  )[boo]

  nucleotide <- paste0(
    ref_alleles$ref,
    ">",
    letter
  )[boo]

  position_filt <- ref_alleles$pos[boo]

  # get forward and reverse counts
  fwd.counts <- GetMutationMatrix(
    object = object,
    letter = letter,
    strand = "fwd"
  )[boo, , drop = FALSE]

  rev.counts <- GetMutationMatrix(
    object = object,
    letter = letter,
    strand = "rev"
  )[boo, , drop = FALSE]

  # convert to row, column, value
  fwd.ijx <- summary(fwd.counts)
  rev.ijx <- summary(rev.counts)

  # get bulk coverage stats
  bulk <- (rowSums(fwd.counts + rev.counts) / rowSums(cov))
  # replace NA (including NaN) with 0
  bulk[is.na(bulk)] <- 0

  # find correlation between strands for cells with >0 counts on either strand
  # group by variant (row) and find correlation between strand depth.
  # The two matrices do not necessarily share a sparsity pattern (they only do
  # when both strands retain explicit zeros, as they do straight out of
  # ReadMGATK), so join on (i, j) rather than binding the value columns
  colnames(x = fwd.ijx) <- c("i", "j", "forward")
  colnames(x = rev.ijx) <- c("i", "j", "reverse")
  both.strand <- merge(
    x = as.data.table(x = fwd.ijx),
    y = as.data.table(x = rev.ijx),
    by = c("i", "j"),
    all = TRUE
  )
  # an entry present on only one strand has zero counts on the other
  both.strand$forward[is.na(x = both.strand$forward)] <- 0
  both.strand$reverse[is.na(x = both.strand$reverse)] <- 0
  both.strand$i <- variant_name[both.strand$i]
  colnames(both.strand) <- c("variant", "cell_idx", "forward", "reverse")

  # data.table evaluates j even with no rows, and cor() fails on empty input
  cor_vec_val <- numeric(length = 0)
  if (nrow(x = both.strand) > 0) {
    cor_dt <- suppressWarnings(expr = both.strand[, list(cor = cor(
      x = forward, y = reverse, method = "pearson", use = "pairwise.complete"
    )), by = list(variant)])
    # Put in vector for convenience
    cor_vec_val <- cor_dt$cor
    names(cor_vec_val) <- as.character(cor_dt$variant)
  }

  # Compute the single-cell data
  mat <- (fwd.counts + rev.counts) / cov
  rownames(mat) <- variant_name
  # set NAs and NaNs to zero
  mat@x[!is.finite(mat@x)] <- 0

  # Stablize variances by replacing low coverage cells with mean
  if (stabilize_variance) {
    idx_mat <- which(cov < low_coverage_threshold, arr.ind = TRUE)
    idx_mat_mean <- bulk[idx_mat[, 1]]
    # build with explicit dims rather than padding with a (nrow, ncol) entry:
    # a padding entry with x = 1 would zero (or, if that entry is also low
    # coverage, negate) the last variant's value in the last cell
    ones <- 1 - sparseMatrix(
      i = idx_mat[, 1],
      j = idx_mat[, 2],
      x = rep(x = 1, times = nrow(x = idx_mat)),
      dims = dim(x = mat)
    )
    means_mat <- sparseMatrix(
      i = idx_mat[, 1],
      j = idx_mat[, 2],
      x = as.numeric(x = idx_mat_mean),
      dims = dim(x = mat)
    )
    mmat2 <- mat * ones + means_mat
    variance <- SparseRowVar(x = mmat2)
  } else {
    variance <- SparseRowVar(x = mat)
  }
  detected <- (fwd.counts >= 2) + (rev.counts >= 2)

  # Compute per-mutation summary statistics
  var_summary_df <- data.frame(
    position = position_filt,
    nucleotide = nucleotide,
    variant = variant_name,
    vmr = variance / (bulk + 0.00000000001),
    mean = round(x = bulk, digits = 7),
    variance = round(x = variance, digits = 7),
    n_cells_conf_detected = rowSums(x = detected == 2),
    n_cells_over_5 = rowSums(x = mat >= 0.05),
    n_cells_over_10 = rowSums(x = mat >= 0.10),
    n_cells_over_20 = rowSums(x = mat >= 0.20),
    strand_correlation = cor_vec_val[variant_name],
    mean_coverage = rowMeans(x = cov),
    stringsAsFactors = FALSE,
    row.names = variant_name
  )
  return(var_summary_df)
}

# Extract mutation matrix
#
# Subset the mitochondrial count matrix by nucleotide
# and strand.
#
# @param object A matrix containing counts for each
# mitochondrial base and strand
# @param letter Which DNA base to use (A, T, C, G)
# @param strand Which strand to use (fwd, rev)
# @return Returns a sparse matrix
GetMutationMatrix <- function(object, letter, strand) {
  keep.rows <- paste(
    letter,
    seq_len(length.out = nrow(x = object) / 8),
    strand,
    sep = "-"
  )
  missing.rows <- setdiff(x = keep.rows, y = rownames(x = object))
  if (length(x = missing.rows) > 0) {
    stop(
      "Count matrix is missing ", length(x = missing.rows), " rows, ",
      "for example: ", paste(head(x = missing.rows, n = 3), collapse = ", "),
      ". Row names should be <base>-<position>-<strand>, as returned by ",
      "ReadMGATK()"
    )
  }
  return(object[keep.rows, , drop = FALSE])
}

#' Read MQuad output
#'
#' Read output files from MQuad
#' (<https://github.com/single-cell-genetics/MQuad>).
#'
#' @param dir Path to directory containing MQuad output files
#' @param cb Path to file containing cell barcodes used to
#' run MQuad
#' @param verbose Display messages
#'
#' @return Returns a list containing two sparse matrices of
#' alternate allele depth (AD) and total depth (DP) counts.
#'
#' The AD matrix contains the counts to the alternate
#' allele for the informative mt variant in each cell.
#'
#' The DP matrix contains the total number of counts
#' for the informative mt variant in each cell.
#'
#' @export
#' @concept mito
#' @importFrom utils read.delim
#' @importFrom Matrix readMM drop0
ReadMQuad <- function(dir, cb, verbose = TRUE) {
  if (!dir.exists(dir)) {
    stop("MQuad output directory not found")
  }
  if (!file.exists(cb)) {
    stop("Cell barcode file not found")
  }

  ad.path <- list.files(
    path = dir, pattern = "passed_ad\\.mtx$",
    full.names = TRUE
  )
  dp.path <- list.files(
    path = dir, pattern = "passed_dp\\.mtx$",
    full.names = TRUE
  )
  variants.path <- list.files(
    path = dir, pattern = "passed_variant_names\\.txt$",
    full.names = TRUE
  )

  if (length(ad.path) != 1) {
    stop("Expected one AD matrix file, found ", length(ad.path))
  }
  if (length(dp.path) != 1) {
    stop("Expected one DP matrix file, found ", length(dp.path))
  }
  if (length(variants.path) != 1) {
    stop("Expected one variants file, found ",
         length(variants.path))
  }

  if (verbose) {
    message("Reading AD and DP sparse matrices...")
  }

  barcodes <- read.delim(
    file = cb, header = FALSE
  )[[1]]
  variants <- read.delim(
    file = variants.path, header = FALSE
  )[[1]]

  ad_matrix <- drop0(as(readMM(ad.path), "CsparseMatrix"))
  dp_matrix <- drop0(as(readMM(dp.path), "CsparseMatrix"))

  if (length(barcodes) != ncol(ad_matrix)) {
    stop(
      "Number of barcodes do not match the columns ",
      "of the matrices"
    )
  }

  colnames(ad_matrix) <- barcodes
  colnames(dp_matrix) <- barcodes
  rownames(ad_matrix) <- variants
  rownames(dp_matrix) <- variants

  return(list(AD_matrix = ad_matrix, DP_matrix = dp_matrix))
}
