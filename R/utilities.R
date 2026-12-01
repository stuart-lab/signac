#' @include generics.R
#' @importFrom utils globalVariables
NULL


#' Add chromatin module
#'
#' Compute chromVAR deviations for groups of peaks. The goal of this function is
#' similar to that of [Seurat::AddModuleScore()] except that it is
#' designed for single-cell chromatin data. The chromVAR deviations for each
#' group of peaks will be added to the object metadata.
#'
#' @param object A Seurat object
#' @param features A named list of features to include in each module. The name
#' of each element in the list will be used to name the modules computed, which
#' will be stored in the object metadata.
#' @param genome A BSgenome object
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param layer Name of layer to use. If NULL, use the default layer.
#' @param verbose Display messages
#' @param ... Additional arguments passed to `RunChromVAR`
#'
#' @return Returns a Seurat object
#'
#' @importFrom fastmatch fmatch
#' @importFrom Matrix sparseMatrix
#' @importFrom SeuratObject DefaultAssay LayerData AddMetaData
#'
#' @export
#' @concept utilities
AddChromatinModule <- function(
  object,
  features,
  genome,
  assay = NULL,
  layer = NULL,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "GRangesAssay")) {
    stop("The requested assay is not a GRangesAssay")
  }

  features <- lapply(X = features, FUN = unique)
  feat.idx <- lapply(
    X = features,
    FUN = fmatch,
    table = rownames(x = object[[assay]])
  )
  has.missing <- vapply(X = feat.idx, FUN = anyNA, FUN.VALUE = logical(1L))
  if (any(has.missing)) {
    warning(
      "Some features are not present in the ", assay, " assay and were ",
      "removed from modules: ",
      paste(names(x = features)[has.missing], collapse = ", "),
      call. = FALSE,
      immediate. = TRUE
    )
  }
  feat.idx <- lapply(X = feat.idx, FUN = function(x) x[!is.na(x = x)])
  n.found <- lengths(x = feat.idx)
  if (any(n.found == 0)) {
    stop(
      "No features found in the ", assay, " assay for module(s): ",
      paste(names(x = features)[n.found == 0], collapse = ", "),
      call. = FALSE
    )
  }
  j <- rep(x = seq_along(along.with = feat.idx), times = n.found)

  # construct sparse matrix with features
  mat <- sparseMatrix(
    i = unlist(x = feat.idx, use.names = FALSE),
    j = unlist(x = j, use.names = FALSE),
    x = 1,
    dims = c(nrow(x = object[[assay]]), length(x = features))
  )
  rownames(x = mat) <- rownames(x = object[[assay]])
  colnames(x = mat) <- names(x = features)

  # run chromVAR
  cv <- RunChromVAR(
    object = object[[assay]],
    layer = layer,
    motif.matrix = mat,
    genome = genome,
    verbose = verbose,
    ...
  )

  # add module scores to metadata
  chromvar.data <- as.matrix(x = LayerData(object = cv, layer = "data"))
  object <- AddMetaData(
    object = object,
    metadata = as.data.frame(x = t(x = chromvar.data))
  )
  return(object)
}

globalVariables(names = c("group", "readcount"), package = "Signac")
#' Average Counts
#'
#' Compute the mean counts per group of cells for a given assay
#'
#' @param object A Seurat object
#' @param assay Name of assay to use. Default is the active assay
#' @param group.by Grouping variable to use. Default is the active identities
#' @param verbose Display messages
#'
#' @importFrom SeuratObject DefaultAssay Idents
#' @importFrom dplyr group_by summarize
#' @export
#' @concept utilities
#' @return Returns a dataframe
#' @examples
#' AverageCounts(atac_small)
AverageCounts <- function(
  object,
  assay = NULL,
  group.by = NULL,
  verbose = TRUE
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (is.null(x = group.by)) {
    group.by <- Idents(object = object)
  } else {
    group.by <- object[[group.by, drop = TRUE]]
  }
  # pull nCount_ column
  col.use <- paste0("nCount_", assay)
  total.df <- object[[col.use]]
  colnames(x = total.df) <- "readcount"
  total.df$cell <- rownames(x = total.df)
  total.df$group <- group.by[total.df$cell]
  total.df <- group_by(total.df, group)
  if (verbose) {
    message("Computing average counts per group")
  }
  group.means <- summarize(.data = total.df, mn = mean(x = readcount))
  results <- group.means$mn
  names(x = results) <- group.means$group
  return(results)
}

#' Accessible peaks
#'
#' Find accessible peaks in a set of cells
#'
#' @param object A Seurat object
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param layer Name of layer to use. If NULL, use the default layer.
#' @param idents A set of identity classes to find accessible peaks for
#' @param cells A vector of cells to find accessible peaks for
#' @param min.cells Minimum number of cells with the peak accessible (>0 counts)
#' for the peak to be called accessible
#' @export
#' @concept utilities
#' @importFrom SeuratObject WhichCells DefaultAssay
#' @importFrom Matrix rowSums
#' @return Returns a vector of peak names
AccessiblePeaks <- function(
  object,
  assay = NULL,
  layer = NULL,
  idents = NULL,
  cells = NULL,
  min.cells = 10
) {
  assay <- assay %||% DefaultAssay(object = object)
  cells <- cells %||% WhichCells(object, idents = idents)
  n.open <- SumOverLayers(
    object = object[[assay]],
    layer = layer,
    cells = cells,
    FUN = function(mat, cells) rowSums(x = mat > 0)
  )[, 1]
  peaks <- names(x = n.open)[n.open >= min.cells]
  return(peaks)
}

#' Cells per group
#'
#' Count the number of cells in each group
#'
#' @param object A Seurat object
#' @param group.by A grouping variable. Default is the active identities
#' @importFrom SeuratObject Idents
#' @export
#' @concept utilities
#' @return Returns a vector
#' @examples
#' CellsPerGroup(atac_small)
CellsPerGroup <- function(
  object,
  group.by = NULL
) {
  if (is.null(x = group.by)) {
    cellgroups <- Idents(object = object)
  } else {
    meta.data <- object[[]]
    cellgroups <- meta.data[[group.by]]
  }
  cells.per.group <- table(cellgroups, useNA = "always")
  lut <- as.vector(x = cells.per.group)
  names(x = lut) <- names(x = cells.per.group)
  return(lut)
}

#' Sorts cell metadata variable by similarity using hierarchical clustering
#'
#' Compute distance matrix from a feature/variable matrix and
#' perform hierarchical clustering to order variables (for example, cell types)
#' according to their similarity.
#'
#' @param object A Seurat object containing single-cell data.
#' @param layer The layer of the data to use (default is "data").
#' @param assay Name of assay to use. If NULL, use the default assay
#' @param label Metadata attribute to sort. If NULL,
#' uses the active identities.
#' @param dendrogram Logical, whether to plot the dendrogram (default is FALSE).
#' @param method The distance method to use for hierarchical clustering
#' (default is 'euclidean', other options from [stats::dist()] are
#' 'maximum', 'manhattan', 'canberra', 'binary' and 'minkowski').
#' @param verbose Display messages
#'
#' @return The Seurat object with metadata variable reordered by similarity.
#' If the metadata variable was a character vector, it will be converted to a
#' factor and the factor levels set according to the similarity ordering. If
#' active identities were used (`label=NULL`), the levels will be updated
#' according to similarity ordering.
#'
#' @examples
#' atac_small$test <- sample(1:10, ncol(atac_small), replace = TRUE)
#' atac_small <- SortIdents(object = atac_small, label = "test")
#' print(levels(atac_small$test))
#'
#' @importFrom stats dist hclust
#' @importFrom SeuratObject Layers Idents Idents<- DefaultAssay LayerData
#' @concept utilities
#' @export
SortIdents <- function(
  object,
  layer = "data",
  assay = NULL,
  label = NULL,
  dendrogram = FALSE,
  method = "euclidean",
  verbose = TRUE
) {
  allowed.methods <- c(
    "euclidean", "maximum", "manhattan",
    "canberra", "binary", "minkowski"
  )
  if (!(method %in% allowed.methods)) {
    stop(
      "Selected method must be one of: ",
      paste(allowed.methods, collapse = ", ")
    )
  }
  if (is.null(x = label)) {
    cell_types <- Idents(object = object)
    uniq_cell_types <- unique(x = cell_types[!is.na(x = cell_types)])
  } else {
    if (length(x = label) > 1) {
      stop("Label must be a single character vector or NULL")
    }
    if (!(label %in% colnames(x = object[[]]))) {
      stop("Requested metadata '", label, "' not present in object")
    }
    cell_types <- object[[label]][, 1]
    uniq_cell_types <- unique(x = cell_types[!is.na(x = cell_types)])
  }

  if (length(x = uniq_cell_types) / ncol(x = object) > 0.7) {
    stop("Most cells have a different value for the requested metadata variable.
           Are you sure this is a categorical variable?")
  }
  if (length(x = uniq_cell_types) < 3) {
    stop("Must have at least three different groups to sort")
  }
  if (verbose) {
    message(
      "Creating pseudobulk profiles for ",
      length(x = uniq_cell_types),
      " cell groups"
    )
  }

  pseudobulk <- AverageCountMatrix(
    object = object,
    assay = assay,
    group.by = label,
    layer = layer
  )

  # Calculate distance matrix and perform hierarchical clustering
  if (verbose) {
    message("Computing ", method, " distance between pseudobulk profiles")
  }
  distance_matrix <- dist(x = t(x = pseudobulk), method = method)
  if (verbose) {
    message("Clustering distance matrix")
  }
  hc <- hclust(d = distance_matrix)

  if (dendrogram) {
    plot(hc,
      main = paste0("Assay: ", assay, "   Layer: ", layer),
      xlab = label %||% "Idents",
      sub = "", cex = 0.9
    )
  }

  ordered_cell_types <- colnames(x = pseudobulk)[hc$order]
  if (is.null(x = label)) {
    Idents(object = object) <- factor(
      x = Idents(object = object),
      levels = ordered_cell_types
    )
  } else {
    object[[label]] <- factor(
      x = object[[label]][, 1],
      levels = ordered_cell_types
    )
  }
  return(object)
}

#' @importFrom SeuratObject DefaultAssay LayerData Layers
#' @importFrom Matrix Diagonal tcrossprod rowSums
AverageCountMatrix <- function(
  object,
  layer = "counts",
  assay = NULL,
  group.by = NULL,
  idents = NULL
) {
  assay <- assay %||% DefaultAssay(object = object)
  ident.matrix <- BinaryIdentMatrix(
    object = object,
    group.by = group.by,
    idents = idents
  )
  collapsed.counts <- SumOverLayers(
    object = object[[assay]],
    layer = layer,
    cells = colnames(x = ident.matrix),
    FUN = function(mat, cells) {
      mat %*% as.matrix(x = t(x = ident.matrix[, cells, drop = FALSE]))
    }
  )
  avg.counts <- tcrossprod(
    x = collapsed.counts,
    y = Diagonal(x = 1 / rowSums(x = ident.matrix))
  )
  # tcrossprod with a diagonal matrix drops the dimnames
  dimnames(x = avg.counts) <- dimnames(x = collapsed.counts)
  return(as.matrix(x = avg.counts))
}

# Create binary cell x class matrix of group membership
#' @importFrom Matrix sparseMatrix
BinaryIdentMatrix <- function(object, group.by = NULL, idents = NULL) {
  group.idents <- GetGroups(
    object = object,
    group.by = group.by,
    idents = idents
  )
  na.group <- is.na(x = group.idents)
  if (any(na.group)) {
    warning(
      "Removing ", sum(na.group), " cells with an NA group label",
      call. = FALSE,
      immediate. = TRUE
    )
    group.idents <- group.idents[!na.group]
  }
  if (length(x = group.idents) == 0) {
    stop("No cells with a group label", call. = FALSE)
  }
  cell.idx <- seq_along(along.with = names(x = group.idents))
  unique.groups <- as.character(x = unique(x = group.idents))
  ident.idx <- seq_along(along.with = unique.groups)
  names(x = ident.idx) <- unique.groups
  ident.matrix <- sparseMatrix(
    i = ident.idx[as.character(x = group.idents)],
    j = cell.idx,
    x = 1
  )
  colnames(x = ident.matrix) <- names(x = group.idents)
  rownames(x = ident.matrix) <- unique.groups
  ident.matrix <- as(object = ident.matrix, Class = "CsparseMatrix")
  return(ident.matrix)
}

#' Sparse matrix correlation
#'
#' Compute the Pearson correlation matrix between
#' columns of two sparse matrices.
#'
#' Originally from
#' <https://stackoverflow.com/questions/5888287/running-cor-or-any-variant-over-a-sparse-matrix-in-r>
#' and the qlcMatrix package.
#'
#' @param X A matrix
#' @param Y A matrix
#' @param cov return covariance matrix
#' @export
#' @keywords internal
#' @author Michael Cysouw, Karsten Looschen
#' @importMethodsFrom Matrix colMeans
# covmat uses E[(X-muX)'(Y-muY)] = E[X'Y] - muX'muY
# with sample correction n/(n-1) this leads to cov = ( X'Y - n*muX'muY ) / (n-1)
#
# the sd in the case Y!=NULL uses E[X-mu]^2 = E[X^2]-mu^2
# with sample correction n/(n-1) this leads to sd^2 = ( X^2 - n*mu^2 ) / (n-1)
#
# Note that results larger than 1e4 x 1e4 will become very slow, because the
# resulting matrix is not sparse anymore.
corSparse <- function(X, Y = NULL, cov = FALSE) {
  X <- as(object = X, Class = "CsparseMatrix")
  n <- nrow(x = X)
  muX <- colMeans(x = X)

  if (!is.null(x = Y)) {
    if (nrow(x = X) != nrow(x = Y)) {
      stop("Matrices must contain the same number of rows")
    }
    Y <- as(object = Y, Class = "CsparseMatrix")
    muY <- colMeans(x = Y)
    covmat <- (
      as.matrix(x = crossprod(x = X, y = Y)) - n * tcrossprod(x = muX, y = muY)
    ) / (n - 1)
    sdvecX <- sqrt((colSums(x = X^2) - n * muX^2) / (n - 1))
    sdvecY <- sqrt((colSums(x = Y^2) - n * muY^2) / (n - 1))
    cormat <- covmat / tcrossprod(x = sdvecX, y = sdvecY)
  } else {
    covmat <- (as.matrix(crossprod(x = X)) - n * tcrossprod(x = muX)) / (n - 1)
    sdvec <- sqrt(x = diag(x = covmat))
    cormat <- covmat / tcrossprod(x = sdvec)
  }
  if (cov) {
    dimnames(x = covmat) <- NULL
    return(covmat)
  } else {
    dimnames(x = cormat) <- NULL
    return(cormat)
  }
}

#' Extract genomic ranges from EnsDb object
#'
#' Pulls the transcript information for all chromosomes from an EnsDb object.
#' This wraps [biovizBase::crunch()] and applies the extractor
#' function to all chromosomes present in the EnsDb object.
#'
#' @param ensdb An EnsDb object
#' @param standard.chromosomes Keep only standard chromosomes
#' @param biotypes Biotypes to keep
#' @param verbose Display messages
#'
#' @importFrom GenomeInfoDb keepStandardChromosomes
#' @importFrom Seqinfo seqinfo
#' @importFrom pbapply pblapply
#' @concept utilities
#' @export
GetGRangesFromEnsDb <- function(
  ensdb,
  standard.chromosomes = TRUE,
  biotypes = c("protein_coding", "lincRNA", "rRNA", "processed_transcript"),
  verbose = TRUE
) {
  if (!requireNamespace("biovizBase", quietly = TRUE)) {
    stop(
      "Please install biovizBase\n",
      "https://www.bioconductor.org/packages/biovizBase/"
    )
  }
  # convert seqinfo to granges
  whole.genome <- as(object = seqinfo(x = ensdb), Class = "GRanges")
  if (standard.chromosomes) {
    whole.genome <- keepStandardChromosomes(
      x = whole.genome, pruning.mode = "coarse"
    )
  }

  # extract genes from each chromosome
  my_lapply <- ifelse(test = verbose, yes = pblapply, no = lapply)
  tx <- my_lapply(X = seq_along(whole.genome), FUN = function(x) {
    suppressMessages(expr = biovizBase::crunch(
      obj = ensdb,
      which = whole.genome[x],
      columns = c("tx_id", "gene_name", "gene_id", "gene_biotype")
    ))
  })

  # combine
  tx <- do.call(what = c, args = tx)
  tx <- tx[tx$gene_biotype %in% biotypes]
  return(tx)
}

#' Find transcriptional start sites
#'
#' Get the TSS positions from a set of genomic ranges containing gene positions.
#' Ranges can contain exons, introns, UTRs, etc, rather than the whole
#' transcript. By default, only protein coding gene biotypes are included in
#' the output.
#'
#' @param ranges A GRanges object containing gene annotations.
#' @param biotypes Gene biotypes to include, matched against the `gene_biotype`
#' (or GENCODE `gene_type`) column. If NULL, use all biotypes in the supplied
#' gene annotation.
#' @importFrom GenomicRanges resize
#' @importFrom S4Vectors mcols
#' @export
#' @concept utilities
GetTSSPositions <- function(ranges, biotypes = "protein_coding") {
  if (is.null(x = ranges)) {
    stop("No genomic ranges provided")
  }
  if (!is.null(x = biotypes)) {
    annot.cols <- colnames(x = mcols(x = ranges))
    if ("gene_biotype" %in% annot.cols) {
      gene.biotypes <- ranges$gene_biotype
    } else if ("gene_type" %in% annot.cols) {
      # gencode annotations store the biotype as gene_type
      gene.biotypes <- ranges$gene_type
    } else {
      stop("Gene annotation does not contain gene_biotype information")
    }
    ranges <- ranges[gene.biotypes %in% biotypes]
  }
  gene.ranges <- GetGeneRanges(ranges = ranges)
  # shrink to TSS position
  tss <- resize(gene.ranges, width = 1, fix = "start")
  return(tss)
}

#' Extend
#'
#' Resize GenomicRanges upstream and or downstream.
#' From <https://support.bioconductor.org/p/78652/>
#'
#' @param x A range
#' @param upstream Length to extend upstream
#' @param downstream Length to extend downstream
#' @param from.midpoint Count bases from region midpoint,
#' rather than the 5' or 3' end for upstream and downstream
#' respectively.
#'
#' @details Extended ranges are trimmed to the sequence bounds when the
#' sequence lengths are known. Ranges on non-circular sequences are always
#' clipped so that they do not start before position 1, even when the sequence
#' lengths are unknown.
#'
#' @importFrom GenomicRanges trim
#' @importFrom Seqinfo isCircular seqnames
#' @importFrom BiocGenerics start strand end width
#' @importMethodsFrom GenomicRanges strand start end width
#' @importFrom IRanges ranges IRanges "ranges<-"
#' @export
#' @concept utilities
#' @return Returns a [GenomicRanges::GRanges()] object
#' @examples
#' Extend(x = granges(atac_small), upstream = 100, downstream = 100)
Extend <- function(
  x,
  upstream = 0,
  downstream = 0,
  from.midpoint = FALSE
) {
  if (any(strand(x = x) == "*")) {
    warning("'*' ranges were treated as '+'")
  }
  on_plus <- strand(x = x) == "+" | strand(x = x) == "*"
  if (from.midpoint) {
    midpoints <- start(x = x) + (width(x = x) / 2)
    new_start <- midpoints - ifelse(
      test = on_plus, yes = upstream, no = downstream
    )
    new_end <- midpoints + ifelse(
      test = on_plus, yes = downstream, no = upstream
    )
  } else {
    new_start <- start(x = x) - ifelse(
      test = on_plus, yes = upstream, no = downstream
    )
    new_end <- end(x = x) + ifelse(
      test = on_plus, yes = downstream, no = upstream
    )
  }
  # trim() only acts on sequences with a known length, so also make sure
  # that a range never extends past the start of a linear sequence
  circular <- isCircular(x = x)[as.character(x = seqnames(x = x))] %in% TRUE
  new_start <- as.vector(x = new_start)
  new_start[!circular] <- pmax(new_start[!circular], 1)
  ranges(x = x) <- IRanges(start = new_start, end = new_end)
  x <- trim(x = x)
  return(x)
}

#' Get cells in a region
#'
#' Extract cell names containing reads mapped within a given genomic region
#'
#' @param tabix Tabix object
#' @param region A string giving the region to extract from the fragments file
#' @param cells Vector of cells to include in output. If NULL, include all cells
#'
#' @importFrom Rsamtools scanTabix
#' @importFrom methods is
#' @importFrom fastmatch fmatch
#' @export
#' @concept utilities
#' @return Returns a list
#' @examples
#' fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
#' GetCellsInRegion(tabix = fpath, region = "chr1:10245-762629")
GetCellsInRegion <- function(tabix, region, cells = NULL) {
  if (!is(object = region, class2 = "GRanges")) {
    region <- GRanges(region)
  }
  reads <- scanTabix(file = tabix, param = region)
  s <- reads[[which(x = lengths(x = reads) > 0)[1]]]
  if (length(x = s) > 0) {
    ncol_frags <- lengths(x = gregexpr(pattern = "\t", text = s[1]))[[1]] + 1
  } else {
    ncol_frags <- 5
  }
  reads <- lapply(X = reads, FUN = ExtractCell, ncol = ncol_frags)
  if (!is.null(x = cells)) {
    reads <- sapply(X = reads, FUN = function(x) {
      x <- x[fmatch(x = x, table = cells, nomatch = 0L) > 0L]
      if (length(x = x) == 0) {
        return(NULL)
      } else {
        return(x)
      }
    }, simplify = FALSE)
  }
  return(reads)
}

#' Get gene coordinates
#'
#' Extract the genomic range spanned by all annotated features (for example,
#' transcripts and exons) of a gene stored in the annotations within an object.
#' If the gene name is annotated on more than one chromosome, only the first
#' chromosome is used, with a warning.
#'
#' @param object A Seurat object
#' @param gene Name of a gene to extract
#' @param assay Name of assay to use
#'
#' @importFrom SeuratObject DefaultAssay
#' @importFrom IRanges IRanges start end
#' @importFrom Seqinfo seqnames
#' @export
#' @concept utilities
#' @examples
#' LookupGeneCoords(atac_small, gene = "MIR1302-10")
LookupGeneCoords <- function(object, gene, assay = NULL) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("The requested assay is not a ChromatinAssay5")
  }
  annotations <- Annotation(object = object[[assay]])
  if (is.null(x = annotations)) {
    warning("No gene annotations stored in requested assay.")
    return(NULL)
  }
  isgene <- annotations$gene_name == gene
  isgene <- !is.na(x = isgene) & isgene
  annot.sub <- annotations[isgene]
  if (length(x = annot.sub) == 0) {
    return(NULL)
  } else {
    # e.g. pseudoautosomal genes are annotated on both X and Y
    annot.chr <- as.character(x = seqnames(x = annot.sub))
    gene.chr <- unique(x = annot.chr)
    if (length(x = gene.chr) > 1) {
      warning(
        gene, " is annotated on more than one chromosome (",
        paste(gene.chr, collapse = ", "), "). Using ", gene.chr[[1]],
        call. = FALSE
      )
      annot.sub <- annot.sub[annot.chr == gene.chr[[1]]]
    }
    gr <- GRanges(
      seqnames = as.character(x = seqnames(x = annot.sub))[[1]],
      ranges = IRanges(
        start = min(start(x = annot.sub)),
        end = max(end(x = annot.sub))
      )
    )
    return(gr)
  }
}

#' Match DNA sequence characteristics
#'
#' Return a vector if genomic regions that match the distribution of a set of
#' query regions for any given set of characteristics, specified in the input
#' `meta.feature` dataframe.
#'
#' If multiple features are to be matched (for example, GC content and overall
#' accessibility), the features are first transformed so that they are
#' uncorrelated with each other using a Cholesky decomposition. Each candidate
#' region is then assigned to its nearest query region in this decorrelated
#' space, using Euclidean distance.
#'
#' Ties between equally close regions (common for fixed-width peaks with
#' identical GC content) are broken at random using `random.seed`, without
#' changing the global random number generator state.
#'
#' @param meta.feature A dataframe containing DNA sequence information for
#' features to choose from
#' @param query.feature A dataframe containing DNA sequence information for
#' features to match.
#' @param n Number of regions to select, with characteristics matching the query
#' @param features.match Which features of the query to match when selecting a
#' set of regions. A vector of column names present in the feature metadata can
#' be supplied to match multiple characteristics at once. Default is GC content.
#' @param random.seed Random seed used to break ties between equally close
#' regions.
#' @param verbose Display messages
#' @param ... Arguments passed to other functions
#' @return Returns a character vector
#'
#' @importFrom stats na.omit cov
#' @export
#' @concept utilities
#' @concept motifs
#' @examples
#' metafeatures <- atac_small[["peaks"]][[]]
#' query.feature <- metafeatures[1:10, ]
#' features.choose <- metafeatures[11:nrow(metafeatures), ]
#' MatchRegionStats(
#'   meta.feature = features.choose,
#'   query.feature = query.feature,
#'   features.match = "GC.percent",
#'   n = 10
#' )
#' @importFrom stats var runif
#' @importFrom withr with_seed
MatchRegionStats <- function(
  meta.feature,
  query.feature,
  features.match = c("GC.percent"),
  n = 10000,
  random.seed = 1234,
  verbose = TRUE,
  ...
) {
  if (!inherits(x = meta.feature, what = "data.frame")) {
    stop("meta.feature should be a data.frame")
  }
  if (!inherits(x = query.feature, what = "data.frame")) {
    stop("query.feature should be a data.frame")
  }
  if (length(x = features.match) == 0) {
    stop("Must supply at least one sequence characteristic to match")
  }
  features.match <- unique(x = features.match)

  missing.q <- features.match[
    !(features.match %in% colnames(x = query.feature))
  ]
  missing.bg <- features.match[
    !(features.match %in% colnames(x = meta.feature))
  ]
  missing.feat <- unique(c(missing.bg, missing.q))

  if (length(x = missing.feat) > 0) {
    if ("GC.percent" %in% missing.feat) {
      stop(
        "GC.percent not present in meta.features.",
        " Run RegionStats to compute GC.percent for each feature."
      )
    } else {
      stop(
        paste(missing.feat, collapse = ", "), " not present in meta.features"
      )
    }
  }

  # check for missing values in query features
  query.feature <- query.feature[, features.match, drop = FALSE]
  if (any(is.na(x = query.feature))) {
    stop("Query features contain NA values for requested features")
  }

  # remove features that have NA for any of the features to match
  meta.feature <- na.omit(object = meta.feature[, features.match, drop = FALSE])
  if (nrow(x = meta.feature) < n) {
    n <- nrow(x = meta.feature)
    warning("Requested more features than present in supplied data.
            Returning ", n, " features")
  }

  # remove zero-variance features (carry no information for matching)
  mat <- as.matrix(x = meta.feature)
  feat.var <- apply(X = mat, MARGIN = 2, FUN = var)
  zero.var <- feat.var == 0
  if (any(zero.var)) {
    dropped <- features.match[zero.var]
    warning(
      "Removing features with zero variance: ",
      paste(dropped, collapse = ", ")
    )
    features.match <- features.match[!zero.var]
    if (length(x = features.match) == 0) {
      stop("No features with non-zero variance remain for matching")
    }
    mat <- mat[, features.match, drop = FALSE]
    query.feature <- query.feature[, features.match, drop = FALSE]
  }

  # decorrelate features via Cholesky decomposition
  q_mat <- as.matrix(x = query.feature)
  if (length(x = features.match) == 1) {
    # single feature: no decorrelation needed
    trans_mf <- mat
    trans_qf <- q_mat
  } else {
    cov_mat <- cov(x = mat)
    # chol() fails when a feature is a linear combination of the others
    chol_cov_mat <- tryCatch(
      expr = chol(x = cov_mat),
      error = function(e) {
        stop(
          "Cannot decorrelate the features in features.match (",
          paste(features.match, collapse = ", "), "): at least one feature ",
          "is a linear combination of the others, for example an identical ",
          "column. Remove redundant features from features.match.",
          call. = FALSE
        )
      }
    )
    trans_mf <- t(x = forwardsolve(l = t(x = chol_cov_mat), t(x = mat)))
    trans_qf <- t(x = forwardsolve(l = t(x = chol_cov_mat), t(x = q_mat)))
  }
  if (!is.matrix(x = trans_mf)) {
    trans_mf <- matrix(trans_mf, nrow = nrow(x = mat))
  }
  if (!is.matrix(x = trans_qf)) {
    trans_qf <- matrix(trans_qf, nrow = nrow(x = q_mat))
  }
  colnames(x = trans_mf) <- features.match
  colnames(x = trans_qf) <- features.match

  # nearest-neighbor matching: assign each background region to its closest
  # query region in the decorrelated feature space, then select from those
  # assignments in rounds so that the selection follows the query distribution
  if (verbose) {
    message("Matching region characteristics using nearest-neighbor distance")
  }
  n_bg <- nrow(x = trans_mf)
  n_q <- nrow(x = trans_qf)
  sq_q <- rowSums(x = trans_qf^2)
  # distances within a relative tolerance of 1e-8 (scaled by the squared norms
  # involved) are treated as ties
  max_sq_q <- max(sq_q)

  # draw only what is needed: LinkPeaks calls this once per peak
  rand <- with_seed(seed = random.seed, code = list(
    tie = if (n_q > 1) runif(n = n_bg),
    order = runif(n = n_bg),
    round = if (n_q > 1) runif(n = n_bg)
  ))

  if (ncol(x = trans_qf) == 1) {
    # single feature: search the sorted query values rather than computing
    # every distance
    q <- trans_qf[, 1]
    x <- trans_mf[, 1]
    q_order <- order(q)
    q_sorted <- q[q_order]
    i <- findInterval(x = x, vec = q_sorted)
    best <- pmin(
      (x - q_sorted[pmax(i, 1L)])^2,
      (x - q_sorted[pmin(i + 1L, n_q)])^2
    )
    # tied query values form a contiguous run of q_sorted; pick one at random
    reach <- sqrt(best + 1e-8 * (x^2 + max_sq_q))
    from <- findInterval(x = x - reach, vec = q_sorted, left.open = TRUE) + 1L
    k <- findInterval(x = x + reach, vec = q_sorted) - from + 1L
    pick <- if (n_q > 1) floor(x = rand$tie * k) else 0L
    nearest_q <- q_order[from + pick]
    min_dists <- (x - q[nearest_q])^2
  } else {
    min_dists <- numeric(length = n_bg)
    nearest_q <- integer(length = n_bg)

    # process in chunks to limit memory usage
    chunk_size <- max(1L, as.integer(x = floor(x = 1e7 / n_q)))
    n_chunks <- ceiling(x = n_bg / chunk_size)

    for (ch in seq_len(length.out = n_chunks)) {
      idx_start <- (ch - 1L) * chunk_size + 1L
      idx_end <- min(ch * chunk_size, n_bg)
      chunk_idx <- idx_start:idx_end
      bg_chunk <- trans_mf[chunk_idx, , drop = FALSE]
      sq_bg <- rowSums(x = bg_chunk^2)
      cross <- bg_chunk %*% t(x = trans_qf)
      # squared Euclidean distance: ||bg - q||^2 = ||bg||^2 + ||q||^2 - 2*bg'q
      dist_mat <- outer(X = sq_bg, Y = sq_q, FUN = "+") - 2 * cross
      nearest <- max.col(m = -dist_mat, ties.method = "first")
      best <- dist_mat[cbind(seq_along(along.with = chunk_idx), nearest)]
      if (n_q > 1) {
        # assign candidates tied between query regions to one at random
        tol <- 1e-8 * (sq_bg + max_sq_q)
        tied <- dist_mat <= best + tol
        n_tied <- rowSums(x = tied)
        tied_rows <- which(x = n_tied > 1)
        if (length(x = tied_rows) > 0) {
          w <- which(x = tied[tied_rows, , drop = FALSE], arr.ind = TRUE)
          w <- w[order(w[, 1], w[, 2]), , drop = FALSE]
          k <- n_tied[tied_rows]
          pick <- floor(x = rand$tie[chunk_idx[tied_rows]] * k) + 1L
          offset <- cumsum(x = c(0L, k[-length(x = k)]))
          nearest[tied_rows] <- w[offset + pick, 2]
          best[tied_rows] <- dist_mat[cbind(tied_rows, nearest[tied_rows])]
        }
      }
      nearest_q[chunk_idx] <- nearest
      min_dists[chunk_idx] <- best
    }
  }
  # rank candidates within each query region, breaking ties at random
  ord <- order(nearest_q, min_dists, rand$order)
  round <- integer(length = n_bg)
  round[ord] <- sequence(nvec = tabulate(bin = nearest_q, nbins = n_q))
  # take one candidate per query region per round, in random order within a
  # round so that a partial final round favours no query region
  selection.order <- if (n_q > 1) order(round, rand$round) else order(round)
  feature.select <- rownames(x = meta.feature)[
    selection.order[seq_len(length.out = n)]
  ]
  return(feature.select)
}

#' Subset matrix rows and columns
#'
#' Subset the rows and columns of a matrix by removing
#' rows and columns with less than the specified number of
#' non-zero elements.
#'
#' @param mat A matrix
#' @param min.rows Minimum number of non-zero elements for
#' the row to be retained
#' @param min.cols Minimum number of non-zero elements for
#' the column to be retained
#' @param max.row.val Maximum allowed value in a row for the
#' row to be retained. If NULL, don't set any limit.
#' @param max.col.val Maximum allowed value in a column for
#' the column to be retained. If NULL, don't set any limit.
#'
#' @return Returns a matrix (sparse if `mat` is sparse)
#' @export
#' @concept utilities
#' @importFrom Matrix colSums rowSums
#' @importFrom sparseMatrixStats rowMaxs colMaxs
#' @examples
#' SubsetMatrix(mat = volcano)
SubsetMatrix <- function(
  mat,
  min.rows = 1,
  min.cols = 1,
  max.row.val = 10,
  max.col.val = NULL
) {
  rowcount <- rowSums(mat > 0)
  colcount <- colSums(mat > 0)
  keeprows <- rowcount >= min.rows
  keepcols <- colcount >= min.cols
  is.sparse <- inherits(x = mat, what = "sparseMatrix")
  if (is.sparse) {
    # apply() would convert a sparse matrix to a dense matrix
    mat.dgc <- as(
      object = as(object = as(object = mat, Class = "dMatrix"),
                  Class = "generalMatrix"),
      Class = "CsparseMatrix"
    )
  }
  if (!is.null(x = max.row.val)) {
    rowmax <- if (is.sparse) {
      sparseMatrixStats::rowMaxs(x = mat.dgc)
    } else {
      apply(X = mat, MARGIN = 1, FUN = max)
    }
    keeprows <- keeprows & (rowmax < max.row.val)
  }
  if (!is.null(x = max.col.val)) {
    colmax <- if (is.sparse) {
      sparseMatrixStats::colMaxs(x = mat.dgc)
    } else {
      apply(X = mat, MARGIN = 2, FUN = max)
    }
    keepcols <- keepcols & (colmax < max.col.val)
  }
  return(mat[keeprows, keepcols, drop = FALSE])
}

#### Not exported ####

# Find the layers of an assay matching a layer name
#
# Uses the same search as SeuratObject::Layers(search = ): an exact layer name
# returns only that layer, while "counts" also matches split layers such as
# counts.1 and counts.2 created by merge() or split().
#
# @param object An assay
# @param layer Name of the layer, or search pattern. If NULL, use the default
# layer(s) of the assay
# @return A character vector of layer names
#' @importFrom SeuratObject Layers DefaultLayer
MatchLayers <- function(object, layer = NULL) {
  layer <- layer %||% DefaultLayer(object = object)
  layers <- suppressWarnings(expr = Layers(object = object, search = layer))
  if (length(x = layers) == 0) {
    stop(
      "Requested layer not found: ", paste(layer, collapse = ", "),
      call. = FALSE
    )
  }
  return(layers)
}

# Stop if any requested cells are missing from the given layers
#' @importFrom utils head
CheckCellsPresent <- function(cells, present, layers) {
  missing.cells <- setdiff(x = cells, y = present)
  if (length(x = missing.cells) > 0) {
    stop(
      length(x = missing.cells), " requested cells are not present in ",
      if (length(x = layers) > 1) "layers " else "layer ",
      paste(layers, collapse = ", "), ", for example: ",
      paste(head(x = missing.cells, n = 3), collapse = ", "),
      call. = FALSE
    )
  }
}

# Sum a per-layer summary over split layers
#
# Applies FUN to the requested cells in each layer matching `layer` (see
# MatchLayers) and adds the results by feature, so that split layers are not
# joined into one matrix. Only valid for summaries that are sums over cells.
#
# @param object An assay
# @param layer Name of the layer, or search pattern (see MatchLayers)
# @param cells Cells to include
# @param FUN Function taking a features x cells matrix and its cell names, and
# returning a vector or matrix with one row per feature. Every call must
# return the same number of columns.
# @return A matrix with one row for each feature of the assay
#' @importFrom SeuratObject LayerData Cells
SumOverLayers <- function(object, layer = NULL, cells, FUN) {
  layers <- MatchLayers(object = object, layer = layer)
  features <- rownames(x = object)
  zeros <- function(res) {
    matrix(
      data = 0,
      nrow = length(x = features),
      ncol = ncol(x = res),
      dimnames = list(features, colnames(x = res))
    )
  }
  total <- NULL
  cells.found <- character(length = 0L)
  for (l in layers) {
    layer.cells <- intersect(x = cells, y = Cells(x = object, layer = l))
    if (length(x = layer.cells) == 0) {
      next
    }
    cells.found <- c(cells.found, layer.cells)
    mat <- LayerData(object = object, layer = l)[, layer.cells, drop = FALSE]
    res <- as.matrix(x = FUN(mat, layer.cells))
    total <- total %||% zeros(res = res)
    idx <- match(x = rownames(x = mat), table = features)
    total[idx, ] <- total[idx, , drop = FALSE] + res
  }
  CheckCellsPresent(cells = cells, present = cells.found, layers = layers)
  if (is.null(x = total)) {
    # no cells: call FUN on an empty matrix to get the number of columns
    mat <- LayerData(object = object, layer = layers[1L])[
      , integer(length = 0L), drop = FALSE
    ]
    total <- zeros(res = as.matrix(x = FUN(mat, character(length = 0L))))
  }
  return(total)
}

# Get layer data, combining split layers
#
# Returns one features x cells matrix for every layer matching `layer` (see
# MatchLayers), equivalent to the layer stored after
# SeuratObject::JoinLayers(). A single matching layer is returned as stored,
# subset to the requested features and cells.
#
# @param object An assay
# @param layer Name of the layer, or search pattern. If NULL, use the default
# layer(s) of the assay
# @param features Features to return, in this order. Features absent from
# every matched layer are dropped; features absent from some split layers are
# filled with zeros. If NULL, return every feature in the matched layers.
# @param cells Cells to return, in this order. Every cell must be present in a
# matched layer. If NULL, return every cell in the matched layers, in assay
# order.
# @return A matrix of the same class as the stored layers. Split layers are
# combined with SeuratObject::StitchMatrix(), as in JoinLayers(), so BPCells
# layers stay on disk. Mixed BPCells and in-memory layers give a dgCMatrix.
#' @importFrom SeuratObject LayerData Cells Features StitchMatrix
#' @importFrom methods as slot
#' @importFrom Matrix sparseMatrix
GetLayerData <- function(object, layer = NULL, features = NULL, cells = NULL) {
  layers <- MatchLayers(object = object, layer = layer)
  if (length(x = layers) == 1) {
    mat <- LayerData(object = object, layer = layers)
    if (!is.null(x = features)) {
      features <- features[features %in% rownames(x = mat)]
      if (!identical(x = features, y = rownames(x = mat))) {
        mat <- mat[features, , drop = FALSE]
      }
    }
    if (!is.null(x = cells)) {
      CheckCellsPresent(
        cells = cells, present = colnames(x = mat), layers = layers
      )
      if (!identical(x = cells, y = colnames(x = mat))) {
        mat <- mat[, cells, drop = FALSE]
      }
    }
    return(mat)
  }
  # requested features present in any of the layers, in assay order if NULL
  select.features <- function(layers) {
    all.features <- unique(x = unlist(x = lapply(X = layers, FUN = function(l) {
      Features(x = object, layer = l)
    }), use.names = FALSE))
    if (is.null(x = features)) {
      return(intersect(x = rownames(x = object), y = all.features))
    }
    return(features[features %in% all.features])
  }
  # BPCells matrices cannot be combined with in-memory matrices
  unify.bpcells <- function(mats) {
    is.bpcells <- vapply(
      X = mats,
      FUN = inherits,
      FUN.VALUE = logical(length = 1L),
      what = "IterableMatrix"
    )
    if (any(is.bpcells) && !all(is.bpcells)) {
      mats[is.bpcells] <- lapply(
        X = mats[is.bpcells], FUN = as, Class = "dgCMatrix"
      )
    }
    return(mats)
  }
  layer.cells <- lapply(X = layers, FUN = function(l) {
    Cells(x = object, layer = l)
  })
  all.cells <- unlist(x = layer.cells, use.names = FALSE)
  if (is.null(x = cells)) {
    cells <- intersect(x = Cells(x = object), y = all.cells)
  } else {
    CheckCellsPresent(cells = cells, present = all.cells, layers = layers)
  }
  if (length(x = cells) == 0) {
    # StitchMatrix cannot combine layers with no cells
    features <- select.features(layers = layers)
    layer.mats <- lapply(X = layers, FUN = function(l) {
      LayerData(object = object, layer = l)
    })
    mat <- sparseMatrix(
      i = integer(length = 0L),
      j = integer(length = 0L),
      x = numeric(length = 0L),
      dims = c(length(x = features), 0L),
      dimnames = list(features, character(length = 0L))
    )
    if (all(vapply(
      X = layer.mats,
      FUN = inherits,
      FUN.VALUE = logical(length = 1L),
      what = "IterableMatrix"
    ))) {
      mat <- as(object = mat, Class = "IterableMatrix")
    } else if (all(vapply(
      X = layer.mats, FUN = is.matrix, FUN.VALUE = logical(length = 1L)
    ))) {
      mat <- as.matrix(x = mat)
    }
    return(mat)
  }
  has.cells <- vapply(
    X = layer.cells,
    FUN = function(x) any(cells %in% x),
    FUN.VALUE = logical(length = 1L)
  )
  layers <- layers[has.cells]
  if (length(x = layers) == 1) {
    return(GetLayerData(
      object = object, layer = layers, features = features, cells = cells
    ))
  }
  features <- select.features(layers = layers)
  if (length(x = features) == 0) {
    # StitchMatrix cannot build an empty feature map
    mats <- lapply(X = layers, FUN = function(l) {
      mat <- LayerData(object = object, layer = l)
      mat[integer(length = 0L), intersect(x = cells, y = colnames(x = mat)),
          drop = FALSE]
    })
    mat <- do.call(what = cbind, args = unname(obj = unify.bpcells(mats)))
    return(mat[, cells, drop = FALSE])
  }
  rowmap <- slot(object = object, name = "features")[features, layers]
  colmap <- slot(object = object, name = "cells")[cells, layers]
  # StitchMatrix names the rows and columns of each layer by position, so
  # each layer must hold exactly the names in its column of the maps
  mats <- lapply(X = seq_along(along.with = layers), FUN = function(i) {
    LayerData(object = object, layer = layers[i])[
      rowmap[[i]], colmap[[i]], drop = FALSE
    ]
  })
  mats <- unify.bpcells(mats = mats)
  mat <- StitchMatrix(
    x = mats[[1L]],
    y = mats[-1L],
    rowmap = rowmap,
    colmap = colmap
  )
  if (!identical(x = rownames(x = mat), y = features) ||
      !identical(x = colnames(x = mat), y = cells)) {
    mat <- mat[features, cells, drop = FALSE]
  }
  return(mat)
}

#' @importFrom Matrix sparseMatrix
AddMissing <- function(x, cells = NULL, features = NULL) {
  # add columns with zeros for cells or features not in matrix
  if (!is.null(cells)) {
    missing.cells <- setdiff(x = cells, y = colnames(x = x))
    if (!(length(x = missing.cells) == 0)) {
      null.mat <- sparseMatrix(
        i = integer(length = 0L),
        j = integer(length = 0L),
        x = numeric(length = 0L),
        dims = c(nrow(x = x), length(x = missing.cells))
      )
      rownames(x = null.mat) <- rownames(x = x)
      colnames(x = null.mat) <- missing.cells
      x <- cbind(x, null.mat)
    }
    x <- x[, cells, drop = FALSE]
  }
  if (!is.null(x = features)) {
    missing.features <- setdiff(x = features, y = rownames(x = x))
    if (!(length(x = missing.features) == 0)) {
      null.mat <- sparseMatrix(
        i = integer(length = 0L),
        j = integer(length = 0L),
        x = numeric(length = 0L),
        dims = c(length(x = missing.features), ncol(x = x))
      )
      rownames(x = null.mat) <- missing.features
      colnames(x = null.mat) <- colnames(x = x)
      x <- rbind(x, null.mat)
    }
    x <- x[features, , drop = FALSE]
  }
  return(x)
}

# Add zero rows for cells not present in a cell x position matrix, and reorder
# the rows to match the requested cells. AddMissing treats rows as features and
# columns as cells; in a cut matrix the cells are the rows.
#
# @param mat A cell x position matrix
# @param cells Character vector of cells to include, in the required order
# @return Returns a matrix with one row per element of `cells`
#' @importFrom Matrix sparseMatrix
PadMissingCells <- function(mat, cells) {
  missing.cells <- setdiff(x = cells, y = rownames(x = mat))
  if (length(x = missing.cells) > 0) {
    null.mat <- sparseMatrix(
      i = integer(length = 0L),
      j = integer(length = 0L),
      x = numeric(length = 0L),
      dims = c(length(x = missing.cells), ncol(x = mat))
    )
    rownames(x = null.mat) <- missing.cells
    colnames(x = null.mat) <- colnames(x = mat)
    mat <- rbind(mat, null.mat)
  }
  return(mat[cells, , drop = FALSE])
}

globalVariables(
  names = c(
    "start", "end", "seqnames", "strand", "gene_biotype", "gene_name",
    "gene_id", "tx_id"
  ),
  package = "Signac"
)

# Coerce a gene annotation to a data.table with the expected columns
#
# Signac annotations store one row per sub-transcript feature (exon, cds, utr,
# gap), so the extent of a transcript or gene has to be derived by grouping.
# This normalizes the columns those groupings rely on.
#
# @param ranges A GRanges object containing gene annotations
# @return Returns a data.table
#' @importFrom data.table as.data.table
#' @importFrom S4Vectors mcols
AnnotationToTable <- function(ranges) {
  # row.names = NULL: annotations are usually named by exon, and those names
  # are not unique once collapsed to the transcript or gene level
  range.df <- as.data.table(x = as.data.frame(x = ranges, row.names = NULL))

  if (!("gene_id" %in% colnames(x = range.df))) {
    stop("Input ranges must contain gene_id")
  }

  if (!("gene_name" %in% colnames(x = range.df))) {
    range.df$gene_name <- range.df$gene_id
  }

  if (!("gene_biotype" %in% colnames(x = range.df))) {
    # gencode annotations store the biotype as gene_type
    range.df$gene_biotype <- if ("gene_type" %in% colnames(x = range.df)) {
      range.df$gene_type
    } else {
      NA_character_
    }
  }

  # a '*' strand has no defined 5' end, so treat it as '+' when locating a TSS
  range.df$strand <- as.character(x = range.df$strand)
  range.df$strand <- ifelse(
    test = range.df$strand == "*",
    yes = "+",
    no = range.df$strand
  )

  return(range.df)
}

# Remove annotation groups that span more than one chromosome
#
# A gene or transcript should be confined to a single chromosome. Collapsing one
# that is not would silently produce a range running from the lowest start to the
# highest end across chromosomes, reported on whichever chromosome came first,
# so drop those groups and report which were dropped.
#
# @param range.df A data.table of annotation rows
# @param group Name of the column identifying each group, e.g. "gene_id"
# @return Returns range.df with any offending groups removed
DropMultiChromosomeGroups <- function(range.df, group) {
  seqname.count <- range.df[
    , list(n_seqnames = length(x = unique(x = seqnames))), by = group
  ]
  drop.groups <- seqname.count[[group]][seqname.count$n_seqnames > 1]

  if (length(x = drop.groups) == 0) {
    return(range.df)
  }

  shown <- drop.groups[seq_len(length.out = min(5, length(x = drop.groups)))]
  warning(
    "Dropping ", length(x = drop.groups), " ", group,
    if (length(x = drop.groups) == 1) " that spans " else " that span ",
    "more than one chromosome: ",
    paste(shown, collapse = ", "),
    if (length(x = drop.groups) > length(x = shown)) ", ..." else "",
    call. = FALSE
  )

  return(range.df[!(range.df[[group]] %in% drop.groups), ])
}

# Get the range spanned by each gene
#
# Collapse an annotation to one range per gene, spanning from the lowest start
# to the highest end across every feature assigned to that gene. Note that this
# is the union extent over all transcripts of the gene, which can be wider than
# any individual transcript.
#
# @param ranges A GRanges object containing gene annotations
# @return Returns a GRanges object with one range per gene
#' @importFrom GenomicRanges makeGRangesFromDataFrame GRanges
#' @importFrom S4Vectors mcols "mcols<-" DataFrame
GetGeneRanges <- function(ranges) {
  range.df <- AnnotationToTable(ranges = ranges)
  range.df <- DropMultiChromosomeGroups(range.df = range.df, group = "gene_id")

  if (nrow(x = range.df) == 0) {
    empty.ranges <- GRanges()
    mcols(x = empty.ranges) <- DataFrame(
      gene_id = character(),
      gene_biotype = character(),
      gene_name = character()
    )
    return(empty.ranges)
  }

  collapsed <- range.df[
    , list(
      seqnames = seqnames[[1]],
      start = min(start),
      end = max(end),
      strand = strand[[1]],
      gene_biotype = gene_biotype[[1]],
      gene_name = gene_name[[1]]
    ),
    by = "gene_id"
  ]

  collapsed$gene_name <- make.unique(names = collapsed$gene_name)

  gene.ranges <- makeGRangesFromDataFrame(
    df = collapsed,
    keep.extra.columns = TRUE
  )

  return(gene.ranges)
}

# Get the range spanned by each transcript
#
# Collapse an annotation to one range per transcript, spanning from the lowest
# start to the highest end across the features (exons, UTRs) belonging to that
# transcript. Resizing the result to width 1 with `fix = "start"` then gives the
# TSS of each transcript, since `resize()` is strand aware.
#
# Transcripts are identified by `tx_id`, or by `transcript_id` if `tx_id` is
# absent. If the annotation has neither, each gene is treated as a single
# transcript, which is the appropriate behaviour for a gene-level annotation.
#
# @param ranges A GRanges object containing gene annotations
# @return Returns a GRanges object with one range per transcript
#' @importFrom GenomicRanges makeGRangesFromDataFrame GRanges
#' @importFrom S4Vectors mcols "mcols<-" DataFrame
GetTranscriptRanges <- function(ranges) {
  range.df <- AnnotationToTable(ranges = ranges)

  if (nrow(x = range.df) > 0) {
    if (!("tx_id" %in% colnames(x = range.df))) {
      range.df$tx_id <- if ("transcript_id" %in% colnames(x = range.df)) {
        as.character(x = range.df$transcript_id)
      } else {
        # gene-level annotation: one transcript per gene
        as.character(x = range.df$gene_id)
      }
    }
    range.df$tx_id <- as.character(x = range.df$tx_id)
    range.df <- DropMultiChromosomeGroups(range.df = range.df, group = "tx_id")
  }

  if (nrow(x = range.df) == 0) {
    empty.ranges <- GRanges()
    mcols(x = empty.ranges) <- DataFrame(
      tx_id = character(),
      gene_id = character(),
      gene_biotype = character(),
      gene_name = character()
    )
    return(empty.ranges)
  }

  collapsed <- range.df[
    , list(
      seqnames = seqnames[[1]],
      start = min(start),
      end = max(end),
      strand = strand[[1]],
      gene_id = gene_id[[1]],
      gene_biotype = gene_biotype[[1]],
      gene_name = gene_name[[1]]
    ),
    by = "tx_id"
  ]

  transcript.ranges <- makeGRangesFromDataFrame(
    df = collapsed,
    keep.extra.columns = TRUE
  )

  return(transcript.ranges)
}

# Chunk GRanges
#
# Split a genomic ranges object into evenly sized chunks
# @param granges A GRanges object
# @param nchunk Number of chunks to split into
#
# @return Returns a list of GRanges objects
# @examples
# ChunkGRanges(granges(atac_small), n = 10)
ChunkGRanges <- function(granges, nchunk) {
  if (length(x = granges) < nchunk) {
    nchunk <- length(x = granges)
  }
  chunksize <- as.integer(x = (length(granges) / nchunk))
  range.list <- sapply(X = seq_len(length.out = nchunk), FUN = function(x) {
    chunkupper <- (x * chunksize)
    if (x == 1) {
      chunklower <- 1
    } else {
      chunklower <- ((x - 1) * chunksize) + 1
    }
    if (x == nchunk) {
      chunkupper <- length(x = granges)
    }
    return(granges[chunklower:chunkupper])
  })
  return(range.list)
}

# Extract cell
#
# Extract fragment fields from list of tab delimited character
# vectors (output of \code{\link{scanTabix}})
#
# @param x List of character vectors
# @param ncol Number of columns in the fragment file
# @param positions If FALSE (default), return cell barcodes only. If TRUE,
# return a named list with vectors cell, start, end.
# @return If positions = FALSE, a character vector of cell barcodes. If
# positions = TRUE, a named list with vectors cell, start, end.
#' @importFrom stringi stri_split_fixed
ExtractCell <- function(x, ncol = 5, positions = FALSE) {
  if (length(x = x) == 0) {
    return(NULL)
  }
  x <- stri_split_fixed(str = x, pattern = "\t")
  n <- length(x = x)
  xu <- unlist(x = x)
  cell <- xu[ncol * (1:n) - (ncol - 4)]
  if (!positions) {
    return(cell)
  }
  list(
    cell = cell,
    start = as.integer(x = xu[ncol * (1:n) - (ncol - 2)]),
    end = as.integer(x = xu[ncol * (1:n) - (ncol - 3)])
  )
}

# Get fragments in a region
#
# Extract fragment data (cell barcode, start, end) for reads overlapping a
# given genomic region. Similar to \code{\link{GetCellsInRegion}} but returns
# positional information needed for paired insertion counting.
#
# @param tabix Tabix object
# @param region A GRanges object or string giving the region to extract
# @param cells Vector of cells to include in output. If NULL, include all cells
# @return Returns a list of named lists, each with vectors cell, start, end
#' @importFrom Rsamtools scanTabix
#' @importFrom methods is
#' @importFrom fastmatch fmatch
GetFragmentsInRegion <- function(tabix, region, cells = NULL) {
  if (!is(object = region, class2 = "GRanges")) {
    region <- GRanges(region)
  }
  reads <- scanTabix(file = tabix, param = region)
  s <- reads[[which(x = lengths(x = reads) > 0)[1]]]
  if (length(x = s) > 0) {
    ncol_frags <- lengths(x = gregexpr(pattern = "\t", text = s[1]))[[1]] + 1
  } else {
    ncol_frags <- 5
  }
  reads <- lapply(
    X = reads,
    FUN = ExtractCell,
    ncol = ncol_frags,
    positions = TRUE
  )
  if (!is.null(x = cells)) {
    reads <- lapply(X = reads, FUN = function(lst) {
      if (is.null(x = lst)) return(NULL)
      idx <- fmatch(x = lst$cell, table = cells, nomatch = 0L) > 0L
      list(
        cell = lst$cell[idx],
        start = lst$start[idx],
        end = lst$end[idx]
      )
    })
  }
  return(reads)
}

# Run groupCommand for the first n lines, convert the cell barcodes in the file
# to the cell names that appear in the fragment object, and subset the output to
# cells present in the fragment object
#
# Every cell in the fragment file will be present in the output dataframe. If
# the cell information is not set, every cell barcode that appears in the first
# n lines will be present.
#
# @param fragments A Fragment object
# @param n Number of lines to read from the beginning of the fragment file
# @param verbose Display messages
#
# @return Returns a data.frame
ExtractFragments <- function(fragments, n = NULL, verbose = TRUE) {
  fpath <- GetFragmentData(object = fragments, slot = "file.path")
  if (isRemote(x = fpath)) {
    stop("Remote fragment files not supported")
  }
  fpath <- normalizePath(path = fpath, mustWork = TRUE)
  cells <- GetFragmentData(object = fragments, slot = "cells")
  if (!is.null(x = cells)) {
    cells.use <- as.character(x = cells)
  } else {
    cells.use <- NULL
  }
  verbose <- as.logical(x = verbose)
  n <- n %||% 0
  n <- as.numeric(x = n)
  n <- round(x = n, digits = 0)
  counts <- groupCommand(
    fragments = fpath,
    some_whitelist_cells = cells.use,
    max_lines = n,
    verbose = verbose
  )
  # convert cell names
  if (!is.null(x = cells)) {
    # every cell will be present in the output, even if 0 counts
    converter <- names(x = cells)
    names(x = converter) <- cells
    counts$CB <- converter[counts$CB]
  }
  return(counts)
}

# convert region argument to genomic coordinates
# region can be a string, name of a gene, or GRanges object
FindRegion <- function(
  object,
  region,
  assay = NULL,
  extend.upstream = 0,
  extend.downstream = 0
) {
  if (!is(object = region, class2 = "GRanges")) {
    # first try to convert to coordinates, if not lookup gene
    region <- tryCatch(
      expr = suppressWarnings(
        expr = GRanges(region)
      ),
      error = function(x) {
        region <- LookupGeneCoords(
          object = object,
          assay = assay,
          gene = region
        )
        return(region)
      }
    )
    if (is.null(x = region)) {
      stop("Gene not found")
    }
  }
  region <- suppressWarnings(expr = Extend(
    x = region,
    upstream = extend.upstream,
    downstream = extend.downstream
  ))
  return(region)
}

# Map sequence names between the object and a fragment file
#
# A Fragment2 object can store a `seqlevels` mapping when its file names
# chromosomes differently from the object (for example "1" vs "chr1"). Names
# without an entry in the mapping are assumed to be the same in both.
#
# @param x Character vector of sequence names
# @param seqmap Named vector from the Fragment2 `seqlevels` slot: each element
# is the name in the fragment file, and its name is the name in the object.
# NULL means the names are identical.
# @param to Convert to "file" names or back to "object" names
# @return A character vector the same length as `x`
MapSeqnames <- function(x, seqmap, to = c("file", "object")) {
  x <- as.character(x = x)
  if (is.null(x = seqmap)) {
    return(x)
  }
  to <- match.arg(arg = to)
  if (to == "file") {
    lookup <- seqmap
  } else {
    lookup <- names(x = seqmap)
    names(x = lookup) <- seqmap
  }
  mapped <- x %in% names(x = lookup)
  x[mapped] <- lookup[x[mapped]]
  return(x)
}

# Object-level sequence names of a region that are present in a fragment file
#
# @param region A GRanges object with object-level sequence names
# @param seqmap Fragment2 `seqlevels` mapping, see MapSeqnames()
# @param tabix.file An open TabixFile
# @return Character vector of object-level sequence names
#' @importFrom Rsamtools seqnamesTabix
#' @importFrom Seqinfo seqnames
SeqnamesInFile <- function(region, seqmap, tabix.file) {
  used <- unique(x = as.character(x = seqnames(x = region)))
  in.file <- MapSeqnames(x = used, seqmap = seqmap, to = "file") %in%
    seqnamesTabix(file = tabix.file)
  return(used[in.file])
}

# GetReadsInRegion
# 
# Extract reads for each cell within a given genomic region or set of regions
#
# @param cellmap A mapping of cell names in the fragment file to cell names in
# the Seurat object. Should be a named vector where each element is a cell name
# that appears in the fragment file and the name of each element is the
# name of the cell in the Seurat object.
# @param seqmap A mapping of sequence names in the fragment file to sequence
# names in the peaks or gene annotations used in the Seurat object. Should be a
# named vector where each element is a sequence name that appears in the
# fragment file and the name of each element is the name of the sequence in the
# Seurat object.
# @param region A genomic region, specified as a string in the format
# 'chr:start-end'. Can be a vector of regions.
# @param tabix.file A TabixFile object.
# @param cells Cells to include. Default is all cells present in the object.
# @param verbose Display messages
#
#' @importFrom Rsamtools TabixFile scanTabix
#' @importFrom Seqinfo seqlevels seqlevels<-
#' @importFrom GenomeInfoDb keepSeqlevels
#' @importFrom IRanges IRanges ranges<-
#' @importFrom fastmatch fmatch
#
# @return Returns a data frame
GetReadsInRegion <- function(
  cellmap,
  seqmap,
  region,
  tabix.file,
  cells = NULL,
  verbose = TRUE,
  ...
) {
  file.to.object.cell <- names(x = cellmap)
  names(x = file.to.object.cell) <- cellmap

  if (verbose) {
    message("Extracting reads in requested region")
  }
  if (!is(object = region, class2 = "GRanges")) {
    region <- GRanges(region)
  }
  # remove regions that aren't in the fragment file
  common.seqlevels <- SeqnamesInFile(
    region = region, seqmap = seqmap, tabix.file = tabix.file
  )
  if (length(common.seqlevels) != 0) {
    region <- keepSeqlevels(
      x = region,
      value = common.seqlevels,
      pruning.mode = "coarse"
    )
    # query the file using its own sequence names
    seqlevels(x = region) <- MapSeqnames(
      x = seqlevels(x = region), seqmap = seqmap, to = "file"
    )
    # insertions are at base raw + 1 for both fragment ends, so a fragment
    # whose end insertion is on the first base of the region ends one base
    # before the region and is not returned by tabix. Widen the query by one
    # base on the left. The number and order of query regions is unchanged,
    # so the ident column still indexes the input regions
    query <- region
    ranges(x = query) <- IRanges(
      start = pmax(start(x = query) - 1, 1),
      end = end(x = query)
    )
    reads <- scanTabix(file = tabix.file, param = query)
    reads <- TabixOutputToDataFrame(reads = reads)
    reads <- reads[
      fmatch(x = reads$cell, table = cellmap, nomatch = 0L) > 0,
    ]
    # convert cell names to match names in object
    reads$cell <- file.to.object.cell[reads$cell]

    # convert seqnames to match names in object
    reads$chr <- MapSeqnames(x = reads$chr, seqmap = seqmap, to = "object")
    if (!is.null(x = cells)) {
      reads <- reads[reads$cell %in% cells, ]
    }
    if (nrow(reads) == 0) {
      reads$ident <- integer()
      reads$length <- numeric()
      return(reads)
    }
    reads$length <- reads$end - reads$start
  } else {
    reads <- data.frame(
      "chr" = character(),
      "start" = numeric(),
      "end" = numeric(),
      "cell" = character(),
      "count" = numeric(),
      "ident" = integer(),
      "length" = numeric()
    )
  }
  return(reads)
}

# Get vector of cell names and associated identity
# @param object A Seurat object
# @param group.by Identity class to group cells by
# @param idents which identities to include
# @return Returns a named vector
#' @importFrom SeuratObject Idents
GetGroups <- function(
  object,
  group.by,
  idents
) {
  if (is.null(x = group.by)) {
    obj.groups <- Idents(object = object)
  } else {
    obj.md <- object[[group.by]]
    obj.groups <- obj.md[, 1]
    names(obj.groups) <- rownames(x = obj.md)
  }
  if (!is.null(idents)) {
    obj.groups <- obj.groups[obj.groups %in% idents]
  }
  return(obj.groups)
}

# Check if path is remote
# @param x path/s to check
isRemote <- function(x) {
  return(grepl(pattern = "^http|^ftp", x = x))
}

# Minimum fragtk version required by Signac
#
# Kept as a constant so that the requirement is stated in one place and can be
# raised without touching the call sites.
FRAGTK_MIN_VERSION <- "1.7.1"

# Get the version of a fragtk executable
#
# @param fragtk.path Path to the fragtk executable
#
# @return Returns the version as a numeric_version, or NULL if the version
# could not be determined (fragtk failed to run, or printed something we cannot
# parse)
#
FragtkVersion <- function(fragtk.path) {
  version.string <- tryCatch(
    expr = suppressWarnings(expr = system2(
      command = fragtk.path,
      args = "--version",
      stdout = TRUE,
      stderr = TRUE
    )),
    error = function(e) NULL
  )
  status <- attr(x = version.string, which = "status")
  if (is.null(x = version.string) ||
        (!is.null(x = status) && status != 0)) {
    return(NULL)
  }
  # `fragtk --version` prints "fragtk <version>"; take the first dotted-numeric
  # token so that a pre-release suffix or extra output does not break parsing
  version.string <- paste(version.string, collapse = " ")
  matched <- regmatches(
    x = version.string,
    m = regexpr(pattern = "[0-9]+(\\.[0-9]+)*", text = version.string)
  )
  if (length(x = matched) == 0) {
    return(NULL)
  }
  return(numeric_version(x = matched, strict = FALSE))
}

# Locate the fragtk executable and check that it is recent enough
#
# @param fragtk.path Path to the fragtk executable. If NULL, look up fragtk on
# the PATH.
# @param min_version Minimum required fragtk version, given as a string. If
# NULL, the version is not checked.
#
# @return Returns the path to the fragtk executable
#
fragtk_pathcheck <- function(
  fragtk.path = NULL,
  min_version = FRAGTK_MIN_VERSION
) {
  fragtk.path <- fragtk.path %||% unname(obj = Sys.which(names = "fragtk"))
  if (nchar(x = fragtk.path) == 0) {
    stop(
      "fragtk not found. Please install fragtk: ",
      "https://crates.io/crates/fragtk",
      call. = FALSE
    )
  }
  if (file.access(names = fragtk.path, mode = 0) == -1) {
    stop(
      "fragtk executable does not exist at supplied path: ", fragtk.path,
      call. = FALSE
    )
  }
  if (file.access(names = fragtk.path, mode = 1) == -1) {
    stop(
      "fragtk exists but is not executable: ", fragtk.path,
      call. = FALSE
    )
  }
  if (is.null(x = min_version)) {
    return(fragtk.path)
  }
  found.version <- FragtkVersion(fragtk.path = fragtk.path)
  if (is.null(x = found.version)) {
    stop(
      "Could not determine the fragtk version by running `",
      fragtk.path, " --version`. Signac requires fragtk >= ", min_version,
      "; check that the executable works and is on the PATH, or install a ",
      "current version from https://crates.io/crates/fragtk",
      call. = FALSE
    )
  }
  if (found.version < numeric_version(x = min_version)) {
    stop(
      "fragtk ", as.character(x = found.version), " was found at ",
      fragtk.path, ", but Signac requires fragtk >= ", min_version,
      ". Please update fragtk: https://crates.io/crates/fragtk",
      call. = FALSE
    )
  }
  return(fragtk.path)
}

# Run GetReadsInRegion for a list of Fragment objects
# concatenate the output dataframes and return
# @param object A Seurat or ChromatinAssay object
# @param region Genomic region to extract fragments for
# @param fragment.list A list of Fragment objects. If NULL, pull them from the
# object
# @param assay Name of assay to use if supplying a Seurat object
#' @importFrom SeuratObject DefaultAssay
#' @importFrom Rsamtools TabixFile
#' @importFrom GenomeInfoDb keepSeqlevels
MultiGetReadsInRegion <- function(
  object,
  region,
  fragment.list = NULL,
  assay = NULL,
  ...
) {
  if (inherits(x = object, what = "Seurat")) {
    # pull the assay
    assay <- assay %||% DefaultAssay(object = object)
    object <- object[[assay]]
  }
  fragment.list <- fragment.list %||% Fragments(object = object)
  if (length(x = fragment.list) == 0) {
    # no fragments set
    stop("No fragment files found")
  }
  res <- data.frame()
  for (i in seq_along(along.with = fragment.list)) {
    tbx.path <- GetFragmentData(
      object = fragment.list[[i]], slot = "file.path"
    )
    tbx.index <- GetFragmentData(
      object = fragment.list[[i]], slot = "file.index"
    )
    cellmap <- GetFragmentData(
      object = fragment.list[[i]], slot = "cells"
    )
    if (is.null(x = cellmap)) {
      cellmap <- colnames(x = object)
      names(x = cellmap) <- cellmap
    }
    seqmap <- GetFragmentData(
      object = fragment.list[[i]], slot = "seqlevels"
    )
    tabix.file <- TabixFile(file = tbx.path, index = tbx.index)
    open(con = tabix.file)
    reads <- GetReadsInRegion(
      cellmap = cellmap,
      seqmap = seqmap,
      region = region,
      tabix.file = tabix.file,
      ...
    )
    res <- rbind(res, reads)
    close(con = tabix.file)
  }
  return(res)
}

# Generate matrix of integration sites
#
# Generates a cell-by-position matrix of Tn5 integration sites
# centered on a given region (usually a DNA sequence motif). This
# matrix can be used for downstream footprinting analysis.
#
# @param cellmap A mapping of cell names in the fragment file to cell names in
# the Seurat object. Should be a named vector where each element is a cell name
# that appears in the fragment file and the name of each element is the
# name of the cell in the Seurat object.
# @param seqmap A mapping of sequence names in the fragment file to sequence
# names in the peaks or gene annotations used in the Seurat object. Should be a
# named vector where each element is a sequence name that appears in the
# fragment file and the name of each element is the name of the sequence in the
# Seurat object.
# @param region A set of GRanges containing the regions of interest
# @param cells Which cells to include in the matrix. If NULL, use all cells in
# the cellmap
# @param tabix.file A \code{\link[Rsamtools]{TabixFile}} object.
# @param verbose Display messages
#' @importFrom Matrix sparseMatrix
#' @importFrom Rsamtools TabixFile
#' @importMethodsFrom GenomicRanges width start end
# @return Returns a sparse matrix
SingleFileCutMatrix <- function(
  cellmap,
  seqmap,
  region,
  tabix.file,
  cells = NULL,
  verbose = TRUE
) {
  # if multiple regions supplied, must be the same width
  cells <- cells %||% names(x = cellmap)
  if (length(x = region) == 0) {
    return(NULL)
  }
  fragments <- GetReadsInRegion(
    region = region,
    cellmap = cellmap,
    seqmap = seqmap,
    cells = cells,
    tabix.file = tabix.file,
    verbose = verbose
  )
  start.lookup <- start(x = region)
  names(start.lookup) <- seq_along(region)
  # if there are no reads in the region
  # create an empty matrix of the correct dimension
  if (nrow(x = fragments) == 0) {
    cut.matrix <- sparseMatrix(
      i = integer(length = 0L),
      j = integer(length = 0L),
      x = numeric(length = 0L),
      dims = c(length(x = cells), width(x = region)[[1]])
    )
  } else {
    # fragment start and end values are 0-based, so each insertion is at base value + 1
    # Column j is base start(region) + j - 1, so column = value - start(region) + 2
    fragstarts <- start.lookup[fragments$ident] - 2
    cut.df <- data.frame(
      position = c(fragments$start, fragments$end) - fragstarts,
      cell = c(fragments$cell, fragments$cell),
      stringsAsFactors = FALSE
    )
    cut.df <- cut.df[
      (cut.df$position > 0) & (cut.df$position <= width(x = region)[[1]]),
    ]
    cell.vector <- seq_along(along.with = cells)
    names(x = cell.vector) <- cells
    cell.matrix.info <- cell.vector[cut.df$cell]
    cut.matrix <- sparseMatrix(
      i = cell.matrix.info,
      j = cut.df$position,
      x = 1,
      dims = c(length(x = cells), width(x = region)[[1]])
    )
  }
  rownames(x = cut.matrix) <- cells
  colnames(x = cut.matrix) <- seq_len(width(x = region)[[1]])
  return(cut.matrix)
}

# Generate matrix of integration sites
#
# Generates a cell-by-position matrix of Tn5 integration sites.
#
# @param object A Seurat object
# @param region A GRanges object containing the region of interest
# @param assay A name of assay to use. Must be a \code{\link{ChromatinAssay}}
# containing a list of \code{\link{Fragment}} objects.
# @param cells Which cells to include in the matrix. If NULL (default), use all
# cells in the object
# @param group.by Name of grouping variable to use
# @param verbose Display messages
# @return Returns a sparse matrix
#' @importFrom SeuratObject DefaultAssay
#' @importFrom Rsamtools TabixFile
#' @importFrom GenomeInfoDb keepSeqlevels
CutMatrix <- function(
  object,
  region,
  group.by = NULL,
  assay = NULL,
  cells = NULL,
  verbose = TRUE
) {
  # run SingleFileCutMatrix for each fragment file and combine results
  assay <- assay %||% DefaultAssay(object = object)
  cells <- cells %||% colnames(x = object)
  fragments <- Fragments(object = object[[assay]])
  if (length(x = fragments) == 0) {
    stop("No fragment information found for requested assay")
  }
  res <- list()
  for (i in seq_along(along.with = fragments)) {
    fragment.path <- GetFragmentData(
      object = fragments[[i]], slot = "file.path"
    )
    index.path <- GetFragmentData(
      object = fragments[[i]], slot = "file.index"
    )
    cellmap <- GetFragmentData(
      object = fragments[[i]], slot = "cells"
    )
    if (is.null(x = cellmap)) {
      cellmap <- colnames(x = object[[assay]])
      names(x = cellmap) <- cellmap
    }
    seqmap <- GetFragmentData(
      object = fragments[[i]], slot = "seqlevels"
    )
    tabix.file <- TabixFile(file = fragment.path, index = index.path)
    open(con = tabix.file)
    # remove regions that aren't in this fragment file. The pruned ranges are
    # held in a loop-local variable: assigning back to region would carry the
    # pruning into every later fragment file, so a seqname missing from one
    # file would be dropped for all of them
    seqnames.in.both <- SeqnamesInFile(
      region = region, seqmap = seqmap, tabix.file = tabix.file
    )
    region.use <- keepSeqlevels(
      x = region,
      value = seqnames.in.both,
      pruning.mode = "coarse"
    )
    if (length(x = region.use) != 0) {
      cm <- SingleFileCutMatrix(
        region = region.use,
        cellmap = cellmap,
        seqmap = seqmap,
        tabix.file = tabix.file,
        cells = cells,
        verbose = FALSE
      )
      # append rather than assigning at i, which would leave NULL entries for
      # the files that were skipped and break the Reduce below
      res[[length(x = res) + 1]] <- cm
    }
    close(con = tabix.file)
  }
  res <- Reduce(f = `+`, x = res)
  return(res)
}

# Generate cut matrix for many regions
#
# Run CutMatrix on multiple regions and add them together.
# Assumes regions are pre-aligned.
#
# @param object A Seurat object
# @param regions A set of GRanges
# @param group.by Name of grouping variable to use
# @param fragments A list of Fragment objects
# @param assay Name of the assay to use
# @param cells Vector of cells to include
# @param verbose Display messages
#' @importFrom Rsamtools TabixFile
#' @importFrom SeuratObject DefaultAssay
#' @importFrom GenomeInfoDb keepSeqlevels
MultiRegionCutMatrix <- function(
  object,
  regions,
  group.by = NULL,
  fragments = NULL,
  assay = NULL,
  cells = NULL,
  verbose = FALSE
) {
  if (inherits(x = object, what = "Seurat")) {
    assay <- assay %||% DefaultAssay(object = object)
    object <- object[[assay]]
  }
  fragments <- fragments %||% Fragments(object = object)
  res <- list()
  if (length(x = fragments) == 0) {
    stop("No fragment files present in assay")
  }
  for (i in seq_along(along.with = fragments)) {
    frag.path <- GetFragmentData(object = fragments[[i]], slot = "file.path")
    file.index <- GetFragmentData(object = fragments[[i]], slot = "file.index")
    cellmap <- GetFragmentData(object = fragments[[i]], slot = "cells")
    seqmap <- GetFragmentData(object = fragments[[i]], slot = "seqlevels")
    if (is.null(x = cellmap)) {
      cellmap <- colnames(x = object)
      names(x = cellmap) <- cellmap
    }
    tabix.file <- TabixFile(file = frag.path, index = file.index)
    open(con = tabix.file)
    # remove regions that aren't in this fragment file. The pruned ranges are
    # held in a loop-local variable: assigning back to regions would carry the
    # pruning into every later fragment file, so a seqname missing from one
    # file would be dropped for all of them
    common.seqlevels <- SeqnamesInFile(
      region = regions, seqmap = seqmap, tabix.file = tabix.file
    )
    regions.use <- keepSeqlevels(
      x = regions,
      value = common.seqlevels,
      pruning.mode = "coarse"
    )
    cells.use <- intersect(
      x = cells %||% names(x = cellmap), y = names(x = cellmap)
    )
    if (length(x = cells.use) == 0 || length(x = regions.use) == 0) {
      close(con = tabix.file)
      next
    }
    cm <- SingleFileCutMatrix(
      cellmap = cellmap,
      seqmap = seqmap,
      tabix.file = tabix.file,
      region = regions.use,
      cells = cells.use,
      verbose = verbose
    )
    close(con = tabix.file)
    # append rather than assigning at i, so that skipped files do not leave
    # gaps in the list passed to rbind below
    res[[length(x = res) + 1]] <- cm
  }
  # each matrix contains data for different cells at same positions
  # bind all matrices together
  res <- do.call(what = rbind, args = res)
  return(res)
}

# Create cut site pileup matrix
#
# For a set of aligned genomic ranges, find the total number of
# integration sites per cell per base.
#
# @param object A Seurat object
# @param regions A GRanges object
# @param assay Name of the assay to use
# @param cells Which cells to include. If NULL, use all cells
# @param verbose Display messages
#' @importMethodsFrom GenomicRanges strand
CreateRegionPileupMatrix <- function(
  object,
  regions,
  assay = NULL,
  cells = NULL,
  verbose = TRUE
) {
  if (length(x = regions) == 0) {
    stop("No regions supplied")
  }
  # split into strands
  on_plus <- strand(x = regions) == "+" | strand(x = regions) == "*"
  plus.strand <- regions[on_plus, ]
  minus.strand <- regions[!on_plus, ]

  # get cut matrices for each strand
  if (verbose) {
    message("Finding + strand cut sites")
  }
  cut.matrix.plus <- MultiRegionCutMatrix(
    regions = plus.strand,
    object = object,
    assay = assay,
    cells = cells,
    verbose = FALSE
  )
  if (verbose) {
    message("Finding - strand cut sites")
  }
  cut.matrix.minus <- MultiRegionCutMatrix(
    regions = minus.strand,
    object = object,
    assay = assay,
    cells = cells,
    verbose = FALSE
  )

  # reverse minus strand and add together
  if (is.null(x = cut.matrix.plus)) {
    full.matrix <- cut.matrix.minus[
      , rev(x = colnames(x = cut.matrix.minus)), drop = FALSE
    ]
  } else if (is.null(x = cut.matrix.minus)) {
    full.matrix <- cut.matrix.plus
  } else {
    cut.matrix.minus <- cut.matrix.minus[
      , rev(x = colnames(x = cut.matrix.minus)), drop = FALSE
    ]
    if (!identical(
      x = rownames(x = cut.matrix.plus), y = rownames(x = cut.matrix.minus)
    )) {
      all.cells <- union(
        x = rownames(x = cut.matrix.plus), y = rownames(x = cut.matrix.minus)
      )
      cut.matrix.plus <- PadMissingCells(
        mat = cut.matrix.plus, cells = all.cells
      )
      cut.matrix.minus <- PadMissingCells(
        mat = cut.matrix.minus, cells = all.cells
      )
    }
    full.matrix <- cut.matrix.plus + cut.matrix.minus
  }
  # rename so 0 is center
  region.width <- width(x = regions)[[1]]
  midpoint <- round(x = (region.width / 2))
  colnames(full.matrix) <- seq_len(length.out = region.width) - midpoint
  return(full.matrix)
}

# Total counts per group
#
# Sum the nCount_<assay> metadata column within each group of cells, for use
# as depth normalization factors in ApplyMatrixByGroup.
#
# @param object A Seurat object
# @param assay Name of the assay
# @param groups A vector of group identities named by cell. Unused factor
# levels are dropped. Cells with an NA group are summed into a final element
# with an NA name, matching the NA group created by ApplyMatrixByGroup.
# @return Returns a numeric vector named by group
GroupTotalCounts <- function(object, assay, groups) {
  md <- object[[paste0("nCount_", assay)]]
  depth <- md[, 1]
  names(x = depth) <- rownames(x = md)
  depth <- depth[names(x = groups)]
  groups <- as.character(x = groups)
  grp.names <- unique(x = groups[!is.na(x = groups)])
  totals <- vapply(
    X = grp.names,
    FUN = function(g) sum(depth[which(x = groups == g)]),
    FUN.VALUE = numeric(length = 1L)
  )
  if (anyNA(x = groups)) {
    totals <- c(totals, sum(depth[is.na(x = groups)]))
    names(x = totals)[length(x = totals)] <- NA
  }
  return(totals)
}

# Apply function to integration sites per base per group
#
# Perform colSums on a cut matrix with cells in the rows
# and position in the columns, for each group of cells
# separately.
#
# @param mat A cut matrix. See \code{\link{CutMatrix}}
# @param groups A vector of group identities, with the name
# of each element in the vector set to the cell name.
# @param fun Function to apply to each group of cells.
# For example, colSums or colMeans.
# @param group.scale.factors Scaling factor for each group, looked up by
# group name. Should be the total number of counts in each group (see
# \code{GroupTotalCounts}).
# @param normalize Perform sequencing depth and cell count normalization
# @param scale.factor Scaling factor to use. If NULL (default), will use the
# median normalization factor for all the groups.
ApplyMatrixByGroup <- function(
  mat,
  groups,
  fun,
  normalize = TRUE,
  group.scale.factors = NULL,
  scale.factor = NULL
) {
  if (normalize) {
    if (is.null(x = group.scale.factors) || is.null(x = scale.factor)) {
      stop("If normalizing counts, supply group scale factors")
    }
  }
  # cells with a missing group label form their own group, placed last
  all.groups <- as.character(x = unique(x = groups[!is.na(x = groups)]))
  if (any(is.na(x = groups))) {
    all.groups <- c(all.groups, NA)
  }
  ngroup <- length(x = all.groups)
  npos <- ncol(x = mat)

  group <- unlist(
    x = lapply(X = all.groups, FUN = function(x) rep(x, npos))
  )
  position <- rep(x = as.numeric(x = colnames(x = mat)), ngroup)
  count <- vector(mode = "numeric", length = npos * ngroup)

  for (i in seq_along(along.with = all.groups)) {
    grp <- all.groups[[i]]
    # use which() so that NA group labels do not produce NA cell names
    if (is.na(x = grp)) {
      pos.cells <- names(x = groups)[which(x = is.na(x = groups))]
    } else {
      pos.cells <- names(x = groups)[which(x = groups == grp)]
    }
    if (length(x = pos.cells) > 1) {
      totals <- fun(x = mat[pos.cells, , drop = FALSE])
    } else {
      totals <- mat[pos.cells, ]
    }
    count[((i - 1) * npos + 1):((i * npos))] <- totals
  }

  # construct dataframe
  coverages <- data.frame(
    "group" = group, "position" = position, "count" = count,
    stringsAsFactors = FALSE
  )

  if (normalize) {
    scale.factor <- scale.factor %||% median(x = group.scale.factors)
    # match() rather than name indexing so that an NA group finds its
    # scale factor
    gsf <- group.scale.factors[
      match(x = coverages$group, table = names(x = group.scale.factors))
    ]
    coverages$norm.value <- coverages$count / gsf * scale.factor
  } else {
    coverages$norm.value <- coverages$count
  }
  return(coverages)
}

# TabixOutputToDataFrame
#
# Create a single dataframe from list of character vectors
#
# @param reads List of character vectors (the output of \code{\link{scanTabix}})
# @param record.ident Add a column recording which region the reads overlapped
# with
#' @importFrom stringi stri_split_fixed
#' @importFrom S4Vectors elementNROWS
TabixOutputToDataFrame <- function(reads, record.ident = TRUE) {
  if (record.ident) {
    nrep <- elementNROWS(x = reads)
  }
  original_names <- names(reads)
  reads <- unlist(x = reads, use.names = FALSE)
  if (length(x = reads) == 0 || is.null(x = original_names)) {
    df <- data.frame(
      "chr" = "",
      "start" = "",
      "end" = "",
      "cell" = "",
      "count" = ""
    )
    df <- df[-1, ]
    return(df)
  }
  reads <- stri_split_fixed(str = reads, pattern = "\t")
  n <- length(x = reads[[1]])
  unlisted <- unlist(x = reads)
  e1 <- unlisted[n * (seq_along(along.with = reads)) - (n - 1)]
  e2 <- as.numeric(x = unlisted[n * (seq_along(along.with = reads)) - (n - 2)])
  e3 <- as.numeric(x = unlisted[n * (seq_along(along.with = reads)) - (n - 3)])
  e4 <- unlisted[n * (seq_along(along.with = reads)) - (n - 4)]
  e5 <- as.numeric(x = unlisted[n * (seq_along(along.with = reads)) - (n - 5)])
  df <- data.frame(
    "chr" = e1,
    "start" = e2,
    "end" = e3,
    "cell" = e4,
    "count" = e5,
    stringsAsFactors = FALSE,
    check.rows = FALSE,
    check.names = FALSE
  )
  if (record.ident) {
    df$ident <- rep(x = seq_along(along.with = nrep), nrep)
  }
  return(df)
}

# Extract delimiter information from a string.
#
# From Seurat
#
# Parses a string (usually a cell name) and extracts fields based on a delimiter
#
# @param string String to parse.
# @param field Integer(s) indicating which field(s) to extract. Can be a vector
# multiple numbers.
# @param delim Delimiter to use, set to underscore by default.
#
# @return A new string, that parses out the requested fields, and (if multiple),
# rejoins them with the same delimiter
#' @importFrom stringi stri_split_fixed
#
ExtractField <- function(string, field = 1, delim = "_") {
  fields <- as.numeric(
    x = unlist(x = stri_split_fixed(
      str = as.character(x = field), pattern = ","
    ))
  )
  if (length(x = fields) == 1) {
    return(stri_split_fixed(str = string, pattern = delim)[[1]][field])
  }
  return(paste(
    stri_split_fixed(str = string, pattern = delim)[[1]][fields],
    collapse = delim
  ))
}

# Resolve a cutoff value, interpreting "q<n>" strings as the nth percentile of
# the positive values in `data`. Numeric cutoffs are returned unchanged. This
# mirrors Seurat::SetQuantile so quantile clipping does not require Seurat.
#' @importFrom stats quantile
SetQuantile <- function(cutoff, data) {
  if (grepl(pattern = "^q[0-9]{1,3}$", x = as.character(x = cutoff))) {
    this.quantile <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(x = cutoff))
    ) / 100
    data <- unlist(x = data)
    data <- data[data > 0]
    cutoff <- quantile(x = data, probs = this.quantile)
  }
  return(as.numeric(x = cutoff))
}

#' @importFrom Matrix sparseMatrix
#' @importFrom S4Vectors elementNROWS
#' @importFrom BiocGenerics start end
PartialMatrix <- function(tabix, regions, cells = NULL, pic = TRUE) {
  # construct sparse matrix for one set of regions
  # names of the cells vector can be ignored here, conversion is handled in
  # the parent functions
  # widen the query by one base: a fragment ending on the base before a region
  # has its end insertion (raw + 1, see below) on the region's first base
  query <- GRanges(
    seqnames = seqnames(x = regions),
    ranges = IRanges(
      start = pmax(start(x = regions) - 1L, 1L),
      end = end(x = regions)
    )
  )
  open(con = tabix)
  frags.in.regions <- GetFragmentsInRegion(
    tabix = tabix,
    region = query,
    cells = cells
  )
  close(con = tabix)
  gc(verbose = FALSE)

  all.features <- as.character(x = regions)

  # convert GRanges 1-based closed to 0-based half-open for comparison
  # with fragment file coordinates (0-based half-open BED format)
  r_starts <- start(x = regions) - 1L
  r_ends <- end(x = regions)

  # compute per-fragment counts using vectorized Map
  # PIC: count at most 1 per fragment per peak
  # non-PIC: count each insertion site separately
  # both fragment ends are the 0-based centre of the Tn5 9 bp duplication, so
  # each insertion is at base value + 1 (as in fragtk and the cut matrices)
  res <- Map(f = function(lst, r_start, r_end) {
    if (is.null(x = lst) || length(x = lst$cell) == 0) return(NULL)

    start_in <- lst$start >= r_start & lst$start < r_end
    end_in <- lst$end >= r_start & lst$end < r_end

    if (pic) {
      counts <- as.integer(x = start_in | end_in)
    } else {
      counts <- start_in + end_in
    }
    keep <- counts > 0L

    if (!any(keep)) return(NULL)
    list(cell = lst$cell[keep], count = counts[keep])
  }, frags.in.regions, r_starts, r_ends)

  nrep <- vapply(
    X = res,
    FUN = function(x) if (is.null(x)) 0L else length(x = x$cell),
    FUN.VALUE = integer(1)
  )

  if (all(nrep == 0) && !is.null(x = cells)) {
    featmat <- sparseMatrix(
      dims = c(length(x = regions), length(x = cells)),
      i = integer(length = 0L),
      j = integer(length = 0L),
      x = numeric(length = 0L)
    )
    rownames(x = featmat) <- all.features
    colnames(x = featmat) <- cells
    featmat <- as(object = featmat, Class = "CsparseMatrix")
    return(featmat)
  } else if (all(nrep == 0)) {
    featmat <- sparseMatrix(
      dims = c(length(x = regions), 0),
      i = integer(length = 0L),
      j = integer(length = 0L),
      x = numeric(length = 0L)
    )
    rownames(x = featmat) <- all.features
    featmat <- as(object = featmat, Class = "CsparseMatrix")
    return(featmat)
  } else {
    # build cell lookup
    all.cell.names <- unlist(x = lapply(
      X = res[nrep > 0],
      FUN = function(x) x$cell
    ))
    if (is.null(x = cells)) {
      unique.cells <- unique(x = all.cell.names)
      cell.lookup <- seq_along(along.with = unique.cells)
      names(x = cell.lookup) <- unique.cells
    } else {
      cell.lookup <- seq_along(along.with = cells)
      names(x = cell.lookup) <- cells
    }

    # build sparse matrix triplets
    feature.vec <- rep(
      x = seq_along(along.with = all.features),
      times = nrep
    )
    cell.vec <- unname(obj = cell.lookup[all.cell.names])
    count.vec <- unlist(x = lapply(
      X = res[nrep > 0],
      FUN = function(x) x$count
    ))

    featmat <- sparseMatrix(
      i = feature.vec,
      j = cell.vec,
      x = count.vec
    )
    featmat <- as(object = featmat, Class = "CsparseMatrix")
    rownames(x = featmat) <- all.features[1:max(feature.vec)]
    colnames(x = featmat) <- names(x = cell.lookup)[1:max(cell.vec)]

    # add zero columns for missing cells
    if (!is.null(x = cells)) {
      featmat <- AddMissing(x = featmat, cells = cells, features = NULL)
    }
    # add zero rows for missing features
    missing.features <- all.features[
      !(all.features %in% rownames(x = featmat))
    ]
    if (length(x = missing.features) > 0) {
      null.mat <- sparseMatrix(
        i = integer(length = 0L),
        j = integer(length = 0L),
        x = numeric(length = 0L),
        dims = c(length(x = missing.features), ncol(x = featmat))
      )
      rownames(x = null.mat) <- missing.features
      null.mat <- as(object = null.mat, Class = "CsparseMatrix")
      featmat <- rbind(featmat, null.mat)
    }
    return(featmat)
  }
}

# Convert PFMMatrix to
# @param x A PFMatrix
PFMatrixToList <- function(x) {
  if (!requireNamespace("TFBSTools", quietly = TRUE)) {
    stop("Please install TFBSTools.
         https://www.bioconductor.org/packages/TFBSTools/")
  }
  position.matrix <- TFBSTools::Matrix(x = x)
  name.use <- TFBSTools::name(x = x)
  return(list("matrix" = position.matrix, "name" = name.use))
}

#' @importFrom Matrix rowMeans rowSums
#' @importFrom sparseMatrixStats rowVars
SparseRowVar <- function(x) {
  if (inherits(x = x, what = "sparseMatrix")) {
    # x - rowMeans(x) would be a dense matrix
    x <- as(
      object = as(object = as(object = x, Class = "dMatrix"),
                  Class = "generalMatrix"),
      Class = "CsparseMatrix"
    )
    return(sparseMatrixStats::rowVars(x = x))
  }
  return(rowSums(x = (x - rowMeans(x = x))^2) / (dim(x = x)[2] - 1))
}

#' @importMethodsFrom Matrix t
SparseColVar <- function(x) {
  return(SparseRowVar(x = t(x = x)))
}

# Replace non-zero entries in a sparse entries with non-zero ranks
#
# This method creates a rank matrix for a sparse matrix X using the following
# approach:
# 1. Use non-zero entries in a column to calculate the ranks
# 2. Add z to the ranks of the positive entries, where z is the number of
# zeros in the column, giving the rank of each entry in the whole column
# 3. Subtract the rank of the zeros, n + (z+1)/2, where n is the number of
# negative entries in the column, so that the zeros keep a value of zero
# Since all the entries are shifted by the same constant, the covariance matrix
# of this shifted matrix is the same as the covariance matrix of the rank
# matrix of the entire matrix
#
# This rank matrix can then be used to calculate pearson correlation
#' @importFrom Matrix drop0
SparsifiedRanks <- function(X) {
  # numeric, so that pattern and logical matrices can hold ranks; explicit
  # zeros are dropped so they are ranked with the other zeros
  X <- as(
    object = as(object = as(object = X, Class = "dMatrix"),
                Class = "generalMatrix"),
    Class = "CsparseMatrix"
  )
  X <- drop0(x = X)
  if (anyNA(x = X@x)) {
    stop("Cannot compute ranks for a matrix containing NA values",
         call. = FALSE)
  }
  non_zeros_per_col <- diff(x = X@p)
  n_zeros_per_col <- nrow(x = X) - non_zeros_per_col
  x <- X@x
  ## split entries to columns. The grouping variable is a factor carrying one
  ## level per column, so that a column with no non-zero entries is retained as
  ## an empty element. Splitting on the bare integer vector drops those columns,
  ## and every column after one of them is then shifted by an offset belonging
  ## to a different column
  col_lst <- split(
    x = x,
    f = factor(
      x = rep.int(
        x = seq_len(length.out = ncol(x = X)),
        times = non_zeros_per_col
      ),
      levels = seq_len(length.out = ncol(x = X))
    )
  )
  ## calculate sparsified ranks and do shifting
  sparsified_ranks <- unlist(
    x = lapply(
      X = seq_along(col_lst),
      FUN = function(i) {
        vals <- col_lst[[i]]
        z <- n_zeros_per_col[i]
        ranks <- rank(x = vals)
        ranks[vals > 0] <- ranks[vals > 0] + z
        ranks - sum(vals < 0) - (z + 1) / 2
      }
    ),
    use.names = FALSE
  )
  ## Create template rank matrix
  X.ranks <- X
  X.ranks@x <- sparsified_ranks
  return(X.ranks)
}

SparseSpearmanCor <- function(X, Y = NULL, cov = FALSE) {
  # Get sparsified ranks
  rankX <- SparsifiedRanks(X = X)
  if (is.null(Y)) {
    # Calculate pearson correlation on rank matrices
    return(corSparse(X = rankX, cov = cov))
  }
  rankY <- SparsifiedRanks(X = Y)
  return(corSparse(X = rankX, Y = rankY, cov = cov))
}
