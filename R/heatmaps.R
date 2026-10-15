#' @include generics.R
#'
NULL

#' @param regions A [GenomicRanges::GRanges()] object containing the
#' set of genomic ranges to quantify
#' @param assay Name of assay to use. If NULL, use the default assay
#' @param group.by Grouping variable to use when aggregating data across cells.
#' If NULL, use the active cell identities
#' @param idents Cell identities to include. If NULL, include all identities
#' @param upstream Number of bases to extend regions upstream
#' @param downstream Number of bases to extend regions downstream
#' @param verbose Display messages
#' @concept heatmap
#' @method RegionMatrix Seurat
#' @export
#' @rdname RegionMatrix
#' @importFrom SeuratObject DefaultAssay
RegionMatrix.Seurat <- function(
  object,
  regions,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  upstream = 3000,
  downstream = 3000,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("Requested assay is not a ChromatinAssay5 or GRangesAssay")
  }
  obj.groups <- GetGroups(
    object = object,
    group.by = group.by,
    idents = idents
  )
  mat <- RegionMatrix(
    object = object[[assay]],
    regions = regions,
    group.by = obj.groups,
    upstream = upstream,
    downstream = downstream,
    verbose = verbose,
    ...
  )
  mat$parameters$assay <- assay
  return(mat)
}

#' @method RegionMatrix ChromatinAssay5
#' @export
#' @rdname RegionMatrix
#' @concept heatmap
RegionMatrix.ChromatinAssay5 <- function(
  object,
  regions,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  upstream = 3000,
  downstream = 3000,
  verbose = TRUE,
  ...
) {
  # check that group.by is expected format
  if (!all(names(x = group.by) %in% colnames(x = object))) {
    stop("Incorrect cell grouping information supplied")
  }
  # get relevant fragment files
  allfrag <- Fragments(object = object)
  if (length(x = allfrag) == 0) {
    stop("No fragment files present in assay")
  }
  frag.keep <- sapply(X = allfrag, FUN = function(x) {
    any(names(x = group.by) %in% Cells(x = x))
  })
  if (sum(frag.keep) == 0) {
    stop("No fragments files for requested cells")
  }
  allfrag <- allfrag[frag.keep]
  matlist <- RegionMatrix(
    object = allfrag,
    regions = regions,
    group.by = group.by,
    upstream = upstream,
    downstream = downstream,
    verbose = verbose,
    ...
  )

  return(matlist)
}

#' @method RegionMatrix default
#' @export
#' @concept heatmap
#' @rdname RegionMatrix
#' @importFrom GenomicRanges resize strand
#' @importFrom IRanges IRanges ranges<-
#' @importFrom BiocGenerics start
#' @importFrom Rsamtools TabixFile scanTabix
#' @importFrom Seqinfo seqnames seqlevels seqlevels<-
#' @importFrom fastmatch fmatch
#' @importFrom Matrix sparseMatrix
RegionMatrix.default <- function(
  object,
  regions,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  upstream = 3000,
  downstream = 3000,
  verbose = TRUE,
  ...
) {
  # object is a list of fragment objects
  if (!inherits(x = object, what = "list")) {
    object <- list(object)
  }
  all.valid <- sapply(X = object, FUN = inherits, what = "Fragment2")
  if (!all(all.valid)) {
    stop("Must supply a list of Fragment objects")
  }

  # get center of region. Each window spans upstream + downstream + 1 bases
  # around the center, oriented 5' to 3' on the region strand. The window
  # start is kept as a plain vector rather than a trimmed range, so that a
  # window overlapping the start (or end) of a sequence keeps its full width
  # and its column alignment
  ncol.mat <- upstream + downstream + 1
  regions <- resize(x = regions, width = 1, fix = "center")
  on.minus <- as.vector(x = strand(x = regions) == "-")
  win.start <- start(x = regions) - ifelse(
    test = on.minus, yes = downstream, no = upstream
  )
  win.end <- win.start + ncol.mat - 1

  # each group of cells gets a region x position matrix. Insertions are
  # collected as (row, column, group) triplets across all fragment files and
  # summed into sparse matrices at the end
  unique.groups <- as.character(x = unique(x = group.by))
  unique.groups <- unique.groups[!is.na(x = unique.groups)]
  triplets <- list()

  for (i in seq_along(along.with = object)) {
    # open tabix connection
    fragfile <- GetFragmentData(object = object[[i]], slot = "file.path")
    fragindex <- GetFragmentData(object = object[[i]], slot = "file.index")
    cellnames <- GetFragmentData(object = object[[i]], slot = "cells")
    seqmap <- GetFragmentData(object = object[[i]], slot = "seqlevels")
    tabix.file <- TabixFile(file = fragfile, index = fragindex)
    open(con = tabix.file)

    # remove regions on sequences that aren't in this fragment file, otherwise
    # scanTabix aborts. orig.idx maps back to the input regions so that each
    # matrix row still corresponds to the region supplied by the caller
    in.file <- as.character(x = seqnames(x = regions)) %in%
      SeqnamesInFile(region = regions, seqmap = seqmap, tabix.file = tabix.file)
    regions.use <- regions[in.file]
    orig.idx <- which(x = in.file)
    n.dropped <- sum(!in.file)
    if (n.dropped > 0) {
      warning(
        n.dropped,
        ifelse(test = n.dropped == 1, yes = " region is", no = " regions are"),
        " on seqnames not present in the fragment file ", fragfile,
        ". These will be counted as zero.",
        call. = FALSE
      )
    }

    if (length(x = regions.use) > 0) {
      start.use <- win.start[orig.idx]
      # query the file using its own sequence names. Insertions are at base
      # raw + 1 for both fragment ends, so a fragment whose end insertion is on
      # the first base of the window ends one base before the window. Widen
      # the query by one base on the left so that tabix returns it; insertions
      # outside the window are removed below
      # (the window may run past a known sequence end, which tabix tolerates)
      query <- regions.use
      suppressWarnings(expr = ranges(x = query) <- IRanges(
        start = pmax(start.use - 1, 1),
        end = win.end[orig.idx]
      ))
      seqlevels(x = query) <- MapSeqnames(
        x = seqlevels(x = query), seqmap = seqmap, to = "file"
      )
      frags <- scanTabix(file = tabix.file, param = query)
      res <- TabixOutputToDataFrame(
        reads = frags, record.ident = TRUE
      )
      if (nrow(x = res) > 0) {
        # map file barcodes to object cell names, then to groups. Fragments
        # from cells outside group.by are dropped
        obj.cells <- names(x = cellnames)[fmatch(x = res$cell, table = cellnames)]
        groups <- as.character(x = group.by[obj.cells])
        keep <- !is.na(x = groups)
        res <- res[keep, , drop = FALSE]
        groups <- groups[keep]

        # insertion base is raw + 1 (see GetHexSequence); column 1 of the
        # + strand window is the window start, so
        # column = raw + 1 - start + 1
        offset <- start.use[res$ident] - 2
        cols <- c(res$start - offset, res$end - offset)
        # reverse for minus strand: column k is the window end - k + 1
        minus <- rep(x = on.minus[orig.idx][res$ident], times = 2)
        cols[minus] <- ncol.mat - cols[minus] + 1

        # each fragment contributes two insertions. An insertion outside the
        # window is dropped without discarding the other end of the fragment
        in.window <- cols >= 1 & cols <= ncol.mat
        triplets[[i]] <- data.frame(
          row = rep(x = orig.idx[res$ident], times = 2)[in.window],
          col = cols[in.window],
          group = rep(x = groups, times = 2)[in.window]
        )
      }
    }
    close(con = tabix.file)
  }

  # build one sparse matrix per group, summing repeated insertions
  triplets <- do.call(what = rbind, args = triplets)
  matlist <- list()
  for (grp in unique.groups) {
    use <- if (is.null(x = triplets)) integer(0) else which(triplets$group == grp)
    matlist[[grp]] <- sparseMatrix(
      i = triplets$row[use],
      j = triplets$col[use],
      x = rep(x = 1, times = length(x = use)),
      dims = c(length(x = regions), ncol.mat)
    )
  }

  # get normalization factors
  cells.per.group <- table(group.by, useNA = "always")
  lut <- as.vector(x = cells.per.group)
  names(x = lut) <- names(x = cells.per.group)
  
  
  # store upstream and downstream parameters
  params <- list(
    "upstream" = upstream,
    "downstream" = downstream,
    "cells" = lut
  )
  results <- list("matrix" = matlist, "parameters" = params)
  return(results)
}
