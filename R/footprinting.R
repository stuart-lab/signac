#' @include generics.R
#'
NULL

#' Get footprinting data
#'
#' Extract footprint data for a set of transcription factors or metafeatures.
#' This function will pull accessibility data for a given feature (eg, a TF),
#' and perform background normalization for each identity class. This is the
#' data that's used to create TF footprinting plots with the
#' [PlotFootprint()] function.
#'
#' @param object A Seurat object
#' @param features A vector of features to extract data for
#' @param assay Name of assay to use
#' @param group.by A grouping variable
#' @param idents Set of identities to group cells by
#' @export
#' @return Returns a data.frame with the following columns:
#'   - group: Cell group (determined by group.by parameter
#'   - position: Position relative to motif center
#'   - count: Normalized Tn5 insertion counts at each position
#'   - norm.value: Normalized Tn5 insertion counts at each position
#'   - feature: Name of the footprinted motif
#'   - class: observed or expected
#'
#' Returns `NULL` if no footprint information is found for any of the
#' features.
#' @concept footprinting
#' @importFrom SeuratObject DefaultAssay
GetFootprintData <- function(
  object,
  features,
  assay = NULL,
  group.by = NULL,
  idents = NULL
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("The requested assay is not a ChromatinAssay5")
  }

  region.enrichment <- RegionAggr(object = object[[assay]])

  # get existing features
  region.enrichment.names <- vapply(
    X = region.enrichment, FUN = function(x) x@name, FUN.VALUE = character(1)
  )

  obj.groups <- GetGroups(
    object = object,
    group.by = group.by,
    idents = idents
  )
  levels.stash <- levels(x = obj.groups)
  all.groups <- unique(x = obj.groups)

  # Loop through features to plot
  plot.data <- lapply(X = features, FUN = function(feature) {
    if (!(feature %in% region.enrichment.names)) {
      warning("Footprint information for ", feature, " not found in assay")
      return()
    }
    # could be a list of more than one
    agg.idx <- which(x = region.enrichment.names == feature)
    # get a list of agg.obj
    region.agg.list <- region.enrichment[agg.idx]

    if (length(x = region.agg.list) > 1) {
      # assert same motif size
      w <- unique(
        x = unlist(
          x = lapply(X = region.agg.list, FUN = function(x) width(x@regions))
        )
      )
      if (length(x = w) != 1) {
        warning("Feature ", feature, " have different motif width! Skipping")
        return(NULL)
      }
      motif.width <- w[[1]]
      # ensure upstream & downstream matches
      matrix.upstream <- vapply(
        X = region.agg.list, FUN = function(x) x@upstream, integer(1)
      )
      target.upstream <- min(matrix.upstream)
      matrix.downstream <- vapply(
        X = region.agg.list, FUN = function(x) x@downstream, integer(1)
      )
      target.downstream <- min(matrix.downstream)

      if (
        any(matrix.downstream != target.downstream) ||
          any(matrix.upstream != target.upstream)
      ) {
        warning(
          "Truncating matrices to the smallest width to align Footprint for ",
          feature
        )
      }

      all.mat <- lapply(X = region.agg.list, FUN = function(x) {
        mat <- x@matrix
        start_col <- x@upstream - target.upstream + 1
        end_col <- ncol(mat) - x@downstream + target.downstream
        mat <- mat[, start_col:end_col, drop = FALSE]
        rownames(mat) <- x@cells
        expected <- x@expected[start_col:end_col]
        list(
          matrix = mat,
          expected = expected,
          weight = nrow(x = mat) # number of cells
        )
      })

      fp <- do.call(rbind, lapply(all.mat, "[[", "matrix"))
      expected.mat <- do.call(
        what = rbind,
        args = lapply(X = all.mat, FUN = function(x) x$expected * x$weight)
      )
      weights <- vapply(X = all.mat, FUN = "[[", numeric(1), "weight")
      expected <- colSums(x = expected.mat) / sum(weights)
      # each expected vector was normalized by its own window's flanks, so
      # renormalize by the shared window's flanks as for the observed counts
      flanks <- mean(
        x = expected[FlankPositions(n = length(x = expected), background = 50)]
      )
      expected <- expected / flanks
    } else { # if only one agg.obj
      agg <- region.agg.list[[1]]
      motif.width <- width(x = agg@regions)[[1]]
      target.upstream <- agg@upstream
      target.downstream <- agg@downstream
      # extract cell x position insertion matrix
      fp <- agg@matrix
      rownames(fp) <- agg@cells
      # extract vector of expected
      expected <- agg@expected
    }

    ## --- Split into groups ----------------
    # background normalization by group
    bg.norm <- lapply(X = all.groups, FUN = function(x) {
      # which() drops NA group assignments rather than producing NA names
      cells.use <- names(x = obj.groups)[which(x = obj.groups == x)]
      cells.present <- intersect(x = cells.use, y = rownames(x = fp))
      if (length(x = cells.present) == 0) {
        return(NULL)
      }
      mat.use <- fp[cells.present, , drop = FALSE]
      return(BackgroundMeanNorm(x = mat.use, background = 50))
    })
    bg.norm <- Filter(f = Negate(f = is.null), x = bg.norm)
    if (length(x = bg.norm) == 0) {
      warning(
        "None of the requested cells have footprint information for ", feature
      )
      return(NULL)
    }
    bg.norm <- do.call(what = rbind, args = bg.norm)
    # add position
    center.offset <- floor(x = motif.width / 2)
    positions <- seq(
      from = -target.upstream - center.offset,
      to = target.downstream + motif.width - center.offset - 1
    )

    colnames(x = bg.norm) <- positions
    groupmeans <- ApplyMatrixByGroup(
      mat = bg.norm,
      groups = obj.groups[rownames(x = bg.norm)],
      fun = colMeans,
      normalize = FALSE
    )
    # add feature information
    groupmeans$feature <- feature
    groupmeans$class <- "Observed"
    groupmeans$position <- positions
    # add expected insertions
    expect.df <- data.frame(
      group = NA,
      count = expected,
      norm.value = expected,
      position = positions,
      feature = feature,
      class = "Expected"
    )
    groupmeans <- rbind(groupmeans, expect.df)
    return(groupmeans)
  })

  plot.data <- Filter(f = Negate(f = is.null), x = plot.data)
  if (length(x = plot.data) == 0) {
    return(NULL)
  }
  plot.data <- do.call(what = rbind, args = plot.data)
  if (!is.null(x = levels.stash)) {
    plot.data$group <- factor(x = plot.data$group, levels = levels.stash)
  }
  return(plot.data)
}

#' @param regions A set of genomic ranges containing the motif instances. These
#' should all be the same width.
#' @param genome A [BSgenome::BSgenome-class] object or any other object
#' supported by [BSgenome::getSeq()]. Do `showMethods("getSeq")` to get the list
#' of all supported object types.
#' @param motif.name Name of a motif stored in the assay to footprint. If not
#' supplied, must supply a set of regions.
#' @param key Key to store positional enrichment information under.
#' @param upstream Number of bases to extend upstream
#' @param downstream Number of bases to extend downstream
#' @param overwrite Overwrite existing [RegionAggregation-class] objects with
#' the same name
#' @param verbose Display messages
#' @param compute.expected Find the expected number of insertions at each
#' position given the local DNA sequence context and the insertion bias of Tn5
#' @param in.peaks Restrict motifs to those that fall in peaks
#' @param ... Arguments passed to other methods
#' @importFrom IRanges width
#' @importFrom future.apply future_lapply
#' @importFrom future nbrOfWorkers
#' @importFrom pbapply pblapply
#' @importFrom Seqinfo seqlengths
#' @export
#' @concept footprinting
#' @rdname Footprint
#' @method Footprint ChromatinAssay5
Footprint.ChromatinAssay5 <- function(
  object,
  genome,
  motif.name = NULL,
  key = motif.name,
  regions = NULL,
  assay = NULL,
  upstream = 250,
  downstream = 250,
  compute.expected = TRUE,
  in.peaks = FALSE,
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  if (is.null(x = motif.name) && is.null(x = regions)) {
    stop("Must supply the name of a motif or a set of regions")
  } else if (!is.null(x = motif.name) && !is.null(x = regions)) {
    stop("Supplied both a motif name and set of regions. Choose one only.")
  } else if (!is.null(x = motif.name)) {
    motif.obj <- Motifs(object = object)
    if (length(x = motif.name) != length(x = key)) {
      stop("A Key needs to be supplied for each motif")
    }
    regionlist <- lapply(X = motif.name, FUN = function(x) {
      GetFootprintRegions(motif.obj = motif.obj, motif.name = x)
    })
  } else {
    if (is.null(x = key)) {
      stop("Must set a key to store positional enrichment information")
    }
    # supplied regions, put into list
    if (!inherits(x = regions, what = "list")) {
      regionlist <- list(regions)
    } else {
      regionlist <- regions
    }
    all.widths <- sapply(X = regionlist, FUN = function(x) {
      length(x = unique(x = width(x = x))) == 1
    })
    if (!all(all.widths)) {
      stop("Manually-supplied regions must all have the same width.")
    }
    if (length(x = regionlist) != length(x = key)) {
      stop("A key needs to be supplied for each set of regions")
    }
  }
  if (compute.expected) {
    # check that bias is computed
    bias <- Bias(object = object)
    if (is.null(x = bias)) {
      if (verbose) {
        message("Computing Tn5 insertion bias")
      }
      region.end <- seqlengths(x = genome)[1]
      object <- InsertionBias(
        object = object,
        genome = genome,
        region = paste0(
          names(x = region.end),
          ":1-",
          as.character(x = region.end)
        ),
        verbose = verbose
      )
    }
  }

  # if overwrite is FALSE, skip motifs that already exist for Cells(object)
  if (!overwrite) {
    existing <- RegionAggr(object = object)
    if (length(x = existing) > 0) {
      existing.names <- vapply(
        X = existing, FUN = function(x) x@name, character(1)
      )

      keep.idx <- logical(length = length(x = key)) # which motifs to recompute
      for (i in seq_along(along.with = key)) {
        same.name.idx <- which(existing.names == key[[i]])
        if (length(x = same.name.idx) == 0) {
          keep.idx[i] <- TRUE
          next
        }
        # union cells
        existing.cells <- unique(x = unlist(
          x = lapply(
            X = existing[same.name.idx],
            FUN = function(x) x@cells
          ),
          use.names = FALSE
        ))
        if (all(Cells(x = object) %in% existing.cells)) {
          warning(sprintf(paste0(
            "Footprint for '%s' already exists and will not be recomputed. \n",
            "Set overwrite=TRUE to replace the existing Footprint, ",
            "or supply a different name to store it separately"
          ), key[[i]]), call. = FALSE, immediate. = TRUE)

          # subset key and regionlist
          keep.idx[i] <- FALSE
        } else {
          keep.idx[i] <- TRUE
        }
      }
      key <- key[keep.idx]
      regionlist <- regionlist[keep.idx]
    }
    if (length(x = regionlist) == 0) {
      # all exist already and overwrite=FALSE
      return(object)
    }
  }

  # run in parallel
  if (nbrOfWorkers() > 1) {
    mylapply <- future_lapply
  } else {
    mylapply <- ifelse(test = verbose, yes = pblapply, no = lapply)
  }

  reg.agg.list <- mylapply(
    X = seq_along(along.with = regionlist),
    FUN = function(x) {
      RunFootprint(
        object = object,
        genome = genome,
        regions = regionlist[[x]],
        name = key[[x]],
        upstream = upstream,
        downstream = downstream,
        compute.expected = compute.expected,
        in.peaks = in.peaks,
        verbose = verbose
      )
    }
  )
  # store in object
  RegionAggr(object = object, overwrite = overwrite) <- reg.agg.list

  return(object)
}

#' @rdname Footprint
#' @param assay Name of assay to use
#' @param overwrite Overwrite existing [RegionAggregation-class] objects with
#' the same name
#' @method Footprint Seurat
#' @export
#' @concept footprinting
#' @importFrom SeuratObject DefaultAssay
Footprint.Seurat <- function(
  object,
  genome,
  regions = NULL,
  motif.name = NULL,
  assay = NULL,
  upstream = 250,
  downstream = 250,
  in.peaks = FALSE,
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  object[[assay]] <- Footprint(
    object = object[[assay]],
    regions = regions,
    motif.name = motif.name,
    genome = genome,
    upstream = upstream,
    downstream = downstream,
    in.peaks = in.peaks,
    overwrite = overwrite,
    verbose = verbose,
    ...
  )
  return(object)
}

#' @param genome A [BSgenome::BSgenome-class] object or any other object
#' supported by [BSgenome::getSeq] with a `GRanges` and with known sequence
#' lengths ([Seqinfo::seqlengths]), such as an [Rsamtools::FaFile] for an
#' indexed FASTA file. Do `showMethods("getSeq")` to get the list of all
#' supported object types.
#' @param region Genomic region to use when assessing bias. Tn5 insertions in
#' this region are counted for each hexamer and normalized by the hexamer
#' frequency of the whole chromosome(s) the region lies on. Every one of the
#' 4096 hexamers must be observed at least once among the insertions in the
#' region, otherwise an error is raised.
#' @param verbose Display messages
#'
#' @importFrom IRanges IRanges
#' @export
#' @concept footprinting
#' @rdname InsertionBias
#' @method InsertionBias ChromatinAssay5
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#'
#' region.use <- GenomicRanges::GRanges(
#'   seqnames = c("chr1", "chr2"),
#'   IRanges(start = c(1, 1), end = c(195471971, 182113224))
#' )
#'
#' InsertionBias(
#'   object = atac_small,
#'   genome = BSgenome.Hsapiens.UCSC.hg38,
#'   region = region.use
#' )
#' }
InsertionBias.ChromatinAssay5 <- function(
  object,
  genome,
  region = "chr1:1-249250621",
  verbose = TRUE,
  ...
) {
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Please install Biostrings: BiocManager::install('Biostrings')")
  }
  if (!is(object = region, class2 = "GRanges")) {
    region <- GRanges(region)
  }
  chr.use <- unique(x = as.character(x = seqnames(x = region)))
  reads <- MultiGetReadsInRegion(
    object = object, region = region, verbose = verbose
  )
  # fetch whole chromosomes as GRanges: a character vector of sequence names is
  # only supported by some genome classes (e.g. BSgenome) and not by FaFile
  chr.lengths <- seqlengths(x = genome)[chr.use]
  if (any(is.na(x = chr.lengths))) {
    stop(
      "Sequence lengths not available in the genome for: ",
      paste(chr.use[is.na(x = chr.lengths)], collapse = ", ")
    )
  }
  raw <- c(reads$start, reads$end)
  insertions <- GRanges(
    seqnames = c(reads$chr, reads$chr),
    ranges = IRanges(start = raw - 2, end = raw + 3),
    strand = "+"
  )
  # hexamers around insertions within 3 bases of a chromosome end extend past
  # the sequence and cannot be fetched
  ins.lengths <- seqlengths(x = genome)[
    as.character(x = seqnames(x = insertions))
  ]
  in.bounds <- start(x = insertions) >= 1 & end(x = insertions) <= ins.lengths
  insertions <- insertions[in.bounds %in% TRUE]
  sequences <- as.vector(x = Biostrings::getSeq(x = genome, insertions))
  seq.freq <- table(sequences)
  # remove sequences containing non-ATCG characters
  keep.seq <- !grepl(pattern = "[^ATCGatcg]", x = names(x = seq.freq))
  insertion_hex_freq <- as.matrix(x = seq.freq[keep.seq])
  chr.ranges <- GRanges(
    seqnames = chr.use,
    ranges = IRanges(start = 1L, end = as.integer(x = chr.lengths)),
    strand = "+"
  )
  genome_freq <- Biostrings::oligonucleotideFrequency(
    x = Biostrings::getSeq(x = genome, chr.ranges),
    width = 6
  )
  genome_freq <- colSums(x = genome_freq)
  if (nrow(x = insertion_hex_freq) != length(x = genome_freq)) {
    stop("Not all hexamers represented in input region")
  }
  insertion_hex_freq <- insertion_hex_freq[names(x = genome_freq), ]
  bias <- insertion_hex_freq / genome_freq
  Bias(object = object) <- bias
  return(object)
}

#' @param assay Name of assay to use
#' @rdname InsertionBias
#' @method InsertionBias Seurat
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept footprinting
InsertionBias.Seurat <- function(
  object,
  genome,
  assay = NULL,
  region = "chr1:1-249250621",
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  object[[assay]] <- InsertionBias(
    object = object[[assay]],
    genome = genome,
    region = region,
    verbose = verbose,
    ...
  )
  return(object)
}

####### Not exported #######

# Extract the 6-base sequence surrounding a set of regions
#
# @param genome A genome object supported by `Biostrings::getSeq()`
# @param regions A GRanges object with all regions the same width
# @return A DNAStringSet
#' @importFrom GenomicRanges GRanges start end seqnames
#' @importFrom IRanges IRanges
GetHexSequence <- function(genome, regions) {
  hex.ranges <- GRanges(
    seqnames = seqnames(x = regions),
    ranges = IRanges(start = start(x = regions) - 3L, end = end(x = regions) + 2L),
    strand = "+"
  )
  return(Biostrings::getSeq(x = genome, hex.ranges))
}

# Remove regions whose extended window does not lie within its sequence
#
# @param regions A GRanges object
# @param genome A genome object. Sequence lengths are taken from the genome
# when available, otherwise from the regions
# @param upstream Number of bases the regions will be extended upstream
# @param downstream Number of bases the regions will be extended downstream
# @param padding Number of additional bases required before the start and after
# the end of the extended window, in genome coordinates
# @param verbose Display messages
# @return The regions whose padded window lies within the sequence bounds
#' @importFrom Seqinfo seqlengths seqnames
#' @importFrom GenomicRanges strand start end
DropOutOfBoundsRegions <- function(
  regions,
  genome,
  upstream,
  downstream,
  padding = c(0L, 0L),
  verbose = TRUE
) {
  if (length(x = regions) == 0) {
    stop("No regions to footprint")
  }
  on.plus <- as.vector(x = strand(x = regions) != "-")
  first.base <- start(x = regions) - padding[[1]] -
    ifelse(test = on.plus, yes = upstream, no = downstream)
  last.base <- end(x = regions) + padding[[2]] +
    ifelse(test = on.plus, yes = downstream, no = upstream)
  chroms <- as.character(x = seqnames(x = regions))
  chr.lengths <- unname(obj = seqlengths(x = regions)[chroms])
  genome.lengths <- tryCatch(
    expr = seqlengths(x = genome),
    error = function(e) NULL
  )
  if (!is.null(x = genome.lengths)) {
    # prefer the genome lengths, falling back to those stored with the regions
    from.genome <- unname(obj = genome.lengths[chroms])
    chr.lengths <- ifelse(
      test = is.na(x = from.genome), yes = chr.lengths, no = from.genome
    )
  }
  keep <- first.base >= 1 & (is.na(x = chr.lengths) | last.base <= chr.lengths)
  if (!all(keep)) {
    if (verbose) {
      message(
        "Removing ", sum(!keep), " regions too close to a chromosome end ",
        "for the requested window"
      )
    }
    regions <- regions[keep]
  }
  if (length(x = regions) == 0) {
    stop("No regions are far enough from the chromosome ends to footprint")
  }
  return(regions)
}

# Positions making up the left and right flanks of a position matrix or vector
# @param n Total number of positions
# @param background Number of positions to take from each end
# @return Returns an integer vector of positions
FlankPositions <- function(n, background = 50) {
  if (n < (2 * background)) {
    stop(
      "Cannot compute flanking positions: the region contains ", n,
      " positions but ", background, " positions are required at each end. ",
      "Reduce the background width or extend the region."
    )
  }
  return(c(seq_len(length.out = background), seq(n - background + 1, n)))
}

# Divide matrix by flanks
#' @importMethodsFrom Matrix mean
BackgroundMeanNorm <- function(x, background = 50) {
  positions.use <- FlankPositions(n = ncol(x = x), background = background)
  flanks <- mean(x = x[, positions.use])
  x <- x / flanks
  return(x)
}

# Find the expected number of insertions over a set of genomic regions
# given the DNA sequences and the insertion bias of Tn5 for the experiment
# @param dna.sequence A set of + strand DNA sequences from
# [GetHexSequence()]
# @param bias A vector describing Tn5 insertion frequency at each hexamer
# @param reverse Logical vector, one per sequence. If TRUE, positions are read
# in reverse order, matching the column reversal of minus strand regions in
# the observed insertion matrix. If NULL, no sequences are reversed.
# @param verbose Display messages
#' @importFrom Matrix sparseMatrix
#' @importFrom IRanges width narrow
FindExpectedInsertions <- function(
  dna.sequence,
  bias,
  reverse = NULL,
  verbose = TRUE
) {
  if (verbose) {
    message("Computing base composition at motif sites")
  }
  if (length(x = unique(x = width(x = dna.sequence))) != 1) {
    stop("All sequences must have the same width")
  }
  # GetHexSequence() pads each region with 3 bases upstream and 2
  # downstream, so a sequence of width W + 5 holds W hexamers
  total.hexamer.positions <- width(x = dna.sequence)[[1]] - 5
  reverse <- reverse %||% rep(FALSE, length(x = dna.sequence))
  if (length(x = reverse) != length(x = dna.sequence)) {
    stop("reverse must have one value per sequence")
  }
  hex.key <- seq_along(along.with = bias)
  names(hex.key) <- names(bias)

  # x is the hexamer frequency
  x <- vector(
    mode = "numeric",
    length = length(x = bias) * total.hexamer.positions
  )
  # i is the hexamers sequence
  i <- vector(
    mode = "numeric",
    length = length(x = bias) * total.hexamer.positions
  )
  # j is the base position
  j <- vector(
    mode = "numeric",
    length = length(x = bias) * total.hexamer.positions
  )
  current.pos <- 1

  for (jj in seq_len(length.out = total.hexamer.positions)) {
    # resize dna string set
    # column jj of a minus strand region is genomic position W - jj + 1
    hex.start <- ifelse(
      test = reverse,
      yes = total.hexamer.positions - jj + 1,
      no = jj
    )
    resized <- narrow(x = dna.sequence, start = hex.start, width = 6)
    resized <- as.character(x = resized)
    # need to remove any that contain N
    resized <- resized[!grepl(pattern = "N", x = resized)]
    # count
    frequencies <- table(resized)
    # drop anything not in the bias vector (for example hexamers containing an
    # IUPAC ambiguity code) before sizing the triplet slice, otherwise i is
    # filled from a shorter vector than x and j and gets silently recycled
    frequencies <- frequencies[names(x = frequencies) %in% names(x = hex.key)]
    if (length(x = frequencies) == 0) {
      next
    }
    end.pos <- current.pos + length(x = frequencies) - 1
    # append
    x[current.pos:end.pos] <- as.numeric(x = frequencies)
    j[current.pos:end.pos] <- jj
    i[current.pos:end.pos] <- as.vector(x = hex.key[names(x = frequencies)])
    # shift current position
    current.pos <- end.pos + 1
  }
  # trim vectors
  x <- x[1:(current.pos - 1)]
  i <- i[1:(current.pos - 1)]
  j <- j[1:(current.pos - 1)]

  # construct matrix
  hexamer.matrix <- sparseMatrix(
    i = i, j = j, x = x,
    dims = c(length(x = hex.key), total.hexamer.positions)
  )
  rownames(hexamer.matrix) <- names(x = hex.key)
  colnames(hexamer.matrix) <- seq_len(length.out = total.hexamer.positions)
  hexamer.matrix <- as.matrix(x = hexamer.matrix)

  if (verbose) {
    message("Computing expected Tn5 insertions per base")
  }
  # ensure correct order
  hexamer.matrix <- hexamer.matrix[names(x = bias), ]
  expected.insertions <- as.vector(
    x = crossprod(x = hexamer.matrix, y = as.matrix(x = bias))
  )

  # normalize expected by dividing by flanks, using the same flank definition
  # as BackgroundMeanNorm applies to the observed insertions
  positions.use <- FlankPositions(
    n = total.hexamer.positions, background = 50
  )
  flanks <- mean(x = expected.insertions[positions.use])
  expected.insertions <- expected.insertions / flanks
  return(expected.insertions)
}

# Extract regions for a given TF name
# @param motif.obj A Motif object
# @param motif.name Name of a motif to pull positional information for
GetFootprintRegions <- function(
  motif.obj,
  motif.name
) {
  if (is.null(x = motif.obj)) {
    stop("No motif information present in assay")
  }
  motif.positions <- GetMotifData(object = motif.obj, slot = "positions")
  if (is.null(x = motif.positions)) {
    stop("Motif positions not present in Motif object.")
  } else {
    if (motif.name %in% names(x = motif.positions)) {
      regions <- motif.positions[[motif.name]]
    } else {
      # convert to common name and look up
      common.names <- GetMotifData(object = motif.obj, slot = "motif.names")
      if (motif.name %in% common.names) {
        motif.idx <- names(x = which(x = common.names == motif.name))
        if (length(x = motif.idx) > 1) {
          warning(
            "Several motifs are named ", motif.name, " (",
            paste(motif.idx, collapse = ", "), "). Using ", motif.idx[[1]],
            ". Supply a motif ID to choose a different motif",
            immediate. = TRUE
          )
        }
        regions <- motif.positions[[motif.idx[[1]]]]
      } else {
        stop("Motif not found")
      }
    }
    return(regions)
  }
}

# Get size of motif that was footprinted
# @param object A Seurat object
# @param feature A vector of footprinted TFs
# @param assay Name of assay to use
#' @importFrom SeuratObject DefaultAssay
GetMotifSize <- function(
  object,
  features,
  assay = NULL
) {
  assay <- assay %||% DefaultAssay(object = object)
  agg.list <- RegionAggr(object[[assay]])

  sizes <- c()
  agg.list.names <- vapply(
    X = agg.list, FUN = function(x) x@name, FUN.VALUE = character(1)
  )
  for (i in features) {
    if (!i %in% agg.list.names) {
      stop("No footprinting data found for feature: ", i)
    }
    motif.agg <- agg.list[which(agg.list.names == i)][[1]]
    w <- unique(width(motif.agg@regions))
    if (length(w) != 1) {
      stop("Regions for feature ", i, " have inconsistent widths")
    }
    sizes <- c(sizes, w)
  }
  names(x = sizes) <- features
  return(sizes)
}

# Run Footprint function for a single set of regions
# @param object A ChromatinAssay object
# @param genome A BSgenome object
# @param regions A set of genomic regions
# @param name Name to store the footprint under
# @param upstream Number of bases to extend upstream
# @param downstream Number of bases to extend downstream
# @param in.peaks Restrict to motifs in peaks
#' @importFrom IRanges width subsetByOverlaps
#' @importFrom BiocGenerics sort
#' @importFrom GenomicRanges strand
RunFootprint <- function(
  object,
  genome,
  regions,
  name,
  upstream = 250,
  downstream = 250,
  compute.expected = TRUE,
  in.peaks = FALSE,
  verbose = TRUE
) {
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Please install Biostrings: BiocManager::install('Biostrings')")
  }
  regions <- sort(x = regions)
  if (in.peaks) {
    regions <- subsetByOverlaps(x = regions, ranges = granges(x = object))
  }
  # Extend() trims windows that pass a chromosome end, misaligning columns.
  # Expected insertions also need 3 bases before and 2 after (GetHexSequence)
  regions <- DropOutOfBoundsRegions(
    regions = regions,
    genome = genome,
    upstream = upstream,
    downstream = downstream,
    padding = if (compute.expected) c(3L, 2L) else c(0L, 0L),
    verbose = verbose
  )
  motif.regions <- regions
  # extend upstream and downstream
  regions <- Extend(
    x = regions,
    upstream = upstream,
    downstream = downstream
  )
  if (compute.expected) {
    bias <- Bias(object = object)
    expected.insertions <- FindExpectedInsertions(
      dna.sequence = GetHexSequence(genome = genome, regions = regions),
      bias = bias,
      reverse = as.vector(x = strand(x = regions) == "-"),
      verbose = verbose
    )
  } else {
    expected.insertions <- rep(1, width(x = regions)[[1]])
  }
  if (verbose) {
    message("Computing observed Tn5 insertions per base")
  }

  # count insertions at each position for each cell
  insertion.matrix <- CreateRegionPileupMatrix(
    object = object,
    regions = regions,
    cells = Cells(x = object)
  ) # returns a sparse dgcMatrix that does not have nrows()
  # rows are ordered by fragment file, and cells with no fragments in any
  # region are absent, so align to the assay's cells before labelling them.
  # Passing Cells(object) positionally would otherwise mislabel the rows
  insertion.matrix <- PadMissingCells(
    mat = insertion.matrix, cells = Cells(x = object)
  )
  # get expected insertions
  expected.insertions <- as.numeric(x = expected.insertions)
  agg.obj <- CreateRegionAggregationObject(
    mat = as.matrix(x = insertion.matrix),
    regions = motif.regions,
    upstream = upstream,
    downstream = downstream,
    name = name,
    expected = expected.insertions,
    cells = rownames(x = insertion.matrix)
  )

  return(agg.obj)
}
