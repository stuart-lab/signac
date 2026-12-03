#' @include generics.R
#' @importFrom utils globalVariables
#'
NULL

#' @export
#' @concept qc
#' @rdname ATACqc
#' @importFrom utils read.table tail write.table
ATACqc.default <- function(
  object,
  annotations,
  fragtk.path = NULL,
  cells = NULL,
  outdir = tempdir(),
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  # find fragtk and check that it is recent enough
  fragtk.path <- fragtk_pathcheck(fragtk.path = fragtk.path)
  if (!dir.exists(paths = outdir)) {
    stop("Requested output directory does not exist")
  }

  object <- normalizePath(path = object, mustWork = TRUE)

  # get tss positions from annotations
  tss <- GetTSSPositions(ranges = annotations)

  # temp files
  tss.path <- tempfile(pattern = "signac_fragtk_tss", tmpdir = outdir)
  out.path <- tempfile(pattern = "signac_fragtk_qc", tmpdir = outdir)
  err.path <- tempfile(pattern = "signac_fragtk_stderr")
  cells.path <- NULL
  on.exit(expr = unlink(x = err.path), add = TRUE)
  if (cleanup) {
    on.exit(expr = unlink(x = c(tss.path, out.path, cells.path)), add = TRUE)
  }

  # write tss as 0-based half-open BED
  tss.df <- as.data.frame(x = tss)
  tss.df[, 2] <- tss.df[, 2] - 1L
  write.table(
    x = tss.df,
    file = tss.path,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE
  )

  # call fragtk qc
  args <- c(
    "qc",
    "--fragments", shQuote(string = object),
    "--bed", shQuote(string = tss.path),
    "--outfile", shQuote(string = out.path)
  )
  if (!is.null(x = cells)) {
    cells.path <- tempfile(pattern = "signac_fragtk_cells", tmpdir = outdir)
    writeLines(text = unique(x = as.character(x = cells)), con = cells.path)
    args <- c(args, "--cells", shQuote(string = cells.path))
  }

  # always capture stderr so that a logged error can be detected, and replay
  # it when verbose
  exit_code <- system2(
    command = fragtk.path,
    args = args,
    stdout = if (verbose) "" else FALSE,
    stderr = err.path,
    wait = TRUE
  )
  fragtk.stderr <- if (file.exists(err.path)) {
    readLines(con = err.path, warn = FALSE)
  } else {
    character()
  }
  if (verbose && length(x = fragtk.stderr) > 0) {
    message(paste(fragtk.stderr, collapse = "\n"))
  }
  # fragtk can log an error and still exit with status 0, sometimes after
  # writing an output file with only a header
  fragtk.error <- any(grepl(pattern = "(^|\\s)ERROR\\s", x = fragtk.stderr))
  if (exit_code != 0 || !file.exists(out.path) || fragtk.error) {
    stop(
      if (exit_code != 0) {
        paste0("fragtk returned a non-zero exit code (", exit_code, ")")
      } else if (fragtk.error) {
        "fragtk reported an error"
      } else {
        "fragtk did not write an output file"
      },
      if (length(x = fragtk.stderr) > 0) {
        paste0(":\n", paste(tail(x = fragtk.stderr, n = 20), collapse = "\n"))
      }
    )
  }

  # load results
  md <- read.table(file = out.path, header = TRUE, row.names = 1, sep = "\t")
  if (nrow(x = md) == 0) {
    warning("fragtk returned no cells", call. = FALSE, immediate. = TRUE)
  }
  return(md)
}

#' @export
#' @concept qc
#' @rdname ATACqc
#' @method ATACqc Fragment2
#' @importFrom GenomeInfoDb renameSeqlevels
ATACqc.Fragment2 <- function(
  object,
  annotations,
  fragtk.path = NULL,
  outdir = tempdir(),
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  fpath <- GetFragmentData(object = object, slot = "file.path")
  if (verbose) {
    message("Processing ", fpath)
  }

  # convert annotation seqlevels to match fragment file
  seqlevel.conversion <- GetFragmentData(object = object, slot = "seqlevels")
  if (!is.null(x = seqlevel.conversion)) {
    annotations <- suppressWarnings(
      expr = renameSeqlevels(x = annotations, value = seqlevel.conversion)
    )
  }

  # only compute QC for the cells in the fragment object
  cellconvert <- GetFragmentData(object = object, slot = "cells")
  md <- ATACqc(
    object = fpath,
    fragtk.path = fragtk.path,
    annotations = annotations,
    cells = unname(obj = cellconvert),
    outdir = outdir,
    cleanup = cleanup,
    verbose = verbose,
    ...
  )

  # convert cell names
  if (!is.null(x = cellconvert)) {
    cc <- names(x = cellconvert)
    names(x = cc) <- cellconvert
    cellconvert <- cellconvert[cellconvert %in% rownames(x = md)]
    md <- md[cellconvert, ]
    rownames(x = md) <- cc[rownames(x = md)]
  }

  return(md)
}

#' @export
#' @concept qc
#' @rdname ATACqc
#' @method ATACqc ChromatinAssay5
#' @importFrom utils write.table
ATACqc.ChromatinAssay5 <- function(
  object,
  annotations = NULL,
  fragtk.path = NULL,
  outdir = tempdir(),
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  annotations <- annotations %||% Annotation(object = object)
  if (is.null(x = annotations)) {
    stop("Gene annotation information not set")
  }
  frags <- Fragments(object = object)

  results <- data.frame()

  for (i in seq_along(along.with = frags)) {
    md <- ATACqc(
      object = frags[[i]],
      fragtk.path = fragtk.path,
      annotations = annotations,
      outdir = outdir,
      cleanup = cleanup,
      verbose = verbose,
      ...
    )
    results <- rbind(results, md)
  }
  return(results)
}

#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param suffix Suffix to append to the names of QC metric columns that
#' already exist in the object metadata, to avoid overwriting them. For
#' example, if a `TSS_enrichment` column is already present, the value computed
#' here will instead be stored as `TSS_enrichment<suffix>`. Set to `NULL` to
#' disable this behavior and allow existing columns to be overwritten.
#'
#' Note that the `FIP` metric returned here is the fraction of insertions in
#' promoters, computed by `fragtk`, and is different from the
#' fraction of reads in peaks computed by [FRiP()].
#' 
#' @rdname ATACqc
#' @method ATACqc Seurat
#' @importFrom SeuratObject AddMetaData DefaultAssay
#' @export
#' @concept qc
ATACqc.Seurat <- function(
  object,
  assay = NULL,
  annotations = NULL,
  fragtk.path = NULL,
  outdir = tempdir(),
  cleanup = TRUE,
  verbose = TRUE,
  suffix = ".atacqc",
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  md <- ATACqc(
    object = object[[assay]],
    fragtk.path = fragtk.path,
    annotations = annotations,
    outdir = outdir,
    cleanup = cleanup,
    verbose = verbose,
    ...
  )
  # avoid overwriting existing metadata columns, for example when ATACqc has
  # already been run on the object
  if (!is.null(x = suffix)) {
    clash <- intersect(x = colnames(x = md), y = colnames(x = object[[]]))
    if (length(x = clash) > 0) {
      warning(
        "The following metadata columns already exist and will be added with ",
        "the suffix '", suffix, "': ", paste(clash, collapse = ", "),
        call. = FALSE
      )
      to.rename <- colnames(x = md) %in% clash
      colnames(x = md)[to.rename] <- paste0(
        colnames(x = md)[to.rename], suffix
      )
    }
  }
  object <- AddMetaData(object = object, metadata = md)
  return(object)
}

#' @param verbose Display messages
#' @rdname BinarizeCounts
#' @importFrom methods is slot "slot<-" as
#' @importFrom Matrix drop0
#' @export
#' @concept preprocessing
#' @examples
#' x <- matrix(data = sample(0:3, size = 25, replace = TRUE), ncol = 5)
#' BinarizeCounts(x)
BinarizeCounts.default <- function(
  object,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  if (inherits(x = object, what = "IterableMatrix")) {
    if (!requireNamespace("BPCells", quietly = TRUE)) {
      stop("Please install BPCells: remotes::install_github('bnprks/BPCells')")
    }
    # any non-zero value becomes 1
    object <- BPCells::binarize(
      mat = object, threshold = 0, strict_inequality = TRUE
    )
  } else if (inherits(x = object, what = "CsparseMatrix")) {
    if (!is(object = object, class2 = "dsparseMatrix")) {
      # pattern (ngCMatrix) and logical (lgCMatrix) matrices have no numeric
      # x slot; convert to a double matrix first
      object <- as(object = object, Class = "dMatrix")
    }
    # explicitly stored zeros must remain zero, so test each stored value
    # rather than setting every stored value to 1
    slot(object = object, name = "x") <- as.numeric(
      x = slot(object = object, name = "x") != 0
    )
    object <- drop0(x = object)
  } else {
    object[object != 0] <- 1
  }
  return(object)
}

#' @rdname BinarizeCounts
#' @method BinarizeCounts Assay
#' @importFrom SeuratObject LayerData SetAssayData
#' @export
#' @concept preprocessing
BinarizeCounts.Assay <- function(
  object,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  data.matrix <- LayerData(object = object, layer = "counts")
  object <- SetAssayData(
    object = object,
    layer = "counts",
    new.data = BinarizeCounts(
      object = data.matrix, assay = assay, verbose = verbose
    )
  )
  return(object)
}

#' @rdname BinarizeCounts
#' @method BinarizeCounts StdAssay
#' @importFrom SeuratObject LayerData LayerData<-
#' @export
#' @concept preprocessing
#' @examples
#' BinarizeCounts(atac_small[["peaks"]])
BinarizeCounts.StdAssay <- function(
  object,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  # include split layers (counts.1, counts.2, ...)
  layers <- MatchLayers(object = object, layer = "counts")
  for (l in layers) {
    LayerData(object = object, layer = l) <- BinarizeCounts(
      object = LayerData(object = object, layer = l),
      assay = assay,
      verbose = verbose
    )
  }
  return(object)
}

#' @param assay Name of assay to use. Can be a list of assays,
#' and binarization will be applied to each.
#' @rdname BinarizeCounts
#' @method BinarizeCounts Seurat
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept preprocessing
#' @examples
#' BinarizeCounts(atac_small)
BinarizeCounts.Seurat <- function(
  object,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  for (i in seq_along(along.with = assay)) {
    assay.data <- object[[assay[[i]]]]
    assay.data <- BinarizeCounts(
      object = assay.data,
      assay = assay[[i]],
      verbose = verbose
    )
    object[[assay[[i]]]] <- assay.data
  }
  return(object)
}

#' Downsample Features
#'
#' Randomly downsample features and assign to VariableFeatures for the object.
#' This will select n features at random.
#'
#' @param object A Seurat object
#' @param assay Name of assay to use. Default is the active assay.
#' @param n Number of features to retain (default 20000).
#' @param verbose Display messages
#' @importFrom SeuratObject DefaultAssay "VariableFeatures<-"
#' @return Returns a [SeuratObject::Seurat()] object with
#' [SeuratObject::VariableFeatures()] set to the randomly sampled features.
#' @export
#' @concept preprocessing
#' @examples
#' DownsampleFeatures(atac_small, n = 10)
DownsampleFeatures <- function(
  object,
  assay = NULL,
  n = 20000,
  verbose = TRUE
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (n > nrow(object[[assay]])) {
    stop("Requested more features than present in the assay")
  }
  if (verbose) {
    message("Randomly downsampling features")
  }
  VariableFeatures(object = object, assay = assay) <- sample(
    x = rownames(x = object[[assay]]), size = n, replace = FALSE
  )
  return(object)
}

#' @param assay Name of assay to use
#' @param min.cutoff Cutoff for feature to be included in the VariableFeatures
#' for the object. This can be a percentile specified as 'q' followed by the
#' minimum percentile, for example 'q5' to set the top 95% most common features
#' as the VariableFeatures for the object. Alternatively, this can be an integer
#' specifying the minimum number of counts for the feature
#' to be included in the set of VariableFeatures. For example, setting to 10
#' will include features with >10 total counts in the set of VariableFeatures.
#' If `NULL`, include all features in VariableFeatures. If `NA`, compute and
#' store the feature metadata (total count and percentile for each feature)
#' without changing the VariableFeatures for the assay.
#' @param verbose Display messages
#'
#' @importFrom Matrix rowSums
#' @importFrom stats ecdf
#' @rdname FindTopFeatures
#' @export
#' @concept preprocessing
#' @examples
#' FindTopFeatures(object = atac_small[["peaks"]]["data"])
FindTopFeatures.default <- function(
  object,
  assay = NULL,
  min.cutoff = "q5",
  verbose = TRUE,
  ...
) {
  featurecounts <- rowSums(x = object)
  return(HVFInfoFromCounts(counts = featurecounts, min.cutoff = min.cutoff))
}

# Build the highly-variable-feature info table from per-feature total counts
#
# Shared by the FindTopFeatures methods so that the min.cutoff semantics are
# defined in one place.
#
# @param counts A named numeric vector of total counts per feature
# @param min.cutoff Either NULL (all features variable), NA (no variable
# feature selection), a numeric count threshold, or a percentile given as
# "q<n>"
#
# @return A data.frame with count, percentile, rank and variable columns. Only
# the count and percentile columns are returned when min.cutoff is NA.
#
#' @importFrom stats ecdf
HVFInfoFromCounts <- function(counts, min.cutoff = "q5") {
  e.dist <- ecdf(x = counts)
  hvf.info <- data.frame(
    row.names = names(x = counts),
    count = counts,
    percentile = e.dist(counts)
  )
  if (IsNACutoff(x = min.cutoff)) {
    # only compute the feature metadata; do not select variable features.
    # The rank column is omitted because SeuratObject treats a vf_*_rank
    # column as a variable feature selection.
    return(hvf.info)
  }
  hvf.info$rank <- rank(x = -hvf.info$percentile, ties.method = "min")
  if (is.null(x = min.cutoff)) {
    hvf.info$variable <- TRUE
  } else if (is.numeric(x = min.cutoff)) {
    hvf.info$variable <- hvf.info$count > min.cutoff
  } else {
    percentile.use <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(x = min.cutoff))
    ) / 100
    if (is.na(x = percentile.use)) {
      stop(
        "min.cutoff must be NULL, a number, or a percentile given as ",
        "'q' followed by a number, for example 'q5'"
      )
    }
    hvf.info$variable <- hvf.info$percentile > percentile.use
  }
  return(hvf.info)
}

#' @param layer Name of layer to use
#' @rdname FindTopFeatures
#' @importFrom SeuratObject LayerData VariableFeatures
#' @export
#' @method FindTopFeatures StdAssay
#' @concept preprocessing
#' @examples
#' FindTopFeatures(object = atac_small[["peaks"]])
FindTopFeatures.StdAssay <- function(
  object,
  assay = NULL,
  layer = "counts",
  min.cutoff = "q5",
  key = "topfeatures",
  verbose = TRUE,
  ...
) {
  layer <- MatchLayers(object = object, layer = layer)
  total.counts <- NULL
  for (i in seq_along(along.with = layer)) {
    if (isTRUE(x = verbose)) {
      message("Finding variable features for layer ", layer[i])
    }
    data.use <- LayerData(object = object, layer = layer[i], fast = TRUE)
    counts.layer <- rowSums(x = data.use)
    names(x = counts.layer) <- Features(x = object, layer = layer[i])
    if (is.null(x = total.counts)) {
      total.counts <- counts.layer
    } else {
      # sum feature counts across layers, retaining features that are present
      # in only some of the layers
      all.features <- union(
        x = names(x = total.counts), y = names(x = counts.layer)
      )
      summed <- setNames(
        object = numeric(length = length(x = all.features)), nm = all.features
      )
      summed[names(x = total.counts)] <- total.counts
      summed[names(x = counts.layer)] <- summed[names(x = counts.layer)] +
        counts.layer
      total.counts <- summed
    }
  }
  # percentile, rank and cutoff are computed on the counts summed over layers
  hvf.use <- HVFInfoFromCounts(counts = total.counts, min.cutoff = min.cutoff)
  keep.vf <- IsNACutoff(x = min.cutoff)
  if (keep.vf) {
    # min.cutoff = NA: store the feature metadata but leave the variable
    # features unchanged. Record the current variable features so they can be
    # restored if adding the new metadata columns would otherwise change them.
    has.vf.cols <- any(
      c("var.features", "var.features.rank") %in% colnames(x = object[[]])
    )
    old.vf <- tryCatch(
      expr = VariableFeatures(object = object),
      error = function(e) NULL
    )
  } else {
    object[["var.features"]] <- NULL
    object[["var.features.rank"]] <- NULL
  }
  for (i in seq_along(along.with = layer)) {
    hvf.layer <- hvf.use
    colnames(x = hvf.layer) <- paste(
      "vf",
      key,
      layer[i],
      colnames(x = hvf.use),
      sep = "_"
    )
    object <- RemoveVFColumns(
      object = object,
      key = key,
      layer = layer[i],
      columns = names(x = hvf.layer)
    )
    object[[names(x = hvf.layer)]] <- hvf.layer
  }
  if (keep.vf && !has.vf.cols && length(x = old.vf) > 0) {
    # variable features were derived from another method's feature metadata;
    # pin them so that the new columns do not change the selection
    VariableFeatures(object = object) <- old.vf
  }
  return(object)
}

# Remove the variable feature columns stored by a method for a layer
#
# SeuratObject uses the variable features of the method whose columns appear
# last, so removing existing columns before adding new ones makes a re-run
# method the current selection.
#
# @param object A StdAssay object
# @param key The method key used in the column names
# @param layer The layer name used in the column names
# @param columns Names of the columns about to be added; always removed
# @return The object with columns vf_<key>_<layer>_<stat> removed. <stat> must
# contain no underscore, so columns of a layer whose name extends this one are
# kept
RemoveVFColumns <- function(object, key, layer, columns = NULL) {
  prefix <- paste("vf", key, layer, "", sep = "_")
  cols <- colnames(x = object[[]])
  stats <- substring(text = cols, first = nchar(x = prefix) + 1)
  remove <- startsWith(x = cols, prefix = prefix) &
    nchar(x = stats) > 0 &
    !grepl(pattern = "_", x = stats, fixed = TRUE)
  remove <- remove | cols %in% columns
  if (any(remove)) {
    object[[cols[remove]]] <- NULL
  }
  return(object)
}

# Check whether a min.cutoff value is a single NA
#
# @param x A min.cutoff value
# @return TRUE if x is a length-one NA value
IsNACutoff <- function(x) {
  return(length(x = x) == 1 && is.na(x = x))
}

#' @param key Key to use when storing the highly variable feature information in
#' the assay.
#' @rdname FindTopFeatures
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept preprocessing
#' @method FindTopFeatures Seurat
#' @examples
#' FindTopFeatures(atac_small)
FindTopFeatures.Seurat <- function(
  object,
  assay = NULL,
  layer = "counts",
  min.cutoff = "q5",
  key = "topfeatures",
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object)
  assay.data <- object[[assay]]
  assay.data <- FindTopFeatures(
    object = assay.data,
    assay = assay,
    layer = layer,
    min.cutoff = min.cutoff,
    key = key,
    verbose = verbose,
    ...
  )
  object[[assay]] <- assay.data
  return(object)
}

#' @rdname FitMeanVar
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param layer Name of layer to use. If NULL, use the default layer(s).
#' @param nfeatures Number of features to selected as top variable features.
#' If `NA`, the feature statistics are stored but the variable features are not
#' changed. For split layers (for example after `merge()`), features passing
#' `min.cutoff` in every layer are selected first, by their summed rank.
#' @param loess.span `span` parameter passed to the [stats::loess()] function.
#' If the span is too small for every local fit to contain enough features with
#' distinct mean values (for example in small datasets where many features share
#' the same mean), it is increased to the smallest workable value and a message
#' is displayed.
#' @param min.cutoff Minimum number of counts for a feature to be eligible for
#' variable feature selection.
#' @param weight.mean How much to weight the ranking of features according to
#' their mean. Setting `weight.mean=0` will rank features according to their
#' residual variance only.
#' @param bins Number of bins to use when downsampling features across the range
#' of mean count values.
#' @param sample_per_bin Number of features to select per mean count bin in
#' feature downsampling step.
#' @param key Key to use when storing the highly variable feature information in
#' the assay.
#' @param verbose Display messages.
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept preprocessing
#' @method FitMeanVar Seurat
#' @examples
#' \dontrun{
#' FitMeanVar(atac_small)
#' }
FitMeanVar.Seurat <- function(
  object,
  assay = NULL,
  layer = NULL,
  nfeatures = 20000,
  loess.span = 0.1,
  min.cutoff = 10,
  weight.mean = 0,
  bins = 1000,
  sample_per_bin = 50,
  key = "dsLoess",
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object)
  assay.data <- object[[assay]]
  assay.data <- FitMeanVar(
    object = assay.data,
    layer = layer,
    loess.span = loess.span,
    nfeatures = nfeatures,
    min.cutoff = min.cutoff,
    weight.mean = weight.mean,
    bins = bins,
    sample_per_bin = sample_per_bin,
    key = key,
    verbose = verbose,
    ...
  )
  object[[assay]] <- assay.data
  return(object)
}

#' @rdname FitMeanVar
#' @importFrom SeuratObject LayerData Features VariableFeatures VariableFeatures<-
#' @export
#' @concept preprocessing
#' @method FitMeanVar StdAssay
FitMeanVar.StdAssay <- function(
  object,
  layer = NULL,
  loess.span = 0.1,
  nfeatures = 20000,
  min.cutoff = 10,
  weight.mean = 0,
  bins = 1000,
  sample_per_bin = 50,
  key = "dsLoess",
  verbose = TRUE,
  ...
) {
  layer <- MatchLayers(object = object, layer = layer)
  hvf.list <- list()
  for (i in seq_along(along.with = layer)) {
    if (isTRUE(x = verbose)) {
      message("Finding variable features for layer ", layer[i])
    }
    data <- LayerData(object = object, layer = layer[i], fast = TRUE)
    hvf <- FitMeanVar(
      object = data,
      loess.span = loess.span,
      min.cutoff = min.cutoff,
      weight.mean = weight.mean,
      bins = bins,
      nfeatures = nfeatures,
      sample_per_bin = sample_per_bin,
      verbose = verbose,
      ...
    )
    rownames(x = hvf) <- Features(x = object, layer = layer[i])
    hvf.list[[layer[i]]] <- hvf
  }
  object <- AddLayerVariableFeatures(
    object = object,
    hvf.list = hvf.list,
    key = key,
    nfeatures = nfeatures
  )
  return(object)
}

# Store per-layer variable feature statistics and set the variable features
#
# Shared by the FitMeanVar and PearsonResidualVar StdAssay methods. Statistics
# are stored as vf_<key>_<layer>_<stat>, and features are selected by their
# rank summed over layers.
#
# @param object A StdAssay object
# @param hvf.list A list of data.frames named by layer, with features as
# rownames and a rank column
# @param key Method key used in the column names
# @param nfeatures Number of variable features to set. If NA, only the
# statistics are stored; the rank and variable columns are dropped because
# SeuratObject treats them as a variable feature selection.
#
# @return The object with the feature metadata and variable features updated
#' @importFrom SeuratObject VariableFeatures VariableFeatures<-
#' @importFrom utils head
AddLayerVariableFeatures <- function(object, hvf.list, key, nfeatures) {
  keep.vf <- IsNACutoff(x = nfeatures)
  if (keep.vf) {
    has.vf.cols <- any(
      c("var.features", "var.features.rank") %in% colnames(x = object[[]])
    )
    old.vf <- tryCatch(
      expr = VariableFeatures(object = object),
      error = function(e) NULL
    )
  } else {
    object[["var.features"]] <- NULL
    object[["var.features.rank"]] <- NULL
  }
  feature.ranks <- list()
  for (l in names(x = hvf.list)) {
    hvf <- hvf.list[[l]]
    feature.ranks[[l]] <- setNames(object = hvf$rank, nm = rownames(x = hvf))
    if (keep.vf) {
      hvf <- hvf[, !colnames(x = hvf) %in% c("rank", "variable"), drop = FALSE]
    }
    colnames(x = hvf) <- paste("vf", key, l, colnames(x = hvf), sep = "_")
    object <- RemoveVFColumns(
      object = object,
      key = key,
      layer = l,
      columns = names(x = hvf)
    )
    object[[names(x = hvf)]] <- hvf
  }
  if (keep.vf) {
    if (!has.vf.cols && length(x = old.vf) > 0) {
      # variable features were derived from another method's feature
      # metadata; pin them so that the new columns do not change the selection
      VariableFeatures(object = object) <- old.vf
    }
    return(object)
  }
  # order by the number of layers in which a feature is eligible (non-NA rank)
  # before the summed rank, so that features absent from some layers are not
  # favoured for having fewer ranks summed
  feature.ranks <- unlist(x = unname(obj = feature.ranks))
  feature.ranks <- feature.ranks[!is.na(x = feature.ranks)]
  n.eligible <- tapply(
    X = feature.ranks,
    INDEX = names(x = feature.ranks),
    FUN = length
  )
  rank.sum <- tapply(
    X = feature.ranks,
    INDEX = names(x = feature.ranks),
    FUN = sum
  )
  feature.order <- order(-n.eligible, rank.sum)
  top_features <- head(x = names(x = rank.sum)[feature.order], n = nfeatures)
  VariableFeatures(object = object) <- top_features
  return(object)
}

#' @rdname FitMeanVar
#' @param random.seed Random seed to set for sampling.
#' @importFrom SeuratObject DefaultAssay
#' @importFrom sparseMatrixStats rowVars
#' @importFrom stats loess predict
#' @export
#' @concept preprocessing
#' @method FitMeanVar default
FitMeanVar.default <- function(
  object,
  nfeatures = 20000,
  loess.span = 0.1,
  min.cutoff = 10,
  weight.mean = 0,
  bins = 1000,
  sample_per_bin = 50,
  random.seed = 1234,
  verbose = TRUE,
  ...
) {
  rs <- rowSums(x = object)

  if (is.character(x = min.cutoff)) {
    percentile.use <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(min.cutoff))
    ) / 100
    count.thresh <- quantile(x = rs, probs = percentile.use, na.rm = TRUE)[[1]]
  } else {
    count.thresh <- min.cutoff
  }
  n.eligible <- sum(rs >= count.thresh)
  if (verbose) {
    message(
      n.eligible, " of ", nrow(x = object),
      " features are eligible for selection after count filtering"
    )
  }
  if (n.eligible == 0) {
    stop("No features remain after filtering by min.cutoff")
  }
  df <- data.frame(
    mean = rowMeans(x = object),
    variance = rowVars(x = object),
    variance.expected = 0,
    total.counts = rs
  )

  # run on a dataframe containing mean, variance, total.counts
  df <- FitMeanVar(
    object = df,
    loess.span = loess.span,
    weight.mean = weight.mean,
    bins = bins,
    sample_per_bin = sample_per_bin,
    random.seed = random.seed,
    verbose = verbose,
    ...
  )

  df$rank[df$total.counts < count.thresh] <- NA
  if (IsNACutoff(x = nfeatures)) {
    return(df)
  }
  # order() sorts NA last rather than dropping it, so features below the count
  # threshold would be selected once nfeatures exceeds the number of eligible
  # features. Restrict the ranking to the eligible features.
  eligible <- which(x = !is.na(x = df$rank))
  vf <- eligible[head(
    x = order(df$rank[eligible], decreasing = FALSE),
    n = nfeatures
  )]
  df$variable <- FALSE
  df$variable[vf] <- TRUE
  return(df)
}

#' @rdname FitMeanVar
#' @importFrom sparseMatrixStats rowVars
#' @importFrom stats loess predict
#' @importFrom withr with_seed
#' @export
#' @concept preprocessing
#' @method FitMeanVar data.frame
FitMeanVar.data.frame <- function(
  object,
  loess.span = 0.1,
  weight.mean = 0,
  bins = 1000,
  sample_per_bin = 50,
  random.seed = 1234,
  verbose = TRUE,
  ...
) {
  if (!all(c("mean", "variance") %in% colnames(x = object))) {
    stop("Mean and variance information must be stored in the input dataframe")
  }
  object$log_mean <- log1p(x = object$mean)
  breaks <- seq(
    min(object$log_mean, na.rm = TRUE),
    max(object$log_mean, na.rm = TRUE),
    length.out = bins + 1
  )
  object$bin <- findInterval(
    x = object$log_mean,
    vec = breaks,
    rightmost.closed = TRUE
  )
  sampled_idx <- with_seed(seed = random.seed, code = unlist(x = lapply(
    X = split(x = seq_len(length.out = nrow(x = object)), f = object$bin),
    FUN = function(idx) {
      if (length(x = idx) > sample_per_bin) {
        idx <- idx[sample(
          x = length(x = idx),
          size = sample_per_bin,
          replace = FALSE
        )]
      }
      return(idx)
    }
  ), use.names = FALSE))
  # loess does not extrapolate, so always include the features with the lowest
  # and highest mean
  sampled.range <- range(object$log_mean[sampled_idx], na.rm = TRUE)
  if (min(object$log_mean, na.rm = TRUE) < sampled.range[1]) {
    sampled_idx <- c(sampled_idx, which.min(x = object$log_mean))
  }
  if (max(object$log_mean, na.rm = TRUE) > sampled.range[2]) {
    sampled_idx <- c(sampled_idx, which.max(x = object$log_mean))
  }
  sampled_df <- object[sampled_idx, , drop = FALSE]
  loess.span <- CheckLoessSpan(
    x = sampled_df$log_mean,
    span = loess.span,
    verbose = verbose
  )
  object$log.variance.expected <- tryCatch(
    expr = {
      loess_fit <- loess(
        formula = log1p(x = variance) ~ log_mean,
        data = sampled_df,
        span = loess.span
      )
      predict(object = loess_fit, newdata = object$log_mean)
    },
    error = function(e) {
      stop(
        "Unable to fit the mean-variance relationship with loess.span = ",
        signif(x = loess.span, digits = 3), ". Try increasing loess.span. ",
        "Original error: ", conditionMessage(c = e),
        call. = FALSE
      )
    }
  )
  object$variance.expected <- expm1(x = object$log.variance.expected)
  object$variance.residual <- log1p(x = object$variance) -
    object$log.variance.expected
  object$variance.residual[is.na(x = object$variance.residual)] <- 0

  object$residual.rank <- rank(
    x = -object$variance.residual, ties.method = "average"
  )
  object$mean.rank <- rank(x = -object$mean, ties.method = "average")
  object$rank <- (weight.mean * object$mean.rank) +
    ((1 - weight.mean) * object$residual.rank)
  return(object)
}

# Ensure the loess span gives a well-defined local fit
#
# loess fits a local quadratic using the nearest floor(n * span) points. When
# many features share the same mean (common for small datasets or sparse
# features), a small span gives neighbourhoods containing a single distinct x
# value, and the fit fails ("zero-width neighborhood"). This increases the span
# so that every neighbourhood contains at least `min.points` points and more
# points than the two largest groups of tied x values combined, which
# guarantees at least three distinct x values per neighbourhood.
#
# @param x Numeric vector of predictor values used for the fit
# @param span Requested span
# @param min.points Minimum number of points in each neighbourhood
# @param verbose Display a message when the span is increased
#
# @return The span to use
CheckLoessSpan <- function(x, span, min.points = 10, verbose = TRUE) {
  x <- x[is.finite(x = x)]
  n <- length(x = x)
  if (length(x = unique(x = x)) < 3) {
    stop(
      "Too few features with distinct mean values (",
      length(x = unique(x = x)), ") to fit the mean-variance relationship. ",
      "At least 3 are required.",
      call. = FALSE
    )
  }
  ties <- sort(x = as.vector(x = table(x)), decreasing = TRUE)
  needed <- max(min.points, sum(head(x = ties, n = 2)) + 1)
  min.span <- needed / n
  if (span < min.span) {
    if (verbose) {
      message(
        "Increasing loess.span from ", signif(x = span, digits = 3), " to ",
        signif(x = min.span, digits = 3), " so that each local fit contains ",
        "at least ", needed, " features"
      )
    }
    span <- min.span
  }
  return(span)
}

#' @param assay Name of assay to use
#' @param min.counts Minimum number of counts for feature to be eligible for
#' variable features
#' @param ncell.batch Number of cells to process in each batch. Higher number
#' increases speed but uses more memory.
#' @param nfeatures Number of top features to set as the variable features.
#' If `NA`, the feature statistics are stored but the variable features are not
#' changed. For split layers (for example after `merge()`), features passing
#' `min.counts` in every layer are selected first, by their summed rank.
#' @param theta Theta value for analytic Pearson residual calculation
#' @param verbose Display messages
#'
#' @importFrom Matrix rowMeans
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @rdname PearsonResidualVar
#' @export
#' @concept preprocessing
#' @examples
#' PearsonResidualVar(object = atac_small[["peaks"]]["counts"])
PearsonResidualVar.default <- function(
  object,
  assay = NULL,
  nfeatures = 20000,
  min.counts = 100,
  ncell.batch = 100,
  theta = 10,
  weight.mean = 0,
  verbose = TRUE,
  ...
) {
  # compute Pearson residual variance for each feature
  # low-memory implementation that does not construct the entire matrix of
  # cell x feature Pearson residuals

  # Analytic Pearson residuals (Lause et al. 2021):
  # (X - μ) / sqrt(μ + μ²/θ), clipped at sqrt(n_cell), with
  # μ_ij = feature total_i * cell total_j / grand total

  feature_means <- rowMeans(x = object)
  nonzero_mean <- feature_means > 0

  if (verbose) {
    message(
      "Retaining ",
      sum(nonzero_mean),
      " features with mean greater than zero"
    )
  }
  rn <- rownames(x = object)
  rcount <- rowSums(x = object)
  cell_totals <- colSums(x = object)

  # residuals are undefined for cells with no counts (μ = 0)
  cells.use <- which(x = cell_totals > 0)
  if (verbose && length(x = cells.use) < length(x = cell_totals)) {
    message(
      "Excluding ", length(x = cell_totals) - length(x = cells.use),
      " cells with zero total counts"
    )
  }
  object <- object[nonzero_mean, cells.use, drop = FALSE]
  cell_totals <- cell_totals[cells.use]
  feature_fraction <- rcount[nonzero_mean] / sum(cell_totals)

  N <- length(x = cells.use)
  clip_threshold <- sqrt(x = N)

  # iterate over the values for each feature,
  # compute the pearson residual variance
  resid_sums <- vector(mode = "numeric", length = nrow(x = object))
  resid_sum_square <- vector(mode = "numeric", length = nrow(x = object))
  nbatch <- ceiling(N / ncell.batch)
  if (nbatch <= 1) verbose <- FALSE

  if (verbose) pb <- txtProgressBar(min = 1, max = nbatch, style = 3)
  for (i in seq_len(length.out = nbatch)) {
    cells.interval.start <- 1 + ((i - 1) * ncell.batch)
    cells.interval.end <- min(N, (i * ncell.batch))
    cells.batch <- cells.interval.start:cells.interval.end

    mu <- outer(X = feature_fraction, Y = cell_totals[cells.batch])
    resid <- (as.matrix(x = object[, cells.batch, drop = FALSE]) - mu) /
      sqrt(x = mu + (mu * mu) / theta)
    resid[resid > clip_threshold] <- clip_threshold
    resid[resid < -clip_threshold] <- -clip_threshold
    rs <- rowSums(x = resid)
    resid_sums <- resid_sums + rs
    resid_sum_square <- resid_sum_square + rowSums(resid^2)
    if (verbose) {
      setTxtProgressBar(pb, i)
    }
  }

  # Variance = [sum_of_squares - n * mean^2] / n
  resid_mean <- resid_sums / N
  pearson_residual_variance <- (resid_sum_square - (N * resid_mean^2)) / N
  resid.all <- rep(x = 0, length(x = feature_means))
  resid.all[nonzero_mean] <- pearson_residual_variance

  res_rank <- rank(x = -resid.all, ties.method = "average")
  mean_rank <- rank(x = -feature_means, ties.method = "average")
  feature.rank <- (weight.mean * mean_rank) + ((1 - weight.mean) * res_rank)

  # features with fewer than min.counts total counts are not eligible to be
  # selected as variable features. Their statistics are still returned; the
  # NA rank excludes them from selection in the StdAssay method, which sorts the
  # ranks and drops NA
  if (!is.null(x = min.counts)) {
    ineligible <- rcount < min.counts
    if (all(ineligible)) {
      warning(
        "No features have at least min.counts (", min.counts, ") counts; ",
        "no features are eligible to be selected as variable features",
        call. = FALSE
      )
    }
    feature.rank[ineligible] <- NA
  }

  # construct dataframe
  hvf.info <- data.frame(
    row.names = rn,
    count = rcount,
    mean = feature_means,
    ResidualVariance = resid.all,
    rank = feature.rank
  )

  return(hvf.info)
}

#' @rdname PearsonResidualVar
#' @importFrom SeuratObject VariableFeatures LayerData
#' @export
#' @method PearsonResidualVar StdAssay
#' @concept preprocessing
#' @examples
#' PearsonResidualVar(object = atac_small[["peaks"]])
PearsonResidualVar.StdAssay <- function(
  object,
  assay = NULL,
  nfeatures = 20000,
  theta = 10,
  min.counts = 100,
  weight.mean = 0,
  ncell.batch = 100,
  key = "pearson",
  verbose = TRUE,
  ...
) {
  layer <- MatchLayers(object = object, layer = "counts")
  hvf.list <- list()
  for (i in seq_along(along.with = layer)) {
    if (isTRUE(x = verbose)) {
      message("Finding variable features for layer ", layer[i])
    }
    data.use <- LayerData(object = object, layer = layer[i], fast = TRUE)
    hvf <- PearsonResidualVar(
      object = data.use,
      assay = assay,
      min.counts = min.counts,
      theta = theta,
      weight.mean = weight.mean,
      ncell.batch = ncell.batch,
      verbose = verbose,
      ...
    )
    rownames(x = hvf) <- Features(x = object, layer = layer[i])
    hvf.list[[layer[i]]] <- hvf
  }
  object <- AddLayerVariableFeatures(
    object = object,
    hvf.list = hvf.list,
    key = key,
    nfeatures = nfeatures
  )
  return(object)
}

#' @rdname PearsonResidualVar
#' @param weight.mean Weighting to apply to the feature mean relative to the
#' Pearson residual variance for ranking features. `weight.mean=0` will
#' rank features based on the Pearson residual variance only.
#' @param key Key to use when storing the highly variable feature information in
#' the assay.
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept preprocessing
#' @method PearsonResidualVar Seurat
#' @examples
#' PearsonResidualVar(atac_small)
PearsonResidualVar.Seurat <- function(
  object,
  assay = NULL,
  min.counts = 100,
  weight.mean = 0,
  theta = 10,
  ncell.batch = 100,
  key = "pearson",
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object)
  assay.data <- object[[assay]]
  assay.data <- PearsonResidualVar(
    object = assay.data,
    assay = assay,
    min.counts = min.counts,
    weight.mean = weight.mean,
    ncell.batch = ncell.batch,
    theta = theta,
    key = key,
    verbose = verbose,
    ...
  )
  object[[assay]] <- assay.data
  return(object)
}

#' Calculate fraction of reads in peaks per cell
#'
#' @param object A Seurat object
#' @param assay Name of the assay containing a peak x cell matrix
#' @param total.fragments Name of a metadata column containing the total number
#' of sequenced fragments for each cell. This can be computed using the
#' [CountFragments()] function. An error is raised if the column is not
#' present. If the assay contains multiple counts layers (for example after
#' splitting the assay), the in-peak counts are summed over all counts layers.
#' @param col.name Name of column in metadata to store the FRiP information.
#' @param verbose Display messages
#'
#' @importFrom Matrix colSums
#' @importFrom SeuratObject LayerData AddMetaData
#'
#' @export
#' @concept qc
#' @return Returns a [SeuratObject::Seurat()] object
#' @examples
#' # count the total fragments for each cell and store them in the metadata
#' fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
#' total <- CountFragments(fragments = fpath, verbose = FALSE)
#' rownames(x = total) <- total$CB
#' atac_small$fragments <- total[colnames(x = atac_small), "frequency_count"]
#' FRiP(object = atac_small, assay = "peaks", total.fragments = "fragments")
FRiP <- function(
  object,
  assay,
  total.fragments,
  col.name = "FRiP",
  verbose = TRUE
) {
  md <- object[[]]
  if (
    length(x = total.fragments) != 1 ||
      !(total.fragments %in% colnames(x = md))
  ) {
    stop(
      "Column '", paste(total.fragments, collapse = ", "),
      "' not found in the object metadata"
    )
  }
  if (verbose) {
    message("Calculating fraction of reads in peaks per cell")
  }
  # sum the in-peak counts over every counts layer, so that assays with split
  # layers (for example after merging or split()) cover all cells
  assay.data <- object[[assay]]
  count.layers <- MatchLayers(object = assay.data, layer = "counts")
  peak.counts <- unlist(x = lapply(
    X = count.layers,
    FUN = function(x) {
      colSums(x = LayerData(object = assay.data, layer = x))
    }
  ))
  # a cell may appear in more than one layer; sum its counts across layers
  peak.counts <- tapply(
    X = peak.counts, INDEX = names(x = peak.counts), FUN = sum
  )
  cells.use <- intersect(x = rownames(x = md), y = names(x = peak.counts))
  # index both vectors by cell name so values are never recycled or misaligned
  total_fragments_cell <- setNames(
    object = md[[total.fragments]], nm = rownames(x = md)
  )
  frip <- as.vector(x = peak.counts[cells.use]) /
    total_fragments_cell[cells.use]
  names(x = frip) <- cells.use
  object <- AddMetaData(object = object, metadata = frip, col.name = col.name)
  return(object)
}

#' @param genome A `BSgenome` object or any other object supported by
#' `getSeq`. Do `showMethods("getSeq")` to get the list of all
#' supported object types.
#' @param verbose Display messages
#'
#' @importMethodsFrom GenomicRanges width
#' @rdname RegionStats
#' @export
#' @concept motifs
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' RegionStats(
#'   object = rownames(atac_small),
#'   genome = BSgenome.Hsapiens.UCSC.hg38
#' )
#' }
RegionStats.default <- function(
  object,
  genome,
  verbose = TRUE,
  ...
) {
  if (!requireNamespace("BSgenome", quietly = TRUE)) {
    stop("Please install BSgenome: BiocManager::install('BSgenome')")
  }
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Please install Biostrings: BiocManager::install('Biostrings')")
  }
  sequence.length <- width(x = object)
  common.seq <- intersect(x = seqlevels(x = object), y = seqlevels(x = genome))
  if (length(x = common.seq) < length(x = seqlevels(x = object))) {
    warning("Not all seqlevels present in supplied genome", immediate. = TRUE)
  }
  seq.keep <- as.character(x = seqnames(x = object)) %in% common.seq
  enum <- seq_along(along.with = seq.keep)
  object <- object[seq.keep]
  object <- keepSeqlevels(
    x = object, value = common.seq, pruning.mode = "coarse"
  )
  sequences <- Biostrings::getSeq(x = genome, object)
  gc <- Biostrings::letterFrequency(
    x = sequences, letters = "CG"
  ) / sequence.length[seq.keep] * 100
  colnames(gc) <- "GC.percent"
  dinuc <- Biostrings::dinucleotideFrequency(sequences)
  sequence.stats <- cbind(dinuc, gc)
  # fill missing seqnames with NA
  nadf <- as.data.frame(
    x = matrix(nrow = sum(!seq.keep), ncol = ncol(x = sequence.stats))
  )
  colnames(x = nadf) <- colnames(x = sequence.stats)
  rownames(x = nadf) <- enum[!seq.keep]
  rownames(x = sequence.stats) <- enum[seq.keep]
  sequence.stats <- rbind(sequence.stats, nadf)
  sequence.stats <- sequence.stats[as.character(x = enum), , drop = FALSE]
  sequence.stats <- cbind(sequence.stats, sequence.length)
  return(sequence.stats)
}

#' @rdname RegionStats
#' @method RegionStats GRangesAssay
#' @importFrom methods slot
#' @export
#' @concept motifs
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' RegionStats(
#'   object = atac_small[["peaks"]],
#'   genome = BSgenome.Hsapiens.UCSC.hg38
#' )
#' }
RegionStats.GRangesAssay <- function(
  object,
  genome,
  verbose = TRUE,
  ...
) {
  regions <- granges(x = object)
  feature.metadata <- RegionStats(
    object = regions,
    genome = genome,
    verbose = verbose,
    ...
  )
  rownames(x = feature.metadata) <- rownames(x = object)
  meta.data <- object[[]]
  feature.metadata <- feature.metadata[rownames(x = meta.data), , drop = FALSE]
  # overwrite columns from a previous run
  meta.data[colnames(x = feature.metadata)] <- feature.metadata
  object[[names(x = meta.data)]] <- NULL
  object[[names(x = meta.data)]] <- meta.data
  return(object)
}

#' @param assay Name of assay to use
#' @rdname RegionStats
#' @method RegionStats Seurat
#' @export
#' @concept motifs
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' RegionStats(
#'   object = atac_small,
#'   assay = "bins",
#'   genome = BSgenome.Hsapiens.UCSC.hg38
#' )
#' }
RegionStats.Seurat <- function(
  object,
  genome,
  assay = NULL,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  assay.data <- object[[assay]]
  assay.data <- RegionStats(
    object = assay.data,
    genome = genome,
    verbose = verbose,
    ...
  )
  object[[assay]] <- assay.data
  return(object)
}

#' @param method Which TF-IDF implementation to use. Choice of:
#' 1. The TF-IDF implementation used by Stuart & Butler et al. 2019
#'    (\doi{10.1101/460147}). This computes
#'    \eqn{\log(TF \times IDF)}.
#' 2. The TF-IDF implementation used by Cusanovich & Hill
#'    et al. 2018 (\doi{10.1016/j.cell.2018.06.052}). This
#'    computes \eqn{TF \times (\log(IDF))}.
#' 3. The log-TF method used by Andrew Hill.
#'    This computes \eqn{\log(TF) \times \log(IDF)}.
#' 4. The method used by 10x Genomics Cell Ranger ATAC. Counts are not
#'    normalized by the total counts in each cell, and are multiplied by
#'    \eqn{\log((N + 1) / (1 + n))}, where \eqn{N} is the number of cells
#'    and \eqn{n} is the number of cells with a non-zero count for the
#'    feature.
#' @param scale.factor Which scale factor to use. Default is 10000. The scale
#' factor is only used by methods 1 and 3 (where a log transformation is
#' applied); it has no effect for methods 2 and 4.
#' @param idf A precomputed IDF vector to use, with one value per feature (row)
#' in the input matrix, as computed internally when `idf = NULL`. For methods
#' 1-3 this is the raw inverse document frequency, i.e. the total number of
#' cells divided by the total counts for each feature (0 for features with no
#' counts). For method 4 it is \eqn{\log((N + 1) / (1 + n))} (see `method`).
#' The same method-specific transformation is applied to a supplied IDF as to
#' the internally computed one (for example \eqn{\log(1 + IDF)} for methods 2
#' and 3), so supplying the IDF computed from the input matrix reproduces the
#' result obtained with `idf = NULL`. If NULL, compute based on the input data
#' matrix. For split layers (for example after `merge()`), the IDF is computed
#' across all layers, matching the result after `JoinLayers()`. A supplied IDF
#' is used for every layer and must match the features of each.
#' @param verbose Print progress
#' @rdname RunTFIDF
#' @importFrom Matrix colSums rowSums Diagonal tcrossprod
#' @importFrom methods is "slot<-" slot
#' @export
#' @concept preprocessing
#' @examples
#' mat <- matrix(data = rbinom(n = 25, size = 5, prob = 0.2), nrow = 5)
#' RunTFIDF(object = mat)
RunTFIDF.default <- function(
  object,
  assay = NULL,
  method = 1,
  scale.factor = 1e4,
  idf = NULL,
  verbose = TRUE,
  ...
) {
  if (length(x = method) != 1 || !isTRUE(x = method %in% 1:4)) {
    stop("method must be one of 1, 2, 3 or 4")
  }
  if (inherits(x = object, what = "data.frame")) {
    object <- as.matrix(x = object)
  }
  if (verbose) {
    message("Performing TF-IDF normalization")
  }
  npeaks <- colSums(x = object)
  zero.cells <- npeaks == 0
  if (any(zero.cells)) {
    warning("Some cells contain 0 total counts")
  }
  # a cell with no counts has an undefined term frequency; give it a weight of
  # zero so that it stays zero rather than becoming Inf or NA
  cell.weight <- numeric(length = length(x = npeaks))
  cell.weight[!zero.cells] <- 1 / npeaks[!zero.cells]
  if (method == 4) {
    tf <- object
  } else {
    if (inherits(x = object, what = "IterableMatrix")) {
      tf <- BPCells::multiply_cols(mat = object, vec = cell.weight)
    } else {
      tf <- tcrossprod(x = object, y = Diagonal(x = cell.weight))
    }
  }
  if (!is.null(x = idf)) {
    if (!is.numeric(x = idf)) {
      stop("idf parameter must be a numeric vector")
    }
    if (length(x = idf) != nrow(x = object)) {
      stop(
        "Length of supplied IDF vector does not match",
        " number of rows in input matrix"
      )
    }
    if (anyNA(x = idf) || any(!is.finite(x = idf)) || any(idf < 0)) {
      stop("Supplied IDF values must be finite and non-negative")
    }
    # a zero IDF is what is computed for a feature with no counts, so it is
    # accepted, but an all-zero vector is almost certainly a mistake
    if (all(idf == 0)) {
      stop("Supplied IDF values cannot all be zero")
    }
    idf <- as.numeric(x = idf)
    if (verbose) {
      message("Using precomputed IDF vector")
    }
  } else if (method == 4) {
    # Cell Ranger ATAC: log((N + 1) / (1 + number of cells with the feature))
    ncells <- rowSums(x = BinarizeCounts(object = object, verbose = FALSE))
    if (any(ncells == 0)) {
      warning("Some features contain 0 total counts")
    }
    idf <- log(ncol(x = object) + 1) - log(1 + ncells)
  } else {
    rsums <- rowSums(x = object)
    zero.count <- rsums == 0
    if (any(zero.count)) {
      warning("Some features contain 0 total counts")
    }
    idf <- numeric(length = length(x = rsums))
    idf[!zero.count] <- ncol(x = object) / rsums[!zero.count]
  }

  # idf now holds the IDF, whether supplied or computed (for methods 1-3 the
  # raw number of cells / feature total counts). Apply the method-specific
  # transform in the same way in both cases.
  if (method == 2) {
    idf <- log(1 + idf)
  } else if (method == 3) {
    tf <- LogScaleMatrix(mat = tf, scale.factor = scale.factor)
    idf <- log(1 + idf)
  }
  if (inherits(x = object, what = "IterableMatrix")) {
    norm.data <- BPCells::multiply_rows(mat = tf, vec = idf)
  } else {
    norm.data <- Diagonal(n = length(x = idf), x = idf) %*% tf
  }
  if (method == 1) {
    norm.data <- LogScaleMatrix(mat = norm.data, scale.factor = scale.factor)
  }
  colnames(x = norm.data) <- colnames(x = object)
  rownames(x = norm.data) <- rownames(x = object)
  if (inherits(x = norm.data, what = "sparseMatrix")) {
    # set NA values to 0
    vals <- slot(object = norm.data, name = "x")
    vals[is.na(x = vals)] <- 0
    slot(object = norm.data, name = "x") <- vals
  }

  return(norm.data)
}

# Apply log1p(x * scale.factor) to a matrix
#
# For a sparse matrix only the stored values are transformed, since
# log1p(0) is 0. Dense matrices and BPCells IterableMatrix objects are
# transformed as a whole.
#
# @param mat A matrix
# @param scale.factor Value to scale by before taking the log
#
# @return A matrix of the same class as the input
#
LogScaleMatrix <- function(mat, scale.factor) {
  if (inherits(x = mat, what = "sparseMatrix")) {
    slot(object = mat, name = "x") <- log1p(
      x = slot(object = mat, name = "x") * scale.factor
    )
    return(mat)
  }
  return(log1p(x = mat * scale.factor))
}

#' @rdname RunTFIDF
#' @method RunTFIDF StdAssay
#' @export
#' @concept preprocessing
#' @importFrom SeuratObject LayerData
#' @examples
#' RunTFIDF(atac_small[["peaks"]])
RunTFIDF.StdAssay <- function(
  object,
  assay = NULL,
  method = 1,
  scale.factor = 1e4,
  idf = NULL,
  layer = "counts",
  save = "data",
  verbose = TRUE,
  ...
) {
  olayer <- layer <- unique(x = layer)
  layer <- MatchLayers(object = object, layer = layer)
  save <- SaveLayerNames(layer = layer, pattern = olayer, save = save)
  overwrite <- save %in% layer & save != layer
  if (any(overwrite)) {
    stop(
      "Saving the results would overwrite input layer(s): ",
      paste(save[overwrite], collapse = ", ")
    )
  }
  # one IDF across split layers, to match running on the joined layer
  global.idf <- is.null(x = idf) && length(x = layer) > 1
  if (global.idf) {
    if (verbose) {
      message("Computing IDF across ", length(x = layer), " layers")
    }
    idf <- SplitLayerIDF(object = object, layers = layer, method = method)
  }
  for (i in seq_along(along.with = layer)) {
    l <- layer[i]
    if (verbose) {
      message("Processing layer: ", l)
    }
    layer.features <- Features(x = object, layer = l)
    layer.idf <- idf
    if (global.idf) {
      layer.idf <- unname(obj = idf[layer.features])
      if (all(layer.idf == 0)) {
        # RunTFIDF rejects an all-zero supplied IDF; the layer's own IDF is
        # also all zero
        layer.idf <- NULL
      }
    }
    LayerData(
      object = object,
      layer = save[i],
      features = layer.features,
      cells = Cells(x = object, layer = l)
    ) <- RunTFIDF(
      object = LayerData(object = object, layer = l, fast = NA),
      method = method,
      scale.factor = scale.factor,
      idf = layer.idf,
      verbose = verbose && !global.idf,
      ...
    )
  }
  return(object)
}

# Name the layers that RunTFIDF results are saved in
#
# When several layers are processed, appends each input layer's split suffix
# to `save`, so that counts.1 and counts.2 (requested by pattern "counts" or by
# name) are saved in data.1 and data.2. A single input layer is saved to `save`
# as given.
#
# @param layer Names of the input layers
# @param pattern The layer name(s) or search pattern(s) that were requested
# @param save The output layer name, or one name for each layer
#
# @return One output layer name for each input layer
SaveLayerNames <- function(layer, pattern, save) {
  if (length(x = save) == length(x = layer)) {
    return(save)
  }
  if (length(x = save) != 1) {
    stop("save must be a single layer name or one name for each layer")
  }
  if (length(x = layer) == 1) {
    return(save)
  }
  suffix <- vapply(
    X = layer,
    FUN = function(l) {
      # requested by a pattern that the layer name extends ("counts")
      p <- pattern[
        startsWith(x = l, prefix = pattern) & nchar(x = pattern) < nchar(x = l)
      ]
      if (length(x = p) > 0) {
        return(substring(text = l, first = max(nchar(x = p)) + 1))
      }
      # requested by name: use the suffix from the first "."
      return(sub(pattern = "^[^.]*", replacement = "", x = l))
    },
    FUN.VALUE = character(length = 1L),
    USE.NAMES = FALSE
  )
  return(make.unique(names = paste0(save, suffix)))
}

# IDF over several split layers, as computed on the joined layer by
# RunTFIDF: the number of cells / total counts per feature for methods 1-3, and
# log((N + 1) / (1 + cells with the feature)) for method 4. Returns a vector
# named by feature.
#' @importFrom Matrix rowSums
SplitLayerIDF <- function(object, layers, method = 1) {
  features <- unique(x = unlist(x = lapply(
    X = layers,
    FUN = Features,
    x = object
  ), use.names = FALSE))
  totals <- setNames(
    object = numeric(length = length(x = features)), nm = features
  )
  cells <- character(length = 0L)
  for (l in layers) {
    mat <- LayerData(object = object, layer = l, fast = NA)
    if (method == 4) {
      mat <- BinarizeCounts(object = mat, verbose = FALSE)
    }
    rs <- rowSums(x = mat)
    totals[names(x = rs)] <- totals[names(x = rs)] + rs
    cells <- union(x = cells, y = Cells(x = object, layer = l))
  }
  zero.count <- totals == 0
  if (any(zero.count)) {
    warning("Some features contain 0 total counts")
  }
  if (method == 4) {
    return(log(length(x = cells) + 1) - log(1 + totals))
  }
  idf <- length(x = cells) / totals
  idf[zero.count] <- 0
  return(idf)
}

#' @param assay Name of assay to use.
#' @param layer Name of layer to use.
#' @param save Name of layer to save results in.
#' @rdname RunTFIDF
#' @method RunTFIDF Seurat
#' @export
#' @concept preprocessing
#' @examples
#' RunTFIDF(object = atac_small)
RunTFIDF.Seurat <- function(
  object,
  assay = NULL,
  method = 1,
  scale.factor = 1e4,
  idf = NULL,
  layer = "counts",
  save = "data",
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object)
  assay.data <- object[[assay]]
  assay.data <- RunTFIDF(
    object = assay.data,
    assay = assay,
    method = method,
    scale.factor = scale.factor,
    idf = idf,
    layer = layer,
    save = save,
    verbose = verbose,
    ...
  )
  object[[assay]] <- assay.data
  return(object)
}
