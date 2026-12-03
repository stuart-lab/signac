#' @include generics.R
#'
NULL

# check the macs3 mode and that the other settings are valid for it
macs3_modecheck <- function(mode, broad = FALSE) {
  if (!mode %in% c("callpeak", "hmmratac")) {
    stop("Invalid macs3 command, choose between `callpeak` or `hmmratac`")
  }
  if (mode == "hmmratac" && isTRUE(x = broad)) {
    stop("broad = TRUE is not supported with mode = \"hmmratac\"")
  }
}

# Minimum MACS3 version required by CallPeaks
MACS3_MIN_VERSION <- "3.1.0"

# macs3 paths that passed the version check. Each CallPeaks method checks the
# path, so this avoids running `macs3 --version` repeatedly
macs3.version.cache <- new.env(parent = emptyenv())

# find macs3, check that it is executable and recent enough
macs3_pathcheck <- function(macs3.path) {
  macs3.path <- macs3.path %||% unname(obj = Sys.which(names = "macs3"))
  # expand ~, as the path is quoted for the shell
  macs3.path <- path.expand(path = macs3.path)
  if (nchar(x = macs3.path) == 0) {
    stop(
      "MACS3 not found. Please install MACS3: ",
      "https://macs3-project.github.io/MACS/"
    )
  } else if (file.access(names = macs3.path, mode = 0) == -1) {
    stop(
      "MACS3 does not exist at specified path. Please install MACS3: ",
      "https://macs3-project.github.io/MACS/"
    )
  } else if (file.access(names = macs3.path, mode = 1) == -1) {
    stop("MACS3 exists but is not executable")
  }

  if (!isTRUE(x = macs3.version.cache[[macs3.path]])) {
    # `macs3 --version` prints "macs3 <version>"
    version <- paste(
      suppressWarnings(expr = system2(
        command = macs3.path, args = "--version", stdout = TRUE, stderr = TRUE
      )),
      collapse = " "
    )
    version <- regmatches(
      x = version, m = regexpr(pattern = "[0-9]+(\\.[0-9]+)+", text = version)
    )
    if (length(x = version) == 0 ||
          package_version(x = version) < MACS3_MIN_VERSION) {
      stop(
        "CallPeaks requires MACS3 >= ", MACS3_MIN_VERSION, " (found ",
        if (length(x = version) == 0) "unknown version" else version,
        "). Please upgrade MACS3: pip install --upgrade macs3"
      )
    }
    # only a passing check is cached, so an upgrade is picked up
    assign(x = macs3.path, value = TRUE, envir = macs3.version.cache)
  }

  return(macs3.path)
}

#' @importFrom GenomicRanges reduce
#' @importFrom IRanges extractList
#' @importFrom S4Vectors unstrsplit
CombinePeaks <- function(grlist) {
  # combine peaks and reduce, maintaining ident information
  gr.combined <- do.call(c, grlist)
  gr <- reduce(x = gr.combined, with.revmap = TRUE)
  ids_char <- as.character(x = gr.combined$ident)
  ids_list <- extractList(x = ids_char, i = gr$revmap)
  ids_list <- unique(x = ids_list)
  gr$peak_called_in <- unstrsplit(ids_list, sep = ",")
  gr$revmap <- NULL
  return(gr)
}

#' @param object A [SeuratObject::Seurat] object, [ChromatinAssay5-class]
#' object, [Fragment2-class] object, or the path to fragment file/s.
#' @param assay Name of assay to use.
#' @param group.by Grouping variable to use. If set, peaks will be called
#' independently on each group of cells. If multiple fragments are present in
#' the object,  peaks will be called separately for each fragment file and for
#' each group of cells. Note that to call peaks using a subset of cells, we
#' write the cell barcodes into `.txt` file/s that are stored in the temp
#' directory ([base::tempdir()]) by default and removed upon completion (if
#' `cleanup=TRUE`). If `NULL`, peaks are called using all cells. Peaks are
#' not called for a group of cells with fewer than 5 cells present in a
#' fragment file; such groups are skipped with a warning, and an error is
#' raised only if no peaks are called for any group.
#' @param idents List of identities to include if grouping cells (only valid if
#' also setting the `group.by` parameter). If `NULL`, peaks will be called
#' for all cell identities.
#' @param macs3.path Path to MACS3 program. If `NULL`, try to find MACS3
#' automatically.
#' @param mode MACS function to call, choose between `callpeak` or `hmmratac`.
#' Default is `callpeak`. If using `hmmratac` mode, runtime may be longer than
#' `callpeak` and additional arguments may be needed. See MACS HMMRATAC
#' documentation for more details:
#' https://deepwiki.com/macs3-project/MACS/3.2-atac-seq-analysis-with-hmmratac
#' @param combine.peaks Controls whether peak calls from different groups of
#' cells are combined using [GenomicRanges::reduce()] when calling peaks for
#' different groups of cells (`group.by` parameter). If `FALSE`, a list of
#' [GenomicRanges::GRanges] objects will be returned, with one element per
#' group of cells and fragment file, and the group stored in the `ident`
#' metadata column. Note that metadata fields
#' such as the p-value, q-value, and fold-change information for each peak will
#' be lost if combining peaks.
#' @param broad Call broad peaks (`--broad` parameter for MACS). Not
#' supported with `mode = "hmmratac"`.
#' @param outdir Path for output files.
#' @param cells Vector of cell barcodes to call peaks on. If `NULL`, use all
#' cells present in the fragment files, unless `group.by` or `idents` is set.
#' @param genome MACS3 built-in effective genome size. Default is `hs` (Human,
#' GRCh38). Genome sizes for `mm` (Mice, GRCm38), `ce` (C. elegans, WBcel235),
#' and `dm` (Drosophila M., dm6) are also available.
#' @param gsize Manually set effective genome size parameter. If specified,
#' overrides MACS3 built-in genome sizes.
#' @param seqlengths Chromosome lengths used to clip peaks that extend beyond
#' chromosome boundaries (which can occur due to read extension during peak
#' calling). Can be a named numeric vector of chromosome lengths, or any object
#' with a `seqlengths` method such as a `BSgenome` object or a
#' [Seqinfo::Seqinfo] object (for example the `BSgenome` for the genome used,
#' or `seqlengths(genome)`). Peaks ending past a chromosome boundary are clipped
#' to the boundary and peaks starting beyond it are removed. Sequence names must
#' match those of the called peaks (e.g. `chr1` vs `1`). If `NULL` (default), no
#' clipping is performed.
#' @param additional.args Additional arguments passed to MACS. This should be a
#' single character string. Fragments are counted once (`--max-count 1`),
#' ignoring the PCR duplicate count; pass `"--max-count 0"` to weight
#' fragments by that count.
#' @param name Name for output MACS files. This will also be placed in the
#' `name` field in the GRanges output.
#' @param cleanup Remove MACS output files.
#' @param verbose Display messages.
#' @param ... Arguments passed to other methods.
#'
#' @method CallPeaks Seurat
#' @rdname CallPeaks
#'
#' @concept quantification
#'
#' @importFrom SeuratObject DefaultAssay Project
#' @importFrom GenomicRanges reduce
#'
#' @export
CallPeaks.Seurat <- function(
  object,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  cells = NULL,
  macs3.path = NULL,
  mode = "callpeak",
  broad = FALSE,
  genome = "hs",
  gsize = NULL,
  seqlengths = NULL,
  outdir = tempdir(),
  combine.peaks = TRUE,
  additional.args = NULL,
  name = Project(object),
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  if (!dir.exists(paths = outdir)) {
    stop("Requested output directory does not exist")
  }
  macs3_modecheck(mode = mode, broad = broad)
  macs3.path <- macs3_pathcheck(macs3.path = macs3.path)

  # pass only the assay to parallel workers, not the whole object
  assay <- assay %||% DefaultAssay(object = object)
  assay.obj <- object[[assay]]

  # check group.by & idents
  if (is.null(x = group.by) && !is.null(x = idents)) {
    stop("Set group.by parameter if calling peaks per ident")
  }

  if (!is.null(x = group.by)) {
    # get cell barcodes and the group they belong to
    groups <- GetGroups(object = object, group.by = group.by, idents = idents)

    # filter to list of cells
    if (!is.null(x = cells)) {
      groups <- groups[names(x = groups) %in% cells]
    }

    groups <- groups[!is.na(x = groups)]

    # iterate over cell groups and combine outputs
    unique_groups <- unique(x = groups)

    # sanitise as in CallPeaks.default and make unique, so that groups such as
    # "CD4 T" and "CD4_T" do not write to the same files
    file_names <- gsub(pattern = " ", replacement = "_", x = unique_groups)
    file_names <- gsub(
      pattern = .Platform$file.sep, replacement = "_", x = file_names
    )
    file_names <- make.unique(names = file_names, sep = "_")
    # CallPeaks.ChromatinAssay5 appends the fragment file index to the name,
    # so "1" (file 11) and "11" (file 1) would still collide: in that case add
    # a separator before the index
    n.frag <- length(x = Fragments(object = assay.obj))
    frag.names <- outer(
      X = file_names, Y = seq_len(length.out = n.frag), FUN = paste0
    )
    if (anyDuplicated(x = as.vector(x = frag.names)) > 0) {
      file_names <- paste0(file_names, "_")
    }

    # check parallelization
    if (length(x = unique_groups) > 1) {
      # check n workers for parallelization
      if (future::nbrOfWorkers() > 1) {
        mylapply <- future_lapply
      } else {
        mylapply <- ifelse(
          test = verbose,
          yes = pbapply::pblapply,
          no = lapply
        )
      }
    } else {
      mylapply <- lapply
    }

    pk.all <- mylapply(
      X = seq_along(along.with = unique_groups),
      FUN = CallPeaksGroup,
      idents = unique_groups,
      file.names = file_names,
      groups = groups,
      assay.obj = assay.obj,
      macs3.path = macs3.path,
      combine.peaks = combine.peaks,
      mode = mode,
      outdir = outdir,
      broad = broad,
      genome = genome,
      gsize = gsize,
      seqlengths = seqlengths,
      additional.args = additional.args,
      cleanup = cleanup
    )
    pk.all <- Filter(f = Negate(f = is.null), x = pk.all)
    if (length(x = pk.all) == 0) {
      stop("No peaks were called for any group of cells")
    }
    if (combine.peaks == TRUE) {
      peakcalls <- CombinePeaks(grlist = pk.all)
    } else {
      peakcalls <- unlist(
        x = lapply(X = pk.all, FUN = function(x) {
          if (is(object = x, class2 = "GRanges")) list(x) else x
        }),
        recursive = FALSE
      )
    }
  } else {
    peakcalls <- CallPeaks(
      object = assay.obj,
      cells = cells,
      macs3.path = macs3.path,
      combine.peaks = combine.peaks,
      mode = mode,
      outdir = outdir,
      broad = broad,
      genome = genome,
      gsize = gsize,
      seqlengths = seqlengths,
      additional.args = additional.args,
      name = name,
      cleanup = cleanup,
      verbose = verbose
    )
    if (!is.null(x = cells) && length(x = peakcalls) == 0) {
      stop("No peaks were called for the requested cells")
    }
  }
  return(peakcalls)
}

#' @method CallPeaks ChromatinAssay5
#' @rdname CallPeaks
#' @concept quantification
#' @importFrom GenomicRanges GRanges
#' @export
CallPeaks.ChromatinAssay5 <- function(
  object,
  macs3.path = NULL,
  combine.peaks = TRUE,
  mode = "callpeak",
  outdir = tempdir(),
  broad = FALSE,
  cells = NULL,
  genome = "hs",
  gsize = NULL,
  seqlengths = NULL,
  additional.args = NULL,
  name = "macs3",
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  macs3_modecheck(mode = mode, broad = broad)
  macs3.path <- macs3_pathcheck(macs3.path = macs3.path)
  frags <- Fragments(object = object)

  if (is.null(x = cells)) {
    # cells not set, one combined MACS3 call with all fragment files
    allfragpaths <- unlist(
      x = lapply(X = frags, FUN = GetFragmentData, slot = "file.path")
    )
    peakcalls <- CallPeaks(
      object = allfragpaths,
      macs3.path = macs3.path,
      mode = mode,
      outdir = outdir,
      broad = broad,
      genome = genome,
      gsize = gsize,
      seqlengths = seqlengths,
      additional.args = additional.args,
      name = name,
      cleanup = cleanup,
      verbose = verbose
    )
  } else {
    # call out to the Fragment2 method on each fragment file
    pk.all <- list()
    for (i in seq_along(along.with = frags)) {
      gr <- CallPeaks(
        object = frags[[i]],
        cells = cells,
        macs3.path = macs3.path,
        mode = mode,
        outdir = outdir,
        broad = broad,
        genome = genome,
        gsize = gsize,
        seqlengths = seqlengths,
        additional.args = additional.args,
        name = paste0(name, as.character(x = i)),
        cleanup = cleanup,
        verbose = verbose
      )
      if (length(x = gr) == 0) {
        next
      }
      gr$ident <- i
      pk.all[[length(x = pk.all) + 1]] <- gr
    }
    if (length(x = pk.all) == 0) {
      # cells were supplied (for example one group of cells when using
      # group.by), and none of the fragment files yielded peaks for them.
      # Return an empty result so that the caller can skip this set of cells
      # rather than aborting the whole run.
      warning(
        "No peaks were called for the requested cells in any of the ",
        "fragment files (name: ", name, ")",
        call. = FALSE
      )
      return(GRanges())
    }

    # combine output
    if (length(x = pk.all) > 1) {
      if (combine.peaks == TRUE) {
        peakcalls <- CombinePeaks(grlist = pk.all)
      } else {
        peakcalls <- pk.all
      }
    } else {
      peakcalls <- pk.all[[1]]
      peakcalls$ident <- NULL
    }
  }
  return(peakcalls)
}

#' @method CallPeaks Fragment2
#' @rdname CallPeaks
#' @concept quantification
#' @importFrom GenomicRanges GRanges
#' @export
CallPeaks.Fragment2 <- function(
  object,
  macs3.path = NULL,
  mode = "callpeak",
  outdir = tempdir(),
  broad = FALSE,
  cells = NULL,
  genome = "hs",
  gsize = NULL,
  seqlengths = NULL,
  additional.args = NULL,
  name = "macs3",
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  macs3_modecheck(mode = mode, broad = broad)
  macs3.path <- macs3_pathcheck(macs3.path = macs3.path)

  fpath <- GetFragmentData(object = object, slot = "file.path")

  # write cell barcodes file
  if (!is.null(x = cells)) {
    cell_barcodes <- GetFragmentData(object = object, slot = "cells")
    if (is.null(x = cell_barcodes)) {
      # no cell map stored: cell names are the barcodes in the file
      cell_barcodes <- unique(x = as.character(x = cells))
    } else {
      cell_barcodes <- unname(
        obj = cell_barcodes[names(x = cell_barcodes) %in% cells]
      )
    }
    if (length(x = cell_barcodes) < 5) {
      warning("Insufficient cells present in fragment file: ", fpath)
      gr <- GRanges()
      return(gr)
    }
    # sanitise the name in the same way as CallPeaks.default does for the
    # MACS output files, so that group labels containing spaces or path
    # separators give a valid file name. The output directory is left as is.
    bc.name <- gsub(pattern = " ", replacement = "_", x = name)
    bc.name <- gsub(
      pattern = .Platform$file.sep, replacement = "_", x = bc.name
    )
    barcodes <- file.path(outdir, paste0(bc.name, "_barcodes.txt"))
    if (cleanup) {
      # remove the barcode file even if peak calling fails
      on.exit(expr = unlink(x = barcodes), add = TRUE)
    }
    writeLines(text = cell_barcodes, con = barcodes)
  } else {
    barcodes <- NULL
  }

  gr <- CallPeaks(
    object = fpath,
    macs3.path = macs3.path,
    mode = mode,
    outdir = outdir,
    broad = broad,
    barcodes = barcodes,
    genome = genome,
    gsize = gsize,
    seqlengths = seqlengths,
    additional.args = additional.args,
    name = name,
    cleanup = cleanup,
    verbose = verbose
  )

  return(gr)
}

#' @param barcodes Path to cell barcodes (`--barcodes` parameter for MACS).
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom utils read.table tail
#' @method CallPeaks default
#' @rdname CallPeaks
#' @concept quantification
#' @export
CallPeaks.default <- function(
  object,
  macs3.path = NULL,
  mode = "callpeak",
  outdir = tempdir(),
  broad = FALSE,
  barcodes = NULL,
  genome = "hs",
  gsize = NULL,
  seqlengths = NULL,
  additional.args = NULL,
  name = "macs3",
  cleanup = TRUE,
  verbose = TRUE,
  ...
) {
  if (!dir.exists(paths = outdir)) {
    stop("Requested output directory does not exist")
  }
  macs3_modecheck(mode = mode, broad = broad)
  macs3.path <- macs3_pathcheck(macs3.path = macs3.path)

  if (length(x = object) == 0 || any(nchar(x = object) == 0)) {
    stop("Empty path given for fragment file")
  }

  name <- gsub(pattern = " ", replacement = "_", x = name)
  name <- gsub(pattern = .Platform$file.sep, replacement = "_", x = name)

  if (mode == "hmmratac" && verbose) {
    message(
      "`hmmratac` mode selected. This will run slower than `callpeak` mode."
    )
  }

  # MACS output file to read, and output files to remove
  narrow.cols <- c(
    "chr", "start", "end", "name",
    "score", "strand", "fold_change",
    "neg_log10pvalue_summit", "neg_log10qvalue_summit",
    "relative_summit_position"
  )
  if (mode == "hmmratac") {
    peak.suffix <- "_accessible_regions.narrowPeak"
    col.names <- narrow.cols
    files.to.remove <- c(peak.suffix, "_model.json", "_cutoff_analysis.tsv")
  } else if (broad) {
    peak.suffix <- "_peaks.broadPeak"
    col.names <- narrow.cols[1:9]
    files.to.remove <- c(peak.suffix, "_peaks.xls", "_peaks.gappedPeak")
  } else {
    peak.suffix <- "_peaks.narrowPeak"
    col.names <- narrow.cols
    files.to.remove <- c(peak.suffix, "_peaks.xls", "_summits.bed")
  }
  files.to.remove <- file.path(outdir, paste0(name, files.to.remove))
  if (cleanup) {
    # also removes the files if macs3 or reading fails
    on.exit(expr = unlink(x = files.to.remove), add = TRUE)
  }

  cmd <- macs3_command(
    macs3.path = macs3.path,
    mode = mode,
    object = object,
    broad = broad,
    barcodes = barcodes,
    genome = genome,
    gsize = gsize,
    name = name,
    outdir = outdir,
    additional.args = additional.args
  )

  # call macs3. Capture stderr rather than discarding it, so that the reason
  # for a failure can be reported even when verbose = FALSE
  err.file <- tempfile(pattern = "macs3_stderr_")
  on.exit(expr = unlink(x = err.file), add = TRUE)
  exit_code <- system(
    command = paste0(cmd, " 2> ", shQuote(err.file)),
    wait = TRUE,
    ignore.stdout = !verbose
  )
  macs.stderr <- if (file.exists(err.file)) {
    readLines(con = err.file, warn = FALSE)
  } else {
    character()
  }
  if (verbose && length(x = macs.stderr) > 0) {
    message(paste(macs.stderr, collapse = "\n"))
  }
  if (exit_code != 0) {
    stop(
      "macs3 returned a non-zero exit code (", exit_code, ")",
      if (length(x = macs.stderr) > 0) {
        paste0(":\n", paste(tail(x = macs.stderr, n = 20), collapse = "\n"))
      } else {
        ""
      }
    )
  }

  # an empty file gives a zero-row data.frame as col.names is supplied
  df <- read.table(
    file = file.path(outdir, paste0(name, peak.suffix)),
    col.names = col.names
  )
  if (nrow(x = df) == 0) {
    warning("No peaks were called by macs3 (name: ", name, ")", call. = FALSE)
  }

  gr <- makeGRangesFromDataFrame(
    df = df, keep.extra.columns = TRUE, starts.in.df.are.0based = TRUE
  )

  # clip peaks that extend beyond chromosome boundaries
  if (!is.null(x = seqlengths) && length(x = gr) > 0) {
    gr <- ClipPeaks(gr = gr, seqlengths = seqlengths, verbose = verbose)
  }

  return(gr)
}

### Not exported ###

# Call peaks for one group of cells (element i of idents) in CallPeaks.Seurat.
# Not a closure, so parallel workers are not sent the Seurat object.
# Returns NULL if no peaks were called.
CallPeaksGroup <- function(i, idents, file.names, groups, assay.obj, ...) {
  gr <- CallPeaks(
    object = assay.obj,
    cells = names(x = groups[groups == idents[[i]]]),
    name = file.names[[i]],
    verbose = FALSE,
    ...
  )
  if (length(x = gr) == 0) {
    return(NULL)
  }
  if (is(object = gr, class2 = "GRanges")) {
    gr$ident <- idents[[i]]
  } else {
    # one GRanges per fragment file when combine.peaks = FALSE
    gr <- lapply(X = gr, FUN = function(g) {
      g$ident <- idents[[i]]
      return(g)
    })
  }
  return(gr)
}

# Build the macs3 shell command used by CallPeaks.default. Paths are quoted
# for the shell; additional.args is appended unquoted.
macs3_command <- function(
  macs3.path,
  mode,
  object,
  broad = FALSE,
  barcodes = NULL,
  genome = "hs",
  gsize = NULL,
  name = "macs3",
  outdir = tempdir(),
  additional.args = NULL
) {
  if (!is.null(x = gsize) && !is.na(x = gsize)) {
    if (is.na(x = suppressWarnings(expr = as.numeric(x = gsize)))) {
      stop("Requested non-numeric gsize value")
    }
    genome_string <- paste0(" --gsize ", gsize, " ")
  } else if (!is.null(x = genome) && genome %in% c("hs", "mm", "ce", "dm")) {
    genome_string <- paste0(" -g ", genome, " ")
  } else {
    stop(
      "Invalid genome size, choose between `hs` (human, GRCh38)",
      "`mm` (mice, GRCm38), `ce` (c elegans, WBcel235), ",
      "`dm` (drosophila m, dm6) for MACS3 built-in genome size,",
      " or manually set genome size with the gsize parameter"
    )
  }

  # broad setting
  broad_string <- ifelse(test = broad, yes = " --broad ", no = "")

  # add cell barcode
  barcode_string <- ifelse(test = !is.null(x = barcodes),
    yes = paste0(" --barcodes ", shQuote(string = barcodes)),
    no = ""
  )

  # object path
  object_paths <- paste(shQuote(string = object), collapse = " ")
  if (mode == "callpeak") {
    object_string <- paste0(" -t ", object_paths)
  } else if (mode == "hmmratac") {
    object_string <- paste0(" -i ", object_paths)
    genome_string <- " "
    broad_string <- " "
  }

  # macs3 command
  cmd <- paste0(
    shQuote(string = path.expand(path = macs3.path)), " ",
    mode,
    object_string,
    genome_string,
    broad_string,
    " -f FRAG ",
    # ignore the PCR duplicate count (column 5). Placed before
    # additional.args so that a user-supplied --max-count takes precedence
    " --max-count 1 ",
    barcode_string,
    " -n ", shQuote(string = as.character(x = name)),
    " --outdir ", shQuote(string = outdir),
    " ",
    paste(additional.args, collapse = " ")
  )
  if (length(x = cmd) != 1) {
    stop("Failed to construct a single macs3 command")
  }
  return(cmd)
}

# Clip peaks that extend beyond chromosome boundaries
#
# Peaks whose end coordinate falls past the chromosome end are clipped to the
# boundary, and peaks starting beyond the chromosome end are removed.
#
# @param gr A GRanges object containing the peaks to clip
# @param seqlengths A named vector of chromosome lengths, or any object with a
# seqlengths method (e.g. a Seqinfo or BSgenome object)
# @param verbose Display messages
# @return Returns a GRanges object
#' @importFrom Seqinfo seqlengths seqlengths<- seqlevels
#' @importFrom GenomicRanges trim seqnames
#' @importFrom BiocGenerics start end width
ClipPeaks <- function(gr, seqlengths, verbose = TRUE) {
  if (!is.numeric(x = seqlengths)) {
    # extract a named length vector from a Seqinfo, BSgenome, etc.
    seqlengths <- Seqinfo::seqlengths(x = seqlengths)
  }
  lvls <- seqlevels(x = gr)
  if (length(x = intersect(x = lvls, y = names(x = seqlengths))) == 0) {
    warning(
      "None of the peak seqnames match the names in seqlengths; ",
      "no clipping applied. Check that the sequence naming style is ",
      "consistent (e.g. 'chr1' vs '1')."
    )
    return(gr)
  }
  # assign known lengths to matching seqlevels; unmatched levels remain NA and
  # are left untouched by trim()
  new.lengths <- unname(obj = seqlengths[lvls])
  names(x = new.lengths) <- lvls
  # assigning lengths while out-of-bound peaks are still present triggers a
  # validity warning suggesting trim(); we clip below, so suppress it here
  suppressWarnings(expr = seqlengths(x = gr) <- new.lengths)
  chrom.len <- seqlengths(x = gr)[as.character(x = seqnames(x = gr))]
  # remove peaks that start beyond the chromosome end entirely
  keep <- is.na(x = chrom.len) | (start(x = gr) <= chrom.len)
  n.removed <- sum(!keep)
  gr <- gr[keep]
  # clip peaks whose end extends past the chromosome boundary
  chrom.len <- seqlengths(x = gr)[as.character(x = seqnames(x = gr))]
  n.clipped <- sum(end(x = gr) > chrom.len, na.rm = TRUE)
  gr <- trim(x = gr)
  if (verbose && (n.clipped > 0 || n.removed > 0)) {
    message(
      "Clipped ", n.clipped, " and removed ", n.removed,
      " peak(s) extending beyond chromosome boundaries"
    )
  }
  return(gr)
}
