library(GenomicRanges)
library(SeuratObject)

# data set up
fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
cells <- colnames(x = atac_small)
atac_small2 <- atac_small

# subset cells & write to file
bc <- colnames(x = atac_small)[1:50]
cells_path <- file.path(tempdir(), "test_barcodes.txt")
writeLines(text = bc, con = cells_path)

frags <- CreateFragmentObject(path = fpath, cells = cells, verbose = FALSE)
Fragments(atac_small) <- frags

# rename cells
atac_small <- RenameCells(atac_small, "test")

# make groups
seurat_clusters <- c(
  rep("cell1", 20), rep("cell2", 20),
  rep("cell3", 20), rep("cell4", 20),
  rep("cell5", 20)
)
atac_small <- AddMetaData(
  object = atac_small,
  metadata = seurat_clusters,
  col.name = "seurat_clusters"
)
Idents(atac_small) <- atac_small$seurat_clusters

# make 2nd object
fpath_headered <- system.file(
  "extdata", "fragments_header.tsv.gz", package = "Signac"
)
frags_headered <- CreateFragmentObject(
  path = fpath_headered,
  cells = cells,
  verbose = FALSE
)
Fragments(atac_small2) <- frags_headered
atac_small2 <- RenameCells(atac_small2, "test")

seurat_clusters <- c(
  rep("cell1", 20), rep("cell2", 20),
  rep("cell3", 20), rep("cell4", 20),
  rep("cell5", 20)
)
atac_small2 <- AddMetaData(
  object = atac_small2,
  metadata = seurat_clusters,
  col.name = "seurat_clusters"
)
Idents(atac_small2) <- atac_small2$seurat_clusters

# combine obj
combined <- merge(
  x = atac_small,
  y = atac_small2,
  add.cell.ids = c("obj1", "obj2")
)


# Default parameters
test_that("CallPeaks with default parameters works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  output_default_params <- GRanges(
    seqnames = Rle(rep("chr1", 9)),
    ranges = IRanges(
      start = c(1, 778358, 783949, 817070, 818778, 820528,
                821060, 821920, 827276),
      end = c(629038, 778965, 812265, 817508, 819129, 820854,
              821302, 822085, 827768)
    ),
    strand = Rle(rep("*", 9)),
    name = paste0("macs3_peak_", 1:9),
    score = c(44, 273, 22, 151, 16, 22,
              16, 15, 211),
    fold_change = c(3.87706, 14.44370, 1.95860, 10.73150,
                    1.63672, 2.45507, 1.62268, 1.60207,
                    13.45720),
    neg_log10pvalue_summit = c(7.38652, 33.21970, 3.65698, 18.65340,
                               1.67215, 2.81122, 1.63474, 1.58195,
                               24.85090),
    neg_log10qvalue_summit = c(4.40811, 27.30180, 2.24623, 15.17000,
                               1.64769, 2.24623, 1.61091, 1.55848,
                               21.16080),
    relative_summit_position = c(586203, 347, 27470, 273, 176, 155,
                                 121, 150, 259)
  )

  # Fragment path
  expect_equal(
    object = CallPeaks(object = fpath, verbose = FALSE),
    expected = output_default_params,
    tolerance = 0.5
  )
  # Fragment2 class
  expect_equal(
    object = CallPeaks(object = frags, verbose = FALSE),
    expected = output_default_params,
    tolerance = 0.5
  )
  # ChromatinAssay5 class
  expect_equal(
    object = CallPeaks(object = atac_small[["peaks"]], verbose = FALSE),
    expected = output_default_params,
    tolerance = 0.5
  )
  # Seurat class
  expect_equal(
    object = CallPeaks(object = atac_small, name = "macs3", verbose = FALSE),
    expected = output_default_params,
    tolerance = 0.5
  )
})

test_that("CallPeaks with cell barcodes works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  output_cells <- GRanges(
    seqnames = Rle(rep("chr1", 10)),
    ranges = IRanges(
      start = c(1, 778310, 783911, 817266, 818778, 820528,
                821060, 821920, 826723, 827081),
      end = c(629068, 778949, 815684, 817418, 819129, 820684,
              821302, 822085, 826961, 827768)
    ),
    strand = Rle(rep("*", 10)),
    name = paste0("macs31_peak_", 1:10),
    score = c(27, 193, 23, 23, 23, 23,
              23, 23, 13, 156),
    fold_change = c(2.93600, 12.96620, 1.93668, 2.78734,
                    1.85823, 1.85823, 1.85823, 1.83960,
                    1.49491, 11.30390),
    neg_log10pvalue_summit = c(5.76998, 25.29540, 3.28146, 4.15548,
                               2.55807, 2.55807, 2.55807, 2.44522,
                               1.33995, 19.53180),
    neg_log10qvalue_summit = c(2.71361, 19.37750, 2.31855, 2.31855,
                               2.31855, 2.31855, 2.31855, 2.31855,
                               1.32603, 15.62250),
    relative_summit_position = c(586214, 280, 29224, 48, 176, 78,
                                 121, 101, 98, 454)
  )

  # CallPeaks.Default with barcode path
  expect_equal(
    object = CallPeaks(
      object = fpath,
      barcodes = cells_path,
      cleanup = TRUE,
      name = "macs31",
      verbose = FALSE
    ),
    expected = output_cells,
    tolerance = 0.5
  )
  # CallPeaks.Fragment2 with cells vector
  expect_equal(
    object = CallPeaks(
      object = frags,
      cells = names(x = frags@cells)[1:50],
      cleanup = TRUE,
      name = "macs31",
      verbose = FALSE
    ),
    expected = output_cells,
    tolerance = 0.5
  )
  # CallPeaks.ChromatinAssay5 with cells vector
  expect_equal(
    object = CallPeaks(
      object = atac_small[["peaks"]],
      cells = Cells(x = atac_small[["peaks"]])[1:50],
      cleanup = TRUE,
      verbose = FALSE
    ),
    expected = output_cells,
    tolerance = 0.5
  )
  # CallPeaks.Seurat with cells vector
  expect_equal(
    object = CallPeaks(
      object = atac_small,
      cells = Cells(x = atac_small)[1:50],
      cleanup = TRUE,
      name = "macs3",
      verbose = FALSE
    ),
    expected = output_cells,
    tolerance = 0.5
  )
})

test_that("CallPeaks group.by works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  expect_equal(
    object = CallPeaks(object = atac_small, group.by = "seurat_clusters"),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 7)),
      ranges = IRanges(
        start = c(1, 777690, 778275, 783767, 823345, 826723,
                  827081),
        end = c(773712, 777881, 779099, 822796, 823502, 826961,
                827801)
      ),
      strand = Rle(rep("*", 7)),
      peak_called_in = c("cell2,cell3,cell5,cell1,cell4", "cell5",
                         "cell1,cell3,cell5,cell2,cell4",
                         "cell3,cell4,cell1,cell2,cell5",
                         "cell5", "cell3",
                         "cell2,cell4,cell1,cell5,cell3")
    ),
    tolerance = 0.5
  )
  expect_length(
    object = CallPeaks(
      object = atac_small,
      group.by = "seurat_clusters",
      combine.peaks = FALSE
    ),
    n = length(x = unique(x = atac_small$seurat_clusters))
  )
})

test_that("CallPeaks group.by & idents works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  expect_equal(
    object = CallPeaks(
      object = atac_small,
      group.by = "seurat_clusters",
      idents = "cell5"
    ),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 6)),
      ranges = IRanges(
        start = c(1, 777690, 778386, 817265, 823345, 827404),
        end = c(773624, 777881, 779099, 817508, 823502, 827607)
      ),
      strand = Rle(rep("*", 6)),
      peak_called_in = rep("cell5", 6)
    ),
    tolerance = 0.5
  )
  expect_equal(
    object = CallPeaks(
      object = atac_small,
      group.by = "seurat_clusters",
      idents = c("cell1", "cell5")
    ),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 6)),
      ranges = IRanges(
        start = c(1, 777690, 778275, 783797, 823345, 827294),
        end = c(773658, 777881, 779099, 822489, 823502, 827768)
      ),
      strand = Rle(rep("*", 6)),
      peak_called_in = c("cell5,cell1", "cell5",
                         "cell1,cell5", "cell1,cell5",
                         "cell5", "cell1,cell5")
    ),
    tolerance = 0.5
  )
  expect_length(
    object = CallPeaks(
      object = atac_small,
      group.by = "seurat_clusters",
      idents = c("cell1", "cell5"),
      combine.peaks = FALSE
    ),
    n = length(c("cell1", "cell5"))
  )
  expect_error(
    object = CallPeaks(object = atac_small, group.by = NULL, idents = "cell1")
  )
})

test_that("CallPeaks group.by & idents & cells works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  expect_equal(
    object = CallPeaks(
      object = atac_small,
      group.by = "seurat_clusters",
      idents = c("cell1", "cell3"),
      cells = Cells(atac_small)[1:50]
    ),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 5)),
      ranges = IRanges(
        start = c(1, 778275, 783746, 826723, 827294),
        end = c(773658, 778965, 822568, 826961, 827768)
      ),
      strand = Rle(rep("*", 5)),
      peak_called_in = c("cell3,cell1", "cell1,cell3",
                         "cell3,cell1", "cell3",
                         "cell1,cell3")
    ),
    tolerance = 0.5
  )
  expect_error(
    object = CallPeaks(
      object = atac_small,
      group.by = NULL,
      idents = c("cell1", "cell3"),
      cells = Cells(atac_small)[1:50]
    ),
  )
})

test_that("CallPeaks broad option works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  # broad option
  expect_equal(
    object = CallPeaks(object = atac_small, broad = TRUE, name = "macs3"),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 7)),
      ranges = IRanges(
        start = c(778358, 783920, 817070, 818778, 820528, 821920,
                  826703),
        end = c(778965, 812344, 817508, 819129, 821302, 822085,
                827801)
      ),
      strand = Rle(rep("*", 7)),
      name = paste0("macs3_peak_", 1:7),
      score = c(136, 21, 41, 16, 16, 15,
                41),
      fold_change = c(8.57597, 1.00173, 4.01305, 1.63672,
                      1.63504, 1.59687, 3.78735),
      neg_log10pvalue_summit = c(16.82390, 4.38498, 5.69187, 1.67215,
                                 1.66220, 1.56901, 5.27843),
      neg_log10qvalue_summit = c(13.64810, 2.13320, 4.13626, 1.64769,
                                 1.63516, 1.54557, 4.12980)
    ),
    tolerance = 0.5
  )
})

test_that("CallPeaks multiple fragments works", {
  # Check if macs3 is available in the system PATH
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )

  # CallPeaks.Seurat with multiple fragments
  expect_equal(
    object = CallPeaks(object = combined, name = "macs3", verbose = FALSE),
    expected = GRanges(
      seqnames = Rle(rep("chr1", 11)),
      ranges = IRanges(
        start = c(1, 186132, 591181, 778358, 783966, 817070,
                  818778, 820528, 821060, 821920, 827276),
        end = c(185824, 581231, 629004, 778965, 812069, 817508,
                819129, 820854, 821302, 822085, 827768)
      ),
      strand = Rle(rep("*", 11)),
      name = paste0("macs3_peak_", 1:11),
      score = c(29, 29, 29, 581, 22, 312,
                19, 22, 18, 17, 435),
      fold_change = c(2.93790, 2.93790, 2.93790, 18.36210,
                      2.87831, 17.57120, 2.07768, 3.46280,
                      2.04770, 2.00432, 19.77290),
      neg_log10pvalue_summit = c(5.80978, 5.80978, 5.80978, 64.03190,
                                 4.91356, 34.71430, 1.97919, 4.00245,
                                 1.92530, 1.84944, 47.19540),
      neg_log10qvalue_summit = c(2.98702, 2.98702, 2.98702, 58.11400,
                                 2.25785, 31.28020, 1.91277, 2.25785,
                                 1.86020, 1.78451, 43.50530),
      relative_summit_position = c(77188, 4797, 14512, 347, 27453, 273,
                                   176, 155, 121, 150, 259)
    ),
    tolerance = 0.5
  )
  # output types & length
  groupby_combined <- CallPeaks(
    object = combined,
    combine.peaks = TRUE,
    group.by = "seurat_clusters"
  )
  groupby_separate <- CallPeaks(
    object = combined,
    combine.peaks = FALSE,
    group.by = "seurat_clusters"
  )

  expect_s4_class(groupby_combined, "GRanges")
  expect_type(groupby_separate, "list")
  # one GRanges per group and fragment file
  expect_length(
    object = groupby_separate,
    n = 10
  )
  expect_true(all(vapply(
    X = groupby_separate, FUN = is, FUN.VALUE = logical(1), class2 = "GRanges"
  )))

  expect_length(
    object = CallPeaks(
      object = combined,
      combine.peaks = FALSE,
      group.by = "seurat_clusters",
      idents = c("cell1", "cell2")
    ),
    n = 4
  )
})

test_that("CallPeaks group.by skips groups with too few cells", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  obj <- atac_small
  # one group of 3 cells, which is too small for peak calling, and a large
  # group whose label contains a path separator
  small.group <- c(rep("tiny", 3), rep("big/group", ncol(x = obj) - 3))
  obj <- AddMetaData(object = obj, metadata = small.group, col.name = "grp")
  expect_warning(
    peaks <- CallPeaks(
      object = obj,
      group.by = "grp",
      combine.peaks = FALSE,
      verbose = FALSE
    ),
    regexp = "Insufficient cells"
  )
  expect_length(object = peaks, n = 1)
  expect_gt(length(x = peaks[[1]]), 0)
  expect_true(all(peaks[[1]]$ident == "big/group"))

  # combined output also works
  peaks.combined <- suppressWarnings(CallPeaks(
    object = obj, group.by = "grp", verbose = FALSE
  ))
  expect_s4_class(object = peaks.combined, class = "GRanges")
  expect_gt(length(x = peaks.combined), 0)

  # still an error when no group yields peaks
  obj$grp2 <- rep(x = paste0("g", 1:34), length.out = ncol(x = obj))
  expect_error(
    suppressWarnings(CallPeaks(
      object = obj, group.by = "grp2", idents = c("g1", "g2"), verbose = FALSE
    )),
    regexp = "No peaks were called for any group of cells"
  )
})

test_that("CallPeaks on an assay returns empty GRanges for too few cells", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  warns <- character()
  gr <- withCallingHandlers(
    expr = CallPeaks(
      object = atac_small[["peaks"]],
      cells = colnames(x = atac_small)[1:3],
      verbose = FALSE
    ),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl(pattern = "Insufficient cells", x = warns)))
  expect_true(any(grepl(pattern = "No peaks were called", x = warns)))
  expect_s4_class(object = gr, class = "GRanges")
  expect_length(object = gr, n = 0)
  # a Seurat-level call for a single set of cells still errors
  expect_error(
    suppressWarnings(CallPeaks(
      object = atac_small, cells = colnames(x = atac_small)[1:3],
      verbose = FALSE
    )),
    regexp = "No peaks were called for the requested cells"
  )
})

test_that("CallPeaks sanitises the barcode file name", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  # the output directory contains a space, which must be left unchanged
  outdir <- file.path(tempdir(), "callpeaks sanitise")
  dir.create(path = outdir, showWarnings = FALSE)
  on.exit(expr = unlink(x = outdir, recursive = TRUE), add = TRUE)
  gr <- CallPeaks(
    object = Fragments(atac_small)[[1]],
    cells = colnames(x = atac_small)[1:50],
    name = "a/b c",
    outdir = outdir,
    cleanup = FALSE,
    verbose = FALSE
  )
  expect_gt(length(x = gr), 0)
  expect_true(file.exists(file.path(outdir, "a_b_c_barcodes.txt")))
  expect_true(file.exists(file.path(outdir, "a_b_c_peaks.narrowPeak")))

  # a name containing a quote is passed safely to the shell, and cleanup
  # removes the barcode file
  gr.quote <- CallPeaks(
    object = Fragments(atac_small)[[1]],
    cells = colnames(x = atac_small)[1:50],
    name = "CD4' T",
    outdir = outdir,
    cleanup = TRUE,
    verbose = FALSE
  )
  expect_equal(object = length(x = gr.quote), expected = length(x = gr))
  expect_false(file.exists(file.path(outdir, "CD4'_T_barcodes.txt")))
  expect_false(file.exists(file.path(outdir, "CD4'_T_peaks.narrowPeak")))
})

test_that("CallPeaks group.by skips small groups split across fragment files", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  obj <- combined
  # "small" has 3 cells in each of the two fragment files, so neither file has
  # enough cells; "mixed" has 3 cells in the first file and 47 in the second
  grp <- rep(x = "rest", times = ncol(x = obj))
  grp[c(1:3, 101:103)] <- "small"
  grp[c(4:6, 104:150)] <- "mixed"
  obj$grp <- grp
  peaks <- suppressWarnings(CallPeaks(
    object = obj, group.by = "grp", combine.peaks = FALSE, verbose = FALSE
  ))
  # "rest" has peaks in both fragment files, "mixed" only in the second
  expect_length(object = peaks, n = 3)
  expect_true(all(vapply(
    X = peaks, FUN = is, FUN.VALUE = logical(1), class2 = "GRanges"
  )))
  idents <- vapply(
    X = peaks, FUN = function(x) unique(x = x$ident), FUN.VALUE = character(1)
  )
  expect_equal(object = sort(x = idents), expected = c("mixed", "rest", "rest"))
})

test_that("CallPeaks group.by ignores cells with an NA group", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  obj <- atac_small
  grp <- rep(x = "a", times = ncol(x = obj))
  grp[seq_len(length.out = ncol(x = obj) / 2)] <- NA
  obj$grp <- grp
  expect_no_warning(
    peaks <- CallPeaks(
      object = obj, group.by = "grp", combine.peaks = FALSE, verbose = FALSE
    )
  )
  expect_length(object = peaks, n = 1)
  expect_equal(object = unique(x = peaks[[1]]$ident), expected = "a")
})

test_that("CallPeaks counts each unique fragment once", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  # 200 fragments whose duplicate counts (column 5) sum to 394
  frag.lines <- read.table(file = fpath, sep = "\t", comment.char = "#")
  expect_equal(nrow(x = frag.lines), 200)
  expect_equal(sum(frag.lines[[5]]), 394)
  macs.total <- function(...) {
    outdir <- tempfile(pattern = "callpeaks")
    dir.create(path = outdir)
    on.exit(expr = unlink(x = outdir, recursive = TRUE))
    CallPeaks(
      object = fpath, outdir = outdir, cleanup = FALSE, name = "mc",
      verbose = FALSE, ...
    )
    xls <- readLines(con = file.path(outdir, "mc_peaks.xls"))
    total <- grep(
      pattern = "total fragments in treatment", x = xls, value = TRUE
    )
    as.numeric(x = sub(pattern = ".*: *", replacement = "", x = total))
  }
  expect_equal(object = macs.total(), expected = 200)
  # a user-supplied --max-count takes precedence
  expect_equal(
    object = macs.total(additional.args = "--max-count 0"), expected = 394
  )
})

test_that("macs3 command quotes paths and passes all fragment files", {
  files <- c("/data/frag one.tsv.gz", "/data/frag two.tsv.gz")
  macs <- "/opt/my tools/macs3"
  for (mode in c("callpeak", "hmmratac")) {
    cmd <- macs3_command(
      macs3.path = macs,
      mode = mode,
      object = files,
      barcodes = "/data/my barcodes.txt",
      name = "test",
      outdir = "/data/out dir",
      additional.args = c("-q 0.01", "--min-length 100")
    )
    expect_length(object = cmd, n = 1)
    expect_true(startsWith(x = cmd, prefix = paste0(shQuote(macs), " ")))
    flag <- ifelse(test = mode == "callpeak", yes = " -t ", no = " -i ")
    expect_true(grepl(
      pattern = paste0(flag, paste(shQuote(files), collapse = " ")),
      x = cmd,
      fixed = TRUE
    ))
    expect_true(grepl(pattern = "-q 0.01 --min-length 100", x = cmd))
  }
})

# Fake macs3 executable that runs `body` (shell code, with $name and $outdir
# set from the -n and --outdir arguments). If version.log is set, each
# `macs3 --version` call appends a line to that file.
fake_macs3 <- function(dir, body, version.log = NULL, version = "3.1.0") {
  log.cmd <- if (is.null(x = version.log)) {
    ""
  } else {
    paste0("echo x >> ", shQuote(string = version.log), "; ")
  }
  macs <- file.path(dir, "macs3")
  writeLines(
    text = c(
      "#!/bin/sh",
      paste0(
        "if [ \"$1\" = \"--version\" ]; then ", log.cmd,
        "echo \"macs3 ", version, "\"; exit 0; fi"
      ),
      "prev=''",
      "for a in \"$@\"; do",
      "  case \"$prev\" in -n) name=\"$a\";; --outdir) outdir=\"$a\";; esac",
      "  prev=\"$a\"",
      "done",
      body
    ),
    con = macs
  )
  Sys.chmod(paths = macs, mode = "0755")
  return(macs)
}

test_that("CallPeaks hmmratac runs one command on all fragment files", {
  skip_on_os(os = "windows")
  # a path containing a space must be quoted
  bindir <- file.path(tempfile(pattern = "fake"), "macs3 bin")
  dir.create(path = bindir, recursive = TRUE)
  on.exit(expr = unlink(x = dirname(path = bindir), recursive = TRUE))
  args.file <- file.path(bindir, "args.txt")
  macs <- fake_macs3(
    dir = bindir,
    body = c(
      paste0("printf '%s\\n' \"$@\" > ", shQuote(args.file)),
      paste0(
        "printf 'chr1\\t100\\t200\\tp1\\t10\\t.\\t2\\t3\\t4\\t50\\n' > ",
        "\"$outdir/${name}_accessible_regions.narrowPeak\""
      )
    )
  )
  outdir <- file.path(dirname(path = bindir), "out")
  dir.create(path = outdir)
  gr <- CallPeaks(
    object = c(fpath, fpath_headered),
    macs3.path = macs,
    mode = "hmmratac",
    outdir = outdir,
    verbose = FALSE
  )
  expect_length(object = gr, n = 1)
  args <- readLines(con = args.file)
  expect_equal(object = args[1:4], expected = c(
    "hmmratac", "-i", fpath, fpath_headered
  ))
})

test_that("macs3 command expands a leading tilde in the macs3 path", {
  cmd <- macs3_command(
    macs3.path = "~/bin/macs3",
    mode = "callpeak",
    object = "/data/frags.tsv.gz",
    name = "test",
    outdir = "/data/out"
  )
  expect_false(grepl(pattern = "~", x = cmd, fixed = TRUE))
  expect_true(startsWith(
    x = cmd,
    prefix = shQuote(string = path.expand(path = "~/bin/macs3"))
  ))
})

test_that("CallPeaks rejects hmmratac with broad before the macs3 check", {
  # macs3.path does not exist, so reaching the path check gives another error
  for (object in list(fpath, atac_small, atac_small[["peaks"]], frags)) {
    expect_error(
      object = CallPeaks(
        object = object,
        macs3.path = "/nonexistent/macs3",
        mode = "hmmratac",
        broad = TRUE,
        cells = cells,
        verbose = FALSE
      ),
      regexp = "broad = TRUE is not supported"
    )
  }
  expect_error(
    object = CallPeaks(
      object = atac_small,
      macs3.path = "/nonexistent/macs3",
      mode = "notamode",
      verbose = FALSE
    ),
    regexp = "Invalid macs3 command"
  )
})

test_that("CallPeaks returns empty GRanges when macs3 calls no peaks", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "fakemacs")
  dir.create(path = file.path(dir, "out"), recursive = TRUE)
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  # macs3 writes empty files when no peaks are called
  macs <- fake_macs3(
    dir = dir,
    body = c(
      ": > \"$outdir/${name}_peaks.narrowPeak\"",
      ": > \"$outdir/${name}_peaks.xls\"",
      ": > \"$outdir/${name}_summits.bed\""
    )
  )
  outdir <- file.path(dir, "out")
  # expect only the no-peaks warning, not a ClipPeaks seqlengths warning
  warns <- character()
  gr <- withCallingHandlers(
    expr = CallPeaks(
      object = fpath,
      macs3.path = macs,
      outdir = outdir,
      seqlengths = c(chr1 = 1e6),
      verbose = FALSE
    ),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(object = warns, n = 1)
  expect_match(object = warns, regexp = "No peaks were called by macs3")
  expect_s4_class(object = gr, class = "GRanges")
  expect_length(object = gr, n = 0)
  expect_length(object = list.files(path = outdir), n = 0)
})

test_that("CallPeaks removes temporary files when macs3 fails", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "fakemacs")
  dir.create(path = file.path(dir, "out"), recursive = TRUE)
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  macs <- fake_macs3(
    dir = dir,
    body = c(
      ": > \"$outdir/${name}_peaks.xls\"",
      "echo 'macs3 failed' >&2",
      "exit 1"
    )
  )
  outdir <- file.path(dir, "out")
  # the barcode file and the partial macs3 output are removed
  expect_error(
    object = CallPeaks(
      object = frags,
      cells = names(x = frags@cells)[1:50],
      macs3.path = macs,
      outdir = outdir,
      verbose = FALSE
    ),
    regexp = "macs3 failed"
  )
  expect_length(object = list.files(path = outdir), n = 0)

  expect_error(
    object = CallPeaks(
      object = frags,
      cells = names(x = frags@cells)[1:50],
      macs3.path = macs,
      outdir = outdir,
      name = "keep",
      cleanup = FALSE,
      verbose = FALSE
    ),
    regexp = "macs3 failed"
  )
  expect_setequal(
    object = list.files(path = outdir),
    expected = c("keep_barcodes.txt", "keep_peaks.xls")
  )
})

test_that("CallPeaks does not remove a user-supplied barcode file", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "fakemacs")
  dir.create(path = file.path(dir, "out"), recursive = TRUE)
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  macs <- fake_macs3(
    dir = dir,
    body = ": > \"$outdir/${name}_peaks.narrowPeak\""
  )
  bc.file <- file.path(dir, "my_barcodes.txt")
  writeLines(text = bc, con = bc.file)
  expect_warning(
    gr <- CallPeaks(
      object = fpath,
      barcodes = bc.file,
      macs3.path = macs,
      outdir = file.path(dir, "out"),
      cleanup = TRUE,
      verbose = FALSE
    ),
    regexp = "No peaks were called by macs3"
  )
  expect_true(file.exists(bc.file))
})

test_that("CallPeaks checks the macs3 version once", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "fakemacs")
  dir.create(path = file.path(dir, "out"), recursive = TRUE)
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  version.log <- file.path(dir, "version.log")
  macs <- fake_macs3(
    dir = dir,
    body = paste0(
      "printf 'chr1\\t100\\t200\\tp1\\t10\\t.\\t2\\t3\\t4\\t50\\n' > ",
      "\"$outdir/${name}_accessible_regions.narrowPeak\""
    ),
    version.log = version.log
  )
  gr <- CallPeaks(
    object = atac_small,
    group.by = "seurat_clusters",
    macs3.path = macs,
    mode = "hmmratac",
    outdir = file.path(dir, "out"),
    verbose = FALSE
  )
  expect_s4_class(object = gr, class = "GRanges")
  expect_length(object = readLines(con = version.log), n = 1)
})

test_that("CallPeaks errors for macs3 older than the minimum version", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "oldmacs")
  dir.create(path = dir)
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  macs <- fake_macs3(dir = dir, body = "exit 0", version = "3.0.4")
  for (mode in c("callpeak", "hmmratac")) {
    expect_error(
      object = CallPeaks(
        object = fpath, macs3.path = macs, mode = mode, outdir = dir,
        verbose = FALSE
      ),
      regexp = "requires MACS3 >= 3.1.0 \\(found 3.0.4\\)"
    )
  }
})

test_that("CallPeaks on a Fragment2 without a cell map uses the cell names", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  frags.nocells <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_null(object = GetFragmentData(object = frags.nocells, slot = "cells"))
  use.cells <- names(x = frags@cells)[1:50]
  expect_no_warning(
    gr <- CallPeaks(
      object = frags.nocells,
      cells = use.cells,
      name = "macs31",
      verbose = FALSE
    )
  )
  expect_gt(length(x = gr), 0)
  expect_equal(
    object = gr,
    expected = CallPeaks(
      object = frags,
      cells = use.cells,
      name = "macs31",
      verbose = FALSE
    )
  )
})

test_that("CallPeaks keeps groups whose sanitised names collide separate", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  obj <- atac_small
  obj$grp <- c(rep("CD4 T", 50), rep("CD4_T", ncol(x = obj) - 50))
  outdir <- tempfile(pattern = "callpeaks")
  dir.create(path = outdir)
  on.exit(expr = unlink(x = outdir, recursive = TRUE))
  peaks <- CallPeaks(
    object = obj,
    group.by = "grp",
    combine.peaks = FALSE,
    outdir = outdir,
    cleanup = FALSE,
    verbose = FALSE
  )
  expect_length(object = peaks, n = 2)
  expect_equal(
    object = vapply(
      X = peaks, FUN = function(x) unique(x = x$ident), FUN.VALUE = character(1)
    ),
    expected = c("CD4 T", "CD4_T")
  )
  expect_length(
    object = list.files(path = outdir, pattern = "_barcodes\\.txt$"), n = 2
  )
  expect_length(
    object = list.files(path = outdir, pattern = "_peaks\\.narrowPeak$"), n = 2
  )
  expect_false(isTRUE(all.equal(
    target = granges(x = peaks[[1]]), current = granges(x = peaks[[2]])
  )))
})

test_that("CallPeaks group.by in parallel sends only the assay to workers", {
  skip_if(
    Sys.which("macs3") == "",
    message = "macs3 command line tool not found, skipping test-callpeaks"
  )
  skip_if_not(future::supportsMulticore())
  obj <- atac_small
  obj$grp <- c(rep("CD4 T", 50), rep("CD4_T", ncol(x = obj) - 50))
  sequential <- CallPeaks(
    object = obj, group.by = "grp", combine.peaks = FALSE, verbose = FALSE
  )
  # a large unused assay that would exceed future.globals.maxSize
  big <- matrix(
    data = 1, nrow = 20000, ncol = ncol(x = obj),
    dimnames = list(paste0("g", 1:20000), colnames(x = obj))
  )
  obj[["big"]] <- CreateAssayObject(counts = big)
  expect_gt(object = as.numeric(object.size(x = obj)), expected = 1e7)
  old.plan <- future::plan(strategy = "multicore", workers = 2)
  old.opts <- options(future.globals.maxSize = 5e6)
  on.exit(expr = {
    future::plan(old.plan)
    options(old.opts)
  })
  parallel <- CallPeaks(
    object = obj, group.by = "grp", combine.peaks = FALSE, verbose = FALSE
  )
  expect_equal(object = parallel, expected = sequential)
})

test_that("CallPeaks group names stay unique with the fragment file index", {
  skip_on_os(os = "windows")
  dir <- tempfile(pattern = "fakemacs")
  dir.create(path = file.path(dir, "out"), recursive = TRUE)
  dir.create(path = file.path(dir, "frags"))
  on.exit(expr = unlink(x = dir, recursive = TRUE))
  name.log <- file.path(dir, "names.log")
  macs <- fake_macs3(
    dir = dir,
    body = c(
      paste0("echo \"$name\" >> ", shQuote(string = name.log)),
      paste0(
        "printf 'chr1\\t100\\t200\\tp1\\t10\\t.\\t2\\t3\\t4\\t50\\n' > ",
        "\"$outdir/${name}_peaks.narrowPeak\""
      )
    )
  )
  # 11 fragment files: group "11" is in file 1 and group "1" is in file 11,
  # so pasting the file index onto the group name gives "111" for both
  obj <- atac_small
  cn <- colnames(x = obj)
  file.idx <- c(rep(1, 10), rep(11, 10), rep(2:10, length.out = 80))
  frag.list <- lapply(X = 1:11, FUN = function(k) {
    fp <- file.path(dir, "frags", paste0("f", k, ".tsv.gz"))
    file.copy(from = fpath, to = fp)
    file.copy(from = paste0(fpath, ".tbi"), to = paste0(fp, ".tbi"))
    use <- cn[file.idx == k]
    CreateFragmentObject(
      path = fp,
      cells = setNames(object = use, nm = use),
      validate.fragments = FALSE,
      verbose = FALSE
    )
  })
  Fragments(obj) <- NULL
  Fragments(obj) <- frag.list
  obj$grp <- c(rep("11", 10), rep("1", 10), rep("other", 80))
  peaks <- suppressWarnings(CallPeaks(
    object = obj,
    group.by = "grp",
    macs3.path = macs,
    outdir = file.path(dir, "out"),
    combine.peaks = FALSE,
    verbose = FALSE
  ))
  run.names <- readLines(con = name.log)
  expect_length(object = run.names, n = 11)
  expect_false(anyDuplicated(x = run.names) > 0)
  expect_true(all(c("11_1", "1_11") %in% run.names))
  expect_setequal(
    object = vapply(
      X = peaks, FUN = function(x) unique(x = x$ident), FUN.VALUE = character(1)
    ),
    expected = c("11", "1", "other")
  )
})
