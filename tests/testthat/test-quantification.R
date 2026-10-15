test_that("FeatureMatrix works on grange on diff seqnames", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(fpath)
  features <- suppressWarnings(c(
    granges(atac_small),
    GenomicRanges::GRanges(
      seqnames = "fake_chr",
      ranges = IRanges::IRanges(start = 1, end = 1000)
    )
  ))
  expect_warning(mat <- FeatureMatrix(
    object = fragments,
    features = features,
    verbose = FALSE,
    fragtk = FALSE
  ))
  expect_equal(dim(mat), c(100, 76))
  mat <- FeatureMatrix(
    object = fragments,
    features = features,
    keep_all_features = TRUE,
    fragtk = FALSE,
    verbose = FALSE
  )
  expect_equal(dim(mat), c(101, 76))
})

test_that("FeatureMatrix is invariant to process_n", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  names(x = cells) <- cells
  fragments <- CreateFragmentObject(
    path = fpath, cells = cells, validate.fragments = FALSE, verbose = FALSE
  )
  features <- granges(x = atac_small)[1:20]

  one.chunk <- FeatureMatrix(
    object = fragments, features = features, fragtk = FALSE,
    process_n = 10000, verbose = FALSE
  )
  many.chunks <- FeatureMatrix(
    object = fragments, features = features, fragtk = FALSE,
    process_n = 5, verbose = FALSE
  )
  expect_identical(dim(many.chunks), dim(one.chunk))
  expect_identical(rownames(many.chunks), rownames(one.chunk))
  expect_equal(as.matrix(many.chunks), as.matrix(one.chunk))

  # same, with keep_all_features
  keep.one <- FeatureMatrix(
    object = fragments, features = features, fragtk = FALSE,
    keep_all_features = TRUE, process_n = 10000, verbose = FALSE
  )
  keep.many <- FeatureMatrix(
    object = fragments, features = features, fragtk = FALSE,
    keep_all_features = TRUE, process_n = 5, verbose = FALSE
  )
  expect_identical(rownames(keep.many), as.character(x = features))
  expect_equal(sum(keep.many), sum(keep.one))
  expect_equal(as.matrix(keep.many), as.matrix(keep.one))
  # and no counts are lost relative to the default path
  expect_equal(sum(keep.many), sum(one.chunk))
})

test_that("FeatureMatrix returns a BPCells IterableMatrix when bpcells = TRUE", {
  skip_if_not_installed("BPCells")
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(fpath)
  features <- granges(atac_small)
  baseline <- FeatureMatrix(
    object = fragments,
    features = features,
    fragtk = FALSE,
    verbose = FALSE
  )
  persist.dir <- tempfile(pattern = "signac_bpcells_test_")
  bp <- FeatureMatrix(
    object = fragments,
    features = features,
    fragtk = FALSE,
    bpcells = TRUE,
    bpcells.dir = persist.dir,
    verbose = FALSE
  )
  expect_s4_class(bp, "IterableMatrix")
  expect_true(dir.exists(persist.dir))
  expect_equal(dim(bp), dim(baseline))
  expect_equal(rownames(bp), rownames(baseline))
  expect_equal(colnames(bp), colnames(baseline))
  # materialize and compare values
  bp.sparse <- as(bp, "dgCMatrix")
  expect_equal(
    as.matrix(bp.sparse[, colnames(baseline)]),
    as.matrix(baseline)
  )
})

test_that("FeatureMatrix dispatches through ChromatinAssay with bpcells = TRUE", {
  skip_if_not_installed("BPCells")
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small),
    tolerance = 0.5, verbose = FALSE
  )
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- frags
  persist.dir <- tempfile(pattern = "signac_bpcells_assay_")
  bp <- FeatureMatrix(
    object = obj,
    features = granges(atac_small),
    fragtk = FALSE,
    bpcells = TRUE,
    bpcells.dir = persist.dir,
    verbose = FALSE
  )
  expect_s4_class(bp, "IterableMatrix")
  expect_true(dir.exists(persist.dir))
  expect_equal(ncol(bp), ncol(atac_small))
})

test_that("GenomeBinMatrix returns IterableMatrix when bpcells = TRUE", {
  skip_if_not_installed("BPCells")
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small), verbose = FALSE
  )
  genome <- c(chr1 = 780007)
  persist.dir <- tempfile(pattern = "signac_bpcells_bin_")
  bp <- GenomeBinMatrix(
    fragments = fragments,
    genome = genome,
    binsize = 100000,
    bpcells = TRUE,
    bpcells.dir = persist.dir,
    verbose = FALSE
  )
  expect_s4_class(bp, "IterableMatrix")
  expect_true(dir.exists(persist.dir))
})

test_that("GeneActivity returns IterableMatrix when bpcells = TRUE", {
  skip_if_not_installed("BPCells")
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small),
    tolerance = 0.5, verbose = FALSE
  )
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- frags
  persist.dir <- tempfile(pattern = "signac_bpcells_ga_")
  bp <- suppressWarnings(GeneActivity(
    object = obj,
    fragtk = FALSE,
    bpcells = TRUE,
    bpcells.dir = persist.dir,
    verbose = FALSE
  ))
  expect_s4_class(bp, "IterableMatrix")
  expect_true(dir.exists(persist.dir))
  # the intermediate tempdir should have been cleaned up
  expect_equal(
    length(list.files(tempdir(), pattern = "^signac_geneactivity_")),
    0
  )
})

test_that("FeatureMatrix validates bpcells arguments", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(fpath)
  features <- granges(atac_small)
  # bpcells = TRUE without bpcells.dir should error
  expect_error(
    FeatureMatrix(
      object = fragments, features = features, fragtk = FALSE,
      bpcells = TRUE, verbose = FALSE
    ),
    regexp = "bpcells.dir.*must be supplied"
  )
  # non-empty existing dir for bpcells.dir should be rejected
  existing <- tempfile(pattern = "signac_bpcells_existing_")
  dir.create(existing)
  file.create(file.path(existing, "placeholder"))
  expect_error(
    FeatureMatrix(
      object = fragments, features = features, fragtk = FALSE,
      bpcells = TRUE, bpcells.dir = existing, verbose = FALSE
    ),
    regexp = "already exists and is not empty"
  )
  # warning when bpcells.dir supplied without bpcells = TRUE
  expect_warning(
    FeatureMatrix(
      object = fragments, features = features, fragtk = FALSE,
      bpcells = FALSE, bpcells.dir = tempfile(), verbose = FALSE
    ),
    regexp = "bpcells.dir` is ignored"
  )
})

test_that("FeatureMatrix requires cells for the fragtk backend", {
  # `fragtk matrix` requires a --cells file; previously this reached
  # writeLines(NULL) and failed with "can only write character objects"
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_error(
    FeatureMatrix(
      object = fpath, features = granges(atac_small), fragtk = TRUE,
      verbose = FALSE
    ),
    regexp = "requires a set of cells"
  )
  # the R backend still quantifies every cell in the file
  mat <- FeatureMatrix(
    object = fpath, features = granges(atac_small)[1:5], fragtk = FALSE,
    verbose = FALSE
  )
  expect_gt(ncol(mat), 0)
})

# helper: atac_small with fragments attached and a custom gene annotation
quant_test_obj <- function(annotation = NULL) {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small),
    tolerance = 0.5, verbose = FALSE
  )
  if (!is.null(x = annotation)) {
    Annotation(obj) <- annotation
  }
  obj
}

skip_if_no_fragtk <- function() {
  if (nchar(x = Sys.which("fragtk")) == 0) {
    skip("fragtk not installed")
  }
}

test_that("fragtk backend handles features that start before position 1", {
  skip_if_no_fragtk()
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  # no seqlengths, so this range is not trimmed
  features <- GRanges(
    "chr1", IRanges(start = c(-500, 9000), end = c(12000, 12000))
  )
  mat.fragtk <- FeatureMatrix(
    object = fpath, features = features, cells = cells,
    fragtk = TRUE, verbose = FALSE
  )
  mat.r <- FeatureMatrix(
    object = fpath, features = features, cells = cells,
    fragtk = FALSE, verbose = FALSE
  )
  expect_equal(dim(x = mat.fragtk), c(2, length(x = cells)))
  expect_equal(as.matrix(x = mat.fragtk), as.matrix(x = mat.r))
})

test_that("GeneActivity with fragtk works for a gene near the contig start", {
  skip_if_no_fragtk()
  # a gene within extend.upstream of the start of chr1, and no seqlengths
  annotation <- GRanges(
    "chr1",
    IRanges(start = c(500, 9000), end = c(12000, 12000)),
    strand = "+",
    tx_id = c("t1", "t2"),
    gene_id = c("g1", "g2"),
    gene_name = c("GENE1", "GENE2"),
    gene_biotype = "protein_coding",
    type = "exon"
  )
  obj <- quant_test_obj(annotation = annotation)
  ga <- GeneActivity(object = obj, fragtk = TRUE, verbose = FALSE)
  ga.r <- GeneActivity(object = obj, fragtk = FALSE, verbose = FALSE)
  expect_equal(sort(x = rownames(x = ga)), c("GENE1", "GENE2"))
  expect_equal(
    as.matrix(x = ga[rownames(x = ga.r), ]), as.matrix(x = ga.r)
  )
})

test_that("all-zero FeatureMatrix output is a numeric dgCMatrix", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  empty <- GRanges("chr1", IRanges(start = c(1, 5000), end = c(100, 5100)))
  mat <- FeatureMatrix(
    object = fpath, features = empty, cells = cells,
    fragtk = FALSE, verbose = FALSE
  )
  expect_s4_class(mat, "dgCMatrix")
  expect_equal(dim(x = mat), c(2, length(x = cells)))
  expect_equal(sum(mat), 0)
})

test_that("GeneActivity for a single gene returns a matrix", {
  obj <- quant_test_obj()
  ga <- GeneActivity(
    object = obj, features = "OR4F5", fragtk = FALSE, verbose = FALSE
  )
  expect_s4_class(ga, "dgCMatrix")
  expect_equal(dim(x = ga), c(1, ncol(x = obj)))
  expect_equal(rownames(x = ga), "OR4F5")
})

test_that("AggregateTiles works when a single bin passes min_counts", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  frags <- CreateFragmentObject(
    path = fpath, cells = cells, tolerance = 0.5, verbose = FALSE
  )
  genome <- c(chr1 = 780007)
  bins <- GenomeBinMatrix(
    fragments = frags, genome = genome, cells = cells, binsize = 5000,
    fragtk = FALSE, verbose = FALSE
  )
  counts <- sort(x = rowSums(x = bins), decreasing = TRUE)
  expect_gt(counts[[1]], counts[[2]])
  tiles <- AggregateTiles(
    object = frags, genome = genome, cells = cells, binsize = 5000,
    min_counts = counts[[1]], fragtk = FALSE, verbose = FALSE
  )
  expect_s4_class(tiles, "dgCMatrix")
  expect_equal(dim(x = tiles), c(1, length(x = cells)))
  expect_equal(rownames(x = tiles), names(x = counts)[1])
  expect_equal(sum(tiles), counts[[1]])
})

# features on absent seqnames, grouping and cells -----------------------------

absent_seqname_features <- function() {
  features <- suppressWarnings(c(
    granges(x = atac_small)[1:6],
    GRanges("fake_chr", IRanges(start = 1, end = 1000))
  ))
  features$gene <- c("g1", "g1", "g2", "g2", "g3", "g3", "g4")
  features
}

test_that("FeatureMatrix keep_all_features works with group", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  features <- absent_seqname_features()
  mat <- FeatureMatrix(
    object = fpath, features = features, cells = cells, fragtk = FALSE,
    keep_all_features = TRUE, group = "gene", verbose = FALSE
  )
  expect_equal(rownames(x = mat), c("g1", "g2", "g3", "g4"))
  expect_equal(sum(mat["g4", ]), 0)
  expect_warning(
    dropped <- FeatureMatrix(
      object = fpath, features = features, cells = cells, fragtk = FALSE,
      group = "gene", verbose = FALSE
    ),
    regexp = "not present in the fragment file"
  )
  expect_equal(as.matrix(x = mat[1:3, ]), as.matrix(x = dropped))
})

test_that("keep_all_features gives the same rows for any number of fragment files", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  frags <- CreateFragmentObject(
    path = fpath, cells = cells, tolerance = 0.5, verbose = FALSE
  )
  features <- absent_seqname_features()
  one <- suppressWarnings(Signac:::FeatureMatrixList(
    frags = list(frags), features = features, cells = cells,
    fragtk = FALSE, verbose = FALSE
  ))
  two <- suppressWarnings(Signac:::FeatureMatrixList(
    frags = list(frags, frags), features = features, cells = cells,
    fragtk = FALSE, verbose = FALSE
  ))
  expect_equal(nrow(x = one), 6)
  expect_equal(rownames(x = two), rownames(x = one))
  expect_equal(as.matrix(x = two), 2 * as.matrix(x = one))

  two.keep <- Signac:::FeatureMatrixList(
    frags = list(frags, frags), features = features, cells = cells,
    fragtk = FALSE, keep_all_features = TRUE, verbose = FALSE
  )
  expect_equal(rownames(x = two.keep), as.character(x = features))
})

test_that("fragtk and R backends drop the same features", {
  skip_if_no_fragtk()
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  features <- absent_seqname_features()
  for (keep in c(FALSE, TRUE)) {
    for (grp in list(FALSE, "gene")) {
      mat.r <- suppressWarnings(FeatureMatrix(
        object = fpath, features = features, cells = cells, fragtk = FALSE,
        keep_all_features = keep, group = grp, verbose = FALSE
      ))
      mat.f <- suppressWarnings(FeatureMatrix(
        object = fpath, features = features, cells = cells, fragtk = TRUE,
        keep_all_features = keep, group = grp, verbose = FALSE
      ))
      expect_equal(sort(x = rownames(x = mat.f)), sort(x = rownames(x = mat.r)))
      expect_equal(
        as.matrix(x = mat.f[rownames(x = mat.r), ]), as.matrix(x = mat.r)
      )
    }
  }
  expect_warning(
    FeatureMatrix(
      object = fpath, features = features, cells = cells, fragtk = TRUE,
      verbose = FALSE
    ),
    regexp = "not present in the fragment file"
  )
})

test_that("FeatureMatrix errors when none of the requested cells match", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small),
    tolerance = 0.5, verbose = FALSE
  )
  expect_error(
    FeatureMatrix(
      object = frags, features = granges(x = atac_small)[1:5],
      cells = c("not_a_cell_1", "not_a_cell_2"), fragtk = FALSE,
      verbose = FALSE
    ),
    regexp = "None of the requested cells"
  )
})

# a copy of the bundled fragment file with every fragment moved to chr2
chr2_fragment_object <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  d <- read.table(gzfile(fpath), sep = "\t")
  d$V1 <- "chr2"
  tsv <- tempfile(fileext = ".tsv")
  write.table(
    x = d, file = tsv, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )
  gz <- tempfile(fileext = ".tsv.gz")
  Rsamtools::bgzip(file = tsv, dest = gz, overwrite = TRUE)
  invisible(Rsamtools::indexTabix(file = gz, format = "bed"))
  CreateFragmentObject(
    path = gz, cells = colnames(x = atac_small),
    tolerance = 0.5, verbose = FALSE
  )
}

test_that("FeatureMatrix with several files keeps features present in any file", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  f1 <- CreateFragmentObject(
    path = fpath, cells = cells, tolerance = 0.5, verbose = FALSE
  )
  f2 <- chr2_fragment_object()
  peaks <- granges(x = atac_small)[1:3]
  chr2 <- GRanges("chr2", ranges(x = peaks)[1:2])
  features <- suppressWarnings(c(peaks, chr2, GRanges("chr3:1-100")))
  features$gene <- c("a", "a", "b", "c", "c", "d")
  ref <- FeatureMatrix(
    object = f1, features = peaks[1:2], cells = cells,
    fragtk = FALSE, verbose = FALSE
  )
  ref.cols <- colnames(x = ref)
  backends <- FALSE
  if (nchar(x = Sys.which("fragtk")) > 0) {
    backends <- c(FALSE, TRUE)
  }
  for (ft in backends) {
    # one warning, for the feature absent from both files only
    expect_warning(
      mat <- Signac:::FeatureMatrixList(
        frags = list(f1, f2), features = features, cells = cells,
        fragtk = ft, verbose = FALSE
      ),
      regexp = "^1 feature is on a seqname not present"
    )
    expect_equal(rownames(x = mat), as.character(x = features[1:5]))
    expect_equal(
      unname(as.matrix(x = mat[4:5, ref.cols])),
      unname(as.matrix(x = ref))
    )
    # features only on a seqname that one of the files lacks: the other file
    # contributes zeros instead of raising an error
    only.chr2 <- Signac:::FeatureMatrixList(
      frags = list(f1, f2), features = chr2, cells = cells,
      fragtk = ft, verbose = FALSE
    )
    expect_equal(rownames(x = only.chr2), as.character(x = chr2))
    expect_equal(
      unname(as.matrix(x = only.chr2[, ref.cols])),
      unname(as.matrix(x = ref))
    )
    only.chr2.keep <- Signac:::FeatureMatrixList(
      frags = list(f1, f2), features = chr2, cells = cells,
      fragtk = ft, keep_all_features = TRUE, verbose = FALSE
    )
    expect_equal(as.matrix(x = only.chr2.keep), as.matrix(x = only.chr2))
    grouped <- suppressWarnings(Signac:::FeatureMatrixList(
      frags = list(f1, f2), features = features, cells = cells,
      fragtk = ft, group = "gene", verbose = FALSE
    ))
    expect_equal(sort(x = rownames(x = grouped)), c("a", "b", "c"))
    # no feature on a seqname in either file
    expect_error(
      Signac:::FeatureMatrixList(
        frags = list(f1, f2), features = GRanges("chr3:1-100"),
        cells = cells, fragtk = ft, verbose = FALSE
      ),
      regexp = "No matching chromosomes"
    )
  }
})

test_that("keep_all_features gives zero rows when no seqname is in the file", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(x = atac_small)
  features <- GRanges(c("chr2:1-1000", "chr2:5000-6000", "chr3:1-100"))
  features$gene <- c("x", "x", "y")
  mat <- FeatureMatrix(
    object = fpath, features = features, cells = cells, fragtk = FALSE,
    keep_all_features = TRUE, verbose = FALSE
  )
  expect_s4_class(mat, "dgCMatrix")
  expect_equal(rownames(x = mat), as.character(x = features))
  expect_equal(sort(x = colnames(x = mat)), sort(x = cells))
  expect_equal(sum(mat), 0)
  grouped <- FeatureMatrix(
    object = fpath, features = features, cells = cells, fragtk = FALSE,
    keep_all_features = TRUE, group = "gene", verbose = FALSE
  )
  expect_equal(rownames(x = grouped), c("x", "y"))
  expect_equal(sum(grouped), 0)
  expect_error(
    FeatureMatrix(
      object = fpath, features = features, cells = cells, fragtk = FALSE,
      verbose = FALSE
    ),
    regexp = "No matching chromosomes"
  )
})

test_that("FeatureMatrix on a file path errors when no requested barcode is in the file", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  features <- head(granges(atac_small), 20)
  for (ft in c(FALSE, TRUE)) {
    if (ft) skip_if(Sys.which("fragtk") == "")
    expect_error(
      FeatureMatrix(
        object = fpath, features = features,
        cells = c("NOT-A-CELL-1", "NOT-A-CELL-2"),
        fragtk = ft, verbose = FALSE
      ),
      regexp = "None of the requested cells were found"
    )
  }
})

test_that("FeatureMatrix on a file path allows real cells with no counts", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  # a region on chr1 with no fragments in the bundled file
  empty <- GRanges("chr1", IRanges(start = 5e6, end = 5e6 + 1000))
  cells <- head(colnames(atac_small), 5)
  for (ft in c(FALSE, TRUE)) {
    if (ft) skip_if(Sys.which("fragtk") == "")
    mat <- FeatureMatrix(
      object = fpath, features = empty, cells = cells,
      fragtk = ft, verbose = FALSE
    )
    expect_equal(sum(mat), 0)
    expect_equal(ncol(mat), length(cells))
  }
})
