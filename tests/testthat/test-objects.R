library(GenomicRanges)
library(SeuratObject)
library(Matrix)

# Helper: build a Fragment2 object pointing at the test fragments file
make_fragments <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  CreateFragmentObject(
    path = fpath, cells = colnames(atac_small),
    tolerance = 0.5, verbose = FALSE
  )
}

# Create constructors -----------------------------------------------------------

test_that("CreateFragmentObject errors when fragment file missing", {
  expect_error(
    CreateFragmentObject(path = "/nonexistent/file.tsv.gz", verbose = FALSE),
    regexp = "does not exist"
  )
})

test_that("CreateFragmentObject populates the expected slots", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_s4_class(frags, "Fragment2")
  expect_equal(GetFragmentData(frags, "file.path"), normalizePath(fpath))
  expect_equal(
    GetFragmentData(frags, "file.index"),
    normalizePath(paste0(fpath, ".tbi"))
  )
})

test_that("CreateMotifObject stores the supplied data matrix", {
  mat <- matrix(
    sample(c(0, 1), 30, replace = TRUE), ncol = 3,
    dimnames = list(paste0("p", 1:10), c("M1", "M2", "M3"))
  )
  m <- CreateMotifObject(data = mat)
  expect_s4_class(m, "Motif")
  stored <- GetMotifData(m, slot = "data")
  expect_equal(dim(stored), dim(mat))
  expect_equal(as.matrix(stored), mat)
})

test_that("CreateMotifObject validates data type", {
  expect_error(
    CreateMotifObject(data = list(1, 2, 3)),
    regexp = "matrix or sparse"
  )
})

test_that("CreateMotifObject errors when row names missing", {
  mat <- matrix(0, nrow = 4, ncol = 2)
  colnames(mat) <- c("M1", "M2")
  expect_error(CreateMotifObject(data = mat), regexp = "Row names")
})

test_that("CreateMotifObject errors when PWM list is unnamed", {
  mat <- matrix(
    0, nrow = 2, ncol = 2,
    dimnames = list(c("p1", "p2"), c("M1", "M2"))
  )
  expect_error(
    CreateMotifObject(data = mat, pwm = list(matrix(0, 4, 4), matrix(0, 4, 4))),
    regexp = "named list"
  )
})

test_that("CreateMotifObject errors when names mismatch data", {
  mat <- matrix(
    0, nrow = 2, ncol = 2,
    dimnames = list(c("p1", "p2"), c("M1", "M2"))
  )
  pwm <- list(M3 = matrix(0, 4, 4), M2 = matrix(0, 4, 4))
  expect_error(CreateMotifObject(data = mat, pwm = pwm), regexp = "inconsistent")
})

test_that("CreateGRangesAssay warns on underscores in feature names", {
  starts <- seq(1, 100000, by = 10000)
  ends <- starts + 1000
  fnames <- paste0("chr1_", starts, "_", ends)
  counts <- matrix(
    sample(c(0, 1), 100, replace = TRUE),
    nrow = 10,
    dimnames = list(fnames, paste0("cell", 1:10))
  )
  # the warning is the behaviour under test; the subsequent GRanges parse
  # failure (dotted names are not chr:start-end) is incidental, so swallow it
  expect_warning(
    try(CreateGRangesAssay(counts = counts, verbose = FALSE), silent = TRUE),
    regexp = "underscores"
  )
})

test_that("CreateGRangesAssay attaches the supplied ranges to the assay", {
  starts <- seq(1, 10000, by = 1000)
  ends <- starts + 500
  fnames <- paste0("chr1:", starts, "-", ends)
  m <- as(matrix(
    sample(0:3, 100, replace = TRUE), 10, 10,
    dimnames = list(fnames, paste0("c", 1:10))
  ), "CsparseMatrix")
  gr <- GRanges("chr1", IRanges(starts, ends))
  res <- CreateGRangesAssay(counts = m, ranges = gr, verbose = FALSE)
  expect_s4_class(res, "GRangesAssay")
  expect_equal(length(granges(res)), 10)
  expect_equal(start(granges(res)), starts)
  expect_equal(end(granges(res)), ends)
})

test_that("CreateChromatinAssay5 with annotation validates", {
  m <- matrix(
    sample(0:3, 100, replace = TRUE), 10, 10,
    dimnames = list(
      paste0("chr1-", 1:10 * 1000, "-", 1:10 * 1000 + 500),
      paste0("c", 1:10)
    )
  )
  expect_error(
    CreateChromatinAssay5(counts = m, annotation = "not granges", verbose = FALSE),
    regexp = "GRanges"
  )
  gr <- GRanges("chr1", IRanges(1, 100))
  expect_error(
    CreateChromatinAssay5(counts = m, annotation = gr, verbose = FALSE),
    regexp = "tx_id"
  )
})

# CreateRegionAggregationObject ------------------------------------------------

test_that("CreateRegionAggregationObject works", {
  set.seed(1)
  mat <- matrix(0, nrow = 5, ncol = 11)
  rownames(mat) <- paste0("cell", 1:5)
  regions <- GRanges("chr1", IRanges(c(100, 200, 300), c(100, 200, 300)))
  agg <- CreateRegionAggregationObject(
    mat = mat, regions = regions,
    upstream = 5, downstream = 5, name = "TF1"
  )
  expect_s4_class(agg, "RegionAggregation")
})

test_that("CreateRegionAggregationObject validates matrix dimensions", {
  expect_error(
    CreateRegionAggregationObject(
      mat = matrix(0, 0, 0),
      regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF"
    ),
    regexp = "zero dimensions"
  )
})

test_that("CreateRegionAggregationObject validates type", {
  expect_error(
    CreateRegionAggregationObject(
      mat = list(),
      regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF"
    ),
    regexp = "matrix or sparse"
  )
})

test_that("CreateRegionAggregationObject validates regions type", {
  expect_error(
    CreateRegionAggregationObject(
      mat = matrix(0, 5, 11, dimnames = list(paste0("c", 1:5), NULL)),
      regions = "not a GRanges",
      upstream = 5, downstream = 5, name = "TF"
    ),
    regexp = "GRanges object"
  )
})

test_that("CreateRegionAggregationObject validates upstream/downstream", {
  mat <- matrix(0, 5, 11, dimnames = list(paste0("c", 1:5), NULL))
  expect_error(
    CreateRegionAggregationObject(
      mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
      upstream = "bad", downstream = 5, name = "TF"
    ),
    regexp = "upstream"
  )
  expect_error(
    CreateRegionAggregationObject(
      mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = "bad", name = "TF"
    ),
    regexp = "downstream"
  )
})

test_that("CreateRegionAggregationObject validates expected vector", {
  mat <- matrix(0, 5, 11, dimnames = list(paste0("c", 1:5), NULL))
  expect_error(
    CreateRegionAggregationObject(
      mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF",
      expected = c(1, 2, 3)
    ),
    regexp = "match the number of positions"
  )
  expect_error(
    CreateRegionAggregationObject(
      mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF",
      expected = "bad"
    ),
    regexp = "numeric vector"
  )
})

test_that("CreateRegionAggregationObject validates cells", {
  mat <- matrix(0, 5, 11)
  expect_error(
    CreateRegionAggregationObject(
      mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF",
      cells = c("a", "b")
    ),
    regexp = "Number of cells"
  )
  expect_error(
    CreateRegionAggregationObject(
      mat = matrix(0, 5, 11),
      regions = GRanges("chr1", IRanges(1, 1)),
      upstream = 5, downstream = 5, name = "TF"
    ),
    regexp = "cells information not provided"
  )
})

test_that("IsCompatibleRegionAggregation works", {
  mat <- matrix(0, 5, 11, dimnames = list(paste0("c", 1:5), NULL))
  agg1 <- CreateRegionAggregationObject(
    mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5L, downstream = 5L, name = "TF"
  )
  agg2 <- CreateRegionAggregationObject(
    mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5L, downstream = 5L, name = "TF"
  )
  expect_true(Signac:::IsCompatibleRegionAggregation(agg1, agg2))
  mat2 <- matrix(0, 5, 16, dimnames = list(paste0("c", 1:5), NULL))
  agg3 <- CreateRegionAggregationObject(
    mat = mat2, regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 10L, downstream = 5L, name = "TF"
  )
  expect_false(Signac:::IsCompatibleRegionAggregation(agg1, agg3))
})

test_that("SetAssayData merges same-name RegionAggregations without duplicating overlapping cells", {
  regions <- GRanges("chr1", IRanges(100, 100))
  make_agg <- function(cells, marker) {
    mat <- matrix(marker, nrow = length(cells), ncol = 11,
                  dimnames = list(cells, NULL))
    CreateRegionAggregationObject(
      mat = mat, regions = regions,
      upstream = 5L, downstream = 5L, name = "TF1"
    )
  }
  # agg1 has c1,c2,c3 ; agg2 shares c2,c3 and adds c4,c5
  agg1 <- make_agg(c("c1", "c2", "c3"), marker = c(1, 2, 3))
  agg2 <- make_agg(c("c2", "c3", "c4", "c5"), marker = c(20, 30, 40, 50))

  obj <- atac_small[["peaks"]]
  obj <- SetAssayData(obj, layer = "region.aggregation", new.data = agg1)
  obj <- suppressWarnings(
    SetAssayData(obj, layer = "region.aggregation", new.data = agg2)
  )

  res <- GetAssayData(object = obj, layer = "region.aggregation")[[1]]

  # overlapping cells (c2, c3) must not be duplicated
  expect_false(any(duplicated(res@cells)))
  expect_equal(sort(res@cells), c("c1", "c2", "c3", "c4", "c5"))
  # matrix rows must stay in sync with the cells vector
  expect_equal(nrow(res@matrix), length(res@cells))
  expect_no_error(validObject(res))
  # overlapping cells keep agg1's values (not recomputed); new cells come from agg2
  vals <- setNames(res@matrix[, 1], res@cells)
  expect_equal(vals[c("c1", "c2", "c3", "c4", "c5")],
               c(c1 = 1, c2 = 2, c3 = 3, c4 = 40, c5 = 50))
})

# show methods -----------------------------------------------------------------

test_that("show methods print the expected class banners", {
  expect_output(show(atac_small[["peaks"]]), regexp = "GRangesAssay")
  expect_output(show(make_fragments()), regexp = "Fragment v2")
  expect_output(
    show(as(atac_small[["peaks"]], "ChromatinAssay5")),
    regexp = "ChromatinAssay"
  )
  m <- CreateMotifObject(
    data = matrix(0, 4, 2,
      dimnames = list(c("p1", "p2", "p3", "p4"), c("M1", "M2")))
  )
  expect_output(show(m), regexp = "Motif")
  expect_output(
    show(atac_small_old[["peaks"]]),
    regexp = "ChromatinAssay data.*as.GRangesAssay"
  )
})

# Accessor functions -----------------------------------------------------------

test_that("RegionAggr is empty by default on atac_small", {
  expect_equal(length(RegionAggr(atac_small)), 0)
  expect_equal(RegionAggNames(atac_small), character(0))
})

test_that("GetFragmentData returns the correct fragment file path", {
  frags <- make_fragments()
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_equal(GetFragmentData(frags, "file.path"), normalizePath(fpath))
  expect_true(file.exists(GetFragmentData(frags, "file.index")))
})

test_that("Cells<-.Fragment2 rejects unnamed vectors", {
  frags <- make_fragments()
  expect_error(
    Cells(frags) <- c("BC1", "BC2"),
    regexp = "named vector"
  )
})

# GetAssayData / SetAssayData --------------------------------------------------

test_that("GetAssayData GRangesAssay returns layer matrices and granges", {
  obj <- atac_small[["peaks"]]
  m <- GetAssayData(obj, layer = "counts")
  expect_equal(dim(m), c(nrow(obj), ncol(atac_small)))
  expect_equal(rownames(m), rownames(obj))
  # ranges slot is the GRanges stored on the assay
  expect_identical(GetAssayData(obj, layer = "ranges"), granges(obj))
})

test_that("GetAssayData GRangesAssay defers unknown layers to SeuratObject", {
  # non-Signac layers are handled like any other Assay5 layer
  expect_warning(
    res <- GetAssayData(atac_small[["peaks"]], layer = "nonexistent_slot"),
    regexp = "empty"
  )
  expect_equal(length(res), 0)
})

test_that("SetAssayData fragments accepts a single Fragment2 object", {
  frags <- make_fragments()
  obj <- atac_small[["peaks"]]
  obj <- SetAssayData(obj, layer = "fragments", new.data = frags)
  res <- Fragments(obj)
  expect_equal(length(res), 1)
  expect_identical(
    GetFragmentData(res[[1]], "file.path"),
    GetFragmentData(frags, "file.path")
  )
})

test_that("SetAssayData ChromatinAssay5 fragments validates list", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list("not_a_fragment")),
    regexp = "Fragment"
  )
})

test_that("SetAssayData ChromatinAssay5 annotation validates", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(obj, layer = "annotation", new.data = "not granges"),
    regexp = "GRanges"
  )
  gr <- GRanges("chr1", IRanges(1, 100))
  expect_error(
    SetAssayData(obj, layer = "annotation", new.data = gr),
    regexp = "tx_id"
  )
  gr$tx_id <- "tx1"
  expect_error(
    SetAssayData(obj, layer = "annotation", new.data = gr),
    regexp = "gene_name"
  )
})

test_that("SetAssayData ChromatinAssay5 annotation with transcript_id works", {
  obj <- atac_small[["peaks"]]
  gr <- GRanges("chr1", IRanges(1, 100))
  gr$transcript_id <- "tx1"
  gr$gene_name <- "g1"
  gr$gene_id <- "g1"
  gr$gene_biotype <- "protein_coding"
  gr$type <- "exon"
  obj <- SetAssayData(obj, layer = "annotation", new.data = gr)
  expect_s4_class(Annotation(obj), "GRanges")
  expect_true("tx_id" %in% colnames(mcols(Annotation(obj))))
})

test_that("SetAssayData ChromatinAssay5 bias validates", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(
      obj, layer = "bias", new.data = GenomicRanges::GRanges("chr1:1-2")
    ),
    regexp = "Bias must be a numeric vector"
  )
  # the setter applies the same checks as the class validity method, so an
  # unnamed or incomplete bias vector is rejected at assignment
  expect_error(
    SetAssayData(obj, layer = "bias", new.data = 1:10),
    regexp = "Bias must be a named numeric vector"
  )
  expect_error(
    SetAssayData(
      obj, layer = "bias", new.data = setNames(object = 1:2, nm = c("AA", "CC"))
    ),
    regexp = "Bias vector must contain each hexamer"
  )
  # a complete hexamer vector is accepted
  bases <- c("A", "C", "G", "T")
  hexamers <- apply(
    X = expand.grid(rep(x = list(bases), 6)), MARGIN = 1,
    FUN = paste0, collapse = ""
  )
  bias <- setNames(object = seq_along(hexamers), nm = hexamers)
  expect_s4_class(
    object = SetAssayData(obj, layer = "bias", new.data = bias),
    class = "ChromatinAssay5"
  )
})

test_that("SetAssayData ChromatinAssay5 motifs validates and clears", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(obj, layer = "motifs", new.data = "not motif"),
    regexp = "Motif"
  )
  obj <- SetAssayData(obj, layer = "motifs", new.data = NULL)
  expect_null(Motifs(obj))
})

test_that("SetAssayData ChromatinAssay5 links validates", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(obj, layer = "links", new.data = "not list"),
    regexp = "GInteractions"
  )
  expect_error(
    SetAssayData(obj, layer = "links", new.data = list("not_GI")),
    regexp = "GInteractions"
  )
  obj <- SetAssayData(obj, layer = "links", new.data = NULL)
  expect_equal(length(Links(obj)), 0)
})

test_that("SetAssayData ChromatinAssay5 links with single GI and key", {
  obj <- atac_small[["peaks"]]
  gi <- InteractionSet::GInteractions(
    GRanges("chr1", IRanges(c(100, 200), c(150, 250))),
    GRanges("chr1", IRanges(c(500, 600), c(550, 650)))
  )
  obj <- SetAssayData(obj, layer = "links", new.data = gi, key = "mylink")
  expect_true("mylink" %in% names(Links(obj)))
  expect_error(
    SetAssayData(obj, layer = "links", new.data = gi),
    regexp = "Key"
  )
})

test_that("SetAssayData GRangesAssay errors on bad ranges length", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(
      obj, layer = "ranges",
      new.data = GRanges("chr1", IRanges(1, 100))
    ),
    regexp = "Number of ranges"
  )
})

test_that("SetAssayData GRangesAssay rejects non-GRanges for ranges", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(obj, layer = "ranges", new.data = "not granges"),
    regexp = "GRanges"
  )
})

# Setter functions -------------------------------------------------------------

test_that("Annotation<- sets and updates annotation", {
  # Annotation<- round-trip on both Seurat and assay
  obj <- atac_small
  orig <- Annotation(obj)
  Annotation(obj) <- orig
  expect_equal(length(Annotation(obj)), length(orig))
  expect_equal(Annotation(obj)$gene_name, orig$gene_name)

  pk <- atac_small[["peaks"]]
  Annotation(pk) <- orig
  expect_equal(length(Annotation(pk)), length(orig))
})

test_that("Fragments<- sets the same fragments on Seurat and assay, and NULL clears", {
  frags <- make_fragments()
  expected_path <- GetFragmentData(frags, "file.path")

  obj <- atac_small
  Fragments(obj) <- frags
  expect_equal(length(Fragments(obj)), 1)
  expect_identical(
    GetFragmentData(Fragments(obj)[[1]], "file.path"), expected_path
  )

  pk <- atac_small[["peaks"]]
  Fragments(pk) <- frags
  expect_equal(length(Fragments(pk)), 1)
  expect_identical(
    GetFragmentData(Fragments(pk)[[1]], "file.path"), expected_path
  )

  Fragments(obj) <- NULL
  expect_equal(length(Fragments(obj)), 0)
})

test_that("Motifs<- via Seurat method stores Motif object", {
  obj <- atac_small
  mat <- matrix(
    0, nrow(obj[["peaks"]]), 2,
    dimnames = list(rownames(obj[["peaks"]]), c("M1", "M2"))
  )
  mo <- CreateMotifObject(data = mat)
  Motifs(obj) <- mo
  res <- Motifs(obj)
  expect_s4_class(res, "Motif")
  expect_equal(dim(GetMotifData(res, slot = "data")),
               c(nrow(obj[["peaks"]]), 2))
  expect_equal(colnames(GetMotifData(res, slot = "data")), c("M1", "M2"))
})

test_that("Motifs<- with NULL clears motifs", {
  obj <- atac_small[["peaks"]]
  Motifs(obj) <- NULL
  expect_null(Motifs(obj))
})

test_that("Links<- stores GInteractions under key and NULL clears them", {
  gi <- InteractionSet::GInteractions(
    GRanges("chr1", IRanges(c(100, 200), c(150, 250))),
    GRanges("chr1", IRanges(c(500, 600), c(550, 650)))
  )
  obj <- atac_small
  Links(obj) <- list(test = gi)
  expect_equal(names(Links(obj)), "test")
  expect_equal(length(Links(obj)[["test"]]), 2)

  pk <- atac_small[["peaks"]]
  Links(pk) <- list(other = gi)
  expect_equal(names(Links(pk)), "other")

  Links(pk) <- NULL
  expect_equal(length(Links(pk)), 0)
})

test_that("RegionAggr<- on Seurat stores the aggregation object", {
  obj <- atac_small
  agg <- CreateRegionAggregationObject(
    mat = matrix(0, ncol(obj), 11,
      dimnames = list(colnames(obj), NULL)),
    regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5L, downstream = 5L, name = "TF"
  )
  RegionAggr(obj) <- list(TF = agg)
  res <- RegionAggr(obj)
  expect_equal(length(res), 1)
  expect_s4_class(res[[1]], "RegionAggregation")
  expect_equal(res[[1]]@name, "TF")
  expect_equal(RegionAggNames(obj), "TF")
})

# SetMotifData / GetMotifData --------------------------------------------------

test_that("SetMotifData works on Motif", {
  mat <- matrix(
    0, nrow = 4, ncol = 2,
    dimnames = list(c("p1", "p2", "p3", "p4"), c("M1", "M2"))
  )
  m <- CreateMotifObject(data = mat)
  new_data <- mat
  new_data[1, 1] <- 1
  m2 <- SetMotifData(m, slot = "data", new.data = new_data)
  expect_equal(GetMotifData(m2, slot = "data")[1, 1], 1)
})

# subset and merge -------------------------------------------------------------

test_that("subset.GRangesAssay subsets features and cells by character", {
  obj <- atac_small[["peaks"]]
  feats <- head(rownames(obj), 5)
  cells <- head(colnames(obj), 10)
  s <- subset(obj, features = feats, cells = cells)
  expect_equal(rownames(s), feats)
  expect_equal(colnames(s), cells)
  # granges slot is subset in lockstep with the features
  expect_equal(length(granges(s)), 5)
  expect_equal(as.character(granges(s)), as.character(granges(obj)[1:5]))
})

test_that("subset.GRangesAssay accepts logical and Rle selections", {
  obj <- atac_small[["peaks"]]
  log_feats <- c(rep(TRUE, 5), rep(FALSE, nrow(obj) - 5))
  expect_equal(rownames(subset(obj, features = log_feats)),
               head(rownames(obj), 5))
  rle_feats <- Rle(head(rownames(obj), 5))
  expect_equal(rownames(subset(obj, features = rle_feats)),
               head(rownames(obj), 5))
})

test_that("subset.ChromatinAssay5 errors on wrong-length logical selectors", {
  obj <- atac_small[["peaks"]]
  expect_error(
    subset(obj, cells = c(TRUE, FALSE)), regexp = "Incorrect number"
  )
  expect_error(
    suppressWarnings(subset(obj, features = c(TRUE, FALSE))),
    regexp = "Incorrect number"
  )
})

test_that("subset.Fragment2 retains only requested cells", {
  frags <- make_fragments()
  keep <- head(names(GetFragmentData(frags, "cells")), 10)
  s <- subset(frags, cells = keep)
  expect_s4_class(s, "Fragment2")
  expect_equal(length(GetFragmentData(s, "cells")), 10)
  expect_setequal(names(GetFragmentData(s, "cells")), keep)
})

test_that("subset.Fragment2 returns NULL when no cells match", {
  frags <- make_fragments()
  expect_null(subset(frags, cells = "NotACell"))
})

test_that("subset.Motif works", {
  mat <- matrix(
    sample(c(0, 1), 30, replace = TRUE), nrow = 10,
    dimnames = list(paste0("p", 1:10), c("M1", "M2", "M3"))
  )
  m <- CreateMotifObject(data = mat)
  s <- subset(m, features = c("p1", "p2"), motifs = c("M1"))
  expect_s4_class(s, "Motif")
  expect_equal(dim(GetMotifData(s, slot = "data")), c(2, 1))
})

test_that("subset.RegionAggregation keeps requested cells and rows", {
  mat <- matrix(seq_len(5 * 11), 5, 11)
  rownames(mat) <- paste0("c", 1:5)
  agg <- CreateRegionAggregationObject(
    mat = mat, regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5, downstream = 5, name = "TF"
  )
  s <- subset(agg, cells = c("c1", "c2"))
  expect_equal(slot(s, "cells"), c("c1", "c2"))
  expect_equal(nrow(slot(s, "matrix")), 2)
  expect_equal(unname(slot(s, "matrix")[, 1]), unname(mat[1:2, 1]))
  # cells = NULL returns the same object
  expect_identical(subset(agg, cells = NULL), agg)
  # No matching cells returns NULL
  expect_null(subset(agg, cells = "x"))
})

test_that("merge.GRangesAssay merges two GRangesAssays", {
  obj <- atac_small[["peaks"]]
  obj2 <- RenameCells(atac_small[["peaks"]],
                      new.names = paste0("x_", colnames(atac_small)))
  m <- suppressWarnings(merge(obj, obj2))
  expect_s4_class(m, "GRangesAssay")
  expect_equal(ncol(m), 2 * ncol(obj))
  expect_equal(nrow(m), nrow(obj))
  expect_equal(length(granges(m)), nrow(obj))
  # cells from both objects present
  expect_true(all(colnames(obj) %in% colnames(m)))
  expect_true(all(paste0("x_", colnames(obj)) %in% colnames(m)))
})

test_that("merge.ChromatinAssay5 merges two Seurat objects", {
  obj1 <- atac_small
  obj2 <- RenameCells(atac_small,
                      new.names = paste0("x_", colnames(atac_small)))
  m <- suppressWarnings(merge(obj1, obj2))
  expect_s4_class(m, "Seurat")
  expect_equal(ncol(m), 2 * ncol(atac_small))
  expect_true(all(colnames(atac_small) %in% colnames(m)))
})

test_that("RenameCells and merge work with a fragment object holding no cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  set_cellless_fragments <- function(obj) {
    frags <- CreateFragmentObject(path = fpath, cells = NULL, verbose = FALSE)
    obj[["peaks"]] <- SetAssayData(
      object = obj[["peaks"]], layer = "fragments", new.data = frags
    )
    obj
  }
  obj <- set_cellless_fragments(obj = atac_small)
  expect_null(GetFragmentData(Fragments(obj[["peaks"]])[[1]], "cells"))

  pk <- RenameCells(
    object = obj[["peaks"]], new.names = paste0("x_", colnames(obj))
  )
  fc <- GetFragmentData(Fragments(pk)[[1]], "cells")
  expect_equal(names(fc), paste0("x_", colnames(obj)))
  expect_equal(unname(fc), colnames(obj))

  renamed <- RenameCells(object = obj, add.cell.id = "A")
  fc <- GetFragmentData(Fragments(renamed[["peaks"]])[[1]], "cells")
  expect_equal(names(fc), paste0("A_", colnames(obj)))
  expect_equal(unname(fc), colnames(obj))

  obj1 <- set_cellless_fragments(obj = atac_small[, 1:50])
  obj2 <- set_cellless_fragments(obj = atac_small[, 51:100])
  m <- suppressWarnings(
    merge(x = obj1, y = obj2, add.cell.ids = c("A", "B"))
  )
  expect_equal(ncol(m), ncol(atac_small))
  frag.list <- Fragments(m[["peaks"]])
  fc <- unlist(lapply(frag.list, GetFragmentData, slot = "cells"))
  expect_setequal(names(fc), colnames(m))
  expect_setequal(unname(fc), colnames(atac_small))
})

test_that("merge.ChromatinAssay5 with non-Chromatin object falls back to Assay5", {
  obj1 <- as(atac_small[["peaks"]], "ChromatinAssay5")
  m <- as(
    matrix(0, 10, 10, dimnames = list(paste0("p", 1:10), paste0("c", 1:10))),
    "CsparseMatrix"
  )
  obj2 <- SeuratObject::CreateAssay5Object(counts = m)
  res <- suppressWarnings(merge(obj1, obj2))
  # Without a second ChromatinAssay5 the merge returns a plain Assay5
  expect_s4_class(res, "Assay5")
  expect_false(inherits(res, "ChromatinAssay5"))
})

# Conversion / class transformation --------------------------------------------

test_that("as.Fragment2 carries path/hash/cells from old Fragment object", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  old <- new(
    Class = "Fragment",
    path = fpath, hash = c("a", "b"), cells = c(x = "BC1", y = "BC2")
  )
  new_obj <- as.Fragment2(old)
  expect_s4_class(new_obj, "Fragment2")
  expect_equal(GetFragmentData(new_obj, "file.path"), fpath)
  expect_equal(GetFragmentData(new_obj, "cells"), c(x = "BC1", y = "BC2"))
})

test_that("as.Fragment2 drops NA cells left by v1 RenameCells after merge", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- c(x = "BC1", y = "BC2", NA, NA)
  names(cells)[3:4] <- NA
  old <- new(Class = "Fragment", path = fpath, hash = c("a", "b"), cells = cells)
  new_obj <- as.Fragment2(old)
  expect_s4_class(new_obj, "Fragment2")
  expect_equal(GetFragmentData(new_obj, "cells"), c(x = "BC1", y = "BC2"))
})

test_that("as.GRangesAssay attaches provided ranges to a plain Assay5", {
  starts <- seq(1, 10000, length.out = 10)
  ends <- starts + 500
  feat <- paste0("chr1-", starts, "-", ends)
  m <- as(matrix(
    sample(0:3, 100, replace = TRUE), 10, 10,
    dimnames = list(feat, paste0("c", 1:10))
  ), "CsparseMatrix")
  a <- SeuratObject::CreateAssay5Object(counts = m)
  gr <- GRanges("chr1", IRanges(starts, ends))
  names(gr) <- feat
  res <- as.GRangesAssay(a, ranges = gr)
  expect_s4_class(res, "GRangesAssay")
  expect_equal(length(granges(res)), 10)
  expect_equal(start(granges(res)), starts)
})

test_that("as.GRangesAssay.ChromatinAssay5 errors on length mismatch", {
  obj <- atac_small[["peaks"]]
  gr <- granges(obj)[1:5]
  expect_error(
    as.GRangesAssay(as(obj, "ChromatinAssay5"), ranges = gr),
    regexp = "match number"
  )
})

test_that("as.ChromatinAssay5.Assay5 converts and preserves the counts", {
  starts <- seq(1, 10000, length.out = 10)
  ends <- starts + 500
  m <- as(matrix(
    sample(0:3, 100, replace = TRUE), 10, 10,
    dimnames = list(
      paste0("chr1-", starts, "-", ends),
      paste0("c", 1:10)
    )
  ), "CsparseMatrix")
  a <- SeuratObject::CreateAssay5Object(counts = m)
  res <- as.ChromatinAssay5(a)
  expect_s4_class(res, "ChromatinAssay5")
  # conversion preserves dimensions, names and the count values
  expect_equal(dim(res), dim(a))
  expect_equal(rownames(res), rownames(a))
  expect_equal(
    as.matrix(GetAssayData(object = res, layer = "counts")),
    as.matrix(GetAssayData(object = a, layer = "counts"))
  )
})

# RenameCells methods ----------------------------------------------------------

test_that("RenameCells renames every cell on ChromatinAssay5 and RegionAggregation", {
  obj <- atac_small[["peaks"]]
  new_names <- paste0("renamed_", colnames(obj))
  r <- RenameCells(obj, new.names = new_names)
  expect_equal(colnames(r), new_names)

  agg <- CreateRegionAggregationObject(
    mat = matrix(0, 5, 11, dimnames = list(paste0("c", 1:5), NULL)),
    regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5L, downstream = 5L, name = "TF"
  )
  agg_new <- RenameCells(agg, new.names = paste0("new_c", 1:5))
  expect_equal(slot(agg_new, "cells"), paste0("new_c", 1:5))
})

# Validation helpers -----------------------------------------------------------

test_that("ValidateHash and ValidateFragments accept a freshly-built Fragment2", {
  frags <- make_fragments()
  expect_true(ValidateHash(frags, verbose = FALSE))
  expect_true(ValidateFragments(frags, verbose = FALSE))
})

# UpdateChromatinObject --------------------------------------------------------

test_that("UpdateChromatinObject errors on missing assay", {
  expect_error(
    UpdateChromatinObject(atac_small, chromatin.assay = "nonexistent"),
    regexp = "not in the object"
  )
})

test_that("UpdateChromatinObject with expression assay carries cells through", {
  res <- UpdateChromatinObject(
    object = atac_small,
    chromatin.assay = "peaks", expression.assay = "RNA",
    features = head(rownames(atac_small[["RNA"]]), 3)
  )
  expect_s4_class(res, "Seurat")
  # both assays preserved
  expect_true(all(c("peaks", "RNA") %in% Assays(res)))
  expect_equal(ncol(res), ncol(atac_small))
})

# AddFragments helper ----------------------------------------------------------

test_that("AddFragments adds fragments to assay", {
  frags <- make_fragments()
  obj <- atac_small[["peaks"]]
  res <- Signac:::AddFragments(obj, fragments = frags)
  expect_equal(length(Fragments(res)), 1)
})

# One cell, one fragment file ---------------------------------------------------

# Copy the test fragment file so that two fragment objects can point at
# different files on disk
copy_fragments <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  newpath <- tempfile(fileext = ".tsv.gz")
  file.copy(from = fpath, to = newpath)
  file.copy(from = paste0(fpath, ".tbi"), to = paste0(newpath, ".tbi"))
  return(newpath)
}

test_that("CreateFragmentObject rejects a malformed cells vector", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  expect_error(
    CreateFragmentObject(
      path = fpath, 
      cells = stats::setNames(cells[1:2], c(cells[1], cells[1])),
      validate.fragments = FALSE,
      verbose = FALSE
    ),
    regexp = "only once in a Fragment object"
  )
  expect_error(
    CreateFragmentObject(
      path = fpath,
      cells = stats::setNames(cells[1:2], c(cells[1], NA)),
      validate.fragments = FALSE,
      verbose = FALSE
    ),
    regexp = "must not be NA or empty"
  )
})

test_that("Cells<-.Fragment2 rejects duplicated cell names", {
  frags <- make_fragments()
  cells <- colnames(atac_small)
  expect_error(
    Cells(frags) <- stats::setNames(cells[1:2], c(cells[1], cells[1])),
    regexp = "only once in a Fragment object"
  )
  expect_error(Cells(frags) <- NULL, regexp = "named vector")
})

test_that("RenameCells.Fragment2 rejects a non-injective mapping", {
  frags <- make_fragments()
  cells <- colnames(atac_small)
  expect_error(
    RenameCells(frags, new.names = stats::setNames(rep("same", length(cells)), cells)),
    regexp = "only once in a Fragment object"
  )
})

test_that("a cell cannot be linked to two fragment files by the constructor", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")

  # explicitly overlapping cells
  expect_error(
    CreateGRangesAssay(
      counts = counts,
      fragments = list(
        CreateFragmentObject(
          path = fpath, cells = cells,
          validate.fragments = FALSE, verbose = FALSE
        ),
        CreateFragmentObject(
          path = fpath2, cells = cells,
          validate.fragments = FALSE, verbose = FALSE
        )
      ),
      validate.fragments = FALSE, verbose = FALSE
    ),
    regexp = "only one fragment file"
  )

  # fragment objects with no cell information are assumed to hold every cell,
  # so more than one cannot be supplied
  expect_error(
    CreateGRangesAssay(
      counts = counts,
      fragments = list(
        CreateFragmentObject(
          path = fpath, cells = NULL,
          validate.fragments = FALSE, verbose = FALSE
        ),
        CreateFragmentObject(
          path = fpath2, cells = NULL,
          validate.fragments = FALSE, verbose = FALSE
        )
      ),
      validate.fragments = FALSE, verbose = FALSE
    ),
    regexp = "cells contained in each fragment file must be given"
  )

  # disjoint cells are allowed
  assay <- CreateGRangesAssay(
    counts = counts,
    fragments = list(
      CreateFragmentObject(
        path = fpath, cells = cells[1:50],
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath2, cells = cells[51:100],
        validate.fragments = FALSE, verbose = FALSE
      )
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  expect_equal(length(Fragments(assay)), 2)
  expect_false(anyDuplicated(unlist(lapply(Fragments(assay), Cells))) > 0)
})

test_that("SetAssayData rejects fragment objects sharing cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  obj <- atac_small[["peaks"]]

  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list(
      CreateFragmentObject(
        path = fpath, cells = cells,
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath2, cells = cells,
        validate.fragments = FALSE, verbose = FALSE
      )
    )),
    regexp = "only one fragment file"
  )

  # a fragment object with no cells claims every cell in the assay
  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list(
      CreateFragmentObject(
        path = fpath, cells = cells,
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath2, cells = NULL,
        validate.fragments = FALSE, verbose = FALSE
      )
    )),
    regexp = "no cell information"
  )

  # two objects for the same file are consolidated, and must not both claim
  # the same cell
  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list(
      CreateFragmentObject(
        path = fpath, cells = stats::setNames(cells[1:2], c("a", "b")),
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath, cells = stats::setNames(cells[3:4], c("a", "c")),
        validate.fragments = FALSE, verbose = FALSE
      )
    )),
    regexp = "only one fragment file"
  )
})

test_that("SetAssayData keeps every cell when consolidating one fragment file", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  obj <- atac_small[["peaks"]]
  # two objects for the same file holding different cells: consolidating them
  # into one object must keep every cell
  res <- SetAssayData(obj, layer = "fragments", new.data = list(
    CreateFragmentObject(
      path = fpath, cells = cells[1:5],
      validate.fragments = FALSE, verbose = FALSE
    ),
    CreateFragmentObject(
      path = fpath, cells = cells[6:10],
      validate.fragments = FALSE, verbose = FALSE
    )
  ))
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells[1:10])

  # but the same cell cannot be claimed by both
  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list(
      CreateFragmentObject(
        path = fpath, cells = cells[1:5],
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath, cells = cells[5:10],
        validate.fragments = FALSE, verbose = FALSE
      )
    )),
    regexp = "only one fragment file"
  )

  # nor can two cells be consolidated onto the same barcode: neither object is
  # invalid on its own, so this is only detectable after they are combined
  expect_error(
    SetAssayData(obj, layer = "fragments", new.data = list(
      CreateFragmentObject(
        path = fpath,
        cells = stats::setNames(cells[1:5], paste0("s1_", cells[1:5])),
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath,
        cells = stats::setNames(cells[1:5], paste0("s2_", cells[1:5])),
        validate.fragments = FALSE, verbose = FALSE
      )
    )),
    regexp = "only one cell"
  )
})

test_that("as.ChromatinAssay5 and as.GRangesAssay reject shared cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  a5 <- CreateAssay5Object(
    counts = GetAssayData(atac_small[["peaks"]], layer = "counts")
  )
  frags <- list(
    CreateFragmentObject(
      path = fpath, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    CreateFragmentObject(
      path = fpath2, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    )
  )
  expect_error(
    as.ChromatinAssay5(a5, fragments = frags), regexp = "only one fragment file"
  )
  expect_error(
    as.GRangesAssay(a5, ranges = granges(atac_small), fragments = frags),
    regexp = "only one fragment file"
  )
})

test_that("merge requires one unique cell ID per object", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")
  a1 <- CreateGRangesAssay(
    counts = counts,
    fragments = CreateFragmentObject(
      path = fpath, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  a2 <- CreateGRangesAssay(
    counts = counts,
    fragments = CreateFragmentObject(
      path = fpath2, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  expect_error(
    merge(a1, a2, add.cell.ids = c("s", "s")), regexp = "must be unique"
  )
  expect_error(
    merge(a1, list(a2, a1), add.cell.ids = "s"),
    regexp = "one value for each object"
  )
  merged <- merge(a1, a2, add.cell.ids = c("s1", "s2"))
  expect_false(anyDuplicated(unlist(lapply(Fragments(merged), Cells))) > 0)
})

test_that("the class validity method catches shared cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  obj <- atac_small[["peaks"]]
  # bypass the assignment methods to check the validity method itself
  methods::slot(obj, "fragments") <- list(
    CreateFragmentObject(
      path = fpath, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    CreateFragmentObject(
      path = fpath2, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    )
  )
  expect_error(methods::validObject(obj), regexp = "only one fragment file")
})

test_that("subset drops fragment objects with no remaining cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")
  assay <- CreateGRangesAssay(
    counts = counts,
    fragments = list(
      CreateFragmentObject(
        path = fpath, cells = cells[1:50],
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath2, cells = cells[51:100],
        validate.fragments = FALSE, verbose = FALSE
      )
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  # only cells from the first fragment file are retained
  res <- subset(assay, cells = cells[1:20])
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells[1:20])

  # dropping the first fragment object shrinks the list mid-iteration
  res <- subset(assay, cells = cells[81:100])
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells[81:100])
})

test_that("Fragments<- rejects a fragment object sharing cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  obj <- atac_small[["peaks"]]

  Fragments(obj) <- CreateFragmentObject(
    path = fpath, cells = cells[1:50],
    validate.fragments = FALSE, verbose = FALSE
  )
  # a second file covering cells already linked to the first
  expect_error(
    Fragments(obj) <- CreateFragmentObject(
      path = fpath2, cells = cells[40:100],
      validate.fragments = FALSE, verbose = FALSE
    ),
    regexp = "only one fragment file"
  )
  # the assay is unchanged by the failed assignment
  expect_equal(length(Fragments(obj)), 1)

  # the remaining cells can still be added
  Fragments(obj) <- CreateFragmentObject(
    path = fpath2, cells = cells[51:100],
    validate.fragments = FALSE, verbose = FALSE
  )
  expect_equal(length(Fragments(obj)), 2)
  expect_false(anyDuplicated(unlist(lapply(Fragments(obj), Cells))) > 0)
})

test_that("CreateGRangesAssay drops fragment objects with no cells in the assay", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  # counts cover only the cells of the first fragment object
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")[, 1:50]
  assay <- CreateGRangesAssay(
    counts = counts,
    fragments = list(
      CreateFragmentObject(
        path = fpath, cells = cells[1:50],
        validate.fragments = FALSE, verbose = FALSE
      ),
      CreateFragmentObject(
        path = fpath2, cells = cells[51:100],
        validate.fragments = FALSE, verbose = FALSE
      )
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  expect_equal(length(Fragments(assay)), 1)
  expect_setequal(Cells(Fragments(assay)[[1]]), cells[1:50])
})

test_that("a fragment file barcode can be linked to only one cell", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  # two cell names pointing at the same barcode
  expect_error(
    CreateFragmentObject(
      path = fpath, cells = stats::setNames(rep(cells[1], 2), c("a", "b")),
      validate.fragments = FALSE, verbose = FALSE
    ),
    regexp = "only one cell"
  )
})

test_that("merging objects holding the same cells from one fragment file errors", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  o1 <- atac_small
  Fragments(o1) <- CreateFragmentObject(
    path = fpath, cells = cells,
    validate.fragments = FALSE, verbose = FALSE
  )
  o2 <- atac_small
  Fragments(o2) <- CreateFragmentObject(
    path = fpath, cells = cells,
    validate.fragments = FALSE, verbose = FALSE
  )
  # consolidating the two fragment objects would map two cells onto every
  # barcode, which previously discarded the second object's cells
  expect_error(
    merge(o1, o2, add.cell.ids = c("r1", "r2")), regexp = "only one cell"
  )
})

test_that("merging objects with distinct cells from one fragment file works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  o1 <- subset(atac_small, cells = cells[1:50])
  Fragments(o1) <- CreateFragmentObject(
    path = fpath, cells = cells[1:50],
    validate.fragments = FALSE, verbose = FALSE
  )
  o2 <- subset(atac_small, cells = cells[51:100])
  Fragments(o2) <- CreateFragmentObject(
    path = fpath, cells = cells[51:100],
    validate.fragments = FALSE, verbose = FALSE
  )
  merged <- merge(o1, o2)
  # the two fragment objects are consolidated into one, keeping every cell
  expect_equal(length(Fragments(merged)), 1)
  expect_setequal(Cells(Fragments(merged)[[1]]), colnames(merged))
})

test_that("merge hashes a fragment file shared by several objects once", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  withr::defer(unlink(c(fpath2, paste0(fpath2, ".tbi"))))
  cells <- colnames(atac_small)
  make_obj <- function(path, cells.use) {
    obj <- subset(atac_small, cells = cells.use)
    Fragments(obj) <- CreateFragmentObject(
      path = path, cells = cells.use,
      validate.fragments = FALSE, verbose = FALSE
    )
    obj
  }
  o1 <- make_obj(path = fpath, cells.use = cells[1:30])
  o2 <- make_obj(path = fpath, cells.use = cells[31:60])
  o3 <- make_obj(path = fpath2, cells.use = cells[61:100])
  hashed <- character()
  local_mocked_bindings(
    ValidateHash = function(object, verbose = TRUE, ...) {
      hashed <<- c(hashed, GetFragmentData(object = object, slot = "file.path"))
      TRUE
    }
  )
  merged <- merge(o1, list(o2, o3))
  expect_length(hashed, 2)
  expect_setequal(
    normalizePath(path = hashed), normalizePath(path = c(fpath, fpath2))
  )
  expect_setequal(
    unlist(lapply(Fragments(merged), Cells)), colnames(merged)
  )
})

# merge, subset, GetAssayData, constructors -------------------

# Helper: two GRangesAssays with identical cell names, each linked to its own
# copy of the fragment file
make_clashing_assays <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  cells <- colnames(atac_small)
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")
  a1 <- CreateGRangesAssay(
    counts = counts,
    fragments = CreateFragmentObject(
      path = fpath, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  a2 <- CreateGRangesAssay(
    counts = counts,
    fragments = CreateFragmentObject(
      path = fpath2, cells = cells,
      validate.fragments = FALSE, verbose = FALSE
    ),
    validate.fragments = FALSE, verbose = FALSE
  )
  list(a1, a2)
}

test_that("merging assays keeps matrix and fragment cell names in sync", {
  assays <- make_clashing_assays()
  a1 <- assays[[1]]
  a2 <- assays[[2]]

  # with add.cell.ids
  merged <- merge(a1, a2, add.cell.ids = c("s1", "s2"))
  frag.cells <- unlist(lapply(Fragments(merged), Cells))
  expect_equal(ncol(merged), ncol(a1) + ncol(a2))
  expect_true(all(frag.cells %in% colnames(merged)))
  expect_setequal(frag.cells, colnames(merged))
  expect_true(all(paste0("s1_", colnames(a1)) %in% colnames(merged)))

  # without add.cell.ids, clashing names get a unique prefix
  expect_message(merged <- merge(a1, a2), regexp = "not unique")
  frag.cells <- unlist(lapply(Fragments(merged), Cells))
  expect_equal(ncol(merged), ncol(a1) + ncol(a2))
  expect_true(all(frag.cells %in% colnames(merged)))
  expect_setequal(frag.cells, colnames(merged))

  # ChromatinAssay5 (not GRangesAssay) behaves the same way
  c1 <- as(a1, "ChromatinAssay5")
  c2 <- as(a2, "ChromatinAssay5")
  merged <- merge(c1, c2, add.cell.ids = c("s1", "s2"))
  frag.cells <- unlist(lapply(Fragments(merged), Cells))
  expect_equal(ncol(merged), ncol(c1) + ncol(c2))
  expect_true(all(frag.cells %in% colnames(merged)))
})

test_that("merge fallback for non-Chromatin assays keeps add.cell.ids", {
  obj1 <- as(atac_small[["peaks"]], "ChromatinAssay5")
  m <- as(matrix(
    0, 10, 10,
    dimnames = list(paste0("p", 1:10), paste0("c", 1:10))
  ), "CsparseMatrix")
  obj2 <- SeuratObject::CreateAssay5Object(counts = m)
  res <- suppressWarnings(merge(obj1, obj2, add.cell.ids = c("a", "b")))
  expect_equal(ncol(res), ncol(obj1) + 10)
  expect_false(any(colnames(obj1) %in% colnames(res)))
  expect_false(any(colnames(obj2) %in% colnames(res)))
})

test_that("merge.GRangesAssay and as.GRangesAssay keep seqinfo", {
  obj <- atac_small[["peaks"]]
  gr <- granges(obj)
  genome(gr) <- "hg19"
  seqlengths(gr) <- c(chr1 = 249250621)
  obj <- SetAssayData(obj, layer = "ranges", new.data = gr)
  obj2 <- RenameCells(obj, new.names = paste0("x_", colnames(obj)))
  obj2 <- suppressWarnings(
    subset(obj2, features = rownames(obj2)[50:nrow(obj2)])
  )
  merged <- suppressWarnings(merge(obj, obj2))
  expect_s4_class(merged, "GRangesAssay")
  expect_equal(unname(genome(granges(merged))), "hg19")
  expect_equal(unname(seqlengths(granges(merged))), 249250621)
  expect_equal(length(granges(merged)), nrow(merged))
  expect_equal(as.character(granges(merged)), rownames(merged))

  # converting an existing GRangesAssay without ranges keeps its ranges
  converted <- as.GRangesAssay(obj)
  expect_equal(unname(genome(granges(converted))), "hg19")
  expect_identical(granges(converted), gr)
})

test_that("subset keeps same-name RegionAggregation objects without warning", {
  obj <- atac_small[["peaks"]]
  cells <- colnames(obj)
  mk <- function(cl, up) {
    CreateRegionAggregationObject(
      mat = matrix(1, length(cl), up * 2 + 1),
      regions = GRanges("chr1", IRanges(1, 1)),
      upstream = up, downstream = up, name = "TF", cells = cl
    )
  }
  # two incompatible objects sharing a name
  methods::slot(obj, "region.aggregation") <- list(
    mk(cells[1:20], 5), mk(cells[21:40], 10)
  )
  expect_no_warning(
    res <- subset(obj, cells = cells[c(1:5, 21:25)]),
    message = "RegionAggregation"
  )
  ragg <- RegionAggr(res)
  expect_equal(length(ragg), 2)
  expect_equal(slot(ragg[[1]], "cells"), cells[1:5])
  expect_equal(slot(ragg[[2]], "cells"), cells[21:25])
})

test_that("SetAssayData does not duplicate cells across same-name RegionAggregations", {
  obj <- atac_small[["peaks"]]
  cells <- colnames(obj)
  mk <- function(cl, up) {
    CreateRegionAggregationObject(
      mat = matrix(1, length(cl), up * 2 + 1),
      regions = GRanges("chr1", IRanges(1, 1)),
      upstream = up, downstream = up, name = "TF", cells = cl
    )
  }
  methods::slot(obj, "region.aggregation") <- list(
    mk(cells[1:20], 5), mk(cells[21:40], 10)
  )
  # every cell in the new object is already stored in one of the two
  # same-name objects, so nothing should be added
  res <- suppressWarnings(
    SetAssayData(obj, layer = "region.aggregation", new.data = mk(cells[1:30], 10))
  )
  all.cells <- unlist(lapply(RegionAggr(res), slot, "cells"))
  expect_equal(length(all.cells), 40)
  expect_equal(anyDuplicated(all.cells), 0)

  # new cells are added once, to the compatible object
  res <- suppressWarnings(
    SetAssayData(obj, layer = "region.aggregation", new.data = mk(cells[1:50], 10))
  )
  all.cells <- unlist(lapply(RegionAggr(res), slot, "cells"))
  expect_equal(anyDuplicated(all.cells), 0)
  expect_setequal(all.cells, cells[1:50])
})

test_that("subset and SetMotifData do not warn about overwriting motifs", {
  obj <- atac_small[["peaks"]]
  expect_false(is.null(Motifs(obj)))
  expect_no_warning(
    res <- subset(obj, cells = colnames(obj)[1:10]),
    message = "motif"
  )
  expect_identical(Motifs(res), Motifs(obj))
  expect_no_warning(
    res <- subset(obj, features = rownames(obj)[1:10]),
    message = "motif"
  )
  expect_equal(rownames(Motifs(res)), rownames(obj)[1:10])
  expect_no_warning(
    res <- SetMotifData(
      obj, slot = "data", new.data = GetMotifData(obj, slot = "data")
    ),
    message = "motif"
  )
})

test_that("subset works when the motif matrix lacks assay features", {
  obj <- atac_small[["peaks"]]
  motifs <- Motifs(obj)
  methods::slot(motifs, "data") <- GetMotifData(motifs)[-1, ]
  methods::slot(obj, "motifs") <- motifs
  # cell-only subset on the assay
  res <- suppressWarnings(subset(obj, cells = colnames(obj)[1:10]))
  expect_equal(nrow(Motifs(res)), nrow(obj) - 1)
  # Seurat subset passes every feature to the assay method
  sobj <- atac_small
  sobj[["peaks"]] <- obj
  res <- suppressWarnings(subset(sobj, cells = colnames(sobj)[1:10]))
  expect_equal(ncol(res), 10)
  expect_equal(nrow(Motifs(res)), nrow(obj) - 1)
  # feature subset including a feature missing from the motif matrix
  res <- suppressWarnings(subset(obj, features = rownames(obj)[1:5]))
  expect_equal(rownames(Motifs(res)), rownames(obj)[2:5])
})

test_that("subset.Motif does not fabricate empty pwm or motif.names entries", {
  mat <- matrix(
    1, nrow = 3, ncol = 2,
    dimnames = list(paste0("p", 1:3), c("M1", "M2"))
  )
  m <- CreateMotifObject(data = mat)
  s <- subset(m, motifs = "M1")
  expect_equal(length(GetMotifData(s, slot = "pwm")), 0)
  expect_equal(length(GetMotifData(s, slot = "motif.names")), 0)
  expect_equal(nrow(GetMotifData(s, slot = "meta.data")), 0)
  expect_equal(colnames(s), "M1")
  # unknown features are ignored rather than erroring
  s <- subset(m, features = c("p1", "missing"))
  expect_equal(rownames(s), "p1")
})

test_that("subset.GRangesAssay accepts numeric and absent features", {
  obj <- atac_small[["peaks"]]
  res <- suppressWarnings(subset(obj, features = 1:10))
  expect_equal(nrow(res), 10)
  expect_equal(rownames(res), rownames(obj)[1:10])
  expect_equal(as.character(granges(res)), as.character(granges(obj)[1:10]))
  expect_equal(rownames(Motifs(res)), rownames(obj)[1:10])

  res <- suppressWarnings(
    subset(obj, features = c(rownames(obj)[1:3], "chrX-1-2"))
  )
  expect_equal(rownames(res), rownames(obj)[1:3])
  expect_equal(length(granges(res)), 3)
  expect_equal(rownames(Motifs(res)), rownames(obj)[1:3])
})

test_that("GetAssayData returns arbitrary and default layers", {
  obj <- atac_small[["peaks"]]
  # layer = NULL returns the default layer
  expect_equal(dim(GetAssayData(obj, layer = NULL)), dim(obj))
  # layers created by merge
  obj2 <- RenameCells(obj, new.names = paste0("x_", colnames(obj)))
  merged <- suppressWarnings(merge(obj, obj2))
  expect_true("counts.1" %in% Layers(merged))
  expect_equal(
    dim(GetAssayData(merged, layer = "counts.1")), c(nrow(obj), ncol(obj))
  )
  # user-defined layers
  SeuratObject::LayerData(obj, layer = "custom") <- GetAssayData(
    obj, layer = "counts"
  )
  expect_equal(dim(GetAssayData(obj, layer = "custom")), dim(obj))
  # Signac slots are still returned
  expect_s4_class(GetAssayData(obj, layer = "motifs"), "Motif")
  expect_s4_class(GetAssayData(obj, layer = "ranges"), "GRanges")
  expect_s4_class(
    GetAssayData(as(obj, "ChromatinAssay5"), layer = "motifs"), "Motif"
  )
})

test_that("CreateMotifObject accepts a PWM list without a data matrix", {
  pwm <- list(
    M1 = matrix(
      0.25, nrow = 4, ncol = 5, dimnames = list(c("A", "C", "G", "T"), NULL)
    )
  )
  m <- CreateMotifObject(pwm = pwm)
  expect_s4_class(m, "Motif")
  expect_true(methods::validObject(m))
  expect_equal(names(GetMotifData(m, slot = "pwm")), "M1")
  expect_equal(GetMotifData(m, slot = "motif.names"), list(M1 = "M1"))
})

test_that("CreateChromatinAssay5 errors on a fragment object with no assay cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, cells = c(other = "AAACGAAAGAGAGGTA-1"),
    validate.fragments = FALSE, verbose = FALSE
  )
  counts <- GetAssayData(atac_small[["peaks"]], layer = "counts")
  expect_error(
    CreateChromatinAssay5(counts = counts, fragments = frags, verbose = FALSE),
    regexp = "None of the cells in the fragment object are present"
  )
})

test_that("RenameCells.Fragment2 keeps cells not covered by new.names", {
  frags <- make_fragments()
  cells <- colnames(atac_small)
  res <- RenameCells(frags, new.names = stats::setNames("new1", cells[1]))
  expect_equal(length(Cells(res)), length(cells))
  expect_equal(Cells(res), c("new1", cells[-1]))
  # the fragment file barcodes are unchanged
  expect_equal(
    unname(GetFragmentData(res, slot = "cells")),
    unname(GetFragmentData(frags, slot = "cells"))
  )
})

# Review follow-ups ----------------------------------------------------------

test_that("merging clashing assays keeps RegionAggregation cells in sync", {
  assays <- make_clashing_assays()
  a1 <- assays[[1]]
  a2 <- assays[[2]]
  cells <- colnames(a1)
  ra <- CreateRegionAggregationObject(
    mat = matrix(1, 20, 11),
    regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5, downstream = 5, name = "TF", cells = cells[1:20]
  )
  methods::slot(a1, "region.aggregation") <- list(ra)
  methods::slot(a2, "region.aggregation") <- list(ra)
  expect_message(merged <- merge(a1, list(a2)), regexp = "not unique")
  expect_equal(ncol(merged), 2 * length(cells))
  frag.cells <- unlist(lapply(Fragments(merged), Cells))
  expect_setequal(frag.cells, colnames(merged))
  ra.cells <- unlist(lapply(RegionAggr(merged), slot, "cells"))
  expect_length(ra.cells, 40)
  expect_equal(anyDuplicated(ra.cells), 0)
  expect_true(all(ra.cells %in% colnames(merged)))
})

test_that("merge and as.GRangesAssay keep feature names for stranded ranges", {
  obj <- atac_small[["peaks"]]
  gr <- granges(obj)
  strand(gr) <- "-"
  obj <- SetAssayData(obj, layer = "ranges", new.data = gr)
  merged <- suppressWarnings(merge(obj, obj, add.cell.ids = c("a", "b")))
  expect_equal(rownames(merged), rownames(obj))
  expect_true(all(as.character(strand(granges(merged))) == "-"))
  converted <- as.GRangesAssay(obj)
  expect_equal(rownames(converted), rownames(obj))
  expect_identical(granges(converted), gr)
})

test_that("subset with numeric cells keeps RegionAggregation and fragments", {
  assays <- make_clashing_assays()
  obj <- assays[[1]]
  cells <- colnames(obj)
  ra <- CreateRegionAggregationObject(
    mat = matrix(1, 20, 11),
    regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5, downstream = 5, name = "TF", cells = cells[1:20]
  )
  methods::slot(obj, "region.aggregation") <- list(ra)
  res <- suppressWarnings(subset(obj, cells = 1:10))
  expect_equal(colnames(res), cells[1:10])
  expect_equal(length(RegionAggr(res)), 1)
  expect_equal(slot(RegionAggr(res)[[1]], "cells"), cells[1:10])
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells[1:10])
})

test_that("subset.Motif works on a PWM-only Motif object", {
  pfm <- matrix(
    0.25, nrow = 4, ncol = 5, dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  m <- CreateMotifObject(pwm = list(M1 = pfm, M2 = pfm))
  s <- subset(m, motifs = "M2")
  expect_true(methods::validObject(s))
  expect_equal(names(GetMotifData(s, slot = "pwm")), "M2")
  expect_equal(GetMotifData(s, slot = "motif.names"), list(M2 = "M2"))
  s <- subset(m, motifs = 1)
  expect_equal(names(GetMotifData(s, slot = "pwm")), "M1")
  s <- subset(m, features = c("p1", "p2"))
  expect_equal(names(GetMotifData(s, slot = "pwm")), c("M1", "M2"))
})

# Fragment objects kept through subset and RenameCells ------------------------

# atac_small with a fragment object whose file has been deleted
make_missing_fragments <- function() {
  fpath <- copy_fragments()
  obj <- atac_small
  Fragments(obj) <- CreateFragmentObject(
    path = fpath, cells = colnames(obj),
    validate.fragments = FALSE, verbose = FALSE
  )
  file.remove(fpath, paste0(fpath, ".tbi"))
  return(obj)
}

test_that("subset and RenameCells keep fragments when the file is missing", {
  obj <- make_missing_fragments()
  cells <- colnames(obj)
  expect_false(ValidateHash(Fragments(obj)[[1]], verbose = FALSE))

  res <- subset(obj, cells = cells[1:10])
  expect_equal(length(Fragments(res)), 1)
  expect_equal(Cells(Fragments(res)[[1]]), cells[1:10])

  res <- obj[, cells[11:20]]
  expect_equal(length(Fragments(res)), 1)
  expect_equal(Cells(Fragments(res)[[1]]), cells[11:20])

  res <- subset(obj[["peaks"]], cells = 1:5)
  expect_equal(Cells(Fragments(res)[[1]]), cells[1:5])

  res <- RenameCells(obj, add.cell.id = "a")
  expect_equal(length(Fragments(res)), 1)
  expect_equal(Cells(Fragments(res)[[1]]), paste0("a_", cells))
  # the barcodes in the fragment file are unchanged
  expect_equal(
    unname(GetFragmentData(Fragments(res)[[1]], slot = "cells")), cells
  )

  res <- RenameCells(obj[["peaks"]], new.names = paste0("b_", cells))
  expect_equal(Cells(Fragments(res)[[1]]), paste0("b_", cells))
})

test_that("merge succeeds when a fragment file is missing", {
  obj <- make_missing_fragments()
  # merge validates each fragment file and drops invalid ones
  expect_warning(
    merged <- merge(obj, atac_small, add.cell.ids = c("x", "y")),
    regexp = "not valid"
  )
  expect_equal(ncol(merged), 2 * ncol(atac_small))
  expect_equal(length(Fragments(merged)), 0)
})

test_that("subset and RenameCells do not hash fragment files", {
  obj <- atac_small
  Fragments(obj) <- make_fragments()
  cells <- colnames(obj)
  local_mocked_bindings(
    ValidateHash = function(...) stop("ValidateHash called")
  )
  res <- subset(obj, cells = cells[1:10])
  expect_equal(Cells(Fragments(res)[[1]]), cells[1:10])
  res <- obj[, cells[1:10]]
  expect_equal(Cells(Fragments(res)[[1]]), cells[1:10])
  res <- RenameCells(obj, add.cell.id = "a")
  expect_equal(Cells(Fragments(res)[[1]]), paste0("a_", cells))
  res <- RenameCells(obj[["peaks"]], new.names = paste0("b_", cells))
  expect_equal(Cells(Fragments(res)[[1]]), paste0("b_", cells))
})

test_that("merge hashes each fragment file once and keeps cell names", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath2 <- copy_fragments()
  withr::defer(unlink(c(fpath2, paste0(fpath2, ".tbi"))))
  o1 <- atac_small
  Fragments(o1) <- CreateFragmentObject(
    path = fpath, cells = colnames(o1),
    validate.fragments = FALSE, verbose = FALSE
  )
  o2 <- atac_small
  Fragments(o2) <- CreateFragmentObject(
    path = fpath2, cells = colnames(o2),
    validate.fragments = FALSE, verbose = FALSE
  )
  n.hash <- 0
  validate.hash <- ValidateHash
  local_mocked_bindings(
    ValidateHash = function(...) {
      n.hash <<- n.hash + 1
      validate.hash(...)
    }
  )
  merged <- merge(o1, o2, add.cell.ids = c("x", "y"))
  expect_equal(n.hash, 2)
  frags <- Fragments(merged)
  expect_equal(length(frags), 2)
  expect_equal(Cells(frags[[1]]), paste0("x_", colnames(atac_small)))
  expect_equal(Cells(frags[[2]]), paste0("y_", colnames(atac_small)))
  expect_setequal(unlist(lapply(frags, Cells)), colnames(merged))
})

test_that("RenameCells drops fragment cells that are not in the assay", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  obj <- atac_small[["peaks"]]
  cells <- colnames(obj)
  # store a fragment object holding an extra cell, bypassing Fragments<-
  frag.cells <- c(cells, "extra")
  names(frag.cells) <- frag.cells
  methods::slot(obj, "fragments") <- list(CreateFragmentObject(
    path = fpath, cells = frag.cells,
    validate.fragments = FALSE, verbose = FALSE
  ))
  res <- RenameCells(obj, new.names = paste0("a_", cells))
  expect_equal(Cells(Fragments(res)[[1]]), paste0("a_", cells))
})

test_that("Fragments<- errors when the fragment file has changed", {
  fpath <- copy_fragments()
  withr::defer(unlink(c(fpath, paste0(fpath, ".tbi"))))
  frags <- CreateFragmentObject(
    path = fpath, cells = colnames(atac_small),
    validate.fragments = FALSE, verbose = FALSE
  )
  obj <- atac_small
  cat("x\n", file = fpath, append = TRUE)
  expect_error(Fragments(obj) <- frags, regexp = "Invalid Fragment object")
  file.remove(fpath)
  expect_error(Fragments(obj) <- frags, regexp = "Invalid Fragment object")
})

test_that("SetAssayData sets split and user-defined data layers", {
  objs <- SplitLayerObjects()
  assay <- objs$split[["peaks"]]
  new.counts <- LayerData(object = assay, layer = "counts.1") * 2
  res <- SetAssayData(object = assay, layer = "counts.1", new.data = new.counts)
  expect_identical(
    object = Layers(object = res), expected = Layers(object = assay)
  )
  expect_identical(
    object = LayerData(object = res, layer = "counts.1"),
    expected = new.counts
  )
  expect_identical(
    object = LayerData(object = res, layer = "counts.2"),
    expected = LayerData(object = assay, layer = "counts.2")
  )
  # through the Seurat object
  new.counts <- LayerData(object = assay, layer = "counts.2") * 3
  obj <- SetAssayData(
    object = objs$split, assay = "peaks", layer = "counts.2",
    new.data = new.counts
  )
  expect_identical(
    object = LayerData(object = obj[["peaks"]], layer = "counts.2"),
    expected = new.counts
  )
  # a user-defined layer name on a joined assay
  joined <- objs$joined[["peaks"]]
  res <- SetAssayData(
    object = joined, layer = "mylayer",
    new.data = LayerData(object = joined, layer = "counts")
  )
  expect_true("mylayer" %in% Layers(object = res))
  expect_s4_class(object = res, class = "GRangesAssay")
  # Signac-specific layers
  res <- SetAssayData(
    object = joined, layer = "ranges", new.data = granges(x = joined)
  )
  expect_identical(object = granges(x = res), expected = granges(x = joined))
  expect_error(
    object = SetAssayData(object = joined, layer = "ranges", new.data = 1),
    regexp = "Must provide a GRanges object"
  )
  expect_error(
    object = SetAssayData(object = joined, layer = "annotation", new.data = 1),
    regexp = "Must provide a GRanges object"
  )
})

test_that("as.GRangesAssay renames motif rows and keeps genome for v1 assays", {
  old <- atac_small_old[["peaks"]]
  res <- as.GRangesAssay(old)
  expect_true(all(rownames(Motifs(res)) %in% rownames(res)))
  expect_equal(nrow(Motifs(res)), nrow(res))
  sub <- suppressWarnings(subset(res, features = rownames(res)[1:10]))
  expect_equal(rownames(Motifs(sub)), rownames(res)[1:10])
  # genome from the old seqinfo slot
  expect_equal(unique(genome(res)), "hg19")
  expect_equal(
    seqlengths(res)[["chr1"]],
    seqlengths(old@seqinfo)[["chr1"]]
  )

  # a stored seqinfo that does not cover the ranges is ignored, even with the
  # same number of sequences, so chromosomes are never renamed
  old.seqs <- unique(as.character(seqnames(old@ranges)))
  bad <- old
  bad@seqinfo <- Seqinfo(
    seqnames = paste0(old.seqs, "_other"), genome = "hg19"
  )
  expect_warning(res <- as.GRangesAssay(bad), regexp = "seqinfo")
  expect_equal(
    as.character(seqnames(granges(res))),
    as.character(seqnames(old@ranges))
  )
  expect_equal(rownames(res), as.character(granges(res)))
})

test_that("v1 objects with a missing fragment file can be upgraded", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  hash <- unname(tools::md5sum(c(fpath, paste0(fpath, ".tbi"))))
  old.frag <- new(
    Class = "Fragment",
    path = file.path(tempdir(), "moved", "fragments.tsv.gz"),
    hash = hash,
    cells = stats::setNames(cells, cells)
  )
  expect_warning(new.frag <- as.Fragment2(old.frag), regexp = "UpdatePath")
  expect_s4_class(new.frag, "Fragment2")
  # a fragment file that exists but has no index gets a different message
  unindexed <- tempfile(fileext = ".tsv.gz")
  file.copy(from = fpath, to = unindexed)
  unindexed.frag <- old.frag
  unindexed.frag@path <- unindexed
  expect_warning(as.Fragment2(unindexed.frag), regexp = "not indexed")
  # the path can be updated after the upgrade
  updated <- UpdatePath(object = new.frag, new.path = fpath, verbose = FALSE)
  expect_equal(
    GetFragmentData(updated, "file.path"),
    normalizePath(fpath)
  )

  old <- atac_small_old[["peaks"]]
  old@fragments <- list(old.frag)
  expect_warning(res <- as.GRangesAssay(old), regexp = "UpdatePath")
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells)
})

test_that("fragment lists sharing a file keep cell names when named", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  f1 <- CreateFragmentObject(
    path = fpath, cells = cells[1:50],
    validate.fragments = FALSE, verbose = FALSE
  )
  f2 <- CreateFragmentObject(
    path = fpath, cells = cells[51:100],
    validate.fragments = FALSE, verbose = FALSE
  )
  res <- SetAssayData(
    atac_small[["peaks"]], layer = "fragments",
    new.data = list(a = f1, b = f2)
  )
  expect_equal(length(Fragments(res)), 1)
  expect_setequal(Cells(Fragments(res)[[1]]), cells)

  counts <- LayerData(atac_small, layer = "counts", assay = "peaks")
  res <- CreateGRangesAssay(
    counts = counts, fragments = list(a = f1, b = f2), verbose = FALSE
  )
  expect_setequal(Cells(Fragments(res)[[1]]), cells)
})

test_that("Annotation<- NULL removes the annotation", {
  pk <- atac_small[["peaks"]]
  Annotation(pk) <- NULL
  expect_null(Annotation(pk))
  pk <- SetAssayData(
    atac_small[["peaks"]], layer = "annotation", new.data = NULL
  )
  expect_null(Annotation(pk))
  obj <- atac_small
  Annotation(obj) <- NULL
  expect_null(Annotation(obj))
})

test_that("CreateGRangesAssay replaces underscores in counts and data", {
  gr <- GRanges(
    seqnames = c(
      "chr1_KI270706v1_random", "chr1", "chr1", "chr2",
      "chr1_KI270706v1_random"
    ),
    ranges = IRanges(
      start = c(100, 300, 500, 1, 1000),
      end = c(200, 400, 600, 50, 2000)
    )
  )
  m <- matrix(
    data = rep(1:4, length.out = 100), nrow = 5,
    dimnames = list(as.character(gr), paste0("c", 1:20))
  )
  # counts and data share the same feature names
  res <- suppressWarnings(
    CreateChromatinAssay5(counts = m, data = m, verbose = FALSE)
  )
  expect_equal(dim(res), c(5, 20))
  expect_warning(
    res <- CreateGRangesAssay(
      counts = m, data = m, ranges = gr, verbose = FALSE
    ),
    regexp = "underscores"
  )
  expect_equal(dim(res), c(5, 20))
  expect_equal(granges(res), gr)

  # data only, with counts = NULL
  res <- suppressWarnings(
    CreateGRangesAssay(counts = NULL, data = m, ranges = gr, verbose = FALSE)
  )
  expect_equal(dim(res), c(5, 20))
  expect_equal(granges(res), gr)

  # a list of matrices with ranges
  res <- suppressWarnings(CreateGRangesAssay(
    counts = list(a = m[, 1:10], b = m[, 11:20]),
    ranges = gr,
    verbose = FALSE
  ))
  expect_equal(dim(res), c(5, 20))
  expect_true(all(c("counts.a", "counts.b") %in% Layers(res)))
  expect_equal(granges(res), gr)

  # ranges that do not match the input features error
  expect_error(
    suppressWarnings(
      CreateGRangesAssay(counts = m, ranges = gr[1:4], verbose = FALSE)
    ),
    regexp = "does not match"
  )
})

test_that("subset keeps fragments and RegionAggregation in sync with cells", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  cells <- colnames(atac_small)
  pk <- atac_small[["peaks"]]
  Fragments(pk) <- CreateFragmentObject(
    path = fpath, cells = cells, validate.fragments = FALSE, verbose = FALSE
  )
  ra <- CreateRegionAggregationObject(
    mat = matrix(1, 100, 11),
    regions = GRanges("chr1", IRanges(1, 1)),
    upstream = 5, downstream = 5, name = "TF", cells = cells
  )
  methods::slot(pk, "region.aggregation") <- list(ra)

  # selecting layers removes the cells held only in the other layers
  sp <- SplitAssayInterleaved(assay = pk)
  res <- suppressWarnings(subset(sp, layers = c("counts.x", "data.x")))
  expect_equal(ncol(res), 50)
  expect_setequal(Cells(Fragments(res)[[1]]), colnames(res))
  expect_setequal(slot(RegionAggr(res)[[1]], "cells"), colnames(res))

  # an empty cell selection keeps every cell, as in SeuratObject
  res <- subset(pk, cells = rep(FALSE, ncol(pk)))
  expect_equal(ncol(res), ncol(pk))
  expect_equal(length(RegionAggr(res)), 1)
  expect_equal(slot(RegionAggr(res)[[1]], "cells"), cells)
  expect_setequal(Cells(Fragments(res)[[1]]), cells)

  # out-of-range numeric indices are dropped
  res <- suppressWarnings(subset(pk, cells = c(1, 200)))
  expect_equal(colnames(res), cells[1])
  expect_equal(slot(RegionAggr(res)[[1]], "cells"), cells[1])
  expect_equal(Cells(Fragments(res)[[1]]), cells[1])

  # a numeric selection that is entirely out of range keeps every cell
  res <- suppressWarnings(subset(pk, cells = 200:210))
  expect_equal(ncol(res), ncol(pk))
  expect_equal(slot(RegionAggr(res)[[1]], "cells"), cells)
  expect_setequal(Cells(Fragments(res)[[1]]), cells)
})

test_that("subset keeps motifs in sync when only layers change features", {
  fnames <- paste0("chr1:", seq(1, 5001, 1000), "-", seq(500, 5500, 1000))
  m <- matrix(
    data = rep(1:4, length.out = 60), nrow = 6,
    dimnames = list(fnames, paste0("c", 1:10))
  )
  # the second layer holds one feature that is not in the first layer
  assay <- CreateChromatinAssay5(
    counts = list(a = m[1:5, 1:5], b = m[, 6:10]), verbose = FALSE
  )
  motif.data <- Matrix::Matrix(
    data = 1, nrow = 6, ncol = 2, sparse = TRUE,
    dimnames = list(fnames, c("M1", "M2"))
  )
  Motifs(assay) <- CreateMotifObject(data = motif.data)
  res <- suppressWarnings(subset(assay, layers = "counts.a"))
  expect_equal(nrow(res), 5)
  expect_equal(rownames(Motifs(res)), rownames(res))
})

# RegionAggregation, Motif and Fragment methods --------------------------------

# a RegionAggregation object named TF1 for the given cells
make_tf1_agg <- function(
  cells,
  upstream = 5L,
  regions = GRanges("chr1", IRanges(100, 100))
) {
  ncols <- upstream + 5L + width(x = regions)[1]
  mat <- matrix(
    1, nrow = length(cells), ncol = ncols, dimnames = list(cells, NULL)
  )
  CreateRegionAggregationObject(
    mat = mat, regions = regions,
    upstream = upstream, downstream = 5L, name = "TF1"
  )
}

test_that("overwrite = TRUE keeps every same-name object in new.data", {
  obj <- SetAssayData(
    object = atac_small[["peaks"]],
    layer = "region.aggregation",
    new.data = make_tf1_agg(cells = c("c1", "c2"))
  )
  # two incompatible TF1 objects, which cannot be merged into one
  new.data <- list(
    make_tf1_agg(cells = "c3"),
    make_tf1_agg(cells = "c4", upstream = 6L)
  )
  expect_warning(
    obj <- SetAssayData(
      object = obj, layer = "region.aggregation",
      new.data = new.data, overwrite = TRUE
    ),
    regexp = "Overwriting RegionAggregation for 'TF1'"
  )
  ragg <- RegionAggr(object = obj)
  expect_length(ragg, 2)
  expect_setequal(
    unlist(x = lapply(X = ragg, FUN = function(x) x@cells)), c("c3", "c4")
  )
})

test_that("SetAssayData rejects same-name RegionAggregation of another width", {
  obj <- SetAssayData(
    object = atac_small[["peaks"]],
    layer = "region.aggregation",
    new.data = make_tf1_agg(cells = c("c1", "c2"))
  )
  wide <- make_tf1_agg(
    cells = "c3", regions = GRanges("chr1", IRanges(100, 101))
  )
  expect_error(
    SetAssayData(object = obj, layer = "region.aggregation", new.data = wide),
    regexp = "different widths"
  )
})

test_that("SetAssayData reports invalid fragments and region aggregations", {
  obj <- atac_small[["peaks"]]
  expect_error(
    SetAssayData(object = obj, layer = "fragments", new.data = "a"),
    regexp = "not a Fragment object"
  )
  expect_error(
    SetAssayData(
      object = obj, layer = "region.aggregation", new.data = matrix(1)
    ),
    regexp = "not a RegionAggregation object"
  )
  # NULL removes the fragment objects
  obj <- SetAssayData(object = obj, layer = "fragments", new.data = NULL)
  expect_length(Fragments(object = obj), 0)
})

test_that("Fragment objects without cell information survive subsetting", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_identical(subset(x = frags), frags)
  expect_identical(subset(x = frags, cells = "AAAC"), frags)
  # cells = NULL keeps every cell of a fragment object with cell information
  frags.cells <- make_fragments()
  expect_identical(subset(x = frags.cells), frags.cells)
  obj <- SetAssayData(
    object = atac_small[["peaks"]], layer = "fragments", new.data = frags
  )
  obj <- suppressWarnings(subset(x = obj, cells = colnames(x = obj)[1:10]))
  expect_length(Fragments(object = obj), 1)
})

test_that("subset of Fragment and RegionAggregation leaves cells unmodified", {
  cells <- colnames(x = atac_small)[1:5]
  cells.before <- cells
  invisible(subset(x = make_fragments(), cells = cells))
  expect_identical(cells, cells.before)
  expect_null(attributes(x = cells))
  agg.cells <- "c1"
  invisible(subset(x = make_tf1_agg(cells = c("c1", "c2")), cells = agg.cells))
  expect_null(attributes(x = agg.cells))
})

test_that("CreateMotifObject checks motif names against the data matrix", {
  pwm <- list(M1 = matrix(0.25, 4, 4), M2 = matrix(0.25, 4, 4))
  # data matrix without column names
  mat <- matrix(0, 2, 2, dimnames = list(c("p1", "p2"), NULL))
  expect_error(
    CreateMotifObject(data = mat, pwm = pwm),
    regexp = "inconsistent"
  )
  mat <- matrix(0, 2, 2, dimnames = list(c("p1", "p2"), c("M1", "M2")))
  # an empty PWM list is accepted
  expect_s4_class(CreateMotifObject(data = mat, pwm = list()), "Motif")
  # motif names can be given without PWMs
  m <- CreateMotifObject(data = mat, motif.names = list(M1 = "a", M2 = "b"))
  expect_equal(
    GetMotifData(object = m, slot = "motif.names"), list(M1 = "a", M2 = "b")
  )
  expect_error(
    CreateMotifObject(data = mat, motif.names = list(M1 = "a")),
    regexp = "does not match the number of motifs"
  )
})

test_that("CreateMotifObject keeps user motif names for a PFMatrixList", {
  skip_if_not_installed("TFBSTools")
  pfm.mat <- matrix(1L, 4, 4, dimnames = list(c("A", "C", "G", "T")))
  pfm <- TFBSTools::PFMatrixList(
    TFBSTools::PFMatrix(ID = "M1", name = "n1", profileMatrix = pfm.mat),
    TFBSTools::PFMatrix(ID = "M2", name = "n2", profileMatrix = pfm.mat),
    use.names = TRUE
  )
  mat <- matrix(0, 2, 2, dimnames = list(c("p1", "p2"), c("M1", "M2")))
  m <- CreateMotifObject(
    data = mat, pwm = pfm, motif.names = list(M1 = "user1", M2 = "user2")
  )
  expect_equal(
    GetMotifData(object = m, slot = "motif.names"),
    list(M1 = "user1", M2 = "user2")
  )
  # names stored in the PFMatrixList are used when none are given
  m <- CreateMotifObject(data = mat, pwm = pfm)
  expect_equal(
    GetMotifData(object = m, slot = "motif.names"),
    list(M1 = "n1", M2 = "n2")
  )
})

test_that("[ subsets PWM-only Motif objects by position and logical", {
  pwm <- list(M1 = matrix(0.25, 4, 4), M2 = matrix(0.25, 4, 4))
  m <- CreateMotifObject(pwm = pwm)
  expect_equal(names(GetMotifData(object = m[, 2], slot = "pwm")), "M2")
  expect_equal(
    names(GetMotifData(object = m[, c(TRUE, FALSE)], slot = "pwm")), "M1"
  )
  expect_error(m[, TRUE], regexp = "subset motifs")
  # motifs with a data matrix
  motifs <- GetAssayData(object = atac_small[["peaks"]], layer = "motifs")
  sub <- motifs[1:5, 1:3]
  expect_equal(dim(x = sub), c(5L, 3L))
  expect_equal(colnames(x = sub), colnames(x = motifs)[1:3])
  expect_equal(dim(x = motifs[1:5, ]), c(5L, ncol(x = motifs)))
})

test_that("RenameCells.RegionAggregation rejects duplicated or NA names", {
  agg <- make_tf1_agg(cells = c("c1", "c2"))
  expect_error(
    RenameCells(object = agg, new.names = c(c1 = "x", c2 = "x")),
    regexp = "duplicated"
  )
  expect_error(
    RenameCells(object = agg, new.names = c(c1 = NA, c2 = "y")),
    regexp = "NA"
  )
  renamed <- RenameCells(object = agg, new.names = c(c1 = "x", c2 = "y"))
  expect_equal(renamed@cells, c("x", "y"))
})

test_that("RegionAggregation validity rejects a malformed upstream", {
  make <- function(upstream) {
    new(
      Class = "RegionAggregation",
      matrix = matrix(0, 1, 11),
      regions = GRanges("chr1", IRanges(100, 100)),
      upstream = upstream,
      downstream = 5L,
      name = "TF1",
      expected = rep(1, 11),
      cells = "c1"
    )
  }
  for (bad in list(integer(0), NA_integer_, c(5L, 5L))) {
    expect_error(make(upstream = bad), regexp = "single non-missing integer")
  }
  expect_s4_class(make(upstream = 5L), "RegionAggregation")
})

test_that("SetMotifData.Motif validates the modified object", {
  motifs <- GetAssayData(object = atac_small[["peaks"]], layer = "motifs")
  expect_error(
    SetMotifData(object = motifs, slot = "positions", new.data = list(1, 2)),
    regexp = "GRanges"
  )
})

test_that("Fragment2 validity rejects malformed cell information", {
  expect_error(
    new(
      Class = "Fragment2", file.path = "a", file.index = "b", hash = "c",
      cells = c("a", "b"), seqlevels = NULL
    ),
    regexp = "named vector"
  )
  expect_error(
    new(
      Class = "Fragment2", file.path = "a", file.index = "b", hash = "c",
      cells = c(x = "a", x = "b"), seqlevels = NULL
    ),
    regexp = "only once"
  )
  expect_s4_class(
    new(
      Class = "Fragment2", file.path = "a", file.index = "b", hash = "c",
      cells = c(x = "a", y = "b"), seqlevels = NULL
    ),
    "Fragment2"
  )
})

test_that("CheckBias accepts a complete hexamer vector", {
  hexamers <- do.call(
    what = paste0,
    args = expand.grid(rep(x = list(c("A", "C", "G", "T")), 6))
  )
  bias <- setNames(rep(1, 4096), hexamers)
  expect_null(Signac:::CheckBias(bias = bias))
  expect_match(Signac:::CheckBias(bias = bias[-1]), regexp = "each hexamer")
})

test_that("merge of GRangesAssays warns only when feature sets differ", {
  a <- atac_small[["peaks"]]
  expect_no_warning(
    m <- merge(x = a, y = a, add.cell.ids = c("a", "b"))
  )
  a.sub <- suppressWarnings(
    expr = subset(x = a, features = rownames(x = a)[1:50])
  )
  expect_warning(
    merge(x = a.sub, y = a, add.cell.ids = c("a", "b")),
    regexp = "different feature sets"
  )
})
