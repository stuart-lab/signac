library(GenomicRanges)
library(SeuratObject)

setup_obj_frag <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, cells = colnames(atac_small),
    tolerance = 0.5, verbose = FALSE
  )
  obj <- atac_small
  Fragments(obj) <- frags
  Idents(obj) <- "cluster"
  obj
}

# RegionMatrix -----------------------------------------------------------------

test_that("RegionMatrix produces expected matrix structure", {
  obj <- setup_obj_frag()
  regions <- head(granges(obj), 5)
  rm <- RegionMatrix(
    object = obj, regions = regions,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_named(rm, c("matrix", "parameters"))
  expect_equal(rm$parameters$upstream, 100)
  expect_equal(rm$parameters$downstream, 100)
  # one matrix per group identity
  expect_setequal(
    names(rm$matrix),
    as.character(unique(Idents(obj)))
  )
  # matrix dimensions: nrow = regions, ncol = upstream + downstream + 1
  for (m in rm$matrix) {
    expect_equal(dim(m), c(length(regions), 201))
  }
})

test_that("RegionMatrix tolerates regions on absent chromosomes", {
  obj <- setup_obj_frag()
  real <- head(granges(obj), 3)
  absent <- GRanges("chrZZ", IRanges(1000, 2000))
  regions <- suppressWarnings(c(real, absent))

  expect_warning(
    rm <- RegionMatrix(
      object = obj, regions = regions,
      upstream = 100, downstream = 100, verbose = FALSE
    ),
    regexp = "not present in the fragment file"
  )
  # the absent region is still a row, filled with zeros
  for (m in rm$matrix) {
    expect_equal(dim(m), c(4, 201))
    expect_equal(sum(m[4, ]), 0)
  }
  # rows for the real regions are unchanged relative to quantifying them alone
  rm.real <- RegionMatrix(
    object = obj, regions = real,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  for (grp in names(rm$matrix)) {
    expect_equal(rm$matrix[[grp]][1:3, ], rm.real$matrix[[grp]])
  }
})

test_that("RegionMatrix counts insertions at the window edges", {
  obj <- setup_obj_frag()
  region <- GRanges("chr1", IRanges(start = 181348, end = 181348))
  rm <- RegionMatrix(
    object = obj, regions = region,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_equal(sum(sapply(rm$matrix, sum)), 1)

  # the matrix total equals a brute-force count of insertion sites in the
  # window, for a window with a fully-contained fragment as well
  region2 <- GRanges("chr1", IRanges(start = 10000, end = 10000))
  rm2 <- RegionMatrix(
    object = obj, regions = region2,
    upstream = 300, downstream = 300, verbose = FALSE
  )
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  d <- read.table(
    gzfile(fpath), sep = "\t",
    col.names = c("chr", "start", "end", "cb", "n")
  )
  d <- d[d$cb %in% colnames(atac_small) & d$chr == "chr1", ]
  win.start <- 10000 - 300
  # insertions are at base raw + 1; column 1 is base win.start
  in.window <- function(p) sum((p + 1 - win.start + 1) >= 1 & (p + 1 - win.start + 1) <= 601)
  expect_equal(
    sum(sapply(rm2$matrix, sum)),
    in.window(d$start) + in.window(d$end)
  )
})

test_that("RegionMatrix errors when no fragments", {
  expect_error(
    RegionMatrix(
      object = atac_small,
      regions = head(granges(atac_small), 5),
      upstream = 100, downstream = 100, verbose = FALSE
    ),
    regexp = "No fragment files present in assay"
  )
})

test_that("RegionMatrix errors on Assay5 (non ChromatinAssay5)", {
  obj <- atac_small
  obj[["normal"]] <- SeuratObject::CreateAssay5Object(
    counts = as(matrix(0, 3, ncol(atac_small),
      dimnames = list(c("a", "b", "c"), colnames(atac_small))), "CsparseMatrix")
  )
  expect_error(
    RegionMatrix(
      object = obj, regions = head(granges(obj), 5),
      assay = "normal", verbose = FALSE
    ),
    regexp = "ChromatinAssay5"
  )
})

test_that("RegionMatrix.default validates list of Fragment objects", {
  expect_error(
    RegionMatrix(
      object = list("not_a_fragment"),
      regions = GRanges("chr1", IRanges(1, 1)),
      verbose = FALSE
    ),
    regexp = "Fragment objects"
  )
})

# RegionPlot -------------------------------------------------------------------

test_that("RegionPlot returns ggplot built from RegionMatrix output", {
  obj <- setup_obj_frag()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 5),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  p <- RegionPlot(object = rm, window = 10)
  expect_s3_class(p, "ggplot")
  expect_gt(length(p$layers), 0)
  # plot data covers the user-requested window range
  expect_setequal(
    unique(p$data$group),
    names(rm$matrix)
  )
})

# RegionHeatmap ----------------------------------------------------------------

test_that("RegionHeatmap returns plot with normalize = TRUE", {
  obj <- setup_obj_frag()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 5),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  p <- RegionHeatmap(
    object = rm,
    upstream = 50, downstream = 50, window = 10, min.counts = 0
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))

  # normalize divides each group's matrix by its cell count: verify the
  # plotted values are scaled by cells-per-group relative to normalize = FALSE.
  # max.cutoff = NA disables the per-plot quantile clipping so the comparison
  # is exact.
  pn <- RegionHeatmap(
    object = rm, upstream = 50, downstream = 50, window = 10,
    min.counts = 0, normalize = TRUE, max.cutoff = NA
  )
  pu <- RegionHeatmap(
    object = rm, upstream = 50, downstream = 50, window = 10,
    min.counts = 0, normalize = FALSE, max.cutoff = NA
  )
  dn <- pn[[1]]$data
  du <- pu[[1]]$data
  # there should be at least one nonzero, normalized value to compare
  expect_gt(sum(dn$value > 0), 0)
  merged <- merge(
    du, dn,
    by = c("bin", "name", "group"), suffixes = c(".u", ".n")
  )
  merged <- merged[merged$value.n != 0, ]
  expect_gt(nrow(merged), 0)
  # unnormalized / normalized should equal the number of cells in each group
  expected.factor <- as.numeric(rm$parameters$cells[merged$group])
  expect_equal(merged$value.u / merged$value.n, expected.factor)
  # normalized values are strictly smaller (every group has > 1 cell here)
  expect_lt(max(dn$value), max(du$value))
})

test_that("RegionHeatmap with normalize = FALSE", {
  obj <- setup_obj_frag()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 5),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  p <- RegionHeatmap(
    object = rm,
    upstream = 50, downstream = 50, window = 10,
    min.counts = 0, normalize = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

# H6/H7 regression tests: coincident-insertion counting and strand mirroring
# Build a small bgzipped + tabix-indexed fragment file from a data frame of
# fragment coordinates (chr, start, end), all assigned to one cell.
make_indexed_fragments <- function(starts, ends) {
  frag_df <- data.frame(
    chr = "chr1", start = starts, end = ends, bc = "cell1", n = 1
  )
  frag_df <- frag_df[order(frag_df$start), ]
  tsv <- tempfile(fileext = ".tsv")
  write.table(
    x = frag_df, file = tsv, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )
  gz <- tempfile(fileext = ".tsv.gz")
  Rsamtools::bgzip(file = tsv, dest = gz, overwrite = TRUE)
  invisible(Rsamtools::indexTabix(file = gz, format = "bed"))
  unlink(tsv)
  CreateFragmentObject(
    path = gz, cells = c(cell1 = "cell1"), validate = FALSE, verbose = FALSE
  )
}

region_matrix <- function(frags, strand) {
  region <- GenomicRanges::GRanges(
    seqnames = "chr1", ranges = IRanges::IRanges(start = 5000, end = 5000),
    strand = strand
  )
  RegionMatrix(
    object = frags, regions = region, group.by = c(cell1 = "a"),
    upstream = 1000, downstream = 1000, verbose = FALSE
  )$matrix$a
}

test_that("RegionMatrix sums coincident Tn5 insertions", {
  # two fragments share start 4500; all positions lie within the region
  frags <- make_indexed_fragments(
    starts = c(4500, 4500, 4900, 5200, 5500),
    ends = c(4600, 4700, 5100, 5300, 5800)
  )
  plus <- region_matrix(frags, "+")
  minus <- region_matrix(frags, "-")

  # 5 fragments x 2 ends = 10 insertions; the shared start must be counted
  # twice (a vectorised increment collapses duplicates to give 9 / max 1)
  expect_equal(sum(plus), 10)
  expect_equal(max(plus), 2)
  expect_equal(sum(minus), 10)
  expect_equal(max(minus), 2)
})

test_that("RegionMatrix keeps + and - strands centre-aligned", {
  # insertion positions symmetric about the region centre (5000): a correct,
  # centre-aligned strand reversal maps this set onto itself, so the plus and
  # minus matrices must be identical. Raw coordinates are one less than the
  # insertion base (raw + 1), so bases 4500, 4800, 5200 and 5500 are used
  frags <- make_indexed_fragments(
    starts = c(4499, 4799),
    ends = c(5499, 5199)
  )
  plus <- region_matrix(frags, "+")
  minus <- region_matrix(frags, "-")
  expect_equal(minus, plus)
})

test_that("RegionMatrix returns sparse matrices matching a direct count", {
  obj <- setup_obj_frag()
  regions <- GRanges(
    seqnames = "chr1",
    ranges = IRanges(start = c(10000, 180000, 181348, 600000), width = 1),
    strand = c("+", "-", "+", "-")
  )
  up <- 300
  down <- 200
  rm <- RegionMatrix(
    object = obj, regions = regions,
    upstream = up, downstream = down, verbose = FALSE
  )
  expect_gt(sum(sapply(rm$matrix, sum)), 0)
  for (grp in names(rm$matrix)) {
    expect_s4_class(rm$matrix[[grp]], "dgCMatrix")
    expect_equal(dim(rm$matrix[[grp]]), c(length(regions), up + down + 1))
  }

  # brute-force count: each fragment end is an insertion at base raw + 1,
  # columns run 5' to 3' in the orientation of the region
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  d <- read.table(
    gzfile(fpath), sep = "\t",
    col.names = c("chr", "start", "end", "cb", "n")
  )
  groups <- Idents(obj)
  d <- d[d$chr == "chr1" & d$cb %in% names(groups), ]
  for (grp in names(rm$matrix)) {
    dg <- d[groups[d$cb] == grp, ]
    ins <- c(dg$start, dg$end) + 1
    expected <- matrix(0, nrow = length(regions), ncol = up + down + 1)
    for (r in seq_along(regions)) {
      centre <- start(regions[r])
      if (as.character(strand(regions[r])) == "+") {
        col <- ins - (centre - up) + 1
      } else {
        col <- (centre + up) - ins + 1
      }
      col <- col[col >= 1 & col <= ncol(expected)]
      expected[r, ] <- tabulate(col, nbins = ncol(expected))
    }
    expect_equal(as.matrix(rm$matrix[[grp]]), expected, ignore_attr = TRUE)
  }
})

test_that("RegionMatrix gives an all-zero numeric matrix for a group with no insertions", {
  frags <- make_indexed_fragments(starts = 4500, ends = 4600)
  region <- GRanges("chr1", IRanges(start = 50000, width = 1), strand = "+")
  rm <- RegionMatrix(
    object = frags, regions = region, group.by = c(cell1 = "a"),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_s4_class(rm$matrix$a, "dgCMatrix")
  expect_equal(sum(rm$matrix$a), 0)
})

test_that("RegionMatrix counts an end insertion on the first base of the window", {
  # insertions are at base raw + 1, so this fragment has insertions at bases
  # 3001 and 4000. The fragment itself ends one base before the window, which
  # for a region at 5000 with 1000 bp either side starts at 4000
  frags <- make_indexed_fragments(starts = 3000, ends = 3999)
  plus <- region_matrix(frags, "+")
  minus <- region_matrix(frags, "-")
  expect_equal(sum(plus), 1)
  expect_equal(plus[1, 1], 1)
  expect_equal(sum(minus), 1)
  # on the minus strand the first base of the window is the last column
  expect_equal(minus[1, ncol(minus)], 1)
})

test_that("RegionMatrix keeps column alignment for windows at the contig start", {
  # insertions at bases 1, 51, 100 and 301
  frags <- make_indexed_fragments(starts = c(0, 99), ends = c(50, 300))
  for (s in c("+", "-")) {
    region <- GRanges("chr1", IRanges(start = 100, width = 1), strand = s)
    m <- RegionMatrix(
      object = frags, regions = region, group.by = c(cell1 = "a"),
      upstream = 200, downstream = 150, verbose = FALSE
    )$matrix$a
    expect_equal(dim(m), c(1, 351))
    ins <- c(1, 51, 100, 301)
    # + strand: column 1 is base 100 - 200 = -100
    # - strand: column 1 is base 100 + 200 = 300, running 3' to 5'
    if (s == "+") {
      col <- ins - (100 - 200) + 1
    } else {
      col <- (100 + 200) - ins + 1
    }
    col <- col[col >= 1 & col <= 351]
    expected <- tabulate(col, nbins = 351)
    expect_equal(as.vector(m[1, ]), expected)
  }
})

test_that("RegionMatrix uses only assay cells in a multimodal object", {
  obj <- setup_obj_frag()
  regions <- head(granges(obj), 5)
  # the chromatin assay holds fewer cells than the Seurat object
  cells.atac <- colnames(obj)[1:50]
  multi <- CreateSeuratObject(
    counts = LayerData(obj, assay = "peaks", layer = "counts"),
    assay = "RNA"
  )
  # SeuratObject warns that the new assay holds different cells
  suppressWarnings(
    multi[["peaks"]] <- subset(obj[["peaks"]], cells = cells.atac)
  )
  Idents(multi) <- Idents(obj)
  rm <- RegionMatrix(
    object = multi, regions = regions, assay = "peaks",
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expected <- table(Idents(obj)[cells.atac])
  expect_equal(
    as.vector(rm$parameters$cells[names(expected)]),
    as.vector(expected)
  )
})

test_that("RegionMatrix on an assay without group.by uses one group", {
  obj <- setup_obj_frag()
  regions <- head(granges(obj), 5)
  rm.assay <- RegionMatrix(
    object = obj[["peaks"]], regions = regions,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_named(rm.assay$matrix, "all")
  expect_equal(rm.assay$parameters$cells[["all"]], ncol(obj))
  rm.obj <- RegionMatrix(
    object = obj, regions = regions,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_equal(
    sum(rm.assay$matrix$all),
    sum(sapply(rm.obj$matrix, sum))
  )
})

test_that("RegionMatrix on a list of Fragment objects requires group.by", {
  obj <- setup_obj_frag()
  expect_error(
    RegionMatrix(
      object = Fragments(obj), regions = head(granges(obj), 5),
      upstream = 100, downstream = 100, verbose = FALSE
    ),
    "group.by must be supplied"
  )
})

test_that("RegionMatrix counts reads for a fragment object without cells", {
  obj <- setup_obj_frag()
  regions <- head(granges(obj), 5)
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags.nocells <- CreateFragmentObject(
    path = fpath, tolerance = 0.5, verbose = FALSE
  )
  expect_null(GetFragmentData(frags.nocells, slot = "cells"))
  groups <- Idents(obj)
  rm.nocells <- RegionMatrix(
    object = frags.nocells, regions = regions, group.by = groups,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  # file barcodes match the cell names, so counts match those with a cell map
  rm.cells <- RegionMatrix(
    object = obj, regions = regions,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_gt(sum(sapply(rm.nocells$matrix, sum)), 0)
  for (grp in names(rm.cells$matrix)) {
    expect_equal(rm.nocells$matrix[[grp]], rm.cells$matrix[[grp]])
  }
})

test_that("RegionHeatmap filters and orders regions on the plotted window", {
  obj <- setup_obj_frag()
  regions <- head(granges(obj), 20)
  rm <- RegionMatrix(
    object = obj, regions = regions,
    upstream = 100, downstream = 100, verbose = FALSE
  )
  # counts within the central 21 bases (columns 91 to 111)
  window.counts <- Reduce(`+`, lapply(rm$matrix, function(m) {
    Matrix::rowSums(m[, 91:111, drop = FALSE])
  }))
  full.counts <- Reduce(`+`, lapply(rm$matrix, Matrix::rowSums))
  # some regions have counts in the flanks but none in the window
  expect_gt(sum(full.counts >= 1), sum(window.counts >= 1))
  p <- RegionHeatmap(
    object = rm, upstream = 10, downstream = 10, window = 1, min.counts = 1,
    max.cutoff = NA
  )
  expect_equal(
    length(unique(p[[1]]$data$name)),
    sum(window.counts >= 1)
  )
})

test_that("RegionHeatmap and RegionPlot check window, counts and group.order", {
  obj <- setup_obj_frag()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 5),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_error(
    RegionHeatmap(object = rm, min.counts = 1e6),
    regexp = "No regions have at least min.counts"
  )
  expect_error(
    RegionHeatmap(object = rm, window = 500),
    regexp = "window must be a single number between 1"
  )
  expect_error(
    RegionPlot(object = rm, window = 500),
    regexp = "window must be a single number between 1"
  )
  # a mistyped group is not turned into NA
  groups <- names(rm$matrix)
  bad.order <- c(groups[[1]], "not_a_group")
  expect_warning(
    p <- RegionHeatmap(object = rm, group.order = bad.order),
    regexp = "group.order must contain each group exactly once"
  )
  expect_false(anyNA(p[[1]]$data$group))
  expect_warning(
    p <- RegionPlot(object = rm, group.order = bad.order),
    regexp = "group.order must contain each group exactly once"
  )
  expect_false(anyNA(p$data$group))
  # a valid order is applied
  p <- RegionHeatmap(object = rm, group.order = rev(groups))
  expect_equal(levels(p[[1]]$data$group), rev(groups))
})
