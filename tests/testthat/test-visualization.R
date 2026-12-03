library(GenomicRanges)
library(SeuratObject)
library(ggplot2)

# Shared setup: attach fragments and set cluster idents
setup_obj <- function() {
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

# DepthCor ---------------------------------------------------------------------

test_that("DepthCor plots n components when n is set", {
  p <- DepthCor(object = atac_small, n = 5)
  expect_s3_class(p, "ggplot")
  # one row (point) per component plotted
  expect_equal(nrow(p$data), 5)
  expect_equal(p$data$Component, seq_len(5))
})

test_that("DepthCor with n = NULL uses all reduction components", {
  n_components <- ncol(Embeddings(object = atac_small[["lsi"]]))
  expect_equal(n_components, 50)
  p <- DepthCor(object = atac_small, n = NULL)
  expect_s3_class(p, "ggplot")
  # NULL means plot every component in the reduction
  expect_equal(nrow(p$data), n_components)
  expect_equal(p$data$Component, seq_len(n_components))
})

test_that("DepthCor uses the default n when no n argument is supplied", {
  p <- DepthCor(object = atac_small)
  expect_s3_class(p, "ggplot")
  # default n = 10
  expect_equal(nrow(p$data), 10)
  expect_equal(p$data$Component, seq_len(10))
})

# DensityScatter ---------------------------------------------------------------

test_that("DensityScatter returns a ggplot", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  atac_small$x_test <- runif(ncol(atac_small))
  atac_small$y_test <- runif(ncol(atac_small))
  p <- DensityScatter(object = atac_small, x = "x_test", y = "y_test")
  expect_s3_class(p, "ggplot")
})

test_that("DensityScatter validates input columns", {
  expect_error(
    DensityScatter(object = atac_small, x = "missing", y = "nCount_peaks"),
    regexp = "not found"
  )
  expect_error(
    DensityScatter(object = atac_small, x = "nCount_peaks", y = "missing"),
    regexp = "not found"
  )
})

test_that("DensityScatter handles log axes and quantiles", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  p <- DensityScatter(
    object = atac_small,
    x = "nCount_peaks", y = "nFeature_peaks",
    log_x = TRUE, log_y = TRUE,
    quantiles = c(10, 90)
  )
  expect_s3_class(p, "ggplot")
})

test_that("get_density on a 200-point grid matches a fine grid", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  set.seed(1)
  x <- rnorm(n = 2000)
  y <- x + rnorm(n = 2000)
  coarse <- Signac:::get_density(x = x, y = y, h = c(1, 1))
  fine <- Signac:::get_density(x = x, y = y, grid.size = 1000, h = c(1, 1))
  expect_lt(max(abs(coarse - fine)) / max(fine), 5e-3)
})

test_that("SignifCeiling rounds up to significant digits", {
  expect_equal(Signac:::SignifCeiling(x = 0.123), 0.13)
  expect_equal(Signac:::SignifCeiling(x = 1.2), 1.2)
  expect_equal(Signac:::SignifCeiling(x = 0.7), 0.7)
  expect_equal(Signac:::SignifCeiling(x = 1249), 1300)
  expect_equal(Signac:::SignifCeiling(x = 1251), 1300)
  expect_equal(Signac:::SignifCeiling(x = 0), 0)
})

test_that("CoveragePlot default ymax does not clip the maximum", {
  obj <- setup_obj()
  # maximum coverage here is 39.1, which signif() alone would round down
  region <- "chr1:770000-780000"
  # coverage is clipped at ymax, so take the true maximum from an unclipped plot
  unclipped <- CoveragePlot(
    object = obj, region = region, annotation = FALSE, peaks = FALSE,
    ymax = 1e9
  )
  covmax <- max(unclipped[[1]]$data$coverage)
  expect_gt(covmax, 0)
  p <- CoveragePlot(
    object = obj, region = region, annotation = FALSE, peaks = FALSE
  )
  ymax <- p[[1]]$scales$get_scales("y")$limits[[2]]
  expect_gte(ymax, covmax)
  expect_lt(ymax, covmax * 1.1)
  expect_equal(max(p[[1]]$data$coverage), covmax)
})

test_that("DensityScatter handles TRUE quantiles", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  p <- DensityScatter(
    object = atac_small,
    x = "nCount_peaks", y = "nFeature_peaks",
    quantiles = TRUE
  )
  expect_s3_class(p, "ggplot")
})

test_that("DensityScatter with raster = FALSE", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  atac_small$xtest <- runif(ncol(atac_small))
  atac_small$ytest <- runif(ncol(atac_small))
  p <- DensityScatter(
    object = atac_small, x = "xtest", y = "ytest", raster = FALSE
  )
  expect_s3_class(p, "ggplot")
  expect_s3_class(p$layers[[1]]$geom, "GeomPoint")
})

test_that("DensityScatter rasterizes only when asked", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  skip_if_not_installed("scattermore")
  atac_small$xtest <- runif(ncol(atac_small))
  atac_small$ytest <- runif(ncol(atac_small))
  p <- DensityScatter(
    object = atac_small, x = "xtest", y = "ytest", raster = TRUE
  )
  expect_false(inherits(p$layers[[1]]$geom, "GeomPoint"))
  # the default on a small object is not to rasterize
  p.default <- DensityScatter(
    object = atac_small, x = "xtest", y = "ytest"
  )
  expect_s3_class(p.default$layers[[1]]$geom, "GeomPoint")
})

test_that("DensityScatter warns on bad quantile values", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  atac_small$xtest <- runif(ncol(atac_small))
  atac_small$ytest <- runif(ncol(atac_small))
  expect_warning(
    DensityScatter(
      object = atac_small, x = "xtest", y = "ytest",
      quantiles = c(110, 200)
    ),
    regexp = "between 0 and 100"
  )
})

# PeakPlot ---------------------------------------------------------------------

test_that("PeakPlot returns a ggplot with and without peaks in region", {
  p <- PeakPlot(atac_small, region = "chr1:710000-780000")
  expect_s3_class(p, "ggplot")
  p2 <- PeakPlot(atac_small, region = "chr1:1-100")
  expect_s3_class(p2, "ggplot")
})

test_that("PeakPlot accepts a custom peaks GRanges", {
  pk <- GRanges("chr1", IRanges(start = c(750000, 760000), end = c(750500, 760500)))
  p <- PeakPlot(atac_small, region = "chr1:710000-780000", peaks = pk)
  expect_s3_class(p, "ggplot")
})

test_that("PeakPlot warns and continues with bad group.by", {
  expect_warning(
    PeakPlot(
      atac_small,
      region = "chr1:710000-780000",
      group.by = "nonexistent_col"
    ),
    regexp = "grouping"
  )
})

test_that("PeakPlot with custom color", {
  obj <- setup_obj()
  p <- PeakPlot(object = obj, region = "chr1:710000-780000", color = "red")
  expect_s3_class(p, "ggplot")
})

test_that("PeakPlot returns plot when no peaks in region", {
  p <- PeakPlot(atac_small, region = "chr2:1-100")
  expect_s3_class(p, "ggplot")
})

test_that("PeakPlot does not warn for a region on a sequence without peaks", {
  # chr2 is not among the peak sequence levels
  expect_false("chr2" %in% seqlevels(granges(atac_small)))
  expect_no_warning(p <- PeakPlot(atac_small, region = "chr2:1-100"))
  expect_equal(nrow(p$data), 0)
})

test_that("AnnotationPlot clips exons to the plotted region", {
  region <- "chr1:940000-950000"
  p <- AnnotationPlot(object = atac_small, region = region)
  exons <- p$layers[[1]]$data
  expect_gt(nrow(exons), 0)
  expect_true(all(exons$start >= 940000 & exons$end <= 950000))
  # exons outside the x-axis limits would be dropped with a warning on drawing
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("AnnotationPlot does not merge loci that share a gene name", {
  # two loci named DUP on chr1 (different gene_id) and one on chr2
  annot <- GRanges(
    seqnames = c("chr1", "chr1", "chr1", "chr1", "chr2"),
    ranges = IRanges(
      start = c(100000, 101000, 500000, 501000, 100000),
      end = c(100500, 101500, 500500, 501500, 100500)
    ),
    strand = "+",
    tx_id = c("T1", "T1", "T2", "T2", "T3"),
    gene_name = "DUP",
    gene_id = c("G1", "G1", "G2", "G2", "G3"),
    gene_biotype = "protein_coding",
    type = "exon"
  )
  obj <- atac_small
  Annotation(obj) <- annot
  p <- AnnotationPlot(object = obj, region = "chr1:99000-102000")
  labels <- p$layers[[2]]$data
  bodies <- labels[labels$type == "body", ]
  # one gene body, spanning only the first locus
  expect_equal(nrow(bodies), 1)
  expect_equal(c(bodies$start, bodies$end), c(100000, 101500))
  # the gene is drawn once, on the first row
  expect_equal(unique(p$layers[[1]]$data$dodge), 1)
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("PeakPlot group.by works with custom peaks", {
  pk <- GRanges("chr1", IRanges(c(750000, 760000), c(750500, 760500)))
  pk$category <- c("A", "B")
  p <- PeakPlot(
    atac_small,
    region = "chr1:710000-780000",
    peaks = pk,
    group.by = "category"
  )
  expect_s3_class(p, "ggplot")
})

test_that("PeakPlot extends region", {
  p <- PeakPlot(
    atac_small,
    region = "chr1:780000-781000",
    extend.upstream = 5000,
    extend.downstream = 5000
  )
  expect_s3_class(p, "ggplot")
})

# AnnotationPlot ---------------------------------------------------------------

test_that("AnnotationPlot returns a ggplot", {
  p <- AnnotationPlot(object = atac_small, region = "chr1:780000-790000")
  expect_s3_class(p, "ggplot")
})

test_that("AnnotationPlot transcript mode works", {
  p <- AnnotationPlot(
    object = atac_small,
    region = "chr1:780000-790000",
    mode = "transcript"
  )
  expect_s3_class(p, "ggplot")
})

test_that("AnnotationPlot rejects bad mode", {
  expect_error(
    AnnotationPlot(
      object = atac_small,
      region = "chr1:780000-790000",
      mode = "wrong"
    ),
    regexp = "Unknown mode"
  )
})

test_that("AnnotationPlot with empty annotation returns empty plot", {
  obj <- atac_small
  empty <- GRanges()
  mcols(empty)$tx_id <- character(0)
  mcols(empty)$gene_name <- character(0)
  mcols(empty)$gene_biotype <- character(0)
  mcols(empty)$gene_id <- character(0)
  mcols(empty)$type <- character(0)
  Annotation(obj) <- empty
  expect_s3_class(
    AnnotationPlot(object = obj, region = "chr1:780000-790000"),
    "ggplot"
  )
})

test_that("AnnotationPlot with empty region returns empty plot", {
  p <- AnnotationPlot(object = atac_small, region = "chr1:1-100")
  expect_s3_class(p, "ggplot")
})

test_that("AnnotationPlot uses extend args", {
  p <- AnnotationPlot(
    object = atac_small,
    region = "chr1:780000-790000",
    extend.upstream = 1000,
    extend.downstream = 1000
  )
  expect_s3_class(p, "ggplot")
})

test_that("AnnotationPlot extends region with large flanks", {
  p <- AnnotationPlot(
    object = atac_small,
    region = "chr1:780000-781000",
    extend.upstream = 50000,
    extend.downstream = 50000
  )
  expect_s3_class(p, "ggplot")
})

test_that("AnnotationPlot for transcript mode with empty region", {
  p <- AnnotationPlot(
    object = atac_small,
    region = "chr1:1-100",
    mode = "transcript"
  )
  expect_s3_class(p, "ggplot")
})

# theme_browser ----------------------------------------------------------------

test_that("theme_browser returns a theme", {
  th <- theme_browser()
  expect_s3_class(th, "theme")
  th2 <- theme_browser(legend = FALSE, axis.text.y = TRUE)
  expect_s3_class(th2, "theme")
})

# CombineTracks ----------------------------------------------------------------

test_that("CombineTracks combines plot list", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  p2 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_line()
  p3 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  combined <- CombineTracks(plotlist = list(p1, p2, p3))
  expect_s3_class(combined, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CombineTracks returns a single plot if only one given", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  combined <- CombineTracks(plotlist = list(p1))
  expect_s3_class(combined, "ggplot")
})

test_that("CombineTracks errors on wrong-length heights", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  p2 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  expect_error(
    CombineTracks(plotlist = list(p1, p2), heights = c(1, 2, 3)),
    regexp = "Relative height"
  )
})

test_that("CombineTracks removes NULL plots", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  p2 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_line()
  combined <- CombineTracks(plotlist = list(p1, NULL, p2))
  expect_s3_class(combined, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CombineTracks with expression plot", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  p2 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_line()
  ep <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  combined <- CombineTracks(
    plotlist = list(p1, p2),
    expression.plot = ep,
    heights = c(8, 1),
    widths = c(3, 1)
  )
  expect_true(inherits(combined, "ggplot") || inherits(combined, "patchwork"))
})

# MotifPlot --------------------------------------------------------------------

test_that("MotifPlot validates motif argument type", {
  expect_error(
    MotifPlot(object = atac_small, motifs = 1:3),
    regexp = "motif names"
  )
})

# FragmentHistogram ------------------------------------------------------------

test_that("FragmentHistogram works with fragments attached", {
  obj <- setup_obj()
  p <- FragmentHistogram(
    object = obj, region = "chr1:1-2000000", group.by = NULL
  )
  expect_s3_class(p, "ggplot")
})

test_that("FragmentHistogram with group.by and log.scale", {
  obj <- setup_obj()
  p <- FragmentHistogram(
    object = obj, region = "chr1:1-2000000", group.by = "cluster"
  )
  expect_s3_class(p, "ggplot")
  p_log <- FragmentHistogram(
    object = obj, region = "chr1:1-2000000", log.scale = TRUE
  )
  expect_s3_class(p_log, "ggplot")
})

test_that("FragmentHistogram excludes fragments ending before the region", {
  obj <- setup_obj()
  # chr1 77156 77221 (BED) ends one base before the region, but is returned
  # by the read query, which is widened by one base for cut sites
  region <- "chr1:77222-90000"
  reads <- Signac:::MultiGetReadsInRegion(
    object = obj, region = region, verbose = FALSE
  )
  expect_true(any(reads$end == 77221))
  # no fragments are left in the region, which gives a warning
  p <- suppressWarnings(FragmentHistogram(object = obj, region = region))
  expect_false(any(p$data$end == 77221))
  expect_true(all(p$data$end >= 77222 & p$data$start + 1 <= 90000))
  expect_equal(nrow(p$data), sum(reads$end >= 77222))
})

test_that("FragmentHistogram keeps the edge bins", {
  obj <- setup_obj()
  p <- FragmentHistogram(object = obj, region = "chr1:1-2000000")
  # xlim() would turn the bins that cross 0 or max.length into NA and drop
  # them; every fragment must be counted in a drawn bin
  built <- expect_no_warning(ggplot2::ggplot_build(p))
  expect_equal(sum(built$data[[1]]$count), nrow(p$data))
  expect_s3_class(p$coordinates, "CoordCartesian")
  expect_equal(p$coordinates$limits$x, c(0, 800))
})

# CoveragePlot -----------------------------------------------------------------

test_that("CoveragePlot works with fragments", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE
  )
  expect_s3_class(p, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CoveragePlot with annotation and peaks", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = TRUE, peaks = TRUE
  )
  expect_s3_class(p, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CoveragePlot with extension and window", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE,
    extend.upstream = 1000, extend.downstream = 1000, window = 200
  )
  expect_s3_class(p, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CoveragePlot with show.bulk", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, show.bulk = TRUE
  )
  expect_s3_class(p, c("patchwork", "ggplot"), exact = FALSE)
})

test_that("CoveragePlot with multiple regions", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj,
    region = c("chr1:780000-790000", "chr1:850000-860000"),
    annotation = FALSE, peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with assay.scale = separate", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, assay.scale = "separate"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot errors on invalid assay.scale", {
  obj <- setup_obj()
  expect_error(
    CoveragePlot(
      object = obj, region = "chr1:780000-790000",
      annotation = FALSE, peaks = FALSE, assay.scale = "wrong"
    ),
    regexp = "Unknown assay.scale"
  )
})

test_that("CoveragePlot with split.by", {
  obj <- setup_obj()
  obj$split_test <- sample(c("a", "b"), ncol(obj), replace = TRUE)
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, split.by = "split_test"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with ymax quantile", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, ymax = "q90"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with ranges", {
  obj <- setup_obj()
  rg <- GRanges("chr1", IRanges(c(782000, 786000), c(783000, 787000)))
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, ranges = rg
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with idents", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, idents = "1"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with region.highlight", {
  obj <- setup_obj()
  rh <- GRanges("chr1", IRanges(782000, 783000))
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, region.highlight = rh
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot tile=TRUE", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, tile = TRUE, tile.cells = 10
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with features and expression.assay", {
  obj <- setup_obj()
  features <- head(rownames(obj[["RNA"]]), 2)
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    features = features, expression.assay = "RNA",
    annotation = FALSE, peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with bulk and group.by", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE,
    show.bulk = TRUE, group.by = "cluster"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with scale.factor", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, scale.factor = 1e6
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with peaks.group.by", {
  obj <- setup_obj()
  # GC.percent is a feature metadata column, so peaks are coloured by it
  # rather than falling back with a "not found" warning
  expect_no_warning(
    p <- CoveragePlot(
      object = obj, region = "chr1:710000-780000",
      annotation = FALSE, peaks = TRUE, peaks.group.by = "GC.percent"
    ),
    message = "grouping variable not found"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
  # the peak track is the last track and maps colour to GC.percent
  peak.track <- p$patches$plots[[1]]
  expect_true("GC.percent" %in% colnames(peak.track$data))
  expect_equal(rlang::as_label(peak.track$mapping$colour), "GC.percent")
})

test_that("CoveragePlot with ranges.group.by", {
  obj <- setup_obj()
  rg <- GRanges("chr1", IRanges(c(782000, 786000), c(783000, 787000)))
  rg$category <- c("A", "B")
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE,
    ranges = rg, ranges.group.by = "category", ranges.title = "MyRanges"
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with links present", {
  obj <- setup_obj()
  gi <- InteractionSet::GInteractions(
    GRanges("chr1", IRanges(c(782000, 786000), c(782500, 786500))),
    GRanges("chr1", IRanges(c(784000, 788000), c(784500, 788500)))
  )
  gi$score <- c(0.6, 0.8)
  Links(obj) <- list(linkpeaks = gi)
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with annotation mode 'gene'", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = "gene", peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with annotation mode 'transcript'", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = "transcript", peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with gwas argument", {
  obj <- setup_obj()
  gwas_df <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000),
    p_value = c(1e-8, 1e-4)
  )
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, gwas = gwas_df
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with variants argument", {
  obj <- setup_obj()
  variants <- data.frame(
    position = c(782100, 785000),
    rsid = c("rs1", "rs2"),
    color = c("steelblue", "darkred")
  )
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, variants = variants
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with multiple assays as list", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, assay = list("peaks")
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("CoveragePlot with split.assays = TRUE", {
  obj <- setup_obj()
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, split.assays = TRUE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

# MultiCoveragePlot ------------------------------------------------------------

test_that("MultiCoveragePlot returns a plot", {
  obj <- setup_obj()
  regions <- list("chr1:780000-790000", "chr1:850000-860000")
  p <- MultiCoveragePlot(
    object = obj, regions = regions,
    region_names = c("r1", "r2"),
    annotation = FALSE, peaks = FALSE
  )
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("MultiCoveragePlot errors on bad assay.scale", {
  obj <- setup_obj()
  expect_error(
    MultiCoveragePlot(
      object = obj, regions = list("chr1:780000-790000"),
      assay.scale = "bad", annotation = FALSE, peaks = FALSE
    ),
    regexp = "assay.scale"
  )
})

test_that("MultiCoveragePlot errors on bad bigwig.type", {
  obj <- setup_obj()
  expect_error(
    MultiCoveragePlot(
      object = obj, regions = list("chr1:780000-790000"),
      bigwig.type = "heatmap", annotation = FALSE, peaks = FALSE
    ),
    regexp = "bigwig.type"
  )
})

test_that("MultiCoveragePlot errors on region.highlight length mismatch", {
  obj <- setup_obj()
  expect_error(
    MultiCoveragePlot(
      object = obj, regions = list("chr1:780000-790000"),
      region.highlight = list(
        GRanges("chr1", IRanges(1, 100)),
        GRanges("chr1", IRanges(1, 100))
      ),
      annotation = FALSE, peaks = FALSE
    ),
    regexp = "region.highlight"
  )
})

# TilePlot ---------------------------------------------------------------------

test_that("TilePlot returns a ggplot", {
  obj <- setup_obj()
  p <- TilePlot(object = obj, region = "chr1:713500-714500", tile.cells = 10)
  expect_s3_class(p, "ggplot")
})

test_that("TilePlot order.by random samples cells", {
  obj <- setup_obj()
  region <- "chr1:713500-714500"
  top <- TilePlot(object = obj, region = region, tile.cells = 5)
  set.seed(1)
  rand1 <- TilePlot(
    object = obj, region = region, tile.cells = 5, order.by = "random"
  )
  set.seed(1)
  rand2 <- TilePlot(
    object = obj, region = region, tile.cells = 5, order.by = "random"
  )
  expect_identical(rand1$data, rand2$data)
  expect_false(setequal(unique(rand1$data$name), unique(top$data$name)))
  # still 5 cells per group
  n.per.group <- tapply(rand1$data$name, rand1$data$group, function(x) {
    length(unique(x))
  })
  expect_true(all(n.per.group == 5))
  expect_error(
    TilePlot(object = obj, region = region, order.by = "bad"),
    "should be one of"
  )
})

test_that("TilePlot handles narrow regions and single cells", {
  obj <- setup_obj()
  # regions narrower than one and two tiles
  p <- TilePlot(
    object = obj, region = "chr1:713500-713550", tile.size = 100,
    tile.cells = 5
  )
  expect_equal(unique(p$data$bin), 713500 + 50 / 2)
  p <- TilePlot(
    object = obj, region = "chr1:713500-713649", tile.size = 100,
    tile.cells = 5
  )
  expect_equal(unique(p$data$bin), 713500 + 99 / 2)
  # a single cell
  cell <- colnames(obj)[[1]]
  p <- TilePlot(
    object = obj, region = "chr1:713500-714500", cells = cell, tile.cells = 5
  )
  expect_equal(unique(p$data$name), cell)
  expect_equal(nrow(p$data), 10)
})

test_that("ComputeTile sums integration sites per window", {
  set.seed(1)
  cm <- Matrix::rsparsematrix(nrow = 4, ncol = 250, density = 0.1)
  cm@x <- rep(1, length(cm@x))
  rownames(cm) <- paste0("c", 1:4)
  colnames(cm) <- 1001:1250
  groups <- c(c1 = "A", c2 = "A", c3 = "B", c4 = "B")
  df <- ComputeTile(cutmatrix = cm, groups = groups, window = 100, n = 2)
  # two full windows, the trailing 50 bases dropped
  expect_equal(sort(unique(df$bin)), c(1050.5, 1150.5))
  expected <- cbind(
    Matrix::rowSums(cm[, 1:100]), Matrix::rowSums(cm[, 101:200])
  )
  for (cell in rownames(cm)) {
    expect_equal(
      df$value[df$name == cell][order(df$bin[df$name == cell])],
      unname(expected[cell, ])
    )
  }
})

# ExpressionPlot ---------------------------------------------------------------

test_that("ExpressionPlot returns a ggplot", {
  Idents(atac_small) <- "cluster"
  features <- head(rownames(atac_small[["RNA"]]), 2)
  p <- ExpressionPlot(object = atac_small, features = features, assay = "RNA")
  expect_s3_class(p, "ggplot")
})

test_that("ExpressionPlot with multiple features and group.by", {
  obj <- setup_obj()
  features <- head(rownames(obj[["RNA"]]), 3)
  p <- ExpressionPlot(
    object = obj, features = features, assay = "RNA", group.by = "cluster"
  )
  expect_s3_class(p, "ggplot")
})

test_that("ExpressionPlot with idents and missing levels", {
  obj <- setup_obj()
  features <- rownames(obj[["RNA"]])[1]
  p <- ExpressionPlot(
    object = obj, features = features, assay = "RNA", idents = "1"
  )
  expect_s3_class(p, "ggplot")
})

test_that("ExpressionPlot errors when no features found", {
  expect_error(
    ExpressionPlot(
      object = atac_small, features = "ZZZZNotAGene", assay = "RNA"
    ),
    regexp = "None of the requested"
  )
})

test_that("ExpressionPlot warns when some features missing", {
  features <- c(rownames(atac_small[["RNA"]])[1], "ZZZZNotAGene")
  expect_warning(
    ExpressionPlot(object = atac_small, features = features, assay = "RNA"),
    regexp = "Some features"
  )
})

# all ggplots in a (nested) patchwork
FlattenPlots <- function(p) {
  if (!inherits(x = p, what = "patchwork")) {
    return(list(p))
  }
  plots <- unlist(
    x = lapply(X = p$patches$plots, FUN = FlattenPlots), recursive = FALSE
  )
  last <- p
  class(x = last) <- setdiff(x = class(x = last), y = "patchwork")
  last$patches <- NULL
  return(c(plots, list(last)))
}

# data of the expression (violin) plots in a plot, or NULL if there are none
ExpressionPanelData <- function(p) {
  dfs <- lapply(X = FlattenPlots(p = p), FUN = function(x) {
    if (is.data.frame(x = x$data) && "expression" %in% colnames(x = x$data)) {
      return(x$data)
    }
    return(NULL)
  })
  dfs <- Filter(f = Negate(f = is.null), x = dfs)
  if (length(x = dfs) == 0) {
    return(NULL)
  }
  df <- do.call(what = rbind, args = dfs)
  df$group <- as.character(x = df$group)
  return(df)
}

ExpressionTestObject <- function() {
  obj <- setup_obj()
  obj$grp <- factor(
    x = rep(x = c("g1", "g2", "g3", "g4"), length.out = ncol(x = obj))
  )
  Idents(object = obj) <- "grp"
  return(obj)
}

test_that("ExpressionPlot plots only the requested cells", {
  obj <- ExpressionTestObject()
  gene <- rownames(obj[["RNA"]])[1]
  cells <- WhichCells(object = obj, idents = "g3")[1:10]
  df <- ExpressionPanelData(p = ExpressionPlot(
    object = obj, features = gene, assay = "RNA", cells = cells
  ))
  # no zero-filled violins for groups without plotted cells
  expect_equal(object = unique(x = df$group), expected = "g3")
  expect_equal(nrow(x = df), 10)
  expect_equal(
    object = sort(x = df$expression),
    expected = sort(x = unname(obj[["RNA"]]$data[gene, cells]))
  )
  # cells and idents together
  cells <- c(cells, WhichCells(object = obj, idents = c("g1", "g2")))
  df <- ExpressionPanelData(p = ExpressionPlot(
    object = obj, features = gene, assay = "RNA",
    cells = cells, idents = c("g1", "g3")
  ))
  expect_setequal(object = unique(x = df$group), expected = c("g1", "g3"))
  expect_equal(nrow(x = df), 10 + 25)
})

test_that("ExpressionPlot fills only plotted groups missing from the assay", {
  obj <- ExpressionTestObject()
  gene <- rownames(obj[["RNA"]])[1]
  # an expression assay without the g2 cells
  keep <- WhichCells(object = obj, idents = c("g1", "g3", "g4"))
  obj[["RNA2"]] <- subset(x = obj[["RNA"]], cells = keep)
  df <- ExpressionPanelData(p = ExpressionPlot(
    object = obj, features = gene, assay = "RNA2"
  ))
  expect_setequal(
    object = unique(x = df$group), expected = c("g1", "g2", "g3", "g4")
  )
  expect_equal(object = df$expression[df$group == "g2"], expected = 0)
  # g2 is plotted, so it gets a violin; g4 is not plotted, so it does not
  cells <- WhichCells(object = obj, idents = c("g1", "g2"))
  df <- ExpressionPanelData(p = ExpressionPlot(
    object = obj, features = gene, assay = "RNA2", cells = cells
  ))
  expect_setequal(object = unique(x = df$group), expected = c("g1", "g2"))
})

test_that("CoveragePlot expression panel uses the plotted cells", {
  obj <- ExpressionTestObject()
  gene <- rownames(obj[["RNA"]])[1]
  cells <- WhichCells(object = obj, idents = "g3")
  for (peaks in c(FALSE, TRUE)) {
    # with peaks = FALSE the coverage track is the only track, and the
    # expression panel must still be drawn beside it
    p <- CoveragePlot(
      object = obj, region = "chr1:777500-779500",
      features = gene, expression.assay = "RNA", cells = cells,
      annotation = FALSE, peaks = peaks, links = NULL
    )
    df <- ExpressionPanelData(p = p)
    expect_false(is.null(x = df), info = paste("peaks =", peaks))
    expect_equal(object = unique(x = df$group), expected = "g3")
    expect_equal(
      object = sort(x = df$expression),
      expected = sort(x = unname(obj[["RNA"]]$data[gene, cells]))
    )
    cov.groups <- unique(x = unlist(x = lapply(
      X = FlattenPlots(p = p),
      FUN = function(x) {
        if (is.data.frame(x = x$data) && "coverage" %in% colnames(x = x$data)) {
          return(as.character(x = x$data$group))
        }
        return(NULL)
      }
    )))
    expect_equal(object = cov.groups, expected = "g3")
  }
})

# LinkPlot ---------------------------------------------------------------------

test_that("LinkPlot returns NULL when links are empty", {
  links <- InteractionSet::GInteractions()
  Links(atac_small)[["linkpeaks"]] <- links
  p <- LinkPlot(
    object = atac_small,
    region = "chr1:780000-790000",
    key = "linkpeaks"
  )
  expect_null(p)
})

# VariantPlot/VariantTrack -----------------------------------------------------

test_that("VariantTrack carries variant rows into plot data", {
  variants <- data.frame(
    position = c(780100, 780500),
    rsid = c("rs1", "rs2"),
    color = c("steelblue", "darkred")
  )
  p <- VariantTrack(variants = variants, region = "chr1:780000-781000")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 2)
  expect_equal(p$data$position, c(780100, 780500))
  expect_equal(p$data$rsid, c("rs1", "rs2"))
  # region sets the x-axis limits (variants themselves are not filtered)
  expect_equal(p$scales$get_scales("x")$limits, c(780000, 781000))
  # a GRanges region produces the same x-axis limits as the string form
  gr <- GRanges("chr1", IRanges(780000, 781000))
  p2 <- VariantTrack(variants = variants, region = gr)
  expect_equal(p2$scales$get_scales("x")$limits, c(780000, 781000))
})

test_that("VariantPlot filters by n_cells_conf_detected >= min.cells", {
  variants <- data.frame(
    n_cells_conf_detected = c(5, 10, 1),
    vmr = c(0.05, 0.005, 0.5),
    strand_correlation = c(0.7, 0.3, 0.9)
  )
  p <- VariantPlot(variants = variants, min.cells = 2)
  expect_s3_class(p, "ggplot")
  # min.cells = 2 drops the row with n_cells_conf_detected = 1
  expect_equal(nrow(p$data), 2)
  expect_setequal(p$data$n_cells_conf_detected, c(5, 10))
  # 'pos' column flags variants above both vmr and concordance thresholds
  expect_true("pos" %in% colnames(p$data))
})

# BigwigTrack ------------------------------------------------------------------

test_that("BigwigTrack errors on unknown type", {
  expect_error(
    BigwigTrack(region = "chr1:1000-2000", bigwig = "fake.bw", type = "invalid"),
    regexp = "Invalid type"
  )
})

test_that("BigwigTrack draws regions narrower than the smoothing window", {
  skip_on_os(os = "windows")
  skip_if_not_installed("rtracklayer")
  bw <- tempfile(fileext = ".bw")
  withr::defer(unlink(x = bw))
  gr <- GRanges(
    seqnames = "chr1", ranges = IRanges(start = 4001:6000, width = 1),
    score = rep(x = c(1, 5), length.out = 2000)
  )
  seqlengths(x = gr) <- c(chr1 = 10000)
  rtracklayer::export.bw(object = gr, con = bw)
  for (type in c("coverage", "line", "heatmap")) {
    p <- BigwigTrack(
      region = "chr1:5001-5100", bigwig = list(a = bw), type = type
    )
    built <- ggplot2::ggplot_build(plot = p)
    expect_true(any(is.finite(x = built$data[[1]]$y)))
    expect_no_error(object = ggplot2::ggplotGrob(x = p))
  }
})

# GWASTrack --------------------------------------------------------------------

test_that("GWASTrack basic with valid data", {
  gwas <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000, 788000),
    p_value = c(1e-8, 1e-4, 1e-6)
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000")
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack accepts p-values stored as text", {
  gwas <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000, 788000),
    p_value = c("1e-8", ".", "1e-6")
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000")
  expect_s3_class(p, "ggplot")
  expect_equal(sort(p$data$p_value), c(1e-8, 1e-6))
})

test_that("GWASTrack with show.axis FALSE", {
  gwas <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000),
    p_value = c(1e-8, 1e-4)
  )
  p <- GWASTrack(
    gwas = gwas, region = "chr1:780000-790000", show.axis = FALSE
  )
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack with r2 column", {
  gwas <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000),
    p_value = c(1e-8, 1e-4),
    r2 = c(0.9, 0.3)
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000")
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack with credset column", {
  gwas <- data.frame(
    chromosome = "chr1",
    base_pair_location = c(782100, 785000),
    p_value = c(1e-8, 1e-4),
    in_credset = c(TRUE, FALSE)
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000")
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack with LD file", {
  gwas_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "chr1\t782100\t1e-8",
    "chr1\t785000\t1e-4"
  ), gwas_tf)
  ld_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tr2",
    "chr1\t782100\t0.9",
    "chr1\t785000\t0.3"
  ), ld_tf)
  p <- GWASTrack(
    gwas = gwas_tf, region = "chr1:780000-790000",
    ld.file = ld_tf, ld.lead.snp = 782100
  )
  expect_s3_class(p, "ggplot")
  is.lead <- vapply(X = p$layers, FUN = function(l) {
    isTRUE(l$aes_params$shape == 23)
  }, FUN.VALUE = logical(length = 1))
  expect_equal(object = sum(is.lead), expected = 1)
})

test_that("GWASTrack accepts an LD file without a lead variant", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = c(782100, 785000),
    p_value = c(1e-8, 1e-4)
  )
  ld.file <- tempfile(fileext = ".tsv")
  withr::defer(unlink(x = ld.file))
  writeLines(
    c("chromosome\tposition\tr2", "chr1\t782100\t1", "chr1\t785000\t0.3"),
    ld.file
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000", ld.file = ld.file)
  expect_s3_class(p, "ggplot")
  # only the variant layer: no lead variant marked
  expect_length(object = p$layers, n = 2)
})

test_that("GWASTrack marks the lead variant", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = c(782100, 785000, 786000),
    p_value = c(1e-8, 1e-4, 1e-2),
    variant_id = c("rs1", "rs2", "rs3")
  )
  lead.layer <- function(p) {
    is.lead <- vapply(X = p$layers, FUN = function(l) {
      isTRUE(l$aes_params$shape == 23)
    }, FUN.VALUE = logical(length = 1))
    p$layers[is.lead]
  }
  # by variant ID
  p <- GWASTrack(
    gwas = gwas, region = "chr1:780000-790000", ld.lead.snp = "rs2"
  )
  lead <- lead.layer(p = p)
  expect_length(object = lead, n = 1)
  expect_equal(object = lead[[1]]$data$base_pair_location, expected = 785000)
  # by position
  p <- GWASTrack(
    gwas = gwas, region = "chr1:780000-790000", ld.lead.snp = 786000
  )
  expect_equal(
    object = lead.layer(p = p)[[1]]$data$variant_id, expected = "rs3"
  )
  expect_no_error(object = ggplot2::ggplot_build(plot = p))
  # a lead variant outside the plotted data is reported
  expect_warning(
    object = p <- GWASTrack(
      gwas = gwas, region = "chr1:780000-790000", ld.lead.snp = "rs99"
    ),
    regexp = "rs99 not found"
  )
  expect_length(object = lead.layer(p = p), n = 0)
})

test_that("GWASTrack draws an empty track when no data in region", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = 99999999, p_value = 1e-8
  )
  # warns rather than errors so that plots of several regions can be drawn
  expect_warning(
    p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000"),
    regexp = "No GWAS data found in region"
  )
  expect_equal(nrow(p$data), 0)
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_warning(
    p <- GWASTrack(gwas = gwas, region = "chr2:780000-790000"),
    regexp = "No GWAS data found on chr2"
  )
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("GWASTrack with credset file", {
  gwas_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "chr1\t782100\t1e-8",
    "chr1\t785000\t1e-4"
  ), gwas_tf)
  cs_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "chr1\t782100\t0.5\t1"
  ), cs_tf)
  p <- GWASTrack(
    gwas = gwas_tf, region = "chr1:780000-790000", credset.file = cs_tf
  )
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack with both LD and credset", {
  gwas_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "chr1\t782100\t1e-8",
    "chr1\t785000\t1e-4"
  ), gwas_tf)
  ld_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tr2",
    "chr1\t782100\t0.9",
    "chr1\t785000\t0.3"
  ), ld_tf)
  cs_tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "chr1\t782100\t0.5\t1"
  ), cs_tf)
  p <- GWASTrack(
    gwas = gwas_tf, region = "chr1:780000-790000",
    ld.file = ld_tf, ld.lead.snp = 782100, credset.file = cs_tf
  )
  expect_s3_class(p, "ggplot")
  is.lead <- vapply(X = p$layers, FUN = function(l) {
    isTRUE(l$aes_params$shape == 23)
  }, FUN.VALUE = logical(length = 1))
  expect_equal(object = sum(is.lead), expected = 1)
})

test_that("RegionHeatmap errors on unmatched idents", {
  obj <- setup_obj()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 5),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  expect_error(
    RegionHeatmap(
      object = rm, upstream = 100, downstream = 100,
      idents = "not_an_ident", window = 20
    ),
    regexp = "None of the requested idents found"
  )
})

test_that("CombineTracks aligns the expression plot with the requested track", {
  make <- function(label) {
    ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point() + ylab(label)
  }
  tracks <- list(make("TOP"), make("COV"), make("BOTTOM1"), make("BOTTOM2"))
  expr <- make("EXPR")
  ylabs <- function(p) {
    vapply(p$patches$plots, function(x) {
      if (inherits(x, "patchwork")) return("nested")
      y <- x$labels$y
      if (is.null(y)) "" else y
    }, character(1))
  }
  # default: aligned with the first plot
  p <- CombineTracks(tracks, expression.plot = expr, heights = 1:4, widths = c(3, 1))
  labels <- ylabs(p)
  expect_equal(labels[which(labels == "EXPR") - 1], "TOP")
  # aligned with the second plot: tracks above and below are nested
  p <- CombineTracks(
    tracks, expression.plot = expr, heights = 1:4, widths = c(3, 1),
    expression.index = 2
  )
  labels <- ylabs(p)
  expect_equal(labels, c("nested", "", "COV", "EXPR", "nested"))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  # aligned with the last plot
  p <- CombineTracks(
    tracks, expression.plot = expr, heights = 1:4, widths = c(3, 1),
    expression.index = 4
  )
  labels <- ylabs(p)
  expect_equal(labels[which(labels == "EXPR") - 1], "BOTTOM2")
})

test_that("CoveragePlot aligns the expression plot with the coverage track", {
  obj <- setup_obj()
  avi <- data.frame(
    chromosome = "chr1", position = rep(c(782100, 785000), each = 3),
    ref = "A", alt = rep(c("C", "G", "T"), times = 2), MAX_ABS_ATAC = runif(6)
  )
  variants <- data.frame(position = 782100, rsid = "rs1", color = "black")
  seen <- NULL
  local_mocked_bindings(
    CombineTracks = function(plotlist, expression.plot = NULL, heights = NULL,
                             widths = NULL, expression.index = 1) {
      seen <<- expression.index
      Filter(Negate(is.null), plotlist)[[1]]
    }
  )
  CoveragePlot(
    object = obj, region = "chr1:780000-790000", features = "GYG2",
    annotation = FALSE, peaks = FALSE, avi = avi, variants = variants
  )
  # variants and AVI tracks precede the coverage track
  expect_equal(seen, 3)
  CoveragePlot(
    object = obj, region = "chr1:780000-790000", features = "GYG2",
    annotation = FALSE, peaks = FALSE
  )
  expect_equal(seen, 1)
})

# Regression tests -------------------------------------------------------------

# Seurat object with an extra cell that is present in the RNA assay but not in
# the chromatin assay
setup_extra_cell_obj <- function() {
  obj <- setup_obj()
  rna <- LayerData(object = obj, assay = "RNA", layer = "counts")
  rna <- cbind(rna, extra_cell = rna[, 1])
  new <- CreateSeuratObject(counts = rna, assay = "RNA")
  new[["peaks"]] <- obj[["peaks"]]
  md <- obj[[]]
  new$cluster <- c(as.character(md$cluster), "extra")
  new$nCount_peaks <- c(md$nCount_peaks, NA)
  Idents(new) <- "cluster"
  DefaultAssay(new) <- "peaks"
  new
}

test_that("CoveragePlot handles cells outside the chromatin assay", {
  obj <- setup_extra_cell_obj()
  expect_gt(ncol(obj), ncol(obj[["peaks"]]))
  # active identities are carried across the rebuilt object
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE
  )
  expect_setequal(as.character(unique(p$data$group)), c("1", "2"))
  # idents refer to the active identities
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, idents = "1"
  )
  expect_equal(as.character(unique(p$data$group)), "1")
  # explicit cells, including one not in the chromatin assay
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE,
    cells = c(head(colnames(obj[["peaks"]]), 20), "extra_cell")
  )
  expect_false(anyNA(p$data$group))
  expect_false("SeuratProject" %in% as.character(p$data$group))
  # group.by still works
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE, group.by = "cluster"
  )
  expect_setequal(as.character(unique(p$data$group)), c("1", "2"))
  # the extra cell is never passed to CutMatrix
  seen.cells <- NULL
  real.cutmatrix <- CutMatrix
  local_mocked_bindings(
    CutMatrix = function(object, region, assay = NULL, cells = NULL) {
      seen.cells <<- cells
      real.cutmatrix(
        object = object, region = region, assay = assay, cells = cells
      )
    }
  )
  CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    annotation = FALSE, peaks = FALSE
  )
  expect_setequal(seen.cells, colnames(obj[["peaks"]]))
})

test_that("RegionHeatmap and RegionPlot reuse the RegionMatrix flanks", {
  obj <- setup_obj()
  rm <- RegionMatrix(
    object = obj, regions = head(granges(obj), 20),
    upstream = 100, downstream = 100, verbose = FALSE
  )
  # defaults reuse the stored flanks rather than 3000 bp
  p <- RegionHeatmap(object = rm)
  expect_s3_class(ggplot2::ggplot_build(p[[1]]), "ggplot_built")
  expect_true(all(p[[1]]$data$bin >= -100 & p[[1]]$data$bin <= 100))
  # default window (200 / 30, rounded) gives bins of 7 bases
  expect_equal(diff(sort(unique(p[[1]]$data$bin)))[[1]], 7)
  # RegionPlot default window would be 200 / 500 = 0.4: at least one base
  p <- RegionPlot(object = rm)
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_equal(range(p$data$bin), c(-100, 100))
  # smaller flanks are allowed
  p <- RegionHeatmap(object = rm, upstream = 50, downstream = 50)
  expect_true(all(p[[1]]$data$bin >= -50 & p[[1]]$data$bin <= 50))
  p <- RegionPlot(object = rm, upstream = 50, downstream = 20, window = 1)
  expect_equal(range(p$data$bin), c(-50, 20))
  # flanks larger than those stored give a clear error
  expect_error(
    RegionHeatmap(object = rm, upstream = 3000, downstream = 3000),
    regexp = "larger than the upstream region stored by RegionMatrix"
  )
  expect_error(
    RegionPlot(object = rm, downstream = 500),
    regexp = "larger than the downstream region stored by RegionMatrix"
  )
  # zero flanks are accepted and give a single bin at the region anchor.
  # Regions are filtered on counts in the plotted window, so min.counts = 0
  # keeps regions without an insertion at the anchor
  p <- RegionHeatmap(object = rm, upstream = 0, downstream = 0, min.counts = 0)
  expect_equal(unique(p[[1]]$data$bin), 0)
  expect_s3_class(ggplot2::ggplot_build(p[[1]]), "ggplot_built")
  p <- RegionPlot(object = rm, upstream = 0, downstream = 0)
  expect_equal(unique(p$data$bin), 0)
  expect_error(RegionPlot(object = rm, upstream = NA), "non-negative")
  expect_error(RegionHeatmap(object = rm, downstream = -1), "non-negative")
})

test_that("CoveragePlot show.bulk renders with multiple assays", {
  obj <- setup_obj()
  # copying the assay reuses its key, which SeuratObject renames with a warning
  suppressWarnings(obj[["peaks2"]] <- obj[["peaks"]])
  obj$nCount_peaks2 <- obj$nCount_peaks
  for (split in c(FALSE, TRUE)) {
    p <- CoveragePlot(
      object = obj, region = "chr1:780000-790000",
      assay = list("peaks", "peaks2"), show.bulk = TRUE,
      split.assays = split, annotation = FALSE, peaks = TRUE
    )
    # the bulk track is the second track and is filled by assay
    bulk <- p$patches$plots[[1]]$patches$plots[[2]]
    expect_s3_class(ggplot2::ggplot_build(bulk), "ggplot_built")
    expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  }
  # a single assay keeps the grey bulk track
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    show.bulk = TRUE, annotation = FALSE, peaks = TRUE
  )
  built <- ggplot2::ggplot_build(p$patches$plots[[1]]$patches$plots[[2]])
  expect_equal(unique(built$data[[1]]$fill), "grey")
})

test_that("MultiCoveragePlot counts the tracks that were produced", {
  obj <- setup_obj()
  counts <- LayerData(object = obj, assay = "peaks", layer = "counts")
  obj[["chrom"]] <- CreateChromatinAssay5(
    counts = counts,
    fragments = Fragments(object = obj[["peaks"]]),
    annotation = Annotation(object = obj[["peaks"]]),
    verbose = FALSE
  )
  obj$nCount_chrom <- obj$nCount_peaks
  expect_false(inherits(obj[["chrom"]], "GRangesAssay"))
  regions <- list("chr1:940000-950000", "chr1:684000-688000")
  # peaks requested but not produced for a plain ChromatinAssay5
  p <- MultiCoveragePlot(
    object = obj, regions = regions, assay = "chrom",
    annotation = TRUE, peaks = TRUE
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  p <- MultiCoveragePlot(
    object = obj, regions = regions, assay = "chrom",
    annotation = FALSE, peaks = TRUE
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
})

test_that("CombineTracks returns NULL when no plots are left", {
  expect_null(CombineTracks(plotlist = list(NULL, NULL)))
  expect_null(CombineTracks(plotlist = list(NULL), heights = 1))
  expect_null(CombineTracks(plotlist = list()))
})

test_that("Coverage plots cope with bigWig tracks that cannot be created", {
  obj <- setup_obj()
  # BigwigTrack returns NULL on Windows or without rtracklayer
  local_mocked_bindings(BigwigTrack = function(...) NULL)
  p <- CoveragePlot(
    object = obj, region = "chr1:940000-950000",
    annotation = TRUE, peaks = FALSE,
    bigwig = list(a = "a.bw", b = "b.bw"), bigwig.type = c("line", "coverage")
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  p <- MultiCoveragePlot(
    object = obj, regions = list("chr1:940000-950000", "chr1:684000-688000"),
    annotation = TRUE, peaks = TRUE, bigwig = list(a = "a.bw")
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
})

test_that("MultiCoveragePlot finds the bigWig track that was produced", {
  obj <- setup_obj()
  local_mocked_bindings(
    BigwigTrack = function(region, bigwig, ...) {
      df <- data.frame(
        position = start(region) + 0:9, score = 1:10, bw = names(bigwig)[[1]]
      )
      ggplot(df, aes(x = position, y = score)) + geom_line()
    }
  )
  regions <- list("chr1:940000-950000", "chr1:684000-688000")
  for (bulk in c(FALSE, TRUE)) {
    p <- MultiCoveragePlot(
      object = obj, regions = regions, annotation = FALSE, peaks = FALSE,
      show.bulk = bulk, bigwig = list(a = "a.bw")
    )
    # the bigWig track is the last track of each region and gets the range
    # as its subtitle
    first <- p$patches$plots[[1]]
    expect_match(first$labels$subtitle, "score range")
    expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  }
  # bigWig track followed by other tracks
  p <- MultiCoveragePlot(
    object = obj, regions = regions, annotation = TRUE, peaks = TRUE,
    show.bulk = TRUE, bigwig = list(a = "a.bw")
  )
  first <- p$patches$plots[[1]]
  expect_match(first$patches$plots[[3]]$labels$subtitle, "score range")
})

test_that("CoveragePlot passes expression.layer to ExpressionPlot", {
  obj <- setup_obj()
  # no deprecated arguments are used by the expression track: soft
  # deprecations are otherwise silent unless called directly, so make every
  # lifecycle deprecation an error
  local({
    withr::local_options(lifecycle_verbosity = "error")
    expect_no_error(
      CoveragePlot(
        object = obj, region = "chr1:780000-790000", features = "GYG2",
        annotation = FALSE, peaks = FALSE
      )
    )
  })
  seen <- list()
  real.expressionplot <- ExpressionPlot
  local_mocked_bindings(
    ExpressionPlot = function(...) {
      seen <<- list(...)
      real.expressionplot(...)
    }
  )
  CoveragePlot(
    object = obj, region = "chr1:780000-790000", features = "GYG2",
    expression.layer = "counts", annotation = FALSE, peaks = FALSE
  )
  expect_equal(seen$layer, "counts")
  expect_null(seen$slot)
  # expression.slot is a deprecated alias for expression.layer
  expect_warning(
    CoveragePlot(
      object = obj, region = "chr1:780000-790000", features = "GYG2",
      expression.slot = "counts", annotation = FALSE, peaks = FALSE
    ),
    class = "lifecycle_warning_deprecated"
  )
  expect_equal(seen$layer, "counts")
})

test_that("ComputeTile does not use an external vector in tidyselect", {
  obj <- setup_obj()
  cm <- CutMatrix(
    object = obj, region = GRanges("chr1:713500-714500")
  )
  groups <- Idents(obj)
  # tidyselect soft-deprecates external vectors; make deprecations errors so
  # that the check does not depend on where the call comes from
  withr::local_options(lifecycle_verbosity = "error")
  expect_no_error(
    df <- ComputeTile(cutmatrix = cm, groups = groups, window = 100, n = 5)
  )
  expect_true(all(df$name %in% rownames(cm)))
})

test_that("Coverage plots accept bigwig.type as a list", {
  obj <- setup_obj()
  seen.types <- c()
  local_mocked_bindings(
    BigwigTrack = function(region, bigwig, type = "coverage", ...) {
      seen.types <<- c(seen.types, type)
      df <- data.frame(
        position = start(region) + 0:9, score = 1:10, bw = names(bigwig)[[1]]
      )
      ggplot(df, aes(x = position, y = score)) + geom_line()
    }
  )
  # bigwig.type is documented as a single value or a list of values
  p <- CoveragePlot(
    object = obj, region = "chr1:940000-950000",
    annotation = FALSE, peaks = FALSE,
    bigwig = list(a = "a.bw", b = "b.bw", c = "c.bw"),
    bigwig.type = list("line", "coverage", "line")
  )
  expect_equal(seen.types, c("line", "coverage"))
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  # coverage track followed by one combined bigWig track; the combined bigWig
  # track has one height per type in order of appearance (2 line, 1 coverage)
  inner <- p$patches$plots[[1]]
  bw.tracks <- inner$patches$plots[[2]]
  expect_equal(bw.tracks$patches$layout$heights, c(2, 1))
  p <- MultiCoveragePlot(
    object = obj, regions = list("chr1:940000-950000", "chr1:684000-688000"),
    annotation = TRUE, peaks = TRUE,
    bigwig = list(a = "a.bw", b = "b.bw"),
    bigwig.type = list("line", "coverage")
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
})

test_that("MultiCoveragePlot ignores an empty link key", {
  obj <- setup_obj()
  # the key is present but holds no links, so no link track is produced and
  # the link colour scale must not be added to the annotation track
  Links(obj)[["linkpeaks"]] <- InteractionSet::GInteractions()
  for (pk in c(TRUE, FALSE)) {
    p <- MultiCoveragePlot(
      object = obj, regions = list("chr1:940000-950000", "chr1:684000-688000"),
      annotation = TRUE, peaks = pk
    )
    expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  }
})

# CoveragePlot normalization ---------------------------------------------------

# region covered by most of the fragments in the example fragment file
cov.norm.region <- GRanges("chr1:777500-779500")

# Coverage track data (group, position, coverage, Assay) from CoveragePlot.
# `i` selects the track: 1 is the grouped coverage track, 2 the bulk track
CovTrackData <- function(p, i = 1) {
  # unwrap nested single-element patchworks
  while (inherits(x = p, what = "patchwork") && length(x = p) == 1 &&
         inherits(x = p[[1]], what = "patchwork")) {
    p <- p[[1]]
  }
  if (inherits(x = p, what = "patchwork")) {
    p <- p[[i]]
  } else {
    expect_equal(i, 1)
  }
  df <- as.data.frame(x = p$data)
  df$group <- as.character(x = df$group)
  df$group[is.na(x = df$group)] <- "<NA>"
  df$Assay <- as.character(x = df$Assay)
  return(df[, c("group", "position", "coverage", "Assay")])
}

# Total depth per group (nCount_<assay>), computed independently of Signac
CovGroupTotals <- function(object, groups, assay = "peaks") {
  grp <- as.character(x = groups)
  grp[is.na(x = grp)] <- "<NA>"
  depth <- object[[paste0("nCount_", assay)]][names(x = groups), 1]
  totals <- tapply(X = depth, INDEX = grp, FUN = sum)
  return(totals[unique(x = grp)])
}

# Normalized coverage per group computed independently of Signac. Each
# fragment contributes cut sites at start + 1 and end + 1, as in CutMatrix
ExpectedCoverage <- function(
  object,
  groups,
  scale.factor = NULL,
  assay = "peaks",
  region = cov.norm.region,
  window = 100
) {
  groups <- setNames(
    object = as.character(x = groups), nm = names(x = groups)
  )
  groups[is.na(x = groups)] <- "<NA>"
  totals <- CovGroupTotals(object = object, groups = groups, assay = assay)
  if (is.null(x = scale.factor)) {
    scale.factor <- median(x = totals)
  }
  rstart <- start(x = region)
  rend <- end(x = region)
  rwidth <- width(x = region)
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- read.table(
    file = fpath,
    sep = "\t",
    col.names = c("chr", "start", "end", "cell", "count")
  )
  frags <- frags[
    frags$chr == as.character(x = seqnames(x = region)) &
      frags$end >= rstart & frags$start + 1 <= rend &
      frags$cell %in% names(x = groups),
  ]
  cuts <- data.frame(
    position = c(frags$start, frags$end) + 1,
    cell = c(frags$cell, frags$cell)
  )
  cuts <- cuts[cuts$position >= rstart & cuts$position <= rend, ]
  positions <- seq(from = rstart, to = rend)
  results <- lapply(X = names(x = totals), FUN = function(g) {
    pos <- cuts$position[groups[cuts$cell] == g]
    counts <- tabulate(bin = pos - rstart + 1, nbins = rwidth)
    norm <- counts / totals[[g]] * scale.factor
    smoothed <- RcppRoll::roll_sum(
      x = norm, n = window, fill = NA, align = "center"
    )
    df <- data.frame(group = g, position = positions, expected = smoothed)
    df[!is.na(x = df$expected), ]
  })
  return(do.call(what = rbind, args = results))
}

CompareCoverage <- function(observed, expected) {
  merged <- merge(x = observed, y = expected, by = c("group", "position"))
  expect_equal(nrow(x = merged), nrow(x = observed))
  expect_equal(nrow(x = merged), nrow(x = expected))
  expect_setequal(unique(x = observed$group), unique(x = expected$group))
  expect_equal(merged$coverage, merged$expected, tolerance = 1e-8)
  # make sure the comparison is not trivial
  expect_true(all(tapply(merged$expected, merged$group, max) > 0))
}

# assign cells to groups in turn, so every group has cells with fragments in
# the test region
CovMakeGroups <- function(object, labels) {
  grp <- rep(x = labels, length.out = ncol(x = object))
  names(x = grp) <- colnames(x = object)
  return(grp)
}

# setup_obj() with a copy of the peaks assay named peaks2
TwoAssayObject <- function() {
  obj <- setup_obj()
  # copying the assay reuses its key, which SeuratObject renames with a warning
  suppressWarnings(obj[["peaks2"]] <- obj[["peaks"]])
  obj$nCount_peaks2 <- obj$nCount_peaks
  return(obj)
}

CovPlot <- function(object, ...) {
  CoveragePlot(
    object = object,
    region = cov.norm.region,
    annotation = FALSE,
    peaks = FALSE,
    links = NULL,
    ymax = 1e9,
    downsample.rate = 1,
    ...
  )
}

test_that("CoveragePlot normalizes each group by its own depth", {
  object <- setup_obj()
  labels <- c("NK", "b_cells", "cDC2", "pDC")
  groups <- CovMakeGroups(object = object, labels = labels)
  object$celltype <- groups
  # group depths must differ for the test to detect a mismatch
  expect_equal(
    anyDuplicated(x = CovGroupTotals(object = object, groups = groups)), 0
  )
  # use a collation order where upper and lower case are interleaved, so that
  # C-locale (dplyr) and locale-sorted (table) group orders differ
  old.collate <- Sys.getlocale(category = "LC_COLLATE")
  on.exit(
    expr = suppressWarnings(
      Sys.setlocale(category = "LC_COLLATE", locale = old.collate)
    ),
    add = TRUE
  )
  collate.set <- suppressWarnings(
    Sys.setlocale(category = "LC_COLLATE", locale = "en_US.UTF-8")
  )
  if (!identical(x = collate.set, y = "")) {
    expect_false(
      identical(x = sort(x = labels), y = sort(x = labels, method = "radix"))
    )
  }
  p <- CovPlot(object = object, group.by = "celltype")
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(object = object, groups = groups)
  CompareCoverage(observed = observed, expected = expected)

  # explicit scale factor
  p <- CovPlot(object = object, group.by = "celltype", scale.factor = 1e4)
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(
    object = object, groups = groups, scale.factor = 1e4
  )
  CompareCoverage(observed = observed, expected = expected)
})

test_that("CoveragePlot handles factor group.by with unused levels", {
  object <- setup_obj()
  groups <- CovMakeGroups(object = object, labels = c("A", "B"))
  # an unused level, and a level order that differs from sorted order
  for (lvls in list(c("A", "Unused", "B"), c("B", "Unused", "A"))) {
    object$fgroup <- factor(x = groups, levels = lvls)
    p <- CovPlot(object = object, group.by = "fgroup")
    observed <- CovTrackData(p = p)
    expected <- ExpectedCoverage(object = object, groups = groups)
    CompareCoverage(observed = observed, expected = expected)
  }
  # active identities with an unused level (group.by = NULL)
  Idents(object = object) <- factor(x = groups, levels = c("B", "C", "A"))
  p <- CovPlot(object = object)
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(object = object, groups = groups)
  CompareCoverage(observed = observed, expected = expected)
})

test_that("CoveragePlot normalizes by depth of the plotted cells only", {
  object <- setup_obj()
  groups <- CovMakeGroups(object = object, labels = c("A", "B"))
  object$grp <- groups
  # keep half of group A and all of group B
  a.cells <- names(x = groups)[groups == "A"]
  cells.use <- c(
    a.cells[seq_len(length.out = length(x = a.cells) / 2)],
    names(x = groups)[groups == "B"]
  )
  p <- CovPlot(object = object, group.by = "grp", cells = cells.use)
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(object = object, groups = groups[cells.use])
  CompareCoverage(observed = observed, expected = expected)

  # same with idents
  p <- CovPlot(
    object = object, group.by = "grp", idents = "A", scale.factor = 1e4
  )
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(
    object = object, groups = groups[a.cells], scale.factor = 1e4
  )
  CompareCoverage(observed = observed, expected = expected)
})

test_that("CoveragePlot bulk track matches a single plotted group", {
  object <- setup_obj()
  groups <- CovMakeGroups(object = object, labels = c("A", "B"))
  object$grp <- groups
  p <- CovPlot(
    object = object, group.by = "grp", idents = "A", show.bulk = TRUE
  )
  group.track <- CovTrackData(p = p, i = 1)
  bulk.track <- CovTrackData(p = p, i = 2)
  expect_equal(unique(x = group.track$group), "A")
  expect_equal(unique(x = bulk.track$group), "All cells")
  merged <- merge(
    x = group.track,
    y = bulk.track,
    by = "position",
    suffixes = c(".group", ".bulk")
  )
  expect_equal(nrow(x = merged), nrow(x = group.track))
  expect_true(max(merged$coverage.group) > 0)
  expect_equal(merged$coverage.bulk, merged$coverage.group, tolerance = 1e-8)

  # bulk track normalized by the depth of all plotted cells
  cells.use <- head(x = colnames(x = object), n = 60)
  p <- CovPlot(
    object = object, group.by = "grp", cells = cells.use,
    scale.factor = 1e4, show.bulk = TRUE
  )
  bulk.track <- CovTrackData(p = p, i = 2)
  bulk.groups <- setNames(
    object = rep(x = "All cells", length.out = length(x = cells.use)),
    nm = cells.use
  )
  expected <- ExpectedCoverage(
    object = object, groups = bulk.groups, scale.factor = 1e4
  )
  CompareCoverage(observed = bulk.track, expected = expected)
})

test_that("CoveragePlot default scale factor has no spurious NA group", {
  object <- setup_obj()
  # single group: the default scale factor equals the group depth, so the
  # track is the smoothed raw cut-site count
  groups <- CovMakeGroups(object = object, labels = "A")
  object$grp <- groups
  p <- CovPlot(object = object, group.by = "grp")
  observed <- CovTrackData(p = p)
  expected <- ExpectedCoverage(
    object = object, groups = groups, scale.factor = sum(object$nCount_peaks)
  )
  CompareCoverage(observed = observed, expected = expected)
  CompareCoverage(
    observed = observed,
    expected = ExpectedCoverage(object = object, groups = groups)
  )

  # cells with an NA group are plotted as their own group, normalized by
  # their own depth
  groups <- CovMakeGroups(object = object, labels = c("A", "B", NA))
  object$grp <- groups
  p <- CovPlot(object = object, group.by = "grp")
  observed <- CovTrackData(p = p)
  expect_setequal(unique(x = observed$group), c("A", "B", "<NA>"))
  expected <- ExpectedCoverage(object = object, groups = groups)
  CompareCoverage(observed = observed, expected = expected)

  # internal group totals contain only the plotted groups
  grp <- factor(x = groups, levels = c("C", "B", "A"))
  names(x = grp) <- names(x = groups)
  totals <- GroupTotalCounts(object = object, assay = "peaks", groups = grp)
  expect_equal(names(x = totals), c("A", "B", NA))
  expect_equal(
    unname(obj = totals),
    c(
      sum(object$nCount_peaks[which(x = groups == "A")]),
      sum(object$nCount_peaks[which(x = groups == "B")]),
      sum(object$nCount_peaks[is.na(x = groups)])
    )
  )
  totals <- GroupTotalCounts(
    object = object, assay = "peaks", groups = grp[!is.na(x = grp)]
  )
  expect_equal(names(x = totals), c("A", "B"))
})

test_that("CoveragePlot uses the depth of each assay", {
  object <- TwoAssayObject()
  # a depth that is not proportional to nCount_peaks
  object$nCount_peaks2 <- object$nCount_peaks + seq_len(ncol(x = object))
  groups <- CovMakeGroups(object = object, labels = c("A", "B", "C"))
  object$grp <- groups
  p <- CovPlot(
    object = object, group.by = "grp", assay = list("peaks", "peaks2"),
    show.bulk = TRUE
  )
  group.track <- CovTrackData(p = p, i = 1)
  bulk.track <- CovTrackData(p = p, i = 2)
  bulk.groups <- setNames(
    object = rep(x = "All cells", length.out = ncol(x = object)),
    nm = colnames(x = object)
  )
  for (assay in c("peaks", "peaks2")) {
    totals <- CovGroupTotals(object = object, groups = groups, assay = assay)
    expected <- ExpectedCoverage(
      object = object, groups = groups, assay = assay
    )
    CompareCoverage(
      observed = group.track[group.track$Assay == assay, ],
      expected = expected
    )
    # the bulk track uses the assay's depth and default scale factor
    expected <- ExpectedCoverage(
      object = object, groups = bulk.groups, assay = assay,
      scale.factor = median(x = totals)
    )
    CompareCoverage(
      observed = bulk.track[bulk.track$Assay == assay, ],
      expected = expected
    )
  }
})

test_that("ExpressionPlot gives the same values for split layers", {
  objs <- SplitLayerObjects()
  # interleave the cells of the RNA layers so that they are not in the order
  # of the object
  objs$split[["RNA"]] <- SplitAssayInterleaved(
    assay = objs$joined[["RNA"]]
  )
  PlotData <- function(p) {
    df <- p$data
    df <- df[order(df$gene, df$group, df$expression), ]
    rownames(x = df) <- NULL
    return(df)
  }
  features <- c("ASMTL", "PLCXD1")
  for (feat in list(features[1], features)) {
    p.split <- ExpressionPlot(
      object = objs$split, features = feat, assay = "RNA"
    )
    p.joined <- ExpressionPlot(
      object = objs$joined, features = feat, assay = "RNA"
    )
    for (i in seq_along(along.with = feat)) {
      expect_identical(
        object = PlotData(p = p.split[[i]]),
        expected = PlotData(p = p.joined[[i]])
      )
    }
  }
  p.split <- ExpressionPlot(
    object = objs$split, features = features[1], assay = "RNA", idents = "g2"
  )
  p.joined <- ExpressionPlot(
    object = objs$joined, features = features[1], assay = "RNA", idents = "g2"
  )
  expect_identical(
    object = PlotData(p = p.split[[1]]),
    expected = PlotData(p = p.joined[[1]])
  )
})

# Coverage track edge cases ----------------------------------------------------

# the coverage track of a CoveragePlot (a single-track patchwork)
CoverageOnly <- function(object, ...) {
  p <- CoveragePlot(
    object = object, annotation = FALSE, peaks = FALSE, links = NULL, ...
  )
  class(x = p) <- setdiff(x = class(x = p), y = "patchwork")
  p$patches <- NULL
  return(p)
}

test_that("CoveragePlot overlays rather than stacks multiple assays", {
  obj <- TwoAssayObject()
  p <- CoverageOnly(
    object = obj, region = "chr1:777500-779500",
    assay = list("peaks", "peaks2")
  )
  built <- ggplot_build(p)
  area <- built@data[[1]]
  # stacked areas would start above zero and reach twice the coverage
  expect_true(all(area$ymin == 0))
  expect_equal(max(area$ymax), max(p$data$coverage))
})

test_that("CoveragePlot handles narrow regions, window and downsampling", {
  obj <- setup_obj()
  # region narrower than the smoothing window: the window is limited to half
  # the region, so at least half of the 51 positions keep a value
  p <- CoverageOnly(
    object = obj, region = "chr1:778600-778650", downsample.rate = 1
  )
  expect_true(all(table(p$data$group) >= 26))
  expect_gte(diff(x = range(p$data$position)), 25)
  expect_s3_class(ggplot_build(p), "ggplot_built")
  # with downsampling each group still has several positions
  p <- CoverageOnly(object = obj, region = "chr1:778600-778650")
  expect_true(all(table(p$data$group) >= 2))
  expect_gt(length(x = unique(x = p$data$position)), 1)
  # NULL window means no smoothing, like NA
  p.null <- CoverageOnly(
    object = obj, region = "chr1:777500-779500", window = NULL
  )
  p.na <- CoverageOnly(
    object = obj, region = "chr1:777500-779500", window = NA
  )
  expect_equal(p.null$data, p.na$data)
  # a downsampling rate that keeps less than one position
  p <- CoverageOnly(
    object = obj, region = "chr1:777500-779500", downsample.rate = 1e-5
  )
  # two positions per group, enough to draw an area
  expect_true(all(table(p$data$group) == 2))
  expect_s3_class(ggplot_build(p), "ggplot_built")
})

test_that("Coverage and tile plots show zero for absent chromosomes", {
  obj <- setup_obj()
  p <- CoverageOnly(object = obj, region = "chr2:777500-779500")
  expect_true(all(p$data$coverage == 0))
  expect_s3_class(ggplot_build(p), "ggplot_built")
  p <- CoveragePlot(
    object = obj, region = "chr2:777500-779500", tile = TRUE,
    annotation = FALSE, peaks = FALSE, links = NULL
  )
  expect_s3_class(p, "patchwork")
  p <- TilePlot(object = obj, region = "chr2:777500-779500")
  expect_true(all(p$data$value == 0))
  expect_s3_class(ggplot_build(p), "ggplot_built")
})

test_that("CoveragePlot avi works when the assay has no annotation", {
  obj <- setup_obj()
  assay <- obj[["peaks"]]
  Annotation(object = assay) <- NULL
  avi <- data.frame(
    chromosome = "chr1", position = rep(c(782100, 785000), each = 3),
    ref = "A", alt = rep(c("C", "G", "T"), times = 2), MAX_ABS_ATAC = runif(6)
  )
  n.avi <- 0
  local_mocked_bindings(AVITrack = function(...) {
    n.avi <<- n.avi + 1
    ggplot()
  })
  # no annotation and no genome: the check is skipped and the track is drawn
  obj[["peaks"]] <- assay
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000", avi = avi,
    annotation = FALSE, peaks = FALSE, links = NULL
  )
  expect_s3_class(p, "patchwork")
  expect_equal(n.avi, 1)
  # no annotation, but the assay ranges have a non-hg38 genome
  gr <- granges(x = assay)
  genome(x = gr) <- "hg19"
  assay@ranges <- gr
  obj[["peaks"]] <- assay
  expect_warning(
    p <- CoveragePlot(
      object = obj, region = "chr1:780000-790000", avi = avi,
      annotation = FALSE, peaks = FALSE, links = NULL
    ),
    regexp = "hg38 only"
  )
  expect_s3_class(p, "patchwork")
  expect_equal(n.avi, 1)
})

test_that("CoveragePlot checks the AVI genome with a vector of assays", {
  obj <- TwoAssayObject()
  avi <- data.frame(
    chromosome = "chr1", position = rep(c(782100, 785000), each = 3),
    ref = "A", alt = rep(c("C", "G", "T"), times = 2), MAX_ABS_ATAC = runif(6)
  )
  n.avi <- 0
  local_mocked_bindings(AVITrack = function(...) {
    n.avi <<- n.avi + 1
    ggplot()
  })
  for (assay in c("peaks", "peaks2")) {
    a <- obj[[assay]]
    Annotation(object = a) <- NULL
    obj[[assay]] <- a
  }
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000", avi = avi,
    assay = c("peaks", "peaks2"), annotation = FALSE, peaks = FALSE,
    links = NULL
  )
  expect_s3_class(p, "patchwork")
  expect_equal(n.avi, 1)
})

test_that("Coverage plots accept links = TRUE or FALSE", {
  obj <- setup_obj()
  gi <- InteractionSet::GInteractions(
    GRanges("chr1", IRanges(c(782000, 786000), c(782500, 786500))),
    GRanges("chr1", IRanges(c(784000, 788000), c(784500, 788500)))
  )
  gi$score <- c(0.6, 0.8)
  Links(obj) <- list(linkpeaks = gi)
  keys <- character()
  local_mocked_bindings(LinkPlot = function(object, region, key, ...) {
    keys <<- c(keys, key)
    NULL
  })
  for (plot.fn in c("CoveragePlot", "MultiCoveragePlot")) {
    plot.args <- list(object = obj, annotation = FALSE, peaks = FALSE)
    if (plot.fn == "CoveragePlot") {
      plot.args$region <- "chr1:780000-790000"
    } else {
      plot.args$regions <- list("chr1:780000-790000")
    }
    keys <- character()
    p <- do.call(what = plot.fn, args = c(plot.args, links = FALSE))
    expect_s3_class(p, "patchwork")
    expect_length(object = keys, n = 0)
    p <- do.call(what = plot.fn, args = c(plot.args, links = TRUE))
    expect_s3_class(p, "patchwork")
    expect_equal(object = keys, expected = "linkpeaks")
    expect_error(
      object = do.call(what = plot.fn, args = c(plot.args, links = 1)),
      regexp = "links must be NULL, TRUE, FALSE or a character vector"
    )
  }
})

# MultiCoveragePlot / PeakPlot / RegionPlot / FragmentHistogram ----------------

test_that("MultiCoveragePlot accepts a GRanges of regions", {
  obj <- setup_obj()
  regions <- GRanges(c("chr1:777500-779500", "chr1:780000-782000"))
  p <- MultiCoveragePlot(
    object = obj, regions = regions, annotation = FALSE, peaks = FALSE,
    links = NULL
  )
  expect_s3_class(p, "patchwork")
  # the last region's plot is the patchwork itself
  expect_length(p$patches$plots, 1)
  expect_s3_class(p$patches$plots[[1]], "ggplot")
})

test_that("PeakPlot accepts a gene name", {
  gene <- Annotation(object = atac_small)$gene_name[1]
  p <- PeakPlot(object = atac_small, region = gene)
  coords <- LookupGeneCoords(object = atac_small, gene = gene)
  expect_equal(
    ggplot_build(p)@layout$panel_params[[1]]$x$limits,
    c(start(x = coords), end(x = coords))
  )
})

test_that("RegionPlot uses nrow", {
  obj <- setup_obj()
  rm <- RegionMatrix(
    object = obj, regions = granges(x = obj)[1:20], key = "rm",
    upstream = 500, downstream = 500, verbose = FALSE
  )
  p <- RegionPlot(object = rm, nrow = 1)
  layout <- ggplot_build(p)@layout$layout
  expect_gt(nrow(x = layout), 1)
  expect_true(all(layout$ROW == 1))
})

test_that("FragmentHistogram warns when no fragments are in the region", {
  obj <- setup_obj()
  expect_warning(
    p <- FragmentHistogram(object = obj, region = "chr1:1-1000"),
    regexp = "No fragments"
  )
  expect_s3_class(ggplot_build(p), "ggplot_built")
})

# Plots use the requested assay ------------------------------------------------

test_that("AnnotationPlot, LinkPlot and MotifPlot use the requested assay", {
  obj <- atac_small
  gi <- InteractionSet::GInteractions(
    GRanges("chr1", IRanges(c(782000, 786000), c(782500, 786500))),
    GRanges("chr1", IRanges(c(784000, 788000), c(784500, 788500)))
  )
  gi$score <- c(0.6, 0.8)
  Links(object = obj[["peaks"]]) <- list(linkpeaks = gi)
  DefaultAssay(object = obj) <- "RNA"
  p <- AnnotationPlot(
    object = obj, region = "chr1:29554-39554", assay = "peaks"
  )
  expect_s3_class(p, "ggplot")
  skip_if_not_installed("ggforce")
  p <- LinkPlot(
    object = obj, region = "chr1:780000-790000", key = "linkpeaks",
    assay = "peaks"
  )
  expect_equal(length(x = unique(x = p$data$group)), 2)
  skip_if_not_installed("ggseqlogo")
  motif.names <- GetMotifData(
    object = obj, assay = "peaks", slot = "motif.names"
  )
  p <- MotifPlot(object = obj, motifs = motif.names[[1]], assay = "peaks")
  expect_s3_class(p, "ggplot")
})

test_that("LinkPlot drops trans links and sizes lines by absolute score", {
  skip_if_not_installed("ggforce")
  obj <- atac_small
  gi <- InteractionSet::GInteractions(
    GRanges(c("chr1", "chr1", "chr1"), IRanges(
      c(782000, 786000, 783000), c(782500, 786500, 783500)
    )),
    GRanges(c("chr1", "chr1", "chr2"), IRanges(
      c(784000, 788000, 784000), c(784500, 788500, 784500)
    ))
  )
  gi$score <- c(-0.9, 0.2, 0.5)
  Links(object = obj) <- list(linkpeaks = gi)
  p <- LinkPlot(
    object = obj, region = "chr1:780000-790000", key = "linkpeaks",
    scale.linewidth = TRUE
  )
  # the chr1-chr2 link is not drawn
  expect_setequal(unique(x = p$data$score), c(-0.9, 0.2))
  built <- ggplot_build(p)
  lines <- built@data[[1]]
  width.strong <- unique(x = lines$linewidth[lines$group == 1])
  width.weak <- unique(x = lines$linewidth[lines$group == 2])
  expect_gt(width.strong, width.weak)
  expect_equal(built@plot@labels$linewidth, "|score|")
})

# BigwigTrack ------------------------------------------------------------------

MakeTestBigwigs <- function(n = 3) {
  files <- vapply(X = seq_len(length.out = n), FUN = function(i) {
    set.seed(i)
    gr <- GRanges(
      seqnames = "chr1",
      ranges = IRanges(start = seq(1, 20000, by = 50), width = 50),
      score = runif(n = 400, min = 0, max = 10)
    )
    seqlengths(x = gr) <- c(chr1 = 30000)
    f <- tempfile(fileext = ".bw")
    rtracklayer::export.bw(object = gr, con = f)
    return(f)
  }, FUN.VALUE = character(length = 1))
  names(x = files) <- letters[seq_len(length.out = n)]
  return(as.list(x = files))
}

test_that("BigwigTrack downsamples each track reproducibly", {
  skip_on_os("windows")
  skip_if_not_installed("rtracklayer")
  bw <- MakeTestBigwigs()
  p1 <- BigwigTrack(region = "chr1:5001-15000", bigwig = bw, smooth = NULL)
  p2 <- BigwigTrack(region = "chr1:5001-15000", bigwig = bw, smooth = NULL)
  # 10 kb at the default rate of 0.1 is 1000 positions per track
  expect_equal(as.vector(x = table(p1$data$bw)), rep(1000, 3))
  expect_identical(p1$data, p2$data)
})

test_that("BigwigTrack heatmap tiles span the region", {
  skip_on_os("windows")
  skip_if_not_installed("rtracklayer")
  bw <- MakeTestBigwigs(n = 1)
  p <- BigwigTrack(
    region = "chr1:5001-15000", bigwig = bw, type = "heatmap", smooth = 200
  )
  # the tiles cover the region exactly, in bp
  tile.start <- p$data$position - (p$data$tile.width - 1) / 2
  tile.end <- p$data$position + (p$data$tile.width - 1) / 2
  expect_equal(min(tile.start), 5001)
  expect_equal(max(tile.end), 15000)
  expect_equal(sum(p$data$tile.width), 10000)
  p <- BigwigTrack(
    region = "chr1:5001-15000", bigwig = bw, type = "heatmap", smooth = NULL
  )
  expect_equal(nrow(x = p$data), 10000)
  expect_s3_class(ggplot_build(p), "ggplot_built")
})

test_that("BigwigTrack applies ymax to every track type", {
  skip_on_os("windows")
  skip_if_not_installed("rtracklayer")
  bw <- MakeTestBigwigs(n = 1)
  for (type in c("line", "coverage")) {
    p <- BigwigTrack(
      region = "chr1:5001-15000", bigwig = bw, type = type, ymax = 2
    )
    expect_equal(
      ggplot_build(p)@layout$panel_params[[1]]$y$limits, c(0, 2),
      info = type
    )
  }
  p <- BigwigTrack(
    region = "chr1:5001-15000", bigwig = bw, type = "heatmap", ymax = 2
  )
  expect_lte(max(p$data$score), 2)
  fill.scale <- ggplot_build(p)@plot@scales$get_scales("fill")
  expect_equal(fill.scale$get_limits(), c(0, 2))
})

test_that("CoveragePlot numeric ymax does not set the bigWig axis", {
  skip_on_os("windows")
  skip_if_not_installed("rtracklayer")
  obj <- setup_obj()
  set.seed(1)
  gr <- GRanges(
    seqnames = "chr1",
    ranges = IRanges(start = seq(777001, 780000, by = 50), width = 50),
    score = runif(n = 60, min = 0, max = 2)
  )
  seqlengths(x = gr) <- c(chr1 = 1e6)
  f <- tempfile(fileext = ".bw")
  rtracklayer::export.bw(object = gr, con = f)
  p <- CoveragePlot(
    object = obj, region = "chr1:777500-779500", bigwig = list(a = f),
    ymax = 50, annotation = FALSE, peaks = FALSE, links = NULL
  )
  # find each track by the columns of its data
  ymax.of <- function(column) {
    plots <- Filter(
      f = function(x) column %in% colnames(x = x$data),
      x = FlattenPlots(p = p)
    )
    expect_length(object = plots, n = 1)
    ggplot_build(plots[[1]])@layout$panel_params[[1]]$y$limits[[2]]
  }
  # the coverage ymax is in coverage units; the bigWig keeps its own scale
  expect_equal(ymax.of(column = "coverage"), 50)
  expect_lte(ymax.of(column = "bw"), 2)
})

# ExpressionPlot layout --------------------------------------------------------

test_that("ExpressionPlot names each gene once without a y-axis title", {
  obj <- setup_obj()
  features <- c("ASMTL", "PLCXD1")
  p <- ExpressionPlot(object = obj, features = features, assay = "RNA")
  for (i in seq_along(along.with = features)) {
    built <- ggplot_build(p[[i]])
    expect_equal(built@plot@labels$title, features[[i]])
    expect_s3_class(built@plot@theme$axis.title.y, "ggplot2::element_blank")
    expect_s3_class(built@plot@theme$axis.ticks.y, "ggplot2::element_blank")
    # the y-axis is not moved to an invalid "top" position
    expect_equal(built@layout$panel_params[[1]]$y$position, "left")
  }
})

# PlotFootprint axis limits ----------------------------------------------------

FootprintTestData <- function() {
  positions <- -100:100
  dip <- ifelse(test = abs(x = positions) < 5, yes = 0.2, no = 1)
  obs <- data.frame(
    group = rep(x = c("A", "B"), each = length(x = positions)),
    position = rep(x = positions, times = 2),
    count = 1,
    norm.value = rep(x = dip, times = 2),
    feature = "motif1",
    class = "Observed"
  )
  expect <- data.frame(
    group = "A",
    position = positions,
    count = 1,
    norm.value = 1,
    feature = "motif1",
    class = "Expected"
  )
  return(rbind(obs, expect))
}

test_that("PlotFootprint errors clearly when no cells have footprint data", {
  set.seed(1)
  ncells <- ncol(x = atac_small)
  mat <- matrix(data = runif(n = ncells * 201), nrow = ncells)
  agg <- CreateRegionAggregationObject(
    mat = mat,
    regions = GRanges(
      seqnames = "chr1", ranges = IRanges(start = c(100, 1000), width = 1)
    ),
    upstream = 100L,
    downstream = 100L,
    name = "TF1",
    cells = paste0("other_", colnames(x = atac_small))
  )
  obj <- atac_small
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(TF1 = agg)
  expect_error(
    object = suppressWarnings(PlotFootprint(object = obj, features = "TF1")),
    regexp = "Footprinting data not found"
  )
})

test_that("PlotFootprint handles tied groups and no normalization", {
  local_mocked_bindings(
    GetFootprintData = function(...) FootprintTestData(),
    GetMotifSize = function(...) c(motif1 = 10)
  )
  # both groups have identical (tied) flanking accessibility, which must still
  # give a single pair of y-axis limits
  for (norm in list("subtract", "divide", NULL)) {
    p <- PlotFootprint(
      object = atac_small, features = "motif1", label = FALSE,
      show.expected = FALSE, normalization = norm
    )
    limits <- p[[1]]@scales$get_scales("y")$limits
    expect_length(limits, 2)
    expect_s3_class(ggplot_build(p[[1]]), "ggplot_built")
  }
  # without normalization the footprint dip is kept on the axis
  p <- PlotFootprint(
    object = atac_small, features = "motif1", label = FALSE,
    show.expected = FALSE, normalization = NULL
  )
  limits <- p[[1]]@scales$get_scales("y")$limits
  expect_lte(limits[[1]], 0.2)
  built <- ggplot_build(p[[1]])
  expect_false(anyNA(x = built@data[[1]]$y))
})

# DensityScatter ---------------------------------------------------------------

test_that("get_density gives a density for every point when subsampling", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("fields")
  set.seed(42)
  x <- rnorm(n = 2000)
  y <- x + rnorm(n = 2000)
  # extreme points are unlikely to be in a small subsample
  x <- c(x, 10)
  y <- c(y, -10)
  dens <- Signac:::get_density(x = x, y = y, n_sub = 100, h = c(1, 1))
  expect_false(anyNA(x = dens))
  expect_length(dens, length(x = x))
})

# Other plots and tracks -------------------------------------------------------

test_that("DepthCor handles subset reductions and edge values of n", {
  obj <- atac_small
  # a reduction computed on a subset of the cells
  suppressWarnings(
    obj[["lsi.sub"]] <- subset(obj[["lsi"]], cells = colnames(obj)[1:50])
  )
  p <- DepthCor(object = obj, reduction = "lsi.sub", n = 5)
  expect_equal(nrow(p$data), 5)
  # more components than the reduction holds plots them all with a warning
  expect_warning(
    p <- DepthCor(object = atac_small, n = 60),
    regexp = "contains 50"
  )
  expect_equal(nrow(p$data), 50)
  # a single component can be drawn
  p <- DepthCor(object = atac_small, n = 1)
  expect_equal(nrow(p$data), 1)
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("CombineTracks gives the documented default widths", {
  p1 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  p2 <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_line()
  ep <- ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) + geom_point()
  combined <- CombineTracks(plotlist = list(p1, p2), expression.plot = ep)
  expect_equal(combined$patches$layout$widths, c(8, 1))
})

test_that("AVITrack matches chromosome names with or without chr prefix", {
  avi <- data.frame(
    chromosome = "1", position = c(713600, 713800), ref = "A", alt = "C",
    MAX_ABS_ATAC = c(0.5, 1)
  )
  p <- AVITrack(avi = avi, region = "chr1:713500-714500", features = NULL)
  expect_gt(sum(abs(p$data$value)), 0)
})

test_that("ComputeTile drops cells without a group", {
  obj <- setup_obj()
  region <- GRanges("chr1:713500-714500")
  cutmat <- CutMatrix(object = obj, region = region)
  groups <- Idents(obj)
  groups[1:10] <- NA
  for (ord in c("total", "random")) {
    df <- ComputeTile(cutmatrix = cutmat, groups = groups, order = ord)
    expect_false(anyNA(df$group))
    expect_false(any(df$name %in% names(groups)[1:10]))
  }
})

test_that("TilePlot spans the region and uses only the requested idents", {
  obj <- setup_obj()
  p <- TilePlot(
    object = obj, region = "chr1:713500-714500", tile.size = 300,
    idents = "1"
  )
  expect_equal(unique(as.character(p$data$group)), "1")
  # the x-axis spans the region even though the trailing partial tile is
  # dropped
  expect_equal(p$coordinates$limits$x, c(713500, 714500))
})

test_that("TilePlot draws the tiles at the edges of the region", {
  obj <- setup_obj()
  for (region in c("chr1:713500-714500", "chr1:713500-714499")) {
    p <- TilePlot(object = obj, region = region, tile.size = 100)
    tiles <- ggplot2::layer_data(plot = p)
    expect_false(anyNA(x = tiles[, c("xmin", "xmax")]))
    expect_equal(object = nrow(x = tiles), expected = nrow(x = p$data))
    expect_no_warning(object = ggplot2::ggplotGrob(x = p))
  }
})

test_that("GWASTrack handles zero p-values and existing r2 and pip columns", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = c(781000, 785000, 786000),
    p_value = c(0, 1e-3, 1e-9), variant_id = c("rs1", "rs2", "rs3"),
    r2 = c(0.1, 0.5, 0.9), pip = 0.5
  )
  p <- GWASTrack(gwas = gwas, region = "chr1:780000-790000")
  # the zero p-value is drawn at the largest finite value
  expect_true(all(is.finite(p$data$log10p)))
  expect_equal(p$data$log10p[[1]], 9)
  built <- ggplot2::ggplot_build(p)
  expect_true(all(is.finite(built$layout$panel_params[[1]]$y.range)))
  # LD and credible set files replace the columns already in the data
  ld <- tempfile(fileext = ".tsv")
  writeLines(
    c("chromosome\tposition\tr2", "chr1\t781000\t0.3", "chr1\t785000\t0.95"),
    ld
  )
  cs <- tempfile(fileext = ".tsv")
  writeLines(c("chromosome\tposition\tpip\tcs", "chr1\t786000\t0.8\t1"), cs)
  p <- GWASTrack(
    gwas = gwas, region = "chr1:780000-790000", ld.file = ld,
    credset.file = cs
  )
  df <- p$data[order(p$data$base_pair_location), ]
  expect_equal(df$r2, c(0.3, 0.95, NA))
  expect_equal(df$pip, c(NA, NA, 0.8))
  expect_equal(df$in_credset, c(FALSE, FALSE, TRUE))
  expect_false(any(grepl("\\.(x|y)$", colnames(df))))
})

test_that("CoveragePlot splits per-GWAS vectors and tolerates empty regions", {
  obj <- setup_obj()
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = c(781000, 785000),
    p_value = c(1e-3, 1e-9), variant_id = c("rs1", "rs2")
  )
  ld1 <- tempfile(fileext = ".tsv")
  writeLines(c("chromosome\tposition\tr2", "chr1\t781000\t0.3"), ld1)
  ld2 <- tempfile(fileext = ".tsv")
  writeLines(c("chromosome\tposition\tr2", "chr1\t785000\t0.9"), ld2)
  seen <- list()
  local_mocked_bindings(
    LoadLDData = function(ld.file, ...) {
      seen[[length(seen) + 1]] <<- ld.file
      data.frame(chromosome = "chr1", base_pair_location = 1L, r2 = 0)
    }
  )
  p <- CoveragePlot(
    object = obj, region = "chr1:780000-790000",
    gwas = list(a = gwas, b = gwas), gwas.ld.file = c(ld1, ld2),
    gwas.ld.lead.snp = c("rs1", "rs2"),
    annotation = FALSE, peaks = FALSE
  )
  # each GWAS dataset gets its own LD file
  expect_equal(seen, list(ld1, ld2))
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  expect_error(
    CoveragePlot(
      object = obj, region = "chr1:780000-790000",
      gwas = list(a = gwas, b = gwas), gwas.ld.file = c(ld1, ld2, ld1),
      annotation = FALSE, peaks = FALSE
    ),
    regexp = "one value for each GWAS dataset"
  )
  # a region without variants gives an empty GWAS track
  expect_warning(
    p <- CoveragePlot(
      object = obj, region = c("chr1:780000-790000", "chr1:713500-714500"),
      gwas = gwas, annotation = FALSE, peaks = FALSE
    ),
    regexp = "No GWAS data found in region"
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
})

test_that("CoverageTrack spans the region and filters highlights", {
  obj <- setup_obj()
  region <- "chr1:713500-714500"
  p <- CoverageOnly(object = obj, region = region, window = 200)
  # smoothing drops positions at the region ends, but the axis spans the
  # whole region so that the track lines up with the other tracks
  expect_gt(min(p$data$position), 713500)
  expect_equal(p$scales$get_scales("x")$limits, c(713500, 714500))
  # highlights outside the region or on another chromosome are not drawn
  rh <- GRanges(c("chr1:100-200", "chr2:713600-713700", "chr1:713600-713700"))
  rect.layers <- function(p) {
    Filter(f = function(l) inherits(l$geom, "GeomRect"), x = p$layers)
  }
  p <- CoverageOnly(object = obj, region = region, region.highlight = rh)
  rect <- rect.layers(p = p)
  expect_length(rect, 1)
  expect_equal(rect[[1]]$data$start, 713600)
  expect_equal(rect[[1]]$data$end, 713700)
  built <- ggplot2::ggplot_build(p)
  expect_equal(built$layout$panel_scales_x[[1]]$limits, c(713500, 714500))
  # no highlight overlapping the region adds no layer
  p <- CoverageOnly(object = obj, region = region, region.highlight = rh[1:2])
  expect_length(rect.layers(p = p), 0)
})

test_that("CoverageTrack separate scale leaves an assay without signal at 0", {
  obj <- TwoAssayObject()
  # the second assay has no insertions in the region
  local_mocked_bindings(
    CutMatrix = function(object, region, assay = NULL, cells = NULL, ...) {
      m <- Matrix::sparseMatrix(
        i = 1, j = 1, x = 0,
        dims = c(length(cells), IRanges::width(region)),
        dimnames = list(cells, NULL)
      )
      if (assay == "peaks") {
        m[1, ] <- 1
      }
      m
    }
  )
  p <- CoverageOnly(
    object = obj, region = "chr1:713500-714500",
    assay = list("peaks", "peaks2"), assay.scale = "separate"
  )
  cov <- p$data$coverage[p$data$Assay == "peaks2"]
  expect_false(anyNA(cov))
  expect_true(all(cov == 0))
})

test_that("SingleCoveragePlot accepts a character vector of assays", {
  obj <- TwoAssayObject()
  p <- CoverageOnly(
    object = obj, region = "chr1:713500-714500",
    assay = c("peaks", "peaks2")
  )
  expect_setequal(as.character(unique(p$data$Assay)), c("peaks", "peaks2"))
})

test_that("split_body keeps arrows within the gene body", {
  df <- data.frame(
    seqnames = "chr1", start = 100, end = 100, strand = "+", tx_id = "a",
    gene_name = "g", gene_biotype = "x", plot_key = "k"
  )
  # a body clipped to one base has no room for an arrow
  expect_null(Signac:::split_body(df = df, width = 10))
  df$end <- 101
  arrows <- Signac:::split_body(df = df, width = 10)
  expect_equal(arrows$start, 100)
  expect_equal(arrows$end, 101)
  df$end <- 150
  arrows <- Signac:::split_body(df = df, width = 10)
  expect_true(all(arrows$start >= 100 & arrows$end <= 150))
})

test_that("AnnotationPlot handles exon-less and unstranded genes", {
  obj <- atac_small
  ann <- Annotation(obj)
  samd11 <- sort(ann[ann$gene_name == "SAMD11"])
  # an intron range of SAMD11 recorded as a gap feature
  gap <- samd11[1]
  start(gap) <- end(samd11[1]) + 1
  end(gap) <- start(samd11[2]) - 1
  gap$type <- "gap"
  intron <- GRanges(
    seqnames = "chr1", ranges = IRanges(start(gap) + 10, start(gap) + 50)
  )
  # a gene that overlaps the region only through a non-exon feature and has
  # no exons cannot be drawn, and gives an empty plot
  ann.noexon <- c(ann[ann$gene_name != "SAMD11"], gap)
  Annotation(obj) <- ann.noexon
  p <- AnnotationPlot(object = obj, region = intron)
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  # with exons, a gene seen through a gap feature is still drawn
  Annotation(obj) <- c(ann, gap)
  p <- AnnotationPlot(object = obj, region = intron)
  expect_true("SAMD11" %in% p$layers[[2]]$data$gene_name)
  # unstranded genes get no direction arrows
  ann.star <- ann
  strand(ann.star)[ann.star$gene_name == "SAMD11"] <- "*"
  Annotation(obj) <- ann.star
  p <- AnnotationPlot(object = obj, region = "chr1:923000-945000")
  arrows <- Filter(function(l) !is.null(l$geom_params$arrow), p$layers)
  arrow.genes <- unlist(lapply(arrows, function(l) l$data$gene_name))
  expect_false("SAMD11" %in% arrow.genes)
  # arrows lie within the plotted region, so none is dropped by the x-axis
  # limits
  Annotation(obj) <- ann
  p <- AnnotationPlot(object = obj, region = "chr1:923000-945000")
  arrows <- Filter(function(l) !is.null(l$geom_params$arrow), p$layers)
  arrow.df <- do.call(rbind, lapply(arrows, function(l) l$data))
  expect_true(all(arrow.df$start >= 923000 & arrow.df$end <= 945000))
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("MultiCoveragePlot handles several link keys and keeps legends off", {
  obj <- setup_obj()
  pk <- granges(obj)
  inreg <- pk[IRanges::overlapsAny(pk, GRanges("chr1:810000-880000"))]
  gi <- InteractionSet::GInteractions(inreg[c(1, 2)], inreg[c(4, 5)])
  gi$score <- c(0.2, -0.3)
  Links(obj)[["a"]] <- gi
  gi.b <- gi
  gi.b$score <- c(0.9, 0.8)
  Links(obj)[["b"]] <- gi.b
  regions <- list("chr1:810000-880000", "chr1:940000-950000")
  p <- MultiCoveragePlot(object = obj, regions = regions, links = c("a", "b"))
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  plots <- FlattenPlots(p = p)
  # every link plot shares one colour scale covering the scores of all keys
  link.plots <- Filter(
    function(x) "score" %in% colnames(x$data) && is.numeric(x$data$score),
    plots
  )
  expect_gte(length(link.plots), 2)
  for (lp in link.plots) {
    expect_equal(lp$scales$get_scales("colour")$limits, c(-0.3, 0.9))
  }
  # the region coordinates are written on the bottom (link) track
  x.labels <- unlist(lapply(plots, function(x) x$labels$x))
  expect_true("chr1\n810000-\n880000" %in% x.labels)
  expect_true("chr1\n940000-\n950000" %in% x.labels)
  # a missing key is ignored
  p <- MultiCoveragePlot(
    object = obj, regions = regions, links = c("missing", "a")
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")

  local_mocked_bindings(
    BigwigTrack = function(region, bigwig, ...) {
      df <- data.frame(
        position = start(region) + 0:9, score = (1:10) / 40,
        bw = names(bigwig)[[1]]
      )
      ggplot(df, aes(x = position, y = score, color = bw)) + geom_line()
    }
  )
  p <- MultiCoveragePlot(
    object = obj, regions = regions, links = "a",
    bigwig = list(a = "a.bw"), bigwig.type = "line"
  )
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  plots <- FlattenPlots(p = p)
  bw.plots <- Filter(function(x) "bw" %in% colnames(x$data), plots)
  expect_length(bw.plots, 2)
  # the link legend placement is not applied to the bigWig track
  for (bw in bw.plots) {
    expect_equal(bw$theme$legend.position, "none")
    # a small score range keeps significant digits
    expect_match(bw$labels$subtitle, "^0.025 - 0.25")
  }
  # the x-axis labels give the plotted region, not the downsampled positions
  x.labels <- unlist(lapply(plots, function(x) x$labels$x))
  expect_true(any(grepl("810000-\n880000", x.labels, fixed = TRUE)))
  expect_true(any(grepl("940000-\n950000", x.labels, fixed = TRUE)))
})

test_that("MultiCoveragePlot uses the default assay when assay is NULL", {
  obj <- setup_obj()
  suppressWarnings(obj[["other"]] <- obj[["peaks"]])
  obj$nCount_other <- obj$nCount_peaks
  DefaultAssay(obj) <- "other"
  seen <- NULL
  local_mocked_bindings(
    SingleCoveragePlot = function(object, region, assay, ...) {
      seen <<- assay
      ggplot(data.frame(position = 1:2, y = 1:2), aes(position, y)) +
        geom_line() + labs(x = "chr1 position (bp)", y = "(range 0 - 1)")
    }
  )
  MultiCoveragePlot(
    object = obj, regions = list("chr1:810000-880000"), links = NULL
  )
  expect_equal(seen, list("other"))
})
