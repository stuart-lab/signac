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
    ld.file = ld_tf, ld.lead.snp = "rs1"
  )
  expect_s3_class(p, "ggplot")
})

test_that("GWASTrack errors when ld.file without lead.snp", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = 782100, p_value = 1e-8
  )
  expect_error(
    GWASTrack(
      gwas = gwas, region = "chr1:780000-790000", ld.file = "fake.txt"
    ),
    regexp = "ld.lead.snp"
  )
})

test_that("GWASTrack errors when no data in region", {
  gwas <- data.frame(
    chromosome = "chr1", base_pair_location = 99999999, p_value = 1e-8
  )
  expect_error(
    GWASTrack(gwas = gwas, region = "chr1:780000-790000"),
    regexp = "No GWAS data"
  )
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
    ld.file = ld_tf, ld.lead.snp = "rs1", credset.file = cs_tf
  )
  expect_s3_class(p, "ggplot")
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
    CutMatrix = function(object, region, assay = NULL, cells = NULL,
                         verbose = TRUE) {
      seen.cells <<- cells
      real.cutmatrix(
        object = object, region = region, assay = assay, cells = cells,
        verbose = verbose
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
  # zero flanks are accepted and give a single bin at the region anchor
  p <- RegionHeatmap(object = rm, upstream = 0, downstream = 0)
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
    object = obj, region = GRanges("chr1:713500-714500"), verbose = FALSE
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
