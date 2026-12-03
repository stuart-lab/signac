library(GenomicRanges)
library(SeuratObject)
library(Matrix)

suppressWarnings(RNGversion(vstr = "3.5.3"))

# AverageCounts / CellsPerGroup / SortIdents / BinaryIdentMatrix ---------------

test_that("AverageCounts works", {
  expect_equal(
    object = as.vector(x = AverageCounts(object = atac_small)),
    expected = 30.11,
    tolerance = 1 / 1000
  )
})

test_that("AverageCounts works with group.by", {
  Idents(atac_small) <- "cluster"
  groups <- sort(x = unique(x = as.character(x = atac_small$cluster)))
  res <- AverageCounts(atac_small, group.by = "cluster")
  # one positive mean per cluster, named by cluster
  expect_type(res, "double")
  expect_equal(length(x = res), length(x = groups))
  expect_setequal(names(x = res), groups)
  expect_true(all(res > 0))
})

test_that("AverageCounts without group.by uses Idents", {
  Idents(atac_small) <- "cluster"
  # with idents set to cluster, omitting group.by must reproduce the
  # per-cluster means returned when group.by = "cluster" is given explicitly
  res <- AverageCounts(atac_small, group.by = NULL, verbose = FALSE)
  expect_equal(res, AverageCounts(atac_small, group.by = "cluster"))
})

test_that("AverageCountMatrix returns features x groups matrix", {
  Idents(atac_small) <- "cluster"
  res <- Signac:::AverageCountMatrix(
    object = atac_small, group.by = "cluster"
  )
  expect_true(is.matrix(res) || inherits(res, "Matrix"))
  expect_equal(nrow(res), nrow(atac_small[["peaks"]]))
  # one column per group identity present
  expect_equal(ncol(res), length(unique(atac_small$cluster)))
  expect_equal(rownames(res), rownames(atac_small[["peaks"]]))
  # all values are non-negative (averaged from counts)
  expect_true(all(res >= 0))
})

test_that("AverageCountMatrix retains group names as colnames", {
  res <- Signac:::AverageCountMatrix(
    object = atac_small, group.by = "cluster"
  )
  expect_setequal(
    object = colnames(x = res),
    expected = as.character(x = unique(x = atac_small$cluster))
  )
})

test_that("AverageCountMatrix subsets to the requested idents", {
  res <- Signac:::AverageCountMatrix(
    object = atac_small, group.by = "cluster", idents = "1"
  )
  expect_equal(object = colnames(x = res), expected = "1")
  expect_equal(object = nrow(x = res), expected = nrow(x = atac_small[["peaks"]]))
  # values match the average over only the cells in that group
  cells.1 <- WhichCells(object = atac_small, expression = cluster == "1")
  counts <- LayerData(object = atac_small, assay = "peaks", layer = "counts")
  expect_equal(
    object = as.vector(x = res[, 1]),
    expected = as.vector(x = Matrix::rowMeans(x = counts[, cells.1]))
  )
})


test_that("AverageCountMatrix errors on missing layer", {
  expect_error(
    Signac:::AverageCountMatrix(
      object = atac_small, layer = "nonexistent_layer"
    ),
    regexp = "Requested layer not found"
  )
})

test_that("CellsPerGroup works", {
  Idents(atac_small) <- "cluster"
  expect_equal(
    object = as.vector(x = CellsPerGroup(object = atac_small)),
    expected = c(55, 45, 0)
  )
})

test_that("CellsPerGroup with explicit group.by", {
  Idents(atac_small) <- "cluster"
  res <- CellsPerGroup(atac_small, group.by = "cluster")
  expect_true(is.numeric(res))
  # cluster has values 1 and 2; with useNA="always" there's also an NA bucket
  expect_equal(sum(res), ncol(atac_small))
  expect_true("1" %in% names(res))
})

test_that("BinaryIdentMatrix encodes one-hot group membership", {
  Idents(atac_small) <- "cluster"
  m <- Signac:::BinaryIdentMatrix(object = atac_small)
  expect_s4_class(m, "CsparseMatrix")
  expect_equal(ncol(m), ncol(atac_small))
  # rows are unique groups
  expect_equal(nrow(m), length(unique(Idents(atac_small))))
  # each cell belongs to exactly one group (one-hot)
  expect_equal(as.vector(Matrix::colSums(m)), rep(1, ncol(atac_small)))
})

test_that("SortIdents works", {
  set.seed(1)
  atac_small$test <- sample(1:10, ncol(atac_small), replace = TRUE)
  atac_small <- SortIdents(object = atac_small, label = "test")
  expect_equal(
    object = levels(atac_small$test),
    expected = c("6", "1", "8", "2", "10", "5", "9", "7", "3", "4")
  )
  Idents(atac_small) <- sample(1:10, ncol(atac_small), replace = TRUE)
  atac_small <- SortIdents(object = atac_small)
  expect_equal(
    object = levels(Idents(atac_small)),
    expected = c("10", "5", "7", "3", "6", "4", "2", "8", "1", "9")
  )
})

test_that("SortIdents retains group labels for character and factor input", {
  set.seed(1)
  groups <- sample(x = c("a", "b", "c", "d"), size = ncol(x = atac_small),
                   replace = TRUE)
  atac_small$chr <- groups
  atac_small$fct <- factor(x = groups, levels = c("d", "c", "b", "a"))
  chr <- SortIdents(object = atac_small, label = "chr", verbose = FALSE)
  fct <- SortIdents(object = atac_small, label = "fct", verbose = FALSE)
  # values are unchanged, only the level order differs
  expect_equal(object = as.character(x = chr$chr), expected = groups)
  expect_equal(object = as.character(x = fct$fct), expected = groups)
  # levels are the group labels, not integer indices
  expect_setequal(object = levels(x = chr$chr), expected = unique(x = groups))
  expect_equal(object = levels(x = chr$chr), expected = levels(x = fct$fct))
})

test_that("SortIdents orders idents by pseudobulk clustering", {
  set.seed(1)
  Idents(object = atac_small) <- sample(
    x = c("a", "b", "c", "d"), size = ncol(x = atac_small), replace = TRUE
  )
  pseudobulk <- Signac:::AverageCountMatrix(
    object = atac_small, layer = "data"
  )
  hc <- hclust(d = dist(x = t(x = pseudobulk)))
  sorted <- SortIdents(object = atac_small, verbose = FALSE)
  expect_equal(
    object = levels(x = Idents(object = sorted)),
    expected = colnames(x = pseudobulk)[hc$order]
  )
})

test_that("AccessiblePeaks returns peaks open in the requested identity", {
  Idents(atac_small) <- "cluster"
  pks <- AccessiblePeaks(
    object = atac_small, idents = "1", min.cells = 1
  )
  expect_type(pks, "character")
  expect_true(length(pks) > 0)
  # all returned features exist in the assay
  expect_true(all(pks %in% rownames(atac_small[["peaks"]])))
  # increasing min.cells must return a subset (monotone)
  pks2 <- AccessiblePeaks(
    object = atac_small, idents = "1", min.cells = 10
  )
  expect_true(all(pks2 %in% pks))
  expect_lte(length(pks2), length(pks))
})

test_that("GetGroups works with idents subset", {
  Idents(atac_small) <- "cluster"
  g <- Signac:::GetGroups(atac_small, group.by = "cluster", idents = "1")
  expect_true(all(as.character(g) == "1"))
})

# corSparse / Sparse* utilities ------------------------------------------------

test_that("corSparse computes correlation matrix", {
  X <- as(matrix(rnorm(100), 10, 10), "CsparseMatrix")
  res <- corSparse(X)
  expect_equal(dim(res), c(10, 10))
  # must match the dense Pearson correlation
  expect_equal(
    unname(as.matrix(res)), unname(cor(as.matrix(X))), tolerance = 1e-6
  )
})

test_that("corSparse two-matrix and covariance", {
  X <- as(matrix(rnorm(100), 10, 10), "CsparseMatrix")
  Y <- as(matrix(rnorm(100), 10, 10), "CsparseMatrix")
  res <- corSparse(X, Y)
  expect_equal(
    unname(as.matrix(res)),
    unname(cor(as.matrix(X), as.matrix(Y))), tolerance = 1e-6
  )
  res_cov <- corSparse(X, cov = TRUE)
  expect_equal(
    unname(as.matrix(res_cov)), unname(cov(as.matrix(X))), tolerance = 1e-6
  )
})

test_that("corSparse errors on incompatible dimensions", {
  X <- as(matrix(rnorm(100), 10, 10), "CsparseMatrix")
  Y <- as(matrix(rnorm(50), 5, 10), "CsparseMatrix")
  expect_error(corSparse(X, Y), regexp = "same number of rows")
})

test_that("SparseRowVar matches base::apply variance for sparse input", {
  m <- as(matrix(1:20, 4, 5), "CsparseMatrix")
  expect_equal(Signac:::SparseRowVar(m), apply(as.matrix(m), 1, var))
})

test_that("SparseSpearmanCor matches stats::cor(method='spearman') on dense", {
  set.seed(1)
  m <- matrix(rpois(100, 2), 10, 10)
  m_sparse <- as(m, "CsparseMatrix")
  res <- Signac:::SparseSpearmanCor(m_sparse)
  expect_equal(dim(res), c(10, 10))
  # must match base R's Spearman correlation
  expect_equal(
    unname(as.matrix(res)),
    unname(cor(m, method = "spearman")), tolerance = 1e-6
  )
})

# SubsetMatrix / AddMissing ----------------------------------------------------

test_that("SubsetMatrix filters by min.rows/min.cols thresholds", {
  # Construct a matrix with known per-row/col nonzero counts:
  #   row a: 4 nonzero, b: 2, c: 1, d/e: 0
  #   col A: 3, B: 2, C: 1, D: 1, E: 0
  mat <- matrix(0, 5, 5, dimnames = list(letters[1:5], LETTERS[1:5]))
  mat[1, 1:4] <- 1
  mat[2, 1:2] <- 1
  mat[3, 1]   <- 1
  # min.rows is a minimum, so rows with rowcount >= 2 are kept ("a" and "b"),
  # and likewise cols "A" and "B"
  out <- SubsetMatrix(mat, min.rows = 2, min.cols = 2, max.row.val = 10)
  expect_equal(rownames(out), c("a", "b"))
  expect_equal(colnames(out), c("A", "B"))
  # min.rows = 3 keeps only the row and column with 3 or more nonzero entries
  out3 <- SubsetMatrix(mat, min.rows = 3, min.cols = 3, max.row.val = 10)
  expect_equal(out3, mat[1, 1, drop = FALSE])
  # max.col.val excludes columns whose max equals or exceeds the cutoff
  out2 <- SubsetMatrix(mat, max.row.val = 10, max.col.val = 0.5)
  # No column has max < 0.5 since each retained column has at least one 1
  expect_equal(length(out2), 0)
})

test_that("AddMissing adds zero columns/rows", {
  X <- sparseMatrix(
    i = c(1, 2), j = c(1, 2), x = c(1, 2),
    dims = c(3, 3),
    dimnames = list(c("a", "b", "c"), c("x", "y", "z"))
  )
  out <- Signac:::AddMissing(X, cells = c("x", "y", "z", "w"))
  expect_equal(ncol(out), 4)
  out2 <- Signac:::AddMissing(X, features = c("a", "b", "c", "d"))
  expect_equal(nrow(out2), 4)
})

# ChunkGRanges / Extend / FindRegion / Lookup ---------------------------------

test_that("ChunkGRanges works", {
  granges <- GRanges(
    seqnames = c("chr1"),
    ranges = IRanges(start = seq(1, 10), end = seq(1, 10) + 1)
  )
  split_ranges <- ChunkGRanges(granges = granges, nchunk = 3)
  correct_split <- list(
    GRanges(seqnames = "chr1", ranges = IRanges(start = 1:3, end = (1:3) + 1)),
    GRanges(seqnames = "chr1", ranges = IRanges(start = 4:6, end = (4:6) + 1)),
    GRanges(seqnames = "chr1", ranges = IRanges(start = 7:10, end = (7:10) + 1))
  )
  expect_equal(object = split_ranges, expected = correct_split)
})

test_that("Extend works", {
  granges <- GRanges(
    seqnames = c("chr1", "chr2"),
    ranges = IRanges(start = c(1000, 1200), end = c(10000, 312100)),
    strand = c("+", "-")
  )
  correct_extended <- GRanges(
    seqnames = c("chr1", "chr2"),
    ranges = IRanges(start = c(500, 200), end = c(11000, 312600)),
    strand = c("+", "-")
  )
  extended_granges <- Extend(x = granges, upstream = 500, downstream = 1000)
  expect_equal(object = extended_granges, expected = correct_extended)
})

test_that("Extend respects from.midpoint", {
  gr <- GRanges("chr1", IRanges(1000, 2000), strand = "+")
  e <- Extend(gr, upstream = 100, downstream = 100, from.midpoint = TRUE)
  expect_equal(width(e), 201)
  e2 <- Extend(gr, upstream = 100, downstream = 100)
  expect_equal(width(e2), 1201)
})

test_that("Extend on minus strand swaps upstream/downstream", {
  gr <- GRanges("chr1", IRanges(1000, 2000), strand = "-")
  e <- Extend(gr, upstream = 200, downstream = 100)
  expect_equal(start(e), 900)
  expect_equal(end(e), 2200)
})

test_that("Extend on GRanges preserves seqnames", {
  gr <- GRanges("chr1", IRanges(c(1000, 2000), c(1500, 2500)))
  res <- Extend(gr, upstream = 100, downstream = 100)
  expect_equal(as.character(seqnames(res)), c("chr1", "chr1"))
})

test_that("LookupGeneCoords finds known gene", {
  ann <- Annotation(atac_small)
  gene <- ann$gene_name[1]
  gr <- LookupGeneCoords(object = atac_small, gene = gene)
  expect_s4_class(gr, "GRanges")
})

test_that("LookupGeneCoords returns NULL for unknown gene", {
  gr <- LookupGeneCoords(object = atac_small, gene = "ZZZZNotAGene")
  expect_null(gr)
})

test_that("FindRegion handles strings and GRanges", {
  r <- Signac:::FindRegion(atac_small, region = "chr1:1000-2000")
  expect_s4_class(r, "GRanges")
  r2 <- Signac:::FindRegion(
    atac_small, region = GRanges("chr1", IRanges(1000, 2000))
  )
  expect_s4_class(r2, "GRanges")
})

test_that("FindRegion errors on unknown gene", {
  expect_error(
    Signac:::FindRegion(atac_small, region = "ZZZZNotAGene"),
    regexp = "Gene not found"
  )
})

test_that("GetGeneRanges collapses to one range per gene", {
  ann <- Annotation(atac_small)
  collapsed <- Signac:::GetGeneRanges(ranges = ann)
  expect_s4_class(collapsed, "GRanges")
  expect_equal(length(collapsed), length(unique(ann$gene_id)))
  expect_false(any(duplicated(collapsed$gene_id)))
})

test_that("GetGeneRanges handles unstranded ranges", {
  gr <- GRanges(
    "chr1", IRanges(c(100, 200), c(150, 250)),
    strand = c("*", "*"),
    tx_id = c("t1", "t1"),
    gene_id = c("g1", "g1"),
    gene_name = c("g1", "g1"),
    gene_biotype = c("protein_coding", "protein_coding"),
    type = c("exon", "exon")
  )
  res <- Signac:::GetGeneRanges(gr)
  expect_s4_class(res, "GRanges")
  expect_equal(as.character(strand(res)), "+")
  expect_equal(start(res), 100)
  expect_equal(end(res), 250)
})

test_that("GetGeneRanges spans all transcripts of a gene", {
  # two transcripts of one gene with distant first exons
  gr <- GRanges(
    "chr1", IRanges(c(1000, 5000, 20000, 24000), c(1200, 5200, 20200, 24200)),
    strand = "+",
    tx_id = c("t1", "t1", "t2", "t2"),
    gene_id = "g1", gene_name = "g1",
    gene_biotype = "protein_coding", type = "exon"
  )
  res <- Signac:::GetGeneRanges(gr)
  expect_equal(length(res), 1)
  expect_equal(start(res), 1000)
  expect_equal(end(res), 24200)
})

test_that("GetGeneRanges drops genes spanning several chromosomes", {
  # geneA is confined to chr1; PAR1 is annotated on both chrX and chrY, which
  # would otherwise collapse to a nonsense chrX range absorbing the chrY end
  gr <- GRanges(
    c("chr1", "chr1", "chrX", "chrX", "chrY", "chrY"),
    IRanges(c(10000, 20000, 1000, 2000, 50000, 51000),
            c(10500, 20500, 1200, 2200, 50200, 51200)),
    strand = "+"
  )
  gr$tx_id <- c("txA", "txA", "txX", "txX", "txY", "txY")
  gr$gene_id <- c("ENSGA", "ENSGA", "PAR1", "PAR1", "PAR1", "PAR1")
  gr$gene_name <- c("geneA", "geneA", "PAR1", "PAR1", "PAR1", "PAR1")
  gr$gene_biotype <- "protein_coding"
  gr$type <- "exon"

  expect_warning(
    res <- Signac:::GetGeneRanges(gr),
    regexp = "more than one chromosome"
  )
  expect_equal(res$gene_id, "ENSGA")
  expect_equal(as.character(seqnames(res)), "chr1")
  expect_equal(end(res), 20500)
})

test_that("GetTranscriptRanges drops transcripts spanning several chromosomes", {
  gr <- GRanges(
    c("chr1", "chr1", "chrX", "chrY"),
    IRanges(c(10000, 20000, 1000, 50000), c(10500, 20500, 1200, 50200)),
    strand = "+"
  )
  gr$tx_id <- c("txA", "txA", "txBAD", "txBAD")
  gr$gene_id <- "ENSGA"
  gr$gene_name <- "geneA"
  gr$gene_biotype <- "protein_coding"
  gr$type <- "exon"

  expect_warning(
    res <- Signac:::GetTranscriptRanges(gr),
    regexp = "more than one chromosome"
  )
  expect_equal(res$tx_id, "txA")
})

test_that("no multi-chromosome warning on a well formed annotation", {
  ann <- Annotation(atac_small)
  expect_no_warning(Signac:::GetGeneRanges(ranges = ann))
  expect_no_warning(Signac:::GetTranscriptRanges(ranges = ann))
})

test_that("GetTranscriptRanges returns one range per transcript", {
  gr <- GRanges(
    "chr1", IRanges(c(1000, 5000, 20000, 24000), c(1200, 5200, 20200, 24200)),
    strand = "+",
    tx_id = c("t1", "t1", "t2", "t2"),
    gene_id = "g1", gene_name = "g1",
    gene_biotype = "protein_coding", type = "exon"
  )
  res <- Signac:::GetTranscriptRanges(gr)
  expect_equal(length(res), 2)
  expect_setequal(res$tx_id, c("t1", "t2"))
  expect_equal(start(res)[res$tx_id == "t1"], 1000)
  expect_equal(end(res)[res$tx_id == "t1"], 5200)
  expect_equal(start(res)[res$tx_id == "t2"], 20000)
  expect_true(all(res$gene_name == "g1"))
})

test_that("GetTranscriptRanges gives the correct TSS on both strands", {
  # a minus-strand transcript's TSS is its highest coordinate
  gr <- GRanges(
    "chr1", IRanges(c(1000, 5000, 1000, 5000), c(1200, 5200, 1200, 5200)),
    strand = c("+", "+", "-", "-"),
    tx_id = c("plus", "plus", "minus", "minus"),
    gene_id = c("gp", "gp", "gm", "gm"),
    gene_name = c("gp", "gp", "gm", "gm"),
    gene_biotype = "protein_coding", type = "exon"
  )
  tx <- Signac:::GetTranscriptRanges(gr)
  tss <- GenomicRanges::resize(tx, width = 1, fix = "start")
  expect_equal(start(tss)[tx$tx_id == "plus"], 1000)
  expect_equal(start(tss)[tx$tx_id == "minus"], 5200)
})

test_that("GetTranscriptRanges falls back to gene_id without a transcript column", {
  gr <- GRanges(
    "chr1", IRanges(c(1000, 5000), c(1200, 5200)),
    strand = "+",
    gene_id = c("g1", "g2"), gene_name = c("g1", "g2"),
    gene_biotype = "protein_coding"
  )
  res <- Signac:::GetTranscriptRanges(gr)
  expect_equal(length(res), 2)
  expect_setequal(res$tx_id, c("g1", "g2"))
})

test_that("GetTranscriptRanges uses transcript_id when tx_id is absent", {
  gr <- GRanges(
    "chr1", IRanges(c(1000, 5000), c(1200, 5200)),
    strand = "+",
    transcript_id = c("t1", "t1"),
    gene_id = "g1", gene_name = "g1",
    gene_biotype = "protein_coding"
  )
  res <- Signac:::GetTranscriptRanges(gr)
  expect_equal(length(res), 1)
  expect_equal(res$tx_id, "t1")
  expect_equal(start(res), 1000)
  expect_equal(end(res), 5200)
})

test_that("GetTSSPositions returns TSS GRanges", {
  ann <- Annotation(atac_small)
  tss <- GetTSSPositions(ranges = ann)
  expect_s4_class(tss, "GRanges")
  expect_true(all(width(tss) == 1))
})

# MatchRegionStats -------------------------------------------------------------

test_that("MatchRegionStats matches GC distribution", {
  set.seed(1)
  # GC-rich query against a pool that is mostly GC-poor: the matched set should
  # track the query's GC content, not the pool average
  pool <- data.frame(
    GC.percent = c(runif(60, 0.30, 0.45), runif(40, 0.55, 0.70)),
    row.names = paste0("p", 1:100)
  )
  query <- data.frame(
    GC.percent = runif(8, 0.60, 0.70), row.names = paste0("q", 1:8)
  )
  out <- MatchRegionStats(
    meta.feature = pool, query.feature = query, n = 20, verbose = FALSE
  )
  expect_type(out, "character")
  expect_equal(length(out), 20)
  # selected features come from the pool, without repeats
  expect_true(all(out %in% rownames(pool)))
  expect_false(any(duplicated(out)))
  # the matched set is GC-rich like the query, not like the (GC-poor) pool
  selected.gc <- pool[out, "GC.percent"]
  expect_true(all(selected.gc > 0.5))
  expect_lt(
    abs(mean(selected.gc) - mean(query$GC.percent)),
    abs(mean(pool$GC.percent) - mean(query$GC.percent))
  )
})

test_that("MatchRegionStats follows query frequencies when GC values tie", {
  # many query regions share a GC value, so the background should follow the
  # query frequencies rather than draw once per distinct value. Tied
  # candidates are split at random between query regions sharing a value, so
  # the counts are close to, but not exactly, 900 and 100
  set.seed(2)
  pool <- data.frame(
    GC.percent = rep(c(0.40, 0.50, 0.60), each = 2000),
    row.names = paste0("p", 1:6000)
  )
  query <- data.frame(
    GC.percent = rep(c(0.40, 0.50), times = c(900, 100)),
    row.names = paste0("q", 1:1000)
  )
  out <- MatchRegionStats(
    meta.feature = pool, query.feature = query, n = 1000, verbose = FALSE
  )
  expect_equal(length(out), 1000)
  expect_false(any(duplicated(out)))
  gc <- pool[out, "GC.percent"]
  expect_gt(sum(gc == 0.40), 850)
  expect_lt(sum(gc == 0.50), 150)
  # equally close candidates are drawn at random, not from the start of the
  # pool (the 0.40 candidates are rows 1-2000)
  idx <- as.integer(sub("p", "", out[gc == 0.40]))
  expect_gt(max(idx), 1500)
  expect_lt(min(idx), 500)
})

test_that("MatchRegionStats breaks ties between distinct query values", {
  # candidates at 0.45 are equally close to both queries; giving them all to
  # the first would leave the 0.50 query unmatched
  pool <- data.frame(
    GC.percent = rep(c(0.38, 0.45), each = 100),
    row.names = paste0("p", 1:200)
  )
  query <- data.frame(
    GC.percent = c(0.40, 0.50), row.names = c("q1", "q2")
  )
  out <- MatchRegionStats(
    meta.feature = pool, query.feature = query, n = 50, verbose = FALSE
  )
  gc <- pool[out, "GC.percent"]
  expect_equal(sum(gc == 0.38), 25)
  expect_equal(sum(gc == 0.45), 25)
})

test_that("MatchRegionStats matches several features at once", {
  # several features use full distances rather than the single-feature sort
  set.seed(4)
  pool <- data.frame(
    GC.percent = runif(3000, 0.3, 0.7),
    count = rexp(3000, 1 / 50),
    row.names = paste0("p", 1:3000)
  )
  query <- data.frame(
    GC.percent = runif(100, 0.55, 0.65),
    count = runif(100, 80, 120),
    row.names = paste0("q", 1:100)
  )
  out <- MatchRegionStats(
    meta.feature = pool, query.feature = query,
    features.match = c("GC.percent", "count"), n = 200, verbose = FALSE
  )
  expect_equal(length(out), 200)
  expect_false(any(duplicated(out)))
  for (f in c("GC.percent", "count")) {
    expect_lt(
      abs(mean(pool[out, f]) - mean(query[[f]])),
      0.1 * abs(mean(pool[[f]]) - mean(query[[f]]))
    )
  }
})

test_that("MatchRegionStats is reproducible and leaves the RNG unchanged", {
  set.seed(3)
  pool <- data.frame(
    GC.percent = round(runif(3000, 0.3, 0.7), 2),
    row.names = paste0("p", 1:3000)
  )
  query <- data.frame(
    GC.percent = round(runif(200, 0.45, 0.6), 2),
    row.names = paste0("q", 1:200)
  )
  set.seed(10)
  expected.next <- runif(1)
  set.seed(10)
  a <- MatchRegionStats(pool, query, n = 300, verbose = FALSE)
  expect_equal(runif(1), expected.next)
  b <- MatchRegionStats(pool, query, n = 300, verbose = FALSE)
  d <- MatchRegionStats(pool, query, n = 300, random.seed = 99, verbose = FALSE)
  expect_identical(a, b)
  expect_false(identical(a, d))
})

# ExtractCell / IsMatrixEmpty / isRemote --------------------------------------

test_that("ExtractCell works", {
  expect_equal(
    object = ExtractCell(x = "chr1\t1\t300\tTGCA\t1"), expected = "TGCA"
  )
})

test_that("ExtractCell returns NULL for empty input", {
  expect_null(ExtractCell(character(0)))
})

test_that("ExtractCell returns positions when requested", {
  out <- ExtractCell(
    x = c("chr1\t1\t100\tBC1\t1", "chr1\t100\t200\tBC2\t1"),
    positions = TRUE
  )
  expect_named(out, c("cell", "start", "end"))
  expect_equal(out$cell, c("BC1", "BC2"))
})

test_that("isRemote detects HTTP/FTP paths", {
  expect_true(Signac:::isRemote("https://example.com/file"))
  expect_true(Signac:::isRemote("http://example.com"))
  expect_true(Signac:::isRemote("ftp://example.com"))
  expect_false(Signac:::isRemote("/local/file.tsv"))
})

# SparsifiedRanks --------------------------------------------------------------

test_that("SparsifiedRanks offsets each column by its own zero count", {
  # the middle column has no non-zero entries. split() drops empty groups, so
  # indexing the offsets by position in the split list would give column 3 the
  # offset belonging to column 2
  m <- as(
    matrix(c(1, 2, 3, 0, 0, 0, 4, 5, 6), nrow = 3),
    "CsparseMatrix"
  )
  ranked <- as.matrix(Signac:::SparsifiedRanks(X = m))
  # 3 rows, 3 non-zero entries per populated column, so offset = (3 - 3 - 1) / 2
  expect_equal(ranked[, 1], c(0.5, 1.5, 2.5))
  expect_equal(ranked[, 2], c(0, 0, 0))
  expect_equal(ranked[, 3], c(0.5, 1.5, 2.5))
})

test_that("SparseSpearmanCor is unaffected by an all-zero column", {
  set.seed(2)
  m <- matrix(rpois(100, 2), 10, 10)
  m[, 4] <- 0
  res <- Signac:::SparseSpearmanCor(X = as(m, "CsparseMatrix"))
  # column 4 is constant, so its correlations are undefined; the rest must
  # still match base R
  keep <- setdiff(seq_len(10), 4)
  expect_equal(
    unname(as.matrix(res)[keep, keep]),
    unname(cor(m[, keep], method = "spearman")),
    tolerance = 1e-6
  )
})
# Fragment2 seqlevels mapping -------------------------------------------------

test_that("MapSeqnames converts names in both directions and keeps unmapped names", {
  seqmap <- c(chr1 = "1", chr2 = "2")
  expect_equal(
    Signac:::MapSeqnames(c("chr1", "chr2", "chrX"), seqmap, to = "file"),
    c("1", "2", "chrX")
  )
  expect_equal(
    Signac:::MapSeqnames(c("1", "2", "chrX"), seqmap, to = "object"),
    c("chr1", "chr2", "chrX")
  )
  expect_equal(Signac:::MapSeqnames(c("chr1"), NULL, to = "file"), "chr1")
})

# the bundled fragment file with "chr1" renamed to "1" in the file, mapped back
# to "chr1" through the Fragment2 seqlevels slot
renamed_fragment_objects <- function() {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  d <- read.table(gzfile(fpath), sep = "\t")
  d$V1 <- sub(pattern = "^chr", replacement = "", x = d$V1)
  tsv <- tempfile(fileext = ".tsv")
  write.table(d, tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  gz <- tempfile(fileext = ".tsv.gz")
  Rsamtools::bgzip(file = tsv, dest = gz, overwrite = TRUE)
  invisible(Rsamtools::indexTabix(file = gz, format = "bed"))
  cells <- colnames(atac_small)
  original <- atac_small
  Fragments(original) <- NULL
  Fragments(original) <- CreateFragmentObject(
    path = fpath, cells = cells, tolerance = 0.5, verbose = FALSE
  )
  renamed <- atac_small
  Fragments(renamed) <- NULL
  Fragments(renamed) <- CreateFragmentObject(
    path = gz, cells = cells, tolerance = 0.5, verbose = FALSE,
    seqlevels = c(chr1 = "1")
  )
  list(original = original, renamed = renamed, data = d)
}

test_that("tabix readers apply the Fragment2 seqlevels mapping", {
  objs <- renamed_fragment_objects()
  region <- GRanges("chr1", IRanges(min(objs$data$V2), max(objs$data$V3)))

  reads.original <- Signac:::MultiGetReadsInRegion(
    object = objs$original, region = region, verbose = FALSE
  )
  reads.renamed <- Signac:::MultiGetReadsInRegion(
    object = objs$renamed, region = region, verbose = FALSE
  )
  expect_gt(nrow(reads.original), 0)
  expect_equal(reads.renamed, reads.original)
  expect_equal(unique(reads.renamed$chr), "chr1")

  cut.region <- GRanges("chr1", IRanges(start = 10000, end = 20000))
  expect_equal(
    Signac:::CutMatrix(object = objs$renamed, region = cut.region),
    Signac:::CutMatrix(object = objs$original, region = cut.region)
  )

  sites <- GRanges(
    "chr1", IRanges(start = c(10000, 181348), width = 1), strand = c("+", "-")
  )
  windows <- resize(x = sites, width = 1001, fix = "center")
  pileup.renamed <- Signac:::CreateRegionPileupMatrix(
    object = objs$renamed[["peaks"]], regions = windows, verbose = FALSE
  )
  pileup.original <- Signac:::CreateRegionPileupMatrix(
    object = objs$original[["peaks"]], regions = windows, verbose = FALSE
  )
  expect_gt(sum(pileup.original), 0)
  expect_equal(pileup.renamed, pileup.original)

  rm.renamed <- RegionMatrix(
    object = objs$renamed, regions = sites, verbose = FALSE
  )
  rm.original <- RegionMatrix(
    object = objs$original, regions = sites, verbose = FALSE
  )
  expect_gt(sum(sapply(rm.original$matrix, sum)), 0)
  expect_equal(rm.renamed, rm.original)
})

test_that("CoveragePlot works with a renamed fragment file", {
  objs <- renamed_fragment_objects()
  p.renamed <- CoveragePlot(
    object = objs$renamed, region = "chr1:10000-20000",
    annotation = FALSE, peaks = FALSE
  )
  p.original <- CoveragePlot(
    object = objs$original, region = "chr1:10000-20000",
    annotation = FALSE, peaks = FALSE
  )
  expect_equal(
    ggplot2::ggplot_build(p.renamed)$data,
    ggplot2::ggplot_build(p.original)$data
  )
})

# AddChromatinModule ----------------------------------------------------------

test_that("AddChromatinModule works with the default layer", {
  skip_if_not_installed("chromVAR")
  skip_if_not_installed("BSgenome")
  skip_if_not_installed("Biostrings")
  features <- list(
    module.a = rownames(x = atac_small)[1:50],
    module.b = rownames(x = atac_small)[51:100]
  )
  # a small random chr1 sequence covering every peak is enough for the GC
  # bias computation, and avoids depending on a full BSgenome package
  set.seed(1)
  genome.length <- max(end(x = granges(x = atac_small))) + 1000
  genome <- Biostrings::DNAStringSet(x = c(
    chr1 = paste(
      sample(x = c("A", "C", "G", "T"), size = genome.length, replace = TRUE),
      collapse = ""
    )
  ))
  # layer = NULL (the default) previously errored: DefaultLayer() was called
  # on the Seurat object rather than the assay. The chromVAR assay is built
  # from a sparse matrix, so there is no warning about coercing a dense matrix
  expect_no_warning(
    obj <- AddChromatinModule(
      object = atac_small,
      features = features,
      genome = genome,
      verbose = FALSE
    ),
    message = "Coercing"
  )
  expect_true(all(c("module.a", "module.b") %in% colnames(x = obj[[]])))
  expect_true(is.numeric(x = obj$module.a))
  expect_equal(names(x = obj$module.a), colnames(x = atac_small))
  expect_gt(sum(!is.na(x = obj$module.a)), 0)
})

# ApplyMatrixByGroup ----------------------------------------------------------

test_that("ApplyMatrixByGroup handles cells with an NA group", {
  mat <- sparseMatrix(
    i = c(1, 2, 3, 4, 5), j = c(1, 2, 3, 1, 2), x = c(1, 2, 3, 4, 5),
    dims = c(5, 3),
    dimnames = list(paste0("c", 1:5), c("100", "101", "102"))
  )
  groups <- c(c1 = "a", c2 = NA, c3 = "b", c4 = "a", c5 = NA)
  res <- Signac:::ApplyMatrixByGroup(
    mat = mat, groups = groups, fun = colSums, normalize = FALSE
  )
  # one row per group (including the NA group, once) per position
  expect_equal(nrow(x = res), 3 * 3)
  expect_equal(res$count[res$group %in% "a"], c(5, 0, 0))
  expect_equal(res$count[res$group %in% "b"], c(0, 0, 3))
  expect_equal(res$count[is.na(x = res$group)], c(0, 7, 0))

  # normalization finds the scale factor for the NA group
  gsf <- c(a = 2, b = 1, 4)
  names(x = gsf)[3] <- NA
  res <- Signac:::ApplyMatrixByGroup(
    mat = mat, groups = groups, fun = colSums, normalize = TRUE,
    group.scale.factors = gsf, scale.factor = 1
  )
  expect_equal(res$norm.value[is.na(x = res$group)], c(0, 7, 0) / 4)
  expect_equal(res$norm.value[res$group %in% "a"], c(5, 0, 0) / 2)
})

test_that("CoveragePlot works when group.by contains NA", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  obj <- atac_small
  Fragments(obj) <- CreateFragmentObject(
    path = fpath, cells = colnames(x = obj), tolerance = 0.5, verbose = FALSE
  )
  obj$grp <- rep(x = c("a", "b", NA), length.out = ncol(x = obj))
  p <- CoveragePlot(
    object = obj, region = "chr1:10000-20000", group.by = "grp",
    annotation = FALSE, peaks = FALSE
  )
  expect_s3_class(p, "ggplot")
})

# Extend clipping --------------------------------------------------------------

test_that("Extend does not produce a start before 1 without seqlengths", {
  gr <- GRanges(
    "chr1", IRanges(start = c(100, 300), end = c(200, 400)),
    strand = c("+", "-")
  )
  e <- Extend(x = gr, upstream = 1000, downstream = 1000)
  expect_equal(start(x = e), c(1, 1))
  expect_equal(end(x = e), c(1200, 1400))
  e <- Extend(x = gr, upstream = 1000, downstream = 1000, from.midpoint = TRUE)
  expect_true(all(start(x = e) >= 1))
  # ranges away from the sequence start are unchanged
  gr2 <- GRanges("chr1", IRanges(start = 5000, end = 6000), strand = "+")
  expect_equal(start(x = Extend(x = gr2, upstream = 1000)), 4000)
})

# Zero-count matrices are numeric ----------------------------------------------

test_that("all-zero sparse matrices are numeric, not logical pattern matrices", {
  X <- sparseMatrix(
    i = 1, j = 1, x = 2, dims = c(2, 2),
    dimnames = list(c("a", "b"), c("x", "y"))
  )
  # AddMissing on an empty matrix returns only the zero matrix it builds
  out <- Signac:::AddMissing(X[, 0, drop = FALSE], cells = c("x", "y"))
  expect_s4_class(out, "dgCMatrix")
  out <- Signac:::AddMissing(X[0, , drop = FALSE], features = c("a", "b"))
  expect_s4_class(out, "dgCMatrix")
  out <- Signac:::PadMissingCells(
    mat = X[0, , drop = FALSE], cells = c("a", "b")
  )
  expect_s4_class(out, "dgCMatrix")

  # PartialMatrix for regions with no fragments
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  tbx <- Rsamtools::TabixFile(file = fpath)
  empty.regions <- GRanges(
    "chr1", IRanges(start = c(1, 5000), end = c(100, 5100))
  )
  pm <- Signac:::PartialMatrix(
    tabix = tbx, regions = empty.regions, cells = colnames(x = atac_small)
  )
  expect_s4_class(pm, "dgCMatrix")
  expect_equal(dim(x = pm), c(2, ncol(x = atac_small)))
  pm <- Signac:::PartialMatrix(tabix = tbx, regions = empty.regions)
  expect_s4_class(pm, "dgCMatrix")

  # cut matrix for a region with no fragments
  cm <- Signac:::SingleFileCutMatrix(
    cellmap = c(cell1 = "cell1"), seqmap = NULL,
    region = GRanges("chr1:1-100"), tabix.file = tbx
  )
  expect_s4_class(cm, "dgCMatrix")
  expect_equal(dim(x = cm), c(1, 100))
})

# Insertions on the first base of a region -----------------------------------

test_that("cut matrices count an end insertion on the first base of the region", {
  # insertions are at base raw + 1, so this fragment has insertions at bases
  # 3001 and 4000. The fragment itself ends before the region at 4000
  frag_df <- data.frame(
    chr = "chr1", start = c(3000, 4100), end = c(3999, 4150),
    bc = "cell1", n = 1
  )
  tsv <- tempfile(fileext = ".tsv")
  write.table(
    x = frag_df, file = tsv, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )
  gz <- tempfile(fileext = ".tsv.gz")
  Rsamtools::bgzip(file = tsv, dest = gz, overwrite = TRUE)
  invisible(Rsamtools::indexTabix(file = gz, format = "bed"))
  tbx <- Rsamtools::TabixFile(file = gz)
  for (s in c("+", "-")) {
    region <- GRanges("chr1", IRanges(start = 4000, end = 4200), strand = s)
    cm <- Signac:::SingleFileCutMatrix(
      cellmap = c(cell1 = "cell1"), seqmap = NULL,
      region = region, tabix.file = tbx
    )
    # base 4000 (column 1), plus bases 4101 and 4151 from the second fragment
    expect_equal(which(x = as.vector(x = cm[1, ]) > 0), c(1, 102, 152))
    expect_equal(sum(cm), 3)
  }
  # several regions: ident bookkeeping maps each read to its own region
  regions <- GRanges(
    "chr1", IRanges(start = c(4000, 4101), end = c(4200, 4301))
  )
  reads <- Signac:::GetReadsInRegion(
    cellmap = c(cell1 = "cell1"), seqmap = NULL,
    region = regions, tabix.file = tbx, verbose = FALSE
  )
  expect_equal(sort(x = reads$ident), c(1, 1, 2))
  unlink(x = c(tsv, gz, paste0(gz, ".tbi")))
})

# Split layers -----------------------------------------------------------------

test_that("GetLayerData combines split layers like JoinLayers", {
  objs <- SplitLayerObjects()
  split.assay <- objs$split[["peaks"]]
  joined.assay <- objs$joined[["peaks"]]
  for (layer in c("counts", "data")) {
    expect_identical(
      object = Signac:::GetLayerData(object = split.assay, layer = layer),
      expected = LayerData(object = joined.assay, layer = layer)
    )
  }
  # the cells within each split layer are not in the order of the assay
  interleaved <- SplitAssayInterleaved(assay = joined.assay)
  expect_identical(
    object = Signac:::GetLayerData(object = interleaved, layer = "counts"),
    expected = LayerData(object = joined.assay, layer = "counts")
  )
  # requested features and cells are returned in the requested order
  feat <- rev(x = rownames(x = joined.assay)[c(2, 5, 9)])
  cells <- rev(x = colnames(x = joined.assay)[c(1, 60, 99)])
  expect_identical(
    object = Signac:::GetLayerData(
      object = interleaved, layer = "counts", features = feat, cells = cells
    ),
    expected = LayerData(object = joined.assay, layer = "counts")[feat, cells]
  )
  # an exact split layer name returns only that layer
  expect_identical(
    object = Signac:::GetLayerData(object = split.assay, layer = "counts.2"),
    expected = LayerData(object = split.assay, layer = "counts.2")
  )
  # the default layers are combined
  expect_identical(
    object = Signac:::GetLayerData(object = split.assay),
    expected = LayerData(object = joined.assay, layer = "counts")
  )
  expect_error(
    object = Signac:::GetLayerData(object = split.assay, layer = "nothing"),
    regexp = "Requested layer not found"
  )
  expect_error(
    object = Signac:::GetLayerData(
      object = split.assay, layer = "counts", cells = "not_a_cell"
    ),
    regexp = "requested cells are not present"
  )
})

test_that("GetLayerData fills features missing from a split layer", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  a1 <- CreateAssay5Object(counts = counts[1:30, 1:40])
  a2 <- CreateAssay5Object(counts = counts[11:40, 41:100])
  merged <- suppressWarnings(merge(x = a1, y = a2))
  expect_true(length(x = Layers(object = merged)) > 1)
  expected <- LayerData(
    object = JoinLayers(object = merged), layer = "counts"
  )
  combined <- Signac:::GetLayerData(object = merged, layer = "counts")
  expect_setequal(
    object = rownames(x = combined), expected = rownames(x = expected)
  )
  expect_equal(
    object = as.matrix(x = combined[rownames(x = expected), ]),
    expected = as.matrix(x = expected)
  )
  # features absent from the first layer are zero for its cells
  expect_equal(
    object = sum(combined[rownames(x = counts)[31:40], 1:40]), expected = 0
  )
})

test_that("GetLayerData combines BPCells split layers", {
  skip_if_not_installed("BPCells")
  objs <- SplitLayerObjects()
  assay <- objs$split[["peaks"]]
  dirs <- c(tempfile(), tempfile())
  withr::defer(unlink(x = dirs, recursive = TRUE))
  for (i in 1:2) {
    l <- paste0("counts.", i)
    LayerData(object = assay, layer = l) <- suppressMessages(
      BPCells::write_matrix_dir(
        mat = as(LayerData(object = assay, layer = l), "dgCMatrix"),
        dir = dirs[i]
      )
    )
  }
  combined <- Signac:::GetLayerData(object = assay, layer = "counts")
  expect_s4_class(object = combined, class = "IterableMatrix")
  expect_equal(
    object = as(object = combined, Class = "dgCMatrix"),
    expected = LayerData(object = objs$joined[["peaks"]], layer = "counts")
  )
  # functions that read the layer also accept BPCells split layers
  objs$split[["peaks"]] <- assay
  expect_identical(
    object = AccessiblePeaks(
      object = objs$split, idents = "g1", min.cells = 3
    ),
    expected = AccessiblePeaks(
      object = objs$joined, idents = "g1", min.cells = 3
    )
  )
})

test_that("GetLayerData pads BPCells split layers lazily", {
  skip_if_not_installed("BPCells")
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  dirs <- c(tempfile(), tempfile())
  withr::defer(unlink(x = dirs, recursive = TRUE))
  # the layers hold different features
  bp1 <- suppressMessages(
    BPCells::write_matrix_dir(mat = counts[1:30, 1:40], dir = dirs[1])
  )
  bp2 <- suppressMessages(
    BPCells::write_matrix_dir(mat = counts[11:40, 41:100], dir = dirs[2])
  )
  merged <- suppressWarnings(merge(
    x = CreateAssay5Object(counts = bp1), y = CreateAssay5Object(counts = bp2)
  ))
  expected <- LayerData(
    object = suppressWarnings(JoinLayers(object = merged)), layer = "counts"
  )
  combined <- Signac:::GetLayerData(object = merged, layer = "counts")
  # padding with zeros keeps the matrix on disk
  expect_s4_class(object = combined, class = "IterableMatrix")
  expect_equal(
    object = as(object = combined, Class = "dgCMatrix"),
    expected = as(object = expected, Class = "dgCMatrix")[
      rownames(x = combined), colnames(x = combined)
    ]
  )
  expect_equal(
    object = sum(as(object = combined, Class = "dgCMatrix")[
      rownames(x = counts)[31:40], 1:40
    ]),
    expected = 0
  )
  # requested features and cells, in the requested order
  feat <- rownames(x = counts)[c(35, 2, 20)]
  cells <- colnames(x = counts)[c(90, 3, 41)]
  expect_equal(
    object = as(object = Signac:::GetLayerData(
      object = merged, layer = "counts", features = feat, cells = cells
    ), Class = "dgCMatrix"),
    expected = as(object = expected, Class = "dgCMatrix")[feat, cells]
  )
  # requested cells from one layer only
  expect_equal(
    object = as(object = Signac:::GetLayerData(
      object = merged, layer = "counts", cells = colnames(x = counts)[1:5]
    ), Class = "dgCMatrix"),
    expected = as(object = counts[1:30, 1:5], Class = "dgCMatrix")
  )
  # a BPCells layer and an in-memory layer give a dgCMatrix
  mixed <- suppressWarnings(merge(
    x = CreateAssay5Object(counts = bp1),
    y = CreateAssay5Object(counts = counts[11:40, 41:100])
  ))
  combined <- Signac:::GetLayerData(object = mixed, layer = "counts")
  expect_s4_class(object = combined, class = "dgCMatrix")
  expect_equal(
    object = combined,
    expected = as(object = expected, Class = "dgCMatrix")[
      rownames(x = combined), colnames(x = combined)
    ]
  )
})

test_that("AccessiblePeaks gives the same result for split layers", {
  objs <- SplitLayerObjects()
  expect_identical(
    object = AccessiblePeaks(object = objs$split),
    expected = AccessiblePeaks(object = objs$joined)
  )
  expect_identical(
    object = AccessiblePeaks(object = objs$split, layer = "counts"),
    expected = AccessiblePeaks(object = objs$joined, layer = "counts")
  )
  expect_identical(
    object = AccessiblePeaks(
      object = objs$split, idents = "g1", min.cells = 3
    ),
    expected = AccessiblePeaks(
      object = objs$joined, idents = "g1", min.cells = 3
    )
  )
  # cells that are all in the second layer
  cells <- colnames(x = objs$joined)[51:100]
  expect_identical(
    object = AccessiblePeaks(object = objs$split, cells = cells),
    expected = AccessiblePeaks(object = objs$joined, cells = cells)
  )
})

test_that("AccessiblePeaks and AverageCountMatrix sum over split layers", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  merged <- suppressWarnings(merge(
    x = CreateSeuratObject(counts = CreateAssay5Object(
      counts = counts[1:60, 1:40]
    )),
    y = CreateSeuratObject(counts = CreateAssay5Object(
      counts = counts[21:100, 41:100]
    ))
  ))
  n.open <- c(
    rowSums(x = counts[1:20, 1:40] > 0),
    rowSums(x = counts[21:60, ] > 0),
    rowSums(x = counts[61:100, 41:100] > 0)
  )
  expect_setequal(
    object = AccessiblePeaks(object = merged, min.cells = 5),
    expected = names(x = which(x = n.open >= 5))
  )
  # features absent from a layer count as zero in that layer
  expected <- as.matrix(x = LayerData(
    object = suppressWarnings(JoinLayers(object = merged[["RNA"]])),
    layer = "counts"
  ))
  grp <- rep(x = c("a", "b"), each = 50)
  merged$grp <- grp
  expect_equal(
    object = Signac:::AverageCountMatrix(
      object = merged, group.by = "grp", layer = "counts"
    ),
    expected = cbind(
      a = rowMeans(x = expected[, grp == "a"]),
      b = rowMeans(x = expected[, grp == "b"])
    )[rownames(x = merged), ]
  )
  expect_error(
    object = AccessiblePeaks(
      object = merged, cells = c(colnames(x = counts)[1], "notacell")
    ),
    regexp = "1 requested cells are not present"
  )
})

test_that("SortIdents gives the same result for split layers", {
  objs <- SplitLayerObjects()
  for (layer in c("data", "counts")) {
    expect_identical(
      object = levels(x = Idents(object = SortIdents(
        object = objs$split, layer = layer, verbose = FALSE
      ))),
      expected = levels(x = Idents(object = SortIdents(
        object = objs$joined, layer = layer, verbose = FALSE
      )))
    )
  }
  expect_equal(
    object = Signac:::AverageCountMatrix(object = objs$split, layer = "data"),
    expected = Signac:::AverageCountMatrix(object = objs$joined, layer = "data")
  )
})

# Empty selections and NA group labels -----------------------------------------

test_that("GetLayerData returns an empty matrix for split layers", {
  objs <- SplitLayerObjects()
  split.assay <- objs$split[["peaks"]]
  joined.assay <- objs$joined[["peaks"]]
  # no cells
  expected <- Signac:::GetLayerData(
    object = joined.assay, layer = "counts", cells = character(0)
  )
  combined <- Signac:::GetLayerData(
    object = split.assay, layer = "counts", cells = character(0)
  )
  expect_equal(object = dim(x = combined), expected = c(100L, 0L))
  expect_identical(object = class(x = combined), expected = class(x = expected))
  expect_identical(object = rownames(x = combined), rownames(x = expected))
  # no features
  expected <- Signac:::GetLayerData(
    object = joined.assay, layer = "counts", features = "not_a_feature"
  )
  combined <- Signac:::GetLayerData(
    object = split.assay, layer = "counts", features = "not_a_feature"
  )
  expect_equal(object = dim(x = combined), expected = c(0L, 100L))
  expect_identical(object = class(x = combined), expected = class(x = expected))
  expect_identical(object = colnames(x = combined), colnames(x = expected))
  # no features, cells from both layers in a new order
  cells <- rev(x = colnames(x = joined.assay))[1:60]
  combined <- Signac:::GetLayerData(
    object = split.assay, layer = "counts", features = character(0),
    cells = cells
  )
  expect_equal(object = dim(x = combined), expected = c(0L, 60L))
  expect_identical(object = colnames(x = combined), expected = cells)
})

test_that("GetLayerData with no cells keeps features of every split layer", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  split.assay <- SeuratObject::CreateAssay5Object(
    counts = list(c1 = counts[1:60, 1:50], c2 = counts[41:100, 51:100])
  )
  joined.assay <- SeuratObject::JoinLayers(object = split.assay)
  for (features in list(NULL, rownames(x = counts)[c(95, 90, 5)])) {
    expected <- Signac:::GetLayerData(
      object = joined.assay, layer = "counts", features = features,
      cells = character(0)
    )
    combined <- Signac:::GetLayerData(
      object = split.assay, layer = "counts", features = features,
      cells = character(0)
    )
    expect_equal(object = dim(x = combined), expected = dim(x = expected))
    expect_identical(object = rownames(x = combined), rownames(x = expected))
    expect_s4_class(object = combined, class = "dgCMatrix")
  }
})

test_that("SumOverLayers and AccessiblePeaks handle no cells", {
  objs <- SplitLayerObjects()
  for (obj in objs) {
    total <- Signac:::SumOverLayers(
      object = obj[["peaks"]],
      layer = "counts",
      cells = character(0),
      FUN = function(mat, cells) Matrix::rowSums(x = mat > 0)
    )
    expect_equal(object = dim(x = total), expected = c(100L, 1L))
    expect_true(object = all(total == 0))
    expect_identical(
      object = AccessiblePeaks(object = obj, cells = character(0)),
      expected = character(0)
    )
  }
})

test_that("AverageCountMatrix drops cells with an NA group", {
  obj <- atac_small
  obj$grp <- rep(x = c("a", "b", NA), length.out = ncol(x = obj))
  expect_warning(
    object = res <- Signac:::AverageCountMatrix(object = obj, group.by = "grp"),
    regexp = "Removing 33 cells with an NA group label"
  )
  counts <- LayerData(object = obj[["peaks"]], layer = "counts")
  grp <- obj$grp
  expect_equal(
    object = unname(obj = res),
    expected = unname(obj = cbind(
      Matrix::rowMeans(x = counts[, which(x = grp == "a")]),
      Matrix::rowMeans(x = counts[, which(x = grp == "b")])
    ))
  )
  expect_identical(object = colnames(x = res), expected = c("a", "b"))
  expect_identical(object = rownames(x = res), expected = rownames(x = obj))
  # NA identities
  Idents(object = obj) <- "grp"
  expect_warning(
    object = m <- Signac:::BinaryIdentMatrix(object = obj),
    regexp = "NA group label"
  )
  expect_equal(object = ncol(x = m), expected = sum(!is.na(x = grp)))
  # no labelled cells
  obj$none <- NA_character_
  expect_error(
    object = suppressWarnings(
      Signac:::BinaryIdentMatrix(object = obj, group.by = "none")
    ),
    regexp = "No cells with a group label"
  )
})

test_that("SortIdents ignores cells with an NA group", {
  obj <- atac_small
  obj$grp <- rep(x = c("a", "b", "c", NA), length.out = ncol(x = obj))
  obj <- suppressWarnings(
    SortIdents(object = obj, label = "grp", verbose = FALSE)
  )
  expect_setequal(object = levels(x = obj$grp), expected = c("a", "b", "c"))
  expect_equal(object = sum(is.na(x = obj$grp)), expected = 25)
  # only two labelled groups
  obj$grp2 <- rep(x = c("a", "b", NA), length.out = ncol(x = obj))
  expect_error(
    object = SortIdents(object = obj, label = "grp2", verbose = FALSE),
    regexp = "at least three different groups"
  )
})

test_that("MatchRegionStats errors clearly on collinear features", {
  metafeatures <- atac_small[["peaks"]][[]]
  metafeatures$GC2 <- metafeatures$GC.percent * 2
  expect_error(
    object = MatchRegionStats(
      meta.feature = metafeatures[11:nrow(x = metafeatures), ],
      query.feature = metafeatures[1:10, ],
      features.match = c("GC.percent", "GC2"),
      n = 10,
      verbose = FALSE
    ),
    regexp = "linear combination of the others"
  )
  # a feature given twice is used once
  expect_identical(
    object = MatchRegionStats(
      meta.feature = metafeatures[11:nrow(x = metafeatures), ],
      query.feature = metafeatures[1:10, ],
      features.match = c("GC.percent", "GC.percent"),
      n = 10,
      verbose = FALSE
    ),
    expected = MatchRegionStats(
      meta.feature = metafeatures[11:nrow(x = metafeatures), ],
      query.feature = metafeatures[1:10, ],
      features.match = "GC.percent",
      n = 10,
      verbose = FALSE
    )
  )
})

test_that("AddChromatinModule drops missing and duplicated features", {
  skip_if_not_installed("chromVAR")
  skip_if_not_installed("BSgenome")
  skip_if_not_installed("Biostrings")
  set.seed(1)
  genome.length <- max(end(x = granges(x = atac_small))) + 1000
  genome <- Biostrings::DNAStringSet(x = c(
    chr1 = paste(
      sample(x = c("A", "C", "G", "T"), size = genome.length, replace = TRUE),
      collapse = ""
    )
  ))
  peaks <- rownames(x = atac_small)
  features <- list(module.a = peaks[1:50], module.b = peaks[51:100])
  messy <- list(
    module.a = c(peaks[1:50], "not_a_peak"),
    module.b = c(peaks[51:100], peaks[51:60])
  )
  set.seed(2)
  expected <- AddChromatinModule(
    object = atac_small, features = features, genome = genome,
    verbose = FALSE
  )
  set.seed(2)
  expect_warning(
    object = obj <- AddChromatinModule(
      object = atac_small, features = messy, genome = genome,
      verbose = FALSE
    ),
    regexp = "removed from modules: module.a"
  )
  expect_equal(object = obj$module.a, expected = expected$module.a)
  expect_equal(object = obj$module.b, expected = expected$module.b)
  expect_error(
    object = suppressWarnings(AddChromatinModule(
      object = atac_small, features = list(module.c = "not_a_peak"),
      genome = genome, verbose = FALSE
    )),
    regexp = "No features found in the peaks assay for module\\(s\\): module.c"
  )
})

# Sparse matrix utilities: sparse input, signs and single rows -----------------

test_that("SubsetMatrix keeps sparse input sparse and keeps dimensions", {
  mat <- sparseMatrix(
    i = c(1, 1, 2, 3), j = c(1, 2, 2, 3), x = c(1, 2, 20, 3),
    dimnames = list(c("a", "b", "c"), c("A", "B", "C"))
  )
  out <- SubsetMatrix(mat = mat, min.rows = 2, min.cols = 1)
  expect_s4_class(out, "dgCMatrix")
  expect_equal(dim(x = out), c(1, 3))
  expect_equal(rownames(x = out), "a")
  out <- SubsetMatrix(mat = mat, max.row.val = NULL, max.col.val = 5)
  expect_equal(colnames(x = out), c("A", "C"))
  # a single row of a dense matrix is also returned as a matrix
  out <- SubsetMatrix(mat = as.matrix(x = mat), min.rows = 2, min.cols = 1)
  expect_true(is.matrix(x = out))
  expect_equal(dim(x = out), c(1, 3))
})

test_that("SparseSpearmanCor handles negative values and explicit zeros", {
  set.seed(1)
  m <- matrix(data = rnorm(n = 200), nrow = 20, ncol = 10)
  m[sample(x = 200, size = 80)] <- 0
  res <- Signac:::SparseSpearmanCor(X = as(m, "CsparseMatrix"))
  expect_equal(
    unname(as.matrix(res)), unname(cor(m, method = "spearman")),
    tolerance = 1e-6
  )
  # explicitly stored zeros are ranked with the other zeros
  pos <- as(abs(m), "CsparseMatrix")
  pos@x[1:5] <- 0
  res <- Signac:::SparseSpearmanCor(X = pos, Y = as(m, "CsparseMatrix"))
  expect_equal(
    unname(as.matrix(res)),
    unname(cor(as.matrix(pos), m, method = "spearman")),
    tolerance = 1e-6
  )
  # pattern matrices
  pat <- as(m != 0, "CsparseMatrix")
  res <- Signac:::SparseSpearmanCor(X = pat)
  expect_equal(
    unname(as.matrix(res)),
    unname(cor(as.matrix(pat) * 1, method = "spearman")),
    tolerance = 1e-6
  )
})

test_that("SparseRowVar returns a variance for sparse and dense input", {
  set.seed(3)
  m <- rsparsematrix(nrow = 30, ncol = 20, density = 0.2)
  rownames(x = m) <- paste0("r", 1:30)
  expected <- apply(X = as.matrix(x = m), MARGIN = 1, FUN = var)
  expect_equal(Signac:::SparseRowVar(x = m), expected)
  expect_equal(Signac:::SparseRowVar(x = as(m, "unpackedMatrix")), expected)
})

test_that("SubsetMatrix gives the same result for sparse and dense input", {
  set.seed(4)
  # negative values, so that the row and column maxima of the sparse matrix
  # must count the implicit zeros
  m <- rsparsematrix(nrow = 30, ncol = 20, density = 0.3)
  m[1, ] <- -abs(x = m[1, ])
  m[, 1] <- -abs(x = m[, 1])
  m[2, 2] <- 5
  dimnames(x = m) <- list(paste0("r", 1:30), paste0("c", 1:20))
  out.sparse <- SubsetMatrix(
    mat = m, min.rows = 1, min.cols = 1, max.row.val = 1, max.col.val = 1
  )
  out.dense <- SubsetMatrix(
    mat = as.matrix(x = m), min.rows = 1, min.cols = 1,
    max.row.val = 1, max.col.val = 1
  )
  expect_s4_class(out.sparse, "dgCMatrix")
  expect_equal(as.matrix(x = out.sparse), out.dense)
  expect_false("r2" %in% rownames(x = out.sparse))
  expect_false("c2" %in% colnames(x = out.sparse))
  # row 1 has only negative stored values, so its maximum is the implicit 0
  # and it fails max.row.val = 0
  out.sparse <- SubsetMatrix(
    mat = m, min.rows = 0, min.cols = 0, max.row.val = 0, max.col.val = 0
  )
  out.dense <- SubsetMatrix(
    mat = as.matrix(x = m), min.rows = 0, min.cols = 0,
    max.row.val = 0, max.col.val = 0
  )
  expect_false("r1" %in% rownames(x = out.sparse))
  expect_false("c1" %in% colnames(x = out.sparse))
  expect_equal(dim(x = out.sparse), dim(x = out.dense))
})

test_that("SparseSpearmanCor gives a clear error for NA values", {
  set.seed(5)
  m <- rsparsematrix(nrow = 10, ncol = 3, density = 0.6)
  m@x[1] <- NA
  expect_error(
    Signac:::SparseSpearmanCor(X = m),
    regexp = "containing NA values"
  )
})

# Gene annotations -------------------------------------------------------------

test_that("GetTSSPositions accepts gene_type and biotypes = NULL", {
  ann <- Annotation(object = atac_small)
  expected <- GetTSSPositions(ranges = ann)
  # gencode annotations name the biotype column gene_type
  gencode <- ann
  gencode$gene_type <- gencode$gene_biotype
  gencode$gene_biotype <- NULL
  expect_equal(GetTSSPositions(ranges = gencode), expected)
  # without a biotype column, all genes can still be used
  no.biotype <- ann
  no.biotype$gene_biotype <- NULL
  tss <- GetTSSPositions(ranges = no.biotype, biotypes = NULL)
  expect_equal(length(x = tss), length(x = unique(x = ann$gene_id)))
  expect_error(
    GetTSSPositions(ranges = no.biotype),
    regexp = "does not contain gene_biotype"
  )
})

test_that("LookupGeneCoords does not span several chromosomes", {
  obj <- atac_small
  ann <- Annotation(object = obj)
  gene <- ann$gene_name[1]
  expected <- LookupGeneCoords(object = obj, gene = gene)
  # a copy of the gene on a second chromosome, as for pseudoautosomal genes
  copy <- ann[ann$gene_name %in% gene]
  copy <- GRanges(
    seqnames = "chr2", ranges = ranges(x = copy) + 1e6,
    strand = strand(x = copy), mcols(x = copy)
  )
  seqlevels(x = ann) <- union(x = seqlevels(x = ann), y = "chr2")
  suppressWarnings(Annotation(object = obj) <- c(ann, copy))
  expect_warning(
    gr <- LookupGeneCoords(object = obj, gene = gene),
    regexp = "more than one chromosome"
  )
  expect_equal(gr, expected)
})

# Fragment objects without cell information ------------------------------------

test_that("reads and cut matrices use all cells when fragment cells are NULL", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  with.cells <- atac_small
  Fragments(object = with.cells) <- NULL
  Fragments(object = with.cells) <- CreateFragmentObject(
    path = fpath, cells = colnames(x = atac_small), tolerance = 0.5,
    verbose = FALSE
  )
  # a single fragment object without cell information holds every cell
  frags <- Fragments(object = with.cells)[[1]]
  slot(object = frags, name = "cells") <- NULL
  no.cells <- atac_small
  no.cells[["peaks"]] <- SetAssayData(
    object = no.cells[["peaks"]], layer = "fragments", new.data = frags
  )
  expect_null(
    GetFragmentData(object = Fragments(object = no.cells)[[1]], slot = "cells")
  )
  region <- GRanges("chr1", IRanges(start = 1, end = 2e6))
  reads <- Signac:::MultiGetReadsInRegion(
    object = with.cells, region = region, verbose = FALSE
  )
  expect_gt(nrow(x = reads), 0)
  expect_equal(
    Signac:::MultiGetReadsInRegion(
      object = no.cells, region = region, verbose = FALSE
    ),
    reads
  )
  cut.region <- GRanges("chr1", IRanges(start = 10000, end = 20000))
  cm <- Signac:::CutMatrix(
    object = with.cells, region = cut.region
  )
  expect_gt(sum(cm), 0)
  expect_equal(
    Signac:::CutMatrix(object = no.cells, region = cut.region),
    cm
  )
})
