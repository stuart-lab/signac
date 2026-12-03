library(GenomicRanges)
library(SeuratObject)
library(Matrix)

suppressWarnings(RNGversion(vstr = "3.5.3"))

# Helper: build a valid RegionAggregation backed by a random matrix
build_fake_agg <- function(name = "TF1", upstream = 100L, downstream = 100L) {
  set.seed(1)
  ncells <- ncol(atac_small)
  total_pos <- upstream + downstream + 1
  mat <- matrix(
    runif(ncells * total_pos),
    nrow = ncells, ncol = total_pos
  )
  rownames(mat) <- colnames(atac_small)
  regions <- GRanges("chr1", IRanges(c(100, 1000), c(100, 1000)))
  CreateRegionAggregationObject(
    mat = mat, regions = regions,
    upstream = upstream, downstream = downstream,
    name = name, cells = rownames(mat)
  )
}

# Footprint end-to-end ---------------------------------------------------------

fpath_headered <- system.file(
  "extdata", "fragments_header.tsv.gz", package = "Signac"
)
cells <- colnames(x = atac_small)
frags <- CreateFragmentObject(
  path = fpath_headered, cells = cells, verbose = FALSE, tolerance = 0.5
)
Fragments(atac_small) <- NULL
Fragments(atac_small) <- frags
pwm <- readRDS("../testdata/pwm_2motifs.rds")
genome.fasta <- system.file("extdata", "chr1_start.fa", package = "Signac")
genome <- Rsamtools::FaFile(genome.fasta)

test_that("Footprint works end-to-end", {
  skip_if_not_installed("motifmatchr")
  expect_warning(test_atac <- AddMotifs(
    object = atac_small, genome = genome, pfm = pwm, verbose = FALSE
  ))
  test_atac <- Footprint(
    object = test_atac, motif.name = names(x = pwm),
    compute.expected = FALSE, genome = genome
  )
  test_df <- GetFootprintData(object = test_atac, features = c("MA0031.1"))
  # insertions are counted at base raw + 1
  expect_equal(sum(test_df$count), 1052, tolerance = 1e-3)

  test_width <- length(pwm[[1]]) +
    RegionAggr(test_atac)[[1]]@upstream +
    RegionAggr(test_atac)[[1]]@downstream
  expect_equal(
    dim(x = RegionAggr(object = test_atac)[[1]]@matrix),
    c(100, test_width)
  )
  expect_equal(RegionAggNames(object = test_atac), c("MA0030.1", "MA0031.1"))
})

# InsertionBias / expected insertions -------------------------------------------

# InsertionBias requires every one of the 4096 hexamers to be observed among the
# Tn5 insertions in the region. fragments_hexamer.tsv.gz holds the bundled
# fragments plus one fragment per hexamer; see data-raw/hexamer_fragments.R.
hexfrag.path <- "../testdata/fragments_hexamer.tsv.gz"

test_that("InsertionBias and Footprint(compute.expected) work with a FaFile", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("motifmatchr")
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- CreateFragmentObject(
    path = hexfrag.path, cells = cells, verbose = FALSE, tolerance = 0.5
  )

  # InsertionBias on a FaFile previously failed in getSeq(genome, "chr1")
  chr.len <- GenomeInfoDb::seqlengths(genome)[["chr1"]]
  biased <- InsertionBias(
    object = obj, genome = genome,
    region = paste0("chr1:1-", chr.len), verbose = FALSE
  )
  bias <- Bias(object = biased)
  expect_length(bias, 4096)
  expect_true(all(is.finite(bias)))
  expect_true(all(bias > 0))
  expect_true(all(nchar(names(bias)) == 6))

  # Footprint computes the bias itself when none is stored
  expect_null(Bias(object = obj))
  obj <- suppressWarnings(AddMotifs(
    object = obj, genome = genome, pfm = pwm, verbose = FALSE
  ))
  obj <- Footprint(
    object = obj, motif.name = names(x = pwm),
    compute.expected = TRUE, genome = genome, verbose = FALSE
  )
  expect_equal(Bias(object = obj[["peaks"]]), bias)
  fp <- GetFootprintData(object = obj, features = "MA0031.1")
  expect_setequal(unique(fp$class), c("Observed", "Expected"))
  expected.counts <- fp$count[fp$class == "Expected"]
  expect_true(all(is.finite(expected.counts)))
  expect_true(all(expected.counts > 0))
  # observed counts include the bundled fragments, as without the extra ones
  expect_gt(sum(fp$count[fp$class == "Observed"]), 0)
})

# BackgroundMeanNorm -----------------------------------------------------------

test_that("BackgroundMeanNorm divides matrix by flank mean", {
  m <- matrix(1:1000, nrow = 5, ncol = 200)
  res <- Signac:::BackgroundMeanNorm(m, background = 50)
  expect_equal(dim(res), dim(m))
  flank_mean <- mean(m[, c(1:50, (ncol(m) - 49):ncol(m))])
  expect_equal(as.vector(res), as.vector(m) / flank_mean)
})

test_that("BackgroundMeanNorm errors on a window narrower than the flanks", {
  m <- matrix(1:400, nrow = 5, ncol = 80)
  expect_error(
    Signac:::BackgroundMeanNorm(m, background = 50),
    regexp = "Cannot compute flanking positions"
  )
})

# Cut matrix cell handling -----------------------------------------------------

test_that("MultiRegionCutMatrix restricts to the requested cells", {
  obj <- atac_small
  regions <- GenomicRanges::resize(
    granges(obj[["peaks"]])[1:5], width = 200, fix = "center"
  )
  want <- colnames(obj)[1:5]
  cm <- Signac:::MultiRegionCutMatrix(
    object = obj[["peaks"]], regions = regions, cells = want
  )
  expect_equal(nrow(cm), length(want))
  expect_setequal(rownames(cm), want)

  # NULL still means all cells in the fragment file
  cm.all <- Signac:::MultiRegionCutMatrix(
    object = obj[["peaks"]], regions = regions, cells = NULL
  )
  expect_equal(nrow(cm.all), ncol(obj))
})

test_that("Footprint labels aggregation rows with the matching cells", {
  skip_if_not_installed("motifmatchr")
  expect_warning(test_atac <- AddMotifs(
    object = atac_small, genome = genome, pfm = pwm, verbose = FALSE
  ))
  test_atac <- Footprint(
    object = test_atac, motif.name = names(x = pwm)[1],
    compute.expected = FALSE, genome = genome
  )
  agg <- RegionAggr(object = test_atac)[[1]]
  expect_equal(nrow(agg@matrix), length(agg@cells))
  expect_equal(agg@cells, Cells(test_atac[["peaks"]]))
  expect_false(anyNA(agg@cells))
})

test_that("Footprint requires a key for each set of supplied regions", {
  regions <- list(
    GRanges("chr1", IRanges(c(100, 200), width = 10)),
    GRanges("chr1", IRanges(c(300, 400), width = 10))
  )
  expect_error(
    Footprint(
      object = atac_small[["peaks"]], genome = genome, regions = regions,
      key = "onlyone", compute.expected = FALSE, verbose = FALSE
    ),
    regexp = "key needs to be supplied for each"
  )
})

# GetMotifSize -----------------------------------------------------------------

test_that("GetMotifSize returns motif width from RegionAggregation", {
  obj <- atac_small
  agg <- build_fake_agg(name = "TF1")
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(TF1 = agg)
  sizes <- Signac:::GetMotifSize(obj, features = "TF1")
  expect_equal(sizes[["TF1"]], 1L)
})

test_that("GetMotifSize errors when feature missing", {
  obj <- atac_small
  expect_error(
    Signac:::GetMotifSize(obj, features = "NoSuchTF"),
    regexp = "No footprinting data"
  )
})

test_that("GetMotifSize handles multiple features", {
  obj <- atac_small
  agg1 <- build_fake_agg(name = "TF1")
  agg2 <- build_fake_agg(name = "TF2")
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(agg1, agg2)
  sizes <- Signac:::GetMotifSize(obj, features = c("TF1", "TF2"))
  expect_equal(length(sizes), 2)
  expect_equal(names(sizes), c("TF1", "TF2"))
  # build_fake_agg uses 1-bp regions, so motif size should be 1
  expect_equal(unname(sizes), c(1L, 1L))
})

# GetFootprintData -------------------------------------------------------------

test_that("GetFootprintData errors on non-ChromatinAssay5", {
  obj <- atac_small
  obj[["normal"]] <- SeuratObject::CreateAssay5Object(
    counts = as(matrix(0, 3, ncol(atac_small),
      dimnames = list(c("a", "b", "c"), colnames(atac_small))), "CsparseMatrix")
  )
  expect_error(
    GetFootprintData(obj, features = "TF1", assay = "normal"),
    regexp = "ChromatinAssay5"
  )
})

test_that("GetFootprintData warns on missing feature", {
  obj <- atac_small
  Idents(obj) <- "cluster"
  expect_warning(
    res <- GetFootprintData(obj, features = "NoSuchTF"),
    regexp = "not found"
  )
})

test_that("GetFootprintData returns expected columns and class types", {
  obj <- atac_small
  Idents(obj) <- "cluster"
  agg <- build_fake_agg(name = "TF1")
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(TF1 = agg)
  res <- GetFootprintData(obj, features = "TF1")
  expect_s3_class(res, "data.frame")
  expect_true(all(c("feature", "class", "position") %in% colnames(res)))
  expect_equal(unique(res$feature), "TF1")
  expect_setequal(unique(res$class), c("Observed", "Expected"))
  expect_gt(nrow(res), 0)
})

# GetFootprintRegions ----------------------------------------------------------

test_that("GetFootprintRegions finds motif positions by ID and common name", {
  nrow_data <- nrow(atac_small[["peaks"]])
  pos_list <- GRangesList(
    M1 = GRanges("chr1", IRanges(c(100, 200), c(110, 210))),
    M2 = GRanges("chr1", IRanges(300, 310))
  )
  motif_data <- as(
    matrix(0, nrow_data, 2,
      dimnames = list(rownames(atac_small[["peaks"]]), c("M1", "M2"))),
    "CsparseMatrix"
  )
  m <- new(
    Class = "Motif",
    data = motif_data, pwm = list(),
    motif.names = list(M1 = "TF1", M2 = "TF2"),
    meta.data = data.frame(row.names = c("M1", "M2")),
    positions = pos_list
  )
  # By motif ID
  by_id <- Signac:::GetFootprintRegions(m, motif.name = "M1")
  expect_s4_class(by_id, "GRanges")
  expect_equal(length(by_id), 2)
  expect_equal(start(by_id), c(100, 200))
  expect_equal(end(by_id), c(110, 210))
  # By common name should match the same positions
  by_name <- Signac:::GetFootprintRegions(m, motif.name = "TF1")
  expect_identical(by_name, by_id)
})

test_that("GetFootprintRegions errors on missing", {
  motif_data <- as(
    matrix(0, 2, 1, dimnames = list(c("a", "b"), "M1")),
    "CsparseMatrix"
  )
  m <- new(
    Class = "Motif",
    data = motif_data, pwm = list(),
    motif.names = list(M1 = "TF1"),
    meta.data = data.frame(row.names = "M1"),
    positions = GRangesList(M1 = GRanges("chr1", IRanges(1, 10)))
  )
  expect_error(
    Signac:::GetFootprintRegions(m, motif.name = "ZZZ"),
    regexp = "not found"
  )
})

test_that("GetFootprintRegions errors when positions missing", {
  motif_data <- as(
    matrix(0, 2, 1, dimnames = list(c("a", "b"), "M1")),
    "CsparseMatrix"
  )
  m <- CreateMotifObject(data = motif_data)
  expect_error(
    Signac:::GetFootprintRegions(m, motif.name = "M1"),
    regexp = "positions"
  )
})

# Footprint dispatch validation ------------------------------------------------

test_that("Footprint.Seurat dispatches and errors without motif/regions", {
  obj <- atac_small
  expect_error(
    Footprint(object = obj, genome = "fake"),
    regexp = "motif|region"
  )
})

test_that("Footprint.ChromatinAssay5 errors on motif and regions both", {
  obj <- atac_small[["peaks"]]
  expect_error(
    Footprint(
      object = obj, genome = "fake",
      motif.name = "TF1", regions = GRanges("chr1", IRanges(1, 1))
    ),
    regexp = "Choose one"
  )
})

test_that("Footprint.ChromatinAssay5 errors on key length mismatch", {
  obj <- atac_small[["peaks"]]
  nrow_data <- nrow(obj)
  pos_list <- GRangesList(
    M1 = GRanges("chr1", IRanges(c(100, 200), c(110, 210))),
    M2 = GRanges("chr1", IRanges(c(300), c(310)))
  )
  motif_data <- as(
    matrix(0, nrow_data, 2,
      dimnames = list(rownames(obj), c("M1", "M2"))),
    "CsparseMatrix"
  )
  m <- new(
    Class = "Motif",
    data = motif_data, pwm = list(),
    motif.names = list(M1 = "TF1", M2 = "TF2"),
    meta.data = data.frame(row.names = c("M1", "M2")),
    positions = pos_list
  )
  Motifs(obj) <- m
  expect_error(
    Footprint(
      object = obj, genome = "fake",
      motif.name = c("M1", "M2"), key = "single_key"
    ),
    regexp = "Key needs to be supplied for each"
  )
})

test_that("Footprint.ChromatinAssay5 errors on inconsistent widths", {
  obj <- atac_small[["peaks"]]
  expect_error(
    Footprint(
      object = obj, genome = "fake",
      regions = list(GRanges("chr1", IRanges(c(1, 100), c(50, 150)))),
      key = "test"
    ),
    regexp = "same width"
  )
})

# RegionAggr<- -----------------------------------------------------------------

test_that("RegionAggr<- assignment works", {
  obj <- atac_small
  agg <- build_fake_agg(name = "TF1")
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(TF1 = agg)
  expect_equal(length(RegionAggr(obj[["peaks"]])), 1)
  expect_equal(RegionAggNames(obj[["peaks"]]), "TF1")
  RegionAggr(obj, overwrite = TRUE) <- list(TF2 = build_fake_agg(name = "TF2"))
  expect_true("TF2" %in% RegionAggNames(obj))
})


# Seqlevels across multiple fragment files --------------------------------------

# Write a small tabix-indexed fragment file containing the given fragments
write_test_fragments <- function(df) {
  raw <- tempfile(fileext = ".tsv")
  out <- tempfile(fileext = ".tsv.gz")
  write.table(
    x = df, file = raw, sep = "\t",
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )
  Rsamtools::bgzip(file = raw, dest = out, overwrite = TRUE)
  file.remove(raw)
  Rsamtools::indexTabix(file = out, format = "bed")
  return(out)
}

test_that("CutMatrix reads a seqname missing from an earlier fragment file", {
  obj <- atac_small
  all.cells <- colnames(x = obj)
  cells.a <- all.cells[1:10]
  cells.b <- all.cells[11:20]

  # first file holds chr1 only, second holds the chr2 region we ask for. Each
  # cell is linked to exactly one file
  frag.a <- write_test_fragments(data.frame(
    chr = "chr1",
    start = seq(from = 1000, by = 100, length.out = length(x = cells.a)),
    end = seq(from = 1050, by = 100, length.out = length(x = cells.a)),
    cell = cells.a,
    count = 1L
  ))
  frag.b <- write_test_fragments(data.frame(
    chr = "chr2",
    start = seq(from = 2000, by = 100, length.out = length(x = cells.b)),
    end = seq(from = 2050, by = 100, length.out = length(x = cells.b)),
    cell = cells.b,
    count = 1L
  ))

  obj.a <- CreateFragmentObject(
    path = frag.a, cells = setNames(cells.a, cells.a), verbose = FALSE
  )
  obj.b <- CreateFragmentObject(
    path = frag.b, cells = setNames(cells.b, cells.b), verbose = FALSE
  )
  Fragments(obj[["peaks"]]) <- NULL
  Fragments(obj[["peaks"]]) <- list(obj.a, obj.b)

  region <- GRanges("chr2", IRanges(start = 1500, end = 3500))
  cm <- Signac:::CutMatrix(
    object = obj, region = region, assay = "peaks"
  )

  # the chr2 fragments live in the second file only, so pruning the region
  # against the first file must not remove chr2 for the second
  expect_false(is.null(x = cm))
  expect_equal(nrow(x = cm), length(x = all.cells))
  expect_gt(sum(cm), 0)
  expect_equal(sum(cm[cells.a, ]), 0)
  expect_gt(sum(cm[cells.b, ]), 0)
})

test_that("MultiRegionCutMatrix reads across fragment files with disjoint seqnames", {
  obj <- atac_small
  all.cells <- colnames(x = obj)
  cells.a <- all.cells[1:10]
  cells.b <- all.cells[11:20]

  frag.a <- write_test_fragments(data.frame(
    chr = "chr1",
    start = seq(from = 1000, by = 100, length.out = length(x = cells.a)),
    end = seq(from = 1050, by = 100, length.out = length(x = cells.a)),
    cell = cells.a,
    count = 1L
  ))
  frag.b <- write_test_fragments(data.frame(
    chr = "chr2",
    start = seq(from = 2000, by = 100, length.out = length(x = cells.b)),
    end = seq(from = 2050, by = 100, length.out = length(x = cells.b)),
    cell = cells.b,
    count = 1L
  ))

  obj.a <- CreateFragmentObject(
    path = frag.a, cells = setNames(cells.a, cells.a), verbose = FALSE
  )
  obj.b <- CreateFragmentObject(
    path = frag.b, cells = setNames(cells.b, cells.b), verbose = FALSE
  )
  Fragments(obj[["peaks"]]) <- NULL
  Fragments(obj[["peaks"]]) <- list(obj.a, obj.b)

  regions <- GRanges(
    c("chr1", "chr2"), IRanges(start = c(500, 1500), width = 2001)
  )
  cm <- Signac:::MultiRegionCutMatrix(
    object = obj[["peaks"]], regions = regions, cells = all.cells
  )

  # only the cells linked to a fragment file get a row, but both files must
  # contribute: the chr2 file is read even though chr2 is absent from the first
  expect_setequal(rownames(x = cm), c(cells.a, cells.b))
  expect_gt(sum(cm[cells.a, ]), 0)
  expect_gt(sum(cm[cells.b, ]), 0)
})

test_that("Expected insertions use the hexamer of the observed column's base", {
  skip_if_not_installed("Biostrings")
  hexamers <- names(Biostrings::oligonucleotideFrequency(
    x = Biostrings::DNAString("A"), width = 6
  ))
  set.seed(42)
  bias <- setNames(runif(n = length(hexamers)), hexamers)
  region.start <- 20001
  region.end <- 20200
  plus <- GRanges("chr1", IRanges(region.start, region.end), strand = "+")
  minus <- GRanges("chr1", IRanges(region.start, region.end), strand = "-")

  seqs <- Signac:::GetHexSequence(genome = genome, regions = c(plus))
  expected.plus <- Signac:::FindExpectedInsertions(
    dna.sequence = seqs, bias = bias, verbose = FALSE
  )
  expect_length(expected.plus, width(plus))

  # the bias of the hexamer that InsertionBias() assigns to an insertion at
  # each base of the window, which the observed column j counts
  bases <- region.start:region.end
  hex <- as.character(Biostrings::getSeq(
    x = genome,
    GRanges("chr1", IRanges(start = bases - 3, end = bases + 2))
  ))
  reference <- unname(bias[hex])
  expect_equal(expected.plus / expected.plus[[1]], reference / reference[[1]])

  # the same region on the minus strand reads the same hexamers in reverse,
  # matching the reversed observed columns
  expected.minus <- Signac:::FindExpectedInsertions(
    dna.sequence = Signac:::GetHexSequence(genome = genome, regions = minus),
    bias = bias, reverse = TRUE, verbose = FALSE
  )
  expect_equal(expected.minus, rev(expected.plus))
})

# Chromosome boundaries --------------------------------------------------------

test_that("DropOutOfBoundsRegions removes windows past the chromosome ends", {
  chr.len <- GenomeInfoDb::seqlengths(genome)[["chr1"]]
  regions <- GRanges(
    seqnames = "chr1",
    ranges = IRanges(start = c(100, 5000, chr.len - 100), width = 10),
    strand = c("+", "+", "-")
  )
  expect_message(
    kept <- Signac:::DropOutOfBoundsRegions(
      regions = regions, genome = genome, upstream = 250, downstream = 250
    ),
    regexp = "Removing 2 regions"
  )
  expect_equal(start(kept), 5000)
  # the hexamer padding is taken into account
  edge <- GRanges("chr1", IRanges(start = 251, width = 10), strand = "+")
  expect_length(
    Signac:::DropOutOfBoundsRegions(
      regions = edge, genome = genome, upstream = 250, downstream = 250,
      verbose = FALSE
    ),
    1
  )
  expect_error(
    Signac:::DropOutOfBoundsRegions(
      regions = edge, genome = genome, upstream = 250, downstream = 250,
      padding = c(3L, 2L), verbose = FALSE
    ),
    regexp = "far enough from the chromosome ends"
  )
})

test_that("DropOutOfBoundsRegions errors informatively on empty input", {
  expect_error(
    Signac:::DropOutOfBoundsRegions(
      regions = GRanges(), genome = genome, upstream = 250, downstream = 250,
      verbose = FALSE
    ),
    regexp = "No regions to footprint"
  )
})

test_that("Footprint skips motifs near chromosome ends", {
  skip_if_not_installed("Biostrings")
  chr.len <- GenomeInfoDb::seqlengths(genome)[["chr1"]]
  regions <- GRanges(
    seqnames = "chr1",
    ranges = IRanges(start = c(100, 20001, 30001, chr.len - 20), width = 10),
    strand = c("+", "+", "-", "-"),
    seqinfo = seqinfo(genome)
  )
  hexamers <- names(Biostrings::oligonucleotideFrequency(
    x = Biostrings::DNAString("A"), width = 6
  ))
  obj <- atac_small[["peaks"]]
  Bias(obj) <- setNames(rep(1, length(hexamers)), hexamers)
  for (expected in c(FALSE, TRUE)) {
    expect_message(
      fp <- Footprint(
        object = obj, genome = genome, regions = regions, key = "edge",
        compute.expected = expected, verbose = TRUE
      ),
      regexp = "Removing 2 regions"
    )
    agg <- RegionAggr(object = fp)[[1]]
    expect_equal(length(agg@regions), 2)
    expect_equal(ncol(agg@matrix), 10 + 250 + 250)
    expect_length(agg@expected, 10 + 250 + 250)
  }
})

test_that("FindExpectedInsertions errors on sequences of different widths", {
  skip_if_not_installed("Biostrings")
  seqs <- Biostrings::DNAStringSet(c("ACGTACGTAC", "ACGTACG"))
  expect_error(
    Signac:::FindExpectedInsertions(
      dna.sequence = seqs, bias = c(AAAAAA = 1), verbose = FALSE
    ),
    regexp = "same width"
  )
})

test_that("InsertionBias ignores insertions at the chromosome ends", {
  skip_if_not_installed("Biostrings")
  chr.len <- GenomeInfoDb::seqlengths(genome)[["chr1"]]
  frags <- read.table(file = hexfrag.path, sep = "\t", comment.char = "#")
  # fragments whose insertions lie within 3 bases of either end of chr1
  edge <- data.frame(
    V1 = "chr1", V2 = c(0L, chr.len - 50L), V3 = c(50L, chr.len),
    V4 = frags$V4[[1]], V5 = 1L
  )
  frags <- rbind(frags[, 1:5], edge)
  frags <- frags[order(frags$V1, frags$V2), ]
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- CreateFragmentObject(
    path = write_test_fragments(df = frags), cells = cells,
    verbose = FALSE, tolerance = 0.5
  )
  biased <- InsertionBias(
    object = obj, genome = genome,
    region = paste0("chr1:1-", chr.len), verbose = FALSE
  )
  bias <- Bias(object = biased)
  expect_length(bias, 4096)
  expect_true(all(is.finite(bias)))
})

# GetFootprintData edge cases --------------------------------------------------

# a RegionAggregation whose expected insertions increase along the window,
# normalized by the flanks of the full window
build_agg_expected <- function(cells, upstream, downstream) {
  set.seed(1)
  n <- upstream + downstream + 1
  mat <- matrix(runif(length(cells) * n), nrow = length(cells))
  rownames(mat) <- cells
  expected <- seq_len(n)
  expected <- expected / mean(expected[Signac:::FlankPositions(n = n)])
  CreateRegionAggregationObject(
    mat = mat, regions = GRanges("chr1", IRanges(c(100, 1000), width = 1)),
    upstream = upstream, downstream = downstream, name = "TF1",
    cells = cells, expected = expected
  )
}

test_that("GetFootprintData normalizes truncated expected insertions", {
  obj <- atac_small
  Idents(obj) <- "cluster"
  all.cells <- colnames(x = obj)
  agg1 <- build_agg_expected(
    cells = all.cells[1:50], upstream = 100, downstream = 100
  )
  agg2 <- build_agg_expected(
    cells = all.cells[51:100], upstream = 150, downstream = 120
  )
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(agg1, agg2)
  expect_warning(
    fp <- GetFootprintData(object = obj, features = "TF1"),
    regexp = "Truncating"
  )
  expected <- fp$count[fp$class == "Expected"]
  expect_length(expected, 201)
  # the expected insertions are normalized by the same flanks as the observed
  expect_equal(mean(expected[Signac:::FlankPositions(n = 201)]), 1)
})

test_that("GetFootprintData returns NULL when there is no data", {
  obj <- atac_small
  Idents(obj) <- "cluster"
  expect_warning(
    res <- GetFootprintData(object = obj, features = "NoSuchTF"),
    regexp = "not found"
  )
  expect_null(res)
  # footprint computed for cells that are not in the object
  agg <- build_fake_agg(name = "TF1")
  agg@cells <- paste0("other_", agg@cells)
  RegionAggr(obj[["peaks"]], overwrite = TRUE) <- list(TF1 = agg)
  expect_warning(
    res <- GetFootprintData(object = obj, features = "TF1"),
    regexp = "None of the requested cells"
  )
  expect_null(res)
})

# GetFootprintRegions edge cases -----------------------------------------------

test_that("GetFootprintRegions handles motifs sharing a common name", {
  motif_data <- as(
    matrix(0, 2, 2, dimnames = list(c("a", "b"), c("M1", "M2"))),
    "CsparseMatrix"
  )
  m <- new(
    Class = "Motif",
    data = motif_data, pwm = list(),
    motif.names = list(M1 = "TF1", M2 = "TF1"),
    meta.data = data.frame(row.names = c("M1", "M2")),
    positions = GRangesList(
      M1 = GRanges("chr1", IRanges(c(100, 200), c(110, 210))),
      M2 = GRanges("chr1", IRanges(300, 310))
    )
  )
  expect_warning(
    regions <- Signac:::GetFootprintRegions(m, motif.name = "TF1"),
    regexp = "Several motifs are named TF1"
  )
  expect_equal(start(regions), c(100, 200))
  expect_equal(start(Signac:::GetFootprintRegions(m, motif.name = "M2")), 300)
})

test_that("GetFootprintRegions errors informatively without a Motif object", {
  expect_error(
    Signac:::GetFootprintRegions(motif.obj = NULL, motif.name = "TF1"),
    regexp = "No motif information"
  )
})
