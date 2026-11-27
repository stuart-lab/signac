test_that("Importing data from mgatk works", {
  set.seed(1)
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir)

  # We imported 11 cells
  expect_equal(object = dim(mgatk$depth), expected = c(11, 1))

  # We get + and - counts for every position
  expect_equal(
    object = dim(mgatk$counts),
    expected = c(8 * dim(mgatk$refallele)[1], 11)
  )
})

test_that("Variant calling is operational", {
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir)
  var_df <- IdentifyVariants(mgatk$counts, mgatk$refallele)
  possible_vars_df <- var_df[
    var_df$strand_correlation > 0.65 & var_df$n_cells_conf_detected > 3,
  ]
  homoplasmic_vars <- possible_vars_df[possible_vars_df$mean > 0.9, "variant"]
  heteroplasmic_vars <- possible_vars_df[possible_vars_df$mean < 0.5, "variant"]

  # We get the expected # of homoplasmic variants
  expect_equal(object = length(homoplasmic_vars), expected = 42)

  # We get the expected # of heteroplasmic variants
  expect_equal(object = length(heteroplasmic_vars), expected = 11)
})

test_that("Allele frequency calculation works", {
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir)
  vars.compute <- c("627G>A", "1888G>A", "1888G>C")
  expected <- new("dgCMatrix",
    i = c(1L, 0L, 2L, 1L, 0L, 2L, 1L, 2L, 0L, 0L, 1L, 1L, 0L, 2L),
    p = c(0L, 1L, 3L, 3L, 4L, 6L, 8L, 9L, 10L, 11L, 12L, 14L),
    Dim = c(3L, 11L), Dimnames = list(
      c("627G>A", "1888G>A", "1888G>C"),
      c(
        "ACAGGCCGTGGTCGAA-1", "AAACTGCAGAGTCCGA-1", "AAAGATGCAATGGCTT-1",
        "ACTAGGTAGTGTCGGA-1", "ACCATCCTCTTGTCGC-1", "ACAGAAATCTATCTCA-1",
        "AATGGCTCAACGTAGG-1", "ACCAAACGTTGTGAGG-1", "AACCGATTCAAGAGAT-1",
        "ACTAGGTCAATGCCAT-1", "AAAGGGCAGCTACGCC-1"
      )
    ),
    x = c(
      0.0947368421052632,
      0.0955631399317406, 0.00273972602739726, 0.108108108108108,
      0.0833333333333333, 0.00409836065573771, 0.0256410256410256,
      0.00233100233100233, 0.087431693989071, 0.13768115942029,
      0.0308788598574822, 0.072, 0.0254237288135593, 0.00689655172413793
    ),
    factors = list()
  )
  alleles <- AlleleFreq(
    object = mgatk$counts, variants = vars.compute
  )
  expect_equal(object = alleles, expected = expected)
})

test_that("AlleleFreq works for a single variant", {
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir)
  multi <- AlleleFreq(
    object = mgatk$counts, variants = c("627G>A", "1888G>A", "1888G>C")
  )
  single <- AlleleFreq(object = mgatk$counts, variants = "627G>A")

  # result stays a 1-row matrix rather than collapsing to a vector
  expect_equal(object = dim(single), expected = c(1L, ncol(x = mgatk$counts)))
  expect_equal(object = rownames(x = single), expected = "627G>A")
  # values match the corresponding row of the multi-variant computation
  expect_equal(
    object = as.numeric(single["627G>A", ]),
    expected = as.numeric(multi["627G>A", ])
  )
})

test_that("AlleleFreq errors informatively on a malformed count matrix", {
  # rownames are "letter-position-strand"; here the forward and reverse rows
  # for the variant resolve to different positions, violating the structural
  # assumption
  m <- Matrix::Matrix(
    data = c(1, 2, 3, 4, 5, 6), nrow = 3, ncol = 2, sparse = TRUE
  )
  rownames(m) <- c("T-100-fwd", "0T-10-rev", "T-100-rev")
  colnames(m) <- c("cell1", "cell2")
  expect_error(
    AlleleFreq(object = m, variants = "100C>T"),
    regexp = "forward and a reverse strand entry"
  )
})

test_that("AlleleFreq names a variant that is absent from the matrix", {
  m <- Matrix::Matrix(
    data = c(1, 2, 3, 4), nrow = 2, ncol = 2, sparse = TRUE
  )
  rownames(m) <- c("T-100-fwd", "T-100-rev")
  colnames(m) <- c("cell1", "cell2")
  # a variant with no rows at all previously gave "subscript out of bounds"
  expect_error(
    AlleleFreq(object = m, variants = "200C>G"),
    regexp = "200C>G"
  )
})

test_that("ReadMQuad imports data correctly", {
  data.dir <- system.file(
    "extdata", "test_mquad", package = "Signac"
  )
  cb.path <- file.path(data.dir, "barcodes.csv")
  mquad <- ReadMQuad(dir = data.dir, cb = cb.path)

  # returns a list with AD and DP matrices
  expect_type(mquad, "list")
  expect_named(mquad, c("AD_matrix", "DP_matrix"))

  # correct dimensions: 5 variants x 10 cells
  expect_equal(dim(mquad$AD_matrix), c(5L, 10L))
  expect_equal(dim(mquad$DP_matrix), c(5L, 10L))

  # matrices are sparse CsparseMatrix
  expect_true(inherits(mquad$AD_matrix, "CsparseMatrix"))
  expect_true(inherits(mquad$DP_matrix, "CsparseMatrix"))

  # no explicit zeros stored
  expect_equal(
    length(mquad$AD_matrix@x),
    sum(mquad$AD_matrix@x != 0)
  )
  expect_equal(
    length(mquad$DP_matrix@x),
    sum(mquad$DP_matrix@x != 0)
  )

  # row/col names are set correctly
  expect_equal(
    rownames(mquad$AD_matrix),
    c("16147T>C", "310T>C", "9728C>T",
      "12889G>A", "1227G>A")
  )
  expect_equal(
    colnames(mquad$AD_matrix)[1:3],
    c("AAACGAAAGAACCCGA-1", "AAACGAAAGTACCTCA-1",
      "AAACGAACAGAAAGAG-1")
  )
})

test_that("ReadMQuad errors on invalid input", {
  data.dir <- system.file(
    "extdata", "test_mquad", package = "Signac"
  )
  cb.path <- file.path(data.dir, "barcodes.csv")

  expect_error(
    ReadMQuad(dir = "/nonexistent/path", cb = cb.path),
    "MQuad output directory not found"
  )
  expect_error(
    ReadMQuad(dir = data.dir, cb = "/nonexistent/file.csv"),
    "Cell barcode file not found"
  )
})

test_that("IdentifyVariants is invariant to dropped explicit zeros", {
  d <- system.file("extdata", "test_mgatk", package = "Signac")
  mg <- ReadMGATK(dir = d, verbose = FALSE)
  a <- IdentifyVariants(
    mg$counts, refallele = mg$refallele, verbose = FALSE
  )
  b <- IdentifyVariants(
    Matrix::drop0(mg$counts), refallele = mg$refallele, verbose = FALSE
  )
  expect_equal(nrow(a), nrow(b))
  expect_equal(a$strand_correlation, b$strand_correlation)
  expect_equal(a$vmr, b$vmr)
  expect_equal(a$mean, b$mean)
})

test_that("IdentifyVariants stabilized variance is correct for the last variant", {
  # Truncate the genome so the last position (627, ref G) has high coverage and
  # non-zero 627G>A allele frequency in the last cell. Previously the
  # stabilization matrix was padded with an (nrow, ncol) entry of 1, which
  # zeroed (or negated) that matrix element and corrupted the last variant
  d <- system.file("extdata", "test_mgatk", package = "Signac")
  mg <- ReadMGATK(dir = d, verbose = FALSE)
  npos <- 627
  keep <- unlist(x = lapply(X = c("fwd", "rev"), FUN = function(s) {
    lapply(X = c("A", "C", "T", "G"), FUN = function(l) {
      paste(l, seq_len(length.out = npos), s, sep = "-")
    })
  }))
  counts <- mg$counts[keep, ]
  ref <- mg$refallele[seq_len(length.out = npos), ]
  res <- IdentifyVariants(
    object = counts, refallele = ref, low_coverage_threshold = 10,
    verbose = FALSE
  )
  cov <- as.matrix(Signac:::ComputeTotalCoverage(counts, verbose = FALSE))
  expect_gte(cov[npos, ncol(cov)], 10)

  # dense reference computation of the stabilized variance for every variant
  for (letter in c("A", "C", "G", "T")) {
    use <- ref$ref != letter & ref$ref != "N"
    alt <- as.matrix(
      counts[paste(letter, seq_len(npos), "fwd", sep = "-"), ] +
        counts[paste(letter, seq_len(npos), "rev", sep = "-"), ]
    )[use, , drop = FALSE]
    cv <- cov[use, , drop = FALSE]
    af <- alt / cv
    af[!is.finite(af)] <- 0
    bulk <- rowSums(alt) / rowSums(cv)
    bulk[!is.finite(bulk)] <- 0
    low <- cv < 10
    af[low] <- matrix(bulk, nrow = nrow(af), ncol = ncol(af))[low]
    expected.var <- apply(X = af, MARGIN = 1, FUN = var)
    vn <- paste0(ref$pos, ref$ref, ">", letter)[use]
    expect_equal(
      object = res[vn, "vmr"],
      expected = unname(expected.var / (bulk + 0.00000000001)),
      tolerance = 1e-6
    )
  }
  # the last A variant has signal in the last cell, so it must be non-trivial
  expect_gt(res["627G>A", "variance"], 0)
})

test_that("AlleleFreq works for a single cell", {
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir, verbose = FALSE)
  vars <- c("627G>A", "1888G>A", "1888G>C")
  multi <- AlleleFreq(object = mgatk$counts, variants = vars)
  single <- AlleleFreq(
    object = mgatk$counts[, 2, drop = FALSE], variants = vars
  )
  expect_equal(object = dim(single), expected = c(3L, 1L))
  expect_equal(object = rownames(x = single), expected = vars)
  expect_equal(
    object = colnames(x = single), expected = colnames(mgatk$counts)[2]
  )
  expect_equal(
    object = as.numeric(x = single[, 1]),
    expected = as.numeric(x = multi[, 2])
  )
})

# Build a Seurat object holding allele frequencies for the test mgatk data
MakeAlleleObject <- function() {
  data.dir <- system.file("extdata", "test_mgatk", package = "Signac")
  mgatk <- ReadMGATK(dir = data.dir, verbose = FALSE)
  var.df <- IdentifyVariants(
    object = mgatk$counts, refallele = mgatk$refallele, verbose = FALSE
  )
  vars <- var.df$variant[var.df$n_cells_conf_detected >= 2]
  af <- as(
    AlleleFreq(object = mgatk$counts, variants = vars), "CsparseMatrix"
  )
  obj <- SeuratObject::CreateSeuratObject(counts = af, assay = "alleles")
  obj <- SeuratObject::SetAssayData(
    object = obj, layer = "data", new.data = af
  )
  return(obj)
}

test_that("ClusterClonotypes handles a singleton clonotype", {
  skip_if_not_installed("lsa")
  obj <- MakeAlleleObject()
  Idents(object = obj) <- factor(
    x = c("a", rep("b", 5), rep("c", 5)), levels = c("a", "b", "c")
  )
  # clonotype "a" contains a single cell; previously
  # rowMeans(mat[, cells]) failed on the dropped vector
  hc <- ClusterClonotypes(object = obj)
  expect_named(object = hc, expected = c("cells", "features"))
  expect_s3_class(object = hc$cells, class = "hclust")
  expect_s3_class(object = hc$features, class = "hclust")
  expect_setequal(object = hc$cells$labels, expected = c("a", "b", "c"))
  expect_equal(object = length(x = hc$features$order), expected = nrow(obj))

  # the same result is obtained through group.by
  obj$clone <- as.character(x = Idents(object = obj))
  hc2 <- ClusterClonotypes(object = obj, group.by = "clone")
  expect_equal(object = hc2$cells$merge, expected = hc$cells$merge)

  # cells with no group (NA) are left out rather than forming an "NA" clonotype
  obj$clone[2] <- NA
  hc3 <- ClusterClonotypes(object = obj, group.by = "clone")
  expect_setequal(object = hc3$cells$labels, expected = c("a", "b", "c"))
  expect_false(anyNA(x = hc3$cells$labels))
})

test_that("FindClonotypes clusters cells and orders features", {
  skip_if_not_installed("lsa")
  skip_if_not_installed("Seurat")
  obj <- MakeAlleleObject()
  set.seed(1)
  obj <- suppressWarnings(FindClonotypes(
    object = obj, k = 3, resolution = 3
  ))
  expect_true("alleles_snn" %in% names(x = obj))
  expect_equal(object = length(x = Idents(object = obj)), expected = ncol(obj))
  expect_false(anyNA(x = Idents(object = obj)))
  expect_setequal(
    object = VariableFeatures(object = obj, assay = "alleles"),
    expected = rownames(x = obj)
  )
})
