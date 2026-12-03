library(GenomicRanges)
library(SeuratObject)
library(Matrix)

suppressWarnings(RNGversion(vstr = "3.5.3"))

# BinarizeCounts ---------------------------------------------------------------

test_that("BinarizeCounts works", {
  set.seed(1)
  mat <- matrix(data = rbinom(n = 25, size = 5, prob = 0.2), nrow = 5)
  bin_mat <- BinarizeCounts(object = mat)

  mat_sparse <- as(object = mat, Class = "CsparseMatrix")
  bin_mat_sparse <- BinarizeCounts(object = mat_sparse)

  expect_equal(object = as.vector(bin_mat[1, ]), expected = c(0, 1, 0, 1, 1))
  expect_equal(
    object = as.vector(bin_mat_sparse[1, ]), expected = c(0, 1, 0, 1, 1)
  )
})

test_that("BinarizeCounts.Assay binarizes counts", {
  m <- matrix(sample(0:5, 100, replace = TRUE), 10, 10)
  rownames(m) <- paste0("p", 1:10)
  colnames(m) <- paste0("c", 1:10)
  a <- SeuratObject::CreateAssayObject(counts = m)
  res <- BinarizeCounts(a, verbose = FALSE)
  expect_s4_class(res, "Assay")
  vals <- as.vector(GetAssayData(res, layer = "counts"))
  expect_setequal(unique(vals), c(0, 1))
  expect_equal(sum(vals == 1), sum(m > 0))
})

test_that("BinarizeCounts.StdAssay binarizes counts", {
  m <- matrix(sample(0:5, 100, replace = TRUE), 10, 10)
  rownames(m) <- paste0("p", 1:10)
  colnames(m) <- paste0("c", 1:10)
  m_sparse <- as(m, "CsparseMatrix")
  a <- SeuratObject::CreateAssay5Object(counts = m_sparse)
  res <- BinarizeCounts(a, verbose = FALSE)
  expect_s4_class(res, "Assay5")
  vals <- as.vector(GetAssayData(res, layer = "counts"))
  expect_setequal(unique(vals), c(0, 1))
  expect_equal(sum(vals == 1), sum(m > 0))
})

test_that("BinarizeCounts works on Seurat", {
  b <- BinarizeCounts(atac_small, verbose = FALSE)
  expect_s4_class(b, "Seurat")
  mat <- GetAssayData(b[["peaks"]], layer = "counts")
  expect_true(all(mat@x %in% c(0, 1)))
})

test_that("BinarizeCounts on dense matrix produces 0/1 values", {
  m <- matrix(sample(0:3, 100, replace = TRUE), 10, 10)
  res <- BinarizeCounts(m, verbose = FALSE)
  expect_true(all(res %in% c(0, 1)))
})

# DownsampleFeatures -----------------------------------------------------------

test_that("DownsampleFeatures works", {
  set.seed(1)
  atac_ds <- DownsampleFeatures(object = atac_small, n = 5, verbose = FALSE)
  expect_equal(
    object = SeuratObject::VariableFeatures(object = atac_ds),
    expected = c(
      "chr1:898350-899223",
      "chr1:955190-956101",
      "chr1:1059203-1060060",
      "chr1:1250624-1251529",
      "chr1:860139-860923"
    )
  )
})

test_that("DownsampleFeatures sets variable features for the requested assay", {
  set.seed(1)
  obj <- atac_small
  obj[["peaks2"]] <- obj[["peaks"]]
  vf.default <- VariableFeatures(object = obj[["peaks"]])
  res <- DownsampleFeatures(
    object = obj, assay = "peaks2", n = 10, verbose = FALSE
  )
  vf.peaks2 <- VariableFeatures(object = res[["peaks2"]])
  expect_length(object = vf.peaks2, n = 10)
  expect_true(all(vf.peaks2 %in% rownames(x = obj[["peaks2"]])))
  # the default assay is left unchanged
  expect_identical(
    object = VariableFeatures(object = res[["peaks"]]), expected = vf.default
  )
})


# FindTopFeatures --------------------------------------------------------------

test_that("FindTopFeatures works", {
  VariableFeatures(atac_small) <- NULL
  atac_small <- FindTopFeatures(object = atac_small)
  expect_equal(
    object = head(SeuratObject::VariableFeatures(object = atac_small)),
    expected = c(
      "chr1:1115790-1116694",
      "chr1:1307720-1308738",
      "chr1:778263-779184",
      "chr1:1231645-1232553",
      "chr1:1012999-1013896",
      "chr1:1068591-1069593"
    )
  )
})

test_that("FindTopFeatures returns the most accessible features first", {
  obj <- atac_small
  VariableFeatures(obj) <- NULL
  obj <- FindTopFeatures(object = obj, min.cutoff = "q50", verbose = FALSE)
  counts <- Matrix::rowSums(
    x = LayerData(object = obj[["peaks"]], layer = "counts")
  )
  vf <- VariableFeatures(object = obj)
  # ordered by decreasing total count
  expect_false(is.unsorted(x = rev(x = counts[vf])))
  # and drawn from the upper half of the count distribution, not the lower
  expect_gt(median(x = counts[vf]), median(x = counts))
})

test_that("FindTopFeatures sums counts over layers", {
  obj <- atac_small[["peaks"]]
  counts <- LayerData(object = obj, layer = "counts")
  split.obj <- CreateAssay5Object(
    counts = list(counts.1 = counts[, 1:50], counts.2 = counts[, 51:100])
  )
  split.obj <- FindTopFeatures(object = split.obj, verbose = FALSE)
  meta <- split.obj[[]]
  # the summary is stored under every layer, and is the same for each
  expect_true("vf_topfeatures_counts.1_count" %in% colnames(x = meta))
  expect_true("vf_topfeatures_counts.2_count" %in% colnames(x = meta))
  expect_equal(
    object = meta$vf_topfeatures_counts.1_count,
    expected = meta$vf_topfeatures_counts.2_count
  )
  # counts are summed over the layers, not taken from one of them
  expect_equal(
    object = meta$vf_topfeatures_counts.1_count,
    expected = unname(obj = Matrix::rowSums(x = counts))
  )
})

test_that("FindTopFeatures.default works", {
  m <- as(matrix(rpois(100, lambda = 2), 10, 10), "CsparseMatrix")
  rownames(m) <- paste0("p", 1:10)
  res <- FindTopFeatures(m, verbose = FALSE)
  expect_s3_class(res, "data.frame")
  expect_true("count" %in% colnames(res))
})

test_that("FindTopFeatures.StdAssay populates VariableFeatures", {
  obj <- atac_small[["peaks"]]
  VariableFeatures(obj) <- NULL
  res <- FindTopFeatures(obj, verbose = FALSE)
  expect_s4_class(res, "Assay5")
  expect_gt(length(VariableFeatures(res)), 0)
  expect_true(all(VariableFeatures(res) %in% rownames(obj)))
})

test_that("FindTopFeatures Seurat with min.cutoff = q0 retains all features", {
  obj <- atac_small
  VariableFeatures(obj) <- NULL
  res <- FindTopFeatures(obj, min.cutoff = "q0", verbose = FALSE)
  # q0 means features above 0th percentile — all features
  expect_equal(length(VariableFeatures(res)), nrow(obj[["peaks"]]))
})

test_that("FindTopFeatures Seurat with min.cutoff = q50 retains ~half", {
  obj <- atac_small
  VariableFeatures(obj) <- NULL
  res <- FindTopFeatures(obj, min.cutoff = "q50", verbose = FALSE)
  # q50 means features above 50th percentile — roughly half
  vf <- length(VariableFeatures(res))
  expect_gt(vf, 0)
  expect_lt(vf, nrow(obj[["peaks"]]))
})

test_that("FindTopFeatures with numeric min.cutoff filters by count", {
  obj <- atac_small
  VariableFeatures(obj) <- NULL
  res <- FindTopFeatures(obj, min.cutoff = 5, verbose = FALSE)
  feature_meta <- res[["peaks"]][[]]
  count_col <- grep("count$", colnames(feature_meta), value = TRUE)[1]
  var_col <- grep("variable$", colnames(feature_meta), value = TRUE)[1]
  is_var <- feature_meta[[var_col]]
  # all variable features have count > 5; all non-variable have count <= 5
  expect_true(all(feature_meta[[count_col]][is_var] > 5))
  expect_true(all(feature_meta[[count_col]][!is_var] <= 5))
})

test_that("FindTopFeatures with NULL min.cutoff sets all features as variable", {
  obj <- atac_small
  VariableFeatures(obj) <- NULL
  res <- FindTopFeatures(obj, min.cutoff = NULL, verbose = FALSE)
  expect_equal(length(VariableFeatures(res)), nrow(obj[["peaks"]]))
})

test_that("FindTopFeatures StdAssay with numeric min.cutoff = 0 filters out zero-count", {
  obj <- atac_small[["peaks"]]
  res <- FindTopFeatures(obj, min.cutoff = 0, verbose = FALSE)
  feature_meta <- res[[]]
  count_col <- grep("count$", colnames(feature_meta), value = TRUE)[1]
  var_col <- grep("variable$", colnames(feature_meta), value = TRUE)[1]
  is_var <- feature_meta[[var_col]]
  expect_true(all(feature_meta[[count_col]][is_var] > 0))
})

# FRiP -------------------------------------------------------------------------

test_that("FRiP works", {
  # use a total that is genuinely larger than the in-peak counts; with
  # total.fragments = "nCount_peaks" the fraction is trivially 1 for every cell
  obj <- atac_small
  obj$total <- obj$nCount_peaks * 2
  obj <- FRiP(object = obj, assay = "peaks", total.fragments = "total")
  # FRiP is the in-peak count over the supplied total
  expect_equal(
    object = as.vector(x = obj$FRiP),
    expected = as.vector(x = obj$nCount_peaks / obj$total)
  )
  # with total = 2 * in-peak counts every (non-empty) cell is exactly 0.5
  frip <- obj$FRiP[!is.nan(x = obj$FRiP)]
  expect_true(all(abs(frip - 0.5) < 1e-8))
})

test_that("FRiP with custom col.name", {
  res <- FRiP(
    object = atac_small, assay = "peaks",
    total.fragments = "nCount_peaks", col.name = "myFRiP"
  )
  expect_true("myFRiP" %in% colnames(res[[]]))
})

test_that("FRiP errors when the total.fragments column is missing", {
  expect_error(
    FRiP(
      object = atac_small, assay = "peaks", total.fragments = "nonexistent",
      verbose = FALSE
    ),
    regexp = "not found in the object metadata"
  )
})

test_that("FRiP uses every counts layer of a split assay", {
  obj <- atac_small
  obj$total <- obj$nCount_peaks * 2
  expected <- FRiP(
    object = obj, assay = "peaks", total.fragments = "total", verbose = FALSE
  )$FRiP
  obj[["peaks"]] <- split(
    x = obj[["peaks"]], f = rep(x = c("a", "b"), times = ncol(x = obj) / 2)
  )
  expect_length(object = Layers(object = obj[["peaks"]], search = "counts"), n = 2)
  res <- FRiP(
    object = obj, assay = "peaks", total.fragments = "total", verbose = FALSE
  )
  # identical to the unsplit result: counts from both layers are used and
  # matched to cells by name (the layers are not in metadata cell order)
  expect_equal(object = res$FRiP, expected = expected)
  frip <- res$FRiP[!is.nan(x = res$FRiP)]
  expect_true(all(abs(frip - 0.5) < 1e-8))
})

# PearsonResidualVar -----------------------------------------------------------

test_that("PearsonResidualVar calculates variance correctly", {
  set.seed(42)
  mat <- Matrix::rsparsematrix(nrow = 50, ncol = 30, density = 0.2)
  result <- PearsonResidualVar(mat, theta = 100, verbose = FALSE)
  expect_true(is.data.frame(result))
  expect_true("ResidualVariance" %in% colnames(result))
  expect_true("mean" %in% colnames(result))
  expect_true("count" %in% colnames(result))
  expect_true("rank" %in% colnames(result))
})

test_that("PearsonResidualVar batch processing accumulates correctly", {
  set.seed(123)
  mat <- Matrix::rsparsematrix(nrow = 20, ncol = 50, density = 0.15)
  result_batch5 <- PearsonResidualVar(mat, ncell.batch = 5, verbose = FALSE)
  result_batch25 <- PearsonResidualVar(mat, ncell.batch = 25, verbose = FALSE)
  result_batch50 <- PearsonResidualVar(mat, ncell.batch = 50, verbose = FALSE)
  expect_equal(result_batch5$ResidualVariance,
    result_batch25$ResidualVariance, tolerance = 1e-10
  )
  expect_equal(result_batch25$ResidualVariance,
    result_batch50$ResidualVariance, tolerance = 1e-10
  )
})

test_that("PearsonResidualVar handles edge cases", {
  mat <- Matrix::Matrix(0, nrow = 5, ncol = 10, sparse = TRUE)
  mat[1, c(1, 3, 5)] <- c(2, 4, 6)
  mat[3, c(2, 4)] <- c(1, 3)
  result <- PearsonResidualVar(mat, verbose = FALSE)
  expect_equal(nrow(result), 5)
  expect_equal(nrow(result[result$mean > 0, ]), 2)
  expect_equal(result$mean[1], 1.2, tolerance = 1e-10)
  expect_equal(result$mean[3], 0.4, tolerance = 1e-10)
})

test_that("PearsonResidualVar matches analytic Pearson residuals with depth", {
  # dense reference implementation of Lause et al. (2021), as in scanpy
  # highly_variable_genes(flavor = "pearson_residuals")
  lause_var <- function(x, theta) {
    x <- as.matrix(x = x)
    x <- x[, colSums(x = x) > 0, drop = FALSE]
    mu <- outer(X = rowSums(x = x), Y = colSums(x = x)) / sum(x)
    clip <- sqrt(x = ncol(x = x))
    r <- pmin(pmax((x - mu) / sqrt(mu + mu^2 / theta), -clip), clip)
    v <- rowMeans(x = r^2) - rowMeans(x = r)^2
    v[rowSums(x = x) == 0] <- 0
    v
  }
  set.seed(7)
  depth <- round(rlnorm(n = 60, meanlog = log(200), sdlog = 0.8))
  p <- rgamma(n = 40, shape = 0.5)
  p <- p / sum(p)
  m <- matrix(
    data = rnbinom(n = 40 * 60, size = 10, mu = outer(X = p, Y = depth)),
    nrow = 40
  )
  m[, 5] <- 0 # a cell with no counts
  m[3, ] <- 0 # a feature with no counts
  m <- as(m, "CsparseMatrix")
  rownames(m) <- paste0("f", 1:40)
  for (theta in c(10, 100)) {
    res <- PearsonResidualVar(
      object = m, theta = theta, min.counts = 0, ncell.batch = 7,
      verbose = FALSE
    )
    expect_equal(
      res$ResidualVariance, unname(lause_var(x = m, theta = theta)),
      tolerance = 1e-10
    )
  }
})

test_that("PearsonResidualVar is not driven by sequencing depth", {
  # null data with no biological variability but variable depth: residual
  # variance should not follow the feature mean
  set.seed(11)
  depth <- round(rlnorm(n = 300, meanlog = log(2000), sdlog = 0.8))
  p <- rgamma(n = 200, shape = 0.5)
  p <- p / sum(p)
  m <- matrix(
    data = rnbinom(n = 200 * 300, size = 10, mu = outer(X = p, Y = depth)),
    nrow = 200
  )
  # 20 features 3x higher in half the cells
  m[1:20, 151:300] <- rnbinom(
    n = 20 * 150, size = 10, mu = outer(X = p[1:20], Y = depth[151:300]) * 3
  )
  m <- as(m, "CsparseMatrix")
  rownames(m) <- paste0("f", 1:200)
  res <- PearsonResidualVar(
    object = m, theta = 10, min.counts = 0, verbose = FALSE
  )
  null <- 21:200
  expect_lt(
    abs(cor(log(res$mean[null]), res$ResidualVariance[null], method = "s")),
    0.5
  )
  top <- order(res$ResidualVariance, decreasing = TRUE)[1:20]
  expect_gte(sum(top %in% 1:20), 15)
})

test_that("PearsonResidualVar.default returns variance per feature", {
  set.seed(1)
  m <- as(matrix(rpois(1000, lambda = 5), 100, 10), "CsparseMatrix")
  rownames(m) <- paste0("p", 1:100)
  colnames(m) <- paste0("c", 1:10)
  res <- suppressWarnings(PearsonResidualVar(
    object = m, nfeatures = 50, min.counts = 1, verbose = FALSE
  ))
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), nrow(m))
  expect_true(all(c("mean", "ResidualVariance", "count", "rank") %in%
    colnames(res)))
  expect_true(all(res$ResidualVariance >= 0))
})

test_that("PearsonResidualVar.Seurat stores ranks in feature metadata", {
  set.seed(1)
  res <- PearsonResidualVar(atac_small, min.counts = 1, verbose = FALSE)
  expect_s4_class(res, "Seurat")
  feature_meta <- res[["peaks"]][[]]
  prv_cols <- grep("pearson", colnames(feature_meta), value = TRUE)
  expect_true(length(prv_cols) >= 4)
  expect_true(any(grepl("ResidualVariance", prv_cols)))
  expect_true(any(grepl("rank$", prv_cols)))
})

test_that("PearsonResidualVar.StdAssay stores ranks", {
  set.seed(1)
  res <- PearsonResidualVar(
    atac_small[["peaks"]], min.counts = 1, verbose = FALSE
  )
  expect_s4_class(res, "Assay5")
  feature_meta <- res[[]]
  expect_true(any(grepl("ResidualVariance", colnames(feature_meta))))
})

# RunTFIDF ---------------------------------------------------------------------

test_that("RunTFIDF works on matrix with each method", {
  set.seed(42)
  m <- matrix(sample(0:5, 100, replace = TRUE), 10, 10)
  rownames(m) <- paste0("p", 1:10)
  colnames(m) <- paste0("c", 1:10)
  m_sparse <- as(m, "CsparseMatrix")
  results <- lapply(X = 1:4, FUN = function(meth) {
    as.matrix(RunTFIDF(object = m_sparse, method = meth, verbose = FALSE))
  })
  # the four methods produce four distinct normalizations of the same shape
  for (res in results) expect_equal(dim(res), dim(m_sparse))
  expect_equal(length(unique(lapply(X = results, FUN = round, 6))), 4L)
  # method 1 (default) must equal the documented log(TF * IDF) transform
  tf <- t(x = t(x = m) / colSums(x = m))
  idf <- ncol(x = m) / rowSums(x = m)
  expect_equal(results[[1]], log1p(x = tf * idf * 1e4), tolerance = 1e-6)
})

test_that("RunTFIDF accepts a precomputed IDF vector", {
  m <- matrix(sample(1:5, 100, replace = TRUE), 10, 10)
  rownames(m) <- paste0("p", 1:10)
  colnames(m) <- paste0("c", 1:10)
  m_sparse <- as(m, "CsparseMatrix")
  idf <- rep(2, 10)
  res <- RunTFIDF(object = m_sparse, idf = idf, verbose = FALSE)
  expect_equal(dim(res), dim(m_sparse))
})

test_that("RunTFIDF errors on bad IDF vector", {
  m <- matrix(sample(1:5, 100, replace = TRUE), 10, 10)
  m_sparse <- as(m, "CsparseMatrix")
  expect_error(
    RunTFIDF(m_sparse, idf = "wrong", verbose = FALSE), regexp = "numeric"
  )
  expect_error(
    RunTFIDF(m_sparse, idf = rep(0, 10), verbose = FALSE),
    regexp = "cannot all be zero"
  )
  expect_error(
    RunTFIDF(m_sparse, idf = c(-1, rep(1, 9)), verbose = FALSE),
    regexp = "non-negative"
  )
  expect_error(
    RunTFIDF(m_sparse, idf = c(NA, rep(1, 9)), verbose = FALSE),
    regexp = "finite"
  )
  expect_error(
    RunTFIDF(m_sparse, idf = c(1, 2), verbose = FALSE), regexp = "Length"
  )
})

test_that("RunTFIDF Seurat populates data layer with normalized values", {
  res <- RunTFIDF(atac_small, verbose = FALSE)
  expect_s4_class(res, "Seurat")
  d <- GetAssayData(res[["peaks"]], layer = "data")
  expect_equal(dim(d), dim(GetAssayData(atac_small[["peaks"]], layer = "counts")))
  # method 1 produces strictly positive log-scale values where counts > 0
  expect_true(all(d@x > 0))
})

test_that("RunTFIDF gives the same result for dense and sparse input", {
  m_sparse <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  m_dense <- as.matrix(x = m_sparse)
  for (method in 1:4) {
    sparse.res <- suppressWarnings(
      RunTFIDF(object = m_sparse, method = method, verbose = FALSE)
    )
    dense.res <- suppressWarnings(
      RunTFIDF(object = m_dense, method = method, verbose = FALSE)
    )
    expect_equal(
      object = as.matrix(x = dense.res),
      expected = as.matrix(x = sparse.res)
    )
    # zero-count features and cells must not produce Inf or NaN
    expect_false(anyNA(x = as.matrix(x = dense.res)))
  }
})

test_that("RunTFIDF handles features and cells with no counts", {
  m <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  m[1, ] <- 0
  m[, 1] <- 0
  res <- suppressWarnings(RunTFIDF(object = m, verbose = FALSE))
  expect_false(anyNA(x = as.matrix(x = res)))
  expect_true(all(as.matrix(x = res)[1, ] == 0))
  expect_true(all(as.matrix(x = res)[, 1] == 0))
})

test_that("RunTFIDF method 3 produces different values than method 1", {
  res1 <- RunTFIDF(atac_small, method = 1, verbose = FALSE)
  res3 <- RunTFIDF(atac_small, method = 3, verbose = FALSE)
  d1 <- GetAssayData(res1[["peaks"]], layer = "data")
  d3 <- GetAssayData(res3[["peaks"]], layer = "data")
  expect_equal(dim(d1), dim(d3))
  expect_false(isTRUE(all.equal(as.vector(d1), as.vector(d3))))
})

test_that("RunTFIDF.StdAssay produces normalized assay", {
  res <- RunTFIDF(atac_small[["peaks"]], verbose = FALSE)
  expect_s4_class(res, "Assay5")
  d <- GetAssayData(res, layer = "data")
  expect_equal(dim(d), dim(GetAssayData(atac_small[["peaks"]], layer = "counts")))
  expect_true(all(d@x > 0))
})

test_that("RunTFIDF default with empty cells warning", {
  m <- matrix(0, 5, 5)
  rownames(m) <- paste0("p", 1:5)
  colnames(m) <- paste0("c", 1:5)
  m_sparse <- as(m, "CsparseMatrix")
  expect_warning(
    RunTFIDF(m_sparse, verbose = FALSE), regexp = "0 total"
  )
})

test_that("RunTFIDF on split layers matches the joined layer", {
  objs <- SplitLayerObjects()
  for (method in 1:4) {
    split.res <- suppressWarnings(RunTFIDF(
      object = objs$split, method = method, verbose = FALSE
    ))
    joined.res <- suppressWarnings(RunTFIDF(
      object = objs$joined, method = method, verbose = FALSE
    ))
    expect_setequal(
      object = Layers(object = split.res[["peaks"]], search = "data"),
      expected = c("data.1", "data.2")
    )
    expect_equal(
      object = Signac:::GetLayerData(
        object = split.res[["peaks"]], layer = "data"
      ),
      expected = LayerData(object = joined.res[["peaks"]], layer = "data"),
      info = paste("method", method)
    )
  }
})

test_that("RunTFIDF global IDF handles interleaved and uneven split layers", {
  objs <- SplitLayerObjects()
  joined <- objs$joined
  split.peaks <- SplitAssayInterleaved(assay = joined[["peaks"]])
  res <- suppressWarnings(RunTFIDF(object = split.peaks, verbose = FALSE))
  expected <- suppressWarnings(RunTFIDF(
    object = joined[["peaks"]], verbose = FALSE
  ))
  expect_equal(
    object = Signac:::GetLayerData(object = res, layer = "data"),
    expected = LayerData(object = expected, layer = "data")
  )
  # a feature missing from one layer has no counts in its cells, as after
  # JoinLayers()
  obj <- atac_small
  suppressWarnings(
    expr = obj[["RNA"]] <- as(object = obj[["RNA"]], Class = "Assay5")
  )
  genes <- rownames(x = obj[["RNA"]])
  a <- subset(
    x = obj[["RNA"]], cells = colnames(x = obj)[1:30],
    features = genes[-(1:20)]
  )
  b <- subset(
    x = obj[["RNA"]], cells = colnames(x = obj)[31:100],
    features = genes[-(21:40)]
  )
  merged <- suppressWarnings(merge(x = a, y = b))
  res <- suppressWarnings(RunTFIDF(object = merged, verbose = FALSE))
  joined.rna <- SeuratObject::JoinLayers(object = merged)
  expected <- suppressWarnings(RunTFIDF(object = joined.rna, verbose = FALSE))
  features <- rownames(x = joined.rna)
  expect_equal(
    object = Signac:::GetLayerData(
      object = res, layer = "data", features = features
    ),
    expected = LayerData(object = expected, layer = "data")[features, ]
  )
})

test_that("RunTFIDF uses a supplied IDF for every split layer", {
  objs <- SplitLayerObjects()
  idf <- rep(x = 2, times = nrow(x = objs$split[["peaks"]]))
  res <- RunTFIDF(object = objs$split, idf = idf, verbose = FALSE)
  expected <- RunTFIDF(object = objs$joined, idf = idf, verbose = FALSE)
  expect_equal(
    object = Signac:::GetLayerData(object = res[["peaks"]], layer = "data"),
    expected = LayerData(object = expected[["peaks"]], layer = "data")
  )
})

test_that("RunTFIDF computes a global IDF from BPCells split layers", {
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
  res <- suppressWarnings(RunTFIDF(object = assay, verbose = FALSE))
  expected <- suppressWarnings(RunTFIDF(
    object = objs$joined[["peaks"]], verbose = FALSE
  ))
  expect_equal(
    object = as(
      object = Signac:::GetLayerData(object = res, layer = "data"),
      Class = "dgCMatrix"
    ),
    expected = LayerData(object = expected, layer = "data"),
    # BPCells computes in single precision
    tolerance = 1e-6
  )
})

# FitMeanVar -------------------------------------------------------------------

test_that("FitMeanVar fits successfully on a larger sparse matrix", {
  set.seed(1)
  mat <- as(matrix(rpois(10000, lambda = 3), 1000, 10), "CsparseMatrix")
  rownames(mat) <- paste0("p", 1:1000)
  res <- suppressWarnings(FitMeanVar(object = mat, verbose = FALSE))
  expect_s3_class(res, "data.frame")
})

test_that("FitMeanVar.data.frame validates input", {
  expect_error(
    FitMeanVar(object = data.frame(x = 1:10), verbose = FALSE),
    regexp = "Mean and variance"
  )
})

# RegionStats ------------------------------------------------------------------

test_that("RegionStats keeps stats aligned when a region is on an absent seqlevel", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("BSgenome")

  # tiny on-disk genome: chr1/chr2/chr3 (chrUn is deliberately NOT present)
  genome_seqs <- Biostrings::DNAStringSet(c(
    chr1 = paste(rep("A", 100), collapse = ""),       # GC% = 0
    chr2 = paste(rep("C", 100), collapse = ""),       # GC% = 100
    chr3 = paste(rep(c("G", "A"), 50), collapse = "") # GC% = 50
  ))
  fa <- tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(genome_seqs, filepath = fa)
  Rsamtools::indexFa(fa)
  on.exit(unlink(c(fa, paste0(fa, ".fai"))), add = TRUE)
  genome <- Rsamtools::FaFile(fa)

  # the absent-contig region (chrUn) sits *before* kept regions, so a positional
  # reorder would silently misalign the per-region stats
  gr <- GRanges(c("chr1", "chrUn", "chr2", "chr3"), IRanges(1, 100))
  GenomeInfoDb::seqlevels(gr) <- c("chr1", "chr2", "chr3", "chrUn")

  res <- suppressWarnings(RegionStats(object = gr, genome = genome))

  # rows must come back in the original region order
  expect_equal(rownames(res), as.character(1:4))
  # GC.percent must stay matched to the correct region (NA for the absent one)
  expect_equal(unname(res[, "GC.percent"]), c(0, NA, 100, 50))
  # the absent-seqlevel region is the only NA row
  expect_equal(which(is.na(res[, "GC.percent"])), 2L)
})

# ATACqc -----------------------------------------------------------------------

test_that("ATACqc errors when fragtk not installed", {
  if (nchar(Sys.which("fragtk")) == 0) {
    expect_error(
      ATACqc(
        object = "fake.tsv.gz",
        annotations = GRanges("chr1", IRanges(1, 10)),
        verbose = FALSE
      ),
      regexp = "fragtk"
    )
  } else {
    skip("fragtk present, skipping not-installed test")
  }
})

test_that("ATACqc does not overwrite existing metadata columns", {
  if (nchar(Sys.which("fragtk")) == 0) {
    skip("fragtk not installed")
  }
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath,
    cells = colnames(x = atac_small),
    tolerance = 0.5,
    verbose = FALSE
  )
  obj <- atac_small
  Fragments(obj[["peaks"]]) <- frags
  # pre-existing column that ATACqc also computes, as would be left behind by
  # an earlier ATACqc run
  obj$TSS_enrichment <- 0.5

  res <- expect_warning(
    object = ATACqc(object = obj, assay = "peaks", verbose = FALSE),
    regexp = "TSS_enrichment"
  )
  # existing column is preserved, not overwritten
  expect_true(all(res$TSS_enrichment == 0.5))
  # the newly computed value is stored under the suffixed name
  expect_true("TSS_enrichment.atacqc" %in% colnames(res[[]]))

  # suffix = NULL restores overwriting behavior
  res2 <- suppressWarnings(
    ATACqc(object = obj, assay = "peaks", suffix = NULL, verbose = FALSE)
  )
  expect_false("TSS_enrichment.atacqc" %in% colnames(res2[[]]))
  expect_true("TSS_enrichment" %in% colnames(res2[[]]))
  expect_false(all(res2$TSS_enrichment == 0.5))
})

test_that("ATACqc computes QC only for the requested cells", {
  if (nchar(Sys.which("fragtk")) == 0) {
    skip("fragtk not installed")
  }
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  annotations <- Annotation(object = atac_small)
  all.qc <- ATACqc(object = fpath, annotations = annotations, verbose = FALSE)
  barcodes <- head(x = rownames(x = all.qc), n = 10)
  sub.qc <- ATACqc(
    object = fpath, annotations = annotations, cells = barcodes,
    verbose = FALSE
  )
  expect_setequal(object = rownames(x = sub.qc), expected = barcodes)
  expect_equal(object = sub.qc[barcodes, ], expected = all.qc[barcodes, ])

  # a fragment object restricts fragtk to its own cells
  outdir <- tempfile(pattern = "atacqc")
  dir.create(path = outdir)
  withr::defer(unlink(x = outdir, recursive = TRUE))
  cells <- head(x = colnames(x = atac_small), n = 20)
  frags <- CreateFragmentObject(
    path = fpath, cells = cells, tolerance = 0.5, verbose = FALSE
  )
  frag.qc <- ATACqc(
    object = frags, annotations = annotations, outdir = outdir,
    cleanup = FALSE, verbose = FALSE
  )
  fragtk.out <- read.table(
    file = list.files(
      path = outdir, pattern = "signac_fragtk_qc", full.names = TRUE
    ),
    header = TRUE, row.names = 1, sep = "\t"
  )
  expect_true(all(rownames(x = fragtk.out) %in% cells))
  expect_true(all(rownames(x = frag.qc) %in% cells))
  expect_equal(
    object = frag.qc,
    expected = all.qc[rownames(x = frag.qc), ],
    ignore_attr = TRUE
  )
})

test_that("RunSVD with pca = TRUE removes zero-variance features", {
  set.seed(1)
  m <- matrix(data = rnorm(n = 40 * 30), nrow = 40)
  rownames(x = m) <- paste0("f", 1:40)
  colnames(x = m) <- paste0("c", 1:30)
  m.const <- m
  m.const[1, ] <- 0
  m.const[2, ] <- 3.7
  for (input in list(m.const, as(object = m.const, Class = "CsparseMatrix"))) {
    res <- expect_warning(
      object = RunSVD(object = input, n = 5, pca = TRUE, verbose = FALSE),
      regexp = "2 features with zero variance"
    )
    expect_false(anyNA(x = Embeddings(object = res)))
    expect_equal(
      object = rownames(x = Loadings(object = res)),
      expected = rownames(x = m)[-(1:2)]
    )
    expected <- RunSVD(
      object = m.const[-(1:2), ], n = 5, pca = TRUE, verbose = FALSE
    )
    expect_equal(
      object = abs(x = Embeddings(object = res)),
      expected = abs(x = Embeddings(object = expected)),
      tolerance = 1e-6
    )
  }
  expect_error(
    object = RunSVD(
      object = m.const[1:2, ], n = 1, pca = TRUE, verbose = FALSE
    ),
    regexp = "None of the requested features have any variance"
  )
})

test_that("FeatureMatrix works", {
  computed_fmat <- readRDS("../testdata/featurematrix.rds")
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(
    path = fpath,
    cells = colnames(x = atac_small),
    tolerance = 0.5,
    verbose = FALSE
  )
  fm <- FeatureMatrix(
    object = fragments,
    features = granges(atac_small),
    fragtk = FALSE,
    verbose = FALSE
  )
  expect_identical(object = fm, expected = computed_fmat)
})

test_that("FitMeanVar does not select features below min.cutoff", {
  set.seed(42)
  cm <- as(matrix(rpois(400 * 80, 1.2), nrow = 400), "CsparseMatrix")
  rownames(cm) <- paste0("p", 1:400)
  colnames(cm) <- paste0("c", 1:80)

  # a threshold no feature can reach: nothing is eligible
  expect_error(
    suppressWarnings(FitMeanVar(
      cm, min.cutoff = 1e6, nfeatures = 400, bins = 20,
      sample_per_bin = 50, verbose = FALSE
    )),
    regexp = "No features remain after filtering by min.cutoff"
  )

  # a reachable threshold: only eligible features are marked variable
  thresh <- quantile(Matrix::rowSums(cm), 0.9)
  res <- suppressWarnings(FitMeanVar(
    cm, min.cutoff = thresh, nfeatures = 400, bins = 20,
    sample_per_bin = 50, verbose = FALSE
  ))
  expect_gt(sum(res$variable), 0)
  expect_equal(sum(res$variable & res$total.counts < thresh), 0)
  expect_equal(sum(res$variable), sum(res$total.counts >= thresh))
})

test_that("PearsonResidualVar honors min.counts", {
  set.seed(7)
  m <- as(matrix(rpois(100 * 40, 5), nrow = 100), "CsparseMatrix")
  rownames(m) <- paste0("p", 1:100)
  colnames(m) <- paste0("c", 1:40)
  counts <- Matrix::rowSums(m)
  thresh <- quantile(counts, 0.5)

  res <- PearsonResidualVar(
    object = m, min.counts = thresh, verbose = FALSE
  )
  # features below the threshold are not eligible for selection
  expect_true(all(is.na(res$rank[res$count < thresh])))
  expect_false(any(is.na(res$rank[res$count >= thresh])))

  # a permissive threshold leaves every feature eligible
  res.all <- PearsonResidualVar(object = m, min.counts = 1, verbose = FALSE)
  expect_false(anyNA(res.all$rank))
})

test_that("FindTopFeatures handles layers with different features", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  # the two layers share only a subset of their features
  obj <- CreateAssay5Object(counts = list(
    counts.1 = counts[1:80, 1:50],
    counts.2 = counts[21:100, 51:100]
  ))
  res <- FindTopFeatures(object = obj, verbose = FALSE)
  meta <- res[[]]
  count.col <- grep("counts.1_count$", colnames(x = meta), value = TRUE)
  expect_equal(nrow(x = meta), 100)
  expect_false(anyNA(x = meta[[count.col]]))
  # counts are summed over both layers, treating an absent feature as zero
  expected <- Matrix::rowSums(x = counts[, 1:50])
  expected[81:100] <- 0
  expected <- expected + c(rep(0, 20), Matrix::rowSums(x = counts[21:100, 51:100]))
  expect_equal(
    object = unname(obj = meta[[count.col]]),
    expected = unname(obj = expected[rownames(x = meta)])
  )
})

test_that("Re-running a variable feature method makes it the current one", {
  obj <- FindTopFeatures(
    object = atac_small, min.cutoff = "q50", verbose = FALSE
  )
  obj <- suppressWarnings(
    FitMeanVar(object = obj, nfeatures = 30, verbose = FALSE)
  )
  expect_length(object = VariableFeatures(object = obj), n = 30)

  ftf <- FindTopFeatures(object = obj, min.cutoff = "q90", verbose = FALSE)
  expected <- VariableFeatures(
    object = FindTopFeatures(
      object = atac_small, min.cutoff = "q90", verbose = FALSE
    )
  )
  expect_setequal(object = VariableFeatures(object = ftf), expected = expected)
  cols <- colnames(x = ftf[["peaks"]][[]])
  expect_equal(sum(cols == "vf_topfeatures_counts_rank"), 1)
  expect_identical(
    object = tail(x = cols, n = 4),
    expected = paste0(
      "vf_topfeatures_counts_", c("count", "percentile", "rank", "variable")
    )
  )

  prv <- PearsonResidualVar(
    object = obj, nfeatures = 25, min.counts = 1, verbose = FALSE
  )
  expect_length(object = VariableFeatures(object = prv), n = 25)
  prv <- FindTopFeatures(object = prv, min.cutoff = "q90", verbose = FALSE)
  expect_setequal(object = VariableFeatures(object = prv), expected = expected)

  # re-running FitMeanVar moves its columns to the end
  fmv <- suppressWarnings(
    FitMeanVar(object = ftf, nfeatures = 20, verbose = FALSE)
  )
  expect_length(object = VariableFeatures(object = fmv), n = 20)
  cols <- colnames(x = fmv[["peaks"]][[]])
  expect_equal(sum(cols == "vf_dsLoess_counts_rank"), 1)
  expect_true(
    max(grep(pattern = "^vf_topfeatures_", x = cols)) <
      min(grep(pattern = "^vf_dsLoess_", x = cols))
  )
})

test_that("RegionStats replaces existing columns when re-run", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("Rsamtools")
  skip_if_not_installed("BSgenome")

  genome_seqs <- Biostrings::DNAStringSet(c(
    chr1 = paste(rep("A", 100), collapse = ""),
    chr2 = paste(rep("C", 100), collapse = "")
  ))
  fa <- tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(genome_seqs, filepath = fa)
  Rsamtools::indexFa(fa)
  on.exit(unlink(c(fa, paste0(fa, ".fai"))), add = TRUE)
  genome <- Rsamtools::FaFile(fa)

  counts <- as(matrix(data = 1:6, nrow = 2), "CsparseMatrix")
  rownames(counts) <- c("chr1:1-50", "chr2:1-50")
  colnames(counts) <- paste0("c", 1:3)
  assay <- suppressWarnings(CreateGRangesAssay(counts = counts))
  assay <- suppressWarnings(RegionStats(object = assay, genome = genome))
  expect_equal(object = unname(obj = assay[["GC.percent"]][, 1]), c(0, 100))

  assay[["GC.percent"]] <- c(-1, -1)
  assay <- suppressWarnings(RegionStats(object = assay, genome = genome))
  meta <- assay[[]]
  expect_equal(sum(colnames(x = meta) == "GC.percent"), 1)
  expect_equal(object = unname(obj = meta$GC.percent), expected = c(0, 100))
})

# Regression tests -------------------------------------------------------------

test_that("BinarizeCounts keeps explicitly stored zeros as zero", {
  m <- sparseMatrix(
    i = c(1, 2, 3), j = c(1, 2, 3), x = c(0, 3, 1), dims = c(3, 3)
  )
  # the explicit zero is stored in the x slot
  expect_equal(object = m@x, expected = c(0, 3, 1))
  res <- BinarizeCounts(object = m)
  expect_equal(
    object = as.matrix(x = res),
    expected = diag(x = c(0, 1, 1))
  )
  # the stored zero is dropped rather than set to 1
  expect_equal(object = res@x, expected = c(1, 1))
})

test_that("BinarizeCounts handles pattern and logical sparse matrices", {
  m <- sparseMatrix(
    i = c(1, 2, 3), j = c(1, 2, 3), x = c(0, 3, 1), dims = c(3, 3)
  )
  expected <- diag(x = c(0, 1, 1))
  lg <- m > 0
  expect_s4_class(object = lg, class = "lgCMatrix")
  res.l <- BinarizeCounts(object = lg)
  expect_s4_class(object = res.l, class = "dgCMatrix")
  expect_equal(object = as.matrix(x = res.l), expected = expected)
  ng <- as(object = drop0(x = m), Class = "nMatrix")
  expect_s4_class(object = ng, class = "ngCMatrix")
  res.n <- BinarizeCounts(object = ng)
  expect_s4_class(object = res.n, class = "dgCMatrix")
  expect_equal(object = as.matrix(x = res.n), expected = expected)
})

test_that("BinarizeCounts on dense matrix sets all non-zero values to 1", {
  m <- matrix(data = c(0, 0.5, 1, 3), nrow = 2)
  expect_equal(
    object = BinarizeCounts(object = m),
    expected = matrix(data = c(0, 1, 1, 1), nrow = 2)
  )
})

test_that("BinarizeCounts works on a BPCells IterableMatrix", {
  skip_if_not_installed("BPCells")
  m <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  bp <- as(object = m, Class = "IterableMatrix")
  res <- BinarizeCounts(object = bp)
  expect_true(inherits(x = res, what = "IterableMatrix"))
  expect_equal(
    object = as.matrix(x = as(object = res, Class = "dgCMatrix")),
    expected = as.matrix(x = (m > 0) * 1),
    ignore_attr = TRUE
  )
})

test_that("RunTFIDF with computed IDF reproduces default for all methods", {
  m <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  # include a feature with no counts, whose IDF is computed as zero
  m[1, ] <- 0
  rs <- Matrix::rowSums(x = m)
  idf <- numeric(length = length(x = rs))
  idf[rs > 0] <- ncol(x = m) / rs[rs > 0]
  # method 4 uses the Cell Ranger ATAC IDF
  idf4 <- log(ncol(x = m) + 1) - log(1 + Matrix::rowSums(x = m > 0))
  for (method in 1:4) {
    default <- suppressWarnings(
      RunTFIDF(object = m, method = method, verbose = FALSE)
    )
    supplied <- suppressWarnings(RunTFIDF(
      object = m, method = method,
      idf = if (method == 4) idf4 else idf, verbose = FALSE
    ))
    expect_equal(
      object = as.matrix(x = supplied),
      expected = as.matrix(x = default),
      info = paste("method", method)
    )
  }
})

test_that("RunTFIDF accepts an integer IDF vector", {
  m <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  idf.int <- rep(2L, nrow(x = m))
  res.int <- suppressWarnings(
    RunTFIDF(object = m, method = 2, idf = idf.int, verbose = FALSE)
  )
  res.dbl <- suppressWarnings(
    RunTFIDF(object = m, method = 2, idf = as.numeric(idf.int), verbose = FALSE)
  )
  expect_equal(object = res.int, expected = res.dbl)
})

test_that("FindTopFeatures with min.cutoff = NA keeps variable features", {
  # explicitly set variable features are left untouched
  assay <- atac_small[["peaks"]]
  vf <- rownames(x = assay)[1:5]
  VariableFeatures(object = assay) <- vf
  res <- FindTopFeatures(object = assay, min.cutoff = NA, verbose = FALSE)
  expect_identical(object = VariableFeatures(object = res), expected = vf)
  meta <- res[[]]
  expect_true(all(c("var.features", "var.features.rank") %in% colnames(meta)))
  expect_equal(
    object = unname(obj = meta$vf_topfeatures_counts_count),
    expected = unname(obj = Matrix::rowSums(
      x = LayerData(object = assay, layer = "counts")
    ))
  )
  expect_true("vf_topfeatures_counts_percentile" %in% colnames(meta))

  # an assay with no variable features does not gain any
  res.seurat <- FindTopFeatures(
    object = atac_small, min.cutoff = NA, verbose = FALSE
  )
  expect_length(object = VariableFeatures(object = res.seurat), n = 0)
  expect_true(
    "vf_topfeatures_counts_count" %in% colnames(res.seurat[["peaks"]][[]])
  )

  # variable features derived from another method's metadata are preserved
  other <- FindTopFeatures(
    object = atac_small, min.cutoff = "q50", key = "other", verbose = FALSE
  )
  vf.other <- VariableFeatures(object = other)
  expect_gt(length(x = vf.other), 0)
  res.other <- FindTopFeatures(object = other, min.cutoff = NA, verbose = FALSE)
  expect_identical(
    object = VariableFeatures(object = res.other), expected = vf.other
  )
})

test_that("FitMeanVar works on atac_small with the default loess.span", {
  expect_message(
    res <- suppressWarnings(FitMeanVar(object = atac_small)),
    regexp = "Increasing loess.span"
  )
  expect_s4_class(object = res, class = "Seurat")
  vf <- VariableFeatures(object = res)
  expect_gt(length(x = vf), 0)
  meta <- res[["peaks"]][[]]
  expect_false(anyNA(x = meta$vf_dsLoess_counts_log.variance.expected))
})

test_that("FitMeanVar.Seurat forwards the key argument", {
  res <- suppressWarnings(FitMeanVar(
    object = atac_small, key = "mykey", nfeatures = 20, verbose = FALSE
  ))
  cols <- colnames(x = res[["peaks"]][[]])
  expect_true("vf_mykey_counts_rank" %in% cols)
  expect_false(any(grepl(pattern = "dsLoess", x = cols)))
  expect_length(object = VariableFeatures(object = res), n = 20)
})

test_that("FitMeanVar gives a clear error when the fit is impossible", {
  m <- sparseMatrix(i = 1:4, j = 1:4, x = 1, dims = c(4, 4))
  rownames(m) <- paste0("p", 1:4)
  expect_error(
    FitMeanVar(object = m, min.cutoff = 0, verbose = FALSE),
    regexp = "Too few features with distinct mean values"
  )
})

# Split layers -----------------------------------------------------------------

test_that("BinarizeCounts binarizes every split counts layer", {
  objs <- SplitLayerObjects()
  expected <- LayerData(
    object = BinarizeCounts(object = objs$joined[["peaks"]], verbose = FALSE),
    layer = "counts"
  )
  for (input in list(objs$split, objs$split[["peaks"]])) {
    res <- BinarizeCounts(object = input, verbose = FALSE)
    assay <- if (inherits(x = res, what = "Seurat")) res[["peaks"]] else res
    # no joined "counts" layer is added next to the split layers
    expect_identical(
      object = Layers(object = assay),
      expected = c("counts.1", "counts.2", "data.1", "data.2")
    )
    for (l in c("counts.1", "counts.2")) {
      mat <- LayerData(object = assay, layer = l)
      expect_identical(
        object = colnames(x = mat),
        expected = Cells(x = objs$split[["peaks"]], layer = l)
      )
      expect_true(object = all(mat@x == 1))
    }
    expect_identical(
      object = LayerData(object = JoinLayers(object = assay), layer = "counts"),
      expected = expected
    )
  }
})

test_that("RunTFIDF saves split layers requested by name in matching layers", {
  objs <- SplitLayerObjects()
  assay <- objs$split[["peaks"]]
  counts.2 <- LayerData(object = assay, layer = "counts.2")
  expected <- suppressWarnings(RunTFIDF(object = assay, verbose = FALSE))
  res <- suppressWarnings(RunTFIDF(
    object = assay, layer = c("counts.1", "counts.2"), verbose = FALSE
  ))
  # the input counts are not overwritten
  expect_identical(
    object = LayerData(object = res, layer = "counts.2"),
    expected = counts.2
  )
  expect_setequal(
    object = Layers(object = res),
    expected = c("counts.1", "counts.2", "data.1", "data.2")
  )
  for (l in c("data.1", "data.2")) {
    expect_equal(
      object = LayerData(object = res, layer = l),
      expected = LayerData(object = expected, layer = l)
    )
  }
  # saving into another input layer is an error
  expect_error(
    RunTFIDF(
      object = assay, layer = c("counts.1", "counts.2"),
      save = c("counts.2", "data.2"), verbose = FALSE
    ),
    regexp = "overwrite input layer"
  )
  expect_error(
    RunTFIDF(
      object = assay, layer = c("counts.1", "counts.2"),
      save = c("a", "b", "c"), verbose = FALSE
    ),
    regexp = "single layer name or one name for each layer"
  )
})

test_that("RunTFIDF handles a split layer whose features have no counts", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  empty <- sparseMatrix(
    i = integer(0), j = integer(0), x = numeric(0), dims = c(5, 50),
    dimnames = list(paste0("chr9-", 1:5, "-", 2:6), colnames(counts)[51:100])
  )
  obj <- CreateAssay5Object(counts = list(
    counts.1 = counts[, 1:50],
    counts.2 = empty
  ))
  res <- suppressWarnings(RunTFIDF(object = obj, verbose = FALSE))
  expect_equal(
    object = sum(abs(LayerData(object = res, layer = "data.2"))),
    expected = 0
  )
  expected <- suppressWarnings(RunTFIDF(
    object = JoinLayers(object = obj), verbose = FALSE
  ))
  expect_equal(
    object = LayerData(object = res, layer = "data.1"),
    expected = LayerData(object = expected, layer = "data")[
      rownames(x = counts), colnames(x = counts)[1:50]
    ]
  )
})

test_that("FitMeanVar fits features outside the sampled mean range", {
  set.seed(1)
  # many features with distinct means in the lowest bin, so that the feature
  # with the lowest mean is not always sampled for the loess fit
  m <- c(runif(n = 1000, min = 0.001, max = 0.0012), runif(n = 2000, 0.01, 5))
  df <- data.frame(mean = m, variance = m * (1 + runif(n = 3000)))
  res <- FitMeanVar(object = df, verbose = FALSE)
  expect_false(anyNA(x = res$log.variance.expected))
  expect_true(all(is.finite(x = res$variance.residual)))
})

test_that("FitMeanVar and PearsonResidualVar accept nfeatures = NA", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  res <- suppressWarnings(FitMeanVar(
    object = counts, nfeatures = NA, min.cutoff = 1, verbose = FALSE
  ))
  expect_equal(object = nrow(x = res), expected = nrow(x = counts))
  expect_false("variable" %in% colnames(x = res))

  # explicitly set variable features are left untouched
  assay <- atac_small[["peaks"]]
  vf <- rownames(x = assay)[1:5]
  VariableFeatures(object = assay) <- vf
  fmv <- suppressWarnings(FitMeanVar(
    object = assay, nfeatures = NA, min.cutoff = 1, verbose = FALSE
  ))
  expect_identical(object = VariableFeatures(object = fmv), expected = vf)
  expect_true("vf_dsLoess_counts_variance.residual" %in% colnames(fmv[[]]))
  prv <- PearsonResidualVar(
    object = assay, nfeatures = NA, min.counts = 1, verbose = FALSE
  )
  expect_identical(object = VariableFeatures(object = prv), expected = vf)
  expect_true("vf_pearson_counts_ResidualVariance" %in% colnames(prv[[]]))

  # an assay with no variable features does not gain any
  assay <- atac_small[["peaks"]]
  expect_length(object = VariableFeatures(object = assay), n = 0)
  fmv <- suppressWarnings(FitMeanVar(
    object = assay, nfeatures = NA, min.cutoff = 1, verbose = FALSE
  ))
  expect_length(object = VariableFeatures(object = fmv), n = 0)
  prv <- PearsonResidualVar(
    object = assay, nfeatures = NA, min.counts = 1, verbose = FALSE
  )
  expect_length(object = VariableFeatures(object = prv), n = 0)

  # variable features derived from another method's metadata are preserved
  other <- FindTopFeatures(
    object = atac_small[["peaks"]], min.cutoff = "q50", verbose = FALSE
  )
  vf.other <- VariableFeatures(object = other)
  fmv <- suppressWarnings(FitMeanVar(
    object = other, nfeatures = NA, min.cutoff = 1, verbose = FALSE
  ))
  expect_identical(object = VariableFeatures(object = fmv), expected = vf.other)
})

test_that("Split-layer variable features prefer features in every layer", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  # the second layer holds only the first 50 features
  obj <- CreateAssay5Object(counts = list(
    counts.1 = counts[, 1:50],
    counts.2 = counts[1:50, 51:100]
  ))
  shared <- rownames(x = counts)[1:50]
  fmv <- suppressWarnings(FitMeanVar(
    object = obj, layer = "counts", nfeatures = 30, min.cutoff = 0,
    verbose = FALSE
  ))
  expect_length(object = VariableFeatures(object = fmv), n = 30)
  expect_true(all(VariableFeatures(object = fmv) %in% shared))
  prv <- PearsonResidualVar(
    object = obj, nfeatures = 30, min.counts = NULL, verbose = FALSE
  )
  expect_length(object = VariableFeatures(object = prv), n = 30)
  expect_true(all(VariableFeatures(object = prv) %in% shared))
  # the statistics for every feature of each layer are still stored
  meta <- prv[[]]
  expect_false(anyNA(x = meta[["vf_pearson_counts.1_ResidualVariance"]]))
  # when too few features are in every layer, features in fewer layers fill
  # the remaining places after the shared features
  fmv <- suppressWarnings(FitMeanVar(
    object = obj, layer = "counts", nfeatures = 70, min.cutoff = 0,
    verbose = FALSE
  ))
  expect_length(object = VariableFeatures(object = fmv), n = 70)
  expect_true(all(shared %in% VariableFeatures(object = fmv)[1:50]))
})

test_that("Split-layer variable features are set for disjoint layers", {
  counts <- LayerData(object = atac_small[["peaks"]], layer = "counts")
  obj <- CreateAssay5Object(counts = list(
    counts.1 = counts[1:50, 1:50],
    counts.2 = counts[51:100, 51:100]
  ))
  fmv <- suppressWarnings(FitMeanVar(
    object = obj, layer = "counts", nfeatures = 30, min.cutoff = 1,
    verbose = FALSE
  ))
  expect_length(object = VariableFeatures(object = fmv), n = 30)
  prv <- PearsonResidualVar(
    object = obj, nfeatures = 30, min.counts = NULL, verbose = FALSE
  )
  expect_length(object = VariableFeatures(object = prv), n = 30)
  # features failing min.cutoff in their only layer are still not selected
  low <- c(
    names(x = which(x = rowSums(x = counts[1:50, 1:50]) < 1)),
    names(x = which(x = rowSums(x = counts[51:100, 51:100]) < 1))
  )
  expect_false(any(VariableFeatures(object = fmv) %in% low))
})

# Stand-in fragtk script that reports a version and then runs the given lines;
# returns its path and an output directory, both removed when the test ends
local_fake_fragtk <- function(lines, env = parent.frame()) {
  fake <- tempfile(pattern = "fakefragtk")
  writeLines(
    text = c(
      "#!/bin/sh",
      "if [ \"$1\" = \"--version\" ]; then echo 'fragtk 99.0.0'; exit 0; fi",
      lines
    ),
    con = fake
  )
  Sys.chmod(paths = fake, mode = "0755")
  outdir <- tempfile(pattern = "atacqc")
  dir.create(path = outdir)
  withr::defer(unlink(x = c(fake, outdir), recursive = TRUE), envir = env)
  return(list(path = fake, outdir = outdir))
}

test_that("ATACqc reports fragtk error output when verbose = FALSE", {
  skip_on_os(os = "windows")
  fake <- local_fake_fragtk(
    lines = c("echo 'fake fragtk failure' >&2", "exit 3")
  )
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_error(
    ATACqc(
      object = fpath, annotations = Annotation(object = atac_small),
      fragtk.path = fake$path, cells = colnames(x = atac_small)[1:5],
      outdir = fake$outdir, verbose = FALSE
    ),
    regexp = "exit code \\(3\\):\nfake fragtk failure"
  )
  # temporary files are removed when fragtk fails
  expect_length(object = list.files(path = fake$outdir), n = 0)
})

test_that("ATACqc errors when fragtk logs an error but exits with status 0", {
  skip_on_os(os = "windows")
  # fragtk can log an error, write a header-only output file, and exit 0
  fake <- local_fake_fragtk(lines = c(
    "while [ $# -gt 0 ]; do",
    "  if [ \"$1\" = \"--outfile\" ]; then out=\"$2\"; fi",
    "  shift",
    "done",
    "printf 'cell\\tnucleosome_signal\\n' > \"$out\"",
    "echo ' 2026-01-01T00:00:00Z ERROR fragtk::reader > bad input' >&2",
    "exit 0"
  ))
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_error(
    ATACqc(
      object = fpath, annotations = Annotation(object = atac_small),
      fragtk.path = fake$path, outdir = fake$outdir, verbose = FALSE
    ),
    regexp = "fragtk reported an error:\n.*bad input"
  )
  expect_length(object = list.files(path = fake$outdir), n = 0)
  # the logged error is also detected when stderr is shown
  expect_error(
    suppressMessages(ATACqc(
      object = fpath, annotations = Annotation(object = atac_small),
      fragtk.path = fake$path, outdir = fake$outdir, verbose = TRUE
    )),
    regexp = "fragtk reported an error:\n.*bad input"
  )
  expect_length(object = list.files(path = fake$outdir), n = 0)
})

test_that("ATACqc shows fragtk stderr when verbose = TRUE", {
  skip_on_os(os = "windows")
  fake <- local_fake_fragtk(lines = c(
    "while [ $# -gt 0 ]; do",
    "  if [ \"$1\" = \"--outfile\" ]; then out=\"$2\"; fi",
    "  shift",
    "done",
    "printf 'cell\\tnucleosome_signal\\n' > \"$out\"",
    "echo ' 2026-01-01T00:00:00Z INFO fragtk::qc > done' >&2",
    "exit 0"
  ))
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_message(
    suppressWarnings(ATACqc(
      object = fpath, annotations = Annotation(object = atac_small),
      fragtk.path = fake$path, outdir = fake$outdir, verbose = TRUE
    )),
    regexp = "INFO fragtk::qc > done"
  )
})

test_that("ATACqc warns when fragtk returns no cells", {
  skip_on_os(os = "windows")
  fake <- local_fake_fragtk(lines = c(
    "while [ $# -gt 0 ]; do",
    "  if [ \"$1\" = \"--outfile\" ]; then out=\"$2\"; fi",
    "  shift",
    "done",
    "printf 'cell\\tnucleosome_signal\\n' > \"$out\"",
    "exit 0"
  ))
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  expect_warning(
    md <- ATACqc(
      object = fpath, annotations = Annotation(object = atac_small),
      fragtk.path = fake$path, outdir = fake$outdir, verbose = FALSE
    ),
    regexp = "returned no cells"
  )
  expect_equal(object = nrow(x = md), expected = 0)
})
