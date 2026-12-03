library(SeuratObject)
library(Matrix)

suppressWarnings(RNGversion(vstr = "3.5.3"))

# LSI / RunTFIDF reference values ---------------------------------------------

test_that("LSI works", {
  set.seed(seed = 1)
  mat <- matrix(data = rbinom(n = 25, size = 5, prob = 0.2), nrow = 5)
  method1 <- RunTFIDF(object = mat, method = 1)
  method2 <- RunTFIDF(object = mat, method = 2)
  method3 <- RunTFIDF(object = mat, method = 3)
  method4 <- RunTFIDF(object = mat, method = 4)

  expect_equal(
    object = method1[1, ],
    expected = c(0.000000, 7.957927, 0.000000, 7.131699, 8.805025),
    tolerance = 1 / 1000
  )
  expect_equal(
    object = method2[1, ],
    expected = c(0.0000000, 0.1980421, 0.0000000, 0.0866434, 0.4620981),
    tolerance = 1 / 1000
  )
  expect_equal(
    object = method3[1, ],
    expected = c(0.000000, 5.516015, 0.000000, 4.943317, 6.103178),
    tolerance = 1 / 1000
  )
  # Cell Ranger ATAC: counts * (log(N + 1) - log(1 + cells with the feature)),
  # values computed with the cellranger-atac normalize_by_idf() code
  expect_equal(
    object = method4[1, ],
    expected = c(0, 0.8109302, 0, 0.4054651, 0.8109302),
    tolerance = 1e-6
  )

  lsi <- suppressWarnings(RunSVD(object = mat))
  embeddings <- SeuratObject::Embeddings(object = lsi)
  loadings <- SeuratObject::Loadings(object = lsi)

  expect_equal(
    object = as.vector(embeddings[1, ]),
    expected = c(0.51255352, 0.08674426, -1.33604004, 1.18108240),
    tolerance = 1 / 1000
  )
  expect_equal(
    object = as.vector(loadings[1, ]),
    expected = c(-0.4024075, 0.4292469, 0.6463644, 0.1740785),
    tolerance = 1 / 1000
  )
})

# Jaccard ----------------------------------------------------------------------

test_that("Jaccard works", {
  set.seed(1)
  mat <- matrix(
    data = sample(x = c(0, 1), size = 25, replace = TRUE),
    nrow = 5
  )
  jm <- Jaccard(x = mat, y = mat)
  expect_equal(object = jm[1, ], expected = c(1, 1 / 3, 2 / 5, 1 / 3, 0))
})

test_that("Jaccard computes a matrix between two matrices", {
  set.seed(1)
  X <- matrix(sample(c(0, 1), 100, replace = TRUE), 10, 10)
  Y <- matrix(sample(c(0, 1), 100, replace = TRUE), 10, 10)
  res <- Jaccard(X, Y)
  expect_equal(dim(res), c(10, 10))
})

test_that("Jaccard matches the pairwise definition, dense and sparse", {
  set.seed(1)
  X <- matrix(sample(c(0, 1), 60, replace = TRUE), nrow = 6)
  Y <- matrix(sample(c(0, 1), 40, replace = TRUE), nrow = 4)
  rownames(X) <- paste0("x", 1:6)
  rownames(Y) <- paste0("y", 1:4)
  expected <- matrix(data = 0, nrow = 6, ncol = 4, dimnames = list(
    rownames(X), rownames(Y)
  ))
  for (i in 1:6) {
    for (j in 1:4) {
      expected[i, j] <- sum(X[i, ] & Y[j, ]) / sum(X[i, ] | Y[j, ])
    }
  }
  expect_equal(object = Jaccard(x = X, y = Y), expected = expected)
  res.sparse <- Jaccard(
    x = as(object = X, Class = "dgCMatrix"),
    y = as(object = Y, Class = "dgCMatrix")
  )
  expect_true(object = is.matrix(x = res.sparse))
  expect_equal(object = res.sparse, expected = expected)
})

test_that("Jaccard warns on values > 1", {
  X <- matrix(sample(0:3, 100, replace = TRUE), 10, 10)
  Y <- matrix(sample(0:3, 100, replace = TRUE), 10, 10)
  expect_warning(Jaccard(X, Y), regexp = "binarize")
})

# RunSVD -----------------------------------------------------------------------

test_that("RunSVD on matrix returns DimReduc", {
  set.seed(1)
  m <- matrix(rnorm(500), nrow = 50, ncol = 10)
  res <- RunSVD(m, n = 5, verbose = FALSE)
  expect_s4_class(res, "DimReduc")

  embeddings <- Embeddings(object = res)
  # one row per column (cell) of the input, one column per requested component
  expect_equal(object = dim(embeddings), expected = c(10, 5))
  expect_equal(object = Key(object = res), expected = "LSI_")
  expect_equal(
    object = colnames(embeddings),
    expected = paste0("LSI_", 1:5)
  )
  # default scale.embeddings = TRUE => each component has mean 0, SD 1
  expect_equal(
    object = unname(apply(X = embeddings, MARGIN = 2, FUN = mean)),
    expected = rep(0, 5),
    tolerance = 1 / 1000
  )
  expect_equal(
    object = unname(apply(X = embeddings, MARGIN = 2, FUN = sd)),
    expected = rep(1, 5),
    tolerance = 1 / 1000
  )
  expect_equal(
    object = as.vector(embeddings[1, ]),
    expected = c(-1.2330585, 0.2963341, -0.0124394, -0.9656036, 0.5545593),
    tolerance = 1 / 1000
  )
})

test_that("RunSVD with pca = TRUE works", {
  set.seed(1)
  m <- matrix(rnorm(500), nrow = 50, ncol = 10)
  res <- RunSVD(m, n = 5, pca = TRUE, verbose = FALSE)
  expect_s4_class(res, "DimReduc")

  # pca = TRUE uses the PCA_ key (not LSI_)
  expect_equal(object = Key(object = res), expected = "PCA_")

  emb.pca <- Embeddings(object = res)
  expect_equal(object = dim(emb.pca), expected = c(10, 5))
  expect_equal(
    object = colnames(emb.pca),
    expected = paste0("PCA_", 1:5)
  )

  # The pca branch weights embeddings by eigenvalues and does NOT scale them
  # to unit variance, so the result must differ from pca = FALSE. If pca were
  # ignored these embeddings would equal the scaled (unit-variance) LSI result.
  set.seed(1)
  m2 <- matrix(rnorm(500), nrow = 50, ncol = 10)
  res.lsi <- RunSVD(m2, n = 5, pca = FALSE, verbose = FALSE)
  emb.lsi <- Embeddings(object = res.lsi)

  expect_false(
    isTRUE(all.equal(
      target = unname(emb.pca),
      current = unname(emb.lsi),
      tolerance = 1 / 1000
    ))
  )
  # unscaled, eigenvalue-weighted: component SDs are not all 1
  expect_false(
    isTRUE(all.equal(
      target = unname(apply(X = emb.pca, MARGIN = 2, FUN = sd)),
      current = rep(1, 5),
      tolerance = 1 / 1000
    ))
  )
  # the embeddings are the principal component scores. Checked against prcomp
  pr <- prcomp(t(m), center = TRUE, scale. = TRUE)
  expect_equal(
    object = abs(as.vector(emb.pca[1, ])),
    expected = abs(as.vector(pr$x[1, 1:5])),
    tolerance = 1 / 1000
  )
})

test_that("RunSVD with pca = TRUE accepts other Matrix classes", {
  set.seed(1)
  m <- matrix(rpois(n = 500, lambda = 2), nrow = 50, ncol = 10)
  expected <- Embeddings(object = RunSVD(m, n = 5, pca = TRUE, verbose = FALSE))
  inputs <- list(
    dge = as(object = m, Class = "unpackedMatrix"),
    dgR = as(object = as(object = m, Class = "dgCMatrix"), Class = "RsparseMatrix")
  )
  for (nm in names(x = inputs)) {
    res <- RunSVD(inputs[[nm]], n = 5, pca = TRUE, verbose = FALSE)
    expect_equal(
      object = abs(x = Embeddings(object = res)),
      expected = abs(x = expected),
      tolerance = 1 / 1000,
      info = nm
    )
  }
})

test_that("RunSVD with pca = TRUE errors when too few variable features remain", {
  m3 <- matrix(
    data = c(1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 3, 4), nrow = 3, byrow = TRUE
  )
  expect_error(
    suppressWarnings(RunSVD(m3, pca = TRUE, n = 1, verbose = FALSE)),
    regexp = "non-zero variance remain"
  )
})

test_that("RunSVD with scale.max clipping works", {
  set.seed(1)
  m <- matrix(rnorm(500), nrow = 50, ncol = 10)

  # without clipping the embeddings exceed 0.5 in magnitude, so a scale.max
  # of 0.5 must actually clip them
  res.unclipped <- RunSVD(m, n = 5, verbose = FALSE)
  expect_gt(max(abs(Embeddings(object = res.unclipped))), 0.5)

  res <- RunSVD(m, n = 5, scale.max = 0.5, verbose = FALSE)
  expect_s4_class(res, "DimReduc")

  embeddings <- Embeddings(object = res)
  expect_equal(object = dim(embeddings), expected = c(10, 5))
  # clipping bound is respected
  expect_lte(max(abs(embeddings)), 0.5)
  # and clipping actually bit (some values were pushed to the bound)
  expect_equal(object = max(abs(embeddings)), expected = 0.5)
})

test_that("RunSVD applies scale.max to unscaled embeddings", {
  m <- as.matrix(x = LayerData(object = atac_small[["peaks"]], layer = "data"))
  # pca = TRUE does not scale the embeddings by default
  res.unclipped <- suppressWarnings(
    RunSVD(m, n = 5, pca = TRUE, verbose = FALSE)
  )
  expect_gt(max(abs(Embeddings(object = res.unclipped))), 1)
  res <- suppressWarnings(
    RunSVD(m, n = 5, pca = TRUE, scale.max = 1, verbose = FALSE)
  )
  expect_equal(object = max(abs(Embeddings(object = res))), expected = 1)
  res <- RunSVD(
    m, n = 5, scale.embeddings = FALSE, scale.max = 0.01, verbose = FALSE
  )
  expect_equal(object = max(abs(Embeddings(object = res))), expected = 0.01)
})

test_that("RunSVD on Seurat returns updated Seurat", {
  obj <- atac_small
  VariableFeatures(obj) <- rownames(obj[["peaks"]])
  res <- RunSVD(obj, n = 5, verbose = FALSE)
  expect_s4_class(res, "Seurat")
  expect_true("lsi" %in% names(res@reductions))

  embeddings <- Embeddings(object = res, reduction = "lsi")
  # one row per cell, one column per requested component
  expect_equal(object = dim(embeddings), expected = c(ncol(obj), 5))
  expect_equal(object = Key(object = res[["lsi"]]), expected = "LSI_")
  expect_equal(
    object = as.vector(embeddings[1, ]),
    expected = c(-0.9426501, 1.0001435, 0.7316286, 0.4466094, 0.1253871),
    tolerance = 1 / 1000
  )
})

test_that("RunSVD on assay returns DimReduc", {
  a <- atac_small[["peaks"]]
  VariableFeatures(a) <- rownames(a)
  res <- RunSVD(a, n = 5, verbose = FALSE)
  expect_s4_class(res, "DimReduc")

  embeddings <- Embeddings(object = res)
  expect_equal(object = dim(embeddings), expected = c(ncol(a), 5))
  expect_equal(object = Key(object = res), expected = "LSI_")
  expect_equal(
    object = as.vector(embeddings[1, ]),
    expected = c(-0.9426501, 1.0001435, 0.7316286, 0.4466094, 0.1253871),
    tolerance = 1 / 1000
  )
})

test_that("RunSVD does not produce NA embeddings for degenerate components", {
  # regression test: a component with zero standard deviation divided by zero
  # when scaling the embeddings, filling them with NA
  set.seed(2)
  x <- matrix(rnorm(20 * 40), nrow = 20, ncol = 40)
  # duplicate a cell so at least one component is degenerate
  x[, 2] <- x[, 1]
  res <- suppressWarnings(RunSVD(x, n = 10, verbose = FALSE))
  expect_false(anyNA(Embeddings(object = res)))
  expect_true(all(is.finite(Embeddings(object = res))))
})

test_that("RunSVD handles a single component", {
  # diag() given a length-one vector builds an identity matrix of that size
  # rather than a 1x1 scaling matrix
  set.seed(1)
  x <- matrix(rnorm(50 * 30), nrow = 50, ncol = 30)
  res <- RunSVD(x, n = 1, pca = TRUE, verbose = FALSE)
  expect_equal(dim(Embeddings(object = res)), c(30L, 1L))
  pr <- prcomp(t(x), center = TRUE, scale. = TRUE)
  expect_equal(
    abs(as.vector(Embeddings(object = res))), abs(pr$x[, 1]),
    tolerance = 1e-5, ignore_attr = TRUE
  )
})

test_that("RunSVD with pca = FALSE returns the left singular vectors", {
  set.seed(1)
  x <- matrix(rnorm(50 * 30), nrow = 50, ncol = 30)
  res <- RunSVD(
    x, n = 5, pca = FALSE, scale.embeddings = FALSE, verbose = FALSE
  )
  u <- RSpectra::svds(A = t(x), k = 5, opts = list(tol = 1e-5))$u
  expect_equal(unname(Embeddings(object = res)), u)
  # left singular vectors are orthonormal
  expect_equal(
    unname(crossprod(Embeddings(object = res))), diag(5), tolerance = 1e-6
  )
})

test_that("RunSVD uses every cell of split layers", {
  objs <- SplitLayerObjects()
  joined <- suppressWarnings(RunTFIDF(object = objs$joined, verbose = FALSE))
  split.obj <- joined
  # split the TF-IDF layers, interleaving the cells
  split.obj[["peaks"]] <- SplitAssayInterleaved(assay = joined[["peaks"]])
  expect_length(
    object = Layers(object = split.obj[["peaks"]], search = "data"), n = 2
  )
  features <- rownames(x = joined)
  lsi.split <- RunSVD(
    object = split.obj, features = features, n = 10, verbose = FALSE
  )
  lsi.joined <- RunSVD(
    object = joined, features = features, n = 10, verbose = FALSE
  )
  expect_equal(
    object = Embeddings(object = lsi.split[["lsi"]]),
    expected = Embeddings(object = lsi.joined[["lsi"]])
  )
  expect_equal(
    object = Loadings(object = lsi.split[["lsi"]]),
    expected = Loadings(object = lsi.joined[["lsi"]])
  )
  # assay method
  expect_equal(
    object = Embeddings(object = RunSVD(
      object = split.obj[["peaks"]], features = features, n = 10,
      verbose = FALSE
    )),
    expected = Embeddings(object = RunSVD(
      object = joined[["peaks"]], features = features, n = 10, verbose = FALSE
    ))
  )
})

test_that("PrepDR5 handles a single feature and reports missing features", {
  assay <- atac_small[["peaks"]]
  feature.var <- sparseMatrixStats::rowVars(
    x = LayerData(object = assay, layer = "data")
  )
  variable <- rownames(x = assay)[feature.var > 0]
  feature <- variable[1]
  # a single feature is returned as a one-row matrix
  data.use <- Signac:::PrepDR5(
    object = assay, features = feature, layer = "data", verbose = FALSE
  )
  expect_equal(object = dim(x = data.use), expected = c(1L, ncol(x = assay)))
  expect_identical(object = rownames(x = data.use), expected = feature)
  # features absent from the layer are reported as missing, not as having
  # zero variance
  features <- c(variable[1:5], "not_a_feature")
  expect_warning(
    object = data.use <- Signac:::PrepDR5(
      object = assay, features = features, layer = "data"
    ),
    regexp = "1 features requested are not present in the data layer"
  )
  expect_identical(object = rownames(x = data.use), expected = features[1:5])
  expect_no_warning(
    object = Signac:::PrepDR5(
      object = assay, features = features, layer = "data", verbose = FALSE
    )
  )
  # missing and zero-variance features are reported separately
  counts <- LayerData(object = assay, layer = "counts")[variable, ]
  counts[1, ] <- 1
  assay5 <- CreateAssay5Object(counts = counts)
  warns <- capture_warnings(
    code = data.use <- Signac:::PrepDR5(
      object = assay5, features = c(variable[1:5], "not_a_feature"),
      layer = "counts"
    )
  )
  expect_length(object = warns, n = 2)
  expect_match(
    object = warns[1],
    regexp = "1 features requested are not present.*: not_a_feature$"
  )
  expect_match(
    object = warns[2],
    regexp = paste0(
      "1 features requested have zero variance;.*: ", variable[1]
    )
  )
  expect_identical(object = rownames(x = data.use), expected = variable[2:5])
  expect_error(
    object = Signac:::PrepDR5(
      object = assay, features = "not_a_feature", layer = "data",
      verbose = FALSE
    ),
    regexp = "None of the requested features are present"
  )
})

test_that("PrepDR5 drops features with NA values", {
  assay <- atac_small[["peaks"]]
  feature.var <- sparseMatrixStats::rowVars(
    x = LayerData(object = assay, layer = "data")
  )
  variable <- rownames(x = assay)[feature.var > 0][1:10]
  data <- LayerData(object = assay, layer = "data")[variable, ]
  data[1, 1] <- NA
  assay5 <- CreateAssay5Object(data = data)
  expect_warning(
    object = data.use <- Signac:::PrepDR5(
      object = assay5, features = variable, layer = "data"
    ),
    regexp = paste0("1 features requested contain missing or non-finite ",
                    "values;.*: ", variable[1], "$")
  )
  expect_identical(object = rownames(x = data.use), expected = variable[-1])
  expect_no_warning(
    object = Signac:::PrepDR5(
      object = assay5, features = variable, layer = "data", verbose = FALSE
    )
  )
  lsi <- suppressWarnings(
    RunSVD(object = assay5, features = variable, n = 3, verbose = FALSE)
  )
  expect_false(object = anyNA(x = Embeddings(object = lsi)))
  expect_equal(object = rownames(x = Loadings(object = lsi)), variable[-1])
})

test_that("PrepDR5 drops features with non-finite values", {
  assay <- atac_small[["peaks"]]
  feature.var <- sparseMatrixStats::rowVars(
    x = LayerData(object = assay, layer = "data")
  )
  variable <- rownames(x = assay)[feature.var > 0][1:10]
  data <- LayerData(object = assay, layer = "data")[variable, ]
  data[1, 1] <- Inf
  data[2, 1] <- NaN
  assay5 <- CreateAssay5Object(data = data)
  expect_warning(
    object = data.use <- Signac:::PrepDR5(
      object = assay5, features = variable, layer = "data"
    ),
    regexp = "2 features requested contain missing or non-finite values"
  )
  expect_identical(object = rownames(x = data.use), expected = variable[-1:-2])
  # when every feature is dropped the error names the cause
  data[, 1] <- NA
  assay5 <- CreateAssay5Object(data = data)
  expect_error(
    object = Signac:::PrepDR5(
      object = assay5, features = variable, layer = "data", verbose = FALSE
    ),
    regexp = "\\(10 features contain missing or non-finite values\\)"
  )
})

disk_counts <- function(dir) {
  set.seed(1)
  counts <- Matrix::rsparsematrix(
    nrow = 200, ncol = 60, density = 0.1,
    rand.x = function(n) rpois(n = n, lambda = 2) + 1
  )
  dimnames(counts) <- list(paste0("p", 1:200), paste0("c", 1:60))
  BPCells::write_matrix_dir(mat = counts, dir = dir)
  keep <- seq(from = 1, to = 60, by = 2)
  list(
    memory = counts[, keep],
    disk = BPCells::open_matrix_dir(dir = dir)[, keep]
  )
}

expect_same_svd <- function(res, ref) {
  expect_equal(Stdev(object = res), Stdev(object = ref), tolerance = 1e-5)
  cors <- abs(diag(cor(Embeddings(object = res), Embeddings(object = ref))))
  expect_true(all(cors > 0.999))
}

test_that("RunSVD on BPCells matrix works", {
  skip_if_not_installed("BPCells")
  d <- tempfile()
  on.exit(expr = unlink(x = d, recursive = TRUE), add = TRUE)
  x <- disk_counts(dir = d)
  ref <- RunSVD(x$memory, n = 5, verbose = FALSE)
  msg <- capture_messages(res <- RunSVD(x$disk, n = 5))
  expect_same_svd(res = res, ref = ref)
  expect_false(any(grepl(pattern = "Writing matrix to", x = msg)))
})

test_that("RunSVD with materialize = TRUE works", {
  skip_if_not_installed("BPCells")
  d <- tempfile()
  on.exit(expr = unlink(x = d, recursive = TRUE), add = TRUE)
  x <- disk_counts(dir = d)
  before <- list.files(path = tempdir(), pattern = "^runsvd_")
  ref <- RunSVD(x$memory, n = 5, verbose = FALSE)
  msg <- capture_messages(res <- RunSVD(x$disk, n = 5, materialize = TRUE))
  expect_same_svd(res = res, ref = ref)
  expect_true(any(grepl(pattern = "Writing matrix to", x = msg)))
  expect_equal(list.files(path = tempdir(), pattern = "^runsvd_"), before)
})

test_that("RunSVD with materialize.dir works", {
  skip_if_not_installed("BPCells")
  d <- tempfile()
  out <- tempfile()
  on.exit(expr = unlink(x = c(d, out), recursive = TRUE), add = TRUE)
  x <- disk_counts(dir = d)
  ref <- RunSVD(x$memory, n = 5, verbose = FALSE)
  res <- RunSVD(
    x$disk, n = 5, materialize = TRUE, materialize.dir = out, verbose = FALSE
  )
  expect_same_svd(res = res, ref = ref)
  expect_equal(dim(x = BPCells::open_matrix_dir(dir = out)), dim(x = x$memory))
  expect_error(
    RunSVD(
      x$disk, n = 5, materialize = TRUE, materialize.dir = out,
      verbose = FALSE
    )
  )
  res <- RunSVD(
    x$disk, n = 5, materialize = TRUE, materialize.dir = out,
    overwrite = TRUE, verbose = FALSE
  )
  expect_same_svd(res = res, ref = ref)
})
