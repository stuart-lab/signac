test_that("FoldChange dispatches on ChromatinAssay5", {
  skip_if_not_installed("Seurat")
  cells.1 <- colnames(atac_small)[atac_small$cluster == 1]
  cells.2 <- colnames(atac_small)[atac_small$cluster == 2]
  res <- Seurat::FoldChange(
    object = atac_small[["peaks"]],
    cells.1 = cells.1, cells.2 = cells.2
  )
  expect_s3_class(res, "data.frame")
  expect_true("avg_log2FC" %in% colnames(res))
  expect_equal(nrow(res), nrow(atac_small[["peaks"]]))
  expect_equal(rownames(res), rownames(atac_small[["peaks"]]))
  expect_true(is.numeric(res$avg_log2FC))
  expect_false(any(is.nan(res$avg_log2FC)))
})

test_that("FoldChange ChromatinAssay5 respects fc.name", {
  skip_if_not_installed("Seurat")
  cells.1 <- colnames(atac_small)[atac_small$cluster == 1]
  cells.2 <- colnames(atac_small)[atac_small$cluster == 2]
  res <- Seurat::FoldChange(
    object = atac_small[["peaks"]],
    cells.1 = cells.1,
    cells.2 = cells.2,
    fc.name = "my_fc"
  )
  expect_true("my_fc" %in% colnames(res))
})

test_that("FoldChange ChromatinAssay5 supports custom mean function and base", {
  skip_if_not_installed("Seurat")
  cells.1 <- colnames(atac_small)[atac_small$cluster == 1]
  cells.2 <- colnames(atac_small)[atac_small$cluster == 2]
  res <- Seurat::FoldChange(
    object = atac_small[["peaks"]],
    cells.1 = cells.1,
    cells.2 = cells.2,
    mean.fxn = function(x) Matrix::rowMeans(x),
    base = exp(1)
  )
  expect_s3_class(res, "data.frame")
  expect_true("avg_logFC" %in% colnames(res))
})

test_that("FoldChange gives the same result for split layers", {
  skip_if_not_installed("Seurat")
  objs <- SplitLayerObjects()
  for (layer in c("data", "counts")) {
    expect_equal(
      object = Seurat::FoldChange(
        object = objs$split, ident.1 = "g1", assay = "peaks", slot = layer
      ),
      expected = Seurat::FoldChange(
        object = objs$joined, ident.1 = "g1", assay = "peaks", slot = layer
      )
    )
  }
  # cells from both layers, given directly to the assay method
  cells.1 <- colnames(x = objs$joined)[c(1:10, 60:70)]
  cells.2 <- colnames(x = objs$joined)[c(20:30, 90:100)]
  expect_equal(
    object = Seurat::FoldChange(
      object = objs$split[["peaks"]], cells.1 = cells.1, cells.2 = cells.2
    ),
    expected = Seurat::FoldChange(
      object = objs$joined[["peaks"]], cells.1 = cells.1, cells.2 = cells.2
    )
  )
})

test_that("FoldChange ChromatinAssay5 reports a difference for scale.data", {
  skip_if_not_installed("Seurat")
  features <- rownames(atac_small)[1:20]
  obj <- Seurat::ScaleData(
    object = atac_small, features = features, verbose = FALSE
  )
  cells.1 <- colnames(obj)[obj$cluster == 1]
  cells.2 <- colnames(obj)[obj$cluster == 2]
  res <- Seurat::FoldChange(
    object = obj[["peaks"]],
    cells.1 = cells.1,
    cells.2 = cells.2,
    features = features,
    slot = "scale.data"
  )
  expect_identical(
    object = colnames(res), expected = c("avg_diff", "pct.1", "pct.2")
  )
  expect_false(object = anyNA(x = res$avg_diff))
  scaled <- LayerData(object = obj[["peaks"]], layer = "scale.data")
  expect_equal(
    object = res$avg_diff,
    expected = unname(
      rowMeans(scaled[features, cells.1]) - rowMeans(scaled[features, cells.2])
    )
  )
})

test_that("FoldChange ChromatinAssay5 subsets to the requested features", {
  skip_if_not_installed("Seurat")
  cells.1 <- colnames(atac_small)[atac_small$cluster == 1]
  cells.2 <- colnames(atac_small)[atac_small$cluster == 2]
  features <- rownames(atac_small)[c(30, 5, 12)]
  res.all <- Seurat::FoldChange(
    object = atac_small[["peaks"]], cells.1 = cells.1, cells.2 = cells.2
  )
  res <- Seurat::FoldChange(
    object = atac_small[["peaks"]],
    cells.1 = cells.1,
    cells.2 = cells.2,
    features = features
  )
  expect_identical(object = rownames(res), expected = features)
  expect_equal(object = res, expected = res.all[features, ])
})
