# Helpers for testing assays with split layers.
#
# merge() and split() store each data layer of a v5 assay as several layers
# that each hold a subset of the cells (counts.1, counts.2, data.1, data.2).
# Functions that read a layer must give the same result on these split layers
# as after JoinLayers().

# Merge two halves of atac_small, so that the peaks and RNA assays hold split
# layers, and return it together with the same object after JoinLayers().
# The cells are given four groups in the "grp" column, which is also set as the
# identities.
SplitLayerObjects <- function() {
  obj <- atac_small
  # warns that the assay changes from Assay to Assay5
  suppressWarnings(
    expr = obj[["RNA"]] <- as(object = obj[["RNA"]], Class = "Assay5")
  )
  obj$grp <- rep(x = c("g1", "g2", "g3", "g4"), length.out = ncol(x = obj))
  SeuratObject::Idents(object = obj) <- "grp"
  split.obj <- suppressWarnings(
    expr = merge(x = obj[, 1:50], y = obj[, 51:100])
  )
  joined.obj <- split.obj
  for (assay in c("peaks", "RNA")) {
    joined.obj[[assay]] <- SeuratObject::JoinLayers(
      object = joined.obj[[assay]]
    )
  }
  return(list(split = split.obj, joined = joined.obj))
}

# Split an assay with joined layers into two layers with interleaved cells, so
# that the cell order within the layers differs from the cell order of the
# assay
SplitAssayInterleaved <- function(assay) {
  return(suppressMessages(expr = split(
    x = assay,
    f = rep(x = c("x", "y"), length.out = ncol(x = assay))
  )))
}
