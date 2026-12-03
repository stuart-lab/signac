#' @method FoldChange ChromatinAssay5
#' @importFrom Matrix rowMeans
#' @exportS3Method Seurat::FoldChange
FoldChange.ChromatinAssay5 <- function(
  object,
  cells.1,
  cells.2,
  features = NULL,
  slot = "data",
  fc.name = NULL,
  mean.fxn = NULL,
  base = 2,
  ...
) {
  # scale.data is centered and can be negative, so its log is undefined:
  # report the difference in means instead, as Seurat does
  scaled <- identical(x = slot, y = "scale.data")
  if (is.null(x = mean.fxn)) {
    if (scaled) {
      mean.fxn <- rowMeans
    } else {
      mean.fxn <- function(x) {
        return(log(x = rowMeans(x = x) + 1 / 10000, base = base))
      }
    }
  }
  # Omit the decimal value of e from the column name if base == exp(1)
  base.text <- ifelse(
    test = base == exp(1),
    yes = "",
    no = base
  )
  if (scaled) {
    fc.name <- fc.name %||% "avg_diff"
  } else {
    fc.name <- fc.name %||% paste0("avg_log", base.text, "FC")
  }
  # split layers are combined and matched by cell name, not index
  if (is.numeric(x = cells.1)) {
    cells.1 <- Cells(x = object)[cells.1]
  }
  if (is.numeric(x = cells.2)) {
    cells.2 <- Cells(x = object)[cells.2]
  }
  data <- GetLayerData(
    object = object,
    layer = slot,
    features = features,
    # stored order, so the layer is not reordered after subsetting
    cells = intersect(x = Cells(x = object), y = c(cells.1, cells.2))
  )
  Seurat::FoldChange(
    object = data,
    cells.1 = cells.1,
    cells.2 = cells.2,
    features = features,
    mean.fxn = mean.fxn,
    fc.name = fc.name
  )
}
