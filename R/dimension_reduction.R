#' @include generics.R
#'
NULL

#' Calculate the Jaccard index between two matrices
#'
#' Finds the Jaccard similarity between rows of the two matrices. Note that
#' the matrices must be binary, and any rows with zero total counts will result
#' in an NaN entry that could cause problems in downstream analyses.
#'
#' This will calculate the raw Jaccard index, without normalizing for the
#' expected similarity between cells due to differences in sequencing depth.
#'
#' @param x The first matrix
#' @param y The second matrix
#'
#' @importFrom Matrix tcrossprod rowSums
#' @return Returns a matrix
#'
#' @export
#' @concept dimension_reduction
#' @examples
#' x <- matrix(data = sample(c(0, 1), size = 25, replace = TRUE), ncol = 5)
#' Jaccard(x = x, y = x)
Jaccard <- function(x, y) {
  if (any(x > 1) || any(y > 1)) {
    warning("Matrices contain values greater than 1.
            Please binarize matrices before running Jaccard")
  }
  intersection <- as.matrix(x = tcrossprod(x = x, y = y))
  # size of the union: |x_i| + |y_j| - |x_i & y_j|
  union.counts <- outer(X = rowSums(x = x), Y = rowSums(x = y), FUN = "+")
  union.counts <- union.counts - intersection
  jaccard.matrix <- intersection / union.counts
  return(jaccard.matrix)
}

#' @param assay Which assay to use. If NULL, use the default assay
#' @param n Number of singular values to compute
#' @param reduction.key Key for dimension reduction object
#' @param scale.max Clipping value for cell embeddings.
#' Default (NULL) is no clipping.
#' @param scale.embeddings Scale cell embeddings within each component to
#' mean 0 and SD 1 (default TRUE).
#' @param tol Tolerance (tol) parameter for [RSpectra::svds()].
#' Larger values speed up convergence due to greater amount of allowed error.
#' @param pca Run PCA. Setting this option to TRUE will perform implicit scaling
#' and centering of the input matrix to enable memory-efficient computation of
#' the principal components.
#' @param verbose Print messages
#' @param materialize Write on-disk BPCells matrix to a new file before
#' running SVD. Default is FALSE.
#' @param materialize.dir Directory to write the matrix to. Default (NULL) is a
#' temporary directory that is deleted after the SVD.
#' @param overwrite Overwrite `materialize.dir` if it exists. Default is FALSE.
#'
#' @importFrom RSpectra svds
#' @importFrom SeuratObject CreateDimReducObject
#' @importFrom sparseMatrixStats rowVars
#' @importFrom methods as is
#' @importMethodsFrom Matrix t
#'
#' @rdname RunSVD
#' @export
#' @concept dimension_reduction
#' @examples
#' x <- matrix(data = rnorm(100), ncol = 10)
#' RunSVD(x)
RunSVD.default <- function(
  object,
  assay = NULL,
  n = 50,
  scale.embeddings = !pca,
  pca = FALSE,
  reduction.key = ifelse(pca, "PCA_", "LSI_"),
  scale.max = NULL,
  verbose = TRUE,
  tol = 1e-05,
  materialize = FALSE,
  materialize.dir = NULL,
  overwrite = FALSE,
  ...
) {
  if (is.null(x = rownames(x = object))) {
    rownames(x = object) <- seq_len(length.out = nrow(x = object))
  }
  if (is.null(x = colnames(x = object))) {
    colnames(x = object) <- seq_len(length.out = ncol(x = object))
  }
  # svds requires k < min(dim(A)), and A is t(object), so n is bounded by both
  # the number of cells and the number of features
  n <- min(n, ncol(x = object) - 1, nrow(x = object) - 1)
  if (n < 1) {
    stop(
      "Cannot compute components: the input matrix has ",
      nrow(x = object), " features and ", ncol(x = object), " cells. ",
      "At least two of each are required."
    )
  }

  # write the on-disk matrix to one file before the SVD
  on.disk <- inherits(x = object, what = "IterableMatrix")
  if (isTRUE(x = materialize) && on.disk) {
    mat.dir <- materialize.dir %||% tempfile(pattern = "runsvd_")
    if (is.null(x = materialize.dir)) {
      on.exit(expr = unlink(x = mat.dir, recursive = TRUE), add = TRUE)
    }
    if (verbose) {
      message("Writing matrix to ", mat.dir)
    }
    object <- BPCells::write_matrix_dir(
      mat = object, dir = mat.dir, compress = FALSE, overwrite = overwrite
    )
  }

  opts <- list("tol" = tol)
  if (pca) {
    if (verbose) {
      message("Running PCA")
    }
    # data needs to be standardized
    if (inherits(x = object, what = "IterableMatrix")) {
      s <- BPCells::matrix_stats(object, row_stats = "variance")
      r_means <- s$row_stats["mean", ]
      r_vars <- s$row_stats["variance", ]
    } else {
      if (!is.matrix(x = object) && !inherits(x = object, what = "dgCMatrix")) {
        object <- if (is(object = object, class2 = "denseMatrix")) {
          as.matrix(x = object)
        } else {
          as(object = object, Class = "CsparseMatrix")
        }
      }
      r_means <- rowMeans(x = object)
      r_vars <- rowVars(x = object)
    }
    # constant features cannot be scaled. Rounding error can give a constant
    # non-zero row a tiny variance (~1e-30), so compare with the mean
    keep.var <- !is.na(x = r_vars) & r_vars > 1e-12 * r_means^2
    if (!all(keep.var)) {
      if (sum(keep.var) == 0) {
        stop("None of the requested features have any variance")
      }
      warning(
        "Removing ", sum(!keep.var), " features with zero variance",
        call. = FALSE, immediate. = TRUE
      )
      object <- object[keep.var, , drop = FALSE]
      n <- min(n, nrow(x = object) - 1)
      if (n < 1) {
        stop(
          "Cannot compute components: only ", nrow(x = object),
          " feature(s) with non-zero variance remain. ",
          "At least two are required."
        )
      }
      r_vars <- r_vars[keep.var]
      r_means <- r_means[keep.var]
    }
    if (inherits(x = object, what = "IterableMatrix")) {
      # opts params in BPCells:::svds.IterableMatrix not implemented
      object <- (object - r_means) / sqrt(r_vars)
    } else {
      opts <- c(opts, list("center" = TRUE, "scale" = TRUE))
    }
  } else {
    if (verbose) {
      message("Running SVD")
    }
  }

  components <- svds(A = t(x = object), k = n, opts = opts)
  feature.loadings <- components$v
  obs.scale <- sqrt(x = max(1, ncol(x = object) - 1))
  if (isTRUE(x = opts$scale)) {
    sdev <- components$d
    singular.values <- components$d * obs.scale
  } else {
    sdev <- components$d / obs.scale
    singular.values <- components$d
  }
  if (pca) {
    cell.embeddings <- components$u %*%
      diag(x = singular.values, nrow = n, ncol = n)
  } else {
    cell.embeddings <- components$u
  }
  if (scale.embeddings) {
    if (verbose) {
      message("Scaling cell embeddings")
    }
    embed.mean <- apply(X = cell.embeddings, MARGIN = 2, FUN = mean)
    embed.sd <- apply(X = cell.embeddings, MARGIN = 2, FUN = sd)
    # a degenerate component has zero SD
    zero.sd <- !is.finite(x = embed.sd) | embed.sd == 0
    if (any(zero.sd)) {
      warning(
        "Component(s) ", paste(which(x = zero.sd), collapse = ", "),
        " have zero standard deviation and were left unscaled",
        call. = FALSE, immediate. = TRUE
      )
      embed.sd[zero.sd] <- 1
    }
    norm.embeddings <- t((t(cell.embeddings) - embed.mean) / embed.sd)
  } else {
    norm.embeddings <- cell.embeddings
  }
  if (!is.null(x = scale.max)) {
    norm.embeddings[norm.embeddings > scale.max] <- scale.max
    norm.embeddings[norm.embeddings < -scale.max] <- -scale.max
  }
  rownames(x = feature.loadings) <- rownames(x = object)
  colnames(x = feature.loadings) <- paste0(
    reduction.key, seq_len(length.out = n)
  )
  rownames(x = norm.embeddings) <- colnames(x = object)
  colnames(x = norm.embeddings) <- paste0(
    reduction.key, seq_len(length.out = n)
  )
  reduction.data <- CreateDimReducObject(
    embeddings = norm.embeddings,
    loadings = feature.loadings,
    assay = assay,
    stdev = sdev,
    key = reduction.key,
    misc = components
  )
  return(reduction.data)
}

# Select and validate features for RunSVD (adapted from Seurat's internal PrepDR5)
#' @importFrom SeuratObject VariableFeatures
PrepDR5 <- function(
  object,
  features = NULL,
  layer = "scale.data",
  verbose = TRUE
) {
  layer <- MatchLayers(object = object, layer = layer[1L])
  features <- features %||% VariableFeatures(object = object)
  if (!length(x = features)) {
    stop(
      "No variable features, run FindVariableFeatures()",
      " or provide a vector of features",
      call. = FALSE
    )
  }
  # combine split layers (eg data.1, data.2 from RunTFIDF after merge())
  data.use <- GetLayerData(object = object, layer = layer, features = features)
  features <- features[!is.na(x = features)]
  features.missing <- setdiff(x = features, y = rownames(x = data.use))
  features.available <- features[features %in% rownames(x = data.use)]
  if (length(x = features.missing) > 0 && isTRUE(x = verbose)) {
    warning(
      "The following ",
      length(x = features.missing),
      " features requested are not present in the ",
      paste(layer, collapse = ", "),
      " layer; running reduction without them: ",
      paste(features.missing, collapse = ", "),
      call. = FALSE,
      immediate. = TRUE
    )
  }
  if (!length(x = features.available)) {
    stop(
      "None of the requested features are present in the ",
      paste(layer, collapse = ", "),
      " layer",
      call. = FALSE
    )
  }
  data.use <- data.use[features.available, , drop = FALSE]
  if (is(data.use, "IterableMatrix")) {
    features.var <- BPCells::matrix_stats(
      matrix = data.use, row_stats = "variance"
    )$row_stats["variance", ]
  } else {
    features.var <- rowVars(x = data.use)
  }
  # features containing NA, NaN or Inf values have NA/NaN variance
  has.var <- !is.na(x = features.var)
  features.na <- features.available[!has.var]
  features.zero <- unique(x = features.available[has.var & features.var <= 0])
  features.keep <- features.available[has.var & features.var > 0]
  if (length(x = features.na) > 0 && isTRUE(x = verbose)) {
    warning(
      "The following ",
      length(x = features.na),
      " features requested contain missing or non-finite values;",
      " running reduction without them: ",
      paste(features.na, collapse = ", "),
      call. = FALSE,
      immediate. = TRUE
    )
  }
  if (!length(x = features.keep)) {
    stop(
      "None of the requested features have any variance",
      if (length(x = features.na) > 0) {
        paste0(
          " (", length(x = features.na),
          " features contain missing or non-finite values)"
        )
      },
      call. = FALSE
    )
  }
  if (length(x = features.zero) > 0 && isTRUE(x = verbose)) {
    warning(
      "The following ",
      length(x = features.zero),
      " features requested have zero variance;",
      " running reduction without them: ",
      paste(features.zero, collapse = ", "),
      call. = FALSE,
      immediate. = TRUE
    )
  }
  data.use <- data.use[features.keep, , drop = FALSE]
  return(data.use)
}

#' @param features Which features to use. If NULL, use variable features
#'
#' @rdname RunSVD
#' @export
#' @concept dimension_reduction
#' @method RunSVD StdAssay
#' @examples
#' RunSVD(atac_small[["peaks"]], features = rownames(atac_small))
RunSVD.StdAssay <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  pca = FALSE,
  n = 50,
  reduction.key = ifelse(pca, "PCA_", "LSI_"),
  scale.max = NULL,
  verbose = TRUE,
  ...
) {
  data.use <- PrepDR5(
    object = object,
    features = features,
    layer = layer,
    verbose = verbose
  )
  reduction.data <- RunSVD(
    object = data.use,
    assay = assay,
    pca = pca,
    n = n,
    reduction.key = reduction.key,
    scale.max = scale.max,
    verbose = verbose,
    ...
  )
  return(reduction.data)
}

#' @rdname RunSVD
#' @export
#' @concept dimension_reduction
#' @method RunSVD Assay
RunSVD.Assay <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  pca = FALSE,
  n = 50,
  reduction.key = ifelse(pca, "PCA_", "LSI_"),
  scale.max = NULL,
  verbose = TRUE,
  ...
) {
  RunSVD.StdAssay(
    object = object,
    assay = assay,
    features = features,
    layer = layer,
    n = n,
    pca = pca,
    reduction.key = reduction.key,
    scale.max = scale.max,
    verbose = verbose,
    ...
  )
}

#' @param reduction.name Name for stored dimension reduction object.
#' @param layer Name of layer to use.
#' @rdname RunSVD
#' @export
#' @concept dimension_reduction
#' @importFrom SeuratObject DefaultAssay
#' @examples
#' RunSVD(atac_small, features = rownames(atac_small))
#' @method RunSVD Seurat
RunSVD.Seurat <- function(
  object,
  assay = NULL,
  features = NULL,
  layer = "data",
  n = 50,
  pca = FALSE,
  reduction.key = ifelse(pca, "PCA_", "LSI_"),
  reduction.name = ifelse(pca, "pca", "lsi"),
  scale.max = NULL,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object = object)
  assay.data <- object[[assay]]
  reduction.data <- RunSVD(
    object = assay.data,
    assay = assay,
    features = features,
    layer = layer,
    n = n,
    pca = pca,
    reduction.key = reduction.key,
    scale.max = scale.max,
    verbose = verbose,
    ...
  )
  object[[reduction.name]] <- reduction.data
  return(object)
}
