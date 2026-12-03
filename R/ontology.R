#' Find enriched ontology terms
#'
#' Run ontology term enrichment testing on differential features for each of the
#' identity classes. Runs [fgsea::fgsea()] on differential testing
#' results from each identity class.
#'
#' @param object A Seurat object.
#' @param terms Ontology term list. The name of each element in the list should
#' be an ontology term, and the list elements a vector of feature names present
#' in the assay.
#' @param group.by Name of grouping variable to use. If `NULL`, use the active
#' cell identities. Cells with a missing (`NA`) group are not tested as a
#' group of their own, and are not included in the reference group of cells
#' unless `ident.2` is supplied. At least two groups are required.
#' @param assay Name of assay to use. If `NULL`, use the default assay.
#' @param var.features Restrict the analysis to variable features. When `TRUE`
#' (the default), differential testing is performed only on the variable
#' features of the assay, so the ranked list scored by [fgsea::fgsea()] (the
#' enrichment universe) and the term gene sets are evaluated within the same
#' variable-feature space. Requires variable features to be set for the assay
#' (e.g. with [FindTopFeatures()]).
#' @param scoreType `scoreType` parameter passed to [fgsea::fgsea()].
#' Options are `"std"` (two-tailed test), `"pos"` or `"neg"` (one-tailed tests
#' for positive or negative enrichment). Default is `"pos"`.
#' @param direction Which direction of enrichment to retain. `"up"` (default)
#' keeps terms with positive NES (enriched in the identity class), `"down"`
#' keeps terms with negative NES (depleted), and `"both"` retains both and
#' orders terms by `abs(NES)`. When `scoreType` is `"pos"` or `"neg"` only
#' one direction is testable, so set `direction` accordingly: use
#' `scoreType = "neg"` or `"std"` with `direction = "down"`, and
#' `scoreType = "pos"` or `"std"` with `direction = "up"`. A warning is raised
#' for the incompatible combinations (`"pos"` with `"down"`, `"neg"` with
#' `"up"`), which return no terms.
#' @param top.n Number of top enriched terms to retain for each set of cells. If
#' NULL, retain all terms.
#' @param padj.cutoff Maximum adjusted p-value for a term to be retained.
#' @param verbose Display messages.
#' @param ... Additional arguments passed to [Seurat::FindMarkers()].
#' `logfc.threshold` and `min.pct` default to 0 so that every tested feature
#' is ranked for [fgsea::fgsea()]. If `ident.2` is not supplied, each group is
#' compared with the cells of all other (non-`NA`) groups. Features are ranked by p-value, so
#' `test.use = "roc"` is not supported.
#'
#' @importFrom SeuratObject VariableFeatures Idents DefaultAssay
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @importFrom stats setNames
#'
#' @return Returns a named list of dataframes. Each element of the list contains
#' a dataframe with the term enrichment results for an identity class.
#' @concept utilities
#' @export
EnrichedTerms <- function(
  object,
  terms,
  group.by = NULL,
  assay = NULL,
  var.features = TRUE,
  scoreType = "pos",
  direction = c("up", "down", "both"),
  top.n = NULL,
  padj.cutoff = 0.05,
  verbose = TRUE,
  ...
) {
  if (!requireNamespace(package = "Seurat", quietly = TRUE)) {
    stop("Please install Seurat: install.packages('Seurat')")
  }
  if (!requireNamespace(package = "fgsea", quietly = TRUE)) {
    stop("Please install fgsea: BiocManager::install('fgsea')")
  }
  direction <- match.arg(arg = direction)
  if (
    (identical(x = scoreType, y = "pos") && direction == "down") ||
    (identical(x = scoreType, y = "neg") && direction == "up")
  ) {
    warning(
      "scoreType = '", scoreType, "' only tests for ",
      ifelse(test = scoreType == "pos", yes = "positive", no = "negative"),
      " enrichment, so direction = '", direction, "' will return no terms. ",
      "Use scoreType = '",
      ifelse(test = direction == "down", yes = "neg", no = "pos"),
      "' or 'std' instead.",
      call. = FALSE,
      immediate. = TRUE
    )
  }

  assay <- assay %||% DefaultAssay(object = object)

  marker.args <- list(...)
  if (identical(x = marker.args[["test.use"]], y = "roc")) {
    stop(
      "test.use = 'roc' is not supported: features are ranked using ",
      "differential test p-values, which the ROC test does not return"
    )
  }
  # rank every tested feature unless the user asks FindMarkers to filter
  marker.args[["logfc.threshold"]] <- marker.args[["logfc.threshold"]] %||% 0
  marker.args[["min.pct"]] <- marker.args[["min.pct"]] %||% 0
  if (var.features) {
    var.feat <- VariableFeatures(object = object[[assay]])
    if (length(x = var.feat) == 0) {
      stop(
        "var.features = TRUE but no variable features are set for assay '",
        assay, "'. Compute variable features first (for example with ",
        "FindTopFeatures()) or set var.features = FALSE."
      )
    }
    # Restrict the analysis to variable features
    marker.args$features <- if (is.null(x = marker.args$features)) {
      var.feat
    } else {
      intersect(x = marker.args$features, y = var.feat)
    }
    terms <- lapply(
      X = terms,
      FUN = function(x) x[x %in% var.feat]
    )
  }

  # for each identity class in object, find the top terms
  if (is.null(x = group.by)) {
    cellgroups <- unique(x = Idents(object = object))
  } else {
    meta.data <- object[[]]
    if (!(group.by %in% colnames(x = meta.data))) {
      stop("group.by '", group.by, "' is not a column of the object metadata")
    }
    cellgroups <- unique(x = meta.data[[group.by]])
  }
  cellgroups <- cellgroups[!is.na(x = cellgroups)]
  if (length(x = cellgroups) < 2) {
    stop(
      "At least two cell groups are required to find enriched terms, found ",
      length(x = cellgroups)
    )
  }
  pred <- list()
  if (verbose) {
    pb <- txtProgressBar(
      min = 0,
      max = length(x = cellgroups),
      style = 3
    )
    on.exit(expr = close(con = pb), add = TRUE)
  }
  user.ident.2 <- "ident.2" %in% names(x = marker.args)
  for (i in seq_along(along.with = cellgroups)) {
    if (!user.ident.2) {
      marker.args[["ident.2"]] <- setdiff(x = cellgroups, y = cellgroups[[i]])
    }
    mk <- do.call(
      what = Seurat::FindMarkers,
      args = c(
        list(
          object = object,
          assay = assay,
          ident.1 = cellgroups[[i]],
          group.by = group.by
        ),
        marker.args
      )
    )
    ranked_list <- RankFeatures(markers = mk)

    # run fgsea
    fgsea_results <- fgsea::fgsea(
      pathways = terms,
      stats = ranked_list,
      scoreType = scoreType
    )
    fgsea_results <- switch(
      EXPR = direction,
      up = fgsea_results[fgsea_results$NES > 0, ],
      down = fgsea_results[fgsea_results$NES < 0, ],
      both = fgsea_results
    )
    fgsea_results <- fgsea_results[fgsea_results$padj < padj.cutoff, ]
    sort_score <- switch(
      EXPR = direction,
      up = fgsea_results$NES,
      down = -fgsea_results$NES,
      both = abs(x = fgsea_results$NES)
    )
    fgsea_results <- fgsea_results[order(
      sort_score,
      fgsea_results$padj,
      decreasing = c(TRUE, FALSE)
    ), ]
    if (!is.null(x = top.n)) {
      n.use <- min(nrow(x = fgsea_results), top.n)
      fgsea_results <- fgsea_results[seq_len(length.out = n.use), ]
    }
    pred[[as.character(cellgroups[i])]] <- fgsea_results
    if (verbose) {
      setTxtProgressBar(pb, i)
    }
  }
  return(pred)
}

# Build a named ranked statistic vector for fgsea from a FindMarkers result.
# The score for each feature is sign(avg_log2FC) * -log10(p_val), so that
# strongly up-regulated features get large positive scores and strongly
# down-regulated features get large negative scores. A p-value of exactly zero
# produces an infinite score; these features are placed just beyond the most
# extreme finite score of the same sign, ordered by avg_log2FC, so they do not
# share one tied value. Features with a missing p-value or fold change are
# removed with a warning.
# @param markers A data frame of differential test results with columns
#   `avg_log2FC` and `p_val` and feature names as row names (as returned by
#   [Seurat::FindMarkers()]).
# @return A named numeric vector of ranking statistics.
RankFeatures <- function(markers) {
  if (is.null(x = markers$p_val) || is.null(x = markers$avg_log2FC)) {
    stop(
      "Differential test results must contain 'p_val' and 'avg_log2FC' ",
      "columns to rank features"
    )
  }
  fc <- markers$avg_log2FC
  rank_score <- sign(x = fc) * -log10(x = markers$p_val)
  # a p-value of zero with no fold change has no direction (0 * Inf is NaN)
  rank_score[which(x = fc == 0 & markers$p_val == 0)] <- 0
  ranked_list <- setNames(object = rank_score, nm = rownames(x = markers))
  # fgsea requires every statistic to be a number
  missing.stat <- is.na(x = ranked_list)
  if (any(missing.stat)) {
    warning(
      "Removing ", sum(missing.stat), " features with a missing p-value or ",
      "fold change from the ranked list",
      call. = FALSE
    )
    ranked_list <- ranked_list[!missing.stat]
    fc <- fc[!missing.stat]
  }
  finite_scores <- ranked_list[is.finite(x = ranked_list)]
  pos_cap <- max(c(finite_scores, 0))
  neg_cap <- min(c(finite_scores, 0))
  # step between consecutive p = 0 features: small enough not to change the
  # scale of the ranking, large enough to separate them
  step <- 1e-6 * max(1, abs(x = c(pos_cap, neg_cap)))
  pos_inf <- which(x = ranked_list == Inf)
  neg_inf <- which(x = ranked_list == -Inf)
  # larger fold changes rank further from zero
  ranked_list[pos_inf] <- pos_cap +
    step * rank(x = fc[pos_inf], ties.method = "average")
  ranked_list[neg_inf] <- neg_cap -
    step * rank(x = -fc[neg_inf], ties.method = "average")
  return(ranked_list)
}
