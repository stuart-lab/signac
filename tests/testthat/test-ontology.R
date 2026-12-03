test_that("RankFeatures caps infinite scores at the correct sign", {
  # avg_log2FC sign * -log10(p_val); p_val == 0 gives an infinite score
  markers <- data.frame(
    avg_log2FC = c(2, -2, 1, -1, 0.5),
    p_val = c(0, 0, 1e-10, 1e-5, 0.5),
    row.names = c("UP_INF", "DOWN_INF", "UP", "DOWN", "NS")
  )
  rl <- RankFeatures(markers = markers)

  # no infinite (or NaN) values remain
  expect_false(any(is.infinite(x = rl)))
  expect_false(any(is.nan(x = rl)))

  # finite scores are unchanged
  expect_equal(rl[["UP"]], 10)
  expect_equal(rl[["DOWN"]], -5)

  # +Inf placed just above the maximum finite score, -Inf just below the
  # minimum finite score
  expect_gt(rl[["UP_INF"]], 10)
  expect_equal(rl[["UP_INF"]], 10, tolerance = 1e-4)
  expect_lt(rl[["DOWN_INF"]], -5)
  expect_equal(rl[["DOWN_INF"]], -5, tolerance = 1e-4)

  # the strongly down-regulated (p = 0) feature stays at the BOTTOM, not the
  # top: the previous implementation moved it to the maximum
  expect_equal(unname(rl[["DOWN_INF"]]), min(rl))
  expect_equal(unname(rl[["UP_INF"]]), max(rl))
  expect_lt(rl[["DOWN_INF"]], rl[["NS"]])
  expect_lt(rl[["DOWN_INF"]], rl[["UP"]])

  # names are preserved
  expect_setequal(names(x = rl), rownames(x = markers))
})

test_that("RankFeatures breaks ties between p = 0 features by fold change", {
  markers <- data.frame(
    avg_log2FC = c(1, 3, 2, -1, -3, -2, 0.5, -0.5, 0),
    p_val = c(0, 0, 0, 0, 0, 0, 1e-20, 1e-8, 0),
    row.names = c("u1", "u3", "u2", "d1", "d3", "d2", "up", "down", "zero")
  )
  rl <- RankFeatures(markers = markers)
  expect_false(anyNA(x = rl))
  expect_false(any(is.infinite(x = rl)))
  # p = 0 features get distinct scores
  expect_false(anyDuplicated(x = rl[c("u1", "u2", "u3", "d1", "d2", "d3")]) > 0)
  # ordered by fold change, beyond every finite score of the same sign
  expect_equal(
    object = names(x = sort(x = rl, decreasing = TRUE)),
    expected = c("u3", "u2", "u1", "up", "zero", "down", "d1", "d2", "d3")
  )
  # the finite scores are unchanged
  expect_equal(rl[["up"]], 20)
  expect_equal(rl[["down"]], -8)
  # a p = 0 feature with no fold change has no direction
  expect_equal(rl[["zero"]], 0)
})

test_that("RankFeatures leaves finite scores untouched", {
  markers <- data.frame(
    avg_log2FC = c(1, -1),
    p_val = c(0.01, 0.01),
    row.names = c("a", "b")
  )
  rl <- RankFeatures(markers = markers)
  expect_equal(unname(rl), c(2, -2))
})

test_that("RankFeatures handles an all-infinite ranking without NaN", {
  markers <- data.frame(
    avg_log2FC = c(1, -1),
    p_val = c(0, 0),
    row.names = c("u", "d")
  )
  rl <- RankFeatures(markers = markers)
  expect_false(any(is.infinite(x = rl)))
  expect_false(any(is.nan(x = rl)))
  expect_gt(rl[["u"]], rl[["d"]])
})

# Minimal Seurat object with clear differential structure for EnrichedTerms.
make_ontology_object <- function(variable = paste0("g", 1:50)) {
  set.seed(1)
  ng <- 200
  nc <- 80
  counts <- matrix(
    data = rpois(n = ng * nc, lambda = 3), nrow = ng,
    dimnames = list(paste0("g", 1:ng), paste0("c", 1:nc))
  )
  grp <- rep(x = c("A", "B"), each = nc / 2)
  # g1-20 strongly up in group A
  counts[1:20, grp == "A"] <- counts[1:20, grp == "A"] + 40L
  obj <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(counts, sparse = TRUE))
  obj$grp <- grp
  obj <- Seurat::NormalizeData(object = obj, verbose = FALSE)
  SeuratObject::VariableFeatures(object = obj) <- variable
  obj
}

test_that("EnrichedTerms errors clearly when no variable features are set", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object(variable = character(0))
  terms <- list(T_up = paste0("g", 1:15))
  expect_error(
    EnrichedTerms(
      object = obj, terms = terms, group.by = "grp",
      var.features = TRUE, verbose = FALSE
    ),
    "no variable features"
  )
})

test_that("EnrichedTerms detects an enriched term within the variable set", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  # T_up: up-regulated genes (all variable); T_bg: background genes
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  res <- suppressWarnings(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp", direction = "up",
    var.features = TRUE, verbose = FALSE,
    logfc.threshold = 0, min.pct = 0
  ))
  expect_type(res, "list")
  expect_true("A" %in% names(res))
  # the up-regulated term is recovered as enriched in group A
  expect_true("T_up" %in% res[["A"]]$pathway)
  expect_true(all(res[["A"]]$NES > 0))
})

test_that("EnrichedTerms merges a user-supplied features argument", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  # passing `features` via ... alongside var.features = TRUE must intersect
  # rather than raise an argument-conflict error in FindMarkers
  res <- suppressWarnings(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp", direction = "up",
    var.features = TRUE, verbose = FALSE,
    features = paste0("g", 1:30),
    logfc.threshold = 0, min.pct = 0
  ))
  expect_type(res, "list")
  expect_true("T_up" %in% res[["A"]]$pathway)
})

test_that("EnrichedTerms runs with var.features = FALSE (full universe)", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object(variable = character(0))
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  res <- suppressWarnings(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp", direction = "up",
    var.features = FALSE, verbose = FALSE,
    logfc.threshold = 0, min.pct = 0
  ))
  expect_type(res, "list")
  expect_true("A" %in% names(res))
})

# Muffle fgsea's "ties in the preranked stats" warning, which is expected for
# the small simulated dataset and is not what these tests check
muffle_ties <- function(expr) {
  withCallingHandlers(
    expr = expr,
    warning = function(w) {
      if (grepl(pattern = "ties in the preranked stats", x = conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

test_that("EnrichedTerms padj.cutoff controls which terms are retained", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  n.terms <- function(x) sum(sapply(X = x, FUN = nrow))
  loose <- muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp",
    padj.cutoff = 1, verbose = FALSE
  ))
  strict <- muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp",
    padj.cutoff = 1e-12, verbose = FALSE
  ))
  expect_gt(n.terms(loose), n.terms(strict))
  expect_equal(n.terms(strict), 0)
})

test_that("EnrichedTerms warns when scoreType and direction are incompatible", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  # a one-tailed positive test can never yield negative NES terms
  expect_warning(
    res <- muffle_ties(EnrichedTerms(
      object = obj, terms = terms, group.by = "grp",
      scoreType = "pos", direction = "down", padj.cutoff = 1,
      verbose = FALSE, logfc.threshold = 0, min.pct = 0
    )),
    "will return no terms"
  )
  expect_equal(sum(sapply(X = res, FUN = nrow)), 0)
  expect_warning(
    muffle_ties(EnrichedTerms(
      object = obj, terms = terms, group.by = "grp",
      scoreType = "neg", direction = "up", padj.cutoff = 1,
      verbose = FALSE, logfc.threshold = 0, min.pct = 0
    )),
    "will return no terms"
  )
  # compatible combinations do not raise this warning
  expect_no_warning(
    muffle_ties(EnrichedTerms(
      object = obj, terms = terms, group.by = "grp",
      scoreType = "pos", direction = "up", padj.cutoff = 1,
      verbose = FALSE, logfc.threshold = 0, min.pct = 0
    ))
  )
})

test_that("EnrichedTerms does not pre-filter the ranked list by default", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 30:50))
  find.markers <- Seurat::FindMarkers
  received <- list()
  local_mocked_bindings(
    FindMarkers = function(...) {
      args <- list(...)
      # record only the call from EnrichedTerms, not the assay re-dispatch
      if (inherits(x = args$object, what = "Seurat")) {
        received[[length(x = received) + 1]] <<- args
      }
      find.markers(...)
    },
    .package = "Seurat"
  )
  # FindMarkers' default logfc.threshold and min.pct would filter features
  # before ranking
  muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp", padj.cutoff = 1,
    verbose = FALSE
  ))
  expect_length(received, 2)
  for (args in received) {
    expect_identical(args$logfc.threshold, 0)
    expect_identical(args$min.pct, 0)
  }

  # user-supplied thresholds are passed through unchanged
  received <- list()
  muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp", padj.cutoff = 1,
    verbose = FALSE, logfc.threshold = 0.5, min.pct = 0.2
  ))
  expect_length(received, 2)
  for (args in received) {
    expect_identical(args$logfc.threshold, 0.5)
    expect_identical(args$min.pct, 0.2)
  }
})

test_that("EnrichedTerms leaves cells without a group out of the reference", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  obj$grp.na <- obj$grp
  obj$grp.na[c(1, 50)] <- NA
  find.markers <- Seurat::FindMarkers
  received <- list()
  local_mocked_bindings(
    FindMarkers = function(...) {
      args <- list(...)
      if (inherits(x = args$object, what = "Seurat")) {
        received[[length(x = received) + 1]] <<- args
      }
      find.markers(...)
    },
    .package = "Seurat"
  )
  muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp.na", padj.cutoff = 1,
    verbose = FALSE
  ))
  expect_length(received, 2)
  ident.2 <- vapply(
    X = received, FUN = function(x) as.character(x = x$ident.2),
    FUN.VALUE = character(1)
  )
  expect_equal(object = ident.2, expected = c("B", "A"))
})

test_that("RankFeatures removes features with a missing statistic", {
  markers <- data.frame(
    avg_log2FC = c(1, -1, 2, NA),
    p_val = c(0.01, NA, 0.001, 0.01),
    row.names = c("a", "b", "c", "d")
  )
  # fgsea fails when any statistic is NA
  expect_warning(
    rl <- RankFeatures(markers = markers),
    regexp = "Removing 2 features"
  )
  expect_equal(object = rl, expected = c(a = 2, c = 3))

  # p = 0 features are still placed beyond the finite scores
  markers <- data.frame(
    avg_log2FC = c(1, 2, -1),
    p_val = c(0.01, 0, NA),
    row.names = c("a", "b", "c")
  )
  expect_warning(rl <- RankFeatures(markers = markers), regexp = "Removing 1")
  expect_named(object = rl, expected = c("a", "b"))
  expect_gt(rl[["b"]], rl[["a"]])
  expect_true(all(is.finite(x = rl)))

  # a NaN statistic is treated as missing
  markers <- data.frame(
    avg_log2FC = c(1, -1, 2, NaN, 0),
    p_val = c(0.01, NaN, 0.001, 0.01, 0),
    row.names = c("a", "b", "c", "d", "e")
  )
  expect_warning(
    rl <- RankFeatures(markers = markers),
    regexp = "Removing 2 features"
  )
  # p = 0 with no fold change has no direction and is kept with a score of 0
  expect_equal(object = rl, expected = c(a = 2, c = 3, e = 0))
})

test_that("RankFeatures errors on results without p-values", {
  # columns returned by FindMarkers(test.use = "roc")
  markers <- data.frame(
    myAUC = c(0.9, 0.2), avg_diff = c(1, -1), power = c(0.8, 0.6),
    avg_log2FC = c(1, -1), pct.1 = c(0.5, 0.1), pct.2 = c(0.1, 0.5),
    row.names = c("a", "b")
  )
  expect_error(RankFeatures(markers = markers), regexp = "'p_val'")
})

test_that("EnrichedTerms checks the cell groups", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  obj$one <- "x"
  # with verbose = TRUE, the check must come before the progress bar
  for (verbose in c(TRUE, FALSE)) {
    expect_error(
      EnrichedTerms(
        object = obj, terms = terms, group.by = "one", verbose = verbose
      ),
      regexp = "At least two cell groups are required"
    )
  }
  expect_error(
    EnrichedTerms(
      object = obj, terms = terms, group.by = "missing", verbose = FALSE
    ),
    regexp = "group.by 'missing' is not a column"
  )
  expect_error(
    EnrichedTerms(
      object = obj, terms = terms, group.by = "grp", verbose = FALSE,
      test.use = "roc"
    ),
    regexp = "test.use = 'roc' is not supported"
  )
})

test_that("EnrichedTerms skips cells without a group", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  obj$grp.na <- obj$grp
  obj$grp.na[c(1, 50)] <- NA
  res <- muffle_ties(EnrichedTerms(
    object = obj, terms = terms, group.by = "grp.na", padj.cutoff = 1,
    verbose = FALSE
  ))
  expect_named(object = res, expected = c("A", "B"))
  expect_true("T_up" %in% res[["A"]]$pathway)
})

test_that("EnrichedTerms closes its progress bar", {
  skip_on_cran()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("fgsea")
  obj <- make_ontology_object()
  terms <- list(T_up = paste0("g", 1:15), T_bg = paste0("g", 100:140))
  out.file <- tempfile(fileext = ".txt")
  on.exit(expr = unlink(x = out.file), add = TRUE)
  sink(file = out.file)
  res <- tryCatch(
    expr = muffle_ties(EnrichedTerms(
      object = obj, terms = terms, group.by = "grp", padj.cutoff = 1,
      verbose = TRUE
    )),
    finally = sink()
  )
  out <- readChar(con = out.file, nchars = file.size(out.file))
  expect_named(object = res, expected = c("A", "B"))
  expect_true(grepl(pattern = "100%", x = out))
  # closing a style 3 progress bar ends its line
  expect_true(endsWith(x = out, suffix = "\n"))
})
