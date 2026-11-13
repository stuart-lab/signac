library(GenomicRanges)
library(SeuratObject)
library(Matrix)

pwm <- readRDS("../testdata/pwm_2motifs.rds")
genome.fasta <- system.file("extdata", "chr1_start.fa", package = "Signac")
genome <- Rsamtools::FaFile(genome.fasta)

# ReadPWM ----------------------------------------------------------------------

test_that("ReadPWM works", {
  skip_if_not_installed("TFBSTools")
  result <- ReadPWM("../testdata/pwm_dir")
  expect_s4_class(result, "PWMatrixList")
  expect_equal(length(result), 2)
  expect_true(all(c("AHR", "ALX1") %in% names(result)))
  expect_equal(TFBSTools::ID(result[["AHR"]]), "AHR.H14CORE.0.P.B")
  expect_equal(nrow(TFBSTools::Matrix(result[["AHR"]])), 4)
  expect_equal(ncol(TFBSTools::Matrix(result[["AHR"]])), 10)
  expect_equal(ncol(TFBSTools::Matrix(result[["ALX1"]])), 20)
})

test_that("ReadPWM short_names FALSE works", {
  skip_if_not_installed("TFBSTools")
  result <- ReadPWM("../testdata/pwm_dir", short_names = FALSE)
  expect_true(all(
    c("AHR.H14CORE.0.P.B", "ALX1.H14CORE.0.SM.B") %in% names(result)
  ))
})

test_that("ReadPWM handles duplicated motif names", {
  skip_if_not_installed("TFBSTools")
  pwm_dir <- file.path(tempdir(), "dup_pwm")
  dir.create(pwm_dir, showWarnings = FALSE)
  on.exit(unlink(pwm_dir, recursive = TRUE))
  mat <- c("0.1 0.2 0.3 0.4", "0.4 0.3 0.2 0.1")
  # written so that file order does not match quality order
  writeLines(c(">AHR.H14CORE.1.P.A", mat), file.path(pwm_dir, "a.pwm"))
  writeLines(c(">AHR.H14CORE.0.P.B", mat), file.path(pwm_dir, "b.pwm"))
  writeLines(c(">AHR.H14CORE.0.P.A", mat), file.path(pwm_dir, "c.pwm"))
  writeLines(c(">ALX1.H14CORE.0.SM.B", mat), file.path(pwm_dir, "d.pwm"))

  all_motifs <- ReadPWM(pwm_dir)
  expect_equal(length(all_motifs), 4)
  expect_equal(names(all_motifs), c("AHR", "AHR.1", "AHR.2", "ALX1"))

  best <- ReadPWM(pwm_dir, keep = "best")
  expect_equal(names(best), c("AHR", "ALX1"))
  # quality letter takes precedence over model index
  expect_equal(TFBSTools::ID(best[["AHR"]]), "AHR.H14CORE.0.P.A")

  # short_names = FALSE gives unique names, so nothing is dropped
  expect_equal(length(ReadPWM(pwm_dir, short_names = FALSE, keep = "best")), 4)
})

# ReadJASPAR -------------------------------------------------------------------

test_that("ReadJASPAR works", {
  skip_if_not_installed("TFBSTools")
  result <- ReadJASPAR("../testdata/test_jaspar.txt")
  expect_s4_class(result, "PWMatrixList")
  expect_equal(length(result), 2)
  expect_true(all(c("Arnt", "PAX6") %in% names(result)))
  expect_equal(TFBSTools::ID(result[["Arnt"]]), "MA0004.1")
  expect_equal(nrow(TFBSTools::Matrix(result[["Arnt"]])), 4)
  expect_equal(ncol(TFBSTools::Matrix(result[["Arnt"]])), 6)
  expect_equal(ncol(TFBSTools::Matrix(result[["PAX6"]])), 14)
})

test_that("ReadJASPAR short_names FALSE works", {
  skip_if_not_installed("TFBSTools")
  result <- ReadJASPAR("../testdata/test_jaspar.txt", short_names = FALSE)
  expect_equal(names(result), c("MA0004.1", "MA0069.1"))
})

test_that("ReadJASPAR derives the name from the ID when no TF name is given", {
  skip_if_not_installed("TFBSTools")
  jaspar <- tempfile()
  on.exit(unlink(jaspar))
  writeLines(c(
    ">MA0004.1",
    "A [ 4 19 0 ]", "C [ 16 0 20 ]", "G [ 0 1 0 ]", "T [ 0 0 0 ]"
  ), jaspar)
  expect_equal(names(ReadJASPAR(jaspar)), "MA0004")
  expect_equal(names(ReadJASPAR(jaspar, short_names = FALSE)), "MA0004.1")
})

test_that("ReadJASPAR handles HOCOMOCO-format motifs", {
  skip_if_not_installed("TFBSTools")
  # HOCOMOCO PFMs distributed in JASPAR format: no TF name field, no
  # nucleotide labels or brackets, and quality encoded in the motif ID
  all_motifs <- ReadJASPAR("../testdata/test_hocomoco.txt")
  expect_s4_class(all_motifs, "PWMatrixList")
  expect_equal(names(all_motifs), c("ALX3", "ALX3.1", "ALX4", "ALX4.1"))
  expect_equal(TFBSTools::ID(all_motifs[["ALX3"]]), "ALX3.H14CORE.0.SM.B")
  expect_equal(ncol(TFBSTools::Matrix(all_motifs[["ALX3"]])), 12)
  expect_equal(ncol(TFBSTools::Matrix(all_motifs[["ALX3.1"]])), 20)

  best <- ReadJASPAR(
    "../testdata/test_hocomoco.txt", keep = "best", mode = "hocomoco"
  )
  expect_equal(names(best), c("ALX3", "ALX4"))
  expect_equal(TFBSTools::ID(best[["ALX3"]]), "ALX3.H14CORE.0.SM.B")
  expect_equal(TFBSTools::ID(best[["ALX4"]]), "ALX4.H14CORE.0.S.B")

  # full IDs are unique, so nothing is dropped
  expect_equal(
    length(ReadJASPAR(
      "../testdata/test_hocomoco.txt", short_names = FALSE, keep = "best",
      mode = "hocomoco"
    )),
    4
  )
})

test_that("HOCOMOCO motif IDs are parsed", {
  ids <- c(
    "AHR_HUMAN.H11MO.0.B",  # HOCOMOCO v11: four fields, no source field
    "AHR_HUMAN.H11MO.1.A",
    "ALX3.H14CORE.0.SM.B",  # HOCOMOCO v14: five fields
    "ALX3.H14CORE.1.S.B",
    "GATA6",                # no quality information
    "ALX3.H14CORE.0.P"      # trailing source letter, not a quality rating
  )
  parsed <- Signac:::ParseMotifID(ids, mode = "hocomoco")
  expect_equal(
    parsed$name,
    c("AHR_HUMAN", "AHR_HUMAN", "ALX3", "ALX3", "GATA6", "ALX3")
  )
  # quality ratings run A-D only, so a trailing source abbreviation is not
  # mistaken for a quality rating
  expect_equal(parsed$ranked, c(rep(TRUE, 4), FALSE, FALSE))

  rank <- Signac:::MotifQuality(ids, names = ids, mode = "hocomoco")
  # quality letter outranks model index, for both HOCOMOCO ID formats
  expect_lt(rank[[2]], rank[[1]])
  expect_lt(rank[[3]], rank[[4]])
  # IDs with no quality information rank last
  expect_gt(rank[[5]], rank[[1]])
  expect_gt(rank[[6]], rank[[1]])
})

test_that("JASPAR motif IDs are parsed", {
  ids <- c("MA1104.2", "MA1104.1", "GATA6", "ALX3.H14CORE.0.SM.B")
  parsed <- Signac:::ParseMotifID(ids, mode = "jaspar")
  expect_equal(parsed$name, c("MA1104", "MA1104", "GATA6", "ALX3"))
  # HOCOMOCO IDs carry no version, so they are not ranked in jaspar mode
  expect_equal(parsed$ranked, c(TRUE, TRUE, FALSE, FALSE))

  rank <- Signac:::MotifQuality(ids, names = ids, mode = "jaspar")
  # higher JASPAR version wins
  expect_lt(rank[[1]], rank[[2]])
  expect_gt(rank[[3]], rank[[1]])
})

test_that("MotifQuality handles empty input", {
  expect_equal(
    Signac:::MotifQuality(character(0), names = character(0)), integer(0)
  )
})

test_that("MotifQuality warns when the mode yields no quality information", {
  # duplicated names, but no quality information to choose between them
  expect_warning(
    Signac:::MotifQuality(
      ids = c("ALX3.H14CORE.0.SM.B", "ALX3.H14CORE.1.S.B"),
      names = c("ALX3", "ALX3"),
      mode = "jaspar"
    ),
    "No motif quality information"
  )
  # no duplicated names, so no choice has to be made and no warning is given
  expect_silent(
    Signac:::MotifQuality(
      ids = c("ALX3.H14CORE.0.SM.B", "ALX4.H14CORE.0.S.B"),
      names = c("ALX3", "ALX4"),
      mode = "jaspar"
    )
  )
})

test_that("ReadJASPAR mode selects the ranking convention", {
  skip_if_not_installed("TFBSTools")
  f <- "../testdata/test_hocomoco.txt"
  best <- ReadJASPAR(f, keep = "best", mode = "hocomoco")
  expect_equal(names(best), c("ALX3", "ALX4"))
  expect_equal(TFBSTools::ID(best[["ALX3"]]), "ALX3.H14CORE.0.SM.B")

  # HOCOMOCO IDs carry no JASPAR version, so the default mode cannot rank
  # them and warns rather than silently keeping the first of each name
  expect_warning(
    best_jaspar <- ReadJASPAR(f, keep = "best"),
    "No motif quality information"
  )
  expect_equal(names(best_jaspar), c("ALX3", "ALX4"))
})

test_that("ReadJASPAR ranks HOCOMOCO quality letter above model index", {
  skip_if_not_installed("TFBSTools")
  hocomoco <- tempfile()
  on.exit(unlink(hocomoco))
  # written so that file order does not match quality order
  writeLines(c(
    ">ALX3.H14CORE.0.P.C", "4 19 0", "16 0 20", "0 1 0", "0 0 0",
    ">ALX3.H14CORE.1.P.A", "1 2 3", "3 2 1", "1 1 1", "2 2 2"
  ), hocomoco)
  best <- ReadJASPAR(hocomoco, keep = "best", mode = "hocomoco")
  expect_equal(names(best), "ALX3")
  expect_equal(TFBSTools::ID(best[["ALX3"]]), "ALX3.H14CORE.1.P.A")
})

test_that("ReadJASPAR handles duplicated TF names", {
  skip_if_not_installed("TFBSTools")
  jaspar <- tempfile()
  on.exit(unlink(jaspar))
  # written so that file order does not match version order
  writeLines(c(
    ">MA0004.1\tArnt",
    "A [ 4 19 0 ]", "C [ 16 0 20 ]", "G [ 0 1 0 ]", "T [ 0 0 0 ]",
    ">MA0004.2\tArnt",
    "A [ 1 2 3 ]", "C [ 3 2 1 ]", "G [ 1 1 1 ]", "T [ 2 2 2 ]",
    ">MA0069.1\tPAX6",
    "A [ 2 2 4 ]", "C [ 4 2 26 ]", "G [ 4 0 1 ]", "T [ 33 39 12 ]"
  ), jaspar)

  all_motifs <- ReadJASPAR(jaspar)
  expect_equal(length(all_motifs), 3)
  expect_equal(names(all_motifs), c("Arnt", "Arnt.1", "PAX6"))

  best <- ReadJASPAR(jaspar, keep = "best")
  expect_equal(names(best), c("Arnt", "PAX6"))
  expect_equal(TFBSTools::ID(best[["Arnt"]]), "MA0004.2")
})

test_that("ReadJASPAR errors on malformed input", {
  skip_if_not_installed("TFBSTools")
  bad_file <- tempfile()
  writeLines(c(">BAD_MOTIF", "0.1 0.2 0.3 0.4", "0.4 0.3 0.2 0.1"), bad_file)
  expect_error(ReadJASPAR(bad_file), "expected 4")
  unlink(bad_file)
})

# AddMotifs --------------------------------------------------------------------

test_that("AddMotifs works", {
  skip_on_cran()
  skip_if_not_installed("motifmatchr")
  expect_warning(motif <- AddMotifs(
    atac_small[["peaks"]], genome, pwm, verbose = FALSE
  ))
  expect_equal(dim(Motifs(motif)), c(100, 2))
})

test_that("AddMotifs works with fakechr", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fragments <- CreateFragmentObject(fpath)
  features <- suppressWarnings(c(
    granges(atac_small),
    GRanges(seqnames = "fake_chr", ranges = IRanges(start = 1, end = 1000))
  ))
  mat <- FeatureMatrix(
    object = fragments, features = features,
    keep_all_features = TRUE, fragtk = FALSE, verbose = FALSE
  )
  expect_warning(object <- CreateGRangesAssay(
    counts = mat, fragments = fragments, verbose = FALSE
  ))
  skip_on_cran()
  skip_if_not_installed("motifmatchr")
  motif <- suppressWarnings(AddMotifs(
    granges(object)[1:20], genome, pwm, verbose = FALSE
  ))
  expect_equal(dim(motif), c(20, 2))
  test <- SetAssayData(
    object = object, layer = "motifs", new.data = motif, verbose = FALSE
  )
  expect_equal(dim(Motifs(test)), c(20, 2))
})

test_that("AddMotifs Assay/StdAssay errors", {
  expect_error(
    AddMotifs(
      object = SeuratObject::CreateAssayObject(
        counts = as(matrix(0, 3, 3,
          dimnames = list(c("a", "b", "c"), c("x", "y", "z"))), "CsparseMatrix")
      ),
      genome = "fake",
      pfm = list()
    ),
    regexp = "standard Assay"
  )
  expect_error(
    AddMotifs(
      object = SeuratObject::CreateAssay5Object(
        counts = as(matrix(0, 3, 3,
          dimnames = list(c("a", "b", "c"), c("x", "y", "z"))), "CsparseMatrix")
      ),
      genome = "fake",
      pfm = list()
    ),
    regexp = "Assay5"
  )
})

# CreateMotifMatrix ------------------------------------------------------------

test_that("CreateMotifMatrix works", {
  skip_on_cran()
  skip_if_not_installed("motifmatchr")
  motif.matrix <- suppressWarnings(CreateMotifMatrix(
    features = granges(atac_small), pwm = pwm, genome = genome
  ))
  expect_equal(dim(motif.matrix), c(100, 2))
})

# ConvertMotifID ---------------------------------------------------------------

test_that("ConvertMotifID converts via name <-> ID", {
  motif.names <- c(id1 = "TF1", id2 = "TF2", id3 = "TF3")
  expect_equal(ConvertMotifID(motif.names, name = "TF1"), "id1")
  expect_equal(
    unname(ConvertMotifID(motif.names, id = c("id1", "id2"))),
    c("TF1", "TF2")
  )
})

test_that("ConvertMotifID validates input", {
  motif.names <- c(id1 = "TF1")
  expect_error(
    ConvertMotifID(motif.names, name = "TF1", id = "id1"),
    regexp = "either name or ID"
  )
  expect_error(ConvertMotifID(motif.names), regexp = "Supply vector")
})

test_that("ConvertMotifID Motif object dispatches", {
  mat <- matrix(
    0, nrow = 4, ncol = 2,
    dimnames = list(c("p1", "p2", "p3", "p4"), c("M1", "M2"))
  )
  m <- CreateMotifObject(data = mat)
  m@motif.names <- list(M1 = "TF1", M2 = "TF2")
  expect_equal(ConvertMotifID(m, name = "TF1"), "M1")
})

test_that("ConvertMotifID Assay errors", {
  a <- SeuratObject::CreateAssayObject(
    counts = matrix(0, 3, 3,
      dimnames = list(c("a", "b", "c"), c("x", "y", "z")))
  )
  expect_error(ConvertMotifID(a), regexp = "standard Assay")
})

test_that("ConvertMotifID GRangesAssay with motifs works", {
  skip_if_not_installed("TFBSTools")
  obj <- atac_small[["peaks"]]
  nrow_data <- nrow(obj)
  pwm <- list(
    M1 = TFBSTools::PWMatrix(
      ID = "M1", name = "TF1",
      profileMatrix = matrix(rnorm(16), 4, 4,
        dimnames = list(c("A", "C", "G", "T"), NULL))
    )
  )
  motif_data <- as(
    matrix(0, nrow_data, 1, dimnames = list(rownames(obj), "M1")),
    "CsparseMatrix"
  )
  m <- CreateMotifObject(
    data = motif_data, pwm = pwm, motif.names = list(M1 = "TF1")
  )
  Motifs(obj) <- m
  expect_equal(unname(ConvertMotifID(obj, name = "TF1")), "M1")
})

# MotifPlot --------------------------------------------------------------------

test_that("MotifPlot errors on non-GRangesAssay", {
  # MotifPlot checks for ggseqlogo before checking the assay class, so the
  # GRangesAssay error is only reachable when ggseqlogo is installed
  skip_if_not_installed("ggseqlogo")
  obj <- atac_small
  obj[["normal"]] <- SeuratObject::CreateAssay5Object(
    counts = as(matrix(0, 3, ncol(atac_small),
      dimnames = list(c("a", "b", "c"), colnames(atac_small))), "CsparseMatrix")
  )
  expect_error(
    MotifPlot(obj, motifs = "M1", assay = "normal"),
    regexp = "GRangesAssay"
  )
})

test_that("MotifPlot gives informative error for missing motifs", {
  skip_if_not_installed("ggseqlogo")
  skip_if_not_installed("TFBSTools")
  ids <- c("MA0030.1", "MA0031.1")
  names(pwm) <- ids
  npeak <- nrow(atac_small[["peaks"]])
  set.seed(1)
  mat <- as(
    matrix(
      sample(c(0, 1), npeak * 2, replace = TRUE), ncol = 2,
      dimnames = list(rownames(atac_small[["peaks"]]), ids)
    ),
    "CsparseMatrix"
  )
  motif <- CreateMotifObject(data = mat, pwm = pwm)
  obj <- atac_small
  obj[["peaks"]] <- SetAssayData(
    object = obj[["peaks"]], layer = "motifs", new.data = motif
  )
  # a present motif still plots (by ID and by name)
  expect_s3_class(
    MotifPlot(obj, motifs = "MA0030.1", assay = "peaks"), "ggplot"
  )
  expect_s3_class(
    MotifPlot(obj, motifs = "FOXF2", assay = "peaks"), "ggplot"
  )
  # a partially-missing request warns and plots the motifs that were found
  expect_warning(
    p <- MotifPlot(obj, motifs = c("MA0030.1", "NOPE"), assay = "peaks"),
    regexp = "NOPE"
  )
  expect_s3_class(p, "ggplot")
  # an all-missing request errors, not the opaque ggseqlogo error
  expect_error(
    MotifPlot(obj, motifs = c("NOPE", "NOPE2"), assay = "peaks"),
    regexp = "None of the requested motifs"
  )
})

# GetMotifData / SetMotifData --------------------------------------------------

test_that("GetMotifData returns the underlying matrix", {
  set.seed(42)
  mat <- matrix(
    sample(c(0, 1), 30, replace = TRUE), nrow = 10,
    dimnames = list(paste0("p", 1:10), c("M1", "M2", "M3"))
  )
  m <- CreateMotifObject(data = mat)
  d <- GetMotifData(m, slot = "data")
  expect_s4_class(d, "CsparseMatrix")
  expect_equal(dim(d), dim(mat))
  expect_equal(rownames(d), rownames(mat))
  expect_equal(colnames(d), colnames(mat))
  expect_equal(as.vector(as.matrix(d)), as.vector(mat))
})

test_that("SetMotifData Seurat dispatches", {
  skip_if_not_installed("TFBSTools")
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  motif_data <- as(
    matrix(1, nrow_data, 1,
      dimnames = list(rownames(obj[["peaks"]]), "M1")),
    "CsparseMatrix"
  )
  m <- CreateMotifObject(data = motif_data)
  Motifs(obj) <- m
  new_data <- motif_data
  new_data[1, 1] <- 5
  obj <- SetMotifData(obj, slot = "data", new.data = new_data)
  expect_equal(GetMotifData(obj, slot = "data")[1, 1], 5)
})

# FindMotifs -------------------------------------------------------------------

test_that("FindMotifs errors on non-ChromatinAssay5", {
  obj <- atac_small
  obj[["normal"]] <- SeuratObject::CreateAssay5Object(
    counts = as(matrix(0, 3, ncol(atac_small),
      dimnames = list(c("a", "b", "c"), colnames(atac_small))), "CsparseMatrix")
  )
  DefaultAssay(obj) <- "normal"
  expect_error(
    FindMotifs(obj, features = c("a", "b"), verbose = FALSE),
    regexp = "Cannot run FindMotifs"
  )
})

test_that("FindMotifs returns enrichment data.frame for each motif", {
  skip_if_not_installed("TFBSTools")
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  set.seed(1)
  motif_data <- sparseMatrix(
    i = sample(1:nrow_data, 50, replace = TRUE),
    j = sample(1:5, 50, replace = TRUE),
    x = 1,
    dims = c(nrow_data, 5),
    dimnames = list(rownames(obj[["peaks"]]), paste0("M", 1:5))
  )
  motif_data <- (motif_data > 0) * 1
  motif_data <- as(motif_data, "CsparseMatrix")
  pwm <- lapply(1:5, function(i) {
    TFBSTools::PWMatrix(
      ID = paste0("M", i), name = paste0("TF", i),
      profileMatrix = matrix(rnorm(16), 4, 4,
        dimnames = list(c("A", "C", "G", "T"), NULL))
    )
  })
  names(pwm) <- paste0("M", 1:5)
  motif_obj <- CreateMotifObject(
    data = motif_data, pwm = pwm,
    motif.names = setNames(as.list(paste0("TF", 1:5)), paste0("M", 1:5))
  )
  Motifs(obj) <- motif_obj
  features <- head(rownames(obj[["peaks"]]), 20)
  background <- setdiff(rownames(obj[["peaks"]]), features)[1:30]
  res <- FindMotifs(
    object = obj, features = features,
    background = background, verbose = FALSE
  )
  expect_s3_class(res, "data.frame")
  # one row per motif in the matrix
  expect_equal(nrow(res), 5)
  # standard enrichment columns
  expect_true(all(c("motif", "fold.enrichment", "pvalue", "p.adjust") %in%
    colnames(res)))
  # p-values are well-formed probabilities
  expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
})

test_that("CreateMotifObject populates motif.names from a named PWM list", {
  motif.matrix <- matrix(
    data = sample(x = c(0, 1), size = 20, replace = TRUE), ncol = 2
  )
  rownames(x = motif.matrix) <- paste0("feature", 1:10)
  colnames(x = motif.matrix) <- c("MA1", "MA2")
  pwm <- list(MA1 = matrix(0, 4, 4), MA2 = matrix(0, 4, 4))

  mo <- CreateMotifObject(data = motif.matrix, pwm = pwm, motif.names = NULL)
  names.stored <- GetMotifData(object = mo, slot = "motif.names")
  expect_length(names.stored, 2)
  expect_equal(names(x = names.stored), c("MA1", "MA2"))
  expect_equal(unlist(x = names.stored, use.names = FALSE), c("MA1", "MA2"))

  # ConvertMotifID can now round-trip
  expect_equal(ConvertMotifID(object = mo, id = "MA1"), "MA1")

  # no pwm at all still yields an empty (but valid) slot
  mo.nopwm <- CreateMotifObject(data = motif.matrix)
  expect_length(GetMotifData(object = mo.nopwm, slot = "motif.names"), 0)
})

test_that("FindMotifs works when motif.names come from the PWM list", {
  # this combination previously failed with
  # "arguments imply differing number of rows: 3, 0"
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  set.seed(1)
  motif_data <- sparseMatrix(
    i = sample(1:nrow_data, 60, replace = TRUE),
    j = sample(1:3, 60, replace = TRUE),
    x = 1,
    dims = c(nrow_data, 3),
    dimnames = list(rownames(obj[["peaks"]]), paste0("M", 1:3))
  )
  motif_data <- as((motif_data > 0) * 1, "CsparseMatrix")
  pwm <- setNames(
    object = lapply(X = 1:3, FUN = function(i) matrix(0, 4, 4)),
    nm = paste0("M", 1:3)
  )
  Motifs(obj) <- CreateMotifObject(
    data = motif_data, pwm = pwm, motif.names = NULL
  )
  features <- head(rownames(obj[["peaks"]]), 20)
  background <- setdiff(rownames(obj[["peaks"]]), features)[1:40]
  res <- FindMotifs(
    object = obj, features = features, background = background, verbose = FALSE
  )
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 3)
  expect_equal(sort(res$motif.name), paste0("M", 1:3))
  expect_false(anyNA(res$motif.name))
})

test_that("FindMotifs falls back to motif IDs when no motif names are stored", {
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  set.seed(1)
  motif_data <- sparseMatrix(
    i = sample(1:nrow_data, 60, replace = TRUE),
    j = sample(1:3, 60, replace = TRUE),
    x = 1,
    dims = c(nrow_data, 3),
    dimnames = list(rownames(obj[["peaks"]]), paste0("M", 1:3))
  )
  motif_data <- as((motif_data > 0) * 1, "CsparseMatrix")
  # no PWMs and no motif.names: the motif.names slot is empty
  Motifs(obj) <- CreateMotifObject(data = motif_data)
  expect_length(GetMotifData(object = Motifs(obj), slot = "motif.names"), 0)
  features <- head(rownames(obj[["peaks"]]), 20)
  background <- setdiff(rownames(obj[["peaks"]]), features)
  res <- FindMotifs(
    object = obj, features = features, background = background,
    verbose = FALSE
  )
  expect_equal(nrow(res), 3)
  expect_equal(res$motif.name, res$motif)

  # names stored for only some motifs: the others fall back to their ID
  motif.obj <- Motifs(obj)
  motif.obj@motif.names <- list(M3 = "three", M1 = NA)
  Motifs(obj) <- motif.obj
  res <- FindMotifs(
    object = obj, features = features, background = background,
    verbose = FALSE
  )
  expect_equal(
    res$motif.name,
    unname(c(M1 = "M1", M2 = "M2", M3 = "three")[res$motif])
  )
})

test_that("FindMotifs default background uses the requested assay", {
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  set.seed(1)
  motif_data <- sparseMatrix(
    i = sample(1:nrow_data, 60, replace = TRUE),
    j = sample(1:3, 60, replace = TRUE),
    x = 1,
    dims = c(nrow_data, 3),
    dimnames = list(rownames(obj[["peaks"]]), paste0("M", 1:3))
  )
  motif_data <- as((motif_data > 0) * 1, "CsparseMatrix")
  # store motif names so this test only depends on the background lookup
  motif.obj <- CreateMotifObject(data = motif_data)
  motif.obj@motif.names <- list(M1 = "one", M2 = "two", M3 = "three")
  Motifs(obj) <- motif.obj
  features <- head(rownames(obj[["peaks"]]), 20)
  expected <- FindMotifs(
    object = obj, features = features,
    background = rownames(obj[["peaks"]]), verbose = FALSE
  )
  # the default assay is not the assay being tested: background = NULL must
  # use the peaks of the requested assay, not the RNA features
  DefaultAssay(obj) <- "RNA"
  expect_no_warning(
    res <- FindMotifs(
      object = obj, features = features, assay = "peaks",
      background = NULL, verbose = FALSE
    )
  )
  expect_equal(res, expected)
  expect_equal(
    res$motif.name,
    unname(c(M1 = "one", M2 = "two", M3 = "three")[res$motif])
  )
  # every peak in the assay was used as background
  expect_equal(
    unname(res$background),
    unname(colSums(motif_data)[res$motif])
  )
})

test_that("Motif meta.data is validated and subset per motif", {
  motif.matrix <- matrix(
    data = sample(x = c(0, 1), size = 30, replace = TRUE), ncol = 3
  )
  rownames(x = motif.matrix) <- paste0("feature", 1:10)
  colnames(x = motif.matrix) <- paste0("M", 1:3)
  md <- data.frame(
    tf = c("TFA", "TFB", "TFC"), row.names = paste0("M", 1:3)
  )
  mo <- CreateMotifObject(data = motif.matrix, meta.data = md)
  expect_equal(nrow(GetMotifData(object = mo, slot = "meta.data")), 3)

  # subsetting motifs carries the matching metadata rows
  sub <- subset(x = mo, motifs = c("M1", "M3"))
  expect_equal(
    rownames(GetMotifData(object = sub, slot = "meta.data")), c("M1", "M3")
  )
  expect_equal(GetMotifData(object = sub, slot = "meta.data")$tf,
               c("TFA", "TFC"))

  # metadata that does not match the motifs is rejected
  bad <- data.frame(tf = "x", row.names = "not_a_motif")
  expect_error(
    CreateMotifObject(data = motif.matrix, meta.data = bad),
    regexp = "inconsistent"
  )
})

test_that("FindMotifs warns on missing query features", {
  skip_if_not_installed("TFBSTools")
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  motif_data <- as(
    matrix(1, nrow_data, 2,
      dimnames = list(rownames(obj[["peaks"]]), c("M1", "M2"))),
    "CsparseMatrix"
  )
  motif_obj <- CreateMotifObject(
    data = motif_data,
    pwm = list(
      M1 = TFBSTools::PWMatrix(ID = "M1", name = "TF1",
        profileMatrix = matrix(rnorm(16), 4, 4,
          dimnames = list(c("A", "C", "G", "T"), NULL))),
      M2 = TFBSTools::PWMatrix(ID = "M2", name = "TF2",
        profileMatrix = matrix(rnorm(16), 4, 4,
          dimnames = list(c("A", "C", "G", "T"), NULL)))
    ),
    motif.names = list(M1 = "TF1", M2 = "TF2")
  )
  Motifs(obj) <- motif_obj
  bg <- tail(rownames(obj[["peaks"]]), 30)
  features <- c(head(rownames(obj[["peaks"]]), 15), "ZZZNotFeature")
  expect_warning(
    FindMotifs(
      object = obj, features = features,
      background = bg, verbose = FALSE
    ),
    regexp = "not in the motif matrix"
  )
})

test_that("FindMotifs errors on zero query features", {
  skip_if_not_installed("TFBSTools")
  obj <- atac_small
  nrow_data <- nrow(obj[["peaks"]])
  motif_data <- as(
    matrix(1, nrow_data, 2,
      dimnames = list(rownames(obj[["peaks"]]), c("M1", "M2"))),
    "CsparseMatrix"
  )
  motif_obj <- CreateMotifObject(
    data = motif_data,
    pwm = list(
      M1 = TFBSTools::PWMatrix(ID = "M1", name = "TF1",
        profileMatrix = matrix(rnorm(16), 4, 4,
          dimnames = list(c("A", "C", "G", "T"), NULL))),
      M2 = TFBSTools::PWMatrix(ID = "M2", name = "TF2",
        profileMatrix = matrix(rnorm(16), 4, 4,
          dimnames = list(c("A", "C", "G", "T"), NULL)))
    ),
    motif.names = list(M1 = "TF1", M2 = "TF2")
  )
  Motifs(obj) <- motif_obj
  expect_error(
    suppressWarnings(FindMotifs(
      object = obj, features = "NotAFeature",
      background = head(rownames(obj[["peaks"]]), 30), verbose = FALSE
    )),
    regexp = "No query features"
  )
})


# Build a ChromatinAssay5 with a synthetic motif matrix (no motifmatchr /
# TFBSTools dependency) so FindMotifs can be tested in CI.
make_motif_object <- function(hits) {
  # hits: named list of motif -> character vector of features with the motif
  obj <- atac_small
  peaks <- obj[["peaks"]]
  feats <- rownames(x = peaks)
  motif.ids <- names(x = hits)
  mat <- Matrix::Matrix(
    data = 0, nrow = length(x = feats), ncol = length(x = motif.ids),
    sparse = TRUE, dimnames = list(feats, motif.ids)
  )
  for (m in motif.ids) {
    mat[hits[[m]], m] <- 1
  }
  motif.obj <- CreateMotifObject(
    data = mat,
    pwm = setNames(as.list(motif.ids), motif.ids),
    motif.names = setNames(as.list(motif.ids), motif.ids)
  )
  peaks <- SetAssayData(
    object = peaks, layer = "motifs", new.data = motif.obj, verbose = FALSE
  )
  # meta features required by the automatic (matched) background selection
  peaks[["GC.percent"]] <- setNames(
    seq(40, 60, length.out = length(x = feats)), feats
  )
  peaks[["count"]] <- setNames(
    Matrix::rowSums(x = GetAssayData(object = peaks, layer = "counts")), feats
  )
  obj[["peaks"]] <- peaks
  obj
}

test_that("CreateMotifMatrix pads missing features with all-zero rows", {
  m <- Matrix::Matrix(
    data = c(1, 0, 1, 0, 1, 0), nrow = 2, byrow = TRUE, sparse = TRUE
  )
  rownames(m) <- c("chr1:1-100", "chr1:200-300")
  colnames(m) <- c("MA1", "MA2", "MA3")
  feature_order <- c("chr1:1-100", "chrZ:1-100", "chr1:200-300")

  out <- PadMissingFeatures(
    motif.matrix = m,
    feature_order = feature_order,
    missing.features = "chrZ:1-100"
  )

  expect_equal(dim(out), c(3, 3))
  # original feature order is restored
  expect_equal(rownames(out), feature_order)
  # the missing feature carries NO motif hits (the bug planted a spurious 1)
  expect_equal(sum(out["chrZ:1-100", ]), 0)
  # scored features are unchanged
  expect_equal(as.numeric(out["chr1:1-100", ]), c(1, 0, 1))
  expect_equal(as.numeric(out["chr1:200-300", ]), c(0, 1, 0))

  # works for (and preserves) a logical match matrix
  out.lgl <- PadMissingFeatures(
    motif.matrix = as(m > 0, "lgCMatrix"),
    feature_order = feature_order,
    missing.features = "chrZ:1-100"
  )
  expect_equal(sum(out.lgl["chrZ:1-100", ]), 0)
  expect_true(is(out.lgl, "lsparseMatrix"))
})

test_that("PadMissingFeatures keeps a matrix for a single motif", {
  m <- Matrix::sparseMatrix(
    i = c(1, 2), j = c(1, 1), x = 1, dims = c(2, 1),
    dimnames = list(c("chr1:1-100", "chr1:200-300"), "MA1")
  )
  feature_order <- c("chr1:1-100", "chrZ:1-100", "chr1:200-300")
  out <- PadMissingFeatures(
    motif.matrix = m,
    feature_order = feature_order,
    missing.features = "chrZ:1-100"
  )
  # previously the single column was dropped to a numeric vector
  expect_true(is(out, "sparseMatrix"))
  expect_equal(dim(out), c(3, 1))
  expect_equal(rownames(out), feature_order)
  expect_equal(colnames(out), "MA1")
  expect_equal(as.numeric(out[, 1]), c(1, 0, 1))
})

test_that("FindMotifs computes valid hypergeometric enrichment p-values", {
  feats <- rownames(x = atac_small[["peaks"]])
  query <- feats[1:20]
  bg <- setdiff(x = feats, y = query) # disjoint background of 80
  # ENRICHED: 15/20 query and 3/80 background; FLAT: spread evenly
  obj <- suppressWarnings(make_motif_object(hits = list(
    ENRICHED = c(query[1:15], bg[1:3]),
    FLAT = feats[seq(1, length(x = feats), by = 4)]
  )))

  res <- suppressWarnings(FindMotifs(
    object = obj, features = query, background = bg, verbose = FALSE
  ))

  # p-values are valid probabilities
  expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
  expect_false(any(is.nan(x = res$pvalue)))
  expect_gt(res["ENRICHED", "pvalue"], 0)

  # exact match to a one-sided Fisher's exact test on the 2x2 table
  # query: 15 hit / 5 miss ; background: 3 hit / 77 miss
  tab <- matrix(data = c(15, 3, 5, 77), nrow = 2)
  expect_equal(
    object = res["ENRICHED", "pvalue"],
    expected = fisher.test(x = tab, alternative = "greater")$p.value
  )

  # enriched motif is significant; flat motif is not
  expect_lt(res["ENRICHED", "pvalue"], 1e-5)
  expect_gt(res["FLAT", "pvalue"], 0.05)
  expect_gt(res["ENRICHED", "fold.enrichment"], res["FLAT", "fold.enrichment"])
})

test_that("FindMotifs p-value is invariant to background containing the query", {
  feats <- rownames(x = atac_small[["peaks"]])
  query <- feats[1:20]
  bg <- setdiff(x = feats, y = query)
  obj <- suppressWarnings(make_motif_object(hits = list(
    ENRICHED = c(query[1:15], bg[1:3]),
    FLAT = feats[seq(1, length(x = feats), by = 4)]
  )))

  # background disjoint from query vs. a superset that contains the query
  res.disjoint <- suppressWarnings(FindMotifs(
    object = obj, features = query, background = bg, verbose = FALSE
  ))
  res.superset <- suppressWarnings(FindMotifs(
    object = obj, features = query, background = feats, verbose = FALSE
  ))
  # the union population is identical, so the p-value must match
  expect_equal(
    object = res.disjoint["ENRICHED", "pvalue"],
    expected = res.superset["ENRICHED", "pvalue"]
  )
})

test_that("FindMotifs returns finite p-values when query exceeds background", {
  feats <- rownames(x = atac_small[["peaks"]])
  obj <- suppressWarnings(make_motif_object(hits = list(
    M1 = feats[1:40],
    M2 = feats[20:44]
  )))
  # query (70) larger than the disjoint background (30)
  query <- feats[1:70]
  bg <- feats[71:100]
  res <- suppressWarnings(FindMotifs(
    object = obj, features = query, background = bg, verbose = FALSE
  ))
  expect_false(any(is.nan(x = res$pvalue)))
  expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
})
