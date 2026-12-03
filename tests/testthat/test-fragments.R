suppressWarnings(RNGversion(vstr = "3.5.3"))

count_vec <- c(
  3, 3, 4, 3, 5, 5, 3, 3, 3, 2, 1, 3, 4, 1, 1, 2, 2, 2, 3, 5,
  5, 6, 2, 1, 3, 5, 2, 3, 5, 8, 4, 5, 1, 3, 3, 3, 1, 4, 2, 2, 4,
  1, 2, 1, 2, 1, 2, 5, 1, 2, 1, 4, 2, 5, 3, 1, 2, 2, 2, 3, 3, 3,
  1, 1, 2, 3, 1, 2, 3, 1, 2, 1, 1, 1, 1, 1, 1
)

mononucleosome <- c(
  0, 1, 0, 1, 4, 0, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1,
  1, 1, 2, 1, 1, 2, 1, 1, 2, 3, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1,
  1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 2, 0, 0, 0, 0, 0, 1, 0, 1,
  0, 0, 2, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0
)

nucleosome_free <- c(
  3, 2, 4, 2, 1, 5, 2, 2, 2, 2, 1, 3, 2, 1, 1, 1, 2, 1, 1, 4,
  4, 5, 0, 0, 2, 3, 1, 2, 3, 5, 3, 5, 1, 3, 2, 2, 1, 4, 1, 1, 3,
  0, 2, 1, 1, 1, 2, 5, 1, 2, 1, 3, 1, 3, 3, 1, 2, 2, 2, 2, 2, 2,
  1, 1, 0, 2, 1, 2, 3, 0, 1, 1, 1, 1, 1, 1, 1
)

read_vec <- c(
  5, 4, 6, 4, 10, 8, 4, 7, 12, 2, 5, 5, 5, 5, 2, 6, 2, 5, 6,
  12, 10, 16, 6, 2, 4, 5, 5, 8, 10, 18, 5, 7, 2, 5, 3, 4, 2, 7,
  7, 2, 4, 1, 3, 4, 8, 1, 2, 10, 1, 4, 3, 6, 4, 11, 7, 2, 8, 3,
  7, 10, 3, 5, 2, 3, 4, 4, 1, 7, 8, 2, 2, 1, 2, 1, 4, 2, 1
)


fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
fpath_headered <- system.file(
  "extdata", "fragments_header.tsv.gz", package = "Signac"
)
cells <- colnames(x = atac_small)
names(x = cells) <- paste0("test_", cells)
frags <- CreateFragmentObject(
  path = fpath,
  cells = cells,
  verbose = FALSE,
  tolerance = 0.5
)
frags_header <- CreateFragmentObject(
  path = fpath_headered,
  cells = cells,
  verbose = FALSE,
  tolerance = 0.5
)

test_that("Fragment head method works", {
  expect_equal(
    object = head(x = frags),
    expected = structure(
      list(
        chrom = c(
          "chr1", "chr1", "chr1", "chr1", "chr1",
          "chr1"
        ),
        start = c(10168L, 77156L, 181068L, 181348L, 190824L, 267990L),
        end = c(10216L, 77221L, 181131L, 181514L, 191033L, 268023L),
        barcode = c(
          "AAACTGCTCTTCCACG-1", "AAAGATGCACGCTGTG-1",
          "AAACTGCCAGTAGGCA-1", "AAACTGCAGGCAAGCT-1",
          "AAAGATGAGACTAGGC-1", "AAACTCGAGAGGCCTA-1"
        ),
        readCount = c(2L, 1L, 1L, 1L, 3L, 1L)
      ),
      class = "data.frame", row.names = c(NA, -6L)
    )
  )
  expect_equal(
    object = head(x = frags_header),
    expected = structure(
      list(
        chrom = c(
          "chr1", "chr1", "chr1", "chr1", "chr1",
          "chr1"
        ),
        start = c(10168L, 77156L, 181068L, 181348L, 190824L, 267990L),
        end = c(10216L, 77221L, 181131L, 181514L, 191033L, 268023L),
        barcode = c(
          "AAACTGCTCTTCCACG-1", "AAAGATGCACGCTGTG-1",
          "AAACTGCCAGTAGGCA-1", "AAACTGCAGGCAAGCT-1",
          "AAAGATGAGACTAGGC-1", "AAACTCGAGAGGCCTA-1"
        ),
        readCount = c(2L, 1L, 1L, 1L, 3L, 1L)
      ),
      class = "data.frame", row.names = c(NA, -6L)
    )
  )
})

test_that("Subset fragment object works", {
  cells.use <- c("test_AAAGATGAGCGAGCTA-1", "test_AAACTGCTCCAGGTCG-1")
  subs <- subset(frags, cells = cells.use)
  expect_equal(
    object = Cells(subs),
    expected = c("test_AAACTGCTCCAGGTCG-1", "test_AAAGATGAGCGAGCTA-1")
  )
})

test_that("UpdatePath works", {
  # a non-existent path is rejected
  expect_error(
    object = UpdatePath(frags, new.path = "x"),
    regexp = "No such file"
  )
  # pointing at a file whose contents differ fails the stored MD5 check
  fpath_other <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  expect_error(
    object = UpdatePath(frags, new.path = fpath_other),
    regexp = "MD5 sum does not match"
  )
})

test_that("CountFragments works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath_headered <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  counts <- CountFragments(fragments = fpath)
  counts_headered <- CountFragments(fragments = fpath_headered)

  expect_equal(
    object = counts_headered,
    expected = counts
  )
  expect_equal(
    object = counts$frequency_count,
    expected = count_vec
  )
  expect_equal(
    object = counts$mononucleosomal,
    expected = mononucleosome
  )

  expect_equal(
    object = counts$nucleosome_free,
    expected = nucleosome_free
  )

  expect_equal(
    object = counts$reads_count,
    expected = read_vec
  )
})

test_that("ValidateCells works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath_headered <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  cells <- colnames(x = atac_small)
  names(x = cells) <- paste0("test_", cells)
  frags <- CreateFragmentObject(
    path = fpath,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )
  frags_headered <- CreateFragmentObject(
    path = fpath_headered,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )
  valid <- Signac:::ValidateCells(
    object = frags,
    verbose = FALSE,
    tolerance = 0.5
  )
  invalid <- Signac:::ValidateCells(
    object = frags,
    verbose = FALSE,
    tolerance = 0
  )
  expect_true(object = valid)
  expect_false(object = invalid)

  valid_h <- Signac:::ValidateCells(
    object = frags_headered,
    verbose = FALSE,
    tolerance = 0.5
  )
  invalid_h <- Signac:::ValidateCells(
    object = frags_headered,
    verbose = FALSE,
    tolerance = 0
  )
  expect_true(object = valid_h)
  expect_false(object = invalid_h)
})

test_that("ValidateCells does not pass trivially for one cell", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, validate.fragments = FALSE, verbose = FALSE
  )
  real <- colnames(x = atac_small)[1]
  # one absent barcode: find_n was 0 at tolerance 0.5, so any barcode passed
  expect_false(
    Signac:::ValidateCells(
      object = frags, cells = "NOT_A_CELL", tolerance = 0.5, verbose = FALSE
    )
  )
  expect_true(
    Signac:::ValidateCells(
      object = frags, cells = real, tolerance = 0.5, verbose = FALSE
    )
  )
  # even with full tolerance at least one cell must be found
  expect_false(
    Signac:::ValidateCells(
      object = frags, cells = "NOT_A_CELL", tolerance = 1, verbose = FALSE
    )
  )
})

test_that("ValidateCells checks tolerance and max.lines", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, validate.fragments = FALSE, verbose = FALSE
  )
  real <- colnames(x = atac_small)[1]
  expect_error(
    object = Signac:::ValidateCells(
      object = frags, cells = real, tolerance = NA, verbose = FALSE
    ),
    regexp = "tolerance"
  )
  expect_error(
    object = Signac:::ValidateCells(
      object = frags, cells = real, max.lines = -1, verbose = FALSE
    ),
    regexp = "max.lines"
  )
  expect_error(
    object = Signac:::ValidateCells(
      object = frags, cells = real, max.lines = 10.5, verbose = FALSE
    ),
    regexp = "max.lines"
  )
})

test_that("ValidateCells counts duplicated barcodes once", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  frags <- CreateFragmentObject(
    path = fpath, validate.fragments = FALSE, verbose = FALSE
  )
  real <- colnames(x = atac_small)[1]
  # two unique barcodes, one present: passes at tolerance 0.5. Without
  # deduplication 2 of the 4 entries had to be found, which is impossible
  expect_true(
    Signac:::ValidateCells(
      object = frags, cells = c(real, real, real, "NOT_A_CELL"),
      tolerance = 0.5, verbose = FALSE
    )
  )
})

test_that("ValidateHash works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath_headered <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  cells <- colnames(x = atac_small)
  names(x = cells) <- paste0("test_", cells)
  frags <- CreateFragmentObject(
    path = fpath,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )
  frags_headered <- CreateFragmentObject(
    path = fpath_headered,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )

  valid <- Signac:::ValidateHash(
    object = frags,
    verbose = FALSE
  )
  expect_true(object = valid)

  valid_h <- Signac:::ValidateHash(
    object = frags_headered,
    verbose = FALSE
  )
  expect_true(object = valid_h)
})

test_that("FilterCells works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath_headered <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  tmpf <- tempfile(fileext = ".gz")
  FilterCells(
    fragments = fpath,
    cells = head(colnames(atac_small)),
    outfile = tmpf
  )
  output <- read.table(file = tmpf, stringsAsFactors = FALSE)

  file.remove(tmpf)
  FilterCells(
    fragments = fpath_headered,
    cells = head(colnames(atac_small)),
    outfile = tmpf
  )
  output_headered <- read.table(file = tmpf, stringsAsFactors = FALSE)

  expect_equal(
    object = output,
    expected = output_headered
  )

  expected <- structure(
    list(
      V1 = c(
        "chr1", "chr1", "chr1", "chr1", "chr1",
        "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
        "chr1"
      ),
      V2 = c(778433L, 778618L, 778663L, 778719L, 778737L, 778741L, 778808L,
             778853L, 778869L, 813095L, 821919L, 827477L, 827489L, 827501L),
      V3 = c(778658L, 778663L, 778796L, 778810L, 778781L, 778808L, 778844L,
             778932L, 778937L, 813174L, 822085L, 827596L, 827614L, 827560L),
      V4 = c("AAACGAACAAGCACTT-1", "AAACGAACAAGCGGTA-1", "AAACGAACAAGCGGTA-1",
             "AAACGAAAGGAAGAAC-1", "AAACGAAAGTCGACCC-1", "AAACGAACAAGCGGTA-1",
             "AAACGAACAAGCACTT-1", "AAACGAAAGGAAGAAC-1", "AAACGAACAAGCGGTA-1",
             "AAACGAACAAGCGGTA-1", "AAACGAAAGTCGACCC-1", "AAACGAAAGTCGACCC-1",
             "AAACGAACAAGCACTT-1", "AAACGAAAGAGAGGTA-1"),
      V5 = c(1L, 3L, 2L, 1L, 3L, 1L, 5L, 2L, 1L, 3L, 1L, 6L, 2L, 1L)
    ),
    class = "data.frame", row.names = c(NA, -14L)
  )
  expect_equal(object = output, expected = expected)
})

test_that("SplitFragments works", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  fpath_headered <- system.file(
    "extdata", "fragments_header.tsv.gz", package = "Signac"
  )
  cells <- colnames(x = atac_small)
  names(x = cells) <- cells
  frags <- CreateFragmentObject(
    path = fpath,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )
  frags_headered <- CreateFragmentObject(
    path = fpath,
    cells = cells,
    verbose = FALSE,
    validate.fragments = FALSE
  )
  Fragments(atac_small) <- frags
  SplitFragments(
    object = atac_small,
    assay = "peaks",
    group.by = "cluster",
    outdir = tempdir()
  )
  of1 <- paste0(tempdir(), .Platform$file.sep, "1.bed")
  of2 <- paste0(tempdir(), .Platform$file.sep, "2.bed")

  bed1 <- read.table(file = of1, sep = "\t", stringsAsFactors = FALSE)
  bed2 <- read.table(file = of2, sep = "\t", stringsAsFactors = FALSE)

  expect_equal(
    object = bed1,
    expected = structure(list(V1 = c(
      "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1"
    ), V2 = c(
      267990L, 586175L, 633984L, 633994L, 634004L,
      634005L, 634018L, 775171L, 777689L, 778403L, 778419L, 778421L,
      778433L, 778436L, 778558L, 778564L, 778575L, 778587L, 778587L,
      778592L, 778599L, 778612L, 778617L, 778618L, 778630L, 778637L,
      778637L, 778637L, 778658L, 778660L, 778660L, 778660L, 778660L,
      778661L, 778662L, 778663L, 778663L, 778680L, 778719L, 778731L,
      778736L, 778741L, 778745L, 778745L, 778747L, 778751L, 778762L,
      778768L, 778781L, 778781L, 778802L, 778808L, 778813L, 778827L,
      778836L, 778853L, 778869L, 778869L, 778874L, 778902L, 778919L,
      778927L, 779230L, 813095L, 817147L, 817247L, 817278L, 817298L,
      817308L, 817312L, 817323L, 817335L, 818777L, 821059L, 822568L,
      823344L, 825857L, 826702L, 827080L, 827282L, 827293L, 827403L,
      827408L, 827413L, 827418L, 827431L, 827484L, 827489L, 827501L,
      827511L, 827543L, 827556L, 827560L, 827566L, 827571L
    ), V3 = c(
      268023L,
      586210L, 634051L, 634068L, 634051L, 634038L, 634063L, 775241L,
      777881L, 778612L, 778613L, 778658L, 778658L, 778557L, 778618L,
      778636L, 778755L, 778612L, 778660L, 778635L, 778660L, 778684L,
      778737L, 778663L, 778735L, 778668L, 778735L, 778755L, 778745L,
      778728L, 778741L, 778761L, 778762L, 778762L, 778771L, 778796L,
      778844L, 778755L, 778810L, 778781L, 778765L, 778808L, 778772L,
      778779L, 778781L, 778808L, 778808L, 778910L, 778829L, 778848L,
      778831L, 778844L, 778963L, 778927L, 778938L, 778932L, 778937L,
      779099L, 778910L, 778943L, 778949L, 778960L, 779384L, 813174L,
      817209L, 817379L, 817418L, 817418L, 817508L, 817440L, 817368L,
      817502L, 819129L, 821302L, 822796L, 823502L, 825905L, 826789L,
      827575L, 827318L, 827348L, 827439L, 827613L, 827652L, 827505L,
      827547L, 827540L, 827614L, 827560L, 827558L, 827569L, 827607L,
      827602L, 827602L, 827801L
    ), V4 = c(
      "AAACTCGAGAGGCCTA-1", "AAAGGATCAATACTGC-1",
      "AAAGATGAGATAGGTT-1", "AAACTCGTCTTCCACG-1", "AAACTGCGTCCGCTTT-1",
      "AAAGATGCACCGTTGG-1", "AAACTGCAGATCTAAG-1", "AAACGAAGTAAACCCT-1",
      "AAAGATGTCGTTCCGT-1", "AAACTCGGTAGAAGCC-1", "AAAGATGCACCGAAAG-1",
      "AAACTGCAGATCTAAG-1", "AAACGAACAAGCACTT-1", "AAACTCGTCCTCAAGA-1",
      "AAACTCGTCACTAGGT-1", "AAACTCGGTAGAAGCC-1", "AAACTGCAGAACGTCG-1",
      "AAACGAACACCGTTGG-1", "AAACTCGTCAGGTCTA-1", "AAAGGATCAACGTCCG-1",
      "AAAGGATCAACGTCCG-1", "AAACTGCGTAGGTGAC-1", "AAAGATGTCTGGCGCA-1",
      "AAACGAACAAGCGGTA-1", "AAACTCGTCTTCCACG-1", "AAAGATGGTTTGCATG-1",
      "AAACTCGGTAGAAGCC-1", "AAAGGATAGTCGGGAT-1", "AAACTCGCAAGCACTT-1",
      "AAACTCGGTAGAAGCC-1", "AAACTGCTCCTTTGAT-1", "AAACTGCGTTCTCGAA-1",
      "AAACTGCAGAACGTCG-1", "AAAGATGTCAAGAGGC-1", "AAAGATGGTCCGTCGA-1",
      "AAACGAACAAGCGGTA-1", "AAACTGCGTTCTCGAA-1", "AAACTGCGTCGGCTGT-1",
      "AAACGAAAGGAAGAAC-1", "AAAGATGGTAGACGCA-1", "AAACTCGAGAGGCCTA-1",
      "AAACGAACAAGCGGTA-1", "AAACTCGTCCTCAAGA-1", "AAACGAACACCGTTGG-1",
      "AAAGATGTCAAGAGGC-1", "AAACTCGCAAGTGGCA-1", "AAACTGCAGAACGTCG-1",
      "AAACTCGTCTTCCACG-1", "AAACTCGGTAGAAGCC-1", "AAAGGATGTACATGGG-1",
      "AAAGGATCAACGTCCG-1", "AAACGAACAAGCACTT-1", "AAAGATGTCAAGAGGC-1",
      "AAACTGCTCCTTTGAT-1", "AAACTGCGTTAGAGAT-1", "AAACGAAAGGAAGAAC-1",
      "AAACGAACAAGCGGTA-1", "AAAGGATCAACTCGTA-1", "AAAGATGTCTGGCGCA-1",
      "AAAGGATCAATACTGC-1", "AAAGATGGTCCGTCGA-1", "AAACTGCTCCTTTGAT-1",
      "AAACTCGTCCTCAAGA-1", "AAACGAACAAGCGGTA-1", "AAACTGCTCAAGGCAG-1",
      "AAACTGCTCAAGGCAG-1", "AAACTCGAGAGGCCTA-1", "AAAGATGTCAAGAGGC-1",
      "AAAGGATCAATACTGC-1", "AAAGATGTCCACGCTT-1", "AAAGATGTCCACGCTT-1",
      "AAAGATGTCAAGAGGC-1", "AAACGAACACCGTTGG-1", "AAACTGCGTAACCCAT-1",
      "AAACTCGTCCTCAAGA-1", "AAAGGATCAACTCGTA-1", "AAAGATGGTCCGTCGA-1",
      "AAAGGATCAACGTCCG-1", "AAACTCGCAAGTGGCA-1", "AAACTCGTCCTCAAGA-1",
      "AAACGAATCGTGCTGG-1", "AAAGATGTCGTTCCGT-1", "AAACTGCTCCTTTGAT-1",
      "AAACGAATCGTGCTGG-1", "AAACTCGCAAGTGGCA-1", "AAAGATGAGAACTCCT-1",
      "AAACTCGAGAGGCCTA-1", "AAACGAACAAGCACTT-1", "AAACGAAAGAGAGGTA-1",
      "AAACTCGAGAGGCCTA-1", "AAAGATGGTAGACGCA-1", "AAAGGATAGTCGGGAT-1",
      "AAACTCGGTAGAAGCC-1", "AAACGAAGTAAACCCT-1", "AAACTGCTCAAGGCAG-1"
    ), V5 = c(
      1L, 2L, 5L, 1L, 5L, 2L, 3L, 1L, 4L, 3L, 2L, 3L, 1L,
      4L, 2L, 3L, 1L, 1L, 2L, 4L, 1L, 1L, 1L, 3L, 2L, 1L, 5L, 2L, 3L,
      2L, 2L, 3L, 1L, 3L, 2L, 2L, 1L, 2L, 1L, 6L, 1L, 1L, 1L, 1L, 3L,
      1L, 1L, 2L, 2L, 2L, 1L, 5L, 2L, 1L, 3L, 2L, 1L, 2L, 1L, 1L, 1L,
      1L, 3L, 3L, 1L, 2L, 2L, 2L, 1L, 5L, 2L, 1L, 2L, 2L, 1L, 2L, 4L,
      1L, 1L, 1L, 1L, 1L, 2L, 1L, 1L, 2L, 2L, 2L, 1L, 2L, 1L, 2L, 1L,
      1L, 1L
    )), class = "data.frame", row.names = c(NA, -95L))
  )

  expect_equal(
    object = bed2,
    expected = structure(list(V1 = c(
      "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1",
      "chr1", "chr1", "chr1", "chr1"
    ), V2 = c(
      10168L, 77156L, 181068L,
      181348L, 190824L, 586180L, 586197L, 605580L, 629910L, 634004L,
      634023L, 778274L, 778309L, 778357L, 778385L, 778400L, 778403L,
      778414L, 778419L, 778420L, 778423L, 778424L, 778436L, 778446L,
      778446L, 778451L, 778565L, 778582L, 778593L, 778593L, 778602L,
      778602L, 778608L, 778612L, 778612L, 778615L, 778624L, 778626L,
      778637L, 778637L, 778655L, 778658L, 778659L, 778660L, 778660L,
      778660L, 778662L, 778663L, 778668L, 778678L, 778695L, 778696L,
      778712L, 778719L, 778737L, 778745L, 778745L, 778745L, 778755L,
      778758L, 778768L, 778784L, 778806L, 778853L, 778869L, 778888L,
      778889L, 778895L, 778907L, 778910L, 811333L, 817069L, 817264L,
      817265L, 817330L, 817332L, 817344L, 820527L, 820681L, 821919L,
      826722L, 827070L, 827275L, 827278L, 827280L, 827300L, 827306L,
      827306L, 827360L, 827405L, 827428L, 827477L, 827500L, 827500L,
      827501L, 827512L, 827516L, 827528L, 827543L, 827568L, 827568L,
      827579L, 827581L, 827591L, 827719L
    ), V3 = c(
      10216L, 77221L, 181131L,
      181514L, 191033L, 586231L, 586234L, 605805L, 629978L, 634039L,
      634052L, 778637L, 778637L, 778660L, 778582L, 778592L, 778612L,
      778593L, 778667L, 778654L, 778613L, 778637L, 778613L, 778609L,
      778637L, 778592L, 778602L, 778624L, 778644L, 778719L, 778712L,
      778781L, 778668L, 778655L, 778674L, 778655L, 778662L, 778660L,
      778661L, 778784L, 778745L, 778726L, 778762L, 778735L, 778745L,
      778766L, 778712L, 778755L, 778750L, 778747L, 778764L, 778808L,
      778758L, 778868L, 778781L, 778776L, 778781L, 778810L, 778827L,
      778853L, 778827L, 778823L, 778850L, 778948L, 778942L, 778948L,
      778949L, 779097L, 778948L, 778965L, 811504L, 817349L, 817344L,
      817349L, 817377L, 817408L, 817478L, 820684L, 820854L, 822085L,
      826961L, 827132L, 827564L, 827556L, 827338L, 827553L, 827348L,
      827360L, 827607L, 827501L, 827500L, 827596L, 827540L, 827561L,
      827568L, 827602L, 827569L, 827562L, 827617L, 827612L, 827619L,
      827648L, 827650L, 827635L, 827768L
    ), V4 = c(
      "AAACTGCTCTTCCACG-1",
      "AAAGATGCACGCTGTG-1", "AAACTGCCAGTAGGCA-1", "AAACTGCAGGCAAGCT-1",
      "AAAGATGAGACTAGGC-1", "AAACGAATCTCGTAGA-1", "AAACTGCAGGCAAGCT-1",
      "AAAGATGGTGCAAGAC-1", "AAACGAACACCCTTTG-1", "AAACTCGAGGTCTTTG-1",
      "AAACGAACACCCTTTG-1", "AAACGAATCTCGTAGA-1", "AAACTGCCAATGGTCT-1",
      "AAACTCGAGGTCTTTG-1", "AAAGGATGTAGGTGAC-1", "AAACTCGGTCCGAGCT-1",
      "AAAGATGCACGCTGTG-1", "AAACTCGGTGTGAGGT-1", "AAACTCGGTGTGAGGT-1",
      "AAACTGCCAAAGCTGG-1", "AAACTGCCATCGCCTT-1", "AAACTCGCAAAGAAGG-1",
      "AAACTGCCATCGCCTT-1", "AAACTCGAGCTATCCA-1", "AAACTGCCAAACGTTC-1",
      "AAACTGCCAGTGCTCG-1", "AAACTCGTCCGTTAGA-1", "AAAGGATGTAGGTGAC-1",
      "AAAGATGTCCGCTCTA-1", "AAACTCGTCTTAGTGG-1", "AAAGATGAGTACCACT-1",
      "AAACGAATCGAGTTAC-1", "AAACTGCGTCCTTCAC-1", "AAAGATGGTGCTTGAT-1",
      "AAACTGCTCGAGGTAG-1", "AAACTCGGTCCGAGCT-1", "AAAGGATGTAGGTGAC-1",
      "AAAGATGGTGCAAGAC-1", "AAACTGCCAATGGTCT-1", "AAACTCGAGCTATCCA-1",
      "AAACTCGTCCGTTAGA-1", "AAACGAATCTCGTAGA-1", "AAACTGCCAGTAGGCA-1",
      "AAACTGCCAAACGTTC-1", "AAACTGCCAGTGCTCG-1", "AAACTGCCATCGCCTT-1",
      "AAACTCGAGCTATCCA-1", "AAACTGCCAGTGCTCG-1", "AAACTGCGTCCTTCAC-1",
      "AAACTGCCAAAGCTGG-1", "AAACTGCAGGCAAGCT-1", "AAACTGCTCACCCTTG-1",
      "AAACTGCTCTTCCACG-1", "AAACTCGTCTTAGTGG-1", "AAACGAAAGTCGACCC-1",
      "AAAGATGAGTACCACT-1", "AAACTCGAGGTCTTTG-1", "AAACTGCTCACCCTTG-1",
      "AAACTGCCAAACGTTC-1", "AAACTGCTCTTCCACG-1", "AAACGAACACATAAAG-1",
      "AAACTCGAGCTATCCA-1", "AAACTGCCAAAGCTGG-1", "AAAGATGAGTACCACT-1",
      "AAACTCGGTCCGAGCT-1", "AAACTCGAGCTATCCA-1", "AAACTCGGTCCGAGCT-1",
      "AAAGATGTCCGCTCTA-1", "AAACTCGTCCGTTAGA-1", "AAACTGCCAGTGCTCG-1",
      "AAAGATGAGACTAGGC-1", "AAAGATGAGACTAGGC-1", "AAAGGATGTAGGTGAC-1",
      "AAACGAAGTGCTGGCT-1", "AAAGATGCACGCTGTG-1", "AAAGGATAGACGCCCT-1",
      "AAAGGATGTAGGTGAC-1", "AAACTCGAGCTATCCA-1", "AAAGATGAGTACCACT-1",
      "AAACGAAAGTCGACCC-1", "AAACTGCCAATGGTCT-1", "AAAGATGGTGCAAGAC-1",
      "AAACTCGAGGTCTTTG-1", "AAACTGCTCGAGGTAG-1", "AAACTGCCAAACGTTC-1",
      "AAACGAACACATAAAG-1", "AAACTCGTCGGTGATT-1", "AAAGATGAGACTAGGC-1",
      "AAAGATGAGACTAGGC-1", "AAACTCGAGCTATCCA-1", "AAAGGATAGACGCCCT-1",
      "AAACGAAAGTCGACCC-1", "AAAGGATAGACGCCCT-1", "AAACTGCCATCGCCTT-1",
      "AAACTGCCAGTAGGCA-1", "AAACGAACACATAAAG-1", "AAACTGCCAGTGCTCG-1",
      "AAACTCGAGCTATCCA-1", "AAACTCGCAAAGAAGG-1", "AAACTCGGTCCGAGCT-1",
      "AAACTGCCAGTAGGCA-1", "AAACGAATCCAGAATC-1", "AAAGATGCAAAGAAGG-1",
      "AAACTGCCATCGCCTT-1", "AAACGAACACATATCG-1"
    ), V5 = c(
      2L, 1L, 1L,
      1L, 3L, 1L, 2L, 9L, 1L, 1L, 1L, 1L, 2L, 1L, 6L, 1L, 1L, 3L, 3L,
      1L, 1L, 4L, 1L, 2L, 2L, 1L, 1L, 2L, 2L, 1L, 1L, 1L, 1L, 4L, 4L,
      1L, 1L, 1L, 3L, 3L, 3L, 5L, 1L, 1L, 1L, 1L, 3L, 1L, 2L, 2L, 1L,
      3L, 2L, 1L, 3L, 1L, 2L, 5L, 1L, 1L, 3L, 1L, 1L, 1L, 4L, 4L, 1L,
      5L, 1L, 2L, 3L, 1L, 1L, 1L, 2L, 5L, 2L, 2L, 1L, 1L, 1L, 2L, 1L,
      4L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 6L, 1L, 1L, 2L, 1L, 2L, 1L, 1L,
      3L, 2L, 4L, 2L, 1L, 1L
    )), class = "data.frame", row.names = c(
      NA,
      -105L
    ))
  )
  file.remove(of1, of2)

  Fragments(atac_small) <- NULL
  Fragments(atac_small) <- frags_headered
  SplitFragments(
    object = atac_small,
    assay = "peaks",
    group.by = "cluster",
    outdir = tempdir()
  )
  of1 <- paste0(tempdir(), .Platform$file.sep, "1.bed")
  of2 <- paste0(tempdir(), .Platform$file.sep, "2.bed")

  bed1_h <- read.table(file = of1, sep = "\t", stringsAsFactors = FALSE)
  bed2_h <- read.table(file = of2, sep = "\t", stringsAsFactors = FALSE)

  expect_equal(
    object = bed1_h,
    expected = bed1
  )

  expect_equal(
    object = bed2_h,
    expected = bed2
  )
})

# CountFragments ---------------------------------------------------------------

test_that("CountFragments doubles counts when given the same file twice", {
  # Combining a fragment file with itself should sum per-cell counts
  single <- CountFragments(fragments = fpath, verbose = FALSE)
  double <- CountFragments(fragments = list(fpath, fpath), verbose = FALSE)
  rownames(single) <- single$CB
  rownames(double) <- double$CB
  expect_equal(
    double[single$CB, "frequency_count"],
    single$frequency_count * 2L
  )
})

test_that("CountFragments errors on remote file", {
  expect_error(
    CountFragments(
      fragments = "https://example.com/file.tsv.gz", verbose = FALSE
    ),
    regexp = "Remote"
  )
})

test_that("CountFragments with cells filter", {
  cells <- head(colnames(atac_small), 5)
  res <- CountFragments(fragments = fpath, cells = cells, verbose = FALSE)
  expect_s3_class(res, "data.frame")
  expect_true(all(res$CB %in% cells))
})

# FilterCells extras -----------------------------------------------------------

test_that("FilterCells errors on remote file", {
  expect_error(
    FilterCells(
      fragments = "https://example.com/file.tsv.gz",
      cells = "x", verbose = FALSE
    ),
    regexp = "Remote"
  )
})

# header -----------------------------------------------------------------------

test_that("header reads comment lines starting with '#' from headered file", {
  frags_h <- CreateFragmentObject(path = fpath_headered, verbose = FALSE)
  h <- header(frags_h)
  # the test file has at least one comment line
  expect_true(length(h) > 0)
  expect_true(all(startsWith(h, "#")))
})

# seqlevels / renameSeqlevels --------------------------------------------------

test_that("seqlevels<-, renameSeqlevels work on Fragment2", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  seqlevels(f) <- c(chr1 = "chr1", chr2 = "chr2")
  expect_equal(seqlevels(f), c("chr1", "chr2"))
  f2 <- renameSeqlevels(f, value = c(chr1 = "1"))
  expect_true("1" %in% seqlevels(f2))
  f3 <- renameSeqlevels(f, value = c("A", "B"))
  expect_equal(seqlevels(f3), c("A", "B"))
})

test_that("seqlevels<- validates", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_error(seqlevels(f) <- 1:3, regexp = "character vector")
  expect_error(seqlevels(f) <- c("chr1", "chr2"), regexp = "named vector")
  seqlevels(f) <- NULL
  expect_null(seqlevels(f))
})

test_that("renameSeqlevels errors on length mismatch", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  seqlevels(f) <- c(chr1 = "chr1", chr2 = "chr2")
  expect_error(
    renameSeqlevels(f, value = c("A", "B", "C")), regexp = "same number"
  )
})

test_that("renameSeqlevels errors when seqlevels not set", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_error(
    renameSeqlevels(f, value = c(chr1 = "A")),
    regexp = "seqlevels information not set"
  )
})

test_that("seqlevelsStyle gets and sets the style on Fragment2", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  seqlevels(f) <- c(chr1 = "chr1", chr2 = "chr2")
  expect_equal(seqlevelsStyle(f), "UCSC")
  seqlevelsStyle(f) <- "NCBI"
  expect_equal(seqlevels(f), c("1", "2"))
  expect_equal(unname(f@seqlevels), c("chr1", "chr2"))
})

test_that("seqlevelsStyle errors when seqlevels not set", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_error(seqlevelsStyle(f), regexp = "seqlevels information not set")
  expect_error(
    seqlevelsStyle(f) <- "NCBI", regexp = "seqlevels information not set"
  )
})

# Cells<- ----------------------------------------------------------------------

test_that("Cells<- assignment works for Fragment2", {
  new_cells <- GetFragmentData(frags, "cells")
  Cells(frags) <- new_cells
  expect_equal(GetFragmentData(frags, "cells"), new_cells)
  expect_error(Cells(frags) <- unname(new_cells), regexp = "named vector")
})

# UpdatePath -------------------------------------------------------------------

test_that("UpdatePath same path returns same object", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_identical(UpdatePath(f, new.path = fpath), f)
})


test_that("as.Fragment2 resolves the fragment index", {
  fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
  old <- new(
    Class = "Fragment", path = fpath, hash = c("a", "b"),
    cells = c(x = "AAACGAACAAGCACTT-1")
  )
  f2 <- as.Fragment2(old)
  expect_s4_class(f2, "Fragment2")
  # the index is located automatically (here the .tbi alongside the fixture)
  expect_equal(
    GetFragmentData(object = f2, slot = "file.index"),
    paste0(fpath, ".tbi")
  )
})

test_that("fragment parsers detect lines longer than the read buffer", {
  write_frags <- function(lines) {
    p <- tempfile(fileext = ".tsv.gz")
    con <- gzfile(description = p, open = "w")
    writeLines(text = lines, con = con)
    close(con = con)
    p
  }
  bc <- "AAACGAACAAGCACTT-1"
  normal <- paste0("chr1\t100\t200\t", bc, "\t1")
  # a line longer than the small (param) buffer but under the fixed 4096 buffer
  long_line <- paste0("chr1\t300\t400\t", strrep("N", 500), "\t1")
  # a line longer than the fixed 4096-byte buffer used by group/validate
  huge_line <- paste0("chr1\t300\t400\t", strrep("N", 5000), "\t1")

  out <- tempfile(fileext = ".tsv")
  fp_long <- write_frags(c(normal, long_line))
  fp_huge <- write_frags(c(normal, huge_line))
  fp_ok <- write_frags(normal)

  # filterCells: small buffer cannot hold the long line -> error
  expect_error(
    filterCells(fragments = fp_long, outfile = out, keep_cells = bc,
                buffer_length = 64, verbose = FALSE),
    "Line 2 .*longer than the read buffer"
  )
  # a buffer large enough -> no truncation, success (return 0)
  expect_equal(
    filterCells(fragments = fp_long, outfile = out, keep_cells = bc,
                buffer_length = 4096, verbose = FALSE),
    0
  )

  # splitFragments: small buffer cannot hold the long line -> error
  expect_error(
    splitFragments(fragments = fp_long, cells = bc, idents = "a",
                   unique_idents = "a", outdir = paste0(tempdir(), "/"),
                   suffix = "_buftest", buffer_length = 64, verbose = FALSE),
    "Line 2 .*longer than the read buffer"
  )

  # groupCommand uses a fixed 4096-byte buffer: a >4096 line -> error,
  # whereas a well-formed file returns one row per barcode
  expect_error(
    groupCommand(fragments = fp_huge, verbose = FALSE),
    "Line 2 .*longer than the read buffer"
  )
  expect_equal(nrow(groupCommand(fragments = fp_ok, verbose = FALSE)), 1)

  # validateCells: a >4096 first line is an error rather than a silent FALSE,
  # whereas the same barcode in a well-formed file is found
  fp_huge_first <- write_frags(c(huge_line, normal))
  expect_error(
    validateCells(fragments = fp_huge_first, cells = bc, find_n = 1,
                  verbose = FALSE),
    "Line 1 .*longer than the read buffer"
  )
  expect_true(
    validateCells(fragments = fp_ok, cells = bc, find_n = 1, verbose = FALSE)
  )

  unlink(c(out, fp_long, fp_huge, fp_ok, fp_huge_first))
})

test_that("groupCommand classifies fragments at the size boundaries", {
  # a width of exactly 147 (or 294)
  bc <- "AAACGAACAAGCACTT-1"
  p <- tempfile(fileext = ".tsv.gz")
  con <- gzfile(description = p, open = "w")
  writeLines(
    text = c(
      paste0("chr1\t100\t246\t", bc, "\t1"),  # width 146 -> nucleosome free
      paste0("chr1\t100\t247\t", bc, "\t1"),  # width 147 -> mononucleosomal
      paste0("chr1\t100\t393\t", bc, "\t1"),  # width 293 -> mononucleosomal
      paste0("chr1\t100\t394\t", bc, "\t1")   # width 294 -> neither
    ),
    con = con
  )
  close(con = con)

  counts <- groupCommand(fragments = p, verbose = FALSE)
  expect_equal(counts$frequency_count, 4)
  expect_equal(counts$nucleosome_free, 1)
  expect_equal(counts$mononucleosomal, 2)
  unlink(p)
})

test_that("groupCommand rejects a fragment ending before it starts", {
  bc <- "AAACGAACAAGCACTT-1"
  p <- tempfile(fileext = ".tsv.gz")
  con <- gzfile(description = p, open = "w")
  writeLines(text = paste0("chr1\t500\t100\t", bc, "\t1"), con = con)
  close(con = con)
  # previously the unsigned subtraction wrapped and the record was silently
  # miscategorised rather than reported
  expect_error(
    groupCommand(fragments = p, verbose = FALSE),
    "Line 1 .*less than start"
  )
  unlink(p)
})

# hashes and UpdatePath -------------------------------------------------------

test_that("ValidateHash returns FALSE when no hash is stored", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  expect_true(object = ValidateHash(object = f, verbose = FALSE))
  # objects created from a remote file store NA hashes
  slot(object = f, name = "hash") <- c(NA_character_, NA_character_)
  expect_false(object = ValidateHash(object = f, verbose = FALSE))
  slot(object = f, name = "hash") <- character()
  expect_false(object = ValidateHash(object = f, verbose = FALSE))
})

test_that("UpdatePath moves a remote Fragment object to a local file", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  remote <- f
  slot(object = remote, name = "file.path") <- "http://example.com/f.tsv.gz"
  slot(object = remote, name = "file.index") <-
    "http://example.com/f.tsv.gz.tbi"
  slot(object = remote, name = "hash") <- c(NA_character_, NA_character_)
  expect_warning(
    object = updated <- UpdatePath(
      object = remote, new.path = fpath, verbose = FALSE
    ),
    regexp = "No MD5 hash stored"
  )
  expect_identical(object = updated, expected = f)
  expect_true(object = ValidateHash(object = updated, verbose = FALSE))
})

test_that("UpdatePath updates and normalizes the index path", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  idx.dir <- tempfile(pattern = "idx")
  dir.create(path = idx.dir)
  withr::defer(expr = unlink(x = idx.dir, recursive = TRUE))
  file.copy(from = paste0(fpath, ".tbi"), to = file.path(idx.dir, "f.tbi"))
  # relative index path, same fragment file
  withr::with_dir(new = idx.dir, code = {
    updated <- UpdatePath(
      object = f, new.path = fpath, new.index.path = "f.tbi", verbose = FALSE
    )
  })
  expect_equal(
    object = GetFragmentData(object = updated, slot = "file.index"),
    expected = normalizePath(path = file.path(idx.dir, "f.tbi"))
  )
  expect_equal(
    object = GetFragmentData(object = updated, slot = "file.path"),
    expected = GetFragmentData(object = f, slot = "file.path")
  )
  # an index that does not match the stored hash is rejected
  writeLines(text = "not an index", con = file.path(idx.dir, "bad.tbi"))
  expect_error(
    object = UpdatePath(
      object = f, new.path = fpath,
      new.index.path = file.path(idx.dir, "bad.tbi"), verbose = FALSE
    ),
    regexp = "MD5 sum does not match"
  )
})

test_that("UpdatePath keeps an index for a remote file", {
  url <- "https://example.org/frags.tsv.gz"
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  slot(object = f, name = "file.path") <- url
  slot(object = f, name = "file.index") <- paste0(url, ".tbi")
  slot(object = f, name = "hash") <- c(NA_character_, NA_character_)
  # index-only update of a remote file
  updated <- UpdatePath(
    object = f, new.path = url,
    new.index.path = "https://example.org/other.tbi", verbose = FALSE
  )
  expect_equal(
    object = GetFragmentData(object = updated, slot = "file.index"),
    expected = "https://example.org/other.tbi"
  )
  # a new remote file without an index defaults to <path>.tbi
  url2 <- "https://example.org/frags2.tsv.gz"
  updated <- UpdatePath(object = f, new.path = url2, verbose = FALSE)
  expect_equal(
    object = GetFragmentData(object = updated, slot = "file.index"),
    expected = paste0(url2, ".tbi")
  )
})

test_that("renameSeqlevels ignores names that are not seqlevels", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  seqlevels(f) <- c(chr1 = "chr1", chr2 = "chr2")
  expect_warning(
    object = f2 <- renameSeqlevels(f, value = c(chr1 = "1", chrX = "X")),
    regexp = "invalid seqlevels .*chrX.* ignored"
  )
  expect_equal(object = seqlevels(f2), expected = c("1", "chr2"))
  expect_equal(
    object = unname(obj = GetFragmentData(object = f2, slot = "seqlevels")),
    expected = c("chr1", "chr2")
  )
})

# SplitFragments ---------------------------------------------------------------

test_that("SplitFragments uses every assay cell when cells are not stored", {
  f <- CreateFragmentObject(path = fpath, verbose = FALSE)
  obj <- atac_small
  obj[["peaks"]] <- SetAssayData(
    object = obj[["peaks"]], layer = "fragments", new.data = list(f)
  )
  expect_null(object = Cells(x = Fragments(object = obj)[[1]]))
  outdir <- tempfile(pattern = "split_nocells")
  dir.create(path = outdir)
  withr::defer(expr = unlink(x = outdir, recursive = TRUE))
  SplitFragments(
    object = obj, group.by = "cluster", outdir = outdir, verbose = FALSE
  )
  expect_setequal(
    object = list.files(path = outdir), expected = c("1.bed", "2.bed")
  )
  bed <- read.table(file = file.path(outdir, "1.bed"), sep = "\t")
  expect_gt(object = nrow(x = bed), expected = 0)
  expect_true(object = all(
    bed$V4 %in% colnames(x = atac_small)[atac_small$cluster == "1"]
  ))
})

# atac_small with the cells stored in its fragment object
split_test_object <- function() {
  obj <- atac_small
  Fragments(obj) <- NULL
  Fragments(obj) <- CreateFragmentObject(
    path = fpath, cells = colnames(x = obj), verbose = FALSE,
    validate.fragments = FALSE
  )
  return(obj)
}

test_that("SplitFragments skips cells with a missing group", {
  obj <- split_test_object()
  obj$grp <- rep(x = c("a b", NA), length.out = ncol(x = obj))
  outdir <- tempfile(pattern = "split_na")
  dir.create(path = outdir)
  withr::defer(expr = unlink(x = outdir, recursive = TRUE))
  SplitFragments(
    object = obj, group.by = "grp", outdir = outdir, verbose = FALSE
  )
  expect_equal(object = list.files(path = outdir), expected = "a_b.bed")
  bed <- read.table(file = file.path(outdir, "a_b.bed"), sep = "\t")
  expect_true(object = all(bed$V4 %in% colnames(x = obj)[!is.na(obj$grp)]))
})

test_that("SplitFragments overwrites existing output when re-run", {
  obj <- split_test_object()
  outdir <- tempfile(pattern = "split_rerun")
  dir.create(path = outdir)
  withr::defer(expr = unlink(x = outdir, recursive = TRUE))
  split_rows <- function(object) {
    SplitFragments(
      object = object, group.by = "cluster", outdir = outdir, verbose = FALSE
    )
    nrow(x = read.table(file = file.path(outdir, "1.bed"), sep = "\t"))
  }
  n1 <- split_rows(object = obj)
  expect_gt(object = n1, expected = 0)
  expect_equal(object = split_rows(object = obj), expected = n1)
  # with the cells split across two fragment objects, the second is appended to
  # the first and the combined output is still overwritten on re-run
  Fragments(obj) <- NULL
  cells <- colnames(x = obj)
  half <- seq_along(along.with = cells) %% 2 == 0
  frags <- lapply(X = list(cells[half], cells[!half]), FUN = function(x) {
    CreateFragmentObject(
      path = fpath, cells = x, verbose = FALSE, validate.fragments = FALSE
    )
  })
  obj[["peaks"]] <- SetAssayData(
    object = obj[["peaks"]], layer = "fragments", new.data = frags
  )
  expect_equal(object = split_rows(object = obj), expected = n1)
  expect_equal(object = split_rows(object = obj), expected = n1)
})

test_that("SplitFragments errors when group names collide as file names", {
  obj <- split_test_object()
  obj$grp <- rep(x = c("a b", "a_b"), length.out = ncol(x = obj))
  outdir <- tempfile(pattern = "split_collide")
  dir.create(path = outdir)
  withr::defer(expr = unlink(x = outdir, recursive = TRUE))
  expect_error(
    object = SplitFragments(
      object = obj, group.by = "grp", outdir = outdir, verbose = FALSE
    ),
    regexp = "same file"
  )
  expect_length(object = list.files(path = outdir), n = 0)
})

test_that("FilterCells removes its temporary file when filtering fails", {
  bad <- tempfile(fileext = ".tsv.gz")
  withr::defer(expr = unlink(x = bad))
  con <- gzfile(description = bad, open = "w")
  # the first record is valid, so the output is opened before the error
  writeLines(
    text = c(
      "chr1\t1\t100\tAAACGAACAAGCACTT-1\t1", "chr1\t200\t300"
    ),
    con = con
  )
  close(con = con)
  before <- list.files(path = tempdir(), pattern = "^filtercells")
  expect_error(
    object = FilterCells(
      fragments = bad, cells = "x", outfile = tempfile(), verbose = FALSE
    )
  )
  after <- list.files(path = tempdir(), pattern = "^filtercells")
  expect_setequal(object = after, expected = before)
})
