test_that("LoadGWAS reads valid file", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value\tvariant_id",
    "chr1\t1000\t1e-8\trs1",
    "chr1\t2000\t1e-4\trs2"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_s3_class(gwas, "data.frame")
  expect_equal(nrow(gwas), 2)
  expect_setequal(
    colnames(gwas),
    c("chromosome", "base_pair_location", "p_value", "variant_id")
  )
  expect_equal(gwas$chromosome, c("chr1", "chr1"))
  expect_equal(gwas$base_pair_location, c(1000, 2000))
  expect_equal(gwas$p_value, c(1e-8, 1e-4))
  expect_equal(gwas$variant_id, c("rs1", "rs2"))
})

test_that("LoadGWAS errors on missing required columns", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition",
    "chr1\t1000"
  ), tf)
  expect_error(LoadGWAS(gwas.file = tf), regexp = "Missing required")
})

test_that("LoadGWAS fills variant_id from effect/other alleles", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value\teffect_allele\tother_allele",
    "chr1\t1000\t1e-8\tA\tG"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_true("variant_id" %in% colnames(gwas))
  expect_equal(gwas[["variant_id"]][1], "chr1_1000_A_G")
})

test_that("LoadLDData reads valid file and renames position to base_pair_location", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tr2",
    "chr1\t1000\t0.9",
    "chr1\t2000\t0.5"
  ), tf)
  ld <- LoadLDData(ld.file = tf)
  expect_s3_class(ld, "data.frame")
  expect_setequal(colnames(ld), c("chromosome", "base_pair_location", "r2"))
  expect_equal(ld$r2, c(0.9, 0.5))
  expect_equal(ld$base_pair_location, c(1000L, 2000L))
  expect_type(ld$base_pair_location, "integer")
})

test_that("LoadLDData handles mixed-case headers", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "Chromosome\tPosition\tR2",
    "chr1\t1000\t0.9",
    "chr1\t2000\t0.5"
  ), tf)
  ld <- LoadLDData(ld.file = tf)
  expect_s3_class(ld, "data.frame")
  expect_equal(nrow(ld), 2)
  expect_setequal(colnames(ld), c("chromosome", "base_pair_location", "r2"))
  expect_equal(ld$chromosome, c("chr1", "chr1"))
  expect_equal(ld$base_pair_location, c(1000L, 2000L))
  expect_equal(ld$r2, c(0.9, 0.5))
})

test_that("LoadLDData errors on missing required columns", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c("chromosome\tposition", "chr1\t1000"), tf)
  expect_error(LoadLDData(ld.file = tf), regexp = "Missing required")
})

test_that("LoadCredibleSets reads valid file with PIP filter", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "chr1\t1000\t0.5\t1",
    "chr1\t2000\t0.001\t1",  # below threshold
    "chr1\t3000\t0.5\t-1"     # not in credible set
  ), tf)
  cs <- LoadCredibleSets(credset.file = tf, credset.threshold = 0.01)
  expect_s3_class(cs, "data.frame")
  # only chr1:1000 passes both PIP threshold and cs != -1
  expect_equal(nrow(cs), 1)
  expect_equal(cs$base_pair_location, 1000)
  expect_equal(cs$pip, 0.5)
  expect_equal(cs$credset_id, 1)
})

test_that("LoadCredibleSets handles mixed-case headers", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "Chromosome\tPosition\tPIP\tCS",
    "chr1\t1000\t0.5\t1",
    "chr1\t2000\t0.001\t1",  # below threshold
    "chr1\t3000\t0.5\t-1"     # not in credible set
  ), tf)
  cs <- LoadCredibleSets(credset.file = tf, credset.threshold = 0.01)
  expect_s3_class(cs, "data.frame")
  # only chr1:1000 passes both PIP threshold and cs != -1
  expect_equal(nrow(cs), 1)
  expect_setequal(
    colnames(cs),
    c("chromosome", "base_pair_location", "pip", "credset_id")
  )
  expect_equal(cs$chromosome, "chr1")
  expect_equal(cs$base_pair_location, 1000L)
  expect_equal(cs$pip, 0.5)
  expect_equal(cs$credset_id, 1)
})

test_that("LoadCredibleSets drops variants with missing pip or cs", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "chr1\t1000\t0.5\t1",
    "chr1\t2000\tNA\t1",   # missing PIP
    "chr1\t3000\t0.5\tNA",  # missing credible set
    "chr1\t4000\t0.2\t2"
  ), tf)
  cs <- LoadCredibleSets(credset.file = tf, credset.threshold = 0.01)
  # previously NA rows were kept as all-NA rows
  expect_equal(nrow(cs), 2)
  expect_false(anyNA(cs))
  expect_equal(cs$base_pair_location, c(1000L, 4000L))
  expect_equal(cs$credset_id, c(1, 2))
})

test_that("LoadCredibleSets warns when nothing passes", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "chr1\t1000\t0.001\t1"
  ), tf)
  expect_warning(
    LoadCredibleSets(credset.file = tf, credset.threshold = 0.01),
    regexp = "No variants"
  )
})

test_that("LoadCredibleSets errors on missing required columns", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c("chromosome\tposition", "chr1\t1000"), tf)
  expect_error(LoadCredibleSets(credset.file = tf), regexp = "Missing required")
})

test_that("LoadCredibleSets errors on no header", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c("chr1\t1000\t0.5\t1"), tf)
  # data.table will read this with V1, V2 headers
  expect_error(LoadCredibleSets(credset.file = tf), regexp = "header|Missing")
})

test_that("GWAS loaders treat the path as a file, never as a shell command", {
  # data.table::fread(input = ) runs a string containing a space as a command
  # when no such file exists. Each loader must instead fail on the missing file
  marker <- tempfile()
  cmd <- paste("touch", marker, "; echo chromosome position r2 pip cs")
  expect_error(suppressWarnings(LoadGWAS(gwas.file = cmd)))
  expect_error(suppressWarnings(LoadLDData(ld.file = cmd)))
  expect_error(suppressWarnings(LoadCredibleSets(credset.file = cmd)))
  expect_false(file.exists(marker))
})

test_that("LoadGWAS reads non-numeric p-value codes as NA", {
  # a "." missing-value code makes fread read p_value as character
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "1\t1000\t1e-8",
    "1\t2000\t.",
    "1\t3000\t0.01"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_type(gwas$p_value, "double")
  expect_equal(gwas$p_value, c(1e-8, NA, 0.01))
  p <- GWASTrack(gwas = tf, region = "chr1:1-5000")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 2)
})

test_that("LoadGWAS does not build variant IDs from missing alleles", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value\teffect_allele\tother_allele",
    "1\t1000\t1e-8\tA\tG",
    "1\t2000\t1e-4\tNA\tNA",
    "1\t3000\t1e-4\tC\tNA"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_equal(gwas$variant_id, c("1_1000_A_G", NA, NA))
})

test_that("LoadGWAS does not build variant IDs from empty alleles", {
  # fread reads an empty field in a character column as "" rather than NA
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value\teffect_allele\tother_allele",
    "1\t1000\t1e-8\tA\tG",
    "1\t2000\t1e-4\t\tG",
    "1\t3000\t1e-4\tC\t"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_equal(gwas$variant_id, c("1_1000_A_G", NA, NA))
})

test_that("LoadGWAS converts GWAS-SSF chromosome codes 23-25", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "1\t1000\t1e-8",
    "23\t1000\t1e-8",
    "24\t1000\t1e-8",
    "25\t1000\t1e-8"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_equal(gwas$chromosome, c("1", "X", "Y", "MT"))
  p <- GWASTrack(gwas = tf, region = "chrX:1-5000")
  expect_equal(nrow(p$data), 1)
  p <- GWASTrack(gwas = tf, region = "chrM:1-5000")
  expect_equal(nrow(p$data), 1)
})

test_that("NormalizeChromosome matches chrM to MT", {
  expect_equal(
    Signac:::NormalizeChromosome(x = c("chrM", "MT", "chrMT", "chr1", "X")),
    c("MT", "MT", "MT", "1", "X")
  )
})

test_that("LoadGWAS keeps chromosome 23-25 in non-human genomes", {
  # dog: chromosomes 1-38 and X, so 23 is an autosome
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "23\t1000\t1e-8",
    "X\t2000\t1e-3",
    "38\t1000\t1e-2"
  ), tf)
  gwas <- LoadGWAS(gwas.file = tf)
  expect_equal(gwas$chromosome, c("23", "X", "38"))
  p <- GWASTrack(gwas = tf, region = "chrX:1-5000")
  expect_equal(p$data$base_pair_location, 2000)
  p <- GWASTrack(gwas = tf, region = "chr23:1-5000")
  expect_equal(p$data$base_pair_location, 1000)

  # zebrafish: chromosomes 1-25 and no X, so the conversion must be turned
  # off explicitly
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "1\t1000\t1e-8",
    "25\t1000\t1e-8"
  ), tf)
  expect_equal(LoadGWAS(gwas.file = tf)$chromosome, c("1", "MT"))
  expect_equal(
    LoadGWAS(gwas.file = tf, ssf.chromosomes = FALSE)$chromosome,
    c("1", "25")
  )
})

test_that("LD and credible set chromosome codes 23 and 24 match X and Y", {
  gwas.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tbase_pair_location\tp_value",
    "23\t1000\t1e-8",
    "23\t2000\t1e-3"
  ), gwas.file)
  ld.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tr2",
    "23\t1000\t1",
    "23\t2000\t0.9"
  ), ld.file)
  cs.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "23\t1000\t0.9\t1",
    "24\t1000\t0.9\t2"
  ), cs.file)
  expect_equal(LoadLDData(ld.file = ld.file)$chromosome, c("X", "X"))
  expect_equal(
    LoadCredibleSets(credset.file = cs.file)$chromosome,
    c("X", "Y")
  )
  p <- GWASTrack(
    gwas = gwas.file,
    region = "chrX:1-5000",
    ld.file = ld.file,
    credset.file = cs.file
  )
  p$data <- p$data[order(p$data$base_pair_location), ]
  expect_equal(p$data$r2, c(1, 0.9))
  expect_equal(p$data$in_credset, c(TRUE, FALSE))

  # chromosomes named alongside the numbers are left unchanged
  writeLines(c(
    "chromosome\tposition\tr2",
    "23\t1000\t1",
    "X\t2000\t0.9"
  ), ld.file)
  expect_equal(LoadLDData(ld.file = ld.file)$chromosome, c("23", "X"))
})

test_that("LD and credible set loaders can keep chromosomes 23 and 24", {
  ld.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tr2",
    "23\t1000\t1",
    "23\t2000\t0.9"
  ), ld.file)
  cs.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome\tposition\tpip\tcs",
    "23\t1000\t0.9\t1",
    "24\t1000\t0.9\t2"
  ), cs.file)
  expect_equal(
    LoadLDData(ld.file = ld.file, ssf.chromosomes = FALSE)$chromosome,
    c("23", "23")
  )
  expect_equal(
    LoadCredibleSets(
      credset.file = cs.file, ssf.chromosomes = FALSE
    )$chromosome,
    c("23", "24")
  )
})

test_that("GWASTrack keeps LD chromosome 23 when the GWAS data was not recoded", {
  # dog: 23 is an autosome, and the GWAS file has chromosome 38 so it is not
  # recoded. A single-locus LD file must not be recoded either
  gwas.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome	base_pair_location	p_value",
    "23	1000	1e-8",
    "23	2000	1e-3",
    "38	1000	1e-2"
  ), gwas.file)
  ld.file <- tempfile(fileext = ".tsv")
  writeLines(c(
    "chromosome	position	r2",
    "23	1000	1",
    "23	2000	0.9"
  ), ld.file)
  p <- GWASTrack(gwas = gwas.file, region = "chr23:1-5000", ld.file = ld.file)
  p$data <- p$data[order(p$data$base_pair_location), ]
  expect_equal(p$data$r2, c(1, 0.9))
})
