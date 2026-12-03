# Regression tests for the C++ fragment file readers
# (groupCommand, validateCells, filterCells, splitFragments)

fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
frag_lines <- readLines(con = gzfile(fpath))
frag_df <- read.table(
  text = frag_lines, sep = "\t", comment.char = "#",
  col.names = c("chrom", "start", "end", "cb", "count"),
  stringsAsFactors = FALSE
)
all_cells <- unique(frag_df$cb)

# write `text` verbatim (no newline added) to a gzip file under tempdir()
write_gz <- function(text, fileext = ".tsv.gz") {
  path <- tempfile(pattern = "frags", tmpdir = tempdir(), fileext = fileext)
  con <- gzfile(path, open = "wb")
  if (nchar(x = text) > 0) {
    writeChar(object = text, con = con, eos = NULL, useBytes = TRUE)
  }
  close(con = con)
  path
}

frag_text <- function(lines) paste0(paste(lines, collapse = "\n"), "\n")

# a gzip file with the last `drop` bytes removed, or cut to `keep` bytes
truncate_gz <- function(path, keep = NULL, drop = NULL) {
  bytes <- readBin(con = path, what = "raw", n = file.size(path))
  n <- if (!is.null(keep)) keep else length(bytes) - drop
  out <- tempfile(pattern = "trunc", tmpdir = tempdir(), fileext = ".tsv.gz")
  writeBin(object = bytes[seq_len(n)], con = out)
  out
}

# run every reader on a file, returning the error (or NULL) for each
run_all_readers <- function(path, buffer_length = 256L) {
  outdir <- tempfile(pattern = "split", tmpdir = tempdir())
  dir.create(outdir)
  list(
    group = groupCommand(path, NULL, 0, FALSE),
    validate = validateCells(path, all_cells, length(all_cells) + 1, 0, FALSE),
    filter = filterCells(
      path, tempfile(tmpdir = tempdir()), all_cells, buffer_length, FALSE
    ),
    split = splitFragments(
      path, all_cells, rep("a", length(all_cells)), "a",
      paste0(outdir, .Platform$file.sep), "", buffer_length, FALSE, FALSE
    )
  )
}

# expected per-cell counts computed independently in R
expected_counts <- function(df) {
  len <- df$end - df$start
  cbs <- unique(df$cb)
  f <- factor(df$cb, levels = cbs)
  data.frame(
    CB = cbs,
    frequency_count = as.numeric(tabulate(f, nbins = length(cbs))),
    mononucleosomal = as.numeric(tapply(len >= 147 & len < 294, f, sum)),
    nucleosome_free = as.numeric(tapply(len < 147, f, sum)),
    reads_count = as.numeric(tapply(df$count, f, sum)),
    stringsAsFactors = FALSE
  )
}

test_that("valid fragment files give the same output as before", {
  counts <- groupCommand(fpath, NULL, 0, FALSE)
  expect_identical(counts, expected_counts(frag_df))

  # whitelist: every requested cell is reported, in order, zero if absent
  wl <- c(all_cells[5:1], "not-a-cell")
  counts_wl <- groupCommand(fpath, wl, 0, FALSE)
  expect_identical(counts_wl$CB, wl)
  expect_identical(
    counts_wl$frequency_count,
    c(counts$frequency_count[match(all_cells[5:1], counts$CB)], 0)
  )

  # duplicated whitelist entries do not corrupt the result
  counts_dup <- groupCommand(fpath, c(wl, wl[1]), 0, FALSE)
  expect_identical(counts_dup, counts_wl)

  # max_lines reads exactly that many records
  counts_n <- groupCommand(fpath, NULL, 100, FALSE)
  expect_identical(counts_n, expected_counts(frag_df[1:100, ]))

  # validateCells: TRUE when enough cells found, FALSE otherwise
  expect_true(validateCells(fpath, all_cells, length(all_cells), 0, FALSE))
  expect_false(validateCells(fpath, c(all_cells, "x"), length(all_cells) + 1, 0, FALSE))
  expect_false(validateCells(fpath, all_cells, length(all_cells), 10, FALSE))

  # filterCells keeps exactly the matching lines
  keep <- all_cells[1:30]
  tf <- tempfile(tmpdir = tempdir())
  expect_equal(filterCells(fpath, tf, keep, 256L, FALSE), 0)
  expect_identical(readLines(tf), frag_lines[frag_df$cb %in% keep])

  # splitFragments writes each line to its group's file
  outdir <- tempfile(pattern = "split", tmpdir = tempdir())
  dir.create(outdir)
  cl <- all_cells[1:60]
  id <- rep(c("a", "b", "c"), 20)
  expect_equal(
    splitFragments(
      fpath, cl, id, c("a", "b", "c"),
      paste0(outdir, .Platform$file.sep), "_s", 256L, FALSE, FALSE
    ),
    0
  )
  for (g in c("a", "b", "c")) {
    expect_identical(
      readLines(file.path(outdir, paste0(g, "_s.bed"))),
      frag_lines[frag_df$cb %in% cl[id == g]]
    )
  }
})

test_that("truncated gzip input is an error for every reader", {
  big <- frag_text(rep(frag_lines, 20))
  full <- write_gz(big)
  for (trunc in list(
    truncate_gz(full, keep = floor(file.size(full) / 2)),  # mid-stream
    truncate_gz(full, drop = 4)                            # missing trailer
  )) {
    expect_error(groupCommand(trunc, NULL, 0, FALSE), "truncated")
    expect_error(
      validateCells(trunc, all_cells, length(all_cells) + 1, 0, FALSE),
      "truncated"
    )
    expect_error(
      filterCells(trunc, tempfile(tmpdir = tempdir()), all_cells, 256L, FALSE),
      "truncated"
    )
    outdir <- tempfile(pattern = "split", tmpdir = tempdir())
    dir.create(outdir)
    expect_error(
      splitFragments(
        trunc, all_cells, rep("a", length(all_cells)), "a",
        paste0(outdir, .Platform$file.sep), "", 256L, FALSE, FALSE
      ),
      "truncated"
    )
    # public wrappers surface the error instead of producing output
    expect_error(CountFragments(trunc, verbose = FALSE), "truncated")
    out <- tempfile(tmpdir = tempdir(), fileext = ".tsv.gz")
    expect_error(
      FilterCells(trunc, cells = all_cells, outfile = out, verbose = FALSE),
      "truncated"
    )
    expect_false(file.exists(out))
  }
  # the untruncated file still reads fine
  expect_equal(nrow(groupCommand(full, NULL, 0, FALSE)), length(all_cells))
})

test_that("blank lines and long headers are tolerated", {
  reference <- run_all_readers(write_gz(frag_text(frag_lines)))
  variants <- list(
    trailing_blank = paste0(frag_text(frag_lines), "\n"),
    trailing_blanks = paste0(frag_text(frag_lines), "\n\n  \n"),
    leading_blank = paste0("\n", frag_text(frag_lines)),
    no_final_newline = paste(frag_lines, collapse = "\n"),
    long_header = paste0(
      "# ", strrep("x", 2000), "\n#short header\n", frag_text(frag_lines)
    )
  )
  for (v in names(variants)) {
    res <- run_all_readers(write_gz(variants[[v]]))
    expect_identical(res$group, reference$group, info = v)
    expect_identical(res$validate, reference$validate, info = v)
    expect_identical(res$filter, 0L, info = v)
    expect_identical(res$split, 0L, info = v)
  }
  # filtered output for a long header file is identical to the plain file
  tf1 <- tempfile(tmpdir = tempdir())
  tf2 <- tempfile(tmpdir = tempdir())
  filterCells(write_gz(frag_text(frag_lines)), tf1, all_cells, 256L, FALSE)
  filterCells(write_gz(variants$long_header), tf2, all_cells, 256L, FALSE)
  expect_identical(readLines(tf2), readLines(tf1))
  expect_identical(readLines(tf1), frag_lines)
})

test_that("malformed lines report the line number", {
  bad <- write_gz(frag_text(c(frag_lines[1:2], "chr1\t100\t200", frag_lines[3])))
  expect_error(groupCommand(bad, NULL, 0, FALSE), "Line 3 .*fewer than 5")
  expect_error(
    validateCells(bad, all_cells, length(all_cells) + 1, 0, FALSE),
    "Line 3 .*fewer than 4"
  )
  expect_error(
    filterCells(bad, tempfile(tmpdir = tempdir()), all_cells, 256L, FALSE),
    "Line 3 .*fewer than 4"
  )
  # a data line longer than the buffer is an error, not split into records
  long <- write_gz(frag_text(c(frag_lines[1], paste0(frag_lines[2], strrep("x", 300)))))
  expect_error(
    filterCells(long, tempfile(tmpdir = tempdir()), all_cells, 256L, FALSE),
    "Line 2 .*longer than the read buffer"
  )
  # header-only and empty files
  expect_error(groupCommand(write_gz("#header\n"), NULL, 0, FALSE), "no fragments")
  expect_error(validateCells(write_gz(""), "a", 1, 0, FALSE), "no fragments")
})

test_that("numeric columns are validated in groupCommand", {
  base <- frag_lines[1:3]
  make <- function(line) write_gz(frag_text(c(base, line)))
  expect_error(
    groupCommand(make("chr1\t100\t200\tCELL\t-1"), NULL, 0, FALSE),
    "Line 4 .*invalid read count '-1'"
  )
  expect_error(
    groupCommand(make("chr1\t2147483648\t2147483700\tCELL\t1"), NULL, 0, FALSE),
    "Line 4 .*invalid start coordinate '2147483648'"
  )
  expect_error(
    groupCommand(make("chr1\t100\t4294967496\tCELL\t1"), NULL, 0, FALSE),
    "Line 4 .*invalid end coordinate"
  )
  expect_error(
    groupCommand(make("chr1\tabc\t200\tCELL\t1"), NULL, 0, FALSE),
    "invalid start coordinate 'abc'"
  )
  expect_error(
    groupCommand(make("chr1\t100\t200\tCELL\t1x"), NULL, 0, FALSE),
    "invalid read count '1x'"
  )
  expect_error(
    groupCommand(make("chr1\t300\t200\tCELL\t1"), NULL, 0, FALSE),
    "less than start"
  )
  expect_error(CountFragments(make("chr1\t100\t200\tCELL\t-1"), verbose = FALSE),
               "invalid read count")
  # large read counts are accumulated without overflow
  big <- groupCommand(
    make(c("chr1\t100\t200\tCELL\t4000000000", "chr1\t100\t200\tCELL\t4000000000")),
    NULL, 0, FALSE
  )
  expect_equal(big$reads_count[big$CB == "CELL"], 8e9)
})

test_that("splitFragments fails cleanly on bad output or idents", {
  outdir <- tempfile(pattern = "split", tmpdir = tempdir())
  dir.create(outdir)
  outdir <- paste0(outdir, .Platform$file.sep)

  # nonexistent output directory
  missing_dir <- file.path(tempdir(), "does", "not", "exist", "")
  expect_error(
    splitFragments(fpath, all_cells[1:2], c("a", "b"), c("a", "b"),
                   missing_dir, "", 256L, FALSE, FALSE),
    "Cannot open output file"
  )

  # ident missing from unique_idents
  expect_error(
    splitFragments(fpath, all_cells[1:3], c("a", "b", "zzz"), c("a", "b"),
                   outdir, "", 256L, FALSE, FALSE),
    "Identity 'zzz'.*not present in unique_idents"
  )

  # cells / idents length mismatch
  expect_error(
    splitFragments(fpath, all_cells[1:3], c("a", "b"), c("a", "b"),
                   outdir, "", 256L, FALSE, FALSE),
    "same length"
  )

  # unreadable input does not truncate existing output files
  existing <- paste0(outdir, "a.bed")
  writeLines("keep me", existing)
  expect_error(
    splitFragments(file.path(tempdir(), "no_such_file.tsv.gz"), all_cells[1],
                   "a", "a", outdir, "", 256L, FALSE, FALSE),
    "Cannot open fragment file"
  )
  expect_identical(readLines(existing), "keep me")

  # nor does an input with no records or a corrupt first record
  for (bad in c(write_gz("#header only\n"), write_gz("chr1\t100\n"))) {
    expect_error(
      splitFragments(bad, all_cells[1], "a", "a", outdir, "", 256L, FALSE, FALSE),
      "no fragments|fewer than 4"
    )
    expect_identical(readLines(existing), "keep me")
    out <- tempfile(tmpdir = tempdir())
    expect_error(
      filterCells(bad, out, all_cells, 256L, FALSE),
      "no fragments|fewer than 4"
    )
    expect_false(file.exists(out))
  }
})

test_that("filterCells reports an unwritable output file", {
  expect_error(
    filterCells(fpath, file.path(tempdir(), "does", "not", "exist.tsv"),
                all_cells, 256L, FALSE),
    "Cannot open output file"
  )
})

test_that("groupCommand is silent when verbose = FALSE", {
  msgs <- capture.output(
    counts <- groupCommand(fpath, NULL, 0, FALSE),
    type = "message"
  )
  expect_identical(msgs, character(0))
  msgs_verbose <- capture.output(
    counts <- groupCommand(fpath, NULL, 0, TRUE),
    type = "message"
  )
  expect_true(length(msgs_verbose) > 0)
})

test_that("validateCells errors on I/O problems instead of returning FALSE", {
  expect_error(
    validateCells(file.path(tempdir(), "no_such_file.tsv.gz"), "a", 1, 0, FALSE),
    "Cannot open fragment file"
  )
})

test_that("filterCells and splitFragments copy lines byte-for-byte", {
  # output streams are binary: no newline translation (e.g. on Windows), so
  # LF and CRLF input lines are written back unchanged
  for (eol in c("\n", "\r\n")) {
    text <- paste0(paste(frag_lines, collapse = eol), eol)
    path <- write_gz(text)
    expected <- charToRaw(text)
    tf <- tempfile(tmpdir = tempdir())
    expect_equal(filterCells(path, tf, all_cells, 256L, FALSE), 0)
    expect_identical(readBin(tf, "raw", file.size(tf)), expected)
    outdir <- tempfile(pattern = "split", tmpdir = tempdir())
    dir.create(outdir)
    expect_equal(
      splitFragments(
        path, all_cells, rep("a", length(all_cells)), "a",
        paste0(outdir, .Platform$file.sep), "", 256L, FALSE, FALSE
      ),
      0
    )
    sf <- file.path(outdir, "a.bed")
    expect_identical(readBin(sf, "raw", file.size(sf)), expected)
  }
  # CRLF input gives the same counts as LF input
  expect_identical(
    groupCommand(write_gz(paste0(paste(frag_lines, collapse = "\r\n"), "\r\n")),
                 NULL, 0, FALSE),
    groupCommand(fpath, NULL, 0, FALSE)
  )
})

test_that("line and cell counts must be non-negative whole numbers", {
  for (bad in list(-1, -1L, NA_integer_, NA_real_, NA, 2.5, NaN, -Inf)) {
    expect_error(
      groupCommand(fpath, NULL, bad, FALSE),
      "max_lines must be a non-negative whole number",
      info = format(bad)
    )
    expect_error(
      validateCells(fpath, all_cells, 1, bad, FALSE),
      "max_lines must be a non-negative whole number",
      info = format(bad)
    )
    expect_error(
      validateCells(fpath, all_cells, bad, 0, FALSE),
      "find_n must be a non-negative whole number",
      info = format(bad)
    )
  }
  expect_error(
    validateCells(fpath, all_cells, Inf, 0, FALSE),
    "find_n must be a non-negative whole number"
  )
  expect_error(
    CountFragments(fpath, max_lines = -5, verbose = FALSE),
    "max_lines must be a non-negative whole number, got -5"
  )
  # Inf means no limit; integer and double counts are equivalent
  expect_identical(
    groupCommand(fpath, NULL, Inf, FALSE),
    groupCommand(fpath, NULL, 0, FALSE)
  )
  expect_identical(
    groupCommand(fpath, NULL, 100L, FALSE),
    expected_counts(frag_df[1:100, ])
  )
  expect_true(validateCells(fpath, all_cells, 0L, 0L, FALSE))
  expect_false(validateCells(fpath, all_cells, length(all_cells), 10L, FALSE))
})

test_that("a final line without a newline is not joined to the next file", {
  no_nl <- write_gz(paste(frag_lines[1:3], collapse = "\n"))
  with_nl <- write_gz(frag_text(frag_lines[4:6]))
  outdir <- tempfile(pattern = "split", tmpdir = tempdir())
  dir.create(outdir)
  for (f in c(no_nl, with_nl)) {
    splitFragments(
      f, all_cells, rep("a", length(all_cells)), "a",
      paste0(outdir, .Platform$file.sep), "", 256L, TRUE, FALSE
    )
  }
  expect_identical(readLines(file.path(outdir, "a.bed")), frag_lines[1:6])
  # filterCells output also ends with a newline
  tf <- tempfile(tmpdir = tempdir())
  filterCells(no_nl, tf, all_cells, 256L, FALSE)
  expect_identical(
    readBin(tf, "raw", file.size(tf)),
    charToRaw(frag_text(frag_lines[1:3]))
  )
})

test_that("lines containing NUL bytes are an error for every reader", {
  nul_mid <- c(
    charToRaw(paste0(frag_lines[1], "\n", frag_lines[2])), as.raw(0),
    charToRaw(paste0("junk\n", frag_lines[3], "\n"))
  )
  # NUL in the final line, which has no trailing newline
  nul_last <- c(
    charToRaw(paste0(frag_lines[1], "\n", frag_lines[2])), as.raw(0),
    charToRaw("junk")
  )
  # NUL as the first byte of a line shorter than the previous line
  nul_start <- c(
    charToRaw(paste0(frag_lines[1], "\t", strrep("x", 100), "\n")),
    as.raw(0), charToRaw(paste0(frag_lines[2], "\n"))
  )
  for (bytes in list(nul_mid, nul_last, nul_start)) {
    path <- tempfile(pattern = "frags", tmpdir = tempdir(), fileext = ".gz")
    con <- gzfile(path, open = "wb")
    writeBin(object = bytes, con = con)
    close(con = con)
    expect_error(groupCommand(path, NULL, 0, FALSE), "Line 2 .*NUL byte")
    expect_error(
      validateCells(path, all_cells, length(all_cells) + 1, 0, FALSE),
      "Line 2 .*NUL byte"
    )
    expect_error(
      filterCells(path, tempfile(tmpdir = tempdir()), all_cells, 256L, FALSE),
      "Line 2 .*NUL byte"
    )
    outdir <- tempfile(pattern = "split", tmpdir = tempdir())
    dir.create(outdir)
    expect_error(
      splitFragments(
        path, all_cells, rep("a", length(all_cells)), "a",
        paste0(outdir, .Platform$file.sep), "", 256L, FALSE, FALSE
      ),
      "Line 2 .*NUL byte"
    )
  }
})

test_that("lines of varying length are not mistaken for NUL bytes", {
  # long and short lines alternate, up to a line that exactly fills the
  # 256 byte buffer, so that stale buffer contents would be detected
  pad <- function(n) paste0(frag_lines[1], "\t", strrep("x", n))
  lines <- c(
    pad(255 - nchar(frag_lines[1]) - 2), frag_lines[2], pad(100),
    frag_lines[3], pad(255 - nchar(frag_lines[1]) - 2), frag_lines[4]
  )
  expect_identical(nchar(lines[1]), 254L)
  path <- write_gz(paste(lines, collapse = "\n"))
  tf <- tempfile(tmpdir = tempdir())
  filterCells(path, tf, all_cells, 256L, FALSE)
  expect_identical(readLines(tf), lines)
  cl <- unique(frag_df$cb[1:4])
  expect_true(validateCells(path, cl, length(cl), 0, FALSE))
})

test_that("read counts that cannot be represented exactly are an error", {
  max_exact <- "9007199254740992"  # 2^53
  ok <- groupCommand(
    write_gz(frag_text(paste0("chr1\t100\t200\tCELL\t", max_exact))),
    NULL, 0, FALSE
  )
  expect_identical(ok$reads_count, 2^53)
  expect_error(
    groupCommand(
      write_gz(frag_text(c(
        paste0("chr1\t100\t200\tCELL\t", max_exact),
        "chr1\t100\t200\tCELL\t1"
      ))),
      NULL, 0, FALSE
    ),
    "Line 2 .*total read count for cell 'CELL' exceeds 2\\^53"
  )
  expect_error(
    groupCommand(
      write_gz(frag_text(rep("chr1\t1\t2\tA\t9223372036854775807", 2))),
      NULL, 0, FALSE
    ),
    "Line 1 .*invalid read count"
  )
})

test_that("line length error only suggests buffer_length where it can be set", {
  long <- write_gz(frag_text(paste0(frag_lines[1], strrep("x", 5000))))
  err <- tryCatch(groupCommand(long, NULL, 0, FALSE), error = identity)
  expect_match(conditionMessage(err), "longer than the read buffer")
  expect_false(grepl("buffer_length", conditionMessage(err)))
  err <- tryCatch(validateCells(long, "a", 1, 0, FALSE), error = identity)
  expect_match(conditionMessage(err), "longer than the read buffer")
  expect_false(grepl("buffer_length", conditionMessage(err)))
  expect_error(
    filterCells(long, tempfile(tmpdir = tempdir()), all_cells, 256L, FALSE),
    "increase buffer_length"
  )
})

test_that("splitFragments opens one file per distinct identity", {
  outdir <- tempfile(pattern = "split", tmpdir = tempdir())
  dir.create(outdir)
  cl <- all_cells[1:10]
  id <- rep(c("a", "b"), 5)
  msgs <- capture.output(
    res <- splitFragments(
      fpath, cl, id, c("a", "b", "a"),
      paste0(outdir, .Platform$file.sep), "", 256L, FALSE, TRUE
    ),
    type = "message"
  )
  expect_equal(res, 0)
  expect_true(any(grepl("Splitting into 2 files", msgs)))
  for (g in c("a", "b")) {
    expect_identical(
      readLines(file.path(outdir, paste0(g, ".bed"))),
      frag_lines[frag_df$cb %in% cl[id == g]]
    )
  }
})

test_that("splitFragments reports why an output file cannot be opened", {
  skip_on_os("windows")
  missing_dir <- file.path(tempdir(), "does", "not", "exist", "")
  expect_error(
    splitFragments(fpath, all_cells[1], "a", "a",
                   missing_dir, "", 256L, FALSE, FALSE),
    "Cannot open output file for writing: .*a\\.bed \\(.+\\)"
  )
})

test_that("progress messages count the lines processed", {
  skip_on_cran()
  # the first progress message is printed after 1,000,000 lines, not 999,999
  n_lines <- 999999
  path <- write_gz(frag_text(rep(frag_lines[1], n_lines)))
  msgs <- capture.output(
    res <- filterCells(path, tempfile(tmpdir = tempdir()), "none", 256L, TRUE),
    type = "message"
  )
  expect_false(any(grepl("1 million", msgs)))
  path <- write_gz(frag_text(rep(frag_lines[1], n_lines + 1)))
  msgs <- capture.output(
    res <- filterCells(path, tempfile(tmpdir = tempdir()), "none", 256L, TRUE),
    type = "message"
  )
  expect_true(any(grepl("1 million", msgs)))
})
