# Build tests/testdata/fragments_hexamer.tsv.gz
#
# InsertionBias requires every one of the 4096 hexamers to be observed among the
# Tn5 insertions in the region, which the 200 bundled fragments cannot satisfy.
# This file contains the bundled fragments plus one extra fragment per hexamer,
# placed so that its start insertion (bases raw - 2 to raw + 3) covers the first
# occurrence of that hexamer in chr1:1-1000000 of the bundled FASTA (every
# hexamer occurs within the first 1 Mb).
#
# Run from the package root: Rscript data-raw/hexamer_fragments.R

library(Signac)
library(GenomicRanges)

genome <- Rsamtools::FaFile(
  system.file("extdata", "chr1_start.fa", package = "Signac")
)
cells <- colnames(x = atac_small)

chr.seq <- as.character(
  x = Biostrings::getSeq(genome, GRanges("chr1:1-1000000"))[[1]]
)
n <- nchar(x = chr.seq)
hex <- toupper(x = substring(text = chr.seq, first = 1:(n - 5), last = 6:n))
pos <- which(!duplicated(x = hex) & !grepl(pattern = "[^ACGT]", x = hex))
stopifnot(length(x = pos) == 4096)

hex.frags <- data.frame(
  chr = "chr1",
  start = pos + 2L,
  end = pos + 102L,
  cell = rep_len(x = cells, length.out = length(x = pos)),
  count = 1L
)
bundled <- utils::read.table(
  file = system.file("extdata", "fragments.tsv.gz", package = "Signac"),
  sep = "\t", comment.char = "#", col.names = colnames(x = hex.frags)
)
frags <- rbind(bundled, hex.frags)
frags <- frags[order(frags$chr, frags$start, frags$end), ]

tsv <- "tests/testdata/fragments_hexamer.tsv"
utils::write.table(
  x = frags, file = tsv, sep = "\t", quote = FALSE,
  row.names = FALSE, col.names = FALSE
)
gz <- Rsamtools::bgzip(file = tsv, dest = paste0(tsv, ".gz"), overwrite = TRUE)
Rsamtools::indexTabix(file = gz, format = "bed")
unlink(x = tsv)
