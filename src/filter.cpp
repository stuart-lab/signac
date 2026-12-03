#include <Rcpp.h>
#include <zlib.h>
#include <iostream>
#include <fstream>
#include <string>
#include <unordered_set>
#include <vector>
#include "fragment_utils.h"


// [[Rcpp::export]]
int filterCells(
    std::string fragments,
    std::string outfile,
    std::vector<std::string> keep_cells,
    int buffer_length,
    bool verbose = true
) {
  // open the input and read its first record before creating/truncating the
  // output, so that a missing, empty or unreadable input leaves it untouched
  signac::FragmentReader reader(fragments, buffer_length);
  signac::Fields fields;
  std::string cb_seq, line_seq;
  cb_seq.reserve(2048);
  line_seq.reserve(buffer_length);
  if (!reader.next(line_seq)) {
    signac::fail("Fragment file ", fragments, " contains no fragments");
  }
  signac::require_fields(reader, line_seq, 4, fields);

  // binary mode: write lines byte-for-byte (no CRLF translation on Windows)
  std::ofstream ofileHandler;
  ofileHandler.open(outfile.c_str(), std::ios_base::out | std::ios_base::binary);
  if (!ofileHandler.is_open()) {
    signac::fail("Cannot open output file for writing: ", outfile);
  }

  size_t line_counter {0};

  // Hash Map storing the barcodes to keep
  std::unordered_set<std::string> index_hash(keep_cells.begin(), keep_cells.end());

  if (verbose) {
    Rcpp::Rcerr << "Keeping " << index_hash.size()
                << " cell barcodes"
                << std::endl << std::flush;
  }

  // looping over the fragments file
  do {
    signac::require_fields(reader, line_seq, 4, fields);
    cb_seq.assign(fields.ptr[3], fields.len[3]);
    if (index_hash.count(cb_seq) > 0) {
      signac::write_record(ofileHandler, line_seq);
      if (!ofileHandler) {
        signac::fail("Error writing to output file ", outfile);
      }
    }

    line_counter += 1;
    signac::report_progress(line_counter, verbose);
    if (line_counter % 2000000 == 0) {
      Rcpp::checkUserInterrupt();
    }
  } while (reader.next(line_seq));

  ofileHandler.close();
  if (ofileHandler.fail()) {
    signac::fail("Error writing to output file ", outfile);
  }

  return 0;
}
