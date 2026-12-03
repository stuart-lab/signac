#include <Rcpp.h>
#include <zlib.h>
#include <string>
#include <unordered_set>
#include <vector>
#include "fragment_utils.h"

// Returns TRUE once find_n of the requested cells have been seen, FALSE if
// the file (or the first max_lines lines) ends first. I/O and format errors
// raise an R error.
// [[Rcpp::export]]
bool validateCells(
    std::string fragments,
    std::vector<std::string> cells,
    double find_n,
    double max_lines = 0,
    bool verbose = true
) {
  const size_t find_n_n = signac::as_count(find_n, "find_n");

  // determine if we read the whole file or the first n lines
  const size_t max_lines_n = signac::as_count(max_lines, "max_lines", true);
  bool read_part {false};
  if (max_lines_n > 0) {
    read_part = true;
  }

  // opening gzipped compressed stream
  signac::FragmentReader reader(fragments, 4096, false);

  size_t line_counter {0};
  size_t total_seen {0};

  // Hash Map storing the barcodes to look for
  std::unordered_set<std::string> index_hash(cells.begin(), cells.end());

  // work out how many cells we need to see before returning true
  size_t ncell = index_hash.size();
  if (verbose) {
    Rcpp::Rcerr << "Checking for " << ncell
                << " cell barcodes"
                << std::endl << std::flush;
  }

  std::string cb_seq, line_seq;
  cb_seq.reserve(2048);
  line_seq.reserve(4096);
  signac::Fields fields;

  if (!reader.next(line_seq)) {
    signac::fail("Fragment file ", fragments, " contains no fragments");
  }

  // looping over the fragments file
  do {
    signac::require_fields(reader, line_seq, 4, fields);
    cb_seq.assign(fields.ptr[3], fields.len[3]);
    auto it = index_hash.find(cb_seq);
    if (it != index_hash.end()) {
      // cell exists in the set, remove from hash map
      index_hash.erase(it);
      total_seen++;
    }

    if (total_seen >= find_n_n) {
      return(true);
    }

    line_counter += 1;
    if (read_part) {
      if (line_counter >= max_lines_n) {
        return(false);
      }
    }

    if (line_counter % 2000000 == 0) {
      Rcpp::checkUserInterrupt();
    }
  } while (reader.next(line_seq));

  return (false);
}
