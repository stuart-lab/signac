#include <Rcpp.h>
#include <zlib.h>
#include <cerrno>
#include <cstring>
#include <iostream>
#include <fstream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#include "fragment_utils.h"


// [[Rcpp::export]]
int splitFragments(
    std::string fragments,
    std::vector<std::string> cells,
    std::vector<std::string> idents,
    std::vector<std::string> unique_idents,
    std::string outdir,
    std::string suffix,
    int buffer_length,
    bool append = false,
    bool verbose = true
) {
  // cells and idents should be the same length and order
  if (cells.size() != idents.size()) {
    signac::fail("cells and idents must be the same length (got ",
                 cells.size(), " cells and ", idents.size(), " idents)");
  }

  // ident -> output stream index; duplicated idents share one stream so that
  // no file is opened (and truncated) twice
  std::vector<std::string> out_idents;
  std::unordered_map<std::string, size_t> ident_index;
  ident_index.reserve(unique_idents.size());
  for (size_t i = 0; i < unique_idents.size(); i++) {
    if (ident_index.emplace(unique_idents[i], out_idents.size()).second) {
      out_idents.push_back(unique_idents[i]);
    }
  }
  const size_t num_idents = out_idents.size();

  // cell -> output stream index (last occurrence of a cell wins)
  std::unordered_map<std::string, size_t> cellmap;
  cellmap.reserve(cells.size());
  for (size_t i = 0; i < cells.size(); ++i) {
    auto it = ident_index.find(idents[i]);
    if (it == ident_index.end()) {
      signac::fail("Identity '", idents[i], "' of cell '", cells[i],
                   "' is not present in unique_idents");
    }
    cellmap[cells[i]] = it->second;
  }

  // open the input and read its first record before creating/truncating any
  // output, so that a missing, empty or unreadable input leaves them untouched
  signac::FragmentReader reader(fragments, buffer_length);
  signac::Fields fields;
  std::string cb_seq, line_seq;
  cb_seq.reserve(32);
  line_seq.reserve(buffer_length);
  if (!reader.next(line_seq)) {
    signac::fail("Fragment file ", fragments, " contains no fragments");
  }
  signac::require_fields(reader, line_seq, 4, fields);

  // open one output file for each unique ident
  std::vector<std::string> filenames;
  std::vector<std::unique_ptr<std::ofstream>> streams;
  filenames.reserve(num_idents);
  streams.reserve(num_idents);
  for (size_t i = 0; i < num_idents; i++) {
    std::string fileName = outdir + out_idents[i] + suffix + ".bed";
    std::unique_ptr<std::ofstream> out(new std::ofstream);

    // binary mode: write lines byte-for-byte (no CRLF translation on Windows)
    errno = 0;
    if (append) {
      out->open(fileName.c_str(),
                std::ios_base::out | std::ios_base::app | std::ios_base::binary);
    } else {
      out->open(fileName.c_str(),
                std::ios_base::out | std::ios_base::trunc | std::ios_base::binary);
    }
    if (!out->is_open()) {
      const int err = errno;
      signac::fail("Cannot open output file for writing: ", fileName,
                   err != 0 ? std::string(" (") + std::strerror(err) + ")" : "",
                   err == EMFILE || err == ENFILE
                     ? std::string("; ") + std::to_string(num_idents) +
                       " output files must be open at once, try splitting " +
                       "fewer groups or raising the open file limit"
                     : "");
    }

    filenames.push_back(fileName);
    streams.push_back(std::move(out));
  }

  size_t line_counter {0};

  if (verbose) {
    Rcpp::Rcerr << "Keeping " << cellmap.size()
                << " cell barcodes"
                << std::endl << std::flush;

    Rcpp::Rcerr << "Splitting into " << num_idents
                << " files"
                << std::endl << std::flush;
  }

  // looping over the fragments file
  do {
    signac::require_fields(reader, line_seq, 4, fields);
    cb_seq.assign(fields.ptr[3], fields.len[3]);
    auto it = cellmap.find(cb_seq);
    if (it != cellmap.end()) {
      std::ofstream& out = *streams[it->second];
      signac::write_record(out, line_seq);
      if (!out) {
        signac::fail("Error writing to output file ", filenames[it->second]);
      }
    }

    line_counter += 1;
    signac::report_progress(line_counter, verbose);
    if (line_counter % 2000000 == 0) {
      Rcpp::checkUserInterrupt();
    }
  } while (reader.next(line_seq));

  // flush and close outputs, reporting any write failure
  for (size_t i = 0; i < num_idents; i++) {
    streams[i]->close();
    if (streams[i]->fail()) {
      signac::fail("Error writing to output file ", filenames[i]);
    }
  }

  return 0;
}
