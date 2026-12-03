#include <Rcpp.h>
#include <zlib.h>
#include <climits>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include "fragment_utils.h"

// [[Rcpp::export]]
SEXP groupCommand(
    std::string fragments,
    Rcpp::Nullable<Rcpp::StringVector> some_whitelist_cells = R_NilValue,
    double max_lines = 0,
    bool verbose = true
) {
  // determine if we read the whole file or the first n lines
  const size_t max_lines_n = signac::as_count(max_lines, "max_lines", true);
  bool read_part {false};
  if (max_lines_n > 0) {
    read_part = true;
  }

  // opening gzipped compressed stream
  signac::FragmentReader reader(fragments, 4096, false);

  size_t line_counter {0};

  // Hash Map storing the count data
  std::unordered_map<std::string, size_t> index_hash;

  bool has_whitelist {false};
  size_t num_whitelist_cells {0};
  if (some_whitelist_cells.isNotNull()) {
    has_whitelist = true;
    Rcpp::StringVector whitelist_cells(some_whitelist_cells);
    for (R_xlen_t i=0; i<whitelist_cells.size(); i++) {
      // keep indices contiguous if the whitelist contains duplicates
      index_hash.emplace(
        Rcpp::as<std::string>(whitelist_cells[i]), index_hash.size()
      );
    }

    num_whitelist_cells = index_hash.size();
    if (verbose) {
      Rcpp::Rcerr << "Found " << num_whitelist_cells
                  << " cell barcodes"
                  << std::endl << std::flush;
    }
  }

  std::string cb_seq, line_seq;
  cb_seq.reserve(2048);
  line_seq.reserve(4096);
  signac::Fields fields;

  // metadata from fragments file
  long long start, end, reads;
  std::vector<uint64_t> freq_count, mono_nuc_count, nuc_free_count, read_count;
  // if we have external cells reserve the size
  if (has_whitelist) {
    freq_count.assign(num_whitelist_cells, 0);
    mono_nuc_count.assign(num_whitelist_cells, 0);
    nuc_free_count.assign(num_whitelist_cells, 0);
    read_count.assign(num_whitelist_cells, 0);
  }

  if (!reader.next(line_seq)) {
    signac::fail("Fragment file ", fragments, " contains no fragments");
  }

  // looping over the fragments file
  do {
    signac::require_fields(reader, line_seq, 5, fields);

    // genomic coordinates must fit in a 32-bit signed integer (GRanges/tabix)
    if (!signac::parse_integer(fields.ptr[1], fields.len[1], 0, INT_MAX, start)) {
      signac::fail("Line ", reader.line_number(), " of fragment file ", fragments,
                   ": invalid start coordinate '",
                   std::string(fields.ptr[1], fields.len[1]),
                   "' (expected an integer between 0 and ", INT_MAX, ")");
    }
    if (!signac::parse_integer(fields.ptr[2], fields.len[2], 0, INT_MAX, end)) {
      signac::fail("Line ", reader.line_number(), " of fragment file ", fragments,
                   ": invalid end coordinate '",
                   std::string(fields.ptr[2], fields.len[2]),
                   "' (expected an integer between 0 and ", INT_MAX, ")");
    }
    if (end < start) {
      signac::fail("Line ", reader.line_number(), " of fragment file ", fragments,
                   ": end coordinate (", end, ") is less than start coordinate (",
                   start, ")");
    }
    if (!signac::parse_integer(fields.ptr[4], fields.len[4], 0,
                               static_cast<long long>(signac::kMaxExactCount),
                               reads)) {
      signac::fail("Line ", reader.line_number(), " of fragment file ", fragments,
                   ": invalid read count '",
                   std::string(fields.ptr[4], fields.len[4]),
                   "' (expected a non-negative integer no greater than 2^53)");
    }
    cb_seq.assign(fields.ptr[3], fields.len[3]);

    long long frag_length = end - start;
    uint8_t nuc_free_inc = frag_length < 147 ? 1: 0;
    uint8_t mono_inc = (frag_length >= 147) and (frag_length < 294) ? 1: 0;

    // index of the cellular barcode
    size_t cb_idx = index_hash.size();
    auto it = index_hash.find(cb_seq);
    if (it == index_hash.end()) {
      if (not has_whitelist) {
        // extracting the index
        index_hash[cb_seq] = cb_idx;

        // increment the count
        freq_count.emplace_back(1);
        mono_nuc_count.emplace_back(mono_inc);
        nuc_free_count.emplace_back(nuc_free_inc);
        read_count.emplace_back(static_cast<uint64_t>(reads));
      }
    } else {
      // extracting the index
      cb_idx = it->second;
      if (static_cast<uint64_t>(reads) >
            signac::kMaxExactCount - read_count[cb_idx]) {
        signac::fail("Line ", reader.line_number(), " of fragment file ",
                     fragments, ": total read count for cell '", cb_seq,
                     "' exceeds 2^53 and cannot be represented exactly");
      }

      // increment the count
      freq_count[cb_idx] += 1;
      if (mono_inc > 0) mono_nuc_count[cb_idx] += mono_inc;
      if (nuc_free_inc > 0) nuc_free_count[cb_idx] += nuc_free_inc;
      read_count[cb_idx] += static_cast<uint64_t>(reads);
    }

    line_counter += 1;
    if (read_part) {
      if (line_counter >= max_lines_n) {
        break;
      }
    }

    signac::report_progress(line_counter, verbose);
    if (line_counter % 2000000 == 0) {
      Rcpp::checkUserInterrupt();
    }
  } while (reader.next(line_seq));

  // Back to line
  if (verbose) {
    Rcpp::Rcerr << "\n" << std::flush;
  }

  // extracting cellular barcode names
  std::vector<std::string> keys(index_hash.size());
  for (const auto& kv : index_hash) {
    keys[kv.second] = kv.first;
  }

  // creating data frame and returning
  Rcpp::DataFrame cb_groups = Rcpp::DataFrame::create(
    Rcpp::Named("CB") = keys,
    Rcpp::Named("frequency_count") = freq_count,
    Rcpp::Named("mononucleosomal") = mono_nuc_count,
    Rcpp::Named("nucleosome_free") = nuc_free_count,
    Rcpp::Named("reads_count") = read_count);

  return (cb_groups);
}
