// Shared helpers for the fragment file parsers (filter.cpp, group.cpp,
// split.cpp, validate.cpp).
//
// FragmentReader owns the gzFile handle (closed by the destructor on every
// path, including Rcpp::stop() and Rcpp::checkUserInterrupt() unwinding),
// skips leading '#' header lines of any length and blank lines, reports zlib
// errors such as truncated input, and tracks the physical line number so that
// format errors can name the offending line.

#ifndef SIGNAC_FRAGMENT_UTILS_H
#define SIGNAC_FRAGMENT_UTILS_H

#include <Rcpp.h>
#include <zlib.h>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

namespace signac {

// Throw an R error with a message built from stream-able parts
template <typename... Args>
[[noreturn]] inline void fail(const Args&... args) {
  std::ostringstream msg;
  using expander = int[];
  (void)expander{0, ((void)(msg << args), 0)...};
  Rcpp::stop(msg.str());
}

class FragmentReader {
public:
  FragmentReader(const std::string& path, int buffer_length)
    : path_(path), fh_(NULL), line_number_(0), in_header_(true) {
    if (buffer_length < 2) {
      fail("buffer_length must be at least 2, got ", buffer_length);
    }
    buffer_.resize(static_cast<size_t>(buffer_length));
    errno = 0;
    fh_ = gzopen(path.c_str(), "rb");
    if (fh_ == NULL) {
      fail("Cannot open fragment file: ", path,
           errno != 0 ? std::string(" (") + std::strerror(errno) + ")" : "");
    }
  }

  ~FragmentReader() {
    if (fh_ != NULL) {
      gzclose(fh_);
    }
  }

  FragmentReader(const FragmentReader&) = delete;
  FragmentReader& operator=(const FragmentReader&) = delete;

  // Read the next data record into `line`, exactly as it appears in the file
  // (including the trailing newline when present). Leading '#' header lines
  // and blank lines are skipped. Returns false at a clean end of file and
  // throws an R error on any read error, including truncated gzip input.
  bool next(std::string& line) {
    while (read_physical_line(line)) {
      if (is_blank(line)) {
        continue;
      }
      if (in_header_ && line[0] == '#') {
        continue;
      }
      in_header_ = false;
      return true;
    }
    return false;
  }

  // Physical line number (1-based) of the line most recently read
  size_t line_number() const { return line_number_; }

  const std::string& path() const { return path_; }

private:
  std::string path_;
  gzFile fh_;
  std::vector<char> buffer_;
  size_t line_number_;
  bool in_header_;

  static bool is_blank(const std::string& line) {
    for (char c : line) {
      if (c != '\n' && c != '\r' && c != ' ' && c != '\t') {
        return false;
      }
    }
    return true;
  }

  // Treat anything other than Z_OK / Z_STREAM_END as a failure. A truncated
  // gzip stream is reported by zlib as Z_BUF_ERROR ("unexpected end of
  // file") while gzgets() just signals end of input.
  void check_error() {
    int errnum = Z_OK;
    const char* zmsg = gzerror(fh_, &errnum);
    if (errnum == Z_OK || errnum == Z_STREAM_END) {
      return;
    }
    std::string detail;
    if (errnum == Z_ERRNO) {
      detail = std::strerror(errno);
    } else if (zmsg != NULL) {
      detail = zmsg;
      // zlib prefixes its message with "<path>: "; the path is reported below
      const std::string prefix = path_ + ": ";
      if (detail.compare(0, prefix.size(), prefix) == 0) {
        detail.erase(0, prefix.size());
      }
    }
    fail("Error reading fragment file ", path_, " near line ",
         line_number_ + 1, ": ", detail,
         errnum == Z_BUF_ERROR ? " (the file may be truncated or corrupt)" : "");
  }

  // Read one complete physical line, which may span several buffer fills.
  // Header lines may be any length; a data line longer than the buffer is an
  // error, since buffer_length is documented to bound the line length.
  bool read_physical_line(std::string& line) {
    line.clear();
    const size_t cap = buffer_.size();
    while (true) {
      char* res = gzgets(fh_, buffer_.data(), static_cast<int>(cap));
      if (res == NULL) {
        check_error();
        if (line.empty()) {
          return false;  // clean end of file
        }
        break;  // final line without a trailing newline
      }
      size_t n = std::strlen(buffer_.data());
      if (!line.empty() && !(in_header_ && line[0] == '#')) {
        fail("Line ", line_number_ + 1, " of fragment file ", path_,
             " is longer than the read buffer (", cap,
             " bytes); increase buffer_length");
      }
      line.append(buffer_.data(), n);
      if (n > 0 && buffer_[n - 1] == '\n') {
        break;
      }
      if (n + 1 < cap) {
        // gzgets stopped before filling the buffer without reaching a
        // newline: end of input or a read error
        check_error();
        if (!line.empty()) {
          break;
        }
      }
      // buffer filled without a newline: keep reading this line
    }
    ++line_number_;
    return true;
  }
};

// Locate up to `max_fields` tab-separated fields in `line` (the trailing
// "\n" / "\r\n" is excluded). Returns the number of fields found.
struct Fields {
  static const size_t kMax = 5;
  const char* ptr[kMax];
  size_t len[kMax];
  size_t n;
};

inline size_t split_fields(const std::string& line, size_t max_fields, Fields& f) {
  size_t end = line.size();
  while (end > 0 && (line[end - 1] == '\n' || line[end - 1] == '\r')) {
    --end;
  }
  if (max_fields > Fields::kMax) {
    max_fields = Fields::kMax;
  }
  const char* s = line.data();
  size_t pos = 0;
  f.n = 0;
  while (f.n < max_fields && pos <= end) {
    size_t next = pos;
    while (next < end && s[next] != '\t') {
      ++next;
    }
    f.ptr[f.n] = s + pos;
    f.len[f.n] = next - pos;
    ++f.n;
    if (next >= end) {
      break;
    }
    pos = next + 1;
  }
  return f.n;
}

// Split a data line and require at least `required` fields
inline void require_fields(const FragmentReader& reader, const std::string& line,
                           size_t required, Fields& f) {
  if (split_fields(line, required, f) < required) {
    fail("Line ", reader.line_number(), " of fragment file ", reader.path(),
         " has fewer than ", required, " tab-separated fields");
  }
}

// Parse a whole field as a base-10 integer in [min_value, max_value]
inline bool parse_integer(const char* s, size_t len, long long min_value,
                          long long max_value, long long& out) {
  if (len == 0) {
    return false;
  }
  // the field is followed by '\t', '\r', '\n' or the terminating NUL of the
  // line string, so strtoll stops at or before the field boundary
  char* endptr = NULL;
  errno = 0;
  long long value = std::strtoll(s, &endptr, 10);
  if (endptr != s + len || errno == ERANGE) {
    return false;
  }
  if (value < min_value || value > max_value) {
    return false;
  }
  out = value;
  return true;
}

// Line counter to stderr for long-running loops (matches previous output)
inline void report_progress(size_t line_counter, bool verbose) {
  if (!verbose) {
    return;
  }
  if (line_counter % 10000000 == 0) {
    Rcpp::Rcerr << "\r                                                  ";
  }
  if (line_counter % 1000000 == 0) {
    Rcpp::Rcerr << "\rDone Processing " << line_counter / 1000000
                << " million lines";
  }
}

}  // namespace signac

#endif
