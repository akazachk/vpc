/**
 * @file TokenIO.hpp
 * @brief Helpers shared by the plain-text file formats of CutIO.hpp and DisjunctionIO.hpp
 *
 * Files are whitespace-separated tokens; doubles are written with "%.17g", so they read back bit-for-bit identical.
 * A file is gzip-compressed if its name ends in ".gz"; reading detects compression automatically.
 */
#pragma once

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <algorithm> // min
#include <string>

#include <zlib.h>

namespace TokenIO {

inline bool endsWith(const std::string& str, const std::string& suffix) {
  return str.size() >= suffix.size()
    && str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}

/// Replace whitespace so that a name is a single token
inline std::string toToken(const std::string& name) {
  if (name.empty()) return "UNKNOWN";
  std::string tok = name;
  for (char& c : tok) {
    if (std::isspace(static_cast<unsigned char>(c))) c = '_';
  }
  return tok;
}

inline void appendDouble(std::string& line, const double val) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), " %.17g", val);
  line += buf;
}

inline void appendInt(std::string& line, const long val) {
  char buf[32];
  std::snprintf(buf, sizeof(buf), " %ld", val);
  line += buf;
}

/// Whitespace tokenizer over the full file contents, with helpers that report what went wrong
class Tokenizer {
  public:
    explicit Tokenizer(const std::string& text) : text_(text), pos_(0) {}

    bool next(std::string& tok) {
      while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) pos_++;
      if (pos_ >= text_.size()) return false;
      const size_t start = pos_;
      while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_]))) pos_++;
      tok = text_.substr(start, pos_ - start);
      return true;
    }

    bool expect(const std::string& keyword, std::string& error_msg) {
      std::string tok;
      if (!next(tok)) {
        error_msg = "unexpected end of file; expected \"" + keyword + "\"";
        return false;
      }
      if (tok != keyword) {
        error_msg = "expected \"" + keyword + "\" but found \"" + tok + "\"";
        return false;
      }
      return true;
    }

    bool readString(std::string& val, const std::string& what, std::string& error_msg) {
      if (!next(val)) {
        error_msg = "unexpected end of file while reading " + what;
        return false;
      }
      return true;
    }

    bool readInt(long& val, const std::string& what, std::string& error_msg) {
      std::string tok;
      if (!readString(tok, what, error_msg)) return false;
      char* end = nullptr;
      errno = 0;
      val = std::strtol(tok.c_str(), &end, 10);
      if (errno != 0 || end == tok.c_str() || *end != '\0') {
        error_msg = "could not parse integer for " + what + " from \"" + tok + "\"";
        return false;
      }
      return true;
    }

    bool readDouble(double& val, const std::string& what, std::string& error_msg) {
      std::string tok;
      if (!readString(tok, what, error_msg)) return false;
      char* end = nullptr;
      val = std::strtod(tok.c_str(), &end); // ERANGE is fine: overflow gives +/-HUGE_VAL, which is what was written
      if (end == tok.c_str() || *end != '\0') {
        error_msg = "could not parse number for " + what + " from \"" + tok + "\"";
        return false;
      }
      return true;
    }

    /// Read "KEYWORD <int>"
    bool readKeyInt(const std::string& keyword, long& val, std::string& error_msg) {
      return expect(keyword, error_msg) && readInt(val, keyword, error_msg);
    }

    /// Read "KEYWORD <double>"
    bool readKeyDouble(const std::string& keyword, double& val, std::string& error_msg) {
      return expect(keyword, error_msg) && readDouble(val, keyword, error_msg);
    }

  private:
    const std::string& text_;
    size_t pos_;
}; /* Tokenizer */


/// Escape \p str as one token that reads back exactly: it is enclosed in double quotes,
/// and whitespace, '%', '"', and other bytes that are not printable ASCII are written as %XX (hex)
inline std::string escapeString(const std::string& str) {
  static const char* const HEX = "0123456789ABCDEF";
  std::string tok = "\"";
  for (const char c : str) {
    const unsigned char uc = static_cast<unsigned char>(c);
    if (uc <= 32 || uc >= 127 || c == '%' || c == '"') {
      tok += '%';
      tok += HEX[uc >> 4];
      tok += HEX[uc & 15];
    } else {
      tok += c;
    }
  }
  tok += '"';
  return tok;
} /* escapeString */

/// Undo #escapeString; returns false if \p tok is not a valid escaped string
inline bool unescapeString(const std::string& tok, std::string& str) {
  str.clear();
  if (tok.size() < 2 || tok.front() != '"' || tok.back() != '"') return false;
  auto hexValue = [](const char c) -> int {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    return -1;
  };
  for (size_t pos = 1; pos + 1 < tok.size(); pos++) {
    if (tok[pos] == '"') return false;
    if (tok[pos] != '%') {
      str += tok[pos];
      continue;
    }
    if (pos + 3 >= tok.size()) return false;
    const int hi = hexValue(tok[pos + 1]), lo = hexValue(tok[pos + 2]);
    if (hi < 0 || lo < 0) return false;
    str += static_cast<char>(hi * 16 + lo);
    pos += 2;
  }
  return true;
} /* unescapeString */

/// Read all of \p filename (compressed or not) into \p text; on failure, \p error_msg describes the problem
inline bool readTextFile(const std::string& filename, std::string& text, std::string& error_msg) {
  text.clear();
  gzFile file = gzopen(filename.c_str(), "rb");
  if (!file) {
    error_msg = "could not open \"" + filename + "\" for reading";
    return false;
  }
  char buf[1 << 16];
  int num_read;
  while ((num_read = gzread(file, buf, sizeof(buf))) > 0) {
    text.append(buf, num_read);
  }
  const bool read_error = (num_read < 0);
  gzclose(file);
  if (read_error) {
    error_msg = "error while reading \"" + filename + "\"";
    return false;
  }
  return true;
} /* readTextFile */

/// Write \p text to \p filename (gzip-compressed if the name ends in ".gz"); on failure, \p error_msg describes the problem
inline bool writeTextFile(const std::string& filename, const std::string& text, std::string& error_msg) {
  // "T" = transparent (no compression) for names that do not end in .gz
  const char* mode = endsWith(filename, ".gz") ? "wb6" : "wbT";
  gzFile file = gzopen(filename.c_str(), mode);
  if (!file) {
    error_msg = "could not open \"" + filename + "\" for writing";
    return false;
  }
  bool ok = true;
  size_t pos = 0;
  while (ok && pos < text.size()) {
    const unsigned len = static_cast<unsigned>(std::min<size_t>(text.size() - pos, 1u << 20));
    if (gzwrite(file, text.data() + pos, len) != static_cast<int>(len)) ok = false;
    pos += len;
  }
  if (gzclose(file) != Z_OK) ok = false;
  if (!ok) {
    error_msg = "error while writing \"" + filename + "\"";
  }
  return ok;
} /* writeTextFile */

} // namespace TokenIO
