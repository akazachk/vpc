/**
 * @file CutIO.cpp
 * @brief Save cuts to a file and load them back (see CutIO.hpp for the format)
 */
#include "CutIO.hpp"

#include <algorithm> // adjacent_find, sort
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <limits>

#include <zlib.h>

#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>

namespace {

bool endsWith(const std::string& str, const std::string& suffix) {
  return str.size() >= suffix.size()
    && str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}

/// Replace whitespace so that a name is a single token
std::string toToken(const std::string& name) {
  if (name.empty()) return "UNKNOWN";
  std::string tok = name;
  for (char& c : tok) {
    if (std::isspace(static_cast<unsigned char>(c))) c = '_';
  }
  return tok;
}

void appendDouble(std::string& line, const double val) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), " %.17g", val);
  line += buf;
}

void appendInt(std::string& line, const long val) {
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

} // namespace

bool writeCutsToFile(const std::string& filename, const CutFileInfo& info,
    const std::vector<OsiCuts>& cuts_by_round, std::string& error_msg) {
  if (cuts_by_round.size() != info.rounds.size()) {
    error_msg = "number of rounds of cuts (" + std::to_string(cuts_by_round.size())
      + ") does not match number of round records (" + std::to_string(info.rounds.size()) + ")";
    return false;
  }

  // "T" = transparent (no compression) for names that do not end in .gz
  const char* mode = endsWith(filename, ".gz") ? "wb6" : "wbT";
  gzFile file = gzopen(filename.c_str(), mode);
  if (!file) {
    error_msg = "could not open \"" + filename + "\" for writing";
    return false;
  }

  bool ok = true;
  auto writeLine = [&](std::string& line) {
    line += '\n';
    if (ok && gzwrite(file, line.data(), static_cast<unsigned>(line.size())) != static_cast<int>(line.size())) {
      ok = false;
    }
  };

  std::string line;
  line = "VPC_CUT_FILE"; appendInt(line, CutFileInfo::VERSION); writeLine(line);
  line = "INSTANCE " + toToken(info.instance); writeLine(line);
  line = "NUM_COLS"; appendInt(line, info.num_cols); writeLine(line);
  line = "LP_OBJ"; appendDouble(line, info.lp_obj); writeLine(line);
  line = "NUM_ROUNDS"; appendInt(line, static_cast<long>(info.rounds.size())); writeLine(line);

  for (size_t round_ind = 0; ok && round_ind < info.rounds.size(); round_ind++) {
    const CutFileRoundInfo& round = info.rounds[round_ind];
    const OsiCuts& cuts = cuts_by_round[round_ind];
    const int num_cuts = cuts.sizeRowCuts();
    const bool have_types = static_cast<int>(round.cut_type.size()) == num_cuts;
    const bool have_objs = static_cast<int>(round.obj_type.size()) == num_cuts;

    line = "ROUND"; appendInt(line, static_cast<long>(round_ind));
    line += " NUM_CUTS"; appendInt(line, num_cuts);
    line += " DISJ_TERMS"; appendInt(line, round.num_disj_terms);
    line += " VPC_ROUND"; appendInt(line, round.vpc_round ? 1 : 0);
    line += " NUM_DISJ"; appendInt(line, round.num_disj);
    line += " BEST_DISJ_OBJ"; appendDouble(line, round.best_disj_obj);
    line += " WORST_DISJ_OBJ"; appendDouble(line, round.worst_disj_obj);
    line += " ROOT_OBJ"; appendDouble(line, round.root_obj);
    line += " NUM_ROOT_BOUNDS_CHANGED"; appendInt(line, round.num_root_bounds_changed);
    line += " EXIT_REASON " + toToken(round.exit_reason);
    line += " GEN_TIME"; appendDouble(line, round.gen_time);
    line += " NUM_STATS"; appendInt(line, static_cast<long>(round.stats.size()));
    for (const auto& stat : round.stats) {
      line += ' ';
      line += toToken(stat.first);
      appendDouble(line, stat.second);
    }
    writeLine(line);

    for (int cut_ind = 0; ok && cut_ind < num_cuts; cut_ind++) {
      const OsiRowCut* const cut = cuts.rowCutPtr(cut_ind);
      const int nnz = cut->row().getNumElements();
      const int* ind = cut->row().getIndices();
      const double* val = cut->row().getElements();
      line = "CUT ";
      line += have_types ? toToken(round.cut_type[cut_ind]) : "UNKNOWN";
      line += ' ';
      line += have_objs ? toToken(round.obj_type[cut_ind]) : "UNKNOWN";
      appendDouble(line, cut->lb());
      appendDouble(line, cut->ub());
      appendInt(line, nnz);
      for (int el = 0; el < nnz; el++) {
        appendInt(line, ind[el]);
        appendDouble(line, val[el]);
      }
      writeLine(line);
    }
  }
  line = "END"; writeLine(line);

  if (gzclose(file) != Z_OK) ok = false;
  if (!ok) {
    error_msg = "error while writing \"" + filename + "\"";
  }
  return ok;
} /* writeCutsToFile */

bool readCutsFromFile(const std::string& filename, CutFileInfo& info,
    std::vector<OsiCuts>& cuts_by_round, std::string& error_msg) {
  info = CutFileInfo();
  cuts_by_round.clear();

  // Read the whole file; gzread handles both compressed and uncompressed files
  gzFile file = gzopen(filename.c_str(), "rb");
  if (!file) {
    error_msg = "could not open \"" + filename + "\" for reading";
    return false;
  }
  std::string text;
  {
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
  }

  Tokenizer tk(text);
  std::string err;
  long version = 0, num_cols = 0, num_rounds = 0;
  if (!tk.readKeyInt("VPC_CUT_FILE", version, err)) {
    error_msg = "\"" + filename + "\" is not a VPC cut file: " + err;
    return false;
  }
  if (version < 1 || version > CutFileInfo::VERSION) {
    error_msg = "unsupported cut file version " + std::to_string(version)
      + " (expected 1 to " + std::to_string(CutFileInfo::VERSION) + ")";
    return false;
  }
  if (!tk.expect("INSTANCE", err) || !tk.readString(info.instance, "INSTANCE", err)
      || !tk.readKeyInt("NUM_COLS", num_cols, err)
      || !tk.readKeyDouble("LP_OBJ", info.lp_obj, err)
      || !tk.readKeyInt("NUM_ROUNDS", num_rounds, err)) {
    error_msg = "bad header in \"" + filename + "\": " + err;
    return false;
  }
  if (num_cols < 0 || num_rounds < 0) {
    error_msg = "bad header in \"" + filename + "\": negative NUM_COLS or NUM_ROUNDS";
    return false;
  }
  if (num_cols > std::numeric_limits<int>::max() || num_rounds > std::numeric_limits<int>::max()) {
    error_msg = "bad header in \"" + filename + "\": NUM_COLS or NUM_ROUNDS too large";
    return false;
  }
  info.num_cols = static_cast<int>(num_cols);
  info.version = static_cast<int>(version);
  // Counts read from the file are not trusted for allocation (a corrupt count could exhaust memory):
  // containers grow as records are read, and a short file fails with a parse error

  std::vector<int> ind;
  std::vector<double> val;
  std::vector<int> sorted_ind; // to reject a column index repeated within a cut
  for (long round_ind = 0; round_ind < num_rounds; round_ind++) {
    info.rounds.emplace_back();
    cuts_by_round.emplace_back();
    CutFileRoundInfo& round = info.rounds.back();
    long file_round_ind = -1, num_cuts = 0, disj_terms = 0, vpc_round = -1, num_disj = 0, num_changed = 0;
    if (!tk.readKeyInt("ROUND", file_round_ind, err)
        || !tk.readKeyInt("NUM_CUTS", num_cuts, err)
        || !tk.readKeyInt("DISJ_TERMS", disj_terms, err)
        || (version >= 2 && !tk.readKeyInt("VPC_ROUND", vpc_round, err))
        || !tk.readKeyInt("NUM_DISJ", num_disj, err)
        || !tk.readKeyDouble("BEST_DISJ_OBJ", round.best_disj_obj, err)
        || !tk.readKeyDouble("WORST_DISJ_OBJ", round.worst_disj_obj, err)
        || !tk.readKeyDouble("ROOT_OBJ", round.root_obj, err)
        || !tk.readKeyInt("NUM_ROOT_BOUNDS_CHANGED", num_changed, err)
        || !tk.expect("EXIT_REASON", err) || !tk.readString(round.exit_reason, "EXIT_REASON", err)
        || !tk.readKeyDouble("GEN_TIME", round.gen_time, err)) {
      error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename + "\": " + err;
      return false;
    }
    long num_stats = 0;
    if (!tk.readKeyInt("NUM_STATS", num_stats, err) || num_stats < 0) {
      if (num_stats < 0) err = "negative NUM_STATS";
      error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename + "\": " + err;
      return false;
    }
    for (long stat_ind = 0; stat_ind < num_stats; stat_ind++) {
      std::pair<std::string, double> stat;
      if (!tk.readString(stat.first, "statistic name", err)
          || !tk.readDouble(stat.second, "statistic value", err)) {
        error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename + "\": " + err;
        return false;
      }
      round.stats.push_back(stat);
    }
    if (file_round_ind != round_ind || num_cuts < 0) {
      error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename
        + "\": round index " + std::to_string(file_round_ind) + ", number of cuts " + std::to_string(num_cuts);
      return false;
    }
    // Check counts before they are cast to int (#79)
    const long int_max = std::numeric_limits<int>::max();
    const long int_min = std::numeric_limits<int>::min();
    std::string bad_count;
    if (disj_terms < int_min || disj_terms > int_max) bad_count = "DISJ_TERMS " + std::to_string(disj_terms);
    else if (num_disj < 0 || num_disj > int_max) bad_count = "NUM_DISJ " + std::to_string(num_disj);
    else if (num_changed < 0 || num_changed > int_max) bad_count = "NUM_ROOT_BOUNDS_CHANGED " + std::to_string(num_changed);
    else if (version >= 2 && vpc_round != 0 && vpc_round != 1) bad_count = "VPC_ROUND " + std::to_string(vpc_round);
    if (!bad_count.empty()) {
      error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename
        + "\": " + bad_count + " out of range";
      return false;
    }
    if (version >= 2 && vpc_round == 0 && num_cuts > 0) {
      error_msg = "bad record for round " + std::to_string(round_ind) + " in \"" + filename
        + "\": VPC_ROUND 0 (GMIC-only round) but NUM_CUTS " + std::to_string(num_cuts);
      return false;
    }
    round.num_disj_terms = static_cast<int>(disj_terms);
    // A version 1 file does not say whether a round was a VPC round; use the rule the code had then
    round.vpc_round = (version >= 2) ? (vpc_round == 1) : (disj_terms != 0 || num_cuts > 0);
    round.num_disj = static_cast<int>(num_disj);
    round.num_root_bounds_changed = static_cast<int>(num_changed);

    for (long cut_ind = 0; cut_ind < num_cuts; cut_ind++) {
      const std::string where = "cut " + std::to_string(cut_ind) + " of round " + std::to_string(round_ind);
      double lb = 0., ub = 0.;
      long nnz = 0;
      round.cut_type.emplace_back();
      round.obj_type.emplace_back();
      if (!tk.expect("CUT", err)
          || !tk.readString(round.cut_type.back(), "cut type", err)
          || !tk.readString(round.obj_type.back(), "objective type", err)
          || !tk.readDouble(lb, "lb", err)
          || !tk.readDouble(ub, "ub", err)
          || !tk.readInt(nnz, "number of nonzeros", err)) {
        error_msg = "bad " + where + " in \"" + filename + "\": " + err;
        return false;
      }
      if (nnz < 0 || nnz > num_cols) {
        error_msg = "bad " + where + " in \"" + filename + "\": " + std::to_string(nnz) + " nonzeros";
        return false;
      }
      ind.clear();
      val.clear();
      for (long el = 0; el < nnz; el++) {
        long col = -1;
        double coeff = 0.;
        if (!tk.readInt(col, "column index", err) || !tk.readDouble(coeff, "coefficient", err)) {
          error_msg = "bad " + where + " in \"" + filename + "\": " + err;
          return false;
        }
        if (col < 0 || col >= num_cols) {
          error_msg = "bad " + where + " in \"" + filename + "\": column index " + std::to_string(col)
            + " outside [0, " + std::to_string(num_cols) + ")";
          return false;
        }
        ind.push_back(static_cast<int>(col));
        val.push_back(coeff);
      }
      sorted_ind = ind;
      std::sort(sorted_ind.begin(), sorted_ind.end());
      const auto repeated = std::adjacent_find(sorted_ind.begin(), sorted_ind.end());
      if (repeated != sorted_ind.end()) {
        error_msg = "bad " + where + " in \"" + filename + "\": column index " + std::to_string(*repeated)
          + " appears more than once";
        return false;
      }
      OsiRowCut cut;
      cut.setRow(static_cast<int>(nnz), ind.data(), val.data(), false);
      cut.setLb(lb);
      cut.setUb(ub);
      cuts_by_round.back().insert(cut);
    }
  }
  if (!tk.expect("END", err)) {
    error_msg = "bad end of \"" + filename + "\": " + err;
    return false;
  }
  return true;
} /* readCutsFromFile */
