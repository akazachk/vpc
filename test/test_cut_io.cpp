/**
 * @file test_cut_io.cpp
 * @brief Unit test for writeCutsToFile / readCutsFromFile (CutIO.hpp)
 *
 * Needs only Osi, CoinUtils, and zlib. Build and run with `make unit_test_cutio`,
 * or directly, e.g.:
 *   g++ -std=c++17 -Iinclude -isystem /usr/include/coin test/test_cut_io.cpp src/cut/CutIO.cpp -lOsi -lCoinUtils -lz -o test_cut_io
 */
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>

#include "CutIO.hpp"

namespace {
int num_failures = 0;

void check(bool cond, const std::string& what) {
  if (!cond) {
    std::printf("FAIL: %s\n", what.c_str());
    num_failures++;
  }
}

bool sameBits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

/// Exact comparison of two sets of cuts (bitwise on doubles)
bool sameCuts(const OsiCuts& a, const OsiCuts& b) {
  if (a.sizeRowCuts() != b.sizeRowCuts()) return false;
  for (int i = 0; i < a.sizeRowCuts(); i++) {
    const OsiRowCut* ca = a.rowCutPtr(i);
    const OsiRowCut* cb = b.rowCutPtr(i);
    if (!sameBits(ca->lb(), cb->lb()) || !sameBits(ca->ub(), cb->ub())) return false;
    const int n = ca->row().getNumElements();
    if (n != cb->row().getNumElements()) return false;
    for (int el = 0; el < n; el++) {
      if (ca->row().getIndices()[el] != cb->row().getIndices()[el]) return false;
      if (!sameBits(ca->row().getElements()[el], cb->row().getElements()[el])) return false;
    }
  }
  return true;
}

bool fileStartsWithGzipMagic(const std::string& filename) {
  FILE* f = std::fopen(filename.c_str(), "rb");
  if (!f) return false;
  unsigned char magic[2] = {0, 0};
  const size_t n = std::fread(magic, 1, 2, f);
  std::fclose(f);
  return n == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
}

void writeText(const std::string& filename, const std::string& text) {
  FILE* f = std::fopen(filename.c_str(), "w");
  std::fputs(text.c_str(), f);
  std::fclose(f);
}

/// Three rounds: random dense-ish cuts, an empty round, and cuts with awkward values
void makeCuts(CutFileInfo& info, std::vector<OsiCuts>& cuts) {
  const int n = 50;
  info.instance = "test instance"; // contains a space on purpose
  info.num_cols = n;
  info.lp_obj = 1. / 3.;
  info.rounds.resize(3);
  cuts.assign(3, OsiCuts());

  std::mt19937 rng(12345);
  std::uniform_real_distribution<double> unif(-1e3, 1e3);
  for (int c = 0; c < 20; c++) {
    std::vector<int> ind;
    std::vector<double> val;
    for (int j = 0; j < n; j++) {
      if (rng() % 3 == 0) {
        ind.push_back(j);
        val.push_back(unif(rng));
      }
    }
    OsiRowCut cut;
    cut.setRow(ind.size(), ind.data(), val.data(), false);
    cut.setLb(unif(rng));
    cut.setUb(std::numeric_limits<double>::max()); // what COIN_DBL_MAX is
    cuts[0].insert(cut);
    info.rounds[0].cut_type.push_back("VPC");
    info.rounds[0].obj_type.push_back(c % 2 ? "TIGHT_POINTS" : "UNIT_VECTORS");
  }
  info.rounds[0].num_disj_terms = 8;
  info.rounds[0].vpc_round = true;
  info.rounds[0].num_disj = 1;
  info.rounds[0].best_disj_obj = 12.345678901234567;
  info.rounds[0].worst_disj_obj = 99.5;
  info.rounds[0].root_obj = 0.1;
  info.rounds[0].num_root_bounds_changed = 3;
  info.rounds[0].exit_reason = "CUT_LIMIT";
  info.rounds[0].gen_time = 1.25;
  info.rounds[0].stats = {{"NUM_OBJ_TRIED", 7.}, {"DISJ_AVG_NUM_TERMS", 7.5}, {"with space", 1. / 7.}};

  info.rounds[1].exit_reason = "NO_CUTS_LIKELY"; // empty round
  info.rounds[1].vpc_round = false; // a GMIC-only round
  info.rounds[2].vpc_round = true;

  const double vals[] = {1. / 3., -0., 4.9406564584124654e-324, 1e-300, -1.7976931348623157e308, 0.1};
  const int idx[] = {0, 7, 13, 21, 42, n - 1};
  OsiRowCut cut;
  cut.setRow(6, idx, vals, false);
  cut.setLb(-std::numeric_limits<double>::infinity());
  cut.setUb(std::numeric_limits<double>::infinity());
  cuts[2].insert(cut);
  OsiRowCut empty_row; // a cut with no nonzeros
  empty_row.setLb(0.);
  cuts[2].insert(empty_row);
  info.rounds[2].cut_type = {"OPTIMALITY_CUT", "ONE_SIDED_CUT"};
  info.rounds[2].obj_type = {"OBJ_CUT"}; // wrong size on purpose: written as UNKNOWN
}

void testRoundTrip(const std::string& filename, bool expect_gzip) {
  CutFileInfo info;
  std::vector<OsiCuts> cuts;
  makeCuts(info, cuts);
  std::string err;
  check(writeCutsToFile(filename, info, cuts, err), "write " + filename + ": " + err);
  check(fileStartsWithGzipMagic(filename) == expect_gzip, "compression of " + filename);

  CutFileInfo info2;
  std::vector<OsiCuts> cuts2;
  check(readCutsFromFile(filename, info2, cuts2, err), "read " + filename + ": " + err);
  check(info2.instance == "test_instance", "instance name");
  check(info2.num_cols == info.num_cols, "num_cols");
  check(sameBits(info2.lp_obj, info.lp_obj), "lp_obj");
  check(info2.rounds.size() == 3 && cuts2.size() == 3, "number of rounds");
  if (cuts2.size() != 3 || info2.rounds.size() != 3) return;
  for (int r = 0; r < 3; r++) {
    check(sameCuts(cuts[r], cuts2[r]), "cuts in round " + std::to_string(r) + " of " + filename);
  }
  const CutFileRoundInfo& a = info.rounds[0];
  const CutFileRoundInfo& b = info2.rounds[0];
  check(info2.version == CutFileInfo::VERSION, "version read back");
  check(info2.rounds[0].vpc_round && !info2.rounds[1].vpc_round && info2.rounds[2].vpc_round, "VPC round flags");
  check(a.num_disj_terms == b.num_disj_terms && a.num_disj == b.num_disj
      && sameBits(a.best_disj_obj, b.best_disj_obj) && sameBits(a.worst_disj_obj, b.worst_disj_obj)
      && sameBits(a.root_obj, b.root_obj) && a.num_root_bounds_changed == b.num_root_bounds_changed
      && a.exit_reason == b.exit_reason && sameBits(a.gen_time, b.gen_time)
      && a.cut_type == b.cut_type && a.obj_type == b.obj_type, "round 0 metadata");
  check(b.stats.size() == 3 && b.stats[0].first == "NUM_OBJ_TRIED" && sameBits(b.stats[0].second, 7.)
      && b.stats[2].first == "with_space" && sameBits(b.stats[2].second, 1. / 7.), "round 0 stats");
  check(info2.rounds[1].stats.empty(), "round 1 has no stats");
  check(info2.rounds[1].exit_reason == "NO_CUTS_LIKELY" && cuts2[1].sizeRowCuts() == 0, "empty round");
  check(info2.rounds[2].cut_type == std::vector<std::string>({"OPTIMALITY_CUT", "ONE_SIDED_CUT"}), "round 2 cut types");
  check(info2.rounds[2].obj_type == std::vector<std::string>({"UNKNOWN", "UNKNOWN"}), "round 2 missing obj types");
  std::remove(filename.c_str());
}

void expectReadFailure(const std::string& name, const std::string& text, const std::string& expected_in_msg) {
  const std::string filename = "test_cut_io_bad.txt";
  writeText(filename, text);
  CutFileInfo info;
  std::vector<OsiCuts> cuts;
  std::string err;
  const bool ok = readCutsFromFile(filename, info, cuts, err);
  check(!ok, name + ": should fail");
  check(err.find(expected_in_msg) != std::string::npos, name + ": message \"" + err + "\" lacks \"" + expected_in_msg + "\"");
  std::remove(filename.c_str());
}

/// A version 2 file with one round of \p num_cuts cuts, whose round record has the given fields
std::string roundV2(const std::string& num_cuts, const std::string& disj_terms, const std::string& vpc_round,
    const std::string& num_disj, const std::string& num_changed) {
  return "VPC_CUT_FILE 2\nINSTANCE x\nNUM_COLS 3\nLP_OBJ 0\nNUM_ROUNDS 1\n"
    "ROUND 0 NUM_CUTS " + num_cuts + " DISJ_TERMS " + disj_terms + " VPC_ROUND " + vpc_round + " NUM_DISJ " + num_disj
    + " BEST_DISJ_OBJ 0 WORST_DISJ_OBJ 0 ROOT_OBJ 0 NUM_ROOT_BOUNDS_CHANGED " + num_changed
    + " EXIT_REASON SUCCESS GEN_TIME 0 NUM_STATS 0\n";
}

/// Read \p text and return the first round's VPC round flag (or fail the check)
bool readVpcRound(const std::string& name, const std::string& text) {
  const std::string filename = "test_cut_io_flag.txt";
  writeText(filename, text);
  CutFileInfo info;
  std::vector<OsiCuts> cuts;
  std::string err;
  const bool ok = readCutsFromFile(filename, info, cuts, err);
  std::remove(filename.c_str());
  check(ok && info.rounds.size() == 1, name + ": should read: " + err);
  return ok && !info.rounds.empty() && info.rounds[0].vpc_round;
}

/// Version 2 checks (#79): the VPC round flag, counts out of range, repeated column indices, empty files
void testVersion2() {
  expectReadFailure("DISJ_TERMS wraps", roundV2("0", "4294967304", "1", "1", "0") + "END\n", "DISJ_TERMS 4294967304 out of range");
  expectReadFailure("negative NUM_DISJ", roundV2("0", "8", "1", "-3", "0") + "END\n", "NUM_DISJ -3 out of range");
  expectReadFailure("NUM_ROOT_BOUNDS_CHANGED too large", roundV2("0", "8", "1", "1", "2147483648") + "END\n",
      "NUM_ROOT_BOUNDS_CHANGED 2147483648 out of range");
  expectReadFailure("VPC_ROUND not 0 or 1", roundV2("0", "8", "2", "1", "0") + "END\n", "VPC_ROUND 2 out of range");
  expectReadFailure("cuts in a GMIC-only round", roundV2("1", "8", "0", "1", "0") + "CUT VPC USER 1 inf 1 0 1.0\nEND\n",
      "VPC_ROUND 0 (GMIC-only round) but NUM_CUTS 1");
  expectReadFailure("VPC_ROUND missing in version 2", "VPC_CUT_FILE 2\nINSTANCE x\nNUM_COLS 3\nLP_OBJ 0\nNUM_ROUNDS 1\n"
      "ROUND 0 NUM_CUTS 0 DISJ_TERMS 8 NUM_DISJ 1 BEST_DISJ_OBJ 0 WORST_DISJ_OBJ 0 ROOT_OBJ 0 "
      "NUM_ROOT_BOUNDS_CHANGED 0 EXIT_REASON SUCCESS GEN_TIME 0 NUM_STATS 0\nEND\n", "expected \"VPC_ROUND\"");
  expectReadFailure("repeated column", roundV2("1", "8", "1", "1", "0") + "CUT VPC USER 1 inf 3 2 1.0 0 1.0 2 3.0\nEND\n",
      "column index 2 appears more than once");

  // The flag is read as written; a negative DISJ_TERMS is allowed (the parameter allows it)
  check(readVpcRound("v2 VPC round", roundV2("0", "0", "1", "0", "0") + "END\n"), "v2: VPC round with 0 terms and 0 cuts");
  check(!readVpcRound("v2 GMIC round", roundV2("0", "8", "0", "0", "0") + "END\n"), "v2: GMIC-only round");
  check(readVpcRound("v2 negative terms", roundV2("0", "-2", "1", "0", "0") + "END\n"), "v2: negative DISJ_TERMS");

  // Version 1: a round is a VPC round if DISJ_TERMS is not 0 or it has cuts
  const std::string header1 = "VPC_CUT_FILE 1\nINSTANCE x\nNUM_COLS 3\nLP_OBJ 0\nNUM_ROUNDS 1\n";
  const std::string rest1 = " BEST_DISJ_OBJ 0 WORST_DISJ_OBJ 0 ROOT_OBJ 0 NUM_ROOT_BOUNDS_CHANGED 0 EXIT_REASON SUCCESS GEN_TIME 0 NUM_STATS 0\n";
  check(readVpcRound("v1 terms", header1 + "ROUND 0 NUM_CUTS 0 DISJ_TERMS 8 NUM_DISJ 0" + rest1 + "END\n"), "v1: DISJ_TERMS 8 is a VPC round");
  check(readVpcRound("v1 cuts", header1 + "ROUND 0 NUM_CUTS 1 DISJ_TERMS 0 NUM_DISJ 0" + rest1 + "CUT VPC USER 1 inf 1 0 1\nEND\n"),
      "v1: a round with cuts is a VPC round");
  check(!readVpcRound("v1 GMIC", header1 + "ROUND 0 NUM_CUTS 0 DISJ_TERMS 0 NUM_DISJ 0" + rest1 + "END\n"), "v1: GMIC-only round");

  // A file with no rounds (written when a run ends before cuts are generated) reads back
  const std::string filename = "test_cut_io_empty.txt";
  CutFileInfo info;
  info.instance = "empty";
  info.num_cols = 5;
  std::string err;
  check(writeCutsToFile(filename, info, std::vector<OsiCuts>(), err), "write empty file: " + err);
  CutFileInfo info2;
  std::vector<OsiCuts> cuts2;
  check(readCutsFromFile(filename, info2, cuts2, err) && info2.rounds.empty() && cuts2.empty() && info2.num_cols == 5,
      "read empty file: " + err);
  std::remove(filename.c_str());
}

void testErrors() {
  const std::string header = "VPC_CUT_FILE 1\nINSTANCE x\nNUM_COLS 3\nLP_OBJ 0\nNUM_ROUNDS 1\n";
  const std::string round = "ROUND 0 NUM_CUTS 1 DISJ_TERMS 2 NUM_DISJ 1 BEST_DISJ_OBJ 0 WORST_DISJ_OBJ 0 ROOT_OBJ 0 "
    "NUM_ROOT_BOUNDS_CHANGED 0 EXIT_REASON SUCCESS GEN_TIME 0 NUM_STATS 1 NUM_OBJ_TRIED 3\n";
  expectReadFailure("not a cut file", "hello\n", "not a VPC cut file");
  expectReadFailure("wrong version", "VPC_CUT_FILE 3\n", "unsupported cut file version 3");
  expectReadFailure("version 0", "VPC_CUT_FILE 0\n", "unsupported cut file version 0");
  expectReadFailure("index out of range", header + round + "CUT VPC USER 1 inf 1 3 1.0\nEND\n", "column index 3 outside [0, 3)");
  expectReadFailure("bad number", header + round + "CUT VPC USER 1 inf 1 0 abc\nEND\n", "could not parse number");
  expectReadFailure("truncated", header + round + "CUT VPC USER 1 inf 2 0 1.0\n", "unexpected end of file");
  expectReadFailure("missing END", header + round + "CUT VPC USER 1 inf 1 0 1.0\n", "expected \"END\"");
  expectReadFailure("too few cuts", header + round + "END\n", "expected \"CUT\"");
  expectReadFailure("missing stat value", header + "ROUND 0 NUM_CUTS 0 DISJ_TERMS 2 NUM_DISJ 1 BEST_DISJ_OBJ 0 WORST_DISJ_OBJ 0 ROOT_OBJ 0 "
      "NUM_ROOT_BOUNDS_CHANGED 0 EXIT_REASON SUCCESS GEN_TIME 0 NUM_STATS 1 A x\nEND\n", "could not parse number for statistic value");

  // A valid hand-written file parses
  const std::string filename = "test_cut_io_good.txt";
  writeText(filename, header + round + "CUT VPC USER 1 inf 2 0 1.5 2 -2\nEND\n");
  CutFileInfo info;
  std::vector<OsiCuts> cuts;
  std::string err;
  check(readCutsFromFile(filename, info, cuts, err), "hand-written file: " + err);
  // Compare bits rather than use std::isinf, which -ffast-math (used in release builds) may fold to false
  check(cuts.size() == 1 && cuts[0].sizeRowCuts() == 1 && sameBits(cuts[0].rowCutPtr(0)->ub(), std::numeric_limits<double>::infinity())
      && cuts[0].rowCutPtr(0)->row().getNumElements() == 2, "hand-written file contents");
  std::remove(filename.c_str());

  check(!readCutsFromFile("does_not_exist.txt", info, cuts, err), "missing file should fail");

  // Mismatched rounds on write
  CutFileInfo winfo;
  winfo.rounds.resize(2);
  std::vector<OsiCuts> wcuts(1);
  check(!writeCutsToFile("test_cut_io_unused.txt", winfo, wcuts, err), "write with mismatched rounds should fail");
}
} // namespace

int main() {
  testRoundTrip("test_cut_io_plain.txt", false);
  testRoundTrip("test_cut_io_comp.txt.gz", true);
  testErrors();
  testVersion2();
  if (num_failures == 0) {
    std::printf("test_cut_io: all tests passed\n");
    return 0;
  }
  std::printf("test_cut_io: %d failure(s)\n", num_failures);
  return 1;
}
