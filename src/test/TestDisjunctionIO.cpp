/**
 * @file TestDisjunctionIO.cpp
 * @brief Unit tests for the Disjunction fields added for full trees and reuse (P4) and for saving and loading a disjunction
 */
#include <cstdio>  // remove
#include <cstring> // memcmp
#include <limits>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h> // getpid

#include "catch.hpp"
#include "TestUtility.hpp"

#include <CoinWarmStartBasis.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>

#include "DisjunctionIO.hpp"
#include "PartialBBDisjunction.hpp"
#include "SolverHelper.hpp" // initializeSolver
#include "VPCParameters.hpp"

namespace {

bool sameDouble(const double a, const double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool sameDoubles(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); i++) {
    if (!sameDouble(a[i], b[i])) return false;
  }
  return true;
}

bool sameBasis(const CoinWarmStart* const a, const CoinWarmStart* const b) {
  if (!a || !b) return a == b;
  const CoinWarmStartBasis* const x = dynamic_cast<const CoinWarmStartBasis*>(a);
  const CoinWarmStartBasis* const y = dynamic_cast<const CoinWarmStartBasis*>(b);
  if (!x || !y) return false;
  if (x->getNumStructural() != y->getNumStructural() || x->getNumArtificial() != y->getNumArtificial()) return false;
  for (int i = 0; i < x->getNumStructural(); i++) {
    if (x->getStructStatus(i) != y->getStructStatus(i)) return false;
  }
  for (int i = 0; i < x->getNumArtificial(); i++) {
    if (x->getArtifStatus(i) != y->getArtifStatus(i)) return false;
  }
  return true;
}

bool sameIneqs(const std::vector<OsiRowCut>& a, const std::vector<OsiRowCut>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); i++) {
    if (!sameDouble(a[i].lb(), b[i].lb()) || !sameDouble(a[i].ub(), b[i].ub())) return false;
    const int nnz = a[i].row().getNumElements();
    if (nnz != b[i].row().getNumElements()) return false;
    for (int el = 0; el < nnz; el++) {
      if (a[i].row().getIndices()[el] != b[i].row().getIndices()[el]) return false;
      if (!sameDouble(a[i].row().getElements()[el], b[i].row().getElements()[el])) return false;
    }
  }
  return true;
}

/// Check that every field of the Disjunction base class is the same (doubles bit-for-bit)
void checkSameDisjunction(const Disjunction& a, const Disjunction& b, const bool with_bases) {
  CHECK(a.name == b.name);
  CHECK(a.id == b.id);
  CHECK(a.num_terms == b.num_terms);
  CHECK(a.num_pruned_terms == b.num_pruned_terms);
  CHECK(a.num_infeasible_terms == b.num_infeasible_terms);
  CHECK(a.built_as_full_tree == b.built_as_full_tree);
  CHECK(sameDouble(a.best_obj, b.best_obj));
  CHECK(sameDouble(a.worst_obj, b.worst_obj));
  CHECK(sameDouble(a.integer_obj, b.integer_obj));
  CHECK(sameDouble(a.root_obj, b.root_obj));
  CHECK(sameDoubles(a.integer_sol, b.integer_sol));
  CHECK(a.common_changed_var == b.common_changed_var);
  CHECK(a.common_changed_bound == b.common_changed_bound);
  CHECK(sameDoubles(a.common_changed_value, b.common_changed_value));
  CHECK(sameIneqs(a.common_ineqs, b.common_ineqs));
  REQUIRE(a.terms.size() == b.terms.size());
  for (size_t t = 0; t < a.terms.size(); t++) {
    INFO("term " << t);
    const DisjunctiveTerm& x = a.terms[t];
    const DisjunctiveTerm& y = b.terms[t];
    CHECK(sameDouble(x.obj, y.obj));
    CHECK(x.changed_var == y.changed_var);
    CHECK(x.changed_bound == y.changed_bound);
    CHECK(sameDoubles(x.changed_value, y.changed_value));
    CHECK(x.is_feasible == y.is_feasible);
    CHECK(x.type == y.type);
    CHECK(x.name == y.name);
    CHECK(sameIneqs(x.ineqs, y.ineqs));
    if (with_bases) {
      CHECK(sameBasis(x.basis, y.basis));
      CHECK(sameBasis(x.basis_extended, y.basis_extended));
    } else {
      CHECK(y.basis == NULL);
      CHECK(y.basis_extended == NULL);
    }
  }
}

std::string readAll(const std::string& filename) {
  std::ifstream in(filename);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

void writeAll(const std::string& filename, const std::string& text) {
  std::ofstream out(filename);
  out << text;
}

/// Prefix for the files a test writes (removed by the test)
std::string tmpPrefix() {
  return "/tmp/vpc_test_disj_io_" + std::to_string(static_cast<long>(getpid())) + "_";
}

/// Build a partial branch-and-bound disjunction with up to 8 terms on bm23 (as with -d 8)
void buildBm23Disjunction(OsiSolverInterface*& solver, PartialBBDisjunction& disj) {
  const std::string filename = requireInstance("bm23.mps.gz");
  solver = nullptr;
  initializeSolver(solver, filename, 0, 60., NULL);
  REQUIRE(solver != nullptr);
  solver->initialSolve();
  REQUIRE(solver->isProvenOptimal());

  VPCParametersNamespace::VPCParameters params;
  params.set(VPCParametersNamespace::DISJ_TERMS, 8);
  disj = PartialBBDisjunction(params);
  REQUIRE(disj.prepareDisjunction(solver) == DisjExitReason::SUCCESS_EXIT);
  REQUIRE(disj.num_terms >= 2);
  REQUIRE(static_cast<int>(disj.terms.size()) == disj.num_terms);
}

/// Fill the fields added in P4, with names that need escaping; basis_extended comes from a solve with the term's rows added
void fillNewFields(const OsiSolverInterface* const solver, PartialBBDisjunction& disj) {
  disj.name = "bm23 partial tree \"d8\" 100%";
  disj.num_pruned_terms = 3;
  disj.num_infeasible_terms = 1;
  disj.built_as_full_tree = true;
  int num_extended = 0;
  for (int t = 0; t < static_cast<int>(disj.terms.size()); t++) {
    DisjunctiveTerm& term = disj.terms[t];
    term.type = (t % 3 == 0) ? "leaf" : ((t % 3 == 1) ? "pruned" : "");
    term.name = "term " + std::to_string(t) + "\t(x >= 1)\n%";
    if (!term.is_feasible) continue;
    OsiSolverInterface* termSolver = nullptr;
    disj.getSolverForTerm(termSolver, t, solver, false, 1e-3, NULL);
    REQUIRE(termSolver != nullptr);
    CHECK(termSolver->isProvenOptimal());
    term.basis_extended = termSolver->getWarmStart();
    delete termSolver;
    num_extended++;
  }
  REQUIRE(num_extended > 0);
  const int ind[2] = {0, 1};
  const double val[2] = {1.5, -0.1};
  OsiRowCut ineq;
  ineq.setRow(2, ind, val);
  ineq.setLb(-1e30);
  ineq.setUb(0.3);
  disj.common_ineqs.push_back(ineq);
  disj.terms[0].ineqs.push_back(ineq);
}

} // namespace

TEST_CASE("New Disjunction fields have defaults and are copied", "[disjunction][io]") {
  OsiSolverInterface* solver = nullptr;
  PartialBBDisjunction disj;
  buildBm23Disjunction(solver, disj);

  // Defaults: existing code does not set the new fields
  CHECK(disj.num_pruned_terms == 0);
  CHECK(disj.num_infeasible_terms == 0);
  CHECK(!disj.built_as_full_tree);
  for (const DisjunctiveTerm& term : disj.terms) {
    CHECK(term.type.empty());
    CHECK(term.name.empty());
    CHECK(term.basis_extended == NULL);
  }

  fillNewFields(solver, disj);

  SECTION("copy constructor, assignment, and clone") {
    PartialBBDisjunction copy(disj);
    checkSameDisjunction(disj, copy, true);
    PartialBBDisjunction assigned;
    assigned = disj;
    checkSameDisjunction(disj, assigned, true);
    Disjunction* cloned = disj.clone();
    checkSameDisjunction(disj, *cloned, true);
    delete cloned;
  }

  SECTION("setupAsNew resets the new fields") {
    PartialBBDisjunction copy(disj);
    copy.setupAsNew();
    CHECK(copy.num_pruned_terms == 0);
    CHECK(copy.num_infeasible_terms == 0);
    CHECK(!copy.built_as_full_tree);
    CHECK(copy.terms.empty());
  }

  SECTION("getSolverForTerm warm-starts from basis_extended when the term's constraints are added as rows") {
    for (int t = 0; t < static_cast<int>(disj.terms.size()); t++) {
      if (!disj.terms[t].is_feasible) continue;
      OsiSolverInterface* termSolver = nullptr;
      disj.getSolverForTerm(termSolver, t, solver, false, 1e-3, NULL, true);
      REQUIRE(termSolver != nullptr);
      CHECK(termSolver->isProvenOptimal());
      CHECK(termSolver->getIterationCount() == 0);
      delete termSolver;
    }
  }

  delete solver;
}

TEST_CASE("A disjunction is saved and loaded exactly", "[disjunction][io]") {
  OsiSolverInterface* solver = nullptr;
  PartialBBDisjunction disj;
  buildBm23Disjunction(solver, disj);
  fillNewFields(solver, disj);

  DisjFileInfo info;
  info.instance = "bm23";
  info.num_cols = solver->getNumCols();
  const std::string prefix = tmpPrefix();
  std::string err;

  for (const std::string ext : {".txt", ".txt.gz"}) {
    INFO("extension " << ext);
    const std::string file1 = prefix + "disj" + ext;
    const std::string file2 = prefix + "disj2" + ext;
    REQUIRE(writeDisjunctionToFile(file1, info, disj, err, true));

    PartialBBDisjunction loaded;
    loaded.terms.resize(2); // replaced by the load
    DisjFileInfo loaded_info;
    REQUIRE(readDisjunctionFromFile(file1, loaded_info, loaded, err));
    CHECK(loaded_info.instance == info.instance);
    CHECK(loaded_info.num_cols == info.num_cols);
    checkSameDisjunction(disj, loaded, true);

    // Saving the loaded disjunction gives the same file
    REQUIRE(writeDisjunctionToFile(file2, loaded_info, loaded, err, true));
    if (ext == ".txt") {
      CHECK(readAll(file1) == readAll(file2));
    }
    std::remove(file1.c_str());
    std::remove(file2.c_str());
  }

  SECTION("without bases") {
    const std::string file = prefix + "disj_nobasis.txt";
    REQUIRE(writeDisjunctionToFile(file, info, disj, err, false));
    PartialBBDisjunction loaded;
    DisjFileInfo loaded_info;
    REQUIRE(readDisjunctionFromFile(file, loaded_info, loaded, err));
    checkSameDisjunction(disj, loaded, false);
    std::remove(file.c_str());
  }

  SECTION("errors") {
    // A column index outside [0, num_cols) is refused on write
    DisjFileInfo bad_info = info;
    bad_info.num_cols = 2;
    CHECK(!writeDisjunctionToFile(prefix + "bad.txt", bad_info, disj, err));
    CHECK(!err.empty());
    std::remove((prefix + "bad.txt").c_str());

    const std::string good_file = prefix + "good.txt";
    REQUIRE(writeDisjunctionToFile(good_file, info, disj, err));
    const std::string text = readAll(good_file);
    std::remove(good_file.c_str());

    std::vector<std::string> bad_texts;
    bad_texts.push_back(text.substr(0, text.size() / 2)); // truncated
    {
      std::string bad = text;
      bad.replace(bad.find("VPC_DISJ_FILE 1"), 15, "VPC_DISJ_FILE 9"); // unknown version
      bad_texts.push_back(bad);
    }
    {
      std::string bad = text;
      bad[bad.find(" S", bad.find("BASIS 1")) + 2] = 'Q'; // bad basis status
      bad_texts.push_back(bad);
    }
    {
      std::string bad = text;
      bad.replace(bad.find("NUM_COLS 27"), 11, "NUM_COLS 26"); // basis size and column indices no longer fit
      bad_texts.push_back(bad);
    }
    const std::string bad_file = prefix + "bad.txt";
    for (size_t i = 0; i < bad_texts.size(); i++) {
      INFO("bad file " << i);
      writeAll(bad_file, bad_texts[i]);
      PartialBBDisjunction loaded(disj);
      DisjFileInfo loaded_info;
      err.clear();
      CHECK(!readDisjunctionFromFile(bad_file, loaded_info, loaded, err));
      CHECK(!err.empty());
      checkSameDisjunction(disj, loaded, true); // unchanged on failure
    }
    std::remove(bad_file.c_str());

    PartialBBDisjunction loaded;
    DisjFileInfo loaded_info;
    CHECK(!readDisjunctionFromFile(prefix + "missing.txt", loaded_info, loaded, err));
  }

  delete solver;
}

TEST_CASE("Special values, an empty term, and malformed files", "[disjunction][io]") {
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double subnormal = std::numeric_limits<double>::denorm_min() * 3.;
  REQUIRE(subnormal != 0.);
  // -0 from its bit pattern, since -ffast-math may fold the literal -0. to +0
  double neg_zero;
  const unsigned long long neg_zero_bits = 0x8000000000000000ULL;
  std::memcpy(&neg_zero, &neg_zero_bits, sizeof(double));

  PartialBBDisjunction disj;
  disj.name = "name with spaces and non-ASCII: \xC3\xBC \xE2\x88\x9E \xFF";
  disj.num_terms = 2;
  disj.best_obj = -inf;
  disj.worst_obj = inf;
  disj.integer_obj = nan;
  disj.root_obj = neg_zero;
  disj.integer_sol = { neg_zero, subnormal, -subnormal };
  disj.common_changed_var = { 2 };
  disj.common_changed_bound = { 1 };
  disj.common_changed_value = { subnormal };
  disj.terms.resize(2); // terms[0] stays empty: no bounds, inequalities, bases, type, or name
  disj.terms[1].obj = neg_zero;
  disj.terms[1].is_feasible = true;
  disj.terms[1].changed_var = { 0, 1 };
  disj.terms[1].changed_bound = { 0, 1 };
  disj.terms[1].changed_value = { inf, -inf };
  disj.terms[1].name = "x0 >= inf \xCE\xB1";

  DisjFileInfo info;
  info.instance = "inst with spaces \xC3\xA9";
  info.num_cols = 3;
  const std::string prefix = tmpPrefix();
  const std::string file = prefix + "special.txt";
  std::string err;
  REQUIRE(writeDisjunctionToFile(file, info, disj, err));
  PartialBBDisjunction loaded;
  DisjFileInfo loaded_info;
  REQUIRE(readDisjunctionFromFile(file, loaded_info, loaded, err));
  CHECK(loaded_info.instance == info.instance);
  checkSameDisjunction(disj, loaded, true);
  CHECK(std::memcmp(&loaded.root_obj, &neg_zero_bits, sizeof(double)) == 0); // still -0
  CHECK(loaded.terms[0].changed_var.empty());
  const std::string text = readAll(file);
  std::remove(file.c_str());

  SECTION("a changed bound other than 0 or 1 is refused on write") {
    PartialBBDisjunction bad(disj);
    bad.terms[1].changed_bound[0] = -1;
    CHECK(!writeDisjunctionToFile(file, info, bad, err));
    std::remove(file.c_str());
  }

  SECTION("malformed files are refused") {
    std::vector<std::string> bad_texts;
    bad_texts.push_back(text + "TERM 2\n"); // text after END
    {
      std::string bad = text;
      bad.replace(bad.find("NUM_TERMS 2"), 11, "NUM_TERMS -2"); // negative count
      bad_texts.push_back(bad);
    }
    {
      std::string bad = text;
      bad.replace(bad.find("CHANGED 2 0 0"), 13, "CHANGED 2 0 2"); // changed bound not 0 or 1
      bad_texts.push_back(bad);
    }
    for (size_t i = 0; i < bad_texts.size(); i++) {
      INFO("bad file " << i);
      writeAll(file, bad_texts[i]);
      PartialBBDisjunction keep(disj);
      err.clear();
      CHECK(!readDisjunctionFromFile(file, loaded_info, keep, err));
      CHECK(!err.empty());
      checkSameDisjunction(disj, keep, true);
    }
    std::remove(file.c_str());
  }
}
